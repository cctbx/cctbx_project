"""MTZ inspection and per-program label selection (v119.H16).

This module replaces the agent's LLM-guessed crystallographic column
labels with deterministic cctbx-derived selection.  Two components:

1. ``inspect_mtz(mtz_path)`` — reads an MTZ via
   ``iotbx.reflection_file_reader`` and returns a structured dict
   describing its column structure (which arrays are intensities vs.
   amplitudes, which are anomalous, what the R-free column is).
   The R-free column is a column named like R-free flags that
   ``iotbx.extract_xtal_data``, which phenix.refine uses to read data
   and flags, accepts as the file's flags (``_flags_refine_accepts``).

2. ``select_obs_labels_for(program, mtz_info)`` — applies a
   per-program preference policy (refine prefers intensities, phaser
   prefers amplitudes, autosol prefers anomalous pairs) and returns
   the label string to inject into the command.

These functions are designed to be safe defaults: any failure path
returns ``None`` and the caller (the ``_apply_invariants()`` branch
for ``auto_fill_obs_labels`` in command_builder.py) silently skips
injection.  Pre-existing PHENIX behavior is preserved when this
module's outputs are absent.

Trigger for shipping this: 88 TIER-1 failures in two batch scans
matching "Sorry: Multiple equally suitable arrays of observed xray
data found", concentrated in AF_exoV_MRSAD and lysozyme-MRSAD
tutorials.  Their MTZs carry both anomalous pairs (I(+)/I(-)) and
merged intensities (IMEAN) and merged amplitudes (FOBS); PHENIX
refuses to guess and aborts.

The deterministic policy here picks correctly without LLM mediation.
"""

from __future__ import absolute_import, division, print_function

import logging
import os

logger = logging.getLogger(__name__)


# =====================================================================
# MTZ inspection
# =====================================================================

def inspect_mtz(mtz_path):
    """Inspect an MTZ file via cctbx and return its column structure.

    Returns a dict shaped like::

        {
          "anomalous_intensities": ["I(+),SIGI(+),I(-),SIGI(-)"],
          "anomalous_amplitudes":  [],
          "merged_intensities":    ["IMEAN,SIGIMEAN"],
          "merged_amplitudes":     ["FOBS,SIGFOBS"],
          "rfree_label":           "FreeR_flag",
          "is_multi_array":        True,
        }

    ``rfree_label`` is the label of a column that is named like R-free
    flags (``_classify_array``) and that phenix.refine uses as the
    flags for this file's data (for flags of anomalous data, both labels
    joined by a comma).  It is None when there is no such column, and
    when phenix.refine would not accept it (one value only, flags
    missing for some of the reflections, two arrays of flags) or would
    take another column: see ``_flags_refine_accepts``.  So "this file
    has flags" means that phenix.refine's reader
    (iotbx.extract_xtal_data, default parameters) accepts these flags
    with each data array of the file; settings of the user, the R-free
    record of a model and outlier rejection are not considered.

    Each of the four data-category fields holds a list of comma-joined
    label strings.  Each string is in the form PHENIX expects after
    ``xray_data.labels=`` — so ``[0]`` of any category can be injected
    verbatim.

    ``is_multi_array`` is True when the file contains 2+ suitable data
    array sets across all categories.  This is the condition under
    which PHENIX refuses to guess and the H16 fix needs to fire.

    Returns ``None`` when the file is missing/unreadable, when cctbx
    isn't importable, or when the file isn't an MTZ.  Never raises.

    The answer for a file is kept (by real path, size and time of
    change) and returned as a copy; a file written again with the same
    size within the resolution of the file system's times returns the
    earlier answer.  By the real path, two spellings of one file share
    the answer, and "a/link/../data.mtz" is not taken for "a/data.mtz".

    Args:
      mtz_path: str or pathlib.Path.  The MTZ file to inspect.

    Returns:
      dict with the structure above, or None.
    """
    if not mtz_path:
        return None
    mtz_path = str(mtz_path)
    # (the answer is kept because the client asks again every cycle for
    # every MTZ file it sees, and the check of the flags reads the data)
    # (a file that could not be read is tried again at the next call)
    try:
        stat = os.stat(mtz_path)
        key = (os.path.realpath(mtz_path), stat.st_size, stat.st_mtime_ns)
    except (OSError, ValueError):
        return None
    if key not in _INSPECTED:
        info = _inspect_mtz_file(mtz_path)
        if info is None:
            return None
        _INSPECTED[key] = info
    return _copy_info(_INSPECTED[key])


# Answers of inspect_mtz by (real path, size, time of change).
_INSPECTED = {}


# The key that marks a map of rfree_map_for_files (a map by path): no
# base name is "/", so a map of an older client, keyed by base names, does
# not have it, and a server that looks up base names never reads it.
RFREE_MAP_BY_PATH = "/"


def observation_arrays(mtz_path):
    """
    List the arrays of observations of a reflection file.

    Parameters
    ----------
    mtz_path : str
        The reflection file.

    Returns
    -------
    list of tuple
        (label string, anomalous flag, whether phenix.xtriage
        accepts the array, resolution limit) for each array of
        intensities or of amplitudes.  Empty if the file cannot be
        read or cctbx is not available.

    Notes
    -----
    The label strings are those of iotbx's messages (with ",merged"
    where iotbx writes it), which inspect_mtz does not give.
    workflow_state._read_mtz_array_labels takes the first two items
    of each array from here.

    Whether phenix.xtriage accepts an array is asked of its own check
    of the input (too incomplete, too few acentric reflections, one
    plane of reflections), before any resolution cut.
    """
    try:
        from iotbx.reflection_file_reader import any_reflection_file
        try:
            from mmtbx.scaling.xtriage import \
                check_for_pathological_input_data
        except ImportError:
            # (without mmtbx the arrays are listed, all as accepted)
            def check_for_pathological_input_data(*args, **kwds):
                pass
        found = []
        for arr in any_reflection_file(mtz_path).as_miller_arrays():
            if arr.is_xray_intensity_array() or arr.is_xray_amplitude_array():
                accepted = True
                try:
                    check_for_pathological_input_data(
                        arr, completeness_as_non_anomalous=True)
                except Exception:
                    accepted = False
                found.append((arr.info().label_string(),
                              bool(arr.anomalous_flag()),
                              accepted, arr.d_min()))
        return found
    except Exception:
        return []


def ambiguous_data_message(mtz_path, parameter):
    """
    What a program writes when it cannot choose the data of a file.

    Parameters
    ----------
    mtz_path : str
        The reflection file.
    parameter : str
        The program's parameter for the labels of the data, with its
        scope (phenix.xtriage: scaling.input.xray_data.obs_labels).

    Returns
    -------
    str or None
        The text iotbx writes when it finds several equally suitable
        arrays of observations in the file: the message, the list of
        possible choices (file:labels) and the line that names the
        parameter.  None if iotbx chooses an array itself, if the file
        is not there, cannot be read or has no unit cell or space
        group, and without cctbx.

    Notes
    -----
    iotbx is asked as phenix.xtriage asks it: with the symmetry of the
    file, which the program wants before it selects the data, then
    get_xray_data with no labels and arrays of zeros left out.  So
    there is a text exactly where phenix.xtriage, run on the file
    alone, would stop with it.
    """
    try:
        from iotbx import crystal_symmetry_from_any
        from iotbx import reflection_file_utils
        from libtbx.utils import Sorry
        from io import StringIO
    except ImportError:
        return None
    scope, _, name = str(parameter).rpartition(".")
    written = StringIO()
    try:
        symmetry = crystal_symmetry_from_any.extract_from(
            file_name=str(mtz_path))
        if symmetry is None or symmetry.unit_cell() is None \
                or symmetry.space_group_info() is None:
            return None
        server = reflection_file_utils.reflection_file_server(
            crystal_symmetry=symmetry, force_symmetry=True,
            reflection_files=[], err=written)
        server.get_xray_data(
            file_name=str(mtz_path), labels=None, ignore_all_zeros=True,
            parameter_scope=scope, parameter_name=name)
    except Sorry as e:
        # (iotbx has other stops, a file with no data among them: only
        # the one with a list of choices is the tie)
        text = written.getvalue()
        if "Possible choices:" in text:
            return text + "\nSorry: %s\n" % e
        return None
    except Exception:
        return None
    return None


def rfree_map_for_files(paths):
    """Whether each MTZ file of a list has R-free flags, by path.

    This is the map the client sends as session_info["mtz_rfree_map"]
    (agent/contract.py); command_builder._input_mtz_rfree_state reads
    the entry of the file that phenix.refine is given (rfree_map_entry).

    Each MTZ file (name ending in .mtz, in any letter case) gets an
    entry under its path exactly as it is in the list (the client lists
    the session's files as it keeps them, and the file the server
    refines is one of those strings): True or False from inspect_mtz
    (rfree_label set or not), or None when the file could not be
    inspected.  Two files of the same name in different folders get an
    entry each.

    Each base name also gets the entry that a client older than this
    map wrote for it: the answer of the first file of that name in the
    list, if that file could be inspected.  A server older than this map
    looks files up by base name, and it reads under each base name the
    answer such a client sent.  Where it takes a whole path of the
    client for the base name (a Windows path on a server that splits
    paths at "/" only), it finds that file's own entry, where such a
    client's map had none.  (Where two files of the session have the
    name, its graph leaves the name out; where the session keeps only
    the first file of a name, the answer is that file's.)  So a path
    that is a bare file name has, under that name, the entry of the
    first file of the name, as from such a client.  A server that reads
    this map looks up paths only (rfree_map_entry).

    The key RFREE_MAP_BY_PATH (value None) marks the map as one by path.

    Parameters
    ----------
    paths : list
      File paths; entries that are not MTZ file names are skipped.

    Returns
    -------
    dict
      {path: bool or None, base name: bool, RFREE_MAP_BY_PATH: None};
      empty when there is no MTZ file.
    """
    rfree_map = {}
    first_of_name = {}
    for path in paths or []:
        path = str(path)
        if not path.lower().endswith(".mtz") or path in rfree_map:
            continue
        try:
            info = inspect_mtz(path)
        except Exception:
            info = None
        rfree_map[path] = (None if info is None
                           else bool(info.get("rfree_label")))
        first_of_name.setdefault(os.path.basename(path), rfree_map[path])
    for name, entry in first_of_name.items():
        if entry is None:
            rfree_map.pop(name, None)
        else:
            rfree_map[name] = entry
    if rfree_map:
        rfree_map[RFREE_MAP_BY_PATH] = None
    return rfree_map


def rfree_map_is_by_path(rfree_map):
    """Whether a client's mtz_rfree_map is keyed by file path.

    Parameters
    ----------
    rfree_map : dict
      A client's mtz_rfree_map.

    Returns
    -------
    bool
      True for a map of rfree_map_for_files (it has the key
      RFREE_MAP_BY_PATH); False for a map of an older client, keyed by
      base names only.
    """
    return RFREE_MAP_BY_PATH in rfree_map


def rfree_map_entry(rfree_map, path):
    """The entry of a client's mtz_rfree_map for one file.

    Reads the file system of neither side: the server and the client
    give the same answer from the same map.

    In a map of rfree_map_for_files (rfree_map_is_by_path) the entry of
    the path, written exactly as the client listed it, is used.  Nothing
    else is: a path written in another way has no entry, and the base
    name is not looked up (its entry, if any, is about the first listed
    file of that name, which is not necessarily this file).

    A map of an older client is keyed by base names only; it is looked
    up as before this change, by the base name of the path as this
    system reads it.

    Parameters
    ----------
    rfree_map : dict
      {path or base name: bool or None}
    path : str
      The file.

    Returns
    -------
    bool or None
      None when the map has no answer for the file.
    """
    if not rfree_map_is_by_path(rfree_map):
        return rfree_map.get(os.path.basename(path))
    return rfree_map.get(path)


def _copy_info(info):
    """A copy of an inspect_mtz answer that the caller may change."""
    return dict((key, list(value) if isinstance(value, list) else value)
                for key, value in info.items())


def _inspect_mtz_file(mtz_path):
    """inspect_mtz for an existing path, without the kept answers."""
    try:
        from iotbx.reflection_file_reader import any_reflection_file
    except ImportError:
        # cctbx isn't available — graceful degradation.  Caller
        # treats None as "no info, skip injection".
        return None

    try:
        rfile = any_reflection_file(mtz_path)
    except Exception:
        return None

    try:
        file_type = rfile.file_type() if hasattr(rfile, "file_type") else None
    except Exception:
        file_type = None
    # v119.H16.1 fix: the previous check `if file_type and
    # file_type != "ccp4_mtz"` had a logic hole — when cctbx returns
    # a falsy file_type (None for unrecognized formats), the
    # short-circuit `and` skipped the bail-out and we fell through
    # to as_miller_arrays() which returned an empty list, producing
    # a structured-but-empty result dict instead of None.  Tom's
    # production test on a non-MTZ text file caught this:
    # AssertionError "Non-MTZ file should return None; got
    # {'anomalous_intensities': [], ...}".  The fix is to require
    # exact "ccp4_mtz" match.
    if file_type != "ccp4_mtz":
        return None

    try:
        arrays = rfile.as_miller_arrays(merge_equivalents=False)
    except Exception:
        return None

    result = {
        "anomalous_intensities": [],
        "anomalous_amplitudes": [],
        "merged_intensities": [],
        "merged_amplitudes": [],
        "rfree_label": None,
        "is_multi_array": False,
    }
    named_like_flags = []

    for arr in arrays:
        try:
            entry = _classify_array(arr)
        except Exception:
            continue
        if entry is None:
            continue
        category, labels_str = entry
        if category == "rfree":
            # A column named like R-free flags is not a data array.
            # Whether it can be used as flags is decided below.
            named_like_flags.append(labels_str)
            continue
        result[category].append(labels_str)

    # is_multi_array: 2+ data array sets across the four data
    # categories.  When 0 or 1 set is present, PHENIX can pick
    # unambiguously and no injection is needed.
    data_array_count = (
        len(result["anomalous_intensities"])
        + len(result["anomalous_amplitudes"])
        + len(result["merged_intensities"])
        + len(result["merged_amplitudes"])
    )
    result["is_multi_array"] = data_array_count > 1

    if named_like_flags:
        accepted = _flags_refine_accepts(rfile, arrays, result)
        if accepted in named_like_flags:
            result["rfree_label"] = accepted

    return result


def _flags_refine_accepts(rfile, arrays, mtz_info):
    """
    The R-free flags of a reflection file that phenix.refine would use.

    phenix.refine reads its data and flags with iotbx.extract_xtal_data
    (through the DataManager's get_fmodel).  The same routine is run
    here with its default parameters, for each data array of the file
    that phenix.refine may be run on, so the answer holds whichever of
    them a command selects: for a file with one data array, without
    labels (phenix.refine's own choice); for a file with several
    (is_multi_array), once for each array named by its labels.  That
    set includes the array phenix.refine would choose itself, and also
    covers files on which it stops without labels (merged and anomalous
    data, as Scala or Aimless write them).  Flags that only a setting of
    the user makes usable (a label, a test flag value, the suitability
    test switched off) are not counted, and neither is the check against
    the R-free record of a model.

    Parameters
    ----------
    rfile : iotbx.reflection_file_reader.any_reflection_file
      The file, already read.
    arrays : list of cctbx.miller.array
      Its arrays (as_miller_arrays, not merged).
    mtz_info : dict
      The data categories found by inspect_mtz (the data arrays that
      can be named by their labels).

    Returns
    -------
    str or None
      The labels of the flags (joined by commas), or None when
      phenix.refine would stop or would need to generate flags with one
      of the data arrays.  Never raises.
    """
    try:
        from iotbx import extract_xtal_data
        server = _flag_server(rfile, arrays)
        if server is None:
            return None
        # phenix.refine may be run on any of the file's data arrays: on
        # its own choice (no labels) when the file has one, or on labels
        # given by the agent or the user when it has several (each array
        # by its labels, which includes its own choice).  The flags count
        # only when they are accepted with each of these, and are the
        # same column each time.
        choices = [None]
        if has_ambiguous_arrays(mtz_info):
            choices = []
            for category in ("merged_intensities", "merged_amplitudes",
                             "anomalous_intensities",
                             "anomalous_amplitudes"):
                choices.extend(mtz_info.get(category) or [])
        accepted = None
        for labels in choices:
            params = extract_xtal_data.data_and_flags_master_params(
                ).extract()
            if labels:
                params.labels = [labels]
            # (a Sorry, where phenix.refine would stop, is caught by the
            # except below and gives no flags)
            data = extract_xtal_data.run(
                reflection_file_server=server,
                parameters=params,
                keep_going=False,
                extract_r_free_flags=True,
                extract_experimental_phases=False).result()
            if data.r_free_flags is None:
                return None
            # (flags that leave no reflection to refine against, or none
            # to test with, stop phenix.refine later)
            test = data.r_free_flags.data()
            if test.count(True) == 0 or test.count(False) == 0:
                return None
            # (the same flags for every data array: the file has one
            # array of flags, or the server has stopped above)
            accepted = data.r_free_flags.info().label_string()
        return accepted
    except Exception:
        # a Sorry where phenix.refine would stop, or any other failure
        # of the check: no flags
        return None


def _flag_server(rfile, arrays):
    """The reflection_file_server that phenix.refine's flag selection is
    asked through, for one file that has been read; None when iotbx
    cannot be imported (may raise otherwise)."""
    try:
        from io import StringIO
        from iotbx import reflection_file_utils
    except ImportError:
        return None
    return reflection_file_utils.reflection_file_server(
        crystal_symmetry=arrays[0].crystal_symmetry(),
        force_symmetry=True,
        reflection_files=[rfile],
        err=StringIO())


def read_flag_server(mtz_path):
    """
    Read an MTZ file once for rfree_flags_found and
    rfree_flag_array_count.

    Parameters
    ----------
    mtz_path : str or pathlib.Path
      The MTZ file.

    Returns
    -------
    tuple
      (readable, server): (False, None) when the file cannot be read as
      MTZ; (True, None) when it has no arrays; else True and the
      reflection_file_server of the file.  Never raises.
    """
    try:
        from iotbx.reflection_file_reader import any_reflection_file
        rfile = any_reflection_file(str(mtz_path))
        if rfile.file_type() != "ccp4_mtz":
            return (False, None)
        arrays = rfile.as_miller_arrays(merge_equivalents=False)
        if not arrays:
            return (True, None)
        server = _flag_server(rfile, arrays)
        if server is None:
            return (False, None)
        return (True, server)
    except Exception:
        return (False, None)


def rfree_flag_array_count(mtz_path, server=None):
    """
    The number of arrays in an MTZ file that can be its R-free flags.

    Counted with the routine phenix.refine selects its flags with
    (``get_r_free_flags`` of
    ``iotbx.reflection_file_utils.reflection_file_server`` with
    ``return_all_valid_arrays``, no label and no test flag value).

    Parameters
    ----------
    mtz_path : str or pathlib.Path
      The MTZ file.
    server : tuple or None
      What read_flag_server(mtz_path) returned, if the file has been
      read already; None to read it here.

    Returns
    -------
    int or None
      None when the file cannot be read as MTZ or the routine fails.
      Never raises.
    """
    try:
        readable, server = server or read_flag_server(mtz_path)
        if not readable:
            return None
        if server is None:
            return 0
        return len(server.get_r_free_flags(
            file_name=None,
            label=None,
            test_flag_value=None,
            disable_suitability_test=False,
            parameter_scope="xray_data.r_free_flags",
            return_all_valid_arrays=True))
    except Exception:
        return None


def rfree_flags_found(mtz_path, test_flag_value=None, server=None):
    """
    Whether R-free flags are found in an MTZ file with a test flag value.

    The question is put to the routine phenix.refine selects its flags
    with (``get_r_free_flags`` of
    ``iotbx.reflection_file_utils.reflection_file_server``, with the
    suitability test on and no label), so the answer is the one
    phenix.refine gets for ``xray_data.r_free_flags.test_flag_value``.

    Parameters
    ----------
    mtz_path : str or pathlib.Path
      The MTZ file.
    test_flag_value : int or None
      The test flag value setting; None for no setting.
    server : tuple or None
      What read_flag_server(mtz_path) returned, if the file has been
      read already; None to read it here.

    Returns
    -------
    bool or None
      True when one array of flags is selected and has reflections
      with the test flag value.  False when the routine stops (no
      array, no array with that value, several equally suitable) or
      the selected array has no such reflection.  None when the file
      cannot be read as MTZ (missing, another format, cctbx not
      importable) or the routine fails in another way.  Never raises.
    """
    try:
        from libtbx.utils import Sorry
        readable, server = server or read_flag_server(mtz_path)
        if not readable:
            return None
        if server is None:
            return False
        try:
            flags, value = server.get_r_free_flags(
                file_name=None,
                label=None,
                test_flag_value=test_flag_value,
                disable_suitability_test=False,
                parameter_scope="xray_data.r_free_flags")
        except Sorry:
            return False
        if value is None:
            return False
        return (flags.data() == value).count(True) > 0
    except Exception:
        return None


def _classify_array(arr):
    """Classify a Miller array into one of our 5 categories.

    Returns (category_str, labels_str) or None when the array isn't
    one we care about.  Categories are:
      - "anomalous_intensities"
      - "anomalous_amplitudes"
      - "merged_intensities"
      - "merged_amplitudes"
      - "rfree"

    ``labels_str`` is the comma-joined label list — the form PHENIX
    expects in ``xray_data.labels="..."``.
    """
    # Pull the labels first; we need them for rfree heuristic
    # regardless of the observation type.
    try:
        info = arr.info()
        labels = list(info.labels) if info and info.labels else []
    except Exception:
        labels = []
    if not labels:
        return None
    labels_str = ",".join(labels)

    # Check rfree by label name (more reliable than type-based
    # detection, since R-free is an integer flag array not an
    # "observation" array).
    if _is_rfree_labels(labels):
        # (every label: flags of anomalous data have two)
        return ("rfree", labels_str)

    # A column labelled just FREE is the R-free label when iotbx scores it
    # as a flag array.
    if len(labels) == 1 and labels[0].lower() == "free":
        try:
            from iotbx.reflection_file_utils import get_r_free_flags_scores
        except ImportError:
            return None
        scores = get_r_free_flags_scores([arr], test_flag_value=None)
        if scores.scores[0] > 0:
            return ("rfree", labels[0])

    # Determine anomalous flag
    try:
        anom = bool(arr.anomalous_flag())
    except Exception:
        anom = False

    # Determine intensity vs. amplitude.  cctbx provides
    # is_xray_intensity_array() and is_xray_amplitude_array()
    # which check the observation type.  If neither returns True,
    # this isn't a data array we should classify.
    is_intensity = False
    is_amplitude = False
    try:
        is_intensity = bool(arr.is_xray_intensity_array())
    except Exception:
        pass
    try:
        is_amplitude = bool(arr.is_xray_amplitude_array())
    except Exception:
        pass

    if is_intensity:
        return (
            "anomalous_intensities" if anom else "merged_intensities",
            labels_str,
        )
    if is_amplitude:
        return (
            "anomalous_amplitudes" if anom else "merged_amplitudes",
            labels_str,
        )
    return None


# Token heuristics for R-free detection.  cctbx doesn't always
# classify R-free arrays uniformly (it's an integer flag, not an
# observation), so we lean on the label naming convention.  False
# positives here are mild (a column whose label has one of these
# tokens is reported only when iotbx.extract_xtal_data also accepts
# it as the file's flags: see _flags_refine_accepts), a rare case that
# doesn't affect the obs_labels injection path (R-free injection is not
# part of H16; command_builder.py reads rfree_label as "this file
# has free flags").  A column labelled just FREE matches no token;
# _classify_array accepts it when iotbx scores it as a flag array.
_RFREE_TOKENS = ("rfree", "r-free", "r_free", "freer", "free_r")


def _is_rfree_labels(labels):
    for label in labels:
        low = str(label).lower()
        for token in _RFREE_TOKENS:
            if token in low:
                return True
    return False


# =====================================================================
# Per-program label selection policy (H16 Item 3)
# =====================================================================

# Preference order per program.  Each list is the search order in
# inspect_mtz()'s result categories; the first non-empty category is
# the one we pick from, and within that category we use the first
# entry.
#
# Domain rationale (encoded so future readers don't have to re-derive):
#  - refine: intensities are statistically optimal for refinement
#    weighting; amplitudes are a fallback when intensities aren't
#    archived.  Anomalous data merges to give merged values too —
#    but the merged set is preferred over the raw anomalous pair
#    because refinement doesn't use the anomalous signal.
#  - phaser (MR): amplitudes (FOBS-style) are the canonical input
#    for molecular replacement search.  Intensities fall back.
#  - autosol (SAD/MRSAD): anomalous pairs are REQUIRED — the
#    program's job is to use the anomalous signal.  Amplitudes
#    fallback only if intensities aren't available; merged-only
#    data won't actually let autosol succeed but we still inject
#    something sensible so PHENIX produces its own error rather
#    than the multi-array Sorry.
#  - autobuild (scaling step): same as refine — intensities are
#    preferred for the integrated refinement steps.
_PROGRAM_PREFERENCES = {
    "refine": [
        "merged_intensities",
        "merged_amplitudes",
        "anomalous_intensities",
    ],
    "phaser": [
        "merged_amplitudes",
        "merged_intensities",
    ],
    # phasertng prefers intensities.  "voyager.picard" has no
    # underscore, so it is its own root name.
    "voyager.picard": [
        "merged_intensities",
        "merged_amplitudes",
        "anomalous_intensities",
    ],
    # NOTE: autosol and autobuild are intentionally NOT in this
    # policy table.  Both programs use label-specification formats
    # that the agent's comma-pair convention doesn't cover (e.g.
    # space-separated, or multi-key, or program-specific PHIL
    # scopes that need their own value handlers).  Adding them
    # without verifying the format risks injecting malformed
    # commands.  Their multi-array Sorries persist post-H16; address
    # in a follow-up micro-fix that handles each program's actual
    # label syntax.
}


def select_obs_labels_for(program, mtz_info):
    """Pick the obs_labels string for a given program.

    Applies the program-specific preference list against the inspected
    MTZ structure.  Returns the first label string from the first
    non-empty preferred category.

    Args:
      program: str, the program name (with or without ``phenix.``
        prefix).  Variants like ``phenix.autobuild_denmod`` are
        normalized to their root program for policy lookup.
      mtz_info: dict from ``inspect_mtz()``, or None.

    Returns:
      str: the label string to inject (e.g. ``"IMEAN,SIGIMEAN"``).
      None: if mtz_info is missing, the program isn't in the policy
        table, or no preferred category has any entries.
    """
    if not mtz_info or not isinstance(mtz_info, dict):
        return None
    if not program:
        return None

    # Normalize the program name.  Strip phenix. prefix and any
    # variant suffix (autobuild_denmod → autobuild) so the policy
    # table only needs the root names.
    prog_key = str(program).replace("phenix.", "")
    # Take the part before the first underscore as the root
    # program name.  E.g. "autobuild_denmod" → "autobuild".
    root = prog_key.split("_", 1)[0]

    prefs = _PROGRAM_PREFERENCES.get(prog_key)
    if prefs is None:
        prefs = _PROGRAM_PREFERENCES.get(root)
    if prefs is None:
        return None

    for category in prefs:
        candidates = mtz_info.get(category, [])
        if candidates:
            return candidates[0]

    return None


# =====================================================================
# Helper for callers
# =====================================================================

def has_ambiguous_arrays(mtz_info):
    """Return True if the inspected MTZ has multiple suitable data
    array sets and would trigger PHENIX's "Multiple equally suitable
    arrays" Sorry.

    Convenience wrapper around mtz_info["is_multi_array"] with a None
    guard.  Used by the builder to gate injection: only fire when
    ambiguity exists.
    """
    if not mtz_info or not isinstance(mtz_info, dict):
        return False
    return bool(mtz_info.get("is_multi_array"))


# =====================================================================
# Facts about an MTZ file, for choosing which file is the data
# =====================================================================

def mtz_facts(mtz_path):
    """Say what an MTZ file holds, from the arrays iotbx reads from it.

    Returns a dict of four True/False values::

        {
          "observations":     amplitudes or intensities with sigmas, or
                              anomalous ones (F,SIGF; I,SIGI; F(+),F(-)).
                              Non-anomalous amplitudes without sigmas
                              (FC, FMODEL) are not observations.
          "phases":           Hendrickson-Lattman coefficients, or a
                              phase column that iotbx did not join to an
                              amplitude column (PHIB after FP,SIGFP).
                              An amplitude column joined with a phase
                              column (FWT,PHWT; FC,PHIC; FP,PHIB with
                              no SIGFP between them) is neither
                              observations nor phases.
          "rfree_flags":      an array that _classify_array() takes as
                              R-free flags and that is not complex.  That
                              rule reads the labels, so measured data
                              labelled F_Rfree,SIGF_Rfree sets this too
                              (map coefficients labelled so do not); the
                              other three values do not depend on it.
          "flags_only":       there is an array and every array is an
                              integer array, as in a file with R-free
                              flags only.
        }

    Returns ``None`` when the file cannot be read as MTZ: it is missing,
    is another format (.sca, .hkl), the path is not usable, or cctbx is
    not importable.  Never raises.

    Args:
      mtz_path: str or pathlib.Path.  The MTZ file to inspect.

    Returns:
      dict with the structure above, or None.
    """
    try:
        from iotbx.reflection_file_reader import any_reflection_file
        rfile = any_reflection_file(str(mtz_path))
        if rfile.file_type() != "ccp4_mtz":
            return None
        arrays = rfile.as_miller_arrays(merge_equivalents=False)
        result = {
            "observations": False,
            "phases": False,
            "rfree_flags": False,
            "flags_only": len(arrays) > 0,
        }
        for arr in arrays:
            if not arr.is_integer_array():
                result["flags_only"] = False
            entry = _classify_array(arr)
            # (map coefficients are no flags, whatever their label)
            if (entry is not None and entry[0] == "rfree" and
                    not arr.is_complex_array()):
                result["rfree_flags"] = True
            # Not an elif: the R-free rule above reads labels only
            if ((arr.is_xray_amplitude_array() or
                 arr.is_xray_intensity_array()) and
                    (arr.sigmas() is not None or arr.anomalous_flag())):
                result["observations"] = True
            elif (arr.is_hendrickson_lattman_array() or
                  arr.info().type_hints_from_file == "phase_degrees"):
                result["phases"] = True
        return result
    except Exception:
        return None
