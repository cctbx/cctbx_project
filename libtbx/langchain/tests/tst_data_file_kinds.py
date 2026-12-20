"""
Tests for what an MTZ file holds, read from its columns, and for the data
file the command builder is then given.

- observations: amplitudes or intensities with sigmas, or anomalous pairs
- phases: HL coefficients, or a phase column not joined to an amplitude
- map coefficients (an amplitude column joined with a phase column) are
  neither observations nor phases
- a file with R-free flags only, or with calculated amplitudes only (FC),
  holds no observations: it is not offered as the data file when another
  MTZ file is found to hold observations
- a data file found to hold observations and phases is added to
  phased_data_mtz and stays in data_mtz

The MTZ files are written with iotbx into a new folder under the current
directory; a test that passes removes its folder.

Run with: python tests/tst_data_file_kinds.py
"""

import os
import shutil
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# The agent modules import each other as libtbx.langchain.agent.<name>:
# make those names load from this tree.  The real libtbx is kept when it
# is there, because cctbx and iotbx (used to write the MTZ files) need it.
if 'libtbx.langchain' not in sys.modules:
  import types
  _base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
  try:
    import libtbx
  except ImportError:
    libtbx = types.ModuleType('libtbx')
    libtbx.__path__ = [_base_dir]
    sys.modules['libtbx'] = libtbx
  libtbx.langchain = types.ModuleType('libtbx.langchain')
  libtbx.langchain.__path__ = [_base_dir]
  libtbx.langchain.agent = types.ModuleType('libtbx.langchain.agent')
  libtbx.langchain.agent.__path__ = [os.path.join(_base_dir, 'agent')]
  libtbx.langchain.knowledge = types.ModuleType('libtbx.langchain.knowledge')
  libtbx.langchain.knowledge.__path__ = [os.path.join(_base_dir, 'knowledge')]
  sys.modules['libtbx.langchain'] = libtbx.langchain
  sys.modules['libtbx.langchain.agent'] = libtbx.langchain.agent
  sys.modules['libtbx.langchain.knowledge'] = libtbx.langchain.knowledge

import knowledge.yaml_loader
if 'libtbx.langchain.knowledge.yaml_loader' not in sys.modules:
  sys.modules['libtbx.langchain.knowledge.yaml_loader'] = knowledge.yaml_loader

from tests.tst_utils import assert_equal, assert_in, assert_not_in


# Contents of the test files, by kind.
KINDS = {
  "data": ["obs", "free"],
  "flags": ["free"],
  "fc": ["fc"],
  "fc_phic": ["fc", "phic"],
  "f_no_sigmas": ["f_no_sigmas"],
  "f_no_sigmas_free": ["f_no_sigmas", "free"],
  "phased": ["obs", "free", "phib", "fom", "hl"],
  "phased_phib": ["obs", "phib", "fom"],
  "phased_hl": ["obs", "hl"],
  "anomalous": ["anom", "free"],
  "anomalous_old_phases": ["phib", "fom", "anom", "free"],
  "anomalous_no_sigmas": ["anom_no_sigmas"],
  "obs_map_coeffs": ["obs", "free", "mapc"],
  "obs_fc_phic": ["obs", "fc", "phic"],
  "phib_only": ["phib", "fom"],
  # FP,PHIB and FP,PHIM are read by iotbx as one array (no SIGFP between):
  # map coefficients
  "fp_phib": ["fp_no_sigmas", "phib", "fom"],
  "intensities_fp_phib": ["intensities", "fp_no_sigmas", "phib", "fom"],
  "intensities_fp_phim": ["intensities", "fp_no_sigmas", "phim"],
  "integers": ["nobs"],
  # labels that the R-free rule of _classify_array takes as R-free
  "rfree_labelled_obs": ["obs_rfree"],
  "rfree_labelled_phib": ["obs", "phib_rfree"],
  "rfree_labelled_hl": ["obs", "hl_rfree"],
  "rfree_labelled_map_coeffs": ["mapc_rfree"],
}


def _write_mtz(work_dir, name, kind, scale=1.0):
  """Write a small MTZ file of the given kind (a key of KINDS).
  Observed amplitudes and intensities ("obs", "f_no_sigmas", "anom",
  "anom_no_sigmas", "obs_rfree") are multiplied by scale so that files
  can be told apart."""
  from cctbx import crystal, miller
  from cctbx.array_family import flex
  symmetry = crystal.symmetry((30, 40, 50, 90, 90, 90), "P212121")
  miller_set = miller.build_set(symmetry, anomalous_flag=False, d_min=5.0)
  anomalous_set = miller.build_set(symmetry, anomalous_flag=True, d_min=5.0)
  n = miller_set.size()
  n_anom = anomalous_set.size()
  arrays = {
    "obs": ("FP", None, miller_set.array(
      data=flex.double(n, 10.0 * scale), sigmas=flex.double(n, 0.5)
      ).set_observation_type_xray_amplitude()),
    "f_no_sigmas": ("F", "F", miller_set.array(
      data=flex.double(n, 10.0 * scale))),
    "anom": ("I", None, anomalous_set.array(
      data=flex.double(n_anom, 100.0 * scale),
      sigmas=flex.double(n_anom, 5.0)
      ).set_observation_type_xray_intensity()),
    "anom_no_sigmas": ("F", None, anomalous_set.array(
      data=flex.double(n_anom, 10.0 * scale)
      ).set_observation_type_xray_amplitude()),
    "fp_no_sigmas": ("FP", "F", miller_set.array(
      data=flex.double(n, 10.0))),
    "intensities": ("I", None, miller_set.array(
      data=flex.double(n, 100.0), sigmas=flex.double(n, 5.0)
      ).set_observation_type_xray_intensity()),
    "phim": ("PHIM", "P", miller_set.array(data=flex.double(n, 45.0))),
    "nobs": ("NOBS", "I", miller_set.array(data=flex.int(n, 3))),
    "fc": ("FC", "F", miller_set.array(data=flex.double(n, 5.0))),
    "phic": ("PHIC", "P", miller_set.array(data=flex.double(n, 30.0))),
    "phib": ("PHIB", "P", miller_set.array(data=flex.double(n, 45.0))),
    "fom": ("FOM", "W", miller_set.array(data=flex.double(n, 0.5))),
    "hl": ("HL", None, miller_set.array(
      data=flex.hendrickson_lattman(n, (0.1, 0.2, 0.0, 0.0)))),
    "mapc": ("FWT", None, miller_set.array(
      data=flex.polar(flex.double(n, 3.0), flex.double(n, 1.0)))),
    "free": ("FreeR_flag", "I", miller_set.array(
      data=flex.int([int(i % 10 == 0) for i in range(n)]))),
    "obs_rfree": ("F_Rfree", None, miller_set.array(
      data=flex.double(n, 10.0 * scale), sigmas=flex.double(n, 0.5)
      ).set_observation_type_xray_amplitude()),
    "phib_rfree": ("PHIB_Rfree", "P", miller_set.array(
      data=flex.double(n, 45.0))),
    "hl_rfree": ("HL_Rfree", None, miller_set.array(
      data=flex.hendrickson_lattman(n, (0.1, 0.2, 0.0, 0.0)))),
    "mapc_rfree": ("FWT_Rfree", None, miller_set.array(
      data=flex.polar(flex.double(n, 3.0), flex.double(n, 1.0)))),
  }
  dataset = None
  for item in KINDS[kind]:
    label, column_types, array = arrays[item]
    if dataset is None:
      dataset = array.as_mtz_dataset(
        column_root_label=label, column_types=column_types)
    else:
      dataset.add_miller_array(
        array, column_root_label=label, column_types=column_types)
  path = os.path.join(work_dir, name)
  dataset.mtz_object().write(path)
  return path


def _work_dir(name):
  """New empty folder under the current directory, or None (after a SKIP
  message) when cctbx is not available to write MTZ files."""
  try:
    from cctbx import miller  # noqa: F401
  except ImportError:
    print("  SKIP (cctbx unavailable)")
    return None
  import agent.workflow_state as ws
  ws._PHASE_COLUMN_CACHE.clear()
  work_dir = os.path.join(os.getcwd(), "tst_data_file_kinds_" + name)
  if os.path.isdir(work_dir):
    shutil.rmtree(work_dir)
  os.makedirs(work_dir)
  return work_dir


def _model_and_sequence(work_dir):
  model = os.path.join(work_dir, "PHASER.1.pdb")
  with open(model, "w", encoding="utf-8") as f:
    f.write("CRYST1   30.000   40.000   50.000  90.00  90.00  90.00 "
            "P 21 21 21\n")
    for i in range(1, 30):
      f.write("ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
              "           C\n" % (i, i, i * 3.8, 5, 5))
    f.write("END\n")
  sequence = os.path.join(work_dir, "seq.fa")
  with open(sequence, "w", encoding="utf-8") as f:
    f.write(">a\nMKVLAAGIVGLLLAQ\n")
  return model, sequence


def _command(program, available_files, files):
  from agent.command_builder import CommandBuilder, CommandContext
  strategy = {}
  if program == "phenix.autosol":
    strategy = {"atom_type": "Se", "sites": 2}
  context = CommandContext(
    experiment_type="xray", resolution=3.0, categorized_files=files,
    llm_strategy=strategy)
  return CommandBuilder().build(program, available_files, context)


def _names(paths):
  return [os.path.basename(p) for p in paths]


# kind: (observations, phases, rfree_flags, flags_only)
FACTS = {
  "data": (True, False, True, False),
  "flags": (False, False, True, True),
  "fc": (False, False, False, False),
  "fc_phic": (False, False, False, False),
  "f_no_sigmas": (False, False, False, False),
  "f_no_sigmas_free": (False, False, True, False),
  "phased": (True, True, True, False),
  "phased_phib": (True, True, False, False),
  "phased_hl": (True, True, False, False),
  "anomalous": (True, False, True, False),
  "anomalous_old_phases": (True, True, True, False),
  "anomalous_no_sigmas": (True, False, False, False),
  "obs_map_coeffs": (True, False, True, False),
  "obs_fc_phic": (True, False, False, False),
  "phib_only": (False, True, False, False),
  "fp_phib": (False, False, False, False),
  "intensities_fp_phib": (True, False, False, False),
  "intensities_fp_phim": (True, False, False, False),
  "integers": (False, False, False, True),
  "rfree_labelled_obs": (True, False, True, False),
  "rfree_labelled_phib": (True, True, True, False),
  "rfree_labelled_hl": (True, True, True, False),
  # (map coefficients are no flags, whatever their label)
  "rfree_labelled_map_coeffs": (False, False, False, False),
}
FACT_NAMES = ("observations", "phases", "rfree_flags", "flags_only")
PHASED_KINDS = ("phased", "phased_phib", "phased_hl", "anomalous_old_phases",
                "rfree_labelled_phib", "rfree_labelled_hl")


def test_mtz_facts_by_structure():
  """mtz_inspector.mtz_facts: the four facts for each kind of file, from
  the arrays alone; None for a file that cannot be read as MTZ."""
  print("Test: mtz_facts_by_structure")
  from agent.mtz_inspector import mtz_facts
  work_dir = _work_dir("facts")
  if work_dir is None:
    return
  assert_equal(sorted(FACTS), sorted(KINDS), "every kind is checked")
  for kind in sorted(FACTS):
    path = _write_mtz(work_dir, kind + ".mtz", kind)
    facts = mtz_facts(path)
    assert facts is not None, "kind %s: no answer for a readable MTZ" % kind
    assert_equal(sorted(facts), sorted(FACT_NAMES), "kind %s: keys" % kind)
    assert_equal(tuple(facts[name] for name in FACT_NAMES), FACTS[kind],
      "kind %s %s" % (kind, FACT_NAMES))
  not_mtz = os.path.join(work_dir, "text.mtz")
  with open(not_mtz, "w", encoding="utf-8") as f:
    f.write("not an mtz file\n")
  scalepack = os.path.join(work_dir, "data.sca")
  with open(scalepack, "w", encoding="utf-8") as f:
    f.write("    1\n -985\n    30.000    40.000    50.000    90.000"
            "    90.000    90.000 p212121\n   1   0   0   100.0     5.0\n")
  for path in (not_mtz, scalepack, os.path.join(work_dir, "missing.mtz"),
               work_dir, None, "", "\0"):
    assert_equal(mtz_facts(path), None, "path %r" % (path,))
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_answers_in_workflow_state():
  """_mtz_facts keeps the answer of mtz_facts and follows a rewritten
  file; _mtz_has_phase_columns is True only for observations with a phase
  column iotbx did not join to an amplitude, or an HL array;
  _mtz_without_observations and _mtz_with_observations are both
  False for a file that cannot be inspected."""
  print("Test: answers_in_workflow_state")
  import agent.workflow_state as ws
  from agent.mtz_inspector import mtz_facts
  work_dir = _work_dir("answers")
  if work_dir is None:
    return
  for kind in sorted(KINDS):
    path = _write_mtz(work_dir, kind + ".mtz", kind)
    assert_equal(ws._mtz_facts(path), mtz_facts(path),
      "_mtz_facts for kind %s" % kind)
    assert_equal(ws._mtz_has_phase_columns(path), kind in PHASED_KINDS,
      "_mtz_has_phase_columns for kind %s" % kind)
    assert_equal(ws._has_phase_columns_cached(path), kind in PHASED_KINDS,
      "_has_phase_columns_cached for kind %s" % kind)
    assert_equal(ws._mtz_without_observations(path), not FACTS[kind][0],
      "_mtz_without_observations for kind %s" % kind)
    assert_equal(ws._mtz_with_observations(path), FACTS[kind][0],
      "_mtz_with_observations for kind %s" % kind)
  not_mtz = os.path.join(work_dir, "text.mtz")
  with open(not_mtz, "w", encoding="utf-8") as f:
    f.write("not an mtz file\n")
  for path in (not_mtz, os.path.join(work_dir, "missing.mtz"), None, "",
               "\0"):
    assert_equal(ws._mtz_facts(path), None, "_mtz_facts, path %r" % path)
    for name in ("_mtz_has_phase_columns", "_mtz_without_observations",
                 "_mtz_with_observations"):
      assert_equal(getattr(ws, name)(path), False,
        "%s, path %r" % (name, path))
  # the answer is kept, and follows the file when it is rewritten
  path = _write_mtz(work_dir, "rewritten.mtz", "flags")
  assert_equal(ws._mtz_facts(path)["flags_only"], True, "first write")
  mtime = os.path.getmtime(path)
  key = (os.path.abspath(path), mtime, "facts")
  assert_in(key, ws._PHASE_COLUMN_CACHE,
    "key %s not in the kept answers %s" % (key, list(ws._PHASE_COLUMN_CACHE)))
  _write_mtz(work_dir, "rewritten.mtz", "data")
  os.utime(path, (mtime + 10, mtime + 10))
  assert_equal(ws._mtz_facts(path)["flags_only"], False, "rewritten")
  assert_equal(ws._mtz_facts(path)["observations"], True, "rewritten")
  shutil.rmtree(work_dir)
  print("  PASSED")


def _check_commands(tag, available_files, files, data, other):
  for program in ("phenix.refine", "phenix.autosol", "phenix.phaser"):
    command = _command(program, available_files, files)
    assert command is not None, "%s: no %s command" % (tag, program)
    assert_in(data, command, "%s: %s command %s lacks %s" % (
      tag, program, command, data))
    assert_not_in(other, command, "%s: %s command %s has %s" % (
      tag, program, command, other))


def test_calculated_amplitudes_are_not_observations():
  """A file with FC only (or F without sigmas) holds no observations: it
  does not push the phased file, the only one with observations, out of
  data_mtz, and it leaves data_mtz itself, whichever name sorts first."""
  print("Test: calculated_amplitudes_are_not_observations")
  import agent.workflow_state as ws
  work_dir = _work_dir("calculated")
  if work_dir is None:
    return
  model, sequence = _model_and_sequence(work_dir)
  phased = _write_mtz(work_dir, "exptl_phases.mtz", "phased", scale=4.0)
  for name in ("acalc.mtz", "zcalc.mtz"):
    for kind in ("fc", "fc_phic", "f_no_sigmas"):
      ws._PHASE_COLUMN_CACHE.clear()
      calc = _write_mtz(work_dir, name, kind)
      for available_files in ([phased, calc, model, sequence],
                              [calc, phased, model, sequence]):
        tag = "%s %s given %s" % (kind, name, _names(available_files))
        files = ws._categorize_files(available_files)
        assert_equal(files["data_mtz"], [phased], tag + ": data_mtz")
        assert_equal(files["phased_data_mtz"], [phased],
          tag + ": phased_data_mtz")
        _check_commands(tag, available_files, files, phased, calc)
      os.remove(calc)
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_flags_only_file_is_not_the_data_file():
  """A file with R-free flags only beside the data file or the phased
  file is not in data_mtz or original_data_mtz, and phenix.refine,
  AutoSol and Phaser are given the file with the observations, whichever
  name sorts first (commands built from the categories, without the
  best-files tracker, which keeps the first data file it was given)."""
  print("Test: flags_only_file_is_not_the_data_file")
  import agent.workflow_state as ws
  work_dir = _work_dir("flags")
  if work_dir is None:
    return
  model, sequence = _model_and_sequence(work_dir)
  for data_name, data_kind in (("native.mtz", "data"),
                               ("exptl_phases.mtz", "phased")):
    # free_data.mtz: with the rules of file_categories.yaml the name puts
    # it into original_data_mtz as well
    for flags_name in ("a_flags.mtz", "rfree_flags.mtz", "free_data.mtz"):
      ws._PHASE_COLUMN_CACHE.clear()
      data = _write_mtz(work_dir, data_name, data_kind, scale=4.0)
      flags = _write_mtz(work_dir, flags_name, "flags")
      for available_files in ([data, flags, model, sequence],
                              [flags, data, model, sequence]):
        tag = "%s + %s given %s" % (
          data_name, flags_name, _names(available_files))
        files = ws._categorize_files(available_files)
        assert_equal(files["data_mtz"], [data], tag + ": data_mtz")
        assert_not_in(flags, files.get("original_data_mtz", []),
          tag + ": original_data_mtz %s" % files.get("original_data_mtz"))
        _check_commands(tag, available_files, files, data, flags)
      os.remove(data)
      os.remove(flags)
  # map coefficients labelled like R-free flags have no flags to keep:
  # the file leaves data_mtz beside the data file
  for map_name in ("a_map.mtz", "z_map.mtz"):
    ws._PHASE_COLUMN_CACHE.clear()
    data = _write_mtz(work_dir, "native.mtz", "data")
    labelled = _write_mtz(work_dir, map_name, "rfree_labelled_map_coeffs")
    for available_files in ([data, labelled], [labelled, data]):
      files = ws._categorize_files(available_files)
      assert_equal(files["data_mtz"], [data],
        "native.mtz + %s given %s: data_mtz" % (
          map_name, _names(available_files)))
    os.remove(data)
    os.remove(labelled)
  # the pruning itself, with the lists filled here
  ws._PHASE_COLUMN_CACHE.clear()
  flags = _write_mtz(work_dir, "rfree_flags.mtz", "flags")
  native = _write_mtz(work_dir, "native.mtz", "data")
  calc = _write_mtz(work_dir, "calc.mtz", "fc")
  files = {"data_mtz": [native, flags, calc],
           "original_data_mtz": [flags, native, calc],
           "phased_data_mtz": [flags]}
  ws._drop_mtz_without_observations(files)
  assert_equal(files, {"data_mtz": [native], "original_data_mtz": [native],
    "phased_data_mtz": [flags]}, "pruning of filled lists")
  # the lists named in categories are the ones changed
  files = {"data_mtz": [native, flags], "original_data_mtz": [flags],
           "other": [flags]}
  ws._drop_mtz_without_observations(files, categories=("data_mtz",))
  assert_equal(files, {"data_mtz": [native], "original_data_mtz": [flags],
    "other": [flags]}, "categories=('data_mtz',)")
  files = {"data_mtz": [native, flags]}
  ws._drop_mtz_without_observations(files)
  assert_equal(files, {"data_mtz": [native]}, "no original_data_mtz list")
  files = {"data_mtz": [native, flags]}
  ws._drop_mtz_without_observations(
    files, categories=("original_data_mtz", "data_mtz"))
  assert_equal(files, {"data_mtz": [native]},
    "no original_data_mtz list, named first in categories")
  # it does not raise on something that is not a dict of lists
  assert_equal(ws._drop_mtz_without_observations(None), None, "files=None")
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_file_without_observations_stays_without_other_data():
  """A file found to hold no observations (flags only, FC only, F without
  sigmas) stays in data_mtz when it is given alone, beside another such
  file, or beside a file that is missing or is not an MTZ file; the file
  that cannot be inspected stays too."""
  print("Test: file_without_observations_stays_without_other_data")
  import agent.workflow_state as ws
  work_dir = _work_dir("unknown")
  if work_dir is None:
    return
  missing = os.path.join(work_dir, "a_missing.mtz")
  text = os.path.join(work_dir, "a_text.mtz")
  with open(text, "w", encoding="utf-8") as f:
    f.write("not an mtz file\n")
  native = _write_mtz(work_dir, "native.mtz", "data")
  flags = _write_mtz(work_dir, "rfree_flags.mtz", "flags")
  for name, kind in (("zdata.mtz", "f_no_sigmas"), ("zcalc.mtz", "fc"),
                     ("zflags.mtz", "flags"), ("zmap.mtz", "fc_phic")):
    readable = _write_mtz(work_dir, name, kind)
    cases = [[readable], [readable, flags], [flags, readable],
             [readable, missing], [missing, readable],
             [readable, text], [text, readable]]
    for given in cases:
      ws._PHASE_COLUMN_CACHE.clear()
      tag = "%s (%s) given %s" % (name, kind, _names(given))
      files = ws._categorize_files(given)
      assert_equal(sorted(files["data_mtz"]), sorted(given),
        tag + ": data_mtz")
    for given in ([readable, native, missing], [missing, native, readable]):
      ws._PHASE_COLUMN_CACHE.clear()
      tag = "%s (%s) given %s" % (name, kind, _names(given))
      files = ws._categorize_files(given)
      assert_equal(sorted(files["data_mtz"]), sorted([native, missing]),
        tag + ": data_mtz")
    os.remove(readable)
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_files_that_stay_data():
  """Controls: files with observations stay in data_mtz, also under labels
  that the R-free rule reads as R-free (F_Rfree), and without a phase
  column iotbx did not join to an amplitude, or an HL array, they are not
  phased data, whatever else they hold."""
  print("Test: files_that_stay_data")
  import agent.workflow_state as ws
  work_dir = _work_dir("controls")
  if work_dir is None:
    return
  given = [
    _write_mtz(work_dir, "native.mtz", "data"),
    _write_mtz(work_dir, "other.mtz", "data", scale=4.0),
    _write_mtz(work_dir, "peak.mtz", "anomalous"),
    _write_mtz(work_dir, "zpairs.mtz", "anomalous_no_sigmas"),
    _write_mtz(work_dir, "xrefined.mtz", "obs_map_coeffs"),
    _write_mtz(work_dir, "xcalc.mtz", "obs_fc_phic"),
    _write_mtz(work_dir, "xjoined.mtz", "intensities_fp_phib"),
    _write_mtz(work_dir, "yjoined.mtz", "intensities_fp_phim"),
    _write_mtz(work_dir, "sample.mtz", "rfree_labelled_obs", scale=2.0),
    # amplitudes without sigmas with the R-free flags that go with
    # them: the flags can be the only ones
    _write_mtz(work_dir, "zmeasured.mtz", "f_no_sigmas_free"),
  ]
  files = ws._categorize_files(given)
  assert_equal(sorted(files["data_mtz"]), sorted(given),
    "files with observations: data_mtz")
  assert_equal(files["phased_data_mtz"], [],
    "files with observations and no unjoined phase column or HL array: "
    "phased_data_mtz")
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_phased_by_content_is_added_only():
  """Observations with PHIB or HL under a name that does not say phased
  are added to phased_data_mtz and stay in data_mtz, beside a data file
  and alone; anomalous data with old phase columns too.  A file whose
  name says phased leaves data_mtz beside a data file."""
  print("Test: phased_by_content_is_added_only")
  import agent.workflow_state as ws
  work_dir = _work_dir("neutral")
  if work_dir is None:
    return
  native = _write_mtz(work_dir, "native.mtz", "data")
  for name in ("adata.mtz", "xdata.mtz"):
    for kind in PHASED_KINDS:
      ws._PHASE_COLUMN_CACHE.clear()
      phased = _write_mtz(work_dir, name, kind, scale=4.0)
      for given in ([native, phased], [phased, native]):
        tag = "%s %s given %s" % (kind, name, _names(given))
        files = ws._categorize_files(given)
        assert_equal(files["phased_data_mtz"], [phased],
          tag + ": phased_data_mtz")
        assert_equal(files["data_mtz"], given, tag + ": data_mtz")
      files = ws._categorize_files([phased])
      assert_equal(files["phased_data_mtz"], [phased],
        "%s %s alone: phased_data_mtz" % (kind, name))
      assert_equal(files["data_mtz"], [phased],
        "%s %s alone: data_mtz" % (kind, name))
      os.remove(phased)
  # two such files and a data file: both are added, in the order given
  ws._PHASE_COLUMN_CACHE.clear()
  first = _write_mtz(work_dir, "adata.mtz", "phased")
  second = _write_mtz(work_dir, "xdata.mtz", "phased_hl")
  files = ws._categorize_files([second, native, first])
  assert_equal(files["phased_data_mtz"], [second, first],
    "two files phased by content: phased_data_mtz")
  assert_equal(files["data_mtz"], [second, native, first],
    "two files phased by content: data_mtz")
  # a name that says phased: the file leaves data_mtz, and is listed once
  ws._PHASE_COLUMN_CACHE.clear()
  named = _write_mtz(work_dir, "my_phases.mtz", "phased")
  for given in ([native, named], [named, native]):
    files = ws._categorize_files(given)
    tag = "my_phases.mtz given %s" % _names(given)
    assert_equal(files["phased_data_mtz"], [named], tag + ": phased_data_mtz")
    assert_equal(files["data_mtz"], [native], tag + ": data_mtz")
  # a phased file whose name says phased beside a file that cannot be
  # inspected and whose name also says phased: both stay in data_mtz
  ws._PHASE_COLUMN_CACHE.clear()
  solve = os.path.join(work_dir, "b_solve.hkl")
  with open(solve, "w", encoding="utf-8") as f:
    f.write("   1   0   0   100.0     5.0\n")
  for given in ([named, solve], [solve, named]):
    files = ws._categorize_files(given)
    tag = "given %s" % _names(given)
    assert_equal(files["data_mtz"], given, tag + ": data_mtz")
    assert_equal(sorted(files["phased_data_mtz"]), sorted(given),
      tag + ": phased_data_mtz")
  shutil.rmtree(work_dir)
  print("  PASSED")


def _write_text_like_mtz(work_dir, name, joined=False):
  """An MTZ file with one reflection whose bytes can be read as UTF-8
  text in which PHIB is a word: FP,SIGFP,PHIB,FOM (observations and
  phases), or with joined=True I,SIGI,FP,PHIB (observations and map
  coefficients)."""
  from cctbx import crystal, miller
  from cctbx.array_family import flex
  symmetry = crystal.symmetry((30, 40, 50, 90, 90, 90), "P212121")
  one = miller.set(symmetry, flex.miller_index([(2, 2, 2)]),
                   anomalous_flag=False)
  observations = one.array(data=flex.double([2.0]),
                           sigmas=flex.double([2.0]))
  if joined:
    dataset = observations.set_observation_type_xray_intensity(
      ).as_mtz_dataset(column_root_label="I")
    dataset.add_miller_array(one.array(data=flex.double([2.0])),
      column_root_label="FP", column_types="F")
  else:
    dataset = observations.set_observation_type_xray_amplitude(
      ).as_mtz_dataset(column_root_label="FP")
  dataset.add_miller_array(one.array(data=flex.double([2.0])),
    column_root_label="PHIB", column_types="P")
  if not joined:
    dataset.add_miller_array(one.array(data=flex.double([0.5])),
      column_root_label="FOM", column_types="W")
  path = os.path.join(work_dir, name)
  dataset.mtz_object().write(path)
  return path


def test_readable_mtz_is_decided_by_content():
  """The ASCII header heuristic is not used for a readable MTZ file whose
  bytes read as text with the word PHIB: beside a data file, one with
  observations and phases is added to phased_data_mtz by its content and
  stays in data_mtz; one with observations and map coefficients stays in
  data_mtz and is not phased data.  An .hkl text file with a PHIB column
  label is still promoted by the heuristic and leaves data_mtz beside a
  data file."""
  print("Test: readable_mtz_is_decided_by_content")
  import agent.workflow_state as ws
  work_dir = _work_dir("text_like")
  if work_dir is None:
    return
  native = _write_mtz(work_dir, "native.mtz", "data")
  text_like = _write_text_like_mtz(work_dir, "text_like.mtz")
  assert_equal(ws._ascii_phase_heuristic(text_like), True,
    "the heuristic finds PHIB in %s" % text_like)
  assert_equal(ws._mtz_has_phase_columns(text_like), True,
    "observations and phases in %s" % text_like)
  joined = _write_text_like_mtz(work_dir, "joined.mtz", joined=True)
  assert_equal(ws._ascii_phase_heuristic(joined), True,
    "the heuristic finds PHIB in %s" % joined)
  assert_equal(ws._mtz_has_phase_columns(joined), False,
    "observations and map coefficients in %s" % joined)
  hkl = os.path.join(work_dir, "x.hkl")
  with open(hkl, "w", encoding="utf-8") as f:
    f.write("H K L FP SIGFP PHIB FOM\n   1   0   0   100.0   5.0   45.0"
            "   0.5\n")
  for given in ([native, text_like], [text_like, native]):
    ws._PHASE_COLUMN_CACHE.clear()
    files = ws._categorize_files(given)
    tag = "given %s" % _names(given)
    assert_equal(files["data_mtz"], given, tag + ": data_mtz")
    assert_equal(files["phased_data_mtz"], [text_like],
      tag + ": phased_data_mtz")
  for given in ([native, joined], [joined, native]):
    ws._PHASE_COLUMN_CACHE.clear()
    files = ws._categorize_files(given)
    tag = "given %s" % _names(given)
    assert_equal(files["data_mtz"], given, tag + ": data_mtz")
    assert_equal(files["phased_data_mtz"], [], tag + ": phased_data_mtz")
  for given in ([native, hkl], [hkl, native]):
    ws._PHASE_COLUMN_CACHE.clear()
    files = ws._categorize_files(given)
    tag = "given %s" % _names(given)
    assert_equal(files["data_mtz"], [native], tag + ": data_mtz")
    assert_equal(files["phased_data_mtz"], [hkl], tag + ": phased_data_mtz")
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_promotion_twice_gives_the_same_result():
  """_resolve_phased_promotions called again on its own result changes
  nothing: a file added by its content stays in data_mtz, a file whose
  name says phased stays out of it."""
  print("Test: promotion_twice_gives_the_same_result")
  import copy
  import agent.workflow_state as ws
  work_dir = _work_dir("twice")
  if work_dir is None:
    return
  native = _write_mtz(work_dir, "native.mtz", "data")
  neutral = _write_mtz(work_dir, "xdata.mtz", "phased_hl", scale=4.0)
  named = _write_mtz(work_dir, "my_phases.mtz", "phased", scale=2.0)
  flags = _write_mtz(work_dir, "rfree_flags.mtz", "flags")
  for given in ([native, neutral], [neutral, native],
                [native, named, neutral], [neutral, named, flags], [neutral]):
    ws._PHASE_COLUMN_CACHE.clear()
    files = ws._categorize_files(given)
    once = copy.deepcopy(files)
    tag = "given %s" % _names(given)
    assert_in(neutral, files["data_mtz"], tag + ": data_mtz %s" % _names(
      files["data_mtz"]))
    for n_call in (2, 3):
      ws._resolve_phased_promotions(files)
      assert_equal(files, once, "%s: call %d" % (tag, n_call))
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_phased_by_name():
  """_phased_by_name follows the patterns and excludes of phased_data_mtz
  in file_categories.yaml, and is False for a path it cannot use."""
  print("Test: phased_by_name")
  import agent.workflow_state as ws
  for path, expected in (("/a/my_phases.mtz", True), ("PHASER.1.mtz", True),
                         ("b_solve.hkl", True), ("/a/xdata.mtz", False),
                         ("/x_phases/xdata.mtz", False),
                         ("x_phases_map_coeffs.mtz", False),
                         (None, False), ("", False)):
    assert_equal(ws._phased_by_name(path), expected,
      "_phased_by_name(%r)" % (path,))
  print("  PASSED")


def test_files_here_with_files_local_false():
  """files_local=False (server mode) with paths that are files here: the
  categories are the ones of the code before MTZ facts were used (no
  file added by content, R-free flags and FC files kept, FC counted as
  other data, the ASCII heuristic tried for every file)."""
  print("Test: files_here_with_files_local_false")
  import agent.workflow_state as ws
  work_dir = _work_dir("server")
  if work_dir is None:
    return
  native = _write_mtz(work_dir, "native.mtz", "data")
  flags = _write_mtz(work_dir, "rfree_flags.mtz", "flags")
  calc = _write_mtz(work_dir, "zcalc.mtz", "fc")
  neutral = _write_mtz(work_dir, "xdata.mtz", "phased_hl", scale=4.0)
  named = _write_mtz(work_dir, "my_phases.mtz", "phased", scale=2.0)
  text_like = _write_text_like_mtz(work_dir, "text_like.mtz")
  calc_named = _write_mtz(work_dir, "calc_phases.mtz", "fc_phic")
  # given: (data_mtz, phased_data_mtz)
  cases = [
    ([native, flags, calc, neutral, named],
     ([native, flags, calc, neutral], [named])),
    ([named, neutral, calc, flags, native],
     ([neutral, calc, flags, native], [named])),
    ([flags, native], ([flags, native], [])),
    ([neutral, native], ([neutral, native], [])),
    ([neutral], ([neutral], [])),
    ([named, calc], ([calc], [named])),
    ([named, flags], ([named, flags], [named])),
    ([native, text_like], ([native], [text_like])),
    ([calc, text_like], ([calc], [text_like])),
    ([text_like, calc_named], ([calc_named], [calc_named, text_like])),
  ]
  for given, (data, phased) in cases:
    ws._PHASE_COLUMN_CACHE.clear()
    files = ws._categorize_files(given, files_local=False)
    tag = "files_local=False, given %s" % _names(given)
    assert_equal(files["data_mtz"], data, tag + ": data_mtz")
    assert_equal(files["phased_data_mtz"], phased, tag + ": phased_data_mtz")
  # the column-type rule used there, for paths that cannot be read
  for path in (os.path.join(work_dir, "missing.mtz"), None, "", "\0"):
    assert_equal(ws._mtz_without_amplitude_columns(path), False,
      "_mtz_without_amplitude_columns, path %r" % (path,))
  # the flag as detect_workflow_state passes it on, both ways
  given = [native, flags, neutral]
  for files_local, data, phased in ((False, given, []),
                                    (True, [native, neutral], [neutral])):
    ws._PHASE_COLUMN_CACHE.clear()
    files = ws.detect_workflow_state(
      [], given, files_local=files_local)["categorized_files"]
    tag = "detect_workflow_state, files_local=%s" % files_local
    assert_equal(files["data_mtz"], data, tag + ": data_mtz")
    assert_equal(files["phased_data_mtz"], phased, tag + ": phased_data_mtz")
  shutil.rmtree(work_dir)
  print("  PASSED")


def test_paths_not_on_disk_are_classified_by_name():
  """Control (server mode): for paths that are not on this disk nothing
  can be inspected, and the categories are the ones the names give."""
  print("Test: paths_not_on_disk_are_classified_by_name")
  import agent.workflow_state as ws
  ws._PHASE_COLUMN_CACHE.clear()
  folder = os.path.join(os.getcwd(), "tst_data_file_kinds_not_made")
  assert not os.path.exists(folder), folder
  native, flags, calc, neutral, named = [
    os.path.join(folder, name) for name in (
      "native.mtz", "rfree_flags.mtz", "zcalc.mtz", "xdata.mtz",
      "my_phases.mtz")]
  for given in ([native, flags, calc, neutral, named],
                [named, neutral, calc, flags, native]):
    files = ws._categorize_files(given, files_local=False)
    tag = "given %s" % _names(given)
    assert_equal(files["data_mtz"], [f for f in given if f != named],
      tag + ": data_mtz")
    assert_equal(files["phased_data_mtz"], [named], tag + ": phased_data_mtz")
    assert_equal(files.get("original_data_mtz", []), [],
      tag + ": original_data_mtz")
  for given in ([flags], [named]):
    files = ws._categorize_files(given, files_local=False)
    assert_equal(files["data_mtz"], given,
      "given %s: data_mtz" % _names(given))
  print("  PASSED")


# =============================================================================
# RUN ALL TESTS
# =============================================================================

def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
