"""
Command Builder - Unified Command Generation for PHENIX AI Agent.

This module consolidates all command generation logic into a single entry point.

Usage:
    from libtbx.langchain.agent.command_builder import CommandBuilder, CommandContext

    builder = CommandBuilder()
    context = CommandContext.from_state(state)
    command = builder.build("phenix.refine", available_files, context)

Pipeline:
    1. _select_files()     - Choose input files based on priorities
    2. _build_strategy()   - Build strategy flags from context/LLM hints
    3. _apply_invariants() - Apply program-specific rules and auto-fills
    4. _assemble_command() - Build final command string
"""

from __future__ import absolute_import, division, print_function

import fnmatch
import os
import re
import shlex
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any, Tuple

try:
  from libtbx.langchain.agent.file_utils import matches_exclude_pattern
except ImportError:
  from agent.file_utils import matches_exclude_pattern

try:
  from libtbx.langchain.utils.run_utils import _coerce_resolution
except ImportError:
  from utils.run_utils import _coerce_resolution

# Centralized pattern utilities
from libtbx.langchain.agent.pattern_manager import extract_cycle_number, extract_all_numbers

# Silence unused import warning - Tuple is used in type hints
assert Tuple is not None

# Import registry for YAML access
from libtbx.langchain.agent.program_registry import (
  ProgramRegistry, _quote_if_needed)


# =============================================================================
# EXCLUDE PATTERNS HELPER (v119.H12 — consolidation of H10's closure)
# =============================================================================
# H10 introduced a closure `_matches_exclude_patterns_h10` defined inside
# `_find_file_for_slot` (now `_find_one_file_for_slot`) and applied at 7 sites there, plus a direct call
# in `_select_files` (line 698) using `matches_exclude_pattern` because
# the closure wasn't in scope.  H12 consolidates these into a single
# module-level helper for consistency and DRY.
#
# Design choice (per Gemini's H12 plan review): the helper accepts the
# raw exclude_patterns list, not the input_def dict.  This decouples
# the helper from the program-registry schema and seamlessly handles
# `_select_files`'s call site (which has the list, not a wrapping dict
# in scope).  Within `_find_one_file_for_slot` the list is extracted once
# at the top of the function, restoring the closure's micro-perf
# property (one dict lookup, not seven).
#
# Sense-inversion: the closure returned True if the file MATCHED the
# patterns (i.e., should be rejected).  This helper returns True if
# the file PASSES (i.e., is NOT rejected).  Call-site reads more
# naturally as `if not _file_passes_exclude_patterns(f, excl): continue`.

# The characters of a file path that later steps can read without
# quotes: word characters, ".", "-", folder separators and a drive colon
# (the graph's validation and the client read the files a command names
# as runs of these characters).  Whether a path of these characters is
# read whole is checked separately (read_whole_from_command).
_PLAIN_FILE_PATH = re.compile(r"^[\w./\\:-]+$")

# The file names the graph's validation (graph_nodes.validate) finds in a
# command: it looks each one up, by its base name, among the client's files.
# (One pattern, used here and by that validation.)
VALIDATED_FILE_NAME = re.compile(
  r"[\w\-\.\/]+\.(?:pdb|mtz|fa|fasta|seq|cif|mrc|ccp4|map)\b", re.IGNORECASE)


def read_whole_from_command(path):
  """
  Say whether a file path is read from a command as that one file.

  Parameters
  ----------
  path : str
    A file path, as the client gave it.

  Returns
  -------
  bool
    True if every later step reads the path whole: it is a plain path
    (_PLAIN_FILE_PATH), and each file name the graph's validation finds
    in it has the file's own base name.  (On the server "/in/chain:b.seq"
    and "/in/chain\\b.seq" are plain, but validation finds "b.seq" in
    them, which is not one of the client's files.)
  """
  if not _PLAIN_FILE_PATH.match(path):
    return False
  name = os.path.basename(path)
  return all(os.path.basename(found) == name
             for found in VALIDATED_FILE_NAME.findall(path))


def _read_as_file_is(path, chosen):
  """Say whether a command carries path as well as it carries chosen: a
  path read whole (read_whole_from_command), or, when chosen is not such
  a path, a file with a plain name in the folder of chosen."""
  if read_whole_from_command(path):
    return True
  if read_whole_from_command(chosen):
    return False
  return os.path.dirname(path) == os.path.dirname(chosen) and \
    read_whole_from_command(os.path.basename(path)) and \
    read_whole_from_command(os.path.basename(chosen))


def capability_list(value):
  """
  The client's capability names.

  Parameters
  ----------
  value : object
    The client_capabilities field of session_info, as received.

  Returns
  -------
  list of str
    The names ([] for anything that is not a list or tuple: an old
    client sends none).
  """
  if not isinstance(value, (list, tuple)):
    return []
  return [v for v in value if isinstance(v, str)]


def _merge_by_path(first, more):
  """first, then each file of more not already there (compared by real
  path)."""
  out = list(first)
  seen = set(os.path.realpath(f) for f in out)
  for f in more:
    r = os.path.realpath(f)
    if r not in seen:
      out.append(f)
      seen.add(r)
  return out


def _file_passes_exclude_patterns(file_path, exclude_patterns):
  """Return True if file_path is NOT rejected by exclude_patterns.

  An empty patterns list always returns True (nothing to reject).
  Patterns are matched against the basename via the word-boundary
  semantics in agent/file_utils.py::matches_exclude_pattern; see
  tests/tst_autosol_bugs.py::test_bug11_matches_exclude_pattern_semantics
  for the pinned behavior of that function.

  Args:
    file_path: path or basename of the candidate file
    exclude_patterns: list of pattern strings (may be empty)

  Returns:
    bool: True if the file passes (should NOT be rejected),
      False if any pattern matches the basename.
  """
  if not exclude_patterns:
    return True
  return not matches_exclude_pattern(
    os.path.basename(file_path), exclude_patterns)


def _slot_takes_file_name(file_path, extensions, exclude_patterns):
  """Return True if file_path has one of the slot's extensions and is
  not rejected by its exclude_patterns (_file_passes_exclude_patterns)."""
  return (any(file_path.lower().endswith(ext) for ext in extensions)
          and _file_passes_exclude_patterns(file_path, exclude_patterns))


def _is_same_existing_file(path_1, path_2):
  """Return True if both paths exist here and are one file (for example a
  link and its target).  False when either cannot be looked up (missing,
  not a path, or in a folder that cannot be searched).  The contents are
  not read."""
  try:
    return os.path.samefile(path_1, path_2)
  except (OSError, TypeError, ValueError):
    return False


def _is_recovery_file(file_path, recovery_file, recovery_file_is_available):
  """Return True if file_path is the file a recovery was recorded for.

  When the recorded path is itself one of the available files, only that
  path, or another name for the same existing file (a link), is the file:
  another available file with the same basename is a different file.
  Otherwise (the recovery was recorded under another spelling of the
  path, or a bare name) basenames are compared.

  Args:
    file_path: path of a candidate or selected file
    recovery_file: key of an entry of recovery_strategies
    recovery_file_is_available: whether recovery_file is one of the
      available files

  Returns:
    bool
  """
  if file_path == recovery_file:
    return True
  if _is_same_existing_file(file_path, recovery_file):
    return True
  if recovery_file_is_available:
    return False
  return os.path.basename(file_path) == os.path.basename(recovery_file)


# =============================================================================
# COMMAND CONTEXT
# =============================================================================

@dataclass
class CommandContext:
  """
    All context needed for command generation.

    This consolidates all the scattered context that was previously passed
    as separate parameters (best_files, rfree_mtz, context dict, etc.)
    """

  # Cycle info
  cycle_number: int = 1

  # Experiment info
  experiment_type: str = ""  # 'xray' or 'cryoem'
  resolution: Optional[float] = None

  # File tracking
  best_files: Dict[str, str] = field(default_factory=dict)
  rfree_mtz: Optional[str] = None  # Locked R-free MTZ (X-ray only)
  rfree_resolution: Optional[float] = None  # Resolution at which R-free flags were generated (if limited)
  categorized_files: Dict[str, List[str]] = field(default_factory=dict)

  # Workflow info
  workflow_state: str = ""
  history: List[Dict] = field(default_factory=list)

  # LLM suggestions (optional - used when LLM provides hints)
  llm_files: Optional[Dict[str, Any]] = None  # {slot: path} from LLM
  llm_strategy: Optional[Dict[str, Any]] = None  # {flag: value} from LLM

  # Error recovery strategies (file-keyed)
  # Format: {file_path: {flags: {...}, program_scope: [...], reason: "...",
  #                       selected_label: "...", selected_label_pair: "..."}}
  recovery_strategies: Dict[str, Dict] = field(default_factory=dict)

  # User directives (program_settings, constraints, etc.)
  directives: Dict[str, Any] = field(default_factory=dict)

  # Pre-extracted HETATM residues from best model (for polder selection
  # on server where client PDB files are not on disk).
  # Format: [[chain, resseq, resname], ...]
  model_hetatm_residues: Optional[List] = None

  # Whether files are on the local filesystem (False = server mode).
  # When False, skip all disk I/O for client files (content guards,
  # file reading, etc.) — they will always fail.
  files_local: bool = True

  # Logging callback
  log: Any = None  # Callable for logging, or None

  # v119.H16.2: MTZ column structure for the currently-selected data MTZ.
  # Populated by inspect_mtz() (see agent/mtz_inspector.py).  Consumed
  # by the auto_fill_obs_labels invariant branch in _apply_invariants().
  # Shape: {"merged_intensities": [...], "merged_amplitudes": [...],
  #         "anomalous_intensities": [...], "anomalous_amplitudes": [...],
  #         "rfree_label": str|None, "is_multi_array": bool}
  # None when cctbx is unavailable, MTZ isn't readable, or the data MTZ
  # hasn't been selected yet.
  #
  # IMPORTANT: this field is appended at the END of the dataclass field
  # list to preserve POSITIONAL construction compatibility for any code
  # that builds CommandContext with positional args.  Inserting in the
  # middle of the field list breaks such callers — see the H16 → H16.2
  # bug-fix history.
  mtz_inspection: Optional[Dict[str, Any]] = None

  # v120: client-extracted R-free presence for the INPUT data MTZ, shipped in
  # session_info (see ai_agent.py + the api_client/run_ai_agent plumbing).  The
  # server cannot read client file paths (files_local=False), so it cannot inspect
  # the MTZ itself; the client inspects it where the file is local and ships this
  # fact.  Tri-state:
  #   True  -> input data MTZ confirmed to contain an R-free array
  #   False -> input data MTZ confirmed to have NO R-free array
  #   None  -> undetermined (old client that doesn't ship it, non-X-ray, or an
  #            inspection failure).  Consumed by _input_mtz_rfree_state(); the
  #            generate decision treats None CONSERVATIVELY (does not generate).
  # Appended at the END of the field list to preserve positional-construction
  # compatibility (same rule as mtz_inspection above).
  input_mtz_has_rfree: Optional[bool] = None

  # v120.2: per-file R-free map, client-extracted for every local MTZ (original
  # inputs AND intermediate outputs, e.g. PHASER.1.mtz): {mtz path: bool or
  # None} (mtz_inspector.rfree_map_for_files); older clients send
  # {mtz_basename: bool}.  The generate guard looks up the SELECTED data MTZ
  # here (mtz_inspector.rfree_map_entry), giving a per-file answer that is
  # identical server- and client-side (the map travels in session_info).  This
  # supersedes the original-input-only input_mtz_has_rfree scalar for the
  # actually-refined file.  None/absent -> fall back to the scalar / lock.
  # Appended at the END for positional-construction compatibility.
  mtz_rfree_map: Optional[Dict[str, Any]] = None

  def file_preferences(self) -> Dict[str, Any]:
    """Return directives.file_preferences dict (empty dict if not set)."""
    return self.directives.get("file_preferences", {}) if self.directives else {}

  def excluded_files(self) -> List[str]:
    """Return list of basenames/paths explicitly excluded by the user."""
    return self.file_preferences().get("exclude", [])

  # Capability names the client declared (session_info, protocol 11).
  # A slot with multiple_with_capability gets every file only for a client
  # that declared that capability.
  client_capabilities: Optional[List[str]] = None

  @classmethod
  def from_state(cls, state: dict) -> 'CommandContext':
    """
        Create context from graph state dict.

        Args:
            state: Graph state dictionary containing session_info, workflow_state, etc.

        Returns:
            CommandContext instance
        """
    session_info = state.get("session_info", {})
    workflow_state = state.get("workflow_state", {})

    # Get resolution from multiple sources, coercing each to a sane float so a
    # stringized value (e.g. from JSON round-trip or history parsing) cannot
    # crash the downstream auto-fill `round(context.resolution, 1)` /
    # `"%.1f" % context.resolution` in _apply_invariants.  _coerce_resolution is
    # the shared coercion+range-guard primitive (see utils/run_utils.py); it
    # returns None for None/0.0/non-numeric/out-of-range, so the `or` chain skips
    # to the next source exactly as before.
    resolution = (
      _coerce_resolution(state.get("session_resolution")) or
      _coerce_resolution(state.get("resolution")) or
      _coerce_resolution(workflow_state.get("resolution"))
    )

    # v118.F1: prefer session-locked experiment_type (set after first
    # successful program; see programs/ai_agent.py:5009).  Fall back
    # to the workflow-state-inferred value, which is populated for
    # cycle 1 based on input file extensions and workflow context.
    # Without this fallback, cycle-1 BUILD sees experiment_type=""
    # and downstream guards like the R-free auto-fill (line ~2144)
    # would silently skip.  Mirrors the resolution-fallback pattern
    # immediately above.
    experiment_type = (
      session_info.get("experiment_type", "")
      or workflow_state.get("experiment_type", "")
    )

    # v119.H16: Inspect the selected data MTZ for column structure.
    # When the MTZ contains multiple suitable observation arrays, the
    # auto_fill_obs_labels invariant uses this info to inject the
    # correct obs_labels= flag.  A precomputed value cached on `state`
    # (same-request memoization) takes precedence; otherwise we run
    # cctbx inspection lazily from the selected data MTZ.
    # All failure paths return None (no inspection → no injection).
    #
    # Note: mtz_inspection is SERVER-COMPUTED data, derived here from
    # the selected data MTZ.  It is intentionally NOT read from the
    # client session_info dict and is therefore NOT a registered field
    # in the client/server contract (agent/contract.py).  The only
    # cache source is `state` (set by a prior call within the same
    # request); absent that, we compute it fresh below.
    mtz_inspection = state.get("mtz_inspection")
    if mtz_inspection is None:
      try:
        data_mtz = (session_info.get("best_files", {})
                    .get("data_mtz"))
        if data_mtz:
          try:
            from libtbx.langchain.agent.mtz_inspector \
              import inspect_mtz
          except ImportError:
            from agent.mtz_inspector import inspect_mtz
          mtz_inspection = inspect_mtz(data_mtz)
      except Exception:
        mtz_inspection = None

    return cls(
      cycle_number=state.get("cycle_number", 1),
      experiment_type=experiment_type,
      resolution=resolution,
      best_files=session_info.get("best_files", {}),
      rfree_mtz=session_info.get("rfree_mtz"),
      rfree_resolution=session_info.get("rfree_resolution"),
      categorized_files=workflow_state.get("categorized_files", {}),
      workflow_state=workflow_state.get("state", ""),
      history=state.get("history", []),
      llm_files=state.get("corrected_files"),  # From LLM after path correction
      llm_strategy=state.get("strategy"),  # From LLM
      recovery_strategies=session_info.get("recovery_strategies", {}),
      directives=state.get("directives", {}),
      model_hetatm_residues=session_info.get("model_hetatm_residues"),
      files_local=state.get("files_local", True),
      client_capabilities=capability_list(
        session_info.get("client_capabilities", [])),
      mtz_inspection=mtz_inspection,
      # v120: client-extracted R-free presence for the input data MTZ (tri-state).
      # Same plumbing pattern as model_hetatm_residues / unplaced_model_cell.
      input_mtz_has_rfree=session_info.get("input_mtz_has_rfree"),
      # v120.2: per-file R-free map for the actually-selected data MTZ.
      mtz_rfree_map=session_info.get("mtz_rfree_map"),
    )

  def _log(self, msg: str):
    """Log a message if logging is enabled."""
    if self.log:
      self.log(msg)


# =============================================================================
# COMMAND BUILDER
# =============================================================================

# A strategy key selects an array of the X-ray data file by its label
# when its name ends with one of these PHIL names (as
# command_postprocessor reads label settings: by the last component) ...
DATA_LABEL_KEY_ENDINGS = ("obs_labels", "labels", "labels.name")
# ... and what stands before that is nothing (a short name) or ends with
# one of these scopes.  A label in another scope belongs to another
# input (experimental_phases.labels, neutron_data.labels) or to the
# R-free flags (xray_data.r_free_flags.label).
DATA_LABEL_SCOPES = ("xray_data", "miller_array")


# Settings of the R-free flags that hold for one file only: the PHIL
# names in the scope r_free_flags (xray_data.r_free_flags.label,
# xray_data.r_free_flags.test_flag_value, with or without the scopes
# before).
XRAY_FLAG_SCOPE = ("xray_data", "r_free_flags")


def _xray_flag_setting_name(key):
  """Return the last part of a strategy key in the scope of the R-free
  flags of the X-ray data (XRAY_FLAG_SCOPE; with or without scopes
  before it), in lower case: "test_flag_value", "file_name", ...  None
  for another key (also for the flags of the neutron data).

  Parameters
  ----------
  key : str
    A strategy key (dotted PHIL path).

  Returns
  -------
  str or None
  """
  if not isinstance(key, str):
    return None
  parts = key.strip().lower().split(".")
  if len(parts) >= 3 and tuple(parts[-3:-1]) == XRAY_FLAG_SCOPE:
    return parts[-1]
  return None


def _phil_true(value):
  """Say whether value is a spelling PHIL reads as true.

  Parameters
  ----------
  value : object
    A setting's value.

  Returns
  -------
  bool
  """
  return str(value).strip().lower() in ("true", "yes", "on", "1")


def _whole_number(value):
  """Return value as an int when it is a whole number as phenix.refine
  reads one ("3", "3." and "3.0" are 3), else None (also for nan, inf
  and what is no number).

  Parameters
  ----------
  value : object
    A strategy value.

  Returns
  -------
  int or None
  """
  try:
    number = float(str(value).strip().strip("'\"").strip())
    if number != int(number):
      return None
    return int(number)
  except (TypeError, ValueError, OverflowError):
    return None


def _switch_is_off(text):
  """Say whether a PHIL switch value is off, read as phenix.refine reads
  it (a libtbx.phil bool: "False", "no", "off", "0" and "None" are off,
  in any case).

  Parameters
  ----------
  text : str
    The value as written.

  Returns
  -------
  bool or None
    True when it is off (False or None), False when it is on (also
    Auto), None when it cannot be read or libtbx.phil is missing.
  """
  try:
    import libtbx.phil
  except ImportError:
    return None
  try:
    master = libtbx.phil.parse("switch = None\n  .type = bool")
    value = master.fetch(
      libtbx.phil.parse("switch = %s" % text)).extract().switch
  except Exception:
    return None
  return value is None or value is False


def _test_flag_values_that_cannot_work(strategy, flags_found, lock_file,
                                       flag_array_count,
                                       found_in_replaced):
  """Return the keys of the xray_data.r_free_flags.test_flag_value
  settings in strategy that stop phenix.refine on the locked file and
  without which it finds the flags.

  Nothing is returned (nothing is judged) when the value is not a whole
  number, when it is given twice with different values, and when the
  strategy also has xray_data.r_free_flags.file_name that names
  another file than lock_file (nothing is assumed then),
  .disable_suitability_test or .ignore_r_free_flags.  The label
  setting is not looked at: phenix.refine does not select the flags
  with it (get_fmodel of iotbx/data_manager/common.py sets the label
  to None before it asks for the flags).

  Parameters
  ----------
  strategy : dict
    The strategy.
  flags_found : callable
    Called with a test flag value (int) or None; returns True, False
    or None, as mtz_inspector.rfree_flags_found answers for the locked
    file.
  lock_file : str
    The absolute path of the locked file.
  flag_array_count : callable
    Called without arguments; returns the number of arrays of the
    locked file that can be its flags
    (mtz_inspector.rfree_flag_array_count).  A value is
    returned only when that number is 1: with more, phenix.refine
    without the value could take another array than the session's.
  found_in_replaced : callable
    Called with the test flag value (int); returns True when flags are
    found with it in a data file that the locked file replaced.  A
    value is returned only then: the value was made for that
    file.  A value that fits neither file is left to stop phenix.refine.

  Returns
  -------
  list of str
    Strategy keys, sorted.
  """
  keys = []
  number = None
  for key in strategy:
    name = _xray_flag_setting_name(key)
    if name in ("file_name", "disable_suitability_test",
                "ignore_r_free_flags"):
      text = str(strategy[key]).strip().strip("'\"")
      # (not set: empty or None; a switch that is off as
      # libtbx.phil reads it; a file name that is the locked file
      # itself)
      if text.lower() in ("", "none"):
        continue
      if name == "file_name":
        if os.path.abspath(text) == lock_file:
          continue
      elif _switch_is_off(text) is True:
        continue
      return []
    elif name == "test_flag_value":
      value = _whole_number(strategy[key])
      if value is None or (keys and value != number):
        return []
      number = value
      keys.append(key)
  # (with one flag array, flags_found(None) is not always True: the
  # routine can take a value that no reflection has)
  if (keys and flags_found(number) is False
      and flags_found(None) is True
      and flag_array_count() == 1
      and found_in_replaced(number) is True):
    return sorted(keys)
  return []


def _label_selects_one_array(label, inspection, columns=False):
  """Say whether label selects one data array of an inspected MTZ
  file, by the rule of iotbx.reflection_file_utils.label_table.

  Each array's label string (as "FOBS,SIGFOBS") gets a score: 0 when
  label is not in it; 1 when it is in it without regard to case; 2
  when it is in it as written; 3 when it is also a column name.  The
  highest score must belong to one array: what fits two arrays alike
  selects none.

  Parameters
  ----------
  label : str
    A label as a setting gives it; quotes around it are not regarded.
  inspection : dict or None
    The inspection (mtz_inspector.inspect_mtz): its lists hold the
    label strings of the data arrays.
  columns : bool, optional
    True: label counts for an array only when each of its parts
    (between commas) is a column name of the array, without regard
    to case.  A part of a column name ("HLA" in "F_HLA") then
    selects nothing.

  Returns
  -------
  bool
  """
  label = str(label).strip().strip("'\"")
  arrays = set()
  for value in (inspection or {}).values():
    if isinstance(value, list):
      for labels in value:
        arrays.add(str(labels))
  scores = []
  for labels in arrays:
    if not label or label.lower() not in labels.lower():
      scores.append(0)
    elif columns and not set(label.lower().split(",")).issubset(
        labels.lower().split(",")):
      scores.append(0)
    elif label not in labels:
      scores.append(1)
    elif label in labels.split(","):
      scores.append(3)
    else:
      scores.append(2)
  return bool(scores) and max(scores) > 0 \
    and scores.count(max(scores)) == 1


def _is_data_label_key(key):
  """True if the strategy key is a setting that selects an array of the
  X-ray data file by its label (DATA_LABEL_KEY_ENDINGS,
  DATA_LABEL_SCOPES).

  Args:
    key: a strategy key (short name or dotted PHIL path)

  Returns:
    bool
  """
  if not isinstance(key, str):
    return False
  parts = key.strip().lower().split(".")
  for ending in DATA_LABEL_KEY_ENDINGS:
    ending_parts = ending.split(".")
    if parts[-len(ending_parts):] != ending_parts:
      continue
    scope = parts[:-len(ending_parts)]
    if not scope or scope[-1] in DATA_LABEL_SCOPES:
      return True
  return False


class CommandBuilder:
  """
    Single entry point for all command generation.

    This replaces the fragmented system of:
    - template_builder.build_command()
    - template_builder.build_command_for_program()
    - program_registry.build_command()
    - graph_nodes file selection logic

    Usage:
        builder = CommandBuilder()
        context = CommandContext.from_state(state)
        command = builder.build("phenix.refine", available_files, context)

        # Get file selection details (for event logging)
        selections = builder.get_selection_details()
    """

  @staticmethod
  def _best_path(value):
    """
        Safely extract a single path string from a best_files value.

        best_files values are normally strings, but a client may store
        multi-file entries (e.g. half_map) as a list.  All single-file
        slots should use only the first element in that case; multi-file
        slots (half_map) bypass best_files lookup entirely via the
        specific_subcategories guard, so they never reach this helper.

        Returns None if value is falsy or an empty list.
        """
    if not value:
      return None
    if isinstance(value, list):
      return value[0] if value else None
    return value

  def _file_is_available(self, path):
    """
        Check if a file path is known to be available.

        Replaces os.path.exists() for file-availability guards throughout
        the command builder.  This is critical for server execution where
        client file paths are not on the local filesystem, causing
        os.path.exists() to always return False and silently skipping
        best_files, rfree_mtz, and other validated file selections.

        The check uses basename membership in available_files (set at the
        start of build()) plus a fallback to os.path.exists() for paths
        not in the set (e.g., companion files discovered on the client).

        Args:
            path: File path to check

        Returns:
            bool: True if the file is known to be available
        """
    if not path:
      return False
    bn = os.path.basename(str(path))
    if bn in self._available_basenames:
      return True
    # Fallback: disk check (works on client, no-op on server)
    return os.path.exists(str(path))

  # Map input slot names to best_files categories
  SLOT_TO_BEST_CATEGORY = {
    "model": "model",
    "pdb_file": "model",
    "map": "map",
    "full_map": "map",
    "data_mtz": "data_mtz",
    "map_coeffs_mtz": "map_coeffs_mtz",
    "hkl_file": "data_mtz",
    "data": "data_mtz",
    "sequence": "sequence",
    "seq_file": "sequence",
    "ligand_cif": "ligand_cif",
    "ligand": "ligand_cif",
  }

  # Slot name aliases - maps common LLM names to canonical program input names
  # When the LLM uses "data", we should match it to the "data_mtz" input slot
  SLOT_ALIASES = {
    "data": "data_mtz",
    "hkl_file": "data_mtz",
    "mtz": "data_mtz",          # Old name maps to new
    "pdb": "model",
    "pdb_file": "model",
    "seq_file": "sequence",
    "ligand": "ligand_cif",
    "ligand_file": "ligand",
    "map_file": "map",
    "full_map": "map",
  }

  # Parameter name each program uses for specifying data labels from an MTZ file.
  # When a recovery strategy identifies the correct label (e.g., "FTOXD3"),
  # we need to know which parameter to set for the current program.
  #
  # All PHENIX programs follow the pattern: <scope>.input.xray_data.obs_labels
  # The parameter always takes just the main label name (e.g., "FTOXD3"),
  # not the F,SIGF pair. PHENIX finds the sigma column automatically.
  #
  # Loaded from: knowledge/recoverable_errors.yaml data_label_parameters
  _data_label_cache = None

  @classmethod
  def _get_data_label_parameters(cls):
    """Load data label parameters from YAML (cached)."""
    if cls._data_label_cache is None:
      try:
        try:
          from libtbx.langchain.knowledge.yaml_loader import load_recoverable_errors
        except ImportError:
          from knowledge.yaml_loader import load_recoverable_errors
        config = load_recoverable_errors()
        dlp = config.get("data_label_parameters", {})
        # Extract default parameter without mutating the cached YAML
        cls._data_label_default = dlp.get("default", {}).get("parameter", "obs_labels")
        cls._data_label_cache = {k: v for k, v in dlp.items() if k != "default"}
      except Exception:
        import warnings
        warnings.warn(
          "Could not load data_label_parameters from YAML. "
          "Using hardcoded fallback — this data may be stale.",
          DeprecationWarning, stacklevel=2
        )
        cls._data_label_cache = {
          "phenix.xtriage": {"parameter": "scaling.input.xray_data.obs_labels"},
          "phenix.refine": {"parameter": "miller_array.labels.name"},
          "phenix.phaser": {"parameter": "phaser.hklin.labin"},
          # NOTE: phenix.autobuild does NOT accept obs_labels — removed
          "phenix.maps": {"parameter": "maps.input.xray_data.obs_labels"},
        }
        cls._data_label_default = "obs_labels"
    return cls._data_label_cache

  def __init__(self):
    """Initialize builder with program registry."""
    self._registry = ProgramRegistry()
    # Track file selection details for event logging
    self._selection_details = {}
    # The program's label parameter, when a recovery set it in the
    # last build() (_apply_recovery_strategies), else None
    self._recovery_label_key = None
    # Track prerequisite program needed (set when build blocked by missing input)
    self._prerequisite_program = None
    self._prerequisite_reason = None
    # Basename lookup for _file_is_available() — populated at start of build()
    self._available_basenames = set()
    self._available_paths = set()
    # _recovery_file_is_available(): answers for one _available_paths set
    self._recovery_available_for = None
    self._recovery_available = {}
    # What the last build() has to tell the user (get_user_notes())
    self._user_notes = []
    # The settings the last build() removed, as (kind, key, value), and
    # ("generate", program, locked file) when it decided that no new
    # R-free flags are made (without_removed_settings())
    self._removed_settings = []

  def get_user_notes(self):
    """Return what the last build() has to tell the user: sentences
    about a data file that was not used and about settings that were
    removed (by build(), or by without_removed_settings() after it),
    for a place the user reads at every verbosity (the build log lines
    are shown at verbose only).

    Returns
    -------
    list of str
      A copy; empty when there is nothing to tell.
    """
    return list(self._user_notes)

  def without_removed_settings(self, command, added):
    """Take out of command what a later step added against the last
    build(): a setting it removed when the locked R-free flag file
    became the data file, or a request for new R-free flags when it
    decided for a locked file that none are made.  The BUILD and
    fallback nodes add settings from the user's advice after build()
    (command_postprocessor.postprocess_command), and the advice can
    write them with other scopes.

    An added setting is taken out when it repeats a removed one: a test
    flag value (xray_data.r_free_flags.test_flag_value with any scopes
    before it) with the number removed; a label of the X-ray data
    (_is_data_label_key) whose labels are all among the labels removed
    (a part of them: the advice step can keep only the first label of a
    list); a request for new R-free flags written as a PHIL path (the
    paths the registry matches to generate_rfree_flags, with a value
    PHIL reads as true, or Auto), when build() decided for a locked file that
    none are made: the user is told (get_user_notes()).  Another value
    stays: it was not judged here.  What build() put in the command
    stays, also a label it filled in for the locked file.

    Parameters
    ----------
    command : str
      The command after the later step.
    added : list of str
      The tokens that step added (split at white space).

    Returns
    -------
    tuple of (str, list of str)
      The command, and the added tokens that are still in it.
    """
    if not self._removed_settings or not command:
      return command, added
    for key in sorted(set(token.split("=", 1)[0] for token in added
                          if "=" in token)):
      pattern = re.compile(
        r"(^|\s+)%s=(\"[^\"]*\"|'[^']*'|\S+)(?=\s|$)" % re.escape(key))
      def repeat(match):
        """Return "" for a repeat of a removed setting, else the text
        matched (a re.sub replacement)."""
        value = match.group(2).strip("'\"")
        removed = self._removed_setting_repeated(key, value)
        if removed is None:
          return match.group(0)
        if removed[0] == "generate":
          note = ("%s=%s was not used: the R-free flags of this session "
                  "are in %s, and no new ones are made"
                  % (key, value, removed[2]))
          if note not in self._user_notes:
            self._user_notes.append(note)
        return ""
      command = pattern.sub(repeat, command)
    tokens = set(command.split())
    return command, [token for token in added if token in tokens]

  def _removed_setting_repeated(self, key, value):
    """Return the record of the last build() that key=value goes
    against (without_removed_settings()): (kind, key, value) of a
    setting removed that it repeats, kind "test_flag_value" or
    "labels"; or ("generate", the program, the locked file) when it
    asks for new R-free flags.  None when there is none.

    Parameters
    ----------
    key : str
      The setting's name as written.
    value : str
      Its value, without quotes.

    Returns
    -------
    tuple or None
    """
    for removed in self._removed_settings:
      kind, removed_key, removed_value = removed
      if kind == "test_flag_value":
        if (_xray_flag_setting_name(key) == "test_flag_value"
            and _whole_number(value) is not None
            and _whole_number(value) == _whole_number(removed_value)):
          return removed
      elif kind == "labels" and _is_data_label_key(key):
        # (labels are parted by commas or spaces)
        labels = [part for part in re.split(r"[,\s]+", value) if part]
        removed_labels = re.split(r"[,\s]+", removed_value)
        if labels and all(part in removed_labels for part in labels):
          return removed
      elif kind == "generate" and (
          _switch_is_off(value) is False
          or _phil_true(value) or str(value).strip().lower() == "auto"):
        # (on as phenix.refine reads it: true, or Auto, for which it
        # makes new flags too; the words are for when libtbx.phil is
        # missing.  removed_key is the program; the registry's own
        # matching of a PHIL path to the flag, on the name in lower
        # case)
        if self._registry.strategy_flag_for_dotted_key(
            removed_key, key.lower()) == "generate_rfree_flags":
          return removed
    return None

  def get_prerequisite(self):
    """
        Get prerequisite program needed before the requested program can run.

        Returns:
            tuple: (program_name, reason) or (None, None) if no prerequisite needed
        """
    return self._prerequisite_program, self._prerequisite_reason

  def get_selection_details(self):
    """
        Get details about file selections made during last build().

        Returns:
            Dict mapping input slot names to selection details:
            {
                "model": {"selected": "/path/to/file.pdb", "reason": "best_files", ...},
                "data_mtz": {"selected": "/path/to/data.mtz", "reason": "rfree_locked", ...},
            }
        """
    return self._selection_details

  def _record_selection(self, slot, filepath, reason, **kwargs):
    """Record a file selection for later retrieval."""
    # filepath may be a list for multiple-file slots (e.g. half_map)
    display = None
    if filepath:
      first = filepath[0] if isinstance(filepath, list) else filepath
      display = os.path.basename(first) if first else None
    self._selection_details[slot] = {
      "selected": display,
      "path": filepath,
      "reason": reason,
      **kwargs
    }

  def _keep_rewritten_data_with_model(self, program, files, context):
    """
        Give the model in use the data file that was written with it.

        The session keeps, as its best data, the data a program wrote in
        place of its input together with its model (picard's
        picard_<cycle>_data.mtz: an output marked replaces_input_data
        with a model_pattern in knowledge/programs.yaml;
        AgentSession._adopt_rewritten_data).  When the model chosen for
        this command is the session's best model and the session's best
        data are the file written with it, a data slot that holds
        another file of a category the best data are in gets that
        file: the choice of a file within one category otherwise goes by
        position or by name, which does not keep the two together.

        Left as chosen: a slot marked holds_map_coefficients in
        programs.yaml (map_correlations: its data_mtz slot takes map
        coefficients under any name), a file of no category of the best
        data, a file the user named
        (file_preferences, whichever way it was selected), a file from a
        category the program ranks ahead of the one the best data are
        in (AutoBuild's phased data), and a slot the best data are
        excluded from, by the program or by the user.  An R-free lock is
        applied after this.

        Args:
            program: The program the command is for
            files: The selected files, {slot: path}; changed in place
            context: The CommandContext

        Returns:
            bool: True if a slot was changed
        """
    try:
      from libtbx.langchain.agent.best_files_tracker import \
        rewritten_data_of_model
    except ImportError:
      from agent.best_files_tracker import rewritten_data_of_model
    # the files this call takes out of a data slot (build() checks the
    # observation labels, which were set for them)
    self._replaced_by_rewritten_data = []
    best = context.best_files or {}
    best_model = self._best_path(best.get("model"))
    best_data = self._best_path(best.get("data_mtz"))
    if not (best_model and best_data):
      return False
    # the slot that holds the model has another name for some programs
    # (AutoSol's partial_model): any slot with one file, the best model
    best_model_abs = os.path.abspath(str(best_model))
    if not any(isinstance(chosen, str) and chosen and
               os.path.abspath(chosen) == best_model_abs
               for chosen in files.values()):
      return False
    if not rewritten_data_of_model(best_data, best_model):
      return False
    if not self._file_is_available(best_data):
      return False
    best_abs = os.path.abspath(str(best_data))
    categorized = context.categorized_files or {}

    def rank(path, categories):
      # position of the first category of the slot that holds the file
      path_abs = os.path.abspath(str(path))
      for position, category in enumerate(categories):
        if path_abs in [os.path.abspath(str(f))
                        for f in categorized.get(category) or []]:
          return position
      return None

    def held_in(path):
      # the categories that hold the file
      path_abs = os.path.abspath(str(path))
      return set(category for category, listed in categorized.items()
                 if path_abs in [os.path.abspath(str(f))
                                 for f in listed or []])
    # the user's choices (file names, as file_preferences are compared)
    preferences = context.file_preferences() or {}
    named = set(os.path.basename(str(v)).lower()
                for k, v in preferences.items()
                if k != "exclude" and isinstance(v, str) and v)
    if os.path.basename(str(best_data)).lower() in set(
        os.path.basename(str(e)).lower()
        for e in context.excluded_files() or []):
      return False
    categories_of_best = held_in(best_data)
    inputs = (self._registry.get_program(program) or {}).get("inputs") or {}

    def slot_definition(slot):
      return ((inputs.get("required") or {}).get(slot)
              or (inputs.get("optional") or {}).get(slot) or {})
    changed = False
    for slot in ("data_mtz", "hkl_file", "data"):
      chosen = files.get(slot)
      if not chosen or isinstance(chosen, (list, tuple)):
        continue
      if os.path.abspath(str(chosen)) == best_abs:
        continue
      if (self._selection_details.get(slot) or {}).get("reason") == \
          "file_preference" or \
          os.path.basename(str(chosen)).lower() in named:
        continue
      if slot_definition(slot).get("holds_map_coefficients"):
        continue
      if not (categories_of_best & held_in(chosen)):
        continue
      priorities = self._registry.get_input_priorities(program, slot) or {}
      categories = priorities.get("categories") or []
      if rank(best_data, priorities.get("exclude_categories") or []) \
          is not None:
        continue
      if categories:
        rank_best = rank(best_data, categories)
        rank_chosen = rank(chosen, categories)
        if rank_best is None or (
            rank_chosen is not None and rank_chosen < rank_best):
          continue
      files[slot] = best_data
      self._replaced_by_rewritten_data.append(os.path.abspath(str(chosen)))
      self._record_selection(slot, best_data, "rewritten_data_with_model")
      self._log(context,
        "BUILD: %s -> %s, the data written with the model (was %s)" % (
          slot, os.path.basename(str(best_data)),
          os.path.basename(str(chosen))))
      changed = True
    return changed

  def build(self, program: str, available_files: List[str],
       context: CommandContext) -> Optional[str]:
    """
        Build a command for the given program.

        This is the SINGLE ENTRY POINT for all command generation.

        Args:
            program: Program name (e.g., "phenix.refine")
            available_files: List of available file paths
            context: CommandContext with all needed information

        Returns:
            Command string, or None if command cannot be built
        """
    # Clear previous selection details and prerequisite
    self._selection_details = {}
    self._prerequisite_program = None
    self._prerequisite_reason = None
    self._user_notes = []
    self._removed_settings = []

    # Build basename lookup for _file_is_available() — enables server
    # execution where os.path.exists() would always return False.
    self._available_basenames = {os.path.basename(f) for f in available_files if f}
    self._available_paths = {f for f in available_files if f}
    # Also include best_files and rfree_mtz — these are client-validated
    # paths that may not appear verbatim in available_files.
    if context.best_files:
      for v in context.best_files.values():
        p = self._best_path(v)
        if p:
          self._available_basenames.add(os.path.basename(str(p)))
    if context.rfree_mtz:
      self._available_basenames.add(os.path.basename(str(context.rfree_mtz)))

    self._log(context, "BUILD: Starting command generation for %s" % program)

    # 0.5 Reference model exclusion (Fix C, Tier 1).
    # When the strategy contains reference_model.file=FILENAME, that
    # file is a RESTRAINT source (not a model to refine).  Exclude it
    # from primary model selection so the command builder doesn't pick
    # it as the positional model argument alongside the real model.
    # This prevents "Wrong number of models" from phenix.refine.
    if context.llm_strategy:
      _ref_file = (context.llm_strategy.get("reference_model.file")
                   or context.llm_strategy.get("reference_model_file"))
      if _ref_file:
        _ref_basename = os.path.basename(str(_ref_file))
        # Inject into the exclude list (context is per-build, safe to modify)
        if context.directives is None:
          context.directives = {}
        _fp = context.directives.setdefault("file_preferences", {})
        _excl = _fp.setdefault("exclude", [])
        if _ref_basename not in _excl:
          _excl.append(_ref_basename)
          self._log(context,
            "BUILD: Excluding reference model '%s' from primary model selection"
            % _ref_basename)

    # 1. Select files
    files = self._select_files(program, available_files, context)
    if files is None:
      self._log(context, "BUILD: Failed to select required files")
      return None

    # 1.5 R-free lock reconciliation (v120.3; v120.4 widened to undetermined).
    # If an R-free MTZ is locked and available but the data slot holds another
    # file, use the locked flag-carrying file to preserve R-free continuity.
    # For the programs with keep_locked_rfree_data in programs.yaml
    # (phenix.refine).  phenix.autobuild keeps the named file and gets
    # the locked one beside it (_give_locked_file_beside_data, below).
    # The probe of the other file may be False (flagless), None (unverifiable:
    # e.g. a raw scalepack input that inspect_mtz, being ccp4_mtz-only by
    # design, cannot read; p9-sad AIAgent_95) or True (the probe finds R-free
    # flags recorded).  In the last case too the first R-free flag file is kept,
    # so that the test set does not change, and a warning names both files.
    # A list in the slot that holds any other file is replaced by a list with
    # the locked file alone, with the warning, which names every file dropped.
    # Observation labels in the strategy were made for the file that is
    # replaced: after the strategy is built they are kept if the locked file
    # is found to have them and removed if it is found not to; if it cannot
    # be read they are removed only after a flagged file or a list
    # (_drop_labels_of_replaced_data, below).
    # The lock counts as available whenever it is set: build() registers
    # its name above.  The test of that below is a guard only.
    # Runs BEFORE _apply_invariants so the generate decision (F1, below) sees the
    # reconciled file.  You never lose R-free flags; you refine against the
    # locked dataset instead of the one selected (the data slot, the
    # observation labels and an R-free flag setting that cannot work on
    # the locked file are changed, nothing else, so a model or another
    # setting that needs the other dataset can fail).
    # abspath (not basename)
    # guards "same file" and is checked BEFORE the probe, so the lock is never
    # reconciled to itself — two different files can share a basename across cycle
    # dirs.  The probe is normalized to the "data_mtz" key because
    # _input_mtz_rfree_state only reads data_mtz/hkl_file (a raw "data" key would
    # read as undetermined).
    _replaced_by_lock = []  # data files that the locked file replaced
    _replaced_as_given = []  # the same, by the names they were given
    _flag_settings_to_check = False
    # (the data file the flag settings are checked against, when it is not
    # the locked file: the data written with the model)
    _flag_check_data = None
    _flagged_slots = []  # slots that held a file recorded as flagged, or a list
    # Inspection of the locked file, used in place of context.mtz_inspection
    # for the rest of this build when the data file is replaced (the context
    # is not changed: its inspection is of the file first selected)
    self._lock_inspection = None
    self._lock_inspection_in_use = False
    self._data_replaced_by_lock = False
    self._recovery_label_key = None

    def _data_file(_files):
      # the file the program reads its observations from: data_mtz, else
      # hkl_file, else data; the first of a list
      _f = (_files.get("data_mtz") or _files.get("hkl_file")
            or _files.get("data"))
      if isinstance(_f, (list, tuple)):
        _f = _f[0] if _f else None
      return os.path.abspath(str(_f)) if _f else None
    # 1.4 Data a program wrote with the model stay with the model.
    # Observation labels in the strategy were made for the file first
    # selected: they are checked against the new data file after the
    # strategy is built, as after a replacement by the locked file.
    _data_file_first = _data_file(files)
    self._keep_rewritten_data_with_model(program, files, context)
    _data_file_selected = _data_file(files)
    _data_slot_selected = ([_s for _s in ("data_mtz", "hkl_file", "data")
                            if files.get(_s)] or [None])[0]
    # A locked file that is gone: no command is built with it, or
    # with a data file it would have replaced, however the files of
    # this command were chosen (_locked_file_is_gone).
    _moved_lock = self._locked_file_named_where_it_moved(
      program, files, context)
    if _moved_lock:
      self._log(context,
          "BUILD: the locked R-free flag file %s is not found; %s, "
          "which has its name, is kept as the data file"
          % (str(context.rfree_mtz), _moved_lock))
      self._user_notes.append(
        "%s: %s is used as the data file with the R-free flags of this "
        "session: the file recorded for them, %s, is not found, and "
        "this file has its name"
        % (program, _moved_lock, str(context.rfree_mtz)))
    elif self._locked_file_is_gone(program, files, context,
                                   available_files):
      self._log(context,
          "BUILD: the locked R-free flag file %s is not found; no "
          "%s command is built" % (str(context.rfree_mtz), program))
      self._last_missing_slots = [
        "the locked R-free flag file %s (not found: put it back to "
        "keep the test set of this session)" % str(context.rfree_mtz)]
      return None
    if (self._keeps_locked_rfree_data(program) and context.rfree_mtz
            and not _moved_lock
            and self._file_is_available(context.rfree_mtz)):
      _lock_abs = os.path.abspath(str(context.rfree_mtz))
      for _slot in self._LOCKED_DATA_SLOTS:
        _sel = files.get(_slot)
        _in_list = isinstance(_sel, (list, tuple))
        _dropped = []
        # (the names as they were given, for the user: on the server
        # the paths are the client's, and abspath would change them)
        _given = []
        if _in_list:
          _given = [str(f) for f in _sel
                    if f and os.path.abspath(str(f)) != _lock_abs]
          _dropped = [os.path.abspath(f) for f in _given]
          _sel = _dropped[0] if _dropped else None
        if not _sel:
          continue
        if os.path.abspath(str(_sel)) == _lock_abs:
          continue
        _state = self._input_mtz_rfree_state({"data_mtz": _sel}, context)
        files[_slot] = [context.rfree_mtz] if _in_list else context.rfree_mtz
        self._record_selection(_slot, context.rfree_mtz,
                               "rfree_lock_reconcile")
        _replaced_by_lock.extend(
          _dropped or [os.path.abspath(str(_sel))])
        if _state is True or _in_list:
          _flagged_slots.append(_slot)
          if not _dropped:
            _dropped = [os.path.abspath(str(_sel))]
          self._log(context,
              "BUILD: WARNING - %s not used: the locked R-free flag "
              "file, %s, is kept for %s so that the test set does not change"
              % (", ".join(_dropped), _lock_abs, _slot))
        else:
          self._log(context,
              "BUILD: reconciled %s -> locked R-free MTZ (%s was %s)"
              % (_slot, os.path.basename(str(_sel)),
                 "flagless" if _state is False else "unverified"))
        # one sentence for each file (true also where the locked file
        # was the first of a list already)
        _given = _given or [str(_sel)]
        _replaced_as_given.extend(_given)
        for _not_used in _given:
          self._user_notes.append(
            "%s: %s was not used as a data file. %s, which has the R-free "
            "flags of this session, is the data file"
            % (program, _not_used, str(context.rfree_mtz)))

    # 1.6 ... or the locked file beside the data file, for a program
    # that reads the R-free flags from a file of their own
    _lock_given_beside, _data_beside_lock = False, []
    if not _moved_lock:
      _lock_given_beside, _data_beside_lock = (
        self._give_locked_file_beside_data(program, files, context))

    # 2. Build strategy (and track sources)
    strategy = self._build_strategy(program, context)
    # (with the locked file beside the data, the settings that go with
    # it, where the strategy does not set them already)
    _lock_settings = []
    if _lock_given_beside and not self._NO_ORIGINAL_DATA.match(
        os.path.basename(str(context.rfree_mtz))):
      for _key, _value in self._settings_with_locked_rfree_data(
          program).items():
        if _key not in strategy:
          strategy[_key] = _value
          _lock_settings.append(_key)
          self._log(context,
              "BUILD: %s=%s goes with the locked R-free MTZ"
              % (_key, _value))
    # (the user is told what the locked file beside the data file is
    # read for: with the settings, the observations too)
    for _f in _data_beside_lock:
      if _lock_settings:
        self._user_notes.append(
          "%s: %s stays the data file (its phases are used). The "
          "refinement is against the original observations in %s, "
          "with the R-free flags of this session"
          % (program, _f, str(context.rfree_mtz)))
      else:
        self._user_notes.append(
          "%s: %s stays the data file. The R-free flags of this session "
          "are read from %s, the file for refinement"
          % (program, _f, str(context.rfree_mtz)))
    # Only if the file the observations are read from has changed (a second
    # entry of a list or another slot may have been dropped while the locked
    # file was the data file already: the labels are then its own)
    if _replaced_by_lock and _data_file(files) != _data_file_selected:
      strategy = self._drop_labels_of_replaced_data(
        program, strategy, context, _replaced_by_lock,
        drop_if_not_read=(_data_slot_selected in _flagged_slots),
        replaced_as_given=_replaced_as_given)
      # (looked at after step 3.7, which makes file names in the
      # strategy the paths of the available files)
      _flag_settings_to_check = True
    elif self._replaced_by_rewritten_data and \
        _data_file(files) != _data_file_first:
      strategy = self._drop_labels_of_replaced_data(
        program, strategy, context, self._replaced_by_rewritten_data,
        drop_if_not_read=False, new_data=_data_file(files))
      if not self._lock_inspection:
        # not read here: the inspection in the context is of the file
        # first selected, so no label is filled in from it
        self._lock_inspection_in_use = True
      _flag_settings_to_check = True
      _flag_check_data = _data_file(files)
    strategy_sources = {}
    if context.llm_strategy:
      for k in context.llm_strategy:
        if k in strategy:
          strategy_sources[k] = "llm_strategy"
    for k in _lock_settings:
      strategy_sources[k] = "rfree_lock_beside_data"
    # Track auto-generated keys
    for k in strategy:
      if k not in strategy_sources:
        strategy_sources[k] = "auto_generated"

    # 2.5. Apply file-specific recovery strategies
    # This adds flags from error recovery (e.g., obs_labels for ambiguous data)
    pre_recovery_keys = set(strategy.keys())
    strategy = self._apply_recovery_strategies(program, files, strategy, context)
    for k in strategy:
      if k not in pre_recovery_keys:
        strategy_sources[k] = "recovery"
    # (a recovery's label that replaced a value from another source is
    # the recovery's too: it is then added to the command below)
    if self._recovery_label_key in strategy:
      strategy_sources[self._recovery_label_key] = "recovery"

    # 3. Apply invariants (may modify files and strategy)
    pre_invariant_keys = set(strategy.keys())
    files, strategy = self._apply_invariants(program, files, strategy, context)
    for k in strategy:
      if k not in pre_invariant_keys:
        strategy_sources[k] = "invariant"

    # 3.5 Check required strategies (e.g., resolution for map_to_model)
    # If an invariant declares has_strategy and auto-fill couldn't provide it,
    # the command cannot succeed — block it now rather than let it fail at runtime
    # Exception: invariants with prerequisite=X signal that program X should run first
    invariants = self._registry.get_invariants(program)
    for inv in invariants:
      # Respect only_for_experiment_type: skip blocking check for invariants
      # that don't apply to the current session type.
      only_for = inv.get("check", {}).get("only_for_experiment_type")
      if only_for:
        session_exp_type = getattr(context, "experiment_type", None)
        if session_exp_type and session_exp_type != only_for:
          continue
      required_key = inv.get("check", {}).get("has_strategy")
      if required_key and required_key not in strategy:
        msg = inv.get("message", "%s required" % required_key)
        prerequisite = inv.get("prerequisite")
        if prerequisite:
          # This invariant can be satisfied by running a prerequisite program first
          self._log(context, "BUILD: BLOCKED - %s (prerequisite: %s)" % (msg, prerequisite))
          self._prerequisite_program = prerequisite
          self._prerequisite_reason = msg
          return None
        else:
          self._log(context, "BUILD: BLOCKED - %s (not in strategy or context)" % msg)
          return None

    # A slot with multiple_with_capability takes every file it accepts
    # when the client declared that capability (AutoBuild's sequence: the
    # client merges the files into one).
    self._expand_capability_slots(program, files, context)

    # Build file provenance dict from _selection_details
    file_sources = {}
    for slot in (files or {}):
      detail = self._selection_details.get(slot, {})
      file_sources[slot] = detail.get("reason", "unknown")

    # Log final selections
    if files:
      files_summary = ", ".join("%s=%s" % (k, os.path.basename(str(v)))
                   for k, v in files.items())
      self._log(context, "BUILD: Final files: {%s}" % files_summary)

    # 3.7 Resolve file paths in strategy values.
    # Strategy entries like reference_model.file=4pf4.pdb or
    # secondary_structure.input.file_name=curated_ss.param contain
    # relative filenames that need absolute paths for PHENIX.
    # Detect values that look like filenames (by extension) and resolve
    # via the same basename → full-path lookup used for file selection.
    _FILE_EXTENSIONS = frozenset({
      '.pdb', '.cif', '.mtz', '.params', '.eff',
      '.dat', '.fa', '.fasta', '.seq', '.phil',
      '.ncs_spec', '.param',
    })
    if strategy:
      _basename_to_path = {
        os.path.basename(f): f for f in available_files if f}
      for key in list(strategy.keys()):
        val = str(strategy[key])
        val_lower = val.lower()
        if any(val_lower.endswith(ext) for ext in _FILE_EXTENSIONS):
          # Looks like a filename — try to resolve
          resolved = self._correct_single_path(
            val, _basename_to_path, available_files)
          if resolved:
            strategy[key] = resolved
            self._log(context,
              "BUILD: Resolved strategy path %s=%s"
              % (key, os.path.basename(resolved)))
          elif os.path.isfile(val):
            strategy[key] = os.path.abspath(val)
          elif os.path.isfile(
              os.path.join(
                os.path.dirname(available_files[0])
                if available_files else ".",
                val)):
            strategy[key] = os.path.abspath(
              os.path.join(
                os.path.dirname(available_files[0]),
                val))

    if _flag_settings_to_check:
      strategy = self._drop_flag_settings_of_replaced_data(
        strategy, context,
        self._replaced_by_rewritten_data if _flag_check_data
        else _replaced_by_lock,
        data_file=_flag_check_data)

    # 4. Assemble final command (provenance is logged inside registry.build_command)
    command = self._assemble_command(program, files, strategy,
                    context=context,
                    file_sources=file_sources,
                    strategy_sources=strategy_sources)

    # Post-assembly: inject recovery-sourced strategy entries that the
    # template-based build_command silently dropped.
    #
    # build_command only emits strategy entries matching strategy_flags
    # keys in programs.yaml.  Recovery-injected params like
    # scaling.input.xray_data.obs_labels are fully-qualified PHIL paths
    # that don't match short strategy_flags names (unit_cell, space_group).
    # They get silently dropped → the recovery fails.
    #
    # Fix: append any recovery-sourced strategy entry whose key (or leaf)
    # is not already present in the command.
    if command and strategy_sources:
      for key, value in strategy.items():
        if strategy_sources.get(key) != "recovery":
          continue
        # Check if already in command: a setting whose name has the
        # key's leaf in it.  The values and the file paths of the
        # command are not looked at: a quoted path is one argument,
        # and a setting's name is a PHIL path (words and dots).
        leaf = key.split(".")[-1] if "." in key else key
        try:
          arguments = shlex.split(command)
        except ValueError:
          arguments = command.split()
        names = [argument.split("=", 1)[0] for argument in arguments
                 if "=" in argument]
        if any(leaf in name for name in names
               if re.match(r"[\w.]+$", name)):
          continue
        # Append as key=value
        token = '%s=%s' % (key, value)
        command = command + ' ' + token
        self._log(context,
             "BUILD: Appended recovery param: %s" % token)

    # Post-assembly validation: reject commands with no input files
    # (e.g., "phenix.mtriage" with no map is useless and may hang)
    if command:
      has_any_file = bool(files) and any(v for v in files.values() if v)
      if not has_any_file:
        self._log(context, "BUILD: Rejected command with no input files: %s" % command[:80])
        return None

      # Also reject commands that are just the program name with no arguments
      # (can happen when optional file placeholders are all stripped)
      cmd_parts = command.strip().split()
      if len(cmd_parts) < 2:
        self._log(context, "BUILD: Rejected bare command '%s' (no arguments)" % command)
        return None

    if command:
      self._log(context, "BUILD: Command = %s" % command[:100])

    # 5. Log any LLM file requests that were truly rejected
    if context.llm_files:
      files_dict = files or {}
      rejected = []
      for s, p in context.llm_files.items():
        if not p:
          continue
        # Check original slot name AND its canonical alias
        canonical = self.SLOT_ALIASES.get(s, s)
        if s not in files_dict and canonical not in files_dict:
          # Also check fuzzy matches (e.g., "map" matched to "full_map")
          fuzzy_matched = any(s in k or k in s for k in files_dict)
          if not fuzzy_matched:
            rejected.append("%s=%s" % (s, os.path.basename(str(p))))
      if rejected:
        self._log(context, "BUILD: REJECTED LLM file requests: %s" % ", ".join(rejected))

    return command

  def _log(self, context: CommandContext, msg: str):
    """Log a message through context."""
    context._log(msg)

  def _outside_listed_categories(self, path, priorities, categorized_files,
                                 client_capabilities=None):
    """True when the slot accepts only its listed categories
    (input_priorities only_listed_categories: true) and path is in none
    of them.  Applied to LLM and recovery choices, which otherwise pass
    with any extension-compatible file (e.g. observed data as AutoBuild's
    map_file).  When the slot names a capability
    (only_listed_with_capability), this holds only for a client that
    declared it: for any other client the choice passes as before.
    A file in no category at all whose name has one of the slot's
    also_listed_patterns counts as listed (_named_as_listed).
    A path with a folder is compared with a listed file that has one as
    the same file (real path); a bare name is compared by name."""
    if not priorities or not priorities.get("only_listed_categories"):
      return False
    needed = priorities.get("only_listed_with_capability")
    if needed and needed not in capability_list(client_capabilities):
      return False
    if self._named_as_listed(path, priorities, categorized_files):
      return False
    return not self._in_categories(path, priorities.get("categories", []),
                                   categorized_files)

  def _named_as_listed(self, path, priorities, categorized_files):
    """True when path is in no category at all and its name has one of
    the slot's also_listed_patterns (input_priorities; matched as
    prefer_patterns are): a map-coefficient file that no category
    knows, such as model_map_coeffs.mtz."""
    patterns = (priorities or {}).get("also_listed_patterns") or []
    if not patterns or not matches_exclude_pattern(
        os.path.basename(path), patterns):
      return False
    return not self._in_categories(
      path, list(categorized_files or {}), categorized_files)

  @staticmethod
  def _in_categories(path, categories, categorized_files):
    """True when path is one of the files of the categories named.  A path
    with a folder is compared with a listed file that has one as the same
    file (real path); a bare name, on either side, is compared by name."""
    base = os.path.basename(path)
    real = os.path.realpath(path) if os.path.dirname(path) else None
    for cat in categories:
      files = (categorized_files or {}).get(cat, [])
      if not isinstance(files, (list, tuple)):
        continue
      for f in files:
        if f == path:
          return True
        if real and os.path.dirname(f):
          # two files of one name in different folders are not one file
          if os.path.realpath(f) == real:
            return True
        elif os.path.basename(f) == base:
          return True
    return False

  def _should_exclude(self, path, exclude_categories, desired_categories,
            categorized_files):
    """Check if a file should be excluded from selection.

        The exclude_categories mechanism prevents using the wrong type of file
        (e.g., raw Fobs MTZ where map coefficients are needed).  However, a
        file can legitimately belong to BOTH an excluded category and a desired
        category due to categorizer bugs or dual-categorization.

        Rule: a file is excluded only if it IS in an excluded category AND is
        NOT in any desired category.  Membership in a desired category is
        positive evidence that overrides the exclusion.

        Example: refine_001_001.mtz may be in both data_mtz (excluded) and
        map_coeffs_mtz (desired).  Without this rule, ligandfit can never
        find its map coefficients when dual-categorization occurs.

        Args:
            path: File path to check
            exclude_categories: List of category names to exclude
            desired_categories: List of category names we're looking for
            categorized_files: Dict of category -> [file paths]

        Returns:
            bool: True if the file should be excluded
        """
    if not exclude_categories:
      return False
    in_excluded = any(path in categorized_files.get(exc, [])
             for exc in exclude_categories)
    if not in_excluded:
      return False
    # File is in an excluded category.  Check if it's also in a desired
    # category — if so, the positive identification wins.
    if desired_categories:
      in_desired = any(path in categorized_files.get(cat, [])
              for cat in desired_categories)
      if in_desired:
        return False  # Desired category overrides exclusion
    return True

  # =========================================================================
  # STEP 1: FILE SELECTION
  # =========================================================================

  def _select_files(self, program: str, available_files: List[str],
           context: CommandContext) -> Optional[Dict[str, Any]]:
    """
        Select input files for the program.

        Priority order:
        1. LLM hints (if provided and valid)
        2. Locked rfree_mtz (for MTZ slots in X-ray refinement)
        3. Best files (from BestFilesTracker)
        4. Category-based selection (from YAML input_priorities)
        5. Extension-based fallback

        Args:
            program: Program name
            available_files: List of available file paths
            context: CommandContext

        Returns:
            Dict of {slot_name: file_path}, or None if required files missing
        """
    # Build lookup tables
    basename_to_path = {os.path.basename(f): f for f in available_files}

    # Get program definition
    prog_def = self._registry.get_program(program)
    if not prog_def:
      self._log(context, "BUILD: Unknown program %s" % program)
      return None

    inputs = prog_def.get("inputs", {})
    required_inputs = list(inputs.get("required", {}).keys())
    optional_inputs = list(inputs.get("optional", {}).keys())
    all_inputs = required_inputs + optional_inputs

    selected_files = {}

    # For refinement programs, best_files should take priority over LLM suggestions
    # This prevents the LLM from selecting the original input model instead of
    # the latest refined model
    is_refinement_program = program in ("phenix.refine", "phenix.real_space_refine")

    # Pre-populate with best_files for refinement (can be overridden by explicit LLM choices)
    if is_refinement_program and context.best_files:
      # Model slot - verify best_model isn't in an excluded category
      best_model_path = self._best_path(context.best_files.get("model"))
      if best_model_path and self._file_is_available(best_model_path):
        best_model_excluded = False
        # Check against program's exclude_categories for model slot
        priorities = self._registry.get_input_priorities(program, "model")
        if priorities:
          exclude_cats = priorities.get("exclude_categories", [])
          if exclude_cats and context.categorized_files:
            best_bn = os.path.basename(best_model_path)
            for cat in exclude_cats:
              cat_files = context.categorized_files.get(cat, [])
              if any(os.path.basename(f) == best_bn for f in cat_files):
                self._log(context,
                  "BUILD: best_model %s is in excluded category '%s', skipping" % (
                  best_bn, cat))
                best_model_excluded = True
                break

        # v119.H10/H12: also honor exclude_patterns from the model slot definition.
        # The model slot in phenix.refine has exclude_patterns
        # ['ligand', 'lig.pdb', 'ligand_fit'] specifically to prevent
        # promoted ligand-fit outputs from being injected here.  Without
        # this check, a stale best_files['model'] pointing at e.g.
        # `something_ligand_fit.pdb` would override correct selection.
        if not best_model_excluded:
          _model_def = inputs.get("required", {}).get("model",
              inputs.get("optional", {}).get("model", {}))
          _model_excl = _model_def.get("exclude_patterns", [])
          if not _file_passes_exclude_patterns(best_model_path, _model_excl):
            self._log(context,
              "BUILD: best_model %s matches model slot exclude_patterns, skipping" % (
                os.path.basename(best_model_path)))
            best_model_excluded = True

        if not best_model_excluded:
          for slot in ["model", "pdb", "pdb_file"]:
            if slot in all_inputs:
              selected_files[slot] = best_model_path
              self._record_selection(slot, best_model_path, "best_files")
              self._log(context, "BUILD: Using best_model for %s: %s" % (
                slot, os.path.basename(best_model_path)))
              break

    # Process LLM hints (if any)
    if context.llm_files:
      llm_summary = ", ".join("%s=%s" % (k, os.path.basename(str(v)) if v else "None")
                  for k, v in context.llm_files.items())
      self._log(context, "BUILD: LLM requested files: {%s}" % llm_summary)

      for llm_slot, filepath in context.llm_files.items():
        if not filepath:
          continue

        # Map LLM slot name to canonical input slot name
        # e.g., "data" -> "mtz", "pdb" -> "model"
        canonical_slot = self.SLOT_ALIASES.get(llm_slot, llm_slot)

        # Check if canonical slot exists in program inputs
        if canonical_slot not in all_inputs:
          # Try the original slot name as fallback
          if llm_slot in all_inputs:
            canonical_slot = llm_slot
          else:
            # Fuzzy match: try input names containing or contained by the LLM slot
            # e.g., LLM says "map" -> match "full_map"; LLM says "model" -> match "partial_model"
            fuzzy_match = None
            for inp_name in all_inputs:
              # Match "map" to "full_map", "half_map", etc.
              if (llm_slot in inp_name or inp_name in llm_slot) and llm_slot != inp_name:
                # Skip slots that explicitly disable auto-fill
                inp_def = (inputs.get("required", {}).get(inp_name) or
                     inputs.get("optional", {}).get(inp_name) or {})
                if inp_def.get("auto_fill") is False:
                  self._log(context, "BUILD: Fuzzy match '%s'->'%s' skipped (auto_fill=false)" % (
                    llm_slot, inp_name))
                  continue
                fuzzy_match = inp_name
                break
            if fuzzy_match:
              self._log(context, "BUILD: Fuzzy-matched LLM slot '%s' to '%s'" % (
                llm_slot, fuzzy_match))
              canonical_slot = fuzzy_match
            else:
              self._log(context, "BUILD: LLM slot '%s' not found in program inputs (tried alias '%s')" % (
                llm_slot, canonical_slot))
              continue

        # Validate and correct path
        # Special handling for ligand slot: phenix.ligandfit
        # accepts either a file path (atp.pdb, atp.cif) or a
        # 3-letter residue code (ATP, HEM, NAG).  The code
        # path is not a file and won't be in available_files.
        # Note: SLOT_ALIASES maps "ligand" → "ligand_cif",
        # so canonical_slot may be either name.
        if canonical_slot in ("ligand", "ligand_cif"):
          filepath_str = str(filepath).strip()
          # Use the program's actual input name, not the alias
          _actual_slot = ("ligand"
            if "ligand" in all_inputs else canonical_slot)
          # Case 1: 2-4 letter residue code (no path sep, no dots
          # or a dot followed by 3-letter ext only)
          is_residue_code = (
            len(filepath_str) <= 4
            and filepath_str.replace("_", "").isalnum()
            and os.sep not in filepath_str
            and "/" not in filepath_str
            and "." not in filepath_str
          )
          if is_residue_code:
            selected_files[_actual_slot] = filepath_str
            self._log(context,
              "BUILD: Accepted ligand residue code: %s"
              % filepath_str)
            self._record_selection(
              _actual_slot, filepath_str,
              "llm_selected_code")
            continue
          # Case 2: file exists on disk but not in available_files
          if os.path.isfile(filepath_str):
            selected_files[_actual_slot] = filepath_str
            self._log(context,
              "BUILD: Accepted ligand file (on disk): %s"
              % os.path.basename(filepath_str))
            self._record_selection(
              _actual_slot, filepath_str,
              "llm_selected_disk")
            continue

        corrected = self._correct_file_path(filepath, basename_to_path, available_files)
        if corrected:
          # Handle list case (multiple files)
          corrected_str = corrected[0] if isinstance(corrected, list) else corrected

          # Validate extension matches slot requirements
          slot_def = inputs.get("required", {}).get(canonical_slot) or inputs.get("optional", {}).get(canonical_slot)
          if slot_def:
            slot_extensions = slot_def.get("extensions", [])
            if slot_extensions:
              if not any(corrected_str.lower().endswith(ext) for ext in slot_extensions):
                self._log(context, "BUILD: LLM file rejected (wrong extension): %s=%s (expected %s)" % (
                  canonical_slot, os.path.basename(corrected_str), slot_extensions))
                continue  # Skip this file

          # For refinement, check if LLM is trying to use a non-best model
          if is_refinement_program and canonical_slot in ("model", "pdb", "pdb_file"):
            best_model = self._best_path(context.best_files.get("model"))
            if best_model and corrected_str != best_model and self._file_is_available(best_model):
              # If the LLM chose a with_ligand file, trust it — it's the
              # model-with-ligand that should be refined after ligandfit.
              # The tracker may still point to the old ligand-free model
              # because pdbtools-combined files have no R-free metrics yet.
              llm_categories = []
              if context.categorized_files:
                llm_bn = os.path.basename(corrected_str)
                for cat, files in context.categorized_files.items():
                  if any(os.path.basename(f) == llm_bn for f in files):
                    llm_categories.append(cat)
              llm_is_with_ligand = any(
                c in ("with_ligand", "ligand_fit_output")
                for c in llm_categories
              )
              # Also recognize pdbtools output (*_modified.pdb) — this is
              # the default naming when combining model + ligand
              if not llm_is_with_ligand:
                llm_bn_lower = os.path.basename(corrected_str).lower()
                if '_modified' in llm_bn_lower and llm_bn_lower.endswith('.pdb'):
                  llm_is_with_ligand = True
              if llm_is_with_ligand:
                self._log(context, "BUILD: LLM chose with_ligand model=%s — trusting LLM (contains ligand)" %
                     os.path.basename(corrected_str))
                # Fall through: LLM's choice will be used as-is
              else:
                # Check if best_model is in an excluded category
                best_model_ok = True
                priorities = self._registry.get_input_priorities(program, "model")
                if priorities:
                  exclude_cats = priorities.get("exclude_categories", [])
                  if exclude_cats and context.categorized_files:
                    best_bn = os.path.basename(best_model)
                    for cat in exclude_cats:
                      if any(os.path.basename(f) == best_bn
                         for f in context.categorized_files.get(cat, [])):
                        best_model_ok = False
                        break

                if best_model_ok:
                  # LLM chose a different model - log and keep best_model
                  self._log(context, "BUILD: LLM suggested %s=%s but using best_model=%s instead" % (
                    canonical_slot, os.path.basename(corrected_str), os.path.basename(best_model)))
                  self._record_selection(canonical_slot, best_model, "best_files_override",
                    llm_suggested=os.path.basename(corrected_str))
                  continue  # Skip LLM's choice, keep best_model

          # Log if we're using an alias
          if llm_slot != canonical_slot:
            self._log(context, "BUILD: Mapped LLM slot '%s' to '%s'" % (llm_slot, canonical_slot))

          # Validate against input_priorities exclude_categories
          # This prevents the LLM from choosing e.g. PHASER.1.mtz for autosol
          # when autosol needs original data (not phased MTZ)
          priorities = self._registry.get_input_priorities(program, canonical_slot)
          exclude_cats = priorities.get("exclude_categories", [])
          if exclude_cats and context.categorized_files:
            corrected_base = os.path.basename(corrected_str)
            excluded = False
            for exc in exclude_cats:
              cat_files = context.categorized_files.get(exc, [])
              # Check both full path and basename for robustness
              cat_basenames = [os.path.basename(f) for f in cat_files]
              if corrected_str in cat_files or corrected_base in cat_basenames:
                excluded = True
                self._log(context,
                  "BUILD: LLM file rejected (in excluded category '%s'): %s=%s" % (
                    exc, canonical_slot, corrected_base))
                break
            if excluded:
              continue  # Skip this file, let auto-fill find the right one
          if isinstance(corrected_str, str) and \
              self._outside_listed_categories(corrected_str, priorities,
                                              context.categorized_files,
                                              context.client_capabilities):
            self._log(context,
              "BUILD: LLM file rejected (not in %s): %s=%s" % (
                priorities.get("categories"), canonical_slot,
                os.path.basename(corrected_str)))
            continue  # Skip this file, let auto-fill find the right one

          # Universal safety check: reject any file in intermediate categories
          # These are NEVER valid inputs regardless of program
          if context.categorized_files:
            corrected_base = os.path.basename(corrected_str) if isinstance(corrected_str, str) else corrected_str
            intermediate_cats = [
              "intermediate", "map_to_model_intermediate",
              "intermediate_mr", "autobuild_temp",
              "carryover_temp", "trace_fragment"
            ]
            is_intermediate = False
            for icat in intermediate_cats:
              cat_files = context.categorized_files.get(icat, [])
              cat_basenames = [os.path.basename(f) for f in cat_files]
              if corrected_str in cat_files or corrected_base in cat_basenames:
                is_intermediate = True
                self._log(context,
                  "BUILD: LLM file rejected (intermediate '%s'): %s=%s" % (
                    icat, canonical_slot, corrected_base))
                break
            if is_intermediate:
              continue  # Skip intermediate file

          # Content-based guard: validate PDB file suitability
          # Skip on server where client files aren't on disk.
          if corrected_str.lower().endswith('.pdb') and context.files_local:
            try:
              try:
                from libtbx.langchain.agent.workflow_state import _pdb_is_small_molecule
              except ImportError:
                from agent.workflow_state import _pdb_is_small_molecule
              is_small = _pdb_is_small_molecule(corrected_str)

              # Reject small-molecule PDB from model/protein slots
              if canonical_slot in ("model", "protein", "pdb_file") and is_small:
                self._log(context,
                  "BUILD: LLM file rejected (small molecule in model slot): %s=%s" % (
                    canonical_slot, os.path.basename(corrected_str)))
                continue

              # Reject protein PDB from ligand slot
              if canonical_slot == "ligand" and not is_small:
                try:
                  try:
                    from libtbx.langchain.agent.workflow_state import _pdb_is_protein_model
                  except ImportError:
                    from agent.workflow_state import _pdb_is_protein_model
                  if _pdb_is_protein_model(corrected_str):
                    self._log(context,
                      "BUILD: LLM file rejected (protein model in ligand slot): %s=%s" % (
                        canonical_slot, os.path.basename(corrected_str)))
                    continue
                except Exception:
                  pass
            except Exception:
              pass

          # Apply exclude_patterns from input definition to LLM selections
          # (same check that _find_one_file_for_slot applies for auto-fill)
          if canonical_slot in all_inputs:
            # Look up input_def from required or optional
            _idef = inputs.get("required", {}).get(canonical_slot,
                inputs.get("optional", {}).get(canonical_slot, {}))
            _excl = _idef.get("exclude_patterns", [])
            if _excl:
              if matches_exclude_pattern(os.path.basename(corrected_str), _excl):
                self._log(context,
                  "BUILD: LLM file rejected (matches exclude_patterns): %s=%s" % (
                    canonical_slot, os.path.basename(corrected_str)))
                continue

          # For inputs with multiple: true (e.g. half_map for resolve_cryo_em),
          # append to a list rather than overwriting.  This handles the case
          # where the LLM assigns half_map_1=file1, half_map_2=file2 — both
          # fuzzy-match to "half_map" and would otherwise overwrite each other.
          slot_def = (inputs.get("required", {}).get(canonical_slot) or
                      inputs.get("optional", {}).get(canonical_slot) or {})
          if slot_def.get("multiple") and canonical_slot in selected_files:
            existing = selected_files[canonical_slot]
            if isinstance(existing, list):
              existing.append(corrected_str)
            else:
              # existing might be a string or a one-element list from
              # _correct_file_path — normalize to a flat string first
              prev = existing[0] if isinstance(existing, list) else existing
              selected_files[canonical_slot] = [prev, corrected_str]
            self._record_selection(canonical_slot, corrected_str, "llm_selected_append")
          else:
            # For multiple:true slots, store the first value as a string
            # (the append branch above will convert to list when the second
            # value arrives).  Use corrected_str, not corrected, to ensure
            # we always store a plain string — never a one-element list.
            if slot_def.get("multiple"):
              selected_files[canonical_slot] = corrected_str
            else:
              selected_files[canonical_slot] = corrected
            self._record_selection(canonical_slot, corrected_str, "llm_selected")
        else:
          self._log(context, "BUILD: LLM file rejected (not found): %s=%s" % (
            llm_slot, os.path.basename(str(filepath))))
    else:
      self._log(context, "BUILD: No LLM file hints, will auto-select")

    # Apply file_preferences from user directives (D1 fix)
    # Lower priority than LLM hints but higher than auto-fill.
    # Keys: model, sequence, data_mtz, map_coeffs_mtz. 'exclude' handled in
    # _find_one_file_for_slot and _eligible_files.
    file_prefs = context.file_preferences() if callable(getattr(context, 'file_preferences', None)) else {}
    for pref_key, candidate_slots in self.PREF_SLOT_MAP.items():
      pref_val = file_prefs.get(pref_key)
      if not pref_val:
        continue
      for slot in candidate_slots:
        if slot not in all_inputs or slot in selected_files:
          continue
        corrected = self._correct_file_path(pref_val, basename_to_path, available_files)
        if corrected:
          corrected_str = corrected[0] if isinstance(corrected, list) else corrected
          selected_files[slot] = corrected_str
          self._record_selection(slot, corrected_str, "file_preference")
          self._log(context, "BUILD: file_preference %s=%s" % (
            slot, os.path.basename(corrected_str)))
        else:
          self._log(context, "BUILD: file_preference %s=%s not found in available files" % (
            pref_key, os.path.basename(str(pref_val))))
        break  # Try only the first matching slot for this preference key

    # Auto-fill missing required inputs
    for input_name in required_inputs:
      if input_name in selected_files:
        continue  # Already selected by LLM

      input_def = inputs["required"][input_name]
      file_found = self._find_file_for_slot(
        program, input_name, input_def,
        available_files, context
      )

      if file_found:
        selected_files[input_name] = file_found
        # (recorded now, not after all the slots: a later slot of
        # this command asks what the earlier ones took)
        if input_name not in self._selection_details:
          self._record_selection(
            input_name,
            file_found[0] if isinstance(file_found, list) else file_found,
            "auto_selected")
        # Handle both single files and lists of files
        if isinstance(file_found, list):
          basenames = [os.path.basename(f) for f in file_found]
          self._log(context, "BUILD: Auto-filled %s=%s" % (
            input_name, ", ".join(basenames)))
        else:
          self._log(context, "BUILD: Auto-filled %s=%s" % (
            input_name, os.path.basename(file_found)))

    # Check all required inputs are filled
    # Special case: the 'ligand' slot for phenix.ligandfit can be
    # satisfied by a residue code in the strategy dict (e.g.
    # strategy={ligand: "ATP"}) instead of a file path.
    missing = [inp for inp in required_inputs if inp not in selected_files]
    if missing and "ligand" in missing and context.llm_strategy:
      ligand_val = context.llm_strategy.get("ligand", "")
      if ligand_val:
        ligand_str = str(ligand_val).strip()
        # Accept 2-4 letter residue codes or file paths on disk
        is_code = (
          len(ligand_str) <= 4
          and ligand_str.replace("_", "").isalnum()
          and "." not in ligand_str
        )
        if is_code or os.path.isfile(ligand_str):
          selected_files["ligand"] = ligand_str
          self._log(context,
            "BUILD: Accepted ligand from strategy: %s"
            % ligand_str)
          missing.remove("ligand")
    # Also check if ligand_cif alias was filled but
    # "ligand" is the actual required input name
    if missing and "ligand" in missing:
      if "ligand_cif" in selected_files:
        selected_files["ligand"] = selected_files.pop(
          "ligand_cif")
        missing.remove("ligand")
    # Special case: phenix.autobuild can rebuild a model "in place" and derive
    # the sequence from that input model, so a sequence file is not required
    # when a model is available.  We do NOT set rebuild_in_place here —
    # autobuild decides in-place vs. not on its own; we only stop REQUIRING the
    # sequence in this case.  Sequence stays required when no model is available
    # (nothing to derive from) and for all other programs.  The model slot is
    # OPTIONAL and auto-filled later (below), so it is not yet in selected_files
    # here — probe availability with the same helper the optional loop uses.
    if missing == ["sequence"] and program == "phenix.autobuild":
      _model_def = inputs.get("optional", {}).get("model")
      _model_avail = bool(_model_def) and bool(
        self._find_file_for_slot(
          program, "model", _model_def,
          available_files, context))
      if _model_avail:
        self._log(context,
          "BUILD: waiving required 'sequence' for phenix.autobuild — a "
          "model is available; autobuild can rebuild in place and derive "
          "the sequence from the model")
        missing.remove("sequence")
    if missing:
      self._log(context, "BUILD: Missing required inputs: %s" % ", ".join(missing))
      self._last_missing_slots = missing
      return None
    self._last_missing_slots = None

    # Auto-fill optional inputs
    for input_name in optional_inputs:
      if input_name in selected_files:
        continue

      input_def = inputs["optional"][input_name]

      # Skip auto-fill if input explicitly disables it (e.g., partial_model)
      if input_def.get("auto_fill") is False:
        continue

      file_found = self._find_file_for_slot(
        program, input_name, input_def,
        available_files, context
      )

      if file_found:
        selected_files[input_name] = file_found

    # Record any selections not already tracked
    # (Don't overwrite provenance from LLM/best_files/rfree_locked/etc.)
    for slot, filepath in selected_files.items():
      if slot not in self._selection_details:
        if isinstance(filepath, list):
          self._record_selection(slot, filepath[0] if filepath else None, "auto_selected")
        else:
          self._record_selection(slot, filepath, "auto_selected")

    # SUPPLEMENT: For multiple:true slots, the LLM often assigns only one
    # file (e.g. half_map=file2.ccp4).  The slot is now "filled", so
    # auto-fill above skips it.  But programs like resolve_cryo_em and
    # mtriage need ALL matching files (both half-maps).  Backfill from the
    # category to collect any files the LLM missed.
    all_input_defs = {}
    all_input_defs.update(inputs.get("required", {}))
    all_input_defs.update(inputs.get("optional", {}))
    for input_name, input_def in all_input_defs.items():
      if not input_def.get("multiple"):
        continue
      if input_name not in selected_files:
        continue  # truly empty — auto-fill already handled it
      existing = selected_files[input_name]
      existing_list = existing if isinstance(existing, list) else [existing]
      _prio = self._registry.get_input_priorities(program, input_name)
      collects_all = _prio.get("collect_all_categories")
      if (collects_all or _prio.get("chosen_file_alone")) and \
          self._user_chose_a_file_for(input_name, context):
        # the user chose a file (file_preferences): no others, and one
        # file, as the slot gets without collect_all_categories
        if len(existing_list) > 1:
          selected_files[input_name] = existing_list[:1]
        continue
      # Use _find_file_for_slot to collect ALL category matches
      all_found = self._find_file_for_slot(
        program, input_name, input_def,
        available_files, context)
      if not isinstance(all_found, list):
        continue  # single file or None — nothing to supplement
      if len(all_found) <= len(existing_list) and not collects_all:
        continue  # no extra files available (a slot that collects every
                  # file is merged by path below: the LLM may name two
                  # alternatives of one component and leave another out)
      # Merge: add files not already selected (_merge_by_path compares
      # them by os.path.realpath, so a link and its target are one file).
      new_files = _merge_by_path(existing_list, all_found)[
        len(existing_list):]
      existing_list.extend(new_files)
      added = [os.path.basename(f) for f in new_files]
      if added:
        selected_files[input_name] = existing_list
        self._log(context,
          "BUILD: Supplemented %s with %d file(s): %s"
          % (input_name, len(added), ", ".join(added)))
      if collects_all:
        # (a file named by the LLM is held to the same rule as one
        # collected here)
        plain = self._plain_paths_only(
          program, input_name, existing_list, context)
        if len(plain) < len(existing_list):
          selected_files[input_name] = plain

    # POST-SELECTION VALIDATION: Remove redundant half_map if full_map is present
    # Programs like map_to_model only need half-maps when no full map is available.
    # Having both causes confusion.
    # EXCEPTION 1: If the "full_map" is actually a categorized half_map (mis-selected
    # via generic 'map' category fallback), remove it instead and keep the half_maps.
    # EXCEPTION 2: Programs with keep_half_maps_with_full_map: true (e.g. map_to_model)
    # genuinely need both simultaneously.
    # EXCEPTION 3: Programs with prefers_half_maps: true (e.g. resolve_cryo_em,
    # mtriage, map_sharpening) need half-maps as source truth — drop the full_map.
    if "full_map" in selected_files and "half_map" in selected_files:
      prog_def = self._registry.get_program(program)
      if prog_def and prog_def.get("keep_half_maps_with_full_map"):
        # Program explicitly needs both — don't remove either
        self._log(context, "BUILD: Keeping half_maps alongside full_map (%s uses both)" % program)
      elif prog_def and prog_def.get("prefers_half_maps"):
        # Program needs half-maps as source truth (e.g. resolve_cryo_em)
        # Drop the full_map, keep the half-maps
        self._log(context, "BUILD: Keeping half_maps, removing full_map (%s prefers half-maps)" % program)
        del selected_files["full_map"]
      else:
        full_map_path = selected_files["full_map"]
        if isinstance(full_map_path, list):
          full_map_path = full_map_path[0] if full_map_path else ""
        # Check if this "full_map" is actually a half map.
        # A genuine full map is in full_map OR optimized_full_map category;
        # a mis-selected half map is in half_map and NOT in either full_map category.
        half_map_files = context.categorized_files.get("half_map", [])
        genuine_full_map_files = (
          context.categorized_files.get("full_map", []) +
          context.categorized_files.get("optimized_full_map", [])
        )
        if full_map_path in half_map_files and full_map_path not in genuine_full_map_files:
          # The "full_map" is a mis-selected half map — remove it, keep half_maps
          self._log(context, "BUILD: Removing mis-selected full_map=%s (it's actually a half-map)" %
               os.path.basename(str(full_map_path)))
          del selected_files["full_map"]
        else:
          # Genuine full_map — remove redundant half_maps
          self._log(context, "BUILD: Removing redundant half_map (full_map already selected)")
          del selected_files["half_map"]

    # Also check for programs with requires_full_map that shouldn't get any half-maps
    prog_def = self._registry.get_program(program)
    if prog_def and prog_def.get("requires_full_map"):
      # Check if any selected file is actually a half-map
      for slot in list(selected_files.keys()):
        filepath = selected_files[slot]
        if isinstance(filepath, str):
          check_files = [filepath]
        elif isinstance(filepath, list):
          check_files = filepath
        else:
          continue
        for f in check_files:
          if f in context.categorized_files.get("half_map", []):
            self._log(context, "BUILD: Removing %s=%s (half-map in requires_full_map program)" %
                 (slot, os.path.basename(f)))
            del selected_files[slot]
            break

    # POST-SELECTION: Remove redundant map/map_coeffs overlap.
    # Programs like map_correlations accept both map and map_coeffs inputs.
    # When both are available, use the appropriate one for the experiment type:
    #   X-ray  → prefer map_coeffs (MTZ), drop the map
    #   CryoEM → prefer map, drop the map_coeffs
    if "full_map" in selected_files and "data_mtz" in selected_files:
      exp_type = getattr(context, "experiment_type", "") or ""
      if exp_type == "xray":
        self._log(context,
          "BUILD: Dropping full_map (X-ray: prefer map_coeffs over map)")
        del selected_files["full_map"]
      elif exp_type == "cryoem":
        self._log(context,
          "BUILD: Dropping data_mtz (cryo-EM: prefer map over map_coeffs)")
        del selected_files["data_mtz"]

    # Final check: if program has no required inputs, at least one optional
    # input must be filled (prevents useless commands like "phenix.mtriage" alone)
    if not required_inputs and not selected_files:
      self._log(context, "BUILD: No files selected for %s (all inputs optional but none available)" % program)
      return None

    return selected_files

  def _recovery_file_is_available(self, recovery_file):
    """Whether the file a recovery was recorded for is one of the
    available files: listed as recorded, or under another name for the
    same existing file (a link, whatever its name).  The labels then go
    to that file only.

    The answer is kept for the current set of available files, so the
    files are compared once for each recovery; a recovery file that does
    not exist here (for example on the client) is compared with none."""
    if self._recovery_available_for is not self._available_paths:
      self._recovery_available_for = self._available_paths
      self._recovery_available = {}
    if recovery_file not in self._recovery_available:
      available = recovery_file in self._available_paths
      if not available and os.path.exists(recovery_file):
        for path in self._available_paths:
          if _is_same_existing_file(path, recovery_file):
            available = True
            break
      self._recovery_available[recovery_file] = available
    return self._recovery_available[recovery_file]

  def _correct_file_path(self, filepath: Any, basename_to_path: Dict[str, str],
             available_files: List[str]) -> Optional[str]:
    """Correct/validate a file path from LLM."""
    if isinstance(filepath, list):
      # Handle multiple files
      corrected = []
      for fp in filepath:
        c = self._correct_single_path(fp, basename_to_path, available_files)
        if c:
          corrected.append(c)
      return corrected if corrected else None
    else:
      return self._correct_single_path(filepath, basename_to_path, available_files)

  def _correct_single_path(self, filepath: str, basename_to_path: Dict[str, str],
              available_files: List[str]) -> Optional[str]:
    """Correct a single file path.

    A request that carries a folder and is one of the available files is
    that file, returned as requested.  If it is not listed as given but an
    available file with its basename is the same file (reached through a
    link), that available file is returned.  A
    bare file name, and any other path, is looked up by basename; of
    several available files with that basename the last is returned.
    """
    if not filepath:
      return None
    basename = os.path.basename(filepath)
    if basename != filepath:
      if filepath in available_files:
        return filepath
      real_path = os.path.realpath(filepath)
      for candidate in available_files:
        if (candidate and os.path.basename(candidate) == basename
            and os.path.realpath(candidate) == real_path):
          return candidate
    if basename in basename_to_path:
      return basename_to_path[basename]
    return None

  # file_preferences keys and the input slots each may fill
  PREF_SLOT_MAP = {
    "model":          ["model", "pdb_file", "pdb"],
    "sequence":       ["sequence", "seq_file"],
    "data_mtz":       ["data_mtz", "hkl_file"],
    "map_coeffs_mtz": ["map_coeffs_mtz"],
  }

  def _user_chose_a_file_for(self, input_name, context):
    """Say whether file_preferences names a file for this input slot.
    Then the slot is not widened to other files: it keeps the file
    selected for it (the user's, or the one the LLM named in its
    place, as for a client without the capability)."""
    prefs = context.file_preferences() if callable(
      getattr(context, 'file_preferences', None)) else {}
    for key, slots in self.PREF_SLOT_MAP.items():
      if prefs.get(key) and input_name in slots:
        return True
    return False

  def _shows_what_is_no_ligand(self, entry):
    """True if the files in the command of a history entry are no
    ligands: the run did not fail, and its program is one the agent
    knows (programs.yaml) that has no slot for a ligand PDB file.

    The agent writes a file into such a command only for a slot, and
    none of its slots is a ligand's.  A program the agent does not
    know shows nothing (it may have prepared the ligand), and neither
    does one that takes a ligand PDB file (phenix.ligandfit,
    phenix.pdbtools).

    Parameters
    ----------
    entry : dict
        A history entry, with "program", "command", "result" and
        possibly "status".

    Returns
    -------
    bool
    """
    try:
      from libtbx.langchain.agent.workflow_state import _run_failed
    except ImportError:
      from agent.workflow_state import _run_failed
    if not isinstance(entry, dict):
      return False
    program, command = entry.get("program"), entry.get("command")
    if not isinstance(program, str) or not isinstance(command, str):
      return False
    if _run_failed(entry.get("result", ""), entry.get("status")):
      return False
    # (the registry knows a program with or without "phenix.")
    definition = self._registry.get_program(program.strip().lower())
    if not isinstance(definition, dict):
      return False
    # (its slots, required and optional)
    for slots in (definition.get("inputs") or {}).values():
      for name, slot in (slots or {}).items():
        if "ligand" in name and ".pdb" in (
            (slot or {}).get("extensions") or []):
          return False
    return True

  # A keyword before a value (model=, --model=, a.b.c=), and a word of
  # a command as the agent writes one, up to the next blank: without a
  # quote in it; or, after a keyword or not, a text in single quotes as
  # shlex.quote writes it (an apostrophe as '"'"') or in double quotes
  # (_words_of).
  _KEYWORD = r"-{0,2}[A-Za-z_][\w.\-]*="
  _WORD = re.compile(
    r"""(?P<bare>[^ '"]+)(?= |\Z)"""
    r"""|(?P<keyword>%s)?"""
    r"""(?:'(?P<single>(?:[^']|'"'"')*)'|"(?P<double>[^"]*)")(?= |\Z)"""
    % _KEYWORD)

  # The last part of a keyword whose value is a text and no file
  # (_keyword_of_an_output).
  _TEXT_KEYWORDS = ("title", "project")

  @classmethod
  def _keyword_of_an_output(cls, keyword):
    """True if the value after a keyword names what a run writes, or
    is a text, and so is no file that the run reads.

    The keyword is read by its parts between dots: one of them begins
    with "output" (output.prefix=, real_space_refine.output.file_name=,
    output_prefix=), or the last one begins or ends with "out"
    (outfile=, pdb_out=, xyzout=), ends with "prefix", or ends with a
    word of _TEXT_KEYWORDS (title=, job_title=, project=).

    Parameters
    ----------
    keyword : str
        A keyword as it stands in a command, with its "=".

    Returns
    -------
    bool
    """
    parts = keyword.lstrip("-").rstrip("=").lower().split(".")
    last = parts[-1]
    if any(part.startswith("output") for part in parts):
      return True
    return (last.startswith("out") or last.endswith("out")
            or last.endswith("prefix") or last.endswith(cls._TEXT_KEYWORDS))

  @classmethod
  def _words_of(cls, command):
    """For each word of a command, what it can be the name of.

    The agent joins the words of a command with blanks, and puts a
    name that holds a blank in single quotes (_quote_if_needed).  So
    a command is read only if all of it is made of words in those
    forms (_WORD), with blanks between them; any other white space is
    a character of a word, at the ends of the command too.  Anything
    else is not read at all, because its words cannot be told apart
    for certain: a quote inside a word, a quote that is not closed,
    text joined to a quoted text, a blank after a backslash.

    A text in quotes is a name as it is, with or without a keyword in
    front of the quotes.  A word without quotes can be a name, or a
    keyword and a name (model=/w/m.pdb).  After the keyword of an
    output (_keyword_of_an_output) there is no name of an input.

    Parameters
    ----------
    command : str
        The command of a history entry.

    Returns
    -------
    list of tuple of str, or None
        For each word the texts it can be the name of; None if the
        command is not read.
    """
    if "\\ " in command:
      return None
    words, at = [], 0
    for found in cls._WORD.finditer(command):
      if command[at:found.start()].strip(" "):
        return None
      at = found.end()
      text = found.group("bare")
      if text is None:
        text = found.group("double")
        if text is None:
          text = found.group("single").replace("'\"'\"'", "'")
        before = found.group("keyword")
        if before and cls._keyword_of_an_output(before):
          words.append(())
        else:
          words.append((text,))
        continue
      keyword = re.match(cls._KEYWORD, text)
      if not keyword:
        words.append((text,))
      elif cls._keyword_of_an_output(keyword.group()):
        words.append((text,))
      else:
        words.append((text, text[keyword.end():]))
    return None if command[at:].strip(" ") else words

  @classmethod
  def _files_named_in(cls, command, files):
    """Of the files of a session, those that a command names.

    A word names a file where it can be the name of one file of the
    session, character for character, and of one only (_words_of).
    The agent writes the word model=/w/x.pdb for the file /w/x.pdb and
    for a file of that whole name: in a session that holds both, the
    word names neither.  A name written another way (without its
    folders, with other folders) names nothing.

    The agent puts quotes around a name only if it holds a blank
    (_quote_if_needed).  A name with a quote in it and no blank
    therefore puts a quote into a word, and the words of a command can
    then be told apart in more than one way: in a session with such a
    name no command is read.

    Parameters
    ----------
    command : str
        The command of a history entry.
    files : set of str
        All the files of the session, as the session names them.

    Returns
    -------
    set of str
        Those of the files that the command names.
    """
    if any(_quote_if_needed(f) == f and ("'" in f or '"' in f)
           for f in files):
      return set()
    named = set()
    for texts in cls._words_of(command) or ():
      found = [text for text in texts if text in files]
      if len(found) == 1:
        named.update(found)
    return named

  def _files_known_as_no_ligand(self, files, context):
    """Of the given files, those that the session shows to be something
    else than a ligand.

    What shows it: the file is chosen for another slot of this command,
    the client's best files give it (under a ligand entry it is a
    known ligand, and the caller asks about that first), or the
    command of a run of the history names it
    (_shows_what_is_no_ligand, _files_named_in).  In each of the three the
    file is named exactly as the session names it; a name written
    another way shows nothing, and the file then stays a candidate, as
    it was before this rule.

    Parameters
    ----------
    files : list of str
        The files asked about.
    context : CommandContext
        Its best_files and history are read.

    Returns
    -------
    set of str
        Those of the files that are known to be no ligand.
    """
    # (a slot or an entry can hold one file or a list of files)
    named = []
    for slot, details in (getattr(self, "_selection_details", None)
                          or {}).items():
      if slot != "ligand" and isinstance(details, dict):
        named.append(details.get("path"))
    named.extend((context.best_files or {}).values())
    known = set()
    for value in named:
      known.update(
        item for item in (
          value if isinstance(value, (list, tuple)) else [value])
        if isinstance(item, str))
    # (a word of a command is read against all the files of the
    # session, not only against those asked about)
    session = set(files).union(getattr(self, "_available_paths", None) or ())
    for entry in context.history or []:
      if self._shows_what_is_no_ligand(entry):
        known.update(self._files_named_in(entry["command"], session))
    return set(f for f in files if f in known)

  def _server_ligand_candidates(self, candidates, context):
    """The candidates for the ligand slot on the server, where the
    client's files cannot be read.

    A file that is no PDB file stays.  A PDB file stays if it is known
    to be a ligand: it is in the category "ligand" (by its name; a
    fitted ligand is there too), or the client's best files give it as
    a ligand (ligand_hints_of: by the name without folders).  A PDB
    file is left out if it is known to be something else: its name
    gave it a category of its own (it is not in "unclassified_pdb"),
    or the session shows it (_files_known_as_no_ligand).  A PDB file
    that nothing is known about (a ligand under a neutral name, or a
    file whose name the session writes in more than one way) stays
    where no candidate is known to be a ligand; of several such files
    the later steps choose as they did before this rule.  Where that
    leaves no PDB file (the slot empty, or with a CIF file, which may
    be another compound), a PDB file that only its name put out stays
    too; an only candidate does so if another slot of the command
    already has its PDB file.

    Parameters
    ----------
    candidates : list of str
        The files that passed the earlier steps for the slot.
    context : CommandContext
        Its categorized_files, best_files and history are read.

    Returns
    -------
    list of str
        The candidates that stay, in their order.
    """
    try:
      from libtbx.langchain.agent.workflow_state import ligand_hints_of
    except ImportError:
      from agent.workflow_state import ligand_hints_of
    categories = context.categorized_files or {}
    hinted = ligand_hints_of(context.best_files) or ()
    # (a hinted file is under a ligand entry of the best files; it is
    # asked about as a ligand before it is asked about as another file)
    # (only PDB files: a known CIF file does not put an unknown PDB
    # file out, the choice between the two is made later, as before)
    ligands = set(
      f for f in candidates
      if f.lower().endswith('.pdb')
      and (f in (categories.get("ligand") or [])
           or os.path.basename(f) in hinted))
    unclassified = set(categories.get("unclassified_pdb") or [])
    no_ligands = self._files_known_as_no_ligand(candidates, context)
    kept = []
    for f in candidates:
      if not f.lower().endswith('.pdb') or f in ligands:
        kept.append(f)
      elif f not in unclassified or f in no_ligands:
        self._log(context, "BUILD: Left out of the ligand slot (known "
            "to be something else): %s" % os.path.basename(f))
      elif ligands:
        self._log(context, "BUILD: Left out of the ligand slot (not "
            "known to be a ligand, and another file is): %s"
            % os.path.basename(f))
      else:
        self._log(context, "BUILD: Kept for the ligand slot (nothing "
            "says that it is something else): %s" % os.path.basename(f))
        kept.append(f)
    # Every PDB file left out and none known to be a ligand: the rule
    # would leave the slot empty, or hand it to a file that is still
    # there (a CIF file, which may be another compound).  A PDB file
    # that only its name put out (the session does not show it as
    # something else) then stays, and the choice is the one made
    # before the rule.  (Where the only candidate is left out, only
    # if another slot of this command has its PDB file: the command
    # then has its model, and the candidate is not that file.)
    has_model = False
    for slot, details in (getattr(self, "_selection_details", None)
                          or {}).items():
      if (slot != "ligand" and isinstance(details, dict)
          and str(details.get("path") or "").lower().endswith('.pdb')):
        has_model = True
    if ((kept or len(candidates) > 1 or has_model) and not ligands
        and not [f for f in kept if f.lower().endswith('.pdb')]):
      by_name_only = set(f for f in candidates
                         if f not in kept and f not in no_ligands)
      if by_name_only:
        self._log(context, "BUILD: Kept for the ligand slot (left out "
            "by the name alone, and no other PDB file stays): %s"
            % ", ".join(sorted(os.path.basename(f) for f in by_name_only)))
        return [f for f in candidates if f in kept or f in by_name_only]
    return kept

  def _find_file_for_slot(self, program: str, input_name: str, input_def: dict,
              available_files: List[str], context: CommandContext
              ) -> Optional[str]:
    """
        Find the file(s) for an input slot.

        The file chosen as usual (_find_one_file_for_slot).  For a multiple
        slot whose input_priorities list collect_all_categories (picard's
        search models), every other eligible file in those categories
        follows it.
        """
    result = self._find_one_file_for_slot(
      program, input_name, input_def, available_files, context)
    if not input_def.get("multiple"):
      return result
    priorities = self._registry.get_input_priorities(program, input_name)
    collect = priorities.get("collect_all_categories") or []
    if not collect:
      return result
    chosen = [] if result is None else (
      list(result) if isinstance(result, list) else [result])
    # the exclusions hold for the file chosen as usual too
    excluded = self._excluded_files(priorities, context)
    chosen = [f for f in chosen if f not in excluded]
    more = self._eligible_files(input_def, priorities, collect, context)
    keep = self._plain_paths_only(
      program, input_name, _merge_by_path(chosen, more), context)
    chosen = [f for f in chosen if f in keep]
    more = [f for f in more if f in keep]
    merged = _merge_by_path(chosen, more)
    if len(merged) > len(chosen):
      self._log(context, "BUILD: %s: %d file(s) from %s" % (
        input_name, len(merged), collect))
      self._record_selection(input_name, merged, "collect_all_categories")
    return merged or None

  def _plain_paths_only(self, program, input_name, files, context):
    """
        Of several files for one slot, those whose path a command line
        carries whole (read_whole_from_command), as in
        _expand_capability_slots: another is read in pieces by the graph's
        validation or by the client.  Each file left out is named to the
        user once (get_user_notes()).  When no file has a plain path
        the files are returned as they are.

        Parameters
        ----------
        program : str
        input_name : str
            The slot.
        files : list of str
        context : CommandContext

        Returns
        -------
        list of str
        """
    plain = [f for f in files if read_whole_from_command(f)]
    if not plain:
      return list(files)
    for f in files:
      if f not in plain:
        self._note_left_out(f, program, input_name, context)
    return plain

  def _note_left_out(self, path, program, input_name, context):
    """Tell the user, once, that a file is left out of a slot because a
    command line does not carry its path whole (get_user_notes(); the
    graph adds them to the warnings the client prints)."""
    note = (
      "%s is not given to %s as %s: a command line does not "
      "carry its path whole (a space, a quote, a \"+\" or "
      "another such character in the file or folder name). "
      "Rename the file or folder to have it used." % (
        os.path.basename(path), program, input_name))
    if note not in self._user_notes:
      self._user_notes.append(note)
      self._log(context, "BUILD: %s left out of %s (path not plain)"
                % (os.path.basename(path), input_name))

  def _program_written_inputs(self, slot):
    """File name patterns (program_written_inputs of file_categories.yaml)
    of the files a program writes for later steps, for the category of
    the slot; [] when it has none or the file cannot be read."""
    try:
      from libtbx.langchain.knowledge.yaml_loader import load_file_categories
    except ImportError:
      try:
        from knowledge.yaml_loader import load_file_categories
      except ImportError:
        return []
    category = self.SLOT_TO_BEST_CATEGORY.get(slot, slot)
    entry = (load_file_categories() or {}).get(category) or {}
    return list(entry.get("program_written_inputs") or [])

  def _expand_capability_slots(self, program, files, context):
    """
        Give every eligible file to the slots whose multiple_with_capability
        names a capability the client declared.

        The slot is chosen as a single file like any other; here, last
        before the command is written, the other files of its categories
        (its input_priorities categories, or the category named like the
        slot) are added after the chosen one.  Files are compared by real
        path.  A client without the capability, or a slot with one
        eligible file, or a slot whose file the user chose
        (file_preferences), is left with the single file chosen.

        The slots given a list are recorded in self._list_slots, which
        tells the registry to write those lists out in full.  A list the
        LLM gave is cut to its first file; for a client with the
        capability the other eligible files are then added, and any
        other client keeps the one file.

        Parameters
        ----------
        program : str
        files : dict
            Slot name -> selected file; changed in place (the slot's
            value becomes a list when files are added).
        context : CommandContext
        """
    self._list_slots = set()
    # (the user notes are emptied when a build starts: the choice of
    # files, before this step, adds to it too)
    capabilities = capability_list(context.client_capabilities)
    if not files:
      return
    prog_def = self._registry.get_program(program) or {}
    inputs = prog_def.get("inputs", {}) or {}
    for group in ("required", "optional"):
      for slot, input_def in (inputs.get(group) or {}).items():
        needed = (input_def or {}).get("multiple_with_capability")
        if not needed:
          continue
        chosen = files.get(slot)
        if isinstance(chosen, (list, tuple)):
          # the LLM named several files: the first is the one used for
          # any client, as before
          chosen = chosen[0] if chosen else None
          files[slot] = chosen
        if not chosen or needed not in capabilities:
          continue
        if self._user_chose_a_file_for(slot, context):
          continue  # the user chose a file (file_preferences): no others
        priorities = self._registry.get_input_priorities(program, slot)
        categories = priorities.get("categories") or [
          self.SLOT_TO_BEST_CATEGORY.get(slot, slot)]
        # (only a file with a plain path is added: a path with a space, a
        # quote, a "+" or, on the server, a ":" or a "\\", in the name or
        # in a folder, is read in pieces by the graph's validation or by
        # the client)
        eligible = self._eligible_files(
          input_def, priorities, categories, context)
        # (when the chosen file's own folder has such a name, as with a
        # project folder named with a space, a file with a plain name in
        # that folder is read as the chosen file is, and is added)
        added = [f for f in eligible if _read_as_file_is(f, chosen)]
        # (a file a program wrote for later steps, the model's sequence
        # from map_sharpening, is not put beside the user's file, which
        # states the same molecule: it is not added, and when it is the
        # file chosen nothing is added to it)
        written = self._program_written_inputs(slot)
        if written:
          def _is_written(path):
            return any(fnmatch.fnmatch(os.path.basename(path), w)
                       for w in written)
          if _is_written(chosen):
            continue
          added = [f for f in added if not _is_written(f)]
          eligible = [f for f in eligible if not _is_written(f)]
        merged = _merge_by_path([chosen], added)
        # a file left out is named to the user (get_user_notes(); the
        # graph adds them to the warnings the client prints)
        for f in _merge_by_path([chosen], eligible)[1:]:
          if f not in added:
            self._note_left_out(f, program, slot, context)
        if len(merged) > 1:
          files[slot] = merged
          self._list_slots.add(slot)
          self._log(context,
            "BUILD: %s takes %d files (client capability %s): %s" % (
              slot, len(merged), needed,
              ", ".join(os.path.basename(f) for f in merged)))

  def _excluded_files(self, priorities, context):
    """Every file in the slot's exclude_categories."""
    excluded = set()
    for cat in priorities.get("exclude_categories", []):
      excluded.update(context.categorized_files.get(cat, []))
    return excluded

  def _eligible_files(self, input_def, priorities, categories, context):
    """
        Every file in the given categories that the slot accepts: the right
        extension, not matching its exclude_patterns, in none of its
        exclude_categories (here membership of a listed category does not
        override an exclusion: beta_modified.pdb is both unclassified_pdb
        and refined, and a placed model is not a search model) and not
        excluded by the user.
        """
    extensions = input_def.get("extensions", [])
    exclude_patterns = input_def.get("exclude_patterns", [])
    excluded = self._excluded_files(priorities, context)
    user_excl = (context.excluded_files()
                 if callable(getattr(context, 'excluded_files', None)) else [])
    user_excl = set(os.path.basename(e).lower() for e in (user_excl or []))
    return self._files_in_categories(
      categories, extensions, exclude_patterns, context,
      lambda f: (f in excluded
                 or os.path.basename(f).lower() in user_excl))

  def _files_in_categories(self, categories, extensions, exclude_patterns,
                           context, is_excluded):
    """
        Every file of the given categories, each once and in their order,
        that is_excluded(file) does not exclude and that has one of the
        extensions and passes exclude_patterns.  The caller gives the
        exclusion rule: the two callers differ in it.
        """
    found = []
    seen = set()
    for cat in categories:
      for f in context.categorized_files.get(cat, []):
        if (f not in seen and not is_excluded(f)
            and _slot_takes_file_name(f, extensions, exclude_patterns)):
          found.append(f)
          seen.add(f)
    return found

  def _find_one_file_for_slot(self, program: str, input_name: str,
              input_def: dict, available_files: List[str],
              context: CommandContext) -> Optional[str]:
    """
        Find the best file for an input slot.

        Priority:
        1. Locked rfree_mtz (for MTZ in X-ray refinement)
        2. Best files (from BestFilesTracker)
        3. Category-based selection (input_priorities)
        4. Extension/pattern fallback
        """
    extensions = input_def.get("extensions", [])
    is_multiple = input_def.get("multiple", False)

    # v119.H10/H12: honor exclude_patterns from input_def at every
    # selection path inside _find_one_file_for_slot.
    # Pre-H10, exclude_patterns was only consulted at PRIORITY 4
    # (extension fallback).  PRIORITY 2 (best_files), PRIORITY 2.5
    # (recovery strategies), PRIORITY 3 (category-based), and
    # PRIORITY 3.5 (fallback best_files) all bypassed it.
    # The AIAgent_62 cycle-7 crash ("wrong number of models" when
    # refine_001_001.cif was passed as a positional second model
    # to phenix.refine) was caused by PRIORITY 3 category-match
    # picking a model mmCIF for the ligand_cif slot, even though
    # the slot's exclude_patterns explicitly listed "refine_".
    # H12: consolidated H10's closure into a module-level helper
    # (_file_passes_exclude_patterns).  We extract the list once
    # here so the per-site checks below are a single function call.
    _exclude_patterns = input_def.get("exclude_patterns", [])

    # PRIORITY 1: Locked R-free data_mtz (X-ray refinement only)
    # Some programs (e.g., autosol) need original data, not rfree-locked MTZ
    priorities = self._registry.get_input_priorities(program, input_name)
    skip_rfree = priorities.get("skip_rfree_lock", False)
    if not skip_rfree and input_name in ("data_mtz", "hkl_file", "data") and context.rfree_mtz:
      if self._file_is_available(context.rfree_mtz):
        self._log(context, "BUILD: Using LOCKED R-free data_mtz for %s" % input_name)
        self._record_selection(input_name, context.rfree_mtz, "rfree_locked")
        return context.rfree_mtz

    # Check if input_priorities specifies a specific subcategory
    # If so, skip generic best_files and use category-based selection instead
    priority_categories = priorities.get("categories", [])

    # Subcategories that are more specific than generic best_files
    # These indicate the program needs a specific type of file, not just any "best" file
    specific_subcategories = {"original_data_mtz", "phased_data_mtz", "half_map", "full_map",
                 "optimized_full_map",
                 "ligand_fit_output", "with_ligand", "processed_predicted",
                 "refine_map_coeffs", "denmod_map_coeffs", "predict_build_map_coeffs"}
    uses_specific_subcategory = any(cat in specific_subcategories for cat in priority_categories)

    # PRIORITY 2: Best files (but respect exclude_categories and skip if specific subcategory needed)
    if not uses_specific_subcategory:
      best_category = self.SLOT_TO_BEST_CATEGORY.get(input_name, input_name)
      best_path = self._best_path(context.best_files.get(best_category))
      if best_path and self._file_is_available(best_path):
        # Verify extension matches
        if any(best_path.lower().endswith(ext) for ext in extensions):
          # Check if best file is in an excluded category
          exclude_categories = priorities.get("exclude_categories", [])
          excluded = self._should_exclude(
            best_path, exclude_categories, priority_categories,
            context.categorized_files)
          # v119.H10/H12: also honor exclude_patterns from input_def
          if not excluded and not _file_passes_exclude_patterns(best_path, _exclude_patterns):
            self._log(context, "BUILD: Skipping best_%s (matches exclude_patterns: %s)" %
                (best_category, os.path.basename(best_path)))
            excluded = True
          if not excluded:
            self._log(context, "BUILD: Using best_%s for %s" % (best_category, input_name))
            self._record_selection(input_name, best_path, "best_files")
            return best_path
          else:
            self._log(context, "BUILD: Skipping best_%s (in excluded category)" % best_category)
    else:
      self._log(context, "BUILD: Skipping best_files for %s (program needs specific subcategory: %s)" %
          (input_name, priority_categories))

    # PRIORITY 2.5: Files with recovery strategies
    # When a recoverable error identified the correct labels for a file,
    # prefer that file over others (prevents auto-fill from picking a
    # different MTZ during forced retry).
    if context.recovery_strategies and extensions:
      for recovery_file in context.recovery_strategies:
        recovery_base = os.path.basename(recovery_file)
        # Check if this recovery file is available and has the right extension
        for avail in available_files:
          if (avail and _is_recovery_file(
                avail, recovery_file,
                self._recovery_file_is_available(recovery_file)) and
              any(avail.lower().endswith(ext) for ext in extensions)):
            # v119.H10/H12: honor exclude_patterns even for recovery files
            if not _file_passes_exclude_patterns(avail, _exclude_patterns):
              self._log(context, "BUILD: Recovery file rejected (matches exclude_patterns): %s" %
                  recovery_base)
              continue
            if self._outside_listed_categories(avail, priorities,
                                               context.categorized_files,
                                               context.client_capabilities):
              self._log(context, "BUILD: Recovery file rejected (not in %s): %s" %
                  (priorities.get("categories"), recovery_base))
              continue
            self._log(context, "BUILD: Using file with recovery strategy for %s: %s" %
                (input_name, recovery_base))
            self._record_selection(input_name, avail, "recovery_preferred")
            return avail

    # PRIORITY 3: Category-based selection (from input_priorities)
    #
    # This supports semantic parent categories with subcategory preferences:
    #   categories: [model]  - Request by parent category
    #   prefer_subcategories: [refined, phaser_output]  - Preference order within parent
    #   fallback_categories: [search_model]  - Try these if primary is empty
    #   exclude_categories: [ligand]  - Never use these
    prefer_subcategories = priorities.get("prefer_subcategories", [])
    fallback_categories = priorities.get("fallback_categories", [])
    exclude_categories = priorities.get("exclude_categories", [])

    def is_excluded(f):
      """Check if file is in any excluded category OR is user-excluded via file_preferences."""
      if self._should_exclude(f, exclude_categories, priority_categories,
                  context.categorized_files):
        return True
      # D1: user-specified exclude list (basename comparison)
      user_excl = context.excluded_files() if callable(getattr(context, 'excluded_files', None)) else []
      if user_excl:
        fbn = os.path.basename(f).lower()
        if any(os.path.basename(e).lower() == fbn for e in user_excl):
          self._log(context, "BUILD: file_preference exclude removed (cat): %s" % os.path.basename(f))
          return True
      return False

    def find_in_categories(categories, prefer_subs=None):
      """
            Find best file from given categories.
            If prefer_subs is provided, check those subcategories first (in order),
            then fall back to the full category.
            """
      # If subcategory preferences are specified, check those first
      if prefer_subs:
        for subcat in prefer_subs:
          subcat_files = context.categorized_files.get(subcat, [])
          valid_files = [f for f in subcat_files
                 if not is_excluded(f)
                 and _slot_takes_file_name(f, extensions, _exclude_patterns)]  # v119.H10/H12
          if valid_files:
            self._log(context, "BUILD: Found file in preferred subcategory '%s'" % subcat)
            return self._get_most_recent_file(valid_files)

      # Then check the parent categories
      for cat in categories:
        cat_files = context.categorized_files.get(cat, [])
        valid_files = [f for f in cat_files
               if not is_excluded(f)
               and _slot_takes_file_name(f, extensions, _exclude_patterns)]  # v119.H10/H12
        if valid_files:
          self._log(context, "BUILD: Found file in category '%s'" % cat)
          return self._get_most_recent_file(valid_files)

      return None

    if priority_categories:
      if is_multiple:
        # For multiple-file slots (e.g. half_map for resolve_cryo_em / mtriage),
        # collect ALL valid files from every priority category — not just the
        # most-recent one.  find_in_categories() always returns a single file so
        # it must not be used for is_multiple slots.
        all_valid = self._files_in_categories(
          priority_categories, extensions, _exclude_patterns, context,
          is_excluded)  # v119.H10/H12
        if all_valid:
          self._log(context, "BUILD: Found %d files for multiple slot '%s' in categories %s" % (
            len(all_valid), input_name, priority_categories))
          self._record_selection(input_name, all_valid, "category_multiple")
          return all_valid
      else:
        # Try primary categories with subcategory preferences
        result = find_in_categories(priority_categories, prefer_subcategories)
        if result:
          return result

      # Try fallback categories if specified
      if fallback_categories:
        self._log(context, "BUILD: No files in primary categories, trying fallback")
        result = find_in_categories(fallback_categories)
        if result:
          return result

    # PRIORITY 4: Extension-based fallback with recency preference
    #
    # GUARD: require_best_files_only — some slots (like ligandfit's
    # map_coeffs_mtz) should ONLY be filled from best_files, never from
    # extension matching.  This prevents the raw Fobs MTZ from being used
    # where map coefficients are required.
    if input_def.get("require_best_files_only"):
      # Try best_files one more time (may have been skipped due to
      # uses_specific_subcategory logic above)
      best_category = self.SLOT_TO_BEST_CATEGORY.get(input_name, input_name)
      best_path = self._best_path(context.best_files.get(best_category))
      if best_path and self._file_is_available(best_path):
        if any(best_path.lower().endswith(ext) for ext in extensions):
          # v119.H10/H12: honor exclude_patterns even on require_best_files_only path
          if not _file_passes_exclude_patterns(best_path, _exclude_patterns):
            self._log(context, "BUILD: require_best_files_only: best_%s rejected "
                "(matches exclude_patterns): %s" % (best_category, os.path.basename(best_path)))
            return None
          self._log(context, "BUILD: require_best_files_only: using best_%s for %s" %
              (best_category, input_name))
          self._record_selection(input_name, best_path, "best_files_required")
          return best_path
      self._log(context, "BUILD: require_best_files_only: no best_%s available for %s, "
          "skipping extension fallback" % (best_category, input_name))
      return None

    # SPECIAL: For half_map slot, only use files explicitly categorized as half-maps
    # Don't fall back to extension matching - this prevents the same file from being
    # used as both full_map and half_map
    if input_name == "half_map":
      half_map_files = context.categorized_files.get("half_map", [])
      if half_map_files:
        if is_multiple:
          return half_map_files
        return self._get_most_recent_file(half_map_files)
      return None  # No half-maps available

    # SPECIAL: If program requires a specific subcategory (like refined_mtz),
    # don't fall back to generic extension matching.
    # This prevents ligandfit from using input MTZ when it needs refined MTZ with map coefficients.
    if uses_specific_subcategory:
      # FALLBACK: try best_files even for specific-subcategory slots.
      # When category-based lookup fails (categorized_files doesn't contain
      # the file), best_files may still have the correct file — e.g. after
      # our supplemental file discovery populates best_files["map_coeffs_mtz"]
      # from record_result/_rebuild_best_files_from_cycles.
      best_category = self.SLOT_TO_BEST_CATEGORY.get(input_name, input_name)
      best_path = self._best_path(context.best_files.get(best_category))
      if best_path and self._file_is_available(best_path):
        if any(best_path.lower().endswith(ext) for ext in extensions):
          exclude_categories_check = priorities.get("exclude_categories", [])
          excluded = self._should_exclude(
            best_path, exclude_categories_check, priority_categories,
            context.categorized_files)
          # v119.H10/H12: also honor exclude_patterns at the fallback best_files path
          if not excluded and not _file_passes_exclude_patterns(best_path, _exclude_patterns):
            self._log(context, "BUILD: best_%s fallback rejected (matches exclude_patterns): %s" %
                (best_category, os.path.basename(best_path)))
            excluded = True
          # a slot that takes only its listed categories: a best file that
          # is known as something else (it is in a category, none of them
          # listed) is not the fallback (e.g. observed data as AutoBuild's
          # map_file); one in no category is, as before
          if not excluded and \
              self._in_categories(
                best_path, list(context.categorized_files or {}),
                context.categorized_files) and \
              self._outside_listed_categories(best_path, priorities,
                                              context.categorized_files,
                                              context.client_capabilities):
            self._log(context, "BUILD: best_%s fallback rejected (not in "
                "%s): %s" % (best_category, priorities.get("categories"),
                             os.path.basename(best_path)))
            excluded = True
          if not excluded:
            self._log(context, "BUILD: Using best_%s as fallback for %s "
                "(category lookup found no files)" % (best_category, input_name))
            self._record_selection(input_name, best_path, "best_files_fallback")
            return best_path
          else:
            self._log(context, "BUILD: best_%s is in excluded category, skipping" % best_category)

      # a slot that takes only its listed categories: a file in no
      # category that is named as one of them (also_listed_patterns)
      named = [f for f in available_files
               if any(f.lower().endswith(ext) for ext in extensions)
               and _file_passes_exclude_patterns(f, _exclude_patterns)
               and os.path.basename(f).lower() not in [
                 os.path.basename(e).lower()
                 for e in context.excluded_files()]
               and self._named_as_listed(
                 f, priorities, context.categorized_files)]
      if named:
        chosen = self._get_most_recent_file(named)
        self._log(context, "BUILD: %s: %s (in no category; named as %s)" % (
          input_name, os.path.basename(chosen),
          priorities.get("also_listed_patterns")))
        self._record_selection(input_name, chosen, "also_listed_patterns")
        return chosen
      self._log(context, "BUILD: No files found for required subcategory %s, skipping extension fallback" %
          priority_categories)
      return None

    candidates = [f for f in available_files
           if any(f.lower().endswith(ext) for ext in extensions)]

    # Apply user file_preferences.exclude (D1 fix)
    # User can say "exclude: [bad_model.pdb, old_data.mtz]" to block specific files
    user_exclude = context.excluded_files() if callable(getattr(context, 'excluded_files', None)) else []
    if user_exclude:
      user_exclude_bns = {os.path.basename(e).lower() for e in user_exclude}
      filtered = [f for f in candidates
            if os.path.basename(f).lower() not in user_exclude_bns]
      if len(filtered) < len(candidates):
        excluded_names = [os.path.basename(f) for f in candidates if f not in filtered]
        self._log(context, "BUILD: file_preference exclude removed: %s" % excluded_names)
      candidates = filtered

    # Apply exclude_categories from input_priorities (same as PRIORITY 3)
    # This prevents ligand files from being selected as search models, etc.
    if exclude_categories:
      candidates = [f for f in candidates
            if not self._should_exclude(
              f, exclude_categories, priority_categories,
              context.categorized_files)]

    # Apply exclude patterns from input_def
    exclude_patterns = input_def.get("exclude_patterns", [])
    if exclude_patterns:
      candidates = [f for f in candidates
             if not matches_exclude_pattern(
               os.path.basename(f), exclude_patterns)]

    # Content-based guard: reject small-molecule PDB files from model slots.
    # This catches files like atp.pdb or gdp.pdb that have no ligand-like
    # name pattern but are HETATM-only and should never be used as the
    # protein model.
    # Skip on server where client files aren't on disk (relies on
    # categorization having classified them correctly via ligand_hints).
    if (input_name in ("model", "protein", "pdb_file") and '.pdb' in extensions
        and context.files_local):
      filtered = []
      for f in candidates:
        if f.lower().endswith('.pdb'):
          try:
            try:
              from libtbx.langchain.agent.workflow_state import _pdb_is_small_molecule
            except ImportError:
              from agent.workflow_state import _pdb_is_small_molecule
            if _pdb_is_small_molecule(f):
              self._log(context, "BUILD: Excluded small-molecule PDB from model slot: %s" %
                  os.path.basename(f))
              continue
          except Exception:
            pass
        filtered.append(f)
      candidates = filtered

    # Inverse guard: reject protein PDB files from ligand slot.
    # The ligand slot should only contain small-molecule files.
    # This prevents the refined model from being used as the ligand.
    # Uses _pdb_is_protein_model (ratio-based protein check) rather than
    # "not _pdb_is_small_molecule" to avoid rejecting unreadable files.
    # NOTE: ratio-based check allows small files with some ATOM records
    # (e.g., nucleotide ligands like ATP, extracted binding-site fragments).
    # Skip on server where client files aren't on disk.
    if input_name == "ligand" and '.pdb' in extensions and context.files_local:
      filtered = []
      for f in candidates:
        if f.lower().endswith('.pdb'):
          try:
            try:
              from libtbx.langchain.agent.workflow_state import _pdb_is_protein_model
            except ImportError:
              from agent.workflow_state import _pdb_is_protein_model
            if _pdb_is_protein_model(f):
              self._log(context, "BUILD: Excluded protein PDB from ligand slot: %s" %
                  os.path.basename(f))
              continue
            else:
              self._log(context, "BUILD: Ligand guard passed for %s" %
                  os.path.basename(f))
          except Exception as e:
            self._log(context, "BUILD: Ligand guard skipped for %s (%s)" %
                (os.path.basename(f), e))
        filtered.append(f)
      candidates = filtered

    # On the server the client's files cannot be read, so the guard
    # above cannot run.  There the slot takes a PDB file known to be a
    # ligand, and otherwise the one PDB file that nothing says is
    # something else; where that leaves no PDB file, one that only
    # its name put out (_server_ligand_candidates).
    if (input_name == "ligand" and '.pdb' in extensions
        and not context.files_local):
      candidates = self._server_ligand_candidates(candidates, context)

    # Apply priority_patterns from input_def (prefer files matching these patterns)
    priority_patterns = input_def.get("priority_patterns", [])
    if priority_patterns and candidates:
      prioritized = [f for f in candidates
             if any(pat.lower() in os.path.basename(f).lower()
                for pat in priority_patterns)]
      if prioritized:
        self._log(context, "BUILD: Prioritizing files matching patterns: %s" % priority_patterns)
        candidates = prioritized

    # Apply prefer_patterns from input_def (prefer files matching these patterns)
    prefer_patterns = input_def.get("prefer_patterns", [])
    if prefer_patterns and candidates:
      preferred = [f for f in candidates
            if matches_exclude_pattern(
              os.path.basename(f), prefer_patterns)]
      if preferred:
        self._log(context, "BUILD: Preferring files matching patterns: %s" % prefer_patterns)
        candidates = preferred

    # NOTE: Half-map vs full-map categorization is handled by _categorize_files()
    # in workflow_state.py. If a single map was promoted to full_map, trust that decision.
    # We no longer filter out half-map-named files here.

    if candidates:
      if is_multiple:
        return candidates
      return self._get_most_recent_file(candidates)

    return None

  def _get_most_recent_file(self, file_list: List[str]) -> Optional[str]:
    """
        Get the most recent file from a list based on cycle numbering.

        Uses centralized cycle extraction from pattern_manager for consistency
        with graph_nodes and other parts of the agent.

        For files with numbered suffixes (e.g., rsr_011_real_space_refined_002.pdb),
        first sorts by primary cycle number, then by all numbers to handle
        within-cycle variants (rsr_001_..._002.pdb > rsr_001_..._001.pdb).
        """
    if not file_list:
      return None
    if len(file_list) == 1:
      return file_list[0]

    def sort_key(path):
      # Primary: cycle number (for cross-cycle comparison)
      cycle = extract_cycle_number(path, default=0)
      # Secondary: all numbers as tuple (for within-cycle comparison)
      all_nums = extract_all_numbers(path)
      # Tertiary: path string (deterministic tiebreaker that works
      # on both client and server — server cannot stat client files)
      return (cycle, all_nums, path)

    sorted_files = sorted(file_list, key=sort_key, reverse=True)
    return sorted_files[0]

  # =========================================================================
  # STEP 2: BUILD STRATEGY
  # =========================================================================

  def _build_strategy(
      self, program, context):
    """Build strategy flags from context, LLM hints,
    AND user directives.

    Priority (highest wins):
    1. User directives (program_settings)
    2. LLM suggestions - from planning step
    3. Auto-generated defaults (output_prefix, etc.)
    """
    strategy = {}

    # Start with LLM suggestions if provided
    if context.llm_strategy:
      strategy.update(context.llm_strategy)

    # CRITICAL: Resolution must come from verified
    # sources (mtriage, xtriage, log analysis), NOT
    # from LLM guessing.  Strip LLM-provided resolution
    # if there is no verified source to confirm it.
    if ("resolution" in strategy
        and context.llm_strategy
        and "resolution" in context.llm_strategy):
      verified_resolution = context.resolution
      if verified_resolution is None:
        hallucinated = strategy.pop("resolution")
        self._log(context,
          "BUILD: Stripped LLM-hallucinated "
          "resolution=%.1f (no verified source "
          "-- must run mtriage first)"
          % float(hallucinated))

    # Override with user directive program_settings
    if context.directives:
      prog_settings = context.directives.get(
        "program_settings", {})

      # Track normalized keys already set (prevents
      # duplicates when both "cycles" and
      # "macro_cycles" map to the same key)
      directive_keys_set = set()

      # Program-specific settings first, then default.  picard has no
      # settings of its own in directives: it takes the Phaser settings
      # it can (routing replaced Phaser by picard, and the settings
      # were made for Phaser).
      settings_keys = [program, "default"]
      if program == "phenix.voyager.picard":
        settings_keys = ["phenix.phaser", "default"]
      for settings_key in settings_keys:
        settings = prog_settings.get(
          settings_key, {})
        if program == "phenix.voyager.picard" and \
            settings_key == "phenix.phaser" and isinstance(settings, dict):
          # only those picard has strategy flags for, under picard's
          # names (mr_routing.phaser_settings_for_picard: "labels" is
          # obs_labels; any other setting keeps Phaser)
          try:
            from libtbx.langchain.agent import mr_routing as _mrr
          except ImportError:
            from agent import mr_routing as _mrr
          settings = _mrr.phaser_settings_for_picard(settings)
        if isinstance(settings, dict):
          for key, value in settings.items():
            # Map common aliases
            normalized_key = key
            if key == "cycles":
              if program == "phenix.real_space_refine":
                normalized_key = "macro_cycles"

            if normalized_key in directive_keys_set:
              continue
            directive_keys_set.add(normalized_key)

            strategy[normalized_key] = value
            self._log(context,
              "BUILD: Directive override: "
              "%s=%s (from %s)"
              % (normalized_key, value,
                 settings_key))

    # Validate space_group: LLM sometimes extracts
    # workflow descriptions (e.g. "determination")
    # or trailing prose (e.g. "P4 for refinement wit",
    # "C2 from phaser") as space group symbols.
    #
    # Strategy:
    # 1. Try cctbx.sgtbx on the full value (authoritative)
    # 2. If that fails, try progressive prefix shortening
    # 3. If cctbx unavailable, fall back to heuristic check
    if "space_group" in strategy:
      sg_val = str(strategy["space_group"]).strip()
      _sg_resolved = False
      try:
        from cctbx import sgtbx
        # Try the full value first
        try:
          sgi = sgtbx.space_group_info(sg_val)
          _ = sgi.group()
          # Valid — use canonical form
          canonical = str(sgi)
          if canonical != sg_val:
            self._log(context,
              "BUILD: Canonicalized space_group "
              "%r -> %r (cctbx.sgtbx)"
              % (sg_val, canonical))
          strategy["space_group"] = canonical
          _sg_resolved = True
        except (ValueError, RuntimeError):
          # Full value invalid — try prefix shortening
          # "P4 for refinement wit" -> "P4 for" -> "P4"
          # "C2 from phaser" -> "C2 from" -> "C2"
          salvaged = None
          tokens = sg_val.split()
          for i in range(len(tokens) - 1, 0, -1):
            candidate = " ".join(tokens[:i])
            try:
              sgi = sgtbx.space_group_info(candidate)
              _ = sgi.group()
              salvaged = str(sgi)
              break
            except (ValueError, RuntimeError):
              continue
          if salvaged:
            strategy["space_group"] = salvaged
            self._log(context,
              "BUILD: Salvaged space_group=%r "
              "from invalid %r (cctbx.sgtbx)"
              % (salvaged, sg_val))
            _sg_resolved = True
          else:
            del strategy["space_group"]
            self._log(context,
              "BUILD: Stripped invalid "
              "space_group=%r (cctbx rejects "
              "all prefixes)" % sg_val)
            _sg_resolved = True
      except ImportError:
        pass  # cctbx not available

      # Fallback: heuristic check when cctbx unavailable
      if not _sg_resolved:
        try:
          try:
            from libtbx.langchain.agent \
              .command_postprocessor \
              import _is_valid_space_group
          except ImportError:
            from agent.command_postprocessor \
              import _is_valid_space_group
          if not _is_valid_space_group(sg_val):
            del strategy["space_group"]
            self._log(context,
              "BUILD: Stripped invalid "
              "space_group=%r from strategy "
              "(heuristic, no cctbx)" % sg_val)
        except ImportError:
          pass

    # Auto-fill output_prefix for refinement programs
    if program in (
        "phenix.refine",
        "phenix.real_space_refine"):
      if "output_prefix" not in strategy:
        strategy["output_prefix"] = (
          self._generate_output_prefix(
            program, context))

    # Sanitize autosol atom_type: LLM often puts
    # multiple atoms in one field, e.g. "Se, S"
    # instead of atom_type="Se" +
    # additional_atom_types="S".  The space/comma
    # causes command-line splitting.
    if (program == "phenix.autosol"
        and "atom_type" in strategy):
      raw = str(strategy["atom_type"]).strip()
      import re as _re
      parts = [
        p.strip().rstrip(",")
        for p in _re.split(
          r'[,;\s/]+|(?:\band\b)|(?:\bor\b)',
          raw)
        if p.strip()]
      valid_atoms = []
      for p in parts:
        cleaned = p.strip().rstrip(",").strip()
        if (cleaned
            and 1 <= len(cleaned) <= 2
            and cleaned[0].isupper()):
          valid_atoms.append(cleaned)
      if valid_atoms:
        strategy["atom_type"] = valid_atoms[0]
        if len(valid_atoms) > 1:
          extras = ",".join(valid_atoms[1:])
          if "additional_atom_types" not in strategy:
            strategy["additional_atom_types"] = (
              extras)
            self._log(context,
              "BUILD: Split atom_type '%s' -> "
              "atom_type=%s, "
              "additional_atom_types=%s"
              % (raw, valid_atoms[0], extras))
          else:
            self._log(context,
              "BUILD: Trimmed atom_type "
              "'%s' -> atom_type=%s "
              "(additional_atom_types "
              "already set)"
              % (raw, valid_atoms[0]))
        elif raw != valid_atoms[0]:
          self._log(context,
            "BUILD: Cleaned atom_type "
            "'%s' -> '%s'"
            % (raw, valid_atoms[0]))

    # v115.09b: Intercept phaser_sad.atom_type for
    # autosol.  The LLM uses this dotted PHIL path to
    # tell autosol's internal phaser to search for a
    # secondary atom, but it overrides the primary
    # atom_type, causing autosol to use S instead of Se.
    # Convert to additional_atom_types (the correct
    # way) and strip the dotted path.
    if program == "phenix.autosol":
      _phaser_at = strategy.pop(
          "phaser_sad.atom_type", None)
      if _phaser_at:
        _primary = strategy.get("atom_type", "")
        _phaser_at_str = str(_phaser_at).strip()
        if (_phaser_at_str
                and _phaser_at_str != _primary
                and "additional_atom_types"
                    not in strategy):
          strategy["additional_atom_types"] = (
              _phaser_at_str)
          self._log(context,
            "BUILD: Converted "
            "phaser_sad.atom_type=%s -> "
            "additional_atom_types=%s "
            "(prevents override of primary "
            "atom_type=%s)"
            % (_phaser_at_str,
               _phaser_at_str, _primary))
        else:
          self._log(context,
            "BUILD: Stripped "
            "phaser_sad.atom_type=%s "
            "(conflicts with atom_type=%s)"
            % (_phaser_at_str, _primary))

    # Sanitize autosol wavelength: for MAD the LLM
    # sometimes provides multiple wavelengths (peak,
    # inflection, high-remote).  phenix.autosol only
    # accepts a single autosol.lambda value -- extra
    # values cause duplicate or invalid keywords.
    # Keep only the first (peak) value.
    if (program == "phenix.autosol"
        and "wavelength" in strategy):
      wl = strategy["wavelength"]
      if isinstance(wl, list):
        strategy["wavelength"] = (
          wl[0] if wl else None)
        self._log(context,
          "BUILD: autosol wavelength list "
          "%s -> using first (peak) value %s"
          % (wl, strategy["wavelength"]))
        if strategy["wavelength"] is None:
          del strategy["wavelength"]

    return strategy

  def _generate_output_prefix(self, program: str, context: CommandContext) -> str:
    """Generate unique output prefix based on history."""
    if program == "phenix.refine":
      prefix_base = "refine"
      matching_runs = [h for h in context.history
             if isinstance(h, dict) and
             h.get("program") == "phenix.refine" and
             str(h.get("result", "")).startswith("SUCCESS")]
    else:  # phenix.real_space_refine
      prefix_base = "rsr"
      matching_runs = [h for h in context.history
             if isinstance(h, dict) and
             h.get("program") == "phenix.real_space_refine" and
             str(h.get("result", "")).startswith("SUCCESS")]

    run_count = len(matching_runs)
    next_number = run_count + 1

    if matching_runs:
      cycle_nums = [str(h.get("cycle_number", "?")) for h in matching_runs]
      self._log(context, "BUILD: Found %d previous %s runs in cycles: %s" % (
        run_count, program, ", ".join(cycle_nums)))

    prefix = "%s_%03d" % (prefix_base, next_number)
    self._log(context, "BUILD: output_prefix=%s" % prefix)

    return prefix

  # =========================================================================
  # STEP 2.5: APPLY RECOVERY STRATEGIES
  # =========================================================================

  def _apply_recovery_strategies(self, program: str, files: Dict[str, Any],
                 strategy: Dict[str, Any],
                 context: CommandContext) -> Dict[str, Any]:
    """
        Merge recovery strategies for files being used.

        When a recoverable error occurred (e.g., ambiguous data labels),
        the ErrorAnalyzer stored a recovery strategy keyed by file path.
        This method checks if any of our selected files have recovery
        strategies and merges their flags into the command strategy.

        For data label recovery, the parameter name is translated per-program
        using data_label_parameters from recoverable_errors.yaml (e.g., xtriage uses
        scaling.input.xray_data.obs_labels, refine uses xray_data.labels).

        Args:
            program: Program name being built
            files: Dict of selected files {slot: path}
            strategy: Current strategy dict
            context: CommandContext with recovery_strategies

        Returns:
            Updated strategy dict with recovery flags merged in
        """
    if not context.recovery_strategies:
      return strategy

    # Debug: log what we're working with
    self._log(context,
         f"BUILD: Recovery strategies for: {list(context.recovery_strategies.keys())}")
    self._log(context,
         f"BUILD: Selected files: {files}")

    # The locked R-free flag file beside the data file is not read as
    # the data file: a recovery stored for it is not for this command
    beside = self._slot_for_locked_rfree_data(program)
    selected_paths = []
    for slot, value in files.items():
      if slot == beside:
        continue
      if isinstance(value, str):
        selected_paths.append(value)
      elif isinstance(value, list):
        for v in value:
          if isinstance(v, str):
            selected_paths.append(v)

    # Check each recovery strategy
    for recovery_file, recovery in context.recovery_strategies.items():
      recovery_base = os.path.basename(recovery_file)

      file_match = False
      for selected_path in selected_paths:
        if _is_recovery_file(
            selected_path, recovery_file,
            self._recovery_file_is_available(recovery_file)):
          file_match = True

      self._log(context,
           f"BUILD: Checking {recovery_base}: match={file_match}")

      if file_match:
        # Check program scope (if specified and non-empty)
        scope = recovery.get("program_scope", [])
        if scope and program not in scope:
          # This recovery is scoped to different programs
          self._log(context,
               f"BUILD: Skipping recovery for {recovery_base} "
               f"(scoped to {scope}, current is {program})")
          continue

        # If recovery has a selected_label, translate the parameter
        # name for the current program instead of using stored flags
        selected_label = recovery.get("selected_label", "")

        if selected_label:
          # Use program-specific parameter name
          # All PHENIX programs just need the main label (e.g., "FTOXD3")
          # PHENIX finds the sigma column automatically
          label_config = self._get_data_label_parameters().get(program)
          if label_config:
            param_name = label_config["parameter"]
          else:
            # Program not in data_label_parameters — it handles
            # labels internally (e.g., autosol). Skip label recovery.
            self._log(context,
                 f"BUILD: Skipping label recovery for {program} "
                 f"(not in data_label_parameters, handles labels internally)")
            continue

          if param_name in strategy:
            self._log(context,
                 f"BUILD: Recovery label {param_name}={selected_label} "
                 f"overrides existing {strategy[param_name]}")
          strategy[param_name] = selected_label
          self._recovery_label_key = param_name
          self._one_label_after_recovery(program, strategy, context,
                                         [param_name])

          self._log(context,
               f"BUILD: Applied data label for {program}: "
               f"{param_name}={selected_label}")
        else:
          # No selected_label - fall back to raw flags
          flags = recovery.get("flags", {})
          if flags:
            for key, value in flags.items():
              if key in strategy:
                self._log(context,
                     f"BUILD: Recovery flag {key}={value} "
                     f"overrides existing {strategy[key]}")
              strategy[key] = value
            _label = (self._get_data_label_parameters().get(program)
                      or {}).get("parameter")
            if _label in flags:
              self._recovery_label_key = _label
            self._one_label_after_recovery(program, strategy, context,
                                           list(flags.keys()))

            self._log(context,
                 f"BUILD: Applied recovery flags for "
                 f"{recovery_base}: {flags}")

        # Log the reason for transparency
        reason = recovery.get("reason", "")
        if reason:
          self._log(context, f"BUILD: Recovery reason: {reason}")
      else:
        self._log(context,
             f"BUILD: No match for {recovery_base} in selected files")

    return strategy

  def _inspection_in_use(self, context):
    """Return the MTZ inspection that this build uses.

    After a replaced data file (_drop_labels_of_replaced_data) it is
    the one made of the file now used, or None when that file could
    not be read.  Only when the locked R-free flag file replaced a
    flagless or unverified file and could not be read does the
    context's inspection, of the file first selected, go on being
    used, as before.  Without a replacement it is the one in the
    context.

    Parameters
    ----------
    context : CommandContext

    Returns
    -------
    dict or None
    """
    if getattr(self, "_lock_inspection_in_use", False):
      return self._lock_inspection
    return getattr(context, "mtz_inspection", None)

  def _one_label_after_recovery(self, program, strategy, context,
                                set_keys):
    """When a recovery has set one of the two label settings
    (obs_labels, or the label parameter of the program) and not the
    other, remove the other one if it was kept from before, with a
    warning, so that the two cannot disagree.

    This is done in a build in which the locked R-free file, or the
    data written with the model, replaced the data file; and in any
    build when the recovery's label selects one data array of the
    file's inspection by its column names (a recovery's label for
    experimental phases selects none, and the other setting stays).

    Parameters
    ----------
    program : str
      The program name.
    strategy : dict
      The strategy, changed in place.
    context : CommandContext
      For the log and the inspection.
    set_keys : list of str
      The strategy keys that the recovery has just set.
    """
    name = (self._get_data_label_parameters().get(program)
            or {}).get("parameter")
    if not name or name == "obs_labels":
      return
    replaced = getattr(self, "_data_replaced_by_lock", False)
    for new, old in ((name, "obs_labels"), ("obs_labels", name)):
      if new in set_keys and old not in set_keys and old in strategy:
        # (no file was replaced: the inspection in use is the context's)
        if not replaced and not _label_selects_one_array(
            strategy[new], self._inspection_in_use(context),
            columns=True):
          continue
        self._log(context,
            "BUILD: WARNING - %s=%s not used: the recovery label %s=%s is "
            "used for the data file%s"
            % (old, strategy[old], new, strategy[new],
               " that replaced the one selected" if replaced else ""))
        del strategy[old]

  def _locked_file_is_gone(self, program, files, context,
                           session_files=None):
    """True if this command would get the session's locked R-free flag
    file and that file is found to be gone.

    The lock counts as available whenever it is set (build() registers
    its name), so the builder puts it in a data slot by itself and, for
    the programs with keep_locked_rfree_data, in place of a data file
    that was named (beside it for those with locked_rfree_data_as,
    which are not held up by a named data file: see
    _give_locked_file_beside_data).
    Whether it is there can be looked at only where
    the files are the agent's own (context.files_local), the folder
    of the locked file is on this disk (a server can see the input
    files of a client and not its session's folder: nothing is then
    known of the locked file) and the names are of this disk: another
    file of the command, or else a file of the session, is found on
    disk and the locked one is not.  (The
    locked file can be the command's only file: it takes the place of
    the one data file of the session, as for phenix.xtriage with no
    sequence.  The session's files, session_files: the available
    files build() was given, then show that the names are of this
    disk.)  On the server, and where no other file of the command
    and no file of the session is found on this disk, the locked file
    is taken to be there.

    With another data file the test set of the session would not be
    kept, and the path of a file that is not there would fail the
    program: build() gives no command, and the reason names the file.

    The paths are looked up as they were given.  A chosen file is
    the locked one if it is not on disk either and its path leads to
    the place the lock's path leads to (realpath: the links and the
    ".." of a path as the disk has them), not by the text of the
    path: "link/../x" is another file than the "x" that abspath makes
    of it where the folder is a link, and a path through a link can
    be the locked file under another name.  A file that is on disk is
    never the file that is gone, whatever realpath makes of a lock
    whose own path cannot be followed.
    """
    lock = context.rfree_mtz
    if not lock or not context.files_local or os.path.exists(str(lock)):
      return False
    if not os.path.isdir(os.path.dirname(str(lock))):
      return False
    def leads_to(path):
      return os.path.normcase(os.path.realpath(str(path)))
    lock_file = leads_to(lock)
    has_lock = False
    replaced = False
    others = []
    for slot, value in (files or {}).items():
      for f in (value if isinstance(value, (list, tuple)) else [value]):
        if not f:
          continue
        if not os.path.exists(str(f)) and leads_to(f) == lock_file:
          has_lock = True
        else:
          others.append(str(f))
          if slot in self._LOCKED_DATA_SLOTS:
            replaced = True
    # (a program that takes the locked file beside its data file is
    # not held up by a named data file: _give_locked_file_beside_data
    # leaves the file that is gone out and tells the user)
    if not has_lock and not (
        replaced and self._keeps_locked_rfree_data(program)):
      return False
    if any(os.path.exists(f) for f in others):
      return True
    if not isinstance(session_files, (list, tuple)):
      return False
    return any(isinstance(f, str) and os.path.exists(f)
               for f in session_files)

  def _locked_file_named_where_it_moved(self, program, files, context):
    """The data file named for this command that is the session's
    locked R-free flag file in a new place, or None.

    A session folder can be moved.  The lock is then a path that is
    gone, and a data file that is on disk and has the lock's file name
    is taken to be that file: it stays the data file (the locked path
    would fail the program), and build() tells the user.  Only for a
    program with keep_locked_rfree_data or locked_rfree_data_as, where
    the files are the agent's own (context.files_local).

    Parameters
    ----------
    program : str
      The program name.
    files : dict
      The files chosen for the command, by slot.
    context : CommandContext
      For the lock and files_local.

    Returns
    -------
    str or None
      The named file, as it was given.
    """
    lock = context.rfree_mtz
    if (not lock or not context.files_local
        or os.path.exists(str(lock))
        or not self._uses_locked_rfree_data(program)):
      return None
    name = os.path.normcase(os.path.basename(str(lock)))
    for slot in self._LOCKED_DATA_SLOTS:
      value = (files or {}).get(slot)
      for f in (value if isinstance(value, (list, tuple)) else [value]):
        if (f and os.path.normcase(os.path.basename(str(f))) == name
            and os.path.exists(str(f))):
          return str(f)
    return None

  def _keeps_locked_rfree_data(self, program):
    """True if a data file named for the program gives way to the
    session's locked R-free flag file (keep_locked_rfree_data in the
    program's entry of programs.yaml).

    Args:
      program: program name

    Returns:
      bool
    """
    prog_def = self._registry.get_program(program) or {}
    return prog_def.get("keep_locked_rfree_data") is True

  def _slot_for_locked_rfree_data(self, program):
    """The slot in which the program takes the session's locked
    R-free flag file beside a data file that was named
    (locked_rfree_data_as in the program's entry of programs.yaml:
    phenix.autobuild, refinement_file).

    Parameters
    ----------
    program : str
      The program name.

    Returns
    -------
    str or None
      The name of an input slot of the program that is not a slot
      the data file is in; None if the entry names no such slot.
    """
    prog_def = self._registry.get_program(program) or {}
    slot = prog_def.get("locked_rfree_data_as")
    if not isinstance(slot, str) or slot in self._LOCKED_DATA_SLOTS:
      return None
    inputs = prog_def.get("inputs")
    if not isinstance(inputs, dict):
      return None
    for group in ("required", "optional"):
      slots = inputs.get(group)
      if isinstance(slots, dict) and slot in slots:
        return slot
    return None

  def _uses_locked_rfree_data(self, program):
    """True if the program is given the session's locked R-free flag
    file where another data file is named: in its place
    (_keeps_locked_rfree_data) or beside it
    (_slot_for_locked_rfree_data).

    Parameters
    ----------
    program : str
      The program name.

    Returns
    -------
    bool
    """
    return (self._keeps_locked_rfree_data(program)
            or self._slot_for_locked_rfree_data(program) is not None)

  # The slots in which the locked R-free flag file takes the place of
  # a named data file (the R-free lock reconciliation of build())
  _LOCKED_DATA_SLOTS = ("data_mtz", "hkl_file", "data")

  def _give_locked_file_beside_data(self, program, files, context):
    """Put the session's locked R-free flag file into the slot the
    program has for it, beside a data file that is another file.

    For a program whose entry in programs.yaml names the slot
    (locked_rfree_data_as: phenix.autobuild, refinement_file).  The
    data file stays as it was chosen, with its phases and its labels;
    the program reads the R-free flags from the locked file.  Nothing
    is done where no file is locked, the locked file is the data file
    or the command has no data file.  A file that is in the slot
    already was asked for there by name: it stays, and the user is
    told that the R-free flags are not those of the session.  A
    locked file that is found to be gone is not put in: the command
    is the one for the data file alone, and the user is told.

    Parameters
    ----------
    program : str
      The program name.
    files : dict
      The files chosen for the command, by slot (changed in place).
    context : CommandContext
      For the lock and the log.

    Returns
    -------
    tuple
      (True if the locked file is in the slot beside another data
      file, put there here or asked for there; the data files that
      the user is to be told about, where it was put there here).
    """
    slot = self._slot_for_locked_rfree_data(program)
    lock = context.rfree_mtz
    if not slot or not lock or self._keeps_locked_rfree_data(program):
      return False, []
    lock_abs = os.path.abspath(str(lock))
    data = []
    for data_slot in self._LOCKED_DATA_SLOTS:
      value = files.get(data_slot)
      for f in (value if isinstance(value, (list, tuple)) else [value]):
        if f:
          data.append(str(f))
    current = files.get(slot)
    asked_for_another = bool(
      current and os.path.abspath(str(current)) != lock_abs)
    if not data or any(os.path.abspath(f) == lock_abs for f in data):
      # (the locked file is the data file, and another file was asked
      # for as the file for refinement: the user is told as below)
      if data and asked_for_another:
        self._note_another_file_for_refinement(
          program, slot, current, lock, context)
      return False, []
    # The locked file is found to be gone (the files are the agent's
    # own and a data file of the command is on this disk, while the
    # locked file is not, with its folder or without): the command is
    # the one for the data file alone
    if (not current and context.files_local
        and not os.path.exists(str(lock))
        and any(os.path.exists(f) for f in data)):
      self._log(context,
          "BUILD: WARNING - the locked R-free flag file %s is not found; "
          "it is not given as %s" % (str(lock), slot))
      for f in data:
        self._user_notes.append(
          "%s: the R-free flags are read from the data file, %s: the "
          "file recorded for the R-free flags of this session, %s, is "
          "not found" % (program, f, str(lock)))
      return False, []
    if current:
      if asked_for_another:
        self._note_another_file_for_refinement(
          program, slot, current, lock, context)
        return False, []
      # (the locked file was asked for there: the settings follow)
      return True, []
    files[slot] = lock
    self._record_selection(slot, lock, "rfree_lock_beside_data")
    self._log(context,
        "BUILD: %s -> locked R-free MTZ (%s stays the data file)"
        % (slot, ", ".join(os.path.basename(f) for f in data)))
    return True, data

  def _note_another_file_for_refinement(self, program, slot, current,
                                        lock, context):
    """Tell the user that the R-free flags are read from a file that
    was asked for as the file for refinement, and not from the
    session's locked R-free flag file.

    Parameters
    ----------
    program : str
      The program name.
    slot : str
      The slot of the file for refinement.
    current : str
      The file asked for in that slot.
    lock : str
      The locked R-free flag file.
    context : CommandContext
      For the log.
    """
    self._log(context,
        "BUILD: WARNING - %s was asked for as %s: the R-free flags "
        "are not read from the locked R-free flag file, %s"
        % (str(current), slot, str(lock)))
    self._user_notes.append(
      "%s: the R-free flags are read from %s, which was asked for "
      "as the file for refinement, and not from %s, which has the "
      "R-free flags of this session"
      % (program, str(current), str(lock)))

  # A locked file under one of these names was written by AutoBuild,
  # AutoSol or phenix.predict_and_build (not by phenix.refine:
  # refine_001_data.mtz).  AutoBuild takes no original data from such
  # a file unless it has a record of them, and stops if asked to
  # refine against them (phenix/autosol/original_data.py has the rule
  # for the name, in these letters: a name in another case is not
  # such a file there, and its original data are taken)
  _NO_ORIGINAL_DATA = re.compile(
    r"(?:.*_refine_data|exptl_fobs_phases_freeR_flags_.*)\.mtz\Z")

  def _settings_with_locked_rfree_data(self, program):
    """The settings a program gets with the session's locked R-free
    flag file in the slot it has for it (locked_rfree_data_settings
    in the program's entry of programs.yaml: phenix.autobuild,
    refinement_data=original, so that the original observations of
    that file are refined against and not its filtered amplitudes).

    Parameters
    ----------
    program : str
      The program name.

    Returns
    -------
    dict
      Strategy flags and their values; empty if the entry has no
      such settings or names no slot for the locked file.
    """
    if self._slot_for_locked_rfree_data(program) is None:
      return {}
    prog_def = self._registry.get_program(program) or {}
    settings = prog_def.get("locked_rfree_data_settings")
    if not isinstance(settings, dict):
      return {}
    return dict(settings)

  def _drop_labels_of_replaced_data(self, program, strategy, context,
                                    replaced, drop_if_not_read=True,
                                    new_data=None, replaced_as_given=None):
    """Remove observation labels that were set for a data file that the
    locked R-free flag file has replaced (R-free lock reconciliation),
    or that new_data, the data written with the model, has replaced
    (_keep_rewritten_data_with_model): "the locked file" below is then
    new_data.

    The labels in the strategy (from the LLM or the user) and the MTZ
    inspection in the context were made for the file that was selected.
    The locked file is inspected (None if it cannot be read here, as on
    the server); that inspection is used for the rest of the build
    (self._lock_inspection; the context is not changed).  A label that the
    inspection lists for one array (matched as the programs match a
    label: a column name before a part of the label string, as written
    before without regard to case) is kept.  One that it does not list
    is removed, with
    a warning, and the program chooses the data array (a recovery for the
    locked file, applied after this, can still set its label; the
    automatic obs_labels fill is then left out if the program's label
    parameter is set, and when a recovery sets one of the two label
    settings the other, if kept, is removed, so that two cannot disagree).
    When the
    locked file cannot be read, the labels are removed only if
    drop_if_not_read (the replaced file was recorded as having R-free
    flags, the case in which the file was kept before); for a flagless or
    unverified file that was replaced by the locked file before too, they
    stay as they did, with a warning that they could not be checked.

    Args:
      program: program name
      strategy: strategy dict from _build_strategy
      context: CommandContext (not changed)
      replaced: paths of the data files that were replaced
      drop_if_not_read: remove the labels when the locked file cannot be
        inspected
      new_data: the data file now in use, when it is not the locked file
      replaced_as_given: the same files by the names they were given, for
        the sentence to the user (default: replaced)

    Returns:
      the strategy dict, without the label settings that were removed
    """
    self._data_replaced_by_lock = True
    now = str(new_data or context.rfree_mtz)
    now_is = ("the data written with the model" if new_data
              else "the locked R-free flag file")
    inspection = None
    if context.files_local:
      try:
        try:
          from libtbx.langchain.agent.mtz_inspector import inspect_mtz
        except ImportError:
          from agent.mtz_inspector import inspect_mtz
        inspection = inspect_mtz(now)
      except Exception:
        inspection = None
    # Not read, after a flagless or unverified file: the inspection in the
    # context goes on being used for the automatic fill, as before
    self._lock_inspection = inspection
    self._lock_inspection_in_use = bool(inspection) or drop_if_not_read
    keys = ["obs_labels"]
    label_config = self._get_data_label_parameters().get(program)
    if label_config and label_config.get("parameter"):
      keys.append(label_config["parameter"])
    # every other setting that selects a data array by its label
    # ("labels", "xray_data.labels", "refinement.input.xray_data.labels")
    keys.extend(sorted(
      key for key in strategy
      if key not in keys and _is_data_label_key(key)))
    for key in keys:
      if key not in strategy:
        continue
      value = str(strategy[key]).strip().strip("'\"")
      # kept: a label that selects one array of the locked file
      if _label_selects_one_array(value, inspection):
        continue
      if not inspection and not drop_if_not_read:
        self._log(context,
            "BUILD: WARNING - %s=%s kept, not checked: %s, %s, is the "
            "data file in place of %s, and its labels "
            "could not be read"
            % (key, value, now_is, os.path.abspath(now),
               ", ".join(replaced)))
        continue
      del strategy[key]
      self._removed_settings.append(("labels", key, value))
      if new_data:
        self._user_notes.append(
            "%s=%s was not used: it was set for %s, and %s, the data "
            "written with the model, is the data file"
            % (key, value, ", ".join(replaced_as_given or replaced), now))
      else:
        self._user_notes.append(
            "%s=%s was not used: it was set for %s, and %s, which has the "
            "R-free flags of this session, is the data file"
            % (key, value, ", ".join(replaced_as_given or replaced),
               str(context.rfree_mtz)))
      self._log(context,
          "BUILD: WARNING - %s=%s not used: it was set for %s, and "
          "%s, %s, is the data file (%s)"
          % (key, value, ", ".join(replaced), now_is,
             os.path.abspath(now),
             "the label is not in that file" if inspection
             else "its labels could not be read"))
    return strategy

  def _drop_flag_settings_of_replaced_data(self, strategy, context,
                                           replaced, data_file=None):
    """Remove a test flag value that cannot work on the data file now
    in use: the locked file after it replaced the data file, or
    data_file, the data written with the model, after
    _keep_rewritten_data_with_model put it in place ("the locked file"
    below is then data_file).

    An xray_data.r_free_flags.test_flag_value can have been set for the
    file that was replaced.  It is removed only where the routine
    phenix.refine selects its flags with (mtz_inspector.rfree_flags_found;
    files on this disk) finds no flags in the locked file with the
    value and finds them without it
    (_test_flag_values_that_cannot_work), and the locked file has one
    array that can be its flags: phenix.refine would stop ("No array of
    R-free flags found"), and without the value it can only take that
    array.  The value must also work on a file that was replaced (it
    was made for that file); one that fits neither file stays.  A value that works stays (it can
    have been set for the locked file), and so does every value when
    the locked file cannot be read.  Each removal is logged and told to
    the user (get_user_notes()).

    Parameters
    ----------
    strategy : dict
      The strategy; a removed key is deleted from it.
    context : CommandContext
      Not changed.
    replaced : list of str
      The data files that the file now in use (the locked file, or
      data_file) replaced.
    data_file : str, optional
      The data file now in use, when it is not the locked file.

    Returns
    -------
    dict
      The strategy.
    """
    if not context.files_local:
      return strategy
    now = str(data_file or context.rfree_mtz)
    lock_file = os.path.abspath(now)
    try:
      try:
        from libtbx.langchain.agent.mtz_inspector import (
          rfree_flags_found, rfree_flag_array_count, read_flag_server)
      except ImportError:
        from agent.mtz_inspector import (
          rfree_flags_found, rfree_flag_array_count, read_flag_server)
      # the locked file is read once, and only if a value is judged
      lock_read = []
      def lock_server():
        if not lock_read:
          lock_read.append(read_flag_server(now))
        return lock_read[0]
      removed = _test_flag_values_that_cannot_work(
        strategy,
        lambda number: rfree_flags_found(
          now, test_flag_value=number, server=lock_server()),
        lock_file=lock_file,
        flag_array_count=lambda: rfree_flag_array_count(
          now, server=lock_server()),
        found_in_replaced=lambda number: any(
          rfree_flags_found(str(path), test_flag_value=number) is True
          for path in replaced))
    except Exception:
      return strategy
    for key in removed:
      value = str(strategy.pop(key)).strip()
      self._removed_settings.append(("test_flag_value", key, value))
      self._log(context,
                "BUILD: WARNING - %s=%s not used: with it phenix.refine "
                "finds no R-free flags in %s, %s, which is the data file"
                % (key, value, "the data written with the model"
                   if data_file else "the locked R-free flag file",
                   lock_file))
      if data_file:
        self._user_notes.append(
          "%s=%s was not used: %s, the data written with the model, is "
          "the data file, and phenix.refine finds no flags there with "
          "this value" % (key, value, now))
      else:
        self._user_notes.append(
          "%s=%s was not used: the R-free flags of this session are in "
          "%s, and phenix.refine finds no flags there with this value"
          % (key, value, str(context.rfree_mtz)))
    return strategy

  # =========================================================================
  # STEP 3: APPLY INVARIANTS
  # =========================================================================

  def _input_mtz_rfree_state(self, files, context):
    """Return whether the data MTZ that will be REFINED contains an R-free flag
    array, as a TRI-STATE:

      True  -> positive evidence flags EXIST.
      False -> positive evidence flags ABSENT.
      None  -> undetermined (could not be established).

    Used by the phenix.refine generate-flags invariant so we never regenerate
    (overwrite) an existing test set, while ALSO not omitting generate on a
    genuine first refinement of flagless data.

    PARITY (server == local): every source below travels in session_info, so the
    answer is IDENTICAL whether the build runs on the server or the client.  The
    builder does NOT read the filesystem here — a client-only inspect would make
    the local build diverge from the server build, which is not allowed.  The
    client does all inspection up front (ai_agent.py) and ships the results.

    Detection sources, in order:
      0. context.mtz_rfree_map — the PER-FILE answer for the file actually
         being refined (covers intermediate outputs like PHASER.1.mtz, which
         the original-input scalar does not).  Authoritative.  The entry of
         the file's path (mtz_inspector.rfree_map_entry); in a map of a
         client older than mtz_inspector.rfree_map_for_files, whose keys
         are base names, the entry of the file's base name.
      1. context.input_mtz_has_rfree — the original-input scalar (tri-state).
         Used only as a fallback when the selected file is not in the map.
      2. context.mtz_inspection — precomputed inspection, POSITIVE ONLY (a
         present rfree_label -> True; absence is not taken as False).

    Returns None when nothing can establish the answer (the decision then treats
    an UNLOCKED refinement as a first refinement that needs flags)."""
    # Identify the selected data MTZ (may be a list for multiple:true slots).
    data_mtz = None
    if isinstance(files, dict):
      data_mtz = files.get("data_mtz") or files.get("hkl_file")
    if isinstance(data_mtz, (list, tuple)):
      data_mtz = data_mtz[0] if data_mtz else None

    # Source 0: per-file map lookup for the file actually being refined.
    rfree_map = getattr(context, "mtz_rfree_map", None)
    if isinstance(rfree_map, dict) and data_mtz:
      try:
        from libtbx.langchain.agent.mtz_inspector import rfree_map_entry
      except ImportError:
        from agent.mtz_inspector import rfree_map_entry
      entry = rfree_map_entry(rfree_map, str(data_mtz))
      if entry is not None:
        return bool(entry)

    # Source 1: original-input scalar fallback (when the selected file is not in
    # the map — e.g. an old client, or a file the client could not inspect).
    flagged = getattr(context, "input_mtz_has_rfree", None)
    if flagged is not None:
      return bool(flagged)

    # Source 2: precomputed inspection, POSITIVE ONLY.  A present rfree_label ->
    # True; absence is NOT inferred as False (mtz_inspection is keyed off
    # best_files["data_mtz"], which may be empty or a different file).
    insp = getattr(context, "mtz_inspection", None)
    if isinstance(insp, dict) and insp.get("rfree_label"):
      return True

    return None

  def _apply_invariants(self, program: str, files: Dict[str, Any],
             strategy: Dict[str, Any],
             context: CommandContext) -> Tuple[Dict, Dict]:
    """
        Apply program-specific invariants (auto-fills, validations).

        This handles things like:
        - Auto-fill resolution from context
        - Ensure R-free flag generation on first refinement
        - Apply twin law if detected

        Args:
            program: Program name
            files: Selected files
            strategy: Strategy flags
            context: CommandContext

        Returns:
            Tuple of (modified_files, modified_strategy)
        """
    invariants = self._registry.get_invariants(program)

    for inv in invariants:
      name = inv.get("name", "unnamed")
      check = inv.get("check", {})
      fix = inv.get("fix", {})

      # Skip this invariant if it is restricted to a specific experiment type
      # and the current session is a different type.
      # Example: requires_resolution for map_correlations only fires for cryoem.
      only_for = check.get("only_for_experiment_type")
      if only_for:
        session_exp_type = getattr(context, "experiment_type", None)
        if session_exp_type and session_exp_type != only_for:
          self._log(context, "BUILD: Invariant '%s' skipped (only_for_experiment_type=%s, "
               "session=%s)" % (name, only_for, session_exp_type))
          continue

      # Check file_matches condition (e.g., for denmod MTZ labels)
      file_matches = check.get("file_matches", {})
      if file_matches:
        match_found = False
        for slot, patterns in file_matches.items():
          selected_file = files.get(slot, "")
          if selected_file:
            basename = os.path.basename(selected_file).lower()
            for pattern in patterns:
              # Convert glob pattern to simple substring match
              pattern_clean = pattern.lower().replace("*", "")
              if pattern_clean in basename:
                match_found = True
                break
          if match_found:
            break

        if match_found:
          # Apply the fix
          set_strategy = fix.get("set_strategy", {})
          for key, value in set_strategy.items():
            strategy[key] = value
            self._log(context, "BUILD: Invariant '%s' - set %s=%s" % (name, key, value))

      # Auto-fill resolution
      if fix.get("auto_fill_resolution") and "resolution" not in strategy:
        if context.resolution:
          # Round to 1 decimal place
          strategy["resolution"] = round(context.resolution, 1)
          self._log(context, "BUILD: Auto-filled resolution=%.1f from context" %
               context.resolution)
        else:
          self._log(context, "BUILD: WARNING - resolution required for %s "
               "but not available in session" % program)

      # Auto-fill output_prefix (if not already set)
      if fix.get("auto_fill_output_prefix") and "output_prefix" not in strategy:
        prefix = fix.get("auto_fill_output_prefix")
        if isinstance(prefix, str):
          strategy["output_prefix"] = self._generate_output_prefix(program, context)

      # v119.H16: Auto-fill obs_labels for multi-array MTZ.
      #
      # When the data MTZ contains multiple equally-suitable observation
      # arrays (typical for MRSAD / SAD tutorials carrying both anomalous
      # pairs and merged intensities), PHENIX refuses to guess and
      # aborts with "Multiple equally suitable arrays of observed xray
      # data found".  This branch injects a deterministic per-program
      # choice based on the MTZ structure inspected by cctbx.
      #
      # See agent/mtz_inspector.py for:
      #   - inspect_mtz(): MTZ → structured label dict
      #   - select_obs_labels_for(): per-program preference policy
      #
      # The injection fires only when ALL of:
      #   1. invariant declares auto_fill_obs_labels: true (YAML)
      #   2. obs_labels NOT already in strategy (user/LLM didn't set it),
      #      and a recovery did not choose a data array with the label
      #      parameter of the program (data_label_parameters in
      #      recoverable_errors.yaml)
      #   3. the inspection in use (_inspection_in_use) reports
      #      is_multi_array=True
      #   4. the policy returns a non-None label string for this program
      #
      # All four gates must pass.  Single-array MTZs skip silently.
      # Missing inspection context (pre-H16 resume, or cctbx
      # unavailable) skips silently.  Telemetry logs both injection
      # firing AND fall-through so production can monitor coverage.
      if fix.get("auto_fill_obs_labels") and "obs_labels" not in strategy:
        try:
          try:
            from libtbx.langchain.agent.mtz_inspector import (
              select_obs_labels_for, has_ambiguous_arrays,
            )
          except ImportError:
            from agent.mtz_inspector import (
              select_obs_labels_for, has_ambiguous_arrays,
            )
          mtz_info = self._inspection_in_use(context)
          # No fill when the program's label parameter is set: by
          # anyone in a build in which the data file was replaced, or
          # (any build) by a recovery that chose one of the file's data
          # arrays.  A recovery's label for experimental phases, which
          # is none of them, does not stop the fill; nor does a label
          # parameter set only by the LLM: some programs (phenix.phaser)
          # leave that setting out of the command, and the fill is then
          # the only label.
          _label = (self._get_data_label_parameters().get(program)
                    or {}).get("parameter")
          if _label and _label in strategy and (
              getattr(self, "_data_replaced_by_lock", False)
              or (_label == self._recovery_label_key
                  and _label_selects_one_array(
                    strategy[_label], mtz_info, columns=True))):
            mtz_info = None  # a label is set already: no second choice
          if has_ambiguous_arrays(mtz_info):
            labels = select_obs_labels_for(program, mtz_info)
            if labels:
              strategy["obs_labels"] = labels
              self._log(
                context,
                "[OBS_LABELS] injected: %s '%s' "
                "(from multi-array MTZ inspection)"
                % (program, labels),
              )
            else:
              self._log(
                context,
                "[OBS_LABELS] no suitable labels for %s "
                "(available categories: %s)"
                % (program,
                   [k for k, v in mtz_info.items()
                    if isinstance(v, list) and v]),
              )
          # else: single-array or no inspection — silent no-op.
          # PHENIX picks the only option unambiguously when there's
          # only one suitable array set, so no injection needed.
        except ImportError:
          # mtz_inspector not deployed (pre-H16 server) — skip silently.
          pass
        except Exception as _e:
          self._log(
            context,
            "[OBS_LABELS] auto-fill raised %s — proceeding "
            "without injection" % _e,
          )

    # Check for programs that need R-free resolution matching
    # If R-free flags were generated at a limited resolution, certain programs
    # (like polder) MUST use the same resolution limit or they will crash
    program_def = self._registry.get_program(program)
    if program_def:
      fixes = program_def.get("fixes", {})
      if fixes.get("auto_fill_rfree_resolution") and context.rfree_resolution:
        if "high_resolution" not in strategy:
          strategy["high_resolution"] = context.rfree_resolution
          self._log(context,
            "BUILD: R-free flags limited to %.1fÅ - setting high_resolution=%.1f for %s" %
            (context.rfree_resolution, context.rfree_resolution, program))

      # Auto-fill output_name with format string (e.g., for pdbtools)
      # This allows specifying output filenames like "{protein_base}_with_ligand.pdb"
      if "output_name" in fixes and "output_name" not in strategy:
        output_fix = fixes["output_name"]
        if isinstance(output_fix, dict) and output_fix.get("source") == "auto":
          format_str = output_fix.get("format", "")
          if format_str:
            # Build substitution dict from files
            subs = {}
            for slot, filepath in files.items():
              if filepath:
                basename = os.path.basename(filepath)
                name_no_ext = os.path.splitext(basename)[0]
                subs[slot] = basename
                subs[slot + "_base"] = name_no_ext
            try:
              output_name = format_str.format(**subs)
              strategy["output_name"] = output_name
              self._log(context, "BUILD: Auto-set output_name=%s" % output_name)
            except KeyError as e:
              self._log(context, "BUILD: Warning - could not format output_name: %s" % e)

    # X-ray specific: R-free flags — only generate when no R-free
    # MTZ has been locked in the session.  The rfree_mtz field is set
    # by the client after the first successful refinement.  Using it
    # instead of refine_count avoids two bugs:
    #   1. Input MTZ has pre-existing R-free flags (3tpp-ensemble-refine)
    #      → rfree_mtz is locked from the input, generate=True is skipped
    #   2. First refine succeeds, second refine gets generate=True
    #      (AF_POMGNT2) → rfree_mtz is locked after cycle 1, skipped
    # When rfree_mtz is NOT set, this is either the first refinement
    # or all previous refinements failed — generate=True is correct,
    # unless the selected data file is known to have flags (see the
    # decision below).
    #
    # v118.F2: removed `context.experiment_type == "xray"` guard.
    # phenix.refine is intrinsically an xray-only program; no cryoem
    # code path invokes it.  The previous guard combined with cycle-1
    # timing (experiment_type empty until first program returns)
    # caused production failure AIAgent_245: OpenAI's planner picked
    # phenix.refine directly in cycle 1 with no prior xtriage, the
    # guard skipped the auto-fill, the command was emitted without
    # generate_rfree_flags=True, and refinement failed on the missing
    # R-free flags.  F1 also addresses the root cycle-1 threading
    # issue; F2 removes this redundant guard as defense-in-depth.
    if program == "phenix.refine":
      # R-free generate decision (v120.1, three-valued — see _input_mtz_rfree_state).
      # phenix.refine treats generate=True as "create a NEW random R-free
      # partition", which OVERWRITES any flags already present and silently
      # invalidates cross-validation (observed on beta_blip_001, whose input
      # carries an "R-free-flags" column).  So we must NOT generate when flags
      # already exist.  But we ALSO must not OMIT generate on a genuine first
      # refinement of flagless data (e.g. an MR/phaser output, beta_blip_P3221) —
      # phenix.refine then aborts on "No array of R-free flags found".
      #
      # The decision keys off the selected data file and the tri-state probe:
      #   it is the locked rfree_mtz  -> strip   (flags locked from output)
      #   state is True               -> strip   (positive evidence flags in file),
      #     unless the user asked for new flags and nothing is locked
      #   state is False              -> generate (positive evidence: no flags)
      #   state is None (UNDETERMINED) and nothing locked -> GENERATE
      #     This is the safe default for an unlocked (first) refinement: when we
      #     cannot prove flags exist and none are locked, treat it as a first
      #     refinement that needs a fresh test set.  Worst case is a freshly
      #     generated set (correct for genuine first-refine); the alternative
      #     (omitting generate) is an immediate hard refinement abort.  This
      #     restores the robust pre-fix default ("not rfree_mtz -> generate")
      #     while still stripping on POSITIVE evidence of existing flags, which is
      #     what prevents the overwrite.
      #
      # F1 (v120.3): base the decision on the ACTUALLY-SELECTED data file, not on
      # whether a lock merely exists.  The old "lock short-circuits the probe"
      # optimization stripped generate for a flagless file selected OVER the lock
      # (file_preference overriding the lock — beta_blip AIAgent_55 refine_003).
      # In the live refine path F2 (above) puts the locked file in the slot in
      # place of any other file before we get here,
      # so this normally sees the flag file and strips.  F1 is the per-file-correct
      # decision and defense-in-depth: for any path where a flagless file still
      # reaches the slot it ADDS generate instead of aborting.  mtz_rfree_map makes
      # the probe a free dict lookup.  Order: the locked file itself in the data
      # slot is flagged; otherwise the probe decides; the existence of a lock
      # is the fallback when the probe is undetermined.
      rfree_state = self._input_mtz_rfree_state(files, context)
      # The locked file itself in the data slot: it is the R-free flag file,
      # whatever the per-file map or the original-input scalar say (the map
      # may not list it, and the scalar is about another file).  The data
      # slot is the one the probe reads (data_mtz, else hkl_file; first of a
      # list), else "data".
      _locked_selected = False
      if context.rfree_mtz:
        _sel = files.get("data_mtz") or files.get("hkl_file") or \
          files.get("data")
        if isinstance(_sel, (list, tuple)):
          _sel = _sel[0] if _sel else None
        if _sel and os.path.abspath(str(_sel)) == \
            os.path.abspath(str(context.rfree_mtz)):
          _locked_selected = True
      if _locked_selected:
        rfree_state = True
        _why = ("selected data MTZ is the locked R-free MTZ: %s"
                % os.path.basename(str(context.rfree_mtz)))
      elif rfree_state is None and context.rfree_mtz:
        # Undetermined (old client / no per-file map) AND a lock exists: keep the
        # historical safe assumption that the locked file carries flags.
        rfree_state = True
        _why = ("rfree_mtz locked (no per-file map): %s"
                % os.path.basename(str(context.rfree_mtz)))
      elif rfree_state is True:
        _why = "selected data MTZ has R-free flags"
      else:
        _why = "selected data MTZ confirmed/assumed flagless"

      # The user's own request for a new test set (a directive's setting
      # for phenix.refine) is kept while no file is locked, as it was
      # before the per-file map reached this decision.
      _asked = False
      if not context.rfree_mtz and isinstance(context.directives, dict):
        # the program's own settings come before "default", as in
        # _build_strategy
        for _name in ("phenix.refine", "default"):
          _settings = (context.directives.get("program_settings") or {}
                       ).get(_name)
          if not isinstance(_settings, dict):
            continue
          # the setting by its name, else written as a PHIL path (the
          # spellings the registry matches to the flag, as in the strip
          # below)
          _values = []
          if "generate_rfree_flags" in _settings:
            _values.append(_settings["generate_rfree_flags"])
          for _key in _settings:
            if isinstance(_key, str) and \
                self._registry.strategy_flag_for_dotted_key(
                    program, _key) == "generate_rfree_flags":
              _values.append(_settings[_key])
          if _values:
            _asked = _phil_true(_values[0])
            break

      if rfree_state is True and not _asked:
        # Positive evidence flags already exist (locked, or detected in the
        # selected data MTZ) — never generate; strip any the LLM/hints set.
        if context.rfree_mtz:
          # (the user's advice is added to the command after build(),
          # and can ask for new flags too: without_removed_settings())
          self._removed_settings.append(
            ("generate", program, str(context.rfree_mtz)))
        if strategy.get("generate_rfree_flags"):
          del strategy["generate_rfree_flags"]
          self._log(context,
              "BUILD: Stripped generate_rfree_flags (%s)" % _why)
        # The same request written as a PHIL path (the spelling the prompts
        # give, xray_data.r_free_flags.generate) becomes generate_rfree_flags
        # only later, in program_registry.build_command; take it out here
        # too, with the registry's own matching.
        for _key in list(strategy):
          if (isinstance(_key, str) and strategy.get(_key)
              and self._registry.strategy_flag_for_dotted_key(program, _key)
              == "generate_rfree_flags"):
            _value = strategy.pop(_key)
            self._log(context, "BUILD: Stripped %s=%s (%s)"
                      % (_key, _value, _why))
      else:
        # rfree_state is False (confirmed no flags) OR None (undetermined, and
        # nothing locked), or the user asked for new flags: this is a first
        # refinement that needs a test set, so generate.  Add the flag if the
        # LLM/hints didn't.
        if "generate_rfree_flags" not in strategy:
          strategy["generate_rfree_flags"] = True
          _detail = ("input confirmed to have no R-free flags"
                     if rfree_state is False
                     else "the user asked for new flags" if _asked
                     else "R-free status undetermined and no rfree_mtz locked")
          self._log(context,
              "BUILD: First refinement - will generate "
              "R-free flags (%s, %s)" % (
              "the locked rfree_mtz is not the data file"
              if context.rfree_mtz else "no rfree_mtz locked", _detail))

    # predict_and_build: resolution is required for building (stop_after_predict=False)
    # If no resolution available, must use stop_after_predict=True (prediction only)
    if program == "phenix.predict_and_build":
      # Check if we're trying to run the full workflow (building, not just prediction)
      wants_full_workflow = strategy.get("stop_after_predict") is False or "stop_after_predict" not in strategy

      if wants_full_workflow and not context.resolution:
        # No resolution available - must use prediction-only mode
        strategy["stop_after_predict"] = True
        self._log(context, "BUILD: No resolution available - setting stop_after_predict=True (prediction only). Run xtriage/mtriage first to get resolution for full workflow.")

    # polder: validate/fix the selection string
    # The LLM often writes invalid bare words like selection=ligand or selection=heteroatom.
    # Valid selections are PHENIX atom selection syntax, e.g. "hetero", "chain B",
    # "chain B and resseq 100", "resname ATP", etc.
    if program == "phenix.polder" and "selection" in strategy:
      strategy["selection"] = self._sanitize_polder_selection(
        strategy["selection"], files, context
      )

    return files, strategy

  # -------------------------------------------------------------------------
  # Polder selection helper
  # -------------------------------------------------------------------------

  # Bare words that the LLM writes but are NOT valid PHENIX selection syntax.
  # Any selection matching these will be replaced with an inferred/default value.
  _INVALID_POLDER_SELECTIONS = frozenset([
    "ligand", "lig", "het", "hetatm", "heteroatom", "hetero_atom",
    "ligands", "hets", "small_molecule", "smallmolecule",
  ])

  def _sanitize_polder_selection(self, selection: str,
                 files: Dict[str, Any],
                 context: "CommandContext") -> str:
    """
        Validate and fix a polder selection string.

        Rules (in priority order):
        1. If the user explicitly supplied a selection via directives/project_advice,
           pass it through unchanged (they know what they want).
        2. If selection is a known-invalid bare word (e.g. "ligand"), replace it:
           a. Try to infer a real selection from HETATM records in the model file.
           b. Fall back to "hetero" (valid PHENIX keyword for all non-water HETATM).
        3. Otherwise, pass the LLM selection through unchanged (it may be valid).

        Args:
            selection: The selection string from strategy
            files: Selected input files for this command
            context: CommandContext with directives and available file info

        Returns:
            A valid (or best-effort) PHENIX selection string
        """
    selection_stripped = selection.strip().strip("'\"").lower()

    # 1. User directive → pass through unchanged
    if context.directives:
      prog_settings = context.directives.get("program_settings", {})
      user_sel = (prog_settings.get("phenix.polder", {}) or {}).get("selection")
      if user_sel:
        self._log(context, "BUILD: Polder selection from user directive: '%s'" % user_sel)
        return user_sel

    # 2. Invalid bare word → infer from model or default to "hetero"
    if selection_stripped in self._INVALID_POLDER_SELECTIONS:
      inferred = self._infer_polder_selection_from_model(files, context)
      self._log(context,
        "BUILD: Polder selection '%s' is not valid PHENIX syntax — "
        "replaced with '%s'" % (selection, inferred))
      return inferred

    # 3. Pass through (may be valid, e.g. "chain B", "resname ATP", "hetero")
    return selection

  def _infer_polder_selection_from_model(self, files: Dict[str, Any],
                     context: "CommandContext") -> str:
    """
        Scan the model PDB file for HETATM records to build a precise selection.

        Looks for non-water HETATM residues and returns a selection like:
          "chain B and resseq 100"         (single unique residue)
          "chain B and resseq 100:105"     (residue range in one chain)
          "hetero"                          (fallback when model unreadable or complex)

        On the server (where client files are not on disk), uses pre-extracted
        HETATM data from context.model_hetatm_residues (populated by the client
        in session_info).

        Args:
            files: Selected files dict (expects "model" key)
            context: CommandContext for logging

        Returns:
            A PHENIX atom selection string
        """
    model_path = files.get("model")
    if isinstance(model_path, list):
      model_path = model_path[0] if model_path else None

    # Collect unique (chain, resname, resseq) tuples from HETATM records,
    # excluding water (HOH, WAT, DOD, H2O).
    WATER_RESNAMES = frozenset(["HOH", "WAT", "DOD", "H2O", "SOL"])
    hetatm_residues = {}  # (chain, resseq) -> resname (ordered by first seen)

    # Primary: read from file (works on client where files are on disk)
    if model_path and context.files_local and self._file_is_available(model_path):
      try:
        with open(str(model_path), 'r', errors='replace', encoding='utf-8') as fh:
          for line in fh:
            if not line.startswith("HETATM"):
              continue
            if len(line) < 26:
              continue
            resname = line[17:20].strip()
            chain   = line[21:22].strip()
            resseq  = line[22:26].strip()
            if resname in WATER_RESNAMES:
              continue
            key = (chain, resseq)
            if key not in hetatm_residues:
              hetatm_residues[key] = resname
      except Exception as e:
        self._log(context, "BUILD: Could not read model for polder selection (%s)" % e)

    # Fallback: use pre-extracted HETATM data from client (works on server)
    if not hetatm_residues and context.model_hetatm_residues:
      for entry in context.model_hetatm_residues:
        if len(entry) >= 3:
          chain, resseq, resname = entry[0], entry[1], entry[2]
          key = (chain, resseq)
          if key not in hetatm_residues:
            hetatm_residues[key] = resname
      if hetatm_residues:
        self._log(context, "BUILD: Using pre-extracted HETATM data for polder selection")

    if not hetatm_residues:
      return "hetero"

    # Group by chain
    chains = {}
    for (chain, resseq), resname in hetatm_residues.items():
      chains.setdefault(chain, []).append((int(resseq) if resseq.isdigit() else resseq, resname))

    if len(chains) == 1:
      chain = list(chains.keys())[0]
      residues = sorted(chains[chain], key=lambda x: x[0] if isinstance(x[0], int) else 0)
      resname = residues[0][1]

      if len(residues) == 1:
        # Single ligand residue
        resseq_val = residues[0][0]
        sel = "chain %s and resseq %s" % (chain, resseq_val)
        self._log(context,
          "BUILD: Polder selection inferred from HETATM: '%s' (resname %s)" %
          (sel, resname))
        return sel
      else:
        # Multiple residues in same chain — use resname if consistent, else chain
        resnames = set(r[1] for r in residues)
        if len(resnames) == 1:
          sel = "resname %s" % list(resnames)[0]
        else:
          sel = "chain %s and hetero" % chain
        self._log(context,
          "BUILD: Polder selection inferred (multiple HETATM): '%s'" % sel)
        return sel
    else:
      # Multiple chains with ligands — use hetero as safe fallback
      self._log(context,
        "BUILD: Polder selection: multiple chains with HETATM, using 'hetero'")
      return "hetero"

  # =========================================================================
  # STEP 4: ASSEMBLE COMMAND
  # =========================================================================

  def _assemble_command(self, program: str, files: Dict[str, Any],
             strategy: Dict[str, Any],
             context: Optional[CommandContext] = None,
             file_sources: Optional[Dict[str, str]] = None,
             strategy_sources: Optional[Dict[str, str]] = None) -> Optional[str]:
    """
        Assemble the final command string.

        Uses the existing registry.build_command() for now, which handles:
        - Template substitution
        - Strategy flag formatting
        - Default values

        Args:
            program: Program name
            files: Selected files
            strategy: Strategy flags
            context: CommandContext (for logging)
            file_sources: Dict mapping slot names to provenance strings
            strategy_sources: Dict mapping strategy keys to provenance strings

        Returns:
            Command string
        """
    log_fn = context._log if context else lambda x: None
    try:
      return self._registry.build_command(
        program, files, strategy,
        log=log_fn,
        file_sources=file_sources,
        strategy_sources=strategy_sources,
        list_slots=getattr(self, "_list_slots", None))
    except Exception as e:
      return None


# =============================================================================
# MODULE-LEVEL UTILITIES
# =============================================================================

_builder_instance = None

def get_command_builder() -> CommandBuilder:
  """Get singleton CommandBuilder instance."""
  global _builder_instance
  if _builder_instance is None:
    _builder_instance = CommandBuilder()
  return _builder_instance


# =============================================================================
# TESTS
# =============================================================================

if __name__ == "__main__":
  print("Testing CommandBuilder...")

  # Test CommandContext creation
  state = {
    "cycle_number": 3,
    "session_info": {
      "experiment_type": "cryoem",
      "best_files": {"model": "/path/to/best.pdb"},
      "rfree_mtz": None,
    },
    "workflow_state": {
      "resolution": 2.8,
      "categorized_files": {
        "pdb": ["/path/to/model.pdb"],
        "full_map": ["/path/to/map.ccp4"],
      },
      "state": "cryoem_refined",
    },
    "history": [
      {"cycle_number": 1, "program": "phenix.mtriage", "result": "SUCCESS"},
      {"cycle_number": 2, "program": "phenix.real_space_refine", "result": "SUCCESS: done"},
    ],
    "corrected_files": {"model": "/path/to/model.pdb"},
    "strategy": {"resolution": 2.8},
  }

  context = CommandContext.from_state(state)
  print("  Context created:")
  print("    cycle_number:", context.cycle_number)
  print("    experiment_type:", context.experiment_type)
  print("    resolution:", context.resolution)
  print("    workflow_state:", context.workflow_state)
  print("    llm_files:", context.llm_files)
  print("    llm_strategy:", context.llm_strategy)

  # Test builder instantiation
  builder = get_command_builder()
  print("  Builder created:", type(builder).__name__)

  print("\nPhase 1 implementation complete!")
  print("Next: Phase 2 - Add compatibility layer")
