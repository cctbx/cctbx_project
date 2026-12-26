"""
Unit tests for history analysis and anomalous workflow support.

These tests verify:
1. Analysis/metrics key handling in transport (the key mismatch fix)
2. Anomalous metrics extraction from session results
3. History info extraction from workflow_state context
4. Autosol availability when anomalous signal is detected

Run with: python tests/tst_history_analysis.py
"""

from __future__ import absolute_import, division, print_function

import sys
import os
import tempfile

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
  assert_equal, assert_true, assert_false, assert_in,
  run_tests_with_fail_fast
)


# =============================================================================
# TRANSPORT: ANALYSIS/METRICS KEY HANDLING
# =============================================================================

def test_build_request_v2_handles_analysis_key():
  """build_request_v2 extracts metrics from 'analysis' key (session format)."""
  print("Test: build_request_v2_handles_analysis_key")

  try:
    from agent.api_client import build_request_v2

    # History with 'analysis' key (as returned by session.get_history_for_agent)
    history = [
      {
        "cycle_number": 1,
        "program": "phenix.xtriage",
        "command": "phenix.xtriage data.mtz",
        "result": "SUCCESS",
        "analysis": {  # <-- 'analysis' key from session
          "resolution": 2.5,
          "has_anomalous": True,
          "anomalous_measurability": 0.15,
        },
        "output_files": [],
      }
    ]

    request = build_request_v2(
      files=["data.mtz"],
      cycle_number=2,
      history=history
    )

    # Check that metrics were extracted from 'analysis' key.
    #
    # v121.1: build_request_v2 now EMITS "analysis" as well as accepting
    # it.  HISTORY_ENTRY_FIELDS declares that name and
    # session.get_history_for_agent already produces it; the old
    # rename to "metrics" left 8 of 9 consumers reading a key that
    # never arrived, and 7 of 7 production cycles delivered {}.
    # This test's subject -- that the "analysis" key is ACCEPTED on
    # input -- is unchanged.
    normalized_history = request["history"]
    assert_equal(len(normalized_history), 1)
    metrics = normalized_history[0]["analysis"]

    assert_equal(metrics.get("resolution"), 2.5)
    assert_equal(metrics.get("has_anomalous"), True)
    assert_equal(metrics.get("anomalous_measurability"), 0.15)

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


def test_build_request_v2_handles_metrics_key():
  """build_request_v2 also handles 'metrics' key (fallback)."""
  print("Test: build_request_v2_handles_metrics_key")

  try:
    from agent.api_client import build_request_v2

    # History with 'metrics' key directly
    history = [
      {
        "cycle_number": 1,
        "program": "phenix.xtriage",
        "command": "phenix.xtriage data.mtz",
        "result": "SUCCESS",
        "metrics": {  # <-- 'metrics' key directly
          "resolution": 2.5,
          "has_anomalous": True,
        },
        "output_files": [],
      }
    ]

    request = build_request_v2(
      files=["data.mtz"],
      cycle_number=2,
      history=history
    )

    normalized_history = request["history"]
    # Input key is "metrics" here, output is always "analysis" (v121.1).
    metrics = normalized_history[0]["analysis"]

    assert_equal(metrics.get("resolution"), 2.5)
    assert_equal(metrics.get("has_anomalous"), True)

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


# =============================================================================
# WORKFLOW_STATE: ANALYZE HISTORY
# =============================================================================

def test_analyze_history_extracts_anomalous_from_analysis():
  """_analyze_history extracts anomalous info from 'analysis' key."""
  print("Test: analyze_history_extracts_anomalous_from_analysis")

  try:
    from agent.workflow_state import _analyze_history

    history = [
      {
        "program": "phenix.xtriage",
        "command": "phenix.xtriage data.mtz",
        "result": "SUCCESS",
        "analysis": {
          "has_anomalous": True,
          "anomalous_measurability": 0.15,
          "anomalous_resolution": 3.5,
        }
      }
    ]

    info = _analyze_history(history)

    assert_true(info.get("has_anomalous"), "has_anomalous should be True")
    assert_true(
      info.get("strong_anomalous"),
      "strong_anomalous should be True"
      " (measurability > 0.10)")
    assert_equal(info.get("anomalous_measurability"), 0.15)
    assert_equal(info.get("anomalous_resolution"), 3.5)

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


def test_analyze_history_extracts_anomalous_from_metrics():
  """_analyze_history extracts anomalous info
  from 'metrics' key (after transport)."""
  print("Test: analyze_history_extracts_anomalous_from_metrics")

  try:
    from agent.workflow_state import _analyze_history

    # Historic transport shape: the key used to be 'metrics'.  Since
    # v121.1 the transport emits 'analysis', but _analyze_history reads
    # entry.get("analysis", entry.get("metrics", {})) -- it accepts
    # both -- so this fixture still exercises the fallback branch and is
    # kept deliberately.
    history = [
      {
        "program": "phenix.xtriage",
        "command": "phenix.xtriage data.mtz",
        "result": "SUCCESS",
        "metrics": {  # <-- 'metrics' key after transport
          "has_anomalous": True,
          "anomalous_measurability": 0.20,
        }
      }
    ]

    info = _analyze_history(history)

    assert_true(info.get("has_anomalous"), "has_anomalous should be True")
    assert_true(info.get("strong_anomalous"), "strong_anomalous should be True")
    assert_equal(info.get("anomalous_measurability"), 0.20)

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


def test_analyze_history_extracts_ncs():
  """_analyze_history extracts NCS info from analysis."""
  print("Test: analyze_history_extracts_ncs")

  try:
    from agent.workflow_state import _analyze_history

    history = [
      {
        "program": "phenix.map_symmetry",
        "command": "phenix.map_symmetry map.mrc",
        "result": "SUCCESS",
        "analysis": {
          "ncs_found": True,
        }
      }
    ]

    info = _analyze_history(history)
    assert_true(info.get("has_ncs"), "has_ncs should be True")

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


def test_analyze_history_weak_anomalous_not_strong():
  """Weak anomalous signal (measurability < 0.10)
  doesn't set strong_anomalous."""
  print("Test: analyze_history_weak_anomalous_not_strong")

  try:
    from agent.workflow_state import _analyze_history

    history = [
      {
        "program": "phenix.xtriage",
        "analysis": {
          "has_anomalous": True,
          "anomalous_measurability": 0.05,  # Weak signal
        }
      }
    ]

    info = _analyze_history(history)

    assert_true(info.get("has_anomalous"), "has_anomalous should be True")
    assert_false(
      info.get("strong_anomalous"),
      "strong_anomalous should be False"
      " (weak signal)")

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


# =============================================================================
# SESSION: METRICS EXTRACTION
# =============================================================================

def test_session_extracts_anomalous_from_result():
  """Session._extract_metrics_from_result extracts anomalous metrics."""
  print("Test: session_extracts_anomalous_from_result")

  # Mock the YAML loading to avoid libtbx dependency
  import sys
  import types

  # Create mock for libtbx
  if 'libtbx' not in sys.modules:
    libtbx = types.ModuleType('libtbx')
    libtbx.langchain = types.ModuleType('libtbx.langchain')
    libtbx.langchain.knowledge = types.ModuleType('libtbx.langchain.knowledge')
    libtbx.langchain.knowledge.metric_patterns = (
      types.ModuleType(
        'libtbx.langchain.knowledge'
        '.metric_patterns'))
    libtbx.langchain.knowledge.metric_patterns \
      .extract_metrics_for_program = (
      lambda x, y: {})
    sys.modules['libtbx'] = libtbx
    sys.modules['libtbx.langchain'] = libtbx.langchain
    sys.modules['libtbx.langchain.knowledge'] = libtbx.langchain.knowledge
    sys.modules[
      'libtbx.langchain.knowledge'
      '.metric_patterns'] = (
      libtbx.langchain.knowledge.metric_patterns)

  from agent.session import AgentSession

  temp_dir = tempfile.mkdtemp()
  session = AgentSession(session_dir=temp_dir)

  # Simulate xtriage result with anomalous metrics
  result_text = """SUCCESS: Command completed without errors

**************************************************
FINAL QUALITY METRICS REPORT:
--------------------------------------------------
Anomalous Measurability: 0.1500
Anomalous Resolution: 3.50
Has Anomalous: True
Resolution: 2.50
**************************************************
"""

  metrics = session._extract_metrics_from_result(result_text, "phenix.xtriage")

  # Check anomalous metrics were extracted
  assert_equal(
    metrics.get("anomalous_measurability"), 0.15,
    "Expected anomalous_measurability"
    f"=0.15, got "
    f"{metrics.get('anomalous_measurability')}")
  assert_equal(
    metrics.get("anomalous_resolution"), 3.50,
    "Expected anomalous_resolution"
    f"=3.50, got "
    f"{metrics.get('anomalous_resolution')}")
  assert_true(metrics.get("has_anomalous"),
        f"Expected has_anomalous=True, got {metrics.get('has_anomalous')}")

  # Cleanup
  import shutil
  shutil.rmtree(temp_dir)

  print("  PASSED")


# =============================================================================
# GRAPH_NODES: HISTORY INFO EXTRACTION
# =============================================================================

def test_extract_history_info_uses_workflow_context():
  """_extract_history_info pulls from workflow_state context, not history."""
  print("Test: extract_history_info_uses_workflow_context")

  try:
    from agent.graph_nodes import _extract_history_info

    # State with pre-computed workflow_state context
    state = {
      "cycle_number": 3,
      "workflow_state": {
        "context": {
          "refine_count": 2,
          "rsr_count": 1,
          "twin_law": "-k,-h,-l",
          "has_ncs": True,
        }
      },
      # Old history format - should be ignored now
      "history": [
        {"program": "phenix.refine"},
        {"program": "phenix.refine"},
      ]
    }

    info = _extract_history_info(state)

    # Should get values from context, not recompute from history
    assert_equal(info["refine_count"], 2)
    assert_equal(info["rsr_count"], 1)
    assert_equal(info["twin_law"], "-k,-h,-l")
    assert_true(info["has_ncs"])
    assert_equal(info["cycle_number"], 3)

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


def test_extract_history_info_handles_missing_context():
  """_extract_history_info returns defaults when context is missing."""
  print("Test: extract_history_info_handles_missing_context")

  try:
    from agent.graph_nodes import _extract_history_info

    # State without workflow_state
    state = {
      "cycle_number": 1,
    }

    info = _extract_history_info(state)

    assert_equal(info["refine_count"], 0)
    assert_equal(info["rsr_count"], 0)
    assert_equal(info["twin_law"], None)
    assert_false(info["has_ncs"])
    assert_equal(info["cycle_number"], 1)

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print("  SKIPPED (requires libtbx)")
    else:
      raise


# =============================================================================
# INTEGRATION: ANOMALOUS WORKFLOW
# =============================================================================

def test_anomalous_history_enables_autosol():
  """History with anomalous signal makes autosol
  available in obtain_model phase."""
  print("Test: anomalous_history_enables_autosol")

  try:
    from agent.workflow_state import _analyze_history
    from agent.workflow_engine import WorkflowEngine

    # Simulate xtriage detected anomalous signal
    history = [
      {
        "program": "phenix.xtriage",
        "command": "phenix.xtriage data.mtz",
        "result": "SUCCESS",
        "analysis": {
          "resolution": 2.5,
          "has_anomalous": True,
          "anomalous_measurability": 0.15,
        }
      }
    ]

    # Analyze history
    history_info = _analyze_history(history)

    # Check anomalous was detected
    assert_true(
      history_info.get("has_anomalous"),
      "has_anomalous should be True")
    assert_true(
      history_info.get("strong_anomalous"),
      "strong_anomalous should be True")

    # Build context with files
    files = {
      "data_mtz": ["data.mtz"],
      "sequence": ["seq.fa"],
    }

    engine = WorkflowEngine()
    context = engine.build_context(files, history_info, analysis={})

    # Check context has anomalous flag
    assert_true(
      context.get("has_anomalous"),
      "Context should have has_anomalous=True")

    # Get workflow state
    state = engine.get_workflow_state("xray", files, history_info, analysis={})

    # Check autosol is in valid programs
    valid_programs = state.get("valid_programs", [])
    assert_in("phenix.autosol", valid_programs,
          f"autosol should be valid. Valid programs: {valid_programs}")

    print("  PASSED")

  except (ImportError, ModuleNotFoundError) as e:
    if "libtbx" in str(e):
      print(f"  SKIPPED (requires libtbx)")
    else:
      raise


# =============================================================================
# TEST RUNNER
# =============================================================================

# =============================================================================
# WHICH PROGRAM RAN: THE PROGRAM THE ENTRY NAMES, NOT THE FILES OF ITS COMMAND
# =============================================================================

_OK = "SUCCESS: done"


def _info(*entries):
  """_analyze_history of the entries, each (program, command) or one
  line of text; every run succeeded."""
  from agent.workflow_state import _analyze_history
  history = []
  for entry in entries:
    if isinstance(entry, tuple):
      program, command = entry
      entry = {"result": _OK}
      if program:
        entry["program"] = program
      if command:
        entry["command"] = command
    history.append(entry)
  return _analyze_history(history)


def _done_rules():
  """The done_tracking rules of programs.yaml that set a flag."""
  from agent.workflow_state import _load_done_tracking_configs
  rules = [rule for rule in _load_done_tracking_configs() if rule["flag"]]
  # the rules must be there, or the tests below test nothing
  assert_true(len(rules) >= 20, "done_tracking rules: %d" % len(rules))
  return rules


def test_file_named_after_a_program_is_not_a_run_of_it():
  """A file, a folder or a value called after a program, in the command
  of an entry that names another program, sets no done flag and adds
  to no count."""
  print("Test: file_named_after_a_program_is_not_a_run_of_it")
  rules = _done_rules()
  flags = sorted(set(rule["flag"] for rule in rules))
  flags += ["predict_done", "predict_full_done"]
  counts = sorted(set(
    rule["count_field"] for rule in rules if rule["count_field"]))
  assert_equal(counts, ["phaser_count", "refine_count", "rsr_count"])
  names = set(["predict_and_build"])
  first_word = set()
  for rule in rules:
    first_word.update(rule["program_markers"])
    of_rule = (rule["markers"] + rule["program_markers"] +
               rule["alt_markers"])
    assert_true(of_rule, "no marker: %s" % rule["program"])
    names.update(of_rule)
  assert_in("refine", names)
  assert_in("voyager.picard", names)
  for name in sorted(names):
    commands = [
      "phenix.table_one %s_001.pdb data.mtz" % name,
      "phenix.table_one %s/model.pdb maps_only=True" % name,
      "phenix.table_one model.pdb output.prefix=%s" % name,
      "phenix.table_one model.pdb | %s" % name]
    if name not in first_word:
      # (program_markers are also looked for in the first word of
      # the command, as before, and that word keeps a redirection)
      commands.append("phenix.table_one>%s.log model.pdb" % name)
    for command in commands:
      info = _info(("phenix.table_one", command))
      for flag in flags:
        assert_false(info[flag], "%s set by %r" % (flag, command))
      for count in counts:
        assert_equal(info[count], 0, "%s by %r" % (count, command))
  print("  PASSED")


def test_each_program_sets_its_own_done_flag():
  """A run of a program sets its flag where the entry names the
  program.  An entry that names none sets no flag from its command."""
  print("Test: each_program_sets_its_own_done_flag")
  for rule in _done_rules():
    program = rule["program"]
    command = "%s model.pdb data.mtz" % program
    runs = [_info((program, command)), _info((program, "")),
            # the files of the command do not take the run away
            _info((program, "%s refine_001.pdb real_space.mtz" % program)),
            # a whole command for the program name, as before
            _info((command, ""))]
    for info in runs:
      assert_true(info[rule["flag"]], "%s not set" % rule["flag"])
      if rule["count_field"]:
        assert_equal(info[rule["count_field"]], 1, program)
    if rule["program_markers"]:
      # (a program known by the first word of its command: see
      # test_an_entry_that_names_no_program_is_not_read)
      continue
    # no program name: the command is not read for what ran, however
    # it is written
    for start in ("", "/opt/phenix/build/bin/", "/opt/my\\ tools/bin/",
                  "'/opt/my tools/bin/'", "nice ", "C:\\Phenix\\bin\\"):
      for info in (_info(("", start + command)), _info(start + command),
                   _info(("unknown", start + command))):
        assert_false(info[rule["flag"]],
                     "%s set by %r" % (rule["flag"], start + command))
        if rule["count_field"]:
          assert_equal(info[rule["count_field"]], 0, program)
  # a rule with an argument: autobuild with maps_only is the density
  # modification, and only then
  info = _info(("phenix.autobuild", "phenix.autobuild d.mtz maps_only=True"))
  assert_true(info["autobuild_denmod_done"])
  assert_true(info["autobuild_done"])
  for info in (
      _info(("phenix.autobuild", "phenix.autobuild d.mtz seq.fa")),
      _info(("", "phenix.autobuild d.mtz maps_only=True")),
      _info(("phenix.table_one", "phenix.table_one maps_only=True")),
      _info(("phenix.table_one",
             "phenix.table_one autobuild/m.pdb maps_only=True"))):
    assert_false(info["autobuild_denmod_done"])
  # predict_and_build has no rule in programs.yaml; the same reading
  build = "phenix.predict_and_build seq.fa data.mtz"
  info = _info(("phenix.predict_and_build", build))
  assert_true(info["predict_done"])
  assert_true(info["predict_full_done"])
  for info in (_info(("", build)), _info(build), _info(("none", build))):
    assert_false(info["predict_done"])
    assert_false(info["predict_full_done"])
  # a rule with an exclusion: real-space refinement is no phenix.refine
  info = _info(("phenix.real_space_refine",
                "phenix.real_space_refine m.pdb m.ccp4"))
  assert_false(info["refine_done"])
  assert_equal(info["refine_count"], 0)
  assert_equal(info["rsr_count"], 1)
  print("  PASSED")


def test_runs_are_counted_by_the_program_that_ran():
  """A later program that is given a refined model, or a Phaser
  solution, is not one more refinement or one more Phaser run."""
  print("Test: runs_are_counted_by_the_program_that_ran")
  refine = ("phenix.refine", "phenix.refine model.pdb data.mtz")
  info = _info(refine, ("phenix.molprobity",
    "phenix.molprobity refine_001_model.pdb refine_001_data.mtz"))
  assert_equal(info["refine_count"], 1)
  info = _info(
    refine,
    ("phenix.ligandfit", "phenix.ligandfit model=refine_001.pdb lig.pdb"),
    ("phenix.polder", "phenix.polder refine_001.pdb refine_001.mtz"),
    ("phenix.model_vs_data", "phenix.model_vs_data refine_001.pdb d.mtz"))
  assert_equal(info["refine_count"], 1)
  assert_equal(_info(refine, refine)["refine_count"], 2)
  info = _info(
    ("phenix.phaser", "phenix.phaser data.mtz model.pdb"),
    ("phenix.refine", "phenix.refine PHASER.1.pdb PHASER.1.mtz"))
  assert_equal(info["phaser_count"], 1)
  assert_equal(info["refine_count"], 1)
  info = _info(
    ("phenix.real_space_refine", "phenix.real_space_refine m.pdb m.ccp4"),
    ("phenix.validation_cryoem",
     "phenix.validation_cryoem m_real_space_refined_000.pdb m.ccp4"))
  assert_equal(info["rsr_count"], 1)
  assert_equal(info["refine_count"], 0)
  # a model that came from real-space refinement, refined against
  # X-ray data: one phenix.refine, no real-space refinement
  info = _info(("phenix.refine",
    "phenix.refine m_real_space_refined_000.pdb data.mtz"))
  assert_equal(info["refine_count"], 1)
  assert_equal(info["rsr_count"], 0)
  # an entry that does not name its program is not read for what ran
  info = _info(refine, ("", "phenix.molprobity refine_001_model.pdb"))
  assert_equal(info["refine_count"], 1)
  print("  PASSED")


def test_placement_probe_is_read_from_the_program():
  """model_vs_data before any refinement is the placement probe; a
  data file in a folder named refine is no refinement."""
  print("Test: placement_probe_is_read_from_the_program")
  from agent.workflow_state import _analyze_history
  probe = {"program": "phenix.model_vs_data",
           "command": "phenix.model_vs_data model.pdb refine/data.mtz",
           "result": _OK, "analysis": {"r_free": 0.30}}
  xtriage = {"program": "phenix.xtriage",
             "command": "phenix.xtriage refine/data.mtz dock_in_map=1",
             "result": _OK}
  info = _analyze_history([xtriage, probe])
  assert_true(info["placement_probed"])
  assert_equal(info["placement_probe_result"], "placed")
  # as before: the probe is a probe where its entry has the whole
  # command for its program name
  changed = {"program": "phenix.model_vs_data refine_001.pdb data.mtz",
             "command": ""}
  info = _analyze_history([dict(probe, **changed)])
  assert_true(info["placement_probed"])
  assert_equal(info["placement_probe_result"], "placed")
  # an entry that names no program is no probe
  for changed in (
      {"program": "",
       "command": "phenix.model_vs_data refine_001.pdb data.mtz"},
      {"program": "unknown"}):
    info = _analyze_history([dict(probe, **changed)])
    assert_false(info["placement_probed"], changed)
    assert_equal(info["placement_probe_result"], None, changed)
  # after a refinement, or a docking, it is a validation; an entry
  # that names no program is neither
  for program in ("phenix.refine", "phenix.dock_in_map",
                  "phenix.real_space_refine"):
    for named in (program, "", "unknown"):
      earlier = {"program": named, "command": program + " model.pdb",
                 "result": _OK}
      info = _analyze_history([earlier, probe])
      assert_equal(info["placement_probed"], named != program,
                   (program, named))
  # a failed refinement that names the symmetry: molecular replacement
  failed = {"program": "phenix.refine",
            "command": "phenix.refine model_vs_data.pdb data.mtz",
            "result": "FAILED: crystal symmetry mismatch"}
  info = _analyze_history([failed])
  assert_equal(info["placement_probe_result"], "needs_mr")
  failed["program"] = "phenix.real_space_refine"
  failed["command"] = "phenix.real_space_refine model.pdb map.ccp4"
  info = _analyze_history([failed])
  assert_equal(info["placement_probe_result"], "needs_dock")
  # the failed probe itself is not a failed refinement
  failed = {"program": "phenix.model_vs_data",
            "command": "phenix.model_vs_data refine_001.pdb data.mtz",
            "result": "FAILED: crystal symmetry mismatch"}
  info = _analyze_history([failed])
  assert_true(info["placement_probed"])
  assert_equal(info["placement_probe_result"], None)
  # nor is a failed validation of a refined model, after a refinement
  # (also, as before, where the entry does not name its program)
  refine = {"program": "phenix.refine", "result": _OK,
            "command": "phenix.refine model.pdb data.mtz"}
  for changed in ({}, {"program": ""},
                  {"program": failed["command"], "command": ""}):
    info = _analyze_history([refine, dict(failed, **changed)])
    assert_false(info["placement_probed"], changed)
    assert_equal(info["placement_probe_result"], None, changed)
  print("  PASSED")


# every way an entry can name no program: no program field, or one of
# these in it
_NO_KEY = object()
_NO_NAME = (_NO_KEY, None, "", "  ", "unknown", " Unknown ", "none", "null",
            "N/A")

# what an entry is known by, whatever it ran, and what its analysis
# carries: read from every entry
_OF_THE_ENTRY = (
  "programs_run", "successful_programs", "last_program", "last_r_free",
  "last_map_cc", "last_clashscore", "last_tfz", "resolution",
  "anomalous_resolution", "anomalous_measurability", "has_anomalous",
  "strong_anomalous", "has_twinning", "twin_law", "twin_fraction",
  "has_ncs", "last_run")


def _unnamed(command, name=_NO_KEY, **more):
  """A successful entry with the command and no usable program name
  (name: what its program field holds; without it, no such field)."""
  entry = dict({"command": command, "result": _OK}, **more)
  if name is not _NO_KEY:
    entry["program"] = name
  return entry


def test_an_entry_that_names_no_program_is_not_read():
  """An entry is read as a run of the program it names.  One that
  names none (a line of text; no name, blanks, a word for "not known")
  sets no flag and no count from its command, is no probe, and is no
  refinement or docking before one: its command can hold a file or a
  folder named after a program.  Two older readings of the first word
  of its command stay: PICARD's flag, and that a step which changes
  the model clears an earlier validation."""
  print("Test: an_entry_that_names_no_program_is_not_read")
  from agent.workflow_state import (
    _analyze_history, _names_program, detect_workflow_state)
  for name in _NO_NAME[1:]:
    assert_false(_names_program((name or "").lower()), name)
  for name in ("phenix.refine", "refine", "unknown_program", "x"):
    assert_true(_names_program(name), name)
  # a data file in a folder named refine, then the probe: the probe
  # is read, and the model is not placed
  probe = {"program": "phenix.model_vs_data", "result": "SUCCESS",
           "command": "phenix.model_vs_data model.pdb data.mtz",
           "analysis": {"r_free": 0.62}}
  first = "phenix.xtriage refine/data.mtz"
  entries = [first] + [_unnamed(first, name) for name in _NO_NAME]
  for entry in entries:
    info = _analyze_history([entry, probe])
    assert_equal(info["refine_count"], 0, entry)
    assert_true(info["placement_probed"], entry)
    assert_equal(info["placement_probe_result"], "needs_mr", entry)
    assert_false(info["validation_done"], entry)
    assert_false(info["xtriage_done"], entry)
  # the same for a map in a folder named dock_in_map
  correlations = {
    "program": "phenix.map_correlations", "result": "SUCCESS",
    "command": "phenix.map_correlations model.pdb map.mrc",
    "analysis": {"map_cc": 0.07}}
  first = "phenix.mtriage dock_in_map/data.mrc"
  for entry in [first] + [_unnamed(first, name) for name in _NO_NAME]:
    info = _analyze_history([entry, correlations])
    assert_true(info["placement_probed"], entry)
    assert_equal(info["placement_probe_result"], "needs_dock", entry)
    assert_equal(info["rsr_count"], 0, entry)
  # a docking or a refinement that its entry names still comes before:
  # the correlations are then a validation
  for program in ("phenix.dock_in_map", "phenix.real_space_refine"):
    earlier = {"program": program, "result": _OK,
               "command": program + " model.pdb map.mrc"}
    info = _analyze_history([earlier, correlations])
    assert_false(info["placement_probed"], program)
    # ... and the same step without its name does not
    for name in _NO_NAME:
      info = _analyze_history(
        [_unnamed(earlier["command"], name), correlations])
      assert_true(info["placement_probed"], (program, name))
    info = _analyze_history([earlier["command"], correlations])
    assert_true(info["placement_probed"], program)
  # every way of naming no program reads the same, and as the entry
  # without its command
  refine = "phenix.refine model.pdb data.mtz"
  named = _analyze_history([dict(_unnamed(refine), program="phenix.refine")])
  assert_equal(named["refine_count"], 1)
  assert_true(named["refine_done"])
  for name in _NO_NAME:
    info = _analyze_history([_unnamed(refine, name)])
    assert_equal(info["refine_count"], 0, name)
    assert_false(info["refine_done"], name)
    bare = _analyze_history([_unnamed("", name)])
    for key in sorted(info):
      assert_equal(info[key], bare[key], (name, key))
  info = _analyze_history([refine])
  assert_equal(info["refine_count"], 0)
  assert_false(info["refine_done"])
  # what the entry is known by, and the metrics of its analysis, are
  # read as for any entry
  info = _analyze_history(
    [_unnamed(refine, "unknown", analysis={"r_free": 0.25})])
  assert_equal(info["last_program"], "unknown")
  assert_equal(sorted(info["programs_run"]), ["unknown"])
  assert_equal(info["last_r_free"], 0.25)
  assert_equal(info["refine_count"], 0)
  info = _analyze_history([refine])
  assert_equal(info["last_program"], refine)
  assert_equal(sorted(info["programs_run"]), [refine])
  # a failed run, and one whose failure is in its status
  for more in ({"result": "FAILED: Sorry"},
               {"result": "", "status": "FAILED"}):
    for name in (_NO_KEY, None, "unknown"):
      info = _analyze_history([_unnamed(refine, name, **more)])
      assert_equal(info["refine_count"], 0, more)
  # In a history of runs that name their programs, an entry that names
  # none changes nothing but what an entry is known by and what its
  # analysis carries, wherever it stands and whatever its command.
  # (It can clear the validation: below.)
  history = [
    _run("phenix.xtriage", "data.mtz", {"resolution": 2.0}),
    _run("phenix.model_vs_data", "model.pdb data.mtz", {"r_free": 0.30}),
    _run("phenix.refine", "model.pdb data.mtz", {"r_free": 0.28}),
    _run("phenix.ligandfit", "model_2.pdb lig.pdb"),
    _run("phenix.molprobity", "model_3.pdb")]
  alone = _analyze_history(history)
  assert_true(alone["validation_done"])
  assert_true(alone["needs_post_ligandfit_refine"])
  assert_equal(alone["placement_probe_result"], "placed")
  commands = ["%s model.pdb data.mtz" % rule["program"]
              for rule in _done_rules() if not rule["program_markers"]]
  commands += ["phenix.predict_and_build seq.fa data.mtz",
               "phenix.pdbtools refine_001.pdb lig.pdb",
               "phenix.xtriage>refine.log refine/data.mtz",
               "ran phenix.refine and phenix.dock_in_map by hand"]
  assert_true(len(commands) >= 20, len(commands))
  checked = 0
  for command in commands:
    for entry in (command, _unnamed(command), _unnamed(command, "unknown"),
                  _unnamed(command, " "),
                  _unnamed(command, result="FAILED: Sorry"),
                  _unnamed(command, "none", result="", status="FAILED")):
      for at in range(len(history) + 1):
        info = _analyze_history(history[:at] + [entry] + history[at:])
        for key in sorted(alone):
          if key == "validation_done":
            assert_in(info[key], (True, False), (at, entry))
          elif key not in _OF_THE_ENTRY:
            assert_equal(info[key], alone[key], (key, at, entry))
            checked += 1
  assert_true(checked > 10000, checked)
  # The wait for a refinement after ligandfit: an entry that names no
  # program neither starts it nor ends it
  ligandfit = "phenix.ligandfit model.pdb lig.pdb"
  fitted = [_run("phenix.ligandfit", "model.pdb lig.pdb")]
  refined = fitted + [_run("phenix.refine", "model_2.pdb data.mtz")]
  assert_true(_analyze_history(fitted)["needs_post_ligandfit_refine"])
  assert_false(_analyze_history(refined)["needs_post_ligandfit_refine"])
  for name in _NO_NAME:
    for before, wait in (([], False), (refined, False), (fitted, True)):
      for command in (ligandfit, refine, "phenix.xtriage data.mtz"):
        info = _analyze_history(before + [_unnamed(command, name)])
        assert_equal(info["needs_post_ligandfit_refine"], wait,
                     (name, command, len(before)))
        assert_false(info["ligandfit_done"] and not before, name)
  for before, wait in (([], False), (refined, False), (fitted, True)):
    for command in (ligandfit, refine):
      info = _analyze_history(before + [command])
      assert_equal(info["needs_post_ligandfit_refine"], wait, command)
  # As before, a later step that changes the model clears the
  # validation, also where its entry does not name it: the model that
  # was validated is not the last one.  Every way of naming no program
  # reads the same here too.
  for name in _NO_NAME:
    info = _analyze_history(history + [_unnamed(refine, name)])
    assert_false(info["validation_done"], name)
    assert_equal(info["refine_count"], 1, name)
    # (any step that changes the model, not refinement alone)
    for command in ("phenix.pdbtools model.pdb remove=water",
                    "phenix.autobuild data.mtz seq.fa",
                    "phenix.dock_in_map model.pdb map.ccp4"):
      info = _analyze_history(history + [_unnamed(command, name)])
      assert_false(info["validation_done"], (name, command))
      assert_false(info["autobuild_done"], (name, command))
      assert_false(info["dock_done"], (name, command))
    info = _analyze_history(
      history + [_unnamed("phenix.xtriage refine_001.mtz", name)])
    assert_true(info["validation_done"], name)
    # (a failed step changes no model: the failure can be in the
    # result or, where the result is empty, in the status)
    for failed in ({"result": "FAILED: Sorry"},
                   {"result": "", "status": "FAILED"},
                   {"result": None, "status": "failed"}):
      info = _analyze_history(history + [_unnamed(refine, name, **failed)])
      assert_true(info["validation_done"], (name, failed))
    info = _analyze_history(
      history + [_unnamed(refine, name, result="", status="SUCCESS")])
    assert_false(info["validation_done"], name)
  info = _analyze_history(history + [refine])
  assert_false(info["validation_done"])
  # (where the entry names its program, the name decides, as before)
  info = _analyze_history(history + [
    {"program": "phenix.refine", "command": "", "result": _OK}])
  assert_false(info["validation_done"])
  info = _analyze_history(history + [
    {"program": "phenix.xtriage", "result": _OK,
     "command": "phenix.refine model.pdb data.mtz"}])
  assert_true(info["validation_done"])
  # A program that programs.yaml knows by the first word of its command
  # (PICARD) is read from that word, exactly as before
  rules = [rule for rule in _done_rules() if rule["program_markers"]]
  assert_equal([rule["flag"] for rule in rules], ["picard_done"])
  for command, done in (
      ("phasertng.picard data.mtz model.pdb", True),
      ("phenix.voyager.picard data.mtz model.pdb", True),
      ("/opt/bin/phasertng.picard data.mtz", True),
      ("phenix.xtriage logs/phasertng.picard.log", False),
      ("phenix.xtriage picard_1/phasertng.picard/data.mtz", False),
      ("phenix.phaser PHASER.1.pdb picard_1/phasertng.picard/d.mtz", False)):
    for entry in [command] + [_unnamed(command, name)
                              for name in _NO_NAME]:
      info = _analyze_history([entry])
      assert_equal(info["picard_done"], done, entry)
      assert_equal(info["phaser_count"], 0, entry)
      assert_equal(info["refine_count"], 0, entry)
  info = _analyze_history([
    _unnamed("phasertng.picard refine/data.mtz", "unknown"), probe])
  assert_true(info["picard_done"])
  assert_equal(info["refine_count"], 0)
  assert_equal(info["placement_probe_result"], "needs_mr")
  assert_false(info["validation_done"])
  # ... and a file that only looks like that program is not it
  info = _analyze_history([_unnamed(
    "phasertng.picard.log>logs/run.log d.mtz", "unknown")])
  assert_false(info["picard_done"])
  # The workflow: refinements that their entries do not name are not
  # counted, so refinement is still offered after three of them
  history, names = _xray_run(3, False)
  state = detect_workflow_state(history, names, files_local=False)
  assert_false("phenix.refine" in state["valid_programs"])
  for entry in history[2:]:
    entry["program"] = "unknown"
  assert_equal(_analyze_history(history)["refine_count"], 0)
  state = detect_workflow_state(history, names, files_local=False)
  assert_true("phenix.refine" in state["valid_programs"])
  print("  PASSED")


def _run(program, arguments, analysis=None):
  """A history entry as the agent writes it: a successful run."""
  return {"program": program, "result": "SUCCESS",
          "command": "%s %s" % (program, arguments),
          "analysis": analysis or {}}


def _xray_run(refinements, validated):
  """History and file names of an X-ray run after some refinements
  with R-free at 0.35, each followed by MolProbity if validated."""
  history = [
    _run("phenix.xtriage", "data.mtz", {"resolution": 2.0}),
    _run("phenix.phaser", "data.mtz search.pdb seq.fa", {"tfz": 12.0})]
  names = ["data.mtz", "seq.fa", "PHASER.1.pdb"]
  for n in range(1, refinements + 1):
    history.append(_run("phenix.refine", "model_%d.pdb data.mtz" % n,
                        {"r_free": 0.35, "r_work": 0.31}))
    if validated:
      history.append(
        _run("phenix.molprobity", "refine_%03d_001.pdb" % n))
    names += ["refine_%03d_001.pdb" % n, "refine_%03d_001.mtz" % n]
  return history, names


def test_three_refinements_are_three_refinements():
  """The workflow stops offering phenix.refine after three refinements
  with R-free above the target.  A validation of each refined model
  between them is not one of the three."""
  print("Test: three_refinements_are_three_refinements")
  from agent.workflow_state import _analyze_history, detect_workflow_state
  for refinements, validated, offered, step in (
      (1, True, True, "refine"), (2, True, True, "refine"),
      (2, False, True, "refine"), (3, True, False, "complete"),
      (3, False, False, "validate")):
    history, names = _xray_run(refinements, validated)
    what = "%d refinements, validated: %s" % (refinements, validated)
    assert_equal(
      _analyze_history(history)["refine_count"], refinements, what)
    state = detect_workflow_state(history, names, files_local=False)
    assert_equal(
      "phenix.refine" in state["valid_programs"], offered, what)
    assert_equal(state["step_info"]["step"], step, what)
  print("  PASSED")


def test_other_limits_count_refinements_too():
  """A user's max_refine_cycles, and the three real-space refinements
  of a cryo-EM run, are refinements: a validation of each refined
  model between them is not one of them."""
  print("Test: other_limits_count_refinements_too")
  from agent.workflow_state import _analyze_history, detect_workflow_state
  # the user asks for two refinements, and gets two
  directives = {"stop_conditions": {"max_refine_cycles": 2}}
  for refinements, offered in ((1, True), (2, False)):
    for validated in (True, False):
      history, names = _xray_run(refinements, validated)
      state = detect_workflow_state(
        history, names, directives=directives, files_local=False)
      assert_equal("phenix.refine" in state["valid_programs"], offered,
                   "%d of 2, validated: %s" % (refinements, validated))
  # cryo-EM: three real-space refinements, each validated
  for refinements, offered, step in (
      (1, True, "refine"), (2, True, "refine"), (3, False, "complete")):
    history = [
      _run("phenix.mtriage", "map.ccp4", {"resolution": 3.0}),
      _run("phenix.dock_in_map", "model.pdb map.ccp4 seq.fa",
           {"map_cc": 0.6})]
    names = ["map.ccp4", "seq.fa", "model.pdb", "placed_model.pdb"]
    for n in range(1, refinements + 1):
      refined = "model_%d_real_space_refined_000.pdb" % n
      history.append(_run(
        "phenix.real_space_refine", "model_%d.pdb map.ccp4" % n,
        {"map_cc": 0.62, "clashscore": 12.0}))
      history.append(_run(
        "phenix.validation_cryoem", "%s map.ccp4" % refined))
      names.append(refined)
    what = "%d real-space refinements" % refinements
    info = _analyze_history(history)
    assert_equal(info["rsr_count"], refinements, what)
    assert_equal(info["refine_count"], 0, what)
    state = detect_workflow_state(history, names, files_local=False)
    assert_equal("phenix.real_space_refine" in state["valid_programs"],
                 offered, what)
    assert_equal(state["step_info"]["step"], step, what)
  print("  PASSED")


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
