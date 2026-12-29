"""
Tests of the cryo-EM workflow after a placement check has found that
the model is not in the map.

The check (phenix.map_correlations before any docking or refinement)
gives "needs docking" for a map correlation of 0.15 or less, or when
the model lies outside the map.  Two faults followed:

1. The step stayed "dock_model" after phenix.dock_in_map had run.  The
   result of the check stays in the history, and step detection read it
   without asking whether the docking had been done.  The docking,
   which is run once, was then off the list: phenix.map_sharpening was
   the only program offered, and phenix.real_space_refine never was.
   (The X-ray workflow has a similar, wider guard for molecular
   replacement, which also accepts a file named as a placed model.)

2. A validation after the docking did not count.  The correction that
   keeps a placement check from counting as a validation looked for a
   refinement before the validation, and did not know a docking; the
   pass that finds the placement check does.

Kept as before: before the docking the step is "dock_model" with
phenix.dock_in_map offered, also when an input file is named as a
docked model; a failed docking, or one the user skipped, leaves the
step at "dock_model"; so does a "needs docking" found after the docking,
where the check before it had said "needs docking"
(a real_space_refine that fails with "Symmetry and/or box dimensions
mismatch", or a map_correlations that finds the model outside the map
or gives a correlation of 0.15 or less); a second map correlation
with no docking between is still the check and no validation; the X-ray
workflow gives the same step, programs and reason.

The inputs are made-up file names and histories; no structure, map or
reflection file is opened.

Run with: python tests/tst_docked_after_placement_check.py
"""

import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# The agent modules import each other as libtbx.langchain.agent.<name>:
# make those names load from this tree.  The real libtbx is kept when it
# is there.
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
from tests.tst_utils import assert_true

# Imported here, not inside a try: a failed import must fail the test.
from agent import workflow_state

OK = "SUCCESS: Command completed"


def _run(program, arguments, analysis=None, result=OK):
  """One history entry as the client records it."""
  entry = {"program": program, "command": "%s %s" % (program, arguments),
           "result": result}
  if analysis:
    entry["analysis"] = analysis
  return entry


def _state(history, files, experiment_type, directives=None):
  return workflow_state.detect_workflow_state(
    history, files, analysis=None, directives=directives or {},
    session_info={"experiment_type": experiment_type}, files_local=False)


MAP = "emd_1234.map"
MTRIAGE = _run("phenix.mtriage", MAP, {"resolution": 3.0})
DOCKED = "dock_001/placed_model.pdb"
REFINED = "rsr_001/placed_model_real_space_refined_000.pdb"
SHARPENED = "sharpened_map.ccp4"


def _check(model="model.pdb", crashed=False):
  """The placement check: the model is not in the map."""
  if crashed:
    return _run("phenix.map_correlations", "%s %s" % (model, MAP),
                result="FAILED: Sorry: model is entirely outside map")
  return _run("phenix.map_correlations", "%s %s" % (model, MAP),
              {"cc_mask": 0.05})


def _dock(model="model.pdb", result=OK):
  return _run("phenix.dock_in_map", "%s %s" % (model, MAP), result=result)


VALIDATION = _run("phenix.map_correlations", "%s %s" % (DOCKED, MAP),
                  {"cc_mask": 0.62})
RSR = _run("phenix.real_space_refine", "%s %s" % (DOCKED, MAP),
           {"map_cc": 0.72})


MISMATCH = _run("phenix.real_space_refine", "model.pdb %s" % MAP,
  result="FAILED: Sorry: Symmetry and/or box dimensions mismatch")


def _files(model="model.pdb", *more):
  return [MAP, model, "seq.fa"] + list(more)


def test_after_the_docking_the_model_is_refined():
  """check (not in the map), dock_in_map: the next step is the
  refinement, with phenix.real_space_refine offered."""
  print("Test: after_the_docking_the_model_is_refined")
  for crashed in (False, True):
    for model in ("model.pdb", "model_docked.pdb"):
      history = [MTRIAGE, _check(model, crashed), _dock(model)]
      info = workflow_state._analyze_history(history)
      assert_equal(info["placement_probe_result"], "needs_dock")
      state = _state(history, _files(model, DOCKED), "cryoem")
      where = (crashed, model, state["valid_programs"])
      assert_equal(state["step_info"]["step"], "ready_to_refine", where)
      assert_in("phenix.real_space_refine", state["valid_programs"], where)
      assert_not_in("phenix.dock_in_map", state["valid_programs"], where)
  # and on to validation and the end, as a session with no check goes
  history = [MTRIAGE, _check(), _dock(), RSR]
  state = _state(history, _files("model.pdb", DOCKED, REFINED), "cryoem")
  assert_equal(state["step_info"]["step"], "validate")
  history.append(_run("phenix.map_correlations", "%s %s" % (REFINED, MAP),
                      {"cc_mask": 0.72}))
  state = _state(history, _files("model.pdb", DOCKED, REFINED), "cryoem")
  assert_equal(state["step_info"]["step"], "complete")
  # a map correlation that fails for another reason after the docking
  # says nothing about the docked model
  other = _run("phenix.map_correlations", "%s %s" % (DOCKED, MAP),
               result="FAILED: Sorry: no such file")
  state = _state([MTRIAGE, _check(), _dock(), other],
                 _files("model.pdb", DOCKED), "cryoem")
  assert_equal(state["step_info"]["step"], "ready_to_refine")
  assert_in("phenix.real_space_refine", state["valid_programs"])
  # "needs docking" from a refinement that failed on the box, then the
  # docking: the same
  state = _state([MTRIAGE, MISMATCH, _dock()], _files("model.pdb", DOCKED),
                 "cryoem")
  assert_equal(state["step_info"]["step"], "ready_to_refine")
  assert_in("phenix.real_space_refine", state["valid_programs"])
  print("  PASSED")


def test_needs_docking_found_after_the_docking_stands():
  """Kept as before: a real_space_refine that fails on the box after
  the docking says that the docked model does not fit this map.  The
  step stays "dock_model", and the refinement that failed is not
  offered again."""
  print("Test: needs_docking_found_after_the_docking_stands")
  for history in ([MTRIAGE, _dock(), MISMATCH],
                  [MTRIAGE, _check(), _dock(), MISMATCH],
                  [MTRIAGE, MISMATCH, _dock(), MISMATCH]):
    info = workflow_state._analyze_history(history)
    assert_equal(info["placement_probe_result"], "needs_dock", len(history))
    state = _state(history, _files("model.pdb", DOCKED), "cryoem")
    where = (len(history), state["valid_programs"])
    assert_equal(state["step_info"]["step"], "dock_model", where)
    assert_not_in("phenix.real_space_refine", state["valid_programs"], where)
  # nor is the docked model refined when a map correlation after the
  # docking finds it outside the map
  outside = _run("phenix.map_correlations", "%s %s" % (DOCKED, MAP),
                 result="FAILED: Sorry: model is entirely outside map")
  state = _state([MTRIAGE, _check(), _dock(), outside],
                 _files("model.pdb", DOCKED), "cryoem")
  assert_equal(state["step_info"]["step"], "dock_model")
  assert_not_in("phenix.real_space_refine", state["valid_programs"])
  # ... until it is docked again
  state = _state([MTRIAGE, _check(), _dock(), outside, _dock()],
                 _files("model.pdb", DOCKED), "cryoem")
  assert_equal(state["step_info"]["step"], "ready_to_refine")
  # the same for a map correlation that runs and is as low as "needs
  # docking", after the docking or after a refinement of the docked
  # model
  low = _run("phenix.map_correlations", "%s %s" % (DOCKED, MAP),
             {"cc_mask": 0.05})
  for history in ([MTRIAGE, _check(), _dock(), low],
                  [MTRIAGE, _check(), _dock(), RSR, low]):
    state = _state(history, _files("model.pdb", DOCKED), "cryoem")
    where = (len(history), state["valid_programs"])
    assert_equal(state["step_info"]["step"], "dock_model", where)
    assert_not_in("phenix.real_space_refine", state["valid_programs"], where)
  state = _state([MTRIAGE, _check(), _dock(), low, _dock()],
                 _files("model.pdb", DOCKED), "cryoem")
  assert_equal(state["step_info"]["step"], "ready_to_refine")
  # with no check before the docking, a low correlation after it is a
  # validation, as before
  state = _state([MTRIAGE, _dock(), low], _files("model.pdb", DOCKED),
                 "cryoem")
  assert_equal(state["step_info"]["step"], "ready_to_refine")
  print("  PASSED")


def test_what_is_no_number_is_no_correlation():
  """False, or a value that is not finite, in cc_mask is no
  correlation: the next of the three names is read, as before."""
  print("Test: what_is_no_number_is_no_correlation")
  for value in (False, "NaN", None, "n/a"):
    entry = {"analysis": {"cc_mask": value, "cc_volume": 0.62}}
    assert_equal(workflow_state._map_cc_of(entry), 0.62, repr(value))
  assert_equal(workflow_state._map_cc_of({"analysis": {"cc_mask": 0}}), 0.0)
  print("  PASSED")


def test_a_correlation_of_zero_is_a_correlation():
  """A map correlation of zero after the docking is as low as "needs
  docking": the docked model is not refined.  (Zero was read as no
  value, and a larger value under another name was taken for it.)  At
  the limit the model is not placed, just above it it is."""
  print("Test: a_correlation_of_zero_is_a_correlation")
  for analysis, step in (
      ({"cc_mask": 0.0}, "dock_model"),
      ({"cc_mask": "0.0"}, "dock_model"),
      ({"cc_mask": 0.0, "map_cc": 0.6, "cc_volume": 0.7}, "dock_model"),
      ({"cc_mask": None, "map_cc": 0.0, "cc_volume": 0.7}, "dock_model"),
      ({"cc_mask": "", "cc_volume": 0}, "dock_model"),
      ({"cc_mask": workflow_state.MAP_CC_NEEDS_DOCK}, "dock_model"),
      ({"cc_mask": workflow_state.MAP_CC_NEEDS_DOCK + 0.0001},
       "ready_to_refine"),
      ({"cc_mask": "not known", "map_cc": 0.5}, "ready_to_refine"),
      ({"cc_mask": "not known"}, "ready_to_refine"),
      ({}, "ready_to_refine")):
    after = _run("phenix.map_correlations", "%s %s" % (DOCKED, MAP), analysis)
    state = _state([MTRIAGE, _check(), _dock(), after],
                   _files("model.pdb", DOCKED), "cryoem")
    assert_equal(state["step_info"]["step"], step, analysis)
    assert_equal("phenix.real_space_refine" in state["valid_programs"],
                 step == "ready_to_refine", analysis)
  # the check before the docking reads the same way
  for analysis, result in (
      ({"cc_mask": 0.0}, "needs_dock"),
      ({"cc_mask": workflow_state.MAP_CC_NEEDS_DOCK}, "needs_dock"),
      ({"cc_mask": workflow_state.MAP_CC_NEEDS_DOCK + 0.0001}, "placed"),
      ({"cc_mask": 0.0, "cc_volume": 0.7}, "needs_dock"),
      ({"cc_mask": 0.5, "cc_volume": 0.0}, "placed")):
    probe = _run("phenix.map_correlations", "model.pdb %s" % MAP, analysis)
    info = workflow_state._analyze_history([MTRIAGE, probe])
    assert_equal(info["placement_probe_result"], result, analysis)
  print("  PASSED")


def test_a_docking_that_left_the_model_unplaced_says_so():
  """The docking is run once.  When a check after it finds the model
  still not placed, and no other program is left, the session stops:
  the reason says that the docking ran and what to check (it said
  "running docking" and asked for a sequence or a model)."""
  print("Test: a_docking_that_left_the_model_unplaced_says_so")
  sharpened = _run("phenix.map_sharpening", MAP)
  low = _run("phenix.map_correlations", "%s %s" % (DOCKED, MAP),
             {"cc_mask": 0.08})
  outside = _run("phenix.map_correlations", "%s %s" % (DOCKED, MAP),
                 result="FAILED: Sorry: model is entirely outside map")
  for after in (low, outside, MISMATCH):
    history = [MTRIAGE, _check(), sharpened, _dock(), after]
    state = _state(history, _files("model.pdb", DOCKED, SHARPENED),
                   "cryoem")
    where = (after["result"], state["valid_programs"], state["reason"])
    assert_equal(state["step_info"]["step"], "dock_model", where)
    assert_equal(state["valid_programs"], ["STOP"], where)
    assert_in("phenix.dock_in_map ran", state["reason"], where)
    assert_in("still not placed", state["reason"], where)
    assert_in("Check that the model belongs to this map", state["reason"],
              where)
    assert_not_in("running docking", state["reason"], where)
    assert_not_in("Upload a sequence", state["reason"], where)
  # before the docking the reason and the programs are as before
  state = _state([MTRIAGE, _check(), sharpened],
                 _files("model.pdb", SHARPENED), "cryoem")
  assert_in("phenix.dock_in_map", state["valid_programs"])
  assert_in("running docking", state["reason"])
  assert_not_in("phenix.dock_in_map ran", state["reason"])
  # a docking the user skipped did not run: the reason is as before
  state = _state([MTRIAGE, _check(), sharpened],
    _files("model.pdb", SHARPENED), "cryoem", directives={
      "workflow_preferences": {"skip_programs": ["phenix.dock_in_map"]}})
  assert_equal(state["step_info"]["step"], "dock_model")
  assert_not_in("phenix.dock_in_map", state["valid_programs"])
  assert_in("running docking", state["reason"])
  assert_not_in("phenix.dock_in_map ran", state["reason"])
  print("  PASSED")


def test_a_validation_after_the_docking_counts():
  """check, dock_in_map, map_correlations: the last is a validation of
  the docked model."""
  print("Test: a_validation_after_the_docking_counts")
  info = workflow_state._analyze_history(
    [MTRIAGE, _check(), _dock(), VALIDATION])
  assert_equal(info["placement_probe_result"], "needs_dock")
  assert_true(info["validation_done"])
  # with a refinement between, as before
  info = workflow_state._analyze_history(
    [MTRIAGE, _check(), _dock(), RSR, VALIDATION])
  assert_true(info["validation_done"])
  # and a later refinement makes a new model, which is not validated
  info = workflow_state._analyze_history(
    [MTRIAGE, _check(), _dock(), VALIDATION, RSR])
  assert_equal(info["validation_done"], False)
  # where it shows: with no refinement wanted, the validation is not
  # offered a second time
  no_refinement = {"stop_conditions": {"max_refine_cycles": 0}}
  state = _state([MTRIAGE, _check(), _dock(), VALIDATION],
                 _files("model.pdb", DOCKED), "cryoem", no_refinement)
  assert_equal(state["valid_programs"], ["STOP"])
  print("  PASSED")


def test_before_the_docking_the_step_is_the_docking():
  """Kept as before: the check alone, or with a failed docking, leaves
  the docking to do, whatever the input model is called."""
  print("Test: before_the_docking_the_step_is_the_docking")
  for model in ("model.pdb", "model_docked.pdb", "placed_model.pdb"):
    for crashed in (False, True):
      for history in ([MTRIAGE, _check(model, crashed)],
                      [MTRIAGE, _check(model, crashed),
                       _dock(model, "FAILED: Sorry: no solution found")]):
        state = _state(history, _files(model), "cryoem")
        where = (model, crashed, len(history), state["valid_programs"])
        assert_equal(state["step_info"]["step"], "dock_model", where)
        assert_in("phenix.dock_in_map", state["valid_programs"], where)
        assert_not_in("phenix.real_space_refine", state["valid_programs"],
                      where)
  # a refinement that runs is no docking
  state = _state([MTRIAGE, _check(),
                  _run("phenix.real_space_refine", "model.pdb %s" % MAP,
                       {"map_cc": 0.3})], _files(), "cryoem")
  assert_equal(state["step_info"]["step"], "dock_model")
  # a docking whose failure is in the entry's status only
  failed = dict(_dock(result=""), status="FAILED")
  state = _state([MTRIAGE, _check(), failed], _files(), "cryoem")
  assert_equal(state["step_info"]["step"], "dock_model")
  assert_not_in("phenix.real_space_refine", state["valid_programs"])
  # and the reason does not say that a docking ran
  assert_in("running docking", state["reason"])
  assert_not_in("phenix.dock_in_map ran", state["reason"])
  print("  PASSED")


def test_a_skipped_docking_is_no_docking():
  """Kept as before: a docking the user skipped (skip_programs) has
  docked nothing, so after the check the step is still the docking,
  with phenix.dock_in_map not offered.  New: a docking that ran
  counts, skipped afterwards or not."""
  print("Test: a_skipped_docking_is_no_docking")
  skip = {"workflow_preferences": {"skip_programs": ["phenix.dock_in_map"]}}
  state = _state([MTRIAGE, _check()], _files(), "cryoem", skip)
  assert_equal(state["step_info"]["step"], "dock_model")
  assert_not_in("phenix.dock_in_map", state["valid_programs"])
  assert_not_in("phenix.real_space_refine", state["valid_programs"])
  state = _state([MTRIAGE, _check(), _dock()], _files("model.pdb", DOCKED),
                 "cryoem", skip)
  assert_equal(state["step_info"]["step"], "ready_to_refine")
  assert_in("phenix.real_space_refine", state["valid_programs"])
  print("  PASSED")


def test_a_check_is_still_no_validation():
  """Kept as before: with no docking and no refinement after it, a map
  correlation is the placement check, run once or twice.  X-ray: after
  a check and molecular replacement, model_vs_data is a validation
  only once a refinement has run."""
  print("Test: a_check_is_still_no_validation")
  good = _run("phenix.map_correlations", "model.pdb %s" % MAP,
              {"cc_mask": 0.62})
  for history in ([MTRIAGE, good], [MTRIAGE, good, good],
                  [MTRIAGE, _check()], [MTRIAGE, _check(), good],
                  [MTRIAGE, _check(), _dock(result="FAILED: Sorry"), good]):
    info = workflow_state._analyze_history(history)
    assert_equal(info["validation_done"], False, len(history))
  # X-ray: check, molecular replacement, then model_vs_data with no
  # refinement: not a validation, as before
  history = [
    _run("phenix.xtriage", "data.mtz", {"resolution": 2.0}),
    _run("phenix.model_vs_data", "model.pdb data.mtz", {"r_free": 0.58}),
    _run("phenix.phaser", "data.mtz model.pdb seq.fa", {"tfz": 12.0}),
    _run("phenix.model_vs_data", "PHASER.1.pdb data.mtz", {"r_free": 0.45})]
  info = workflow_state._analyze_history(history[:2])
  assert_equal(info["placement_probe_result"], "needs_mr")
  info = workflow_state._analyze_history(history)
  assert_equal(info["validation_done"], False)
  history[3:3] = [_run("phenix.refine", "PHASER.1.pdb data.mtz",
                       {"r_free": 0.27})]
  assert_true(workflow_state._analyze_history(history)["validation_done"])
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
