"""
Tests for the step after molecular replacement when the data have
anomalous signal, the placement of the model is confirmed and MR-SAD was
not requested.

The model-is-placed gate of get_valid_programs removes phenix.autosol in
that case, so the experimental_phasing step had no program left and the
workflow ended with ['STOP'].  The workflow continues as it does after
molecular replacement without anomalous signal instead (refinement, or
validation after a refinement).  Requested MR-SAD (use_mr_sad) and the
case without confirmed placement are checked to be as they were.

The inputs are file names and made-up histories; no structure or
reflection file is opened.

Run with: python tests/tst_mr_sad_not_requested_goes_to_refine.py
"""

from __future__ import absolute_import, division, print_function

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

# Imported here, not inside a try: a failed import must fail the test.
from agent import workflow_engine
from agent import workflow_state

_TREE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _files(refined=False):
  """Categorized files after a Phaser run (and after one refinement)."""
  files = {
    "data_mtz": ["observed.mtz"],
    "original_data_mtz": ["observed.mtz"],
    "model": ["PHASER.1.pdb"],
    "phaser_output": ["PHASER.1.pdb"],
    "phased_data_mtz": ["PHASER.1.mtz"],
    "sequence": ["target.seq"],
  }
  if refined:
    files["refined"] = ["refine_001_001.pdb"]
    files["model"] = ["PHASER.1.pdb", "refine_001_001.pdb"]
  return files


def _history_info(anomalous=True, refined=False):
  """History flags: xtriage and Phaser done (and one refinement)."""
  info = {
    "xtriage_done": True,
    "phaser_done": True,
    "has_anomalous": anomalous,
    "autosol_attempted": False,
  }
  if refined:
    info.update({"refine_done": True, "refine_count": 1,
                 "r_free": 0.28, "last_r_free": 0.28})
  return info


def _state(placed, use_mr_sad=None, anomalous=True, refined=False):
  """Run the step detection; use_mr_sad None means no directives."""
  directives = None
  if use_mr_sad is not None:
    directives = {"workflow_preferences": {"use_mr_sad": use_mr_sad}}
  engine = workflow_engine.WorkflowEngine()
  return engine.get_workflow_state(
    "xray", _files(refined=refined),
    _history_info(anomalous=anomalous, refined=refined),
    directives=directives,
    session_info={"model_is_placed": placed},
    files_local=False)


def test_modules_are_from_this_tree():
  """The modules under test are the ones next to this test file."""
  import libtbx.langchain.agent.workflow_engine as engine_by_full_name
  for module in (workflow_engine, workflow_state, engine_by_full_name):
    path = os.path.abspath(module.__file__)
    print("  module: %s" % path)
    assert path.startswith(_TREE + os.sep), (
      "%s is not under %s" % (path, _TREE))
  print("  PASSED")


def test_placed_not_requested_goes_to_refine():
  """Phaser done, anomalous signal, placement confirmed, MR-SAD not
  requested: the step is refinement, not experimental phasing with STOP."""
  for use_mr_sad in (None, False):
    tag = "placed, use_mr_sad=%s" % use_mr_sad
    state = _state(placed=True, use_mr_sad=use_mr_sad)
    print("  %s: state=%s valid=%s" % (
      tag, state["state"], state["valid_programs"]))
    assert_equal(state["step_info"]["step"], "refine", tag + ": step")
    assert_equal(state["valid_programs"],
      ["phenix.refine", "phenix.autobuild"], tag + ": valid programs")
  print("  PASSED")


def test_placed_not_requested_same_as_no_anomalous_signal():
  """With placement confirmed and MR-SAD not requested, anomalous signal
  does not change the step or the programs offered."""
  for refined in (False, True):
    tag = "placed, refined=%s" % refined
    with_signal = _state(placed=True, anomalous=True, refined=refined)
    without_signal = _state(placed=True, anomalous=False, refined=refined)
    print("  %s: with signal %s %s; without %s %s" % (
      tag, with_signal["state"], with_signal["valid_programs"],
      without_signal["state"], without_signal["valid_programs"]))
    assert_equal(with_signal["step_info"]["step"],
      without_signal["step_info"]["step"], tag + ": step")
    assert_equal(with_signal["valid_programs"],
      without_signal["valid_programs"], tag + ": valid programs")
    assert with_signal["valid_programs"] != ["STOP"], (
      "%s: valid programs are %r" % (tag, with_signal["valid_programs"]))
  print("  PASSED")


def test_placed_not_requested_after_refinement():
  """The same after one refinement (R-free 0.28): the step is the
  validation of the refined model, not experimental phasing with STOP
  alone."""
  state = _state(placed=True, refined=True)
  print("  state=%s valid=%s" % (state["state"], state["valid_programs"]))
  assert_equal(state["step_info"]["step"], "validate",
    "after refinement: step")
  assert_in("phenix.molprobity", state["valid_programs"],
    "after refinement")
  assert_not_in("phenix.autosol", state["valid_programs"],
    "after refinement")
  print("  PASSED")


def test_requested_mr_sad_is_unchanged():
  """MR-SAD requested: experimental phasing with phenix.autosol, with
  placement confirmed or not, with or without detected signal, before and
  after a refinement."""
  for placed in (True, False):
    for anomalous in (True, False):
      for refined in (False, True):
        tag = "use_mr_sad, placed=%s anomalous=%s refined=%s" % (
          placed, anomalous, refined)
        state = _state(placed=placed, use_mr_sad=True,
          anomalous=anomalous, refined=refined)
        assert_equal(state["step_info"]["step"], "experimental_phasing",
          tag + ": step")
        assert_equal(state["state"], "xray_mr_sad", tag + ": state")
        assert_equal(state["valid_programs"], ["phenix.autosol"],
          tag + ": valid programs")
  print("  PASSED")


def test_not_confirmed_is_unchanged():
  """Placement not confirmed, anomalous signal, MR-SAD not requested:
  experimental phasing with phenix.autosol as before."""
  for use_mr_sad in (None, False):
    for refined in (False, True):
      tag = "not placed, use_mr_sad=%s refined=%s" % (use_mr_sad, refined)
      state = _state(placed=False, use_mr_sad=use_mr_sad, refined=refined)
      assert_equal(state["step_info"]["step"], "experimental_phasing",
        tag + ": step")
      assert_equal(state["valid_programs"], ["phenix.autosol"],
        tag + ": valid programs")
  print("  PASSED")


def test_from_history_and_file_names():
  """The same through detect_workflow_state, from a history (xtriage with
  anomalous signal, then Phaser) and file names."""
  history = [
    {"program": "phenix.xtriage", "result": "SUCCESS",
     "command": "phenix.xtriage observed.mtz",
     "analysis": {"resolution": 2.0, "anomalous_measurability": 0.15}},
    {"program": "phenix.phaser", "result": "SUCCESS",
     "command": "phenix.phaser observed.mtz search.pdb target.seq",
     "analysis": {"tfz": 12.0}},
  ]
  names = ["observed.mtz", "target.seq", "PHASER.1.pdb", "PHASER.1.mtz"]
  info = workflow_state._analyze_history(history)
  assert_equal(info["has_anomalous"], True, "has_anomalous from history")
  assert_equal(info["phaser_done"], True, "phaser_done from history")

  state = workflow_state.detect_workflow_state(history, names,
    session_info={"model_is_placed": True}, files_local=False)
  print("  placed: state=%s valid=%s" % (
    state["state"], state["valid_programs"]))
  assert_equal(state["step_info"]["step"], "refine", "placed: step")
  assert_in("phenix.refine", state["valid_programs"], "placed")
  assert_not_in("STOP", state["valid_programs"], "placed")

  state = workflow_state.detect_workflow_state(history, names,
    directives={"workflow_preferences": {"use_mr_sad": True}},
    session_info={"model_is_placed": True}, files_local=False)
  print("  placed, MR-SAD requested: state=%s valid=%s" % (
    state["state"], state["valid_programs"]))
  assert_equal(state["valid_programs"], ["phenix.autosol"],
    "placed, MR-SAD requested")

  state = workflow_state.detect_workflow_state(history, names,
    session_info={"model_is_placed": False}, files_local=False)
  print("  not confirmed: state=%s valid=%s" % (
    state["state"], state["valid_programs"]))
  assert_equal(state["valid_programs"], ["phenix.autosol"],
    "not confirmed")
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
