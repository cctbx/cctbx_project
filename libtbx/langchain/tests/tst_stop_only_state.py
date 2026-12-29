"""
Tests of the workflow state in which STOP is the only choice offered.

Two faults, seen in live runs and in generated situations:

1. A good R-free before any refinement ended the session.  In the step
   "refine", an R-free at or below the acceptable value of metrics.yaml
   counted as "target reached" whatever program reported it: the check
   of a model's placement (phenix.model_vs_data), or phenix.autobuild.
   phenix.refine was then taken off the list and STOP was all that was
   left, with no refinement and no validation.

2. The reason then read "STUCK: ... - Upload a sequence (.fa) for
   AlphaFold or a model (.pdb) for MR".  That text was put around the
   reason whenever STOP was the only choice outside the steps
   "validate" and "complete", so a stop the user had asked for ("stop
   after phenix.phaser") was described as a session with no input to go
   on with.

Kept as before: after a refinement the target does end refinement; a
stop the user asked for still offers only STOP; a session that has
data and neither model nor sequence is still called stuck, with the
advice to upload one.

The inputs are made-up file names and histories; no structure, map or
reflection file is opened.

Run with: python tests/tst_stop_only_state.py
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
STUCK = "STUCK"
UPLOAD = "Upload a "

MODEL = "/w/m.pdb"
DATA = "/w/d.mtz"
SEQ = "/w/s.fa"
MAP = "/w/map.ccp4"
LIGAND = "/w/lig.pdb"
PHASER_OUT = ["/w/phaser_001/PHASER.1.pdb", "/w/phaser_001/PHASER.1.mtz"]
AUTOSOL_OUT = ["/w/AutoSol_run_1_/overall_best.pdb",
               "/w/AutoSol_run_1_/overall_best_refine_data.mtz"]
AUTOBUILD_OUT = ["/w/AutoBuild_run_1_/overall_best.pdb",
                 "/w/AutoBuild_run_1_/overall_best_refine_data.mtz"]
REFINE_OUT = ["/w/refine_001/refine_001_001.pdb",
              "/w/refine_001/refine_001_001.mtz",
              "/w/refine_001/refine_001_data.mtz"]
DOCK_OUT = ["/w/dock_001/placed_model.pdb"]


def _run(program, arguments, r_free=None, resolution=None, result=None):
  """One history entry as the client records it."""
  text = OK if result is None else result
  analysis = {}
  if r_free is not None:
    text += "\nR-work: %.4f\nR-free: %.4f" % (r_free - 0.03, r_free)
    analysis["r_free"] = r_free
    analysis["r_work"] = r_free - 0.03
  if resolution is not None:
    analysis["resolution"] = resolution
  return {"program": program, "command": "%s %s" % (program, arguments),
          "result": text, "analysis": analysis}


XTRIAGE = _run("phenix.xtriage", DATA)
# the same, with the resolution known: the acceptable R-free of
# metrics.yaml is 0.27 from 2.0 to 2.5 A, and 0.28 without a resolution
XTRIAGE_2_3 = _run("phenix.xtriage", DATA, resolution=2.3)
# the check of a model's placement, before any refinement
PLACEMENT_CHECK = _run("phenix.model_vs_data", "%s %s" % (MODEL, DATA),
  r_free=0.20)
PHASER = _run("phenix.phaser", "%s %s" % (DATA, MODEL))
AUTOSOL = _run("phenix.autosol", "data=%s seq_file=%s" % (DATA, SEQ),
  r_free=0.36)
# the data file AutoBuild is given has "refine" in its name
AUTOBUILD = _run("phenix.autobuild", "data=%s seq_file=%s model=%s" % (
  AUTOSOL_OUT[1], SEQ, AUTOSOL_OUT[0]), r_free=0.27)
REFINE = _run("phenix.refine", "%s %s output.prefix=refine_001" % (
  MODEL, DATA), r_free=0.22)
REFINE_POOR = _run("phenix.refine", "%s %s output.prefix=refine_001" % (
  MODEL, DATA), r_free=0.40)
REFINE_GOOD = _run("phenix.refine", "%s %s output.prefix=refine_001" % (
  MODEL, DATA), r_free=0.20)
REFINE_FAILED = _run("phenix.refine", "%s %s output.prefix=refine_001" % (
  MODEL, DATA), result="FAILED: Sorry: something went wrong")
MOLPROBITY = _run("phenix.molprobity", REFINE_OUT[0])
MTRIAGE = _run("phenix.mtriage", MAP)
DOCK = _run("phenix.dock_in_map", "%s %s" % (MODEL, MAP))


def _state(history, files, directives=None, experiment_type="xray"):
  """The workflow state as the server works it out (the client's files
  are not on the server: files_local=False)."""
  return workflow_state.detect_workflow_state(
    history, files, analysis=None, directives=directives or {},
    session_info={"experiment_type": experiment_type}, files_local=False)


def _stop_after(program):
  """A stop the user asked for, as the directive extractor writes it."""
  return {"stop_conditions": {"after_program": program,
                              "stop_after_requested": True}}


# A good R-free that no refinement of this session has given: the name,
# the history, the files there are after it
GOOD_BEFORE_REFINEMENT = (
  ("a good placement check",
   [XTRIAGE, PLACEMENT_CHECK], [MODEL, DATA]),
  ("a good placement check, resolution known",
   [XTRIAGE_2_3, PLACEMENT_CHECK], [MODEL, DATA]),
  ("AutoSol then AutoBuild",
   [XTRIAGE, AUTOSOL, AUTOBUILD], [DATA, SEQ] + AUTOSOL_OUT + AUTOBUILD_OUT),
  ("AutoSol then AutoBuild, resolution known",
   [XTRIAGE_2_3, AUTOSOL, AUTOBUILD],
   [DATA, SEQ] + AUTOSOL_OUT + AUTOBUILD_OUT),
  ("Phaser then AutoBuild",
   [XTRIAGE, PHASER, AUTOBUILD],
   [MODEL, DATA, SEQ] + PHASER_OUT + AUTOBUILD_OUT),
)


def test_a_good_r_free_before_refinement_does_not_end_the_session():
  """The reported failure: with an R-free at or below the acceptable
  value and no refinement run, STOP was the only choice."""
  print("Test: a_good_r_free_before_refinement_does_not_end_the_session")
  for directives in ({}, {"stop_conditions": {"max_refine_cycles": 1}}):
    for name, history, files in GOOD_BEFORE_REFINEMENT:
      tag = "%s, %s" % (name, directives)
      state = _state(history, files, directives)
      assert_in("phenix.refine", state["valid_programs"], tag)
      assert_not_in(STUCK, state["reason"], tag)
      assert_not_in(UPLOAD, state["reason"], tag)
  print("  PASSED")


def test_a_failed_refinement_does_not_count_as_one():
  """A refinement that failed has refined nothing: the R-free of the
  placement check still does not end the session."""
  print("Test: a_failed_refinement_does_not_count_as_one")
  state = _state([XTRIAGE, PLACEMENT_CHECK, REFINE_FAILED], [MODEL, DATA])
  assert_in("phenix.refine", state["valid_programs"])
  assert_not_in(STUCK, state["reason"])
  print("  PASSED")


def test_the_target_still_ends_refinement_after_a_refinement():
  """Kept as before: once a refinement has run, a good R-free takes
  phenix.refine off the list, and the validation comes next."""
  print("Test: the_target_still_ends_refinement_after_a_refinement")
  files = [MODEL, DATA] + REFINE_OUT
  state = _state([XTRIAGE, PLACEMENT_CHECK, REFINE], files)
  assert_not_in("phenix.refine", state["valid_programs"])
  assert_in("phenix.molprobity", state["valid_programs"])
  assert_in("STOP", state["valid_programs"])
  assert_not_in(STUCK, state["reason"])
  # after AutoBuild and one refinement
  state = _state([XTRIAGE, AUTOSOL, AUTOBUILD, REFINE],
    [DATA, SEQ] + AUTOSOL_OUT + AUTOBUILD_OUT + REFINE_OUT)
  assert_not_in("phenix.refine", state["valid_programs"])
  assert_in("phenix.molprobity", state["valid_programs"])
  # after the validation the workflow is complete
  state = _state([XTRIAGE, PLACEMENT_CHECK, REFINE, MOLPROBITY], files)
  assert_equal(state["valid_programs"], ["STOP"])
  assert_not_in(STUCK, state["reason"])
  # in the step "refine" itself (a ligand can still be fitted): the
  # refinement is off the list and the ligand fit is on it
  state = _state([XTRIAGE, PLACEMENT_CHECK, REFINE], files + [LIGAND])
  assert_in("phenix.ligandfit", state["valid_programs"])
  assert_not_in("phenix.refine", state["valid_programs"])
  assert_not_in(STUCK, state["reason"])
  # a limit on the number of refinements is kept too
  state = _state([XTRIAGE, PHASER, REFINE_POOR],
    [MODEL, DATA] + PHASER_OUT + REFINE_OUT,
    {"stop_conditions": {"max_refine_cycles": 1}})
  assert_not_in("phenix.refine", state["valid_programs"])
  print("  PASSED")


# A stop the user asked for, at the program it was asked after: the
# name, the experiment, the history, the files there are after it
REQUESTED_STOPS = (
  ("after Phaser", "xray", [XTRIAGE, PHASER],
   [MODEL, DATA, SEQ] + PHASER_OUT),
  ("after AutoSol", "xray", [XTRIAGE, AUTOSOL], [DATA, SEQ] + AUTOSOL_OUT),
  ("after the placement check", "xray", [XTRIAGE, PLACEMENT_CHECK],
   [MODEL, DATA]),
  ("after a refinement short of the target", "xray",
   [XTRIAGE, PHASER, REFINE_POOR], [MODEL, DATA] + PHASER_OUT + REFINE_OUT),
  # the step is "validate" here
  ("after a refinement that reaches the target", "xray",
   [XTRIAGE, PHASER, REFINE_GOOD], [MODEL, DATA] + PHASER_OUT + REFINE_OUT),
  ("after docking", "cryoem", [MTRIAGE, DOCK], [MODEL, MAP] + DOCK_OUT),
)


def test_a_stop_the_user_asked_for_is_not_called_stuck():
  """The reported text: stopping after MR as asked, the state read
  "STUCK: Have model, need initial refinement ... Upload a sequence"."""
  print("Test: a_stop_the_user_asked_for_is_not_called_stuck")
  for name, experiment_type, history, files in REQUESTED_STOPS:
    program = history[-1]["program"]
    state = _state(history, files, _stop_after(program), experiment_type)
    # kept as before: nothing but STOP is offered
    assert_equal(state["valid_programs"], ["STOP"], name)
    assert_not_in(STUCK, state["reason"], name)
    assert_not_in(UPLOAD, state["reason"], name)
    # the reason says what the stop is: the request, and its program
    assert_in("requested", state["reason"], name)
    assert_in(program, state["reason"], name)
    # ... and what it leaves undone
    assert_in("(not done: ", state["reason"], name)
  print("  PASSED")


def test_a_plan_hint_is_not_a_stop():
  """Kept as before: after_program without stop_after_requested is a
  plan's hint, and the workflow goes on."""
  print("Test: a_plan_hint_is_not_a_stop")
  state = _state([XTRIAGE, PHASER], [MODEL, DATA, SEQ] + PHASER_OUT,
    {"stop_conditions": {"after_program": "phenix.phaser"}})
  assert_in("phenix.refine", state["valid_programs"])
  assert_not_in("requested", state["reason"])
  # and where nothing can be offered, such a hint does not make the
  # stop a requested one
  state = _state([XTRIAGE], [DATA],
    {"stop_conditions": {"after_program": "phenix.xtriage"}})
  assert_equal(state["valid_programs"], ["STOP"])
  assert_true(state["reason"].startswith(STUCK + ": "), state["reason"])
  assert_not_in("requested", state["reason"])
  print("  PASSED")


def test_no_input_to_go_on_with_is_still_called_stuck():
  """Kept as before: data and neither model nor sequence.  So it is
  when the user asked for a stop after a program that has not run:
  that stop has not come, and the advice is what the user needs."""
  print("Test: no_input_to_go_on_with_is_still_called_stuck")
  for directives in (None, _stop_after("phenix.refine"),
                     _stop_after("phenix.ligandfit")):
    state = _state([XTRIAGE], [DATA], directives)
    assert_equal(state["valid_programs"], ["STOP"])
    assert_true(state["reason"].startswith(STUCK + ": "), state["reason"])
    assert_in(
      UPLOAD + "sequence (.fa) for AlphaFold or a model (.pdb) for MR",
      state["reason"])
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
