"""
Tests that a skipped autosol or molecular replacement is not read as
work done.

When the user skips a program (skip_programs), the workflow sets that
program's done flag so that it moves on past the step.  Three readers
took the flag as evidence of what the program would have produced:

  - With a model file and a prediction done, a skip of autosol said
    "the model is placed", as a skip of Phaser does: the workflow went
    straight to refinement.  A skip of autosol says nothing about
    where the model is.
  - After a refinement with a high R-free, a skip of Phaser (with
    autobuild skipped or done) was read as "MR ran, its solution is
    likely wrong": the run was sent back to obtain a model.
  - The reason given for not offering autobuild took a skipped autosol
    for phases, where the checks that offer and accept autobuild did
    not.  The three now ask one condition (phases_for_autobuild).

Kept as before: a skip of Phaser says that the structure is solved:
with a model file the model is placed, and autobuild is offered and
accepted after it, with or without a model file (the server cannot see
whether a client's data file holds phases); Phaser or autosol that has
run satisfies autobuild's check, skipped afterwards or not; MR that
ran, a high R-free and autobuild done or skipped still send the run
back to obtain a model.

No program is run.

Run with: python tests/tst_skip_is_not_work_done.py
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

from tests.tst_utils import assert_equal, assert_true

from tests.tst_utils import assert_in, assert_not_in, assert_false

# Imported here, not inside a try: a failed import must fail the test.
from agent.workflow_engine import WorkflowEngine
from agent.workflow_state import validate_program_choice
from knowledge.program_registration import get_program_done_flag_map

_XRAY = {"data_mtz": ["/fake/data.mtz"], "sequence": ["/fake/seq.fa"]}
_XRAY_MODEL = dict(_XRAY, model=["/fake/model.pdb"],
                   pdb=["/fake/model.pdb"])


def _offered(files, skip=(), after_program=None, **history):
  """(step, programs offered, whole state) for an X-ray history given
  as done flags, a skip list, and a program the user asked to reach."""
  info = dict.fromkeys(set(get_program_done_flag_map().values()), False)
  info.update(refine_count=0, rsr_count=0)
  info.update(history)
  directives = {}
  if skip:
    directives["workflow_preferences"] = {"skip_programs": list(skip)}
  if after_program:
    directives["stop_conditions"] = {"after_program": after_program}
  state = WorkflowEngine().get_workflow_state(
    "xray", dict(files), info, directives=directives)
  return state["state"], state["valid_programs"], state


def _accepted(state, program="phenix.autobuild"):
  """The check of a chosen program in this state, with the program
  put among those offered: (accepted, why not)."""
  state = dict(state)
  state["valid_programs"] = [program]
  return validate_program_choice(program, state)


def test_a_model_the_skip_places_still_allows_autobuild():
  """Kept as before: with a model file, a skip of Phaser takes the
  model as placed, and autobuild, which can rebuild from a model, is
  offered and accepted."""
  print("Test: a_model_the_skip_places_still_allows_autobuild")
  history = dict(xtriage_done=True, predict_done=True)
  step, programs, state = _offered(
    _XRAY_MODEL, ["phenix.phaser"], **history)
  assert_equal(step, "xray_refined")
  assert_equal(programs, ["phenix.refine", "phenix.autobuild"])
  assert_in("phaser_done", state["context"]["done_by_skip"])
  accepted, why = _accepted(state)
  assert_true(accepted, why)
  print("  PASSED")


def test_autobuild_after_a_skip_with_no_model():
  """With data and a sequence and no model, and autobuild asked for:
  after a skip of autosol it is not offered and a choice of it is
  refused, as with no skip, and the message does not call the skipped
  autosol done.  Kept as before: after a skip of Phaser it is offered
  and accepted."""
  print("Test: autobuild_after_a_skip_with_no_model")
  for skip in ((), ["phenix.autosol"]):
    state = _offered(_XRAY, skip, "phenix.autobuild", xtriage_done=True)[2]
    assert_not_in("phenix.autobuild", state["valid_programs"], str(skip))
    accepted, why = _accepted(state)
    assert_false(accepted, "skip=%s" % (skip,))
    assert_in("phased MTZ", why)
    assert_in("phaser_done=False, autosol_done=False", why)
  for skip in (["phenix.phaser"], ["phenix.phaser", "phenix.autosol"]):
    state = _offered(_XRAY, skip, "phenix.autobuild", xtriage_done=True)[2]
    assert_in("phenix.autobuild", state["valid_programs"], str(skip))
    accepted, why = _accepted(state)
    assert_true(accepted, "skip=%s: %s" % (skip, why))
  print("  PASSED")


def test_what_gives_autobuild_its_phases():
  """Phaser that has run satisfies autobuild's check, skipped
  afterwards or not: autobuild is offered and accepted.  The check
  itself, one flag at a time: MR that ran (Phaser or picard), a
  skipped Phaser and autosol that ran are accepted; a skipped autosol
  and a skipped picard are not."""
  print("Test: what_gives_autobuild_its_phases")
  for skip in ((), ["phenix.phaser"]):
    step, programs, state = _offered(_XRAY_MODEL, skip,
      xtriage_done=True, phaser_done=True)
    assert_in("phenix.autobuild", programs)
    assert_false("phaser_done" in state["context"]["done_by_skip"])
    accepted, why = _accepted(state)
    assert_true(accepted, why)
  for flag, by_skip, want in (
      ("phaser_done", [], True), ("phaser_done", ["phaser_done"], True),
      ("picard_done", [], True), ("picard_done", ["picard_done"], False),
      ("mr_done", [], True),
      ("autosol_done", [], True), ("autosol_done", ["autosol_done"], False),
      ("has_placed_model_from_history", [], True),
      ("xtriage_done", [], False)):
    state = {"experiment_type": "xray",
      "context": {flag: True, "done_by_skip": by_skip}}
    accepted, why = _accepted(state)
    assert_equal(accepted, want, "%s done_by_skip=%s" % (flag, by_skip))
  # a skip of Voyager picard that sets its done flag (picard is also
  # the program the user named, and the client can run it: "Do not
  # run phenix.voyager.picard"): autobuild is not offered or accepted,
  # as before
  from agent.workflow_state import detect_workflow_state
  state = detect_workflow_state(
    [{"program": "phenix.xtriage", "command": "phenix.xtriage d.mtz",
      "result": "SUCCESS: ok", "analysis": {"resolution": 2.0}}],
    ["d.mtz", "seq.fa"], files_local=False,
    directives={"workflow_preferences": {
      "skip_programs": ["phenix.voyager.picard"]},
      "program_settings": {"phenix.autobuild": {"nproc": 4}}},
    session_info={"experiment_type": "xray",
      "explicit_program": "phenix.voyager.picard",
      "client_capabilities": ["voyager_mr"]})
  assert_equal(state["context"]["done_by_skip"], ["picard_done"])
  assert_not_in("phenix.autobuild", state["valid_programs"])
  assert_false(_accepted(state)[0])
  print("  PASSED")


def test_the_reason_given_for_no_autobuild():
  """The reason the workflow gives for not offering autobuild: after a
  skipped autosol it is the one given with no skip (phases are
  needed), as the checks that offer and accept autobuild have it; none
  is given after Phaser has run, or after a skip of Phaser; it is
  given after a skip of Voyager picard."""
  print("Test: the_reason_given_for_no_autobuild")
  engine = WorkflowEngine()
  def reason(context):
    return engine.explain_unavailable_program(
      "xray", "phenix.autobuild", context) or ""
  history = dict(xtriage_done=True, predict_done=True)
  plain = reason(_offered(_XRAY_MODEL, **history)[2]["context"])
  assert_in("phased MTZ", plain)
  for files in (_XRAY_MODEL, _XRAY):
    skipped = _offered(files, ["phenix.autosol"], **history)[2]
    assert_equal(reason(skipped["context"]), plain, str(files))
    # ... and the three checks agree: not offered, not accepted
    assert_not_in("phenix.autobuild", skipped["valid_programs"])
    assert_false(_accepted(skipped)[0])
  for files, skip, done in ((_XRAY_MODEL, (), dict(phaser_done=True)),
                            (_XRAY_MODEL, ["phenix.phaser"], {}),
                            (_XRAY, ["phenix.phaser"], {})):
    state = _offered(files, skip, xtriage_done=True, **done)[2]
    assert_false("phased MTZ" in reason(state["context"]), str(skip))
    assert_true(_accepted(state)[0], str(skip))
  # each flag by itself, set by a run or by a skip
  for flag, by_skip, want in (
      ("phaser_done", [], False), ("phaser_done", ["phaser_done"], False),
      ("picard_done", [], False), ("picard_done", ["picard_done"], True),
      ("autosol_done", [], False), ("autosol_done", ["autosol_done"], True)):
    why = reason({flag: True, "done_by_skip": by_skip})
    assert_equal("phased MTZ" in why, want, "%s %s" % (flag, by_skip))
  print("  PASSED")


def test_autobuild_is_offered_after_a_refinement():
  """After a skip of Phaser and a refinement of the model, autobuild
  is offered as before: the refinement gives it a map."""
  print("Test: autobuild_is_offered_after_a_refinement")
  with_skip = _offered(_XRAY_MODEL, ["phenix.phaser"], xtriage_done=True,
    predict_done=True, refine_done=True, refine_count=1)[:2]
  without = _offered(_XRAY_MODEL, (), xtriage_done=True,
    predict_done=True, refine_done=True, refine_count=1)[:2]
  assert_equal(with_skip, without)
  assert_in("phenix.autobuild", with_skip[1])
  print("  PASSED")


def test_a_skipped_autosol_does_not_place_the_model():
  """With a model file, a skip of autosol changes nothing in what is
  offered; a skip of Phaser still says that the model is placed."""
  print("Test: a_skipped_autosol_does_not_place_the_model")
  for history in (dict(xtriage_done=True, predict_done=True),
                  dict(xtriage_done=True)):
    plain = _offered(_XRAY_MODEL, **history)
    skipped = _offered(_XRAY_MODEL, ["phenix.autosol"], **history)
    assert_equal(skipped[:2], plain[:2], str(history))
    assert_equal(skipped[2]["context"]["has_placed_model"],
                 plain[2]["context"]["has_placed_model"])
  history = dict(xtriage_done=True, predict_done=True)
  assert_true(_offered(_XRAY_MODEL, **history)[0] != "xray_refined")
  assert_equal(
    _offered(_XRAY_MODEL, ["phenix.phaser"], **history)[0], "xray_refined")
  assert_equal(_offered(_XRAY_MODEL, ["phenix.phaser", "phenix.autosol"],
    **history)[0], "xray_refined")
  print("  PASSED")


def test_a_skip_is_no_mr_solution_to_call_wrong():
  """After a refinement with a high R-free, MR that ran, with
  autobuild done or skipped, sends the run back to obtain a model
  ("solution likely wrong"), as before.  MR that was skipped does not:
  no program that obtains a model is offered.  (Seen live: "skip
  Phaser and autobuild", one refinement at R-free 0.515, and only
  phenix.predict_and_build and STOP were offered.)  With autobuild
  skipped or done and no MR run, the step is the validation, as before
  for a run with no skip of Phaser."""
  print("Test: a_skip_is_no_mr_solution_to_call_wrong")
  history = dict(xtriage_done=True, refine_done=True, refine_count=1,
                 last_r_free=0.5154, last_r_work=0.4861)
  wrong = "solution likely wrong"
  ran = _offered(_XRAY_MODEL, phaser_done=True, autobuild_done=True,
                 **history)[2]
  assert_in(wrong, ran["reason"])
  assert_equal(ran["step_info"]["step"], "obtain_model")
  # (Voyager picard is MR as Phaser is; each flag by itself, set by a
  # run or by a skip)
  from agent.workflow_engine import _mr_ran
  for flag in ("mr_done", "phaser_done", "picard_done"):
    assert_true(_mr_ran({flag: True}), flag)
  for flag in ("phaser_done", "picard_done"):
    assert_false(_mr_ran({flag: True, "done_by_skip": [flag]}), flag)
  assert_in(wrong, _offered(_XRAY_MODEL, picard_done=True,
                            autobuild_done=True, **history)[2]["reason"])
  # skipped after they ran: they ran
  ran = _offered(_XRAY_MODEL, ["phenix.phaser", "phenix.autobuild"],
                 phaser_done=True, autobuild_done=True, **history)[2]
  assert_in(wrong, ran["reason"])
  for skip in (["phenix.phaser", "phenix.autobuild"],
               ["phenix.autobuild", "phenix.phaser"]):
    skipped = _offered(_XRAY_MODEL, skip, **history)[2]
    assert_not_in(wrong, skipped["reason"], str(skip))
    assert_equal(skipped["step_info"]["step"], "validate", str(skip))
    assert_not_in("phenix.predict_and_build", skipped["valid_programs"],
                  str(skip))
    assert_in("phenix.molprobity", skipped["valid_programs"], str(skip))
  # MR ran, autobuild skipped: the call stands, as before
  ran = _offered(_XRAY_MODEL, ["phenix.autobuild"], phaser_done=True,
                 **history)[2]
  assert_in(wrong, ran["reason"])
  assert_equal(ran["step_info"]["step"], "obtain_model")
  # MR skipped, autobuild ran: no call
  skipped = _offered(_XRAY_MODEL, ["phenix.phaser"], autobuild_done=True,
                     **history)[2]
  assert_not_in(wrong, skipped["reason"])
  assert_equal(skipped["step_info"]["step"], "validate")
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
