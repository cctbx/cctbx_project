"""The twin law that the agent adds to phenix.refine without being asked.

One decision (twin_assessment in agent/workflow_engine.py) says whether
an analysis of the data finds twinning: the twin fraction is above the
threshold of workflows.yaml and the analysis does not conclude "no
twinning suspected".  The latest successful run that assesses twinning
decides, and the current analysis decides before the history.

The commands here are built by the real perceive / plan / build path
(detect_workflow_state, graph_nodes.plan, graph_nodes.build) with the
rules-only selector, from made-up xtriage results.  No program and no
language model is run.
"""
from __future__ import absolute_import, division, print_function

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import graph_nodes
from libtbx.langchain.agent import workflow_engine as we
from libtbx.langchain.agent import workflow_state as ws
from libtbx.langchain.agent.api_client import build_request_v2

FILES = ["data.mtz", "PHASER.1.pdb", "seq.fa"]
LAW = "h,-h-k,-l"
OTHER_LAW = "-h,-k,l"
FLAG = "xray_data.twin_law="


def _xtriage(fraction, negative=False, result="SUCCESS: done", law=LAW,
             data="data.mtz"):
  analysis = {"resolution": 2.0}
  if law is not None:
    analysis["twin_law"] = law
  if fraction is not None:
    analysis["twin_fraction"] = fraction
  if negative:
    analysis["no_twinning_suspected"] = True
  return {"program": "phenix.xtriage",
          "command": "phenix.xtriage %s" % data,
          "result": result, "analysis": analysis}


def _refine(result="SUCCESS: done", analysis=None):
  return {"program": "phenix.refine",
          "command": "phenix.refine PHASER.1.pdb data.mtz",
          "result": result,
          "analysis": analysis if analysis is not None
                      else {"r_free": 0.31, "r_work": 0.27}}


def _command(history, current, strategy=None):
  """The phenix.refine command the rules-only path builds, and the
  workflow context it was built from."""
  sent = build_request_v2(
    files=FILES, cycle_number=len(history) + 1, history=history)["history"]
  directives = {"workflow_preferences": {"model_is_placed": True},
                "stop_conditions": {"after_program": "phenix.refine"}}
  if strategy:
    directives["program_settings"] = {"phenix.refine": dict(strategy)}
  wf = ws.detect_workflow_state(
    sent, FILES, analysis=current, directives=directives,
    files_local=False)
  state = dict(
    workflow_state=wf, history=sent, cycle_number=len(history) + 1,
    available_files=FILES, categorized_files=wf["categorized_files"],
    directives=directives, session_resolution=2.0, files_local=False,
    maximum_automation=True, use_rules_only=True,
    user_advice="Refine the model", log_analysis=current,
    attempt_number=0, previous_attempts=[], bad_inject_params={},
    session_info={"experiment_type": "xray"}, max_cycles=20)
  command = graph_nodes.build(graph_nodes.plan(state))["command"]
  assert_equal(command.split()[0], "phenix.refine", command)
  return command, wf["context"]


def _laws(command):
  return [w[len(FLAG):] for w in command.split() if w.startswith(FLAG)]


def _check(history, current, law, tag):
  command, context = _command(history, current)
  assert_equal(_laws(command), [law] if law else [], "%s: %s"
               % (tag, command))
  assert_equal(context["twin_law"], law, tag)
  assert_equal(context["has_twinning"], bool(law), tag)
  return command, context


def test_the_one_decision():
  """twin_assessment: None where the analysis says nothing about
  twinning; a law only above the threshold and without a negative
  conclusion."""
  print("Test: the_one_decision")
  t = we.twinning_threshold()
  assert_equal(t, 0.20)
  for analysis in (None, {}, "text", {"resolution": 2.0},
                   {"twin_law": LAW}, {"twin_fraction": None},
                   {"twin_fraction": "n/a", "twin_law": LAW},
                   {"no_twinning_suspected": False}):
    assert_equal(we.twin_assessment(analysis), None, repr(analysis))
  yes = {"has_twinning": True, "twin_law": LAW, "twin_fraction": 0.29}
  assert_equal(we.twin_assessment(
    {"twin_law": LAW, "twin_fraction": 0.29}), yes)
  # the values as text, as they are after transport
  assert_equal(we.twin_assessment(
    {"twin_law": LAW, "twin_fraction": "0.29"}), yes)
  assert_equal(we.twin_assessment(
    {"twin_law": LAW, "twin_fraction": 0.29,
     "no_twinning_suspected": False}), yes)
  for fraction in (0.0, 0.10, t, "0.2"):
    assert_equal(we.twin_assessment(
      {"twin_law": LAW, "twin_fraction": fraction}),
      {"has_twinning": False, "twin_law": None,
       "twin_fraction": float(fraction)}, repr(fraction))
  assert_equal(we.twin_assessment(
    {"twin_law": LAW, "twin_fraction": t + 0.001})["twin_law"], LAW)
  for fraction in (0.10, 0.29, 0.45):
    assert_equal(we.twin_assessment(
      {"twin_law": LAW, "twin_fraction": fraction,
       "no_twinning_suspected": True}),
      {"has_twinning": False, "twin_law": None,
       "twin_fraction": fraction}, repr(fraction))
  assert_equal(we.twin_assessment({"no_twinning_suspected": True}),
               {"has_twinning": False, "twin_law": None,
                "twin_fraction": None})
  # values that are no measurement are no fraction: nothing is
  # assessed, and nothing raises
  for odd in (10 ** 400, float("nan"), float("inf"), float("-inf"),
              True, False, "nan", "inf", [0.29], {"a": 1}):
    assert_equal(we.twin_assessment(
      {"twin_law": LAW, "twin_fraction": odd}), None, repr(odd))
    assert_equal(we.twin_assessment(
      {"twin_law": LAW, "twin_fraction": odd,
       "no_twinning_suspected": True}),
      {"has_twinning": False, "twin_law": None, "twin_fraction": None},
      repr(odd))
  # the conclusion as text
  for text, negative in (("False", False), ("false", False), ("no", False),
                         ("0", False), ("", False), ("True", True),
                         ("yes", True), (" true ", True), ("1", True)):
    assert_equal(we.twin_assessment(
      {"twin_law": LAW, "twin_fraction": 0.29,
       "no_twinning_suspected": text})["has_twinning"], not negative,
      repr(text))
  # twinned, but the analysis names no operator: no law to give
  assert_equal(we.twin_assessment({"twin_fraction": 0.29}),
               {"has_twinning": True, "twin_law": None,
                "twin_fraction": 0.29})
  print("  PASSED")


def test_the_threshold_is_the_one_of_workflows_yaml():
  """twinning_threshold reads shared.twinning_threshold; the default is
  used only where the YAML has none."""
  print("Test: the_threshold_is_the_one_of_workflows_yaml")
  from libtbx.langchain.knowledge.yaml_loader import load_workflows
  assert_equal(load_workflows()["shared"]["twinning_threshold"], 0.20)
  kept = we.load_workflows
  try:
    we.load_workflows = lambda: {"shared": {"twinning_threshold": 0.35}}
    assert_equal(we.twinning_threshold(), 0.35)
    assert_equal(we.twin_assessment(
      {"twin_law": LAW, "twin_fraction": 0.29})["has_twinning"], False)
    assert_equal(we.twin_assessment(
      {"twin_law": LAW, "twin_fraction": 0.36})["twin_law"], LAW)
    for missing in ({}, {"shared": {}}, None,
                    {"shared": {"twinning_threshold": float("nan")}},
                    {"shared": {"twinning_threshold": "high"}},
                    {"shared": {"twinning_threshold": True}}):
      we.load_workflows = lambda m=missing: m
      assert_equal(we.twinning_threshold(), 0.20, repr(missing))
  finally:
    we.load_workflows = kept
  assert_equal(we.twinning_threshold(), 0.20)
  print("  PASSED")


def test_the_commands_follow_the_threshold_of_the_yaml():
  """The history and the current analysis are both held to the
  threshold that is read, not to a number of their own."""
  print("Test: the_commands_follow_the_threshold_of_the_yaml")
  from libtbx.langchain.knowledge.yaml_loader import load_workflows
  real = load_workflows()
  kept = we.load_workflows
  try:
    for threshold, law_of_029, law_of_010 in ((0.35, None, None),
                                              (0.05, LAW, LAW)):
      shared = dict(real["shared"], twinning_threshold=threshold)
      we.load_workflows = lambda s=shared: dict(real, shared=s)
      for fraction, law in ((0.29, law_of_029), (0.10, law_of_010)):
        entry = _xtriage(fraction)
        tag = "threshold %s, fraction %s" % (threshold, fraction)
        _check([entry], {}, law, tag + ", history alone")
        bare = dict(entry, analysis={"resolution": 2.0})
        _check([bare], entry["analysis"], law, tag + ", current alone")
  finally:
    we.load_workflows = kept
  _check([_xtriage(0.29)], {}, LAW, "the threshold of the YAML again")
  print("  PASSED")


def test_the_fraction_of_the_context():
  """The context's twin_fraction: the current analysis's if it
  assesses twinning (also when it finds none), else the history's,
  which keeps a fraction only with a law."""
  print("Test: the_fraction_of_the_context")
  yes, low = _xtriage(0.29), _xtriage(0.10)
  for history, current, fraction in (
      ([yes], {}, 0.29),
      ([yes], yes["analysis"], 0.29),
      ([low], {}, None),
      ([low], low["analysis"], 0.10),
      ([yes], low["analysis"], 0.10),
      ([low], dict(yes["analysis"], twin_fraction="0.31"), 0.31),
      ([yes, _refine()], {"r_free": 0.3}, 0.29),
      ([], {}, None)):
    command, context = _command(history, current)
    assert_equal(context["twin_fraction"], fraction,
                 "%r %r" % (history, current))
    assert_true(fraction is None or isinstance(
      context["twin_fraction"], float))
  print("  PASSED")


def test_twinned_data_get_the_law():
  """Positive controls: history alone, current analysis alone, both."""
  print("Test: twinned_data_get_the_law")
  high = _xtriage(0.29)
  _check([high], {}, LAW, "history alone")
  _check([high], high["analysis"], LAW, "history and current")
  bare = dict(high, analysis={"resolution": 2.0})
  _check([bare], high["analysis"], LAW, "current alone")
  # a later run that says nothing about twinning leaves the law
  _check([high, _refine()], {"r_free": 0.31}, LAW, "then a refinement")
  print("  PASSED")


def test_the_current_analysis_is_held_to_the_same_rule():
  """The current analysis gave its operator to the command whatever
  its fraction and conclusion were."""
  print("Test: the_current_analysis_is_held_to_the_same_rule")
  for fraction, negative in ((0.10, False), (0.29, True), (0.10, True),
                             (0.20, False)):
    entry = _xtriage(fraction, negative)
    tag = "fraction %s, negative %s" % (fraction, negative)
    _check([entry], {}, None, tag + ", history alone")
    _check([entry], entry["analysis"], None, tag + ", current too")
    bare = dict(entry, analysis={"resolution": 2.0})
    _check([bare], entry["analysis"], None, tag + ", current alone")
  print("  PASSED")


def test_a_failed_analysis_decides_nothing():
  """An xtriage that failed does not give a law, and does not take one
  away."""
  print("Test: a_failed_analysis_decides_nothing")
  # (a value that cannot be read at all, in a failed run, is not
  # looked at)
  ws._analyze_history([dict(_xtriage(10 ** 400, result="FAILED: x"))])
  for result in ("FAILED: analysis aborted", "Sorry: bad input"):
    failed = _xtriage(0.29, result=result)
    _check([failed], {}, None, result)
    _check([failed, _xtriage(0.10, True)], {}, None, result + ", then no")
    _check([_xtriage(0.29), _xtriage(0.10, True, result=result)], {},
           LAW, "a good yes, then %s" % result)
  print("  PASSED")


def test_the_latest_assessment_decides():
  """A later successful assessment replaces an earlier one, either
  way; in the current analysis too."""
  print("Test: the_latest_assessment_decides")
  yes, no, low = _xtriage(0.29), _xtriage(0.10, True), _xtriage(0.10)
  _check([yes, no], {}, None, "yes then no")
  _check([yes, low], {}, None, "yes then a low fraction")
  _check([yes, _xtriage(0.29, True)], {}, None, "yes then a conclusion")
  _check([no, yes], {}, LAW, "no then yes")
  _check([yes, _xtriage(0.33, law=OTHER_LAW)], {}, OTHER_LAW,
         "yes then another operator")
  _check([yes], no["analysis"], None, "yes in history, no now")
  _check([no], yes["analysis"], LAW, "no in history, yes now")
  _check([yes, no, _refine()], {"r_free": 0.3}, None,
         "yes, no, then a refinement")
  # an assessment that is the conclusion alone (no law, no fraction)
  only_no = _xtriage(None, True, law=None)
  _check([yes, only_no], {}, None, "yes then the conclusion alone")
  _check([yes], only_no["analysis"], None, "the conclusion alone now")
  _check([only_no, yes], {}, LAW, "the conclusion alone, then yes")
  info = ws._analyze_history([yes, only_no])
  assert_equal((info["has_twinning"], info["twin_law"],
                info["twin_fraction"]), (False, None, None))
  info = ws._analyze_history([yes, no])
  assert_equal((info["has_twinning"], info["twin_law"],
                info["twin_fraction"]), (False, None, None))
  info = ws._analyze_history([no, yes])
  assert_equal((info["has_twinning"], info["twin_law"],
                info["twin_fraction"]), (True, LAW, 0.29))
  print("  PASSED")


def test_a_law_that_is_asked_for_is_kept():
  """A twin law in the settings for phenix.refine (the user's, or the
  language model's) is not this decision's: it is in the command with
  untwinned data too."""
  print("Test: a_law_that_is_asked_for_is_kept")
  for history, current in (([], {}),
                           ([_refine()], {"r_free": 0.3}),
                           ([_xtriage(0.10, True)], {}),
                           ([_xtriage(0.10, True)],
                            _xtriage(0.10, True)["analysis"]),
                           ([_xtriage(0.29)], {})):
    command, context = _command(history, current,
                                strategy={"twin_law": OTHER_LAW})
    assert_equal(_laws(command), [OTHER_LAW], command)
  print("  PASSED")


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
