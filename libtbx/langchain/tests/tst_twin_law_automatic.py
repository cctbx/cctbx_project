"""The twin law that the agent adds to phenix.refine without being asked.

One decision (twin_assessment in agent/workflow_engine.py) says whether
an analysis of the data finds twinning: the twin fraction is above the
threshold of workflows.yaml and the analysis does not conclude "no
twinning suspected".  The latest successful run that assesses twinning
decides, and the current analysis decides before the history, unless
it is the analysis of the log of a run that failed (the history's last
entry, when the client or the log itself names its program).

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


def _command(history, current, strategy=None, log_program=None):
  """The phenix.refine command the rules-only path builds, and the
  workflow context it was built from.  log_program: the program the
  client says the current log is of (session_info["log_program"])."""
  sent = build_request_v2(
    files=FILES, cycle_number=len(history) + 1, history=history)["history"]
  directives = {"workflow_preferences": {"model_is_placed": True},
                "stop_conditions": {"after_program": "phenix.refine"}}
  if strategy:
    directives["program_settings"] = {"phenix.refine": dict(strategy)}
  session_info = {"experiment_type": "xray"}
  if log_program:
    session_info["log_program"] = log_program
  wf = ws.detect_workflow_state(
    sent, FILES, analysis=current, directives=directives,
    session_info=session_info, files_local=False)
  state = dict(
    workflow_state=wf, history=sent, cycle_number=len(history) + 1,
    available_files=FILES, categorized_files=wf["categorized_files"],
    directives=directives, session_resolution=2.0, files_local=False,
    maximum_automation=True, use_rules_only=True,
    user_advice="Refine the model", log_analysis=current,
    attempt_number=0, previous_attempts=[], bad_inject_params={},
    session_info=session_info, max_cycles=20)
  command = graph_nodes.build(graph_nodes.plan(state))["command"]
  assert_equal(command.split()[0], "phenix.refine", command)
  return command, wf["context"]


def _laws(command):
  return [w[len(FLAG):] for w in command.split() if w.startswith(FLAG)]


def _check(history, current, law, tag, log_program=None):
  command, context = _command(history, current, log_program=log_program)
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


def test_a_failure_given_in_the_status_decides_nothing():
  """A failed entry can have no result text and say so in its status
  (_run_failed).  It is a failed run all the same: it gives no law,
  takes none away, and is the failed last run.

  The history is given to _analyze_history directly: the request the
  client sends (build_request_v2) carries no status, so such an entry
  reaches the analysis only from a caller that keeps the status."""
  print("Test: a_failure_given_in_the_status_decides_nothing")
  def twinning(history):
    info = ws._analyze_history(history)
    return info["has_twinning"], info["twin_law"], info["last_run"]["failed"]
  good = _xtriage(0.29)
  for status in ("FAILED", "failed: no output", "ERROR"):
    no = dict(_xtriage(0.10, True), result="", status=status)
    yes = dict(_xtriage(0.29), result="", status=status)
    assert_equal(twinning([good, no]), (True, LAW, True), status)
    assert_equal(twinning([yes]), (False, None, True), status)
  # the result text, where there is one, decides alone (as before)
  worked = dict(_xtriage(0.10, True), status="FAILED")
  assert_equal(twinning([good, worked]), (False, None, False))
  # no result text and a status of success, or neither: a run that
  # worked (as before)
  for extra in ({"status": "SUCCESS"}, {"status": "success: done"}, {}):
    quiet = dict(_xtriage(0.10, True), result="", **extra)
    assert_equal(twinning([good, quiet]), (False, None, False), repr(extra))
  sent = build_request_v2(
    files=FILES, cycle_number=2,
    history=[dict(good, status="FAILED")])["history"]
  assert_equal("status" in sent[0], False)
  print("  PASSED")


XTRIAGE = "phenix.xtriage"
FAILURES = ("FAILED: analysis aborted", "Sorry: bad input")


def test_the_log_of_a_failed_run_decides_nothing():
  """The current analysis is of the log of the history's last entry.
  If that run failed, what its partial log says about twinning does
  not add a law and does not take one away: the latest successful
  assessment stands.  The client names the program of the log
  (session_info["log_program"]); without that, the name the log
  parser gave the analysis is used."""
  print("Test: the_log_of_a_failed_run_decides_nothing")
  yes, no = _xtriage(0.29), _xtriage(0.10, True)
  for result in FAILURES:
    for named_by in ("client", "parser"):
      def check(history, current, law, tag, program=XTRIAGE):
        tag = "%s, %s, named by the %s" % (tag, result, named_by)
        if named_by == "client":
          return _check(history, current, law, tag, log_program=program)
        return _check(history, dict(current, program=program), law, tag)
      # no twinning before; the failed run's log has a law
      check([no, dict(yes, result=result)], yes["analysis"], None,
            "a good no, then a failed yes")
      # twinning before; the failed run's log finds none
      check([yes, dict(no, result=result)], no["analysis"], LAW,
            "a good yes, then a failed no")
      # nothing before
      check([dict(yes, result=result)], yes["analysis"], None,
            "a failed yes alone")
      # the context is the history's, not the failed log's
      command, context = check(
        [yes, dict(_xtriage(0.45, law=OTHER_LAW), result=result)],
        _xtriage(0.45, law=OTHER_LAW)["analysis"], LAW,
        "a good yes, then a failed other law")
      assert_equal(context["twin_fraction"], 0.29)
      # the failed run is of any program: a refinement that failed,
      # with a log that speaks against twinning, takes no law away
      check([yes, _refine(result=result, analysis={})], no["analysis"],
            LAW, "a good yes, then a failed refinement", "phenix.refine")
      check([no, _refine(result=result, analysis={})], yes["analysis"],
            None, "a good no, then a failed refinement", "phenix.refine")
      # only the twinning of the failed run's log is put aside: its
      # resolution is read as before
      for current, law in ((yes, None), (no, LAW)):
        history = [no if law is None else yes,
                   dict(current, result=result)]
        command, context = check(
          history, dict(current["analysis"], resolution=1.37), law,
          "the resolution of a failed run's log")
        command, before = _check(
          [history[0]], dict(current["analysis"], resolution=1.37),
          None if current is no else LAW, "the same log, no failed run")
        assert_equal(context["resolution"], 1.37)
        assert_equal(context["resolution"], before["resolution"])
  print("  PASSED")


def test_the_log_of_a_run_that_worked_decides_as_before():
  """Controls for the test above: with the last run successful the
  current analysis decides, both ways, however the log is named; and
  a current analysis that is not of the failed last run is not put
  aside because that run failed."""
  print("Test: the_log_of_a_run_that_worked_decides_as_before")
  yes, no = _xtriage(0.29), _xtriage(0.10, True)
  for log_program in (XTRIAGE, None):
    for label in (XTRIAGE, None):
      def current(entry):
        analysis = dict(entry["analysis"])
        if label:
          analysis["program"] = label
        return analysis
      tag = "client %s, parser %s" % (log_program, label)
      _check([no, yes], current(yes), LAW, "no then yes, " + tag,
             log_program=log_program)
      _check([yes, no], current(no), None, "yes then no, " + tag,
             log_program=log_program)
      _check([yes], current(no), None, "yes, no now, " + tag,
             log_program=log_program)
      _check([no], current(yes), LAW, "no, yes now, " + tag,
             log_program=log_program)
  for result in FAILURES:
    failed_refine = _refine(result=result, analysis={})
    # the last run failed, but the log is another program's (the
    # parser's label; the client names none when it cannot confirm)
    _check([no, failed_refine], dict(yes["analysis"], program=XTRIAGE),
           LAW, "a failed refinement, an xtriage log: " + result)
    _check([yes, failed_refine], dict(no["analysis"], program=XTRIAGE),
           None, "a failed refinement, an xtriage log saying no")
    # ... and a log that nothing names is read as before
    _check([no, dict(yes, result=result)], yes["analysis"], LAW,
           "a log nothing names: " + result)
    # the name is compared whatever its case and blanks
    _check([no, dict(yes, result=result)],
           dict(yes["analysis"], program=" Phenix.Xtriage "), None,
           "the name in another case")
  # the client's name goes before the parser's label (content
  # matching can be wrong): with the failed xtriage named by the
  # client the log is its log whatever the label says, and with
  # another program named by the client it is not
  failed = dict(yes, result=FAILURES[0])
  _check([no, failed], dict(yes["analysis"], program="phenix.refine"),
         None, "client xtriage, label refine", log_program=XTRIAGE)
  _check([no, failed], dict(yes["analysis"], program=XTRIAGE),
         LAW, "client refine, label xtriage", log_program="phenix.refine")
  # the decision itself, with names in another case and with blanks
  history_info = ws._analyze_history(
    [no, dict(failed, program=" Phenix.Xtriage ")])
  assert_equal(history_info["last_run"],
               {"program": XTRIAGE, "failed": True})
  for info, analysis, expected in (
      ({"log_program": XTRIAGE}, {}, True),
      ({"log_program": " PHENIX.xtriage"}, None, True),
      ({}, {"program": "Phenix.Xtriage"}, True),
      ({"log_program": None}, {"program": XTRIAGE}, True),
      ({"log_program": ""}, {"program": XTRIAGE}, True),
      (None, {"program": XTRIAGE}, True),
      ({"log_program": "phenix.refine"}, {"program": XTRIAGE}, False),
      ({}, {"program": "phenix.refine"}, False),
      ({}, {}, False), ({}, None, False), (None, None, False),
      ({"log_program": 7}, {"program": 7}, False),
      ({}, {"program": "  "}, False)):
    assert_equal(we.log_is_of_a_failed_run(analysis, history_info, info),
                 expected, "%r %r" % (info, analysis))
  for other in (None, {}, {"last_run": None}, {"last_run": "x"},
                ws._analyze_history([no, yes])):
    assert_equal(we.log_is_of_a_failed_run(
      {"program": XTRIAGE}, other, {"log_program": XTRIAGE}), False,
      repr(other)[:60])
  # entries that are no run: the last one decides nothing
  for last in ("a line of text", None, {"result": "FAILED: x"},
               {"program": "", "result": "FAILED: x"}):
    info = ws._analyze_history([no, last])
    assert_equal(info.get("last_run"), None, repr(last))
  info = ws._analyze_history([no, dict(yes, result=FAILURES[0])])
  assert_equal(info["last_run"], {"program": XTRIAGE, "failed": True})
  info = ws._analyze_history([no, yes])
  assert_equal(info["last_run"], {"program": XTRIAGE, "failed": False})
  assert_equal(ws._analyze_history([]).get("last_run"), None)
  print("  PASSED")


def test_the_two_names_are_compared_as_names_of_known_programs():
  """The failed last run and the current log are of one program if
  both names are names of the same program the agent knows: with or
  without the "phenix." prefix, in any case (the history reader takes
  "xtriage" for an Xtriage run too).  A word an entry holds where the
  program is not known ("unknown", "N/A") names no program, and two
  such words are not one program."""
  print("Test: the_two_names_are_compared_as_names_of_known_programs")
  yes, no = _xtriage(0.29), _xtriage(0.10, True)
  failed = FAILURES[0]
  # the decision itself
  for entry_name, log_name, expected in (
      ("xtriage", XTRIAGE, True), (XTRIAGE, "xtriage", True),
      ("xtriage", "xtriage", True), (" Xtriage ", "PHENIX.xtriage", True),
      ("refine", "phenix.refine", True),
      ("refine", "xtriage", False), ("phenix.refine", "xtriage", False),
      ("xtriage", "phenix.refine", False),
      # no program is named
      ("unknown", "unknown", False), ("N/A", "N/A", False),
      ("none", "none", False), ("unknown", XTRIAGE, False),
      (XTRIAGE, "unknown", False),
      # the same word twice, but no program the agent knows
      ("phenix.no_such_program", "phenix.no_such_program", False)):
    history_info = ws._analyze_history([no, dict(yes, program=entry_name,
                                                 result=failed)])
    for info, analysis in (({"log_program": log_name}, {}),
                           ({}, {"program": log_name})):
      assert_equal(
        we.log_is_of_a_failed_run(analysis, history_info, info), expected,
        "%r %r %r" % (entry_name, info, analysis))
  # the client's name comes first: the parser's label is read only
  # where the client sent none, not where the client's name is of
  # another program or of none
  history_info = ws._analyze_history([no, dict(yes, result=failed)])
  for log_program, expected in (
      ("phenix.refine", False), ("unknown", False), ("N/A", False),
      # (blanks are a name the client sent, and no program)
      (" ", False),
      ("", True), (None, True), (XTRIAGE, True), ("xtriage", True)):
    assert_equal(
      we.log_is_of_a_failed_run({"program": XTRIAGE}, history_info,
                                {"log_program": log_program}),
      expected, repr(log_program))
  assert_equal(we.log_is_of_a_failed_run(
    {"program": "phenix.refine"}, history_info,
    {"log_program": XTRIAGE}), True)
  # the whole way to the command, both ways round, by client and parser
  for entry_name, log_name in (("xtriage", XTRIAGE), (XTRIAGE, "xtriage"),
                               ("xtriage", "Xtriage")):
    for named_by in ("client", "parser"):
      def check(history, current, law, tag):
        tag = "%s (%s / %s, by the %s)" % (tag, entry_name, log_name,
                                           named_by)
        if named_by == "client":
          return _check(history, current, law, tag, log_program=log_name)
        return _check(history, dict(current, program=log_name), law, tag)
      check([no, dict(yes, program=entry_name, result=failed)],
            yes["analysis"], None, "a good no, then a failed yes")
      check([yes, dict(no, program=entry_name, result=failed)],
            no["analysis"], LAW, "a good yes, then a failed no")
  # controls: another program's failed run does not put the log aside,
  # however the two are written; and two placeholders are no program
  for entry_name, log_name in (("refine", "xtriage"),
                               ("phenix.refine", XTRIAGE),
                               ("unknown", "unknown")):
    last = dict(_refine(result=failed, analysis={}), program=entry_name)
    _check([no, last], yes["analysis"], LAW,
           "a failed %s, a log of %s" % (entry_name, log_name),
           log_program=log_name)
    _check([yes, last], no["analysis"], None,
           "a failed %s, a log of %s saying no" % (entry_name, log_name),
           log_program=log_name)
  print("  PASSED")


def test_the_name_of_a_known_program():
  """workflow_engine.known_program: the name under which the agent
  knows a program (a key of programs.yaml): the name in any case as
  it stands, or with "phenix." put before it; None for anything
  else."""
  print("Test: the_name_of_a_known_program")
  for name, known in (
      ("phenix.xtriage", XTRIAGE), ("xtriage", XTRIAGE),
      (" Xtriage ", XTRIAGE), ("PHENIX.XTRIAGE", XTRIAGE),
      ("\tphenix.xtriage\n", XTRIAGE),
      ("refine", "phenix.refine"), ("phenix.refine", "phenix.refine"),
      ("unknown", None), ("Unknown", None), ("N/A", None), ("none", None),
      ("null", None), ("", None), ("  ", None), (None, None), (7, None),
      (["phenix.xtriage"], None),
      ("phenix.", None), ("phenix.no_such_program", None),
      ("no_such_program", None), ("phenix.phenix.xtriage", None),
      ("phenix xtriage", None), ("xtriage data.mtz", None),
      ("xtriag", None), ("phenix.xtriage2", None)):
    assert_equal(we.known_program(name), known, repr(name))
  # every program of programs.yaml is known under its own name
  from libtbx.langchain.knowledge.yaml_loader import get_all_programs
  names = list(get_all_programs())
  assert_true(len(names) > 20)
  for name in names:
    assert_equal(we.known_program(name), name)
    assert_equal(we.known_program(" %s " % name.upper()), name)
    if name.startswith("phenix."):
      assert_equal(we.known_program(name[len("phenix."):]), name)
  print("  PASSED")


def test_the_real_perceive_step_names_the_log():
  """Through graph_nodes.perceive, which gives the analysis the
  client's program name: a failed xtriage as the last run, with its
  partial log as the current one."""
  print("Test: the_real_perceive_step_names_the_log")
  import sys
  yes, no = _xtriage(0.29), _xtriage(0.10, True)
  directives = {"workflow_preferences": {"model_is_placed": True},
                "stop_conditions": {"after_program": "phenix.refine"}}
  kept = graph_nodes._fallback_extract_metrics
  missing = object()
  kept_module = sys.modules.get("phenix.phenix_ai.log_parsers", missing)

  def laws(history, current, log_program):
    sent = build_request_v2(
      files=FILES, cycle_number=len(history) + 1,
      history=history)["history"]
    info = {"experiment_type": "xray"}
    if log_program:
      info["log_program"] = log_program
    state = dict(
      available_files=FILES, history=sent, cycle_number=len(sent) + 1,
      session_info=info, user_advice="Refine the model",
      directives=directives, log_text="a made-up xtriage log",
      max_cycles=20, attempt_number=0, previous_attempts=[],
      bad_inject_params={}, files_local=False, session_resolution=2.0,
      abort_on_red_flags=False, abort_on_warnings=False,
      use_rules_only=True, provider="google")
    graph_nodes._fallback_extract_metrics = lambda text: dict(current)
    out = graph_nodes.build(graph_nodes.plan(graph_nodes.perceive(state)))
    command = out.get("command") or ""
    assert_equal(command.split()[0], "phenix.refine", command)
    return _laws(command)

  try:
    # (the client's log parser is put aside, so that the made-up
    # analysis is the one perceive reads on any machine)
    sys.modules["phenix.phenix_ai.log_parsers"] = None
    failed = FAILURES[0]
    assert_equal(laws([no, dict(yes, result=failed)],
                      yes["analysis"], XTRIAGE), [])
    assert_equal(laws([yes, dict(no, result=failed)],
                      no["analysis"], XTRIAGE), [LAW])
    # the controls: the same with the last run successful
    assert_equal(laws([no, yes], yes["analysis"], XTRIAGE), [LAW])
    assert_equal(laws([yes, no], no["analysis"], XTRIAGE), [])
  finally:
    graph_nodes._fallback_extract_metrics = kept
    if kept_module is missing:
      sys.modules.pop("phenix.phenix_ai.log_parsers", None)
    else:
      sys.modules["phenix.phenix_ai.log_parsers"] = kept_module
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
