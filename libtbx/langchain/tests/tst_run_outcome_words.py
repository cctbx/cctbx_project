"""A command that the client ignored is not a run that worked.

The client has three status words for a cycle: "SUCCESS: ...", "FAILED:
..." and "IGNORED: ...".  It writes IGNORED for a command that failed
on its input (an unknown parameter, a missing file) or that it did not
start at all, and handles that cycle as a failed one.  The server read
an entry with that result as a successful run of its program: an
ignored refinement counted as a refinement, met a stop after
phenix.refine and set the done flags.  It now reads the status (the
first word of the result, alone on its line or with a colon) as a
failure (workflow_state._is_failed_result).

No other word is read as a status: the client writes none.  A result
that begins with "TIMEOUT", "CANCELLED", "KILLED", "ABORTED",
"SKIPPED" or "ERROR" is read as before.

One place passes an ignored command over: where the client's R-free
facts are put aside after a refinement that failed on its flags
(graph_nodes._rfree_map_for_builder).  The message of an ignored
command is no finding on the data file that is refined next.

An analysis of the data that the client ignored sets no done flag,
and its step is passed all the same.

Synthetic histories; no program is run.
"""

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import workflow_state
from libtbx.langchain.agent.workflow_state import (
  _analyze_history, _is_failed_result, detect_workflow_state)

REFINE = "phenix.refine"
FILES = ["data.mtz", "PHASER.1.pdb", "seq.fa"]
# the results the client writes for a command it ignored: the status
# alone on its line, or with a colon after it
IGNORED = (
  "IGNORED: Unrecognized PHIL parameter: foo=1",
  "IGNORED: divergence-detected missing file (model.pdb)",
  "IGNORED: file not found: model.pdb",
  "IGNORED", "IGNORED:", "Ignored: bad input", "ignored : bad input",
  "  IGNORED: bad input", "IGNORED\nbad input", "IGNORED\r\nbad input",
  "IGNORED\t: bad input", "IGNORED \t\nbad input", "\nIGNORED\n",
)
# other words at the start of a result: no status of the client, and
# read as before (no failure is said)
NO_STATUS = (
  "TIMEOUT", "timeout", "Timeout", "  TIMEOUT", "\nTIMEOUT\n",
  "TIMEOUT\r\nno output for 3600 s", "TIMEOUT: no output for 3600 s",
  "TIMEOUT\t: no output", "TIMEOUT \t\nno output",
  "Timed out", "TIMED_OUT", "timed out: after 2 h", "TIMED OUT :",
  "CANCELLED", "Cancelled: by the user", "CANCELED", "canceled: user",
  "KILLED", "KILLED: signal 9", "Killed :out of memory",
  "ABORTED", "Aborted: by the user",
  "SKIPPED", "Skipped: the program is on the skip list",
  "ERROR", "error", "ERROR: bad input", "Error: bad input",
  "ERROR : bad input", "ERROR\nno log was written", "Error:",
)
# ... and those that were failures before
FAILED_BEFORE = (
  "FAILED: TIMEOUT", "FAILED", "Sorry: no data", "*** Error: no model",
  "Traceback (most recent call last):", "FATAL: no licence",
  "Sorry no data", "Exception: bad input",
  # (a failure said after one of the other words)
  "ERROR: Sorry: bad input", "TIMEOUT: FAILED",
  "KILLED: Traceback (most recent call last):")
# results of a run that worked, or that say nothing of a failure
COMPLETED = (
  "SUCCESS: done", "SUCCESS", "SUCCESS: done\nTIMEOUT of the next step",
  "SUCCESS: done\nTIMEOUT", "SUCCESS: done\nERROR: a quoted line",
  "SUCCESS: 3 waters SKIPPED", "Completed", "R-free: 0.2500", "done",
  "Refinement finished; the timeout was not reached.",
  "No ERROR detected", "No error: all checks passed",
  "Expected errors: 0", "Errors: 0",
  "Error estimates look fine", "error model: constant", "ERRORS",
  "TIMEOUT_SECONDS=3600 was used", "timeouts: 0", "Timeout-free run",
  "Skipped-atoms: 3", "KILLEDX", "cancelled_jobs=0", "Time out of range",
  "Not CANCELLED", "The run was not KILLED",
  # a sentence that begins with one of the words is no status
  "TIMEOUT after 3600 s", "timed out after 2 h", "Timed out of range: 0",
  "Cancelled by the user", "Killed (out of memory)", "Killed residues: 3",
  "Aborted by the user", "Skipped 3 waters; the refinement is complete",
  "ERROR - bad input", "Error in the estimate: 0.02",
  "Ignored 3 waters", "IGNORED atoms: 3", "Ignored the test set: none",
  "IGNOREDX", "Not IGNORED", "SUCCESS: 3 waters IGNORED",
  "SUCCESS: done\nIGNORED: a quoted line", "ignored_atoms=0",
  "", None, 0) + NO_STATUS
# results that are no text (the old code raised for these)
NO_TEXT = (404, 3.5, True, ["IGNORED"], {"status": "ok"})


def _history(result, program=REFINE):
  """Xtriage, Phaser, then one run of the program with the result."""
  def run(name, arguments, text="SUCCESS: done", analysis=None):
    entry = {"program": name, "command": "%s %s" % (name, arguments),
             "analysis": analysis or {}}
    if text is not None:
      entry["result"] = text
    return entry
  return [
    run("phenix.xtriage", "data.mtz", analysis={"resolution": 2.0}),
    run("phenix.phaser", "data.mtz search.pdb seq.fa",
        analysis={"tfz": 12.0}),
    run(program, "PHASER.1.pdb data.mtz", result,
        {"r_free": 0.35, "r_work": 0.31})]


def _reading(result):
  """(the refinements counted, phenix.refine among the programs that
  worked, a stop after phenix.refine is met)."""
  history = _history(result)
  info = _analyze_history(history)
  stop = {"stop_conditions": {"after_program": REFINE,
                              "stop_after_requested": True}}
  state = detect_workflow_state(
    history, FILES, directives=stop, files_local=False)
  return (info["refine_count"], REFINE in info["successful_programs"],
          state["valid_programs"] == ["STOP"])


def test_the_status_of_a_command_the_client_ignored():
  """_is_failed_result: IGNORED as the first word of the result, alone
  on its line or with a colon after it.  No other word is a status."""
  print("Test: the_status_of_a_command_the_client_ignored")
  assert_true(len(IGNORED) >= 10)
  assert_true(len(NO_STATUS) >= 30)
  for result in IGNORED:
    assert_equal(workflow_state._is_ignored_result(result), True,
                 repr(result))
  for result in FAILED_BEFORE + COMPLETED + NO_TEXT:
    assert_equal(workflow_state._is_ignored_result(result), False,
                 repr(result))
  for result in IGNORED + FAILED_BEFORE:
    assert_equal(_is_failed_result(result), True, repr(result))
  for result in COMPLETED + NO_TEXT:
    assert_equal(_is_failed_result(result), False, repr(result))
  # no text, but with a failure in it
  assert_equal(_is_failed_result(["FAILED: no data"]), True)
  # the older phrases are looked for anywhere, as before, also after
  # SUCCESS
  assert_equal(_is_failed_result("SUCCESS: an earlier attempt FAILED"),
               True)
  print("  PASSED")


def test_an_ignored_refinement_is_none():
  """It is not counted, is not among the programs that worked, and
  does not meet a stop after phenix.refine.  A result that begins
  with another word is read as before."""
  print("Test: an_ignored_refinement_is_none")
  for result in IGNORED + FAILED_BEFORE:
    assert_equal(_reading(result), (0, False, False), repr(result))
  # the controls: a run that worked, also with a result in an older
  # form or with no result at all
  for result in COMPLETED:
    assert_equal(_reading(result), (1, True, True), repr(result))
  print("  PASSED")


def test_no_done_flag_from_an_ignored_command():
  """A program's done flag (programs.yaml) is set by a run that
  worked only."""
  print("Test: no_done_flag_from_an_ignored_command")
  flags = (("phenix.xtriage", "xtriage_done"),
           ("phenix.autobuild", "autobuild_done"),
           ("phenix.ligandfit", "ligandfit_done"),
           ("phenix.molprobity", "validation_done"))
  for program, flag in flags:
    assert_equal(bool(_analyze_history(
      _history("SUCCESS: done", program)[2:]).get(flag)), True, program)
    for result in (IGNORED[0], "IGNORED", "FAILED: TIMEOUT",
                   "Sorry: no data"):
      assert_equal(bool(_analyze_history(
        _history(result, program)[2:]).get(flag)), False,
        "%s %r" % (program, result))
    # (the other words are no status: the flag is set, as before)
    for result in NO_STATUS:
      assert_equal(bool(_analyze_history(
        _history(result, program)[2:]).get(flag)), True,
        "%s %r" % (program, result))
  # a placement check that failed is inconclusive and is not run
  # again, as before
  info = _analyze_history(
    _history("FAILED: TIMEOUT", "phenix.model_vs_data")[2:])
  assert_equal((info.get("placement_probed"),
                info.get("placement_probe_result")), (True, None))
  print("  PASSED")


def test_a_command_the_client_ignored_is_no_run():
  """An IGNORED result: no refinement is counted, no done flag is
  set, the program is not among those that worked, and a placement
  check is none: it can be run again with a corrected command."""
  print("Test: a_command_the_client_ignored_is_no_run")
  assert_true(len(IGNORED) >= 10)
  flags = (("phenix.xtriage", "xtriage_done"),
           ("phenix.autobuild", "autobuild_done"),
           ("phenix.ligandfit", "ligandfit_done"),
           ("phenix.molprobity", "validation_done"),
           ("phenix.refine", "refine_done"))
  for result in IGNORED:
    assert_equal(_reading(result), (0, False, False), repr(result))
    for program, flag in flags:
      info = _analyze_history(_history(result, program)[2:])
      assert_equal(bool(info.get(flag)), False,
                   "%s %r" % (program, result))
      assert_equal(program in info["successful_programs"], False,
                   "%s %r" % (program, result))
    info = _analyze_history(
      _history(result, "phenix.model_vs_data")[2:])
    assert_equal((bool(info.get("placement_probed")),
                  info.get("placement_probe_result")), (False, None),
                 repr(result))
  # the controls: the same entries with a run that worked
  for program, flag in flags:
    info = _analyze_history(_history("SUCCESS: done", program)[2:])
    assert_equal(bool(info.get(flag)), True, program)
    assert_equal(program in info["successful_programs"], True, program)
  info = _analyze_history(
    _history("SUCCESS: done", "phenix.model_vs_data")[2:])
  assert_equal((info.get("placement_probed"),
                info.get("placement_probe_result")), (True, "placed"))
  # an ignored refinement after one that worked leaves the count at 1
  history = _history("SUCCESS: done") + _history(IGNORED[0])[2:]
  assert_equal(_analyze_history(history)["refine_count"], 1)
  print("  PASSED")


def _placement_of(history):
  """(placement_probed, placement_probe_result) of a history."""
  info = _analyze_history(history)
  return (bool(info.get("placement_probed")),
          info.get("placement_probe_result"))


def _placement(program, result, before=()):
  """The same after the entries before and one run of the program
  with the result."""
  return _placement_of(
    list(before) + [{"program": program, "analysis": {}, "result": result,
                     "command": "%s model.pdb data.mtz" % program}])


def test_the_text_of_an_ignored_command_is_no_placement_evidence():
  """An IGNORED entry is no placement check.  Its message names the
  wrong input, and may hold a file name: "outside map", "unit cell
  mismatch" and the like in it say nothing about where the model is.
  The same words in the text of a program that failed are read as
  before, and a check that failed in another way is inconclusive and
  not run again, as before."""
  print("Test: the_text_of_an_ignored_command_is_no_placement_evidence")
  outside = ("entirely outside map", "outside map", "model is outside",
             "model entirely outside", "stopping as model")
  mismatch = ("symmetry and/or box", "dimensions mismatch",
              "unit cell mismatch", "unit_cell_mismatch",
              "crystal symmetry mismatch")
  ignored = ("IGNORED: divergence-detected missing file (%s.pdb)",
             "IGNORED: file not found: %s", "ignored: %s", "IGNORED\n%s",
             "IGNORED\r\n%s", "  IGNORED : %s")
  for probe in ("phenix.model_vs_data", "phenix.map_correlations"):
    for words in outside:
      # a program that failed: the model is not in the map
      for form in ("FAILED: Sorry: %s", "Sorry: %s", "ERROR: Sorry: %s"):
        assert_equal(_placement(probe, form % words),
                     (True, "needs_dock"), (probe, form, words))
      # (a result that begins with another word and says no failure
      # is no failed check, as before)
      for form in ("ERROR: %s", "TIMEOUT: %s"):
        assert_equal(_placement(probe, form % words), (False, None),
                     (probe, form, words))
      # ... also with the word IGNORED further on in its text
      for form in ("FAILED: Sorry: %s\nIGNORED: a quoted line",
                   "Sorry: %s\n  ignored\n"):
        assert_equal(_placement(probe, form % words),
                     (True, "needs_dock"), (probe, form, words))
      # a command the client ignored: no check
      for form in ignored:
        assert_equal(_placement(probe, form % words), (False, None),
                     (probe, form, words))
    # a check that failed in another way: inconclusive, not run again
    for result in ("FAILED: no data", "Sorry: bad input"):
      assert_equal(_placement(probe, result), (True, None),
                   (probe, result))
    # a probe ignored after one that gave an answer leaves the answer
    first = [{"program": probe, "command": probe + " m.pdb d.mtz",
              "analysis": {}, "result": "FAILED: model is outside"}]
    assert_equal(_placement(probe, ignored[0] % "outside map", first),
                 (True, "needs_dock"), probe)
  # the check run again after an ignored one gives its answer
  good = {"program": "phenix.model_vs_data", "result": "SUCCESS: done",
          "command": "phenix.model_vs_data model.pdb data.mtz",
          "analysis": {"r_free": 0.35}}
  again = [dict(good, result=ignored[0] % "outside map"), good]
  assert_equal(_placement_of(again), _placement_of([good]))
  assert_equal(_placement_of([good]), (True, "placed"))
  for program, answer in (("phenix.refine", "needs_mr"),
                          ("phenix.real_space_refine", "needs_dock")):
    for words in mismatch:
      for form in ("FAILED: Sorry: %s", "Sorry: %s", "ERROR: Sorry: %s"):
        assert_equal(_placement(program, form % words), (True, answer),
                     (program, form, words))
      for form in ("ERROR: %s", "TIMEOUT: %s"):
        assert_equal(_placement(program, form % words), (False, None),
                     (program, form, words))
      for form in ignored:
        assert_equal(_placement(program, form % words), (False, None),
                     (program, form, words))
  print("  PASSED")


def test_a_failed_refinement_is_none_for_the_order_of_validation():
  """A placement check that ran before any refinement is no
  validation of a refined model.  A refinement the client ignored, or
  one that failed, before that check does not make it one."""
  print("Test: a_failed_refinement_is_none_for_the_order_of_validation")
  probe = {"program": "phenix.model_vs_data", "result": "SUCCESS: done",
           "command": "phenix.model_vs_data model.pdb data.mtz",
           "analysis": {"r_free": 0.35}}

  def refine(result):
    return {"program": REFINE, "command": REFINE + " model.pdb data.mtz",
            "result": result, "analysis": {}}

  def molprobity_run():
    return {"program": "phenix.molprobity",
            "command": "phenix.molprobity model.pdb",
            "result": "FAILED: no model", "analysis": {}}

  def validated(history):
    return bool(_analyze_history(history).get("validation_done"))

  assert_equal(validated([probe]), False)
  for result in IGNORED + ("FAILED: no data", "Sorry: bad input"):
    assert_equal(validated([refine(result), probe]), False, repr(result))
    assert_equal(_placement_of([refine(result), probe]),
                 _placement_of([probe]), repr(result))
  # the controls: after a refinement that worked the same run is a
  # validation, also with a failed refinement before or between
  for history in ([refine("SUCCESS: done"), probe],
                  [refine("FAILED: no data"), refine("SUCCESS: done"),
                   probe],
                  [refine("SUCCESS: done"), refine(IGNORED[0]), probe]):
    assert_equal(validated(history), True, repr(history))
  # ... and a validation after a refinement stays one where the
  # placement check came first
  good = dict(molprobity_run(), result="SUCCESS: done")
  for history in ([probe, refine("SUCCESS: done"), good],
                  [probe, refine("FAILED: no data"),
                   refine("SUCCESS: done"), good]):
    assert_equal(validated(history), True, repr(history))
  # a model that is validated stays so after a refinement that the
  # client ignored or that failed (no later model), and not after
  # one that worked
  for result in IGNORED + ("FAILED: no data",):
    assert_equal(validated(
      [refine("SUCCESS: done"), good, refine(result)]), True, repr(result))
  assert_equal(validated(
    [refine("SUCCESS: done"), good, refine("SUCCESS: done")]), False)
  # a validation that failed after the refinement is none
  for result in ("FAILED: no model", IGNORED[0]):
    assert_equal(validated(
      [probe, refine("SUCCESS: done"),
       dict(molprobity_run(), result=result)]),
      False, repr(result))
  print("  PASSED")


def test_an_ignored_refinement_leaves_the_flags_facts():
  """graph_nodes._rfree_map_for_builder puts the client's R-free facts
  aside after a phenix.refine run that failed with a message about
  R-free flags: flags are then generated, as before the facts were
  used.  A command the client ignored is passed over there: it did
  not run, so its text is no evidence of a flag failure, whatever it
  holds (a file name, an earlier message, the name of the same data
  file or of another)."""
  print("Test: an_ignored_refinement_leaves_the_flags_facts")
  from libtbx.langchain.agent import contract
  from libtbx.langchain.agent.graph_nodes import (
    _rfree_map_for_builder, RFREE_FAILURE_PHRASES)
  the_map = {"data.mtz": True}
  info = {"client_protocol_version": contract.CURRENT_PROTOCOL_VERSION,
          "mtz_rfree_map": the_map}

  def facts(result):
    history = [{"program": REFINE, "result": result,
                "command": REFINE + " m.pdb data.mtz"}]
    return _rfree_map_for_builder(info, history, ["/a/data.mtz"])

  assert_true(len(RFREE_FAILURE_PHRASES) >= 5)
  for phrase in RFREE_FAILURE_PHRASES:
    # the control: a refinement that failed on its flags, in any form
    # of a failed result, puts the facts aside
    for form in ("FAILED: Sorry: %s", "Sorry: %s", "ERROR: Sorry: %s",
                 "FAILED: Sorry: %s\nIGNORED: a quoted line"):
      assert_equal(facts(form % phrase), None, form % phrase)
    # (a result that begins with another word and says no failure is
    # no failed refinement, as before)
    for form in ("ERROR: %s", "TIMEOUT: %s", "KILLED\n%s"):
      assert_equal(facts(form % phrase), the_map, form % phrase)
    # a command the client ignored: the facts stand, whatever its text
    for form in ("IGNORED: Sorry: %s", "IGNORED: %s", "ignored: %s",
                 "IGNORED\n%s", "IGNORED: %s in model2.mtz",
                 "IGNORED: divergence-detected missing file (%s.pdb)",
                 "IGNORED: file not found: %s.mtz"):
      assert_equal(facts(form % phrase), the_map, form % phrase)
  for result in IGNORED:
    assert_equal(facts(result), the_map, repr(result))
  # the controls: a run that worked, also with the words of a flag
  # failure in its text (the name of a file), and a failure about
  # something else
  assert_equal(facts("SUCCESS: R-work=0.30 R-free=0.34"), the_map)
  for phrase in RFREE_FAILURE_PHRASES:
    assert_equal(facts("SUCCESS: wrote %s.pdb" % phrase), the_map, phrase)
  assert_equal(facts("FAILED: Sorry: no restraints for LIG"), the_map)
  # an ignored entry does not end the reading of the history: a
  # refinement that failed on its flags, before or after it, counts
  failed = {"program": REFINE, "result": "FAILED: Sorry: Bad free-r flags"}
  ignored = {"program": REFINE, "result": "IGNORED: Bad free-r flags"}
  for history in ([ignored, failed], [failed, ignored],
                  [ignored, ignored, failed, ignored]):
    assert_equal(_rfree_map_for_builder(info, history, ["/a/data.mtz"]),
                 None)
  assert_equal(_rfree_map_for_builder(info, [ignored, ignored],
                                      ["/a/data.mtz"]), the_map)
  # ... nor does a run that worked: every entry is read
  worked = {"program": REFINE, "result": "SUCCESS: R-free=0.30"}
  for history in ([worked, failed], [failed, worked],
                  [worked, ignored, failed]):
    assert_equal(_rfree_map_for_builder(info, history, ["/a/data.mtz"]),
                 None)
  assert_equal(_rfree_map_for_builder(info, [worked, ignored, worked],
                                      ["/a/data.mtz"]), the_map)
  # ... nor a refinement that failed on something else
  other = {"program": REFINE,
           "result": "FAILED: Sorry: no restraints for LIG"}
  for history in ([other, failed], [failed, other],
                  [other, ignored, failed]):
    assert_equal(_rfree_map_for_builder(info, history, ["/a/data.mtz"]),
                 None)
  assert_equal(_rfree_map_for_builder(info, [other, ignored, other],
                                      ["/a/data.mtz"]), the_map)
  print("  PASSED")


def _refinement_after(result, command):
  """The arguments of the refinement that graph_nodes.build makes for
  /w/data.mtz (flags: yes, by the client's map by path) after one
  earlier phenix.refine entry with this result and command.  No lock
  is set yet."""
  from libtbx.langchain.agent import contract, graph_nodes
  from libtbx.langchain.agent.mtz_inspector import RFREE_MAP_BY_PATH
  import shlex
  model, chosen, other = "/w/PHASER.1.pdb", "/w/data.mtz", "/w/model2.mtz"
  files = [model, chosen, other]
  info = {"experiment_type": "xray",
          "client_protocol_version": contract.CURRENT_PROTOCOL_VERSION,
          "mtz_rfree_map": {RFREE_MAP_BY_PATH: None, chosen: True,
                            other: False, "data.mtz": True,
                            "model2.mtz": False}}
  state = {
    "available_files": files, "session_info": info,
    "workflow_state": {
      "state": "xray_refined", "experiment_type": "xray",
      "valid_programs": [REFINE, "STOP"],
      "categorized_files": workflow_state._categorize_files(
        files, files_local=False)},
    "history": [{"program": REFINE, "command": command, "result": result,
                 "analysis": {}}],
    "directives": {}, "files_local": False, "cycle_number": 2,
    "attempt_number": 0, "previous_attempts": [], "bad_inject_params": {},
    "intent": {"program": REFINE, "strategy": {},
               "files": {"data_mtz": chosen, "model": model}}}
  args = shlex.split(graph_nodes.build(state).get("command") or "")
  assert_equal(args[:1], [REFINE], args)
  assert_true(chosen in args, args)
  return args


def test_no_new_flags_after_an_ignored_refinement():
  """The whole way to the command: after a refinement that the client
  ignored (of model2.mtz, or of data.mtz itself), the refinement of
  data.mtz, which has flags, does not ask for new ones, whatever the
  ignored message holds.  After a refinement that failed on its flags
  it does, as before."""
  print("Test: no_new_flags_after_an_ignored_refinement")
  generate = "xray_data.r_free_flags.generate=True"
  earlier = 'phenix.refine "/w/%s" /w/model2.mtz'
  for message, model in (
      ("divergence-detected missing file (missing.pdb)", "missing.pdb"),
      ("divergence-detected missing file (Bad free-r flags.pdb)",
       "Bad free-r flags.pdb"),
      ("Bad free-r flags in model2.mtz", "PHASER.1.pdb"),
      ("Sorry: R-free flags not compatible", "PHASER.1.pdb")):
    for status in ("IGNORED: ", "ignored: ", "IGNORED\n"):
      args = _refinement_after(status + message, earlier % model)
      assert_true(generate not in args, (status + message, args))
  # the ignored command was for the same data file: no new flags
  for message in ("Bad free-r flags in data.mtz",
                  "Sorry: R-free flags not compatible"):
    args = _refinement_after("IGNORED: " + message,
                             'phenix.refine "/w/PHASER.1.pdb" /w/data.mtz')
    assert_true(generate not in args, (message, args))
  # the control: the same messages from a refinement that failed
  for message in ("Bad free-r flags in model2.mtz",
                  "Sorry: R-free flags not compatible"):
    args = _refinement_after("FAILED: " + message, earlier % "PHASER.1.pdb")
    assert_true(generate in args, (message, args))
  # ... and with nothing about the flags, a failure costs nothing
  args = _refinement_after("FAILED: Sorry: no restraints for LIG",
                           earlier % "PHASER.1.pdb")
  assert_true(generate not in args, args)
  print("  PASSED")


# (the program that analyses the data, its done flag, a session's
# files, and the state with what is offered: before the analysis, and
# after it)
ANALYSES = (
  ("phenix.xtriage", "xtriage_done", ["data.mtz", "seq.fa", "model.pdb"],
   ("xray_initial", ["phenix.xtriage"]),
   ("xray_analyzed", ["phenix.model_vs_data"])),
  ("phenix.mtriage", "mtriage_done", ["map.ccp4", "seq.fa", "model.pdb"],
   ("cryoem_initial", ["phenix.mtriage"]),
   ("cryoem_analyzed", ["phenix.map_correlations"])))


def _after(files, *runs, **directives):
  """The state and what is offered after the runs.

  Parameters
  ----------
  files : list of str
      The files of the session.
  runs : tuple
      (program, result) of each history entry, in order, or
      (program, result, analysis) to give the entry metrics.
  directives : dict
      The directives of the session, by section; none if empty.

  Returns
  -------
  tuple
      (the name of the state, the programs offered).
  """
  history = [{"program": run[0], "command": "%s %s" % (run[0], files[0]),
              "result": run[1], "analysis": dict(*run[2:])}
             for run in runs]
  state = detect_workflow_state(history, files, files_local=False,
                                directives=directives or None)
  return state["state"], state["valid_programs"]


def test_an_analysis_that_the_client_ignored_is_not_offered_again():
  """An analysis of the data that the client ignored sets no done
  flag, and the analysis step is passed all the same, as for an
  analysis that the user skips: offered again, with the same command,
  it would be ignored again."""
  print("Test: an_analysis_that_the_client_ignored_is_not_offered_again")
  for program, flag, files, before, after in ANALYSES:
    # the controls: no run, a run that worked, and a run that failed
    # in the older way, which is offered again as before
    assert_equal(_after(files), before, program)
    assert_equal(_after(files, (program, "SUCCESS: done")), after, program)
    for result in FAILED_BEFORE:
      assert_equal(_after(files, (program, result)), before,
                   "%s %r" % (program, result))
    # (a result that begins with another word is a run that worked,
    # as before)
    for result in NO_STATUS:
      where = "%s %r" % (program, result)
      assert_equal(_after(files, (program, result)), after, where)
      info = _analyze_history([{
        "program": program, "command": program + " " + files[0],
        "result": result, "analysis": {}}])
      assert_equal(bool(info.get(flag)), True, where)
      assert_equal(sorted(info["analysis_not_completed"]), [], where)
    for result in IGNORED:
      where = "%s %r" % (program, result)
      assert_equal(_after(files, (program, result)), after, where)
      info = _analyze_history([{
        "program": program, "command": program + " " + files[0],
        "result": result, "analysis": {}}])
      assert_equal(bool(info.get(flag)), False, where)
      assert_equal(program in info["successful_programs"], False, where)
      # ... also when a run that failed in the older way follows
      assert_equal(
        _after(files, (program, result), (program, "FAILED: no data")),
        after, where)
      # ... and it is what a skip of the analysis gives
      assert_equal(
        _after(files, workflow_preferences={"skip_programs": [program]}),
        after, where)
    # The step is passed in the way of a skipped program: the done
    # flag of the workflow's context is set and is listed as no
    # evidence that the analysis ran.  A run that worked is evidence,
    # before or after one that the client ignored.
    def passed(*results):
      """How the step of the analysis is passed.

      Parameters
      ----------
      results : tuple of str
          The results of runs of the analysis, in order.

      Returns
      -------
      tuple
          (the done flag in the context, as bool; the flags listed as
          no evidence that their program ran).
      """
      context = detect_workflow_state(
        [{"program": program, "command": program + " " + files[0],
          "result": result, "analysis": {}} for result in results],
        files, files_local=False)["context"]
      assert_equal(sorted(context["passed_not_completed"]),
                   sorted(f for f in context["done_by_skip"] if f == flag))
      return bool(context.get(flag)), list(context["done_by_skip"])

    assert_equal(passed(), (False, []), program)
    assert_equal(passed("FAILED: no data"), (False, []), program)
    assert_equal(passed(IGNORED[3]), (True, [flag]), program)
    assert_equal(passed(IGNORED[3], IGNORED[0]), (True, [flag]), program)
    assert_equal(passed("SUCCESS: done"), (True, []), program)
    assert_equal(passed("TIMEOUT"), (True, []), program)
    assert_equal(passed(IGNORED[3], "SUCCESS: done"), (True, []), program)
    assert_equal(passed("SUCCESS: done", IGNORED[3]), (True, []), program)
    # A stop asked for after the analysis itself holds, as after a run
    # that worked: the analysis is not offered again.  After a run
    # that failed in the older way it is offered again, as before;
    # so is another program that the client ignored.
    def stop_after(asked, *runs):
      """What is offered with a stop asked for after a program.

      Parameters
      ----------
      asked : str
          The program of the stop (after_program).
      runs : tuple
          The history entries, as for _after.

      Returns
      -------
      list of str
          The programs offered.
      """
      return _after(files, *runs, stop_conditions={
        "after_program": asked, "stop_after_requested": True})[1]

    assert_equal(stop_after(program, (program, "SUCCESS: done")), ["STOP"])
    for result in IGNORED + ("TIMEOUT", "SKIPPED"):
      assert_equal(stop_after(program, (program, result)), ["STOP"],
                   "%s %r" % (program, result))
    assert_equal(stop_after(program)[0], program)
    assert_equal(stop_after(program, (program, "FAILED: no data"))[0],
                 program)
    assert_true("STOP" not in stop_after(
      after[1][0], (program, "SUCCESS: done"), (after[1][0], IGNORED[0])))
    # Where the metrics of the session are poor, the stop does not
    # hold and the program of the stop is offered again, as before.
    # After an analysis that the client ignored the session goes on in
    # the same way, without the analysis.
    for refinement, poor in ((REFINE, {"r_free": 0.55}),
                             ("phenix.real_space_refine", {"map_cc": 0.6})):
      before_it = (refinement, "SUCCESS: done", poor)
      worked = stop_after(program, before_it, (program, "SUCCESS: done"))
      if (refinement == REFINE) == (program == "phenix.xtriage"):
        # (the metric of the session's own kind of data)
        assert_true(program in worked and "STOP" not in worked, worked)
      for result in IGNORED[:4]:
        where = "%s %r %r" % (program, poor, result)
        # (an analysis that ran is evidence, and is handled as before
        # whatever the client ignored after it or before it)
        assert_equal(stop_after(program, before_it, (program, "SUCCESS: done"),
                                (program, result)), worked, where)
        assert_equal(stop_after(program, (program, result), before_it,
                                (program, "SUCCESS: done")), worked, where)
        assert_equal(stop_after(program, before_it, (program, result)),
                     [p for p in worked if p != program], where)
        assert_equal(stop_after(program, (program, result), before_it),
                     [p for p in worked if p != program], where)
        assert_true(program not in _after(
          files, before_it, (program, result),
          stop_conditions={"after_program": program})[1], where)
      # (with good metrics the stop holds)
      good = (refinement, "SUCCESS: done",
              {"r_free": 0.22} if refinement == REFINE else {"map_cc": 0.85})
      assert_equal(stop_after(program, good, (program, IGNORED[0])),
                   ["STOP"], program)
    # (an analysis that the user skips is another matter: a stop after
    # it is not met, and the workflow goes on, as before)
    skip = {"skip_programs": [program]}
    asked = {"after_program": program, "stop_after_requested": True}
    assert_equal(
      _after(files, workflow_preferences=skip, stop_conditions=asked),
      after, program)
    # ... but an analysis that was tried, was ignored, and is skipped
    # as well was passed: the stop after it holds, as with no skip
    for result in IGNORED:
      assert_equal(
        _after(files, (program, result), workflow_preferences=skip,
               stop_conditions=asked)[1], ["STOP"],
        "%s %r" % (program, result))
      assert_equal(
        _after(files, (program, result), workflow_preferences=skip),
        after, "%s %r" % (program, result))
    context = detect_workflow_state(
      [{"program": program, "command": program + " " + files[0],
        "result": IGNORED[0], "analysis": {}}], files, files_local=False,
      directives={"workflow_preferences": skip})["context"]
    assert_equal(context["done_by_skip"], [flag], program)
    assert_equal(context["passed_not_completed"], [flag], program)
    # (one that failed in the older way, and is skipped, was not)
    assert_equal(
      _after(files, (program, "FAILED: no data"),
             workflow_preferences=skip, stop_conditions=asked),
      after, program)
    # (as a hint of a plan, with no stop asked for, the workflow goes on)
    assert_equal(
      _after(files, (program, IGNORED[0]),
             stop_conditions={"after_program": program}), after, program)
  # only the analysis of the session's own data counts: not another
  # program, and not the analysis of the other kind of data
  xray, cryoem = ANALYSES[0][2], ANALYSES[1][2]
  for result in IGNORED[:4]:
    assert_equal(_after(xray, (REFINE, result)), ANALYSES[0][3], result)
    assert_equal(_after(xray, ("phenix.mtriage", result)),
                 ANALYSES[0][3], result)
    assert_equal(_after(cryoem, ("phenix.xtriage", result)),
                 ANALYSES[1][3], result)
  print("  PASSED")


def _asked_by_name(files, directives, programs, *runs):
  """What is offered after the runs, and whether each of the programs
  is accepted when it is asked for by name.

  Parameters
  ----------
  files : list of str
      The files of the session.
  directives : dict or None
      The directives of the session.
  programs : list of str
      The programs asked for by name (validate_program_choice).
  runs : tuple
      (program, result) of each history entry, in order.

  Returns
  -------
  tuple
      (the programs offered, a list of bool, one for each of programs).
  """
  history = [{"program": program, "command": "%s %s" % (program, files[0]),
              "result": result, "analysis": {}}
             for program, result in runs]
  state = detect_workflow_state(history, files, directives=directives,
                                files_local=False)
  return state["valid_programs"], [
    bool(workflow_state.validate_program_choice(program, state)[0])
    for program in programs]


def test_what_asks_for_the_analysis_first_goes_on_after_it():
  """What the workflow lets run only after the analysis of the data
  (phenix.autosol, a program asked for by name) is let run after an
  analysis that the client ignored, as after one that worked."""
  print("Test: what_asks_for_the_analysis_first_goes_on_after_it")
  after_autosol = {"stop_conditions": {"after_program": "phenix.autosol"}}
  after_build = {
    "stop_conditions": {"after_program": "phenix.predict_and_build"}}
  cases = (
    # (files, directives, the analysis, programs asked for by name)
    (["data.mtz"], after_autosol, "phenix.xtriage", ["phenix.autosol"]),
    (["data.mtz", "seq.fa", "model.pdb"], after_build, "phenix.xtriage",
     ["phenix.predict_and_build"]),
    (["map.ccp4", "model.pdb"], after_build, "phenix.mtriage",
     ["phenix.predict_and_build"]),
    (["data.mtz", "seq.fa"], None, "phenix.xtriage",
     ["phenix.predict_and_build"]),
    (["map.ccp4", "seq.fa"], None, "phenix.mtriage",
     ["phenix.predict_and_build", "phenix.map_to_model"]))
  for files, directives, analysis, programs in cases:
    where = "%s %s" % (analysis, programs)
    worked = _asked_by_name(files, directives, programs,
                            (analysis, "SUCCESS: done"))
    assert_equal(worked[1], [True] * len(programs), where)
    for program in programs:
      assert_true(program in worked[0], where)
    # the control: without the analysis none of them is let run
    without = _asked_by_name(files, directives, programs)
    assert_equal(without[1], [False] * len(programs), where)
    for result in IGNORED + ("TIMEOUT", "SKIPPED"):
      assert_equal(
        _asked_by_name(files, directives, programs, (analysis, result)),
        worked, "%s %r" % (where, result))
    # ... and after one that failed in the older way, as before
    assert_equal(
      _asked_by_name(files, directives, programs,
                     (analysis, "FAILED: no data")), without, where)
  # Where phenix.autosol is not offered for another reason, the reason
  # given is not that the analysis must run first.
  files = ["data.mtz", "seq.fa"]
  first = "xtriage must run first"

  def why_not(*runs):
    """The reason given for not offering phenix.autosol.

    Parameters
    ----------
    runs : tuple
        (program, result) of each history entry, in order.

    Returns
    -------
    str
        The reason; empty if none is given.
    """
    state = detect_workflow_state(
      [{"program": program, "command": "%s data.mtz" % program,
        "result": result, "analysis": {}} for program, result in runs],
      files, files_local=False)
    assert_true("phenix.autosol" not in state["valid_programs"])
    return state["unavailable_explanations"].get("phenix.autosol") or ""

  assert_true(first in why_not())
  assert_true(first in why_not(("phenix.xtriage", "FAILED: no data")))
  assert_true(first not in why_not(("phenix.xtriage", "SUCCESS: done")))
  for result in IGNORED:
    assert_true(first not in why_not(("phenix.xtriage", result)), result)
  print("  PASSED")


def test_the_server_reads_the_entry_as_the_client_does():
  """The client lists a cycle as failed when its result does not start
  with SUCCESS.  For its three statuses the server agrees, with the
  entry as the client sends it."""
  print("Test: the_server_reads_the_entry_as_the_client_does")
  from libtbx.langchain.agent.api_client import build_request_v2
  from libtbx.langchain.agent.session import AgentSession
  for result in IGNORED + FAILED_BEFORE + (
      "SUCCESS: done", "SUCCESS"):
    session = AgentSession.__new__(AgentSession)
    session.data = {"cycles": [
      dict(entry, cycle_number=n + 1, metrics=entry["analysis"])
      for n, entry in enumerate(_history(result))]}
    listed = bool(session.get_all_failed_commands())
    sent = build_request_v2(
      files=FILES, cycle_number=4,
      history=session.get_history_for_agent())["history"]
    assert_equal(len(sent), 3, repr(result))
    # (the request is sent with a blank for each tab)
    assert_equal(sent[2].get("result"), result.replace("\t", " "),
                 repr(result))
    info = _analyze_history(sent)
    assert_equal(REFINE not in info["successful_programs"], listed,
                 repr(result))
    assert_equal(listed, not result.startswith("SUCCESS"), repr(result))
  print("  PASSED")


def test_the_pattern_is_anchored():
  """The pattern is tried at the start of the result only (match), so
  the time does not grow with the length of a log."""
  print("Test: the_pattern_is_anchored")
  pattern = workflow_state._IGNORED_RESULT
  assert_true(pattern.match("  IGNORED") is not None)
  assert_true(pattern.match("x IGNORED") is None)
  assert_true(pattern.match("IGNORED x") is None)
  long_text = "SUCCESS: done\n" + ("  " * 200000) + "IGNORED"
  assert_equal(_is_failed_result(long_text), False)
  assert_equal(_is_failed_result((" " * 400000) + "x"), False)
  print("  PASSED")


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
