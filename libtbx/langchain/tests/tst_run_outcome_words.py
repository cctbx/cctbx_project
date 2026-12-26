"""A run that did not complete is not a run that worked.

A history entry whose result has, as its status, a word for a run that
did not complete ("TIMEOUT", "CANCELLED", "KILLED: ...", "SKIPPED",
"ERROR: ...": the first word, alone on its line or with a colon)
was read as a successful run of its program: a refinement that timed
out counted as a refinement, met a stop after phenix.refine and set
the done flags.  The client lists such a cycle as failed (its result
does not start with SUCCESS); the server now reads it the same way
(workflow_state._is_failed_result).

Synthetic histories; no program is run.
"""
from __future__ import absolute_import, division, print_function

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import workflow_state
from libtbx.langchain.agent.workflow_state import (
  _analyze_history, _is_failed_result, detect_workflow_state)

REFINE = "phenix.refine"
FILES = ["data.mtz", "PHASER.1.pdb", "seq.fa"]
# results of a run that did not complete: the status word alone on its
# line, or with a colon after it
NOT_COMPLETED = (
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
  "Sorry no data", "Exception: bad input")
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
  "", None, 0)
# results that are no text (the old code raised for these)
NO_TEXT = (404, 3.5, True, ["TIMEOUT"], {"status": "ok"})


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


def test_the_words_for_a_run_that_did_not_complete():
  """_is_failed_result: the first word of the result, alone on its
  line or with a colon after it."""
  print("Test: the_words_for_a_run_that_did_not_complete")
  for result in NOT_COMPLETED + FAILED_BEFORE:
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


def test_a_refinement_that_did_not_complete_is_none():
  """It is not counted, is not among the programs that worked, and
  does not meet a stop after phenix.refine."""
  print("Test: a_refinement_that_did_not_complete_is_none")
  for result in NOT_COMPLETED + FAILED_BEFORE:
    assert_equal(_reading(result), (0, False, False), repr(result))
  # the controls: a run that worked, also with a result in an older
  # form or with no result at all
  for result in COMPLETED:
    assert_equal(_reading(result), (1, True, True), repr(result))
  print("  PASSED")


def test_no_done_flag_from_a_run_that_did_not_complete():
  """A program's done flag (programs.yaml) is set by a run that
  worked only."""
  print("Test: no_done_flag_from_a_run_that_did_not_complete")
  flags = (("phenix.xtriage", "xtriage_done"),
           ("phenix.autobuild", "autobuild_done"),
           ("phenix.ligandfit", "ligandfit_done"),
           ("phenix.molprobity", "validation_done"))
  for program, flag in flags:
    assert_equal(bool(_analyze_history(
      _history("SUCCESS: done", program)[2:]).get(flag)), True, program)
    for result in ("TIMEOUT", "CANCELLED", "KILLED: signal 9", "SKIPPED",
                   "ERROR: bad input", "FAILED: TIMEOUT"):
      assert_equal(bool(_analyze_history(
        _history(result, program)[2:]).get(flag)), False,
        "%s %r" % (program, result))
  # a placement check that did not complete is inconclusive and is
  # not run again, as any failed check
  for result in ("TIMEOUT", "FAILED: TIMEOUT"):
    info = _analyze_history(
      _history(result, "phenix.model_vs_data")[2:])
    assert_equal((info.get("placement_probed"),
                  info.get("placement_probe_result")), (True, None),
                 repr(result))
  print("  PASSED")


def test_the_server_reads_the_entry_as_the_client_does():
  """The client lists a cycle as failed when its result does not start
  with SUCCESS.  For the words of this file the server agrees, with
  the entry as the client sends it."""
  print("Test: the_server_reads_the_entry_as_the_client_does")
  from libtbx.langchain.agent.api_client import build_request_v2
  from libtbx.langchain.agent.session import AgentSession
  for result in NOT_COMPLETED + FAILED_BEFORE + (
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
  pattern = workflow_state._NOT_COMPLETED_RESULT
  assert_true(pattern.match("  TIMEOUT") is not None)
  assert_true(pattern.match("x TIMEOUT") is None)
  assert_true(pattern.match("TIMEOUT x") is None)
  long_text = "SUCCESS: done\n" + ("  " * 200000) + "TIMEOUT"
  assert_equal(_is_failed_result(long_text), False)
  assert_equal(_is_failed_result((" " * 400000) + "x"), False)
  print("  PASSED")


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
