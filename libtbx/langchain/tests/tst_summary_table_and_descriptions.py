"""
Tests of the session summary: the table of steps, the descriptions of
the final files, and the stages of the plan that were not run.

Seen in live runs (2026-12-24), and set up here from the cycles and the
best-file records of those session files:

- The "Result" column of the table was empty in every row, and a failed
  step showed "*" alone.  The summary marked a step with a check mark
  or a cross; the text encoding of the server reply keeps letters,
  digits and the usual punctuation only.  Now the column holds a word.
- The row of phenix.voyager.picard showed "Completed" although the TFZ
  and the LLG of the solution were recorded.
- A session ended by a cycle that names no program had a last row with
  no program and the metric "Analyzed".
- A model placed by molecular replacement, never refined, was listed as
  "Best refined model"; a data file with no R-free flags as "Reflection
  data with R-free flags".
- A session whose plan was ended with stages of which no program ran
  (a ligand that was asked for and never fitted) reported nothing of
  it.

Kept as before: the metric shown for the other programs; "Best refined
model" for a refined model; "with R-free flags" for the file the first
refinement wrote; a summary with no plan, or with a plan whose stages
all had a program run or were skipped, has no line about stages; nor
are the stages named that the user did not ask for (those after a
requested stop, or of excluded programs, or after the limit of
cycles).

No program is run.

Run with: python tests/tst_summary_table_and_descriptions.py
"""

import os
import shutil
import sys
import tempfile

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

from tests.tst_utils import assert_equal, assert_true, assert_in

# Imported here, not inside a try: a failed import must fail the test.
from agent.session import AgentSession


SUCCESS = "SUCCESS: Command completed without errors\n\n" + "*" * 50
END = "No command generated - ending session"


def _summary(cycles, best=None, plan=None, extra=None, for_llm=False):
  """The summary of a session with these cycles (as a session file
  holds them), these best-file records and this plan; with for_llm,
  the text the assessment is written from."""
  folder = tempfile.mkdtemp()
  try:
    session = AgentSession(session_dir=folder)
    session.data["cycles"] = cycles
    if best is not None:
      session.data["best_files"] = {"best": best}
    if plan is not None:
      session.data["plan"] = plan
    session.data.update(extra or {})
    if for_llm:
      return session.get_summary_for_llm_assessment()
    return session.generate_agent_session_summary(
      include_llm_assessment=False)["markdown"]
  finally:
    shutil.rmtree(folder, ignore_errors=True)


def _rows(markdown, first_cell):
  """The cells of the rows of the table whose header starts with
  first_cell."""
  rows, inside = [], False
  for line in markdown.split("\n"):
    if line.startswith("| %s |" % first_cell):
      inside = True
    elif inside and line.startswith("|"):
      if not line.startswith("|--"):
        rows.append([c.strip() for c in line.strip().strip("|").split("|")])
    else:
      inside = False
  return rows


def _cycle(number, program, result=SUCCESS, metrics=None, **more):
  cycle = {"cycle_number": number, "program": program, "result": result,
    "command": "%s x" % program}
  if result != END:  # the cycle that ends a session has no metrics
    cycle["metrics"] = metrics or {}
  cycle.update(more)
  return cycle


def _after_the_server_reply(text):
  """The text as it arrives from the server (the reply's encoding)."""
  from agent.utils import text_as_simple_string, simple_string_as_text
  return simple_string_as_text(text_as_simple_string(text))


def test_result_column_is_readable_after_the_server_reply():
  """The Result cell of a step that ran, of one that failed and of a
  failure made good later is a word that the reply's encoding keeps."""
  print("Test: result_column_is_readable_after_the_server_reply")
  cycles = [
    _cycle(1, "phenix.xtriage", metrics={"resolution": 1.9},
      reasoning="Look at the data first."),
    _cycle(2, "phenix.refine", result="FAILED: Sorry: no R-free flags",
      reasoning="Refine the model."),
    _cycle(3, "phenix.model_vs_data", result="FAILED: Sorry: mismatch",
      failure_context={"superseded_by": 4}),
    _cycle(4, "phenix.refine", metrics={"r_free": 0.2791}),
  ]
  markdown = _summary(cycles)
  cells = [row[2] for row in _rows(markdown, "Cycle")]
  assert_equal(len(cells), 4)
  for cell in cells:
    assert_true(cell != "", "empty Result cell: %r" % (cells,))
    assert_equal(_after_the_server_reply(cell), cell)
  assert_equal(cells[0], cells[3])
  assert_true(cells[1] != cells[0], "failed and run look the same")
  assert_true(cells[2] != cells[1],
    "a failure made good later is not marked: %r" % (cells,))
  assert_true(cells[2].endswith("*"))
  assert_equal(cells, ["OK", "FAILED", "FAILED*", "OK"])
  # (what the test rests on: the marks used before do not arrive)
  assert_equal(_after_the_server_reply(u"| \u2713 | \u2717* |"), "|  | * |")
  # the text the assessment is written from has the same words
  told = _summary(cycles, for_llm=True)
  assert_in("  1. phenix.xtriage - OK ", told)
  assert_in("  2. phenix.refine - FAILED ", told)
  # the header of each step in "Step Details" too
  heads = [l for l in markdown.split("\n") if l.startswith("**Cycle ")]
  assert_equal(len(heads), 4)
  assert_true(heads[0].split("**")[-1] != heads[1].split("**")[-1],
    "failed and run look the same: %r" % (heads[:2],))
  assert_equal([head.split("**")[-1].strip() for head in heads],
    ["OK", "FAILED", "FAILED", "OK"])
  for head in heads:
    assert_equal(_after_the_server_reply(head), head)
    assert_true(not head.rstrip().endswith("**"),
      "no result after the step's header: %r" % head)
  print("  PASSED")


def test_picard_row_shows_the_solution():
  """The row of phenix.voyager.picard shows the TFZ that was recorded
  (ICAM live run: TFZ 33.82), as the phaser row does; with none
  recorded, or one that is no number, it shows "Completed" as before;
  the phaser row is as before."""
  print("Test: picard_row_shows_the_solution")
  markdown = _summary([
    _cycle(1, "phenix.voyager.picard", metrics={"resolution": 2.91,
      "tfz": 33.82, "llg": 2761.04, "completeness": 90.36}),
    _cycle(2, "phenix.voyager.picard", metrics={"resolution": 3.0,
      "tfz": 31.29, "completeness": 96.71}),
    _cycle(3, "phenix.voyager.picard", metrics={"resolution": 3.0}),
    _cycle(4, "phenix.phaser", metrics={"tfz": 12.3, "llg": 250.0}),
  ])
  cells = [row[3] for row in _rows(markdown, "Cycle")]
  assert_equal(cells[0], "TFZ: 33.8")
  assert_equal(cells[1], "TFZ: 31.3")
  assert_equal(cells[2], "Completed")
  assert_equal(cells[3], "TFZ: 12.3")
  # a value that is no number does not break the summary
  from knowledge.summary_display import format_step_metric
  for bad in (None, "high", [33.8]):
    for program in ("phenix.voyager.picard", "phenix.phaser"):
      assert_equal(format_step_metric(program, {"tfz": bad}), "Completed")
  print("  PASSED")


def test_no_row_for_a_cycle_that_names_no_program():
  """The cycle that ends a session and names no program (program "",
  as in three live session files) has no row, like a STOP cycle.  A
  cycle whose command names a program is a run of that program."""
  print("Test: no_row_for_a_cycle_that_names_no_program")
  for last in ("", "STOP"):
    markdown = _summary([
      _cycle(1, "phenix.real_space_refine", metrics={"map_cc": 0.8107}),
      _cycle(2, "phenix.molprobity", metrics={"clashscore": 13.5}),
      _cycle(3, last, result=END),
    ])
    rows = _rows(markdown, "Cycle")
    assert_equal([row[1] for row in rows],
      ["real_space_refine", "molprobity"])
    assert_true("Analyzed" not in markdown, "last program %r" % (last,))
    # ... and is not counted as a cycle
    assert_in("**Cycles:** 2 (2 successful)", markdown)
    # ... nor as a successful one, whatever its result says
    markdown = _summary([
      _cycle(1, "phenix.refine", metrics={"r_free": 0.25}),
      _cycle(2, last, result="SUCCESS: Workflow completed")])
    assert_in("**Cycles:** 1 (1 successful)", markdown)
  # the reason of the end is under "Stop Decision": the one recorded,
  # or with none recorded what the cycle has as its result
  for more, reason in (
      ({"reasoning": "R-free is at the target."}, "R-free is at the target."),
      ({"reasoning": "", "explanation": "Nothing left to run."},
       "Nothing left to run."),
      ({"reasoning": "", "explanation": None}, END),
      ({}, END)):
    cycles = [_cycle(1, "phenix.refine", metrics={"r_free": 0.25}),
      _cycle(2, "", result=END, **more)]
    markdown = _summary(cycles)
    assert_equal(len(_rows(markdown, "Cycle")), 1)
    assert_in("**Why the workflow stopped:** " + reason, markdown)
    assert_in("STOP DECISION: " + reason, _summary(cycles, for_llm=True))
  # a decision to stop with no reason recorded still gives a summary
  for for_llm in (False, True):
    text = _summary([_cycle(1, "phenix.refine", metrics={"r_free": 0.25}),
      _cycle(2, "STOP", result=END, reasoning="", explanation=None)],
      for_llm=for_llm)
    assert_in("phenix.refine" if for_llm else "| refine |", text)
    # ... and no reason, as before
    assert_true("Why the workflow stopped" not in text)
    assert_true("STOP DECISION" not in text)
  # a cycle that was started and not finished (program "", no result)
  # leaves the reason of the stop before it
  refine = _cycle(1, "phenix.refine", metrics={"r_free": 0.25})
  stopped = _cycle(2, "STOP", result=END, reasoning="R-free is at the target.")
  markdown = _summary([refine, stopped,
    {"cycle_number": 3, "program": "", "result": ""}])
  assert_in("**Why the workflow stopped:** R-free is at the target.",
    markdown)
  # (a decision to stop keeps its reason when the session goes on, as
  # before)
  assert_in("**Why the workflow stopped:** R-free is at the target.",
    _summary([refine, stopped,
      _cycle(3, "phenix.refine", metrics={"r_free": 0.24})]))
  # a session that went on after such a cycle did not stop there
  markdown = _summary([refine,
    _cycle(2, "", result="FAILED: server error"),
    _cycle(3, "phenix.refine", metrics={"r_free": 0.24})])
  assert_equal(len(_rows(markdown, "Cycle")), 2)
  assert_true("server error" not in markdown)
  assert_true("Why the workflow stopped" not in markdown)
  # a cycle recorded with its command only is a run of that program
  markdown = _summary([{"cycle_number": 1, "program": "",
    "command": "phenix.voyager.picard d.mtz m.pdb", "result": SUCCESS,
    "metrics": {"tfz": 33.8}}])
  assert_equal([row[1:] for row in _rows(markdown, "Cycle")],
    [["voyager.picard", "OK", "TFZ: 33.8"]])
  assert_in("**Cycles:** 1 (1 successful)", markdown)
  assert_true("Why the workflow stopped" not in markdown)
  assert_in("X-ray molecular replacement", markdown)
  # (the same where the record has no program name, None or "unknown")
  for record in ({"program": None}, {"program": "unknown"}, {}):
    markdown = _summary([dict({"cycle_number": 1,
      "command": "phenix.voyager.picard d.mtz m.pdb", "result": SUCCESS,
      "metrics": {"tfz": 33.8}}, **record)])
    assert_equal([row[1:] for row in _rows(markdown, "Cycle")],
      [["voyager.picard", "OK", "TFZ: 33.8"]], str(record))
  # the other place that counts the cycles agrees
  folder = tempfile.mkdtemp()
  try:
    session = AgentSession(session_dir=folder)
    session.data["cycles"] = cycles
    assert_in("Total Cycles: 1\n", session.format_all_cycles())
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  from knowledge.summary_display import format_step_metric
  # as before
  assert_equal(format_step_metric("phenix.xtriage", {}), "Analyzed")
  assert_equal(format_step_metric("xtriage", {"resolution": 1.9}),
    u"Res: 1.90\u00c5")
  print("  PASSED")


def _best_model(stage, name):
  return {"path": "/x/" + name, "category": "model", "stage": stage,
    "score": 70.0, "metrics": {}, "cycle": 1, "reason": "x"}


def _description(markdown, name):
  # The File cell is the file's name, or its path from the session's
  # folder where that is short (a session folder under /tmp).
  rows = [row for row in _rows(markdown, "File")
    if row[0].replace("\\", "/").split("/")[-1] == name]
  assert_equal(len(rows), 1)
  return rows[0][2]


def test_a_placed_model_is_not_called_refined():
  """The best model is described by what made it: a model from
  molecular replacement is not "refined" (beta-blip live run:
  picard_1.1.pdb, stage phaser_output); a refined one is, as before."""
  print("Test: a_placed_model_is_not_called_refined")
  cycles = [_cycle(1, "phenix.voyager.picard", metrics={"tfz": 31.29})]
  def described(record, name):
    return _description(_summary(cycles, best={"model": record}), name)
  for stage, name, words in (
      ("phaser_output", "picard_1.1.pdb", "Molecular replacement solution"),
      ("refined", "refine_001_001.pdb", "Best refined model"),
      ("rsr_output", "rsr_001_real_space_refined_000.pdb",
       "Best refined model"),
      ("autobuild_output", "overall_best.pdb",
       "Best model from automated building"),
      ("with_ligand", "refine_002_with_ligand.pdb",
       "Model with fitted ligand"),
      ("ligand_fit_output", "ligand_fit_1.pdb", "Fitted ligand coordinates"),
      ("docked", "placed_model.pdb", "Docked model in map"),
      # a stage the summary has no words for: no claim of refinement
      ("some_new_stage", "m.pdb", "Best model")):
    assert_equal(described(_best_model(stage, name), name), words, stage)
  # a file the user gave has its stage from its name only (the default
  # output name of phenix.pdbtools ends in _modified.pdb): it is the
  # input model
  for stage, name in (("with_ligand", "beta_modified.pdb"),
      ("refined", "model_to_refine.pdb"), ("docked", "undocked.pdb")):
    assert_equal(_description(_summary(cycles,
      best={"model": _best_model(stage, name)},
      extra={"original_files": ["/x/d.mtz", "/x/" + name]}), name),
      "Input model", name)
  # ... by its path, not by its name
  assert_equal(_description(_summary(cycles,
    best={"model": _best_model("refined", "refine_001.pdb")},
    extra={"original_files": ["/elsewhere/refine_001.pdb"]}),
    "refine_001.pdb"), "Best refined model")
  # a model a cycle of the session wrote, given again by the user on a
  # resume, is still what the cycle made
  record = _best_model("refined", "refine_001_001.pdb")
  wrote = [_cycle(1, "phenix.refine", metrics={"r_free": 0.25},
    output_files=[record["path"]])]
  assert_equal(_description(_summary(wrote, best={"model": record},
    extra={"original_files": [record["path"]]}), "refine_001_001.pdb"),
    "Best refined model")
  # (a model the user gave is the input model also when cycles wrote
  # other files)
  given = _best_model("refined", "model_to_refine.pdb")
  assert_equal(_description(_summary(wrote, best={"model": given},
    extra={"original_files": [given["path"]]}), "model_to_refine.pdb"),
    "Input model")
  # a record that has no stage, and a session file of the old form (the
  # path only): as before
  for stage in (None, ""):
    assert_equal(described(dict(_best_model("x", "m.pdb"), stage=stage),
      "m.pdb"), "Best refined model")
  no_stage = _best_model("x", "m.pdb")
  del no_stage["stage"]
  assert_equal(described(no_stage, "m.pdb"), "Best refined model")
  folder = tempfile.mkdtemp()
  try:
    session = AgentSession(session_dir=folder)
    session.data["cycles"] = cycles
    session.data["best_files"] = {"model": "/x/old.pdb",
      "data_mtz": "/x/old_data.mtz"}
    old = session.generate_agent_session_summary(
      include_llm_assessment=False)["markdown"]
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  assert_equal(_description(old, "old.pdb"), "Best refined model")
  assert_equal(_description(old, "old_data.mtz"),
    "Reflection data with R-free flags")
  print("  PASSED")


def test_a_model_that_was_only_measured_is_still_the_input_model():
  """The user gave overall_best.pdb; phenix.model_vs_data measured it
  and lists it among its output files.  A program that only measures
  wrote no model: the file is the input model (it was "Best model from
  automated building").  The same for a program that writes maps only
  (phenix.polder) and for a run that failed.  A successful cycle of a
  program that writes a model, and lists the file, did write it."""
  print("Test: a_model_that_was_only_measured_is_still_the_input_model")
  record = _best_model("autobuild_output", "overall_best.pdb")
  extra = {"original_files": [record["path"]]}
  for program in ("phenix.model_vs_data", "phenix.molprobity",
                  "phenix.polder"):
    measured = [_cycle(1, program, metrics={"r_free": 0.29},
      output_files=[record["path"]])]
    assert_equal(_description(_summary(measured, best={"model": record},
      extra=extra), "overall_best.pdb"), "Input model", program)
    # ... also where the cycle has its program in its command only
    measured[0].update(program="", command=program + " /x/overall_best.pdb")
    assert_equal(_description(_summary(measured, best={"model": record},
      extra=extra), "overall_best.pdb"), "Input model", program)
  predicted = [_cycle(1, "phenix.predict_and_build", output_files=[
    record["path"]])]
  predicted[0]["command"] = (
    "phenix.predict_and_build seq.fa stop_after_predict=True")
  assert_equal(_description(_summary(predicted, best={"model": record},
    extra=extra), "overall_best.pdb"), "Input model")
  failed = [_cycle(1, "phenix.refine", result="FAILED: Sorry: symmetry",
    output_files=[record["path"]])]
  assert_equal(_description(_summary(failed, best={"model": record},
    extra=extra), "overall_best.pdb"), "Input model")
  wrote = [_cycle(1, "phenix.refine", output_files=[record["path"]])]
  assert_equal(_description(_summary(wrote, best={"model": record},
    extra=extra), "overall_best.pdb"), "Best model from automated building")
  built = [_cycle(1, "phenix.autobuild", metrics={"r_free": 0.29},
    output_files=[record["path"]])]
  assert_equal(_description(_summary(built, best={"model": record},
    extra=extra), "overall_best.pdb"), "Best model from automated building")
  # ... also where the cycle lists it by a path from the session
  # folder or the folder above it, and the summary is made elsewhere
  folder = tempfile.mkdtemp()
  try:
    session = AgentSession(session_dir=os.path.join(folder, "ai_agent"))
    for base in (folder, os.path.join(folder, "ai_agent")):
      full = os.path.join(base, "sub_01", "overall_best.pdb")
      session.data.update(
        cycles=[_cycle(1, "phenix.autobuild", metrics={"r_free": 0.29},
          output_files=[os.path.join("sub_01", "overall_best.pdb")])],
        best_files={"best": {"model": dict(_best_model(
          "autobuild_output", "overall_best.pdb"), path=full)}},
        original_files=[full])
      markdown = session.generate_agent_session_summary(
        include_llm_assessment=False)["markdown"]
      assert_equal(_description(markdown, "overall_best.pdb"),
        "Best model from automated building", base)
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


def test_a_command_that_was_not_started_is_no_run():
  """The only ligandfit of the session has the result "IGNORED: ..."
  (the command failed on its input, or the client did not start it):
  the ligand-fitting stage was not run, and the summary says so.  A
  ligandfit that ran and failed is a run, as before.  A row whose
  result has no "SUCCESS" shows no words of a success ("Ligand
  fitted")."""
  print("Test: a_command_that_was_not_started_is_no_run")
  plan = _plan([
    _stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("ligand_fitting", "complete", 0, ["phenix.ligandfit"])])
  def cycles(result):
    return [_cycle(1, "phenix.refine", metrics={"r_free": 0.25}),
            _cycle(2, "phenix.ligandfit", result=result)]
  # (also a duplicate the client refused, and a command the client
  # blocked and recorded no result for)
  for result in ("IGNORED: command was not started",
                 "IGNORED: Sorry: unknown parameter",
                 "Duplicate of cycle 2 - stopped after 3 retries",
                 "Agent could not find alternative action", "", None):
    assert_equal(_not_run_lines(cycles(result), plan=plan),
                 ["ligand fitting"], result)
  for result in ("FAILED: Sorry: no ligand found", "TIMEOUT", SUCCESS):
    assert_equal(_not_run_lines(cycles(result), plan=plan), [], result)
  # the client counts a cycle for the stage when it chooses the
  # program, before the command is run: the count alone is no run
  counted = _plan([
    _stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("ligand_fitting", "active", 1, ["phenix.ligandfit"])])
  assert_equal(_not_run_lines(cycles("IGNORED: command was not started"),
    plan=counted), ["ligand fitting"])
  assert_equal(_not_run_lines(cycles("FAILED: Sorry: no ligand found"),
    plan=counted), [])
  # ... nor is the count for another program run during the stage
  other = [_cycle(1, "phenix.refine", metrics={"r_free": 0.25}),
           _cycle(2, "phenix.pdbtools")]
  assert_equal(_not_run_lines(other, plan=counted), ["ligand fitting"])
  # a stage that has no name does not stop the summary
  partial = {"phases": [{"programs": ["phenix.ligandfit"]}]}
  assert_equal(_not_run_lines(other, plan=partial), ["unknown"])
  for result, shown in (
      ("SKIPPED", False), ("TIMEOUT", False), ("Cancelled: by the user", False),
      ("Duplicate of cycle 1 - stopped after 3 retries", False),
      ("Ended: Repeated duplicate of cycle 1", False),
      ("Agent could not find alternative action", False), ("", False),
      ("SUCCESS: model exception.pdb", True),
      ("IGNORED: command was not started", False),
      ("FAILED: Sorry: no ligand found", False), (SUCCESS, True)):
    row = [r for r in _rows(_summary(cycles(result)), "Cycle")
           if r[1] == "ligandfit"]
    assert_equal(len(row), 1, result)
    assert_equal("Ligand fitted" in " ".join(row[0]), shown, result)
    assert_equal("OK" in row[0], shown, result)
  print("  PASSED")


def test_a_data_file_without_flags_is_not_said_to_have_them():
  """The data file is said to have R-free flags when its record says so
  (beta-blip live run: beta_blip_P3221.mtz, "no R-free flags yet"), or
  when it is the file the session locked as the one with the flags."""
  print("Test: a_data_file_without_flags_is_not_said_to_have_them")
  cycles = [_cycle(1, "phenix.voyager.picard", metrics={"tfz": 31.29})]
  plain = {"path": "/x/beta_blip_P3221.mtz", "category": "data_mtz",
    "stage": "data_mtz", "score": 50.0, "metrics": {}, "cycle": 0,
    "reason": "First data MTZ file (no R-free flags yet)"}
  text = _description(_summary(cycles, best={"data_mtz": plain}),
    "beta_blip_P3221.mtz")
  assert_equal(text, "Reflection data")
  # nor when the session locked another file as the one with the flags
  assert_equal(_description(_summary(cycles, best={"data_mtz": plain},
    extra={"rfree_mtz": "/x/refine_001_data.mtz"}),
    "beta_blip_P3221.mtz"), text)
  flagged = {"path": "/x/refine_001_data.mtz", "category": "data_mtz",
    "stage": "original_data_mtz", "score": 100.0, "cycle": 2,
    "metrics": {"r_free": 0.2791, "has_rfree_flags": True},
    "reason": "First data MTZ with R-free flags (locked)"}
  assert_equal(_description(_summary(cycles, best={"data_mtz": flagged}),
    "refine_001_data.mtz"), "Reflection data with R-free flags")
  # the one data file the user gave, where the client found flags in
  # the input data
  def input_data(given, flags):
    return _description(_summary(cycles, best={"data_mtz": plain},
      extra={"original_files": given, "input_mtz_has_rfree": flags}),
      "beta_blip_P3221.mtz")
  mtz = "/x/beta_blip_P3221.mtz"
  assert_equal(input_data([mtz, "/x/m.pdb"], True),
    "Reflection data with R-free flags")
  # ... not when it found none, when the answer is for two data files,
  # or when the best data file is not the one the user gave
  for given, flags in (([mtz, "/x/m.pdb"], False), ([mtz, "/x/m.pdb"], None),
      ([mtz, "/x/other.mtz"], True), (["/x/other.mtz"], True)):
    assert_equal(input_data(given, flags), "Reflection data",
      str((given, flags)))
  # the record does not say, but the session locked this file
  locked = dict(plain, path="/x/with_flags.mtz", reason="x")
  assert_equal(_description(_summary(cycles, best={"data_mtz": locked},
    extra={"rfree_mtz": "/x/with_flags.mtz"}), "with_flags.mtz"),
    "Reflection data with R-free flags")
  # ... under another spelling of its path
  here = dict(plain, path=os.path.abspath("with_flags.mtz"), reason="x")
  assert_equal(_description(_summary(cycles, best={"data_mtz": here},
    extra={"rfree_mtz": "with_flags.mtz"}), "with_flags.mtz"),
    "Reflection data with R-free flags")
  print("  PASSED")


def _stage(name, status, cycles_used, programs):
  return {"id": name, "programs": programs, "status": status,
    "cycles_used": cycles_used, "max_cycles": 2, "success_criteria": {},
    "description": name.replace("_", " ")}


def _plan(stages):
  return {"goal": "Refine and fit ligand", "template_id": "t",
    "current_stage_index": len(stages) - 1, "stages": stages}


def _not_run_lines(*args, **kwds):
  """What the summary says was not run: for each such line, the names
  after the colon."""
  return [l.split(":", 1)[1].strip(" *")
    for l in _summary(*args, **kwds).split("\n") if "not run" in l.lower()]


def test_summary_names_the_plan_stages_that_did_not_run():
  """nsf-d2 live session: the plan ended "all stages complete" with the
  ligand fitting, the final refinement and the polder stage at 0
  cycles.  The summary names the stages that were not run:
  the ligand fitting and the ligand validation.  Not named: the final
  refinement (a refinement ran), a skipped stage, a stage that ran."""
  print("Test: summary_names_the_plan_stages_that_did_not_run")
  cycles = [
    _cycle(1, "phenix.xtriage", metrics={"resolution": 1.9}),
    _cycle(2, "phenix.refine", metrics={"r_free": 0.2791}),
    _cycle(3, "phenix.molprobity", metrics={"clashscore": 2.64}),
    _cycle(4, "STOP", result=END),
  ]
  live = _plan([
    _stage("data_assessment", "complete", 1, ["phenix.xtriage"]),
    _stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("ligand_fitting", "complete", 0, ["phenix.ligandfit"]),
    _stage("final_refinement", "complete", 0, ["phenix.refine"]),
    _stage("model_rebuilding", "skipped", 0, ["phenix.autobuild"]),
    _stage("ligand_validation", "complete", 0, ["phenix.polder"]),
    _stage("validation", "complete", 1, ["phenix.molprobity"]),
  ])
  lines = _not_run_lines(cycles, plan=live)
  assert_equal(len(lines), 1)
  assert_equal(lines[0], "ligand fitting, ligand validation")
  # the text the assessment is written from says it too
  told = _not_run_lines(cycles, plan=live, for_llm=True)
  assert_equal(len(told), 1)
  assert_equal(told[0], "ligand fitting, ligand validation")
  assert_equal(_not_run_lines(cycles, for_llm=True), [])
  # the same whatever the plan called the stage: failed, pending (the
  # plan was held before it), active
  for status in ("failed", "pending", "active"):
    plan = _plan([_stage("refinement", "complete", 1, ["phenix.refine"]),
      _stage("ligand_fitting", status, 0, ["phenix.ligandfit"]),
      _stage("validation", "complete", 1, ["phenix.molprobity"])])
    lines = _not_run_lines(cycles, plan=plan)
    assert_equal(len(lines), 1)
    assert_equal(lines[0], "ligand fitting")
  # a program of the stage that ran and failed was run (the table shows
  # its failure), whether or not the plan counted a cycle for the stage
  failed = cycles[:3] + [_cycle(4, "phenix.ligandfit",
    result="FAILED: Sorry: no ligand"), _cycle(5, "STOP", result=END)]
  assert_equal(_not_run_lines(failed, plan=live), ["ligand validation"])
  tried = _plan([_stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("ligand_fitting", "failed", 1, ["phenix.ligandfit"]),
    _stage("validation", "complete", 1, ["phenix.molprobity"])])
  assert_equal(_not_run_lines(failed, plan=tried), [])
  # ... and a count with no cycle of the stage's programs is no run
  assert_equal(_not_run_lines(cycles, plan=tried), ["ligand fitting"])
  # a variant of a stage's program is a run of the stage, as for the plan
  rebuilt = _plan([_stage("model_rebuilding", "pending", 0,
    ["phenix.autobuild"])])
  assert_equal(_not_run_lines([_cycle(1, "phenix.autobuild_denmod")],
    plan=rebuilt), [])
  assert_equal(_not_run_lines([_cycle(1, "phenix.refine")], plan=rebuilt),
    ["model rebuilding"])
  # a refinement is no run of a rebuilding stage that lists AutoBuild
  # and then refinement (the plan for "refine and rebuild")
  rebuild = _plan([_stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("model_rebuilding", "pending", 0,
      ["phenix.autobuild", "phenix.refine"]),
    _stage("validation", "complete", 1, ["phenix.molprobity"])])
  assert_equal(_not_run_lines(cycles, plan=rebuild), ["model rebuilding"])
  assert_equal(_not_run_lines(cycles[:3] + [_cycle(4, "phenix.autobuild")],
    plan=rebuild), [])
  # ... unless the plan counted a cycle for the stage: the refinement
  # was then run in it
  counted = _plan([_stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("model_rebuilding", "complete", 1,
      ["phenix.autobuild", "phenix.refine"]),
    _stage("validation", "complete", 1, ["phenix.molprobity"])])
  assert_equal(_not_run_lines(cycles, plan=counted), [])
  # two stages of one program (a refinement and a final refinement),
  # and neither ran: both are named
  two = _plan([_stage("data_assessment", "complete", 1, ["phenix.xtriage"]),
    _stage("initial_refinement", "pending", 0, ["phenix.refine"]),
    _stage("ligand_fitting", "pending", 0, ["phenix.ligandfit"]),
    _stage("final_refinement", "pending", 0, ["phenix.refine"])])
  assert_equal(_not_run_lines([_cycle(1, "phenix.xtriage")], plan=two),
    ["initial refinement, ligand fitting, final refinement"])
  # ... but one of several ways of doing a stage is a run of it
  ways = _plan([_stage("molecular_replacement", "pending", 0,
    ["phenix.phaser", "phenix.voyager.picard", "phenix.predict_and_build"]),
    _stage("refinement", "complete", 1, ["phenix.refine"])])
  assert_equal(_not_run_lines([_cycle(1, "phenix.voyager.picard"),
    _cycle(2, "phenix.refine")], plan=ways), [])
  assert_equal(_not_run_lines([_cycle(1, "phenix.refine")], plan=ways),
    ["molecular replacement"])
  # a plan of an older session file calls its stages "phases"
  older = dict(live)
  older["phases"] = older.pop("stages")
  assert_equal(_not_run_lines(cycles, plan=older),
    ["ligand fitting, ligand validation"])
  # nothing to say
  done = _plan([_stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("final_refinement", "complete", 0, ["phenix.refine"]),
    _stage("model_rebuilding", "skipped", 0, ["phenix.autobuild"]),
    _stage("validation", "complete", 1, ["phenix.molprobity"])])
  for plan in (done, None, {}, _plan([]),
      _plan([_stage("no_programs", "pending", 0, [])])):
    assert_equal(_not_run_lines(cycles, plan=plan), [])
  print("  PASSED")


def test_stages_the_user_did_not_ask_for_are_not_named():
  """The stages after a requested stop were not asked for (beta-blip
  live session: "solve by molecular replacement, then stop"); the stage
  of the program to stop after, and those before it, were.  A stage of
  programs the user excluded, and any stage once the user's limit of
  cycles is reached, are not named either."""
  print("Test: stages_the_user_did_not_ask_for_are_not_named")
  def not_run(cycles, plan, **directives):
    return _not_run_lines(cycles, plan=plan,
      extra={"directives": directives})
  mr = [_cycle(1, "phenix.voyager.picard", metrics={"tfz": 31.29}),
    _cycle(2, "STOP", result=END)]
  mr_plan = _plan([
    _stage("molecular_replacement", "complete", 1,
      ["phenix.phaser", "phenix.voyager.picard"]),
    _stage("initial_refinement", "active", 0, ["phenix.refine"]),
    _stage("validation", "pending", 0, ["phenix.molprobity"])])
  assert_equal(not_run(mr, mr_plan, stop_conditions={
    "after_program": "phenix.voyager.picard", "skip_validation": True,
    "stop_after_requested": True}), [])
  # (with no such request they are named: also when the directives
  # only hold a program to reach, which is not a request to stop)
  for stop in ({}, {"after_program": "phenix.voyager.picard",
      "stop_after_requested": False}, {"max_refine_cycles": 3}):
    assert_equal(not_run(mr, mr_plan, stop_conditions=stop),
      ["initial refinement, validation"], str(stop))
  # "refine, fit the ligand, then stop", and the ligand was never
  # fitted: that stage was asked for; the validation after it was not
  cycles = [_cycle(1, "phenix.xtriage"), _cycle(2, "phenix.refine"),
    _cycle(3, "phenix.molprobity"), _cycle(4, "STOP", result=END)]
  plan = _plan([
    _stage("data_assessment", "complete", 1, ["phenix.xtriage"]),
    _stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("ligand_fitting", "pending", 0, ["phenix.ligandfit"]),
    _stage("ligand_validation", "pending", 0, ["phenix.polder"])])
  stop = {"after_program": "phenix.ligandfit", "stop_after_requested": True}
  assert_equal(not_run(cycles, plan, stop_conditions=stop),
    ["ligand fitting"])
  fitted = cycles[:3] + [_cycle(4, "phenix.ligandfit")]
  assert_equal(not_run(fitted, plan, stop_conditions=stop), [])
  # "fit the ligand, refine the complex, then stop": the program to
  # stop after is in the stage before the ligand fitting and in the one
  # after it.  The directives name the ligand fitting, so it was asked
  # for; the later refinement cannot be told from the earlier one
  twice = _plan([
    _stage("refinement", "complete", 1, ["phenix.refine"]),
    _stage("ligand_fitting", "pending", 0, ["phenix.ligandfit"]),
    _stage("final_refinement", "pending", 0, ["phenix.refine"]),
    _stage("validation", "pending", 0, ["phenix.molprobity"])])
  ended = cycles[:2] + [_cycle(3, "STOP", result=END)]
  after_refine = {"after_program": "phenix.refine",
    "stop_after_requested": True}
  assert_equal(not_run(ended, twice, stop_conditions=dict(after_refine,
    start_with_program="phenix.ligandfit")), ["ligand fitting"])
  assert_equal(not_run(ended, twice, stop_conditions=after_refine,
    workflow_preferences={"prefer_programs": ["phenix.ligandfit"]}),
    ["ligand fitting"])
  # ("refine, then stop": the ligand fitting was not asked for)
  assert_equal(not_run(ended, twice, stop_conditions=after_refine), [])
  # a stop after a program that is in no stage: nothing is named
  assert_equal(not_run(cycles, plan, stop_conditions={
    "after_program": "phenix.map_to_model",
    "stop_after_requested": True}), [])
  # the limit of cycles: reached (three programs ran), or not
  assert_equal(not_run(cycles, plan, stop_conditions={"after_cycle": 3}), [])
  assert_equal(not_run(cycles, plan, stop_conditions={"after_cycle": 2}), [])
  assert_equal(not_run(cycles, plan, stop_conditions={"after_cycle": 4}),
    ["ligand fitting, ligand validation"])
  # ... the same where the cycle that ends the session names no program
  no_stop = cycles[:-1] + [_cycle(len(cycles), "", result=END)]
  assert_equal(not_run(no_stop, plan, stop_conditions={"after_cycle": 3}), [])
  assert_equal(not_run(no_stop, plan, stop_conditions={"after_cycle": 4}),
    ["ligand fitting, ligand validation"])
  # (the cycles are counted as the stop check counts them: a cycle
  # that failed with no program is one of them)
  no_program = [cycles[0], {"cycle_number": 2, "program": "",
    "result": "FAILED: server error"}, cycles[1],
    _cycle(4, "STOP", result=END)]
  assert_equal(not_run(no_program, plan, stop_conditions={"after_cycle": 3}),
    [])
  assert_equal(not_run(no_program, plan, stop_conditions={"after_cycle": 4}),
    ["ligand fitting, ligand validation"])
  # programs the user excluded: a stage of only such programs
  for excluded in ("phenix.ligandfit", "phenix.LigandFit"):
    assert_equal(not_run(cycles, plan, workflow_preferences={
      "skip_programs": [excluded]}), ["ligand validation"])
  assert_equal(not_run(cycles, plan, workflow_preferences={
    "skip_programs": ["phenix.polder", "phenix.ligandfit"]}), [])
  both = _plan(plan["stages"][:2] + [_stage("ligand_fitting", "pending", 0,
    ["phenix.ligandfit", "phenix.refine_ligand"])])
  assert_equal(not_run(cycles, both, workflow_preferences={
    "skip_programs": ["phenix.ligandfit"]}), ["ligand fitting"])
  # a rebuilding stage that lists AutoBuild and then refinement is a
  # stage of AutoBuild: with AutoBuild excluded it was not asked for
  rebuild = _plan(plan["stages"][:2] + [_stage("model_rebuilding",
    "pending", 0, ["phenix.autobuild", "phenix.refine"])])
  assert_equal(not_run(cycles, rebuild), ["model rebuilding"])
  assert_equal(not_run(cycles, rebuild, workflow_preferences={
    "skip_programs": ["phenix.autobuild"]}), [])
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
