"""
Tests that a validation counts for the model it was run on.

validation_done was set by the first successful validation and stayed
set, so after a later refinement or rebuild the workflow was "complete"
and stopped with the earlier model's validation while the later model
was the one selected.  A successful refinement, model-building step or
phenix.pdbtools run after a validation clears validation_done, so the
later model is validated before the workflow is complete.  A prediction
alone (stop_after_predict=true) and a failed run do not.

A run whose last model-changing step precedes its validation ends as
before, and a run that validates after each refinement ends (each
validation needs a new model, and phenix.refine is no longer offered
after REFINE_LIMIT refinements).

The inputs are made-up file names and histories; no structure or
reflection file is opened.

Run with: python tests/tst_validation_cleared_by_later_model.py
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

# Imported here, not inside a try: a failed import must fail the test.
from agent import workflow_engine
from agent import workflow_state

_TREE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

XTRIAGE = {"program": "phenix.xtriage", "result": "SUCCESS",
  "command": "phenix.xtriage data.mtz", "analysis": {"resolution": 2.0}}
PHASER = {"program": "phenix.phaser", "result": "SUCCESS",
  "command": "phenix.phaser data.mtz search.pdb seq.fa",
  "analysis": {"tfz": 12.0}}
MTRIAGE = {"program": "phenix.mtriage", "result": "SUCCESS",
  "command": "phenix.mtriage map.ccp4", "analysis": {"resolution": 3.0}}

# Number of refinements after which the workflow engine no longer offers
# phenix.refine when R-free stays above the target (_is_at_target).
REFINE_LIMIT = 3


def _refine(r_free, n, result="SUCCESS"):
  """History entry of refinement number n."""
  analysis = {}
  if r_free is not None:
    analysis = {"r_free": r_free, "r_work": r_free - 0.04}
  return {"program": "phenix.refine", "result": result,
    "command": "phenix.refine model_%d.pdb data.mtz" % n,
    "analysis": analysis, "output_files": ["refine_%03d_001.pdb" % n]}


def _molprobity(model="model.pdb"):
  return {"program": "phenix.molprobity", "result": "SUCCESS",
    "command": "phenix.molprobity %s" % model, "analysis": {}}


def _entry(program, arguments="model.pdb", result="SUCCESS"):
  return {"program": program, "result": result,
    "command": "%s %s" % (program, arguments), "analysis": {}}


def _names(n):
  """File names after n refinements."""
  names = ["data.mtz", "seq.fa", "PHASER.1.pdb"]
  for i in range(1, n + 1):
    names += ["refine_%03d_001.pdb" % i, "refine_%03d_001.mtz" % i]
  return names


def _validated(history):
  return workflow_state._analyze_history(history)["validation_done"]


def _state(history, n, directives=None):
  return workflow_state.detect_workflow_state(
    history, _names(n), directives=directives, files_local=False)


def test_modules_are_from_this_tree():
  """The modules under test are the ones next to this test file."""
  import libtbx.langchain.agent.workflow_engine as engine_by_full_name
  for module in (workflow_engine, workflow_state, engine_by_full_name):
    path = os.path.abspath(module.__file__)
    print("  module: %s" % path)
    assert path.startswith(_TREE + os.sep), (
      "%s is not under %s" % (path, _TREE))
  print("  PASSED")


def test_later_refinement_clears_validation():
  """refine, validate, refine: the validation is of the earlier model."""
  for r_free in (0.21, 0.30):
    tag = "refine(0.22), molprobity, refine(%.2f)" % r_free
    history = [XTRIAGE, PHASER, _refine(0.22, 1), _molprobity(),
               _refine(r_free, 2)]
    assert_equal(_validated(history), False, tag + ": validation_done")
    state = _state(history, 2)
    print("  %s: state=%s valid=%s" % (
      tag, state["state"], state["valid_programs"]))
    assert state["state"] != "complete", (
      "%s: state is %r" % (tag, state["state"]))
    assert state["valid_programs"] != ["STOP"], (
      "%s: valid programs are %r" % (tag, state["valid_programs"]))
  # R-free 0.21 is at the target: the step is the validation
  history = [XTRIAGE, PHASER, _refine(0.22, 1), _molprobity(),
             _refine(0.21, 2)]
  state = _state(history, 2)
  assert_equal(state["step_info"]["step"], "validate", "step")
  assert_in("phenix.molprobity", state["valid_programs"], "validate")
  print("  PASSED")


def test_validation_of_later_model_completes():
  """refine, validate, refine, validate: complete, as after the first
  validation."""
  history = [XTRIAGE, PHASER, _refine(0.22, 1), _molprobity()]
  first = _state(history, 1)
  history += [_refine(0.21, 2), _molprobity()]
  assert_equal(_validated(history), True, "validation_done")
  second = _state(history, 2)
  print("  first: state=%s valid=%s; second: state=%s valid=%s" % (
    first["state"], first["valid_programs"],
    second["state"], second["valid_programs"]))
  for tag, state in (("first", first), ("second", second)):
    assert_equal(state["state"], "complete", tag + ": state")
    assert_equal(state["valid_programs"], ["STOP"], tag + ": valid programs")
  print("  PASSED")


def test_last_model_before_validation_is_unchanged():
  """Histories whose last model-changing step precedes the validation
  keep validation_done and end as complete with STOP."""
  histories = {
    "refine, molprobity":
      ([XTRIAGE, PHASER, _refine(0.22, 1), _molprobity()], 1),
    "refine, refine, molprobity":
      ([XTRIAGE, PHASER, _refine(0.24, 1), _refine(0.22, 2),
        _molprobity()], 2),
    "refine, molprobity, model_vs_data":
      ([XTRIAGE, PHASER, _refine(0.22, 1), _molprobity(),
        _entry("phenix.model_vs_data", "model.pdb data.mtz")], 1),
    "refine, molprobity, xtriage":
      ([XTRIAGE, PHASER, _refine(0.22, 1), _molprobity(), XTRIAGE], 1),
    "refine, molprobity, failed refine":
      ([XTRIAGE, PHASER, _refine(0.22, 1), _molprobity(),
        _refine(None, 2, result="FAILED: Sorry: bad input")], 1),
  }
  for tag in sorted(histories):
    history, n = histories[tag]
    assert_equal(_validated(history), True, tag + ": validation_done")
    state = _state(history, n)
    assert_equal(state["state"], "complete", tag + ": state")
    assert_equal(state["valid_programs"], ["STOP"], tag + ": valid programs")
  print("  PASSED")


def test_validation_naming_a_refined_model_is_kept():
  """A validation is not a model change, also when its command names a
  file of a refinement (refine_001_001.pdb)."""
  history = [XTRIAGE, PHASER, _refine(0.22, 1),
             _molprobity("refine_001_001.pdb")]
  assert_equal(_validated(history), True, "validation_done")
  state = _state(history, 1)
  assert_equal(state["state"], "complete", "state")
  history.append(_entry("phenix.model_vs_data",
    "refine_001_001.pdb refine_001_001.mtz"))
  assert_equal(_validated(history), True, "validation_done after a second")
  print("  PASSED")


def test_which_programs_clear_validation():
  """Successful refinement and model-building programs and
  phenix.pdbtools clear validation_done; the other programs and failed
  runs do not."""
  start = [_refine(0.22, 1), _molprobity()]
  clearing = ["phenix.refine", "phenix.real_space_refine",
    "phenix.autobuild", "phenix.phaser", "phenix.dock_in_map",
    "phenix.map_to_model", "phenix.predict_and_build", "phenix.pdbtools"]
  keeping = ["phenix.xtriage", "phenix.mtriage", "phenix.polder",
    "phenix.ligandfit", "phenix.map_sharpening",
    "phenix.molprobity", "phenix.model_vs_data", "phenix.map_correlations",
    "phenix.validation_cryoem", "phenix.holton_geometry_validation"]
  for program in clearing:
    assert_equal(_validated(start + [_entry(program)]), False,
      "%s after a validation: validation_done" % program)
    assert_equal(
      _validated(start + [_entry(program, result="FAILED: Sorry: no")]),
      True, "failed %s after a validation: validation_done" % program)
    assert_equal(_validated(start + [_entry(program), _molprobity()]),
      True, "%s, then a validation: validation_done" % program)
  for program in keeping:
    assert_equal(_validated(start + [_entry(program)]), True,
      "%s after a validation: validation_done" % program)
  # the name of the program decides, with or without "phenix."
  assert_equal(_validated(start + [_entry("refine")]), False,
    "refine (no prefix) after a validation: validation_done")
  # an entry with a command and no program name: the first word of the
  # command is the program
  no_name = {"program": "", "result": "SUCCESS",
    "command": "/usr/local/bin/phenix.refine model.pdb data.mtz"}
  assert_equal(_validated(start + [no_name]), False,
    "refine entry without a program name: validation_done")
  no_name = {"program": "", "result": "SUCCESS",
    "command": "phenix.xtriage refine_001_001.mtz"}
  assert_equal(_validated(start + [no_name]), True,
    "xtriage entry without a program name: validation_done")
  # the first word of the command is read as a shell reads it
  for command in ('"phenix.refine" model.pdb data.mtz',
                  "'/opt/my tools/phenix.refine' model.pdb data.mtz",
                  # a blank in the path, written the two other ways
                  "/opt/my\\ tools/phenix.refine model.pdb data.mtz",
                  '"C:\\Program Files\\Phenix\\phenix.refine" model.pdb',
                  # other paths with backslashes, read as before
                  "\\\\server\\share\\bin\\phenix.refine model.pdb",
                  "bin\\phenix.refine model.pdb",
                  "./bin\\phenix.refine model.pdb",
                  "C:/Phenix/bin\\phenix.refine model.pdb",
                  '"\\\\server\\share/bin\\phenix.refine" model.pdb',
                  "C:\\Phenix\\phenix.refine model.pdb out=C:\\results\\",
                  '"C:\\Program Files/Phenix/phenix.refine" model.pdb',
                  # (quotes around a part of the first word only)
                  '"C:\\phenix.refine tools\\bin"/phenix.refine model.pdb',
                  '"/opt/my\\ tools"/phenix.refine model.pdb data.mtz',
                  # (a quote with a backslash before it inside the quotes)
                  '"/opt\\phenix.refine dir\\" name/phenix.refine" model.pdb',
                  '"/opt/my tools"/phenix\\.refine model.pdb data.mtz',
                  "C:\\Phenix\\bin\\phenix.refine model.pdb data.mtz"):
    no_name = {"program": "", "result": "SUCCESS", "command": command}
    assert_equal(_validated(start + [no_name]), False,
      "command %r: validation_done" % command)
  # a quote that is not closed: the command is split at spaces
  no_name = {"program": "", "result": "SUCCESS",
    "command": '"phenix.refine model.pdb'}
  assert_equal(_validated(start + [no_name]), True,
    "command that starts with a quote that is not closed: validation_done")
  no_name = {"program": "", "result": "SUCCESS",
    "command": 'phenix.refine model.pdb title="my run'}
  assert_equal(_validated(start + [no_name]), False,
    "command with a later quote that is not closed: validation_done")
  # an entry with neither is not a model change
  assert_equal(_validated(start + [{"result": "SUCCESS"}]), True,
    "entry without program and command: validation_done")
  # an entry that is a string: its first word is the program, for a
  # step that changes the model
  assert_equal(_validated(start + ["phenix.refine b.pdb"]), False,
    "string entry, refine last: validation_done")
  assert_equal(_validated(start + ["phenix.xtriage refine_001.mtz"]), True,
    "string entry, xtriage last: validation_done")
  # ... and a word for "not known" in place of the name is no name
  for name in ("unknown", " Unknown ", "none", "  ", None):
    no_name = {"program": name, "result": "SUCCESS",
      "command": "phenix.refine model.pdb data.mtz"}
    assert_equal(_validated(start + [no_name]), False,
      "refine entry named %r: validation_done" % name)
    no_name["command"] = "phenix.xtriage refine_001_001.mtz"
    assert_equal(_validated(start + [no_name]), True,
      "xtriage entry named %r: validation_done" % name)
  # a command of blank characters only (a shell does not split at all
  # of them: a no-break space) is no command, whatever the name
  for blank in (u"\u00a0", u"\x0b\x1c\u2003", u" \u00a0 ", "", "  "):
    assert_equal(workflow_state._changes_model("", blank), False,
      "_changes_model with a command of blanks %r" % blank)
    for name in ("", "unknown", "  ", None):
      no_name = {"program": name, "result": "SUCCESS", "command": blank}
      assert_equal(_validated(start + [no_name]), True,
        "command of blanks %r, named %r: validation_done" % (blank, name))
    assert_equal(_validated(start + [blank]), True,
      "string entry of blanks %r: validation_done" % blank)
  # a string says which program ran by its first word, where that is
  # a program of programs.yaml (tst_history_analysis.py), so it can be
  # the validation itself
  assert_equal(
    _validated(["phenix.refine a.pdb", "phenix.molprobity a.pdb"]), True,
    "string entries, molprobity last: validation_done")
  assert_equal(
    _validated(["phenix.molprobity a.pdb", "phenix.refine a.pdb"]), False,
    "string entries, refine last: validation_done")
  assert_equal(
    _validated(["phenix.refine a.pdb", "sh run.sh phenix.molprobity a.pdb"]),
    False, "string entries, another first word: validation_done")
  print("  PASSED")


def test_prediction_alone_keeps_validation():
  """phenix.predict_and_build with stop_after_predict=true gives a
  prediction and no new model of the structure; a full run does."""
  start = [_refine(0.22, 1), _molprobity()]
  # the value can be quoted, as a shell reads it
  for value in ("true", "True", '"True"', "'true'"):
    arguments = "seq.fa data.mtz stop_after_predict=%s" % value
    entry = _entry("phenix.predict_and_build", arguments)
    assert_equal(_validated(start + [entry]), True,
      "predict_and_build %s: validation_done" % arguments)
  # with its scope, as the command builder writes it
  for arguments in (
      "input_files.seq_file=seq.fa predict_and_build.stop_after_predict=True",
      "seq.fa predict_and_build.stop_after_predict=true"):
    entry = _entry("phenix.predict_and_build", arguments)
    assert_equal(_validated(start + [entry]), True,
      "predict_and_build %s: validation_done" % arguments)
  # predict_full_done is read the same way: a prediction alone is no
  # full run, with the value quoted or the scope before the argument
  for arguments, full in (
      ("seq.fa data.mtz", True),
      ("seq.fa stop_after_predict=true", False),
      ('seq.fa stop_after_predict="true"', False),
      ("seq.fa predict_and_build.stop_after_predict=True", False),
      # as master read them: dashes before, punctuation after
      ("seq.fa --stop_after_predict=True", False),
      ("seq.fa stop_after_predict=true, then stop", False),
      # text inside another argument's value is no argument
      ("input_files.seq_file=/tmp/sample.stop_after_predict=true", True)):
    assert_equal(workflow_state._prediction_alone(
      "phenix.predict_and_build " + arguments), not full, arguments)
    info = workflow_state._analyze_history(
      start + [_entry("phenix.predict_and_build", arguments)])
    assert_equal(info["predict_done"], True, arguments)
    assert_equal(info["predict_full_done"], full,
      "predict_and_build %s: predict_full_done" % arguments)
  # a quote that is not closed elsewhere in the command
  entry = _entry("phenix.predict_and_build",
    'seq.fa stop_after_predict="True" title="my run')
  assert_equal(_validated(start + [entry]), True,
    "predict_and_build, quote not closed: validation_done")
  # the argument inside a quoted value of another one is not it
  for arguments in ("seq.fa data.mtz",
                    "seq.fa data.mtz stop_after_predict=False",
                    "stop_after_predict=true_seq.fa data.mtz",
                    'seq.fa title="with stop_after_predict=true later"'):
    entry = _entry("phenix.predict_and_build", arguments)
    assert_equal(_validated(start + [entry]), False,
      "predict_and_build %s: validation_done" % arguments)
  # the argument belongs to predict_and_build: for another program, or
  # as part of a file name, it does not keep the validation
  for arguments in ("stop_after_predict=true_model.pdb data.mtz",
                    "model.pdb data.mtz stop_after_predict=true"):
    entry = _entry("phenix.refine", arguments)
    assert_equal(_validated(start + [entry]), False,
      "phenix.refine %s: validation_done" % arguments)
  print("  PASSED")


def test_failure_in_status_keeps_validation():
  """A refinement whose failure is given in the entry's status, with an
  empty result, does not clear validation_done."""
  start = [_refine(0.22, 1), _molprobity()]
  def refine(**outcome):
    entry = {"program": "phenix.refine",
      "command": "phenix.refine model.pdb data.mtz"}
    entry.update(outcome)
    return entry
  for outcome in ({"result": "", "status": "FAILED"},
                  {"result": None, "status": "FAILED"},
                  {"status": "FAILED"},
                  {"status": "FAILED: Sorry: bad input"},
                  {"status": "ERROR"},
                  {"status": "error"},
                  {"status": "IGNORED"},
                  {"status": "IGNORED: no such file"},
                  {"result": "FAILED: Sorry: bad input"},
                  {"result": "FAILED: Sorry: bad input",
                   "status": "SUCCESS"}):
    assert_equal(_validated(start + [refine(**outcome)]), True,
      "refine with %r: validation_done" % (outcome,))
  # the result is read as before; the status is read only if the result
  # is empty, and an entry with neither is not a failure
  for outcome in ({"result": "SUCCESS"},
                  {"result": "", "status": "SUCCESS"},
                  {"status": "SUCCESS: Command completed"},
                  {"status": "success"},
                  {"result": "SUCCESS", "status": "FAILED"},
                  {"result": "", "status": ""},
                  {"result": None, "status": None},
                  {}):
    assert_equal(_validated(start + [refine(**outcome)]), False,
      "refine with %r: validation_done" % (outcome,))
  print("  PASSED")


def test_pdbtools_model_is_validated_before_complete():
  """refine, validate, ligandfit, pdbtools: the model with the ligand is
  not the validated one.  Where no refinement follows (the pdbtools
  command names a refined model, which ends the wait for a refinement
  after ligandfit), the step is the validation, not complete."""
  ligandfit = _entry("phenix.ligandfit",
    "data=refine_001_001.mtz model=refine_001_001.pdb ligand=lig.pdb")
  pdbtools = _entry("phenix.pdbtools", "refine_001_001.pdb "
    "ligand_fit_1_1.pdb output.file_name=refine_001_001_with_ligand.pdb")
  history = [XTRIAGE, PHASER, _refine(0.22, 1), _molprobity(),
             ligandfit, pdbtools]
  names = _names(1) + ["lig.pdb", "ligand_fit_1_1.pdb",
                       "refine_001_001_with_ligand.pdb"]
  info = workflow_state._analyze_history(history)
  assert_equal(info["needs_post_ligandfit_refine"], False,
    "needs_post_ligandfit_refine")
  assert_equal(info["validation_done"], False, "validation_done")
  state = workflow_state.detect_workflow_state(
    history, names, files_local=False)
  print("  state=%s valid=%s" % (state["state"], state["valid_programs"]))
  assert_equal(state["step_info"]["step"], "validate", "step")
  assert_in("phenix.molprobity", state["valid_programs"], "valid programs")
  history.append(_molprobity("refine_001_001_with_ligand.pdb"))
  state = workflow_state.detect_workflow_state(
    history, names, files_local=False)
  assert_equal(state["state"], "complete", "state after the validation")
  print("  PASSED")


def test_changes_model_categories_parameter():
  """The categories and programs that change the model, and the text
  that marks a run without a new model, are parameters."""
  assert_equal(workflow_state._changes_model("phenix.pdbtools"), True,
    "phenix.pdbtools")
  assert_equal(workflow_state._changes_model(
    "phenix.pdbtools", programs=()), False, "phenix.pdbtools, no programs")
  assert_equal(workflow_state._changes_model(
    "phenix.polder", programs=("phenix.polder",)), True,
    "phenix.polder as a program")
  assert_equal(workflow_state._changes_model("phenix.predict_and_build",
    "phenix.predict_and_build seq.fa stop_after_predict=true"), False,
    "prediction alone")
  assert_equal(workflow_state._changes_model("phenix.predict_and_build",
    "phenix.predict_and_build seq.fa stop_after_predict=true",
    no_model_arguments=()), True, "prediction alone, no arguments named")
  assert_equal(workflow_state._changes_model(
    "phenix.predict_and_build seq.fa stop_after_predict=true"), False,
    "prediction alone, whole command given as the program")
  assert_equal(workflow_state._changes_model("phenix.predict_and_build",
    "phenix.predict_and_build seq.fa stop_after_predict=True"), False,
    "prediction alone, command not in lower case")
  assert_equal(workflow_state._changes_model("phenix.refine",
    "phenix.refine model.pdb main.number_of_macro_cycles=0",
    no_model_arguments=(
      ("phenix.refine", "main.number_of_macro_cycles=0"),)), False,
    "another program and argument named")
  assert_equal(workflow_state._run_failed("", "DONE"), True,
    "status DONE")
  assert_equal(workflow_state._run_failed(
    "", "DONE", success_statuses=("SUCCESS", "DONE")), False,
    "status DONE named as a success")
  assert_equal(workflow_state._changes_model(
    "", '"phenix.refine" model.pdb'), True, "quoted program in a command")
  assert_equal(workflow_state._changes_model(
    "phenix.molprobity", "phenix.refine model.pdb"), False,
    "the program name is read before the command")
  assert_equal(workflow_state._changes_model("phenix.refine"), True,
    "phenix.refine")
  assert_equal(workflow_state._changes_model("phenix.molprobity"), False,
    "phenix.molprobity")
  assert_equal(workflow_state._changes_model("phenix.autobuild"), True,
    "phenix.autobuild")
  assert_equal(workflow_state._changes_model(
    "phenix.autobuild", categories=("refinement",)), False,
    "phenix.autobuild, refinement only")
  assert_equal(workflow_state._changes_model(
    "phenix.ligandfit", categories=("ligand",)), True,
    "phenix.ligandfit, ligand")
  assert_equal(workflow_state._changes_model(
    "/usr/local/bin/phenix.refine model.pdb"), True, "command with a folder")
  for command in (r"c:\phenix\bin\phenix.refine model.pdb data.mtz",
                  r'"c:\phenix\bin\phenix.refine" model.pdb'):
    assert_equal(workflow_state._changes_model("", command), True, command)
  assert_equal(workflow_state._changes_model(
    "phenix.molprobity refine_001_001.pdb"), False,
    "molprobity command naming a refined model")
  assert_equal(workflow_state._changes_model(""), False, "empty name")
  assert_equal(workflow_state._changes_model("no_such_program"), False,
    "unknown program")
  print("  PASSED")


def test_no_program_look_up_without_a_validation():
  """A history without a validation does not ask which programs change
  the model."""
  def fail(program, command=""):
    raise AssertionError("_changes_model was called for %r" % program)
  saved = workflow_state._changes_model
  workflow_state._changes_model = fail
  try:
    info = workflow_state._analyze_history(
      [XTRIAGE, PHASER, _refine(0.30, 1), _refine(0.28, 2)])
  finally:
    workflow_state._changes_model = saved
  assert_equal(info["validation_done"], False, "validation_done")
  assert_equal(info["refine_done"], True, "refine_done")
  print("  PASSED")


def test_cryoem_later_refinement_clears_validation():
  """The same for real-space refinement."""
  def rsr(map_cc):
    return {"program": "phenix.real_space_refine", "result": "SUCCESS",
      "command": "phenix.real_space_refine model.pdb map.ccp4",
      "analysis": {"map_cc": map_cc}}
  validation = _entry("phenix.validation_cryoem", "model.pdb map.ccp4")
  history = [MTRIAGE, rsr(0.78), validation]
  assert_equal(_validated(history), True, "rsr, validation")
  history.append(rsr(0.80))
  assert_equal(_validated(history), False, "rsr, validation, rsr")
  history.append(validation)
  assert_equal(_validated(history), True, "rsr, validation, rsr, validation")
  print("  PASSED")


def _drive(r_frees, validate_first, molprobity_model, directives=None,
           limit=40):
  """Run the step detection over a made-up run.  At each step
  phenix.refine or phenix.molprobity is taken if offered (the one named
  by validate_first is preferred), otherwise the run ends.

  Returns (steps, history, state after the last step); steps ends with
  None if the run did not end within limit steps."""
  history = [XTRIAGE, PHASER]
  n = 0
  steps = []
  order = ["phenix.refine", "phenix.molprobity"]
  if validate_first:
    order.reverse()
  for i in range(limit):
    state = _state(history, n, directives)
    offered = [p for p in order if p in state["valid_programs"]]
    if not offered:
      return steps, history, state
    if offered[0] == "phenix.refine":
      n += 1
      history.append(_refine(r_frees[min(n, len(r_frees)) - 1], n))
    else:
      history.append(_molprobity(molprobity_model % n))
    steps.append(offered[0])
  steps.append(None)
  return steps, history, _state(history, n, directives)


def test_refine_validate_loop_ends():
  """A run that validates whenever validation is offered, and refines
  otherwise, is refine, validate, refine, validate, ... while R-free
  stays above the target.  It ends after REFINE_LIMIT refinements, or
  after max_refine_cycles refinements if that is fewer, each followed by
  its validation, with STOP as the one program left."""
  REFINE, VALIDATE = "phenix.refine", "phenix.molprobity"
  above_target = {
    "never at target": [0.36, 0.35, 0.34, 0.335, 0.33, 0.33],
    "just above target": [0.285, 0.282, 0.28, 0.279, 0.278, 0.277],
  }
  two_cycles = {"stop_conditions": {"max_refine_cycles": 2}}
  for tag in sorted(above_target):
    for directives, n_expected, final in (
        (None, REFINE_LIMIT, "complete"), (two_cycles, 2, "xray_refined")):
      label = "%s, directives %s" % (tag, directives)
      # the molprobity command does not name a file of a refinement
      steps, history, state = _drive(above_target[tag], True,
        "model_%d.pdb", directives=directives)
      print("  %s: %s -> %s %s" % (label,
        ", ".join(str(s).replace("phenix.", "") for s in steps),
        state["state"], state["valid_programs"]))
      assert_equal(steps, [REFINE, VALIDATE] * n_expected,
        label + ": steps")
      assert_equal(_validated(history), True, label + ": validation_done")
      assert_equal(state["state"], final, label + ": final state")
      assert_equal(state["valid_programs"], ["STOP"],
        label + ": final valid programs")
    # the molprobity command names the refined model: the same
    # alternation, with at least two and at most REFINE_LIMIT refinements
    label = tag + ", molprobity on refine_NNN_001.pdb"
    steps, history, state = _drive(above_target[tag], True,
      "refine_%03d_001.pdb")
    n_refine = steps.count(REFINE)
    assert_equal(steps, [REFINE, VALIDATE] * n_refine, label + ": steps")
    assert 2 <= n_refine <= REFINE_LIMIT, (
      "%s: %d refinements" % (label, n_refine))
    assert_equal(state["state"], "complete", label + ": final state")
  # R-free at the target after the first refinement: one of each
  steps, history, state = _drive([0.22], True, "model_%d.pdb")
  assert_equal(steps, [REFINE, VALIDATE], "at target at once: steps")
  assert_equal(state["state"], "complete", "at target at once: final state")
  # a run that does not end within its limit is reported as such
  steps, history, state = _drive(above_target["never at target"], True,
    "model_%d.pdb", limit=1)
  assert_equal(steps, [REFINE, None], "limit of one step: steps")
  assert_equal(state["step_info"]["step"], _state(history, 1)[
    "step_info"]["step"], "limit of one step: state after the last step")
  print("  PASSED")


def test_refine_first_run_is_unchanged():
  """A run that refines while refinement is offered and then validates
  has one validation and ends in the complete state, as before."""
  runs = {
    "never at target": [0.36, 0.35, 0.34, 0.335, 0.33, 0.33],
    "just above target": [0.285, 0.282, 0.28, 0.279, 0.278, 0.277],
    "at target at once": [0.22],
  }
  for tag in sorted(runs):
    steps, history, state = _drive(runs[tag], False, "refine_%03d_001.pdb")
    print("  %s: %s -> %s %s" % (tag,
      ", ".join(str(s).replace("phenix.", "") for s in steps),
      state["state"], state["valid_programs"]))
    assert_not_in(None, steps, tag + ": the run did not end")
    assert_equal(steps.count("phenix.molprobity"), 1,
      tag + ": validations")
    assert_equal(steps[-1], "phenix.molprobity", tag + ": last step")
    assert_equal(state["state"], "complete", tag + ": final state")
    assert_equal(state["valid_programs"], ["STOP"],
      tag + ": final valid programs")
  print("  PASSED")


def test_a_failed_validation_is_no_validation():
  """In the metrics history a validation that failed does not count:
  with a later refinement that the client ignored (it changes no
  model, so it clears nothing) the run would end as validated."""
  from agent.metrics_analyzer import (
    derive_metrics_from_history, _validated_since_last_model_change)
  def validated(history):
    return _validated_since_last_model_change(
      derive_metrics_from_history(history), ["phenix.molprobity"])
  start = [XTRIAGE, _refine(0.18, 1)]
  ignored = _refine(None, 2, result="IGNORED: Unrecognized parameter")
  for failed in ({"result": "FAILED: Sorry: no model"},
                 {"result": "", "status": "FAILED"},
                 {"result": "IGNORED: Sorry: no model"}):
    bad = dict(_molprobity(), **failed)
    assert_equal(validated(start + [bad]), False, repr(failed))
    assert_equal(validated(start + [bad, ignored]), False, repr(failed))
    # a validation that ran, before or after it, still counts
    assert_equal(validated(start + [_molprobity(), bad]), True)
    assert_equal(validated(start + [bad, _molprobity()]), True)
  assert_equal(validated(start + [_molprobity(), ignored]), True)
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
