"""
Tests that a ligand in an input model is not taken for a fitted ligand.

The client reports a HETATM residue other than water in an input PDB
file as session_info["input_has_ligand"], so that phenix.polder can be
offered for a model that came with its ligand.  The report used to count
as "a ligand has been fitted" (has_ligand_fit).  Then the next step was
"combine_ligand", whose only program, phenix.pdbtools, needs a fitted
ligand to add: no command could be built and the session ended.  The
report also passed over the analysis of the data, and kept
phenix.ligandfit from being offered for a ligand the user asked for.

has_ligand_fit says that a ligand was fitted in this session (its file
is there, or phenix.ligandfit ran).  has_ligand_in_model also covers a
ligand in an input file, and is what phenix.polder asks for.

The inputs are made-up file names and histories; no structure or
reflection file is opened.

Run with: python tests/tst_ligand_in_input_model.py
"""

import contextlib
import io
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
from agent import workflow_engine
from agent import workflow_state

OK = "SUCCESS: Command completed"
INPUTS = ["/w/m.pdb", "/w/d.mtz"]
LIGAND = "/w/lig.pdb"
REFINED = ["/w/refine_001/refine_001_001.pdb",
           "/w/refine_001/refine_001_001.mtz",
           "/w/refine_001/refine_001_data.mtz"]
FITTED = "/w/LigandFit_run_1_/ligand_fit_1.pdb"
XTRIAGE = {"program": "phenix.xtriage", "result": OK,
  "command": "phenix.xtriage /w/d.mtz"}
REFINE = {"program": "phenix.refine",
  "result": OK + "\nR-work: 0.1900\nR-free: 0.2200",
  "command": "phenix.refine /w/m.pdb /w/d.mtz output.prefix=refine_001",
  "analysis": {"r_free": 0.22, "r_work": 0.19}}
# a refinement that leaves R-free too high for an automatic ligand fit
REFINE_POOR = dict(REFINE,
  result=OK + "\nR-work: 0.5200\nR-free: 0.5500",
  analysis={"r_free": 0.55, "r_work": 0.52})
# the check of a model's placement, before any refinement
PLACEMENT_CHECK = {"program": "phenix.model_vs_data",
  "result": OK + "\nR-work: 0.1700\nR-free: 0.2000",
  "command": "phenix.model_vs_data /w/m.pdb /w/d.mtz",
  "analysis": {"r_free": 0.20, "r_work": 0.17}}
MOLPROBITY = {"program": "phenix.molprobity", "result": OK,
  "command": "phenix.molprobity /w/refine_001/refine_001_001.pdb"}
LIGANDFIT = {"program": "phenix.ligandfit", "result": OK,
  "command": "phenix.ligandfit model=/w/refine_001/refine_001_001.pdb "
             "ligand=/w/lig.pdb"}
PDBTOOLS = {"program": "phenix.pdbtools", "result": OK,
  "command": "phenix.pdbtools /w/refine_001/refine_001_001.pdb " + FITTED}
WANTS_LIGANDFIT = {
  "workflow_preferences": {"prefer_programs": ["phenix.ligandfit"]}}
STOP_AFTER_LIGANDFIT = {
  "stop_conditions": {"after_program": "phenix.ligandfit"}}
# What the workflow puts around a step's reason when nothing but STOP
# can be offered (X-ray).
STUCK_PREFIX = "STUCK: "
STUCK_ADVICE = (" - Upload a sequence (.fa) for AlphaFold or a model (.pdb)"
  " for MR")

DIRECTIVES = ({}, WANTS_LIGANDFIT, STOP_AFTER_LIGANDFIT)

# The steps of a run, each with the files there are after it
STEPS = (
  ("nothing run", [], []),
  ("analysis", [XTRIAGE], []),
  ("one refinement", [XTRIAGE, REFINE], REFINED),
  ("a refinement and a validation", [XTRIAGE, REFINE, MOLPROBITY], REFINED),
  ("a good placement check", [XTRIAGE, PLACEMENT_CHECK], []),
  ("a poor refinement", [XTRIAGE, REFINE_POOR], REFINED),
  ("a poor refinement and a validation",
   [XTRIAGE, REFINE_POOR, MOLPROBITY], REFINED),
)


def _state(history, files, with_ligand_in_input, directives=None):
  """The workflow state as the server works it out (the client's files
  are not on the server: files_local=False)."""
  info = {"experiment_type": "xray"}
  if with_ligand_in_input:
    info["input_has_ligand"] = True
  return workflow_state.detect_workflow_state(
    history, files, analysis=None, directives=directives or {},
    session_info=info, files_local=False)


def test_a_ligand_in_the_input_is_not_combined():
  """The reported failure: after a refinement, a model that came with a
  ligand was sent to "combine_ligand" (phenix.pdbtools only)."""
  print("Test: a_ligand_in_the_input_is_not_combined")
  for inputs in (INPUTS, INPUTS + [LIGAND]):
    for directives in DIRECTIVES:
      for name, history, outputs in STEPS:
        tag = "%s, %d input files, %s" % (name, len(inputs), directives)
        state = _state(history, inputs + outputs, True, directives)
        assert_true(state["state"] != "xray_combined", tag)
        assert_not_in("phenix.pdbtools", state["valid_programs"], tag)
        assert_true(len(state["valid_programs"]) > 0, tag)
  print("  PASSED")


def test_a_ligand_in_the_input_changes_only_polder():
  """With the report the workflow is where it is without it, and
  phenix.polder can be offered too.  (It used to pass over the analysis
  and the request for a ligand fit.)"""
  print("Test: a_ligand_in_the_input_changes_only_polder")
  polder_offered = 0
  for inputs in (INPUTS, INPUTS + [LIGAND]):
    for directives in DIRECTIVES:
      for name, history, outputs in STEPS:
        tag = "%s, %d input files, %s" % (name, len(inputs), directives)
        plain = _state(history, inputs + outputs, False, directives)
        state = _state(history, inputs + outputs, True, directives)
        assert_equal(state["state"], plain["state"], tag)
        # Where nothing else can be offered, the reason without the
        # report is marked as stuck (STUCK_PREFIX before it, STUCK_ADVICE
        # after it); with the report phenix.polder is there, and the
        # reason is the same without the two.
        if (plain["reason"].startswith(STUCK_PREFIX) and
            "phenix.polder" in state["valid_programs"]):
          assert_true(plain["reason"].endswith(STUCK_ADVICE), tag)
          assert_true(state["reason"], tag)
          assert_equal(STUCK_PREFIX + state["reason"] + STUCK_ADVICE,
            plain["reason"], tag)
        else:
          assert_equal(state["reason"], plain["reason"], tag)
        assert_not_in("phenix.polder", plain["valid_programs"], tag)
        rest = [p for p in state["valid_programs"] if p != "phenix.polder"]
        assert_equal(rest, plain["valid_programs"], tag)
        polder_offered += "phenix.polder" in state["valid_programs"]
  assert_true(polder_offered > 0, "phenix.polder is never offered")
  # the analysis comes first, as for any model
  state = _state([], INPUTS, True)
  assert_equal(state["valid_programs"], ["phenix.xtriage"], "first step")
  # a ligand the user asked for is fitted, although the model has one
  state = _state([XTRIAGE, REFINE], INPUTS + [LIGAND] + REFINED, True,
                 WANTS_LIGANDFIT)
  assert_in("phenix.ligandfit", state["valid_programs"], "ligand request")
  # ... also where R-free is too high for an automatic fit
  state = _state([XTRIAGE, REFINE_POOR], INPUTS + REFINED, True,
                 WANTS_LIGANDFIT)
  assert_in("phenix.ligandfit", state["valid_programs"], "poor R-free")
  # ... and the refinement that a fit needs first is kept, although the
  # model is already good enough
  state = _state([XTRIAGE, PLACEMENT_CHECK], INPUTS, True, WANTS_LIGANDFIT)
  assert_in("phenix.refine", state["valid_programs"], "before a fit")
  assert_not_in("STOP", state["valid_programs"], "before a fit")
  # phenix.polder for the ligand that came with the model
  state = _state([XTRIAGE, REFINE], INPUTS + REFINED, True)
  assert_in("phenix.polder", state["valid_programs"], "after a refinement")
  state = _state([XTRIAGE, REFINE], INPUTS + REFINED, False)
  assert_not_in("phenix.polder", state["valid_programs"], "no ligand")
  print("  PASSED")


def test_a_fitted_ligand_is_still_combined():
  """A ligand fitted in this session is joined to the model, with and
  without a ligand in the input model."""
  print("Test: a_fitted_ligand_is_still_combined")
  files = INPUTS + [LIGAND] + REFINED
  for with_ligand in (False, True):
    # phenix.ligandfit ran, its file is listed
    state = _state([XTRIAGE, REFINE, LIGANDFIT], files + [FITTED],
                   with_ligand)
    assert_equal(state["state"], "xray_combined", with_ligand)
    assert_equal(state["valid_programs"], ["phenix.pdbtools"], with_ligand)
    # phenix.ligandfit ran, its file is not listed
    state = _state([XTRIAGE, REFINE, LIGANDFIT], files, with_ligand)
    assert_equal(state["state"], "xray_combined", with_ligand)
    # the file is there, the run is not in the history
    state = _state([XTRIAGE, REFINE], files + [FITTED], with_ligand)
    assert_equal(state["state"], "xray_combined", with_ligand)
    # joined: the complex is refined next
    state = _state([XTRIAGE, REFINE, LIGANDFIT, PDBTOOLS],
      files + [FITTED, "/w/refine_001_001_modified.pdb"], with_ligand)
    assert_true(state["state"] != "xray_combined", with_ligand)
    assert_in("phenix.refine", state["valid_programs"], with_ligand)
    # a failed fit is no fitted ligand
    failed = dict(LIGANDFIT, result="FAILED: Sorry: no ligand found")
    state = _state([XTRIAGE, REFINE, failed], files, with_ligand)
    assert_true(state["state"] != "xray_combined", with_ligand)
  print("  PASSED")


def test_the_two_context_keys():
  """has_ligand_fit: fitted in this session.  has_ligand_in_model: that,
  or a ligand in an input file.  phenix.polder asks for the second."""
  print("Test: the_two_context_keys")
  engine = workflow_engine.WorkflowEngine()

  def keys(files, history_info, session_info):
    context = engine.build_context(files, history_info,
      session_info=session_info, files_local=False)
    return context["has_ligand_fit"], context["has_ligand_in_model"]
  none = {}
  assert_equal(keys(none, {}, {}), (False, False), "nothing")
  assert_equal(keys(none, {}, None), (False, False), "no session info")
  assert_equal(keys(none, {}, {"input_has_ligand": True}),
    (False, True), "a ligand in an input file")
  assert_equal(keys(none, {}, {"input_has_ligand": False}),
    (False, False), "no ligand in an input file")
  assert_equal(keys(none, {"ligandfit_done": True}, {}),
    (True, True), "phenix.ligandfit ran")
  assert_equal(keys({"ligand_fit_output": [FITTED]}, {}, {}),
    (True, True), "the file of a fitted ligand")
  assert_equal(keys({"ligand_fit_output": [FITTED]},
    {"ligandfit_done": True}, {"input_has_ligand": True}),
    (True, True), "both")

  # phenix.polder asks for a ligand in the model, in both of its steps,
  # and no program asks for has_ligand_fit by its old meaning
  from knowledge.yaml_loader import get_workflow_steps
  steps = get_workflow_steps("xray")
  asked = []
  for name, step in steps.items():
    for entry in step.get("programs", []):
      if not isinstance(entry, dict):
        continue
      for cond in entry.get("conditions", []):
        for key in ("has", "not_has"):
          if cond.get(key) in ("ligand_fit", "ligand_in_model"):
            asked.append((name, entry.get("program"), key, cond[key]))
  assert_equal(sorted(asked), [
    ("refine", "phenix.polder", "has", "ligand_in_model"),
    ("validate", "phenix.polder", "has", "ligand_in_model")], "conditions")
  print("  PASSED")


def test_a_context_made_by_hand_still_combines():
  """A context with has_ligand_fit set (as callers and older tests make
  it) reaches the combine step as before."""
  print("Test: a_context_made_by_hand_still_combines")
  engine = workflow_engine.WorkflowEngine()
  from knowledge.yaml_loader import get_workflow_steps
  steps = get_workflow_steps("xray")
  context = {"xtriage_done": True, "has_model": True, "has_data_mtz": True,
    "has_placed_model": True, "has_refined_model": True,
    "has_ligand_fit": True, "pdbtools_done": False}
  result = engine._detect_xray_step(steps, context)
  assert_equal(result.get("step"), "combine_ligand", "fitted")
  context["pdbtools_done"] = True
  result = engine._detect_xray_step(steps, context)
  assert_true(result.get("step") != "combine_ligand", "joined")
  context = dict(context, has_ligand_fit=False, has_ligand_in_model=True,
    pdbtools_done=False)
  result = engine._detect_xray_step(steps, context)
  assert_true(result.get("step") != "combine_ligand", "in the input only")
  # a fitted ligand is evidence that the analysis is past (a session
  # taken up again without its history); a ligand in the input is not
  context = {"has_model": True, "has_data_mtz": True,
    "has_ligand_fit": True, "has_ligand_in_model": True}
  result = engine._detect_xray_step(steps, context)
  assert_true(result.get("step") != "analyze", "fitted, no history")
  context = {"has_model": True, "has_data_mtz": True,
    "has_ligand_fit": False, "has_ligand_in_model": True}
  result = engine._detect_xray_step(steps, context)
  assert_equal(result.get("step"), "analyze", "in the input, no history")
  print("  PASSED")


def _graph_nodes():
  try:
    from libtbx.langchain.agent import graph_nodes
  except ImportError:
    from agent import graph_nodes
  return graph_nodes


def test_a_requested_fit_holds_the_automatic_stop():
  """A model that came with a ligand and a ligand fit the user asked
  for: the automatic stop of the plan step waits for the fit, as it
  does for a model with no ligand.  input_has_ligand used to count as
  "a ligand has been fitted", so the stop was not held back.  The
  workflow state and the plan step are the real ones (the rules
  selection and the language model are left out of the plan step: the
  stop alone is looked at)."""
  graph = _graph_nodes()
  history = [XTRIAGE, REFINE]
  files = INPUTS + [LIGAND] + REFINED[:2]
  for with_ligand in (False, True):
    tag = "input_has_ligand=%s" % with_ligand
    state_of_workflow = _state(history, files, with_ligand, WANTS_LIGANDFIT)
    context = state_of_workflow["context"]
    assert_true(context.get("user_wants_ligandfit"), tag)
    assert_equal(bool(context.get("has_ligand_in_model")), with_ligand, tag)
    assert_true(not context.get("has_ligand_fit"), tag)
    state = {
      "stop": False,
      "session_info": {"plan_has_pending_stages": False,
                       "advice_changed": False,
                       "force_retry_program": None},
      "metrics_trend": {
        "should_stop": True,
        "reason": "SUCCESS: R-free (0.220) below target",
        "trend_summary": "R-free: 0.220 - TARGET REACHED"},
      "workflow_state": state_of_workflow,
      "directives": WANTS_LIGANDFIT,
      "history": [], "debug_log": [], "events": [],
    }
    saved = (graph.select_action_by_rules, graph.get_planning_llm)
    graph.select_action_by_rules = lambda *a, **k: {"program": None}
    graph.get_planning_llm = lambda provider=None: (
      None, "no language model in this test")
    try:
      with contextlib.redirect_stdout(io.StringIO()):
        result = graph.plan(state)
    finally:
      graph.select_action_by_rules, graph.get_planning_llm = saved
    assert_true(not result.get("stop", False), tag + ": no stop")
    assert_true(not result.get("metrics_trend", {}).get("should_stop"),
                tag + ": should_stop is cleared")
    assert_true(any("user wants ligandfit" in str(line)
                    for line in result.get("debug_log", [])),
                tag + ": the log names the reason")


def _built(advice, extra=(), with_ligand_in_input=True, hint=None,
           files_local=False, hint_key="ligand"):
  """(the command, the error of the build step, its log) after an
  analysis, a refinement and a validation, with a ligand fit asked
  for: the real workflow state, the rules-only plan step and the real
  builder."""
  graph = _graph_nodes()
  history = [XTRIAGE, REFINE, MOLPROBITY]
  files = INPUTS + list(extra) + REFINED
  info = {"experiment_type": "xray"}
  if with_ligand_in_input:
    info["input_has_ligand"] = True
  if hint:
    info["best_files"] = {hint_key: hint}
  state_of_workflow = workflow_state.detect_workflow_state(
    history, files, analysis=None, directives=WANTS_LIGANDFIT,
    session_info=info, files_local=files_local)
  assert_in("phenix.ligandfit", state_of_workflow["valid_programs"])
  state = dict(
    available_files=files, history=history,
    workflow_state=state_of_workflow, directives=WANTS_LIGANDFIT,
    cycle_number=4, max_cycles=20, files_local=files_local,
    use_rules_only=True, experiment_type="xray", session_info=info,
    previous_attempts=[], bad_inject_params={}, attempt_number=0,
    metrics_trend={}, user_advice=advice)
  with contextlib.redirect_stdout(io.StringIO()):
    result = graph.build(graph.plan(state))
  return (result.get("command") or "", result.get("validation_error"),
          "\n".join(str(line) for line in result.get("debug_log") or []))


LEFT_OUT = "Left out of the ligand slot"


def test_the_input_model_is_not_the_ligand_on_the_server():
  """On the server (the client's files cannot be read) a PDB file is
  given to phenix.ligandfit as the ligand only if it is known to be
  one: by its name or by the client's hint.  With a fit asked for and
  no ligand file, the input model was given as the ligand."""
  model, refined = INPUTS[0], REFINED[0]
  for with_ligand in (True, False):
    tag = "input_has_ligand=%s" % with_ligand
    # no ligand file and no code: no command, and the error names the
    # ligand
    command, error, log = _built("Fit the ligand.", (), with_ligand)
    assert_equal(command, "", tag)
    assert_in("ligand", error or "", tag)
    assert_in(LEFT_OUT, log, tag)
    # a PDB file that nothing says is a ligand is not one either
    command, error, log = _built(
      "Fit the ligand.", ["/w/ATP.pdb"], with_ligand)
    assert_equal(command, "", tag)
    # ... but with the client's hint it is
    command, error, log = _built(
      "Fit the ligand.", ["/w/ATP.pdb"], with_ligand, hint="/w/ATP.pdb")
    assert_in("ligand=/w/ATP.pdb", command.split(), tag)
    assert_in("model=" + refined, command.split(), tag)
    # ... also a file whose name gives it the category of a model, so
    # that the hint does not make it a ligand there (what the model
    # slot gets from such a name is not looked at here)
    named_as_model = "/w/docked_ATP.pdb"
    hinted = workflow_state._categorize_files(
      INPUTS + [named_as_model], files_local=False,
      ligand_hints=set([os.path.basename(named_as_model)]))
    assert_not_in(named_as_model, hinted.get("ligand") or [], tag)
    command, error, log = _built(
      "Fit the ligand.", [named_as_model], with_ligand)
    assert_equal(command, "", tag)
    # (by each of the three entries of the best files, as one name or
    # as a list)
    for key in ("ligand", "ligand_pdb", "ligand_cif"):
      for hint in (named_as_model, [named_as_model],
                   ["", "/elsewhere/other.pdb", named_as_model]):
        command, error, log = _built(
          "Fit the ligand.", [named_as_model], with_ligand,
          hint=hint, hint_key=key)
        assert_in("ligand=" + named_as_model, command.split(),
                  "%s %s %r" % (tag, key, hint))
        assert_not_in("ligand=" + model, command.split(), tag)
    # an entry of the best files that is no ligand entry is no hint
    command, error, log = _built(
      "Fit the ligand.", [named_as_model], with_ligand,
      hint=named_as_model, hint_key="model")
    assert_equal(command, "", tag)
    # a ligand by its name, a CIF file, and a code in the advice (which
    # goes before a file): as before
    for extra, advice, argument in (
        ([LIGAND], "Fit the ligand.", "ligand=" + LIGAND),
        (["/w/my_ligand.pdb"], "Fit the ligand.",
         "ligand=/w/my_ligand.pdb"),
        (["/w/ATP.cif"], "Fit the ligand.", "ligand=/w/ATP.cif"),
        ([], "Fit the ATP ligand.", "ligand=ATP"),
        ([LIGAND], "Fit the ATP ligand.", "ligand=ATP")):
      command, error, log = _built(advice, extra, with_ligand)
      assert_in(argument, command.split(), "%s %s" % (tag, argument))
      assert_not_in("ligand=" + model, command.split(), tag)
      assert_equal(error, None, tag)
  # where the files are the agent's own (they can be read) the rule
  # is not used: the check of the files' content decides, as before
  command, error, log = _built("Fit the ligand.", (), files_local=True)
  assert_not_in(LEFT_OUT, log)


def test_the_rule_is_for_the_ligand_slot_on_the_server():
  """The rule itself, where a slot is filled by the file type alone:
  on the server the ligand slot gets the file known to be a ligand (a
  fitted ligand is one) and not the model that was written after it;
  the model slot, and every slot where the files can be read, get the
  file they got before."""
  from agent.command_builder import CommandBuilder, CommandContext
  model = INPUTS[0]
  both = [FITTED, model, INPUTS[1]]
  categories = workflow_state._categorize_files(both, files_local=False)
  assert_in(FITTED, categories.get("ligand") or [])
  assert_not_in(FITTED, categories.get("ligand_pdb") or [])
  assert_not_in(model, categories.get("ligand") or [])
  upper = ["/w/M.PDB", INPUTS[1]]
  for files_local, slot, files, expected in (
      (False, "ligand", both, FITTED),
      (False, "ligand", INPUTS, None),
      (False, "ligand", upper, None),
      (True, "ligand", upper, "/w/M.PDB"),
      (False, "model", INPUTS, model),
      (False, "pdb_file", INPUTS, model),
      # the files can be read (these are on no disk, which lets a
      # file through): as before
      (True, "ligand", INPUTS, model),
      (True, "model", INPUTS, model)):
    context = CommandContext.from_state({
      "session_info": {"experiment_type": "xray"}, "directives": {},
      "files_local": files_local,
      "workflow_state": {"categorized_files": dict(
        categories, pdb=list(categories.get("pdb") or []) + ["/w/M.PDB"])
        if files is upper else categories}})
    context.log = lambda line: None
    builder = CommandBuilder()
    builder._selection_details = {}
    builder._user_notes = []
    builder._available_basenames = set(os.path.basename(f) for f in files)
    builder._available_paths = set(files)
    found = builder._find_one_file_for_slot(
      "phenix.no_such_program", slot, {"extensions": [".pdb"]}, files,
      context)
    assert_equal(found, expected, "files_local=%s %s" % (files_local, slot))
  # the client's hint still gives a file with no other category the
  # category of a ligand
  for hint, in_ligands in (("/w/ATP.pdb", True), (None, False)):
    info = {"experiment_type": "xray"}
    if hint:
      info["best_files"] = {"ligand_pdb": hint}
    state = workflow_state.detect_workflow_state(
      [XTRIAGE], INPUTS + ["/w/ATP.pdb"], analysis=None, directives={},
      session_info=info, files_local=False)
    ligands = state["categorized_files"].get("ligand") or []
    assert_equal("/w/ATP.pdb" in ligands, in_ligands, repr(hint))
  # the helper for the client's hints: the names, without folders
  hints = workflow_state.ligand_hints_of
  assert_equal(hints(None), None)
  assert_equal(hints({}), None)
  assert_equal(hints({"model": "/w/m.pdb"}), set())
  assert_equal(hints({"ligand": "/w/a/ATP.pdb", "ligand_cif": ["/w/l.cif", ""],
                      "ligand_pdb": None, "model": "/w/m.pdb"}),
               set(["ATP.pdb", "l.cif"]))
  assert_equal(hints({"ligand_pdb": ["/w/x.pdb"]}), set(["x.pdb"]))


# =============================================================================
# RUN ALL TESTS
# =============================================================================

def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
