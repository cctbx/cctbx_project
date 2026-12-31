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
from agent.program_registry import _quote_if_needed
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
  phenix.polder can be offered too; a ligand fit is offered only
  where it was asked for.  (It used to pass over the analysis and the
  request for a ligand fit.)"""
  print("Test: a_ligand_in_the_input_changes_only_polder")
  polder_offered = 0
  waits = 0
  for inputs in (INPUTS, INPUTS + [LIGAND]):
    for directives in DIRECTIVES:
      for name, history, outputs in STEPS:
        tag = "%s, %d input files, %s" % (name, len(inputs), directives)
        plain = _state(history, inputs + outputs, False, directives)
        state = _state(history, inputs + outputs, True, directives)
        # (one more difference: without the report the workflow waits
        # in the refinement step for the automatic fit of a ligand
        # file; with it no such fit is offered, and the next step
        # follows)
        if "ligand fitting available" in plain["reason"]:
          assert_true(not directives and LIGAND in inputs, tag)
          assert_true("ligand fitting available" not in state["reason"],
                      tag)
          assert_not_in("phenix.ligandfit", state["valid_programs"], tag)
          waits += 1
          continue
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
        # (a fit that was not asked for is not offered with the report)
        expected = [p for p in plain["valid_programs"]
                    if directives or p != "phenix.ligandfit"]
        assert_equal(rest, expected, tag)
        polder_offered += "phenix.polder" in state["valid_programs"]
  assert_true(polder_offered > 0, "phenix.polder is never offered")
  assert_true(waits > 0, "the wait for an automatic fit is never seen")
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
  # a fit that nobody asked for is not offered for a model that holds
  # its ligand (the ligand file is then often its restraints: the fit
  # would place a second copy); without the report it is, as before
  for cif in (LIGAND, "/w/LIG.cif"):
    for history in ([XTRIAGE, REFINE], [XTRIAGE, REFINE, MOLPROBITY]):
      files = INPUTS + [cif] + REFINED
      state = _state(history, files, True)
      assert_not_in("phenix.ligandfit", state["valid_programs"], cif)
      state = _state(history, files, False)
      assert_in("phenix.ligandfit", state["valid_programs"], cif)
  # ... and the workflow does not wait in the refinement step for
  # that fit: the validation follows, and the ligand file is not
  # joined to the model at the end (it was, with the input model)
  for cif in (LIGAND, "/w/LIG.cif"):
    files = INPUTS + [cif] + REFINED
    state = _state([XTRIAGE, REFINE], files, True)
    assert_equal(state["state"], "xray_refined", cif)
    assert_true("ligand fitting available" not in state["reason"],
                state["reason"])
    assert_in("phenix.molprobity", state["valid_programs"], cif)
    state = _state([XTRIAGE, REFINE, MOLPROBITY], files, True)
    assert_not_in("phenix.pdbtools", state["valid_programs"], cif)
    assert_true(state["state"] != "xray_combined", state["state"])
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
  # the automatic ligand fit for a model without one, and no program
  # asks for has_ligand_fit by its old meaning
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
    ("refine", "phenix.ligandfit", "not_has", "ligand_in_model"),
    ("refine", "phenix.polder", "has", "ligand_in_model"),
    ("validate", "phenix.polder", "has", "ligand_in_model")], "conditions")
  # in cryo-EM the automatic fit is offered as before (the report is
  # of any residue that is no water, an ion too, and the ligand file
  # that came with such a model was fitted)
  for name, step in get_workflow_steps("cryoem").items():
    for entry in step.get("programs", []):
      if isinstance(entry, dict) and entry.get(
          "program") == "phenix.ligandfit":
        for cond in entry.get("conditions", []):
          assert_not_in("ligand_in_model", list(cond.values()), name)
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
  """The agent's graph_nodes module, by either of its two names.

  Returns
  -------
  module
  """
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
           files_local=False, hint_key="ligand", inputs=INPUTS):
  """(the command, the error of the build step, its log) after an
  analysis, a refinement and a validation, with a ligand fit asked
  for: the real workflow state, the rules-only plan step and the real
  builder."""
  graph = _graph_nodes()
  history = [XTRIAGE, REFINE, MOLPROBITY]
  files = list(inputs) + list(extra) + REFINED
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
  """On the server (the client's files cannot be read) a PDB file
  that is known to be something else is not given to phenix.ligandfit
  as the ligand.  With a fit asked for and no ligand file, the input
  model was given as the ligand."""
  model, refined = INPUTS[0], REFINED[0]
  for with_ligand in (True, False):
    tag = "input_has_ligand=%s" % with_ligand
    # no ligand file and no code: no command, and the error names the
    # ligand
    command, error, log = _built("Fit the ligand.", (), with_ligand)
    assert_equal(command, "", tag)
    assert_in("ligand", error or "", tag)
    assert_in(LEFT_OUT, log, tag)
    # one PDB file that nothing is known about is the ligand (a
    # ligand under a neutral name): the input model is named in the
    # history, the refined model by its name
    for name in ("/w/ATP.pdb", "/w/zzz.pdb", "/w/compound7.pdb"):
      for inputs in (INPUTS, INPUTS[1:]):
        command, error, log = _built(
          "Fit the ligand.", [name], with_ligand, inputs=inputs)
        assert_in("ligand=" + name, command.split(), tag)
        assert_in("model=" + refined, command.split(), tag)
        assert_equal(error, None, tag)
    # ... two such files: one of them, as before this rule, and not
    # the input model
    command, error, log = _built(
      "Fit the ligand.", ["/w/ATP.pdb", "/w/zzz.pdb"], with_ligand)
    ligands = [w for w in command.split() if w.startswith("ligand=")]
    assert_equal(len(ligands), 1, tag)
    assert_in(ligands[0], ("ligand=/w/ATP.pdb", "ligand=/w/zzz.pdb"), tag)
    assert_in(LEFT_OUT, log, tag)
    # ... a CIF file beside such a file: the choice between them is
    # the one made before this rule (a ligand is often given as its
    # PDB file and the CIF file of its restraints; the PDB file is
    # taken)
    for cif in ("/w/zzz.cif", "/w/ATP.cif"):
      command, error, log = _built(
        "Fit the ligand.", ["/w/zzz.pdb", cif], with_ligand)
      assert_in("ligand=/w/zzz.pdb", command.split(), tag + cif)
    # ... and with the client's hint for one of them, that one
    command, error, log = _built(
      "Fit the ligand.", ["/w/ATP.pdb", "/w/zzz.pdb"], with_ligand,
      hint="/w/zzz.pdb")
    assert_in("ligand=/w/zzz.pdb", command.split(), tag)
    # with the client's hint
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
      (False, "ligand", upper, None),
      (True, "ligand", upper, "/w/M.PDB"),
      (False, "model", INPUTS, model),
      (False, "pdb_file", INPUTS, model),
      # (a refined model, which the rule would leave out by its name)
      (False, "model", [REFINED[0], INPUTS[1]], REFINED[0]),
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


def _slot(files, history=(), best_files=None, chosen=None,
          categories=None, rule_alone=False, candidates=None):
  """The file the builder finds by itself for the ligand slot on the
  server.

  Parameters
  ----------
  files : list of str
      The files of the session.
  history : list
      The history entries the builder's context holds.
  best_files : dict or None
      The client's best files.
  chosen : dict or None
      {slot: file} already chosen for this command.
  categories : dict or None
      The categories of the files; those of their names if None.
  rule_alone : bool
      Ask only the rule (_server_ligand_candidates).
  candidates : list of str or None
      With rule_alone, the files the rule is asked about; all the
      files if None.

  Returns
  -------
  tuple or list
      (the file found or None, the log); with rule_alone, the list of
      the files that the rule keeps.
  """
  from agent.command_builder import CommandBuilder, CommandContext
  if categories is None:
    categories = workflow_state._categorize_files(files, files_local=False)
  info = {"experiment_type": "xray"}
  if best_files:
    info["best_files"] = best_files
  context = CommandContext.from_state({
    "session_info": info, "directives": {}, "files_local": False,
    "history": list(history),
    "workflow_state": {"categorized_files": categories}})
  lines = []
  context.log = lines.append
  builder = CommandBuilder()
  builder._selection_details = {}
  builder._user_notes = []
  builder._available_basenames = set(os.path.basename(f) for f in files)
  builder._available_paths = set(files)
  for slot, path in (chosen or {}).items():
    builder._record_selection(slot, path, "test")
  if rule_alone:
    return builder._server_ligand_candidates(
      list(files if candidates is None else candidates), context)
  found = builder._find_one_file_for_slot(
    "phenix.no_such_program", "ligand", {"extensions": [".pdb", ".cif"]},
    files, context)
  return found, "\n".join(str(line) for line in lines)


def _entry(command, program=None, result=OK, **more):
  """A history entry.

  Parameters
  ----------
  command : str
      The command of the entry.
  program : str or None
      Its program; the first word of the command if None.
  result : str
      Its result text.
  more : dict
      Further keys of the entry.

  Returns
  -------
  dict
      The entry.
  """
  entry = {"program": program or command.split()[0], "command": command,
           "result": result}
  entry.update(more)
  return entry


def test_what_makes_a_pdb_file_something_else_on_the_server():
  """The parts of the rule one at a time: a PDB file that nothing is
  known about is taken for the ligand slot when it is the only one; a
  file is known to be something else by its category, by another slot
  of the command, by a command of the history, or by the client's best
  files."""
  model, data = INPUTS
  # nothing known: the one PDB file is taken
  assert_equal(_slot(INPUTS)[0], model)
  # ... not when it is chosen for another slot of the command
  found, log = _slot(INPUTS, chosen={"model": model})
  assert_equal(found, None)
  assert_in(LEFT_OUT, log)
  assert_equal(_slot(INPUTS, chosen={"model": [model]})[0], None)
  assert_equal(_slot(INPUTS, chosen={"ligand": model})[0], model)
  # ... not when a command of the history gave it to a program that
  # takes no ligand PDB file: as a word or as the value of a keyword,
  # with or without quotes, the program named with or without "phenix."
  for command in ("phenix.refine /w/m.pdb /w/d.mtz",
                  "phenix.refine /w/d.mtz /w/m.pdb",
                  "  phenix.refine  /w/d.mtz   /w/m.pdb  ",
                  "phenix.refine '/w/m.pdb' d.mtz",
                  'phenix.refine "/w/m.pdb" d.mtz',
                  "phenix.molprobity model=/w/m.pdb",
                  "phenix.molprobity model='/w/m.pdb' keep_hydrogens=True",
                  "phenix.molprobity --model=/w/m.pdb",
                  "phenix.refine job_title=#2 /w/m.pdb",
                  "phenix.refine /w/m.pdb space_group=\"P 21 21 21\"",
                  "phenix.refine /w/m.pdb labels='F,SIGF' x='it'\"'\"'s'",
                  "phenix.refine input.pdb.file_name=/w/m.pdb"):
    assert_equal(_slot(INPUTS, history=[_entry(command)])[0], None,
                 command)
  for program in ("refine", "Phenix.Refine", " phenix.refine "):
    assert_equal(_slot(INPUTS, history=[
      _entry("phenix.refine /w/m.pdb", program)])[0], None, program)
  # (a name with a blank, "=", an apostrophe or a backslash in it, as
  # the agent writes it into a command: _quote_if_needed)
  for name in ("/w/input model.pdb", "/w/it's a model.pdb",
               "/w/a 'b' c.pdb", "C:\\my work\\m.pdb", "/w/a=b.pdb",
               "/w/a /w/d.mtz b.pdb", "/w/a\tb.pdb", "/w/a\xa0b c.pdb"):
    for form in ("phenix.refine %s /w/d.mtz", "phenix.refine model=%s"):
      command = form % _quote_if_needed(name)
      assert_equal(_slot([name, data])[0], name)
      assert_equal(_slot([name, data], history=[_entry(command)])[0],
                   None, command)
  for name, command in (
      ("/w/input model.pdb", "phenix.refine '/w/input model.pdb' /w/d.mtz"),
      ("/w/input model.pdb", 'phenix.refine model="/w/input model.pdb"'),
      ("/w/it's a.pdb", "phenix.refine '/w/it'\"'\"'s a.pdb' /w/d.mtz"),
      ("/w/it's a.pdb", 'phenix.refine "/w/it\'s a.pdb"'),
      ("/w/a=b.pdb", "phenix.refine /w/a=b.pdb /w/d.mtz"),
      ("/w/a=b.pdb", "phenix.refine model=/w/a=b.pdb"),
      ("/w/a+b(1).pdb", "phenix.refine /w/a+b(1).pdb"),
      ("C:\\work\\m.pdb", "phenix.refine C:\\work\\m.pdb C:\\work\\d.mtz"),
      ("C:\\my work\\m.pdb", "phenix.refine 'C:\\my work\\m.pdb'"),
      ("C:\\my work\\m.pdb", 'phenix.refine "C:\\my work\\m.pdb"'),
      ("C:\\work\\m.pdb", "phenix.refine model=C:\\work\\m.pdb"),
      ("C:\\work\\m.pdb", "phenix.refine model='C:\\work\\m.pdb'")):
    assert_equal(_slot([name, data])[0], name)
    assert_equal(_slot([name, data], history=[_entry(command)])[0],
                 None, command)
  # ... but these do not say that it is no ligand.  The name written
  # another way than the session writes it (without its folders, with
  # other folders, as a part of a longer word, in other letters):
  for command in ("phenix.refine m.pdb d.mtz",
                  "phenix.refine '/elsewhere/m.pdb' d.mtz",
                  "phenix.refine /elsewhere/w/m.pdb",
                  "phenix.refine x/w/m.pdb",
                  "phenix.refine /w/m.pdb.bak",
                  "phenix.refine /w/m.pdb,/w/n.pdb",
                  "phenix.refine /W/M.PDB",
                  "phenix.refine a/w/m.pdb=/w/m.pdbx",
                  "phenix.refine a/b=/w/m.pdb",
                  "phenix.refine\t/w/m.pdb\n/w/d.mtz",
                  "phenix.refine /w/d.mtz /w/m.pdb\n",
                  "phenix.refine /w/d.mtz /w/m.pdb\t",
                  "\t/w/m.pdb /w/d.mtz",
                  "phenix.refine x\t/w/m.pdb",
                  "phenix.refine x\xa0/w/m.pdb y",
                  "phenix.refine '/w/m.pdb /w/d.mtz'",
                  "phenix.refine x='a /w/m.pdb b'",
                  "phenix.refine x=\"a /w/m.pdb b\"",
                  "phenix.refine C:\\w\\m.pdb"):
    assert_equal(_slot(INPUTS, history=[_entry(command)])[0], model,
                 command)
  for name, command in (
      ("C:\\work\\m.pdb", "phenix.refine m.pdb d.mtz"),
      ("C:\\work\\m.pdb", "phenix.refine D:\\other\\m.pdb"),
      ("C:\\work\\m.pdb", "phenix.refine C:/work/m.pdb"),
      ("C:\\work\\m.pdb", "phenix.refine c:\\WORK\\m.pdb"),
      ("/w/m.pdb", "phenix.refine C:\\work\\m.pdb")):
    assert_equal(_slot([name, data], history=[_entry(command)])[0],
                 name, command)
  # A command that is not all made of words as the agent writes them
  # is not read, whatever it names: its words cannot be told apart
  # for certain (a quote that is not closed or is inside a word, text
  # joined to a quoted text, a blank after a backslash).
  for command in ("phenix.refine /w/m.pdb 'd.mtz",
                  "phenix.refine '/w/m.pdb",
                  "phenix.refine model='/w/m.pdb",
                  "phenix.refine '/w/m.pdb\"",
                  "phenix.refine /w/m.pdb /w/it's.mtz",
                  "phenix.refine /w/m.pdb x='a b'c",
                  "phenix.refine /w/m.pdb x:'a b'",
                  "phenix.refine /w/m.pdb 'a'\"'\"",
                  "phenix.refine /w/m.pdb '",
                  "phenix.refine /w/m.pdb x=\"",
                  "phenix.refine /w/m.pdb /w/my\\ data.mtz",
                  "phenix.refine /w/m.pdb '/w/my data.mtz'\n",
                  "phenix.refine /w/m.pdb x=\"a b\"\n",
                  "phenix.refine /w/m.pdb x=\"a b\"\"c d\""):
    assert_equal(_slot(INPUTS, history=[_entry(command)])[0], model,
                 command)
  for name, command in (
      ("/w/a'b'c.pdb", "phenix.refine /w/a'b'c.pdb /w/d.mtz"),
      ("C:\\w\\a'b'c.pdb", "phenix.refine C:\\w\\a'b'c.pdb C:\\w\\d.mtz")):
    assert_equal(_slot([name, data], history=[_entry(command)])[0],
                 name, command)
  # A file whose name holds another file's name, or is like it with
  # something taken out, or ends as it does: the command names the
  # one, and says nothing of the other.
  for protein, ligand in (("/w/a /w/x.pdb b.pdb", "/w/x.pdb"),
                          ("/w/it's /w/x.pdb b.pdb", "/w/x.pdb"),
                          ("/w/a\t/w/x.pdb", "/w/x.pdb"),
                          ("/w/a\t/w/x.pdb\nb.pdb", "/w/x.pdb"),
                          ("/w/a\xa0/w/x.pdb", "/w/x.pdb"),
                          ("/w/a b.pdb", "b.pdb"),
                          ("/w/a=b.pdb", "b.pdb"),
                          ("/w/x/b.pdb", "b.pdb")):
    for form in ("phenix.refine %s /w/d.mtz", "phenix.refine model=%s"):
      command = form % _quote_if_needed(protein)
      assert_equal(
        _slot([protein, ligand, data], rule_alone=True,
              history=[_entry(command)]), [ligand, data], command)
  # (white space that is no blank is a part of a name at the ends of a
  # command too)
  for protein in ("/w/x.pdb\n", "/w/x.pdb\t", "/w/x.pdb\xa0"):
    files = [protein, "/w/x.pdb", data]
    command = "phenix.refine /w/d.mtz " + protein
    assert_equal(_slot(files, rule_alone=True, history=[_entry(command)]),
                 files, repr(command))
  for protein in ("\n/w/x.pdb", "\t/w/x.pdb"):
    files = [protein, "/w/x.pdb", data]
    assert_equal(_slot(files, rule_alone=True, history=[
      _entry(protein + " /w/d.mtz", "phenix.refine")]), files[1:],
      repr(protein))
  # A word that reads in two ways, each a file of the session (the name
  # of one, and a keyword before the name of the other), names neither:
  # the agent writes that word for the one and for the other.
  for whole, part in (("model=/w/x.pdb", "/w/x.pdb"), ("a=b.pdb", "b.pdb")):
    command = "phenix.refine %s /w/d.mtz" % whole
    for files in ([whole, part, data], [part, whole, data]):
      assert_equal(_slot(files, rule_alone=True,
                         history=[_entry(command)]), files, command)
    # (also where one of the two is no candidate for the slot)
    for asked in ([whole], [part]):
      assert_equal(
        _slot([whole, part, data], rule_alone=True, candidates=asked,
              history=[_entry(command)]), asked, command)
    # (... and where the one is the model of this command, the other
    # is found for the slot)
    assert_equal(_slot([part, whole, data], chosen={"model": part},
                       history=[_entry(command)])[0], whole, command)
    # (with one of the two alone in the session, the word names it)
    for one in (whole, part):
      assert_equal(_slot([one, data], rule_alone=True,
                         history=[_entry(command)]), [data], command)
    # (after one more keyword the word reads in one way)
    command = "phenix.refine model=%s" % whole
    assert_equal(_slot([whole, part, data], rule_alone=True,
                       history=[_entry(command)]), [part, data], command)
  # A name with a quote in it and no blank is written without quotes
  # around it (_quote_if_needed), and a command can then be read in two
  # ways: phenix.refine '/w/a b.pdb' is written for the file /w/a b.pdb,
  # and for the two files '/w/a and b.pdb'.  In a session with such a
  # name no command of the history is read.
  spaced = "/w/a b.pdb"
  command = "phenix.refine %s /w/d.mtz" % _quote_if_needed(spaced)
  assert_equal(_slot([spaced, data], rule_alone=True,
                     history=[_entry(command)]), [data])
  for quoted in ("'/w/a", "b.pdb'", "/w/it's.mtz", 'C:\\w\\"x".pdb'):
    files = [spaced, quoted, data]
    assert_equal(_slot(files, rule_alone=True, history=[_entry(command)]),
                 files, quoted)
    # (... whatever files the rule is asked about)
    assert_equal(_slot(files, rule_alone=True, candidates=[spaced, data],
                       history=[_entry(command)]), [spaced, data], quoted)
  # (a name with a quote and a blank is written in quotes, and read)
  files = [spaced, "/w/it's a.mtz", data]
  assert_equal(_slot(files, rule_alone=True, history=[_entry(command)]),
               files[1:])
  # (a keyword stands outside the quotes, and a text in quotes is a
  # name as it is: the agent writes 'model=/w/a b.pdb' only for a file
  # of that name)
  odd = ["model=/w/a b.pdb", "/w/a b.pdb", data]
  for command in ("phenix.refine model='/w/a b.pdb'",
                  'phenix.refine model="/w/a b.pdb"'):
    assert_equal(_slot(odd, rule_alone=True, history=[_entry(command)]),
                 odd[:1] + odd[2:], command)
  for command in ("phenix.refine %s" % _quote_if_needed(odd[0]),
                  'phenix.refine "model=/w/a b.pdb"',
                  "phenix.refine x='model=/w/a b.pdb'"):
    assert_equal(_slot(odd, rule_alone=True, history=[_entry(command)]),
                 odd[1:], command)
    assert_equal(_slot(odd[1:], rule_alone=True,
                       history=[_entry(command)]), odd[1:], command)
  # (written in a way that is not read, both stay)
  for protein, ligand, command in (
      ("C:\\w\\a'b'c.pdb", "C:\\w\\abc.pdb",
       "phenix.refine C:\\w\\a'b'c.pdb C:\\w\\d.mtz"),
      ("/w/a\\ b.pdb", "/w/b.pdb", "phenix.refine /w/a\\ b.pdb /w/d.mtz"),
      ("/w/a /w/x.pdb b.pdb", "/w/x.pdb",
       "phenix.refine /w/a\\ /w/x.pdb\\ b.pdb /w/d.mtz"),
      ("/w/a /w/x.pdb b.pdb", "/w/x.pdb",
       "phenix.refine x:'/w/a /w/x.pdb b.pdb' /w/d.mtz")):
    assert_equal(
      _slot([protein, ligand, data], rule_alone=True,
            history=[_entry(command)]), [protein, ligand, data], command)
  # A program the agent does not know (it may have prepared the
  # ligand), and a program that takes a ligand PDB file, whatever the
  # slot:
  for command in ("phenix.elbow /w/m.pdb",
                  "phenix.elbow --final_geometry=/w/m.pdb",
                  "some_script.py /w/m.pdb",
                  "phenix.ligandfit ligand=/w/m.pdb",
                  "phenix.ligandfit /w/m.pdb",
                  "phenix.ligandfit model=/w/m.pdb ligand=/w/l.pdb",
                  "phenix.ligandfit --model=/w/m.pdb",
                  "phenix.pdbtools /w/r.pdb /w/m.pdb",
                  "phenix.pdbtools model=/w/m.pdb"):
    assert_equal(_slot(INPUTS, history=[_entry(command)])[0], model,
                 command)
  # ... nor does a run that failed (by its result, or by its status
  # where it has no result)
  for entry in (
      _entry("phenix.refine /w/m.pdb /w/d.mtz", result="FAILED: Sorry"),
      _entry("phenix.refine /w/m.pdb /w/d.mtz", result="",
             status="FAILED")):
    assert_equal(_slot(INPUTS, history=[entry])[0], model, repr(entry))
  assert_equal(_slot(INPUTS, history=[
    _entry("phenix.refine /w/m.pdb /w/d.mtz", result="",
           status="SUCCESS")])[0], None)
  # ... and entries that are no commands are passed over
  for entry in ({"program": "phenix.refine", "result": OK},
                {"program": "phenix.refine", "command": None},
                {"program": None, "command": "phenix.refine /w/m.pdb"},
                {"command": "phenix.refine /w/m.pdb"},
                "a line of text", None):
    assert_equal(_slot(INPUTS, history=[entry])[0], model, repr(entry))
  # ... not when the best files give it under an entry that is no
  # ligand entry (as one name or in a list)
  for best in ({"model": model}, {"model": ["", model]},
               {"model": (None, model)}, {"search_model": model}):
    assert_equal(_slot(INPUTS, best_files=best)[0], None, repr(best))
  # (a name written another way, another file, a value that is no
  # name, and a ligand entry say nothing against it)
  for best in ({"search_model": "/elsewhere/m.pdb"}, {"model": "m.pdb"},
               {"data_mtz": data}, {"ligand_pdb": model},
               {"ligand": [model]}, {"ligand_cif": model},
               {"model": {"path": model}}, {"model": [[model]]},
               {"model": None, "resolution": 2.0}):
    assert_equal(_slot(INPUTS, best_files=best)[0], model, repr(best))
  for name, best in (("C:\\w\\x.pdb", {"ligand_pdb": "C:/w/x.pdb"}),
                     ("C:\\w\\x.pdb", {"ligand": "x.pdb"})):
    assert_equal(_slot([name, data], best_files=best)[0], name, repr(best))
  # ... and not when its name gives it a category of its own
  for named in (REFINED[0], "/w/PHASER.1.pdb", "/w/docked_ATP.pdb"):
    assert_equal(_slot([named, data])[0], None, named)
  # two files that nothing is known about: both stay, and one of them
  # is taken as before this rule; with one of them known to be
  # something else, the other is
  two = ["/w/a.pdb", "/w/b.pdb", data]
  assert_in(_slot(two)[0], two[:2])
  assert_equal(_slot(two, rule_alone=True), two)
  assert_equal(_slot(two, chosen={"model": "/w/a.pdb"})[0], "/w/b.pdb")
  assert_equal(_slot(two, chosen={"model": "/w/b.pdb"})[0], "/w/a.pdb")
  # a file known to be a ligand goes before one that nothing is known
  # about, whatever their order
  for files in ([LIGAND, "/w/a.pdb", data], ["/w/a.pdb", LIGAND, data]):
    assert_equal(_slot(files)[0], LIGAND)
    assert_equal(_slot(files, rule_alone=True), [LIGAND, data])
  # two files of one name in two folders: what names one of them by
  # its path says nothing about the other
  same = ["/protein/x.pdb", "/compound/x.pdb", data]
  for known in (dict(chosen={"model": "/protein/x.pdb"}),
                dict(best_files={"model": "/protein/x.pdb"}),
                dict(history=[_entry("phenix.refine /protein/x.pdb")])):
    assert_equal(_slot(same, rule_alone=True, **known),
                 ["/compound/x.pdb", data], repr(known))
  # (also where the file named is a file of the session that is no
  # candidate for the slot)
  assert_equal(
    _slot(same, rule_alone=True, candidates=same[1:],
          history=[_entry("phenix.refine /protein/x.pdb")]), same[1:])
  # ... and a name that is no name of the session says nothing of
  # either, nor of one of them alone
  for reference in ("x.pdb", "/elsewhere/x.pdb"):
    for known in (dict(history=[_entry("phenix.refine " + reference)]),
                  dict(best_files={"model": reference}),
                  dict(chosen={"model": reference})):
      assert_equal(_slot(same, rule_alone=True, **known), same,
                   repr(known))
      assert_equal(_slot(same[1:], rule_alone=True, **known), same[1:],
                   repr(known))
  # (what the rule keeps, in the order given: a file that is no PDB
  # file stays)
  assert_equal(_slot(["/w/a.pdb", data, "/w/ATP.cif"], rule_alone=True),
               ["/w/a.pdb", data, "/w/ATP.cif"])
  # (... and a CIF file known to be a ligand does not put out a PDB
  # file that nothing is known about)
  assert_equal(_slot(["/w/a.pdb", data, "/w/ATP.cif"], rule_alone=True,
                     best_files={"ligand_cif": "/w/ATP.cif"}),
               ["/w/a.pdb", data, "/w/ATP.cif"])
  hinted = ["/w/a.pdb", "/w/b.pdb", data]
  assert_equal(_slot(hinted, best_files={"ligand": "/w/b.pdb"})[0],
               "/w/b.pdb")
  # a CIF file is not held to the rule
  assert_equal(_slot(["/w/ATP.cif", data],
                     chosen={"model": "/w/x.pdb"})[0], "/w/ATP.cif")


def test_a_cif_hint_and_a_parameter_value_leave_the_pdb_ligand():
  """Two things that do not take an unknown PDB file out of the
  ligand slot on the server: the client's hint for a CIF file (the
  choice between a PDB file and a CIF file is the one made before the
  rule), and a parameter value of an earlier command that is spelled
  like the file (it names no input file)."""
  ligand = "/w/candidate7.pdb"
  command, error, log = _built(
    "Fit the ligand.", [ligand, "/w/ATP.cif"], hint="/w/ATP.cif")
  assert_in("ligand=" + ligand, command.split())
  assert_equal(error, None)
  model, data = INPUTS
  for value in ("output.prefix=", "output.file_name=", "prefix=",
                "output_prefix=", "pdb_out=", "xyzout=", "outfile=",
                "file_name_out=", "model_out=", "title=", "job_title=",
                "project=", "real_space_refine.output.file_name=",
                "--output.prefix="):
    found, log = _slot(INPUTS + [ligand], history=[_entry(
      "phenix.refine %s %s %s%s" % (model, data, value, ligand))])
    assert_equal(found, ligand, value)
  # an input written with a keyword still shows what is no ligand
  found, log = _slot(INPUTS + [ligand], history=[_entry(
    "phenix.refine model=%s %s" % (ligand, data))])
  assert_true(found != ligand, found)
  # a ligand under a name that gives it the category of a model,
  # beside the CIF file of another compound: the rule does not hand
  # the slot to the CIF file, the choice is the one made before it
  for named_as_model in ("/w/predicted_ATP.pdb", "/w/placed_ATP.pdb",
                         "/w/rsr_ATP.pdb"):
    command, error, log = _built(
      "Fit the ligand.", [named_as_model, "/w/ADP.cif"])
    assert_in("ligand=" + named_as_model, command.split())
  # ... and with no other file for the slot: it is fitted, as before
  # the rule (also where it is the only candidate: the session holds
  # no input model, only the refined one, which the model slot takes)
  for named_as_model in ("/w/predicted_ATP.pdb", "/w/placed_ATP.pdb",
                         "/w/rsr_ATP.pdb", "/w/search_model_ATP.pdb",
                         "/w/ATP_search.pdb"):
    for inputs in (INPUTS, INPUTS[1:]):
      command, error, log = _built(
        "Fit the ligand.", [named_as_model], inputs=inputs)
      assert_in("ligand=" + named_as_model, command.split())
      assert_in("model=" + REFINED[0], command.split())
  # ... not a file that the model slot of this command took: it is
  # not given as the model and as the ligand of one command
  for named_as_model in ("/w/phaser_ATP.pdb", "/w/docked_ATP.pdb"):
    for inputs in (INPUTS, INPUTS[1:]):
      command, error, log = _built(
        "Fit the ligand.", [named_as_model], inputs=inputs)
      assert_equal(command, "", named_as_model)
  # ... also where the builder itself finds the model of the command
  # (no plan and no best files name it)
  from agent.command_builder import CommandBuilder, CommandContext
  for named_as_model in ("/w/predicted_ATP.pdb", "/w/placed_ATP.pdb",
                         "/w/ATP_search.pdb"):
    files = [INPUTS[1]] + REFINED + [named_as_model]
    context = CommandContext.from_state({
      "session_info": {"experiment_type": "xray"}, "directives": {},
      "files_local": False, "history": [REFINE],
      "workflow_state": {"categorized_files":
        workflow_state._categorize_files(files, files_local=False)}})
    context.log = lambda line: None
    with contextlib.redirect_stdout(io.StringIO()):
      command = CommandBuilder().build("phenix.ligandfit", files, context)
    assert_in("ligand=" + named_as_model, (command or "").split())
    assert_in("model=" + REFINED[0], (command or "").split())
  # (with no such file at all there is still no command)
  for inputs in (INPUTS, INPUTS[1:]):
    command, error, log = _built("Fit the ligand.", [], inputs=inputs)
    assert_equal(command, "")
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
