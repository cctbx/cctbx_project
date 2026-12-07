"""
Tests for molecular-replacement routing: Voyager picard or Phaser.

Covers agent/mr_routing.py, its use in graph_nodes.py (PERCEIVE and BUILD),
the client_capabilities contract field (protocol v10), the picard entry in
programs.yaml, the mr_done context key, picard history flags and the
picard output file category.

The pipeline tests run perceive -> plan -> build in rules-only mode on
dummy files, so they need no LLM and no data.

Run with: libtbx.python tests/tst_mr_routing.py
"""

import json
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import assert_equal
from tests.tst_utils import assert_true
from tests.tst_utils import assert_false
from tests.tst_utils import assert_in
from tests.tst_utils import assert_not_in
from tests.tst_utils import run_tests_with_fail_fast

from agent import mr_routing
from agent.mr_routing import PICARD, PHASER

CAPABLE = {"client_capabilities": ["voyager_mr"]}


# =========================================================================
# mr_routing unit tests
# =========================================================================

def test_old_client_keeps_phaser():
  """No capability: picard is removed and Phaser takes its place."""
  for info in ({}, {"client_capabilities": []}, None,
               {"client_capabilities": None}):
    progs, note = mr_routing.gate_mr_programs(
      ["phenix.xtriage", PICARD, "STOP"], info)
    assert_equal(progs, ["phenix.xtriage", PHASER, "STOP"])
    assert_true(note and "lacks" in note, note)
  progs, note = mr_routing.gate_mr_programs([PHASER, PICARD], {})
  assert_equal(progs, [PHASER])
  progs, note = mr_routing.gate_mr_programs([PHASER, "phenix.refine"], {})
  assert_equal(progs, [PHASER, "phenix.refine"])
  assert_equal(note, None)


def test_capable_client_gets_picard():
  progs, note = mr_routing.gate_mr_programs(
    ["phenix.process_predicted_model", PHASER, PICARD], CAPABLE)
  assert_equal(progs, ["phenix.process_predicted_model", PICARD])
  assert_true("supports picard" in note, note)
  progs, note = mr_routing.gate_mr_programs([PHASER, "STOP"], CAPABLE)
  assert_equal(progs, [PICARD, "STOP"])
  assert_equal(mr_routing.mr_program(CAPABLE), PICARD)


def test_user_can_ask_for_phaser():
  cases = [
    dict(CAPABLE, explicit_program=PHASER),
    dict(CAPABLE, user_advice="Please use Phaser for MR"),
    dict(CAPABLE, directives={"workflow_preferences": {
      "prefer_programs": [PHASER]}}),
    dict(CAPABLE, directives={"workflow_preferences": {
      "skip_programs": [PICARD]}}),
  ]
  for info in cases:
    assert_equal(mr_routing.mr_program(info), PHASER, str(info))
    progs, note = mr_routing.gate_mr_programs([PICARD], info)
    assert_equal(progs, [PHASER])
    assert_true("asked for Phaser" in note, note)


def test_voyager_words_do_not_mean_phaser():
  """phaser_voyager, phasertng and picard are not requests for Phaser."""
  for advice in ("use phaser_voyager", "run phaser-voyager picard",
                 "phasertng please", "solve with phaser or picard", ""):
    info = dict(CAPABLE, user_advice=advice)
    assert_equal(mr_routing.mr_program(info), PICARD, advice)


def test_phaser_asked_for_over_picard():
  """Phaser chosen in words that also name picard is a request for
  Phaser; "don't use phaser" is not (Codex J2 round 5, 1)."""
  for advice in ("Use Phaser instead of picard",
                 "use phaser, not picard",
                 "Please run phaser rather than the voyager program",
                 "solve with phaser; avoid picard",
                 "Avoid picard; use Phaser", "Not picard, use Phaser",
                 "Use Phaser instead of phenix.voyager.picard",
                 "run phenix.phaser, not voyager.picard"):
    info = dict(CAPABLE, user_advice=advice)
    assert_equal(mr_routing.mr_program(info), PHASER, advice)
  for advice in ("use picard instead of phaser", "don't use phaser",
                 "do not run phaser, use picard",
                 "use phenix.voyager.picard instead of phenix.phaser"):
    info = dict(CAPABLE, user_advice=advice)
    assert_equal(mr_routing.mr_program(info), PICARD, advice)
  # through PERCEIVE and BUILD
  for advice in ("Use Phaser instead of picard", "Avoid picard; use Phaser",
                 "Not picard, use Phaser",
                 "Use Phaser instead of phenix.voyager.picard"):
    state, valid = _run_pipeline(CAPABLE, user_advice=advice)
    assert_in(PHASER, valid)
    assert_not_in(PICARD, valid)
    assert_true(state["command"].startswith("phenix.phaser "),
                "%s: %s" % (advice, state["command"]))


def test_rollback_switch():
  # the switch is routing_enabled in picard's programs.yaml entry
  assert_true(mr_routing.routing_enabled())
  saved = mr_routing._program_entry
  try:
    def entry(name):
      d = dict(saved(name))
      if name == PICARD:
        d["routing_enabled"] = False
      return d
    mr_routing._program_entry = entry
    assert_false(mr_routing.routing_enabled())
    progs, note = mr_routing.gate_mr_programs([PICARD], CAPABLE)
    assert_equal(progs, [PHASER])
    assert_true("routing is off" in note, note)
    # a missing key also means off
    mr_routing._program_entry = lambda name: dict(
      (k, v) for k, v in saved(name).items() if k != "routing_enabled")
    assert_false(mr_routing.routing_enabled())
  finally:
    mr_routing._program_entry = saved
  assert_true(mr_routing.routing_enabled())


def test_advice_windows_are_parameters():
  """The word windows of the advice reading come from advice_routing in
  picard's programs.yaml entry."""
  assert_equal(mr_routing.advice_windows(), (3, 2))
  neg = "Do not use the new picard"            # 3 filler words
  pref = "phaser old program over picard"      # 2 filler words
  assert_equal(mr_routing.advice_choice(neg), PHASER)
  assert_equal(mr_routing.advice_choice(pref), PHASER)
  saved = mr_routing._program_entry

  def with_windows(negation, preference):
    def entry(name):
      d = dict(saved(name))
      if name == PICARD:
        d["advice_routing"] = {"negation_window_words": negation,
                               "preference_window_words": preference}
      return d
    return entry
  try:
    mr_routing._program_entry = with_windows(2, 2)
    assert_true(mr_routing.advice_choice(neg) != PHASER)
    assert_equal(mr_routing.advice_choice(pref), PHASER)
    mr_routing._program_entry = with_windows(3, 1)
    assert_equal(mr_routing.advice_choice(neg), PHASER)
    assert_true(mr_routing.advice_choice(pref) != PHASER)
    # missing: adjacent words only
    mr_routing._program_entry = lambda name: dict(
      (k, v) for k, v in saved(name).items() if k != "advice_routing")
    assert_equal(mr_routing.advice_windows(), (0, 0))
  finally:
    mr_routing._program_entry = saved
  assert_equal(mr_routing.advice_choice(neg), PHASER)


def test_existing_result_windows_are_parameters():
  """The word windows of the phrases that name an MR result already there
  come from advice_routing in picard's programs.yaml entry."""
  from agent import placement_checker as pc
  result = "refine the current high quality phaser solution"   # 3 words
  placed = "refine the best search model placed by phaser"     # 2 words
  assert_equal(pc.remove_existing_mr_results(result), "refine ")
  assert_equal(pc.remove_existing_mr_results(placed), "refine ")
  # one word more than the window: still read as asking for MR
  assert_in("phaser", pc.remove_existing_mr_results(
    "refine the current very high quality phaser solution"))
  saved = pc._advice_routing
  assert_equal(saved().get("existing_result_window_words"), 3)
  assert_equal(saved().get("placed_model_window_words"), 2)

  def with_windows(result_words, placed_words):
    return lambda: dict(saved(),
                        existing_result_window_words=result_words,
                        placed_model_window_words=placed_words)
  try:
    pc._advice_routing = with_windows(2, 2)
    assert_in("phaser", pc.remove_existing_mr_results(result))
    assert_equal(pc.remove_existing_mr_results(placed), "refine ")
    pc._advice_routing = with_windows(3, 1)
    assert_equal(pc.remove_existing_mr_results(result), "refine ")
    assert_in("phaser", pc.remove_existing_mr_results(placed))
    # missing: adjacent words only
    pc._advice_routing = lambda: {}
    assert_equal(pc.remove_existing_mr_results(
      "refine the phaser solution"), "refine ")
    assert_in("phaser", pc.remove_existing_mr_results(
      "refine the current phaser solution"))
  finally:
    pc._advice_routing = saved
  assert_equal(pc.remove_existing_mr_results(result), "refine ")


def test_gui_picard_folder_is_found_again():
  """A restarted session finds picard's outputs in the folder the GUI
  made for the step, sub_NN_voyager.picard (the program name with its
  dot), when the stored paths no longer exist."""
  from agent.session import AgentSession
  d = tempfile.mkdtemp()
  try:
    session = AgentSession(session_dir=d)
    cycle = {"cycle_number": 2, "program": PICARD,
             "result": "SUCCESS: done",
             "output_files": ["/gone/sub_02_voyager.picard/picard_2.1.pdb"]}
    for name in ("sub_02_voyager.picard", "sub_03_refine"):
      os.makedirs(os.path.join(d, name))
      with open(os.path.join(d, name, "picard_2.1.pdb"
                if "picard" in name else "refine_3.pdb"), "w") as f:
        f.write("x\n")
    found = session._discover_cycle_outputs(cycle)
    assert_equal(found, [os.path.join(d, "sub_02_voyager.picard",
                                      "picard_2.1.pdb")])
    # a folder numbered differently (after a restart), and the name with
    # an underscore, are found as before
    os.rename(os.path.join(d, "sub_02_voyager.picard"),
              os.path.join(d, "sub_05_voyager.picard"))
    assert_equal(len(session._discover_cycle_outputs(cycle)), 1)
    os.rename(os.path.join(d, "sub_05_voyager.picard"),
              os.path.join(d, "sub_02_voyager_picard"))
    assert_equal(len(session._discover_cycle_outputs(cycle)), 1)
  finally:
    shutil.rmtree(d)


def test_gate_program():
  assert_equal(mr_routing.gate_program("phenix.refine", {}),
               ("phenix.refine", None))
  assert_equal(mr_routing.gate_program(PICARD, {})[0], PHASER)
  assert_equal(mr_routing.gate_program(PHASER, CAPABLE)[0], PICARD)
  assert_equal(mr_routing.gate_program(PICARD, CAPABLE), (PICARD, None))


# =========================================================================
# Contract and transport
# =========================================================================

def test_contract_field_default_and_transport():
  from agent import contract
  si = contract.normalize_session_info({})
  assert_equal(si["client_capabilities"], [])
  assert_true(contract.CURRENT_PROTOCOL_VERSION >= 10)
  from agent.api_client import build_session_state
  st = build_session_state({"client_capabilities": ["voyager_mr"]})
  assert_equal(st.get("client_capabilities"), ["voyager_mr"])
  st = build_session_state({"experiment_type": "xray"})
  assert_not_in("client_capabilities", st)


# =========================================================================
# YAML: command, history flags, categories
# =========================================================================

def test_picard_command():
  from agent.program_registry import ProgramRegistry
  r = ProgramRegistry()
  cmd = r.build_command(PICARD, {
    "data_mtz": "data.mtz", "model": ["beta.pdb", "blip.pdb"],
    "sequence": ["beta.seq", "blip.seq"]}, {"nproc": 8})
  assert_true(cmd.startswith("phenix.voyager.picard data.mtz beta.pdb "
                             "blip.pdb beta.seq blip.seq"), cmd)
  assert_in("phasertng.threads.number=8", cmd)
  # picard must not refine atoms against a test set it picks itself
  assert_in("phasertng.macxref.macrocycle=off", cmd)
  # Phaser is unchanged: first model only
  cmd = r.build_command(PHASER, {"data_mtz": "data.mtz",
                                 "model": ["beta.pdb", "blip.pdb"]}, {})
  assert_equal(cmd, "phenix.phaser data.mtz beta.pdb phaser.mode=MR_AUTO")


_PLAIN_FILES = ("beta_blip.mtz", "beta.pdb", "blip.pdb", "beta.seq",
                "blip.seq")


def _build_plain_named(program, llm_files, names=_PLAIN_FILES,
                       best_files=None):
  """Build a command as in live run 3 (2026-12-06): models named plainly
  (beta.pdb, blip.pdb), so they are only in the "model" category, and
  the LLM naming one model or none.  names: the files present;
  best_files: {category: file name}."""
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  d = tempfile.mkdtemp()
  try:
    files = [_write(d, n) for n in names]
    p = dict((os.path.basename(f), f) for f in files)
    cats = _categorize_files(files)
    if "blip.pdb" in p:
      assert_not_in(p["blip.pdb"], cats.get("search_model") or [])
    llm = None if llm_files is None else dict(
      (k, [p[n] for n in v] if isinstance(v, list) else p[v])
      for k, v in llm_files.items())
    ctx = CommandContext(
      cycle_number=2, experiment_type="xray", resolution=3.0,
      best_files=dict((k, p[v]) for k, v in (best_files or {}).items()),
      rfree_mtz=None, categorized_files=cats,
      workflow_state="xray_analyzed", history=[], llm_files=llm,
      llm_strategy=None, recovery_strategies=None, directives={},
      log=lambda m: None, files_local=True)
    cmd = CommandBuilder().build(program, files, ctx)
    return " ".join(os.path.basename(w) for w in (cmd or "").split())
  finally:
    shutil.rmtree(d)


def test_picard_command_plain_named_models():
  """Every search model reaches picard when the models are named plainly
  (live run 3 placed beta only: the LLM named beta.pdb, and the fallback
  "model" category gave one file).  Phaser, which uses the first model,
  is unchanged."""
  run3 = {"data_mtz": "beta_blip.mtz", "model": "beta.pdb",
          "sequence": ["beta.seq", "blip.seq"]}
  for llm_files in (run3, None):
    cmd = _build_plain_named(PICARD, llm_files)
    assert_true(cmd.startswith("phenix.voyager.picard "), cmd)
    assert_in(" beta.pdb ", cmd)
    assert_in(" blip.pdb ", cmd)
  cmd = _build_plain_named(PHASER, run3)
  assert_true(cmd.startswith("phenix.phaser beta_blip.mtz beta.pdb "), cmd)
  assert_not_in("blip.pdb", cmd)
  # a best model, with and without the LLM naming it
  for llm_files in (run3, None):
    cmd = _build_plain_named(PICARD, llm_files, best_files={"model":
                                                            "beta.pdb"})
    assert_in(" beta.pdb ", cmd)
    assert_in(" blip.pdb ", cmd)
  # a processed model next to plain ones: all reach picard, whose client
  # chooses one model per component
  mixed = _PLAIN_FILES + ("beta_processed.pdb",)
  cmd = _build_plain_named(PICARD, None, names=mixed)
  for n in ("beta_processed.pdb", "beta.pdb", "blip.pdb"):
    assert_in(" %s " % n, cmd)
  # two alternatives named for one component, another component left out
  cmd = _build_plain_named(PICARD, {"data_mtz": "beta_blip.mtz", "model": [
    "beta.pdb", "beta_processed.pdb"]}, names=mixed + ("blip_processed.pdb",))
  assert_in(" blip_processed.pdb ", cmd)
  assert_in(" blip.pdb ", cmd)
  # two named by the LLM, one of them outside the collected categories (a
  # .cif is only "cif"), and the other component left out: the lists are
  # merged by file, not compared by length
  cmd = _build_plain_named(PICARD, {"data_mtz": "beta_blip.mtz",
                                    "model": "beta.pdb",
                                    "model_2": "beta.cif"},
                           names=("beta_blip.mtz", "beta.pdb", "beta.cif",
                                  "blip_processed.pdb"))
  assert_in(" blip_processed.pdb ", cmd)
  # models placed by earlier cycles are not search models, also when they
  # are in a collected category too (beta_modified.pdb is unclassified_pdb
  # and refined)
  placed = _PLAIN_FILES + ("refine_001_001.pdb", "PHASER.1.pdb",
                           "picard_2.1.pdb", "beta_modified.pdb",
                           "beta_plus_lig.pdb", "map_to_model.pdb",
                           "model_processed_modified.pdb")
  for best in ({}, {"model": "refine_001_001.pdb"},
               {"model": "model_processed_modified.pdb"}):
    cmd = _build_plain_named(PICARD, None, names=placed, best_files=best)
    assert_in(" beta.pdb ", cmd)
    assert_in(" blip.pdb ", cmd)
    for n in placed[len(_PLAIN_FILES):]:
      assert_not_in(n, cmd)
  # Phaser keeps its single model in each case
  for names, best, llm_files in ((mixed, None, None),
                                 (_PLAIN_FILES, {"model": "beta.pdb"}, None)):
    cmd = _build_plain_named(PHASER, llm_files, names=names, best_files=best)
    assert_equal(len([w for w in cmd.split() if w.endswith(".pdb")]), 1)


def test_picard_strategy_translation():
  """Phaser-style settings reach picard in picard's form, or not at all:
  observation labels become phasertng.labin.labels; copies, resolution
  and other bare short names are dropped (picard would stop on them)."""
  from agent.program_registry import ProgramRegistry
  from agent.mtz_inspector import select_obs_labels_for
  r = ProgramRegistry()
  files = {"data_mtz": "data.mtz", "model": ["beta.pdb"]}
  cmd = r.build_command(PICARD, files, {
    "obs_labels": "IMEAN,SIGIMEAN", "ncopies": 2, "component_copies": 2,
    "resolution": 2.5, "unit_cell": "50 60 70 90 90 90", "nproc": 4})
  assert_in("phasertng.labin.labels=IMEAN,SIGIMEAN", cmd)
  for word in ("ncopies", "copies", "resolution", "unit_cell",
               "obs_labels"):
    assert_not_in(word, cmd)
  # multi-array MTZ: picard prefers intensities, as phasertng does
  info = {"merged_amplitudes": ["FOBS,SIGFOBS"],
          "merged_intensities": ["IOBS,SIGIOBS"]}
  assert_equal(select_obs_labels_for(PICARD, info), "IOBS,SIGIOBS")
  assert_equal(select_obs_labels_for(PHASER, info), "FOBS,SIGFOBS")
  inv = [i for i in r.get_program(PICARD).get("invariants", [])
         if i.get("fix", {}).get("auto_fill_obs_labels")]
  assert_equal(len(inv), 1)


def test_history_flags():
  from agent.workflow_state import _analyze_history
  def entry(program, command, result="SUCCESS: done"):
    return {"program": program, "command": command, "result": result}
  h = _analyze_history([entry(
    PICARD, "phenix.voyager.picard d.mtz PHASER.1.pdb s.seq "
    "phasertng.threads.number=4")])
  assert_true(h.get("picard_done"), h)
  assert_false(h.get("phaser_done"), "picard set phaser_done")
  assert_equal(h.get("picard_count"), 1)
  h = _analyze_history([entry(PICARD, "phenix.voyager.picard d.mtz m.pdb",
                              "FAILED: Exit Code: 66")])
  assert_false(h.get("picard_done"), "failed picard set picard_done")
  h = _analyze_history([entry(PHASER, "phenix.phaser d.mtz m.pdb")])
  assert_true(h.get("phaser_done"))
  assert_false(h.get("picard_done"))
  # a Phaser run on a picard model, or in a folder named picard, is a
  # Phaser run (Codex J2 round 2, 11)
  for cmd in ("phenix.phaser d.mtz picard_model.pdb",
              "phenix.phaser /work/picard/d.mtz /work/picard/m.pdb"):
    h = _analyze_history([entry(PHASER, cmd)])
    assert_true(h.get("phaser_done"), cmd)
    assert_false(h.get("picard_done"), cmd)


def test_mr_done_context_and_conditions():
  from agent.workflow_engine import WorkflowEngine, _mr_done
  for ctx, expected in (({}, False), ({"phaser_done": True}, True),
                        ({"picard_done": True}, True),
                        ({"mr_done": True}, True)):
    assert_equal(_mr_done(ctx), expected, str(ctx))
  engine = WorkflowEngine()
  ctx = engine.build_context(
    {"data_mtz": ["d.mtz"], "model": ["picard_2.1.pdb"],
     "phaser_output": ["picard_2.1.pdb"]},
    {"picard_done": True, "xtriage_done": True})
  assert_true(ctx.get("mr_done"))
  assert_true(ctx.get("picard_done"))
  assert_false(ctx.get("phaser_done"))


def test_mr_step_and_placement_after_picard():
  """Neither MR program is offered again once picard has run, and picard
  history alone counts as placement."""
  from agent.workflow_engine import WorkflowEngine
  engine = WorkflowEngine()
  base = {"has_data_mtz": True, "has_model_for_mr": True,
          "has_processed_model": True, "xtriage_done": True}
  step = {"step": "molecular_replacement"}
  valid = engine.get_valid_programs("xray", step, dict(base))
  assert_in(PHASER, valid)
  assert_in(PICARD, valid)
  for done in ({"picard_done": True, "mr_done": True},
               {"picard_done": True}, {"phaser_done": True}):
    valid = engine.get_valid_programs("xray", step, dict(base, **done))
    assert_not_in(PHASER, valid, str(done))
    assert_not_in(PICARD, valid, str(done))
  for meth in (engine._has_placed_model_from_history,
               engine._has_placed_model):
    assert_true(meth({}, {"picard_done": True}), meth.__name__)
    assert_false(meth({}, {}), meth.__name__)


def test_picard_output_category():
  from agent.workflow_state import _categorize_files
  d = tempfile.mkdtemp()
  try:
    names = ("picard_3.1.pdb", "picard_3_data.mtz")
    paths = [_write(d, n) for n in names]
    files = _categorize_files(paths)
    assert_in(paths[0], files.get("phaser_output", []))
    assert_in(paths[0], files.get("model", []))
    assert_not_in(paths[0], files.get("search_model", []))
    assert_not_in(paths[0], files.get("pdb_template", []))
    assert_in(paths[1], files.get("data_mtz", []))
  finally:
    shutil.rmtree(d)


# =========================================================================
# Pipeline: perceive -> plan -> build, rules-only, dummy files
# =========================================================================

_ATOMS = "".join(
  "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n"
  % (i, i, 3.8 * i % 50, 1.5 * i % 40, 2.0 * i % 30) for i in range(1, 201))


def _write(d, name):
  path = os.path.join(d, name)
  with open(path, "w", encoding="utf-8") as f:
    f.write(_ATOMS if name.endswith(".pdb") else "x\n")
  return path


def _run_pipeline(session_info, user_advice="", history=None, extra=(),
                  directives=None,
                  models=("beta_processed.pdb", "blip_processed.pdb")):
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  d = tempfile.mkdtemp()
  try:
    files = [_write(d, n) for n in
             ("beta_blip.mtz",) + tuple(models) + tuple(extra)]
    if history is None:
      history = []
    history = [{"cycle_number": 1, "program": "phenix.xtriage",
                "command": "phenix.xtriage beta_blip.mtz",
                "result": "SUCCESS: done"}] + list(history)
    si = dict({"experiment_type": "xray", "client_protocol_version": 10},
              **session_info)
    state = {"log_text": "", "history": history, "available_files": files,
             "guidelines": user_advice, "user_advice": user_advice,
             "session_resolution": 3.0, "session_info": si,
             "abort_on_red_flags": False, "abort_on_warnings": False,
             "cycle_number": len(history) + 1,
             "directives": directives or {}, "bad_inject_params": {}}
    state = gn.perceive(state)
    valid = list(state.get("workflow_state", {}).get("valid_programs", []))
    state = gn.plan(state)
    state = gn.build(state)
    return state, valid
  finally:
    shutil.rmtree(d)
    gn.set_rules_only_mode(saved)


def test_pipeline_old_client_runs_phaser():
  state, valid = _run_pipeline({})
  assert_in(PHASER, valid)
  assert_not_in(PICARD, valid)
  assert_true(state["command"].startswith("phenix.phaser "),
              state.get("command"))


def test_pipeline_capable_client_runs_picard():
  state, valid = _run_pipeline({"client_capabilities": ["voyager_mr"]})
  assert_in(PICARD, valid)
  assert_not_in(PHASER, valid)
  cmd = state["command"]
  assert_true(cmd.startswith("phenix.voyager.picard "), cmd)
  assert_in("beta_processed.pdb", cmd)
  assert_in("blip_processed.pdb", cmd)


def test_pipeline_explicit_requests():
  state, valid = _run_pipeline({"client_capabilities": ["voyager_mr"],
                                "explicit_program": PHASER})
  assert_true(state["command"].startswith("phenix.phaser "))
  state, valid = _run_pipeline({"client_capabilities": ["voyager_mr"]},
                               user_advice="Please solve this with phaser")
  assert_true(state["command"].startswith("phenix.phaser "))
  # A client without the capability cannot be given picard, even when the
  # user names it.
  state, valid = _run_pipeline({"explicit_program": PICARD})
  assert_not_in(PICARD, valid)
  assert_true(state["command"].startswith("phenix.phaser "))


def test_pipeline_no_second_mr_after_picard():
  hist = [{"cycle_number": 2, "program": PICARD,
           "command": "phenix.voyager.picard beta_blip.mtz "
                      "beta_processed.pdb blip_processed.pdb",
           "result": "SUCCESS: done"}]
  for si in ({}, {"client_capabilities": ["voyager_mr"]}):
    state, valid = _run_pipeline(si, history=hist,
                                 extra=("picard_2.1.pdb",))
    assert_not_in(PICARD, valid)
    assert_not_in(PHASER, valid)
    assert_true(state["command"].startswith("phenix.refine "),
                state.get("command"))
    assert_in("picard_2.1.pdb", state["command"])


def test_pipeline_no_second_mr_by_injection():
  """An explicit request for the other MR program after a successful MR
  (Codex J2 review 6) is not offered."""
  hist = [{"cycle_number": 2, "program": PHASER,
           "command": "phenix.phaser beta_blip.mtz beta_processed.pdb",
           "result": "SUCCESS: done"}]
  state, valid = _run_pipeline({"client_capabilities": ["voyager_mr"],
                                "explicit_program": PICARD},
                               history=hist, extra=("PHASER.1.pdb",))
  assert_not_in(PICARD, valid)
  assert_not_in(PHASER, valid)
  assert_true(not state["command"].startswith("phenix.voyager.picard"),
              state.get("command"))


def test_pipeline_skip_one_mr_program():
  """Skipping picard routes to Phaser and does not end MR; skipping the
  only MR program a client can run skips MR, as skipping phaser did
  before (Codex J2 review 9)."""
  cap = {"client_capabilities": ["voyager_mr"]}
  skip_picard = {"workflow_preferences": {"skip_programs": [PICARD]}}
  state, valid = _run_pipeline(cap, directives=skip_picard)
  assert_in(PHASER, valid)
  assert_true(state["command"].startswith("phenix.phaser "),
              state.get("command"))
  skip_phaser = {"workflow_preferences": {"skip_programs": [PHASER]}}
  state, valid = _run_pipeline(cap, directives=skip_phaser)
  assert_in(PICARD, valid)
  state, valid = _run_pipeline({}, directives=skip_phaser)
  assert_not_in(PHASER, valid)
  assert_not_in(PICARD, valid)


def test_pipeline_after_program_follows_routing():
  dirs = {"stop_conditions": {"after_program": PHASER}}
  state, valid = _run_pipeline({"client_capabilities": ["voyager_mr"]},
                               directives=dirs)
  assert_equal(state["directives"]["stop_conditions"]["after_program"],
               PICARD)
  state, valid = _run_pipeline({}, directives=dirs)
  assert_equal(state["directives"]["stop_conditions"]["after_program"],
               PHASER)


def test_build_gate_on_a_named_program():
  """BUILD maps an intent naming picard (resumed plan, LLM) for an old
  client to Phaser, and the reverse for a capable client."""
  from agent import graph_nodes as gn
  d = tempfile.mkdtemp()
  try:
    files = [_write(d, n) for n in ("beta_blip.mtz", "beta_processed.pdb")]
    for si, program, expected in (({}, PICARD, "phenix.phaser "),
                                  ({"client_capabilities": ["voyager_mr"]},
                                   PHASER, "phenix.voyager.picard ")):
      state = {"intent": {"program": program, "strategy": {}, "files": {}},
               "available_files": files, "history": [],
               "session_info": dict(si, experiment_type="xray"),
               "user_advice": "", "directives": {},
               "workflow_state": {"valid_programs": [program]},
               "session_resolution": 3.0, "debug_log": []}
      state = gn.build(state)
      assert_true(state["command"].startswith(expected),
                  "%s -> %s" % (program, state.get("command")))
      assert_true(any("MR routing" in l for l in state["debug_log"]))
  finally:
    shutil.rmtree(d)


def test_autobuild_map_file_after_mr():
  """After picard (no phased MTZ) AutoBuild gets no map_file; the
  observed data must never be passed as map coefficients (Codex J2
  review 8).  After Phaser it still gets PHASER.1.mtz as before; after
  phenix.refine it gets the refinement map coefficients (it used to get
  the refinement's data copy, which AutoBuild cannot read as a map)."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  try:
    for prog, outs, expect_map in (
        (PICARD, ("picard_2.1.pdb",), None),
        (PHASER, ("PHASER.1.pdb", "PHASER.1.mtz"), "PHASER.1.mtz"),
        # after refinement: its map coefficients, not its data copy
        ("phenix.refine", ("picard_2.1.pdb", "refine_003_001.pdb",
          "refine_003_001.mtz", "refine_003_001_data.mtz"),
         "refine_003_001.mtz")):
      d = tempfile.mkdtemp()
      try:
        files = [_write(d, n) for n in
                 ("beta_blip.mtz", "beta_processed.pdb", "seq.fa") + outs]
        hist = [{"cycle_number": 2, "program": prog,
                 "command": "%s beta_blip.mtz beta_processed.pdb" % prog,
                 "result": "SUCCESS: done"}]
        state = {"log_text": "", "history": hist, "available_files": files,
                 "guidelines": "", "user_advice": "",
                 "session_resolution": 3.0,
                 "session_info": {"experiment_type": "xray",
                                  "client_capabilities": ["voyager_mr"]},
                 "abort_on_red_flags": False, "abort_on_warnings": False,
                 "cycle_number": 3, "directives": {},
                 "bad_inject_params": {}}
        state = gn.perceive(state)
        # also when the LLM names the observed data as the map (Codex J2
        # round 2, 3)
        for hint in ({}, {"map_coeffs": os.path.join(d, "beta_blip.mtz")}):
          st = dict(state)
          st["debug_log"] = []
          st["intent"] = {"program": "phenix.autobuild", "strategy": {},
                          "files": dict(hint)}
          st["workflow_state"] = dict(state["workflow_state"],
                                      valid_programs=["phenix.autobuild"])
          st = gn.build(st)
          cmd = st.get("command") or ""
          assert_true(cmd.startswith("phenix.autobuild "), cmd)
          assert_not_in("map_file=%s" % os.path.join(d, "beta_blip.mtz"),
                        cmd)
          if expect_map:
            assert_in("map_file=%s" % os.path.join(d, expect_map), cmd)
          else:
            assert_not_in("map_file=", cmd)
      finally:
        shutil.rmtree(d)
  finally:
    gn.set_rules_only_mode(saved)


def test_phaser_settings_follow_routing():
  """A user's Phaser settings (directives program_settings) are passed to
  picard when picard takes them (labels, threads); any other Phaser
  setting keeps Phaser (Codex J2 round 2, 4)."""
  cap = {"client_capabilities": ["voyager_mr"]}
  state, valid = _run_pipeline(cap, directives={"program_settings": {
    PHASER: {"obs_labels": "FB,SIGFB"}}})
  cmd = state["command"]
  assert_true(cmd.startswith("phenix.voyager.picard "), cmd)
  assert_in("phasertng.labin.labels=FB,SIGFB", cmd)
  state, valid = _run_pipeline(cap, directives={"program_settings": {
    PHASER: {"component_copies": 2}}})
  assert_true(state["command"].startswith("phenix.phaser "),
              state["command"])
  assert_true(mr_routing.phaser_requested({"directives": {
    "program_settings": {PHASER: {"component_copies": 2}}}}))
  assert_false(mr_routing.phaser_requested({"directives": {
    "program_settings": {PHASER: {"obs_labels": "F,SIGF"}}}}))
  # routing and the builder agree on what picard takes
  from agent.program_registry import ProgramRegistry
  assert_equal(mr_routing.picard_carries(),
               set(ProgramRegistry().get_strategy_flags(PICARD)))
  assert_equal(mr_routing.picard_carries(), set(["obs_labels", "nproc"]))


def test_after_program_satisfied_by_either_mr():
  """A directive "stop after MR" made for one MR program is satisfied by
  a successful run of the other (a session resumed with other routing;
  Codex J2 round 2, 10)."""
  cap = {"client_capabilities": ["voyager_mr"]}
  for done, ap in ((PHASER, PHASER), (PICARD, PHASER), (PHASER, PICARD)):
    hist = [{"cycle_number": 2, "program": done,
             "command": "%s beta_blip.mtz beta_processed.pdb" % done,
             "result": "SUCCESS: done"}]
    state, valid = _run_pipeline(cap, history=hist, directives={
      "stop_conditions": {"after_program": ap}})
    assert_equal(state["directives"]["stop_conditions"]["after_program"],
                 done)
  # nothing done yet: the directive names the routed program
  state, valid = _run_pipeline(cap, directives={
    "stop_conditions": {"after_program": PHASER}})
  assert_equal(state["directives"]["stop_conditions"]["after_program"],
               PICARD)


def test_advice_wording_round8():
  """Wordings from Codex J2 round 8: rejecting picard alone, preference
  and replacement, quotes and emphasis, longer and following negation,
  and negation of something else (findings 1 to 4)."""
  from agent.mr_routing import advice_choice
  phaser = (
    "Avoid picard", "Do not use picard", "Skip Voyager", "MR without picard",
    "Prefer Phaser over picard", "Choose Phaser over Voyager",
    "Replace picard with Phaser", "Switch from picard to Phaser",
    "Use Phaser in place of picard", "Use Phaser. Picard failed before",
    "Please use Phaser; picard is too slow",
    "Use Phaser instead of `picard`", "Use **Phaser** instead of **picard**",
    "Use Phaser, not the new fast picard implementation",
    "No problem with Phaser; use it",
    "Do not change Phaser settings; use Phaser",
    "Use Phaser without restarting Phaser", "Do not skip Phaser",
    "Never skip Phaser", "use phaser")
  picard = (
    "Do not use the old Phaser program", u"Don\u2019t use Phaser",
    "Don't run phenix.phaser", "Dont run Phaser",
    "Refrain from using Phaser", "I don't want to use Phaser",
    "Phaser must not be used", "Prefer picard over Phaser",
    "Replace Phaser with picard",
    "Solve the structure using picard, not phenix.phaser")
  neutral = ("solve with phaser or picard", "use phaser_voyager",
             "phasertng please", "", "run molecular replacement",
             "use picard")
  for advice in phaser:
    assert_equal(advice_choice(advice), PHASER, advice)
  for advice in picard:
    assert_equal(advice_choice(advice), PICARD, advice)
  for advice in neutral:
    assert_equal(advice_choice(advice), None, advice)
  # through directive extraction, PERCEIVE and BUILD
  from agent.directive_extractor import extract_directives_simple
  for advice in ("Skip Voyager", "Prefer Phaser over picard",
                 "Do not skip Phaser", "Avoid phasertng.picard; use Phaser",
                 "No problem with Phaser; use it"):
    d = extract_directives_simple(advice)
    state, valid = _run_pipeline(CAPABLE, user_advice=advice, directives=d)
    assert_in(PHASER, valid, advice)
    assert_true(state["command"].startswith("phenix.phaser "),
                "%s: %s" % (advice, state["command"]))


def test_skip_extraction_names():
  """Skip directives: Voyager package names are not Phaser, and a
  negated rejection is no rejection (Codex J2 round 8, 4 and 6)."""
  from agent.directive_extractor import extract_directives_simple
  for advice in ("Avoid phasertng.picard; use Phaser",
                 "Skip phasertng.picard, run Phaser",
                 "Avoid phaser_voyager; use Phaser",
                 "Do not skip Phaser", "Never avoid phaser"):
    d = extract_directives_simple(advice)
    skip = (d.get("workflow_preferences") or {}).get("skip_programs") or []
    assert_not_in(PHASER, skip, advice)
  for advice in ("Don't run Phaser", u"Don\u2019t run Phaser",
                 "skip phaser"):
    d = extract_directives_simple(advice)
    skip = (d.get("workflow_preferences") or {}).get("skip_programs") or []
    assert_in(PHASER, skip, advice)


def test_advice_wording_round9():
  """Codex J2 round 9: negated preference, choose/select, "can't",
  qualified rejection, "prefer X to Y", past use, _emphasis_."""
  from agent.mr_routing import advice_choice
  for advice in ("Don't switch from picard to Phaser",
                 "Do not use Phaser in place of picard",
                 "Do not choose Phaser", "Do not select Phaser",
                 "Phaser can't be used", "Phaser cannot be used",
                 "Don't run phenix.phaser",
                 "Solve the structure without phenix.phaser"):
    assert_equal(advice_choice(advice), PICARD, advice)
  for advice in ("I prefer Phaser to picard",
                 "Please use Phaser; I used to use picard",
                 "Use _Phaser_ instead of _picard_",
                 "Don't switch from Phaser to picard"):
    assert_equal(advice_choice(advice), PHASER, advice)
  from agent.directive_extractor import extract_directives_simple
  for advice in ("Don't switch from picard to Phaser",
                 "Do not use Phaser in place of picard",
                 "Do not choose Phaser"):
    d = extract_directives_simple(advice)
    state, valid = _run_pipeline(CAPABLE, user_advice=advice, directives=d)
    assert_in(PICARD, valid, advice)
    assert_true(state["command"].startswith("phenix.voyager.picard "),
                "%s: %s" % (advice, state["command"]))
  for advice in ("I prefer Phaser to picard",
                 "Please use Phaser; I used to use picard"):
    d = extract_directives_simple(advice)
    state, valid = _run_pipeline(CAPABLE, user_advice=advice, directives=d)
    assert_true(state["command"].startswith("phenix.phaser "),
                "%s: %s" % (advice, state["command"]))


def test_advice_wording_round10():
  """Codex J2 round 10: a negation governs only what follows it; "with
  Phaser" and "using Phaser" choose it; rejecting both programs skips
  MR."""
  from agent.mr_routing import advice_choice
  from agent.directive_extractor import extract_directives_simple
  for advice in ("I don't want to use picard so please switch from picard "
                 "to Phaser",
                 "Do not use picard and switch from picard to Phaser",
                 "Solve the structure with Phaser; picard failed before",
                 "Run molecular replacement using Phaser; picard failed"):
    assert_equal(advice_choice(advice), PHASER, advice)
    d = extract_directives_simple(advice)
    state, valid = _run_pipeline(CAPABLE, user_advice=advice, directives=d)
    assert_true(state["command"].startswith("phenix.phaser "),
                "%s: %s" % (advice, state["command"]))
  for advice in ("Skip Phaser; skip picard", "Do not use picard or Phaser"):
    d = extract_directives_simple(advice)
    skip = (d.get("workflow_preferences") or {}).get("skip_programs") or []
    assert_in(PHASER, skip, advice)
    assert_in(PICARD, skip, advice)
    state, valid = _run_pipeline(CAPABLE, user_advice=advice, directives=d)
    assert_not_in(PHASER, valid, advice)
    assert_not_in(PICARD, valid, advice)


def test_round11_negated_prefer_and_picard_directives():
  """Codex J2 round 11: negated "prefer X over Y"; skipping both MR
  programs by full names; picard program_settings, after_program and
  grounding now that phenix.voyager.picard is a valid directive name."""
  from agent.mr_routing import advice_choice
  from agent.directive_extractor import extract_directives_simple
  from agent.directive_extractor import validate_directives
  from agent.directive_extractor import _program_name_variants
  assert_equal(advice_choice(u"Don\u2019t prefer Phaser over picard"), PICARD)
  assert_equal(advice_choice("Do not prefer picard over Phaser"), PHASER)
  for advice in ("Do not use phenix.voyager.picard or phenix.phaser",
                 "Skip phenix.voyager.picard and phenix.phaser"):
    d = extract_directives_simple(advice)
    skip = (d.get("workflow_preferences") or {}).get("skip_programs") or []
    assert_in(PHASER, skip, advice)
    assert_in(PICARD, skip, advice)
  # a picard setting only Phaser has keeps Phaser, with the setting
  d = validate_directives({"program_settings": {
    PICARD: {"component_copies": 4}}})
  assert_equal(d["program_settings"][PHASER], {"component_copies": 4})
  assert_not_in(PICARD, d["program_settings"])
  state, valid = _run_pipeline(CAPABLE, directives=d)
  assert_true(state["command"].startswith("phenix.phaser "), state["command"])
  assert_in("phaser.search_copies=4", state["command"])
  # ... labels reach Phaser for an old client; nproc stays with picard
  d = validate_directives({"program_settings": {
    PICARD: {"obs_labels": "FB,SIGFB", "nproc": 8}}})
  assert_equal(d["program_settings"][PICARD], {"nproc": 8})
  state, valid = _run_pipeline({}, directives=d)
  assert_in("phaser.xray_data.obs_labels=FB,SIGFB", state["command"])
  state, valid = _run_pipeline(CAPABLE, directives=d)
  assert_in("phasertng.labin.labels=FB,SIGFB", state["command"])
  # stop after picard with later work asked for: the stop is cleared,
  # as for Phaser
  for prog in (PHASER, PICARD):
    d = validate_directives({
      "stop_conditions": {"after_program": prog,
                          "stop_after_requested": True},
      "constraints": ["then refine the model"]})
    assert_not_in("after_program", d.get("stop_conditions") or {}, prog)
  assert_in("picard", _program_name_variants(PICARD))


# Live run 2026-12-06 (beta-blip, anthropic, run 2): the user's advice,
# the LLM's complete rewrite of it (which names Phaser only as an example
# and mentions later "model rebuilding") and the directives.
def _live_run():
  path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "live_mr_run_2026_12_06.json")
  with open(path, encoding="utf-8") as f:
    return json.load(f)


_LIVE_RUN = _live_run()
_RAW_ADVICE = _LIVE_RUN["raw_advice"]
_REWRITTEN_ADVICE = _LIVE_RUN["processed_advice"]
_LIVE_DIRECTIVES = _LIVE_RUN["directives"]


def test_routing_reads_the_users_own_advice():
  """The MR choice comes from the user's own words (raw_user_advice,
  protocol v10), not from the LLM's rewrite of them."""
  # the rewrite alone reads as a Phaser request (the bug in the live run)
  assert_equal(mr_routing.advice_choice(_REWRITTEN_ADVICE), PHASER)
  info = dict(CAPABLE, user_advice=_REWRITTEN_ADVICE,
              raw_user_advice=_RAW_ADVICE)
  assert_equal(mr_routing.routing_advice(info), _RAW_ADVICE)
  assert_equal(mr_routing.mr_program(info), PICARD)
  # the user's own request for Phaser is still honoured
  info = dict(CAPABLE, user_advice=_REWRITTEN_ADVICE,
              raw_user_advice="Solve it with phenix.phaser")
  assert_equal(mr_routing.mr_program(info), PHASER)
  # a client that does not send raw_user_advice: the rewrite, as before
  info = dict(CAPABLE, user_advice=_REWRITTEN_ADVICE)
  assert_equal(mr_routing.mr_program(info), PHASER)
  # the field crosses the client/server boundary and defaults to ""
  from agent import contract
  assert_equal(contract.normalize_session_info({})["raw_user_advice"], "")
  from agent.api_client import build_session_state
  st = build_session_state({"raw_user_advice": _RAW_ADVICE})
  assert_equal(st.get("raw_user_advice"), _RAW_ADVICE)
  assert_not_in("raw_user_advice", build_session_state({}))
  # the whole PERCEIVE -> BUILD path
  state, valid = _run_pipeline(dict(CAPABLE, raw_user_advice=_RAW_ADVICE),
                               user_advice=_REWRITTEN_ADVICE)
  assert_in(PICARD, valid)
  assert_not_in(PHASER, valid)
  assert_true(state["command"].startswith("phenix.voyager.picard "),
              state.get("command"))
  state, valid = _run_pipeline(dict(CAPABLE),
                               user_advice=_REWRITTEN_ADVICE)
  assert_in(PHASER, valid)
  # the same with the run's directives and its plain file names
  state, valid = _run_pipeline(dict(CAPABLE, raw_user_advice=_RAW_ADVICE),
                               user_advice=_REWRITTEN_ADVICE,
                               directives=_LIVE_DIRECTIVES,
                               models=("beta.pdb", "blip.pdb"))
  assert_true(state["command"].split()[0] in (
    "phenix.voyager.picard", "phenix.model_vs_data"), state.get("command"))
  assert_not_in("phenix.refine", valid)
  assert_not_in(PHASER, valid)


def test_pipeline_mr_first_advice_with_plain_names():
  """Advice that asks for picard or Voyager before refinement is not read
  as refinement of a placed model (plain beta.pdb/blip.pdb names, so no
  name hints placement).  Advice that names an MR result already obtained
  still means refinement."""
  cases = [(advice, [advice]) for advice in (
    "Run picard, then refine the placed model",
    "Use Voyager to place the models, then refine",
    "Find the molecular replacement solution with the beta and blip "
    "models, then refine",
    "After the model is placed by Phaser, refine it",
    "Refine the model after MR placement",
    "Refine the model after Phaser placement")]
  # refinement advice while a constraint asks for MR first
  cases.append(("Refine the model", ["Place beta and blip with picard first"]))
  for advice, constraints in cases:
    state, valid = _run_pipeline(
      dict(CAPABLE), user_advice=advice,
      directives={"constraints": constraints},
      models=("beta.pdb", "blip.pdb"))
    # placement is not taken as given: picard runs, or the placement probe
    # runs first (these models have no cell), never refinement
    assert_true(state["command"].split()[0] in (
      "phenix.voyager.picard", "phenix.model_vs_data"),
                (advice, state.get("command"), valid))
    assert_not_in("phenix.refine", valid, advice)
  for advice in ("Refine the molecular replacement solution",
                 "Refine the Voyager MR solution"):
    state, valid = _run_pipeline(
      dict(CAPABLE), user_advice=advice,
      directives={"constraints": [advice]},
      models=("beta.pdb", "blip.pdb"))
    assert_not_in(PICARD, valid, advice)
    assert_true(state["command"].startswith("phenix.refine "),
                (advice, state.get("command"), valid))


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
