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
  Phaser; "don't use phaser" is not."""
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
  # Phaser run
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
  is not offered."""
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
  """Skipping picard routes to Phaser and does not end MR; skipping
  Phaser leaves picard to a capable client; skipping the only MR
  program a client can run skips MR, as skipping phaser did before."""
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


def test_experimental_phasing_skips_mr():
  """The USER_GUIDE example "Use experimental phasing, not molecular
  replacement" (use_experimental_phasing, Phaser and AutoBuild skipped):
  no MR program for an old or a capable client, and the same program.
  With picard preferred, or with MR-SAD, a capable client keeps picard."""
  advice = ("Use experimental phasing, not molecular replacement.\n"
            "Skip autobuild - I want to build the model manually.")
  cap = {"client_capabilities": ["voyager_mr"]}
  def prefs(**kw):
    return {"workflow_preferences": dict(
      {"use_experimental_phasing": True,
       "skip_programs": ["phenix.autobuild", PHASER]}, **kw)}
  commands = []
  for si in ({}, cap):
    state, valid = _run_pipeline(
      dict(si, raw_user_advice=advice), user_advice=advice,
      directives=prefs(), extra=("seq.fa",))
    assert_not_in(PHASER, valid, si)
    assert_not_in(PICARD, valid, si)
    assert_false((state.get("command") or "").startswith(
      ("phenix.phaser", "phenix.voyager.picard")), state.get("command"))
    commands.append((state.get("command") or "").split()[:1])
  assert_equal(commands[0], commands[1])
  for dirs in (prefs(prefer_programs=[PICARD]), prefs(use_mr_sad=True)):
    state, valid = _run_pipeline(cap, directives=dirs)
    assert_in(PICARD, valid, dirs)
  state, valid = _run_pipeline(dict(cap, explicit_program=PICARD),
                               directives=prefs())
  assert_in(PICARD, valid)


def test_phaser_skip_ends_mr():
  from agent.mr_routing import phaser_skip_ends_mr
  def info(skip, explicit=None, **wf):
    return {"explicit_program": explicit, "directives": {
      "workflow_preferences": dict({"skip_programs": skip}, **wf)}}
  assert_false(phaser_skip_ends_mr(None))
  assert_false(phaser_skip_ends_mr(info([PICARD],
                                        use_experimental_phasing=True)))
  assert_false(phaser_skip_ends_mr(info([PHASER])))
  assert_true(phaser_skip_ends_mr(info([PHASER, PICARD], PICARD)))
  assert_true(phaser_skip_ends_mr(info([PHASER],
                                       use_experimental_phasing=True)))
  assert_false(phaser_skip_ends_mr(info(
    [PHASER], use_experimental_phasing=True, use_mr_sad=True)))
  assert_false(phaser_skip_ends_mr(info(
    [PHASER], PICARD, use_experimental_phasing=True)))
  assert_false(phaser_skip_ends_mr(info(
    [PHASER], use_experimental_phasing=True, prefer_programs=[PICARD])))


def test_model_picard_leaves_out_is_a_known_limit():
  """Known limit (CHANGELOG): picard's model slot leaves out a refined,
  built or placed model.  With only such a model, MR-SAD runs Phaser
  for an old client and builds no MR command for a client that runs
  picard; asking for Phaser by name runs Phaser for that client too."""
  cap = {"client_capabilities": ["voyager_mr"]}
  mr_sad = {"workflow_preferences": {"use_mr_sad": True,
                                     "use_experimental_phasing": True}}
  models = ("refine_001_001.pdb",)
  state, valid = _run_pipeline({}, directives=mr_sad, models=models)
  assert_true(state["command"].startswith("phenix.phaser "),
              state.get("command"))
  state, valid = _run_pipeline(cap, directives=mr_sad, models=models)
  assert_false((state.get("command") or "").startswith(
    ("phenix.phaser", "phenix.voyager.picard")), state.get("command"))
  advice = "use phaser for molecular replacement"
  state, valid = _run_pipeline(
    dict(cap, raw_user_advice=advice), user_advice=advice,
    directives=mr_sad, models=models)
  assert_true(state["command"].startswith("phenix.phaser "),
              state.get("command"))
  assert_in("refine_001_001.pdb", state["command"])


def test_user_phaser_setting_ahead_of_a_plan_picard_setting():
  """A plan stage gives its strategy to every program of the stage, so
  to Phaser and to picard.  The user's Phaser setting replaces both:
  the picard command has the user's labels, as the Phaser command has
  for an old client.  A setting the user gave for picard itself stays,
  and plan settings the user did not give stay."""
  from knowledge.plan_schema import merge_directives
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  def plan():
    stage = {"obs_labels": "PLAN,SIGPLAN", "sg_alternative": "all"}
    return {"program_settings": {PHASER: dict(stage),
                                 PICARD: dict(stage)}}
  user = {"program_settings": {PHASER: {"obs_labels": "USER,SIGUSER"}}}
  merged, warnings = merge_directives(plan(), user)
  ps = merged["program_settings"]
  assert_equal(ps[PHASER]["obs_labels"], "USER,SIGUSER")
  assert_not_in("obs_labels", ps[PICARD])
  assert_equal(ps[PICARD]["sg_alternative"], "all")
  d = tempfile.mkdtemp()
  try:
    files = [_write(d, "beta_blip.mtz"), _write(d, "beta_processed.pdb")]
    for program, caps in ((PICARD, ["voyager_mr"]), (PHASER, [])):
      context = CommandContext(
        cycle_number=1, experiment_type="xray", resolution=3.0,
        categorized_files=_categorize_files(files), directives=merged,
        client_capabilities=caps, log=lambda msg: None)
      command = CommandBuilder().build(program, list(files), context)
      assert_in("USER,SIGUSER", command, (program, command))
      assert_not_in("PLAN,SIGPLAN", command, (program, command))
  finally:
    shutil.rmtree(d)
  # the user's own picard setting is kept, and so is the plan's when
  # the user gave no Phaser setting of that name
  user = {"program_settings": {
    PHASER: {"obs_labels": "USER,SIGUSER"},
    PICARD: {"obs_labels": "MINE,SIGMINE"}}}
  merged, warnings = merge_directives(plan(), user)
  assert_equal(merged["program_settings"][PICARD]["obs_labels"],
               "MINE,SIGMINE")
  user = {"program_settings": {PHASER: {"copies": 2}}}
  merged, warnings = merge_directives(plan(), user)
  assert_equal(merged["program_settings"][PICARD]["obs_labels"],
               "PLAN,SIGPLAN")
  # no plan settings for picard, or none from the user: nothing to do
  merged, warnings = merge_directives(
    {"program_settings": {PHASER: {"obs_labels": "PLAN,SIGPLAN"}}},
    {"program_settings": {PHASER: {"obs_labels": "USER,SIGUSER"}}})
  assert_not_in(PICARD, merged["program_settings"])


def test_picard_mr_advice_keyword():
  """"MR" in the advice counts for picard as it does for Phaser: "test
  MR" with a refined model and a search model runs MR, not refinement."""
  cap = {"client_capabilities": ["voyager_mr"]}
  dirs = {"stop_conditions": {"after_program": PHASER}}
  for si, expected in (({}, "phenix.phaser "),
                       (cap, "phenix.voyager.picard ")):
    state, valid = _run_pipeline(
      dict(si, raw_user_advice="test MR"), user_advice="test MR",
      directives=dirs, models=("refine_001_001.pdb", "beta_processed.pdb"))
    assert_true(state["command"].startswith(expected),
                (si, state.get("command")))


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
  observed data must never be passed as map coefficients.  After
  Phaser it still gets PHASER.1.mtz as before; after phenix.refine it
  gets the refinement map coefficients (it used to get the
  refinement's data copy, which AutoBuild cannot read as a map)."""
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
        # also when the LLM names the observed data as the map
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
  setting keeps Phaser."""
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


def test_labels_written_for_phaser_reach_picard():
  """A live run (2026-12-09) with "Use the data labels IOBS,SIGIOBS" in
  the advice: the directive extraction wrote the labels as "labels"
  under phenix.phaser.  "labels" is a name for picard's obs_labels
  (phaser_setting_aliases in programs.yaml): picard still runs and gets
  the labels.  The directives and the texts are those of that run."""
  raw = ("User instructions:\nSolve the structure by molecular "
         "replacement with the beta and blip models. Use the data labels "
         "IOBS,SIGIOBS.")
  rewritten = (
    "3. **Primary Goal**: Solve the structure by molecular replacement "
    "using two search models, beta (\u03b2-lactamase) and blip (BLIP, the "
    "\u03b2-lactamase inhibitor protein).\n"
    "   - Place both components of the complex, for example with "
    "phenix.phaser searching for beta and then blip.\n\n"
    "5. **Program Parameters**:\n   labels=IOBS,SIGIOBS\n")
  directives = {
    "program_settings": {"phenix.phaser": {"labels": "IOBS,SIGIOBS"}},
    "workflow_preferences": {"use_molecular_replacement": True},
    "constraints": [
      "Use data labels IOBS,SIGIOBS for the reflection data",
      "Use both the beta and blip models as search models in molecular "
      "replacement"]}
  cap = {"client_capabilities": ["voyager_mr"], "raw_user_advice": raw}
  state, valid = _run_pipeline(cap, user_advice=rewritten,
                               directives=directives)
  cmd = state["command"]
  assert_true(cmd.startswith("phenix.voyager.picard "), cmd)
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS", cmd)
  assert_in("beta_processed.pdb", cmd)
  assert_in("blip_processed.pdb", cmd)
  # a client that cannot run picard gets Phaser, as before
  state, valid = _run_pipeline({"raw_user_advice": raw},
                               user_advice=rewritten, directives=directives)
  assert_true(state["command"].startswith("phenix.phaser "),
              state["command"])
  assert_not_in("phasertng", state["command"])
  # the names
  assert_equal(mr_routing.picard_setting_name("labels"), "obs_labels")
  assert_equal(mr_routing.picard_setting_name("obs_labels"), "obs_labels")
  assert_equal(mr_routing.picard_setting_name("component_copies"),
               "component_copies")
  assert_false(mr_routing.phaser_requested({"directives": directives}))
  # with a setting picard does not take beside the labels: Phaser
  both = {"program_settings": {PHASER: {"labels": "I,SIGI",
                                        "component_copies": 2}}}
  assert_true(mr_routing.phaser_requested({"directives": both}))
  # the setting under picard's own name is kept ahead of the alias
  f = mr_routing.phaser_settings_for_picard
  assert_equal(f({"labels": "A,SIGA"}), {"obs_labels": "A,SIGA"})
  for settings in ({"labels": "A,SIGA", "obs_labels": "B,SIGB"},
                   {"obs_labels": "B,SIGB", "labels": "A,SIGA"}):
    assert_equal(f(settings), {"obs_labels": "B,SIGB"})
  assert_equal(f({"component_copies": 2, "nproc": 4}), {"nproc": 4})
  assert_equal(f(None), {})
  # labels written as a list are one argument; a value that is not
  # labels is left out (picard then chooses the array itself)
  assert_equal(f({"labels": ["IOBS", "SIGIOBS"]}),
               {"obs_labels": "IOBS,SIGIOBS"})
  assert_equal(f({"labels": " I,SIGI "}), {"obs_labels": "I,SIGI"})
  # one argument whatever the spacing; labels as iotbx writes them
  for value in ("IOBS, SIGIOBS", ["IOBS, SIGIOBS"], "IOBS SIGIOBS",
                ["IOBS ", " SIGIOBS"], "IOBS,\nSIGIOBS", ["IOBS", "", "SIGIOBS"]):
    assert_equal(f({"labels": value}), {"obs_labels": "IOBS,SIGIOBS"}, value)
  assert_equal(f({"labels": "I-obs(+),SIGI-obs(+),I-obs(-),SIGI-obs(-)"}),
               {"obs_labels": "I-obs(+),SIGI-obs(+),I-obs(-),SIGI-obs(-)"})
  assert_equal(f({"labels": "F_meas_au,F_meas_sigma_au"}),
               {"obs_labels": "F_meas_au,F_meas_sigma_au"})
  # anything that is not labels is left out: no second argument, no
  # quote reaches the command
  for bad in ([], ["I", 3], [["I", "SIGI"]], {"a": 1}, 7, None, "", "  ",
              ",", b"I,SIGI", "IOBS,SIGIOBS phaser.search_copies=2",
              "IOBS,'SIGIOBS", 'I"OBS', "I;rm", "labels=I", "I,SIGI\\"):
    assert_equal(f({"labels": bad}), {}, bad)
  # the YAML check knows the two fields
  from agent.yaml_tools import _validate_programs
  from knowledge.yaml_loader import get_program
  entry = get_program(PICARD)
  assert_equal(entry["phaser_setting_aliases"], {"labels": "obs_labels"})
  assert_equal(list(entry["label_settings"]), ["obs_labels"])
  for level, message in _validate_programs({PICARD: entry}):
    assert_not_in("phaser_setting_aliases", message)
    assert_not_in("label_settings", message)
  assert_equal(f({"labels": None, "obs_labels": "B,SIGB"}),
               {"obs_labels": "B,SIGB"})
  # also a value that is not a string: a user's null stays ahead of the
  # other name and of a plan's value
  assert_equal(f({"labels": "A,SIGA", "obs_labels": None}),
               {"obs_labels": None})
  assert_equal(f({"obs_labels": None, "nproc": None}),
               {"obs_labels": None, "nproc": None})
  from knowledge.plan_schema import merge_directives as _merge
  merged, warnings = _merge(
    {"program_settings": {PHASER: {"obs_labels": "PLAN,SIGPLAN"},
                          PICARD: {"obs_labels": "PLAN,SIGPLAN"}}},
    {"program_settings": {PHASER: {"obs_labels": None}}})
  state, valid = _run_pipeline(cap, directives=merged)
  assert_not_in("PLAN,SIGPLAN", state["command"])
  # a value under picard's own name is passed as it is, as before:
  # custom labels select their array
  for own in ("I[obs],SIGI[obs]", "I:1,SIGI:1", "I?,SIGI?", "FB,SIGFB"):
    assert_equal(f({"obs_labels": own}), {"obs_labels": own})
    assert_equal(f({"labels": "A,SIGA", "obs_labels": own}),
                 {"obs_labels": own})
    state, valid = _run_pipeline(cap, directives={"program_settings": {
      PHASER: {"obs_labels": own}}})
    assert_in("phasertng.labin.labels=%s " % own, state["command"] + " ")
  # and through directive validation, which moves a picard setting to
  # Phaser's
  from agent.directive_extractor import validate_directives
  d = validate_directives({"program_settings": {
    PICARD: {"obs_labels": "I[obs],SIGI[obs]"}}})
  state, valid = _run_pipeline(cap, directives=d)
  assert_in("phasertng.labin.labels=I[obs],SIGI[obs] ",
            state["command"] + " ")
  # brackets and colons under the other name too
  assert_equal(f({"labels": ["I[obs]", "SIGI[obs]"]}),
               {"obs_labels": "I[obs],SIGI[obs]"})
  assert_equal(f({"labels": "I:1, SIGI:1"}), {"obs_labels": "I:1,SIGI:1"})
  listed = {"program_settings": {PHASER: {"labels": ["IOBS", "SIGIOBS"]}}}
  state, valid = _run_pipeline(cap, directives=listed)
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS ", state["command"] + " ")
  assert_not_in("[", state["command"])
  spaced = {"program_settings": {PHASER: {"labels": "IOBS, SIGIOBS"}}}
  state, valid = _run_pipeline(cap, directives=spaced)
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS ", state["command"] + " ")
  assert_equal(state["command"].count("SIGIOBS"), 1)
  state, valid = _run_pipeline(cap, directives={"program_settings": {
    PHASER: {"labels": {"a": 1}}}})
  assert_true(state["command"].startswith("phenix.voyager.picard "),
              state["command"])
  assert_not_in("labin", state["command"])
  # the user's own picard setting is ahead of both
  state, valid = _run_pipeline(cap, directives={"program_settings": {
    PHASER: {"labels": "A,SIGA"}, PICARD: {"obs_labels": "C,SIGC"}}})
  assert_in("phasertng.labin.labels=C,SIGC", state["command"])
  assert_not_in("A,SIGA", state["command"])
  # a plan stage's labels for picard give way to the user's "labels"
  from knowledge.plan_schema import merge_directives
  merged, warnings = merge_directives(
    {"program_settings": {PHASER: {"obs_labels": "PLAN,SIGPLAN"},
                          PICARD: {"obs_labels": "PLAN,SIGPLAN"}}},
    directives)
  assert_equal(merged["program_settings"][PICARD]["obs_labels"],
               "IOBS,SIGIOBS")
  state, valid = _run_pipeline(cap, directives=merged)
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS", state["command"])
  assert_not_in("PLAN,SIGPLAN", state["command"])
  # also when the plan has labels for Phaser only
  merged, warnings = merge_directives(
    {"program_settings": {PHASER: {"obs_labels": "PLAN,SIGPLAN"}}},
    directives)
  state, valid = _run_pipeline(cap, directives=merged)
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS", state["command"])
  assert_not_in("PLAN,SIGPLAN", state["command"])
  # the plan's Phaser settings are merged as before
  assert_equal(merged["program_settings"][PHASER],
               {"obs_labels": "PLAN,SIGPLAN", "labels": "IOBS,SIGIOBS"})
  # a plan's picard setting of any name the user gave for Phaser is
  # removed, also one picard has no flag for (as before the alias)
  merged, warnings = merge_directives(
    {"program_settings": {PICARD: {"phasertng.threads.number": 2,
                                   "sg_alternative": "all"}}},
    {"program_settings": {PHASER: {"phasertng.threads.number": 8}}})
  assert_equal(merged["program_settings"][PICARD], {"sg_alternative": "all"})
  # no plan value for the labels: nothing is added for picard
  merged, warnings = merge_directives(
    {"program_settings": {PHASER: {"component_copies": 1}}}, directives)
  assert_not_in(PICARD, merged["program_settings"])


def test_after_program_satisfied_by_either_mr():
  """A directive "stop after MR" made for one MR program is satisfied by
  a successful run of the other (a session resumed with other routing)."""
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
  """Advice wordings: rejecting picard alone, preference and
  replacement, quotes and emphasis, longer and following negation, and
  negation of something else."""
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
  negated rejection is no rejection."""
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
  """Advice wordings: negated preference, choose/select, "can't",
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
  """Advice wordings: a negation governs only what follows it; "with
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
  """Advice wordings: negated "prefer X over Y"; skipping both MR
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


# A result line in the format picard prints, a line for a pose picard
# rejected, and the client's summary line.
_PICARD_LOG = (
  "LOOP INFO tfz=3.2 llg=40\n"
  "    Best Solution:  R-factor = 41.83/47.74 LLG = 612 dmin =  3.00 "
  "poses =  2 sg = P3221          tncs = 1:(---None,---None,---None) "
  "twin = N 0000000051-xref 1480155706-xref\n"
  "PICARD SELECTED SOLUTION: zscore=12.50 poses=2 space_group=P3221 "
  "model=picard_2.1.pdb\n")


def test_picard_log_metrics():
  """The metrics read from a picard log: the selected solution's z-score
  as tfz, picard's own LLG and R-factor under their own names (not the
  Phaser "llg"), and the space group."""
  from knowledge.metric_patterns import extract_metrics_for_program
  m = extract_metrics_for_program(_PICARD_LOG, PICARD)
  assert_equal(m.get("tfz"), 12.5)
  assert_equal(m.get("picard_llg"), 612.0)
  assert_equal(m.get("picard_r_factor"), 41.83)
  assert_equal(m.get("space_group"), "P3221")
  assert_not_in("llg", m)
  # a picard with no selected solution reports no tfz
  m = extract_metrics_for_program("LOOP INFO tfz=3.2 llg=40\n", PICARD)
  assert_not_in("tfz", m)


def test_structure_model_takes_picard_result():
  """The structure model takes the MR result (z-score, space group) from
  a picard cycle of the history, as it does from a Phaser cycle."""
  from agent import thinking_agent as ta
  if ta.StructureModel is None or ta.ValidationHistory is None:
    return
  for program, expected in ((PICARD, 12.5), (PHASER, 9.0),
                            ("phenix.xtriage", None)):
    history = [{"cycle_number": 1, "program": program,
                "analysis": {"tfz": 12.5 if program == PICARD else 9.0,
                             "space_group": "P 32 2 1"}}]
    sm, vh = ta._update_structure_model(
      {"cycle_number": 2, "history": history}, None, {}, "phenix.refine",
      {})
    assert_true(sm is not None)
    assert_equal(sm.data_characteristics.get("mr_tfz"), expected)


def test_fallback_passes_client_capabilities():
  """The fallback node gives the command builder the client's
  capabilities: a client that merges sequence files gets the plain-named
  files of this case added to the one chosen, any other client only the
  one chosen."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  d = tempfile.mkdtemp()
  try:
    files = [_write(d, n) for n in (
      "beta_blip.mtz", "beta_processed.pdb", "blip_processed.pdb",
      "a.seq", "b.seq", "chain C.seq", "zz y.seq")]
    for capabilities, n_seq in (
        (["voyager_mr", "merge_sequence_files"], 2), ([], 0)):
      state = {
        "log_text": "", "available_files": files, "guidelines": "",
        "user_advice": "", "session_resolution": 3.0,
        "history": [{"cycle_number": 1, "program": "phenix.xtriage",
                     "command": "phenix.xtriage beta_blip.mtz",
                     "result": "SUCCESS: done"}],
        "session_info": {"experiment_type": "xray",
                         "client_protocol_version": 10,
                         "client_capabilities": capabilities},
        "abort_on_red_flags": False, "abort_on_warnings": False,
        "cycle_number": 2, "directives": {}, "bad_inject_params": {}}
      state = gn.fallback(gn.perceive(state))
      command = state.get("command") or ""
      assert_true(command.startswith("phenix.predict_and_build "), command)
      assert_equal(len([w for w in ("a.seq", "b.seq")
                        if w in command]), n_seq, command)
      # the file chosen first is passed as before, whatever its name; an
      # added file whose path is not plain is left out and named in the
      # warnings (one of the two here is the file chosen first)
      odd = [n for n in ("chain C.seq", "zz y.seq") if n in command]
      assert_equal(len(odd), 1, command)
      warnings = [w for w in state.get("warnings") or []
                  if " is not given to phenix.predict_and_build" in w]
      assert_equal(len(warnings), 1 if n_seq == 2 else 0, warnings)
      if warnings:
        assert_false(warnings[0].startswith(odd[0]), warnings)
  finally:
    shutil.rmtree(d)
    gn.set_rules_only_mode(saved)


def test_pipeline_names_sequence_files_left_out():
  """A sequence file whose path a command line does not carry whole is
  left out of the list, and the response's warnings name it."""
  info = {"client_capabilities": ["voyager_mr", "merge_sequence_files"]}
  state, valid = _run_pipeline(
    info, extra=("a.seq", "chain B.seq", "c+d.fa"))
  command = state["command"]
  assert_true(command.startswith("phenix.predict_and_build "), command)
  assert_in("a.seq", command)
  assert_not_in("chain", command)
  warnings = state.get("warnings") or []
  assert_equal(len(warnings), 2)
  for name in ("chain B.seq", "c+d.fa"):
    assert_true([w for w in warnings if w.startswith(
      name + " is not given to phenix.predict_and_build")], warnings)
  state, valid = _run_pipeline(info, extra=("a.seq", "b.seq"))
  assert_in("b.seq", state["command"])
  assert_false(state.get("warnings"))


def test_pipeline_old_client_advice_read_as_before():
  """A client without the voyager_mr capability: advice naming an MR
  result, or picard, chooses the programs it chose before picard (the
  placement probe for plain model names, never picard)."""
  for advice in ("Refine the molecular replacement solution",
                 "Refine the Voyager MR solution"):
    for directives in ({"constraints": [advice]}, {}):
      state, valid = _run_pipeline(
        {}, user_advice=advice, directives=directives,
        models=("beta.pdb", "blip.pdb"))
      assert_not_in(PICARD, valid, advice)
      assert_true(state["command"].startswith("phenix.model_vs_data "),
                  (advice, state.get("command"), valid))
  # picard is not an MR word for this client: refinement, as before
  state, valid = _run_pipeline(
    {}, user_advice="Run picard, then refine the placed model",
    models=("beta.pdb", "blip.pdb"))
  assert_not_in(PICARD, valid)
  assert_true(state["command"].startswith("phenix.refine "),
              state.get("command"))
  from agent import placement_checker as pc
  assert_false(pc.reads_picard_advice(None))
  assert_false(pc.reads_picard_advice({"client_capabilities": []}))
  assert_true(pc.reads_picard_advice(CAPABLE))
  assert_equal(pc.mr_program_words(False), ())
  assert_equal(pc.remove_existing_mr_results(
    "Refine the Phaser solution", False), "refine the phaser solution")
  assert_true(pc.constraints_ask_for_mr(["Run picard, then refine"]))
  assert_false(pc.constraints_ask_for_mr(["Run picard, then refine"], False))
  assert_true(pc.constraints_ask_for_mr(
    ["Refine the molecular replacement solution"], False))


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


def _picard_session(d, command_data="native.mtz", better_model=None,
                    program=PICARD, data_key="", scanned=False):
  """A session with native.mtz locked for its R-free flags, then one
  cycle of program whose outputs are picard_1.1.pdb and picard_1_data.mtz
  (after the model better_model with a low R-free, if given; with
  scanned, that model is also among the cycle's output files, as when
  the client lists every file of the folder).  The command names
  command_data, after data_key if given."""
  from agent.session import AgentSession
  os.makedirs(os.path.join(d, "sub"))
  paths = dict((n, _write(d, n)) for n in [
    "native.mtz", "alternate.mtz", "new_native.mtz", "beta.pdb",
    "picard_1.1.pdb", "picard_1_data.mtz",
    os.path.join("sub", "native.mtz")] + (
      [better_model] if better_model else []))
  session = AgentSession(session_dir=d)
  session.data["original_files"] = [paths["native.mtz"], paths["beta.pdb"]]
  session.best_files.evaluate_file(
    paths["native.mtz"], cycle=0, metrics={"has_rfree_flags": True},
    stage="original_data_mtz")
  session.set_rfree_mtz(paths["native.mtz"], 0)
  if better_model:
    session.best_files.evaluate_file(
      paths[better_model], cycle=0, metrics={"r_free": 0.20},
      stage="refined")
  session.start_cycle(1)
  session.record_decision(
    1, program=program, command="%s %s%s %s" % (
      program, data_key, paths[command_data], paths["beta.pdb"]))
  session.record_result(1, "SUCCESS: done", output_files=[
    paths["picard_1.1.pdb"], paths["picard_1_data.mtz"]] + (
      [paths[better_model]] if scanned else []))
  return session, paths


def test_rewritten_data_replaces_the_data_chosen_before():
  """picard writes the data in the space group it chose.  When its model
  becomes the model in use, the next step must get that data file, not
  the one chosen (and locked for its R-free flags) before, which is in
  another space group than the model."""
  from agent.best_files_tracker import BestFilesTracker, replaces_input_data
  from agent.session import AgentSession
  assert_true(replaces_input_data("/x/picard_2_data.mtz"),
              "picard's data copy is marked in programs.yaml")
  assert_true(replaces_input_data("PICARD_12_DATA.MTZ"), "any case")
  assert_true(replaces_input_data("picard_2_data.mtz", program=PICARD))
  assert_false(replaces_input_data("picard_2_data.mtz", program=PHASER),
               "only among the outputs of the program that writes it")
  for name in ("native.mtz", "refine_001_data.mtz", "picard_2.1.pdb",
               "picard_data.mtz"):
    assert_false(replaces_input_data(name), name)
  from agent.best_files_tracker import rewritten_data_of_model
  for model, expected in (("/w/picard_2.1.pdb", True),
                          ("/w/PICARD_2.3.PDB", True),
                          ("/w/picard_1.1.pdb", False),
                          ("/w/picard_20.1.pdb", False),
                          ("/v/picard_2.1.pdb", False),
                          ("/w/refine_001.pdb", False)):
    assert_equal(rewritten_data_of_model(
      "/w/picard_2_data.mtz", model, PICARD), expected, model)
  assert_false(rewritten_data_of_model(
    "/w/picard_2_data.mtz", "/w/picard_2.1.pdb", PHASER))
  assert_false(rewritten_data_of_model(
    "/w/new_1.mtz", "/w/any.pdb", "p", programs={"p": {"outputs": {"files": [
      {"pattern": "new_*.mtz", "replaces_input_data": True}]}}}),
    "no model_pattern: not known")
  rules = {"p": {"outputs": {"files": [
    {"pattern": "new_*.mtz", "replaces_input_data": True},
    {"pattern": "other_*.mtz"}]}}}
  assert_true(replaces_input_data("new_1.mtz", programs=rules))
  assert_false(replaces_input_data("other_1.mtz", programs=rules))
  assert_false(replaces_input_data("new_1.mtz", programs={}), "no rule")

  # the name alone changes nothing in the tracker: locked data stay
  tracker = BestFilesTracker()
  tracker.evaluate_file("/w/native.mtz", cycle=0,
                        metrics={"has_rfree_flags": True}, stage="data_mtz")
  assert_false(tracker.evaluate_file("/w/picard_2_data.mtz", cycle=2,
                                     metrics={}, stage="data_mtz"))
  assert_equal(tracker.best["data_mtz"].path, "/w/native.mtz")
  # adopt_rewritten_data replaces them, keeping the R-free record if told
  assert_true(tracker.adopt_rewritten_data("/w/picard_2_data.mtz", 2, True))
  assert_equal(tracker.best["data_mtz"].path, "/w/picard_2_data.mtz")
  assert_true(tracker.best["data_mtz"].metrics.get("has_rfree_flags"))
  assert_false(tracker.adopt_rewritten_data("/w/picard_2_data.mtz", 2, True),
               "the same file again changes nothing")
  assert_true(tracker.adopt_rewritten_data("/w/picard_3_data.mtz", 3))
  assert_not_in("has_rfree_flags", tracker.best["data_mtz"].metrics)
  # (the data file that refinement writes later does not undo it)
  tracker.evaluate_file("/w/refine_001_data.mtz", cycle=4,
                        metrics={"has_rfree_flags": True},
                        stage="original_data_mtz")
  assert_equal(tracker.best["data_mtz"].path, "/w/picard_3_data.mtz")

  # (the tracker leaves out files under a temporary folder, where these
  # test files are: that rule is switched off for the session cases)
  from agent import session as session_module
  session_tracker = session_module.BestFilesTracker
  saved = session_tracker._is_intermediate_file
  session_tracker._is_intermediate_file = lambda self, path: False
  try:
    # a recorded picard cycle: model, data and R-free lock go together
    d = tempfile.mkdtemp()
    try:
      session, p = _picard_session(d)
      assert_equal(session.best_files.best["model"].path,
                   p["picard_1.1.pdb"])
      best = session.get_best_files_dict()
      assert_equal(best.get("model"), p["picard_1.1.pdb"])
      assert_equal(best.get("data_mtz"), p["picard_1_data.mtz"])
      assert_equal(session.get_rfree_mtz(), p["picard_1_data.mtz"])
      assert_true(session.best_files.best["data_mtz"].metrics.get(
        "has_rfree_flags"), "the R-free record of native.mtz is kept")
      cycle = session.data["cycles"][-1]
      assert_in("same data and flags", cycle.get("rfree_mtz_note", ""))
      assert_in("data_mtz", cycle.get("best_file_updates", []))
      assert_equal(cycle.get("rfree_mtz_replaced"), p["native.mtz"])
      # saved, loaded and rebuilt: the best data are found again, and
      # the lock and the cycle's record of its move are as saved
      session.save()
      again = AgentSession(session_dir=d)
      again._rebuild_best_files_from_cycles()
      assert_equal(again.get_best_files_dict().get("data_mtz"),
                   p["picard_1_data.mtz"])
      assert_equal(again.get_rfree_mtz(), p["picard_1_data.mtz"])
      # removing the picard cycle puts the lock back on the file it
      # replaced, with the best files
      from agent.session_tools import remove_last_cycles
      assert_equal(again.data["cycles"][-1].get("rfree_mtz_replaced"),
                   p["native.mtz"])
      # a second picard cycle, whose listed files include the first
      # cycle's (the client lists every file of the folder): each model
      # stays with the data written with it
      for name in ("picard_2.1.pdb", "picard_2_data.mtz"):
        p[name] = _write(d, name)
      again.start_cycle(2)
      again.record_decision(2, program=PICARD, command="%s %s %s" % (
        PICARD, p["picard_1_data.mtz"], p["beta.pdb"]))
      again.record_result(2, "SUCCESS: done", output_files=[
        p["picard_2.1.pdb"], p["picard_2_data.mtz"],
        p["picard_1.1.pdb"], p["picard_1_data.mtz"]])

      def tag(path):
        return os.path.basename(path).replace(".", "_").split("_")[1]

      def pair(a_session):
        best = a_session.get_best_files_dict()
        return (tag(best["model"]), tag(best["data_mtz"]),
                tag(a_session.get_rfree_mtz()))
      first = pair(again)
      assert_equal(len(set(first)), 1, str(first))
      # saved, loaded and rebuilt: the same pair, and each cycle still
      # records the file its lock move replaced
      replaced = [c.get("rfree_mtz_replaced") for c in again.data["cycles"]]
      again.save()
      third = AgentSession(session_dir=d)
      third._rebuild_best_files_from_cycles()
      assert_equal(pair(third), first)
      assert_equal([c.get("rfree_mtz_replaced")
                    for c in third.data["cycles"]], replaced)
      # removing both picard cycles puts the lock back on native.mtz
      data, removed = remove_last_cycles(third.data, 2)
      assert_equal(removed, 2)
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)
    # three picard cycles, the second of which lists only the first
    # cycle's files (it keeps that pair and moves no lock): a session
    # loaded and rebuilt has the lock and the lock moves of the live one,
    # and removing the cycles puts the lock back on native.mtz
    d = tempfile.mkdtemp()
    try:
      session, p = _picard_session(d)
      for name in ("picard_3.1.pdb", "picard_3_data.mtz"):
        p[name] = _write(d, name)
      first = [p["picard_1.1.pdb"], p["picard_1_data.mtz"]]
      for number, listed in ((2, first), (3, [
          p["picard_3.1.pdb"], p["picard_3_data.mtz"]] + first)):
        session.start_cycle(number)
        session.record_decision(number, program=PICARD, command="%s %s %s"
                                % (PICARD, p["picard_1_data.mtz"],
                                   p["beta.pdb"]))
        session.record_result(number, "SUCCESS: done", output_files=listed)

      def moves(a_session):
        return [c.get("rfree_mtz_replaced") for c in a_session.data["cycles"]]
      live = (session.get_best_files_dict().get("model"),
              session.get_best_files_dict().get("data_mtz"),
              session.get_rfree_mtz(), moves(session))
      assert_equal(live, (p["picard_3.1.pdb"], p["picard_3_data.mtz"],
                          p["picard_3_data.mtz"],
                          [p["native.mtz"], None, p["picard_1_data.mtz"]]))
      session.save()
      loaded = AgentSession(session_dir=d)
      loaded._rebuild_best_files_from_cycles()
      assert_equal((loaded.get_best_files_dict().get("model"),
                    loaded.get_best_files_dict().get("data_mtz"),
                    loaded.get_rfree_mtz(), moves(loaded)), live)
      # (an earlier cycle saved without its result is no interrupted
      # run to recover: only the last cycle can be one)
      loaded.data["cycles"][1]["result"] = ""
      loaded.save()
      loaded = AgentSession(session_dir=d)
      loaded._rebuild_best_files_from_cycles()
      assert_equal((loaded.get_best_files_dict().get("model"),
                    loaded.get_best_files_dict().get("data_mtz"),
                    loaded.get_rfree_mtz(), moves(loaded)), live)
      data, removed = remove_last_cycles(loaded.data, 3)
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)

    # a run interrupted after picard wrote its files and before the
    # result was recorded: the cycle is saved without a result, and a
    # rebuild that finds its files makes the lock move that was never
    # made (once: a second rebuild changes nothing)
    d = tempfile.mkdtemp()
    try:
      session, p = _picard_session(d)
      cycle = session.data["cycles"][-1]
      session.data["rfree_mtz"] = p["native.mtz"]
      cycle["result"] = ""
      del cycle["rfree_mtz_locked"], cycle["rfree_mtz_replaced"]
      session.save()
      for attempt in (1, 2):
        again = AgentSession(session_dir=d)
        again._rebuild_best_files_from_cycles()
        assert_equal(again.get_best_files_dict().get("data_mtz"),
                     p["picard_1_data.mtz"])
        assert_equal(again.get_rfree_mtz(), p["picard_1_data.mtz"])
        assert_equal(again.data["cycles"][-1].get("rfree_mtz_replaced"),
                     p["native.mtz"])
        again.save()
    finally:
      shutil.rmtree(d)

    # a search model named like picard's model plus other text
    # (picard_1.1_processed.pdb), listed before picard's own files as
    # the client's folder scan may list it: it is not the cycle's model,
    # and picard's model and data stay together, also after a rebuild
    d = tempfile.mkdtemp()
    try:
      session, p = _picard_session(d)
      for name in ("picard_1.1_processed.pdb", "picard_2.1.pdb",
                   "picard_2_data.mtz"):
        p[name] = _write(d, name)
      session.start_cycle(2)
      session.record_decision(2, program=PICARD, command="%s %s %s" % (
        PICARD, p["picard_1_data.mtz"], p["picard_1.1_processed.pdb"]))
      session.record_result(2, "SUCCESS: done", output_files=[
        p["picard_1.1_processed.pdb"], p["picard_2.1.pdb"],
        p["picard_2_data.mtz"]])
      for a_session in (session, None):
        if a_session is None:
          session.save()
          a_session = AgentSession(session_dir=d)
          a_session._rebuild_best_files_from_cycles()
        best = a_session.get_best_files_dict()
        assert_equal((best.get("model"), best.get("data_mtz"),
                      a_session.get_rfree_mtz()),
                     (p["picard_2.1.pdb"], p["picard_2_data.mtz"],
                      p["picard_2_data.mtz"]))
    finally:
      shutil.rmtree(d)

    # removing the one picard cycle of a live session
    d = tempfile.mkdtemp()
    try:
      session, p = _picard_session(d)
      assert_equal(session.get_rfree_mtz(), p["picard_1_data.mtz"])
      data, removed = remove_last_cycles(session.data, 1)
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)

    # the command may name the data as the value of an argument
    d = tempfile.mkdtemp()
    try:
      session, p = _picard_session(d, data_key="xray_data.file_name=")
      assert_equal(session.get_rfree_mtz(), p["picard_1_data.mtz"])
      assert_true(session.best_files.best["data_mtz"].metrics.get(
        "has_rfree_flags"))
      assert_in("same data and flags",
                session.data["cycles"][-1].get("rfree_mtz_note", ""))
    finally:
      shutil.rmtree(d)

    # nothing changes when picard's model is not the model in use (another
    # model, or a model of the same name in another folder), or when a
    # file with picard's name is among the outputs of another program
    # (the earlier model may be among the files listed for the cycle,
    # and may be named like a picard model: it was not chosen in this
    # cycle)
    for kw in (dict(better_model="refine_001.pdb"),
               dict(better_model="refine_001.pdb", scanned=True),
               dict(better_model="picard_0.1.pdb", scanned=True),
               dict(better_model=os.path.join("sub", "picard_1.1.pdb")),
               dict(program="phenix.xtriage")):
      d = tempfile.mkdtemp()
      try:
        session, p = _picard_session(d, **kw)
        assert_equal(session.get_best_files_dict().get("data_mtz"),
                     p["native.mtz"], str(kw))
        assert_equal(session.get_rfree_mtz(), p["native.mtz"], str(kw))
        assert_true("rfree_mtz_note" not in session.data["cycles"][-1],
                    str(kw))
      finally:
        shutil.rmtree(d)

    # picard run on other data than the locked file (another file, a file
    # whose name ends with the locked file's name, a file of the same name
    # in another folder): its model still goes with its own data, and the
    # note does not claim the same flags
    for command_data in ("alternate.mtz", "new_native.mtz",
                         os.path.join("sub", "native.mtz")):
      d = tempfile.mkdtemp()
      try:
        session, p = _picard_session(d, command_data=command_data)
        assert_equal(session.get_best_files_dict().get("data_mtz"),
                     p["picard_1_data.mtz"], command_data)
        assert_equal(session.get_rfree_mtz(), p["picard_1_data.mtz"])
        assert_not_in("has_rfree_flags",
                      session.best_files.best["data_mtz"].metrics)
        note = session.data["cycles"][-1].get("rfree_mtz_note", "")
        assert_in("not to native.mtz", note)
        assert_not_in("same data and flags", note)
      finally:
        shutil.rmtree(d)
  finally:
    session_tracker._is_intermediate_file = saved


def test_single_quotes_around_a_program_name():
  """'Phaser' in single quotes is read as Phaser in double quotes or in
  none; an apostrophe inside a word is not a quote."""
  from agent.mr_routing import advice_choice
  plain = "Use Phaser; picard failed before"
  assert_equal(advice_choice(plain), PHASER)
  for advice in ("Use 'Phaser'; picard failed before",
                 'Use "Phaser"; picard failed before',
                 u"Use \u2018Phaser\u2019; picard failed before",
                 "Use 'phenix.phaser'; picard failed before"):
    assert_equal(advice_choice(advice), PHASER, advice)
  for advice, same_as in (
      ("don't use 'phaser'", "do not use phaser"),
      ("I can't use 'picard'", "I can not use picard"),
      ("the model's chains; use 'picard'", "the models chains; use picard")):
    assert_equal(advice_choice(advice), advice_choice(same_as), advice)
  assert_equal(advice_choice("don't use 'phaser'"), PICARD)


def test_quoted_names_in_a_rejection_of_both():
  """A rejection of both MR programs with their names in quotes gives
  the two skip directives, as without the quotes."""
  from agent.directive_extractor import extract_directives_simple

  def skipped(advice):
    d = extract_directives_simple(advice)
    return sorted((d.get("workflow_preferences") or {}).get(
      "skip_programs") or [])
  both = sorted([PHASER, PICARD])
  assert_equal(skipped("Do not use picard or phaser"), both)
  for advice in ("Do not use 'picard' or 'phaser'",
                 'Do not use "picard" or "phaser"',
                 u"Do not use \u2018picard\u2019 or \u2018phaser\u2019",
                 "Don't use `picard` or `phaser`"):
    assert_equal(skipped(advice), both, advice)
  assert_equal(skipped("Don't run 'Phaser'"), [PHASER])
  # a negated rejection stays one with quotes or emphasis marks
  for advice in ("Do not skip 'Phaser'", "Do not 'skip' 'phaser'",
                 "Do not **skip** autobuild", "Never *avoid* validation",
                 "Do not `skip` map sharpening"):
    assert_equal(skipped(advice), [], advice)


def test_model_named_after_picard_is_not_placed():
  """Only picard's model as the client names it (picard_<cycle>.<n>.pdb)
  is MR output: a search model with picard in its name is categorized as
  the same name without it, and an old client still gets Phaser."""
  from agent.workflow_state import (
    _categorize_files, _categorize_files_hardcoded)
  from agent.best_files_tracker import is_picard_model_name as _is_picard_model_name
  assert_true(_is_picard_model_name("picard_3.1.pdb"))
  assert_true(_is_picard_model_name("picard_12.1.pdb"))
  for name in ("picard_search_processed.pdb", "picard_search.v1.pdb",
               "picard_search_processed.v1.pdb", "picard_.1.pdb",
               "picard_1.1_processed.pdb", "picard_1x.1.pdb"):
    assert_false(_is_picard_model_name(name), name)
  # (every reader of file names uses the one test)
  import agent.session as session_module
  for name in ("session.py", "session_tools.py", "template_builder.py",
               "rules_selector.py", "graph_nodes.py", "workflow_state.py",
               "best_files_tracker.py"):
    with open(os.path.join(os.path.dirname(session_module.__file__), name),
              encoding="utf-8") as f:
      source = f.read()
    for quote in ("'", '"'):
      assert_not_in("%spicard%s in basename" % (quote, quote), source, name)
      assert_not_in("%spicard%s in current_best" % (quote, quote), source,
                    name)
  d = tempfile.mkdtemp()
  try:
    output = _write(d, "picard_3.1.pdb")
    for stem in ("search_processed.pdb", "search_processed.v1.pdb",
                 "1.1_processed.pdb"):
      named = _write(d, "picard_" + stem)
      plain = _write(d, "blip_" + stem)
      for categorize in (_categorize_files, _categorize_files_hardcoded):
        files = categorize([named, plain, output])
        assert_in(output, files.get("phaser_output", []),
                  categorize.__name__)
        assert_not_in(named, files.get("phaser_output", []),
                      "%s %s" % (categorize.__name__, stem))
        for category, listed in files.items():
          assert_equal(named in listed, plain in listed,
                       "%s %s %s" % (categorize.__name__, category, stem))
  finally:
    shutil.rmtree(d)


def test_picard_model_is_mr_output_for_each_reader():
  """picard's model and a run of picard are read as MR output by the
  readers of file and program names that knew only Phaser's; a search
  model named after picard is not."""
  from agent.best_files_tracker import BestFilesTracker
  from agent.template_builder import TemplateBuilder
  from agent.session import AgentSession
  import agent.session_tools as session_tools
  model, other = "picard_2.1.pdb", "picard_1.1_processed.pdb"
  tracker = BestFilesTracker()
  assert_equal(tracker._classify_stage("/w/" + model, "model"),
               "phaser_output", "tracker stage of picard's model")
  assert_true(tracker._classify_stage("/w/" + other, "model")
              != "phaser_output", "tracker stage of a search model")
  builder = TemplateBuilder()
  assert_equal(builder._get_file_stage("/w/" + model), "phaser_output",
               "template builder stage of picard's model")
  assert_equal(builder._get_file_stage("/w/blip.pdb"), "pdb",
               "template builder stage of a plain model")
  # (the same name without "picard" scores lower by the MR term)
  assert_true(builder._score_file("/w/" + model, [], [])
              > builder._score_file("/w/blip99_2.1.pdb", [], []) + 20,
              "picard's model has the score of an MR solution")
  assert_true(builder._score_file("/w/picard_search.pdb", [], [])
              < builder._score_file("/w/blip99_search.pdb", [], []) + 20,
              "a search model named after picard has no such score")
  assert_equal(session_tools._program_to_stage(PICARD), "phaser_output",
               "session_tools stage of a picard run")
  d = tempfile.mkdtemp()
  try:
    session = AgentSession(session_dir=d)
    assert_equal(session._infer_stage_from_program(PICARD), "phaser_output",
                 "session stage of a picard run")
    described = session._describe_output_file(model, PICARD)
    assert_equal((described or {}).get("description"),
                 "Molecular replacement solution", described)
    described = session._describe_output_file("picard_search.pdb", PICARD)
    assert_true((described or {}).get("description")
                != "Molecular replacement solution", described)
  finally:
    shutil.rmtree(d)


def test_program_named_in_a_path_is_not_a_run_of_it():
  """A done flag of picard is set by a run of picard, not by a command
  that names a file in a folder called after picard; and such a folder
  does not hide a Phaser run."""
  from agent.workflow_state import _set_done_flags, _program_identity

  def flags(program, command):
    info = {}
    _set_done_flags(info, (program + " " + command).lower(), "SUCCESS",
                    identity=_program_identity(program, command))
    return sorted(k for k in info if "picard" in k or "phaser" in k)
  picard = ["picard_count", "picard_done"]
  phaser = ["phaser_count", "phaser_done"]
  assert_equal(flags(PICARD, "phenix.voyager.picard d.mtz m.pdb"), picard)
  assert_equal(flags("", "phenix.voyager.picard d.mtz m.pdb"), picard)
  assert_equal(flags("", "/a/bin/phenix.voyager.picard d.mtz m.pdb"), picard)
  assert_equal(flags(PICARD, "phenix.voyager.picard d.mtz PHASER.1.pdb"),
               picard, "a Phaser file named by picard")
  for program in ("phenix.xtriage", "phenix.refine"):
    assert_equal(flags(program, "%s /w/sub_02_voyager.picard/data.mtz "
                       "/w/sub_02_voyager.picard/picard_2.1.pdb" % program),
                 [], program)
  assert_equal(flags("", "/w/voyager.picard/bin/phenix.xtriage d.mtz"), [])
  assert_equal(flags(PHASER, "phenix.phaser /w/sub_02_voyager.picard/d.mtz "
                     "m.pdb"), phaser, "Phaser run in picard's folder")
  assert_equal(_program_identity("Phenix.Refine", "/a b/x.py 1"),
               "phenix.refine a", "the file name of the first word")
  assert_equal(_program_identity(None, ""), "")


def test_mr_sad_autosol_after_picard_and_confirmed_placement():
  """With MR-SAD requested and the model placed by picard and confirmed
  as placed, phenix.autosol is offered in the experimental_phasing step,
  as it is after Phaser.  It is not offered without the request, before
  an MR run, or after an AutoSol attempt."""
  from agent.workflow_engine import WorkflowEngine
  engine = WorkflowEngine()
  files = {
    "data_mtz": ["observed.mtz"], "original_data_mtz": ["observed.mtz"],
    "model": ["picard_2.1.pdb"], "phaser_output": ["picard_2.1.pdb"],
    "sequence": ["target.seq"]}
  # history flag of the MR run, requested, confirmed, attempted, expected
  cases = [
    ("picard_done", True, True, False, True),
    ("picard_done", True, False, False, True),
    ("phaser_done", True, True, False, True),
    ("picard_done", False, True, False, False),
    (None, True, True, False, False),
    ("picard_done", True, True, True, False),
  ]
  for flag, requested, confirmed, attempted, expected in cases:
    history = {"xtriage_done": True, "has_anomalous": True,
               "autosol_attempted": attempted}
    if flag:
      history[flag] = True
    result = engine.get_workflow_state(
      "xray", files, history,
      directives={"workflow_preferences": {"use_mr_sad": requested}},
      session_info={"model_is_placed": confirmed}, files_local=False)
    programs = result["valid_programs"]
    assert_equal("phenix.autosol" in programs, expected,
                 "case %s: valid programs %s, state %s" % (
                   (flag, requested, confirmed, attempted), programs,
                   result["state"]))
    if confirmed:
      assert_not_in("phenix.phaser", programs)
      assert_not_in("phenix.voyager.picard", programs)


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
