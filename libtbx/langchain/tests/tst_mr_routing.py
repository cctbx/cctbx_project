"""
Tests for molecular-replacement routing: Voyager picard or Phaser.

Covers agent/mr_routing.py, its use in graph_nodes.py (PERCEIVE and BUILD),
the client_capabilities contract field (protocol 11), the picard entry in
programs.yaml, the mr_done context key, picard history flags and the
picard output file category.

The pipeline tests run perceive -> plan -> build in rules-only mode on
dummy files, so they need no LLM and no data.

Run with: libtbx.python tests/tst_mr_routing.py
"""

import contextlib
import json
import io
import os
import shlex
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import assert_equal
from tests.tst_utils import assert_true
from tests.tst_utils import assert_false
from tests.tst_utils import assert_in
from tests.tst_utils import assert_not_in
from tests.tst_utils import run_tests_with_fail_fast

from agent import mr_routing
from tests.mr_fixtures import ATOMS, write_file, plain_tmpdir
from agent.mr_routing import PICARD, PHASER
from agent.contract import CURRENT_PROTOCOL_VERSION

CAPABLE = {"client_capabilities": ["voyager_mr"]}


# =========================================================================
# mr_routing unit tests
# =========================================================================

def test_old_client_keeps_phaser():
  """No capability: picard is removed and nothing takes its place (the
  programs offered are those offered before picard)."""
  for info in ({}, {"client_capabilities": []}, None,
               {"client_capabilities": None}):
    progs, note = mr_routing.gate_mr_programs(
      ["phenix.xtriage", PICARD, "STOP"], info)
    assert_equal(progs, ["phenix.xtriage", "STOP"])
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
    dict(CAPABLE, directives={"workflow_preferences": {
      "prefer_programs": [PHASER]}}),
    dict(CAPABLE, directives={"workflow_preferences": {
      "skip_programs": [PICARD]}}),
  ]
  for info in cases:
    assert_equal(mr_routing.mr_program(info), PHASER, str(info))
    progs, note = mr_routing.gate_mr_programs([PICARD], info)
    assert_equal(progs, [PHASER])
    assert_true("Phaser asked for" in note, note)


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
    assert_equal(progs, [])
    assert_true("routing is off" in note, note)
    progs, note = mr_routing.gate_mr_programs([PHASER, PICARD], CAPABLE)
    assert_equal(progs, [PHASER])
    # a missing key also means off
    mr_routing._program_entry = lambda name: dict(
      (k, v) for k, v in saved(name).items() if k != "routing_enabled")
    assert_false(mr_routing.routing_enabled())
  finally:
    mr_routing._program_entry = saved
  assert_true(mr_routing.routing_enabled())


def test_gui_picard_folder_is_found_again():
  """A restarted session finds picard's outputs in the folder the GUI
  made for the step, sub_NN_voyager.picard (the program name with its
  dot), when the stored paths no longer exist."""
  from agent.session import AgentSession
  d = plain_tmpdir()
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
  # anything that is not a list of names is no capability (a dict
  # would become the list of its keys)
  for odd in ({"voyager_mr": False}, "voyager_mr", 7, True):
    st = build_session_state({"client_capabilities": odd})
    assert_not_in("client_capabilities", st, str(odd))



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
  # (in the form the picard before and after the Voyager changes takes)
  assert_in("phasertng.macxref.protocol=off", cmd)
  assert_not_in("macrocycle", cmd)
  # Phaser is unchanged: first model only
  cmd = r.build_command(PHASER, {"data_mtz": "data.mtz",
                                 "model": ["beta.pdb", "blip.pdb"]}, {})
  assert_equal(cmd, "phenix.phaser data.mtz beta.pdb phaser.mode=MR_AUTO")


_PLAIN_FILES = ("beta_blip.mtz", "beta.pdb", "blip.pdb", "beta.seq",
                "blip.seq")


def _build_plain_named(program, llm_files, names=_PLAIN_FILES,
                       best_files=None, directives=None):
  """Build a command as in live run 3 (2026-12-06): models named plainly
  (beta.pdb, blip.pdb), so they are only in the "model" category, and
  the LLM naming one model or none.  names: the files present;
  best_files: {category: file name}."""
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  d = plain_tmpdir()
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
      llm_strategy=None, recovery_strategies=None,
      directives=directives or {}, log=lambda m: None, files_local=True)
    cmd = CommandBuilder().build(program, files, ctx)
    return " ".join(os.path.basename(w)
                    for w in shlex.split(cmd or ""))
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
  d = plain_tmpdir()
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

_ATOMS = ATOMS
_write = write_file


@contextlib.contextmanager
def _relative_folder():
  """For a fixture whose files the agent must read whole from a command
  (it leaves a path with a space or a "+" out of a file list): work in a
  new temporary folder and give "" as the fixture's folder, so that the
  files have relative paths, whatever the temporary folder's own name.
  The working folder is put back and the folder removed at the end."""
  top = plain_tmpdir()
  saved = os.getcwd()
  os.chdir(top)
  try:
    yield ""
  finally:
    os.chdir(saved)
    shutil.rmtree(top)


def _run_pipeline(session_info, user_advice="", history=None, extra=(),
                  directives=None,
                  models=("beta_processed.pdb", "blip_processed.pdb"),
                  subfolder=None, xtriage=True, write_data=None):
  """One PERCEIVE -> PLAN -> BUILD pass.  The files are in a folder
  with a plain path, or in its folder subfolder.  A successful xtriage
  run comes first in the history unless xtriage is False.  write_data,
  if given, writes the data file (called with its path)."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  d = plain_tmpdir()
  try:
    where = d
    if subfolder:
      where = os.path.join(d, subfolder)
      os.mkdir(where)
    files = [_write(where, n) for n in
             ("beta_blip.mtz",) + tuple(models) + tuple(extra)]
    if write_data:
      write_data(files[0])
    if history is None:
      history = []
    if xtriage:
      history = [{"cycle_number": 1, "program": "phenix.xtriage",
                  "command": "phenix.xtriage beta_blip.mtz",
                  "result": "SUCCESS: done"}] + list(history)
    si = dict({"experiment_type": "xray", "client_protocol_version": CURRENT_PROTOCOL_VERSION},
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
  state, valid = _run_pipeline(
    {"client_capabilities": ["voyager_mr"]},
    directives={"workflow_preferences": {"prefer_programs": [PHASER]}})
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


def test_autobuild_explanation_after_either_mr():
  """The reason given for AutoBuild not being offered ("requires a
  phased MTZ ... run phenix.phaser or phenix.autosol first") is not
  given once MR has run, with Phaser or with picard."""
  from agent.workflow_engine import WorkflowEngine
  engine = WorkflowEngine()
  phrase = "requires a phased MTZ"
  text = engine.explain_unavailable_program("xray", "phenix.autobuild", {})
  assert_in(phrase, text or "")
  for done in ("phaser_done", "picard_done", "mr_done"):
    text = engine.explain_unavailable_program(
      "xray", "phenix.autobuild", {done: True})
    assert_not_in(phrase, text or "", done)
    # and Phaser is reported as done, also when only its own flag is set
    # (build_context sets it for a Phaser the user skips)
    text = engine.explain_unavailable_program(
      "xray", "phenix.phaser", {done: True})
    assert_in("already completed", text or "", done)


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
  Phaser skips MR for every client, as before picard, unless picard is
  preferred or is the explicit program."""
  cap = {"client_capabilities": ["voyager_mr"]}
  skip_picard = {"workflow_preferences": {"skip_programs": [PICARD]}}
  for si in (cap, {}):
    state, valid = _run_pipeline(si, directives=skip_picard)
    assert_in(PHASER, valid)
    assert_true(state["command"].startswith("phenix.phaser "),
                state.get("command"))
  skip_phaser = {"workflow_preferences": {"skip_programs": [PHASER]}}
  for si in (cap, {}):
    state, valid = _run_pipeline(si, directives=skip_phaser)
    assert_not_in(PHASER, valid)
    assert_not_in(PICARD, valid)
  state, valid = _run_pipeline(dict(cap, explicit_program=PICARD),
                               directives=skip_phaser)
  assert_in(PICARD, valid)
  state, valid = _run_pipeline(cap, directives={"workflow_preferences": {
    "skip_programs": [PHASER], "prefer_programs": [PICARD]}})
  assert_in(PICARD, valid)
  assert_not_in(PHASER, valid)
  both = {"workflow_preferences": {"skip_programs": [PHASER, PICARD]}}
  for si in (cap, {}, dict(cap, explicit_program=PICARD)):
    state, valid = _run_pipeline(si, directives=both)
    assert_not_in(PHASER, valid)
    assert_not_in(PICARD, valid)


def test_experimental_phasing_skips_mr():
  """The USER_GUIDE example "Use experimental phasing, not molecular
  replacement" (use_experimental_phasing, Phaser and AutoBuild skipped):
  no MR program for an old or a capable client, and the same program;
  the same with MR-SAD.  With picard preferred or as the explicit
  program, a capable client keeps picard."""
  advice = ("Use experimental phasing, not molecular replacement.\n"
            "Skip autobuild - I want to build the model manually.")
  cap = {"client_capabilities": ["voyager_mr"]}
  def prefs(**kw):
    return {"workflow_preferences": dict(
      {"use_experimental_phasing": True,
       "skip_programs": ["phenix.autobuild", PHASER]}, **kw)}
  for dirs in (prefs(), prefs(use_mr_sad=True)):
    commands = []
    for si in ({}, cap):
      state, valid = _run_pipeline(
        si, user_advice=advice, directives=dirs, extra=("seq.fa",))
      assert_not_in(PHASER, valid, si)
      assert_not_in(PICARD, valid, si)
      assert_false((state.get("command") or "").startswith(
        ("phenix.phaser", "phenix.voyager.picard")), state.get("command"))
      commands.append((state.get("command") or "").split()[:1])
    assert_equal(commands[0], commands[1])
  state, valid = _run_pipeline(cap,
                               directives=prefs(prefer_programs=[PICARD]))
  assert_in(PICARD, valid)
  state, valid = _run_pipeline(dict(cap, explicit_program=PICARD),
                               directives=prefs())
  assert_in(PICARD, valid)


def test_phaser_skip_ends_mr():
  from agent.mr_routing import phaser_skip_ends_mr
  def info(skip, explicit=None, **wf):
    return {"explicit_program": explicit, "directives": {
      "workflow_preferences": dict({"skip_programs": skip}, **wf)}}
  assert_false(phaser_skip_ends_mr(None))
  assert_false(phaser_skip_ends_mr(info([])))
  assert_false(phaser_skip_ends_mr(info([PICARD])))
  assert_true(phaser_skip_ends_mr(info([PHASER])))
  assert_true(phaser_skip_ends_mr(info([PHASER], PHASER)))
  assert_true(phaser_skip_ends_mr(info(
    [PHASER], use_experimental_phasing=True, use_mr_sad=True)))
  assert_true(phaser_skip_ends_mr(info([PHASER, PICARD], PICARD)))
  assert_true(phaser_skip_ends_mr(info(
    [PHASER, PICARD], prefer_programs=[PICARD])))
  assert_false(phaser_skip_ends_mr(info([PHASER], PICARD)))
  assert_false(phaser_skip_ends_mr(info([PHASER],
                                        prefer_programs=[PICARD])))
  # (both names in prefer_programs, a plan's MR stage, are no choice)
  assert_true(phaser_skip_ends_mr(info(
    [PHASER], prefer_programs=[PHASER, PICARD])))


def test_mr_sad_with_a_refined_model_and_phaser_asked_for():
  """MR-SAD with only a refined model: Phaser for an old client, and
  for a client that runs picard when Phaser is the explicit program
  (picard's model slot leaves out a refined model: CHANGELOG, limits)."""
  cap = {"client_capabilities": ["voyager_mr"]}
  mr_sad = {"workflow_preferences": {"use_mr_sad": True,
                                     "use_experimental_phasing": True}}
  models = ("refine_001_001.pdb",)
  for si in ({}, dict(cap, explicit_program=PHASER)):
    state, valid = _run_pipeline(si, directives=mr_sad, models=models)
    assert_true(state["command"].startswith("phenix.phaser "),
                state.get("command"))
    assert_in("refine_001_001.pdb", state["command"])


def test_picard_has_no_settings_of_its_own_in_directives():
  """Settings in directives are given for Phaser; picard takes those it
  can.  Settings under picard's own name are dropped when directives
  are validated (as on master, where picard was no program), are not
  written from a plan stage's strategy, are not read by the command
  builder and bring no program into the workflow."""
  from agent.directive_extractor import validate_directives
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  from knowledge.plan_schema import StageDef, StructurePlan
  # validation
  logged = []
  d = validate_directives(
    {"program_settings": {PICARD: {"obs_labels": "MINE,SIGMINE"},
                          PHASER: {"obs_labels": "USER,SIGUSER"}}},
    log=logged.append)
  assert_equal(d, {"program_settings": {
    PHASER: {"obs_labels": "USER,SIGUSER"}}})
  assert_true(any("Ignoring settings for %s" % PICARD in line
                  for line in logged), logged)
  for name in (PICARD, "picard", "voyager.picard"):
    for settings in ({"nproc": 8}, {"resolution": 2.5},
                     {"phasertng.threads.number": 2}):
      assert_equal(validate_directives(
        {"program_settings": {name: dict(settings)}}), {}, (name, settings))
  # the program name stays valid everywhere else
  d = validate_directives({
    "program_settings": {PICARD: {"nproc": 8}},
    "workflow_preferences": {"prefer_programs": [PICARD]}})
  assert_equal(d, {"workflow_preferences": {"prefer_programs": [PICARD]}})
  # a plan stage's strategy is written for Phaser, not for picard
  for stage_directives in ({}, {"program_settings": {
      PICARD: {"nproc": 2}, PHASER: {"nproc": 4}}}):
    plan = StructurePlan(stages=[StageDef(
      "molecular_replacement", programs=[PHASER, PICARD],
      strategy={"obs_labels": "PLAN,SIGPLAN"},
      directives=stage_directives)])
    ps = plan.to_directives()["program_settings"]
    assert_equal(sorted(ps), [PHASER])
    assert_equal(ps[PHASER]["obs_labels"], "PLAN,SIGPLAN")
  plan = StructurePlan(stages=[StageDef(
    "molecular_replacement", programs=[PICARD],
    strategy={"obs_labels": "PLAN,SIGPLAN"})])
  assert_not_in("program_settings", plan.to_directives())
  # the builder reads Phaser's settings for picard, and none under
  # picard's name
  d = plain_tmpdir()
  try:
    files = [_write(d, "beta_blip.mtz"), _write(d, "beta_processed.pdb")]

    def command_for(program, settings, caps):
      context = CommandContext(
        cycle_number=1, experiment_type="xray", resolution=3.0,
        categorized_files=_categorize_files(files),
        directives={"program_settings": settings},
        client_capabilities=caps, log=lambda msg: None)
      return CommandBuilder().build(program, list(files), context)
    both = {PICARD: {"obs_labels": "MINE,SIGMINE"},
            PHASER: {"obs_labels": "USER,SIGUSER"}}
    for program, caps in ((PICARD, ["voyager_mr"]), (PHASER, [])):
      command = command_for(program, both, caps)
      assert_in("USER,SIGUSER", command, (program, command))
      assert_not_in("MINE,SIGMINE", command, (program, command))
    command = command_for(
      PICARD, {PICARD: {"obs_labels": "MINE,SIGMINE"}}, ["voyager_mr"])
    assert_true(command.startswith("phenix.voyager.picard "), command)
    assert_not_in("labin", command)
  finally:
    shutil.rmtree(d)
  # settings under picard's name that reach the workflow unvalidated
  # bring no MR program back after MR is done: a client without the
  # capability goes on to refinement, as on master
  hist = [{"cycle_number": 2, "program": PHASER,
           "command": "phenix.phaser beta_blip.mtz beta_processed.pdb",
           "result": "SUCCESS: done"}]
  unvalidated = {"program_settings": {PICARD: {"obs_labels": "FP,SIGFP"}}}
  for si in ({}, CAPABLE):
    state, valid = _run_pipeline(
      si, user_advice="use Phaser", history=hist, extra=("PHASER.1.pdb",),
      directives=unvalidated)
    assert_not_in(PICARD, valid, si)
    assert_not_in(PHASER, valid, si)
    assert_true(state["command"].startswith("phenix.refine "),
                (si, state.get("command")))
  # before MR they change nothing either
  for si, expected in (({}, "phenix.phaser "),
                       (CAPABLE, "phenix.voyager.picard ")):
    state, valid = _run_pipeline(si, directives=unvalidated)
    assert_true(state["command"].startswith(expected),
                (si, state.get("command")))
    assert_not_in("FP,SIGFP", state["command"])


def test_picard_mr_advice_keyword():
  """"MR" in the advice counts for picard as it does for Phaser: "test
  MR" with a refined model and a search model runs MR, not refinement.
  So do the other MR words of the advice; with none of them the
  refinement goes on."""
  cap = {"client_capabilities": ["voyager_mr"]}
  dirs = {"stop_conditions": {"after_program": PHASER}}
  for si, expected in (({}, "phenix.phaser "),
                       (cap, "phenix.voyager.picard ")):
    state, valid = _run_pipeline(
      si, user_advice="test MR",
      directives=dirs, models=("refine_001_001.pdb", "beta_processed.pdb"))
    assert_true(state["command"].startswith(expected),
                (si, state.get("command")))
  for advice, expected in (
      ("run molecular replacement", "phenix.voyager.picard "),
      ("try this search model", "phenix.voyager.picard "),
      ("continue", "phenix.refine ")):
    state, valid = _run_pipeline(
      cap, user_advice=advice,
      directives=dirs, models=("refine_001_001.pdb", "beta_processed.pdb"))
    assert_equal(valid, [PICARD, "phenix.refine"], advice)
    assert_true(state["command"].startswith(expected),
                (advice, state.get("command")))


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
  """BUILD gives no command for an intent naming picard (resumed plan,
  LLM) for an old client, for which picard is no program, as before
  picard.  For a capable client it maps Phaser to picard where picard
  is offered; where only Phaser is, Phaser runs as chosen; where
  neither is, no command."""
  from agent import graph_nodes as gn
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in ("beta_blip.mtz", "beta_processed.pdb")]
    def state_for(si, program, valid):
      return {"intent": {"program": program, "strategy": {}, "files": {}},
              "available_files": files, "history": [],
              "session_info": dict(si, experiment_type="xray"),
              "user_advice": "", "directives": {},
              "workflow_state": {"valid_programs": valid},
              "session_resolution": 3.0, "debug_log": []}
    for valid in ([PHASER, PICARD], [PICARD], None):
      built = gn.build(state_for({}, PICARD, valid))
      assert_equal(built["command"], "", valid)
      assert_in("cannot run for this client", built["validation_error"])
    built = gn.build(state_for(CAPABLE, PHASER, [PHASER, PICARD]))
    assert_true(built["command"].startswith(PICARD + " "), built["command"])
    assert_true(any("MR routing" in l for l in built["debug_log"]))
    built = gn.build(state_for(CAPABLE, PHASER, [PHASER]))
    assert_true(built["command"].startswith(PHASER + " "), built["command"])
    assert_true(any("runs as chosen" in l for l in built["debug_log"]))
    built = gn.build(state_for(CAPABLE, PHASER, ["phenix.refine"]))
    assert_equal(built["command"], "")
    assert_in("is not offered", built["validation_error"])
  finally:
    shutil.rmtree(d)


def test_a_skipped_mr_program_is_not_brought_back():
  """A client without the capability that names picard and skips Phaser
  gets no MR, as before picard (picard was no program then): the
  routing does not put the skipped Phaser in picard's place, in the
  list of valid programs or when the command is built."""
  from agent import graph_nodes as gn
  skip = {"workflow_preferences": {"skip_programs": [PHASER]}}
  info = {"directives": skip}
  assert_true(mr_routing.skipped(PHASER, info))
  assert_false(mr_routing.skipped(PICARD, info))
  assert_false(mr_routing.skipped(PHASER, {}))
  assert_false(mr_routing.skipped(PHASER, None))
  programs, note = mr_routing.gate_mr_programs(
    [PICARD, "phenix.refine"], info)
  assert_equal(programs, ["phenix.refine"])
  # (without the capability picard is only removed, skipped or not)
  programs, note = mr_routing.gate_mr_programs(
    [PICARD, "phenix.refine"], {})
  assert_equal(programs, ["phenix.refine"])
  # a capable client: the kept program, skipped, is not put in place
  both = dict(CAPABLE, directives={"workflow_preferences": {
    "skip_programs": [PICARD, PHASER]}})
  assert_equal(mr_routing.mr_program(both), PICARD)
  programs, note = mr_routing.gate_mr_programs(
    [PHASER, "phenix.refine"], both)
  assert_equal(programs, ["phenix.refine"])
  assert_in("is skipped", note)
  # a client without the capability, after a successful Phaser, with
  # picard named (explicit, or the plan's lead program): refinement,
  # as before picard; Phaser is not run again
  hist = [{"cycle_number": 2, "program": PHASER,
           "command": "phenix.phaser beta_blip.mtz beta_processed.pdb",
           "result": "SUCCESS: done"}]
  for si in ({"explicit_program": PICARD},
             {"plan_current_unrun_lead_program": PICARD}):
    for advice in ("Solve by MR", "use Phaser"):
      state, valid = _run_pipeline(si, user_advice=advice, history=hist,
                                   extra=("PHASER.1.pdb",))
      assert_not_in(PICARD, valid, (si, advice))
      assert_true(state["command"].startswith("phenix.refine "),
                  (si, advice, state.get("command")))
  # an LLM's picard choice with a strategy of its own: for a capable
  # client the strategy is not passed on to the program run in picard's
  # place; for any other it is kept, as for any program not offered
  from agent import graph_nodes as gn
  class llm(object):
    def invoke(self, messages):
      return json.dumps({
        "program": PICARD, "reasoning": "MR",
        "files": {"model": "blip_processed.pdb"},
        "strategy": {"obs_labels": "NO_SUCH,SIG_NO_SUCH",
                     "component_copies": 3}})
  saved = gn.get_planning_llm, gn.set_rules_only_mode, gn.USE_RULES_SELECTOR
  gn.get_planning_llm = lambda provider=None: (llm(), None)
  gn.set_rules_only_mode = lambda value: None
  gn.USE_RULES_SELECTOR = False
  try:
    state, valid = _run_pipeline({"explicit_program": PICARD},
                                 user_advice="Solve by MR", history=hist,
                                 extra=("PHASER.1.pdb",))
    assert_equal(state["intent"].get("files"),
                 {"model": "blip_processed.pdb"})
    state, valid = _run_pipeline(dict(CAPABLE, explicit_program=PICARD),
                                 user_advice="Solve by MR", history=hist,
                                 extra=("PHASER.1.pdb",))
    after_mr = state["command"]
    assert_equal(state["intent"].get("files"), {})
    # before MR, Phaser in picard's place keeps them, as before picard
    state, valid = _run_pipeline({"explicit_program": PICARD},
                                 user_advice="Solve by MR")
    before_mr = state["command"]
    # no routing (it raises): Phaser is offered and built, not picard
    routing = gn._mr_routing()
    saved_gates = routing.gate_mr_programs, routing.gate_program
    def broken(*args, **kwds):
      raise RuntimeError("no routing")
    routing.gate_mr_programs = routing.gate_program = broken
    try:
      state, valid = _run_pipeline({"explicit_program": PICARD},
                                   user_advice="Solve by MR")
      # and BUILD alone, given picard
      built = gn.build(dict(
        state, command="", debug_log=[],
        intent={"program": PICARD, "strategy": {}, "files": {}}))
    finally:
      routing.gate_mr_programs, routing.gate_program = saved_gates
    assert_true(built["intent"]["program"] == PHASER, built["intent"])
    assert_true(any("MR routing skipped" in l for l in state["debug_log"]))
    assert_not_in(PICARD, valid)
    assert_true(state["command"].startswith("phenix.phaser "),
                state["command"])
  finally:
    gn.get_planning_llm, gn.set_rules_only_mode, gn.USE_RULES_SELECTOR = saved
  assert_true(after_mr.startswith("phenix.refine "), after_mr)
  assert_not_in("NO_SUCH", after_mr)
  assert_not_in("blip_processed", after_mr)
  assert_true(before_mr.startswith("phenix.phaser "), before_mr)
  assert_in("blip_processed.pdb", before_mr)
  assert_not_in("beta_processed.pdb", before_mr)
  assert_in("obs_labels=NO_SUCH,SIG_NO_SUCH", before_mr)
  assert_in("phaser.search_copies=3", before_mr)
  state, valid = _run_pipeline({"explicit_program": PICARD}, directives=skip)
  assert_not_in(PHASER, valid)
  assert_not_in(PICARD, valid)
  assert_false((state.get("command") or "").startswith("phenix.phaser"),
               state.get("command"))
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in ("beta_blip.mtz", "beta_processed.pdb")]
    state = {"intent": {"program": PICARD, "strategy": {}, "files": {}},
             "available_files": files, "history": [],
             "session_info": {"experiment_type": "xray"},
             "user_advice": "", "directives": skip,
             "workflow_state": {"valid_programs": [PICARD]},
             "session_resolution": 3.0, "debug_log": []}
    state = gn.build(state)
    assert_equal(state["command"], "")
    assert_in("cannot run for this client", state["validation_error"])
    # a capable client that skips picard and names it: STOP
    state = {"intent": {"program": PHASER, "strategy": {}, "files": {}},
             "available_files": files, "history": [],
             "session_info": dict(CAPABLE, experiment_type="xray",
                                  explicit_program=PICARD),
             "user_advice": "", "directives": {"workflow_preferences": {
               "skip_programs": [PICARD]}},
             "workflow_state": {"valid_programs": [PICARD]},
             "session_resolution": 3.0, "debug_log": []}
    state = gn.build(state)
    assert_equal(state["command"], "STOP")
    assert_true(any("is skipped" in l for l in state["debug_log"]))
    # MR done, an old client naming picard: no command, whether or not
    # Phaser is offered (picard is no program for it)
    for valid_programs, built in ((["phenix.refine"], False),
                                  ([PHASER, "phenix.refine"], False)):
      state = {"intent": {"program": PICARD, "strategy": {}, "files": {}},
               "available_files": files, "history": [],
               "session_info": {"experiment_type": "xray"},
               "user_advice": "", "directives": {},
               "workflow_state": {"valid_programs": valid_programs,
                                  "context": {"phaser_done": True}},
               "session_resolution": 3.0, "debug_log": []}
      state = gn.build(state)
      assert_equal(state["command"].startswith("phenix.phaser "), built,
                   state["command"])
      if not built:
        assert_equal(state["command"], "")
        assert_in("cannot run for this client", state["validation_error"])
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
      d = plain_tmpdir()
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
        # A map file the LLM names under a name of no map category: a
        # client that does not run picard gets it, as before; a client
        # that does, does not.
        named = _write(d, "experimental.mtz")
        for capabilities, passed in (([], True), (["voyager_mr"], False)):
          st = dict(state)
          st["available_files"] = files + [named]
          st["session_info"] = dict(state["session_info"],
                                    client_capabilities=capabilities)
          st = gn.perceive(st)
          st["debug_log"] = []
          st["intent"] = {"program": "phenix.autobuild", "strategy": {},
                          "files": {"map_coeffs": named}}
          st["workflow_state"] = dict(st["workflow_state"],
                                      valid_programs=["phenix.autobuild"])
          st = gn.build(st)
          cmd = st.get("command") or ""
          assert_true(cmd.startswith("phenix.autobuild "), cmd)
          assert_equal(("map_file=%s" % named) in cmd.split(), passed,
                       (prog, capabilities, cmd))
      finally:
        shutil.rmtree(d)
  finally:
    gn.set_rules_only_mode(saved)


def test_autobuild_map_file_without_picard():
  """For a client that does not run picard, too, AutoBuild after Phaser
  and phenix.refine gets the refinement's map coefficients as map_file,
  and none when there are none (it used to get the refinement's copy of
  the data, which AutoBuild cannot read as a map)."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  try:
    for outs, expect_map in (
        (("refine_003_001.pdb", "refine_003_001_data.mtz"), None),
        (("refine_003_001.pdb", "refine_003_001.mtz",
          "refine_003_001_data.mtz"), "refine_003_001.mtz"),
        (("PHASER.1.mtz",), "PHASER.1.mtz")):
      d = plain_tmpdir()
      try:
        files = [_write(d, n) for n in
                 ("beta_blip.mtz", "PHASER.1.pdb", "seq.fa") + outs]
        hist = [{"cycle_number": 2, "program": PHASER,
                 "command": "phenix.phaser beta_blip.mtz beta.pdb",
                 "result": "SUCCESS: done"}]
        state = {"log_text": "", "history": hist, "available_files": files,
                 "guidelines": "", "user_advice": "",
                 "session_resolution": 3.0,
                 "session_info": {"experiment_type": "xray"},
                 "abort_on_red_flags": False, "abort_on_warnings": False,
                 "cycle_number": 3, "directives": {},
                 "bad_inject_params": {}}
        state = gn.perceive(state)
        state["debug_log"] = []
        state["intent"] = {"program": "phenix.autobuild", "strategy": {},
                           "files": {}}
        state["workflow_state"] = dict(state["workflow_state"],
                                       valid_programs=["phenix.autobuild"])
        cmd = gn.build(state).get("command") or ""
        assert_true(cmd.startswith("phenix.autobuild "), cmd)
        maps = [w for w in cmd.split() if w.startswith("map_file=")]
        if expect_map:
          assert_equal(maps, ["map_file=%s" % os.path.join(d, expect_map)],
                       cmd)
        else:
          assert_equal(maps, [], cmd)
      finally:
        shutil.rmtree(d)
  finally:
    gn.set_rules_only_mode(saved)


def test_autobuild_map_named_from_the_original_data():
  """A refinement's copy of its data (category original_data_mtz) that
  the LLM names as AutoBuild's map: a client that does not run picard
  gets it as map_file, as before; a client that runs picard does not.
  With no file named and only observed data present, neither client
  gets a map_file."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in (
      "beta_blip.mtz", "beta_processed.pdb", "seq.fa", "picard_2.1.pdb",
      "refine_003_001.pdb", "refine_003_001_data.mtz")]
    named = files[-1]
    for capabilities, mr, passed in (([], PHASER, True),
                                     (["voyager_mr"], PICARD, False)):
      hist = [{"cycle_number": 2, "program": mr,
               "command": "%s beta_blip.mtz beta_processed.pdb" % mr,
               "result": "SUCCESS: done"},
              {"cycle_number": 3, "program": "phenix.refine",
               "command": "phenix.refine picard_2.1.pdb beta_blip.mtz",
               "result": "SUCCESS: done"}]
      state = {"log_text": "", "history": hist, "available_files": files,
               "guidelines": "", "user_advice": "",
               "session_resolution": 3.0,
               "session_info": {"experiment_type": "xray",
                                "client_capabilities": capabilities},
               "abort_on_red_flags": False, "abort_on_warnings": False,
               "cycle_number": 4, "directives": {},
               "bad_inject_params": {}}
      state = gn.perceive(state)
      categories = state["workflow_state"]["categorized_files"]
      assert_in(named, categories["original_data_mtz"])
      for category in ("map_coeffs_mtz", "phased_data_mtz"):
        assert_equal(categories.get(category) or [], [], category)
      for hint in ({}, {"map_coeffs": named}):
        st = dict(state)
        st["debug_log"] = []
        st["intent"] = {"program": "phenix.autobuild", "strategy": {},
                        "files": dict(hint)}
        st["workflow_state"] = dict(state["workflow_state"],
                                    valid_programs=["phenix.autobuild"])
        st = gn.build(st)
        cmd = st.get("command") or ""
        case = "%s %s: %s" % (capabilities, sorted(hint), cmd)
        assert_true(cmd.startswith("phenix.autobuild "), case)
        if hint and passed:
          assert_in("map_file=%s" % named, shlex.split(cmd), case)
        else:
          assert_not_in("map_file=", cmd, case)
  finally:
    shutil.rmtree(d)
    gn.set_rules_only_mode(saved)


def test_autobuild_best_map_fallback():
  """AutoBuild's map when no file is in a map category and the client
  supplies a best map_coeffs file (PERCEIVE, BUILD, VALIDATE).  A
  refinement's copy of its data (category original_data_mtz) is not
  passed as map_file to a client that runs picard, under any name of
  that file (its path through "./", its absolute path, a path through
  a link to its folder, its bare name); a client that does not run
  picard gets it as given, as before.  A best file that is in no
  category is still the fallback for a client that runs picard, also
  one in another folder that has the name of the copy."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  listed = ("denmod_map_coeffs", "predict_build_map_coeffs",
            "refine_map_coeffs", "map_coeffs_mtz", "phased_data_mtz")
  name = "refine_003_001_data.mtz"
  try:
    with _relative_folder() as top:
      d = os.path.join(top, "run")
      for folder in (d, "elsewhere"):
        os.makedirs(folder)
      files = [_write(d, n) for n in (
        "beta_blip.mtz", "beta_processed.pdb", "seq.fa", "picard_2.1.pdb",
        "refine_003_001.pdb", name, "other.mtz")]
      copy, other = files[-2:]
      # a file of the copy's name in another folder, in no category
      twin = _write("elsewhere", name)
      # names of the copy: (the bare name is compared by name)
      aliases = [copy, os.path.join(".", copy), os.path.abspath(copy), name]
      try:
        os.symlink(d, "link")
        aliases.append(os.path.join("link", name))
      except (OSError, NotImplementedError, AttributeError):
        pass
      cases = [(best, False) for best in aliases]
      # in no category: used (other.mtz is taken out of the categories)
      cases += [(other, True), (twin, True), (os.path.abspath(twin), True)]
      for best, to_capable in cases:
        for capabilities, mr, passed in (
            (["voyager_mr"], PICARD, to_capable), ([], PHASER, True)):
          hist = [{"cycle_number": 2, "program": mr,
                   "command": "%s beta_blip.mtz beta_processed.pdb" % mr,
                   "result": "SUCCESS: done"},
                  {"cycle_number": 3, "program": "phenix.refine",
                   "command": "phenix.refine picard_2.1.pdb beta_blip.mtz",
                   "result": "SUCCESS: done"}]
          state = {
            "log_text": "", "history": hist, "available_files": files,
            "guidelines": "", "user_advice": "",
            "session_resolution": 3.0,
            "session_info": {"experiment_type": "xray",
                             "client_protocol_version": CURRENT_PROTOCOL_VERSION,
                             "client_capabilities": capabilities,
                             "best_files": {"map_coeffs": best}},
            "abort_on_red_flags": False, "abort_on_warnings": False,
            "cycle_number": 4, "directives": {}, "bad_inject_params": {}}
          state = gn.perceive(state)
          categories = state["workflow_state"]["categorized_files"]
          assert_in(copy, categories["original_data_mtz"])
          for category in listed:
            assert_equal(categories.get(category) or [], [], category)
          if best == other:
            # (PERCEIVE puts every .mtz file it is given in a category)
            categories = dict(
              (k, [f for f in v if f != best] if isinstance(v, list)
               else v) for k, v in categories.items())
          if to_capable:
            assert_equal([k for k, v in categories.items()
                          if isinstance(v, list) and best in v], [])
          state["intent"] = {"program": "phenix.autobuild",
                             "strategy": {}, "files": {}}
          state["workflow_state"] = dict(
            state["workflow_state"], categorized_files=categories,
            valid_programs=["phenix.autobuild"])
          state = gn.validate(gn.build(state))
          cmd = state.get("command") or ""
          case = "%s %s: %s" % (capabilities, best, cmd)
          assert_true(cmd.startswith("phenix.autobuild "), case)
          assert_equal(state.get("validation_error"), None, case)
          if passed:
            assert_in("map_file=%s" % best, shlex.split(cmd), case)
          else:
            assert_not_in("map_file=", cmd, case)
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
  assert_equal(mr_routing.program_flags(PICARD),
               set(ProgramRegistry().get_strategy_flags(PICARD)))
  assert_equal(mr_routing.program_flags(PICARD), set(["obs_labels", "nproc"]))


def test_labels_written_for_phaser_reach_picard():
  """A live run (2026-12-09) with "Use the data labels IOBS,SIGIOBS" in
  the advice: the directive extraction wrote the labels as "labels"
  under phenix.phaser.  "labels" is a name for picard's obs_labels
  (phaser_setting_aliases in programs.yaml): picard still runs and gets
  the labels.  The directives and the texts are those of that run."""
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
  cap = {"client_capabilities": ["voyager_mr"]}
  state, valid = _run_pipeline(cap, user_advice=rewritten,
                               directives=directives)
  cmd = state["command"]
  assert_true(cmd.startswith("phenix.voyager.picard "), cmd)
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS", cmd)
  assert_in("beta_processed.pdb", cmd)
  assert_in("blip_processed.pdb", cmd)
  # a client that cannot run picard gets Phaser, as before
  state, valid = _run_pipeline({}, user_advice=rewritten,
                               directives=directives)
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
  assert_equal(entry["default_settings_for_phaser"], ["copies"])
  assert_equal(list(entry["label_settings"]), ["obs_labels"])
  for level, message in _validate_programs({PICARD: entry}):
    assert_not_in("phaser_setting_aliases", message)
    assert_not_in("label_settings", message)
    assert_not_in("default_settings_for_phaser", message)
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
    {"program_settings": {PHASER: {"obs_labels": "PLAN,SIGPLAN"}}},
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
  # a plan stage's labels and the user's of the same name: the user's
  from knowledge.plan_schema import merge_directives
  merged, warnings = merge_directives(
    {"program_settings": {PHASER: {"obs_labels": "PLAN,SIGPLAN"}}},
    {"program_settings": {PHASER: {"obs_labels": "IOBS,SIGIOBS"}}})
  assert_not_in(PICARD, merged["program_settings"])
  state, valid = _run_pipeline(cap, directives=merged)
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS", state["command"])
  assert_not_in("PLAN,SIGPLAN", state["command"])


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


def test_skip_extraction_names():
  """The rule-based extraction reads advice as before picard: it puts
  picard in no skip list, and its skip of Phaser is a skip of MR for
  every client (also when the words reject both programs)."""
  from agent.directive_extractor import extract_directives_simple
  from agent.mr_routing import phaser_skip_ends_mr

  def skipped(advice):
    d = extract_directives_simple(advice)
    return sorted((d.get("workflow_preferences") or {})
                  .get("skip_programs") or [])

  def programs(info, advice):
    state, valid = _run_pipeline(
      dict(info), user_advice=advice,
      directives=extract_directives_simple(advice))
    return [p for p in valid if p in (PHASER, PICARD)]
  for advice in ("skip picard", "Skip Voyager", "Do not use picard",
                 "don't run phenix.voyager.picard", "use picard"):
    assert_equal(skipped(advice), [], advice)
  for advice in ("Don't run Phaser", "skip phaser",
                 "Skip Phaser; skip picard", "Do not use Phaser or picard",
                 "Do not use Phaser, or picard", "Avoid Phaser and Voyager",
                 "Skip Phaser / picard"):
    assert_equal(skipped(advice), [PHASER], advice)
    for info in (CAPABLE, {}):
      assert_equal(programs(info, advice), [], advice)
    info = dict(CAPABLE, directives=extract_directives_simple(advice))
    assert_true(phaser_skip_ends_mr(info), advice)
    # (picard asked for as the program keeps it)
    assert_false(phaser_skip_ends_mr(dict(info, explicit_program=PICARD)))


def test_picard_directives_are_valid():
  """picard by its full name in no skip list; after_program and
  grounding now that phenix.voyager.picard is a valid directive name."""
  from agent.directive_extractor import extract_directives_simple
  from agent.directive_extractor import validate_directives
  from agent.directive_extractor import _program_name_variants
  for advice in ("Do not use phenix.voyager.picard or phenix.phaser",
                 "Skip phenix.voyager.picard and phenix.phaser"):
    d = extract_directives_simple(advice)
    skip = (d.get("workflow_preferences") or {}).get("skip_programs") or []
    assert_equal(skip, [], advice)
  # (settings given for picard are dropped:
  # test_picard_has_no_settings_of_its_own_in_directives)
  # stop after picard with later work asked for: the stop is cleared,
  # as for Phaser
  for prog in (PHASER, PICARD):
    d = validate_directives({
      "stop_conditions": {"after_program": prog,
                          "stop_after_requested": True},
      "constraints": ["then refine the model"]})
    assert_not_in("after_program", d.get("stop_conditions") or {}, prog)
  for word in ("picard", "voyager", "phasertng"):
    assert_in(word, _program_name_variants(PICARD))
  # an LLM stop after picard is kept when the user wrote "Voyager"
  from agent.directive_extractor import _validate_after_program_grounded
  for advice, kept in (("Run molecular replacement with Voyager and stop.",
                        True),
                       ("Run MR with phasertng and stop", True),
                       ("Run picard and stop.", True),
                       ("Solve the structure and stop.", False)):
    d = {"stop_conditions": {"after_program": PICARD},
         "workflow_preferences": {"prefer_programs": [PICARD]}}
    d = _validate_after_program_grounded(d, advice, lambda msg: None)
    assert_equal((d.get("stop_conditions") or {}).get("after_program")
                 == PICARD, kept, advice)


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
  # the picard after the Voyager changes prints no "Best Solution:"
  # line: the three come from the client's summary line, which wins
  # when both are there, unless it has "?" for a value
  later = ("    Exit Code: 0\nPICARD SELECTED SOLUTION: status=solved "
           "zscore=33.52 packs=? complete=? poses=2 llg=1225.00 "
           "rfactor=28.95 space_group=P3221 model=picard_1.1.pdb\n")
  m = extract_metrics_for_program(later, PICARD)
  assert_equal((m.get("tfz"), m.get("picard_llg"), m.get("picard_r_factor"),
                m.get("space_group")), (33.52, 1225.0, 28.95, "P3221"))
  both = _PICARD_LOG + (
    "PICARD SELECTED SOLUTION: status=solved zscore=31.29 poses=2 "
    "llg=-1840.31 rfactor=? space_group=? model=picard_1.1.pdb\n")
  m = extract_metrics_for_program(both, PICARD)
  assert_equal((m.get("tfz"), m.get("picard_llg"), m.get("picard_r_factor"),
                m.get("space_group")), (31.29, -1840.31, 41.83, "P3221"))
  assert_not_in("llg", m)
  # a summary line's own values overrule the log line's
  m = extract_metrics_for_program(_PICARD_LOG + later, PICARD)
  assert_equal((m.get("picard_llg"), m.get("picard_r_factor")),
               (1225.0, 28.95))
  # only the last summary line is read: what it lacks is not taken from
  # the summary line of a run before it
  last = later.replace("llg=1225.00 rfactor=28.95 space_group=P3221",
                       "llg=? rfactor=? space_group=P3121")
  assert_equal(last.count("?"), 4)
  m = extract_metrics_for_program(later + last, PICARD)
  assert_equal((m.get("picard_llg"), m.get("picard_r_factor"),
                m.get("space_group")), (None, None, "P3121"))
  # nor is a space group that the last summary line lacks
  last = last.replace("space_group=P3121", "space_group=?")
  assert_equal(last.count("?"), 5)
  m = extract_metrics_for_program(later + last, PICARD)
  assert_equal((m.get("picard_llg"), m.get("picard_r_factor"),
                m.get("space_group")), (None, None, None))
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
  d = plain_tmpdir()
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
                         "client_protocol_version": CURRENT_PROTOCOL_VERSION,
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
  # a project folder named with a space or a "+": the chosen file's path
  # is not plain either, and the files with plain names in its folder
  # are given with it
  for subfolder in ("my project", "a+b"):
    state, valid = _run_pipeline(
      info, extra=("a.seq", "b.seq", "chain C.seq"), subfolder=subfolder)
    command = state["command"]
    assert_true(command.startswith("phenix.predict_and_build "), command)
    assert_in("a.seq", command)
    assert_in("b.seq", command)
    assert_not_in("chain C.seq", command)
    warnings = state.get("warnings") or []
    assert_equal(len(warnings), 1, warnings)
    assert_true(warnings[0].startswith("chain C.seq is not given to "),
                warnings)
  # (only a file in the chosen file's own folder is read as it is)
  from agent.command_builder import _read_as_file_is
  assert_true(_read_as_file_is("/a b/y.seq", "/a b/x.seq"))
  assert_true(_read_as_file_is("/plain/y.seq", "/a b/x.seq"))
  assert_false(_read_as_file_is("/c d/y.seq", "/a b/x.seq"))
  assert_false(_read_as_file_is("/a b/y z.seq", "/a b/x.seq"))
  assert_false(_read_as_file_is("/a b/y.seq", "/plain/x.seq"))
  assert_false(_read_as_file_is("/a b/y.seq", "/a b/x z.seq"))


def _picard_session(d, command_data="native.mtz", better_model=None,
                    program=PICARD, data_key="", scanned=False,
                    result="SUCCESS: done"):
  """A session with native.mtz locked for its R-free flags, then one
  cycle of program whose outputs are picard_1.1.pdb and picard_1_data.mtz
  (after the model better_model with a low R-free, if given; with
  scanned, that model is also among the cycle's output files, as when
  the client lists every file of the folder).  The command names
  command_data, after data_key if given; the cycle's result is result."""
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
  session.record_result(1, result, output_files=[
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
  # a definition that cannot be read, after the one that answers or
  # behind the folder check, is not looked at
  rules["q"] = {"outputs": {"files": 1}}
  assert_true(replaces_input_data("new_1.mtz", programs=rules))
  assert_false(rewritten_data_of_model(
    "/w/new_1.mtz", "/elsewhere/any.pdb", programs=rules))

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
    d = plain_tmpdir()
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
      # the cycle records the file the lock was on (removing the cycle
      # puts the lock back there: below)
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
    d = plain_tmpdir()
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
      data, removed = remove_last_cycles(loaded.data, 3)
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)

    # only a picard cycle recorded with a successful result changes the
    # model, the data and the lock.  A run interrupted after picard
    # wrote its files and before the result was recorded (the cycle is
    # saved without a result), and a picard cycle recorded with another
    # result: when it is recorded and after a rebuild that finds the
    # files, the model, the data and the lock are those from before
    # it; a validation recorded after it
    # does not change that; the client's cleanup when it starts
    # (cleanup_failed_cycles) removes the picard cycle, and nothing has
    # changed, also after a load
    for command_data in ("native.mtz", "alternate.mtz"):
      for result in ("", "IGNORED: input error", "INCOMPLETE"):
        d = plain_tmpdir()
        try:
          session, p = _picard_session(d, command_data=command_data,
                                       result=result)
          session.save()
          again = AgentSession(session_dir=d)
          for a_session in (session, again, again):
            if a_session is again:
              again._rebuild_best_files_from_cycles()
            assert_equal(a_session.get_best_files_dict().get("data_mtz"),
                         p["native.mtz"], (command_data, result))
            assert_true(a_session.get_best_files_dict().get("model")
                        != p["picard_1.1.pdb"], (command_data, result))
            assert_equal(a_session.get_rfree_mtz(), p["native.mtz"])
            for key in ("rfree_mtz_replaced", "rfree_mtz_locked",
                        "rfree_mtz_note"):
              assert_not_in(key, again.data["cycles"][-1])
          again.start_cycle(2)
          again.record_decision(2, program="phenix.molprobity",
                                command="phenix.molprobity a.pdb")
          again.record_result(2, "SUCCESS: done", output_files=[])
          again.save()
          again = AgentSession(session_dir=d)
          assert_equal(again.cleanup_failed_cycles(), 1)
          for a_session in (again, AgentSession(session_dir=d)):
            assert_equal(len(a_session.data["cycles"]), 1)
            assert_equal(a_session.get_rfree_mtz(), p["native.mtz"])
            assert_equal(a_session.get_best_files_dict().get("data_mtz"),
                         p["native.mtz"])
            assert_true(a_session.get_best_files_dict().get("model")
                        != p["picard_1.1.pdb"])
        finally:
          shutil.rmtree(d)

    # the cleanup rebuilds the best files: the model of a removed cycle
    # (a Phaser cycle saved without its result, whose model a load
    # takes) is not the best model after it, also after the next load
    d = plain_tmpdir()
    try:
      session, p = _picard_session(d, program="phenix.phaser", result="")
      session.save()
      again = AgentSession(session_dir=d)
      assert_equal(again.get_best_files_dict().get("model"),
                   p["picard_1.1.pdb"])
      assert_equal(again.cleanup_failed_cycles(), 1)
      for a_session in (again, AgentSession(session_dir=d)):
        best = a_session.get_best_files_dict()
        assert_true(best.get("model") != p["picard_1.1.pdb"], best)
        assert_equal(a_session.get_rfree_mtz(), p["native.mtz"])
    finally:
      shutil.rmtree(d)

    # the cleanup rebuilds the best files before it renumbers the
    # cycles: a kept cycle whose recorded paths are stale is found by
    # the folder of the number it ran under, not the removed cycle's
    d = plain_tmpdir()
    try:
      session = AgentSession(session_dir=d)
      models = {}
      for number in (1, 2):
        folder = os.path.join(d, "sub_%02d_refine" % number)
        os.makedirs(folder)
        models[number] = _write(folder, "refine_%03d.pdb" % number)
      session.data["cycles"] = [
        {"cycle_number": 1, "program": "phenix.refine",
         "command": "phenix.refine a.pdb", "result": "FAILED: stopped",
         "output_files": []},
        {"cycle_number": 2, "program": "phenix.refine",
         "command": "phenix.refine a.pdb", "result": "SUCCESS: done",
         "metrics": {"r_free": 0.25},
         "output_files": ["/moved/away/refine_002.pdb"]}]
      session.save()
      again = AgentSession(session_dir=d)
      assert_equal(again.get_best_files_dict().get("model"), models[2])
      assert_equal(again.cleanup_failed_cycles(), 1)
      assert_equal(again.get_best_files_dict().get("model"), models[2])
    finally:
      shutil.rmtree(d)

    # a search model named like picard's model plus other text
    # (picard_1.1_processed.pdb), listed before picard's own files as
    # the client's folder scan may list it: it is not the cycle's model,
    # and picard's model and data stay together, also after a rebuild
    d = plain_tmpdir()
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
    d = plain_tmpdir()
    try:
      session, p = _picard_session(d)
      assert_equal(session.get_rfree_mtz(), p["picard_1_data.mtz"])
      data, removed = remove_last_cycles(session.data, 1)
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)

    # the command may name the data as the value of an argument
    d = plain_tmpdir()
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
      d = plain_tmpdir()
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
    # lock is released (picard's file has the flags of the command's data,
    # if any), not moved; saved and rebuilt it stays released, and
    # removing the cycle puts it back
    for command_data in ("alternate.mtz", "new_native.mtz",
                         os.path.join("sub", "native.mtz")):
      d = plain_tmpdir()
      try:
        session, p = _picard_session(d, command_data=command_data)
        assert_equal(session.get_best_files_dict().get("data_mtz"),
                     p["picard_1_data.mtz"], command_data)
        assert_equal(session.get_rfree_mtz(), None, command_data)
        assert_not_in("has_rfree_flags",
                      session.best_files.best["data_mtz"].metrics)
        cycle = session.data["cycles"][-1]
        note = cycle.get("rfree_mtz_note", "")
        assert_in("lock on native.mtz released", note)
        assert_not_in("same data and flags", note)
        assert_equal(cycle.get("rfree_mtz_replaced"), p["native.mtz"])
        session.save()
        again = AgentSession(session_dir=d)
        again._rebuild_best_files_from_cycles()
        assert_equal(again.get_rfree_mtz(), None, command_data)
        from agent.session_tools import put_back_replaced_rfree_locks
        assert_equal(put_back_replaced_rfree_locks(
          again.data, [again.data["cycles"][-1]]), [p["native.mtz"]])
        assert_equal(again.data.get("rfree_mtz"), p["native.mtz"])
        # a refinement after the release locks its output; removing both
        # cycles puts native.mtz back, in one removal or in two; removing
        # the refinement alone leaves its lock, as for any refinement
        release = dict(again.data["cycles"][-1], rfree_mtz_locked=None)
        refine = {"rfree_mtz_locked": "refine_001_data.mtz"}
        for steps, kept_lock in (
            ([[release, refine]], p["native.mtz"]),
            ([[refine]], "refine_001_data.mtz"),
            ([[refine], [release]], p["native.mtz"])):
          data = {"rfree_mtz": "refine_001_data.mtz"}
          for removed in steps:
            put_back_replaced_rfree_locks(data, removed)
          assert_equal(data["rfree_mtz"], kept_lock, len(steps))
      finally:
        shutil.rmtree(d)
  finally:
    session_tracker._is_intermediate_file = saved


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
               "picard_1.1_processed.pdb", "picard_1x.1.pdb",
               # (as the file_categories.yaml patterns: a cycle of one to
               # three digits, a one-digit solution number)
               "picard_1.12.pdb", "picard_1234.1.pdb"):
    assert_false(_is_picard_model_name(name), name)
  assert_true(_is_picard_model_name("picard_123.9.pdb"))
  # the same names, read by the file categories
  import fnmatch
  import yaml
  with io.open(os.path.join(
      os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
      "knowledge", "file_categories.yaml"), encoding="utf-8") as f:
    patterns = [p for p in yaml.safe_load(f)["phaser_output"]["patterns"]
                if p.startswith("picard_")]
  for name in ("picard_3.1.pdb", "picard_12.1.pdb", "picard_123.9.pdb",
               "picard_1.12.pdb", "picard_1234.1.pdb", "picard_1x.1.pdb"):
    assert_equal(any(fnmatch.fnmatchcase(name, p) for p in patterns),
                 _is_picard_model_name(name), name)
  d = plain_tmpdir()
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
  # the older selector of the template builder takes each file on its
  # own score: picard's model gets no score for its name there (it
  # would be taken with the data of another result), and the command
  # for a refined model and its data beside picard's files is master's
  assert_equal(builder._score_file("/w/" + model, [], []),
               builder._score_file("/w/blip99_2.1.pdb", [], []),
               "picard's model has no score of its own")
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in (
      "refine_003_001.pdb", "refine_003_001_data.mtz", model,
      "picard_2_data.mtz")]
    command = builder.build_command_for_program(
      "phenix.model_vs_data", files, log=lambda msg: None)
    words = shlex.split(command or "")
    assert_equal(sorted(os.path.basename(w) for w in words[1:]
                        if w.endswith((".pdb", ".mtz"))),
                 ["refine_003_001.pdb", "refine_003_001_data.mtz"], command)
  finally:
    shutil.rmtree(d)
  d = plain_tmpdir()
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
  picard = ["picard_done"]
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
  # a quoted first word (a folder with a space)
  for quote in ('"', "'"):
    command = "%stool dir/phenix.voyager.picard%s d.mtz m.pdb" % (quote, quote)
    assert_equal(_program_identity("", command), "phenix.voyager.picard")
    assert_equal(flags("", command), picard, command)
    command = "%sbin%s/phenix.voyager.picard d.mtz m.pdb" % (quote, quote)
    assert_equal(flags("", command), picard, command)
  assert_equal(_program_identity("", '"unclosed dir/x.py 1'), '"unclosed')
  assert_equal(_program_identity("", "phenix.refine a.pdb 'b"),
               "phenix.refine", "a quote not closed after the first word")
  assert_equal(_program_identity("", "C:\\bin\\phenix.refine a.pdb"),
               "phenix.refine")
  # the same through the reading of a session's history
  from agent.workflow_state import _analyze_history

  def done(program, command):
    info = _analyze_history([{"program": program, "command": command,
                              "result": "SUCCESS: done"}])
    return sorted(k for k in ("picard_done", "phaser_done") if info.get(k))
  assert_equal(done(PICARD, "phenix.voyager.picard d.mtz m.pdb"),
               ["picard_done"])
  assert_equal(done("phenix.xtriage", "phenix.xtriage "
                    "/w/sub_02_voyager.picard/data.mtz"), [])
  assert_equal(done(PHASER, "phenix.phaser /w/sub_02_voyager.picard/d.mtz "
                    "m.pdb"), ["phaser_done"], "history, picard's folder")


def test_mr_sad_autosol_after_picard_and_confirmed_placement():
  """With MR-SAD requested and the model placed by picard and confirmed
  as placed, phenix.autosol is offered in the experimental_phasing step,
  as it is after Phaser.  It is not offered without the request or
  before an MR run, and not when the context supplied has
  autosol_attempted=True."""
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


def test_autobuild_recovery_map_capability_gate():
  """A file chosen by error recovery that is in none of AutoBuild's map
  categories is not passed as map_file to a client that runs picard; any
  other client gets it, as before."""
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in ("beta_blip.mtz", "picard_2.1.pdb",
                                    "seq.fa", "experimental.mtz")]
    named = files[-1]
    cats = _categorize_files(files)
    for capabilities, passed in ((None, True), ([], True),
                                 (["voyager_mr"], False)):
      ctx = CommandContext(
        cycle_number=3, experiment_type="xray", resolution=3.0,
        best_files={}, rfree_mtz=None, categorized_files=cats,
        workflow_state="xray_has_model", history=[], llm_files=None,
        llm_strategy=None,
        recovery_strategies={named: {"flags": {}, "reason": "labels"}},
        directives={}, log=lambda m: None, files_local=True,
        client_capabilities=capabilities)
      cmd = CommandBuilder().build("phenix.autobuild", files, ctx) or ""
      assert_true(cmd.startswith("phenix.autobuild "), cmd)
      # (the recovery file is used where its category allows: the data)
      assert_in("data=%s" % named, shlex.split(cmd), str(capabilities))
      assert_equal(("map_file=%s" % named) in shlex.split(cmd), passed,
                   "%s: %s" % (capabilities, cmd))
      if not passed:
        assert_not_in("map_file=", cmd, str(capabilities))
  finally:
    shutil.rmtree(d)


def test_mr_sad_after_picard_retains_search_models():
  """MR-SAD after a finished picard run: phenix.autosol is offered also
  when the search models are still among the files, as after Phaser."""
  from agent.workflow_engine import WorkflowEngine
  engine = WorkflowEngine()
  search = ["beta_processed.pdb"]
  files = {
    "data_mtz": ["observed.mtz"], "original_data_mtz": ["observed.mtz"],
    "model": ["picard_2.1.pdb"] + search,
    "phaser_output": ["picard_2.1.pdb"], "search_model": search,
    "processed_predicted": search, "sequence": ["target.seq"]}
  directives = {"workflow_preferences": {"use_mr_sad": True}}
  for flag in ("picard_done", "phaser_done"):
    history = {"xtriage_done": True, "has_anomalous": True,
               "autosol_attempted": False, flag: True}
    context = engine.build_context(files, dict(history),
                                   directives=directives)
    assert_true(context.get("has_search_model"), flag)
    result = engine.get_workflow_state(
      "xray", files, history, directives=directives,
      session_info={"model_is_placed": True}, files_local=False)
    assert_in("phenix.autosol", result["valid_programs"],
              "%s: state %s" % (flag, result["state"]))


def test_high_rfree_after_picard_and_autobuild():
  """An R-free of 0.50 after picard, AutoBuild and one refinement leads
  back to obtaining a model, as after Phaser; a lower R-free, or no MR
  run, leaves the session in refinement."""
  from agent.workflow_engine import WorkflowEngine
  engine = WorkflowEngine()
  search = ["beta_processed.pdb"]
  files = {
    "data_mtz": ["observed.mtz"], "original_data_mtz": ["observed.mtz"],
    "model": ["refine_004_001.pdb", "overall_best.pdb",
              "picard_2.1.pdb"] + search,
    "refined": ["refine_004_001.pdb"],
    "autobuild_output": ["overall_best.pdb"],
    "phaser_output": ["picard_2.1.pdb"], "search_model": search,
    "processed_predicted": search, "sequence": ["target.seq"]}
  # history flag of the MR run, R-free, back to obtaining a model
  for flag, r_free, expected in (("picard_done", 0.50, True),
                                 ("phaser_done", 0.50, True),
                                 ("picard_done", 0.30, False),
                                 (None, 0.50, False)):
    history = {"xtriage_done": True, "autobuild_done": True,
               "refine_done": True, "refine_count": 1, "r_free": r_free}
    if flag:
      history[flag] = True
    result = engine.get_workflow_state(
      "xray", files, history, analysis={"r_free": r_free},
      session_info={}, files_local=False)
    case = "case %s: state %s, programs %s, reason %s" % (
      (flag, r_free), result["state"], result["valid_programs"],
      result["reason"])
    assert_equal("solution likely wrong" in result["reason"], expected,
                 case)
    assert_equal(result["state"] == "xray_refined", not expected, case)
    assert_equal("phenix.refine" in result["valid_programs"],
                 not expected, case)


def test_picard_obs_label_fallback_order():
  """picard's observations when the MTZ has no merged intensities: the
  merged amplitudes, ahead of anomalous intensities; anomalous
  intensities when they are all there is."""
  from agent.mtz_inspector import select_obs_labels_for
  anomalous = "I(+),SIGI(+),I(-),SIGI(-)"
  info = {"merged_intensities": [], "merged_amplitudes": ["FP,SIGFP"],
          "anomalous_intensities": [anomalous]}
  assert_equal(select_obs_labels_for(PICARD, info), "FP,SIGFP")
  assert_equal(select_obs_labels_for(
    PICARD, {"anomalous_intensities": [anomalous]}), anomalous)
  assert_equal(select_obs_labels_for(
    PICARD, dict(info, merged_intensities=["IMEAN,SIGIMEAN"])),
    "IMEAN,SIGIMEAN")


def test_build_routing_keeps_intent_through_validate():
  """When BUILD routes an intent naming Phaser to picard for a client
  that runs picard, the intent names picard too, so that VALIDATE
  accepts the command (only picard is valid in that state)."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in ("beta_blip.mtz", "beta_processed.pdb")]
    state = {"log_text": "", "available_files": files, "guidelines": "",
             "user_advice": "", "session_resolution": 3.0,
             "history": [{"cycle_number": 1, "program": "phenix.xtriage",
                          "command": "phenix.xtriage beta_blip.mtz",
                          "result": "SUCCESS: done"}],
             "session_info": dict(CAPABLE, experiment_type="xray",
                                  client_protocol_version=CURRENT_PROTOCOL_VERSION),
             "abort_on_red_flags": False, "abort_on_warnings": False,
             "cycle_number": 2, "directives": {}, "bad_inject_params": {}}
    state = gn.perceive(state)
    assert_equal(state["workflow_state"]["valid_programs"], [PICARD])
    state["intent"] = {"program": PHASER, "strategy": {}, "files": {}}
    state = gn.build(state)
    assert_true(state["command"].startswith("phenix.voyager.picard "),
                state.get("command"))
    state = gn.validate(state)
    assert_equal(state.get("validation_error"), None)
    assert_equal(state["intent"].get("program"), PICARD)
  finally:
    shutil.rmtree(d)
    gn.set_rules_only_mode(saved)


def test_perceive_leaves_picard_best_files_as_given():
  """(A guard: unchanged on master.)  PERCEIVE chooses the best files
  again, by file name, when the best
  model it is given is a Phaser output and a refined model is among the
  files.  It does not for picard's model: that model goes with the data
  picard wrote, and a refined model among the files may be an earlier
  one, or what a failed refinement left.  The best files given stand
  (also with no best data given)."""
  from agent import graph_nodes as gn
  # the tracker PERCEIVE uses leaves out files in a temporary folder
  # (a path with /tmp), where this test's files are on Linux
  try:
    from libtbx.langchain.agent.best_files_tracker import BestFilesTracker
  except ImportError:
    from agent.best_files_tracker import BestFilesTracker
  saved = BestFilesTracker._is_intermediate_file
  BestFilesTracker._is_intermediate_file = lambda self, path: False
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in (
      "beta_blip.mtz", "beta_processed.pdb", "picard_1.1.pdb",
      "picard_1_data.mtz", "PHASER.1.pdb", "refine_001_001.pdb",
      "refine_001_001.mtz")]
    p = dict((os.path.basename(f), f) for f in files)
    history = [
      {"cycle_number": 1, "program": "phenix.xtriage",
       "command": "phenix.xtriage beta_blip.mtz"},
      {"cycle_number": 2, "program": PICARD,
       "command": "phenix.voyager.picard beta_blip.mtz beta_processed.pdb"},
      {"cycle_number": 3, "program": "phenix.refine",
       "command": "phenix.refine beta_blip.mtz picard_1.1.pdb"}]
    history = [dict(h, result="SUCCESS: done") for h in history]
    for given, data, expected in (
        ("picard_1.1.pdb", "picard_1_data.mtz", "picard_1.1.pdb"),
        ("picard_1.1.pdb", "beta_blip.mtz", "picard_1.1.pdb"),
        ("picard_1.1.pdb", None, "picard_1.1.pdb"),
        ("beta_processed.pdb", "beta_blip.mtz", "beta_processed.pdb"),
        # a Phaser model: as before
        ("PHASER.1.pdb", "beta_blip.mtz", "refine_001_001.pdb")):
      given_best = {"model": p[given]}
      if data:
        given_best["data_mtz"] = p[data]
      state = {"log_text": "", "history": history,
               "available_files": files, "guidelines": "",
               "user_advice": "", "session_resolution": 3.0,
               "session_info": dict(
                 CAPABLE, experiment_type="xray",
                 client_protocol_version=CURRENT_PROTOCOL_VERSION,
                 best_files=dict(given_best)),
               "abort_on_red_flags": False, "abort_on_warnings": False,
               "cycle_number": 4, "directives": {}, "bad_inject_params": {}}
      state = gn.perceive(state)
      best = state["session_info"]["best_files"]
      assert_equal(best.get("model"), p[expected], (given, data))
      if expected == given:
        assert_equal(best, given_best, (given, data))
  finally:
    shutil.rmtree(d)
    BestFilesTracker._is_intermediate_file = saved


def test_rewritten_data_preserves_flags_for_relative_input():
  """A picard command that names its data by a relative name (read from
  the folder of the run, not from the current directory): the data
  picard writes keep the R-free record of that input file, and the note
  on the lock says they are the same data."""
  from agent import session as session_module
  from agent.session import AgentSession
  session_tracker = session_module.BestFilesTracker
  saved = session_tracker._is_intermediate_file
  session_tracker._is_intermediate_file = lambda self, path: False
  d = plain_tmpdir()
  try:
    p = dict((n, _write(d, n)) for n in (
      "native.mtz", "beta.pdb", "picard_1.1.pdb", "picard_1_data.mtz"))
    session = AgentSession(session_dir=d)
    session.data["original_files"] = [p["native.mtz"], p["beta.pdb"]]
    session.best_files.evaluate_file(
      p["native.mtz"], cycle=0, metrics={"has_rfree_flags": True},
      stage="original_data_mtz")
    session.set_rfree_mtz(p["native.mtz"], 0)
    session.start_cycle(1)
    session.record_decision(
      1, program=PICARD, command="%s native.mtz beta.pdb" % PICARD)
    session.record_result(1, "SUCCESS: done", output_files=[
      p["picard_1.1.pdb"], p["picard_1_data.mtz"]])
    best = session.best_files.best["data_mtz"]
    assert_equal(best.path, p["picard_1_data.mtz"])
    assert_true(best.metrics.get("has_rfree_flags"),
                "the R-free record of native.mtz is kept")
    assert_equal(session.get_rfree_mtz(), p["picard_1_data.mtz"])
    assert_in("same data and flags",
              session.data["cycles"][-1].get("rfree_mtz_note", ""))
  finally:
    shutil.rmtree(d)
    session_tracker._is_intermediate_file = saved


def test_session_summary_names_a_picard_run_as_mr():
  """The session summary calls a run with picard molecular replacement,
  as one with Phaser."""
  from agent.session import AgentSession
  d = plain_tmpdir()
  try:
    session = AgentSession(session_dir=d)
    for mr in (PHASER, PICARD):
      cycles = [{"program": p, "result": "SUCCESS: done"}
                for p in ("phenix.xtriage", mr, "phenix.refine")]
      assert_equal(session._determine_workflow_path(cycles, "xray"),
                   "X-ray molecular replacement", mr)
      # a failed placement probe is superseded by the MR run that
      # places the same model
      probe = {"error_type": "needs_mr", "scope": "probe",
               "program": "phenix.model_vs_data",
               "input_files": ["beta.pdb", "data.mtz"],
               "superseded_by": None}
      cycles = [
        {"cycle_number": 1, "program": "phenix.model_vs_data",
         "result": "FAILED: R-free too high",
         "command": "phenix.model_vs_data beta.pdb data.mtz",
         "failure_context": probe},
        {"cycle_number": 2, "program": mr, "result": "SUCCESS: done",
         "command": "%s beta.pdb data.mtz" % mr}]
      session.data["cycles"] = cycles
      session.data["original_files"] = ["/data/beta.pdb", "/data/data.mtz"]
      session._annotate_superseded_issues(cycles)
      assert_equal(probe["superseded_by"], "%s (cycle 2)" % mr)
  finally:
    shutil.rmtree(d)


def test_rewritten_data_for_input_named_with_a_backslash():
  """A picard command that names its data with a backslash in the path
  (a Windows path): the data picard writes keep the R-free record of
  that input file, as for any other name."""
  from agent import session as session_module
  from agent.session import AgentSession
  session_tracker = session_module.BestFilesTracker
  saved = session_tracker._is_intermediate_file
  session_tracker._is_intermediate_file = lambda self, path: False
  d = plain_tmpdir()
  try:
    if os.sep == "\\":
      os.mkdir(os.path.join(d, "in"))
    # (where "\\" is no separator this is a file of that name)
    native = _write(d, "in\\native.mtz")
    p = dict((n, _write(d, n)) for n in (
      "beta.pdb", "picard_1.1.pdb", "picard_1_data.mtz"))
    session = AgentSession(session_dir=d)
    session.data["original_files"] = [native, p["beta.pdb"]]
    session.best_files.evaluate_file(
      native, cycle=0, metrics={"has_rfree_flags": True},
      stage="original_data_mtz")
    session.set_rfree_mtz(native, 0)
    session.start_cycle(1)
    session.record_decision(
      1, program=PICARD, command="%s in\\native.mtz beta.pdb" % PICARD)
    session.record_result(1, "SUCCESS: done", output_files=[
      p["picard_1.1.pdb"], p["picard_1_data.mtz"]])
    best = session.best_files.best["data_mtz"]
    assert_equal(best.path, p["picard_1_data.mtz"])
    assert_true(best.metrics.get("has_rfree_flags"),
                "the R-free record of the input file is kept")
    assert_in("same data and flags",
              session.data["cycles"][-1].get("rfree_mtz_note", ""))
  finally:
    shutil.rmtree(d)
    session_tracker._is_intermediate_file = saved


def test_autobuild_map_file_named_as_map_coefficients():
  """AutoBuild's map slot takes a map-coefficient file that is in no
  category and is named as one (model_map_coeffs.mtz), for every
  client, also when the LLM names it; observed data are not taken."""
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  d = plain_tmpdir()
  try:
    names = ("data.mtz", "a.seq", "refine_001_001.pdb",
             "model_map_coeffs.mtz")
    files = [_write(d, n) for n in names]
    coeffs = files[-1]
    cats = _categorize_files(files)
    assert_equal([k for k, v in cats.items() if coeffs in v], [])

    def build(capabilities, llm=None, files=files, exclude=None):
      ctx = CommandContext(
        cycle_number=3, experiment_type="xray", resolution=3.0,
        best_files={}, rfree_mtz=None,
        categorized_files=_categorize_files(files),
        workflow_state="xray_refined", history=[],
        llm_files={"map_coeffs": llm} if llm else None,
        llm_strategy=None, recovery_strategies=None,
        directives={"file_preferences": {"exclude": [exclude]}}
        if exclude else {},
        log=lambda m: None, files_local=True,
        client_capabilities=capabilities)
      return shlex.split(
        CommandBuilder().build("phenix.autobuild", files, ctx) or "")
    for capabilities in (None, ["voyager_mr"]):
      for llm in (None, coeffs):
        assert_in("map_file=%s" % coeffs, build(capabilities, llm),
                  "%s %s" % (capabilities, llm))
      words = build(capabilities, files=files[:-1])
      assert_equal([w for w in words if w.startswith("map_file=")], [])
      # a file the user excluded is not taken (name compared without
      # regard to case, as elsewhere)
      for exclude in ("model_map_coeffs.mtz", "MODEL_MAP_COEFFS.MTZ"):
        words = build(capabilities, exclude=exclude)
        assert_equal([w for w in words if w.startswith("map_file=")], [],
                     exclude)
      # next to a file of a listed category, the LLM's choice of it is
      # kept; without that choice the listed file is taken
      listed = _write(d, "refine_001_001.mtz")
      assert_in("map_file=%s" % coeffs,
                build(capabilities, coeffs, files=files + [listed]))
      assert_in("map_file=%s" % listed,
                build(capabilities, files=files + [listed]))
  finally:
    shutil.rmtree(d)


def test_command_values_keep_windows_paths():
  """The files a recorded command names are read with the backslashes of
  a Windows path kept (plain, quoted, and as the value of key=value);
  a command without a backslash is read as before."""
  from agent.session import _values_in_command
  values = _values_in_command(
    PICARD + r' C:\work\native.mtz "C:\my data\beta.pdb"'
    r' seq_file=C:\work\a.seq')
  for name in (r"C:\work\native.mtz", r"C:\my data\beta.pdb",
               r"C:\work\a.seq"):
    assert_in(name, values)
  assert_equal(_values_in_command(PICARD + " 'a b.mtz' model=m.pdb"),
               [PICARD, "a b.mtz", "model=m.pdb", "m.pdb"])
  assert_equal(_values_in_command('x "unmatched'), ["x", "unmatched"])
  assert_equal(_values_in_command(""), [])


# Advice and its rule-based directives before picard was added (see
# test_rule_based_advice_without_picard_is_read_as_before).
# Twelve values were changed later, with the rule that a rejected
# program is not the task (intent_classifier.rejected_at): nine texts
# that reject Phaser lost the skip_validation left over from Phaser
# having been taken for the task, and three ("Do not use picard or
# Phaser", "Do not use phenix.phaser", "Do not use
# phenix.voyager.picard or phenix.phaser") lost their stop after
# Phaser.
# Three more were changed with the one rule for the words of advice
# (agent/advice_words.py): a setting-aside that is denied ("Do not
# skip Phaser", "Never avoid phaser", "do not skip AutoBuild") no
# longer puts the program on the list of programs to skip.
AS_BEFORE_PICARD = (
  ("Avoid phasertng.picard; use Phaser",
   {'stop_conditions': {'skip_validation': True}, 'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  ("Do not  stop after picard",
   {}),
  ("Do not ever stop after picard",
   {}),
  ("Do not run picard then stop",
   {}),
  ("Do not use 'picard'",
   {}),
  ("Do not use PhaserTNG",
   {'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  ("Do not use phasertng or picard or phaser",
   {'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  ("Do not use phenix.voyager.picard or phenix.phaser",
   {}),
  ("Do not use picard",
   {}),
  ("Do not use picard or Phaser",
   {}),
  ("Do not use the new picard; fit ATP",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Don't use `picard` for MR",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Don't use phaser_voyager for MR",
   {'stop_conditions': {'skip_validation': True}, 'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  ("Fit ATP into picard final.pdb",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Fit ATP into picard(1).pdb",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Fit ATP into picard+model.pdb",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Fit ATP into the Voyager MR solution",
   {'stop_conditions': {'start_with_program': 'phenix.ligandfit'}}),
  ("Fit ATP into the phenix.voyager.picard solution",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Fit ATP into voyager+refined.pdb",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Never use picard; fit ATP",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Picard must not be used; fit ATP",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Run MR; do not use picard+data.mtz",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Run phaser.voyager.picard",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Run picard then stop",
   {}),
  ("Run picard, then fit the ligand",
   {'stop_conditions': {'after_program': 'phenix.ligandfit', 'skip_validation': True, 'stop_after_requested': True}, 'workflow_preferences': {'model_is_placed': True, 'prefer_programs': ['phenix.ligandfit']}}),
  ("Run picard, then stop",
   {}),
  ("Skip Phaser; skip picard",
   {'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  ("Skip Voyager",
   {}),
  ("Skip phaser_voyager",
   {'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  # (a file: before, phenix.phaser was skipped)
  ("Skip phaser_voyager/model.pdb",
   {}),
  # (a file: before, phenix.phaser was skipped)
  ("Skip phasertng.mtz",
   {}),
  ("Skip phasertng.picard",
   {'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  # (a file: before, phenix.phaser was skipped)
  ("Skip phasertng.picard.pdb",
   {}),
  ("Skip phenix.voyager.picard and phenix.phaser",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Solve by MR with Voyager and build the model",
   {'stop_conditions': {'start_with_program': 'phenix.phaser'}}),
  ("Stop after Voyager",
   {}),
  ("Stop after phenix.voyager.picard",
   {}),
  ("Stop after picard",
   {}),
  ("Use picard for molecular replacement, then refine",
   {'stop_conditions': {'start_with_program': 'phenix.phaser'}}),
  ("Without picard, fit ATP",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("avoid \"picard\"",
   {}),
  ("avoid phaser-voyager",
   {'workflow_preferences': {'skip_programs': ['phenix.phaser']}}),
  ("avoid the picard",
   {}),
  ("avoid voyager.sdf",
   {}),
  ("do not use picard; run autobuild",
   {'stop_conditions': {'after_program': 'phenix.autobuild', 'skip_validation': True, 'stop_after_requested': True}}),
  ("don't run phenix.voyager.picard",
   {}),
  ("halt once picard is done",
   {}),
  ("never avoid picard",
   {}),
  ("no picard",
   {}),
  ("not picard; fit ATP",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("run phenix.voyager.picard",
   {}),
  ("skip **picard**",
   {}),
  ("skip picard",
   {}),
  ("stop after the picard run",
   {}),
  ("the epicardial protein; fit the ligand",
   {'stop_conditions': {'after_program': 'phenix.ligandfit', 'skip_validation': True, 'stop_after_requested': True}, 'workflow_preferences': {'model_is_placed': True, 'prefer_programs': ['phenix.ligandfit']}}),
  ("use Voyager and stop",
   {}),
  ("use picard",
   {}),
  ("use voyager",
   {}),
  ("Avoid voyager/data.mtz",
   {}),
  ("Do not stop after picard",
   {}),
  ("Do not use picard.log for anything",
   {}),
  ("Don't stop after voyager; refine",
   {'stop_conditions': {'after_program': 'phenix.refine', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Fit ATP into /data/picard/model.pdb",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Fit ATP into the MR solution of the epicardial protein",
   {'stop_conditions': {'start_with_program': 'phenix.ligandfit'}}),
  ("Fit ATP into the epicardial protein model",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Never stop after phenix.voyager.picard",
   {}),
  ("Run MR; do not use picard.mtz",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Skip phenix.voyager.picard.pdb",
   {}),
  ("Skip voyager.mtz, it is a test file",
   {}),
  ("Avoid \"mtriage\"",
   {'stop_conditions': {'after_program': 'phenix.mtriage', 'skip_validation': True, 'stop_after_requested': True}}),
  # (denied: before, phenix.phaser was put on the skip list)
  ("Do not skip Phaser",
   {}),
  ("Do not skip picard",
   {}),
  ("Do not use phenix.phaser",
   {}),
  ("Don\u2019t use picard",
   {}),
  ("Fit ATP into the picard solution",
   {'workflow_preferences': {'model_is_placed': True}}),
  ("Fit ligand into the molecular replacement solution",
   {'stop_conditions': {'start_with_program': 'phenix.ligandfit'}, 'workflow_preferences': {'prefer_programs': ['phenix.ligandfit']}}),
  # (denied: before, phenix.phaser was put on the skip list)
  ("Never avoid phaser",
   {}),
  ("Refine the model from the Picard project",
   {'stop_conditions': {'after_program': 'phenix.refine', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Refine the model from the Voyager project",
   {'stop_conditions': {'after_program': 'phenix.refine', 'skip_validation': True, 'stop_after_requested': True}}),
  # (a file in a folder: before, the stop was after phenix.phaser)
  ("Refine the model in /work/phasertng/model.pdb",
   {'stop_conditions': {'after_program': 'phenix.refine', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Refine the model in /work/picard/model.pdb",
   {'stop_conditions': {'after_program': 'phenix.refine', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Run molecular replacement, then fit ligand",
   {'stop_conditions': {'start_with_program': 'phenix.phaser'}, 'workflow_preferences': {'prefer_programs': ['phenix.ligandfit']}}),
  ("Run phasertng only",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Run picard only",
   {}),
  ("Run picard then refine",
   {}),
  ("Run voyager then refine",
   {}),
  ("Solve by MR with picard and stop after MR",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Stop after phasertng",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("The previous MR run with Phaser failed",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
  ("Use voyager data in /data/voyager_runs/beta.mtz, then refine",
   {}),
  # (denied: before, phenix.autobuild was put on the skip list)
  ("do not skip AutoBuild",
   {}),
  ("fit the ligand",
   {'stop_conditions': {'after_program': 'phenix.ligandfit', 'skip_validation': True, 'stop_after_requested': True}, 'workflow_preferences': {'model_is_placed': True, 'prefer_programs': ['phenix.ligandfit']}}),
  ("just run picard",
   {}),
  ("run picard",
   {}),
  ("skip **xtriage**",
   {'stop_conditions': {'after_program': 'phenix.xtriage', 'skip_validation': True, 'stop_after_requested': True}}),
  ("stop after picard.mtz is read",
   {}),
  ("use picard.mtz as data and run phaser",
   {'stop_conditions': {'after_program': 'phenix.phaser', 'skip_validation': True, 'stop_after_requested': True}}),
)


def test_rule_based_advice_without_picard_is_read_as_before():
  """The rule-based extraction gives what it gave before picard was
  added (the values below were made with the code before this change),
  for the advice texts listed, also those that name picard, Voyager
  or a package: as a
  program asked for, rejected or stopped after, as a folder, a file or
  part of an ordinary word.  Seven values, marked in the list, are
  later: the name of a file is not read as a request
  (tst_file_name_not_a_request.py), and a program that the advice
  says not to skip is not skipped (tst_advice_words.py)."""
  from agent.directive_extractor import extract_directives_simple
  for advice, before in AS_BEFORE_PICARD:
    assert_equal(extract_directives_simple(advice), before, advice)


def test_merge_by_path_deduplicates_later_aliases():
  """Two later names of one file (two spellings of its path, or the file
  and a link to it) add one entry, the first of them; a file already in
  the first list adds none."""
  from agent.command_builder import _merge_by_path
  d = plain_tmpdir()
  try:
    a, b, c = [_write(d, n) for n in ("a.seq", "b.seq", "c.seq")]
    spelled = os.path.join(d, ".", "b.seq")
    assert_equal(_merge_by_path([a], [b, spelled, c]), [a, b, c])
    assert_equal(_merge_by_path([a], [spelled, b, a]), [a, spelled])
    link = os.path.join(d, "link.seq")
    try:
      os.symlink(b, link)
    except (OSError, NotImplementedError, AttributeError):
      link = None
    if link:
      assert_equal(_merge_by_path([a], [link, b, c]), [a, link, c])
      assert_equal(_merge_by_path([link], [b, c]), [link, c])
  finally:
    shutil.rmtree(d)


def test_autobuild_map_gate_same_name_in_two_folders():
  """Two files of one name in two folders, one with phases and one
  without: for a client that runs picard, choosing the one without (by
  error recovery or by the LLM) does not make it AutoBuild's map_file on
  the strength of the other's category; the one with phases is passed
  when chosen, under any name of that file (a path through "./" or
  through a link).  A bare name is still compared by name."""
  from agent.command_builder import CommandBuilder, CommandContext
  d = plain_tmpdir()
  try:
    for sub in ("a", "b"):
      os.makedirs(os.path.join(d, sub))
    plain = _write(d, os.path.join("a", "phases.mtz"))
    phased = _write(d, os.path.join("b", "phases.mtz"))
    model, seq = [_write(d, n) for n in ("picard_2.1.pdb", "seq.fa")]
    files = [plain, phased, model, seq]
    # (plain is in no category that AutoBuild's map slot excludes by
    # name, so the LLM's choice reaches the check of listed categories)
    cats = {"data_mtz": [plain],
            "phased_data_mtz": [phased], "model": [model],
            "phaser_output": [model], "sequence": [seq]}

    def build(recovery=None, llm=None, categorized=cats, files=files):
      ctx = CommandContext(
        cycle_number=3, experiment_type="xray", resolution=3.0,
        best_files={}, rfree_mtz=None, categorized_files=categorized,
        workflow_state="xray_has_model", history=[],
        llm_files={"map_coeffs": llm} if llm else None,
        llm_strategy=None,
        recovery_strategies={recovery: {"flags": {}}} if recovery
        else None,
        directives={}, log=lambda m: None, files_local=True,
        client_capabilities=["voyager_mr"])
      cmd = CommandBuilder().build("phenix.autobuild", files, ctx) or ""
      assert_true(cmd.startswith("phenix.autobuild "), cmd)
      return shlex.split(cmd)
    for route in ("recovery", "llm"):
      words = build(**{route: plain})
      assert_not_in("map_file=%s" % plain, words, route)
      words = build(**{route: phased})
      assert_in("map_file=%s" % phased, words, route)
    # other names of the file with phases: through "./", through a link
    # to its folder, and a link to the file itself
    aliases = [os.path.join(d, ".", "b", "phases.mtz")]
    try:
      os.symlink(os.path.join(d, "b"), os.path.join(d, "link"))
      os.symlink(phased, os.path.join(d, "alias.mtz"))
      aliases += [os.path.join(d, "link", "phases.mtz"),
                  os.path.join(d, "alias.mtz")]
    except (OSError, NotImplementedError, AttributeError):
      pass
    for alias in aliases:
      for route in ("recovery", "llm"):
        words = build(files=[plain, alias, model, seq], **{route: alias})
        assert_in("map_file=%s" % alias, words,
                  "%s %s" % (route, alias[len(d):]))
    # a category that lists the bare name (files not on this machine)
    # accepts a chosen path of that name, as before
    words = build(recovery=plain,
                  categorized=dict(cats, phased_data_mtz=["phases.mtz"]))
    assert_in("map_file=%s" % plain, words)
    # and a bare name chosen is found in a category that lists a path
    slot = {"categories": ["phased_data_mtz"],
            "only_listed_categories": True}
    outside = CommandBuilder()._outside_listed_categories
    assert_false(outside("phases.mtz", slot, cats))
    assert_true(outside("other.mtz", slot, cats))
    assert_true(outside(plain, slot, cats))
    assert_false(outside(phased, slot, cats))
  finally:
    shutil.rmtree(d)


def test_pipeline_mr_priority_with_predict_and_build():
  """With a search model and a sequence, both the MR program and
  phenix.predict_and_build are offered.  A request for MR-SAD puts the
  MR program first (picard as well as Phaser: the model is placed
  first); a plain preference for molecular replacement, or none, leaves
  phenix.predict_and_build first."""
  mr_sad = {"workflow_preferences": {"use_mr_sad": True}}
  plain_mr = {"workflow_preferences": {"use_molecular_replacement": True}}
  pab = "phenix.predict_and_build"
  for session_info, program in ((CAPABLE, PICARD), ({}, PHASER)):
    for directives, expected in ((mr_sad, [program, pab]),
                                 (plain_mr, [pab, program]),
                                 ({}, [pab, program])):
      state, valid = _run_pipeline(
        session_info, models=("search.pdb",), extra=("target.seq",),
        directives=directives)
      assert_equal(valid, expected, "%s %s" % (program, directives))


def test_picard_models_of_two_and_three_digit_cycles():
  """picard's model of a cycle with a two- or three-digit number
  (picard_12.1.pdb, picard_123.1.pdb) is MR output like that of a
  one-digit cycle: a session that starts with such a model goes on to
  refinement, with no check of its placement."""
  from agent.workflow_state import _categorize_files
  names = ("picard_3.1.pdb", "picard_12.1.pdb", "picard_123.1.pdb")
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in names]
    categories = _categorize_files(files)
    placed = categories.get("phaser_output", [])
    for f in files:
      assert_in(f, placed)
      # (a placed model is not one of the models of no known kind,
      # which picard takes as search models)
      assert_not_in(f, categories.get("unclassified_pdb", []))
  finally:
    shutil.rmtree(d)
  for name in names:
    state, valid = _run_pipeline(CAPABLE, models=(name,))
    assert_equal(valid, ["phenix.refine"], name)
    assert_true(state["command"].startswith("phenix.refine "),
                "%s: %s" % (name, state.get("command")))
    assert_in(name, state["command"])


def test_stop_after_picard_directive():
  """A stop after MR ("Stop after phaser", or a directive naming
  picard) holds for the MR program of the client: it runs first
  (picard, or Phaser for a client without picard), and after its
  success the session stops.  The rule-based extraction reads "stop
  after picard" as before picard: no stop (AS_BEFORE_PICARD)."""
  from agent.directive_extractor import extract_directives_simple
  after_mr = extract_directives_simple("Stop after phaser")
  assert_equal(after_mr["stop_conditions"].get("after_program"), PHASER)
  assert_true(after_mr["stop_conditions"].get("stop_after_requested"))
  for advice in ("Stop after picard", "Run picard then stop",
                 "Do not stop after picard", "run picard"):
    assert_equal(extract_directives_simple(advice), {}, advice)
  advice = "Solve the structure by MR and stop after it"
  for info, program, written in (
      (CAPABLE, PICARD, ("picard_2.1.pdb",)),
      ({}, PHASER, ("PHASER.1.pdb", "PHASER.1.mtz"))):
    state, valid = _run_pipeline(
      dict(info), user_advice=advice, directives=after_mr)
    assert_true(state["command"].startswith(program + " "),
                state.get("command"))
    assert_false(state.get("stop"), program)
    history = [{"cycle_number": 2, "program": program,
                "command": "%s beta_blip.mtz beta_processed.pdb "
                           "blip_processed.pdb" % program,
                "result": "SUCCESS: done"}]
    state, valid = _run_pipeline(
      dict(info), user_advice=advice, history=history, extra=written,
      directives=after_mr)
    assert_equal(valid, ["STOP"], program)
    assert_true(state.get("stop") is True, program)


def test_pipeline_plain_mr_before_processing_predicted_model():
  """With a predicted model and no sequence, a preference for molecular
  replacement puts the MR program (picard as well as Phaser) ahead of
  phenix.process_predicted_model; without the preference the processing
  comes first in the list.  With or without it the program chosen by
  the rules is the MR program: picard for a client that runs it, Phaser
  for any other."""
  process = "phenix.process_predicted_model"
  plain_mr = {"workflow_preferences": {"use_molecular_replacement": True}}
  for info, program in ((CAPABLE, PICARD), ({}, PHASER)):
    for directives, expected in ((plain_mr, [program, process]),
                                 ({}, [process, program])):
      state, valid = _run_pipeline(dict(info), models=("beta_predicted.pdb",),
                                   directives=directives)
      assert_equal(valid, expected, "%s %s" % (program, directives))
      assert_equal(state["intent"].get("program"), program,
                   str(directives))
      assert_true(state["command"].startswith(program + " "),
                  "%s: %s" % (directives, state.get("command")))


def test_picard_command_all_sequence_files():
  """Every sequence file present reaches picard's command (the client
  merges them into one file)."""
  sequences = ("beta.seq", "blip.seq", "chain_a.seq", "chain_b.seq")
  cmd = _build_plain_named(
    PICARD, None,
    names=("beta_blip.mtz", "beta.pdb", "blip.pdb") + sequences)
  words = cmd.split()
  assert_equal(words[0], "phenix.voyager.picard")
  assert_equal(sorted(w for w in words if w.endswith(".seq")),
               sorted(sequences))


def test_picard_recovered_label():
  """A label chosen by error recovery for the data file reaches picard
  under picard's own parameter name; a recovery recorded for another
  program only does not."""
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in ("multi.mtz", "beta.pdb")]
    cats = _categorize_files(files)
    for scope, expected in (([], True), ([PICARD], True),
                            ([PHASER], False)):
      ctx = CommandContext(
        cycle_number=2, experiment_type="xray", resolution=3.0,
        best_files={}, rfree_mtz=None, categorized_files=cats,
        workflow_state="xray_analyzed", history=[], llm_files=None,
        llm_strategy=None, recovery_strategies={files[0]: {
          "flags": {}, "program_scope": scope, "selected_label": "I2",
          "selected_label_pair": "I2,SIGI2"}},
        directives={}, log=lambda m: None, files_local=True,
        client_capabilities=["voyager_mr"])
      cmd = CommandBuilder().build(PICARD, files, ctx) or ""
      assert_true(cmd.startswith("phenix.voyager.picard "), cmd)
      assert_equal("phasertng.labin.labels=I2" in cmd.split(), expected,
                   "%s: %s" % (scope, cmd))
      assert_not_in("hklin", cmd)
  finally:
    shutil.rmtree(d)


def test_registry_list_slots_appended_input():
  """ProgramRegistry.build_command with list_slots: an input named there
  gets each file of its list, also when the input has no place in the
  command template and is appended with its flag (AutoSol's partial
  model); not named there, it gets the first file only."""
  from agent.program_registry import ProgramRegistry
  r = ProgramRegistry()
  files = {"data_mtz": "d.mtz", "sequence": "s.fa",
           "partial_model": ["a.pdb", "b.pdb"]}
  for list_slots, expected in (
      (set(["partial_model"]), ["partpdb_file=a.pdb", "partpdb_file=b.pdb"]),
      (None, ["partpdb_file=a.pdb"])):
    cmd = r.build_command("phenix.autosol", dict(files), {},
                          list_slots=list_slots)
    assert_equal([w for w in cmd.split() if w.startswith("partpdb_file=")],
                 expected, cmd)


def test_from_state_passes_client_capabilities():
  """CommandContext.from_state gives the builder the client's
  capabilities from session_info: a client that merges sequence files
  gets both sequence files for AutoBuild, any other client one."""
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  with _relative_folder() as d:
    files = [_write(d, n) for n in ("beta_blip.mtz", "picard_2.1.pdb",
                                    "a.seq", "b.seq")]
    cats = _categorize_files(files)
    for info, n_seq in (({"client_capabilities": ["merge_sequence_files"]},
                         2),
                        ({"client_capabilities": []}, 1), ({}, 1)):
      state = {"cycle_number": 3, "history": [], "directives": {},
               "session_resolution": 3.0,
               "session_info": dict(info, experiment_type="xray"),
               "workflow_state": {"categorized_files": cats,
                                  "state": "xray_has_model",
                                  "experiment_type": "xray"}}
      ctx = CommandContext.from_state(state)
      cmd = CommandBuilder().build("phenix.autobuild", files, ctx) or ""
      assert_true(cmd.startswith("phenix.autobuild "), cmd)
      assert_equal(len([w for w in shlex.split(cmd)
                        if w.startswith("seq_file=")]), n_seq,
                   "%s: %s" % (info, cmd))


def test_gui_picard_folder_of_the_cycle_is_used():
  """When the stored paths of a picard cycle no longer exist and two
  job folders hold a file of the same name (sub_01_voyager.picard and
  sub_02_voyager.picard), the files of cycle 2 are found in the folder
  numbered 2."""
  from agent.session import AgentSession
  d = plain_tmpdir()
  try:
    session = AgentSession(session_dir=d)
    paths = {}
    for name in ("sub_01_voyager.picard", "sub_02_voyager.picard"):
      os.makedirs(os.path.join(d, name))
      paths[name] = os.path.join(d, name, "picard_2.1.pdb")
      with open(paths[name], "w", encoding="utf-8") as f:
        f.write(_ATOMS + "REMARK written in %s\n" % name)
    cycle = {"cycle_number": 2, "program": PICARD,
             "result": "SUCCESS: done",
             "output_files": ["/gone/sub_02_voyager.picard/picard_2.1.pdb"]}
    session.data["cycles"] = [cycle]
    expected = paths["sub_02_voyager.picard"]
    assert_equal(session._discover_cycle_outputs(cycle), [expected])
    found = [f for f in session.get_available_files()
             if os.path.basename(f) == "picard_2.1.pdb"]
    assert_equal(found, [expected])
    with open(found[0], encoding="utf-8") as f:
      assert_in("REMARK written in sub_02_voyager.picard", f.read())
  finally:
    shutil.rmtree(d)


def test_generated_plans_keep_picard_in_the_mr_stage():
  """The MR stage of the generated plans mr_refine and mr_sad names
  picard with Phaser: with the stage's directives a client that runs
  picard still gets picard (a stage naming Phaser alone would be a
  request for Phaser), any other client Phaser."""
  from agent.plan_generator import generate_plan, plan_to_directives
  from knowledge.plan_schema import merge_directives
  for template, advice, names in (
      ("mr_refine", "Solve by MR and refine", ("data.mtz", "model.pdb")),
      ("mr_sad", "Solve by MR-SAD", ("data.mtz", "model.pdb", "seq.fa"))):
    plan = generate_plan(
      available_files=["/data/" + n for n in names], user_advice=advice)
    assert_equal(plan.template_id, template)
    while plan.current_stage().id != "molecular_replacement":
      plan.advance()
    directives, warnings = merge_directives(plan_to_directives(plan), {})
    prefer = directives["workflow_preferences"]["prefer_programs"]
    assert_in(PICARD, prefer, template)
    assert_in(PHASER, prefer, template)
    for info, program in ((CAPABLE, PICARD), ({}, PHASER)):
      state, valid = _run_pipeline(dict(info), directives=dict(directives))
      assert_equal(valid, [program], template)
      assert_true(state["command"].startswith(program + " "),
                  "%s: %s" % (template, state.get("command")))


def test_picard_tfz_of_the_last_selected_solution():
  """A picard log with two solution blocks: the z-score of the last
  selected solution is the tfz, and picard's LLG, R-factor and space
  group are those of the last block too.  With that tfz the plan's MR
  stage goes on (with the first one's value, below the gate, the plan
  would stop)."""
  from knowledge.metric_patterns import extract_metrics_for_program
  from agent.plan_generator import generate_plan
  from agent.gate_evaluator import GateEvaluator
  from agent import thinking_agent as ta
  first = _PICARD_LOG
  for last_value, first_value in (
      ("zscore=12.50", "zscore=1.50"), ("LLG = 612", "LLG = -20"),
      ("R-factor = 41.83/", "R-factor = 60.00/"),
      ("sg = P3221", "sg = P3121"),
      # (the client's summary line has the space group too and, as the
      # later line, is the one read)
      ("space_group=P3221", "space_group=P3121")):
    assert_equal(first.count(last_value), 1, last_value)
    first = first.replace(last_value, first_value)
  log = first + _PICARD_LOG
  assert_equal(log.count("PICARD SELECTED SOLUTION"), 2)
  metrics = extract_metrics_for_program(log, PICARD)
  assert_equal(metrics.get("tfz"), 12.5)
  assert_equal(metrics.get("picard_llg"), 612.0)
  assert_equal(metrics.get("picard_r_factor"), 41.83)
  assert_equal(metrics.get("space_group"), "P3221")
  # (the first block alone gives its own values)
  alone = extract_metrics_for_program(first, PICARD)
  assert_equal((alone.get("tfz"), alone.get("picard_llg"),
                alone.get("picard_r_factor"), alone.get("space_group")),
               (1.5, -20.0, 60.0, "P3121"))
  if ta.StructureModel is None or ta.ValidationHistory is None:
    return

  def gate(analysis):
    plan = generate_plan(
      available_files=["/data/data.mtz", "/data/model.pdb"],
      user_advice="Solve by MR and refine")
    while plan.current_stage().id != "molecular_replacement":
      plan.advance()
    plan.mark_stage_started(2)
    history = [{"cycle_number": 1, "program": "phenix.xtriage",
                "analysis": {}},
               {"cycle_number": 2, "program": PICARD,
                "analysis": dict(analysis)}]
    sm, vh = ta._update_structure_model(
      {"cycle_number": 3, "history": history}, None, {}, "phenix.refine",
      {})
    plan.record_stage_cycle(program_name=PICARD, structure_model=sm,
                            cycle_number=2)
    return GateEvaluator().evaluate(plan, sm, vh, 3).action
  assert_equal(gate(metrics), "advance")
  assert_equal(gate(dict(metrics, tfz=1.5)), "stop")


def test_not_done_mr_requirement_with_picard_alone():
  """A requirement "not_done: mr" is not met once either MR program has
  run, also for a context that has only the flag of picard."""
  from agent.workflow_engine import WorkflowEngine
  check = WorkflowEngine()._check_requirements
  block = {"requires": [{"not_done": "mr"}]}
  for context, expected in (({"picard_done": True}, False),
                            ({"phaser_done": True}, False),
                            ({"mr_done": True}, False),
                            ({"refine_done": True}, True), ({}, True)):
    assert_equal(check(block, context), expected, str(context))


def test_picard_summary_is_an_mr_summary():
  """The program of a log summary that names picard is read as the MR
  program ("phaser" there), like a summary that names Phaser."""
  from analysis.state_extractor import _detect_program_from_summary
  for summary, expected in (
      ("PICARD SELECTED SOLUTION: zscore=12.50 poses=2", "phaser"),
      ("Phaser found one solution", "phaser"),
      ("No program is named here", "unknown")):
    assert_equal(_detect_program_from_summary(summary), expected, summary)


def test_excluded_full_path_is_left_out_of_a_file_list():
  """A file the user excludes by a path with its folder (directives
  file_preferences exclude) is left out of the files collected for an
  input that takes several: AutoBuild's sequence files and picard's
  search models.  The command without it passes VALIDATE."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  xtriage = {"cycle_number": 1, "program": "phenix.xtriage",
             "command": "phenix.xtriage data.mtz",
             "result": "SUCCESS: done"}
  picard = {"cycle_number": 2, "program": PICARD,
            "command": "phenix.voyager.picard data.mtz beta_processed.pdb",
            "result": "SUCCESS: done"}
  try:
    with _relative_folder() as d:
      for program, history, names, listed in (
          ("phenix.autobuild", [xtriage, picard],
           ("data.mtz", "beta_processed.pdb", "picard_2.1.pdb", "a.seq",
            "b.seq"), ("a.seq", "b.seq")),
          (PICARD, [xtriage],
           ("data.mtz", "beta_processed.pdb", "blip_processed.pdb"),
           ("beta_processed.pdb", "blip_processed.pdb"))):
        sub = os.path.join(d, "case_%d" % len(history))
        os.makedirs(sub)
        files = [_write(sub, n) for n in names]
        for excluded in (None,) + listed:
          directives = {}
          if excluded:
            directives = {"file_preferences": {
              "exclude": [os.path.join(sub, excluded)]}}
          state = {
            "log_text": "", "history": history, "available_files": files,
            "guidelines": "", "user_advice": "", "session_resolution": 3.0,
            "session_info": {
              "experiment_type": "xray", "client_protocol_version": CURRENT_PROTOCOL_VERSION,
              "client_capabilities": ["voyager_mr", "merge_sequence_files"]},
            "abort_on_red_flags": False, "abort_on_warnings": False,
            "cycle_number": len(history) + 1, "directives": directives,
            "bad_inject_params": {}}
          state = gn.perceive(state)
          assert_in(program, state["workflow_state"]["valid_programs"])
          state["intent"] = {"program": program, "strategy": {}, "files": {}}
          state = gn.validate(gn.build(state))
          case = "%s without %s: %s" % (program, excluded,
                                        state.get("command"))
          assert_equal(state.get("validation_error"), None, case)
          words = [w.split("=")[-1]
                   for w in shlex.split(state["command"])]
          assert_equal(sorted(os.path.basename(w) for w in words
                              if os.path.basename(w) in listed),
                       sorted(n for n in listed if n != excluded), case)
  finally:
    gn.set_rules_only_mode(saved)


def _predicted_input_session(d, names):
  """A session in folder d with the files named, whose inputs are
  native.mtz (locked for its R-free flags) and a predicted model
  (a search model: there is no model in use yet)."""
  from agent.session import AgentSession
  paths = dict((n, _write(d, n)) for n in
               ("native.mtz", "beta_predicted.pdb") + tuple(names))
  session = AgentSession(session_dir=d)
  session.data["original_files"] = [paths["native.mtz"],
                                    paths["beta_predicted.pdb"]]
  session.best_files.evaluate_file(
    paths["native.mtz"], cycle=0, metrics={"has_rfree_flags": True},
    stage="original_data_mtz")
  session.best_files.evaluate_file(
    paths["beta_predicted.pdb"], cycle=0, metrics=None, stage=None)
  session.set_rfree_mtz(paths["native.mtz"], 0)
  assert_equal(session.best_files.best.get("model"), None)
  return session, paths


def _start_picard_cycle(session, paths, number):
  session.start_cycle(number)
  session.record_decision(number, program=PICARD, command="%s %s %s" % (
    PICARD, paths["native.mtz"], paths["beta_predicted.pdb"]))


def test_picard_model_output_pattern_and_recording():
  """picard's output patterns in programs.yaml name its model
  (picard_<cycle>.<n>.pdb) and its data file.  The files of a folder
  that the output patterns of all programs match (what the client's
  scan of the folder finds) then hold picard's model, and recording the
  cycle with them makes that model the model in use, with the data
  written with it and the R-free lock on those data."""
  import fnmatch
  from knowledge.yaml_loader import get_all_output_file_patterns
  from knowledge.yaml_loader import get_program_outputs
  from agent import session as session_module
  own = [f.get("pattern") for f in get_program_outputs(PICARD)["files"]]
  every = get_all_output_file_patterns()
  for name in ("picard_2.1.pdb", "picard_12.1.pdb", "picard_123.1.pdb",
               "picard_2_data.mtz"):
    for patterns in (own, every):
      assert_true([p for p in patterns if fnmatch.fnmatch(name, p)], name)
  for name in ("native.mtz", "beta_predicted.pdb"):
    assert_false([p for p in every if fnmatch.fnmatch(name, p)], name)
  # (the tracker leaves out a file whose path has one of its
  # intermediate patterns, as a temporary folder's path can, e.g. /tmp:
  # that rule is switched off here)
  tracker = session_module.BestFilesTracker
  saved = tracker._is_intermediate_file
  tracker._is_intermediate_file = lambda self, path: False
  d = plain_tmpdir()
  try:
    session, p = _predicted_input_session(
      d, ("picard_2.1.pdb", "picard_2_data.mtz"))
    _start_picard_cycle(session, p, 2)
    scanned = sorted(
      path for path in p.values() if [
        pattern for pattern in every
        if fnmatch.fnmatch(os.path.basename(path), pattern)])
    session.record_result(
      2, "SUCCESS: Command completed without errors\n"
      "PICARD SELECTED SOLUTION: zscore=12.50 poses=2 space_group=P3221 "
      "model=picard_2.1.pdb", output_files=scanned)
    assert_in(p["picard_2.1.pdb"],
              session.data["cycles"][-1].get("output_files", []))
    best = session.get_best_files_dict()
    assert_equal(best.get("model"), p["picard_2.1.pdb"])
    assert_equal(best.get("data_mtz"), p["picard_2_data.mtz"])
    assert_equal(session.get_rfree_mtz(), p["picard_2_data.mtz"])
  finally:
    shutil.rmtree(d)
    tracker._is_intermediate_file = saved


def test_rewritten_data_without_its_model_change_nothing():
  """picard's data file without the model written with it leaves the
  data in use and the R-free lock as they were: when a run was
  interrupted before the model was copied (found again on a restart),
  and when a cycle's files hold its model next to the data file of
  another cycle only."""
  from agent import session as session_module
  from agent.session import AgentSession
  tracker = session_module.BestFilesTracker
  saved = tracker._is_intermediate_file
  tracker._is_intermediate_file = lambda self, path: False
  try:
    # interrupted: the data file is there, no model is in use
    d = plain_tmpdir()
    try:
      session, p = _predicted_input_session(d, ("picard_1_data.mtz",))
      _start_picard_cycle(session, p, 1)
      session.data["cycles"][-1]["output_files"] = [p["picard_1_data.mtz"]]
      session.save()
      again = AgentSession(session_dir=d)
      again._rebuild_best_files_from_cycles()
      assert_equal(again.best_files.best.get("model"), None)
      assert_equal(again.get_best_files_dict().get("data_mtz"),
                   p["native.mtz"])
      assert_equal(again.get_rfree_mtz(), p["native.mtz"])
    finally:
      shutil.rmtree(d)
    # the model of cycle 2 with the data file of cycle 1 only
    d = plain_tmpdir()
    try:
      session, p = _predicted_input_session(
        d, ("picard_1_data.mtz", "picard_2.1.pdb"))
      _start_picard_cycle(session, p, 2)
      session.record_result(2, "SUCCESS: done", output_files=[
        p["picard_2.1.pdb"], p["picard_1_data.mtz"]])
      assert_equal(session.data["cycles"][-1].get("result"),
                   "SUCCESS: done")
      best = session.get_best_files_dict()
      assert_equal(best.get("model"), p["picard_2.1.pdb"])
      assert_equal(best.get("data_mtz"), p["native.mtz"])
      assert_equal(session.get_rfree_mtz(), p["native.mtz"])
    finally:
      shutil.rmtree(d)
  finally:
    tracker._is_intermediate_file = saved


def test_thinking_after_picard():
  """A picard run is a step the thinking agent looks at, as a Phaser run
  is: after it the assessment is made, and an assessment to stop with
  a classified reason (stop_reason_code) stops the session.  After a step it does not look at, no assessment is
  asked for.  (The reply of the LLM is supplied here.)"""
  from agent import thinking_agent as ta
  assert_true(ta.should_think({"history": [{"program": PICARD}]}))
  assert_true(ta.should_think({"history": [{"program": PHASER}]}))
  assert_false(ta.should_think(
    {"history": [{"program": "phenix.molprobity"}]}))
  asked = []

  def reply(state, system_msg, user_msg):
    asked.append(1)
    return json.dumps({"analysis": "The MR solution is wrong.",
                       "confidence": "high", "action": "stop",
                       "stop_reason_code": "NO_SOLUTION_FOUND",
                       "guidance": ""})
  saved = ta._call_thinking_llm
  ta._call_thinking_llm = reply
  try:
    for program, stops in ((PICARD, True), ("phenix.molprobity", False)):
      del asked[:]
      state = {
        "thinking_level": "basic", "log_text": "", "log_analysis": {},
        "history": [{"program": program, "status": "OK"}],
        "session_info": {"experiment_type": "xray"},
        "workflow_state": {"state": "xray_has_model"}, "cycle_number": 3,
        "user_advice": "", "strategy_memory": {}, "provider": "google",
        "debug_log": [], "stop": False, "stop_reason": None,
        "expert_assessment": {}}
      result = ta.run_think_node(state)
      assert_equal(len(asked), 1 if stops else 0, program)
      assert_equal(bool(result.get("stop")), stops, program)
      assert_equal(result.get("command"), "STOP" if stops else None,
                   program)
  finally:
    ta._call_thinking_llm = saved


def test_flag_value_checked_against_the_data_written_with_the_model():
  """A test_flag_value set for the data file that picard's data replaced
  is checked against picard's data, as against the locked file when the
  locked file replaces the data file: one with which phenix.refine finds
  no flags there is removed and the user is told; one that works stays."""
  import shutil, tempfile
  from agent.command_builder import CommandBuilder, CommandContext
  from tests.tst_rfree_lock_flag_settings import _write_files, TEST_FLAG
  folder = tempfile.mkdtemp(prefix="tst_mr_routing_flags_")
  try:
    paths = _write_files(folder)
    if paths is None:
      print("    SKIP (cctbx not available)")
      return
    for value, removed in (("3", True), ("1", False)):
      builder = CommandBuilder()
      logs = []
      context = CommandContext(files_local=True, rfree_mtz=paths["other"],
                               log=logs.append)
      # other.mtz (flags 0 to 9) replaced by lock.mtz (flags 0 and 1),
      # here in the part of picard's data
      strategy = builder._drop_flag_settings_of_replaced_data(
        {TEST_FLAG: value}, context, [paths["other"]],
        data_file=paths["lock"])
      assert_equal(TEST_FLAG not in strategy, removed, value)
      notes = builder.get_user_notes()
      if removed:
        assert_true(any(n.startswith("%s=%s was not used: %s, the data "
                                     "written with the model, is the data "
                                     "file" % (TEST_FLAG, value,
                                               paths["lock"]))
                        for n in notes), notes)
      else:
        assert_equal(notes, [])
  finally:
    shutil.rmtree(folder, ignore_errors=True)


def _picard_build_and_validate(names, llm_models=(), warnings=None):
  """BUILD and VALIDATE of a picard command for a client that runs
  picard, after xtriage, on files of these names (in this order), with
  no best files and no file chosen by the LLM, or the models named
  llm_models chosen by it.  Returns the file names of the command's
  words; the command must pass VALIDATE.  The warnings of the response
  are added to the list warnings, if given."""
  from agent import graph_nodes as gn
  saved = gn.USE_RULES_SELECTOR
  gn.set_rules_only_mode(True)
  d = plain_tmpdir()
  try:
    files = [_write(d, n) for n in names]
    state = {
      "log_text": "", "available_files": files, "guidelines": "",
      "user_advice": "", "session_resolution": 3.0,
      "history": [{"cycle_number": 1, "program": "phenix.xtriage",
                   "command": "phenix.xtriage native.mtz",
                   "result": "SUCCESS: done"}],
      "session_info": dict(CAPABLE, experiment_type="xray",
                           client_protocol_version=CURRENT_PROTOCOL_VERSION),
      "abort_on_red_flags": False, "abort_on_warnings": False,
      "cycle_number": 2, "directives": {}, "bad_inject_params": {}}
    state = gn.perceive(state)
    chosen = [f for f in files if os.path.basename(f) in llm_models]
    state["intent"] = {"program": PICARD, "strategy": {}, "files": (
      {"model": chosen if len(chosen) > 1 else chosen[0]}
      if chosen else {})}
    state["workflow_state"] = dict(state["workflow_state"],
                                   valid_programs=[PICARD])
    state = gn.validate(gn.build(state))
    assert_equal(state.get("validation_error"), None, str(names))
    if warnings is not None:
      warnings.extend(state.get("warnings") or [])
    return [os.path.basename(w) for w in shlex.split(state["command"])]
  finally:
    shutil.rmtree(d)
    gn.set_rules_only_mode(saved)


def test_picard_search_model_order():
  """The order of picard's search models when they are named plainly and
  nothing else chooses among them: the model the builder selects for
  the slot first, then the others in the order of the files (the client
  keeps the first of equally ranked alternatives, so the order
  counts)."""
  for names, expected in (
      (("beta.pdb", "blip.pdb"), ["blip.pdb", "beta.pdb"]),
      (("blip.pdb", "beta.pdb"), ["blip.pdb", "beta.pdb"]),
      (("beta.pdb", "blip.pdb", "alt_a.pdb", "alt_b.pdb"),
       ["blip.pdb", "beta.pdb", "alt_a.pdb", "alt_b.pdb"]),
      (("alt_b.pdb", "alt_a.pdb", "blip.pdb", "beta.pdb"),
       ["blip.pdb", "alt_b.pdb", "alt_a.pdb", "beta.pdb"])):
    words = _picard_build_and_validate(("native.mtz",) + names)
    assert_equal(words[:2], ["phenix.voyager.picard", "native.mtz"])
    assert_equal([w for w in words if w.endswith(".pdb")], expected,
                 str(names))


def test_picard_search_model_with_a_name_not_plain_is_left_out():
  """A further search model whose path a command line does not carry
  whole (a space, a "+", a quote) is not added to picard's models: the
  command is valid without it."""
  for odd in ("component B_processed.pdb", "component+B_processed.pdb",
              "O'Brien_processed.pdb"):
    # (also when the LLM names it, alone or with a plain one; the user
    # is told once)
    for llm_models in ((), (odd,), (odd, "beta.pdb")):
      warnings = []
      words = _picard_build_and_validate(
        ("native.mtz", "blip.pdb", "beta.pdb", odd),
        llm_models=llm_models, warnings=warnings)
      assert_equal(sorted(w for w in words if w.endswith(".pdb")),
                   ["beta.pdb", "blip.pdb"], (odd, llm_models))
      assert_equal(len([w for w in warnings if odd in w
                        and "is not given to" in w]), 1,
                   (odd, llm_models, warnings))


def test_picard_data_is_the_observed_data():
  """picard's data argument is the observed data, not an MTZ file of map
  coefficients left by an earlier step, whatever the order of the
  files (no data file is locked or chosen by the LLM here)."""
  for others in (("refine_015_001.mtz",), ("PHASER.1.mtz",),
                 ("map_coeffs_20.mtz",),
                 ("refine_015_001.mtz", "PHASER.1.mtz",
                  "map_coeffs_20.mtz")):
    for names in (("native.mtz", "beta.pdb") + others,
                  others + ("native.mtz", "beta.pdb")):
      words = _picard_build_and_validate(names)
      assert_equal(words[:3],
                   ["phenix.voyager.picard", "native.mtz", "beta.pdb"],
                   str(names))
      assert_equal([w for w in words if w.endswith(".mtz")],
                   ["native.mtz"], str(names))


def test_rewritten_data_earlier_cycle_and_unmatched_quote():
  """picard's data file is taken only with a model chosen in the same
  cycle: for a model chosen in an earlier cycle nothing changes.  A
  recorded command with an unmatched quote is still read word by word,
  so the data file it names keeps its R-free record."""
  from agent import session as session_module
  tracker = session_module.BestFilesTracker
  saved = tracker._is_intermediate_file
  tracker._is_intermediate_file = lambda self, path: False
  try:
    d = plain_tmpdir()
    try:
      session, p = _predicted_input_session(
        d, ("picard_1.1.pdb", "picard_1_data.mtz"))
      session.best_files.evaluate_file(
        p["picard_1.1.pdb"], cycle=1, metrics=None, stage="phaser_output")
      assert_equal(session.best_files.best["model"].path,
                   p["picard_1.1.pdb"])
      pair = [p["picard_1.1.pdb"], p["picard_1_data.mtz"]]
      cycle = {"cycle_number": 2, "program": PICARD,
               "command": "%s %s %s" % (PICARD, p["native.mtz"],
                                        p["beta_predicted.pdb"])}
      assert_equal(session._adopt_rewritten_data(cycle, pair), False)
      assert_equal(session.get_best_files_dict().get("data_mtz"),
                   p["native.mtz"])
      assert_equal(session.get_rfree_mtz(), p["native.mtz"])
      # (the same call for the cycle of the model takes the data)
      assert_equal(session._adopt_rewritten_data(
        dict(cycle, cycle_number=1), pair), True)
      assert_equal(session.get_best_files_dict().get("data_mtz"),
                   p["picard_1_data.mtz"])
    finally:
      shutil.rmtree(d)
    # (relative paths: the words of this command are split at
    # white space, and the folder's own name must not count)
    with _relative_folder() as d:
      session, p = _predicted_input_session(
        d, ("picard_1.1.pdb", "picard_1_data.mtz"))
      session.start_cycle(1)
      session.record_decision(
        1, program=PICARD, command="%s %s %s title='unfinished" % (
          PICARD, p["native.mtz"], p["beta_predicted.pdb"]))
      session.record_result(1, "SUCCESS: done", output_files=[
        p["picard_1.1.pdb"], p["picard_1_data.mtz"]])
      best = session.best_files.best["data_mtz"]
      assert_equal(best.path, p["picard_1_data.mtz"])
      assert_true(best.metrics.get("has_rfree_flags"),
                  "the R-free record of native.mtz is kept")
      assert_equal(session.get_rfree_mtz(), p["picard_1_data.mtz"])
      assert_in("same data and flags",
                session.data["cycles"][-1].get("rfree_mtz_note", ""))
  finally:
    tracker._is_intermediate_file = saved


def test_workflow_helpers_after_picard_and_without_models():
  """Three helpers of the workflow engine called directly.  After picard,
  as after Phaser, phenix.autosol keeps its place ahead of
  phenix.predict_and_build with a weak anomalous signal (before MR it is
  moved behind), and AutoSol's prerequisite for MR-SAD is met.  The MR
  step without a model offers no MR program."""
  from agent.workflow_engine import WorkflowEngine
  engine = WorkflowEngine()
  autosol, pab = "phenix.autosol", "phenix.predict_and_build"
  for done, expected in (({"picard_done": True}, [autosol, pab]),
                         ({"phaser_done": True}, [autosol, pab]),
                         ({}, [pab, autosol])):
    result = engine._apply_directives(
      [autosol, pab], {"workflow_preferences": {}}, "obtain_model",
      dict(done, anomalous_measurability=0.01))
    assert_equal(result, expected, str(done))
  for done, expected in (({"picard_done": True}, True),
                         ({"phaser_done": True}, True), ({}, False)):
    context = dict(done, xtriage_done=True, use_mr_sad=True)
    assert_equal(engine._check_program_prerequisites(
      autosol, context, "experimental_phasing"), expected, str(done))
  step = {"step": "molecular_replacement"}
  base = {"has_data_mtz": True, "xtriage_done": True}
  assert_equal(engine.get_valid_programs("xray", step, dict(base)),
               ["STOP"])
  assert_equal(engine.get_valid_programs(
    "xray", step, dict(base, has_model_for_mr=True)), [PHASER, PICARD])


def test_picard_registry_entries():
  """What the readers of programs.yaml give for picard: an X-ray
  program; its output metrics; and its space group as text through the
  registry's and the YAML loader's readers of a log."""
  from agent.program_registry import ProgramRegistry
  from knowledge import yaml_loader
  registry = ProgramRegistry()
  assert_in(PICARD, registry.get_programs_for_experiment("xray"))
  assert_in(PICARD, yaml_loader.get_programs_for_experiment("xray"))
  assert_not_in(PICARD, registry.get_programs_for_experiment("cryoem"))
  assert_equal(registry.get_output_metrics(PICARD),
               ["tfz", "picard_llg", "picard_r_factor"])
  assert_equal(yaml_loader.extract_metric_from_log(
    _PICARD_LOG, "space_group", PICARD), "P3221")
  assert_equal(registry.extract_metrics_from_log(
    _PICARD_LOG, PICARD).get("space_group"), "P3221")


@contextlib.contextmanager
def _files_in_a_temporary_folder_tracked():
  """The tracker leaves out files under a temporary folder, where the
  test files are: that rule is switched off, in each copy of the class
  the session code may have imported."""
  import importlib
  classes = []
  for name in ("agent.session", "agent.best_files_tracker",
               "libtbx.langchain.agent.session",
               "libtbx.langchain.agent.best_files_tracker"):
    try:
      tracker = importlib.import_module(name).BestFilesTracker
    except ImportError:
      continue
    if tracker not in classes:
      classes.append(tracker)
  saved = [c._is_intermediate_file for c in classes]
  for c in classes:
    c._is_intermediate_file = lambda self, path: False
  try:
    yield
  finally:
    for c, f in zip(classes, saved):
      c._is_intermediate_file = f


def test_removing_a_cycle_after_picard_keeps_its_data():
  """Removing cycles rebuilds the saved record of the best files
  (session_tools.rebuild_best_files).  The data picard wrote stay with
  picard's model there, as when the session is loaded; with the picard
  cycle removed too, the data and the R-free lock are the earlier ones."""
  from agent.session import AgentSession
  from agent.session_tools import remove_last_cycles

  def saved_best(data, category):
    return ((data.get("best_files") or {}).get("best") or {}).get(
      category, {}).get("path")
  with _files_in_a_temporary_folder_tracked():
    d = plain_tmpdir()
    try:
      session, p = _picard_session(d)
      job = os.path.join(d, "job_2")
      os.makedirs(job)
      refined = [_write(job, n) for n in (
        "refine_001.pdb", "refine_001.mtz", "refine_001_data.mtz")]
      session.start_cycle(2)
      session.record_decision(2, program="phenix.refine", command="%s %s %s" % (
        "phenix.refine", p["picard_1.1.pdb"], p["picard_1_data.mtz"]))
      session.record_result(2, "SUCCESS: done", output_files=refined)
      assert_equal(session.get_best_files_dict().get("model"), refined[0])
      session.save()
      with open(session.session_file, encoding="utf-8") as f:
        data = json.load(f)
      # the refinement cycle removed: picard's model with picard's data
      data, removed = remove_last_cycles(data, 1)
      assert_equal(removed, 1)
      assert_equal(saved_best(data, "model"), p["picard_1.1.pdb"])
      assert_equal(saved_best(data, "data_mtz"), p["picard_1_data.mtz"])
      assert_equal(data.get("rfree_mtz"), p["picard_1_data.mtz"])
      assert_equal(data["cycles"][-1].get("rfree_mtz_replaced"),
                   p["native.mtz"])
      # ... and the same when that session is loaded
      with open(session.session_file, "w", encoding="utf-8") as f:
        json.dump(data, f)
      again = AgentSession(session_dir=d)
      best = again.get_best_files_dict()
      assert_equal((best.get("model"), best.get("data_mtz"),
                    again.get_rfree_mtz()),
                   (p["picard_1.1.pdb"], p["picard_1_data.mtz"],
                    p["picard_1_data.mtz"]))
      # the picard cycle removed as well: the data and the lock of before
      data, removed = remove_last_cycles(data, 1)
      assert_equal(saved_best(data, "data_mtz"), p["native.mtz"])
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)
    # the data file picard wrote is gone, its model is not: the data of
    # before, a file that exists
    d = plain_tmpdir()
    try:
      session, p = _picard_session(d)
      session.start_cycle(2)
      session.record_decision(2, program="phenix.xtriage",
                              command="phenix.xtriage %s" % p["native.mtz"])
      session.record_result(2, "SUCCESS: done", output_files=[])
      os.remove(p["picard_1_data.mtz"])
      data, removed = remove_last_cycles(session.data, 1)
      assert_equal(saved_best(data, "model"), p["picard_1.1.pdb"])
      assert_equal(saved_best(data, "data_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)
    # files with picard's names among the outputs of another program:
    # the data are not taken
    d = plain_tmpdir()
    try:
      session, p = _picard_session(d, program="phenix.xtriage")
      session.start_cycle(2)
      session.record_decision(2, program="phenix.xtriage",
                              command="phenix.xtriage %s" % p["native.mtz"])
      session.record_result(2, "SUCCESS: done", output_files=[])
      data, removed = remove_last_cycles(session.data, 1)
      assert_equal(saved_best(data, "data_mtz"), p["native.mtz"])
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)


def test_uses_cycle_outputs():
  """The output files of a failed cycle are not evaluated as best
  files, as before; those of a picard cycle only with a successful
  result (also in the rebuild after cycles are removed)."""
  from agent.best_files_tracker import uses_cycle_outputs
  from agent.session_tools import remove_last_cycles
  for program, result, expected in (
      ("phenix.refine", "SUCCESS: done", True),
      ("phenix.refine", "IGNORED: input error", True),
      ("phenix.refine", "", True),
      ("phenix.refine", "FAILED: stopped", False),
      (PICARD, "SUCCESS: done", True),
      (PICARD, "IGNORED: input error", False),
      (PICARD, "", False),
      (PICARD, "FAILED: stopped", False),
      ("", "SUCCESS: done", True)):
    assert_equal(uses_cycle_outputs(program, result), expected,
                 (program, result))
  with _files_in_a_temporary_folder_tracked():
    d = plain_tmpdir()
    try:
      session, p = _picard_session(d, result="IGNORED: input error")
      for number in (2, 3):
        session.start_cycle(number)
        session.record_decision(number, program="phenix.molprobity",
                                command="phenix.molprobity a.pdb")
        session.record_result(number, "SUCCESS: done", output_files=[])
      session.save()
      with open(session.session_file, encoding="utf-8") as f:
        data = json.load(f)
      data, removed = remove_last_cycles(data, 1)
      best = (data.get("best_files") or {}).get("best") or {}
      assert_true(best.get("model", {}).get("path") != p["picard_1.1.pdb"],
                  best)
      assert_equal(best.get("data_mtz", {}).get("path"), p["native.mtz"])
      assert_equal(data.get("rfree_mtz"), p["native.mtz"])
    finally:
      shutil.rmtree(d)


def test_put_back_replaced_rfree_locks():
  """session_tools.put_back_replaced_rfree_locks: the lock becomes the
  one that the earliest removed cycle with a record of it found."""
  from agent.session_tools import put_back_replaced_rfree_locks as put_back
  first = {"rfree_mtz_locked": "b.mtz", "rfree_mtz_replaced": "a.mtz"}
  second = {"rfree_mtz_locked": "c.mtz", "rfree_mtz_replaced": "b.mtz"}
  # two moves undone; an entry that is no cycle record is passed over
  data = {"rfree_mtz": "c.mtz"}
  assert_equal(put_back(data, [None, first, second]), ["a.mtz"])
  assert_equal(data["rfree_mtz"], "a.mtz")
  # a lock taken after the removed cycles' moves is undone with them
  data = {"rfree_mtz": "later.mtz"}
  assert_equal(put_back(data, [first, second]), ["a.mtz"])
  assert_equal(data["rfree_mtz"], "a.mtz")
  # only the last move is removed
  data = {"rfree_mtz": "c.mtz"}
  assert_equal(put_back(data, [second]), ["b.mtz"])
  # the lock is already the one the cycle found
  data = {"rfree_mtz": "a.mtz"}
  assert_equal(put_back(data, [first]), [])
  assert_equal(data["rfree_mtz"], "a.mtz")
  # a cycle that moved no lock, with and without a lock in the session
  data = {"rfree_mtz": "b.mtz"}
  assert_equal(put_back(data, [{"program": "phenix.refine"}]), [])
  assert_equal(data["rfree_mtz"], "b.mtz")
  data = {"rfree_mtz": None}
  assert_equal(put_back(data, [{}]), [])
  assert_equal(data["rfree_mtz"], None)


def test_removing_a_cycle_keeps_a_lock_made_after_picard():
  """(A guard for the new rollback: removing a later cycle leaves a
  lock that a refinement took after picard.)  picard ran before any R-free flags were locked; the first
  refinement wrote the data with the flags and the lock went to that
  file.  Removing a later cycle rebuilds the best files and leaves the
  lock and the cycle records as saved: the lock does not go back to
  picard's data."""
  from agent.session import AgentSession
  from agent.session_tools import remove_last_cycles
  with _files_in_a_temporary_folder_tracked():
    d = plain_tmpdir()
    try:
      p = dict((n, _write(d, n)) for n in (
        "native.mtz", "beta.pdb", "picard_1.1.pdb", "picard_1_data.mtz"))
      job = os.path.join(d, "job_2")
      os.makedirs(job)
      refined = [_write(job, n) for n in (
        "refine_001.pdb", "refine_001.mtz", "refine_001_data.mtz")]
      session = AgentSession(session_dir=d)
      session.data["original_files"] = [p["native.mtz"], p["beta.pdb"]]
      session.start_cycle(1)
      session.record_decision(1, program=PICARD, command="%s %s %s" % (
        PICARD, p["native.mtz"], p["beta.pdb"]))
      session.record_result(1, "SUCCESS: done", output_files=[
        p["picard_1.1.pdb"], p["picard_1_data.mtz"]])
      assert_equal(session.get_best_files_dict().get("data_mtz"),
                   p["picard_1_data.mtz"])
      assert_equal(session.get_rfree_mtz(), None)
      session.start_cycle(2)
      session.record_decision(2, program="phenix.refine",
                              command="phenix.refine %s %s" % (
                                p["picard_1.1.pdb"], p["picard_1_data.mtz"]))
      session.record_result(2, "SUCCESS: done", output_files=refined)
      assert_equal(session.get_rfree_mtz(), refined[2])
      session.start_cycle(3)
      session.record_decision(3, program="phenix.molprobity",
                              command="phenix.molprobity %s" % refined[0])
      session.record_result(3, "SUCCESS: done", output_files=[])
      session.save()
      with open(session.session_file, encoding="utf-8") as f:
        data = json.load(f)
      before = json.loads(json.dumps(data["cycles"][:2]))
      data, removed = remove_last_cycles(data, 1)
      assert_equal(removed, 1)
      assert_equal(data.get("rfree_mtz"), refined[2])
      assert_equal(data["cycles"], before)
      for cycle in data["cycles"]:
        assert_not_in("rfree_mtz_replaced", cycle)
    finally:
      shutil.rmtree(d)


def test_picard_results_the_client_records():
  """picard exits 0 when it fails; the client then makes the step a
  failed one.  With results of the kind it records for that ("FAILED:"
  and picard's message), picard does not count as molecular replacement
  done.  (A failure the client takes for an input error is recorded as
  "IGNORED:", for any program; that kind is not tried here.)"""
  from agent.workflow_state import _analyze_history
  from agent.workflow_engine import _mr_done
  command = "phenix.voyager.picard d.mtz m.pdb s.seq"
  for result in (
      "FAILED: picard found no solution",
      "FAILED: picard did not end normally (stopped or crashed)",
      "FAILED: picard did not end normally (stopped or crashed): Killed",
      "FAILED: picard: could not read the result (no database)",
      "FAILED: The program failed; see its log file"):
    h = _analyze_history([
      {"program": PICARD, "command": command, "result": result}])
    assert_false(h.get("picard_done"), result)
    assert_false(_mr_done(h), result)
  h = _analyze_history([{"program": PICARD, "command": command,
                         "result": "SUCCESS: Command completed without errors"}])
  assert_true(h.get("picard_done") and _mr_done(h), h)


def test_command_after_picard_has_the_data_written_with_its_model():
  """The command for picard's model has the data file picard wrote with
  it whatever the name of the user's data file (one named
  <name>_data.mtz is in the same category and comes first in it), for
  files chosen by the rules and by the builder, with no R-free lock (a
  lock is applied after the rule); the rule leaves other choices
  alone."""
  from agent import graph_nodes as gn
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  REFINE = "phenix.refine"

  def names(command):
    return [os.path.basename(w) for w in shlex.split(command or "")
            if w.endswith((".pdb", ".mtz"))]
  d = plain_tmpdir()
  saved = gn.USE_RULES_SELECTOR
  try:
    for native in ("native_data.mtz", "native.mtz"):
      sub = os.path.join(d, native.replace(".", "_"))
      os.mkdir(sub)
      files = [_write(sub, n) for n in (
        native, "beta.pdb", "picard_2.1.pdb", "picard_2_data.mtz")]
      path = dict((os.path.basename(f), f) for f in files)
      best = {"model": path["picard_2.1.pdb"],
              "data_mtz": path["picard_2_data.mtz"]}
      # the whole path of a request: PERCEIVE, PLAN (rules), BUILD
      gn.set_rules_only_mode(True)
      history = [
        {"cycle_number": 1, "program": "phenix.xtriage",
         "command": "phenix.xtriage " + native, "result": "SUCCESS: done"},
        {"cycle_number": 2, "program": PICARD,
         "command": "phenix.voyager.picard %s beta.pdb" % native,
         "result": "SUCCESS: done",
         "output_files": [path["picard_2.1.pdb"],
                          path["picard_2_data.mtz"]]}]
      state = {
        "log_text": "", "history": history, "available_files": files,
        "guidelines": "", "user_advice": "", "session_resolution": 3.0,
        "session_info": dict(CAPABLE, experiment_type="xray",
                             client_protocol_version=CURRENT_PROTOCOL_VERSION, best_files=best),
        "abort_on_red_flags": False, "abort_on_warnings": False,
        "cycle_number": 3, "directives": {}, "bad_inject_params": {}}
      state = gn.build(gn.plan(gn.perceive(state)))
      assert_true((state.get("command") or "").startswith(REFINE + " "),
                  state.get("command"))
      assert_equal(names(state["command"]),
                   ["picard_2.1.pdb", "picard_2_data.mtz"], native)
      gn.set_rules_only_mode(saved)

      def command_for(program, chosen, best_files=best, directives=None,
                      extra=()):
        every = list(files) + list(extra)
        context = CommandContext(
          cycle_number=3, experiment_type="xray", resolution=3.0,
          categorized_files=_categorize_files(every),
          best_files=best_files, llm_files=chosen,
          directives=directives or {},
          client_capabilities=["voyager_mr"], log=lambda msg: None)
        return CommandBuilder().build(program, every, context)
      crossed = {"model": path["picard_2.1.pdb"], "data_mtz": path[native]}
      # files named for the command (the rules' choice arrives so)
      assert_equal(names(command_for(REFINE, dict(crossed))),
                   ["picard_2.1.pdb", "picard_2_data.mtz"], native)
      assert_equal(names(command_for("phenix.model_vs_data", dict(crossed))),
                   ["picard_2.1.pdb", "picard_2_data.mtz"], native)
      # AutoSol (MR-SAD) holds the model in its partial_model slot: the
      # data written with the model go with it there too, whatever the
      # name of the user's data file (the slot's choice within a
      # category goes by the numbers in the names)
      for other_name in ("xtal42_data.mtz", "p9_data.mtz"):
        other = _write(sub, other_name)
        seq = _write(sub, "seq.fa")
        command = command_for("phenix.autosol", {}, extra=[other, seq])
        assert_true(command.startswith("phenix.autosol "), command)
        assert_in("picard_2_data.mtz", command, other_name)
        assert_in("picard_2.1.pdb", command, other_name)
        assert_not_in(other_name, command)
        os.remove(other)
        os.remove(seq)
      # observation labels set for the file first chosen are checked
      # against picard's data: one it has is kept, one it lacks is left
      # out with a warning, and none is filled in from the inspection of
      # the first file; with and without an R-free lock on picard's data
      try:
        import libtbx.langchain.agent.mtz_inspector as inspector
      except ImportError:
        import agent.mtz_inspector as inspector
      first = {"merged_amplitudes": ["FOTHER,SIGFOTHER", "FTWO,SIGFTWO"],
               "merged_intensities": [], "rfree_label": None,
               "is_multi_array": True}
      inspected = []

      def inspect_new(file_name):
        inspected.append(file_name)
        return {"merged_amplitudes": ["FNEW,SIGFNEW"],
                "merged_intensities": [], "rfree_label": "FreeR_flag",
                "is_multi_array": False}

      def refine_with(strategy, lock=None, local=True):
        logs = []
        context = CommandContext(
          cycle_number=3, experiment_type="xray", resolution=3.0,
          categorized_files=_categorize_files(files), best_files=best,
          llm_files=dict(crossed), llm_strategy=dict(strategy),
          rfree_mtz=lock, files_local=local, mtz_inspection=first,
          client_capabilities=["voyager_mr"], log=logs.append)
        builder = CommandBuilder()
        command = builder.build(REFINE, list(files), context)
        return command, logs + ["NOTE " + n for n in builder.get_user_notes()]
      original = inspector.inspect_mtz
      inspector.inspect_mtz = inspect_new
      checked = []
      original_check = CommandBuilder._drop_flag_settings_of_replaced_data

      def check_flags(self, strategy, context, replaced, data_file=None):
        checked.append((list(replaced), data_file))
        return strategy
      CommandBuilder._drop_flag_settings_of_replaced_data = check_flags
      try:
        for lock in (None, path["picard_2_data.mtz"]):
          for key in ("obs_labels", "xray_data.labels"):
            command, logs = refine_with({key: "FOTHER,SIGFOTHER"}, lock)
            assert_equal(names(command),
                         ["picard_2.1.pdb", "picard_2_data.mtz"])
            assert_not_in("FOTHER", command)
            assert_true(any("WARNING" in m and "FOTHER,SIGFOTHER not used"
                            in m and "the data written with the model" in m
                            for m in logs), logs)
            # and the user is told which file is the data file
            assert_true(any(m.startswith("NOTE ") and "FOTHER,SIGFOTHER"
                            in m and "picard_2_data.mtz, the data written "
                            "with the model, is the data file" in m
                            for m in logs), logs)
            command, logs = refine_with({key: "FNEW,SIGFNEW"}, lock)
            assert_in("FNEW,SIGFNEW", command)
          command, logs = refine_with({}, lock)
          assert_not_in("FOTHER", command, native)
          assert_not_in("FTWO", command, native)
        # the flag settings are checked against picard's data, for the
        # file it replaced
        assert_true(checked, "flag settings not checked")
        assert_true(all(data_file and data_file.endswith("picard_2_data.mtz")
                        and replaced and not replaced[0].endswith(
                          "picard_2_data.mtz")
                        for replaced, data_file in checked), checked)
        assert_equal(set(inspected), set([path["picard_2_data.mtz"]]))
        # the new file cannot be read here (a server): a label is kept
        # with a warning, and none is filled in from the first file
        command, logs = refine_with({"obs_labels": "FOTHER,SIGFOTHER"},
                                    local=False)
        assert_in("FOTHER,SIGFOTHER", command)
        assert_true(any("kept, not checked" in m for m in logs), logs)
        command, logs = refine_with({}, local=False)
        assert_not_in("FOTHER", command)
        assert_not_in("FTWO", command)
      finally:
        inspector.inspect_mtz = original
        CommandBuilder._drop_flag_settings_of_replaced_data = (
          original_check)
      # not the session's pair: the choice stands
      for other_best in (
          {}, {"model": path["picard_2.1.pdb"]},
          {"model": path["picard_2.1.pdb"], "data_mtz": path[native]},
          {"model": path["beta.pdb"],
           "data_mtz": path["picard_2_data.mtz"]}):
        assert_equal(
          names(command_for("phenix.model_vs_data", dict(crossed),
                            best_files=other_best)),
          ["picard_2.1.pdb", native], other_best)
      # another model with the user's data: the choice stands
      assert_equal(
        names(command_for("phenix.model_vs_data",
                          {"model": path["beta.pdb"],
                           "data_mtz": path[native]})),
        ["beta.pdb", native], native)
      # a data file the user named stays, selected by the preference or
      # already named for the command; so does the choice when the user
      # excluded the file picard wrote
      # (given as a name, as a path, in other case)
      for chosen in ({"model": path["picard_2.1.pdb"]}, dict(crossed)):
        for given in (native, path[native]):
          assert_equal(
            names(command_for(
              "phenix.model_vs_data", chosen,
              directives={"file_preferences": {"data_mtz": given}})),
            ["picard_2.1.pdb", native], given)
      assert_equal(
        names(command_for(
          "phenix.model_vs_data", dict(crossed),
          directives={"file_preferences": {"data_mtz": native.upper()}})),
        ["picard_2.1.pdb", native], "a name in other case")
      mixed = _write(sub, "Other_data.mtz")
      assert_equal(
        names(command_for(
          "phenix.model_vs_data",
          {"model": path["picard_2.1.pdb"], "data_mtz": mixed},
          directives={"file_preferences": {"data_mtz": "Other_data.mtz"}},
          extra=[mixed])),
        ["picard_2.1.pdb", "Other_data.mtz"], "a file name with capitals")
      for given in ("picard_2_data.mtz", path["picard_2_data.mtz"],
                    "PICARD_2_data.mtz"):
        assert_equal(
          names(command_for(
            "phenix.model_vs_data", dict(crossed),
            directives={"file_preferences": {"exclude": [given]}})),
          ["picard_2.1.pdb", native], given)
      # picard wrote no data file (the best data are the user's): a
      # second data file named for the command stays
      second = _write(sub, "second_data.mtz")
      assert_equal(
        names(command_for(
          "phenix.model_vs_data",
          {"model": path["picard_2.1.pdb"], "data_mtz": second},
          best_files={"model": path["picard_2.1.pdb"],
                      "data_mtz": path[native]}, extra=[second])),
        ["picard_2.1.pdb", "second_data.mtz"], native)
      # map coefficients in a slot named data_mtz stay, whatever their
      # name (weighted.mtz is read as a data file by its name)
      for name in ("refine_010_001.mtz", "weighted.mtz"):
        coeffs = _write(sub, name)
        command = command_for(
          "phenix.map_correlations",
          {"model": path["picard_2.1.pdb"], "data_mtz": coeffs},
          extra=[coeffs])
        assert_in("map_coeffs_1=", command)
        assert_equal(names(command.replace("=", " ")),
                     ["picard_2.1.pdb", name], command)
  finally:
    gn.set_rules_only_mode(saved)
    shutil.rmtree(d)


def test_rewritten_data_rule_keeps_a_file_of_a_category_ranked_ahead():
  """The data written with the model do not take the place of a file
  from a category the program ranks ahead of theirs (AutoBuild takes
  phased data before observed data), or fill a slot they are excluded
  from; a file of the same or a later category is replaced."""
  from agent.command_builder import CommandBuilder, CommandContext
  builder = CommandBuilder()
  model, data = "/w/picard_2.1.pdb", "/w/picard_2_data.mtz"
  ranks = {"categories": ["phased_data_mtz", "original_data_mtz",
                          "data_mtz"]}

  class registry(object):
    def __init__(self, priorities):
      self.priorities = priorities

    def get_input_priorities(self, program, slot):
      return self.priorities

    def get_program(self, program):
      return {}

  def chosen_after(chosen, categorized, priorities=ranks, best_data=data,
                   reason="llm"):
    builder._registry = registry(priorities)
    builder._available_basenames = set(
      os.path.basename(f) for f in (model, data, chosen))
    builder._selection_details = {}
    builder._record_selection("data_mtz", chosen, reason)
    files = {"model": model, "data_mtz": chosen}
    context = CommandContext(
      best_files={"model": model, "data_mtz": best_data},
      categorized_files=categorized, log=lambda msg: None)
    changed = builder._keep_rewritten_data_with_model(
      "phenix.autobuild", files, context)
    assert_equal(changed, files["data_mtz"] != chosen)
    if changed:
      assert_equal(builder._selection_details["data_mtz"]["reason"],
                   "rewritten_data_with_model")
    return files["data_mtz"]
  saved = builder._registry
  try:
    phased = "/w/phased.mtz"
    assert_equal(chosen_after(phased, {
      "phased_data_mtz": [phased], "original_data_mtz": [data],
      "data_mtz": [phased, data]}), phased, "phased data stay")
    native = "/w/native_data.mtz"
    both = {"original_data_mtz": [native, data], "data_mtz": [native, data]}
    assert_equal(chosen_after(native, both), data, "same category")
    assert_equal(chosen_after(native, {
      "original_data_mtz": [data], "data_mtz": [native, data]}), data,
      "a later category")
    assert_equal(chosen_after(native, {}), native,
                 "the data written with the model are in no category")
    assert_equal(chosen_after(native, both, priorities={}), data,
                 "a slot without categories")
    assert_equal(chosen_after(native, both, priorities=dict(
      ranks, exclude_categories=["original_data_mtz"])), native,
      "excluded from the slot")
    assert_equal(chosen_after(native, both, reason="file_preference"),
                 native, "named by the user")
    coeffs = "/w/refine_010_001.mtz"
    assert_equal(chosen_after(coeffs, dict(
      both, map_coeffs_mtz=[coeffs]), priorities={}), coeffs,
      "a file of no category of the data written with the model")
    assert_equal(chosen_after(native, both, best_data="/w/other.mtz"),
                 native, "best data not written with the model")
    assert_equal(chosen_after(native, both,
                              best_data="/other/picard_2_data.mtz"),
                 native, "a file of that name in another folder")
  finally:
    builder._registry = saved


def test_named_picard_is_kept_with_settings_it_does_not_take():
  """A Phaser setting picard does not take (resolution, ncopies) asks
  for Phaser when no MR program is named.  A user who names picard
  (explicit program, or prefer_programs without Phaser) gets picard
  without the setting."""
  from agent.directive_extractor import validate_directives
  for settings in ({"resolution": 2.5}, {"ncopies": 2}):
    d = validate_directives(
      {"program_settings": {PHASER: dict(settings)}})
    assert_equal(d["program_settings"], {PHASER: settings})
    assert_equal(mr_routing.mr_program(dict(CAPABLE, directives=d)), PHASER)
    for named in (dict(explicit_program=PICARD),
                  dict(directives=dict(d, workflow_preferences={
                    "prefer_programs": [PICARD]}))):
      info = dict(CAPABLE, directives=d)
      info.update(named)
      assert_equal(mr_routing.mr_program(info), PICARD, str(info))
  # a setting for every program ("default") that Phaser takes and
  # picard does not asks for Phaser too: the builder gives it to
  # Phaser, as before; one Phaser does not take, or one picard takes,
  # does not
  for key, value, expected in (("component_copies", 2, PHASER),
                               ("copies", 2, PHASER),
                               ("output_root", "MYSEARCH", PHASER),
                               ("resolution", 2.5, PICARD),
                               ("nproc", 4, PICARD),
                               ("obs_labels", "F,SIGF", PICARD)):
    d = validate_directives({"program_settings": {"default": {key: value}}})
    assert_equal(mr_routing.mr_program(dict(CAPABLE, directives=d)),
                 expected, key)
  d = validate_directives({"program_settings": {
    "default": {"component_copies": 2}}})
  state, valid = _run_pipeline(CAPABLE, directives=d)
  assert_true(state["command"].startswith("phenix.phaser "),
              state["command"])
  assert_in("phaser.search_copies=2", state["command"])
  state, valid = _run_pipeline(dict(CAPABLE, explicit_program=PICARD),
                               directives=d)
  assert_true(state["command"].startswith("phenix.voyager.picard "),
              state["command"])
  # "2 copies in the ASU" is written as default.copies, which Phaser
  # is given as its copy number (default_settings_for_phaser)
  d = validate_directives({"program_settings": {"default": {"copies": 2}}})
  for si in ({}, CAPABLE):
    state, valid = _run_pipeline(si, directives=d)
    assert_true(state["command"].startswith("phenix.phaser "),
                (si, state["command"]))
    assert_in("phaser.search_copies=2", state["command"])
  # (a value that is no settings is passed over)
  assert_equal(mr_routing.mr_program(dict(CAPABLE, directives={
    "program_settings": {"default": 3, PHASER: None}})), PICARD)
  # through PERCEIVE and BUILD: picard's command, without the setting
  d = validate_directives({"program_settings": {PHASER: {"ncopies": 2}},
                           "workflow_preferences": {
                             "prefer_programs": [PICARD]}})
  state, valid = _run_pipeline(CAPABLE, user_advice="Solve with picard",
                               directives=d)
  assert_true(state["command"].startswith("phenix.voyager.picard "),
              state["command"])
  assert_not_in("ncopies", state["command"])


def test_a_model_the_user_chose_is_not_widened():
  """A search model chosen in file_preferences is picard's only model,
  as it is Phaser's; without a choice every search model is given."""
  models = ("beta_processed.pdb", "gamma_processed.pdb",
            "blip_processed.pdb")
  chosen = {"file_preferences": {"model": "beta_processed.pdb"}}
  for info, program in ((CAPABLE, "phenix.voyager.picard"),
                        ({}, "phenix.phaser")):
    state, valid = _run_pipeline(info, user_advice="Solve by MR",
                                 directives=dict(chosen), models=models)
    words = [os.path.basename(w) for w in state["command"].split()]
    assert_equal(words[0], program, state["command"])
    assert_in("beta_processed.pdb", words, state["command"])
    assert_not_in("gamma_processed.pdb", words, state["command"])
    assert_not_in("blip_processed.pdb", words, state["command"])
  state, valid = _run_pipeline(CAPABLE, user_advice="Solve by MR",
                               models=models)
  words = [os.path.basename(w) for w in state["command"].split()]
  for name in models:
    assert_in(name, words, state["command"])
  # the user chose one model and the LLM names the other: picard gets
  # one model (no other is added)
  for llm in ({"model": "blip.pdb"}, {"model": "beta.pdb"}, None):
    cmd = _build_plain_named(
      PICARD, llm, directives={"file_preferences": {"model": "beta.pdb"}})
    assert_equal(len([w for w in cmd.split() if w.endswith(".pdb")]), 1,
                 cmd)
  # a chosen model with a name a command does not carry whole is still
  # the only one: no note that it is left out, and the selection record
  # names it alone
  state, valid = _run_pipeline(
    CAPABLE, user_advice="Solve by MR",
    directives={"file_preferences": {"model": "alpha+1_processed.pdb"}},
    models=("alpha+1_processed.pdb", "beta_processed.pdb"))
  words = [os.path.basename(w) for w in state["command"].split()]
  assert_in("alpha+1_processed.pdb", words, state["command"])
  assert_not_in("beta_processed.pdb", words, state["command"])
  assert_equal(state.get("warnings") or [], [])
  record = [l for l in state.get("debug_log") or []
            if l.startswith("BUILD_PROVENANCE:   file model ")]
  assert_equal(len(record), 1, record)
  assert_not_in("beta_processed.pdb", record[0])
  assert_not_in("category_multiple", record[0])


def test_program_written_sequence_files_keys():
  """The "sequence" category tells the client that sequence files a
  program wrote are not inputs, except seq_from_model.fa (phenix
  phenix_ai/utilities.py reads the two keys); the validator accepts
  them."""
  import yaml
  from agent.yaml_tools import _validate_file_categories
  with io.open(os.path.join(
      os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
      "knowledge", "file_categories.yaml"), encoding="utf-8") as f:
    categories = yaml.safe_load(f)
  sequence = categories["sequence"]
  assert_true(sequence.get("program_written_files_are_not_inputs") is True,
              sequence)
  assert_in("seq_from_model.fa", sequence.get("program_written_inputs"))
  issues = [i for i in _validate_file_categories(categories)
            if "program_written" in i[1]]
  assert_equal(issues, [])


def test_mr_done_removal_only_for_a_client_that_runs_picard():
  """After MR has succeeded, the removal of both MR programs (whatever
  added them: here the plan's un-run lead program) is made for a client
  that declares voyager_mr; any other client is offered what it was
  before."""
  history = [{"cycle_number": 2, "program": PHASER,
              "command": "phenix.phaser beta_blip.mtz beta_processed.pdb",
              "result": "SUCCESS: done"}]
  removed = "PERCEIVE: MR already done; removed the MR programs"
  plan = {"plan_has_pending_stages": True}
  state, valid = _run_pipeline(
    dict(plan, plan_current_unrun_lead_program=PHASER),
    user_advice="Solve by MR", history=history)
  assert_in(PHASER, valid)
  log = state.get("debug_log") or []
  assert_false(any(l.startswith(removed) for l in log), log)
  state, valid = _run_pipeline(
    dict(CAPABLE, plan_current_unrun_lead_program=PICARD, **plan),
    user_advice="Solve by MR", history=history)
  assert_not_in(PHASER, valid)
  assert_not_in(PICARD, valid)
  log = state.get("debug_log") or []
  assert_true(any(l.startswith(removed) for l in log), log)


def test_a_plan_naming_both_mr_programs_is_no_choice():
  """prefer_programs with both MR programs (a plan's MR stage, merged
  into the directives in expert mode) is no choice between them: a
  Phaser setting or Phaser as the explicit program still gets Phaser,
  with the setting in the command."""
  from agent.plan_generator import generate_plan, plan_to_directives
  from knowledge.plan_schema import merge_directives
  plan = generate_plan(
    available_files=["/data/data.mtz", "/data/model.pdb"],
    user_advice="Solve by MR and refine")
  while plan.current_stage().id != "molecular_replacement":
    plan.advance()
  for user, explicit in (
      ({}, PHASER),
      ({"program_settings": {PHASER: {"component_copies": 2}}}, None)):
    merged, warnings = merge_directives(plan_to_directives(plan),
                                        dict(user))
    prefer = merged["workflow_preferences"]["prefer_programs"]
    assert_in(PICARD, prefer)
    assert_in(PHASER, prefer)
    info = dict(CAPABLE, directives=merged, explicit_program=explicit)
    assert_equal(mr_routing.mr_program(info), PHASER, str(user))
    state, valid = _run_pipeline(dict(CAPABLE, explicit_program=explicit),
                                 directives=merged)
    assert_true(state["command"].startswith("phenix.phaser "),
                state["command"])
    if user:
      assert_in("phaser.search_copies=2", state["command"])
  # with no request for Phaser the plan's list leaves picard
  merged, warnings = merge_directives(plan_to_directives(plan), {})
  assert_equal(mr_routing.mr_program(dict(CAPABLE, directives=merged)),
               PICARD)


def test_capability_is_read_from_a_list():
  """client_capabilities that is not a list declares nothing (a string
  that holds the name, a number)."""
  for caps in ("voyager_mr", "no_voyager_mr", 3, None, {"voyager_mr": 1}):
    assert_true(not mr_routing.client_supports_picard(
      {"client_capabilities": caps}), str(caps))
  for caps in (["voyager_mr"], ("merge_sequence_files", "voyager_mr")):
    assert_true(mr_routing.client_supports_picard(
      {"client_capabilities": caps}), str(caps))


def test_picard_name_from_an_llm_directive_is_known():
  """The word "picard" from an LLM directive is the program's name."""
  from agent.directive_extractor import _fix_program_name
  assert_equal(_fix_program_name("picard"), PICARD)
  assert_equal(_fix_program_name("voyager.picard"), PICARD)


def test_obtain_model_offers_no_mr_after_picard():
  """In the step that obtains a model, neither MR program is offered once
  picard has run ("not_done: mr" in workflows.yaml), also for a context
  that has only the flag of picard."""
  from agent.workflow_engine import WorkflowEngine
  engine = WorkflowEngine()
  base = {"has_data_mtz": True, "has_model_for_mr": True,
          "xtriage_done": True}
  step = {"step": "obtain_model"}
  valid = engine.get_valid_programs("xray", step, dict(base))
  assert_in(PHASER, valid)
  assert_in(PICARD, valid)
  for done in ({"picard_done": True}, {"phaser_done": True},
               {"picard_done": True, "mr_done": True}):
    valid = engine.get_valid_programs("xray", step, dict(base, **done))
    assert_not_in(PHASER, valid, str(done))
    assert_not_in(PICARD, valid, str(done))


@contextlib.contextmanager
def _llm_reply(reply):
  """PLAN with an LLM that gives reply (a dict) to every call."""
  from agent import graph_nodes as gn
  class llm(object):
    def invoke(self, messages):
      return json.dumps(reply)
  saved = gn.get_planning_llm, gn.set_rules_only_mode, gn.USE_RULES_SELECTOR
  gn.get_planning_llm = lambda provider=None: (llm(), None)
  gn.set_rules_only_mode = lambda value: None
  gn.USE_RULES_SELECTOR = False
  try:
    yield
  finally:
    gn.get_planning_llm, gn.set_rules_only_mode, gn.USE_RULES_SELECTOR = saved


def test_routing_offers_what_was_offered_before_picard():
  """For a client without the capability picard is only removed: no
  Phaser is put in its place where Phaser is not offered (before
  xtriage, after MR, after a later step), also when the routing itself
  fails; then a capable client is not offered Phaser after MR either."""
  from agent import graph_nodes as gn
  phaser_ok = {"cycle_number": 2, "program": PHASER,
               "command": "phenix.phaser beta_blip.mtz beta_processed.pdb",
               "result": "SUCCESS: done"}
  refine_ok = {"cycle_number": 3, "program": "phenix.refine",
               "command": "phenix.refine PHASER.1.pdb beta_blip.mtz",
               "result": "SUCCESS: done"}
  for si in ({"explicit_program": PICARD},
             {"plan_current_unrun_lead_program": PICARD}):
    state, valid = _run_pipeline(si, user_advice="Solve by MR",
                                 xtriage=False)
    assert_not_in(PICARD, valid, si)
    assert_not_in(PHASER, valid, si)
    assert_true(state["command"].startswith("phenix.xtriage "),
                (si, state["command"]))
  stop = {"stop_conditions": {"after_program": PICARD,
                              "stop_after_requested": True}}
  state, valid = _run_pipeline({}, history=[phaser_ok, refine_ok],
                               directives=stop,
                               extra=("PHASER.1.pdb",))
  # (the directive is read as before picard, when picard was no known
  # program: taken out, not rewritten)
  assert_not_in("after_program", state["directives"]["stop_conditions"])
  assert_true(any("taken out of the directives" in l
                  for l in state["debug_log"]))
  assert_true(state["command"].startswith("phenix.refine "),
              state["command"])
  for si in ({}, {"plan_current_unrun_lead_program": PHASER}):
    state, valid = _run_pipeline(si, history=[phaser_ok],
                                 directives=stop, extra=("PHASER.1.pdb",))
    assert_true(state["command"].startswith("phenix.refine "),
                (si, state.get("command")))
  state, valid = _run_pipeline({}, directives=stop, xtriage=False)
  assert_false((state.get("command") or "").startswith(PHASER),
               state.get("command"))
  # an LLM naming picard for such a client: the choice is handled as
  # before picard (the first program offered), not mapped to Phaser
  # (with the strategy the LLM gave kept, as for any program not offered)
  given = {"obs_labels": "FOBS,SIGFOBS", "nproc": 16}
  with _llm_reply({"program": PICARD, "reasoning": "MR", "files": {},
                   "strategy": dict(given)}):
    state, valid = _run_pipeline({}, extra=("seq.fa",))
  assert_equal(valid[:2], ["phenix.predict_and_build", PHASER])
  assert_equal(state["intent"]["strategy"], given)
  first = [p for p in valid if p != "STOP"][0]
  assert_true(state["command"].startswith(first + " "),
              (valid, state["command"]))
  assert_false(any("PLAN: MR routing" in l for l in state["debug_log"]))
  # the routing fails: picard is removed, nothing put in its place
  routing = gn._mr_routing()
  saved = routing.gate_mr_programs, routing.gate_program
  def broken(*args, **kwds):
    raise RuntimeError("no routing")
  routing.gate_mr_programs = routing.gate_program = broken
  try:
    skip = {"workflow_preferences": {"skip_programs": [PHASER]}}
    state, valid = _run_pipeline({"explicit_program": PICARD},
                                 directives=skip)
    assert_true(any("MR routing skipped" in l for l in state["debug_log"]))
    assert_not_in(PICARD, valid)
    assert_not_in(PHASER, valid)
    assert_false((state.get("command") or "").startswith("phenix.phaser"),
                 state.get("command"))
    for si in ({"explicit_program": PICARD},
               dict(CAPABLE, explicit_program=PICARD)):
      state, valid = _run_pipeline(si, history=[phaser_ok],
                                   extra=("PHASER.1.pdb",))
      assert_not_in(PHASER, valid, si)
      assert_true(state["command"].startswith("phenix.refine "),
                  (si, state["command"]))
    # BUILD given picard where neither is offered: no command
    built = gn.build(dict(
      state, command="", debug_log=[],
      intent={"program": PICARD, "strategy": {}, "files": {}}))
    assert_equal(built["command"], "")
    assert_in("not offered", built["validation_error"])
  finally:
    routing.gate_mr_programs, routing.gate_program = saved
  # one gate failing at a time, for a capable client: MR still runs
  for name, expected in (("gate_mr_programs", PHASER),
                         ("gate_program", PICARD)):
    saved_gate = getattr(routing, name)
    setattr(routing, name, broken)
    try:
      state, valid = _run_pipeline(CAPABLE, user_advice="Solve by MR")
    finally:
      setattr(routing, name, saved_gate)
    assert_true(state["command"].startswith(expected + " "),
                (name, valid, state.get("command")))


def test_llm_mr_choice_for_a_capable_client():
  """A capable client whose LLM names Phaser runs picard (the MR program
  offered), not the first other program offered; with a model the user
  chose, picard gets one model, also when the LLM names two."""
  with _llm_reply({"program": PHASER, "reasoning": "MR", "files": {},
                   "strategy": {}}):
    state, valid = _run_pipeline(CAPABLE, user_advice="Solve by MR",
                                 extra=("seq.fa",))
  assert_in(PICARD, valid)
  assert_true(state["command"].startswith(PICARD + " "),
              state["command"])
  assert_true(any("PLAN: MR routing" in l for l in state["debug_log"]))
  prefs = {"file_preferences": {"model": "beta_processed.pdb"}}
  with _llm_reply({"program": PICARD, "reasoning": "MR",
                   "files": {"model": "blip_processed.pdb",
                             "pdb_file": "beta_processed.pdb"},
                   "strategy": {}}):
    state, valid = _run_pipeline(CAPABLE, user_advice="Solve by MR",
                                 directives=prefs)
  command = state["command"]
  assert_true(command.startswith(PICARD + " "), command)
  assert_equal(len([w for w in shlex.split(command)
                    if w.endswith("_processed.pdb")]), 1, command)


def test_directives_naming_picard_for_a_client_that_cannot_run_it():
  """For a client that cannot run picard, directives naming picard are
  read as before picard (validate_directives dropped an unknown
  program): taken out; for a capable client they are kept."""
  f = mr_routing.directives_without_picard
  d = {"stop_conditions": {"after_program": PICARD,
                           "stop_after_requested": True},
       "workflow_preferences": {"prefer_programs": [PICARD],
                                "skip_programs": [PICARD, "phenix.refine"]},
       "program_settings": {PHASER: {"nproc": 4}}}
  out, gone = f(d)
  assert_equal(out, {"stop_conditions": {"stop_after_requested": True},
                     "workflow_preferences": {
                       "skip_programs": ["phenix.refine"]},
                     "program_settings": {PHASER: {"nproc": 4}}})
  assert_equal(sorted(gone), ["after_program", "prefer_programs",
                              "skip_programs"])
  assert_equal(d["stop_conditions"]["after_program"], PICARD, "not changed")
  out, gone = f({"stop_conditions": {"start_with_program": PICARD}})
  assert_equal((out, gone), ({}, ["start_with_program"]))
  same = {"stop_conditions": {"after_program": PHASER}}
  assert_true(f(same)[0] is same)
  assert_equal(f(None), (None, []))
  prefer = {"workflow_preferences": {"prefer_programs": [PICARD]}}
  state, valid = _run_pipeline({}, directives=prefer)
  assert_not_in("workflow_preferences", state["directives"])
  state, valid = _run_pipeline(CAPABLE, directives=prefer)
  assert_equal(state["directives"]["workflow_preferences"],
               {"prefer_programs": [PICARD]})


def test_a_routing_failure_after_mr_brings_no_mr_back():
  """For a capable client after a successful picard, a routing function
  that fails does not bring Phaser back, and a stop after Phaser is met
  (the MR-done rules need no routing call)."""
  from agent import graph_nodes as gn
  picard_ok = {"cycle_number": 2, "program": PICARD,
               "command": "phenix.voyager.picard beta_blip.mtz "
                          "beta_processed.pdb blip_processed.pdb",
               "result": "SUCCESS: done"}
  routing = gn._mr_routing()
  def broken(*args, **kwds):
    raise RuntimeError("no routing")
  saved = routing.gate_mr_programs
  routing.gate_mr_programs = broken
  try:
    for si in (dict(CAPABLE, explicit_program=PHASER),
               dict(CAPABLE, plan_current_unrun_lead_program=PHASER)):
      state, valid = _run_pipeline(si, history=[picard_ok],
                                   extra=("picard_2.1.pdb",))
      assert_not_in(PHASER, valid, si)
      assert_true(state["command"].startswith("phenix.refine "),
                  (si, state["command"]))
  finally:
    routing.gate_mr_programs = saved
  saved = routing.gate_program
  routing.gate_program = broken
  try:
    stop = {"stop_conditions": {"after_program": PHASER,
                                "stop_after_requested": True}}
    state, valid = _run_pipeline(CAPABLE, history=[picard_ok],
                                 directives=stop, extra=("picard_2.1.pdb",))
  finally:
    routing.gate_program = saved
  assert_equal(state["directives"]["stop_conditions"]["after_program"],
               PICARD)
  # (the stop is met: only STOP is offered, as without the failure)
  assert_equal(valid, ["STOP"])
  assert_true(state["intent"].get("stop"), state["intent"])


def test_build_with_an_empty_list_of_programs():
  """BUILD reads an empty list of programs offered as offering nothing:
  no MR program is put in place of the chosen one, also when the
  routing fails."""
  from agent import graph_nodes as gn
  state, valid = _run_pipeline(CAPABLE, user_advice="Solve by MR")
  ws = dict(state["workflow_state"], valid_programs=[])
  def build(program, si):
    return gn.build(dict(state, command="", debug_log=[], workflow_state=ws,
                         session_info=dict(state["session_info"], **si),
                         intent={"program": program, "strategy": {},
                                 "files": {}}))
  built = build(PHASER, CAPABLE)
  assert_equal(built["command"], "")
  assert_in("is not offered", built["validation_error"])
  routing = gn._mr_routing()
  saved = routing.gate_program
  def broken(*args, **kwds):
    raise RuntimeError("no routing")
  routing.gate_program = broken
  try:
    for si in (CAPABLE, {"client_capabilities": []}):
      built = build(PICARD, si)
      assert_equal(built["command"], "", si)
      assert_in("not offered", built["validation_error"])
  finally:
    routing.gate_program = saved


def _write_two_array_mtz(path):
  """An MTZ file with merged (IMEAN) and anomalous (I(+), I(-))
  intensities, as categorization reads it (mtz_array_info)."""
  from cctbx import crystal, miller
  from cctbx.array_family import flex
  symmetry = crystal.symmetry(unit_cell=(50, 60, 70, 90, 90, 90),
                              space_group_symbol="P212121")
  merged_set = miller.build_set(symmetry, anomalous_flag=False,
                                d_min=8.0)
  n = merged_set.size()
  merged = miller.array(merged_set, flex.double(n, 100.0),
                        flex.double(n, 2.0))
  merged.set_observation_type_xray_intensity()
  anom_set = miller.build_set(symmetry, anomalous_flag=True, d_min=8.0)
  m = anom_set.size()
  anom = miller.array(anom_set, flex.double(m, 100.0), flex.double(m, 2.0))
  anom.set_observation_type_xray_intensity()
  dataset = merged.as_mtz_dataset(column_root_label="IMEAN")
  dataset.add_miller_array(anom, column_root_label="I")
  dataset.mtz_object().write(path)


def test_picard_labels_from_the_array_list_in_build():
  """BUILD's label injection (mtz_array_info in the categorized files)
  includes picard beside Phaser.  With a real data file holding merged
  and anomalous intensities, the graph's categorization records no
  mtz_array_info, so neither Phaser (on master, and for a client
  without the capability now) nor picard is given labels: picard is
  given what Phaser was."""
  from agent import graph_nodes as gn
  state, valid = _run_pipeline(CAPABLE, user_advice="Solve by MR")
  assert_true(state["command"].startswith(PICARD + " "), state["command"])
  assert_not_in("labin", state["command"])
  ws = dict(state["workflow_state"])
  cat = dict(ws.get("categorized_files") or {})
  data = [f for f in state["available_files"] if f.endswith(".mtz")][0]
  cat["data_mtz"] = [data]
  cat["mtz_array_info"] = {data: {"merged": "IOBS,SIGIOBS",
                                  "anomalous": "I(+),SIGI(+),I(-),SIGI(-)"}}
  ws["categorized_files"] = cat
  built = gn.build(dict(state, command="", debug_log=[], workflow_state=ws,
                        intent={"program": PICARD, "strategy": {},
                                "files": {}}))
  assert_in("phasertng.labin.labels=IOBS,SIGIOBS ", built["command"] + " ")
  try:
    import cctbx.miller  # noqa: F401 (the real file needs cctbx)
  except ImportError:
    print("  SKIP: real two-array MTZ part (cctbx unavailable)")
    return
  old, v = _run_pipeline({}, user_advice="Solve by MR",
                         write_data=_write_two_array_mtz)
  assert_true(old["command"].startswith(PHASER + " "), old["command"])
  assert_not_in("labels", old["command"])
  state, valid = _run_pipeline(CAPABLE, user_advice="Solve by MR",
                               write_data=_write_two_array_mtz)
  assert_true(state["command"].startswith(PICARD + " "), state["command"])
  assert_not_in("labels", state["command"])


def test_picard_takes_the_sequence_file_the_user_chose():
  """With file_preferences naming a sequence file, picard gets one
  sequence file, the one selected for the slot (as Phaser does for a
  client without the capability), not every sequence file; without a
  preference, every sequence file."""
  seqs = ("a.seq", "b.seq")
  def seq_words(state):
    return [os.path.basename(w) for w in shlex.split(state["command"])
            if w.endswith(".seq")]
  for caps in (["voyager_mr"], ["voyager_mr", "merge_sequence_files"]):
    state, valid = _run_pipeline({"client_capabilities": caps},
                                 user_advice="Solve by MR", extra=seqs)
    assert_true(state["command"].startswith(PICARD + " "), state["command"])
    assert_equal(sorted(seq_words(state)), ["a.seq", "b.seq"])
    for chosen in seqs:
      prefs = {"file_preferences": {"sequence": chosen}}
      state, valid = _run_pipeline({"client_capabilities": caps},
                                   user_advice="Solve by MR", extra=seqs,
                                   directives=prefs)
      old, v = _run_pipeline({}, user_advice="Solve by MR", extra=seqs,
                             directives=prefs)
      assert_true(old["command"].startswith(PHASER + " "), old["command"])
      assert_equal(seq_words(state), seq_words(old), (caps, chosen))
      assert_equal(len(seq_words(state)), 1)


def test_mr_done_stop_with_the_routing_off_or_failing():
  """For a capable client, a stop after either MR program is met once
  MR has succeeded, also with the routing off or its switch failing."""
  picard_ok = {"cycle_number": 2, "program": PICARD,
               "command": "phenix.voyager.picard beta_blip.mtz "
                          "beta_processed.pdb blip_processed.pdb",
               "result": "SUCCESS: done"}
  phaser_ok = {"cycle_number": 2, "program": PHASER,
               "command": "phenix.phaser beta_blip.mtz beta_processed.pdb",
               "result": "SUCCESS: done"}
  from agent import graph_nodes as gn
  routing = gn._mr_routing()  # (the module the graph uses)
  saved = routing._program_entry
  def off(name):
    d = dict(saved(name))
    if name == PICARD:
      d["routing_enabled"] = False
    return d
  def broken(name):
    raise RuntimeError("no switch")
  for entry in (off, broken):
    for hist, asked, met in ((picard_ok, PHASER, PICARD),
                             (phaser_ok, PICARD, PHASER),
                             (picard_ok, PICARD, PICARD)):
      stop = {"stop_conditions": {"after_program": asked,
                                  "stop_after_requested": True}}
      routing._program_entry = entry
      try:
        state, valid = _run_pipeline(CAPABLE, history=[hist],
                                     directives=stop,
                                     extra=("picard_2.1.pdb",
                                            "PHASER.1.pdb"))
      finally:
        routing._program_entry = saved
      case = (entry.__name__, hist["program"], asked)
      assert_equal(state["directives"]["stop_conditions"].get(
        "after_program"), met, case)
      assert_equal(valid, ["STOP"], case)
  # with the routing off, other directives naming picard are taken
  # out, and the stop met is kept
  stop = {"stop_conditions": {"after_program": PICARD,
                              "stop_after_requested": True},
          "workflow_preferences": {"prefer_programs": [PICARD]}}
  routing._program_entry = off
  try:
    state, valid = _run_pipeline(CAPABLE, history=[picard_ok],
                                 directives=stop, extra=("picard_2.1.pdb",))
  finally:
    routing._program_entry = saved
  assert_not_in("workflow_preferences", state["directives"])
  assert_equal(state["directives"]["stop_conditions"]["after_program"],
               PICARD)
  assert_equal(valid, ["STOP"])


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
