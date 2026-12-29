"""Regression test: Option 2a reactive-deviation HOLD in record_stage_cycle.

Bug (beta-blip AIAgent_21): the refine_rebuild_placed plan put model_rebuilding
active after refinement, but at cycle 3 the LLM ran phenix.molprobity (validate
first).  molprobity matched a LATER stage (validation), so plan_schema's catch-up
advanced PAST model_rebuilding (marking it complete, 0 cycles) — abandoning the
rebuild the user requested; autobuild never ran.

Fix (Option 2a): record_stage_cycle HOLDS a single reactive deviation.  When the
off-plan program matches a later stage but the CURRENT stage is must-run-and-un-run
(cycles_used == 0, lead program not run, criteria unmet) and its
reactive_deviations < 1, it does NOT advance — it counts one reactive_deviation
and keeps the stage active, so the next cycle runs the stage's lead program.  On a
SECOND reactive deviation the guard is exhausted and the normal catch-up proceeds
(no infinite hold).

These tests drive the REAL StructurePlan/StageDef + the real GateEvaluator
(loaded for _criteria_met).  2-space indent.
"""

from __future__ import absolute_import, division, print_function

import os
import sys
import types
import importlib.util

_HERE = os.path.dirname(os.path.abspath(__file__))


def _load_plan_schema():
  """Load StructurePlan/StageDef.  Prefer package import; fall back to env path.
  Also loads the real gate_evaluator so _criteria_met evaluates criteria instead
  of falling back to its 'treat as met' degradation."""
  try:
    from libtbx.langchain.knowledge.plan_schema import StructurePlan
    from libtbx.langchain.knowledge.plan_schema import StageDef
    return StructurePlan, StageDef
  except Exception:
    pass
  ps_path = os.environ.get("PLAN_SCHEMA_PY")
  ge_path = os.environ.get("GATE_EVALUATOR_PY")
  if not ps_path:
    for cand in (
        os.path.join(_HERE, "plan_schema.py"),
        os.path.join(_HERE, "..", "knowledge", "plan_schema.py"),
    ):
      if os.path.isfile(cand):
        ps_path = cand
        break
  if not ps_path or not os.path.isfile(ps_path):
    return None, None
  # Best-effort: load gate_evaluator under agent.gate_evaluator so the lazy
  # import in _criteria_met resolves; if unavailable, _criteria_met degrades to
  # "treat as met" (no hold) — tests that need a hold will skip.
  if ge_path and os.path.isfile(ge_path):
    if "agent" not in sys.modules:
      m = types.ModuleType("agent")
      m.__path__ = [os.path.dirname(ge_path)]
      sys.modules["agent"] = m
    spec_ge = importlib.util.spec_from_file_location(
      "agent.gate_evaluator", ge_path)
    ge = importlib.util.module_from_spec(spec_ge)
    sys.modules["agent.gate_evaluator"] = ge
    try:
      spec_ge.loader.exec_module(ge)
    except Exception:
      pass
  if "knowledge" not in sys.modules:
    m = types.ModuleType("knowledge")
    m.__path__ = [os.path.dirname(ps_path)]
    sys.modules["knowledge"] = m
  spec = importlib.util.spec_from_file_location(
    "knowledge.plan_schema", ps_path)
  ps = importlib.util.module_from_spec(spec)
  sys.modules["knowledge.plan_schema"] = ps
  try:
    spec.loader.exec_module(ps)
  except Exception:
    return None, None
  return ps.StructurePlan, ps.StageDef


_SP, _SD = _load_plan_schema()


class _SM(object):
  """Minimal StructureModel stand-in with get_metric()."""
  def __init__(self, r_free):
    self._r_free = r_free

  def get_metric(self, name):
    if name == "r_free":
      return self._r_free
    return None

  def __getattr__(self, n):
    return None


def _make_plan():
  stages = [
    _SD(id="refinement", programs=["phenix.refine"],
        success_criteria={"r_free": "<0.25"}),
    _SD(id="model_rebuilding",
        programs=["phenix.autobuild", "phenix.refine"],
        success_criteria={"r_free": "<0.30"},
        skip_if="r_free < 0.28", max_cycles=2),
    _SD(id="final_refinement", programs=["phenix.refine"],
        success_criteria={"r_free": "<0.22"}),
    _SD(id="validation", programs=["phenix.molprobity"]),
  ]
  p = _SP(goal="t", stages=stages,
          template_id="refine_rebuild_placed")
  p.current_stage_index = 1
  p.stages[1].status = "active"
  return p


_SESS = {"cycles": [
  {"program": "phenix.xtriage", "result": "SUCCESS"},
  {"program": "phenix.refine", "result": "SUCCESS"},
]}


def _hold_supported():
  """The hold needs _criteria_met to evaluate a goal: where the gate
  evaluator cannot be loaded it treats every goal as met, and no stage is
  held.  This asks that question and not whether the hold fires: asked of
  the hold itself, the tests below were skipped whenever the hold was
  broken, and could not fail."""
  if _SP is None:
    return False
  plan_schema = sys.modules[_SP.__module__]
  stage = _SD(id="goal", programs=["phenix.refine"],
              success_criteria={"r_free": "<0.30"})
  return plan_schema._criteria_met(stage, _SM(0.326)) is False


def test_first_reactive_deviation_holds():
  if _SP is None:
    print("  (skip) plan_schema not loadable")
    return
  if not _hold_supported():
    print("  (skip) _criteria_met degraded (gate_evaluator unavailable)")
    return
  p = _make_plan()
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.326),
                       session_data=dict(_SESS), cycle_number=3)
  assert p.current_stage().id == "model_rebuilding", \
    "stage should be HELD active, got %r" % p.current_stage().id
  assert p.stages[1].cycles_used == 0, "lead un-run; must not count a cycle"
  assert p.stages[1].reactive_deviations == 1


def test_second_reactive_deviation_catches_up():
  if _SP is None or not _hold_supported():
    print("  (skip)")
    return
  p = _make_plan()
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.326),
                       session_data=dict(_SESS), cycle_number=3)
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.326),
                       session_data=dict(_SESS), cycle_number=4)
  cur = p.current_stage()
  assert cur is None or cur.id == "validation", \
    "2nd deviation should catch up, got %r" % (cur.id if cur else None)


def test_no_hold_when_lead_already_ran():
  if _SP is None:
    print("  (skip)")
    return
  p = _make_plan()
  sess = {"cycles": [
    {"program": "phenix.refine", "result": "SUCCESS"},
    {"program": "phenix.autobuild", "result": "SUCCESS"},
  ]}
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.326),
                       session_data=sess, cycle_number=3)
  cur = p.current_stage()
  assert cur is None or cur.id == "validation", \
    "lead already ran -> should advance, got %r" % (cur.id if cur else None)


def test_no_hold_when_criteria_met():
  if _SP is None:
    print("  (skip)")
    return
  p = _make_plan()
  # r_free 0.20 meets <0.30 -> _criteria_met True -> no hold
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.20),
                       session_data=dict(_SESS), cycle_number=3)
  cur = p.current_stage()
  assert cur is None or cur.id == "validation", \
    "criteria met -> should advance, got %r" % (cur.id if cur else None)


def test_reactive_deviations_round_trips_through_serialization():
  if _SP is None:
    print("  (skip)")
    return
  p = _make_plan()
  p.stages[1].reactive_deviations = 1
  d = p.to_dict()
  p2 = _SP.from_dict(d)
  assert p2.stages[1].reactive_deviations == 1, \
    "reactive_deviations must survive to_dict/from_dict"
  # Backward-compat: a stage dict missing the field deserializes to 0.
  d2 = p.to_dict()
  for s in d2["stages"]:
    s.pop("reactive_deviations", None)
  p3 = _SP.from_dict(d2)
  assert p3.stages[1].reactive_deviations == 0, \
    "missing field must default to 0"


def test_holds_with_empty_history():
  """Regression: the lead-ran check must NOT treat an empty history as 'lead
  already ran' (an earlier version used a helper that returned True on an empty
  list).  With no successes in history, autobuild has not run -> HOLD."""
  if _SP is None:
    print("  (skip)")
    return
  p = _make_plan()
  if p.current_stage() is None:
    return
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.326),
                       session_data={"cycles": []}, cycle_number=3)
  # Only meaningful when _criteria_met can evaluate (gate_evaluator present).
  if not _hold_supported():
    print("  (skip) _criteria_met degraded")
    return
  assert p.current_stage().id == "model_rebuilding", \
    "empty history must still HOLD, got %r" % p.current_stage().id


def test_no_hold_when_lead_variant_ran():
  """A variant of the lead (phenix.autobuild_denmod) counts as the lead
  (phenix.autobuild) having run -> no hold."""
  if _SP is None:
    print("  (skip)")
    return
  p = _make_plan()
  sess = {"cycles": [
    {"program": "phenix.refine", "result": "SUCCESS"},
    {"program": "phenix.autobuild_denmod", "result": "SUCCESS"},
  ]}
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.326),
                       session_data=sess, cycle_number=3)
  cur = p.current_stage()
  assert cur is None or cur.id == "validation", \
    "lead variant ran -> should advance, got %r" % (cur.id if cur else None)


def _ligand_plan():
  """The stages of "Refine and fit ligand (X-ray)" from the refinement on,
  with the refinement active after one cycle."""
  stages = [
    _SD(id="refinement", programs=["phenix.refine"],
        success_criteria={"r_free": "<0.30"}, max_cycles=5),
    _SD(id="ligand_fitting", programs=["phenix.ligandfit"],
        success_criteria={"ligand_cc": ">0.7"}, max_cycles=1),
    _SD(id="final_refinement", programs=["phenix.refine"],
        success_criteria={"r_free": "<0.25"}, max_cycles=3),
    _SD(id="ligand_validation", programs=["phenix.polder"],
        max_cycles=1),
    _SD(id="validation", programs=["phenix.molprobity"], max_cycles=1),
  ]
  p = _SP(goal="t", stages=stages, template_id="refine_placed_ligand")
  p.current_stage_index = 0
  p.stages[0].status = "active"
  p.stages[0].cycles_used = 1
  return p


def _statuses(plan):
  return [(s.id, s.status) for s in plan.stages]


def test_a_stage_between_is_held_not_abandoned():
  """The sequence of the live run "Refine this model and then fit the
  ATP ligand" (whether it is what happened there is not established):
  the refinement reached its goal, the gate had not seen that yet (it
  reads results up to the cycle before), and the next program was
  MolProbity.
  The walk to the validation stage must stop at the ligand stage, which
  has not run, and hold it."""
  if _SP is None or not _hold_supported():
    print("  (skip)")
    return
  p = _ligand_plan()
  sess = dict(_SESS)
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.279),
                       session_data=sess, cycle_number=3)
  assert p.current_stage().id == "ligand_fitting", p.current_stage().id
  assert _statuses(p) == [
    ("refinement", "complete"), ("ligand_fitting", "active"),
    ("final_refinement", "pending"), ("ligand_validation", "pending"),
    ("validation", "pending")], _statuses(p)
  held = p.stages[1]
  assert held.cycles_used == 0, "the side cycle is no cycle of the stage"
  assert held.reactive_deviations == 1
  assert p.stages[0].reactive_deviations == 0
  assert p.stages[4].cycles_used == 0, "MolProbity ran as a side cycle"
  events = sess.get("plan_deviations", [])
  assert len(events) == 1, events
  assert (events[0]["from_stage"], events[0]["to_stage"]) == (
    "refinement", "ligand_fitting"), events
  # what the next request says: the stage's program
  d = p.to_directives()
  assert d["stop_conditions"]["after_program"] == "phenix.ligandfit", d
  assert d["workflow_preferences"]["prefer_programs"] == [
    "phenix.ligandfit"], d


def test_a_stage_between_is_held_once():
  """A second program of a later stage is not held again: the stage that
  was held is then given up as before (failed, abandoned by deviation),
  and so is every later one that did not meet its goal."""
  if _SP is None or not _hold_supported():
    print("  (skip)")
    return
  p = _ligand_plan()
  sess = dict(_SESS)
  for cycle in (3, 4):
    p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.279),
                         session_data=sess, cycle_number=cycle)
  assert _statuses(p) == [
    ("refinement", "complete"), ("ligand_fitting", "failed"),
    ("final_refinement", "failed"), ("ligand_validation", "complete"),
    ("validation", "active")], _statuses(p)
  assert p.stages[1].failure_reason == "abandoned_by_deviation"
  assert p.stages[4].cycles_used == 1
  assert [(e["from_stage"], e["to_stage"])
          for e in sess["plan_deviations"]] == [
    ("refinement", "ligand_fitting"), ("ligand_fitting", "validation")]


def test_a_stage_between_is_not_held_when_it_need_not_run():
  """The stages the walk passes are held by the rule of the current
  stage and by nothing more: not when the lead program has run (also as
  a variant), not when the goal is met, not when the stage has no goal,
  not when it was held before."""
  if _SP is None or not _hold_supported():
    print("  (skip)")
    return
  def landing(change, history=None, r_free=0.279):
    p = _ligand_plan()
    change(p)
    sess = {"cycles": list(_SESS["cycles"]) + (history or [])}
    p.record_stage_cycle("phenix.molprobity", structure_model=_SM(r_free),
                         session_data=sess, cycle_number=3)
    return p
  ran = [{"program": "phenix.ligandfit", "result": "SUCCESS"}]
  failed = [{"program": "phenix.ligandfit", "result": "FAILED"}]
  cases = [
    ("the lead program has run", lambda p: None, ran, "validation"),
    ("the lead program failed", lambda p: None, failed, "ligand_fitting"),
    ("held before",
     lambda p: setattr(p.stages[1], "reactive_deviations", 1), None,
     "validation"),
    ("no goal",
     lambda p: setattr(p.stages[1], "success_criteria", {}), None,
     "validation"),
    ("has run a cycle",
     lambda p: setattr(p.stages[1], "cycles_used", 1), None,
     "validation"),
    ("no program",
     lambda p: setattr(p.stages[1], "programs", []), None,
     "validation"),
    ("skipped before",
     lambda p: setattr(p.stages[1], "status", "skipped"), None,
     "validation"),
  ]
  for label, change, history, expected in cases:
    p = landing(change, history)
    assert p.current_stage().id == expected, (
      label, p.current_stage().id)
  # the goal of the stage between is met
  p = _ligand_plan()
  p.stages[1].success_criteria = {"r_free": "<0.30"}
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.279),
                       session_data=dict(_SESS), cycle_number=3)
  assert p.current_stage().id == "validation", p.current_stage().id
  assert p.stages[1].status == "complete"


def test_the_stage_of_the_program_itself_is_entered():
  """The hold is for stages between: the stage the program belongs to
  is entered and the program counts as its cycle, although that stage
  is un-run and its goal is not met."""
  if _SP is None or not _hold_supported():
    print("  (skip)")
    return
  p = _ligand_plan()
  sess = dict(_SESS)
  p.record_stage_cycle("phenix.ligandfit", structure_model=_SM(0.279),
                       session_data=sess, cycle_number=3)
  assert p.current_stage().id == "ligand_fitting"
  assert p.stages[1].cycles_used == 1
  assert p.stages[1].reactive_deviations == 0
  assert [(e["from_stage"], e["to_stage"])
          for e in sess["plan_deviations"]] == [
    ("refinement", "ligand_fitting")]


def test_nothing_is_held_where_the_stage_left_missed_its_goal():
  """The hold of the next stage is for one case: the stage the plan
  leaves had reached its goal.  A stage that is given up (its goal not
  met, no goal, or nothing known about the model) takes the stages
  between with it, as before."""
  if _SP is None or not _hold_supported():
    print("  (skip)")
    return
  # the control: goal met at 0.279 (< 0.30), the ligand stage is held
  p = _ligand_plan()
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.279),
                       session_data=dict(_SESS), cycle_number=3)
  assert p.current_stage().id == "ligand_fitting"
  # goal not met
  p = _ligand_plan()
  sess = dict(_SESS)
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.326),
                       session_data=sess, cycle_number=3)
  assert _statuses(p) == [
    ("refinement", "failed"), ("ligand_fitting", "failed"),
    ("final_refinement", "failed"), ("ligand_validation", "complete"),
    ("validation", "active")], _statuses(p)
  assert p.stages[1].reactive_deviations == 0
  assert [(e["from_stage"], e["to_stage"])
          for e in sess["plan_deviations"]] == [
    ("refinement", "validation")]
  # at the edge: the goal is tested as the gate tests it (0.30 less
  # 1.5 percent), so 0.297 has not reached it and 0.294 has
  for r_free, expected in ((0.297, "validation"),
                           (0.294, "ligand_fitting")):
    p = _ligand_plan()
    p.record_stage_cycle("phenix.molprobity", structure_model=_SM(r_free),
                         session_data=dict(_SESS), cycle_number=3)
    assert p.current_stage().id == expected, (r_free,
                                              p.current_stage().id)
  # the stage left has no goal
  p = _ligand_plan()
  p.stages[0].success_criteria = {}
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.279),
                       session_data=dict(_SESS), cycle_number=3)
  assert p.current_stage().id == "validation", p.current_stage().id
  # nothing is known about the model
  p = _ligand_plan()
  p.record_stage_cycle("phenix.molprobity", structure_model=None,
                       session_data=dict(_SESS), cycle_number=3)
  assert p.current_stage().id == "validation", p.current_stage().id


def test_only_the_next_stage_is_held():
  """The stage held is the one the plan should have been in: the next
  one.  A later un-run stage is passed as before."""
  if _SP is None or not _hold_supported():
    print("  (skip)")
    return
  p = _ligand_plan()
  # the next stage need not run (its lead program has run), the one
  # after has never run and has a goal it has not met
  p.stages[3].success_criteria = {"polder_cc": ">0.8"}
  sess = {"cycles": list(_SESS["cycles"]) + [
    {"program": "phenix.ligandfit", "result": "SUCCESS"}]}
  p.record_stage_cycle("phenix.molprobity", structure_model=_SM(0.279),
                       session_data=sess, cycle_number=3)
  assert p.current_stage().id == "validation", p.current_stage().id
  assert p.stages[3].status == "failed"
  assert p.stages[3].reactive_deviations == 0


_TESTS = [
  test_first_reactive_deviation_holds,
  test_second_reactive_deviation_catches_up,
  test_no_hold_when_lead_already_ran,
  test_no_hold_when_criteria_met,
  test_holds_with_empty_history,
  test_no_hold_when_lead_variant_ran,
  test_reactive_deviations_round_trips_through_serialization,
  test_a_stage_between_is_held_not_abandoned,
  test_a_stage_between_is_held_once,
  test_a_stage_between_is_not_held_when_it_need_not_run,
  test_the_stage_of_the_program_itself_is_entered,
  test_nothing_is_held_where_the_stage_left_missed_its_goal,
  test_only_the_next_stage_is_held,
]


def run_all_tests():
  for fn in _TESTS:
    fn()
  print("All %d tests passed." % len(_TESTS))
  return True


if __name__ == "__main__":
  p = f = 0
  for fn in _TESTS:
    try:
      fn()
      print("  PASS: %s" % fn.__name__)
      p += 1
    except AssertionError as e:
      print("  FAIL: %s -- %s" % (fn.__name__, e))
      f += 1
  print("\n%d passed, %d failed" % (p, f))
  if f:
    sys.exit(1)
