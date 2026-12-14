"""
The THINK node runs at the advanced and expert levels.

Fault: run_think_node used model_path and diag_parts in its diagnostic
block for the advanced and expert levels without defining them (the two
definitions were lost when the block was opened to the expert level).  The
NameError was caught by the node's own "never crash" handler, so at both
levels the node returned the state unchanged every time: no expert
assessment, no strategy memory, no structure model and no validation
history ever reached the session ("No structure model available" in the
report).

This test runs the real node (PERCEIVE, THINK) after one refinement, with a
stand-in for the LLM, and checks that the node finishes without an error
and returns what it is there to return.  At the basic level, which does not
use the block, the node ran before and runs now.  2-space indent.
"""

from __future__ import absolute_import, division, print_function

import json

try:
  from libtbx.langchain.agent import graph_nodes, thinking_agent
  from libtbx.langchain.agent.contract import normalize_session_info
except ImportError:
  from agent import graph_nodes, thinking_agent
  from agent.contract import normalize_session_info


GUIDE = {
  "analysis": "The refinement finished; R-free is still high.",
  "confidence": "medium", "action": "guide_step",
  "guidance": "Refine once more."}

STOP = {
  "analysis": "phenix.refine has finished, which meets the stop "
    "condition.",
  "confidence": "medium", "action": "stop", "guidance": ""}


class _response(object):
  def __init__(self, reply):
    self.content = json.dumps(reply)


class _llm(object):
  """Stands in for the LLM of the THINK node; keeps what it was sent."""
  def __init__(self, reply):
    self.reply = reply
    self.sent = []
  def invoke(self, messages):
    self.sent.append(str(messages))
    return _response(self.reply)


def _state(level, directives = None, user_directives = None):
  history = [
    {"cycle_number": 1, "program": "phenix.refine",
     "command": "phenix.refine placed_model.pdb data.mtz",
     "result": "SUCCESS: Command completed without error",
     "analysis": {"r_free": 0.36, "r_work": 0.31},
     "output_files": ["refine_001_001.pdb", "refine_001_001.mtz"]}]
  info = {"experiment_type": "xray", "model_is_placed": True}
  if user_directives is not None:
    info["directives_user_intent"] = user_directives
  return {
    "log_text": "Final R-work = 0.305, R-free = 0.357\n",
    "history": history,
    "available_files": ["placed_model.pdb", "data.mtz",
      "refine_001_001.pdb", "refine_001_001.mtz"],
    "guidelines": "", "session_resolution": 2.5,
    "session_info": normalize_session_info(info),
    "abort_on_red_flags": False, "abort_on_warnings": False,
    "cycle_number": 2, "directives": directives or {},
    "bad_inject_params": {},
    "provider": "stand_in", "thinking_level": level}


def _think_sent(level, reply = GUIDE, directives = None,
    user_directives = None):
  """(state after THINK, what the LLM was sent)"""
  llm = _llm(reply)
  saved = graph_nodes.get_planning_llm
  graph_nodes.get_planning_llm = lambda provider: (llm, None)
  try:
    state = graph_nodes.perceive(
      _state(level, directives, user_directives))
    assert thinking_agent.should_think(state), "THINK is not due"
    return graph_nodes.think(state), "\n".join(llm.sent)
  finally:
    graph_nodes.get_planning_llm = saved


def _think(level):
  return _think_sent(level)[0]


def _think_log(state):
  return [line for line in state.get("debug_log", []) if "THINK" in line]


def test_think_node_finishes_at_each_level():
  for level in ("basic", "advanced", "expert"):
    state = _think(level)
    log = _think_log(state)
    assert not any("Error" in line for line in log), (level, log)
    assert any("Assessment" in line for line in log), (level, log)
    assessment = state.get("expert_assessment")
    assert assessment and assessment.get("action") == "guide_step", (
      level, assessment)
    assert state.get("strategy_memory"), level
    assert state.get("user_advice", "").startswith(
      "[Expert assessment] Refine once more."), (
      level, state.get("user_advice"))


def test_structure_model_reaches_the_state():
  """Advanced and expert: the structure model and the validation history
  are in the state (the client stores them in the session); the
  diagnostic line of the block is logged."""
  for level in ("advanced", "expert"):
    state = _think(level)
    model = state.get("structure_model")
    assert isinstance(model, dict) and model.get("_version"), (
      level, model)
    history = state.get("validation_history")
    assert isinstance(history, dict) and history.get("_version"), (
      level, history)
    assert any("THINK: Advanced context:" in line
      for line in _think_log(state)), (level, _think_log(state))
  # basic: no structure model, as designed
  assert not _think("basic").get("structure_model")


# The directives of a cycle after the plan merge of the client: the
# current stage of the plan has one program, written as after_program
PLAN_MERGED = {
  "stop_conditions": {"after_program": "phenix.refine"},
  "workflow_preferences": {"prefer_programs": ["phenix.refine"]},
  "constraints": ["Run two phenix.refine jobs in order.",
    "Stop after the second refinement finishes."]}

USER_NO_STOP = {
  "constraints": ["Run two phenix.refine jobs in order.",
    "Stop after the second refinement finishes."]}

STOP_LINE = "User stop condition: stop after"


def test_stage_marker_is_no_user_stop_condition():
  """The after_program that the plan merge writes is not shown to the
  expert as the user's stop condition; the user's own is."""
  for level in ("advanced", "expert"):
    # the user gave no stop condition
    state, sent = _think_sent(level, directives = PLAN_MERGED,
      user_directives = USER_NO_STOP)
    assert sent and STOP_LINE not in sent, (level, sent[-600:])
    assert "Current plan prefers: phenix.refine" in sent, level
    # the user's own stop condition is shown
    user = dict(USER_NO_STOP)
    user["stop_conditions"] = {"after_program": "phenix.molprobity"}
    state, sent = _think_sent(level, directives = PLAN_MERGED,
      user_directives = user)
    assert STOP_LINE + " phenix.molprobity" in sent, (level, sent[-600:])
    assert STOP_LINE + " phenix.refine" not in sent, level
    # a client that sends no directives of its own: no stop condition
    state, sent = _think_sent(level, directives = PLAN_MERGED)
    assert sent and STOP_LINE not in sent, (level, sent[-600:])
    # odd values are read as no stop condition
    for odd in ("text", {"stop_conditions": None},
        {"stop_conditions": {"after_program": None}}):
      state, sent = _think_sent(level, directives = PLAN_MERGED,
        user_directives = odd)
      assert sent and STOP_LINE not in sent, (level, odd)


def test_expert_stop_is_advice_for_planning():
  """A stop recommended by the expert does not end the run in the THINK
  node: it reaches the PLAN node as advice before the user's advice."""
  for level in ("basic", "advanced", "expert"):
    start = _state(level, PLAN_MERGED, USER_NO_STOP)
    start["user_advice"] = "Refine twice."
    llm = _llm(STOP)
    saved = graph_nodes.get_planning_llm
    graph_nodes.get_planning_llm = lambda provider: (llm, None)
    try:
      state = graph_nodes.think(graph_nodes.perceive(start))
    finally:
      graph_nodes.get_planning_llm = saved
    assert not state.get("stop"), level
    assert state.get("command") != "STOP", level
    assert not state.get("abort_message"), level
    assert not state.get("think_stop_override"), level
    assert not any(e.get("type") == "stop_decision"
      for e in state.get("events", [])), level
    expected = "[Expert assessment] " + (
      thinking_agent.EXPERT_STOP_ADVICE % STOP["analysis"])
    advice = state.get("user_advice", "")
    assert advice.startswith(expected), (level, advice)
    assert advice.endswith("Refine twice."), (level, advice)
    assert state.get("expert_assessment", {}).get("action") == "stop"
    assert state.get("strategy_memory"), level
    assert any("Expert recommends STOP" in line
      for line in _think_log(state)), level


def test_classified_expert_stop_ends_the_run():
  """A stop with one of STOP_REASON_CODES ends the run in the THINK
  node, as designed."""
  reply = dict(STOP)
  reply["stop_reason_code"] = "WRONG_SPACE_GROUP"
  reply["analysis"] = "The space group does not fit the data."
  for level in ("basic", "advanced", "expert"):
    state, sent = _think_sent(level, reply = reply,
      directives = PLAN_MERGED, user_directives = USER_NO_STOP)
    assert state.get("stop") is True, level
    assert state.get("command") == "STOP", level
    assert state.get("stop_reason") == "WRONG_SPACE_GROUP", level
    assert state.get("think_stop_override") == {
      "code": "WRONG_SPACE_GROUP",
      "analysis": "The space group does not fit the data."}, level
    assert state.get("abort_message", "").startswith(
      "Expert assessment: The space group"), level
  # an unknown code is no classified reason: advice
  reply["stop_reason_code"] = "NOT_A_CODE"
  state, sent = _think_sent("expert", reply = reply,
    directives = PLAN_MERGED, user_directives = USER_NO_STOP)
  assert not state.get("stop")
  assert state.get("user_advice", "").startswith(
    "[Expert assessment] The expert reviewer recommends stopping now:")


_TESTS = [
  test_classified_expert_stop_ends_the_run,
  test_think_node_finishes_at_each_level,
  test_structure_model_reaches_the_state,
  test_stage_marker_is_no_user_stop_condition,
  test_expert_stop_is_advice_for_planning,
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
    except Exception as e:
      print("  FAIL: %s -- %s: %s" % (
        fn.__name__, e.__class__.__name__, str(e)[:300]))
      f += 1
  print("\n%d passed, %d failed" % (p, f))
  if f:
    raise SystemExit(1)
