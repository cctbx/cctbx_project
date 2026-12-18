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
use the block, the node ran before and runs now.

It also checks what the node does with a stop that the expert recommends:
without a classified reason it is advice for the PLAN node, with one it
ends the run, and the one-line cycle summary says STOP only for a cycle
that stops.
"""

import json
import traceback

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


def _state(level, directives = None):
  history = [
    {"cycle_number": 1, "program": "phenix.refine",
     "command": "phenix.refine placed_model.pdb data.mtz",
     "result": "SUCCESS: Command completed without error",
     "analysis": {"r_free": 0.36, "r_work": 0.31},
     "output_files": ["refine_001_001.pdb", "refine_001_001.mtz"]}]
  info = {"experiment_type": "xray", "model_is_placed": True}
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


def _think_sent(level, reply = GUIDE, directives = None):
  """(state after THINK, what the LLM was sent)"""
  llm = _llm(reply)
  saved = graph_nodes.get_planning_llm
  graph_nodes.get_planning_llm = lambda provider: (llm, None)
  try:
    state = graph_nodes.perceive(
      _state(level, directives))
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


def test_expert_stop_is_advice_for_planning():
  """A stop recommended by the expert does not end the run in the THINK
  node: it reaches the PLAN node as advice before the user's advice."""
  for level in ("basic", "advanced", "expert"):
    start = _state(level, PLAN_MERGED)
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
    expected = "[Expert assessment] " + thinking_agent.EXPERT_STOP_ADVICE
    assert STOP["analysis"] not in state.get("user_advice", ""), level
    advice = state.get("user_advice", "")
    assert advice.startswith(expected), (level, advice)
    assert advice.endswith("Refine twice."), (level, advice)
    assert state.get("expert_assessment", {}).get("action") == "stop"
    assert state.get("strategy_memory"), level
    assert any("Expert recommends STOP" in line
      for line in _think_log(state)), level
    # the user's own advice asks for a stop: it reaches planning as it
    # is, without the expert's text before it
    start = _state(level, PLAN_MERGED)
    start["user_advice"] = "Please stop now."
    llm = _llm(STOP)
    graph_nodes.get_planning_llm = lambda provider: (llm, None)
    try:
      state = graph_nodes.think(graph_nodes.perceive(start))
    finally:
      graph_nodes.get_planning_llm = saved
    assert not state.get("stop"), level
    assert state.get("user_advice") == "Please stop now.", (
      level, state.get("user_advice"))
    assert any("advice left as it is" in line
      for line in _think_log(state)), level


def test_guidance_with_the_word_stop_is_not_added_to_the_advice():
  """Guidance of the expert for a step that has the word "stop" ("Do
  not stop yet: ...") would be read by the PLAN node's advice filter as
  the user's request to stop now.  It is not put before the advice; it
  stays in expert_assessment."""
  reply = dict(GUIDE, guidance="Do not stop yet: the geometry needs work.")
  advice = "Improve the model, at most two rounds."
  for level in ("basic", "advanced", "expert"):
    start = _state(level, PLAN_MERGED)
    start["user_advice"] = advice
    llm = _llm(reply)
    saved = graph_nodes.get_planning_llm
    graph_nodes.get_planning_llm = lambda provider: (llm, None)
    try:
      state = graph_nodes.think(graph_nodes.perceive(start))
    finally:
      graph_nodes.get_planning_llm = saved
    valid = (state.get("workflow_state") or {}).get("valid_programs")
    # (the case: the filter reads the expert's text as a stop request)
    assert thinking_agent._advice_is_a_stop_request(
      "[Expert assessment] %s\n\n%s" % (reply["guidance"], advice),
      valid), (level, valid)
    assert state.get("user_advice") == advice, (
      level, state.get("user_advice"))
    assert state.get("expert_assessment", {}).get("guidance") == \
      reply["guidance"], (level, state.get("expert_assessment"))
    assert any("guidance not added" in line
      for line in _think_log(state)), (level, _think_log(state))
    assert not thinking_agent._advice_is_a_stop_request(
      state["user_advice"], valid), level


def test_classified_expert_stop_ends_the_run():
  """A stop with one of STOP_REASON_CODES ends the run in the THINK
  node, as designed."""
  reply = dict(STOP)
  reply["stop_reason_code"] = "WRONG_SPACE_GROUP"
  reply["analysis"] = "The space group does not fit the data."
  for level in ("basic", "advanced", "expert"):
    state, sent = _think_sent(level, reply = reply,
      directives = PLAN_MERGED)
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
    directives = PLAN_MERGED)
  assert not state.get("stop")
  assert state.get("user_advice", "").startswith(
    "[Expert assessment] " + thinking_agent.EXPERT_STOP_ADVICE)


def test_quiet_line_says_stop_only_for_a_cycle_that_stops():
  """The one-line summary of a cycle: an expert stop that became advice
  for a cycle that runs a program is no STOP line."""
  try:
    from libtbx.langchain.agent.event_formatter import EventFormatter
    from libtbx.langchain.agent.event_log import EventType
  except ImportError:
    from agent.event_formatter import EventFormatter
    from agent.event_log import EventType
  formatter = EventFormatter()
  expert = {"type": EventType.EXPERT_ASSESSMENT, "action": "stop",
    "analysis": "R-free is fine."}
  program = {"type": EventType.PROGRAM_SELECTED,
    "program": "phenix.refine"}
  stop = {"type": EventType.STOP_DECISION, "stop": True,
    "reason": "WRONG_SPACE_GROUP"}
  line = formatter._format_quiet([expert, program], 2)
  assert line == "CYCLE 2: phenix.refine", line
  # the expert's stop became advice and the PLAN node stopped for its
  # own reason: the line gives that reason
  planned = {"type": EventType.PROGRAM_SELECTED, "program": "STOP"}
  own = {"type": EventType.STOP_DECISION, "stop": True,
    "reason": "Agent decided to stop"}
  line = formatter._format_quiet([expert, planned, own], 2)
  assert line == "CYCLE 2: STOP (Agent decided to stop)", line
  # the same when the PLAN node stopped before it selected a program
  # (auto-stop)
  line = formatter._format_quiet([expert, dict(own, reason="R-free "
    "plateau")], 2)
  assert line == "CYCLE 2: STOP (R-free plateau)", line
  # controls: the cycle ended in the THINK node
  line = formatter._format_quiet([expert, stop], 2)
  assert line == "CYCLE 2: STOP (expert: R-free is fine.)", line
  # no program and no stop decision recorded: no line names the expert
  line = formatter._format_quiet([expert], 2)
  assert "expert" not in (line or ""), line


def test_expert_stop_advice_leaves_the_valid_programs():
  """The advice for an unclassified expert stop does not make the PLAN
  node's advice filter cut the valid programs down (to STOP, or to a
  program that the text names)."""
  try:
    from libtbx.langchain.agent.rules_selector import RulesSelector
  except ImportError:
    from agent.rules_selector import RulesSelector
  valid = ["phenix.molprobity", "phenix.refine", "STOP"]
  selector = RulesSelector()
  advice = "[Expert assessment] %s\n\n%s" % (
    thinking_agent.EXPERT_STOP_ADVICE, "Solve the structure.")
  got = selector._apply_user_advice(list(valid), advice)
  assert got == valid, got
  # controls: what the filter does with the earlier wording, and with
  # an analysis that names a program
  got = selector._apply_user_advice(list(valid),
    "The expert reviewer recommends stopping now.\n\nSolve the structure.")
  assert got == ["STOP"], got
  got = selector._apply_user_advice(list(valid),
    "phenix.refine has finished, which meets the stop condition.")
  assert got == ["phenix.refine"], got
  # control: an immediate stop request of the user still gives STOP
  got = selector._apply_user_advice(list(valid), "Please stop now.")
  assert got == ["STOP"], got
  # and the expert's text is not put before such a request, which it
  # would hide from the filter
  assert thinking_agent._advice_is_a_stop_request("Please stop now.")
  assert not thinking_agent._advice_is_a_stop_request(
    "Solve the structure.")
  assert not thinking_agent._advice_is_a_stop_request(
    "Refine twice, then stop after refinement.")
  assert not thinking_agent._advice_is_a_stop_request(None)
  # read against the programs of the step
  text = "Stop now, no more refinement."
  assert not thinking_agent._advice_is_a_stop_request(text)
  assert thinking_agent._advice_is_a_stop_request(
    text, ["phenix.molprobity", "STOP"])
  got = selector._apply_user_advice(list(valid),
    "[Expert assessment] %s\n\n%s" % (
      thinking_agent.EXPERT_STOP_ADVICE, "Please stop now."))
  assert got == valid, got  # (why the text is left out)


_TESTS = [
  test_classified_expert_stop_ends_the_run,
  test_think_node_finishes_at_each_level,
  test_structure_model_reaches_the_state,
  test_expert_stop_is_advice_for_planning,
  test_guidance_with_the_word_stop_is_not_added_to_the_advice,
  test_expert_stop_advice_leaves_the_valid_programs,
  test_quiet_line_says_stop_only_for_a_cycle_that_stops,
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
      traceback.print_exc()
      f += 1
  print("\n%d passed, %d failed" % (p, f))
  if f:
    raise SystemExit(1)
