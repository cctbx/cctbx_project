#!/usr/bin/env python
"""
Tests that the values one node of the agent graph leaves for a later
node reach it.

The graph is StateGraph(AgentState): from node to node LangGraph passes
only the keys that AgentState (agent/graph_state.py) declares.  A key a
node writes without a declaration is gone at the next node.

  - files_local: perceive sets it; build and fallback read it.  It is
    False only when none of the files they may read is on this machine.
  - llm_notice_emitted_this_invoke: a failed plan sets it, so that a
    second failed plan of the same invoke (validate can send the graph
    back to plan) adds no second "LLM unavailable" notice.
  - no count is kept from one call of a node to the next: a failed
    plan gives the rules-based plan whatever count the state brings,
    and perceive stops for no count of unchanged valid programs.  (The
    two counts that were written, llm_consecutive_failures and
    _stuck_count, were never there to be read: a count of failed plans
    was not declared, and perceive runs once in an invoke.)
  - every other top-level key that agent/graph_nodes.py writes as
    {**state, "key": ...}, dict(state, key=...), state["key"] = ... or
    state.update({"key": ...}) is declared, or is in NOT_CARRIED below
    with the reason no later node needs it.  Keys written in other ways,
    or by helpers in other files, are not covered.

No network and no API key are used; no file is written.  The graph
tests are skipped without langgraph.  The files that the tests name
do not depend on where this checkout is or on the folder that the
test runs in (the agent drops files below ".../scratch/" and other
folders for temporary files).

Run with: libtbx.python tests/tst_graph_state_keys.py
"""

import ast
import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from libtbx.langchain.agent import graph_nodes
from libtbx.langchain.agent.graph_state import AgentState

try:
  from langgraph.graph import StateGraph, END
  from libtbx.langchain.agent import graph as agent_graph
except ImportError:
  StateGraph = None

# Top-level keys that nodes write and AgentState does not declare.  No
# later node of the graph reads any of them; the reason is given for
# each.  (Whether the caller of the graph gets what it needs is not
# tested here.)
NOT_CARRIED = {
  # no node reads these
  "clear_force_retry": "no reader in the graph",
  "last_injected_params": "no reader in the graph",
  "next_move": "no reader in the graph",
  "forced_retry": "no reader in the graph",
  # build and fallback also put the program in intent, which is declared
  "program": "also in intent",
  # the later nodes use command and intent
  "strategy": "no reader after build",
  "corrected_files": "used inside build",
}

def _kept(path):
  """True if the agent keeps a file with this path.  It takes a file
  in a folder for temporary files ("/scratch/", "/temp", "/TEMP") for
  an intermediate one and drops it from the files of the cycle."""
  return graph_nodes._filter_intermediate_files([path]) == [path]


# Files that a system has outside every checkout and Python
SYSTEM_FILES = (
  "/bin/sh", "/etc/hosts", os.environ.get("COMSPEC"),
  os.path.join(os.environ.get("SystemRoot") or "C:\\Windows",
               "System32", "cmd.exe"))


def _a_file_here(kept=_kept):
  """A file that is on this machine and that the agent keeps, or None.
  This file itself, unless the checkout is below a folder for
  temporary files; then a file of the Python that runs the test; and
  if that is below such a folder too, a file of the system."""
  for path in (__file__, os.__file__, sys.executable) + SYSTEM_FILES:
    path = os.path.abspath(path) if path else ""
    if os.path.isfile(path) and kept(path):
      return path
  return None


# Files of a client that are not on this machine.  The names are
# fixed: no part of the path of this checkout, of the folder that
# the test runs in or of its drive or share is in them, so the agent
# keeps them wherever those are.
NO_SUCH_FOLDER = os.sep + "tst_graph_state_keys_no_such_folder"
CLIENT_FILES = [
  os.path.join(NO_SUCH_FOLDER, "data.mtz"),
  os.path.join(NO_SUCH_FOLDER, "model.pdb"),
  os.path.join(NO_SUCH_FOLDER, "seq.fa"),
]
# A file that is on this machine
FILE_HERE = _a_file_here()


def _state(files, **session_facts):
  """A first-cycle X-ray state with rules-only planning."""
  assert not os.path.exists(NO_SUCH_FOLDER), NO_SUCH_FOLDER
  # a file that the agent drops as a temporary one tells nothing
  # (nor does FILE_HERE where it is None: no file here is kept)
  dropped = [f for f in files if not _kept(f)]
  assert not dropped, ("the agent drops these files of the test",
                       dropped)
  return {
    "log_text": "", "available_files": list(files), "user_advice": "",
    "session_resolution": 2.5,
    "session_info": dict({"experiment_type": "xray"}, **session_facts),
    "abort_on_red_flags": False, "abort_on_warnings": False,
    "cycle_number": 1, "max_cycles": 20, "directives": {},
    "bad_inject_params": {}, "history": [], "attempt_number": 0,
    "previous_attempts": [], "use_rules_only": True,
    "provider": "google"}


class _Recorded(object):
  """Replace nodes of agent/graph.py by ones that record what they get."""

  def __init__(self, names):
    self.names = names
    self.at_entry = {}
    self.returned = {}
    self._saved = {}

  def __enter__(self):
    for name in self.names:
      self._saved[name] = getattr(agent_graph, name)
      setattr(agent_graph, name, self._wrapped(name))
    return self

  def __exit__(self, *args):
    for name, node in self._saved.items():
      setattr(agent_graph, name, node)

  def _wrapped(self, name):
    node = self._saved[name]
    def recording_node(state):
      self.at_entry.setdefault(name, []).append(dict(state))
      result = node(state)
      self.returned.setdefault(name, []).append(dict(result))
      return result
    return recording_node


def _written_top_level_keys():
  """Keys that graph_nodes.py writes at the top level of the state."""
  source = graph_nodes.__file__.replace(".pyc", ".py")
  with open(source, encoding="utf-8") as f:
    return _written_keys(f.read())


def _written_keys(text):
  """Keys written in text as {**state, "key": ...}, dict(state, key=...),
  state["key"] = ... (also += and annotated) or state.update({...})."""
  tree = ast.parse(text)
  state_names = ("state", "new_state")
  def is_state(node):
    return isinstance(node, ast.Name) and node.id in state_names
  def literal_keys(node):
    return [key.value for key in node.keys
            if isinstance(key, ast.Constant) and isinstance(key.value, str)]
  keys = set()
  for node in ast.walk(tree):
    if isinstance(node, ast.Call):
      function = node.func
      if (isinstance(function, ast.Name) and function.id == "dict"
          and node.args and is_state(node.args[0])):
        keys.update(k.arg for k in node.keywords if k.arg)
      elif (isinstance(function, ast.Attribute)
            and function.attr == "update" and is_state(function.value)):
        keys.update(k.arg for k in node.keywords if k.arg)
        for argument in node.args:
          if isinstance(argument, ast.Dict):
            keys.update(literal_keys(argument))
      continue
    if isinstance(node, (ast.AugAssign, ast.AnnAssign)):
      targets = [node.target]
    elif isinstance(node, ast.Assign):
      targets = node.targets
    else:
      targets = []
    for target in targets:
      if (isinstance(target, ast.Subscript) and is_state(target.value)
          and isinstance(target.slice, ast.Constant)
          and isinstance(target.slice.value, str)):
        keys.add(target.slice.value)
    if isinstance(node, ast.Dict):
      spreads_state = any(
        key is None and is_state(value)
        for key, value in zip(node.keys, node.values))
      if spreads_state:
        keys.update(literal_keys(node))
  return keys


class _BuilderContexts(object):
  """Record files_local of every context a command builder is given."""

  def __init__(self, first_build_needs=None):
    self.files_local = []
    self._first_build_needs = first_build_needs
    self._saved = None

  def __enter__(self):
    recorder = self
    builder_class, context_class = graph_nodes._get_command_builder()
    class recording_builder(builder_class):
      def build(self, program, available_files, context):
        recorder.files_local.append(context.files_local)
        if recorder._first_build_needs and len(recorder.files_local) == 1:
          # as a program that cannot be built before another has run
          self._prerequisite_program = recorder._first_build_needs
          self._prerequisite_reason = "Resolution"
          return None
        return builder_class.build(
          self, program, available_files, context)
    self._saved = graph_nodes._get_command_builder
    graph_nodes._get_command_builder = \
      lambda: (recording_builder, context_class)
    return self

  def __exit__(self, *args):
    graph_nodes._get_command_builder = self._saved


def test_the_files_of_the_test_are_kept():
  """The agent keeps the files that these tests give it, wherever
  this checkout is.  It drops a file in a folder for temporary files
  (a checkout below ".../scratch/" was one: the tests then gave the
  agent no file at all, and it could only stop).  A state with a
  file that the agent drops is refused, so that such a test fails
  and does not pass for the wrong reason."""
  print("Test: the_files_of_the_test_are_kept")
  assert os.path.dirname(NO_SUCH_FOLDER) == os.sep, NO_SUCH_FOLDER
  assert FILE_HERE is not None, (
    "no file here that the agent keeps", __file__, os.__file__)
  assert os.path.isfile(FILE_HERE), FILE_HERE
  # with this checkout and Python below a folder for temporary files
  # (told here by a rule that drops their three files), a file of
  # the system
  ours = [os.path.abspath(f) for f in (
    __file__, os.__file__, sys.executable) if f]
  system = [os.path.abspath(f) for f in SYSTEM_FILES
            if f and os.path.isfile(f)]
  system = [f for f in system if _kept(f) and f not in ours]
  other = _a_file_here(lambda path: _kept(path) and path not in ours)
  # (a machine with none of the system files has nothing to fall
  # back to: then there is nothing to check here)
  assert other == (system[0] if system else None), (other, system)
  sh = os.path.abspath("/bin/sh")
  if os.path.isfile(sh) and _kept(sh) and sh not in ours:
    assert sh in system, SYSTEM_FILES
  for path in CLIENT_FILES + [FILE_HERE]:
    assert _kept(path), path
  kept = graph_nodes.perceive(_state(CLIENT_FILES + [FILE_HERE]))
  assert kept["available_files"] == CLIENT_FILES + [FILE_HERE], (
    kept["available_files"])
  for marker in ("scratch", "temp", "TEMP", "TEMP0"):
    dropped = os.path.join(NO_SUCH_FOLDER, marker, "data.mtz")
    assert not _kept(dropped), dropped
    try:
      _state(CLIENT_FILES + [dropped])
    except AssertionError as e:
      assert e.args[0][1] == [dropped], e.args
    else:
      raise AssertionError("a state with a dropped file was made")
  print("  PASSED")


def test_files_local_reaches_build():
  """perceive finds the client's files are not here; build is told so."""
  print("Test: files_local_reaches_build")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  with _Recorded(["perceive", "build"]) as recorded:
    final = agent_graph.build_agent_graph().invoke(_state(CLIENT_FILES))
  assert recorded.returned["perceive"][0]["files_local"] is False, \
    recorded.returned["perceive"][0].get("files_local")
  at_build = recorded.at_entry["build"][0]
  assert "files_local" in at_build, "files_local did not reach build"
  assert at_build["files_local"] is False, at_build["files_local"]
  # the run itself is as before: a command for the client's files
  assert final.get("command", "").startswith("phenix.xtriage "), \
    final.get("command")
  assert CLIENT_FILES[0] in final["command"], final["command"]
  print("  PASSED")


def test_files_local_true_when_files_are_here():
  """With files on this machine build is told they are here."""
  print("Test: files_local_true_when_files_are_here")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  with _Recorded(["perceive", "build"]) as recorded:
    agent_graph.build_agent_graph().invoke(_state([FILE_HERE]))
  assert recorded.returned["perceive"][0]["files_local"] is True
  assert recorded.at_entry.get("build"), "build was not entered"
  for at_build in recorded.at_entry["build"]:
    assert at_build.get("files_local") is True, at_build.get("files_local")
  print("  PASSED")


def test_a_file_here_after_three_that_are_not():
  """perceive samples the first three files.  When those are not here
  and a later one is, or only the locked R-free flag file or a best
  file is, build is still told to read files."""
  print("Test: a_file_here_after_three_that_are_not")
  for state in (
      _state(CLIENT_FILES + [FILE_HERE]),
      _state(CLIENT_FILES, rfree_mtz=FILE_HERE),
      _state(CLIENT_FILES, best_files={"model": FILE_HERE})):
    result = graph_nodes.perceive(state)
    assert result["files_local"] is True, result["files_local"]
  # none here
  result = graph_nodes.perceive(_state(
    CLIENT_FILES, rfree_mtz=CLIENT_FILES[0],
    best_files={"model": CLIENT_FILES[1]}))
  assert result["files_local"] is False, result["files_local"]
  # the paths that are looked at; values that are no path are left out
  paths = graph_nodes._files_build_may_read(
    ["a.mtz", None, ""],
    {"rfree_mtz": "free.mtz",
     "best_files": {"model": "m.pdb", "map": ["h1.mrc", "h2.mrc", 3],
                    "none": None}})
  assert paths == ["a.mtz", "free.mtz", "m.pdb", "h1.mrc", "h2.mrc"], paths
  for session_info in (None, {}, {"best_files": "x"}, {"rfree_mtz": 3}):
    assert graph_nodes._files_build_may_read(None, session_info) == []
  print("  PASSED")


def test_builder_contexts_get_files_local():
  """The contexts of build, of a prerequisite build and of fallback get
  files_local as perceive set it."""
  print("Test: builder_contexts_get_files_local")
  for files, expected in ((CLIENT_FILES, False),
                          (CLIENT_FILES + [FILE_HERE], True)):
    planned = graph_nodes.plan(graph_nodes.perceive(_state(files)))
    with _BuilderContexts() as contexts:
      graph_nodes.build(dict(planned))
    assert contexts.files_local == [expected], contexts.files_local
    with _BuilderContexts(first_build_needs="phenix.xtriage") as contexts:
      graph_nodes.build(dict(planned))
    assert contexts.files_local == [expected, expected], \
      contexts.files_local
    # a file that think put in is looked for too (a path, or a list)
    for override in (FILE_HERE, [CLIENT_FILES[1], FILE_HERE]):
      with _BuilderContexts() as contexts:
        graph_nodes.build(
          dict(planned, think_file_overrides={"model": override}))
      assert contexts.files_local == [True], contexts.files_local
    with _BuilderContexts() as contexts:
      graph_nodes.build(
        dict(planned, think_file_overrides={"model": CLIENT_FILES[1]}))
    assert contexts.files_local == [expected], contexts.files_local
    with _BuilderContexts() as contexts:
      graph_nodes.fallback(dict(planned))
    assert contexts.files_local, "fallback built no command"
    assert set(contexts.files_local) == {expected}, contexts.files_local
  print("  PASSED")


def test_scan_finds_the_ways_keys_are_written():
  """The scan of test_written_keys_are_declared_or_listed finds each
  way of writing a key that it claims to."""
  print("Test: scan_finds_the_ways_keys_are_written")
  text = """
def node(state):
  state = {**state, "a": 1}
  state["b"] = 2
  state["c"] += 1
  state.update({"d": 1}, e=2)
  new_state = dict(state, f=1)
  other = {"not_state": 1}
  other["g"] = 1
  return {**new_state, "h": {"nested": 1}}
"""
  assert _written_keys(text) == set("abcdefh"), sorted(_written_keys(text))
  print("  PASSED")


def _notices(state):
  return [event for event in state.get("events") or []
          if event.get("notice_kind") == "llm_unavailable"]


def _run_failed_plans(count):
  """Run count plan nodes that all fail, in one invoke of a graph with the
  agent's state.  Returns the final state and the number of times the
  rules-based plan was used."""
  rules_plans = []
  def rules_plan(state):
    rules_plans.append(1)
    return state
  def failed_plan(state):
    return graph_nodes._handle_llm_failure(state, "connection refused")
  saved = graph_nodes._mock_plan
  graph_nodes._mock_plan = rules_plan
  try:
    workflow = StateGraph(AgentState)
    names = ["plan_%d" % (i + 1) for i in range(count)]
    for name in names:
      workflow.add_node(name, failed_plan)
    workflow.set_entry_point(names[0])
    for name, next_name in zip(names, names[1:] + [END]):
      workflow.add_edge(name, next_name)
    final = workflow.compile().invoke(
      {"provider": "google", "events": [], "debug_log": []})
  finally:
    graph_nodes._mock_plan = saved
  return final, len(rules_plans)


def test_llm_notice_once_in_an_invoke():
  """Two failed plans in one invoke leave one "LLM unavailable" notice,
  and the rules-based plan is used both times."""
  print("Test: llm_notice_once_in_an_invoke")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  final, rules_plans = _run_failed_plans(2)
  assert len(_notices(final)) == 1, len(_notices(final))
  assert final.get("llm_notice_emitted_this_invoke") is True
  # no stop is added: both failed plans went on to the rules-based plan
  assert rules_plans == 2, rules_plans
  assert not final.get("stop"), final.get("stop")
  assert not (final.get("intent") or {}).get("stop"), final.get("intent")
  print("  PASSED")


def test_three_failed_plans_do_not_stop():
  """Three failed plans in one invoke: the rules-based plan each time,
  no stop (as before the notice key was declared)."""
  print("Test: three_failed_plans_do_not_stop")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  final, rules_plans = _run_failed_plans(3)
  assert rules_plans == 3, rules_plans
  assert not (final.get("intent") or {}).get("stop"), final.get("intent")
  assert len(_notices(final)) == 1, len(_notices(final))
  print("  PASSED")


def _failure_lines(state):
  return [line for line in state.get("debug_log") or []
          if "LLM failure" in line]


def test_failed_plans_are_not_counted():
  """A failed plan gives the rules-based plan and no stop, whatever
  count of earlier failures the state brings; it writes no count."""
  print("Test: failed_plans_are_not_counted")
  rules_plans = []
  def rules_plan(state):
    rules_plans.append(1)
    return state
  saved = graph_nodes._mock_plan
  graph_nodes._mock_plan = rules_plan
  try:
    for brought in ({}, {"llm_consecutive_failures": 7}):
      state = dict(_state(CLIENT_FILES), **brought)
      out = graph_nodes._handle_llm_failure(state, "connection refused")
      assert not out.get("stop"), out.get("stop")
      assert not (out.get("intent") or {}).get("stop"), out.get("intent")
      assert _failure_lines(out) == ["PLAN: LLM failure"], \
        _failure_lines(out)
      assert len(_notices(out)) == 1, _notices(out)
      assert ("llm_consecutive_failures" in out) == bool(brought), out
      assert out.get("llm_consecutive_failures") == \
        brought.get("llm_consecutive_failures")
  finally:
    graph_nodes._mock_plan = saved
  assert rules_plans == [1, 1], rules_plans
  print("  PASSED")


def test_perceive_keeps_no_count_of_valid_programs():
  """perceive gives the same programs and no stop when the state brings
  the same valid programs and a count; it writes neither."""
  print("Test: perceive_keeps_no_count_of_valid_programs")
  first = graph_nodes.perceive(_state(CLIENT_FILES))
  programs = first["workflow_state"]["valid_programs"]
  assert [p for p in programs if p != "STOP"], programs
  assert not first.get("stop"), first.get("stop_reason")
  for key in ("_prev_valid_programs", "_stuck_count"):
    assert key not in first, key
  again = graph_nodes.perceive(dict(
    _state(CLIENT_FILES), _prev_valid_programs=list(programs),
    _stuck_count=9))
  assert not again.get("stop"), again.get("stop_reason")
  # a stop writes the command STOP; perceive writes no command here
  for state in (first, again):
    assert state.get("command") is None, state.get("command")
  assert again["workflow_state"]["valid_programs"] == programs
  assert again["_stuck_count"] == 9, again["_stuck_count"]
  assert again["_prev_valid_programs"] == programs
  assert not [line for line in again.get("debug_log") or []
              if "STUCK" in line]
  print("  PASSED")


def _loop_warnings(state):
  return [line.split(" \u2014 ", 1)[1].split(" is in valid_programs")[0]
          for line in state.get("debug_log") or []
          if "PERCEIVE: LOOP WARNING" in line]


def test_dead_end_warning_is_still_logged():
  """perceive names each valid program whose done flag is already set,
  in sorted order and never STOP; it does not stop for it."""
  print("Test: dead_end_warning_is_still_logged")
  normal = graph_nodes.perceive(_state(CLIENT_FILES))
  assert _loop_warnings(normal) == [], _loop_warnings(normal)
  real = graph_nodes.detect_workflow_state
  def with_done_flags(**kwargs):
    found = real(**kwargs)
    return dict(
      found,
      valid_programs=["phenix.xtriage", "STOP", "phenix.refine",
                      "phenix.autobuild"],
      context=dict(found.get("context") or {}, xtriage_done=True,
                   refine_done=True, autobuild_done=False,
                   STOP_done=True))
  graph_nodes.detect_workflow_state = with_done_flags
  try:
    out = graph_nodes.perceive(_state(CLIENT_FILES))
  finally:
    graph_nodes.detect_workflow_state = real
  assert _loop_warnings(out) == ["phenix.refine", "phenix.xtriage"], \
    _loop_warnings(out)
  assert not out.get("stop"), out.get("stop_reason")
  print("  PASSED")


def test_written_keys_are_declared_or_listed():
  """A key a node writes is declared in AgentState or listed in
  NOT_CARRIED with its reason; nothing is in both."""
  print("Test: written_keys_are_declared_or_listed")
  declared = set(AgentState.__annotations__)
  written = _written_top_level_keys()
  # the scan finds the keys this file is about
  for key in ("files_local", "llm_notice_emitted_this_invoke",
              "available_files", "command"):
    assert key in written, key
  unknown = sorted(written - declared - set(NOT_CARRIED))
  assert not unknown, (
    "written by a node, not declared in AgentState (it will not reach "
    "the next node): %s" % ", ".join(unknown))
  both = sorted(declared & set(NOT_CARRIED))
  assert not both, "declared and listed as not carried: %s" % both
  stale = sorted(set(NOT_CARRIED) - written)
  assert not stale, "listed as not carried, no longer written: %s" % stale
  print("  PASSED")


def test_undeclared_key_is_dropped():
  """The premise: a key that AgentState does not declare does not pass
  from node to node."""
  print("Test: undeclared_key_is_dropped")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  seen = {}
  def first(state):
    return {**state, "files_local": False,
            "tst_graph_state_keys_undeclared": 1}
  def second(state):
    seen.update(state)
    return state
  workflow = StateGraph(AgentState)
  workflow.add_node("first", first)
  workflow.add_node("second", second)
  workflow.set_entry_point("first")
  workflow.add_edge("first", "second")
  workflow.add_edge("second", END)
  workflow.compile().invoke({"events": []})
  assert seen.get("files_local") is False, seen.get("files_local")
  assert "tst_graph_state_keys_undeclared" not in seen
  print("  PASSED")


def run_all_tests():
  test_the_files_of_the_test_are_kept()
  test_undeclared_key_is_dropped()
  test_files_local_reaches_build()
  test_files_local_true_when_files_are_here()
  test_a_file_here_after_three_that_are_not()
  test_builder_contexts_get_files_local()
  test_scan_finds_the_ways_keys_are_written()
  test_llm_notice_once_in_an_invoke()
  test_three_failed_plans_do_not_stop()
  test_failed_plans_are_not_counted()
  test_perceive_keeps_no_count_of_valid_programs()
  test_dead_end_warning_is_still_logged()
  test_written_keys_are_declared_or_listed()
  print("=" * 60)
  print("ALL GRAPH STATE KEY TESTS PASSED")
  print("=" * 60)
  return True


if __name__ == "__main__":
  run_all_tests()
