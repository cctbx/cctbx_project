#!/usr/bin/env python
"""
Tests of what the agent graph gives the command builder.

The builder (agent/command_builder.py) decides from a CommandContext.
agent/graph_nodes.py makes that context by hand in three places: in
build for the planned program, in build for a program that has to run
first (a prerequisite), and in fallback.  None of the three uses
CommandContext.from_state.

These tests run the compiled graph and record every context the builder
is given.  They say, field by field,
  - which facts of the run reach the builder (the expected values in
    _given_in_build), and
  - which fields stay at their default although the run holds a value
    for them (LEFT_OUT_IN_BUILD, LEFT_OUT_OF_PREREQUISITE,
    LEFT_OUT_IN_FALLBACK).
The lists of fields that are left out record how the code is, not how
it should be.  A change that gives the builder one more fact, or one
fewer, has to change a list here; that is what the lists are for.

No network and no API key are used; no file is written.  The tests that
run the graph are skipped without langgraph, and the last line then
says how many were.

Run with: libtbx.python tests/tst_builder_context.py
"""

import copy
import dataclasses
import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from libtbx.langchain.agent import graph_nodes
from libtbx.langchain.agent.command_builder import CommandContext
from libtbx.langchain.agent.contract import CURRENT_PROTOCOL_VERSION
from libtbx.langchain.agent.mtz_inspector import RFREE_MAP_BY_PATH

# Only the absence of langgraph is a reason to skip: any other failure
# to import the graph is an error.
try:
  import langgraph
except ImportError:
  langgraph = None
if langgraph is not None:
  from libtbx.langchain.agent import graph as agent_graph
else:
  agent_graph = None

# Fields of the context that the graph leaves at their default for the
# planned program, although the state of the run holds a value.
# CommandContext.from_state fills each of them
# (test_from_state_fills_what_the_graph_leaves_out).
LEFT_OUT_IN_BUILD = (
  # session_info of the client (agent/contract.py says which of these
  # the client's request carries)
  "rfree_resolution",
  "model_hetatm_residues",
  "input_mtz_has_rfree",
  # from_state reads the data file's arrays, or takes them from the
  # state; the graph does neither
  "mtz_inspection",
)

# For a program that has to run first the files and the strategy are
# chosen anew, so the plan's are not given ...
NOT_GIVEN_ON_PURPOSE = ("llm_files", "llm_strategy")
# ... and these are left out as well.
LEFT_OUT_OF_PREREQUISITE = LEFT_OUT_IN_BUILD + (
  "recovery_strategies",
  "mtz_rfree_map",
)

# Fallback plans without the LLM's files and strategy
# (NOT_GIVEN_ON_PURPOSE), and leaves these out.
LEFT_OUT_IN_FALLBACK = LEFT_OUT_IN_BUILD + (
  "recovery_strategies",
)

# The log function is the node's own: only that there is one is checked.
NOT_COMPARED = ("log",)

# Files of a client that are not on this machine: nothing is read.
# The name is fixed: no part of the path of this checkout or of the
# folder that the test runs in is in it, so the agent keeps the files
# wherever those are (below ".../scratch/" it took them for temporary
# files and dropped them: the tests then gave the builder no file).
NO_SUCH_FOLDER = os.sep + "tst_builder_context_no_such_folder"
DATA = os.path.join(NO_SUCH_FOLDER, "data.mtz")
MODEL = os.path.join(NO_SUCH_FOLDER, "model.pdb")
SEQUENCE = os.path.join(NO_SUCH_FOLDER, "seq.fa")
CLIENT_FILES = [DATA, MODEL, SEQUENCE]

# The runs: without and with a locked file with R-free flags (changes
# to the session_info of _session_facts)
RUNS = ({}, {"rfree_mtz": DATA})

# One finished cycle, so that the cycle number, the history and the
# name of the workflow state all differ from the defaults of the
# context.  Its resolution is not that of the session (2.5 in _state):
# the session's is the one the builder is given.
HISTORY = [{
  "cycle_number": 1, "program": "phenix.xtriage",
  "command": "phenix.xtriage %s" % DATA, "result": "SUCCESS: OK",
  "output_files": [], "analysis": {"resolution": 3.1}}]


def _kept(path):
  """True if the agent keeps a file with this path.  It takes a file
  in a folder for temporary files ("/scratch/", "/temp", "/TEMP") for
  an intermediate one and drops it from the files of the cycle."""
  return graph_nodes._filter_intermediate_files([path]) == [path]


def _session_facts(**changes):
  """The session_info of a client, with a value for every fact that a
  field of the context is made for."""
  facts = {
    "experiment_type": "xray",
    "best_files": {"model": MODEL, "data_mtz": DATA},
    "rfree_resolution": 2.7,
    "model_hetatm_residues": [["A", "101", "ATP"]],
    "input_mtz_has_rfree": True,
    "mtz_rfree_map": {RFREE_MAP_BY_PATH: None, DATA: True},
    "recovery_strategies": {
      DATA: {"flags": {}, "reason": "two arrays",
             "selected_label": "I(+)"}},
    "client_capabilities": ["tst_builder_context_capability"],
    "client_protocol_version": CURRENT_PROTOCOL_VERSION,
  }
  facts.update(changes)
  return facts


def _state(**session_changes):
  """A second-cycle X-ray state with rules-only planning."""
  assert not os.path.exists(NO_SUCH_FOLDER), NO_SUCH_FOLDER
  # a file that the agent drops as a temporary one tells nothing
  dropped = [f for f in CLIENT_FILES if not _kept(f)]
  assert not dropped, ("the agent drops these files of the test",
                       dropped)
  return {
    "log_text": "", "available_files": list(CLIENT_FILES),
    "user_advice": "", "session_resolution": 2.5,
    "session_info": _session_facts(**session_changes),
    "abort_on_red_flags": False, "abort_on_warnings": False,
    "cycle_number": 2, "max_cycles": 20,
    "directives": {"program_settings": {"default": {"nproc": 3}}},
    "bad_inject_params": {}, "history": copy.deepcopy(HISTORY),
    "attempt_number": 0, "previous_attempts": [],
    "use_rules_only": True, "provider": "google"}


def _default(name):
  """The value a field of CommandContext has when it is not given."""
  for field in dataclasses.fields(CommandContext):
    if field.name == name:
      if field.default is not dataclasses.MISSING:
        return field.default
      return field.default_factory()
  raise AssertionError("CommandContext has no field %s" % name)


def _field_names():
  return [field.name for field in dataclasses.fields(CommandContext)]


class _Run(object):
  """One run of the compiled graph.  Records every context a command
  builder is given, with the node that gave it, and the state at the
  entry of build and of fallback.

  What is recorded is copied (copy.deepcopy) when it is recorded, and
  so is the state the run starts from (start): a node that changes a
  dict of the state in place changes none of them, and the tests
  compare what the builder was given with what the caller supplied.

  build_gives_no_command: every build of the node build gives no
    command, so that after three attempts the graph goes to fallback.
  needs_first: (node, program): the first build in that node gives no
    command and says that program has to run first.
  """

  def __init__(self, state, build_gives_no_command=False, needs_first=None):
    self.start = copy.deepcopy(state)
    # (node, program, {field: value given}, the context itself) in the
    # order built
    self.records = []
    self.at_entry = {}    # node: [state, ...]
    self._node = None
    self._build_gives_no_command = build_gives_no_command
    self._needs_first = needs_first
    saved_nodes = dict(
      (name, getattr(agent_graph, name)) for name in ("build", "fallback"))
    saved_builder = graph_nodes._get_command_builder
    builder_class, context_class = saved_builder()
    graph_nodes._get_command_builder = \
      lambda: (self._recording_builder(builder_class), context_class)
    for name, node in saved_nodes.items():
      setattr(agent_graph, name, self._named(name, node))
    try:
      self.final = agent_graph.build_agent_graph().invoke(state)
    finally:
      graph_nodes._get_command_builder = saved_builder
      for name, node in saved_nodes.items():
        setattr(agent_graph, name, node)

  def _named(self, name, node):
    def named_node(state):
      self.at_entry.setdefault(name, []).append(copy.deepcopy(state))
      self._node = name
      try:
        return node(state)
      finally:
        self._node = None
    return named_node

  def _recording_builder(self, builder_class):
    run = self
    class recording_builder(builder_class):
      def build(self, program, available_files, context):
        node = run._node
        first_in_node = not [r for r in run.records if r[0] == node]
        given = dict(
          (name, copy.deepcopy(getattr(context, name)))
          for name in _field_names() if name not in NOT_COMPARED)
        given["log"] = context.log
        run.records.append((node, program, given, context))
        if run._needs_first and first_in_node \
            and run._needs_first[0] == node:
          # as a program that cannot be built before another has run
          self._prerequisite_program = run._needs_first[1]
          self._prerequisite_reason = "Resolution"
          return None
        if run._build_gives_no_command and node == "build":
          return None
        return builder_class.build(
          self, program, available_files, context)
    return recording_builder

  def given(self, node):
    """What the builder was given in that node, call by call."""
    return [given for name, _, given, _ in self.records if name == node]

  def contexts(self, node):
    """The context objects themselves (to tell if two are the same)."""
    return [context for name, _, _, context in self.records
            if name == node]


def _given_in_build(state, at_build):
  """What the context of the planned program holds, field by field, for
  a run that started from state and reached build with at_build."""
  session_info = state["session_info"]
  return {
    "cycle_number": state["cycle_number"],
    "experiment_type": session_info["experiment_type"],
    "resolution": state["session_resolution"],
    "best_files": session_info["best_files"],
    "rfree_mtz": session_info.get("rfree_mtz"),
    # as perceive sorted the files
    "categorized_files": at_build["workflow_state"]["categorized_files"],
    "workflow_state": at_build["workflow_state"]["state"],
    "history": state["history"],
    # the files and the strategy of the plan.  (build corrects the paths
    # and leaves out strategy keys the program does not take; for the
    # plan of _state it changes nothing.)
    "llm_files": at_build["intent"]["files"],
    "llm_strategy": at_build["intent"]["strategy"],
    "recovery_strategies": session_info["recovery_strategies"],
    "directives": state["directives"],
    # as perceive found: none of the client's files is here
    "files_local": False,
    # the client's map, while no file with R-free flags is locked
    "mtz_rfree_map": (None if session_info.get("rfree_mtz")
                      else session_info["mtz_rfree_map"]),
    "client_capabilities": session_info["client_capabilities"],
  }


def _check(got, given, left_out, what):
  """got (the fields of a context as the builder was given them) holds
  the given values, and the default in the fields that are left out."""
  assert callable(got["log"]), "%s: no log function" % what
  for name in _field_names():
    if name in NOT_COMPARED:
      continue
    value = got[name]
    if name in left_out:
      assert value == _default(name), (
        "%s: %s is now given to the builder (%r); take it out of the "
        "list of fields that are left out" % (what, name, value))
    else:
      assert name in given, "%s: nothing is expected for %s" % (what, name)
      assert value == given[name], (
        "%s: %s is %r, expected %r" % (what, name, value, given[name]))
      # a value that could not be told from a field that is left out
      # proves nothing
      if given[name] is not None:
        assert value != _default(name), (
          "%s: %s has its default, %r" % (what, name, value))


SKIPPED = []


def _skip_without_langgraph():
  """True, with a line that says so, when the graph cannot be run."""
  if agent_graph is None:
    print("  SKIPPED (langgraph not available)")
    SKIPPED.append(1)
    return True
  return False


def test_the_files_of_the_test_are_kept():
  """The agent keeps the files of this test wherever the test runs
  and wherever this checkout is: their folder has a fixed name at the
  top of the file system.  A state with a file that the agent drops
  is refused, so that a test fails and does not go on with no file."""
  print("Test: the_files_of_the_test_are_kept")
  assert os.path.dirname(NO_SUCH_FOLDER) == os.sep, NO_SUCH_FOLDER
  for path in CLIENT_FILES:
    assert _kept(path), path
  dropped = os.path.join(NO_SUCH_FOLDER, "scratch", "data.mtz")
  assert not _kept(dropped), dropped
  CLIENT_FILES.append(dropped)
  try:
    _state()
  except AssertionError as e:
    assert e.args[0][1] == [dropped], e.args
  else:
    raise AssertionError("a state with a dropped file was made")
  finally:
    CLIENT_FILES.remove(dropped)
  assert _state()["available_files"] == CLIENT_FILES
  print("  PASSED")


def test_every_field_is_given_or_listed():
  """Each field of CommandContext is one that build gives or one that
  is listed as left out, and no list names a field that is not there."""
  print("Test: every_field_is_given_or_listed")
  names = set(_field_names())
  state = _state()
  given = set(_given_in_build(
    state, {"workflow_state": {"categorized_files": {}, "state": ""},
            "intent": {"files": {}, "strategy": {}}}))
  for listed in (LEFT_OUT_IN_BUILD, LEFT_OUT_OF_PREREQUISITE,
                 LEFT_OUT_IN_FALLBACK, NOT_GIVEN_ON_PURPOSE, NOT_COMPARED):
    unknown = sorted(set(listed) - names)
    assert not unknown, "no such field of CommandContext: %s" % unknown
    assert len(set(listed)) == len(listed), listed
  both = sorted(given & set(LEFT_OUT_IN_BUILD))
  assert not both, "given and listed as left out: %s" % both
  missing = sorted(
    names - given - set(LEFT_OUT_IN_BUILD) - set(NOT_COMPARED))
  assert not missing, (
    "a field of CommandContext that this file says nothing about: %s"
    % missing)
  # the session_info of the tests holds a value for each fact that is
  # left out (mtz_inspection is not from session_info)
  for name in LEFT_OUT_IN_BUILD:
    if name != "mtz_inspection":
      assert state["session_info"][name] != _default(name), name
  print("  PASSED")


def test_build_gets_the_facts_of_the_run():
  """The context of the planned program holds the facts of the run of
  _given_in_build, and the default in the fields of LEFT_OUT_IN_BUILD."""
  print("Test: build_gets_the_facts_of_the_run")
  if _skip_without_langgraph():
    return
  for changes in RUNS:
    run = _Run(_state(**changes))
    state = run.start
    assert [record[0] for record in run.records] == ["build"], run.records
    at_build = run.at_entry["build"][0]
    # the premises: the plan chose files and a strategy, and perceive
    # found that the files are not here.  When one fails the state of
    # _state no longer suits this test; the builder's context is not
    # at fault.
    for key in ("files", "strategy"):
      assert at_build["intent"].get(key), (
        "the plan for the state of _state has no %s (%r): give _state "
        "a state whose rules-only plan has" % (key, at_build["intent"]))
    assert at_build["files_local"] is False, (
      "perceive did not find the files of _state absent: %r"
      % at_build["files_local"])
    # the facts that are left out were there to give
    for name in LEFT_OUT_IN_BUILD:
      if name != "mtz_inspection":
        assert at_build["session_info"][name] == \
          state["session_info"][name], (
            "%s of the client did not reach build: %r"
            % (name, at_build["session_info"][name]))
    _check(run.given("build")[0], _given_in_build(state, at_build),
           LEFT_OUT_IN_BUILD, "build %s" % sorted(changes))
    # the run itself is as without the recording: a command for the
    # planned program
    program = run.records[0][1]
    assert program == at_build["intent"]["program"], program
    assert run.final.get("command", "").startswith(program + " "), \
      run.final.get("command")
    assert not run.final.get("fallback_used"), run.final.get("fallback_used")
  print("  PASSED")


def test_prerequisite_gets_less():
  """The context of a program that has to run first: as that of the
  planned program, without the plan's files and strategy, and without
  the recovery strategies and the client's R-free map."""
  print("Test: prerequisite_gets_less")
  if _skip_without_langgraph():
    return
  for changes in RUNS:
    run = _Run(_state(**changes), needs_first=("build", "phenix.xtriage"))
    state = run.start
    assert [record[:2] for record in run.records][1:] == \
      [("build", "phenix.xtriage")], run.records
    planned, first = run.given("build")
    at_build = run.at_entry["build"][0]
    given = _given_in_build(state, at_build)
    _check(planned, given, LEFT_OUT_IN_BUILD, "build %s" % sorted(changes))
    # what is left out here was given for the planned program (the
    # R-free map only while no file is locked)
    assert planned["recovery_strategies"] == \
      state["session_info"]["recovery_strategies"]
    if not changes:
      assert planned["mtz_rfree_map"] == \
        state["session_info"]["mtz_rfree_map"]
    _check(first, given, LEFT_OUT_OF_PREREQUISITE + NOT_GIVEN_ON_PURPOSE,
           "prerequisite in build %s" % sorted(changes))
    assert run.final.get("prerequisite_for") == run.records[0][1], \
      run.final.get("prerequisite_for")
    assert run.final.get("command", "").startswith("phenix.xtriage "), \
      run.final.get("command")
  print("  PASSED")


def test_fallback_gets_less():
  """The context of fallback: as that of build, without the plan's
  files and strategy and without the recovery strategies.  A program
  that has to run first is built there with the same context."""
  print("Test: fallback_gets_less")
  if _skip_without_langgraph():
    return
  for changes, needs_first in (
      (RUNS[0], None), (RUNS[1], None),
      (RUNS[0], ("fallback", "phenix.xtriage"))):
    run = _Run(_state(**changes), build_gives_no_command=True,
               needs_first=needs_first)
    state = run.start
    what = "%s %s" % (sorted(changes), needs_first)
    nodes = [record[0] for record in run.records]
    # three attempts of build, then fallback
    assert nodes[:3] == ["build"] * 3, nodes
    assert nodes[3:] and set(nodes[3:]) == {"fallback"}, nodes
    assert run.final.get("fallback_used") is True, \
      run.final.get("fallback_used")
    at_build = run.at_entry["build"][0]
    given = _given_in_build(state, at_build)
    for got in run.given("build"):
      _check(got, given, LEFT_OUT_IN_BUILD, "build before fallback " + what)
    for got in run.given("fallback"):
      _check(got, given, LEFT_OUT_IN_FALLBACK + NOT_GIVEN_ON_PURPOSE,
             "fallback " + what)
    assert run.final.get("command"), "fallback built no command"
    if needs_first:
      # the second build of fallback is that of the program that has to
      # run first, with the context of the first
      assert run.records[4][1] == needs_first[1], run.records[4][1]
      in_fallback = run.contexts("fallback")
      assert in_fallback[1] is in_fallback[0]
      assert run.final.get("prerequisite_for") == run.records[3][1], \
        run.final.get("prerequisite_for")
      assert run.final["command"].startswith(needs_first[1] + " "), \
        run.final["command"]
  print("  PASSED")


def test_from_state_fills_what_the_graph_leaves_out():
  """CommandContext.from_state, given the state that build is given,
  fills the fields that the graph leaves out."""
  print("Test: from_state_fills_what_the_graph_leaves_out")
  if _skip_without_langgraph():
    return
  run = _Run(_state())
  state = run.start
  at_build = run.at_entry["build"][0]
  context = CommandContext.from_state(at_build)
  for name in LEFT_OUT_IN_BUILD:
    if name == "mtz_inspection":
      continue
    assert getattr(context, name) == state["session_info"][name], (
      name, getattr(context, name))
    assert run.given("build")[0][name] == _default(name), name
  # mtz_inspection: from_state reads the data file, which is not here ...
  assert context.mtz_inspection is None, context.mtz_inspection
  # ... or takes what the state holds.  The state of the graph has no
  # such key: one that the caller sets does not reach build.
  taken = CommandContext.from_state(
    dict(at_build, mtz_inspection={"is_multi_array": True})).mtz_inspection
  assert taken == {"is_multi_array": True}, taken
  run = _Run(dict(_state(), mtz_inspection={"is_multi_array": True}))
  assert "mtz_inspection" not in run.at_entry["build"][0], (
    "mtz_inspection now reaches build (is it declared in AgentState?): "
    "say here what build does with it")
  print("  PASSED")


def run_all_tests():
  test_the_files_of_the_test_are_kept()
  test_every_field_is_given_or_listed()
  test_build_gets_the_facts_of_the_run()
  test_prerequisite_gets_less()
  test_fallback_gets_less()
  test_from_state_fills_what_the_graph_leaves_out()
  print("=" * 60)
  if SKIPPED:
    # a skip is not a pass
    print("BUILDER CONTEXT TESTS: %d SKIPPED (langgraph not available), "
          "the others passed" % len(SKIPPED))
  else:
    print("ALL BUILDER CONTEXT TESTS PASSED")
  print("=" * 60)
  return True


if __name__ == "__main__":
  run_all_tests()
