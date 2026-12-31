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
  - the context that build and fallback give the command builder
    (agent/command_builder.py CommandContext, made by hand in three
    places of graph_nodes.py: build for the planned program, build for a
    program that has to run first, and fallback): which facts of the run
    reach it, field by field, and which fields stay at their default
    although the state of the test holds a value (LEFT_OUT_IN_BUILD and
    the lists after it; also the experiment type, while the session has
    none of its own).  The lists record how the code is, not how it
    should be: a change that gives the builder one more fact, or one
    fewer, has to change a list here, or what _given_in_build expects
    (the experiment type).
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
import copy
import dataclasses
import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from libtbx.langchain.agent import graph_nodes
from libtbx.langchain.agent.command_builder import CommandContext
from libtbx.langchain.agent.contract import CURRENT_PROTOCOL_VERSION
from libtbx.langchain.agent import mtz_inspector
from libtbx.langchain.agent.graph_state import AgentState
from libtbx.langchain.agent.mtz_inspector import RFREE_MAP_BY_PATH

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
  """Replace nodes of agent/graph.py by ones that record what they get.

  What is recorded is copied (copy.deepcopy), so a node that changes a
  dict of the state in place changes none of it.  current is the name
  of the node that runs, or None."""

  def __init__(self, names):
    self.names = names
    self.at_entry = {}
    self.returned = {}
    self.current = None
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
      self.at_entry.setdefault(name, []).append(copy.deepcopy(state))
      self.current = name
      try:
        result = node(state)
      finally:
        self.current = None
      self.returned.setdefault(name, []).append(copy.deepcopy(result))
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
  """Record every context a command builder is given.

  records: (node, program, {field: value given}), in the order built;
  the node is that of nodes (a _Recorded), or None.
  The values are copied when they are recorded.

  first_build_needs: a program.  The first build (in the node in_node,
  if one is given) gives no command and says that program has to run
  first.
  no_command_in: a node in which every build gives no command (after
  three attempts of build the graph goes to fallback).
  """

  def __init__(self, first_build_needs=None, in_node=None, nodes=None,
               no_command_in=None):
    self.records = []
    self._first_build_needs = first_build_needs
    self._in_node = in_node
    self._nodes = nodes
    self._no_command_in = no_command_in
    self._saved = None

  @property
  def files_local(self):
    return [given["files_local"] for _, _, given in self.records]

  def given(self, node):
    """What the builder was given in that node, call by call."""
    return [given for name, _, given in self.records if name == node]

  def __enter__(self):
    recorder = self
    builder_class, context_class = graph_nodes._get_command_builder()
    class recording_builder(builder_class):
      def build(self, program, available_files, context):
        node = recorder._nodes.current if recorder._nodes else None
        first = not [r for r in recorder.records
                     if recorder._in_node is None or r[0] == node]
        given = dict(
          (name, copy.deepcopy(getattr(context, name)))
          for name in _field_names() if name not in NOT_COMPARED)
        given["log"] = context.log
        recorder.records.append((node, program, given))
        if (recorder._first_build_needs and first
            and recorder._in_node in (None, node)):
          # as a program that cannot be built before another has run
          self._prerequisite_program = recorder._first_build_needs
          self._prerequisite_reason = "Resolution"
          return None
        if recorder._no_command_in and node == recorder._no_command_in:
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
    # and it is among the builder's files of its kind, also for a
    # program that has to run first
    for override in (FILE_HERE, [CLIENT_FILES[1], FILE_HERE]):
      with _BuilderContexts(first_build_needs="phenix.xtriage") as contexts:
        graph_nodes.build(
          dict(planned, think_file_overrides={"model": override}))
      assert contexts.files_local == [True, True], contexts.files_local
      models = override if isinstance(override, list) else [override]
      for _, _, given in contexts.records:
        assert given["categorized_files"]["model"] == models, (
          given["categorized_files"]["model"])
    with _BuilderContexts() as contexts:
      graph_nodes.build(
        dict(planned, think_file_overrides={"model": CLIENT_FILES[1]}))
    assert contexts.files_local == [expected], contexts.files_local
    with _BuilderContexts() as contexts:
      graph_nodes.fallback(dict(planned))
    assert contexts.files_local, "fallback built no command"
    assert set(contexts.files_local) == {expected}, contexts.files_local
  print("  PASSED")


# What build and fallback give the command builder.  The lists of
# fields that are left out record how the code is, not how it should
# be.  CommandContext.from_state, which the graph does not use, fills
# the first three fields of LEFT_OUT_IN_BUILD, and mtz_inspection where
# the state holds it or the data file can be read
# (test_from_state_fills_what_the_graph_leaves_out).

# Fields that the graph leaves at their default for the planned
# program, although the state of the test holds a value.
LEFT_OUT_IN_BUILD = (
  # session_info.  Of these three the request of a client carries only
  # input_mtz_has_rfree (agent/contract.py: the other two are not
  # transported), so in a real run only that one is there to give.
  "rfree_resolution",
  "model_hetatm_residues",
  "input_mtz_has_rfree",
  # from_state reads the data file's arrays (INSPECTION in these runs,
  # see _Run), or takes them from the state; the graph does neither.
  # (Taken from the state they would be None here too: AgentState does
  # not declare the key, which the last test below checks.)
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
# What an inspection of the data file gives while the graph runs (_Run)
INSPECTION = {"is_multi_array": True}
# The experiment type is the session's own (the client sets it after
# the first reply that names one).  A session without one gets the
# default in all three places, although the workflow state holds the
# type that perceive found (from_state gives that one).
WITHOUT_A_SESSION_TYPE = ("experiment_type",)

DATA, MODEL = CLIENT_FILES[:2]
# The runs: without and with a locked file with R-free flags (changes
# to the session_info of _session_facts)
RUNS = ({}, {"rfree_mtz": DATA})
# One finished cycle, so that the cycle number, the history and the
# name of the workflow state all differ from the defaults of the
# context.  Its resolution is not that of the session (2.5 in _state):
# the session's is the one the builder is given, while there is one.
HISTORY = [{
  "cycle_number": 1, "program": "phenix.xtriage",
  "command": "phenix.xtriage %s" % DATA, "result": "SUCCESS: OK",
  "output_files": [], "analysis": {"resolution": 3.1}}]


def _session_facts(**changes):
  """The session_info of a client, with a value for each fact that
  the tests compare, but for the experiment type (_state) and the
  locked file with R-free flags (RUNS)."""
  facts = {
    "best_files": {"model": MODEL, "data_mtz": DATA},
    "rfree_resolution": 2.7,
    "model_hetatm_residues": [["A", "101", "ATP"]],
    "input_mtz_has_rfree": True,
    "mtz_rfree_map": {RFREE_MAP_BY_PATH: None, DATA: True},
    "recovery_strategies": {
      DATA: {"flags": {}, "reason": "two arrays",
             "selected_label": "I(+)"}},
    "client_capabilities": ["tst_graph_state_keys_capability"],
    "client_protocol_version": CURRENT_PROTOCOL_VERSION,
  }
  facts.update(changes)
  return facts


def _second_cycle_state(resolution=2.5, session_type=True,
                        **session_changes):
  """_state of the client's files in a second cycle, with every fact
  of _session_facts and a program setting in the directives.
  resolution: the session's own (None: none).
  session_type: False for a session without an experiment type of its
  own."""
  state = dict(
    _state(CLIENT_FILES, **_session_facts(**session_changes)),
    session_resolution=resolution, cycle_number=2,
    directives={"program_settings": {"default": {"nproc": 3}}},
    history=copy.deepcopy(HISTORY))
  if not session_type:
    del state["session_info"]["experiment_type"]
  return state


# The runs of the three places: (resolution of the session, it has an
# experiment type of its own, changes to its session_info)
CASES = ([(2.5, True, changes) for changes in RUNS]
         + [(None, True, {}), (2.5, False, {})])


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
  """One run of the compiled graph, with the nodes build and fallback
  recorded (at_entry) and every context a command builder is given
  (records, given).  start is a copy of the state it starts
  from.  needs_first: (node, program), see _BuilderContexts."""

  def __init__(self, state, build_gives_no_command=False, needs_first=None):
    self.start = copy.deepcopy(state)
    node, program = needs_first or (None, None)
    # An inspection of the data file gives INSPECTION while the graph
    # runs, so that a graph that inspected the file for the builder
    # would be seen (the file is not here: None, the default, without
    # this).  The builder itself inspects a file only where the files
    # are here, and those of these runs are not.
    inspect_mtz = mtz_inspector.inspect_mtz
    mtz_inspector.inspect_mtz = lambda *args, **kwargs: dict(INSPECTION)
    try:
      with _Recorded(["build", "fallback"]) as nodes, _BuilderContexts(
          first_build_needs=program, in_node=node, nodes=nodes,
          no_command_in="build" if build_gives_no_command else None) \
          as contexts:
        self.final = agent_graph.build_agent_graph().invoke(state)
    finally:
      mtz_inspector.inspect_mtz = inspect_mtz
    self.at_entry = nodes.at_entry
    self.records = contexts.records
    self.given = contexts.given


def _given_in_build(state, at_build):
  """What the context of the planned program holds, field by field, for
  a run that started from state and reached build with at_build."""
  session_info = state["session_info"]
  return {
    "cycle_number": state["cycle_number"],
    # the session's own: not that of the workflow state
    "experiment_type": session_info.get("experiment_type", ""),
    # the session's resolution, else that of the workflow state
    "resolution": (state["session_resolution"]
                   or at_build["workflow_state"]["resolution"]),
    "best_files": session_info["best_files"],
    "rfree_mtz": session_info.get("rfree_mtz"),
    # as perceive sorted the files
    "categorized_files": at_build["workflow_state"]["categorized_files"],
    "workflow_state": at_build["workflow_state"]["state"],
    "history": state["history"],
    # the files and the strategy of the plan.  (build corrects the paths
    # and leaves out strategy keys the program does not take; for the
    # plan of _second_cycle_state it changes nothing.)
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


def _check(got, given, left_out, what, at_default=()):
  """got (the fields of a context as the builder was given them) holds
  the given values, and the default in the fields that are left out.
  at_default: fields whose given value is the default in this run."""
  assert callable(got["log"]), "%s: no log function" % what
  for name in _field_names():
    if name in NOT_COMPARED:
      continue
    value = got[name]
    if name in left_out:
      assert value == _default(name), (
        "%s: %s is now given to the builder (%r); take it out of the "
        "list of fields that are left out (LEFT_OUT_..., or "
        "NOT_GIVEN_ON_PURPOSE)" % (what, name, value))
    else:
      assert name in given, "%s: nothing is expected for %s" % (what, name)
      assert value == given[name], (
        "%s: %s is %r, expected %r (what is expected: _given_in_build)"
        % (what, name, value, given[name]))
      # a value that could not be told from a field that is left out
      # proves nothing
      if name in at_default:
        assert given[name] == _default(name), (what, name, given[name])
      elif given[name] is not None:
        assert value != _default(name), (
          "%s: %s has its default, %r" % (what, name, value))


def test_every_field_is_given_or_listed():
  """Each field of CommandContext is one that build gives or one that
  is listed as left out, and no list names a field that is not there."""
  print("Test: every_field_is_given_or_listed")
  names = set(_field_names())
  state = _second_cycle_state()
  given = set(_given_in_build(
    state, {"workflow_state": {"categorized_files": {}, "state": "",
                               "resolution": None},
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
  _given_in_build, and the default in the fields of LEFT_OUT_IN_BUILD.
  Without a resolution of the session's own, the builder is given that
  of the workflow state; without an experiment type of the session's
  own, it is given none."""
  print("Test: build_gets_the_facts_of_the_run")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  for resolution, session_type, changes in CASES:
    run = _Run(_second_cycle_state(
      resolution=resolution, session_type=session_type, **changes))
    state = run.start
    what = "build %s, resolution %s, session type %s" % (
      sorted(changes), resolution, session_type)
    assert [record[0] for record in run.records] == ["build"], run.records
    at_build = run.at_entry["build"][0]
    # the premises: the plan chose files and a strategy, perceive found
    # that the files are not here, and the workflow state has the
    # resolution of the history.  When one fails the state of
    # _second_cycle_state no longer suits this test; the builder's
    # context is not at fault.
    for key in ("files", "strategy"):
      assert at_build["intent"].get(key), (
        "the plan for the state of _second_cycle_state has no %s (%r)"
        % (key, at_build["intent"]))
    assert at_build["files_local"] is False, (
      "perceive did not find the files of the state absent: %r"
      % at_build["files_local"])
    assert at_build["workflow_state"]["resolution"] == \
      HISTORY[0]["analysis"]["resolution"], at_build["workflow_state"]
    # (the type that is not given without one of the session's own)
    assert at_build["workflow_state"]["experiment_type"] == "xray", \
      at_build["workflow_state"]["experiment_type"]
    # the facts that are left out were there to give
    for name in LEFT_OUT_IN_BUILD:
      if name != "mtz_inspection":
        assert at_build["session_info"][name] == \
          state["session_info"][name], (
            "%s of the client did not reach build: %r"
            % (name, at_build["session_info"][name]))
    _check(run.given("build")[0], _given_in_build(state, at_build),
           LEFT_OUT_IN_BUILD, what,
           at_default=() if session_type else WITHOUT_A_SESSION_TYPE)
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
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  for resolution, session_type, changes in CASES:
    run = _Run(_second_cycle_state(
                 resolution=resolution, session_type=session_type,
                 **changes),
               needs_first=("build", "phenix.xtriage"))
    state = run.start
    what = "%s, resolution %s, session type %s" % (
      sorted(changes), resolution, session_type)
    at_default = () if session_type else WITHOUT_A_SESSION_TYPE
    assert [record[:2] for record in run.records][1:] == \
      [("build", "phenix.xtriage")], run.records
    planned, first = run.given("build")
    at_build = run.at_entry["build"][0]
    given = _given_in_build(state, at_build)
    # (so what is left out for the prerequisite was given for the
    # planned program)
    _check(planned, given, LEFT_OUT_IN_BUILD, "build " + what,
           at_default=at_default)
    _check(first, given, LEFT_OUT_OF_PREREQUISITE + NOT_GIVEN_ON_PURPOSE,
           "prerequisite in build " + what, at_default=at_default)
    assert run.final.get("prerequisite_for") == run.records[0][1], \
      run.final.get("prerequisite_for")
    assert run.final.get("command", "").startswith("phenix.xtriage "), \
      run.final.get("command")
  print("  PASSED")


def test_fallback_gets_less():
  """The context of fallback: as that of build, without the plan's
  files and strategy and without the recovery strategies.  A program
  that has to run first is built there with the same context.
  Without a resolution of the session's own, fallback too gives that
  of the workflow state; without an experiment type of the session's
  own, it too gives none."""
  print("Test: fallback_gets_less")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  for (resolution, session_type, changes), needs_first in (
      [(case, None) for case in CASES]
      + [(CASES[0], ("fallback", "phenix.xtriage"))]):
    run = _Run(_second_cycle_state(
                 resolution=resolution, session_type=session_type,
                 **changes),
               build_gives_no_command=True, needs_first=needs_first)
    state = run.start
    what = "%s %s, resolution %s, session type %s" % (
      sorted(changes), needs_first, resolution, session_type)
    at_default = () if session_type else WITHOUT_A_SESSION_TYPE
    nodes = [record[0] for record in run.records]
    # build until the graph gives up on it, then fallback
    assert nodes and nodes[0] == "build", nodes
    assert "fallback" in nodes, nodes
    built = nodes.index("fallback")
    assert set(nodes[:built]) == {"build"}, nodes
    assert set(nodes[built:]) == {"fallback"}, nodes
    assert run.final.get("fallback_used") is True, \
      run.final.get("fallback_used")
    at_build = run.at_entry["build"][0]
    given = _given_in_build(state, at_build)
    for got in run.given("fallback"):
      _check(got, given, LEFT_OUT_IN_FALLBACK + NOT_GIVEN_ON_PURPOSE,
             "fallback " + what, at_default=at_default)
    assert run.final.get("command"), "fallback built no command"
    if needs_first:
      # the second build of fallback is that of the program that has to
      # run first, with the context of the first
      assert run.records[built + 1][1] == needs_first[1], \
        run.records[built + 1][1]
      assert run.final.get("prerequisite_for") == run.records[built][1], \
        run.final.get("prerequisite_for")
      assert run.final["command"].startswith(needs_first[1] + " "), \
        run.final["command"]
  print("  PASSED")


def test_from_state_fills_what_the_graph_leaves_out():
  """CommandContext.from_state, given the state that build is given,
  fills the fields of LEFT_OUT_IN_BUILD (mtz_inspection: it takes it
  from the state, which the graph's state does not carry)."""
  print("Test: from_state_fills_what_the_graph_leaves_out")
  if StateGraph is None:
    print("  SKIPPED (langgraph not available)")
    return
  run = _Run(_second_cycle_state())
  state = run.start
  at_build = run.at_entry["build"][0]
  context = CommandContext.from_state(at_build)
  for name in LEFT_OUT_IN_BUILD:
    if name == "mtz_inspection":
      continue
    assert getattr(context, name) == state["session_info"][name], (
      name, getattr(context, name))
  # mtz_inspection: from_state reads the data file, which is not here ...
  assert context.mtz_inspection is None, context.mtz_inspection
  # ... or takes what the state holds.  The state of the graph has no
  # such key: one that the caller sets does not reach build.
  taken = CommandContext.from_state(
    dict(at_build, mtz_inspection={"is_multi_array": True})).mtz_inspection
  assert taken == {"is_multi_array": True}, taken
  run = _Run(dict(_second_cycle_state(),
                  mtz_inspection={"is_multi_array": True}))
  assert "mtz_inspection" not in run.at_entry["build"][0], (
    "mtz_inspection now reaches build (is it declared in AgentState?): "
    "say here what build does with it")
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
  test_every_field_is_given_or_listed()
  test_build_gets_the_facts_of_the_run()
  test_prerequisite_gets_less()
  test_fallback_gets_less()
  test_from_state_fills_what_the_graph_leaves_out()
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
