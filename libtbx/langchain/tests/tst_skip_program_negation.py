"""Molecular replacement the user rejects is not a task or a stop point.

"skip MR", "do not run phaser", "without MR", "no MR" name the
molecular replacement program in order to reject it.  Read without a
language model (agent/intent_classifier.py and the rules of
agent/directive_extractor.py), such a text must not give a task
("run only that program") or a stop after that program.  The rule is
read for molecular replacement only: for the other programs the
results are the ones of the code before the change.  The rules
write workflow_preferences.skip_programs only where the code before
the change did (the existing skip rules, as for "do not run phaser");
whether a rejected step runs is left to the workflow.  The rules set
no workflow_preferences.model_is_placed for a rejected molecular
replacement or for a statement about a placed model: that flag is
left to the language-model path and the agent's own placement check.
The reader is a set of rules, and wordings outside the cases below
are not covered.

Cases:
  - is_rejected: the words before a position reject what starts there
  - classify_intent: a rejected program is not the task program
  - extract_directives_simple (the call phenix/programs/ai_agent.py
    makes with use_rules_only=True) and
    extract_directives(use_rules_only=True): rejected molecular
    replacement gives no after_program, no stop_after_requested, no
    start_with_program, no model_is_placed, and skip_programs only
    where the code before the change gave it (extract_directives
    returns {} for a text under 10 characters, as before)
  - statements about a placed model ("the model is already
    placed", "i have a placed model", "run phaser to make sure the
    model is placed"): no model_is_placed from the rules
  - other programs ("skip xtriage", "no validation", "skip density
    modification", "confirm no twinning"): the results of the code
    before the change
  - a rejected program beside a requested one
  - "do not skip MR", "never skip MR", "we are not skipping MR",
    "don't omit MR", "cannot skip MR", "don't want to skip MR",
    "avoid skipping MR", "why not run MR", "why not test phaser",
    "try not to skip MR", "do not try to skip MR", "don't accidentally
    skip MR", "without skipping refinement" reject nothing
  - "no MR has been run yet", "there is no MR result" and other
    wordings with "no" before the name: no skip list entry, no task,
    no stop
  - a rejected mention followed by a request for the same step: the
    request is found
  - _detect_actions and is_rejected agree ("not without molecular
    replacement" is a request)
  - requests ("run phaser", "do MR then stop", "stop after phaser"
    and others): the results are the ones of the code before the change
  - language-model path with a stand-in for the model call: the
    classifier no longer writes a stop after the rejected program
  - next consumer, WorkflowEngine.get_workflow_state: with "skip MR"
    STOP is not forced (phaser is left out where an existing skip
    rule puts it on the skip list)
"""
from __future__ import absolute_import, division, print_function

import contextlib
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
if PARENT not in sys.path:
  sys.path.insert(0, PARENT)

# The two modules under test, loaded afresh from this tree.  Run inside
# run_all_tests.py, earlier tests leave stand-ins in sys.modules (for
# example a stand-in agent.intent_classifier) and patched functions in
# the shared modules; these tests use their own copies instead, put in
# sys.modules under both import names while the tests run
# (_modules_under_test) and the earlier entries put back after.
_MODULES_UNDER_TEST = ("intent_classifier", "directive_extractor")
_IMPORT_PREFIXES = ("agent.", "libtbx.langchain.agent.")
_MISSING = object()


def _load_modules_under_test():
  specs = {}
  modules = {}
  for short in _MODULES_UNDER_TEST:
    spec = importlib.util.spec_from_file_location(
      "agent." + short, os.path.join(PARENT, "agent", short + ".py"))
    specs[short] = spec
    modules[short] = importlib.util.module_from_spec(spec)
  return specs, modules


@contextlib.contextmanager
def _modules_under_test(modules):
  saved = {}
  for short, module in modules.items():
    for prefix in _IMPORT_PREFIXES:
      saved[prefix + short] = sys.modules.get(prefix + short, _MISSING)
      sys.modules[prefix + short] = module
  try:
    yield
  finally:
    for name, module in saved.items():
      if module is _MISSING:
        sys.modules.pop(name, None)
      else:
        sys.modules[name] = module


_SPECS, _MODULES = _load_modules_under_test()
with _modules_under_test(_MODULES):
  for _short in _MODULES_UNDER_TEST:
    _SPECS[_short].loader.exec_module(_MODULES[_short])
ic = _MODULES["intent_classifier"]
de = _MODULES["directive_extractor"]

PHASER = "phenix.phaser"

# Texts that reject molecular replacement.
MR_REJECTED = [
  "skip MR",
  "Skip MR",
  "skip molecular replacement",
  "skip the molecular replacement step",
  "do not run phaser",
  "don't run phaser",
  "dont run phaser",
  "do not run MR",
  "don't do molecular replacement",
  "without MR",
  "without phaser",
  "no MR",
  "no MR needed",
  "never run phaser",
  "avoid MR",
  "omit molecular replacement",
  "skip running phaser",
  "skipping MR",
  "do not use the phaser",
  "I want to skip MR",
  "we need to skip MR",
  "no MR please",
  "no MR is needed",
  "no MR required",
  "no MR is required",
  "no MR is necessary",
  "no MR was needed last time",
  "no MR. it has been done",
  "no MR; it was done",
  "no MR\nit was done before",
  "not MR, it was done",
  "do not run MR yet",
  "without MR so far, as it has failed",
  "skip MR, the model is already placed",
  "skip molecular replacement, the model is already placed",
  "no molecular replacement, the model is already placed",
  "do not run phaser; the model has been positioned",
]

# The texts of MR_REJECTED for which the code before the change already
# gave skip_programs=[phenix.phaser] (its skip rules for "do not run
# phaser", "do not use the phaser" and similar); for the other texts
# the rules give no skip_programs.
MR_SKIPPED_BEFORE = (
  "do not run phaser",
  "don't run phaser",
  "dont run phaser",
  "do not use the phaser",
  "do not run phaser; the model has been positioned",
)


def _stop(directives):
  return directives.get("stop_conditions", {})


def _prefs(directives):
  return directives.get("workflow_preferences", {})


def _simple(text):
  """extract_directives_simple; returns (directives, log lines)."""
  logs = []
  return de.extract_directives_simple(text, logs.append), logs


def _check_mr_rejected(text, directives, entry):
  sc = _stop(directives)
  wp = _prefs(directives)
  assert sc.get("after_program") is None, (
    "%s(%r): the text rejects molecular replacement; expected no "
    "after_program, got %r (directives %r)"
    % (entry, text, sc.get("after_program"), directives))
  assert not sc.get("stop_after_requested"), (
    "%s(%r): no stop was asked for; got stop_after_requested=%r "
    "(directives %r)"
    % (entry, text, sc.get("stop_after_requested"), directives))
  assert sc.get("start_with_program") != PHASER, (
    "%s(%r): the rejected program is start_with_program "
    "(directives %r)" % (entry, text, directives))
  expected = [PHASER] if text in MR_SKIPPED_BEFORE else None
  assert wp.get("skip_programs") == expected, (
    "%s(%r): expected skip_programs %r (as before the change), got %r "
    "(directives %r)"
    % (entry, text, expected, wp.get("skip_programs"), directives))
  assert "model_is_placed" not in wp, (
    "%s(%r): the rules set no model_is_placed; got %r (directives %r)"
    % (entry, text, wp.get("model_is_placed"), directives))


def test_is_rejected():
  for text, word, expected in (
      ("skip mr", "mr", True),
      ("do not run phaser", "phaser", True),
      ("without mr", "mr", True),
      ("run phaser", "phaser", False),
      ("do not skip mr", "mr", False),
      ("don't skip the mr step", "mr", False),
      ("never skip mr", "mr", False),
      ("we are not skipping mr", "mr", False),
      ("no need to skip mr", "mr", False),
      ("don't omit mr", "mr", False),
      ("do not avoid mr", "mr", False),
      ("not without mr", "mr", False),
      ("don't ever skip mr", "mr", False),
      ("cannot skip mr", "mr", False),
      ("no skipping mr", "mr", False),
      ("don't want to skip mr", "mr", False),
      ("i want to skip mr", "mr", True),
      ("avoid skipping mr", "mr", False),
      ("why not run mr", "mr", False),
      ("why not mr", "mr", True),
      ("why not run phaser", "phaser", False),
      ("why not do mr", "mr", False),
      ("why not do the mr", "mr", False),
      ("why not use the phaser", "phaser", False),
      ("why not mr", "why", False),
      ("try not to skip mr", "mr", False),
      ("do not try to skip mr", "mr", False),
      ("don't accidentally skip mr", "mr", False),
      ("why not test phaser", "phaser", False),
      ("why not try phaser", "phaser", False),
      ("never try phaser", "phaser", False),
      ("run phaser without skipping refinement", "refinement", False),
      ("just skip mr", "mr", True),
      ("do not skip running phaser", "phaser", False),
      ("skip xtriage, run phaser", "phaser", False),
      # a word that ends like a contraction is no negation
      ("refinement without mr", "mr", True),
      ("an improvement without phaser", "phaser", True),
      ("at the moment skip mr", "mr", True),
      ("dont skip mr", "mr", False),
      ("cant omit mr", "mr", False),
      ("shouldnt avoid mr", "mr", False),
      ("we can't skip mr", "mr", False),
      ("you neednt skip mr", "mr", False),
      ("you needn't skip mr", "mr", False),
      ("we werent skipping mr", "mr", False),
      ("i shant skip mr", "mr", False),
      ("we aint skipping mr", "mr", False),
      ("we mightnt skip mr", "mr", False),
      ("we oughtnt skip mr", "mr", False),
      ("we darent skip mr", "mr", False),
      ("we weren't skipping mr", "mr", False),
      ("we havent skipped phaser, skip mr", "mr", True),
      # a qualified name is read from the start of the whole name
      ("do not run phenix.phaser", "phenix", True),
      ("do not run phenix.phaser", "phaser", True),
      ("do not skip phenix.phaser", "phaser", False),
      ):
    got = ic.is_rejected(text, text.index(word))
    assert got is expected, (
      "is_rejected(%r, position of %r): expected %r, got %r"
      % (text, word, expected, got))


def test_is_rejected_long_word_is_read_quickly():
  """A long unbroken word before the rejection (an earlier form of the
  contraction pattern retried from every character of it)."""
  import time
  text = "x" * 200000 + " skip mr"
  t0 = time.time()
  assert ic.is_rejected(text, text.index("mr")) is True
  text = "x" * 200000 + "n't skip mr"
  assert ic.is_rejected(text, text.index("mr")) is False
  assert time.time() - t0 < 5., time.time() - t0


def test_rejected_program_is_not_the_task():
  for text in MR_REJECTED:
    r = ic.classify_intent(text)
    assert r["task_program"] != PHASER, (
      "classify_intent(%r): the rejected program is the task "
      "program: %r" % (text, r))


def test_rules_only_mr_rejected():
  for text in MR_REJECTED:
    directives, logs = _simple(text)
    _check_mr_rejected(text, directives,
                       "extract_directives_simple")


def test_rules_only_public_entry_mr_rejected():
  for text in MR_REJECTED:
    logs = []
    directives = de.extract_directives(
      text, use_rules_only=True, log_func=logs.append)
    if len(text.strip()) < 10:
      # extract_directives returns {} for a text under 10 characters
      assert directives == {}, (
        "extract_directives(%r, use_rules_only=True): expected {} "
        "for a text under 10 characters, got %r" % (text, directives))
      continue
    _check_mr_rejected(text, directives,
                       "extract_directives[use_rules_only]")


def test_rules_set_no_model_is_placed():
  # the rules-only result for a placement statement is the result
  # for the same text without it
  only_skip, logs = _simple("skip MR")
  assert only_skip == {}, (
    "extract_directives_simple('skip MR'): got %r" % only_skip)
  with_placed, logs = _simple("skip MR, the model is already placed")
  assert with_placed == only_skip, (
    "extract_directives_simple('skip MR, the model is already "
    "placed'): got %r" % with_placed)
  for text in (
      "the model is already placed",
      "The model is placed in the unit cell.",
      "the model has been positioned in the cell",
      "the structure is already solved",
      "the model was already docked into the map",
      "i have a placed model",
      "refine using the placed model",
      "refine this placed model",
      "here is my placed model",
      "no MR, the model is already placed",
      "do not run MR because the model is already placed",
      "run phaser to make sure the model is placed",
      "run phaser to get a placed model",
      "the model is not placed",
      "if the model is placed, refine it",
      "there isn't a placed model",
      ):
    directives, logs = _simple(text)
    assert "model_is_placed" not in _prefs(directives), (
      "extract_directives_simple(%r): the rules set no "
      "model_is_placed; got %r" % (text, directives))
    logs = []
    directives = de.extract_directives(
      text, use_rules_only=True, log_func=logs.append)
    assert "model_is_placed" not in _prefs(directives), (
      "extract_directives(%r, use_rules_only=True): the rules set "
      "no model_is_placed; got %r" % (text, directives))


def test_statement_with_no_gives_no_task_or_stop():
  # the result of the code before the change
  for text in (
      "No MR has been run yet; solve the structure",
      "No MR has been run yet because the required search model is "
      "missing; solve the structure"):
    directives, logs = _simple(text)
    assert directives == {}, (
      "extract_directives_simple(%r): got %r" % (text, directives))
  for text in (
      "no MR has worked",
      "no MR have worked",
      "no MR had worked before",
      "no MR was tried",
      "no MR was done",
      "no MR were possible",
      "no MR is available",
      "no MR been tried so far",
      "no MR yet",
      "no MR done",
      "no MR run",
      "no MR ran",
      "no MR performed",
      "there is no MR result",
      "no MR results",
      "no MR attempt so far",
      "no MR attempts",
      "no molecular replacement has been run",
      "there is no MR solution yet",
      "we have no MR solution",
      "no MR solutions",
      ):
    directives, logs = _simple(text)
    assert "skip_programs" not in _prefs(directives), (
      "extract_directives_simple(%r): no skip list entry; got %r"
      % (text, directives))
    assert _stop(directives).get("after_program") is None, (
      "extract_directives_simple(%r): no stop was asked for; got %r"
      % (text, directives))
    r = ic.classify_intent(text)
    assert r["task_program"] is None, (
      "classify_intent(%r): no program was asked for; got %r"
      % (text, r))
  # the request after the rejected step is the stop point
  for text in ("no MR, just refine", "no MR, just run refinement"):
    directives, logs = _simple(text)
    assert directives == {"stop_conditions": _STOP_AFTER(
        "phenix.refine")}, (
      "extract_directives_simple(%r): got %r" % (text, directives))


def test_rules_only_adds_no_skip_entry():
  # wordings that are not rejections, and rejections: the rules-only
  # path gives no skip_programs where the code before the change gave
  # none (whether molecular replacement runs is left to the workflow)
  for text in ("Avoid skipping MR", "Why not run MR?",
               "No MR has been run yet because the required search "
               "model is missing; solve the structure",
               "skip MR", "without MR", "no MR is needed",
               "no MR has worked", "skip MR solution"):
    for entry, directives in (
        ("extract_directives_simple", _simple(text)[0]),
        ("extract_directives[use_rules_only]", de.extract_directives(
          text, use_rules_only=True, log_func=lambda m: None))):
      assert "skip_programs" not in _prefs(directives), (
        "%s(%r): expected no skip_programs (none before the change), "
        "got %r" % (entry, text, directives))


# Other programs: the rejection rule is read for molecular replacement
# only, so these give the results of the code before the change
# (text, task program of classify_intent, extract_directives_simple).
OTHER_PROGRAMS_AS_BEFORE = [
  ('skip xtriage', 'phenix.xtriage',
   {'stop_conditions': {'max_refine_cycles': 1,
                        'skip_validation': True},
    'workflow_preferences': {'skip_programs': ['phenix.xtriage']}}),
  ('do not run xtriage', 'phenix.xtriage',
   {'stop_conditions': {'max_refine_cycles': 1,
                        'skip_validation': True},
    'workflow_preferences': {'skip_programs': ['phenix.xtriage']}}),
  ('skip autobuild', 'phenix.autobuild',
   {'stop_conditions': {'skip_validation': True},
    'workflow_preferences': {'skip_programs': ['phenix.autobuild']}}),
  ("don't run mtriage", 'phenix.mtriage',
   {'stop_conditions': {'max_refine_cycles': 1,
                        'skip_validation': True},
    'workflow_preferences': {'skip_programs': ['phenix.mtriage']}}),
  ('no validation', 'phenix.molprobity',
   {'stop_conditions': {'max_refine_cycles': 1,
                        'skip_validation': True},
    'workflow_preferences': {'skip_programs': ['phenix.molprobity']}}),
  ('do not fit the ligand', 'phenix.ligandfit',
   {'stop_conditions': {'after_program': 'phenix.ligandfit',
                        'skip_validation': True,
                        'stop_after_requested': True},
    'workflow_preferences': {'model_is_placed': True,
                             'prefer_programs': ['phenix.ligandfit']}}),
  ('no twinning', 'phenix.xtriage',
   {'stop_conditions': {'after_program': 'phenix.xtriage',
                        'skip_validation': True,
                        'stop_after_requested': True}}),
  ('confirm no twinning', 'phenix.xtriage',
   {'stop_conditions': {'after_program': 'phenix.xtriage',
                        'skip_validation': True,
                        'stop_after_requested': True}}),
  ('skip density modification', 'phenix.resolve_cryo_em',
   {'stop_conditions': {'after_program': 'phenix.resolve_cryo_em',
                        'skip_validation': True,
                        'stop_after_requested': True}}),
  ('do not run density modification', 'phenix.resolve_cryo_em',
   {'stop_conditions': {'after_program': 'phenix.resolve_cryo_em',
                        'skip_validation': True,
                        'stop_after_requested': True}}),
  ('do not run polder', 'phenix.polder',
   {'stop_conditions': {'after_program': 'phenix.polder',
                        'skip_validation': True,
                        'stop_after_requested': True},
    'workflow_preferences': {'prefer_programs': ['phenix.polder']}}),
  ("don't run xtriage, run phaser", 'phenix.xtriage',
   {'stop_conditions': {'start_with_program': 'phenix.xtriage'},
    'workflow_preferences': {'skip_programs': ['phenix.xtriage']}}),
  ('run phaser without ever skipping refinement', 'phenix.phaser',
   {'stop_conditions': {'start_with_program': 'phenix.phaser'}}),
  # tutorial patterns
  ('In this tutorial, skip polder.', None,
   {'stop_conditions': {'after_program': 'phenix.polder',
                        'skip_validation': True,
                        'stop_after_requested': True}}),
]


def test_other_programs_as_before():
  for text, task, expected in OTHER_PROGRAMS_AS_BEFORE:
    r = ic.classify_intent(text)
    assert r["task_program"] == task, (
      "classify_intent(%r): expected task program %r (as before the "
      "change), got %r" % (text, task, r))
    directives, logs = _simple(text)
    assert directives == expected, (
      "extract_directives_simple(%r): expected %r (as before the "
      "change), got %r" % (text, expected, directives))
  # _detect_actions: other actions are read as before the change
  for text, expected in (
      ("don't refine yet; run xtriage, then refine and stop",
       [("analyze", 22)]),
      ("do not run xtriage", [("analyze", 11)]),
      ("do not run polder yet; wait for my word, then run polder",
       [("polder", 11)])):
    actions = de._detect_actions(text)
    assert actions == expected, (
      "_detect_actions(%r): expected %r (as before the change), got %r"
      % (text, expected, actions))


def test_rejected_program_beside_a_requested_one():
  # the requested program is the task
  for text, task in (
      ("skip MR and run xtriage", "phenix.xtriage"),
      ("do not run phaser, run xtriage", "phenix.xtriage"),
      ("skip MR, refine the model", "phenix.refine"),
      ("refine without MR", "phenix.refine"),
      ):
    r = ic.classify_intent(text)
    assert r["task_program"] == task, (
      "classify_intent(%r): expected task program %r, got %r"
      % (text, task, r))
  directives, logs = _simple("do not run phaser, run xtriage")
  assert _stop(directives).get("after_program") == "phenix.xtriage", (
    "'do not run phaser, run xtriage': expected a stop after "
    "xtriage, got %r" % directives)
  assert _stop(directives).get("start_with_program") != PHASER, (
    "'do not run phaser, run xtriage': start_with_program is the "
    "rejected program: %r" % directives)
  assert _prefs(directives).get("skip_programs") == [PHASER], (
    "'do not run phaser, run xtriage': got %r" % directives)
  directives, logs = _simple("do not use phaser, refine and stop")
  assert directives == {
    "stop_conditions": {"after_program": "phenix.refine",
                        "skip_validation": True,
                        "stop_after_requested": True},
    "workflow_preferences": {"skip_programs": [PHASER]}}, (
    "'do not use phaser, refine and stop': got %r" % directives)
  directives, logs = _simple(
    "do not run molecular replacement; refine only")
  assert _stop(directives).get("start_with_program") != PHASER, (
    "'do not run molecular replacement; refine only': "
    "start_with_program is the rejected program: %r" % directives)
  assert "skip_programs" not in _prefs(directives), (
    "'do not run molecular replacement; refine only': no skip entry "
    "(none before the change); got %r" % directives)
  # in a text that is not read for program names alone (it has the
  # word "structure"), only a later MR request is looked for after the
  # rejected one: no task (before the change: phaser); the stop is
  # after xtriage
  text = "do not run phaser on this structure, just run xtriage"
  r = ic.classify_intent(text)
  assert r["task_program"] is None, (
    "classify_intent(%r): expected no task program, got %r" % (text, r))
  directives, logs = _simple(text)
  assert _stop(directives).get("after_program") == "phenix.xtriage", (
    "extract_directives_simple(%r): expected a stop after xtriage, "
    "got %r" % (text, directives))
  # a program the first trigger scan picks is the task, as before the
  # change; a later program named under the same trigger is not
  # looked for
  text = ("run a quick check with xtriage; don't run "
          "phenix.model_vs_data; skip MR")
  r = ic.classify_intent(text)
  assert r["task_program"] == "phenix.xtriage", (
    "classify_intent(%r): expected task program xtriage (as before "
    "the change), got %r" % (text, r))
  directives, logs = _simple(text)
  assert directives == {"stop_conditions": _STOP_AFTER("phenix.xtriage")}, (
    "extract_directives_simple(%r): got %r" % (text, directives))
  # a later accepted MR request after a rejected one and a rejected
  # other program between (as before the change)
  text = "do not run MR yet; do not run xtriage; run MR on this structure"
  r = ic.classify_intent(text)
  assert r["task_program"] == PHASER, (
    "classify_intent(%r): expected task program phaser (as before the "
    "change), got %r" % (text, r))
  # the stop is after the requested step, not after the rejected one
  text = "refine without molecular replacement and stop"
  directives, logs = _simple(text)
  assert directives == {
    "stop_conditions": {"after_program": "phenix.refine",
                        "skip_validation": True,
                        "stop_after_requested": True}}, (
    "extract_directives_simple(%r): got %r" % (text, directives))
  directives, logs = _simple("skip phaser and stop after refinement")
  assert _stop(directives).get("after_program") == "phenix.refine", (
    "'skip phaser and stop after refinement': got %r" % directives)
  assert _prefs(directives).get("skip_programs") == [PHASER], (
    "'skip phaser and stop after refinement': got %r" % directives)


def test_qualified_name_and_other_program():
  # "phenix.phaser": the classifier (at "phenix."), the actions and the
  # tutorial patterns (at "phaser") read the same rejection
  for text in ("do not run phenix.phaser on this structure",
               "do not run phenix.phaser"):
    r = ic.classify_intent(text)
    assert r["task_program"] != PHASER, (
      "classify_intent(%r): the rejected program is the task program: "
      "%r" % (text, r))
    directives, logs = _simple(text)
    assert directives == {}, (
      "extract_directives_simple(%r): expected {}, got %r"
      % (text, directives))
  # an MR request in a later example does not replace the program that
  # the direct alias match gives (as before the change)
  text = "run a quick xtriage check; skip MR; 'run MR' is only an example"
  r = ic.classify_intent(text)
  assert r["task_program"] == "phenix.xtriage", (
    "classify_intent(%r): expected task program xtriage (as before the "
    "change), got %r" % (text, r))
  directives, logs = _simple(text)
  assert directives == {"stop_conditions": _STOP_AFTER("phenix.xtriage")}, (
    "extract_directives_simple(%r): got %r" % (text, directives))
  # the same with "run MR" in double quotes ("MR'" above is not the
  # word MR): the classifier as before the change; the rules read "run
  # MR" as a later request (start with xtriage, no stop; before the
  # change: a stop after xtriage)
  text = 'run a quick xtriage check; skip MR; "run MR" is only an example'
  r = ic.classify_intent(text)
  assert r["task_program"] == "phenix.xtriage", (
    "classify_intent(%r): expected task program xtriage (as before the "
    "change), got %r" % (text, r))
  directives, logs = _simple(text)
  assert directives == {"stop_conditions": {
    "start_with_program": "phenix.xtriage"}}, (
    "extract_directives_simple(%r): got %r" % (text, directives))


_LIBTBX_ONLY_SCRIPT = """
import sys
sys.path.insert(0, sys.argv[1])
try:
  import agent
  print("TOP-LEVEL AGENT")
except ImportError:
  pass
from libtbx.langchain.agent import intent_classifier as ic
from libtbx.langchain.agent import directive_extractor as de
print(ic.__file__)
for t in sys.argv[2:]:
  print("%s|%s|%s" % (t, ic.classify_intent(t)["task_program"],
                      de.extract_directives_simple(t).get(
                        "stop_conditions", {}).get("after_program")))
"""


def test_import_with_libtbx_package_only():
  # the installed agent imports libtbx.langchain.agent; no top-level
  # "agent" package: a stand-in package "libtbx" holding this folder
  # as "langchain", run in a new interpreter (-I: no user paths)
  import shutil, subprocess, tempfile
  top = tempfile.mkdtemp()
  try:
    os.mkdir(os.path.join(top, "libtbx"))
    open(os.path.join(top, "libtbx", "__init__.py"), "w",
         encoding="utf-8").close()
    os.symlink(PARENT, os.path.join(top, "libtbx", "langchain"))
    texts = ["skip MR; run it later; run phenix.phaser on this structure",
             "run phenix.refine"]
    out = subprocess.check_output(
      [sys.executable, "-I", "-c", _LIBTBX_ONLY_SCRIPT, top] + texts,
      cwd=top, stderr=subprocess.STDOUT, universal_newlines=True)
  finally:
    shutil.rmtree(top)
  lines = out.strip().splitlines()
  assert "TOP-LEVEL AGENT" not in lines, out
  assert lines[0].startswith(top), (
    "the modules are not the ones of the stand-in package: %r" % out)
  assert lines[1:] == [
    "%s|%s|%s" % (texts[0], PHASER, PHASER),
    "%s|phenix.refine|phenix.refine" % texts[1]], out


def test_mr_names_are_the_classifier_aliases():
  # the names looked at for a rejected MR mention are the classifier's
  # aliases of phaser
  assert de._MR_NAMES == tuple(ic._PROGRAM_ALIASES[PHASER]), (
    de._MR_NAMES, ic._PROGRAM_ALIASES[PHASER])


def test_mr_keyword_before_punctuation():
  # _detect_actions, MR, in a text that rejects an MR mention: "mr"
  # counts before , ; . ) ! ? and at the end of the text (the
  # classifier and the tutorial patterns read these); not inside
  # "nmr", in "mr-sad", "mr/sad" or "mrbump", before "'s" or in a file
  # name ("mr.mtz", "my_mr.mtz", "mr_run.log").  With no rejected
  # mention: as before the change ("mr " inside "nmr " counts there)
  for text, expected in (
      ("skip mr; run xtriage, then mr, and stop", 27),
      ("skip mr; run xtriage, then mr; stop", 27),
      ("skip mr; run xtriage, then mr. stop", 27),
      ("skip mr; run xtriage, then (mr) and stop", 28),
      ("skip mr; run xtriage, then mr! stop", 27),
      ("skip mr; run xtriage, then mr? stop", 27),
      ("skip mr; run xtriage, then mr", 27),
      ("skip mr; run xtriage, then mr-sad", None),
      ("skip mr; run xtriage, then mr/sad", None),
      ("skip mr; run xtriage, then mrbump", None),
      ("skip mr; run xtriage on mr.mtz", None),
      ("skip mr; run xtriage on mr.pdb", None),
      ("skip mr; run xtriage on my_mr.mtz", None),
      ("skip mr; run xtriage on mr_run.log", None),
      ("skip mr; run xtriage, then mr.\nstop", 27),
      ("skip mr; run xtriage, then mr.", 27),
      ("skip mr; run xtriage (then mr.) and stop", 27),
      ("skip mr; run xtriage, then mr's search", None),
      ("skip mr; i have an nmr model; run xtriage, then mr", 48),
      ("i have an nmr model; run xtriage, then mr", 11),
      # the name of several words starts a word and may go on; its
      # words may be apart by any white space
      ("skip mr; run xtriage, then molecular replacements", 27),
      ("skip mr; run xtriage, then molecular  replacement", 27),
      ("skip mr; run xtriage, then molecular\treplacement", 27),
      ("skip mr; run xtriage, then molecular\n replacement", 27),
      ("skip mr; run xtriage, then biomolecular replacement", None),
      ("skip mr; run xtriage, then phasertng", None),
      ):
    actions = dict(de._detect_actions(text))
    assert actions.get("solve") == expected, (
      "_detect_actions(%r): expected solve at %r, got %r"
      % (text, expected, actions))


def test_request_after_a_rejected_mention():
  # molecular replacement: the later request stands
  # (the result of the code before the change)
  text = "do not run MR yet; run MR and stop"
  directives, logs = _simple(text)
  assert directives == {"stop_conditions": {
    "after_program": PHASER, "skip_validation": True,
    "stop_after_requested": True}}, (
    "extract_directives_simple(%r): got %r" % (text, directives))
  # an "mr" in a file name is no request (the result of the code before
  # the change: stop after xtriage), with or without a rejected mention
  for text in ("skip MR; run xtriage on mr.mtz and stop",
               "skip MR; run xtriage on MR.pdb and stop",
               "skip MR; run xtriage on my_mr.mtz and stop",
               "skip MR; run xtriage on mr_run.log and stop",
               "run xtriage on mr.mtz and stop"):
    directives, logs = _simple(text)
    assert directives == {"stop_conditions": {
      "after_program": "phenix.xtriage", "skip_validation": True,
      "stop_after_requested": True}}, (
      "extract_directives_simple(%r): got %r" % (text, directives))
  # with a rejected mention every reader takes "mr" as MR only where it
  # is the word MR (not "MR-SAD", "MR/SAD", "MR's", "mr.mtz"): the
  # classifier's look further after a trigger, its path 2, the actions
  # and the tutorial patterns.  Full results (task, directives):
  mr_sad = {"workflow_preferences": {
    "use_mr_sad": True, "use_experimental_phasing": True}}
  stop_phaser = {"stop_conditions": {
    "after_program": PHASER, "skip_validation": True,
    "stop_after_requested": True}}
  for text, task, expected in (
      # as before the change
      ("skip MR; check the structure first; check MR-SAD results",
       None, mr_sad),
      ("skip MR; check the structure first; check MR/SAD results",
       None, {}),
      ("skip MR; check the structure first; check MR's results",
       None, {}),
      ("skip MR; check the structure first; check mr.mtz", None, {}),
      ("skip MR; check the structure first; check MR-SAD", None, mr_sad),
      # the word MR in the same place is a request
      ("skip MR; check the structure first; check MR results",
       PHASER, stop_phaser),
      # before the change: task phaser and a stop after phaser
      ("skip MR; check MR-SAD results", None, mr_sad),
      # "skip MR-SAD" rejects no MR mention: as before the change
      ("skip MR-SAD; run MR", PHASER,
       dict(stop_phaser, **mr_sad)),
      ("check MR-SAD results", PHASER, dict(stop_phaser, **mr_sad)),
      ("check MR-SAD results on this structure", PHASER,
       dict(stop_phaser, **mr_sad)),
      # path 2 (a name with no trigger), as before the change where no
      # MR mention is rejected
      ("phasing by MR-SAD", PHASER, dict(stop_phaser, **mr_sad)),
      ("phasing with mr.mtz", PHASER, stop_phaser),
      ("skip MR; phasing by MR", PHASER, stop_phaser),
      # before the change: task phaser and a stop after phaser
      ("skip MR; phasing by MR-SAD", None, mr_sad),
      ("skip MR; phasing with mr.mtz", None, {}),
      # a rejected "mr" that is not the word MR rejects no MR mention:
      # the classifier and the rules as before the change
      ("do not run MR-SAD on this structure", PHASER,
       dict(stop_phaser, **mr_sad)),
      ("do not run MR/SAD on this structure", PHASER, stop_phaser),
      ("do not run mr.mtz on this structure", PHASER, stop_phaser),
      ("do not run MR's search", PHASER, stop_phaser),
      ("skip MR-SAD", PHASER, dict(stop_phaser, **mr_sad)),
      # beside a rejected MR mention, a rejected other program picked
      # first stays the task (the rule is read for MR only; as before
      # the change)
      ("skip MR; do not run xtriage on this structure", "phenix.xtriage",
       {"stop_conditions": {"skip_validation": True,
                            "max_refine_cycles": 1},
        "workflow_preferences": {"skip_programs": ["phenix.xtriage"]}})):
    r = ic.classify_intent(text)
    assert r["task_program"] == task, (
      "classify_intent(%r): expected task %r, got %r" % (text, task, r))
    directives, logs = _simple(text)
    assert directives == expected, (
      "extract_directives_simple(%r): expected %r, got %r"
      % (text, expected, directives))
  for text, position, expected in (
      ("check mr", 6, True), ("check mr-sad", 6, False),
      ("check mr/sad", 6, False), ("check mr's", 6, False),
      ("check mr.mtz", 6, False), ("check my_mr.mtz", 9, False),
      ("check mr.", 6, True), ("check phaser", 6, True)):
    assert de._mr_name_at(text, position) == expected, (
      "_mr_name_at(%r, %d): expected %r" % (text, position, expected))
    assert ic._mr_name_at(text, position) == expected, (
      "intent_classifier._mr_name_at(%r, %d): expected %r"
      % (text, position, expected))
  for text, expected in (("skip mr-sad; run mr", False),
                         ("skip mr.mtz", False), ("skip mr", True)):
    assert de._mr_mention_rejected(text) == expected, (
      "_mr_mention_rejected(%r): expected %r" % (text, expected))
  # with a rejected mention, the tutorial patterns ("test ... MR") do
  # not read "mr" inside a file name either: no stop (before the
  # change: a stop after phaser)
  for text in ("skip MR; test the data in my_mr.mtz",
               "skip MR; try the data in mr_run.log",
               "skip MR; then test my_mr.mtz"):
    directives, logs = _simple(text)
    assert directives == {}, (
      "extract_directives_simple(%r): got %r" % (text, directives))
  # the later request before "!" or "?", or written with two spaces:
  # start with xtriage and stop after phaser, as with "MR." and one
  # space
  for text in (
      "run xtriage; do not run MR yet; later run MR. Then stop.",
      "run xtriage; do not run MR yet; later run MR! Then stop.",
      "run xtriage; do not run MR yet; later run MR? Then stop.",
      "run xtriage; do not run MR yet; later run molecular "
      "replacement and stop",
      "run xtriage; do not run MR yet; later run molecular  "
      "replacement and stop"):
    directives, logs = _simple(text)
    assert directives == {"stop_conditions": {
      "after_program": PHASER, "skip_validation": True,
      "stop_after_requested": True,
      "start_with_program": "phenix.xtriage"}}, (
      "extract_directives_simple(%r): got %r" % (text, directives))
  # a trigger that names no program between them ("run it later")
  text = "do not run MR yet; run it later; run MR on this structure"
  r = ic.classify_intent(text)
  assert r["task_program"] == PHASER, (
    "classify_intent(%r): expected the result of before the change "
    "(task program phaser), got %r" % (text, r))
  # the rejected request and the later one under different triggers
  # ("run" / "do"; as before the change)
  text = "do not run MR yet; do MR on this structure"
  r = ic.classify_intent(text)
  assert r["task_program"] == PHASER, (
    "classify_intent(%r): expected the result of before the change "
    "(task program phaser), got %r" % (text, r))
  # a match that names no program before the rejected request ("do
  # not"), or a rejected mention without a trigger ("skip MR"): the
  # later request is found (before the change: no task)
  for text in ("do not do MR yet; do MR on this structure",
               "skip MR; run it later; run MR on this structure"):
    r = ic.classify_intent(text)
    assert r["task_program"] == PHASER, (
      "classify_intent(%r): expected task program phaser, got %r"
      % (text, r))
  # with no rejected MR request first, only the first trigger is
  # looked at (as before the change)
  text = "run it later; run MR on this structure"
  r = ic.classify_intent(text)
  assert r["task_program"] is None, (
    "classify_intent(%r): expected no task program, got %r" % (text, r))
  # after a rejected MR request only a later MR request is looked
  # for: no task (before the change: phaser)
  text = "do not run MR yet; run it later; run xtriage on this structure"
  r = ic.classify_intent(text)
  assert r["task_program"] is None, (
    "classify_intent(%r): expected no task program, got %r" % (text, r))
  directives, logs = _simple("skip MR for now; later do MR")
  assert "skip_programs" not in _prefs(directives), (
    "'skip MR for now; later do MR': MR is asked for; got %r"
    % directives)
  # the existing skip rule for "do not run phaser" (as before the
  # change); no stop after the rejected program
  directives, logs = _simple("skip MR, do not run phaser at all")
  assert directives == {
    "workflow_preferences": {"skip_programs": [PHASER]}}, (
    "'skip MR, do not run phaser at all': got %r" % directives)
  # _detect_actions reads a cancelled rejection as is_rejected does
  # (the result of the code before the change)
  text = "run xtriage and stop, but not without molecular replacement"
  actions = de._detect_actions(text)
  assert actions == [("analyze", 4), ("solve", 38)], (
    "_detect_actions(%r): got %r" % (text, actions))
  directives, logs = _simple(text)
  assert directives == {"stop_conditions": {
    "after_program": PHASER, "skip_validation": True,
    "start_with_program": "phenix.xtriage",
    "stop_after_requested": True}}, (
    "extract_directives_simple(%r): got %r" % (text, directives))
  actions = de._detect_actions("do not run the phaser; refine and stop")
  assert actions == [("refine", 23)], (
    "_detect_actions('do not run the phaser; refine and stop'): "
    "got %r" % actions)
  # classifier: a rejected MR request is passed over, a later one
  # counts (with "structure" in the text the program names alone are
  # not read)
  # short text, program names alone: the later mention counts
  text = "skip MR now, MR later"
  r = ic.classify_intent(text)
  assert r["task_program"] == PHASER, (
    "classify_intent(%r): expected task program %r, got %r"
    % (text, PHASER, r))
  text = "skip MR for now; later run phaser on this structure"
  r = ic.classify_intent(text)
  assert r["task_program"] == PHASER, (
    "classify_intent(%r): expected task program %r, got %r"
    % (text, PHASER, r))
  # molecular replacement, one-word keyword: the later request counts
  text = "do not run phaser yet; run xtriage, then phaser and stop"
  actions = de._detect_actions(text)
  assert actions == [("analyze", 27), ("solve", 41)], (
    "_detect_actions(%r): got %r" % (text, actions))
  # the MR keywords are matched as before the change: "phaser" as a
  # word, "mr " as text
  for text, expected in (
      ("run phasertng and stop", []),
      ("run xtriage, then mr (search model 1abc) and stop",
       [("analyze", 4), ("solve", 18)])):
    actions = de._detect_actions(text)
    assert actions == expected, (
      "_detect_actions(%r): expected %r (as before the change), got %r"
      % (text, expected, actions))


def test_not_rejections():
  # "do not skip MR": nothing is rejected (result as before the change)
  r = ic.classify_intent("do not skip MR")
  assert r["task_program"] == PHASER, (
    "classify_intent('do not skip MR'): got %r" % r)
  directives, logs = _simple("do not skip MR")
  assert "skip_programs" not in _prefs(directives), (
    "'do not skip MR': got %r" % directives)
  r = ic.classify_intent("don't skip the MR step")
  assert r["task_program"] == PHASER, (
    "classify_intent(\"don't skip the MR step\"): got %r" % r)
  directives, logs = _simple("don't skip the MR step")
  assert "skip_programs" not in _prefs(directives), (
    "\"don't skip the MR step\": got %r" % directives)
  for text in ("never skip MR", "we are not skipping MR",
               "no need to skip MR", "don't omit MR", "do not avoid MR",
               "not without MR",
               # an adverb between the negation and the rejection
               "don't ever skip MR", "do not ever skip MR",
               "never ever skip MR", "don't just skip MR",
               "do not simply skip MR", "do not really skip MR",
               "don't actually omit MR", "do not also skip MR",
               "do not even skip MR",
               # cannot, must not, should not; "no skipping"
               "cannot skip MR", "can not skip MR", "can't skip MR",
               "couldn't skip MR", "we must not skip MR",
               "mustn't skip MR", "should not omit MR",
               "shouldn't avoid MR", "we cannot ever skip MR",
               "cannot just omit MR", "no skipping MR",
               "no skipping the MR step", "no omitting MR",
               "no avoiding MR",
               # a verb with "to" between the negation and the rejection
               "I don't want to skip MR", "don't want to skip MR",
               "i do not wish to skip MR", "do not need to omit MR",
               "we don't have to avoid MR", "i would not like to skip MR",
               "we did not mean to skip MR", "we do not intend to skip MR",
               "we never want to skip MR",
               "i don't really want to skip MR",
               # "avoid skipping"; the suggestion "why not run"
               "Avoid skipping MR", "I want to avoid skipping MR",
               "Why not run MR?", "why not use phaser", "why not do MR",
               "why not run the phaser"):
    r = ic.classify_intent(text)
    assert r["task_program"] == PHASER, (
      "classify_intent(%r): expected the result of before the "
      "change (task program phaser), got %r" % (text, r))
    directives, logs = _simple(text)
    assert "skip_programs" not in _prefs(directives), (
      "extract_directives_simple(%r): nothing is rejected; got %r"
      % (text, directives))
  # MR-SAD is another method; no MR solution is a statement
  for text in ("skip MR-SAD", "skip MR solution",
               "skip the MR solution step", "do not use the MR solution",
               "no MR solution was found, run phaser again",
               "without phaser-voyager"):
    directives, logs = _simple(text)
    assert PHASER not in _prefs(directives).get("skip_programs", []), (
      "extract_directives_simple(%r): phaser is on the skip list: %r"
      % (text, directives))


# Requests: the results of the code before the change
# (text, task program of classify_intent, extract_directives_simple).
_STOP_AFTER = lambda program: {
  "after_program": program, "skip_validation": True,
  "stop_after_requested": True}
REQUESTS = [
  ("run phaser", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("just run phaser", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("run MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("do MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("do MR then stop", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("stop after phaser", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("run phaser and stop", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("run molecular replacement", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("run phenix.phaser", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("try MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("phaser", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("use MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("run phaser with the search model and stop", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("Avoid skipping MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("Why not run MR?", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  # "why not do (the)" at the name of the program
  ("run xtriage; why not do MR and stop?", "phenix.xtriage",
   {"stop_conditions": {"after_program": PHASER, "skip_validation": True,
                        "start_with_program": "phenix.xtriage",
                        "stop_after_requested": True}}),
  ("run xtriage; why not do the MR and stop?", "phenix.xtriage",
   {"stop_conditions": {"after_program": PHASER, "skip_validation": True,
                        "start_with_program": "phenix.xtriage",
                        "stop_after_requested": True}}),
  # "why not" before the trigger "run" / "do" / "check"; with
  # "structure" in the text the program names alone are not read
  ("why not run phaser on this structure?", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("why not do MR on this structure?", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("why not check phaser on this structure?", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("try not to skip MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("please try not to skip MR", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("try not to avoid MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("try not to omit MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  # "why not try / test" at the tutorial verb
  ("Why not test phaser on this structure?", None,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("why not try phaser on this structure", None,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("Do not try to skip MR", PHASER, {"stop_conditions": _STOP_AFTER(PHASER)}),
  # the tutorial pattern is read at the program name, not at the verb
  ("do not try to skip MR on this structure", None,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("never try phaser on this structure", None,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("do not check whether the MR solution on this structure is right",
   None, {"stop_conditions": _STOP_AFTER(PHASER)}),
  # a rejected name after the verb: the other name after it is read
  ("try phaser on this structure, then skip MR", None,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("please don't accidentally skip MR", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  # the molecular replacement action is placed at the earliest accepted
  # mention of any of its names (an MR reminder after the request, a
  # cancelled rejection first, a rejected mention first)
  ("run phaser then refine and stop; do not skip molecular replacement",
   None, {"stop_conditions": {"after_program": "phenix.refine",
                              "skip_validation": True,
                              "start_with_program": PHASER,
                              "stop_after_requested": True}}),
  ("do not skip MR; run phaser then refine and stop", None,
   {"stop_conditions": {"after_program": "phenix.refine",
                        "skip_validation": True,
                        "start_with_program": PHASER,
                        "stop_after_requested": True}}),
  ("skip molecular replacement for now; later run phaser then refine "
   "and stop", None,
   {"stop_conditions": {"after_program": "phenix.refine",
                        "skip_validation": True,
                        "start_with_program": PHASER,
                        "stop_after_requested": True}}),
  # a later mention by a shorter name does not move it
  ("run molecular replacement then refine and stop; phaser is installed",
   None, {"stop_conditions": {"after_program": "phenix.refine",
                              "skip_validation": True,
                              "start_with_program": PHASER,
                              "stop_after_requested": True}}),
  # "MR," after a rejected mention is the MR action
  ("do not run MR yet; run MR, then refine and stop", None,
   {"stop_conditions": {"after_program": "phenix.refine",
                        "skip_validation": True,
                        "start_with_program": PHASER,
                        "stop_after_requested": True}}),
  # with a rejected MR mention first ("skip MR for now"): the earliest
  # accepted name places the action, the tutorial patterns are read at
  # the name (the results of before the change)
  ("skip MR for now; run phaser then refine and stop; do not skip "
   "molecular replacement", None,
   {"stop_conditions": {"after_program": "phenix.refine",
                        "skip_validation": True,
                        "start_with_program": PHASER,
                        "stop_after_requested": True}}),
  ("skip MR for now; run molecular replacement then refine and stop; "
   "MR is the first step", None,
   {"stop_conditions": {"after_program": "phenix.refine",
                        "skip_validation": True,
                        "start_with_program": PHASER,
                        "stop_after_requested": True}}),
  ("skip MR for now. Why not test phaser on this structure?", None,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("skip MR for now; do not check whether the MR solution on this "
   "structure is right", None, {"stop_conditions": _STOP_AFTER(PHASER)}),
  # no rejected MR name ("molecular replacements" is not one): the
  # tutorial pattern as before the change
  ("test the data, then skip molecular replacements on this structure",
   None, {"stop_conditions": _STOP_AFTER(PHASER)}),
  # no rejected MR mention: as before the change ("MR," and "(MR)"
  # are not the MR action there, "mr " inside "NMR " is)
  ("run MR, then refine and stop", None,
   {"stop_conditions": _STOP_AFTER("phenix.refine")}),
  ("run xtriage then (MR) and stop", "phenix.xtriage",
   {"stop_conditions": _STOP_AFTER("phenix.xtriage")}),
  ("refine, no need for MR", PHASER,
   {"stop_conditions": _STOP_AFTER(PHASER)}),
  ("I have an NMR model; run xtriage, then run phaser and stop", None,
   {"stop_conditions": {"after_program": PHASER, "skip_validation": True,
                        "start_with_program": "phenix.xtriage",
                        "stop_after_requested": True}}),
  # both actions are kept, no stop
  ("run phaser without skipping refinement", PHASER,
   {"stop_conditions": {"start_with_program": PHASER}}),
  ("solve the structure with MR", None, {}),
  ("run phaser then refine", None,
   {"stop_conditions": {"start_with_program": PHASER}}),
  ("only run xtriage", "phenix.xtriage",
   {"stop_conditions": _STOP_AFTER("phenix.xtriage")}),
  ("check for twinning", "phenix.xtriage",
   {"stop_conditions": _STOP_AFTER("phenix.xtriage")}),
  ("refine the model", "phenix.refine",
   {"stop_conditions": _STOP_AFTER("phenix.refine")}),
  ("stop after refinement", "phenix.refine",
   {"stop_conditions": _STOP_AFTER("phenix.refine")}),
  ("validate the model", "phenix.molprobity",
   {"stop_conditions": _STOP_AFTER("phenix.molprobity")}),
  ("sharpen the map", "phenix.map_sharpening",
   {"stop_conditions": _STOP_AFTER("phenix.map_sharpening")}),
  ("fit ligand", "phenix.ligandfit",
   {"stop_conditions": _STOP_AFTER("phenix.ligandfit"),
    "workflow_preferences": {"model_is_placed": True,
                             "prefer_programs": ["phenix.ligandfit"]}}),
]


def test_requests_as_before():
  for text, task, expected in REQUESTS:
    r = ic.classify_intent(text)
    assert r["task_program"] == task, (
      "classify_intent(%r): expected task program %r, got %r"
      % (text, task, r))
    directives, logs = _simple(text)
    assert directives == expected, (
      "extract_directives_simple(%r): expected %r, got %r"
      % (text, expected, directives))


def _extract_with_stand_in(user_advice, response):
  """extract_directives with a stand-in for the language-model call."""
  logs = []
  saved_call = de._call_llm
  def stand_in_call(prompt, provider, model, log):
    return response
  de._call_llm = stand_in_call
  try:
    result = de.extract_directives(
      user_advice, provider="stand_in", log_func=logs.append)
  finally:
    de._call_llm = saved_call
  return result, logs


def test_llm_path_no_stop_after_rejected_program():
  response = ('{"workflow_preferences": '
              '{"skip_programs": ["phenix.phaser"]}}')
  for text in ("skip molecular replacement", "do not run MR at all"):
    directives, logs = _extract_with_stand_in(text, response)
    sc = _stop(directives)
    assert sc.get("after_program") is None, (
      "language-model path, %r: expected no after_program, got %r "
      "(log %r)" % (text, directives, logs))
    assert not sc.get("stop_after_requested"), (
      "language-model path, %r: got %r" % (text, directives))
    assert _prefs(directives).get("skip_programs") == [PHASER], (
      "language-model path, %r: got %r" % (text, directives))
  # a request is still a task on this path
  for text in ("run phaser now",
               "do not run MR yet; run it later; run MR on this structure",
               "do not run MR yet; do MR on this structure",
               "skip MR; run it later; run MR on this structure"):
    directives, logs = _extract_with_stand_in(text, "{}")
    assert _stop(directives).get("after_program") == PHASER, (
      "language-model path, %r: expected a stop after phaser, got %r"
      % (text, directives))


def _workflow_state(directives, with_phaser_run):
  from agent.workflow_engine import WorkflowEngine
  from agent.workflow_state import _categorize_files, _analyze_history
  files_list = ["/fake/1abc.pdb", "/fake/data.mtz", "/fake/seq.fa"]
  history = [{"program": "phenix.xtriage",
              "command": "phenix.xtriage data.mtz",
              "result": "SUCCESS", "analysis": {"resolution": 2.1}}]
  if with_phaser_run:
    files_list.append("/fake/PHASER.1.pdb")
    history.append({"program": "phenix.phaser",
                    "command": "phenix.phaser data.mtz 1abc.pdb seq.fa",
                    "result": "SUCCESS",
                    "analysis": {"tfz": 12.0, "llg": 400.0}})
  return WorkflowEngine().get_workflow_state(
    "xray", _categorize_files(files_list), _analyze_history(history),
    directives=directives)


def test_workflow_engine_does_not_plan_or_stop_after_rejected():
  for text in ("skip MR", "skip molecular replacement",
               "do not run phaser", "without MR", "no MR"):
    directives, logs = _simple(text)
    offered = _workflow_state(directives, False)["valid_programs"]
    if text == "do not run phaser":
      # the existing skip rule (as before the change)
      assert PHASER not in offered, (
        "%r: phaser is offered after xtriage: %r (directives %r)"
        % (text, offered, directives))
    assert "STOP" not in offered, (
      "%r: STOP is offered after xtriage: %r (directives %r)"
      % (text, offered, directives))
    offered = _workflow_state(directives, True)["valid_programs"]
    assert "phenix.refine" in offered, (
      "%r: with a phaser run in the history expected refinement to "
      "be offered and no forced stop, got %r (directives %r)"
      % (text, offered, directives))
  # control: a request for phaser is planned, and is the stop point
  directives, logs = _simple("run phaser")
  offered = _workflow_state(directives, False)["valid_programs"]
  assert PHASER in offered, (
    "'run phaser': expected phaser offered after xtriage, got %r"
    % offered)
  offered = _workflow_state(directives, True)["valid_programs"]
  assert offered == ["STOP"], (
    "'run phaser': expected ['STOP'] after the phaser run, got %r"
    % offered)


def run_all_tests():
  tests = [
    test_is_rejected,
    test_is_rejected_long_word_is_read_quickly,
    test_rejected_program_is_not_the_task,
    test_rules_only_mr_rejected,
    test_rules_only_public_entry_mr_rejected,
    test_rules_set_no_model_is_placed,
    test_statement_with_no_gives_no_task_or_stop,
    test_rules_only_adds_no_skip_entry,
    test_other_programs_as_before,
    test_rejected_program_beside_a_requested_one,
    test_qualified_name_and_other_program,
    test_import_with_libtbx_package_only,
    test_mr_names_are_the_classifier_aliases,
    test_mr_keyword_before_punctuation,
    test_request_after_a_rejected_mention,
    test_not_rejections,
    test_requests_as_before,
    test_llm_path_no_stop_after_rejected_program,
    test_workflow_engine_does_not_plan_or_stop_after_rejected,
  ]
  failed = 0
  with _modules_under_test(_MODULES):
    for t in tests:
      try:
        t()
        print("  PASS: %s" % t.__name__)
      except Exception as e:
        failed += 1
        print("  FAIL: %s: %s: %s" % (t.__name__, type(e).__name__, e))
  print("%d passed, %d failed" % (len(tests) - failed, failed))
  assert failed == 0, "%d of %d tests failed" % (failed, len(tests))


if __name__ == "__main__":
  print("module: %s" % de.__file__)
  print("module: %s" % ic.__file__)
  run_all_tests()
  print("OK")
