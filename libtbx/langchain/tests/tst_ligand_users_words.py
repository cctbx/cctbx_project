"""A fit of a ligand that the user's own words refuse, and nothing
more, is not run, whatever a language model's rewrite of them says.

The plan and the programs offered follow the advice as a language
model rewrote it, and a rewrite can turn a refusal into a request
("fit ligand(s) into the density, excluding ATP.pdb" for "Do not fit
"ATP.pdb" into the density.").  Where the user's own words
(advice_preprocessor.users_own_words) are a plain refusal of the fit
and nothing more (intent_classifier.only_declines_a_ligand_fit), the
directive extractor puts phenix.ligandfit on the skip list.  Words
that say more are left to the readers of the advice, as before.

ligand_live_pairs.json holds 20 advices as users wrote them, with the
rewrite and the directives of the server's language model for each.
The directives are made by the real extract_directives (the reply of
the language model is stood in for) and extract_directives_simple, and
the plans by the real generate_plan.  No program and no language model
is run.
"""
import json
import os

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import advice_preprocessor
from libtbx.langchain.agent import directive_extractor as de
from libtbx.langchain.agent import intent_classifier as ic
from libtbx.langchain.agent import plan_generator as pg
from libtbx.langchain.agent.raw_advice_scanner import without_file_names

FIT = "phenix.ligandfit"
FILES = ["/w/protein.pdb", "/w/data.mtz", "/w/ATP.pdb",
         "/w/ligand_NAD.pdb"]
NAMES = ["data.mtz", "protein.pdb", "ATP.pdb", "ligand_NAD.pdb"]
# How the directives are made: by the server with a language model,
# by the rules with the raw advice (the server's fallbacks), and as
# the client makes them in a run without a language model (the raw
# advice itself, with its headings, and no raw_advice)
WAYS = ("language model", "rules", "client without a model")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "ligand_live_pairs.json"), encoding="utf-8") as _f:
  PAIRS = json.load(_f)["pairs"]

# A rewrite in the server's form that asks for a fit
ASKING_REWRITE = (
  "1. **Input Files Found**: protein.pdb, data.mtz, ATP.pdb, "
  "ligand_NAD.pdb\n\n3. **Primary Goal**: Refine the model and fit "
  "the ligand into the density.\n\n6. **Special Instructions**:\n"
  "   - Fit the ligand NAD (ligand_NAD.pdb) into the density.\n")

# The user's words that are nothing but a plain refusal
ONLY_DECLINE = (
  'Do not fit "ATP.pdb" into the density.',
  "Do not run phenix.ligandfit on this model.",
  "Do not fit any ligands in the model.",
  "Do not fit the ligand.",
  "Skip ligand fitting.\nDo not fit the ligand.",
  "1. Do not fit the ligand.",
  "1. Do not fit the ligand.\n2. Do not fit ATP.",
  "1) Do not fit the ligand.",
  # (a numbered list without full stops)
  "1. Do not fit the ligand\n2. Do not fit ATP",
  # (one sentence that goes on over a numbered line)
  "Do not fit\n1. ATP",
  # (a sentence over two lines, or with two blanks)
  "Do not fit\nthe ligand.",
  "Do not fit  the ligand.",
)
# ... and that say more, or are no plain refusal
SAY_MORE = (
  "Do not fit ATP. Use ligand_NAD.pdb instead.",
  "Do not fit ATP. The ligand is NAD.",
  "Do not fit the ligand into the density. Do it after refinement.",
  "Refine the model. Do not fit the ligand.",
  "Do not fit the ligand yet.",
  "1. Do not fit the ligand.\n2. Refine the model.",
  "1. Do not fit the ligand\n2. Refine the model",
  # (the rules take a line "Stop Condition:" out of the advice: the
  # user's words are read with it)
  "Do not fit ADP.\nStop Condition: Fit ATP.",
  "Do not fit the ligand?",
  "Do not fit the ligand?!",
  "My notes: do not fit the ligand.",
  "Skip ligand fitting: do not fit the ligand.",
  # a "not just" before a refusal asks for the opposite
  "Don't just skip ligand fitting.",
  "Never just refine without fitting the ligand.",
  "Fit ATP.",
  "Refine the model.",
  "",
)


def _directives(user, rewrite, way, reply=None, readme=None):
  raw_advice = advice_preprocessor.combine_raw_advice(user, readme)
  if way == "client without a model":
    return de.extract_directives_simple(raw_advice)
  if way == "rules":
    return de.extract_directives_simple(rewrite, raw_advice=raw_advice)
  real = de._call_llm
  de._call_llm = lambda *args, **kwds: json.dumps(reply or {})
  try:
    return de.extract_directives(
      rewrite, provider="openai", log_func=lambda text: None,
      raw_advice=raw_advice, original_files=NAMES)
  finally:
    de._call_llm = real


def _with_the_model(call, user, rewrite, raw_advice=True):
  """The directives of extract_directives with call in place of the
  call of the language model.  A raw_advice that is a text is passed
  on as it is, with the user's words as the advice."""
  raw = advice_preprocessor.combine_raw_advice(user, None)
  real = de._call_llm
  de._call_llm = call
  try:
    if isinstance(raw_advice, str):
      return de.extract_directives(
        user, provider="openai", log_func=lambda text: None,
        raw_advice=raw_advice)
    if raw_advice:
      return de.extract_directives(
        rewrite, provider="openai", log_func=lambda text: None,
        raw_advice=raw, original_files=NAMES)
    return de.extract_directives(
      raw, provider="openai", log_func=lambda text: None)
  finally:
    de._call_llm = real


def _fails(*args, **kwds):
  raise RuntimeError("no language model")


def _skipped(directives):
  preferences = directives.get("workflow_preferences") or {}
  return FIT in (preferences.get("skip_programs") or [])


def _has_stage(advice, directives):
  plan = pg.generate_plan(
    user_advice=advice, available_files=FILES,
    directives=directives, cycle_number=0)
  return bool(plan) and any(
    FIT in (stage.programs or []) for stage in plan.stages)


def _only_declines(words):
  return ic.only_declines_a_ligand_fit(without_file_names(words).lower())


def test_the_users_own_words():
  """users_own_words gives what the user wrote, without the headings
  and without a README."""
  print("Test: the_users_own_words")
  words = advice_preprocessor.users_own_words
  combine = advice_preprocessor.combine_raw_advice
  assert_equal(words(combine("Fit ATP.", None)), "Fit ATP.")
  assert_equal(words(combine(" Fit ATP.\n", "Do not fit ATP.")),
               "Fit ATP.")
  assert_equal(words(combine(None, "Do not fit ATP.")), "")
  assert_equal(words(combine("", "")), "")
  # a text that combine_raw_advice did not make is the user's
  assert_equal(words("Fit ATP."), "Fit ATP.")
  for no_text in (None, 3, ["Fit ATP."]):
    assert_equal(words(no_text), "", repr(no_text))
  print("  PASSED")


def test_words_that_only_decline():
  """only_declines_a_ligand_fit: every sentence plainly refuses."""
  print("Test: words_that_only_decline")
  for words in ONLY_DECLINE:
    assert_true(_only_declines(words), repr(words))
  for words in SAY_MORE:
    assert_true(not _only_declines(words), repr(words))
  for no_text in (None, 3):
    assert_true(not ic.only_declines_a_ligand_fit(no_text))
  # the three refusals among the live pairs are such words, and no
  # other pair is
  for pair in PAIRS:
    assert_equal(_only_declines(pair["user"]),
                 pair["decision"] == "declined", repr(pair["user"]))
  print("  PASSED")


def test_a_refused_fit_is_not_run():
  """The three refusals among the live pairs: phenix.ligandfit is on
  the skip list and the plan has no ligand stage, in each of the
  three ways.  (Before the change the plan kept its ligand stage for
  the first with a language model, whose rewrite speaks of fitting,
  and for all three in the two ways without one.)"""
  print("Test: a_refused_fit_is_not_run")
  refused = [pair for pair in PAIRS if pair["decision"] == "declined"]
  assert_equal(len(refused), 3)
  for pair in refused:
    for way in WAYS:
      about = "%r, %s" % (pair["user"], way)
      directives = _directives(
        pair["user"], pair["rewrite"], way, pair["server_directives"])
      assert_true(_skipped(directives), about)
      # (a run without a model has no rewrite: its plan is made
      # from the raw advice)
      advice = pair["rewrite"]
      if way == WAYS[2]:
        advice = advice_preprocessor.combine_raw_advice(
          pair["user"], None)
      assert_true(not _has_stage(advice, directives), about)
  print("  PASSED")


def test_a_refused_fit_is_in_no_other_directive():
  """Where only the user's own words refuse and the reply of the
  language model stops after the fit and prefers it, the program is
  on the skip list and in neither the stop point nor the preferred
  programs."""
  print("Test: a_refused_fit_is_in_no_other_directive")
  reply = {
    "stop_conditions": {"after_program": FIT,
                        "stop_after_requested": True},
    "workflow_preferences": {"prefer_programs": [FIT]}}
  directives = _directives(
    "Do not fit the ligand.", ASKING_REWRITE, WAYS[0], reply)
  assert_true(_skipped(directives))
  stop = directives.get("stop_conditions") or {}
  assert_true(stop.get("after_program") != FIT, stop)
  assert_true(not stop.get("stop_after_requested"), stop)
  preferences = directives["workflow_preferences"]
  assert_true(FIT not in (preferences.get("prefer_programs") or []),
              preferences)
  print("  PASSED")


def test_a_refusal_is_kept_without_a_reply():
  """The refusal holds where the language model gives no reply or
  its call fails (the rules then read the advice with the user's
  words), and where the caller gives the raw advice as the advice
  and no raw advice.  Words that say more get nothing then, as
  before."""
  print("Test: a_refusal_is_kept_without_a_reply")
  refused = "Do not fit the ligand."
  for call in (lambda *a, **k: None, lambda *a, **k: "", _fails):
    directives = _with_the_model(call, refused, ASKING_REWRITE)
    assert_true(_skipped(directives), call)
    assert_true(not _has_stage(ASKING_REWRITE, directives), call)
    assert_equal(_with_the_model(
      call, "Do not fit ATP. Use NAD instead.", ASKING_REWRITE), {})
  directives = _with_the_model(
    lambda *a, **k: "{}", refused, None, raw_advice=False)
  assert_true(_skipped(directives))
  # (a raw advice that is empty or blank is none: the advice is
  # the user's)
  for raw in ("", " "):
    assert_true(_skipped(
      _with_the_model(_fails, refused, None, raw_advice=raw)))
  # a rewrite that the language model is not asked about
  for rewrite in ("Refine.", "None", ""):
    directives = _with_the_model(_fails, refused, rewrite)
    assert_true(_skipped(directives), repr(rewrite))
    assert_equal(_with_the_model(
      _fails, "Do not fit ATP. Use NAD instead.", rewrite), {})
  # ... and the rules with no advice but the raw advice
  combine = advice_preprocessor.combine_raw_advice
  for no_advice in ("", None):
    assert_true(_skipped(de.extract_directives_simple(
      no_advice, raw_advice=combine(refused, None))), repr(no_advice))
    assert_equal(de.extract_directives_simple(
      no_advice, raw_advice=combine("Fit ATP.", None)), {})
    assert_equal(de.extract_directives_simple(no_advice), {})
  # (an advice of blanks is no advice: it is read as the empty one)
  assert_equal(
    de.extract_directives_simple(
      "   ", raw_advice=combine(refused, None)),
    de.extract_directives_simple(
      "", raw_advice=combine(refused, None)))
  print("  PASSED")


def test_words_that_say_more_are_read_as_before():
  """Nothing is skipped for the user's words alone where they say
  more than a refusal: the other 17 live pairs, and the texts of
  SAY_MORE with a rewrite that asks for the fit.  (This holds before
  the change too: it keeps the reading of the user's words from
  being made wider than a text that only refuses.)"""
  print("Test: words_that_say_more_are_read_as_before")
  for pair in PAIRS:
    if pair["decision"] == "declined":
      continue
    for way in WAYS:
      directives = _directives(
        pair["user"], pair["rewrite"], way, pair["server_directives"])
      assert_true(not _skipped(directives),
                  "%r, %s" % (pair["user"], way))
  for words in SAY_MORE:
    # (not the client's way: its text is the user's words alone, and
    # some of these the reader of the advice itself declines)
    for way in WAYS[:2]:
      directives = _directives(words, ASKING_REWRITE, way)
      assert_true(not _skipped(directives), "%r, %s" % (words, way))
    # ... and where they are all the caller gives, with no raw advice
    if words.startswith("Do not fit ADP."):
      combined = advice_preprocessor.combine_raw_advice(words, None)
      real = de._call_llm
      de._call_llm = lambda *args, **kwds: None
      try:
        # (the last: no reply, for which ollama gets the rules)
        for directives in (
            de.extract_directives_simple(combined),
            de.extract_directives(combined, use_rules_only=True),
            de.extract_directives(combined, provider="ollama")):
          assert_true(not _skipped(directives), repr(words))
      finally:
        de._call_llm = real
  print("  PASSED")


def test_a_readme_is_not_the_users_words():
  """The user's refusal stands where a README asks for the fit; a
  README that refuses is not the user's refusal."""
  print("Test: a_readme_is_not_the_users_words")
  refusal = "Do not fit the ligand."
  for way in WAYS:
    for readme in ("Fit the ligand ATP.", "Ligand fitting tutorial."):
      directives = _directives(
        refusal, ASKING_REWRITE, way, readme=readme)
      assert_true(_skipped(directives), "%s, %s" % (readme, way))
  for way in WAYS[:2]:
    directives = _directives(
      None, ASKING_REWRITE, way, readme=refusal)
    assert_true(not _skipped(directives), way)
  print("  PASSED")


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
