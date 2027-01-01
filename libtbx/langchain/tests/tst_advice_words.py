"""Every reader of the advice knows the same words.

The readers of the user's advice are the intent classifier (which
program is the task, whether a ligand fit is asked for), the
directive extractor (the actions and where to stop), the plan
generator (whether to rebuild, whether a ligand is spoken of), the
BUILD step of the graph (which ligand phenix.ligandfit gets) and
the scanner that takes the names of files out of a text.  Each of
them looks for a word that rejects what follows it, for a "just"
that asks for more, for a word of fitting and for a word for a
ligand.

These words are tables in agent/advice_words.py, and the readers
build their patterns from the tables.  The tests here take every
word of a table, put it into the same sentence, and ask every reader
what it reads: a word that one reader knows and another does not
fails here.  (Before, each reader had a list of its own: "omit
autobuild" was no rejection for the classifier and one for the
ligand fit, "never just fit ATP" asked for nothing where "do not
just fit ATP" asked for the fit, and "refine without autobuild and
stop" stopped after autobuild.)

The words are written out below as a user writes them.  A word that
is added to a table and not written out here fails the first test.

No program and no language model is run.
"""

import re

try:
  from tests.tst_utils import (
    assert_equal, assert_true, run_tests_with_fail_fast,
    the_real_classifier)
except ImportError:
  from libtbx.langchain.tests.tst_utils import (
    assert_equal, assert_true, run_tests_with_fail_fast,
    the_real_classifier)

# (with the real intent classifier, at the import and in each test:
# see tst_utils.the_real_classifier)
with the_real_classifier():
  try:
    from libtbx.langchain.agent import (
      advice_words, directive_extractor, graph_nodes,
      intent_classifier, plan_generator, raw_advice_scanner)
  except ImportError:
    from agent import (
      advice_words, directive_extractor, graph_nodes,
      intent_classifier, plan_generator, raw_advice_scanner)

REJECTED, WITH_MORE = advice_words.REJECTED, advice_words.WITH_MORE
NO_ORDER = advice_words.NO_ORDER
ASKED, DECLINED = intent_classifier.ASKED, intent_classifier.DECLINED

# The words of the tables, as a user writes them
DENYING = ("do not", "don't", "don\u2019t", "dont", "never")
SETTING_ASIDE = ("skip", "omit", "avoid", "leave out", "no", "without")
JUST = ("just", "only", "merely", "simply")
# (words that say "not" and are no order: they deny a rejecting word
# and reject nothing themselves)
NOT_ONLY = ("not", "cannot", "can't", "shouldn't", "isnt", "wont")
# (the denying words that are one word; "do not" ends in "not")
DENYING_ONE_WORD = tuple(word for word in DENYING if " " not in word)
# The small words that may stand between a rejecting word and a verb
# The words by which the directive extractor reads that the text
# itself asks to leave the validation out
VALIDATION_LEFT_OUT = ("skip", "no", "dont", "don't")
SMALL = ("to", "ever", "even", "also", "try to", "need to",
         "attempt to")
# The words by which the directive extractor counts a step out, as
# they were written before rejections were read in one place
STEP_NOT_COUNTED = ("don't", "dont", "do not", "never", "skip", "no")
FIT_ORDERS = ("fit", "place", "add", "dock")
FIT_THIRD = ("fits", "places", "adds", "docks")
FIT_INGS = ("fitting", "placing", "adding", "docking")
CODE_VERBS = ("fit", "refit", "re-fit", "place", "dock")
# The verbs that may stand between a rejecting word and the thing
DOING = (
  "run", "running", "use", "using", "do", "doing", "try", "trying",
  "check", "checking", "check for", "checking for", "calculate",
  "calculating", "analyze", "analyzing", "compute", "computing",
  "generate", "generating", "perform", "performing", "include",
  "including", "attempt", "attempting")
FITTING = (
  "fit", "refit", "re-fit", "fitting", "refitting", "re-fitting",
  "place", "placing", "add", "adding", "dock", "docking")
# The wide tables: words that may decline what follows them (one
# written form of each), and words that set something aside
MAY_DECLINE_ONLY = (
  "no", "none", "nothing", "neither", "nor", "skip", "avoid", "omit",
  "leave out", "exclude", "ignore", "refrain", "forgo", "forego",
  "refuse", "disable", "postpone", "defer", "delay", "hold off",
  "cancel", "unnecessary", "needless")
SETS_ASIDE = ("without", "instead of", "rather than", "except")
LIGAND_KINDS = ("ligand", "cofactor", "inhibitor", "substrate", "drug",
                "small molecule")
LIGAND_NAMES = ("atp", "adp", "nad", "fad", "heme")
STEPS = (
  "refinement", "refining", "real-space refinement",
  "ensemble refinement", "building", "rebuilding", "model building",
  "model rebuilding", "autobuild", "autobuilding",
  "molecular replacement", "mr", "phaser", "phasing", "autosol",
  "xtriage", "mtriage", "twinning", "twinning analysis", "validation",
  "validating", "molprobity", "polder", "density modification",
  "resolve_cryo_em", "sharpening", "map sharpening", "map to model",
  "dock in map", "map symmetry", "predict and build", "water picking",
  "waters", "process predicted model", "sharpen the map", "sharpen maps",
  "refine", "rebuild", "autobuild", "validate", "ligandfit",
  "ligand fitting", "phenix.refine", "phenix.voyager.picard")
TABLES = (
  (advice_words.DENYING_WORDS, DENYING),
  (advice_words.SETTING_ASIDE_WORDS, SETTING_ASIDE),
  (advice_words.JUST_WORDS, JUST),
  (advice_words.NOT_WORDS, NOT_ONLY + DENYING_ONE_WORD),
  (advice_words.STEP_NOT_COUNTED_WORDS, STEP_NOT_COUNTED),
  (advice_words.SMALL_WORDS, SMALL),
  (advice_words.DOING_VERBS, DOING),
  (advice_words.FITTING_VERBS, FITTING),
  (advice_words.MAY_DECLINE_WORDS,
   NOT_ONLY + DENYING_ONE_WORD + MAY_DECLINE_ONLY),
  (advice_words.SETS_ASIDE_WORDS, SETS_ASIDE),
  (advice_words.VALIDATION_LEFT_OUT_WORDS, VALIDATION_LEFT_OUT),
  (advice_words.FIT_ORDERS, FIT_ORDERS),
  (advice_words.FIT_THIRD, FIT_THIRD),
  (advice_words.FIT_INGS, FIT_INGS),
  (advice_words.LIGAND_KINDS, LIGAND_KINDS),
  (advice_words.LIGAND_NAMES, LIGAND_NAMES),
  (advice_words.STEP_NOUNS + advice_words.STEP_VERBS
   + advice_words.OTHER_STEPS, STEPS),
)


def _reading(text, name):
  """What advice_words reads at the name in the text."""
  return advice_words.reading_at(text, text.index(name))


def _actions(text):
  """The actions that the directive extractor finds in the text."""
  return [action for action, place in
          directive_extractor._detect_actions(text.lower())]


def _directives(text):
  """The directives that are read from the text without a model."""
  return directive_extractor.extract_directives_simple(text)


def _stop(text):
  """The program after which the directives of the text stop."""
  return (_directives(text).get("stop_conditions") or {}).get(
    "after_program")


def _start_and_stop(text):
  """The stop conditions of the directives of the text, as text."""
  return repr(_directives(text).get("stop_conditions"))


def _skipped(text):
  """The programs that the directives of the text leave out."""
  return (_directives(text).get("workflow_preferences") or {}).get(
    "skip_programs") or []


def _ligand(text, files=()):
  """What the BUILD step takes as the ligand named in the text."""
  return graph_nodes._ligand_named_in_advice(text, list(files))


def _fit(text):
  """What the classifier reads of fitting a ligand."""
  return intent_classifier.ligand_fit_in_advice(text)


def test_every_word_of_a_table_is_written_out():
  """Each entry of a table is one of the written words here, and
  each written word is an entry: the tests below then read every
  word of every table."""
  print("Test: every_word_of_a_table_is_written_out")
  for table, written in TABLES:
    entries = [re.compile(entry) for entry in table]
    for entry in entries:
      assert_true(any(entry.fullmatch(word) for word in written),
                  "not written out: %s" % entry.pattern)
    for word in written:
      assert_true(any(entry.fullmatch(word) for entry in entries),
                  "in no table: %s" % word)
  # every narrow word is also a wide one: what takes something
  # away also casts a doubt
  wide = re.compile(advice_words.any_of(
    advice_words.MAY_DECLINE, advice_words.SETS_ASIDE))
  for word in DENYING + SETTING_ASIDE:
    assert_true(wide.search(word), word)
  # the words for a ligand that are one word, and the fitting words,
  # are the scanner's; the code verbs are fitting words
  for word in LIGAND_KINDS + LIGAND_NAMES:
    if " " not in word:
      assert_true(word in raw_advice_scanner.LIGAND_NAME_WORDS, word)
  for word in FIT_ORDERS + FIT_THIRD + FIT_INGS:
    assert_true(raw_advice_scanner._FITTING_WORD.fullmatch(
      word, 0, len(word)) or raw_advice_scanner._FITTING_WORD.match(
        word + " x"), word)
  code_verb = re.compile(advice_words.CODE_VERB)
  for word in CODE_VERBS:
    assert_true(code_verb.fullmatch(word), word)
  assert_true(not code_verb.fullmatch("add"))
  assert_equal(raw_advice_scanner.FILE_NAME_STAND_IN,
               advice_words.FILE_NAME_STAND_IN)
  print("  PASSED")


def test_a_rejecting_word_rejects_for_every_reader():
  """The same sentence with each rejecting word: every reader reads
  a rejection, and without the word none does."""
  print("Test: a_rejecting_word_rejects_for_every_reader")
  # without a rejecting word
  assert_equal(_reading("run autobuild", "autobuild"), None)
  assert_true("build" in _actions("refine, run autobuild"))
  assert_equal(_stop("run autobuild and stop"), "phenix.autobuild")
  assert_true(plan_generator._asks_to_rebuild("refine, run autobuild"))
  assert_equal(_ligand("fit ADP."), (None, "ADP"))
  assert_equal(_ligand("the ADP ligand."), (None, "ADP"))
  assert_equal(_fit("fit the ligand."), ASKED)
  for word in DENYING + SETTING_ASIDE:
    denies = word in DENYING
    run = " run" if denies else ""
    text = "refine, %s%s autobuild" % (word, run)
    # the one reading, and the classifier's two questions of it
    assert_equal(_reading(text, "autobuild"), REJECTED, text)
    assert_true(intent_classifier.program_is_rejected(
      text, "phenix.autobuild"), text)
    assert_true(intent_classifier.program_is_not_the_task(
      text, "phenix.autobuild"), text)
    # the directive extractor: it does not start with the program
    # and does not stop after it (the count of its steps is another
    # matter: test_the_count_of_steps_is_as_it_was)
    assert_true("autobuild" not in _start_and_stop(text), text)
    stops = "%s%s autobuild and stop" % (word, run)
    assert_true("autobuild" not in _start_and_stop(stops), stops)
    assert_true(
      "autobuild" not in _start_and_stop("refine, " + stops), stops)
    # the plan generator: no rebuild is asked for
    assert_true(not plan_generator._asks_to_rebuild(text), text)
    # the BUILD step: the code is not the ligand, and the next is
    declined = ("%s fit ADP." % word if denies
                else "%s the ADP ligand." % word)
    assert_equal(_ligand(declined), (None, None), declined)
    assert_equal(_ligand(declined + " Fit ATP."), (None, "ATP"),
                 declined)
    # the classifier's reading of a ligand fit, and the skip list
    # that the directive extractor writes from it
    refused = ("%s fit the ligand." % word if denies
               else "refine without ligand fitting." if word == "without"
               else "%s ligand fitting." % word)
    assert_equal(_fit(refused), DECLINED, refused)
    assert_equal(_skipped("Refine the model. " + refused.capitalize()),
                 ["phenix.ligandfit"], refused)
  print("  PASSED")


def test_a_just_word_asks_for_more_for_every_reader():
  """A word that denies, then a "just" word: every reader reads a
  request for what is named and for more; after a word that sets
  aside it is a rejection."""
  print("Test: a_just_word_asks_for_more_for_every_reader")
  for deny in DENYING:
    for just in JUST:
      text = "%s %s run autobuild. refine too." % (deny, just)
      assert_equal(_reading(text, "autobuild"), WITH_MORE, text)
      assert_true(not intent_classifier.program_is_rejected(
        text, "phenix.autobuild"), text)
      assert_true(intent_classifier.program_is_not_the_task(
        text, "phenix.autobuild"), text)
      assert_equal(_actions(text), ["build", "refine"], text)
      assert_true(_stop(text) != "phenix.autobuild", text)
      assert_true(plan_generator._asks_to_rebuild(text), text)
      text = "%s %s fit ATP. Refine too." % (deny, just)
      assert_equal(_ligand(text), (None, "ATP"), text)
      text = "%s %s fit the ligand. Refine too." % (deny, just)
      assert_equal(_fit(text), ASKED, text)
      assert_equal(_skipped(text), [], text)
  for just in JUST:
    text = "refine, skip %s running autobuild" % just
    assert_equal(_reading(text, "autobuild"), REJECTED, text)
    assert_true("autobuild" not in _start_and_stop(text), text)
  # a "just" word by itself asks for a stop in these forms and no
  # others (STOP_BY_A_JUST_WORD), and each is of a "just" word
  asks = directive_extractor._is_stop_after_requested
  assert_equal(sorted(just for just, _verb in
                      advice_words.STOP_BY_A_JUST_WORD), ["just", "only"])
  forms = set([("only", "run"), ("just", "do"), ("just", "run")])
  for just in JUST:
    for verb in ("run", "do", "use", "try"):
      text = "%s %s phaser" % (just, verb)
      assert_equal(asks(text), (just, verb) in forms, text)
  for text in ("only running phaser", "justly run phaser", "only rerun it"):
    assert_true(not asks(text), text)
  print("  PASSED")


def test_a_denied_rejecting_word_rejects_nothing():
  """A word that says "not" before a word that sets aside: no reader
  reads a rejection, and what is named is not all there is to do
  (NO_ORDER: the agent does not stop after it)."""
  print("Test: a_denied_rejecting_word_rejects_nothing")
  for deny in DENYING + NOT_ONLY:
    for aside in ("skip", "omit", "avoid", "leave out"):
      text = "refine and %s %s xtriage" % (deny, aside)
      assert_equal(_reading(text, "xtriage"), NO_ORDER, text)
      assert_true(not intent_classifier.program_is_rejected(
        text, "phenix.xtriage"), text)
      assert_true(intent_classifier.program_is_not_the_task(
        text, "phenix.xtriage"), text)
      text = "%s %s xtriage." % (deny.capitalize(), aside)
      assert_equal(_stop(text), None, text)
      assert_equal(_skipped(text), [], text)
      text = "%s %s the ATP ligand." % (deny, aside)
      assert_equal(_ligand(text), (None, "ATP"), text)
      text = "%s %s ligand fitting." % (deny, aside)
      assert_true(_fit(text) != DECLINED, text)
  # "no need to" denies the word that sets aside, as "not" does
  for aside in ("skip", "omit", "avoid", "leave out"):
    for text in ("there is no need to %s xtriage" % aside,
                 "you do not need to %s xtriage" % aside):
      assert_equal(_reading(text, "xtriage"), NO_ORDER, text)
  assert_equal(_ligand("There is no need to avoid the ATP ligand; fit it."),
               (None, "ATP"))
  # (without such a word after it, it rejects as before)
  assert_equal(_reading("there is no need to run xtriage", "xtriage"),
               REJECTED)
  # a refusal of the fit that "but" puts off is no refusal for the
  # whole session: the fit is not on the skip list
  for text in (
      "Solve the structure. Do not fit ATP, but only until refinement"
      " is done.",
      "Skip ligand fitting, but only until refinement is complete.",
      "Do not fit the ligand but not before the model is refined."):
    # (the skip list has a form of its own for "skip ligand
    # fitting", which reads no "but", as it always did)
    if not text.startswith("Skip"):
      assert_equal(_skipped(text), [], text)
    assert_true(_fit(text) != DECLINED, text)
  # the small words may stand between the two
  for small in SMALL:
    for text in ("do not %s skip xtriage" % small,
                 "never %s omit xtriage" % small,
                 "we cannot %s leave out xtriage" % small):
      assert_equal(_reading(text, "xtriage"), NO_ORDER, text)
  # only a word right before it denies a rejecting word
  for text, reading in (
      ("not without rebuilding", NO_ORDER),
      ("never without xtriage", NO_ORDER),
      ("do not stop without rebuilding", REJECTED),
      ("do not always skip xtriage", REJECTED)):
    name = text.split()[-1]
    assert_equal(_reading(text, name), reading, text)
  # "not" right after "if" stands for a condition that is not met
  # and denies nothing: what follows it is rejected
  for aside in ("skip", "omit", "avoid", "leave out"):
    for text in ("if the map is good, refine; if not %s autobuild" % aside,
                 "if not, %s autobuild" % aside):
      assert_equal(_reading(text, "autobuild"), REJECTED, text)
  for text in ("If the map is good, refine; if not skip autobuild.",
               "If the map is good, refine. If not, skip autobuild."):
    assert_equal(_skipped(text), ["phenix.autobuild"], text)
  # (a "not" further on in a condition denies as before, and so do
  # the other words after "if")
  for text in ("if you do not skip xtriage", "if cannot skip xtriage",
               "if no need to skip xtriage", "if never skip xtriage"):
    assert_equal(_reading(text, "xtriage"), NO_ORDER, text)
  for text in ("If no need to skip xtriage, refine the model.",
               "If cannot skip xtriage, refine the model."):
    assert_equal(_skipped(text), [], text)
  # the reader of the ligand asks whether a fitting word is denied:
  # for it "if" changes nothing
  for text in ("If cannot fit ADP, fit ATP instead.",
               "If not fit ADP, fit ATP.",
               "If we cannot fit ADP, fit ATP."):
    assert_equal(_ligand(text), (None, "ATP"), text)
  # a word that says "not" and is no order rejects nothing by itself
  # (but the reader of the ligand passes over a code after it and a
  # fitting word: what cannot or should not be fitted is not the
  # ligand to fit)
  for word in NOT_ONLY:
    text = "we %s run autobuild" % word
    assert_equal(_reading(text, "autobuild"), None, text)
    assert_equal(_ligand("we %s fit ADP" % word), (None, None), word)
    assert_equal(_ligand("we %s fit ADP. Fit ATP." % word),
                 (None, "ATP"), word)
  print("  PASSED")


# One way of writing each name by which the classifier knows a
# program (intent_classifier._PROGRAM_ALIASES, pattern -> a text)
ALIAS_AS_WRITTEN = {
  r"xtriage": "xtriage", r"data\s+quality": "data quality",
  r"twinning": "twinning", r"twinning\s+analysis": "twinning analysis",
  r"phaser": "phaser",
  r"molecular\s+replacement\b": "molecular replacement",
  intent_classifier.MR_AS_A_WORD: "mr",
  r"\brefine\b": "refine", r"refinement": "refinement",
  r"real.?space.?refin": "real-space refinement",
  r"autobuild": "autobuild", r"auto.?build": "auto-build",
  r"model\s+building": "model building",
  r"autosol": "autosol", r"auto.?sol": "auto-sol",
  r"ligand\s*fit": "ligand fit", r"fit.*ligand": "fit ligand",
  r"place.*ligand": "place ligand", r"ligand\s+fitting": "ligand fitting",
  r"polder": "polder", r"omit\s+map": "omit map",
  r"molprobity": "molprobity", r"validat(?:e|ion)": "validation",
  r"mtriage": "mtriage", r"map.?to.?model": "map to model",
  r"map.?sharpen": "map sharpening", r"sharpen.*map": "sharpen map",
  r"auto.?sharpen": "auto-sharpen",
  r"dock.*(?:in|into)\s+map": "dock in map",
  r"resolve.?cryo": "resolve cryo em",
  r"resolve_cryo_em": "resolve_cryo_em",
  r"density\s+modif": "density modification",
  r"map.?symmetry": "map symmetry",
  r"predict.?and.?build": "predict and build",
  r"process.?predict": "process predicted model",
  r"ensemble.?refin": "ensemble refinement",
}


def _spellings(alias):
  """Texts that a pattern of the classifier matches, made from the
  pattern: each "any one character or none" as nothing, a blank, a
  hyphen and an underscore, each blank as one, each choice as each of
  its words; then the word as it stands and with three endings.

  Parameters
  ----------
  alias : str
      A pattern of advice_words.PROGRAM_ALIAS_PATTERNS with no ".*".

  Returns
  -------
  list of str
      The texts, in lower case.
  """
  texts = [""]
  rest = alias.replace(advice_words.NOT_IN_A_FILE_NAME, "")
  pieces = re.findall(
      r"\.\?|\\s[+*]|\\b|\(\?:[^)]*\)|\\.|.", rest)
  assert_equal("".join(pieces), rest)
  for piece in pieces:
    if piece == ".?":
      choices = ["", " ", "-", "_"]
    elif piece == "\\s+":
      choices = [" "]
    elif piece == "\\s*":
      choices = ["", " "]
    elif piece == "\\b":
      choices = [""]
    elif piece.startswith("(?:"):
      choices = piece[3:-1].split("|")
    elif piece.startswith("\\"):
      choices = [piece[1:]]
    else:
      choices = [piece]
    texts = [text + choice for text in texts for choice in choices]
  return sorted(set(
      (text + ending).lower() for text in texts
      for ending in ("", "e", "ement", "ing")))


def test_each_spelling_of_a_program_is_a_step_of_a_list():
  """Whatever a pattern of the classifier matches as the name of a
  program is a step of a rejected list: the patterns themselves are
  the steps (all but those with ".*" in them, which have their
  keywords).  "do not run real-space refine
  or rebuild" rejects the rebuilding, as "... real_space_refine or
  rebuild" does."""
  print("Test: each_spelling_of_a_program_is_a_step_of_a_list")
  seen = 0
  for program, aliases in sorted(
      advice_words.PROGRAM_ALIAS_PATTERNS.items()):
    for alias in aliases:
      if ".*" in alias:
        continue
      for written in _spellings(alias):
        if not re.search(alias, written, re.IGNORECASE):
          continue
        text = "do not run %s or rebuild the model" % written
        assert_equal(_reading(text, "rebuild"), REJECTED, text)
        text = "skip xtriage, %s, or rebuild the model" % written
        assert_equal(_reading(text, "rebuild"), REJECTED, text)
        text = "do not run %s and rebuild the model" % written
        assert_equal(_reading(text, "rebuild"), None, text)
        seen += 1
  assert_true(seen >= 150, seen)
  assert_true(intent_classifier._PROGRAM_ALIASES
              is advice_words.PROGRAM_ALIAS_PATTERNS)
  print("  PASSED")


def test_a_just_word_before_a_thing_that_begins_with_its_verb():
  """A "just" word counts where a verb of doing or fitting follows
  it, whether the verb stands before the thing ("do not just run
  phaser") or is its first word ("do not just fit atp"); without
  such a verb it is not read ("do not just refine")."""
  print("Test: a_just_word_before_a_thing_that_begins_with_its_verb")
  for text, name, reading in (
      ("do not just fit atp", "fit atp", WITH_MORE),
      ("do not just fit atp", "atp", WITH_MORE),
      ("never just place the ligand", "place the ligand", WITH_MORE),
      ("skip only fitting atp", "fitting atp", REJECTED),
      ("do not fit atp", "fit atp", REJECTED),
      ("do not just refine", "refine", None),
      ("do not just the refinement", "refinement", None)):
    assert_equal(_reading(text, name), reading, (text, name))
  print("  PASSED")


def test_each_name_of_a_program_is_a_step_of_a_list():
  """Each name by which the classifier knows a program
  (_PROGRAM_ALIASES) is a step of a rejected list, as each keyword of
  an action is: "do not run <name> or rebuild" rejects the
  rebuilding too."""
  print("Test: each_name_of_a_program_is_a_step_of_a_list")
  seen = 0
  for program, aliases in sorted(intent_classifier._PROGRAM_ALIASES.items()):
    for alias in aliases:
      assert_true(alias in ALIAS_AS_WRITTEN, (program, alias))
      written = ALIAS_AS_WRITTEN[alias]
      assert_true(re.search(alias, written, re.IGNORECASE), written)
      assert_true(re.match(advice_words.A_STEP + r"\Z", written), written)
      text = "do not run %s or rebuild the model" % written
      assert_equal(_reading(text, "rebuild"), REJECTED, text)
      text = "do not run %s and rebuild the model" % written
      assert_equal(_reading(text, "rebuild"), None, text)
      seen += 1
  assert_true(seen >= 35, seen)
  print("  PASSED")


def test_the_skip_list_asks_the_shared_rule():
  """The programs that the directive extractor leaves out: each form
  that left a program out still does, and a limit or a denied skip
  leaves none out."""
  print("Test: the_skip_list_asks_the_shared_rule")
  names = (
    ("autobuild", "phenix.autobuild"), ("ligand fit", "phenix.ligandfit"),
    ("ligandfit", "phenix.ligandfit"), ("molprobity", "phenix.molprobity"),
    ("phaser", "phenix.phaser"), ("mtriage", "phenix.mtriage"),
    ("xtriage", "phenix.xtriage"), ("refine", "phenix.real_space_refine"),
    ("real-space refine", "phenix.real_space_refine"),
    ("validation", "phenix.molprobity"),
    ("map sharpening", "phenix.map_sharpening"),
    ("resolve", "phenix.resolve_cryo_em"))
  for head in ("skip", "no", "avoid", "don't run", "dont run", "do not run",
               "don't use", "dont use", "do not use"):
    for article in ("", "the "):
      for name, program in names:
        for tail in (".", " and then stop.", ", then add waters."):
          text = "%s %s%s%s" % (head.capitalize(), article, name, tail)
          assert_true(program in _skipped(text), text)
  for text, program in (
      ("Do not run autobuild for more than 2 cycles.", "phenix.autobuild"),
      ("Do not skip xtriage.", "phenix.xtriage"),
      ("Never skip the validation.", "phenix.molprobity"),
      ("Do not just run phaser.", "phenix.phaser"),
      ("We cannot skip phaser.", "phenix.phaser")):
    assert_true(program not in _skipped(text), text)
  # a limit is no stop and leaves the validation in
  assert_true("stop_conditions" not in _directives(
    "Do not run autobuild for more than 2 cycles."))
  # one of two places that rejects is enough
  text = "Do not skip xtriage. Later: no xtriage."
  assert_equal(_skipped(text), ["phenix.xtriage"], text)
  print("  PASSED")


def test_the_small_words_may_stand_between():
  """Each small word may stand between a rejecting word and the verb
  of what it rejects ("no need to run xtriage", "never even try to
  run xtriage"); another word may not."""
  print("Test: the_small_words_may_stand_between")
  for small in SMALL:
    for text in ("do not %s run xtriage" % small,
                 "never %s use xtriage" % small):
      assert_equal(_reading(text, "xtriage"), REJECTED, text)
    # ... but "to" alone does not follow a word that sets aside:
    # "skip to the refinement" asks for the refinement
    for aside in SETTING_ASIDE:
      text = "%s %s run xtriage" % (aside, small)
      assert_equal(_reading(text, "xtriage"),
                   None if small == "to" else REJECTED, text)
  assert_equal(
    sorted(set(advice_words.SMALL_WORDS).difference(
      advice_words.SMALL_WORDS_AFTER_SETTING_ASIDE)), ["to"])
  for text, name in (("skip to refinement", "refinement"),
                     ("skip to the refinement", "refinement"),
                     ("then skip to running phaser", "phaser")):
    assert_equal(_reading(text, name), None, text)
  assert_equal(_reading("no need to run xtriage", "xtriage"), REJECTED)
  for other in ("time to", "always", "want to", "plan to"):
    text = "no %s run xtriage" % other
    assert_equal(_reading(text, "xtriage"), None, text)
  print("  PASSED")


def test_the_count_of_steps_is_as_it_was():
  """The directive extractor counts the steps of a text by its own
  few words, as it did before rejections were read in one place,
  and not by the reading of a rejection: a text that names two
  steps and rejects one in other words is not taken for a single
  step, so it gets no stop that it did not have."""
  print("Test: the_count_of_steps_is_as_it_was")
  # each of its words is a rejecting word ...
  rejecting = re.compile(advice_words.REJECTING)
  for word in STEP_NOT_COUNTED:
    assert_true(rejecting.fullmatch(word), word)
    text = "refine, %s autobuild" % word
    assert_equal(_reading(text, "autobuild"), REJECTED, text)
    # ... and right before a step it counts the step out
    assert_equal(_actions(text), ["refine"], text)
  # the other forms of a rejection are counted, and the program is
  # taken out of the directives afterwards: the agent starts with
  # the first step, as it did, and is not told to stop after it
  for word in DENYING + SETTING_ASIDE:
    for text in ("refine, %s run autobuild" % word,
                 "refine, %s running autobuild" % word):
      if _reading(text, "autobuild") != REJECTED:
        continue
      assert_equal(_actions(text), ["refine", "build"], text)
      assert_equal(_directives(text)["stop_conditions"],
                   {"start_with_program": "phenix.refine"}, text)
  for word in SETTING_ASIDE:
    if word in STEP_NOT_COUNTED:
      continue
    text = "refine, %s autobuild" % word
    assert_equal(_reading(text, "autobuild"), REJECTED, text)
    assert_equal(_actions(text), ["refine", "build"], text)
    assert_equal(_directives(text)["stop_conditions"],
                 {"start_with_program": "phenix.refine"}, text)
  # a step counted out by one of the few words gives a single step,
  # which is where the agent stops, as it always was
  assert_equal(_stop("refine the model, no autobuild"), "phenix.refine")
  assert_equal(_stop("refine the model, skip autobuild"),
               "phenix.refine")
  # the count is not the reading: it counts a step out after a
  # denied "skip" too, and reads only the first place of a keyword
  assert_equal(_reading("refine and do not skip xtriage", "xtriage"),
               NO_ORDER)
  assert_equal(_actions("refine and do not skip xtriage"), ["refine"])
  print("  PASSED")


def test_an_order_not_to_stop_in_each_spelling():
  """Each word that denies, before "stop", says that no stop is
  asked for (the apostrophe of "don't" in each of its forms)."""
  print("Test: an_order_not_to_stop_in_each_spelling")
  for deny in DENYING + (u"don\u2019t",):
    text = "Refine the model. %s stop after refinement." % deny
    assert_true(not directive_extractor._is_stop_after_requested(text),
                text)
  text = "Refine the model and stop after refinement."
  assert_true(directive_extractor._is_stop_after_requested(text), text)
  print("  PASSED")


def test_the_forms_that_reject_nothing():
  """The written form in which a rejecting word rejects nothing: a
  rejection of more than a limit."""
  print("Test: the_forms_that_reject_nothing")
  for text, name in (
      ("do not run autobuild for more than 2 cycles", "autobuild"),
      ("do not run refinement longer than one cycle", "refinement"),
      ("never run real-space refinement for more than 5 cycles",
       "real-space"),
      ("do not run phenix.refine for fewer than 3 cycles", "refine"),
      # the limit follows the whole name, of however many words
      ("do not run real space refinement for more than 5 cycles",
       "real"),
      ("do not run map to model for more than 2 cycles", "map"),
      # (a name that is in no table, of one word or two)
      ("do not run shelxd for more than 2 cycles", "shelxd"),
      ("never run process predicted model longer than once",
       "process")):
    assert_equal(_reading(text, name), NO_ORDER, text)
  # ... for every spelling of a program that the classifier knows
  seen = 0
  for aliases in advice_words.PROGRAM_ALIAS_PATTERNS.values():
    for alias in aliases:
      if ".*" in alias:
        continue
      for written in _spellings(alias):
        if re.search(alias, written, re.IGNORECASE):
          text = "do not run %s for more than 2 cycles" % written
          assert_equal(_reading(text, written), NO_ORDER, text)
          seen += 1
  assert_true(seen >= 150, seen)
  assert_true(plan_generator._asks_to_rebuild(
    "do not run autobuild for more than 2 cycles"))
  # ... and only this: the rejection stands where the limit is of
  # something else, and after it; and "without" rejects whatever
  # stands before it (a stated limit: an order not to come to an
  # end without something is read as a rejection of it)
  for text, name in (
      ("do not stop without rebuilding the model", "rebuilding"),
      ("never finish without running molprobity", "molprobity"),
      ("don't end without validation", "validation"),
      ("stop without rebuilding the model", "rebuilding"),
      ("do not stop. refine without rebuilding", "rebuilding"),
      ("do not go on without xtriage", "xtriage"),
      # (a statement is no order)
      ("if you cannot finish without rebuilding, stop", "rebuilding"),
      ("skip xtriage and run refinement more than 3 times", "xtriage"),
      ("do not run autobuild. run more than 2 cycles", "autobuild"),
      ("do not run autobuild and refine for more than 2 cycles",
       "autobuild")):
    assert_equal(_reading(text, name), REJECTED, text)
  print("  PASSED")


def test_a_list_is_a_list_of_steps():
  """A rejecting word reaches a name through a list only if every
  thing of the list before the name is a step."""
  print("Test: a_list_is_a_list_of_steps")
  for step in STEPS:
    text = "do not run %s or autobuild" % step
    assert_equal(_reading(text, "autobuild"), REJECTED, text)
    text = "no %s, phaser or autobuild" % step
    assert_equal(_reading(text, "autobuild"), REJECTED, text)
  for text, name, reading in (
      ("do not run mr or model building", "model building", REJECTED),
      ("no phaser, autobuild or ligandfit", "ligandfit", REJECTED),
      ("skip xtriage and refinement or autobuild", "autobuild", None),
      ("do not refine or fit adp", "fit adp", REJECTED),
      # what is no step is no thing of such a list
      ("without ncs restraints, refine or rebuild the model",
       "rebuild", None),
      ("avoid overfitting, refine or rebuild as needed", "rebuild", None),
      ("no hydrogens, refine or rebuild", "rebuild", None),
      ("do not use the old map or autobuild", "autobuild", None),
      # what joins a thing to the next: a comma, "or" or "nor", a
      # comma and one of them; then "the", or not
      ("no phaser  or autobuild", "autobuild", REJECTED),
      ("no phaser or the autobuild", "autobuild", REJECTED),
      ("no phaser, xtriage, or autobuild", "autobuild", REJECTED),
      ("no phaser, xtriage, nor autobuild", "autobuild", REJECTED),
      ("skip the xtriage or autobuild", "autobuild", REJECTED),
      # after "or" or "nor" a thing may have a verb of its own
      ("never run xtriage or use autobuild", "autobuild", REJECTED),
      ("do not run xtriage or try the autobuild", "autobuild", REJECTED),
      ("do not refine, rebuild nor run phaser", "phaser", REJECTED),
      ("never run xtriage or use autobuild", "xtriage", REJECTED),
      # ... not after a comma alone, where a verb begins an order
      # ("do not run xtriage, use phaser")
      ("do not run xtriage, use phaser or refine", "phaser", None),
      ("do not run xtriage, use phaser or refine", "refine", None),
      ("do not run xtriage, use phaser or refine", "xtriage", REJECTED),
      # a "just" word in the rejection of a list
      ("do not just run phaser or autobuild", "autobuild", WITH_MORE),
      ("skip just running phaser or autobuild", "autobuild", REJECTED),
      # ... also where the first thing begins with its verb
      ("do not just fit atp or refine", "refine", WITH_MORE),
      ("do not just fit atp or refine", "fit atp", WITH_MORE),
      ("never just fit atp or refine", "refine", WITH_MORE),
      ("avoid just fit atp or refine", "refine", REJECTED),
      # a program in a spelling that the classifier knows
      ("do not run real-space refine or autobuild", "autobuild",
       REJECTED),
      ("do not run auto build, real space refining or xtriage",
       "xtriage", REJECTED),
      # (a name that spans words, "sharpen ... map", is no thing of
      # a list: what stands between is not read as a part of it)
      ("do not sharpen and refine the map or rebuild", "rebuild", None),
      # (a stated limit: "twinning" is a step, as it was, also
      # where a text says it of the data)
      ("there is no twinning, refine or rebuild the model", "rebuild",
       REJECTED),
      # "or" joins the thing named to the next, after more steps
      ("no phaser, autobuild or ligandfit", "autobuild", REJECTED),
      ("no phaser, autobuild, refine or ligandfit", "autobuild",
       REJECTED),
      # (... but "or" with nothing after it joins nothing)
      ("skip xtriage, autobuild or", "autobuild", None),
      ("no phaser, autobuild or.", "autobuild", None),
      ("skip xtriage, autobuild or .", "autobuild", None),
      ("no phaser, autobuild or\n", "autobuild", None),
      # ... with an article after what joins, before the name and
      # after it (one reading of a join: _joins_at)
      ("do not run xtriage, autobuild, the refinement or validation",
       "autobuild", REJECTED),
      ("do not run xtriage, the autobuild, a refinement, or any "
       "validation", "autobuild", REJECTED),
      ("no phaser or an autobuild", "autobuild", REJECTED),
      ("no phaser, an autobuild, any refinement nor a validation",
       "autobuild", REJECTED),
      # a keyword of an action is a step of a list
      ("do not sharpen or refine", "refine", REJECTED),
      ("do not build a model or refine", "refine", REJECTED),
      ("do not predict, build or refine it", "refine", REJECTED),
      ("never improve the map, sharpen, or autobuild", "autobuild",
       REJECTED),
      # ... but for the bare name of a setting
      ("without ncs, refine or rebuild", "rebuild", None),
      ("no oligomer, refine or rebuild", "rebuild", None),
      # no "or" joins it: no list
      ("no phaser, autobuild, refine the model", "autobuild", None),
      ("no phaser, autobuild, the refinement and validation",
       "autobuild", None),
      ("no phaser, refine the model", "refine", None)):
    assert_equal(_reading(text, name), reading, text)
  no_step = advice_words.KEYWORDS_THAT_ARE_NO_STEP
  assert_equal(sorted(no_step), ["ncs", "oligomer"])
  keywords = [keyword.strip()
              for words in advice_words.ACTION_KEYWORDS.values()
              for keyword in words]
  assert_true(len(keywords) > 70 and set(no_step).issubset(keywords))
  for keyword in keywords:
    text = "do not %s or autobuild" % keyword
    assert_equal(_reading(text, "autobuild"),
                 None if keyword in no_step else REJECTED, text)
  # A reader may name more things that a list holds
  codes = re.compile(r"[a-z][a-z0-9]{2}\b")
  for text, name, with_codes in (
      ("do not fit adp, atp or gdp", "atp", REJECTED),
      ("do not fit adp, atp or gdp", "gdp", REJECTED),
      ("do not fit adp, the atp, or a gdp ligand", "atp", REJECTED),
      ("do not fit adp, atp and gdp", "atp", None),
      ("do not fit adp. atp or gdp", "atp", None)):
    place = text.index(name)
    assert_equal(advice_words.reading_at(text, place), None, text)
    assert_equal(
      advice_words.reading_at(text, place, codes), with_codes, text)
    assert_equal(
      advice_words.rejected_at(text, place, codes),
      with_codes == REJECTED, text)
  # (what is neither a step nor one of those things is no thing of
  # a list)
  text = "do not run phaser, abc or autobuild"
  assert_equal(_reading(text, "abc"), None)
  assert_equal(advice_words.reading_at(text, text.index("abc"), codes),
               REJECTED)
  assert_true(plan_generator._asks_to_rebuild(
    "without ncs restraints, refine or rebuild the model."))
  assert_true(plan_generator._asks_to_rebuild(
    "avoid overfitting, refine or rebuild as needed"))
  assert_equal(_ligand("Do not refine or fit ADP. Fit ATP."),
               (None, "ATP"))
  print("  PASSED")


def test_a_limit_and_a_word_that_says_not():
  """What is rejected for more than a limit is not rejected, on the
  line of the name; denied_before says whether a word that says
  "not" ends a text."""
  print("Test: a_limit_and_a_word_that_says_not")
  for text, reading in (
      ("do not run autobuild for more than 2 cycles", NO_ORDER),
      ("do not run autobuild longer than 2 cycles", NO_ORDER),
      ("do not run autobuild\tmore than 2 cycles", NO_ORDER),
      ("do not run autobuild\nmore than 2 cycles of refinement",
       REJECTED),
      ("do not run autobuild now\nfor more than 2 cycles refine",
       REJECTED)):
    assert_equal(_reading(text, "autobuild"), reading, text)
  # a limit leaves nothing out and is no stop: the work is done as
  # it would be with nothing said, within the limit
  for text in ("Do not run autobuild for more than 2 cycles.",
               "Do not run refinement longer than one cycle.",
               "Solve the structure. Do not run autobuild for more than "
               "2 cycles."):
    assert_equal(_stop(text), None, text)
    assert_equal(_skipped(text), [], text)
    assert_true("stop_conditions" not in _directives(text), text)
  for before, denied in (
      ("we cannot ", True), ("you should not even ", True),
      ("do not ", True), ("it doesn't ", True), ("never try to ", True),
      ("do ", False), ("we cannot fit ", False), ("", False),
      ("not just ", False)):
    assert_equal(advice_words.denied_before(before), denied, before)
  print("  PASSED")


def test_a_suggestion_refuses_nothing():
  """advice_words.refused_at: the words before a skip or stop refuse
  it as denied_before reads them, but for the one text that only
  suggests it ("why not ...?", "there is no reason not to ...",
  with or without the heading of the user's words)."""
  print("Test: a_suggestion_refuses_nothing")
  heading = advice_words.USERS_WORDS_HEADING
  for text, refused in (
      ("why not skip validation?", False),
      ("why not skip validation", False),
      ("  why  not skip validation ?!", False),
      ("why not skip validation? ", False),
      ("there is no reason not to skip validation.", False),
      ("there's no reason not to skip validation.", False),
      ("there\u2019s no reason not to skip validation.", False),
      (heading + "\nwhy not skip validation?", False),
      (heading + " why not skip validation?", False),
      # a plain request was never refused
      ("skip validation.", False),
      ("please skip validation", False),
      # a refusal
      ("do not skip validation.", True),
      ("never skip validation", True),
      ("we cannot skip validation?", True),
      (heading + "\nnever skip validation.", True),
      # more than the suggestion: read as denied_before reads it
      ("refine. why not skip validation?", True),
      ("why not skip validation? actually, do not.", True),
      ("why not skip validation only if it was run?", True),
      ("why not skip validation_cryoem?", True),
      ("why not skip validationcryoem?", True),
      ("why not skip validations?", True),
      ("why not skip validation2?", True),
      ("why not to skip validation.", True),
      ("why not even skip validation?", True),
      ("is there no reason not to skip validation?", True),
      ("readme:\nwhy not skip validation?", True),
      (heading + "\nwhy not skip validation?\nfrom readme file:\nx",
       True)):
    start = text.index("skip validat")
    end = text.index("validat") + len("validation")
    assert_equal(advice_words.refused_at(text, start, end), refused, text)
  # a long run of blanks after the suggestion is read in a bounded
  # time (a second: the pattern this one took the place of needed
  # half a minute for this text)
  import time
  text = "why not skip validation" + " " * 100000 + "x"
  began = time.time()
  assert_true(advice_words.refused_at(
    text, text.index("skip"), len("why not skip validation")))
  assert_true(time.time() - began < 5.0, time.time() - began)
  print("  PASSED")


def test_a_long_list_is_read_in_a_bounded_time():
  """A long list that does not end as a list should, before the
  name or after it, is read as no list, and in a time that does not
  double with each thing of it (each place of the text is gone on
  from once)."""
  print("Test: a_long_list_is_read_in_a_bounded_time")
  import time
  start = time.time()
  for step in ("refine", "autobuild", "ligand fitting", "phenix.refine"):
    # as many things as the reading looks back or ahead for
    many = (advice_words.REJECTION_LOOK_BACK - 20) // (len(step) + 2)
    more = (advice_words.REJECTION_LOOK_BACK - 20) // (len(step) + 1)
    text = "no " + (step + ",") * more + "bogus or autobuild"
    assert_equal(advice_words.reading_at(text, text.rindex("autobuild")),
                 None, step)
    text = "no " + (step + ", ") * many + "or autobuild"
    assert_equal(advice_words.reading_at(text, text.rindex("autobuild")),
                 REJECTED, step)
    text = "no phaser, " + (step + ",") * more + "bogus"
    assert_equal(advice_words.reading_at(text, text.index(step)),
                 None, step)
    text = "no phaser, " + (step + ", ") * (many - 2) + step + " or x"
    assert_equal(advice_words.reading_at(text, text.index(step)),
                 REJECTED, step)
  # (seconds: the patterns that these readings took the place of
  # needed minutes for one such text)
  assert_true(time.time() - start < 10.0, time.time() - start)
  print("  PASSED")


def test_the_words_of_fitting_and_of_a_ligand():
  """Each fitting word and each word for a ligand, for each reader
  that looks for it."""
  print("Test: the_words_of_fitting_and_of_a_ligand")
  for noun in LIGAND_KINDS + LIGAND_NAMES:
    text = "Fit the %s into the density." % noun
    assert_equal(_fit(text), ASKED, text)
    assert_true(plan_generator._mentions_ligand(text), text)
    text = "Do not fit the %s." % noun
    assert_equal(_fit(text), DECLINED, text)
    assert_equal(_skipped(text), ["phenix.ligandfit"], text)
  for kind in LIGAND_KINDS:
    # several of them: a refusal, and no request (as before)
    assert_equal(_fit("Do not fit any %ss." % kind), DECLINED, kind)
    assert_equal(_fit("Fit the %ss." % kind), None, kind)
  for verb in FIT_ORDERS:
    text = "Refine, then %s the ligand." % verb
    assert_equal(_fit(text), ASKED, text)
    text = "Do not %s the ligand." % verb
    assert_equal(_fit(text), DECLINED, text)
  for verb in FIT_THIRD:
    assert_equal(_fit("Refine. This run %s the ligand." % verb), ASKED,
                 verb)
  for verb in FIT_INGS:
    assert_equal(_fit("Refine, %s the ligand afterwards." % verb), ASKED,
                 verb)
    # the name of a file after a fitting word is still the ligand
    # it is named after (raw_advice_scanner.without_file_names)
    assert_equal(raw_advice_scanner.without_file_names(
      "%s ATP.pdb here" % verb), "%s ATP x.pdb here" % verb, verb)
  for verb in CODE_VERBS:
    # the BUILD step takes the code after the verb, and for the
    # classifier a sentence with such a place names a fit
    assert_equal(_ligand("%s NAG into the density" % verb),
                 (None, "NAG"), verb)
    assert_true(intent_classifier._names_another_fit(
      "%s nag into the density" % verb), verb)
    assert_equal(_ligand("do not %s NAG" % verb), (None, None), verb)
    assert_true(not intent_classifier._names_another_fit(
      "do not %s nag" % verb), verb)
  for word in sorted(advice_words.NOT_A_LIGAND_CODE):
    # a word that is no code: for the BUILD step and the classifier
    assert_equal(_ligand("fit %s" % word), (None, None), word)
    assert_true(not intent_classifier._names_another_fit(
      "fit %s" % word.lower()), word)
  # ("add" names a ligand only by a word for one: "add TLS")
  assert_equal(_ligand("add TLS"), (None, None))
  assert_true(not intent_classifier._names_another_fit("add tls"))
  print("  PASSED")


def test_declining_one_ligand_does_not_decline_another():
  """A refusal of a fit and, in another sentence, a fit of something
  for which the classifier has no word: the fit is not declined, and
  phenix.ligandfit is not left out."""
  print("Test: declining_one_ligand_does_not_decline_another")
  for text in (
      "Do not fit ADP. Fit NAG into the density.",
      "Do not add heme. Place SO4 in the density.",
      "Refine without fitting the ligand. Then fit it.",
      "Do not fit ATP.pdb. Fit GOL.pdb into the density.",
      "Solve the structure. Do not fit ADP. Fit the ligands.",
      "Do not fit the ligand. Dock them later.",
      "Do not fit ADP. Fit NAG.",
      "Do not fit ADP. Place the ligand NAG there.",
      "Do not fit ADP; dock SO4 and refine.",
      "Do not fit ADP. Fit NAG into the map.",
      "Do not fit ATP.pdb. Fit GOL.pdb.",
      "Do not fit the ligand yet. Fit it into the density map."):
    assert_true(_fit(raw_advice_scanner.without_file_names(text))
                != DECLINED, text)
    assert_equal(_skipped(text), [], text)
  # (a skip that the directive extractor's own pattern reads, "skip
  # ligand fitting", stays on the skip list as it always was, also
  # where the classifier does not take the fit for declined)
  text = "Skip ligand fitting. Refit GOL."
  assert_true(_fit(text) != DECLINED, text)
  assert_equal(_skipped(text), ["phenix.ligandfit"], text)
  # a rejected code is passed over where only the session's map or
  # model is said of it, whichever pattern finds it
  for text, named in (
      ("Do not fit ADP into the map.", (None, None)),
      ("Do not fit ADP into the map. Fit ATP.", (None, "ATP")),
      ("Do not fit ADP in chain B; fit it in chain A.", (None, "ADP")),
      # ... a code that one place declines is declined at every
      # place ("ADP into" is a place too)
      ("Do not fit the ligand ADP into the map.", (None, None)),
      ("Do not fit the ligand ADP into the map. Fit ATP.", (None, "ATP")),
      ("Do not place ligand EDO into the map.", (None, None)),
      ("Never dock the ADP ligand into the density. Fit GOL.",
       (None, "GOL")),
      # ... with each article
      ("Do not fit an ADP ligand.", (None, None)),
      ("Do not fit an ADP ligand. Fit ATP.", (None, "ATP")),
      ("Skip any ADP ligand. Fit ATP.", (None, "ATP")),
      # ... after a step of a list, and as one of a list of codes
      ("Do not build or place GDP. Fit ATP.", (None, "ATP")),
      ("Do not sharpen or fit GDP. Fit ATP.", (None, "ATP")),
      ("Do not fit ADP, ATP or GDP into the map. Fit SO4.", (None, "SO4")),
      ("Do not fit ADP, ATP and GDP into the map.", (None, "GDP")),
      # ... and after a word that says "not" of the fitting word
      ("We cannot fit ADP into the density. Fit ATP.", (None, "ATP")),
      ("You should not fit ADP. Fit ATP.", (None, "ATP")),
      ("It won't place ADP. Fit ATP.", (None, "ATP")),
      ("We cannot just fit ATP.", (None, "ATP")),
      ("We cannot fit ATP in chain B.", (None, "ATP"))):
    assert_equal(_ligand(text), named, text)
  # a file whose name begins with a word that is no code is not
  # looked for after a fitting word, however the word is written
  for text in ("fit PDB.pdb", "fit pdb.pdb", "fit Pdb.pdb"):
    assert_equal(_ligand(text, ["/w/PDB.pdb"]), (None, None), text)
  # each "just" word before what is done without the fit
  for word in JUST:
    text = "%s refine the model without fitting the ligand." % word
    assert_equal(_fit(text), DECLINED, text)
  text = "Quickly refine the model without fitting the ligand."
  assert_true(_fit(text) != DECLINED, text)
  # ... but a refusal alone, or with a fit that is refused too, or
  # with a word of three letters that is no code, declines
  for text in (
      "Do not fit ADP.",
      "Do not fit the ligand. Add waters and refine.",
      "Do not fit ADP. Do not fit NAG.",
      "Do not fit ADP. Never place NAG.",
      "Do not fit the ligand. Fit the map better.",
      "Do not fit the ligand. Dock the model into the map.",
      "Skip ligand fitting. Place all waters.",
      # ... or with a model that is docked or placed, by the words
      # that also fit a ligand
      "Do not fit the ligand. Dock model.pdb into the map.",
      "Do not fit the ligand. Dock two copies of the model in the map.",
      "Do not fit the ligand. Place one copy.",
      "Do not fit the ligand. Fit it to the map.",
      "Do not fit the ligand. Place them in the model.",
      "Do not fit the ligand. Dock model.pdb in our structure."):
    assert_equal(_fit(raw_advice_scanner.without_file_names(text)),
                 DECLINED, text)
    assert_equal(_skipped(text), ["phenix.ligandfit"], text)
  print("  PASSED")


def test_the_two_forms_of_a_program_name_read_the_same():
  """A program by its full name and by its short one: the same
  task, the same stop."""
  print("Test: the_two_forms_of_a_program_name_read_the_same")
  for full, short, more in (
      ("phenix.autosol", "autosol", " and complete the structure"),
      ("phenix.refine", "refinement", " until R-free is below 0.25"),
      ("phenix.autobuild", "autobuild",
       " and get the best model possible"),
      ("phenix.xtriage", "xtriage", ""),
      ("phenix.xtriage", "xtriage", " and stop"),
      ("phenix.molprobity", "molprobity", "")):
    # (the stop conditions only: other patterns of the directive
    # extractor know the short name alone, "run molprobity" asks
    # for a validation only, as they always did)
    by_full = _directives("run %s%s" % (full, more))["stop_conditions"]
    by_short = _directives("run %s%s" % (short, more))["stop_conditions"]
    assert_equal(by_full, by_short, full + more)
    assert_equal(by_full["after_program"], full, more)
  print("  PASSED")


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  with the_real_classifier():
    run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
