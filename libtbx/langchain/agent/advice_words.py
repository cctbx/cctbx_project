"""
The words of the advice, each table defined once.

The readers of the user's advice (the intent classifier, the directive
extractor, the plan generator, the BUILD step of the graph and the
scanner for the names of files) look for the same few things in a
text: a word that rejects what follows it, a "just" that asks for
more, a word for fitting, a word for a ligand, a residue code.  Each
of these is a table here, and the readers build their patterns from
the tables.  None of them keeps a list of its own, so two readers
cannot come to know different words (tests/tst_advice_words.py reads
every table through every reader).

There are two kinds of table, on purpose:

- narrow ones, by which something is taken away (a program is not
  run, a residue code is passed over): DENYING_WORDS and
  SETTING_ASIDE_WORDS.  A word belongs here only if it rejects
  wherever it is read.
- wide ones, by which a reading is withheld when in doubt (a request
  that may be declined is no request, a file after a word that may
  decline is not taken): NOT_WORDS, MAY_DECLINE_WORDS and
  SETS_ASIDE_WORDS.  Every narrow word is also a wide one.

The entries are pieces of regular expressions, written for a text in
lower case; a reader that reads a text as it is written compiles its
pattern without regard to case.  Blanks are written as \\s+, so the
tables serve a text whose blanks are as the user typed them and one
whose blanks were made single.

This module imports nothing but re, so every reader can import it.
"""

import re


def any_of(*pieces):
    """One group that matches any of the pieces.

    Parameters
    ----------
    *pieces : str
        Pieces of regular expressions.

    Returns
    -------
    str
        A non-capturing group of the alternatives, in the order
        given.
    """
    return r"(?:" + "|".join(pieces) + r")"


# ================================================================
# Words that reject
# ================================================================

# Words that deny the verb after them, as an order does ("do not
# run phaser").  "Cannot", "should not" and the like say something
# of a subject and are no order: they are NOT_WORDS only.
DENYING_WORDS = (r"do\s+not", r"don['\u2019]?t", r"never")
# Words that set aside the thing after them ("skip xtriage")
SETTING_ASIDE_WORDS = (
    r"skip", r"omit", r"avoid", r"leave\s+out", r"no", r"without")
DENYING = any_of(*DENYING_WORDS)
SETTING_ASIDE = any_of(*SETTING_ASIDE_WORDS)
# A word that rejects what stands right after it
REJECTING = r"\b" + any_of(*(SETTING_ASIDE_WORDS + DENYING_WORDS)) + r"\b"

# After a word that denies, these ask for what is named and for
# more ("do not just run phaser")
JUST_WORDS = (r"just", r"only", r"merely", r"simply")
JUST = any_of(*JUST_WORDS)
# The forms in which a "just" word by itself asks for a stop after
# what it names ("only run phaser", "just run xtriage", "just do the
# refinement"): these and no others, as it was (each other word and
# verb would add a stop to texts that have none).
STOP_BY_A_JUST_WORD = ((r"only", r"run"), (r"just", r"(?:do|run)"))

# Every word that says "not": "not", "never", "cannot", each word
# that ends in n't (don't, isn't, haven't) and the same without the
# apostrophe (dont, isnt, havent)
NOT_WORDS = (
    r"not", r"never", r"cannot", r"\w+n['\u2019]t",
    r"(?:do|does|did|is|are|was|were|has|have|had|wo|would|should|"
    r"could|ca|must|need)nt")
NOT_WORD = any_of(*NOT_WORDS)
# "No need", which before a word that sets aside denies it as a
# word of "not" does ("there is no need to skip xtriage")
NO_NEED = r"no\s+need"
# Every word that may decline what a sentence asks for
MAY_DECLINE_WORDS = NOT_WORDS + (
    r"no", r"none", r"nothing", r"neither", r"nor",
    r"skip\w*", r"avoid\w*", r"omit\w*", r"leav\w+\s+out",
    r"exclud\w*", r"ignor\w*", r"refrain\w*", r"forgo\w*",
    r"forego\w*", r"refus\w*", r"disabl\w*", r"postpon\w*",
    r"defer\w*", r"delay\w*", r"hold\s+off", r"cancel\w*",
    r"unnecessary", r"needless")
MAY_DECLINE = any_of(*MAY_DECLINE_WORDS)
# Words that set something aside, which after an order is something
# else than what the order asks for ("fit the ligand without
# changing the protein")
SETS_ASIDE_WORDS = (
    r"without", r"instead\s+of", r"rather\s+than", r"except")
SETS_ASIDE = any_of(*SETS_ASIDE_WORDS)

# ================================================================
# What may stand between a rejecting word and the thing it rejects
# ================================================================

# Small words ("never try to run phaser", "do not even fit ADP")
SMALL_WORDS = (
    r"to", r"ever", r"even", r"also", r"try\s+to", r"need\s+to",
    r"attempt\s+to")
# ... of which "to" alone does not stand after a word that sets
# aside: "skip to the refinement" asks for the refinement ("no need
# to run xtriage" rejects it)
SMALL_WORDS_AFTER_SETTING_ASIDE = tuple(
    word for word in SMALL_WORDS if word != r"to")
# What is done with a program or a step
DOING_VERBS = (
    r"run(?:ning)?", r"us(?:e|ing)", r"do(?:ing)?", r"try(?:ing)?",
    r"check(?:ing)?(?:\s+for)?", r"calculat(?:e|ing)",
    r"analyz(?:e|ing)", r"comput(?:e|ing)", r"generat(?:e|ing)",
    r"perform(?:ing)?", r"includ(?:e|ing)", r"attempt(?:ing)?")
# ... and with a ligand (the fitting words, below, as they stand
# after a rejecting word)
FITTING_VERBS = (
    r"(?:re-?)?fit(?:ting)?", r"plac(?:e|ing)", r"add(?:ing)?",
    r"dock(?:ing)?")
ARTICLE = r"(?:the|a|an|any)"

# ================================================================
# The words by which a text names each action of a structure
# determination
# ================================================================

# The directive extractor finds the actions that a text asks for by
# these (directive_extractor._ACTION_TABLE, which adds the program
# of each action).  The longest are tried first; a keyword of one
# word is matched as a word of its own, one of several words as it
# stands.  They are here, with the other words of advice, because
# each is also a thing that a list of rejected things may hold
# (A_STEP, below).
ACTION_KEYWORDS = {
    "analyze": (
        "analyze data", "data quality", "data analysis",
        "analyze map", "xtriage", "mtriage", "map quality",
        "map triage",
    ),
    "solve": (
        # v119.H14: removed "solve the structure" and
        # "solve structure" — these are goal phrases, not method
        # requests.  When a README says "Solve the structure..."
        # combined with another action (e.g., "...and stop after
        # refinement"), the multi-action branch was setting
        # start_with_program=phenix.phaser, which forced phaser
        # into the workflow even on SAD/MAD datasets where the
        # correct method is autosol.  The remaining keywords
        # still match explicit method requests ("molecular
        # replacement", "phaser", "mr "), which is the intended
        # semantic of the `solve` action.  See run_39_openai
        # batch analysis (1029B-sad and similar datasets).
        "molecular replacement", "phaser", "mr ",
    ),
    "phase": (
        "experimental phasing", "sad phasing",
        "mad phasing", "autosol", "anomalous phasing",
    ),
    "predict_build": (
        "predict and build", "predict, build",
        "predict then build", "predict_and_build",
    ),
    "predict": (
        "predict a model", "predict model", "predict",
    ),
    "build": (
        "build a model", "build model", "build the model",
        "model building", "autobuild", "map to model",
        "map_to_model", "build",
    ),
    "denmod": (
        "density modif", "density-modif", "density mod",
        "denmod", "resolve_cryo_em", "resolve cryo",
        "improve map", "improve the map", "improve phases",
    ),
    "sharpen": (
        "map sharpening", "auto-sharpen", "autosharpen",
        "sharpen",
    ),
    "refine": (
        "real_space_refine", "refinement", "refine",
        "pick water", "add water",
    ),
    "ligandfit": (
        "ligand fit", "fit ligand", "ligandfit",
        "place ligand", "fit the ligand",
        "place the ligand", "fit atp", "fit nad",
        "fit fad", "fit heme", "add ligand",
        "add the ligand", "dock ligand",
    ),
    "validate": (
        "validation", "validate", "molprobity",
    ),
    "polder": (
        "polder map", "omit map", "polder",
    ),
    "dock": (
        "dock in map", "dock into map", "dock_in_map",
    ),
    "symmetry": (
        "map symmetry", "find symmetry",
        "determine symmetry", "apply symmetry",
        "apply ncs", "ncs", "oligomer",
    ),
}

# ================================================================
# The steps of a structure determination
# ================================================================

# The things a list of rejected things may hold ("do not run MR or
# model building", "no phaser, autobuild or ligandfit"): a list is
# read only if every thing in it before the one asked about is one
# of these, so that "without NCS restraints, refine or rebuild"
# rejects no rebuilding.
STEP_NOUNS = (
    r"refinement", r"refining", r"real[\s\-_]?space[\s\-_]?refinement",
    r"ensemble[\s\-_]?refinement",
    r"(?:model[\s\-]+)?(?:re-?)?building", r"auto[\s\-]?build(?:ing)?",
    r"molecular\s+replacement", r"mr", r"phaser", r"phasing",
    r"auto[\s\-]?sol", r"xtriage", r"mtriage",
    r"twinning(?:\s+analysis)?", r"validation", r"validating",
    r"molprobity", r"polder", r"density\s+modification",
    r"resolve[\s\-_]?cryo[\s\-_]?em", r"(?:map[\s\-_]?)?sharpening",
    r"map[\s\-_]?to[\s\-_]?model", r"dock[\s\-_]?in[\s\-_]?map",
    r"map[\s\-_]?symmetry", r"predict[\s\-_]?and[\s\-_]?build",
    r"water\s+picking", r"waters",
    r"process[\s\-_]?predicted[\s\-_]?model")
STEP_VERBS = (
    r"refine", r"re-?build", r"auto[\s\-]?build", r"validate",
    r"sharpen\s+(?:the\s+)?maps?")
# ... and what else names a step in such a list: the fit of a
# ligand, a program by its full name, and a program by its short
# name (the programs of knowledge/programs.yaml, and two more names
# by which molecular replacement is asked for)
OTHER_STEPS = (
    r"ligand[\s\-]?fit(?:ting)?", r"phenix\.[\w\-]+(?:\.[\w\-]+)*")
PROGRAM_NAMES = (
    r"xtriage", r"mtriage", r"map_symmetry", r"predict_and_build",
    r"phaser", r"picard", r"autobuild", r"autobuild_denmod", r"autosol",
    r"dock_in_map", r"map_to_model", r"process_predicted_model",
    r"refine", r"real_space_refine", r"ligandfit", r"pdbtools",
    r"resolve_cryo_em", r"map_sharpening", r"polder", r"molprobity",
    r"map_correlations", r"model_vs_data", r"validation_cryoem",
    r"holton_geometry_validation", r"phasertng", r"voyager")
# ... and each name by which the classifier of the intent knows a
# program (matched without regard to case), as far as the word goes:
# whatever is read as the name of a program is a thing of a list
# ("do not run real-space refine or autobuild").  Not the patterns
# with ".*" in them, which span words and have their keywords among
# the actions.
# Right after the letters MR: they are not part of a file name
# ("MR.pdb", "1abc-MR.pdb", "MR-1.mtz", "results/MR.pdb": what is left
# of the run of non-blank characters holds a dot and then a letter or
# a digit).  "run MR." and "do MR (model.pdb)" are not file names.
# Other words in the name of a file (PHASER.1.pdb, autobuild_1.pdb)
# are not seen here: the readers of the advice take the names of
# files out of the text (raw_advice_scanner.without_file_names)
# before they call classify_intent or use these patterns.
NOT_IN_A_FILE_NAME = r"(?!\S*\.\w)"
# MR as a word for molecular replacement (the texts are matched without
# regard to case).  Read here and by the tutorial patterns of
# directive_extractor.extract_directives_simple.
MR_AS_A_WORD = r"\bMR\b" + NOT_IN_A_FILE_NAME
PROGRAM_ALIAS_PATTERNS = {
    "phenix.xtriage": [
        r"xtriage", r"data\s+quality",
        r"twinning", r"twinning\s+analysis",
    ],
    "phenix.phaser": [
        r"phaser", r"molecular\s+replacement\b",
        MR_AS_A_WORD,
    ],
    "phenix.refine": [
        r"\brefine\b", r"refinement",
    ],
    "phenix.real_space_refine": [
        r"real.?space.?refin",
    ],
    "phenix.autobuild": [
        r"autobuild", r"auto.?build",
        r"model\s+building",
    ],
    "phenix.autosol": [
        r"autosol", r"auto.?sol",
    ],
    "phenix.ligandfit": [
        r"ligand\s*fit", r"fit.*ligand",
        r"place.*ligand", r"ligand\s+fitting",
    ],
    "phenix.polder": [
        r"polder", r"omit\s+map",
    ],
    "phenix.molprobity": [
        r"molprobity", r"validat(?:e|ion)",
    ],
    "phenix.mtriage": [
        r"mtriage",
    ],
    "phenix.map_to_model": [
        r"map.?to.?model",
    ],
    "phenix.map_sharpening": [
        r"map.?sharpen", r"sharpen.*map",
        r"auto.?sharpen",
    ],
    "phenix.dock_in_map": [
        r"dock.*(?:in|into)\s+map",
    ],
    "phenix.resolve_cryo_em": [
        r"resolve.?cryo",
        r"resolve_cryo_em",
        r"density\s+modif",
    ],
    "phenix.map_symmetry": [
        r"map.?symmetry",
    ],
    "phenix.predict_and_build": [
        r"predict.?and.?build",
    ],
    "phenix.process_predicted_model": [
        r"process.?predict",
    ],
    "phenix.ensemble_refinement": [
        r"ensemble.?refin",
    ],
}
ALIAS_STEPS = tuple(sorted(set(
    r"(?i:" + alias + r")\w*"
    for aliases in PROGRAM_ALIAS_PATTERNS.values() for alias in aliases
    if ".*" not in alias)))
# ... and each keyword of an action (ACTION_KEYWORDS) as it stands
# ("do not sharpen or refine", "do not build a model or refine"),
# but for the bare names of a setting, which stand in a text for
# other reasons: "without NCS, refine or rebuild" rejects no
# rebuilding.
KEYWORDS_THAT_ARE_NO_STEP = ("ncs", "oligomer")
ACTION_STEPS = tuple(sorted(set(
    r"\s+".join(re.escape(part) for part in keyword.split())
    for keywords in ACTION_KEYWORDS.values() for keyword in keywords
    if keyword.strip() not in KEYWORDS_THAT_ARE_NO_STEP)))
ALL_STEPS = tuple(sorted(set(
    STEP_NOUNS + STEP_VERBS + OTHER_STEPS + PROGRAM_NAMES + ALIAS_STEPS
    + ACTION_STEPS)))
A_STEP = any_of(*ALL_STEPS)

# ================================================================
# Fitting a ligand
# ================================================================

# The fitting words, as an order, of a third person and as what is
# being done
FIT_ORDERS = (r"fit", r"place", r"add", r"dock")
FIT_THIRD = (r"fits", r"places", r"adds", r"docks")
FIT_INGS = (r"fitting", r"placing", r"adding", r"docking")
FIT_WORDS = FIT_ORDERS + FIT_THIRD + FIT_INGS
FIT_ORDER = any_of(*FIT_ORDERS)
FIT_ING = any_of(*FIT_INGS)
# The fitting words after which a residue code names the ligand
# ("fit ATP", "refit ATP", "place ATP", "dock ATP").  "Add" is not
# one of them: "add TLS" and "add NCS" name no ligand.
CODE_VERB = r"(?:(?:re-?)?fit|place|dock)"

# The words for a ligand: kinds, which have a plural, and names
LIGAND_KINDS = (
    r"ligand", r"cofactor", r"inhibitor", r"substrate", r"drug",
    r"small.?molecule")
LIGAND_NAMES = (r"atp", r"adp", r"nad", r"fad", r"heme")


def ligand_noun(plural=False):
    """The pattern of a word for a ligand.

    Parameters
    ----------
    plural : bool
        Also the plural of the kinds ("ligands", "inhibitors").

    Returns
    -------
    str
        A non-capturing group.
    """
    kinds = any_of(*LIGAND_KINDS) + (r"s?" if plural else r"")
    return any_of(kinds, *LIGAND_NAMES)


# A residue code of three characters, read without regard to case
RESIDUE_CODE = r"[A-Z][A-Z0-9]{2}"
# Words of three characters that stand where a code may stand and
# are none.  (NOR is here as AND and BUT are: a word that joins the
# things of a list, "neither waters nor ligand".)
NOT_A_LIGAND_CODE = frozenset((
    "THE", "AND", "FOR", "FIT", "RUN", "USE", "ADD", "ALL", "NOT",
    "BUT", "HAS", "ARE", "WAS", "CAN", "MAY", "SET", "PDB", "MTZ",
    "CIF", "MAP", "LOG", "SEQ", "YES", "NOR"))

# Where a ligand is fitted when nothing is chosen by saying so: the
# density, the map or the model of the session.  ("In chain B",
# "into the pocket" and "into the omit map" do choose.)
WHERE_OF_THE_SESSION = (
    r"(?:\s+(?:in|into|to|on|for)\s+(?:(?:the|this|my|our)\s+)?"
    r"(?:(?:electron\s+)?density(?:\s+map)?|map"
    r"|model|structure))?")



# The letter that stands for the name of a file where the names
# are taken out of a text (raw_advice_scanner.without_file_names:
# "fit ATP.pdb" becomes "fit ATP x.pdb")
FILE_NAME_STAND_IN = "x"

# ================================================================
# What the words right before a place say of it
# ================================================================

# What the text names at a place is rejected where a rejecting word
# (DENYING_WORDS, SETTING_ASIDE_WORDS) stands right before it: "skip
# xtriage", "omit autobuild", "no autobuild", "without phaser",
# "avoid the refinement", "never run autosol", "don't run autosol",
# "do not use phaser", "skip running xtriage", "never try to run
# phaser", "do not fit ADP".  Between the two may stand small words,
# one verb and an article (SMALL_WORDS, DOING_VERBS, FITTING_VERBS,
# ARTICLE) and nothing else: other words ("no time for xtriage",
# "skip the slow xtriage") are not seen.
# With a "just" word before the verb, after a word that denies ("do
# not just run phaser", "don't only run autobuild", "never simply
# run autosol"), the text asks for what it names and for more: no
# rejection, but what is named is not the task and not where the
# agent stops (WITH_MORE).  After a word that sets aside it is a
# rejection: "skip only running autobuild" leaves autobuild out.
# (With no verb after it, "skip only autobuild", it is one of the
# other words between the two, which are not seen.)
_REJECTING_WORD = re.compile(REJECTING)
# A rejecting word with the small words that may follow it
_REJECTION_HEAD = (
    r"\b(?:" + DENYING + r"\s+(?:" + any_of(*SMALL_WORDS) + r"\s+)*"
    r"|" + SETTING_ASIDE + r"\s+(?:"
    + any_of(*SMALL_WORDS_AFTER_SETTING_ASIDE) + r"\s+)*)")
_REJECTION = (
    _REJECTION_HEAD
    + r"(?:(?P<more>" + JUST + r"\s+)?"
    + any_of(*(DOING_VERBS + FITTING_VERBS)) + r"\s+)?"
    r"(?:" + ARTICLE + r"\s+)?")
_REJECTED_BEFORE = re.compile(_REJECTION)
_DENIES = re.compile(DENYING)
# A list of rejected things, up to the place where its next thing
# is named: "do not run MR or " (autobuilding), "no phaser, "
# (autobuild or ligandfit), "do not refine or " (fit ADP).  Each
# thing before the place is a step (A_STEP: see STEP_NOUNS; a
# reader may name more things, as the reader of the ligand does
# with the codes of ligands) with what joins it to the next: a
# comma, "or" or "nor", or both, and then an article or none
# (_joins_at, the one reading of a join, before the place and after
# it).  A list is taken for one only if "or" or "nor" joins it:
# right before the thing named, or after it ("no phaser, refine the
# model" is no list).  The word after "or" is asked for, so that
# "or" is not seen in a word cut off where the reading ends.
# A list is read thing by thing and each place in the text is gone
# on from once (_a_list_before, _or_joins_after): several entries
# of the tables match the same word ("refine" is a step and a
# program), and a pattern that repeats them all takes a time that
# doubles with every thing of a list that does not end as a list
# should.
_REJECTION_WORDS = re.compile(_REJECTION_HEAD)
_REJECTION_VERB = re.compile(
    r"(?P<more>" + JUST + r"\s+)?(?P<verb>"
    + any_of(*(DOING_VERBS + FITTING_VERBS)) + r")\s+")
# A "just" word right before the thing named counts where the thing
# begins with such a verb ("do not just fit atp", read at "fit atp")
_REJECTED_JUST_BEFORE = re.compile(
    _REJECTION_HEAD + r"(?P<more>" + JUST + r"\s+)")
_A_VERB_AT = re.compile(
    any_of(*(DOING_VERBS + FITTING_VERBS)) + r"\s")
_REJECTION_ARTICLE = re.compile(ARTICLE + r"\s+")
_JOINED_VERB = re.compile(
    any_of(*(DOING_VERBS + FITTING_VERBS)) + r"\s+")
_ANY_STEP = re.compile(A_STEP)
_EACH_STEP = tuple(re.compile(step) for step in ALL_STEPS)
_JOIN = re.compile(
    r"\s*,\s*(?:(?P<also>or|nor)\s+)?|\s+(?P<alone>or|nor)\s+")
_WORD_AT = re.compile(r"\w")
# A rejecting word rejects nothing ...
# ... if it is itself denied: "do not skip xtriage", "never omit
# the validation", "we cannot skip xtriage"
# ("do not ever skip xtriage", "never try to omit the validation":
# the small words may stand between, as after a rejecting word),
# or after "no need to": "there is no need to avoid the ATP ligand"
_DENIED_BEFORE = re.compile(
    r"\b" + any_of(NOT_WORD, NO_NEED)
    + r"\s+(?:" + any_of(*SMALL_WORDS) + r"\s+)*$")
# (For a rejecting word, reading_at: the word "not" right after "if"
# denies nothing.  "If not skip autobuild" is "if that is not so,
# skip autobuild".  Only that word: "if cannot skip xtriage" and "if
# no need to skip xtriage" deny as anywhere.)
_IF_NOT_BEFORE = re.compile(r"\bif\s+not\s+$")
# (A stated limit: only a word right before it denies a rejecting
# word.  "Not without rebuilding" asks for the rebuilding, but an
# order not to come to an end without something, "do not stop
# without rebuilding", is read as a rejection of it: "without"
# rejects what it names whatever else stands before it.  What must
# run before a run ends is not read anywhere.  A word that says
# "not" earlier in the sentence usually denies something else: "if
# the model is not complete, refine without rebuilding".)
# ... if what it rejects is only more than a limit: "do not run
# autobuild for more than 2 cycles", "do not run refinement longer
# than one cycle".  The limit follows the name: a step of the tables
# as far as it goes ("real space refinement", "map to model"), or
# any name of one word or two.
_NAME_WORD = r"(?!(?:and|or|nor|then|but)\b)[\w\-]+(?:\.[\w\-]+)*"
# (on one line: the limit of another sentence is not this one's)
_LIMIT = r"[ \t]+(?:for[ \t]+)?(?:more|longer|fewer|less)[ \t]+than\b"
_LIMIT_AT = re.compile(_LIMIT)
_LIMITED_AFTER = re.compile(
    _NAME_WORD + r"(?:[ \t]+" + _NAME_WORD + r")?" + _LIMIT)
# How far back from the name a rejecting word is looked for, and
# how far after it the "or" of a list and a limit (characters; a
# list of rejected things is shorter)
REJECTION_LOOK_BACK = 200
# "phenix." and what else stands before a name in its full form
# ("phenix.voyager." before "picard")
_FULL_NAME_BEFORE = re.compile(r"\bphenix\.(?:[\w\-]+\.)*$")

# The count of steps is not this reading.  Before rejections were
# read in one place, the directive extractor left a step out of its
# count of the steps of a text where one of these words stood right
# before the step's keyword ("don't build", "skip refinement", "no
# autobuild"; not "do not run refinement", where a verb stands
# between, and not "omit autobuild").  It still counts by them, and
# by nothing else (directive_extractor._detect_actions): the count
# decides whether the agent stops after a single step, and it is
# left as it was so that no text makes a run end earlier than it
# did.  What a text rejects is read by reading_at and is then taken
# out of the directives; a rejection adds nothing to them.  Each
# word here is a rejecting word (DENYING_WORDS, SETTING_ASIDE_WORDS;
# tests/tst_advice_words.py).  The pattern is read without regard to
# case and, as it always was, at the end of the text before the
# keyword with no word boundary before it.
STEP_NOT_COUNTED_WORDS = (r"don'?t", r"do\s+not", r"never", r"skip", r"no")
STEP_NOT_COUNTED_BEFORE = any_of(*STEP_NOT_COUNTED_WORDS) + r"\s*$"
# In the same way the directive extractor reads that a text itself
# asks to leave the validation out by one of these words right
# before "validat..." ("skip validation", "no validation", "don't
# validate"), as it did before rejections were read in one place.
VALIDATION_LEFT_OUT_WORDS = (r"skip", r"no", r"don'?t")
VALIDATION_LEFT_OUT = any_of(*VALIDATION_LEFT_OUT_WORDS) + r"\s+validat"
# (the rest of the word, where a reader needs the end of the mention)
VALIDATION_WORD_END = r"(?:e|ion|ing)?"

# What the words right before a name say of it (reading_at)
REJECTED = "rejected"
WITH_MORE = "with more"
NO_ORDER = "no order"


def _thing_ends(text, start, end, things=None):
    """Where a thing of a list that starts at a place may end.

    Parameters
    ----------
    text : str
        The text, in lower case.
    start : int
        Where the thing starts.
    end : int
        Where the reading ends.
    things : compiled pattern, optional
        What else than a step a list may hold.

    Returns
    -------
    set of int
        The end of every entry of the tables of steps that matches
        there, and of things if it does (none where no thing
        starts).
    """
    ends = set()
    if _ANY_STEP.match(text, start, end):
        found = (step.match(text, start, end) for step in _EACH_STEP)
        ends.update(step.end() for step in found if step)
    other = things.match(text, start, end) if things is not None else None
    if other:
        ends.add(other.end())
    return ends


def _joins_at(text, place, end):
    """Where the next thing of a list may start, after a thing that
    ends at a place.

    Parameters
    ----------
    text : str
        The text, in lower case.
    place : int
        Where a thing of the list ends.
    end : int
        Where the reading ends.

    Returns
    -------
    list of (int, bool)
        The places after what joins the thing to the next: a comma,
        "or" or "nor", or a comma and one of them; after "or" or
        "nor" a verb of doing or fitting, or not ("never run
        xtriage or use autobuild"; after a comma alone a verb
        begins an order of its own: "do not run xtriage, use
        phaser"); then an article, or not.  With each, whether "or"
        or "nor" is in the join.  Empty where nothing joins.
    """
    join = _JOIN.match(text, place, end)
    if not join:
        return []
    by_or = bool(join.group("also") or join.group("alone"))
    starts = [join.end()]
    verb = _JOINED_VERB.match(text, join.end(), end) if by_or else None
    if verb:
        starts.append(verb.end())
    places = []
    for start in starts:
        places.append((start, by_or))
        article = _REJECTION_ARTICLE.match(text, start, end)
        if article:
            places.append((article.end(), by_or))
    return places


def _limited_at(text, position, end):
    """Say whether what is named at a place is followed by a limit
    ("for more than 2 cycles"), on its line.

    Parameters
    ----------
    text : str
        The text, in lower case.
    position : int
        Where the name starts.
    end : int
        Where the reading ends.

    Returns
    -------
    bool
        True if the limit follows a step of the tables that starts
        at the place, as far as the step goes, or a name of one
        word or two.
    """
    if any(_LIMIT_AT.match(text, thing_end, end)
           for thing_end in _thing_ends(text, position, end)):
        return True
    return bool(_LIMITED_AFTER.match(text, position, end))


def _a_list_before(before, start, things=None):
    """Say whether the rejecting word at a place reaches the end of
    the text through a list of things.

    Parameters
    ----------
    before : str
        The text before the thing named, in lower case.
    start : int
        Where the rejecting word starts.
    things : compiled pattern, optional
        What else than a step a list may hold.

    Returns
    -------
    tuple of (bool, bool) or None
        None if no list of one thing or more, each with what joins
        it to the next thing, runs from the rejecting word (with its
        small words, its verb and its article, or without) to the
        end.  Else whether a "just" word stands before the verb, as
        the group "more" of _REJECTED_BEFORE says of a thing that
        stands alone, and whether "or" or "nor" is in the join right
        before the end.
    """
    end = len(before)
    words = _REJECTION_WORDS.match(before, start)
    if not words:
        return None
    heads = [(False, words.end())]
    verb = _REJECTION_VERB.match(before, words.end())
    if verb:
        heads.append((bool(verb.group("more")), verb.end()))
        if verb.group("more"):
            # ... or the verb is the first word of the first thing
            # ("do not just fit atp or refine")
            heads.append((True, verb.start("verb")))
    for more, place in list(heads):
        article = _REJECTION_ARTICLE.match(before, place)
        if article:
            heads.append((more, article.end()))
    for more, head in heads:
        seen = set()
        new = [head]
        while new:
            place = new.pop()
            for thing_end in _thing_ends(before, place, end, things):
                for after, by_or in _joins_at(before, thing_end, end):
                    if after == end:
                        return more, by_or
                    if after not in seen:
                        seen.add(after)
                        new.append(after)
    return None


def _or_joins_after(text, start, end, things=None):
    """Say whether "or" or "nor" joins the thing named at a place to
    the next, alone or after more things of a list.

    Parameters
    ----------
    text : str
        The text, in lower case.
    start : int
        Where the thing is named.
    end : int
        Where the reading ends.
    things : compiled pattern, optional
        What else than a step a list may hold.

    Returns
    -------
    bool
        True for "autobuild or ligandfit" and for "autobuild, the
        refinement, or ligandfit" read at "autobuild"; a word
        follows the "or".  What stands at the place must be a
        step of the tables or one of things: nothing else is a
        thing of a list.
    """
    seen = set([start])
    new = [start]
    while new:
        place = new.pop()
        for thing_end in _thing_ends(text, place, end, things):
            for after, by_or in _joins_at(text, thing_end, end):
                if by_or:
                    if _WORD_AT.match(text, after, end):
                        return True
                elif after not in seen:
                    seen.add(after)
                    new.append(after)
    return False


def denied_before(before):
    """Say whether a word that says "not" stands at the end of a
    text, alone or with the small words that may follow a rejecting
    word ("we cannot ", "should not even ").

    Parameters
    ----------
    before : str
        The text before a place, in lower case.

    Returns
    -------
    bool
    """
    return bool(_DENIED_BEFORE.search(before))


# The heading that advice_preprocessor.combine_raw_advice writes
# before the user's own words, in lower case (the agent hands the
# advice on with it; tests/tst_directive_extractor.py holds the two
# together).
USERS_WORDS_HEADING = "user instructions:"
# "Why not stop after MR?", "There is no reason not to skip
# validation.": a text that is this one sentence, and nothing more,
# suggests what it names in one word; its "not" refuses nothing.
_SUGGESTED_BEFORE = re.compile(
    r"^\s*(?:" + re.escape(USERS_WORDS_HEADING) + r"\s*)?"
    r"(?:why\s+not|there(?:\s+is|['\u2019]s)\s+no\s+reason\s+not\s+to)"
    r"\s+$")
# Closing marks, and the end (a run of blanks can be matched in one
# way only, so that a long one is read in linear time)
_THE_TEXT_ENDS = re.compile(r"\s*(?:[.?!]+\s*)?$")


def refused_at(advice_lower, start, end):
    """Say whether the words before a mention of one skip or stop
    in a lower-case text ("skip validation", "stop after MR")
    refuse it, as denied_before reads them.

    A suggestion refuses nothing: a text that begins "why not" or
    "there is no reason not to" (after the heading of the user's
    words, if it has one) right before the mention, and ends with
    the mention and closing marks.  It has no words that could take
    the suggestion back, deny it or limit it ("why not skip
    validation?  Actually, do not skip it"; "... only if it has
    been run").  Every other text is read as denied_before reads
    it.

    Parameters
    ----------
    advice_lower : str
        The text, in lower case.
    start : int
        Where the mention starts.
    end : int
        Where the mention ends.

    Returns
    -------
    bool
    """
    return denied_before(advice_lower[:start]) and not (
        _SUGGESTED_BEFORE.search(advice_lower[:start])
        and _THE_TEXT_ENDS.match(advice_lower, end))


def reading_at(advice_lower, position, things=None):
    """Say what the words right before a place say of what is named
    there.

    A rejecting word reaches the name alone or as one of a list
    joined by "or"; the last one that reaches it decides.  A name in
    its full form ("phenix.autosol") is taken from where that form
    starts.

    Parameters
    ----------
    advice_lower : str
        The text, in lower case.
    position : int
        Where the name starts in it.
    things : compiled pattern, optional
        What else than a step a list of rejected things may hold
        (the reader of the ligand: the codes of ligands).

    Returns
    -------
    str or None
        REJECTED ("do not run phaser"); WITH_MORE (asked for, and
        not as all there is to do: "do not just run phaser"; only
        after a word that denies, so "skip only running phaser" is
        REJECTED); NO_ORDER for a denied rejecting word ("do not
        skip xtriage") and for a rejection of more than a limit ("do
        not run autobuild for more than 2 cycles"): it is said how
        the work is to be done, and what is named is neither left
        out nor all there is to do; None for nothing.
    """
    # Only the text right before the name (twice the look back, so
    # that a word at its start is seen whole) and right after it
    # is read: the time does not grow with the length of the text.
    first = max(0, position - 2 * REJECTION_LOOK_BACK)
    before = advice_lower[first:position]
    full = _FULL_NAME_BEFORE.search(before)
    if full:
        position = first + full.start()
        before = before[:full.start()]
    after = position + REJECTION_LOOK_BACK
    words = list(_REJECTING_WORD.finditer(
        before, max(0, len(before) - REJECTION_LOOK_BACK)))
    for word in reversed(words):
        start = word.start()
        found = _REJECTED_BEFORE.fullmatch(before, start)
        if found:
            more = bool(found.group("more"))
        elif (_REJECTED_JUST_BEFORE.fullmatch(before, start)
              and _A_VERB_AT.match(advice_lower, position)):
            more = True
        else:
            listed = _a_list_before(before, start, things)
            if listed is None:
                continue
            more, by_or = listed
            if not (by_or or _or_joins_after(
                    advice_lower, position, after, things)):
                continue
        if ((_DENIED_BEFORE.search(before[:start])
             and not _IF_NOT_BEFORE.search(before[:start]))
                or _limited_at(advice_lower, position, after)):
            return NO_ORDER
        if more and _DENIES.fullmatch(word.group()):
            return WITH_MORE
        return REJECTED
    return None


def rejected_at(advice_lower, position, things=None):
    """Say whether what is named at a place is rejected by the
    words right before it ("do not run phaser").

    Parameters
    ----------
    advice_lower : str
        The text, in lower case.
    position : int
        Where the name starts in it.
    things : compiled pattern, optional
        What else may stand in a list (as for reading_at).

    Returns
    -------
    bool
    """
    return reading_at(advice_lower, position, things) == REJECTED


def not_the_task_at(advice_lower, position):
    """Say whether what is named at a place is not what the text
    asks the agent to do and then stop: it is rejected, or asked for
    with more ("do not just run phaser"), or only said how it is to
    be done ("do not skip xtriage", "do not run autobuild for more
    than 2 cycles").

    Parameters
    ----------
    advice_lower : str
        The text, in lower case.
    position : int
        Where the name starts in it.

    Returns
    -------
    bool
    """
    return reading_at(advice_lower, position) is not None


def lower_in_place(text):
    """Return the text in lower case, character by character, so
    that a position in it is the same position in the text.

    Parameters
    ----------
    text : str

    Returns
    -------
    str
        Of the length of text: a character whose lower case is more
        than one character is left as it is.
    """
    lower = text.lower()
    if len(lower) == len(text):
        return lower
    return "".join(
        c.lower() if len(c.lower()) == 1 else c for c in text)
