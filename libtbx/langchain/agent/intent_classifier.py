"""
Intent Classifier for PHENIX AI Agent (v115).

Classifies user advice into one of four intent categories
that drive the agent's stopping behavior:

  solve             → full workflow to convergence
  solve_constrained → full workflow, method locked
  task              → single program, stop after
  tutorial          → follow described steps, stop when done

Usage:
    from agent.intent_classifier import classify_intent

    result = classify_intent(user_advice)
    # result = {
    #   "intent": "task",
    #   "confidence": "high",
    #   "task_program": "phenix.xtriage",
    #   "method_constraint": None,
    #   "reason": "Explicit single-program command",
    # }
"""

from __future__ import absolute_import, division, print_function

import bisect
import logging
import os
import re

try:
    import yaml
except ImportError:
    yaml = None


# ================================================================
# Intent categories
# ================================================================

SOLVE = "solve"
SOLVE_CONSTRAINED = "solve_constrained"
TASK = "task"
TUTORIAL = "tutorial"

# ================================================================
# "MR" as a word
# ================================================================

# Right after the letters MR: they are not part of a file name
# ("MR.pdb", "1abc-MR.pdb", "MR-1.mtz", "results/MR.pdb": what is left
# of the run of non-blank characters holds a dot and then a letter or
# a digit).  "run MR." and "do MR (model.pdb)" are not file names.
# Other words in the name of a file (PHASER.1.pdb, autobuild_1.pdb)
# are not seen here: the readers of the advice take the names of
# files out of the text (raw_advice_scanner.without_file_names)
# before they call classify_intent or use these patterns.  This
# module imports nothing but re, so that it can be loaded by itself.
NOT_IN_A_FILE_NAME = r"(?!\S*\.\w)"
# MR as a word for molecular replacement (the texts are matched without
# regard to case).  Read here and by the tutorial patterns of
# directive_extractor.extract_directives_simple.
MR_AS_A_WORD = r"\bMR\b" + NOT_IN_A_FILE_NAME

# ================================================================
# A rejected program
# ================================================================

# What the text names is rejected where a rejecting word stands
# right before it: "skip xtriage", "no autobuild", "without phaser", "avoid
# the refinement", "never run autosol", "don't run autosol", "do not
# use phaser", "skip running xtriage".  Other words between the two
# ("no need to run xtriage") are not seen.
# With "just" or "only" right after a rejecting word that denies
# ("do not just run phaser", "don't only run autobuild", "never just
# run autosol": _DENIES) the text asks for what it names and for
# more: no rejection, but what is named is not the task and not
# where the agent stops (WITH_MORE).  After any other rejecting word
# it is a rejection: "skip only running autobuild" leaves autobuild
# out.  (With no verb after it, "skip only autobuild", it is one of
# the other words between the two, which are not seen.)
_REJECTING_WORD = re.compile(
    r"\b(?:skip|no|without|avoid|never)\b"
    r"|\bdon['\u2019]?t\b|\bdo\s+not\b")
_REJECTION = (
    r"(?:" + _REJECTING_WORD.pattern + r")\s+"
    r"(?:(?P<more>(?:just|only)\s+)?"
    r"(?:run(?:ning)?|us(?:e|ing)|do(?:ing)?|try(?:ing)?"
    r"|check(?:ing)?(?:\s+for)?|calculat(?:e|ing)|analyz(?:e|ing)"
    r"|comput(?:e|ing)|generat(?:e|ing)|perform(?:ing)?"
    r"|includ(?:e|ing)|attempt(?:ing)?)"
    r"\s+)?"
    r"(?:the\s+|a\s+|any\s+)?")
_REJECTED_BEFORE = re.compile(_REJECTION)
_DENIES = re.compile(r"never|don['\u2019]?t|do\s+not")
# One thing of a list of rejected things (up to three words), and
# such a list up to the place where its next thing is named:
# "do not run MR or " (autobuilding), "no phaser, " (autobuild or
# ligandfit).  "or" is never a word of a thing, so that a list can
# be divided in one way only (the time to read it then grows with
# its length, not with the number of ways).  A period stands only
# inside a word ("phenix.refine"): a list ends with its sentence.
_LISTED_WORD = r"(?!(?:or|nor)\b)[\w\-]+(?:\.[\w\-]+)*"
_LISTED = _LISTED_WORD + r"(?:\s+" + _LISTED_WORD + r"){0,2}"
_REJECTED_LIST_BEFORE = re.compile(
    _REJECTION
    + r"(?:" + _LISTED
    + r"\s*(?:,\s*(?:(?:or|nor)\s+)?|\s(?:or|nor)\s+)(?:the\s+)?)+")
# A list is taken for one only if "or" or "nor" joins it: right
# before the thing named, or after it ("no phaser, refine the model"
# is no list).  The word after "or" is asked for, so that "or" is
# not seen in a word cut off where the reading ends.
_OR_BEFORE = re.compile(r"\b(?:or|nor)\s+(?:the\s+)?$")
_OR_AFTER = re.compile(
    _LISTED + r"\s*(?:,\s*" + _LISTED + r"\s*)*,?\s*\b(?:or|nor)\s+\w")
# ... unless the rejecting word is itself denied: "do not skip
# xtriage"
_DENIED_BEFORE = re.compile(
    r"(?:\bdon['\u2019]?t|\bnot|\bnever)\s+$")
# "Without" rejects whatever stands before it.  A sentence that
# forbids coming to an end without what it names ("do not stop
# without running molprobity") asks for it, and is read as a
# rejection all the same (a stated limit): what must run before a
# run ends is not read here.
# How far back from the name a rejecting word is looked for, and
# how far after it the "or" of a list (characters; a list of
# rejected things is shorter)
_REJECTION_LOOK_BACK = 200
# "phenix." and what else stands before a name in its full form
# ("phenix.voyager." before "picard")
_FULL_NAME_BEFORE = re.compile(r"\bphenix\.(?:[\w\-]+\.)*$")


# What the words right before a name say of it (_reading_at)
REJECTED = "rejected"
WITH_MORE = "with more"


def _reading_at(advice_lower, position):
    """What the words right before what is named at this position
    of the lower-case text say of it: REJECTED ("do not run
    phaser"), WITH_MORE (asked for, and not as all there is to do:
    "do not just run phaser"; only after a word that denies, so
    "skip only running phaser" is REJECTED) or None (nothing, or a
    denied rejecting word: "do not skip xtriage").  A rejecting word
    reaches the name alone or as one of a list joined by "or"; the
    last one that reaches it decides.  A name in its full form
    ("phenix.autosol") is taken from where that form starts."""
    # Only the text right before the name (twice the look back, so
    # that a word at its start is seen whole) and right after it
    # is read: the time does not grow with the length of the text.
    first = max(0, position - 2 * _REJECTION_LOOK_BACK)
    before = advice_lower[first:position]
    full = _FULL_NAME_BEFORE.search(before)
    if full:
        position = first + full.start()
        before = before[:full.start()]
    words = list(_REJECTING_WORD.finditer(
        before, max(0, len(before) - _REJECTION_LOOK_BACK)))
    for word in reversed(words):
        start = word.start()
        found = _REJECTED_BEFORE.fullmatch(before, start)
        if not found:
            found = _REJECTED_LIST_BEFORE.fullmatch(before, start)
            if not found or not (
                    _OR_BEFORE.search(before)
                    or _OR_AFTER.match(
                        advice_lower, position,
                        position + _REJECTION_LOOK_BACK)):
                continue
        if _DENIED_BEFORE.search(before[:start]):
            return None
        if found.group("more") and _DENIES.fullmatch(word.group()):
            return WITH_MORE
        return REJECTED
    return None


def rejected_at(advice_lower, position):
    """Say whether what is named at this position of the lower-case
    text is rejected by the words right before it ("do not run
    phaser"): the text does not want it."""
    return _reading_at(advice_lower, position) == REJECTED


def not_the_task_at(advice_lower, position):
    """Say whether what is named at this position of the lower-case
    text is not what the text asks the agent to do and then stop:
    it is rejected, or asked for with more ("do not just run
    phaser")."""
    return _reading_at(advice_lower, position) is not None


def program_is_rejected(advice_lower, program, found_by=(),
                        read=rejected_at):
    """Say whether the lower-case text names this program and
    rejects it each time it names it.  It names it by one of its
    aliases or by its own name; where it names it by none of
    these, by one of found_by (regular expressions: what a reader
    of the text found the program by, such as "determine the
    symmetry" for map symmetry).  Every place where a name starts
    counts.  read: what is asked at each place (rejected_at)."""
    def places(names):
        return set(
            m.start() for name in names
            for m in re.finditer(
                "(?=(?:%s))" % name, advice_lower, re.IGNORECASE))
    mentions = places(tuple(_PROGRAM_ALIASES.get(program, ())) + (
        re.escape(program.lower()),)) or places(found_by)
    return bool(mentions) and all(
        read(advice_lower, position) for position in mentions)


def program_is_not_the_task(advice_lower, program, found_by=()):
    """Say whether the lower-case text names this program and, each
    time it names it, rejects it or asks for more than it ("do not
    just run phaser"): the program is then not the task and not
    where the agent stops.  The arguments are those of
    program_is_rejected."""
    return program_is_rejected(
        advice_lower, program, found_by, read=not_the_task_at)


# ================================================================
# A request to fit a ligand
# ================================================================

# What a text says of fitting a ligand (ligand_fit_in_advice): it
# asks for it (ASKED), it declines it (DECLINED), or it says nothing
# that can be acted on (None).  The plan generator and the directive
# extractor both go by this one reading: a plan has a ligand stage
# for a request, and a declined fit is put on the skip list, so that
# no stage is planned for it and the program is not offered.
#
# The two readings are not alike.  A request is read widely (a
# fitting word with a ligand word near it) and cautiously (any word
# that may decline it makes it no request).  A refusal takes a
# program away, so it is read narrowly: the whole sentence is of a
# closed form (_REFUSAL), from its first word to its last, or it has
# the core of a refusal with nothing after it but words of a second
# closed list (_HELD_CORE).  What is neither is no instruction, and
# the agent then does what it does with no advice.
#
# The text is read sentence by sentence.  A sentence ends at ".",
# ";", ":", "!" or "?" before a blank or the end, at the word "but",
# at an empty line and where the item of a list begins ("- ", "* ",
# "2. ", "2) " at the start of a line).  A single line break (a
# wrapped line) ends nothing.  The ligand words are those of
# plan_generator._LIGAND_PATTERN.
ASKED = "asked"
DECLINED = "declined"
LIGAND_FIT = "phenix.ligandfit"
_HOLDS_NAMES = (list, tuple, set, frozenset, dict, str)
_SENTENCE_END = re.compile(
    r"[.;:!?](?=\s|\Z)"
    r"|\bbut\b"
    r"|\n[ \t]*\n"
    r"|\n[ \t]*(?:[-*\u2022]|\d+[.)])[ \t]+",
    re.IGNORECASE)
# The names of ligands that are read as a ligand without the word
# "ligand" ("fit ATP", "do not fit NAD"): to refuse one of them
# declines the fit.  They are listed in knowledge/ligand_names.yaml;
# these five are used where that file cannot be read.
_LIGAND_NAMES_FILE = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "knowledge", "ligand_names.yaml")
_DEFAULT_LIGAND_NAMES = ("atp", "adp", "nad", "fad", "heme")
_A_LIGAND_NAME = re.compile(r"[a-z][a-z0-9]{2,7}\Z")


def ligand_names_read_alone(path=None):
    """The names of knowledge/ligand_names.yaml (or of the file at
    path), the longest first; _DEFAULT_LIGAND_NAMES if the file is
    not there, cannot be read or holds anything that is no name."""
    try:
        with open(path or _LIGAND_NAMES_FILE, "r", encoding="utf-8") as f:
            names = yaml.safe_load(f)["read_without_the_word_ligand"]
        if (not isinstance(names, list) or not names
                or not all(isinstance(name, str)
                           and _A_LIGAND_NAME.match(name) for name in names)):
            return _DEFAULT_LIGAND_NAMES
        return tuple(sorted(set(names), key=lambda name: (-len(name), name)))
    except Exception:
        return _DEFAULT_LIGAND_NAMES


LIGAND_NAMES_READ_ALONE = ligand_names_read_alone()
_NAMES_READ_ALONE = "|".join(LIGAND_NAMES_READ_ALONE)
_LIGAND_NOUN = (
    r"(?:ligand|" + _NAMES_READ_ALONE
    + r"|cofactor|inhibitor|substrate|drug|small.?molecule)")
# ... and in a plain refusal (_REFUSAL) also several of them: "do
# not fit any ligands"
_LIGAND_NOUNS = (
    r"(?:(?:ligand|cofactor|inhibitor|substrate|drug|small.?molecule)s?|"
    + _NAMES_READ_ALONE + r")")
# what a ligand word is followed by when it is not the ligand itself
# that is meant: one of these nouns ("add ligand restraints", "place
# waters in the ligand pockets", "the ligand-binding site"), "-bound"
# ("fit the ligand-bound model"; "the ligand bound to the protein" is
# the ligand) or the "'s" of a possessive ("add the ligand's
# restraints")
_NOT_THE_LIGAND = (
    r"(?!['\u2019]s\b"
    r"|-bound\b"
    r"|[ \-](?:restraints?|dictionar(?:y|ies)|librar(?:y|ies)|"
    r"geometr(?:y|ies)|parameters?|sites?|pockets?|binding)\b)")
# A request (_FIT_REQUEST).  A fitting word is a verb here: after
# "the", "a", "an", "its", "their", "our" or "your" it is a noun
# ("assess the fit of the ligand"), as "fit" is before "of" ("check
# the local fit of the ligand"), and "fitted", "placed", "added" and
# "docked" tell what was done.
_FIT_REQUEST = re.compile(
    # a fitting word, at most three words, a ligand word: "fit the
    # limonene ligand", "place ATP", "a plan that adds the ligand"
    r"(?<![\w\-])(?<!\bthe )(?<!\ba )(?<!\ban )(?<!\bits )(?<!\btheir )"
    r"(?<!\bour )(?<!\byour )"
    r"(?:fit(?! (?:of|to)\b)|fits|fitting|place|places|placing|add|adds|"
    r"adding|dock|docks|docking)"
    r"(?: [\w'\u2019][\w\-'\u2019]*){0,3}? " + _LIGAND_NOUN + r"\b"
    + _NOT_THE_LIGAND +
    # the fit named: "ligand fitting", "ligand-fit", "ligandfit",
    # also as the program ("phenix.ligandfit")
    r"|(?P<named>\bligand[ \-]?fit(?:ting)?\b)",
    re.IGNORECASE)
# A sentence asks if nothing declines its first request (_asks):
# - no word that declines (_DECLINES) before it in the sentence or
#   in it ("we haven't asked to fit the ligand", "fit no ligand",
#   "refine instead of fitting the ligand");
# - none after it up to the end of its phrase (_PHRASE_END: the
#   next comma, "and" or "then", or the end of the sentence:
#   "ligand fitting isn't needed", "ligand fitting rather than
#   refinement");
# - but where the request opens its sentence as an order ("fit",
#   "place", "add" or "dock" as the first word, or after the mark
#   of a list and "please", "then" and the like: _ORDER_OPENER),
#   the words that set something aside (_SETS_ASIDE) do not decline
#   it after it: there they set something else aside ("fit the
#   ligand without changing the protein", "fit ATP rather than
#   ADP").  Anywhere else such a word declines, as it always did:
#   in a sentence that begins otherwise ("fitting the ligand
#   without refinement is ruled out"), after a quote or a bracket
#   ('"fit the ligand without refinement" is ruled out'), and in a
#   question ("fit the ligand without refinement?").
# What a "not" belongs to is not worked out.
_NEGATING = (
    r"no|not|never|none|nothing|neither|nor|cannot|"
    # every word that ends in n't (don't, isn't, haven't), and the
    # same without the apostrophe (dont, isnt, havent)
    r"\w+n['\u2019]t|"
    r"(?:do|does|did|is|are|was|were|has|have|had|wo|would|should|could|"
    r"ca|must|need)nt|"
    r"skip\w*|avoid\w*|omit\w*|exclud\w*|ignor\w*|refrain\w*|"
    r"forgo\w*|forego\w*|refus\w*|disabl\w*|postpon\w*|defer\w*|"
    r"delay\w*|hold off|"
    r"cancel\w*|unnecessary|needless")
_SETS_ASIDE = r"without|instead of|rather than|except"
_DECLINES = re.compile(
    r"\b(?:" + _NEGATING + r"|" + _SETS_ASIDE + r")\b", re.IGNORECASE)
# (after an order "with no" sets aside as "without" does: "fit
# ligand_NAD.pdb with no waters")
_NEGATES = re.compile(
    r"(?<!\bwith )\b(?:" + _NEGATING + r")\b", re.IGNORECASE)
# Where the phrase of a request ends, if not with its sentence: what
# comes after is not about the request ("fit the ligand and do not
# run validation", "fit ATP, not ADP")
_PHRASE_END = re.compile(r",| and | then ", re.IGNORECASE)
# ... but "not just", "not only": more is asked for, nothing is
# declined ("do not just fit the ligand; refine too").  With a word
# of time after it ("not just yet", "not just now") it declines.
_NOT_JUST = re.compile(
    r"\b(?:not|(?:do|does|did)n['\u2019]t) (?:just|only|merely|simply)\b"
    r"(?! (?:yet|now|then|today|currently)\b)",
    re.IGNORECASE)
# The words a sentence may begin with before what it says.  Before
# them a refusal may have marks that are no words (a quote, a
# bracket, the "-" of a list, the "**" of an emphasis) and the
# number of an item ("2) "): the whole of it is of a closed form.
# An order may have the mark of a list or the number of an item
# only: what follows it is not read, and a quote or a bracket may
# open something that is spoken of, not ordered.
_OPENING_WORDS = (
    r"(?:(?:please|also|and|then|so|ok|okay|now|next|finally)[, ]+)*")
_OPENER = r"\W*(?:\d+[.)]\W*)?" + _OPENING_WORDS
_OPENS_WITH_AN_ORDER = re.compile(r"(?:fit|place|add|dock) ")
_ORDER_OPENER = re.compile(
    u"(?:(?:[-*\u2022]|\\d+[.)]) )?" + _OPENING_WORDS + r"\Z")

# A sentence plainly refuses the fit (_plainly_refuses) if the whole
# of it is of one of these forms (_REFUSAL), and nothing else:
#   do not | don't | never   [try [to] | attempt [to]]
#                            [refine, rebuild or]  the fit
#   do not | don't | never   run | do | perform | use
#                            [refinement, autobuilding or]  the fit
#   skip | omit | avoid | leave out   [refinement and]  the fit
#   no   [refinement or]  the fit
#   refine | rebuild | validate | continue | proceed | finish | stop
#       [the model]  without  the fit
# The fit is said plainly: a fitting word, "the", "a", "an" or "any"
# or none of them, a ligand word ("fit the ligand", "fitting ATP",
# with the plural of the nouns too: "fit any ligands", "the
# inhibitors");
# or the fit named ("ligand fitting", "ligandfit"), or the program
# by exactly its name ("phenix.ligandfit": no other way of writing
# the fit is a program's name after "phenix.").  After "skip"
# and its like and after "without" the fitting word ends in -ing:
# "skip refinement and fit the ligand" asks.  What else is not to
# be done is of a closed list too: the steps of a structure
# determination (_A_STEP: "refinement", "autobuilding", "the
# waters"), or, straight after "do not", what is done in them
# (_A_VERB: "refine", "rebuild").  No other word may stand there:
# it may turn the sentence round ("do not try to stop refinement
# or ligand fitting", "do not use less refinement or ligand
# fitting").  After "do not" and after "no" they are joined by "or"
# ("no waters and ligand fitting" may ask for the fit); after "skip"
# and its like by "and" ("skip refinement or ligand fitting" leaves
# a choice).
# The sentence may begin with "please", "then" and the like
# (_OPENER), and after the fit only marks that are no words may
# follow, and before them the stand-in of the name of the ligand's
# file (_file_stand_in): the readers of the advice replace the
# names of files before they call this module, and "do not fit
# ATP.pdb" comes here as "do not fit atp x.pdb".  The stand-in may
# have before it what the readers leave of a quote, a bracket or
# the letter of a drive ('do not fit "ATP.pdb"' comes here as 'do
# not fit atp "x.pdb"'; "C:x.pdb").  The letter is one of a to z
# of the text in small letters, as this module reads it, and no
# other character: where case is ignored a regular expression takes
# more for [a-z] (the long s, the dotless i).
# After the fit, or after the stand-in and the mark that closes its
# quote or bracket, one thing more may be said: where the fit is not
# to be made, if that is the density, the map or the model of the
# session (_WHERE: "do not fit ATP.pdb into the density", "do not
# run phenix.ligandfit on this model", "do not fit any ligands in
# the model").  That narrows nothing: there is no other density or
# model to fit the ligand to.  Every other place does ("in chain
# B", "into the pocket", "into that density", "with this model"),
# so does "in the protein", which may be one part of the model, and
# so does one map of several ("into the omit map", "into the
# difference density": a choice of map, with which the fit may still
# be made).
# Everything else is no plain refusal, whatever it means: a word
# before ("today, do not fit the ligand", "in chain B, ...", "if the
# density is poor, ..."), a word after ("... yet", "... or ADP",
# "... to chain B"), another verb ("do not stop refinement or
# ligand fitting", "do not skip ligand fitting").  Nor is a
# sentence that comes after a colon ("if the density is poor: do
# not fit the ligand", also with a blank line or the mark of a
# list after the colon), or one with a question mark in it or after
# it.  What is put off, narrowed, made to depend on something or
# said in another way is not ruled out.  (Not read: what "but"
# adds after a refusal.  "Skip ligand fitting, but only until
# refinement is done" refuses, as "do not fit the ligand, but
# refine" does.)
_FIT_VERB = r"(?:fit|place|add|dock)"
_FIT_ING = r"(?:fitting|placing|adding|docking)"
_THE = r"(?:(?:the|a|an|any) )?"
_FIT_OBJECT = r" " + _THE + _LIGAND_NOUNS + r"(?: ligands?)?"
_FIT_NAMED = _THE + r"(?:phenix\.ligandfit|ligand[ \-]?fit(?:ting)?)"
_FIT_DONE = (r"(?:" + _FIT_ING + _FIT_OBJECT + r"|" + _FIT_NAMED + r")")
_FIT_SAID = (r"(?:" + _FIT_VERB + _FIT_OBJECT + r"|" + _FIT_DONE + r")")
_A_STEP = _THE + (
    r"(?:refinement|refining|rebuilding|autobuilding|autobuild|"
    r"model[ \-]building|building|molecular replacement|mr|phaser|"
    r"phasing|autosol|xtriage|validation|validating|molprobity|"
    r"polder|density modification|sharpening|water picking|waters)")
_A_VERB = r"(?:refine|rebuild|autobuild|validate)"


def _others(thing, joined_by):
    """Other things that are not to be done, before the fit: none,
    or "A or ", "A, B or ", and so on."""
    return (r"(?:(?:" + thing + r", )*" + thing
            + r",? (?:" + joined_by + r") )?")


_REFUSAL = re.compile(
    _OPENER + r"(?:"
    r"(?:do not|don['\u2019]?t|never) (?:"
    r"(?:run|do|perform|use) " + _others(_A_STEP, "or|nor") + _FIT_SAID
    + r"|(?:(?:try|attempt)(?: to)? )?"
    + _others(_A_VERB, "or|nor") + _FIT_SAID
    + r")"
    r"|(?:skip|omit|avoid|leave out) "
    + _others(_A_STEP, "and") + _FIT_DONE
    + r"|no " + _others(_A_STEP, "or|nor") + _FIT_DONE
    + r"|(?:(?:just|only) )?"
    r"(?:refine|rebuild|validate|continue|proceed|finish|stop)"
    r"(?: (?:the|this|my) (?:model|structure|protein))?"
    r" without " + _FIT_DONE
    + r")(?P<after>.*)\Z",
    re.DOTALL)
_WHERE = (
    r"(?: (?:in|into|to|on|for) (?:(?:the|this|my|our) )?"
    r"(?:(?:electron )?density(?: map)?|map"
    r"|model|structure))?")
_AFTER_THE_FIT = _WHERE + r"\W*\Z"
_A_WORD = re.compile(r"\w")
_STAND_IN = []


def _file_stand_in():
    """The pattern of what may follow the fit in a plain refusal:
    nothing, or the stand-in that raw_advice_scanner puts for the
    name of a file (x and an extension of its list, as
    raw_advice_scanner._stand_in makes it), with one opening quote
    or bracket or the letter of a drive before it, or none, and one
    closing quote or bracket after it, or none; then where the fit
    is not to be made (_WHERE), or nothing."""
    if not _STAND_IN:
        pattern = _AFTER_THE_FIT
        try:
            try:
                from libtbx.langchain.agent import raw_advice_scanner as s
            except ImportError:
                from agent import raw_advice_scanner as s
            packed = "|".join(re.escape(e) for e in s._PACKED_EXTENSIONS)
            plain = "|".join(
                re.escape(e) for e in s._FILE_EXTENSIONS
                if e not in s._PACKED_EXTENSIONS)
            pattern = (
                u"(?: [\"'`(\\[\u201c\u2018]?(?:(?-i:[a-z]):)?"
                + re.escape(s.FILE_NAME_STAND_IN)
                + r"\.(?:(?:" + plain + r")\.(?:" + packed + r")|"
                + plain + r"|" + packed + r")"
                + u"[\"'`)\\]\u201d\u2019]?)?" + _AFTER_THE_FIT)
        except Exception:
            pass
        _STAND_IN.append(re.compile(pattern, re.IGNORECASE))
    return _STAND_IN[0]


def _sentences(text):
    """The sentences of the text that have a word in them, each
    with all that stands between it and the sentence before, and
    between it and the next: the ends of sentences (_SENTENCE_END)
    as they are written, one after the other ("" where there is
    none).  A blank line or the mark of a list after a colon does
    not hide the colon."""
    sentences, between, start = [], [""], 0
    pieces = [(end.start(), end.end(), end.group(0).strip())
              for end in _SENTENCE_END.finditer(text)]
    for stop, next_start, written in pieces + [(len(text), 0, "")]:
        if _A_WORD.search(text, start, stop):
            sentences.append(text[start:stop])
            between.append("")
        between[-1] += written
        start = next_start
    for at, sentence in enumerate(sentences):
        yield between[at], sentence, between[at + 1]


def _asks(sentence, request, a_question=False):
    """True if nothing declines the request (the first of its
    sentence): see _NEGATING, above."""
    if _DECLINES.search(sentence, 0, request.end()):
        return False
    phrase_end = _PHRASE_END.search(sentence, request.end())
    end = phrase_end.start() if phrase_end else len(sentence)
    an_order = (not a_question
                and _OPENS_WITH_AN_ORDER.match(request.group(0))
                and _ORDER_OPENER.match(sentence[:request.start()]))
    after = _NEGATES if an_order else _DECLINES
    return not after.search(sentence, request.end(), end)


def _plainly_refuses(sentence):
    """True if the sentence is a plain refusal of the fit: see
    _REFUSAL, above."""
    refusal = _REFUSAL.match(sentence)
    return bool(refusal
                and _file_stand_in().match(refusal.group("after")))


# ----------------------------------------------------------------
# One reading of the ligand request (ligand_request)
# ----------------------------------------------------------------
#
# The text is read once, sentence by sentence, and everything that
# is said of fitting a ligand comes from that one reading: whether
# the fit is asked for or declined (the decision, see above), which
# ligand is to be fitted (a file or a residue code), and which
# ligands are declined.  The plan generator, the directive extractor
# and the BUILD step go by it, so that they cannot differ on what is
# refused: a sentence has one reading, a ligand that it names has the
# reading of its sentence, and where the fit is declined no ligand is
# named.
#
# A sentence
#   - REFUSES: a plain refusal (_REFUSAL).  What it names is declined;
#   - ASKS: its first request is not declined (_asks), or the whole
#     of it is of one of three closed forms that ask in words that
#     decline:
#       do not fit X, fit | add | use | place | dock Y [instead]
#           (a plain refusal, a comma, what is fitted in its place:
#           Y is asked for and X is declined; with anything after Y,
#           or with Y the same as X, the sentence is unclear)
#       do not | don't | never   skip | omit | avoid | leave out
#           [fitting]  X          (X is asked for; X is ATP, ADP,
#           NAD, FAD or heme, or a residue code before "ligand")
#       do nothing  except | other than  [to]  fit X
#   - is HELD: no plain refusal, but with the core of one (_HELD_CORE):
#     the fit is declined;
#   - is UNCLEAR: it has a request that is none of these;
#   - says NOTHING of the fit: it has no request.
#
# The ligand that is to be fitted is named at a place (_PLACES, in
# this order of the patterns, each over the whole text): "ligand is
# ATP", "ligand code ATP", "fit [the] [ligand] ATP", "ATP ligand",
# "ATP into".  At the first three what is named may be a file, also
# in quotes or brackets or given by its path.  A place counts
#   - in a sentence that asks or says nothing of the fit, and in no
#     other;
#   - if no word that declines stands before it in its phrase (from
#     the last comma, "and" or "then"): "fit ATP, do not fit ADP"
#     names ATP, "the ligand is not ADP, the ligand is ATP" too;
#   - after "add" only where "add" begins the request of its
#     sentence ("add ATP"; "fit the ligand and add TLS groups" names
#     no TLS).
# A residue code is three characters, and no word of
# _NOT_A_LIGAND_CODE.
#
# The names of files are replaced by stand-ins before the text is
# read (raw_advice_scanner.without_file_names), so the reading is the
# same for a text with its names and with their stand-ins; the names
# are kept, in their order, and a place or a refusal with a stand-in
# gets its name back.
_REFUSES, _ASKS, _UNCLEAR, _NOTHING = "refuses", "asks", "unclear", "nothing"
_HELD = "held"
_SPECIFIC_LIGAND = r"(?:" + _NAMES_READ_ALONE + r")"
_SPECIFIC_LIGANDS = re.compile(r"\b" + _SPECIFIC_LIGAND + r"\b")
_A_CODE = r"[a-z][a-z0-9]{2}"
_NOT_A_LIGAND_CODE = frozenset((
    "the", "and", "for", "fit", "run", "use", "add", "all", "not", "but",
    "has", "are", "was", "can", "may", "set", "pdb", "mtz", "cif", "map",
    "log", "seq", "yes",
    # (a word of time after the ligand: "do not fit the ligand yet")
    "yet", "now"))
# ("add one ATP", "add two waters": how many, and no code)
_NO_CODE_AFTER_ADD = frozenset((
    "one", "two", "six", "ten", "few", "new", "our", "ncs", "tls"))
# ("fit any ligands": no code, but a file whose name begins with it
# is still a file: "fit any/ATP.pdb")
_NO_CODE_BUT_MAY_BEGIN_A_FILE = frozenset(("any",))
_CODE_OR_FILE = (
    u"(?:(?P<code>" + _A_CODE + u")\\b|[\"'`(\\[\u201c\u2018]?(?=\\S))")
_PLACES = tuple(re.compile(_p) for _p in (
    u"\\bligand\\s+(?:is|to\\s+be\\s+fit\\s+is|code|type|=)\\s*[:\\s]*"
    + _CODE_OR_FILE,
    u"\\bligand[_\\s]*(?:type|code|=)\\s*" + _CODE_OR_FILE,
    u"\\b(?P<verb>(?:re-?)?fit|place|dock|add)\\s+(?:the\\s+)?"
    u"(?:ligand\\s+)?" + _CODE_OR_FILE,
    r"\b(?P<code>" + _A_CODE + r")\s+(?:ligand|into)",
))
# (the number of the pattern with the fitting word: "fit GDP.pdb")
_PLACE_AFTER_A_FIT_WORD = 2
# What the name of a file ends at: the end of the text, a blank, a
# quote, a bracket, a mark of a sentence or of an emphasis, and dots
# before one of these ("fit ATP.pdb.").  Anything else goes on with
# the name ("ATP.pdb_old", "ATP.pdb.-backup"), and that name is not
# the file's.
_NAME_ENDS = re.compile(
    u"\\.*(?:\\Z|[\\s\"'`*,;:!?|<>()\\[\\]{}\u201c\u201d\u2018\u2019])")
_OPENING_MARKS = (u"\"", u"'", u"`", u"(", u"[", u"\u201c", u"\u2018")
_A_DRIVE = re.compile(r"[a-z]:")
# What may be the name of a file that the scanner does not know by
# its extension ("fit ATP.sdf"): what stands at a place up to a
# blank, a quote, a bracket or a mark of a sentence, with a dot or a
# "/" in it
_WRITTEN = re.compile(
    u"[^\\s\"'`*,;:!?|<>()\\[\\]{}\u201c\u201d\u2018\u2019]+")
_LEADING_CODE = re.compile(r"(" + _A_CODE + r")\b", re.IGNORECASE)
_LAST_WORD = re.compile(r"\w+\Z")
# (no word that the scanner leaves before a stand-in is longer)
_LONGEST_WORD = 64
_A_WORD_AND_A_BLANK = re.compile(r"(\w+) ")
_NAMING_COLON = re.compile(
    r"\b(ligand[\s_]+(?:code|type)|ligand\s+(?:to\s+be\s+fit\s+)?is"
    r"|ligand\s*=)"
    r"\s*:(?=\s|\Z)")
_A_BLANK_AND_A_WORD = re.compile(r" (\w{4,})(?= )")
# How a closed form names a ligand after a word of fitting or
# using: [the] [ligand [code[:]]] and a residue code, [ligand]; or no
# code (then a file follows).  Three characters are a residue code
# after "fit", "place" and "dock"; after "add" and "use" only where
# "ligand" says so or the code is ATP, ADP, NAD, FAD ("do not use
# NCS" and "do not fit ADP, use NCS" say nothing of a ligand NCS).
_NAMES_A_LIGAND = (
    r"(?P<verb>fit|place|dock|add|use)(?: (?:the|a|an|any)\b)?"
    r"(?P<ligand> ligand(?: (?:code|type))?\b:?)?"
    r"(?: (?P<code>" + _A_CODE + r")\b(?P<ligand_too> ligand\b)?)?")


def _code_of(found):
    """(the residue code that a match of _NAMES_A_LIGAND names, or
    None; True if it names three characters that are no residue code
    there)."""
    code = found.group("code")
    if code is None:
        return None, False
    if (code in _NOT_A_LIGAND_CODE
            or code in _NO_CODE_BUT_MAY_BEGIN_A_FILE):
        return None, True
    if (found.group("verb") in ("add", "use")
            and not found.group("ligand")
            and not found.group("ligand_too")
            and not _SPECIFIC_LIGANDS.match(code + " ")):
        return None, True
    return code, False


# A plain refusal of a ligand that is named by its code only, or by
# a file whose name has no word for a ligand ("do not fit GDP", "do
# not fit ligand code ADP", "skip the GDP ligand", "do not fit
# GDP.pdb"): the code or the file is declined; of the fit as a whole
# the sentence says what it said before there was this form.
_REFUSAL_OF_A_CODE = re.compile(
    _OPENER + r"(?:"
    r"(?:do not|don['\u2019]?t|never) (?:(?:try|attempt)(?: to)? )?"
    + _NAMES_A_LIGAND +
    r"|(?:skip|omit|avoid|leave out) (?:" + _FIT_ING + r" )?" + _THE
    + r"(?P<skipped>" + _A_CODE + r") ligand\b"
    r")(?P<after>.*)\Z",
    re.DOTALL)
_BEGINS_WITH_A_STAND_IN = re.compile(
    u" (?:[\"'`(\\[\u201c\u2018])?(?:[a-z]:)?x\\.")
_REFUSED_REFUSAL = re.compile(
    _OPENER + r"(?:do not|don['\u2019]?t|never) "
    r"(?:skip|omit|avoid|leave out) (?:" + _FIT_ING + r" )?"
    r"(?:(?:the|a|an) )?"
    r"(?P<specific>" + _SPECIFIC_LIGAND + r")\b(?: ligand\b)?"
    r"(?P<after>.*)\Z",
    re.DOTALL)
_NOTHING_EXCEPT = re.compile(
    _OPENER + r"do nothing (?:except|other than) (?:to )?"
    + _FIT_VERB + _FIT_OBJECT + r"(?P<after>.*)\Z",
    re.DOTALL)
_IN_ITS_PLACE = re.compile(
    r"(?:(?:instead|rather|then|please),? )*"
    + _NAMES_A_LIGAND + r"(?P<after>.*)\Z",
    re.DOTALL)
_INSTEAD_AT_THE_END = re.compile(r",? instead(?=\W*\Z)")


class _File(object):
    """The name of a file as it is written in the text, and the word
    for a ligand that the scanner left before its stand-in (None if
    it left none).  Without a name (written is None) it is some
    file: the stand-in as the decision reads it."""

    def __init__(self, written=None, word=None):
        self.written = written
        self.word = word.lower() if word else None

    def owns(self, word):
        """True if the word before the stand-in is the file's and no
        residue code of its own: the one the scanner left, or, of a
        file without a name, any word (the scanner may have left
        it)."""
        return self.written is None or self.word == word


# (the name of a file without a name)
_SOME_FILE = ""


class _ReadInLowerCase(str):
    """The name of a file that was read from the text in lower case
    (the scanner does not know it as the name of a file)."""


def _stand_ins_and_names(advice):
    """(the text with a stand-in for the name of each file, the
    names: a _File each, in their order).  The names are None if
    they cannot be told (then no file is known by its name)."""
    try:
        try:
            from libtbx.langchain.agent import raw_advice_scanner as s
        except ImportError:
            from agent import raw_advice_scanner as s
        places = (set() if s._MARK in advice
                  else s._places_after_a_fitting_word(advice))
        names = []
        for found in s._FILE_NAME_WITH_FOLDERS.finditer(advice):
            # (the letter of a drive is no part of what the scanner
            # finds: C:\\ligands\\ATP.pdb)
            start = found.start()
            drive = advice[start - 2:start] if (
                start >= 2 and s._DRIVE.match(advice, start - 2, start)
                and not advice[start - 3:start - 2].isalnum()) else ""
            names.append(_File(
                drive + found.group(0),
                s._fitted_ligand_word(found, places) if places else None))
        return s.without_file_names(advice), names, s
    except Exception:
        return advice, None, None


class _Sentence(object):
    """One sentence as it is read: its text (lower case, single
    blanks, without "not just"), how it reads, and the names of the
    files that its stand-ins stand for (by where a stand-in begins)."""

    def __init__(self, text, files):
        self.text = text
        self.files = files
        # where the stand-in that begins at a place ends
        self.ends = {}
        self.kind = _NOTHING
        self.request = None
        # the part of an asking sentence of a closed form in which
        # its ligand is named, whatever declines before it
        self.asked_in = None
        self.asked_for = None
        self.a_question = False
        self.closed = True
        self.declined_codes = []
        self.declined_names = []
        # (the declined codes, and the words before declined files)
        self.declined_words = []
        self._seen = set()
        self._where_files = None

    def file_at(self, at):
        """(the _File whose stand-in begins at at, with an opening
        quote or bracket or the letter of a drive before it or
        none; whether there was such a mark), or (None, False)."""
        marked = False
        if self.text.startswith(_OPENING_MARKS, at):
            at, marked = at + 1, True
        if _A_DRIVE.match(self.text, at) and (at + 2) in self.files:
            at, marked = at + 2, True
        named = self.files.get(at)
        if named is None or not _NAME_ENDS.match(
                self.text, self.ends.get(at, len(self.text))):
            return None, False
        return named, marked

    def longer_name_at(self, at):
        """Where the name of a file goes on after what the scanner
        takes for one ("ATP.pdb.bak", "ATP.pdb_old": no stand-in is
        read there, see file_at): the whole of it as written, the
        part after the stand-in in lower case.  None if no such name
        begins at at, or the names are not known."""
        if self.text.startswith(_OPENING_MARKS, at):
            at += 1
        if _A_DRIVE.match(self.text, at) and (at + 2) in self.files:
            at += 2
        named = self.files.get(at)
        if named is None or not named.written or _NAME_ENDS.match(
                self.text, self.ends[at]):
            return None
        rest = _WRITTEN.match(self.text, self.ends[at])
        return _ReadInLowerCase(
            named.written + (rest.group(0).rstrip(".") if rest else ""))

    def decline_what_it_names(self, start=0, end=None):
        """Everything that is named between start and end is
        declined: ATP, ADP, NAD, FAD and heme, the codes at the
        places of _PLACES and after a word of fitting or using, and
        the files.  (The word that the scanner left before the
        stand-in of a file is the file's, and no code.)"""
        end = len(self.text) if end is None else end
        if self._where_files is None:
            self._where_files = sorted(self.files)
        of_a_file = set()
        first = bisect.bisect_left(self._where_files, start)
        last = bisect.bisect_left(self._where_files, end)
        for number in range(first, last):
            at = self._where_files[number]
            named = self.files[at]
            if named.written and ("name", named.written) not in self._seen:
                self._seen.add(("name", named.written))
                self.declined_names.append(named.written)
            # (the word before the stand-in, its opening mark and
            # the letter of its drive)
            stop = at - 2 if (
                at >= 2 and _A_DRIVE.match(self.text, at - 2)) else at
            window = max(0, stop - _LONGEST_WORD)
            before = self.text[window:stop].rstrip(
                u"\"'`([\u201c\u2018 ")
            word = _LAST_WORD.search(before)
            if word and named.owns(word.group(0)):
                of_a_file.add(window + word.start())
        codes = [(found.start(), found.group(0))
                 for found in _SPECIFIC_LIGANDS.finditer(
                     self.text, start, end)]
        for pattern in _PLACES:
            for found in pattern.finditer(self.text, start, end):
                if found.group("code"):
                    codes.append((found.start("code"), found.group("code")))
        refusal = _REFUSAL_OF_A_CODE.match(self.text, start, end)
        if refusal and _refused_code(refusal)[0]:
            name = "skipped" if refusal.group("skipped") else "code"
            codes.append((refusal.start(name), refusal.group(name)))
        for at, code in sorted(codes):
            if (code in _NOT_A_LIGAND_CODE
                    or code in _NO_CODE_BUT_MAY_BEGIN_A_FILE):
                continue
            code = code.upper()
            if ("word", code) not in self._seen:
                self._seen.add(("word", code))
                self.declined_words.append(code)
            if at not in of_a_file and ("code", code) not in self._seen:
                self._seen.add(("code", code))
                self.declined_codes.append(code)


def _refused_code(refusal):
    """(the residue code that a match of _REFUSAL_OF_A_CODE declines,
    or None; True if the match is no refusal of a ligand)."""
    if refusal.group("skipped"):
        code = refusal.group("skipped")
        if (code in _NOT_A_LIGAND_CODE
                or code in _NO_CODE_BUT_MAY_BEGIN_A_FILE):
            return None, True
        return code, False
    return _code_of(refusal)


def _refuses_a_code(text):
    """True if the text is a plain refusal of a ligand named by its
    code or by a file: see _REFUSAL_OF_A_CODE."""
    refusal = _REFUSAL_OF_A_CODE.match(text)
    if not refusal:
        return False
    code, no_ligand = _refused_code(refusal)
    after = refusal.group("after")
    if no_ligand or (
            code is None and not _BEGINS_WITH_A_STAND_IN.match(after)):
        return False
    return bool(_file_stand_in().match(after))


def _asks_in_words_that_decline(sentence, closed):
    """For a sentence of one of the three closed forms that ask in
    words that decline (see above): (where what it declines ends,
    what it asks for: None if that is at a place of _PLACES, else
    a list of what _named gives for it: a place, or None for a file
    that names nothing; True if it asks: one ligand in the place of
    another with no word for a ligand asks for no fit, and only
    names them).  None for any other sentence.  Whether a
    sentence is of such a form does not depend on the names of the
    files.  closed: the sentence may be a
    plain refusal (no colon before it)."""
    text = sentence.text
    found = _NOTHING_EXCEPT.match(text)
    if found and _file_stand_in().match(found.group("after")):
        return 0, None, True
    found = _REFUSED_REFUSAL.match(text)
    if found and _file_stand_in().match(found.group("after")):
        # ("heme" is a ligand and no residue code)
        code = found.group("specific")
        code = code if len(code) == 3 else None
        named, marked = sentence.file_at(found.start("after") + 1)
        if named is not None and not named.owns(found.group("specific")):
            named = None
        return 0, [_named(code, named, marked)], True
    comma = text.find(", ")
    if not closed or comma < 0:
        return None
    head = text[:comma]
    if not (_plainly_refuses(head) or _refuses_a_code(head)):
        return None
    tail = _INSTEAD_AT_THE_END.sub("", text[comma + 2:])
    found = _IN_ITS_PLACE.match(tail)
    if not found:
        return None
    code, no_ligand = _code_of(found)
    after, at = found.group("after"), comma + 2 + found.start("after")
    # (a longer word that the scanner left for its file: "fit
    # inhibitor.pdb")
    word = None if found.group("code") else _A_BLANK_AND_A_WORD.match(after)
    if word:
        after, at = after[word.end():], at + word.end()
    if not _file_stand_in().match(after):
        return None
    named, marked = sentence.file_at(at + 1)
    if no_ligand or (not code and named is None) or (
            word and not named.owns(word.group(1))):
        return None
    if code and named is not None and not named.owns(code):
        # (a code and the file of another ligand: the code)
        named = None
    # the same ligand declined and asked for (by its code, or by
    # the word before a file): unclear
    declined = _Sentence(head, dict(
        (at, f) for at, f in sentence.files.items() if at < comma))
    declined.decline_what_it_names()
    same = bool(code and code.upper() in declined.declined_words) or (
        named is not None and named.written is not None
        and (bool(set(w.lower() for w in declined.declined_words)
                  & set(_words_of_the_name(named.written)))
             or any(f.written is not None
                    and f.written.lower() == named.written.lower()
                    for f in declined.files.values())))
    if same:
        return None
    if sentence.request is None:
        # no word for a ligand: nothing is asked for; what is
        # declined is, and what is put in its place is named
        return comma, [_named(code, named, marked)], False
    return comma, [_named(code, named, marked)], True


def _named(code, named, marked, text=None, at=None):
    """(the residue code or None, the name of a file as written or
    None) for a place with this code, and with this _File at it
    (marked: after a quote, a bracket or the letter of a drive), or
    None if the place names nothing.  Of a file that is not known
    as a ligand file the first three characters of its name are the
    code, as they were before there were stand-ins ("fit GDP.pdb"),
    but not of a name in quotes or with folders before it from the
    root.  Without a _File, what is written at at in text may be the
    name of a file that the scanner does not know."""
    if named is not None and named.written is None:
        return None, _SOME_FILE
    if named is not None:
        leading = _LEADING_CODE.match(named.written)
        code = leading.group(1).lower() if (
            leading and not marked) else None
        written = named.written or None
    else:
        written = _WRITTEN.match(text, at) if text is not None else None
        written = written.group(0).rstrip(".") if written else ""
        written = _ReadInLowerCase(written) if (
            "." in written or "/" in written) else None
    if code in _NOT_A_LIGAND_CODE:
        return None
    if code in _NO_CODE_BUT_MAY_BEGIN_A_FILE:
        code = None
    if not code and not written:
        return None
    return (code.upper() if code else None), written


def _places_of(sentence):
    """The places of a sentence at which the ligand to fit is named:
    (the number of the pattern, where, the residue code or None, the
    name of a file as written or None) each.  See _PLACES, above."""
    text = sentence.text
    # (a sentence that is unclear only by a word that sets something
    # aside still names its ligand, in a phrase without such a word:
    # "Refine the protein without NCS, then fit ATP."; not in a
    # question, and not where a word negates: "Do not fit NAD, fit
    # NAD.")
    unclear = (sentence.kind == _UNCLEAR
               and not getattr(sentence, "a_question", False)
               and not _NEGATES.search(text))
    if sentence.kind not in (_ASKS, _NOTHING) and not unclear:
        return
    if sentence.asked_for is not None:
        # a closed form names its ligand itself
        for place in sentence.asked_for:
            if place:
                yield (2, 0) + place
        return
    first = sentence.request.start() if (
        sentence.kind == _ASKS and sentence.request is not None) else None
    # where the phrases begin, and where the words that decline are
    phrases = [0] + [end.end() for end in _PHRASE_END.finditer(text)]
    declining = [found.start() for found in _DECLINES.finditer(text)]
    for number, pattern in enumerate(_PLACES):
        for found in pattern.finditer(text):
            code = found.group("code")
            if found.groupdict().get("verb") == "add" and (
                    found.start() != first or code in _NO_CODE_AFTER_ADD):
                continue
            at = found.start("code") if code else found.end()
            if sentence.asked_in is None:
                phrase = phrases[
                    bisect.bisect_right(phrases, found.start()) - 1]
                word = bisect.bisect_left(declining, phrase)
                if word < len(declining) and declining[word] < at:
                    continue
                if unclear:
                    # (the first request of the sentence is in this
                    # phrase: what is set aside is not a fit)
                    if (sentence.request is None
                            or sentence.request.start() < phrase):
                        continue
                    following = bisect.bisect_right(phrases, found.start())
                    end = (phrases[following] if following < len(phrases)
                           else len(text))
                    if word < len(declining) and declining[word] < end:
                        continue
            elif not (sentence.asked_in[0] <= found.start()
                      < sentence.asked_in[1]):
                continue
            if code in _NOT_A_LIGAND_CODE:
                continue
            # a file: its stand-in at the place, or after the word
            # that the scanner left for it
            if code:
                named, marked = sentence.file_at(found.end("code") + 1)
                if named is not None and not named.owns(code):
                    named, marked = None, False
            else:
                named, marked = sentence.file_at(at)
                marked = marked or text[at - 1:at] in _OPENING_MARKS
                word = _A_WORD_AND_A_BLANK.match(text, at)
                if named is None and word:
                    # (a longer word that the scanner left for its
                    # file: "fit inhibitor.pdb")
                    named, marked = sentence.file_at(word.end())
                    if named is not None and not named.owns(word.group(1)):
                        named, marked = None, False
            place = _named(code, named, marked, text, at)
            if named is None:
                # (the code as before, and the file if it is one of
                # the session)
                longer = sentence.longer_name_at(
                    found.end("code") + 1 if code else at)
                if longer:
                    place = (place[0] if place else None, longer)
            if place:
                yield (number, found.start()) + place


# A refusal that is not of the closed form (_REFUSAL) holds the fit
# (_HELD: the decision is DECLINED) where it is of this second closed
# form, from the start of the sentence to its end: the number of a
# list and words like "please" or nothing; "do not", "don't" or
# "never"; at once, or after one phrase for stress between commas
# (_FOR_STRESS), a fitting word and the ligand; then nothing, or
# words that close it (_HELD_CLOSES): "Do not, under any
# circumstances, fit ATP.", "Please do not fit ATP at all.", "Never,
# ever, place ATP.", "Do not fit ATP or ADP.", "Do not fit the
# ligand in this exercise."  What the sentence names is declined too
# (not with "and": "do not fit ATP and ADP" may refuse the two
# together).  A sentence before or after "but" is a part of another
# and is not held ("For the initial refinement, optimize the protein
# but do not fit ATP at all.", "Never, ever, place ATP, but only
# until the protein is refined.").
# With anything else the sentence reads as it did without this form.
# Not held, among others: a refusal under a condition or for a place
# ("If the density is poor, do not fit the ligand.", "Do not fit the
# ligand in chain B."), what is put off (_PUT_OFF), how the fit is to
# be made, other words before the refusal ("Validate the model, do
# not place ATP."), a sentence that goes on to another fit, a
# question, and a residue code that is none of
# LIGAND_NAMES_READ_ALONE ("do not fit the GDP ligand", "do not fit
# HEM"): that code is declined, and the fit only where no ligand
# file of the session is left (the plan generator).
_THIS_RUN = r"(?:in|for) this (?:run|exercise|tutorial|session|job|example)"
_FOR_STRESS = (
    r"(?:ever|please|under (?:any|no) circumstances?(?: whatsoever)?"
    r"(?: " + _THIS_RUN + r")?|at any (?:time|point|stage)|in any case"
    r"|for any reason|" + _THIS_RUN + r")")
_FILLER = r"(?:(?:please|and|so|then|but|also|therefore) )*"
_HELD_CORE = re.compile(
    r"\A\W*(?:[0-9]{1,2}\W+)?" + _FILLER
    + r"(?:do not|don['\u2019]?t|never)(?:, ?" + _FOR_STRESS + r",)? "
    + _FIT_VERB + r" " + _THE
    + r"(?:ligand (?:(?:code|type):? )?" + _SPECIFIC_LIGAND + r"\b"
    r"|" + _LIGAND_NOUNS + r"\b)")
_PUT_OFF = re.compile(
    r"\b(?:yet|now|first|today|later|initially|initial|starting|until"
    r"|before|after"
    r"|during|while|when|whenever|once|still|currently|temporarily"
    r"|(?:begin|start) with|for the (?:time being|moment|present)"
    r"|at (?:this|the) (?:stage|point|time|moment)|at present|so far)\b")
_A_CODE_AFTER_LIGAND = re.compile(
    r"(?<=\bligand)(?: (?:code|type):?)? (" + _A_CODE + r")\b")
# After the core: words that close the sentence, with more ligands
# that are refused ("... ATP or ADP at all, please.")
_HELD_CLOSES = re.compile(
    r"(?: ligands?)?(?:,? (?:or|nor|and) " + _THE + _LIGAND_NOUNS + r")*"
    r"(?:,? (?:at all|please|ever|either|any ?more|" + _THIS_RUN + r"))*"
    r"\W*\Z")
_HOLDS, _HOLDS_AND_NAMES = "holds", "holds and names"


def _is_held(text):
    """How the text of a sentence holds the fit (see _HELD_CORE):
    _HOLDS_AND_NAMES (what it names is declined too), _HOLDS, or
    None if it does not."""
    core = _HELD_CORE.match(text)
    if not core or _PUT_OFF.search(text):
        return None
    code = _A_CODE_AFTER_LIGAND.match(text, core.end())
    if (code and code.group(1) not in _NOT_A_LIGAND_CODE
            and code.group(1) not in _NO_CODE_BUT_MAY_BEGIN_A_FILE):
        return None
    if not _HELD_CLOSES.match(text, core.end()):
        return None
    return _HOLDS if " and " in text[core.end():] else _HOLDS_AND_NAMES


_AND_A_LIGAND = re.compile(
    r"(?:,? and|,? or|,) " + _THE + r"(?:" + _LIGAND_NOUNS
    + r"|(?!(?:fit|add|use|run|and|the|but|try|not)\b)[a-z0-9]{3})\b"
    r"(?! (?:the|a|an|it|them|this|that)\b)")
# Words that say the ligands of a refusal are refused as a set
_AS_A_SET = re.compile(
    r"\b(?:together|both|jointly|simultaneously|combined"
    r"|at once|at the same time|in combination)\b")


def _read(this):
    """Read a sentence: how it reads, and what it declines."""
    this.declined_codes, this.declined_names = [], []
    this.declined_words = []
    this._seen, this._where_files = set(), None
    this.asked_in = this.asked_for = None
    if this.closed and _plainly_refuses(this.text):
        this.kind = _REFUSES
        this.decline_what_it_names()
        return
    form = None if this.a_question else (
        _asks_in_words_that_decline(this, this.closed))
    if form:
        this.kind = _ASKS if form[2] else _NOTHING
        this.asked_in = (form[0], len(this.text))
        this.asked_for = form[1]
        this.decline_what_it_names(0, form[0])
    elif this.request is None:
        this.kind = _NOTHING
    elif _asks(this.text, this.request, this.a_question):
        this.kind = _ASKS
    elif (not this.a_question and not getattr(this, "after_but", False)
          and _is_held(this.text)):
        this.kind = _HELD
        if _is_held(this.text) == _HOLDS_AND_NAMES:
            this.decline_what_it_names()
        return
    else:
        this.kind = _UNCLEAR
    if this.closed and not form and _refuses_a_code(this.text):
        this.decline_what_it_names()
    elif this.closed and not form and this.kind in (_ASKS, _NOTHING):
        # a plain refusal after a comma, "and" or "then" declines
        # what it names ("fit the ligand, do not fit NAD.pdb")
        ends = list(_PHRASE_END.finditer(this.text))
        for found, following in zip(ends, ends[1:] + [None]):
            start = found.end()
            while this.text.startswith(" ", start):
                start += 1
            end = following.start() if following else len(this.text)
            clause = this.text[start:end]
            if (following and _AND_A_LIGAND.match(this.text, end)
                    or _AS_A_SET.search(this.text, start)):
                # ("do not fit ATP and ADP together", "do not fit
                # ATP, ADP or NAD together": the ligands together)
                continue
            if _plainly_refuses(clause) or _refuses_a_code(clause):
                this.decline_what_it_names(start, end)


def _read_sentences(advice):
    """The sentences of the text, each read once: a _Sentence each.

    How a sentence reads (its kind: all that the decision goes by)
    is read with
    files that have no names, so that they are the same for a text
    with the names of its files and with their stand-ins.  The
    names then say which file is asked for and which is declined;
    in a sentence that would read in another way with them (the
    same file declined and asked for), they are not used."""
    stood_in, names, scanner = _stand_ins_and_names(advice)
    text = stood_in.lower().replace("\r\n", "\n").replace("\r", "\n")
    # (the colon with which a ligand is named ends no sentence:
    # "ligand code: ATP")
    text = _NAMING_COLON.sub(r"\1 ", text)
    read, stand_ins = [], []
    for before, sentence, after in _sentences(text):
        sentence = " ".join(sentence.split())
        sentence = " ".join(_NOT_JUST.sub(" ", sentence).split())
        this = _Sentence(sentence, {})
        numbers = {}
        if scanner is not None:
            for found in scanner._FILE_NAME_WITH_FOLDERS.finditer(sentence):
                numbers[found.start()] = len(stand_ins)
                this.files[found.start()] = _File()
                this.ends[found.start()] = found.end()
                stand_ins.append(this)
        this.request = _FIT_REQUEST.search(sentence)
        this.a_question = "?" in sentence or "?" in after
        this.closed = ":" not in before and not this.a_question
        # (at "but" a sentence is a part of another: what stands on
        # the other side may limit it, "... but only until ...")
        this.after_but = "but" in before or "but" in after
        _read(this)
        # (read here, with files that have no names: the decision
        # does not go by the names of the files)
        # (only as an order: "Fit GDP.pdb.", "2. Then fit GDP.pdb.";
        # not "We fit GDP.pdb previously.")
        this.names_a_file = this.kind == _NOTHING and any(
            place[0] == _PLACE_AFTER_A_FIT_WORD and place[3] is not None
            and _ORDER_OPENER.match(sentence[:place[1]])
            for place in _places_of(this))
        read.append((this, numbers))
    # the names of the files, if every stand-in has one
    if names is not None and len(stand_ins) == len(names):
        for this, numbers in read:
            if not numbers:
                continue
            kind, files = this.kind, this.files
            this.files = dict((at, names[k]) for at, k in numbers.items())
            _read(this)
            if this.kind != kind:
                this.files = files
                _read(this)
    return [this for this, numbers in read]


class LigandRequest(object):
    """What a text says of fitting a ligand (ligand_request).

    decision: ASKED, DECLINED or None (see ligand_fit_in_advice).
    places: the ligands that are named to be fitted, in the order
      in which they are tried: (residue code or None, name of a file
      as written or None) each.  None where the fit is declined.
    declined_codes, declined_names: the residue codes and the names
      of the files (as written) that a refusal names.

    With the ligand files of a session (those known to be ligand
    files, in the order in which they are listed) and the one the
    client prefers:
    file, code: the ligand to fit: a file of the session, or a
      residue code, or neither.  At a place, a file of the session
      that is named there comes before the code; a ligand that is
      declined is passed over, and a file that is declined is not
      fitted by the code in its name.
    ligand: file or code.
    declined_files: the files of the session that are declined, by
      their names as written (with the folders that are written:
      "ATP.pdb" is every ATP.pdb, "/w/ATP.pdb" is one) or by a
      declined code that is a word of their name (NAD in
      ligand_NAD.pdb, not in NADH.pdb).
    declined: declined_codes and declined_files.
    instead: where no ligand is named, the fit is not declined and a
      file of the session is declined: the file to fit, so that the
      declined one is not chosen: the preferred one if it is not
      declined, else the last listed that is not.  None if there is
      none, or nothing is declined."""

    def __init__(self, decision=None, places=(), declined_codes=(),
                 declined_names=(), ligand_files=None, preferred=None):
        self.decision = decision if decision in (ASKED, DECLINED) else None
        self.places = () if self.decision == DECLINED else tuple(
            (code, written) for code, written in places)
        self.declined_codes = tuple(declined_codes)
        self.declined_names = tuple(declined_names)
        files = [f for f in (ligand_files or ())
                 if isinstance(f, str) and f]
        by_name = set()
        for name in self.declined_names:
            by_name.update(_files_named(name, files))
        codes = set(code.lower() for code in self.declined_codes)
        self.declined_files = tuple(
            f for f in files
            if f in by_name or codes.intersection(_words_of_the_name(f)))
        self.file = self.code = self.instead = None
        declined_files = set(self.declined_files)
        codes_as_written = set(self.declined_codes)
        declined_names = set(name.lower() for name in self.declined_names)
        for code, written in self.places:
            named = _files_named(written, files)
            left = [f for f in named if f not in declined_files]
            if left:
                self.file = left[-1]
                break
            if named or (written or "").lower() in declined_names:
                # a file that is declined is not fitted by its code
                continue
            if code and code not in codes_as_written:
                self.code = code
                break
        left = [f for f in files if f not in declined_files]
        if (self.decision != DECLINED and not self.ligand
                and self.declined_files and left):
            self.instead = preferred if preferred in left else left[-1]

    @property
    def ligand(self):
        return self.file or self.code

    @property
    def declined(self):
        return self.declined_codes + self.declined_files

    def as_data(self):
        """What was read, as plain data (for the directives): a dict
        of the decision, the places and what is declined.  The files
        of a session are no part of it."""
        return {
            "decision": self.decision,
            "places": [list(place) for place in self.places],
            "declined_codes": list(self.declined_codes),
            "declined_names": list(self.declined_names)}


def ligand_request_from_data(data, ligand_files=None, preferred=None):
    """The LigandRequest of what LigandRequest.as_data gave, with
    the ligand files of a session.  None if data is not of that
    form (then the text is to be read)."""
    try:
        if not isinstance(data, dict) or "decision" not in data:
            return None
        if data["decision"] not in (ASKED, DECLINED, None):
            return None
        places = []
        for place in data.get("places") or ():
            if not isinstance(place, (list, tuple)) or len(place) != 2:
                return None
            for value in place:
                if not (value is None or isinstance(value, str)):
                    return None
            places.append(tuple(place))
        names = []
        for key in ("declined_codes", "declined_names"):
            values = data.get(key) or ()
            if (not isinstance(values, (list, tuple))
                    or not all(isinstance(v, str) for v in values)):
                return None
            names.append(values)
        return LigandRequest(
            data["decision"], places, names[0], names[1],
            ligand_files, preferred)
    except Exception:
        return None


# The field of workflow_preferences in the directives in which the
# directive extractor carries what it read in the user's own words
# (LigandRequest.as_data)
LIGAND_REQUEST = "ligand_request"


def says_something(request):
    """True if a LigandRequest has a decision, a ligand that is
    named or one that is declined."""
    return bool(request.decision or request.places
                or request.declined_codes or request.declined_names)


def carried_ligand_request(directives, ligand_files=None, preferred=None):
    """The LigandRequest that the directives carry (what the
    directive extractor read in the user's own words, in
    workflow_preferences), with the ligand files of a session.
    None where they carry none, or one that is not of the form (no
    words of the user's own were known, an older session,
    directives made by hand): the text is then to be read."""
    preferences = (directives.get("workflow_preferences")
                   if isinstance(directives, dict) else None)
    if not isinstance(preferences, dict):
        return None
    return ligand_request_from_data(
        preferences.get(LIGAND_REQUEST), ligand_files, preferred)


def ligand_request_of(directives, advice, ligand_files=None, preferred=None):
    """What is said of fitting a ligand, for a reader that has the
    directives and a text: the reading that the directives carry
    (carried_ligand_request: that of the user's own words), else
    the reading of the text (ligand_request).  Never raises."""
    carried = carried_ligand_request(directives, ligand_files, preferred)
    if carried is not None:
        return carried
    return ligand_request(advice, ligand_files, preferred)


def _words_of_the_name(path):
    """The words of the name of a file, in lower case: its name
    without folders and without what stands after its last dot,
    split where a character is no letter and no digit:
    "ligand.NAD.pdb" has "ligand" and "nad"."""
    parts = path.replace("\\", "/").split("/")[-1].lower().split(".")
    name = " ".join(parts[:-1] if len(parts) > 1 else parts)
    return "".join(c if c.isalnum() else " " for c in name).split()


def _files_named(written, ligand_files):
    """The files of ligand_files that written names: written is the
    name of the file (with a dot in it), or that name with folders
    of its path before it, or its whole path.  As written first;
    if there is none, without regard to case.  "\\" and "/" are the
    same."""
    if not written or not ligand_files:
        return []
    written = written.replace("\\", "/")
    # ("/w/./GDP.cif" is "/w/GDP.cif")
    written = re.sub(r"(?:^|(?<=/))(?:\./)+", "", written)
    for as_written in (True, False):
        named = []
        for f in ligand_files:
            parts = f.replace("\\", "/").split("/")
            if "." not in parts[-1]:
                continue
            for i in range(len(parts)):
                if i and not parts[i]:
                    continue
                name = "/".join(parts[i:])
                if (written == name if as_written
                        else written.lower() == name.lower()):
                    named.append(f)
                    break
        if named:
            return named
    return []


def _spellings(advice):
    """How the text spells what may be the names of files, by the
    name in lower case: the first spelling of each."""
    spelled = {}
    for found in _WRITTEN.finditer(advice):
        name = found.group(0).rstrip(".")
        if "." in name or "/" in name or "\\" in name:
            spelled.setdefault(name.lower(), name)
    return spelled


def ligand_request(advice, ligand_files=None, preferred=None):
    """What the text says of fitting a ligand, read once: a
    LigandRequest (which see) with the decision, the ligand that is
    to be fitted and the ligands that are declined.

    advice: the text, with the names of its files or with their
      stand-ins (the reading is the same).
    ligand_files: the files known to be ligand files, in the order
      in which they are listed; preferred: the one the client
      prefers (its best ligand file), if any.

    The decision is that of ligand_fit_in_advice.  A fit that is
    declined has no ligand ("Do not fit ADP. Fit HEM.": HEM is no
    word for a ligand, so no sentence asks, and the fit is
    declined, as it was).  Beside a sentence that names a file to
    fit after a fitting word ("Do not fit ADP. Fit GDP.pdb."), the
    refusal of a named ligand does not decline the fit as a whole:
    the decision is None, as for "Fit GDP.pdb." alone, and the file
    is the ligand where it is one of the session.  Anything that is
    no text says nothing.  Never raises."""
    try:
        if not isinstance(advice, str):
            return LigandRequest()
        read = _read_sentences(advice)
        codes, names, places, seen = [], [], [], set()
        # (a sentence that names a file to fit, "Fit GDP.pdb.", asks
        # by no word for a ligand; the refusal of another ligand
        # beside it, "Do not fit NAD.cif.", does not decline the fit
        # as a whole.  A refusal that names no ligand does: "Do not
        # fit the ligand. Fit GDP.pdb.")
        names_a_file = any(
            sentence.names_a_file for sentence in read) and all(
            sentence.declined_codes or sentence.declined_names
            for sentence in read if sentence.kind in (_REFUSES, _HELD))
        for sentence in read:
            for found, kept in ((sentence.declined_codes, codes),
                                (sentence.declined_names, names)):
                for name in found:
                    if (kept is codes, name) not in seen:
                        seen.add((kept is codes, name))
                        kept.append(name)
            places.extend(
                place for place in _places_of(sentence)
                if place[2] or place[3] != _SOME_FILE)
        # the patterns in their order, each over the whole text
        # (a name that was read from the text in lower case, as
        # the text first spells it; a name that the scanner gave is
        # as it is written)
        spelled = _spellings(advice)
        places = [(place[2], spelled.get(place[3].lower(), place[3])
                   if isinstance(place[3], _ReadInLowerCase) else place[3])
                  for place in sorted(places, key=lambda place: place[0])]
        kinds = [sentence.kind for sentence in read]
        if _ASKS in kinds:
            decision = ASKED
        elif names_a_file:
            decision = None
        elif ((_REFUSES in kinds or _HELD in kinds)
              and _UNCLEAR not in kinds):
            decision = DECLINED
        else:
            decision = None
        return LigandRequest(
            decision, places, codes, names, ligand_files, preferred)
    except Exception:
        # Nothing is read then, and that must not pass unseen: a
        # refusal that is not read is a fit that is made
        logging.getLogger(__name__).exception(
            "ligand_request: the advice could not be read; "
            "nothing is taken from it")
        return LigandRequest()


def ligand_fit_in_advice(advice):
    """What the text says of fitting a ligand: ASKED, DECLINED or
    None.  It is the decision of the one reading of the text
    (ligand_request).

    ASKED: a sentence has a fitting word with a ligand word at most
    three words after it, or names the fit (_FIT_REQUEST), and no
    word that declines about that request (_asks); or the whole of
    it is of a closed form that asks in words that decline ("Do not
    fit ADP, fit ATP", "do not skip the ATP ligand", "do nothing
    except fit ATP").  One sentence that asks is enough ("Do not
    fit ADP. Fit ATP."), and in a sentence its first request decides
    ("Fit ATP, do not fit ADP" asks).

    DECLINED: no sentence asks, a sentence plainly refuses the fit
    ("do not fit the ligand", "skip ligand fitting", "do not fit
    any ligands": _plainly_refuses) or holds it (_HELD_CORE: "Do
    not, under any circumstances, fit ATP."), and every
    sentence with a request in it does one of the two.  (A refusal
    also knows the plural of the nouns, "ligands", "inhibitors"; a
    request does not: "fit the ligands" is none, as before.)

    None: neither a request nor a plain refusal ("refine with ADP
    restraints", "the ligand is in limonene.pdb"), or a request that
    is neither asked for nor plainly refused ("refine without NCS
    and fit the ligand", "ligand fitting is not needed", "do not fit
    the ligand yet", "do not add hydrogens to the ligand", "Do not
    fit ADP, fit ADP").  Anything that is no text says nothing."""
    return ligand_request(advice).decision


def ligand_fit_instruction(advice, directives=None):
    """What is said of fitting a ligand, in the directives and in
    the text: DECLINED if phenix.ligandfit is on the skip list of
    the directives, whatever the text says; else the decision that
    the directives carry (carried_ligand_request: the reading of the
    user's own words); else what the text says
    (ligand_fit_in_advice: ASKED, DECLINED or None).

    The program is on the skip list where the workflow engine takes
    it out of the programs that may run: "phenix.ligandfit in
    skip_programs", by that name and no other, whatever holds the
    names (a list; also a tuple, a set, a string, the keys of a
    dict, as the engine reads them).  What can be read only once
    (an iterator) is not read here: it is left for the engine."""
    preferences = (directives or {}).get("workflow_preferences")
    skipped = (preferences.get("skip_programs")
               if isinstance(preferences, dict) else None)
    if (isinstance(skipped, _HOLDS_NAMES) and skipped
            and LIGAND_FIT in skipped):
        return DECLINED
    carried = carried_ligand_request(directives)
    if carried is not None:
        return carried.decision
    return ligand_fit_in_advice(advice)

# ================================================================
# Program name patterns (for task detection)
# ================================================================

# Canonical program names and their common aliases
_PROGRAM_ALIASES = {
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

# ================================================================
# Task trigger patterns
# ================================================================

# These patterns indicate a single-program command.
# The user wants ONE thing done, then stop.
_TASK_TRIGGERS = [
    # Imperative: "run X", "just run X", "only run X"
    r"(?:just\s+|only\s+)?run\s+(?:the\s+)?",
    # Imperative: "do X", "just do X"
    r"(?:just\s+|only\s+)?do\s+(?:the\s+)?",
    # Imperative: "check X", "check for X"
    r"check\s+(?:for\s+)?(?:the\s+)?",
    # Imperative: "calculate X"
    r"calculate\s+(?:the\s+)?(?:a\s+)?",
    # Imperative: "analyze X"
    r"analyze\s+(?:the\s+)?",
]

# ================================================================
# Method constraint patterns (solve_constrained)
# ================================================================

# Order matters: more specific patterns first.
# MR-SAD must come before MR to avoid false match.
class _OnOneLine(object):
    """A word, anything after it on its line, and what follows:
    found where re.search finds first + ".*" + then (without regard
    to case), in a time that grows with the length of the text.

    One search of such a pattern tries, from every place where the
    word stands, every place after it on the line: on one long line
    with the word many times that is the square of the length (34 s
    for 90 kB).  Here what follows is looked for once, and of a line
    only its first word counts: what cannot be reached from the
    first cannot be reached from a later one on the same line."""

    def __init__(self, first, then):
        self.pattern = first + ".*" + then
        self._first = re.compile(first, re.IGNORECASE)
        self._then = re.compile("(?=" + then + ")", re.IGNORECASE)

    def search(self, text):
        """True if the pattern is found in the text."""
        follows = None
        read_to = 0
        for word in self._first.finditer(text):
            if word.start() < read_to:
                continue
            if follows is None:
                follows = [f.start() for f in self._then.finditer(text)]
                if not follows:
                    return False
            # ("." is anything but a line feed)
            line_end = text.find("\n", word.end())
            if line_end < 0:
                line_end = len(text)
            at = bisect.bisect_left(follows, word.end())
            if at < len(follows) and follows[at] <= line_end:
                return True
            read_to = line_end + 1
        return False


_GAP = ".*"
_PIECES_OF = {}


def found_with_gaps(pattern, text):
    """True where re.search finds the pattern in the text (without
    regard to case), for a pattern of pieces with ".*" between them
    ("build.*model.*map"), in a time that grows with the length of
    the text and not with its square or cube.  A pattern without
    ".*" is searched as it is.

    The pieces must not hold ".*" inside a group, and each piece but
    the last must end at one place for each place where it starts
    (a word, not "a\s*"): the patterns of extract_directives_simple
    are so.  Read from the last piece back: a place of a piece
    counts where, after its end and before the end of that line, a
    place of the next piece counts."""
    pieces = _PIECES_OF.get(pattern)
    if pieces is None:
        parts = pattern.split(_GAP)
        if len(parts) == 1:
            pieces = [re.compile(pattern, re.IGNORECASE)]
        else:
            pieces = [re.compile("(?=(" + part + "))", re.IGNORECASE)
                      for part in parts]
        _PIECES_OF[pattern] = pieces
    if len(pieces) == 1:
        return pieces[0].search(text) is not None
    # (where the next piece may start: sorted)
    later = None
    for piece in reversed(pieces):
        places = []
        line_from, line_end = 0, -1
        for found in piece.finditer(text):
            if later is None:
                places.append(found.start())
                continue
            end = found.end(1)
            if not line_from <= end <= line_end:
                # ("." is anything but a line feed)
                line_from = end
                line_end = text.find("\n", end)
                if line_end < 0:
                    line_end = len(text)
            at = bisect.bisect_left(later, end)
            if at < len(later) and later[at] <= line_end:
                places.append(found.start())
        if not places:
            return False
        later = places
    return True


def _method_pattern(pattern):
    """What is searched for a pattern of _METHOD_CONSTRAINTS: the
    pattern itself (without regard to case), or, for a word, what
    follows it on its line: an _OnOneLine."""
    if isinstance(pattern, tuple):
        return _OnOneLine(*pattern)
    return re.compile(pattern, re.IGNORECASE)


# A method is named with a word for solving and, after it on the
# same line, "with" and the method (a pair: the word, and what
# follows), or with "use" or "try" and the method (one pattern).
_SOLVE = r"(?:solve|determine)"
_WITH = r"(?:with|using|by|via)"
_METHOD_CONSTRAINTS = [
    (method, [_method_pattern(pattern) for pattern in patterns])
    for method, patterns in (
        ("mr_sad", [
            (_SOLVE, _WITH + r"\s+MR[- ]?SAD"),
            r"(?:use|try)\s+MR[- ]?SAD",
        ]),
        ("predict_and_build", [
            (_SOLVE, _WITH + r"\s+predict.?and.?build"),
            r"(?:use|try)\s+predict.?and.?build",
        ]),
        ("molecular_replacement", [
            (_SOLVE, _WITH + r"\s+(?:molecular\s+replacement|phaser)"),
            r"(?:use|try)\s+molecular\s+replacement",
            # MR alone — but not MR-SAD (already matched above)
            (_SOLVE, _WITH + r"\s+MR(?![- ]?SAD)\b" + NOT_IN_A_FILE_NAME),
            r"(?:use|try)\s+MR(?![- ]?SAD)\b" + NOT_IN_A_FILE_NAME,
        ]),
        ("sad_phasing", [
            (_SOLVE, _WITH + r"\s+(?:SAD|Se-?SAD|S-?SAD)"),
            r"(?:use|try)\s+SAD\s+phasing",
            (_SOLVE, r"(?:with|using|by)\s+anomalous"),
        ]),
        ("mad_phasing", [
            (_SOLVE, _WITH + r"\s+MAD"),
            r"(?:use|try)\s+MAD\s+phasing",
        ]),
    )
]

# ================================================================
# Tutorial detection patterns
# ================================================================

# Preprocessor signature headers (strong signal)
_PREPROCESSOR_SIGS = [
    r"input\s+files?\s+found",
    r"experiment\s+type",
    r"key\s+parameters?",
    r"special\s+instructions?",
]

# Tutorial-style language (moderate signal)
_TUTORIAL_PHRASES = [
    r"in\s+this\s+tutorial",
    r"this\s+tutorial\s+(?:will|shows|demonstrates)",
    r"the\s+goal\s+(?:of\s+this|is\s+to)",
    r"you\s+will\s+learn",
    r"step\s+\d+\s*[:.]\s",
    r"(?:first|next|then|finally)[,:]?\s+run\s",
    r"the\s+purpose\s+(?:of\s+this|is)",
    r"this\s+exercise",
    r"this\s+example\s+(?:will|shows|demonstrates)",
]

# ================================================================
# Solve detection patterns
# ================================================================

_SOLVE_PHRASES = [
    r"solve\s+(?:the\s+)?structure",
    r"determine\s+(?:the\s+)?structure",
    r"process\s+(?:these\s+|the\s+)?files",
    r"figure\s+(?:out|it\s+out)",
    r"what\s+(?:can|should)\s+(?:you|I|we)\s+do",
    r"do\s+(?:your|the)\s+(?:best|thing)",
]

# Phrases that signal a multi-step pipeline rather than a
# single-program task.  When a task is detected AND one of
# these patterns is present, the advice describes a sequence
# of programs and should be classified as solve, not task.
_PIPELINE_INDICATORS = [
    r"\bfollowed\s+by\b",
    r"\bafter\s+(?:that|this|which)\b",
    r"\bsubsequently\b",
    # Note: r"\bnext[,\s]" excluded -- fires on "the next step
    # is xtriage" (next as prefix, not sequencing connector).
    # "then <action-verb>\" — covers \"then build\", \"then refine\",
    # "then run", "then dock", etc. without matching "then stop".
    r"\bthen\s+(?:build|refine|dock|fit|run|do|apply|use)\b",
    # Fix 2 (v116): "and build/autobuild/refine" — OpenAI frequently writes
    # "Run AutoSol ... and build an initial model" which fires the autosol
    # task trigger but is clearly a multi-step workflow.  Without this,
    # intent=task stops the agent after autosol, skipping autobuild/refinement.
    r"\band\s+(?:build|autobuild|refine)\b",
    r"\bwith\s+autobuild\b",
    # "model building" in the advice always implies a full pipeline
    # (e.g. "perform substructure determination, phasing, and initial model building")
    r"\bmodel\s+building\b",
]

def classify_intent(user_advice):
    """Classify user advice into an intent category.

    Args:
        user_advice: The user's advice/instructions string.
            Can be raw user input, preprocessed README, or
            empty/None.

    Returns:
        dict with keys:
            intent: One of "solve", "solve_constrained",
                "task", "tutorial".
            confidence: "high" | "medium" | "low"
            task_program: str or None — for task intent,
                the specific program requested.
            method_constraint: str or None — for
                solve_constrained, the method to use.
            reason: str — human-readable explanation.
            rejected_task: str — only where the text seemed to
                ask for one program and rejects it ("don't run
                autosol") or asks for more than it ("don't just
                run phaser"): that program.  The other keys then
                say how the text is read without it.

    The text is classified as it is given.  The caller takes the
    names of files out of it first (refine PHASER.1.pdb asks for a
    refinement): raw_advice_scanner.without_file_names, as the
    directive reader does.

    Never raises.
    """
    result = _classify(user_advice, _detect_task)
    task = result["task_program"]
    if (result["intent"] == TASK and task
            and program_is_not_the_task(user_advice.lower(), task)):
        result = _classify(user_advice, lambda advice_lower: None)
        result["rejected_task"] = task
    return result


def _classify(user_advice, find_task):
    """classify_intent, given the function that finds the task
    program in the lower-case text."""
    # --- No advice → solve ---
    if not user_advice:
        return _result(
            SOLVE, "high", None, None,
            "No advice provided — solve the structure")

    # Type guard: non-string input treated as no advice
    if not isinstance(user_advice, str):
        return _result(
            SOLVE, "low", None, None,
            "Non-string advice — defaulting to solve")

    if not user_advice.strip():
        return _result(
            SOLVE, "high", None, None,
            "No advice provided — solve the structure")

    advice = user_advice.strip()
    advice_lower = advice.lower()

    # --- 0. Preprocessor output is ALWAYS tutorial ---
    # If we see preprocessor signature headers, the text is
    # a structured README summary, not a user command.
    # Check this FIRST before any pattern matching.
    sig_count = sum(
        1 for sig in _PREPROCESSOR_SIGS
        if re.search(
            r"(?i)^[ \t]*%s\s*:" % sig,
            advice, re.MULTILINE))
    if sig_count >= 2:
        return _result(
            TUTORIAL, "high", None, None,
            "Preprocessor output detected "
            "(%d signature headers)" % sig_count)

    # --- 0b. Strong tutorial opening phrases ---
    # "In this tutorial..." is always tutorial, regardless of
    # any method mentions in the text.  These are descriptive
    # texts, not user commands.
    _STRONG_TUTORIAL_OPENERS = [
        r"\bin\s+this\s+tutorial\b",
        r"\bthis\s+tutorial\s+(?:will|shows|demonstrate)",
        r"\bthe\s+goal\s+of\s+this\b",
        r"\bthis\s+exercise\b",
        r"\bthis\s+example\s+(?:will|shows)",
    ]
    for opener in _STRONG_TUTORIAL_OPENERS:
        if re.search(opener, advice_lower):
            return _result(
                TUTORIAL, "high", None, None,
                "Strong tutorial opener detected")

    # --- 0c. Step-by-step instructions ---
    # Multiple "Step N:" lines indicate a tutorial procedure,
    # even though individual steps may look like task commands.
    step_count = len(re.findall(
        r"(?:^|\n)\s*step\s+\d+\s*[:.]\s",
        advice_lower))
    if step_count >= 2:
        return _result(
            TUTORIAL, "high", None, None,
            "Step-by-step instructions detected "
            "(%d steps)" % step_count)

    # --- 1. Check for single-program task (highest priority) ---
    task_prog = find_task(advice_lower)
    if task_prog:
        # Before declaring this a single-step task, check for
        # pipeline indicators.  "Sharpen the map, then build a
        # model" names a task program but is a multi-step workflow
        # — the agent should not stop after sharpening.
        is_pipeline = any(
            re.search(p, advice_lower)
            for p in _PIPELINE_INDICATORS)
        if not is_pipeline:
            return _result(
                TASK, "high", task_prog, None,
                "Explicit single-program command: %s"
                % task_prog)

    # --- 2. Check for method-constrained solve ---
    method, constraint_reason = _detect_method_constraint(
        advice_lower)
    if method:
        return _result(
            SOLVE_CONSTRAINED, "high", None, method,
            constraint_reason)

    # --- 3. Check for tutorial-style text ---
    is_tutorial, tut_reason = _detect_tutorial(
        advice, advice_lower)
    if is_tutorial:
        return _result(
            TUTORIAL, "medium", None, None,
            tut_reason)

    # --- 4. Check for explicit solve phrases ---
    for pattern in _SOLVE_PHRASES:
        if re.search(pattern, advice_lower):
            return _result(
                SOLVE, "high", None, None,
                "Explicit solve request")

    # --- 5. Default: if there's substantial text,
    #         treat as tutorial; if short, treat as solve ---
    # Short advice (< 50 chars) without clear intent
    # is likely a brief instruction like "use nproc=4"
    # which should not change the workflow.
    # Longer text likely describes a procedure.
    line_count = len([
        l for l in advice.split("\n")
        if l.strip()])
    if line_count >= 5:
        return _result(
            TUTORIAL, "low", None, None,
            "Multi-line text — likely procedural "
            "description (%d lines)" % line_count)

    # Default to solve — if the user gave brief advice
    # but no clear intent, let the agent decide freely.
    return _result(
        SOLVE, "low", None, None,
        "No clear intent pattern — defaulting to solve")


# ================================================================
# Detection helpers
# ================================================================

def _detect_task(advice_lower):
    """Detect single-program task intent.

    Returns the program name if a task is detected,
    None otherwise.

    Three detection paths:
    1. Trigger + alias: "run xtriage", "check for twinning"
    2. Trigger + phenix.X: "run phenix.map_sharpening"
    3. Direct alias: "sharpen the map", "auto_sharpen"
       (short imperative commands without a trigger prefix)
    """
    # Path 1: trigger prefix + program alias
    for trigger in _TASK_TRIGGERS:
        m = re.search(trigger, advice_lower)
        if not m:
            continue
        rest = advice_lower[m.end():]
        # 1a: Check program aliases
        for program, aliases in _PROGRAM_ALIASES.items():
            for alias in aliases:
                if re.match(alias, rest, re.IGNORECASE):
                    return program
        # 1b: Check "phenix.X" directly after trigger
        pm = re.match(r"phenix\.(\w+)", rest)
        if pm:
            try:
                from libtbx.langchain.agent.directive_extractor \
                    import _fix_program_name
            except ImportError:
                from agent.directive_extractor import (
                    _fix_program_name)
            fixed = _fix_program_name(pm.group(0))
            if fixed:
                return fixed

    # Path 2: direct alias match (no trigger prefix)
    # Only for short advice (under 80 chars) that
    # doesn't contain solve/structure language.
    if (len(advice_lower) < 80
            and "structure" not in advice_lower
            and "solve" not in advice_lower):
        for program, aliases in _PROGRAM_ALIASES.items():
            for alias in aliases:
                if re.search(alias, advice_lower,
                             re.IGNORECASE):
                    return program

    return None


def _detect_method_constraint(advice_lower):
    """Detect a method constraint in solve-style advice.

    Returns (method_name, reason) or (None, None).
    """
    for method, patterns in _METHOD_CONSTRAINTS:
        for pattern in patterns:
            if pattern.search(advice_lower):
                return method, (
                    "Solve-constrained: method=%s"
                    % method)
    return None, None


def _detect_tutorial(advice, advice_lower):
    """Detect tutorial-style text.

    Returns (is_tutorial, reason) tuple.
    """
    # Strong signal: preprocessor signature headers
    sig_count = sum(
        1 for sig in _PREPROCESSOR_SIGS
        if re.search(
            r"(?i)^[ \t]*%s\s*:" % sig,
            advice, re.MULTILINE))
    if sig_count >= 2:
        return True, (
            "Preprocessor output detected "
            "(%d signature headers)" % sig_count)

    # Moderate signal: tutorial-style phrases
    phrase_count = sum(
        1 for phrase in _TUTORIAL_PHRASES
        if re.search(phrase, advice_lower))
    if phrase_count >= 2:
        return True, (
            "Tutorial-style language detected "
            "(%d phrases)" % phrase_count)

    # Single strong tutorial phrase is enough
    for phrase in _TUTORIAL_PHRASES[:3]:
        if re.search(phrase, advice_lower):
            return True, (
                "Tutorial phrase detected: "
                + phrase[:40])

    return False, ""


# ================================================================
# Result builder
# ================================================================

def _result(intent, confidence, task_program,
            method_constraint, reason):
    """Build an intent classification result dict."""
    return {
        "intent": intent,
        "confidence": confidence,
        "task_program": task_program,
        "method_constraint": method_constraint,
        "reason": reason,
    }
