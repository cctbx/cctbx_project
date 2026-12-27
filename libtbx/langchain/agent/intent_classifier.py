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
import re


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
# closed form (_REFUSAL), from its first word to its last.  What is
# neither is no instruction, and the agent then does what it does
# with no advice.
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
_LIGAND_NOUN = (
    r"(?:ligand|atp|adp|nad|fad|heme|cofactor|inhibitor|substrate|drug|"
    r"small.?molecule)")
# ... and in a plain refusal (_REFUSAL) also several of them: "do
# not fit any ligands"
_LIGAND_NOUNS = (
    r"(?:(?:ligand|cofactor|inhibitor|substrate|drug|small.?molecule)s?|"
    r"atp|adp|nad|fad|heme)")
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
_NEGATES = re.compile(r"\b(?:" + _NEGATING + r")\b", re.IGNORECASE)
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
                u"(?: (?:[\"'`(\\[\u201c\u2018]|(?-i:[a-z]):)?"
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


def ligand_fit_in_advice(advice):
    """What the text says of fitting a ligand: ASKED, DECLINED or
    None.

    ASKED: a sentence has a fitting word with a ligand word at most
    three words after it, or names the fit (_FIT_REQUEST), and no
    word that declines about that request (_asks).  One sentence
    that asks is enough ("Do not fit ADP. Fit ATP."), and in a
    sentence its first request decides ("Fit ATP, do not fit ADP"
    asks).

    DECLINED: no sentence asks, a sentence plainly refuses the fit
    ("do not fit the ligand", "skip ligand fitting", "do not fit any
    ligands": _plainly_refuses), and every sentence with a request
    in it does.  (A refusal also knows the plural of the nouns,
    "ligands", "inhibitors"; a request does not: "fit the ligands"
    is none, as before.)

    None: neither a request nor a plain refusal ("refine with ADP
    restraints", "the ligand is in limonene.pdb"), or a request that
    is neither asked for nor
    plainly refused ("refine without NCS and fit the ligand",
    "ligand fitting is not needed", "do not fit the ligand yet", "do
    not add hydrogens to the ligand", "Do not fit ADP, fit ATP").
    Anything that is no text says nothing."""
    if not isinstance(advice, str):
        return None
    text = advice.lower().replace("\r\n", "\n").replace("\r", "\n")
    refused = unclear = False
    for before, sentence, after in _sentences(text):
        sentence = " ".join(sentence.split())
        sentence = " ".join(_NOT_JUST.sub(" ", sentence).split())
        requests = list(_FIT_REQUEST.finditer(sentence))
        a_question = "?" in sentence or "?" in after
        if (":" not in before and not a_question
                and _plainly_refuses(sentence)):
            refused = True
        elif not requests:
            continue
        elif _asks(sentence, requests[0], a_question):
            return ASKED
        else:
            unclear = True
    if refused and not unclear:
        return DECLINED
    return None


def ligand_fit_instruction(advice, directives=None):
    """What is said of fitting a ligand, in the directives and in
    the text: DECLINED if phenix.ligandfit is on the skip list of
    the directives, whatever the text says; else what the text says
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
