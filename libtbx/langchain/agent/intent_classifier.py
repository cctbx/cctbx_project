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

import re

try:
    from libtbx.langchain.agent import advice_words
    from libtbx.langchain.agent.advice_words import (
        any_of, reading_at, rejected_at, not_the_task_at,
        REJECTED, WITH_MORE)
except ImportError:
    from agent import advice_words
    from agent.advice_words import (
        any_of, reading_at, rejected_at, not_the_task_at,
        REJECTED, WITH_MORE)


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

# MR as a word for molecular replacement, and what shows that the
# letters are not part of a file name: written with the other words
# of advice (advice_words), read here and by the tutorial patterns
# of directive_extractor.extract_directives_simple.  When it is
# loaded this module imports re and advice_words (which imports re),
# and nothing else.
NOT_IN_A_FILE_NAME = advice_words.NOT_IN_A_FILE_NAME
MR_AS_A_WORD = advice_words.MR_AS_A_WORD

# ================================================================
# A rejected program
# ================================================================

# What the words right before a name say of it is read in one
# place, advice_words.reading_at, for every reader of the advice:
# REJECTED ("do not run phaser", "omit autobuild"), WITH_MORE ("do
# not just run phaser") or nothing.  rejected_at and not_the_task_at
# are the two questions asked of it; they are named here as well
# because this module is where the readers have always found them.
_reading_at = reading_at


# A program written by its full name ("phenix.refine")
_FULL_NAME = re.compile(r"phenix\.\w+")


def _full_names_in(advice_lower):
    """The full program names written in the text, each as (start,
    the program it stands for or None).  "phenix.ligand_fit" stands
    for phenix.ligandfit: the names are read as _detect_task reads
    them."""
    found = list(_FULL_NAME.finditer(advice_lower))
    if not found:
        return []
    try:
        from libtbx.langchain.agent.directive_extractor \
            import _fix_program_name
    except ImportError:
        from agent.directive_extractor import _fix_program_name
    return [(m.start(), _fix_program_name(m.group(0))) for m in found]


def program_is_rejected(advice_lower, program, found_by=(),
                        read=rejected_at):
    """Say whether the lower-case text names this program and
    rejects it each time it names it.  It names it by one of its
    aliases, by its own name or by a full name that stands for it
    ("phenix.ligand_fit"); where it names it by none of these, by
    one of found_by (regular expressions: what a reader of the
    text found the program by, such as "determine the symmetry"
    for map symmetry).  Every place where a name starts counts.
    read: what is asked at each place (rejected_at)."""
    def places(names):
        return set(
            m.start() for name in names
            for m in re.finditer(
                "(?=(?:%s))" % name, advice_lower, re.IGNORECASE))
    mentions = places(tuple(_PROGRAM_ALIASES.get(program, ())) + (
        re.escape(program.lower()),))
    mentions.update(start for start, stands_for
                    in _full_names_in(advice_lower)
                    if stands_for == program)
    mentions = mentions or places(found_by)
    return bool(mentions) and all(
        read(advice_lower, position) for position in mentions)


def program_is_not_the_task(advice_lower, program, found_by=()):
    """Say whether the lower-case text names this program and, each
    time it names it, rejects it, asks for more than it ("do not
    just run phaser") or only says how it is to be run ("do not
    skip xtriage"): the program is then not the task and not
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
# wrapped line) ends nothing.  "But" ends no sentence where it puts
# off what was said or makes it depend on something (_PUTS_OFF:
# "do not fit ATP, but only until refinement is done" is no refusal
# for the whole session).  The ligand words are those of
# plan_generator._LIGAND_PATTERN.
ASKED = "asked"
DECLINED = "declined"
LIGAND_FIT = "phenix.ligandfit"
_HOLDS_NAMES = (list, tuple, set, frozenset, dict, str)
_PUTS_OFF = (r"(?:(?:only|not)\s+)?"
             r"(?:until|unless|if|when|while|once|before|after)\b")
_SENTENCE_END = re.compile(
    r"[.;:!?](?=\s|\Z)"
    r"|\bbut\b(?!\s+" + _PUTS_OFF + r")"
    r"|\n[ \t]*\n"
    r"|\n[ \t]*(?:[-*\u2022]|\d+[.)])[ \t]+",
    re.IGNORECASE)
# (the words for a ligand: advice_words.LIGAND_KINDS, LIGAND_NAMES)
_LIGAND_NOUN = advice_words.ligand_noun()
# ... and in a plain refusal (_REFUSAL) also several of them: "do
# not fit any ligands"
_LIGAND_NOUNS = advice_words.ligand_noun(plural=True)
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
    # (the fitting words: advice_words.FIT_WORDS)
    + any_of(*(word + r"(?! (?:of|to)\b)" if word == "fit" else word
               for word in advice_words.FIT_WORDS)) +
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
# (the words that may decline, and those that set something aside:
# advice_words.MAY_DECLINE_WORDS, SETS_ASIDE_WORDS)
_NEGATING = advice_words.MAY_DECLINE
_SETS_ASIDE = advice_words.SETS_ASIDE
_DECLINES = re.compile(
    r"\b(?:" + _NEGATING + r"|" + _SETS_ASIDE + r")\b", re.IGNORECASE)
_NEGATES = re.compile(r"\b(?:" + _NEGATING + r")\b", re.IGNORECASE)
# Where the phrase of a request ends, if not with its sentence: what
# comes after is not about the request ("fit the ligand and do not
# run validation", "fit ATP, not ADP")
_PHRASE_END = re.compile(r",| and | then ", re.IGNORECASE)
# ... but "not just", "not only", "never just", "don't simply" (a
# word that says not, then a "just" word: advice_words.NOT_WORDS,
# JUST_WORDS): more is asked for, nothing is declined ("do not just
# fit the ligand; refine too").  With a word of time after it ("not
# just yet", "not just now") it declines.
_NOT_JUST = re.compile(
    r"\b" + advice_words.NOT_WORD + r" " + advice_words.JUST + r"\b"
    r"(?! (?:yet|now|then|today|currently)\b)",
    re.IGNORECASE)
# The number of a line of a numbered list ("1. do not fit the
# ligand"): _sentences gives it as a sentence of its own, which
# only_declines_a_ligand_fit would take for words that say more.
# (It reads the text twice, and one reading that is a refusal is
# enough: with the number taken out, for a sentence that goes on
# over the number ("do not fit\n1. ATP"), and with the number made
# the "-" of a list, which keeps the lines of a list without full
# stops apart.)
_LIST_NUMBER = re.compile(r"^[ \t]*\d+\.[ \t]+", re.MULTILINE)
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
_OPENS_WITH_AN_ORDER = re.compile(advice_words.FIT_ORDER + r" ")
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
# said in another way is not ruled out.  (What "but" adds
# after a refusal is read only where it puts the refusal off,
# _PUTS_OFF: "skip ligand fitting, but only until refinement is
# done" is no plain refusal; "do not fit the ligand, but refine"
# refuses.)
# (the words: advice_words.FIT_ORDERS, FIT_INGS, STEP_NOUNS,
# STEP_VERBS, DENYING_WORDS, SETTING_ASIDE_WORDS)
_FIT_VERB = advice_words.FIT_ORDER
_FIT_ING = advice_words.FIT_ING
_THE = r"(?:(?:the|a|an|any) )?"
_FIT_OBJECT = r" " + _THE + _LIGAND_NOUNS + r"(?: ligands?)?"
_FIT_NAMED = _THE + r"(?:phenix\.ligandfit|ligand[ \-]?fit(?:ting)?)"
_FIT_DONE = (r"(?:" + _FIT_ING + _FIT_OBJECT + r"|" + _FIT_NAMED + r")")
_FIT_SAID = (r"(?:" + _FIT_VERB + _FIT_OBJECT + r"|" + _FIT_DONE + r")")
_A_STEP = _THE + any_of(*advice_words.STEP_NOUNS)
_A_VERB = any_of(*advice_words.STEP_VERBS)
# the words that set aside what follows them, but "no" and "without",
# which have forms of their own in a refusal
_SKIPPING = any_of(*(
    word for word in advice_words.SETTING_ASIDE_WORDS
    if word not in (r"no", r"without")))


def _others(thing, joined_by):
    """Other things that are not to be done, before the fit: none,
    or "A or ", "A, B or ", and so on."""
    return (r"(?:(?:" + thing + r", )*" + thing
            + r",? (?:" + joined_by + r") )?")


_REFUSAL = re.compile(
    _OPENER + r"(?:"
    + advice_words.DENYING + r" (?:"
    r"(?:run|do|perform|use) " + _others(_A_STEP, "or|nor") + _FIT_SAID
    + r"|(?:(?:try|attempt)(?: to)? )?"
    + _others(_A_VERB, "or|nor") + _FIT_SAID
    + r")"
    + r"|" + _SKIPPING + r" "
    + _others(_A_STEP, "and") + _FIT_DONE
    + r"|no " + _others(_A_STEP, "or|nor") + _FIT_DONE
    + r"|(?:" + advice_words.JUST + r" )?"
    r"(?:refine|rebuild|validate|continue|proceed|finish|stop)"
    r"(?: (?:the|this|my) (?:model|structure|protein))?"
    r" without " + _FIT_DONE
    + r")(?P<after>.*)\Z",
    re.DOTALL)
_WHERE = advice_words.WHERE_OF_THE_SESSION
_AFTER_THE_FIT = _WHERE + r"\W*\Z"
_A_WORD = re.compile(r"\w")
_STAND_IN = []


def _file_stand_in():
    """The pattern of what may follow the fit in a plain refusal:
    nothing, or the stand-in that raw_advice_scanner puts for the
    name of a file (raw_advice_scanner.stand_in_form), with one
    opening quote
    or bracket or the letter of a drive before it, or none, and one
    closing quote or bracket after it, or none; then where the fit
    is not to be made (_WHERE), or nothing."""
    if _STAND_IN:
        return _STAND_IN[0]
    try:
        try:
            from libtbx.langchain.agent.raw_advice_scanner import (
                stand_in_form)
        except ImportError:
            from agent.raw_advice_scanner import stand_in_form
    except ImportError:
        # without the scanner no name of a file was replaced
        return re.compile(_AFTER_THE_FIT, re.IGNORECASE)
    _STAND_IN.append(re.compile(
        u"(?: (?:[\"'`(\\[\u201c\u2018]|(?-i:[a-z]):)?"
        + stand_in_form()
        + u"[\"'`)\\]\u201d\u2019]?)?" + _AFTER_THE_FIT,
        re.IGNORECASE))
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


# A sentence names a fit of its own, of something for which this
# module has no word, where a fitting word after which a residue
# code names the ligand (advice_words.CODE_VERB) has right after it
# a word for a ligand ("fit the ligands"), such a code ("fit NAG
# into the density"), the stand-in of a file ("fit x.pdb") or "it"
# or "them" ("then fit it").  The BUILD step looks for the ligand
# at the same places (graph_nodes._LIGAND_PLACES).  A sentence of
# that kind is no request here.  But a text that has one, not
# rejected by the words before it (rejected_at), does not decline
# the fit: "Do not fit ADP. Fit NAG into the density." says nothing
# that this module can act on.
# The same words also dock a model in a map and place copies of it,
# which is no fit of a ligand ("dock x.pdb into the map", "fit it to
# the map", "dock two copies of the model", "place one copy").  So:
# a file, "it" and "them" do not count where the map, the model or
# the structure is where they go ...
_INTO_THE_MAP = (r" (?:in|into|to|on) (?:(?:the|this|my|our) )?"
                 r"(?:map|model|structure)\b")
# ... and a word of three characters counts as a code only where
# the sentence ends after it or goes on with a mark, with "ligand",
# with where it goes or with "and" or "or".
_AFTER_A_CODE = (r"(?=$|[.,;:!?)]"
                 r"| (?:ligand|in|into|to|at|on|near|and|or)\b)")
_ANOTHER_FIT = re.compile(
    r"(?<![\w\-])" + advice_words.CODE_VERB
    + r" (?:(?:the|a|an|any) )?(?:ligand )?"
    r"(?:(?:(?:it|them)\b"
    r"|" + re.escape(advice_words.FILE_NAME_STAND_IN) + r"\.\w+\b)"
    r"(?!" + _INTO_THE_MAP + r")"
    r"|" + _LIGAND_NOUNS + r"\b"
    r"|(?P<code>" + advice_words.RESIDUE_CODE + r")\b"
    + _AFTER_A_CODE + r")",
    re.IGNORECASE)


def _names_another_fit(sentence):
    """True if the sentence (lower case, single blanks) names a fit
    of its own that the words before it do not reject: see
    _ANOTHER_FIT, above."""
    for found in _ANOTHER_FIT.finditer(sentence):
        code = found.group("code")
        if code and code.upper() in advice_words.NOT_A_LIGAND_CODE:
            continue
        if not rejected_at(sentence, found.start()):
            return True
    return False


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
    ligands": _plainly_refuses), every sentence with a request
    in it does, and no other sentence names a fit of its own ("Do
    not fit ADP. Fit NAG into the density.": _names_another_fit).
    (A refusal also knows the plural of the nouns, "ligands",
    "inhibitors"; a request does not: "fit the ligands" is none,
    as before.)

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
        if _is_a_plain_refusal(before, sentence, after):
            refused = True
        elif not requests:
            if _names_another_fit(sentence):
                unclear = True
            continue
        elif _asks(sentence, requests[0], a_question):
            return ASKED
        else:
            unclear = True
    if refused and not unclear:
        return DECLINED
    return None


def _is_a_plain_refusal(before, sentence, after):
    """Say whether a sentence of _sentences (blanks made single)
    plainly refuses the fit: not the sentence right after a colon,
    and not a question."""
    return (":" not in before and "?" not in sentence
            and "?" not in after and _plainly_refuses(sentence))


def only_declines_a_ligand_fit(advice):
    """Say whether the text is a plain refusal of the fit of a
    ligand and nothing more: it has a sentence, and every sentence
    of it plainly refuses the fit, as ligand_fit_in_advice reads a
    sentence ("Do not fit any ligands in the model.", "Do not run
    phenix.ligandfit on this model."), but for one thing: a "not
    just" is not taken out of the sentence first, so "Don't just
    skip ligand fitting." is no refusal here.

    The numbers of a list ("1. ") are no words of the text: see
    _LIST_NUMBER.

    A refusal that names one ligand or file ("Do not fit ADP.")
    is a refusal of the fit, as ligand_fit_in_advice reads it: no
    other ligand is then fitted either.

    A text that says more is not one: it can name another ligand
    ("Do not fit ATP. Use NAD instead."), put the fit off ("Do not
    fit the ligand. Do it after refinement.") or ask for other work
    in words that this module does not read.  For the user's own
    words, which the directive extractor asks about: where they are
    such a text, a language model's rewrite of them is not asked.

    Parameters
    ----------
    advice : str
        The text, in lower case, with the names of files replaced
        (raw_advice_scanner.without_file_names).

    Returns
    -------
    bool
    """
    if not isinstance(advice, str):
        return False
    text = advice.lower().replace("\r\n", "\n").replace("\r", "\n")
    # (the numbers of a list: taken out, or each made a list mark)
    return any(_every_sentence_refuses(_LIST_NUMBER.sub(mark, text))
               for mark in ("", "- "))


def _every_sentence_refuses(text):
    """Say whether the text has a sentence and every sentence of it
    plainly refuses the fit of a ligand."""
    refuses = False
    for before, sentence, after in _sentences(text):
        # (the sentence as it is written: ligand_fit_in_advice takes
        # "not just" out of it first, and "don't just skip ligand
        # fitting" would then be a refusal here)
        sentence = " ".join(sentence.split())
        if not _is_a_plain_refusal(before, sentence, after):
            return False
        refuses = True
    return refuses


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

# Canonical program names and their common aliases: written with
# the other words of advice, where each is also a step that a list
# of rejected things may hold
_PROGRAM_ALIASES = advice_words.PROGRAM_ALIAS_PATTERNS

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
_METHOD_CONSTRAINTS = [
    ("mr_sad", [
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+MR[- ]?SAD",
        r"(?:use|try)\s+MR[- ]?SAD",
    ]),
    ("predict_and_build", [
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+predict.?and.?build",
        r"(?:use|try)\s+predict.?and.?build",
    ]),
    ("molecular_replacement", [
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+(?:molecular\s+replacement|phaser)",
        r"(?:use|try)\s+molecular\s+replacement",
        # MR alone — but not MR-SAD (already matched above)
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+MR(?![- ]?SAD)\b" + NOT_IN_A_FILE_NAME,
        r"(?:use|try)\s+MR(?![- ]?SAD)\b" + NOT_IN_A_FILE_NAME,
    ]),
    ("sad_phasing", [
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+(?:SAD|Se-?SAD|S-?SAD)",
        r"(?:use|try)\s+SAD\s+phasing",
        r"(?:solve|determine).*(?:with|using|by)"
        r"\s+anomalous",
    ]),
    ("mad_phasing", [
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+MAD",
        r"(?:use|try)\s+MAD\s+phasing",
    ]),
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
                autosol"), asks for more than it ("don't just
                run phaser") or only says how it is to be run
                ("do not skip xtriage", "do not run autobuild
                for more than 2 cycles"): that program.  The
                other keys then say how the text is read
                without it.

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
        return _first_program_named(advice_lower)

    return None


# "Stop after", "stop at" or "stop once" right before what is named,
# also a name written in full ("do not stop after phenix.xtriage").
# "Stop the refinement early" is not such a stop.  The small words
# between are those of the directive extractor's rule for a stop after
# one refinement ("stop after one refinement", "after a single
# refinement"), so that both read the same stop.  _CLAUSE_END: where
# what is named after such a stop ends at the latest (an alias with a
# gap in it can reach into the next clause).
_STOP_RIGHT_BEFORE = re.compile(
    r"\bstop\s+(?:after|at|once)\s+"
    r"(?:(?:the|a|first|one|1|single)\s+)*"
    r"(?:phenix\.)?$")
_CLAUSE_END = re.compile(r"[,;:.!?](?:\s|$)|\s(?:and|then|but)\s")


# A name with a gap in it
_A_GAP = re.compile(r"\s")


def _end_of_the_name(advice_lower, program, start, end):
    """Where the name of a program that an alias found from start
    to end ends: the end of the program's own name where that name
    stands at start and is longer (an alias can end before the name
    does: "real_space_refin" in "real_space_refine"), and end
    otherwise.  Whether the word ends there is the caller's to
    check."""
    name = program.rpartition(".")[2]
    name_end = start + len(name)
    if name_end > end and advice_lower.startswith(name, start):
        return name_end
    return end


def _after_a_denied_stop(advice_lower, start, end):
    """Say whether what is named from start to end is where the
    text says not to stop ("do not stop after the first
    refinement"), as advice_words.refused_at reads the words before
    "stop".  A suggested stop names its program in one whole word,
    from start to end: a name with a gap in it can hold more than
    the name, and is read as advice_words.denied_before reads the
    words before "stop".  (A name that is only the first part of a
    word, "validation" in "validationcryoem", needs no check here:
    refused_at takes only a mention that ends the text as a
    suggestion.)"""
    stop = _STOP_RIGHT_BEFORE.search(advice_lower[:start])
    if not stop:
        return False
    if _A_GAP.search(advice_lower, start, end):
        return advice_words.denied_before(advice_lower[:stop.start()])
    return advice_words.refused_at(advice_lower, stop.start(), end)


def _first_program_named(advice_lower):
    """The program of the first alias of the alias table that the
    lower-case text has, as before; or None where the text has none.

    None also where every program the text names is one it says not
    to stop after ("do not stop after xtriage"): that text asks for
    no single program.  A name inside such a name ("refine" in "do
    not stop after real space refine") counts with it.  A text that
    names another program too is read as before."""
    mentions = [
        (program, found.start(), found.end())
        for program, aliases in _PROGRAM_ALIASES.items()
        for alias in aliases
        for found in re.finditer(alias, advice_lower, re.IGNORECASE)]
    denied = []
    for program, start, end in mentions:
        # (the program's own name counts for the program that the
        # text would name, the first: "refinement" in
        # "ensemble_refinement" is found first, and is not that name)
        if program == mentions[0][0]:
            name_end = _end_of_the_name(
                advice_lower, program, start, end)
        else:
            name_end = end
        if _after_a_denied_stop(advice_lower, start, name_end):
            clause_end = _CLAUSE_END.search(advice_lower, start, end)
            denied.append(
                (start, clause_end.start() if clause_end else end))
    if not mentions or all(
            any(first <= start < last for first, last in denied)
            for _, start, _ in mentions):
        return None
    return mentions[0][0]


def _detect_method_constraint(advice_lower):
    """Detect a method constraint in solve-style advice.

    Returns (method_name, reason) or (None, None).
    """
    for method, patterns in _METHOD_CONSTRAINTS:
        for pattern in patterns:
            if re.search(pattern, advice_lower,
                         re.IGNORECASE):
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
