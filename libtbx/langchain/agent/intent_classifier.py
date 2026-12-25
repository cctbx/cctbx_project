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
