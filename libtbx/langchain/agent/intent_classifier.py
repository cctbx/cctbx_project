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
# Not seen: a quoted name with a blank after the MR ("MR model.pdb").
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
_REJECTING_WORD = re.compile(
    r"\b(?:skip|no|without|avoid|never)\b"
    r"|\bdon['\u2019]?t\b|\bdo\s+not\b")
_REJECTING_VERB = (
    r"(?:run(?:ning)?|us(?:e|ing)|do(?:ing)?|try(?:ing)?"
    r"|check(?:ing)?(?:\s+for)?|calculat(?:e|ing)|analyz(?:e|ing)"
    r"|comput(?:e|ing)|generat(?:e|ing)|perform(?:ing)?"
    r"|includ(?:e|ing)|attempt(?:ing)?)")
_REJECTION = (
    r"(?:" + _REJECTING_WORD.pattern + r")\s+"
    r"(?:(?:just\s+|only\s+)?"
    + _REJECTING_VERB +
    r"\s+)?"
    r"(?:the\s+|a\s+|any\s+)?")
_REJECTED_BEFORE = re.compile(_REJECTION)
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
# How far back from the name a rejecting word is looked for, and
# how far after it the "or" of a list (characters; a list of
# rejected things is shorter)
_REJECTION_LOOK_BACK = 200
# "phenix." and what else stands before a name in its full form
# ("phenix.voyager." before "picard")
_FULL_NAME_BEFORE = re.compile(r"\bphenix\.(?:[\w\-]+\.)*$")


def rejected_at(advice_lower, position):
    """Say whether what is named at this position of the lower-case
    text is rejected by the words right before it, alone or as one
    of a list joined by "or".  The last rejecting word that reaches
    the name decides.  A name in its full form ("phenix.autosol")
    is taken from where that form starts."""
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
        if not _REJECTED_BEFORE.fullmatch(before, start) and not (
                _REJECTED_LIST_BEFORE.fullmatch(before, start)
                and (_OR_BEFORE.search(before)
                     or _OR_AFTER.match(
                         advice_lower, position,
                         position + _REJECTION_LOOK_BACK))):
            continue
        return not _DENIED_BEFORE.search(before[:start])
    return False


def program_is_rejected(advice_lower, program, found_by=()):
    """Say whether the lower-case text names this program and
    rejects it each time it names it.  It names it by one of its
    aliases or by its own name; where it names it by none of
    these, by one of found_by (regular expressions: what a reader
    of the text found the program by, such as "determine the
    symmetry" for map symmetry).  Every place where a name starts
    counts."""
    def places(names):
        return set(
            m.start() for name in names
            for m in re.finditer(
                "(?=(?:%s))" % name, advice_lower, re.IGNORECASE))
    mentions = places(tuple(_PROGRAM_ALIASES.get(program, ())) + (
        re.escape(program.lower()),)) or places(found_by)
    return bool(mentions) and all(
        rejected_at(advice_lower, position) for position in mentions)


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
# Advice that only rejects programs
# ================================================================

# The skip list asks for more than rejected_at: a program on it is
# left out of the whole run, and no rule knows what the words around
# a rejection do to it ("don't run autosol until xtriage finishes",
# "do not stop without running molprobity", "e.g. never run autosol",
# "Never run autosol. Unless the signal is strong.").  So the skip
# list is read from a rejection only where the advice says nothing
# else: each sentence of it rejects programs, and calls each by a name
# of the table above ("Do not run autosol.", "skip phenix.xtriage",
# "no phaser, autobuild or ligand fitting").

# Where one sentence ends: after ".", "!", "?" or ";" and a blank, at
# an empty line, and before a list item.  (Since every sentence has to
# be a rejection, a cut in a wrong place makes nothing read wrongly.)
_SENTENCE_BREAK = re.compile(
    r"(?<=[.!?;])\s+|\n\s*\n"
    r"|\n(?=[ \t]*(?:[-*\u2022]|\d+[.)])[ \t])")
_LIST_MARK = re.compile(r"[-*\u2022]|\d+[.)]")
# How a rejection starts (the blanks of the sentence are single)
_REJECTION_ALONE = re.compile(
    r"(?:(?:[-*\u2022]|\d+[.)]) ?)?(?:please )?"
    r"(?:" + _REJECTING_WORD.pattern + r") "
    r"(?:" + _REJECTING_VERB + r" )?")
# ... what stands between two programs of its list
_BETWEEN_PROGRAMS = re.compile(r" ?, ?(?:(?:or|nor|and) )?| (?:or|nor|and) ")
# ... and a program as it may be called there: by its full name, or by
# a name of _PROGRAM_ALIASES that is a fixed phrase (not
# "fit.*ligand"), with the letters that end the word ("autobuilding")
_NAMED_PROGRAM = re.compile(
    r"(?:(?:the|a|any) )?(?:"
    + "|".join(re.escape(program) for program in sorted(_PROGRAM_ALIASES))
    + "|(?:"
    + "|".join(sorted(
        set(alias for aliases in _PROGRAM_ALIASES.values()
            for alias in aliases if ".*" not in alias),
        key=lambda alias: (-len(alias), alias)))
    + r")[a-z]*)", re.IGNORECASE)


def _only_rejects(sentence):
    """Say whether a sentence (lower case, single blanks) is nothing
    but a rejection of programs it names: "do not run autosol.",
    "without xtriage or refinement"."""
    start = _REJECTION_ALONE.match(sentence)
    if not start:
        return False
    programs = sentence[start.end():]
    if programs[-1:] in (".", "!", ";"):
        programs = programs[:-1].rstrip()
    return all(_NAMED_PROGRAM.fullmatch(program)
               for program in _BETWEEN_PROGRAMS.split(programs))


def only_rejects_programs(advice_lower):
    """Say whether the lower-case advice says nothing but which
    programs to leave out: each of its sentences is a rejection of
    programs it names.  Which programs is for the caller to say, by
    the names it finds in the advice."""
    rejections = 0
    for sentence in _SENTENCE_BREAK.split(advice_lower):
        sentence = " ".join(sentence.split())
        if not sentence or _LIST_MARK.fullmatch(sentence):
            continue
        if not _only_rejects(sentence):
            return False
        rejections += 1
    return rejections > 0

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
                autosol"): that program.  The other keys then
                say how the text is read without it.

    Never raises.
    """
    result = _classify(user_advice, _detect_task)
    task = result["task_program"]
    if (result["intent"] == TASK and task
            and program_is_rejected(user_advice.lower(), task)):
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
