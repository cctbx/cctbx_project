"""
Placement Checker for PHENIX AI Agent.

Determines whether a model is already placed in the unit cell by comparing
unit cell dimensions between the model and the reflection data / map.

This is Tier 1 of the three-tier placement detection system:

    Tier 1 (this module) — unit cell comparison, free and immediate
    Tier 2 — existing _has_placed_model() heuristics
    Tier 3 — diagnostic probe (phenix.model_vs_data / phenix.map_correlations)

Fail-safe contract
------------------
Every public function returns False / None on any error.  A parse failure
never triggers a mismatch — the workflow simply falls through to Tier 2/3.

Usage::

    from libtbx.langchain.agent.placement_checker import (
        check_xray_cell_mismatch,
        check_cryoem_cell_mismatch,
    )

    # X-ray
    if check_xray_cell_mismatch(pdb_path, mtz_path):
        # route to molecular replacement immediately

    # Cryo-EM
    if check_cryoem_cell_mismatch(pdb_path, map_path):
        # route to docking immediately
"""

from __future__ import absolute_import, division, print_function

import os
import re


# =============================================================================
# CONSTANTS
# =============================================================================

# Fraction tolerance for cell parameter comparison (5 %).
# Loose enough to accommodate cryo-EM sub-box padding; tight enough to catch
# genuine crystal-form mismatches that would require MR.
DEFAULT_TOLERANCE = 0.05


# =============================================================================
# UNIT CELL READERS
# =============================================================================

def read_pdb_unit_cell(pdb_path):
    """
    Parse the CRYST1 record from a PDB file.

    Format::

        CRYST1   57.230   57.230  146.770  90.00  90.00  90.00 P 41 21 2

    Args:
        pdb_path (str): Path to PDB or mmCIF file.

    Returns:
        tuple | None: (a, b, c, alpha, beta, gamma) as floats, or None if
        the record cannot be found or parsed.
    """
    try:
        with open(pdb_path, encoding='utf-8') as fh:
            for line in fh:
                if line.startswith("CRYST1"):
                    # Columns 7-54 contain a b c alpha beta gamma
                    parts = line[6:54].split()
                    if len(parts) >= 6:
                        return tuple(float(p) for p in parts[:6])
        return None
    except Exception:
        return None


def read_mtz_unit_cell(mtz_path):
    """
    Read the crystal symmetry unit cell from an MTZ file.

    Tries two strategies in order:
      1. iotbx.mtz (preferred — no subprocess)
      2. mtzdump subprocess stdout (fallback for environments without iotbx)

    Args:
        mtz_path (str): Path to MTZ file.

    Returns:
        tuple | None: (a, b, c, alpha, beta, gamma) as floats, or None.
    """
    # Strategy 1: iotbx.mtz
    try:
        import iotbx.mtz
        mtz_obj = iotbx.mtz.object(file_name=mtz_path)
        cs = mtz_obj.crystals()[0].crystal_symmetry()
        uc = cs.unit_cell().parameters()
        return tuple(uc[:6])
    except Exception:
        pass

    # Strategy 2: mtzdump subprocess
    try:
        from libtbx import easy_run
        result = easy_run.fully_buffered(
            command=["mtzdump", "hklin", mtz_path, "END"],
            use_shell_in_subprocess=False,
        )
        for line in result.stdout_lines:
            # "* Cell Dimensions : (a=57.23, b=57.23, c=146.77, ..."
            # or plain "Cell dimensions ..."
            m = re.search(
                r'[Cc]ell\s+[Dd]imensions?\s*[:\*]?\s*'
                r'([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+'
                r'([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)',
                line,
            )
            if m:
                return tuple(float(m.group(i)) for i in range(1, 7))
    except Exception:
        pass

    return None


def read_map_unit_cells(map_path):
    """
    Run ``phenix.show_map_info`` and parse both unit cells it reports.

    The program outputs two blocks::

        Unit cell and grid for full map (one full unit cell):
           Unit cell:       (320.000, 320.000, 320.000, 90.00, 90.00, 90.00) A

        Unit cell and map for the part of map that is present:
           Map Unit cell:   (59.000, 67.000, 106.000, 90.00, 90.00, 90.00) A

    Args:
        map_path (str): Path to CCP4/MRC map file.

    Returns:
        tuple: ``(full_cell, present_cell)`` where each element is either a
        6-float tuple or None.  Both may be None if the program fails.
    """
    full_cell = None
    present_cell = None
    try:
        import shlex as _shlex
        from libtbx import easy_run
        cmd = _shlex.split("phenix.show_map_info %s" % map_path)
        result = easy_run.fully_buffered(command=cmd, use_shell_in_subprocess=False)
        lines = result.stdout_lines

        # Pattern for a parenthesised 6-float tuple
        _CELL_PAT = re.compile(
            r'\(\s*([0-9.]+)\s*,\s*([0-9.]+)\s*,\s*([0-9.]+)\s*,'
            r'\s*([0-9.]+)\s*,\s*([0-9.]+)\s*,\s*([0-9.]+)\s*\)'
        )

        for line in lines:
            m = _CELL_PAT.search(line)
            if not m:
                continue
            cell = tuple(float(m.group(i)) for i in range(1, 7))
            if "Map Unit cell" in line or "Map unit cell" in line:
                present_cell = cell
            elif "Unit cell" in line and full_cell is None:
                full_cell = cell
    except Exception:
        pass

    return full_cell, present_cell


# =============================================================================
# COMPARISON
# =============================================================================

def cells_are_compatible(cell_a, cell_b, tolerance=DEFAULT_TOLERANCE):
    """
    Compare two unit cells for compatibility.

    Returns True if all six parameters agree within ``tolerance`` (fractional).
    The comparison is symmetric and uses the larger value as the denominator
    to avoid division by zero.

    Args:
        cell_a (tuple): (a, b, c, alpha, beta, gamma)
        cell_b (tuple): (a, b, c, alpha, beta, gamma)
        tolerance (float): Fractional tolerance (default 0.05 = 5 %).

    Returns:
        bool: True if cells are compatible; False if any parameter differs
        by more than ``tolerance``.
    """
    if cell_a is None or cell_b is None:
        return True   # Can't compare → assume compatible (fail-safe)
    if len(cell_a) != 6 or len(cell_b) != 6:
        return True

    for v_a, v_b in zip(cell_a, cell_b):
        denom = max(abs(v_a), abs(v_b), 1e-6)
        if abs(v_a - v_b) / denom > tolerance:
            return False
    return True


# =============================================================================
# HIGH-LEVEL MISMATCH CHECKS
# =============================================================================

def check_xray_cell_mismatch(pdb_path, mtz_path):
    """
    Check whether model and MTZ unit cells are incompatible for X-ray.

    Returns True **only** when both cells can be read AND they are definitively
    incompatible (outside 5 % tolerance on any parameter).

    Args:
        pdb_path (str): Path to PDB/CIF model.
        mtz_path (str): Path to MTZ reflection file.

    Returns:
        bool: True → definite mismatch (model needs MR).
              False → compatible, or data unavailable (fail-safe).
    """
    if not pdb_path or not mtz_path:
        return False
    if not os.path.exists(pdb_path) or not os.path.exists(mtz_path):
        return False

    model_cell = read_pdb_unit_cell(pdb_path)
    mtz_cell = read_mtz_unit_cell(mtz_path)

    if model_cell is None or mtz_cell is None:
        return False   # Couldn't read one or both → fail-safe

    return not cells_are_compatible(model_cell, mtz_cell)


def check_cryoem_cell_mismatch(pdb_path, map_path):
    """
    Check whether model and map unit cells are incompatible for cryo-EM.

    The model is tested against **both** the full-map cell and the
    present-portion cell.  Matching either → compatible (model may have been
    placed in a sub-box extracted from the full reconstruction).

    Returns True only when both map cells can be read AND the model matches
    neither.

    Args:
        pdb_path (str): Path to PDB/CIF model.
        map_path (str): Path to CCP4/MRC map file.

    Returns:
        bool: True → definite mismatch (model needs docking).
              False → compatible, or data unavailable (fail-safe).
    """
    if not pdb_path or not map_path:
        return False
    if not os.path.exists(pdb_path) or not os.path.exists(map_path):
        return False

    model_cell = read_pdb_unit_cell(pdb_path)
    if model_cell is None:
        return False   # Can't read model cell → fail-safe

    full_cell, present_cell = read_map_unit_cells(map_path)

    # If we couldn't read either map cell → fail-safe
    if full_cell is None and present_cell is None:
        return False

    # Compatible if model matches the full map cell
    if full_cell is not None and cells_are_compatible(model_cell, full_cell):
        return False

    # Compatible if model matches the present-portion cell
    if present_cell is not None and cells_are_compatible(model_cell, present_cell):
        return False

    # Both cells readable and model matches neither → definite mismatch
    if full_cell is not None or present_cell is not None:
        # At least one cell was readable; model matched none
        return True

    return False


# =============================================================================
# Directive constraints that ask for MR first
# =============================================================================

# Words in a directive constraint that mean the model still has to be placed
# by molecular replacement (Phaser or Voyager picard) before any refinement
# the same constraints mention.
MR_FIRST_CONSTRAINT_WORDS = (
    "molecular replacement", "molecular_replacement", "phaser", " mr ",
    "picard", "voyager", "autobuild", "place the model",
)

# Those of MR_FIRST_CONSTRAINT_WORDS that name a rebuilding program, not
# MR.  The workflow engine has always read them as "not placed yet" when
# it infers placement from a constraint; the readers added with picard
# (plan_generator, the advice check of workflow_engine) do not: "Run
# AutoBuild after refinement" asks for no MR.
MR_FIRST_REBUILD_WORDS = ("autobuild",)


# Words that name an MR program without asking for a new MR run.  Advice
# heuristics in workflow_engine and plan_generator add these to their own
# MR keyword lists, so "Run picard, then refine" is not read as refinement
# of a placed model.
MR_PROGRAM_WORDS = ("picard", "voyager")


def mr_program_words(picard_rules=True):
    """
    The MR program words that count for a client.

    Parameters
    ----------
    picard_rules : bool
        False (see mr_routing.client_supports_picard): the picard rules are off.

    Returns
    -------
    tuple of str
        MR_PROGRAM_WORDS, or () when the picard rules are off.
    """
    return MR_PROGRAM_WORDS if picard_rules else ()

# Verbs that act on the result of an MR run already done.  A phrase naming
# an MR result counts as an existing result only right after one of these
# ("Refine the molecular replacement solution", "fit ATP into the Voyager
# MR solution"); "Find the molecular replacement solution" or "after the
# model is placed by Phaser" still ask for MR.
MR_RESULT_VERBS = ("refine", "re-refine", "improve", "validate", "rebuild",
                   "polish", "into")

# Words that end the gap between the verb's object and the MR name: a
# phrase that crosses one ("Refine the model after MR placement") names a
# later MR step, not an existing result.
MR_RESULT_GAP_STOP_WORDS = ("after", "following", "once", "when", "before",
                            "until", "then", "by", "with", "using", "from",
                            "and")

_MR_NAME = r"(?:molecular[ _]replacement|mr|phaser|picard|voyager)"

# picard by its full name (not the start of a file or folder name)
_PICARD_FULL_NAME = re.compile(
    r"(?<![/\\\w.-])(?:phenix\.)?(?:voyager|phasertng)\.picard\b"
    r"(?![/\\]|[._-]\w)")
# picard rejected ("skip picard", "do not use 'picard'"): by its word or
# its full name, not a file or folder of that name, or by the name of
# one of its packages; not "do not skip picard".  Lower-case text.
PICARD_REJECTED = (
    r"(?<!not )(?<!n't )(?<!never )\b"
    r"(?:skip|no|avoid|(?:don'?t|do\s+not)\s+(?:run|use))\s+"
    r"(?:the\s+)?[\"'`*_]*(?:phenix\.)?"
    r"(?:(?:(?:voyager|phasertng)\.)?(?:picard|voyager)\b"
    r"(?![/\\]|[._-]\w)"
    r"|(?:phaser[-_.]?voyager|phasertng)\b)")
# "picard" or "voyager" that is not the program's name: inside a longer
# word ("epicardial"), or in a path or a file name
_NOT_THE_PROGRAM = re.compile(
    r"(?<=[/\\\w.-])(?:picard|voyager)"
    r"|(?:picard|voyager)(?=\w|[/\\]|[._-]\w)")


def picard_as_program_only(text):
    """
    The text with "picard" and "voyager" left only where they name the
    program for a run.

    Parameters
    ----------
    text : str
        Advice or constraint text, lower case.

    Returns
    -------
    str
        The text with picard's full name written "picard", and without
        the rejections of picard (PICARD_REJECTED) and the two words
        where they are part of a longer word, a path or a file name.
    """
    t = _PICARD_FULL_NAME.sub("picard", text)
    t = re.sub(PICARD_REJECTED, " ", t)
    return _NOT_THE_PROGRAM.sub("", t)

_GAP_WORD = (r"(?:(?!(?:" + "|".join(re.escape(w)
             for w in MR_RESULT_GAP_STOP_WORDS) + r")\b)[\w-]+\s+)")
_DETERMINER = r"(?:the|this|that|my|our|your|existing|current)"

_EXISTING_RESULT_PATTERNS = {}


def _advice_routing():
    """advice_routing of picard's programs.yaml entry ({} if missing)."""
    try:
        from libtbx.langchain.agent import mr_routing
    except ImportError:
        from agent import mr_routing
    return mr_routing._program_entry(mr_routing.PICARD).get(
        "advice_routing") or {}


def mr_existing_result_patterns():
    """
    Patterns for phrases that name the result of an MR run already done.

    Group 1 of each is the verb, which is kept; the rest is removed before
    MR words are looked for.  The most words between the determiner and
    the MR name ("the current high quality Phaser solution": 3), and
    between the determiner and "model placed by ..." (2), are
    existing_result_window_words and placed_model_window_words of
    advice_routing in picard's programs.yaml entry (a missing value is 0).

    Returns
    -------
    tuple of str
        Regular expressions for lower-case text.
    """
    r = _advice_routing()
    key = (int(r.get("existing_result_window_words") or 0),
           int(r.get("placed_model_window_words") or 0))
    if key not in _EXISTING_RESULT_PATTERNS:
        verbs = r"\b(" + "|".join(
            re.escape(v) for v in MR_RESULT_VERBS) + r")\s+"
        _EXISTING_RESULT_PATTERNS[key] = (
            verbs + _DETERMINER + r"\s+" + _GAP_WORD + "{0,%d}?" % key[0]
            + _MR_NAME
            + r"(?:\s+mr)?\s+(?:solutions?|results?|models?|placements?)\b",
            verbs + _DETERMINER + r"\s+" + _GAP_WORD + "{0,%d}?" % key[1]
            + r"models?\s+(?:already\s+)?"
            r"(?:placed|solved|found|obtained)\s+(?:by|with|using)\s+"
            + _MR_NAME + r"\b",
        )
    return _EXISTING_RESULT_PATTERNS[key]


def remove_existing_mr_results(text, picard_rules=True):
    """
    Remove phrases that name the result of an MR run already done.

    Parameters
    ----------
    text : str
        Advice or constraint text, any case.
    picard_rules : bool
        False (see mr_routing.client_supports_picard): nothing is removed.

    Returns
    -------
    str
        Lower-case text with each match of mr_existing_result_patterns()
        replaced by its verb.  Other MR words are kept, so "Check the MR
        solution, after molecular replacement" or "Find the molecular
        replacement solution" still ask for MR.  "picard" and "voyager"
        are kept only as the program's name (picard_as_program_only).
    """
    t = (text or "").lower()
    if not picard_rules:
        return t
    t = picard_as_program_only(t)
    for pattern in mr_existing_result_patterns():
        t = re.sub(pattern, lambda m: m.group(1) + " ", t)
    return t


def constraints_ask_for_mr(constraints, picard_rules=True,
                           rebuild_words=True):
    """
    Say whether directive constraints ask for molecular replacement.

    A constraint such as "After molecular replacement, refine the placed
    model" mentions refinement as a later step: the model is not placed
    yet.  A constraint that only names an MR result already obtained
    ("Refine the molecular replacement solution") does not ask for MR.
    Used by workflow_engine._has_placed_model and plan_generator before
    refinement words in the constraints are read as placement.

    Parameters
    ----------
    constraints : list of str
        The "constraints" of the directives (other items are ignored).
    picard_rules : bool
        False (see mr_routing.client_supports_picard): MR results are not removed, the
        words of MR_PROGRAM_WORDS do not count, and "mr" counts only
        between spaces (as before picard).
    rebuild_words : bool
        False: the words of MR_FIRST_REBUILD_WORDS (autobuild) do not
        count.

    Returns
    -------
    bool
        True if any constraint, after remove_existing_mr_results, contains
        a word of MR_FIRST_CONSTRAINT_WORDS (case-insensitive) that counts,
        or, with picard_rules, "mr" as a word of its own.
    """
    for c in constraints or []:
        if not isinstance(c, str):
            continue
        c_lower = remove_existing_mr_results(c, picard_rules)
        if any(w in c_lower for w in MR_FIRST_CONSTRAINT_WORDS
               if (picard_rules or w not in MR_PROGRAM_WORDS)
               and (rebuild_words or w not in MR_FIRST_REBUILD_WORDS)):
            return True
        # (with the picard rules, MR as a word of its own also counts
        # next to punctuation or at an end: "Run MR, then refine")
        if picard_rules and re.search(r"\bmr\b", c_lower):
            return True
    return False
