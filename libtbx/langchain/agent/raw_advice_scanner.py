"""Raw advice file-detection scanner — v119.H4.1 (Step 1F).

Telemetry-gathering prerequisite for the deferred Phase 2B
preprocessor deprecation (see PHASE2B_PREPROCESSOR_DEPRECATION_PLAN.md
§5.1).  Used by the metric-logging block in
phenix_ai/run_ai_analysis.py::run_advice_preprocessing to record
(llm_files, regex_files) tuples for Phase 2B's regex_recall
threshold computation.

This module exposes two public functions:

    scan_files_in_advice(raw_advice, file_list_hint=None) -> list[str]

Returns basenames of crystallography files found in `raw_advice`,
unioned with basenames extracted from `file_list_hint`.  Never
raises; pathological input returns [].

    without_file_names(text) -> str

Returns the text with the name of each file replaced by a stand-in,
for the readers that look for what the user asks for (see the
function).  Never raises.

History:
  v119.H4    -- initial scanner with 21-extension allowlist and
                consuming boundary character classes.  Measured
                recall 0.806 on golden master corpus.
  v119.H4.1  -- expanded to 37 extensions based on telemetry
                analysis; switched to non-consuming lookarounds
                with period excluded from trailing lookahead.
                Measured recall 0.981 on golden master corpus.

When Phase 2B activates, this module will gain
`infer_experiment_type()` and `scan_raw_advice()` helpers and
become the canonical (LLM-free) preprocessor.  v119.H4.1 shipped
only `scan_files_in_advice`, which is all the metric block needs;
`without_file_names` and `stand_in_form` (the advice with the names
of its files taken out, for the readers of what it asks for) came
later.

Regex shape is non-backtracking by construction (see plan rev 3
§3.2):
  - No nested quantifiers (single `+` over non-overlapping class)
  - No overlapping alternation (extensions are literal strings)
  - No `.*` flanking optionals
  - Lookarounds are fixed-width / zero-width assertions, O(1)
    per position in Python's `re` engine
K_H4 includes a required ReDoS perf test that asserts <50ms on
a 100KB pathological input.
"""
from __future__ import absolute_import, division, print_function

import os
import re
import unicodedata

try:
    from libtbx.langchain.agent import advice_words
except ImportError:
    from agent import advice_words


# Closed allowlist of crystallography file extensions.
#
# Initial H4 set covers the canonical 20 X-ray/cryo-EM extensions.
# H4.1 expansion (16 new) is data-driven: ranks of `in_llm_only`
# extension counts across a 567-entry telemetry corpus from the
# May 2026 tutorial sweep.  Each addition has empirical evidence
# of LLM extraction in real production tutorials.
#
# A noisier allowlist (e.g., adding `.txt` or `.log`) would
# inflate `in_regex_only` (false positives) but cannot improve
# recall against the LLM, since the LLM does not list those
# extensions either.  Stay narrow to crystallography-relevant
# files.
_FILE_EXTENSIONS = (
    # ----- H4 initial allowlist (21) -----
    # Crystallographic data
    'mtz', 'sca', 'hkl', 'cif', 'mmcif',
    # Map data (cryo-EM and X-ray)
    'map', 'mrc', 'ccp4',
    # Model files
    'pdb', 'ent',
    # Sequence files
    'fa', 'fasta', 'seq',
    # Phaser/refinement output
    'phs', 'eff', 'def',
    # Generic crystal data
    'xds', 'sad', 'mad', 'iso', 'peak',

    # ----- H4.1 additions (16) -----
    # Data-driven, ordered by miss-frequency on golden master.
    'dat',          # sequence/data files (+79 misses fixed)
    'inp',          # PHENIX legacy input parameter files (+72)
    'cv',           # cross-validation reflection data (+27)
    'com',          # script files (+27)
    'json',         # AlphaFold PAE data files (+22)
    'png',          # AlphaFold visualizations (+22)
    'ncs_spec',     # NCS specifications (+16)
    'sh', 'csh',    # shell scripts (+11, +7)
    'xplor',        # XPLOR map format (+9)
    'param',        # restraint parameter files (+9)
    'cxs',          # ChimeraX scene files (+7)
    'py',           # demo/runner Python scripts (+6)
    'gz',           # archives, matches `.tar.gz` via greedy prefix (+3)
    'pdf',          # documentation referenced in tutorials (+3)
    'list',         # list files like Facts.list (+2)
)


# Non-backtracking regex (plan rev 3 §3.2).
#
# Structure:
#   (?<![\w.\-])         -- leading boundary: NOT preceded by
#                           a filename character.  Negative
#                           lookbehind; fixed-width; O(1).
#   ([\w.\-]+\.(?:...))  -- captured filename: greedy filename
#                           body followed by literal allowlisted
#                           extension.
#   (?![\w\-])           -- trailing boundary: NOT followed by
#                           a word/hyphen character.  Note that
#                           `.` is INTENTIONALLY EXCLUDED here:
#                           this lets `file.eff.` (sentence-end
#                           period) match.  The trade-off is
#                           that `file.pdb.bak` will match
#                           `file.pdb`, but `.bak` files aren't
#                           real inputs and the LLM doesn't list
#                           them either, so this only adds
#                           tolerable noise to `in_regex_only`
#                           (precision), not `in_llm_only`
#                           (recall).
_FILE_PATTERN = re.compile(
    r'(?<![\w.\-])'
    r'([\w.\-]+\.(?:%s))'
    r'(?![\w\-])'
    % '|'.join(_FILE_EXTENSIONS),
    re.IGNORECASE,
)


# The name of a file is not a request.
#
# "refine PHASER.1.pdb" asks for a refinement, "validate
# phaser_001.pdb" for a validation and "fit the ligand into
# AutoBuild_run_1_/overall_best.pdb" for a ligand: the words in the
# name of a file say where the file came from, not what to do.  The
# readers of the advice that look for what the user asks for (a
# program, a method, a stop, a rebuild, MR) read the text that this
# function returns, in which every name of a file is replaced by a
# stand-in.  A name may still tell what the file is: where the plan
# context and the workflow engine look for the words that say the
# model is placed (refine_001.pdb), they read the text as it is.
#
# The name of a file is what _FILE_PATTERN above takes for one (a run
# of name characters that ends in a listed extension), with "~", "+",
# "@" and "%" as further name characters (/work/phaser+run/model.pdb,
# model_%d.pdb) and with the folders written before it (runs of the
# same characters, each ending in "/" or "\\"), so that no part of
# such a path is left to be read.  The extension stays, so ".mrc"
# still says cryo-EM (of a packed file, map.mrc.gz, the extension
# before the ".gz" stays too), and so does everything around the
# name, quotes included.
#
# What separates things in the advice or in a command ends a name: a
# blank, a quote, a bracket, "=", ",", ":" and ";" (data=x.mtz and
# a.mtz,b.pdb are read as they should be).  So of "MR model.pdb" in
# quotes only model.pdb is the name (the client splits its list of
# files at blanks, so no file of a session has a blank in its name),
# a title such as "Sharpening emd_6800.map" still names the
# sharpening, and of picard(1).pdb the word before the bracket is
# still read, as before.
#
# The time is linear in the length of the text: an attempt starts
# only where no name character stands before, and inside one run a
# failed ending is tried once for each dot.
_FILE_NAME_WITH_FOLDERS = re.compile(
    r'(?<![\w.\-~+@%%/\\])'
    r'(?:[\w.\-~+@%%]*[/\\])*'
    r'[\w.\-~+@%%]+\.(%s)'
    r'(?![\w\-])'
    % '|'.join(_FILE_EXTENSIONS),
    re.IGNORECASE,
)
FILE_NAME_STAND_IN = advice_words.FILE_NAME_STAND_IN
# The extensions of the list above that say how a file is packed, not
# what it is.
_PACKED_EXTENSIONS = ('gz',)


# A file that is to be fitted is still the ligand it is named after:
# in "fit ATP.pdb into the density" the name is what is to be fitted,
# and the request is the one of "fit ATP into the density".  Of such
# a name the word for the ligand stays, before the stand-in: "fit ATP
# x.pdb" (a quote or the letter of a drive before the name goes with
# the stand-in: fit ATP 'x.pdb', fit ATP C:x.pdb).  It is a name where
#   - a fitting word stands right before it (with at most two of
#     "the", "a", "in" and "file" between, and blanks or line breaks
#     only, any number of them), and
#   - a part of the name itself (the folders and the extensions left
#     off, split where a character is no letter) is a word for a
#     ligand: one of the words by which the plan generator knows a
#     ligand in the advice or a ligand file by its name
#     (plan_generator._LIGAND_PATTERN, _ligand_pdb_certain).  The
#     first such part is the word that stays; "lig" stays as
#     "ligand".
# Any other name is x.pdb, also after a fitting word ("fit model.pdb
# into the map", "fit PHASER.1.pdb").
# (the words for a ligand that are one word, advice_words.LIGAND_KINDS
# and LIGAND_NAMES, and "lig")
LIGAND_NAME_WORDS = frozenset(
    [word for word in (advice_words.LIGAND_KINDS
                       + advice_words.LIGAND_NAMES) if word.isalpha()]
    + ['lig'])
# The fitting words (advice_words.FIT_WORDS; not after a letter or a
# digit: "misfit"; a hyphen or dash of any kind before it is looked
# for where the word is used: "re-fit")
_FITTING_WORD = re.compile(
    r'(?<!\w)' + advice_words.any_of(*advice_words.FIT_WORDS)
    + r'(?=\s)',
    re.IGNORECASE)
_FILLER_WORD = re.compile(r'\s+(?:the|a|in|file)(?=\s)', re.IGNORECASE)
_BLANKS = re.compile(r'\s+')
_OPENING_QUOTES = ('\'', '"', u'\u2018', u'\u201c')
# The letter of a drive before the folders of a name (C:\runs\x.pdb:
# the ":" ends a name, so the name found starts at the "\").  What
# stands before the letter is looked at where it is used: the letter
# must stand at one of the places after a fitting word.
_DRIVE = re.compile(r'[A-Za-z]:')
# Marks the word that stays, between the two passes of
# without_file_names (a character of the private use area; a text
# that holds it gets the plain stand-ins only).  The word goes before
# an opening quote and the letter of a drive.
_MARK = u'\ue000'
_MARKED_WORD = re.compile(
    u'([\'"\u2018\u201c]?(?:[A-Za-z]:)?)'
    + _MARK + u'([A-Za-z]+) ')


def _places_after_a_fitting_word(text):
    """The places in text at which the name of a file stands right
    after a fitting word: after the word, at most two of "the", "a",
    "in" and "file", blanks or line breaks (any number of them)
    between, and an opening quote or none.  The time is linear in the
    length of the text."""
    places = set()
    for found in _FITTING_WORD.finditer(text):
        # (Pd: the hyphens and dashes of Unicode, "-" among them)
        if found.start() and unicodedata.category(
                text[found.start() - 1]) == 'Pd':
            continue
        at = found.end()
        for _ in range(3):
            end = _BLANKS.match(text, at).end()
            places.add(end)
            if text.startswith(_OPENING_QUOTES, end):
                places.add(end + 1)
            filler = _FILLER_WORD.match(text, at)
            if not filler:
                break
            at = filler.end()
    return places


def _fitted_ligand_word(match, places):
    """The word for the ligand in the name of a file found by
    _FILE_NAME_WITH_FOLDERS, if the text asks to fit that file (see
    above; places are those of _places_after_a_fitting_word); else
    None."""
    start = match.start()
    # (C:\\ligands\\ATP.pdb, C:ligands\\ATP.pdb, C:ATP.pdb: the name
    # found starts after the drive)
    if start >= 2 and _DRIVE.match(match.string, start - 2, start):
        start -= 2
    if start not in places:
        return None
    name = re.split(r'[/\\]', match.group(0))[-1]
    # (the parts are runs of letters; a letter of any alphabet is a
    # letter: "atp\u03b1" is one part, "ATP\u00b2" is "ATP")
    stem = name.split('.', 1)[0]
    for part in ''.join(
            c if c.isalpha() else ' ' for c in stem).split():
        if part.lower() in LIGAND_NAME_WORDS:
            return 'ligand' if part.lower() == 'lig' else part
    return None


def _stand_in(match):
    """The stand-in for one name of a file: x and its extension, as
    written (x.pdb); for a packed file also the extension before
    (x.mrc.gz), if it is one of the list."""
    extension = match.group(1)
    kept = extension
    if extension.lower() in _PACKED_EXTENSIONS:
        before = match.group(0)[:-len(extension) - 1].rsplit('.', 1)
        if (len(before) == 2
                and before[1].lower() in _FILE_EXTENSIONS
                and before[1].lower() not in _PACKED_EXTENSIONS):
            kept = '%s.%s' % (before[1], extension)
    return '%s.%s' % (FILE_NAME_STAND_IN, kept)


def stand_in_form():
    """The pattern of every stand-in that _stand_in writes.

    Returns
    -------
    str
        A piece of a regular expression: x and an extension of
        _FILE_EXTENSIONS (x.pdb), or x, an extension that is not one
        for a packed file and one that is (x.mrc.gz).
    """
    packed = '|'.join(re.escape(e) for e in _PACKED_EXTENSIONS)
    plain = '|'.join(
        re.escape(e) for e in _FILE_EXTENSIONS
        if e not in _PACKED_EXTENSIONS)
    return (re.escape(FILE_NAME_STAND_IN)
            + r'\.(?:(?:' + plain + r')\.(?:' + packed + r')|'
            + plain + r'|' + packed + r')')


# The extensions of a map
_MAP_EXTENSIONS = ('ccp4', 'mrc', 'map')


def map_file_names(text):
    """Return the names of the map files that a text names, without
    their folders: "half_map_1.mrc" of "refine into run/half_map_1.mrc".

    For the reader of the kind of experiment: the name of a map may
    say cryo-EM ("cryoem_map.ccp4") where the text is read without
    the names of files (without_file_names).  The name of a model or
    of a folder says nothing of it: a name with "/" or "\\" right
    after it is a folder.  Never raises.

    Parameters
    ----------
    text : str
        The advice.

    Returns
    -------
    list of str
        The names as they are written, in the order of the text.
    """
    names = []
    if not isinstance(text, str) or not text:
        return names
    try:
        for match in _FILE_NAME_WITH_FOLDERS.finditer(text):
            # (the extension that says what the file is: "mrc" of
            # "x.mrc.gz")
            kind = _stand_in(match).split('.')[1]
            if text[match.end():match.end() + 1] in ('/', '\\'):
                continue
            if kind.lower() in _MAP_EXTENSIONS:
                names.append(re.split(r'[/\\]', match.group(0))[-1])
    except Exception:
        return []
    return names


def without_file_names(text):
    """Return text with the name of each file replaced by a stand-in
    that says nothing: "refine PHASER.1.pdb" becomes "refine x.pdb".
    One name still says something: that of a ligand that is to be
    fitted ("fit ATP.pdb" becomes "fit ATP x.pdb", see
    _fitted_ligand_word).

    For the readers that look in the advice for what the user asks
    for.  The extension is kept as it is written (see _stand_in).
    A text with no name of a file is returned as it is, and so is
    anything that is not a string.  Never raises.
    """
    if not isinstance(text, str) or not text:
        return text
    try:
        places = (set() if _MARK in text
                  else _places_after_a_fitting_word(text))
        if not places:
            return _FILE_NAME_WITH_FOLDERS.sub(_stand_in, text)

        def stand_in_with_ligand_word(match):
            # the name of a ligand that is to be fitted keeps its word
            # for the ligand, marked for the second pass
            word = _fitted_ligand_word(match, places)
            if word:
                return '%s%s %s' % (_MARK, word, _stand_in(match))
            return _stand_in(match)

        return _MARKED_WORD.sub(
            r'\2 \1',
            _FILE_NAME_WITH_FOLDERS.sub(stand_in_with_ligand_word, text))
    except Exception:
        return text


def _safe_basename(p):
    """Return basename(normpath(p)), or '' for anything weird."""
    try:
        if not p:
            return ''
        if not isinstance(p, str):
            return ''
        bn = os.path.basename(os.path.normpath(p))
        return bn or ''
    except Exception:
        return ''


def scan_files_in_advice(raw_advice, file_list_hint=None):
    """Regex-based file detection over raw user advice.

    v119.H4.1 (Step 1F).  Phase 2B prerequisite.

    Args:
        raw_advice: User's raw advice text (pre-preprocessing).
            May be any type; non-string input returns [].
        file_list_hint: Optional iterable of file paths the agent
            already knows about (from the request's `files` field).
            Hint files are unioned into the result so the scanner
            matches Phase 2B's planned "regex + context" detector.
            None or empty iterable is fine.

    Returns:
        list[str]: Basenames of files found.  Sorted ASCII
            ascending (case-insensitive), deduped case-insensitively
            (first-seen casing wins).  Empty list if nothing
            matches.

    Never raises.  All exceptional inputs return [].
    """
    # Use a case-insensitive map (lowercased basename -> original
    # basename) so dedup is case-insensitive but emitted output
    # preserves the original casing as observed in the input.
    seen = {}

    # 1. Scan raw_advice for filename patterns.
    if isinstance(raw_advice, str) and raw_advice:
        try:
            for match in _FILE_PATTERN.finditer(raw_advice):
                token = match.group(1)
                bn = _safe_basename(token)
                if bn:
                    seen.setdefault(bn.lower(), bn)
        except Exception:
            pass

    # 2. Union with file_list_hint.
    if file_list_hint:
        try:
            for path in file_list_hint:
                bn = _safe_basename(path)
                if bn:
                    seen.setdefault(bn.lower(), bn)
        except Exception:
            pass

    # 3. Sort by lowercased basename for stable cross-platform order.
    return sorted(seen.values(), key=str.lower)
