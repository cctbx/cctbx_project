"""
Molecular-replacement routing: Voyager picard or Phaser.

The agent's MR program is phenix.voyager.picard for clients that can run
it, and phenix.phaser otherwise.  Both programs stay registered in
programs.yaml (RULE 4) and both appear in the workflow program lists; the
functions here remove whichever of the two must not run, so at most one
MR program is offered.

Picard is eligible only when all of these hold:

- routing_enabled() is True: routing_enabled in picard's entry in
  knowledge/programs.yaml (the rollback switch);
- the client declared the "voyager_mr" capability
  (session_info["client_capabilities"], protocol v10).  Old clients send
  nothing and keep Phaser, exactly as before.

When picard is eligible, Phaser is still used if the user asked for it
(explicit_program, prefer_programs without picard, or advice that chooses
Phaser: a choosing word before the name, the name next to "MR" or
"molecular replacement", or the name alone; a mention such as "Phaser is
too slow" chooses nothing, advice_choice), told the agent to
skip picard, or gave a Phaser setting picard cannot take (directives
program_settings["phenix.phaser"] with a key other than those in
picard_carries(), picard's strategy_flags in programs.yaml, or a name for
one of them, picard_setting_name()), unless the user named picard
(explicit_program, prefer_programs or the advice): then picard runs
without that setting.  prefer_programs that names both MR programs (a
plan's MR stage does) is no choice between them.  The advice read is the
user's own (routing_advice).
The Phaser settings picard can take are passed to picard
(command_builder, directive program_settings).

A skip of Phaser in a request for experimental phasing without MR-SAD
skips MR, unless picard is the explicit program or is in prefer_programs
(phaser_skip_ends_mr).

graph_nodes.py applies the gate after every step that can add programs
(workflow selection, directive, explicit-program and plan-stage
injection) and again when the command is built, so a resumed plan or an
LLM choice cannot reach a client that cannot run picard.
"""

import re

PICARD = "phenix.voyager.picard"
PHASER = "phenix.phaser"
VOYAGER_MR_CAPABILITY = "voyager_mr"


def _program_entry(name):
  try:
    from libtbx.langchain.knowledge.yaml_loader import get_program
  except ImportError:
    from knowledge.yaml_loader import get_program
  return get_program(name) or {}


def program_flags(name):
  """
  Strategy flags of a program in knowledge/programs.yaml.

  Parameters
  ----------
  name : str
    Program name.

  Returns
  -------
  set of str
    The names of its strategy_flags (empty if it has none).
  """
  return set((_program_entry(name).get("strategy_flags") or {}).keys())


def routing_enabled():
  """
  The rollback switch: routing_enabled in picard's programs.yaml entry.

  False (or missing) routes every client to Phaser; picard's
  registration, its file category and its readers stay, so sessions that
  already ran picard still load and continue.

  Returns
  -------
  bool
  """
  return bool(_program_entry(PICARD).get("routing_enabled", False))


def picard_carries():
  """
  Phaser settings (directives program_settings) that picard takes.

  These are picard's strategy_flags in programs.yaml: any other Phaser
  setting keeps Phaser, so choosing picard drops no setting that Phaser
  would have taken.

  Returns
  -------
  set of str
  """
  return program_flags(PICARD)


def picard_setting_name(key):
  """
  The picard setting a Phaser setting stands for.

  A setting written for Phaser (directives program_settings) may name
  one of picard's settings differently: phaser_setting_aliases in
  picard's programs.yaml entry ("labels" for obs_labels, as the
  directive extraction writes the user's data labels).

  Parameters
  ----------
  key : str
    The name of a Phaser setting.

  Returns
  -------
  str
    The alias target, or key itself when it has none.
  """
  aliases = _program_entry(PICARD).get("phaser_setting_aliases") or {}
  if not isinstance(aliases, dict):
    return key
  return aliases.get(key, key)


def _labels_value(value, label_pattern):
  """
  A list of column labels as the text of one command-line argument.

  Parameters
  ----------
  value : object
    A string of labels separated by commas or white space
    ("IOBS, SIGIOBS"), or a list or tuple of such strings
    (["IOBS", "SIGIOBS"]).
  label_pattern : str
    Regular expression that one label must match in full
    (label_settings in picard's programs.yaml entry).

  Returns
  -------
  str or None
    The labels joined by commas ("IOBS,SIGIOBS"); None when the value
    is of another type, is empty, or has a piece that is not a label
    (a quote, an "=", another argument).
  """
  if isinstance(value, str):
    value = [value]
  if not isinstance(value, (list, tuple)):
    return None
  labels = []
  for piece in value:
    if not isinstance(piece, str):
      return None
    labels.extend(piece.replace(",", " ").split())
  if not labels:
    return None
  for label in labels:
    if not re.fullmatch(label_pattern, label):
      return None
  return ",".join(labels)


def phaser_settings_for_picard(settings):
  """
  The settings picard takes from those written for Phaser.

  Parameters
  ----------
  settings : dict
    directives program_settings["phenix.phaser"].

  Returns
  -------
  dict
    Keyed by picard's names (picard_setting_name), only those picard
    carries (picard_carries).  A setting given under picard's own name
    is kept ahead of one given under an alias.  A value under picard's
    own name is passed as it is.  A value under an alias, for a setting
    that is a list of column labels (label_settings in picard's
    programs.yaml entry), is passed as _labels_value gives it; one that
    cannot be read as labels is left out.
  """
  entry = _program_entry(PICARD)
  flags = entry.get("strategy_flags") or {}
  label_settings = entry.get("label_settings") or {}
  out = {}
  if not isinstance(settings, dict):
    return out
  for own_name in (False, True):
    for key, value in settings.items():
      name = picard_setting_name(key)
      if name not in flags or (name == key) != own_name:
        continue
      if name != key and name in label_settings:
        value = _labels_value(value, label_settings[name])
        if value is None:
          continue
      out[name] = value
  return out


# Names of the two programs, as plain words (see _QUALIFIED): "phaser",
# but not the names of the Voyager packages (phaser_voyager,
# phaser-voyager, phasertng), which name picard.  (File names such as "phaser.pdb" are
# taken out of the advice before it is read: _without_file_names.)
_PH = r"\bphaser\b(?![-_.]?(?:voyager|tng))"
_PI = r"\b(?:picard|phaser[-_.]?voyager|phaser[-_.]?tng|voyager)\b"
_PHASER_WORD = re.compile(_PH, re.I)
_PICARD_WORD = re.compile(_PI, re.I)
# Words that may stand between a word against a program and the program:
# "not the new fast picard implementation", "don't use the old Phaser
# program".  Other words ("do not change Phaser settings", "without
# restarting Phaser") mean that something else is negated.
_FILLER = r"(?:use|using|run|running|try|trying|the|a|an|old|new|fast|" \
          r"slow|default|standard|classic|original|legacy|plain|current|" \
          r"usual|program|method|tool|this|that|any|choose|choosing|select|" \
          r"selecting|pick|picking|prefer|preferring)"
# A word against a program, then the program within a few filler words of
# the same clause (negation_window_words in programs.yaml): "instead of
# picard", "not picard", "rather than the voyager program", "don't use
# phaser", "I don't want to use Phaser".
# The words between are separated by spaces only (no punctuation), so in
# "avoid picard; use phaser" the "avoid" reaches picard only.  "no" counts
# only directly before the program ("no picard", not "no problem with
# Phaser").  "phaser or picard" has no such word, and stays neutral.
def _against(window):
  return r"(?:\b(?:instead\s+of|rather\s+than|in\s+place\s+of|not|" \
         r"avoid|avoiding|without|skip|skipping|never|refrain\s+from|" \
         r"(?:don'?t|do\s+not|does\s+not|doesn'?t)(?:\s+want(?:\s+to)?)?)" \
         r"(?:\s+" + _FILLER + r"){0,%d}?\s+|\bno\s+)" % window

# A negation after the program: "Phaser must not be used", "picard is
# not wanted".
_AFTER = r"(?:\s+(?:must|should|shall|can|could|may|will|would)\s+not\s+" \
         r"be\s+used|\s+is\s+not\s+(?:wanted|allowed|to\s+be\s+used))"
# A negated rejection is no rejection: "do not skip Phaser", "never avoid
# picard".
NEGATED_REJECTION = re.compile(
  r"\b(?:don'?t|do\s+not|never|not)\s+(?:skip|avoid)\b", re.I)
# Full program names read as the plain word, so that "instead of
# phenix.voyager.picard" is one program name after "instead of".
_QUALIFIED = ((re.compile(r"\b(?:phenix\.)?(?:voyager|phasertng)\.picard\b",
                          re.I), "picard"),
              (re.compile(r"\bphenix\.phaser\b(?![-_.]?(?:voyager|tng))",
                          re.I), "phaser"))


def _prefers(first, second, window):
  """One program chosen over the other, in one clause: "prefer phaser over
  picard", "phaser in place of picard", "replace picard with phaser",
  "switch from picard to phaser".  window: the most filler words between
  the first program and "over"."""
  return re.compile(
    first + r"(?:\s+" + _FILLER + r"){0,%d}?\s+(?:over|in\s+place\s+of)\s+"
    % window +
    r"(?:the\s+)?" + second +
    r"|\breplace\s+(?:the\s+)?" + second + r"\s+(?:with|by)\s+(?:the\s+)?"
    + first +
    r"|\bswitch\s+from\s+(?:the\s+)?" + second + r"\s+to\s+(?:the\s+)?"
    + first +
    r"|\bprefer(?:s|red)?\s+(?:the\s+)?" + first + r"\s+to\s+(?:the\s+)?"
    + second, re.I)


def _with_not_with(first, second):
  """One program chosen with "with" and the other rejected directly
  after it: "with phaser, not with picard", "with phaser rather than by
  picard" (not "... picard.out", a file)."""
  return re.compile(
    r"\bwith\s+(?:the\s+)?" + first + r"\s*,?\s*(?:but\s+)?"
    r"(?:not|rather\s+than|instead\s+of)\s+(?:with|by)\s+(?:the\s+)?"
    + second + r"(?!\.\w)", re.I)


# A negation that governs what follows it: "do not switch ...", "I do not
# want to use ...".  It must end the text before the match, apart from
# filler words, so "do not use picard and switch from picard to phaser"
# is not a negated switch.
_GOVERNING_NEGATION = re.compile(
  r"\b(?:not|never|no|without)(?:\s+want(?:\s+to)?)?(?:\s+" + _FILLER +
  r")*\s*$", re.I)


def _negated_match(m, advice):
  return bool(_GOVERNING_NEGATION.search(advice[:m.start()]))


def _unnegated(pattern, advice):
  """True when pattern matches and no negation governs the match
  ("don't switch from picard to phaser" is negated)."""
  return any(not _negated_match(m, advice) for m in pattern.finditer(advice))


def _negated(pattern, advice):
  return any(_negated_match(m, advice) for m in pattern.finditer(advice))



def advice_windows():
  """
  Word windows for reading the advice, from advice_routing in picard's
  programs.yaml entry.

  Returns
  -------
  (int, int, int)
    negation_window_words: the most filler words between a word against
    a program and the program ("not the new fast picard": 3);
    preference_window_words: the most filler words between the first
    program and "over" ("phaser program over picard": 1);
    choice_window_words: the most filler words, after "the", between a
    choosing word and the program ("with the old Phaser": 1).  A missing
    value is 0 (adjacent words only).
  """
  r = _program_entry(PICARD).get("advice_routing") or {}
  return (int(r.get("negation_window_words") or 0),
          int(r.get("preference_window_words") or 0),
          int(r.get("choice_window_words") or 0))


_PATTERNS = {}


def _patterns():
  """The advice patterns for the current word windows (built once per
  set of window sizes)."""
  key = advice_windows()
  if key not in _PATTERNS:
    negation, preference, choice = key
    against = _against(negation)
    wide = _CHOOSING + r"(?:" + _FILLER + r"\s+){0,%d}?" % choice
    # (the name, or "program" after it, ends the request: "with the old
    # Phaser model" and "the old Phaser and AlphaFold models" choose
    # models, "the old Phaser program gave no solution" is an account)
    named = r"(?:\s+(?:program|method|tool))?" + _REQUEST_END
    _PATTERNS[key] = {
      "chosen_phaser": re.compile(_CHOOSING + _PH, re.I),
      "chosen_picard": re.compile(_CHOOSING + _PI, re.I),
      "chosen_phaser_wide": re.compile(wide + _PH + named, re.I),
      "chosen_picard_wide": re.compile(wide + _PI + named, re.I),
      "against_picard": re.compile(against + _PI + "|" + _PI + _AFTER, re.I),
      "against_phaser": re.compile(against + _PH + "|" + _PH + _AFTER, re.I),
      # picard rejected after Phaser by the same word ("do not use
      # Phaser or picard", "avoid Phaser and Voyager")
      "against_both": re.compile(
        against + _PH + r"\s*(?:,|\s(?:or|and|nor))\s+(?:(?:the|with|"
        r"voyager)\s+)*" + _PI, re.I),
      "with_phaser": _with_not_with(_PH, _PI),
      "with_picard": _with_not_with(_PI, _PH),
      "prefer_phaser": _prefers(_PH, _PI, preference),
      "prefer_picard": _prefers(_PI, _PH, preference),
    }
  return _PATTERNS[key]


# A program chosen by a verb: "use phaser", "please run the phaser
# program", "solve it with phaser", "I prefer phaser" (not "we preferred
# phaser before").  With filler words before the name ("with the old
# Phaser program"; _patterns adds them) it counts only when neither
# program is chosen without them and the other program is not named
# at all ("run the old Phaser, or the new picard" stays open); and
# only where the phrase asks for the MR step (see _asked_for), with
# the name, or "program" after it, ending the request.  "phaser or
# picard" leaves the choice open.
_CHOOSING = r"\b(?:use|run|try|choose|pick|select|want|with|using|" \
            r"prefers?)\s+(?:the\s+)?"
# A program named as the MR program, when the other is not named: "MR:
# phaser", "molecular replacement (Phaser)", "phaser for MR", "Phaser MR
# then refine", "Phaser, please".  After "phaser MR" the clause ends or
# goes on to the next step: "Phaser MR failed last time" and "phaser is
# too slow for MR" stay mentions.
_MR = r"(?:\bMR\b|\bmolecular[\s-]+replacement\b)"
_CLAUSE_END = r"(?=\s*(?:$|[.,;:)]|then\b|and\b|first\b|please\b))"
# Words that make a sentence an account of an earlier run, not a
# request: "the previous molecular replacement (Phaser) failed".
_PAST_SENTENCE = re.compile(
  r"\b(?:previous(?:ly)?|earlier|prior|last\s+time|before|already|"
  r"failed|fails|attempted|tried|did\s+not|was|were|has\s+been|"
  r"have\s+been|had|used\s+to)\b", re.I)
_SENTENCE_END = re.compile(r"\.(?!\d)|[;!?\n]")   # (not the "." of 2.5)
# The words of a sentence before a choice that make it a request for
# the MR step: nothing, or "please do MR", "then solve the structure".
_REQUEST_BEFORE = re.compile(
  r"\s*(?:(?:please|then|now|next|and)\s*,?\s+)*"
  r"(?P<verb>(?:do|run|solve|try|perform|carry\s+out)"
  r"(?:\s+(?:the\s+|this\s+)?(?:" + _MR + r"|it|structure|phasing|"
  r"search|step))?\s+)?$", re.I)
# A choice that begins with its own verb, and the end of a request.
_VERB_FIRST = re.compile(r"(?:use|run|try|choose|pick|select)\b", re.I)
# ("the old phaser.out log" names a file: no "." with a letter after it)
_REQUEST_END = (r"(?=\s*(?:$|\.(?!\w)|[;!]|,?\s*(?:and\s+)?then\b|"
                r",?\s*please\b))")
# Words against something, anywhere in the advice before a choice.
_REJECTING_WORD = re.compile(
  r"\b(?:not|never|no|without|avoid(?:ing)?|skip(?:ping)?|refrain|"
  r"rather\s+than|instead\s+of|in\s+place\s+of)\b", re.I)


def _named_as_mr(name):
  return re.compile(
    # ("MR (Phaser), then refine"; not "MR (Phaser) completed without
    # a solution": the name ends its clause)
    _MR + r"\s*[:(=-]\s*(?:the\s+)?" + name +
    r"(?=\s*\)?\s*(?:$|[.,;:]|then\b|and\b|first\b|please\b))" +
    "|" + name + r"\s+(?:for\s+)?(?:the\s+)?" + _MR + _CLAUSE_END +
    "|" + name + r"\s*,?\s*please\b", re.I)


_PHASER_AS_MR = _named_as_mr(_PH)
_PICARD_AS_MR = _named_as_mr(_PI)


def _asked_for(pattern, advice, request=False):
  """True when pattern matches in a sentence that has no word of
  _PAST_SENTENCE (a sentence ends at ".", ";", "!", "?" or a line end,
  not at the "." of a number; the "." of a full program name has been
  taken out by _normalize_advice).  request: the match must also ask
  for the MR step: it begins its sentence with a verb ("Try the old
  phaser"), or follows only words that do (_REQUEST_BEFORE: "Please do
  MR with ...", "Solve the structure with ..."), not "use the model
  generated with ..." or "With the old Phaser, I get ...".  And the
  advice must have no question mark, and no word against anything
  (_REJECTING_WORD) anywhere before the match: where a sentence ends
  is not certain enough ("Do not repeat the old approach, i.e. run MR
  with the old Phaser"; "Use the old Phaser? No, ...")."""
  if request:
    if "?" in advice:
      return False
    advice = advice.replace("\n", " ")   # (a line end ends no request)
  ends = [e.start() for e in _SENTENCE_END.finditer(advice)]
  for m in pattern.finditer(advice):
    start = max([e + 1 for e in ends if e < m.start()] or [0])
    end = min([e for e in ends if e >= m.end()] or [len(advice)])
    if request:
      before = _REQUEST_BEFORE.match(advice[start:m.start()])
      if not before or not (before.group("verb") or
                            _VERB_FIRST.match(m.group(0))):
        continue
      if _REJECTING_WORD.search(advice[:m.start()]):
        continue
    if not _PAST_SENTENCE.search(advice[start:end]):
      return True
  return False


# Advice that is the program's name alone: "Phaser", "phenix.phaser."
_ONLY_PHASER = re.compile(r"\W*" + _PH + r"\W*$", re.I)
_EITHER = re.compile(
  _PH + r"\s+(?:or|and/or|vs\.?|versus)\s+(?:the\s+)?" + _PI + "|" +
  _PI + r"\s+(?:or|and/or|vs\.?|versus)\s+(?:the\s+)?" + _PH, re.I)


def strip_quotes(advice):
  """
  Remove quotes and emphasis marks around words.

  Double quotes, backquotes and asterisks next to a word are removed,
  and single quotes at a word's edge (an apostrophe inside a word
  stays).  Each is replaced by a space.

  Parameters
  ----------
  advice : str
    Advice text, with straight apostrophes.

  Returns
  -------
  str
  """
  advice = re.sub(u"[`*\"\u201c\u201d]+(?=\\w)|(?<=\\w)[`*\"\u201c\u201d]+",
                  " ", advice)
  return re.sub(r"(?<![A-Za-z0-9])'+(?=\w)|(?<=\w)'+(?![A-Za-z0-9])",
                " ", advice)


_FILE_NAMES = {}
_PROGRAM_IN_NAME = re.compile(r"phaser|picard|voyager", re.I)


# Text in quotes that ends as a file name does: a path, which may hold
# spaces ("picard models/beta.pdb")
_QUOTED = re.compile(u"\"[^\"\n]*\"|'[^'\n]*'|`[^`\n]*`|"
                     u"\u201c[^\u201d\n]*\u201d")


def _without_file_names(advice):
  """advice with the program names inside file names replaced by the
  word "file" ("phaser.pdb" -> "file.pdb", "run/picard.1.log" ->
  "run/file.1.log").  A file name is a run of letters, digits and
  "_ . + ~ / \\ -" that ends in "." and one of file_name_extensions
  (advice_routing in picard's programs.yaml entry), the extension
  written as listed or in capitals ("Use Phaser.Log the results" has no
  file name), or text in quotes that ends in such a name ("'picard
  models/beta.pdb'").  The rest of the text, other file names
  included, is unchanged.  With no extensions listed nothing is
  replaced."""
  r = _program_entry(PICARD).get("advice_routing") or {}
  key = tuple(str(e).lstrip(".") for e in
              (r.get("file_name_extensions") or []))
  if not key:
    return advice
  if key not in _FILE_NAMES:
    _FILE_NAMES[key] = re.compile(
      r"[A-Za-z0-9_.+~/\\-]*\.(?:" + "|".join(
        re.escape(e) for e in key + tuple(e.upper() for e in key)) +
      r")(?![A-Za-z0-9])")
  name = _FILE_NAMES[key]

  def _quoted(m):
    inner = m.group(0)[1:-1]
    last = None
    for last in name.finditer(inner):
      pass
    if last is None or last.end() != len(inner.rstrip()):
      return m.group(0)
    return _PROGRAM_IN_NAME.sub("file", m.group(0))
  advice = _QUOTED.sub(_quoted, advice)
  return name.sub(
    lambda m: _PROGRAM_IN_NAME.sub("file", m.group(0)), advice)


def _normalize_advice(advice):
  """Plain words: program names taken out of file names
  (_without_file_names), curly apostrophes made straight, quotes
  around words
  (double, or single at a word's edge; an apostrophe inside a word
  stays) and emphasis marks removed, contractions spelled out ("can't" -> "can not"), "used to use X" read
  as past, full program names shortened."""
  advice = advice.replace(u"\u2019", "'").replace(u"\u2018", "'")
  advice = _without_file_names(advice)
  advice = re.sub(r"\bcan'?t\b|\bcannot\b", "can not", advice, flags=re.I)
  advice = re.sub(r"\bwon'?t\b", "will not", advice, flags=re.I)
  advice = re.sub(r"\b(do|does|did|must|should|could|would|is|are)n'?t\b",
                  r"\1 not", advice, flags=re.I)
  advice = re.sub(r"\bused\s+to\s+(?:use|run|try|prefer)\b", "used",
                  advice, flags=re.I)
  advice = re.sub(r"(?<![A-Za-z0-9])_+(?=[A-Za-z0-9])|"
                  r"(?<=[A-Za-z0-9])_+(?![A-Za-z0-9])", " ", advice)
  advice = strip_quotes(advice)
  for pattern, word in _QUALIFIED:
    advice = pattern.sub(word, advice)
  advice = NEGATED_REJECTION.sub("use", advice)
  return re.sub(r"[ \t]+", " ", advice)


def _choice_without_additions(advice, pat):
  """The choice read from normalized advice by the rules for
  preferences, rejections, choosing words and the MR program named
  (None: open)."""
  if _unnegated(pat["prefer_picard"], advice):
    return PICARD           # "prefer picard over phaser"
  if _unnegated(pat["prefer_phaser"], advice):
    return PHASER           # "replace picard with phaser"
  if _negated(pat["prefer_phaser"], advice):
    return PICARD           # "don't switch from picard to phaser"
  if _negated(pat["prefer_picard"], advice):
    return PHASER
  if pat["against_phaser"].search(advice):
    return PICARD           # "don't use phaser"
  if pat["against_picard"].search(advice):
    return PHASER           # "avoid picard", "phaser instead of picard"
  # a program chosen by a verb, or named as the MR program in a
  # sentence that is no account of an earlier run
  phaser = bool(pat["chosen_phaser"].search(advice)) or \
    _asked_for(_PHASER_AS_MR, advice)
  picard = bool(pat["chosen_picard"].search(advice)) or \
    _asked_for(_PICARD_AS_MR, advice)
  if not _PHASER_WORD.search(advice):
    return PICARD if picard else None   # "run picard at 2.5 A"
  if _EITHER.search(advice):
    return None             # "phaser or picard"
  if not _PICARD_WORD.search(advice):
    if phaser or _ONLY_PHASER.match(advice):
      return PHASER         # "use phaser", "MR: phaser", the word "Phaser"
    return None             # "phaser is too slow": a mention only
  if phaser and not picard:
    return PHASER           # "use phaser. picard failed before"
  if picard and not phaser:
    return PICARD           # "picard, please; phaser failed last time"
  return None


def advice_choice(advice):
  """
  Read which MR program the user's words ask for.

  Parameters
  ----------
  advice : str
    The user's advice text.

  Returns
  -------
  str or None
    PHASER, PICARD, or None when the words leave the choice open.
  """
  if not isinstance(advice, str) or not advice.strip():
    return None
  advice = _normalize_advice(advice)
  pat = _patterns()
  choice = _choice_without_additions(advice, pat)
  if choice is not None:
    return choice
  # Two more readings, only where the rules above leave the choice
  # open, and only in a sentence that asks for the step (_asked_for).
  if _asked_for(pat["with_phaser"], advice, True):
    return PHASER           # "do MR with phaser, not with picard"
  if _asked_for(pat["with_picard"], advice, True):
    return PICARD
  if _PHASER_WORD.search(advice) and _PICARD_WORD.search(advice):
    return None             # (filler words: the other is not named)
  if _asked_for(pat["chosen_phaser_wide"], advice, True):
    return PHASER           # "do MR with the old Phaser program"
  if _asked_for(pat["chosen_picard_wide"], advice, True):
    return PICARD
  return None


# One program named after the other ("Phaser in place of picard"): a
# choice between the two, not a rejection of both.
_COMPARED = re.compile(r"(?:instead\s+of|rather\s+than|in\s+place\s+of)\b",
                       re.I)


def advice_rejects_picard(advice):
  """
  Say whether the user's words reject picard.

  Parameters
  ----------
  advice : str
    The user's advice text.

  Returns
  -------
  bool
    True for "skip picard", "avoid Voyager", "picard must not be used"
    (the rejection patterns of advice_choice) and for picard rejected
    after Phaser by the same word ("do not use Phaser or picard"), not
    for a choice of one program over the other ("Phaser instead of
    picard").
  """
  if not isinstance(advice, str) or not advice.strip():
    return False
  advice = _normalize_advice(advice)
  pat = _patterns()
  return any(not _COMPARED.match(m.group(0))
             for key in ("against_picard", "against_both")
             for m in pat[key].finditer(advice))


def client_supports_picard(session_info):
  """
  Say whether the client declared the voyager_mr capability.

  Parameters
  ----------
  session_info : dict or None
    The request's session_info; reads "client_capabilities".

  Returns
  -------
  bool
  """
  if not session_info:
    return False
  caps = session_info.get("client_capabilities")
  # (a list of names, as command_builder.capability_list reads it: a
  # string that holds the name is not a declaration)
  if not isinstance(caps, (list, tuple)):
    return False
  return VOYAGER_MR_CAPABILITY in caps


def _program_lists(directives):
  """Return (prefer_programs, skip_programs) from directives."""
  wf = (directives or {}).get("workflow_preferences") or {}
  if not isinstance(wf, dict):
    return [], []
  return list(wf.get("prefer_programs") or []), \
    list(wf.get("skip_programs") or [])


def _phaser_settings(directives):
  ps = (directives or {}).get("program_settings") or {}
  if not isinstance(ps, dict):
    return {}
  s = ps.get(PHASER) or {}
  return s if isinstance(s, dict) else {}


def routing_advice(info):
  """
  The advice text the MR program choice is read from.

  The user's own words ("raw_user_advice", protocol v10).  A client
  that declares the voyager_mr capability sends them whenever the user
  gave advice (not a README, which describes a tutorial's method).
  Nothing else is read: the advice as rewritten by the LLM
  ("user_advice") may name phenix.phaser only as an example, which is
  not a request for it.  (For a client without the capability the MR
  program is Phaser, and no advice is read.)

  Parameters
  ----------
  info : dict

  Returns
  -------
  str
  """
  return (info or {}).get("raw_user_advice") or ""


def phaser_requested(info):
  """
  Say whether MR is to run with Phaser rather than picard.

  True when Phaser is the program asked for (explicit_program), when
  the directives prefer Phaser and not picard or skip picard and not
  Phaser, when the advice chooses Phaser (advice_choice), and, with no
  choice of program, when the directives carry a Phaser setting that
  picard does not take.

  Parameters
  ----------
  info : dict
    Keys read: "explicit_program", "directives", "raw_user_advice"
    (see routing_advice).

  Returns
  -------
  bool
  """
  info = info or {}
  explicit = info.get("explicit_program")
  if explicit == PHASER:
    return True
  if explicit == PICARD:
    return False
  prefer, skip = _program_lists(info.get("directives"))
  if PHASER in prefer and PICARD not in prefer:
    return True
  if PICARD in skip and PHASER not in skip:
    return True
  # A user who names picard (above, in prefer_programs, or in the advice)
  # keeps it: settings it does not take are left out of its command
  # (strict_strategy_flags), not read as a request for Phaser.
  # prefer_programs with both MR programs is no choice between them (a
  # plan's MR stage lists both).
  if PICARD in prefer and PHASER not in prefer:
    return False
  choice = advice_choice(routing_advice(info))
  if choice == PICARD:
    return False
  if choice == PHASER:
    return True
  carries = picard_carries()
  if any(picard_setting_name(k) not in carries
         for k in _phaser_settings(info.get("directives"))):
    return True
  return False


def phaser_skip_ends_mr(info):
  """
  Say whether a skip of Phaser is a skip of MR altogether.

  True when both MR programs are skipped (picard by a directive or by
  the user's words: advice_rejects_picard), and when Phaser is skipped in
  a request for experimental phasing without MR-SAD
  (workflow_preferences use_experimental_phasing and not use_mr_sad:
  "experimental phasing, not molecular replacement"), unless picard is
  the explicit program or is in prefer_programs without Phaser.  Otherwise a skip of
  Phaser leaves picard to a client that can run it.

  Parameters
  ----------
  info : dict
    Keys read: "explicit_program", "directives", "raw_user_advice".

  Returns
  -------
  bool
  """
  info = info or {}
  prefer, skip = _program_lists(info.get("directives"))
  if PHASER not in skip:
    return False
  if PICARD in skip:
    return True
  if info.get("explicit_program") == PICARD or (
      PICARD in prefer and PHASER not in prefer):
    return False
  if advice_rejects_picard(routing_advice(info)):
    return True
  wf = (info.get("directives") or {}).get("workflow_preferences") or {}
  return bool(wf.get("use_experimental_phasing")) and \
    not wf.get("use_mr_sad")


def mr_program(info):
  """
  Return the MR program for this request.

  Parameters
  ----------
  info : dict
    Keys read: "client_capabilities", "explicit_program", "directives",
    "raw_user_advice".

  Returns
  -------
  str
    PICARD or PHASER.
  """
  if not routing_enabled():
    return PHASER
  if not client_supports_picard(info):
    return PHASER
  if phaser_requested(info):
    return PHASER
  return PICARD


def _reason(info):
  if not routing_enabled():
    return "picard routing is off"
  if not client_supports_picard(info):
    return "client lacks the %s capability" % VOYAGER_MR_CAPABILITY
  if phaser_requested(info):
    return "user asked for Phaser"
  return "client supports picard"


def gate_mr_programs(programs, info):
  """
  Keep at most one of picard and Phaser in a list of programs.

  A list with neither is returned as it is.

  The order of the list is kept: the removed program's place is taken by
  the kept one unless that is already in the list.

  Parameters
  ----------
  programs : list of str
  info : dict
    As for mr_program.

  Returns
  -------
  tuple
    (programs, note): the new list, and one line for the debug log, or
    None when nothing changed.
  """
  if not programs:
    return programs, None
  keep = mr_program(info)
  if keep == PICARD:
    drop = PHASER
  else:
    drop = PICARD
  if drop not in programs:
    return programs, None
  result = []
  for p in programs:
    if p == drop:
      if keep not in programs and keep not in result:
        result.append(keep)
    elif not (p == keep and keep in result):
      result.append(p)
  note = "MR routing: %s replaced by %s (%s)" % (drop, keep, _reason(info))
  return result, note


def gate_program(program, info):
  """
  Map one chosen program through the gate.

  Parameters
  ----------
  program : str
  info : dict
    As for mr_program.

  Returns
  -------
  tuple
    (program, note): the program to run, and one line for the debug log,
    or None when it is unchanged.
  """
  if program not in (PICARD, PHASER):
    return program, None
  keep = mr_program(info)
  if program == keep:
    return program, None
  return keep, "MR routing: %s replaced by %s (%s)" % (
    program, keep, _reason(info))
