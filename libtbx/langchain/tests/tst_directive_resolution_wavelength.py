"""A resolution the user gave is kept when it looks like a wavelength.

validate_directives (agent/directive_extractor.py) removes a resolution
that equals a wavelength in the same directives, because a language
model can copy the wavelength into the resolution.  It is given the
user's text (user_advice) so that a value the text gives as the
resolution is kept.  A resolution below 1.2 A is removed, as before,
unless the text gives it as the resolution.

Cases:
  - text "resolution 0.98", directives with wavelength 0.98: kept
  - text "wavelength 0.98", directives with resolution 0.98 and
    wavelength 0.98: resolution removed
  - text "wavelength 0.9792", directives with resolution 0.9792 and no
    wavelength: resolution removed (below 1.2 A)
  - a resolution the text rejects ("do not use resolution 0.98") does
    not keep the value
  - a number with an exponent is read whole ("0.98e1" is 9.8)
  - resolution 1.1, 1.0 or 0.9 with no wavelength: kept if the text
    gives it, removed otherwise
  - a resolution of 0 or below: removed
  - no text given (the call of earlier code): a resolution equal to a
    wavelength is removed
  - the tolerance of "equal" is the argument
    resolution_wavelength_tolerance
  - language-model path (extract_directives, with a stand-in for the
    model call): the validator is given user_advice and raw_advice
  - raw_advice (the text as the user wrote it), when given, alone
    decides which values are given as the resolution, also when it
    mentions none; user_advice is read only without raw_advice
  - "do not set resolution to 0.98" and like wordings reject the value
  - rules-only path: a later match of a wording is taken when the first
    is not acceptable ("resolution is 0; use resolution 2.5")
  - rules-only path (extract_directives_simple): "resolution 0.9" is
    kept; "resolution 0.98" is kept when the text also has
    "wavelength=0.98"; a number that follows "wavelength=" is not
    taken as the resolution
"""
import copy
import os
import re
import sys
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
if PARENT not in sys.path:
  sys.path.insert(0, PARENT)

from agent import directive_extractor as de


def _settings(result):
  return result.get("program_settings", {})


def _validate(directives, **kw):
  """Run validate_directives on a copy; return (result, log lines)."""
  logs = []
  result = de.validate_directives(
    copy.deepcopy(directives), logs.append, **kw)
  return result, logs


LLM_RES_AND_WAVELENGTH = {"program_settings": {
  "default": {"resolution": 0.98},
  "phenix.autosol": {"wavelength": 0.98}}}


def test_text_gives_resolution_equal_to_wavelength_kept():
  text = "Solve by SAD. Use resolution 0.98; the wavelength is 0.98."
  result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
  ps = _settings(result)
  assert ps.get("default", {}).get("resolution") == 0.98, (
    "text %r gives 0.98 as the resolution; expected it kept, got "
    "program_settings %r (log %r)" % (text, ps, logs))
  assert ps.get("phenix.autosol", {}).get("wavelength") == 0.98, (
    "wavelength 0.98 expected unchanged, got %r" % ps)


def test_text_gives_only_wavelength_resolution_removed():
  text = "Solve by SAD, wavelength 0.98"
  result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
  ps = _settings(result)
  assert "default" not in ps, (
    "text %r gives 0.98 only as the wavelength; expected the "
    "resolution removed, got program_settings %r" % (text, ps))
  assert ps.get("phenix.autosol", {}).get("wavelength") == 0.98, (
    "wavelength 0.98 expected unchanged, got %r" % ps)
  removal = [m for m in logs if "Removing resolution=0.98" in m]
  assert len(removal) == 1 and "matches wavelength=0.98" in removal[0], (
    "expected one log line for the removal that names the wavelength, "
    "got %r" % logs)


def test_wavelength_only_in_text_resolution_removed():
  # no wavelength setting in the directives: the text names the value
  # as the wavelength, in user_advice or in raw_advice
  d = {"program_settings": {"default": {"resolution": 0.9792}}}
  text = "SAD data collected at wavelength 0.9792 A. Solve the structure."
  for kw in ({"user_advice": text}, {"raw_advice": text},
             {"user_advice": "Solve the structure.", "raw_advice": text}):
    result, logs = _validate(d, **kw)
    assert "default" not in _settings(result), (
      "text gives 0.9792 only as the wavelength (%r); expected the "
      "resolution removed, got %r" % (kw, _settings(result)))
    assert any("X-ray wavelength range" in m for m in logs), logs
  # the text gives it as the resolution too: kept
  text = "Use resolution 0.9792; the wavelength is 0.9792."
  result, logs = _validate(d, user_advice=text)
  assert _settings(result).get("default", {}).get(
    "resolution") == 0.9792, (_settings(result), logs)
  # a wavelength of 1.2 A or more that only the text gives removes no
  # resolution (as before the change)
  d = {"program_settings": {"default": {"resolution": 1.54}}}
  for text in ("wavelength 1.54", "Cu wavelength 1.54; data to 1.54 A"):
    result, logs = _validate(d, user_advice=text)
    assert _settings(result).get("default", {}).get(
      "resolution") == 1.54, (text, _settings(result), logs)


def test_wavelength_number_before_resolution_word_removed():
  # "0.98 A resolution" here is the end of "wavelength=0.98 A" followed
  # by the word resolution: the number is the wavelength's.
  for start in ("wavelength=0.98", "wavelength: 0.98", "wavelength 0.98",
                "wavelength of 0.98", "Wavelength is 0.98"):
    text = start + " A resolution cutoff to be chosen by the program"
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert "default" not in ps, (
      "in %r the number 0.98 is the wavelength's; expected the "
      "resolution removed, got %r" % (text, ps))


def test_text_gives_resolution_with_other_wordings_kept():
  for text in ("resolution=0.98, wavelength=0.98",
               "resolution: 0.98 and wavelength 0.98",
               "resolution of 0.98 at wavelength 0.98",
               "resolution is 0.98; wavelength 0.98",
               "Cut the resolution to 0.98; wavelength 0.98",
               "resolution limit 0.98, wavelength 0.98",
               "wavelength 0.98. Data to 0.98 A resolution",
               "Wavelength 0.98. Refine at resolution 0.98.",
               "resolution 2.0 for phasing and resolution 0.98 for "
               "refinement; wavelength 0.98"):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert ps.get("default", {}).get("resolution") == 0.98, (
      "text %r gives 0.98 as the resolution; expected it kept, got %r "
      "(log %r)" % (text, ps, logs))


def test_text_gives_another_resolution_removed():
  # The text gives 2.5 as the resolution, so 0.98 is not the user's.
  text = "resolution 2.5, wavelength 0.98"
  result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
  ps = _settings(result)
  assert "default" not in ps, (
    "text %r gives 2.5, not 0.98, as the resolution; expected 0.98 "
    "removed, got %r" % (text, ps))


def test_rejected_resolution_in_text_does_not_keep():
  # The text rejects 0.98 as the resolution, so it does not protect
  # the 0.98 of the directives.
  for text in ("Do not use resolution 0.98; use resolution 2.5; "
               "wavelength 0.98",
               "Don't use resolution 0.98. wavelength 0.98",
               "Do not use a resolution of 0.98; wavelength 0.98",
               "don't use a resolution of 0.98; wavelength 0.98",
               "wavelength 0.98, not a resolution of 0.98",
               "do not use any resolution limit 0.98; wavelength 0.98",
               "do not use an 0.98 A resolution cutoff; wavelength 0.98",
               "never use the resolution 0.98; wavelength 0.98",
               "Without resolution 0.98; wavelength 0.98",
               "skip any resolution limit 0.98; wavelength 0.98",
               "avoid an 0.98 A resolution cutoff; wavelength 0.98",
               "wavelength 0.98, not 0.98 A resolution"):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert "default" not in ps, (
      "text %r rejects 0.98 as the resolution; expected the resolution "
      "equal to the wavelength removed, got %r" % (text, ps))


def test_article_without_rejection_keeps():
  for text in ("use a resolution of 0.98; wavelength 0.98",
               "choose a resolution of 0.98; wavelength 0.98"):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert ps.get("default", {}).get("resolution") == 0.98, (
      "text %r gives 0.98 as the resolution; expected it kept, got %r "
      "(log %r)" % (text, ps, logs))


def test_number_with_exponent_read_whole():
  # 0.98e1 is 9.8, so the text does not give 0.98 as the resolution.
  for text in ("resolution=0.98e1; wavelength=0.98",
               "resolution 0.98E+1; wavelength=0.98",
               "resolution 0.98e-1; wavelength=0.98"):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert "default" not in ps, (
      "text %r does not give 0.98 as the resolution; expected the "
      "resolution equal to the wavelength removed, got %r" % (text, ps))
  # 9.8e-1 is 0.98.
  text = "resolution 9.8e-1; wavelength=0.98"
  result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
  ps = _settings(result)
  assert ps.get("default", {}).get("resolution") == 0.98, (
    "text %r gives 0.98 as the resolution; expected it kept, got %r "
    "(log %r)" % (text, ps, logs))
  # The 1 of "2.5e1 A resolution" is an exponent: the text gives 25,
  # not 1.0, and a number with an exponent before the unit is read
  # ("2.5e0 A resolution" gives 2.5).
  assert de._resolution_mentions_in_text(
    "data to 2.5e0 A resolution") == ([2.5], [])
  assert de._resolution_mentions_in_text(
    "data to 2.5e1 A resolution") == ([25.0], [])
  # Numbers that count the wavelengths remove no resolution
  d = {"program_settings": {"phenix.autosol": {"resolution": 3.0}}}
  text = ("MAD data: wavelength 1 is the peak, wavelength 2 the "
    "inflection, wavelength 3 the remote. Use data to 3 A.")
  result, logs = _validate(d, user_advice=text)
  assert _settings(result)["phenix.autosol"]["resolution"] == 3.0, (
    text, _settings(result))
  # "resolution cutoff of" and "resolution limit of" give the value
  for text in ("Use a resolution cutoff of 2.0 A; wavelength 2.0",
               "high resolution limit of 2.0; wavelength=2.0"):
    assert de._resolution_mentions_in_text(text) == ([2.0], []), text
  # Lower case can change the length of a text; the rejection is
  # still found at the right place.
  assert de._resolution_mentions_in_text(
    "Data from \u0130stanbul: do not use resolution 0.98") == ([], [0.98])
  d = {"program_settings": {
    "default": {"resolution": 1.0},
    "phenix.autosol": {"wavelength": 1.0}}}
  text = "data to 2.5e1 A resolution; wavelength 1.0"
  result, logs = _validate(d, user_advice=text)
  assert "default" not in _settings(result), (
    "text %r does not give 1.0 as the resolution; expected the "
    "resolution equal to the wavelength removed, got %r"
    % (text, _settings(result)))
  # A letter that is not an exponent leaves the number as it is.
  for text in ("resolution 0.98eV; wavelength 0.98",
               "resolution 0.98A; wavelength 0.98"):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert ps.get("default", {}).get("resolution") == 0.98, (
      "text %r gives 0.98 as the resolution; expected it kept, got %r "
      "(log %r)" % (text, ps, logs))


def test_rules_only_number_with_exponent():
  for text, expected in (
      ("resolution=0.25e1, refine the model", 2.5),
      ("resolution 25e-1, refine the model", 2.5),
      ("resolution 2.5eV data, refine the model", 2.5),
      ("data to 2.5e1 A resolution, refine the model", None),
      ("resolution=0.98e2, refine the model", None)):
    result = de.extract_directives_simple(text, raw_advice=text)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (
      "rules-only path, text %r: expected resolution %r, got "
      "program_settings %r" % (text, expected, _settings(result)))


def test_malformed_number_in_text():
  for text in ("resolution .; wavelength 0.98",
               "resolution 0..98; wavelength 0.98",
               "resolution 0.9.8e1; wavelength 0.98"):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert ps == {"phenix.autosol": {"wavelength": 0.98}}, (
      "text %r gives no number as the resolution; expected the "
      "resolution equal to the wavelength removed, got %r" % (text, ps))


def test_non_positive_resolution_removed():
  for res in (0, -1, -0.5):
    for kw in ({}, {"user_advice": "resolution %s" % res}):
      d = {"program_settings": {
        "phenix.refine": {"resolution": res, "anisotropic_adp": True}}}
      result, logs = _validate(d, **kw)
      ps = _settings(result)
      assert ps == {"phenix.refine": {"anisotropic_adp": True}}, (
        "resolution %s (call arguments %r) is not positive; expected "
        "only it removed, got %r" % (res, kw, ps))
      removal = [m for m in logs if "Removing resolution=" in m]
      assert (len(removal) == 1 and
              "not a positive number" in removal[0] and
              "phenix.refine" in removal[0]), (
        "resolution %s: expected one log line for the removal with "
        "the reason and the program, got %r" % (res, logs))
  # A resolution of 0 is removed once, also when a wavelength in the
  # directives has a value within the default tolerance.
  d = {"program_settings": {
    "default": {"resolution": 0},
    "phenix.autosol": {"wavelength": 0.001}}}
  result, logs = _validate(d)
  removal = [m for m in logs if "Removing resolution=" in m]
  assert ("default" not in _settings(result) and len(removal) == 1 and
          "not a positive number" in removal[0]), (
    "resolution 0 with wavelength 0.001: expected the resolution "
    "removed as not positive, got %r (log %r)"
    % (_settings(result), logs))
  # A small positive value that the text gives is kept.
  d = {"program_settings": {"phenix.refine": {"resolution": 0.01}}}
  result, logs = _validate(d, user_advice="resolution 0.01")
  assert _settings(result) == d["program_settings"], (
    "resolution 0.01 is positive; expected it kept, got %r (log %r)"
    % (_settings(result), logs))


def test_small_resolution_without_wavelength_kept():
  """A resolution below 1.2 A (the range of X-ray wavelengths) is
  kept when the text gives it as the resolution, and removed
  otherwise, as before the change."""
  for res in (1.1, 1.0, 0.9, 1.19):
    for kw, kept in (
        ({"user_advice": "resolution %s" % res}, True),
        ({"raw_advice": "Use data to a resolution of %s A." % res,
          "user_advice": "refine the model"}, True),
        ({}, False),
        ({"user_advice": "refine the model"}, False),
        # the language model's text gives it, the user's own does not
        ({"raw_advice": "Se peak data collected at %s A, resolution 2.1"
          % res, "user_advice": "resolution %s" % res}, False)):
      d = {"program_settings": {"phenix.refine": {"resolution": res}}}
      result, logs = _validate(d, **kw)
      got = _settings(result).get("phenix.refine", {}).get("resolution")
      assert got == (res if kept else None), (
        "resolution %s (call arguments %r): kept should be %s, got "
        "program_settings %r (log %r)"
        % (res, kw, kept, _settings(result), logs))
  # the limit is an argument; 1.2 itself is kept
  d = {"program_settings": {"phenix.refine": {"resolution": 1.1}}}
  result = de.validate_directives(
    d, wavelength_like_resolution_below=1.0)
  assert _settings(result) == d["program_settings"], result
  d = {"program_settings": {"phenix.refine": {"resolution": 1.2}}}
  assert _settings(de.validate_directives(d)) == d["program_settings"]


def test_no_text_resolution_equal_to_wavelength_removed():
  # The call of earlier code: no user_advice.  Nothing shows that the
  # user gave the value as the resolution, so it is removed as before.
  for call in ("positional", "no_log"):
    d = copy.deepcopy(LLM_RES_AND_WAVELENGTH)
    if call == "positional":
      result = de.validate_directives(d, None)
    else:
      result = de.validate_directives(d)
    ps = _settings(result)
    assert ps == {"phenix.autosol": {"wavelength": 0.98}}, (
      "no text given (%s call): expected the resolution equal to the "
      "wavelength removed and the wavelength kept, got %r" % (call, ps))
  for text in ("", None):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    assert "default" not in _settings(result), (
      "user_advice=%r: expected the resolution equal to the wavelength "
      "removed, got %r" % (text, _settings(result)))


def test_no_text_resolution_differs_from_wavelength_kept():
  d = {"program_settings": {
    "default": {"resolution": 2.0},
    "phenix.autosol": {"wavelength": 0.9792}}}
  result, logs = _validate(d)
  assert _settings(result) == d["program_settings"], (
    "resolution 2.0 and wavelength 0.9792 differ; expected both kept, "
    "got %r" % _settings(result))


def test_tolerance_is_an_argument():
  d = {"program_settings": {
    "phenix.refine": {"resolution": 1.54},
    "phenix.autosol": {"wavelength": 1.5418}}}
  # Default tolerance 0.01: |1.54 - 1.5418| = 0.0018, equal.
  result, logs = _validate(d)
  assert "phenix.refine" not in _settings(result), (
    "default tolerance: resolution 1.54 equals wavelength 1.5418; "
    "expected it removed, got %r" % _settings(result))
  # Tolerance 0.001: not equal, kept.
  result, logs = _validate(d, resolution_wavelength_tolerance=0.001)
  got = _settings(result).get("phenix.refine", {}).get("resolution")
  assert got == 1.54, (
    "tolerance 0.001: resolution 1.54 differs from wavelength 1.5418; "
    "expected it kept, got %r" % _settings(result))
  # Tolerance 0.1: resolution 1.6 is equal to the wavelength, removed.
  d2 = {"program_settings": {
    "phenix.refine": {"resolution": 1.6},
    "phenix.autosol": {"wavelength": 1.5418}}}
  result, logs = _validate(d2)
  got = _settings(result).get("phenix.refine", {}).get("resolution")
  assert got == 1.6, (
    "default tolerance: resolution 1.6 differs from wavelength 1.5418; "
    "expected it kept, got %r" % _settings(result))
  result, logs = _validate(d2, resolution_wavelength_tolerance=0.1)
  assert "phenix.refine" not in _settings(result), (
    "tolerance 0.1: resolution 1.6 equals wavelength 1.5418; expected "
    "it removed, got %r" % _settings(result))
  # The same tolerance decides whether the text gives the value:
  # the text has 1.5418 as resolution, the directives have 1.54.
  text = "resolution 1.5418, wavelength 1.5418"
  result, logs = _validate(d, user_advice=text)
  got = _settings(result).get("phenix.refine", {}).get("resolution")
  assert got == 1.54, (
    "default tolerance, text %r: resolution 1.54 expected kept, got %r"
    % (text, _settings(result)))
  result, logs = _validate(d2, user_advice=text,
                           resolution_wavelength_tolerance=0.1)
  got = _settings(result).get("phenix.refine", {}).get("resolution")
  assert got == 1.6, (
    "tolerance 0.1, text %r: resolution 1.6 expected kept, got %r"
    % (text, _settings(result)))
  result, logs = _validate(
    {"program_settings": {
      "phenix.refine": {"resolution": 1.5415},
      "phenix.autosol": {"wavelength": 1.5418}}},
    user_advice="resolution 1.54, wavelength 1.5418",
    resolution_wavelength_tolerance=0.001)
  assert "phenix.refine" not in _settings(result), (
    "tolerance 0.001: the text gives 1.54, the directives 1.5415 "
    "(equal to the wavelength 1.5418); expected it removed, got %r"
    % _settings(result))


def test_rules_only_small_resolution_kept():
  for text, expected in (
      ("resolution 0.9, refine the model", 0.9),
      ("The resolution is 0.9, refine the model", 0.9),
      ("Cut the resolution to 0.9, refine the model", 0.9),
      ("Refine at atomic resolution, resolution=1.0", 1.0),
      ("resolution 1.1, refine the model", 1.1),
      ("This is a 0.95 A resolution dataset", 0.95),
      ("resolution 1.5, refine the model", 1.5)):
    logs = []
    result = de.extract_directives_simple(text, logs.append, raw_advice=text)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (
      "rules-only path, text %r: expected resolution %s, got "
      "program_settings %r (log %r)"
      % (text, expected, _settings(result), logs))


def test_rules_only_number_ending_a_sentence():
  for text, expected in (("The resolution is 2.5.", 2.5),
                         ("Refine at resolution 2.5. Then validate.", 2.5),
                         ("resolution=3.", 3.0)):
    result = de.extract_directives_simple(text, raw_advice=text)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (text, got, _settings(result))


def test_rules_only_rejected_resolution_not_taken():
  for text, expected in (
      ("Do not set resolution to 0.98. resolution 2.0", 2.0),
      ("do not use a resolution of 0.98; resolution=2.5", 2.5),
      # "change" rejects only in "resolution to X"
      ("Do not change resolution to 0.98; use resolution 2.5.", 2.5),
      ("Do not change the resolution 2.0 cutoff.", 2.0),
      ("Don't change resolution 2.0; refine.", 2.0),
      ("never use resolution 0.98", None),
      ("set resolution to 1.5", 1.5)):
    result = de.extract_directives_simple(text, raw_advice=text)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (text, got, _settings(result))


def test_rules_only_limits_of_resolution():
  for text in ("resolution 0, refine the model",
               "resolution 25, refine the model"):
    result = de.extract_directives_simple(text, raw_advice=text)
    assert "resolution" not in _settings(result).get("default", {}), (
      "rules-only path, text %r: a resolution of 0 or above 20 is not "
      "taken; got %r" % (text, _settings(result)))
  result = de.extract_directives_simple(
    "resolution 20, refine the model")
  got = _settings(result).get("default", {}).get("resolution")
  assert got == 20.0, (
    "rules-only path: resolution 20 expected kept, got %r"
    % _settings(result))


def test_rules_only_resolution_equal_to_wavelength_kept():
  for text in ("Use resolution 0.98 for refinement. wavelength=0.98",
               "wavelength=0.98, resolution 0.98",
               "Use resolution 1.54 for refinement. wavelength=1.5418 "
               "for the SAD data"):
    expected = 1.54 if "1.54" in text else 0.98
    logs = []
    result = de.extract_directives_simple(text, logs.append, raw_advice=text)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (
      "rules-only path, text %r gives %s as the resolution; expected "
      "it kept, got program_settings %r (log %r)"
      % (text, expected, _settings(result), logs))


def test_rules_only_wavelength_number_not_taken_as_resolution():
  text = "wavelength=0.98 A resolution cutoff to be chosen by the program"
  result = de.extract_directives_simple(text, raw_advice=text)
  assert "resolution" not in _settings(result).get("default", {}), (
    "rules-only path, text %r: 0.98 is the wavelength's number; "
    "expected no resolution, got %r" % (text, _settings(result)))
  # Every wavelength in the text is looked at, not the first only.
  for text in ("wavelength=1.54; wavelength=1.54 A resolution cutoff to "
               "be chosen by the program",
               "wavelength=0.9792, wavelength 1.54 A resolution cutoff "
               "to be chosen by the program"):
    result = de.extract_directives_simple(text, raw_advice=text)
    assert "resolution" not in _settings(result).get("default", {}), (
      "rules-only path, text %r: 1.54 is the second wavelength's "
      "number; expected no resolution, got %r"
      % (text, _settings(result)))
  # The wording "resolution limit X" is tried before "X A resolution",
  # so 2.5 is taken and 0.98 is not looked at.
  text = "wavelength=0.98 A resolution limit 2.5"
  result = de.extract_directives_simple(text, raw_advice=text)
  got = _settings(result).get("default", {}).get("resolution")
  assert got == 2.5, (
    "rules-only path, text %r: expected resolution 2.5, got %r"
    % (text, _settings(result)))


def test_unit_in_brackets_before_the_wavelength_number():
  # "Wavelength (A): 0.9795" on the line of the resolution: 0.9795 is
  # the wavelength's number, so 1.8 is the resolution
  for text in ("Resolution: 1.8 A Wavelength (A): 0.9795",
               "resolution 1.8 A wavelength (A) 0.9795",
               "Resolution: 1.8 A Wavelength (Angstrom) = 0.9795"):
    for kw in ({}, {"raw_advice": text}):
      result = de.extract_directives_simple(text, **kw)
      got = _settings(result).get("default", {}).get("resolution")
      assert got == 1.8, (text, kw, got, _settings(result))


def test_dash_before_a_number_is_read_as_a_dash():
  # A "-" before a number is the dash of a range, the mark of a list
  # item or punctuation; the number after it is read.
  for text, expected in (
      ("data from 50-2.1 A resolution", 2.1),
      ("data from 50 -2.1 A resolution", 2.1),
      ("data from 50 - 2.1 A resolution", 2.1),
      ("- 2.5 A resolution data", 2.5)):
    result = de.extract_directives_simple(text, raw_advice=text)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (text, got, _settings(result))


def test_line_break_ends_a_wavelength_wording():
  # A resolution with its unit, then a line that starts with the word
  # "wavelength": the number is the resolution, not the wavelength's.
  for text, expected in (
      ("Resolution: 2.5 A\nWavelength (A): 0.9795", 2.5),
      ("Resolution 1.9 A\nWavelength unknown", 1.9),
      ("Resolution: 2.0 \u00c5\nWavelength used was 0.98 \u00c5", 2.0),
      ("1.8 A resolution 2.2\nwavelength: see header", 2.2)):
    for kw in ({}, {"raw_advice": text}):
      result = de.extract_directives_simple(text, **kw)
      got = _settings(result).get("default", {}).get("resolution")
      assert got == expected, (
        "rules-only path %r, text %r: expected resolution %s, got %r"
        % (kw, text, expected, _settings(result)))
  # the validator keeps a small resolution given this way
  text = "Resolution: 1.1 A\nWavelength (A): 0.9795"
  directives = {"program_settings": {
    "default": {"resolution": 1.1, "wavelength": 0.9795}}}
  logs = []
  result = de.validate_directives(
    directives, logs.append, user_advice=text, raw_advice=text)
  got = _settings(result).get("default", {}).get("resolution")
  assert got == 1.1, (
    "text %r gives 1.1 as the resolution; expected it kept, got %r "
    "(log %r)" % (text, _settings(result), logs))
  # on one line the number before the word is still the wavelength's
  text = "high resolution 0.98 A wavelength dataset to 1.6 A resolution"
  result = de.extract_directives_simple(text, raw_advice=text)
  got = _settings(result).get("default", {}).get("resolution")
  assert got == 1.6, (
    "text %r: expected resolution 1.6, got %r" % (text, _settings(result)))


def test_rules_only_without_raw_advice_wavelength_value_not_taken():
  # Without raw_advice (the text can be one a language model wrote), a
  # resolution equal to the number after "wavelength=" or "wavelength:"
  # is not taken, as before the change.
  for text in ("wavelength=1.54, resolution 1.54",
               "resolution: 1.54 wavelength: 1.54",
               "wavelength: 1.5418 resolution 1.54"):
    result = de.extract_directives_simple(text)
    assert "resolution" not in _settings(result).get("default", {}), (
      "rules-only path without raw_advice, text %r: expected no "
      "resolution, got %r" % (text, _settings(result)))
  # another value is taken
  text = "wavelength=1.54, resolution 2.5"
  result = de.extract_directives_simple(text)
  got = _settings(result).get("default", {}).get("resolution")
  assert got == 2.5, (
    "text %r: expected resolution 2.5, got %r" % (text, _settings(result)))


def test_wordings_that_are_no_rejection_and_no_number():
  # "or not" is no rejection; a number with "x" right after it is a
  # factor, not a resolution.
  for text, expected in (
      ("Check whether or not resolution 2.0 is enough", 2.0),
      ("The resolution is 2x better than before. Refine.", None),
      ("resolution is 1.5x worse", None),
      ("resolution 2.5A", 2.5), ("resolution 2.5 A", 2.5),
      ("resolution 2.5\u00c5.", 2.5), ("resolution 2.5angstrom", 2.5),
      ("resolution=0.25e1", 2.5), ("resolution 3.", 3.0),
      ("do not use resolution 2.0", None)):
    for kw in ({}, {"raw_advice": text}):
      result = de.extract_directives_simple(text, **kw)
      got = _settings(result).get("default", {}).get("resolution")
      assert got == expected, (
        "rules-only path %r, text %r: expected resolution %r, got %r"
        % (sorted(kw), text, expected, _settings(result)))


RAW_WITH_WAVELENGTH = (
  "Cu K-alpha home source data, wavelength 1.5418 A, data to 2.1 A. "
  "Solve by MR.")
PROCESSED_WITH_WAVELENGTH = (
  "Wavelength: 1.5418 A\nResolution: 1.5418 A\nGoal: solve by MR.")


def test_ollama_fallbacks_are_given_the_users_text():
  # The three fall-backs to the rules for ollama (no reply, a reply
  # that is no JSON, a reply that validation empties) are given the
  # user's text: a wavelength that the processed text calls the
  # resolution is not taken, and a resolution below 1.2 A that the
  # user gave is.
  for reply in ("", "no JSON here",
                '{"program_settings": {"default": {"resolution": -1}}}'):
    saved_call = de._call_llm
    de._call_llm = lambda prompt, provider, model, log: reply
    try:
      result = de.extract_directives(
        PROCESSED_WITH_WAVELENGTH, provider="ollama",
        raw_advice=RAW_WITH_WAVELENGTH)
      assert "resolution" not in _settings(result).get("default", {}), (
        "ollama reply %r: the wavelength was taken as the resolution: %r"
        % (reply, _settings(result)))
      raw = "Refine at resolution 0.98 with wavelength 0.98"
      result = de.extract_directives(
        "Resolution: 0.98 A\nWavelength: 0.98 A", provider="ollama",
        raw_advice=raw)
      got = _settings(result).get("default", {}).get("resolution")
      assert got == 0.98, (
        "ollama reply %r: expected the user's resolution 0.98, got %r"
        % (reply, _settings(result)))
    finally:
      de._call_llm = saved_call
  # the rules themselves, with the two texts
  result = de.extract_directives_simple(
    PROCESSED_WITH_WAVELENGTH, raw_advice=RAW_WITH_WAVELENGTH)
  assert "resolution" not in _settings(result).get("default", {}), (
    "got %r" % _settings(result))
  # the wavelength only in the user's text: the processed text calls it
  # the resolution, and it is not taken
  result = de.extract_directives_simple(
    "Resolution: 1.5418 A\nGoal: solve by MR.",
    raw_advice=RAW_WITH_WAVELENGTH)
  assert "resolution" not in _settings(result).get("default", {}), (
    "wavelength only in the user's text: got %r" % _settings(result))
  # the two limits are arguments here too, and passed on to the
  # validator: with 0.9 as the limit, 1.0 is no wavelength-like value
  for kw, expected in (({}, None),
                       ({"wavelength_like_resolution_below": 0.9}, 1.0)):
    result = de.extract_directives_simple(
      "Resolution: 1.0 A", raw_advice="data to 2 A", **kw)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (kw, _settings(result))
  # the user gives the value as the resolution too: it is taken
  raw = "wavelength 1.5418 A, resolution 1.5418 A"
  result = de.extract_directives_simple(
    PROCESSED_WITH_WAVELENGTH, raw_advice=raw)
  got = _settings(result).get("default", {}).get("resolution")
  assert got == 1.5418, "got %r" % _settings(result)


LLM_RESPONSE = (
  '{"program_settings": {"default": {"resolution": 0.98}, '
  '"phenix.autosol": {"wavelength": 0.98}}}')


def _extract_with_stand_in(user_advice, **kw):
  """extract_directives with a stand-in for the language-model call.

  Returns (directives, log lines, texts given to validate_directives:
  a list of (user_advice, raw_advice)).
  """
  logs = []
  texts = []
  saved_call = de._call_llm
  saved_validate = de.validate_directives
  def stand_in_call(prompt, provider, model, log):
    return LLM_RESPONSE
  def recording_validate(directives, log=None, **kwargs):
    texts.append((kwargs.get("user_advice"), kwargs.get("raw_advice")))
    return saved_validate(directives, log, **kwargs)
  de._call_llm = stand_in_call
  de.validate_directives = recording_validate
  try:
    result = de.extract_directives(
      user_advice, provider="stand_in", log_func=logs.append, **kw)
  finally:
    de._call_llm = saved_call
    de.validate_directives = saved_validate
  return result, logs, texts


def test_llm_path_text_gives_resolution_kept():
  text = "Solve the structure by SAD at resolution 0.98, wavelength 0.98"
  result, logs, texts = _extract_with_stand_in(text)
  ps = _settings(result)
  assert ps.get("default", {}).get("resolution") == 0.98, (
    "language-model path, text %r gives 0.98 as the resolution; "
    "expected it kept, got %r (log %r)" % (text, ps, logs))
  assert texts == [(text, None)], (
    "validate_directives expected to be given the text once and no "
    "raw_advice, got %r" % texts)


def test_llm_path_text_gives_only_wavelength_removed():
  text = "Solve the structure by SAD, the wavelength is 0.98"
  result, logs, texts = _extract_with_stand_in(text)
  ps = _settings(result)
  assert "resolution" not in ps.get("default", {}), (
    "language-model path, text %r gives 0.98 only as the wavelength; "
    "expected the resolution removed, got %r" % (text, ps))
  assert ps.get("phenix.autosol", {}).get("wavelength") == 0.98, (
    "wavelength 0.98 expected kept, got %r" % ps)


def test_llm_path_raw_advice_gives_resolution_kept():
  # The user's own text (raw_advice) gives the resolution; the
  # processed text (user_advice) has only the wavelength.
  raw = "SAD phasing please, resolution 0.98"
  processed = "Goal: solve the structure by SAD. Wavelength: 0.98"
  result, logs, texts = _extract_with_stand_in(processed, raw_advice=raw)
  ps = _settings(result)
  assert ps.get("default", {}).get("resolution") == 0.98, (
    "raw_advice %r gives 0.98 as the resolution; expected it kept, "
    "got %r (log %r)" % (raw, ps, logs))
  assert texts == [(processed, raw)], (
    "validate_directives expected to be given user_advice and "
    "raw_advice, got %r" % texts)
  # And the other way round: the user's own text says nothing about a
  # resolution, so the one in the processed text (which the language
  # model can have written) does not keep a value equal to the
  # wavelength.
  result, logs, texts = _extract_with_stand_in(raw, raw_advice=processed)
  ps = _settings(result)
  assert ps.get("default", {}).get("resolution") is None, (
    "only user_advice %r gives 0.98 as the resolution; expected it "
    "removed, got %r (log %r)" % (raw, ps, logs))


RAW_AND_PROCESSED = (
  # (raw_advice, user_advice, is 0.98 kept, why)
  ("Use resolution 2.5; wavelength 0.98",
   "resolution 0.98; wavelength 0.98", False,
   "the raw text gives 2.5, so the processed text is not read"),
  ("Do not use resolution 0.98; wavelength 0.98",
   "resolution 0.98; wavelength 0.98", False,
   "the raw text rejects 0.98, so the processed text is not read"),
  ("Do not use resolution 3.5; wavelength 0.98",
   "resolution 0.98; wavelength 0.98", False,
   "the raw text rejects a resolution, so the processed text is not read"),
  ("Solve by SAD; wavelength 0.98",
   "resolution 0.98; wavelength 0.98", False,
   "the raw text says nothing about a resolution, and the processed "
   "text is not read"),
  ("Solve by SAD, wavelength 0.98",
   "Resolution: 0.98 A", False,
   "only the processed text gives a resolution"),
  ("Use resolution 0.98; wavelength 0.98",
   "Goal: SAD. wavelength 0.98", True,
   "the raw text gives 0.98"),
  ("Use resolution 0.98; wavelength 0.98",
   "Do not use resolution 0.98; wavelength 0.98", True,
   "the raw text gives 0.98; the processed text is not read"),
  ("Solve by SAD; wavelength 0.98",
   "Goal: SAD. wavelength 0.98", False,
   "neither text gives 0.98 as the resolution"),
)


def test_raw_advice_alone_decides():
  for raw, processed, kept, why in RAW_AND_PROCESSED:
    result, logs = _validate(LLM_RES_AND_WAVELENGTH,
                             user_advice=processed, raw_advice=raw)
    got = _settings(result).get("default", {}).get("resolution")
    assert (got == 0.98) == kept and got in (0.98, None), (
      "raw_advice %r, user_advice %r (%s): expected resolution 0.98 %s, "
      "got program_settings %r"
      % (raw, processed, why, "kept" if kept else "removed",
         _settings(result)))
    # The same through extract_directives.
    result, logs, texts = _extract_with_stand_in(
      processed, raw_advice=raw)
    got = _settings(result).get("default", {}).get("resolution")
    assert (got == 0.98) == kept and got in (0.98, None), (
      "language-model path, raw_advice %r, user_advice %r (%s): "
      "expected resolution 0.98 %s, got program_settings %r"
      % (raw, processed, why, "kept" if kept else "removed",
         _settings(result)))


def test_negator_and_verb_before_resolution_rejects():
  verbs = ("use", "set", "apply", "take", "cut", "truncate", "limit",
           "choose", "pick", "want", "need")
  texts = ["Do not %s resolution 0.98; wavelength 0.98" % v for v in verbs]
  texts += [
    "Do not set resolution to 0.98; wavelength 0.98",
    "don't set the resolution to 0.98; wavelength 0.98",
    "never apply a resolution of 0.98; wavelength 0.98",
    "do not pick an 0.98 A resolution cutoff; wavelength 0.98",
    "do not choose any resolution limit 0.98; wavelength 0.98",
    "we cannot set resolution to 0.98; wavelength 0.98",
    "we cannot use resolution 0.98; wavelength 0.98",
    "no need resolution 0.98; wavelength 0.98",
    "without set resolution 0.98; wavelength 0.98"]
  for text in texts:
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert "default" not in ps, (
      "text %r rejects 0.98 as the resolution; expected the resolution "
      "equal to the wavelength removed, got %r" % (text, ps))
    assert de._resolution_mentions_in_text(text) == ([], [0.98]), (
      "text %r: expected 0.98 read as a rejected resolution, got "
      "(given, rejected) = %r"
      % (text, de._resolution_mentions_in_text(text)))
  # Not rejections: no negator, or a verb that is not in the list.
  for text in ("set resolution to 0.98; wavelength 0.98",
               "note: set resolution to 0.98; wavelength 0.98",
               "do not forget resolution 0.98; wavelength 0.98"):
    result, logs = _validate(LLM_RES_AND_WAVELENGTH, user_advice=text)
    ps = _settings(result)
    assert ps.get("default", {}).get("resolution") == 0.98, (
      "text %r gives 0.98 as the resolution; expected it kept, got %r "
      "(log %r)" % (text, ps, logs))


def test_rules_only_later_match_of_a_wording():
  for text, expected in (
      ("resolution is 0; use resolution 2.5, refine the model", 2.5),
      ("resolution 50 is too low; resolution 2.5, refine the model", 2.5),
      ("resolution=0, resolution=3.0, refine the model", 3.0),
      ("wavelength=1.54 A resolution cutoff; use 2.5 A resolution", 2.5),
      # the first acceptable match of a wording is taken
      ("resolution 2.5 then resolution 3.0, refine the model", 2.5),
      # an earlier wording of _RESOLUTION_TEXT_PATTERNS is taken first
      ("Earlier resolution 3.0; now resolution=2.5, refine", 2.5),
      ("resolution=2.5 and not resolution 3.0, refine the model", 2.5)):
    result = de.extract_directives_simple(text, raw_advice=text)
    got = _settings(result).get("default", {}).get("resolution")
    assert got == expected, (
      "rules-only path, text %r: expected resolution %r, got "
      "program_settings %r" % (text, expected, _settings(result)))


def test_rules_only_path_gives_text_to_validator():
  text = "resolution 0.98, refine the model"
  texts = []
  saved_validate = de.validate_directives
  def recording_validate(directives, log=None, **kwargs):
    texts.append(kwargs.get("user_advice"))
    return saved_validate(directives, log, **kwargs)
  de.validate_directives = recording_validate
  try:
    de.extract_directives_simple(text, raw_advice=text)
  finally:
    de.validate_directives = saved_validate
  assert texts == [text], (
    "extract_directives_simple expected to give its text to "
    "validate_directives once, got %r" % texts)
  # A processed text that gives the wavelength as the resolution: the
  # text as the user wrote it decides
  raw = "Refine (wavelength 0.98, data to 2.1 A) and stop."
  processed = "Refine at resolution 0.98 and stop."
  got = de.extract_directives_simple(processed, raw_advice=raw)
  assert "resolution" not in got.get(
    "program_settings", {}).get("default", {}), got
  got = de.extract_directives_simple(processed, raw_advice=processed)
  assert got["program_settings"]["default"]["resolution"] == 0.98, got
  # no raw_advice: the text is not known to be the user's own, and the
  # value is not taken (as before the change); a larger one is
  got = de.extract_directives_simple(processed)
  assert "resolution" not in (got.get("program_settings") or {}).get(
    "default", {}), got
  got = de.extract_directives_simple("Refine at resolution 2.5 and stop.")
  assert got["program_settings"]["default"]["resolution"] == 2.5, got
  # A value of the processed text that the user's text does not give
  # is passed over, and a later one that the user gave is taken
  raw2 = ("SAD data, wavelength 0.98. Refine against data to 2.0 A "
    "resolution.")
  processed2 = ("1. Data: SAD data at resolution 0.98 A.\n2. Goal: "
    "refine against data to 2.0 angstroms resolution.")
  got = de.extract_directives(processed2, raw_advice=raw2,
                              use_rules_only=True)
  assert got["program_settings"]["default"]["resolution"] == 2.0, got
  # extract_directives without raw_advice: its text is the user's
  got = de.extract_directives("Use resolution 0.98 for refinement.",
                              use_rules_only=True)
  assert got["program_settings"]["default"]["resolution"] == 0.98, got
  # a rejected resolution written with an exponent is rejected
  got = de.extract_directives_simple("Do not use 9.8e-1 A resolution")
  assert "resolution" not in (got.get("program_settings") or {}).get(
    "default", {}), got
  # extract_directives hands raw_advice on to the rules-only path
  got = de.extract_directives(processed, raw_advice=raw,
                              use_rules_only=True)
  assert "resolution" not in (got.get("program_settings") or {}).get(
    "default", {}), got
  # A wavelength written right after "... resolution" is not the
  # resolution
  for text, expected in (
      ("SAD data, Se. 2.0 A resolution\n0.9792 A wavelength\n"
       "Solve with autosol.", 2.0),
      ("Data to 1.8 A resolution 0.9795 A wavelength", 1.8),
      # (no unit after 0.9795: a measure and "resolution" before it)
      ("Data to 1.8 A resolution 0.9795 wavelength", 1.8),
      ("resolution 2.0 A wavelength 0.98", 2.0),
      ("resolution 2.0 A wavelength-dependent scaling", 2.0),
      ("Refine at resolution 2.0 wavelength of about 0.98", 2.0),
      ("resolution 1.8 A wavelength approximately 0.97", 1.8),
      ("resolution 2.0 wavelength was 0.98", 2.0),
      ("Use resolution 2.5 wavelength = peak", 2.5),
      ("resolution 2.2 wavelength near the Se edge", 2.2),
      # a wavelength with its unit after the word "resolution"
      ("I have a high resolution 0.98 A wavelength dataset to 1.6 A "
       "resolution. Run autosol.", 1.6),
      ("resolution 0.9795 A wavelength, 1.8 A resolution", 1.8)):
    got = de.extract_directives_simple(text, raw_advice=text)
    assert got["program_settings"]["default"]["resolution"] == expected, (
      text, got)
  # A "no" on the line before, or as an answer after ":", rejects
  # nothing
  for text, expected in (
      ("Twinned: no\nResolution: 2.0", 2.0),
      ("NCS: no resolution 1.8", 1.8),
      ("NCS:  no resolution 1.8", 1.8),
      ("NCS:\tno resolution 1.8", 1.8),
      # a wavelength written with an exponent is the wavelength's own
      ("Data to 1.8 A resolution 9.795e-1 A wavelength", 1.8)):
    got = de.extract_directives_simple(text)
    assert got["program_settings"]["default"]["resolution"] == expected, (
      text, got)
  # A rejection written with a typographic apostrophe is a rejection
  got = de.extract_directives_simple(
    "Don\u2019t use resolution 0.98; wavelength 0.98",
    raw_advice="Don\u2019t use resolution 0.98; wavelength 0.98")
  assert "resolution" not in (got.get("program_settings") or {}).get(
    "default", {}), got


def test_words_before_a_mention_on_another_line():
  """The words that can reject a mention are searched from the line of
  the last word before it, not from the start of the text.  These
  wordings, which break a line before the mention, are read as when
  all the text before it was searched; a long text before them changes
  nothing."""
  cases = (
    ("do not use a\nresolution of 0.98", ([], [0.98])),
    ("do not use \nresolution 0.98", ([], [0.98])),
    ("do not \na resolution of 0.98", ([], [0.98])),
    # ("use" ends its line: no rejection)
    ("do not use\nresolution 0.98", ([0.98], [])),
    ("Skip xtriage\nResolution: 2.3", ([2.3], [])),
    # (an answer, and "or not", with the line break after them)
    ("NCS:\nno resolution 1.8", ([1.8], [])),
    ("whether or \nnot resolution 2.0 is enough", ([2.0], [])),
    ("no\n\nresolution 2.0", ([2.0], [])),
    ("1.8 A resolution\n0.9795 A wavelength", ([1.8], [])),
    # (a wavelength without a unit: the words before it are searched)
    ("1.8 A resolution 0.9795 wavelength", ([1.8], [])),
  )
  # a number starts where its digits start
  assert re.compile(de._NUMBER).match("12345", 1) is None
  assert re.compile(de._NUMBER).match("12345").group() == "12345"
  notes = "A line of notes without a number.\n" * 500
  for text, expected in cases:
    for before in ("", notes):
      found = de._resolution_mentions_in_text(before + text)
      assert found == expected, (
        "text %r after %d lines: expected (given, rejected) = %r, got %r"
        % (text, before.count("\n"), expected, found))


def run_all_tests():
  tests = [
    test_wordings_that_are_no_rejection_and_no_number,
    test_ollama_fallbacks_are_given_the_users_text,
    test_llm_path_text_gives_resolution_kept,
    test_llm_path_text_gives_only_wavelength_removed,
    test_llm_path_raw_advice_gives_resolution_kept,
    test_rules_only_path_gives_text_to_validator,
    test_raw_advice_alone_decides,
    test_negator_and_verb_before_resolution_rejects,
    test_words_before_a_mention_on_another_line,
    test_unit_in_brackets_before_the_wavelength_number,
    test_dash_before_a_number_is_read_as_a_dash,
    test_rules_only_later_match_of_a_wording,
    test_text_gives_resolution_equal_to_wavelength_kept,
    test_text_gives_only_wavelength_resolution_removed,
    test_wavelength_only_in_text_resolution_removed,
    test_wavelength_number_before_resolution_word_removed,
    test_text_gives_resolution_with_other_wordings_kept,
    test_text_gives_another_resolution_removed,
    test_rejected_resolution_in_text_does_not_keep,
    test_article_without_rejection_keeps,
    test_number_with_exponent_read_whole,
    test_rules_only_number_with_exponent,
    test_malformed_number_in_text,
    test_non_positive_resolution_removed,
    test_small_resolution_without_wavelength_kept,
    test_no_text_resolution_equal_to_wavelength_removed,
    test_no_text_resolution_differs_from_wavelength_kept,
    test_tolerance_is_an_argument,
    test_rules_only_small_resolution_kept,
    test_rules_only_number_ending_a_sentence,
    test_rules_only_rejected_resolution_not_taken,
    test_rules_only_limits_of_resolution,
    test_rules_only_resolution_equal_to_wavelength_kept,
    test_rules_only_wavelength_number_not_taken_as_resolution,
    test_line_break_ends_a_wavelength_wording,
    test_rules_only_without_raw_advice_wavelength_value_not_taken,
  ]
  failed = 0
  for t in tests:
    try:
      t()
      print("  PASS: %s" % t.__name__)
    except Exception as e:
      failed += 1
      print("  FAIL: %s: %s: %s" % (t.__name__, type(e).__name__, e))
      traceback.print_exc()
  print("%d passed, %d failed" % (len(tests) - failed, failed))
  assert failed == 0, "%d of %d tests failed" % (failed, len(tests))


if __name__ == "__main__":
  print("module: %s" % de.__file__)
  run_all_tests()
  print("OK")
