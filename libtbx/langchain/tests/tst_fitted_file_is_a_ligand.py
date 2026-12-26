"""The name of a file is not a request (tst_file_name_not_a_request.py)
with one exception and one more reader:

  - a ligand file that is to be fitted keeps its meaning: "Refine and
    fit ATP.pdb into the density." asks for a refinement and a ligand
    fit, as "Refine and fit ATP into the density." does (with the name
    taken out it was a refinement alone, with a stop after it and no
    validation);
  - a constraint in the directives is read without the names of files
    too: "Refine and validate autobuild_001.pdb.", given back by a
    language model as a constraint, asks for no rebuild.

The directives are those of the real extract_directives_simple and
extract_directives (with a stand-in for the language model), the plans
those of the real generate_plan.  No program and no model is run.
"""
from __future__ import absolute_import, division, print_function
import contextlib
import io
import json

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.tests.tst_rebuild_request_rejected import (
  _the_real_classifier)

# (with the real intent classifier, at the import and in each test: in
# a run of the whole suite an earlier test file has left a stand-in
# for it, and the directives then hold no stop at all)
with _the_real_classifier():
  from libtbx.langchain.agent import directive_extractor
  from libtbx.langchain.agent import plan_generator
  from libtbx.langchain.agent import raw_advice_scanner
  from libtbx.langchain.agent.raw_advice_scanner import (
    without_file_names)

REFINE = "phenix.refine"
LIGANDFIT = "phenix.ligandfit"


def _quiet(function, *args, **kwargs):
  with contextlib.redirect_stdout(io.StringIO()):
    return function(*args, **kwargs)


def _directives(text):
  return _quiet(directive_extractor.extract_directives_simple, text)


def _stop(text):
  """(the program the run stops after, whether the stop was asked for,
  whether the validation is left out, the program it starts with)."""
  c = _directives(text).get("stop_conditions") or {}
  return (c.get("after_program"), bool(c.get("stop_after_requested")),
          bool(c.get("skip_validation")), c.get("start_with_program"))


def _prefers_ligandfit(text):
  preferences = _directives(text).get("workflow_preferences") or {}
  return LIGANDFIT in (preferences.get("prefer_programs") or [])


def _certain_names():
  """The parts of a name by which the plan generator takes a PDB file
  for a ligand (read from its source: they are a local tuple)."""
  import inspect
  import re
  source = inspect.getsource(plan_generator._build_context)
  found = re.search(r"_ligand_pdb_certain = \(([^)]*)\)", source)
  return re.findall(r'"([^"]+)"', found.group(1))


def test_the_stand_in_of_a_fitted_ligand():
  """without_file_names: of the name of a ligand right after a fitting
  word the word for the ligand stays ("fit ATP x.pdb"); every other
  name is x.pdb as before."""
  print("Test: the_stand_in_of_a_fitted_ligand")
  for text, expected in (
      ("Refine and fit ATP.pdb into the density.",
       "Refine and fit ATP x.pdb into the density."),
      ("FIT ATP.PDB", "FIT ATP x.PDB"),
      ("Fit 'ligands/my_ligand.pdb' and refine.",
       "Fit ligand 'x.pdb' and refine."),
      (u"fit \u201cNAD.pdb\u201d", u"fit NAD \u201cx.pdb\u201d"),
      ("fit the file NAD-1.cif", "fit the file NAD x.cif"),
      ("fit the ATP.pdb", "fit the ATP x.pdb"),
      ("place lig.pdb", "place ligand x.pdb"),
      ("place LIG_1.pdb", "place ligand x.pdb"),
      ("add /data/heme_b.pdb", "add heme x.pdb"),
      ("docking in inhibitor7.pdb", "docking in inhibitor x.pdb"),
      ("Fit ligand.pdb.gz", "Fit ligand x.pdb.gz"),
      ("Do not fit ATP.pdb.", "Do not fit ATP x.pdb."),
      ("fit ATP.pdb and NAD.pdb", "fit ATP x.pdb and x.pdb"),
      ("fit fad_nad.pdb", "fit fad x.pdb"),
      # each name that is to be fitted, not the first only
      ("fit ATP.pdb and fit NAD.pdb", "fit ATP x.pdb and fit NAD x.pdb"),
      ("fit 'ATP.pdb', place 'lig.pdb'",
       "fit ATP 'x.pdb', place ligand 'x.pdb'"),
      # at most two of "the", "a", "in", "file" between
      ("fit the file ATP.pdb", "fit the file ATP x.pdb"),
      ("fit in a ATP.pdb", "fit in a ATP x.pdb"),
      ("fit the file in ATP.pdb", "fit the file in x.pdb"),
      ("fit a the in ATP.pdb", "fit a the in x.pdb"),
      # ... and no other word
      ("fit my ATP.pdb", "fit my x.pdb"),
      ("fit both ATP.pdb and NAD.pdb", "fit both x.pdb and x.pdb"),
      ("fit the new ATP.pdb", "fit the new x.pdb"),
      # the letter of a drive before the name
      ("Refine and fit C:\\ligands\\ATP.pdb into the density.",
       "Refine and fit ATP C:x.pdb into the density."),
      ("fit 'd:/ligands/ATP.pdb'", "fit ATP 'd:x.pdb'"),
      ("fit the file C:\\l\\NAD.cif", "fit the file NAD C:x.cif"),
      ("refine C:\\ligands\\ATP.pdb", "refine C:x.pdb"),
      ("fit abC:\\l\\ATP.pdb", "fit abC:x.pdb"),
      ("Refine and fit C:ligands\\ATP.pdb into the density.",
       "Refine and fit ATP C:x.pdb into the density."),
      ("fit C:ATP.pdb", "fit ATP C:x.pdb"),
      ("fit 'C:ligands/ATP.pdb'", "fit ATP 'C:x.pdb'"),
      ("refine C:ligands\\ATP.pdb", "refine C:x.pdb"),
      ("fit my C:ATP.pdb", "fit my C:x.pdb"),
      ("fit to:ATP.pdb", "fit to:x.pdb"),
      ("fit to:/l/ATP.pdb", "fit to:x.pdb"),
      ("fit 1:/l/ATP.pdb", "fit 1:x.pdb"),
      ("fit =:\\l\\ATP.pdb", "fit =:x.pdb"),
      # the advice may be broken into lines anywhere, with any number
      # of blanks
      ("fit" + " " * 48 + "ATP.pdb", "fit" + " " * 48 + "ATP x.pdb"),
      ("fit" + "\n" * 300 + "the" + " " * 300 + "ATP.pdb",
       "fit" + "\n" * 300 + "the" + " " * 300 + "ATP x.pdb"),
      ("misfit" + " " * 45 + "ATP.pdb", "misfit" + " " * 45 + "x.pdb"),
      ("re-fit" + " " * 45 + "ATP.pdb", "re-fit" + " " * 45 + "x.pdb"),
      ("fit\nATP.pdb", "fit\nATP x.pdb"),
      ("fit  the\n  file\tATP.pdb", "fit  the\n  file\tATP x.pdb"),
      # no fitting word right before the name
      ("Refine ATP.pdb", "Refine x.pdb"),
      ("fit the density with ATP.pdb", "fit the density with x.pdb"),
      ("Refit ATP.pdb", "Refit x.pdb"),
      ("re-fit ATP.pdb", "re-fit x.pdb"),
      (u"re\u2010fit ATP.pdb", u"re\u2010fit x.pdb"),
      (u"re\u2011fit ATP.pdb", u"re\u2011fit x.pdb"),
      (u"re\u2013fit ATP.pdb", u"re\u2013fit x.pdb"),
      (u"re\u2014fit ATP.pdb", u"re\u2014fit x.pdb"),
      (u"re\uff0dfit ATP.pdb", u"re\uff0dfit x.pdb"),
      (u"re\ufe63fit ATP.pdb", u"re\ufe63fit x.pdb"),
      # (no hyphen: a bullet, a bracket, a slash before the word)
      (u"\u2022fit ATP.pdb", u"\u2022fit ATP x.pdb"),
      ("(fit ATP.pdb)", "(fit ATP x.pdb)"),
      ("misfit ATP.pdb", "misfit x.pdb"),
      ("fit, ATP.pdb", "fit, x.pdb"),
      ("fit the big new file ATP.pdb", "fit the big new file x.pdb"),
      ("fit.\nATP.pdb", "fit.\nx.pdb"),
      ("fit model=ATP.pdb", "fit model=x.pdb"),
      # the name is not that of a ligand
      ("Fit model.pdb into the map.", "Fit x.pdb into the map."),
      ("Fit PHASER.1.pdb", "Fit x.pdb"),
      ("Fit atpase.pdb into the map", "Fit x.pdb into the map"),
      # a letter of any alphabet is a letter of the word
      (u"fit atp\u03b1.pdb", u"fit x.pdb"),
      (u"fit \u03b1atp.pdb", u"fit x.pdb"),
      (u"fit \u03b1_atp.pdb", u"fit atp x.pdb"),
      ("fit 2atp_b.pdb", "fit atp x.pdb"),
      # a numeral of any kind is no letter
      (u"fit ATP\u00b2.pdb", u"fit ATP x.pdb"),
      (u"fit heme\u2082.pdb", u"fit heme x.pdb"),
      # each opening quote
      ('fit "ATP.pdb"', 'fit ATP "x.pdb"'),
      (u"fit \u2018ATP.pdb\u2019", u"fit ATP \u2018x.pdb\u2019"),
      ("fit ligandfit_1.pdb", "fit x.pdb"),
      ("fit ATP/model.pdb", "fit x.pdb"),
      ("fit model.atp.pdb", "fit x.pdb"),
      # the control of the first fix
      ("refine PHASER.1.pdb", "refine x.pdb"),
      # a text with the mark of the two passes: plain stand-ins
      (u"fit ATP.pdb \ue000lig ", u"fit x.pdb \ue000lig "),
      ("", ""), (None, None)):
    assert_equal(without_file_names(text), expected, repr(text))
  # each fitting word, and no other word
  for word in ("fit", "fits", "fitting", "place", "placing", "add",
               "adding", "dock", "docking"):
    for form in (word, word.upper(), word.capitalize()):
      assert_equal(without_file_names("%s ATP.pdb" % form),
                   "%s ATP x.pdb" % form)
  for word in ("fitted", "fitter", "places", "placed", "adds", "docks",
               "refit", "put", "build", "use", "with", "superpose"):
    assert_equal(without_file_names("%s ATP.pdb" % word),
                 "%s x.pdb" % word)
  # each word is one by which the plan generator knows a ligand in the
  # advice, or ("lig") a ligand file by its name
  assert_true("lig_" in _certain_names() and "lig." in _certain_names(),
              _certain_names())
  # (the words are written out here: a word that is lost from the
  # agent's list must fail this test)
  words = ("ligand", "lig", "atp", "adp", "nad", "fad", "heme",
           "cofactor", "inhibitor", "substrate", "drug")
  assert_equal(sorted(raw_advice_scanner.LIGAND_NAME_WORDS), sorted(words))
  for word in words:
    assert_true(plan_generator._mentions_ligand(word) or word == "lig",
                word)
    assert_equal(
      without_file_names("fit %s.pdb" % word.upper()),
      "fit %s x.pdb" % ("ligand" if word == "lig" else word.upper()),
      word)
  print("  PASSED")


# (the request with the name of a ligand file, the same request with
# no name of a file)
SAME_REQUEST = (
  ("Refine and fit ATP.pdb into the density.",
   "Refine and fit ATP into the density."),
  ("Refine and fit the ligand ATP.pdb into the density.",
   "Refine and fit the ligand ATP into the density."),
  ("Refine, then fit 'ligands/NAD.pdb'.", "Refine, then fit NAD."),
  ("Refine and fit lig.pdb.", "Refine and fit ligand."),
  ("Refine the model and place my_ligand.pdb.",
   "Refine the model and place ligand."),
  ("Refine the model and place heme_b.pdb.",
   "Refine the model and place heme."),
  ("Fit ATP.pdb.", "Fit ATP."),
  ("Fit ATP.pdb and refine.", "Fit ATP and refine."),
  ("Place ligand.pdb, then refine and stop.",
   "Place ligand, then refine and stop."),
  ("Refine and fit ATP.pdb into the density, then stop.",
   "Refine and fit ATP into the density, then stop."),
  ("Do not fit ATP.pdb. Refine the model.",
   "Do not fit ATP. Refine the model."),
  ("Refine without fitting in ligand.cif.",
   "Refine without fitting in ligand."),
  ("Refine and fit C:\\ligands\\ATP.pdb into the density.",
   "Refine and fit ATP into the density."),
)


def test_fit_a_ligand_file_is_a_fit_of_the_ligand():
  """The fault: with the name taken out, "Refine and fit ATP.pdb into
  the density." was a refinement alone, stopped after it, with no
  validation.  It is read as the same request with no ".pdb"."""
  print("Test: fit_a_ligand_file_is_a_fit_of_the_ligand")
  text = SAME_REQUEST[0][0]
  assert_equal(_stop(text), (None, False, False, REFINE))
  for text, control in SAME_REQUEST:
    assert_equal(_directives(text), _directives(control), repr(text))
  # the controls are requests of both kinds: a fit with no stop, a
  # stop that is asked for, a fit that is declined
  assert_equal(_stop(SAME_REQUEST[2][1]), (None, False, False, REFINE))
  assert_equal(_stop(SAME_REQUEST[9][1]), (LIGANDFIT, True, True, REFINE))
  assert_equal(_stop(SAME_REQUEST[10][1]), (REFINE, True, True, None))
  print("  PASSED")


def test_any_other_file_name_is_no_request_as_before():
  """The first fix holds: a file that is no ligand to be fitted asks
  for nothing, whatever its name."""
  print("Test: any_other_file_name_is_no_request_as_before")
  refine_and_stop = (REFINE, True, True, None)
  for text in ("refine PHASER.1.pdb", "Refine ATP.pdb.",
               "Refine ligandfit_1.pdb.", "Refine my_ligand.pdb.",
               "Refine atp_bound_model.pdb"):
    assert_equal(_stop(text), refine_and_stop, repr(text))
    assert_true(not _prefers_ligandfit(text), repr(text))
  for name in ("PHASER.1.pdb", "autobuild_1.pdb", "atpase.pdb",
               "ligandfit_1.pdb"):
    assert_equal(_directives("Refine and fit %s into the map." % name),
                 _directives("Refine and fit model.pdb into the map."),
                 name)
  print("  PASSED")


def _with_model(text, reply):
  """The directives of the language-model path, with a stand-in for
  the model that gives the reply."""
  real = directive_extractor._call_llm
  calls = []
  def stand_in(prompt, provider, model, log):
    calls.append(prompt)
    return json.dumps(reply)
  directive_extractor._call_llm = stand_in
  try:
    directives = _quiet(
      directive_extractor.extract_directives, text, provider="openai",
      log_func=lambda x: None)
  finally:
    directive_extractor._call_llm = real
  assert_equal(len(calls), 1)
  return directives


def _stages(text, directives):
  plan = _quiet(
    plan_generator.generate_plan, user_advice=text,
    directives=directives,
    available_files=["data.mtz", "autobuild_001.pdb", "seq.fa"])
  return [s.id for s in plan.stages]


def test_a_constraint_is_read_without_the_file_names():
  """A language model gives the advice back as a constraint.  The
  autobuild of autobuild_001.pdb in it asks for no rebuild; a rebuild
  that the constraint asks for is still planned, and a file name in
  the constraint still says that the model is placed."""
  print("Test: a_constraint_is_read_without_the_file_names")
  text = "Refine and validate autobuild_001.pdb."
  directives = _with_model(text, {"constraints": [text]})
  assert_equal(directives.get("constraints"), [text])
  assert_true("model_rebuilding" not in _stages(text, directives),
              _stages(text, directives))
  plain = "Refine and validate the model."
  for constraint, rebuild in (
      (text, False),
      ("Use AutoBuild_run_1_/overall_best.pdb as the model.", False),
      ("refine rebuild-me.pdb", False),
      ("Do not run autobuild on autobuild_001.pdb.", False),
      ("Refine without rebuilding refine_001.pdb.", False),
      # the controls: a rebuild that is asked for
      ("Rebuild the model with autobuild.", True),
      ("Run autobuild on refine_001.pdb.", True),
      ("Rebuild autobuild_001.pdb.", True),
      ("Improve the model by refinement/rebuilding.", True)):
    for directives in ({"constraints": [constraint]},
                       {"constraints": ["Use NCS.", constraint]}):
      stages = _stages(plain, directives)
      assert_equal("model_rebuilding" in stages, rebuild,
                   "%r %s" % (constraint, stages))
      # placed, as before, also by the name alone
      context = _quiet(
        plan_generator._build_context, user_advice=plain,
        available_files=["data.mtz", "autobuild_001.pdb"],
        directives=directives)
      assert_true(context["model_is_placed"], repr(constraint))
  # placed by the name in the constraint alone, where nothing else
  # says so
  for constraint, placed in (
      ("Use AutoBuild_run_1_/overall_best.pdb as the model.", True),
      ("Use refine_001.pdb as the model.", True),
      ("Use model_7.pdb as the model.", False)):
    context = _quiet(
      plan_generator._build_context, user_advice="Solve the structure.",
      available_files=["data.mtz", "model.pdb", "seq.fa"],
      directives={"constraints": [constraint]})
    assert_equal(bool(context["model_is_placed"]), placed, constraint)
  # what is no text is no request
  for odd in (None, 5, ["Rebuild the model."], {"a": 1}):
    assert_true("model_rebuilding" not in _stages(
      plain, {"constraints": [odd]}), repr(odd))
  print("  PASSED")


def run_all_tests():
  with _the_real_classifier():
    run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
