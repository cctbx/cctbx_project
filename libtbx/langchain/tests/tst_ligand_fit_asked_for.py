"""A ligand stage in the plan needs a request to fit a ligand.

Where the names of the files do not show a ligand, the plan generator
reads the PDB files (a model and a small molecule by their content) if
the advice asks for a ligand to be fitted.  A ligand that is only
mentioned ("refine with ADP restraints"), a fit that is declined ("do
not fit the ligand") and phenix.ligandfit on the skip list are no
request: the plan then has no ligand stage, and the files are not read.

The plans are made by the real generate_plan from the directives of
the real extract_directives_simple.  No program and no language model
is run.
"""
from __future__ import absolute_import, division, print_function
import os
import shutil
import tempfile

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import plan_generator as pg
from libtbx.langchain.agent.directive_extractor import (
  extract_directives_simple)

ASKED = (
  "Refine and fit ATP.",
  # what follows the ligand word describes the ligand
  "Fit the ligand bound to the protein.",
  "Place the ligand geometrically in the pocket.",
  "Fit the ligand parametrically.",
  "Fit the limonene ligand into the density and then refine the model "
  "with the ligand.",
  "Refine this model and then fit the ATP ligand.",
  "Refine and fit ATP.pdb into the density.",
  "Place the inhibitor in the pocket.",
  "Run ligand fitting after refinement.",
  "Refine and run ligandfit.",
  "refine, then LIGAND-FIT",
  "Solve and fit the ligand",
  "Refine and add the ligand limonene.",
  "Dock the small molecule.",
  "Fitting the ligand is the goal.",
  "Refine. Fit the ligand.",
  # the advice may be broken into lines anywhere
  "Refine and then fit\nthe ATP\nligand.",
  "Run ligand\tfitting.",
  # "just" and "only": more is asked for, nothing is declined
  "Do not just fit the ligand; refine too.",
  "Do not only place ATP, validate as well.",
  # the words that decline belong to the sentence of the request
  "Do not validate. Fit the ligand.",
  "The map is not good; fit the ligand anyway.",
  # ... and to the item of a list, and to the paragraph
  "- do not use NCS\n- fit the ligand",
  "* never use NCS\n* place ATP",
  "1. do not validate\n2. fit the ligand",
  "Do not validate\n\nfit the ligand",
  "Do not validate\nyet.\nFit the ligand\n",
  "Fit:\n- the ligand\n- nothing else\n\nfit the ligand",
  # blanks and line breaks between the words, in any number
  "Run ligand  fitting.", "Run ligand\r\nfitting.",
  "Fit   the\r\n   ligand.", "Fit the\rligand.",
  "Do not validate\r\n\r\nfit the ligand",
  # a sentence that ends in a denial declines no later sentence
  "Validation, never. Fit the ligand.",
  # each form of a fitting word that asks
  "Make a plan that adds the ligand.", "This places the inhibitor.",
  "Make a plan that fits the ligand.",
  "A run that docks ATP.", "Refine, then run phenix.ligandfit.",
  # at most three words between the fitting word and the ligand
  "Fit the supplied limonene ligand.",
  # what follows in another paragraph declines nothing
  "Fit the ligand\n\nParameters: use defaults.",
  "Fit the ligand\n\nIsn't the density clear?",
  # a denial after the phrase of the request (after a comma, "and" or
  # "then") declines nothing
  "Refine the model, fit the ligand and do not run validation.",
  "Fit the ligand and never mind the waters.",
  "Fit the ligand then do not validate.",
  "Fit the ligand, which was not done before.",
  "Fit ATP, not ADP.",
  # ... nor does one in another sentence, or before a "but"
  "Do not use NCS but fit the ligand.",
  # that something else has been done declines nothing
  "The model was refined, now fit the ligand.",
  "I already asked you to fit the ligand.",
  # an apostrophe of either kind in a word of the request
  "Fit the user's ligand.", "Fit the user\u2019s ligand.",
  "If the density is not clear, stop; else dock the ligand.",
  # one request that is not declined is enough
  "Fit ATP, do not fit ADP.",
  "Do not fit ADP. Fit ATP.",
)
NOT_ASKED = (
  # the three texts of the review of 2026-12-25
  "Refine and validate the model. Do not fit the ligand.",
  "Do not run LigandFit. Refine and validate the model.",
  "Refine the model with ADP restraints and then validate it.",
  # the fitting word and the ligand are more than three words apart
  "Fit the model to the new data and then look at the ligand site.",
  # declined before
  "Refine without fitting the ligand.",
  "Refine. Never fit a ligand.",
  "Please don't fit ATP; just refine.",
  "Skip ligand fitting.",
  "No ligand fitting.",
  "Refine instead of fitting the ligand.",
  "Do not run or try ligandfit.",
  "Do not place ATP.",
  "Do\nnot fit\nthe ligand.",
  "Refine with ADP\nrestraints; add ligand\nrestraints.",
  "Ligand fitting\nis not needed.",
  "- refine\n- do not fit the ligand",
  "1. refine\n2. skip ligand fitting",
  # the fitting word and the ligand are of two items or paragraphs
  "- fit\n- the ligand is ATP",
  "Dock the model\n\nligand: ATP",
  "Skip only ligand fitting.", "Skipping the ligand fit for now.",
  "We cannot fit the ligand yet.", "Don\u2019t fit the ligand.",
  "Dont place ATP.",
  # a denial before the request declines it, over commas too
  "Do not, under any circumstances, fit the ligand.",
  "Never, ever, place ATP.",
  # ... whatever it belongs to (the cautious answer)
  "Do not skip ligand fitting.", "Ligand fitting is not optional.",
  "Refine without NCS and fit the ligand.",
  "Do not use NCS and fit the ligand.",
  "Do not use NCS, just fit the ligand.",
  "Refine without NCS, then fit the ligand.",
  "Do not validate,fit the ligand.",
  # a denial inside the request, or after it in its phrase
  "Fit no ligand.", "Place neither ATP nor ADP.",
  "Fit neither ligand.", "Nor should you fit the ligand.",
  "Do not fit ADP, fit ATP.",
  "Fitting the ATP ligand is not needed.",
  "Fitting ATP.pdb is not needed.",
  "Ligand fitting should have been skipped.",
  "Ligand fitting hasn't been requested.",
  "Ligand fitting hasnt been requested.",
  "Fitting the ligand is unnecessary.",
  "Fitting the ligand is needless.",
  "Refine rather than fit the ligand.",
  "Refine instead of fitting the ligand.",
  "Refrain from fitting the ligand.",
  "Cancel ligand fitting.",
  "Please forgo fitting the ligand.", "Forego the ligand fit.",
  "I refuse to fit the ligand.", "Disable ligand fitting.",
  "Postpone fitting the ligand.", "Defer ligand fitting.",
  "Delay fitting ATP.", "Hold off on fitting the ligand.",
  # "not just yet" declines
  "Do not just yet fit the ligand.",
  "Do not just now fit the ligand; wait for my approval.",
  "Do not just then fit the ligand.", "Do not only today fit ATP.",
  "Do not simply currently fit the ligand.",
  "Don't just yet fit the ligand.",
  # the ligand word is not the ligand: a possessive, a noun after it
  "Add the ligand's restraints.",
  u"Add the ligand\u2019s restraints.",
  "Add the ligand geometry.",
  "Add the ligand libraries.",
  "Fit the ligand-bound model into the map.",
  "Place waters at the ligand-binding site.",
  # "fit" before "of" is a noun
  "Check the local fit of the ligand.",
  "Report on fit of the ATP.",
  # every word that ends in n't, and the other words that decline
  "We haven't asked to fit the ligand.",
  "We hadn\u2019t planned to dock the ligand.",
  "You needn't fit the ligand.", "It mustnt add the ligand.",
  "Avoid fitting the ligand.", "Omit ligand fitting.",
  "Exclude ligand fitting from the plan.", "Ignore ligand fitting.",
  "Refine, except for ligand fitting.", "None of the ligand fitting.",
  # a full stop inside a name ends no sentence
  "Do not use data_1.mtz to fit the ligand.",
  # a fitting word that is a noun, or tells what was done
  "We fitted the ligand last week; refine.",
  "Refine the model and assess the fit of the ligand.",
  "Improve its fit to the ligand density.", "Check a fit of ATP.",
  "Look at the fit to the ligand.", "Judge the placing in the ligand.",
  "Check the local fit to the ligand.",
  "The ligand was fitted before; refine.",
  "ATP was placed and added earlier.", "The docked ligand looks fine.",
  # ... or is part of a longer word
  "Refit the ligand.", "Re-fit the ligand.", "Misplace ATP.",
  # the ligand word is part of something else
  "Place waters in the ligand pocket.", "Add the ligand sites.",
  "Place waters in the ligand pockets.", "Add ligand geometries.",
  "Fit the ligand-bound model.",
  "Add the ligand binding residues.",
  "Fit the supplied new limonene ligand.",
  # declined after
  "Ligand fitting should not be run.",
  "Ligand fitting will not be needed.",
  "Ligand fitting shouldn't be tried.",
  "Refine the complex; ligand fitting is not needed.",
  "Ligand fitting isn't wanted.",
  # a ligand that is only mentioned
  "The ligand is in limonene.pdb.",
  "Solve the structure with the ligand bound.",
  "Refine with the ATP dictionary.",
  "Add ligand restraints and refine.",
  # the fitting word and the ligand word are not one request
  "Fit the model to the map, then refine with the ligand.",
  "Fit.\nThe ligand is ATP.",
  "Refine this model.",
  "",
  None,
)
FILES = ["data.mtz", "protein.pdb", "ATP.pdb"]


def _plan(advice, pair=True, files=FILES, directives="extract"):
  """(the ids of the plan's stages, the template, how often the files
  were asked about).  The files' content is stood in for by pair."""
  if directives == "extract":
    directives = extract_directives_simple(advice or "")
  asked = []
  real = pg._a_model_and_a_ligand_pdb
  def stand_in(names):
    asked.append(list(names or []))
    return pair
  pg._a_model_and_a_ligand_pdb = stand_in
  try:
    plan = pg.generate_plan(
      available_files=files, user_advice=advice or "",
      directives=directives,
      data_characteristics={"model_is_placed": True})
  finally:
    pg._a_model_and_a_ligand_pdb = real
  return [s.id for s in plan.stages], plan.template_id, len(asked)


def test_the_request_is_read():
  """_asks_to_fit_a_ligand: a fitting word with a ligand word after it
  in the same clause, or the fit named, and nothing that declines it
  (before it in the clause, right after it, or at the end of an
  earlier clause of the sentence)."""
  print("Test: the_request_is_read")
  for text in ASKED:
    assert_true(pg._asks_to_fit_a_ligand(text), repr(text))
    assert_true(pg._asks_to_fit_a_ligand(text.upper()), repr(text))
    # every request is also a mention (the older, wider test)
    assert_true(pg._mentions_ligand(text.lower()), repr(text))
  for text in NOT_ASKED:
    assert_equal(pg._asks_to_fit_a_ligand(text), False, repr(text))
    if text:
      assert_equal(pg._asks_to_fit_a_ligand(text.upper()), False,
                   repr(text))
  # anything that is no text asks for nothing
  for odd in (None, 0, 1, ["fit the ligand"], {"fit": "the ligand"},
              b"fit the ligand"):
    assert_equal(pg._asks_to_fit_a_ligand(odd), False, repr(odd))
  print("  PASSED")


def test_the_skip_list_declines():
  """phenix.ligandfit on the skip list of the directives: no request,
  whatever the advice says."""
  print("Test: the_skip_list_declines")
  def skip(*programs):
    return {"workflow_preferences": {"skip_programs": list(programs)}}
  for text in ASKED:
    assert_equal(pg._asks_to_fit_a_ligand(
      text, skip("phenix.ligandfit")), False, repr(text))
    assert_equal(pg._asks_to_fit_a_ligand(
      text, skip("phenix.xtriage", "ligandfit")), False, repr(text))
    assert_equal(pg._asks_to_fit_a_ligand(
      text, skip("PHENIX.LIGANDFIT")), False, repr(text))
    for other in (skip("phenix.autobuild"), skip(), {}, None,
                  {"workflow_preferences": None},
                  {"workflow_preferences": {"skip_programs": None}}):
      assert_true(pg._asks_to_fit_a_ligand(text, other),
                  "%r %r" % (text, other))
  print("  PASSED")


def test_the_plan_has_a_ligand_stage_where_a_fit_is_asked_for():
  """Positive controls: with a model and a small molecule among the
  files, a request gives the ligand plan; without the pair of files it
  does not."""
  print("Test: the_plan_has_a_ligand_stage_where_a_fit_is_asked_for")
  for text in ASKED:
    stages, template, asked = _plan(text)
    assert_true("ligand_fitting" in stages, "%r %s" % (text, stages))
    assert_equal(template, "refine_placed_ligand", repr(text))
    assert_equal(asked, 1, repr(text))
    stages, template, asked = _plan(text, pair=False)
    assert_true("ligand_fitting" not in stages, "%r %s" % (text, stages))
    assert_equal(template, "refine_placed", repr(text))
  print("  PASSED")


def test_no_ligand_stage_where_no_fit_is_asked_for():
  """A ligand that is mentioned or declined: the plan is the one for
  the same files with no ligand among them, and the files are not
  read."""
  print("Test: no_ligand_stage_where_no_fit_is_asked_for")
  for text in NOT_ASKED:
    for directives in ("extract", None, {}):
      stages, template, asked = _plan(text, directives=directives)
      assert_true("ligand_fitting" not in stages,
                  "%r %s" % (text, stages))
      assert_equal(template, "refine_placed", repr(text))
      assert_equal(asked, 0, repr(text))
      assert_equal((stages, template), _plan(
        text, pair=False, directives=directives)[:2], repr(text))
  print("  PASSED")


def test_the_skip_list_keeps_the_ligand_stage_out_of_the_plan():
  """The advice asks for the fit and the directives skip
  phenix.ligandfit (a plan with a stage that needs a skipped program
  ended with only STOP to offer)."""
  print("Test: the_skip_list_keeps_the_ligand_stage_out_of_the_plan")
  skip = {"workflow_preferences": {"skip_programs": ["phenix.ligandfit"]}}
  for text in ("Refine and fit ATP.", "Fit the ligand and refine."):
    stages, template, asked = _plan(text, directives=skip)
    assert_true("ligand_fitting" not in stages, "%r %s" % (text, stages))
    assert_equal(asked, 0, repr(text))
    stages, template, asked = _plan(text, directives={})
    assert_true("ligand_fitting" in stages, "%r %s" % (text, stages))
  # the directives of the review's second text hold the skip
  d = extract_directives_simple(
    "Do not run LigandFit. Refine and validate the model.")
  assert_true("phenix.ligandfit" in d["workflow_preferences"][
    "skip_programs"], d)
  print("  PASSED")


def test_the_older_signs_of_a_ligand_count_as_before():
  """A ligand shown by a file's name, or by a CIF file beside a mention
  in the advice, gives the ligand plan as before this change, whatever
  the advice declines.  (Not changed here.)"""
  print("Test: the_older_signs_of_a_ligand_count_as_before")
  declined = "Refine and validate the model. Do not fit the ligand."
  for files in (["data.mtz", "protein.pdb", "my_ligand.pdb"],
                ["data.mtz", "protein.pdb", "inhibitor.pdb"],
                ["data.mtz", "protein.pdb", "something_long.cif"]):
    for text in (declined, "Refine and fit the ligand."):
      stages, template, asked = _plan(text, files=files)
      assert_true("ligand_fitting" in stages,
                  "%r %s %s" % (text, files, stages))
      assert_equal(asked, 0, repr(text))
  print("  PASSED")


def _write_pdb(path, records):
  with open(path, "w", encoding="utf-8") as f:
    f.write("CRYST1   50.000   60.000   70.000  90.00  90.00  90.00"
            " P 21 21 21\n")
    for record in records:
      f.write(record + "\n")
    f.write("END\n")


def _record(i, record, residue):
  return ("%-6s%5d  C%-2d %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
          % (record, i, i % 100, residue, 1 + i // 20, i * 0.1, 1.0, 2.0))


def test_a_file_is_read_to_its_end():
  """_pdb_kind: a coordinate record without coordinates makes the file
  none of the two wherever it stands, also after a residue of a
  polymer (the file was called a model at its first such residue).
  Needs iotbx.pdb to name the residue classes."""
  print("Test: a_file_is_read_to_its_end")
  try:
    from iotbx.pdb import common_residue_names_get_class  # noqa: F401
  except ImportError:
    print("  SKIPPED (iotbx.pdb is not available: _pdb_kind then "
          "knows no file, which the test before this one covers)")
    return
  folder = tempfile.mkdtemp(prefix="tst_ligand_fit_asked_")
  try:
    path = os.path.join(folder, "file.pdb")
    model = [_record(i, "ATOM", "ALA") for i in range(1, 401)]
    ligand = [_record(i, "HETATM", "ATP") for i in range(1, 32)]
    cut = _record(401, "ATOM", "ALA")[:27]
    not_numbers = model[5][:30] + "     ???" + model[5][38:]
    nan = model[5][:30] + "     nan" + model[5][38:]
    inf = model[5][:46] + "     inf" + model[5][54:]
    nan_y = model[5][:38] + "     nan" + model[5][46:]
    not_number_z = model[5][:46] + "     ???" + model[5][54:]
    for records, kind in (
        (model, "model"), (ligand, "ligand"),
        (model + [cut], None), ([cut] + model, None),
        (model[:1] + [cut], None),
        (model[:200] + [cut] + model[200:], None),
        (model + [not_numbers], None),
        (model + [nan], None), (model + [inf], None),
        (ligand + [nan], None),
        (model + [nan_y], None), (ligand + [nan_y], None),
        (model + [not_number_z], None),
        # a record that is cut short right after its name
        (model + ["ATOM"], None), (model + ["HETATM"], None),
        (model + ["ATOM  "], None), (ligand + ["HETATM"], None),
        # other records do not count
        (model + ["TER", "END"], "model"),
        (["REMARK ATOM", "ATOMS 1"] + model, "model"),
        (ligand + [cut], None),
        # a complex is a model, read to its end
        (model + ligand, "model"), (ligand + model, "model"),
        (model + ligand + [cut], None)):
      _write_pdb(path, records)
      assert_equal(pg._pdb_kind(path), kind,
                   "%d records, ends %r" % (len(records), records[-1][:30]))
    # through the plan: the pair of files of the fix, and the same
    # pair with the model cut short at its end
    good = os.path.join(folder, "protein.pdb")
    small = os.path.join(folder, "limonene.pdb")
    _write_pdb(small, [_record(i, "ATOM", "LEO") for i in range(1, 12)])
    data = os.path.join(folder, "data.mtz")
    for records, seen in ((model, True), (model + [cut], False)):
      _write_pdb(good, records)
      ctx = pg._build_context(
        user_advice=ASKED[1], available_files=[data, good, small])
      assert_equal(ctx["has_ligand_code"], seen, repr(records[-1][:30]))
    # a model alone, or with a second model, is no such pair
    _write_pdb(good, model)
    other = os.path.join(folder, "second.pdb")
    _write_pdb(other, model)
    for files in ([data, good], [data, good, other], [data, small]):
      ctx = pg._build_context(user_advice=ASKED[1], available_files=files)
      assert_equal(ctx["has_ligand_code"], False, repr(files))
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
