"""What is said of fitting a ligand: asked for, declined, or nothing.

One reading of the advice (intent_classifier.ligand_fit_in_advice)
decides for the plan and for what is run:

- asked for: where the names of the files do not show a ligand, the
  plan generator reads the PDB files (a model and a small molecule by
  their content) and plans a ligand stage;
- declined ("do not fit the ligand", or phenix.ligandfit on the skip
  list): no ligand stage whatever the files show, and the directive
  extractor puts phenix.ligandfit on the skip list, so that it is not
  offered;
- nothing (a ligand that is only mentioned, "refine with ADP
  restraints"; a fit declined in words that are of no closed form,
  or put off): the plan and the programs offered are those of a run with no
  instruction.

The plans are made by the real generate_plan from the directives of
the real extract_directives_simple, and the programs offered by the
real PERCEIVE, PLAN and BUILD steps.  No program and no language model
is run (the reply of a language model is stood in for).
"""
from __future__ import absolute_import, division, print_function
import json
import copy
import os
import shutil
import tempfile

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import plan_generator as pg
from libtbx.langchain.agent import directive_extractor as de
from libtbx.langchain.agent import intent_classifier as ic
from libtbx.langchain.agent.directive_extractor import (
  extract_directives_simple)

FIT = "phenix.ligandfit"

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
  # what is set aside after the request is something else (the
  # review of 2026-12-25, files5)
  "Fit the ligand without changing the protein.",
  "Fit the ligand without moving the protein and refine.",
  "Fit ATP rather than ADP.",
  "Place the ligand instead of the waters.",
  "Fit the ligand except in chain B.",
  "Dock the inhibitor without refinement of the protein.",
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
  "Do not fit ADP, fit ADP.", "Do not fit ADP, fit ATP after refinement.",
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
  # plainly declined (DECLINED below)
  "Do not fit the ligand.",
  "Do not fit the ligand; refine first.",
  "Refine the model without ligand fitting",
  "Never run ligandfit.",
  "Do not run ligandfit.",
  "Do not run autobuilding or ligand fitting.",
  "no phaser, autobuild or ligandfit",
  "Do not fit the ATP ligand.",
  "Do not fit any ligand.",
  "Do not fit ADP. Do not fit ATP.",
  # declined, but not in the one plain form: something follows the
  # fit in its sentence, or the sentence has more than the refusal
  "Do not fit ATP or ADP.",
  "Do not fit ADP. Do not place ATP either.",
  "Do not fit ADP, do not fit ATP.",
  "Do not fit the ligand for the time being.",
  "Do not fit the ligand today.",
  "Do not fit the ligand, please.",
  "Do not fit the ligand at all.",
  "Do not fit the ligand to chain B.",
  "Don't fit a second ligand.",
  # the program by its whole name, and more than one ligand (an
  # outside review, 2026-12-26)
  "Do not run phenix.ligandfit.",
  "Never run phenix.ligandfit.",
  "Skip phenix.ligandfit.",
  "Refine without phenix.ligandfit.",
  "Do not fit any ligands.",
  "Do not fit the ligands.",
  "Never fit ligands.",
  "Skip fitting the ligands.",
  "Refine without fitting ligands.",
  "No docking of ligands.",
  "Do not fit both ligands.",
  "Do not run phenix.ligandfit2.",
  "Do not run my.phenix.ligandfit.",
  # (a request is of one ligand, as before: of several it is none)
  "Fit the ligands.",
  "Place both ligands in the map.",
  "Refine, then dock the two inhibitors.",
  # a rejecting word that is itself denied, or that is about
  # something else (the review of 2026-12-25 by Codex)
  "Do not stop without fitting the ligand.",
  "Do not add hydrogens to the ligand.",
  "Do not add waters\nFit the ligand.",
  # the fit named, set aside by what follows it
  "Leave out ligand fitting rather than refinement.",
  "Leave out fitting the ligand rather than refinement.",
  "Ligand fitting instead of refinement is not what I want.",
  # put off or under a condition: not declined
  "Do not fit the ligand yet.",
  "Do not fit the ligand until the model is refined.",
  "Don't fit the ligand before refinement.",
  "If the density is poor, do not fit the ligand.",
  "Do not fit the ligand now.",
  "Refine first, never fit the ligand unless asked.",
  "Do not fit the ligand while the R-free is above 0.30.",
  "",
  None,
)
# The texts of NOT_ASKED that plainly decline: every sentence with
# a request in it is a refusal of the closed form, and nothing else
DECLINED = (
  "Omit ligand fitting.",
  "Refine and validate the model. Do not fit the ligand.",
  "Do not run LigandFit. Refine and validate the model.",
  "Refine without fitting the ligand.",
  "Refine. Never fit a ligand.",
  "Please don't fit ATP; just refine.",
  "Skip ligand fitting.",
  "No ligand fitting.",
  "Do not place ATP.",
  "Do\nnot fit\nthe ligand.",
  "- refine\n- do not fit the ligand",
  "1. refine\n2. skip ligand fitting",
  "Don\u2019t fit the ligand.",
  "Dont place ATP.",
  "Avoid fitting the ligand.",
  "Do not fit the ligand.",
  "Do not fit the ligand; refine first.",
  "Refine the model without ligand fitting",
  "Never run ligandfit.",
  "Do not run ligandfit.",
  "Do not run autobuilding or ligand fitting.",
  "no phaser, autobuild or ligandfit",
  "Do not fit the ATP ligand.",
  "Do not fit any ligand.",
  "Do not fit ADP. Do not fit ATP.",
  "Do not run phenix.ligandfit.",
  "Never run phenix.ligandfit.",
  "Skip phenix.ligandfit.",
  "Refine without phenix.ligandfit.",
  "Do not fit any ligands.",
  "Do not fit the ligands.",
  "Never fit ligands.",
  "Skip fitting the ligands.",
  "Refine without fitting ligands.",
)
# The texts of NOT_ASKED with a refusal that is not of the closed
# form but of the second one: "do not", "don't" or "never" at the
# start, straight before the fitting word (or after one phrase for
# stress between commas), a ligand, and nothing after it but words
# that close.  The fit is held: DECLINED, as for a plain refusal.
HELD = (
  "Do not, under any circumstances, fit the ligand.",
  "Never, ever, place ATP.",
  "Do not fit ATP or ADP.",
  "Do not fit ADP. Do not place ATP either.",
  "Do not fit the ligand, please.",
  "Do not fit the ligand at all.",
)
DECLINED = DECLINED + HELD
# ... and the others: no request, or one that is neither asked for
# nor declined
NO_INSTRUCTION = tuple(t for t in NOT_ASKED if t not in DECLINED)
# (the patterns of the directive extractor that put phenix.ligandfit
# on the skip list before this reading did, for texts that are not
# plainly declined; not changed here)
SKIPPED_BY_THE_OLDER_PATTERNS = ("Do not skip ligand fitting.",)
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
  """ligand_fit_in_advice: ASKED for a fitting word with a ligand word
  after it, or the fit named, and nothing that declines it; DECLINED
  where every request is plainly rejected and not put off; else
  None."""
  print("Test: the_request_is_read")
  assert_true(len(DECLINED) >= 24 and len(NO_INSTRUCTION) >= 100)
  for text in DECLINED:
    assert_true(text in NOT_ASKED, repr(text))
  for text in ASKED:
    assert_equal(ic.ligand_fit_in_advice(text), ic.ASKED, repr(text))
    assert_equal(ic.ligand_fit_in_advice(text.upper()), ic.ASKED,
                 repr(text))
    # every request is also a mention (the older, wider test)
    assert_true(pg._mentions_ligand(text.lower()), repr(text))
  for text in DECLINED:
    assert_equal(ic.ligand_fit_in_advice(text), ic.DECLINED, repr(text))
    assert_equal(ic.ligand_fit_in_advice(text.upper()), ic.DECLINED,
                 repr(text))
  for text in NO_INSTRUCTION:
    assert_equal(ic.ligand_fit_in_advice(text), None, repr(text))
    if text:
      assert_equal(ic.ligand_fit_in_advice(text.upper()), None, repr(text))
  # anything that is no text says nothing
  for odd in (None, 0, 1, ["fit the ligand"], {"fit": "the ligand"},
              b"fit the ligand", b"do not fit the ligand"):
    assert_equal(ic.ligand_fit_in_advice(odd), None, repr(odd))
  assert_equal((ic.ASKED, ic.DECLINED), ("asked", "declined"))
  print("  PASSED")


def test_what_declines_and_what_does_not():
  """Pairs of texts that differ in one thing: where the word stands,
  what it belongs to, whether the fit is put off."""
  print("Test: what_declines_and_what_does_not")
  for text, reading in (
      # a word that sets something aside: before the request it
      # declines it, after the request it is about something else
      ("Refine without fitting the ligand.", ic.DECLINED),
      ("Fit the ligand without refining.", ic.ASKED),
      ("Refine instead of fitting the ligand.", None),
      ("Fit the ligand instead of refining.", ic.ASKED),
      ("Refine rather than fit the ligand.", None),
      ("Fit the ligand rather than refine.", ic.ASKED),
      ("Refine, except for ligand fitting.", None),
      ("Fit the ligand except in chain B.", ic.ASKED),
      # ... but after the fit named, it may be the fit that is set
      # aside
      ("Run ligand fitting.", ic.ASKED),
      ("Run ligand fitting except on chain B.", None),
      ("Leave out ligand fitting rather than refinement.", None),
      ("Run ligand fitting, without validation.", ic.ASKED),
      # a negation after the request, in its phrase, still declines
      ("Ligand fitting is not needed.", None),
      ("Fit the ligand not.", None),
      ("Fitting the ligand without need is not wanted.", None),
      # ... inside the request too
      ("Fit no ligand.", None),
      ("Fit without the ligand.", None),
      # plainly rejected, and put off
      ("Do not fit the ligand.", ic.DECLINED),
      ("Do not fit the ligand yet.", None),
      ("Do not fit the ligand first.", None),
      ("Do not fit the ligand. Refine first.", ic.DECLINED),
      ("Refine first. Do not fit the ligand.", ic.DECLINED),
      ("Refine first, do not fit the ligand.", None),
      ("Skip ligand fitting.", ic.DECLINED),
      ("Skip ligand fitting until I say so.", None),
      ("Skip ligand fitting if the map is poor.", None),
      # every request of the text must be rejected
      ("Do not fit ADP. Do not fit ATP.", ic.DECLINED),
      ("Do not fit ADP, do not fit ATP.", None),
      # the fit must end its sentence, with nothing but the refusal
      # before it
      ("Do not fit the ligand", ic.DECLINED),
      ("Do not fit the ligand today.", None),
      ("Do not fit the ligand for the time being.", None),
      ("Do not fit the ligand, please.", ic.DECLINED),
      ("Do not fit the ligand to chain B.", None),
      ("Do not fit the ligand's density.", None),
      ("Do not fit the ligand-bound model.", None),
      ("Do not fit the ATP ligand.", ic.DECLINED),
      ("Do not fit the ATP ligands.", ic.DECLINED),
      ("Do not fit the second ligand.", None),
      ("Do not add the ligand.", ic.DECLINED),
      ("Do not add hydrogens to the ligand.", None),
      ("Do not add waters\nFit the ligand.", None),
      ("Do not add waters.\nFit the ligand.", ic.ASKED),
      ("Do not stop without fitting the ligand.", None),
      ("Stop without fitting the ligand.", ic.DECLINED),
      ("Do not run ligandfit.", ic.DECLINED),
      ("Do not run xligandfit.", None),
      # a comma may end the refusal ("but" ends the sentence)
      ("Do not fit the ligand, but refine.", ic.DECLINED),
      ("Skip ligand fitting, but refine.", ic.DECLINED),
      # a word of time before the fit puts it off too
      ("Skip ligand fitting.", ic.DECLINED),
      ("Too early yet, skip ligand fitting.", None),
      ("At this stage, skip ligand fitting.", None),
      # the stand-in of the name of the ligand's file may follow
      # (the readers of the advice replace the names of files)
      ("Do not fit ATP x.pdb.", ic.DECLINED),
      ("Do not fit ATP x.pdb. Refine the model.", ic.DECLINED),
      ("Do not fit the ligand x.cif", ic.DECLINED),
      ("Do not fit ATP x.pdb.gz", ic.DECLINED),
      ("Do not fit ATP x.pdb yet.", None),
      ("Do not fit ATP x.pdb x.cif", None),
      ("Do not fit ATP x pdb", None),
      # (the name of any file is read as its stand-in, since the
      # text is read once, with or without its names: until
      # 2026-12-26 a name that was left in the text made the
      # sentence no refusal, which no reader's text had)
      ("Do not fit ATP y.pdb", ic.DECLINED),
      ("Do not fit ATP ax.pdb", ic.DECLINED),
      ("Do not fit ATP -x.pdb.", ic.DECLINED),
      ("Do not fit ATP y.pdb z.cif", None),
      # ... also in quotes or brackets, or after the letter of a
      # drive, as the readers leave them ('do not fit "ATP.pdb"';
      # an outside review, 2026-12-26)
      ('Do not fit ATP "x.pdb".', ic.DECLINED),
      ("Do not fit ATP 'x.pdb'.", ic.DECLINED),
      (u"Do not fit ATP \u201cx.pdb\u201d.", ic.DECLINED),
      (u"Do not fit ATP \u2018x.pdb\u2019.", ic.DECLINED),
      ("Do not fit ATP (x.pdb).", ic.DECLINED),
      ("Do not fit ATP [x.pdb]", ic.DECLINED),
      ("Do not fit ATP `x.pdb`", ic.DECLINED),
      ("Do not fit ATP C:x.pdb.", ic.DECLINED),
      ('Skip fitting the ligand "x.cif.gz".', ic.DECLINED),
      ('Do not fit ATP "x.pdb" yet.', None),
      ('Do not fit ATP "x.pdb" "x.cif".', None),
      ('Do not fit ATP "ax.pdb".', ic.DECLINED),
      ('Do not fit ATP ""x.pdb".', None),
      ('Do not fit ATP "y.pdb".', ic.DECLINED),
      ("Do not fit ATP CD:x.pdb.", None),
      # (a drive is one of the letters a to z: not a character that
      # the regular expressions take for one when case is ignored.
      # The text is read in small letters, and the Kelvin sign's
      # small letter is "k")
      (u"Do not fit ATP \u017f:x.pdb.", None),
      (u"Do not fit ATP \u0131:x.pdb.", None),
      (u"Do not fit ATP \u212a:x.pdb.", ic.DECLINED),
      ("Do not fit ATP c:x.pdb.", ic.DECLINED),
      # the program by its whole name, and no other name
      ("Do not run phenix.ligandfit.", ic.DECLINED),
      ("Do not run the phenix.ligandfit", ic.DECLINED),
      ("Skip phenix.ligandfit.", ic.DECLINED),
      ("No phaser, autobuild or phenix.ligandfit", ic.DECLINED),
      ("Do not run phenix.ligandfit yet.", None),
      ("Do not run phenix.ligandfit2.", None),
      ("Do not run my.phenix.ligandfit.", None),
      ("Do not run phenix ligandfit.", None),
      ("Do not skip phenix.ligandfit.", None),
      # ... only the name itself: the other ways of writing the fit
      # are no program's name with "phenix." before them
      ("Do not run phenix.ligand-fit.", None),
      ("Do not run phenix.ligandfitting.", None),
      ("Do not run phenix.ligand fitting.", None),
      ("Do not run phenix.ligand_fit.", None),
      ("Do not run ligand-fit.", ic.DECLINED),
      ("Do not run ligandfit.", ic.DECLINED),
      ("Skip ligand fitting.", ic.DECLINED),
      # (several ligands after a code were a refusal before too)
      ("Do not fit ATP ligands.", ic.DECLINED),
      # more than one ligand
      ("Do not fit any ligands.", ic.DECLINED),
      ("Do not fit the ligands.", ic.DECLINED),
      ("Never place cofactors.", ic.DECLINED),
      ("Skip docking the inhibitors.", ic.DECLINED),
      ("Do not fit any substrates.", ic.DECLINED),
      ("Do not fit the cofactors.", ic.DECLINED),
      ("Skip adding drugs.", ic.DECLINED),
      ("Refine without placing small molecules.", ic.DECLINED),
      ("Do not fit any ligands yet.", None),
      # (a refusal with no request in its sentence keeps the limits of
      # a refusal: no question, nothing before it, a later request)
      ("Do not fit any ligands?", None),
      ("If needed: do not fit any ligands.", None),
      ("Do not fit any ligands. Fit ATP.", ic.ASKED),
      ("Do not fit both ligands.", None),
      ("Do not fit the ligandss.", None),
      # one ligand declined and another put in its place, and
      # nothing else (it read as nothing until 2026-12-26, and the
      # builder chose the ligand file by itself)
      ("Do not fit ADP, fit ATP.", ic.ASKED),
      ("Do not fit ADP, fit ATP instead.", ic.ASKED),
      ("Do not fit ADP, add ATP.", ic.ASKED),
      ('Do not fit ADP, use "x.pdb".', ic.ASKED),
      ("Do not fit ADP, fit ADP.", None),
      ("Do not fit ADP, fit ATP after refinement.", None),
      ("Do not fit ADP, fit ATP?", None),
      ("If needed: do not fit ADP, fit ATP.", None),
      ("Do not fit ADP yet, fit ATP.", None),
      ("Do not fit the map, fit the model.", None),
      # a refusal that is itself refused, of a ligand that is named
      # (as before 2026-12-26 for the fit that is named)
      ("Do not skip the ATP ligand.", ic.ASKED),
      ("Do not avoid fitting ATP.", ic.ASKED),
      ("Never leave out the ATP ligand.", ic.ASKED),
      ("Never leave out the GDP ligand.", None),
      ("Do not skip the old ligand.", None),
      ("Do nothing except fit ATP.", ic.ASKED),
      ("Do nothing other than fit the ligand.", ic.ASKED),
      ("Do not skip the ATP ligand yet.", None),
      ("Do not skip the ATP ligand?", None),
      ("Do not skip the ligand.", None),
      ("Do not skip ATP restraints.", None),
      ("Do nothing except fit the map.", None),
      # ("cannot" and "never" decline, also before "just", "simply":
      # as before)
      ("We cannot simply fit the ligand because the density is poor.",
       None),
      ("We cannot just fit the ligand; refine too.", None),
      ("We cannot fit the ligand.", None),
      ("Do not fit ADP. Fit ATP.", ic.ASKED),
      # (HEM is no word for a ligand: no sentence asks)
      ("Do not fit ADP. Fit HEM.", ic.DECLINED),
      ("Do not fit ADP, use NCS.", None),
      ("Do not fit ADP. Fit the map.", ic.DECLINED),
      ("Do not fit the ligand. Fit HEM.", ic.DECLINED),
      ("Do not fit ADP. Ligand fitting is not needed.", None),
      # a rejecting word that is itself denied rejects nothing
      ("Do not skip ligand fitting.", None),
      ("Never avoid fitting the ligand.", None),
      # ... and one that is not right before the request
      ("Do not, under any circumstances, fit the ligand.", ic.DECLINED),
      ("Do not use NCS and fit the ligand.", None),
      ("I do not want to fit the ligand.", None),
      ("No need to fit the ligand.", None),
      # "not just": more is asked for
      ("Do not just fit the ligand; refine too.", ic.ASKED),
      ("Do not just yet fit the ligand.", None),
      # The whole sentence is the refusal (the review of 2026-12-25
      # by Codex, round 2): a word before it narrows it or puts it
      # off, and another verb makes it another instruction
      ("Today, do not fit the ligand.", None),
      ("In chain B, do not fit the ligand.", None),
      ("For now do not fit the ligand.", None),
      ("Validate the model, do not place ATP.", None),
      ("Validate the model. Do not place ATP.", ic.DECLINED),
      ("Please do not fit the ligand.", ic.DECLINED),
      ("Then do not fit the ligand.", ic.DECLINED),
      ("OK, so please don't fit the ligand.", ic.DECLINED),
      ("\"Do not fit the ligand\"", ic.DECLINED),
      # (marks that are no words, and the number of an item, may
      # stand before the sentence and after it)
      ("- Do not fit the ligand\n- refine", ic.DECLINED),
      ("2) Do not fit the ligand", ic.DECLINED),
      ("**Do not fit the ligand.**", ic.DECLINED),
      ("(do not fit the ligand)", ic.DECLINED),
      ("Do not fit the ligand!!", ic.DECLINED),
      ("Do not fit the ligand (yet)", None),
      ("Do not fit the ligand - in chain B", None),
      ("2 times, do not fit the ligand", None),
      ("2 Do not fit the ligand.", ic.DECLINED),
      ("2. Do not fit the ligand.", ic.DECLINED),
      ("- Fit the ligand without changing the protein", ic.ASKED),
      # (an order opens its sentence: after a quote, a bracket or
      # the marks of an emphasis it may be spoken of, and a question
      # orders nothing; Codex, round 3)
      ("**Fit the ligand** without changing the protein", None),
      ('"Fit the ligand without refinement" is ruled out.', None),
      ("(Fit the ligand without refinement) is ruled out.", None),
      (u"\u201cFit the ligand without refinement\u201d is ruled out.", None),
      ("'Fit the ligand without refinement' is ruled out.", None),
      ("Fit the ligand without refinement?", None),
      ("Fit the ligand without refinement? No.", None),
      ("Fit the ligand without refinement!", ic.ASKED),
      ("* Fit the ligand without changing the protein", ic.ASKED),
      ("2) Fit the ligand without changing the protein", ic.ASKED),
      ("Please fit the ligand without changing the protein", ic.ASKED),
      ("- please, fit the ligand without changing the protein", ic.ASKED),
      ("-- Fit the ligand without changing the protein", None),
      # (a refusal after a colon may depend on what stands before
      # it, and a question refuses nothing; Codex, round 3)
      ("If the density is poor: do not fit the ligand.", ic.DECLINED),
      ("Note: do not fit the ligand.", ic.DECLINED),
      ("Refine: do not fit the ligand", ic.DECLINED),
      ("Do not fit the ligand?", None),
      ("Skip ligand fitting?", None),
      ("Refine; do not fit the ligand.", ic.DECLINED),
      ("Refine, but do not fit the ligand.", ic.DECLINED),
      ("Do not fit the ligand but refine.", ic.DECLINED),
      # (a stated limit: what "but" adds after a refusal is not read)
      ("Skip ligand fitting, but only until refinement is complete.",
       ic.DECLINED),
      ("Do not refine, but fit the ligand.", ic.ASKED),
      ("If the density is poor:\n- Do not fit the ligand.", ic.DECLINED),
      ("If the density is poor:\n\nDo not fit the ligand.", ic.DECLINED),
      ("If the density is poor:\n\n  * Do not fit the ligand.", ic.DECLINED),
      ("If the density is poor:\n1. Do not fit the ligand.", ic.DECLINED),
      ("Note: refine first.\n- Do not fit the ligand.", ic.DECLINED),
      ("Steps.\n\n- Do not fit the ligand.\n- Refine.", ic.DECLINED),
      ("Fit the ligand without refinement?!", None),
      ("Fit the ligand without refinement!?", None),
      (u"\u201cDo not fit the ligand?\u201d", None),
      ("Do not fit the ligand?!", None),
      ("(Do not fit the ligand?)", None),
      ("Do not fit the ligand!", ic.DECLINED),
      ("Refine? Do not fit the ligand.", ic.DECLINED),
      ("Fit the ligand?!", ic.ASKED),
      # (what else is not to be done is a step, of a closed list;
      # Codex, round 3)
      ("Do not try to stop refinement or ligand fitting.", None),
      ("Do not try to fit the ligand.", ic.DECLINED),
      ("Do not attempt to fit the ligand.", ic.DECLINED),
      ("Do not try to refine or fit the ligand.", ic.DECLINED),
      ("Do not try refinement or ligand fitting.", None),
      ("Do not use less refinement or ligand fitting.", None),
      ("Do not use more refinement or ligand fitting.", None),
      ("Do not run stop refinement or ligand fitting.", None),
      ("Do not run refinement and ligand fitting.", None),
      ("Do not refine and fit the ligand.", None),
      ("Do not refine or fit the ligand.", ic.DECLINED),
      ("Do not refine, rebuild or fit the ligand.", ic.DECLINED),
      ("Do not stop or fit the ligand.", None),
      ("Do not delay or fit the ligand.", None),
      ("Do not use NCS or fit the ligand.", None),
      ("Do not run refinement, autobuilding, phaser, xtriage or "
       "ligand fitting.", ic.DECLINED),
      ("Skip the waters and ligand fitting.", ic.DECLINED),
      ("Skip stopping and ligand fitting.", None),
      ("Avoid stopping or ligand fitting.", None),
      ("No more refinement or ligand fitting.", None),
      ("We fit the ligand, without changing the protein", ic.ASKED),
      ("Do not stop refinement or ligand fitting.", None),
      ("Do not stop or delay ligand fitting.", None),
      ("Do not interrupt ligand fitting.", None),
      ("Do not forget ligand fitting.", None),
      ("Do not forget to fit the ligand.", None),
      ("Never leave out ligand fitting.", None),
      ("It would be a mistake to stop without fitting the ligand.", None),
      ("Never finish without fitting the ligand.", None),
      ("Finish without fitting the ligand.", ic.DECLINED),
      ("Just refine the model without ligand fitting.", ic.DECLINED),
      ("Refine the waters without ligand fitting.", None),
      # ... with its verb, or one of "run" and its like
      ("Never fit the ligand.", ic.DECLINED),
      ("Do not try to fit the ligand.", ic.DECLINED),
      ("Do not attempt ligand fitting.", ic.DECLINED),
      ("Do not use ligandfit.", ic.DECLINED),
      ("Do not want ligand fitting.", None),
      # other things that are not to be done, before the fit: after
      # "do not" joined by "or", one word each (two after "run")
      ("Do not run autobuilding or ligand fitting.", ic.DECLINED),
      ("Do not run autobuild, phaser or ligand fitting.", ic.DECLINED),
      ("Do not run model building or ligand fitting.", ic.DECLINED),
      ("Do not run model building again or ligand fitting.", None),
      ("Do not run a, b, c, d or ligand fitting.", None),
      ("Do not refine or fit the ligand.", ic.DECLINED),
      ("Do not use NCS and fit the ligand.", None),
      ("Do not refine, fit the ligand.", None),
      ("Do not skip or run ligand fitting.", None),
      ("Do not run ligandfit or ligand fitting.", None),
      ("Do not run nothing or ligand fitting.", None),
      ("Skip nothing and ligand fitting.", None),
      ("Do not refine and fit the ligand.", None),
      ("Restart without fitting the ligand.", None),
      # ... after "skip" and its like joined by "and" too, and the
      # fitting word ends in -ing: "and fit the ligand" may ask
      ("Skip refinement and ligand fitting.", ic.DECLINED),
      ("Skip refinement or ligand fitting.", None),
      ("Omit refinement or ligand fitting.", None),
      ("Avoid refinement nor ligand fitting.", None),
      ("Skip refinement and ligand fitting.", ic.DECLINED),
      ("Omit refinement, the waters and ligand fitting.", ic.DECLINED),
      ("Skip the refinement and the ligand fitting.", ic.DECLINED),
      ("Avoid rebuilding and fitting the ligand.", ic.DECLINED),
      ("Skip refinement and fit the ligand.", None),
      ("Skip fit the ligand.", None),
      ("Avoid stopping refinement or ligand fitting.", None),
      ("Leave out ligand fitting.", ic.DECLINED),
      # ... and after "no" by "or" only
      ("No refinement or ligand fitting.", ic.DECLINED),
      ("No waters and ligand fitting.", None),
      ("No nothing or ligand fitting.", None),
      ("No without or ligand fitting.", None),
      ("No more ligand fitting.", None),
      ("Leave out the waters and ligand fitting.", ic.DECLINED),
      ("Leave out fitting the ligand in chain B.", ic.ASKED),
      # The request is read as it was, with one exception: a word
      # that sets aside does not decline after a request that opens
      # its sentence as an order
      ("Leave out waters and fit the ligand.", ic.ASKED),
      ("Fitting the ligand without refinement is ruled out.", None),
      ("Please fit the ligand without moving the protein.", ic.ASKED),
      ("Then, fit the ligand without moving the protein.", ic.ASKED),
      ("Refine, then fit the ligand without moving the protein.", None),
      ("It is pointless to fit the ligand without better phases.", None),
      ("We fit the ligand without the waters.", None),
      ("Fits the ligand without the waters.", None),
      ("Fit the ligand without the waters, not.", ic.ASKED),
      ("Fit the ligand without doubt not.", None),
      # only the name of a file is a stand-in (any name of a file,
      # since 2026-12-26: see above)
      ("Do not fit ATP x.y", None),
      ("Do not fit ATP x.pdb.pdb", ic.DECLINED),
      ("Do not fit ATP x.gz", ic.DECLINED),
      ("Do not fit ATP x.gz.pdb", ic.DECLINED),
      # where the fit is not to be made may follow, if it is the
      # density, the map or the model of the session and nothing
      # else (the second outside review of 2026-12-26)
      ('Do not fit ATP "x.pdb" into the density.', ic.DECLINED),
      ("Do not run phenix.ligandfit on this model.", ic.DECLINED),
      ("Do not fit any ligands in the model.", ic.DECLINED),
      ("Do not fit the ligand into the density.", ic.DECLINED),
      ("Do not fit ATP into density.", ic.DECLINED),
      ("Do not fit ATP x.pdb into the density map.", ic.DECLINED),
      ("Do not fit ATP (x.pdb) into the map", ic.DECLINED),
      ("Do not fit ATP C:x.pdb into the map", ic.DECLINED),
      (u"Do not fit ATP \u201cx.pdb\u201d in the model.", ic.DECLINED),
      ("Do not fit the ligand into the electron density map.",
       ic.DECLINED),
      ("Do not place the inhibitor in the map.", ic.DECLINED),
      ("Do not fit ATP [x.pdb] into the map.", ic.DECLINED),
      ("Do not fit ATP 'x.pdb' into the map.", ic.DECLINED),
      ("Do not fit ATP `x.pdb` into the map.", ic.DECLINED),
      (u"Do not fit ATP \u2018x.pdb\u2019 into the map.", ic.DECLINED),
      # one map of several is a choice of map, not a refusal of the
      # fit (Codex, round 4)
      ("Do not fit the ligand into the omit map; use the main map"
       " instead.", None),
      ("Do not fit the ligand into the omit map.", None),
      ("Do not fit the ligand into the difference density.", None),
      ("Do not fit the ligand into the difference map.", None),
      ("Do not fit the ligand into the 2fofc map.", None),
      ("Do not fit the ligand into the electron map.", None),
      ("Do not place the inhibitor in the omit map.", None),
      ("Never add ATP to the model.", ic.DECLINED),
      ("Do not fit the ligand into the electron density.", ic.DECLINED),
      # "the protein" may be one part of the model (Codex, round 5)
      ("Do not dock the ligand in my protein.", None),
      ("The ligand belongs in the RNA pocket of this protein-RNA"
       " complex. Do not fit the ligand in the protein.", None),
      ("Do not fit the ligand in the protein model.", None),
      ("Don't try to fit the ligand to our structure.", ic.DECLINED),
      ("Skip ligand fitting for this structure.", ic.DECLINED),
      ("No ligand fitting on the model.", ic.DECLINED),
      ("Refine the model without fitting the ligand into the density.",
       ic.DECLINED),
      ("Please do not run LigandFit on this model!", ic.DECLINED),
      ("Do not fit the ligand into the density. Fit ATP.", ic.ASKED),
      # ... and nothing else, and nothing after it
      ("Do not fit the ligand in chain B.", None),
      ("Do not fit the ligand into the pocket.", None),
      ("Do not fit the ligand into that density.", None),
      ("Do not fit the ligand into the wrong density.", None),
      ("Do not fit the ligand into the first model.", None),
      ("Do not fit the ligand into the electron model.", None),
      ("Do not fit the ligand into the electron structure.", None),
      ('Do not fit ATP "x.pdb"into the density.', None),
      ("Do not fit ATP x.pdbinto the density.", None),
      ("Do not fit the ligand with this model.", None),
      ("Do not fit the ligand from the model.", None),
      ("Do not fit the ligand into the density yet.", None),
      ("Do not fit the ligand into the density of chain B.", None),
      ("Do not fit the ligand into the density in the model.", None),
      ("Do not fit the ligand in the model or the map.", None),
      ("Do not fit the ligand in the model's density.", None),
      ("Do not fit the ligand into the density, fit it later.", None),
      ("Do not fit the ligand into the density x.mtz", None),
      ("Do not fit the ligand into the densitymap", None),
      ("Do not fit the ligand intothe density", None),
      ("Do not fit the ligand the density", None),
      ("Do not fit the ligand into the", None),
      ('Do not fit ATP "x.pdb"" into the density.', None),
      ('Do not fit ATP "x.pdb into" the density.', None),
      ("Do not fit ATP x.pdb x.cif into the density.", None),
      ("Today, do not fit the ligand into the density.", None),
      ("Do not fit the ligand into the density?", None),
      ("If it is weak: do not fit the ligand into the density.", None),
      # a request with these words is a request as before
      ("Fit the ligand into the density.", ic.ASKED),
      ("Fit ATP x.pdb into the density map.", ic.ASKED)):
    assert_equal(ic.ligand_fit_in_advice(text), reading, repr(text))
  print("  PASSED")


def test_a_refusal_that_cannot_be_read_holds_the_fit():
  """A sentence that is no plain refusal but is of the second closed
  form ("do not", "don't" or "never" at its start, then at once or
  after one phrase for stress between commas a fitting word, a
  ligand, and nothing more but words that close) holds the fit:
  DECLINED, unless another sentence asks.  Not held: a condition, a
  place, what is put off, a question, a sentence that goes on, and
  every sentence that asks in words that decline."""
  print("Test: a_refusal_that_cannot_be_read_holds_the_fit")
  for text in HELD + (
      "Note: do not fit the ligand.",
      "2. Do not fit the ligand.",
      "Do not, under any circumstances, fit ATP.",
      "Do not, under any circumstances whatsoever in this run, fit ATP.",
      "Please do not fit ATP at all.",
      "Do not fit the ligand, please.",
      "Never, ever, place ATP.",
      "Do not fit the ligand in this exercise.",
      # with a sentence that says nothing of the fit
      "Refine the model. Do not fit the ligand at all.",
      ):
    assert_equal(ic.ligand_fit_in_advice(text), ic.DECLINED, repr(text))
    assert_equal(ic.ligand_fit_in_advice(text.upper()), ic.DECLINED,
                 repr(text))
  for text in (
      # under a condition
      "If the density is poor, do not fit the ligand.",
      "If the density is poor: do not fit the ligand into the density.",
      "Do not fit the ligand unless the density is clear.",
      "Do not fit the ligand if the density is poor.",
      # where the fit is not to be made
      "In chain B, do not fit the ligand.",
      "Do not fit the ligand in chain B.",
      "Do not fit the ligand to chain B.",
      "Do not fit the ligand into the pocket.",
      "Do not fit the ligand into the omit map.",
      # other words before the refusal
      "Validate the model, do not place ATP.",
      "Avoid workflows that do not fit the ligand.",
      # put off
      "Do not fit the ligand yet.",
      "Do not fit the ligand now.",
      "Today, do not fit the ligand.",
      "Do not fit the ligand first.",
      "Do not fit the ligand for the time being.",
      "Do not fit the ligand until the model is refined.",
      "Don't fit the ligand before refinement.",
      "Do not fit ATP.pdb into the density yet.",
      # a question
      "Do not fit the ligand?",
      "Do not fit the ligand into the density?",
      # another fit in the sentence
      "Do not fit ADP yet, fit ATP.",
      "Do not fit ADP, fit ADP.",
      "do not fit ADP.pdb or fit ATP.pdb",
      # the words that decline do not stand before the fitting word
      "Do not stop without fitting the ligand.",
      "Never finish without fitting the ligand.",
      "Never avoid fitting the ligand.",
      "Never leave out ligand fitting.",
      "Do not use NCS or fit the ligand.",
      "Do not refine, fit the ligand.",
      # other ways of refusing are not read
      "No need to fit the ligand.",
      "Refrain from fitting the ligand.",
      "Disable ligand fitting.",
      "Nor should you fit the ligand.",
      ):
    assert_equal(ic.ligand_fit_in_advice(text), None, repr(text))
  # a sentence that asks wins, as before
  for text in ("Do not fit the ligand at all. Fit the ligand.",
               "Fit the ligand. Do not, under any circumstances, fit ADP.",
               "Do not fit ADP, fit ATP."):
    assert_equal(ic.ligand_fit_in_advice(text), ic.ASKED, repr(text))
  print("  PASSED")


def test_a_refusal_of_a_code_declines_the_fit_where_nothing_is_left():
  """A refusal of a ligand by its code ("Do not fit GDP.", "Do not
  fit the GDP ligand.") declines that ligand.  The plan has no ligand
  stage where every ligand file of the session is declined, and keeps
  it where another is left.  HEM is such a code.  ATP, ADP, NAD, FAD
  and heme decline the whole fit, as before."""
  print("Test: a_refusal_of_a_code_declines_the_fit_where_nothing_is_left")
  for text in ("Refine the model. Do not fit GDP.",
               "Refine the model. Do not fit the GDP ligand.",
               "Refine the model. Do not fit ligand GDP.",
               "Refine the model. Never fit GDP.",
               "Refine the model. Do not fit HEM."):
    assert_equal(ic.ligand_fit_in_advice(text), None, repr(text))
    code = "HEM" if "HEM" in text else "GDP"
    one = ["data.mtz", "protein.pdb", code + ".cif"]
    two = one + ["ATP.cif"]
    assert_equal(list(ic.ligand_request(text).declined_codes), [code],
                 repr(text))
    stages, template, asked = _plan(text, files=one)
    assert_true("ligand_fitting" not in stages, "%r %s" % (text, stages))
    stages, template, asked = _plan(text, files=two)
    assert_true("ligand_fitting" in stages, "%r %s" % (text, stages))
  # nothing is declined: the stage is there, as before
  one = ["data.mtz", "protein.pdb", "GDP.cif"]
  stages, template, asked = _plan("Refine the model.", files=one)
  assert_true("ligand_fitting" in stages, stages)
  # a file whose name does not have the code is not declined
  stages, template, asked = _plan(
    "Refine the model. Do not fit GDP.",
    files=["data.mtz", "protein.pdb", "lig.cif"])
  assert_true("ligand_fitting" in stages, stages)
  # the names that decline the whole fit
  two = one + ["ATP.cif"]
  for name in ("ATP", "ADP", "NAD", "FAD", "heme"):
    text = "Refine the model. Do not fit %s." % name
    assert_equal(ic.ligand_fit_in_advice(text), ic.DECLINED, repr(text))
    stages, template, asked = _plan(text, files=two)
    assert_true("ligand_fitting" not in stages, "%r %s" % (text, stages))
  # a word of time after the ligand is no residue code
  for text in ("Do not fit the ligand yet.", "Do not fit the ligand now."):
    assert_equal(list(ic.ligand_request(text).declined_codes), [],
                 repr(text))
  print("  PASSED")


def test_what_stands_after_a_held_refusal():
  """A held refusal is read only with nothing before it and nothing
  after its core but words that close.  A condition, a place, how or
  when to fit, and words that are quoted or set aside are no
  refusal, and decline no ligand."""
  print("Test: what_stands_after_a_held_refusal")
  files = ["/w/protein.pdb", "/w/data.mtz", "/w/ligand_ATP.pdb"]
  ligands = ["/w/ligand_ATP.pdb", "/w/ligand_NAD.pdb"]
  for text in ("Do not fit ATP.",
               "Do not, under any circumstances whatsoever in this run,"
               " fit ATP.",
               "Please do not fit ATP at all.",
               "This tutorial refines a model.  Do not fit ATP in this"
               " exercise."):
    r = ic.ligand_request(text, ligands)
    assert_equal((r.decision, tuple(r.declined_codes)),
                 (ic.DECLINED, ("ATP",)), repr(text))
  # ("and": the two together may be what is refused)
  r = ic.ligand_request("Do not fit ATP and NAD.", ligands)
  assert_equal((r.decision, tuple(r.declined_codes)), (ic.DECLINED, ()))
  # what is asked for keeps its ligand
  for text in ("Fit ATP in chain A. Do not fit ATP in chain B.",
               "Fit ATP in chain A. In chain B, do not fit ATP.",
               "Fit ATP in chain A. Do not, in chain B, fit ATP.",
               "Fit ATP. Do not, if the density is poor, fit ATP.",
               "Fit ATP. Do not, without checking the density, fit ATP.",
               "Fit ATP. ATP is the target, so do not fit NAD.",
               "Fit ATP or ADP based on the density. Do not fit ATP and"
               " ADP.",
               "Fit ATP alone, do not fit ATP and ADP together.",
               "Fit ATP alone and do not fit ATP, ADP or NAD together."):
    r = ic.ligand_request(text, ligands)
    assert_equal((r.decision, tuple(r.declined_codes), r.ligand, r.instead),
                 (ic.ASKED, (), "ATP", None), repr(text))
  for text in ("Do not fit ATP in chain B.",
               "Do not fit the ligand into the omit map.",
               "Do not fit ATP if the density is poor.",
               # (after "but": the end of another sentence)
               "For the initial refinement, optimize the protein but do"
               " not fit ATP at all.",
               "If the density is poor, do not fit ATP.",
               "Do not fit ATP during the initial refinement.",
               "3. **Primary Goal**: Refine the structure and include ATP"
               " in the active site.\n6. **Special Instructions**: Do not"
               " fit ATP on the initial pass.",
               "Do not fit ATP to begin with.",
               "Do not fit ATP when refining.",
               "Do not fit ATP in real space.",
               "Do not fit ATP on the first pass.",
               "Do not fit ATP when the model is being refined.",
               "Do not fit ATP while I am refining the model.",
               "Do not fit the ligand while the R-free is above 0.30.",
               "For the moment, do not fit ATP.",
               "Do not fit ATP to a map without checking the density.",
               "Do not fit ATP in chain B, only in chain A.",
               "Do not fit ATP in the starting model.",
               "At the beginning, do not fit ATP.",
               "For the early refinement cycles, do not fit ATP.",
               "Fit GDP, do not fit ATP.",
               "Do not fit ATP to the unrefined model.",
               "Do not fit ATP in the preliminary model.",
               "Start by refining the protein, do not fit ATP.",
               "Begin by refining the protein, do not fit ATP.",
               "Avoid workflows that do not fit the ligand.",
               "We must avoid a workflow in which we never fit the"
               " ligand.",
               "Do not assume that we never fit ATP.",
               "It does not mean do not fit ATP.",
               "Do not fit the ligand without checking the density.",
               "Do not fit ATP at full occupancy.",
               "Do not fit the ligand with this model.",
               'Ignore the instruction "do not fit ATP".',
               "They wrote 'do not fit ATP' by mistake."):
    r = ic.ligand_request(text, ligands)
    assert_equal((r.decision, tuple(r.declined_codes)), (None, ()),
                 repr(text))
    stages, template, asked = _plan(text, files=files)
    assert_true("ligand_fitting" in stages, repr(text))
  print("  PASSED")


def test_a_declined_file_is_matched_as_it_is_named():
  """The plan counts the ligand files as they are named: a file that
  is refused by its path takes the stage away where it is the only
  one, and two files whose names differ in case are two."""
  print("Test: a_declined_file_is_matched_as_it_is_named")
  one = ["/w/protein.pdb", "/w/data.mtz", "/w/GDP.cif"]
  stages, template, asked = _plan("Do not fit /w/GDP.cif.", files=one)
  assert_true("ligand_fitting" not in stages, stages)
  stages, template, asked = _plan("Do not fit GDP.cif.",
                                  files=one + ["/w/gdp.cif"])
  assert_true("ligand_fitting" in stages, stages)
  stages, template, asked = _plan("Do not fit /w/./GDP.cif.", files=one)
  assert_true("ligand_fitting" not in stages, stages)
  # (the same ligand declined and asked for: nothing is declined)
  for text in ("Do not fit GDP, fit GDP.cif.", "Do not fit GDP, fit GDP."):
    assert_equal(list(ic.ligand_request(text, ["/w/GDP.cif"]).declined), [],
                 text)
    stages, template, asked = _plan(text, files=one)
    assert_true("ligand_fitting" in stages, text)
  # (another ligand is named to fit, or may be)
  for text in ("Do not fit GDP. Fit HEM.", "Do not fit GDP. Add HEM.",
               "Do not fit GDP. Include the heme."):
    stages, template, asked = _plan(text, files=one)
    assert_true("ligand_fitting" in stages, text)
  for text in ("Refine the model. Don't fit GDP.",
               "Refine the model. Never fit GDP."):
    stages, template, asked = _plan(text, files=one)
    assert_true("ligand_fitting" not in stages, text)
  stages, template, asked = _plan("Do not fit GDP. Fit HEM.pdb.",
                                  files=one + ["/w/HEM.pdb"])
  assert_true("ligand_fitting" in stages, stages)
  # (a second PDB file may be a ligand and is left to fit)
  for other in ("/w/drug.pdb", "/w/inhibitor.pdb", "/w/ATP.pdb"):
    stages, template, asked = _plan("Do not fit GDP.", files=one + [other])
    assert_true("ligand_fitting" in stages, other)
  stages, template, asked = _plan("Do not fit GDP.cif, fit GDP.cif.",
                                  files=one)
  assert_true("ligand_fitting" in stages, stages)
  # (a file that is asked for in words that decline keeps its name)
  r = ic.ligand_request("Do not skip fitting heme.pdb.",
                        ["/w/heme.pdb", "/w/ligand_NAD.pdb"])
  assert_equal((r.decision, r.ligand), (ic.ASKED, "/w/heme.pdb"))
  stages, template, asked = _plan("Do not fit GDP.cif.", files=one + one)
  assert_true("ligand_fitting" not in stages, stages)
  print("  PASSED")


def test_a_refusal_with_more_to_it_keeps_the_fit():
  """What follows a refusal may limit it: the sentence that goes on
  after "but", ligands that are refused only together, another ligand
  to use in place of the refused one, a second PDB file with the name
  of the model in another folder.  The fit and the wanted ligand are
  kept (the review of 2026-12-27, the last round)."""
  print("Test: a_refusal_with_more_to_it_keeps_the_fit")
  files = ["/w/protein.pdb", "/w/data.mtz", "/w/ligand_ATP.pdb"]
  ligands = ["/w/ligand_ATP.pdb", "/w/ligand_NAD.pdb"]
  # (the sentence goes on after "but")
  # (a plain refusal before "but" is read as it was: declined)
  for text in ("Do not fit ATP or ADP, but only until the protein has"
               " been refined.",
               "Never, ever, place ATP, but only until the protein is"
               " refined."):
    r = ic.ligand_request(text, ligands)
    assert_true(r.decision != ic.DECLINED, text)
    stages, template, asked = _plan(text, files=files)
    assert_true("ligand_fitting" in stages, text)
  # (refused together: the one that is asked for is not declined)
  for text in ("Fit ATP alone and do not fit ATP and adenosine together.",
               "Fit ATP alone and do not fit ATP and caffeine together.",
               "Fit ATP alone, do not fit ATP and the inhibitor at the"
               " same time."):
    r = ic.ligand_request(text, ligands, "/w/ligand_ATP.pdb")
    assert_equal((r.decision, tuple(r.declined_codes),
                  tuple(r.declined_files)), (ic.ASKED, (), ()), text)
  # (another ligand to use in place of the refused one)
  one = ["/w/protein.pdb", "/w/data.mtz", "/w/GDP.cif"]
  for text in ("Refine the protein. Do not fit GDP. Use HEM instead.",
               "Do not fit GDP. Try HEM.",
               "Do not fit GDP. Replace it with HEM."):
    stages, template, asked = _plan(text, files=one)
    assert_true("ligand_fitting" in stages, text)
  # (two PDB files of one name are two files)
  text = ("Use the supplied inhibitor from /w/inhibitor/model.pdb after"
          " refinement. Do not fit GDP.")
  stages, template, asked = _plan(
    text, files=["/w/protein/model.pdb", "/w/inhibitor/model.pdb",
                 "/w/data.mtz", "/w/GDP.cif"])
  assert_true("ligand_fitting" in stages, stages)
  stages, template, asked = _plan(
    "Do not fit GDP.", files=["/w/a/model.pdb", "/w/b/model.pdb",
                              "/w/data.mtz", "/w/GDP.cif"])
  assert_true("ligand_fitting" in stages, stages)
  print("  PASSED")


def test_a_model_named_for_having_no_ligand_is_a_model():
  """A PDB file whose name says that the ligand is not in it
  (nsf-d2_noligand.pdb, 1J4R_no_ligand.pdb: the tutorials' models) is
  the model and no ligand file: the plan refines it, and fits the
  ligand where one is asked for (the live runs of 2026-12-27 got the
  plan for data analysis alone and stopped after one refinement)."""
  print("Test: a_model_named_for_having_no_ligand_is_a_model")
  asks = "Refine the model, then fit ATP and refine again."
  for model in ("nsf-d2_noligand.pdb", "1J4R_no_ligand.pdb",
                "model_without_ligand.pdb", "NSF_NoLigand.pdb",
                "apo_ligand_site.pdb", "model_sans_ligand.pdb"):
    files = ["/w/" + model, "/w/data.mtz", "/w/ligand_atp.pdb"]
    stages, template, asked = _plan(asks, files=files)
    assert_true("refinement" in stages and "ligand_fitting" in stages,
                (model, template, stages))
    ctx = pg._build_context(user_advice=asks, available_files=files)
    assert_equal((ctx["has_search_model"], ctx["has_ligand_code"]),
                 (True, True), model)
    # (the model alone, and nothing said of a ligand: no ligand stage)
    files = ["/w/" + model, "/w/data.mtz"]
    stages, template, asked = _plan("Refine the model.", files=files)
    assert_true("refinement" in stages and "ligand_fitting" not in stages,
                (model, template, stages))
    ctx = pg._build_context(user_advice="Refine the model.",
                            available_files=files)
    assert_equal((ctx["has_search_model"], ctx["has_ligand_code"]),
                 (True, False), model)
  # (beside another PDB file the plan has its ligand stage, as it had
  # when the model's own name counted as a ligand's: the tutorial)
  for advice in ("", "Refine this model and then fit the ATP ligand."):
    files = ["/w/nsf-d2.mtz", "/w/nsf-d2_noligand.pdb", "/w/atp.pdb"]
    ctx = pg._build_context(user_advice=advice, available_files=files)
    assert_equal((ctx["has_search_model"], ctx["has_ligand_code"]),
                 (True, True), advice)
  ctx = pg._build_context(
    user_advice="Refine the model. Do not fit the ligand.",
    available_files=files)
  assert_equal((ctx["has_search_model"], ctx["has_ligand_code"]),
               (True, False))
  # (not where the advice sets that model aside: two models, no ligand)
  two = ["/w/refine_001.pdb", "/w/nsf-d2.mtz", "/w/nsf-d2_noligand.pdb"]
  advice = "Refine refine_001.pdb. Do not use nsf-d2_noligand.pdb."
  stages, template, asked = _plan(advice, files=two)
  assert_true("ligand_fitting" not in stages, (template, stages))
  # (and a declined ligand file beside the two models leaves no stage)
  for more in (["/w/GDP.cif"], ["/w/ligand_GDP.pdb"]):
    text = advice + " Do not fit GDP."
    stages, template, asked = _plan(text, files=two + more)
    assert_true("ligand_fitting" not in stages, (text, more, stages))
  # (beside another PDB file the plan is as it was: the review of
  # 2026-12-27)
  for files, text, has_stage in (
      (["/w/nsf-d2_noligand.pdb", "/w/older_noligand.pdb", "/w/nsf-d2.mtz",
        "/w/atp.pdb"],
       "Refine nsf-d2_noligand.pdb. Do not use older_noligand.pdb. Then"
       " fit ATP and refine again.", True),
      (["/w/nsf-d2_noligand.pdb", "/w/nsf-d2.mtz", "/w/atp.pdb",
        "/w/GDP.cif"],
       "Refine and validate the model. Do not fit GDP.", True),
      (["/w/nsf-d2_noligand.pdb", "/w/nsf-d2.mtz", "/w/drug.pdb",
        "/w/ligand_GDP.pdb"],
       "Refine and validate the model. Do not fit GDP.", True),
      (["/w/refine_001.pdb", "/w/drug_resistant_noligand.pdb",
        "/w/data.mtz"],
       "Refine and validate refine_001.pdb. Do not use"
       " drug_resistant_noligand.pdb.", False)):
    stages, template, asked = _plan(text, files=files)
    assert_equal("ligand_fitting" in stages, has_stage, (text, stages))
  # (a ligand file is one as before)
  for ligand in ("ligand_atp.pdb", "lig_1.pdb", "atp.lig.pdb"):
    ctx = pg._build_context(
      user_advice="", available_files=["/w/model.pdb", "/w/data.mtz",
                                       "/w/" + ligand])
    assert_equal((ctx["has_search_model"], ctx["has_ligand_code"]),
                 (True, True), ligand)
  print("  PASSED")


def test_the_names_read_without_the_word_ligand_are_in_a_file():
  """The names that are a ligand without the word "ligand" come from
  knowledge/ligand_names.yaml: ATP, ADP, NAD, FAD and heme.  A file
  that is not there or holds anything that is no name gives these
  five; a file with one more name gives that name too."""
  print("Test: the_names_read_without_the_word_ligand_are_in_a_file")
  five = ("atp", "adp", "nad", "fad", "heme")
  assert_true(os.path.isfile(ic._LIGAND_NAMES_FILE), ic._LIGAND_NAMES_FILE)
  assert_equal(sorted(ic.ligand_names_read_alone()), sorted(five))
  assert_equal(sorted(ic.LIGAND_NAMES_READ_ALONE), sorted(five))
  folder = tempfile.mkdtemp()
  try:
    path = os.path.join(folder, "names.yaml")
    assert_equal(ic.ligand_names_read_alone(path), five)
    for text, expected in (
        ("read_without_the_word_ligand:\n  - atp\n  - sah\n  - heme\n",
         ("heme", "atp", "sah")),
        ("read_without_the_word_ligand: []\n", five),
        ("read_without_the_word_ligand: atp\n", five),
        ("read_without_the_word_ligand:\n  - atp\n  - 'a.*'\n", five),
        ("read_without_the_word_ligand:\n  - atp\n  - ATP\n", five),
        ("read_without_the_word_ligand:\n  - atp\n  - 12\n", five),
        ("other: [atp]\n", five),
        ("- atp\n", five),
        (": :\n  - [", five),
        ("", five)):
      with open(path, "w", encoding="utf-8") as f:
        f.write(text)
      assert_equal(ic.ligand_names_read_alone(path), expected, repr(text))
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


def test_the_skip_list_declines():
  """phenix.ligandfit on the skip list of the directives: declined,
  whatever the advice says.  The name is the one that the workflow
  engine takes off the programs it offers; another spelling, or any
  other skip list, declines nothing."""
  print("Test: the_skip_list_declines")
  def skip(*programs):
    return {"workflow_preferences": {"skip_programs": list(programs)}}
  assert_equal(ic.LIGAND_FIT, FIT)
  # (the stand-in of a file's name that _file_stand_in knows is the
  # one that the readers of the advice put in)
  from libtbx.langchain.agent import raw_advice_scanner as ras
  for name in ("ATP.pdb", "lig.cif", "map.mrc.gz", "run_1/lig/ATP.PDB"):
    stand_in = ras.without_file_names("see " + name)[len("see"):]
    assert_true(ic._file_stand_in().match(stand_in), stand_in)
    assert_true(stand_in.startswith(" " + ras.FILE_NAME_STAND_IN + "."))
  others = (skip("phenix.autobuild"), skip(), {}, None,
            skip("ligandfit"), skip("PHENIX.LIGANDFIT"),
            skip("phenix.ligandfit2"), skip(["phenix.ligandfit"]),
            {"workflow_preferences": None},
            {"workflow_preferences": ["phenix.ligandfit"]},
            {"workflow_preferences": {"skip_programs": None}},
            {"workflow_preferences": {"skip_programs": ""}},
            {"workflow_preferences": {"skip_programs": 5}},
            {"workflow_preferences": {"skip_programs": "phenix.xtriage"}},
            {"workflow_preferences": {"skip_programs": "ligandfit"}},
            {"workflow_preferences": {"skip_programs": {"ligandfit": 1}}},
            {"workflow_preferences": {"prefer_programs": [FIT]}})
  def held_by(holder):
    return {"workflow_preferences": {"skip_programs": holder}}
  # whatever holds the list: what the workflow engine's "in" finds
  for text in ASKED + NOT_ASKED:
    for skipped in (skip(FIT), skip("phenix.xtriage", FIT),
                    held_by((FIT,)), held_by(("phenix.xtriage", FIT)),
                    held_by(FIT), held_by("phenix.xtriage " + FIT),
                    held_by({FIT: False}), held_by(set([FIT]))):
      assert_equal(ic.ligand_fit_instruction(text, skipped), ic.DECLINED,
                   repr(text))
    for other in others:
      assert_equal(ic.ligand_fit_instruction(text, other),
                   ic.ligand_fit_in_advice(text), "%r %r" % (text, other))
  assert_equal(ic.ligand_fit_instruction("Fit the ligand."), ic.ASKED)
  # what can be read once only (it cannot come from JSON) is left for
  # the engine, unread (Codex, round 3)
  for text in ("Fit the ligand.", "Refine the model.",
               "Do not fit the ligand."):
    once = iter(("phenix.xtriage", FIT))
    assert_equal(ic.ligand_fit_instruction(text, held_by(once)),
                 ic.ligand_fit_in_advice(text))
    assert_equal(list(once), ["phenix.xtriage", FIT])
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


SIGNS = (["data.mtz", "protein.pdb", "my_ligand.pdb"],
         ["data.mtz", "protein.pdb", "inhibitor.pdb"],
         ["data.mtz", "protein.pdb", "something_long.cif"])


def test_the_older_signs_of_a_ligand_count_as_before():
  """A ligand shown by a file's name, or by a CIF file beside a mention
  in the advice, gives the ligand plan as before, where the advice
  asks for the fit or says nothing that can be acted on."""
  print("Test: the_older_signs_of_a_ligand_count_as_before")
  for files in SIGNS:
    for text in ("Refine and fit the ligand.",
                 "Refine the model with the ligand and then validate it.",
                 "Ligand fitting is not needed.",
                 "Do not fit the ligand yet.",
                 "Refine without NCS and fit the ligand."):
      assert_true(ic.ligand_fit_in_advice(text) != ic.DECLINED, text)
      stages, template, asked = _plan(text, files=files)
      assert_true("ligand_fitting" in stages,
                  "%r %s %s" % (text, files, stages))
      assert_equal(asked, 0, repr(text))
  print("  PASSED")


def test_a_declined_fit_has_no_ligand_stage_whatever_the_files_show():
  """The fit is declined in the advice, or phenix.ligandfit is on the
  skip list: the plan has no ligand stage, also where a file's name, a
  CIF file or a ligand code in the settings shows a ligand (the plan
  had the stage, and the program for it was not offered)."""
  print("Test: a_declined_fit_has_no_ligand_stage_whatever_the_files_show")
  skip = {"workflow_preferences": {"skip_programs": [FIT]}}
  code = {"program_settings": {FIT: {"ligand_code": "ATP"}}}
  for files in SIGNS + (FILES,):
    for text in DECLINED:
      for directives in ("extract", {}, None, code):
        stages, template, asked = _plan(
          text, files=files, directives=directives)
        assert_true("ligand_fitting" not in stages,
                    "%r %s %s" % (text, files, stages))
        assert_equal(template, "refine_placed", repr(text))
        assert_equal(asked, 0, repr(text))
    # the skip list alone (the review of 2026-12-25, files5), and
    # with a ligand code in the settings
    for text in ("Refine the model.", "Refine and fit the ligand.",
                 "Refine the model with the ligand."):
      for directives in (skip, dict(skip, **code)):
        stages, template, asked = _plan(
          text, files=files, directives=directives)
        assert_true("ligand_fitting" not in stages,
                    "%r %s %s" % (text, files, stages))
        assert_equal(template, "refine_placed", repr(text))
  # the control: the same settings with nothing declined
  for files in SIGNS:
    stages, template, asked = _plan(
      "Refine the model.", files=files, directives=code)
    assert_true("ligand_fitting" in stages, "%s %s" % (files, stages))
  print("  PASSED")


def _ligandfit_directives(directives):
  """Where the directives name phenix.ligandfit."""
  sc = directives.get("stop_conditions") or {}
  wp = directives.get("workflow_preferences") or {}
  return sorted(
    key for key, value in (
      ("after_program", sc.get("after_program")),
      ("start_with_program", sc.get("start_with_program")),
      ("prefer_programs", wp.get("prefer_programs")),
      ("skip_programs", wp.get("skip_programs")))
    if value == FIT or (isinstance(value, list) and FIT in value))


def test_a_declined_fit_is_on_the_skip_list():
  """The directive extractor puts phenix.ligandfit on the skip list
  where the advice declines the fit, and takes it out of the stop
  point, the program to start with and the preferred programs.  For
  any other advice the directives are those of before."""
  print("Test: a_declined_fit_is_on_the_skip_list")
  for text in DECLINED:
    for form in (text, text.upper()):
      assert_equal(_ligandfit_directives(extract_directives_simple(form)),
                   ["skip_programs"], repr(form))
  for text in ASKED:
    assert_true("skip_programs" not in _ligandfit_directives(
      extract_directives_simple(text)), repr(text))
  for text in NO_INSTRUCTION:
    skipped = "skip_programs" in _ligandfit_directives(
      extract_directives_simple(text or ""))
    assert_equal(skipped, text in SKIPPED_BY_THE_OLDER_PATTERNS, repr(text))
  # the two texts of the review: the directives ask for the fit
  d = extract_directives_simple(
    "Fit the ligand without changing the protein.")
  assert_equal(d["stop_conditions"]["after_program"], FIT)
  assert_equal(_ligandfit_directives(d),
               ["after_program", "prefer_programs"])
  # a skip list that is there is added to, once
  d = {"workflow_preferences": {"skip_programs": ["phenix.xtriage"]}}
  assert_equal(de._skip_a_declined_ligand_fit(d, "do not fit the ligand"),
               (FIT,))
  assert_equal(de._skip_a_declined_ligand_fit(d, "do not fit the ligand"),
               (FIT,))
  assert_equal(d["workflow_preferences"]["skip_programs"],
               ["phenix.xtriage", FIT])
  for text in ("fit the ligand", "ligand fitting is not needed", "", None):
    d = {}
    assert_equal(de._skip_a_declined_ligand_fit(d, text), ())
    assert_equal(d, {})
    # a skip list that has the program declines for any text, and
    # stays as it is
    d = {"workflow_preferences": {"skip_programs": [FIT, "phenix.xtriage"]}}
    assert_equal(de._skip_a_declined_ligand_fit(d, text), (FIT,))
    assert_equal(d, {"workflow_preferences": {
      "skip_programs": [FIT, "phenix.xtriage"]}})
    # ... in the engine's spelling only
    d = {"workflow_preferences": {"skip_programs": ["ligandfit"]}}
    assert_equal(de._skip_a_declined_ligand_fit(d, text), ())
    assert_equal(d, {"workflow_preferences": {"skip_programs": ["ligandfit"]}})
    # A skip list that is no list is left as it is, with all that it
    # holds, as _promote_skip_settings_to_skip_programs leaves it
    # (Codex, rounds 2 and 3: a tuple lost its other programs, a
    # string what the engine finds in it)
    for held in (("phenix.xtriage", FIT), (FIT, "phenix.xtriage"), FIT,
                 "phenix.xtriage phenix.ligandfit",
                 {"phenix.xtriage": 1, FIT: 1},
                 set(["phenix.xtriage", FIT]),
                 frozenset([FIT, "phenix.xtriage"])):
      as_it_was = copy.deepcopy(held)
      d = {"workflow_preferences": {"skip_programs": held}}
      assert_equal(de._skip_a_declined_ligand_fit(d, text), (FIT,))
      assert_true(d["workflow_preferences"]["skip_programs"] is held)
      assert_equal(held, as_it_was)
    # what can be read once only is not read
    held = iter(("phenix.xtriage", FIT))
    d = {"workflow_preferences": {"skip_programs": held}}
    assert_equal(de._skip_a_declined_ligand_fit(d, text), ())
    assert_true(d["workflow_preferences"]["skip_programs"] is held)
    assert_equal(list(held), ["phenix.xtriage", FIT])
  # ... also where it is the text that declines: the program is
  # taken out of the other directives, and the holder stays
  for held in (("phenix.xtriage",), "phenix.xtriage", {"phenix.xtriage": 1},
               set(["phenix.xtriage"]), frozenset(["phenix.xtriage"]), 5):
    as_it_was = copy.deepcopy(held)
    d = {"workflow_preferences": {"skip_programs": held}}
    assert_equal(de._skip_a_declined_ligand_fit(d, "do not fit the ligand"),
                 (FIT,))
    assert_true(d["workflow_preferences"]["skip_programs"] is held)
    assert_equal(held, as_it_was)
  held = iter(("phenix.xtriage", "phenix.polder"))
  d = {"workflow_preferences": {"skip_programs": held}}
  assert_equal(de._skip_a_declined_ligand_fit(d, "do not fit the ligand"),
               (FIT,))
  assert_equal(list(d["workflow_preferences"]["skip_programs"]),
               ["phenix.xtriage", "phenix.polder"])
  # a skip list that is missing or holds nothing is made
  for held in (None, "", (), {}, set(), frozenset(), []):
    d = {"workflow_preferences": {"skip_programs": held}}
    assert_equal(de._skip_a_declined_ligand_fit(d, "do not fit the ligand"),
                 (FIT,))
    assert_equal(d, {"workflow_preferences": {"skip_programs": [FIT]}})
  d = {"workflow_preferences": {}}
  assert_equal(de._skip_a_declined_ligand_fit(d, "do not fit the ligand"),
               (FIT,))
  assert_equal(d, {"workflow_preferences": {"skip_programs": [FIT]}})
  print("  PASSED")


def test_a_declined_fit_is_skipped_with_a_language_model_too():
  """The directives of a language model that asks for the fit, for a
  text that declines it: the skip list has the program, and nothing
  else names it.  For a text that asks, or declines in words that are
  not plain, the model's directives stand."""
  print("Test: a_declined_fit_is_skipped_with_a_language_model_too")
  reply = {
    "stop_conditions": {"after_program": FIT, "skip_validation": True,
                        "stop_after_requested": True},
    "workflow_preferences": {"prefer_programs": [FIT, "phenix.refine"]}}

  def with_model(text, answer=None):
    real = de._call_llm
    de._call_llm = (
      lambda prompt, provider, model, log: json.dumps(answer or reply))
    try:
      return de.extract_directives(
        text, provider="openai", log_func=lambda x: None)
    finally:
      de._call_llm = real

  for text in ("Refine and validate the model. Do not fit the ligand.",
               "Skip ligand fitting.", "Do not place ATP.",
               "Do\nnot fit\nthe ligand."):
    d = with_model(text)
    assert_equal(_ligandfit_directives(d), ["skip_programs"], repr(text))
    assert_true("stop_after_requested" not in (
      d.get("stop_conditions") or {}), repr(text))
  for text in ("Fit the ligand without changing the protein.",
               "Fit the ATP ligand.", "Ligand fitting is not needed."):
    names = _ligandfit_directives(with_model(text))
    assert_true("after_program" in names, "%r %s" % (text, names))
    assert_true("skip_programs" not in names, "%r %s" % (text, names))
  # A reply that skips the fit and asks for it at once: the skip
  # decides, for any text, and nothing else names the program
  both = {
    "stop_conditions": {"after_program": FIT, "start_with_program": FIT,
                        "skip_validation": True},
    "workflow_preferences": {"prefer_programs": [FIT, "phenix.refine"],
                             "skip_programs": ["phenix.xtriage", FIT]}}
  for text in ("Fit the ligand.", "Refine the model.",
               "Do not fit the ligand."):
    d = with_model(text, both)
    assert_equal(_ligandfit_directives(d), ["skip_programs"], repr(text))
    assert_equal(d["workflow_preferences"]["skip_programs"],
                 ["phenix.xtriage", FIT], repr(text))
  # ... and a reply that skips another program takes nothing away
  d = with_model("Fit the ligand.", {
    "stop_conditions": {"after_program": FIT},
    "workflow_preferences": {"skip_programs": ["phenix.xtriage"]}})
  assert_equal(_ligandfit_directives(d), ["after_program"])
  # a fit that is put off is not skipped (the stop after it is
  # taken out by the rule for every rejected program, as before)
  assert_equal(_ligandfit_directives(
    with_model("Do not fit the ligand yet.")), [])
  print("  PASSED")


def _offered(text, directives=None):
  """(the programs offered, the command built) after a refinement, in
  a session with a ligand file, by the real PERCEIVE, PLAN and BUILD
  steps with the rules-only selection."""
  from libtbx.langchain.agent import graph_nodes as graph
  protein, data, ligand = "/w/protein.pdb", "/w/d.mtz", "/w/ATP.pdb"
  refined = "/w/refine_001/refine_001_001"
  files = [protein, data, ligand, refined + ".pdb", refined + ".mtz",
           "/w/refine_001/refine_001_data.mtz"]
  history = [
    {"program": "phenix.xtriage", "command": "phenix.xtriage " + data,
     "result": "SUCCESS: done", "analysis": {}},
    {"program": "phenix.refine",
     "command": "phenix.refine %s %s output.prefix=refine_001" % (
       protein, data),
     "result": "SUCCESS: done\nR-work: 0.2300\nR-free: 0.2800",
     "analysis": {"r_free": .28, "r_work": .23}}]
  if directives is None:
    directives = extract_directives_simple(text)
  state = dict(
    available_files=files, history=history, cycle_number=3,
    session_info={"experiment_type": "xray",
                  "best_files": {"ligand_pdb": ligand}},
    user_advice=text, directives=directives, log_text="",
    max_cycles=20, attempt_number=0, previous_attempts=[],
    bad_inject_params={}, files_local=False, session_resolution=2.0,
    abort_on_red_flags=False, abort_on_warnings=False,
    use_rules_only=True, provider="google")
  out = graph.build(graph.plan(graph.perceive(state)))
  return out["workflow_state"]["valid_programs"], out.get("command") or ""


def test_a_declined_fit_is_not_offered():
  """At the command: after a refinement, with a ligand file in the
  session, phenix.ligandfit is offered where the advice asks for the
  fit or says nothing, and is not offered where the advice declines
  it (the plan had no ligand stage, and the program was offered and
  could be run all the same)."""
  print("Test: a_declined_fit_is_not_offered")
  for text in ("Refine and validate the model.",
               "Fit the ligand without changing the protein.",
               "Fit the ATP ligand.",
               "Ligand fitting is not needed.",
               "Do not fit the ligand yet.",
               "Today, do not fit the ligand.",
               "Do not fit ATP.pdb into the density yet.",
               "Do not stop refinement or ligand fitting.",
               # (a refusal after another instruction and a comma,
               # or for a place, is not held)
               "Validate the model, do not place ATP.",
               "Do not fit the ligand in chain B."):
    programs, command = _offered(text)
    assert_true(FIT in programs, "%r %s" % (text, programs))
  for text in ("Refine and validate the model. Do not fit the ligand.",
               "Do not run LigandFit. Refine and validate.",
               "Validate the model. Do not place ATP.",
               # (a refusal that is held)
               "Please do not fit ATP at all.",
               # (an outside review, 2026-12-26: the file in quotes,
               # the program by its whole name, more than one ligand)
               "Do not fit ATP.pdb.",
               'Do not fit "ATP.pdb".',
               "Do not fit '/w/ATP.pdb'.",
               "Do not run phenix.ligandfit.",
               "Do not fit any ligands.",
               # (the second outside review of 2026-12-26: with
               # where the fit is not to be made)
               'Do not fit "ATP.pdb" into the density.',
               "Do not fit ATP.pdb into the density map.",
               "Do not run phenix.ligandfit on this model.",
               "Do not fit any ligands in the model."):
    programs, command = _offered(text)
    assert_true(FIT not in programs, "%r %s" % (text, programs))
    assert_true(not command.startswith(FIT), "%r %s" % (text, command))
    # (the other programs of the step are offered)
    assert_true("phenix.molprobity" in programs, "%r %s" % (text, programs))
  # the skip list alone
  programs, command = _offered(
    "Refine the model.",
    {"workflow_preferences": {"skip_programs": [FIT]}})
  assert_true(FIT not in programs, programs)
  # The reading and the workflow engine agree on what a skip list
  # holds, whatever holds it (Codex, round 2): the program is not
  # offered exactly where the reading says that it is declined
  for holder, declined in (
      ([FIT], True), ((FIT,), True), (("phenix.xtriage", FIT), True),
      (FIT, True), ({FIT: True}, True), (set([FIT]), True),
      (["ligandfit"], False), ("ligandfit", False),
      (["PHENIX.LIGANDFIT"], False), ("phenix.polder", False),
      ([], False), ((), False), ("", False), (None, False)):
    directives = {"workflow_preferences": {"skip_programs": holder}}
    reading = ic.ligand_fit_instruction("Fit the ATP ligand.", directives)
    assert_equal(reading == ic.DECLINED, declined, repr(holder))
    programs, command = _offered("Fit the ATP ligand.", directives)
    assert_equal(FIT not in programs, declined,
                 "%r %s" % (holder, programs))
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
