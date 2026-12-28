"""A ligand file that the advice names is the ligand of phenix.ligandfit.

Where no ligand was chosen for phenix.ligandfit, the BUILD step takes
a three-character residue code from the advice ("Fit the ATP ligand").
The name of a file is not a residue code: in "Fit ATP.pdb into the
density" the code that is found is the beginning of the name ATP.pdb,
and where that is a ligand file of the session (the ligand categories,
or a ligand file that the client's best files name) the file is the
ligand.  Until 2026-12-25 the command got ligand=ATP and the file was
not used.

Since 2026-12-26 (an outside review) what is plainly declined is not
the ligand, and a file is found in quotes and by its whole path too:

- A residue code at a place that is plainly declined is passed over
  and the next place is looked at: "Do not fit ADP. Fit ATP." names
  ATP (it gave ligand=ADP), and "Do not fit ADP." names no ligand.
- A ligand file of the session after a fitting word is the ligand
  also in quotes or brackets or by its whole path: 'Fit "ATP.pdb"
  into the density' gave the builder's own choice, which was another
  ligand file where the session had two.  (A path that is not the
  file's own, "fit ./ATP.pdb" for /w/ATP.pdb, names no file.)
- "place" is a fitting word only as a word of its own ("Replace ATP
  with water" fits nothing), and "any" is no residue code.

Not changed: the order of the four patterns, the code from the name
of a file that is no ligand file of the session (but "any" is no
code: "Fit ANY.pdb" with no such ligand file names nothing, where
it gave ligand=ANY), that the name of a
file is not taken after a word that declines, and the code after a
declining word that does not stand plainly before it ("do not refine
or fit ATP").  Changed with the above: every place of a pattern is
looked at, not its first alone.

The commands are built by the real BUILD step
(graph_nodes.build).  No program and no language model is run.
"""
from __future__ import absolute_import, division, print_function

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import graph_nodes
from libtbx.langchain.agent.workflow_state import _categorize_files

FIT = "phenix.ligandfit"
PROTEIN, DATA, ATP = "/w/protein.pdb", "/w/d.mtz", "/w/ATP.pdb"
GDP, CIF = "/w/GDP.pdb", "/w/NAD.cif"
REFINED = "/w/refine_001/refine_001_001"
FILES = [PROTEIN, DATA, ATP, GDP, CIF, REFINED + ".pdb", REFINED + ".mtz"]
BEST = {"ligand_pdb": ATP}
# (the client names two ligand files)
BEST_TWO = {"ligand_pdb": GDP, "ligand_cif": CIF}


def _ligand(text, files=FILES, best=BEST, named=None, strategy=None):
  """The ligand= of the phenix.ligandfit command that BUILD makes."""
  session_info = {"experiment_type": "xray"}
  if best:
    session_info["best_files"] = dict(best)
  state = dict(
    session_info=session_info, available_files=list(files),
    workflow_state=dict(
      state="xray_refined", experiment_type="xray",
      valid_programs=[FIT, "STOP"],
      categorized_files=_categorize_files(list(files), files_local=False)),
    history=[], directives={}, cycle_number=4, files_local=False,
    attempt_number=0, user_advice=text, previous_attempts=[],
    bad_inject_params={},
    intent=dict(program=FIT, files=dict(named or {}),
                strategy=dict(strategy or {})))
  command = graph_nodes.build(state).get("command") or ""
  assert_true(command.startswith(FIT + " "), "%r %r" % (text, command))
  ligands = [w[len("ligand="):] for w in command.split()
             if w.startswith("ligand=")]
  assert_equal(len(ligands), 1, "%r %r" % (text, command))
  return ligands[0]


def _code_alone(text, **kw):
  """_ligand with no file taken at a place: the code alone."""
  real = graph_nodes._known_ligand_files
  graph_nodes._known_ligand_files = lambda *a, **k: []
  try:
    return _ligand(text, **kw)
  finally:
    graph_nodes._known_ligand_files = real


# Texts in which a residue code was cut out of the name ATP.pdb
NAMED = (
  "Fit ATP.pdb into the density.",
  "Fit ATP.pdb.",
  "Fit ATP.pdb",
  "Refine, then fit ATP.pdb, then refine again.",
  "fit atp.pdb into the density",
  "FIT ATP.PDB INTO THE DENSITY",
  "Fit the ligand ATP.pdb.",
  "Place the ATP.pdb in the map.",
  "Dock ATP.pdb (the cofactor).",
  "The ligand is ATP.pdb.",
  "The ligand to be fit is ATP.pdb",
  "ligand = ATP.pdb",
  "ligand code ATP.pdb",
  "ligand_code ATP.pdb",
  "ligand type: ATP.pdb",
  "**Fit ATP.pdb** into the density.",
  "Fit ATP.pdb> now",
  "Dock protein.pdb in the map first; then fit ATP.pdb.",
  "Fit ATP.pdb; do not fit GDP.pdb.",
)
# Texts with a residue code and no name of a file
CODES = (
  ("Fit the ATP ligand.", "ATP"),
  ("Fit ATP into the density.", "ATP"),
  ("fit atp", "ATP"),
  ("The ligand is NAD.", "NAD"),
  ("The ligand to be fit is HEM", "HEM"),
  ("ligand code FAD", "FAD"),
  ("Place the ligand GDP.", "GDP"),
  ("Fit the SO4 ligand into the map", "SO4"),
  ("Use the NAD ligand.", "NAD"),
  ("Model HEM into the density.", "HEM"),
)
# Texts in which no known ligand file decides, with what they give
# (None: no value is given, and the test checks only that the lookup
# of a file changes nothing).  A file that is named elsewhere, or named
# in a way in which no code was found, changes nothing (the review of
# 2026-12-25 by Codex).  All give what they gave before 2026-12-26
# but the last: "Replace ATP.pdb ..." named the file, or the code
# ATP, when "place" was still read inside "replace".
AS_BEFORE = (
  ("Fit NAD into the density. Replace ATP.pdb with the result.", "NAD"),
  ("Fit NAD into the density. Do not fit ATP.pdb.", "NAD"),
  # (Codex, round 3: a name that is declined, and a name that goes on)
  ("Do not fit ATP.pdb; fit ATP into the density instead.", "ATP"),
  ("Fit ATP.pdb.-backup into the density.", "ATP"),
  ("Fit ATP.pdb._backup into the density.", "ATP"),
  ("Fit ATP.pdb~ into the density.", "ATP"),
  ("Fit ATP.pdb_backup into the density.", "ATP"),
  ("Fit ATP.pdb.gz", "ATP"),
  ("Fit ATP.pdbx", "ATP"),
  ("Fit ATP.Then refine.", "ATP"),
  ("Fit ATP.", "ATP"),
  ("Fit HEM.pdb.", "HEM"),
  ("Replace ATP.pdb with the result.", None),
  ("Fit protein.pdb.", None),
  ("Dock protein.pdb in the map.", None),
  ("Refine the model.", None),
  ("", None),
)
# Texts that gave a ligand with the BUILD step's own reader and
# name none since 2026-12-27, when the one reading of the intent
# classifier took its place (what they gave is beside them): the
# builder chooses as for an advice without a ligand.  A sentence
# that declines in the phrase, or that can be read in two ways,
# names no ligand; a fit that is declined as a whole has none
# ("Fit HEM", "Fit GDP.pdb": no word for a ligand asks there).
NAMES_NOTHING_NOW = (
  ("Do not fit ADP. Do not dock FAD. Fit HEM.", "HEM"),
  ("We cannot just fit ATP. Refine too.", "ATP"),
  ("Do not refine or fit ATP.", "ATP"),
  ("Do not, under any circumstances, fit ATP.", "ATP"),
  ("Instead of GDP fit ATP.pdb", "ATP"),
  ("Instead\tof GDP fit ATP.pdb", "ATP"),
  ("Rather  than fit ATP.pdb, fit ATP into the density.", "ATP"),
  ("Rather than fit ATP.pdb, fit ATP into the density.", "ATP"),
  # ("Fit GDP.pdb; do not fit NAD.cif." was here: a declined
  # restraints file now gives way to a ligand file that is left,
  # tst_ligand_request.py)
)


def test_a_named_ligand_file_is_the_ligand():
  """The fault: "Fit ATP.pdb into the density" gave ligand=ATP.  The
  code that is found is the beginning of the name of a ligand file of
  the session: that file is the ligand."""
  print("Test: a_named_ligand_file_is_the_ligand")
  for text in NAMED:
    assert_equal(_ligand(text), ATP, repr(text))
    assert_equal(_code_alone(text), "ATP", repr(text))
  # whichever of the session's ligand files is named, PDB or CIF
  for text, expected, before in (
      ("Fit GDP.pdb.", GDP, "GDP"),
      ("Fit NAD.cif into the density.", CIF, "NAD"),
      ("The ligand is nad.CIF", CIF, "NAD")):
    assert_equal(_ligand(text, best=BEST_TWO), expected, repr(text))
    assert_equal(_code_alone(text, best=BEST_TWO), before, repr(text))
  # the file is known by the ligand category too (a name that says
  # so), with no best files
  lig = "/w/lig-ligand.pdb"
  files = [PROTEIN, DATA, lig, REFINED + ".pdb", REFINED + ".mtz"]
  for text in ("Fit lig-ligand.pdb.", "The ligand is lig-ligand.pdb"):
    assert_equal(_ligand(text, files=files, best=None), lig, repr(text))
    assert_equal(_code_alone(text, files=files, best=None), "LIG",
                 repr(text))
  print("  PASSED")


def test_a_residue_code_is_taken_code_alone():
  """A residue code where the advice names the ligand is the ligand,
  as before, also with a ligand file in the session; and a ligand
  that was chosen already is not looked at again."""
  print("Test: a_residue_code_is_taken_code_alone")
  for text, code in CODES:
    for best in (BEST, BEST_TWO, None):
      assert_equal(_ligand(text, best=best), code, repr(text))
      assert_equal(_code_alone(text, best=best), code, repr(text))
  # a code that the language model gave in its strategy stays
  assert_equal(_ligand("Fit ATP.pdb.", strategy={"ligand": "NAD"}), "NAD")
  # a ligand that the language model chose stays, whatever file the
  # advice names
  assert_equal(_ligand("Fit the ATP ligand.", named={"ligand": GDP}), GDP)
  assert_equal(_ligand("Fit ATP.pdb.", named={"ligand": GDP}), GDP)
  assert_equal(_ligand("Fit ATP.pdb.", named={"ligand": CIF}), CIF)
  print("  PASSED")


def test_everything_else_is_read_code_alone():
  """Where the advice names no known ligand file at a place, the
  code decides: a file that the advice names elsewhere, or that is
  no ligand file of the session, changes nothing.  (_code_alone is
  this reader with the file lookup switched off, not the reader of
  an earlier version: the expected values are the record of what
  those texts gave.)"""
  print("Test: everything_else_is_read_code_alone")
  for text, expected in AS_BEFORE:
    for best in (BEST, BEST_TWO, None,
                 {"ligand_pdb": "/w/other/XYZ.pdb"}):
      now = _ligand(text, best=best)
      assert_equal(now, _code_alone(text, best=best),
                   "%r %r" % (text, best))
      if expected:
        assert_equal(now, expected, "%r %r" % (text, best))
  # a word that is passed over as no code ("PDB") is passed over as
  # before where it begins the name of a ligand file, and the next
  # place decides (Codex, round 2)
  pdb = "/w/PDB.pdb"
  for text in ("Do not fit PDB.pdb. Use NAD ligand instead.",
               "Fit PDB.pdb. Use NAD ligand instead."):
    for best in ({"ligand_pdb": pdb}, BEST, None):
      assert_equal(_ligand(text, files=FILES + [pdb], best=best), "NAD",
                   repr(text))
      assert_equal(_code_alone(text, files=FILES + [pdb], best=best), "NAD",
                   repr(text))
  # a name of a file that is not known to be a ligand file is a code
  # as before, also where the file is in the session
  assert_equal(_ligand("Fit ATP.pdb into the density.", best=None), "ATP")
  assert_equal(_ligand("Fit GDP.pdb.", best=BEST), "GDP")
  print("  PASSED")


NAD2 = "/w/ligand_NAD.pdb"


def _nothing_named(**kw):
  """What the builder chooses by itself for an advice that names no
  ligand."""
  return _ligand("Refine the model.", **kw)


def test_a_declined_code_is_not_the_ligand():
  """The fault (an outside review, 2026-12-26): "Do not fit ADP. Fit
  ATP." gave ligand=ADP, the first code in the text.  A code at a
  place that is plainly declined is passed over and the next place
  is looked at; if none is left the advice names no ligand."""
  print("Test: a_declined_code_is_not_the_ligand")
  two = FILES + [NAD2]
  for text, expected in (
      ("Do not fit ADP. Fit ATP.", "ATP"),
      ("Fit ATP. Do not fit ADP.", "ATP"),
      ("Do not fit ADP; fit ATP.", "ATP"),
      ("Do not fit ADP, fit ATP.", "ATP"),
      ("Never fit ADP.\nFit ATP.", "ATP"),
      ("Don't fit the ADP ligand. Fit the ATP ligand.", "ATP"),
      (u"Don\u2019t fit ADP. Fit NAD.", "NAD"),
      ("Skip the ADP ligand. The ligand is ATP.", "ATP"),
      ("Do not use the ADP ligand. Use the NAD ligand.", "NAD"),
      ("Without ADP. Fit HEM.", "HEM"),
      ("No need to fit ADP. Fit FAD.", "FAD"),
      ("Do not try to place the ligand ADP. Place GDP.", "GDP"),
      # "not just" asks for more than the fit and declines nothing
      # (an outside review, 2026-12-26: for one day the code was
      # passed over and the builder chose the other ligand file)
      ("Do not just fit ATP. Validate as well.", "ATP"),
      ("Do not just fit ATP. Do not fit NAD. Refine too.", "ATP"),
      ("Do not only fit ATP. Validate as well.", "ATP"),
      ("Don't just fit ATP; refine too.", "ATP"),
      # the words with which a ligand is named may stand before a
      # declined code
      ("Do not fit ligand code ADP. Fit ATP.", "ATP"),
      ("Do not use ligand = ADP. The ligand is ATP.", "ATP"),
      # the file that is asked for after a code that is declined
      ("Do not fit ADP. Fit ATP.pdb.", ATP),
      ("Do not fit ADP. Fit /w/ATP.pdb.", ATP),
      ('Do not fit ADP. Fit "ATP.pdb".', ATP)):
    for files in (FILES, two):
      assert_equal(_ligand(text, files=files), expected, repr(text))
  # a declined ligand's file is not the builder's choice while
  # another ligand file is known (since 2026-12-27)
  text = "Do not fit NAD. Replace ATP with waters."
  assert_equal(_ligand(text, files=FILES), _nothing_named(files=FILES))
  assert_equal(_ligand(text, files=two), ATP)
  assert_equal(_nothing_named(files=two), NAD2)
  # what the one reading changed: no ligand is named
  for text, before in NAMES_NOTHING_NOW:
    for files in (FILES, two):
      for best in (BEST, BEST_TWO, None):
        assert_equal(_ligand(text, files=files, best=best),
                     _nothing_named(files=files, best=best), repr(text))
  # nothing but what is declined: no ligand is named, and the
  # builder chooses as for an advice without a ligand
  for text in (
      "Do not fit ADP.", "Don't fit ATP.pdb.", u"Don\u2019t fit ATP.pdb.",
      "Never fit ATP.pdb", "Do not fit ADP. Do not fit ATP.",
      "Do not fit any ligands.", "Fit any ligands you find.",
      'Do not fit "ATP.pdb".', "Do not fit /w/ATP.pdb.",
      "Skip the ATP ligand.", "Do not dock the ligand ATP",
      "Replace ATP with water."):
    for files in (FILES, two):
      for best in (BEST, BEST_TWO, None):
        assert_equal(_ligand(text, files=files, best=best),
                     _nothing_named(files=files, best=best), repr(text))
    for word in ("ADP", "ATP", "NAD", "ANY", ATP):
      assert_true(_ligand(text) != word, "%r %r" % (text, word))
  print("  PASSED")


def test_a_file_is_found_however_it_is_written():
  """The fault (the same review): 'Fit "ATP.pdb" into the density'
  and "Fit /w/ATP.pdb into the density" did not give the file, and
  with a second ligand file in the session the builder took that
  one.  A ligand file of the session after a fitting word is the
  ligand as it is written, in quotes or brackets, and by its path."""
  print("Test: a_file_is_found_however_it_is_written")
  two = FILES + [NAD2]
  for text in (
      "Fit ATP.pdb into the density.",
      'Fit "ATP.pdb" into the density.',
      "Fit 'ATP.pdb' into the density.",
      u"Fit \u201cATP.pdb\u201d into the density.",
      "Fit `ATP.pdb` into the density.",
      "Fit /w/ATP.pdb into the density.",
      'Fit "/w/ATP.pdb" into the density.',
      "Fit w/ATP.pdb.",
      "Fit the ligand (ATP.pdb).",
      "Fit [ATP.pdb] (ATP ligand) into the density.",
      'Fit "ATP.pdb" (NAD ligand) into the density.',
      'Place the "ATP.pdb" in the map.',
      'Dock the ligand "ATP.pdb".',
      'Refit "ATP.pdb".',
      # (by "./" since 2026-12-27: the one reading)
      "Fit ./ATP.pdb into the density."):
    for files in (FILES, two):
      assert_equal(_ligand(text, files=files), ATP, repr(text))
  # the second file is the ligand where it is the one that is named
  for text in ('Fit "ligand_NAD.pdb".', "Fit /w/ligand_NAD.pdb.",
               "Fit ligand_NAD.pdb into the density."):
    assert_equal(_ligand(text, files=two), NAD2, repr(text))
  # a file that is no ligand file of the session, a name that goes
  # on, and a path that is not the file's: as for no file
  for text, best in (
      ('Fit "ATP.pdb" into the density.', None),
      ('Fit "ATP.pdb" into the density.', BEST_TWO),
      ("Fit /w/ATP.pdb into the density.", None),
      ('Fit "protein.pdb".', BEST),
      ('Fit "ATP.pdb.gz".', BEST),
      ("Fit /other/ATP.pdb.", BEST)):
    assert_equal(_ligand(text, best=best), _code_alone(text, best=best),
                 repr(text))
  assert_equal(_ligand('Fit "ATP.pdb" (NAD ligand).', best=None), "NAD")
  assert_equal(_ligand("Fit /other/ATP.pdb.", files=two),
               _nothing_named(files=two))
  print("  PASSED")


def test_what_the_advice_names():
  """_ligand_named_in_advice by itself: (file, code).  It is the
  one reading of the intent classifier since 2026-12-27: nine rows
  here and three in the next test gave a ligand with the BUILD
  step's own reader and give none now (a sentence that declines in
  the phrase or can be read in two ways; "just" after "never" or
  "can't"; a line that is wrapped)."""
  print("Test: what_the_advice_names")
  a = "/w/ATP.pdb"
  any_atp, any_pdb, nad = "/w/any/ATP.pdb", "/w/ANY.pdb", "/w/ligand_NAD.pdb"
  named = graph_nodes._ligand_named_in_advice
  for text, files, expected in (
      ("fit ATP", [a], (None, "ATP")),
      ("fit atp", None, (None, "ATP")),
      ("fit ATP.pdb", [a], (a, None)),
      ("fit ATP.pdb", [], (None, "ATP")),
      # the patterns in their order, each from the start of the text
      ("fit GDP. The ligand is NAD", [a], (None, "NAD")),
      ("the HEM ligand; ligand code FAD", [a], (None, "FAD")),
      ("the HEM ligand; fit GDP", [a], (None, "GDP")),
      ("ligand type: SO4", [a], (None, "SO4")),
      ("NAD into the pocket", [a], (None, "NAD")),
      # the first place of a pattern that names something
      ("fit GDP, then fit NAD", [a], (None, "GDP")),
      ("fit the map, then fit NAD", [a], (None, "NAD")),
      ("fit GDP, then fit ATP.pdb", [a], (None, "GDP")),
      ('fit "x.pdb", then fit ATP.pdb', [a], (a, None)),
      # words that are no code, at each place of a pattern
      ("fit the model and fit all of it", [a], (None, None)),
      ("fit any ligand", [a], (None, None)),
      ("fit any ligand. fit GDP", [a], (None, "GDP")),
      ("ligand_code NOT; ligand_code ATP", [], (None, "ATP")),
      # "any" is no code, but a file whose name or path begins with
      # it is found as before the word was known as no code
      ("fit any/ATP.pdb", [any_atp, nad], (any_atp, None)),
      ("Fit any/ATP.pdb.", [any_atp, nad], (any_atp, None)),
      ('Fit "any/ATP.pdb".', [any_atp, nad], (any_atp, None)),
      ("Fit /w/any/ATP.pdb.", [any_atp, nad], (any_atp, None)),
      ("fit ANY.pdb", [any_pdb, nad], (any_pdb, None)),
      ("fit any.pdb into the map", [any_pdb, nad], (any_pdb, None)),
      ("fit ANY.pdb", [nad], (None, None)),
      ("fit any/ATP.pdb", [nad], (None, None)),
      ("Fit any ligands.", [any_atp, any_pdb, nad], (None, None)),
      ("do not fit any/ATP.pdb", [any_atp, nad], (None, None)),
      ("fit any/ATP.pdb. fit GDP", [nad], (None, "GDP")),
      # (the older words are passed over before a file is looked for,
      # as they always were)
      ("fit PDB.pdb. fit GDP", ["/w/PDB.pdb"], (None, "GDP")),
      ("the ligand is not ADP, the ligand is ATP", [a], (None, "ATP")),
      # a fitting word is a word of its own
      ("replace ATP", [a], (None, None)),
      ("displace ATP", [a], (None, None)),
      ("misfit ATP", [a], (None, None)),
      ("re-fit ATP", [a], (None, "ATP")),
      ("refit ATP", [a], (None, "ATP")),
      ("(fit ATP)", [a], (None, "ATP")),
      # plainly declined: only small words, a word of fitting or
      # using, an article and "ligand" before the place
      ("do not fit ADP", [a], (None, None)),
      ("DO NOT FIT ADP", [a], (None, None)),
      ("never ever fit ADP", [a], (None, None)),
      ("cannot fit ADP", [a], (None, None)),
      ("dont fit ADP", [a], (None, None)),
      ("no need to fit ADP", [a], (None, None)),
      ("do not try to fit ADP", [a], (None, None)),
      ("do not even place the ligand ADP", [a], (None, None)),
      # "just" is none of the small words: more is asked for
      ("do not just dock the ligand ADP", [a], (None, "ADP")),
      # ("a ligand ADP" is no place where a ligand is named)
      ("do not just dock a ligand ADP", [a], (None, None)),
      ("Do not just fit ATP. Validate as well.", [a], (None, "ATP")),
      ("Do not just fit ATP. Do not fit NAD. Refine too.", [a],
       (None, "ATP")),
      ("Do not only fit ATP. Validate as well.", [a], (None, "ATP")),
      ("never just fit ADP", [a], (None, None)),
      ("we can't just fit ADP", [a], (None, None)),
      # the words with which the first two patterns begin, and an
      # opening quote, may stand before a declined place
      ("Do not fit ligand code ADP. Fit ATP.", [a], (None, "ATP")),
      ("do not use ligand = ADP; ligand = ATP", [a], (None, "ATP")),
      ("do not use ligand_code ADP; ligand_code ATP", [a], (None, "ATP")),
      ("never fit the ligand type: ADP. fit GDP", [a], (None, None)),
      ("do not fit ligand code ADP", [a], (None, None)),
      # (the naming words count only after "ligand")
      ("there is no type: ADP ligand", [a], (None, "ADP")),
      ("this is not code ADP ligand", [a], (None, None)),
      ('do not fit "ADP into the map', [a], (None, None)),
      ("skip the ADP ligand", [a], (None, None)),
      ("omit ADP ligand", [a], (None, None)),
      ("avoid using the ADP ligand", [a], (None, None)),
      ("without the ADP ligand", [a], (None, None)),
      ("no ADP ligand", [a], (None, None)),
      ("instead of fitting ADP into the map", [a], (None, None)),
      ("rather than adding the ADP ligand", [a], (None, None)),
      ("except ADP into the map", [a], (None, None)),
      ("don't refit ADP", [a], (None, None)),
      # not plainly: something else stands between, or the clause
      # ended, or the word is another
      ("do not refine or fit ADP", [a], (None, None)),
      ("do not fit GDP or fit ADP", [a], (None, None)),
      ("do not wait. fit ADP", [a], (None, "ADP")),
      ("do not wait; fit ADP", [a], (None, "ADP")),
      ("do not wait\nfit ADP", [a], (None, None)),
      ("note: fit ADP", [a], (None, "ADP")),
      ("knot fit ADP", [a], (None, "ADP")),
      ("do not fit both ADP ligand", [a], (None, None)),
      ("do not fit ADP.pdb", ["/w/ADP.pdb"], (None, None)),
      ("do not fit ADP.pdb or fit ATP.pdb", [a], (None, None)),
      ("", [a], (None, None)), (None, [a], (None, None)),
      (b"fit ATP", [a], (None, None))):
    assert_equal(named(text, files), expected, "%r %r" % (text, files))
  print("  PASSED")


def test_which_file_a_name_is():
  """The file that a text names, and _known_ligand_files by
  itself.  (The rows of the BUILD step's own lookup of a file, which
  the one reading of the intent classifier replaced on 2026-12-27.)"""
  print("Test: which_file_a_name_is")
  a, b, c = "/w/ATP.pdb", "/w/old/ATP.pdb", "/w/atp.pdb"
  win = "C:\\work\\lig\\ATP.pdb"

  def named(text, files):
    return graph_nodes._ligand_named_in_advice(text, files)[0]

  for text, files, expected in (
      ("fit ATP.pdb", [a], a),
      ("fit ATP.pdb", [], None),
      ("fit ATP.pdb", None, None),
      ("fit ATP.pdb", ["/w/GDP.pdb"], None),
      # any extension, and more than one
      ("fit NAD.cif", ["/w/NAD.cif"], "/w/NAD.cif"),
      ("fit ATP.pdb.gz", ["/w/ATP.pdb.gz"], "/w/ATP.pdb.gz"),
      ("fit ATP.pdb.gz", [a], None),
      ("fit ATP.pdb", ["/w/ATP.pdb.gz"], None),
      # a name has a dot in it
      ("fit ATP", ["/w/ATP"], None),
      ("fit ATP.", ["/w/ATP"], None),
      # of several files of the name, the last listed
      ("fit ATP.pdb", [a, b], b),
      ("fit ATP.pdb", [b, a], a),
      # the name as written before the name in another case
      ("fit atp.pdb", [c, a], c),
      ("fit atp.pdb", [a, c], c),
      ("fit ATP.pdb", [c, a], a),
      ("fit Atp.Pdb", [c, a], a),
      ("fit Atp.Pdb", [a, c], c),
      # folders: the end of the path, at a folder's start
      ("fit old/ATP.pdb", [a, b], b),
      ("fit w/ATP.pdb", [a, b], a),
      ("fit ld/ATP.pdb", [a, b], None),
      ("fit other/ATP.pdb", [a, b], None),
      ("fit lig\\ATP.pdb", [win], win),
      ("fit lig/ATP.pdb", [win], win),
      ("fit XATP.pdb", [a], None),
      ("fit TP.pdb", [a], None),
      # a path from the root or a drive is the whole path
      ("fit /w/ATP.pdb", [a, b], a),
      ("fit /ATP.pdb", ["/ATP.pdb", "/w//ATP.pdb"], "/ATP.pdb"),
      ("fit /ATP.pdb", [a], None),
      ("fit /old/ATP.pdb", [a, b], None),
      ("fit " + win, [win], win),
      ("fit c:/work/lig/atp.pdb", [win], win),
      ("fit w//ATP.pdb", ["/w//ATP.pdb"], "/w//ATP.pdb"),
      ("fit /ATP.pdb", ["/w//ATP.pdb"], None),
      # the end of the name
      ("fit ATP.pdb.", [a], a),
      ("fit ATP.pdb...", [a], a),
      ("fit ATP.pdb?", [a], a),
      ("fit ATP.pdb: then refine", [a], a),
      ("fit ATP.pdb, then refine", [a], a),
      ("fit ATP.pdb; refine", [a], a),
      ("fit ATP.pdb)", [a], a),
      ("fit ATP.pdb]", [a], a),
      ("fit ATP.pdb`", [a], a),
      ("fit ATP.pdb'", [a], a),
      ('fit ATP.pdb"', [a], a),
      (u"fit ATP.pdb\u201d", [a], a),
      ("fit ATP.pdb,GDP.pdb", [a], a),
      ("fit ATP.pdb(v.2)", [a], a),
      ("fit ATP.pdb** now", [a], a),
      ("fit ATP.pdb*", [a], a),
      ("fit ATP.pdb> now", [a], a),
      ("fit ATP.pdb}", [a], a),
      ("fit ATP.pdb|", [a], a),
      ("fit ATP.pdb-old", [a], None),
      ("fit ATP.pdb/x", [a], None),
      ("fit ATP.pdb\\x", [a], None),
      ("fit ATP.pdb.Then refine", [a], None),
      ("fit ATP.pdb.-backup", [a], None),
      ("fit ATP.pdb._backup", [a], None),
      ("fit ATP.pdb..x", [a], None),
      ("fit ATP.pdb~", [a], None),
      ("fit ATP.pdb+x", [a], None),
      ("fit ATP.pdb#1", [a], None),
      ("fit ATP.pdb=x", [a], None),
      ("fit ATP.pdb..", [a], a),
      ("fit ATP.pdb.)", [a], a),
      ("fit ATP.pdb. Then refine", [a], a),
      ("fit ATP.pdb<", [a], a),
      ("fit ATP.pdb:", [a], a),
      ("fit ATP.pdb?", [a], a),
      ("fit ATP.pdb!", [a], a),
      ("fit ATP.pdb`", [a], a),
      ("fit ATP.pdb'", [a], a),
      ("fit ATP.pdb]", [a], a),
      ("fit ATP.pdb{", [a], a),
      ("fit ATP.pdb;", [a], a),
      (u"fit ATP.pdb\u2019", [a], a),
      # a word that declines, before the name in its clause
      ("do not fit ATP.pdb", [a], None),
      ("DO NOT fit ATP.pdb", [a], None),
      ("don't fit ATP.pdb", [a], None),
      (u"don\u2019t fit ATP.pdb", [a], None),
      ("dont fit ATP.pdb", [a], None),
      ("cannot fit ATP.pdb", [a], None),
      ("never fit ATP.pdb", [a], None),
      ("no need to fit ATP.pdb", [a], None),
      ("refine without the fit ATP.pdb", [a], None),
      ("all except the fit ATP.pdb", [a], None),
      ("instead of GDP fit ATP.pdb", [a], None),
      ("rather than GDP fit ATP.pdb", [a], None),
      ("rather  than GDP fit ATP.pdb", [a], None),
      ("rather\tthan GDP fit ATP.pdb", [a], None),
      ("instead   of GDP fit ATP.pdb", [a], None),
      ("ratherthan GDP fit ATP.pdb", [a], a),
      ("skip GDP and fit ATP.pdb", [a], None),
      ("omit GDP and fit ATP.pdb", [a], None),
      ("avoid GDP and fit ATP.pdb", [a], None),
      ("do not use v1.2 and fit ATP.pdb", [a], None),
      ("do not refine. fit ATP.pdb", [a], a),
      ("do not refine! fit ATP.pdb", [a], a),
      ("do not refine? fit ATP.pdb", [a], a),
      ("do not refine; fit ATP.pdb", [a], a),
      ("do not refine;fit ATP.pdb", [a], None),
      ("do not refine\nfit ATP.pdb", [a], None),
      ("do not refine. then refine. fit ATP.pdb", [a], a),
      ("refine. do not refine. fit ATP.pdb", [a], a),
      ("refine. do not refine. then fit ATP.pdb", [a], a),
      ("refine. do not fit ATP.pdb", [a], None),
      ("note the knot and fit ATP.pdb", [a], a),
      ("nothing else, fit ATP.pdb", [a], None),
      ("fit ATP.pdb, not GDP.pdb", [a], a),
      ("fit ATP.pdb instead of GDP", [a], a),
      (u"fit ATP.pdb\u00e9", [a], None),
      ("fit ATP.pdb\tinto the map", [a], a),
      ("fit ATP.pdb\ninto the map", [a], a),
      ("fit ATP.pdb_backup", [a], None),
      ("fit ATP.pdbx", [a], None),
      ("fit ATP.pdb.2", [a], None),
      ("fit ATP.pd", [a], None),
      ("fit ATP", [a], None),
      ("fit ATP. Then stop.", [a], None),
      ("fit ", [a], None),
      (None, [a], None), (b"fit ATP.pdb", [a], None)):
    assert_equal(named(text, files), expected, "%r %r" % (text, files))
  # only the name that begins at the place counts
  assert_equal(named("fit GDP.pdb, not ATP.pdb", [a]), None)
  assert_equal(named("fit GDP.pdb, then ATP.pdb", [a]), None)
  known = graph_nodes._known_ligand_files
  assert_equal(known(None, None), [])
  assert_equal(known({}, {}), [])
  assert_equal(known({"ligand_pdb": [a, b], "model": ["/w/m.pdb"],
                      "ligand_cif": ["/w/l.cif"], "ligand": [a]},
                     {"best_files": {"ligand": "/w/best.pdb", "model": "x",
                                     "ligand_pdb": b, "ligand_cif": None}}),
               [a, b, "/w/l.cif", "/w/best.pdb"])
  assert_equal(known({"ligand": a}, {"best_files": ["x"]}), [a])
  assert_equal(known({"ligand": [None, 3, "", a]}, {"best_files": None}),
               [a])
  print("  PASSED")


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
