"""A ligand file that the advice names is the ligand of phenix.ligandfit.

Where no ligand was chosen for phenix.ligandfit, the BUILD step takes
a three-character residue code from the advice ("Fit the ATP ligand").
The name of a file is not a residue code: in "Fit ATP.pdb into the
density" the code that is found is the beginning of the name ATP.pdb,
and where that is a ligand file of the session (the ligand categories,
or a ligand file that the client's best files name) the file is the
ligand.  Until 2026-12-25 the command got ligand=ATP and the file was
not used.

Nothing else changes: which place in the advice decides is found as
before (a word that is passed over as no code is passed over), and
so is everything that is read there but the name of a known ligand
file (a residue code; the code from the name of a file that is no
ligand file of the session).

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


def _as_before(text, **kw):
  """_ligand with the new step taken out: the code as it was."""
  real = graph_nodes._ligand_file_named_at
  graph_nodes._ligand_file_named_at = lambda *a, **k: None
  try:
    return _ligand(text, **kw)
  finally:
    graph_nodes._ligand_file_named_at = real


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
# Texts that are read as before, with what they give (None: only that
# it is what it was).  The place that decides is found as before, so a
# file that is named elsewhere, or named in a way in which no code
# was found, changes nothing (the review of 2026-12-25 by Codex).
AS_BEFORE = (
  ("Fit NAD into the density. Replace ATP.pdb with the result.", "NAD"),
  ("Fit NAD into the density. Do not fit ATP.pdb.", "NAD"),
  # (Codex, round 3: a name that is declined, and a name that goes on)
  ("Do not fit ATP.pdb; fit ATP into the density instead.", "ATP"),
  ("Don't fit ATP.pdb.", "ATP"),
  (u"Don\u2019t fit ATP.pdb.", "ATP"),
  ("Never fit ATP.pdb", "ATP"),
  ("Instead of GDP fit ATP.pdb", "ATP"),
  # (Codex, round 4: the blanks in a declining phrase)
  ("Rather  than fit ATP.pdb, fit ATP into the density.", "ATP"),
  ("Rather than fit ATP.pdb, fit ATP into the density.", "ATP"),
  ("Instead\tof GDP fit ATP.pdb", "ATP"),
  ("Fit ATP.pdb.-backup into the density.", "ATP"),
  ("Fit ATP.pdb._backup into the density.", "ATP"),
  ("Fit ATP.pdb~ into the density.", "ATP"),
  ("Fit ATP.pdb_backup into the density.", "ATP"),
  ("Fit ATP.pdb.gz", "ATP"),
  ("Fit ATP.pdbx", "ATP"),
  ("Fit ATP.Then refine.", "ATP"),
  ("Fit ATP.", "ATP"),
  ("Fit HEM.pdb.", "HEM"),
  ("Fit [ATP.pdb] (ATP ligand) into the density.", "ATP"),
  ('Fit "ATP.pdb" (NAD ligand) into the density.', "NAD"),
  ('Fit "ATP.pdb" into the density.', None),
  ("Fit /w/ATP.pdb into the density.", None),
  ("Fit ./ATP.pdb into the density.", None),
  ("Fit protein.pdb.", None),
  ("Dock protein.pdb in the map.", None),
  ("Refine the model.", None),
  ("", None),
)


def test_a_named_ligand_file_is_the_ligand():
  """The fault: "Fit ATP.pdb into the density" gave ligand=ATP.  The
  code that is found is the beginning of the name of a ligand file of
  the session: that file is the ligand."""
  print("Test: a_named_ligand_file_is_the_ligand")
  for text in NAMED:
    assert_equal(_ligand(text), ATP, repr(text))
    assert_equal(_as_before(text), "ATP", repr(text))
  # whichever of the session's ligand files is named, PDB or CIF
  for text, expected, before in (
      ("Fit GDP.pdb.", GDP, "GDP"),
      ("Fit NAD.cif into the density.", CIF, "NAD"),
      ("The ligand is nad.CIF", CIF, "NAD"),
      ("Fit GDP.pdb; do not fit NAD.cif.", GDP, "GDP")):
    assert_equal(_ligand(text, best=BEST_TWO), expected, repr(text))
    assert_equal(_as_before(text, best=BEST_TWO), before, repr(text))
  # the file is known by the ligand category too (a name that says
  # so), with no best files
  lig = "/w/lig-ligand.pdb"
  files = [PROTEIN, DATA, lig, REFINED + ".pdb", REFINED + ".mtz"]
  for text in ("Fit lig-ligand.pdb.", "The ligand is lig-ligand.pdb"):
    assert_equal(_ligand(text, files=files, best=None), lig, repr(text))
    assert_equal(_as_before(text, files=files, best=None), "LIG",
                 repr(text))
  print("  PASSED")


def test_a_residue_code_is_taken_as_before():
  """A residue code where the advice names the ligand is the ligand,
  as before, also with a ligand file in the session; and a ligand
  that was chosen already is not looked at again."""
  print("Test: a_residue_code_is_taken_as_before")
  for text, code in CODES:
    for best in (BEST, BEST_TWO, None):
      assert_equal(_ligand(text, best=best), code, repr(text))
      assert_equal(_as_before(text, best=best), code, repr(text))
  # a code that the language model gave in its strategy stays
  assert_equal(_ligand("Fit ATP.pdb.", strategy={"ligand": "NAD"}), "NAD")
  # a ligand that the language model chose stays, whatever file the
  # advice names
  assert_equal(_ligand("Fit the ATP ligand.", named={"ligand": GDP}), GDP)
  assert_equal(_ligand("Fit ATP.pdb.", named={"ligand": GDP}), GDP)
  assert_equal(_ligand("Fit ATP.pdb.", named={"ligand": CIF}), CIF)
  print("  PASSED")


def test_everything_else_is_read_as_before():
  """Only the reading of a known ligand file's name at the place of
  a code changes.  The place is found as before: a file that the
  advice names elsewhere, or in a way in which no code was found, or
  that is no ligand file of the session, gives what it gave."""
  print("Test: everything_else_is_read_as_before")
  for text, expected in AS_BEFORE:
    for best in (BEST, BEST_TWO, None,
                 {"ligand_pdb": "/w/other/XYZ.pdb"}):
      now = _ligand(text, best=best)
      assert_equal(now, _as_before(text, best=best),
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
      assert_equal(_as_before(text, files=FILES + [pdb], best=best), "NAD",
                   repr(text))
  # a name of a file that is not known to be a ligand file is a code
  # as before, also where the file is in the session
  assert_equal(_ligand("Fit ATP.pdb into the density.", best=None), "ATP")
  assert_equal(_ligand("Fit GDP.pdb.", best=BEST), "GDP")
  print("  PASSED")


def test_which_file_a_name_is():
  """_ligand_file_named_at and _known_ligand_files by themselves."""
  print("Test: which_file_a_name_is")
  a, b, c = "/w/ATP.pdb", "/w/old/ATP.pdb", "/w/atp.pdb"
  win = "C:\\work\\lig\\ATP.pdb"

  def named(text, files, at="fit "):
    start = text.index(at) + len(at) if isinstance(text, str) else 4
    return graph_nodes._ligand_file_named_at(text, start, files)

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
      ("do not refine;fit ATP.pdb", [a], a),
      ("do not refine\nfit ATP.pdb", [a], a),
      ("do not refine. then refine. fit ATP.pdb", [a], a),
      ("refine. do not refine. fit ATP.pdb", [a], a),
      ("refine. do not refine. then fit ATP.pdb", [a], a),
      ("refine. do not fit ATP.pdb", [a], None),
      ("note the knot and fit ATP.pdb", [a], a),
      ("nothing else, fit ATP.pdb", [a], a),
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
  text = "fit GDP.pdb, not ATP.pdb"
  assert_equal(named(text, [a]), None)
  assert_equal(named(text, [a], at="not "), None)
  text = "fit GDP.pdb, then ATP.pdb"
  assert_equal(named(text, [a]), None)
  assert_equal(named(text, [a], at="then "), a)
  assert_equal(graph_nodes._ligand_file_named_at(text, len(text), [a]), None)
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
