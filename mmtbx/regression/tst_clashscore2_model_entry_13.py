import pickle
from io import StringIO
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False the contacts inside a residue
without restraints are left out of the clashscore: no bonds are known
inside it, so its bonded atoms come out as overlaps. The model statistics
say so: clash() has what a text says with the score (left_out_of_score);
show() prints a note on lines of its own under the clashscore, whose line
is as it was. The note names the residues that had an overlap left out,
without a number of them; a residue without any gives no note. In upper
case the names of the residues keep their case, and no line is over 80
columns with the prefixes of the two writers of REMARK 3; a smaller width
is kept too. The data stays in the slim result.
A cached score, two processes: tst_clashscore2_model_entry_14.py.
MolProbity, several MODELs: _15. H that were not scored: _16.
The score itself: tst_clashscore2_model_entry.py.
'''

peptide, with_unl = t.models[0][1], t.models[1][1]
sentence = "1 residue without restraints, contacts inside it not scored:"
sentence_of = "%d residues without restraints, contacts inside them not scored:"
score_line = "  All-atom Clashscore : %s"
# info.show_remark_3(), and phenix/refinement/rsr/format.py
remark_3 = ("REMARK   3  ", "REMARK   3 ")

def unl(chain, resseq, n_atoms, icode=" ", dz=0.):
  """the first atoms of UNL as another residue"""
  return "".join(l[:21] + chain + "%4d" % resseq + icode + l[27:46]
    + "%8.3f" % (float(l[46:54]) + dz) + l[54:] + "\n"
    for l in t.unl.splitlines()[:n_atoms]) + "TER\n"

def statistics_of(text, **kwds):
  model = t.model_from_str(text)
  return model, model.geometry_statistics(fast_clash=False,
    condensed_probe=False, **kwds)

def shown(stats, **kwds):
  kwds.setdefault("uppercase", False)
  out = StringIO()
  stats.show(log=out, **kwds)
  return out.getvalue()

def after_score(text):
  """the lines from the clashscore to the Ramachandran plot"""
  lines = text.splitlines()
  first = [i for i, l in enumerate(lines) if "CLASHSCORE" in l.upper()]
  last = [i for i, l in enumerate(lines) if "RAMACHANDRAN PLOT" in l.upper()]
  assert len(first) == 1 and len(last) == 1, text
  return lines[first[0]:last[0]]

def only_these(clash, names):
  """the result of clash() has the score, the clash object unless slim,
  and these names: nothing else"""
  found = sorted(set(clash.__dict__) - set(["score", "clashes"]))
  assert found == sorted(names), found

def assert_left_out(clash):
  left_out = clash.left_out_of_score
  assert sorted(left_out) == ["hydrogens", "residues"], left_out
  assert left_out["hydrogens"] == []
  assert [(r["resname"], r["chain_id"], r["resseq"].strip(),
    r["num_clashes_left_out"]) for r in left_out["residues"]] == [
    ("UNL", "B", "1", 3)], left_out
  only_these(clash, ["left_out_of_score"])

def assert_nothing_left_out(clash):
  only_these(clash, [])

def test_note_under_the_score():
  """clash(): the residues; show(): the clashscore line with the number
  alone and the note on the two lines after it, in mixed and upper case and
  with both prefixes of REMARK 3; result(slim=True) keeps the data. The
  peptide alone: none of it"""
  with t.flag_off() as spy:
    model, stats = statistics_of(with_unl)
    clash = stats.clash()
    assert_left_out(clash)
    # a copy of what the clash object has for its one MODEL
    assert list(clash.clashes.residues_without_restraints) == [""]
    assert clash.left_out_of_score["residues"] == \
      clash.clashes.residues_without_restraints[""]
    assert clash.left_out_of_score["residues"] is not \
      clash.clashes.residues_without_restraints[""]
    text = shown(stats)
    assert after_score(text) == [score_line % "30.30", "  " + sentence,
      "  UNL B 1"], after_score(text)
    assert text.count("without restraints") == 1, text
    # the default of show() is upper case, as in the header of a PDB file
    assert after_score(shown(stats, uppercase=True)) == [
      (score_line % "30.30").upper(), "  " + sentence.upper(), "  UNL B 1"]
    for prefix in remark_3:
      assert after_score(shown(stats, uppercase=True, prefix=prefix)) == [
        prefix + "  ALL-ATOM CLASHSCORE : 30.30",
        prefix + "  " + sentence.upper(), prefix + "  UNL B 1"], prefix
    info = StringIO()
    model.get_model_statistics_info(
      geometry_statistics=stats).show_remark_3(out=info)
    assert after_score(info.getvalue()) == after_score(
      shown(stats, uppercase=True, prefix=remark_3[0]))
    slim = stats.result(slim=True).clash
    assert not hasattr(slim, "clashes")
    assert_left_out(slim)
    assert_left_out(pickle.loads(pickle.dumps(slim)))
    assert shown(stats) == text
    # the text without the note is the text of a result that has none
    del slim.left_out_of_score
    assert shown(stats) == text.replace(
      "\n  " + sentence + "\n  UNL B 1", "")
    model_2, stats_2 = statistics_of(peptide)
    assert_nothing_left_out(stats_2.clash())
    text = shown(stats_2)
    assert after_score(text) == [score_line % "33.33"], after_score(text)
    assert "without restraints" not in text
    assert_nothing_left_out(stats_2.result(slim=True).clash)
  assert spy.calls == [], spy.calls

def test_no_note_when_nothing_was_left_out():
  """one UNL atom 30 A from the peptide: a residue without restraints, and
  no contact inside it. The data and the detail lines name it; the texts
  are those without a note. With a residue that has overlaps beside it:
  the note counts and names that one only"""
  far = unl("C", 2, 1, dz=30.)
  with t.flag_off() as spy:
    model, stats = statistics_of(t.pdb_str + far + "END\n")
    clash = stats.clash()
    residues = clash.clashes.residues_without_restraints[""]
    assert [(r["resname"], r["chain_id"], r["num_clashes_left_out"])
      for r in residues] == [("UNL", "C", 0)], residues
    assert clash.left_out_of_score == dict(residues=residues, hydrogens=[])
    detail = StringIO()
    clash.clashes.show_left_out(out=detail)
    assert detail.getvalue().splitlines()[:2] == [
      "Residues without restraints: UNL C 2",
      "  overlaps inside them, not listed and not scored: 0"], \
      detail.getvalue()
    score = "%.2f" % clash.score
    assert after_score(shown(stats)) == [score_line % score]
    assert after_score(shown(stats, uppercase=True)) == [
      (score_line % score).upper()]
    for prefix in remark_3:
      assert after_score(shown(stats, uppercase=True, prefix=prefix)) == [
        prefix + "  ALL-ATOM CLASHSCORE : " + score], prefix
    info = StringIO()
    model.get_model_statistics_info(
      geometry_statistics=stats).show_remark_3(out=info)
    assert after_score(info.getvalue()) == [
      remark_3[0] + "  ALL-ATOM CLASHSCORE : " + score], info.getvalue()
    assert "WITHOUT RESTRAINTS" not in shown(stats, uppercase=True)
    # beside a residue that has overlaps
    model_2, stats_2 = statistics_of(t.pdb_str + t.unl + far + "END\n")
    residues = stats_2.clash().left_out_of_score["residues"]
    assert [(r["chain_id"], r["num_clashes_left_out"]) for r in residues
      ] == [("B", 3), ("C", 0)], residues
    assert after_score(shown(stats_2))[1:] == ["  " + sentence, "  UNL B 1"]
  assert spy.calls == [], spy.calls
  note = clashscore2.left_out_note
  assert note(dict(residues=residues, hydrogens=[])) == [sentence, "UNL B 1"]
  assert note(dict(residues=residues[1:], hydrogens=[])) == []

def test_names_keep_their_case():
  """chains B and b, and chain x with the insertion code a: in upper case
  only the sentence changes"""
  ligands = unl("B", 1, 3) + unl("b", 1, 2, dz=4.) + unl("x", 1, 2, "a", 8.)
  names = "UNL B 1, UNL b 1, UNL x 1a"
  with t.flag_off():
    model, stats = statistics_of(t.pdb_str + ligands + "END\n")
    assert [r["num_clashes_left_out"] for r in
      stats.clash().left_out_of_score["residues"]] == [3, 1, 1]
    mixed, upper = shown(stats), shown(stats, uppercase=True)
  assert after_score(mixed)[2:] == ["  " + names], after_score(mixed)
  assert after_score(upper)[2:] == ["  " + names], after_score(upper)
  assert after_score(mixed)[1] == "  " + sentence_of % 3, after_score(mixed)
  assert after_score(upper)[1] == "  " + (sentence_of % 3).upper(), \
    after_score(upper)

def test_no_line_over_80_columns():
  """21 residues without restraints, of two atoms each: 20 names and "and
  1 more", wrapped at the commas, no line over 80 columns with either
  prefix of REMARK 3"""
  ligands = "".join(unl("x", i, 2, dz=(i - 1) * 0.45) for i in range(1, 22))
  names = ["UNL x %d" % i for i in range(1, 21)]
  with t.flag_off():
    model, stats = statistics_of(t.pdb_str + ligands + "END\n")
    assert [r["num_clashes_left_out"] for r in
      stats.clash().left_out_of_score["residues"]] == [1] * 21
    for prefix in remark_3 + ("",):
      for uppercase in (True, False):
        more = "AND 1 MORE" if uppercase else "and 1 more"
        lines = after_score(shown(stats, uppercase=uppercase, prefix=prefix))
        assert max([len(l) for l in lines]) <= 80, lines
        assert lines[0].split(":")[1].strip() == "%.2f" % stats.clash().score
        sentence_21 = sentence_of % 21
        assert lines[1] == prefix + "  " + (
          sentence_21.upper() if uppercase else sentence_21), lines
        assert len(lines) > 3, lines
        for line in lines:
          assert line.startswith(prefix + "  "), line
        for line in lines[2:-1]:
          assert line.endswith(","), lines
        # every name whole, in one line
        found = ", ".join(l[len(prefix):].strip().rstrip(",")
          for l in lines[2:]).split(", ")
        assert found == names + [more], found
  # the number of overlaps is not in the note, however large
  left_out = dict(hydrogens=[dict(chain_id="A", resseq="1", icode="",
    resname="UNL", altloc="", name="H1")] * 2, residues=[dict(chain_id="A",
    resseq=str(i), icode="", resname="UNL", num_clashes_left_out=123456)
    for i in range(1000)])
  lines = clashscore2.left_out_note(left_out, prefix=remark_3[0] + "  ",
    uppercase=True)
  assert max([len(l) for l in lines]) <= 80, lines
  assert lines[0] == remark_3[0] + "  " + (sentence_of % 1000).upper(), lines
  assert "123456" not in " ".join(lines), lines
  assert " ".join(l[len(remark_3[0]):].strip() for l in lines[1:-1]
    ).endswith("UNL A 18, UNL A 19, AND 980 MORE"), lines[-3:]
  assert lines[-1] == (remark_3[0] +
    "  2 H OR D ATOMS NOT SCORED (NO BONDED HEAVY ATOM)"), lines[-1]
  assert clashscore2.left_out_note(None) == []

def test_small_width():
  """width=16: no line is longer, but one that is a single name longer by
  itself; no word and no name is broken"""
  def residue(chain_id, resseq):
    return dict(chain_id=chain_id, resseq=resseq, icode="", resname="UNL",
      num_clashes_left_out=3)
  hydrogen = dict(residue("B", "1"), altloc="", name="H11")
  short = dict(residues=[residue("B", "1")], hydrogens=[hydrogen])
  assert clashscore2.left_out_note(short, width=16) == [
    "1 residue", "without", "restraints,", "contacts inside",
    "it not scored:", "UNL B 1", "1 H or D atom", "not scored (no",
    "bonded heavy", "atom)"], clashscore2.left_out_note(short, width=16)
  lines = clashscore2.left_out_note(short, prefix="    ", width=16,
    uppercase=True)
  assert max([len(l) for l in lines]) <= 16, lines
  assert " ".join(l.strip() for l in lines) == (sentence.upper() +
    " UNL B 1 1 H OR D ATOM NOT SCORED (NO BONDED HEAVY ATOM)"), lines
  # a name longer than the width: alone on its line, whole
  long_name = dict(residues=[residue("B", "1"),
    residue("LongChain", "10000"), residue("C", "2")], hydrogens=[])
  lines = clashscore2.left_out_note(long_name, width=16)
  assert lines[-3:] == ["UNL B 1,", "UNL LongChain 10000,", "UNL C 2"], lines
  assert [l for l in lines if len(l) > 16] == ["UNL LongChain 10000,"], lines
  # less room than a word: one word a line
  lines = clashscore2.left_out_note(short, prefix="REMARK   3    ", width=16)
  assert [l[14:] for l in lines if " " in l[14:]] == ["UNL B 1"], lines

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_note_under_the_score()
    test_no_note_when_nothing_was_left_out()
    test_names_keep_their_case()
    test_no_line_over_80_columns()
    test_small_width()
    print("OK")
