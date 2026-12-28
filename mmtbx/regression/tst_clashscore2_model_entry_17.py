import pickle
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_model_entry_13 as t13
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.validation import clashscore2

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False an atom of unknown element is
not scored (tst_clashscore2_unknown_element.py). The model statistics say
so: clash() has the atoms per MODEL (unknown_element_left_out),
left_out_of_score has those of the MODEL the score is of, and show()
counts them in the note under the clashscore, on a line of its own between
the residues without restraints and the H. The note is there when such an
atom is all that was left out. The data stays in the slim result, in a
pickle and with two processes; data saved before there was any reads and
prints as before.
MolProbity, several MODELs: tst_clashscore2_model_entry_18.py.
'''

sentence = "1 atom of unknown element not scored"

def assert_left_out(clash):
  assert clash.unknown_element_left_out == {"": [x.unx_record]}, (
    clash.unknown_element_left_out)
  assert clash.left_out_of_score == dict(residues=[], hydrogens=[],
    unknown_element=[x.unx_record]), clash.left_out_of_score
  for name in ("residues_without_restraints", "hydrogens_left_out",
      "message"):
    assert not hasattr(clash, name), name

def test_only_an_atom_of_unknown_element(peptide):
  """the peptide and one atom of element X, with H and without: the data
  of clash(), the note in show() in mixed and upper case and with both
  prefixes of REMARK 3, show_remark_3(); the slim result and a pickle keep
  the data"""
  for label, text, without in x.cases(peptide):
    with t.flag_off() as spy:
      model, stats = t13.statistics_of(text, use_hydrogens=True)
      clash = stats.clash()
      assert_left_out(clash)
      assert clash.unknown_element_left_out is not \
        clash.clashes.unknown_element_left_out
      shown = t13.shown(stats)
      assert t13.after_score(shown) == [t13.score_line % "33.33",
        "  " + sentence], (label, t13.after_score(shown))
      assert shown.count("not scored") == 1, shown
      assert t13.after_score(t13.shown(stats, uppercase=True)) == [
        (t13.score_line % "33.33").upper(), "  " + sentence.upper()], label
      for prefix in t13.remark_3:
        assert t13.after_score(t13.shown(stats, uppercase=True,
          prefix=prefix)) == [prefix + "  ALL-ATOM CLASHSCORE : 33.33",
          prefix + "  " + sentence.upper()], (label, prefix)
      info = t13.StringIO()
      model.get_model_statistics_info(
        geometry_statistics=stats).show_remark_3(out=info)
      assert t13.after_score(info.getvalue()) == t13.after_score(
        t13.shown(stats, uppercase=True, prefix=t13.remark_3[0])), label
      slim = stats.result(slim=True).clash
      assert not hasattr(slim, "clashes")
      assert_left_out(slim)
      assert_left_out(pickle.loads(pickle.dumps(slim)))
      again = pickle.loads(pickle.dumps(stats))
      assert_left_out(again.clash())
      assert t13.shown(again) == shown, label
    assert spy.calls == [], spy.calls

def test_two_processes(peptide):
  """after compute_in_parallel(): the data and the note"""
  label, text, without = x.cases(peptide)[0]
  with t.flag_off():
    model, stats = t13.statistics_of(text, use_hydrogens=True, nproc=2)
    assert "clash" in stats.computed_in_parallel()
    assert_left_out(stats.clash())
    assert t13.after_score(t13.shown(stats)) == [t13.score_line % "33.33",
      "  " + sentence]

def record(name, resseq="1"):
  return dict(chain_id="A", resseq=resseq, icode="", resname="UNX",
    altloc="", name=name)

def test_the_note():
  """the line: one atom and two; upper case; after the residues and before
  the H; no line over 80 columns with either prefix of REMARK 3; data
  without the key, as saved before, prints as before"""
  note = clashscore2.left_out_note
  only = dict(residues=[], hydrogens=[], unknown_element=[record("UNK")])
  assert note(only) == [sentence]
  two = dict(only, unknown_element=[record("UNK"), record("UNK", "2")])
  assert note(two) == ["2 atoms of unknown element not scored"]
  assert note(two, uppercase=True, prefix="  ") == [
    "  2 ATOMS OF UNKNOWN ELEMENT NOT SCORED"]
  residue = dict(chain_id="B", resseq="1", icode="", resname="UNL",
    num_clashes_left_out=3)
  hydrogen = dict(residue, altloc="", name="H11")
  everything = dict(residues=[residue], hydrogens=[hydrogen],
    unknown_element=[record("UNK")])
  assert note(everything) == [t13.sentence, "UNL B 1", sentence,
    "1 H or D atom not scored (no bonded heavy atom)"], note(everything)
  many = dict(everything, unknown_element=[record("UNK", str(i))
    for i in range(123456)])
  for prefix in t13.remark_3:
    lines = note(many, prefix=prefix + "  ", uppercase=True)
    assert max([len(l) for l in lines]) <= 80, lines
    assert lines[2] == prefix + \
      "  123456 ATOMS OF UNKNOWN ELEMENT NOT SCORED", lines
  # saved before there was the key
  before = dict(residues=[residue], hydrogens=[hydrogen])
  assert note(before) == [t13.sentence, "UNL B 1",
    "1 H or D atom not scored (no bonded heavy atom)"]
  assert note(dict(residues=[], hydrogens=[], unknown_element=[])) == []

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_model = t7.scored_copy(t.model_from_str(t.models[0][1]))
    peptide_h = t7.rows(peptide_model).split("\n", 1)[1] + "TER\n"
    test_the_note()
    test_only_an_atom_of_unknown_element(peptide_h)
    test_two_processes(peptide_h)
    print("OK")
