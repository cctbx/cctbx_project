from io import StringIO
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_model_entry_13 as t13
from mmtbx.regression import tst_clashscore2_model_entry_15 as t15
from mmtbx.regression import tst_clashscore2_unbonded_h as h

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False an H or D without a bonded heavy
atom in a residue without restraints is not scored
(tst_clashscore2_model_entry_7.py). The model statistics and MolProbity say
so: the note under the clashscore says how many in the MODEL the score is
of, the detail lines of MolProbity's report name them for every MODEL.
The compact summary has its own copy of the data.
The note for the residues: tst_clashscore2_model_entry_13.py, _15.
'''

h_sentence = "1 H or D atom not scored (no bonded heavy atom)"
h_detail = "H or D not scored (no bonded heavy atom): UNL B 1 H11"

def test_hydrogens_not_scored(peptide):
  """the peptide with its H, UNL with H11: the note counts the H, the
  detail names it. Two MODELs: the detail names it for each. UNL B 1 that
  is H11 alone: no residue without restraints is left, the H is reported.
  Two H with the same labels: both counted. An edit of the compact
  summary's data does not change the report"""
  ligand = t.unl.replace("TER\n", "") + t7.unl_h + "TER\n"
  one = t.cryst1 + peptide + ligand + "END\n"
  with t.flag_off() as spy:
    model, result, report, summary = t15.molprobity_texts(one, True)
    note = ["  " + t13.sentence, "  UNL B 1", "  " + h_sentence]
    assert t15.following(report, t15.summary_line % " 30.30", 3) == note, report
    assert t15.following(report, "  " + t13.score_line % "30.30", 3) == [
      "  " + line for line in note]
    assert report.splitlines().count("  " + h_detail) == 1, report
    assert report.count(h_sentence.split("atom ")[1]) == 3, report
    assert result.summarize().clashscore_left_out["hydrogens"] == \
      result.clashes.hydrogens_left_out[""]
    # the compact summary has its own data
    compact = result.summarize()
    compact.clashscore_left_out["residues"][0]["chain_id"] = "x"
    compact.clashscore_left_out["hydrogens"].pop()
    again = StringIO()
    result.show(out=again)
    assert again.getvalue() == report, again.getvalue()
    # two MODELs
    model_2, stats = t13.statistics_of(t6.two_models(peptide + ligand,
      peptide + ligand), use_hydrogens=True)
    clash = stats.clash()
    assert [len(v) for v in clash.clashes.hydrogens_left_out.values()
      ] == [1, 1]
    assert len(clash.left_out_of_score["hydrogens"]) == 1
    assert t13.after_score(t13.shown(stats))[-1] == "  " + h_sentence
    detail = StringIO()
    clash.clashes.show_left_out(out=detail)
    assert [" ".join(l.split()) for l in detail.getvalue().splitlines()
      if "H or D not scored" in l] == ["MODEL 1 " + h_detail, "MODEL 2 " + h_detail]
    # a residue that is this H alone
    model_3, stats = t13.statistics_of(t.cryst1 + peptide + t7.unl_h
      + "TER\nEND\n", use_hydrogens=True)
    clash = stats.clash()
    assert clash.clashes.residues_without_restraints == {}
    assert clash.left_out_of_score == dict(residues=[],
      hydrogens=clash.clashes.hydrogens_left_out[""])
    t13.only_these(clash, ["left_out_of_score"])
    assert t13.after_score(t13.shown(stats, uppercase=True)) == [
      (t13.score_line % "33.33").upper(), "  " + h_sentence.upper()]
    detail = StringIO()
    clash.clashes.show_left_out(out=detail, prefix="  ")
    assert detail.getvalue() == "  " + h_detail + "\n", detail.getvalue()
  assert spy.calls == [], spy.calls
  # two records that look alike
  left_out = dict(residues=[],
    hydrogens=clash.left_out_of_score["hydrogens"] * 2)
  assert t13.clashscore2.left_out_note(left_out) == [
    "2 H or D atoms not scored (no bonded heavy atom)"]

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_hydrogens_not_scored(h.peptide_with_h())
    print("OK")
