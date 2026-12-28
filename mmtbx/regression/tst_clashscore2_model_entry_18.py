import pickle
from io import StringIO
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_model_entry_13 as t13
from mmtbx.regression import tst_clashscore2_model_entry_15 as t15
from mmtbx.regression import tst_clashscore2_model_entry_17 as t17
from mmtbx.regression import tst_clashscore2_unknown_element as x

'''
MolProbity with mmtbx.hydrogens.USE_OLD_REDUCE = False on a model with an
atom of unknown element (tst_clashscore2_model_entry_17.py): the note is
under both clashscore lines of the report, also when such an atom is all
that was left out; the detail line names the atoms once for each MODEL.
The compact summary has its own copy of the data. Several MODELs: the
note is of the MODEL the score is of, the detail lines name every MODEL.
With a residue without restraints and an H that was not scored: the
order of the lines.
'''

detail = "Atoms of unknown element not scored: UNX X 999 UNK"

def test_molprobity(peptide):
  """the report of the peptide with one atom of element X: the note under
  both scores, the detail line once; the compact summary keeps the data,
  as its own copy, also in a pickle"""
  label, text, without = x.cases(peptide)[0]
  with t.flag_off() as spy:
    model, result, report, summary = t15.molprobity_texts(text, True)
  assert spy.calls == [], spy.calls
  note = ["  " + t17.sentence]
  assert t15.following(report, t15.summary_line % " 33.33", 1) == note, report
  assert t15.following(report, "  " + t13.score_line % "33.33", 1) == [
    "  " + line for line in note], report
  assert report.splitlines().count("  " + detail) == 1, report
  assert report.count("not scored") == 3, report
  assert "without restraints" not in report
  lines = summary.splitlines()
  assert lines[lines.index(t15.summary_line % " 33.33"):][:2] == [
    t15.summary_line % " 33.33"] + note, summary
  compact = result.summarize()
  assert compact.clashscore_left_out == dict(residues=[], hydrogens=[],
    unknown_element=[x.unx_record]), compact.clashscore_left_out
  out = StringIO()
  pickle.loads(pickle.dumps(compact)).show(out=out)
  assert out.getvalue() == summary
  # its own copy
  compact.clashscore_left_out["unknown_element"].pop()
  again = StringIO()
  result.show(out=again)
  assert again.getvalue() == report, again.getvalue()

def test_models_and_order(peptide):
  """two MODELs with the atom in each: the note counts that of the scored
  MODEL, the detail names both. The atom in the second MODEL only: in the
  detail, not in the note. With UNL and its unbonded H: residues, atoms of
  unknown element, H"""
  body = peptide + x.unx
  with t.flag_off():
    model, stats = t13.statistics_of(t6.two_models(body, body),
      use_hydrogens=True)
    clash = stats.clash()
    assert [len(v) for v in clash.unknown_element_left_out.values()] == [1, 1]
    assert clash.left_out_of_score["unknown_element"] == [x.unx_record]
    assert t13.after_score(t13.shown(stats))[1:] == ["  " + t17.sentence]
    out = StringIO()
    clash.clashes.show_left_out(out=out)
    assert [" ".join(l.split()) for l in out.getvalue().splitlines()] == [
      "MODEL 1 " + detail, "MODEL 2 " + detail], out.getvalue()
    # the second MODEL only
    model_2, stats = t13.statistics_of(t6.two_models(peptide, body),
      use_hydrogens=True)
    clash = stats.clash()
    assert [k.strip() for k in clash.unknown_element_left_out] == ["2"]
    assert not hasattr(clash, "left_out_of_score")
    shown = t13.shown(stats)
    assert t13.after_score(shown) == [t13.score_line % "33.33"], shown
    assert "not scored" not in shown
    out = StringIO()
    clash.clashes.show_left_out(out=out)
    assert [" ".join(l.split()) for l in out.getvalue().splitlines()] == [
      "MODEL 2 " + detail], out.getvalue()
    # everything that can be left out
    ligand = t.unl.replace("TER\n", "") + t7.unl_h + "TER\n"
    model_3, stats = t13.statistics_of(t.cryst1 + peptide + ligand + x.unx
      + "END\n", use_hydrogens=True)
    assert t13.after_score(t13.shown(stats))[1:] == ["  " + t13.sentence,
      "  UNL B 1", "  " + t17.sentence,
      "  1 H or D atom not scored (no bonded heavy atom)"], \
      t13.after_score(t13.shown(stats))

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_model = t7.scored_copy(t.model_from_str(t.models[0][1]))
    peptide_h = t7.rows(peptide_model).split("\n", 1)[1] + "TER\n"
    test_molprobity(peptide_h)
    test_models_and_order(peptide_h)
    print("OK")
