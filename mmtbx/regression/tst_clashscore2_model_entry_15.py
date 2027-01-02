import pickle
from io import StringIO
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_model_entry_13 as t13
import mmtbx.validation.molprobity

'''
MolProbity with mmtbx.hydrogens.USE_OLD_REDUCE = False on a model with a
residue without restraints: the two clashscore lines of the report are as
they were, each followed by the note on what the score leaves out
(tst_clashscore2_model_entry_13.py); the detail lines of clashscore2 come
once. Several MODELs: the note is of the MODEL the score is of, the detail
lines name every MODEL.
The H that were not scored: tst_clashscore2_model_entry_16.py.
'''

summary_line = "  Clashscore            = %s"

def molprobity_texts(text, keep_hydrogens=False):
  model = t.model_from_str(text)
  result = mmtbx.validation.molprobity.molprobity(model=model,
    keep_hydrogens=keep_hydrogens, flags=t.no_flips())
  report, summary = StringIO(), StringIO()
  result.show(out=report)
  result.show_summary(out=summary)
  return model, result, report.getvalue(), summary.getvalue()

def following(text, line, n):
  lines = text.splitlines()
  assert lines.count(line) == 1, (line, text)
  return lines[lines.index(line) + 1:lines.index(line) + 1 + n]

def test_molprobity():
  """the report: both clashscore lines with the number alone, the note
  under each, the three detail lines once; the compact summary keeps the
  data; nothing for the peptide alone; a summary made or saved without the
  data"""
  with t.flag_off() as spy:
    model, result, report, summary = molprobity_texts(t13.with_unl)
    model_2, result_2, report_2, summary_2 = molprobity_texts(t13.peptide)
  assert spy.calls == [], spy.calls
  note = ["  " + t13.sentence, "  UNL B 1"]
  assert following(report, summary_line % " 30.30", 2) == note
  assert following(report, "  " + t13.score_line % "30.30", 2) == [
    "  " + line for line in note]
  detail = StringIO()
  result.clashes.show_left_out(out=detail, prefix="  ")
  detail = detail.getvalue().splitlines()
  assert len(detail) == 3 and detail[0].endswith(": UNL B 1"), detail
  lines = report.splitlines()
  for line in detail:
    assert lines.count(line) == 1, (line, report)
  assert report.count("without restraints") == 3, report
  # the detail lines follow the statistics, before the summary
  assert lines.index("  " + t13.score_line % "30.30") < \
    lines.index(detail[0]) < lines.index(summary_line % " 30.30")
  assert summary.splitlines()[summary.splitlines().index(
    summary_line % " 30.30"):][:3] == [summary_line % " 30.30"] + note
  assert summary.count("without restraints") == 1, summary
  compact = pickle.loads(pickle.dumps(result.summarize()))
  assert compact.clashscore_left_out["residues"] == \
    result.clashes.residues_without_restraints[""]
  out = StringIO()
  compact.show(out=out)
  assert out.getvalue() == summary
  # the peptide alone
  for text in (report_2, summary_2):
    assert "without restraints" not in text and "not scored" not in text
    assert text.splitlines().count(summary_line % " 33.33") == 1, text
  assert report_2.splitlines().count("  " + t13.score_line % "33.33") == 1
  assert result_2.summarize().clashscore_left_out is None
  # a summary made without the data, and one saved before there was any
  summary_class = mmtbx.validation.molprobity.summary
  values = dict((name, None) for name in summary_class.__slots__
    if name != "clashscore_left_out")
  values.update(clashscore=12.34, mpscore=1.5)
  out = StringIO()
  summary_class(**values).show(out=out)
  assert out.getvalue() == (summary_line % " 12.34") + \
    "\n  MolProbity score      =   1.50\n", out.getvalue()
  values.update(mpscore=None)
  old = summary_class.__new__(summary_class)
  old.__setstate__(values)
  out = StringIO()
  pickle.loads(pickle.dumps(old)).show(out=out)
  assert out.getvalue() == (summary_line % " 12.34") + "\n", out.getvalue()

def test_only_the_second_model():
  """two MODELs, UNL in the second: the data has it, the detail line names
  that MODEL, no note with the score (it is of the first MODEL)"""
  body = t.pdb_str.split("\n", 1)[1]
  with t.flag_off():
    model, stats = t13.statistics_of(t6.two_models(body, body + t.unl))
    clash = stats.clash()
    text = t13.shown(stats)
    detail = StringIO()
    clash.clashes.show_left_out(out=detail)
  assert [k.strip() for k in clash.clashes.residues_without_restraints
    ] == ["2"]
  t13.assert_nothing_left_out(clash)
  assert t13.after_score(text) == [t13.score_line % "33.33"], text
  assert "without restraints" not in text
  detail = detail.getvalue().splitlines()
  assert len(detail) == 3, detail
  assert detail[0].split() == \
    "MODEL 2 Residues without restraints: UNL B 1".split(), detail

def test_no_note_when_nothing_was_left_out():
  """one UNL atom 30 A from the peptide: both clashscore lines of the
  report without a note; the detail lines name the residue, once"""
  with t.flag_off() as spy:
    model, result, report, summary = molprobity_texts(t.pdb_str +
      t13.unl("C", 2, 1, dz=30.) + "END\n")
  assert spy.calls == [], spy.calls
  score = "%.2f" % result.clashscore()
  for text, line in ((report, "  " + t13.score_line % score),
      (report, summary_line % " " + score), (summary, summary_line % " "
      + score)):
    assert "restraints" not in following(text, line, 1)[0], text
  assert "contacts inside" not in report and "not scored:" not in summary
  assert report.count("without restraints") == 1, report
  assert following(report, "  Residues without restraints: UNL C 2", 1) == [
    "    overlaps inside them, not listed and not scored: 0"], report
  assert result.summarize().clashscore_left_out["residues"] == \
    result.clashes.residues_without_restraints[""]

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_molprobity()
    test_no_note_when_nothing_was_left_out()
    test_only_the_second_model()
    print("OK")
