import pickle
from mmtbx import hydrogens
from mmtbx.model import statistics
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_13 as t13

'''
The note of the model statistics on what the clashscore leaves out
(tst_clashscore2_model_entry_13.py) with two processes, and for a score that
is there when mmtbx.hydrogens.USE_OLD_REDUCE changes: data and note are
those of the result that was made, with one process and with two, on the
same object and after a pickle. A result of the old pair has neither.
'''

note = [t13.score_line % "30.30", "  " + t13.sentence, "  UNL B 1"]

def test_cached_score_keeps_its_note():
  """scored with the flag off, asked again with the flag on"""
  for nproc in (1, 2):
    with t.flag_off() as spy:
      model, stats = t13.statistics_of(t13.with_unl, nproc=nproc)
      assert ("clash" in stats.computed_in_parallel()) == (nproc == 2)
      t13.assert_left_out(stats.clash())
      saved = pickle.dumps(stats)
    assert spy.calls == [], spy.calls
    assert hydrogens.use_old_reduce()
    for label, again in (("same object", stats),
        ("pickle", pickle.loads(saved))):
      clash = again.clash()
      assert abs(clash.score - 1000. / 33) < 1.e-3, (nproc, label)
      t13.assert_left_out(clash)
      assert t13.after_score(t13.shown(again)) == note, (nproc, label,
        t13.after_score(t13.shown(again)))
      t13.assert_left_out(again.result(slim=True).clash)

class old_result(object):
  """in place of the result of old reduce and old probe; what it says of
  residues without restraints is not passed on"""
  residues_without_restraints = {"": [dict(resname="UNL")]}
  hydrogens_left_out = {"": [dict(name="H11")]}
  def __init__(self, **kwds): pass
  def get_clashscore(self): return 12.34
  def left_out_of_score(self): return dict(residues=[], hydrogens=[])

def test_result_of_the_old_pair():
  """the flag on: no data, no note, the lines as they were; also with the
  flag off afterwards"""
  assert hydrogens.use_old_reduce()
  saved = statistics.clashscore
  try:
    statistics.clashscore = old_result
    model, stats = t13.statistics_of(t13.with_unl)
    clash = stats.clash()
    assert isinstance(clash.clashes, old_result)
    t13.assert_nothing_left_out(clash)
    with t.flag_off():
      again = stats.clash()
    assert isinstance(again.clashes, old_result)
    t13.assert_nothing_left_out(again)
    text = t13.shown(stats)
  finally:
    statistics.clashscore = saved
  assert t13.after_score(text) == [t13.score_line % "12.34"], text
  assert "without restraints" not in text

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_cached_score_keeps_its_note()
    test_result_of_the_old_pair()
    print("OK")
