from libtbx.test_utils import approx_equal
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression.tst_clashscore2_model_entry_6 import text_of

'''
The model statistics with mmtbx.hydrogens.USE_OLD_REDUCE = False: the text
of the Probe file asked for after the score is added to the result that is
there, without a second H placement, also with several MODELs (the text of
the MODEL the score is of). clashscore2 asked for the JSON and the text: the
JSON is that of the last MODEL as before, the text that of the first.
Several MODELs at once: tst_clashscore2_model_entry_6.py.
'''

class placements(object):
  """the calls of H placement"""
  def __enter__(self):
    self.saved = hydrogens.place_and_optimize_hydrogens
    self.n = 0
    def spy(*args, **kwds):
      self.n += 1
      return self.saved(*args, **kwds)
    hydrogens.place_and_optimize_hydrogens = spy
    return self
  def __exit__(self, *args):
    hydrogens.place_and_optimize_hydrogens = self.saved

def test_two_models_text_after_score():
  """two MODELs, in both orders: the text asked for after the score is that
  of the first MODEL, on the same result, with one H placement"""
  for first, second, score, overlaps in t6.cases:
    label = "first MODEL scores %.2f" % score
    text = t6.two_models(first, second)
    stats = t.model_from_str(text).geometry_statistics(fast_clash=False,
      condensed_probe=False)
    with t.flag_off() as spy, placements() as placed:
      late = stats.clash().clashes
      assert text_of(late) is None, label
      assert stats.clash(probe_unformatted=True).clashes is late, label
    assert spy.calls == [], (label, spy.calls)
    assert placed.n == 1, (label, placed.n)
    assert approx_equal(late.get_clashscore(), score, eps=1.e-3, out=None), (
      label, late.get_clashscore())
    assert len(late.as_coot_data()) == len(overlaps), label
    assert t.bad_overlaps(text_of(late))[0] == overlaps, (label,
      t.bad_overlaps(text_of(late))[0])
    if overlaps:
      # the JSON and the text asked of clashscore2: the text of the first
      # MODEL, the JSON of the last
      dm, both = t.reference(text, save_probe_output=True,
        save_probe_unformatted=True)
      dm_2, json_only = t.reference(text, save_probe_output=True)
      assert text_of(both) == text_of(late), label
      assert text_of(json_only) is None, label
      assert both.probe_clashscore_manager.probe_json == \
        json_only.probe_clashscore_manager.probe_json, label
      assert both.probe_clashscore_manager.model_id == \
        json_only.probe_clashscore_manager.model_id, label

def test_text_after_score():
  """result(), clash(probe_unformatted=True), result(): one H placement,
  one result object, the text on it; fast and condensed: one placement and
  no text"""
  for fast in (False, True):
    stats = t.model_from_str(t.models[1][1]).geometry_statistics(
      fast_clash=fast, condensed_probe=fast)
    with t.flag_off() as spy, placements() as placed:
      a = stats.result().clash.clashes
      b = stats.clash(probe_unformatted=True).clashes
      c = stats.result().clash.clashes
    assert spy.calls == [], (fast, spy.calls)
    assert placed.n == 1, (fast, placed.n)
    assert a is b and b is c, fast
    if fast:
      assert text_of(a) is None
    else:
      assert t.bad_overlaps(text_of(a))[0] == [-1.543, -1.379, -0.515, -0.457]
      # the score leaves the three inside UNL out
      assert len(a.results) == 1

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_two_models_text_after_score()
    test_text_after_score()
    print("OK")
