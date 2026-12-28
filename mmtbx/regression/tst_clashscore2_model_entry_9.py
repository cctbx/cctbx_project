from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry
from mmtbx import hydrogens
from mmtbx.model import statistics
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_5 as t5
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.validation import clashscore2

'''
The model statistics with mmtbx.hydrogens.USE_OLD_REDUCE = False in two
processes (compute_in_parallel(nproc=2)): an error of the clash analysis is
raised in the parent, as with one process; no H placed is no score; two
MODELs score as with one process, and the Probe text of the first of them
beside the JSON that clashscore2 keeps. The errors made here for the parts that
are not changed are printed by their processes (CAUGHT EXCEPTION).
One process: tst_clashscore2_model_entry_5.py.
'''

class failing(object):
  """a method of the model statistics, or H placement, replaced by an error
  for the time of the block"""
  def __init__(self, owner, name, error):
    self.owner, self.name, self.error = owner, name, error
  def __enter__(self):
    self.saved = getattr(self.owner, self.name)
    def stop(*args, **kwds):
      raise self.error
    setattr(self.owner, self.name, stop)
  def __exit__(self, *args):
    setattr(self.owner, self.name, self.saved)

def statistics_of(text, nproc, **kwds):
  model = t.model_from_str(text)
  kwds.setdefault("fast_clash", False)
  kwds.setdefault("condensed_probe", False)
  return model, model.geometry_statistics(nproc=nproc, **kwds)

def test_two_workers():
  """compute_in_parallel(nproc=2) with the flag off: the error of probe2
  with its text; no H placed: no score; two MODELs as with one worker. An
  error of another part, and of the clash part with the flag on, is not
  raised, as before"""
  with t.flag_off() as spy:
    # the workers are forks: they have the replaced run of probe2
    try:
      with t5.probe2_stops():
        statistics_of(t5.text_with_one_h, 2, use_hydrogens=True)
    except Sorry as e:
      assert str(e) == t5.probe2_stops.error, str(e)
    else:
      raise AssertionError("the error of probe2 is lost with two workers")
    # no H placed: no score. The error of another part is not raised.
    with failing(hydrogens, "place_and_optimize_hydrogens", Sorry("no H")), \
         failing(statistics.geometry, "cablam", ValueError("no cablam")):
      model, stats = statistics_of(t.models[0][1], 2)
    assert "clash" in stats.computed_in_parallel()
    clash = stats.clash()
    assert clash.score is None and clash.clashes is None
    assert stats.cablam() is None
    assert stats.ramachandran().favored is not None
    # two MODELs: the result of one worker
    for first, second, score, overlaps in t6.cases[:1]:
      text = t6.two_models(first, second)
      model_1, one = statistics_of(text, 1)
      model_2, two = statistics_of(text, 2)
      assert one.computed_in_parallel() == []
      assert "clash" in two.computed_in_parallel()
      a, b = one.clash(probe_unformatted=True), two.clash()
      # clashscore2 asked for the JSON and the text: the JSON is that of
      # the last MODEL as before, the text that of the first
      dm, both = t.reference(text, save_probe_output=True,
        save_probe_unformatted=True)
      dm_2, json_only = t.reference(text, save_probe_output=True)
      assert t6.text_of(both) == t6.text_of(a.clashes)
      assert t6.text_of(json_only) is None
      assert both.probe_clashscore_manager.probe_json == \
        json_only.probe_clashscore_manager.probe_json
      assert both.probe_clashscore_manager.model_id == \
        json_only.probe_clashscore_manager.model_id
      assert approx_equal(a.score, score, eps=1.e-3, out=None), a.score
      assert approx_equal(b.score, a.score, eps=1.e-6, out=None), b.score
      assert isinstance(b.clashes, clashscore2.clashscore2)
      assert t.clash_list(b.clashes) == t.clash_list(a.clashes)
      assert len(t.clash_list(b.clashes)) == len(overlaps)
      assert b.clashes.clash_dict == a.clashes.clash_dict
  assert spy.calls == [], spy.calls
  # the flag on: an error of the clash part is not raised
  assert hydrogens.use_old_reduce()
  with failing(statistics.geometry, "clash", ValueError("no clash")):
    model, stats = statistics_of(t.models[0][1], 2)
  assert "clash" in stats.computed_in_parallel()
  assert stats.cablam() is not None
  try:
    stats.clash().score
  except AttributeError:
    pass
  else:
    raise AssertionError("the clash part with the flag on has changed")

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_two_workers()
    print("OK")
