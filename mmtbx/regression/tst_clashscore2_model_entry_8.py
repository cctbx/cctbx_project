import pickle
from cctbx import crystal
from iotbx.data_manager import DataManager
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_5 as t5
from mmtbx.regression.tst_clashscore2_model_entry_6 import text_of
from mmtbx.regression.tst_clashscore2_symmetry_shifted_model import (
  f2_str, SHIFT)
from mmtbx.validation import clashscore2

'''
The text of the Probe file asked for after the score
(clashscore2.add_probe_unformatted()) of a model that carries a shift, with
the clashes with symmetry mates counted: in the frame of the crystal, as the
text asked for with the score. With mmtbx.hydrogens.USE_OLD_REDUCE = False:
the text asked of the model statistics again after a failed raw run of
probe2. And hydrogen_placement_error after reset_module(), as the callback
of the GUI sends it.
The text asked for late: tst_clashscore2_model_entry_7.py. Two processes:
tst_clashscore2_model_entry_9.py.
'''

def scored(shift, **kwds):
  """clashscore2 with the mates counted on f2_str, shifted into a 45 A P 1
  box in memory if shift; the data manager is held with the result."""
  dm = DataManager(["model"])
  dm.process_model_str("model", f2_str)
  if shift is not None:
    dm.get_model().shift_model_and_set_crystal_symmetry(shift_cart=shift,
      crystal_symmetry=crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1"))
  result = clashscore2.clashscore2(hydrogens.default_probe_phil(),
    data_manager=dm, out=null_out(), count_symmetry_clashes=True, **kwds)
  return dm, result

def assert_same_text(a, b, label):
  """two texts of probe2: the same records, numbers within 0.002"""
  lines_a, lines_b = a.splitlines(), b.splitlines()
  assert len(lines_a) == len(lines_b) > 0, (label, len(lines_a), len(lines_b))
  for line_a, line_b in zip(lines_a, lines_b):
    fields_a, fields_b = line_a.split(":"), line_b.split(":")
    assert fields_a[:5] == fields_b[:5] and fields_a[12:14] == fields_b[12:14], (
      label, line_a, line_b)
    for i in (5, 6, 7, 8, 9, 10, 11, 14, 15, 16, 17, 18):
      assert abs(float(fields_a[i]) - float(fields_b[i])) < 2.e-3, (
        label, line_a, line_b)

def state(result):
  """what a late request leaves alone, and the sites of the returned model"""
  model = result.hydrogenated_model
  cells = [cs if cs is None else
    (cs.unit_cell().parameters(), str(cs.space_group_info()))
    for cs in (model.crystal_symmetry(), model.unit_cell_crystal_symmetry())]
  return (result.probe_clashscore_manager.probe_json,
    [(key, [c.xyz for c in clashes])
     for key, clashes in sorted(result.list_dict.items())],
    result.as_coot_data(), result.as_JSON(), model.shift_cart(), cells,
    [a.id_str() for a in model.get_hierarchy().atoms()]
    ), model.get_sites_cart().deep_copy()

def test_late_text_of_shifted_model():
  """f2_str as it is and shifted by (10, 20, 30) into a box, H kept and H
  placed: the late text is the text asked for with the score; the saved
  JSON, the clash points and the returned model are as before the request"""
  for kept in (True, False):
    for shift in (None, SHIFT):
      label = "H kept %s, shift %s" % (kept, shift)
      dm_1, first = scored(shift, keep_hydrogens=kept,
        save_probe_unformatted=True)
      dm_2, late = scored(shift, keep_hydrogens=kept, save_probe_output=True)
      assert text_of(late) is None, label
      assert approx_equal(late.get_clashscore(), first.get_clashscore(),
        eps=1.e-6, out=None), label
      assert late.get_clashscore() > 0, label
      model = late.hydrogenated_model
      before, sites = state(late)
      assert len(before[1][0][1]) > 0 and before[0] is not None, label
      late.add_probe_unformatted()
      assert_same_text(text_of(late), text_of(first), label)
      after, sites_after = state(late)
      assert late.hydrogenated_model is model, label
      assert after == before, label
      assert approx_equal(sites_after, sites, eps=1.e-6, out=None), label
      assert before[4] == shift, (label, before[4])

def test_text_after_failed_raw_run():
  """the raw run fails on a request after the score: its error; the next
  request gives the text, on the same result"""
  model = t.model_from_str(t.models[0][1])
  stats = model.geometry_statistics(fast_clash=False, condensed_probe=False)
  with t.flag_off() as spy:
    result = stats.clash().clashes
    with t5.raw_run(error="raw run failed") as raw:
      try:
        stats.clash(probe_unformatted=True)
      except Sorry as e:
        assert str(e) == "raw run failed", str(e)
      else:
        raise AssertionError("the error of the raw run is lost")
    assert raw.formats == ["raw"], raw.formats
    assert result.probe_clashscore_manager.probe_unformatted is None
    again = stats.clash(probe_unformatted=True).clashes
  assert spy.calls == [], spy.calls
  assert again is result
  assert t.bad_overlaps(again.probe_clashscore_manager.probe_unformatted)[0] \
    == [-0.457]

def test_placement_error_after_reset_module():
  """hydrogen_placement_error of a residue without restraints, after
  reset_module() (the callback of the GUI calls it before it sends an
  exception): pickled and read back as a Sorry of that class, with its
  message"""
  dm = DataManager(["model"])
  dm.process_model_str("model", t.models[2][1])
  error_class = clashscore2.hydrogen_placement_error
  saved = error_class.__module__
  try:
    clashscore2.check_and_add_hydrogen(
      probe_parameters=hydrogens.default_probe_phil(),
      data_manager_model=dm.get_model(), nuclear=False, keep_hydrogens=True,
      do_flips=False, log=null_out())
  except Sorry as e:
    assert type(e) is error_class, type(e)
    try:
      e.reset_module()
      assert error_class.__module__ == clashscore2.__name__, (
        error_class.__module__)
      back = pickle.loads(pickle.dumps(e))
    finally:
      error_class.__module__ = saved
    assert type(back) is error_class
    assert isinstance(back, Sorry)
    assert str(back) == str(e) and "UNL" in str(back), str(back)
  else:
    raise AssertionError("H placed on a residue without restraints")
  # Sorry itself is as it was
  assert Sorry.__orig_module__ == "libtbx.utils"

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_late_text_of_shifted_model()
    test_text_after_failed_raw_run()
    test_placement_error_after_reset_module()
    print("OK")
