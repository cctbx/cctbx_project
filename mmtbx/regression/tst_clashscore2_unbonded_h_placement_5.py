from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_symmetry_shifted_model as sym
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_placement_4 as t4

'''
clashscore2 when the last H or D of the input is left out and H are placed
(tst_clashscore2_unbonded_h_placement.py): the options of the score and of
the output are those of the call, and a model in a box, with the clashes
with symmetry mates counted, is reported in the frame of the caller.
Two MODELs: tst_clashscore2_unbonded_h_placement_4.py.
'''

def test_options_and_box():
  """fast and condensed; nuclear with a B cutoff, the processed model and
  the Probe text kept; the mates counted for a model in a box: as the
  model without the H, the points and the dots in the frame of the caller"""
  text, without = t.pdb_str + h.water_h + "END\n", t.pdb_str + "END\n"
  for options in (dict(fast=True, condensed_probe=True),
      dict(nuclear=True, b_factor_cutoff=40, keep_processed_model=True,
        save_probe_unformatted=True)):
    dm, result = t.reference(text, **options)
    dm_2, expected = t.reference(without, **options)
    t4.as_control(result, expected, options)
    assert result.hydrogens_left_out == {"": [h.water_record]}, options
    if "keep_processed_model" in options:
      assert result.processed_model is result.processed_master
      assert result.processed_model.get_hierarchy().atoms_size() == 30
      assert result.probe_clashscore_manager.probe_unformatted == \
        expected.probe_clashscore_manager.probe_unformatted
  options = dict(save_probe_output=True, ignore_missing_restraints=True)
  plain, boxed = sym.shifted_and_not(text, **options)
  expected, expected_boxed = sym.shifted_and_not(without, **options)
  t4.as_control(plain, expected, "crystal")
  t4.as_control(boxed, expected_boxed, "box")
  sym.assert_as_unshifted(plain, boxed)
  sym.assert_saved_dots_shifted(plain, boxed, "the last H left out")
  assert sym.saved_dots(boxed) == sym.saved_dots(expected_boxed)
  assert tuple(boxed.hydrogenated_model.shift_cart()) == sym.SHIFT
  for result in (plain, boxed):
    assert result.hydrogens_left_out == {"": [h.water_record]}

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_options_and_box()
    print("OK")
