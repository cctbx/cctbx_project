from cctbx import crystal
from iotbx.data_manager import DataManager
from libtbx.utils import null_out
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_symmetry_shifted_model as sym
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_placement_4 as t4
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.validation import clashscore2

'''
clashscore2 on a model with an atom of element X
(tst_clashscore2_unknown_element.py): the options of the score and of the
output are those of the call, the models that are kept have no such atom,
and a model in a box, with the clashes with symmetry mates counted, is
reported in the frame of the caller.
'''

def crystal_and_box(text, **kw):
  """as sym.shifted_and_not(), for a model that is interpreted before it
  is put into the box: mmtbx.model shifts no model with an element X"""
  kw.update(count_symmetry_clashes=True)
  model = t.model_from_str(text)
  model.shift_model_and_set_crystal_symmetry(shift_cart=sym.SHIFT,
    crystal_symmetry=crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1"))
  assert model.get_restraints_manager() is not None
  before = sym.model_state(model)
  dm = DataManager(["model"])
  dm.add_model("model", model)
  shifted = clashscore2.clashscore2(hydrogens.default_probe_phil(), dm,
    keep_hydrogens=True, ignore_missing_restraints=True, out=null_out(),
    ccd_message_out=null_out(), **kw)
  assert sym.model_state(model) == before
  return t.reference(text, **kw)[1], shifted

def test_options_and_box(peptide):
  """fast and condensed; nuclear with a B cutoff, the processed model and
  the Probe text kept; the mates counted for a model in a box: as the
  model without the atom"""
  without = t.cryst1 + peptide + "END\n"
  text = t.cryst1 + peptide + x.unx + "END\n"
  for options in (dict(fast=True, condensed_probe=True),
      dict(nuclear=True, b_factor_cutoff=40, keep_processed_model=True,
        save_probe_unformatted=True)):
    dm, result = t.reference(text, **options)
    dm_2, expected = t.reference(without, **options)
    t4.as_control(result, expected, options)
    assert result.unknown_element_left_out == {"": [x.unx_record]}, options
    assert dm.get_model().get_hierarchy().atoms_size() == 31, options
    if "keep_processed_model" in options:
      assert result.processed_model is result.processed_master
      for model in (result.processed_model, result.hydrogenated_model):
        assert model.get_hierarchy().atoms_size() == 30
      assert result.probe_clashscore_manager.probe_unformatted == \
        expected.probe_clashscore_manager.probe_unformatted
  options = dict(save_probe_output=True)
  plain, boxed = crystal_and_box(text, **options)
  expected, expected_boxed = crystal_and_box(without, **options)
  t4.as_control(plain, expected, "crystal")
  t4.as_control(boxed, expected_boxed, "box")
  sym.assert_as_unshifted(plain, boxed)
  assert sym.saved_dots(boxed) == sym.saved_dots(expected_boxed)
  assert tuple(boxed.hydrogenated_model.shift_cart()) == sym.SHIFT
  for result in (plain, boxed):
    assert result.unknown_element_left_out == {"": [x.unx_record]}

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_options_and_box(h.peptide_with_h())
    print("OK")
