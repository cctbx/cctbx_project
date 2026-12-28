from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_symmetry_shifted_model as sym
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_placement_4 as t4
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.regression import tst_clashscore2_unknown_element_2 as x2

'''
clashscore2 on a model with an atom of element X
(tst_clashscore2_unknown_element.py) and H without a bonded heavy atom
(tst_clashscore2_unbonded_h.py): an H beside the atom in its residue, and
a water H that is the last H of the input, so that H are placed
(tst_clashscore2_unbonded_h_placement.py). MODELs.
'''

def test_h_of_the_atom_and_models(peptide):
  """an H beside the atom in its residue has no heavy neighbour: it is
  left out as every such H, and both are named. Two MODELs: the atom is
  named for its MODEL. A MODEL that is only such an atom: a Sorry that
  names it"""
  label, text, without = x.cases(peptide)[0]
  dm, expected = t.reference(without)
  dm_2, result = t.reference(text.replace(x.unx, x.unx + x.unx_h))
  x.assert_as_without(result, expected, "its H", {"": [x.unx_h_record]})
  dm, result = t.reference(t6.two_models(peptide, peptide + x.unx))
  assert result.unknown_element_left_out == {"   2": [x.unx_record]}, (
    result.unknown_element_left_out)
  assert approx_equal(list(result.clash_dict.values()),
    [expected.get_clashscore()] * 2, eps=1.e-6, out=None), result.clash_dict
  try:
    t.reference(t6.two_models(peptide, x.unx))
  except Sorry as e:
    assert type(e) is Sorry, type(e)
    assert "MODEL 2" in str(e) and "unknown element" in str(e), str(e)
  else:
    raise AssertionError("a score without the atoms of MODEL 2")

def test_last_h_left_out():
  """the atom and a water H without its O, no other H: H are placed, and
  both are named; with the mates counted, in the crystal and in a box"""
  text = t.pdb_str + h.water_h + x.unx + "END\n"
  without = t.pdb_str + "END\n"
  plain, boxed = x2.crystal_and_box(text)
  expected, expected_boxed = x2.crystal_and_box(without)
  x.assert_as_without(plain, expected, "last H", {"": [h.water_record]})
  t4.as_control(plain, expected, "crystal")
  t4.as_control(boxed, expected_boxed, "box")
  sym.assert_as_unshifted(plain, boxed)
  for result in (plain, boxed):
    assert result.unknown_element_left_out == {"": [x.unx_record]}
    assert result.hydrogens_left_out == {"": [h.water_record]}

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_h_of_the_atom_and_models(h.peptide_with_h())
    test_last_h_left_out()
    print("OK")
