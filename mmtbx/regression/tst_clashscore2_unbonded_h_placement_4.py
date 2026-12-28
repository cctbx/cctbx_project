from libtbx.utils import Sorry
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_model_entry_11 as t11
from mmtbx.regression import tst_clashscore2_symmetry_shifted_model as sym
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_placement as tp

'''
clashscore2 when the last H or D of the input is left out and H are placed
(tst_clashscore2_unbonded_h_placement.py), with two MODELs: the decision is
for the whole input, as it is for a model without H, and a MODEL of which no
atom stays stops the run.
A model in a box and the options: tst_clashscore2_unbonded_h_placement_5.py.
'''

body = t.pdb_str.split("\n", 1)[1]

def as_control(result, expected, label):
  assert result.clash_dict == expected.clash_dict, (label, result.clash_dict)
  assert sym.listed(result) == sym.listed(expected), label
  assert result.clash_dict_b_cutoff == expected.clash_dict_b_cutoff, label
  assert tp.n_atoms(result) == tp.n_atoms(expected), label

def test_two_models():
  """an H or D without a bonded heavy atom in each MODEL, and no other
  H: H are placed, once, and both MODELs are scored as without it. The
  other MODEL has its H: nothing is placed, as before. A MODEL that is
  only such an H: the Sorry that names it"""
  dm, expected = t.reference(t6.two_models(body, body))
  assert len(expected.clash_dict) == 2 and len(expected.results) == 1
  with tp.placement() as spy:
    dm, result = t.reference(t6.two_models(body + h.water_h,
      body + t11.unl_d))
  assert spy.calls == 1, spy.calls
  as_control(result, expected, "both")
  assert [result.hydrogens_left_out.get(k) for k in sorted(
    result.clash_dict)] == [[h.water_record], [tp.d11]], (
    result.hydrogens_left_out)
  peptide = h.peptide_with_h()
  with tp.placement() as spy:
    dm, result = t.reference(t6.two_models(body + t7.unl_h, peptide))
    dm_2, expected = t.reference(t6.two_models(body, peptide))
  assert spy.calls == 0, spy.calls
  as_control(result, expected, "H in the other MODEL")
  assert tp.n_atoms(result) == 45, tp.n_atoms(result)
  assert list(result.hydrogens_left_out.values()) == [[t11.h11]]
  for first, second, name in ((body, t7.unl_h, "MODEL 2"),
      (t11.unl_d, body, "MODEL 1")):
    try:
      t.reference(t6.two_models(first, second))
    except Sorry as e:
      assert name in str(e) and "nothing to score" in str(e), str(e)
    else:
      raise AssertionError("a score without the atoms of %s" % name)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_two_models()
    print("OK")
