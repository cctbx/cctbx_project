from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h_placement as tp
from mmtbx.validation import clashscore2

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False, the heavy-atom peptide with one
H or D that has no bonded heavy atom, through clashscore2_of_model() and the
model statistics: that atom is left out and named, and H are placed, so the
peptide has its one clash in 30 atoms (33 with the three atoms of UNL). The
model that was given is as it was.
MolProbity and the program: tst_clashscore2_unbonded_h_placement_3.py.
The class, and the model without that atom beside it:
tst_clashscore2_unbonded_h_placement.py.
'''

def assert_placed(result, record, n, label):
  assert approx_equal(result.get_clashscore(), 1000. / n, eps=1.e-6,
    out=None), (label, result.get_clashscore())
  clashes = t.clash_list(result)
  assert len(clashes) == 1 and clashes[0][2] == -0.457, (label, clashes)
  assert tp.n_atoms(result) == n, (label, tp.n_atoms(result))
  assert result.hydrogens_left_out == {"": [record]}, (label,
    result.hydrogens_left_out)
  assert len(result.residues_without_restraints.get("", [])) == int(
    n == 33), label

def test_entry_and_statistics():
  """the entry on the four models; the statistics on two of them, UNL H11
  alone and UNL with its three atoms and H11"""
  for label, text, without, record, n in tp.cases():
    model = t.model_from_str(text)
    before = t.atoms_of(model)
    with t.flag_off() as spy:
      assert_placed(clashscore2.clashscore2_of_model(model), record, n, label)
      if record["name"] == "H11":
        clash = model.geometry_statistics(use_hydrogens=True,
          fast_clash=False, condensed_probe=False).clash()
        assert_placed(clash.clashes, record, n, label)
        assert approx_equal(clash.score, 1000. / n, eps=1.e-6, out=None)
    assert spy.calls == [], (label, spy.calls)
    assert t.atoms_of(model)[0] == before[0], label

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_entry_and_statistics()
    print("OK")
