from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_placement as tp

'''
clashscore2 places H when the last H or D of the input is left out
(tst_clashscore2_unbonded_h_placement.py). It places none when one H with
its bond stays, and none a second time when it placed the H itself.
'''

def test_no_placement():
  """one bonded H stays (GLY HA2): no H are placed, as before. The class
  placed the H and one of them has no bond: it is left out, and there is no
  second placement"""
  peptide = h.peptide_with_h()
  ha2 = [l for l in peptide.splitlines() if " HA2 GLY A   1" in l]
  assert len(ha2) == 1, ha2
  ser = [l for l in t.pdb_str.splitlines() if "SER A   2" in l][0]
  one_h = t.pdb_str.replace(ser, ha2[0] + "\n" + ser)
  with tp.placement() as spy:
    dm, result = t.reference(one_h + h.water_h + "END\n")
    dm_2, expected = t.reference(one_h + "END\n")
  assert spy.calls == 0, spy.calls
  assert tp.n_atoms(result) == tp.n_atoms(expected) == 16
  assert result.hydrogens_left_out == {"": [h.water_record]}
  assert result.clash_dict == expected.clash_dict
  assert t.clash_list(result) == t.clash_list(expected)
  # placement gives a water H without its O
  with tp.placement(text=t.cryst1 + peptide + h.water_h + "END\n") as spy:
    dm, result = t.reference(t.pdb_str + "END\n")
  assert spy.calls == 1, spy.calls
  dm_2, expected = t.reference(t.cryst1 + peptide + "END\n")
  tp.assert_as_without(result, expected, h.water_record, 30, "placed")

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_no_placement()
    print("OK")
