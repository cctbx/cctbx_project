import os
import tempfile
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unknown_element_name as c
from mmtbx.regression import tst_clashscore2_unknown_element_name_2 as n

'''
An H or D of a ligand that was written without its element, 2.0 A from
an N of the peptide, with mmtbx.hydrogens.USE_OLD_REDUCE = False. While
the atom has no element the interpretation of the caller's model links it
to the N (a bond made from the distance). That link is not taken over:
the copy that is scored, where the atom has the element of its name, is
linked afresh. So the atom is left out and named as an H without a bonded
atom, the peptide gets its H, and the MolProbity command gives the score
and the clashes of the file with the element written. The statistics, the entry
and a hierarchy given beside the model: ..._name_5.py.
'''

def record(name):
  return dict(chain_id="X", resseq="999", icode="", resname="UNL",
    altloc="", name=name)

def test_command_h_and_d_without_element():
  """H1 and D1 of UNL with a blank element and with the element written,
  through the MolProbity command: the one clash of the peptide in 30
  atoms. Without its element the atom is named as an H or D without a
  bonded atom"""
  with tempfile.TemporaryDirectory() as tmp:
    for name in ("H1", "D1"):
      found = []
      for element in (name[0], " "):
        label = (name, element)
        file_name = os.path.join(tmp, name + element.strip() + ".pdb")
        with open(file_name, "w") as f:
          f.write(t.pdb_str + n.row % (name, "UNL", element) + "END\n")
        with t.flag_off() as spy:
          result = c.molprobity_command(file_name, file_name + "_dir").clashes
        assert spy.calls == [], (label, spy.calls)
        # with the element written the statistics take the H out of what
        # they score, as every H of the model: nothing is named
        assert result.hydrogens_left_out == (
          {} if element.strip() else {"": [record(name)]}), (label,
          result.hydrogens_left_out)
        assert result.unknown_element_left_out == {}, (label,
          result.unknown_element_left_out)
        assert result.probe_clashscore_manager.n_atoms == 30, (label,
          result.probe_clashscore_manager.n_atoms)
        assert approx_equal(result.get_clashscore(), 1000. / 30, eps=1.e-6,
          out=None), (label, result.get_clashscore())
        found.append(t.clash_list(result))
      assert found[0] == found[1] and len(found[0]) == 1, (name, found)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_command_h_and_d_without_element()
    print("OK")
