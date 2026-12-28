from libtbx.test_utils import approx_equal
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_model_entry_11 as t11
from mmtbx.regression import tst_clashscore2_unbonded_h as h

'''
clashscore2 with the H of the input kept, when the H or D that is left out
(no bonded heavy atom) is the last one of the input: the model without it is
a model without H, so H are placed on it, once. Score, clashes and number of
atoms are those of the same model given without that atom, and the atom is
named in hydrogens_left_out.
The class, as the command runs it. The entry and the statistics:
tst_clashscore2_unbonded_h_placement_2.py. MolProbity and the program: _3.
Two MODELs: _4. The options, a model in a box: _5. When no H are placed:
_6. A model without a unit cell: tst_clashscore2_unbonded_h_no_cell.py. The
class twice on one data manager, a subclass: ..._no_cell_2.py.
An H that is left out beside others: tst_clashscore2_unbonded_h.py.
'''

d11 = dict(t11.h11, name="D11")

def cases():
  """(label, the heavy-atom peptide with the atom, the same without it, its
  record, the number of atoms scored)"""
  return (
    ("UNL H11", t.pdb_str + t7.unl_h + "TER\nEND\n", t.pdb_str + "END\n",
      t11.h11, 30),
    ("UNL D11", t.pdb_str + t11.unl_d + "TER\nEND\n", t.pdb_str + "END\n",
      d11, 30),
    ("HOH H1", t.pdb_str + h.water_h + "TER\nEND\n", t.pdb_str + "END\n",
      h.water_record, 30),
    ("UNL with H11", t.pdb_str + t11.unl + t7.unl_h + "TER\nEND\n",
      t.pdb_str + t.unl + "END\n", t11.h11, 33))

class placement(object):
  """the calls of H placement are counted; text: it is replaced, and gives
  the model of this text"""
  def __init__(self, text=None):
    self.text = text
  def __enter__(self):
    self.saved = hydrogens.place_and_optimize_hydrogens
    self.calls = 0
    def place(*args, **kwds):
      self.calls += 1
      if self.text is None: return self.saved(*args, **kwds)
      return t.model_from_str(self.text, process=False)
    hydrogens.place_and_optimize_hydrogens = place
    return self
  def __exit__(self, *args):
    hydrogens.place_and_optimize_hydrogens = self.saved

def n_atoms(result):
  return result.hydrogenated_model.get_hierarchy().atoms_size()

def assert_as_without(result, expected, record, n, label):
  assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
    eps=1.e-6, out=None), (label, result.get_clashscore())
  assert t.clash_list(result) == t.clash_list(expected), (label,
    t.clash_list(result))
  assert result.clash_dict == expected.clash_dict, label
  assert n_atoms(result) == n_atoms(expected) == n, (label, n_atoms(result))
  assert result.residues_without_restraints == \
    expected.residues_without_restraints, label
  assert result.hydrogens_left_out == {"": [record]}, (label,
    result.hydrogens_left_out)

def test_last_h_left_out():
  """the four models: one placement, and the result of the model without
  the atom; the model that was given keeps it"""
  controls = {}
  for label, text, without, record, n in cases():
    if without not in controls:
      controls[without] = t.reference(without)[1]
      assert controls[without].hydrogens_left_out == {}, label
      assert len(controls[without].results) == 1, label
    with placement() as spy:
      dm, result = t.reference(text)
    assert spy.calls == 1, (label, spy.calls)
    assert_as_without(result, controls[without], record, n, label)
    atoms = dm.get_model().get_hierarchy().atoms()
    assert len(atoms) == n - 14, (label, len(atoms))
    assert atoms[-1].name.strip() == record["name"], label
  assert approx_equal(controls[t.pdb_str + "END\n"].get_clashscore(),
    1000. / 30, eps=1.e-6, out=None)
  assert approx_equal(result.get_clashscore(), 1000. / 33, eps=1.e-6,
    out=None)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_last_h_left_out()
    print("OK")
