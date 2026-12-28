from libtbx.utils import null_out
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_no_cell as nc
from mmtbx.regression import tst_clashscore2_unbonded_h_placement as tp
from mmtbx.validation import clashscore2

'''
clashscore2 on a model without a unit cell
(tst_clashscore2_unbonded_h_no_cell.py): the model that was given gets no
cell, so a second call on the same data manager counts no mates either.
A subclass with its own arguments, when the last H of the input is left out
and H are placed: it is initialized once.
'''

def test_twice_on_one_data_manager():
  """no cell, the placeholder; without H, with the water H as the only H:
  both calls count no mates, and the model of the caller has no cell"""
  for cell, light, left_out in (("", "", {}),
      (nc.no_cell[1], h.water_h, {"": [h.water_record]})):
    dm = nc.data_manager_of(cell + nc.body + light + "END\n")
    n = dm.get_model().get_number_of_atoms()
    assert nc.cell_of(dm) is None, cell
    for i in range(2):
      nc.assert_no_crystal(nc.score(dm), (cell, light, i), left_out)
      assert nc.cell_of(dm) is None, (cell, light, i, nc.cell_of(dm))
      assert dm.get_model().get_number_of_atoms() == n, (cell, light, i)

class with_tag(clashscore2.clashscore2):
  """arguments of its own, and a count of its initializations"""
  def __init__(self, data_manager, tag):
    self.tag = tag
    self.n_init = getattr(self, "n_init", 0) + 1
    clashscore2.clashscore2.__init__(self, hydrogens.default_probe_phil(),
      data_manager, keep_hydrogens=True, ignore_missing_restraints=True,
      out=null_out(), ccd_message_out=null_out())

def test_subclass():
  """the second pass is that of clashscore2, not of the subclass"""
  with tp.placement() as spy:
    result = with_tag(nc.data_manager_of(t.pdb_str + h.water_h + "END\n"),
      "tag")
  assert (result.n_init, result.tag, spy.calls) == (1, "tag", 1), (
    result.n_init, spy.calls)
  expected = t.reference(t.pdb_str + "END\n")[1]
  tp.assert_as_without(result, expected, h.water_record, 30, "subclass")
  assert "%.2f" % result.get_clashscore() == "33.33"

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_twice_on_one_data_manager()
    test_subclass()
    print("OK")
