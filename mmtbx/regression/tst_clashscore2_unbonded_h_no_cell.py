from io import StringIO
import json
from iotbx.data_manager import DataManager
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_symmetry_clashes as clashes
from mmtbx.regression import tst_clashscore2_symmetry_shifted_model as sym
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_placement as tp
from mmtbx.validation import clashscore2

'''
clashscore2 with count_symmetry_clashes=True when the last H of the input
is left out and H are placed (tst_clashscore2_unbonded_h_placement.py), for
a model without a unit cell (none, or the CRYST1 1 1 1 placeholder): the box
that the model is worked on in is not taken for a crystal in the second
pass. Reported as for the model without that H: no mates counted, the
warning about the missing cell.
The class twice on one data manager, a subclass:
tst_clashscore2_unbonded_h_no_cell_2.py.
'''

body = t.pdb_str.split("\n", 1)[1] # without the CRYST1 line
no_cell = ("", clashes.PLACEHOLDER)

def counted(result):
  """symmetry_clashes_counted of the JSON; the text warns about the missing
  cell when it is false, and only then"""
  flag = json.loads(result.as_JSON())["summary_results"][""][
    "symmetry_clashes_counted"]
  out = StringIO()
  result.show_summary(out=out)
  assert ("No unit cell:" in out.getvalue()) == (not flag), out.getvalue()
  return flag

def data_manager_of(text):
  dm = DataManager(['model'])
  dm.process_model_str("test.pdb", text)
  return dm

def score(dm, cls=clashscore2.clashscore2):
  return cls(hydrogens.default_probe_phil(), dm, keep_hydrogens=True,
    ignore_missing_restraints=True, count_symmetry_clashes=True,
    out=null_out(), ccd_message_out=null_out())

def cell_of(dm):
  cs = dm.get_model().crystal_symmetry()
  if cs is None or cs.unit_cell() is None: return None
  return cs.unit_cell().parameters()[:3]

def assert_no_crystal(result, label, left_out):
  assert not counted(result), label
  assert approx_equal(result.get_clashscore(), 1000. / 30, eps=1.e-6,
    out=None), (label, result.get_clashscore())
  assert len(result.results) == 1 and tp.n_atoms(result) == 30, label
  assert result.clash_dict_inside_model == {}, label
  assert result.hydrogens_left_out == left_out, (label,
    result.hydrogens_left_out)

def test_no_cell_is_no_crystal():
  """no cell, the placeholder: without and with the water H as the only H,
  no mates are counted. A P 1 cell of 20 A: counted. The model without a
  cell in a box in memory: not counted"""
  for cell in no_cell:
    for light, left_out in (("", {}), (h.water_h, {"": [h.water_record]})):
      dm = data_manager_of(cell + body + light + "END\n")
      assert_no_crystal(score(dm), (cell, light), left_out)
  lists = []
  for light, left_out in (("", {}), (h.water_h, {"": [h.water_record]})):
    result = score(data_manager_of(t.pdb_str + light + "END\n"))
    assert counted(result), light
    assert result.hydrogens_left_out == left_out, light
    lists.append((result.clash_dict, result.clash_dict_inside_model,
      sym.listed(result)))
  assert lists[0] == lists[1], lists
  assert list(lists[0][1].values()) == [1000. / 30], lists[0]
  boxed = sym.score(body + h.water_h + "END\n", shift=sym.SHIFT,
    count_symmetry_clashes=True, ignore_missing_restraints=True)
  assert_no_crystal(boxed, "box", {"": [h.water_record]})
  assert tuple(boxed.hydrogenated_model.shift_cart()) == sym.SHIFT

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_no_cell_is_no_crystal()
    print("OK")
