import math
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_caller_bonds_5 as b5
from mmtbx.regression import tst_clashscore2_caller_bonds_8 as b8
from mmtbx.regression import tst_clashscore2_caller_bonds_11 as b11
from mmtbx.regression import tst_clashscore2_model_entry as t

'''
As tst_clashscore2_caller_bonds_11.py, for ALA CB and CYS SG at 2.310 A,
the limit (0.76 + 1.05 + 0.5), with a bond of ideal length 1.81 A: carried
wherever the model lies (every atom moved by 0.001 A, the computed
distance comes out on the other side of 2.31), and not carried when SG is
0.001 A to the side (2.3100002 A) or the distance is 2.311 A.
'''

edit = b11.edit_of("chain A and name CB", "chain B and name SG", "1.81")

def cys_at(distance, dy=-.619):
  return b8.moved(b.cys, distance - 1.565, dy, -.483)

def test_c_and_s_at_the_limit():
  """no clash at 2.310 A, as an edit and in place"""
  b11.assert_carried(b.cryst1 + b.ala + cys_at(2.31) + "END\n", b.i_cb,
    b.i_sg, 2.31, 1.81, edit, 25)

def test_wherever_the_model_lies():
  """the same after every atom is moved by 0.001 A along x"""
  text = b.cryst1 + b8.moved(b.ala + cys_at(2.31), .001, 0, 0) + "END\n"
  model = b8.with_edit(text, edit)
  atoms = model.get_hierarchy().atoms()
  assert approx_equal(atoms[b.i_cb].distance(atoms[b.i_sg]), 2.31,
    eps=1.e-9, out=None)
  result = b5.by_both(model, "moved")
  assert t.clash_list(result) == [], t.clash_list(result)

def test_just_beyond_the_limit():
  """SG 0.001 A to the side, 2.3100002 A from CB, and at 2.311 A: the
  bond is not carried, the two clashes at SG are counted"""
  for text, distance in ((cys_at(2.31, dy=-.618), math.hypot(2.31, .001)),
      (cys_at(2.311), 2.311)):
    model = b8.with_edit(b.cryst1 + b.ala + text + "END\n", edit)
    atoms = model.get_hierarchy().atoms()
    assert approx_equal(atoms[b.i_cb].distance(atoms[b.i_sg]), distance,
      eps=1.e-9, out=None), atoms[b.i_cb].distance(atoms[b.i_sg])
    with t.flag_off():
      result = b.clash_of(model).clashes
    found = t.clash_list(result)
    assert sorted([(c[0][-4:].strip(), c[1][-4:].strip()) for c in found]
      ) == [("CB", "SG"), ("HB2", "SG")], (distance, found)
    assert approx_equal(result.get_clashscore(), 80, eps=1.e-6, out=None)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_c_and_s_at_the_limit()
    test_wherever_the_model_lies()
    test_just_beyond_the_limit()
    print("OK")
