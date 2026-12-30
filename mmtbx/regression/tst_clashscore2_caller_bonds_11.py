from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_caller_bonds_5 as b5
from mmtbx.regression import tst_clashscore2_caller_bonds_7 as b7
from mmtbx.regression import tst_clashscore2_caller_bonds_8 as b8
from mmtbx.regression import tst_clashscore2_model_entry as t

'''
A measured distance that equals the limit for a bond of the caller that
goes by distance is within it, with mmtbx.hydrogens.USE_OLD_REDUCE =
False. The distance that is computed from the coordinates has roundoff
(1.870000000000002 for 1.870), which must not decide. Here O and N at
1.870 A (0.66 + 0.71 + 0.5) and C and O at 1.920 A (0.76 + 0.66 + 0.5),
each with an ideal length well below the limit, as a geometry edit and as
a bond added in place. C and S at 2.310 A, and the distances just beyond:
tst_clashscore2_caller_bonds_12.py. The ideal length at the limit:
..._9.py and ..._10.py.
'''

def edit_of(first, second, ideal):
  """the geometry edit of ..._7.py for two other atoms and ideal length"""
  edit = b7.edit
  for old, new in (("chain A and resseq 2 and name OG", first),
      ("chain A and resseq 3 and name N", second), ("2.9", ideal)):
    assert edit.count(old) == 1
    edit = edit.replace(old, new)
  return edit

def assert_carried(text, i, j, distance, ideal, edit, n_atoms):
  """the two atoms are at the distance, and with the bond as an edit and
  in place there is no clash, through the statistics and the entry"""
  for mode in ("edit", "in place"):
    if mode == "edit":
      model = b8.with_edit(text, edit)
    else:
      model = t.model_from_str(text)
      b5.add_proxy(model, i, j, "covalent geometry", distance_ideal=ideal)
    atoms = model.get_hierarchy().atoms()
    assert approx_equal(atoms[i].distance(atoms[j]), distance, eps=1.e-9,
      out=None), atoms[i].distance(atoms[j])
    result = b5.by_both(model, (mode, distance))
    assert t.clash_list(result) == [], (mode, distance, t.clash_list(result))
    assert result.get_clashscore() == 0, (mode, result.get_clashscore())
    assert result.probe_clashscore_manager.n_atoms == n_atoms

def test_o_and_n_at_the_limit():
  """SER OG 1.870 A from ALA N, the bond of ideal length 1.45 A: carried"""
  old = "  11.800  12.950   9.000"
  assert t.pdb_str.count(old) == 1
  text = t.pdb_str.replace(old, "  12.380  12.690   8.880") + "END\n"
  assert_carried(text, 9, 10, 1.87, 1.45, edit_of(
    "chain A and resseq 2 and name OG", "chain A and resseq 3 and name N",
    "1.45"), 30)

def test_c_and_o_at_the_limit():
  """ALA CB 1.920 A from the OG of a SER made of the CYS (CB-OG 1.43 A),
  the bond of ideal length 1.43 A: carried"""
  lines = b8.moved(b.cys, 1.92 - 1.565, -.619, -.483).splitlines(True)
  side = b8.moved("".join(lines[:5]), -.228, .191, -.237) + "".join(lines[5:])
  side = side.replace("CYS", "SER").replace(" SG ", " OG ").replace(" S\n",
    " O\n")
  assert side.count(" OG ") == 1 and "CYS" not in side, side
  text = b.cryst1 + b.ala + side + "END\n"
  assert_carried(text, b.i_cb, b.i_sg, 1.92, 1.43, edit_of(
    "chain A and name CB", "chain B and name OG", "1.43"), 25)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_o_and_n_at_the_limit()
    test_c_and_o_at_the_limit()
    print("OK")
