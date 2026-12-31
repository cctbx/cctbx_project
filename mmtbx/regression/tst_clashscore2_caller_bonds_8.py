import iotbx.phil
import mmtbx.model
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_caller_bonds_5 as b5
from mmtbx.regression import tst_clashscore2_caller_bonds_7 as b7
from mmtbx.regression import tst_clashscore2_model_entry as t

'''
The two tests that an edit of the caller passes before it is given to the
model that probe2 runs on, with mmtbx.hydrogens.USE_OLD_REDUCE = False:
the distance of its two atoms and the ideal length of the caller's
restraint are both no more than the sum of the covalent radii and
clashscore2.BOND_TOLERANCE. So a restraint of 2.9 A on two atoms that are
much too close does not hide their clash, and a geometry edit of bonding
length is carried up to that distance and not beyond. The edit between
atoms 2.48 A apart, the metal: tst_clashscore2_caller_bonds_7.py. An
ideal length at the limit: ..._9.py and ..._10.py.
'''

# SER OG 1.84 A from ALA N
close = t.pdb_str.replace("  11.800  12.950   9.000",
  "  12.290  12.628   8.742") + "END\n"

def with_edit(text, edit):
  """the model, interpreted with the geometry edit"""
  model = t.model_from_str(text, process=False)
  model.set_stop_for_unknowns(False)
  scope, unused = mmtbx.model.manager.get_default_pdb_interpretation_scope(
    ).fetch(iotbx.phil.parse(edit), track_unused_definitions=True)
  assert not unused, unused
  model.process(make_restraints=True,
    pdb_interpretation_params=scope.extract())
  assert b5.n_of_origin(model, "edits") == 1
  return model

def og_n(result):
  """the overlaps of the clashes SER OG to ALA N"""
  return [c[2] for c in t.clash_list(result)
    if (c[0][-4:], c[1][-4:]) == (" OG ", " N  ")]

def assert_as_control(result, control, label):
  """the clashes and the score of the control without a restraint, the
  clash OG to N among them. No fixed number of clashes: reduce2 can turn
  the hydroxyl H of the SER another way on another machine, and then HG
  and the H of ALA are a second clash"""
  assert t.clash_list(result) == t.clash_list(control), (label,
    t.clash_list(result))
  assert len(og_n(result)) == 1, (label, t.clash_list(result))
  assert result.probe_clashscore_manager.n_atoms == 30, label
  assert approx_equal(result.get_clashscore(), control.get_clashscore(),
    eps=1.e-6, out=None), (label, result.get_clashscore())

def test_ideal_length_too_long_for_a_bond():
  """SER OG 1.84 A from ALA N, within bonding distance, with a restraint
  of ideal length 2.9 A on the two, added in place and as a geometry
  edit: the clash of -0.964 A is counted, as without the restraint"""
  assert close.count("12.290") == 1
  model = t.model_from_str(close)
  atoms = model.get_hierarchy().atoms()
  assert approx_equal(atoms[9].distance(atoms[10]), 1.844, eps=1.e-3,
    out=None)
  control = b5.by_both(model, "no restraint")
  assert_as_control(control, control, "no restraint")
  assert abs(og_n(control)[0] + 0.964) < 0.0025, t.clash_list(control)
  model = t.model_from_str(close)
  b5.add_proxy(model, 9, 10, "covalent geometry")
  assert b5.n_of_origin(model, "covalent geometry") == 15
  assert_as_control(b5.by_both(model, "in place"), control, "in place")
  assert_as_control(b5.by_both(with_edit(close, b7.edit), "edit"), control,
    "edit")

def moved(block, dx, dy, dz):
  return "".join([l[:30] + "".join(["%8.3f" % (float(l[30 + 8 * i:38 + 8 * i])
    + d) for i, d in enumerate((dx, dy, dz))]) + l[54:] + "\n"
    if l.startswith("ATOM") else l + "\n" for l in block.splitlines()])

def test_edit_up_to_the_limit():
  """a geometry edit of ideal length 1.81 A on ALA CB and CYS SG, the CYS
  moved so that the two are 2.309 A, 2.310 A and 2.311 A apart: carried,
  no clash, up to 2.310 A, and not carried, two clashes at SG, beyond. The
  limit is 0.76 + 1.05 + 0.5 A"""
  edit = b7.edit
  for old, new in (("chain A and resseq 2 and name OG", "chain A and name CB"),
      ("chain A and resseq 3 and name N", "chain B and name SG"),
      ("2.9", "1.81")):
    assert edit.count(old) == 1
    edit = edit.replace(old, new)
  for distance, n_clashes in ((2.309, 0), (2.310, 0), (2.311, 2)):
    model = with_edit(b.cryst1 + b.ala + moved(b.cys, distance - 1.565,
      -.619, -.483) + "END\n", edit)
    atoms = model.get_hierarchy().atoms()
    assert approx_equal(atoms[b.i_cb].distance(atoms[b.i_sg]), distance,
      eps=5.e-4, out=None), atoms[b.i_cb].distance(atoms[b.i_sg])
    with t.flag_off():
      result = b.clash_of(model).clashes
    found = t.clash_list(result)
    assert len(found) == n_clashes, (distance, found)
    assert approx_equal(result.get_clashscore(), n_clashes * 1000. / 25,
      eps=1.e-6, out=None), (distance, result.get_clashscore())
    if n_clashes:
      assert sorted([(c[0][-4:].strip(), c[1][-4:].strip()) for c in found]
        ) == [("CB", "SG"), ("HB2", "SG")], found

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_ideal_length_too_long_for_a_bond()
    test_edit_up_to_the_limit()
    print("OK")
