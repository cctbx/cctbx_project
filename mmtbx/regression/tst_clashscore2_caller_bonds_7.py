import iotbx.phil
import mmtbx.model
from cctbx import geometry_restraints
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_caller_bonds_5 as b5
from mmtbx.regression import tst_clashscore2_caller_bonds_6 as b6
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
A bond that the caller added to the restraints as an edit can hold a
covalent bond or a hydrogen bond. With mmtbx.hydrogens.USE_OLD_REDUCE =
False it is given to the model that probe2 runs on only when its two
atoms are close enough for a covalent bond: no farther apart than the sum
of their covalent radii and clashscore2.BOND_TOLERANCE. A metal and its
ligand atom at coordination distance are that close. An element that the
table of radii does not have is no end of such a bond. The ideal length
of the edit, and the limit itself: ..._8.py. The bond at 1.75 A:
tst_clashscore2_caller_bonds.py. The restraints that are never given:
tst_clashscore2_caller_bonds_5.py and ..._6.py.
'''

edit = """\
geometry_restraints.edits {
  bond {
    action = *add
    atom_selection_1 = chain A and resseq 2 and name OG
    atom_selection_2 = chain A and resseq 3 and name N
    distance_ideal = 2.9
    sigma = 0.1
  }
}
"""

# 2.3 A from CYS SG; the interpretation does not link the two
iron = ("HETATM   12 FE    FE C   1      15.887  12.897  11.041  1.00 10.00"
  "          FE\n")
i_sg, i_fe = 5, 6

def test_edit_too_long_for_a_bond():
  """SER OG and ALA N, 2.48 A apart, with a bond of ideal length 2.9 A
  added in place, and with the same as a geometry edit of the caller's
  interpretation: the clash is counted, as without it"""
  expected = b5.by_both(b6.peptide(), "no restraint")
  b5.assert_as(expected, expected, 1, "no restraint")
  model = b6.peptide()
  model.get_restraints_manager().geometry.add_new_bond_restraints_in_place(
    proxies=[geometry_restraints.bond_simple_proxy(i_seqs=(b6.i_og, b6.i_n),
      distance_ideal=2.9, weight=100.)],
    sites_cart=model.get_sites_cart())
  assert b5.n_of_origin(model, "covalent geometry") == 15
  b5.assert_as(b5.by_both(model, "in place"), expected, 1, "in place")
  model = t.model_from_str(t.pdb_str + "END\n", process=False)
  model.set_stop_for_unknowns(False)
  model.process(make_restraints=True, pdb_interpretation_params=
    mmtbx.model.manager.get_default_pdb_interpretation_scope().fetch(
      iotbx.phil.parse(edit)).extract())
  assert b5.n_of_origin(model, "edits") == 1
  b5.assert_as(b5.by_both(model, "edit"), expected, 1, "edit")

def test_metal_and_ligand_atom():
  """FE 2.3 A from CYS SG with a bond that the caller added in place: the
  bond is among those that go by distance, and a model that lacks it gets
  it. probe2 counts no clash at a metal, with the bond or without: the
  score does not show it"""
  text = b.cryst1 + b.cys + iron + "END\n"
  model = t.model_from_str(text)
  atoms = model.get_hierarchy().atoms()
  assert (atoms[i_sg].name, atoms[i_fe].name) == (" SG ", "FE  ")
  assert approx_equal(atoms[i_sg].distance(atoms[i_fe]), 2.3, eps=1.e-2,
    out=None)
  assert b.bonds_of(model) == (5, 0), b.bonds_of(model)
  model.get_restraints_manager().geometry.add_new_bond_restraints_in_place(
    proxies=[geometry_restraints.bond_simple_proxy(i_seqs=(i_sg, i_fe),
      distance_ideal=2.3, weight=100.)],
    sites_cart=model.get_sites_cart())
  assert b.bonds_of(model) == (6, 0), b.bonds_of(model)
  wanted = clashscore2._bonds_by_labels(model)[""]
  pair = tuple(sorted([clashscore2._atom_key_with_segid(atoms[i])
    for i in (i_sg, i_fe)]))
  # the ideal length of the caller's bond goes with the pair
  assert approx_equal(wanted[pair], 2.3, eps=1.e-6, out=None), wanted
  assert len(wanted) == 6, wanted
  copy = t.model_from_str(text)
  assert clashscore2._add_bonds(copy, wanted) is copy
  assert b.bonds_of(copy) == (6, 0), b.bonds_of(copy)
  # 2.9 A: farther than the covalent radii of Fe and S and the tolerance
  far = text.replace("15.887  12.897  11.041", "15.541  13.243  11.387")
  assert far != text
  copy = t.model_from_str(far)
  atoms = copy.get_hierarchy().atoms()
  assert approx_equal(atoms[i_sg].distance(atoms[i_fe]), 2.9, eps=1.e-2,
    out=None)
  assert 2.9 > sum([clashscore2._covalent_radius(atoms[i])
    for i in (i_sg, i_fe)]) + clashscore2.BOND_TOLERANCE > 2.3
  clashscore2._add_bonds(copy, wanted)
  assert b.bonds_of(copy) == (5, 0), b.bonds_of(copy)
  with t.flag_off():
    result = clashscore2.clashscore2_of_model(model)
  assert [c for c in t.clash_list(result) if "FE" in c[0] + c[1]] == []

def test_element_without_a_radius():
  """Cf and Bk are not in the table of covalent radii (they are not read
  as carbon and boron); a bond that goes by distance from C to Cf at 1.8 A
  is not carried"""
  import iotbx.pdb.hierarchy
  def radius(element):
    atom = iotbx.pdb.hierarchy.atom()
    atom.element = element
    return clashscore2._covalent_radius(atom)
  assert radius("Cf") is None and radius("Bk") is None, (radius("Cf"),
    radius("Bk"))
  assert radius("Q") is None and radius("") is None
  for element, expected in (("C", 0.76), ("S", 1.05), ("H", 0.31),
      ("D", 0.31), ("Fe", 1.32), ("FE", 1.32), ("Zn", 1.22)):
    assert approx_equal(radius(element), expected, eps=1.e-6, out=None), (
      element, radius(element))
  for element, n_bonds in (("S", 10), ("Cf", 9)):
    copy = t.model_from_str(b.ala_cys)
    atoms = copy.get_hierarchy().atoms()
    atoms[b.i_sg].element = element
    sites = copy.get_sites_cart().deep_copy()
    x, y, z = sites[b.i_cb]
    sites[b.i_sg] = (x + 1.8, y, z)
    copy.set_sites_cart(sites)
    pair = tuple(sorted([clashscore2._atom_key_with_segid(atoms[i])
      for i in (b.i_cb, b.i_sg)]))
    assert b.bonds_of(copy) == (9, 0), b.bonds_of(copy)
    clashscore2._add_bonds(copy, {pair: 1.81})
    assert b.bonds_of(copy) == (n_bonds, 0), (element, b.bonds_of(copy))

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_edit_too_long_for_a_bond()
    test_metal_and_ligand_atom()
    test_element_without_a_radius()
    print("OK")
