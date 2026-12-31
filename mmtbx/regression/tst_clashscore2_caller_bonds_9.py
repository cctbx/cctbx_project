from libtbx.test_utils import approx_equal
from mmtbx.monomer_library import bondlength_defaults
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_caller_bonds_5 as b5
from mmtbx.regression import tst_clashscore2_caller_bonds_8 as b8
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
The limit for a bond of the caller that goes by distance, with
mmtbx.hydrogens.USE_OLD_REDUCE = False, is the sum of the two covalent
radii as the table prints them and clashscore2.BOND_TOLERANCE: for C and
S 0.76 + 1.05 + 0.5 = 2.31 A. A length that equals the limit is within
it, although the radii are kept in single precision. Here the ideal
length of a bond added in place, and a default bond length of the monomer
library that equals the limit (N and Mo). The ideal length of a geometry
edit: tst_clashscore2_caller_bonds_10.py. The measured distance:
tst_clashscore2_caller_bonds_8.py.
'''

# ideal length of the caller's bond CB-SG : clashes at the bond
ideals = ((1.810, 0), (2.309, 0), (2.310, 0), (2.311, 7), (2.900, 7))

def assert_clashes(model, n_clashes, label):
  """the clashes of ALA and CYS, in 25 atoms: through the statistics and
  the entry for the three lengths at the limit, through the entry alone
  for the two far from it (for the time)"""
  if 2.3 < label[1] < 2.32:
    result = b5.by_both(model, label)
  else:
    with t.flag_off() as spy:
      result = clashscore2.clashscore2_of_model(model)
    assert spy.calls == [], (label, spy.calls)
  assert len(b.at_the_bond(result)) == len(t.clash_list(result)) == \
    n_clashes, (label, t.clash_list(result))
  assert approx_equal(result.get_clashscore(), n_clashes * 1000. / 25,
    eps=1.e-6, out=None), (label, result.get_clashscore())

def test_ideal_length_at_the_limit():
  """ALA CB and CYS SG 1.75 A apart, with a bond added in place whose
  ideal length alone changes: carried up to 2.310 A, the limit, and not
  at 2.311 A"""
  for ideal, n_clashes in ideals:
    model = t.model_from_str(b.ala_cys)
    b5.add_proxy(model, b.i_cb, b.i_sg, "covalent geometry",
      distance_ideal=ideal)
    assert b.bonds_of(model) == (10, 0), b.bonds_of(model)
    assert_clashes(model, n_clashes, ("in place", ideal))

# 2.40 A from GLY N
molybdenum = ("HETATM   16 MO    MO C   1       5.600   8.000   8.000  1.00"
  " 10.00          MO\n")
edit = """\
geometry_restraints.edits {
  bond {
    action = *add
    atom_selection_1 = chain A and resseq 1 and name N
    atom_selection_2 = chain C and name MO
    distance_ideal = %s
    sigma = 0.1
  }
}
"""

def test_library_length_at_the_limit():
  """Mo 2.40 A from GLY N, with a geometry edit of the length that the
  monomer library gives for N and Mo, 2.75 A, which is the limit (0.71 +
  1.54 + 0.5): a model that lacks the bond gets it. probe2 counts no
  clash at a metal: the score does not show it"""
  ideal = bondlength_defaults.get_default_bondlength("N", "Mo")
  assert ideal == 2.75, ideal
  text = t.pdb_str + molybdenum + "END\n"
  model = b8.with_edit(text, edit % ideal)
  atoms = model.get_hierarchy().atoms()
  i_n, i_mo = 0, atoms.size() - 1
  assert (atoms[i_n].name, atoms[i_mo].element.strip()) == (" N  ", "MO")
  assert approx_equal(atoms[i_n].distance(atoms[i_mo]), 2.4, eps=1.e-6,
    out=None)
  assert approx_equal([clashscore2._covalent_radius(atoms[i])
    for i in (i_n, i_mo)], [0.71, 1.54], eps=1.e-6, out=None)
  wanted = clashscore2._bonds_by_labels(model)[""]
  pair = tuple(sorted([clashscore2._atom_key_with_segid(atoms[i])
    for i in (i_n, i_mo)]))
  assert wanted[pair] == 2.75, wanted[pair]
  copy = t.model_from_str(text)
  assert b.bonds_of(copy) == (14, 0), b.bonds_of(copy)
  clashscore2._add_bonds(copy, wanted)
  assert b.bonds_of(copy) == (15, 0), b.bonds_of(copy)
  # 0.01 A longer: outside
  copy = t.model_from_str(text)
  clashscore2._add_bonds(copy, {pair: 2.76})
  assert b.bonds_of(copy) == (14, 0), b.bonds_of(copy)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_ideal_length_at_the_limit()
    test_library_length_at_the_limit()
    print("OK")
