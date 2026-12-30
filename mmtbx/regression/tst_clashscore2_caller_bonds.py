import libtbx.load_env
from cctbx import geometry_restraints
from libtbx.test_utils import approx_equal
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False the model statistics score a
copy of the atoms, which is interpreted again. A bond that only the
restraints of the caller's model have (added in place here; a link and a
modification from a restraint file: tst_clashscore2_caller_bonds_2.py) is
given to the model that probe2 runs on, so the atoms around it, H included,
are no clashes, as around any bond. The bonds are matched by MODEL and by
the labels with altloc and segid. A bond to a symmetry mate, and a model
without restraints: tst_clashscore2_caller_bonds_2.py. The restraints
that are not given: ..._5.py and ..._6.py; an edit goes by the distance
of its atoms: ..._7.py.
'''

# ALA CB and CYS SG are 1.75 A apart; the two residues are not linked
ala = """\
ATOM      1  N   ALA A   1      13.700  11.700   8.000  1.00 10.00           N
ATOM      2  CA  ALA A   1      15.150  11.700   8.000  1.00 10.00           C
ATOM      3  C   ALA A   1      15.700  13.100   8.000  1.00 10.00           C
ATOM      4  O   ALA A   1      15.000  14.100   8.000  1.00 10.00           O
ATOM      5  CB  ALA A   1      15.650  10.950   9.230  1.00 10.00           C
TER
"""
cys = """\
ATOM      6  N   CYS B   1      19.520  12.890  11.340  1.00 10.00           N
ATOM      7  CA  CYS B   1      19.520  11.430  11.340  1.00 10.00           C
ATOM      8  C   CYS B   1      20.280  10.670  12.410  1.00 10.00           C
ATOM      9  O   CYS B   1      20.280   9.440  12.410  1.00 10.00           O
ATOM     10  CB  CYS B   1      18.300  10.660  10.840  1.00 10.00           C
ATOM     11  SG  CYS B   1      17.215  11.569   9.713  1.00 10.00           S
TER
"""
cryst1 = "CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1\n"
ala_cys = cryst1 + ala + cys + "END\n"
i_cb, i_sg = 4, 10

def add_bond(model, i, j):
  """a bond that only these restraints have"""
  atoms = model.get_hierarchy().atoms()
  assert (atoms[i].name, atoms[j].name) == (" CB ", " SG ")
  geometry = model.get_restraints_manager().geometry
  geometry.add_new_bond_restraints_in_place(
    proxies=[geometry_restraints.bond_simple_proxy(i_seqs=(i, j),
      distance_ideal=1.81, weight=2500)],
    sites_cart=model.get_sites_cart())

def bonds_of(model):
  """the bonds inside the model and those to symmetry mates"""
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  return len(simple), len(asu)

def at_the_bond(result):
  """the clashes between the two residues"""
  return [c for c in t.clash_list(result) if "ALA" in c[0] and "CYS" in c[1]]

def clash_of(model, **kwds):
  return model.geometry_statistics(fast_clash=False,
    condensed_probe=False, **kwds).clash()

def test_bond_added_in_place():
  """ALA CB and CYS SG 1.75 A apart: clashes without a bond, none with the
  bond that the caller added to the restraints; the score with the flag on.
  The model and its restraints stay as they were"""
  model = t.model_from_str(ala_cys)
  assert bonds_of(model) == (9, 0), bonds_of(model)
  with t.flag_off() as spy:
    clash = clash_of(model)
  assert spy.calls == [], spy.calls
  # 12 atoms of ALA and 13 of CYS with the H of reduce2
  assert clash.clashes.probe_clashscore_manager.n_atoms == 25
  assert len(at_the_bond(clash.clashes)) == 7, t.clash_list(clash.clashes)
  assert approx_equal(clash.score, 7000. / 25, eps=1.e-6, out=None)
  model = t.model_from_str(ala_cys)
  add_bond(model, i_cb, i_sg)
  assert bonds_of(model) == (10, 0), bonds_of(model)
  before = t.atoms_of(model)
  with t.flag_off() as spy:
    clash = clash_of(model)
    entry = clashscore2.clashscore2_of_model(model)
    fast = clashscore2.clashscore2_of_model(model, fast=True,
      condensed_probe=True)
  assert spy.calls == [], spy.calls
  for label, result in (("statistics", clash.clashes), ("entry", entry)):
    assert t.clash_list(result) == [], (label, t.clash_list(result))
    assert result.get_clashscore() == 0, (label, result.get_clashscore())
    assert (result.hydrogens_left_out, result.unknown_element_left_out,
      result.residues_without_restraints) == ({}, {}, {}), label
  assert clash.score == 0, clash.score
  assert fast.get_clashscore() == 0, fast.get_clashscore()
  t.assert_unchanged(model, before, "bond added")
  assert bonds_of(model) == (10, 0), bonds_of(model)
  if libtbx.env.has_module("reduce") and libtbx.env.has_module("probe"):
    assert hydrogens.use_old_reduce()
    assert clash_of(model).score == 0
  else:
    print("Skipping the flag on: needs the reduce and probe modules")

def test_by_model():
  """two MODELs, the bond in the restraints of the first only: no clash at
  the bond in the first, those of before in the second"""
  two = cryst1 + "MODEL        1\n" + ala + cys + "ENDMDL\n" + \
    "MODEL        2\n" + ala + cys + "ENDMDL\nEND\n"
  model = t.model_from_str(two)
  add_bond(model, i_cb, i_sg)
  assert bonds_of(model) == (19, 0), bonds_of(model)
  with t.flag_off():
    result = clashscore2.clashscore2_of_model(model)
  ids = [m.id for m in model.get_hierarchy().models()]
  assert sorted(result.list_dict) == sorted(ids), result.list_dict.keys()
  assert result.list_dict[ids[0]] == [], result.list_dict[ids[0]]
  assert len(result.list_dict[ids[1]]) == 7, result.list_dict[ids[1]]
  assert result.clash_dict[ids[0]] == 0
  assert approx_equal(result.clash_dict[ids[1]], 7000. / 25, eps=1.e-6,
    out=None)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_bond_added_in_place()
    test_by_model()
    print("OK")
