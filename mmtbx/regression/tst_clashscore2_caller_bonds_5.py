from cctbx import geometry_restraints
from cctbx.geometry_restraints.linking_class import linking_class
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
A restraint of the caller's model that is kept with the bonds and is no
covalent bond is not given to the model that probe2 runs on, with
mmtbx.hydrogens.USE_OLD_REDUCE = False: the clash of its two atoms is
counted as without the restraint. Here the restraints of water: the
solvent network and the water coordination of ordered solvent. Hydrogen
bonds: tst_clashscore2_caller_bonds_6.py. The bonds that are carried:
tst_clashscore2_caller_bonds.py.
'''

# 2.1 A from GLY N
water = ("HETATM   16  O   HOH W   4       5.900   8.300   8.200  1.00 20.00"
  "           O\n")

def n_of_origin(model, origin):
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  origin_id = linking_class().get_origin_id(origin)
  return len([p for p in simple if p.origin_id == origin_id])

def add_proxy(model, i, j, origin, distance_ideal=2.9):
  """a bond-like restraint of the origin, as the secondary structure and
  the reference model add theirs"""
  model.get_restraints_manager().geometry.add_new_hbond_restraints_in_place(
    proxies=[geometry_restraints.bond_simple_proxy(i_seqs=(i, j),
      distance_ideal=distance_ideal, weight=100.,
      origin_id=linking_class().get_origin_id(origin))],
    sites_cart=model.get_sites_cart())

def by_both(model, label):
  """through the model statistics and through the entry: the same score
  and clashes; the model is not changed. The result of the entry"""
  before = t.atoms_of(model)
  n_bonds = b.bonds_of(model)
  with t.flag_off() as spy:
    clash = b.clash_of(model)
    result = clashscore2.clashscore2_of_model(model)
  assert spy.calls == [], (label, spy.calls)
  assert t.clash_list(clash.clashes) == t.clash_list(result), label
  assert approx_equal(clash.score, result.get_clashscore(), eps=1.e-6,
    out=None), label
  t.assert_unchanged(model, before, label)
  assert b.bonds_of(model) == n_bonds, label
  return result

def assert_as(result, expected, n_clashes, label):
  assert t.clash_list(result) == t.clash_list(expected), (label,
    t.clash_list(result))
  assert len(t.clash_list(result)) == n_clashes, (label, t.clash_list(result))
  assert result.probe_clashscore_manager.n_atoms == 30, label
  assert approx_equal(result.get_clashscore(), n_clashes * 1000. / 30,
    eps=1.e-6, out=None), (label, result.get_clashscore())

def test_restraints_of_water():
  """the peptide and a water 2.1 A from GLY N: two clashes, N-O among
  them, also with the water restrained to its neighbours and with the
  coordination restraints of ordered solvent"""
  from mmtbx.solvent import ordered_solvent
  text = t.pdb_str + water + "END\n"
  expected = by_both(t.model_from_str(text), "no restraint")
  assert len([c for c in t.clash_list(expected) if "HOH" in c[0] + c[1]
    and " N  " in c[0] + c[1]]) == 1, t.clash_list(expected)
  assert_as(expected, expected, 2, "no restraint")
  for origin in ("solvent network", "water coordination"):
    model = t.model_from_str(text)
    if origin == "solvent network":
      model.restrain_selection_to_self_or_neighbors(selection_string="water")
    else:
      params = ordered_solvent.master_params().extract()
      params.coordination_restraints.enabled = True
      assert ordered_solvent.update_coordination_restraints(model, params) == 1
    assert n_of_origin(model, origin) == 1, (origin, n_of_origin(model, origin))
    assert_as(by_both(model, origin), expected, 2, origin)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_restraints_of_water()
    print("OK")
