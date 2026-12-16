"""pdb_interpretation at a microheterogeneity site with an atom shared by its
residues.

1ejg residue 22 is Pro in conformer A and Ser in B and C, with one N without
altloc, labelled PRO. That N belongs to every conformer: the Ser of B and C
gets the Ser dictionary's N-CA bond and the angles at the N, both with the
site in two residue groups (as read from a PDB file) and in one (mmCIF).
The angle CA(21)-C(21)-N(22), whose atoms have no altloc, is defined by the
peptide link to Pro in A and to Ser in B and C; the definition of A holds,
also with strict conflict handling.
"""
from __future__ import absolute_import, division, print_function
import iotbx.pdb
import mmtbx.model
from libtbx.utils import null_out
from mmtbx.regression.tst_reduce2_pass_environment import m_1ejg_22

def restraints(merge):
  inp = iotbx.pdb.input(source_info=None, lines=m_1ejg_22.splitlines())
  h = inp.construct_hierarchy()
  if merge:
    for chain in h.chains():
      primary = None
      for rg in chain.residue_groups():
        if primary is not None and primary.resid() == rg.resid():
          chain.merge_residue_groups(primary=primary, secondary=rg)
        else:
          primary = rg
    h.atoms().reset_serial()
  model = mmtbx.model.manager(model_input=None, pdb_hierarchy=h,
    crystal_symmetry=inp.crystal_symmetry(), log=null_out())
  model.process(make_restraints=True)
  grm = model.get_restraints_manager().geometry
  atoms = model.get_atoms()
  label = lambda i: (atoms[i].parent().parent().resseq.strip(),
    atoms[i].parent().altloc, atoms[i].name.strip())
  bonds = {}
  simple, asu = grm.get_all_bond_proxies(sites_cart=model.get_sites_cart())
  for p in simple:
    bonds[frozenset(label(i) for i in p.i_seqs)] = p.distance_ideal
  angles = {}
  for p in grm.angle_proxies:
    i, j, k = [label(x) for x in p.i_seqs]
    angles[(frozenset([i, k]), j)] = p.angle_ideal
  return bonds, angles

def exercise(merge):
  bonds, angles = restraints(merge)
  n, c_prev = ("22", "", "N"), ("21", "", "C")
  for altloc in ("B", "C"):
    ca, c, cb = [("22", altloc, x) for x in ("CA", "C", "CB")]
    # the Ser dictionary's N-CA (1.458 A)
    d = bonds.get(frozenset([n, ca]))
    assert d is not None, (merge, altloc, "no N-CA bond")
    assert abs(d - 1.458) < 0.01, (merge, altloc, d)
    for ends, centre in (((c_prev, ca), n), ((n, c), ca), ((n, cb), ca)):
      assert (frozenset(ends), centre) in angles, (merge, altloc, ends, centre)

def exercise_strict():
  """strict conflict handling (as in mmtbx.mp_geo): CA(21)-C(21)-N(22) is
  the Pro link's (PTRANS 116.9 degrees), not the Ser link's (TRANS 116.2)"""
  from mmtbx.monomer_library import server, pdb_interpretation
  processed = pdb_interpretation.process(mon_lib_srv=server.server(),
    ener_lib=server.ener_lib(), strict_conflict_handling=True,
    pdb_inp=iotbx.pdb.input(source_info=None, lines=m_1ejg_22.splitlines()),
    log=null_out())
  atoms = processed.all_chain_proxies.pdb_atoms
  label = lambda i: (atoms[i].parent().parent().resseq.strip(),
    atoms[i].name.strip())
  grm = processed.geometry_restraints_manager()
  ideal = [p.angle_ideal for p in grm.angle_proxies
    if [label(i) for i in p.i_seqs] in (
      [("21", "CA"), ("21", "C"), ("22", "N")],
      [("22", "N"), ("21", "C"), ("21", "CA")])]
  assert len(ideal) == 1, ideal
  assert abs(ideal[0] - 116.9) < 0.01, ideal

def run():
  exercise(merge=False)
  exercise(merge=True)
  exercise_strict()
  print("OK")

if (__name__ == "__main__"):
  run()
