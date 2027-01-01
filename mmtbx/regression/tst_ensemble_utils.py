import os
from io import StringIO

import iotbx.pdb
import libtbx.load_env
from libtbx.test_utils import approx_equal
from libtbx.utils import format_cpu_times
from mmtbx.refinement.ensemble_refinement import ensemble_utils

def exercise_rmsf_per_residue():
  """
  RMSF of backbone and side chain apart: of three models, the third has the
  side chain of residue 2A moved by 3 A and the backbone of residue 5 by 1 A.
  """
  pdb_file = libtbx.env.under_dist("mmtbx", "regression/pdbs/1yjp_h.pdb",
    test=os.path.isfile)
  table_file = "tst_ensemble_utils_rmsf.txt"
  hierarchies = []
  for i in range(3):
    hierarchy = iotbx.pdb.input(file_name=pdb_file).construct_hierarchy()
    # residue 3 becomes 2A: another ASN, told apart from ASN 2
    for rg in hierarchy.residue_groups():
      if rg.resseq_as_int() == 3:
        rg.resseq, rg.icode = '   2', 'A'
    hierarchies.append(hierarchy)
  cache = hierarchies[2].atom_selection_cache()
  backbone = "(name N or name CA or name C or name O)"
  for selection, shift in (("resid 2A and not %s" % backbone, 3.),
                           ("resid 5 and %s" % backbone, 1.)):
    for atom in hierarchies[2].select(cache.selection(selection)).atoms():
      atom.xyz = (atom.xyz[0] + shift, atom.xyz[1], atom.xyz[2])
  manager = ensemble_utils.manager(None)
  log = StringIO()
  manager.ensemble_rmsf_stats(hierarchies, verbose=True, out=log)
  # the log has residues 2 and 2A apart, as the table
  assert "('A', '   2 ', 'ASN') 0.00" in log.getvalue(), log.getvalue()
  assert "('A', '   2A', 'ASN') 0.87" in log.getvalue(), log.getvalue()
  rows = manager.rmsf_per_residue()
  # no waters
  assert [r.resid.strip() for r in rows] == ['1', '2', '2A', '4', '5', '6', '7']
  assert [r.resname for r in rows] == [
    'GLY', 'ASN', 'ASN', 'GLN', 'GLN', 'ASN', 'TYR']
  assert rows[0].side_chain is None  # GLY
  for r in rows:
    moved = {'2A': (0, 3**0.5), '5': (3**-0.5, 0)}.get(r.resid.strip(), (0, 0))
    assert approx_equal(r.backbone, moved[0]), r.resid
    if r.side_chain is not None:
      assert approx_equal(r.side_chain, moved[1]), r.resid
  # hydrogens do not count, also when they are kept in the models
  for atom in hierarchies[2].atoms():
    if atom.element_is_hydrogen():
      atom.xyz = (atom.xyz[0], atom.xyz[1] + 3, atom.xyz[2])
  with_h = ensemble_utils.manager(None).ensemble_rmsf_stats(
    hierarchies, ignore_hd=False).rmsf_per_residue()
  assert approx_equal([r.all_atoms for r in with_h],
                      [r.all_atoms for r in rows])
  # a blank chain id is shown, so that the lines can be split
  for hierarchy in hierarchies:
    for chain in hierarchy.chains(): chain.id = ' '
  ensemble_utils.manager(None).ensemble_rmsf_stats(
    hierarchies).write_rmsf_per_residue(table_file)
  with open(table_file) as f:
    line = f.readlines()[2]
  assert line.split() == ['-', '1', 'GLY', '0.00', '0.00', '-'], line
  # OXT is backbone: a C-terminal GLY has no side chain
  for hierarchy in hierarchies:
    for atom in hierarchy.atoms():
      ag = atom.parent()
      if ag.resname == 'TYR' and atom.name.strip() not in (
          'N', 'CA', 'C', 'O', 'OXT'):
        ag.remove_atom(atom)
  last = ensemble_utils.manager(None).ensemble_rmsf_stats(
    hierarchies).rmsf_per_residue()[-1]
  assert (last.resname, last.side_chain) == ('TYR', None), last.side_chain
  # not an amino acid: no backbone or side chain, whatever the atom names
  for hierarchy in hierarchies:
    for ag in hierarchy.atom_groups():
      if ag.resname == 'TYR': ag.resname = 'LIG'
  last = ensemble_utils.manager(None).ensemble_rmsf_stats(
    hierarchies).rmsf_per_residue()[-1]
  assert (last.resname, last.backbone, last.side_chain) == (
    'LIG', None, None), last.backbone
  assert approx_equal(last.all_atoms, 0)
  # ASN: 4 backbone and 4 side-chain atoms
  assert approx_equal(rows[2].all_atoms, 3**0.5 / 2)
  manager.write_rmsf_per_residue(table_file)
  with open(table_file) as f:
    lines = [l.split() for l in f if not l.startswith('#')]
  assert lines[0] == ['A', '1', 'GLY', '0.00', '0.00', '-'], lines[0]
  assert lines[2] == ['A', '2A', 'ASN', '0.87', '0.00', '1.73'], lines[2]
  assert lines[4] == ['A', '5', 'GLN', '0.26', '0.58', '0.00'], lines[4]
  assert len(lines) == 7

if __name__ == "__main__":
  exercise_rmsf_per_residue()
  print(format_cpu_times())
  print("OK")
