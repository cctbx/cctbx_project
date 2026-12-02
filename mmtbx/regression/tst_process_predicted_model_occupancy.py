"""
process_predicted_model with mark_atoms_to_keep_with_occ_one: each domain
model is the complete model with occupancy 1 on the atoms of that domain and
0 elsewhere, also when confidence filtering is off and when the keep-all
fallback keeps every residue, with domains from compact regions or from a PAE
matrix.
"""
import io
import os

import iotbx.phil
import libtbx.load_env
from iotbx.data_manager import DataManager
from mmtbx.domains_from_pae import parse_pae_file
from mmtbx.process_predicted_model import process_predicted_model, \
  master_phil_str

data_dir = libtbx.env.under_dist(
  module_name="mmtbx",
  path=os.path.join("regression", "pdbs"),
  test=os.path.isdir)
model_file = os.path.join(data_dir, 'fibronectin_af_ca_1358_1537.pdb')
pae_model_file = os.path.join(data_dir, 'pae_model.pdb')
pae_file = os.path.join(os.path.dirname(data_dir), 'pae.json')

def get_params(**kw):
  params = iotbx.phil.parse(master_phil_str).extract()
  p = params.process_predicted_model
  p.minimum_domain_length = 10
  p.minimum_sequential_residues = 5
  p.pae_power = 1
  p.pae_cutoff = 5
  p.pae_graph_resolution = 0.5
  p.maximum_fraction_close = 0.5
  p.b_value_field_is = 'plddt'
  p.split_model_by_compact_regions = True
  p.maximum_domains = 3
  for k, v in kw.items():
    setattr(p, k, v)
  return params

def atom_keys(hierarchy):
  """Atom identities without the chain ID (domains get new chain IDs)."""
  return [(a.parent().parent().resseq, a.parent().parent().icode,
    a.parent().altloc, a.parent().resname, a.name) for a in hierarchy.atoms()]

def check_marking(label, file_name = model_file, pae_matrix = None, **kw):
  """Each domain model is the complete input model, with occupancy 1 on
  exactly the atoms of its own domain (its chain in info.model) and 0
  elsewhere."""
  m = DataManager().get_model(file_name)
  input_keys = atom_keys(m.get_hierarchy())
  input_xyz = m.get_hierarchy().atoms().extract_xyz()
  info = process_predicted_model(m.deep_copy(), get_params(**kw),
    pae_matrix = pae_matrix, mark_atoms_to_keep_with_occ_one = True,
    log = io.StringIO())
  assert len(info.model_list) >= 2, "%s: %s domains" % (
    label, len(info.model_list))
  assert len(info.model_list) == len(info.chainid_list), \
    "%s: %s domain models, %s chain IDs" % (
    label, len(info.model_list), len(info.chainid_list))
  for chainid, domain_model in zip(info.chainid_list, info.model_list):
    h = domain_model.get_hierarchy()
    assert atom_keys(h) == input_keys, \
      "%s: domain %s copy is not the complete input model" % (label, chainid)
    assert h.atoms().extract_xyz().max_distance(input_xyz) < 1.e-3, \
      "%s: domain %s copy has moved atoms" % (label, chainid)
    domain = set(atom_keys(info.model.apply_selection_string(
      "chain %s" % chainid).get_hierarchy()))
    occ = h.atoms().extract_occ()
    marked = set([k for k, o in zip(input_keys, occ) if o == 1])
    assert domain and marked == domain, \
      "%s: domain %s has %s atoms but %s marked with occupancy 1" % (
      label, chainid, len(domain), len(marked))
    assert occ.count(0) == len(input_keys) - len(domain), \
      "%s: domain %s: %s atoms with occupancy 0, expected %s" % (
      label, chainid, occ.count(0), len(input_keys) - len(domain))

def exercise():
  pae_matrix = parse_pae_file(pae_file)
  for route, file_name, pae in [('compact regions', model_file, None),
      ('PAE', pae_model_file, pae_matrix)]:
    # Confidence filtering off: every residue is kept
    check_marking('%s, filtering off' % route, file_name, pae,
      remove_low_confidence_residues = False)
    # Filtering keeps nothing and the keep-all fallback keeps every residue
    check_marking('%s, keep-all fallback' % route, file_name, pae,
      remove_low_confidence_residues = True, maximum_rmsd = 0.01,
      stop_if_no_residues_obtained = False,
      keep_all_if_no_residues_obtained = True)

if __name__ == "__main__":
  exercise()
  print("OK")
