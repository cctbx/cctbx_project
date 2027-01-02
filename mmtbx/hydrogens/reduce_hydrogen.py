from __future__ import absolute_import, division, print_function
import six
import sys, time
from libtbx.utils import Sorry
import mmtbx.model
import mmtbx.monomer_library.server
from mmtbx.monomer_library import terminal_nh3
import iotbx.pdb
import boost_adaptbx.boost.python as bp
from libtbx.utils import null_out
from libtbx import group_args
from scitbx import matrix
from cctbx.array_family import flex
from mmtbx.ligands.ready_set_utils import add_n_terminal_hydrogens_to_residue_group
from mmtbx.ligands.ready_set_utils import add_n_terminal_hydrogens_to_atom_group
from cctbx import geometry_restraints
from cctbx.geometry_restraints.linking_class import linking_class
#
from cctbx.maptbx.box import shift_and_box_model
# residue part of hd_exchange.site_key(), for the log of renamed input H
from mmtbx.hydrogens.hd_exchange import residue_part, residue_parts
from mmtbx.hydrogens.hd_exchange import normalized_name, rename_entry
from mmtbx.hydrogens.hd_exchange import rekey_records
from mmtbx.hydrogens.hd_exchange import covalent_h_partners
from mmtbx.hydrogens.hd_exchange import _conformer_occupancy
import math
import itertools
from cctbx import crystal
from cctbx import sgtbx
from cctbx.eltbx import chemical_elements
from cctbx.eltbx import covalent_radii

ext = bp.import_ext("cctbx_geometry_restraints_ext")
get_class = iotbx.pdb.common_residue_names_get_class

def get_ligand_interactions(model, dist_min, cutoff_cno, cutoff_sp):
  """
  Finds distance pairs between ligand atoms and non-ligand/other ligand atoms.

  Args:
  model: mmtbx.model.manager object
  dist_min: Minimum distance threshold
  cutoff_cno: Distance cutoff for pairs exclusively containing C/N/O (
    or halogens)
  cutoff_sp: Distance cutoff for pairs containing S or P

  Returns:
      List of tuples containing (i_seq, j_seq) for interacting atoms.
  """
  pdb_hierarchy = model.get_hierarchy()
  xrs = model.get_xray_structure()
  n_seq = xrs.scatterers().size()
  atom_type = [-1] * n_seq
  is_sp = [False] * n_seq
  ligand_id_counter = 1
  get_class = iotbx.pdb.common_residue_names_get_class
  # 1. Pre-computation: Classify all atoms
  for model_ in pdb_hierarchy.models():
    for chain in model_.chains():
      for residue_group in chain.residue_groups():
        # Check for single-atom ions and filter out hydrogens
        non_h_atoms = [a for a in residue_group.atoms()
                       if a.element.strip().upper() not in ["H", "D"]]
        if len(non_h_atoms) == 0: continue # Ignore entirely
        resname = residue_group.unique_resnames()[0]
        r_class = get_class(resname)
        is_water = (r_class == "common_water")
        is_protein = (r_class in ["common_amino_acid", "modified_amino_acid"])
        is_na = (r_class in ["common_rna_dna", "modified_rna_dna",
                             "ccp4_mon_lib_rna_dna"])
        is_single_atom = (len(non_h_atoms) == 1)
        # Skip conditions
        if is_water or is_single_atom: pass # Left as -1
        # Ligand Assignment
        elif not is_protein and not is_na:
          for a in residue_group.atoms():
            e = a.element.strip().upper()
            if e not in ["H", "D"]:
              atom_type[a.i_seq] = ligand_id_counter
              if e in ["S", "P"]:
                is_sp[a.i_seq] = True
          ligand_id_counter += 1
        # Non-ligand (Protein/Nucleic Acid) Assignment
        else:
          for a in residue_group.atoms():
            e = a.element.strip().upper()
            if e not in ["H", "D"]:
              atom_type[a.i_seq] = 0
              if e in ["S", "P"]:
                is_sp[a.i_seq] = True
  # Setup distance comparisons
  max_cutoff = max(cutoff_cno, cutoff_sp)
  max_cutoff_sq = max_cutoff ** 2
  min_cutoff_sq = dist_min ** 2
  cutoff_cno_sq = cutoff_cno ** 2
  cutoff_sp_sq = cutoff_sp ** 2
  # 2. Spatial Search using CCTBX neighbors_fast_pair_generator
  asu_mappings = xrs.asu_mappings(buffer_thickness=max_cutoff)
  pair_generator = crystal.neighbors_fast_pair_generator(
    asu_mappings=asu_mappings,
    distance_cutoff=max_cutoff
  )
  pairs = []
  # 3. Fast inner loop
  for pair in pair_generator:
    i_seq = pair.i_seq
    j_seq = pair.j_seq
    ti = atom_type[i_seq]
    tj = atom_type[j_seq]
    # Check a: Exclude ignored entities (water, H, single-atoms)
    if ti == -1 or tj == -1: continue
    # Check b: Must involve at least one ligand
    if ti == 0 and tj == 0: continue
    # Check c: Exclude intra-ligand bonds (same ligand ID and same symmetry
    # operator)
    if ti == tj and pair.j_sym == 0: continue
    dist_sq = pair.dist_sq
    # Check d: Minimum distance threshold
    if dist_sq < min_cutoff_sq: continue
    # Check e: Element-specific cutoff check
    if is_sp[i_seq] or is_sp[j_seq]:
      if dist_sq <= cutoff_sp_sq:
        pairs.append((i_seq, j_seq))
    else:
      if dist_sq <= cutoff_cno_sq:
        pairs.append((i_seq, j_seq))
  return pairs

def get_incorrect_hydrogens_for_bond(model, i_seq_A, i_seq_B):
  """
  Given an mmtbx.model.manager and the sequence indices (i_seqs) of two atoms
  presumed to be covalently bonded, determines whether their current protonation
  states are consistent with the formation of that bond.

  It applies a two-step clearance:
  1. Severe Clash Override: Purges any hydrogen physically occupying the
     incoming bond vector.
  2. Valency Quota: Identifies remaining excess hydrogens and removes the ones
     most sterically hindered by the new bond neighborhood.
  """
  atoms = model.get_atoms()
  sites_cart = model.get_sites_cart()
  atom_A = atoms[i_seq_A]
  atom_B = atoms[i_seq_B]
  #
  # Retrieve Restraints Manager and extract connectivity
  grm = model.get_restraints_manager()
  bond_proxies_simple, _ = grm.geometry.get_all_bond_proxies(
    sites_cart=sites_cart)
  #
  connectivity = {}
  for bp in bond_proxies_simple:
    i, j = bp.i_seqs
    connectivity.setdefault(i, []).append(j)
    connectivity.setdefault(j, []).append(i)
  #
  mon_lib_srv = model.get_mon_lib_srv()
  #
  def get_bond_order(a1, a2):
    if a1.parent().id_str() == a2.parent().id_str():
      resname = a1.parent().resname.strip().upper()
      comp = mon_lib_srv.get_comp_comp_id_direct(resname)
      if comp is not None:
        for bond in comp.bond_list:
          id1, id2 = bond.atom_id_1.strip(), bond.atom_id_2.strip()
          n1, n2 = a1.name.strip(), a2.name.strip()
          if (id1 == n1 and id2 == n2) or (id1 == n2 and id2 == n1):
            btype = bond.type.lower()
            if 'double' in btype: return 2.0
            if 'triple' in btype: return 3.0
            if 'deloc' in btype or 'aromatic' in btype: return 1.5
            return 1.0
    return 1.0
  #
  def get_formal_charge(atom):
    c_str = atom.charge.strip()
    if c_str:
      try:
        rv = int(c_str[-1]+c_str[:-1]) if c_str[-1] in ['+','-'] else int(c_str)
        return rv
      except ValueError:
        pass
    resname = atom.parent().resname.strip().upper()
    comp = mon_lib_srv.get_comp_comp_id_direct(resname)
    if comp is not None:
      for a in comp.atom_list:
        if a.atom_id.strip() == atom.name.strip():
          if hasattr(a, 'charge'):
            c_lib = str(a.charge).strip()
            if c_lib and c_lib != '.':
              try:
                return int(c_lib[-1]+c_lib[:-1]) if c_lib[-1] in ['+','-'] else int(c_lib)
              except ValueError:
                pass
    return 0
  #
  def get_ideal_valence(atom):
    el = atom.element.strip().upper()
    charge = get_formal_charge(atom)
    if el == 'C': return 4
    if el == 'N': return 3 + charge
    if el == 'O': return 2 + charge
    if el == 'S': return 2 + charge
    if el == 'P': return 5
    if el in ['F', 'CL', 'BR', 'I']: return 1
    return 0
  #
  excess_h_iseqs = []
  #
  # Distance threshold for an impossible geometric overlap (e.g. H pointing
  # directly into the incoming heavy atom)
  SEVERE_CLASH_DIST = 1.5
  #
  for target_iseq in [i_seq_A, i_seq_B]:
    target_atom = atoms[target_iseq]
    ideal_val = get_ideal_valence(target_atom)
    if ideal_val == 0: continue
    neighbors = connectivity.get(target_iseq, [])
    heavy_order_sum = 0.0
    h_neighbors = []
    for n_iseq in neighbors:
      n_atom = atoms[n_iseq]
      if n_atom.element.strip().upper() in ['H', 'D', 'T']:
        h_neighbors.append(n_atom)
      else:
        heavy_order_sum += get_bond_order(target_atom, n_atom)
    other_iseq = i_seq_B if target_iseq == i_seq_A else i_seq_A
    other_site = sites_cart[other_iseq]
    if other_iseq not in neighbors: heavy_order_sum += 1.0
    heavy_order_rounded = int(math.floor(heavy_order_sum))
    expected_h = max(0, ideal_val - heavy_order_rounded)
    # ----------------------------------------------------------------------
    # STEP 1: Severe Clash Override
    # If a hydrogen occupies the incoming bond's vector it must be removed,
    # even if removing it drops the atom below its expected valency.
    # ----------------------------------------------------------------------
    surviving_h_neighbors = []
    for h_atom in h_neighbors:
      h_site = sites_cart[h_atom.i_seq]
      dist_to_other = math.sqrt((h_site[0] - other_site[0])**2 +
                                (h_site[1] - other_site[1])**2 +
                                (h_site[2] - other_site[2])**2)
      if dist_to_other < SEVERE_CLASH_DIST:
        # Severe clash detected; mark for removal immediately
        excess_h_iseqs.append(h_atom.i_seq)
      else:
        surviving_h_neighbors.append(h_atom)
    # ----------------------------------------------------------------------
    # STEP 2: Valency Quota Check
    # Now evaluate ONLY the surviving hydrogens against the valency limit.
    # ----------------------------------------------------------------------
    current_h_count = len(surviving_h_neighbors)
    if current_h_count > expected_h:
      num_to_remove = int(current_h_count - expected_h)
      clash_set_iseqs = [other_iseq]
      iters=connectivity.get(target_iseq, []) + connectivity.get(other_iseq, [])
      for n_iseq in iters:
        if n_iseq != target_iseq and n_iseq != other_iseq:
          if atoms[n_iseq].element.strip().upper() not in ['H', 'D', 'T']:
            clash_set_iseqs.append(n_iseq)
      def min_distance_to_clash_set(h_atom):
        h_site = sites_cart[h_atom.i_seq]
        min_dist = float('inf')
        for c_iseq in clash_set_iseqs:
          c_site = sites_cart[c_iseq]
          dist = math.sqrt((h_site[0] - c_site[0])**2 +
                           (h_site[1] - c_site[1])**2 +
                           (h_site[2] - c_site[2])**2)
          if dist < min_dist: min_dist = dist
        return min_dist
      surviving_h_neighbors.sort(
        key=lambda h: (min_distance_to_clash_set(h), h.i_seq))
      excess_h_iseqs.extend(
        [h.i_seq for h in surviving_h_neighbors[:num_to_remove]])
  #
  return excess_h_iseqs

def workaround_003(model):
  pairs = get_ligand_interactions(
    model=model, dist_min=1.1, cutoff_cno=1.6, cutoff_sp=1.9)
  remove_selection = []
  for pair in pairs:
    badH_i_seqs = get_incorrect_hydrogens_for_bond(
      model   = model,
      i_seq_A = pair[0],
      i_seq_B = pair[1])
    if len(badH_i_seqs)>0:
      remove_selection.extend(badH_i_seqs)
  removed = 0
  if len(remove_selection)>0:
    badH_i_seqs = flex.size_t(badH_i_seqs)
    removed = badH_i_seqs.size()
    keep_selection = ~flex.bool(model.size(), badH_i_seqs)
    model = model.select(keep_selection)
  return model, removed

_ener_lib_types = None

def get_ccd_energy_types(cc_cif):
  '''
  Energy types for a CCD entry, which has none: element plus the H the CCD puts
  on the atom (free, neutral molecule). Without a type the probe atom info gets
  no radius and no acceptor (2e4i BGM). A type ener_lib does not know -> None.
  '''
  global _ener_lib_types
  if _ener_lib_types is None:
    from mmtbx.monomer_library import server
    _ener_lib_types = set(server.ener_lib().lib_atom.keys())
  element = dict((a.atom_id, a.type_symbol.strip().upper())
    for a in cc_cif.get('_chem_comp_atom', []))
  neighbors = {}
  for b in cc_cif.get('_chem_comp_bond', []):
    neighbors.setdefault(b.atom_id_1, []).append(b.atom_id_2)
    neighbors.setdefault(b.atom_id_2, []).append(b.atom_id_1)
  result = {}
  for name, e in element.items():
    bonded = [element.get(x) for x in neighbors.get(name, [])]
    n_h = sum(1 for x in bonded if x in ('H', 'D'))
    if e in ('H', 'D'):
      parent = bonded[0] if len(bonded) == 1 else None
      t = {'O': 'HOH1', 'N': 'HNH1', 'S': 'HSH1'}.get(parent, 'HCH')
    elif e == 'O': t = 'OH1' if n_h else 'O'
    elif e == 'N': t = {0: 'N', 1: 'NH1'}.get(n_h, 'NH2')
    elif e == 'S': t = 'SH1' if n_h else 'S'
    else:          t = e
    result[name] = t if t in _ener_lib_types else None
  return result

_library_xh = None

def _get_library_xh():
  '''
  X-H lengths of the monomer library, read from its own entries:
  {'xray': {...}, 'neutron': {...}}, each keyed 'C' (sp3 C-H), 'C_aromatic'
  (aromatic C-H), 'N' (N-H), 'O' (O-H), 'S' (S-H). The library has no X-H
  for other elements.
  '''
  global _library_xh
  if _library_xh is None:
    from mmtbx.monomer_library import server
    srv = server.server()
    sources = {
      'C':          ('ALA', 'CA', 'HA'),
      'C_aromatic': ('PHE', 'CD1', 'HD1'),
      'N':          ('ALA', 'N', 'H'),
      'O':          ('SER', 'OG', 'HG'),
      'S':          ('CYS', 'SG', 'HG')}
    xray, neutron = {}, {}
    for key, (code, x, h) in sources.items():
      for b in srv.get_comp_comp_id_direct(code).bond_list:
        if set((b.atom_id_1, b.atom_id_2)) == set((x, h)):
          xray[key] = float(b.value_dist)
          neutron[key] = float(b.value_dist_neutron)
    assert sorted(xray) == sorted(neutron) == sorted(sources)
    _library_xh = {'xray': xray, 'neutron': neutron}
  return _library_xh

def get_library_xray_xh():
  '''X-ray X-H lengths of the monomer library (see _get_library_xh)'''
  return _get_library_xh()['xray']

def get_library_neutron_xh():
  '''Neutron X-H lengths of the monomer library (see _get_library_xh)'''
  return _get_library_xh()['neutron']

def get_h_restraints(resname, strict=True, ccd_message_out=None):
  from mmtbx.monomer_library import cif_types
  from mmtbx.chemical_components import get_cif_dictionary
  from mmtbx.ligands.rdkit_utils import get_molecule_from_resname
  molecule = get_molecule_from_resname(resname, out=ccd_message_out)
  if molecule is None: return None
  cc_cif = get_cif_dictionary(resname)
  cc = cc_cif['_chem_comp'][0]
  hs = []
  hsi = []
  chem_comp = cif_types.chem_comp(
    id=cc.id,
    three_letter_code=cc.three_letter_code,
    name=cc.name,
    group=cc.type,
    number_atoms_all=0, #cc.number_atoms_all,
    number_atoms_nh=0, #cc.number_atoms_nh,
    desc_level=".")
  comp_comp_id = cif_types.comp_comp_id(source_info=None, chem_comp=chem_comp)
  lookup = {}
  energy_types = get_ccd_energy_types(cc_cif)
  for i, a in enumerate(cc_cif.get('_chem_comp_atom',[])):
    lookup[a.atom_id]=i
    lookup[i]=a.atom_id
    if a.type_symbol in ['H', 'D']:
      hs.append(a.atom_id)
      hsi.append(i)
    comp_comp_id.atom_list.append(cif_types.chem_comp_atom(
      atom_id=a.atom_id,
      type_symbol=a.type_symbol,
      type_energy=energy_types.get(a.atom_id),
      # partial_charge=a.partial_charge,
      ))
  conf =  molecule.GetConformer()
  from rdkit import Chem # needed import
  from rdkit.Chem import rdMolTransforms
  for b in cc_cif.get('_chem_comp_bond',[]):
    if strict:
      if (b.atom_id_1 not in hs and
          b.atom_id_2 not in hs): continue
    if ( b.atom_id_1 not in lookup or
         b.atom_id_2 not in lookup): continue
    atom_idx1=lookup[b.atom_id_1]
    atom_idx2=lookup[b.atom_id_2]
    bl = rdMolTransforms.GetBondLength(conf, atom_idx1, atom_idx2)
    # X-H: the library's X-ray and neutron lengths for the heavy atom
    # (aromatic from the RDKit molecule); elements the library has no X-H
    # for: 0.9 x the CCD length. Heavy-atom bonds: the CCD length
    # (placement does not move heavy atoms, but the grm stays on the model)
    if b.atom_id_1 in hs or b.atom_id_2 in hs: bl *= .9
    value_dist_neutron = None
    if (b.atom_id_1 in hs) != (b.atom_id_2 in hs):
      x_idx = atom_idx2 if b.atom_id_1 in hs else atom_idx1
      x_atom = molecule.GetAtomWithIdx(x_idx)
      key = x_atom.GetSymbol().upper()
      if key == 'C' and x_atom.GetIsAromatic(): key = 'C_aromatic'
      xray = get_library_xray_xh().get(key)
      if xray is not None: bl = xray
      neutron = get_library_neutron_xh().get(key)
      if neutron is not None: value_dist_neutron = '%0.3f' % neutron
    comp_comp_id.bond_list.append(cif_types.chem_comp_bond(
      atom_id_1=b.atom_id_1,
      atom_id_2=b.atom_id_2,
      type=b.value_order,
      value_dist='%0.3f' % bl,
      value_dist_esd=".1",
      value_dist_neutron=value_dist_neutron))

  from mmtbx.ligands.rdkit_utils import enumerate_angles
  for angle in enumerate_angles(molecule):
    if strict:
      if angle[0] in hsi or angle[2] in hsi:
        av = rdMolTransforms.GetAngleDeg(conf, angle[0], angle[1], angle[2])
      else: continue
    else:
      av = rdMolTransforms.GetAngleDeg(conf, angle[0], angle[1], angle[2])
    if ( angle[0] not in lookup or
         angle[2] not in lookup): continue
    comp_comp_id.angle_list.append(cif_types.chem_comp_angle(
      atom_id_1=lookup[angle[0]],
      atom_id_2=lookup[angle[1]],
      atom_id_3=lookup[angle[2]],
      value_angle='%0.1f' % av,
      value_angle_esd="1"))

  from mmtbx.ligands.rdkit_utils import enumerate_torsions
  for i, angle in enumerate(enumerate_torsions(molecule)):
    if strict:
      if angle[0] in hsi or angle[3] in hsi:
        av = rdMolTransforms.GetDihedralDeg(conf, angle[0], angle[1], angle[2], angle[3])
      else: continue
    else:
      av = rdMolTransforms.GetDihedralDeg(conf, angle[0], angle[1], angle[2], angle[3])
    if ( angle[0] not in lookup or
         angle[3] not in lookup): continue
    comp_comp_id.tor_list.append(cif_types.chem_comp_tor(
      id='Var_%03d' % i,
      atom_id_1=lookup[angle[0]],
      atom_id_2=lookup[angle[1]],
      atom_id_3=lookup[angle[2]],
      atom_id_4=lookup[angle[3]],
      value_angle='%0.1f' % av,
      value_angle_esd='1',
      period='1'))
  return comp_comp_id

def atom_in_restraints(name, cc_cif):
  for a in cc_cif.get('_chem_comp_atom',[]):
    if a.atom_id==name:
      return a
  return None

def chain_start_residue_groups(model, peptide_bond_cutoff=2.0):
  '''
  Residue groups that start a chain or follow a chain break: first residue
  group of each chain, and each residue group whose N is not peptide-bonded
  (C(i-1)-N(i) distance >= peptide_bond_cutoff, same as add_terminal_oxt) to
  C of the preceding residue group. Alternative conformations: bonded if any
  C-N pair is bonded. Cost is linear in number of residue groups.
  '''
  cutoff_sq = peptide_bond_cutoff**2
  result = []
  for chain in model.chains():
    prev_c_sites = None
    for rg in chain.residue_groups():
      n_sites, c_sites = [], []
      for ag in rg.atom_groups():
        n = ag.get_atom('N')
        if n: n_sites.append(n.xyz)
        c = ag.get_atom('C')
        if c: c_sites.append(c.xyz)
      bonded = False
      if prev_c_sites:
        for a in prev_c_sites:
          for b in n_sites:
            if (a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2 < cutoff_sq:
              bonded = True
              break
          if bonded: break
      if not bonded:
        result.append(rg)
      prev_c_sites = c_sites
  return result

def outgoing_peptide_bond(rg, next_rg, peptide_bond_cutoff=2.0):
  '''
  C of rg to N of next_rg in each complete conformer of the pair (every
  altloc of either residue group with the blank atoms; the blank one alone
  without altlocs): 'bonded' if C-N is within the cutoff in all of them,
  'none' in none, 'mixed' if they disagree. A conformer without C or N cannot
  decide (never 'bonded'): 'missing' where the residue lacking the atom has
  main-chain atoms in that conformer (or it is the blank one), else 'altloc'
  (the letter is not a main-chain conformer of that residue: a side-chain-only
  letter, or letters that differ between the residues). 'none' also where
  next_rg has no N at all (not a peptide residue). None without a next
  residue group.
  Distance only: the hierarchy is not processed yet where chain-start
  placement runs.
  '''
  if next_rg is None: return None
  def atom(r, alt, name):
    for x in (alt, ''):
      for ag in r.atom_groups():
        if ag.altloc == x and ag.get_atom(name) is not None:
          return ag.get_atom(name)
    return None
  if not any(ag.get_atom('N') for ag in next_rg.atom_groups()): return 'none'
  alts = sorted(set(ag.altloc for r in (rg, next_rg)
                    for ag in r.atom_groups()) - set([''])) or ['']
  def main_chain(r, alt):
    return alt == '' or any(ag.altloc == alt and ag.get_atom(name) is not None
      for ag in r.atom_groups() for name in ('N', 'CA', 'C', 'O'))
  seen, undecided = set(), set()
  for alt in alts:
    c, n = atom(rg, alt, 'C'), atom(next_rg, alt, 'N')
    if c is None or n is None:
      undecided.add('missing' if (c is None and main_chain(rg, alt)) or
        (n is None and main_chain(next_rg, alt)) else 'altloc')
      continue
    seen.add(c.distance(n) <= peptide_bond_cutoff)
  if undecided: return 'missing' if 'missing' in undecided else 'altloc'
  if len(seen) == 2: return 'mixed'
  return 'bonded' if True in seen else 'none'

# ==============================================================================

def heavy_neighbors_in_restraints(atom, mon_lib_srv, with_elements=False):
  '''
  Names of the non-H atoms bonded to atom in the dictionary placement uses,
  else in the CCD. None if neither knows the residue. with_elements: (name,
  element) of each.
  '''
  name = atom.name.strip()
  mlq = None
  if mon_lib_srv is not None: # None: propeller called before placement
    mlq = mon_lib_query(residue=atom.parent(), mon_lib_srv=mon_lib_srv,
      raise_sorry=False)[0]
  if mlq is not None:
    types = dict((a.atom_id, a.type_symbol) for a in mlq.atom_list)
    bonds = [(b.atom_id_1, b.atom_id_2) for b in mlq.bond_list]
  else:
    from mmtbx.chemical_components import get_cif_dictionary
    cc_cif = get_cif_dictionary(atom.parent().resname)
    if cc_cif is None: return None
    types = {}
    for b in cc_cif.get('_chem_comp_bond',[]):
      for i in (b.atom_id_1, b.atom_id_2):
        a = atom_in_restraints(i, cc_cif)
        if a is not None: types[i] = a.type_symbol
    bonds = [(b.atom_id_1, b.atom_id_2)
             for b in cc_cif.get('_chem_comp_bond',[])]
  rc = []
  for b in bonds:
    for this, other in (b, b[::-1]):
      if (this.strip() == name
          and types.get(other, '').strip().upper() not in ['H', 'D']):
        rc.append((other, types.get(other, '').strip().upper())
                  if with_elements else other)
  return rc

# ==============================================================================

def _terminal_h(mlq, atom_dict):
  '''
Identify hydrogens in a peptide-like component that belong only to the
free form: the hydrogen on OXT and all but one hydrogen on N. Returns
(on N, on OXT).
The H on OXT is never placed. The extra H on N are removed only where N
has a peptide bond: placement keeps them aside, restores them where
chain-start placement did not handle the residue, and removes them again
after the model is processed where a bond restraint joins N to a C of
another residue (place_hydrogens.remove_peptide_bonded_free_form_h()).

Identify these hydrogens by bond connectivity rather than atom names,
which vary. For example, 557 geostd entries have two N-bound hydrogens but
no atom named 'H2' (e.g. 9FZ uses H3/H4).
  '''
  on = {'N': [], 'OXT': []}
  for b in mlq.bond_list:
    for x, y in [(b.atom_id_1, b.atom_id_2), (b.atom_id_2, b.atom_id_1)]:
      a = atom_dict.get(y)
      if x in on and a is not None and a.type_symbol in ('H', 'D'):
        on[x].append(y)
  on_n = []
  if len(on['N']) > 1:
    # keep the amide H: 'H'/'D' if the dictionary has it, else the first one
    order = [a.atom_id for a in mlq.atom_list]
    keep = sorted(on['N'], key=lambda h: (h not in ('H', 'D'), order.index(h)))[0]
    on_n = [h for h in on['N'] if h != keep]
  return on_n, list(on['OXT'])

# metals do not count as bonded to N (coordination, not a covalent bond)
nonmetals = ('C', 'N', 'O', 'S', 'P', 'SE', 'B', 'SI', 'F', 'CL', 'BR', 'I')

def split_terminal_nh3_names(hierarchy, mon_lib_srv):
  '''
  Termini at a blank N whose supplied H/D carry a computed terminal_nh3
  name (0A0 HN3/DN3) in some conformers and not in others: pdb_interpretation
  then gives the shared N the NH3 type in one conformer and the
  dictionary's in another, and stops on conflicting types. Per residue the
  blank N's PDB label columns and a line naming the conformers; [] if none.
  '''
  result = []
  for rg in hierarchy.residue_groups():
    ags = rg.atom_groups()
    blank = [ag for ag in ags if ag.altloc == '']
    alts = [ag for ag in ags if ag.altloc != '']
    n = [b.get_atom('N') for b in blank if b.get_atom('N')]
    if not alts or not n: continue
    with_name, without = [], []
    for ag in alts:
      try:
        mon = mon_lib_srv.get_comp_comp_id_direct(ag.resname.strip())
      except Exception:
        mon = None
      if mon is None or not terminal_nh3.applies(mon): continue
      extra = set(terminal_nh3.extra_h_names(mon) or [])
      names = set(a.name.strip().upper() for g in blank + [ag]
        for a in g.atoms())
      names.update('H' + x[1:] for x in list(names) if x[:1] == 'D')
      (with_name if names & extra else without).append(ag.altloc)
    if with_name and without:
      result.append((n[0].pdb_label_columns(), 'N %s %s %s: computed '
        'terminal name supplied in conformer %s, not in %s' % (
        alts[0].resname.strip(), rg.parent().id.strip(),
        rg.resseq.strip() + rg.icode.strip(), ', '.join(with_name),
        ', '.join(without))))
  return result

def _blank_amide_group(rg, prev_rg):
  '''
  The blank atom group of rg if its amide H depends on no split atom: N and
  CA only in the blank group, exactly one C of the previous residue bonded to
  N, and no H on N yet. That H then goes once into the blank group instead of
  into each altloc (6bhe VAL A 274: side chain in A and B, GLN A 273 in A
  only, so H/B had no C). Without a bonded C the H turns with the split side
  chain and stays split. None otherwise.
  '''
  blank = [ag for ag in rg.atom_groups() if ag.altloc == '']
  if not blank or prev_rg is None: return None
  for ag in rg.atom_groups():
    if ag.altloc == '': continue
    if ag.get_atom('N') is not None or ag.get_atom('CA') is not None:
      return None
  for ag in rg.atom_groups():
    if ag.get_atom('H') is not None: return None
  n = blank[0].get_atom('N')
  if n is None or blank[0].get_atom('CA') is None: return None
  if len(_bonded_previous_c(n, prev_rg)) != 1: return None
  return blank[0]

def _bonded_previous_c(n, prev_rg):
  '''The C atoms of prev_rg within peptide bond distance of n, one per altloc.'''
  cs = [ag.get_atom('C') for ag in prev_rg.atom_groups()]
  return [c for c in cs if c is not None and c.distance(n) < 2.0]

def _split_atoms_by_cell(m):
  '''
  Heavy non-metal atoms in an altloc group of model m, by 3 A grid cell: the
  candidates for a covalent partner in another residue (none is longer).
  '''
  cells = {}
  for ag in m.atom_groups():
    if ag.altloc == '': continue
    for a in ag.atoms():
      if a.element.strip().upper() not in nonmetals: continue
      x, y, z = a.xyz
      cells.setdefault((int(x//3), int(y//3), int(z//3)), []).append(a)
  return cells

class link_rule(object):
  '''
  The decision of pdb_interpretation's automatic linking for a pair of atoms
  (process_nonbonded_for_links(), reduce's parameters), without processing:
  placement has to know the partners before the H exist.
  '''
  def __init__(self):
    from mmtbx.monomer_library import linking_setup
    self.params = get_reduce_pdb_interpretation_params(
      False).pdb_interpretation.automatic_linking
    self.skip_if_longer = linking_setup.update_skip_if_longer(
      self.params.amino_acid_bond_cutoff,
      rna_dna_bond_cutoff = 3.4,
      intra_residue_bond_cutoff = self.params.inter_residue_bond_cutoff,
      saccharide_bond_cutoff = self.params.carbohydrate_bond_cutoff,
      metal_coordination_cutoff = self.params.metal_coordination_cutoff,
      sulfur_bond_cutoff = 2.5,
      other_bond_cutoff = 2)
    self.disulfide_distance_cutoff = get_reduce_pdb_interpretation_params(
      False).pdb_interpretation.disulfide_distance_cutoff

  def disulfide(self, a, b):
    '''
    pdb_interpretation's create_disulfides(): the SG of two CYS within
    disulfide_distance_cutoff are bonded. No link definition is consulted
    for them, so is_atom_group_pair_linked() does not know this bond.
    '''
    for x in (a, b):
      if x.name.strip() != 'SG' or x.parent().resname.strip() != 'CYS':
        return False
    return a.distance(b) < self.disulfide_distance_cutoff

  def linked(self, a, b):
    from mmtbx.monomer_library import linking_utils
    c1, c2 = linking_utils.get_classes(a), linking_utils.get_classes(b)
    if not self.params.link_ligands and (c1.other or c2.other): return False
    if (not self.params.link_small_molecules and
        (c1.common_small_molecule or c2.common_small_molecule)): return False
    return linking_utils.is_atom_pair_linked(a, b,
      c1.important_only, c2.important_only,
      distance = a.distance(b),
      skip_if_longer = self.skip_if_longer,
      second_row_buffer = self.params.buffer_for_second_row_elements,
      saccharide_bond_cutoff = self.params.carbohydrate_bond_cutoff,
      metal_coordination_cutoff = self.params.metal_coordination_cutoff,
      link_metals = False)

def _split_partners(parent, rg, prev_rg, cells, rule, mon_lib_srv):
  '''
  The altloc atoms of other residues covalently bonded to the blank atom
  parent: the C of the previous residue if parent is its N, else what the
  link rule bonds to it through a link defined for the two residue names, at
  that link's own atoms (an N-glycan C1 to a split ND2, NAG-ASN; not its C2
  in contact with ND2), and that atom in the other conformers of its residue
  (bonded or not; the linked ones first). Empty if none. pdb_interpretation
  bonds both conformers of such a link; of others it can bond one only (GAL C1
  to O3 of NGA and A2G, 4d3w), and a copy without its partner would be lost.
  '''
  if parent.name.strip() == 'N' and prev_rg is not None:
    cs = _bonded_previous_c(parent, prev_rg)
    if cs:
      return [c for c in cs if c.parent().altloc != '']
  from mmtbx.monomer_library.linking_utils import (
    is_atom_group_pair_linked, link_bonds_atoms)
  x, y, z = parent.xyz
  ci, cj, ck = int(x//3), int(y//3), int(z//3)
  result = []
  for i in (ci-1, ci, ci+1):
    for j in (cj-1, cj, cj+1):
      for k in (ck-1, ck, ck+1):
        for a in cells.get((i, j, k), ()):
          if a.parent().parent().memory_id() == rg.memory_id(): continue
          if a.distance(parent) >= 3: continue
          if rule.disulfide(parent, a):
            result.append(a)
            continue
          link, swap, _ = is_atom_group_pair_linked(parent.parent(), a.parent(),
            mon_lib_srv)
          if link is None or not link_bonds_atoms(link, swap, parent, a):
            continue
          if rule.linked(parent, a):
            result.append(a)
  # The other conformers of a linked atom's residue, at that atom: a link can
  # exist in one conformer only (1pq7 CYS A 41 SG A bonds CYS A 57 SG, SG B is
  # 3.1 A away), and the H the link consumes in that conformer stays in the
  # others, so the H is split by these letters too. exclude_H_on_links()
  # judges each copy in its conformer.
  for a in list(result):
    for ag in a.parent().parent().atom_groups():
      if ag.altloc in ('', a.parent().altloc): continue
      other = ag.get_atom(a.name.strip())
      if other is None: continue
      if any(x.memory_id() == other.memory_id() for x in result): continue
      result.append(other)
  return result

def _h_identity_key(atom):
  '''(model id, chain, resseq, icode, resname, altloc, name) of atom.'''
  ag = atom.parent()
  rg = ag.parent()
  chain = rg.parent()
  return (chain.parent().id.strip(), chain.id.strip(), rg.resseq.strip(),
    rg.icode.strip(), ag.resname.strip(), ag.altloc.strip(),
    atom.name.strip())

def _hd_swapped(name):
  '''The upper-case name of the same site as D if name is an H, and back.'''
  name = name.strip().upper()
  if name[:1] == 'H': return 'D' + name[1:]
  if name[:1] == 'D': return 'H' + name[1:]
  return name

def _h_identity_keys(hierarchy):
  '''_h_identity_key() of each H/D.'''
  return set(_h_identity_key(a) for a in hierarchy.atoms()
             if a.element.strip().upper() in ('H', 'D'))

def _conformer_groups(ag):
  '''
  The atom groups of ag's residue name in its residue group with its altloc
  or none; all of them for an ag without altloc.
  '''
  rg = ag.parent()
  return [g for g in rg.atom_groups() if g.resname == ag.resname and
    (ag.altloc == '' or g.altloc in ('', ag.altloc))]

def _star_as_prime(atom_dict, ag):
  '''
  {dictionary name: the name with ' for *} when the H of ag are named with '
  for the dictionary's * (add_missing_H_atoms_at_bogus_position()), else {}.

  The dictionary names heavy atoms and H with * (the old monomer library:
  C1*, H1* in GTP, GDP, GSP, 2GP), and in the conformer of ag the heavy atoms
  have ' names and no atom a * name (the conformer: _conformer_groups()).
  {} also when two dictionary atoms would get one name, or when an H or D of
  the conformer has neither the dictionary's name nor that name with ' (the
  CCD's H5', H5''). A D is looked up as the H of its name. Never ' to *.
  '''
  star_elements = set(a.type_symbol for name, a in six.iteritems(atom_dict)
                      if '*' in name)
  if 'H' not in star_elements or len(star_elements) < 2: return {}
  as_prime = dict((name, name.replace('*', "'")) for name in atom_dict)
  known = set(as_prime.values())
  if len(known) != len(as_prime): return {}
  prime = False
  for g in _conformer_groups(ag):
    for a in g.atoms():
      name = a.name.strip().upper()
      if '*' in name: return {}
      if a.element.strip().upper() in ('H', 'D'):
        if name not in known and _hd_swapped(name) not in known: return {}
      elif "'" in name:
        prime = True
  return as_prime if prime else {}

def _dictionary_h_parents(ag, mon_lib_srv):
  '''
  ({H name: its parent's name}, atom_dict) of the dictionary of ag;
  ({}, {}) without a dictionary.
  '''
  mlq, _ = mon_lib_query(residue=ag, mon_lib_srv=mon_lib_srv, raise_sorry=False)
  result = {}
  if mlq is None: return result, {}
  atom_dict = mlq.atom_dict()
  for b in mlq.bond_list:
    for h, x in ((b.atom_id_1, b.atom_id_2), (b.atom_id_2, b.atom_id_1)):
      if h in atom_dict and atom_dict[h].type_symbol == 'H':
        result[h] = x
        # the v3 CH2 name placement writes for the mon_lib one (HB1 -> HB3)
        if h[-1:] == '1': result.setdefault(h[:-1] + '3', x)
  return result, atom_dict

def _with_prime_names(ag, parents, atom_dict):
  '''
  parents ({H name: parent name}), and where the H of ag are named with ' for
  the dictionary's * (_star_as_prime()) also {H1': C1'} for {H1*: C1*}. A
  dictionary H whose name has no * gets its parent's ' name (HO1: O1'); else
  the dictionary's own names win.
  '''
  as_prime = _star_as_prime(atom_dict, ag)
  if not as_prime: return parents
  result = dict(parents)
  for h, x in six.iteritems(parents):
    if h in atom_dict and as_prime[h] == h:
      result[h] = as_prime.get(x, x)
    else:
      result.setdefault(as_prime.get(h, h), as_prime.get(x, x))
  return result

def _h_parent_names(ag, mon_lib_srv):
  '''
  {H name: its parent's name} of the dictionary of ag, under the names
  placement gives the H of ag (_with_prime_names()).
  '''
  return _with_prime_names(ag, *_dictionary_h_parents(ag, mon_lib_srv))

def _split_ca_groups(rg, n):
  '''
  The atom groups with CA if n has no altloc, CA is in two or more altlocs
  and none blank, and the blank group has no N-terminal H. H1/H2/H3 then
  depend on the split CA and go into each of these groups (9grf ALA M 1: in
  the blank group they followed CA A only, and riding H stopped at CA B).
  Empty otherwise.
  '''
  if n.parent().altloc != '': return []
  ags = rg.atom_groups()
  for ag in ags:
    if ag.altloc != '': continue
    if ag.get_atom('CA') is not None: return []
    for name in ('H', 'H1', 'H2', 'H3', 'D', 'D1', 'D2', 'D3'):
      if ag.get_atom(name) is not None: return []
  result = [ag for ag in ags if ag.get_atom('CA') is not None]
  return result if len(result) > 1 else []

def _nh3_groups(rg, n):
  '''
  Where the chain-start helpers can build NH3 on n: (the atom groups that
  get H1-H3, [(altloc, missing atom name)] for the N conformers that get
  none). N, CA and C of one conformer are needed; a blank atom counts for
  every conformer, a C that is only in another conformer does not. As
  add_n_terminal_hydrogens_to_residue_group() picks them, and per split CA
  (_split_ca_groups()).
  '''
  ags = rg.atom_groups()
  blank = [ag for ag in ags if ag.altloc == '']
  built, lacking = [], []
  split_ca = _split_ca_groups(rg, n)
  if split_ca:
    for ag in split_ca:
      if [x for x in [ag] + blank if x.get_atom('C') is not None]:
        built.append(ag)
      else:
        lacking.append((ag.altloc, 'C'))
    return built, lacking
  alts = sorted(set(ag.altloc for ag in ags))
  if len(alts) > 1 and blank: alts.remove('')
  for alt in alts:
    groups = [ag for ag in ags if ag.altloc == alt]
    if alt != '': groups += blank
    found = {}
    for name in ('N', 'CA', 'C'):
      for ag in groups:
        if ag.get_atom(name) is not None:
          found[name] = ag.get_atom(name)
          break
    if len(found) == 3:
      if found['N'].parent().memory_id() not in [
          ag.memory_id() for ag in built]:
        built.append(found['N'].parent())
    elif 'N' in found:
      lacking.append((found['N'].parent().altloc,
        [x for x in ('CA', 'C') if x not in found][0]))
  # a blank N that one conformer completes gets its H
  ids = [ag.memory_id() for ag in built]
  lacking = [(alt, name) for alt, name in lacking
    if not [ag for ag in ags if ag.altloc == alt and
            ag.get_atom('N') is not None and ag.memory_id() in ids]]
  return built, sorted(set(lacking))

def _bonded_to_other_residue(atom, rg, model_atoms, model_sites):
  '''
  True if a non-metal atom of another residue is within bonding distance of
  atom.
  '''
  d2 = (model_sites - atom.xyz).dot()
  for i in (d2 < 1.75**2).iselection():
    a = model_atoms[i]
    if (a.element.strip().upper() in nonmetals
        and a.parent().parent().memory_id() != rg.memory_id()):
      return True
  return False

def _na_terminal_h(ag, rg, expected_h, model_atoms, model_sites):
  '''
  The terminal hydroxyl H of a standard nucleotide that the polymer
  dictionaries pdb_interpretation uses for DNA/RNA chains lack: HO3' when
  O3' is present and bonds to no other residue (a 3' end), HO5' when the
  residue has no P and its O5' bonds to no other residue (a 5'-OH end).
  Neither is a protonation question (pKa above 12), and pdb_interpretation
  restrains both. The atoms are looked up in ag's conformer: the atom groups
  of rg with a blank altloc or ag's (all of them for a blank ag), so a
  backbone in the blank group is seen from a split base. expected_h: the
  dictionary H names, not repeated.
  '''
  altloc = ag.altloc.strip()
  conformer = {}
  for g in rg.atom_groups():
    if altloc and g.altloc.strip() not in ('', altloc): continue
    for a in g.atoms():
      conformer.setdefault(a.name.strip().upper(), a)
  names = []
  for o_name, h_name in (("O3'", "HO3'"), ("O5'", "HO5'")):
    if h_name in expected_h or o_name not in conformer: continue
    if o_name == "O5'" and 'P' in conformer: continue
    if not _bonded_to_other_residue(conformer[o_name], rg, model_atoms,
                                    model_sites):
      names.append(h_name)
  return names

def _free_het_nucleotide(rg, model_atoms, model_sites):
  '''
  True for a standard nucleotide whose heavy atoms are all HETATM and whose
  P, O5' and O3' bond to no other residue: a free nucleotide heterogen (wwPDB
  writes several in one chain after one TER).
  '''
  if not [ag for ag in rg.atom_groups()
          if get_class(name=ag.resname) == 'common_rna_dna']:
    return False
  heavy = [a for a in rg.atoms() if a.element.strip().upper() not in ('H', 'D')]
  if not heavy or [a for a in heavy if not a.hetero]: return False
  for a in heavy:
    if (a.name.strip() in ("P", "O5'", "O3'") and
        _bonded_to_other_residue(a, rg, model_atoms, model_sites)):
      return False
  return True

def _na_chain_ends(m, model_atoms, model_sites):
  '''
  Memory ids of the first and the last nucleotide (common or modified RNA/DNA)
  of each chain object of model m, in hierarchy order: the order of the file,
  not of residue numbers. A chain object ends at a TER (PDB) or at a change of
  label_asym_id after a polymer residue (mmCIF), so a nucleotide ligand or a
  second strand with the same author chain ID has its own ends. A free
  nucleotide heterogen (_free_het_nucleotide()) is its own first and last
  and not part of the chain's. A missing bond inside a chain object is a gap,
  not an end, and a TER put at a gap makes two chains: both sides are ends.
  Limits: an unlinked nucleotide written as ATOM, or a modified one, inside a
  chain object counts as part of the chain.
  '''
  first, last = set(), set()
  for chain in m.chains():
    rgs = []
    for rg in chain.residue_groups():
      classes = [get_class(name=ag.resname) for ag in rg.atom_groups()]
      na = [c for c in classes if c in ('common_rna_dna', 'modified_rna_dna')]
      if not na: continue
      if _free_het_nucleotide(rg, model_atoms, model_sites):
        first.add(rg.memory_id())
        last.add(rg.memory_id())
      else:
        rgs.append(rg)
    if rgs:
      first.add(rgs[0].memory_id())
      last.add(rgs[-1].memory_id())
  return first, last

def _dictionary_h_on_n(ag, mon_lib_srv):
  '''
  False if the dictionary bonds "H" to an atom other than N (geostd ASJ: C).
  '''
  if get_class(name=ag.resname) == 'common_amino_acid': return True
  mlq = mon_lib_query(residue=ag, mon_lib_srv=mon_lib_srv, raise_sorry=False)[0]
  if mlq is None: return True
  for b in mlq.bond_list:
    if 'H' in (b.atom_id_1, b.atom_id_2):
      return 'N' in (b.atom_id_1, b.atom_id_2)
  return True

def ccd_entry_status(resname):
  '''
  For a residue name that mon_lib_query() found no restraints for: what the
  CCD has. Call it after mon_lib_query(), which fills the reader's message.
  :return: group_args(has_entry, n_h (H/D in the entry's atom list; None
  without an entry, or if the list cannot be counted or has an atom of
  unknown element), error (the CCD reader's message, or None)).
  '''
  import os
  from mmtbx.chemical_components import get_cif_filename, get_cif_dictionary
  # not imported here: without RDKit there is no reader and no message
  rdkit_utils = sys.modules.get('mmtbx.ligands.rdkit_utils')
  filename = get_cif_filename(resname)
  if not filename or not os.path.isfile(filename):
    return group_args(has_entry=False, n_h=None, error=None)
  try:
    atoms = get_cif_dictionary(resname)['_chem_comp_atom']
    n_h = len([a for a in atoms if a.type_symbol.upper() in ('H', 'D')])
    if not atoms or [a for a in atoms if a.type_symbol in ('?', '.')]:
      n_h = None
  except Exception: n_h = None
  return group_args(has_entry=True, n_h=n_h, error=None if rdkit_utils is None
    else rdkit_utils.ccd_read_errors.get(resname))

def ccd_not_usable_text(status):
  '''"the CCD entry could not be used[: reader's message]"'''
  text = 'the CCD entry could not be used'
  if status.error: text += ': ' + status.error
  return text

def mon_lib_query(residue, mon_lib_srv, construct_h_restraints=True, raise_sorry=True,
                  ccd_message_out=None):
  # ccd_message_out: stream for the CCD reader's message (None: stdout)
  # if get_class(residue.resname) in ['common_rna_dna']:
  #   md = get_h_restraints(residue.resname)
  #   return md
  # if print_time: print(residue.resname, get_class(residue.resname))
  if residue.resname == 'UNL':
    return None, None
  md, ani = mon_lib_srv.get_comp_comp_id_and_atom_name_interpretation(
    residue_name=residue.resname,
    atom_names=residue.atoms().extract_name())
  cif_object=None
  # if md is None:
  #   md, ani = mon_lib_srv.get_comp_comp_id_and_atom_name_interpretation(
  #     residue_name='%s_EL' % residue.resname,
  #     atom_names=residue.atoms().extract_name(),
  #     ad_hoc_single_atom_residues=True)
  if md is None:
    md = get_h_restraints(residue.resname, strict=False,
      ccd_message_out=ccd_message_out)
    if md is None:
      if raise_sorry:
        raise Sorry('Entity "%s" not found in CCD (or GeoStd). Please supply restraints.' % residue.resname)
      else:
        return None, None
    from six.moves import cStringIO as StringIO
    input_string='data_comp_list\n'
    input_string+=str(md.chem_comp.as_cif_loop())
    f=StringIO()
    md.show(f=f)
    # use strip in case 3-letter code has only 2 letters (e.g. DI)
    input_string += '\ndata_comp_%s\n' % residue.resname.strip()
    input_string += '\n%s' % f.getvalue()
    cif_object = iotbx.cif.reader(input_string=input_string).model()
  return md, cif_object

def load_restraint_objects_into_server(model, mon_lib_srv):
  '''
  Load the model's restraint CIF objects (user CIFs, and the CCD objects
  reduce2 attaches) into mon_lib_srv, so that mon_lib_query() finds these
  residues there and does not build a CCD placeholder for them
  (get_h_restraints(): placement-only restraints with library X-H lengths
  and approximate energy types) that would override the user's dictionary.
  '''
  ro = model.get_restraint_objects()
  if ro:
    for fname, cif_obj in ro:
      if cif_obj is not None:
        try:
          mon_lib_srv.process_cif_object(
            cif_object=cif_obj, file_name=fname)
        except Exception:
          pass

def _mon_lib_query_cached(residue, names, mon_lib_srv, cache,
      ccd_message_out=None):
  '''
  mon_lib_query() once per residue name and atom names. The names are in the
  key because they can choose the dictionary: A with O2' is RNA, without it
  DNA. A result with an auto-generated CIF (BGM) is not kept: every residue
  passes its own to with_auto_restraint_object().
  ccd_message_out: stream for the CCD reader's message (None: stdout).
  '''
  key = (residue.resname, tuple(names))
  if key in cache:
    return cache[key], None
  mlq, cif_object = mon_lib_query(residue=residue, mon_lib_srv=mon_lib_srv,
    raise_sorry=False, ccd_message_out=ccd_message_out)
  if cif_object is None:
    cache[key] = mlq
  return mlq, cif_object

def auto_restraint_name(resname):
  '''
  Name of the placeholder dictionary that mon_lib_query() generates from the
  CCD for resname. A monomer library server that processed it records it as
  its source_info, 'file: <path>/auto_<resname>'.
  '''
  return 'auto_%s' % resname

def with_auto_restraint_object(ro, resname, cif_object,
                               auto_restraint_names):
  '''
  New list: the restraint objects ro plus the dictionary that mon_lib_query()
  generated from the CCD for resname, as auto_<resname>. ro is not changed:
  select() and deep_copy() pass the same list to the copy.
  '''
  auto_name = auto_restraint_name(resname)
  if auto_name not in auto_restraint_names:
    auto_restraint_names.append(auto_name)
  return list(ro or []) + [(auto_name, cif_object)]

def add_auto_restraint_object(model, resname, cif_object,
                              auto_restraint_names):
  '''
  Add the restraint dictionary that mon_lib_query() generated from the CCD
  for resname to the model's restraint objects, as auto_<resname>. The model
  gets a new list (see with_auto_restraint_object).
  '''
  model.set_restraint_objects(with_auto_restraint_object(
    model.get_restraint_objects(), resname, cif_object, auto_restraint_names))

def remove_auto_restraint_objects(model, auto_restraint_names):
  '''
  Remove the auto-generated restraint dictionaries from the model's restraint
  objects without unsetting its restraints manager (see
  place_hydrogens.remove_auto_restraint_objects).
  '''
  if not auto_restraint_names: return
  ro = model.get_restraint_objects()
  if not ro: return
  model._restraint_objects = [
    (name, obj) for name, obj in ro
    if name not in auto_restraint_names]

def add_ccd_restraint_objects(model, ccd_message_out=None):
  '''
  For a model that is interpreted outside placement: one mon_lib_query() per
  residue name, as placement does per residue. Residues found only in the CCD
  get placement's CCD-generated restraint objects. Used by reduce2, which
  drops them with remove_auto_restraint_objects() from the model it returns,
  and by validation (clashscore2, undowser2, kinemage dots), also after
  placement, which keeps them for probe2.
  The generated dictionaries are for placing H and for probe2's bond list in
  validation, not for refinement.
  Returns group_args(no_restraints (residue names without restraints, as
  placement's no_H_placed_mlq), auto_restraint_names, auto_restraint_objects
  (the cif objects themselves, for place_hydrogens'
  generated_restraint_objects)).
  ccd_message_out: stream for the CCD reader's message (None: stdout).
  '''
  mon_lib_srv = model.get_mon_lib_srv()
  load_restraint_objects_into_server(model, mon_lib_srv)
  no_restraints = set()
  auto_restraint_names = []
  auto_restraint_objects = []
  seen = set()
  for ag in model.get_hierarchy().atom_groups():
    if ag.resname in seen: continue
    seen.add(ag.resname)
    mlq, cif_object = mon_lib_query(residue=ag, mon_lib_srv=mon_lib_srv,
      raise_sorry=False, ccd_message_out=ccd_message_out)
    if mlq is None:
      no_restraints.add(ag.resname)
    elif cif_object:
      add_auto_restraint_object(model, ag.resname, cif_object,
        auto_restraint_names)
      auto_restraint_objects.append(cif_object)
  return group_args(no_restraints=no_restraints,
    auto_restraint_names=auto_restraint_names,
    auto_restraint_objects=auto_restraint_objects)

# ==============================================================================

def residue_label(atom):
  '''
  'resname chain resseq' of an atom's residue, as in the reports.
  '''
  rg = atom.parent().parent()
  return '%s %s %s' % (atom.parent().resname.strip(),
    rg.parent().id.strip(), rg.resseq.strip())

def atom_group_sites(hierarchy):
  '''
  Before processing, for symmetric_renames().
  :return: {residue_part + altloc: (names, sites)} of every atom_group.
  '''
  parts = residue_parts(hierarchy)
  result = {}
  for ag in hierarchy.atom_groups():
    atoms = ag.atoms()
    result[parts[ag.memory_id()] + (ag.altloc,)] = (
      list(atoms.extract_name()), atoms.extract_xyz())
  return result

def symmetric_renames(sites_before, hierarchy):
  '''
  What flip_symmetric_amino_acids() did in a processing (it returns only a
  count): the pairs of atoms of an atom_group that exchanged their sites,
  within 0.001 A (processing changes sites by ~1e-14 A; partners are > 1 A
  apart). New H of a residue are superposed, so they do not count.
  :param sites_before: atom_group_sites() of the hierarchy before processing.
  :return: [group_args(model, residue, part, label, altloc, pairs)], in model
  order. residue: residue_parts() with the model's id for its index, which
  selecting a model changes. part: residue_parts() as it is, which tells the
  residues of this hierarchy apart also when two models have one id. label:
  'resname chain resseqicode'. pairs: (name, partner name), stripped.
  '''
  tolerance_sq = 1.e-6
  def same(a, b):
    return sum((x - y)**2 for x, y in zip(a, b)) < tolerance_sq
  parts = residue_parts(hierarchy)
  result = []
  for ag in hierarchy.atom_groups():
    part = parts[ag.memory_id()]
    before = sites_before.get(part + (ag.altloc,))
    if before is None: continue
    atoms = ag.atoms()
    sites = atoms.extract_xyz()
    if (before[1].size() == sites.size() and
        flex.max((sites - before[1]).dot()) < tolerance_sq):
      continue
    old = dict(zip(before[0], before[1]))
    new = dict(zip(atoms.extract_name(), sites))
    pairs = []
    done = set()
    for name, site in new.items():
      if name in done or name not in old or same(old[name], site): continue
      for other in new:
        if (other != name and other not in done and other in old and
            same(old[other], site) and same(new[other], old[name])):
          pairs.append((name.strip(), other.strip()))
          done.update((name, other))
          break
    if pairs:
      rg = ag.parent()
      model_id = rg.parent().parent().id.strip()
      result.append(group_args(
        model   = model_id,
        residue = (model_id,) + part[1:],
        part    = part,
        label   = '%s %s %s%s' % (ag.resname.strip(), rg.parent().id.strip(),
          rg.resseq.strip(), rg.icode.strip()),
        altloc  = ag.altloc,
        pairs   = pairs))
  return result

def atoms_not_in_dictionary(model):
  '''
  Heavy atoms whose name is not in their residue's dictionary, in a processed
  model (energy type False; a residue without restraints has ''). Typically a
  dictionary older than the CCD (7a5m 2L5: geostd N4/C12/C11/O4, model
  N/CA/C/O).
  :return: [(residue_label(), [atom names])], in model order.
  '''
  te = getattr(model, '_type_energies', None)
  if te is None: return []
  found, order = {}, []
  for a in model.get_hierarchy().atoms():
    if a.element_is_hydrogen() or te[a.i_seq] not in (False, 'False'):
      continue
    resid = residue_label(a)
    if resid not in found:
      found[resid] = []
      order.append(resid)
    if a.name.strip() not in found[resid]:
      found[resid].append(a.name.strip())
  return [(r, found[r]) for r in order]

def atoms_not_in_dictionary_text(residues, n_h, h_text, h_labels=(),
                                 cap=12):
  '''
  Report of atoms_not_in_dictionary() (placement and reduce2). h_text says
  what happened to the n_h H on them, e.g. 'H atoms on them were not placed'
  (no clause if n_h is 0). At most cap residues are listed, all h_labels.
  '''
  header = '%d residue%s' % (len(residues), 's' if len(residues) > 1 else '')
  if n_h: header += '; %d %s' % (n_h, h_text)
  lines = ['Atom names not in the restraint dictionary of their residue '
    '(dictionary older', 'than the CCD?) - %s:' % header]
  for resid, names in residues[:cap]:
    lines.append(' %s: %s' % (resid, ' '.join(names)))
  if len(residues) > cap:
    lines.append(' (+%d more)' % (len(residues) - cap))
  lines.extend('   ' + label.strip() for label in h_labels)
  resnames = []
  for resid, names in residues:
    if resid.split()[0] not in resnames: resnames.append(resid.split()[0])
  lines.append('Rename these atoms to match the dictionary, or supply a '
    'restraint CIF for %s.' % ', '.join(resnames))
  return '\n'.join(lines)

def get_output_crystal_symmetry(model):
  '''
  Crystal symmetry to write out for a model that is boxed for H placement,
  in the precedence of the model's writer (_figure_out_cs_to_output()): the
  model's unit cell symmetry if set (e.g. the placeholder on a model
  returned by reduce2, also after process()); else its own symmetry; else
  the CRYST1 1 1 1 P 1 placeholder if the input file had a cell record that
  cctbx discards as nonsense (cryo-EM convention); else None. Call before
  process(), which boxes a model that has no symmetry.
  '''
  if model.unit_cell_crystal_symmetry() is not None:
    return model.unit_cell_crystal_symmetry()
  cs = model.crystal_symmetry()
  if (cs is not None) and (cs.unit_cell() is not None):
    return cs
  model_input = model.get_model_input()
  if model_input is None:
    return None
  if hasattr(model_input, 'cif_block'):
    has_cell = '_cell.length_a' in model_input.cif_block
  else:
    has_cell = any(line.startswith('CRYST1')
                   for line in model_input.crystallographic_section())
  if not has_cell:
    return None
  return crystal.symmetry((1, 1, 1, 90, 90, 90), 'P 1')

# ==============================================================================
# H on atoms bound to metals: thiols and selenols (A4), backbone amide N and
# T/U N3 (A5), primary amines, acids, phenols (also enols and N-OH),
# alcohols, O-H bridging two metals, sulfonamide N, azolium N, lactam N

# The metals, and As and Sb, which bind Cys thiolate as As(III) and Sb(III).
# Membership makes an atom a coordination candidate only.
METAL_ELEMENTS = chemical_elements.metals_upper_set() | frozenset(('AS', 'SB'))

# N-H next to these: alkali and alkaline-earth contacts are mostly ionic, with
# no evidence for deprotonation (A5); As and Sb do not count for N-H
NH_METAL_ELEMENTS = METAL_ELEMENTS - frozenset(
  'LI NA K RB CS FR BE MG CA SR BA RA AS SB'.split())

# primary amines next to these (NH3+ has no lone pair, so a bound amine is
# NH2): NH_METAL_ELEMENTS and Mg. Alkali metals and Ca-Ra hardly ever bind
# amine N, and their windows reach N-H...O hydrogen-bond distances; no amine
# on Be is known (A5)
AMINE_METAL_ELEMENTS = NH_METAL_ELEMENTS | frozenset(('MG',))

# acid O-H next to these: METAL_ELEMENTS but the alkali metals, whose
# contacts are ionic and leave the H of an acid (KH2PO4)
ACID_METAL_ELEMENTS = METAL_ELEMENTS - frozenset('LI NA K RB CS FR'.split())

# phenols (also enols and N-OH) bound to these lose their H: Al, Sc, Ti, V,
# Cr, Fe, Ga, Y, Zr, In, Hf, Bi, the lanthanides and Th, U, Pu, Am and Cm,
# and Mn, Co, Ni, Cu, Zn, Cd, Mo and W, on which a phenol or hydroxamate O
# bonded inside the window is deprotonated in small-molecule structures (Pm,
# Am and Cm by analogy, without data); not the alkali and alkaline-earth
# metals (Mg only for a chelate: phenol_metal_sites), nor Bk and Cf, whose
# cctbx covalent radii (0.84, 0.76 A) put no O in reach
PHENOLATE_METAL_ELEMENTS = METAL_ELEMENTS & frozenset((
  'AL SC TI V CR MN FE CO NI CU ZN GA Y ZR MO CD IN HF W BI TH U PU '
  'AM CM LA CE PR ND PM SM EU GD TB DY HO ER TM YB LU').split())

# a catechol chelating one of these keeps one O-H (phenol_metal_sites): the
# metals with a common +2 state here (an Fe(II) catechol is usually a
# monoanion); on the others a chelated catechol is a dianion, as on an Fe
# that the model shows to be Fe(III) (phenol_metal_sites._fe3())
CATECHOL_MONOANION_METALS = METAL_ELEMENTS & frozenset(
  'MG MN FE CO NI CU ZN CD'.split())

# alcohols bound to these (within ALKOXIDE_METAL_WINDOW) lose their H:
# Ti(IV), Zr(IV), Hf(IV), V(IV/V) and Mo and W (IV-VI)
ALKOXIDE_METAL_ELEMENTS = METAL_ELEMENTS & frozenset(
  'TI ZR HF V MO W'.split())

# images of one metal atom closer than this are one metal site
METAL_SITE_IMAGE_DISTANCE = 2.0

# X-metal window around the sum of the cctbx covalent radii (provisional: it
# covers every S- and N-metal contact of the A4 B0 and A5 models; Ni, Co,
# Cd, Hg untested for S). Se: Se-Mo 2.19-2.99, Se-W 2.27-3.07 A; Sec in
# formate dehydrogenases 2.41-2.59 A
THIOL_METAL_WINDOW = (-0.55, 0.25)

# acid O-metal window: it covers the first shell of carboxylate O on metals
# in X-ray entries at 1.5 A or better, bidentate carboxylates included
# (Harding 2006, Acta Cryst. D62, 678). Also for a phenol, enol or N-OH O
# shared by two metals, which carries no H up to it in small-molecule
# structures (a phenol O on one metal does, past THIOL_METAL_WINDOW), and
# for sulfonamide N, lactam N and thymine/uracil N3 (metal_nh_sites). The
# H of a catechol O past THIOL_METAL_WINDOW but within it of an Fe taken as
# Fe(III) is listed, not removed (phenol_metal_sites)
ACID_METAL_WINDOW = (-0.55, 0.55)

# alcohol O-metal window for ALKOXIDE_METAL_ELEMENTS: in small-molecule
# structures it holds 1026 of 1051 alkoxides on one of these metals (Mo 37
# of 47) and 8 of 95 bonded neutral alcohols (Ti 2.05 and 2.08, V 2.02, Zr
# 2.20 A, and one entry with four H misplaced at 1.80 A on V); a shorter
# window misses more alkoxides than it spares alcohols. Homocitrate on the
# Mo of FeMo-co (2.16-2.18 A) lies beyond it
ALKOXIDE_METAL_WINDOW = (-0.55, -0.15)

THIOL_H_SUPPLIED_NOTE = ('kept as supplied; thiols bound to metals are usually '
  'deprotonated')
SELENOL_H_SUPPLIED_NOTE = ('kept as supplied; selenols bound to metals are '
  'usually deprotonated')

ACID_H_SUPPLIED_NOTE = ('kept as supplied; acids bound to metals are '
  'deprotonated')

PHENOL_H_SUPPLIED_NOTE = ('kept as supplied; phenols, enols and N-OH bound to '
  'metals are usually deprotonated')

ALKOXIDE_H_SUPPLIED_NOTE = ('kept as supplied; alcohols bound to Ti, Zr, Hf, '
  'V, Mo or W are usually deprotonated')

BRIDGING_H_SUPPLIED_NOTE = ('kept as supplied; O-H bridging two metals are '
  'usually deprotonated')

METAL_NH_SUPPLIED_NOTE = ('kept as supplied; backbone amide N, '
  'thymine/uracil N3, sulfonamide, azolium and lactam N bound to metals are '
  'usually deprotonated')

# thymine/uracil residues whose N3 carries H3
THYMINE_URACIL = frozenset(('DT', 'T', 'U', 'DU'))

def _atom_element(atom):
  e = atom.element.strip().upper()
  if not e:
    e = (atom.determine_chemical_element_simple() or '').strip().upper()
  return e

def _atom_label(atom):
  return atom.id_str().replace('pdb=', '').replace('"', '').strip()

def _covalent_radius(element):
  try:
    return covalent_radii.table(element.title()).radius()
  except (RuntimeError, ValueError):
    return None

def contact_symmetry(crystal_symmetry):
  '''
  The symmetry for contacts across symmetry: None without a cell or with the
  CRYST1 1 1 1 P 1 placeholder.
  '''
  cs = crystal_symmetry
  if (cs is None or cs.unit_cell() is None or cs.space_group_info() is None):
    return None
  if all(abs(x - 1) < 1.e-3 for x in cs.unit_cell().parameters()[:3]):
    return None
  return cs

def symmetry_copies(hierarchy, crystal_symmetry, distance=3.6):
  '''
  Symmetry copies of the residue groups within distance of each model, for
  the Optimizer's symmetryCopies (reduce2 and
  mmtbx.hydrogens.place_and_optimize_hydrogens()).

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    the model with its H, as the Optimizer gets it
  crystal_symmetry : cctbx.crystal.symmetry or None
    the input's own symmetry (before any box); passed through
    contact_symmetry()
  distance : float
    copies of residue groups with an atom within this distance (A)

  Returns
  -------
  group_args(crystal_symmetry, models {model index: [(copy atom, original
  atom, rt_mx)]}, hierarchies (the copies' atoms belong to them)), or None
  without a cell or with the CRYST1 1 1 1 placeholder
  '''
  cs = contact_symmetry(crystal_symmetry)
  if cs is None:
    return None
  models = {}
  hierarchies = []
  for mi, myModel in enumerate(hierarchy.models()):
    # sym_equiv_residue_groups() takes one model
    if hierarchy.models_size() == 1:
      single = hierarchy
    else:
      single = iotbx.pdb.hierarchy.root()
      single.append_model(myModel.detached_copy())
    originals = myModel.atoms()
    models[mi] = []
    for entry in single.sym_equiv_residue_groups(cs, distance):
      hierarchies.append(entry.hierarchy)
      for k, c in zip(entry.i_seqs, entry.hierarchy.atoms()):
        models[mi].append((c, originals[k], entry.rt_mx))
  return group_args(crystal_symmetry=cs, models=models, hierarchies=hierarchies)

def _compatible(a, b):
  alt_a, alt_b = a.parent().altloc, b.parent().altloc
  return alt_a == '' or alt_b == '' or alt_a == alt_b

def _residue_atom(atom):
  # one atom whatever its altloc copy: (residue_group, name)
  return (atom.parent().parent().memory_id(), atom.name)

def _one_heavy_neighbour(atoms, heavy, i_x, h):
  '''
  The non-metal heavy neighbour of atom i_x in the conformer of H h if there
  is exactly one (counted by residue and atom name), else None.
  '''
  nb = [j for j in heavy.get(i_x, []) if _compatible(atoms[j], h)]
  names = set(_residue_atom(atoms[j]) for j in nb)
  if len(names) != 1: return None
  return nb[0]

def metal_contact_pairs(sites, elements, parents, metals, crystal_symmetry,
                        model_index=None, window=THIOL_METAL_WINDOW):
  """
  The geometric X-metal contacts of metal_h_sites, also used before the
  model is processed (place_n_terminal_propeller()), so both agree: pairs
  (i_x, i_m, rt) of a parent i_x and a metal i_m (indices into sites and
  elements) within window of the summed cctbx covalent radii, across
  crystal_symmetry (None: no symmetry, rt the identity), in the same MODEL
  (model_index; None: all in one).
  """
  result = []
  if not parents or not metals: return result
  subset = list(parents) + list(metals)
  max_cut = max(_covalent_radius(elements[i]) for i in parents) + \
    max(_covalent_radius(elements[i]) for i in metals) + window[1]
  xyz = flex.vec3_double([sites[i] for i in subset])
  n_parents = len(parents)
  for x, y, rt, d in crystal.pairs_within(xyz, max_cut, crystal_symmetry,
      i_seqs=range(n_parents)):
    if y < n_parents: continue
    i_x, i_m = subset[x], subset[y]
    if (model_index is not None and
        model_index[i_x] != model_index[i_m]): continue
    r = _covalent_radius(elements[i_x]) + _covalent_radius(elements[i_m])
    if not (r + window[0] <= d <= r + window[1]):
      continue
    result.append((i_x, i_m, rt))
  return result

class metal_h_sites(object):
  '''
  X-metal contacts of the H-carrying atoms X that a subclass selects in a
  processed model, and the protonation verdict for each H site on them.

  Candidates (subclass, _candidates()): (i_x, i_h, judged); judged False
  gives contacts only (reported). Heavy neighbours come from the bond
  restraints, not counting metals or metal-coordination proxies.
  Contacts: bond proxies with origin "metal coordination" (simple and asu), and
  atoms of self.metals within the window of X (_window(), self.window unless
  a subclass sets one per atom) of the summed cctbx covalent radii; same
  MODEL; across crystal_symmetry (None: no symmetry).
  Verdict per H site, from the contacts _site_contacts() selects (those of
  the atoms _contact_atoms() gives: X unless a subclass adds others), with
  the metals of a compatible conformer (blank or the same altloc) with
  occupancy > 0. One metal site is a connected component of the images of
  one metal atom (one name in one residue_group), with an edge between two
  images closer than METAL_SITE_IMAGE_DISTANCE, whatever the symmetry
  operator; its coverage is the sum of the occupancies of its distinct
  altlocs (an altloc counted once), and the coverage that _coverage()
  selects (the largest) is compared with the population the H site
  represents: X's occupancy if the H is blank or X is in the H's altloc; for
  a blank X and an H in altloc X, the occupancy of the heavy atoms of
  conformer X.
    self.covered coverage >= population (1.e-6)
    unresolved   coverage < population; the H's group has no heavy atoms
                 (metal_nh_sites: and no heavy neighbour of X in its altloc);
                 the heavy atoms of conformer X differ in occupancy
    not counted  no such metal (incompatible altloc, occupancy 0), or
                 _coverage() selects none

  contacts: group_args(i_x, i_metal, sym_op, image, distance, evidence)
  h_sites:  group_args(i_h, i_x, verdict, reason, population, coverage,
                       i_metal (of the site _coverage() selects),
                       contacts, proxy,
                       sites: group_args(key, contacts, occ by altloc))
  reported: group_args(i_h, i_x, contacts) of the candidates not judged,
            with counted contacts, and of the sites prefer_kept() moves here
  '''
  metals = METAL_ELEMENTS
  window = THIOL_METAL_WINDOW
  covered = None
  state = None

  def _candidates(self, atoms, elements, heavy, h_on):
    raise NotImplementedError

  def _contact_atoms(self, i_x, i_h):
    # the atoms whose metal contacts are found for the H site i_h on i_x
    return [i_x]

  def _site_contacts(self, i_x, i_h, by_x):
    # the contacts (by_x: by atom) that decide the H site i_h on atom i_x
    contacts = []
    for j in self._contact_atoms(i_x, i_h):
      contacts += by_x.get(j, [])
    return contacts

  def _window(self, i_x):
    # the contact window of the H-carrying atom i_x
    return self.window

  def prefer_kept(self, kept):
    '''
    Let the verdicts agree with the H that stay anyway; a subclass may move
    its verdicts or move a site to reported, none by default.

    Parameters
    ----------
    kept : callable
      kept(site) is True when the H of site (one of h_sites or of reported)
      stays whatever its verdict, as a supplied H does.
    '''
    return

  def _coverage(self, sites):
    # (coverage, i_metal) that decides the verdict, from the metal sites of
    # an H site: the largest site; None: not counted
    return max((sum(site.occ.values()), min(c.i_metal for c in site.contacts))
               for site in sites)

  def __init__(self, model, crystal_symmetry=None):
    self.contacts = []
    self.h_sites = []
    self.reported = []
    hierarchy = model.get_hierarchy()
    atoms = hierarchy.atoms()
    self.atoms = atoms
    elements = [_atom_element(a) for a in atoms]
    model_index = {}
    for i_model, m in enumerate(hierarchy.models()):
      for a in m.atoms(): model_index[a.i_seq] = i_model
    grm = model.get_restraints_manager().geometry
    sites_cart = model.get_sites_cart()
    simple, asu = grm.get_all_bond_proxies(sites_cart=sites_cart)
    metal_origin = linking_class().get_origin_id('metal coordination')
    asu_mappings = None
    if asu.size() > 0:
      asu_mappings = grm.pair_proxies().bond_proxies.asu_mappings()
    is_h = lambda i: elements[i] in ('H', 'D')
    heavy, h_on, proxied = {}, {}, {}
    def add(i, j, origin_id, rt_mx_ji):
      for x, y, rt in ((i, j, rt_mx_ji), (j, i, rt_mx_ji.inverse())):
        if origin_id == metal_origin:
          proxied.setdefault(x, []).append((y, rt))
        elif is_h(y):
          h_on.setdefault(x, []).append(y)
        elif not is_h(x) and elements[y] not in METAL_ELEMENTS:
          heavy.setdefault(x, []).append(y)
    for p in simple:
      add(p.i_seqs[0], p.i_seqs[1], p.origin_id, sgtbx.rt_mx())
    for p in asu:
      add(p.i_seq, p.j_seq, p.origin_id, asu_mappings.get_rt_mx_ji(pair=p))
    candidates = self._candidates(atoms, elements, heavy, h_on)
    if not candidates: return
    parents = set()
    for i_x, i_h, judged in candidates:
      parents.update(self._contact_atoms(i_x, i_h))
    parents = sorted(parents)
    # contacts: proxies, then geometric; one per metal image
    working_cs = model.crystal_symmetry()
    by_x = {}
    def image_of(i_m, rt, cs):
      if rt.is_unit_mx(): return matrix.col(atoms[i_m].xyz)
      uc = cs.unit_cell()
      return matrix.col(uc.orthogonalize(rt * uc.fractionalize(atoms[i_m].xyz)))
    def record(i_x, i_m, rt, cs, evidence):
      image = image_of(i_m, rt, cs)
      for c in by_x.setdefault(i_x, []):
        if c.i_metal == i_m and (c.image - image).length() < 0.01: return
      c = group_args(i_x = i_x, i_metal = i_m, sym_op = str(rt), image = image,
        distance = (image - matrix.col(atoms[i_x].xyz)).length(),
        evidence = evidence)
      by_x[i_x].append(c)
      self.contacts.append(c)
    for i_x in parents:
      for i_m, rt in proxied.get(i_x, []):
        if elements[i_m] not in self.metals: continue
        record(i_x, i_m, rt, working_cs, 'metal coordination proxy')
    metals = [i for i, e in enumerate(elements) if e in self.metals
              and _covalent_radius(e) is not None]
    by_window = {}
    for i_x in parents:
      by_window.setdefault(self._window(i_x), []).append(i_x)
    for window in sorted(by_window):
      for i_x, i_m, rt in metal_contact_pairs([a.xyz for a in atoms],
          elements, by_window[window], metals, crystal_symmetry, model_index,
          window=window):
        record(i_x, i_m, rt, crystal_symmetry, 'geometric')
    # verdicts
    for i_x, i_h, judged in candidates:
      h_atom, x_atom = atoms[i_h], atoms[i_x]
      alt = h_atom.parent().altloc
      population, why = None, ''
      if alt == '' or x_atom.parent().altloc == alt:
        population = x_atom.occ
      else:
        occ = [a.occ for ag in x_atom.parent().parent().atom_groups()
               if ag.altloc == alt for a in ag.atoms() if not is_h(a.i_seq)]
        if not occ:
          occ = self._partner_occupancies(atoms, heavy, i_x, alt)
        if not occ:
          why = 'altloc group without heavy atoms'
        elif max(occ) - min(occ) > 1.e-6:
          why = 'heavy atoms of conformer %s differ in occupancy' % alt
        else:
          population = occ[0]
      sites, counted, reasons = [], [], []
      for c in self._site_contacts(i_x, i_h, by_x):
        m = atoms[c.i_metal]
        if not _compatible(m, h_atom):
          reasons.append('%s: altloc %s, H in %s' % (_atom_label(m),
            m.parent().altloc, alt))
          continue
        if not _compatible(m, atoms[c.i_x]):
          reasons.append('%s: altloc %s, %s in %s' % (_atom_label(m),
            m.parent().altloc, atoms[c.i_x].name.strip(),
            atoms[c.i_x].parent().altloc))
          continue
        if m.occ <= 0:
          reasons.append('%s: occupancy 0' % _atom_label(m))
          continue
        counted.append(c)
      if not judged:
        if counted:
          self.reported.append(group_args(i_h = i_h, i_x = i_x,
            contacts = counted))
        continue
      # metal sites: connected components of the images of one metal atom,
      # an edge between images closer than METAL_SITE_IMAGE_DISTANCE
      # (union-find, so the order of the contacts does not matter)
      key = lambda c: (atoms[c.i_metal].parent().parent().memory_id(),
                       atoms[c.i_metal].name)
      root = list(range(len(counted)))
      def find(k):
        while root[k] != k:
          root[k] = root[root[k]]
          k = root[k]
        return k
      for k, c in enumerate(counted):
        for l in range(k):
          if (key(c) == key(counted[l]) and (c.image - counted[l].image).length()
              < METAL_SITE_IMAGE_DISTANCE):
            root[find(k)] = find(l)
      components = {}
      for k, c in enumerate(counted):
        components.setdefault(find(k), []).append(c)
      for k in sorted(components):
        site = group_args(key = key(components[k][0]),
          contacts = components[k], occ = {})
        for c in components[k]:
          site.occ[atoms[c.i_metal].parent().altloc] = atoms[c.i_metal].occ
        sites.append(site)
      proxy = any(c.evidence != 'geometric' for c in counted)
      i_metal, best = None, None
      if counted:
        best = self._coverage(sites)
      if best is None:
        verdict, coverage, reason = 'not counted', 0., '; '.join(reasons)
      else:
        coverage, i_metal = best
        if population is None:
          verdict, reason = 'unresolved', why
        elif coverage >= population - 1.e-6:
          verdict, reason = self.covered, ''
        else:
          verdict, reason = 'unresolved', 'coverage below population'
      self.h_sites.append(group_args(i_h = i_h, i_x = i_x, verdict = verdict,
        reason = reason, population = population, coverage = coverage,
        i_metal = i_metal, contacts = counted, proxy = proxy, sites = sites))

  def _partner_occupancies(self, atoms, heavy, i_x, alt):
    # population of an H in an atom group without heavy atoms: none by default
    return []

  def contact_text(self, c):
    a = self.atoms
    return '%s - %s %.2f A%s (%s)' % (_atom_label(a[c.i_x]),
      _atom_label(a[c.i_metal]), c.distance,
      '' if c.sym_op == 'x,y,z' else ' sym ' + c.sym_op, c.evidence)

  def unresolved_message(self, site):
    a = self.atoms
    h, x = a[site.i_h], a[site.i_x]
    if site.population is None:
      return ('%s: the population of %s is unknown (%s). %s was added using '
        'the default %s state; review this site.' % (_atom_label(h),
        h.name.strip(), site.reason, h.name.strip(), self.state))
    alt = h.parent().altloc
    what = x.name.strip() if alt == '' else '%s conformer %s' % (
      x.name.strip(), alt)
    metal = a[site.i_metal]
    return ('%s: %s occupancy %.2f exceeds coordinating %s occupancy %.2f. '
      'Protonation may differ between bound and unbound populations. %s was '
      'added using the default %s state; review this site.' % (
      _atom_label(h), what, site.population, metal.name.strip(),
      site.coverage, h.name.strip(), self.state))

class thiol_metal_sites(metal_h_sites):
  '''
  Thiols bound to metals (A4). Thiol: an S with exactly one non-metal heavy
  neighbour (counted by residue and atom name, so altloc copies count once)
  in the bond restraints of the H site's conformer, carrying that H. Covered:
  thiolate.
  '''
  covered = 'thiolate'
  state = 'thiol'
  element = 'S'

  def _candidates(self, atoms, elements, heavy, h_on):
    candidates = []
    for i_s, hs in h_on.items():
      if elements[i_s] != self.element: continue
      for i_h in hs:
        if _one_heavy_neighbour(atoms, heavy, i_s, atoms[i_h]) is not None:
          candidates.append((i_s, i_h, True))
    return candidates

class selenol_metal_sites(thiol_metal_sites):
  '''
  Selenols bound to metals: as thiol_metal_sites, for an Se that carries an
  H in the bond restraints (Sec SE, not MSE's). Covered: selenolate.
  '''
  covered = 'selenolate'
  state = 'selenol'
  element = 'SE'

def has_selenium(hierarchy):
  '''
  Whether the model has an Se: without one, selenol_metal_sites() finds
  nothing. Not narrower: placement checks before riding H gives new H their
  coordinates.
  '''
  return any(_atom_element(a) == 'SE' for a in hierarchy.atoms())

def _oxoacid_centre(atoms, elements, heavy, h_on, i_x, i_o, h):
  '''
  Whether atom i_x, the heavy neighbour of O i_o that carries H h, is the
  centre of an acid group: a C, P or S bonded to another O that has no other
  heavy neighbour and no H, in the conformer of h. A C must have three
  neighbours (H counted). As is in METAL_ELEMENTS, so not a centre.
  '''
  if elements[i_x] not in ('C', 'P', 'S'): return False
  nb = {}
  for j in heavy.get(i_x, []) + h_on.get(i_x, []):
    if _compatible(atoms[j], h): nb[_residue_atom(atoms[j])] = j
  if elements[i_x] == 'C' and len(nb) != 3:
    return False
  for j in nb.values():
    if elements[j] != 'O': continue
    if _residue_atom(atoms[j]) == _residue_atom(atoms[i_o]): continue
    others = set(_residue_atom(atoms[l]) for l in heavy.get(j, [])
                 if _compatible(atoms[l], h))
    hs = [l for l in h_on.get(j, []) if _compatible(atoms[l], h)]
    if len(others) == 1 and not hs:
      return True
  return False

def _acid_group_o(atoms, elements, heavy, h_on, i_x, i_o, h):
  '''
  The O of the acid group at centre i_x, in the conformer of H h on O i_o:
  (group, with_h), the O bonded to i_x and to no other heavy atom, i_o
  first, and those of them that carry an H.
  '''
  group, with_h = [i_o], [i_o]
  for j in heavy.get(i_x, []):
    if elements[j] != 'O' or not _compatible(atoms[j], h): continue
    if _residue_atom(atoms[j]) == _residue_atom(atoms[i_o]): continue
    others = set(_residue_atom(atoms[l]) for l in heavy.get(j, [])
                 if _compatible(atoms[l], h))
    if len(others) != 1: continue
    group.append(j)
    if [l for l in h_on.get(j, []) if _compatible(atoms[l], h)]:
      with_h.append(j)
  return group, with_h

class acid_metal_sites(metal_h_sites):
  '''
  Acids bound to metals.

  An O carrying H whose one non-metal heavy neighbour is an acid centre
  (_oxoacid_centre(): carboxylic and carbonic acids, and the oxoacids of P
  and S with a P=O or S=O) in the bond restraints of the H site's conformer.
  Covered: deprotonated. Metals: ACID_METAL_ELEMENTS, within
  ACID_METAL_WINDOW.
  Contacts and verdicts as in metal_h_sites, from the O of the group
  (_acid_group_o()); neutral: every O of the group but one carries an H.
    S oxoacid             every H of the group goes (pKa below 2)
    neutral C or P acid   the H of every bound O-H goes, and each metal on
                          an O without H takes one H: that of the O-H
                          nearest it, an O-H with a metal first (first pKa
                          below 5)
    C or P acid anion     the H of a bound O only (bicarbonate, a phosphate
                          monoanion: pKa 6 to 10)

  Parameters
  ----------
  model : mmtbx.model.manager
    The processed model.
  crystal_symmetry : cctbx.crystal.symmetry, optional
    The symmetry of the contacts; None: no symmetry.
  '''
  covered = 'deprotonated'
  state = 'acid'
  window = ACID_METAL_WINDOW
  metals = ACID_METAL_ELEMENTS

  def _candidates(self, atoms, elements, heavy, h_on):
    candidates = []
    # the O whose contacts are found, and the O-H of a neutral C or P acid
    # group, by H site
    self._group_o, self._neutral_oh = {}, {}
    for i_o, hs in h_on.items():
      if elements[i_o] != 'O': continue
      for i_h in hs:
        i_x = _one_heavy_neighbour(atoms, heavy, i_o, atoms[i_h])
        if i_x is None or not _oxoacid_centre(atoms, elements, heavy, h_on,
            i_x, i_o, atoms[i_h]):
          continue
        candidates.append((i_o, i_h, True))
        group, with_h = _acid_group_o(atoms, elements, heavy, h_on, i_x, i_o,
          atoms[i_h])
        n_o = len(set(_residue_atom(atoms[j]) for j in group))
        n_oh = len(set(_residue_atom(atoms[j]) for j in with_h))
        if elements[i_x] != 'S' and n_oh == n_o - 1:
          self._neutral_oh[(i_o, i_h)] = with_h
        elif elements[i_x] != 'S':
          group = [i_o]
        self._group_o[(i_o, i_h)] = group
    return candidates

  def _contact_atoms(self, i_x, i_h):
    return self._group_o[(i_x, i_h)]

  def _site_contacts(self, i_x, i_h, by_x):
    with_h = self._neutral_oh.get((i_x, i_h))
    if with_h is None:
      return metal_h_sites._site_contacts(self, i_x, i_h, by_x)
    # only the metals that count for this H: its conformer and that of the
    # O, occupancy > 0
    h = self.atoms[i_h]
    counted = {}
    for j in self._group_o[(i_x, i_h)]:
      counted[j] = [c for c in by_x.get(j, [])
        if _compatible(self.atoms[c.i_metal], h)
        and _compatible(self.atoms[c.i_metal], self.atoms[j])
        and self.atoms[c.i_metal].occ > 0]
    bare = []
    for j in self._group_o[(i_x, i_h)]:
      if j not in with_h: bare += counted[j]
    own = by_x.get(i_x, [])
    if not bare: return own
    # each metal on an O without H takes one H: that of the O-H nearest it,
    # an O-H with a metal first; a tie goes to the first O in atom order,
    # the same for every H of the group
    takers = [j for j in with_h if counted[j]]
    if not takers: takers = with_h
    taken = []
    for c in bare:
      nearest, shortest = None, None
      for j in takers:
        d = (c.image - matrix.col(self.atoms[j].xyz)).length()
        if shortest is None or (d, j) < (shortest, nearest):
          nearest, shortest = j, d
      if nearest == i_x: taken.append(c)
    return own + taken

  def unresolved_message(self, site):
    # an H decided through another O of its group names that contact
    text = metal_h_sites.unresolved_message(self, site)
    other = [self.contact_text(c) for c in site.contacts
             if c.i_metal == site.i_metal and c.i_x != site.i_x]
    if not other: return text
    return f"{text} Contact on another O of the group: {'; '.join(other)}."

class phenol_metal_sites(metal_h_sites):
  '''
  Phenols bound to metals.

  Phenol: an O with exactly one non-metal heavy neighbour (counted by
  residue and atom name) in the bond restraints of the H site's conformer,
  carrying that H: a C in a double, triple, aromatic or delocalized bond
  (_unsaturated_atoms(); also enols; acids are left to acid_metal_sites), or
  an N in such a bond or bonded to such an atom (hydroxamic acids, N-hydroxy
  heterocycles). Covered: phenolate. Metals: PHENOLATE_METAL_ELEMENTS, and Mg
  for a phenol, enol or N-OH whose O chelates it with a keto, enol, phenol,
  amide or ester O (not an acid) or an N 3 or 4 bonds away, with occupancy
  > 0 and in a conformer of the O, its H and the Mg, a 5- or 6-membered
  chelate ring (in small-molecule structures a phenol or enol O
  chelating Mg with a keto, enol, phenol or N partner carries no H; amide and
  ester O count alike, as carbonyl donors).
  Contacts and verdicts as in metal_h_sites; for two O-H of one catechol
  (their C bonded to each other) on one site of a metal of
  CATECHOL_MONOANION_METALS, the H on the shorter bond is covered and the
  other unresolved, unless only the H on the shorter bond stays anyway
  (prefer_kept()): a catechol on Fe(II) or Mn(II) is usually a monoanion, on
  Fe(III) or Ti(IV) a dianion. An Fe is taken as Fe(III), with both H covered
  (_fe3()), when it has a charge of 3+ in each of its alternate conformations
  or when two or more catechols are on it (each populated, with a covered
  O-H, in one conformer of the H), unless it has a charge of 2+ or the
  residue name FE2 in one of them (in 137 PDB entries with a catechol
  chelating an Fe, no Fe of an Fe(II) enzyme has a second catechol). The H
  of a catechol O past the window is unresolved when the O is within
  ACID_METAL_WINDOW of a metal site with a covered O-H and every such site
  is an Fe taken as Fe(III): it stays and is listed, unless it stays anyway
  (prefer_kept()).

  Parameters
  ----------
  model : mmtbx.model.manager
    The processed model.
  crystal_symmetry : cctbx.crystal.symmetry, optional
    The symmetry of the contacts; None: no symmetry.
  '''
  metals = PHENOLATE_METAL_ELEMENTS | frozenset(('MG',))
  covered = 'phenolate'
  state = 'phenol'

  def __init__(self, model, crystal_symmetry=None):
    self._mon_lib_srv = model.get_mon_lib_srv()
    self._unsaturated = {}
    self._phenol_c = {}
    self._phenol_o = {}
    self._heavy = {}
    self._catechol_o = set()
    self._far = {}
    metal_h_sites.__init__(self, model, crystal_symmetry)
    self._catechols()

  def _window(self, i_x):
    # a catechol O is also looked for past the window (_site_contacts())
    if i_x in self._catechol_o: return ACID_METAL_WINDOW
    return self.window

  def _site_contacts(self, i_x, i_h, by_x):
    # Mg counts only for a phenol, enol or N-OH whose O chelates it. A
    # geometric contact past the window (a catechol O, _window()) does not
    # count; _catechols() gets it from _far
    contacts = []
    for c in metal_h_sites._site_contacts(self, i_x, i_h, by_x):
      e = _atom_element(self.atoms[c.i_metal])
      if (c.evidence == 'geometric' and c.distance >
          _covalent_radius('O') + _covalent_radius(e) + self.window[1]):
        self._far.setdefault(i_h, []).append(c)
      elif e != 'MG' or self._chelates(c, i_h):
        contacts.append(c)
    return contacts

  def _chelates(self, c, i_h):
    # a chelate donor 3 or 4 bonds from the O of contact c (a 5- or
    # 6-membered chelate ring), with occupancy > 0 and in a conformer of the
    # O, the H i_h and the metal, lies within the window of its metal image
    a = self.atoms
    x, h, m = a[c.i_x], a[i_h], a[c.i_metal]
    r_metal = _covalent_radius(_atom_element(m))
    for i_p, n in self._bonds_from(c.i_x, 4).items():
      p = a[i_p]
      if (n < 3 or p.occ <= 0 or not _compatible(p, x) or
          not _compatible(p, h) or not _compatible(p, m) or
          not self._chelate_donor(i_p)):
        continue
      r = r_metal + _covalent_radius(_atom_element(p))
      if (r + self.window[0] <= (matrix.col(p.xyz) - c.image).length() <=
          r + self.window[1]):
        return True
    return False

  def _bonds_from(self, i0, depth):
    # {i_seq: bonds} of the heavy atoms up to depth bonds from atom i0
    result = {i0: 0}
    frontier = [i0]
    for n in range(1, depth + 1):
      found = []
      for i in frontier:
        for j in self._heavy.get(i, []):
          if j not in result:
            result[j] = n
            found.append(j)
      frontier = found
    return result

  def _chelate_donor(self, i):
    # an N, or an O whose one heavy neighbour is a C in a multiple bond with
    # no other O of an acid group, protonated or not (keto, enol, phenol,
    # amide, ester; not an acid)
    a = self.atoms
    e = _atom_element(a[i])
    if e == 'N': return True
    if e != 'O': return False
    i_c = _one_heavy_neighbour(a, self._heavy, i, a[i])
    if i_c is None or _atom_element(a[i_c]) != 'C': return False
    group = _acid_group_o(a, self._elements, self._heavy, self._h_on, i_c, i,
      a[i])[0]
    return self._in_multiple_bond(a[i_c]) and len(group) == 1

  def _catechol_unit(self, i_o):
    # the phenol O of the catechol of O i_o: their C are bonded (three O for
    # a pyrogallol); i_o alone for a lone phenol
    group, todo = set([i_o]), [i_o]
    while todo:
      c = self._phenol_c.get(todo.pop())
      for i_c in self._heavy.get(c, []):
        for j in self._phenol_o.get(i_c, []):
          if j not in group:
            group.add(j)
            todo.append(j)
    return frozenset(group)

  def _on_site(self, contacts, site):
    # whether one of contacts is on the metal site (its contacts: one per
    # alternate conformation and image of the metal)
    for c in contacts:
      for d in site.contacts:
        if (c.i_metal == d.i_metal and
            (c.image - d.image).length() < METAL_SITE_IMAGE_DISTANCE):
          return True
    return False

  def _count_catechols(self, covered, site, h):
    # the number of populated catechols with a covered O-H on the metal
    # site in one conformer of the H h (the largest, for an H in all)
    a = self.atoms
    by_altloc = {}
    for u in covered:
      if a[u.i_x].occ <= 0 or not _compatible(a[u.i_h], h): continue
      if not self._on_site(u.contacts, site): continue
      catechol = self._catechol_unit(u.i_x)
      if len(catechol) > 1:
        by_altloc.setdefault(a[u.i_h].parent().altloc, set()).add(catechol)
    in_all = by_altloc.pop('', set())
    result = len(in_all)
    for catechols in by_altloc.values():
      result = max(result, len(in_all | catechols))
    return result

  def _fe3(self, covered, site, h):
    # whether the model shows the metal site to be Fe(III): the Fe has a
    # charge of 3+ in each of its alternate conformations, or two or more
    # catechols are on it; not where it has a charge of 2+ or the residue
    # name FE2 in one of them
    a = self.atoms
    charged = True
    for i in set(c.i_metal for c in site.contacts):
      m = a[i]
      if _atom_element(m) != 'FE': return False
      if m.charge_as_int() == 2 or m.parent().resname.strip() == 'FE2':
        return False
      if m.charge_as_int() != 3: charged = False
    return charged or self._count_catechols(covered, site, h) >= 2

  def _catechols(self):
    # two covered O-H of one catechol on one site of a metal of
    # CATECHOL_MONOANION_METALS: the H on the longer bond becomes unresolved,
    # unless every metal site the two O share is an Fe that _fe3() takes as
    # Fe(III). The H of a catechol O past the window (_far) becomes
    # unresolved when every metal site with a covered O-H that the O is on
    # is such an Fe
    covered = [s for s in self.h_sites if s.verdict == self.covered]
    for s in covered:
      for t in covered:
        if t is s or s.verdict != self.covered or t.verdict != self.covered:
          continue
        c_s = self._phenol_c.get(s.i_x)
        if c_s is None or self._phenol_c.get(t.i_x) not in self._heavy.get(
            c_s, []):
          continue
        if not _compatible(self.atoms[s.i_h], self.atoms[t.i_h]): continue
        shared = None
        for cs in s.contacts:
          for ct in t.contacts:
            if (shared is None and cs.i_metal == ct.i_metal and
                (cs.image - ct.image).length() < METAL_SITE_IMAGE_DISTANCE):
              shared = (cs, ct)
        if shared is None: continue
        cs, ct = shared
        if (_atom_element(self.atoms[cs.i_metal]) not in
            CATECHOL_MONOANION_METALS):
          continue
        fe3 = True
        for site in s.sites:
          if self._on_site(t.contacts, site) and not self._fe3(covered, site,
              self.atoms[s.i_h]):
            fe3 = False
        if fe3: continue
        near, far = s, t
        if (ct.distance, t.i_x) < (cs.distance, s.i_x): near, far = t, s
        far.verdict, far.reason = 'unresolved', 'catechol'
        far.i_metal, far.partner, far.near = cs.i_metal, near.i_x, near
    for f in self.h_sites:
      if f.verdict != 'not counted': continue
      h = self.atoms[f.i_h]
      on, fe3 = [], True
      for c in self._far.get(f.i_h, []):
        if not _compatible(self.atoms[c.i_metal], h): continue
        for u in covered:
          for site in u.sites:
            if not self._on_site([c], site): continue
            on.append(c)
            if not self._fe3(covered, site, h): fe3 = False
      if on and fe3:
        f.verdict, f.reason = 'unresolved', 'catechol O past the window'
        f.i_metal, f.contacts = on[0].i_metal, [on[0]]

  def prefer_kept(self, kept):
    '''
    Of a catechol pair, an H that stays anyway is the one kept and the other
    is covered; an H on a catechol O past the window that stays anyway is
    not counted (metal_h_sites.prefer_kept()).
    '''
    for far in [s for s in self.h_sites if s.reason == 'catechol']:
      if kept(far) or not kept(far.near): continue
      far.verdict, far.reason = self.covered, ''
    for site in self.h_sites:
      if site.reason == 'catechol O past the window' and kept(site):
        site.verdict, site.reason, site.contacts = 'not counted', '', []

  def unresolved_message(self, site):
    a = self.atoms
    if site.reason == 'catechol O past the window':
      h, c = a[site.i_h], site.contacts[0]
      return ('%s: %s of a catechol is %.2f A from %s, too far to count as '
        'bound; the Fe is taken as Fe(III), on which a catechol is a '
        'dianion. %s was added using the default phenol state; review this '
        'site.' % (
        _atom_label(h), a[site.i_x].name.strip(), c.distance,
        _atom_label(a[c.i_metal]), h.name.strip()))
    if site.reason != 'catechol':
      return metal_h_sites.unresolved_message(self, site)
    h, x, other = a[site.i_h], a[site.i_x], a[site.partner]
    return ('%s: %s and %s of one catechol are both on %s; %s, nearer, lost '
      'its H and %s was added: a monoanion, as on Fe(II), Mn(II) or Mg (on '
      'Fe(III) a dianion); review this site.' % (_atom_label(h),
      x.name.strip(), other.name.strip(), _atom_label(a[site.i_metal]),
      other.name.strip(), h.name.strip()))

  def _in_multiple_bond(self, a):
    return a.name.strip() in _unsaturated_atoms(a.parent().resname,
      self._mon_lib_srv, self._unsaturated)

  def _candidates(self, atoms, elements, heavy, h_on):
    candidates = []
    for i_o, hs in h_on.items():
      if elements[i_o] != 'O': continue
      for i_h in hs:
        h = atoms[i_h]
        i_x = _one_heavy_neighbour(atoms, heavy, i_o, h)
        if i_x is None: continue
        x = atoms[i_x]
        phenol = False
        if elements[i_x] == 'C':
          phenol = (self._in_multiple_bond(x) and
            not _oxoacid_centre(atoms, elements, heavy, h_on, i_x, i_o, h))
          if phenol:
            self._phenol_c[i_o] = i_x
            self._phenol_o.setdefault(i_x, set()).add(i_o)
        elif elements[i_x] == 'N':
          phenol = self._in_multiple_bond(x)
          for j in heavy.get(i_x, []):
            if (j != i_o and _compatible(atoms[j], h) and
                self._in_multiple_bond(atoms[j])):
              phenol = True
        if phenol:
          candidates.append((i_o, i_h, True))
    self._elements, self._heavy, self._h_on = elements, heavy, h_on
    for i_o in self._phenol_c:
      if len(self._catechol_unit(i_o)) > 1: self._catechol_o.add(i_o)
    return candidates

class alkoxide_metal_sites(metal_h_sites):
  '''
  Alcohols bound to Ti, Zr, Hf, V, Mo or W.

  Alcohol: an O with exactly one non-metal heavy neighbour (counted by
  residue and atom name), a C in no double, triple, aromatic or delocalized
  bond (_unsaturated_atoms()), in the bond restraints of the H site's
  conformer, carrying that H. Covered: alkoxide. Metals:
  ALKOXIDE_METAL_ELEMENTS, within ALKOXIDE_METAL_WINDOW. Contacts and verdicts
  as in metal_h_sites.

  Parameters
  ----------
  model : mmtbx.model.manager
    The processed model.
  crystal_symmetry : cctbx.crystal.symmetry, optional
    The symmetry of the contacts; None: no symmetry.
  '''
  metals = ALKOXIDE_METAL_ELEMENTS
  window = ALKOXIDE_METAL_WINDOW
  covered = 'alkoxide'
  state = 'alcohol'

  def __init__(self, model, crystal_symmetry=None):
    self._mon_lib_srv = model.get_mon_lib_srv()
    self._unsaturated = {}
    metal_h_sites.__init__(self, model, crystal_symmetry)

  def _candidates(self, atoms, elements, heavy, h_on):
    candidates = []
    for i_o, hs in h_on.items():
      if elements[i_o] != 'O': continue
      for i_h in hs:
        i_c = _one_heavy_neighbour(atoms, heavy, i_o, atoms[i_h])
        if i_c is None or elements[i_c] != 'C': continue
        c = atoms[i_c]
        if c.name.strip() not in _unsaturated_atoms(c.parent().resname,
            self._mon_lib_srv, self._unsaturated):
          candidates.append((i_o, i_h, True))
    return candidates

class bridging_metal_sites(metal_h_sites):
  '''
  O-H bridging two metals.

  An O with exactly one non-metal heavy neighbour (counted by residue and
  atom name), an N or a C that is no acid centre (_oxoacid_centre()), in the
  bond restraints of the H site's conformer, carrying that H (alcohols,
  phenols, N-OH). Two metal sites must coexist (one has a blank altloc, or
  they share one); a pair covers its less covered site, counted over the
  conformers of the other (blank: all), the verdict is from the best pair,
  and an O with no such pair is not counted. Covered: deprotonated.
  Metals: AMINE_METAL_ELEMENTS (NH_METAL_ELEMENTS and Mg: two Mg share the
  enolate O of HIV integrase inhibitors), Mg not for an alcohol (C in no
  multiple bond, _unsaturated_atoms()); never Ca or the alkali metals.
  Window: ACID_METAL_WINDOW for a phenol, enol or N-OH, THIOL_METAL_WINDOW
  for an alcohol. Contacts and verdicts as in metal_h_sites.

  Parameters
  ----------
  model : mmtbx.model.manager
    The processed model.
  crystal_symmetry : cctbx.crystal.symmetry, optional
    The symmetry of the contacts; None: no symmetry.
  '''
  metals = AMINE_METAL_ELEMENTS
  covered = 'deprotonated'
  state = 'hydroxyl'

  def __init__(self, model, crystal_symmetry=None):
    self._mon_lib_srv = model.get_mon_lib_srv()
    self._unsaturated = {}
    # the O of alcohols among the candidates
    self._alcohol_o = set()
    metal_h_sites.__init__(self, model, crystal_symmetry)

  def _candidates(self, atoms, elements, heavy, h_on):
    candidates = []
    for i_o, hs in h_on.items():
      if elements[i_o] != 'O': continue
      for i_h in hs:
        h = atoms[i_h]
        i_x = _one_heavy_neighbour(atoms, heavy, i_o, h)
        if i_x is None: continue
        if elements[i_x] == 'N' or (elements[i_x] == 'C' and
            not _oxoacid_centre(atoms, elements, heavy, h_on, i_x, i_o, h)):
          candidates.append((i_o, i_h, True))
          x = atoms[i_x]
          if elements[i_x] == 'C' and x.name.strip() not in _unsaturated_atoms(
              x.parent().resname, self._mon_lib_srv, self._unsaturated):
            self._alcohol_o.add(i_o)
    return candidates

  def _window(self, i_x):
    if i_x in self._alcohol_o: return THIOL_METAL_WINDOW
    return ACID_METAL_WINDOW

  def _coverage(self, sites):
    # Mg counts for a phenol, enol or N-OH, not for an alcohol; each site of
    # a pair counts its occupancy in the conformers of the other
    if sites[0].contacts[0].i_x in self._alcohol_o:
      sites = [s for s in sites
               if _atom_element(self.atoms[s.contacts[0].i_metal]) != 'MG']
    best = None
    for k, s in enumerate(sites):
      for t in sites[:k]:
        if not ('' in s.occ or '' in t.occ or set(s.occ) & set(t.occ)):
          continue
        pair = None
        for u, v in ((s, t), (t, s)):
          occ = sum(o for alt, o in u.occ.items()
                    if alt == '' or '' in v.occ or alt in v.occ)
          entry = (occ, min(c.i_metal for c in u.contacts))
          if pair is None or entry < pair:
            pair = entry
        if best is None or pair > best:
          best = pair
    return best

def residue_is_amino_acid(resname, mon_lib_srv):
  '''
  The residue-name classes (common or modified amino acid); for other names
  the monomer library's classification from the backbone connectivity
  (is_peptide()), also for user restraints: 9FZ and 9G2 (group "ligand")
  count, the NH2 cap does not.
  '''
  resname = resname.strip()
  if get_class(name=resname) in ('common_amino_acid', 'modified_amino_acid'):
    return True
  if mon_lib_srv is None: return False
  ccid = mon_lib_srv.get_comp_comp_id_direct(resname)
  return ccid is not None and ccid.is_peptide()

class metal_nh_sites(metal_h_sites):
  '''
  N-H bound to metals (A5): backbone amide N with a preceding residue,
  thymine/uracil N3, sulfonamide N, azolium N and lactam N are judged
  (covered: deprotonated). Deprotonation takes one H per conformer, the last
  in atom order or, when that one stays anyway, another of that N
  (prefer_kept()), and only off an N that carries all its H (three less its
  heavy neighbours): a primary sulfonamide keeps one (R-SO2-NH-), and an N
  that already lost its H is reported only. The N-H of an azole that another
  N of its ring could carry (is_azole_n()) is unresolved: the other
  tautomer, or an anion. Other N with H, not His ring N, are reported only.
  Metals: NH_METAL_ELEMENTS; sulfonamide N, lactam N and thymine/uracil N3
  count within ACID_METAL_WINDOW (in small-molecule structures 1 of 528
  sulfonamide N and 1 of 931 ring N next to a C=O that close to a metal
  carry all their H), but past THIOL_METAL_WINDOW not a metal within that
  window of an O on a neighbour of the N: it is bound to the O. Each H is
  classified with the heavy neighbours of its own conformer.
  '''
  metals = NH_METAL_ELEMENTS
  covered = 'deprotonated'
  state = 'N-H'

  def __init__(self, model, crystal_symmetry=None):
    self._mon_lib_srv = model.get_mon_lib_srv()
    self._amino_acid = {}
    self._unsaturated = {}
    self._positive = {}
    # the N that count within ACID_METAL_WINDOW
    self._acid_window_n = set()
    # the H of the candidates of class 'azole'
    self._azole_h = set()
    metal_h_sites.__init__(self, model, crystal_symmetry)
    for site in self.h_sites:
      if site.i_h in self._azole_h and site.verdict == self.covered:
        site.verdict, site.reason = 'unresolved', 'tautomer'

  def _window(self, i_x):
    if i_x in self._acid_window_n: return ACID_METAL_WINDOW
    return self.window

  def _site_contacts(self, i_x, i_h, by_x):
    # past THIOL_METAL_WINDOW a metal does not count for the N when it lies
    # within that window of a populated O on a heavy neighbour of the N (a
    # carbonyl or sulfonyl O): it is bound to that O
    contacts = metal_h_sites._site_contacts(self, i_x, i_h, by_x)
    if i_x not in self._acid_window_n: return contacts
    a = self.atoms
    r_n, r_o = _covalent_radius('N'), _covalent_radius('O')
    result = []
    for c in contacts:
      r_m = _covalent_radius(_atom_element(a[c.i_metal]))
      on_o = False
      if c.distance > r_n + r_m + self.window[1]:
        for j in self._heavy.get(i_x, []):
          for k in self._heavy.get(j, []):
            if (_atom_element(a[k]) == 'O' and a[k].occ > 0 and
                _compatible(a[k], a[i_h]) and
                (c.image - matrix.col(a[k].xyz)).length() <=
                r_o + r_m + self.window[1]):
              on_o = True
      if not on_o: result.append(c)
    return result

  def unresolved_message(self, site):
    if site.reason != 'tautomer':
      return metal_h_sites.unresolved_message(self, site)
    a = self.atoms
    h, x = a[site.i_h], a[site.i_x]
    return ('%s: %s is bound to %s and carries the only N-H of its ring; the '
      'H belongs on another N of the ring (the other tautomer), or the ring '
      'is an anion. %s was added using the default %s state; review this '
      'site.' % (_atom_label(h), x.name.strip(), _atom_label(a[site.i_metal]),
      h.name.strip(), self.state))

  def is_amino_acid(self, resname):
    # residue_is_amino_acid(), cached per name
    resname = resname.strip()
    if resname not in self._amino_acid:
      self._amino_acid[resname] = residue_is_amino_acid(resname,
        self._mon_lib_srv)
    return self._amino_acid[resname]

  def _partner_occupancies(self, atoms, heavy, i_x, alt):
    # an amide H split per conformer of C(i-1) is in a group without heavy
    # atoms: its population is that of the heavy neighbours of its letter
    return [atoms[j].occ for j in heavy.get(i_x, [])
            if atoms[j].parent().altloc == alt]

  def is_azolium_n(self, atoms, heavy, h_on, i_n, h):
    '''
    Tell whether an N that carries H is an azolium N.

    Azolium N: in a double, triple, aromatic or delocalized bond
    (_unsaturated_atoms()), with two heavy neighbours joined by a path of at
    most four bonds that avoids it (a ring of up to six atoms), all in the
    conformer of the H; the ring has an N, this one included, with a positive
    formal charge in the restraint dictionary (_positive_atoms()), or it is
    five-membered and another of its N carries H.

    Parameters
    ----------
    atoms : iotbx.pdb.hierarchy.af_shared_atom
      The atoms of the model.
    heavy : dict
      The non-metal heavy neighbours (bond restraints) of each atom, i_seq to
      list of i_seq.
    h_on : dict
      The H on each atom, i_seq to list of i_seq.
    i_n : int
      The i_seq of the N.
    h : iotbx.pdb.hierarchy.atom
      An H on the N; only atoms in its conformer count.

    Returns
    -------
    bool
    '''
    n = atoms[i_n]
    if n.name.strip() not in _unsaturated_atoms(n.parent().resname,
        self._mon_lib_srv, self._unsaturated): return False
    for ring in self._rings(atoms, heavy, i_n, h):
      for k in [i_n] + ring:
        if _atom_element(atoms[k]) != 'N': continue
        if atoms[k].name.strip() in _positive_atoms(
            atoms[k].parent().resname, self._mon_lib_srv, self._positive):
          return True
        if k == i_n or len(ring) != 4: continue
        for l in h_on.get(k, []):
          if _compatible(atoms[l], h): return True
    return False

  def is_lactam_n(self, atoms, heavy, h_on, i_n, h):
    '''
    Tell whether an N that carries H is a lactam or imide N.

    Lactam N: in a ring of up to six atoms (its two heavy neighbours joined
    by a path of at most four bonds that avoids it), one of the two a
    C with an O that has no other heavy neighbour and no H, all in the
    conformer of the H. The C and the O are in a double, aromatic or
    delocalized bond of the dictionary (_unsaturated_atoms()): an ether O
    whose other neighbour is missing from the model is no carbonyl O. In
    small-molecule structures 1 of 931 ring N next to a C=O within
    ACID_METAL_WINDOW of a metal carries an H.

    Parameters
    ----------
    atoms : iotbx.pdb.hierarchy.af_shared_atom
      The atoms of the model.
    heavy : dict
      The non-metal heavy neighbours (bond restraints) of each atom, i_seq to
      list of i_seq.
    h_on : dict
      The H on each atom, i_seq to list of i_seq.
    i_n : int
      The i_seq of the N.
    h : iotbx.pdb.hierarchy.atom
      An H on the N; only atoms in its conformer count.

    Returns
    -------
    bool
    '''
    if not self._rings(atoms, heavy, i_n, h): return False
    for j in heavy.get(i_n, []):
      if _atom_element(atoms[j]) != 'C' or not _compatible(atoms[j], h):
        continue
      for k in heavy.get(j, []):
        if _atom_element(atoms[k]) != 'O' or not _compatible(atoms[k], h):
          continue
        if any(_compatible(atoms[l], h) for l in h_on.get(k, [])): continue
        if len(set(_residue_atom(atoms[l]) for l in heavy.get(k, []))) != 1:
          continue
        unsaturated = True
        for a in (atoms[j], atoms[k]):
          if a.name.strip() not in _unsaturated_atoms(a.parent().resname,
              self._mon_lib_srv, self._unsaturated):
            unsaturated = False
        if unsaturated: return True
    return False

  def is_azole_n(self, atoms, heavy, h_on, i_n, h):
    '''
    Tell whether the H of an azole N could sit on another N of its ring.

    Such an N (the other tautomer exists): in a double, triple, aromatic or
    delocalized bond (_unsaturated_atoms()), in a five-membered ring with
    another N that carries no H and has two heavy neighbours, all in the
    conformer of the H. No lactam or azolium N (is_lactam_n(),
    is_azolium_n()), which are asked first.

    Parameters
    ----------
    atoms : iotbx.pdb.hierarchy.af_shared_atom
      The atoms of the model.
    heavy : dict
      The non-metal heavy neighbours (bond restraints) of each atom, i_seq to
      list of i_seq.
    h_on : dict
      The H on each atom, i_seq to list of i_seq.
    i_n : int
      The i_seq of the N.
    h : iotbx.pdb.hierarchy.atom
      An H on the N; only atoms in its conformer count.

    Returns
    -------
    bool
    '''
    n = atoms[i_n]
    if n.name.strip() not in _unsaturated_atoms(n.parent().resname,
        self._mon_lib_srv, self._unsaturated): return False
    for ring in self._rings(atoms, heavy, i_n, h):
      if len(ring) != 4: continue
      for k in ring:
        if _atom_element(atoms[k]) != 'N': continue
        if any(_compatible(atoms[l], h) for l in h_on.get(k, [])): continue
        nb = set(_residue_atom(atoms[j]) for j in heavy.get(k, [])
                 if _compatible(atoms[j], h))
        if len(nb) == 2: return True
    return False

  def _rings(self, atoms, heavy, i_n, h):
    # the rings of up to six atoms through the N i_n in the conformer of
    # the H h, each as its other atoms from one heavy neighbour of the N to
    # the other; none unless the N has two heavy neighbours
    nb = {}
    for j in heavy.get(i_n, []):
      if _compatible(atoms[j], h): nb[_residue_atom(atoms[j])] = j
    if len(nb) != 2: return []
    start, end = list(nb.values())
    rings, paths = [], [[start]]
    while paths:
      path = paths.pop()
      if path[-1] == end:
        rings.append(path)
        continue
      if len(path) == 5: continue
      for k in heavy.get(path[-1], []):
        if k != i_n and k not in path and _compatible(atoms[k], h):
          paths.append(path + [k])
    return rings

  def n_class(self, atoms, heavy, h_on, i_n, i_h):
    '''
    The class of the N-H site (N i_n, H i_h), the first that fits of: 'his'
    (His ring N, left to the Optimizer), 'N3' (thymine/uracil N3),
    'sulfonamide' (N bonded to an S that has two O bonded to nothing else),
    'lactam' (is_lactam_n()), 'azolium' (is_azolium_n()), 'azole'
    (is_azole_n()), 'amide' (a peptide bond: N and the other residue amino
    acids, N bonded to the CA of its own residue and to the atom C of the
    other; no observed O needed) or 'other'. Neighbours: only those
    compatible with the H's conformer.
    '''
    n, h = atoms[i_n], atoms[i_h]
    ag = n.parent()
    name, resname = n.name.strip(), ag.resname.strip()
    if resname == 'HIS' and name in ('ND1', 'NE2'):
      return 'his'
    if name == 'N3' and resname in THYMINE_URACIL:
      return 'N3'
    for j in heavy.get(i_n, []):
      if _atom_element(atoms[j]) != 'S' or not _compatible(atoms[j], h):
        continue
      terminal_o = set()
      for k in heavy.get(j, []):
        if _atom_element(atoms[k]) != 'O': continue
        if len(set(_residue_atom(atoms[l]) for l in heavy.get(k, []))) == 1:
          terminal_o.add(_residue_atom(atoms[k]))
      if len(terminal_o) >= 2:
        return 'sulfonamide'
    if self.is_lactam_n(atoms, heavy, h_on, i_n, h):
      return 'lactam'
    if self.is_azolium_n(atoms, heavy, h_on, i_n, h):
      return 'azolium'
    if self.is_azole_n(atoms, heavy, h_on, i_n, h):
      return 'azole'
    if name != 'N' or not self.is_amino_acid(resname):
      return 'other'
    own = ag.parent().memory_id()
    nb = [atoms[j] for j in heavy.get(i_n, []) if _compatible(atoms[j], h)]
    if not any(a.name.strip() == 'CA' and a.parent().parent().memory_id() == own
               for a in nb):
      return 'other'
    for c in nb:
      if (c.name.strip() == 'C' and c.parent().parent().memory_id() != own
          and self.is_amino_acid(c.parent().resname)):
        return 'amide'
    return 'other'

  def _candidates(self, atoms, elements, heavy, h_on):
    candidates = []
    for i_n, hs in h_on.items():
      if elements[i_n] != 'N': continue
      for i_h in hs:
        kind = self.n_class(atoms, heavy, h_on, i_n, i_h)
        if kind == 'his': continue
        if kind in ('sulfonamide', 'lactam', 'N3'):
          self._acid_window_n.add(i_n)
        judged = kind in ('amide', 'N3', 'sulfonamide', 'azolium', 'lactam',
                          'azole')
        if kind == 'azole': self._azole_h.add(i_h)
        if judged:
          # deprotonation takes one H, the last of the conformer unless
          # prefer_kept() moves the verdict, off an N that carries all its H:
          # three less its heavy neighbours
          h = atoms[i_h]
          same = [j for j in hs if _compatible(atoms[j], h)]
          nb = set(_residue_atom(atoms[k]) for k in heavy.get(i_n, [])
                   if _compatible(atoms[k], h))
          judged = i_h == max(same) and len(same) == 3 - len(nb)
        candidates.append((i_n, i_h, judged))
    self._heavy = heavy
    return candidates

  def prefer_kept(self, kept):
    '''
    The H an N loses is one that does not stay anyway: the verdict of an H
    that stays moves to another H of that N in its conformer, reported until
    then; an azole N-H (is_azole_n()) that stays is reported only
    (metal_h_sites.prefer_kept()).
    '''
    for site in self.h_sites:
      if site.verdict == 'not counted' or not kept(site): continue
      h = self.atoms[site.i_h]
      for other in self.reported:
        if (other.i_x == site.i_x and not kept(other) and
            _compatible(self.atoms[other.i_h], h)):
          site.i_h, other.i_h = other.i_h, site.i_h
          break
    # an azole N-H that stays anyway is reported only
    for site in [s for s in self.h_sites if s.i_h in self._azole_h]:
      if site.verdict == 'not counted' or not kept(site): continue
      self.h_sites.remove(site)
      self.reported.append(group_args(i_h = site.i_h, i_x = site.i_x,
        contacts = site.contacts))

PRIMARY_AMINE = 'primary amine'

def _positive_atoms(resname, mon_lib_srv, cache):
  '''
  Names of the atoms with a positive formal charge in the restraint
  dictionary.
  '''
  resname = resname.strip()
  if resname in cache: return cache[resname]
  names = set()
  try: cc = mon_lib_srv.get_comp_comp_id_direct(resname)
  except Exception: cc = None
  if cc is not None:
    for a in cc.atom_list:
      charge = a.formal_charge()
      if charge is not None and charge > 0: names.add(a.atom_id.strip())
  cache[resname] = names
  return names

def _unsaturated_atoms(resname, mon_lib_srv, cache):
  '''
  Names of the atoms in a double, triple, aromatic or delocalized bond of the
  restraint dictionary, and of the CCD where it describes the residue
  (geostd amino acids give every bond as "coval").
  '''
  resname = resname.strip()
  if resname in cache: return cache[resname]
  names = set()
  try: cc = mon_lib_srv.get_comp_comp_id_direct(resname)
  except Exception: cc = None
  if cc is not None:
    for b in cc.bond_list:
      if str(b.type).strip().lower() in ('double', 'triple', 'aromatic',
                                         'deloc'):
        names.update((b.atom_id_1.strip(), b.atom_id_2.strip()))
  if _ccd_describes(cc, resname):
    from mmtbx.chemical_components import get_cif_dictionary
    try: cc_cif = get_cif_dictionary(resname)
    except Exception: cc_cif = None
    for b in (cc_cif or {}).get('_chem_comp_bond', []):
      if (str(b.value_order).strip().upper() in ('DOUB', 'TRIP', 'AROM') or
          str(getattr(b, 'pdbx_aromatic_flag', 'N')).strip().upper() == 'Y'):
        names.update((b.atom_id_1.strip(), b.atom_id_2.strip()))
  cache[resname] = names
  return names

# a placed NH2 is accepted within these of its targets (N-H in A, angles in
# deg; 6 deg: C-N-M about 95-128 deg). h_h: distinct H; the H-N-H tolerance
# sets their spacing (tetrahedral: 1.45 A at the X-ray N-H of 0.89 A)
NH2_TOLERANCE = group_args(d = 0.02, angle = 6., h_h = 1.0)

def place_metal_nh2(r_n, r_c, r_m, targets, fixed=None):
  """
  The two H of a metal-bound NH2, constructed from the frame C, N and the
  metal (r_m: its Cartesian image, symmetry already applied), and accepted
  only within NH2_TOLERANCE of each H's own targets (targets.d, targets.cnh:
  N-H and C-N-H per H; targets.hnh: H-N-H, also the M-N-H target, the metal
  in the place of the third H). A construction, not an exact solution of
  every dictionary angle: each H lies at its N-H distance, half the H-N-H
  target out of the C-N-M plane, on the in-plane direction that riding H's
  2tetra would give for its C-N-H and M-N-H targets. The side is fixed, so
  the names are: the first H on the side of (C-N) x (M-N), the second on
  the other (convert_metal_bound_amines(): the first kept name in
  dictionary order, e.g. HZ2, H2, takes the first side).
  fixed: the coordinates of a first H that stays (one supplied H): the
  second H then takes the remaining tetrahedral direction away from C, the
  metal and that H.
  Returns ([xyz, xyz], None) in the order of the targets, or (None, reason).
  """
  cnm = None
  try:
    u10, u20 = (r_c - r_n).normalize(), (r_m - r_n).normalize()
    cnm = math.degrees(math.acos(max(-1., min(1., u10.dot(u20)))))
    v0 = u10.cross(u20)
    if v0.length() < 1.e-3:
      return None, 'degenerate frame, C-N-M %.0f deg' % cnm
    v0 = v0.normalize()
    if fixed is not None:
      u_f = (fixed - r_n).normalize()
      w = -(u10 + u20 + u_f)
      if w.length() < 1.e-3:
        return None, 'degenerate frame with the supplied H'
      hs = [fixed, r_n + w.normalize() * targets.d[1]]
    else:
      c0 = u10.dot(u20)
      half = math.radians(targets.hnh) * 0.5
      c2 = math.cos(math.radians(targets.hnh))
      hs = []
      for sign, d, cnh in zip((1, -1), targets.d, targets.cnh):
        c1 = math.cos(math.radians(cnh))
        a = (c1 - c0*c2) / (1 - c0*c0)
        b = (c2 - c0*c1) / (1 - c0*c0)
        d0 = a * u10 + b * u20
        if d0.length() < 1.e-3:
          return None, 'geometry not placeable, C-N-M %.0f deg' % cnm
        d0 = d0.normalize()
        hs.append(r_n + d * (math.cos(half) * d0 + sign * math.sin(half) * v0))
  except (ArithmeticError, ValueError):
    return None, 'geometry not placeable%s' % (
      '' if cnm is None else ', C-N-M %.0f deg' % cnm)
  problem = nh2_placement_problem(r_n, r_c, r_m, hs, targets,
    check_d = (fixed is None, True))
  if problem is not None: return None, problem
  return hs, None

def nh2_placement_problem(r_n, r_c, r_m, hs, targets, check_d=(True, True)):
  """
  None if the two H sites hs make an NH2 within NH2_TOLERANCE of targets,
  else the reason. check_d: whether each H's N-H is checked (not for a
  supplied H).
  """
  cnm = (r_c - r_n).angle(r_m - r_n, deg=True)
  if len(hs) != 2 or not all(math.isfinite(x) for h in hs for x in h):
    return 'geometry not placeable, C-N-M %.0f deg' % cnm
  if (hs[0] - hs[1]).length() < NH2_TOLERANCE.h_h:
    return 'geometry not placeable, C-N-M %.0f deg (H...H %.2f A)' % (cnm,
      (hs[0] - hs[1]).length())
  out = []
  for h, d, cnh, with_d in zip(hs, targets.d, targets.cnh, check_d):
    checks = [('C-N-H', (r_c - r_n).angle(h - r_n, deg=True), cnh,
               NH2_TOLERANCE.angle),
              ('M-N-H', (r_m - r_n).angle(h - r_n, deg=True), targets.hnh,
               NH2_TOLERANCE.angle)]
    if with_d:
      checks.insert(0, ('N-H', (h - r_n).length(), d, NH2_TOLERANCE.d))
    for what, value, target, tol in checks:
      if abs(value - target) > tol:
        out.append('%s %.1f (target %.1f)' % (what, value, target))
  hnh = (hs[0] - r_n).angle(hs[1] - r_n, deg=True)
  if abs(hnh - targets.hnh) > NH2_TOLERANCE.angle:
    out.append('H-N-H %.1f (target %.1f)' % (hnh, targets.hnh))
  if out:
    return 'geometry not placeable, C-N-M %.0f deg: %s' % (cnm, ', '.join(out))
  return None

def neutral_metal_nh2(n, mon_lib_srv, cache, x=None):
  '''
  Whether the dictionary makes N n a neutral NH2 in riding H's pyramidal
  scope (connectivity.dictionary_pyramidal_nh2(): two H, one heavy
  neighbour X, an sp3 C, an acyclic N or an O, all bonds single). x: the
  model's heavy neighbour (its name must be the dictionary's X); None: the
  dictionary's.
  '''
  from mmtbx.hydrogens import connectivity
  resname, name = n.parent().resname.strip(), n.name.strip()
  key = ('pyramidal_nh2', resname)
  if key not in cache:
    cache[key] = connectivity._build_bond_graph(mon_lib_srv, resname)
  graph = cache[key]
  if graph is None: return False
  elements, bonds = graph
  heavy = [b for b, single in bonds.get(name, [])
           if elements.get(b) not in ('H', 'D')]
  if len(heavy) != 1: return False
  if x is not None and x.name.strip() != heavy[0]: return False
  return connectivity.dictionary_pyramidal_nh2(mon_lib_srv, resname, name,
    heavy[0], _atom_element(n), cache)

def riding_nh2_sites(r_n, r_x, targets, first, second=None, azimuth=None):
  '''
  The two H of a pyramidal NH2 as riding H builds them
  (parameterization.process_pyramidal_nh2()): each at its own N-H
  (targets.d) and X-N-H (targets.cnh), H-N-H targets.hnh through the
  torsion difference about X-N (parameterization.manager.nh2_dphi()). The
  first H keeps the torsion of the site first (or takes azimuth, radians
  from an arbitrary but fixed reference), the second takes the side nearer
  second (or +). A riding idealization that keeps the current torsion
  then leaves both where they are. Returns [xyz, xyz] or None if the targets
  give no pyramid.
  '''
  from mmtbx.hydrogens import parameterization
  a1, a2 = [math.radians(v) for v in targets.cnh]
  dphi = parameterization.manager.nh2_dphi(a1, a2, math.radians(targets.hnh))
  if dphi is None: return None
  w = (r_x - r_n).normalize()
  if azimuth is None:
    v = first - r_n
    e1 = v - v.dot(w) * w
  else:
    ref = matrix.col((1, 0, 0)) if abs(w[0]) < 0.9 else matrix.col((0, 1, 0))
    e0 = (ref - ref.dot(w) * w).normalize()
    e1 = math.cos(azimuth) * e0 + math.sin(azimuth) * w.cross(e0)
  if e1.length() < 1.e-6: return None
  e1 = e1.normalize()
  e3 = w.cross(e1)
  site = lambda d, a, e: r_n + d * (math.cos(a) * w + math.sin(a) * e)
  h1 = site(targets.d[0], a1, e1)
  cands = [site(targets.d[1], a2, math.cos(dphi) * e1 + sign *
    math.sin(dphi) * e3) for sign in (1, -1)]
  if second is None: return [h1, cands[0]]
  return [h1, min(cands, key=lambda h: (h - second).length())]

def nh2_away_from_metals(r_n, r_x, targets, metals):
  '''
  riding_nh2_sites() turned about X-N (1 degree steps, both sides for the
  second H) to the largest smallest H...metal distance over metals (metal
  images); the first such orientation. Returns ([xyz, xyz], that distance)
  or (None, None).
  '''
  best = None
  for k in range(360):
    for flip in (False, True):
      hs = riding_nh2_sites(r_n, r_x, targets, None,
        azimuth = math.radians(k))
      if hs is None: return None, None
      if flip:
        # the second H on the other side: mirror its azimuth about the first
        w = (r_x - r_n).normalize()
        v1 = hs[0] - r_n; v2 = hs[1] - r_n
        p1 = (v1 - v1.dot(w) * w).normalize()
        p2 = v2 - v2.dot(w) * w
        mirrored = 2 * p2.dot(p1) * p1 - p2
        hs = [hs[0], r_n + v2.dot(w) * w + mirrored]
      d = min((h - m).length() for h in hs for m in metals)
      if best is None or d > best[1] + 1.e-9:
        best = (hs, d)
  return best

class metal_amine_sites(metal_h_sites):
  '''
  Primary amines bound to metals (A5 C1b). Primary amine: an N with exactly
  one non-metal heavy neighbour, a C, in the H's conformer, in no planarity
  restraint, with neither the N nor that neighbour in a double, triple,
  aromatic or delocalized bond (amide, amidine, guanidinium, aromatic amine,
  enamine). Each H on it is judged (covered: NH2). amine[i_h]: the branch
  that decided (PRIMARY_AMINE or the reason it is not one) and the heavy
  neighbour i_c (None unless it is one atom). Metals: AMINE_METAL_ELEMENTS.
  '''
  metals = AMINE_METAL_ELEMENTS
  covered = 'NH2'
  state = 'NH3+'

  def __init__(self, model, crystal_symmetry=None, mon_lib_srv=None):
    self._mon_lib_srv = mon_lib_srv or model.get_mon_lib_srv()
    self._unsaturated = {}
    self._bond_graphs = {}
    grm = model.get_restraints_manager().geometry
    self._planar = set(i for p in (grm.planarity_proxies or [])
                       for i in p.i_seqs)
    self.amine = {}
    metal_h_sites.__init__(self, model, crystal_symmetry)

  def amine_class(self, atoms, heavy, i_n, i_h):
    n, h = atoms[i_n], atoms[i_h]
    nb = sorted(set(j for j in heavy.get(i_n, []) if _compatible(atoms[j], h)))
    names = set(_residue_atom(atoms[j]) for j in nb)
    if len(names) != 1:
      return group_args(branch='%d heavy neighbours' % len(names), i_c=None)
    if i_n in self._planar:
      return group_args(branch='in a planarity restraint', i_c=None)
    c = atoms[nb[0]]
    if _atom_element(c) != 'C':
      # a neutral NH2 on N or O (hydrazine, hydroxylamine) in riding H's
      # pyramidal scope is one too (neutral_metal_nh2())
      if (_atom_element(c) in ('N', 'O') and neutral_metal_nh2(n,
          self._mon_lib_srv, self._bond_graphs, x=c)):
        return group_args(branch=PRIMARY_AMINE,
          i_c=nb[0] if len(nb) == 1 else None)
      return group_args(branch='heavy neighbour %s is not C' % c.name.strip(),
        i_c=None)
    unsaturated = lambda a: a.name.strip() in _unsaturated_atoms(
      a.parent().resname, self._mon_lib_srv, self._unsaturated)
    if unsaturated(n):
      branch = 'N in a multiple or aromatic bond'
    elif unsaturated(c):
      branch = '%s in a multiple or aromatic bond' % c.name.strip()
    else:
      branch = PRIMARY_AMINE
    return group_args(branch=branch, i_c=nb[0] if len(nb) == 1 else None)

  def _candidates(self, atoms, elements, heavy, h_on):
    candidates = []
    for i_n, hs in h_on.items():
      if elements[i_n] != 'N': continue
      for i_h in sorted(set(hs)):
        self.amine[i_h] = self.amine_class(atoms, heavy, i_n, i_h)
        self.amine[i_h].i_n = i_n
        if self.amine[i_h].branch == PRIMARY_AMINE:
          candidates.append((i_n, i_h, True))
    return candidates

def _h_name(h):
  # name with its altloc, as reported_metal_h()
  altloc = h.parent().altloc.strip()
  return h.name.strip() + (' altloc %s' % altloc if altloc else '')

def conformer_groups(items, altloc):
  '''
  The H of one N per complete conformer, as _compatible() pairs them:
  [(altloc, items, mixed)], for each altloc of the H the H of that altloc
  plus the blank ones; one blank group if no H has an altloc. mixed: the
  group has blank and alternate H.
  '''
  alts = sorted(set(altloc(x) for x in items) - set(['']))
  if not alts: return [('', list(items), False)]
  result = []
  for alt in alts:
    group = [x for x in items if altloc(x) in ('', alt)]
    result.append((alt, group, any(altloc(x) == '' for x in group)))
  return result

def dictionary_nh3_plus(model, n, i_n, mon_lib_srv):
  '''
  Whether the dictionary makes N n (i_seq i_n) NH3+: energy type NT3 (also
  from mod_NH3) or formal charge +1.
  '''
  types = getattr(model, '_type_energies', None)
  if types is not None and i_n < len(types) and types[i_n].strip() == 'NT3':
    return True
  try:
    cc = mon_lib_srv.get_comp_comp_id_direct(n.parent().resname.strip())
  except Exception:
    cc = None
  if cc is None: return False
  a = cc.atom_dict().get(n.name.strip())
  return a is not None and a.formal_charge() == 1

def protect_supplied_metal_amines(model, crystal_symmetry=None,
                                  use_neutron_distances=None):
  '''
  approach=optimize with metal_bound_amines_as_nh2 (placement is not run):
  a primary amine that its dictionary makes NH3+ but that carries two H, or
  a neutral NH2 in riding H's pyramidal scope (neutral_metal_nh2()), with
  two H, with a metal of AMINE_METAL_ELEMENTS in the window (any occupancy,
  alternates, symmetry), keeps both H where they are. They are taken out of
  the riding H manager before its first idealization; all other H keep
  their parameterization, as the Optimizer would build it. The H counts are
  kept: no H is added or deleted. H are counted per complete conformer
  (conformer_groups()).
  Limit: a blank H shared with an NH3 conformer also belongs to that
  conformer and may be moved by its rotator; its input position is not
  guaranteed. The NH2 conformer's own alternate H keep their input
  positions; such a site is listed as partly preserved.
  :return: ([(label, contacts)] of the NH2 kept, [(label, contacts)] of
    those partly preserved)
  '''
  elements = model.get_hierarchy().atoms().extract_element()
  if not any(e.strip().upper() in AMINE_METAL_ELEMENTS for e in elements):
    return [], []
  sites = metal_amine_sites(model, crystal_symmetry)
  in_window = {}
  for c in sites.contacts:
    in_window.setdefault(c.i_x, []).append(c)
  atoms = sites.atoms
  by_n = {}
  for site in sites.h_sites:
    by_n.setdefault(site.i_x, []).append(site.i_h)
  mon_lib_srv = model.get_mon_lib_srv()
  listed, partial, protected = [], [], []
  graphs = {}
  for i_n in sorted(by_n):
    if i_n not in in_window: continue
    n = atoms[i_n]
    if not (dictionary_nh3_plus(model, n, i_n, mon_lib_srv) or
            neutral_metal_nh2(n, mon_lib_srv, graphs)):
      continue
    # two H in a complete conformer (blank H counted in each)
    conformers = conformer_groups(by_n[i_n], lambda i: atoms[i].parent().altloc)
    groups = [(alt, hs) for alt, hs, mixed in conformers if len(hs) == 2]
    if not groups: continue
    kept = set(alt for alt, hs in groups)
    others = [alt for alt, hs, mixed in conformers if alt not in kept]
    contact = '; '.join(sites.contact_text(c) for c in in_window[i_n])
    for alt, hs in groups:
      protected.extend(hs)
      shared = [atoms[i].name.strip() for i in hs
                if atoms[i].parent().altloc == '']
      if shared and others:
        own = [atoms[i].name.strip() for i in hs
               if atoms[i].parent().altloc != '']
        partial.append(('%s conformer %s: supplied NH2 partly preserved (%s '
          'kept; shared %s belongs to conformer %s\'s NH3 and may move)' % (
          _atom_label(n), alt, ', '.join(own), ', '.join(shared),
          ', '.join(others)), contact))
      else:
        listed.append(('%s (%s)' % (_atom_label(n), ', '.join(
          _h_name(atoms[i]) for i in hs)), contact))
  if not protected: return listed, partial
  if model.riding_h_manager is None:
    model.setup_riding_h_manager(idealize = False)
    idealize = True
  else:
    idealize = False
  rhm = model.riding_h_manager
  if rhm is None: return listed, partial
  for i in protected:
    rhm.h_parameterization[i] = None
  rhm.parameterization_cpp = rhm.get_parameterization_cpp(
    h_parameterization = rhm.h_parameterization)
  if idealize:
    model.idealize_h_riding(use_neutron_distances = use_neutron_distances)
  return listed, partial

def supplied_metal_h(sites, is_supplied):
  '''
  [(H label, contacts, connectivity)] of the supplied H (is_supplied(atom))
  on judged sites with a counted metal; connectivity: whether the parent
  has a metal-coordination proxy.
  '''
  return [supplied_metal_h_entry(sites, site) for site in sites.h_sites
          if site.verdict != 'not counted' and
            is_supplied(sites.atoms[site.i_h])]

def supplied_metal_h_entry(sites, site):
  '''(H label, contacts, connectivity) of the H of a judged site.'''
  return (_atom_label(sites.atoms[site.i_h]),
    '; '.join(sites.contact_text(c) for c in site.contacts),
    'metal-coordination proxy' if site.proxy else
    'no metal-coordination proxy')

def reported_metal_h(sites):
  '''
  [(label, contacts)] of the candidates that are reported only, one entry
  per parent atom: its label with the names of its H (and their altloc).
  '''
  result, by_x = [], {}
  for r in sites.reported:
    if r.i_x not in by_x:
      by_x[r.i_x] = [r, []]
      result.append(by_x[r.i_x])
    h = sites.atoms[r.i_h]
    altloc = h.parent().altloc.strip()
    by_x[r.i_x][1].append(h.name.strip() +
      (' altloc %s' % altloc if altloc else ''))
  return [('%s (%s)' % (_atom_label(sites.atoms[r.i_x]), ', '.join(names)),
    '; '.join(sites.contact_text(c) for c in r.contacts))
    for r, names in result]

def reported_metal_h_rows(sites, key):
  '''
  reported_metal_h() before it is joined, for a list made at the end of
  placement (its atoms may be gone by then): [(parent key, parent label,
  [(H key, H name and altloc)], contacts)], keys from key(atom).
  '''
  rows, by_x = [], {}
  for r in sites.reported:
    x, h = sites.atoms[r.i_x], sites.atoms[r.i_h]
    if r.i_x not in by_x:
      by_x[r.i_x] = (key(x), _atom_label(x), [],
        '; '.join(sites.contact_text(c) for c in r.contacts))
      rows.append(by_x[r.i_x])
    altloc = h.parent().altloc.strip()
    by_x[r.i_x][2].append((key(h), h.name.strip() +
      (' altloc %s' % altloc if altloc else '')))
  return rows

def _metal_h_text(titles, not_placed, unresolved, supplied, hint,
                  reported=()):
  lines = []
  if not_placed:
    lines.append(titles.not_placed)
    for label, contact in not_placed:
      lines.append('  %s  (%s)' % (label, contact))
  if unresolved:
    lines.append(titles.unresolved)
    for msg in unresolved:
      lines.append('  ' + msg)
  if supplied:
    lines.append(titles.supplied)
    for label, contact, connectivity in supplied:
      lines.append('  %s  (%s); %s' % (label, contact, connectivity))
    if hint:
      lines.append('  to drop it: ' + hint)
  if reported:
    lines.append(titles.reported)
    for label, contact in reported:
      lines.append('  %s  (%s)' % (label, contact))
  return '\n'.join(lines)

def metal_thiol_text(not_placed=(), unresolved=(), supplied=(), hint=None):
  '''
  Report of thiols bound to metals: H not placed [(label, contacts)],
  messages of unresolved sites, supplied H kept (supplied_metal_h()), and
  how to drop them (hint); '' if there is nothing to report.
  '''
  return _metal_h_text(group_args(
    not_placed = METAL_THIOL_NOT_PLACED,
    unresolved = 'Thiol H placed at metal sites with unresolved protonation',
    supplied = 'Supplied thiol H at metal sites: %s' % THIOL_H_SUPPLIED_NOTE),
    not_placed, unresolved, supplied, hint)

def metal_selenol_text(not_placed=(), unresolved=(), supplied=(), hint=None):
  '''
  metal_thiol_text() for selenols bound to metals (selenol_metal_sites).
  '''
  return _metal_h_text(group_args(
    not_placed = METAL_SELENOL_NOT_PLACED,
    unresolved = 'Selenol H placed at metal sites with unresolved protonation',
    supplied = 'Supplied selenol H at metal sites: %s' %
      SELENOL_H_SUPPLIED_NOTE),
    not_placed, unresolved, supplied, hint)

def metal_acid_text(not_placed=(), unresolved=(), supplied=(), hint=None):
  '''
  Write the report of acids bound to metals.

  Sites: acid_metal_sites.

  Parameters
  ----------
  not_placed : sequence of (str, str)
    The H not placed, (label, contacts).
  unresolved : sequence of str
    The messages of the unresolved sites.
  supplied : sequence of (str, str, str)
    The supplied H kept (supplied_metal_h()), (label, contacts,
    connectivity).
  hint : str, optional
    How to drop the supplied H.

  Returns
  -------
  str
    The report; '' if there is nothing to report.
  '''
  return _metal_h_text(group_args(
    not_placed = METAL_ACID_NOT_PLACED,
    unresolved = 'Acid H placed at metal sites with unresolved protonation',
    supplied = f'Supplied acid H at metal sites: {ACID_H_SUPPLIED_NOTE}'),
    not_placed, unresolved, supplied, hint)

def metal_phenol_text(not_placed=(), unresolved=(), supplied=(), hint=None):
  '''
  Write the report of phenols, enols and N-OH bound to metals.

  Sites: phenol_metal_sites.

  Parameters
  ----------
  not_placed : sequence of (str, str)
    The H not placed, (label, contacts).
  unresolved : sequence of str
    The messages of the unresolved sites.
  supplied : sequence of (str, str, str)
    The supplied H kept (supplied_metal_h()), (label, contacts,
    connectivity).
  hint : str, optional
    How to drop the supplied H.

  Returns
  -------
  str
    The report; '' if there is nothing to report.
  '''
  return _metal_h_text(group_args(
    not_placed = METAL_PHENOL_NOT_PLACED,
    unresolved = ('Phenol, enol or N-OH H placed at metal sites with '
      'unresolved protonation'),
    supplied = ('Supplied phenol, enol or N-OH H at metal sites: '
      f'{PHENOL_H_SUPPLIED_NOTE}')),
    not_placed, unresolved, supplied, hint)

def metal_alkoxide_text(not_placed=(), unresolved=(), supplied=(), hint=None):
  '''
  Write the report of alcohols bound to Ti, Zr, Hf, V, Mo or W.

  Sites: alkoxide_metal_sites.

  Parameters
  ----------
  not_placed : sequence of (str, str)
    The H not placed, (label, contacts).
  unresolved : sequence of str
    The messages of the unresolved sites.
  supplied : sequence of (str, str, str)
    The supplied H kept (supplied_metal_h()), (label, contacts,
    connectivity).
  hint : str, optional
    How to drop the supplied H.

  Returns
  -------
  str
    The report; '' if there is nothing to report.
  '''
  return _metal_h_text(group_args(
    not_placed = METAL_ALKOXIDE_NOT_PLACED,
    unresolved = 'Alcohol H placed at metal sites with unresolved protonation',
    supplied = ('Supplied alcohol H at metal sites: '
      f'{ALKOXIDE_H_SUPPLIED_NOTE}')),
    not_placed, unresolved, supplied, hint)

def metal_bridging_text(not_placed=(), unresolved=(), supplied=(), hint=None):
  '''
  Write the report of O-H bridging two metals.

  Sites: bridging_metal_sites.

  Parameters
  ----------
  not_placed : sequence of (str, str)
    The H not placed, (label, contacts).
  unresolved : sequence of str
    The messages of the unresolved sites.
  supplied : sequence of (str, str, str)
    The supplied H kept (supplied_metal_h()), (label, contacts,
    connectivity).
  hint : str, optional
    How to drop the supplied H.

  Returns
  -------
  str
    The report; '' if there is nothing to report.
  '''
  return _metal_h_text(group_args(
    not_placed = METAL_BRIDGING_NOT_PLACED,
    unresolved = 'Hydroxyl H placed at bridging metal sites with unresolved '
      'protonation',
    supplied = ('Supplied hydroxyl H at bridging metal sites: '
      f'{BRIDGING_H_SUPPLIED_NOTE}')),
    not_placed, unresolved, supplied, hint)

def metal_nh_text(not_placed=(), unresolved=(), supplied=(), reported=(),
                  hint=None):
  '''
  Report of N-H at metals (metal_nh_sites): H not placed, unresolved sites,
  supplied H kept, and the other N-H next to a metal, left unchanged
  [(label, contacts)]; '' if there is nothing to report.
  '''
  return _metal_h_text(group_args(
    not_placed = METAL_NH_NOT_PLACED,
    unresolved = 'N-H placed at metal sites with unresolved protonation',
    supplied = 'Supplied N-H at metal sites: %s' % METAL_NH_SUPPLIED_NOTE,
    reported = 'N-H next to a metal, not changed'),
    not_placed, unresolved, supplied, hint, reported)

def metal_amine_text(converted=(), unresolved=(), supplied=(),
                     chain_starts=(), supplied_nh2=(), supplied_nh2_partly=(),
                     neutral=(), neutral_unresolved=(), neutral_off=()):
  '''
  Report of metal_bound_amines_as_nh2: NH3+ placed as NH2 [(label, contacts)],
  messages of sites left as NH3+, supplied NH3+ kept [(label, contacts)],
  metal-bound chain starts, one line each (C1c); neutral NH2 oriented,
  unresolved, and listed with the option off
  (orient_metal_bound_neutral_nh2()); '' if there is nothing to report.
  '''
  lines = []
  for title, entries in (
      (METAL_NEUTRAL_NH2_ORIENTED, neutral),
      ('Metal-bound neutral NH2, unresolved', neutral_unresolved),
      ('Metal-bound neutral NH2, not oriented (metal_bound_amines_as_nh2='
       'False)', neutral_off),
      (METAL_AMINE_CONVERTED, converted),
      ('Coordinating NH3+ left as NH3+ (unresolved)', unresolved),
      ('Supplied NH3+ at metal sites: kept as supplied; coordinating primary '
       'amines are usually NH2', supplied),
      ('Supplied NH2 at metal sites: kept as supplied, not completed to NH3',
       supplied_nh2),
      ('Supplied NH2 at metal sites, partly preserved (not completed to NH3)',
       supplied_nh2_partly),
      ('Metal-bound chain starts (a terminus or a break: NH2, never one H)',
       chain_starts)):
    if not entries: continue
    lines.append(title)
    for e in entries:
      lines.append('  ' + (e if isinstance(e, str) else '%s  (%s)' % e))
  return '\n'.join(lines)

# H that placement does not place (place_hydrogens.not_placed)
# -------------------------------------------------------------
# One record per H, made where placement drops it or does not add it
# (not_placed_record()): model_id, chain, resseq, icode, resname, altloc (the
# H's conformer), h_name, parent (the heavy atom the H is or would be on),
# cause (a key of NOT_PLACED_CAUSES) and detail (the link type, a metal
# contact, ...). Every H placement adds and then removes has exactly one.
# Two causes are records but not counted in the total of H not placed:
#  - no_dictionary, ccd_not_usable: one record per residue and conformer,
#    h_name '', counted as residues not assessed; what: the text that stands
#    for the H ('all H' if None);
#  - letters_differ: the H is placed, once instead of once per conformer of
#    its covalent partner; listed under its own heading.
# Not records: the rules (place_hydrogens.not_placed_rules), stated with a
# count: 'waters', the waters that end without H (placement leaves waters
# out), and 'free_form', the dictionary H entries of a peptide-like residue
# that are not added because they belong to its free form (_terminal_h()):
# the H on OXT, and all but one H on an N that a bond restraint joins to a C
# of another residue (a peptide bond; remove_peptide_bonded_free_form_h()),
# counted per model and per complete conformer (its atoms and the blank
# ones; an H/D pair is one site): a residue in conformers A and B counts
# twice. An N without that bond keeps its dictionary H; at a chain start,
# chain-start placement decides the H on N, and they are not counted.
# The section titles of the texts that list some causes with their contacts
METAL_THIOL_NOT_PLACED = ('Thiol H not placed: the S is bound to a metal, '
  'taken as thiolate')
METAL_SELENOL_NOT_PLACED = ('Selenol H not placed: the Se is bound to a '
  'metal, taken as selenolate')
METAL_ACID_NOT_PLACED = ('Acid H not placed: the acid is bound to a metal, '
  'taken as deprotonated')
METAL_BRIDGING_NOT_PLACED = ('Hydroxyl H not placed: the O bridges two '
  'metals, taken as deprotonated')
METAL_PHENOL_NOT_PLACED = ('Phenol, enol or N-OH H not placed: the O is bound '
  'to a metal, taken as deprotonated')
METAL_ALKOXIDE_NOT_PLACED = ('Alcohol H not placed: the O is bound to Ti, Zr, '
  'Hf, V, Mo or W, taken as alkoxide')
METAL_NH_NOT_PLACED = ('N-H not placed: backbone amide N, thymine/uracil N3, '
  'sulfonamide, azolium or lactam N bound to a metal, taken as deprotonated')
# a neutral NH2 (orient_metal_bound_neutral_nh2()) with a metal of
# AMINE_METAL_ELEMENTS this close to N but outside the coordination window
# (metal_amine_sites) is turned with its lone pair at the metal too: an
# orientation, both H kept (radical-SAM SAM/SAH N - Fe: 2.2-2.6 A)
NEUTRAL_NH2_NEAR = 2.6
METAL_NEUTRAL_NH2_ORIENTED = ('Metal-bound neutral NH2 placed with the lone '
  'pair at the metal (both H kept, at the dictionary angles)')
METAL_AMINE_CONVERTED = ('Coordinating NH3+ placed as NH2 (the metal takes '
  'the place of the H not placed; the two H are not parameterized for '
  'riding)')

# for missing_neighbour: an absent atom does not show that the data support
# adding it
COMPLETE_HINT = ('If the data support the missing atoms, complete the '
  'residue to get these H.')

def na_gap_title(n):
  '''Title of na_terminal_gap_text() for n ends.'''
  return ('%s inside a chain (chain breaks) got no hydroxyl H' %
    _plural(n, 'free nucleic-acid end'))

# key, short name (log), header (the reason), what the user can do (or None),
# the title of the section that lists the sites with their contacts (or None;
# 'na_gap' for na_gap_title()); placed: the H is placed (letters_differ);
# assessed: False for residues without a dictionary
NOT_PLACED_CAUSES = [group_args(key=k, short=s, title=t, hint=h, listed_in=l,
                                placed=(k in ('letters_differ', 'lone_parent')),
                                assessed=(k not in ('no_dictionary',
                                                    'ccd_not_usable')))
  for k, s, t, h, l in (
  ('no_dictionary', 'no dictionary, not assessed',
   'No dictionary for the residue (library, CCD or restraint files): not '
   'assessed, no H placed on it', 'Supply a restraint CIF for the residue.',
   None),
  ('ccd_not_usable', 'CCD entry could not be used, not assessed',
   'The CCD entry of the residue could not be used, and the library and the '
   'restraint files have none: not assessed, no H placed on it',
   'Supply a restraint CIF for the residue.', None),
  ('no_restraints', 'no restraints in the processed model',
   'The residue has no bonds in the processed model',
   'Check that its restraints apply to its atom names.', None),
  ('unknown_atoms', 'residue with atom names not in its dictionary',
   'These H of residues with atom names not in their dictionary are not '
   'placed', 'Rename the atoms to match the dictionary, or supply a '
   'restraint CIF.', None),
  ('parent_missing', 'parent atom not in the model',
   'The parent atom is not in the model', 'Check whether the parent is '
   'missing from an incomplete residue or absent because of a link or '
   'modification not identified here.', None),
  ('link_leaving', 'parent replaced by a link',
   'The parent atom is a leaving atom of a link (e.g. O1 of a sugar linked '
   'through C1): the link replaces it', None, None),
  ('missing_neighbour', 'incomplete side chain',
   'A heavy neighbour of the parent atom is missing (incomplete side chain)',
   COMPLETE_HINT, None),
  ('riding_refused', 'riding H refused',
   'Riding H could not parameterize the H, although its parent atom has all '
   'its heavy neighbours', 'Check the restraints at the parent atom.', None),
  ('not_parameterized', 'not parameterized',
   'Not enough restraints to parameterize the H',
   'Check the restraints at the parent atom (bonds, angles, dihedrals, '
   'links).', None),
  ('tertiary_amide', 'tertiary amide N',
   'The backbone N is a tertiary amide (three heavy neighbours)', None, None),
  ('no_h_in_dictionary', 'no H on N in the dictionary',
   'The dictionary has no H on this N (a peptide entry without its leaving '
   'atoms whose N has one heavy neighbour)',
   'Supply a restraint CIF that has the H.', None),
  ('no_terminal_form', 'no terminal form for this N',
   'No terminal form for this N (an amine N with CA and a second carbon at '
   'a chain start or in a free amino acid; no H on it in the dictionary and '
   'no modification of the library that fits)',
   'Supply a restraint CIF that has the H.', None),
  ('link', 'link',
   'The parent atom takes part in a link (disulfide, covalent link, ...)',
   None, None),
  ('esterified_o', 'ester or ether O',
   'The O has two heavy neighbours (ester or ether O), or is the terminal O '
   'of a phosphodiester that bridges to another residue', None, None),
  ('link_angle', 'H the link replaces',
   'A link keeps another H on the same parent atom (e.g. ND2 of Asn linked '
   'to NAG)', None, None),
  ('metal_thiolate', 'metal thiolate',
   'Thiol S bound to a metal, taken as thiolate', None,
   METAL_THIOL_NOT_PLACED),
  ('metal_selenolate', 'metal selenolate',
   'Selenol Se bound to a metal, taken as selenolate', None,
   METAL_SELENOL_NOT_PLACED),
  ('metal_acid', 'metal-bound acid',
   'Acid bound to a metal, taken as deprotonated', None,
   METAL_ACID_NOT_PLACED),
  ('metal_bridging', 'O bridging two metals',
   'Hydroxyl O bridging two metals, taken as deprotonated', None,
   METAL_BRIDGING_NOT_PLACED),
  ('metal_phenolate', 'metal phenolate',
   'Phenol, enol or N-OH O bound to a metal, taken as deprotonated', None,
   METAL_PHENOL_NOT_PLACED),
  ('metal_alkoxide', 'metal alkoxide',
   'Alcohol O bound to Ti, Zr, Hf, V, Mo or W, taken as alkoxide', None,
   METAL_ALKOXIDE_NOT_PLACED),
  ('metal_nh', 'metal-bound N',
   'Backbone amide N, thymine/uracil N3, sulfonamide, azolium or lactam N '
   'bound to a metal, taken as deprotonated', None, METAL_NH_NOT_PLACED),
  ('metal_amine', 'metal-bound amine',
   'Metal-bound primary amine placed as NH2 (metal_bound_amines_as_nh2)',
   None, METAL_AMINE_CONVERTED),
  ('na_gap_end', 'nucleic-acid chain break',
   'Free nucleic-acid end at a chain break', None, 'na_gap'),
  ('on_own_mate', 'within 0.5 A of its own symmetry mate, left out',
   'The H would be within 0.5 A of its own symmetry mate, where the X-ray '
   'structure moves it onto the symmetry element and a polymer file may not '
   'read back: left out',
   'Look at the contact of the parent atom with its own symmetry mate: a '
   'heavy atom this close to its mate is a defect of the model, or its '
   'occupancy should be below 1.', None),
  ('lone_parent', 'placed as free H (parent without heavy neighbour)',
   'H placed as free atoms, oriented by H-bonds and clearance '
   '(mmtbx.hydrogens.lone_parent_h): the parent atom has no heavy '
   'neighbour (an ion such as NH4+), so riding H cannot parameterize them',
   None, None),
  ('letters_differ', 'placed, not split per conformer',
   "H placed once, not split: the residue's altloc letters differ from its "
   "covalent partner's", None, None),
  )]

# UNL: mon_lib_query() does not look for its restraints (two lines of
# reduce2's stop; joined in the description)
UNL_ADVICE = ('a restraint CIF for UNL is not used. Identify the component '
  'and give it its', 'component ID in the model and in the restraint file.')

def not_placed_record(atom, cause, parent='', detail='', h_name=None,
                      what=None):
  '''
  One record of not_placed (the fields: see NOT_PLACED_CAUSES). atom: the H;
  with h_name, an atom of the H's residue and conformer. what: for a record
  without h_name, the text that stands for the H.
  '''
  ag = atom.parent()
  rg = ag.parent()
  chain = rg.parent()
  return group_args(model_id = chain.parent().id.strip(),
    chain = chain.id.strip(), resseq = rg.resseq.strip(),
    icode = rg.icode.strip(), resname = ag.resname.strip(),
    altloc = ag.altloc.strip(),
    h_name = atom.name.strip() if h_name is None else h_name,
    parent = parent, cause = cause, detail = detail, what = what)

# hierarchy.extract_xray_structure(): an atom closer than this to its own
# symmetry mate is moved onto the symmetry element (min_distance_sym_equiv),
# unless its occupancy is not 1
OWN_MATE_DISTANCE = 0.5
OWN_MATE_SUPPLIED = ('Supplied H within 0.5 A of their own symmetry mate, '
  'kept (the written file may not read back: "Polymer crosses special '
  'position")')

def _has_symmetry_elements(crystal_symmetry):
  return not (crystal_symmetry is None
    or crystal_symmetry.unit_cell() is None
    or crystal_symmetry.space_group() is None
    or crystal_symmetry.space_group().order_z() == 1)

def h_origins(model, existing_h=None):
  """
  Which H and D of a model were in the input, and the parent of each.

  For leave_out_h_on_own_mate(), taken while the restraints of the model
  describe its hierarchy. By atom (memory_id()), so it holds through later
  renames and deletions in the same hierarchy.

  Parameters
  ----------
  model : mmtbx.model.manager
    The model, after placement and before atoms are removed.
  existing_h : set, optional
    The keys (residue part, altloc, name) of the H and D of the input, as
    place_hydrogens keeps them. None: every H and D is of the input.

  Returns
  -------
  group_args
    supplied (the set of the memory_id() of these H and D) and parents
    ({memory_id() of an H or D: memory_id() of its parent}). parents has
    only H with one covalent partner that is bonded as x,y,z (it can be
    bonded as a symmetry copy too), and is empty without symmetry elements
    or without matching restraints.
  """
  hierarchy = model.get_hierarchy()
  atoms = hierarchy.atoms()
  result = group_args(supplied = set(), parents = {})
  parts = None if existing_h is None else residue_parts(hierarchy)
  for a in atoms:
    if a.element.strip().upper() not in ('H', 'D'): continue
    if existing_h is None or (parts[a.parent().memory_id()] +
        (a.parent().altloc, a.name)) in existing_h:
      result.supplied.add(a.memory_id())
  grm = model.get_restraints_manager()
  if grm is None or not _has_symmetry_elements(model.crystal_symmetry()) \
      or grm.geometry.bond_params_table.size() != atoms.size():
    return result
  for i, partners in covalent_h_partners(model).items():
    if len(partners) != 1: continue
    j, bonds = list(partners.items())[0]
    if any(b.sym_op == 'x,y,z' for b in bonds):
      result.parents[atoms[i].memory_id()] = atoms[j].memory_id()
  return result

def leave_out_h_on_own_mate(hierarchy, crystal_symmetry, origins=None):
  """
  Remove every added H or D that is on its own symmetry mate.

  That is one that the X-ray structure of the hierarchy would move onto a
  symmetry element (the test of hierarchy.extract_xray_structure(): closer
  than OWN_MATE_DISTANCE to its own mate, occupancy 1). A
  pdb_interpretation without allow_polymer_cross_special_position stops on
  such an H of a polymer. Not an H whose parent is brought onto itself by
  the same operators: it belongs on the element. Not in water.

  The parent is the bonded atom of origins; for an H without one, the
  nearest heavy atom of its residue (same or blank altloc).

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    Changed in place.
  crystal_symmetry : cctbx.crystal.symmetry
    Nothing is done without a cell or in a space group of order 1.
  origins : group_args, optional
    h_origins() of the model of this hierarchy. Its supplied H stay and are
    returned as kept. None: every H and D counts as added.

  Returns
  -------
  group_args
    left_out and kept: for each H removed and each supplied H on its own
    mate a group_args with record (not_placed_record(), cause on_own_mate;
    detail: the distance of the parent to its own mate, by the operators
    that move the parent) and label.
  """
  result = group_args(left_out = [], kept = [])
  if not _has_symmetry_elements(crystal_symmetry): return result
  sps = crystal_symmetry.special_position_settings(
    min_distance_sym_equiv = OWN_MATE_DISTANCE)
  unit_cell = crystal_symmetry.unit_cell()
  by_id = None
  for atom in list(hierarchy.atoms()):
    if atom.element.strip().upper() not in ('H', 'D') or atom.occ != 1:
      continue
    ag = atom.parent()
    if get_class(ag.resname.strip()) == 'common_water': continue
    site_symmetry = sps.site_symmetry(site_cart = atom.xyz)
    if site_symmetry.is_point_group_1(): continue
    bonded = None
    if origins is not None and atom.memory_id() in origins.parents:
      if by_id is None:
        by_id = dict((a.memory_id(), a) for a in hierarchy.atoms())
      bonded = by_id.get(origins.parents[atom.memory_id()])
    if bonded is None:
      heavy = [a for a in ag.parent().atoms()
        if a.element.strip().upper() not in ('H', 'D')
        and a.parent().altloc in ('', ag.altloc)]
      if heavy:
        bonded = min(heavy, key = lambda a: a.distance(atom))
    parent, detail = '', ''
    if bonded is not None:
      parent = bonded.name.strip()
      on_parent = set(str(m) for m in sps.site_symmetry(
        site_cart = bonded.xyz).matrices())
      moving = [m for m in site_symmetry.matrices()
        if str(m) not in on_parent]
      # the parent is on the same element
      if not moving: continue
      frac = unit_cell.fractionalize(bonded.xyz)
      detail = '%s %.2f A from its own symmetry mate' % (parent, min(
        unit_cell.distance(frac, m * frac) for m in moving))
    entry = group_args(
      record = not_placed_record(atom, 'on_own_mate', parent, detail),
      label = atom.id_str().replace('pdb=', '').strip('"'))
    if origins is not None and atom.memory_id() in origins.supplied:
      result.kept.append(entry)
    else:
      result.left_out.append(entry)
      ag.remove_atom(atom)
  return result

def _own_mate_entry(name, record):
  """'<name> on <parent> (<detail>)' for the record of an H on its own mate"""
  text = name
  if record.parent: text += ' on %s' % record.parent
  if record.detail: text += ' (%s)' % record.detail
  return text

def own_mate_log_lines(result):
  """
  The lines on a result of leave_out_h_on_own_mate() for a log.

  Parameters
  ----------
  result : group_args
    What leave_out_h_on_own_mate() returned.

  Returns
  -------
  list of str
    One line per H left out, then one per supplied H kept.
  """
  return ['H left out, within %s A of its own symmetry mate: %s' % (
      OWN_MATE_DISTANCE, _own_mate_entry(e.label, e.record))
      for e in result.left_out] + \
    ['%s: %s' % (OWN_MATE_SUPPLIED, _own_mate_entry(e.label, e.record))
      for e in result.kept]

def own_mate_supplied_text(result, with_model=False):
  """
  The supplied H that leave_out_h_on_own_mate() kept, for the description.

  Parameters
  ----------
  result : group_args
    What leave_out_h_on_own_mate() returned.
  with_model : bool
    Name the model of each residue.

  Returns
  -------
  str
    A title line with the number of H, then one line per H: its residue,
    its name, its parent and the distance of the parent to its own mate.
    '' if no supplied H was kept.
  """
  if not result.kept: return ''
  lines = ['%s: %d H' % (OWN_MATE_SUPPLIED, len(result.kept))]
  for e in result.kept:
    lines.append('  %s: %s' % (not_placed_residue(e.record, with_model),
      _own_mate_entry(e.record.h_name, e.record)))
  return '\n'.join(lines)

def not_placed_residue(r, with_model):
  '''"model 2 LYS A 35A conformer B" for record r; the model only with_model.'''
  label = '%s %s %s%s' % (r.resname, r.chain, r.resseq, r.icode)
  if with_model: label = 'model %s %s' % (r.model_id, label)
  if r.altloc: label += ' conformer %s' % r.altloc
  return label

def _plural(n, word):
  return '%d %s%s' % (n, word, '' if n == 1 else 's')

def _not_placed_by_cause(records):
  # (cause, its records) in NOT_PLACED_CAUSES order
  by_cause = {}
  for r in records:
    by_cause.setdefault(r.cause, []).append(r)
  return [(c, by_cause[c.key]) for c in NOT_PLACED_CAUSES if c.key in by_cause]

def _not_placed_residues(records, with_model):
  # [(residue label, its records)] in the order of the records
  order, by_res = [], {}
  for r in records:
    label = not_placed_residue(r, with_model)
    if label not in by_res:
      by_res[label] = []
      order.append(label)
    by_res[label].append(r)
  return [(label, by_res[label]) for label in order]

def _residue_count(records):
  # residues, a residue's conformers counted once
  return len(set((r.model_id, r.chain, r.resseq, r.icode, r.resname)
                 for r in records))

def _not_placed_counts(records):
  # '7 H, 5 residues'; records without an H name: '2 residues'
  named = [r for r in records if r.h_name]
  if not named:
    return _plural(_residue_count(records), 'residue')
  return '%d H, %s' % (len(named), _plural(_residue_count(named), 'residue'))

def _not_placed_head(records):
  # the H not placed and the residues not assessed; None if there is none
  causes = dict((c.key, c) for c in NOT_PLACED_CAUSES)
  missing = [r for r in records
             if not causes[r.cause].placed and causes[r.cause].assessed]
  unassessed = [r for r in records if not causes[r.cause].assessed]
  parts = []
  if missing: parts.append('H atoms not placed: %s' % _not_placed_counts(
    missing))
  for key, why in (('no_dictionary', 'no dictionary'),
                   ('ccd_not_usable', 'CCD entry could not be used')):
    rs = [r for r in unassessed if r.cause == key]
    if rs: parts.append('not assessed (%s): %s' % (why,
      _plural(_residue_count(rs), 'residue')))
  return '; '.join(parts) or None

def _not_placed_rules(rules, water_rule):
  # the rules, stated once with their count; water_rule: the option that
  # gives waters H ('' for no option name, None for no water line)
  parts = []
  n = rules.get('waters', 0)
  if n and water_rule is not None:
    text = '%s %s no H' % (_plural(n, 'water'), 'gets' if n == 1 else 'get')
    text += ' (%s)' % water_rule if water_rule else ' from placement'
    parts.append(text)
  n = rules.get('free_form', 0)
  if n:
    parts.append('%d dictionary H %s of peptide-like residues not added '
      '(free form: the H on OXT, and all but one H on an N with a peptide '
      'bond; counted per model and conformer)' % (n,
      'entry' if n == 1 else 'entries'))
  return parts

def _pointer(cause, records):
  if cause.listed_in == 'na_gap': return na_gap_title(len(records))
  return cause.listed_in

def not_placed_text(records, rules, with_model=False, water_rule=''):
  '''
  The full list of not_placed (description file): one header per cause with
  the reason and what to do, then one line per residue and conformer with
  its H on each parent. A cause whose sites another section lists with their
  contacts gets its count and that section's title. rules and water_rule:
  see _not_placed_rules(). '' if there is nothing.
  '''
  head = _not_placed_head(records)
  rule_parts = _not_placed_rules(rules, water_rule)
  lines = []
  if head: lines.append(head)
  if rule_parts:
    lines.append('Rules, not listed: %s.' % '; '.join(rule_parts))
  for cause, rs in _not_placed_by_cause(records):
    if lines: lines.append('')
    lines.append('%s: %s' % (cause.title, _not_placed_counts(rs)))
    hints = [cause.hint] if cause.hint else []
    if cause.key == 'no_dictionary' and 'UNL' in [r.resname for r in rs]:
      if not [r for r in rs if r.resname != 'UNL']: hints = []
      hints.append('UNL: ' + ' '.join(UNL_ADVICE))
    if hints: lines.append('  What to do: ' + hints[0])
    lines.extend('  ' + h for h in hints[1:])
    if cause.listed_in is not None:
      lines.append("  Listed in full under '%s'." % _pointer(cause, rs))
      continue
    for label, res_records in _not_placed_residues(rs, with_model):
      groups, order = {}, []
      for r in res_records:
        key = (r.parent, r.detail)
        if key not in groups:
          groups[key] = []
          order.append(key)
        groups[key].append(r.h_name or r.what or 'all H')
      parts = []
      for parent, detail in order:
        text = ' '.join(groups[(parent, detail)])
        if parent: text += ' on %s' % parent
        if detail: text += ' (%s)' % detail
        parts.append(text)
      lines.append('  %s: %s' % (label, '; '.join(parts)))
  return '\n'.join(lines)

def not_placed_summary(records, rules, with_model=False, see=None, n_shown=3,
                       water_rule=''):
  '''
  The short report of not_placed (log): counts per cause and the first
  n_shown residues, without their conformers; see: where the full list is
  (e.g. 'the description file'). '' if there is nothing.
  '''
  head = _not_placed_head(records)
  rule_parts = _not_placed_rules(rules, water_rule)
  lines = []
  if head: lines.append(head)
  placed = []
  for cause, rs in _not_placed_by_cause(records):
    residues = []
    for r in rs:
      label = not_placed_residue(group_args(**dict(r.__dict__, altloc='')),
        with_model)
      # a residue not assessed: what stands for its H
      if not cause.assessed and r.what: label += ' (%s)' % r.what
      if label not in residues: residues.append(label)
    shown = ', '.join(residues[:n_shown])
    if len(residues) > n_shown: shown += ', ...'
    # placed H (letters_differ): a heading of their own, not under the head
    if cause.placed:
      placed.append('H %s: %s: %s' % (cause.short, _not_placed_counts(rs),
        shown))
    else:
      lines.append('  %s: %s: %s' % (cause.short, _not_placed_counts(rs),
        shown))
  # rules and the pointer: indented under the head, else lines of their own;
  # the placed heading comes last, so nothing reads as part of it
  indent = '  ' if head else ''
  if rule_parts:
    lines.append('%sRules, not listed: %s.' % (indent, '; '.join(rule_parts)))
  if see and records:
    lines.append('%sFull list: see %s.' % (indent, see))
  lines.extend(placed)
  return '\n'.join(lines)

# ==============================================================================

def dictionary_heavy_degree(mon_lib_srv, atom):
  '''
  Number of heavy (non-H) neighbours of atom in the dictionary of its
  residue; None without a dictionary or when the atom name is not in it.
  '''
  try: cc = mon_lib_srv.get_comp_comp_id_direct(atom.parent().resname.strip())
  except Exception: cc = None
  if cc is None: return None
  ad = cc.atom_dict()
  name = atom.name.strip()
  if name not in ad: return None
  n = 0
  for b in cc.bond_list:
    for x, y in [(b.atom_id_1, b.atom_id_2), (b.atom_id_2, b.atom_id_1)]:
      if x == name and y in ad and ad[y].type_symbol not in ('H', 'D'): n += 1
  return n

def get_reduce_pdb_interpretation_params(use_neutron_distances):
  '''
  Create pdb_interpretation parameter scope.
  Do this in a function so other programs (reduce2) can use the same parameters
  '''
  p = mmtbx.model.manager.get_default_pdb_interpretation_params()
  p.pdb_interpretation.restraints_library.cdl=False # XXX this triggers a bug !=360
  p.pdb_interpretation.clash_guard.nonbonded_distance_threshold=None
  p.pdb_interpretation.disable_uc_volume_vs_n_atoms_check=True
  p.pdb_interpretation.use_neutron_distances = use_neutron_distances
  p.pdb_interpretation.proceed_with_excessive_length_bonds=True
  p.pdb_interpretation.allow_polymer_cross_special_position=True
  #p.pdb_interpretation.automatic_linking.link_metals = True
  p.pdb_interpretation.automatic_linking.link_residues = True
  p.pdb_interpretation.automatic_linking.exclude_hydrogens_from_bonding_decisions = True
  # placement adds every dictionary H, also those whose parent is absent, and
  # drops the isolated ones after process(): a cap would attach such a
  # placeholder to the neighbour (H of a SER without N on CA). Callers that
  # process a finished model, which may carry caps, set it back to True.
  p.pdb_interpretation.recognize_capping_h = False
  #
  return p

# ==============================================================================

def h1_h2_from_A_X_d_angles(A, X, d, ang1_deg, ang2_deg):
    """
    AI generated code.

    In 3D. Find coordinates of point H1 and H2, if we know both are distanced by
    d from point X, we know the angle (H1,X,A) and (H2,X,A), and we know that H1
    and H2 do not overlap, and all H1,H2,A,X belong to the plane. Coordinates of
    points A,X are known. Need a function in python. Angles are in degrees. Only
    inputs are: coordinates of A and X, distance d and two angles H1XA and H2XA.
    Use pure python. If solution is not unique, just pick any one.

    Pure-python 3D construction of one valid pair (H1, H2), choosing an
    arbitrary plane.

    Inputs:
      A, X: (x,y,z) tuples/lists
      d: distance from X to each Hi
      ang1_deg: angle(H1, X, A) in degrees
      ang2_deg: angle(H2, X, A) in degrees

    Returns:
      (H1, H2) as two (x,y,z) tuples

    Raises:
      ValueError on degenerate/unsatisfiable cases (e.g. A==X, d<0, forced
      overlap).
    """
    # -------- basic vector ops --------
    def v_sub(a, b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
    def v_add(a, b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
    def v_mul(s, v): return (s*v[0], s*v[1], s*v[2])
    def dot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
    def norm(v): return math.sqrt(dot(v, v))
    def unit(v, eps=1e-12):
      n = norm(v)
      if n < eps:
        raise ValueError("Cannot normalize near-zero vector.")
      return (v[0]/n, v[1]/n, v[2]/n)
    def proj_perp(ref, u):
      # component of ref perpendicular to u: ref - (ref·u)u
      return v_sub(ref, v_mul(dot(ref, u), u))
    def dist(a, b):
      return norm(v_sub(a, b))
    # -------- input checks --------
    if d < 0:
      raise ValueError("d must be non-negative.")
    AX = v_sub(A, X)
    if norm(AX) < 1e-12:
      raise ValueError("A and X coincide; angle(H, X, A) is undefined.")
    # u = direction from X to A
    u = unit(AX)
    # Choose an arbitrary but deterministic plane through line XA
    # by picking a reference axis not parallel to u.
    ref = (0.0, 0.0, 1.0)
    if abs(dot(u, ref)) > 0.99:
      ref = (0.0, 1.0, 0.0)
    v_raw = proj_perp(ref, u)
    if norm(v_raw) < 1e-12:
      # extremely rare fallback
      ref = (1.0, 0.0, 0.0)
      v_raw = proj_perp(ref, u)
    v = unit(v_raw)
    def point_for(theta_deg, sign):
      th = math.radians(theta_deg)
      c = math.cos(th)
      s = math.sin(th)
      direction = v_add(v_mul(c, u), v_mul(sign * s, v))
      return v_add(X, v_mul(d, direction))
    # Try sign combinations until H1 and H2 don't overlap
    candidates = [
        (+1.0, -1.0),
        (-1.0, +1.0),
        (+1.0, +1.0),
        (-1.0, -1.0),
    ]
    for s1, s2 in candidates:
      H1 = point_for(ang1_deg, s1)
      H2 = point_for(ang2_deg, s2)
      if dist(H1, H2) > 1e-9:
        return H1, H2
    # If we got here, overlap is unavoidable for these inputs
    # (e.g. d=0, angles 0/180, etc.)
    raise ValueError(
    "Cannot produce distinct H1 and H2 for these inputs (overlap unavoidable).")

def find_H1_H2(X, d, angle_deg):
  """
  AI generated code.

  Prompt: In 3D. Find coordinates of point H1 and H2, if we know both are
  distanced by
  d from point X, we know the angle (H1,X,H2). Coordinates of
  point X are known. Need a function in python. Angle is in degrees. Only
  inputs are: coordinates X, distance d and angle H1XH2.
  Use pure python. If solution is not unique, just pick any one.
  Return one pair (H1, H2) in 3D such that:
    |H1 - X| = d
    |H2 - X| = d
    angle(H1, X, H2) = angle_deg  (in degrees)

  Picks a convenient solution in the XY-plane.
  """
  x, y, z = map(float, X)
  d = float(d)
  if d < 0: raise ValueError("d must be non-negative")
  # If d == 0, both points must coincide with X
  if d == 0: return (x, y, z), (x, y, z)
  theta = math.radians(angle_deg)
  # Choose direction for H1 along +x axis from X
  H1 = (x + d, y, z)
  # Place H2 at the requested angle from H1 around X in the XY-plane
  H2 = (x + d * math.cos(theta),
        y + d * math.sin(theta),
        z)
  return H1, H2

def _water_oh_targets(model, use_neutron_distances):
  '''O-H length and H-O-H angle from the HOH restraints; constants if absent'''
  d = 0.98 if use_neutron_distances else 0.85
  angle = 103.91
  comp = model.get_mon_lib_srv().get_comp_comp_id_direct("HOH")
  if comp is not None:
    for bond in comp.bond_list:
      value = bond.value_dist_neutron if use_neutron_distances \
        else bond.value_dist
      if value is not None:
        d = value
        break
    for a in comp.angle_list:
      if a.value_angle is not None:
        angle = a.value_angle
        break
  return d, angle

def workaround_002(model, selection, use_neutron_distances=False):
  d, angle = _water_oh_targets(model, use_neutron_distances)
  h = model.get_hierarchy()
  atoms = h.atoms()
  for m in h.models():
    for c in m.chains():
      for con in c.conformers():
        for r in con.residues():
          if not get_class(name=r.resname) == "common_water": continue
          three = r.atoms().extract_i_seq()
          #assert three in selection
          # only this residue's own O: exactly one O and two H/D
          o = [a for a in r.atoms() if a.element.strip().upper() == "O"]
          ij = [a.i_seq for a in r.atoms()
                if a.element.strip().upper() in ("H", "D")]
          if len(o) != 1 or len(ij) != 2: continue
          p1, p2 = find_H1_H2(X=o[0].xyz, d=d, angle_deg=angle)
          atoms[ij[0]].xyz = p1
          atoms[ij[1]].xyz = p2
  # direct xyz edits: keep the X-ray structure in step
  model.set_sites_cart(model.get_sites_cart())

def _chiral_volume(c, a, b, h):
  c, a, b, h = [matrix.col(x) for x in (c, a, b, h)]
  return (a - c).dot((b - c).cross(h - c))

# CH2 groups whose two H the CCD's ideal coordinates name with the opposite
# hand to the same entry's model coordinates. The model hand is the one reduce
# places and the one deposited models carry, so these read the model set.
# Verified group by group against reduce (1bzs, 2h34). Only where an authority
# exists: the CCD sets disagree in thousands of ligand groups, and nucleotides
# are the other way round (for C5' the ideal set is the right one), so this is
# a list of known-bad entries, not a preference for either set.
_CCD_MODEL_CH2 = {
  'ARG': ('CB', 'CG'),
  'ILE': ('CG1',),
  'LEU': ('CB',),
  'MET': ('CB', 'CG'),
  'MSE': ('CB', 'CG'),
  }

def _h_groups(elements, bond_pairs, sites, n_h, n_heavy):
  '''
  Heavy atoms with exactly n_h H and n_heavy heavy neighbours, all sites known.
  (2, 2) are the CH2 centres, (3, 1) the propellers (CH3, NH3).
  '''
  neighbors = {}
  for i, j in bond_pairs:
    neighbors.setdefault(i, []).append(j)
    neighbors.setdefault(j, []).append(i)
  result = []
  for p, ns in neighbors.items():
    if elements.get(p) in ('H', 'D'): continue
    hs = tuple(sorted(n for n in ns if elements.get(n) in ('H', 'D')))
    hv = tuple(sorted(n for n in ns if elements.get(n) not in ('H', 'D')))
    if len(hs) == n_h and len(hv) == n_heavy and all(n in sites for n in (p,)+hv+hs):
      result.append((p, hv, hs, sites))
  return result

def _dictionary_sites(source_info, resname):
  '''
  Ideal sites of resname from its restraint file, if it has coordinates
  (geostd ligands). One file can define several ligands with the same names.
  '''
  if not source_info or not source_info.startswith("file:"): return None
  import iotbx.cif
  try: cif_model = iotbx.cif.reader(file_path=source_info[5:].strip()).model()
  except Exception: return None
  for block_name, block in cif_model.items():
    if not ("_chem_comp_atom.atom_id" in block and "_chem_comp_atom.x" in block):
      continue
    names = block["_chem_comp_atom.atom_id"]
    if "_chem_comp_atom.comp_id" in block:
      comp_ids = [c.strip() for c in block["_chem_comp_atom.comp_id"]]
    elif block_name == "comp_%s" % resname:
      comp_ids = [resname] * len(names)
    else: continue
    xyz = zip(*[block["_chem_comp_atom.%s" % k] for k in "xyz"])
    sites = dict((name.strip('"'), tuple(float(v) for v in t))
      for comp_id, name, t in zip(comp_ids, names, xyz)
      if comp_id == resname and "?" not in t and "." not in t)
    if sites: return sites
  return None

def _ccd_describes(cc, resname):
  '''
  False if resname's restraints come from a user file: the CCD may use the code
  for another molecule (CCD LIG is C15H11N3). geostd/mon_lib and reduce2's own
  auto_<code> dictionaries are built from the CCD.
  '''
  if cc is None: return True
  parts = str(cc.source_info).replace("file:", "").strip().replace("\\", "/").split("/")
  return ("chem_data" in parts or
          (parts[-1].startswith("auto_") and parts[-1][5:].strip() == resname))

def _h_references(resname, mon_lib_srv, cache, n_h=2, n_heavy=2):
  '''
  CH2 centres (2, 2) or propellers (3, 1) with reference sites. CCD first: it
  defines PDB names, and geostd amino acids carry no coordinates. Then the
  restraint dictionary, for ligands whose H names differ from the CCD (VPH).
  geostd MAN names H61/H62 opposite to the CCD. A user restraint file is used
  alone.

  Sites are the CCD's ideal coordinates, except for the CH2 groups in
  _CCD_MODEL_CH2 (see there). Each set is used whole, never mixed in a group.
  For propellers the two CCD sets agree in 94% of groups, so the ideal set is
  taken as it comes.
  '''
  cache_key = (resname, n_h)
  if cache_key in cache: return cache[cache_key]
  from mmtbx.chemical_components import get_cif_dictionary
  result = []
  try: cc = mon_lib_srv.get_comp_comp_id_direct(resname)
  except Exception: cc = None
  cc_cif = None
  if _ccd_describes(cc, resname):
    try: cc_cif = get_cif_dictionary(resname)
    except Exception: cc_cif = None
  if cc_cif:
    elements = {}
    sites = {'model': {}, 'ideal': {}}
    for a in cc_cif.get('_chem_comp_atom', []):
      elements[a.atom_id] = a.type_symbol.strip().upper()
      for key, fmt in (('model', "model_Cartn_%s"),
                       ('ideal', "pdbx_model_Cartn_%s_ideal")):
        t = [getattr(a, fmt % k, "?") for k in "xyz"]
        if "?" not in t and "." not in t:
          sites[key][a.atom_id] = tuple(float(v) for v in t)
    bond_pairs = [(b.atom_id_1, b.atom_id_2)
      for b in cc_cif.get('_chem_comp_bond', [])]
    # the listed groups first, so name_prochiral_h takes them over the ideal set
    fix = _CCD_MODEL_CH2.get(resname, ()) if n_h == 2 else ()
    if fix:
      result += [g for g in _h_groups(elements, bond_pairs, sites['model'],
                                      n_h, n_heavy) if g[0] in fix]
    result += _h_groups(elements, bond_pairs, sites['ideal'], n_h, n_heavy)
  try: cc = mon_lib_srv.get_comp_comp_id_direct(resname)
  except Exception: cc = None
  if cc is not None:
    sites = _dictionary_sites(cc.source_info, resname)
    if sites:
      elements = dict((a.atom_id, a.type_symbol.strip().upper())
        for a in cc.atom_list)
      result += _h_groups(elements, [(b.atom_id_1, b.atom_id_2)
        for b in cc.bond_list], sites, n_h, n_heavy)
  cache[cache_key] = result
  return result

def _deciding_torsions(resname, mon_lib_srv, cache):
  '''
  {H name: [(atom names, ideal, periodicity)]}: the dictionary torsions that
  put one H of a propeller at one site, so they name it: the H at an end, the
  other end heavy, periodicity 1 or CONST (0). Period 3 (GeoStd's methyls)
  fits each H at every site and names nothing. The CCD fallback has per-H
  torsions of period 1 from the CCD's coordinates. Alternative ideals
  (alt_value_angle) are not looked at: no dictionary gives them to an H.
  '''
  key = ('torsions', resname)
  if key in cache: return cache[key]
  result = {}
  try: cc = mon_lib_srv.get_comp_comp_id_direct(resname)
  except Exception: cc = None
  if cc is not None:
    element = dict((a.atom_id, (a.type_symbol or '').strip().upper())
      for a in cc.atom_list)
    for t in cc.tor_list:
      if t.value_angle is None: continue
      const = t.value_angle_esd in (None, 0)
      period = 0 if const else (t.period or 0)
      if period not in (0, 1): continue
      names = (t.atom_id_1, t.atom_id_2, t.atom_id_3, t.atom_id_4)
      for h, third in ((names[0], names[3]), (names[3], names[0])):
        if element.get(h) not in ('H', 'D'): continue
        if element.get(third) in ('H', 'D', None): continue
        result.setdefault(h, []).append((names, float(t.value_angle), period))
  cache[key] = result
  return result

def _torsion_names(atoms, p, hv, hs, sites, torsions):
  '''
  The names of a propeller's three H from its deciding torsions (see
  _deciding_torsions): the permutation of the names over the three sites that
  meets them best, by the sum of the residuals; within 1 deg of it, the
  permutation with the reference's handedness, then the current names.
  None if no H of the group has a deciding torsion about p and hv[0].
  atoms: the residue's atoms by name; sites: the reference sites.
  Returns [(H atom, name it gets)].
  '''
  from itertools import permutations
  from scitbx.math import dihedral_angle
  axis = set((p, hv[0]))
  deciding = {}
  for h in hs:
    for names, ideal, period in torsions.get(h, []):
      if set(names[1:3]) != axis or not all(n in atoms for n in names): continue
      deciding.setdefault(h, []).append((names, ideal, period))
  if not deciding: return None
  sites_now = dict((h, atoms[h].xyz) for h in hs)
  def residual(names, ideal, period, h_site):
    xyz = [h_site if n in hs else atoms[n].xyz for n in names]
    d = dihedral_angle(sites=xyz, deg=True)
    if d is None: return 180.
    return abs(geometry_restraints.angle_delta_deg(angle_1=d, angle_2=ideal,
      periodicity=max(1, period)))
  v_ref = _chiral_volume(sites[p], *[sites[n] for n in (hs[0], hs[1], hv[0])])
  scored = []
  for perm in permutations(hs):
    # name hs[k] goes to the atom now named perm[k]
    cost = sum(residual(names, ideal, period, sites_now[perm[k]])
      for k, h in enumerate(hs) for names, ideal, period in deciding.get(h, []))
    v = _chiral_volume(atoms[p].xyz, sites_now[perm[0]], sites_now[perm[1]],
      atoms[hv[0]].xyz)
    hand = abs(v_ref) >= 0.5 and abs(v) >= 0.5 and (v_ref > 0) == (v > 0)
    scored.append((cost, hand, perm == tuple(hs), perm))
  best = min(c[0] for c in scored)
  near = [c for c in scored if c[0] <= best + 1.]
  near.sort(key=lambda c: (not c[1], not c[2], c[0]))
  perm = near[0][3]
  return [(atoms[perm[k]], h) for k, h in enumerate(hs)]

def name_prochiral_h(hierarchy, mon_lib_srv, kinds=(2, 3), handedness=True):
  '''
  Riding places the two H of a CH2 in processing order, so about half get each
  other's name (1akg: 16 of 38 vs CCD), and it numbers a propeller (CH3, NH3)
  the other way round than the CCD does, every time: the H are still superposed
  when parameterization.check_propeller_order looks at them, so the order comes
  out of the riding frame instead. Swap names to match the reference chirality.
  Only names change; no atom moves, and the swap survives a later riding
  idealization, which follows the H positions it finds.

  A propeller whose H have torsion restraints that tell the H apart (period 1
  or CONST with a heavy third atom: the CCD fallback, some GeoStd entries) is
  named by them instead, all three names (_torsion_names): the handedness alone
  cannot say which of the three sites riding gave the target, and riding puts
  it on whichever H's torsion came last. Period-3 propellers (all standard
  residues) keep the handedness rule; their restraints cannot decide.

  kinds selects the groups: 2 the CH2 centres, 3 the propellers. The CH2 are
  named before exclude_H_on_links, which picks the H a link drops by position,
  the propellers after it: a linked methyl (BGS CS in 2b5z) is a CH2 by then,
  no longer matches a three-H reference and keeps the surviving names it had.

  handedness=False: only the propellers named by their torsions; reduce2 calls
  it so after the Optimizer, which turns a methyl as a symmetric group and
  may end 120 deg from where the names were given.

  Returns the renames made, in order, as (parent, moves): moves is a tuple of
  (atom, old name, new name), the names as written and fixed when the rename
  is made (a later rename of the same atom does not change them). A swap has
  two moves; a propeller named by its torsions has all its moves in one
  record, applied at once.
  '''
  cache, done, swaps = {}, set(), []
  for m in hierarchy.models():
    for c in m.chains():
      for conformer in c.conformers():
        for r in conformer.residues():
          resname = r.resname.strip()
          groups = []
          if 2 in kinds:
            groups += [(2, g) for g in
                        _h_references(resname, mon_lib_srv, cache, 2, 2)]
          if 3 in kinds:
            groups += [(3, g) for g in
                        _h_references(resname, mon_lib_srv, cache, 3, 1)]
          if not groups: continue
          atoms = dict((a.name.strip(), a) for a in r.atoms())
          for n_h, (p, hv, hs, sites) in groups:
            if not all(n in atoms for n in (p,)+hv+hs): continue
            # first source wins. Keyed on the parent and its H atoms: a shared
            # parent can carry its own H in each conformer (partly split GOL)
            key = (atoms[p].i_seq,) + tuple(sorted(atoms[n].i_seq for n in hs))
            if key in done: continue
            # heavy neighbours 2.4 A: C-SE is 1.96 and a modelled one reaches
            # 2.04 (2h34 MSE), S-S 2.03; far enough below any non-bonded
            # contact. H 1.6 A: bonded to the parent, not an H of a neighbour
            # with the same name (HT7: CCD HA on CA, model HA on CB, 2.1 A)
            if any(atoms[p].distance(atoms[n]) > 2.4 for n in hv): continue
            if any(atoms[p].distance(atoms[n]) > 1.6 for n in hs): continue
            done.add(key)
            if n_h == 3:
              new = _torsion_names(atoms, p, hv, hs, sites,
                _deciding_torsions(resname, mon_lib_srv, cache))
              if new is not None:
                swaps += _rename(new, atoms[p])
                continue
            if not handedness: continue
            if n_h == 2:
              # the side of the two heavy neighbours the first H is named on
              ref = (hv[0], hv[1], hs[0])
              swap = (hs[0], hs[1])
            else:
              # the turning sense of the first two H, seen from the neighbour
              ref = (hs[0], hs[1], hv[0])
              swap = (hs[1], hs[2])
            v_ideal = _chiral_volume(sites[p], *[sites[n] for n in ref])
            v_model = _chiral_volume(atoms[p].xyz,
                                     *[atoms[n].xyz for n in ref])
            if abs(v_ideal) < 0.5 or abs(v_model) < 0.5: continue # flat
            if (v_ideal > 0) != (v_model > 0):
              h1, h2 = atoms[swap[0]], atoms[swap[1]]
              n1, n2 = h1.name, h2.name
              h1.name, h2.name = n2, n1
              swaps.append((atoms[p], ((h1, n1, n2), (h2, n2, n1))))
  return swaps

def _rename(new, parent):
  '''
  Give each atom of [(atom, name)] its name, all at once: the whole
  permutation first, then the names. Returns [] or one rename record of
  name_prochiral_h, (parent, moves) with the atoms whose names change. A
  three-name cycle done as two swaps would leave the first swap's atoms
  renamed again by the second. Names keep their PDB padding, which they
  carry with them.
  '''
  formatted = dict((a.name.strip(), a.name) for a, n in new)
  moves = tuple((a, a.name, formatted[want]) for a, want in new
    if a.name.strip() != want)
  for a, old, name in moves: a.name = name
  return [(parent, moves)] if moves else []

# Planar NH2 of the protein side chains (IUPAC 1998, PAC 70:117, Fig. 1): H "1"
# is cis, "2" trans to the heavy atom three bonds closer to the main chain.
# (parent, its heavy neighbour, reference, name suffix of "1", of "2")
_IUPAC_NH2 = {
  'ASN': (('ND2', 'CG', 'CB', 'D21', 'D22'),),
  'GLN': (('NE2', 'CD', 'CG', 'E21', 'E22'),),
  'ARG': (('NH1', 'CZ', 'NE', 'H11', 'H12'),
          ('NH2', 'CZ', 'NE', 'H21', 'H22')),
}

def _nh2_side_restraints(geometry, atoms, residue_iseqs, h_iseqs):
  '''
  Restraints that tell the two sites of a planar NH2 apart, per H.

  Parameters
  ----------
  geometry : cctbx.geometry_restraints.manager.manager
      The processed model's restraints; its i_seqs index atoms.
  atoms : iotbx.pdb.hierarchy.af_shared_atom
      The model's atoms.
  residue_iseqs : scitbx.array_family.flex.size_t
      The atoms of the residues with the NH2 (proxies within them only).
  h_iseqs : set of int
      The H to look at.

  Returns
  -------
  tuple
      ({i_seq: [text]}, {i_seq: {key: ideal}}): the torsions with the H as
      end atom that fix its side (CONST, or a periodicity that is not even:
      an even one has a minimum at both sites), and its bond and angle
      ideals keyed by the partner atoms, for comparing the two H.
  '''
  def label(i_seqs):
    return '-'.join(atoms[i].name.strip() for i in i_seqs)
  def within(proxies):
    # proxy_select renumbers the atoms into residue_iseqs
    for p in proxies.proxy_select(atoms.size(), residue_iseqs):
      yield p, [residue_iseqs[i] for i in p.i_seqs]
  fixing, ideals = {}, {}
  const = getattr(geometry, 'const_dihedral_proxies', None)
  for kind, proxies in (('CONST', const), ('torsion',
                                           geometry.dihedral_proxies)):
    if proxies is None: continue
    for p, i_seqs in within(proxies):
      i1, i4 = i_seqs[0], i_seqs[3]
      if i1 not in h_iseqs and i4 not in h_iseqs: continue
      if kind == 'torsion' and p.periodicity > 0 and p.periodicity % 2 == 0:
        continue
      if kind == 'CONST':
        text = 'CONST torsion %s %.1f' % (label(i_seqs), p.angle_ideal)
      else:
        text = 'torsion %s %.1f, periodicity %d' % (label(i_seqs),
          p.angle_ideal, p.periodicity)
      for i in (i1, i4):
        if i in h_iseqs: fixing.setdefault(i, []).append(text)
  for p, (i1, i2, i3) in within(geometry.angle_proxies):
    for i, k in ((i1, i3), (i3, i1)):
      if i in h_iseqs and k not in h_iseqs:
        ideals.setdefault(i, {})[('angle', i2, k)] = p.angle_ideal
  fsc0 = geometry.shell_sym_tables[0].full_simple_connectivity()
  for i in h_iseqs:
    for j in fsc0[i]:
      bond = geometry.bond_params_table.lookup(i, j)
      if bond is not None:
        ideals.setdefault(i, {})[('bond', j)] = bond.distance_ideal
  return fixing, ideals

def name_nh2_h(hierarchy, geometry, is_supplied=None):
  '''
  Name the two H of the planar NH2 of Asn, Gln and Arg by IUPAC.

  Riding places them by a periodicity-2 torsion snapped to the bogus start
  site (shared by both H), so the names follow that site: 4wsc, 1092/1092
  groups, "1" trans in 95 %. Only names change; no atom moves. Kept as
  they are: a pair with a supplied H (is_supplied(atom) True), a parent
  with one H (link), and a pair whose restraints tell the two sites apart
  (a CONST or odd-period torsion on an H, as in a user CIF; different bond
  or angle ideals), since riding would put the H back.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
      The model's hierarchy; i_seqs as in geometry.
  geometry : cctbx.geometry_restraints.manager.manager
      The restraints the model was processed with.
  is_supplied : callable or None
      is_supplied(atom) is True for an H/D of the input.

  Returns
  -------
  tuple
      (swaps, fixed): swaps as (parent, h1, h2) atoms with their new names;
      fixed as (h1, text) for the pairs kept against IUPAC, h1 being the H
      "1" (trans) and text the restraint that fixes the side.
  '''
  groups_of, residue_iseqs = [], set()
  for m in hierarchy.models():
    for c in m.chains():
      for conformer in c.conformers():
        for r in conformer.residues():
          groups = _IUPAC_NH2.get(r.resname.strip())
          if groups is None: continue
          residue_iseqs.update(a.i_seq for a in r.atoms())
          atoms = dict((a.name.strip(), a) for a in r.atoms())
          for n, x, ref, s1, s2 in groups:
            if not all(k in atoms for k in (n, x, ref)): continue
            # bonded, not same-named atoms of a neighbour (as name_prochiral_h)
            if (atoms[n].distance(atoms[x]) > 2.4 or
                atoms[x].distance(atoms[ref]) > 2.4): continue
            for e in ('H', 'D'):
              h1, h2 = atoms.get(e + s1), atoms.get(e + s2)
              if h1 is None or h2 is None: continue
              if any(atoms[n].distance(h) > 1.6 for h in (h1, h2)): continue
              groups_of.append((atoms[n], atoms[x], atoms[ref], h1, h2))
  if not groups_of: return [], []
  fixing, ideals = _nh2_side_restraints(geometry, hierarchy.atoms(),
    flex.size_t(sorted(residue_iseqs)),
    set(h.i_seq for g in groups_of for h in g[3:]))
  all_atoms = hierarchy.atoms()
  def differs(h1, h2):
    # ideals keyed by partner, so the two H compare like for like
    a, b = ideals.get(h1.i_seq, {}), ideals.get(h2.i_seq, {})
    for key in sorted(set(a) | set(b)):
      if key in a and key in b and abs(a[key] - b[key]) <= 1.e-3: continue
      names = '-'.join(all_atoms[i].name.strip() for i in key[:0:-1])
      return '%s %s-%s %s, %s-%s %s' % (key[0], names, h1.name.strip(),
        '%.3f' % a[key] if key in a else 'none', names, h2.name.strip(),
        '%.3f' % b[key] if key in b else 'none')
    return None
  done, swaps, fixed = set(), [], []
  for n, x, ref, h1, h2 in groups_of:
    key = (h1.i_seq, h2.i_seq)
    if key in done: continue
    done.add(key)
    if is_supplied is not None and (is_supplied(h1) or is_supplied(h2)):
      continue
    t = matrix.dihedral_angle(sites=[ref.xyz, x.xyz, n.xyz, h1.xyz], deg=True)
    # cis already, or more than 60 degrees out of plane: no swap
    if t is None or abs(t) < 120: continue
    texts = fixing.get(h1.i_seq, []) + fixing.get(h2.i_seq, [])
    text = texts[0] if texts else differs(h1, h2)
    if text is not None:
      fixed.append((h1, text))
      continue
    h1.name, h2.name = h2.name, h1.name
    swaps.append((n, h1, h2))
  return swaps, fixed

def _bond_orders(resname, mon_lib_srv, cache):
  '''
  Double (2) and triple (3) bonds by atom-name pair; anything else counts 1.
  Restraint dictionary first, CCD overrides (PDB names) unless the dictionary
  is a user file.
  '''
  if resname in cache: return cache[resname]
  orders = {}
  try: cc = mon_lib_srv.get_comp_comp_id_direct(resname)
  except Exception: cc = None
  if cc is not None:
    for b in cc.bond_list:
      o = {"double": 2, "triple": 3}.get(str(b.type).strip().lower())
      if o: orders[frozenset((b.atom_id_1, b.atom_id_2))] = o
  from mmtbx.chemical_components import get_cif_dictionary
  cc_cif = None
  if _ccd_describes(cc, resname):
    try: cc_cif = get_cif_dictionary(resname)
    except Exception: cc_cif = None
  if cc_cif:
    for b in cc_cif.get('_chem_comp_bond', []):
      key = frozenset((b.atom_id_1, b.atom_id_2))
      o = {"DOUB": 2, "TRIP": 3}.get(str(b.value_order).strip().upper())
      if o: orders[key] = o
      else: orders.pop(key, None)
  cache[resname] = orders
  return orders

def residue_key(rg):
  """(chain id, resseq, icode) of a residue group, stripped."""
  return (rg.parent().id.strip(), rg.resseq.strip(), rg.icode.strip())

# Protonation states set per residue (reduce2 protonation): {state: {resname:
# (H the state carries, dictionary H it leaves out, other H that contradict
# it)}}. A carried H that the dictionary lacks is added (HD2/HE2:
# pdb_interpretation applies ACID-ASP/ACID-GLU); a supplied H that is left
# out or contradicts is a conflict with the state.
PROTONATION_STATES = {
  'his_hd1':      {'HIS': (('HD1',), ('HE2',), ())},
  'his_he2':      {'HIS': (('HE2',), ('HD1',), ())},
  'his_both':     {'HIS': (('HD1', 'HE2'), (), ())},
  'protonated':   {'ASP': (('HD2',), (), ('HD1',)),
                   'GLU': (('HE2',), (), ('HE1',))},
  'deprotonated': {'CYS': ((), ('HG',), ()), 'TYR': ((), ('HH',), ())},
}

# the heavy atom of each carried H
PROTONATION_PARENTS = {('HIS', 'HD1'): 'ND1', ('HIS', 'HE2'): 'NE2',
  ('ASP', 'HD2'): 'OD2', ('GLU', 'HE2'): 'OE2'}
# the O of the carboxyl group of Asp/Glu: a metal on either takes the acid H
# away (acid_metal_sites)
PROTONATION_CARBOXYL_O = {'ASP': ('OD1', 'OD2'), 'GLU': ('OE1', 'OE2')}

def protonation_state_text(state, resname):
  '''"HE2 only", "protonated on OD2", ... for the report.'''
  if state == 'his_hd1': return 'HD1 only'
  if state == 'his_he2': return 'HE2 only'
  if state == 'his_both': return 'HD1 and HE2'
  if state == 'protonated':
    return 'protonated on %s' % PROTONATION_PARENTS[(resname,
      PROTONATION_STATES[state][resname][0][0])]
  return state

def protonation_key(rg):
  """(model id, chain id, resseq, icode) of a residue group, stripped: the
  key of a protonation state."""
  return (rg.parent().parent().id.strip(),) + residue_key(rg)

def _with_d_names(names):
  return set(names) | set('D' + n[1:] for n in names)

def _residue_label(atom):
  # "N GLY A 288"
  rg = atom.parent().parent()
  return '%s %s %s %s' % (atom.name.strip(), atom.parent().resname.strip(),
    rg.parent().id.strip(), rg.resseq.strip() + rg.icode.strip())

def place_amide_h_across_letters(model, use_neutron_distances=None):
  '''
  Amide H on the N of a peptide bond that a pass of the Optimizer holds across
  two letters (Optimizers.CrossLetterPeptideBonds(); e.g. N of Ser C after C of
  Ala A). Restraints are made per conformer: this N has no proxy to that C, so
  riding treats its H as rotatable. Its riding entry becomes a planar one on N,
  the C held in the pass and CA: with the coefficients of the H in the first
  bonded letter combination that has a planar one (as riding places a linked
  amide H), or on the exterior bisector if none has. The H is put there at its
  own riding distance. Only accepted bonds, only the H of the pass's own
  letter, and only an ordinary amide: one H on N, and CA the only heavy atom
  bonded to N in its residue, here and in the reference. Any other site (e.g.
  the beta-amino acid HT7) is left as it is.

  Parameters
  ----------
  model : mmtbx.model.manager
    with restraints and H; its riding H manager is set up if it has none
  use_neutron_distances : bool or None
    as for setup_riding_h_manager()

  Returns
  -------
  list of (atom, float)
    the H set and how far from its site on input
  '''
  from mmtbx.reduce.Optimizers import CrossLetterPeptideBonds
  from mmtbx_hydrogens_ext import riding_coefficients
  from scitbx.matrix import col
  hierarchy = model.get_hierarchy()
  letters = sorted(set(hierarchy.altloc_indices()) - set(['', ' ']))
  if not letters:
    return []
  bond_table = model.get_restraints_manager().geometry.bond_params_table
  found = []
  for m in hierarchy.models():
    for x in letters:
      for c, n, c_ref, n_ref, ideal, accepted in CrossLetterPeptideBonds(
          m, x, bond_table):
        if accepted and n.parent().altloc.strip() == x:
          found.append((c, n, c_ref, n_ref))
  if not found:
    return []
  # how far from where it was, also if setting up the manager idealizes it
  sites_before = model.get_sites_cart().deep_copy()
  model.setup_riding_h_manager(use_neutron_distances = use_neutron_distances)
  rhm = model.get_riding_h_manager()
  if rhm is None:
    return []
  h_para = rhm.h_parameterization
  def held_with(x):
    # x's residue as it is held with x: its letter and blank
    alt = x.parent().altloc.strip()
    return [a for a in x.parent().parent().atoms()
      if a.parent().altloc.strip() in ('', alt)]
  def amide_h(n):
    # the one H riding on n, else None (a second H: not an ordinary amide)
    hs = [a for a in held_with(n) if a.element_is_hydrogen() and
      h_para[a.i_seq] is not None and h_para[a.i_seq].a0 == n.i_seq]
    return hs[0] if len(hs) == 1 else None
  def residue_ca(n):
    # CA, if it is the one heavy atom bonded to n in its residue (restraints)
    heavy = [a for a in held_with(n) if a.i_seq != n.i_seq and
      not a.element_is_hydrogen() and
      bond_table.lookup(n.i_seq, a.i_seq) is not None]
    if len(heavy) == 1 and heavy[0].name.strip() == 'CA':
      return heavy[0]
    return None
  def reference_entry(c_ref, n_ref):
    # (a1 is C, a, b) of the first bonded letter combination whose amide H
    # has a planar entry on its C and CA
    for c_r in c_ref.parent().parent().atoms():
      if c_r.name.strip() != 'C':
        continue
      for n_r in n_ref.parent().parent().atoms():
        if n_r.name.strip() != 'N' or \
            bond_table.lookup(c_r.i_seq, n_r.i_seq) is None:
          continue
        h_r, ca_r = amide_h(n_r), residue_ca(n_r)
        if h_r is None or ca_r is None:
          continue
        p_r = h_para[h_r.i_seq]
        if p_r.htype != 'flat_2neigbs':
          continue
        if (p_r.a1, p_r.a2) == (c_r.i_seq, ca_r.i_seq):
          return True, p_r.a, p_r.b
        if (p_r.a1, p_r.a2) == (ca_r.i_seq, c_r.i_seq):
          return False, p_r.a, p_r.b
    return None
  moved = []
  for c, n, c_ref, n_ref in found:
    # an ordinary amide only: one H on N, and N bonded to CA as in the
    # reference; any other site is left as it is
    h, ca = amide_h(n), residue_ca(n)
    if h is None or ca is None or residue_ca(n_ref) is None:
      continue
    p = h_para[h.i_seq]
    a1, a2, a, b = c, ca, -1., -1.
    ref = reference_entry(c_ref, n_ref)
    if ref is not None:
      a, b = ref[1], ref[2]
      if not ref[0]:
        a1, a2 = ca, c
    h_para[h.i_seq] = riding_coefficients(htype = 'flat_2neigbs',
      ih = h.i_seq, a0 = n.i_seq, a1 = a1.i_seq, a2 = a2.i_seq, a3 = -1,
      a = a, b = b, h = 0, n = 0, disth = p.disth)
    r0 = col(n.xyz)
    u1 = (col(a1.xyz) - r0).normalize()
    u2 = (col(a2.xyz) - r0).normalize()
    new = r0 + p.disth * (a * u1 + b * u2).normalize()
    moved.append((h, (col(sites_before[h.i_seq]) - new).length()))
    h.set_xyz(tuple(new))
  if moved:
    rhm.parameterization_cpp = rhm.get_parameterization_cpp(
      h_parameterization = h_para)
    model.set_sites_cart_from_hierarchy()
  return moved

class place_hydrogens():
  '''
  Add H atoms to a model

  Parameters
  ----------
  use_neutron_distances : bool
    use neutron distances instead of X-ray

  adp_scale : float
    scale factor for isotropic B of H atoms.
    B(H-atom) = adp_scale * B(parent non-H atom)

  keep_existing_H : bool
    keep existing H atoms in model, only place missing H

  na_terminal_h : bool or str
    place the terminal hydroxyl H of standard nucleic acids that the
    polymer dictionaries (geostd GD, CD ...) lack: HO3' on an O3' bonded to
    no other residue (a 3' end) and HO5' on the O5' of a residue without P
    (a 5'-OH end). pdb_interpretation restrains both. False or None: none.
    'chain_ends' (reduce2 add and place): HO5' only on the first and HO3'
    only on the last nucleotide of a chain object, or of a free nucleotide
    heterogen (_na_chain_ends()); a free end at a chain break inside it gets
    none and is reported. 'all_unlinked_ends' or True
    (phenix.qmready): every free end. Such an O is a hydroxyl in the model as
    given; this does not show whether a phosphate was present
    experimentally.
  n_terminal_charge : str
    where to place N-terminal NH3: 'residue_one' (residue with resseq 1),
    'first_in_chain' (first residue of each chain), 'all_chain_starts'
    (first residue of each chain and each residue after a chain break, i.e.
    N not peptide-bonded to C of preceding residue), 'no_charge' (nowhere)

  mon_lib_srv : monomer library server or None
    server for the dictionary queries; with None, a new one. The model's
    cached server is not used: it can know a CCD-only residue from an earlier
    placement whose placeholder the processed model no longer has.

  metal_bound_amines_as_nh2 : bool
    a coordinating NH3+ becomes NH2 (convert_metal_bound_amines()); False
    here, reduce2 passes its option (on by default)

  new_terminal_forms : bool
    False: the terminal forms of entries without leaving atoms
    (terminal_nh3.n_form(): NH3 on a free amino acid, HN1 HN2, HN) are not
    built; the dictionary placement stays and each such N is listed. reduce2
    passes False with a neutron_option that writes D: pdb_interpretation
    does not know these D (D1 D2 D3, DN1 DN2, DN) on such a residue

  protonation_states : dict or None
    {protonation_key(): state of PROTONATION_STATES}: the H expected on
    those residues follow the state, and no rule here removes the H the
    state carries (conflicts in protonation_conflicts). None: no states.
  '''

# ------------------------------------------------------------------------------

  def __init__(self,
               model,
               use_neutron_distances = False,
               n_terminal_charge     = 'residue_one',
               adp_scale             = 1,
               exclude_water         = True,
               stop_for_unknowns     = False,
               keep_existing_H       = False,
               validate_e            = False,
               print_time            = False,
               mon_lib_srv           = None,
               na_terminal_h         = False,
               metal_bound_amines_as_nh2 = False,
               protonation_states    = None,
               new_terminal_forms    = True,
               ccd_message_out       = None):
    self.model                 = model
    # True while _run() works on the model it built (see _select_model());
    # a flag, so that no superseded model is kept alive
    self._built_model          = False
    self.protonation_states    = dict(protonation_states or {})
    # residues with a state where a rule would have removed the H the state
    # carries, or whose protonated atom is at a metal: report lines
    self.protonation_conflicts = list()
    if na_terminal_h is True: na_terminal_h = 'all_unlinked_ends'
    assert na_terminal_h in (False, None, 'chain_ends', 'all_unlinked_ends')
    self.na_terminal_h         = na_terminal_h
    self.use_neutron_distances = use_neutron_distances
    self.n_terminal_charge     = n_terminal_charge
    self.adp_scale             = adp_scale
    self.exclude_water         = exclude_water
    self.stop_for_unknowns     = stop_for_unknowns
    self.keep_existing_H       = keep_existing_H
    self.validate_e            = validate_e
    self.print_time            = print_time
    self.mon_lib_srv           = mon_lib_srv
    self.metal_bound_amines_as_nh2 = metal_bound_amines_as_nh2
    self.new_terminal_forms = new_terminal_forms
    # stream for the CCD reader's message (None: stdout)
    self.ccd_message_out = ccd_message_out
    # metal-bound chain starts (C1c), by residue_key(): what n_terminal_charge
    # alone places ('NH3', '1 H') where the propeller built NH3; and those
    # left unchanged (reason given)
    self._chain_start_sites = dict()
    self._chain_start_unchanged = set()
    self._metal_not_built = set()
    # their labels, those with a line from the conversion, and why one was
    # not judged there
    self._chain_start_label = dict()
    self._chain_start_judged = set()
    self._chain_start_why = dict()
    #
    self.no_H_placed_mlq        = list()
    # every H not placed, one record each (not_placed_record()), and the
    # rules stated with a count instead: waters left out, free-form H
    self.not_placed             = list()
    self.not_placed_rules       = {'waters': 0, 'free_form': 0}
    # residues without a bond in the processed model, for _record_lone_h()
    self._no_bond_residues      = set()
    # (model id, chain, resseq, icode, resname, altloc, H name) of the H that
    # chain-start placement adds on N, for _record_lone_h()
    self._chain_start_h         = set()
    # A56: free-form H on N kept aside (_terminal_h()), the N conformers
    # chain-start placement handled ((model id, chain, resseq, icode), altloc;
    # '' the whole residue), and the H restored for the bond check
    self._free_form_pending     = []
    self._chain_start_handled   = set()
    self._no_terminal_form      = set()
    self._free_form_restored    = set()
    self.site_labels_no_para    = list()
    self.site_labels_na_terminal_h = list()
    # free O5'/O3' at chain breaks left without H (na_terminal_h chain_ends)
    self.site_labels_na_gap_ends = list()
    self.site_labels_tertiary_amide = list()
    self.site_labels_missing_neighbor = list()
    self.residues_missing_neighbor    = list()
    self.residues_unknown_atoms       = list()
    self.site_labels_unknown_atoms    = list()
    # Names of restraint dictionaries auto-generated for unknown ligands during
    # placement; these are throwaway (purpose-built for H placement) and are
    # removed from the model before returning so they don't leak into
    # downstream geometry validation.
    self.auto_restraint_names   = list()
    # the cif objects generated from the CCD: by placement, and by the caller
    # (reduce2's _PrepareRestraints(); set before run()). Not a user's CIF.
    self._auto_restraint_objects = list()
    self.generated_restraint_objects = list()
    # the received model's restraint objects plus the auto-generated ones
    self.restraint_objects      = None
    # server of the queries in this run (see mon_lib_srv)
    self.query_mon_lib_srv      = None
    # residues that got H but have no restraints in the processed model
    self.residues_no_restraints = list()
    self.residue_keys_new_h     = set()
    # (model, chain, resseq, icode, resname) of no_H_placed_mlq
    self.residue_keys_no_restraints = set()
    # flip_symmetric_amino_acids() in this run's processing (symmetric_renames())
    self.renamed_symmetric_atoms = list()
    #self.charged_atoms          = list()
    self.sl_removed             = list()
    # thiols bound to metals (thiol_metal_sites): H not placed, with the
    # contact; messages of unresolved sites; supplied H kept, with the
    # contact and whether the S has a metal-coordination proxy
    self.site_labels_thiolate   = list()
    self.thiol_h_unresolved     = list()
    self.thiol_h_supplied_kept  = list()
    # the same for selenols (selenol_metal_sites)
    self.site_labels_selenolate  = list()
    self.selenol_h_unresolved    = list()
    self.selenol_h_supplied_kept = list()
    # the same for acids bound to metals (acid_metal_sites)
    self.site_labels_acid       = list()
    self.acid_h_unresolved      = list()
    self.acid_h_supplied_kept   = list()
    # and for phenols bound to metals (phenol_metal_sites)
    self.site_labels_phenolate  = list()
    self.phenol_h_unresolved    = list()
    self.phenol_h_supplied_kept = list()
    # and for alcohols bound to metals (alkoxide_metal_sites)
    self.site_labels_alkoxide     = list()
    self.alkoxide_h_unresolved    = list()
    self.alkoxide_h_supplied_kept = list()
    # and for O-H bridging two metals (bridging_metal_sites)
    self.site_labels_bridging     = list()
    self.bridging_h_unresolved    = list()
    self.bridging_h_supplied_kept = list()
    # the same for backbone amide N, T/U N3, sulfonamide, azolium and lactam
    # N bound to metals (metal_nh_sites), and the other N-H next to a metal,
    # kept
    self.site_labels_metal_nh   = list()
    self.metal_nh_unresolved    = list()
    self.metal_nh_supplied_kept = list()
    self.metal_nh_reported      = list()
    # (target list, reported_metal_h_rows()) for metal_nh_reported,
    # filled in _finish_metal_lists() from the H that are left
    self._metal_nh_reported_src = list()
    # (target list, H key, entry) of the unresolved sites and supplied H of
    # the lists above, filled in there as well: the link rule may remove
    # an H that the metal rules keep
    self._metal_h_listed_src = list()
    # metal_bound_amines_as_nh2: sites placed as NH2 (group_args, see
    # convert_metal_bound_amines()), messages of sites left as NH3+,
    # supplied NH3+ kept and chain starts not built as NH3, (label, contacts)
    self._metal_amine_sites      = None
    self.metal_amine_converted   = list()
    self.metal_amine_converted_text = list()
    self.metal_amine_unresolved  = list()
    self.metal_amine_supplied    = list()
    self.metal_amine_supplied_nh2 = list()
    # metal-bound neutral NH2 (orient_metal_bound_neutral_nh2())
    self.metal_amine_neutral        = list()
    self.metal_amine_neutral_unresolved = list()
    self.metal_amine_neutral_off    = list()
    # H placed or kept as supplied by convert_metal_bound_amines() (keys),
    # and the N it listed
    self._protected_h            = set()
    self._metal_amine_listed_n   = set()
    self.metal_amine_chain_starts = list()
    # A57: chain starts the propeller leaves alone, and supplied H1-H3 names
    self.chain_start_kept = list()
    # H that riding H refused although their parent has all its heavy
    # neighbours
    self.site_labels_riding_refused = list()
    self.site_labels_lone_parent = list()
    # H on a blank parent left in the residue's own groups, whose letters
    # differ from the covalent partner's (B7/B8)
    self.h_letters_differ       = list()
    # how to drop the supplied H, for the report (set by reduce2)
    self.supplied_h_hint        = None
    # the input's own symmetry for contacts (contact_symmetry()); a caller
    # that boxed the model sets input_crystal_symmetry (reduce2: the output's,
    # None without a cell); left as from_model, it is read from the model
    self._contact_cs            = None
    self.input_crystal_symmetry = 'from_model'
    # renames of H that were in the input (keep_existing_H), in the order
    # made: (residue part as hd_exchange.site_key(), parent altloc, old name,
    # new name); each exchanges the two names
    self.renamed_existing_h     = list()
    # planar NH2 kept against IUPAC because the restraints fix the side:
    # one line per pair (name_nh2_h())
    self.nh2_side_fixed         = list()
    self._existing_h            = set()
    # input positions of those H, by the same identity
    self._existing_h_xyz        = dict()
    self.n_H_initial            = 0
    self.n_H_final              = 0

    if self.print_time:
      self.time_rebox_model        = None
      self.time_remove_element_X   = None
      self.time_add_missing_H      = None
      self.time_terminal_propeller = None
      self.time_make_grm           = None
      self.time_remove_isolated    = None
      self.time_riding_manager     = None
      self.time_remove_H_nopara    = None
      self.time_reset              = None
      self.time_idealize           = None
      self.time_remove_H_on_links  = None

# ------------------------------------------------------------------------------

  def remove_auto_restraint_objects(self):
    '''
    Remove the placeholder restraint dictionaries that were auto-generated for
    unknown ligands during H placement (see add_missing_H_atoms_at_bogus_position).

    The grm has already been built at this point, so the placement restraints
    have served their purpose. We assign self.model._restraint_objects directly
    instead of calling set_restraint_objects(): the latter unsets the restraints
    manager, and we need the already-built grm (and riding-H manager) to remain
    intact for the rest of run() and for callers that reuse it.
    '''
    remove_auto_restraint_objects(self.model, self.auto_restraint_names)

# ------------------------------------------------------------------------------

  def run(self):
    '''
    Function that places H atoms
    '''
    try:
      self._run()
    finally:
      # the model is the caller's from here on
      self._built_model = False
    self._finish_metal_lists()
    if self.protonation_states:
      self._protonation_metal_conflicts()
    self._count_waters_without_h()

  def _count_waters_without_h(self):
    # the water rule: waters left out of placement that end without H
    # (supplied water H that remain are not missing)
    if not self.exclude_water: return
    n = 0
    for rg in self.model.get_hierarchy().residue_groups():
      if get_class(name=rg.atom_groups()[0].resname) != 'common_water':
        continue
      if not [a for a in rg.atoms() if a.element.strip().upper() in ('H','D')]:
        n += 1
    self.not_placed_rules['waters'] = n

  def _state_h_iseqs(self):
    # i_seq of the H (or D) that the protonation states carry
    result = set()
    if not self.protonation_states: return result
    for rg in self.model.get_hierarchy().residue_groups():
      state = self.protonation_states.get(protonation_key(rg))
      if state is None: continue
      for ag in rg.atom_groups():
        rule = PROTONATION_STATES[state].get(ag.resname.strip())
        if rule is None: continue
        names = _with_d_names(rule[0])
        for a in ag.atoms():
          if a.name.strip() in names: result.add(a.i_seq)
    return result

  def _keep_state_h(self, remove, atoms, reason):
    # the H of remove that a protonation state carries stay: a conflict line
    # each ("HIS A 63: HE2 only, as set; NE2 in a link (...)")
    state_h = self._state_h_iseqs()
    kept = [i for i in remove if i in state_h]
    for i in kept:
      h = atoms[i]
      rg = h.parent().parent()
      resname = h.parent().resname.strip()
      parent = PROTONATION_PARENTS.get((resname, 'H' + h.name.strip()[1:]),
        '')
      self.protonation_conflicts.append('%s %s %s%s: %s, as set; %s %s' % (
        resname, rg.parent().id.strip(), rg.resseq.strip(), rg.icode.strip(),
        protonation_state_text(self.protonation_states[protonation_key(rg)],
          resname), parent, reason))
    return [i for i in remove if i not in state_h]

  def _protonation_metal_conflicts(self):
    # an atom that carries an H of a protonation state (for Asp/Glu, either
    # O of the carboxyl group), within the metal window of
    # metal_contact_pairs() (also across the input's symmetry):
    # ACID_METAL_WINDOW for the Asp/Glu O, THIOL_METAL_WINDOW for the His N
    hierarchy = self.model.get_hierarchy()
    atoms = hierarchy.atoms()
    elements = [_atom_element(a) for a in atoms]
    metals = [i for i, e in enumerate(elements) if e in METAL_ELEMENTS
              and _covalent_radius(e) is not None]
    if not metals: return
    parents = []
    for i in sorted(self._state_h_iseqs()):
      h = atoms[i]
      resname = h.parent().resname.strip()
      name = PROTONATION_PARENTS.get((resname, 'H' + h.name.strip()[1:]))
      for ag in h.parent().parent().atom_groups():
        for n in PROTONATION_CARBOXYL_O.get(resname, (name,)):
          x = ag.get_atom(n)
          if x is not None and _compatible(x, h) and x.i_seq not in parents:
            parents.append(x.i_seq)
    if not parents: return
    model_index = {}
    for i_model, m in enumerate(hierarchy.models()):
      for a in m.atoms(): model_index[a.i_seq] = i_model
    uc = None
    if self._contact_cs is not None: uc = self._contact_cs.unit_cell()
    sites = [a.xyz for a in atoms]
    acid_o = [i for i in parents if elements[i] == 'O']
    other = [i for i in parents if elements[i] != 'O']
    pairs = metal_contact_pairs(sites, elements, other, metals,
      self._contact_cs, model_index)
    acid_metals = [i for i in metals if elements[i] in ACID_METAL_ELEMENTS]
    pairs += metal_contact_pairs(sites, elements, acid_o, acid_metals,
      self._contact_cs, model_index, window=ACID_METAL_WINDOW)
    pairs.sort(key=lambda p: parents.index(p[0]))
    for i_x, i_m, rt in pairs:
      x, m = atoms[i_x], atoms[i_m]
      # one conformer: a metal of another altloc is not there, nor one at
      # occupancy 0
      if not _compatible(x, m) or m.occ <= 0: continue
      conformer = x.parent().altloc or m.parent().altloc
      xyz = matrix.col(m.xyz)
      if not rt.is_unit_mx():
        xyz = matrix.col(uc.orthogonalize(rt * uc.fractionalize(m.xyz)))
      rg, mrg = x.parent().parent(), m.parent().parent()
      resname = x.parent().resname.strip()
      self.protonation_conflicts.append(
        '%s %s %s%s%s: %s, as set; %s %.2f A from %s %s %s%s%s' % (resname,
        rg.parent().id.strip(), rg.resseq.strip(), rg.icode.strip(),
        ' conformer %s' % conformer if conformer else '',
        protonation_state_text(self.protonation_states[protonation_key(rg)],
          resname), x.name.strip(), (xyz - matrix.col(x.xyz)).length(),
        m.name.strip(), mrg.parent().id.strip(), mrg.resseq.strip(),
        mrg.icode.strip(), '' if rt.is_unit_mx() else ' (sym %s)' % rt))

  def _run(self):
    # each run reports its own drops
    self.not_placed = list()
    self.not_placed_rules = {'waters': 0, 'free_form': 0}
    self._no_bond_residues = set()
    self.site_labels_na_gap_ends = list()
    self._chain_start_h = set()
    self._free_form_pending = []
    self._chain_start_handled = set()
    self._no_terminal_form = set()
    self._free_form_restored = set()

    # Create symmetry if necessary
    # ------------------------------
    model_has_bogus_cs = False
    t0 = time.time()
    # before the box: contacts across the input's own symmetry only
    cs = self.input_crystal_symmetry
    if cs == 'from_model': cs = get_output_crystal_symmetry(self.model)
    self._contact_cs = contact_symmetry(cs)
    cs = self.model.crystal_symmetry()
    if (cs is None) or (cs.unit_cell() is None):
      # Box in place: callers get their coordinates back unmoved.
      self.model = shift_and_box_model(model = self.model, shift_model = False)
      model_has_bogus_cs = True
      #self.model.add_crystal_symmetry_if_necessary() # this is slower than shift_and_box_model!!!!
    self.time_rebox_model = round(time.time()-t0, 2)


    # Don't stop if model contains element X atoms
    # This needs more discussion before being made final
    # ---------------------------------------------
    t0 = time.time()
    if ' X' in self.model.get_hierarchy().atoms().extract_element():
      self.model = self.model.select(~self.model.selection('element X'))
    self.time_remove_element_X = round(time.time()-t0, 2)


    # Remove existing H if requested
    # ------------------------------
    self.model.get_xray_structure()
    self.n_H_initial = self.model.get_hd_selection().count(True)
    if not self.keep_existing_H:
      self.model = self.model.select(~self.model.get_hd_selection())
    else:
      self._existing_h_xyz = self._h_identities()
      self._existing_h = set(self._existing_h_xyz)

    # Add missing H atoms and place them at bogus position
    # ----------------------------------------------------
    t0 = time.time()
    pdb_hierarchy = self.add_missing_H_atoms_at_bogus_position(
      exclude_water = self.exclude_water)
    self.time_add_missing_H = round(time.time()-t0, 2)

    # Place N-terminal propeller hydrogens
    # TODO double check N-terminal position for PRO residues
    # ------------------------------------
    if (self.n_terminal_charge in ['residue_one', 'first_in_chain',
                                   'all_chain_starts'] or
        self.metal_bound_amines_as_nh2):
      t0 = time.time()
      before = _h_identity_keys(pdb_hierarchy)
      self.place_n_terminal_propeller(pdb_hierarchy = pdb_hierarchy)
      # its H are on N, also where the dictionary does not know their names;
      # by identity, which survives the selections and the reprocessing
      self._chain_start_h = _h_identity_keys(pdb_hierarchy) - before
      self.time_terminal_propeller = round(time.time()-t0, 2)
    if self.n_terminal_charge == 'no_charge':
      self._list_free_amino_acids(pdb_hierarchy)
    self._restore_free_form_h()

    pdb_hierarchy.sort_atoms_in_place()
    pdb_hierarchy.atoms().reset_serial()
    # Make new model obj and get restraints manager
    # ---------------------------------------------
    p = get_reduce_pdb_interpretation_params(self.use_neutron_distances)
    ro = self.restraint_objects
    t0 = time.time()
    sites_before = atom_group_sites(pdb_hierarchy)
    self.model = mmtbx.model.manager(
      model_input       = None,
      pdb_hierarchy     = pdb_hierarchy,
      stop_for_unknowns = self.stop_for_unknowns,
      crystal_symmetry  = self.model.crystal_symmetry(),
      restraint_objects = ro,
      log               = null_out())
    # built here: _select_model() may release its restraints early
    self._built_model = True
    # plain_pairs_radius: that table is for ADP restraints only and ignores
    # model boundaries
    self.model.process(pdb_interpretation_params=p,
                       make_restraints=True,
                       plain_pairs_radius=None,
                       # retain_zero_dihedrals=True,
                       )
    self._names_as_processed(sites_before)
    self.renamed_symmetric_atoms = symmetric_renames(sites_before,
      self.model.get_hierarchy())
    self._follow_symmetric_renames()

    self.time_make_grm = round(time.time()-t0, 2)
    self.remove_peptide_bonded_free_form_h()
    self.find_n_without_h()
    self.find_atoms_not_in_dictionary()
    # Drop the throwaway auto-generated ligand restraints now that the grm has
    # been built. They were only needed to place H on unknown ligands; keeping
    # them on the model would leak idealized placement-only geometry (generic
    # X-H lengths, esd=1/period=1 torsions) into any downstream
    # re-interpretation.
    self.remove_auto_restraint_objects()
    self.exclude_H_on_metal_thiolates()
    self.exclude_H_on_metal_acids()
    self.exclude_H_on_metal_bridges()
    self.exclude_H_on_metal_phenolates()
    self.exclude_H_on_metal_alkoxides()
    self.exclude_H_on_metal_bound_N()
    if self.metal_bound_amines_as_nh2:
      self.convert_metal_bound_amines()
    self.orient_metal_bound_neutral_nh2()
    # before riding H: an H on an esterified O has no H-O-X angle to the second
    # heavy neighbour (2e4i BGM 14 -> BGM 15)
    self.exclude_H_on_esterified_O()
    self.exclude_H_without_link_angle()
    self.add_shared_parent_h_restraints()
    # Return if no H have been placed
    sel_h = self.model.get_hd_selection()
    if sel_h.count(True) == 0: return

    # Remove isolated H atoms
    # -----------------------
    # (when heavy atom is missing, H needs not to be placed)
    t0 = time.time()
    sel_isolated = self.model.isolated_atoms_selection()
    sel_lone_H = sel_h & sel_isolated
    self.find_residues_without_restraints(sel_isolated)
    # As h_parameterization will not include these, they can be removed in the
    # next step; for book-keeping it is useful to keep track of lone H as a
    # selection
    #if not sel_lone_H.all_eq(False):
    #  self.model = self.model.select(~sel_lone_H)
    self.time_remove_isolated = round(time.time()-t0, 2)

    sel_h = self.model.get_hd_selection()

    # Restraints a link could not resolve by atom name
    # -----------------------------------------------
    self.add_link_h_restraints()
    self.add_na_terminal_h_restraints()

    # Setup riding H manager
    # ----------------------
    t0 = time.time()
    self.setup_riding_h_manager()
    riding_h_manager = self.model.riding_h_manager
    if riding_h_manager is None:
      return
    self.time_riding_manager = round(time.time()-t0, 2)
    # Remove H that could not be parameterized
    # ----------------------------------------
    t0 = time.time()
    sel_h_in_para = flex.bool(
      [bool(x) for x in riding_h_manager.h_parameterization])
    sel_h_not_in_para = sel_h_in_para.exclusive_or(sel_h)

    water_selection = self.model.solvent_selection()

    if not self.exclude_water and water_selection.count(True)>0:
      workaround_002(
        model     = self.model,
        selection = water_selection.iselection(),
        use_neutron_distances = self.use_neutron_distances)
      water_selection = self.model.solvent_selection()
    # water H are placed by workaround_002, not by riding: keep them and
    # leave them out of the report of unplaced H. Only waters with an O: the
    # H of a water without O are removed like any other unplaced H.
    water_without_o = flex.bool(water_selection.size(), False)
    for rg in self.model.get_hierarchy().residue_groups():
      if get_class(name=rg.atom_groups()[0].resname) != "common_water": continue
      if any(a.element.strip().upper() == "O" for a in rg.atoms()): continue
      water_without_o.set_selected(rg.atoms().extract_i_seq(), True)
    sel_h_not_in_para = sel_h_not_in_para.set_selected(
      water_selection & ~water_without_o, False)
    # keep_existing_H: the H/D of residues without restraints stay as in the
    # input (lone H, not reported)
    sel_kept = self.unrestrained_hd_selection() | \
      self._protected_h_selection()
    sel_h_not_in_para.set_selected(sel_kept, False)
    sel_lone_H = sel_lone_H & ~sel_kept
    # no need to display lone H atoms in the log, so remove from labels
    sel_h_not_in_para_but_not_lone = sel_h_not_in_para.exclusive_or(sel_lone_H)
    # Classify the unplaceable H so the report reflects the real cause:
    #  - on a tertiary-amide backbone N (e.g. the ring N of an internal
    #    proline-type residue such as HYP): omitted because the N is already
    #    fully substituted.
    #  - missing a neighbouring heavy atom: the H's parent atom lacks an expected
    #    heavy neighbour (an incomplete side chain truncated before its next
    #    atom), so e.g. a methylene's rotation is undefined.
    #  - everything else: genuinely could not be parameterized.
    # Only walk the bonds when there is something to classify (usually none).
    self.site_labels_no_para = list()
    self.site_labels_tertiary_amide = list()
    self.site_labels_missing_neighbor = list()
    self.residues_missing_neighbor = list()
    self.site_labels_unknown_atoms = list()
    self.site_labels_riding_refused = list()
    self.site_labels_lone_parent = list()
    unknown = set(r for r, names in self.residues_unknown_atoms)
    if not sel_h_not_in_para_but_not_lone.all_eq(False):
      grm = self.model.get_restraints_manager().geometry
      bps, asu = grm.get_all_bond_proxies(sites_cart=self.model.get_sites_cart())
      atoms = self.model.get_atoms()
      elements = self.model.get_hierarchy().atoms().extract_element()
      bonds = {}
      for proxy in list(bps) + list(asu):
        if   isinstance(proxy, ext.bond_simple_proxy): i,j = proxy.i_seqs
        elif isinstance(proxy, ext.bond_asu_proxy):    i,j = proxy.i_seq, proxy.j_seq
        else: continue
        bonds.setdefault(i, []).append(j)
        bonds.setdefault(j, []).append(i)
      # not kept into the link stage: they hold the geometry of a model that
      # _select_model() replaces
      del grm, bps, asu
      tertiary = self.h_on_tertiary_amide_n(bonds, atoms, elements)
      def _heavy_neighbors(iseq):
        return [m for m in set(bonds.get(iseq, [])) if elements[m] not in ('H','D')]
      placed = flex.size_t(self.place_anchorless_h(
        sel_h_not_in_para_but_not_lone.iselection(), bonds, _heavy_neighbors))
      sel_h_not_in_para.set_selected(placed, False)
      sel_h_not_in_para_but_not_lone.set_selected(placed, False)
      # H whose parent has no heavy neighbour at all (NH4+): placed as free
      # H oriented by H-bonds, reported under a heading of their own
      lone = self.place_lone_parent_h(
        sel_h_not_in_para_but_not_lone.iselection(), bonds, _heavy_neighbors,
        ignore=sel_h_not_in_para_but_not_lone)
      for ih in lone:
        atom = atoms[ih]
        self.site_labels_lone_parent.append(
          atom.id_str().replace('pdb=','').replace('"',''))
        self._not_placed(atom, 'lone_parent',
          atoms[_heavy_neighbors(ih)[0]].name.strip())
      lone = flex.size_t(lone)
      sel_h_not_in_para.set_selected(lone, False)
      sel_h_not_in_para_but_not_lone.set_selected(lone, False)
      seen_residues = set()
      for atom in self.model.get_hierarchy().atoms().select(
          sel_h_not_in_para_but_not_lone):
        label = atom.id_str().replace('pdb=','').replace('"','')
        parents = _heavy_neighbors(atom.i_seq)
        parent = atoms[parents[0]].name.strip() if len(parents) == 1 else ''
        if atom.i_seq in tertiary:
          self.site_labels_tertiary_amide.append(label)
          self._not_placed(atom, 'tertiary_amide', parent)
          continue
        rg = atom.parent().parent()
        resid = '%s %s %s' % (atom.parent().resname.strip(),
          rg.parent().id.strip(), rg.resseq.strip())
        # its residue has atoms the dictionary does not know: not incomplete
        if resid in unknown:
          self.site_labels_unknown_atoms.append(label)
          self._not_placed(atom, 'unknown_atoms', parent)
          continue
        # parent atom missing an expected heavy neighbour -> incomplete residue
        if len(parents) == 1 and len(_heavy_neighbors(parents[0])) < 2:
          # unless it has all its dictionary neighbours: riding H refused the
          # H (an NH2 with an ideal H-N-H of 107-111 deg)
          expected = heavy_neighbors_in_restraints(atoms[parents[0]],
            self.query_mon_lib_srv)
          if (expected is not None and
              len(expected) <= len(_heavy_neighbors(parents[0]))):
            self.site_labels_riding_refused.append(label)
            self._not_placed(atom, 'riding_refused', parent)
            continue
          self.site_labels_missing_neighbor.append(label)
          self._not_placed(atom, 'missing_neighbour', parent)
          if resid not in seen_residues:
            seen_residues.add(resid)
            self.residues_missing_neighbor.append(resid)
        else:
          self.site_labels_no_para.append(label)
          self._not_placed(atom, 'not_parameterized', parent)
    # lone H of a water without O are left out of the labels above (lone H
    # are not displayed); report them as missing their heavy atom
    for atom in self.model.get_hierarchy().atoms().select(
        water_without_o & sel_lone_H & sel_h_not_in_para):
      self.site_labels_missing_neighbor.append(
        atom.id_str().replace('pdb=','').replace('"',''))
      rg = atom.parent().parent()
      resid = '%s %s %s' % (atom.parent().resname.strip(),
        rg.parent().id.strip(), rg.resseq.strip())
      if resid not in self.residues_missing_neighbor:
        self.residues_missing_neighbor.append(resid)
    self._record_lone_h(sel_h_not_in_para & sel_lone_H)
    if not sel_h_not_in_para.all_eq(False):
      self._select_model(~sel_h_not_in_para)
    self.time_remove_H_nopara = round(time.time()-t0, 2)
    # Reset occupancies, ADPs and idealize H atom positions
    # -----------------------------------------------------
    t0 = time.time()
    sel_kept = self.unrestrained_hd_selection()
    kept_occ = self.model.get_occ().select(sel_kept)
    kept_b = self.model.get_b_iso().select(sel_kept)
    self.model.reset_adp_for_hydrogens(scale = self.adp_scale, keep_aniso=True)
    self.model.reset_occupancy_for_hydrogens_simple()
    self._set_h_only_group_occupancies()
    if sel_kept.count(True) > 0:
      self.model.set_occupancies(values = kept_occ, selection = sel_kept)
      self.model.set_b_iso(values = kept_b, selection = sel_kept,
        keep_aniso = True)
    self.time_reset = round(time.time()-t0, 2)
    t0 = time.time()
    # None, not False: callers outside reduce2 keep the scattering-table rule
    self.model.idealize_h_riding(
      use_neutron_distances = True if self.use_neutron_distances else None)
    self.keep_h_on_own_sites()
    place_amide_h_across_letters(self.model,
      use_neutron_distances = True if self.use_neutron_distances else None)
    self.time_idealize = round(time.time()-t0, 2)

    # Remove H atoms that are involved in links (bonds, metal coordination, etc)
    # --------------------------------------------------------------------------
    t0 = time.time()
    # CH2 names must be stereo-correct before a link picks which H to drop
    self._log_swaps(name_prochiral_h(self.model.get_hierarchy(),
      self.model.get_mon_lib_srv(), kinds = (2,)))
    self.exclude_H_on_links()
    # propellers only now: a methyl that lost an H to a link is a CH2, and the
    # names that survived it stay as they are
    self._log_swaps(name_prochiral_h(self.model.get_hierarchy(),
      self.model.get_mon_lib_srv(), kinds = (3,)))
    # after the links: a linked Asn ND2 keeps the one H the link left
    self.name_nh2_h()
    self.time_remove_H_on_links = round(time.time()-t0, 2)


    # TODO: this should be ideally done *after* reduce optimization
    #if not self.exclude_water:
    #  self.model.add_hydrogens(1., occupancy=0.)

    # Its cases are now handled by linking, bond orders and the HIS exception;
    # on 4us9 it removed the hemiaminal H that must stay (tst_add_hydrogen_12).
    #self.model, _ = workaround_003(model = self.model)

    self.find_na_terminal_h()
    self.n_H_final = self.model.get_hd_selection().count(True)

    if self.print_time:
      self.print_times()

  # ----------------------------------------------------------------------------

  def _set_h_only_group_occupancies(self):
    '''
    An H of an atom group without heavy atoms, on a blank parent, belongs to
    the conformer of the atom bonded to the parent with its letter: that atom's
    occupancy, never above the parent's. The shared reset gives it the parent's
    (no heavy atoms to take a conformer's from). No such atom: that conformer's
    occupancy at the residue of a bonded atom of another letter, if any
    (a link that exists in the other conformer only); else left as it is.
    '''
    groups = [ag for ag in self.model.get_hierarchy().atom_groups()
              if ag.altloc != '' and ag.atoms_size() > 0 and
              all(a.element.strip().upper() in ('H', 'D') for a in ag.atoms())]
    if not groups: return
    grm = self.model.get_restraints_manager().geometry
    fsc0 = grm.shell_sym_tables[0].full_simple_connectivity()
    atoms = self.model.get_atoms()
    occ = self.model.get_occ()
    for ag in groups:
      for h in ag.atoms():
        if fsc0[h.i_seq].size() == 0: continue
        parent = atoms[fsc0[h.i_seq][0]]
        if parent.parent().altloc != '': continue
        partners = [atoms[j].occ for j in fsc0[parent.i_seq]
                    if atoms[j].parent().altloc == ag.altloc
                    and atoms[j].element.strip().upper() not in ('H', 'D')]
        if not partners:
          # The conformer of the H at the residue of an atom bonded to the
          # parent in another letter, without a bond to the parent (1pq7
          # CYS A 41 SG B, 3.1 A from CYS A 57 SG, whose disulfide partner
          # is SG A: HG B 57 takes the occupancy of CYS 41 B).
          for j in fsc0[parent.i_seq]:
            other = atoms[j]
            if other.parent().altloc == '': continue
            if other.element.strip().upper() in ('H', 'D'): continue
            for group in other.parent().parent().atom_groups():
              if group.altloc != ag.altloc: continue
              partners.extend(a.occ for a in group.atoms()
                              if a.element.strip().upper() not in ('H', 'D'))
        if partners:
          occ[h.i_seq] = min(partners + [parent.occ])
    self.model.set_occupancies(values = occ)

  def _h_identities(self):
    '''
    {(residue part, altloc, name): xyz} of every H/D; residue part as in
    hd_exchange.site_key()
    '''
    h = self.model.get_hierarchy()
    parts = residue_parts(h)
    return dict((parts[a.parent().memory_id()] + (a.parent().altloc, a.name),
                 a.xyz)
                for a in h.atoms() if a.element.strip().upper() in ('H', 'D'))

  # ----------------------------------------------------------------------------

  def keep_h_on_own_sites(self):
    '''
    keep_existing_H: riding idealization rebuilds the H of a parent from the
    ideal dihedral, so a kept propeller can come back turned by one site, each
    H on another one's site. Per parent and altloc, deal the group's ideal
    sites to its H so that the kept H move least in total (all permutations,
    first found on a tie); new H take the remaining sites.
    '''
    if not self._existing_h_xyz: return
    riding_h_manager = self.model.riding_h_manager
    if riding_h_manager is None: return
    h = self.model.get_hierarchy()
    atoms = h.atoms()
    parts = residue_parts(h)
    groups = {}
    for i_seq, rc in enumerate(riding_h_manager.h_parameterization):
      if rc is None: continue
      groups.setdefault((rc.a0, atoms[i_seq].parent().altloc), []).append(
        i_seq)
    sites_cart = self.model.get_sites_cart()
    changed = False
    for group in groups.values():
      if len(group) < 2: continue
      old = [self._existing_h_xyz.get(parts[atoms[i].parent().memory_id()] +
               (atoms[i].parent().altloc, atoms[i].name)) for i in group]
      if all(x is None for x in old): continue
      sites = [matrix.col(sites_cart[i]) for i in group]
      def moved(order):
        return sum((sites[j] - matrix.col(x)).length()
                   for x, j in zip(old, order) if x is not None)
      best = min(itertools.permutations(range(len(group))), key=moved)
      if list(best) == list(range(len(group))): continue
      for i, j in zip(group, best):
        sites_cart[i] = sites[j].elems
      changed = True
    if changed:
      self.model.set_sites_cart(sites_cart)

  # ----------------------------------------------------------------------------

  def name_nh2_h(self):
    '''
    IUPAC names for placed planar NH2 H (name_nh2_h()); supplied H/D keep
    theirs, and the H placed next to one takes the other name. Pairs whose
    restraints fix the side against IUPAC go to nh2_side_fixed.
    '''
    hierarchy = self.model.get_hierarchy()
    supplied = None
    if self._existing_h:
      parts = residue_parts(hierarchy)
      def supplied(a):
        return (parts[a.parent().memory_id()] + (a.parent().altloc, a.name)
                in self._existing_h)
    _, fixed = name_nh2_h(hierarchy,
      self.model.get_restraints_manager().geometry, supplied)
    for h1, text in fixed:
      ag = h1.parent()
      rg = ag.parent()
      ref = [g[2] for g in _IUPAC_NH2[ag.resname.strip()]
             if h1.name.strip()[1:] == g[3]][0]
      self.nh2_side_fixed.append('%s %s %s%s%s %s trans to %s (IUPAC: cis), '
        'kept: %s' % (ag.resname.strip(), rg.parent().id.strip(),
        rg.resseq.strip(), rg.icode.strip(),
        (' altloc %s' % ag.altloc) if ag.altloc.strip() else '',
        h1.name.strip(), ref, text))

  def nh2_side_fixed_text(self):
    '''
    The report of nh2_side_fixed (show(), reduce2's description); '' if
    there is none.
    '''
    if not self.nh2_side_fixed: return ''
    return '\n'.join(['Planar NH2 H kept on the sides their restraints fix, '
      'against the IUPAC names:'] + [' ' + s for s in self.nh2_side_fixed])

  # ----------------------------------------------------------------------------

  def _names_as_processed(self, sites_before):
    '''
    Processing writes an atom name with the usual padding ('HE2 ' becomes
    ' HE2'). The names taken before it are brought to the names of the
    processed hierarchy, so that the exchange and the later renames find
    them: sites_before (atom_group_sites(), changed in place) and the H of
    the input. Matched by residue, conformer and stripped name. Where two
    atoms of a residue and conformer have the same stripped name, before or
    after, their names stay as they are.
    '''
    hierarchy = self.model.get_hierarchy()
    parts = residue_parts(hierarchy)
    changed = {}
    for ag in hierarchy.atom_groups():
      group = parts[ag.memory_id()] + (ag.altloc,)
      before = sites_before.get(group)
      if before is None: continue
      names = list(ag.atoms().extract_name())
      if names == before[0]: continue
      processed = {}
      for name in names:
        key = name.strip()
        # None: not unique
        processed[key] = None if key in processed else name
      stripped = [n.strip() for n in before[0]]
      for key in set(stripped):
        if stripped.count(key) > 1: processed[key] = None
      before[0][:] = [processed.get(key) or name
        for name, key in zip(before[0], stripped)]
      changed[group] = processed
    if not (changed and self._existing_h): return
    def as_processed(key):
      name = changed.get(key[:-1], {}).get(key[-1].strip())
      return key if name is None else key[:-1] + (name,)
    self._existing_h = set(as_processed(k) for k in self._existing_h)
    self._existing_h_xyz = dict((as_processed(k), v)
      for k, v in self._existing_h_xyz.items())

  def _follow_symmetric_renames(self):
    '''
    Processing exchanged the names of two sites (renamed_symmetric_atoms):
    an H of the input on one of them is known by the name its site has now.
    '''
    if not (self._existing_h and self.renamed_symmetric_atoms): return
    pairs = dict(((r.part, r.altloc), r.pairs)
      for r in self.renamed_symmetric_atoms)
    hierarchy = self.model.get_hierarchy()
    parts = residue_parts(hierarchy)
    entries = []
    for ag in hierarchy.atom_groups():
      part = parts[ag.memory_id()]
      found = pairs.get((part, ag.altloc))
      if not found: continue
      names = dict((a.name.strip(), a.name) for a in ag.atoms())
      entries += [(part, ag.altloc, names[first], names[second])
        for first, second in found]
    self._existing_h_xyz = rekey_records(self._existing_h_xyz, entries)
    self._existing_h = set(rekey_records(
      dict.fromkeys(self._existing_h, True), entries))

  def _log_rename(self, parent, atom, old_name, part=None):
    '''
    Log the rename of atom (it carries the new name) if it was in the input.
    '''
    self._log_moves(parent, ((atom, old_name, atom.name),), part=part)

  def _log_moves(self, parent, moves, part=None):
    '''
    Log the renames moves, (atom, old name, new name) made at once, if one of
    the atoms was in the input.
    '''
    if not self._existing_h: return
    if part is None: part = residue_part(moves[0][0].parent())
    old_keys = [part + (a.parent().altloc, old) for a, old, new in moves]
    existed = [k in self._existing_h for k in old_keys]
    if not any(existed): return
    for k in old_keys: self._existing_h.discard(k)
    for (a, old, new), e in zip(moves, existed):
      if e: self._existing_h.add(part + (a.parent().altloc, new))
    self.renamed_existing_h.append(rename_entry(part, parent.parent().altloc,
      [(old, new) for a, old, new in moves]))

  # ----------------------------------------------------------------------------

  def _log_swaps(self, swaps):
    '''
    Log the swaps of name_prochiral_h() that involve input H
    '''
    if not (swaps and self._existing_h): return
    parts = residue_parts(self.model.get_hierarchy())
    for parent, moves in swaps:
      self._log_moves(parent, moves,
        part=parts[moves[0][0].parent().memory_id()])

  # ----------------------------------------------------------------------------

  def unrestrained_hd_selection(self):
    '''
    With keep_existing_H, the H/D of the residues without restraints
    (no_H_placed_mlq), by residue_group and resname: the same name can have
    restraints elsewhere. Otherwise nothing.
    '''
    sel = flex.bool(self.model.size(), False)
    if not (self.keep_existing_H and self.residue_keys_no_restraints):
      return sel
    for m in self.model.get_hierarchy().models():
      for chain in m.chains():
        for rg in chain.residue_groups():
          for ag in rg.atom_groups():
            if ((m.id, chain.id, rg.resseq, rg.icode, ag.resname) not in
                self.residue_keys_no_restraints): continue
            for a in ag.atoms():
              if a.element_is_hydrogen(): sel[a.i_seq] = True
    return sel

  # ----------------------------------------------------------------------------

  def find_residues_without_restraints(self, sel_isolated):
    '''
    Residues that got H but have no bond at all in the processed model: their
    H go with the lone H, which are not reported otherwise. A truncated
    residue keeps the bonds of the atoms it has and is not listed.
    '''
    self.residues_no_restraints = list()
    for m in self.model.get_hierarchy().models():
      for chain in m.chains():
        for rg in chain.residue_groups():
          if ((m.id, chain.id, rg.resseq, rg.icode) not in
              self.residue_keys_new_h): continue
          if not sel_isolated.select(rg.atoms().extract_i_seq()).all_eq(True):
            continue
          # its H are lone H: one record each in _record_lone_h()
          self._no_bond_residues.add((m.id, chain.id, rg.resseq, rg.icode))
          resid = '%s %s %s' % (rg.atom_groups()[0].resname.strip(),
            chain.id.strip(), rg.resseq.strip())
          if resid not in self.residues_no_restraints:
            self.residues_no_restraints.append(resid)

  # ----------------------------------------------------------------------------

  def find_na_terminal_h(self, hierarchy=None, supplied=None):
    '''
    Labels of the terminal hydroxyl H that this run added (na_terminal_h):
    the report of na_terminal_h_text(). H supplied in the input are not new.
    :param hierarchy: the hierarchy to take them from, when H were removed
    after placement (leave_out_h_on_own_mate()); None: the placed model.
    :param supplied: with hierarchy, the memory_id() of the H of the input
    (h_origins()).
    '''
    self.site_labels_na_terminal_h = list()
    if not self.na_terminal_h: return
    if hierarchy is None:
      hierarchy = self.model.get_hierarchy()
      parts = residue_parts(hierarchy)
    for a in hierarchy.atoms():
      if a.name.strip() not in ("HO5'", "HO3'"): continue
      if get_class(name=a.parent().resname) != 'common_rna_dna': continue
      if supplied is not None:
        if a.memory_id() in supplied: continue
      elif self._atom_key(parts, a) in self._existing_h: continue
      self.site_labels_na_terminal_h.append(
        a.id_str().replace('pdb=','').replace('"',''))

  def na_terminal_h_text(self):
    '''
    The report of the terminal hydroxyl H added at nucleic-acid ends (show(),
    reduce2's description); '' if there is none.
    '''
    if not self.site_labels_na_terminal_h: return ''
    lines = ["Hydroxyl H added at free nucleic-acid ends: an O5' without "
      "phosphate or an unlinked O3'",
      'is a hydroxyl in the model as given; this does not show whether a '
      'phosphate was present experimentally.']
    for label in self.site_labels_na_terminal_h:
      lines.append('  ' + label)
    if self.use_neutron_distances:
      lines.append('The listed names are H labels from placement, before any '
        'requested isotope conversion.')
    return '\n'.join(lines)

  def _note_na_gap_end(self, m, rg, ag, o_name):
    # one line per end: the conformers of a split O are one end
    for g in [ag] + list(rg.atom_groups()):
      o = g.get_atom(o_name)
      if o is None: continue
      label = o.id_str().replace('pdb=', '').replace('"', '')
      key = (m.id, rg.parent().id, rg.resid(), o_name)
      if key not in [k for k, l in self.site_labels_na_gap_ends]:
        self.site_labels_na_gap_ends.append((key, label))
        self._not_placed(o, 'na_gap_end', o, h_name='H' + o_name)
      return

  def na_terminal_gap_text(self):
    '''
    The report of free nucleic-acid ends at chain breaks that got no hydroxyl
    H (na_terminal_h chain_ends); '' if there is none.
    '''
    if not self.site_labels_na_gap_ends: return ''
    lines = [na_gap_title(len(self.site_labels_na_gap_ends)) + ':']
    for key, label in self.site_labels_na_gap_ends:
      lines.append('  ' + label)
    lines.append('Only the first and the last nucleotide of a chain get one. '
      'Modelled chain')
    lines.append('boundaries do not establish experimental termini.')
    return '\n'.join(lines)

  def add_shared_parent_h_restraints(self):
    '''
    Microheterogeneity site (iotbx.pdb.altloc_completion: residue groups of
    one position with more than one residue name) with an atom without
    altloc: 1ejg Pro A 22 / Ser B, C 22, one blank N labelled PRO. The atom
    belongs to every conformer of the site, but pdb_interpretation gives it
    to the residue it is labelled with only: Ser B and C have no N, so no
    N-H bond and no CA-N-H angle, and their amide H was a lone H, removed
    (parent atom not in the model). The Ser CA is joined to the N by a bond
    of automatic linking and nothing else (two residue groups, as read from
    a PDB file), or not at all (one residue group, mmCIF).

    For each H without a bond whose parent in its dictionary is not in its
    own residue but is one such blank atom of the site, bonded to a non-H
    atom of the H's atom group (by a bond restraint, or by distance and a
    bond of the dictionary of the H's residue, which is then added): add
    the bond and the angles at the parent
    that the dictionary of the H's residue defines, with the atoms of the
    H's conformer, and move the H off its bogus site to the bond length
    from the parent, away from the parent's neighbours in the conformer
    (the bond is added by distance). add_link_h_restraints() then adds what
    the peptide link defines for an amide H. No non-H atom is touched.

    Only reduce2 places H from these restraints, so this is not the whole
    fix: refinement does not restrain these residues properly either, and
    the place for that is pdb_interpretation
    (mmtbx/monomer_library/tst_pdb_interpretation_microheterogeneity.py).
    '''
    from iotbx.pdb.altloc_completion import microheterogeneity_sites
    from iotbx.pdb.altloc_completion import bonded as bonded_by_distance
    sites = microheterogeneity_sites(self.model.get_hierarchy())
    if not sites: return
    grm = self.model.get_restraints_manager().geometry
    atoms = self.model.get_atoms()
    sites_cart = self.model.get_sites_cart()
    bps, asu = grm.get_all_bond_proxies(sites_cart = sites_cart)
    bonds = {}
    for proxy in list(bps) + list(asu):
      if   isinstance(proxy, ext.bond_simple_proxy): i,j = proxy.i_seqs
      elif isinstance(proxy, ext.bond_asu_proxy):    i,j = proxy.i_seq, proxy.j_seq
      else: continue
      bonds.setdefault(i, []).append(j)
      bonds.setdefault(j, []).append(i)
    is_h = lambda a: a.element.strip().upper() in ('H', 'D')
    new_bonds, new_angles = [], []
    added = set()
    for rgs in sites:
      # the blank non-H atoms of the site, by name
      blank = {}
      for rg in rgs:
        for ag in rg.atom_groups():
          if ag.altloc != '': continue
          for a in ag.atoms():
            if not is_h(a): blank.setdefault(a.name.strip(), []).append(a)
      if not blank: continue
      for rg in rgs:
        for ag in rg.atom_groups():
          if ag.altloc == '': continue
          lone = [a for a in ag.atoms() if is_h(a) and not bonds.get(a.i_seq)]
          if not lone: continue
          # its own residue: this group and the blank one of its name
          own = [g for g in rg.atom_groups()
                 if g.altloc == '' and g.resname == ag.resname] + [ag]
          def find(name):
            for g in own:
              a = g.get_atom(name)
              if a is not None: return a
            shared = blank.get(name, [])
            return shared[0] if len(shared) == 1 else None
          mlq = mon_lib_query(residue=ag, mon_lib_srv=self.query_mon_lib_srv,
            raise_sorry=False)[0]
          if mlq is None: continue
          parent_of = _h_parent_names(ag, self.query_mon_lib_srv)
          for h in lone:
            h_name = h.name.strip()
            if h_name not in parent_of: h_name = normalized_name(h).strip()
            p_name = parent_of.get(h_name)
            if not p_name: continue
            if any(g.get_atom(p_name) is not None for g in own): continue
            parent = find(p_name)
            if parent is None: continue
            # the neighbours of the parent in the H's conformer; one of them
            # in the H's atom group
            near = [atoms[j] for j in set(bonds.get(parent.i_seq, []))
                    if not is_h(atoms[j])
                    and atoms[j].parent().altloc in ('', ag.altloc)]
            if not [a for a in near
                    if a.parent().memory_id() == ag.memory_id()]:
              # no bond restraint to the H's atom group: the dictionary's,
              # where the atoms are at bonding distance
              for b in mlq.bond_list:
                names = [b.atom_id_1, b.atom_id_2]
                if p_name not in names or b.value_dist is None: continue
                names.remove(p_name)
                x = ag.get_atom(names[0])
                if x is None or is_h(x): continue
                if not bonded_by_distance(parent, x): continue
                near.append(x)
                key = tuple(sorted([parent.i_seq, x.i_seq]))
                if key in added: continue
                added.add(key)
                new_bonds.append(geometry_restraints.bond_simple_proxy(
                  i_seqs         = key,
                  distance_ideal = b.value_dist,
                  weight         = 1./(b.value_dist_esd or 0.02)**2))
            if not [a for a in near
                    if a.parent().memory_id() == ag.memory_id()]: continue
            bond = [b for b in mlq.bond_list
                    if set([b.atom_id_1, b.atom_id_2]) == set([p_name, h_name])]
            if not bond or bond[0].value_dist is None: continue
            ideal = bond[0].value_dist
            if (self.use_neutron_distances and
                bond[0].value_dist_neutron is not None):
              ideal = bond[0].value_dist_neutron
            esd = bond[0].value_dist_esd or 0.02
            new_bonds.append(geometry_restraints.bond_simple_proxy(
              i_seqs         = sorted([parent.i_seq, h.i_seq]),
              distance_ideal = ideal,
              weight         = 1./esd**2))
            for a in mlq.angle_list:
              ends = [a.atom_id_1, a.atom_id_3]
              if a.atom_id_2 != p_name or h_name not in ends: continue
              if a.value_angle is None or not a.value_angle_esd: continue
              ends.remove(h_name)
              x = find(ends[0])
              if x is None or is_h(x): continue
              new_angles.append(geometry_restraints.angle_proxy(
                i_seqs      = [x.i_seq, parent.i_seq, h.i_seq],
                angle_ideal = a.value_angle,
                weight      = 1./a.value_angle_esd**2))
            r_p = matrix.col(parent.xyz)
            away = matrix.col((0, 0, 0))
            for a in near:
              away -= (matrix.col(a.xyz) - r_p).normalize()
            if away.length() < 1.e-3: away = matrix.col((1, 0, 0))
            sites_cart[h.i_seq] = r_p + ideal*away.normalize()
    if not new_bonds: return
    self.model.set_sites_cart(sites_cart)
    grm.add_new_bond_restraints_in_place(proxies = new_bonds,
      sites_cart = sites_cart)
    if new_angles: grm.add_angles_in_place(new_angles)

  def add_na_terminal_h_restraints(self):
    '''
    The dihedral riding H needs for the HO5' of a 5'-OH end (na_terminal_h):
    pdb_interpretation gives a 3' end C4'-C3'-O3'-HO3' but a 5' end without
    P no C4'-C5'-O5'-HO5'. Added where missing (standard nucleotides only):
    staggered, ideal 180, esd 30, periodicity 3 (the geostd DNA dictionaries'
    value); atoms taken from the H's conformer.
    '''
    if not self.na_terminal_h: return
    atoms = self.model.get_hierarchy().atoms()
    hs = [a for a in atoms if a.name.strip() == "HO5'"
          and get_class(name=a.parent().resname) == 'common_rna_dna']
    if not hs: return
    grm = self.model.get_restraints_manager().geometry
    in_dihedral = set()
    for proxy in grm.get_dihedral_proxies():
      in_dihedral.update(proxy.i_seqs)
    new = geometry_restraints.shared_dihedral_proxy()
    for h in hs:
      if h.i_seq in in_dihedral: continue
      ag = h.parent()
      altloc = ag.altloc.strip()
      def find(name):
        # the H's conformer: blank or its altloc; any group for a blank H
        for g in ag.parent().atom_groups():
          if altloc and g.altloc.strip() not in ('', altloc): continue
          for a in g.atoms():
            if a.name.strip() == name: return a
        return None
      o5, c5, c4 = find("O5'"), find("C5'"), find("C4'")
      if None in (o5, c5, c4): continue
      new.append(geometry_restraints.dihedral_proxy(
        i_seqs      = [c4.i_seq, c5.i_seq, o5.i_seq, h.i_seq],
        angle_ideal = 180.0,
        weight      = 1./30.**2,
        periodicity = 3))
    # the in_dihedral skip keeps this free of duplicates
    if new.size():
      grm.add_dihedrals_in_place(new, check_for_duplicates=False)

  def _user_defined_resnames(self):
    '''
    Residue names defined (comp_<name>) by a restraint object of the model
    that is not one generated from the CCD: those are recognized by identity
    (_auto_restraint_objects, generated_restraint_objects), not by name, so a
    user file called auto_<name> still counts.
    '''
    generated = (list(self._auto_restraint_objects) +
                 list(self.generated_restraint_objects))
    names = set()
    for fname, cif_obj in self.model.get_restraint_objects() or []:
      if cif_obj is None: continue
      if [g for g in generated if g is cif_obj]: continue
      for key in cif_obj.keys():
        # comp_list is the index of the file, not a residue
        if key.startswith('comp_') and key != 'comp_list':
          names.add(key[len('comp_'):].upper())
    return names

  def add_link_h_restraints(self):
    '''
    The peptide link defines the angle C-N-H (TRANS, 124.3 deg) and the amide
    plane C-N-CA-H, both by atom name.
    A residue in the chain whose amide H is called anything else - 9FZ H3,
    9G2 H6, 1133 of the 2211 peptide-like geostd entries with an N-H - gets no
    such restraint: pdb_interpretation only retries the v2/v3 spelling of the
    name and then drops the definition. Nothing then fixes the H direction,
    riding calls it a rotatable amine H, and it can end up on the preceding
    carbonyl C (5nxq, 17 deg). Add both to this model's restraints. The plane
    is added whole: without the H it holds three atoms, which are coplanar
    whatever they do.

    The angle C-N-H, the angle C-N-X and the plane C, N, X, H are checked one
    by one, so one that exists does not stop the others. X is CA, or, when N
    has no CA (9eor HT7, a beta-amino acid), its one heavy neighbour in the
    same residue and conformer; with none or several there is no fallback and
    the H stays refused. Riding needs C-N-X to parameterize the H; the plane
    keeps it planar. With the fallback, N-H and X-N-H take the peptide values
    (HT7 has the free amine's 0.89/1.04 A) unless a user CIF defines the
    residue (_user_defined_resnames(); CCD-generated ones do not count).
    Limitation: such a CIF keeps its X-N-H, so the three angles at N
    need not add up to 360 under the plane (HT7 109.45: 124.3 + 121.7 + 109.45
    = 355.45 deg). Placement does not change (riding puts the H on the
    bisector); a caller minimizing with these restraints sees the conflict.

    Only reduce2 places H from these restraints, so this is not the whole fix:
    refinement has the same gap, and the proper place for it is the name
    resolution in pdb_interpretation.
    '''
    srv = self.model.get_mon_lib_srv()
    link = getattr(srv, 'link_link_id_dict', {}).get('TRANS')
    if link is None: return
    defs = [a for a in link.angle_list
            if a.atom_id_2.strip() == 'N' and a.atom_id_3.strip() in ('H', 'D')
            and a.value_angle is not None and a.value_angle_esd]
    if not defs: return
    angle_ideal, esd = defs[0].value_angle, defs[0].value_angle_esd
    # CA-N-H: the dictionary of a free amino acid gives the sp3 amine value
    # (9FZ 108.5), which does not belong to an amide N. In the plane the three
    # angles add up to 360, so the link fixes this one too.
    ca = [a for a in link.angle_list
          if a.atom_id_2.strip() == 'N' and a.atom_id_3.strip() == 'CA'
          and a.value_angle is not None]
    ca_ideal = 360. - angle_ideal - ca[0].value_angle if ca else None
    # the plane that carries the H, if the link has one (TRANS plane2)
    planes = {}
    for p in getattr(link, 'plane_list', []):
      planes.setdefault(p.plane_id, []).append(p)
    plane_esd = None
    for rows in planes.values():
      names = set(r.atom_id.strip() for r in rows)
      if names >= set(['C', 'N', 'CA']) and names & set(['H', 'D']):
        plane_esd = min(r.dist_esd for r in rows if r.dist_esd)
        break
    grm = self.model.get_restraints_manager().geometry
    atoms = self.model.get_atoms()
    elements = self.model.get_hierarchy().atoms().extract_element()
    bps, asu = grm.get_all_bond_proxies(sites_cart = self.model.get_sites_cart())
    bonds = {}
    for proxy in list(bps) + list(asu):
      if   isinstance(proxy, ext.bond_simple_proxy): i,j = proxy.i_seqs
      elif isinstance(proxy, ext.bond_asu_proxy):    i,j = proxy.i_seq, proxy.j_seq
      else: continue
      bonds.setdefault(i, []).append(j)
      bonds.setdefault(j, []).append(i)
    new, planarities, stale = [], [], []
    n_h_changed = False
    known = {}
    for proxy in grm.angle_proxies:
      i, j, k = proxy.i_seqs
      known[(min(i, k), j, max(i, k))] = proxy.angle_ideal
    planes_with_h = {}
    for proxy in grm.planarity_proxies:
      i_seqs = set(proxy.i_seqs)
      for i in i_seqs:
        if elements[i].strip() in ('H', 'D'):
          planes_with_h.setdefault(i, []).append(i_seqs)
    user_comps = self._user_defined_resnames()
    xh_lengths = (get_library_neutron_xh() if self.use_neutron_distances
                  else get_library_xray_xh())
    # H/A must not get C/B of the previous residue (7a5m ALA A 103: N without
    # altloc, CA and H in A and B)
    altloc = lambda i: atoms[i].parent().altloc.strip()
    same_conf = lambda i, j: '' in (altloc(i), altloc(j)) or altloc(i) == altloc(j)
    for i_h, atom in enumerate(atoms):
      if elements[i_h].strip() not in ('H', 'D'): continue
      heavy = [j for j in set(bonds.get(i_h, []))
               if elements[j].strip() not in ('H', 'D')]
      if len(heavy) != 1: continue
      i_n = heavy[0]
      if atoms[i_n].name.strip() != 'N': continue
      rg_n = atoms[i_n].parent().parent()
      for i_c in set(bonds.get(i_n, [])):
        if atoms[i_c].name.strip() != 'C': continue
        if atoms[i_c].parent().parent().memory_id() == rg_n.memory_id(): continue
        if not same_conf(i_c, i_h): continue
        key = (min(i_c, i_h), i_n, max(i_c, i_h))
        c_n_h_exists = key in known
        if not c_n_h_exists:
          known[key] = angle_ideal
          new.append(geometry_restraints.angle_proxy(
            i_seqs      = [i_c, i_n, i_h],
            angle_ideal = angle_ideal,
            weight      = 1./esd**2))
        # the residue of N: its residue group, and another one at the same
        # position (microheterogeneity read from a PDB file: the Ser CA of
        # 1ejg 22 is bonded to the blank N stored in the Pro residue group)
        rg_id = (rg_n.parent().memory_id(), rg_n.resid())
        def position(j):
          rg_j = atoms[j].parent().parent()
          return (rg_j.parent().memory_id(), rg_j.resid())
        in_residue = [j for j in set(bonds.get(i_n, []))
                      if elements[j].strip() not in ('H', 'D')
                      and position(j) == rg_id]
        i_ca = [j for j in in_residue
                if atoms[j].name.strip() == 'CA' and same_conf(j, i_h)]
        fallback = False
        if not [j for j in in_residue if atoms[j].name.strip() == 'CA']:
          others = [j for j in in_residue if same_conf(j, i_h)
                    and elements[j].strip().upper() in nonmetals]
          if len(others) == 1:
            i_ca = others
            fallback = True
        # a covalent link (cyclic peptide, 1evd MDH 5 C - ACB 1 N) has the bond
        # but not C-N-CA, which riding H needs for an H with two heavy neighbours
        if ca and ca[0].value_angle_esd and i_ca:
          key_ca = (min(i_c, i_ca[0]), i_n, max(i_c, i_ca[0]))
          if key_ca not in known:
            known[key_ca] = ca[0].value_angle
            new.append(geometry_restraints.angle_proxy(
              i_seqs      = [i_c, i_n, i_ca[0]],
              angle_ideal = ca[0].value_angle,
              weight      = 1./ca[0].value_angle_esd**2))
        if plane_esd and i_ca:
          i_seqs = [i_c, i_n, i_ca[0], i_h]
          have_plane = [p for p in planes_with_h.get(i_h, [])
                        if set(i_seqs) <= p]
          if not have_plane:
            planarities.append(geometry_restraints.planarity_proxy(
              i_seqs  = flex.size_t(i_seqs),
              weights = flex.double([1./plane_esd**2]*len(i_seqs))))
        resname = atoms[i_n].parent().resname.strip().upper()
        if fallback and resname not in user_comps:
          bond = grm.bond_params_table.lookup(i_n, i_h)
          bond.distance_ideal = xh_lengths['N']
          n_h_changed = True
          if ca_ideal is not None:
            key_ca = (min(i_c, i_ca[0]), i_n, max(i_c, i_ca[0]))
            stale.append((i_ca[0], i_n, i_h, 360. - known[key] - known[key_ca]))
        elif (ca_ideal is not None and i_ca and not c_n_h_exists
              and not fallback):
          stale.append((i_ca[0], i_n, i_h, ca_ideal))
    # replace the amine CA-N-H of each of those residues by the amide value:
    # proxy_remove drops a proxy only when all of its atoms are selected, so
    # selecting the three atoms takes that angle and nothing else
    for i_ca, i_n, i_h, ideal in stale:
      weight = [p.weight for p in grm.angle_proxies
                if tuple(sorted(p.i_seqs)) == tuple(sorted((i_ca, i_n, i_h)))]
      if not weight: continue
      sel = flex.bool(len(atoms), False)
      for i in (i_ca, i_n, i_h): sel[i] = True
      grm.remove_angles_in_place(selection=sel)
      new.append(geometry_restraints.angle_proxy(
        i_seqs      = [i_ca, i_n, i_h],
        angle_ideal = ideal,
        weight      = weight[0]))
    if new: grm.add_angles_in_place(new)
    if planarities: grm.add_planarities_in_place(planarities)
    # the cached bond proxies hold copies of the old N-H, and riding reads them
    if n_h_changed: grm.reset_internals()

  def exclude_H_on_esterified_O(self):
    '''
    Remove H from an O that has two heavy neighbours: the dictionary of a free
    molecule gives the O a hydroxyl H, but here it is an ester or an ether -
    O3' of a nucleotide inside a chain carries the next phosphate. A polymer
    bond has origin_id 0, so exclude_H_on_links never sees these.
    Also remove H from the terminal O/S of a phosphodiester that bridges to
    another residue (pKa ~1): free-nucleotide dictionaries carry it (CCD BGM
    HOP2 in 2e4i, geostd GS HSP2 in 5zmn).
    Diesters within one residue keep their dictionary H (35G; 58 geostd
    entries have one).
    Heavy neighbours are counted by residue group and atom name: a blank O
    bonded to the same atom in two conformers (TYR OH shared, CZ A/B) is a
    hydroxyl, not an ether, and keeps one H per conformer.
    '''
    grm = self.model.get_restraints_manager().geometry
    bps, asu = grm.get_all_bond_proxies(
      sites_cart = self.model.get_sites_cart())
    atoms = self.model.get_hierarchy().atoms()
    elements = atoms.extract_element()
    is_h = lambda i: elements[i].strip() in ('H', 'D')
    # metal coordination is not an ester bond (A4: O-H on a metal keeps its H)
    metal = linking_class().get_origin_id('metal coordination')
    # one pass over the bonds, keeping only what O, S and P carry
    h_on, heavy_on = {}, {}
    for proxy in list(bps) + list(asu):
      if proxy.origin_id == metal: continue
      if   isinstance(proxy, ext.bond_simple_proxy): i,j = proxy.i_seqs
      elif isinstance(proxy, ext.bond_asu_proxy):    i,j = proxy.i_seq, proxy.j_seq
      else: continue
      for i_x, other in ((i, j), (j, i)):
        if elements[i_x].strip() not in ('O', 'S', 'P'): continue
        if is_h(other): h_on.setdefault(i_x, set()).add(other)
        else:           heavy_on.setdefault(i_x, set()).add(other)
    remove = set()
    # for the records: the parent of each H removed, and why
    why = {}
    residue = lambda i: atoms[i].parent().parent().memory_id()
    for i_o, hs in h_on.items():
      partners = set((residue(k), atoms[k].name)
                     for k in heavy_on.get(i_o, ()))
      if elements[i_o].strip() == 'O' and len(partners) > 1:
        remove.update(hs)
        for h in hs: why[h] = (i_o, 'bonded to %s' % ', '.join(
          sorted(atoms[k].name.strip() for k in heavy_on[i_o])))
    for i_p, neighbors in heavy_on.items():
      if elements[i_p].strip() != 'P': continue
      os_ = [k for k in neighbors if elements[k].strip() in ('O', 'S')]
      bridged = dict((k, heavy_on.get(k, set()) - {i_p}) for k in os_)
      bridged = dict((k, v) for k, v in bridged.items() if v)
      if len(bridged) < 2: continue
      r_p = residue(i_p)
      if all(residue(m) == r_p for v in bridged.values() for m in v): continue
      for k in os_:
        if k not in bridged:
          remove.update(h_on.get(k, ()))
          for h in h_on.get(k, ()): why[h] = (k, 'phosphodiester')
    if self.protonation_states and remove:
      remove = self._keep_state_h(sorted(remove), atoms,
        'has two heavy neighbours (ester or ether O)')
    remove = flex.size_t(sorted(remove))
    for h in remove:
      i_x, detail = why[h]
      self._not_placed(atoms[h], 'esterified_o', atoms[i_x], detail)
    if remove.size():
      sel = flex.bool(elements.size(), True).set_selected(remove, False)
      self.model = self.model.select(sel)

  def exclude_H_on_metal_thiolates(self):
    '''
    A thiol bound to a metal is taken as a thiolate (A4), and a selenol as a
    selenolate, listed apart: an H that reduce2 built on it is removed when thiol_metal_sites() finds the site covered
    (thiolate), and kept and reported when it is not (unresolved). Supplied
    H (keep_existing_H) are kept, with a note. Geometric contacts and
    metal-coordination proxies decide alike; exclude_H_on_links() leaves
    metal coordination to this step.
    '''
    self._exclude_H_at_metal_sites(thiol_metal_sites, METAL_ELEMENTS,
      self.site_labels_thiolate, self.thiol_h_unresolved,
      self.thiol_h_supplied_kept, cause='metal_thiolate')
    if has_selenium(self.model.get_hierarchy()):
      self._exclude_H_at_metal_sites(selenol_metal_sites, METAL_ELEMENTS,
        self.site_labels_selenolate, self.selenol_h_unresolved,
        self.selenol_h_supplied_kept, cause='metal_selenolate')

  def exclude_H_on_metal_acids(self):
    '''
    Remove the H that reduce2 built on acids bound to metals.

    An acid (acid_metal_sites(): carboxylic and carbonic acids, and the
    oxoacids of P and S with a P=O or S=O) bound to a metal is taken as
    deprotonated, as acid_metal_sites() decides for each kind of group: as
    exclude_H_on_metal_thiolates().
    '''
    self._exclude_H_at_metal_sites(acid_metal_sites, METAL_ELEMENTS,
      self.site_labels_acid, self.acid_h_unresolved,
      self.acid_h_supplied_kept, cause='metal_acid')

  def exclude_H_on_metal_bridges(self):
    '''
    Remove the H that reduce2 built on O-H bridging two metals.

    An O-H (bridging_metal_sites(): alcohol, phenol or N-OH) bridging two
    metals of bridging_metal_sites.metals is taken as deprotonated: as
    exclude_H_on_metal_thiolates(). Before the phenol and alcohol rules: the
    bridge decides.
    '''
    self._exclude_H_at_metal_sites(bridging_metal_sites,
      bridging_metal_sites.metals, self.site_labels_bridging,
      self.bridging_h_unresolved, self.bridging_h_supplied_kept,
      cause='metal_bridging')

  def exclude_H_on_metal_phenolates(self):
    '''
    Remove the H that reduce2 built on phenols, enols and N-OH on metals.

    A phenol (phenol_metal_sites(), also an enol or an N-OH) bound to a
    metal of PHENOLATE_METAL_ELEMENTS, or chelating Mg, is taken as
    deprotonated: as exclude_H_on_metal_thiolates().
    '''
    self._exclude_H_at_metal_sites(phenol_metal_sites,
      phenol_metal_sites.metals, self.site_labels_phenolate,
      self.phenol_h_unresolved, self.phenol_h_supplied_kept,
      cause='metal_phenolate')

  def exclude_H_on_metal_alkoxides(self):
    '''
    Remove the H that reduce2 built on alcohols on Ti, Zr, Hf, V, Mo or W.

    An alcohol (alkoxide_metal_sites()) bound to Ti, Zr, Hf, V, Mo or W is
    taken as an alkoxide: as exclude_H_on_metal_thiolates().
    '''
    self._exclude_H_at_metal_sites(alkoxide_metal_sites,
      ALKOXIDE_METAL_ELEMENTS, self.site_labels_alkoxide,
      self.alkoxide_h_unresolved, self.alkoxide_h_supplied_kept,
      cause='metal_alkoxide')

  def exclude_H_on_metal_bound_N(self):
    '''
    A backbone amide N (with a preceding residue), a thymine/uracil N3, a
    sulfonamide N (one H of an NH2), an azolium N or a lactam N bound to a
    metal of NH_METAL_ELEMENTS is taken as deprotonated (A5): as
    exclude_H_on_metal_thiolates(), with metal_nh_sites(). Other N-H next to
    such a metal (not His ring N) are kept and listed.
    '''
    self._exclude_H_at_metal_sites(metal_nh_sites, NH_METAL_ELEMENTS,
      self.site_labels_metal_nh, self.metal_nh_unresolved,
      self.metal_nh_supplied_kept, self.metal_nh_reported, cause='metal_nh')

  def _atom_key(self, parts, a):
    return parts[a.parent().memory_id()] + (a.parent().altloc, a.name)

  def _nh3_plus(self, n, i_n):
    return dictionary_nh3_plus(self.model, n, i_n, self.query_mon_lib_srv)

  def _h_order(self, n):
    # dictionary order of the H on n; H1-H3 of an N-terminal propeller first
    try:
      cc = self.query_mon_lib_srv.get_comp_comp_id_direct(
        n.parent().resname.strip())
    except Exception:
      cc = None
    names = [a.atom_id.strip() for a in cc.atom_list] if cc is not None else []
    def order(h):
      name = h.name.strip()
      if n.name.strip() == 'N' and name in ('H1', 'H2', 'H3'):
        return (0, 0, name)
      return (1, names.index(name) if name in names else len(names), name)
    return order

  def convert_metal_bound_amines(self):
    """
    metal_bound_amines_as_nh2 (A5 C1b): place a coordinating NH3+ as NH2.
    Which N: a primary amine by metal_amine_sites() (one heavy neighbour, a
    C without a multiple bond, N in no plane) that the dictionary makes NH3+
    (three H, energy type NT3 or formal charge +1). Neutral NH2 keep both H.
    Metal: one position of AMINE_METAL_ELEMENTS covering the H sites (step B's
    window, coverage and altloc rules), also through symmetry (the
    contact's image). Each complete conformer (conformer_groups()) is
    judged with its own metals.
    Placement: place_metal_nh2() builds and checks the two H first. Only an
    accepted site loses the first H in dictionary order (H1 of a propeller)
    and gets the coordinates. The two H keep their names and are left out of
    riding H (setup_riding_h_manager()), so they are not parameterized for
    riding in refinement. Not accepted: listed with the reason, no H removed.
    Unresolved and listed: metal positions without one frame, alternate
    positions of the heavy neighbour, coverage below the population, H
    split over blank and alternate groups (completed as with the option
    off).
    Supplied H (approach=add or place, keep_existing_H): the conversion
    deletes no supplied H. Two supplied H with a metal in the window keep
    their coordinates and are not completed to NH3. One supplied H stays and
    the second is built around it; if that fails, the group is completed and
    re-idealized as with the option off. Three supplied H stay. Limit: a
    supplied NH2 whose H are split over blank and alternate groups is
    completed and re-idealized as with the option off. approach=optimize
    does not run placement: protect_supplied_metal_amines().
    Chain starts (C1c): place_n_terminal_propeller() builds their NH3; each
    one judged gets one line in metal_amine_chain_starts.
    """
    elements = self.model.get_hierarchy().atoms().extract_element()
    if not any(e.strip().upper() in AMINE_METAL_ELEMENTS for e in elements):
      return
    sites = metal_amine_sites(self.model, self._contact_cs,
      mon_lib_srv = self.query_mon_lib_srv)
    # why a chain start with NH3 from the option might not be judged below
    for i_h, a in sites.amine.items():
      if a.branch == PRIMARY_AMINE: continue
      n = sites.atoms[a.i_n]
      self._chain_start_why.setdefault(
        (residue_key(n.parent().parent()), n.parent().altloc), a.branch)
    if not sites.h_sites: return
    hierarchy = self.model.get_hierarchy()
    atoms = hierarchy.atoms()
    parts = residue_parts(hierarchy)
    key = lambda a: self._atom_key(parts, a)
    supplied = lambda a: self.keep_existing_H and key(a) in self._existing_h
    in_window = {}
    for c in sites.contacts:
      in_window.setdefault(c.i_x, []).append(c)
    by_n = {}
    for site in sites.h_sites:
      by_n.setdefault(site.i_x, []).append(site)
    grm = self.model.get_restraints_manager().geometry
    bond_ideal = {}
    for p in grm.get_all_bond_proxies(sites_cart = self.model.get_sites_cart())[0]:
      bond_ideal[tuple(sorted(p.i_seqs))] = p.distance_ideal
    angle_ideal = {}
    for p in grm.angle_proxies:
      i, j, k = p.i_seqs
      angle_ideal[(min(i, k), j, max(i, k))] = p.angle_ideal
    remove, install = [], {}
    for i_n in sorted(by_n):
      n = atoms[i_n]
      label = _atom_label(n)
      # a metal-bound chain start with NH3 from the propeller (C1c): what
      # n_terminal_charge alone places
      start_key = (residue_key(n.parent().parent()), n.parent().altloc)
      start = None
      if n.name.strip() == 'N':
        start = self._chain_start_sites.get(start_key)
      conformers = conformer_groups(by_n[i_n],
        lambda s: atoms[s.i_h].parent().altloc)
      def start_line(outcome, alt):
        self._chain_start_judged.add(start_key)
        label = self._chain_start_label.get(start_key, _residue_label(n))
        if len(conformers) > 1 and alt and 'conformer' not in label:
          label += ' conformer %s' % alt
        self._start_message('%s: metal-bound chain start, %s%s' % (label,
          outcome, self._start_setting(start, outcome == 'placed as NH2')))
      # per complete conformer (blank H counted in each)
      for alt, group, mixed in conformers:
        hs = [atoms[s.i_h] for s in group]
        own = [s for s in group if atoms[s.i_h].parent().altloc == alt] or group
        contacts = list(own[0].contacts)
        window = in_window.get(i_n, [])
        if not window: continue
        contact = '; '.join(sites.contact_text(c) for c in (contacts or window))
        if len(hs) != 3 or not self._nh3_plus(n, i_n):
          if start and len(hs) == 3:
            self._chain_start_why.setdefault(start_key,
              'its dictionary does not make it NH3+')
          # an amino-acid N with fewer H that the propeller did not judge
          if (contacts and len(hs) < 3 and n.name.strip() == 'N' and
              start_key not in self._chain_start_unchanged and
              start_key not in self._chain_start_sites and
              residue_is_amino_acid(n.parent().resname,
                                    self.query_mon_lib_srv)):
            how = ('the metal only through a metal-coordination restraint'
              if all(c.evidence != 'geometric' for c in contacts) else
              'not judged at the chain start')
            self._start_message('%s: metal-bound chain start, unchanged: %s '
              '(%s)' % (_residue_label(n), how, contact))
          continue
        order = self._h_order(n)
        sup = sorted([h for h in hs if supplied(h)], key=order)
        new = sorted([h for h in hs if not supplied(h)], key=order)
        if len(sup) == 3:
          self.metal_amine_supplied.append(('%s (%s)' % (label,
            ', '.join(_h_name(h) for h in sup)), contact))
          if start:
            start_line('unchanged: three supplied H kept (%s)' % ', '.join(
              h.name.strip() for h in sup), alt)
          continue
        if mixed:
          # one H shared by the conformers: no H removed or placed
          self.metal_amine_unresolved.append('%s: H in blank and alternate '
            'conformers: completed and re-idealized as with the option off'
            % label)
          if start:
            start_line('NH3 kept: H in blank and alternate conformers', alt)
          continue
        if len(sup) == 2:
          # kept as supplied, never completed to NH3; not placed or checked
          remove.extend(h.i_seq for h in new)
          self._protected_h.update(key(h) for h in sup)
          self._metal_amine_listed_n.add(key(n))
          self.metal_amine_supplied_nh2.append(('%s (%s)' % (label,
            ', '.join(_h_name(h) for h in sup)), contact))
          if start:
            start_line('unchanged: supplied NH2 kept (%s)' % ', '.join(
              h.name.strip() for h in sup), alt)
          continue
        verdicts = set(s.verdict for s in group)
        if verdicts == set(['not counted']):
          if start:
            start_line('NH3 kept: no metal counted (%s)' % '; '.join(
              s.reason for s in group[:1]), alt)
          continue
        reason, message, placed = None, None, None
        if verdicts != set([sites.covered]):
          s = [s for s in group if s.verdict != sites.covered][0]
          # the message names the H: listed as it is
          message = sites.unresolved_message(s)
        elif len(contacts) != 1:
          reason = 'no unique metal position (%s)' % contact
        elif sites.amine[group[0].i_h].i_c is None:
          reason = 'alternate positions of its heavy neighbour; no unique frame'
        else:
          i_c = sites.amine[group[0].i_h].i_c
          # a supplied H first: it stays where it is
          kept = sup + new[1:]
          targets = group_args(
            d = [bond_ideal.get(tuple(sorted((i_n, h.i_seq)))) for h in kept],
            cnh = [angle_ideal.get((min(i_c, h.i_seq), i_n, max(i_c, h.i_seq)))
                   for h in kept],
            hnh = angle_ideal.get((min(kept[0].i_seq, kept[1].i_seq), i_n,
                                   max(kept[0].i_seq, kept[1].i_seq)), 109.47))
          if None in targets.d + targets.cnh:
            reason = 'no ideal N-H or C-N-H for the H'
          else:
            placed, reason = place_metal_nh2(matrix.col(n.xyz),
              matrix.col(atoms[i_c].xyz), matrix.col(contacts[0].image),
              targets, fixed = matrix.col(sup[0].xyz) if sup else None)
        if placed is None:
          if start:
            start_line('NH3 kept: %s' % (reason or message), alt)
          text = message or '%s: %s' % (label, reason)
          if sup:
            text += ('; %s retained and re-idealized (completed as with the '
              'option off)' % sup[0].name.strip())
          self.metal_amine_unresolved.append(text)
          continue
        drop = new[:1]
        remove.extend(h.i_seq for h in drop)
        for h in drop:
          self._not_placed(h, 'metal_amine', n, contact)
        for h, xyz in zip(kept, placed):
          if not supplied(h): install[h.i_seq] = xyz.elems
          self._protected_h.add(key(h))
        self._metal_amine_listed_n.add(key(n))
        if start: start_line('placed as NH2', alt)
        text = '%s: %s not placed' % (label, ', '.join(h.name.strip()
          for h in drop))
        if sup:
          text += '; %s kept as supplied, %s placed' % (sup[0].name.strip(),
            kept[1].name.strip())
        self.metal_amine_converted.append(group_args(label = label,
          contact = contact, text = text, n = key(n),
          kept = [key(h) for h in kept], xyz = [x.elems for x in placed]))
    if install:
      sites_cart = self.model.get_sites_cart()
      for i, xyz in install.items():
        sites_cart[i] = xyz
      self.model.set_sites_cart(sites_cart)
    if remove:
      sel = flex.bool(atoms.size(), True).set_selected(
        flex.size_t(sorted(remove)), False)
      self.model = self.model.select(sel)

  def orient_metal_bound_neutral_nh2(self):
    """
    A neutral NH2 that its dictionary puts in riding H's pyramidal scope
    (neutral_metal_nh2(): an sp3 C, acyclic N or O as the one heavy
    neighbour X) and whose N binds a metal of AMINE_METAL_ELEMENTS
    (metal_amine_sites(): window, symmetry images, conformer and occupancy
    rules as for NH3+) keeps both H, oriented with the lone pair at the
    metal. Per complete conformer with both H:
      - one counted metal position, a unique X:
        place_metal_nh2() builds and checks the NH2 with the metal as the
        fourth substituent; the H then take riding H's geometry
        (riding_nh2_sites(): dictionary N-H, X-N-H, H-N-H, the first H at
        its constructed torsion), so that a later riding idealization, which
        keeps the current torsion, leaves them there. One supplied H stays
        and the second is built around it; if that is refused, both are
        turned away from the metal as below (A5's fallback re-idealizes the
        supplied H too). Two supplied H stay (A5's policy).
      - unresolved (several metal positions, coverage below the population,
        construction refused): listed with the reason, and the NH2 turned to
        the largest smallest H...metal distance over the metal positions
        (nh2_away_from_metals()); with the metal on one side the H then lie
        farther from it than any planar pair.
      - alternate positions of X, H split over blank and alternate groups:
        listed, left to riding H.
    A metal of AMINE_METAL_ELEMENTS within NEUTRAL_NH2_NEAR of N but outside the
    window (or not counted there) orients the NH2 the same way, an
    orientation only: radical-SAM SAM/SAH N bind the unique Fe at 2.2-2.6
    A, where the dictionary torsion can put an H on the Fe. With a window
    contact, such metals (compatible conformers, symmetry images, occupancy
    > 0; a window position counted once) are avoided too: a construction
    around the window metal that puts an H nearer one of them than the
    turned-away NH2 is to any metal is refused (unresolved), and the
    turned-away NH2 avoids all of them. The window alone decides
    protonation.
    The H placed or kept are left out of placement's riding H
    (_protected_h). metal_bound_amines_as_nh2=False: nothing changes; the
    sites are listed (metal_amine_neutral_off).
    """
    elements = self.model.get_hierarchy().atoms().extract_element()
    if not any(e.strip().upper() in AMINE_METAL_ELEMENTS for e in elements):
      return
    sites = metal_amine_sites(self.model, self._contact_cs,
      mon_lib_srv = self.query_mon_lib_srv)
    if not sites.h_sites: return
    atoms = self.model.get_hierarchy().atoms()
    parts = residue_parts(self.model.get_hierarchy())
    key = lambda a: self._atom_key(parts, a)
    supplied = lambda a: self.keep_existing_H and key(a) in self._existing_h
    in_window = {}
    for c in sites.contacts:
      in_window.setdefault(c.i_x, []).append(c)
    by_n = {}
    for site in sites.h_sites:
      by_n.setdefault(site.i_x, []).append(site)
    grm = self.model.get_restraints_manager().geometry
    bond_ideal, angle_ideal = {}, {}
    for p in grm.get_all_bond_proxies(
        sites_cart = self.model.get_sites_cart())[0]:
      bond_ideal[tuple(sorted(p.i_seqs))] = p.distance_ideal
    for p in grm.angle_proxies:
      i, j, k = p.i_seqs
      angle_ideal[(min(i, k), j, max(i, k))] = p.angle_ideal
    graphs = {}
    install = {}
    near = self._near_metal_contacts(sorted(by_n), atoms)
    for i_n in sorted(by_n):
      if i_n not in in_window and i_n not in near: continue
      n = atoms[i_n]
      if not neutral_metal_nh2(n, self.query_mon_lib_srv, graphs): continue
      if key(n) in self._metal_amine_listed_n: continue
      label = _atom_label(n)
      for alt, group, mixed in conformer_groups(by_n[i_n],
          lambda s: atoms[s.i_h].parent().altloc):
        hs = sorted([atoms[s.i_h] for s in group], key=self._h_order(n))
        if len(hs) != 2: continue
        verdicts = set(s.verdict for s in group)
        near_only = i_n not in in_window or verdicts == set(['not counted'])
        near_alt = [c for c in near.get(i_n, [])
                    if alt == '' or c.altloc in ('', alt)]
        extra = []
        if near_only:
          # a metal near N, not counted in the window: orientation only
          contacts = near_alt
          if not contacts: continue
          contact = '; '.join(c.text for c in contacts)
          verdicts = set([sites.covered])
        else:
          own = [s for s in group if atoms[s.i_h].parent().altloc == alt
                 ] or group
          contacts = list(own[0].contacts) or in_window[i_n]
          contact = '; '.join(sites.contact_text(c) for c in contacts)
          # the other metals near N (outside the window): no protonation
          # decision, but the H must avoid them too; a window contact is
          # also near, so the same position counts once
          extra = [c for c in near_alt if not any((matrix.col(c.image) -
            matrix.col(w.image)).length() < 0.01 for w in contacts)]
          if extra:
            contact = '; '.join([contact] + [c.text for c in extra])
        where = label if not alt else '%s conformer %s' % (label, alt)
        names = ', '.join(_h_name(h) for h in hs)
        if not self.metal_bound_amines_as_nh2:
          self.metal_amine_neutral_off.append(('%s (%s)' % (where, names),
            contact))
          continue
        sup = [h for h in hs if supplied(h)]
        if len(sup) == 2:
          self._protected_h.update(key(h) for h in hs)
          self.metal_amine_supplied_nh2.append(('%s (%s)' % (where, names),
            contact))
          continue
        i_c = sites.amine[group[0].i_h].i_c
        if mixed or i_c is None:
          self.metal_amine_neutral_unresolved.append(('%s: %s; left to riding '
            'H' % (where, 'H in blank and alternate conformers' if mixed else
            'alternate positions of its heavy neighbour'), contact))
          continue
        r_n, r_c = matrix.col(n.xyz), matrix.col(atoms[i_c].xyz)
        if sup:
          hs = sup + [h for h in hs if h.i_seq != sup[0].i_seq]
        targets = group_args(
          d = [bond_ideal.get(tuple(sorted((i_n, h.i_seq)))) for h in hs],
          cnh = [angle_ideal.get((min(i_c, h.i_seq), i_n, max(i_c, h.i_seq)))
                 for h in hs],
          hnh = angle_ideal.get((min(hs[0].i_seq, hs[1].i_seq), i_n,
                                 max(hs[0].i_seq, hs[1].i_seq))))
        if None in targets.d + targets.cnh + [targets.hnh]:
          self.metal_amine_neutral_unresolved.append(('%s: no ideal N-H, '
            'X-N-H or H-N-H for the H; left to riding H' % where, contact))
          continue
        reason, placed = None, None
        if verdicts != set([sites.covered]):
          s = [s for s in group if s.verdict != sites.covered][0]
          reason = s.reason or 'not covered'
        elif len(contacts) != 1:
          reason = 'no unique metal position'
        else:
          built, reason = place_metal_nh2(r_n, r_c,
            matrix.col(contacts[0].image), targets,
            fixed = matrix.col(sup[0].xyz) if sup else None)
          if built is not None:
            placed = riding_nh2_sites(r_n, r_c, targets, built[0], built[1])
            if placed is None: reason = 'no pyramid meets the angle targets'
          if placed is not None and extra:
            # around one metal, an H no nearer another than the turned-away
            # NH2 is to any of them
            away = nh2_away_from_metals(r_n, r_c, targets,
              [matrix.col(c.image) for c in contacts + extra])[1]
            d = min((h - matrix.col(c.image)).length() for h in placed
                    for c in extra)
            if away is not None and d < away:
              reason = ('built around one metal, an H %.2f A from another '
                '(%.2f A turned away)' % (d, away))
              placed = None
        if placed is not None:
          text = '%s (%s)' % (where, names)
          if sup:
            text += ': %s kept as supplied' % sup[0].name.strip()
          if near_only:
            text += '; metal outside the coordination window'
          self.metal_amine_neutral.append((text, contact))
        else:
          metals = [matrix.col(c.image) for c in contacts + extra]
          # a supplied H included: as A5's fallback re-idealizes it, it is
          # placed with the other (riding H would keep its torsion)
          placed, d = nh2_away_from_metals(r_n, r_c, targets, metals)
          if placed is not None and sup:
            reason += '; supplied %s re-placed' % sup[0].name.strip()
            sup = []
          if placed is None:
            self.metal_amine_neutral_unresolved.append(('%s: %s; left to '
              'riding H' % (where, reason), contact))
            continue
          self.metal_amine_neutral_unresolved.append(('%s: %s; turned away '
            'from the metal positions (closest H...metal %.2f A)' % (where,
            reason, d), contact))
        self._metal_amine_listed_n.add(key(n))
        for h, xyz in zip(hs, placed):
          # sup: the supplied H that stay (none after a re-placement)
          if h.i_seq not in set(x.i_seq for x in sup):
            install[h.i_seq] = xyz.elems
          self._protected_h.add(key(h))
    if install:
      sites_cart = self.model.get_sites_cart()
      for i, xyz in install.items():
        sites_cart[i] = xyz
      self.model.set_sites_cart(sites_cart)

  def _near_metal_contacts(self, i_ns, atoms, cutoff=NEUTRAL_NH2_NEAR):
    '''
    {i_n: [group_args(image, altloc, text)]}: metals of AMINE_METAL_ELEMENTS
    within cutoff of the N i_ns, in the same MODEL, conformers compatible,
    also in symmetry mates of the input symmetry (image: Cartesian).
    '''
    sites = self.model.get_sites_cart()
    # as metal_amine_sites: a metal at occupancy 0 is not there
    metals = [i for i in range(atoms.size())
              if _atom_element(atoms[i]) in AMINE_METAL_ELEMENTS and
              atoms[i].occ > 0]
    if not metals or not i_ns: return {}
    pts = flex.vec3_double([sites[i] for i in i_ns])
    pts.extend(flex.vec3_double([sites[j] for j in metals]))
    cs = self._contact_cs
    uc = None
    if cs is not None and cs.unit_cell() is not None: uc = cs.unit_cell()
    model_id = lambda a: a.parent().parent().parent().parent().id
    result = {}
    for k, j, rt, d in crystal.pairs_within(pts, cutoff, cs,
        i_seqs=range(len(i_ns))):
      if j < len(i_ns): continue
      i_n, i_m = i_ns[k], metals[j - len(i_ns)]
      n, m = atoms[i_n], atoms[i_m]
      if model_id(n) != model_id(m) or not _compatible(n, m): continue
      if rt.is_unit_mx() or uc is None:
        image = sites[i_m]
      else:
        image = uc.orthogonalize(rt * uc.fractionalize(sites[i_m]))
      result.setdefault(i_n, []).append(group_args(image = image,
        altloc = m.parent().altloc, text = '%s - %s %.2f A%s (near)' % (
        _atom_label(n), _atom_label(m), d,
        '' if rt.is_unit_mx() else ' ' + str(rt))))
    return result

  def _restore_free_form_h(self):
    '''
    A56: the extra dictionary H on N of a peptide-like residue
    (_terminal_h()) were kept aside when H were added. Where chain-start
    placement did not handle the N conformer (no NH3 built, no supplied chain
    start kept; a metal-bound chain start can be one conformer only), they
    are added as placement adds any H, to be checked against the bond
    restraints (remove_peptide_bonded_free_form_h()). An H of the blank
    group (a blank N) is skipped if any conformer was handled.
    '''
    handled = self._chain_start_handled
    for p in self._free_form_pending:
      alt = p.ag.altloc
      if (p.rg_key, '') in handled: continue
      if alt and (p.rg_key, alt) in handled: continue
      if not alt and any(k == p.rg_key for k, x in handled): continue
      ag = p.ag
      names = set(a.name.strip().upper() for a in ag.atoms())
      if p.name.upper() in names or _hd_swapped(p.name) in names: continue
      mh = p.name
      if len(mh) < 4: mh = (' ' + mh).ljust(4)
      a = (iotbx.pdb.hierarchy.atom()
        .set_name(new_name=mh)
        .set_element(new_element="H")
        .set_xyz(new_xyz=p.xyz)
        .set_hetero(new_hetero=p.hetero)
        .set_segid(new_segid=p.segid))
      ag.append_atom(a)
      self._free_form_restored.add(_h_identity_key(a))
    self._free_form_pending = []

  def remove_peptide_bonded_free_form_h(self):
    '''
    A56: a restored free-form H (_restore_free_form_h()) is removed where its
    N has a peptide bond: a bond restraint (not proximity) to a C of another
    residue, in a conformer compatible with the H (_compatible(): blank or the
    same altloc); through symmetry only with a non-identity operator, also
    for the residue's own C (a cyclic peptide with one residue per asymmetric
    unit). Elsewhere (SAM, SAH, an isolated DNE) the N keeps its dictionary H.
    Each H removed counts once in not_placed_rules['free_form'] (per model
    and complete conformer, as placement adds H).
    '''
    if not self._free_form_restored: return
    atoms = self.model.get_hierarchy().atoms()
    restored = [a for a in atoms
                if a.element.strip().upper() in ('H', 'D') and
                _h_identity_key(a) in self._free_form_restored]
    if not restored: return
    grm = self.model.get_restraints_manager().geometry
    simple, asu = grm.get_all_bond_proxies(
      sites_cart = self.model.get_sites_cart())
    partners = {}
    for p in simple:
      for i, j in (p.i_seqs, p.i_seqs[::-1]):
        partners.setdefault(i, []).append((j, True))
    if asu.size() > 0:
      asu_mappings = grm.pair_proxies().bond_proxies.asu_mappings()
      for p in asu:
        unit = asu_mappings.get_rt_mx_ji(pair=p).is_unit_mx()
        for i, j in ((p.i_seq, p.j_seq), (p.j_seq, p.i_seq)):
          partners.setdefault(i, []).append((j, unit))
    remove = []
    for h in restored:
      rg = h.parent().parent()
      ns = [a for ag in rg.atom_groups() for a in ag.atoms()
            if a.name.strip() == 'N' and _compatible(a, h)]
      bonded = False
      for n in ns:
        for j, unit in partners.get(n.i_seq, []):
          c = atoms[j]
          if _atom_element(c) != 'C' or not _compatible(c, h): continue
          # the residue's own C: only through a non-identity operator
          if c.parent().parent().memory_id() == rg.memory_id() and unit:
            continue
          bonded = True
          break
        if bonded: break
      if bonded: remove.append(h.i_seq)
    self._free_form_restored = set()
    if not remove: return
    self.not_placed_rules['free_form'] += len(remove)
    sel = flex.bool(atoms.size(), True).set_selected(
      flex.size_t(sorted(remove)), False)
    self.model = self.model.select(sel)

  def _protected_h_selection(self):
    # the H that convert_metal_bound_amines() placed or kept as supplied:
    # riding H leaves them where they are
    sel = flex.bool(self.model.size(), False)
    if not self._protected_h: return sel
    hierarchy = self.model.get_hierarchy()
    parts = residue_parts(hierarchy)
    for a in hierarchy.atoms():
      if self._atom_key(parts, a) in self._protected_h:
        sel[a.i_seq] = True
    return sel

  def setup_riding_h_manager(self):
    """
    Riding H manager, idealized at once (as model.setup_riding_h_manager()).
    The H of convert_metal_bound_amines() are taken out of it before that
    first idealization; all other H keep their parameterization.
    """
    protected = self._protected_h_selection()
    if protected.count(True) == 0:
      self.model.setup_riding_h_manager(use_ideal_dihedral = True)
      return
    self.model.setup_riding_h_manager(use_ideal_dihedral = True,
      idealize = False)
    rhm = self.model.riding_h_manager
    if rhm is None: return
    for i in protected.iselection():
      rhm.h_parameterization[i] = None
    rhm.parameterization_cpp = rhm.get_parameterization_cpp(
      h_parameterization = rhm.h_parameterization)
    self.model.idealize_h_riding()

  def _finish_metal_lists(self):
    # end of run(): the lists name what is left. A chain start with NH3 from
    # the option that the conversion did not judge keeps its NH3
    left = [key for key in sorted(self._chain_start_sites)
            if key not in self._chain_start_judged]
    if left:
      # the H on that N in the final model
      on_n = {}
      for a in self.model.get_hierarchy().atoms():
        if a.name.strip() != 'N': continue
        key = (residue_key(a.parent().parent()), a.parent().altloc)
        if key not in left: continue
        on_n[key] = [h.name.strip() for h in a.parent().parent().atoms()
          if h.element.strip().upper() in ('H', 'D') and _compatible(h, a)
          and h.distance(a) < 1.2]
    for key in left:
      self._start_message('%s: metal-bound chain start, %s kept: not judged '
        'by the conversion (%s)%s' % (self._chain_start_label[key],
        ', '.join(on_n.get(key, [])) or 'no H', self._chain_start_why.get(key,
        'no metal-bound primary-amine H after processing'),
        self._start_setting(self._chain_start_sites[key], False)))
    hierarchy = self.model.get_hierarchy()
    parts = residue_parts(hierarchy)
    index = dict((self._atom_key(parts, a), a.i_seq) for a in hierarchy.atoms())
    # by the identities when the list was made (prochiral naming only swaps
    # names within a group)
    for target, rows in self._metal_nh_reported_src:
      for x_key, label, hs, contacts in rows:
        names = [name for k, name in hs if k in index]
        if names and x_key not in self._metal_amine_listed_n:
          target.append(('%s (%s)' % (label, ', '.join(names)), contacts))
    self._metal_nh_reported_src = []
    # an H that two metal rules judge is listed once, by the first
    listed = set()
    for target, key, entry in self._metal_h_listed_src:
      if key in index and key not in listed:
        target.append(entry)
        listed.add(key)
    self._metal_h_listed_src = []
    self.metal_amine_converted_text = [(s.text, s.contact)
      for s in self.metal_amine_converted]

  def _exclude_H_at_metal_sites(self, site_class, metals, not_placed,
                                unresolved, supplied_kept, reported=None,
                                cause=None):
    # The H that reduce2 built at a covered site of site_class are removed and
    # listed (not_placed: label, contacts); unresolved sites keep the H, with
    # the message; supplied H are kept (supplied_kept); reported: the
    # candidates site_class only reports, listed in _finish_metal_lists();
    # cause: of the not_placed records.
    # An H that two steps judge is listed once, by the first
    # (_finish_metal_lists()); one that a later step removes is not listed.
    elements = self.model.get_hierarchy().atoms().extract_element()
    if not any(e.strip().upper() in metals for e in elements): return
    sites = site_class(self.model, self._contact_cs)
    hierarchy = self.model.get_hierarchy()
    atoms = hierarchy.atoms()
    parts = residue_parts(hierarchy)
    def supplied(a):
      return (self.keep_existing_H and parts[a.parent().memory_id()] +
        (a.parent().altloc, a.name) in self._existing_h)
    sites.prefer_kept(lambda site: supplied(atoms[site.i_h]))
    if reported is not None:
      self._metal_nh_reported_src.append((reported, reported_metal_h_rows(
        sites, lambda a: self._atom_key(parts, a))))
    if not sites.h_sites: return
    listed = self._metal_h_listed_src
    # the H of a protonation state stay, supplied or not
    # (_protonation_metal_conflicts() lists them)
    state_h = self._state_h_iseqs()
    remove = []
    for site in sites.h_sites:
      if site.verdict == 'not counted': continue
      if site.i_h in state_h: continue
      h = atoms[site.i_h]
      label = _atom_label(h)
      contact = '; '.join(sites.contact_text(c) for c in site.contacts)
      key = self._atom_key(parts, h)
      if supplied(h):
        listed.append((supplied_kept, key,
          supplied_metal_h_entry(sites, site)))
      elif site.verdict == sites.covered:
        remove.append(site.i_h)
        not_placed.append((label, contact))
        self._not_placed(h, cause, atoms[site.i_x], contact)
      else:
        listed.append((unresolved, key, sites.unresolved_message(site)))
    if remove:
      sel = flex.bool(atoms.size(), True).set_selected(
        flex.size_t(sorted(remove)), False)
      self.model = self.model.select(sel)

  def find_atoms_not_in_dictionary(self):
    '''
    For the report: see atoms_not_in_dictionary().
    '''
    self.residues_unknown_atoms = atoms_not_in_dictionary(self.model)

  def exclude_H_without_link_angle(self):
    '''
    A link gives an angle only to the H it keeps (NAG-ASN: HD21-ND2-C1) and
    deletes the other (HD22), which exclude_H_on_links removes only after
    riding H. Riding H stops on that mismatch when the linked atom is itself
    the second neighbour of an H (2fd6: NAG C1 still carries O1 and HO1).
    Remove the H without the angle when another H on the same parent has it.
    Only neighbours in another residue: a gap within one dictionary still
    raises.
    '''
    grm = self.model.get_restraints_manager().geometry
    bps, asu = grm.get_all_bond_proxies(
      sites_cart = self.model.get_sites_cart())
    atoms = self.model.get_hierarchy().atoms()
    elements = atoms.extract_element()
    is_h = lambda i: elements[i].strip() in ('H', 'D')
    residue = lambda i: atoms[i].parent().parent().memory_id()
    metal = linking_class().get_origin_id('metal coordination')
    parent, heavy = {}, {}
    for proxy in list(bps) + list(asu):
      # metal coordination takes no H (A4)
      if proxy.origin_id == metal: continue
      if   isinstance(proxy, ext.bond_simple_proxy): i,j = proxy.i_seqs
      elif isinstance(proxy, ext.bond_asu_proxy):    i,j = proxy.i_seq, proxy.j_seq
      else: continue
      if is_h(i) and is_h(j): continue
      if is_h(i):   parent[i] = j
      elif is_h(j): parent[j] = i
      elif residue(i) != residue(j):
        heavy.setdefault(i, set()).add(j)
        heavy.setdefault(j, set()).add(i)
    if not heavy: return
    angle_to = {}
    for ap in grm.get_all_angle_proxies():
      i, j, k = ap.i_seqs
      for h, x in ((i, k), (k, i)):
        if is_h(h) and parent.get(h) == j and not is_h(x):
          angle_to.setdefault(h, set()).add(x)
    hs_on = {}
    for h, p in parent.items():
      if p in heavy: hs_on.setdefault(p, []).append(h)
    altloc = lambda i: atoms[i].parent().altloc.strip()
    remove = set()
    # for the records: the link partner of each H removed
    partner = {}
    for p, hs in hs_on.items():
      if len(hs) < 2: continue
      for b in heavy[p]:
        # one H per altloc, each with its own neighbour (7a5m ALA A 103)
        hs_b = [h for h in hs
                if '' in (altloc(h), altloc(b)) or altloc(h) == altloc(b)]
        kept = [h for h in hs_b if b in angle_to.get(h, ())]
        if kept:
          for h in hs_b:
            if h in kept: continue
            remove.add(h)
            partner[h] = b
    for h in sorted(remove):
      b = atoms[partner[h]]
      self._not_placed(atoms[h], 'link_angle', atoms[parent[h]],
        'link to %s' % _residue_label(b))
    if remove:
      sel = flex.bool(elements.size(), True).set_selected(
        flex.size_t(sorted(remove)), False)
      self.model = self.model.select(sel)

  def place_anchorless_h(self, iseqs, bonds, heavy_neighbors):
    '''
    Place H that riding H cannot parameterize because the molecule has only two
    heavy atoms (PEO, MOH): no third atom anchors the dihedral. Ideal bond and
    angle; H on the lower-i_seq atom at 0/120/240 deg, on the other at 180 deg
    (staggered/trans); They stay non-riding.
    An amine NH2 in riding H's pyramidal scope (neutral_metal_nh2(): NME,
    HOA, HZN) is pyramidal at the dictionary angles: its second H at the
    torsion difference that gives the dictionary H-N-H
    (parameterization.manager.nh2_dphi()) instead of 120 deg; the first H at
    the convention above. The orientation is arbitrary.
    Returns the i_seqs placed.
    '''
    grm = self.model.get_restraints_manager().geometry
    mon_lib_srv = self.model.get_mon_lib_srv()
    atoms = self.model.get_hierarchy().atoms()
    def _dict_heavy_degree(atom):
      return dictionary_heavy_degree(mon_lib_srv, atom)
    by_parent = {}
    for ih in iseqs:
      parents = heavy_neighbors(ih)
      if len(parents) != 1: continue
      i0 = parents[0]
      partners = heavy_neighbors(i0)
      if len(partners) != 1: continue
      i1 = partners[0]
      if heavy_neighbors(i1) != [i0]: continue
      # a truncated residue can also leave two bonded atoms: trust the dictionary
      if _dict_heavy_degree(atoms[i0]) != 1 or _dict_heavy_degree(atoms[i1]) != 1:
        continue
      by_parent.setdefault((i0, i1), []).append(ih)
    if not by_parent: return []
    targets = set(ih for hs in by_parent.values() for ih in hs)
    dist_ideal, angle_ideal = {}, {}
    sites_cart = self.model.get_sites_cart()
    bps, asu = grm.get_all_bond_proxies(sites_cart=sites_cart)
    for p in bps:
      for ih in set(p.i_seqs) & targets:
        dist_ideal[ih] = p.distance_ideal
    for p in grm.angle_proxies:
      if p.i_seqs[0] in targets: angle_ideal[p.i_seqs[0]] = p.angle_ideal
      if p.i_seqs[2] in targets: angle_ideal[p.i_seqs[2]] = p.angle_ideal
    placed = []
    graphs = {}
    from mmtbx.hydrogens import parameterization
    for (i0, i1), hs in by_parent.items():
      r0, r1 = matrix.col(sites_cart[i0]), matrix.col(sites_cart[i1])
      # frame shared by both ends of the fragment
      axis = (r1 - r0) if i0 < i1 else (r0 - r1)
      p = axis.ortho().normalize()
      q = axis.normalize().cross(p)
      u = (r1 - r0).normalize()
      offset = 0 if i0 < i1 else 180
      step = [120.] * len(hs)
      if (len(hs) == 2 and all(ih in angle_ideal for ih in hs) and
          neutral_metal_nh2(atoms[i0], mon_lib_srv, graphs)):
        hnh = [pa.angle_ideal for pa in grm.angle_proxies
               if pa.i_seqs[1] == i0 and set((pa.i_seqs[0], pa.i_seqs[2])) ==
               set(hs)]
        if hnh:
          a1, a2 = [math.radians(angle_ideal[ih]) for ih in sorted(hs)]
          dphi = parameterization.manager.nh2_dphi(a1, a2,
            math.radians(hnh[0]))
          if dphi is not None: step = [math.degrees(dphi)] * 2
      for k, ih in enumerate(sorted(hs)):
        if ih not in dist_ideal or ih not in angle_ideal: continue
        a = math.radians(angle_ideal[ih])
        phi = math.radians(offset + step[k]*k)
        d = u*math.cos(a) + (p*math.cos(phi) + q*math.sin(phi))*math.sin(a)
        sites_cart[ih] = r0 + d*dist_ideal[ih]
        placed.append(ih)
    self.model.set_sites_cart(sites_cart)
    return placed

  # ----------------------------------------------------------------------------

  def place_lone_parent_h(self, iseqs, bonds, heavy_neighbors, ignore=None):
    '''
    Place H whose parent has no heavy neighbour at all, in the model and in
    its dictionary (NH4+, H3O+, H2S): riding H has no frame for them. Ideal
    bond lengths and the H-X-H angle from the restraints, the group oriented
    by mmtbx.hydrogens.lone_parent_h (H-bonds to acceptors, clearance from
    the rest of the model and its symmetry mates). They stay non-riding.
    ignore: flex.bool of atoms left out of the environment (H about to be
    removed). Returns the i_seqs placed.
    '''
    from mmtbx.hydrogens import lone_parent_h
    atoms = self.model.get_hierarchy().atoms()
    mon_lib_srv = self.model.get_mon_lib_srv()
    by_parent = {}
    for ih in iseqs:
      parents = heavy_neighbors(ih)
      if len(parents) != 1: continue
      i0 = parents[0]
      if heavy_neighbors(i0): continue
      if dictionary_heavy_degree(mon_lib_srv, atoms[i0]) != 0: continue
      by_parent.setdefault(i0, []).append(ih)
    if not by_parent: return []
    grm = self.model.get_restraints_manager().geometry
    sites_cart = self.model.get_sites_cart()
    targets = set(ih for hs in by_parent.values() for ih in hs)
    dist_ideal, angle_ideal = {}, {}
    bps, asu = grm.get_all_bond_proxies(sites_cart=sites_cart)
    for p in bps:
      for ih in set(p.i_seqs) & targets:
        dist_ideal[ih] = p.distance_ideal
    for p in grm.angle_proxies:
      i, j, k = p.i_seqs
      if i in targets and k in targets and j in by_parent:
        angle_ideal[j] = p.angle_ideal
    placed = []
    for i0, hs in sorted(by_parent.items()):
      hs = sorted(hs)
      if any(ih not in dist_ideal for ih in hs): continue
      sites = lone_parent_h.place(
        parent_xyz   = sites_cart[i0],
        bond_lengths = [dist_ideal[ih] for ih in hs],
        angle        = angle_ideal.get(i0, lone_parent_h.TETRAHEDRAL),
        environment  = lone_parent_h.environment(self.model, i0, hs,
                                                 ignore=ignore))
      for ih, xyz in zip(hs, sites):
        sites_cart[ih] = xyz
        placed.append(ih)
    self.model.set_sites_cart(sites_cart)
    return placed

  # ----------------------------------------------------------------------------

  def _dictionary_primary_amine(self, n):
    """
    Whether N n is a primary amine by its dictionary, with the rules of
    metal_amine_sites.amine_class() that need no processed model: one heavy
    neighbour, neither N nor that neighbour in a double, triple, aromatic or
    delocalized bond, N in no plane. :return: (bool, reason)
    """
    bonds = heavy_neighbors_in_restraints(n, self.query_mon_lib_srv)
    if bonds is None: return False, 'no dictionary for the residue'
    if len(bonds) != 1:
      return False, 'not a primary amine (%s)' % ', '.join(bonds)
    resname = n.parent().resname.strip()
    if not hasattr(self, '_unsaturated_cache'): self._unsaturated_cache = {}
    unsaturated = _unsaturated_atoms(resname, self.query_mon_lib_srv,
      self._unsaturated_cache)
    for name in (n.name.strip(), bonds[0].strip()):
      if name in unsaturated:
        return False, ('not a primary amine (%s in a multiple or aromatic '
          'bond)' % name)
    try:
      cc = self.query_mon_lib_srv.get_comp_comp_id_direct(resname)
    except Exception:
      cc = None
    if cc is not None:
      for p in getattr(cc, 'plane_list', []):
        if p.atom_id.strip() == n.name.strip():
          return False, 'not a primary amine (N in a plane)'
    return True, ''

  def chain_start_metal_conformers(self, m):
    """
    The chain starts of model m (chain_start_residue_groups()) with a metal
    of AMINE_METAL_ELEMENTS in the window of an N atom, with the contacts of
    metal_h_sites (metal_contact_pairs(), the same symmetry) and the metals
    it counts (an altloc compatible with that N, occupancy > 0).
    :return: [(rg, [(N altloc, N atom, set of the counted metals' altlocs)])],
      the N atoms with counted metals only
    """
    starts = chain_start_residue_groups(m)
    if not starts: return []
    atoms = m.atoms()
    elements = [_atom_element(a) for a in atoms]
    metals = [i for i, e in enumerate(elements) if e in AMINE_METAL_ELEMENTS
              and _covalent_radius(e) is not None]
    if not metals: return []
    position = {}
    for i, a in enumerate(atoms):
      position[(a.parent().parent().memory_id(), a.parent().altloc,
                a.name)] = i
    parents, owner = [], {}
    for rg in starts:
      for ag in rg.atom_groups():
        n = ag.get_atom('N')
        if n is None: continue
        i = position[(rg.memory_id(), ag.altloc, n.name)]
        if _covalent_radius(elements[i]) is None: continue
        parents.append(i)
        owner[i] = rg
    found = {}
    for i_x, i_m, rt in metal_contact_pairs([a.xyz for a in atoms], elements,
        parents, metals, self._contact_cs):
      if atoms[i_m].occ > 0 and _compatible(atoms[i_m], atoms[i_x]):
        found.setdefault(i_x, set()).add(atoms[i_m].parent().altloc)
    result = []
    for rg in starts:
      ns = [(atoms[i].parent().altloc, atoms[i], found[i])
            for i in parents if owner[i] is rg and i in found]
      if ns: result.append((rg, ns))
    return result

  def _start_label(self, n, rg, alt=None):
    # "N GLY A 288", with " conformer B" where the N has conformers
    label = 'N %s %s %s' % (n.parent().resname.strip() if n is not None
      else rg.atom_groups()[0].resname.strip(), rg.parent().id.strip(),
      rg.resseq.strip() + rg.icode.strip())
    if alt: label += ' conformer %s' % alt
    return label

  def _start_setting(self, start, placed):
    # what n_terminal_charge alone places, where it is not NH3
    if start in (None, 'NH3'): return ''
    return ' (n_terminal_charge=%s would place %s%s)' % (self.n_terminal_charge,
      start, ', wrong for a terminus and for a chain break' if placed else '')

  def _chain_start_terminus(self, rg, next_rg):
    '''
    A57: whether the propeller builds NH3 at chain start rg. Standard amino
    acids: always, as before. Any other residue: only with an outgoing peptide
    bond in every complete conformer (outgoing_peptide_bond()), and never where
    the dictionary does not bond N to CA (beta-amino acids: the propeller is
    CA-based) or bonds them by a double bond (an imine N: HHI, 4VI;
    terminal_nh3.n_ca_single()). Otherwise the residue keeps its dictionary
    placement and is listed. Used for both propeller paths
    (n_terminal_charge, metal-bound).
    An entry without its leaving atoms (terminal_nh3.n_form()) has no
    dictionary placement to keep: a free amino acid (_free_amino_acid()) is a
    terminus, and an imine N gets its one H (_imine_h()) where an amine gets
    NH3.
    '''
    n = None
    for ag in rg.atom_groups():
      n = ag.get_atom('N')
      if n: break
    if n is None: return True # the propeller lists it
    resname = n.parent().resname.strip()
    # an imine N by each conformer's own residue (HHI beside ALA: only the
    # HHI conformer keeps its dictionary placement, _dictionary_nh3())
    # (an imine entry with its H on N; without it: _imine_h())
    imine = [ag for ag in rg.atom_groups() if self._imine(ag) and
      self._n_form(ag) != 'imine']
    all_imine = len(imine) == len(rg.atom_groups())
    def d_unknown(ag):
      # an entry without its H on N that would get HN (new_terminal_forms)
      return (self._entry_n_form(ag) == 'imine' and (
        get_class(name=resname) == 'common_amino_acid' or
        outgoing_peptide_bond(rg, next_rg) == 'bonded' or
        self._free_amino_acid(rg, next_rg, entry=True)))
    def list_imine(ags):
      for ag in ags:
        # by the conformer's own residue name (N may be blank or ALA's)
        label = 'N %s %s %s' % (ag.resname.strip(), rg.parent().id.strip(),
          rg.resseq.strip() + rg.icode.strip())
        if ag.altloc: label += ' conformer %s' % ag.altloc
        if d_unknown(ag):
          self._terminal_d_unknown(label, 'HN')
          continue
        self.chain_start_kept.append('%s: N=CA not a single bond in the '
          'dictionary (imine N): terminal conversion not supported; '
          'dictionary placement retained' % label)
    if get_class(name=resname) == 'common_amino_acid':
      list_imine(imine)
      return True
    bonds = heavy_neighbors_in_restraints(n, self.query_mon_lib_srv)
    if bonds is None: return True # the propeller lists it
    has_ca = 'CA' in [b.strip() for b in bonds]
    if not has_ca: imine, all_imine = [], False
    bond = (outgoing_peptide_bond(rg, next_rg) if has_ca and not all_imine
      else None)
    self._supplied_terminal_names(rg, n, converted=(bond == 'bonded'))
    label = self._start_label(n, rg)
    if not has_ca:
      if any(ag.get_atom('CA') for ag in rg.atom_groups()):
        self.chain_start_kept.append('%s: N bonded to %s, not CA, in the '
          'dictionary: terminal conversion not supported; dictionary '
          'placement retained' % (
          label, ', '.join(b.strip() for b in bonds) or 'no heavy atom'))
      return False
    if all_imine and all(d_unknown(ag) for ag in imine):
      self._terminal_d_unknown(label, 'HN')
    elif all_imine:
      self.chain_start_kept.append('%s: N=CA not a single bond in the '
        'dictionary (imine N): terminal conversion not supported; '
        'dictionary placement retained' % label)
    else:
      list_imine(imine)
    if all_imine: return False
    if bond == 'bonded': return True
    if self._free_amino_acid(rg, next_rg): return True
    if bond == 'mixed':
      why = 'ambiguous, conformers disagree on a peptide bond to the next residue'
    elif bond == 'missing':
      why = 'ambiguous, C or the next residue\'s N missing in a conformer'
    elif bond == 'altloc':
      why = 'ambiguous, altloc letters do not match between this and the ' \
        'next residue'
    elif bond is None and get_class(name=resname) in ('modified_amino_acid',
        'd_amino_acid'):
      why = 'ambiguous, no next residue (a free amino acid, or the next ' \
        'residue is missing)'
    else:
      why = 'no peptide bond to a next residue (standalone)'
    self.chain_start_kept.append('%s: %s; terminal conversion not applied; '
      'dictionary placement retained' % (label, why))
    return False

  def _supplied_terminal_names(self, rg, n, converted):
    '''
    Supplied H1-H3 (D1-D3) on N at a chain start (keep_existing_H), in one
    pass that knows the dictionary and the computed terminal names. A name
    the dictionary gives another parent (SAM/SAH ring H2) is listed, not
    renamed; riding H moves it to that parent's site (on master too): the
    collision is unresolved. At a converted terminus (converted) of a
    terminal_nh3 dictionary, a name the dictionary lacks is listed as
    unknown (0A0 H1-H3; never parented by name), except a computed name
    (TSY, 07O H3), which is the terminus's own.
    '''
    if not (self.keep_existing_H and self._existing_h): return
    mlq = mon_lib_query(residue=n.parent(), mon_lib_srv=self.query_mon_lib_srv,
      raise_sorry=False)[0]
    if mlq is None: return
    parent = {}
    for b in mlq.bond_list:
      parent.setdefault(b.atom_id_1.strip(), b.atom_id_2.strip())
      parent.setdefault(b.atom_id_2.strip(), b.atom_id_1.strip())
    terminus = {}
    def terminal_names(resname):
      # (dictionary N-H, computed names) of a terminal_nh3 dictionary, or None
      if resname not in terminus:
        try:
          mon = self.query_mon_lib_srv.get_comp_comp_id_direct(resname)
        except Exception:
          mon = None
        terminus[resname] = None
        if mon is not None and terminal_nh3.applies(mon):
          terminus[resname] = (terminal_nh3.n_h_names(mon),
            terminal_nh3.extra_h_names(mon) or [])
      return terminus[resname]
    unknown = {}
    for a in rg.atoms():
      name = a.name.strip()
      key = 'H' + name[1:] if name[:1] == 'D' else name
      if not (key in ('H1', 'H2', 'H3') and
          a.element.strip().upper() in ('H', 'D') and
          residue_part(a.parent()) + (a.parent().altloc, a.name)
            in self._existing_h and
          _compatible(a, n) and a.distance(n) < 1.3):
        continue
      resname = a.parent().resname.strip()
      if parent.get(key, 'N') != 'N':
        self.chain_start_kept.append('%s %s %s %s: within bond length of N, '
          'but the %s dictionary bonds %s to %s; not renamed; name collision '
          'unresolved' % (name, resname, rg.parent().id.strip(),
          rg.resseq.strip() + rg.icode.strip(), resname, key, parent[key]))
      elif converted and key not in parent:
        names = terminal_names(resname)
        if names is not None and key not in names[1]:
          unknown.setdefault(resname, []).append(name)
    for resname, names in sorted(unknown.items()):
      on_n = terminal_names(resname)
      self.chain_start_kept.append('%s %s %s %s: on N, not in the %s '
        'dictionary (its terminal N-H: %s); listed as unknown atoms, not '
        'renamed; reduce2 without keep_existing_H rebuilds them' % (
        ', '.join(sorted(set(names))), resname, rg.parent().id.strip(),
        rg.resseq.strip() + rg.icode.strip(), resname,
        ', '.join(on_n[0] + on_n[1])))

  def chain_start_kept_text(self):
    # A57 report; '' if there is nothing to report
    if not self.chain_start_kept: return ''
    lines = ['Chain starts not converted, and supplied H1-H3 whose name the '
      'dictionary gives another parent or lacks']
    for t in self.chain_start_kept:
      if '  ' + t not in lines: lines.append('  ' + t)
    return '\n'.join(lines)

  def _start_message(self, text):
    # one line per site and conformer, not repeated
    if text not in self.metal_amine_chain_starts:
      self.metal_amine_chain_starts.append(text)

  def _supplied_h_on(self, n, rg, parts):
    # supplied H/D (keep_existing_H) bonded to N n, in its conformer
    if not (self.keep_existing_H and self._existing_h): return []
    return [a for a in rg.atoms() if a.element.strip().upper() in ('H', 'D')
            and a.distance(n) < 1.3 and _compatible(a, n) and
            parts[a.parent().memory_id()] + (a.parent().altloc, a.name)
              in self._existing_h]

  def place_metal_bound_chain_starts(self, m, model_atoms, model_sites,
                                     starts, places, parts):
    """
    metal_bound_amines_as_nh2 (A5 C1c): NH3 at the metal-bound chain starts
    that n_terminal_charge leaves alone, for convert_metal_bound_amines().
    starts: chain_start_metal_conformers(); places: memory_ids of the
    residues where the setting builds NH3 (left to it). No sequence records.
    Per N conformer: an N in altlocs is eligible through its own counted
    metals; a blank N needs a metal common to all conformers of the residue.
    Each needs a primary amine by the dictionary (_dictionary_primary_amine())
    and no nonmetal of another residue within 1.75 A.
    Supplied H: the option removes none here. A conformer with supplied H,
    even a single one, gets no NH3; they keep their coordinates and names
    (left out of riding H). For a blank N, supplied H are judged per
    complete conformer: if any conformer has them, the site is unchanged,
    and the conformers without supplied H keep what placement put there, as
    with the option off. Where the setting builds NH3 itself (places), that
    NH3 can replace a supplied amide H, as without the option.
    The NH3 goes into that conformer's atom group. Every N judged gets one
    line.
    """
    cutoff_sq = 1.75**2
    for rg, ns in starts:
      if rg.memory_id() in places: continue
      alts = sorted(set(ag.altloc for ag in rg.atom_groups()) - set(['']))
      split_n = any(alt for alt, n, metal_alts in ns)
      todo = []
      for alt, n, metal_alts in ns:
        label = self._start_label(n, rg, alt if split_n else None)
        key = (residue_key(rg), alt)
        def unchanged(reason):
          self._chain_start_unchanged.add(key)
          self._start_message('%s: metal-bound chain start, unchanged: %s' % (
            label, reason))
        if (not split_n and alts and '' not in metal_alts and
            not set(alts) <= metal_alts):
          unchanged('metal only in conformer %s (no common frame)' %
            ', '.join(sorted(metal_alts)))
          continue
        ok, why = self._dictionary_primary_amine(n)
        if not ok:
          unchanged(why)
          continue
        nb = ((model_sites - n.xyz).dot() < cutoff_sq).iselection()
        if [i for i in nb
            if model_atoms[i].element.strip().upper() in nonmetals
            and model_atoms[i].parent().parent().memory_id() != rg.memory_id()]:
          unchanged('a nonmetal of another residue within 1.75 A')
          continue
        hs = self._supplied_h_on(n, rg, parts)
        if hs:
          rg_key = (m.id, rg.parent().id, rg.resseq, rg.icode)
          # the supplied H stay as they are, and no new H joins them (the
          # dictionary's amide H that placement added)
          self._protected_h.update(parts[h.parent().memory_id()] +
            (h.parent().altloc, h.name) for h in hs)
          # a blank N: per complete conformer (its own H plus the blank
          # ones); a conformer without supplied H keeps what placement put
          # there, as without the option
          with_h, without = {'': hs}, []
          if alt == '' and alts:
            with_h = {}
            for x in alts:
              own = [h for h in hs if h.parent().altloc in ('', x)]
              if own: with_h[x] = own
            without = [x for x in alts if x not in with_h]
          # handled: the conformers whose supplied H stay
          self._chain_start_handled.update((rg_key, alt or x)
            for x in with_h)
          for ag_h in rg.atom_groups():
            if not _compatible(ag_h.atoms()[0], n): continue
            if ag_h.altloc == '' and without: continue
            if ag_h.altloc != '' and alt == '' and ag_h.altloc not in with_h:
              continue
            h = ag_h.get_atom('H')
            if (h is not None and
                parts[ag_h.memory_id()] + (ag_h.altloc, h.name)
                  not in self._existing_h and
                _dictionary_h_on_n(ag_h, self.query_mon_lib_srv)):
              ag_h.remove_atom(h)
          if list(with_h) == ['']:
            unchanged('supplied H kept (%s)' % ', '.join(_h_name(h)
              for h in hs))
          else:
            text = ['supplied H in conformer %s kept (%s)' % (x, ', '.join(
              h.name.strip() for h in with_h[x])) for x in sorted(with_h)]
            if without:
              text.append('conformer %s as n_terminal_charge places it' %
                ', '.join(without))
            unchanged('; '.join(text))
          continue
        # NH3 is built from N, CA and C of one conformer: where it cannot
        # be, nothing is removed and the site is not marked
        # (a blank N: a conformer that completes it is enough)
        built, lacking = _nh3_groups(rg, n)
        if not (built if alt == '' else
            [ag for ag in built if ag.altloc == alt]):
          self._metal_not_built.add(key)
          unchanged('no %s in the model (NH3 needs N, CA and C of one '
            'conformer)' % ([name for x, name in lacking if x == alt] or
            [name for x, name in lacking] or ['C'])[0])
          continue
        todo.append((alt, n, key))
      for alt, n, key in todo:
        rg_key = (m.id, rg.parent().id, rg.resseq, rg.icode)
        if alt == '':
          self._chain_start_handled.add((rg_key, ''))
        self._chain_start_sites[key] = '1 H'
        self._chain_start_label[key] = self._start_label(n, rg,
          alt if split_n else None)
        if alt == '':
          # as the propeller for the whole residue
          for ag_h in rg.atom_groups():
            h = ag_h.get_atom('H')
            if h and _dictionary_h_on_n(ag_h, self.query_mon_lib_srv):
              ag_h.remove_atom(h)
          split_ca = _split_ca_groups(rg, n)
          for ag_ca in split_ca:
            c = ag_ca.get_atom('C')
            if c is None:
              c = ([x.get_atom('C') for x in rg.atom_groups()
                    if x.altloc == '' and x.get_atom('C')] or [None])[0]
            if c is None: continue
            add_n_terminal_hydrogens_to_atom_group(ag_ca,
              n_ca_c=(n, ag_ca.get_atom('CA'), c))
          if not split_ca:
            add_n_terminal_hydrogens_to_residue_group(rg)
        else:
          # only this N conformer's atom group
          ag = n.parent()
          blank = [x for x in rg.atom_groups() if x.altloc == '']
          pick = lambda name: ag.get_atom(name) or ([x.get_atom(name)
            for x in blank if x.get_atom(name)] or [None])[0]
          h = ag.get_atom('H')
          if h and _dictionary_h_on_n(ag, self.query_mon_lib_srv):
            ag.remove_atom(h)
          ca, c = pick('CA'), pick('C')
          if ca is None or c is None: continue
          # only this conformer: the others keep their free-form H
          self._chain_start_handled.add((rg_key, alt))
          add_n_terminal_hydrogens_to_atom_group(ag, n_ca_c=(n, ca, c))

  def _monomer(self, ag):
    # the dictionary of ag's residue, None without one
    try:
      return self.query_mon_lib_srv.get_comp_comp_id_direct(
        ag.resname.strip())
    except Exception:
      return None

  def _n_form(self, ag):
    # the form that placement acts on: _entry_n_form(), None where the new
    # terminal forms are not built (new_terminal_forms)
    if not self.new_terminal_forms: return None
    return self._entry_n_form(ag)

  def _terminal_d_unknown(self, label, form):
    # new_terminal_forms=False: the N that would have got form
    self.chain_start_kept.append('%s: terminal H on N not placed (%s): this '
      'neutron_option writes them as D, which the model reader does not '
      'know for this residue; the dictionary placement stays' % (label, form))

  def _entry_n_form(self, ag):
    # terminal_nh3.n_form() of ag's residue; None for a standard amino acid
    if get_class(name=ag.resname) == 'common_amino_acid': return None
    mon = self._monomer(ag)
    if mon is None: return None
    return terminal_nh3.n_form(mon,
      self.query_mon_lib_srv.mod_mod_id_dict['NH2'])

  def _peptide_residue(self, rg):
    # a standard amino acid, or a peptide by the group of its dictionary
    # (not an ammonium, whose atom is named N too)
    for ag in rg.atom_groups():
      if get_class(name=ag.resname) == 'common_amino_acid': return True
      mon = self._monomer(ag)
      if mon is not None and terminal_nh3.peptide_group(mon): return True
    return False

  def _free_amino_acid(self, rg, next_rg, prev_rg=None, entry=False):
    '''
    A free amino acid, not a chain break: every conformer of rg is a peptide
    entry without its leaving atoms (_n_form()), no peptide residue follows
    it (no next residue group, or a water, a ligand: _peptide_residue())
    and, with prev_rg, no C of prev_rg is within peptide bond distance of
    its N. Its entry has no free form, so it is a terminus under every
    n_terminal_charge but no_charge, whatever its number.
    entry: by the form of the entry (_entry_n_form()), also where the new
    terminal forms are not built.
    '''
    ags = rg.atom_groups()
    form = self._entry_n_form if entry else self._n_form
    if not all(form(ag) for ag in ags): return False
    if next_rg is not None and self._peptide_residue(next_rg): return False
    if prev_rg is not None:
      for ag in ags:
        n = ag.get_atom('N')
        if n is not None and _bonded_previous_c(n, prev_rg): return False
    return True

  def _free_amino_acids(self, m, entry=False):
    # the residue groups of model m that are free amino acids
    result = []
    for chain in m.chains():
      rgl = chain.residue_groups()
      for i, rg in enumerate(rgl):
        if not any(ag.get_atom('N') is not None and
            get_class(name=ag.resname) != 'common_amino_acid'
            for ag in rg.atom_groups()): continue
        if self._free_amino_acid(rg, rgl[i+1] if i+1 < len(rgl) else None,
            rgl[i-1] if i > 0 else None, entry=entry):
          result.append(rg)
    return result

  def _list_unbuilt_free(self, m, model_atoms, model_sites):
    # new_terminal_forms=False: the free amino acids of model m, which stay
    # as the dictionary places them; listed where the form could be built
    forms = {'amine': 'NH3', 'proline': 'HN1 HN2', 'imine': 'HN'}
    for rg in self._free_amino_acids(m, entry=True):
      ags = [ag for ag in rg.atom_groups() if ag.get_atom('N') is not None]
      for ag in ags:
        n, form = ag.get_atom('N'), self._entry_n_form(ag)
        if form == 'secondary':
          self._no_terminal_form.add((m.id, rg.parent().id, rg.resseq,
            rg.icode))
        if (form not in forms or
            _bonded_to_other_residue(n, rg, model_atoms, model_sites) or
            (form == 'amine' and not _nh3_groups(rg, n)[0])): continue
        self._terminal_d_unknown(self._start_label(n, rg,
          ag.altloc if len(ags) > 1 else None), forms[form])

  def _list_free_amino_acids(self, pdb_hierarchy):
    # n_terminal_charge=no_charge: a free amino acid without its leaving
    # atoms keeps the H of its entry (no neutral NH2 that riding H sets up).
    # Not for an N conformer that the metal path made NH2
    # (place_metal_bound_chain_starts())
    for m in pdb_hierarchy.models():
      for rg in self._free_amino_acids(m, entry=True):
        ags = [ag for ag in rg.atom_groups() if ag.get_atom('N') is not None]
        # (nor for one it could not build: that has its own line)
        left = [ag for ag in ags
          if (residue_key(rg), ag.altloc) not in self._chain_start_sites
          and (residue_key(rg), ag.altloc) not in self._metal_not_built]
        for ag in left[:1] if len(left) == len(ags) else left:
          self.chain_start_kept.append('%s: free amino acid, '
            'n_terminal_charge=no_charge: no terminal H added; N has %s' % (
            self._start_label(ag.get_atom('N'), rg,
              ag.altloc if len(left) < len(ags) else None),
            'only the one H of its dictionary' if terminal_nh3.n_h_names(
            self._monomer(ag)) else 'no H in its dictionary'))

  def _add_bogus_h(self, ag, n, names):
    # H named names into ag at the bogus position, unless there as H or D
    xyz = ag.atoms().extract_xyz().mean()
    for name in names:
      if ag.get_atom(name) or ag.get_atom(_hd_swapped(name)): continue
      ag.append_atom(iotbx.pdb.hierarchy.atom()
        .set_name(new_name=(' ' + name).ljust(4) if len(name) < 4 else name)
        .set_element(new_element='H')
        .set_xyz(new_xyz=(xyz[0]+0.5, xyz[1]+0.5, xyz[2]+0.5))
        .set_hetero(new_hetero=n.hetero)
        .set_segid(new_segid=n.segid))

  def _imine_h(self, ag, n):
    # the one H of an imine N whose entry has none: HN, which
    # pdb_interpretation restrains with mod_NH1 (HN-N-CA 120)
    if self._n_form(ag) == 'imine': self._add_bogus_h(ag, n, ['HN'])

  def _proline_nh2(self, rgs, rg_key):
    '''
    A terminus of a proline-like entry without H on N (HYP): HN1 and HN2,
    which pdb_interpretation restrains with mod_NH2, as PRO's H2 and H3
    (those names it gives to PRO only). Into each atom group with N.
    '''
    for ag in rgs.atom_groups():
      n = ag.get_atom('N')
      if n is None or self._n_form(ag) != 'proline': continue
      self._chain_start_handled.add((rg_key, ag.altloc))
      self._add_bogus_h(ag, n, ['HN1', 'HN2'])

  def find_n_without_h(self):
    '''
    An N that ends without H, one not_placed record each; no H is added
    without restraints.
    no_h_in_dictionary: a peptide entry whose N has one heavy neighbour and
    no H (terminal_nh3.amine_without_h(): a dictionary that lacks the H, as
    GeoStd's 30F, 6GL, PHA, YWF from 2026-12-18 to 2026-12-19), in a chain
    or at a chain start that got no NH3.
    no_terminal_form: an amine N with CA and a second carbon that no
    modification fits (n_form() 'secondary': SAR, 2MT), where chain-start
    placement came to it (place_n_terminal_propeller()); not if the bond
    restraints join the N to a C of another residue.
    '''
    lacking = {}
    atoms = self.model.get_hierarchy().atoms()
    with_h = set()
    # N bonded to a C of another residue (an N-methyl residue 1 of a cyclic
    # or acylated peptide: a tertiary amide)
    acylated = set()
    # by the bond restraints: new H are not at their sites yet
    for p in self.model.get_restraints_manager().geometry.pair_proxies(
        ).bond_proxies.simple:
      for i, j in (p.i_seqs, p.i_seqs[::-1]):
        if atoms[j].element.strip().upper() in ('H', 'D'): with_h.add(i)
        elif (atoms[j].element.strip().upper() == 'C' and
            atoms[i].name.strip() == 'N' and
            atoms[i].parent().parent().memory_id() !=
              atoms[j].parent().parent().memory_id() and
            _compatible(atoms[i], atoms[j])):
          acylated.add(i)
    for ag in self.model.get_hierarchy().atom_groups():
      n = ag.get_atom('N')
      if (n is None or n.i_seq in with_h or
          get_class(name=ag.resname) == 'common_amino_acid'):
        continue
      resname = ag.resname.strip()
      if resname not in lacking:
        mon = self._monomer(ag)
        lacking[resname] = (mon is not None and
          terminal_nh3.amine_without_h(mon))
      rg = ag.parent()
      if lacking[resname]:
        self._not_placed(n, 'no_h_in_dictionary', 'N', h_name='H')
      elif n.i_seq not in acylated and (rg.parent().parent().id,
          rg.parent().id, rg.resseq, rg.icode) in self._no_terminal_form:
        self._not_placed(n, 'no_terminal_form', 'N', h_name='H')

  def _imine(self, ag):
    # the dictionary of ag's residue bonds N=CA (terminal_nh3.n_ca_single())
    if get_class(name=ag.resname) == 'common_amino_acid': return False
    try:
      mon = self.query_mon_lib_srv.get_comp_comp_id_direct(ag.resname.strip())
    except Exception:
      return False
    return mon is not None and not terminal_nh3.n_ca_single(mon)

  def _dictionary_nh3(self, rgs, n, rg_key):
    '''
    A terminus whose dictionary does not fit mod_NH3 (terminal_nh3.applies():
    no atom H, or H1-H3 on another atom): its dictionary N-H stay (the
    free-form ones are restored, the conformer is not marked handled) and
    the missing H are added under terminal_nh3.extra_h_names(), which
    pdb_interpretation restrains as an NH3. Decided per atom group that
    carries the N-H (each group with N; a blank N with split CA: each CA
    group, as _split_ca_groups(); N and CA blank: the blank group, also the
    dictionary's N-H, _nh3_into_blank()), by that group's own residue name; the
    other conformers (ALA beside 0A0) get the standard propeller here.
    False if no group applies: the standard path for the whole residue.
    Standard amino acids never apply.
    '''
    ags = rgs.atom_groups()
    def extra_for(ag):
      if self._imine(ag): return 'imine'
      if get_class(name=ag.resname) == 'common_amino_acid': return None
      try:
        mon = self.query_mon_lib_srv.get_comp_comp_id_direct(ag.resname.strip())
      except Exception:
        return None
      if mon is None or not terminal_nh3.applies(mon): return None
      extra = terminal_nh3.extra_h_names(mon)
      if extra is None: return None
      return mon, extra
    blank = [ag for ag in ags if ag.altloc == '']
    with_ca = [ag for ag in ags if ag.get_atom('CA') is not None]
    split_ca = (n.parent().altloc == '' and len(with_ca) > 1 and
      not [ag for ag in with_ca if ag.altloc == ''])
    targets = with_ca if split_ca else [ag for ag in ags
      if ag.get_atom('N') is not None]
    plan = [(ag, extra_for(ag)) for ag in targets]
    # N and CA blank, only the side chain split: the three N-H depend on no
    # split atom and all go into the blank group, as ALA's H1-H3
    blank_n_ca = (not split_ca and n.parent().altloc == '' and
      len(ags) > 1 and [ag for ag in blank if ag.get_atom('CA') is not None])
    if not [x for ag, x in plan if x is not None]: return False
    pick = lambda ag, name: ag.get_atom(name) or ([x.get_atom(name)
      for x in blank if x.get_atom(name)] or [None])[0]
    moved = set()
    for ag, x in plan:
      n_ag = pick(ag, 'N')
      # an imine conformer keeps its dictionary placement (not handled),
      # or gets the one H its entry lacks
      if x == 'imine':
        self._imine_h(ag, n_ag)
        continue
      if x is None:
        # a standard conformer: the propeller for this group only
        h = ag.get_atom('H')
        if h and _dictionary_h_on_n(ag, self.query_mon_lib_srv):
          ag.remove_atom(h)
        ca, c = pick(ag, 'CA'), pick(ag, 'C')
        if ca is None or c is None: continue
        self._chain_start_handled.add((rg_key, ag.altloc))
        add_n_terminal_hydrogens_to_atom_group(ag, n_ca_c=(n_ag, ca, c))
        continue
      mon, extra = x
      names = list(extra)
      into = [ag]
      if blank_n_ca and ag.altloc == '':
        moved_in = self._nh3_into_blank(rgs, ag, rg_key,
          terminal_nh3.n_h_names(mon), extra)
        if moved_in is None:
          # an N-H supplied in a conformer: the three stay per conformer,
          # each set built from that conformer's sites; supplied blank N-H
          # are copied into each conformer
          into = [o for o in ags if o.altloc != '' and
            o.resname == ag.resname]
          self._nh3_blank_into_conformers(ag, into,
            terminal_nh3.n_h_names(mon) + list(extra))
        else:
          names = moved_in + names
      if split_ca:
        # the blank group's N-H (dictionary and computed names, also
        # supplied ones) follow the split CA too
        for name in terminal_nh3.n_h_names(mon) + list(extra):
          if [b for b in blank if b.get_atom(name) is not None]:
            if name not in names: names.append(name)
            moved.add(name)
      for dest in into:
        xyz = dest.atoms().extract_xyz().mean()
        for name in names:
          if dest.get_atom(name) or dest.get_atom(_hd_swapped(name)):
            continue
          a = (iotbx.pdb.hierarchy.atom()
            .set_name(new_name=(' ' + name).ljust(4) if len(name) < 4
              else name)
            .set_element(new_element='H')
            .set_xyz(new_xyz=(xyz[0]+0.5, xyz[1]+0.5, xyz[2]+0.5))
            .set_hetero(new_hetero=n_ag.hetero)
            .set_segid(new_segid=n_ag.segid))
          dest.append_atom(a)
    for b in blank:
      for name in moved:
        if b.get_atom(name) is not None: b.remove_atom(b.get_atom(name))
    return True

  def _nh3_blank_into_conformers(self, blank, into, names):
    '''
    N and CA blank, one of the three N-H sites supplied in a conformer: the
    N-H at those sites in the blank group (supplied blank HN2, as H or D)
    go into each conformer of into that lacks the site, coordinates kept,
    each copy at its conformer's occupancy (as hd_exchange's conformer
    copies); a supplied one stays supplied in each copy. Nothing of the
    three stays in the blank group, so each conformer's missing sites are
    built from its own.
    '''
    def site(ag, name):
      return [a for a in ag.atoms() if a.name.strip().upper() in
        (name.upper(), _hd_swapped(name))]
    for name in names:
      for a in site(blank, name):
        key = residue_part(blank) + (blank.altloc, a.name)
        supplied = self.keep_existing_H and key in self._existing_h
        for dest in into:
          if site(dest, name): continue
          c = a.detached_copy()
          occ = _conformer_occupancy(dest)
          if isinstance(occ, float): c.set_occ(occ)
          dest.append_atom(c)
          if supplied:
            k = residue_part(dest) + (dest.altloc, c.name)
            self._existing_h.add(k)
            self._existing_h_xyz[k] = c.xyz
        blank.remove_atom(a)

  def _nh3_into_blank(self, rgs, blank, rg_key, names, extra=()):
    '''
    The dictionary N-H names that _dictionary_nh3() adds to the blank group
    (N and CA blank): placement put them into each conformer (the free-form
    ones kept aside), where their angles at N follow no split atom. Those
    placed H are removed from the conformers and the kept-aside ones
    dropped. None if one of the three sites (names, or the computed extra)
    is supplied in a conformer (keep_existing_H), as H or D: then nothing
    moves, and the three stay per conformer.
    '''
    existing = self._existing_h if self.keep_existing_H else set()
    def supplied(a):
      return residue_part(a.parent()) + (a.parent().altloc, a.name) in existing
    def site(ag, name):
      # the H or D of that site (HN1 or DN1)
      return [a for a in ag.atoms() if a.name.strip().upper() in
        (name.upper(), _hd_swapped(name))]
    others = [ag for ag in rgs.atom_groups() if ag.altloc != '']
    if [a for ag in others for name in list(names) + list(extra)
        for a in site(ag, name) if supplied(a)]:
      return None
    result = []
    for name in names:
      if site(blank, name): continue
      for a in [a for ag in others for a in site(ag, name)]:
        a.parent().remove_atom(a)
      result.append(name)
    self._free_form_pending = [p for p in self._free_form_pending
      if not (p.rg_key == rg_key and p.ag.altloc != '' and p.name in result)]
    return result

  def place_n_terminal_propeller(self, pdb_hierarchy):
    '''
    Place NH3 at residue #1, at first residue in chain, or at all chain starts
    (first residue in chain and first residue after a chain break)
    Changes hierarchy in place
    metal_bound_amines_as_nh2 (A5 C1c): a chain start (no preceding C within
    2.0 A) whose N has a metal (chain_start_metal_conformers()) also gets NH3
    where n_terminal_charge places none (place_metal_bound_chain_starts(),
    per N conformer); where the setting builds NH3 it does so as without the
    option. Each such N is listed.
    '''
    # an N bonded to another residue is no terminus (cyclic peptide: 1evd ACB 1
    # N - MDH 5 C)
    parts = None
    if self.metal_bound_amines_as_nh2:
      parts = residue_parts(pdb_hierarchy)
    for m in pdb_hierarchy.models():
      model_atoms = m.atoms()
      model_sites = model_atoms.extract_xyz()
      if self.n_terminal_charge == 'all_chain_starts':
        rgs_list = chain_start_residue_groups(m)
      elif self.n_terminal_charge == 'no_charge':
        rgs_list = []
      else:
        rgs_list = [chain.residue_groups()[0] for chain in m.chains()]
      next_rg = {}
      for chain in m.chains():
        rgl = chain.residue_groups()
        for i, rg in enumerate(rgl):
          next_rg[rg.memory_id()] = rgl[i+1] if i+1 < len(rgl) else None
      judged = {}
      def eligible(rg):
        # one judgement (and report line) per residue, for both paths
        if rg.memory_id() not in judged:
          judged[rg.memory_id()] = self._chain_start_terminus(rg,
            next_rg[rg.memory_id()])
        return judged[rg.memory_id()]
      # free amino acids without their leaving atoms: termini wherever they
      # are in the chain and whatever their number
      free = set()
      if self.n_terminal_charge != 'no_charge':
        listed = set(rg.memory_id() for rg in rgs_list)
        for rg in self._free_amino_acids(m):
          free.add(rg.memory_id())
          if rg.memory_id() not in listed: rgs_list.append(rg)
        if not self.new_terminal_forms:
          self._list_unbuilt_free(m, model_atoms, model_sites)
      def not_one(rg):
        return (self.n_terminal_charge == 'residue_one' and
          rg.resseq_as_int() != 1 and rg.memory_id() not in free)
      rgs_list = [rg for rg in rgs_list if not_one(rg) or eligible(rg)]
      metal_starts = set()
      if self.metal_bound_amines_as_nh2:
        # the metal-selected starts pass the same check, under every setting
        starts = [(rg, ns) for rg, ns in self.chain_start_metal_conformers(m)
                  if eligible(rg)]
        metal_starts = set(rg.memory_id() for rg, ns in starts)
        places = set(rg.memory_id() for rg in rgs_list if not not_one(rg))
        self.place_metal_bound_chain_starts(m, model_atoms, model_sites,
          starts, places, parts)
      def unchanged(n, rg, reason):
        # a metal-bound chain start that the setting builds NH3 at
        if rg.memory_id() not in metal_starts: return
        key = (residue_key(rg), n.parent().altloc if n else '')
        self._chain_start_unchanged.add(key)
        self._start_message('%s: metal-bound chain start, unchanged: %s' % (
          self._start_label(n, rg), reason))
      forced = {}
      candidates = []
      proline_like = set()
      for rgs in rgs_list:
        # by default, place NH3 only at residue with resseq 1
        if not_one(rgs): continue
        # SAC in 5xdq, 5zcp. Never needs propeller. Also AYA
        n = None
        for ag in rgs.atom_groups():
          n = ag.get_atom('N') # assumes atom name "N"
          if n: break
        if not n:
          unchanged(None, rgs, 'no N')
          continue
        bonds = heavy_neighbors_in_restraints(n, self.query_mon_lib_srv)
        if bonds is None:
          unchanged(n, rgs, 'no dictionary for the residue')
          continue
        heavies = 2
        if ag.resname in ['PRO']: # needs a PRO child lookup
          heavies = 3
        elif self._n_form(ag) == 'proline':
          heavies = 3
          proline_like.add(rgs.memory_id())
        elif self._entry_n_form(ag) == 'secondary':
          self._no_terminal_form.add((m.id, rgs.parent().id, rgs.resseq,
            rgs.icode))
        elif (not self.new_terminal_forms and
            self._entry_n_form(ag) == 'proline' and
            not _bonded_to_other_residue(n, rgs, model_atoms, model_sites)):
          self._terminal_d_unknown(self._start_label(n, rgs), 'HN1 HN2')
        if len(bonds) >= heavies:
          unchanged(n, rgs, 'more heavy neighbours in the dictionary (%s)' %
            ', '.join(bonds))
          continue
        if rgs.memory_id() in metal_starts:
          ok, why = self._dictionary_primary_amine(n)
          if ok: forced[rgs.memory_id()] = True
          else: unchanged(n, rgs, why)
        candidates.append((rgs, ag, n))
      if not candidates: continue
      # a nonmetal within 1.75 A of a candidate N, of another residue or a
      # mate of it (a peptide closed across symmetry): the N is bonded. Its own
      # residue, mates too (disorder across an axis), is not a bond, but for
      # a mate of its C: a cyclic peptide with one residue per asymmetric unit
      i_nonmetals = flex.size_t([i for i, a in enumerate(model_atoms)
        if a.element.strip().upper() in nonmetals])
      sites = flex.vec3_double([n.xyz for rgs, ag, n in candidates])
      sites.extend(model_sites.select(i_nonmetals))
      bonded = set()
      for i_n, j, rt, d in crystal.pairs_within(sites, 1.75,
          self._contact_cs, i_seqs=range(len(candidates))):
        if j < len(candidates):
          atom = candidates[j][2]
        else:
          atom = model_atoms[i_nonmetals[j - len(candidates)]]
        rgs = candidates[i_n][0]
        if (atom.parent().parent().memory_id() == rgs.memory_id() and
            (rt.is_unit_mx() or atom.name.strip() != 'C')):
          continue
        # an atom of another conformer is no bond partner (1zzk: O of water
        # B 1.56 A from N of MET 10 conformer A)
        if not _compatible(candidates[i_n][2], atom): continue
        bonded.add(i_n)
      for i_n, (rgs, ag, n) in enumerate(candidates):
        if i_n in bonded:
          if rgs.memory_id() in forced:
            unchanged(n, rgs, 'a nonmetal of another residue within 1.75 A')
          continue
        if rgs.memory_id() in forced:
          # also for a dictionary NH3 (_dictionary_nh3())
          key = (residue_key(rgs), n.parent().altloc)
          self._chain_start_sites[key] = 'NH3'
          self._chain_start_label[key] = self._start_label(n, rgs)
        if rgs.memory_id() in proline_like:
          self._proline_nh2(rgs, (m.id, rgs.parent().id, rgs.resseq,
            rgs.icode))
          continue
        if self._dictionary_nh3(rgs, n, (m.id, rgs.parent().id, rgs.resseq,
            rgs.icode)):
          continue
        # where NH3 cannot be built (an incomplete residue), the dictionary
        # placement stays, with supplied H: nothing removed, not handled
        built, lacking = _nh3_groups(rgs, n)
        split_n = len([x for x in rgs.atom_groups() if x.get_atom('N')]) > 1
        for alt, name in lacking:
          self.chain_start_kept.append('%s: terminal H not built: no %s in '
            'the model%s (NH3 needs N, CA and C of one conformer); the H of '
            'the dictionary and supplied H are kept' % (self._start_label(n,
            rgs, alt if split_n else None), name,
            ' for this conformer' if split_n and alt else ''))
        if not built: continue
        rg_key = (m.id, rgs.parent().id, rgs.resseq, rgs.icode)
        if lacking:
          self._chain_start_handled.update((rg_key, x.altloc) for x in built)
        else:
          self._chain_start_handled.add((rg_key, ''))
        built_alts = set(x.altloc for x in built)
        # remove the amide H also for peptide-like residues of class 'other'
        # (UNK, ACB): add_n_terminal_hydrogens keeps an existing H in place of
        # H1, and H, H2, H3 do not match mod_NH3
        if (get_class(name=ag.resname) in
            ['common_amino_acid', 'modified_amino_acid', 'd_amino_acid']
            or (ag.get_atom('CA') and ag.get_atom('C'))):
          for ag_h in rgs.atom_groups():
            if (lacking and '' not in built_alts and ag_h.altloc != '' and
                ag_h.altloc not in built_alts): continue
            h = ag_h.get_atom('H')
            if h and _dictionary_h_on_n(ag_h, self.query_mon_lib_srv):
              ag_h.remove_atom(h)
        # TODO make the function below smart, so it
        # 1) knows when to add H1H2H3 or not
        # 2) renames H to H1 (so no need to remove it beforehand)
        split_ca = _split_ca_groups(rgs, n)
        for ag_ca in split_ca:
          c = ag_ca.get_atom('C')
          if c is None:
            c = ([x.get_atom('C') for x in rgs.atom_groups()
                  if x.altloc == '' and x.get_atom('C')] or [None])[0]
          if c is None: continue
          add_n_terminal_hydrogens_to_atom_group(ag_ca,
            n_ca_c=(n, ag_ca.get_atom('CA'), c))
        if not split_ca:
          rc = add_n_terminal_hydrogens_to_residue_group(rgs) # rc is always empty list?

  # ----------------------------------------------------------------------------

  def add_missing_H_atoms_at_bogus_position(self, exclude_water):
    '''
    Add missing H atoms at bogus positions to a copy of the model's
    pdb_hierarchy and return the copy.
    All H atoms are placed at center of coordinates + (0.5, 0.5, 0.5)
    The translation is necessary because sometimes the center of coordinates
    coincides with the position of a heavy atom.

    In one residue/entity, all newly placed H are superposed, they will be
    moved to their expected position later.

    The H get the names of the dictionary, with one exception
    (_star_as_prime()): a dictionary that names heavy atoms and H with *
    (C1*, H1*: GTP, GDP, GSP, 2GP, CMP, UVC, E of the old monomer library) and
    a residue whose heavy atoms are named with ' and none with *. Its H are
    compared and named with ' for * (H1', H5'1, HO2'). As H1* next to C1' the
    interpretation no longer read ' as *, and GTP, GDP, GSP and 2GP lost the
    restraints of the ribose and its 8 H. The caller's atoms are not renamed.
    Limits:
    - never ' to *: a model with * names against a dictionary with ' names
      is not mended (ATP written with C1*: 4 of 12 H, and clashscore2 stops
      on the atoms without energy type)
    - not when two dictionary atoms would get one name, when the residue
      mixes the spellings, or when a kept H fits neither spelling (the CCD's
      H5', H5''): the names of the dictionary, as before
    - where the names are converted, the H and D of the whole conformer
      count as there: a kept H without altloc is not added again in a
      lettered group of the residue (elsewhere it still is)
    - the names keep the dictionary's suffixes (H5'1, H5'2), not the CCD's
      H5', H5''
    - these old entries have one X-H length for every mode (C-H 1.09 A, also
      at X-ray distances)
    '''
    # TODO temporary fix until v3 names are in mon lib
    alternative_names = [
      ('HA1', 'HA2', 'HA3'),
      ('HB1', 'HB2', 'HB3'),
      ('HG1', 'HG2', 'HG3'),
      ('HD1', 'HD2', 'HD3'),
      ('HE1', 'HE2', 'HE3'),
      ('HG11', 'HG12', 'HG13')
      ]
    # end TODO
    # With keep_existing_H, self.model is still the caller's model: H go into
    # a copy of its hierarchy, auto objects into a new list
    pdb_hierarchy = self.model.get_hierarchy().deep_copy()
    self.restraint_objects = self.model.get_restraint_objects()
    mon_lib_srv = self.mon_lib_srv
    if mon_lib_srv is None:
      mon_lib_srv = mmtbx.monomer_library.server.server()
    self.query_mon_lib_srv = mon_lib_srv
    load_restraint_objects_into_server(self.model, mon_lib_srv)
    #XXX This breaks for 1jxt, residue 2, TYR
    rule = None
    mlq_cache = {}
    for m in pdb_hierarchy.models():
      model_atoms = m.atoms()
      model_sites = model_atoms.extract_xyz()
      split_cells = _split_atoms_by_cell(m)
      if split_cells and rule is None: rule = link_rule()
      if self.na_terminal_h == 'chain_ends':
        na_first, na_last = _na_chain_ends(m, model_atoms, model_sites)
      for chain in m.chains():
        chain_rgs = chain.residue_groups()
        for i_rg, rg in enumerate(chain_rgs):
          n_atom_groups = len(rg.atom_groups())
          ags = rg.atom_groups()
          # blank + one altloc, same resname: one conformer. Missing H are
          # added once, to the blank group; per group, each got the other's H
          single_altloc = (n_atom_groups == 2 and
            sorted(ag.altloc == '' for ag in ags) == [False, True] and
            ags[0].resname == ags[1].resname)
          # unless another residue group shares the position
          # (microheterogeneity as read from a PDB file, 1ejg: Pro 22 blank
          # N + A, Ser 22 B and C): the altloc is one conformer of several
          # and the blank atoms belong to all of them, so the H go into the
          # altloc group (in the blank group Pro's H were in B and C too)
          site_altloc = single_altloc and (
            (i_rg > 0 and chain_rgs[i_rg-1].resid() == rg.resid()) or
            (i_rg+1 < len(chain_rgs) and
             chain_rgs[i_rg+1].resid() == rg.resid()))
          if site_altloc: single_altloc = False
          amide_ag = None
          if n_atom_groups > 2:
            amide_ag = _blank_amide_group(rg,
              chain_rgs[i_rg-1] if i_rg > 0 else None)
          add_amide_h = False
          new_h = []
          for ag in ags:
            # blank + two or more altlocs: blank-parent H go into each altloc
            # (not the amide H if it depends on no split atom, amide_ag)
            if n_atom_groups > 2 and ag.altloc == '':
              continue
            if single_altloc and ag.altloc != '':
              continue
            if site_altloc and ag.altloc == '':
              continue
            #print list(ag.atoms().extract_name())
            if exclude_water:
              if(get_class(name=ag.resname) == "common_water"): continue
            names = list(ag.atoms().extract_name())
            actual = [n.strip().upper() for n in names]
            if single_altloc:
              actual += [a.name.strip().upper()
                         for other in ags if other.altloc != ''
                         for a in other.atoms()]
            if site_altloc:
              actual += [a.name.strip().upper()
                         for other in ags if other.altloc == ''
                         for a in other.atoms()]
            #
            mlq, cif_object = _mon_lib_query_cached(residue=ag, names=names,
              mon_lib_srv=mon_lib_srv, cache=mlq_cache,
              ccd_message_out=self.ccd_message_out)
            if mlq is None:
              if ag.resname not in self.no_H_placed_mlq:
                self.no_H_placed_mlq.append(ag.resname)
              self.residue_keys_no_restraints.add(
                (m.id, chain.id, rg.resseq, rg.icode, ag.resname))
              status = ccd_entry_status(ag.resname)
              cause, what = 'no_dictionary', None
              detail = ('no dictionary in the library, the CCD or the '
                'restraint files')
              if status.has_entry and ag.resname != 'UNL':
                cause = 'ccd_not_usable'
                detail = ccd_not_usable_text(status)
                if status.n_h == 0:
                  what = 'no H in its CCD entry'
                elif status.n_h:
                  what = 'the %d H of its CCD entry' % status.n_h
              if [a for a in ag.atoms()
                  if a.element.strip().upper() in ('H', 'D')]:
                detail += '; its H/D from the input are kept'
              self._not_placed(ag.atoms()[0], cause, h_name='',
                detail=detail, what=what)
              continue

            if cif_object:
              self.restraint_objects = with_auto_restraint_object(
                self.restraint_objects, ag.resname, cif_object,
                self.auto_restraint_names)
              self._auto_restraint_objects.append(cif_object)

            expected_h = []
            free_n_pending = []
            #expected_ha = []
            atom_dict = mlq.atom_dict()
            def _remove_atoms(atom_dict, names):
              remove=[]
              for k,v in atom_dict.items():
                if k in names:
                  remove.append(k)
              if remove:
                for r in remove:
                  del atom_dict[r]
              return atom_dict
            #
            # don't add polymer H atoms. Terminal H atoms added elsewhere
            #
            # test_for_peptide wants C=O; a reduced C-terminus (ASJ, 4dco) has
            # C-O, and its N is in the chain only if bonded to the previous C
            n = ag.get_atom('N')
            if (mlq.test_for_peptide(atom_dict) or
                (get_class(name=ag.resname) == 'modified_amino_acid'
                 and 'CA' in atom_dict and n is not None
                 and _bonded_to_other_residue(n, rg, model_atoms, model_sites))):
              free_n, free_oxt = _terminal_h(mlq, atom_dict)
              # the rule's count: the H whose parent is in the complete
              # conformer (with the blank atoms: a blank N, the rest split).
              # OXT here; N in remove_peptide_bonded_free_form_h()
              complete = set(actual)
              if ag.altloc != '':
                complete.update(a.name.strip().upper() for other in ags
                                if other.altloc == '' for a in other.atoms())
              for b in mlq.bond_list:
                for h, x in ((b.atom_id_1, b.atom_id_2),
                             (b.atom_id_2, b.atom_id_1)):
                  if (x.strip().upper() not in complete or
                      h.strip().upper() in complete or
                      _hd_swapped(h) in complete):
                    continue
                  if h in free_oxt:
                    self.not_placed_rules['free_form'] += 1
                  elif h in free_n:
                    free_n_pending.append(h)
              atom_dict = _remove_atoms(atom_dict, free_n + free_oxt)
            # HO3' used to go here for every RNA/DNA residue, because in a
            # polymer O3' carries the next phosphate. It is placed now and
            # exclude_H_on_esterified_O drops it where the O really is
            # esterified: a free nucleotide (AMP, IMP, U5P) and a 3' end keep
            # their hydroxyl H.
            for k, v in six.iteritems(atom_dict):
              if(v.type_symbol=="H"):
                expected_h.append(k)
              #else:
              #  expected_ha.append(k)
            if (self.na_terminal_h and
                get_class(name=ag.resname) == 'common_rna_dna'):
              names = _na_terminal_h(ag, rg, expected_h, model_atoms,
                                     model_sites)
              if self.na_terminal_h == 'chain_ends':
                ends = {"HO5'": na_first, "HO3'": na_last}
                for h_name in names:
                  if rg.memory_id() in ends[h_name]: continue
                  if h_name.upper() not in actual:
                    self._note_na_gap_end(m, rg, ag, h_name[1:])
                names = [h for h in names if rg.memory_id() in ends[h]]
              expected_h.extend(names)
            #print('expected H', expected_h)
            #
            # TODO start
            # temporary fix until v3 names are in mon lib
            # Not for modified amino acids: their dictionaries follow the CCD
            # names and pdb_interpretation has no v3 mapping for them, so the
            # renamed H got no restraint and was dropped (216 geostd codes,
            # 2hi2 MEA CB, 9eor HT7 CA).
            if (get_class(name=ag.resname) in
                ['common_amino_acid', 'd_amino_acid']):
              for altname in alternative_names:
                if (altname[0] in expected_h and altname[1] in expected_h):
                  if (atom_dict[altname[0]].type_energy == 'HCH2' and
                      atom_dict[altname[1]].type_energy == 'HCH2'):
                    expected_h.append(altname[2])
                    expected_h.remove(altname[0])
                    #print('renamed %s to %s' % (altname[0], altname[2]))
            # TODO end
            # a protonation state set for this residue (all its conformers)
            state = None
            if self.protonation_states:
              state = self.protonation_states.get(protonation_key(rg))
            if state is not None:
              # not "rule": that is the link_rule of _split_h_by_partner()
              state_rule = PROTONATION_STATES[state].get(ag.resname.strip())
              if state_rule is not None:
                expected_h = [h for h in expected_h if h not in state_rule[1]]
                expected_h.extend(h for h in state_rule[0]
                                  if h not in expected_h)
            # dictionary C1*, H1*, model C1': the H as H1' (docstring)
            as_prime = _star_as_prime(atom_dict, ag)
            if as_prime:
              expected_h = [as_prime.get(h, h) for h in expected_h]
              # the H and D of the same conformer are there, also those
              # without altloc for a lettered group; a D (by its element)
              # takes the site of the H of its name
              for g in _conformer_groups(ag):
                for a in g.atoms():
                  if a.element.strip().upper() not in ('H', 'D'): continue
                  actual.extend((a.name.strip().upper(), _hd_swapped(a.name)))
            missing_h = list(set(expected_h).difference(set(actual)))
            if (amide_ag is not None and 'H' in missing_h and
                any(set([b.atom_id_1, b.atom_id_2]) == set(['N', 'H'])
                    for b in mlq.bond_list)):
              missing_h.remove('H')
              add_amide_h = True
            if 0: print(ag.resname, missing_h)
            #new_xyz = ag.atoms().extract_xyz().mean()
            mean = ag.atoms().extract_xyz().mean()
            new_xyz = (mean[0]+0.5, mean[1]+0.5, mean[2]+0.5)

            hetero = ag.atoms()[0].hetero
            segid = ag.atoms()[0].segid
            # restored after chain-start placement (_restore_free_form_h())
            for h in free_n_pending:
              self._free_form_pending.append(group_args(ag = ag, name = h,
                xyz = new_xyz, hetero = hetero, segid = segid,
                rg_key = (m.id, chain.id, rg.resseq, rg.icode)))

            if missing_h:
              self.residue_keys_new_h.add(
                (m.id, chain.id, rg.resseq, rg.icode))
            for mh in missing_h:
              if len(mh) < 4: mh = (' ' + mh).ljust(4)
              a = (iotbx.pdb.hierarchy.atom()
                .set_name(new_name=mh)
                .set_element(new_element="H")
                .set_xyz(new_xyz=new_xyz)
                .set_hetero(new_hetero=hetero)
                .set_segid(new_segid=segid))

              ag.append_atom(a)
              new_h.append(a)
          if add_amide_h:
            new_xyz = tuple(flex.double(amide_ag.atoms().extract_xyz().mean())
              + flex.double([0.5,0.5,0.5]))
            amide_ag.append_atom(iotbx.pdb.hierarchy.atom()
              .set_name(new_name=' H  ')
              .set_element(new_element="H")
              .set_xyz(new_xyz=new_xyz)
              .set_hetero(new_hetero=amide_ag.atoms()[0].hetero)
              .set_segid(new_segid=amide_ag.atoms()[0].segid))
            self.residue_keys_new_h.add((m.id, chain.id, rg.resseq, rg.icode))
          if split_cells and new_h:
            self._split_h_by_partner(rg, chain_rgs[i_rg-1] if i_rg > 0 else None,
              new_h, split_cells, rule, mon_lib_srv)
    return pdb_hierarchy

  def _split_h_by_partner(self, rg, prev_rg, new_h, cells, rule, mon_lib_srv):
    '''
    New H on a blank parent whose covalent partner in another residue is in two
    or more altlocs go into one atom group per letter of the partner (created
    where the residue has none), so riding builds each copy from that conformer:
    a blank H would follow one conformer only. Residue letters that differ from
    the partner's: left as they are, listed (B7/B8).
    '''
    ags = rg.atom_groups()
    if len(set(ag.resname for ag in ags)) != 1: return
    blank = [ag for ag in ags if ag.altloc == '']
    if len(blank) != 1: return
    partners = {}
    for a in blank[0].atoms():
      if a.element.strip().upper() not in nonmetals: continue
      p = _split_partners(a, rg, prev_rg, cells, rule, mon_lib_srv)
      letters = sorted(set(x.parent().altloc for x in p))
      if len(letters) > 1:
        partners[a.name.strip()] = (letters, p[0])
    if not partners: return
    parent_of = _h_parent_names(blank[0], mon_lib_srv)
    own = sorted(ag.altloc for ag in ags if ag.altloc != '' and
      any(a.element.strip().upper() not in ('H', 'D') for a in ag.atoms()))
    for h in new_h:
      name = parent_of.get(h.name.strip())
      if name not in partners: continue
      letters, partner = partners[name]
      if own:
        # once per H, not per copy
        if own != letters and h.parent().altloc == own[0]:
          self.h_letters_differ.append('%s %s %s %s: residue letters %s; %s %s '
            '%s %s letters %s' % (h.name.strip(), blank[0].resname.strip(),
            rg.parent().id, rg.resseq.strip(), ', '.join(own),
            partner.name.strip(), partner.parent().resname.strip(),
            partner.parent().parent().parent().id,
            partner.parent().parent().resseq.strip(), ', '.join(letters)))
          self._not_placed(h, 'letters_differ', name,
            'residue letters %s; partner %s letters %s' % (', '.join(own),
            _residue_label(partner), ', '.join(letters)))
        continue
      if h.parent().altloc != '': continue
      for letter in letters:
        group = [ag for ag in rg.atom_groups() if ag.altloc == letter]
        if group:
          ag = group[0]
        else:
          ag = iotbx.pdb.hierarchy.atom_group(altloc = letter,
            resname = blank[0].resname)
          rg.append_atom_group(ag)
        ag.append_atom(h.detached_copy())
      blank[0].remove_atom(h)

# ------------------------------------------------------------------------------
#
#  def validate_electrons(self):
#    from elbow.quantum import electrons
#    atom_valences = electrons.electron_distribution(
#      self.model.get_hierarchy(), # needs to be altloc free
#      self.model.get_restraints_manager().geometry,
#      verbose=False,
#    )
#    atom_valences.validate(ignore_water=True, raise_if_error=False)
#    self.charged_atoms = atom_valences.get_charged_atoms()

# ------------------------------------------------------------------------------

  def h_on_tertiary_amide_n(self, bonds, atoms, elements):
    """Return {h_iseq: n_iseq} for H/D atoms bonded to an amino-acid backbone N
    that is a tertiary amide. In the H's conformer the N already has three heavy
    neighbours (CA, an N-substituent such as a methyl or the proline-type ring
    carbon, and the peptide C), so it cannot carry an H. Only heavy neighbours
    that share the H's conformer (blank or same altloc) are counted, so a
    backbone split at CA is not mistaken for three substituents. The caller
    passes an already-built {iseq: [neighbor iseqs]} map to avoid re-walking the
    bond proxies.
    """
    result = {}
    for n_iseq, neighbors in bonds.items():
      atom_n = atoms[n_iseq]
      if atom_n.name.strip() != 'N': continue
      if get_class(name=atom_n.parent().resname) not in (
        'common_amino_acid', 'modified_amino_acid', 'd_amino_acid'): continue
      neighbors = set(neighbors)
      for k in neighbors:
        if elements[k] not in ["H", "D"]: continue
        h_altloc = atoms[k].parent().altloc
        n_heavy = sum(1 for m in neighbors if elements[m] not in ["H", "D"]
          and atoms[m].parent().altloc in ('', h_altloc))
        if n_heavy >= 3:
          result[k] = n_iseq
    return result

  def exclude_H_on_links(self, verbose=False):
    """Remove H atoms bound to heavy atoms that form a link

    An exception are HD1 and HE2 of HIS. The mover functionality in reduce will
    take care of those.

    A link counts as one bond, except for the carbon of a carbonyl that has
    condensed with an N of another residue (Schiff base: Lys NZ = C15 of
    retinal, = C4A of PLP): its dictionary =O is absent and the link stands in
    its place, so the link counts 2 for the carbon and the carbon keeps the H
    of the aldehyde. Not for a link to a symmetry mate. The link has to be
    between 1/1.25 and 1.25 times the ideal of its bond proxy: a screen for a
    believable bond, which says nothing on the bond order or the protonation.
    Limits: the N counts the link 1 and keeps one H whatever the state (right
    for a protonated Schiff base, one too many for a deprotonated one, as the
    M state of 1cwq). An amine made by reducing the Schiff base has two H on
    the carbon and gets the one of the dictionary. An H without an altloc
    cannot use a linked N that has one: the H is then not placed and is
    reported. An H with an altloc is checked against the atoms without one
    and those of its conformer.

    TODO: Could restraints manager have a list of links with relevant information?
          Then we don't have to loop through all proxies here.
    """
    from mmtbx.ligands.chemistry import get_valences
    origin_ids = linking_class()
    grm = self.model.get_restraints_manager()
    bond_proxies_simple, asu = grm.geometry.get_all_bond_proxies(
      sites_cart = self.model.get_sites_cart())
    atoms = self.model.get_atoms()
    elements = self.model.get_hierarchy().atoms().extract_element()
    exclusion_iseqs = list()
    exclusion_dict = dict()
    link_partners = dict()
    # Metal coordination is decided elsewhere (A4): thiols and selenols by
    # exclude_H_on_metal_thiolates(), acids by exclude_H_on_metal_acids(),
    # other H on metal-bound atoms stay. It neither marks a link nor counts
    # as a bond here.
    metal = origin_ids['metal coordination']
    metal_partners = dict()
    all_proxies = []
    # A bond of two atoms of the asymmetric unit across a symmetry operation
    # can be listed from both atoms (cyclo(Gly-Gly) on a 2-fold: N with the
    # mate of C, and C with the mate of N by the inverse operation). It is
    # one bond of each atom: the second listing is left out.
    # mate_sites: {i_seq: [(j_seq, site_cart)]}, the mates of other atoms an
    # atom is bonded to (not a metal), for the geometry of the H kept on it.
    mate_sites = dict()
    unit_cell = None
    asu_mappings = None
    if len(asu) > 0:
      asu_mappings = grm.geometry.pair_proxies(
        sites_cart = self.model.get_sites_cart()).bond_proxies.asu_mappings()
      unit_cell = self.model.crystal_symmetry().unit_cell()
    asu_bonds = set()
    for proxy in list(bond_proxies_simple) + list(asu):
      if (isinstance(proxy, ext.bond_asu_proxy) and
          proxy.i_seq != proxy.j_seq):
        rt_mx = asu_mappings.get_rt_mx_ji(pair=proxy)
        if proxy.i_seq < proxy.j_seq:
          key = (proxy.i_seq, proxy.j_seq, str(rt_mx))
        else:
          key = (proxy.j_seq, proxy.i_seq, str(rt_mx.inverse()))
        if key in asu_bonds: continue
        asu_bonds.add(key)
        if not rt_mx.is_unit_mx() and proxy.origin_id != metal:
          for k, l, op in ((proxy.i_seq, proxy.j_seq, rt_mx),
                           (proxy.j_seq, proxy.i_seq, rt_mx.inverse())):
            site = unit_cell.orthogonalize(
              op * unit_cell.fractionalize(atoms[l].xyz))
            # an atom on a special position is its own mate: an ordinary
            # neighbour
            if (matrix.col(site) - matrix.col(atoms[l].xyz)).length() < 0.5:
              continue
            mate_sites.setdefault(k, []).append((l, site))
      if proxy.origin_id == metal:
        if isinstance(proxy, ext.bond_simple_proxy): i, j = proxy.i_seqs
        else:                                        i, j = proxy.i_seq, proxy.j_seq
        metal_partners.setdefault(i, set()).add(j)
        metal_partners.setdefault(j, set()).add(i)
        continue
      all_proxies.append(proxy)
    # Loop through bond proxies to find links (i.e. proxies with origin_id != 0)
    for proxy in all_proxies:
      if(  isinstance(proxy, ext.bond_simple_proxy)): i,j=proxy.i_seqs
      elif(isinstance(proxy, ext.bond_asu_proxy)):    i,j=proxy.i_seq,proxy.j_seq
      else: assert 0 # never goes here
      if proxy.origin_id != 0:
        exclusion_iseqs.extend([i,j])
        exclusion_dict[i] = proxy.origin_id
        exclusion_dict[j] = proxy.origin_id
        if isinstance(proxy, ext.bond_simple_proxy): # asu partner needs rt_mx
          link_partners.setdefault(i, []).append(j)
          link_partners.setdefault(j, []).append(i)
    sel_remove = flex.size_t()

    # Find H atoms bound to linked atoms
    removed_dict = {}
    parent_dict = {}
    bonds = {}
    bond_lengths = {}
    ideal_distance = {}
    # Exception for HIS HD1 and HE2, unless the ring N carries a covalent link:
    # then the mover has no protonation choice left (4us9 HIS 752 NE2 - 3PL C).
    # Metal coordination stays with the optimizer's ion lock-down.
    def _his_exception(i_h, i_parent):
      if atoms[i_h].parent().resname != 'HIS': return False
      if atoms[i_h].name.strip() not in ['HD1','DD1', 'HE2', 'DE2']: return False
      return (i_parent not in exclusion_iseqs or
              exclusion_dict.get(i_parent) == origin_ids['metal coordination'])
    for proxy in all_proxies:
      if(  isinstance(proxy, ext.bond_simple_proxy)): i,j=proxy.i_seqs
      elif(isinstance(proxy, ext.bond_asu_proxy)):    i,j=proxy.i_seq,proxy.j_seq
      else: assert 0 # never goes here
      bonds.setdefault(i,[])
      bonds[i].append(j)
      bonds.setdefault(j,[])
      bonds[j].append(i)
      ideal_distance[frozenset((i, j))] = proxy.distance_ideal
      if _his_exception(i, j): continue
      if _his_exception(j, i): continue
      if(elements[i] in ["H","D"] and j in exclusion_iseqs):
        if i not in sel_remove:
          sel_remove.append(i)
          bond_lengths[i] = proxy.distance_ideal
          removed_dict[i] = exclusion_dict[j]
          parent_dict[i]=j
      if(elements[j] in ["H","D"] and i in exclusion_iseqs):
        if j not in sel_remove:
          sel_remove.append(j)
          bond_lengths[j] = proxy.distance_ideal
          removed_dict[j] = exclusion_dict[i]
          parent_dict[j]=i
    # A peptide-bonded N-substituted (e.g. N-methylated) amino acid is a
    # tertiary amide: its backbone N has three heavy neighbours (CA, the
    # N-substituent, the previous residue's C) and cannot carry a backbone H.
    # The peptide bond is plain covalent geometry (origin_id 0), so it is not
    # flagged as a link above; flag the leftover H here so the valence check
    # below removes it. (Reuses the bonds map already built above.)
    for k, n_iseq in self.h_on_tertiary_amide_n(bonds, atoms, elements).items():
      if k not in sel_remove:
        sel_remove.append(k)
        removed_dict[k] = 'a tertiary amide'
        parent_dict[k] = n_iseq
    # remove H atoms NOT to remove - double negative!
    #verbose=True
    if verbose:
      print('removed_dict',removed_dict)
      for i_seq in sel_remove:
        print('remove?',atoms[i_seq].quote())
    remove_from_sel_remove=[]
    # Parent with >= 2 other heavy neighbours: the H on the link partner's site
    # goes first (8oji VPH H4 sits 0.86 A from S1). Terminal parents (NH3,
    # CH3) have conventional names: old order, lowest number survives.
    def _drop_order(i_seq):
      parent = parent_dict[i_seq]
      partners = link_partners.get(parent, [])
      heavy = [n for n in set(bonds.get(parent, []))
               if elements[n].strip() not in ('H', 'D') and n not in partners]
      if not partners or len(heavy) < 2: return float('inf')
      return min(atoms[i_seq].distance(atoms[p]) for p in partners)
    # Count bond orders, not neighbours: an acyl-enzyme ester carbon (CA, =O,
    # link to SER OG) has no room for H (4jxg).
    mon_lib_srv = self.model.get_mon_lib_srv()
    order_cache = {}
    def _residue(atom):
      rg = atom.parent().parent()
      return (rg.parent().id, rg.resid(), atom.parent().resname.strip())
    # A carbon whose dictionary =O is absent, with one link to an N in its
    # place and its other dictionary neighbours bonded (Schiff base). Among
    # the atoms the H i_h is placed from: no letter or its own.
    def _link_replaces_carbonyl_o(i, j, i_h):
      if elements[i].strip() != 'C' or elements[j].strip() != 'N': return False
      if i in mate_sites: return False
      c = atoms[i]
      alts = ('', _altloc(i_h))
      here = [k for k in set(bonds[i]) if _altloc(k) in alts
              and elements[k].strip() not in ('H', 'D')]
      if [k for k in here if _residue(atoms[k]) != _residue(c)] != [j]:
        return False
      # a screen for a believable bond: within 1.25 x the ideal of the proxy
      # as for a peptide bond across letters (Optimizers), and not shorter
      # than the ideal / 1.25 (two superposed chains: 0.75 A in 1cwq without
      # altlocs)
      ideal = ideal_distance[frozenset((i, j))]
      if not ideal / 1.25 <= c.distance(atoms[j]) <= 1.25 * ideal: return False
      expected = heavy_neighbors_in_restraints(c, mon_lib_srv,
        with_elements = True)
      if not expected: return False
      orders = _bond_orders(c.parent().resname.strip(), mon_lib_srv,
                            order_cache)
      bonded = set(atoms[k].name.strip() for k in here if k != j)
      absent = [(name, element) for name, element in expected
                if name.strip() not in bonded]
      if len(absent) != 1 or len(bonded) != len(expected) - 1: return False
      name, element = absent[0]
      if element != 'O': return False
      if orders.get(frozenset((c.name.strip(), name.strip()))) != 2:
        return False
      return not any(a.name.strip() == name.strip()
        and a.parent().altloc in alts for a in c.parent().parent().atoms())
    def _bond_order(i, j, i_h):
      if _residue(atoms[i]) != _residue(atoms[j]):
        return 2 if _link_replaces_carbonyl_o(i, j, i_h) else 1
      orders = _bond_orders(atoms[i].parent().resname.strip(), mon_lib_srv,
                            order_cache)
      order = orders.get(frozenset((atoms[i].name.strip(), atoms[j].name.strip())), 1)
      # A multiple bond the link reaction consumed is single in the model (5p9j
      # CAA=CAD at 1.60 A). 0.1 A is half the single-double gap.
      if (order > 1 and atoms[i].distance(atoms[j]) >
          ideal_distance.get(frozenset((i, j)), 0) + 0.1): return 1
      return order
    def _altloc(i_seq):
      return atoms[i_seq].parent().altloc
    # Count one conformer: H copies in A and B are not simultaneous bonds of a
    # shared parent. A blank-altloc H is checked against the fullest conformer.
    def _number_of_bonds(j_seq, i_h):
      nbs = bonds[j_seq]
      alts = [_altloc(i_h)] if _altloc(i_h) else (
        sorted(set(_altloc(n) for n in nbs) - set([''])) or [''])
      return max(sum(_bond_order(j_seq, n, i_h) for n in nbs
                     if _altloc(n) in ('', alt)) for alt in alts)
    missing_neighbor = 'a missing heavy neighbour'
    for i_seq in sorted(reversed(list(sel_remove)), key=_drop_order):
      j_seq=parent_dict[i_seq]
      # need to add the use of atomic charge
      valences=get_valences(elements[j_seq])
      number_of_bonds=_number_of_bonds(j_seq, i_seq)
      if number_of_bonds in valences:
        # remove this H from delection
        remove_from_sel_remove.append(i_seq) # ??
        del removed_dict[i_seq]
      else:
        # too few bonds: a heavy neighbour is missing, not the link's fault
        # (3evj NAG A 2 C1 has no C2)
        if number_of_bonds < min(valences):
          removed_dict[i_seq] = missing_neighbor
        bonds[j_seq].remove(i_seq)
        bonds[i_seq].remove(j_seq)

    #print(remove_from_sel_remove)
    fsc0=grm.geometry.shell_sym_tables[0].full_simple_connectivity()
    fsc1=grm.geometry.shell_sym_tables[1].full_simple_connectivity()
    #fsc2=grm.geometry.shell_sym_tables[2].full_simple_connectivity()
    for _i in remove_from_sel_remove:
      parent = fsc0[_i][0]
      first_neighbors = fsc1[_i]
      # same conformer as the H
      fn_filtered = [item for item in first_neighbors if item not in sel_remove
                     and _altloc(item) in ('', _altloc(_i))
                     and item not in metal_partners.get(parent, ())]
      # the sites of the neighbours, with the mates the parent is bonded to
      fn_sites = [matrix.col(atoms[item].xyz) for item in fn_filtered]
      for item, site in mate_sites.get(parent, []):
        if _altloc(item) in ('', _altloc(_i)):
          fn_sites.append(matrix.col(site))
      def _sibling(k):
        return fsc0[k][0] == parent and _altloc(k) == _altloc(_i)
      n_kept = sum(1 for k in remove_from_sel_remove if _sibling(k))
      coordp = matrix.col(atoms[parent].xyz)
      # Two H kept on an sp3 atom with two heavy neighbours: a methyl that
      # became a CH2 via a link (e.g. B0I CB1/CB2 in 6b17, linked to a thioether
      # S). Place both H tetrahedrally, symmetric across the plane of the two
      # heavy neighbours, so the real C-C and C-S(link) directions are respected
      # (not eclipsed). The single-H branches below cannot handle this: they
      # would place both H at the same in-plane bisector site.
      if n_kept == 2 and len(fn_sites) == 2:
        siblings = sorted(k for k in remove_from_sel_remove if _sibling(k))
        u1 = (fn_sites[0] - coordp).normalize()
        u2 = (fn_sites[1] - coordp).normalize()
        anti = -(u1 + u2).normalize()       # bisects H-C-H, points away from neighbours
        perp = (u1.cross(u2)).normalize()    # normal to the heavy-atom plane
        beta = math.radians(54.735)          # half of the tetrahedral angle 109.47
        s = 1.0 if siblings.index(_i) == 0 else -1.0
        d = anti*math.cos(beta) + perp*(s*math.sin(beta))
        atoms[_i].xyz = coordp + d.normalize()*bond_lengths[_i]
        continue
      if n_kept > 1:
        continue  # other multi-H cases: leave the riding-idealized positions
      # --- a single H is kept on `parent` ---
      # A lone H kept on a linked backbone N is a peptide-like secondary amide
      # H, not an N-terminus: rename a leftover propeller name (H1/H2/H3,
      # D1/D2/D3) to the plain 'H'/'D' (e.g. cyclic peptide linked through its
      # N-terminal N, as in 3njw).
      parent_atom = atoms[parent]
      if (parent_atom.name.strip() == 'N' and
          get_class(name=parent_atom.parent().resname) in
            ['common_amino_acid', 'modified_amino_acid', 'd_amino_acid'] and
          atoms[_i].name.strip() in ['H1', 'H2', 'H3', 'D1', 'D2', 'D3']):
        old_name = atoms[_i].name
        atoms[_i].name = ' %s  ' % atoms[_i].element.strip()
        self._log_rename(parent_atom, atoms[_i], old_name)
      # improve geometry of the single kept H
      # TODO make sure all atoms are in same conformer
      # TODO check that neighbor atoms are all non H
      if len(fn_sites) == 3:
        #print('tetrahedral geometry')
        coord1 = fn_sites[0]
        coord2 = fn_sites[1]
        coord3 = fn_sites[2]
        orth = (coord2-coord1).cross(coord3-coord1).normalize()
        vol = orth.dot(coordp-coord1)
        if vol > 0: orth = -orth
        atoms[_i].xyz = coordp - orth*bond_lengths[_i]
      if len(fn_sites) == 2:
        #print('flat geometry')
        coord1 = fn_sites[0]
        coord2 = fn_sites[1]
        half = ((coord1 - coordp).normalize() + (coord2 - coordp).normalize())
        atoms[_i].xyz = coordp-half.normalize()*bond_lengths[_i]

    if remove_from_sel_remove:
      # direct xyz edits above: keep the X-ray structure in step
      self.model.set_sites_cart(self.model.get_sites_cart())
      sel_remove=list(sel_remove)
      for r in remove_from_sel_remove:
        sel_remove.remove(r)
        if verbose: print('keep',atoms[r].quote())
      sel_remove=flex.size_t(sel_remove)
    if self.protonation_states and len(sel_remove) > 0:
      sel_remove = flex.size_t(self._keep_state_h(list(sel_remove),
        self.model.get_hierarchy().atoms(), 'in a link'))
    #
    def _removed_label(v):
      return v if isinstance(v, str) else origin_ids.get_origin_key(v)
    sl_removed = []
    for atom in self.model.get_hierarchy().atoms().select(sel_remove):
      label = atom.id_str().replace('pdb=','').replace('"','')
      parent = atoms[parent_dict[atom.i_seq]]
      if removed_dict[atom.i_seq] == missing_neighbor:
        rg = atom.parent().parent()
        resid = '%s %s %s' % (atom.parent().resname.strip(),
          rg.parent().id.strip(), rg.resseq.strip())
        self.site_labels_missing_neighbor.append(label)
        self._not_placed(atom, 'missing_neighbour', parent)
        if resid not in self.residues_missing_neighbor:
          self.residues_missing_neighbor.append(resid)
        continue
      reason = _removed_label(removed_dict[atom.i_seq])
      sl_removed.append((label, reason))
      if reason == 'a tertiary amide':
        self._not_placed(atom, 'tertiary_amide', parent)
      else:
        self._not_placed(atom, 'link', parent, reason)
    #
    if sel_remove:
      self._select_model(~flex.bool(self.model.size(), sel_remove))
    self.sl_removed = sl_removed
    self.exclusion_iseqs = exclusion_iseqs

  def _select_model(self, selection):
    '''
    self.model = self.model.select(selection) for a processed model. The
    riding H manager is selected with the new model's restraints manager:
    model.select() makes it select the restraints a second time (200 MiB
    on a model of 150,000 atoms). The model selected from is left as it was,
    except inside _run() after it built the model: nobody else has that one
    or a selection of it, and its restraints are released at once (it is in
    reference cycles and would otherwise stay until the next cyclic
    collection).
    '''
    old = self.model
    rhm = old.riding_h_manager
    # off the model for the call only: select() would select it
    old.riding_h_manager = None
    try:
      new = old.select(selection)
    finally:
      old.riding_h_manager = rhm
    if rhm is not None:
      new.riding_h_manager = rhm.select(selection,
        geometry_restraints = new.get_restraints_manager().geometry)
    self.model = new
    if self._built_model:
      old.riding_h_manager = None
      old.restraints_manager = None
      old._processed_pdb_file = None
      if rhm is not None: rhm.geometry_restraints = None

# ------------------------------------------------------------------------------

  def _record_lone_h(self, selection):
    '''
    Record the lone H (no bond in the processed model) that _run() removes.

    The parent is looked up by the H's name, then as H (a D's name with H);
    an H that placement named with ' for the dictionary's * under that name,
    with the parent's name in the same spelling (_with_prime_names()).
    no_restraints if the residue has no bonds at all. If the dictionary
    knows neither name: not_parameterized on N if chain-start placement
    added the H, else unknown_atoms without a parent, also listed in the
    residue's unknown-atoms section when that residue is already listed
    there. If the parent the dictionary names is not in the H's conformer
    (its altloc and blank; any group for a blank H):
    link_leaving if a link applied to the residue deletes that parent
    (_link_leaving_atoms()), else parent_missing. not_parameterized if that
    parent is there but has no bond to the H.

    Parameters
    ----------
    selection : flex.bool
        The lone H of self.model that are removed.
    '''
    if selection.all_eq(False): return
    parents = {}
    leaving = None
    for atom in self.model.get_hierarchy().atoms().select(selection):
      ag = atom.parent()
      rg = ag.parent()
      chain = rg.parent()
      if ag.resname not in parents:
        parents[ag.resname] = _dictionary_h_parents(ag, self.query_mon_lib_srv)
      # the supplied name, then as H (DE21 -> HE21); the record keeps the name
      # (the dictionary once per residue name, the ' names per residue)
      names = _with_prime_names(ag, *parents[ag.resname])
      parent = (names.get(atom.name.strip()) or
        names.get(normalized_name(atom).strip(), ''))
      if ((chain.parent().id, chain.id, rg.resseq, rg.icode) in
          self._no_bond_residues):
        self._not_placed(atom, 'no_restraints', parent,
          'no bonds in the processed model')
        continue
      if not parent:
        # a name the dictionary does not know: an H chain-start placement
        # added on N, or a supplied H
        if _h_identity_key(atom) in self._chain_start_h:
          self._not_placed(atom, 'not_parameterized', 'N',
            'added by chain-start placement, name not in the %s dictionary; '
            'no bond restraint in the processed model' % ag.resname.strip())
        else:
          # listed with the residue's unknown atoms, as the H with a bond
          resid = '%s %s %s' % (ag.resname.strip(), chain.id.strip(),
            rg.resseq.strip())
          if resid in [r for r, names in self.residues_unknown_atoms]:
            self.site_labels_unknown_atoms.append(
              atom.id_str().replace('pdb=', '').replace('"', ''))
          self._not_placed(atom, 'unknown_atoms')
        continue
      altloc = ag.altloc.strip()
      present = parent and [g for g in rg.atom_groups()
        if (not altloc or g.altloc.strip() in ('', altloc))
        and g.get_atom(parent) is not None]
      water = get_class(name=ag.resname) == 'common_water'
      if present:
        self._not_placed(atom, 'not_parameterized', parent,
          'no bond to %s in the processed model' % parent)
        continue
      if leaving is None: leaving = self._link_leaving_atoms()
      links = leaving.get((chain.parent().id, chain.id, rg.resseq, rg.icode,
        parent), [])
      links = [l for l in links if not altloc or l[0] in ('', altloc)]
      if links:
        self._not_placed(atom, 'link_leaving', parent,
          '%s link to %s' % (links[0][1], _residue_label(links[0][2])))
      else:
        self._not_placed(atom, 'parent_missing', parent,
          'water without O' if water else '')

  def _link_leaving_atoms(self):
    '''
    The atoms that the standard links in the processed model delete.

    These are the 'delete' atoms of the link's modifications (mod_id_1,
    mod_id_2; NAG-ASN and the glycosidic links delete O1 and HO1 of the
    sugar linked through C1). A link is known by the origin of its bond,
    'link_<link id>', as automatic linking applies it; bonds of other
    origins (apply_cif_link, Misc. bond) name no link.

    Returns
    -------
    dict
        {(model id, chain id, resseq, icode, atom name): [(altloc of the
        linked atom, link id, the partner atom)]}.
    '''
    lc = linking_class()
    origin_keys = dict((v, k) for k, v in lc.items())
    srv = self.model.get_mon_lib_srv()
    grm = self.model.get_restraints_manager().geometry
    atoms = self.model.get_hierarchy().atoms()
    bps, asu = grm.get_all_bond_proxies(
      sites_cart = self.model.get_sites_cart())
    result = {}
    for proxy in list(bps) + list(asu):
      key = origin_keys.get(proxy.origin_id, '')
      if not key.startswith('link_'): continue
      link = srv.link_link_id_dict.get(key[5:])
      if link is None: continue
      if isinstance(proxy, ext.bond_simple_proxy): i, j = proxy.i_seqs
      else: i, j = proxy.i_seq, proxy.j_seq
      a, b = atoms[i], atoms[j]
      names = (a.name.strip(), b.name.strip())
      comps = None
      for bond in link.bond_list:
        ends = {bond.atom_1_comp_id: bond.atom_id_1.strip(),
                bond.atom_2_comp_id: bond.atom_id_2.strip()}
        if (ends.get(1), ends.get(2)) == names:
          comps = ((a, b, link.chem_link.mod_id_1),
                   (b, a, link.chem_link.mod_id_2))
        elif (ends.get(2), ends.get(1)) == names:
          comps = ((a, b, link.chem_link.mod_id_2),
                   (b, a, link.chem_link.mod_id_1))
        if comps is not None: break
      if comps is None: continue
      for atom, partner, mod_id in comps:
        mod = srv.mod_mod_id_dict.get(mod_id)
        if mod is None: continue
        rg = atom.parent().parent()
        chain = rg.parent()
        for mod_atom in mod.atom_list:
          if mod_atom.function != 'delete': continue
          k = (chain.parent().id, chain.id, rg.resseq, rg.icode,
               mod_atom.atom_id.strip())
          if k not in result: result[k] = []
          result[k].append((atom.parent().altloc.strip(), key[5:], partner))
    return result

  def _not_placed(self, atom, cause, parent='', detail='', h_name=None,
                  what=None):
    # one record (not_placed_record()); parent: an atom or its name
    if not isinstance(parent, str): parent = parent.name.strip()
    self.not_placed.append(not_placed_record(atom, cause, parent, detail,
      h_name, what))

  def _with_model_ids(self):
    return len(self.model.get_hierarchy().models()) > 1

  def not_placed_text(self, water_rule=''):
    '''
    The full list of the H not placed (not_placed), for reduce2's
    description; '' if there is none. water_rule: the option that gives the
    waters H ('' for none named; None: no water line).
    '''
    return not_placed_text(self.not_placed, self.not_placed_rules,
      self._with_model_ids(), water_rule)

  def not_placed_summary(self, see=None, water_rule=''):
    '''
    Counts per cause and the first residues (show()); see: where the full
    list is; water_rule as for not_placed_text().
    '''
    return not_placed_summary(self.not_placed, self.not_placed_rules,
      self._with_model_ids(), see, water_rule=water_rule)

# ------------------------------------------------------------------------------

  def unknown_atoms_text(self, verbose=False):
    '''
    The report of residues_unknown_atoms (show(), reduce2's description).
    '''
    return atoms_not_in_dictionary_text(self.residues_unknown_atoms,
      len(self.site_labels_unknown_atoms), 'H atoms on them were not placed',
      self.site_labels_unknown_atoms if verbose else ())

# ------------------------------------------------------------------------------

  def metal_thiol_text(self):
    '''
    The report of thiols, then selenols, bound to metals (show(), reduce2's
    description); '' if there is none. supplied_h_hint, if set, says how to
    drop the supplied H.
    '''
    texts = (metal_thiol_text(self.site_labels_thiolate,
        self.thiol_h_unresolved, self.thiol_h_supplied_kept,
        self.supplied_h_hint),
      metal_selenol_text(self.site_labels_selenolate,
        self.selenol_h_unresolved, self.selenol_h_supplied_kept,
        self.supplied_h_hint))
    return '\n\n'.join(t for t in texts if t)

# ------------------------------------------------------------------------------

  def metal_acid_text(self):
    '''
    Write the report of acids bound to metals.

    For show() and reduce2's description, as metal_thiol_text().

    Returns
    -------
    str
      The report; '' if there is none.
    '''
    return metal_acid_text(self.site_labels_acid, self.acid_h_unresolved,
      self.acid_h_supplied_kept, self.supplied_h_hint)

# ------------------------------------------------------------------------------

  def metal_phenol_text(self):
    '''
    Write the report of phenols, enols and N-OH bound to metals.

    For show() and reduce2's description, as metal_thiol_text().

    Returns
    -------
    str
      The report; '' if there is none.
    '''
    return metal_phenol_text(self.site_labels_phenolate,
      self.phenol_h_unresolved, self.phenol_h_supplied_kept,
      self.supplied_h_hint)

# ------------------------------------------------------------------------------

  def metal_alkoxide_text(self):
    '''
    Write the report of alcohols bound to Ti, Zr, Hf, V, Mo or W.

    For show() and reduce2's description, as metal_thiol_text().

    Returns
    -------
    str
      The report; '' if there is none.
    '''
    return metal_alkoxide_text(self.site_labels_alkoxide,
      self.alkoxide_h_unresolved, self.alkoxide_h_supplied_kept,
      self.supplied_h_hint)

# ------------------------------------------------------------------------------

  def metal_bridging_text(self):
    '''
    Write the report of O-H bridging two metals.

    For show() and reduce2's description, as metal_thiol_text().

    Returns
    -------
    str
      The report; '' if there is none.
    '''
    return metal_bridging_text(self.site_labels_bridging,
      self.bridging_h_unresolved, self.bridging_h_supplied_kept,
      self.supplied_h_hint)

# ------------------------------------------------------------------------------

  def metal_nh_text(self):
    '''
    The report of N-H at metals (show(), reduce2's description); '' if
    there is none.
    '''
    return metal_nh_text(self.site_labels_metal_nh, self.metal_nh_unresolved,
      self.metal_nh_supplied_kept, self.metal_nh_reported, self.supplied_h_hint)

# ------------------------------------------------------------------------------

  def metal_amine_text(self):
    '''
    The report of metal_bound_amines_as_nh2 (show(), reduce2's description);
    '' if there is none.
    '''
    return metal_amine_text(self.metal_amine_converted_text,
      self.metal_amine_unresolved, self.metal_amine_supplied,
      self.metal_amine_chain_starts, self.metal_amine_supplied_nh2,
      neutral = self.metal_amine_neutral,
      neutral_unresolved = self.metal_amine_neutral_unresolved,
      neutral_off = self.metal_amine_neutral_off)

# ------------------------------------------------------------------------------

  def show(self, log, verbose=False, see=None, water_rule=''):
    '''
    Informative output. The H not placed (not_placed) as counts per cause and
    the first residues, with see (where the full list is, e.g. 'the
    description file'); with verbose=True the full list instead. water_rule:
    see not_placed_text().
    '''
    if log is None: log = sys.stdout
    #
    if (not self.keep_existing_H and self.n_H_initial):
      msg = 'Number of hydrogen atoms trimmed from input model: %s \n'
      print(msg % self.n_H_initial, file=log)
    #
    msg = 'Number of hydrogen atoms added to the input model: %s \n'
    print(msg % self.n_H_final, file=log)
    #
    if self.residues_unknown_atoms:
      print('', file=log)
      print(self.unknown_atoms_text(verbose), file=log)
    #
    for text in (self.metal_thiol_text(), self.metal_acid_text(),
                 self.metal_bridging_text(), self.metal_phenol_text(),
                 self.metal_alkoxide_text(), self.metal_nh_text(),
                 self.metal_amine_text(), self.chain_start_kept_text(),
                 self.nh2_side_fixed_text(),
                 self.na_terminal_h_text(), self.na_terminal_gap_text()):
      if text:
        print('', file=log)
        print(text, file=log)
    # after the sections it points to
    text = (self.not_placed_text(water_rule) if verbose else
            self.not_placed_summary(see, water_rule))
    if text:
      print('', file=log)
      print(text, file=log)

# ------------------------------------------------------------------------------

  def get_model(self):
    return self.model

  def h_origins(self):
    """
    Which H and D of the placed model were in the input, and their parents.

    Returns
    -------
    group_args
      h_origins() of the model; the H of the input are those kept with
      keep_existing_H, under the names placement gave them.
    """
    return h_origins(self.model,
      self._existing_h if self.keep_existing_H else set())

# ------------------------------------------------------------------------------

  def get_counts(self):
    return group_args(
      number_h_final  = self.n_H_final,
      no_H_placed_mlq = self.no_H_placed_mlq,
      residues_no_restraints = self.residues_no_restraints,
      # never filled (disulfides come through sl_removed); kept for callers
      site_labels_disulfides = [],
      site_labels_no_para = self.site_labels_no_para,
      site_labels_tertiary_amide = self.site_labels_tertiary_amide,
      site_labels_missing_neighbor = self.site_labels_missing_neighbor,
      residues_missing_neighbor = self.residues_missing_neighbor,
      residues_unknown_atoms = self.residues_unknown_atoms,
      site_labels_unknown_atoms = self.site_labels_unknown_atoms,
      site_labels_thiolate = self.site_labels_thiolate,
      thiol_h_unresolved = self.thiol_h_unresolved,
      thiol_h_supplied_kept = self.thiol_h_supplied_kept,
      site_labels_acid = self.site_labels_acid,
      acid_h_unresolved = self.acid_h_unresolved,
      acid_h_supplied_kept = self.acid_h_supplied_kept,
      site_labels_phenolate = self.site_labels_phenolate,
      phenol_h_unresolved = self.phenol_h_unresolved,
      phenol_h_supplied_kept = self.phenol_h_supplied_kept,
      site_labels_alkoxide = self.site_labels_alkoxide,
      alkoxide_h_unresolved = self.alkoxide_h_unresolved,
      alkoxide_h_supplied_kept = self.alkoxide_h_supplied_kept,
      site_labels_bridging = self.site_labels_bridging,
      bridging_h_unresolved = self.bridging_h_unresolved,
      bridging_h_supplied_kept = self.bridging_h_supplied_kept,
      site_labels_metal_nh = self.site_labels_metal_nh,
      metal_nh_unresolved = self.metal_nh_unresolved,
      metal_nh_supplied_kept = self.metal_nh_supplied_kept,
      metal_nh_reported = self.metal_nh_reported,
      metal_amine_converted = self.metal_amine_converted_text,
      metal_amine_unresolved = self.metal_amine_unresolved,
      metal_amine_supplied = self.metal_amine_supplied,
      metal_amine_supplied_nh2 = self.metal_amine_supplied_nh2,
      metal_amine_chain_starts = self.metal_amine_chain_starts,
      metal_amine_neutral = self.metal_amine_neutral,
      metal_amine_neutral_unresolved = self.metal_amine_neutral_unresolved,
      metal_amine_neutral_off = self.metal_amine_neutral_off,
      site_labels_riding_refused = self.site_labels_riding_refused,
      not_placed = self.not_placed,
      not_placed_rules = self.not_placed_rules)

# ------------------------------------------------------------------------------

  def get_times(self):
    return group_args(
      time_rebox_model        = self.time_rebox_model,
      time_remove_element_X   = self.time_remove_element_X,
      time_add_missing_H      = self.time_add_missing_H,
      time_terminal_propeller = self.time_terminal_propeller,
      time_make_grm           = self.time_make_grm,
      time_remove_isolated    = self.time_remove_isolated,
      time_riding_manager     = self.time_riding_manager,
      time_remove_H_nopara    = self.time_remove_H_nopara,
      time_reset              = self.time_reset,
      time_idealize           = self.time_idealize,
      time_remove_H_on_links  = self.time_remove_H_on_links)

# ------------------------------------------------------------------------------

  def print_times(self):
    print('Detailed timings:')
    print("Rebox model:", self.time_rebox_model)
    print('Remove element X:', self.time_remove_element_X)
    print("Add missing H at bogus position:", self.time_add_missing_H)
    print('Add N-terminal propeller:', self.time_terminal_propeller)
    print("Get new model obj and grm:", self.time_make_grm )
    print("Remove isolated H:", self.time_remove_isolated)
    print("Setup Riding manager:", self.time_riding_manager)
    print("Remove H that were not parameterized:", self.time_remove_H_nopara)
    print("Reset adp, occ:", self.time_reset)
    print("idealize H positions:", self.time_idealize)
    print("Remove H on links:", self.time_remove_H_on_links)
    print()

# ==============================================================================
