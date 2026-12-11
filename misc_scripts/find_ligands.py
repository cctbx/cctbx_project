"""
Find well-ordered ligands in the entries of a PDB mirror and write each of
them, with the residues around it, as a small model in a P1 box.

An entry needs a model (mirror PDB_MIRROR_MMCIF) and an MTZ file with
2mFo-DFc and mFo-DFc map coefficients (folder PDBMTZ). It is used if its
resolution is D_MIN_MAX or better, it has one model and it is a protein. A
ligand is a residue that is not water, amino or nucleic acid, or several of
them bonded to each other; it is used if it is complete, has 10 or more
atoms, all of supported elements, and fits the maps. Its environment
(residues within ENVIRONMENT_DISTANCE, symmetry mates included) has to
have supported elements only and fit the maps too. With alternative
conformations each conformer of the ligand and its environment is checked
and written on its own. Atoms are written as they are in the entry
(coordinates, occupancies, ADPs); only altloc labels may change.

Usage, in the folder for the results: libtbx.python find_ligands.py [nproc=N]
"""
from __future__ import absolute_import, division, print_function
import os, sys
import traceback
from io import StringIO
from scitbx.array_family import flex
from libtbx import easy_mp
from libtbx import group_args
from libtbx.utils import Sorry, null_out
from cctbx import crystal, maptbx, uctbx
import iotbx.mtz
import iotbx.pdb
import mmtbx.model
import mmtbx.monomer_library.server
from mmtbx.building import split_into_conformers
from pdb_mirror import get_path, get_model_files_dict, get_mtz_dict

SUPPORTED = set(
  ["H","C","N","O","S","SE","B","SI","P","AS","F","CL","BR","I"])
# Residue classes (iotbx.pdb.common_residue_names_get_class) that are not
# ligands
NOT_LIGAND_CLASSES = set([
  "common_water",
  "common_amino_acid",
  "modified_amino_acid",
  "d_amino_acid",
  "common_rna_dna",
  "modified_rna_dna",
  "ccp4_mon_lib_rna_dna"])
# Sigma-scaled map values at the atoms: smallest 2mFo-DFc and largest
# |mFo-DFc| allowed, for the ligand and for its environment
LIGAND_TFOFC_MIN = 0.7
LIGAND_FOFC_MAX  = 2.5
ENV_TFOFC_MIN    = 0.5
ENV_FOFC_MAX     = 3.0
# Largest resolution limit (A) of an entry
D_MIN_MAX = 2.5
# A ligand atom this close (A) to an atom of another residue is bonded to it
BONDED_DISTANCE = 2.2
# Residues with an atom this close (A) to the ligand are its environment
ENVIRONMENT_DISTANCE = 4.0
# Prefix of the log files, one per process
LOG_PREFIX = "find_ligands_"

# Shared by the processes: created in run(), before they are started
mon_lib_srv = None

def unsupported_elements(atoms):
  """Elements of atoms that are not in SUPPORTED."""
  elements = set()
  for e in atoms.extract_element(strip=True):
    elements.add(e.upper())
  return elements - SUPPORTED


def find_candidates(h, crystal_symmetry, code, log):
  """
  Candidate ligands of the hierarchy h. A ligand is one residue that is not
  water, amino or nucleic acid, or several of them bonded to each other (a
  chain of sugars, for example). A candidate is one conformer of a ligand
  (a ligand without alternative conformations has one): at least 10 atoms,
  all of supported elements, and each residue complete. A residue bonded to
  another one is complete also without the atoms it lost making the bonds
  (see lost_in_bonds).

  Returns a list of group_args: index, its number in the log; resname, of
  the first residue; i_seqs, flex.size_t of its atoms (those without an
  altloc label and those with the label of the conformer).
  """
  get_class = iotbx.pdb.common_residue_names_get_class
  atoms = h.atoms()
  # The residues ligands are made of. states: the conformers of a residue,
  # by label; None if one of them has unsupported elements or is not known
  # to the monomer library
  residues = []
  residue_of = {} # i_seq -> index in residues
  for rg in h.residue_groups():
    is_ligand = True
    for resname in rg.unique_resnames():
      if get_class(name=resname) in NOT_LIGAND_CLASSES: is_ligand = False
    if not is_ligand: continue
    states = {}
    for conformer in rg.conformers():
      rs = conformer.residues()
      ma = None
      if len(rs) == 1 and len(unsupported_elements(rs[0].atoms())) == 0:
        ma = rs[0].missing_atoms(mon_lib_srv=mon_lib_srv)
      if ma is None:
        states = None
        break
      states[conformer.altloc.strip()] = group_args(
        resname = rs[0].resname,
        i_seqs  = rs[0].atoms().extract_i_seq(),
        missing = [x for x in ma if x != "OXT"])
    for i_seq in rg.atoms().extract_i_seq(): residue_of[i_seq] = len(residues)
    residues.append(states)
  if len(residues) == 0: return []
  # Bonds of these residues: to each other (they make one ligand) and to
  # anything else. Atoms of different conformers are not bonded
  supported = []
  for e in atoms.extract_element(strip=True):
    supported.append(e.upper() in SUPPORTED)
  ligand_of = list(range(len(residues))) # the first residue of its ligand
  def first(i):
    while ligand_of[i] != i: i = ligand_of[i]
    return i
  # i_seq -> the atoms of other residues it is bonded to: residue, atom
  # name, symmetry operation and altloc label
  bonded = {}
  for i, j, rt_mx, distance in crystal.pairs_within(
      sites_cart       = atoms.extract_xyz(),
      distance_cutoff  = BONDED_DISTANCE,
      crystal_symmetry = crystal_symmetry,
      i_seqs           = sorted(residue_of.keys())):
    if not supported[i] or not supported[j]: continue
    if residue_of.get(j) == residue_of[i]: continue # itself or its mate
    if get_class(name=atoms[j].parent().resname) == "common_water": continue
    label_i = atoms[i].parent().altloc.strip()
    label_j = atoms[j].parent().altloc.strip()
    if label_i != "" and label_j != "" and label_i != label_j: continue
    if i not in bonded: bonded[i] = set()
    bonded[i].add((atoms[j].parent().parent().memory_id(), atoms[j].name,
      str(rt_mx), label_j))
    if j in residue_of and rt_mx.is_unit_mx():
      a, b = first(residue_of[i]), first(residue_of[j])
      ligand_of[max(a, b)] = min(a, b)
  ligands = {}
  for i in range(len(residues)):
    k = first(i)
    if k not in ligands: ligands[k] = []
    ligands[k].append(i)
  # Conformers of the ligands
  result = []
  for k in sorted(ligands.keys()):
    members = [residues[i] for i in ligands[k]]
    if None in members: continue
    labels = set()
    for states in members: labels.update(states.keys())
    if len(labels) > 1: labels.discard("")
    for label in sorted(labels):
      i_seqs   = []
      resnames = []
      lost     = []
      complete = True
      for states in members:
        state = states.get(label)
        if state is None and list(states.keys()) == [""]: state = states[""]
        if state is None: # the residue is not in this conformer
          complete = False
          break
        # atom name -> number of bonds to other residues, in this
        # conformer (copies of an atom in several conformers are one atom)
        n_bonds = {}
        for i_seq in state.i_seqs:
          partners = set()
          for i_rg, name, rt_mx, label_j in bonded.get(i_seq, []):
            if label == "" or label_j == "" or label_j == label:
              partners.add((i_rg, name, rt_mx))
          if len(partners) > 0:
            n_bonds[atoms[i_seq].name.strip().upper()] = len(partners)
        if not lost_in_bonds(state.resname, state.missing, n_bonds):
          complete = False
          break
        i_seqs.extend(state.i_seqs)
        resnames.append(state.resname.strip())
        lost.extend(state.missing)
      if not complete or len(i_seqs) < 10: continue
      note = ""
      if len(lost) > 0: note = "bonded, without " + ",".join(lost)
      print(len(result), code, "-".join(resnames), len(i_seqs), label, note,
        file=log)
      result.append(group_args(
        index   = len(result),
        resname = resnames[0],
        i_seqs  = flex.size_t(sorted(i_seqs))))
  return result

def lost_in_bonds(resname, missing, n_bonds):
  """
  True if the atoms `missing` (names) of the residue resname may all have
  been lost making its bonds to other residues, n_bonds {atom name: number
  of such bonds}. An atom may be lost if, in the monomer library, it is
  bonded to one of the atoms n_bonds and to no other non-hydrogen atom (O1
  of a sugar linked through C1, for example): one atom per bond.
  """
  if len(missing) == 0: return True
  comp = mon_lib_srv.get_comp_comp_id_direct(comp_id=resname.strip().upper())
  if comp is None: return False
  non_h = set()
  for atom in comp.non_hydrogen_atoms():
    non_h.add(atom.atom_id.strip().upper())
  partners = {}
  for bond in comp.bond_list:
    a = bond.atom_id_1.strip().upper()
    b = bond.atom_id_2.strip().upper()
    if a not in non_h or b not in non_h: continue
    for x, y in [(a, b), (b, a)]:
      if x not in partners: partners[x] = []
      partners[x].append(y)
  n_lost = {}
  for name in missing:
    bonded_to = partners.get(name, [])
    if len(bonded_to) != 1 or bonded_to[0] not in n_bonds: return False
    n_lost[bonded_to[0]] = n_lost.get(bonded_to[0], 0) + 1
  for name in n_lost:
    if n_lost[name] > n_bonds[name]: return False
  return True

class conformers(object):
  """
  Which atoms of a hierarchy (H removed) make which conformer.

  A conformer X is the atoms without an altloc label and the atoms labelled
  X. The labels are those of the file, unless made consistent between the
  residues of the polymer with mmtbx.building.split_into_conformers
  (make_consistent): it is used only to tell which atoms belong to which
  conformer. Ligands, ions and waters go with the polymer atoms around them
  that have their label in the file (follower_labels). Atoms are never
  added, moved or changed, except for their labels.
  """

  def __init__(self, model):
    self.model = model
    self.h = model.get_hierarchy()
    atoms = self.h.atoms()
    n = atoms.size()
    # per atom: label in the file, labels of the conformers it belongs to
    # (None: all of them), index of its residue group
    self.file_label = [""]*n
    self.labels     = [None]*n
    self.rg_of      = [0]*n
    # per residue group
    self.rg_i_seqs     = []
    self.rg_is_water   = []
    self.rg_is_polymer = [] # as split_into_conformers sees it
    get_class = iotbx.pdb.common_residue_names_get_class
    for i_rg, rg in enumerate(self.h.residue_groups()):
      self.rg_i_seqs.append(rg.atoms().extract_i_seq())
      is_water = True
      for resname in rg.unique_resnames():
        if get_class(name=resname) != "common_water": is_water = False
      self.rg_is_water.append(is_water)
      self.rg_is_polymer.append(split_into_conformers._is_polymer(rg))
      for ag in rg.atom_groups():
        label = ag.altloc.strip()
        for i_seq in ag.atoms().extract_i_seq():
          self.rg_of[i_seq] = i_rg
          self.file_label[i_seq] = label
          if label != "": self.labels[i_seq] = set([label])
    self.consistent = False
    self.failure    = None
    # polymer atoms that have a label and one state (make_consistent)
    self.single     = [False]*n

  def make_consistent(self):
    """
    Assign the atoms of the polymer to conformers as split_into_conformers
    does it, so that a label means the same conformer in all its residues.
    Returns False if it fails (the reason is in self.failure), True
    otherwise. Done once.
    """
    if self.consistent: return True
    if self.failure is not None: return False
    try:
      split = split_into_conformers.run(model=self.model).hierarchy
    except Exception as e:
      self.failure = type(e).__name__
      lines = str(e).splitlines()
      if len(lines) > 0: self.failure = lines[0]
      return False
    # Atoms of the split model: residue and atom name -> [(site, label)]
    all_labels = set(split_into_conformers.conformer_labels(split))
    table = {}
    for chain in split.chains():
      for rg in chain.residue_groups():
        for ag in rg.atom_groups():
          label = ag.altloc.strip()
          for atom in ag.atoms():
            key = (chain.id, rg.resseq, rg.icode, ag.resname, atom.name)
            if key not in table: table[key] = []
            table[key].append((atom.xyz, label))
    for chain in self.h.chains():
      for rg in chain.residue_groups():
        if not split_into_conformers._is_polymer(rg): continue
        self._assign(chain, rg, table, all_labels)
    self.consistent = True
    return True

  def _assign(self, chain, rg, table, all_labels):
    """
    Conformers of the atoms of the polymer residue rg, from the atoms of the
    split model (table, all_labels: see make_consistent).
    """
    # An atom of the file belongs to the conformers that have an atom of
    # the same name at its position: to all of them if there is one under
    # every label
    found = {} # i_seq -> labels
    at    = {} # atom name and position -> atoms of the file there
    for ag in rg.atom_groups():
      for atom in ag.atoms():
        key = (chain.id, rg.resseq, rg.icode, ag.resname, atom.name)
        labels = set()
        for site, label in table.get(key, []):
          if abs(site[0]-atom.xyz[0]) < 5.e-4 and \
             abs(site[1]-atom.xyz[1]) < 5.e-4 and \
             abs(site[2]-atom.xyz[2]) < 5.e-4:
            labels.add(label)
        if len(labels) == 0: continue
        found[atom.i_seq] = labels
        key = (ag.resname, atom.name) + tuple([round(x, 3) for x in atom.xyz])
        if key not in at: at[key] = []
        at[key].append(atom.i_seq)
    # Atoms alone at their position. state: label in the file -> conformers
    # of these atoms of the residue
    state = {}
    for i_seqs in at.values():
      if len(i_seqs) > 1: continue
      i_seq = i_seqs[0]
      labels = found[i_seq]
      label = self.file_label[i_seq]
      if labels == all_labels and label != "":
        # The only state of a labelled atom, copied by the split to all
        # conformers: it is in the conformer of its label, see
        # follower_labels
        self.single[i_seq] = True
        continue
      if "" in labels or labels == all_labels:
        self.labels[i_seq] = None
        continue
      self.labels[i_seq] = labels
      if label not in state: state[label] = set()
      state[label].add(frozenset(labels))
    # Copies of an atom at one position (states that share it, or identical
    # states) all match the same atoms of the split model. A copy goes with
    # the other atoms of its state; what is left goes to the copy that has
    # that label in the file, or else to a copy that has nothing yet
    for i_seqs in at.values():
      if len(i_seqs) == 1: continue
      left = set()
      for i_seq in i_seqs:
        if "" in found[i_seq]: left = left | all_labels
        else:                  left = left | found[i_seq]
        self.labels[i_seq] = set()
      for i_seq in i_seqs:
        known = state.get(self.file_label[i_seq], set())
        if len(known) != 1: continue
        self.labels[i_seq] = set(list(known)[0]) & left
        left = left - self.labels[i_seq]
      for label in sorted(left):
        owner = None
        for i_seq in i_seqs:
          if self.file_label[i_seq] == label: owner = i_seq
        if owner is None:
          for i_seq in i_seqs:
            if owner is None and len(self.labels[i_seq]) == 0: owner = i_seq
        if owner is None: owner = i_seqs[0]
        self.labels[owner].add(label)

  def follower_labels(self, i_rgs):
    """
    Conformers of the labelled atoms of the residue groups i_rgs that
    split_into_conformers does not assign, {i_seq: set of labels}: those of
    ligands, ions and waters, and polymer atoms that have one state. Such
    an atom goes with the polymer atoms of i_rgs (with several states) that
    have its label in the file, or keeps its label if there are none.
    Also returns the labels kept this way if i_rgs has such polymer atoms
    at all: what the polymer is like in a conformer of such a label is not
    known.
    Returns None, None if the polymer atoms a label goes with are in
    different conformers, or if two labels of the file end up in one
    conformer: where the atoms belong is not known.
    """
    leaders   = {} # label in the file -> conformers of the polymer atoms
    followers = []
    for i_rg in i_rgs:
      for i_seq in self.rg_i_seqs[i_rg]:
        label = self.file_label[i_seq]
        if label == "": continue
        if not self.rg_is_polymer[i_rg] or self.single[i_seq]:
          followers.append(i_seq)
        elif self.labels[i_seq] is not None and len(self.labels[i_seq]) > 0:
          if label not in leaders: leaders[label] = set()
          leaders[label].add(frozenset(self.labels[i_seq]))
    goes_to = {}
    kept = set()
    for i_seq in followers:
      label = self.file_label[i_seq]
      if label in goes_to: continue
      found = leaders.get(label, set())
      if len(found) > 1: return None, None
      if len(found) == 1:
        goes_to[label] = set(list(found)[0])
      else:
        goes_to[label] = set([label])
        if len(leaders) > 0: kept.add(label)
    for a in goes_to:
      for b in goes_to:
        if a < b and len(goes_to[a] & goes_to[b]) > 0: return None, None
    result = {}
    for i_seq in followers:
      result[i_seq] = goes_to[self.file_label[i_seq]]
    return result, kept

  def selection(self, label, follower_labels):
    """
    flex.bool: the atoms of the conformer label (None: no label), with the
    atoms of follower_labels (see there) in the conformers given by it.
    """
    result = flex.bool(len(self.labels), False)
    for i_seq, labels in enumerate(self.labels):
      if labels is None or label in labels: result[i_seq] = True
    for i_seq, labels in follower_labels.items():
      result[i_seq] = label in labels
    return result

  def hierarchy(self, label, selection):
    """
    The atoms selection (flex.bool) of the conformer label as a hierarchy,
    and the index in it of each of its atoms {i_seq in the full hierarchy:
    i_seq in the conformer}. Atoms that have a label in the file are
    labelled `label` (blank if label is None).
    """
    i_seqs = selection.iselection()
    h = self.h.select(i_seqs, copy_atoms=True)
    for k, atom in enumerate(h.atoms()): atom.tmp = k
    for rg in h.residue_groups():
      first = {} # resname -> the atom group labelled `label`
      for ag in rg.atom_groups():
        if ag.altloc.strip() == "": continue
        if ag.resname not in first:
          ag.altloc = label
          first[ag.resname] = ag
        else: # two parts of one conformer: merge
          for atom in ag.atoms():
            ag.remove_atom(atom)
            first[ag.resname].append_atom(atom)
          rg.remove_atom_group(ag)
    index = {}
    for k, atom in enumerate(h.atoms()):
      index[i_seqs[atom.tmp]] = k
    h.atoms().reset_i_seq()
    return h, index

def check_maps(tfofc, fofc, sites_frac, occupancies, tfofc_min, fofc_max):
  """
  True if at every site the map tfofc is at least tfofc_min times the
  occupancy of the atom and the absolute value of the map fofc is at most
  fofc_max. Also returns the smallest tfofc/occupancy (atoms of occupancy
  above 0) and the largest |fofc| found.
  """
  ok = True
  ratio_min = None
  value_max = None
  for site_frac, occ in zip(sites_frac, occupancies):
    # tricubic_interpolation is wrong for fractional coordinates below -1
    site_frac = [x % 1. for x in site_frac]
    mv_tfofc = tfofc.tricubic_interpolation(site_frac)
    mv_fofc  = abs(fofc.tricubic_interpolation(site_frac))
    if mv_tfofc < tfofc_min*occ or mv_fofc > fofc_max: ok = False
    if occ > 0:
      ratio = mv_tfofc/occ
      if ratio_min is None or ratio < ratio_min: ratio_min = ratio
    if value_max is None or mv_fofc > value_max: value_max = mv_fofc
  return ok, ratio_min, value_max

def append_chains_merged(hierarchy, model, new_chain_id):
  """
  Append the residue groups of hierarchy (one model) to model, one new chain
  per chain ID: segments of a chain (split at TER in the input) are merged
  and their residue groups sorted by residue number and insertion code.
  The new chain is named new_chain_id(chain_id).
  """
  for chain_id in hierarchy.chain_ids(unique_only=True):
    rgs = []
    for chain in hierarchy.only_model().chains():
      if chain.id == chain_id:
        rgs.extend(chain.residue_groups())
    rgs.sort(key=lambda rg: (rg.resseq_as_int(), rg.icode))
    new_chain = iotbx.pdb.hierarchy.chain(id=new_chain_id(chain_id))
    for rg in rgs:
      new_chain.append_residue_group(rg.detached_copy())
    model.append_chain(new_chain)

def extract_ligand_environment(pdb_hierarchy, ligand_iselection,
                               crystal_symmetry, distmax):
  """
  Extracts a ligand and its surrounding environment: a new hierarchy with
  the ligand and every complete residue that has at least one atom within
  `distmax` of a ligand atom, in the asymmetric unit or in a symmetry
  mate.

  Residues of the asymmetric unit keep their chain IDs, one chain per ID,
  sorted by residue number.  Symmetry mates
  (iotbx.pdb.hierarchy.root.sym_equiv_residue_groups) are added as new
  chains, one per original chain and symmetry operation, named with the
  prefix 'S' (chain 'A' becomes 'SA'); a numerical suffix ('SA1', 'SA2') is
  appended only if the same original chain interacts with the ligand
  through several distinct symmetry operations.
  """
  atoms = pdb_hierarchy.atoms()
  sites_cart = atoms.extract_xyz()
  # Atoms of the asymmetric unit within distmax of the ligand, without
  # symmetry mates, plus the ligand itself
  keep = flex.bool(atoms.size(), False)
  keep.set_selected(ligand_iselection, True)
  for i, j, rt_mx, distance in crystal.pairs_within(
      sites_cart=sites_cart, distance_cutoff=distmax, i_seqs=ligand_iselection):
    keep[j] = True
  # Complete the residue groups
  for rg in pdb_hierarchy.residue_groups():
    i_seqs = rg.atoms().extract_i_seq()
    if keep.select(i_seqs).count(True) > 0:
      keep.set_selected(i_seqs, True)
  # Symmetry mates of residues within distmax of the ligand
  copies = pdb_hierarchy.sym_equiv_residue_groups(
    crystal_symmetry = crystal_symmetry,
    radius           = distmax,
    selection        = ligand_iselection)
  # Construct the new hierarchy
  new_hierarchy = iotbx.pdb.hierarchy.root()
  new_model = iotbx.pdb.hierarchy.model()
  new_hierarchy.append_model(new_model)
  asu = pdb_hierarchy.select(keep, copy_atoms=True)
  append_chains_merged(asu, new_model, lambda chain_id: chain_id)
  used_chain_ids = set(new_hierarchy.chain_ids())
  def sym_chain_id(chain_id):
    base_new_id = "S" + chain_id.strip()
    new_id = base_new_id
    suffix = 1
    while new_id in used_chain_ids:
      new_id = base_new_id + str(suffix)
      suffix += 1
    used_chain_ids.add(new_id)
    return new_id
  for copy in copies:
    append_chains_merged(copy.hierarchy, new_model, sym_chain_id)
  new_hierarchy.atoms().reset_i_seq()
  return new_hierarchy

def get_map_coefficients(miller_arrays):
  """2mFo-DFc and mFo-DFc map coefficients; None for one not found."""
  mc_tfofc, mc_fofc = None, None
  for ma in miller_arrays:
    lbls = ma.info().label_string()
    if lbls == "2FOFCWT,PHI2FOFCWT": mc_tfofc = ma
    if lbls == "FOFCWT,PHIFOFCWT":   mc_fofc  = ma
  return mc_tfofc, mc_fofc

def get_map(mc, d_min):
  """Sigma-scaled map of the map coefficients mc."""
  fft_map = mc.fft_map(
    d_min             = d_min,
    symmetry_flags    = maptbx.use_space_group_symmetry,
    resolution_factor = 1./3)
  fft_map.apply_sigma_scaling()
  return fft_map.real_map_unpadded()

def write_record(code, status, log):
  """
  Append the record of one entry to the log file of this process: the line
  'code: status', then the diagnostics, indented. It is written in one
  piece when the entry is finished, so an entry that has a record is done.
  """
  lines = ["%s: %s"%(code, status)]
  for l in log.getvalue().splitlines():
    lines.append("  " + l)
  with open("%s%d.log"%(LOG_PREFIX, os.getpid()), "a") as fo:
    fo.write("\n".join(lines) + "\n")

def get_done_codes():
  """
  Codes of the entries finished by earlier runs in the current folder: those
  with a record in a log file.
  """
  result = set()
  for f in os.listdir("."):
    if not f.startswith(LOG_PREFIX) or not f.endswith(".log"): continue
    with open(f, "r") as fo:
      for l in fo.readlines():
        if l[:1].isspace() or l.count(": ") == 0: continue
        result.add(l.split(": ")[0])
  return result

def run_one(args):
  cif, hkl, code = args
  log = StringIO()
  try:
    status = _run_one(cif=cif, hkl=hkl, code=code, log=log)
  except Exception:
    status = "Other"
    print(traceback.format_exc(), file=log)
  write_record(code=code, status=status, log=log)

def _run_one(cif, hkl, code, log):
  """
  Process one entry. Returns its status: 'ok' with the number of files
  written, or the reason why it is skipped.
  """
  #
  # DATA: the resolution of the file is at least that of the map
  # coefficients, so a file of too low resolution is skipped at once
  #
  mtz_object = iotbx.mtz.object(file_name=hkl)
  if mtz_object.max_min_resolution()[1] > D_MIN_MAX:
    return "Bad resolution"
  #
  # MODEL
  #
  model = mmtbx.model.manager(
    model_input         = iotbx.pdb.input(file_name=cif),
    stop_for_unknowns   = False,
    skip_ss_annotations = True,
    process_biomt       = False)
  if len(model.get_hierarchy().models()) != 1:
    return "Multi-model"
  cs = model.crystal_symmetry()
  model = model.remove_hydrogens()
  h = model.get_hierarchy()
  atoms = h.atoms()
  atoms.reset_i_seq()
  # Waters and ligands do not count: a small protein with many of them is
  # a protein
  n_protein   = model.selection(string="protein").count(True)
  n_not_water = model.selection(string="not water").count(True)
  if n_not_water == 0 or n_protein*100./n_not_water < 80.:
    return "Not a protein"
  candidates = find_candidates(
    h=h, crystal_symmetry=cs, code=code, log=log)
  if len(candidates)==0:
    return "No ligand(s) selected"
  #
  # Compute maps
  #
  mc_tfofc, mc_fofc = get_map_coefficients(
    miller_arrays = mtz_object.as_miller_arrays())
  if mc_tfofc is None or mc_fofc is None:
    return "No map coefficients"
  d_min = mc_tfofc.d_min()
  if d_min > D_MIN_MAX:
    return "Bad resolution"
  tfofc = get_map(mc=mc_tfofc, d_min=d_min)
  fofc  = get_map(mc=mc_fofc,  d_min=d_min)
  #
  # Check ligands against maps
  #
  sites_frac  = model.get_sites_frac()
  occupancies = atoms.extract_occ()
  good = []
  for c in candidates:
    ok, ratio_min, value_max = check_maps(
      tfofc       = tfofc,
      fofc        = fofc,
      sites_frac  = sites_frac.select(c.i_seqs),
      occupancies = occupancies.select(c.i_seqs),
      tfofc_min   = LIGAND_TFOFC_MIN,
      fofc_max    = LIGAND_FOFC_MAX)
    if ok: good.append(c)
    else:
      print(c.index, "poor ligand (map): min tfofc/occupancy, max |fofc|:",
        ratio_min, value_max, file=log)
  candidates = good
  if len(candidates)==0:
    return "No ligands with good map"
  #
  # Neighbours of the atoms of the ligands, in the file as it is (all
  # conformers) and in symmetry mates: {i_seq: [j_seq]}
  #
  neighbours = {}
  for c in candidates:
    for i_seq in c.i_seqs: neighbours[i_seq] = []
  for i, j, rt_mx, distance in crystal.pairs_within(
      sites_cart       = atoms.extract_xyz(),
      distance_cutoff  = ENVIRONMENT_DISTANCE,
      crystal_symmetry = cs,
      i_seqs           = sorted(neighbours.keys())):
    neighbours[i].append(j)
  cf = conformers(model=model)
  file_names = set()
  for c in candidates:
    process_ligand(c=c, cf=cf, neighbours=neighbours, cs=cs, tfofc=tfofc,
      fofc=fofc, code=code, file_names=file_names, log=log)
  if len(file_names) == 0:
    return "File was not created"
  return "ok, files written: %d"%len(file_names)

def process_ligand(c, cf, neighbours, cs, tfofc, fofc, code, file_names, log):
  """
  Find the conformers of the ligand c (a candidate of find_candidates) with
  its environment, and process each of them (process_conformer).
  """
  i = c.index
  # Residue groups with an atom, of any conformer, close to the ligand
  i_rgs = set()
  for i_seq in c.i_seqs:
    i_rgs.add(cf.rg_of[i_seq])
    for j_seq in neighbours[i_seq]:
      i_rgs.add(cf.rg_of[j_seq])
  i_rgs = sorted(i_rgs)
  # With alternative conformations of the polymer, its labels have to mean
  # the same conformer in all residues
  labelled = False
  for i_rg in i_rgs:
    if not cf.rg_is_polymer[i_rg]: continue
    for i_seq in cf.rg_i_seqs[i_rg]:
      if cf.file_label[i_seq] != "": labelled = True
  if labelled and not cf.make_consistent():
    print(i, "poor env (altlocs: %s)"%cf.failure, file=log)
    return
  follower_labels, kept = cf.follower_labels(i_rgs)
  if follower_labels is None:
    print(i, "poor env (conformers of ligands or waters uncertain)", file=log)
    return
  # Conformers: those of the ligand or, if all its atoms are in all
  # conformers, those of the environment
  labels = set()
  for i_seq in c.i_seqs:
    if i_seq in follower_labels: labels = labels | follower_labels[i_seq]
  if len(labels) == 0:
    for i_rg in i_rgs:
      for i_seq in cf.rg_i_seqs[i_rg]:
        if i_seq in follower_labels:
          labels = labels | follower_labels[i_seq]
        elif cf.labels[i_seq] is not None:
          labels = labels | cf.labels[i_seq]
  if len(labels) == 0: labels = [None]
  seen = {} # atoms of i_rgs in a conformer -> its label
  for label in sorted(labels):
    if label in kept:
      print(i, "altloc %s: poor env (altloc not in the polymer around)"%label,
        file=log)
      continue
    in_conformer = cf.selection(label, follower_labels)
    # The same atoms under two labels (a residue with fewer conformers than
    # the model has labels) are one conformer
    key = []
    for i_rg in i_rgs:
      for i_seq in cf.rg_i_seqs[i_rg]: key.append(in_conformer[i_seq])
    key = tuple(key)
    if key in seen:
      print(i, "altloc %s: same as altloc %s"%(label, seen[key]), file=log)
      continue
    seen[key] = label
    # A failure for one conformer or ligand does not skip the entry: the
    # files of the others are still written
    try:
      process_conformer(c=c, label=label, in_conformer=in_conformer,
        i_rgs=i_rgs, cf=cf, follower_labels=follower_labels, cs=cs,
        tfofc=tfofc, fofc=fofc, code=code, file_names=file_names, log=log)
    except Exception:
      print(i, label, "failed:\n%s" % traceback.format_exc(), file=log)

def process_conformer(c, label, in_conformer, i_rgs, cf, follower_labels, cs,
                      tfofc, fofc, code, file_names, log):
  """
  Extract, check and write the environment of the ligand c in the conformer
  label (None: there are no alternative conformations), atoms in_conformer
  (flex.bool). The name of the file written is added to file_names.
  """
  what = str(c.index)
  if label is not None: what = "%d altloc %s:"%(c.index, label)
  # Residues that have alternative conformations have one in this
  # conformer; waters may be absent
  for i_rg in i_rgs:
    if cf.rg_is_water[i_rg]: continue
    present      = False
    alternatives = False
    for i_seq in cf.rg_i_seqs[i_rg]:
      if i_seq not in follower_labels and cf.labels[i_seq] is None: continue
      alternatives = True
      if in_conformer[i_seq]: present = True
    if alternatives and not present:
      print(what, "poor env (residue absent in conformer)", file=log)
      return
  # Ligand with its environment, from the conformer
  h_conformer, index = cf.hierarchy(label, in_conformer)
  around_ligand = extract_ligand_environment(
    pdb_hierarchy     = h_conformer,
    ligand_iselection = flex.size_t(
      sorted([index[i_seq] for i_seq in c.i_seqs])),
    crystal_symmetry  = cs,
    distmax           = ENVIRONMENT_DISTANCE)
  atoms_around = around_ligand.atoms()
  if len(unsupported_elements(atoms_around)) > 0:
    print(what, "poor env (unsupp)", file=log)
    return
  # Check whole thing against maps
  ok, ratio_min, value_max = check_maps(
    tfofc       = tfofc,
    fofc        = fofc,
    sites_frac  = cs.unit_cell().fractionalize(atoms_around.extract_xyz()),
    occupancies = atoms_around.extract_occ(),
    tfofc_min   = ENV_TFOFC_MIN,
    fofc_max    = ENV_FOFC_MAX)
  print(what, "min tfofc/occupancy, max |fofc|:", ratio_min, value_max,
    file=log)
  if not ok:
    print(what, "poor env (map)", file=log)
    return
  # Move the environment to the center of a P1 box
  box = uctbx.non_crystallographic_unit_cell_with_the_sites_in_its_center(
    sites_cart   = atoms_around.extract_xyz(),
    buffer_layer = 5.0)
  atoms_around.set_xyz(box.sites_cart)
  # Create model object. With the restraints made, the file written has the
  # geometry statistics and the restraints of the non-standard residues
  try:
    model_box = mmtbx.model.manager(
      pdb_hierarchy    = around_ligand,
      crystal_symmetry = box.crystal_symmetry(),
      log              = null_out())
    model_box.process(make_restraints=True)
  except Sorry as e:
    print(what, "model processing failed:", str(e), file=log)
    return
  # Format output file name: residue name, chain, residue number with
  # insertion code, conformer, entry; numbered if there is such a file of
  # this entry
  rg = cf.h.atoms()[c.i_seqs[0]].parent().parent()
  rid = "%s_%s_%s%s"%(c.resname.strip(), rg.parent().id.strip(),
    rg.resseq.strip(), rg.icode.strip())
  if label is not None: rid += "_alt%s"%label
  file_name = "%s_%s.cif" % (rid, code)
  n = 1
  while file_name in file_names:
    n += 1
    file_name = "%s_%d_%s.cif" % (rid, n, code)
  # Write as mmCIF
  with open(file_name, "w") as fo:
    fo.write(model_box.model_as_mmcif())
  file_names.add(file_name)

def run(cmdargs, nproc=128):
  """
  Usage: libtbx.python find_ligands.py [nproc=128]
  in the folder for the results, with the environment variables
  PDB_MIRROR_MMCIF and PDBMTZ set. Entries finished by earlier runs in this
  folder are not processed again.
  """
  global mon_lib_srv
  for arg in cmdargs:
    if not arg.startswith("nproc="):
      raise Sorry("Unknown argument: %s"%arg)
    nproc = int(arg[len("nproc="):])
  cifs = get_model_files_dict(path=get_path("PDB_MIRROR_MMCIF"))
  hkls = get_mtz_dict(path=get_path("PDBMTZ"))
  done = get_done_codes()
  print("Number of cifs:", len(cifs))
  print("Number of hkls:", len(hkls))
  print("Entries done (will be skipped):", len(done))
  argss = []
  for code in hkls.keys():
    if code in done: continue
    if code not in cifs: continue
    argss.append([cifs[code], hkls[code][0], code])
  print("NEW FILES TO PROCESS:", len(argss))
  if len(argss) == 0: return
  mon_lib_srv = mmtbx.monomer_library.server.server()
  if(nproc>1):
    easy_mp.pool_map(
      processes    = nproc,
      fixed_func   = run_one,
      args         = argss,
      func_wrapper = "buffer_stdout_stderr")
  else:
    for args in argss:
      run_one(args)

if (__name__ == "__main__"):
  run(sys.argv[1:])
