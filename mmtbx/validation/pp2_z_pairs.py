"""
Extraction of adjacent residue pairs, the unit of the (phi,psi)2 Z-score
((phi,psi)2-Z). For every 4-residue fragment i..i+3 the pair is residues
i+1, i+2,
described by their four dihedrals (phi1, psi1, phi2, psi2).
"""
import numpy as np
import iotbx.pdb
from mmtbx.conformation_dependent_library import generate_protein_fragments
from mmtbx.validation.rama_z import get_ss_selections_from_ca

_BACKBONE = ('N', 'CA', 'C', 'O')

def residue_class(resname, next_resname):
  """
  Residue class following the priority of mmtbx.validation.ramalyze: GLY, then
  trans-PRO, then pre-proline (next residue is PRO), else general.

  Parameters
  ----------
  resname, next_resname : str
      Names of the residue and of the one after it.

  Returns
  -------
  str
      general, glycine, trans-proline or pre-proline.
  """
  if resname == 'PRO': return 'trans-proline'
  if resname == 'GLY': return 'glycine'
  if next_resname == 'PRO': return 'pre-proline'
  return 'general'

def _resid(residue):
  """Residue number and insertion code without blanks; a colon keeps a digit
  code apart from the number (1:1 is not residue 11)."""
  icode = residue.icode.strip()
  if icode.isdigit(): icode = ':' + icode
  return residue.resseq.strip() + icode

def _cis_non_proline(fragment):
  """True if any cis peptide of the fragment precedes a non-proline."""
  omegas = fragment.cis_trans_twisted_list()
  return any(o == 'cis' and fragment[i+1].resname != 'PRO'
             for i, o in enumerate(omegas))

def _chain_id(residue):
  return residue.atoms()[0].parent().parent().parent().id

def _residue_keys(residue_group):
  """(resid, altloc) of the amino acids of a residue group."""
  get_class = iotbx.pdb.common_residue_names_get_class
  return set((residue_group.resid(), ag.altloc)
             for ag in residue_group.atom_groups()
             if get_class(ag.resname) == 'common_amino_acid')

def _split_repeats(hierarchy):
  """
  Hierarchy in which a chain that repeats its own residues is several chains
  with the same id: copies written without TER in between are read as one
  chain. A copy starts where the residue numbers last went back before the
  first repeated residue. Without such a chain, the hierarchy itself.
  """
  parts = []  # (chain id, residue groups)
  split = False
  for chain in hierarchy.chains():
    part = []    # residue groups of the current copy
    seen = set()
    start = None  # index in part where the residue numbers last went back
    for rg in chain.residue_groups():
      if part and rg.resseq_as_int() < part[-1].resseq_as_int():
        start = len(part)
      keys = _residue_keys(rg)
      if keys & seen and start is not None:
        split = True
        parts.append((chain.id, part[:start]))
        part = part[start:]
        seen = set()
        for other in part: seen |= _residue_keys(other)
        start = None
      part.append(rg)
      seen |= keys
    parts.append((chain.id, part))
  if not split: return hierarchy
  root = iotbx.pdb.hierarchy.root()
  model = iotbx.pdb.hierarchy.model()
  root.append_model(model)
  for chain_id, residue_groups in parts:
    chain = iotbx.pdb.hierarchy.chain(id=chain_id)
    model.append_chain(chain)
    for rg in residue_groups: chain.append_residue_group(rg.detached_copy())
  return root

def _chain_copies(hierarchy):
  """
  Copy number of the chain of each atom, for chains that share an id. A chain
  written in several parts (other residue numbers or altlocs) is one copy; a
  part that repeats residues of an earlier one starts the next copy.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
      Single model with i_seqs set.

  Returns
  -------
  numpy.ndarray
      Copy number (0 for the first), indexed by atom i_seq.
  """
  copies = np.zeros(hierarchy.atoms_size(), dtype=int)
  seen = {}  # chain id: residues of each copy
  for chain in hierarchy.chains():
    residues = set()
    for rg in chain.residue_groups(): residues |= _residue_keys(rg)
    if chain.id not in seen: seen[chain.id] = []
    groups = seen[chain.id]
    k = 0
    while k < len(groups) and groups[k] & residues: k += 1
    if k == len(groups): groups.append(set())
    groups[k] |= residues
    copies[chain.atoms().extract_i_seq().as_numpy_array()] = k
  return copies

def extract_pairs(hierarchy, assign_ss=True, cis_skipped=None):
  """
  Extract (phi,psi)2 pairs from the first model of hierarchy.

  Fragments with a cis peptide, with missing phi/psi atoms, or spanning a chain
  break are skipped. For alternate conformations only the first pair at a
  position is kept.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
      Model; not changed, apart from i_seqs that are not set.
  assign_ss : bool, optional
      Find helix and strand; if False, all residues are labelled L.
  cis_skipped : list, optional
      Receives one dict (chain_id, chain_copy, resid1, resid2, non_proline)
      per position skipped only because of a cis peptide; non_proline is True
      if a cis peptide there precedes a non-proline.

  Returns
  -------
  dict
      Pair table: numpy arrays of equal length. phi1, psi1, phi2, psi2;
      pair_class (see residue_class); ss1, ss2 (H, S or L); max_b, min_occ
      (backbone of the fragment); chain_id, chain_copy (tells apart
      chains that share an id), resid1, resid2, resname1, resname2.
  """
  if hierarchy.models_size() > 1:
    h = iotbx.pdb.hierarchy.root()
    h.append_model(hierarchy.models()[0].detached_copy())
    hierarchy = h
  hierarchy = _split_repeats(hierarchy)
  hierarchy.reset_i_seq_if_necessary()
  copies = _chain_copies(hierarchy)
  helix_sel = sheet_sel = None
  if assign_ss:
    h = hierarchy
    if copies.any():
      # the annotation finds residues by chain id: give each copy its own
      h = hierarchy.deep_copy()
      h.reset_atom_i_seqs()
      ids = {}
      for chain in h.chains():
        key = (chain.id, copies[chain.atoms()[0].i_seq])
        if key not in ids: ids[key] = str(len(ids))
        chain.id = ids[key]
    helix_sel, sheet_sel = get_ss_selections_from_ca(
      h, h.atom_selection_cache())

  def ss_of(residue):
    if not assign_ss: return 'L'
    ca = residue.find_atom_by(name=' CA ')
    if ca is None: return 'L'
    if helix_sel[ca.i_seq]: return 'H'
    if sheet_sel[ca.i_seq]: return 'S'
    return 'L'

  def position(r1, r2):
    copy = int(copies[r1.atoms()[0].i_seq])
    return (_chain_id(r1), copy, _resid(r1), _resid(r2))

  rows = {k: [] for k in ('phi1', 'psi1', 'phi2', 'psi2', 'pair_class',
    'ss1', 'ss2', 'max_b', 'min_occ', 'chain_id', 'resid1',
    'resname1', 'resname2', 'resid2', 'chain_copy')}
  used_positions = set()
  lost = {}
  for fragment in generate_protein_fragments(
      hierarchy, geometry=None, length=4):
    cis = fragment.cis_group()
    if cis and cis_skipped is None: continue
    angles = fragment.get_phi_psi_angles()
    if angles is None or None in angles: continue
    if cis:
      r1, r2 = fragment[1], fragment[2]
      pos = position(r1, r2)
      lost[pos] = lost.get(pos, False) or _cis_non_proline(fragment)
      continue
    atoms = []
    for residue in fragment: atoms.extend(residue.atoms())
    r1, r2 = fragment[1], fragment[2]
    # alternate conformations: keep one pair per position (the first
    # conformation generated)
    pos = position(r1, r2)
    if pos in used_positions: continue
    used_positions.add(pos)
    c1 = residue_class(r1.resname, r2.resname)
    c2 = residue_class(r2.resname, fragment[3].resname)
    bb = [a for a in atoms if a.name.strip() in _BACKBONE]
    phi1, psi1, phi2, psi2 = angles
    for k, v in (('phi1', phi1), ('psi1', psi1), ('phi2', phi2),
        ('psi2', psi2), ('pair_class', c1 + '|' + c2),
        ('ss1', ss_of(r1)), ('ss2', ss_of(r2)),
        ('max_b', max(a.b for a in bb)), ('min_occ', min(a.occ for a in bb)),
        ('chain_id', pos[0]), ('resid1', _resid(r1)),
        ('resname1', r1.resname), ('resname2', r2.resname),
        ('resid2', _resid(r2)), ('chain_copy', pos[1])):
      rows[k].append(v)
  if cis_skipped is not None:
    cis_skipped.extend(
      {'chain_id': c, 'chain_copy': k, 'resid1': i, 'resid2': j,
       'non_proline': n}
      for (c, k, i, j), n in lost.items() if (c, k, i, j) not in used_positions)
  out = {}
  for k, v in rows.items():
    if k in ('phi1', 'psi1', 'phi2', 'psi2', 'max_b', 'min_occ'):
      out[k] = np.array(v, dtype=np.float64)
    elif k == 'chain_copy':
      out[k] = np.array(v, dtype=int)
    else:
      out[k] = np.array(v, dtype=str)
  return out
