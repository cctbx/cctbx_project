"""
Peptide links for residues whose backbone is not N-CA-C: beta- and
gamma-amino acids, residues linked through a side chain (IAS, FGA), and
others with their own atom names, such as the chromophore CRO.

The links TRANS, PTRANS and NMTRANS of the monomer library name their atoms
as in an alpha-amino acid. Their geometry holds for any amide, so the atoms
are found here from the bonds of the two residues and put into a copy of
the link. The copy keeps the id, so that cis peptides are handled as for
alpha-amino acids. It has no psi and phi, also if peptide_link.discard_psi_phi
is False.
"""
import copy
import iotbx.pdb
from mmtbx.monomer_library import cif_types
from mmtbx.monomer_library.terminal_nh3 import _neighbours, _types
from mmtbx.monomer_library.terminal_nh3 import peptide_group

# Links that are for an amide, but name atoms that the residues may not have
# or not have bonded to each other. A link of the user with one of these ids,
# other than TRANS, PTRANS and NMTRANS, is replaced too: give it its own id.
# The links of the caps ACE, FOR, BOC, IVA and NH2 also name the CA of any
# peptide, but are not replaced: get_link does not know the caps.
REPLACED_LINKS = ("TRANS", "CIS", "PTRANS", "PCIS", "NMTRANS", "NMCIS",
  "PRE-BETA-TRANS", "POST-BETA-TRANS",
  "STA_C-N", "STA_N-C", "STA_STA", "STA_DFO",
  "DFO_C-N", "DFO_N-C", "DFO_DFO", "DFO_STA")

# Longer than any C-N bond of a model, shorter than a salt bridge (A)
LINK_DISTANCE_MAX = 2.5

# C-N of a common amino acid and the next residue up to which they are linked
# as usual, however close N is to the side chain: that is a badly built model.
# The default of link_distance_cutoff (A)
ALPHA_DISTANCE_MAX = 3.0

def _heavy(monomer, types, name):
  return [x for x in _neighbours(monomer, name)
    if types.get(x) not in ("H", "D")]

def _carbonyls(monomer):
  """
  The groups a residue can be linked through to the next one.

  Returns
  -------
  list of tuple
      For each acid: C, the carbon bonded to it, and the O atoms, doubly
      bonded ones first.
  """
  types = _types(monomer)
  bond_types = {}
  for b in monomer.bond_list:
    bond_types[frozenset((b.atom_id_1, b.atom_id_2))] = \
      (b.type or "").strip().lower()
  result = []
  for name in types:
    if (types[name] != "C"): continue
    carbons, oxygens, others = [], [], []
    for x in _neighbours(monomer, name):
      if (types.get(x) == "C"): carbons.append(x)
      elif (types.get(x) == "O" and len(_heavy(monomer, types, x)) == 1):
        oxygens.append(x)
      else: others.append(x)
    oxygens.sort(key=lambda x: (
      bond_types[frozenset((name, x))] not in ("double", "doub"), x))
    if (len(carbons) != 1 or len(oxygens) == 0 or len(others) != 0): continue
    if (len(oxygens) == 1 and name != "C"): continue # alcohol, aldehyde
    result.append((name, carbons[0], oxygens))
  return result

def _amines(monomer):
  """
  The N atoms a residue can be linked through to the previous one.

  Returns
  -------
  list of tuple
      For each amine: N and its carbons.
  """
  types = _types(monomer)
  acyl = set([name for name in types if types[name] == "C" and [
    x for x in _heavy(monomer, types, name)
    if types.get(x) == "O" and len(_heavy(monomer, types, x)) == 1
    and len(_neighbours(monomer, x)) == 1]])
  result = []
  for name in types:
    if (types[name] != "N"): continue
    carbons = _heavy(monomer, types, name)
    if (len(carbons) not in (1, 2)): continue
    if (len(carbons) == 2 and len(_neighbours(monomer, name)) > 3):
      continue # too many bonds for an amide: which to keep is not known
    if ([x for x in carbons if types.get(x) != "C" or x in acyl]): continue
    result.append((name, carbons))
  return result

def _n_bonds(monomer, start, ends, without):
  """The number of bonds on the shortest path from start to one of ends that
  avoids the atom without, or None."""
  seen = set([start, without])
  shell, n = [start], 0
  while (shell):
    if (set(shell) & set(ends)): return n
    following = []
    for name in shell:
      for x in _neighbours(monomer, name):
        if (x not in seen):
          seen.add(x)
          following.append(x)
    shell, n = following, n+1
  return None

def _linked(m_i, m_j, carbonyls, amines):
  """The acid and the amine bonded to each other in the model. Without such
  a pair (a chain break) those named C and N, or None."""
  best = (LINK_DISTANCE_MAX, None, None)
  for carbonyl in carbonyls:
    c = m_i.expected_atoms.get(carbonyl[0], None)
    for amine in amines:
      n = m_j.expected_atoms.get(amine[0], None)
      if (c is None or n is None): continue
      distance = c.distance(n)
      if (distance < best[0]): best = (distance, carbonyl, amine)
  if (best[1] is not None): return best[1:]
  carbonyls = [x for x in carbonyls if x[0] == "C"]
  amines = [x for x in amines if x[0] == "N"]
  if (len(carbonyls) == 0 or len(amines) == 0): return None, None
  return carbonyls[0], amines[0]

def _renamed(link, names):
  """
  A copy of a link with other atoms.

  Parameters
  ----------
  link : cif_types.link_link_id
  names : dict
      The new name for each (comp_id, atom_id). Restraints with an atom
      that is not in it are left out.
  """
  result = cif_types.link_link_id(
    source_info=link.source_info, chem_link=link.chem_link)
  def rename(items, attributes):
    renamed = []
    for item in items:
      atom_ids = [
        names.get((getattr(item, comp_id), getattr(item, atom_id)))
        for comp_id,atom_id in attributes]
      if (None in atom_ids): continue
      item = copy.copy(item)
      for (comp_id, atom_id), new_atom_id in zip(attributes, atom_ids):
        setattr(item, atom_id, new_atom_id)
      renamed.append(item)
    return renamed
  def numbered(n):
    return [("atom_%d_comp_id" % i, "atom_id_%d" % i) for i in range(1, n+1)]
  result.bond_list = rename(link.bond_list, numbered(2))
  result.angle_list = rename(link.angle_list, numbered(3))
  result.tor_list = rename(
    [tor for tor in link.tor_list if tor.id == "omega"], numbered(4))
  result.plane_list = rename(link.plane_list, [("atom_comp_id", "atom_id")])
  return result

def _is_common_alpha(m_i, m_j):
  """Whether the first residue is one of the 20 common amino acids, by its own
  name as the library has D-Glu as GLU, and linked to the second from C to N."""
  if (not m_i.monomer.is_peptide() or not m_j.monomer.is_peptide()):
    return False
  if (iotbx.pdb.common_residue_names_get_class(
        name=m_i.residue_name.split("%")[0]) != "common_amino_acid"):
    return False
  c = m_i.expected_atoms.get("C", None)
  n = m_j.expected_atoms.get("N", None)
  return c is None or n is None or c.distance(n) <= ALPHA_DISTANCE_MAX

def get_link(mon_lib_srv, m_i, m_j, include_peptide_plane=False):
  """
  The peptide link of two residues, for the atoms that are bonded in them.

  Parameters
  ----------
  mon_lib_srv : mmtbx.monomer_library.server.server
  m_i, m_j : mmtbx.monomer_library.pdb_interpretation.monomer_mapping
      The residue with the C=O and the one with the N.
  include_peptide_plane : bool
      Return the link PEPTIDE-PLANE.

  Returns
  -------
  cif_types.link_link_id or None
      The same object for the same residues and atoms. None if an acid or an
      amine is not found, or if the links of alpha-amino acids apply.
  """
  if (_is_common_alpha(m_i, m_j)): return None
  monomer_i, monomer_j = m_i.monomer, m_j.monomer
  for monomer in (monomer_i, monomer_j):
    if (not monomer.is_peptide() and not peptide_group(monomer)): return None
  carbonyl, amine = _linked(
    m_i, m_j, _carbonyls(monomer_i), _amines(monomer_j))
  if (carbonyl is None): return None
  if (    monomer_i.is_peptide() and carbonyl[0] == "C"
      and monomer_j.is_peptide() and amine[0] == "N"): return None
  c, c_next, oxygens = carbonyl
  n, n_carbons = amine
  oxygen = ([x for x in oxygens if x in m_i.expected_atoms] + oxygens)[0]
  acids = [x[0] for x in _carbonyls(monomer_j)]
  def n_bonds_to_acid(name):
    result = _n_bonds(monomer_j, name, acids, without=n)
    return (result is None, result or 0, name)
  n_carbons = sorted(n_carbons, key=n_bonds_to_acid)
  names = {(1, "CA"): c_next, (1, "C"): c, (1, "O"): oxygen,
           (2, "N"): n, (2, "CA"): n_carbons[0]}
  link_id = "TRANS"
  if (len(n_carbons) == 2):
    if (_n_bonds(monomer_j, n_carbons[1], n_carbons[:1], without=n) is None):
      link_id, third = "NMTRANS", (2, "CN")
    else:
      link_id, third = "PTRANS", (2, "CD")
    names[third] = n_carbons[1]
  else:
    types = _types(monomer_j)
    hydrogens = [x for x in _neighbours(monomer_j, n)
      if types.get(x) in ("H", "D")]
    if (hydrogens):
      names[(2, "H")] = min(hydrogens, key=lambda x: (
        x not in m_j.expected_atoms, x != "H", len(x), x))
  if (include_peptide_plane): link_id = "PEPTIDE-PLANE"
  link = mon_lib_srv.link_link_id_dict[link_id]
  key = (link, tuple(sorted(names.items())))
  if (key not in mon_lib_srv.backbone_links):
    mon_lib_srv.backbone_links[key] = _renamed(link, names)
  return mon_lib_srv.backbone_links[key]
