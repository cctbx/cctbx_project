"""
Formal charges of a model: the net charge a QM calculation of its atoms
takes.

The charges are those of the model's atoms as a closed shell. No H or other
atom is added and no charge assumed but default_metal_charges.
Two methods find them, each stopping with Sorry on what it cannot solve:
  - templates (formal_charges_templates): each residue against a template
    of its chemistry, the model's H and bonds setting its protonation;
  - template_free: units of atoms joined by bonds, split at every C with
    four single bonds, each taking the closed shell of its atoms, H and
    bonds with the fewest charged atoms (_free_unit).
method="consensus", the default, runs both, compares each unit's total and
takes the templates' charges, or the atoms' where only they have some
(model_charges.unchecked lists these units). A total only the templates have
is not listed (an ammonium without H, N3-; a unit whose search is too large,
_unit_search_steps), nor one of a residue whose restraint file has other
charges or H than its CCD entry, the template: it can be 2 from the total
the file gives (CGY). It stops where
  - both fail;
  - the totals differ or two closed shells of the atoms tie, exceptions
    below. Charges in specific_atom_charges settle them if every atom the
    template charges has one, or the atoms have no solution without them:
    sulfite with one O given -1 stops (templates -2, atoms 0);
  - the H of two atoms make either two protonated atoms or a reduced
    molecule, 2 charges apart (benzoquinone with an H on both O), unless
    specific_atom_charges gives the charge of one: 0 for the reduction; the
    protonations need 1 for both;
  - a residue without H has a template with H on a C;
  - a residue without a template, H or extra_sigma_bonds has a C, unless
    specific_atom_charges gives the charge of each of its atoms;
  - a residue of several atoms without a template has atoms without bonds
    (no restraints), unless specific_atom_charges gives their charges.
Where the totals differ or tie, it takes the templates' charges if
  - the total of the atoms was chosen among tied ones only for its number
    of aromatic atoms, and the templates' total is another of these;
  - the atoms tie, the templates have one of the tied totals and an atom
    of the unit is charged for an H it lacks: the model's H set the
    protonation (4-iodopyrazole without the H of its N is -1);
  - each residue of the unit is its template (every heavy atom of the
    template with the template's H and no bond the template lacks, bonds
    to metals apart, no given charge, and a template with the charges of
    its entry: not superoxide, 2FK), and the unit has only C, N and O
    (paraquat is +2, where its atoms alone give 0) or the templates have
    one of the tied totals (tetraphenylarsonium is +1): these are the
    molecule's own formal charges. A bond of the template between two
    atoms of the model counts as there, also where the model's bonds lack
    it (a restraint entry without the bond). Only these units are in
    model_charges.disagreements.

The model is taken as it is: an atom without a neighbour its template has is
charged for that bond (an N without its H is deprotonated, the SG of half a
disulfide is S-, a water without H is O2-: leave such waters out), but these
stop:
  - a C, unless a second C lacks a bond too, bonded to it (read as C=C) or
    joined by double bonds that can move (LLP without an H on C2' and on
    C5'), or an O bonded to it lacks its H (read as C=O);
  - an atom whose template has more bonds than the atom's lowest valence
    (the P of a phosphate without OP3).
A bond to an atom the model lacks (a truncated side chain, a C-terminus
without OXT, a cap to be placed), given in extra_sigma_bonds, takes the place
of the neighbour or H:
capping.extra_sigma_bonds(capping.find_dangling_atoms(model)) gives those of
a model to be capped, none for an H that an N lacks (ALA without H2 is -1).
Only a template says what a residue lacks: method="template_free" takes a
C-terminus without OXT as an acylium.

Bonds are those of capping.bond_table(covalent_only=True): a bond to a
symmetry copy counts only where the two atoms are at bonding distance in the
model too (a special position); otherwise the copy is an atom the model
lacks (the SG of a disulfide to its own copy is S- without its H, unless
extra_sigma_bonds gives the bond). H count by site: an H and a D of one atom
and site name (HZ1, DZ1) count once while their occupancies sum to about the
atom's (_site_count). A metal takes its charge from specific_atom_charges,
the charge column or default_metal_charges, in that order, else stops
(model.process clears a charge in the column that the scattering tables do
not have: Zn+ is read as the default, Zn2+), as does an As or Sb bonded to
nothing (As3+, As5+ and As3- are all closed shells); a residue of unbonded H
(D8U) from specific_atom_charges, the charge column or its CCD entry. The
charge column of other atoms is not read: give their charges in
specific_atom_charges.

rdkit_utils.residue_molecule also gives the charge of a residue, but at the
protonation of its restraint file and one residue at a time.

The charge is that of one conformer of one MODEL: a model of several MODELs
stops, and so does one with atoms of more than one altloc;
mmtbx.model.conformers.conformer_models makes a model of each conformer
(with rebuild=True where a conformer needs bonds the model lacks).
"""
import copy
from libtbx.utils import Sorry

# metals of one common oxidation state (electrons.default_metal_charges, of
# the legacy engine, has Cu+ and lacks Rb, Cs, Be, Sr, Ba, Cd and Al)
default_metal_charges = {
  "LI": 1, "NA": 1, "K": 1, "RB": 1, "CS": 1,
  "BE": 2, "MG": 2, "CA": 2, "SR": 2, "BA": 2,
  "ZN": 2, "CD": 2,
  "AL": 3,
  }

# H elements in the entries of CCD and restraint files (a hierarchy atom:
# atom.element_is_hydrogen())
hydrogen_elements = ("H", "D")

# elements whose atom, bonded to nothing, is an ion of a charge to be given
lone_ion_elements = ("AS", "SB")

# search steps of a unit before it is a problem (_unit_search)
_unit_search_steps = 200000

methods = ("consensus", "templates", "template_free")

def valence_charge(element, valence, metal_bound=False):
  """Formal charge of an atom with this many bond orders, or None.

  The charge of least size, up to 2 (4 bonded to a metal), at which RDKit
  allows the valence (valences). Where +q and -q both do, an atom
  bonded to a metal takes -q, a C None, any other atom +q above its
  neutral valence and -q below it.

  Parameters
  ----------
  element : str
    Element symbol.
  valence : int
    Sum of the orders of the atom's covalent bonds, H included.
  metal_bound : bool
    The atom is bonded to a metal.

  Returns
  -------
  int or None
    None where no charge allows the valence, or for a C as above.
  """
  if valence in valences(element, 0):
    return 0
  sizes = (1, 2)
  if metal_bound:
    sizes = (1, 2, 3, 4)
  for size in sizes:
    plus = valence in valences(element, size)
    minus = valence in valences(element, -size)
    if plus and minus:
      if metal_bound:
        return -size
      if element == "C":
        return None
      if valence > neutral_valence(element):
        return size
      return -size
    if plus:
      return size
    if minus:
      return -size
  return None

def valences(element, charge):
  """The valences RDKit allows an atom at a charge: those of the neutral
  element Z - charge.

  Parameters
  ----------
  element : str
    Element symbol.
  charge : int
    Formal charge.

  Returns
  -------
  list of int
    -1 in it stands for any valence; empty where Z - charge is below 1.
  """
  from rdkit import Chem
  table = Chem.GetPeriodicTable()
  z = table.GetAtomicNumber(element.capitalize()) - charge
  if z < 1:
    return []
  return list(table.GetValenceList(z))

def neutral_valence(element):
  """The first valence RDKit allows a neutral atom of the element.

  Parameters
  ----------
  element : str
    Element symbol.

  Returns
  -------
  int
  """
  return valences(element, 0)[0]

def _residues(hierarchy):
  """[(key, resname, [i_seq])] per residue group with atoms, in hierarchy
  order; key: (model id, chain id, resseq, icode, index in the list);
  resname: that of its first atom; i_seq: position in hierarchy.atoms()."""
  result = []
  offset = 0
  for model in hierarchy.models():
    for chain in model.chains():
      for residue_group in chain.residue_groups():
        atoms = residue_group.atoms()
        key = (model.id, chain.id, residue_group.resseq, residue_group.icode,
               len(result))
        result.append((key, atoms[0].parent().resname.strip(),
                       list(range(offset, offset + atoms.size()))))
        offset += atoms.size()
  return result

class _model_context(object):
  """A processed model as the solvers read it.

  residues: [(key, resname, [i_seq])] per residue (_residues);
  residue_of[i_seq] the index of an atom's residue in it; unpaired and
  radical_groups as _unpaired_electrons gives them; neighbours leaves out the
  bonds to symmetry copies that are not at bonding distance in the model
  (capping.bond_table). The solvers keep their caches here: library and
  template_solutions (formal_charges_templates), free_solutions (the
  _free_unit results _free_charges keeps).
  """

  def __init__(self, model, extra_sigma_bonds, specific_atom_charges,
               specific_atom_multiplicities):
    from cctbx.eltbx import chemical_elements
    from mmtbx.hydrogens import capping
    hierarchy = model.get_hierarchy()
    self.atoms = hierarchy.atoms()
    self.size = self.atoms.size()
    self.sites = self.atoms.extract_xyz()
    metals = chemical_elements.metals_upper_set()
    self.names = list(self.atoms.extract_name())
    self.occupancies = list(self.atoms.extract_occ())
    self.elements = [e.strip().upper() for e in self.atoms.extract_element()]
    self.is_h = [atom.element_is_hydrogen() for atom in self.atoms]
    self.is_metal = [e in metals for e in self.elements]
    self.neighbours = capping.bond_table(model, covalent_only=True)
    for i_seq, element in enumerate(self.elements):
      if element in lone_ion_elements and not self.neighbours.get(i_seq):
        self.is_metal[i_seq] = True
    self.known_elements = chemical_elements.proper_upper_set()
    self.mon_lib_srv = model.get_mon_lib_srv()
    self.library = None
    self.template_solutions = {}
    self.free_solutions = {}
    self.extra_sigma = dict(extra_sigma_bonds or {})
    for i_seq, n in sorted(self.extra_sigma.items()):
      if not 0 <= i_seq < self.size:
        raise Sorry(f"extra_sigma_bonds: no atom with i_seq {i_seq} in the "
          f"model ({self.size} atoms)")
      if n < 0:
        raise Sorry(f"extra_sigma_bonds: {n} bonds for "
          f"{self.atoms[i_seq].id_str()}")
    self.metal_charges, self.given_charges = _given_charges(hierarchy,
      self.is_metal, specific_atom_charges)
    self.unpaired, self.radical_groups = _unpaired_electrons(hierarchy,
      self.is_metal, self.is_h, self.given_charges,
      specific_atom_multiplicities)
    self.residues = _residues(hierarchy)
    self.residue_of = [None] * self.size
    for k, (key, resname, i_seqs) in enumerate(self.residues):
      for i_seq in i_seqs:
        self.residue_of[i_seq] = k
    self.hydron_charges = _hydron_charges(self)
    for i_seq in sorted(self.given_charges):
      if self.is_h[i_seq] and i_seq not in self.hydron_charges:
        raise Sorry(f"specific_atom_charges: {self.atoms[i_seq].id_str()} is "
          f"an H: give the charge to the atom it is bonded to (an H of a "
          f"residue of H only may have +1 or -1)")
    self.metal_bound = _metal_bound_atoms(self)

  def residue_key(self, i_seq):
    """The key of an atom's residue."""
    return self.residues[self.residue_of[i_seq]][0]

def _hydron_charges(context):
  """{i_seq: +1 or -1} of the H of residues of H only (D8U)."""
  from mmtbx.chemical_components import get_cif_dictionary
  from mmtbx.monomer_library.cif_types import formal_charge_and_problem
  result = {}
  for key, resname, i_seqs in context.residues:
    if not all(context.is_h[i] for i in i_seqs):
      continue
    ccd = {}
    cif = get_cif_dictionary(resname) or {}
    for a in cif.get("_chem_comp_atom", []):
      ccd[a.atom_id] = formal_charge_and_problem(a.charge)[0]
    for i in i_seqs:
      atom = context.atoms[i]
      charge = ccd.get(atom.name.strip())
      if i in context.given_charges:
        charge = context.given_charges[i]
      elif atom.charge.strip():
        charge = atom.charge_as_int()
      if charge in (1, -1):
        result[i] = charge
  return result

def _given_charges(hierarchy, is_metal, specific_atom_charges):
  """({i_seq: charge} of the metals, {i_seq: charge} of the other atoms
  specific_atom_charges selects)."""
  atoms = hierarchy.atoms()
  cache = hierarchy.atom_selection_cache()
  specific = {}
  for item in specific_atom_charges or []:
    if item.atom_selection is None:
      raise Sorry(f"specific_atom_charges: no atom_selection for the charge "
        f"{item.charge}")
    if item.charge is None:
      raise Sorry(f"specific_atom_charges: no charge for "
        f"{item.atom_selection}")
    if item.charge != int(item.charge):
      raise Sorry(f"specific_atom_charges: the charge {item.charge} of "
        f"{item.atom_selection} is not an integer")
    for i_seq in cache.selection(item.atom_selection).iselection():
      specific[i_seq] = int(item.charge)
  metal_charges, given, missing = {}, {}, []
  for i_seq, atom in enumerate(atoms):
    if not is_metal[i_seq]:
      if i_seq in specific:
        given[i_seq] = specific[i_seq]
    elif i_seq in specific:
      metal_charges[i_seq] = specific[i_seq]
    elif atom.charge.strip():
      metal_charges[i_seq] = atom.charge_as_int()
    elif atom.element.strip().upper() in default_metal_charges:
      metal_charges[i_seq] = default_metal_charges[
        atom.element.strip().upper()]
    else:
      missing.append(atom)
  if missing:
    e = Sorry(f"Charge error: atom {missing[0].quote()} has no charge. Give it "
      f"with specific_atom_charges, or in the charge column of the model if "
      f"the scattering tables know the ion (Fe3+, not Fe4+).")
    e.metals_without_charge = [atom.id_str() for atom in missing]
    raise e
  return metal_charges, given

def _unpaired_electrons(hierarchy, is_metal, is_h, given,
                        specific_atom_multiplicities):
  """({i_seq: 1}, [(selection, [i_seq])]): the heavy atoms other than
  metals a multiplicity of 2 selects: one atom, also of a given charge, or
  several (atoms of a given charge apart; run,
  specific_atom_multiplicities). Sorry for a selection of H only or of
  atoms of given charges only, and for two selections that share an atom
  (H, metals and, in a selection of several atoms, atoms of a given charge
  apart)."""
  cache = hierarchy.atom_selection_cache()
  unpaired, groups = {}, []
  selected_by = {} # {i_seq: the selection whose electron it may hold}
  for item in specific_atom_multiplicities or []:
    if item.multiplicity != 2 or item.atom_selection is None:
      continue
    selected = [i for i in cache.selection(item.atom_selection).iselection()
                if not is_metal[i]]
    heavy = [i for i in selected if not is_h[i]]
    if selected and not heavy:
      raise Sorry(f"specific_atom_multiplicities: {item.atom_selection!r} "
        f"selects only H")
    free = heavy
    if len(heavy) > 1:
      free = [i for i in heavy if i not in given]
      if not free:
        raise Sorry(f"specific_atom_multiplicities: every atom of "
          f"{item.atom_selection!r} has a given charge; select the atom "
          f"that has the unpaired electron")
    for i in free:
      if i in selected_by:
        raise Sorry(f"specific_atom_multiplicities: {selected_by[i]!r} and "
          f"{item.atom_selection!r} both select "
          f"{hierarchy.atoms()[i].id_str()}; give each unpaired electron "
          f"a selection that shares no atom with the others")
      selected_by[i] = item.atom_selection
    if len(heavy) == 1:
      unpaired[heavy[0]] = 1
    elif free:
      groups.append((item.atom_selection, free))
  return unpaired, groups

def _nearest(sites, i_seq, candidates):
  """(candidate nearest to atom i_seq, its distance); candidates sorted."""
  from scitbx.array_family import flex
  distances = (sites.select(flex.size_t(candidates)) - sites[i_seq]).norms()
  k = flex.min_index(distances)
  return candidates[k], distances[k]

def _site_count(context, parent, i_seqs):
  """Number of H sites of the H i_seqs of atom parent: the H and D of one
  site name (altloc_completion.normalized_name) count their summed occupancy
  over the atom's, rounded, at least 1 and at most their number."""
  from iotbx.pdb.altloc_completion import normalized_name
  unit = context.occupancies[parent]
  if unit <= 0:
    unit = 1.0
  sites = {}
  for i in i_seqs:
    site = normalized_name(context.atoms[i])
    if site not in sites:
      sites[site] = []
    sites[site].append(i)
  count = 0
  for members in sites.values():
    occupancy = sum(context.occupancies[i] for i in members) / unit
    count += min(len(members), max(1, int(occupancy + 0.5)))
  return count

def _hydrogen_parents(context):
  """{heavy i_seq: number of H sites}.

  An H belongs to the nearest non-metal heavy atom bonded to it if within
  3 A, else to that of its residue by distance (altloc_completion.h_parent),
  else Sorry. Hydrons and H with an extra_sigma_bonds entry are skipped.
  """
  from iotbx.pdb.altloc_completion import h_parent
  sites = context.sites
  is_h, is_metal = context.is_h, context.is_metal
  bonded_h = {}
  orphans = []
  for i_seq in range(context.size):
    if (not is_h[i_seq] or i_seq in context.hydron_charges or
        context.extra_sigma.get(i_seq)):
      continue
    partners = sorted(j for j in context.neighbours.get(i_seq, ())
                      if not is_h[j] and not is_metal[j])
    parent = None
    if partners:
      nearest, distance = _nearest(sites, i_seq, partners)
      if distance <= 3.0:
        parent = nearest
    if parent is None:
      key, resname, i_seqs = context.residues[context.residue_of[i_seq]]
      candidates = [j for j in i_seqs if not is_h[j] and not is_metal[j]]
      heavy = [context.atoms[j] for j in candidates]
      atom = h_parent(context.atoms[i_seq], heavy)
      if atom is None:
        orphans.append(context.atoms[i_seq].id_str())
        continue
      parent = candidates[heavy.index(atom)]
    if parent not in bonded_h:
      bonded_h[parent] = []
    bonded_h[parent].append(i_seq)
  if orphans:
    raise Sorry(f"Formal charges: H without a bonded heavy atom: "
      f"{', '.join(orphans[:10])}")
  result = {}
  for parent, hs in bonded_h.items():
    result[parent] = _site_count(context, parent, hs)
  return result

def _metal_bound_atoms(context):
  """{i_seq} of the atoms bonded to a metal: by a bond restraint (a metal in
  a ligand's restraint file), or an atom other than C or H at a bonding
  distance (reduce_hydrogen.metal_contact_pairs)."""
  from mmtbx.hydrogens import capping, reduce_hydrogen
  result = set()
  metals, ligands = [], []
  for i in range(context.size):
    if context.is_metal[i]:
      metals.append(i)
      result.update(context.neighbours.get(i, ()))
    elif (not context.is_h[i] and context.elements[i] != "C" and
          context.elements[i] in context.known_elements):
      ligands.append(i)
  for j, m, rt in reduce_hydrogen.metal_contact_pairs(context.sites,
      context.elements, ligands, metals, None,
      window=(-float("inf"), capping.GUESS_BOND_TOLERANCE)):
    result.add(j)
  return result

def connected(start, neighbours):
  """The members joined to start, breadth first.

  Parameters
  ----------
  start : int or str
  neighbours : dict or list
    neighbours[member]: the members bonded to it.

  Returns
  -------
  list
    start, then the others.
  """
  found = [start]
  seen = set(found)
  k = 0
  while k < len(found):
    for other in neighbours[found[k]]:
      if other not in seen:
        seen.add(other)
        found.append(other)
    k += 1
  return found

def molecule(atoms, bonds):
  """RDKit molecule of atoms with their H as counts.

  Parameters
  ----------
  atoms : list
    Per atom: (element, formal charge, number of H, unpaired electrons).
  bonds : list
    (k, l, order) between atoms by position: order 1, 2, 3 or "aromatic".

  Returns
  -------
  rdkit.Chem.RWMol
  """
  from rdkit import Chem
  kinds = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE,
           3: Chem.BondType.TRIPLE, "aromatic": Chem.BondType.AROMATIC}
  mol = Chem.RWMol()
  for element, charge, n_h, unpaired in atoms:
    atom = Chem.Atom(element.capitalize())
    atom.SetFormalCharge(charge)
    atom.SetNoImplicit(True)
    atom.SetNumExplicitHs(n_h)
    atom.SetNumRadicalElectrons(unpaired)
    mol.AddAtom(atom)
  for k, l, order in bonds:
    mol.AddBond(k, l, kinds[order])
  return mol

def _aromatic_atoms(elements, caps, bonds, charges, pi, unpaired):
  """Number of atoms RDKit perceives as aromatic in a structure of a unit
  (_free_unit)."""
  from rdkit import Chem, rdBase
  atoms = []
  for k, e in enumerate(elements):
    atoms.append((e, charges[k], caps[k], unpaired[k]))
  mol = molecule(atoms, [(k, l, pi[(k, l)] + 1) for k, l in bonds])
  with rdBase.BlockLogs():
    Chem.SanitizeMol(mol)
  return len([a for a in mol.GetAtoms() if a.GetIsAromatic()])

def _free_unit(elements, caps, bonds, metal_bound, fixed, unpaired):
  """Charges of a unit of atoms from its bonds alone, no template.

  Per atom, by position: elements, caps (single bonds out of the unit: H,
  saturated C, extra_sigma_bonds), metal_bound, fixed (its charge in
  specific_atom_charges, or None), unpaired electrons; bonds: (k, l) with
  k < l within the unit.

  An atom alone takes its fixed charge or valence_charge (a water O
  without H O2-). A larger unit takes, of its closed shells at the
  charges _unit_options allows (no C charged and no other atom beyond 1,
  but anions up to -2 and C- bonded to a metal, a C with one bond and no
  H as -1, a fixed charge), the one with the fewest charged atoms, not
  counting anions bonded to a metal. Between totals that tie:
  on a unit bonded to a metal the most aromatic atoms (a porphyrin with
  two N-), then the total nearest 0 (nitro N+ O-, not N O- O-), then the
  fewest cations with fewer neighbours than their neutral valence (an
  imidazolide N-, not an N+ of two double bonds). No closed shell, a
  search past _unit_search_steps and totals still tied (a protonation or
  a reduction) are problems.

  Returns (charge per atom, None, False, alternatives), alternatives the
  tied totals that lost on aromatic atoms (a guess the consensus checks
  against the templates), or (None, problem, tie, totals), tie True for
  totals still tied, which totals then has.
  """
  n = len(elements)
  if n == 1:
    valence = caps[0] + unpaired[0]
    if fixed[0] is not None:
      if valence in valences(elements[0], fixed[0]):
        return (fixed[0],), None, False, ()
      return (None, "no closed shell at its charge in specific_atom_charges",
              False, ())
    q = valence_charge(elements[0], valence, metal_bound[0])
    if q is None:
      return None, "no closed shell", False, ()
    return (q,), None, False, ()
  best = closed_shells(elements, caps, bonds, metal_bound, fixed, unpaired)
  if best is None:
    return None, "search too large", False, ()
  if not best:
    return None, "no closed shell", False, ()
  return _unit_choice(elements, caps, bonds, metal_bound, unpaired, best)

def closed_shells(elements, caps, bonds, metal_bound, fixed, unpaired,
                  single=()):
  """The closed shells with the fewest charged atoms of atoms joined by bonds.

  Parameters
  ----------
  elements, caps, bonds, metal_bound, fixed, unpaired
    As _free_unit has them.
  single : iterable
    Those of bonds that stay single: they take no pi bond.

  Returns
  -------
  dict or None
    {total: ((counted, short), charge per atom, {(k, l): pi bonds})},
    counted and short summed over the atoms (_unit_options); None for a
    search past _unit_search_steps.
  """
  neighbours = [[] for k in range(len(elements))]
  for k, l in bonds:
    neighbours[k].append(l)
    neighbours[l].append(k)
  options = _unit_options(elements, caps, neighbours, metal_bound, fixed,
                          unpaired)
  if not all(options):
    return {}
  return _unit_search(neighbours, options, any(metal_bound), single).run()

def _unit_options(elements, caps, neighbours, metal_bound, fixed, unpaired):
  """Per atom of a unit, its sorted states [(counted, short, charge, pi
  bonds)]: each charge it may take, at each valence RDKit allows at that
  charge whose pi bonds (valence less unpaired electrons and single bonds)
  its bonds in the unit can hold, 2 each. counted: 1 for a charge that
  counts (_free_unit); short: 1 for a cation with fewer neighbours than
  its neutral valence."""
  options = []
  for k, e in enumerate(elements):
    sigma = caps[k] + len(neighbours[k])
    if fixed[k] is not None:
      charges = [fixed[k]]
    elif metal_bound[k] and e == "C":
      charges = [0, -1]
    elif metal_bound[k]:
      charges = [0, -1, -2, 1]
    elif e != "C":
      charges = [0, -1, 1]
    elif sigma == 1:
      charges = [0, -1]
    else:
      charges = [0]
    found = []
    for q in charges:
      for v in valences(e, q):
        pi = v - unpaired[k] - sigma
        if not 0 <= pi <= 2 * len(neighbours[k]):
          continue
        counted = int(q > 0 or (q < 0 and not metal_bound[k]))
        short = int(q > 0 and sigma < neutral_valence(e))
        found.append((counted, short, q, pi))
    options.append(sorted(set(found)))
  return options

class _search_too_large(Exception):
  """A unit search past _unit_search_steps (_unit_search)."""

class _unit_search(object):
  """Depth-first search for the closed shells of a unit (closed_shells).

  Atoms are visited in breadth-first order; each takes an option
  (_unit_options) and puts the pi bonds it still needs on its bonds to
  later atoms, 0 to 2 each, none on a bond listed in single (closed_shells).
  Branches with more counted charges than the best so far are cut. A
  structure without charges ends the search, unless uncounted: the unit has
  an atom bonded to a metal, whose anions do not count.
  """

  def __init__(self, neighbours, options, uncounted, single):
    n = len(options)
    self.options = options
    self.uncounted = uncounted
    self.single = set(single)
    self.most = []
    for k in range(n):
      self.most.append(max([o[3] for o in options[k]]))
    self.order = connected(0, neighbours)
    position = dict((k, i) for i, k in enumerate(self.order))
    self.later = []
    for k in range(n):
      self.later.append([l for l in neighbours[k] if position[l] > position[k]])
    self.received = [0] * n
    self.chosen = [None] * n
    self.pi_bonds = {}
    self.best = {}
    self.steps = 0
    self.fewest = None

  def run(self):
    """{total: ((counted, short), charge per atom, {(k, l): pi bonds})} of
    the best structure of each total, the first found among equals; None
    for a search past _unit_search_steps (or Python's recursion limit)."""
    try:
      self.search(0, 0)
    except (_search_too_large, RecursionError):
      return None
    return self.best

  def spread(self, k, atoms, need):
    """Ways to put need pi bonds on the bonds of atom k to atoms, 0 to 2
    each, none on a bond listed in single."""
    if need == 0:
      yield (0,) * len(atoms)
      return
    if not atoms:
      return
    l = atoms[0]
    most = min(2, need, self.most[l] - self.received[l])
    if (min(k, l), max(k, l)) in self.single:
      most = 0
    for p in range(most, -1, -1):
      for rest in self.spread(k, atoms[1:], need - p):
        yield (p,) + rest

  def search(self, i, count):
    """Structures of the atoms from position i in the order on, count the
    counted charges of the atoms before it."""
    self.steps += 1
    if self.steps > _unit_search_steps:
      raise _search_too_large()
    if self.fewest is not None and count > self.fewest:
      return
    if i == len(self.options):
      total = sum(c[2] for c in self.chosen)
      score = (count, sum(c[1] for c in self.chosen))
      if total not in self.best or score < self.best[total][0]:
        self.best[total] = (score, tuple(c[2] for c in self.chosen),
                            dict(self.pi_bonds))
      self.fewest = count
      return
    k = self.order[i]
    later = self.later[k]
    for option in self.options[k]:
      need = option[3] - self.received[k]
      self.chosen[k] = option
      for ps in self.spread(k, later, need):
        for l, p in zip(later, ps):
          self.received[l] += p
          self.pi_bonds[(min(k, l), max(k, l))] = p
        self.search(i + 1, count + option[0])
        for l, p in zip(later, ps):
          self.received[l] -= p
        if (not self.uncounted and 0 in self.best and
            self.best[0][0] == (0, 0)):
          return

def _unit_choice(elements, caps, bonds, metal_bound, unpaired, best):
  """The structure _free_unit takes among the best of each total
  (_unit_search.run), by its rules; returns as _free_unit."""
  fewest = min(b[0][0] for b in best.values())
  tied = [t for t in best if best[t][0][0] == fewest]
  if len(tied) == 1:
    return best[tied[0]][1], None, False, ()
  aromatic = dict((t, 0) for t in tied)
  if any(metal_bound):
    for t in tied:
      aromatic[t] = _aromatic_atoms(elements, caps, bonds, best[t][1],
                                    best[t][2], unpaired)
  def rank(t):
    return (-aromatic[t], abs(t), best[t][0][1])
  tied.sort(key=lambda t: rank(t) + (t,))
  if rank(tied[0]) == rank(tied[1]):
    return (None, f"totals {tied[0]} or {tied[1]} tie (two closed shells: a "
            f"protonation or a reduction)", True,
            tuple(t for t in tied if rank(t) == rank(tied[0])))
  # the totals the aromatic atoms alone chose between: a guess
  alternatives = tuple(t for t in tied[1:] if aromatic[t] != aromatic[tied[0]])
  return best[tied[0]][1], None, False, alternatives

def _free_charges(context, n_h):
  """Charges of the heavy atoms from their bonds and H alone.

  A C with four single bonds, no unpaired electron and no given charge is
  0; the other heavy atoms, metals apart, form units joined by bonds, each
  solved by _free_unit. Returns the units as group_args(atoms [i_seq],
  charges {i_seq: charge} or None, problem, tie, totals), the last three as
  _free_unit has them, and hypervalent: one atom with more bonds than its
  lowest valence, each read as single (an S with four is 0).
  """
  from libtbx import group_args
  heavy = [i for i in range(context.size)
           if not context.is_h[i] and not context.is_metal[i]]
  inside = set(heavy)
  links, sigma = {}, {}
  seen = set()
  for i in heavy:
    links[i] = sorted(j for j in context.neighbours.get(i, ()) if j in inside)
    sigma[i] = (n_h.get(i, 0) + context.extra_sigma.get(i, 0) +
                len(links[i]))
    if (context.elements[i] == "C" and sigma[i] == 4 and
        i not in context.given_charges and not context.unpaired.get(i)):
      seen.add(i)
  joined = {}
  for i in heavy:
    joined[i] = [j for j in links[i] if j not in seen]
  units = []
  for start in heavy:
    if start in seen:
      continue
    unit = sorted(connected(start, joined))
    seen.update(unit)
    charges, problem, tie, totals = _unit_solution(context, unit, joined,
                                                   sigma)
    if charges is not None:
      charges = dict(zip(unit, charges))
    hypervalent = (len(unit) == 1 and problem is None and
      sigma[start] > neutral_valence(context.elements[start]))
    units.append(group_args(atoms=unit, charges=charges, problem=problem,
      tie=tie, totals=totals, hypervalent=hypervalent))
  return units

def _unit_solution(context, unit, joined, sigma):
  """_free_unit of a unit [i_seq], kept in context.free_solutions: joined
  {i_seq: its neighbours in the unit}, sigma {i_seq: its single bonds}."""
  unknown = [context.names[i].strip() for i in unit
             if context.elements[i] not in context.known_elements]
  if unknown:
    return (None, f"{' '.join(unknown)} of an unknown element",
            False, ())
  position = dict((i, k) for k, i in enumerate(unit))
  bonds = []
  for i in unit:
    for j in joined[i]:
      if i < j:
        bonds.append((position[i], position[j]))
  key = (tuple(context.elements[i] for i in unit),
         tuple(sigma[i] - len(joined[i]) for i in unit),
         tuple(sorted(bonds)),
         tuple(i in context.metal_bound for i in unit),
         tuple(context.given_charges.get(i) for i in unit),
         tuple(context.unpaired.get(i, 0) for i in unit))
  if key not in context.free_solutions:
    context.free_solutions[key] = _free_unit(*key)
  return context.free_solutions[key]

def _residue_labels(context):
  """{residue key: label}: name, chain, resseq and icode, the model id if
  any."""
  labels = {}
  for key, resname, i_seqs in context.residues:
    model_id, chain_id, resseq, icode = key[:4]
    label = f"{resname} {chain_id.strip()} {resseq.strip()}{icode.strip()}"
    if model_id.strip():
      label = f"model {model_id.strip()} {label}"
    labels[key] = label
  return labels

def _unit_label(context, labels, unit):
  """The residues and atom names of a unit of atoms, the first 40 atoms of
  a larger one."""
  parts = []
  for i in unit[:40]:
    label = labels[context.residue_key(i)]
    if not parts or parts[-1][0] != label:
      parts.append((label, []))
    parts[-1][1].append(context.names[i].strip())
  text = " / ".join(f"{label} {' '.join(names)}" for label, names in parts)
  if len(unit) > 40:
    text += f" and {len(unit) - 40} more atoms"
  return text

def _unit_difference(context, template, unit, drawn, solved, unsolved):
  """How the templates' total of a unit differs from that of its atoms and
  bonds alone, None where it does not (module docstring).

  template: formal_charges_templates.solve; unit: one of _free_charges;
  drawn {i_seq: charge}: the charges the templates have for its atoms;
  solved: they solved each of its residues; unsolved: _unsolved_atoms.
  """
  total = sum(drawn.values())
  if solved and unit.tie:
    # the model's H settle a tie the templates have a total of
    if (total in unit.totals and
        any(i in template.deprotonated for i in unit.atoms)):
      return None
    return (f"{total} from residue templates; from its atoms and bonds "
            f"alone, {unit.problem}")
  if unit.problem:
    return None
  own_total = sum(unit.charges.values())
  if total == own_total:
    return None
  if solved:
    if total in unit.totals:
      return None
  else:
    # a given charge that the template has on an atom without one
    others = [i for i in drawn
              if drawn[i] and i not in context.given_charges]
    if (len(drawn) < len(unit.atoms) or not others or
        any(i in unsolved for i in unit.atoms)):
      return None
  return (f"{total} from residue templates, {own_total} from its atoms and "
          f"bonds alone")

def _unsolved_atoms(context, n_h):
  """{i_seq} of the atoms of units without a solution (_free_charges) when
  no charge is given."""
  bare = copy.copy(context)
  bare.given_charges = {}
  result = set()
  for unit in _free_charges(bare, n_h):
    if unit.problem:
      result.update(unit.atoms)
  return result

def _consensus(context, n_h, template, units, labels, result):
  """The charges of method="consensus" (module docstring), unit by unit:
  template from formal_charges_templates.solve, units from _free_charges.
  Fills charges, problems, disagreements and unchecked of result
  (_solve)."""
  unsolved = set()
  if template.overruled:
    unsolved = _unsolved_atoms(context, n_h)
  stopped = set()
  for unit in units:
    keys = [context.residue_key(i) for i in unit.atoms]
    final = [k for k in keys if template.residues[k][2]]
    for k in final:
      if k not in stopped:
        stopped.add(k)
        result.problems.append(f"{labels[k]}: {template.residues[k][1]}")
    if final:
      continue
    drawn = {}
    for i in unit.atoms:
      known = (template.residues[context.residue_key(i)][0] or
               template.overruled)
      if i in known:
        drawn[i] = known[i]
    solved = all(template.residues[k][0] is not None for k in keys)
    radicals = " ".join(context.names[i].strip() for i in unit.atoms
                        if i in template.radicals)
    difference = _unit_difference(context, template, unit, drawn, solved,
                                  unsolved)
    if difference:
      difference = f"{_unit_label(context, labels, unit.atoms)}: {difference}"
      # residues that are their templates, with a total the atoms allow too or
      # of C, N and O only: these are the molecule's own formal charges
      if all(k in template.exact for k in keys) and (
          sum(drawn.values()) in unit.totals or
          all(context.elements[i] in ("C", "N", "O") for i in unit.atoms)):
        result.disagreements.append(difference)
      else:
        remedy = "its charges in specific_atom_charges"
        reason = ""
        if not context.neighbours.get(unit.atoms[0]):
          reason = "the model has no bonds on it: "
          remedy = f"it restraints, or {remedy}"
        if radicals:
          remedy = (f"the unpaired electron of {radicals} in "
            f"specific_atom_multiplicities, or {remedy}")
        result.problems.append(f"{difference} ({reason}give {remedy})")
        continue
    reasons = "; ".join(sorted(set(template.residues[k][1] for k in keys
                                   if template.residues[k][1])))
    if solved:
      charges = drawn
    elif not unit.problem:
      charges = unit.charges
    else:
      result.problems.append(f"{_unit_label(context, labels, unit.atoms)}: "
        f"{reasons}; from its atoms and bonds alone: {unit.problem}")
      continue
    result.charges.update(charges)
    total = sum(charges.values())
    if radicals:
      result.unchecked.append(f"{_unit_label(context, labels, unit.atoms)}: "
        f"{total} as a closed shell; its template has an unpaired electron "
        f"on {radicals} (specific_atom_multiplicities)")
    if reasons and (len(unit.atoms) > 1 or ((total or unit.hypervalent) and
        unit.atoms[0] not in context.given_charges)):
      result.unchecked.append(f"{_unit_label(context, labels, unit.atoms)}: "
        f"{total} from its atoms and bonds alone; {reasons}")

def _solve(context, method):
  """The charges of the model by method, as group_args: charges {i_seq:
  charge}, uncharged atoms among them, disagreements and unchecked as in
  model_charges; problems is empty (Sorry names the residues or atoms of the
  first ten)."""
  from libtbx import group_args
  from mmtbx.ligands import formal_charges_templates
  n_h = _hydrogen_parents(context)
  labels = _residue_labels(context)
  result = group_args(charges={}, problems=[], disagreements=[],
                      unchecked=[])
  if method != "template_free":
    template = formal_charges_templates.solve(context, n_h)
  if method == "templates":
    for key in sorted(template.residues):
      charges, problem, final = template.residues[key]
      if charges is None:
        result.problems.append(f"{labels[key]}: {problem}")
      else:
        result.charges.update(charges)
  else:
    units = _free_charges(context, n_h)
    if method == "consensus":
      _consensus(context, n_h, template, units, labels, result)
    else:
      for unit in units:
        if unit.problem:
          result.problems.append(
            f"{_unit_label(context, labels, unit.atoms)}: {unit.problem}")
        else:
          result.charges.update(unit.charges)
  if result.problems:
    shown = result.problems[:10]
    if len(result.problems) > 10:
      shown.append(f"{len(result.problems) - 10} more")
    raise Sorry(f"Formal charges of {', '.join(shown)}")
  result.charges.update(context.metal_charges)
  result.charges.update(context.hydron_charges)
  return result

def _place_unpaired_electrons(context, method):
  """Give the unpaired electron of each of context.radical_groups to the
  first of its atoms charged without it, by the first method, method
  before the others, that finds the charges (a radical's closed shells can
  tie); Sorry where none is charged."""
  charged = None
  for first in (method, "templates", "template_free"):
    try:
      charged = _solve(context, first).charges
    except Sorry:
      continue
    break
  if charged is None:
    return
  for selection, i_seqs in context.radical_groups:
    holders = [i for i in i_seqs if charged.get(i)]
    if not holders:
      raise Sorry(f"specific_atom_multiplicities: none of the "
        f"{len(i_seqs)} atoms of {selection!r} is charged without the "
        f"unpaired electron; select the atom that has it")
    context.unpaired[holders[0]] = 1

class model_charges(object):
  """Formal charges of a model.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    The model's hierarchy.
  charges : dict
    {i_seq: formal charge}; charges of 0 are left out of atom_charges.
  disagreements, unchecked : list
    As the attributes.

  Attributes
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    The model's hierarchy.
  atom_charges : dict
    {i_seq: formal charge} of the charged atoms.
  disagreements : list
    The units (residue, atom names, both totals) that are their templates,
    where the templates' charges were taken although the atoms and bonds
    alone give another total or tie. The other units where the templates
    decide (module docstring) are not listed.
  unchecked : list
    The units of several atoms, and the atoms by themselves that are charged
    or have more bonds than their lowest valence, unless their charge is given
    (residue, atom names, total, why the templates have no charges), where the
    charges are those of the atoms and bonds alone, with method="consensus".
    Check these totals: where a unit has two closed shells two electrons
    apart, they can be those of the wrong one (a conjugated dication or
    dianion is read as neutral, the N3 group of AT7, +1, as -1). Also the
    units whose template is a radical, charged as a closed shell (NO is -1).
  """

  def __init__(self, hierarchy, charges, disagreements, unchecked):
    self.hierarchy = hierarchy
    self.atom_charges = dict((i, q) for i, q in charges.items() if q)
    self.disagreements = disagreements
    self.unchecked = unchecked

  def get_total_charge(self):
    """Total formal charge of the model.

    Returns
    -------
    int
    """
    return sum(self.atom_charges.values())

def run(model, extra_sigma_bonds=None, specific_atom_charges=None,
        specific_atom_multiplicities=None, method="consensus"):
  """Formal charges of a processed model.

  Parameters
  ----------
  model : mmtbx.model.manager
    Model with a restraints manager, of one MODEL and one conformer: atoms
    of at most one altloc.
  extra_sigma_bonds : dict or None
    {i_seq: n}: n single bonds the model lacks (caps to place, bonds found
    by distance); an H with an entry is left out, its partner's entry
    standing for it. An S with four in a residue without a template is 0,
    not the +2 of a sulfate or sulfone: give its charge.
  specific_atom_charges : list or None
    Objects with atom_selection and charge: the charge of every atom
    selected; a selection of no atom is skipped.
  specific_atom_multiplicities : list or None
    Objects with atom_selection and multiplicity: 2 puts an unpaired
    electron on the selected atom, metals apart (Sorry where its given
    charge leaves it no closed shell), or, among several, on the first one
    charged without it, atoms of a given charge apart (Sorry where none
    is, or where all have a given charge); a selection of H only stops,
    and so do two entries that share an atom (H, metals and, in an entry of
    several atoms, atoms of a given charge apart); a selection of no atom is
    skipped; an entry of another multiplicity or without a selection is
    ignored.
  method : str
    "consensus" (the default), or "templates" or "template_free": one of
    the two solutions alone, without the check against the other and with
    nothing in unchecked (module docstring). They are for comparing the two,
    not for a model on which the default stops: "template_free" does not stop
    for a missing atom.

  Returns
  -------
  model_charges

  Raises
  ------
  Sorry
    For a model of several MODELs or with atoms of more than one altloc, a
    metal without a charge (attribute metals_without_charge), a
    specific_atom_charges entry without a selection or a charge, with a
    charge that is not an integer or on an H (that of a residue of H only
    may have +1 or -1), a multiplicity of 2 on H only or on several atoms
    all of a given charge or none of them charged, two such multiplicities
    that share an atom, an extra_sigma_bonds i_seq not in the model or with
    a negative number, an H without a bonded heavy atom, and where the
    method stops (module docstring).
  ValueError
    For an unknown method.
  """
  if method not in methods:
    raise ValueError(f"formal_charges.run: unknown method {method!r}")
  n_models = model.get_number_of_models()
  if n_models > 1:
    raise Sorry(f"Formal charges: the model has {n_models} MODELs. A charge "
      f"is that of one MODEL: give a model of one.")
  hierarchy = model.get_hierarchy()
  altlocs = sorted(a for a in hierarchy.altloc_indices().keys() if a.strip())
  if len(altlocs) > 1:
    raise Sorry(f"Formal charges: the model has atoms of altlocs "
      f"{', '.join(altlocs)}. A charge is that of one conformer: give the "
      f"model of one (mmtbx.model.conformers.conformer_models makes them).")
  context = _model_context(model, extra_sigma_bonds, specific_atom_charges,
                           specific_atom_multiplicities)
  if context.radical_groups:
    _place_unpaired_electrons(context, method)
  result = _solve(context, method)
  return model_charges(hierarchy, result.charges, result.disagreements,
                       result.unchecked)
