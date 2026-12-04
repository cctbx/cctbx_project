"""
Formal charges of a model: the net charge a QM calculation of its atoms
takes.

The charges are those of the model's atoms as a closed shell; no H, atoms
or charges are assumed. Two methods find them, each stopping with Sorry
on what it cannot solve:
  - templates (formal_charges_templates): each residue against a template
    of its chemistry, the model's H and bonds setting its protonation;
  - template_free: units of atoms joined by bonds, split at every C with
    four single bonds, each taking the closed shell of its atoms, H and
    bonds with the fewest charged atoms (_free_unit).
method="consensus", the default, runs both and compares each unit's
total. It stops where both fail and, for specific_atom_charges to
settle, where two closed shells of the atoms tie or the totals differ,
unless the atoms chose theirs over the templates' by aromatic atoms
alone. It also stops where the templates stop on a C that lacks a bond
or on the H of two atoms that make two protonations or a reduction,
unless specific_atom_charges gives the charge of that C or of one of the
two; on a residue without H whose template has H on a C; and on a residue
without a template, H or extra_sigma_bonds that has a C, unless
specific_atom_charges gives the charge of each of its atoms. Otherwise it
takes the templates' charges, or the atoms' where only they have some.

Bonds are those of capping.bond_table(covalent_only=True): a bond to a
symmetry copy counts only where the two atoms are at bonding distance in
the model too (a special position). H count per conformer
(conformer_selections) and by site: an H and a D of one atom and site
name (HZ1, DZ1) count once while their occupancies sum to about the
atom's (_site_count). A metal takes its charge from
specific_atom_charges, the charge column or default_metal_charges, in
that order, else stops; a residue of unbonded H (D8U) from
specific_atom_charges, the charge column or its CCD entry.
"""
from libtbx.utils import Sorry

# metals of one common oxidation state (electrons.default_metal_charges,
# of the legacy engine, also has Cu)
default_metal_charges = {
  "LI": 1, "NA": 1, "K": 1, "RB": 1, "CS": 1,
  "BE": 2, "MG": 2, "CA": 2, "SR": 2, "BA": 2,
  "ZN": 2, "CD": 2,
  "AL": 3,
  }

hydrogen_elements = ("H", "D")

# an H the restraints bond to no atom belongs to the nearest heavy atom of
# its residue within this distance (A)
_h_parent_distance = 1.3

# search steps of a unit before it is a problem (_unit_search)
_unit_search_steps = 200000

methods = ("consensus", "templates", "template_free")

def valence_charge(element, valence, metal_bound=False):
  """Formal charge of an atom with this many bond orders, or None.

  The charge of least size, up to 2 (4 bonded to a metal), at which RDKit
  allows the valence (allowed_valence). Where +q and -q both do, an
  atom bonded to a metal takes -q, a C None, any other atom +q above its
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
  if allowed_valence(element, valence, 0):
    return 0
  sizes = (1, 2)
  if metal_bound:
    sizes = (1, 2, 3, 4)
  for size in sizes:
    plus = allowed_valence(element, valence, size)
    minus = allowed_valence(element, valence, -size)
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

def allowed_valence(element, valence, charge):
  """True if RDKit allows the valence at the charge (Z - charge does).

  Parameters
  ----------
  element : str
    Element symbol.
  valence : int
    Sum of the orders of the atom's bonds, H included.
  charge : int
    Formal charge.

  Returns
  -------
  bool
  """
  from rdkit import Chem
  table = Chem.GetPeriodicTable()
  z = table.GetAtomicNumber(element.capitalize()) - charge
  return 0 < z and valence in list(table.GetValenceList(z))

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
  from rdkit import Chem
  table = Chem.GetPeriodicTable()
  return list(table.GetValenceList(element.capitalize()))[0]

def is_element(symbol):
  """Whether RDKit knows an element symbol.

  Parameters
  ----------
  symbol : str
    Element symbol, any case.

  Returns
  -------
  bool
  """
  from rdkit import Chem, rdBase
  with rdBase.BlockLogs():
    try:
      Chem.GetPeriodicTable().GetAtomicNumber(symbol.capitalize())
    except RuntimeError:
      return False
  return True

def _residues(hierarchy, bonded):
  """[(key, [(atom group, [i_seq])])] per residue in hierarchy order.

  A residue group joins the one before it in its chain (one residue under
  two names) when it has the same resseq and icode, only altlocs the one
  before lacks, and a bond to it. key: (model id, chain id, resseq, icode,
  index in the list); i_seq: position in hierarchy.atoms(); bonded:
  {i_seq: bonded i_seqs}.
  """
  result = []
  offset = 0
  for model in hierarchy.models():
    for chain in model.chains():
      previous = None
      for residue_group in chain.residue_groups():
        groups = []
        for ag in residue_group.atom_groups():
          size = ag.atoms_size()
          groups.append((ag, list(range(offset, offset + size))))
          offset += size
        label = (residue_group.resseq, residue_group.icode)
        altlocs = [ag.altloc.strip() for ag, i_seqs in groups]
        joins = (label == previous and "" not in altlocs and
          not set(altlocs) & set(ag.altloc.strip()
                                 for ag, i_seqs in result[-1][1]))
        if joins:
          before = set()
          for ag, i_seqs in result[-1][1]:
            before.update(i_seqs)
          joins = False
          for ag, i_seqs in groups:
            for i in i_seqs:
              if before.intersection(bonded.get(i, ())):
                joins = True
        if not joins:
          result.append(((model.id, chain.id) + label + (len(result),), []))
        result[-1][1].extend(groups)
        previous = label
  return result

def conformer_selections(hierarchy, bonded, extra_sigma=None):
  """Atoms of each conformer of a model with alternate conformations.

  Conformer X holds the atoms without an altloc and those of altloc X. A
  residue (_residues) whose altloc heavy atoms have no altloc X joins
  conformer X with the first of their altlocs when it has atoms without
  an altloc, a bond to another residue or an extra_sigma entry; otherwise
  (an ion, a water) it stays in the conformers of its altlocs. An H of an
  altloc no heavy atom of its residue has is a copy of a site
  (hd_exchange.normalized_name) of the atom without an altloc it is
  bonded to or, unbonded, of the nearest such atom of its residue within
  _h_parent_distance; the conformers without a copy of a site with copies
  in two altlocs or more take its first copy.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
  bonded : dict
    {i_seq: bonded i_seqs}.
  extra_sigma : dict or None
    {i_seq: n} of extra_sigma_bonds.

  Returns
  -------
  list
    [(altloc, flex.bool selection)] in altloc order; empty without altlocs.
  """
  from scitbx.array_family import flex
  from mmtbx.hydrogens import hd_exchange
  altloc_indices = hierarchy.altloc_indices()
  altlocs = sorted(a for a in altloc_indices.keys() if a.strip())
  if not altlocs:
    return []
  atoms = hierarchy.atoms()
  n = atoms.size()
  xyz = atoms.extract_xyz()
  names = list(atoms.extract_name())
  is_h = [e.strip().upper() in hydrogen_elements
          for e in atoms.extract_element()]
  residues = _residues(hierarchy, bonded)
  altloc_of = [""] * n
  for key, groups in residues:
    for ag, i_seqs in groups:
      for i in i_seqs:
        altloc_of[i] = ag.altloc.strip()
  blank = altloc_indices.get('', flex.size_t())
  inherited = []
  h_sites = []
  for key, groups in residues:
    own = set()
    for ag, i_seqs in groups:
      if ag.altloc.strip() and not all(is_h[i] for i in i_seqs):
        own.add(ag.altloc)
    own = sorted(own)
    members = set()
    for ag, i_seqs in groups:
      members.update(i_seqs)
    linked = any(not ag.altloc.strip() for ag, i_seqs in groups)
    for i in members:
      if (not members.issuperset(bonded.get(i, ())) or
          (extra_sigma or {}).get(i)):
        linked = True
    if own and linked:
      inherited.append((own, [i_seqs for ag, i_seqs in groups
                              if ag.altloc == own[0]]))
    sites = {}
    for ag, i_seqs in groups:
      if not ag.altloc.strip() or ag.altloc in own:
        continue
      for h in i_seqs:
        parents = sorted(p for p in bonded.get(h, ())
                         if not is_h[p] and not altloc_of[p])
        if not parents and not bonded.get(h):
          blank_heavy = sorted(i for i in members
                               if not is_h[i] and not altloc_of[i])
          if blank_heavy:
            parent, distance = _nearest(xyz, h, blank_heavy)
            if distance < _h_parent_distance:
              parents = [parent]
        if not parents:
          continue
        site = (parents[0], hd_exchange.normalized_name(atoms[h]))
        if site not in sites:
          sites[site] = []
        sites[site].append((ag.altloc, h))
    for site, copies in sorted(sites.items()):
      present = set(a for a, i in copies)
      if len(present) > 1:
        h_sites.append((present, sorted(copies)[0][1]))
  result = []
  for altloc in altlocs:
    selection = flex.bool(n, False)
    selection.set_selected(blank, True)
    selection.set_selected(altloc_indices[altloc], True)
    for own, i_seq_lists in inherited:
      if altloc in own: continue
      for i_seqs in i_seq_lists:
        selection.set_selected(flex.size_t(i_seqs), True)
    for present, i_seq in h_sites:
      if altloc not in present:
        selection[i_seq] = True
    result.append((altloc, selection))
  return result

class _model_context(object):
  """What every conformer of a processed model shares.

  residues: [(key, [(altloc, resname, [i_seq])])] per residue (_residues);
  residue_of[i_seq] the index of an atom's residue in it; unpaired and
  radical_groups as _unpaired_electrons gives them. The solvers keep their
  caches here: library and template_solutions (formal_charges_templates),
  free_solutions (the _free_unit results _free_charges keeps).
  """

  def __init__(self, model, extra_sigma_bonds, specific_atom_charges,
               specific_atom_multiplicities):
    from cctbx.eltbx.chemical_elements import metals_upper_set
    from mmtbx.hydrogens import capping
    hierarchy = model.get_hierarchy()
    self.atoms = hierarchy.atoms()
    self.size = self.atoms.size()
    self.sites = self.atoms.extract_xyz()
    metals = metals_upper_set()
    self.names = list(self.atoms.extract_name())
    self.occupancies = list(self.atoms.extract_occ())
    self.elements = [e.strip().upper() for e in self.atoms.extract_element()]
    self.is_h = [e in hydrogen_elements for e in self.elements]
    self.is_metal = [e in metals for e in self.elements]
    self.neighbours = capping.bond_table(model, covalent_only=True)
    self.mon_lib_srv = model.get_mon_lib_srv()
    self.library = None
    self.template_solutions = {}
    self.free_solutions = {}
    self.extra_sigma = dict(extra_sigma_bonds or {})
    for i_seq in self.extra_sigma:
      if not 0 <= i_seq < self.size:
        raise Sorry(f"extra_sigma_bonds: no atom with i_seq {i_seq} in the "
          f"model ({self.size} atoms)")
    self.metal_charges, self.given_charges = _given_charges(hierarchy,
      self.is_metal, specific_atom_charges)
    self.unpaired, self.radical_groups = _unpaired_electrons(hierarchy,
      self.is_metal, self.given_charges, specific_atom_multiplicities)
    self.residues = []
    self.residue_of = [None] * self.size
    for key, groups in _residues(hierarchy, self.neighbours):
      entry = []
      for ag, i_seqs in groups:
        entry.append((ag.altloc.strip(), ag.resname.strip(), i_seqs))
        for i_seq in i_seqs:
          self.residue_of[i_seq] = len(self.residues)
      self.residues.append((key, entry))
    self.hydron_charges = _hydron_charges(self)
    for i_seq in sorted(self.given_charges):
      if self.is_h[i_seq] and i_seq not in self.hydron_charges:
        raise Sorry(f"specific_atom_charges: {self.atoms[i_seq].id_str()} is "
          f"an H bonded to an atom, whose charge it is")
    self.metal_bound = _metal_bound_atoms(self)

def _hydron_charges(context):
  """{i_seq: +1 or -1} of the H of residues of unbonded H only (D8U)."""
  from mmtbx.chemical_components import get_cif_dictionary, is_code
  from mmtbx.monomer_library.cif_types import formal_charge_and_problem
  result = {}
  for key, groups in context.residues:
    lone_h = True
    for altloc, resname, ii in groups:
      for i in ii:
        if not context.is_h[i] or any(not context.is_h[j]
                                      for j in context.neighbours.get(i, ())):
          lone_h = False
    if not lone_h:
      continue
    for altloc, resname, ii in groups:
      ccd = {}
      cif = None
      if is_code(resname):
        cif = get_cif_dictionary(resname)
      if cif:
        atoms = cif.get("_chem_comp_atom", [])
        if all(a.type_symbol.strip().upper() in hydrogen_elements
               for a in atoms):
          for a in atoms:
            ccd[a.atom_id] = formal_charge_and_problem(a.charge)[0]
      for i in ii:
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
    if item.charge is None:
      raise Sorry(f"specific_atom_charges: no charge for "
        f"{item.atom_selection}")
    for i_seq in cache.selection(item.atom_selection).iselection():
      specific[i_seq] = item.charge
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

def _unpaired_electrons(hierarchy, is_metal, given,
                        specific_atom_multiplicities):
  """({i_seq: 1}, [[i_seq]]): the atoms a multiplicity of 2 selects, alone
  or several (run, specific_atom_multiplicities)."""
  cache = hierarchy.atom_selection_cache()
  unpaired, groups = {}, []
  for item in specific_atom_multiplicities or []:
    if item.multiplicity != 2 or item.atom_selection is None:
      continue
    selected = [i for i in cache.selection(item.atom_selection).iselection()
                if not is_metal[i] and i not in given]
    if len(selected) == 1:
      unpaired[selected[0]] = 1
    elif selected:
      groups.append(selected)
  return unpaired, groups

def _nearest(sites, i_seq, candidates):
  """(candidate nearest to atom i_seq, its distance); candidates sorted."""
  from scitbx.array_family import flex
  distances = (sites.select(flex.size_t(candidates)) - sites[i_seq]).norms()
  k = flex.min_index(distances)
  return candidates[k], distances[k]

def _site_count(context, parent, i_seqs):
  """Number of H sites of the H i_seqs of atom parent: the H and D of one
  site name (hd_exchange.normalized_name) count their summed occupancy
  over the atom's, rounded, at least 1 and at most their number."""
  from mmtbx.hydrogens import hd_exchange
  unit = context.occupancies[parent]
  if unit <= 0:
    unit = 1.0
  sites = {}
  for i in i_seqs:
    site = hd_exchange.normalized_name(context.atoms[i])
    if site not in sites:
      sites[site] = []
    sites[site].append(i)
  count = 0
  for members in sites.values():
    occupancy = sum(context.occupancies[i] for i in members) / unit
    count += min(len(members), max(1, int(occupancy + 0.5)))
  return count

def _hydrogen_parents(context, selected):
  """{heavy i_seq: number of H sites} of a conformer.

  An H belongs to the nearest non-metal heavy atom bonded to it if within
  3 A, else to the nearest one of its residue within _h_parent_distance,
  else Sorry. Hydrons and H with an extra_sigma_bonds entry are skipped.
  """
  sites = context.sites
  is_h, is_metal = context.is_h, context.is_metal
  bonded_h = {}
  orphans = []
  for i_seq in range(context.size):
    if (not is_h[i_seq] or not selected[i_seq] or
        i_seq in context.hydron_charges or context.extra_sigma.get(i_seq)):
      continue
    partners = sorted(j for j in context.neighbours.get(i_seq, ())
                      if selected[j] and not is_h[j] and not is_metal[j])
    if partners and _nearest(sites, i_seq, partners)[1] > 3.0:
      partners = []
    if not partners:
      key, groups = context.residues[context.residue_of[i_seq]]
      candidates = []
      for altloc, resname, i_seqs in groups:
        candidates.extend(j for j in i_seqs
                          if selected[j] and not is_h[j] and not is_metal[j])
      if candidates:
        parent, distance = _nearest(sites, i_seq, sorted(candidates))
        if distance < _h_parent_distance:
          partners = [parent]
    if not partners:
      orphans.append(context.atoms[i_seq].id_str())
      continue
    parent = _nearest(sites, i_seq, partners)[0]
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
  distance in the same model (reduce_hydrogen.metal_contact_pairs)."""
  from mmtbx.hydrogens import capping, reduce_hydrogen
  known = set(e for e in set(context.elements) if is_element(e))
  result = set()
  metals, ligands = [], []
  for i in range(context.size):
    if context.is_metal[i]:
      metals.append(i)
      for j in context.neighbours.get(i, ()):
        if not context.is_metal[j]:
          result.add(j)
    elif (not context.is_h[i] and context.elements[i] != "C" and
          context.elements[i] in known):
      ligands.append(i)
  model_of = [context.residues[k][0][0] for k in context.residue_of]
  for j, m, rt in reduce_hydrogen.metal_contact_pairs(context.sites,
      context.elements, ligands, metals, None, model_index=model_of,
      window=(-float("inf"), capping.GUESS_BOND_TOLERANCE)):
    result.add(j)
  return result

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
    if order == "aromatic":
      mol.GetAtomWithIdx(k).SetIsAromatic(True)
      mol.GetAtomWithIdx(l).SetIsAromatic(True)
      mol.GetBondBetweenAtoms(k, l).SetIsAromatic(True)
  return mol

def _aromatic_atoms(elements, caps, bonds, charges, pi, unpaired):
  """Number of atoms RDKit perceives as aromatic in a structure of a unit
  (_free_unit), 0 when it rejects the structure."""
  from rdkit import Chem, rdBase
  atoms = []
  for k, e in enumerate(elements):
    atoms.append((e, charges[k], caps[k], unpaired[k]))
  mol = molecule(atoms, [(k, l, pi[(k, l)] + 1) for k, l in bonds])
  with rdBase.BlockLogs():
    try:
      Chem.SanitizeMol(mol)
    except Exception:
      return 0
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
  counting metal-bound anions and fixed charges. Between totals that tie:
  on a unit bonded to a metal the most aromatic atoms (a porphyrin with
  two N-), then the total nearest 0 (nitro N+ O-, not N O- O-), then the
  fewest cations with fewer neighbours than their neutral valence (an
  imidazolide N-, not an N+ of two double bonds). No closed shell, a
  search past _unit_search_steps and totals still tied (a protonation or
  a reduction) are problems.

  Returns (charge per atom, None, False, alternatives), alternatives the
  tied totals that lost on aromatic atoms (a guess the consensus checks
  against the templates), or (None, problem, tie, ()), tie True for
  totals still tied.
  """
  n = len(elements)
  if n == 1:
    valence = caps[0] + unpaired[0]
    if fixed[0] is not None:
      if allowed_valence(elements[0], valence, fixed[0]):
        return (fixed[0],), None, False, ()
      return (None, "no closed shell at its charge in specific_atom_charges",
              False, ())
    q = valence_charge(elements[0], valence, metal_bound[0])
    if q is None:
      return None, "no closed shell", False, ()
    return (q,), None, False, ()
  neighbours = [[] for k in range(n)]
  for k, l in bonds:
    neighbours[k].append(l)
    neighbours[l].append(k)
  options = _unit_options(elements, caps, neighbours, metal_bound, fixed,
                          unpaired)
  if not all(options):
    return None, "no closed shell", False, ()
  uncounted = any(metal_bound) or any(q is not None for q in fixed)
  best = _unit_search(neighbours, options, uncounted).run()
  if best is None:
    return None, "search too large", False, ()
  if not best:
    return None, "no closed shell", False, ()
  return _unit_choice(elements, caps, bonds, metal_bound, unpaired, best)

def _unit_options(elements, caps, neighbours, metal_bound, fixed, unpaired):
  """Per atom of a unit, its sorted states [(counted, short, charge, pi
  bonds)]: each charge it may take, at each valence RDKit allows at that
  charge whose pi bonds (valence less unpaired electrons and single bonds)
  its bonds in the unit can hold, 2 each. counted: 1 for a charge that
  counts (_free_unit); short: 1 for a cation with fewer neighbours than
  its neutral valence."""
  from rdkit import Chem
  table = Chem.GetPeriodicTable()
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
    z0 = table.GetAtomicNumber(e.capitalize())
    found = []
    for q in charges:
      if z0 - q < 1:
        continue
      for v in table.GetValenceList(z0 - q):
        pi = v - unpaired[k] - sigma
        if v < 0 or pi < 0 or pi > 2 * len(neighbours[k]):
          continue
        counted = 0
        if q and fixed[k] is None and not (metal_bound[k] and q < 0):
          counted = 1
        short = int(q > 0 and sigma < neutral_valence(e))
        found.append((counted, short, q, pi))
    options.append(sorted(set(found)))
  return options

class _search_too_large(Exception):
  """A unit search past _unit_search_steps (_unit_search)."""

class _unit_search(object):
  """Depth-first search for the closed shells of a unit (_free_unit).

  Atoms are visited in breadth-first order; each takes an option
  (_unit_options) and puts the pi bonds it still needs on its bonds to
  later atoms, 0 to 2 each. Branches with more counted charges than the
  best so far are cut; unless uncounted (a metal-bound atom or a given
  charge in the unit), a structure without charges ends the search.
  """

  def __init__(self, neighbours, options, uncounted):
    n = len(options)
    self.options = options
    self.uncounted = uncounted
    self.most = []
    for k in range(n):
      self.most.append(max([o[3] for o in options[k]]))
    self.order = []
    seen = set()
    for root in range(n):
      if root in seen: continue
      seen.add(root)
      self.order.append(root)
      k = len(self.order) - 1
      while k < len(self.order):
        for l in neighbours[self.order[k]]:
          if l not in seen:
            seen.add(l)
            self.order.append(l)
        k += 1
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

  def spread(self, atoms, need):
    """Ways to put need pi bonds on the bonds to atoms, 0 to 2 each."""
    if need == 0:
      yield (0,) * len(atoms)
      return
    if not atoms:
      return
    l = atoms[0]
    for p in range(min(2, need, self.most[l] - self.received[l]), -1, -1):
      for rest in self.spread(atoms[1:], need - p):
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
      if self.fewest is None or count < self.fewest:
        self.fewest = count
      return
    k = self.order[i]
    later = self.later[k]
    for option in self.options[k]:
      need = option[3] - self.received[k]
      if need < 0:
        continue
      self.chosen[k] = option
      for ps in self.spread(later, need):
        for l, p in zip(later, ps):
          self.received[l] += p
          self.pi_bonds[(min(k, l), max(k, l))] = p
        self.search(i + 1, count + option[0])
        for l, p in zip(later, ps):
          self.received[l] -= p
        if (not self.uncounted and 0 in self.best and
            self.best[0][0] == (0, 0)):
          return
      self.chosen[k] = None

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
            f"protonation or a reduction)", True, ())
  # the totals the aromatic atoms alone chose between: a guess
  alternatives = tuple(t for t in tied[1:] if aromatic[t] != aromatic[tied[0]])
  return best[tied[0]][1], None, False, alternatives

def _free_charges(context, selected, n_h):
  """Charges of the heavy atoms of a conformer from its bonds and H alone.

  A C with four single bonds, no unpaired electron and no given charge is
  0; the other heavy atoms, metals apart, form units joined by bonds, each
  solved by _free_unit (cached). Returns ({i_seq: charge}, {i_seq:
  (problem, tie)}, units as [[i_seq]], {i_seq: alternatives of its unit}).
  """
  is_h, is_metal = context.is_h, context.is_metal
  heavy = [i for i in range(context.size)
           if selected[i] and not is_h[i] and not is_metal[i]]
  inside = set(heavy)
  links, sigma = {}, {}
  for i in heavy:
    links[i] = sorted(j for j in context.neighbours.get(i, ()) if j in inside)
    sigma[i] = n_h.get(i, 0) + context.extra_sigma.get(i, 0) + len(links[i])
  known = dict((e, is_element(e)) for e in set(context.elements))
  charges, problems, units, alternatives = {}, {}, [], {}
  seen = set()
  for i in heavy:
    if (context.elements[i] == "C" and sigma[i] == 4 and
        i not in context.given_charges and not context.unpaired.get(i)):
      charges[i] = 0
      seen.add(i)
  for start in heavy:
    if start in seen: continue
    unit = [start]
    seen.add(start)
    k = 0
    while k < len(unit):
      for j in links[unit[k]]:
        if j not in seen:
          seen.add(j)
          unit.append(j)
      k += 1
    unit.sort()
    units.append(unit)
    unknown = [context.names[i].strip() for i in unit
               if not known[context.elements[i]]]
    if unknown:
      for i in unit:
        problems[i] = (f"{' '.join(unknown)} of an element RDKit does not "
                       f"know", False)
      continue
    local = dict((i, k) for k, i in enumerate(unit))
    bonds, caps = [], []
    for i in unit:
      inside_unit = [j for j in links[i] if j in local]
      caps.append(sigma[i] - len(inside_unit))
      for j in inside_unit:
        if i < j:
          bonds.append((local[i], local[j]))
    bonds, caps = tuple(sorted(bonds)), tuple(caps)
    key = (tuple(context.elements[i] for i in unit), caps, bonds,
           tuple(i in context.metal_bound for i in unit),
           tuple(context.given_charges.get(i) for i in unit),
           tuple(context.unpaired.get(i, 0) for i in unit))
    if key not in context.free_solutions:
      context.free_solutions[key] = _free_unit(*key)
    unit_charges, problem, tie, others = context.free_solutions[key]
    for k, i in enumerate(unit):
      if problem:
        problems[i] = (problem, tie)
      else:
        charges[i] = unit_charges[k]
      if others:
        alternatives[i] = others
  return charges, problems, units, alternatives

def _conformer_labels(context, selected):
  """{residue key: label} of the residues with atoms in a conformer: name
  (of its altloc where it has one), chain, resseq and icode, the model id
  if any."""
  labels = {}
  for key, groups in context.residues:
    resname, present = None, False
    for altloc, group_resname, i_seqs in groups:
      chosen = any(selected[i] for i in i_seqs)
      if chosen:
        present = True
      if altloc and chosen and resname is None:
        resname = group_resname
    if present:
      model_id, chain_id, resseq, icode = key[:4]
      label = (f"{resname or groups[0][1]} {chain_id.strip()} "
               f"{resseq.strip()}{icode.strip()}")
      if model_id.strip():
        label = f"model {model_id.strip()} {label}"
      labels[key] = label
  return labels

def _unit_label(context, labels, unit):
  """The residues and atom names of a unit of atoms, the first 40 atoms of
  a larger one."""
  parts = []
  for i in unit[:40]:
    label = labels[context.residues[context.residue_of[i]][0]]
    if not parts or parts[-1][0] != label:
      parts.append((label, []))
    parts[-1][1].append(context.names[i].strip())
  text = " / ".join(f"{label} {' '.join(names)}" for label, names in parts)
  if len(unit) > 40:
    text += f" and {len(unit) - 40} more atoms"
  return text

def _conformer_charges(context, selected, n_h, method, labels):
  """({i_seq: charge}, [problem]) of the heavy atoms of a conformer that
  are not metals, by method; consensus as the module docstring states,
  unit by unit. A problem names its residue or atoms."""
  template = free = None
  if method != "template_free":
    from mmtbx.ligands import formal_charges_templates
    template = formal_charges_templates.solve(context, selected, n_h)
  if method != "templates":
    free = _free_charges(context, selected, n_h)
  charges, problems = {}, []
  if free is None:
    for key in sorted(template):
      residue_charges, problem, final = template[key]
      if residue_charges is None:
        problems.append(f"{labels[key]}: {problem}")
      else:
        charges.update(residue_charges)
    return charges, problems
  free_charges, free_problems, units, alternatives = free
  if template is None:
    for unit in units:
      problem = [free_problems[i][0] for i in unit if i in free_problems]
      if problem:
        problems.append(f"{_unit_label(context, labels, unit)}: {problem[0]}")
    return free_charges, problems
  def key_of(i):
    return context.residues[context.residue_of[i]][0]
  in_units = set()
  for unit in units:
    in_units.update(unit)
  saturated = [[i] for i in sorted(free_charges) if i not in in_units]
  stopped = set()
  for unit in units + saturated:
    keys = []
    for i in unit:
      if key_of(i) not in keys:
        keys.append(key_of(i))
    final = [k for k in keys if template[k][2]]
    if final:
      for k in final:
        if k not in stopped:
          stopped.add(k)
          problems.append(f"{labels[k]}: {template[k][1]}")
      continue
    by_templates = all(template[k][0] is not None for k in keys)
    free_problem = [free_problems[i] for i in unit if i in free_problems]
    if by_templates and free_problem and free_problem[0][1]:
      t = sum(template[key_of(i)][0][i] for i in unit)
      problems.append(f"{_unit_label(context, labels, unit)}: {t} from "
        f"residue templates; from its atoms and bonds alone, "
        f"{free_problem[0][0]} (give its charges in specific_atom_charges)")
      continue
    if by_templates and not free_problem:
      t = sum(template[key_of(i)][0][i] for i in unit)
      f = sum(free_charges[i] for i in unit)
      if t != f and t not in alternatives.get(unit[0], ()):
        problems.append(f"{_unit_label(context, labels, unit)}: {t} from "
          f"residue templates, {f} from its atoms and bonds alone (give its "
          f"charges in specific_atom_charges)")
        continue
    if by_templates:
      for i in unit:
        charges[i] = template[key_of(i)][0][i]
    elif not free_problem:
      for i in unit:
        charges[i] = free_charges[i]
    else:
      reasons = sorted(set(template[k][1] for k in keys
                           if template[k][0] is None))
      problems.append(f"{_unit_label(context, labels, unit)}: "
        f"{'; '.join(reasons)}; from its atoms and bonds alone: "
        f"{free_problem[0][0]}")
  return charges, problems

def _solve_conformer(context, selected, method):
  """Charges of one conformer (selected[i_seq] True for its atoms).

  The solution's charges hold every heavy atom and ion of the conformer,
  uncharged ones too."""
  from libtbx import group_args
  n_h = _hydrogen_parents(context, selected)
  labels = _conformer_labels(context, selected)
  charges, problems = _conformer_charges(context, selected, n_h, method,
                                         labels)
  if problems:
    shown = problems[:10]
    if len(problems) > 10:
      shown.append(f"{len(problems) - 10} more")
    raise Sorry(f"Formal charges of {', '.join(shown)}")
  residue_charges = {}
  for i_seq, q in charges.items():
    key = context.residues[context.residue_of[i_seq]][0]
    residue_charges[key] = residue_charges.get(key, 0) + q
  ions = list(context.metal_charges.items())
  ions.extend(context.hydron_charges.items())
  for i_seq, charge in sorted(ions):
    if selected[i_seq]:
      key, groups = context.residues[context.residue_of[i_seq]]
      charges[i_seq] = charge
      residue_charges[key] = residue_charges.get(key, 0) + charge
  return group_args(charges=charges, residue_charges=residue_charges,
    labels=labels, total=sum(charges.values()))

class model_charges(object):
  """Formal charges of a model, per conformer.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    The model's hierarchy.
  solutions : list
    [(altloc, solution)] per conformer, altloc blank for a model without
    altlocs; solution: group_args(charges, residue_charges, labels, total)
    of _solve_conformer.

  Attributes
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    The model's hierarchy.
  atom_charges : dict
    {i_seq: formal charge} of the charged atoms, from the first conformer that
    has the atom.
  conformers : dict
    {altloc: solution} of a model with alternate conformations, else empty.
  """

  def __init__(self, hierarchy, solutions):
    self.hierarchy = hierarchy
    self._solutions = solutions
    self.conformers = dict((a, s) for a, s in solutions if a)
    self.atom_charges = {}
    seen = set()
    for altloc, solution in solutions:
      for i_seq, charge in solution.charges.items():
        if i_seq in seen: continue
        seen.add(i_seq)
        if charge:
          self.atom_charges[i_seq] = charge

  def get_conformer_charges(self):
    """Total charge of each conformer.

    Returns
    -------
    dict
      {altloc: total charge}; empty without altlocs.
    """
    return dict((a, s.total) for a, s in self.conformers.items())

  def get_conformer_charge_differences(self):
    """The residues whose charge differs between the conformers.

    Returns
    -------
    list
      [(label, {altloc: charge})] in residue order; charge None where the
      conformer has no atoms of the residue, which counts as 0 (a water in
      one conformer only is no difference).
    """
    labels = {}
    for altloc, solution in sorted(self.conformers.items()):
      for key in solution.residue_charges:
        if key not in labels:
          labels[key] = solution.labels[key]
    result = []
    for key in sorted(labels):
      charges = dict((a, s.residue_charges.get(key))
                     for a, s in self.conformers.items())
      if len(set(q or 0 for q in charges.values())) > 1:
        result.append((labels[key], charges))
    return result

  def get_total_charge(self):
    """Total formal charge of the model.

    Returns
    -------
    int

    Raises
    ------
    Sorry
      When the conformers differ (attribute conformer_charge_mismatch).
    """
    totals = sorted(set(s.total for a, s in self._solutions))
    if len(totals) == 1:
      return totals[0]
    charges = self.get_conformer_charges()
    differences = self.get_conformer_charge_differences()
    shown = []
    for label, residue in differences[:10]:
      values = ", ".join(f"{a}: {c}" for a, c in sorted(residue.items()))
      shown.append(f"{label} ({values})")
    if len(differences) > 10:
      shown.append(f"{len(differences) - 10} more")
    totals_text = ", ".join(f"{a}: {charges[a]}" for a in sorted(charges))
    e = Sorry(f"The alternate conformations have different total charges "
      f"({totals_text}). The charge of the model is the charge of one "
      f"conformer; check the protonation of the residues with altlocs.\n"
      f"Residues whose charge differs between the conformers: "
      f"{'; '.join(shown)}")
    e.conformer_charge_mismatch = True
    raise e

def run(model, extra_sigma_bonds=None, specific_atom_charges=None,
        specific_atom_multiplicities=None, method="consensus"):
  """Formal charges of a processed model.

  Parameters
  ----------
  model : mmtbx.model.manager
    Model with a restraints manager.
  extra_sigma_bonds : dict or None
    {i_seq: n}: n bonds the model lacks (caps to place, bonds found by
    distance); an H with an entry is left out, its partner's entry
    standing for it.
  specific_atom_charges : list or None
    Objects with atom_selection and charge: the charge of every atom
    selected; a selection of no atom is skipped.
  specific_atom_multiplicities : list or None
    Objects with atom_selection and multiplicity: 2 puts an unpaired
    electron on the selected atom, metals and atoms of a given charge
    apart, or, among several, on the first one charged without it; other
    multiplicities are ignored.
  method : str
    "consensus" (the default), "templates" or "template_free" (module
    docstring).

  Returns
  -------
  model_charges

  Raises
  ------
  Sorry
    For a metal without a charge (attribute metals_without_charge), a
    specific_atom_charges entry without a charge or on an H other than an
    unbonded one of charge +1 or -1, an extra_sigma_bonds i_seq not in the
    model, an H without a bonded heavy atom, and where the method stops
    (module docstring).
  ValueError
    For an unknown method.
  """
  if method not in methods:
    raise ValueError(f"formal_charges.run: unknown method {method!r}")
  context = _model_context(model, extra_sigma_bonds, specific_atom_charges,
                           specific_atom_multiplicities)
  hierarchy = model.get_hierarchy()
  selections = conformer_selections(hierarchy, context.neighbours,
                                    context.extra_sigma)
  conformers = [(a, list(s)) for a, s in selections]
  if not conformers:
    conformers.append(("", [True] * context.size))
  if context.radical_groups:
    # the charged atoms without the unpaired electrons, by the first method
    # that finds them (a radical's closed shells can tie)
    charged = {}
    for first in [method] + [m for m in ("templates", "template_free")
                             if m != method]:
      try:
        found = []
        for altloc, selected in conformers:
          found.append((altloc, _solve_conformer(context, selected, first)))
      except Sorry:
        continue
      charged = model_charges(hierarchy, found).atom_charges
      break
    for i_seqs in context.radical_groups:
      for i_seq in i_seqs:
        if charged.get(i_seq):
          context.unpaired[i_seq] = 1
          break
  solutions = []
  for altloc, selected in conformers:
    solutions.append((altloc, _solve_conformer(context, selected, method)))
  return model_charges(hierarchy, solutions)
