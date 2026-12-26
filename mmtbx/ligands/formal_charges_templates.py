"""
Formal charges of the residues of a model from residue templates, the
method="templates" of formal_charges.

Each residue conformer is compared with a template of its chemistry
(template_library.get): the bond orders, formal charges and H of one
protonation state of the complete molecule, bonds to metals dative (a
heme N is N-). Against it, a heavy atom of the model has extra bonds (an
H or a bond to another residue the template lacks) and missing bonds (a
template H, a template neighbour absent from the model, an open valence),
bonds to other residues and extra H taking the place of missing ones
first (_atom_state.set_edits). Bonded atoms with extra or missing bonds
then change bond orders (_pair_edits): an addition across a double bond,
an enol, succinate without two H as fumarate, a C and its O that both
lack an H as a carbonyl (beside a second C that lacks an H: C=C and O-,
the enolate, in a complete model, else C=O with that C short of a bond),
or, for an extra bond on an atom without a lone pair, a pi bond moved to
a bonded O, N, S or Se, which turns -1.

What is left sets the charges (_settle): a missing bond is -1 on an atom
other than C (a carboxylate, a water O without H O2-) unless an unpaired
electron takes its place, and stops on a C. Unless the model is complete
(formal_charges.run), these are bonds to atoms the model lacks instead:
a neighbour other than H an atom lacks, a bond a C lacks, an H that
leaves on polymerisation which an N or an atom on saturated C
(_on_saturated_c: the O3' of a nucleotide, not the O of an acid) lacks
once it is neutral, an H an atom lacks for a bond to a symmetry copy
(formal_charges._model_context.symmetry_bonds), and what would make an
amine N an anion. The atom keeps its charge and solve returns these open
valences. Of two like atoms of a group, the lost one is the one with
less charge and H (_lost_roles). An extra bond is +1 on an atom with a
lone pair, -1 on B, else a problem. The H of two atoms that make two
protonations or a reduction stop (_shift_pi_bonds), as does a residue
without H whose template has H on a C. RDKit then checks every residue;
where a charge changed and both signs remain, its first resonance form
is taken if it has fewer charged atoms, unless the forms take more than
_resonance_steps to enumerate (_check_residue). A residue without a
template takes its charges from its single bonds (_perceived_residue).
"""
from mmtbx.ligands import formal_charges

_bond_orders = {
  "SING": 1, "SINGLE": 1,
  "DOUB": 2, "DOUBLE": 2,
  "TRIP": 3, "TRIPLE": 3,
  "AROM": "aromatic", "AROMATIC": "aromatic",
  "METAL": "metal",
  }

# steps of RDKit's resonance enumeration before the charges are left as
# they are (_check_residue)
_resonance_steps = 1000

# atoms that leave on polymerisation whether an entry flags them or not
# (some CCD peptide entries do not flag OXT; a restraint file flags
# nothing), by the polymer a residue links into (make_template)
_polymer_leaving = {
  "peptide": ("OXT",),
  "nucleotide": ("OP3", "HO3'"),
  }

class template_error(Exception):
  """A template that does not describe a valid molecule."""

def _open_valence(element, valence, charge):
  """Bonds the atom lacks for the smallest valence RDKit allows at the
  charge (the unpaired electron of NO, of a nitroxide), else 0."""
  from rdkit import Chem
  table = Chem.GetPeriodicTable()
  z = table.GetAtomicNumber(element.capitalize()) - charge
  if z < 1:
    return 0
  allowed = [v for v in table.GetValenceList(z) if v >= 0]
  if not allowed or valence >= min(allowed):
    return 0
  return min(allowed) - valence

class residue_template(object):
  """Chemistry of one residue: heavy atoms, bond orders, charges and H.

  Metals are left out and their bonds are dative.

  Attributes
  ----------
  key : tuple
    (source, residue name), unique per template.
  elements : dict
    {name: element} of the heavy atoms, upper case.
  charges : dict
    {name: formal charge}.
  bonds : dict
    {name: {neighbour name: bond order}} between heavy atoms.
  n_h : dict
    {name: number of bonded H}.
  open_valences : dict
    {name: bonds an atom of a radical lacks (the N of NO)}; a bond to another
    residue or an H takes their place, as for a missing neighbour.
  as_given : bool
    The charges are those of the entry: none set from a valence or by
    separating a double bond (make_template).
  leaving_h : dict
    {name: number of its H that leave on polymerisation where the atom
    itself stays} (the CCD's pdbx_leaving_atom_flag: the H2 of an N, the
    HO3' of a nucleotide, not the HXT of OXT; from a restraint file only
    those of _polymer_leaving, the HO3' of a nucleotide).
  leaving : set
    Names of the heavy atoms that leave on polymerisation (OXT, OP3; those
    of _polymer_leaving also where the entry does not flag them).
  """

  def __init__(self, key, elements, charges, bonds, n_h, open_valences,
               as_given, leaving_h, leaving):
    self.key = key
    self.elements = elements
    self.charges = charges
    self.bonds = bonds
    self.n_h = n_h
    self.open_valences = open_valences
    self.as_given = as_given
    self.leaving_h = leaving_h
    self.leaving = leaving

def _template_molecule(elements, charges, bonds, n_h, explicit_h=False,
                       unpaired=None):
  """(RDKit molecule, {name: atom index}) of template atoms; explicit_h
  makes the H atoms, else they are counts on their atoms."""
  from rdkit import Chem
  names = sorted(elements)
  index = dict((name, k) for k, name in enumerate(names))
  atoms = []
  for name in names:
    h = n_h[name]
    if explicit_h:
      h = 0
    atoms.append((elements[name], charges.get(name) or 0, h,
                  (unpaired or {}).get(name, 0)))
  pairs = []
  for name in sorted(bonds):
    for other, order in sorted(bonds[name].items()):
      if name < other:
        pairs.append((index[name], index[other], order))
  mol = formal_charges.molecule(atoms, pairs)
  if explicit_h:
    for name in sorted(elements):
      for k in range(n_h[name]):
        h = Chem.Atom(1)
        h.SetNoImplicit(True)
        mol.AddBond(index[name], mol.AddAtom(h), Chem.BondType.SINGLE)
  return mol, index

def _perceived_orders(resname, elements, charges, bonds, n_h, metal_bound):
  """Bond orders for the deloc, coval and aromatic bonds of a restraint
  file, at the file's charges.

  An atom other than C bonded to a metal is read with an H per metal bond
  (a heme N- as N-H). Without deloc or coval bonds, aromatic bonds are
  kekulized; otherwise, or where that fails, _bond_order_fit perceives at
  the file's total charge the orders and charges of the atoms of those
  bonds and their neighbours, their bonds to atoms outside as H, or of all
  atoms where that fails. An uncharged C or N not bonded to a metal, short
  of its valence even with its bonds at their most, takes H for the rest
  (the C and N of an in-chain residue).

  Returns ({name: {name: order}}, {name: charge} of the perceived atoms
  or None for the file's charges); template_error without the file's
  charges or when they fit no orders.
  """
  from rdkit import Chem, rdBase
  if None in charges.values():
    raise template_error(f"{resname}: no formal charges in the file for its "
      f"deloc, coval or aromatic bonds")
  dative = {}
  for n in bonds:
    dative[n] = 0
    if elements[n] != "C":
      dative[n] = metal_bound.get(n, 0)
  if not any(None in bonds[n].values() for n in bonds):
    kekule_charges = dict((n, charges[n] + dative[n]) for n in bonds)
    kekule_h = dict((n, n_h[n] + dative[n]) for n in bonds)
    mol, index = _template_molecule(elements, kekule_charges, bonds, kekule_h)
    kekulized = True
    with rdBase.BlockLogs():
      try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
      except Exception:
        kekulized = False
    if kekulized:
      return _read_template_molecule(mol, index), None
  core = [n for n in bonds
          if None in bonds[n].values() or "aromatic" in bonds[n].values()]
  fragment = set(core)
  for n in core:
    fragment.update(bonds[n])
  parts = [fragment]
  if len(fragment) < len(bonds):
    parts.append(set(bonds))
  found = None
  for part in parts:
    if found is not None:
      break
    fragment = part
    single = {}
    caps = {}
    for n in fragment:
      single[n] = {}
      caps[n] = n_h[n] + dative[n]
      for other, order in bonds[n].items():
        if other in fragment:
          single[n][other] = 1
        else:
          caps[n] += order
      if elements[n] not in ("C", "N") or charges[n] or n in metal_bound:
        continue
      # bonds at most: their order, or 2 to O and S, 3 to others, if unknown
      # or aromatic
      most = 0
      for other, order in bonds[n].items():
        if order is not None and order != "aromatic":
          most += order
        elif elements[other] in ("O", "S"):
          most += 2
        else:
          most += 3
      caps[n] += max(0, formal_charges.neutral_valence(elements[n]) - most -
                     n_h[n])
    found = _bond_order_fit(dict((n, elements[n]) for n in fragment), single,
      caps, sum(charges[n] + dative[n] for n in fragment), metal_bound)
  if found is None:
    raise template_error(f"{resname}: its formal charges fit no bond orders "
      f"for its deloc, coval or aromatic bonds")
  mol, index = found
  result = dict((n, dict(bonds[n])) for n in bonds)
  perceived_bonds = _read_template_molecule(mol, index)
  for n in fragment:
    result[n].update(perceived_bonds[n])
  perceived = dict((n, mol.GetAtomWithIdx(i).GetFormalCharge())
                   for n, i in index.items())
  return result, perceived

def _bond_order_fit(elements, single, caps, total, metal_bound):
  """(molecule, {name: index}) from rdDetermineBonds at the total, or None
  when it fails or charges a carbon or another atom beyond 1, metal-bound
  atoms apart."""
  from rdkit import rdBase
  from rdkit.Chem import rdDetermineBonds
  mol, index = _template_molecule(elements, {}, single, caps, explicit_h=True)
  with rdBase.BlockLogs():
    try:
      rdDetermineBonds.DetermineBondOrders(mol, charge=total,
        allowChargedFragments=True, embedChiral=False)
    except Exception:
      return None
  for n, i in index.items():
    q = mol.GetAtomWithIdx(i).GetFormalCharge()
    if q and n not in metal_bound and (elements[n] == "C" or abs(q) > 1):
      return None
  return mol, index

def _read_template_molecule(mol, index):
  """{name: {name: order}} of a kekulized molecule."""
  orders = {1.0: 1, 2.0: 2, 3.0: 3}
  bonds = dict((n, {}) for n in index)
  names = dict((i, n) for n, i in index.items())
  for bond in mol.GetBonds():
    a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    if a in names and b in names:
      order = orders.get(bond.GetBondTypeAsDouble())
      if order is None:
        raise template_error(f"bond {names[a]}-{names[b]} is not kekulized")
      bonds[names[a]][names[b]] = order
      bonds[names[b]][names[a]] = order
  return bonds

def make_template(key, atoms, bond_list, leaving=(), polymer=None):
  """Template from the atoms and bonds of a CCD entry or restraint file.

  Parameters
  ----------
  key : tuple
    (source, residue name); source "CCD" or "restraint file".
  atoms : list
    [(name, element, charge)]; charge as in _chem_comp_atom.charge (None,
    '?' or '.' when unknown).
  bond_list : list
    [(name 1, name 2, order)]: order 1, 2, 3, "aromatic", "metal" or None
    (unknown).
  leaving : set
    Names of the atoms that leave on polymerisation.
  polymer : str or None
    "peptide" or "nucleotide", the polymer the residue links into: the
    atoms of _polymer_leaving (OXT; OP3 and HO3') leave on polymerisation
    also where leaving lacks them.

  Returns
  -------
  residue_template

  Raises
  ------
  template_error
    When the template is not a valid molecule, or a restraint file lacks
    the charge of a heavy atom or has one that fits no valence (a CCD
    entry's takes the charge of its valence).
  """
  from cctbx.eltbx.chemical_elements import metals_upper_set
  from mmtbx.monomer_library.cif_types import formal_charge_and_problem
  metals = metals_upper_set()
  leaving = set(leaving)
  leaving.update(_polymer_leaving.get(polymer, ()))
  element = dict((n, (e or "").strip().upper()) for n, e, q in atoms)
  for n, e in element.items():
    if (e not in formal_charges.hydrogen_elements and
        not formal_charges.is_element(e)):
      raise template_error(f"{key[1]}: {n} has no element ({e!r})")
  heavy = [n for n, e in element.items()
           if e not in formal_charges.hydrogen_elements and e not in metals]
  charges = {}
  for n, e, q in atoms:
    if n in heavy:
      charges[n] = formal_charge_and_problem(q)[0]
  if key[0] != "CCD" and None in charges.values():
    raise template_error(f"{key[1]}: no formal charges in the file")
  given = dict(charges)
  n_h = dict((n, 0) for n in heavy)
  leaving_h = dict((n, 0) for n in heavy)
  bonds = dict((n, {}) for n in heavy)
  metal_bound = {}
  for n1, n2, order in bond_list:
    if n1 not in element or n2 not in element: continue
    e1, e2 = element[n1], element[n2]
    if e1 in metals or e2 in metals or order == "metal":
      for n in (n1, n2):
        if n in bonds:
          metal_bound[n] = metal_bound.get(n, 0) + 1
    elif e1 in formal_charges.hydrogen_elements and n2 in n_h:
      n_h[n2] += 1
      if n1 in leaving and n2 not in leaving:
        leaving_h[n2] += 1
    elif e2 in formal_charges.hydrogen_elements and n1 in n_h:
      n_h[n1] += 1
      if n2 in leaving and n1 not in leaving:
        leaving_h[n1] += 1
    elif n1 in bonds and n2 in bonds:
      bonds[n1][n2] = order
      bonds[n2][n1] = order
  orders = set()
  for n in bonds:
    orders.update(bonds[n].values())
  perceived = None
  if None in orders or "aromatic" in orders:
    bonds, perceived = _perceived_orders(key[1],
      dict((n, element[n]) for n in heavy), charges, bonds, n_h, metal_bound)
    if perceived is not None:
      for n, q in perceived.items():
        charges[n] = q
        if n in metal_bound:
          charges[n] = None
  elements = dict((n, element[n]) for n in heavy)
  open_valences = {}
  for n in heavy:
    open_valences[n] = 0
    if charges[n] is not None and n not in metal_bound:
      open_valences[n] = _open_valence(elements[n],
        sum(bonds[n].values()) + n_h[n], charges[n])
  for n in heavy:
    if (charges[n] is not None and n not in metal_bound and
        not open_valences[n]):
      _separate_charges(n, elements, charges, bonds, n_h, metal_bound)
  for n in heavy:
    valence = sum(bonds[n].values()) + n_h[n]
    if open_valences[n]:
      continue
    if (charges[n] is not None and key[0] != "CCD" and
        (perceived is None or n not in perceived) and
        not formal_charges.allowed_valence(elements[n], valence, charges[n])):
      raise template_error(f"{key[1]}: the formal charge of {n} (of the file, "
        f"or of the CCD entry where the file has none) fits no valence")
    if (charges[n] is None or
        not formal_charges.allowed_valence(elements[n], valence, charges[n])):
      q = formal_charges.valence_charge(elements[n], valence,
                                        metal_bound=n in metal_bound)
      if q is None:
        raise template_error(f"{key[1]}: no formal charge for {n}")
      charges[n] = q
  _check_template(key, elements, charges, bonds, n_h, open_valences)
  return residue_template(key, elements, charges, bonds, n_h, open_valences,
                          charges == given, leaving_h,
                          set(n for n in heavy if n in leaving))

def _separate_charges(name, elements, charges, bonds, n_h, metal_bound):
  """Double bonds of an atom made X+-Y- while RDKit rejects its valence.

  Y is an O, S, Se or N of known charge that RDKit allows at one bond less
  and one charge less (a hypervalent chlorate Cl=O as Cl+-O-, a nitro N=O
  drawn without charges as N+-O-). The total charge stays.
  """
  def valence(n):
    return sum(bonds[n].values()) + n_h[n]
  while not formal_charges.allowed_valence(elements[name], valence(name),
                                           charges[name]):
    partner = None
    for other, order in sorted(bonds[name].items()):
      if (partner is None and order > 1 and other not in metal_bound and
          elements[other] in ("O", "S", "SE", "N") and
          charges[other] is not None and
          formal_charges.allowed_valence(elements[other], valence(other) - 1,
                           charges[other] - 1)):
        partner = other
    if partner is None:
      return
    bonds[name][partner] -= 1
    bonds[partner][name] -= 1
    charges[name] += 1
    charges[partner] -= 1

def _check_template(key, elements, charges, bonds, n_h, open_valences):
  """template_error unless RDKit accepts the template, its open valences as
  unpaired electrons."""
  from rdkit import Chem, rdBase
  mol, index = _template_molecule(elements, charges, bonds, n_h,
                                  unpaired=open_valences)
  with rdBase.BlockLogs():
    try:
      Chem.SanitizeMol(mol)
    except Exception as e:
      raise template_error(f"{key[0]} {key[1]}: {str(e).strip()}")

def _ccd_entries(resname):
  """(atoms, bonds, leaving, polymer) of a CCD entry for make_template,
  None without one; polymer "peptide" or "nucleotide" where the entry's
  type names one (RNA or DNA), else None."""
  from mmtbx.chemical_components import get_cif_dictionary, is_code
  if not is_code(resname):
    return None
  cif = get_cif_dictionary(resname)
  if not cif or not cif.get("_chem_comp_atom"):
    return None
  atoms = [(a.atom_id, a.type_symbol, a.charge)
           for a in cif["_chem_comp_atom"]]
  bonds = [(b.atom_id_1, b.atom_id_2,
            _bond_orders.get(str(b.value_order).strip().upper()))
           for b in cif.get("_chem_comp_bond", [])]
  leaving = set(a.atom_id for a in cif["_chem_comp_atom"]
                if getattr(a, "pdbx_leaving_atom_flag", None) == "Y")
  polymer = None
  for comp in cif.get("_chem_comp", []):
    kind = str(getattr(comp, "type", "")).upper()
    if "PEPTIDE" in kind:
      polymer = "peptide"
    elif "RNA" in kind or "DNA" in kind:
      polymer = "nucleotide"
  return atoms, bonds, leaving, polymer

def _restraint_entries(comp):
  """(atoms, bonds) of a restraint file for make_template."""
  atoms = [(a.atom_id.strip(), a.type_symbol, getattr(a, "charge", None))
           for a in comp.atom_list]
  bonds = [(b.atom_id_1.strip(), b.atom_id_2.strip(),
            _bond_orders.get(str(b.type).strip().upper()))
           for b in comp.bond_list]
  return atoms, bonds

def _filled_from_ccd(resname, atoms, bonds):
  """Restraint file entries with the bond orders and charges of the CCD
  entry of the residue where the file lacks some (no charges, a deloc,
  coval or aromatic bond between heavy atoms) and the entry has every heavy
  atom of the file, with its element, and every bond between them; a
  heavy atom with H other than the entry's takes the charge of its valence
  (formal_charges.valence_charge). Else the entries as they are."""
  from cctbx.eltbx.chemical_elements import metals_upper_set
  from mmtbx.monomer_library.cif_types import formal_charge_and_problem
  def is_heavy(e):
    return e.strip().upper() not in formal_charges.hydrogen_elements
  element = dict((n, e.strip().upper()) for n, e, q in atoms)
  heavy_bonds = [(a, b, o) for a, b, o in bonds
                 if a in element and b in element and is_heavy(element[a])
                 and is_heavy(element[b])]
  unknown = any(o is None or o == "aromatic" for a, b, o in heavy_bonds)
  charged = any(formal_charge_and_problem(q)[0] is not None
                for n, e, q in atoms if is_heavy(e))
  if charged and not unknown:
    return atoms, bonds
  ccd = _ccd_entries(resname)
  if ccd is None:
    return atoms, bonds
  ccd_element = dict((n, e.strip().upper()) for n, e, q in ccd[0])
  for n, e in element.items():
    if is_heavy(e) and ccd_element.get(n) != e:
      return atoms, bonds
  ccd_orders = {}
  ccd_h = {}
  file_h = {}
  for a, b, o in ccd[1]:
    ccd_orders[frozenset((a, b))] = o
  for table, entries in ((ccd_h, ccd[1]), (file_h, bonds)):
    for a, b, o in entries:
      for x, y in ((a, b), (b, a)):
        if not is_heavy(ccd_element.get(y, "H")):
          table[x] = table.get(x, 0) + 1
  filled = []
  for a, b, o in bonds:
    if (a, b, o) in heavy_bonds:
      o = ccd_orders.get(frozenset((a, b)))
      if o is None:
        return atoms, bonds
    filled.append((a, b, o))
  ccd_charge = dict((n, q) for n, e, q in ccd[0])
  metals = metals_upper_set()
  filled_atoms = []
  for n, e, q in atoms:
    if is_heavy(e):
      q = ccd_charge[n]
      if ccd_h.get(n, 0) != file_h.get(n, 0):
        valence, metal_bound = file_h.get(n, 0), False
        for a, b, o in filled:
          if n not in (a, b): continue
          other = element.get(b if a == n else a, "H")
          if other in metals:
            metal_bound = True
          elif is_heavy(other) and o in (1, 2, 3):
            valence += o
        q = formal_charges.valence_charge(element[n], valence, metal_bound)
        if q is not None:
          q = str(q)
    filled_atoms.append((n, e, q))
  return filled_atoms, filled

class template_library(object):
  """Templates of residues, read once per residue name.

  Parameters
  ----------
  mon_lib_srv : mmtbx.monomer_library.server.server
    The monomer library server of the processed model.
  """

  def __init__(self, mon_lib_srv):
    self.mon_lib_srv = mon_lib_srv
    self._templates = {}
    self._lookups = {}

  def _template(self, source, resname, comp):
    key = (source, resname)
    if key not in self._templates:
      if source == "CCD":
        entries = _ccd_entries(resname)
      else:
        atoms, bonds = _filled_from_ccd(resname, *_restraint_entries(comp))
        polymer = None
        if comp.is_peptide():
          polymer = "peptide"
        elif comp.is_rna_dna():
          polymer = "nucleotide"
        entries = (atoms, bonds, (), polymer)
      template, problem = None, None
      if entries is not None:
        try:
          template = make_template(key, *entries)
        except template_error as e:
          problem = str(e)
      self._templates[key] = (template, problem)
    return self._templates[key]

  def get(self, resname, names, elements):
    """Template of a residue and the template names of its atoms.

    The restraint file of a residue the user supplied one for; otherwise the
    CCD entry, the CCD entry of the nucleotide an old name stands for (Gd for
    DG), then the restraint file: the first that has every heavy atom of the
    residue, metals apart, with its element. A restraint file without
    charges or bond orders takes those of the CCD entry of its residue name
    (_filled_from_ccd). A model name matches through the monomer library's
    interpretation, as it is, or as the nucleotide name it stands for (O1P
    for OP1, C5M for the C7 of DT).

    Parameters
    ----------
    resname : str
      Residue name.
    names : tuple of str
      Names of the non-H atoms of the residue conformer, as in the model.
    elements : tuple of str
      Their elements, upper case.

    Returns
    -------
    tuple
      (template, {model name: template name}) or (None, reason).
    """
    import iotbx.pdb
    from cctbx.eltbx.chemical_elements import metals_upper_set
    from mmtbx.hydrogens import reduce_hydrogen
    from scitbx.array_family import flex
    metals = metals_upper_set()
    key = (resname, names, elements)
    if key in self._lookups:
      return self._lookups[key]
    comp, interpretation = self.mon_lib_srv.\
      get_comp_comp_id_and_atom_name_interpretation(residue_name=resname,
        atom_names=flex.std_string(names))
    library_names = names
    if interpretation is not None:
      library_names = [m or n for m, n in
                       zip(interpretation.mon_lib_names(), names)]
    if comp is not None and not reduce_hydrogen.ccd_describes(comp, resname):
      sources = [("restraint file", resname)]
    else:
      sources = [("CCD", resname)]
      reference = iotbx.pdb.rna_dna_reference_residue_name(resname)
      if reference and "?" not in reference and reference != resname:
        sources.append(("CCD", reference))
      if comp is not None:
        sources.append(("restraint file", resname))
    reasons = []
    result = None
    for source, code in sources:
      template, problem = self._template(source, code, comp)
      if template is None:
        if problem is None:
          reasons.append(f"no {source} entry {code}")
        else:
          reasons.append(f"{source}: {problem}")
        continue
      aliases = {}
      for alias, name, residues in iotbx.pdb.rna_dna_atom_name_aliases:
        if residues == "ANY" or code in residues.split():
          aliases[alias] = name.strip()
      mapping = {}
      for name, library_name, element in zip(names, library_names, elements):
        candidates = (library_name.strip(), name.strip(),
                      aliases.get(name.strip(), ""))
        for candidate in candidates:
          if (name not in mapping and
              template.elements.get(candidate) == element):
            mapping[name] = candidate
      unmatched = [n.strip() for n, e in zip(names, elements)
                   if n not in mapping and e not in metals]
      if unmatched:
        reasons.append(f"{' '.join(unmatched)} not in the {source} entry "
                       f"{code}")
        continue
      result = (template, mapping)
      break
    if result is None:
      result = (None, "; ".join(reasons))
    self._lookups[key] = result
    return result

class _atom_state(object):
  """One heavy atom of a residue conformer against its template."""

  def __init__(self, name, element, charge, lone_pairs):
    self.name = name
    self.element = element
    self.charge = charge
    self.lone_pairs = lone_pairs
    self.h = 0
    self.external = []
    self.extra_sigma = 0
    self.excess = 0
    self.missing_heavy = 0
    self.missing_h = 0
    self.unpaired = 0
    self.given = False
    self.lost_neighbours = 0
    self.open_h = 0
    self.amine = False
    self.model_name = name
    self.ambiguous_with = None
    self.ambiguous_end = False

  def set_edits(self, template_h, missing_orders):
    """Extra and missing bonds against the template.

    Extra H and extra_sigma_bonds take the place of missing template
    neighbours. A bond to another residue takes the place of a template
    H the atom lacks (the H2 of an N, the HG of a CYS in a disulfide),
    then of a missing neighbour (OXT).
    """
    links = len(self.external)
    if self.h >= template_h:
      net = (self.h - template_h + links + self.extra_sigma -
             missing_orders)
      self.excess = max(0, net)
      self.missing_heavy = max(0, -net)
      return
    lost = template_h - self.h
    caps = min(self.extra_sigma, missing_orders)
    missing = missing_orders - caps
    spare = self.extra_sigma - caps
    for_h = min(links, lost)
    for_neighbours = min(links - for_h, missing)
    lost -= for_h
    spare += links - for_h - for_neighbours
    self.missing_heavy = missing - for_neighbours
    self.excess = max(0, spare - lost)
    self.missing_h = max(0, lost - spare)

def _on_saturated_c(template, name):
  """True for an atom with single bonds only, to H and to C that have no
  multiple bond (an amine N, an alcohol O)."""
  for other in template.bonds[name]:
    if template.elements[other] != "C":
      return False
    for order in template.bonds[other].values():
      if order != 1:
        return False
  return True

def _lost_roles(template, names, by_name, linked):
  """The template names of two atoms of which the model has one, changed
  so that the lost one is the one with less charge and H.

  Where two atoms of an element are bonded only to the same atom and the
  model lacks one (an O of a carboxylate or a phosphate, an N of a
  guanidinium), the atom it has takes the template name with the charge
  or the H: the charge of the group does not depend on which of the two
  the model lacks. Not for an atom that leaves on polymerisation or
  beside an atom in linked (its bond may stand for the lost one); apart
  from O only where both have as many H (the N of an amidine that is
  left is not read as deprotonated).
  names {i_seq: template name} and by_name are changed in place.
  """
  for lost in sorted(n for n in template.elements if n not in by_name):
    if len(template.bonds[lost]) != 1 or lost in template.leaving:
      continue
    centre = sorted(template.bonds[lost])[0]
    if centre not in by_name or by_name[centre] in linked:
      continue
    load = abs(template.charges[lost]) + template.n_h[lost]
    for kept in sorted(template.bonds[centre]):
      if (kept in by_name and len(template.bonds[kept]) == 1 and
          template.elements[kept] == template.elements[lost] and
          abs(template.charges[kept]) + template.n_h[kept] < load and
          (template.elements[lost] == "O" or
           template.n_h[kept] == template.n_h[lost])):
        i_seq = by_name.pop(kept)
        by_name[lost] = i_seq
        names[i_seq] = lost
        break

def _residue_conformers(context, selected, n_h):
  """group_args(key, atoms, template, reason, states, internal, without_h,
  open_valences, exact, deprotonated) of every residue with atoms in the
  conformer."""
  from libtbx import group_args
  result = []
  names, elements = context.names, context.elements
  for key, groups in context.residues:
    atoms = []
    resname = None
    for altloc, group_resname, i_seqs in groups:
      chosen = [i for i in i_seqs if selected[i]]
      if altloc and chosen and resname is None:
        resname = group_resname
      atoms.extend(chosen)
    non_h = [i for i in atoms if not context.is_h[i]]
    heavy = [i for i in non_h if not context.is_metal[i]]
    if not heavy: continue
    if resname is None:
      resname = groups[0][1]
    residue = group_args(key=key, atoms=heavy, template=None, reason=None,
      states={}, internal={}, without_h=False, open_valences={}, exact=False,
      deprotonated=set())
    template, mapping = context.library.get(resname,
      tuple(names[i] for i in non_h), tuple(elements[i] for i in non_h))
    if template is None:
      residue.reason = mapping
    else:
      residue.template = template
      _set_states(context, residue, mapping, n_h, selected)
    result.append(residue)
  return result

def _set_states(context, residue, mapping, n_h, selected):
  """The _atom_state of every heavy atom of a residue with a template.
  residue.exact: the residue is its template (every heavy atom with the
  template's H and bonds and no other, no unpaired electron or given
  charge) and the template has the charges of its entry."""
  from rdkit import Chem
  table = Chem.GetPeriodicTable()
  template = residue.template
  names = dict((i, mapping[context.names[i]]) for i in residue.atoms)
  by_name = dict((n, i_seq) for i_seq, n in names.items())
  external = {}
  for i_seq, name in names.items():
    external[i_seq] = []
    for j_seq in sorted(context.neighbours.get(i_seq, ())):
      if (selected[j_seq] and not context.is_h[j_seq] and
          not context.is_metal[j_seq] and
          names.get(j_seq) not in template.bonds[name]):
        external[i_seq].append(j_seq)
  # a bond to another residue or to a cap may stand for the lost one of
  # two like atoms beyond the other neighbours the atom lacks: those that
  # leave (the OP3 of a nucleotide in a chain) and those without a like
  # atom of the model on the same atom (the CG of a GLU cut to CD)
  linked = set()
  for i_seq, name in names.items():
    spare = len(external[i_seq]) + context.extra_sigma.get(i_seq, 0)
    for other, order in template.bonds[name].items():
      if other in by_name:
        continue
      like = False
      for kept in template.bonds[name]:
        if (kept in by_name and len(template.bonds[kept]) == 1 and
            template.elements[kept] == template.elements[other]):
          like = True
      if (other in template.leaving or len(template.bonds[other]) != 1 or
          not like):
        spare -= order
    if spare > 0:
      linked.add(i_seq)
  _lost_roles(template, names, by_name, linked)
  # no H where the template has H on a C: a residue the model has not
  # protonated
  residue.without_h = not any(n_h.get(i) for i in names) and any(
    template.n_h[n] and template.elements[n] == "C" for n in by_name)
  residue.exact = template.as_given
  for i_seq, name in names.items():
    bonds = template.bonds[name]
    outer = table.GetNOuterElecs(template.elements[name].capitalize())
    used = (sum(bonds.values()) + template.n_h[name] +
            template.open_valences[name])
    lone_pairs = max(0, (outer - template.charges[name] - used) // 2)
    state = _atom_state(name, template.elements[name],
      template.charges[name], lone_pairs)
    state.external = external[i_seq]
    state.extra_sigma = context.extra_sigma.get(i_seq, 0)
    state.unpaired = context.unpaired.get(i_seq, 0)
    state.given = i_seq in context.given_charges
    # the H an atom may lack as bonds to atoms the model lacks (_settle):
    # those that leave on polymerisation, of an N or of an atom on
    # saturated C (the O3' of a nucleotide; the CCD also flags acid H);
    # none of an atom bonded to another residue or to a cap (a peptide
    # N). Such an N on saturated C is an amine. Also one H for each bond
    # to a symmetry copy (the SG of a disulfide to its own copy)
    if not state.external and not state.extra_sigma:
      saturated = _on_saturated_c(template, name)
      if state.element == "N" or saturated:
        state.open_h = template.leaving_h[name]
      state.amine = state.element == "N" and saturated
    state.open_h += context.symmetry_bonds.get(i_seq, 0)
    state.model_name = context.names[i_seq].strip()
    state.lost_neighbours = sum(o for n, o in bonds.items()
                                if n not in by_name)
    missing = state.lost_neighbours + template.open_valences[name]
    state.h = n_h.get(i_seq, 0)
    state.set_edits(template.n_h[name], missing)
    if (state.h != template.n_h[name] or missing or state.external or
        state.extra_sigma or state.unpaired or state.given):
      residue.exact = False
    residue.states[i_seq] = state
    for other, order in bonds.items():
      j_seq = by_name.get(other)
      if j_seq is not None and i_seq < j_seq:
        residue.internal[(i_seq, j_seq)] = order

def _pair(edges, first=()):
  """Maximum matching over edges [(i, j)] of sorted i_seqs, with as many
  of the edges in first as such a matching can have."""
  import networkx as nx
  g = nx.Graph()
  g.add_edges_from(edges, weight=1)
  g.add_edges_from(first, weight=2)
  return sorted(tuple(sorted(p)) for p in nx.max_weight_matching(g,
    maxcardinality=True))

def _pair_edits(residues, external_orders, complete):
  """Bond orders changed by the extra and missing bonds of bonded atoms;
  bonds between residues that gain an order go into external_orders
  {(i, j): order}. complete: the model is taken as it is
  (_pair_missing_bonds)."""
  states = {}
  internal = {}
  for residue in residues:
    states.update(residue.states)
    internal.update(residue.internal)
  _shift_pi_bonds(states, internal)
  _move_pi_bonds(states, internal)
  _pair_missing_bonds(states, internal, external_orders, complete)
  _rematch_pi_bonds(states, internal)
  for residue in residues:
    for b in residue.internal:
      residue.internal[b] = internal[b]

def _shift_pi_bonds(states, internal):
  """Conjugate additions and tautomers whose H moved from a C.

  An atom with an extra bond, and another one or a C with a missing H,
  joined by an alternating path (_alternating_path): the path's multiple
  bonds lose an order, its single bonds gain one (O=C-CH3 with an H on O is
  HO-C=CH2). Where both ends could take a proton instead (two atoms with
  extra bonds and lone pairs, or one and an atom with a lone pair single
  bonded to the C), the two are marked ambiguous_with, the C
  ambiguous_end, and the bonds stay.
  """
  neighbours = {}
  for i, j in sorted(internal):
    for a, b in ((i, j), (j, i)):
      if a not in neighbours:
        neighbours[a] = []
      neighbours[a].append(b)
  def order(a, b):
    return internal[(min(a, b), max(a, b))]
  for start in sorted(states):
    while states[start].excess:
      path = _alternating_path(start, states, neighbours, order)
      if path is None: break
      end = states[path[-1]]
      partner = None
      if len(path) % 2 == 0 and end.lone_pairs:
        partner = end
      elif len(path) % 2 == 1:
        for atom in neighbours.get(path[-1], []):
          if (atom not in path and order(path[-1], atom) == 1 and
              states[atom].lone_pairs and partner is None):
            partner = states[atom]
      if states[start].lone_pairs and partner is not None:
        states[start].ambiguous_with = partner.model_name
        partner.ambiguous_with = states[start].model_name
        end.ambiguous_end = len(path) % 2 == 1
        break
      for k in range(len(path) - 1):
        b = (min(path[k], path[k + 1]), max(path[k], path[k + 1]))
        if k % 2 == 0:
          internal[b] -= 1
        else:
          internal[b] += 1
      states[start].excess -= 1
      if len(path) % 2 == 0:
        states[path[-1]].excess -= 1
      else:
        states[path[-1]].missing_h -= 1

def _alternating_path(start, states, neighbours, order):
  """Atoms of the shortest path from start over a multiple bond, a single
  bond, and so on, to an atom with an extra bond after a multiple bond or a
  C with a missing H after a single bond; None without one."""
  queue = [[start]]
  seen = set([start])
  while queue:
    path = queue.pop(0)
    multiple = len(path) % 2 == 1
    for atom in neighbours.get(path[-1], []):
      if atom in seen: continue
      if multiple and order(path[-1], atom) < 2: continue
      if not multiple and order(path[-1], atom) != 1: continue
      state = states[atom]
      if multiple and state.excess:
        return path + [atom]
      if not multiple and state.element == "C" and state.missing_h:
        return path + [atom]
      seen.add(atom)
      queue.append(path + [atom])
  return None

def _move_pi_bonds(states, internal):
  """An extra bond on an atom without a lone pair (B apart) moves a pi bond
  to a bonded O, N, S or Se, which turns -1."""
  for i in sorted(states):
    state = states[i]
    while state.excess and not state.lone_pairs and state.element != "B":
      bond, partner = None, None
      for b, order in sorted(internal.items()):
        if bond is None and i in b and order > 1:
          j = b[1] if b[0] == i else b[0]
          if states[j].element in ("O", "N", "S", "SE"):
            bond, partner = b, j
      if bond is None: break
      internal[bond] -= 1
      state.excess -= 1
      states[partner].charge -= 1

def _pair_missing_bonds(states, internal, external_orders, complete):
  """Single bonds made double, by maximum matchings, between two C without
  a multiple bond that each lack a bond, between a C and an O that each
  lack an H (a carbonyl), and across a bond to another residue between
  two atoms that lack one where one of them lost a heavy neighbour (the
  imine of an aldehyde whose O a link replaced). Where a C could pair
  with either, a complete model takes the C (C=C and O-: the closed
  shell of the atoms, an enolate), else the O (C=O; the C left short is
  bonded to an atom the model lacks)."""
  def missing(i):
    return states[i].missing_heavy + states[i].missing_h
  def take(i):
    if states[i].missing_heavy: states[i].missing_heavy -= 1
    else: states[i].missing_h -= 1
  def can_pair(i, j, external, unsaturated):
    heavy = [k for k in (i, j) if states[k].missing_heavy]
    carbons = (states[i].element == states[j].element == "C" and
               i not in unsaturated and j not in unsaturated)
    carbonyl = (sorted((states[i].element, states[j].element)) == ["C", "O"]
                and states[i].missing_h and states[j].missing_h)
    return missing(i) and missing(j) and (carbons or carbonyl or
                                          (external and heavy))
  while True:
    unsaturated = set()
    for b, o in internal.items():
      if o > 1:
        unsaturated.update(b)
    nodes = sorted(i for i in states if missing(i))
    edges = [b for b, o in sorted(internal.items())
             if o == 1 and can_pair(b[0], b[1], False, unsaturated)]
    for i in nodes:
      for j in states[i].external:
        b = (min(i, j), max(i, j))
        if (i < j and j in states and can_pair(i, j, True, unsaturated)
            and external_orders.get(b, 1) == 1):
          edges.append(b)
    first = [b for b in edges if complete ==
             (states[b[0]].element == states[b[1]].element)]
    pairs = _pair(edges, first)
    if not pairs: break
    for b in pairs:
      if b in internal: internal[b] += 1
      else: external_orders[b] = external_orders.get(b, 1) + 1
      take(b[0])
      take(b[1])

def _rematch_pi_bonds(states, internal):
  """Pi bonds matched anew where a C still lacks a bond.

  The C that lack one bond and the atoms of multiple bonds joined to them
  through such atoms (a ring cut on the side of the template's Kekule
  structure that leaves a C short) take one pi bond each where a perfect
  matching over their bonds exists; the other bonds between them become
  single. Each group of atoms so joined is matched on its own.
  """
  short = [i for i, s in sorted(states.items())
           if s.element == "C" and s.missing_heavy + s.missing_h]
  if not short:
    return
  neighbours = {}
  demand = dict((i, 0) for i in states)
  for (i, j), order in internal.items():
    demand[i] += order - 1
    demand[j] += order - 1
    for a, b in ((i, j), (j, i)):
      if a not in neighbours:
        neighbours[a] = []
      neighbours[a].append(b)
  for i in short:
    demand[i] += states[i].missing_heavy + states[i].missing_h
  seen = set()
  for start in short:
    if start in seen:
      continue
    component = set()
    queue = [start]
    while queue:
      i = queue.pop()
      if i in component:
        continue
      component.add(i)
      for j in neighbours.get(i, []):
        if demand[j] and j not in component:
          queue.append(j)
    seen.update(component)
    if any(demand[i] != 1 for i in component):
      continue
    edges = sorted(b for b in internal
                   if b[0] in component and b[1] in component)
    pairs = _pair(edges)
    if 2 * len(pairs) != len(component):
      continue
    for b in edges:
      internal[b] = 1
    for b in pairs:
      internal[b] = 2
    for i in component:
      if i in short:
        states[i].missing_heavy = 0
        states[i].missing_h = 0

def _settle(residue, complete):
  """Charges of the extra and missing bonds left after pairing (module
  docstring), set on the states; returns ([final problem], [other
  problem]), final as the formal_charges module docstring has it. Unless
  complete, the bonds a C lacks, the neighbours other than H another atom
  lacks, the H an atom may lack (_set_states) once it is neutral, and
  what would make an amine N an anion (the N of a first residue whose
  restraint file has it as in a chain), go into residue.open_valences
  {i_seq: bonds} and count as bonds of the atom from then on; an atom of
  a given charge has none. The atoms charged for an H they lack go into
  residue.deprotonated."""
  final, other = [], []
  short = []
  ambiguous = set()
  for i_seq, state in sorted(residue.states.items()):
    missing = state.missing_heavy + state.missing_h
    if state.unpaired > missing:
      other.append(f"{state.model_name} has an unpaired electron and no "
        f"bond its template has for it")
    missing = max(0, missing - state.unpaired)
    absent = 0
    if missing and state.element == "C":
      if not state.ambiguous_end:
        if complete or state.given:
          short.append(state.model_name)
        else:
          absent = missing
    else:
      if not complete and not state.given:
        absent = min(missing, state.missing_heavy, state.lost_neighbours)
        absent += max(0, min(missing - absent, state.missing_h,
                             state.open_h) - max(0, state.charge))
        if state.amine:
          absent = max(absent, missing - state.charge - state.excess)
      state.charge -= missing - absent
      if missing > absent and state.missing_h:
        residue.deprotonated.add(i_seq)
    if absent:
      residue.open_valences[i_seq] = absent
      state.extra_sigma += absent
    if state.ambiguous_with is not None:
      ambiguous.add(tuple(sorted([state.model_name, state.ambiguous_with])))
    elif state.excess:
      if state.element == "B":
        state.charge -= state.excess
      elif state.lone_pairs >= state.excess:
        state.charge += state.excess
      else:
        other.append(f"{state.model_name} has {state.excess} bond(s) "
          f"more than its template allows")
  given = set(s.model_name for s in residue.states.values() if s.given)
  for a, b in sorted(ambiguous):
    text = (f"the H of {a} and {b} make two protonations or a reduction (2 "
      f"charges apart; ambiguous: give the charge of either in "
      f"specific_atom_charges)")
    if a in given or b in given:
      other.append(text)
    else:
      final.append(text)
  for names, problems in (([n for n in short if n not in given], final),
                          ([n for n in short if n in given], other)):
    if names:
      problems.append(f"{' '.join(sorted(names))} lack(s) a bond (an H or "
        f"an atom missing from the model; cap a cut bond or give it in "
        f"extra_sigma_bonds)")
  return final, other

def _residue_solution(context, residue, external_orders):
  """({i_seq: charge}, None) of a residue with a template after RDKit's
  checks, or (None, the valence RDKit rejects). Cached per residue state.
  """
  template = residue.template
  states = residue.states
  names = dict((i, s.name) for i, s in states.items())
  atoms = []
  for i_seq, state in sorted(states.items(), key=lambda x: x[1].name):
    others = state.h + state.extra_sigma
    for j_seq in state.external:
      others += external_orders.get((min(i_seq, j_seq), max(i_seq, j_seq)), 1)
    atoms.append((state.name, state.element, others, state.charge))
  bonds = tuple(sorted((min(names[i], names[j]), max(names[i], names[j]), o)
                       for (i, j), o in residue.internal.items()))
  changed = any(s.charge != template.charges[s.name] for s in states.values())
  key = (template.key, tuple(atoms), bonds, changed)
  if key not in context.template_solutions:
    context.template_solutions[key] = _check_residue(atoms, bonds, changed)
  charges, problem = context.template_solutions[key]
  if problem:
    return None, problem
  return dict((i, charges[s.name]) for i, s in states.items()), None

def _check_residue(atoms, bonds, changed):
  """RDKit valence check and resonance of a residue: ({name: charge},
  problem or None).

  atoms: per heavy atom (name, element, bonds to H, other residues and
  extra_sigma_bonds as explicit H, charge); bonds: (name, name, order).
  An atom RDKit accepts only because its valence list at Z - charge
  allows any valence (P5-, S6-) is a problem. Where changed (a charge
  differs from the template's) and the charges have both signs, the
  first resonance form replaces them if it has fewer charged atoms. An
  enumeration of the forms past _resonance_steps leaves the charges as
  they are: the total is that of every form.
  """
  from rdkit import Chem, rdBase
  class steps(Chem.ResonanceMolSupplierCallback):
    """Stops the enumeration after _resonance_steps calls."""
    def __init__(self):
      Chem.ResonanceMolSupplierCallback.__init__(self)
      self.n = 0
    def __call__(self):
      self.n += 1
      return self.n <= _resonance_steps
  index = {}
  charges = {}
  rdkit_atoms = []
  for name, element, others, charge in atoms:
    index[name] = len(rdkit_atoms)
    charges[name] = charge
    rdkit_atoms.append((element, charge, others, 0))
  rdkit_bonds = []
  for a, b, order in bonds:
    rdkit_bonds.append((index[a], index[b], order))
  mol = formal_charges.molecule(rdkit_atoms, rdkit_bonds)
  with rdBase.BlockLogs():
    try:
      Chem.SanitizeMol(mol)
    except Exception as e:
      return charges, str(e).strip()
    table = Chem.GetPeriodicTable()
    for name, i in sorted(index.items()):
      atom = mol.GetAtomWithIdx(i)
      z = atom.GetAtomicNum() - atom.GetFormalCharge()
      allowed = []
      if z > 0:
        allowed = list(table.GetValenceList(z))
      if -1 in allowed and atom.GetTotalValence() not in allowed:
        return charges, (f"{name} has no closed shell at charge "
          f"{atom.GetFormalCharge()}")
    signs = set(q > 0 for q in charges.values() if q)
    if changed and len(signs) == 2:
      Chem.Kekulize(mol, clearAromaticFlags=True)
      n_charged = len([q for q in charges.values() if q])
      forms = Chem.ResonanceMolSupplier(mol)
      limit = steps()
      forms.SetProgressCallback(limit)
      for form in forms:
        if forms.WasCanceled(): break
        if form is None: continue
        q = dict((name, form.GetAtomWithIdx(i).GetFormalCharge())
                 for name, i in index.items())
        if len([c for c in q.values() if c]) < n_charged:
          charges = q
        break
  return charges, None

def _perceived_residue(context, residue, n_h, selected):
  """Charges of a residue without a template, by valence_charge from its
  single bonds and unpaired electrons.

  A problem: no H and no extra_sigma_bonds (final as the formal_charges
  module docstring has it), an element RDKit does not know, an atom below
  its neutral valence, or bonds that fit no valence. Returns ({i_seq:
  charge}, None, False) or (None, problem, final).
  """
  heavy = list(residue.atoms)
  inside = set(heavy)
  internal = set()
  single = {}
  for i_seq in heavy:
    single[i_seq] = (n_h.get(i_seq, 0) + context.extra_sigma.get(i_seq, 0) +
                     context.unpaired.get(i_seq, 0))
    for j_seq in context.neighbours.get(i_seq, ()):
      if not selected[j_seq] or context.is_h[j_seq] or context.is_metal[j_seq]:
        continue
      if j_seq in inside:
        internal.add((min(i_seq, j_seq), max(i_seq, j_seq)))
      else:
        single[i_seq] += 1
  if not any(n_h.get(i) or context.extra_sigma.get(i) for i in heavy):
    final = (any(context.elements[i] == "C" for i in heavy) and
             not all(i in context.given_charges for i in heavy))
    return None, f"no template ({residue.reason}) and no H", final
  unknown = [context.names[i].strip() for i in heavy
             if not formal_charges.is_element(context.elements[i])]
  if unknown:
    return None, (f"no template ({residue.reason}), and "
      f"{' '.join(unknown)} of an element RDKit does not know"), False
  valence = dict((i, single[i]) for i in heavy)
  for i, j in internal:
    valence[i] += 1
    valence[j] += 1
  charges = dict((i, formal_charges.valence_charge(context.elements[i],
                                                   valence[i]))
                 for i in heavy)
  if any(valence[i] < formal_charges.neutral_valence(context.elements[i])
         for i in heavy):
    return None, (f"no template ({residue.reason}), and its single bonds "
      f"leave atoms short of a valence; a restraint file with bond orders "
      f"and formal charges gives it one"), False
  no_valence = [context.names[i].strip() for i in heavy if charges[i] is None]
  if no_valence:
    return None, (f"no template ({residue.reason}), and the bonds of "
      f"{' '.join(no_valence)} fit no valence"), False
  return charges, None, False

def solve(context, selected, n_h):
  """Charges of the heavy atoms of a conformer, residue by residue.

  Parameters
  ----------
  context : formal_charges._model_context
    What the conformers share, with the caches of templates (library) and
    checked residues (template_solutions).
  selected : list of bool
    The atoms of the conformer.
  n_h : dict
    {heavy i_seq: number of H sites} (formal_charges._hydrogen_parents).

  Returns
  -------
  dict
    {residue key: (charges, problem, final)} of the residues with heavy
    atoms other than metals: charges {i_seq: charge}, or None and the
    problem; final True for a problem that stops the consensus too
    (formal_charges module docstring).
  dict
    {i_seq: bonds} of the atoms counted as bonded to atoms the model lacks
    (_settle); empty for a complete model.
  set
    The keys of the residues that are their templates (_set_states).
  set
    The i_seq of the atoms charged for an H they lack (_settle).
  """
  if context.library is None:
    context.library = template_library(context.mon_lib_srv)
  residues = _residue_conformers(context, selected, n_h)
  result = {}
  open_valences = {}
  deprotonated = set()
  exact = set(residue.key for residue in residues if residue.exact)
  for residue in residues:
    if residue.without_h:
      result[residue.key] = (None, "no H (formal charges need the H of the "
                             "model)", True)
  external_orders = {}
  _pair_edits([r for r in residues
               if r.template is not None and r.key not in result],
              external_orders, context.model_is_complete)
  for residue in residues:
    if residue.key in result:
      continue
    if residue.template is None:
      result[residue.key] = _perceived_residue(context, residue, n_h,
                                               selected)
      continue
    final, other = _settle(residue, context.model_is_complete)
    open_valences.update(residue.open_valences)
    deprotonated.update(residue.deprotonated)
    if final:
      result[residue.key] = (None, "; ".join(final + other), True)
    elif other:
      result[residue.key] = (None, "; ".join(other), False)
    else:
      charges, problem = _residue_solution(context, residue, external_orders)
      result[residue.key] = (charges, problem, False)
  for key, (charges, problem, final) in sorted(result.items()):
    if charges is None:
      continue
    for i_seq, q in sorted(context.given_charges.items()):
      if i_seq in charges and charges[i_seq] != q:
        result[key] = (None, f"{context.names[i_seq].strip()} has charge {q} "
          f"in specific_atom_charges, {charges[i_seq]} from its template",
          False)
        break
  return result, open_valences, exact, deprotonated
