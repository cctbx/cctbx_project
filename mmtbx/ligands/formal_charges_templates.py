"""
Formal charges of the residues of a model from residue templates, the
method="templates" of formal_charges.

Each residue is compared with a template of its chemistry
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
the enolate), or, for an extra bond on an atom without a lone pair, a pi
bond moved to a bonded O, N, S or Se, which turns -1.

What is left sets the charges (_settle): a missing bond is -1 on an atom
other than C (a carboxylate, a water O without H O2-) unless an unpaired
electron takes its place, and stops on a C or a hypervalent atom (a
phosphate P: _hypervalent). Of two like atoms of a group, the lost one is
the one with less charge and H, or, beside a bond to another residue or a
cap, one with a single bond (_lost_roles). An extra bond is +1 on an atom
with a lone pair, -1 on B, else a problem. The H of two atoms that
make two protonations or a reduction stop (_shift_pi_bonds), as does a
residue without H whose template has H on a C. RDKit then checks every
residue; where a charge changed and both signs remain, its first resonance
form is taken if it has fewer charged atoms, unless RDKit has none or takes
more than _resonance_steps to enumerate them (_check_residue). A residue
without a template is a problem (_no_template_problem).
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
  "nucleotide": ("OP3",),
  }

class template_error(Exception):
  """A template that does not describe a valid molecule."""

def _open_valence(element, valence, charge):
  """Bonds the atom lacks for the smallest valence RDKit allows at the
  charge (the unpaired electron of NO, of a nitroxide), else 0."""
  return max(0, min(formal_charges.valences(element, charge), default=0) -
             valence)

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
    The charges are those of the entry, or those its bond orders give where
    it has none (_charges_from_orders, _filled_from_ccd): none changed after
    that, from a valence or by separating a double bond (make_template).
  leaving : set
    Names of the heavy atoms that leave on polymerisation (OXT, OP3; those
    of _polymer_leaving also where the entry does not flag them).
  """

  def __init__(self, key, elements, charges, bonds, n_h, open_valences,
               as_given, leaving):
    self.key = key
    self.elements = elements
    self.charges = charges
    self.bonds = bonds
    self.n_h = n_h
    self.open_valences = open_valences
    self.as_given = as_given
    self.leaving = leaving

def _in_ring(bonds, members, first, second):
  """Whether the bond of first and second is in a ring of members: both are
  members and stay joined without it through members alone (bonds: {name:
  {name: order}})."""
  if first not in members:
    return False
  joined = {}
  for n in members:
    joined[n] = [other for other in bonds[n] if other in members and
                 (n, other) not in ((first, second), (second, first))]
  return second in formal_charges.connected(first, joined)

def _perceived_orders(resname, elements, charges, bonds, n_h, metal_bound):
  """{name: {name: order}} of a restraint file, with orders for its deloc,
  coval and aromatic bonds that fit its charges; template_error where none do.

  Aromatic bonds are kekulized. Each connected set of the atoms of the other
  bonds (of the aromatic bonds too where they cannot be kekulized) then takes
  the orders of its closed shell (formal_charges.closed_shells), its bonds to
  atoms outside as H: the one of the file's charges, else the one with the
  fewest charged atoms if it has their total (a nitro group drawn without
  charges), whose charges replace them in charges. An uncharged atom not
  bonded to a metal, short of its valence even with its bonds at their most,
  takes H for the rest (the C and N of an in-chain residue). A double or
  triple bond the file states between atoms of these bonds is held as it is:
  it joins no atoms into a set and counts at its two atoms as a bond to an
  atom outside, so a set can split at it; each set is solved at the total of
  its own charges. A single bond the file states stays single, and its atoms
  stay in one set, so that a file that gives every charge as 0 can still get
  a charge on each side of the bond, at the file's total (a pyridinium
  carboxylate: N+ and O-). The exception is a single bond in a ring of atoms
  that each have an aromatic bond in the file, which can take a higher order
  (in GeoStd, a ring bond given as single among aromatic ones; not a bond
  between two aromatic rings that lies in no such ring, as in fulvalene).
  """
  aromatic = set(n for n in bonds if "aromatic" in bonds[n].values())
  held = set()
  single = set()
  for n in bonds:
    for other, order in bonds[n].items():
      if order in (2, 3):
        held.add((n, other))
      elif order == 1 and not _in_ring(bonds, aromatic, n, other):
        single.add((n, other))
  bonds = _kekulized(elements, charges, bonds, n_h)
  unknown = set(n for n in bonds if None in bonds[n].values() or
                "aromatic" in bonds[n].values())
  joined = {}
  for n in unknown:
    joined[n] = [other for other in bonds[n]
                 if other in unknown and (n, other) not in held]
  result = dict((n, dict(bonds[n])) for n in bonds)
  while unknown:
    names = sorted(formal_charges.connected(min(unknown), joined))
    unknown.difference_update(names)
    position = dict((n, k) for k, n in enumerate(names))
    caps = []
    pairs = []
    stay_single = []
    for n in names:
      cap = n_h[n]
      # bonds at most: their order, or 2 to O and S, 3 to others, if unknown
      # or aromatic
      most = 0
      for other, order in sorted(bonds[n].items()):
        if other not in position or (n, other) in held:
          cap += order
        elif n < other:
          pairs.append((position[n], position[other]))
          if (n, other) in single:
            stay_single.append(pairs[-1])
        if order is not None and order != "aromatic":
          most += order
        elif elements[other] in ("O", "S"):
          most += 2
        else:
          most += 3
      if not charges[n] and n not in metal_bound:
        cap += max(0, formal_charges.neutral_valence(elements[n]) - most -
                   n_h[n])
      caps.append(cap)
    given = [charges[n] for n in names]
    found = None
    for fixed in (given, [None] * len(names)):
      if found is None:
        shells = formal_charges.closed_shells([elements[n] for n in names],
          caps, pairs, [n in metal_bound for n in names], fixed,
          [0] * len(names), stay_single)
        if shells:
          found = shells.get(sum(given))
    if found is None:
      raise template_error(f"{resname}: no orders of its deloc, coval or "
        f"aromatic bonds fit its formal charges and the orders it states")
    score, shell, pi_bonds = found
    charges.update(zip(names, shell))
    for (k, l), pi in pi_bonds.items():
      result[names[k]][names[l]] = result[names[l]][names[k]] = pi + 1
  return result

def _kekulized(elements, charges, bonds, n_h):
  """bonds with orders for the aromatic ones, or as they are where RDKit
  finds none."""
  from rdkit import Chem, rdBase
  names = sorted(bonds)
  position = dict((n, k) for k, n in enumerate(names))
  atoms = [(elements[n], charges[n], n_h[n], 0) for n in names]
  pairs = []
  for n in names:
    for other, order in sorted(bonds[n].items()):
      if n < other:
        pairs.append((position[n], position[other], order or 1))
  mol = formal_charges.molecule(atoms, pairs)
  with rdBase.BlockLogs():
    try:
      Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
      return bonds
  result = dict((n, dict(bonds[n])) for n in bonds)
  for bond in mol.GetBonds():
    a, b = names[bond.GetBeginAtomIdx()], names[bond.GetEndAtomIdx()]
    if bonds[a][b] == "aromatic":
      result[a][b] = result[b][a] = int(bond.GetBondTypeAsDouble())
  return result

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
    atoms of _polymer_leaving (OXT; OP3) leave on polymerisation also where
    leaving lacks them.

  Returns
  -------
  residue_template

  Raises
  ------
  template_error
    When the template is not a valid molecule, or a restraint file lacks
    the charge of a heavy atom and its bond orders do not give it
    (_charges_from_orders), or has one that fits no valence (a CCD entry's
    takes the charge of its valence), or has deloc, coval or aromatic bonds
    for which no orders fit its charges and its stated bond orders
    (_perceived_orders).
  """
  from cctbx.eltbx import chemical_elements
  from mmtbx.monomer_library.cif_types import formal_charge_and_problem
  metals = chemical_elements.metals_upper_set()
  leaving = set(leaving)
  leaving.update(_polymer_leaving.get(polymer, ()))
  element = dict((n, (e or "").strip().upper()) for n, e, q in atoms)
  for n, e in element.items():
    if (e not in formal_charges.hydrogen_elements and
        e not in chemical_elements.proper_upper_set()):
      raise template_error(f"{key[1]}: {n} has no element ({e!r})")
  heavy = [n for n, e in element.items()
           if e not in formal_charges.hydrogen_elements and e not in metals]
  charges = {}
  for n, e, q in atoms:
    if n in heavy:
      charges[n] = formal_charge_and_problem(q)[0]
  bonds, n_h, metal_bound = _template_bonds(element, heavy, metals, bond_list)
  orders = set()
  for n in bonds:
    orders.update(bonds[n].values())
  if key[0] != "CCD" and None in charges.values():
    _charges_from_orders(key[1], element, charges, bonds, orders, n_h,
                         metal_bound)
  given = dict(charges)
  elements = dict((n, element[n]) for n in heavy)
  if None in orders or "aromatic" in orders:
    bonds = _perceived_orders(key[1], elements, charges, bonds, n_h,
                              metal_bound)
  open_valences = _complete_charges(key, elements, charges, bonds, n_h,
                                    metal_bound)
  return residue_template(key, elements, charges, bonds, n_h, open_valences,
                          charges == given,
                          set(n for n in heavy if n in leaving))

def _template_bonds(element, heavy, metals, bond_list):
  """The bonds of a template (make_template): ({name: {name: order}}
  between the heavy atoms, {name: number of H}, {name: number of bonds to
  metals})."""
  bonds = dict((n, {}) for n in heavy)
  n_h = dict((n, 0) for n in heavy)
  metal_bound = {}
  for n1, n2, order in bond_list:
    if n1 not in element or n2 not in element: continue
    to_metal = (element[n1] in metals or element[n2] in metals or
                order == "metal")
    if n1 in bonds and n2 in bonds and not to_metal:
      bonds[n1][n2] = order
      bonds[n2][n1] = order
      continue
    for n in (n1, n2):
      if n not in bonds:
        continue
      if to_metal:
        metal_bound[n] = metal_bound.get(n, 0) + 1
      else:
        n_h[n] += 1
  return bonds, n_h, metal_bound

def _complete_charges(key, elements, charges, bonds, n_h, metal_bound):
  """The charges of a template that its entry lacks or that fit no valence
  (make_template). Changes charges and bonds in place; returns {name: bonds
  the atom lacks} (_open_valence)."""
  open_valences = {}
  for n in elements:
    open_valences[n] = 0
    if charges[n] is not None and n not in metal_bound:
      open_valences[n] = _open_valence(elements[n],
        sum(bonds[n].values()) + n_h[n], charges[n])
  for n in elements:
    if (charges[n] is not None and n not in metal_bound and
        not open_valences[n]):
      _separate_charges(n, elements, charges, bonds, n_h)
  for n in elements:
    valence = sum(bonds[n].values()) + n_h[n]
    if open_valences[n]:
      continue
    if charges[n] is not None:
      if valence in formal_charges.valences(elements[n], charges[n]):
        continue
      if key[0] != "CCD":
        raise template_error(f"{key[1]}: the formal charge of {n} (of the "
          f"file, or of the CCD entry where the file has none) fits no "
          f"valence")
    charges[n] = formal_charges.valence_charge(elements[n], valence,
                                               metal_bound=n in metal_bound)
    if charges[n] is None:
      raise template_error(f"{key[1]}: no formal charge for {n}")
  return open_valences

def _charges_from_orders(resname, element, charges, bonds, orders, n_h,
                         metal_bound):
  """The missing charges of a restraint file from its bond orders (orders:
  those of all bonds).

  Changes charges in place: the charge of the atom's valence, 0 where none
  fits (_separate_charges then may). template_error where an order is not
  stated or, metal-bound atoms apart, a C has fewer than four bonds or a P
  has four (the file is then that of a residue in a chain, or lacks H), or
  an O has one bond, to an N with three (a nitroxide radical or an anion).
  """
  fits = None not in orders and "aromatic" not in orders
  if fits:
    valence = dict((n, sum(bonds[n].values()) + n_h[n]) for n in bonds)
    for n in charges:
      if n in metal_bound:
        continue
      if ((element[n] == "C" and valence[n] < 4) or
          (element[n] == "P" and valence[n] == 4)):
        fits = False
      for other in bonds[n]:
        if (element[n] == "O" and valence[n] == 1 and
            element[other] == "N" and valence[other] == 3):
          fits = False
  if not fits:
    raise template_error(f"{resname}: no formal charges in the file, and "
      f"its bond orders do not give them")
  for n in charges:
    if charges[n] is None:
      charges[n] = formal_charges.valence_charge(element[n], valence[n],
        metal_bound=n in metal_bound) or 0

def _separate_charges(name, elements, charges, bonds, n_h):
  """Double bonds of an atom made X+-Y- while RDKit rejects its valence.

  Y is an O, S, Se or N of known charge that RDKit allows at one bond less
  and one charge less (a hypervalent chlorate Cl=O as Cl+-O-, a nitro N=O
  drawn without charges as N+-O-). The total charge stays.
  """
  def valence(n):
    return sum(bonds[n].values()) + n_h[n]
  while valence(name) not in formal_charges.valences(elements[name],
                                                     charges[name]):
    partner = None
    for other, order in sorted(bonds[name].items()):
      if (partner is None and order > 1 and
          elements[other] in ("O", "S", "SE", "N") and
          charges[other] is not None and
          valence(other) - 1 in formal_charges.valences(elements[other],
                                                        charges[other] - 1)):
        partner = other
    if partner is None:
      return
    bonds[name][partner] -= 1
    bonds[partner][name] -= 1
    charges[name] += 1
    charges[partner] -= 1

def _ccd_entries(resname):
  """(atoms, bonds, leaving, polymer) of a CCD entry for make_template,
  None without one; polymer "peptide" or "nucleotide" where the entry's
  type names one (RNA or DNA), else None."""
  from mmtbx.chemical_components import get_cif_dictionary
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
  """The restraint file entries; for a file that lacks the charge of a
  heavy atom other than a metal, with what it lacks taken from the CCD
  entry of the residue: the missing charges and the orders of its deloc,
  coval and aromatic bonds between heavy atoms. What the file states
  stands. A filled charge of a heavy atom with H other than the entry's
  is the charge of its valence (formal_charges.valence_charge). Only
  where the entry has every heavy atom of the file, with its element,
  and every bond to fill; else, and for a file with every such charge,
  the entries as they are (make_template then perceives the open bond
  orders from the charges, or stops)."""
  from cctbx.eltbx.chemical_elements import metals_upper_set
  from mmtbx.monomer_library.cif_types import formal_charge_and_problem
  metals = metals_upper_set()
  def is_heavy(e):
    return e.strip().upper() not in formal_charges.hydrogen_elements
  element = dict((n, e.strip().upper()) for n, e, q in atoms)
  uncharged = set(n for n, e, q in atoms
                  if is_heavy(e) and element[n] not in metals and
                  formal_charge_and_problem(q)[0] is None)
  if not uncharged:
    return atoms, bonds
  ccd = _ccd_entries(resname)
  if ccd is None:
    return atoms, bonds
  ccd_atoms, ccd_bonds = ccd[:2]
  ccd_element = dict((n, e.strip().upper()) for n, e, q in ccd_atoms)
  for n, e in element.items():
    if is_heavy(e) and ccd_element.get(n) != e:
      return atoms, bonds
  ccd_orders = dict((frozenset((a, b)), o) for a, b, o in ccd_bonds)
  filled_bonds = []
  for a, b, o in bonds:
    if (o in (None, "aromatic") and is_heavy(element.get(a, "H")) and
        is_heavy(element.get(b, "H"))):
      o = ccd_orders.get(frozenset((a, b)))
      if o is None:
        return atoms, bonds
    filled_bonds.append((a, b, o))
  def bonds_of(elements, entries):
    heavy = [n for n, e in elements.items() if is_heavy(e)]
    return _template_bonds(elements, heavy, metals, entries)
  orders, n_h, metal_bound = bonds_of(element, filled_bonds)
  ccd_h = bonds_of(ccd_element, ccd_bonds)[1]
  ccd_charge = dict((n, q) for n, e, q in ccd_atoms)
  filled_atoms = []
  for n, e, q in atoms:
    if n in uncharged:
      q = ccd_charge[n]
      if n_h[n] != ccd_h[n]:
        q = formal_charges.valence_charge(element[n],
          sum(orders[n].values()) + n_h[n], n in metal_bound)
    filled_atoms.append((n, e, q))
  return filled_atoms, filled_bonds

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
    """(template, None) from the CCD entry or the restraint file comp of a
    residue name; (None, problem) where it cannot be made, (None, None)
    without a CCD entry. Kept per source and name."""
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
    CCD entry, the CCD entry of the nucleotide an old name stands for (Gd
    takes that of DG), then the restraint file: the first that has every heavy
    atom of the residue, metals apart, with its element. A restraint file that
    lacks charges takes the missing ones, and the orders of its deloc, coval
    and aromatic bonds, from the CCD entry of its residue name
    (_filled_from_ccd); without a fitting entry, the charges are those of its
    bond orders where it states them all (_charges_from_orders). A model name
    matches through the monomer library's interpretation, as it is, or as the
    nucleotide name it stands for (O1P for OP1, C5M for the C7 of DT).

    Parameters
    ----------
    resname : str
      Residue name.
    names : tuple of str
      Names of the non-H atoms of the residue, as in the model.
    elements : tuple of str
      Their elements, upper case.

    Returns
    -------
    tuple
      (template, {model name: template name}) or (None, reason).
    """
    from cctbx.eltbx.chemical_elements import metals_upper_set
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
    reasons = []
    result = None
    for source, code in self._sources(resname, comp):
      template, problem = self._template(source, code, comp)
      if template is None:
        if problem is None:
          reasons.append(f"no {source} entry {code}")
        else:
          reasons.append(f"{source}: {problem}")
        continue
      mapping = self._mapping(template, code, names, library_names, elements)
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

  def _sources(self, resname, comp):
    """[(source, residue name)] of the templates to try, in order (get)."""
    import iotbx.pdb
    from mmtbx.hydrogens import reduce_hydrogen
    if not reduce_hydrogen.ccd_describes(comp, resname):
      return [("restraint file", resname)]
    sources = [("CCD", resname)]
    reference = iotbx.pdb.rna_dna_reference_residue_name(resname)
    if reference and "?" not in reference and reference != resname:
      sources.append(("CCD", reference))
    if comp is not None:
      sources.append(("restraint file", resname))
    return sources

  def _mapping(self, template, code, names, library_names, elements):
    """{model name: template name} of the atoms a template of the residue
    name code has, with their elements (get)."""
    import iotbx.pdb
    aliases = {}
    for alias, name, residues in iotbx.pdb.rna_dna_atom_name_aliases:
      if residues == "ANY" or code in residues.split():
        aliases[alias] = name.strip()
    mapping = {}
    for name, library_name, element in zip(names, library_names, elements):
      candidates = (library_name.strip(), name.strip(),
                    aliases.get(name.strip(), ""))
      for candidate in candidates:
        if template.elements.get(candidate) == element:
          mapping[name] = candidate
          break
    return mapping

class _atom_state(object):
  """One heavy atom of a residue against its template."""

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
    lost = max(0, template_h - self.h)
    for_h = min(links, lost)
    lost -= for_h
    extra = max(0, self.h - template_h) + self.extra_sigma + links - for_h
    self.missing_heavy = max(0, missing_orders - extra)
    spare = max(0, extra - missing_orders)
    self.excess = max(0, spare - lost)
    self.missing_h = max(0, lost - spare)

def _lost_roles(template, names, by_name, links, n_h):
  """The template names of like atoms changed so that the charge of their
  group does not depend on which of them the model lacks.

  Like atoms are of one element and bonded only to the same atom (the O of a
  carboxylate or a phosphate, the N of a guanidinium). Each bond of that atom
  to another residue or a cap (links {i_seq: number}) stands for a neighbour
  it lacks: first for those that are not like atoms (the CG of a GLU cut to
  CD) or that leave on polymerisation with a single bond (the OP3 of a
  nucleotide), then for like atoms with a single bond, then for one with a
  double bond: an atom the model has with a single bond then takes its name,
  unless it has more H. Of the like atoms no link stands for, the lost one is
  the one with less charge and H; apart from O only where both have as many H
  (the N of an amidine that is left is not read as deprotonated).
  names {i_seq: template name}, by_name and links are changed in place.
  """
  all_lost = []
  for lost, bonds in template.bonds.items():
    if lost not in by_name:
      for centre, order in bonds.items():
        like = len(bonds) == 1 and (order > 1 or lost not in template.leaving)
        if centre in by_name:
          all_lost.append((like, order, lost, centre))
  for like, order, lost, centre in sorted(all_lost):
    linked = links[by_name[centre]] > 0
    links[by_name[centre]] -= 1 if like else order
    if not like:
      continue
    load = abs(template.charges[lost]) + template.n_h[lost]
    for kept in sorted(template.bonds[centre]):
      if (kept not in by_name or len(template.bonds[kept]) != 1 or
          template.elements[kept] != template.elements[lost]):
        continue
      i_seq = by_name[kept]
      if linked:
        swap = (template.bonds[kept][centre] < order and
                n_h.get(i_seq, 0) <= template.n_h[lost])
      else:
        swap = (abs(template.charges[kept]) + template.n_h[kept] < load and
                (template.elements[lost] == "O" or
                 template.n_h[kept] == template.n_h[lost]))
      if swap:
        del by_name[kept]
        by_name[lost] = i_seq
        names[i_seq] = lost
        break

def _residues(context, n_h):
  """group_args(key, atoms, template, reason, states, internal, without_h,
  exact) of every residue with heavy atoms other than metals."""
  from libtbx import group_args
  result = []
  names, elements = context.names, context.elements
  for key, resname, i_seqs in context.residues:
    non_h = [i for i in i_seqs if not context.is_h[i]]
    heavy = [i for i in non_h if not context.is_metal[i]]
    if not heavy: continue
    residue = group_args(key=key, atoms=heavy, template=None, reason=None,
      states={}, internal={}, without_h=False, exact=False)
    template, mapping = context.library.get(resname,
      tuple(names[i] for i in non_h), tuple(elements[i] for i in non_h))
    if template is None:
      residue.reason = mapping
    else:
      residue.template = template
      _set_states(context, residue, mapping, n_h)
    result.append(residue)
  return result

def _set_states(context, residue, mapping, n_h):
  """The _atom_state of every heavy atom of a residue with a template.
  residue.exact: the residue is its template (every heavy atom of the
  template with the template's H and no bond the template lacks, bonds to
  metals apart, none of a given charge) and the template has the charges
  of its entry. A bond of the template between two atoms of the residue is
  not looked up in the model."""
  from rdkit import Chem
  table = Chem.GetPeriodicTable()
  template = residue.template
  names = dict((i, mapping[context.names[i]]) for i in residue.atoms)
  by_name = dict((n, i_seq) for i_seq, n in names.items())
  external = {}
  for i_seq, name in names.items():
    external[i_seq] = []
    for j_seq in sorted(context.neighbours.get(i_seq, ())):
      if (not context.is_h[j_seq] and not context.is_metal[j_seq] and
          names.get(j_seq) not in template.bonds[name]):
        external[i_seq].append(j_seq)
  links = {}
  for i_seq in names:
    links[i_seq] = len(external[i_seq]) + context.extra_sigma.get(i_seq, 0)
  _lost_roles(template, names, by_name, links, n_h)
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
    lone_pairs = (outer - template.charges[name] - used) // 2
    state = _atom_state(name, template.elements[name],
      template.charges[name], lone_pairs)
    state.external = external[i_seq]
    state.extra_sigma = context.extra_sigma.get(i_seq, 0)
    state.unpaired = context.unpaired.get(i_seq, 0)
    state.given = i_seq in context.given_charges
    state.model_name = context.names[i_seq].strip()
    missing = (sum(o for n, o in bonds.items() if n not in by_name) +
               template.open_valences[name])
    state.h = n_h.get(i_seq, 0)
    state.set_edits(template.n_h[name], missing)
    if (state.h != template.n_h[name] or missing or state.external or
        state.extra_sigma or state.given):
      residue.exact = False
    residue.states[i_seq] = state
    for other, order in bonds.items():
      j_seq = by_name.get(other)
      if j_seq is not None and i_seq < j_seq:
        residue.internal[(i_seq, j_seq)] = order

def _pair(edges, first=()):
  """Maximum matching over edges [(i, j)] of sorted i_seqs, with as many
  of the edges in first as such a matching can have. Each connected
  component is matched on its own: one matching of a whole model takes
  time that grows faster than the model. It is matched as a graph of its
  own, its atoms numbered in their order and its edges sorted: like
  residues then give the same graph, and get the same pairs, wherever
  they are in the model."""
  import networkx as nx
  g = nx.Graph()
  g.add_edges_from(edges, weight=1)
  g.add_edges_from(first, weight=2)
  pairs = []
  for nodes in nx.connected_components(g):
    order = sorted(nodes)
    number = dict((i_seq, k) for k, i_seq in enumerate(order))
    weighted = []
    for i, j, weight in g.subgraph(nodes).edges(data="weight"):
      weighted.append(tuple(sorted((number[i], number[j]))) + (weight,))
    piece = nx.Graph()
    piece.add_weighted_edges_from(sorted(weighted))
    for p in nx.max_weight_matching(piece, maxcardinality=True):
      pairs.append(tuple(sorted(order[k] for k in p)))
  return sorted(pairs)

def _pair_edits(residues, external_orders):
  """Bond orders changed by the extra and missing bonds of bonded atoms;
  bonds between residues that gain an order go into external_orders
  {(i, j): order}."""
  states = {}
  internal = {}
  for residue in residues:
    states.update(residue.states)
    internal.update(residue.internal)
  _shift_pi_bonds(states, internal)
  _move_pi_bonds(states, internal)
  _pair_missing_bonds(states, internal, external_orders)
  _rematch_pi_bonds(states, internal)
  for residue in residues:
    for b in residue.internal:
      residue.internal[b] = internal[b]

def _neighbour_lists(internal):
  """{i: [j]} of the bonds {(i, j): order}, j in the order of the sorted
  bonds."""
  neighbours = {}
  for i, j in sorted(internal):
    for a, b in ((i, j), (j, i)):
      if a not in neighbours:
        neighbours[a] = []
      neighbours[a].append(b)
  return neighbours

def _shift_pi_bonds(states, internal):
  """Conjugate additions and tautomers whose H moved from a C.

  An atom with an extra bond, and another one or a C with a missing H,
  joined by an alternating path (_alternating_path): the path's multiple
  bonds lose an order, its single bonds gain one (O=C-CH3 with an H on O is
  HO-C=CH2). Where both ends could take a proton instead (two atoms with
  extra bonds and lone pairs, or one and an atom with a lone pair single
  bonded to the C), the first is marked ambiguous_with the other, the C
  ambiguous_end, and the bonds stay.
  """
  neighbours = _neighbour_lists(internal)
  def order(a, b):
    return internal[(min(a, b), max(a, b))]
  for start in sorted(states):
    while states[start].excess:
      path = _alternating_path(start, states, neighbours, order)
      if path is None: break
      end = states[path[-1]]
      if len(path) % 2 == 0:
        partners = [end]
      else:
        partners = [states[atom] for atom in neighbours[path[-1]]
                    if atom not in path and order(path[-1], atom) == 1]
      partners = [s for s in partners if s.lone_pairs]
      if states[start].lone_pairs and partners:
        partner = partners[0]
        states[start].ambiguous_with = partner.model_name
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
      if atom in seen or (order(path[-1], atom) > 1) != multiple:
        continue
      state = states[atom]
      if multiple and state.excess:
        return path + [atom]
      if not multiple and state.element == "C" and state.missing_h:
        return path + [atom]
      seen.add(atom)
      queue.append(path + [atom])
  return None

def _move_pi_bonds(states, internal):
  """An extra bond on an atom without a lone pair moves a pi bond to a bonded
  O, N, S or Se, which turns -1."""
  for i in sorted(states):
    state = states[i]
    while state.excess and not state.lone_pairs:
      bond, partner = None, None
      for b, order in sorted(internal.items()):
        if i in b and order > 1:
          j = b[1] if b[0] == i else b[0]
          if states[j].element in ("O", "N", "S", "SE"):
            bond, partner = b, j
            break
      if bond is None: break
      internal[bond] -= 1
      state.excess -= 1
      states[partner].charge -= 1

def _pair_missing_bonds(states, internal, external_orders):
  """Single bonds made double, by maximum matchings, between two C without
  a multiple bond that each lack a bond, between a C and an O that each
  lack an H (a carbonyl), and across a bond to another residue between
  two atoms that lack one where one of them lost a heavy neighbour (the
  imine of an aldehyde whose O a link replaced). Where a C could pair
  with either, it takes the C (C=C and O-: the closed shell of the atoms,
  an enolate)."""
  def missing(i):
    return states[i].missing_heavy + states[i].missing_h
  def take(i):
    if states[i].missing_heavy: states[i].missing_heavy -= 1
    else: states[i].missing_h -= 1
  def can_pair(i, j, external, unsaturated):
    if not missing(i) or not missing(j):
      return False
    heavy = [k for k in (i, j) if states[k].missing_heavy]
    carbons = (states[i].element == states[j].element == "C" and
               i not in unsaturated and j not in unsaturated)
    carbonyl = (sorted((states[i].element, states[j].element)) == ["C", "O"]
                and states[i].missing_h and states[j].missing_h)
    return carbons or carbonyl or (external and heavy)
  while True:
    unsaturated = set()
    for b, o in internal.items():
      if o > 1:
        unsaturated.update(b)
    edges = [b for b, o in sorted(internal.items())
             if can_pair(b[0], b[1], False, unsaturated)]
    for i in sorted(states):
      for j in states[i].external:
        if (i < j and j in states and can_pair(i, j, True, unsaturated)
            and external_orders.get((i, j), 1) == 1):
          edges.append((i, j))
    first = [b for b in edges
             if states[b[0]].element == states[b[1]].element]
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
  demand = dict((i, 0) for i in states)
  for (i, j), order in internal.items():
    demand[i] += order - 1
    demand[j] += order - 1
  for i in short:
    demand[i] += states[i].missing_heavy + states[i].missing_h
  neighbours = _neighbour_lists(internal)
  joined = {}
  for i in states:
    if demand[i]:
      joined[i] = [j for j in neighbours.get(i, ()) if demand[j]]
  for start in short:
    component = set(formal_charges.connected(start, joined))
    if any(demand[i] != 1 for i in component):
      continue
    edges = sorted(b for b in internal if component.issuperset(b))
    pairs = _pair(edges)
    if 2 * len(pairs) != len(component):
      continue
    for b in edges:
      internal[b] = 1
    for b in pairs:
      internal[b] = 2
    for i in short:
      if i in component:
        states[i].missing_heavy = 0
        states[i].missing_h = 0

def _hypervalent(template, name):
  """True for an atom with more bonds than its lowest neutral valence plus
  the size of its charge (the P of a phosphate, the Cl+ of a perchlorate; not
  an N+ or B- with four bonds)."""
  lowest = (formal_charges.neutral_valence(template.elements[name]) +
            abs(template.charges[name]))
  return sum(template.bonds[name].values()) + template.n_h[name] > lowest

def _settle(residue, result):
  """Charges of the extra and missing bonds left after pairing (module
  docstring), set on the states; returns ([final problem], [other
  problem]), final as the formal_charges module docstring has it. The atoms
  charged for an H they lack go into result.deprotonated, those charged
  for an unpaired electron of the template into result.radicals (solve)."""
  other = []
  short = []
  for i_seq, state in sorted(residue.states.items()):
    missing = state.missing_heavy + state.missing_h
    if state.unpaired > missing:
      other.append(f"{state.model_name} has an unpaired electron and no "
        f"bond its template has for it")
      continue
    missing -= state.unpaired
    hypervalent = (missing and not state.given and
                   _hypervalent(residue.template, state.name))
    if state.element == "C" or hypervalent:
      if missing and not state.ambiguous_end:
        short.append(state)
    else:
      state.charge -= missing
      if missing and state.missing_h:
        result.deprotonated.add(i_seq)
      if (missing and not state.given and
          residue.template.open_valences[state.name]):
        result.radicals.add(i_seq)
    if state.element == "B":
      state.charge -= state.excess
    elif state.lone_pairs >= state.excess:
      state.charge += state.excess
    else:
      other.append(f"{state.model_name} has {state.excess} bond(s) more than "
        f"its template allows")
  final, more = _missing_h_problems(residue, short)
  return final, other + more

def _missing_h_problems(residue, short):
  """([final problem], [other problem]) of two atoms whose H are ambiguous
  (_shift_pi_bonds) and of the atoms short of a bond; other where a given
  charge may settle it."""
  final, other = [], []
  given = set(s.model_name for s in residue.states.values() if s.given)
  ambiguous = set(tuple(sorted([s.model_name, s.ambiguous_with]))
                  for s in residue.states.values()
                  if s.ambiguous_with is not None)
  for a, b in sorted(ambiguous):
    text = (f"the H of {a} and {b} make two protonations or a reduction, 2 "
      f"charges apart (in specific_atom_charges, 0 for {a} gives the "
      f"reduction, 1 for both the two protonations)")
    if a in given or b in given:
      other.append(text)
    else:
      final.append(text)
  for names, problems in (
      ([s.model_name for s in short if not s.given], final),
      ([s.model_name for s in short if s.given], other)):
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
  An atom at a charge where RDKit allows any valence (P5-, S6-) is a
  problem. Where changed (a charge
  differs from the template's) and the charges have both signs, the
  first resonance form replaces them if it has fewer charged atoms. The
  charges stay where RDKit has no form (a diazo group) or its enumeration
  passes _resonance_steps: the total is that of every form.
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
    for name, i in sorted(index.items()):
      atom = mol.GetAtomWithIdx(i)
      if -1 in formal_charges.valences(atom.GetSymbol(),
                                       atom.GetFormalCharge()):
        return charges, (f"{name} has no closed shell at charge "
          f"{atom.GetFormalCharge()}")
    signs = set(q > 0 for q in charges.values() if q)
    if changed and len(signs) == 2:
      Chem.Kekulize(mol, clearAromaticFlags=True)
      n_charged = len([q for q in charges.values() if q])
      forms = Chem.ResonanceMolSupplier(mol)
      limit = steps()
      forms.SetProgressCallback(limit)
      if len(forms) and not forms.WasCanceled():
        form = forms[0]
        q = dict((name, form.GetAtomWithIdx(i).GetFormalCharge())
                 for name, i in index.items())
        if len([c for c in q.values() if c]) < n_charged:
          charges = q
  return charges, None

def _no_template_problem(context, residue, n_h):
  """(problem, final) of a residue without a template; final (it stops the
  consensus too, formal_charges module docstring) for an atom without bonds
  beside others, or a C and no H or extra_sigma_bonds, unless their charges
  are given."""
  text = f"no template ({residue.reason})"
  heavy = residue.atoms
  unbonded = [context.names[i].strip() for i in heavy
              if not context.neighbours.get(i) and
              not context.extra_sigma.get(i) and
              i not in context.given_charges]
  if unbonded and len(heavy) > 1:
    return (f"{text}, and no bonds in the model on {' '.join(unbonded)} "
      f"(give it restraints)"), True
  if any(n_h.get(i) or context.extra_sigma.get(i) for i in heavy):
    return text, False
  final = (any(context.elements[i] == "C" for i in heavy) and
           not all(i in context.given_charges for i in heavy))
  return f"{text} and no H", final

def solve(context, n_h):
  """Charges of the heavy atoms of a model, residue by residue.

  Parameters
  ----------
  context : formal_charges._model_context
    The model, with the caches of templates (library) and checked residues
    (template_solutions).
  n_h : dict
    {heavy i_seq: number of H sites} (formal_charges._hydrogen_parents).

  Returns
  -------
  libtbx.group_args
    residues : dict
      {residue key: (charges, problem, final)} of the residues with heavy
      atoms other than metals: charges {i_seq: charge} and None, or None and
      the problem; final True for a problem that stops the consensus too
      (formal_charges module docstring).
    exact : set
      The keys of the residues that are their templates (_set_states).
    deprotonated : set
      The i_seq of the atoms charged for an H they lack (_settle).
    radicals : set
      The i_seq of the atoms charged as a closed shell where the template
      has an unpaired electron (_settle).
    overruled : dict
      {i_seq: charge} of the residues whose template puts another charge on
      an atom of a given charge.
  """
  from libtbx import group_args
  if context.library is None:
    context.library = template_library(context.mon_lib_srv)
  residues = _residues(context, n_h)
  result = group_args(residues={},
    exact=set(r.key for r in residues if r.exact), deprotonated=set(),
    radicals=set(), overruled={})
  external_orders = {}
  # a residue without H stops below: the pairs of its atoms, nearly all
  # short of a bond, would not be used, so they are left out of the pairing
  _pair_edits([r for r in residues if not r.without_h], external_orders)
  for residue in residues:
    if residue.without_h:
      result.residues[residue.key] = (None, "no H (formal charges need the H "
                                      "of the model)", True)
      continue
    if residue.template is None:
      problem, final = _no_template_problem(context, residue, n_h)
      result.residues[residue.key] = (None, problem, final)
      continue
    final, other = _settle(residue, result)
    if final or other:
      result.residues[residue.key] = (None, "; ".join(final + other),
                                      bool(final))
    else:
      charges, problem = _residue_solution(context, residue, external_orders)
      result.residues[residue.key] = (charges, problem, False)
  for key, (charges, problem, final) in sorted(result.residues.items()):
    if charges is None:
      continue
    for i_seq, q in sorted(context.given_charges.items()):
      if charges.get(i_seq, q) != q:
        result.overruled.update(charges)
        result.residues[key] = (None, f"{context.names[i_seq].strip()} has "
          f"charge {q} in specific_atom_charges, {charges[i_seq]} from its "
          f"template", False)
        break
  return result
