"""The atoms of each conformer of a model with alternate conformations.

conformer_selections() gives the atoms of each conformer, one conformer
per altloc label that is not only the H or D of H/D exchange pairs, or the
first label where every label is such (conformer_altlocs());
clear_altlocs() makes the hierarchy of one conformer's atoms one without
altlocs. These are not the conformers of
iotbx.pdb.hierarchy (chain.conformers()), which hold the atoms without an
altloc and those of one altloc only. Residue by residue (residues()),
conformer X holds:

1. The atoms without an altloc (an altloc that is a space counts as none)
   and those of altloc X. In a residue under two names (residues(); a
   microheterogeneity site is one), X leaves out, in turn:
   (a) an atom without an altloc where X holds, under the other residue
       name, an atom of its atom name or, for a non-H atom, a non-H atom
       closer than SAME_PLACE_DISTANCE to it;
   (b) a non-H atom without an altloc that is bonded to non-H atoms, all of
       them left out by (a);
   (c) an H or D without an altloc that is bonded only to atoms X leaves
       out.
   2BWX residue 249: the N, CA, C and O of CYS have no altloc, those of CSO
   are in C; conformer C takes those of CSO, and not an H of the N of CYS
   without an altloc. A MET without an altloc with an MSE in B at its
   place: B holds the SE, not the SD. A CSO without an altloc with a CYS in
   C at its place: C holds neither the OD of CSO, bonded to its SG, nor the
   HD on that OD.
2. A residue with heavy atoms in other altlocs but none in X joins X with
   the atoms of the first of its altlocs, in alphabetical order, that may
   join, when
   (a) it has an atom in linked_atoms (atoms bonded to atoms the model
       lacks);
   (b) its altlocs' occupancies (each the smallest of its heavy atoms) add up
       to at least FULL_OCCUPANCY (a Na+ at two sites of 0.5), or, for
       alternatives at one place none of which does so alone, theirs together:
       residues of one MODEL whose atoms all have altlocs, no two of them
       sharing an altloc, each with a non-H atom closer than
       SAME_PLACE_DISTANCE to a non-H atom of every other one (two forms of one
       cluster under two numbers, 6ZA1 SF4 303 in A at 0.47 and 6ML 304 in B at
       0.53: a conformer of neither takes the SF4);
   (c) it has an atom without an altloc whose occupancy covers its
       altlocs' together, within the OCCUPANCY_TOLERANCE of
       altloc_completion (an atom altloc completion shares keeps the
       occupancy of its altloc: an acetate in A and B at 0.40, whose OXT
       in A only completion shares, stays out of a conformer C); or
   (d) an atom of that altloc is bonded to an atom of another residue that
       is in X (an atom rule 1 gives X, or one of a residue that has joined
       X), unless X gives that atom more H than that altloc (an H in the
       place of the bond: a cysteine SG without an altloc, bonded to an
       acetate in A and with an HG in B only, keeps the acetate out of B; a
       residue in A only, bonded to an N with an H in A and a D in B, joins
       B).
   Exception to (b), (c) and (d): an altloc may not join X where a non-H
   atom of altloc X, of a residue that has joined X before, or of the
   residue itself without an altloc (the residue under another name) is
   closer than SAME_PLACE_DISTANCE (1.0 A) to one of its non-H atoms, an
   alternative of it at one place; a SER in A and B, with a water of C on
   its OG in A, joins C with B. Two ligands at one place, one in A and one
   in B, each bonded to an SG without an altloc, stay each in its own, and
   a conformer C takes the one of A, as residues join in the order of their
   first altloc; a water in A at full occupancy on the OD1 in B of an Asp
   stays out of B; CSO 249 in C stays out of A, whose CYS 249 without an
   altloc is at its place (2BWX).
   Exception to every case but (a), unless the residue's own altlocs add
   up to FULL_OCCUPANCY: an altloc may not
   join X where a water of altloc X has a non-H atom closer than
   water_altlocs.DISTANCE_CUTOFF (2.2 A) to one of its non-H atoms, which
   cannot be there with it: a ligand in A bonded to an SG without an altloc
   and without HG stays out of B, whose water sits on its site; a LYS with
   its side chain in A only and a water of B on its NZ is in B with its
   atoms without an altloc only; two waters in A and B at 0.5 at one place
   stay out of C, whose water is 1.5 A from them.
   Both exceptions count the atoms of the residue's own MODEL only.
   Otherwise none of its atoms, nor those without an altloc where none of
   them covers its altlocs' occupancy (atoms altloc completion shares), nor
   then its H and D of X: an ion, a water or an unbonded ligand modelled in
   one altloc at partial occupancy, alone at its place, and an adduct of one
   side-chain conformer, stay out of the other conformers. Its atoms without
   an altloc stay in X where non-H atoms of them are closer than
   SAME_PLACE_DISTANCE to non-H atoms of one of its altlocs, its alternative
   at that place: a CYS without an altloc at 0.40 with a CSO in C at 0.60 at
   its place is in A and B. No residue joins X through an atom that a
   residue so keeps out: an ethanol in A only, bonded to the OXT that an
   acetate in A and B at 0.40 shares, stays out of C with the acetate. Nor
   through one that rule 1 leaves out once residues have joined: an acetate
   in B bonded to the CB without an altloc of a LEU stays out of a conformer
   C that an ILE of that residue, in A with its own CB, joins.
3. In a residue that joins X with another altloc, its own H and D of X
   in place of those of that altloc with the same name
   (altloc_completion.normalized_name): an H in A and a D in B on the N
   of a residue all in A, B takes the D.
4. H and D. An H site is a heavy atom without an altloc together with
   one H name (altloc_completion.normalized_name); its copies are the H
   and D with an altloc of that name on that atom, the atom they are
   bonded to or, for an H without bonds, the one of its residue that
   altloc_completion.h_parent gives. An H whose residue has an H or D of
   its name without an altloc is at no site (an H3 without an altloc and
   a D3 in B on the N of a Met: A holds H3 only). Where X holds the atom
   of a site and no copy at it:
   - at a site whose atom has no heavy atom with an altloc bonded, the
     copy of an altloc that has one, altloc by altloc in alphabetical
     order, unless X holds a copy on an alternative of the site: two
     such sites of a residue are alternatives when their atoms are one
     atom (one H under two names, an HD22 in A and a DD21 in B at one
     place) or bonded to one atom (a tautomer), no altloc has a copy on
     both and their copies' occupancies add up to at most one, within the
     OCCUPANCY_TOLERANCE of altloc_completion. A His with HD1 in A
     and HE2 in B, in a model with a third altloc C: A has no HE2, C
     takes HD1; a Tyr with the H of its N in A and the D of its OH in
     B: both conformers take both; an Asn with the H of its N in A at
     0.34 and DD22 in B at 0.66: both take both; a Lys
     with HZ1 in A and its N-H and HZ1, HZ2 and HZ3 in B: A takes the
     N-H, HZ2 and HZ3 of B;
   - at a site whose atom has heavy atoms with an altloc bonded, metals
     among them, the first of these that gives a copy:
     (a) the copy of the first altloc of those X holds, if that altloc
         has one (B takes the H in A of an N after a residue modelled in
         A only);
     (b) where the copies' occupancies add up to at least FULL_OCCUPANCY,
         the copy of the highest occupancy (the D in B at 1.00, B
         labelling only H and D, on the N of a Val with CA in A and C goes
         to A and C; the D in B at 0.52, beside an H in A at 0.48, on the
         N after a C in A and C goes to C);
     (c) where X holds some of those heavy atoms, the copy of the first of
         their altlocs, in alphabetical order, whose occupancy covers its
         share and that of the first of their altlocs X holds (a share: the
         smallest occupancy of an altloc's heavy atoms bonded to the site's
         atom), as altloc_completion lends an atom (the D in B at 0.90 on
         the N of an Asn with CA A 0.63 and CA B 0.27 goes to A; none for
         the N of PRO in A, nor for an SG in a disulfide formed in A, nor
         for the ND1 of a His bound to a Zn in A);
     (d) where X holds none of them, the first copy of an altloc not
         among them (the HG in A only of a CYS whose SG bonds SG B of
         another CYS: conformer C, which holds the other CYS with its SG
         A, takes HG A).

Bonds are the caller's, {i_seq: bonded i_seqs}: covalent bonds without
those of metal atoms, as a bond to a metal would link an ion and its
ligands (mmtbx.model.conformers.conformer_selections takes them from the
restraints of a model). The bonds of metal atoms, given apart
(metal_bonded), count only in rule 4. H and D are recognised by their
element: element_is_hydrogen() for both, element D for normalized_name().
A hierarchy read without element columns needs them set first:
mmtbx.model.manager.process() gives a D without one the element H, so an
H/D exchange pair becomes two H and its altloc a conformer.

Known limits:
- A residue that joins X (rule 2) stays off the atoms of X only within
  SAME_PLACE_DISTANCE, off its waters within water_altlocs.DISTANCE_CUTOFF
  (unless its own altlocs add up to FULL_OCCUPANCY), and only where they are in
  the hierarchy, not as symmetry copies: a ligand in A bonded to an atom
  without an altloc joins B also where B holds an ion or another residue next
  to it, 1.0 to 2.2 A away (an acetate in A beside another acetate in B).
- Nor is it kept off the atoms without an altloc of other residues, which
  its own altloc holds too: an Arg with its side chain in A on a water
  without an altloc is in C with that water.
- A conformer takes its own alternative at a place also at occupancy 0:
  7TQJ SFS 302 in B at 0.00, on SF4 301 in A at 1.00, is B's.
- Two residues can be in X through each other alone: an ethanol in A,
  bonded to the C in A and to the OXT without an altloc of an acetate in A
  and B at 0.40 (an atom altloc completion shares), joins C through that
  OXT, and the acetate through the ethanol.
- Where a residue under two names joins X only through a residue that has
  joined through one of its own atoms without an altloc, rule 1 takes
  these atoms out after all, and another residue that joined through one
  of them stays: LEU without an altloc at 0.5, ILE in A at 0.3 and in B at
  the place of LEU, an ethanol in A on the CB of LEU and a second on its CA
  and on the CG1 of the ILE in A; C holds the ILE in A and both ethanols,
  the first bonded to nothing in C (as in A).
- Atoms without an altloc that belong to one altloc give the other
  conformers a broken residue, which the rule does not repair: 1US0 LYS
  194, whose CD, CE and NZ without an altloc carry the occupancy of A, CD
  2.8 A from CG of B, all of them in conformer B too.
- Atoms without an altloc at a lower occupancy than the residue's altlocs
  together are taken for atoms altloc completion shares, wherever they are
  not at the place of one of these altlocs: a residue whose N, CA and C
  have no altloc and are at 0.60, with its CB in B at 0.30 and in C at
  0.40, is not in A at all where it joins A by no case of rule 2, a gap in
  its chain.
- In a residue under two names, an atom without an altloc under the name a
  conformer does not take, with no namesake and no atom at its place in that
  conformer, stays unless it is bonded to non-H atoms and all of them leave:
  an MSE in B listed without SE and CE, at the place of a MET without an
  altloc, holds the SD and CE of MET, and a SER in C at the place of a SEP
  without an altloc holds the P, O1P, O2P and O3P of the SEP; a CSO in C
  listed without its SG, at the place of a CYS without an altloc, has no SG
  in C, and an MSE in B listed without an OXT, at the place of a C-terminal
  MET without an altloc, has no OXT in B. Filling in an atom that a name
  lacks is the task of altloc completion, which does not do so from the
  atoms under another name.
- Rule 4 cannot tell an H left out of a conformer from another
  protonation state and treats it as left out, which H/D exchange labels
  need (the usual H-only altlocs: an H in one altloc and a D in another,
  each site at its own ratio): a Lys with HZ1, HZ2 and HZ3 in A and HZ1
  and HZ2 in B on an NZ without an altloc gives B the HZ3 of A, so B is
  NH3+ where the model has NH2. Alternatives are the exception, read as
  one H or a tautomer: an Arg with HE in A only and DH11 in B only (NE and
  NH1 bonded to CZ) gives A no DH11 and B no HE, each conformer an H
  short.
- Where the altlocs of an H/D exchange site are also conformers, a
  conformer of neither takes the copies of the first, also at occupancy
  0: 9SQ2 LYS 185, with H in A at 0.00 and D in B at 1.00 on its NZ,
  gives C the H of A.
- An H in A and a D in B of one name on two atoms make A and B two
  conformers (conformer_altlocs()) also where their two sites are no
  alternatives: rule 4 then gives both conformers both, and the two hold
  the same atoms.
- On a hierarchy completed by altloc completion, a copy takes part of its
  atom's occupancy, so rule 2 can give a residue to conformers other than
  those of the hierarchy before completion: an acetate in A, B and C at
  0.33, 0.33 and 0.34 whose OXT A is copied into B no longer adds up to
  FULL_OCCUPANCY and leaves a conformer D.
"""

# a residue whose altlocs' occupancies (each the smallest of its heavy
# atoms) add up to at least this, to two decimals, is in every conformer
# without an atom at its place, as is one of alternatives at one place
# whose occupancies do (rule 2b), and a site whose H and D copies add up to
# at least this has one of them in every conformer (rule 4b); a deposited
# full occupancy is often 0.99
FULL_OCCUPANCY = 0.99

# non-H atoms of two altlocs closer than this are alternatives of one place
# (no bond between non-H atoms is as short): a residue does not join a
# conformer on an atom of the conformer's altloc (rule 2), and in a residue
# under two names a non-H atom without an altloc leaves a conformer that
# holds one of the other name there (rule 1)
SAME_PLACE_DISTANCE = 1.0

def _full(total):
  """Whether occupancies adding up to total, rounded to two decimals, are
  at least FULL_OCCUPANCY."""
  return round(total, 2) >= FULL_OCCUPANCY

def _two_names_join(names, first, second):
  """Whether parts of a residue number under names, two or more, are one
  residue (residues()): polymer residues (amino acids, nucleotides), or
  parts that both have non-hydrogen atoms with an altloc, neither a water
  nor an ion, and a non-hydrogen atom name in common at one place."""
  from iotbx.pdb import common_residue_names_get_class
  from iotbx.pdb.altloc_completion import conformer_labels
  from iotbx.pdb.water_altlocs import POLYMER
  classes = set(common_residue_names_get_class(name) for name in names)
  if classes <= set(POLYMER):
    return True
  if classes & set(["common_water", "common_element"]):
    return False
  for groups in (first, second):
    if not conformer_labels(residue_atom_groups(None,
        [ag for ag, i_seqs in groups])):
      return False
  return _at_one_place(first, second)

def _at_one_place(first, second):
  """Whether two parts, each [(atom group, i_seqs)], have a non-hydrogen
  atom of one name in each closer than water_altlocs.DISTANCE_CUTOFF, as
  alternates of one residue have."""
  from iotbx.pdb.water_altlocs import DISTANCE_CUTOFF
  by_name = {}
  for ag, i_seqs in first:
    for atom in ag.atoms():
      if atom.element_is_hydrogen():
        continue
      if atom.name not in by_name:
        by_name[atom.name] = []
      by_name[atom.name].append(atom)
  for ag, i_seqs in second:
    for atom in ag.atoms():
      for other in by_name.get(atom.name, []):
        if atom.distance(other) < DISTANCE_CUTOFF:
          return True
  return False

def _one_residue(first, second, bonded):
  """Whether two parts of a residue number, group_args(groups, places), are
  one residue (residues()); places: the indices of their residue groups
  in the chain."""
  named = set((ag.altloc.strip(), ag.resname) for ag, i_seqs in first.groups)
  other = set((ag.altloc.strip(), ag.resname) for ag, i_seqs in second.groups)
  names = set(name for a, name in named)
  other_names = set(name for a, name in other)
  one_name = names <= other_names or other_names <= names
  common = set(a for a, name in named) & set(a for a, name in other)
  # an altloc in both: one residue only where it has the same names in both
  # (alternates listed atom by atom, split at each change of name); atoms
  # without an altloc in both only under one name
  if common and (("" in common and not one_name) or
                 set(p for p in named if p[0] in common) !=
                 set(p for p in other if p[0] in common)):
    return False
  if one_name:
    # a residue listed in two places, its parts together; not one residue
    # number used twice under one name
    return (_next_or_bonded(first, second, bonded) or
            _at_bonding_distance(first, second))
  if not _two_names_join(names | other_names, first.groups, second.groups):
    return False
  # under two names, next to each other or bonded: a residue number used
  # twice in a chain gives two residues
  return _next_or_bonded(first, second, bonded)

def _next_or_bonded(first, second, bonded):
  """Whether the residue groups of two parts (_one_residue) are next to
  each other in the chain, or an atom of one is bonded to one of the
  other."""
  for i in first.places:
    for j in second.places:
      if abs(i - j) <= 1:
        return True
  members = set()
  for ag, i_seqs in first.groups:
    members.update(i_seqs)
  for ag, i_seqs in second.groups:
    for i in i_seqs:
      if members.intersection(bonded.get(i, ())):
        return True
  return False

def _at_bonding_distance(first, second):
  """Whether an atom of one part (_one_residue) is at bonding distance
  (altloc_completion.bonded) from one of the other, not both H."""
  from iotbx.pdb.altloc_completion import bonded
  atoms = []
  for ag, i_seqs in first.groups:
    atoms.extend(ag.atoms())
  for ag, i_seqs in second.groups:
    for atom in ag.atoms():
      for other in atoms:
        if (not (atom.element_is_hydrogen() and other.element_is_hydrogen())
            and bonded(atom, other)):
          return True
  return False

def residues(hierarchy, bonded):
  """The atom groups of each residue.

  The atom groups of a residue number and insertion code in a chain, part
  by part (those of one residue name in one residue group), form one
  residue where both hold:
  (1) an altloc in both parts, the blank one included, has the same
      residue names in both (alternates listed atom by atom, split at each
      change of name), and atoms without an altloc are in both only where
      one part has only residue names of the other; and
  (2) one part has only residue names of the other, and their residue
      groups are next to each other, they are bonded or an atom of one is
      at bonding distance from one of the other, not both H
      (altloc_completion.bonded): a residue whose atoms are listed in two
      places in the chain (the restraints of a model do not bond the two
      parts), not an ion or a water numbered as another of its name
      elsewhere in the chain; or, under two names, their residue groups
      are next to each other or they are bonded, and either both are
      residues of a polymer (amino acids, nucleotides) or both have
      non-hydrogen atoms with an altloc, neither is a water or an ion, and
      they have a non-hydrogen atom name in common at one place (closer
      than water_altlocs.DISTANCE_CUTOFF): 1ejg residue 22, PRO in altloc A and
      SER in B and C, as read from mmCIF (one residue group), from a PDB
      file (the first holding the N without an altloc) or after altloc
      completion has copied the N into each altloc; 1jxt residue 22, the
      first holding the backbone without an altloc; a NAG with C2 without
      an altloc and C1 in A and an NDG with C1 in B, in either order; a
      NAG in A and an NDG in B, or a CYS in A and a SEC in B, after altloc
      completion.
  Parts join until no two more do, whatever their order. Two residues
  each: a residue number used twice in a chain (SER 5, GLY 6, then an
  ALA 5 in C); a SER all in A and B and a water of its number in C after
  it, which a PDB file puts in one residue group; ASP 1 and an unbonded
  water numbered 1 in altloc B; a residue without altlocs and a ligand in
  altlocs, of its number, bonded to it; a ligand in C on the NZ, without
  an altloc, of a LYS with HZ1 in A and B.

  A residue name without an atom group of an altloc, with an atom name the
  residue has under another name, is a residue of its own (ALA 1 in A and
  a DAL 1, bonded to it, without an altloc), unless the two are at one
  place (a CYS all without an altloc and a CSO in C).

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
  bonded : dict
    {i_seq: bonded i_seqs}, each bond under both of its atoms.

  Returns
  -------
  list
    [[(atom group, [i_seq])]] per residue, in the order of the residues'
    first atom groups in hierarchy; i_seq: position in hierarchy.atoms().
  """
  from libtbx import group_args
  result = []
  offset = 0
  start = {} # the position of each atom group's first atom, or of its place
  for model in hierarchy.models():
    for chain in model.chains():
      # the parts of each residue number: the atom groups of one residue
      # name in one residue group
      parts = {}
      for k, residue_group in enumerate(chain.residue_groups()):
        label = (residue_group.resseq, residue_group.icode)
        if label not in parts:
          parts[label] = []
        by_name = {}
        for ag in residue_group.atom_groups():
          size = ag.atoms_size()
          entry = (ag, list(range(offset, offset + size)))
          start[ag.memory_id()] = offset
          offset += size
          if ag.resname not in by_name:
            by_name[ag.resname] = group_args(groups=[], places=set([k]))
            parts[label].append(by_name[ag.resname])
          by_name[ag.resname].groups.append(entry)
      for label, label_parts in parts.items():
        joined = True
        while joined:
          joined = False
          for a in range(len(label_parts)):
            for b in range(a + 1, len(label_parts)):
              if _one_residue(label_parts[a], label_parts[b], bonded):
                label_parts[a].groups.extend(label_parts[b].groups)
                label_parts[a].places.update(label_parts[b].places)
                del label_parts[b]
                joined = True
                break
            if joined:
              break
        for part in label_parts:
          result.append(part.groups)
  split = []
  for groups in result:
    split.extend(_split_names_without_altloc(groups))
  split.sort(key=lambda groups: min(start[ag.memory_id()]
                                    for ag, i_seqs in groups))
  return split

def _split_names_without_altloc(groups):
  """The residues of joined parts, groups [(atom group, i_seqs)]
  (residues()): a residue name without an atom group of an altloc, with
  an atom name the residue has under another name and not at one place
  with it (_at_one_place), is a residue of its own (ALA 1 in A and a DAL
  1, bonded to it, without an altloc)."""
  names = []
  with_altloc = set()
  atom_names = {}
  for ag, i_seqs in groups:
    if ag.resname not in names:
      names.append(ag.resname)
      atom_names[ag.resname] = set()
    if ag.altloc.strip():
      with_altloc.add(ag.resname)
    atom_names[ag.resname].update(a.name for a in ag.atoms())
  alone = []
  for name in names:
    if name in with_altloc:
      continue
    for other in names:
      if other != name and atom_names[name] & atom_names[other]:
        parts = []
        for resname in (name, other):
          parts.append([entry for entry in groups
                        if entry[0].resname == resname])
        if not _at_one_place(parts[0], parts[1]):
          alone.append(name)
          break
  if not alone:
    return [groups]
  result = [[entry for entry in groups if entry[0].resname in with_altloc]]
  for name in alone:
    result.append([entry for entry in groups if entry[0].resname == name])
  return result

class residue_atom_groups(object):
  """
  The atom groups of one residue (residues()) in a residue group.

  For code that reads a residue group's atom groups (altloc_completion's
  conformer_labels() and label_occupancy()) to read the residue's own.

  Parameters
  ----------
  rg : iotbx.pdb.hierarchy.residue_group or None
    The residue group; None for the atom groups of a residue over more
    than one residue group, read only through atom_groups().
  atom_groups : list of iotbx.pdb.hierarchy.atom_group
    Those of the residue in rg; atom_groups() returns them.
  """
  def __init__(self, rg, atom_groups):
    self.rg = rg
    self._atom_groups = atom_groups
  def atom_groups(self):
    """The atom groups of the residue in rg."""
    return self._atom_groups

def residue_indices(hierarchy, bonded):
  """The index of the residue of each atom (residues()).

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
  bonded : dict
    {i_seq: bonded i_seqs}, each bond under both of its atoms.

  Returns
  -------
  scitbx.array_family.flex.size_t
    One per atom of hierarchy.
  """
  from scitbx.array_family import flex
  result = flex.size_t(hierarchy.atoms_size(), 0)
  for k, groups in enumerate(residues(hierarchy, bonded)):
    for ag, i_seqs in groups:
      result.set_selected(flex.size_t(i_seqs), k)
  return result

def _model_atoms(hierarchy, grouped, bonded, metal_bonded):
  """What the rules look up per atom: the atoms of hierarchy, their
  occupancies, whether each is an H, its altloc (stripped) and the bonds;
  grouped as residues() gives it."""
  from libtbx import group_args
  from scitbx.array_family import flex
  atoms = hierarchy.atoms()
  altloc_of = [""] * atoms.size()
  for groups in grouped:
    for ag, i_seqs in groups:
      for i in i_seqs:
        altloc_of[i] = ag.altloc.strip()
  from iotbx.pdb import common_residue_names_get_class
  is_h = [atom.element_is_hydrogen() for atom in atoms]
  water = flex.bool([common_residue_names_get_class(atom.parent().resname)
                     == "common_water" and not is_h[i]
                     for i, atom in enumerate(atoms)])
  model_of = flex.size_t()
  for k, model in enumerate(hierarchy.models()):
    model_of.extend(flex.size_t(model.atoms_size(), k))
  return group_args(atoms=atoms, n=atoms.size(), occ=atoms.extract_occ(),
    is_h=is_h, heavy=flex.bool([not h for h in is_h]), water=water,
    sites=atoms.extract_xyz(), altloc_of=altloc_of, bonded=bonded,
    metal_bonded=metal_bonded, model_of=model_of,
    n_models=len(hierarchy.models()))

def _h_site_of(grouped, m):
  """{i_seq of an H with an altloc: (its heavy atom without an altloc, its
  normalized name)}, the H's site (rule 4), none for an H whose residue
  has an H of its name without an altloc; m as _model_atoms gives it."""
  from iotbx.pdb.altloc_completion import h_parent, normalized_name
  site_of = {}
  for groups in grouped:
    blank_heavy = []
    blank_h = set()
    for ag, i_seqs in groups:
      for i in i_seqs:
        if m.altloc_of[i]:
          continue
        if m.is_h[i]:
          blank_h.add(normalized_name(m.atoms[i]))
        else:
          blank_heavy.append(i)
    blank_heavy.sort()
    for ag, i_seqs in groups:
      if not ag.altloc.strip():
        continue
      for h in i_seqs:
        if not m.is_h[h] or normalized_name(m.atoms[h]) in blank_h:
          continue
        parents = sorted(p for p in m.bonded.get(h, ())
                         if not m.is_h[p] and not m.altloc_of[p])
        if not parents and not m.bonded.get(h):
          candidates = [m.atoms[i] for i in blank_heavy]
          parent = h_parent(m.atoms[h], candidates)
          if parent is not None:
            parents = [blank_heavy[candidates.index(parent)]]
        if parents:
          site_of[h] = (parents[0], normalized_name(m.atoms[h]))
  return site_of

def _h_counts(site_of, m):
  """{i_seq of a heavy atom: {altloc: number of H copies on it}}."""
  h_count_on = {}
  for h, site in site_of.items():
    if site[0] not in h_count_on:
      h_count_on[site[0]] = {}
    counts = h_count_on[site[0]]
    counts[m.altloc_of[h]] = counts.get(m.altloc_of[h], 0) + 1
  return h_count_on

def _joining_entry(groups, m, linked_atoms):
  """How the residue of groups joins a conformer it has no heavy atoms of
  (rules 2 and 3): group_args(own, atoms_of, h_names, cut, full, blank,
  on_blank, outside_of, model, occupancy, together, covered, blank_atoms,
  two_name),
  its own labels, the atoms of each altloc, the H and D names of each altloc,
  whether it has an atom in linked_atoms, whether its altlocs add up to full
  occupancy, whether it has atoms without an altloc, those of its own labels
  with a non-H atom closer than SAME_PLACE_DISTANCE to one of its non-H atoms
  without an altloc, for each altloc the atoms of other residues bonded to
  its atoms, the index of its MODEL, the occupancies of its altlocs added up,
  whether it is one of alternatives at one place that add up to full
  occupancy (False until _full_alternatives sets it), and whether it has an
  atom without an altloc whose occupancy covers its altlocs' (rule 2c), its
  atoms without an altloc, and what _two_name_residues gives for it (rule
  1); None for a residue without labels of its own."""
  from libtbx import group_args
  from scitbx.array_family import flex
  from iotbx.pdb.altloc_completion import conformer_labels, label_occupancy
  from iotbx.pdb.altloc_completion import normalized_name
  from iotbx.pdb.altloc_completion import OCCUPANCY_TOLERANCE
  # a label of a residue can be in two of its residue groups (alternates
  # listed atom by atom), and a residue group can hold atom groups of other
  # residues: the labels and their occupancies are those of the residue's
  # own atom groups, the occupancy of a label its smallest over them
  residue = residue_atom_groups(None, [ag for ag, i_seqs in groups])
  occupancy = {}
  for label in conformer_labels(residue):
    occupancy[label] = label_occupancy(residue, label)
  if not occupancy:
    return None
  own = sorted(occupancy)
  total = sum(occupancy.values())
  members = set()
  for ag, i_seqs in groups:
    members.update(i_seqs)
  blank = any(not ag.altloc.strip() for ag, i_seqs in groups)
  # an atom without an altloc counts for rule 2(c) where its occupancy
  # covers the altlocs (one altloc completion shares keeps its altloc's)
  covered = False
  blank_atoms = []
  for ag, i_seqs in groups:
    if not ag.altloc.strip():
      blank_atoms.extend(i_seqs)
      for i in i_seqs:
        if m.occ[i] >= total - OCCUPANCY_TOLERANCE:
          covered = True
  blank_heavy = []
  for ag, i_seqs in groups:
    if not ag.altloc.strip():
      blank_heavy.extend(i for i in i_seqs if not m.is_h[i])
  cut = len(members & linked_atoms) > 0
  h_names = {}
  atoms_of = {}
  for ag, i_seqs in groups:
    if not ag.altloc.strip():
      continue
    if ag.altloc not in atoms_of:
      atoms_of[ag.altloc] = []
    atoms_of[ag.altloc].extend(i_seqs)
    for h in i_seqs:
      if m.is_h[h]:
        if ag.altloc not in h_names:
          h_names[ag.altloc] = set()
        h_names[ag.altloc].add(normalized_name(m.atoms[h]))
  # its own atoms without an altloc at the place of an altloc of it: the
  # residue under another name, its alternative there
  blank_sites = m.sites.select(flex.size_t(blank_heavy))
  on_blank = set()
  for label in own:
    sites = m.sites.select(
      flex.size_t([i for i in atoms_of[label] if not m.is_h[i]]))
    if _on_site(sites, blank_sites, SAME_PLACE_DISTANCE):
      on_blank.add(label)
  # per altloc, the atoms of other residues bonded to its atoms
  outside_of = {}
  for label in atoms_of:
    outside = set()
    for i in atoms_of[label]:
      for j in m.bonded.get(i, ()):
        if j not in members:
          outside.add(j)
    outside_of[label] = outside
  return group_args(own=own, atoms_of=atoms_of, h_names=h_names, cut=cut,
                    full=_full(total), blank=blank, on_blank=on_blank,
                    outside_of=outside_of, model=m.model_of[min(members)],
                    occupancy=total, together=False, covered=covered,
                    blank_atoms=blank_atoms,
                    two_name=_two_name_residues([groups], m))

def _root(root, k):
  """The representative of k in root, a list of parents
  (_full_alternatives)."""
  while root[k] != k:
    k = root[k]
  return k

def _full_alternatives(joining, m):
  """Rule 2(b) for alternatives at one place: entries of joining
  (_joining_entry) of residues whose atoms all have altlocs, of one MODEL and
  with no altloc in common, each with a non-H atom closer than
  SAME_PLACE_DISTANCE to a non-H atom of every other one: sets together on each
  where their occupancies add up to FULL_OCCUPANCY and none of them is full
  alone."""
  from cctbx import crystal
  from scitbx.array_family import flex
  entries = [entry for entry in joining if not entry.blank]
  entry_of = []
  heavy = flex.size_t()
  for k, entry in enumerate(entries):
    for label in entry.atoms_of:
      for i in entry.atoms_of[label]:
        if not m.is_h[i]:
          entry_of.append(k)
          heavy.append(i)
  pairs = set()
  for p, q, rt_mx, d in crystal.pairs_within(m.sites.select(heavy),
                                             SAME_PLACE_DISTANCE):
    k = entry_of[p]
    l = entry_of[q]
    if k < l and entries[k].model == entries[l].model:
      pairs.add((k, l))
  root = list(range(len(entries)))
  labels = [set(entry.own) for entry in entries]
  members = [[k] for k in range(len(entries))]
  for k, l in sorted(pairs):
    a = _root(root, k)
    b = _root(root, l)
    if a == b or labels[a] & labels[b]:
      continue
    # each of the alternatives at one place with each other, not a chain
    together = True
    for p in members[a]:
      for q in members[b]:
        if (min(p, q), max(p, q)) not in pairs:
          together = False
    if together:
      root[b] = a
      labels[a] |= labels[b]
      members[a].extend(members[b])
  total = {}
  alone = set()
  for k, entry in enumerate(entries):
    a = _root(root, k)
    total[a] = total.get(a, 0) + entry.occupancy
    if entry.full:
      alone.add(a)
  for k, entry in enumerate(entries):
    a = _root(root, k)
    if a not in alone and _full(total[a]):
      entry.together = True

def _h_site_entries(groups, m, site_of):
  """The H sites of the residue of groups (rule 4): (free, beside), free a
  group_args(sites, alternatives) of its sites whose atom has no heavy
  atom with an altloc bonded, each group_args(atom, copies, copy_of,
  total), None if it has none; beside a list of group_args(atom, copies,
  copy_of, partners, share) of the others; atom the site's heavy atom."""
  from libtbx import group_args
  from iotbx.pdb.altloc_completion import OCCUPANCY_TOLERANCE
  copies = {}
  for ag, i_seqs in groups:
    for h in i_seqs:
      if h in site_of:
        if site_of[h] not in copies:
          copies[site_of[h]] = []
        copies[site_of[h]].append((ag.altloc.strip(), h))
  sites = []
  beside = []
  for site, site_copies in sorted(copies.items()):
    copy_of = {}
    for a, h in sorted(site_copies):
      if a not in copy_of:
        copy_of[a] = h
    # heavy atoms with an altloc bonded to the site's atom, metals too
    neighbours = set(m.bonded.get(site[0], ()))
    neighbours.update(m.metal_bonded.get(site[0], ()))
    partners = []
    for p in neighbours:
      if not m.is_h[p] and m.altloc_of[p]:
        partners.append((m.altloc_of[p], p))
    copy_i_seqs = [h for a, h in site_copies]
    if partners:
      # the share of each altloc: its bonded atoms' smallest occupancy
      share = {}
      for a, p in partners:
        if a not in share or m.occ[p] < share[a]:
          share[a] = m.occ[p]
      beside.append(group_args(atom=site[0], copies=copy_i_seqs,
        copy_of=copy_of, partners=sorted(partners), share=share))
    else:
      sites.append(group_args(atom=site[0], copies=copy_i_seqs,
        copy_of=copy_of, total=sum([m.occ[h] for h in copy_i_seqs])))
  if not sites:
    return None, beside
  alternatives = []
  for site in sites:
    neighbours = set(m.bonded.get(site.atom, ()))
    others = set()
    for k, other in enumerate(sites):
      # one H under two names on one atom (HD22 in A, DD21 in B at one
      # place), or a tautomer's H on two atoms bonded to one atom
      near = (other.atom == site.atom or
              len(neighbours & set(m.bonded.get(other.atom, ()))) > 0)
      if (near and not set(site.copy_of) & set(other.copy_of) and
          site.total + other.total <= 1 + OCCUPANCY_TOLERANCE):
        others.add(k)
    alternatives.append(others)
  return group_args(sites=sites, alternatives=alternatives), beside

def _two_name_residues(grouped, m):
  """The residues under two names or more (rule 1): group_args(blank,
  labelled) per residue that has atoms with and without an altloc, each a
  list of (i_seq, residue name, normalized atom name)."""
  from libtbx import group_args
  from iotbx.pdb.altloc_completion import normalized_name
  result = []
  for groups in grouped:
    if len(set(ag.resname for ag, i_seqs in groups)) < 2:
      continue
    blank = []
    labelled = []
    for ag, i_seqs in groups:
      for i in i_seqs:
        entry = (i, ag.resname, normalized_name(m.atoms[i]))
        if ag.altloc.strip():
          labelled.append(entry)
        else:
          blank.append(entry)
    if blank and labelled:
      result.append(group_args(blank=blank, labelled=labelled))
  return result

def _leave_out_other_names(selection, two_name, m):
  """Rule 1 in a residue under two names: an atom without an altloc leaves
  the conformer where it holds an atom of the same name under the other
  name, or, where it is a non-H atom, a non-H atom under the other name
  closer than SAME_PLACE_DISTANCE to it; so does a non-H atom without an
  altloc bonded to non-H atoms that are all atoms of the residue without
  an altloc that leave, and an H or D without an altloc bonded only to
  atoms that leave; two_name as _two_name_residues gives it."""
  from scitbx.array_family import flex
  for residue in two_name:
    held = set()
    for i, resname, name in residue.labelled:
      if selection[i]:
        held.add((resname, name))
    for i, resname, name in residue.blank:
      for other_resname, other_name in held:
        if other_resname != resname and other_name == name:
          selection[i] = False
          break
    for i, resname, name in residue.blank:
      if m.is_h[i]:
        continue
      others = flex.size_t()
      for j, other_resname, other_name in residue.labelled:
        if selection[j] and not m.is_h[j] and other_resname != resname:
          others.append(j)
      if _on_site(m.sites.select(flex.size_t([i])), m.sites.select(others),
                  SAME_PLACE_DISTANCE):
        selection[i] = False
    # a non-H atom leaves with the non-H atoms it is bonded to, where these
    # are all atoms of the residue without an altloc that have left
    gone = set()
    for i, resname, name in residue.blank:
      if not selection[i]:
        gone.add(i)
    for i, resname, name in residue.blank:
      if m.is_h[i]:
        continue
      heavy = [j for j in m.bonded.get(i, ()) if not m.is_h[j]]
      if len(heavy) > 0 and all(j in gone for j in heavy):
        selection[i] = False
    for i, resname, name in residue.blank:
      partners = m.bonded.get(i, ())
      if (m.is_h[i] and selection[i] and len(partners) > 0 and
          not any(selection[j] for j in partners)):
        selection[i] = False

def _blank_atoms_stay(entry):
  """Whether the atoms without an altloc of the residue of entry
  (_joining_entry) stay in a conformer that it does not join: one of them
  covers its altlocs' occupancy, or they are its alternative at the place
  of one of its altlocs."""
  return entry.covered or len(entry.on_blank) > 0

def _join_residues(selection, altloc, joining, h_count_on, m, left_out):
  """Rules 2 and 3 for conformer altloc: the residues of joining that join
  it, repeated until none does, with rule 1 for each one under two names as
  it joins. None joins through an atom of left_out until its residue has
  joined, or until no residue joins any more and the atom stays without
  its residue (which can still join after that: Known limits). Returns the
  atoms of other residues that those that join are bonded to."""
  from scitbx.array_family import flex
  from iotbx.pdb.altloc_completion import normalized_name
  # in the order of their first altloc: of two alternatives at one place,
  # a conformer of neither takes that of the first altloc
  pending = []
  for entry in joining:
    if altloc not in entry.own:
      pending.append(entry)
  pending.sort(key=lambda entry: entry.own[0])
  of_altloc = flex.bool([a == altloc.strip() for a in m.altloc_of])
  # per MODEL: only the atoms of its own MODEL keep a residue out
  water_sites = []
  own_sites = []
  for k in range(m.n_models):
    in_model = m.model_of == k
    water_sites.append(
      m.sites.select((m.water & of_altloc & in_model).iselection()))
    own_sites.append(
      m.sites.select((m.heavy & of_altloc & in_model).iselection()))
  through = set() # atoms of other residues bonded to those that join
  no_link = set(left_out) # no residue joins through these
  joined = True
  while joined:
    joined = False
    waiting = []
    for entry in pending:
      # its altlocs in alphabetical order: the first that may join does
      label = None
      for candidate in entry.own:
        sites = _joining_sites(entry, candidate, altloc, selection,
          h_count_on, m, own_sites[entry.model], water_sites[entry.model],
          no_link)
        if sites is not None:
          label = candidate
          break
      if label is None:
        waiting.append(entry)
        continue
      replaced = entry.h_names.get(altloc, set())
      for i in entry.atoms_of[label]:
        if not (m.is_h[i] and normalized_name(m.atoms[i]) in replaced):
          selection[i] = True
      own_sites[entry.model].extend(sites)
      through.update(entry.outside_of[label])
      # rule 1 where it is under two names
      _leave_out_other_names(selection, entry.two_name, m)
      for i in entry.blank_atoms:
        no_link.discard(i)
      joined = True
    pending = waiting
    if not joined:
      # no residue joins any more: an atom of no_link that stays in the
      # conformer without its residue (below) counts from here on
      for entry in pending:
        if _blank_atoms_stay(entry):
          for i in entry.blank_atoms:
            if i in no_link:
              no_link.discard(i)
              joined = True
  # a residue that does not join keeps out its atoms without an altloc
  # whose occupancy does not cover its altlocs (shared by altloc
  # completion), unless they are its alternative at the place of one of its
  # altlocs, and with them its atoms of altloc, which are H and D only and
  # the last of its atoms in the conformer
  for entry in pending:
    if _blank_atoms_stay(entry):
      continue
    for i in entry.blank_atoms:
      selection[i] = False
    for i in entry.atoms_of.get(altloc, ()):
      selection[i] = False
  return through

def _joining_sites(entry, label, altloc, selection, h_count_on, m,
                   own_sites, water_sites, no_link):
  """Rule 2 for one altloc, label, of the residue of entry
  (_joining_entry): the sites of its non-H atoms where it may join
  conformer altloc, else None; own_sites those of the non-H atoms of altloc
  in the residue's MODEL and of the residues that have joined, water_sites
  those of the waters of altloc there, no_link the atoms of other residues
  that do not count for rule 2(d)."""
  from scitbx.array_family import flex
  from iotbx.pdb.water_altlocs import DISTANCE_CUTOFF
  sites = m.sites.select(
    flex.size_t([i for i in entry.atoms_of[label] if not m.is_h[i]]))
  if entry.cut:
    return sites
  linked = entry.full or entry.together or entry.covered
  # a bond to an atom in X counts unless X gives that atom more H than
  # label (an H in its place)
  for j in entry.outside_of[label]:
    counts = h_count_on.get(j, {})
    if (selection[j] and j not in no_link and
        counts.get(altloc.strip(), 0) <= counts.get(label, 0)):
      linked = True
  if not linked:
    return None
  if (label in entry.on_blank or
      _on_site(sites, own_sites, SAME_PLACE_DISTANCE)):
    return None
  if not entry.full and _on_site(sites, water_sites, DISTANCE_CUTOFF):
    return None
  return sites

def _on_site(label_sites, sites, distance):
  """Whether one of sites is closer than distance to one of label_sites,
  both of non-H atoms; False where sites is empty."""
  if sites.size() == 0:
    return False
  return label_sites.min_distance_between_any_pair(sites) < distance

def _take_free_h(selection, free):
  """Rule 4 at the sites whose atom has no heavy atom with an altloc
  bonded, free as _h_site_entries gives it per residue."""
  for residue in free:
    held = set()
    labels = set()
    for k, site in enumerate(residue.sites):
      labels.update(site.copy_of)
      for h in site.copies:
        if selection[h]:
          held.add(k)
    for label in sorted(labels):
      for k, site in enumerate(residue.sites):
        if (k in held or not selection[site.atom] or
            label not in site.copy_of or residue.alternatives[k] & held):
          continue
        selection[site.copy_of[label]] = True
        held.add(k)

def _take_beside_h(selection, beside, m):
  """Rule 4 at the sites whose atom has heavy atoms with an altloc
  bonded, beside as _h_site_entries gives it."""
  from iotbx.pdb.altloc_completion import OCCUPANCY_TOLERANCE
  for site in beside:
    if not selection[site.atom] or any(selection[h] for h in site.copies):
      continue
    held = sorted(set(a for a, p in site.partners if selection[p]))
    if held and held[0] in site.copy_of:
      selection[site.copy_of[held[0]]] = True
      continue
    # copies that add up to full occupancy: one of them is in every conformer
    if _full(sum(m.occ[h] for h in site.copies)):
      best = max(sorted(site.copy_of), key=lambda a: m.occ[site.copy_of[a]])
      selection[site.copy_of[best]] = True
      continue
    if held:
      # a copy whose occupancy covers the shares of its altloc and of
      # held[0]
      for a in sorted(site.copy_of):
        if (a in site.share and m.occ[site.copy_of[a]] >=
            site.share[held[0]] + site.share[a] - OCCUPANCY_TOLERANCE):
          selection[site.copy_of[a]] = True
          break
      continue
    partner_altlocs = set(a for a, p in site.partners)
    others = sorted(a for a in site.copy_of if a not in partner_altlocs)
    if others:
      selection[site.copy_of[others[0]]] = True

def conformer_altlocs(hierarchy):
  """The altlocs of hierarchy that are conformers.

  An altloc is a conformer unless all its atoms are the H or D of H/D
  exchange pairs (hierarchy.exchangeable_hd_selections()): an H in A and
  a D in B at one site are one atom, not two conformers. An H and a D of
  one name are no pair where altloc_completion.h_parent(), over the non-H
  atoms of their residue group, gives each a parent and the two parents'
  names differ (the copies of an atom in two altlocs share its name): their
  altlocs are two conformers, also where rule 4 gives both the same atoms
  (two sites that are no alternatives). Where h_parent() gives no parent
  for one or both, they stay a pair. Where no altloc is a conformer, the
  first altloc is the one conformer of hierarchy.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root

  Returns
  -------
  list of str
    Sorted; empty without altlocs.
  """
  from scitbx.array_family import flex
  altloc_indices = hierarchy.altloc_indices()
  labels = sorted(a for a in altloc_indices.keys() if a.strip())
  if not labels:
    return []
  # exchangeable_hd_selections() gives i_seqs; here an atom is its position
  if not hierarchy.atoms().extract_i_seq().all_eq(
      flex.size_t_range(hierarchy.atoms_size())):
    hierarchy = hierarchy.deep_copy()
    hierarchy.atoms().reset_i_seq()
  from iotbx.pdb.altloc_completion import h_parent
  atoms = hierarchy.atoms()
  heavy_of = {} # the non-H atoms of a residue group
  paired = set()
  for pair in hierarchy.exchangeable_hd_selections():
    # one site: the H and the D on one atom (by its name: its copies in
    # two altlocs are one atom), where h_parent gives each one among the
    # non-H atoms of its residue group
    parents = []
    for i in (pair[0][0], pair[1][0]):
      rg = atoms[i].parent().parent()
      if rg.memory_id() not in heavy_of:
        heavy_of[rg.memory_id()] = [atom for atom in rg.atoms()
                                    if not atom.element_is_hydrogen()]
      parents.append(h_parent(atoms[i], heavy_of[rg.memory_id()]))
    if (parents[0] is not None and parents[1] is not None and
        parents[0].name != parents[1].name):
      continue
    paired.update(pair[0] + pair[1])
  result = []
  for label in labels:
    for i in altloc_indices[label]:
      if i not in paired:
        result.append(label)
        break
  if not result:
    return labels[:1]
  return result

def conformer_selections(hierarchy, bonded, linked_atoms=None,
                         metal_bonded=None, altlocs=None):
  """The atoms of each conformer (module docstring).

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
  bonded : dict
    {i_seq: bonded i_seqs}, i_seq the position in hierarchy.atoms(), each
    bond under both of its atoms: covalent bonds without those of metal
    atoms (mmtbx.model.conformers leaves out every bond of a
    water_altlocs.is_metal atom and every metal coordination restraint).
  linked_atoms : iterable or None
    i_seqs of atoms bonded to atoms the model lacks (a cut bond): their
    residue joins every conformer, whatever its bonds and occupancies.
  metal_bonded : dict or None
    {i_seq: bonded i_seqs}, the bonds of metal atoms, for H sites only.
  altlocs : list or None
    The altlocs of hierarchy to give a conformer for, those of
    conformer_altlocs() if None.

  Returns
  -------
  list
    [(altloc, flex.bool selection)] in the order of altlocs, else of
    conformer_altlocs(); empty if hierarchy has no altlocs.

  Raises
  ------
  AssertionError
    An altloc of altlocs that hierarchy lacks.
  """
  from scitbx.array_family import flex
  altloc_indices = hierarchy.altloc_indices()
  labels = sorted(a for a in altloc_indices.keys() if a.strip())
  if altlocs is None:
    altlocs = conformer_altlocs(hierarchy)
  for altloc in altlocs:
    assert altloc in altloc_indices, f"no altloc {altloc!r} in hierarchy"
  if not labels:
    return []
  linked_atoms = set(linked_atoms or ())
  grouped = residues(hierarchy, bonded)
  m = _model_atoms(hierarchy, grouped, bonded, metal_bonded or {})
  site_of = _h_site_of(grouped, m)
  h_count_on = _h_counts(site_of, m)
  two_name = _two_name_residues(grouped, m)
  joining = []
  free = []
  beside = []
  for groups in grouped:
    entry = _joining_entry(groups, m, linked_atoms)
    if entry is not None:
      joining.append(entry)
    residue_free, residue_beside = _h_site_entries(groups, m, site_of)
    if residue_free is not None:
      free.append(residue_free)
    beside.extend(residue_beside)
  _full_alternatives(joining, m)
  result = []
  for altloc in altlocs:
    # rule 1 before rule 2, so that a bond to an atom left out does not
    # count; _join_residues applies it to a residue under two names that
    # joins. No residue joins through an atom that leaves once residues
    # have joined (left_out): rule 2 again, where such an atom counts only
    # once it is known to stay, until no new atom leaves
    left_out = set()
    settled = False
    while not settled:
      selection = flex.bool(m.n, False)
      for key in altloc_indices.keys():
        if not key.strip():
          selection.set_selected(altloc_indices[key], True)
      selection.set_selected(altloc_indices[altloc], True)
      _leave_out_other_names(selection, two_name, m)
      before = selection.deep_copy()
      through = _join_residues(selection, altloc, joining, h_count_on, m,
                               left_out)
      gone = set((before & ~selection).iselection()) & through
      settled = gone <= left_out
      left_out.update(gone)
    _take_free_h(selection, free)
    _take_beside_h(selection, beside, m)
    result.append((altloc, selection))
  return result

def joined_residues(hierarchy, altloc, selection):
  """Residues that join a conformer with heavy atoms of another altloc.

  Those of rule 2; an H or D the conformer takes from another altloc (rule
  4) does not count.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
  altloc : str
    The conformer's altloc.
  selection : flex.bool
    The atoms of the conformer, from conformer_selections.

  Returns
  -------
  list
    "resname chain resseq" (with the insertion code) of each such
    residue, as "ACT A 3" ("ACT  3" with a blank chain id), in the order
    of the hierarchy; two residues of one label (a residue number used
    twice in a chain) are one entry.
  """
  from iotbx.pdb.water_altlocs import _label
  atoms = hierarchy.atoms()
  result = []
  for i_seq in selection.iselection():
    atom = atoms[i_seq]
    other = atom.parent().altloc.strip()
    if atom.element_is_hydrogen() or other in ("", altloc.strip()):
      continue
    name = _label(atom)
    if name not in result:
      result.append(name)
  return result

def clear_altlocs(hierarchy, residue_of):
  """Make the hierarchy of one conformer one without altlocs, in place.

  hierarchy holds the atoms of one conformer: hierarchy.select(selection,
  copy_atoms=True) of a selection of conformer_selections (without
  copy_atoms, the edit would move the atoms of the hierarchy selected
  from). Each residue, a residue of the model (residue_of), gets one atom
  group, its altloc blank, in each residue group it is in: the atom groups
  of a residue group are merged, residue groups of one residue next to
  each other become one (a residue listed in two places, with others
  between, stays in two), and a residue group that holds several residues
  is split into one per residue, each with its resseq, icode and
  link_to_previous (where the atom groups of two residues alternate in it,
  as mmCIF can read them, a residue gets one residue group per run of its
  atom groups, as no atom moves).
  The atom group takes the residue name of the residue's first atom group
  with an altloc that holds a non-H atom (the conformer's, or the one its
  residue joins the conformer with), else of its first atom group that
  holds a non-H atom, else of its first atom group: an atom group that
  gives the conformer only an H or D (rule 4) names it only where none of
  its atom groups holds a non-H atom. No atom is copied or moved out of its
  order: atom k stays atom k, so what indexes the atoms (restraints,
  scatterers) stays valid.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    Edited in place.
  residue_of : scitbx.array_family.flex.size_t
    The residue of each atom of hierarchy:
    residue_indices(hierarchy, bonded).select(selection), with the
    hierarchy, bonds and selection the conformer was made from.
  """
  import iotbx.pdb.hierarchy
  assert residue_of.size() == hierarchy.atoms_size()
  residue_of_group = {}
  offset = 0
  for ag in hierarchy.atom_groups():
    residue_of_group[ag.memory_id()] = residue_of[offset]
    offset += ag.atoms_size()
  for model in hierarchy.models():
    for chain in model.chains():
      last = None # the residue of the atom group before
      target = None # the atom group of that residue
      named = 0 # the rank (below) of the atom group target is named after
      for rg in list(chain.residue_groups()):
        for ag in list(rg.atom_groups()):
          # what names the residue: its first atom group with an altloc
          # that holds a non-H atom (2), else its first atom group that
          # holds a non-H atom (1), else its first atom group (0); one that
          # gives only an H or D (rule 4) has the lowest rank
          names = 0
          for atom in ag.atoms():
            if not atom.element_is_hydrogen():
              names = 1
          if names == 1 and ag.altloc.strip():
            names = 2
          resname = ag.resname
          k = residue_of_group[ag.memory_id()]
          if k != last:
            last = k
            named = names
            if rg.atom_groups()[0].memory_id() == ag.memory_id():
              target = ag
              ag.altloc = ""
              continue
            # rg holds the residue before: a residue group after that of
            # the residue before
            new_rg = iotbx.pdb.hierarchy.residue_group(resseq=rg.resseq,
              icode=rg.icode, link_to_previous=rg.link_to_previous)
            chain.insert_residue_group(
              chain.find_residue_group_index(target.parent()) + 1, new_rg)
            target = iotbx.pdb.hierarchy.atom_group(altloc="",
                                                    resname=resname)
            new_rg.append_atom_group(target)
          ag.altloc = ""
          ag.resname = target.resname
          target.parent().merge_atom_groups(target, ag)
          rg.remove_atom_group(ag)
          if names > named:
            target.resname = resname
            named = names
        if rg.atom_groups_size() == 0:
          chain.remove_residue_group(rg)
