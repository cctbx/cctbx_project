"""
Complete the conformers of residues with partial alternative conformations,
so that every conformer label of a residue has all of the residue's atoms.
Implementation of iotbx.pdb.hierarchy.root.complete_altlocs.

Completion is done per residue (iotbx.pdb.conformers.residues() given no
bonds, so that parts of a residue number under two names are one residue
only where their residue groups are next to each other) in each residue
group: one that holds two residues of one number (an ALA 1 and an ACE 1
read from mmCIF) completes each with its own labels, blank atoms and
hydrogen-only labels. Below, except where a site is defined, a residue
group means the atom groups of one residue in it, and at a site each
residue name is called a residue of the site.

Conformer labels of a residue group are the altloc labels with at least one
non-hydrogen atom; hydrogen-only labels (e.g. neutron H/D exchange sites)
are not conformers and neither borrow nor lend atoms. Conformer X of a
residue group starts as its blank atoms plus its atoms labelled X. Every
atom name the residue group has under another label, but neither blank nor
X, is a gap. A gap is filled by a candidate, the atom of that name under
another label P of an atom group with the same residue name as conformer
X (a conformer never borrows from a different residue of a
microheterogeneity site), when the candidate is bonded to an atom already
in conformer X: closer than the sum of covalent radii plus BOND_TOLERANCE.
A non-hydrogen candidate must be bonded to a non-hydrogen atom of
conformer X. A hydrogen candidate is accepted only if its parent, the
nearest non-hydrogen atom bonded to it among the atoms of label P and the
blank atoms, is already in conformer X: a truncated conformer with its caps
lends nothing and borrows nothing through them.
An accepted atom joins conformer X and can anchor further candidates;
filling stops when no candidate is accepted. When more than one candidate
of the same name is bonded, the candidate must have occupancy to give:
its occupancy must be at least the occupancy of label X plus that of label
P plus that of every other label already borrowing it, less
OCCUPANCY_TOLERANCE. The occupancy of a label in a residue group is the
smallest occupancy among its non-hydrogen atoms. If not exactly one
candidate passes, the case is ambiguous and Sorry is raised, unless the
candidates are all H or D and their labels offer different ones (an H, a
D, or both): which one conformer X has is not known, and that gap stays
open until a borrow by another conformer decides it, as the conformers are
completed again while a pass borrows more. Where it stays open, no
conformer of that residue in the residue group takes an atom of that name:
which ones took it would depend on their order. Gaps that stay open are
reported as truncations. Borrowing never crosses residue groups.
An H and a D count as one atom name when their names match once the
leading D of the D atom's name (after any spaces and digits) is read as H:
H21 and D21, HD21 and DD21, or an HD21 of element H and one of element D.
With an H in A and a D in B on the N of a residue, neither conformer A nor
B has a gap there; a further conformer takes the one with occupancy to
give, as it would one of two copies of one name; where neither or both
have, its gap stays open (above). An H and a D of one name in one label
are lent together, each shared or copied as any other borrowed atom; their
summed occupancy is what the label has to give and what the check for
inconsistent occupancies below compares. Two atoms of one written name in
one label (duplicate atom labels) that could fill a gap raise Sorry.

A microheterogeneity site is the exception: in a residue of
iotbx.pdb.conformers.residues() given no bonds, the consecutive residue
groups that hold it under more than one residue name (1EJG: Pro A 22 and
Ser B, C 22; two residue groups as read from a PDB file, one from
mmCIF). Two residues of one number are no site (an ALA 1 and an ACE 1
each with atoms without an altloc, a SER 1 and a water 1). A blank atom
there belongs to every conformer of the site, but it carries one residue
name, so the conformers of the other residue do not have it (the N of
Ser B and C: no N-H bond in the restraints, no H on N, a charge of -1
each). Such an atom is copied into every conformer of the site that has
no atom of that name (an H and a D of one name are one, as above): those
of its own residue, and those of the other residues that it is bonded to
(the tests above), under the residue name of the conformer. Its
occupancy is divided among them in proportion to their label occupancies
and the blank atom is removed. This is done first, and only for an atom
that a conformer of another residue takes, or for a blank H whose name a
conformer of another residue already has (an H or a D of that name),
which then goes to the conformers of its own residue and to those that
take it. A conformer that needs an atom and is not bonded to it is
reported as truncated. A site with a conformer label in two atom groups
is left as it is.

An atom borrowed by every other conformer label of the residue group is
relabelled blank (shared) with its occupancy unchanged, unless a
hydrogen-only label of the residue group holds an atom of its name: a
blank atom is in the conformer of that label too, which would then hold
both (an H in A and a D in C on the N of a residue in A and B). Otherwise
the atom is copied into each borrowing conformer at the same coordinates
and B-factor, and its occupancy is divided among its own label and the
borrowers in proportion to their label occupancies; a residue group whose
label occupancies do not add up to the occupancy of the name in the source
label (of an H and a D: their sum), plus that of the atoms of the name in
hydrogen-only labels (within OCCUPANCY_TOLERANCE), is reported as
inconsistent, and one whose label occupancies are all zero raises Sorry.
Every atom site keeps its total occupancy, so structure factors are
unchanged. At a microheterogeneity site a blank atom is in every conformer
of the site, so there an atom is shared only if every other label of the
site borrows it. No conformer borrows from another residue, so where the
other residue of the site has conformer labels, every borrowed atom is
copied (the C of Ser B borrowed by Ser C beside Pro A).

Known limits: a conformer that already holds an H and a D of one name
keeps both. An H whose parent has an altloc comes only with its parent, so
a conformer with a parent of its own and no H stays without it (reported
as truncated). Two labels that offer the same atom of a name (an H each,
or a D each), which occupancies cannot tell apart for a third conformer,
raise Sorry. At a microheterogeneity site, distribution removes a blank
atom also from the conformer of a hydrogen-only label, whose H or D on it
then has no parent there. A blank H whose own conformers all hold an atom
of its name stays blank, also beside the atom of its name of the other
residue. Where the occupancies of a residue group are inconsistent
(reported), its result can depend on the order of its conformers, and a
second run can change it.
"""
import math
from libtbx import group_args
from libtbx.utils import null_out, Sorry

BOND_TOLERANCE = 0.4
OCCUPANCY_TOLERANCE = 0.05

def _distance(a, b):
  return math.sqrt(sum([(x - y)**2 for x, y in zip(a.xyz, b.xyz)]))

def bonded(atom_a, atom_b, distance=None):
  """
  Distance-based covalent bond test.

  Parameters
  ----------
  atom_a, atom_b : iotbx.pdb.hierarchy.atom
  distance : float or None
    The distance to test (A), such as the ideal one of a bond edit; that
    of the atoms' sites if None.

  Returns
  -------
  bool
    True if distance is less than the sum of their covalent radii plus
    BOND_TOLERANCE; an element without a covalent radius counts 0.77 A,
    and a blank element is read from the first letter of the atom name
    (D as H).
  """
  from iotbx.pdb.altloc_reconciliation import _element, _covalent_radius
  limit = _covalent_radius(_element(atom_a)) + \
    _covalent_radius(_element(atom_b)) + BOND_TOLERANCE
  if (distance is None):
    distance = _distance(atom_a, atom_b)
  return distance < limit

def normalized_name(atom):
  """Atom name, with the leading D of a D atom read as H.

  Parameters
  ----------
  atom : iotbx.pdb.hierarchy.atom

  Returns
  -------
  str
    The atom name; for a D atom whose name begins with D after any leading
    spaces and digits, that D replaced by H (DD21 -> HD21, 1DB -> 1HB; an
    HD21 of element D stays HD21).
  """
  name = atom.name
  if atom.element.strip().upper() == "D":
    i = len(name) - len(name.lstrip(" 0123456789"))
    if name[i:i+1] == "D":
      return name[:i] + "H" + name[i+1:]
  return name

def conformer_labels(residue_group):
  """
  Altloc labels of a residue group that have at least one non-hydrogen atom.

  Parameters
  ----------
  residue_group : iotbx.pdb.hierarchy.residue_group
    Or iotbx.pdb.conformers.residue_atom_groups, the atom groups of one
    residue in it.

  Returns
  -------
  list of str
    Sorted labels.
  """
  result = set()
  for ag in residue_group.atom_groups():
    if (ag.altloc.strip() == ""): continue
    for atom in ag.atoms():
      if (not atom.element_is_hydrogen()):
        result.add(ag.altloc)
        break
  return sorted(result)

def label_occupancy(residue_group, label):
  """
  Occupancy of a conformer label in a residue group.

  Parameters
  ----------
  residue_group : iotbx.pdb.hierarchy.residue_group
    Or iotbx.pdb.conformers.residue_atom_groups, the atom groups of one
    residue in it.
  label : str
    Altloc label.

  Returns
  -------
  float or None
    The smallest occupancy among the non-hydrogen atoms with that label,
    None if there are none.
  """
  result = None
  for ag in residue_group.atom_groups():
    if (ag.altloc != label): continue
    for atom in ag.atoms():
      if (atom.element_is_hydrogen()): continue
      if (result is None or atom.occ < result): result = atom.occ
  return result

def _residue_id(atom_group):
  """Residue id with resname and a blank altloc position, e.g. ' SER A 205 '"""
  return " " + atom_group.id_str()[1:]

def _nearest(atom, atoms):
  """(distance, atom) of the atom in atoms nearest to atom, None if empty"""
  result = None
  for other in atoms:
    d = _distance(atom, other)
    if (result is None or d < result[0]): result = (d, other)
  return result

def h_parent(atom, heavy_atoms):
  """
  The parent of a hydrogen atom among non-hydrogen atoms.

  Parameters
  ----------
  atom : iotbx.pdb.hierarchy.atom
    An H or D.
  heavy_atoms : list of iotbx.pdb.hierarchy.atom
    Non-hydrogen atoms.

  Returns
  -------
  iotbx.pdb.hierarchy.atom or None
    The nearest of heavy_atoms bonded to atom (bonded()), None if none is.
  """
  parent = _nearest(atom, [a for a in heavy_atoms if bonded(atom, a)])
  if (parent is None): return None
  return parent[1]

def _parent_in(atom, rg, atoms):
  """True if the parent of hydrogen atom (h_parent) among the non-hydrogen
  atoms of its own atom group and the blank ones of rg is in atoms"""
  heavy = [a for ag in rg.atom_groups()
    if ag.altloc == "" or ag.memory_id() == atom.parent().memory_id()
    for a in ag.atoms() if not a.element_is_hydrogen()]
  parent = h_parent(atom, heavy)
  return parent is not None and parent in atoms

class _borrow(object):
  """An atom of label source_label borrowed by one or more labels; name_occ
  is the occupancy of its name in that label (of an H and a D: the sum)"""
  def __init__(self, atom, source_label, name_occ):
    self.atom = atom
    self.source_label = source_label
    self.name_occ = name_occ
    self.residue_id = _residue_id(atom.parent())
    self.borrowers = [] # (label, atom_group)

def _complete_conformer(rg, labels, occ_r, atom_group, borrows, truncated,
    ties, left_open):
  """Fill the gaps of the conformer of atom_group; record accepted atoms in
  borrows (dict keyed by (label, resname, name)), open gaps in truncated
  and the (resname, normalized name) of gaps the H/D rule leaves open in
  ties; gaps whose (resname, normalized name) is in left_open are not
  filled"""
  x = atom_group.altloc
  rx = atom_group.resname
  in_x = [a for ag in rg.atom_groups() if ag.altloc == ""
    for a in ag.atoms()]
  in_x.extend(atom_group.atoms())
  for b in borrows.values():
    for y, ag_y in b.borrowers:
      if (ag_y.memory_id() == atom_group.memory_id()): in_x.append(b.atom)
  # an H and a D of one name are one atom: gaps are normalized names, each
  # with the name it has in the first atom group that has it, which the
  # list of truncated names gives
  names_in_x = set([normalized_name(a) for a in in_x])
  sources = [ag for ag in rg.atom_groups()
    if ag.altloc in labels and ag.altloc != x and ag.resname == rx]
  gaps = {}
  for ag in sources:
    for atom in ag.atoms():
      normalized = normalized_name(atom)
      if (normalized not in names_in_x and normalized not in gaps):
        gaps[normalized] = atom.name
  accepted = True
  while (accepted):
    accepted = False
    for name in sorted(gaps):
      if ((rx, name) in left_open): continue
      passing = [] # (label, atom, distance, nearest bonded anchor)
      for ag in sources:
        for atom in ag.atoms():
          if (normalized_name(atom) != name): continue
          if (atom.element_is_hydrogen() and
              not _parent_in(atom, rg, in_x)): continue
          # a hydrogen never anchors a heavy atom
          bonded_anchor = _nearest(atom, [b for b in in_x
            if bonded(atom, b) and (atom.element_is_hydrogen() or
              not b.element_is_hydrogen())])
          if (bonded_anchor is None): continue
          d, anchor = bonded_anchor
          passing.append((ag.altloc, atom, d, anchor))
      if (len(passing) == 0): continue
      # the atoms of the name in each label: an H and a D of one label are
      # lent together, with their summed occupancy to give
      by_label, occ_of = {}, {}
      for p, atom, d, anchor in passing:
        if (p not in by_label):
          by_label[p] = []
          occ_of[p] = 0
        # two atoms of one written name in one label: duplicate labels
        if (atom.name in [a.name for a in by_label[p]]):
          raise Sorry("Cannot complete conformer %s of residue \"%s\": "
            "altloc %s has two atoms %s; fix the model by hand" % (
            x, _residue_id(atom_group), p, atom.name.strip()))
        by_label[p].append(atom)
        occ_of[p] += atom.occ
      labels_passing = sorted(by_label)
      if (len(labels_passing) > 1):
        budget_passing = []
        for p in labels_passing:
          key = (p, rx, by_label[p][0].name)
          need = occ_r[x] + occ_r[p] - OCCUPANCY_TOLERANCE
          if (key in borrows):
            for y, ag_y in borrows[key].borrowers:
              need += occ_r[y]
          if (occ_of[p] >= need):
            budget_passing.append(p)
        if (len(budget_passing) != 1):
          # candidates all H or D, the labels offering different ones (an
          # H, a D, or both): which one conformer X has is not known, its
          # gap stays open
          offers = set()
          only_h_and_d = True
          for p in labels_passing:
            elements = set([a.element.strip().upper() for a in by_label[p]])
            for element in elements:
              if (element not in ("H", "D")): only_h_and_d = False
            offers.add(tuple(sorted(elements)))
          if (len(offers) > 1 and only_h_and_d):
            ties.add((rx, name))
            continue
          listed, atom_names = [], []
          for p, atom, d, anchor in passing:
            if (atom.name.strip() not in atom_names):
              atom_names.append(atom.name.strip())
            # an H and a D of one label are one source
            if (atom == by_label[p][0]):
              listed.append("altloc %s (%.2f A from %s, occ %.2f)" % (
                p, d, anchor.name.strip(), occ_of[p]))
          raise Sorry("Cannot complete conformer %s of residue \"%s\": "
            "atom %s could come from %s; fix the model by hand" % (
            x, _residue_id(atom_group), "/".join(sorted(atom_names)),
            ", ".join(listed)))
        labels_passing = budget_passing
      p = labels_passing[0]
      for atom in by_label[p]:
        key = (p, rx, atom.name)
        if (key not in borrows): borrows[key] = _borrow(atom, p, occ_of[p])
        borrows[key].borrowers.append((x, atom_group))
        in_x.append(atom)
      del gaps[name]
      accepted = True
  if (len(gaps) > 0):
    names = sorted(gaps)
    nearest = None # (distance, label, anchor, atom name)
    for ag in sources:
      for atom in ag.atoms():
        if (normalized_name(atom) != names[0]): continue
        d, anchor = _nearest(atom, in_x)
        if (nearest is None or d < nearest[0]):
          nearest = (d, ag.altloc, anchor, atom.name)
    d, p, anchor, atom_name = nearest
    detail = (atom_name.strip(), p, d, anchor.name.strip(), x)
    reason = "%s: %s copy is %.1f A from %s %s" % detail
    truncated.append(
      (_residue_id(atom_group), x, [gaps[n].strip() for n in names], reason,
      detail))

def _hydrogen_only_atoms(rg, labels, atom):
  """The atoms of rg with the normalized name of atom under a label that
  is neither blank nor in labels (a hydrogen-only label)"""
  name = normalized_name(atom)
  result = []
  for ag in rg.atom_groups():
    if (ag.altloc == "" or ag.altloc in labels): continue
    for a in ag.atoms():
      if (normalized_name(a) == name): result.append(a)
  return result

def _is_shared(rg, share_labels, b):
  """Whether borrowed atom b is made blank (module docstring)"""
  borrower_labels = set([y for y, ag_y in b.borrowers])
  return (borrower_labels == share_labels - set([b.source_label]) and
          len(_hydrogen_only_atoms(rg, share_labels, b.atom)) == 0)

def _blank_atom_group(rg, resname):
  from iotbx.pdb import hierarchy
  for ag in rg.atom_groups():
    if (ag.altloc == "" and ag.resname == resname): return ag
  ag = hierarchy.atom_group(altloc="", resname=resname)
  rg.insert_atom_group(0, ag)
  return ag

def _sites(grouped):
  """{(index in grouped, index in its chain of the site's first residue
  group): list of iotbx.pdb.conformers.residue_atom_groups, the residue's
  atom groups in each residue group of the site} of the microheterogeneity
  sites (microheterogeneity_sites()) of the residues of grouped
  (iotbx.pdb.conformers.residues())"""
  from iotbx.pdb.conformers import residue_atom_groups
  result = {}
  for k, groups in enumerate(grouped):
    if (len(set([ag.resname for ag, i_seqs in groups])) < 2): continue
    ids = []
    for ag, i_seqs in groups:
      if (ag.parent().memory_id() not in ids):
        ids.append(ag.parent().memory_id())
    chain_rgs = list(groups[0][0].parent().parent().residue_groups())
    places = sorted([j for j, rg in enumerate(chain_rgs)
                     if rg.memory_id() in ids])
    # the runs of consecutive residue groups of the residue
    runs = []
    for j in places:
      if (len(runs) > 0 and j == runs[-1][-1] + 1):
        runs[-1].append(j)
      else:
        runs.append([j])
    for run in runs:
      parts = []
      names = set()
      for j in run:
        rg = chain_rgs[j]
        part = residue_atom_groups(rg, [ag for ag, i_seqs in groups
          if ag.parent().memory_id() == rg.memory_id()])
        parts.append(part)
        names.update([ag.resname for ag in part.atom_groups()])
      if (len(names) > 1):
        result[(k, run[0])] = parts
  return result

def microheterogeneity_sites(hierarchy):
  """
  The residue groups of each site where one residue has more than one name.

  A site is, in a residue of iotbx.pdb.conformers.residues() given no
  bonds, the consecutive residue groups that hold it under more than one
  residue name. Two residues of one number are no site (an ALA 1 and an
  ACE 1 each with atoms without an altloc, a SER 1 and a water 1).

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root

  Returns
  -------
  list
    The residue groups that hold each site, one list per site; they can
    also hold atom groups of another residue of the number (a water).
  """
  from iotbx.pdb.conformers import residues
  sites = _sites(residues(hierarchy, {}))
  result = []
  for key in sorted(sites):
    result.append([part.rg for part in sites[key]])
  return result

class _distribution(object):
  """A blank atom of a microheterogeneity site and the conformers
  (label, atom_group) it is copied into"""
  def __init__(self, atom):
    self.atom = atom
    self.residue_id = _residue_id(atom.parent())
    self.receivers = []

def _same_residue(rg_a, ag_a, rg_b, ag_b):
  return rg_a.memory_id() == rg_b.memory_id() and ag_a.resname == ag_b.resname

def _plan_site(parts, truncated):
  """The blank atoms of a microheterogeneity site, parts the site's atom
  groups in each of its residue groups (_sites()), to copy into the
  conformers of the site; open gaps go to truncated. A residue of the site
  is the atom groups of one residue group with one residue name. Returns
  (list of _distribution, {label: occupancy})."""
  members = [] # (part, atom group) of the conformers
  for part in parts:
    labels = conformer_labels(part)
    for ag in part.atom_groups():
      if (ag.altloc in labels): members.append((part, ag))
  labels = [ag.altloc for rg, ag in members]
  if (len(set(labels)) != len(labels)): return [], {}
  occ_r = {}
  for part, ag in members:
    occ_r[ag.altloc] = label_occupancy(part, ag.altloc)
  result = []
  for part in parts:
    for blank_ag in part.atom_groups():
      if (blank_ag.altloc != ""): continue
      blank = list(blank_ag.atoms())
      own = [ag for p, ag in members
             if _same_residue(p.rg, ag, part.rg, blank_ag)]
      if (len(blank) == 0 or len(own) == 0): continue
      plans = dict([(a.name, _distribution(a)) for a in blank])
      # a blank H whose name a conformer of another residue holds already
      # (an H or a D) goes to its own conformers and those that take it, so
      # that no conformer holds two atoms of its name
      held_by_others = dict([(a.name, False) for a in blank])
      open_gaps = []
      for other, ag in members:
        if (_same_residue(other.rg, ag, part.rg, blank_ag)): continue
        in_x = [a for g in other.atom_groups()
          if g.altloc == "" and g.resname == ag.resname for a in g.atoms()]
        in_x.extend(ag.atoms())
        names_in_x = set([normalized_name(a) for a in in_x])
        gaps = [a for a in blank if normalized_name(a) not in names_in_x]
        for a in blank:
          if (a.element_is_hydrogen() and normalized_name(a) in names_in_x):
            held_by_others[a.name] = True
        accepted = True
        while (accepted):
          accepted = False
          for atom in list(gaps):
            # a hydrogen is anchored by its parent, a heavy atom by a heavy
            # one
            if (_nearest(atom, [b for b in in_x if bonded(atom, b)
                  and not b.element_is_hydrogen()]) is None): continue
            plans[atom.name].receivers.append((ag.altloc, ag))
            in_x.append(atom)
            gaps.remove(atom)
            accepted = True
        if (len(gaps) > 0): open_gaps.append((ag, gaps, in_x))
      for ag, gaps, in_x in open_gaps:
        names = sorted([a.name for a in gaps])
        atom = [a for a in gaps if a.name == names[0]][0]
        d, anchor = _nearest(atom, in_x)
        detail = (names[0].strip(), "", d, anchor.name.strip(), ag.altloc)
        truncated.append((_residue_id(ag), ag.altloc,
          [n.strip() for n in names], "%s: blank copy is %.1f A from %s %s"
            % (detail[0], d, detail[3], detail[4]), detail))
      for atom in blank:
        plan = plans[atom.name]
        if (len(plan.receivers) == 0 and not held_by_others[atom.name]):
          continue
        # its own conformers first: they lose the blank atom
        name = normalized_name(atom).strip()
        own_receivers = []
        for ag in own:
          names = [normalized_name(a).strip() for a in ag.atoms()]
          if (name not in names): own_receivers.append((ag.altloc, ag))
        plan.receivers = own_receivers + plan.receivers
        if (len(plan.receivers) == 0): continue
        result.append(plan)
  return result, occ_r

def _distribute_site_atoms(sites, truncated, inconsistent):
  """Copy the blank atoms of microheterogeneity sites (as _sites() gives
  them) into the conformers of the sites (module docstring); the
  hierarchy is edited. Returns the list of (source residue id, atom name,
  target residue id, target label, occupancy of the copy)."""
  planned = []
  for parts in sites:
    plans, occ_r = _plan_site(parts, truncated)
    for plan in plans:
      weights = [occ_r[y] for y, ag in plan.receivers]
      if (sum(weights) == 0):
        raise Sorry("all conformers of residue \"%s\" have zero occupancy; "
          "cannot split" % plan.residue_id)
      planned.append((plan, weights))
  result = []
  n_inserted = {} # per atom group: the copies lead it, in their order
  for plan, weights in planned:
    atom = plan.atom
    total = atom.occ
    if (abs(sum(weights) - total) > OCCUPANCY_TOLERANCE and
        plan.residue_id not in inconsistent):
      inconsistent.append(plan.residue_id)
    for (y, ag_y), w in zip(plan.receivers, weights):
      occ = total * w / sum(weights)
      result.append(
        (plan.residue_id, atom.name.strip(), _residue_id(ag_y), y, occ))
      copy = atom.detached_copy()
      copy.set_occ(occ)
      i = n_inserted.get(ag_y.memory_id(), 0)
      ag_y.insert_atom(i, copy)
      n_inserted[ag_y.memory_id()] = i + 1
    ag = atom.parent()
    ag.remove_atom(atom)
    if (ag.atoms_size() == 0): ag.parent().remove_atom_group(ag)
  return result

def run(hierarchy, check_only=False, log=None, microheterogeneity=True):
  """
  Complete partial alternative conformations of every residue
  (iotbx.pdb.conformers.residues()) in each residue group.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    Edited in place unless check_only.
  check_only : bool
    Report what would change without editing the hierarchy.
  log : file-like or None
    Receives report_lines(result), one per line.
  microheterogeneity : bool
    Copy the blank atoms of microheterogeneity sites into the conformers
    of the site (module docstring). False: these blank atoms are left as
    they are, for a caller that gives the conformers these atoms itself
    (mmtbx.building.split_into_conformers); an atom is still shared only
    if every other label of its site borrows it.

  Returns
  -------
  libtbx.group_args
    Residue ids are atom group id_str with a blank altloc position, e.g.
    " SER A 205 ".
    shared: list of (residue id, atom name, source label);
    shared_needed_by: per shared entry, the sorted labels that borrowed it;
    copied: list of (residue id, atom name, source label, target label,
    occupancy of the copy); distributed: list of (source residue id, atom
    name, target residue id, target label, occupancy of the copy), the
    blank atoms of microheterogeneity sites copied into the conformers of
    the site; truncated: list of (residue id, label, atom names, reason),
    an H and a D of one name listed once, under the name it has in the
    first atom group that has it (at a microheterogeneity site, each blank
    atom on its own);
    truncated_details: per truncated entry, (atom name of the nearest
    copy, source label ("" for a blank atom of a
    microheterogeneity site), distance, anchor atom name, label);
    inconsistent: list of residue id; changed: bool.

  Raises
  ------
  Sorry
    If a gap can be filled from more than one label and occupancies do not
    tell which one, unless the candidates are all H or D and the labels
    offer different ones; if one label has two atoms of one written name
    (duplicate labels) that fill a gap; or if the occupancy of an atom
    must be split between labels whose occupancies are all zero.
  """
  if (log is None): log = null_out()
  plans = [] # (residue_atom_groups, share_labels, occ_r, borrows)
  truncated = []
  inconsistent = []
  # first: the copies are atoms of their conformers in what follows.
  # check_only: on a copy, which is then the one examined
  from iotbx.pdb.conformers import residue_atom_groups, residues
  distributed = []
  # per residue: a residue group can hold two residues of one number (an
  # ALA 1 and an ACE 1 read from mmCIF), each with its own labels
  grouped = residues(hierarchy, {})
  sites = _sites(grouped)
  if (microheterogeneity and len(sites) > 0):
    if (check_only):
      hierarchy = hierarchy.deep_copy()
      grouped = residues(hierarchy, {})
      sites = _sites(grouped)
    distributed = _distribute_site_atoms(
      [sites[k] for k in sorted(sites)], truncated=truncated,
      inconsistent=inconsistent)
    # the distribution moves and removes atoms
    grouped = residues(hierarchy, {})
  residue_of = {}
  for k, groups in enumerate(grouped):
    for ag, i_seqs in groups:
      residue_of[ag.memory_id()] = k
  # a blank atom is in every conformer of its microheterogeneity site: an
  # atom is shared only where every other label of the site borrows it
  site_labels = {}
  for site in _sites(grouped):
    k = site[0]
    site_labels[k] = set(conformer_labels(
      residue_atom_groups(None, [ag for ag, i_seqs in grouped[k]])))
  parts = [] # (residue index, residue_atom_groups) in hierarchy order
  for rg in hierarchy.residue_groups():
    by_residue = {}
    for ag in rg.atom_groups():
      k = residue_of[ag.memory_id()]
      if (k not in by_residue):
        by_residue[k] = residue_atom_groups(rg, [])
        parts.append((k, by_residue[k]))
      by_residue[k].atom_groups().append(ag)
  for k, residue in parts:
    labels = conformer_labels(residue)
    if (len(labels) < 2): continue
    occ_r = dict([(label, label_occupancy(residue, label)) for label in labels])
    borrows = {}
    # again while a pass borrows more: a borrow by a later conformer can
    # settle a gap an H and a D left open in an earlier one. A name whose
    # gap they still leave open is borrowed by no conformer of its
    # residue, as which ones took it would depend on their order
    left_open = set()
    while (True):
      n_borrowed = sum([len(b.borrowers) for b in borrows.values()])
      ties = set()
      rg_truncated = []
      for ag in residue.atom_groups():
        if (ag.altloc not in labels): continue
        _complete_conformer(rg=residue, labels=labels, occ_r=occ_r,
          atom_group=ag, borrows=borrows, truncated=rg_truncated, ties=ties,
          left_open=left_open)
      if (sum([len(b.borrowers) for b in borrows.values()]) != n_borrowed):
        continue
      if (len(ties) == 0): break
      left_open |= ties
      for key in list(borrows.keys()):
        if ((key[1], normalized_name(borrows[key].atom)) in left_open):
          del borrows[key]
    truncated.extend(rg_truncated)
    if (len(borrows) > 0):
      share_labels = site_labels.get(k, set(labels))
      plans.append((residue, share_labels, occ_r, borrows))
  for residue, share_labels, occ_r, borrows in plans:
    for b in borrows.values():
      if (_is_shared(residue, share_labels, b)):
        continue # shared: occupancy kept, nothing to split
      borrower_labels = [y for y, ag_y in b.borrowers]
      if (sum([occ_r[y] for y in [b.source_label] + borrower_labels]) == 0):
        raise Sorry("all conformers of residue \"%s\" have zero occupancy; "
          "cannot split" % b.residue_id)
  shared, shared_needed_by, copied = [], [], []
  for residue, share_labels, occ_r, borrows in plans:
    for b in borrows.values():
      atom, p, rg_id = b.atom, b.source_label, b.residue_id
      name = atom.name.strip()
      borrower_labels = [y for y, ag_y in b.borrowers]
      if (_is_shared(residue, share_labels, b)):
        shared.append((rg_id, name, p))
        shared_needed_by.append(sorted(borrower_labels))
        if (check_only): continue
        ag_p = atom.parent()
        blank = _blank_atom_group(residue.rg, ag_p.resname)
        moved = atom.detached_copy()
        ag_p.remove_atom(atom)
        blank.append_atom(moved)
        continue
      weights = [occ_r[p]] + [occ_r[y] for y in borrower_labels]
      total = atom.occ
      site_occ = b.name_occ
      for a in _hydrogen_only_atoms(residue, share_labels, atom):
        site_occ += a.occ
      if (abs(sum(weights) - site_occ) > OCCUPANCY_TOLERANCE and
          rg_id not in inconsistent):
        inconsistent.append(rg_id)
      for (y, ag_y), w in zip(b.borrowers, weights[1:]):
        occ = total * w / sum(weights)
        copied.append((rg_id, name, p, y, occ))
        if (check_only): continue
        copy = atom.detached_copy()
        copy.set_occ(occ)
        ag_y.append_atom(copy)
      if (not check_only): atom.set_occ(total * weights[0] / sum(weights))
    # only after every edit: a later copy may still go into such a group
    if (not check_only):
      for ag in residue.rg.atom_groups():
        if (ag.atoms_size() == 0): residue.rg.remove_atom_group(ag)
  changed = len(shared) + len(copied) + len(distributed) > 0
  if (changed and not check_only):
    hierarchy.atoms_reset_serial()
    hierarchy.atoms().reset_i_seq()
  result = group_args(
    shared            = shared,
    shared_needed_by  = shared_needed_by,
    copied            = copied,
    distributed       = distributed,
    truncated         = [t[:4] for t in truncated],
    truncated_details = [t[4] for t in truncated],
    inconsistent      = inconsistent,
    changed           = changed)
  for line in report_lines(result):
    print(line, file=log)
  return result

def report_lines(result):
  """
  Log lines for the result of run.

  Parameters
  ----------
  result : libtbx.group_args
    As returned by run.

  Returns
  -------
  list of str
    One line per shared atom, per residue group and pair of labels copied,
    per blank atom of a microheterogeneity site copied into its conformers,
    and per truncated conformer; empty if nothing happened.
  """
  lines = []
  for (rg_id, name, p), needed_by in zip(result.shared,
                                         result.shared_needed_by):
    lines.append("%s %s: altloc %s -> shared (needed by %s)" % (
      rg_id, name, p, ", ".join(needed_by)))
  pairs = [] # (rg_id, source label, target label)
  names = {}
  for rg_id, name, p, y, occ in result.copied:
    key = (rg_id, p, y)
    if (key not in names):
      pairs.append(key)
      names[key] = []
    names[key].append(name)
  for rg_id, p, y in pairs:
    lines.append("%s %s: copied %s -> %s" % (
      rg_id, ", ".join(names[(rg_id, p, y)]), p, y))
  targets = {} # (source residue id, atom name): its targets, in order
  for rg_id, name, target_id, y, occ in getattr(result, "distributed", []):
    key = (rg_id, name)
    if (key not in targets):
      targets[key] = []
    # the residue name where it is not the source's
    targets[key].append(y if target_id == rg_id
      else "%s (%s)" % (y, target_id.split()[0]))
  for (rg_id, name), labels in targets.items():
    lines.append("%s %s: blank -> %s" % (rg_id, name, ", ".join(labels)))
  for rg_id, (name, p, d, anchor, x) in zip(
      [t[0] for t in result.truncated], result.truncated_details):
    lines.append("%s %s: %s copy is %.1f A from %s, not borrowed; "
      "truncated in %s" % (rg_id, name, p if p != "" else "blank", d,
      "%s %s" % (anchor, x), x))
  return lines
