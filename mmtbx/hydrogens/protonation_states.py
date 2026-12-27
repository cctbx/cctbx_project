"""
Protonation states read from the hydrogens a model has: the side chains
whose state matters (His, Asp, Glu, Lys, Arg, Tyr, Cys), the ends of the
chains, and both sides of every chain break. Each gives a state: what
the residue has, whether that is worth a look (for instance a His with
both HD1 and HE2), and whether it can go to QM as it is (its valence
complete: not a chain start with only its peptide H, say).

phenix.development.the_run_down prints them. Nothing here places or moves
a hydrogen.
"""
from collections import OrderedDict, namedtuple

from libtbx import group_args

ARG_H = ("HE", "HH11", "HH12", "HH21", "HH22")
ACID_H = {"ASP": ("HD1", "HD2"), "GLU": ("HE1", "HE2")}

# the heavy atoms that carry the hydrogens looked at: a side chain cut
# short before them (no NZ) has no state to read
CARRIERS = {"HIS": ("ND1", "NE2"), "ASP": ("OD1", "OD2"),
            "GLU": ("OE1", "OE2"), "LYS": ("NZ",), "ARG": ("NE", "NH1", "NH2"),
            "TYR": ("OH",), "CYS": ("SG",)}

# the hydrogens that show a model places those of a kind (a residue name,
# or "N-terminus" for the amino ends of chains and of breaks): see
# assign_states(placed_h_only=True)
PLACED = {"HIS": ("HD1", "HE2"), "ASP": ("HD1", "HD2"),
          "GLU": ("HE1", "HE2"), "LYS": ("HZ1", "HZ2", "HZ3"), "ARG": ARG_H,
          "TYR": ("HH",), "CYS": ("HG",),
          "N-terminus": ("H", "H1", "H2", "H3")}

S_METAL = 3.0   # A: a Cys S, or a His N, this close to a metal is bound to it

# the elements a Lys N, a His ring N or a Tyr O is taken as bonded to: not
# O, as the restraints bond a salt bridge shorter than 2.2 A too
COVALENT = frozenset(["C", "P", "S"])

# one residue, for assign_states: ``key`` names it in the result;
# ``heavy`` and ``h`` are its heavy atoms' and its hydrogens' names;
# ``n_linked``, ``c_linked``: its N, its C is bonded to another residue
# (the one before or after it in its chain, or a cap), or its N is in an
# amide of its own (a pyroglutamate, a formyl-methionine); ``n_heavy``: how
# many of its own heavy atoms its N is bonded to (two for a Pro)
residue_info = namedtuple("residue_info",
                          "key resname heavy h n_linked c_linked n_heavy",
                          defaults=(1,))


# a residue's protonation state: what it has (``text``), whether that is
# worth a look (``unusual``), whether its valence is complete, so that it
# can go to QM as it is (``qm_ok``), and the heavy atoms it is about, the
# ones that carry its H or should (``atoms``, names)
state = namedtuple("state", "text unusual qm_ok atoms")

# the heavy atom each hydrogen looked at is on
H_ON = {"HD1": "ND1", "HE2": "NE2", "HE": "NE", "HH11": "NH1", "HH12": "NH1",
        "HH21": "NH2", "HH22": "NH2"}
ACID_ON = {"HD1": "OD1", "HD2": "OD2", "HE1": "OE1", "HE2": "OE2"}


def _on(names, table=H_ON):
  """The heavy atoms hydrogens ``names`` are on, each once, in order."""
  out = []
  for n in names:
    if table[n] not in out:
      out.append(table[n])
  return tuple(out)


def side_chain_state(resname, h, bonded=(), metal=(), heavy=None):
  """
  The state of a side chain.

  Not usable for QM: a His with neither ring H (unless a ring N is bonded,
  or both are at metals), a Lys with one H or none on an NZ that is not
  bonded, an Arg missing more than one of its H; and, errors in the model,
  an Asp or Glu with an H on both O, a Cys, Lys, His or Tyr with an H too
  many on an atom that is bonded, and a His with an H on a ring N that is at
  a metal.

  Parameters
  ----------
  resname : str
    The residue's name.
  h : set of str
    The names of its hydrogens.
  bonded : container of str, optional
    The names of its atoms bonded to another residue: a Cys S in a
    disulphide or on a covalent ligand, which has no HG; a Lys N (a Schiff
    base, an isopeptide), which has one H or two, or none as an imine; a
    His ring N or a Tyr O, which has no H.
  metal : container of str, optional
    The names of its atoms bound to a metal: a Cys S, a His ring N.
  heavy : set of str, optional
    The names of its heavy atoms, to pass over a side chain cut short of
    the atoms that carry the hydrogens.

  Returns
  -------
  state or None
    None for the usual state of an Asp, Glu, Lys, Arg, Tyr or Cys, and
    where nothing can be read (another type, a side chain cut short). A
    His and a Cys at a metal always have a state, not ``unusual`` if it is
    the usual one.
  """
  if heavy is not None and not set(CARRIERS.get(resname, ())) <= set(heavy):
    return None
  if resname == "HIS":
    on = [n for n in ("HD1", "HE2") if n in h]
    ring = ("ND1", "NE2")
    for n in on:
      if H_ON[n] in bonded:
        return state("His %s with its N bonded" % n, True, False, _on([n]))
      if H_ON[n] in metal:
        return state("His %s with its N at a metal" % n, True, False,
                     _on([n]))
    if bonded:
      return state("His+ bonded (%s)" % on[0], True, True, ring) if on else \
        state("His bonded, no ring H", False, True, ring)
    if len(on) == 2:
      return state("His+ (HD1, HE2)", True, True, ring)
    if on:                                           # either is usual
      return state("His " + on[0], False, True, _on(on))
    if set(ring) <= set(metal):
      return state("His between two metals, no ring H", False, True, ring)
    return state("His, no HD1 or HE2", True, False, ring)
  if resname in ACID_H:
    on = [n for n in ACID_H[resname] if n in h]
    if len(on) == 2:
      return state("%s, %s and %s (an error)" % (resname.title(), on[0],
                                                 on[1]), True, False,
                   _on(on, ACID_ON))
    return state("%s neutral (%s)" % (resname.title(), on[0]), True,
                 True, _on(on, ACID_ON)) if on else None
  if resname == "LYS":
    n = sum(1 for x in ("HZ1", "HZ2", "HZ3") if x in h)
    if bonded:
      if n == 3:
        return state("Lys NH3+ with its N bonded", True, False, ("NZ",))
      return None if n else state("Lys bonded, no H on NZ", True, True,
                                  ("NZ",))
    if n == 3:
      return None
    if n == 2:
      return state("Lys neutral (NH2)", True, True, ("NZ",))
    return state("Lys, no H on NZ" if n == 0 else "Lys, one H on NZ", True,
                 False, ("NZ",))
  if resname == "ARG":
    missing = [n for n in ARG_H if n not in h]
    if not missing:
      return None
    if len(missing) == 1:
      return state("Arg neutral (no %s)" % missing[0], True, True,
                   _on(missing))
    return state("Arg, no " + ", ".join(missing), True, False, _on(missing))
  if resname == "TYR":
    if bonded:
      return state("Tyr HH with its O bonded", True, False, ("OH",)) \
        if "HH" in h else None
    return None if "HH" in h else state("Tyr phenolate (no HH)", True, True,
                                        ("OH",))
  if resname == "CYS":
    hg = "HG" in h
    sg = ("SG",)
    if bonded:
      return state("Cys SH with its S bonded", True, False, sg) if hg \
        else None
    if metal:
      return state("Cys SH at a metal", True, True, sg) if hg else \
        state("Cys thiolate at a metal", False, True, sg)
    return None if hg else state("Cys thiolate (no HG)", True, True, sg)
  return None


def n_end_state(h, n_heavy=1, at_break=False):
  """
  The state of the amino end of a chain, or of the side of a chain break
  after it.

  A chain's own end is usual charged, with four bonds on N (NH3+; a Pro's
  NH2+); either side of a break is always flagged, so what it holds can be
  seen. Not usable for QM: an N with fewer than three bonds (NH2 is
  neutral; a Pro's NH), or with more than four (an error).

  Parameters
  ----------
  h : set of str
    The names of the hydrogens of the residue there.
  n_heavy : int, optional
    How many heavy atoms its N is bonded to: one, or two for a Pro.
  at_break : bool, optional
    Whether it is a side of a break.

  Returns
  -------
  state
  """
  # H with H2 and H3 too: phenix adds those to a start's H
  n = len(set(PLACED["N-terminus"]) & set(h))
  bonds = n_heavy + n
  group = "N" + ("H" if n else "") + (str(n) if n > 1 else "")
  usual, qm_ok = bonds == 4, bonds in (3, 4)
  if bonds > 4:
    what = "%d H on N (too many, an error)" % n
  elif bonds == 4:
    what = group + "+"
  elif bonds == 3:
    what = group + " (neutral)"
  elif n:
    what = "one H (peptide H)" if "H" in h else "one of H1, H2, H3"
  else:
    what = "no H"
  where = "Break, N side" if at_break else "N-terminus"
  return state("%s: %s" % (where, what), at_break or not usual, qm_ok,
               ("N",))


def c_end_state(heavy, h, at_break=False):
  """
  The state of the carboxyl end of a chain, or of the side of a chain
  break before it.

  A chain's own end is usual as COO-, or as Phenix's small neutral cap, an
  H named HC on the C in place of OXT (COH); either side of a break is
  always flagged. Not usable for QM: a C with neither OXT nor HC, or with
  both, or without its O. Atoms are known by name: from_model gives the
  name O to an oxygen or sulphur named otherwise in a modified residue.

  Parameters
  ----------
  heavy : set of str
    The names of the heavy atoms of the residue there.
  h : set of str
    The names of its hydrogens.
  at_break : bool, optional
    Whether it is a side of a break.

  Returns
  -------
  state
  """
  oxt, hc = "OXT" in heavy, "HC" in h
  if oxt and hc:
    what, usual, qm_ok = "OXT and HC (an error)", False, False
  elif (oxt or hc) and "O" not in heavy:
    what, usual, qm_ok = "no O", False, False
  elif oxt:
    what, usual, qm_ok = ("COOH (neutral)", False, True) if "HXT" in h \
      else ("COO-", True, True)
  elif hc:
    what, usual, qm_ok = "COH (HC)", True, True
  else:
    what, usual, qm_ok = "no OXT", False, False
  where = "Break, C side" if at_break else "C-terminus"
  return state("%s: %s" % (where, what), at_break or not usual, qm_ok,
               ("C", "O", "OXT") if oxt else ("C", "O"))


def is_amino_acid(heavy):
  """
  Whether a residue is an amino acid (a cap such as ACE or NH2 is not).

  Parameters
  ----------
  heavy : iterable of str
    The names of its heavy atoms.

  Returns
  -------
  bool
    Whether they include N, CA and C.
  """
  return {"N", "CA", "C"} <= set(heavy)


def assign_states(chains, bonded=None, metal=None, placed_h_only=False):
  """
  The protonation states of the amino acids of some chains.

  An amino acid whose N is not linked (see residue_info) starts the chain,
  or is the N side of a break if an amino acid comes before it in its
  chain; likewise at its C.

  Parameters
  ----------
  chains : list of list of residue_info
    Each chain's residues in order. Those that are not amino acids, such
    as an ACE cap, are passed over.
  bonded : dict, optional
    {key: names}: of a Cys, Lys, His or Tyr, those of S, NZ, the ring N or
    OH that are bonded to another residue (a disulphide, a covalent ligand).
  metal : dict, optional
    {key: names}: of a Cys or His, those of S or the ring N that are bound
    to a metal.
  placed_h_only : bool, optional
    Read a kind (a residue name, or the chain starts as "N-terminus") only
    where at least one residue of that kind has one of the hydrogens
    PLACED names for it: some models leave out every His ring H or Tyr HH.
    Either side of a break is read all the same, and is no evidence for
    the starts.

  Returns
  -------
  group_args
    has_h: whether any amino acid has a hydrogen (if not, nothing is read).
    states: {key: [state, ...]}, in chain order, for each amino acid with
    something to say.
    not_read: {kind: n}, with placed_h_only: how many residues of a kind
    would have been flagged but were not read.
  """
  result = group_args(has_h=False, states=OrderedDict(),
                      not_read=OrderedDict())
  bonded = bonded or {}
  metal = metal or {}
  rows = []
  placed = set()
  for chain in chains:
    aa = [r for r in chain if is_amino_acid(r.heavy)]
    for j, r in enumerate(aa):
      start = not r.n_linked and j == 0
      rows.append((r, not r.n_linked, j > 0, not r.c_linked, j < len(aa) - 1))
      h = set(r.h)
      if h:
        result.has_h = True
      if h & set(PLACED.get(r.resname, ())):
        placed.add(r.resname)
      if start and h & set(PLACED["N-terminus"]):
        placed.add("N-terminus")
  if not result.has_h:
    return result

  def read(kind, part):
    if not placed_h_only or kind in placed:
      return part
    if part is not None and part.unusual:
      result.not_read[kind] = result.not_read.get(kind, 0) + 1
    return None
  for r, n_end, n_break, c_end, c_break in rows:
    parts = []
    if n_end:
      part = n_end_state(r.h, n_heavy=r.n_heavy, at_break=n_break)
      parts.append(part if n_break else read("N-terminus", part))
    parts.append(read(r.resname, side_chain_state(
      r.resname, r.h, bonded=bonded.get(r.key, ()),
      metal=metal.get(r.key, ()), heavy=r.heavy)))
    if c_end:
      parts.append(c_end_state(r.heavy, r.h, at_break=c_break))
    parts = [p for p in parts if p is not None]
    if parts:
      result.states[r.key] = parts
  return result


def _first_conformer(rg):
  """The atom groups of a residue group's first conformer: those with no
  altloc and those of its first altloc."""
  first = None
  for ag in rg.atom_groups():
    alt = ag.altloc.strip()
    if alt:
      first = first or alt
      if alt != first:
        continue
    yield ag


def _names(resname, atoms):
  """The names of a residue's ``atoms`` as the PDB has them now: a
  deuterium's as a hydrogen's (DE2 as HE2), the old ones (1HZ) and X-PLOR's
  (HT1, OT2) as the present ones."""
  from iotbx.pdb.atom_name_interpretation import interpreters
  names = [a.name.strip() for a in atoms]
  # a residue without an interpreter: its main chain is an Ala's
  known = interpreters.get(resname, interpreters["ALA"]).match_atom_names(
    names).mon_lib_names()
  # HC is Phenix's small cap (see c_end_state), not X-PLOR's HXT
  return [name if name == "HC" or k is None else k
          for name, k in zip(names, known)]


def _bonds(model):
  """(own, other), each {i_seq: [j_seq, ...]}: the atoms each atom of
  ``model`` is bonded to in the model's restraints, those of its own residue
  apart from those of another, or of a symmetry mate (its own residue's
  too)."""
  residue = [a.parent().parent().memory_id()
             for a in model.get_hierarchy().atoms()]
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  own, other = {}, {}
  pairs = [(p.i_seqs, own if residue[p.i_seqs[0]] == residue[p.i_seqs[1]]
            else other) for p in simple]
  pairs.extend(((p.i_seq, p.j_seq), other) for p in asu)
  for (i, j), bonds in pairs:
    bonds.setdefault(i, []).append(j)
    bonds.setdefault(j, []).append(i)
  return own, other


def from_model(model, placed_h_only=False):
  """
  Protonation states of the first model of a processed model, from the
  first conformer of each residue group.

  The bonds between residues are those of the model's restraints: the
  peptide links that tell the ends and the breaks of the chains (a chain is
  all the residues with its chain id), disulphides (to a symmetry mate too)
  and covalent ligands. So a side chain bonded to a residue that
  pdb_interpretation does not link to it (by default a nucleotide, a small
  molecule as GOL, another amino acid's side chain but for a disulphide;
  or anything on a Tyr O that has its HH) is read as not bonded. An N in an
  amide of its own residue (a pyroglutamate, a formyl-methionine) is linked,
  as under a cap. A metal at a Cys S or a His N is also looked for within
  S_METAL in the model, but not in another conformer or in its symmetry
  mates, as by default the restraints bond few metals but zinc. A lone amino
  acid (bonded at neither end) given as HETATM is a ligand and is passed
  over; one given as ATOM is read, as residues cut out around a site are
  written so.

  Parameters
  ----------
  model : mmtbx.model.manager
    Processed with make_restraints=True.
  placed_h_only : bool, optional
    See assign_states.

  Returns
  -------
  group_args
    See assign_states; the keys are as "A 57 HIS" ("57 HIS" if the chain
    id is blank).
  """
  from cctbx.eltbx.chemical_elements import metals_upper_set
  all_metals = metals_upper_set()
  hierarchy = model.get_hierarchy()
  atoms_all = hierarchy.atoms()
  elements = [a.element.strip().upper() for a in atoms_all]
  own, other = _bonds(model)
  first = hierarchy.models()[0]
  metals = [a for a in first.atoms() if elements[a.i_seq] in all_metals]

  def partners(atom):
    return [elements[j] for j in other.get(atom.i_seq, ())]

  def at_metal(atom, h_atom):
    # a metal in another conformer than the atom or its H is never there
    # with them
    altlocs = set(a.parent().altloc.strip() for a in (atom, h_atom) if a)
    near = [atoms_all[j] for j in other.get(atom.i_seq, ())
            if elements[j] in all_metals]
    near.extend(m for m in metals if atom.distance(m) <= S_METAL)
    return any(len((altlocs | {m.parent().altloc.strip()}) - {""}) <= 1
               for m in near)
  bonded, metal = {}, {}
  chains = OrderedDict()
  for chain in first.chains():
    for rg in chain.residue_groups():
      ags = list(_first_conformer(rg))
      resname = ags[0].resname.strip()
      atoms = [a for ag in ags for a in ag.atoms()]
      heavy, h = {}, {}
      for name, a in zip(_names(resname, atoms), atoms):
        if elements[a.i_seq] in ("H", "D"):
          h[name] = a
        else:
          heavy[name] = a
      if not is_amino_acid(heavy):
        continue
      n_linked = "C" in partners(heavy["N"])
      c_linked = "N" in partners(heavy["C"])
      if not (n_linked or c_linked) and all(a.hetero for a in rg.atoms()):
        continue
      conformer = set(a.i_seq for a in heavy.values())
      on_n = [j for j in own.get(heavy["N"].i_seq, ()) if j in conformer]
      if any(elements[k] == "O" for j in on_n if j != heavy["CA"].i_seq
             for k in own[j]):
        n_linked = True                              # an amide of its own
      if "O" not in heavy:
        # some modified residues name the O, or an S in its place, otherwise
        on_c = own.get(heavy["C"].i_seq, ())
        for name, a in list(heavy.items()):
          if (name != "OXT" and a.i_seq in on_c
              and elements[a.i_seq] in ("O", "S")):
            heavy["O"] = a
      key = ("%s %s %s" % (chain.id, rg.resid().strip(), resname)).strip()
      carriers = [n for n in CARRIERS.get(resname, ()) if n in heavy]
      if resname == "CYS":
        bonded[key] = [n for n in carriers
                       if set(partners(heavy[n])) - all_metals]
      elif resname in ("HIS", "LYS", "TYR"):
        bonded[key] = [n for n in carriers
                       if COVALENT.intersection(partners(heavy[n]))]
      if resname in ("CYS", "HIS"):
        metal[key] = [n for n, on in zip(CARRIERS[resname], PLACED[resname])
                      if n in heavy and at_metal(heavy[n], h.get(on))]
      chains.setdefault(chain.id, []).append(residue_info(
        key, resname, frozenset(heavy), frozenset(h), n_linked, c_linked,
        len(on_n) or 1))      # 0: a residue without restraints
  return assign_states(list(chains.values()), bonded=bonded, metal=metal,
                       placed_h_only=placed_h_only)
