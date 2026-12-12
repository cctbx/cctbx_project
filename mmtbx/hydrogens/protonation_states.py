"""
Protonation states read from the hydrogens a model has: the side chains
whose state matters (His, Asp, Glu, Lys, Arg, Tyr, Cys), the ends of the
chains, and both sides of every chain break. Each gives a state: what
the residue has, whether that is worth a look (for instance a His with
both HD1 and HE2), and whether it can go to QM as it is (its valence
complete: not a chain start with only its peptide H, say).

phenix.development.the_run_down prints them, and Phenix's Bird's-eye view
draws them. Nothing here places or moves a hydrogen.
"""
from __future__ import absolute_import, division, print_function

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

METALS = frozenset([
  "LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "AL", "GA", "V",
  "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "MO", "W", "RU", "RH", "PD",
  "AG", "CD", "IR", "PT", "AU", "HG", "PB", "TL", "SN", "SB", "BI"])

PEPTIDE = 2.0   # A: the longest C-N still taken as a peptide bond
S_BOND = 2.5    # A: a Cys S this close to another residue's atom is bonded
S_METAL = 3.0   # A: ... and this close to a metal, bound to it

# one residue, for assign_states: ``key`` names it in the result;
# ``heavy`` and ``h`` are its heavy atoms' and its hydrogens' names;
# ``n_linked``, ``c_linked``: its N, its C is bonded to another residue
# (the one before or after it in its chain, or a cap)
residue_info = namedtuple("residue_info",
                          "key resname heavy h n_linked c_linked")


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


def side_chain_state(resname, h, bonded=False, metal=False, heavy=None):
  """
  The state of the side chain of a ``resname`` with the hydrogens ``h``
  (names), or None: nothing to say (its usual state at pH 7, a residue
  type not looked at, or ``heavy``, its heavy atoms' names, short of the
  atoms that carry them). A Cys's state depends on its sulphur:
  ``bonded`` (in a disulphide, or to a covalent ligand) or bound to a
  ``metal``, it has no HG. Not usable for QM: a His with neither ring H,
  a Lys with one H or none on NZ, an Arg missing more than one of its H;
  and, errors in the model, an Asp or Glu with an H on both O, a Cys
  with HG and its S bonded.
  """
  if heavy is not None and not set(CARRIERS.get(resname, ())) <= set(heavy):
    return None
  if resname == "HIS":
    d, e = "HD1" in h, "HE2" in h
    ring = ("ND1", "NE2")
    if d and e:
      return state("His+ (HD1, HE2)", True, True, ring)
    if d or e:                                       # either is usual
      on = "HD1" if d else "HE2"
      return state("His " + on, False, True, _on([on]))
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


def n_end_state(resname, h, at_break=False):
  """
  The state of the amino end of a chain (or, ``at_break``, the side of a
  chain break after it) on a ``resname`` with the hydrogens ``h``. A
  chain's own end is usual as NH3+ (Pro: NH2+); either side of a break is
  always flagged, so what it holds can be seen. Not usable for QM: an N
  with a single H (Pro: none), and a Pro N with three (an error).
  """
  on_n = set(("H1", "H2", "H3")) & set(h)
  pro = resname == "PRO"
  if "H" in h and "H1" not in h and (on_n or pro):
    on_n.add("H1")     # H, H2, H3: phenix adds H2 and H3 to a start's H;
                       # and a Pro's only H is on its N, whatever its name
  n = len(on_n)
  if n == 3 and pro:
    what, usual, qm_ok = "three H on a Pro N (an error)", False, False
  elif n == 3 or n == 2 and pro:
    what, usual, qm_ok = ("NH2+" if pro else "NH3+"), True, True
  elif n == 2:
    what, usual, qm_ok = "NH2 (neutral)", False, True
  elif n == 1 and pro:
    what, usual, qm_ok = "NH (neutral)", False, True
  elif n == 1:
    what, usual, qm_ok = "one of H1, H2, H3", False, False
  elif "H" in h:
    what, usual, qm_ok = "one H (peptide H)", False, False
  else:
    what, usual, qm_ok = "no H", False, False
  where = "Break, N side" if at_break else "N-terminus"
  return state("%s: %s" % (where, what), at_break or not usual, qm_ok,
               ("N",))


def c_end_state(heavy, h, at_break=False):
  """
  The state of the carboxyl end of a chain (or, ``at_break``, the side of
  a chain break before it) with the heavy atoms ``heavy`` and the
  hydrogens ``h`` (names). A chain's own end is usual as COO-, or as
  Phenix's small neutral cap, an H named HC on the C in place of OXT
  (COH); either side of a break is always flagged. Not usable for QM: a C
  with neither OXT nor HC, or with both.
  """
  oxt, hc = "OXT" in heavy, "HC" in h
  if oxt and hc:
    what, usual, qm_ok = "OXT and HC (an error)", False, False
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
  """Whether a residue's heavy atoms (names) hold an amino acid's N, CA, C
  (a cap such as ACE or NH2 does not)."""
  return {"N", "CA", "C"} <= set(heavy)


def assign_states(chains, bonded=(), metal=(), placed_h_only=False):
  """
  The protonation states of ``chains``: lists of residue_info, each
  chain's residues in order (residues that are not amino acids, such as
  an ACE cap, are passed over). An amino acid whose N is not bonded to
  another residue starts the chain, or is the N side of a break if an
  amino acid comes before it in its chain; likewise at its C. ``bonded``
  and ``metal`` hold the keys of the residues whose sulphur is bonded to
  another residue (a disulphide, a covalent ligand) or bound to a metal.

  ``placed_h_only``: read a kind (a residue name, or the chain starts as
  "N-terminus") only where at least one residue of that kind in
  ``chains`` has the hydrogens PLACED names for it, as a refinement with
  riding hydrogens can leave out every His ring H or Tyr HH. Either side
  of a break is read all the same, and is no evidence for the starts.

  Returns group_args with
    has_h: whether any amino acid has a hydrogen (if not, nothing is read);
    states: {key: [state, ...]}, in chain order, for each amino acid
      with something to say;
    not_read: {kind: n}: with placed_h_only, the number of residues of a
      kind that would have been flagged but were not read.
  """
  result = group_args(has_h=False, states=OrderedDict(),
                      not_read=OrderedDict())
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
    if not placed_h_only or kind not in PLACED or kind in placed:
      return part
    if part is not None and part.unusual:
      result.not_read[kind] = result.not_read.get(kind, 0) + 1
    return None
  for r, n_end, n_break, c_end, c_break in rows:
    parts = []
    if n_end:
      part = n_end_state(r.resname, r.h, at_break=n_break)
      parts.append(part if n_break else read("N-terminus", part))
    parts.append(read(r.resname, side_chain_state(
      r.resname, r.h, bonded=r.key in bonded, metal=r.key in metal,
      heavy=r.heavy)))
    if c_end:
      parts.append(c_end_state(r.heavy, r.h, at_break=c_break))
    parts = [p for p in parts if p is not None]
    if parts:
      result.states[r.key] = parts
  return result


WATERS = frozenset(["HOH", "WAT", "DOD", "H2O", "D2O"])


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


def _element(atom):
  """An atom's element (upper case), from its name when the element
  column is blank: a four-character name starting with H or D (HD21) is a
  hydrogen's."""
  e = atom.element.strip()
  if not e:
    e = (atom.determine_chemical_element_simple() or "").strip()
    name = atom.name
    if not e and len(name.strip()) == 4 and name[0] in "HD":
      e = name[0]
  return e.upper()


def _h_name(atom):
  """A hydrogen's name; a deuterium's as a hydrogen's (DE2 as HE2)."""
  name = atom.name.strip()
  if _element(atom) == "D" and name.startswith("D"):
    return "H" + name[1:]
  return name


def default_key(chain, rg):
  """A residue's key in from_hierarchy's result: "A 57 HIS"."""
  ags = list(_first_conformer(rg))
  return "%s %s %s" % (chain.id, rg.resid().strip(),
                       ags[0].resname.strip() if ags else "")


class _model_atoms(object):
  """
  The first model of a hierarchy: its residue groups (rgs: (chain, rg))
  and, for each of its atoms, its site, its residue (an index in rgs) and
  its kind: "H" (or D), "metal", "water" (a water's O) or its element.
  """

  def __init__(self, hierarchy):
    from scitbx.array_family import flex
    self.rgs, sites, self.owners, self.kinds = [], [], [], []
    for chain in hierarchy.models()[0].chains():
      for rg in chain.residue_groups():
        water = rg.atom_groups()[0].resname.strip() in WATERS
        for a in rg.atoms():
          e = _element(a)
          sites.append(a.xyz)
          self.owners.append(len(self.rgs))
          self.kinds.append("H" if e in ("H", "D") else "water" if water
                            else "metal" if e in METALS else e)
        self.rgs.append((chain, rg))
    self.sites = flex.vec3_double(sites)

  def near(self, atom, owner, cutoff):
    """(index, distance) of each atom of another residue than ``owner``
    within ``cutoff`` of ``atom``."""
    d = (self.sites - atom.xyz).norms()
    for k in (d <= cutoff).iselection():
      if self.owners[k] != owner:
        yield k, d[k]

  def first_conformer(self, i):
    """The resname, heavy atoms ({name: atom}) and hydrogens' names of the
    first conformer of the residue rgs[i]."""
    ags = list(_first_conformer(self.rgs[i][1]))
    atoms = [a for ag in ags for a in ag.atoms()]
    heavy = dict((a.name.strip(), a) for a in atoms
                 if _element(a) not in ("H", "D"))
    h = frozenset(_h_name(a) for a in atoms if _element(a) in ("H", "D"))
    return (ags[0].resname.strip() if ags else ""), heavy, h


def sulphur_contacts(hierarchy, key=default_key, _atoms=None):
  """
  (bonded, metal): the keys (``key(chain, residue_group)``) of the Cys in
  the first model of ``hierarchy`` whose sulphur (first conformer) is
  bonded to another residue, an atom of it (not a hydrogen, a metal or a
  water) within S_BOND, or bound to a metal (in a metal ion or a ligand
  such as a haem), within S_METAL.
  """
  m = _atoms or _model_atoms(hierarchy)
  bonded, metal = set(), set()
  for i, (chain, rg) in enumerate(m.rgs):
    resname, heavy, _ = m.first_conformer(i)
    if resname != "CYS" or "SG" not in heavy:
      continue
    for k, d in m.near(heavy["SG"], i, max(S_BOND, S_METAL)):
      kind = m.kinds[k]
      if kind == "metal" and d <= S_METAL:
        metal.add(key(chain, rg))
      elif kind not in ("H", "metal", "water") and d <= S_BOND:
        bonded.add(key(chain, rg))
  return bonded, metal


def from_hierarchy(hierarchy, placed_h_only=False):
  """
  The protonation states (assign_states) of the first model of
  ``hierarchy``, from the first conformer of each residue group, keyed
  "A 57 HIS" (default_key); a chain is all the residues with its chain id.
  An amino acid's N is bonded to another residue when a carbon of it is
  within PEPTIDE, and its C when a nitrogen is: so a cap, a chromophore or
  the next residue, in this chain object or another. A lone amino acid
  given as HETATM (bonded at neither end) is a ligand and is passed over.
  Cys sulphurs: sulphur_contacts.
  """
  m = _model_atoms(hierarchy)
  bonded, metal = sulphur_contacts(hierarchy, _atoms=m)
  chains, seen = OrderedDict(), set()
  for i, (chain, rg) in enumerate(m.rgs):
    resname, heavy, h = m.first_conformer(i)
    key = default_key(chain, rg)
    if not is_amino_acid(heavy) or key in seen:
      continue
    seen.add(key)
    n_linked = any(m.kinds[k] == "C" for k, _ in
                   m.near(heavy["N"], i, PEPTIDE))
    c_linked = any(m.kinds[k] == "N" for k, _ in
                   m.near(heavy["C"], i, PEPTIDE))
    if not (n_linked or c_linked) and all(a.hetero for a in rg.atoms()):
      continue
    chains.setdefault(chain.id, []).append(residue_info(
      key, resname, frozenset(heavy), h, n_linked, c_linked))
  return assign_states(list(chains.values()), bonded=bonded, metal=metal,
                       placed_h_only=placed_h_only)
