"""iotbx.pdb.conformers: the atoms of each conformer of a model
with alternate conformations, and a hierarchy of one conformer."""
import iotbx.pdb
from iotbx.pdb import conformers

def atom(serial, name, altloc, resname, resseq, x, occ=1.0, element=None,
         record="ATOM", chain="A", icode=" "):
  """A PDB ATOM or HETATM line at (x, 0, 0)."""
  if element is None:
    element = name.strip()[0]
  return ("%-6s%5d %-4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f 20.00"
          "          %2s"
          % (record, serial, name, altloc, resname, chain, resseq, icode, x,
             0.0, 0.0, occ, element))

def hierarchy(lines):
  """The hierarchy of PDB lines."""
  inp = iotbx.pdb.input(source_info=None, lines=lines)
  return inp.construct_hierarchy()

def bond_table(h, pairs):
  """{i_seq: bonded i_seqs} from pairs of (resseq, name, altloc)."""
  index = {}
  for a in h.atoms():
    key = (int(a.parent().parent().resseq), a.name.strip(),
           a.parent().altloc.strip())
    index[key] = a.i_seq
  result = {}
  for p, q in pairs:
    i, j = index[p], index[q]
    for k, l in ((i, j), (j, i)):
      if k not in result:
        result[k] = set()
      result[k].add(l)
  return result

def names(atoms):
  """(resseq, name, altloc) of each atom."""
  return [(int(a.parent().parent().resseq), a.name.strip(),
           a.parent().altloc.strip()) for a in atoms]

def selected_names(h, selection):
  """names() of the atoms of h in selection."""
  return names(a for a in h.atoms() if selection[a.i_seq])

def kept(found, altlocs, keep):
  """{altloc: the names of found[altloc] for which keep(name) is true}."""
  result = {}
  for altloc in altlocs:
    result[altloc] = [n for n in found[altloc] if keep(n)]
  return result

def has_altloc(name):
  """Whether a name of names() has an altloc."""
  return name[2] != ""

def selections(h, bonded):
  """{altloc: sorted names() of the conformer}."""
  return dict((a, sorted(selected_names(h, s))) for a, s in
              conformers.conformer_selections(h, bonded))

# SER 1 with its side chain in A and B (0.4 each); GLY 2 with the H of its
# blank N in A and B; an acetate in A only, bonded to GLY C; a Na+ in A
# only; a water in C only
model_lines = [
  atom(1, " N", " ", "SER", 1, 0.0),
  atom(2, " CA", " ", "SER", 1, 1.5),
  atom(3, " CB", "A", "SER", 1, 3.0, 0.4),
  atom(4, " OG", "A", "SER", 1, 4.5, 0.4),
  atom(5, " CB", "B", "SER", 1, 3.1, 0.4),
  atom(6, " OG", "B", "SER", 1, 4.6, 0.4),
  atom(7, " N", " ", "GLY", 2, 6.0),
  atom(8, " CA", " ", "GLY", 2, 7.5),
  atom(9, " C", " ", "GLY", 2, 9.0),
  atom(10, " O", " ", "GLY", 2, 10.5),
  atom(11, " H", "A", "GLY", 2, 6.5, 0.5),
  atom(12, " H", "B", "GLY", 2, 6.6, 0.5),
  atom(13, " C1", "A", "ACT", 3, 12.0, 0.5, record="HETATM"),
  atom(14, " C2", "A", "ACT", 3, 13.5, 0.5, record="HETATM"),
  atom(15, "NA", "A", " NA", 101, 20.0, 0.5, "NA", "HETATM"),
  atom(16, " O", "C", "HOH", 201, 25.0, 0.3, record="HETATM")]
model_bonds = [
  ((1, "N", ""), (1, "CA", "")), ((1, "CA", ""), (1, "CB", "A")),
  ((1, "CB", "A"), (1, "OG", "A")), ((1, "CA", ""), (1, "CB", "B")),
  ((1, "CB", "B"), (1, "OG", "B")), ((2, "N", ""), (2, "CA", "")),
  ((2, "CA", ""), (2, "C", "")), ((2, "C", ""), (2, "O", "")),
  ((2, "N", ""), (2, "H", "A")), ((2, "N", ""), (2, "H", "B")),
  ((2, "C", ""), (3, "C1", "A")), ((3, "C1", "A"), (3, "C2", "A"))]
blank = [(1, "N", ""), (1, "CA", ""), (2, "N", ""), (2, "CA", ""),
         (2, "C", ""), (2, "O", "")]
acetate = [(3, "C1", "A"), (3, "C2", "A")]
ser_a = [(1, "CB", "A"), (1, "OG", "A")]
ser_b = [(1, "CB", "B"), (1, "OG", "B")]
model_expected = {
  "A": sorted(blank + ser_a + [(2, "H", "A")] + acetate +
              [(101, "NA", "A")]),
  "B": sorted(blank + ser_b + [(2, "H", "B")] + acetate),
  "C": sorted(blank + ser_a + [(2, "H", "A")] + acetate +
              [(201, "O", "C")])}

def test_without_altlocs():
  """A model without altlocs has no conformers; an altloc asked for that
  it lacks raises AssertionError."""
  h = hierarchy(model_lines[:2])
  result = conformers.conformer_selections(h, {})
  assert result == [], result
  try:
    conformers.conformer_selections(h, {}, altlocs=["A"])
  except AssertionError as e:
    assert "no altloc 'A'" in str(e), str(e)
  else:
    raise AssertionError("no AssertionError")

def test_conformers():
  """Conformer X holds the blank atoms and those of X. A residue with
  atoms of other altlocs only joins X with the first of them in
  alphabetical order when it has blank atoms (SER 1 in C) or a bond to
  an atom in X (the acetate, through the C of GLY 2, in B and C); the Na+
  and the water, unbonded, stay in their own. The H copies of the blank N
  of GLY 2 are one site: C takes the copy of A. Atom groups whose altloc
  is a space are blank too."""
  h = hierarchy(model_lines)
  bonded = bond_table(h, model_bonds)
  found = selections(h, bonded)
  assert found == model_expected, found
  for ag in h.atom_groups():
    if ag.altloc == "":
      ag.altloc = " "
  assert " " in h.altloc_indices(), list(h.altloc_indices().keys())
  found = selections(h, bonded)
  assert found == model_expected, found

def test_conformer_altlocs():
  """An altloc that holds only the H or D of H/D exchange pairs
  (hierarchy.exchangeable_hd_selections()) is no conformer: an H in A and a
  D in B on the N of a GLY are one conformer, A, which holds the H; beside a
  SER in A and B, an H in C and a D in D on the N of a GLY give no
  conformers C and D, and A and B hold the H of C; that GLY selected alone
  has one conformer, C. A His with HD1 in A and HE2 in B (H only, no pair)
  has two conformers, and so has a ligand with an HX in A on its SE and a DX
  in B on its N, two atoms bonded to one C1: A holds the HX and B the DX,
  and without the bond of N to C1 both hold both; an H in A and a D in B
  stay a pair where altloc_completion.h_parent gives no atom for one or
  both, and so do an H in C and a D in D on the OG in A and in B of a SER,
  one atom."""
  gly = [atom(1, " N", " ", "GLY", 1, 0.0), atom(2, " CA", " ", "GLY", 1, 1.5),
         atom(3, " H", "A", "GLY", 1, -1.0, 0.4),
         atom(4, " D", "B", "GLY", 1, -1.0, 0.6, element="D")]
  bonds = [((1, "N", ""), (1, "CA", "")), ((1, "N", ""), (1, "H", "A")),
           ((1, "N", ""), (1, "D", "B"))]
  h = hierarchy(gly)
  assert conformers.conformer_altlocs(h) == ["A"]
  got = selections(h, bond_table(h, bonds))
  assert got == {"A": [(1, "CA", ""), (1, "H", "A"), (1, "N", "")]}, got
  h = hierarchy([atom(1, " N", " ", "SER", 1, 0.0),
                 atom(2, " CA", " ", "SER", 1, 1.5),
                 atom(3, " CB", "A", "SER", 1, 3.0, 0.5),
                 atom(4, " CB", "B", "SER", 1, 3.1, 0.5),
                 atom(5, " N", " ", "GLY", 2, 6.0),
                 atom(6, " CA", " ", "GLY", 2, 7.5),
                 atom(7, " H", "C", "GLY", 2, 5.0, 0.4),
                 atom(8, " D", "D", "GLY", 2, 5.0, 0.6, element="D")])
  assert conformers.conformer_altlocs(h) == ["A", "B"]
  got = selections(h, bond_table(h, [
    ((1, "N", ""), (1, "CA", "")), ((1, "CA", ""), (1, "CB", "A")),
    ((1, "CA", ""), (1, "CB", "B")), ((2, "N", ""), (2, "CA", "")),
    ((2, "N", ""), (2, "H", "C")), ((2, "N", ""), (2, "D", "D"))]))
  assert sorted(got) == ["A", "B"], got
  for a in "AB":
    assert [n for n in got[a] if n[0] == 2 and n[2]] == [(2, "H", "C")], got
  # the GLY alone, selected: i_seqs are those of h, not positions
  from scitbx.array_family import flex
  gly_only = h.select(flex.size_t([4, 5, 6, 7]))
  assert conformers.conformer_altlocs(gly_only) == ["C"]
  assert list(gly_only.atoms().extract_i_seq()) == [4, 5, 6, 7]
  h = hierarchy([atom(1, " ND1", " ", "HIS", 24, 0.0),
                 atom(2, " NE2", " ", "HIS", 24, 2.2),
                 atom(3, " HD1", "A", "HIS", 24, -1.0, 0.5),
                 atom(4, " HE2", "B", "HIS", 24, 3.2, 0.5)])
  assert conformers.conformer_altlocs(h) == ["A", "B"]
  # an HX in A on SE and a DX in B on N, both bonded to C1: no pair, and
  # each conformer holds its own
  h = hierarchy([atom(1, "SE", " ", "LIG", 1, 0.0, 1.0, "SE", "HETATM"),
                 atom(2, " C1", " ", "LIG", 1, 2.5, record="HETATM"),
                 atom(3, " N", " ", "LIG", 1, 5.0, record="HETATM"),
                 atom(4, " HX", "A", "LIG", 1, -1.4, 0.5, record="HETATM"),
                 atom(5, " DX", "B", "LIG", 1, 6.0, 0.5, "D", "HETATM")])
  assert conformers.conformer_altlocs(h) == ["A", "B"]
  got = selections(h, bond_table(h, [
    ((1, "SE", ""), (1, "C1", "")), ((1, "C1", ""), (1, "N", "")),
    ((1, "SE", ""), (1, "HX", "A")), ((1, "N", ""), (1, "DX", "B"))]))
  shared = [(1, "C1", "")]
  assert got == {
    "A": shared + [(1, "HX", "A"), (1, "N", ""), (1, "SE", "")],
    "B": shared + [(1, "DX", "B"), (1, "N", ""), (1, "SE", "")]}, got
  # without the bond of N to C1 the two sites are no alternatives: A and B
  # are two conformers still, and hold the same atoms
  got = selections(h, bond_table(h, [
    ((1, "SE", ""), (1, "C1", "")),
    ((1, "SE", ""), (1, "HX", "A")), ((1, "N", ""), (1, "DX", "B"))]))
  both = shared + [(1, "DX", "B"), (1, "HX", "A"), (1, "N", ""),
                   (1, "SE", "")]
  assert got == {"A": both, "B": both}, got
  # an H in A and a D in B, one or both 3 A from the N: still a pair
  for x_h, x_d in ((-3.0, -3.0), (-1.0, -3.0), (-3.0, -1.0)):
    h = hierarchy(gly[:2] + [atom(3, " H", "A", "GLY", 1, x_h, 0.4),
                             atom(4, " D", "B", "GLY", 1, x_d, 0.6,
                                  element="D")])
    assert conformers.conformer_altlocs(h) == ["A"], (x_h, x_d)
  # an H in C on the OG in A and a D in D on the OG in B: one atom, a pair
  h = hierarchy([atom(1, " CB", " ", "SER", 1, 0.0),
                 atom(2, " OG", "A", "SER", 1, 1.4, 0.5),
                 atom(3, " OG", "B", "SER", 1, -1.4, 0.5),
                 atom(4, " HG", "C", "SER", 1, 2.35, 0.5),
                 atom(5, " DG", "D", "SER", 1, -2.35, 0.5, element="D")])
  assert conformers.conformer_altlocs(h) == ["A", "B"]

def test_linked_atoms():
  """An atom in linked_atoms joins its residue to every conformer, as if
  bonded to an atom without an altloc: the Na+ joins B and C with its
  altloc A."""
  h = hierarchy(model_lines)
  na = [a.i_seq for a in h.atoms() if a.name.strip() == "NA"][0]
  result = conformers.conformer_selections(h,
    bond_table(h, model_bonds), linked_atoms=[na])
  assert [a for a, s in result] == ["A", "B", "C"], result
  for altloc, selection in result:
    assert selection[na], altloc

def test_full_occupancy():
  """An unbonded residue whose altlocs' occupancies, each the smallest of
  its heavy atoms, add up to FULL_OCCUPANCY joins the other conformers with
  its first altloc: a Na+ at two sites (A 0.50, B 0.49) is in C with its A
  site, a water in B only at 1.00 in A and C. A water in A only at 0.6, and
  an acetate whose A atoms are at 0.5 and 0.4 and B atoms at 0.5, stay in
  their own. The sum is rounded to two decimals: a Na+ at A 0.06, B 0.57 and
  C 0.36 is in D. An acetate in A at 0.5, listed in two places, stays out of
  B: its A counts once; one in A at 0.55 and 0.50 in its two places, in
  either order, and in B at 0.45 stays out of C: A counts at 0.50. A
  glycerol in A and B at 0.5 each is in C also where a water of its number
  in B at 0.3 shares its residue group. Only an atom of C on its site, not a
  water of C 2.1 A from it, keeps a Na+ at full occupancy out of C."""
  h = hierarchy([atom(1, " N", " ", "SER", 1, 0.0),
                 atom(2, " CA", " ", "SER", 1, 1.5),
                 atom(3, " CB", "A", "SER", 1, 3.0, 0.33),
                 atom(4, " CB", "B", "SER", 1, 3.1, 0.33),
                 atom(5, " CB", "C", "SER", 1, 3.2, 0.34),
                 atom(6, "NA", "A", " NA", 101, 20.0, 0.5, "NA", "HETATM"),
                 atom(7, "NA", "B", " NA", 101, 22.0, 0.49, "NA", "HETATM"),
                 atom(8, " O", "A", "HOH", 201, 30.0, 0.6, record="HETATM"),
                 atom(9, " O", "B", "HOH", 202, 40.0, 1.0, record="HETATM"),
                 atom(10, " C1", "A", "ACT", 301, 50.0, 0.5, record="HETATM"),
                 atom(11, " C2", "A", "ACT", 301, 51.5, 0.4, record="HETATM"),
                 atom(12, " C1", "B", "ACT", 301, 50.1, 0.5, record="HETATM"),
                 atom(13, " C2", "B", "ACT", 301, 51.6, 0.5, record="HETATM")])
  bonded = bond_table(h, [((1, "N", ""), (1, "CA", "")),
                          ((1, "CA", ""), (1, "CB", "A")),
                          ((1, "CA", ""), (1, "CB", "B")),
                          ((1, "CA", ""), (1, "CB", "C")),
                          ((301, "C1", "A"), (301, "C2", "A")),
                          ((301, "C1", "B"), (301, "C2", "B"))])
  found = selections(h, bonded)
  acetate = [(301, "C1", "A"), (301, "C2", "A")]
  expected = {
    "A": [(101, "NA", "A"), (201, "O", "A"), (202, "O", "B")] + acetate,
    "B": [(101, "NA", "B"), (202, "O", "B"), (301, "C1", "B"),
          (301, "C2", "B")],
    "C": [(101, "NA", "A"), (202, "O", "B")]}
  for altloc in "ABC":
    got = [n for n in found[altloc] if n[0] > 100]
    assert got == expected[altloc], (altloc, got)
  h = hierarchy([atom(1, "NA", "A", " NA", 101, 20.0, 0.06, "NA", "HETATM"),
                 atom(2, "NA", "B", " NA", 101, 22.0, 0.57, "NA", "HETATM"),
                 atom(3, "NA", "C", " NA", 101, 24.0, 0.36, "NA", "HETATM"),
                 atom(4, " O", "D", "HOH", 201, 30.0, 0.5, record="HETATM")])
  got = selections(h, {})["D"]
  assert got == [(101, "NA", "A"), (201, "O", "D")], got
  h = hierarchy([atom(1, " C1", "A", "ACT", 301, 50.0, 0.5, record="HETATM"),
                 atom(2, " O", " ", "HOH", 302, 60.0, record="HETATM"),
                 atom(3, " C2", "A", "ACT", 301, 51.5, 0.5, record="HETATM"),
                 atom(4, " O", "B", "HOH", 303, 70.0, 0.5, record="HETATM")])
  assert len(residue_groups(h)) == 4, residue_groups(h)
  got = selections(h, bond_table(h, [((301, "C1", "A"), (301, "C2", "A"))]))
  assert got["B"] == [(302, "O", ""), (303, "O", "B")], got["B"]
  for first, second in ((0.55, 0.5), (0.5, 0.55)):
    h = hierarchy([
      atom(1, " C1", "A", "ACT", 301, 50.0, first, record="HETATM"),
      atom(2, " O", " ", "HOH", 302, 60.0, record="HETATM"),
      atom(3, " C2", "A", "ACT", 301, 51.5, second, record="HETATM"),
      atom(4, " C1", "B", "ACT", 301, 50.1, 0.45, record="HETATM"),
      atom(5, " C2", "B", "ACT", 301, 51.6, 0.45, record="HETATM"),
      atom(6, " O", "C", "HOH", 303, 70.0, 0.5, record="HETATM")])
    got = selections(h, bond_table(h, [((301, "C1", "A"), (301, "C2", "A")),
                                       ((301, "C1", "B"), (301, "C2", "B"))]))
    assert got["C"] == [(302, "O", ""), (303, "O", "C")], (first, got["C"])
  # a glycerol in A and B at 0.5 each and a water of its number in B at
  # 0.3, in one residue group: the water's occupancy is not the glycerol's,
  # which is in C
  h = hierarchy([atom(1, " C1", "A", "GOL", 300, 0.0, 0.5, record="HETATM"),
                 atom(2, " C1", "B", "GOL", 300, 0.3, 0.5, record="HETATM"),
                 atom(3, " O", "B", "HOH", 300, 9.0, 0.3, record="HETATM"),
                 atom(4, " O", "C", "HOH", 400, 20.0, 0.3, record="HETATM")])
  assert len(h.only_chain().residue_groups()) == 2
  got = selections(h, {})["C"]
  assert got == [(300, "C1", "A"), (400, "O", "C")], got
  h = hierarchy([atom(1, "NA", "A", " NA", 101, 20.0, 0.5, "NA", "HETATM"),
                 atom(2, "NA", "B", " NA", 101, 22.0, 0.5, "NA", "HETATM"),
                 atom(3, " O", "C", "HOH", 201, 17.9, 0.3, record="HETATM")])
  got = selections(h, {})["C"]
  assert got == [(101, "NA", "A"), (201, "O", "C")], got

def test_alternatives_at_one_place():
  """Residues of altlocs only, none in common, at one place count together:
  an acetate in A at 0.47 with one of another number in B at 0.53 at its
  place (6ZA1: SF4 A 303 and 6ML B 304), and two waters in A and B at 0.5,
  are in C with their residue of A; two acetates at 0.4 each and two Na+ at
  0.5 each 1.5 A apart are not, nor are Na+ in A, B and C in a row, 0.8 A
  apart, in D: the first and the last are not at one place, nor with the one
  in A between them, B 1.8 A from C, so B takes no Na+ of C. Where one of
  them is full alone, it is the one: a water in B at 0.99 with one in A at
  0.65 at its place (9YGW HOH 524 and 519) is in C, that of A not. A water
  of C 1.5 A from two waters in A and B at 0.5 at one place keeps them out
  of C, as it keeps out a residue whose own altlocs do not add up (44PS,
  8I1A). Two waters at one place both in A, at 0.5 each, are no alternatives
  and stay out of B; nor are a water in A in one MODEL and one in B at its
  place in another; nor a SER with its side chain in B, which has atoms
  without an altloc, and a water in A on its OG: C takes the SER's side
  chain, not the water; nor two waters in A and B whose O are 1.9 A apart
  and whose H are at one place."""
  h = hierarchy([atom(1, " CB", "A", "SER", 1, 3.0, 0.33),
                 atom(2, " CB", "B", "SER", 1, 3.1, 0.33),
                 atom(3, " CB", "C", "SER", 1, 3.2, 0.34),
                 atom(4, " C1", "A", "ACT", 401, 80.0, 0.47, record="HETATM"),
                 atom(5, " C2", "A", "ACT", 401, 81.5, 0.47, record="HETATM"),
                 atom(6, " C1", "B", "ACT", 402, 80.3, 0.53, record="HETATM"),
                 atom(7, " C2", "B", "ACT", 402, 81.8, 0.53, record="HETATM"),
                 atom(8, " C1", "A", "ACT", 403, 90.0, 0.4, record="HETATM"),
                 atom(9, " C1", "B", "ACT", 404, 90.3, 0.4, record="HETATM"),
                 atom(10, "NA", "A", " NA", 501, 100.0, 0.5, "NA", "HETATM"),
                 atom(11, "NA", "B", " NA", 502, 101.5, 0.5, "NA", "HETATM"),
                 atom(12, " O", "A", "HOH", 601, 110.0, 0.5, record="HETATM"),
                 atom(13, " O", "B", "HOH", 602, 110.4, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, [((401, "C1", "A"), (401, "C2", "A")),
                                       ((402, "C1", "B"), (402, "C2", "B"))]))
  expected = {
    "A": [(401, "C1", "A"), (401, "C2", "A"), (403, "C1", "A"),
          (501, "NA", "A"), (601, "O", "A")],
    "B": [(402, "C1", "B"), (402, "C2", "B"), (404, "C1", "B"),
          (502, "NA", "B"), (602, "O", "B")],
    "C": [(401, "C1", "A"), (401, "C2", "A"), (601, "O", "A")]}
  for altloc in "ABC":
    got = [n for n in found[altloc] if n[0] > 100]
    assert got == expected[altloc], (altloc, got)
  h = hierarchy([atom(1, " CB", "A", "SER", 1, 3.0, 0.25),
                 atom(2, " CB", "B", "SER", 1, 3.1, 0.25),
                 atom(3, " CB", "C", "SER", 1, 3.2, 0.25),
                 atom(4, " CB", "D", "SER", 1, 3.3, 0.25),
                 atom(5, "NA", "A", " NA", 701, 120.0, 0.4, "NA", "HETATM"),
                 atom(6, "NA", "B", " NA", 702, 120.8, 0.3, "NA", "HETATM"),
                 atom(7, "NA", "C", " NA", 703, 121.6, 0.3, "NA", "HETATM")])
  found = selections(h, {})
  for altloc, number in (("A", 701), ("B", 702), ("C", 703), ("D", None)):
    got = [n for n in found[altloc] if n[0] > 100]
    expected = [(number, "NA", altloc)] if number else []
    assert got == expected, (altloc, got)
  h = hierarchy([atom(1, " CB", "A", "SER", 1, 3.0, 0.25),
                 atom(2, " CB", "B", "SER", 1, 3.1, 0.25),
                 atom(3, " CB", "C", "SER", 1, 3.2, 0.25),
                 atom(4, " CB", "D", "SER", 1, 3.3, 0.25),
                 atom(5, "NA", "A", " NA", 701, 120.9, 0.5, "NA", "HETATM"),
                 atom(6, "NA", "B", " NA", 702, 120.0, 0.5, "NA", "HETATM"),
                 atom(7, "NA", "C", " NA", 703, 121.8, 0.5, "NA", "HETATM")])
  got = [n for n in selections(h, {})["B"] if n[0] > 100]
  assert got == [(702, "NA", "B")], got
  h = hierarchy([atom(1, " CB", "A", "SER", 1, 3.0, 0.33),
                 atom(2, " CB", "B", "SER", 1, 3.1, 0.33),
                 atom(3, " CB", "C", "SER", 1, 3.2, 0.34),
                 atom(4, " O", "A", "HOH", 519, 130.0, 0.65, record="HETATM"),
                 atom(5, " O", "B", "HOH", 524, 130.7, 0.99, record="HETATM")])
  got = [n for n in selections(h, {})["C"] if n[0] > 100]
  assert got == [(524, "O", "B")], got
  h = hierarchy([atom(1, " CB", "A", "SER", 1, 3.0, 0.33),
                 atom(2, " CB", "B", "SER", 1, 3.1, 0.33),
                 atom(3, " CB", "C", "SER", 1, 3.2, 0.34),
                 atom(4, " O", "A", "HOH", 601, 140.0, 0.5, record="HETATM"),
                 atom(5, " O", "B", "HOH", 602, 140.4, 0.5, record="HETATM"),
                 atom(6, " O", "C", "HOH", 603, 141.9, 0.3, record="HETATM")])
  got = [n for n in selections(h, {})["C"] if n[0] > 100]
  assert got == [(603, "O", "C")], got
  h = hierarchy([atom(1, " CB", "A", "SER", 1, 3.0, 0.5),
                 atom(2, " CB", "B", "SER", 1, 3.1, 0.5),
                 atom(3, " O", "A", "HOH", 801, 150.0, 0.5, record="HETATM"),
                 atom(4, " O", "A", "HOH", 802, 150.3, 0.5, record="HETATM")])
  got = [n for n in selections(h, {})["B"] if n[0] > 100]
  assert got == [], got
  lines = []
  for k, (altloc, number) in enumerate((("A", 901), ("B", 902))):
    lines.append("MODEL     %4d" % (k + 1))
    lines.append(atom(1, " CB", "A", "SER", 1, 3.0, 0.33))
    lines.append(atom(2, " CB", "B", "SER", 1, 3.1, 0.33))
    lines.append(atom(3, " CB", "C", "SER", 1, 3.2, 0.34))
    lines.append(atom(4, " O", altloc, "HOH", number, 160.0, 0.5,
                      record="HETATM"))
    lines.append("ENDMDL")
  h = hierarchy(lines)
  assert len(h.models()) == 2
  found = selections(h, {})
  for altloc, expected in (("A", [(901, "O", "A")]), ("B", [(902, "O", "B")]),
                           ("C", [])):
    got = [n for n in found[altloc] if n[0] > 100]
    assert got == expected, (altloc, got)
  h = hierarchy([atom(1, " CB", "A", "SER", 1, 3.0, 0.33),
                 atom(2, " CB", "B", "SER", 1, 3.1, 0.33),
                 atom(3, " CB", "C", "SER", 1, 3.2, 0.34),
                 atom(4, " N", " ", "SER", 2, 10.0),
                 atom(5, " CA", " ", "SER", 2, 11.5),
                 atom(6, " CB", "B", "SER", 2, 13.0, 0.5),
                 atom(7, " OG", "B", "SER", 2, 14.4, 0.5),
                 atom(8, " O", "A", "HOH", 703, 14.9, 0.5, record="HETATM"),
                 atom(9, " O", "A", "HOH", 704, 200.0, 0.5, record="HETATM"),
                 atom(10, " H1", "A", "HOH", 704, 200.96, 0.5,
                      record="HETATM"),
                 atom(11, " O", "B", "HOH", 705, 201.9, 0.5, record="HETATM"),
                 atom(12, " H1", "B", "HOH", 705, 200.94, 0.5,
                      record="HETATM")])
  bonded = bond_table(h, [((2, "N", ""), (2, "CA", "")),
                          ((2, "CA", ""), (2, "CB", "B")),
                          ((2, "CB", "B"), (2, "OG", "B")),
                          ((704, "O", "A"), (704, "H1", "A")),
                          ((705, "O", "B"), (705, "H1", "B"))])
  got = [n for n in selections(h, bonded)["C"] if n[0] > 1]
  assert got == [(2, "CA", ""), (2, "CB", "B"), (2, "N", ""),
                 (2, "OG", "B")], got

def test_atoms_shared_by_completion():
  """An atom without an altloc counts for rule 2(c) where its occupancy
  covers the residue's altlocs together: an acetate in A and B at 0.4, whose
  OXT in A only altloc completion shares, stays out of C after completion,
  as does an HXT in C on that OXT, bonded to it or not, and the H1 in C of
  an acetate all in A and B at 0.4; one whose C without an altloc is at
  0.78, its O in A and B at 0.4, is in C."""
  from libtbx.utils import null_out
  ser = [atom(1, " N", " ", "SER", 1, 0.0), atom(2, " CA", " ", "SER", 1, 1.5),
         atom(3, " CB", "A", "SER", 1, 3.0, 0.4),
         atom(4, " CB", "B", "SER", 1, 3.1, 0.4),
         atom(5, " CB", "C", "SER", 1, 3.2, 0.2)]
  h = hierarchy(ser + [
    atom(6, " C", "A", "ACT", 2, 20.0, 0.4, record="HETATM"),
    atom(7, " O", "A", "ACT", 2, 21.2, 0.4, record="HETATM"),
    atom(8, " OXT", "A", "ACT", 2, 18.8, 0.4, record="HETATM"),
    atom(9, " C", "B", "ACT", 2, 20.1, 0.4, record="HETATM"),
    atom(10, " O", "B", "ACT", 2, 21.3, 0.4, record="HETATM")])
  assert h.complete_altlocs(log=null_out()).changed
  assert [a.parent().altloc for a in h.atoms() if a.name == " OXT"] == [""]
  pairs = [((2, "C", "A"), (2, "O", "A")), ((2, "C", "A"), (2, "OXT", "")),
           ((2, "C", "B"), (2, "O", "B")), ((2, "C", "B"), (2, "OXT", ""))]
  got = [n for n in selections(h, bond_table(h, pairs))["C"] if n[0] == 2]
  assert got == [], got
  h = hierarchy(ser + [
    atom(6, " OXT", " ", "ACT", 2, 18.8, 0.4, record="HETATM"),
    atom(7, " C", "A", "ACT", 2, 20.0, 0.4, record="HETATM"),
    atom(8, " O", "A", "ACT", 2, 21.2, 0.4, record="HETATM"),
    atom(9, " C", "B", "ACT", 2, 20.1, 0.4, record="HETATM"),
    atom(10, " O", "B", "ACT", 2, 21.3, 0.4, record="HETATM"),
    atom(11, " HXT", "C", "ACT", 2, 17.8, 0.2, record="HETATM")])
  for bonds in (pairs + [((2, "OXT", ""), (2, "HXT", "C"))], pairs):
    got = selections(h, bond_table(h, bonds))
    assert [n for n in got["C"] if n[0] == 2] == [], got["C"]
    assert [n for n in got["A"] if n[0] == 2] == [
      (2, "C", "A"), (2, "O", "A"), (2, "OXT", "")], got["A"]
  h = hierarchy(ser + [
    atom(6, " C", "A", "ACT", 2, 20.0, 0.4, record="HETATM"),
    atom(7, " O", "A", "ACT", 2, 21.2, 0.4, record="HETATM"),
    atom(8, " C", "B", "ACT", 2, 20.1, 0.4, record="HETATM"),
    atom(9, " O", "B", "ACT", 2, 21.3, 0.4, record="HETATM"),
    atom(10, " H1", "C", "ACT", 2, 19.0, 0.2, record="HETATM")])
  heavy = [((2, "C", "A"), (2, "O", "A")), ((2, "C", "B"), (2, "O", "B"))]
  for bonds in (heavy + [((2, "C", "A"), (2, "H1", "C"))], heavy):
    got = selections(h, bond_table(h, bonds))
    assert [n for n in got["C"] if n[0] == 2] == [], got["C"]
  h = hierarchy(ser + [
    atom(6, " C", " ", "ACT", 2, 20.0, 0.78, record="HETATM"),
    atom(7, " O", "A", "ACT", 2, 21.2, 0.4, record="HETATM"),
    atom(8, " O", "B", "ACT", 2, 21.3, 0.4, record="HETATM")])
  got = [n for n in selections(h, bond_table(h, [((2, "C", ""), (2, "O", "A")),
    ((2, "C", ""), (2, "O", "B"))]))["C"] if n[0] == 2]
  assert got == [(2, "C", ""), (2, "O", "A")], got

# H on blank N: GLY 2 with an H in A and a D in B (one site), ALA 3 with
# an H in A only, GLN 4 with its CB in A and its H in A and B; a water in C
h_site_lines = [
  atom(1, " N", " ", "GLY", 2, 6.0),
  atom(2, " CA", " ", "GLY", 2, 7.5),
  atom(3, " H", "A", "GLY", 2, 5.5, 0.5),
  atom(4, " D", "B", "GLY", 2, 5.6, 0.5, element="D"),
  atom(5, " N", " ", "ALA", 3, 30.0),
  atom(6, " CA", " ", "ALA", 3, 31.5),
  atom(7, " H", "A", "ALA", 3, 29.5, 0.5),
  atom(8, " N", " ", "GLN", 4, 40.0),
  atom(9, " CA", " ", "GLN", 4, 41.5),
  atom(10, " CB", "A", "GLN", 4, 43.0, 0.5),
  atom(11, " H", "A", "GLN", 4, 39.5, 0.5),
  atom(12, " H", "B", "GLN", 4, 39.6, 0.5),
  atom(13, " O", "C", "HOH", 9, 60.0, 0.3, record="HETATM")]
h_site_heavy_bonds = [
  ((2, "N", ""), (2, "CA", "")), ((3, "N", ""), (3, "CA", "")),
  ((4, "N", ""), (4, "CA", "")), ((4, "CA", ""), (4, "CB", "A"))]
h_site_h_bonds = [
  ((2, "N", ""), (2, "H", "A")), ((2, "N", ""), (2, "D", "B")),
  ((3, "N", ""), (3, "H", "A")), ((4, "N", ""), (4, "H", "A")),
  ((4, "N", ""), (4, "H", "B"))]

def test_h_sites():
  """An H or D with an altloc on a heavy atom without one is a copy of a
  site (that atom and its name, a D as an H): the H of GLY 2 in A and its
  D in B are one site, which C takes from A; the H of ALA 3, only in A,
  is in B and C too, which hold no H of ALA 3. GLN 4, its CB in A, joins
  B with A but keeps its own H of B, not the H of A, also where that H
  of B is a D. The same with the H unbonded, each at bonding distance
  of its N (altloc_completion.h_parent). ASP 2, all in A, joins B, a
  conformer through its water, through the bond of its N to the C before
  it; in B its D of B replaces its H of A, as the two have one name. An H
  without an altloc and a D of its name in B on one N (5AI2 MET 0) are no
  site: A and C hold the H only, and B, holding only that D of an H/D
  pair, is no conformer."""
  h = hierarchy(h_site_lines)
  expected = {
    "A": [(2, "H", "A"), (3, "H", "A"), (4, "CB", "A"), (4, "H", "A")],
    "B": [(2, "D", "B"), (3, "H", "A"), (4, "CB", "A"), (4, "H", "B")],
    "C": [(2, "H", "A"), (3, "H", "A"), (4, "CB", "A"), (4, "H", "A"),
          (9, "O", "C")]}
  for pairs in (h_site_heavy_bonds + h_site_h_bonds, h_site_heavy_bonds):
    found = selections(h, bond_table(h, pairs))
    for altloc in "ABC":
      got = [n for n in found[altloc] if n[2] or n[1] == "O"]
      assert got == sorted(expected[altloc]), (len(pairs), altloc, got)
  h = hierarchy(h_site_lines[:11] + h_site_lines[12:] +
                [atom(12, " D", "B", "GLN", 4, 39.6, 0.5, element="D")])
  pairs = [p for p in h_site_heavy_bonds + h_site_h_bonds
           if p[1] != (4, "H", "B")] + [((4, "N", ""), (4, "D", "B"))]
  got = [n for n in selections(h, bond_table(h, pairs))["B"] if n[0] == 4]
  assert got == [(4, "CA", ""), (4, "CB", "A"), (4, "D", "B"), (4, "N", "")], \
    got
  h = hierarchy([
    atom(1, " C", " ", "ILE", 1, 0.0),
    atom(2, " N", "A", "ASP", 2, 1.33),
    atom(3, " CA", "A", "ASP", 2, 2.8),
    atom(4, " H", "A", "ASP", 2, 0.33, 0.0),
    atom(5, " D", "B", "ASP", 2, 0.33, element="D"),
    atom(6, " O", "B", "HOH", 9, 30.0, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "C", ""), (2, "N", "A")), ((2, "N", "A"), (2, "CA", "A")),
    ((2, "N", "A"), (2, "H", "A"))]))
  assert found == {
    "A": [(1, "C", ""), (2, "CA", "A"), (2, "H", "A"), (2, "N", "A")],
    "B": [(1, "C", ""), (2, "CA", "A"), (2, "D", "B"), (2, "N", "A"),
          (9, "O", "B")]}, found
  h = hierarchy([
    atom(1, " N", " ", "MET", 1, 0.0),
    atom(2, " CA", " ", "MET", 1, 1.5),
    atom(3, " H3", " ", "MET", 1, -1.0, 0.29),
    atom(4, " D3", "B", "MET", 1, -1.0, 0.71, element="D"),
    atom(5, " O", "A", "HOH", 9, 30.0, 0.5, record="HETATM"),
    atom(6, " O", "C", "HOH", 10, 35.0, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "N", ""), (1, "CA", "")), ((1, "N", ""), (1, "H3", "")),
    ((1, "N", ""), (1, "D3", "B"))]))
  got = kept(found, found, lambda n: n[0] == 1)
  met = [(1, "CA", ""), (1, "H3", ""), (1, "N", "")]
  assert got == {"A": met, "C": met}, got

def test_h_sites_of_a_residue():
  """The sites of a residue whose atoms have no heavy atom with an altloc
  bonded: the three H of a blank NZ in A, with their D in B, are three
  sites, all of which C takes from A. A His with HD1 in A and HE2 in B and C
  keeps those, A without HE2 (no altloc has both, and ND1 and NE2 are
  bonded to one atom: alternatives), also at occupancies that add up to
  one within the tolerance; with HE2 in
  B only, C, holding no H of the His, takes the H of A, and with HD1 in B
  and HE2 in A, the HE2 of A. An Asn with the H of its N in A (0.34) and
  HD21 A, DD21 B and DD22 B (0.66) on ND2 (6NAF ASN 50): A takes DD22 B
  and B the H of A, as N and ND2 are bonded to no common atom (no
  alternatives). One H on ND2 written as HD22 in A and DD21 in B at one
  place (3X2P ASN 174): the two sites, on one atom, are alternatives, and
  each conformer holds its own only, also for H without bonds (a water's
  H1 in A and D2 in B at one place). With H/D exchange labels (5T8H LYS
  20: D in A, H in B, DG3 without an altloc and HG3 in B on one CG), A,
  holding DG2 A, takes no HG3 B, as DG3 has its name without an altloc. A
  Thr with the D of its N in B and the H of its OG1 in A and B, beside a
  water in A: A takes that D. A His with HD1 in A and B and HE2 in B
  only, at 0.3 each: A takes HE2 B (B has a copy on both sites: no
  alternatives); with HD1 in A and HE2 in B at 0.8 each: both conformers
  take both (their occupancies add up to more than one: no
  alternatives)."""
  lines = [atom(1, " NZ", " ", "LYS", 1, 0.0)]
  pairs = []
  for k, x in ((1, 1.0), (2, -1.0), (3, 0.5)):
    lines.append(atom(1 + k, f" HZ{k}", "A", "LYS", 1, x, 0.5))
    lines.append(atom(4 + k, f" DZ{k}", "B", "LYS", 1, x + 0.05, 0.5,
                      element="D"))
    pairs.append(((1, "NZ", ""), (1, f"HZ{k}", "A")))
    pairs.append(((1, "NZ", ""), (1, f"DZ{k}", "B")))
  h = hierarchy(lines + [atom(8, " O", "C", "HOH", 9, 30.0, 0.3,
                              record="HETATM")])
  got = [n for n in selections(h, bond_table(h, pairs))["C"] if n[0] == 1]
  assert got == [(1, "HZ1", "A"), (1, "HZ2", "A"), (1, "HZ3", "A"),
                 (1, "NZ", "")], got
  his = [atom(1, " ND1", " ", "HIS", 24, 0.0),
         atom(2, " NE2", " ", "HIS", 24, 2.2),
         atom(3, " HD1", "A", "HIS", 24, -1.0, 0.4),
         atom(4, " HE2", "B", "HIS", 24, 3.2, 0.3),
         atom(5, " HE2", "C", "HIS", 24, 3.25, 0.3)]
  his_bonds = [((24, "ND1", ""), (24, "HD1", "A")),
               ((24, "NE2", ""), (24, "HE2", "B")),
               ((24, "NE2", ""), (24, "HE2", "C"))]
  ring = [atom(6, " CE1", " ", "HIS", 24, 1.1)]
  ring_bonds = [((24, "ND1", ""), (24, "CE1", "")),
                ((24, "CE1", ""), (24, "NE2", ""))]
  h = hierarchy(ring + his)
  found = selections(h, bond_table(h, ring_bonds + his_bonds))
  got = kept(found, "ABC", has_altloc)
  assert got == {"A": [(24, "HD1", "A")], "B": [(24, "HE2", "B")],
                 "C": [(24, "HE2", "C")]}, got
  # HD1 A at 0.53 and HE2 B at 0.50 add up to one within the tolerance
  h = hierarchy(ring + his[:2] +
                [atom(3, " HD1", "A", "HIS", 24, -1.0, 0.53),
                 atom(4, " HE2", "B", "HIS", 24, 3.2, 0.5),
                 atom(5, " O", "C", "HOH", 9, 30.0, 0.3, record="HETATM")])
  found = selections(h, bond_table(h, ring_bonds + his_bonds[:2]))
  got = kept(found, "ABC", lambda n: n[0] == 24 and n[2])
  assert got == {"A": [(24, "HD1", "A")], "B": [(24, "HE2", "B")],
                 "C": [(24, "HD1", "A")]}, got
  h = hierarchy(ring + his[:4] + [atom(5, " O", "C", "HOH", 9, 30.0, 0.3,
                                       record="HETATM")])
  found = selections(h, bond_table(h, ring_bonds + his_bonds[:2]))
  got = [n for n in found["C"] if n[0] == 24 and n[2]]
  assert got == [(24, "HD1", "A")], got
  h = hierarchy(ring + his[:2] +
                [atom(3, " HD1", "B", "HIS", 24, -1.0, 0.4),
                 atom(4, " HE2", "A", "HIS", 24, 3.2, 0.3),
                 atom(5, " O", "C", "HOH", 9, 30.0, 0.3, record="HETATM")])
  found = selections(h, bond_table(h, ring_bonds + [
    ((24, "ND1", ""), (24, "HD1", "B")), ((24, "NE2", ""), (24, "HE2", "A"))]))
  got = [n for n in found["C"] if n[0] == 24 and n[2]]
  assert got == [(24, "HE2", "A")], got
  # 6NAF ASN 50: the H of N in A and DD22 B on ND2 add up to one
  h = hierarchy([atom(1, " N", " ", "ASN", 50, 0.0),
                 atom(2, " CA", " ", "ASN", 50, 1.5),
                 atom(3, " CB", " ", "ASN", 50, 3.0),
                 atom(4, " CG", " ", "ASN", 50, 4.5),
                 atom(5, " ND2", " ", "ASN", 50, 6.0),
                 atom(6, " H", "A", "ASN", 50, -1.0, 0.34),
                 atom(7, "HD21", "A", "ASN", 50, 7.0, 0.28),
                 atom(8, "DD21", "B", "ASN", 50, 7.05, 0.72, element="D"),
                 atom(9, "DD22", "B", "ASN", 50, 6.5, 0.66, element="D")])
  found = selections(h, bond_table(h, [
    ((50, "N", ""), (50, "CA", "")), ((50, "CA", ""), (50, "CB", "")),
    ((50, "CB", ""), (50, "CG", "")), ((50, "CG", ""), (50, "ND2", "")),
    ((50, "N", ""), (50, "H", "A")), ((50, "ND2", ""), (50, "HD21", "A")),
    ((50, "ND2", ""), (50, "DD21", "B")),
    ((50, "ND2", ""), (50, "DD22", "B"))]))
  got = kept(found, "AB", has_altloc)
  assert got == {"A": [(50, "DD22", "B"), (50, "H", "A"), (50, "HD21", "A")],
                 "B": [(50, "DD21", "B"), (50, "DD22", "B"), (50, "H", "A")]}, \
    got
  # 3X2P ASN 174: one H on ND2 as HD22 in A and DD21 in B, at one place
  h = hierarchy([atom(1, " CG", " ", "ASN", 174, 0.0),
                 atom(2, " ND2", " ", "ASN", 174, 1.3),
                 atom(3, "HD22", "A", "ASN", 174, 2.3, 0.39),
                 atom(4, "DD21", "B", "ASN", 174, 2.35, 0.61, element="D")])
  found = selections(h, bond_table(h, [
    ((174, "CG", ""), (174, "ND2", "")), ((174, "ND2", ""), (174, "HD22", "A")),
    ((174, "ND2", ""), (174, "DD21", "B"))]))
  got = kept(found, "AB", has_altloc)
  assert got == {"A": [(174, "HD22", "A")], "B": [(174, "DD21", "B")]}, got
  # the same without bonds: h_parent gives both the O of a water
  h = hierarchy([atom(1, " O", " ", "HOH", 5, 0.0, record="HETATM"),
                 atom(2, " H1", "A", "HOH", 5, 0.96, 0.5, record="HETATM"),
                 atom(3, " D2", "B", "HOH", 5, 0.96, 0.5, element="D",
                      record="HETATM")])
  found = selections(h, {})
  assert found == {"A": [(5, "H1", "A"), (5, "O", "")],
                   "B": [(5, "D2", "B"), (5, "O", "")]}, found
  # H/D exchange labels (5T8H LYS 20): D in A and H in B, each site at its
  # own occupancies, DG3 without an altloc beside HG3 B on one CG
  h = hierarchy([atom(1, " CB", " ", "LYS", 20, 0.0),
                 atom(2, " CG", " ", "LYS", 20, 1.5),
                 atom(3, " DB2", "A", "LYS", 20, -1.0, 0.14, element="D"),
                 atom(4, " HB2", "B", "LYS", 20, -1.1, 0.07),
                 atom(5, " DG2", "A", "LYS", 20, 2.5, 0.44, element="D"),
                 atom(6, " DG3", " ", "LYS", 20, 2.0, element="D"),
                 atom(7, " HG3", "B", "LYS", 20, 2.1, 0.56)])
  found = selections(h, bond_table(h, [((20, "CB", ""), (20, "CG", "")),
    ((20, "CB", ""), (20, "DB2", "A")), ((20, "CB", ""), (20, "HB2", "B")),
    ((20, "CG", ""), (20, "DG2", "A")), ((20, "CG", ""), (20, "DG3", "")),
    ((20, "CG", ""), (20, "HG3", "B"))]))
  got = [n for n in found["A"] if n[1].startswith(("H", "D"))]
  assert got == [(20, "DB2", "A"), (20, "DG2", "A"), (20, "DG3", "")], got
  h = hierarchy([atom(1, " N", " ", "THR", 33, 0.0),
                 atom(2, " CA", " ", "THR", 33, 1.5),
                 atom(3, " CB", " ", "THR", 33, 3.0),
                 atom(4, " OG1", " ", "THR", 33, 4.4),
                 atom(5, " D", "B", "THR", 33, -1.0, 1.0, element="D"),
                 atom(6, " HG1", "A", "THR", 33, 5.4, 0.01),
                 atom(7, " DG1", "B", "THR", 33, 5.4, 0.99, element="D"),
                 atom(8, " O", "A", "HOH", 9, 30.0, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((33, "N", ""), (33, "CA", "")), ((33, "CA", ""), (33, "CB", "")),
    ((33, "CB", ""), (33, "OG1", "")), ((33, "N", ""), (33, "D", "B")),
    ((33, "OG1", ""), (33, "HG1", "A")), ((33, "OG1", ""), (33, "DG1", "B"))]))
  got = kept(found, "AB", has_altloc)
  assert got == {"A": [(9, "O", "A"), (33, "D", "B"), (33, "HG1", "A")],
                 "B": [(33, "D", "B"), (33, "DG1", "B")]}, got
  # His sites bonded to CE1: B holds copies on both (0.3 each), or the two
  # add up to more than one (0.8 each): no alternatives
  for lines, bonds, expected in (
      ([atom(3, " HD1", "A", "HIS", 24, -1.0, 0.3),
        atom(4, " HD1", "B", "HIS", 24, -1.05, 0.3),
        atom(5, " HE2", "B", "HIS", 24, 3.2, 0.3)],
       [((24, "ND1", ""), (24, "HD1", "A")),
        ((24, "ND1", ""), (24, "HD1", "B")),
        ((24, "NE2", ""), (24, "HE2", "B"))],
       {"A": [(24, "HD1", "A"), (24, "HE2", "B")],
        "B": [(24, "HD1", "B"), (24, "HE2", "B")]}),
      ([atom(3, " HD1", "A", "HIS", 24, -1.0, 0.8),
        atom(4, " HE2", "B", "HIS", 24, 3.2, 0.8)],
       [((24, "ND1", ""), (24, "HD1", "A")),
        ((24, "NE2", ""), (24, "HE2", "B"))],
       {"A": [(24, "HD1", "A"), (24, "HE2", "B")],
        "B": [(24, "HD1", "A"), (24, "HE2", "B")]})):
    h = hierarchy(ring + his[:2] + lines)
    found = selections(h, bond_table(h, ring_bonds + bonds))
    got = kept(found, "AB", has_altloc)
    assert got == expected, got

# residue 22: a blank N, PRO CA in A, SER CA in B and C, the H of the N in
# B and C; CYS 41 with its SG in A, B and C, SG A bonded to the SG of CYS
# 57, whose HG is in B and C; a water in D
h_beside_lines = [
  atom(1, " N", " ", "PRO", 22, 0.0),
  atom(2, " CA", "A", "PRO", 22, 1.5, 0.4),
  atom(3, " CA", "B", "SER", 22, 1.6, 0.3),
  atom(4, " H", "B", "SER", 22, -0.5, 0.3),
  atom(5, " CA", "C", "SER", 22, 1.7, 0.3),
  atom(6, " H", "C", "SER", 22, -0.6, 0.3),
  atom(7, " CB", " ", "CYS", 41, 10.0),
  atom(8, " SG", "A", "CYS", 41, 11.8, 0.4),
  atom(9, " SG", "B", "CYS", 41, 11.9, 0.3),
  atom(10, " SG", "C", "CYS", 41, 12.0, 0.3),
  atom(11, " CB", " ", "CYS", 57, 15.4),
  atom(12, " SG", " ", "CYS", 57, 13.8),
  atom(13, " HG", "B", "CYS", 57, 13.0, 0.6),
  atom(14, " HG", "C", "CYS", 57, 13.1, 0.3),
  atom(15, " O", "D", "HOH", 9, 30.0, 0.2, record="HETATM")]
h_beside_bonds = [
  ((22, "N", ""), (22, "CA", "A")), ((22, "N", ""), (22, "CA", "B")),
  ((22, "N", ""), (22, "CA", "C")), ((22, "N", ""), (22, "H", "B")),
  ((22, "N", ""), (22, "H", "C")), ((41, "CB", ""), (41, "SG", "A")),
  ((41, "CB", ""), (41, "SG", "B")), ((41, "CB", ""), (41, "SG", "C")),
  ((41, "SG", "A"), (57, "SG", "")), ((57, "CB", ""), (57, "SG", "")),
  ((57, "SG", ""), (57, "HG", "B")), ((57, "SG", ""), (57, "HG", "C"))]

def test_h_sites_beside_altlocs():
  """A site whose atom is bonded to heavy atoms with altlocs gives no
  copy to a conformer among those altlocs, and to another conformer the
  copy of the first of them, if that altloc has one: the N of PRO 22 (A)
  has no H; the SG of CYS 57, bonded to SG A of CYS 41, has no HG in A,
  nor in D, where CYS 41 and residue 22 join with A. A copy whose
  occupancy covers the bonded atoms of its altloc and of the conformer
  goes to the conformer: the D in B (0.90, or 0.87 within the tolerance)
  on the N of ASN 44, bonded to CA A (0.63) and CA B (0.27), is in A too,
  and the D in B at 0.75 where the C in A of the residue before, at 0.40,
  sets the share of A;
  the H in B of the N of PRO 22 (0.3) is not. Where the copies add up to
  full occupancy, the copy of the highest occupancy goes to every
  conformer: the D in B (1.00, B labelling no heavy atom) on the N of VAL
  210, bonded to CA A and CA C, is in A and C; the D in B (0.52) on the N
  of ILE 7 (5AI2), with an H in A (0.48) and bonded to C A and C C of LYS
  6, is in C; B, holding only that D of an H/D pair, is no conformer. A
  conformer takes one copy at a site, from the first case that gives one:
  C takes the H in A (0.3), not the D in B (0.7), on the N after a C in A
  only; C takes the D in B (0.6), of the highest occupancy, not also the
  H in A (0.4) that covers the shares of A and C (0.2 each); A takes the H
  in B (0.45) and not also the D in C (0.45), each covering its share."""
  h = hierarchy(h_beside_lines)
  found = selections(h, bond_table(h, h_beside_bonds))
  expected = {
    "A": [(22, "CA", "A"), (41, "SG", "A")],
    "B": [(22, "CA", "B"), (22, "H", "B"), (41, "SG", "B"),
          (57, "HG", "B")],
    "C": [(22, "CA", "C"), (22, "H", "C"), (41, "SG", "C"),
          (57, "HG", "C")],
    "D": [(9, "O", "D"), (22, "CA", "A"), (41, "SG", "A")]}
  for altloc in "ABCD":
    got = [n for n in found[altloc] if n[2]]
    assert got == sorted(expected[altloc]), (altloc, got)
  for occ in (0.9, 0.87):
    h = hierarchy([atom(1, " N", " ", "ASN", 44, 0.0),
                   atom(2, " CA", "A", "ASN", 44, 1.5, 0.63),
                   atom(3, " CA", "B", "ASN", 44, 1.6, 0.27),
                   atom(4, " D", "B", "ASN", 44, -1.0, occ, element="D")])
    found = selections(h, bond_table(h, [
      ((44, "N", ""), (44, "CA", "A")), ((44, "N", ""), (44, "CA", "B")),
      ((44, "N", ""), (44, "D", "B"))]))
    got = kept(found, "AB", has_altloc)
    assert got == {"A": [(44, "CA", "A"), (44, "D", "B")],
                   "B": [(44, "CA", "B"), (44, "D", "B")]}, (occ, got)
  # the share of an altloc is the smallest occupancy of its heavy atoms
  # bonded to the site's atom: with the C in A of the residue before and
  # the CA in A at 0.63 and 0.40, in either order, the D in B at 0.75
  # covers A (0.40) and B (0.27)
  for occ_c, occ_ca in ((0.63, 0.40), (0.40, 0.63)):
    h = hierarchy([atom(1, " C", "A", "SER", 43, -1.4, occ_c),
                   atom(2, " N", " ", "ASN", 44, 0.0),
                   atom(3, " CA", "A", "ASN", 44, 1.5, occ_ca),
                   atom(4, " CA", "B", "ASN", 44, 1.6, 0.27),
                   atom(5, " D", "B", "ASN", 44, -1.0, 0.75, element="D")])
    found = selections(h, bond_table(h, [
      ((43, "C", "A"), (44, "N", "")), ((44, "N", ""), (44, "CA", "A")),
      ((44, "N", ""), (44, "CA", "B")), ((44, "N", ""), (44, "D", "B"))]))
    got = [n for n in found["A"] if n[0] == 44 and n[2]]
    assert got == [(44, "CA", "A"), (44, "D", "B")], (occ_c, got)
  h = hierarchy([atom(1, " N", " ", "VAL", 210, 0.0),
                 atom(2, " CA", "A", "VAL", 210, 1.5, 0.79),
                 atom(3, " CA", "C", "VAL", 210, 1.6, 0.21),
                 atom(4, " D", "B", "VAL", 210, -1.0, 1.0, element="D")])
  found = selections(h, bond_table(h, [
    ((210, "N", ""), (210, "CA", "A")), ((210, "N", ""), (210, "CA", "C")),
    ((210, "N", ""), (210, "D", "B"))]))
  got = kept(found, "ABC", has_altloc)
  assert got == {"A": [(210, "CA", "A"), (210, "D", "B")],
                 "B": [(210, "CA", "A"), (210, "D", "B")],
                 "C": [(210, "CA", "C"), (210, "D", "B")]}, got
  h = hierarchy([atom(1, " CA", " ", "LYS", 6, 0.0),
                 atom(2, " C", "A", "LYS", 6, 1.5, 0.61),
                 atom(3, " C", "C", "LYS", 6, 1.55, 0.39),
                 atom(4, " N", " ", "ILE", 7, 2.9),
                 atom(5, " CA", " ", "ILE", 7, 4.4),
                 atom(6, " H", "A", "ILE", 7, 2.0, 0.48),
                 atom(7, " D", "B", "ILE", 7, 2.05, 0.52, element="D")])
  found = selections(h, bond_table(h, [
    ((6, "CA", ""), (6, "C", "A")), ((6, "CA", ""), (6, "C", "C")),
    ((6, "C", "A"), (7, "N", "")), ((6, "C", "C"), (7, "N", "")),
    ((7, "N", ""), (7, "CA", "")), ((7, "N", ""), (7, "H", "A")),
    ((7, "N", ""), (7, "D", "B"))]))
  got = kept(found, found, has_altloc)
  assert got == {"A": [(6, "C", "A"), (7, "H", "A")],
                 "C": [(6, "C", "C"), (7, "D", "B")]}, got
  h = hierarchy([atom(1, " CA", " ", "ALA", 1, -2.9),
                 atom(2, " C", "A", "ALA", 1, -1.4, 0.5),
                 atom(3, " N", " ", "GLY", 2, 0.0),
                 atom(4, " CA", " ", "GLY", 2, 1.5),
                 atom(5, " H", "A", "GLY", 2, -0.5, 0.3),
                 atom(6, " D", "B", "GLY", 2, -0.55, 0.7, element="D"),
                 atom(7, " O", "C", "HOH", 9, 20.0, 0.3, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "CA", ""), (1, "C", "A")), ((1, "C", "A"), (2, "N", "")),
    ((2, "N", ""), (2, "CA", "")), ((2, "N", ""), (2, "H", "A")),
    ((2, "N", ""), (2, "D", "B"))]))
  got = [n for n in found["C"] if n[0] == 2 and n[1] in ("H", "D")]
  assert got == [(2, "H", "A")], got
  h = hierarchy([atom(1, " N", " ", "VAL", 210, 0.0),
                 atom(2, " CA", "A", "VAL", 210, 1.5, 0.2),
                 atom(3, " CA", "C", "VAL", 210, 1.6, 0.2),
                 atom(4, " CA", "D", "VAL", 210, 1.55, 0.6),
                 atom(5, " H", "A", "VAL", 210, -1.0, 0.4),
                 atom(6, " D", "B", "VAL", 210, -1.05, 0.6, element="D")])
  found = selections(h, bond_table(h, [
    ((210, "N", ""), (210, "CA", "A")), ((210, "N", ""), (210, "CA", "C")),
    ((210, "N", ""), (210, "CA", "D")), ((210, "N", ""), (210, "H", "A")),
    ((210, "N", ""), (210, "D", "B"))]))
  got = [n for n in found["C"] if n[1] in ("H", "D")]
  assert got == [(210, "D", "B")], got
  h = hierarchy([atom(1, " N", " ", "ASN", 44, 0.0),
                 atom(2, " CA", "A", "ASN", 44, 1.5, 0.1),
                 atom(3, " CA", "B", "ASN", 44, 1.6, 0.3),
                 atom(4, " CA", "C", "ASN", 44, 1.55, 0.3),
                 atom(5, " CA", "D", "ASN", 44, 1.45, 0.3),
                 atom(6, " H", "B", "ASN", 44, -1.0, 0.45),
                 atom(7, " D", "C", "ASN", 44, -1.05, 0.45, element="D")])
  found = selections(h, bond_table(h, [
    ((44, "N", ""), (44, "CA", "A")), ((44, "N", ""), (44, "CA", "B")),
    ((44, "N", ""), (44, "CA", "C")), ((44, "N", ""), (44, "CA", "D")),
    ((44, "N", ""), (44, "H", "B")), ((44, "N", ""), (44, "D", "C"))]))
  got = [n for n in found["A"] if n[1] in ("H", "D")]
  assert got == [(44, "H", "B")], got

def test_h_neighbour_copies():
  """A conformer without a copy of a site whose atom has heavy atoms with
  an altloc bonded takes the copy of the first altloc of those it holds:
  the H of the blank N of GLY 2, after an ALA whose C is in A and B, is
  the copy of A in C, which holds C A. Where that altloc has no copy it
  takes none: the N of residue 22, PRO in B and SER in A and C, has no H
  in B."""
  h = hierarchy([atom(1, " CA", " ", "ALA", 1, 0.0),
                 atom(2, " C", "A", "ALA", 1, 1.5, 0.5),
                 atom(3, " C", "B", "ALA", 1, 1.6, 0.5),
                 atom(4, " N", " ", "GLY", 2, 3.0),
                 atom(5, " CA", " ", "GLY", 2, 4.5),
                 atom(6, " H", "A", "GLY", 2, 3.0, 0.4),
                 atom(7, " H", "B", "GLY", 2, 3.1, 0.4),
                 atom(8, " O", "C", "HOH", 9, 30.0, 0.3, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "CA", ""), (1, "C", "A")), ((1, "CA", ""), (1, "C", "B")),
    ((1, "C", "A"), (2, "N", "")), ((1, "C", "B"), (2, "N", "")),
    ((2, "N", ""), (2, "CA", "")), ((2, "N", ""), (2, "H", "A")),
    ((2, "N", ""), (2, "H", "B"))]))
  got = [n for n in found["C"] if n[1] == "H"]
  assert got == [(2, "H", "A")], got
  h = hierarchy([atom(1, " N", " ", "SER", 22, 0.0),
                 atom(2, " CA", "A", "SER", 22, 1.5, 0.3),
                 atom(3, " H", "A", "SER", 22, -0.5, 0.3),
                 atom(4, " CA", "B", "PRO", 22, 1.6, 0.4),
                 atom(5, " CA", "C", "SER", 22, 1.7, 0.3),
                 atom(6, " H", "C", "SER", 22, -0.6, 0.3)])
  assert len(h.only_chain().residue_groups()) == 2, \
    len(h.only_chain().residue_groups())
  found = selections(h, bond_table(h, [
    ((22, "N", ""), (22, "CA", "A")), ((22, "N", ""), (22, "CA", "B")),
    ((22, "N", ""), (22, "CA", "C")), ((22, "N", ""), (22, "H", "A")),
    ((22, "N", ""), (22, "H", "C"))]))
  assert found["B"] == [(22, "CA", "B"), (22, "N", "")], found["B"]

def test_h_partner_state():
  """A site with one copy is given the same way: the H in A of the blank
  N of ALA 3, after a GLY 2 modelled in A only, is in B with GLY 2. A
  conformer that holds none of those heavy atoms takes a copy of an
  altloc not among them: CYS 3 with SG B bonded to the blank SG of CYS
  40, whose HG is in A only, joins C with its free SG A, and C takes HG
  A. A metal in metal_bonded counts among those heavy atoms: A, holding
  a Zn in A bound to the blank ND1 of a His whose HD1 is in B only,
  takes no HD1."""
  h = hierarchy([atom(1, " CA", " ", "ALA", 1, 0.0),
                 atom(2, " C", " ", "ALA", 1, 1.5),
                 atom(3, " N", "A", "GLY", 2, 3.0, 0.5),
                 atom(4, " CA", "A", "GLY", 2, 4.5, 0.5),
                 atom(5, " C", "A", "GLY", 2, 6.0, 0.5),
                 atom(6, " N", " ", "ALA", 3, 7.5),
                 atom(7, " CA", " ", "ALA", 3, 9.0),
                 atom(8, " H", "A", "ALA", 3, 7.5, 0.5),
                 atom(9, " O", "B", "HOH", 9, 30.0, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "CA", ""), (1, "C", "")), ((1, "C", ""), (2, "N", "A")),
    ((2, "N", "A"), (2, "CA", "A")), ((2, "CA", "A"), (2, "C", "A")),
    ((2, "C", "A"), (3, "N", "")), ((3, "N", ""), (3, "CA", "")),
    ((3, "N", ""), (3, "H", "A"))]))
  got = [n for n in found["B"] if n[0] in (2, 3)]
  assert got == [(2, "C", "A"), (2, "CA", "A"), (2, "N", "A"),
                 (3, "CA", ""), (3, "H", "A"), (3, "N", "")], got
  h = hierarchy([atom(1, " CB", " ", "CYS", 3, 0.0),
                 atom(2, " SG", "A", "CYS", 3, 1.8, 0.5),
                 atom(3, " SG", "B", "CYS", 3, 1.9, 0.5),
                 atom(4, " SG", " ", "CYS", 40, 3.9),
                 atom(5, " CB", " ", "CYS", 40, 5.7),
                 atom(6, " HG", "A", "CYS", 40, 3.0, 0.5),
                 atom(7, " O", "C", "HOH", 9, 30.0, 0.3, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((3, "CB", ""), (3, "SG", "A")), ((3, "CB", ""), (3, "SG", "B")),
    ((3, "SG", "B"), (40, "SG", "")), ((40, "SG", ""), (40, "CB", "")),
    ((40, "SG", ""), (40, "HG", "A"))]))
  got = kept(found, "ABC", lambda n: n[1] == "HG")
  assert got == {"A": [(40, "HG", "A")], "B": [], "C": [(40, "HG", "A")]}, \
    got
  h = hierarchy([atom(1, " CG", " ", "HIS", 24, 0.0),
                 atom(2, " ND1", " ", "HIS", 24, 1.4),
                 atom(3, " HD1", "B", "HIS", 24, 2.4, 0.4),
                 atom(4, "ZN", "A", " ZN", 301, 3.5, 0.6, "ZN", "HETATM")])
  bonded = bond_table(h, [((24, "CG", ""), (24, "ND1", "")),
                          ((24, "ND1", ""), (24, "HD1", "B"))])
  metal_bonded = bond_table(h, [((24, "ND1", ""), (301, "ZN", "A"))])
  got = {}
  for a, s in conformers.conformer_selections(h, bonded,
                                              metal_bonded=metal_bonded):
    got[a] = [n for n in selected_names(h, s) if n[1] == "HD1"]
  assert got == {"A": [], "B": [(24, "HD1", "B")]}, got

def test_h_parent_distance():
  """Unbonded H copies on a blank N are a site at bonding distance of it
  (altloc_completion.h_parent: C takes the copy of A), not beyond (C
  takes neither)."""
  for x, taken in ((1.0, [(1, "H", "A")]), (1.5, [])):
    h = hierarchy([atom(1, " N", " ", "ALA", 1, 0.0),
                   atom(2, " CA", " ", "ALA", 1, -1.5),
                   atom(3, " H", "A", "ALA", 1, x, 0.5),
                   atom(4, " H", "B", "ALA", 1, x + 0.05, 0.5),
                   atom(5, " O", "C", "HOH", 9, 30.0, 0.3, record="HETATM")])
    found = selections(h, bond_table(h, [((1, "N", ""), (1, "CA", ""))]))
    got = [n for n in found["C"] if n[1] == "H"]
    assert got == taken, (x, got)

two_residue_groups = [
  atom(1, " N", " ", "PRO", 22, 0.0),
  atom(2, " CA", "A", "PRO", 22, 1.5, 0.6),
  atom(3, " CB", "A", "PRO", 22, 3.0, 0.6),
  atom(4, " CA", "B", "SER", 22, 1.6, 0.4),
  atom(5, " CB", "B", "SER", 22, 3.1, 0.4),
  atom(6, " OG", "B", "SER", 22, 4.6, 0.4)]
two_residue_groups_bonds = [
  ((22, "N", ""), (22, "CA", "A")), ((22, "CA", "A"), (22, "CB", "A")),
  ((22, "N", ""), (22, "CA", "B")), ((22, "CA", "B"), (22, "CB", "B")),
  ((22, "CB", "B"), (22, "OG", "B"))]

# LYS 1 and a LIG 1 in A and B bonded to its NZ
lys_lig = [atom(1, " N", " ", "LYS", 1, 0.0),
           atom(2, " CA", " ", "LYS", 1, 1.5),
           atom(3, " NZ", " ", "LYS", 1, 6.0),
           atom(4, " C1", "A", "LIG", 1, 7.4, 0.5, record="HETATM"),
           atom(5, " C1", "B", "LIG", 1, 7.5, 0.5, record="HETATM")]
lys_lig_bonds = [((1, "N", ""), (1, "CA", "")), ((1, "NZ", ""), (1, "C1", "A")),
                 ((1, "NZ", ""), (1, "C1", "B"))]

# SER 52 with its CB in A, and ALA 52A in B bonded to its C
insertion = [atom(1, " N", " ", "SER", 52, 0.0),
             atom(2, " CA", " ", "SER", 52, 1.5),
             atom(3, " C", " ", "SER", 52, 3.0),
             atom(4, " CB", "A", "SER", 52, 1.6, 0.5),
             atom(5, " N", "B", "ALA", 52, 4.5, 0.5, icode="A"),
             atom(6, " CA", "B", "ALA", 52, 6.0, 0.5, icode="A")]
insertion_bonds = [((52, "N", ""), (52, "CA", "")),
                   ((52, "CA", ""), (52, "C", "")),
                   ((52, "CA", ""), (52, "CB", "A")),
                   ((52, "C", ""), (52, "N", "B")),
                   ((52, "N", "B"), (52, "CA", "B"))]

def test_residue_under_two_names():
  """PRO in A and SER in B of one residue (1ejg residue 22), read as two
  residue groups, the first holding the N without an altloc, are one
  residue: conformer B holds the N and SER B, not PRO A; also with PRO A
  listed before a SER residue group that holds the N, and after altloc
  completion has copied the N into each (no atom without an altloc):
  conformer A holds PRO A only; also with PRO A and SER B listed atom by
  atom, which a PDB file reads as two residue groups that both hold PRO A.
  In the layout of 1jxt, the backbone of residue 22 without an altloc and
  named PRO, the side chain of PRO in A and those of SER in B and C, not
  bonded to it: B and C hold the backbone and their SER side chain, not the
  PRO one. PRO in A, SER in B and THR in C of one residue, in three residue
  groups next to each other, are one residue."""
  h = hierarchy([atom(1, " N", " ", "PRO", 22, 0.0),
                 atom(2, " CA", "A", "PRO", 22, 1.5, 0.4),
                 atom(3, " CA", "B", "SER", 23, 1.5, 0.3),
                 atom(4, " CA", "C", "THR", 24, 1.5, 0.3)])
  for rg in h.only_chain().residue_groups():
    rg.resseq = "  22"
  assert len(conformers.residues(h, {})) == 1, conformers.residues(h, {})
  h = hierarchy(two_residue_groups)
  assert len(h.only_chain().residue_groups()) == 2, \
    len(h.only_chain().residue_groups())
  bonded = bond_table(h, two_residue_groups_bonds)
  residues = conformers.residues(h, bonded)
  assert len(residues) == 1, residues
  assert [ag.resname for ag, i_seqs in residues[0]] == \
    ["PRO", "PRO", "SER"], residues
  got = selections(h, bonded)["B"]
  assert got == [
    (22, "CA", "B"), (22, "CB", "B"), (22, "N", ""), (22, "OG", "B")], got
  h = hierarchy(two_residue_groups[1:3] +
                [two_residue_groups[0].replace("PRO", "SER")] +
                two_residue_groups[3:])
  assert len(h.only_chain().residue_groups()) == 2, \
    len(h.only_chain().residue_groups())
  bonded = bond_table(h, two_residue_groups_bonds)
  residues = conformers.residues(h, bonded)
  assert len(residues) == 1, residues
  got = selections(h, bonded)["B"]
  assert got == [
    (22, "CA", "B"), (22, "CB", "B"), (22, "N", ""), (22, "OG", "B")], got
  from libtbx.utils import null_out
  h = hierarchy([atom(0, " C", " ", "THR", 21, -1.5)] + two_residue_groups)
  assert h.complete_altlocs(log=null_out()).changed
  altlocs = []
  for chain_id, resseq, groups in residue_groups(h):
    altlocs.append([altloc for altloc, resname, names in groups])
  assert altlocs == [[""], ["A"], ["B"]], altlocs
  bonded = bond_table(h, [
    ((21, "C", ""), (22, "N", "A")), ((21, "C", ""), (22, "N", "B")),
    ((22, "N", "A"), (22, "CA", "A")), ((22, "CA", "A"), (22, "CB", "A")),
    ((22, "N", "B"), (22, "CA", "B")), ((22, "CA", "B"), (22, "CB", "B")),
    ((22, "CB", "B"), (22, "OG", "B"))])
  residues = conformers.residues(h, bonded)
  assert len(residues) == 2, residues
  got = selections(h, bonded)
  assert [n for n in got["A"] if n[0] == 22] == [
    (22, "CA", "A"), (22, "CB", "A"), (22, "N", "A")], got["A"]
  h = hierarchy([atom(1, " N", " ", "PRO", 22, 0.0),
                 atom(2, " CA", " ", "PRO", 22, 1.5),
                 atom(3, " C", " ", "PRO", 22, 3.0),
                 atom(4, " CB", "A", "PRO", 22, 4.5, 0.55),
                 atom(5, " CG", "A", "PRO", 22, 6.0, 0.55),
                 atom(6, " CB", "B", "SER", 22, 4.6, 0.25),
                 atom(7, " OG", "B", "SER", 22, 6.1, 0.25),
                 atom(8, " CB", "C", "SER", 22, 4.7, 0.2),
                 atom(9, " OG", "C", "SER", 22, 6.2, 0.2)])
  assert len(h.only_chain().residue_groups()) == 2, \
    len(h.only_chain().residue_groups())
  got = selections(h, bond_table(h, [
    ((22, "N", ""), (22, "CA", "")), ((22, "CA", ""), (22, "C", "")),
    ((22, "CA", ""), (22, "CB", "A")), ((22, "CB", "A"), (22, "CG", "A")),
    ((22, "CB", "B"), (22, "OG", "B")), ((22, "CB", "C"), (22, "OG", "C"))]))
  for altloc in "BC":
    assert got[altloc] == [(22, "C", ""), (22, "CA", ""),
      (22, "CB", altloc), (22, "N", ""), (22, "OG", altloc)], got[altloc]

def test_cys_and_cso_of_one_number():
  """In 2BWX residue 249, N, CA, C and O of CYS without an altloc and CSO in
  C with its own: C holds those of CSO only, and not the H in A of the N of
  CYS or the HA in A, at full occupancy, of its CA, atoms C does not hold;
  with an H of its N without an altloc and a D of that name in A, and no H
  on CSO, C holds no H of CYS, and A holds both. With all of CYS without an
  altloc, between GLY 248 and GLY 250, at a lower and at a higher occupancy
  than CSO, with and without the bonds to its neighbours, A and B hold CYS
  only and C holds CSO as listed, without the SG of CYS, which CSO lacks; an
  H in A and a D in B on the N of CYS are in A and B. Where CSO has its SG
  and OD and an acetate in A is bonded to the SG of CYS, C holds neither
  that SG nor the acetate, and B holds the acetate. In the reverse layout, a
  CSO without an altloc, with its OD and HD, and a CYS in C at its place, C
  holds CYS alone and A all of CSO: the OD leaves with the SG it is bonded
  to, and the HD with the OD."""
  backbone = [" N", " CA", " C", " O"]
  lines = [atom(k + 1, name, " ", "CYS", 249, 1.4 * k, 0.7)
           for k, name in enumerate(backbone)]
  lines += [atom(5, " CB", "A", "CYS", 249, 1.6, 0.4),
            atom(6, " SG", "A", "CYS", 249, 3.4, 0.4),
            atom(7, " CB", "B", "CYS", 249, 1.7, 0.3),
            atom(8, " SG", "B", "CYS", 249, 3.5, 0.3)]
  lines += [atom(9 + k, name, "C", "CSO", 249, 1.4 * k, 0.3,
                 record="HETATM") for k, name in enumerate(backbone)]
  lines.append(atom(13, " CB", "C", "CSO", 249, 1.6, 0.3, record="HETATM"))
  h = hierarchy(lines)
  pairs = []
  for altloc in ("", "C"):
    pairs += [((249, "N", altloc), (249, "CA", altloc)),
              ((249, "CA", altloc), (249, "C", altloc)),
              ((249, "C", altloc), (249, "O", altloc))]
  for altloc in "ABC":
    pairs.append(((249, "CA", altloc if altloc == "C" else ""),
                  (249, "CB", altloc)))
  pairs += [((249, "CB", "A"), (249, "SG", "A")),
            ((249, "CB", "B"), (249, "SG", "B"))]
  got = selections(h, bond_table(h, pairs))
  assert got["C"] == [(249, "C", "C"), (249, "CA", "C"), (249, "CB", "C"),
                      (249, "N", "C"), (249, "O", "C")], got["C"]
  assert got["A"] == [(249, "C", ""), (249, "CA", ""), (249, "CB", "A"),
                      (249, "N", ""), (249, "O", ""), (249, "SG", "A")], \
    got["A"]
  # an H in A and a D in B on the N of CYS, and an HA in A at full
  # occupancy on its CA, which C does not hold
  lines += [atom(14, " H", "A", "CYS", 249, -1.0, 0.4),
            atom(15, " D", "B", "CYS", 249, -1.1, 0.3, element="D"),
            atom(16, " HA", "A", "CYS", 249, 1.4, 1.0)]
  h = hierarchy(lines)
  got = selections(h, bond_table(h, pairs + [((249, "N", ""), (249, "H", "A")),
    ((249, "N", ""), (249, "D", "B")), ((249, "CA", ""), (249, "HA", "A"))]))
  assert [n for n in got["C"] if n[1] in ("H", "D", "HA")] == [], got["C"]
  assert (249, "H", "A") in got["A"] and (249, "D", "B") in got["B"], got
  h = hierarchy(lines[:8] + [
    atom(14, " H", " ", "CYS", 249, -1.0, 0.7),
    atom(15, " D", "A", "CYS", 249, -1.1, 0.4, element="D")] + lines[8:13])
  got = selections(h, bond_table(h, pairs + [((249, "N", ""), (249, "H", "")),
    ((249, "N", ""), (249, "D", "A"))]))
  assert [n for n in got["C"] if n[1] in ("H", "D")] == [], got["C"]
  assert [n for n in got["A"] if n[1] in ("H", "D")] == [(249, "D", "A"),
    (249, "H", "")], got["A"]
  # with all of CYS without an altloc, between GLY 248 and GLY 250: still
  # one residue; A and B hold CYS only, C CSO as listed, without the SG of
  # CYS, at a lower and at a higher occupancy of CYS than of CSO, also
  # where no bond joins the residue to its neighbours
  cys = [(249, name.strip(), "") for name in sorted(backbone + [" CB",
                                                              " SG"])]
  for q_cys, q_cso in ((0.4, 0.6), (0.7, 0.3)):
    lines = [atom(1, " C", " ", "GLY", 248, -1.3)]
    lines += [atom(k + 2, name, " ", "CYS", 249, 1.4 * k, q_cys)
              for k, name in enumerate(backbone)]
    lines += [atom(6, " CB", " ", "CYS", 249, 1.6, q_cys),
              atom(7, " SG", " ", "CYS", 249, 8.0, q_cys)]
    lines += [atom(8 + k, name, "C", "CSO", 249, 1.4 * k, q_cso,
                   record="HETATM") for k, name in enumerate(backbone)]
    lines.append(atom(12, " CB", "C", "CSO", 249, 1.6, q_cso,
                      record="HETATM"))
    lines += [atom(13, " N", " ", "GLY", 250, 5.6),
              atom(14, " CA", "A", "SER", 300, 30.0, 0.5),
              atom(15, " CA", "B", "SER", 300, 31.0, 0.5)]
    h = hierarchy(lines)
    pairs = []
    for altloc in ("", "C"):
      pairs += [((249, "N", altloc), (249, "CA", altloc)),
                ((249, "CA", altloc), (249, "C", altloc)),
                ((249, "C", altloc), (249, "O", altloc)),
                ((249, "CA", altloc), (249, "CB", altloc)),
                ((248, "C", ""), (249, "N", altloc)),
                ((249, "C", altloc), (250, "N", ""))]
    pairs.append(((249, "CB", ""), (249, "SG", "")))
    for bonds in (pairs, [pair for pair in pairs if pair[0][0] == pair[1][0]]):
      got = selections(h, bond_table(h, bonds))
      for altloc in "AB":
        assert [n for n in got[altloc] if n[0] == 249] == sorted(cys), \
          (q_cys, altloc, got[altloc])
      assert [n for n in got["C"] if n[0] == 249] == [(249, "C", "C"),
        (249, "CA", "C"), (249, "CB", "C"), (249, "N", "C"), (249, "O", "C")], \
        got["C"]
    # an H in A and a D in B on the N of CYS are in A and B with that N
    h = hierarchy(lines[:7] + [
      atom(16, " H", "A", "CYS", 249, -1.0, 0.5),
      atom(17, " D", "B", "CYS", 249, -1.1, 0.5, element="D")] + lines[7:])
    got = selections(h, bond_table(h, pairs + [
      ((249, "N", ""), (249, "H", "A")), ((249, "N", ""), (249, "D", "B"))]))
    assert [n for n in got["A"] if n[0] == 249] == sorted(
      cys + [(249, "H", "A")]), got["A"]
    assert [n for n in got["B"] if n[0] == 249] == sorted(
      cys + [(249, "D", "B")]), got["B"]
    assert [n for n in got["C"] if n[1] in ("H", "D")] == [], got["C"]
  # CSO with its SG and OD, and an acetate in A bonded to the SG of CYS:
  # C holds neither that SG nor the acetate, B both
  lines += [atom(16, " SG", "C", "CSO", 249, 3.5, 0.3, record="HETATM"),
            atom(17, " OD", "C", "CSO", 249, -3.0, 0.3, record="HETATM"),
            atom(18, " C1", "A", "ACT", 260, 40.0, 0.5, record="HETATM"),
            atom(19, " C2", "A", "ACT", 260, 41.5, 0.5, record="HETATM")]
  h = hierarchy(lines)
  got = selections(h, bond_table(h, pairs + [
    ((249, "CB", "C"), (249, "SG", "C")), ((249, "SG", "C"), (249, "OD", "C")),
    ((249, "SG", ""), (260, "C1", "A")), ((260, "C1", "A"), (260, "C2", "A"))]))
  assert [n for n in got["C"] if n[0] in (249, 260)] == [(249, "C", "C"),
    (249, "CA", "C"), (249, "CB", "C"), (249, "N", "C"), (249, "O", "C"),
    (249, "OD", "C"), (249, "SG", "C")], got["C"]
  assert (260, "C1", "A") in got["B"], got["B"]
  # the reverse: CSO without an altloc, with its OD and HD, and CYS in C at
  # its place: C holds CYS alone, A all of CSO
  heavy = [(" N", 0.0), (" CA", 1.4), (" C", 2.8), (" O", 4.2), (" CB", 5.6),
           (" SG", 7.4)]
  lines = [atom(k + 1, name, " ", "CSO", 249, x, 0.4, record="HETATM")
           for k, (name, x) in enumerate(heavy)]
  lines += [atom(7, " OD", " ", "CSO", 249, 9.0, 0.4, record="HETATM"),
            atom(8, " HD", " ", "CSO", 249, 9.9, 0.4, record="HETATM")]
  lines += [atom(k + 9, name, "C", "CYS", 249, x, 0.6)
            for k, (name, x) in enumerate(heavy)]
  lines.append(atom(15, " CA", "A", "SER", 300, 30.0, 0.5))
  h = hierarchy(lines)
  pairs = [((249, "SG", ""), (249, "OD", "")),
           ((249, "OD", ""), (249, "HD", ""))]
  for altloc in ("", "C"):
    pairs += [((249, "N", altloc), (249, "CA", altloc)),
              ((249, "CA", altloc), (249, "C", altloc)),
              ((249, "C", altloc), (249, "O", altloc)),
              ((249, "CA", altloc), (249, "CB", altloc)),
              ((249, "CB", altloc), (249, "SG", altloc))]
  got = selections(h, bond_table(h, pairs))
  names = sorted(name.strip() for name, x in heavy)
  assert [n for n in got["C"] if n[0] == 249] == [
    (249, name, "C") for name in names], got["C"]
  assert [n for n in got["A"] if n[0] == 249] == [
    (249, name, "") for name in sorted(names + ["OD", "HD"])], got["A"]

def test_two_names_at_one_place():
  """PRO in A and SER in B of one residue on an N without an altloc, their
  atoms listed in turn: B holds the N and SER. LEU 25 without an altloc but
  its CG in B, and ILE 25 in A with its CB 1.5 A from that of LEU: conformer
  C, which ILE joins, holds the CB of ILE only. MET without an altloc and
  MSE in B at its place, SE 0.15 A from SD: B holds MSE with its SE and not
  the SD of MET, A holds MET; likewise with MSE without an altloc and MET in
  B; with MSE in B listed without CE, B holds neither the SD of MET, 0.15 A
  from its SE, nor the CE of MET. Only non-H atoms are at one place: B keeps
  an HA without an altloc 0.9 A from the CA of SER, and the N without an
  altloc 0.9 A from an H of SER; without bonds B keeps that N."""
  lines = [atom(1, " N", " ", "PRO", 22, 0.0),
           atom(2, " CA", "A", "PRO", 22, 1.4, 0.5),
           atom(3, " CA", "B", "SER", 22, 1.5, 0.5),
           atom(4, " C", "A", "PRO", 22, 2.6, 0.5),
           atom(5, " C", "B", "SER", 22, 2.7, 0.5),
           atom(6, " CB", "A", "PRO", 22, 1.9, 0.5),
           atom(7, " CB", "B", "SER", 22, 2.0, 0.5)]
  h = hierarchy(lines)
  assert len(h.only_chain().residue_groups()) == 2, \
    len(h.only_chain().residue_groups())
  pairs = [((22, "N", ""), (22, "CA", altloc)) for altloc in "AB"]
  for altloc in "AB":
    pairs += [((22, "CA", altloc), (22, "C", altloc)),
              ((22, "CA", altloc), (22, "CB", altloc))]
  bonded = bond_table(h, pairs)
  assert len(conformers.residues(h, bonded)) == 1, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)
  assert got["B"] == [(22, "C", "B"), (22, "CA", "B"), (22, "CB", "B"),
                      (22, "N", "")], got["B"]
  # an H closer than SAME_PLACE_DISTANCE to an atom of the other name is
  # not at its place: an HA without an altloc on both CA, an H of SER on N
  h = hierarchy(lines + [atom(8, " HA", " ", "PRO", 22, 0.6),
                         atom(9, " H", "B", "SER", 22, -0.9, 0.5)])
  got = selections(h, bond_table(h, pairs + [
    ((22, "CA", "A"), (22, "HA", "")), ((22, "CA", "B"), (22, "HA", "")),
    ((22, "N", ""), (22, "H", "B"))]))
  assert got["B"] == [(22, "C", "B"), (22, "CA", "B"), (22, "CB", "B"),
    (22, "H", "B"), (22, "HA", ""), (22, "N", "")], got["B"]
  # an atom without an altloc and without bonds stays
  got = selections(hierarchy(lines), {})["B"]
  assert (22, "N", "") in got, got
  h = hierarchy([atom(1, " N", " ", "LEU", 25, 0.0),
                 atom(2, " CA", " ", "LEU", 25, 1.5),
                 atom(3, " C", " ", "LEU", 25, 3.0),
                 atom(4, " CB", " ", "LEU", 25, -1.5),
                 atom(5, " CG", "B", "LEU", 25, -3.0, 0.5),
                 atom(6, " CB", "A", "ILE", 25, -3.0, 0.5),
                 atom(7, " CG1", "A", "ILE", 25, -4.5, 0.5),
                 atom(8, " O", "C", "HOH", 99, 30.0, 0.3, record="HETATM")])
  got = selections(h, bond_table(h, [
    ((25, "N", ""), (25, "CA", "")), ((25, "CA", ""), (25, "C", "")),
    ((25, "CA", ""), (25, "CB", "")), ((25, "CB", ""), (25, "CG", "B")),
    ((25, "CA", ""), (25, "CB", "A")), ((25, "CB", "A"), (25, "CG1", "A"))]))
  assert got["C"] == [(25, "C", ""), (25, "CA", ""), (25, "CB", "A"),
    (25, "CG1", "A"), (25, "N", ""), (99, "O", "C")], got["C"]
  # MET 2 without an altloc and MSE 2 in B at its place, SE 0.15 A from SD,
  # and MSE without an altloc and MET in B
  names = [(" N", 0.0), (" CA", 1.5), (" C", 3.0), (" CB", -1.5),
           (" CG", -3.0), (" CE", -6.0)]
  common = ["C", "CA", "CB", "CE", "CG", "N"]
  met = ("MET", " SD", "S")
  mse = ("MSE", "SE", "SE")
  for first, second in ((met, mse), (mse, met)):
    lines = [atom(k + 1, name, " ", first[0], 2, x, 0.6)
             for k, (name, x) in enumerate(names)]
    lines.append(atom(7, first[1], " ", first[0], 2, -4.5, 0.6, first[2]))
    lines += [atom(k + 8, name, "B", second[0], 2, x + 0.1, 0.4)
              for k, (name, x) in enumerate(names)]
    lines += [atom(14, second[1], "B", second[0], 2, -4.65, 0.4, second[2]),
              atom(15, " O", "A", "HOH", 9, 40.0, 0.5, record="HETATM")]
    h = hierarchy(lines)
    pairs = []
    for altloc, chalcogen in (("", first[1].strip()),
                              ("B", second[1].strip())):
      pairs += [((2, "N", altloc), (2, "CA", altloc)),
                ((2, "CA", altloc), (2, "C", altloc)),
                ((2, "CA", altloc), (2, "CB", altloc)),
                ((2, "CB", altloc), (2, "CG", altloc)),
                ((2, "CG", altloc), (2, chalcogen, altloc)),
                ((2, chalcogen, altloc), (2, "CE", altloc))]
    got = selections(h, bond_table(h, pairs))
    assert [n for n in got["A"] if n[0] == 2] == sorted(
      [(2, name, "") for name in common + [first[1].strip()]]), got["A"]
    assert [n for n in got["B"] if n[0] == 2] == sorted(
      [(2, name, "B") for name in common + [second[1].strip()]]), got["B"]
  # MSE in B listed without CE: the SD of MET leaves B by the place of SE
  # alone, and the CE of MET with the SD
  lines = [atom(k + 1, name, " ", "MET", 2, x, 0.6)
           for k, (name, x) in enumerate(names)]
  lines.append(atom(7, " SD", " ", "MET", 2, -4.5, 0.6, "S"))
  lines += [atom(k + 8, name, "B", "MSE", 2, x + 0.1, 0.4)
            for k, (name, x) in enumerate(names[:5])]
  lines += [atom(13, "SE", "B", "MSE", 2, -4.65, 0.4, "SE"),
            atom(14, " O", "A", "HOH", 9, 40.0, 0.5, record="HETATM")]
  h = hierarchy(lines)
  pairs = [((2, "CG", ""), (2, "SD", "")), ((2, "SD", ""), (2, "CE", "")),
           ((2, "CG", "B"), (2, "SE", "B"))]
  for altloc in ("", "B"):
    pairs += [((2, "N", altloc), (2, "CA", altloc)),
              ((2, "CA", altloc), (2, "C", altloc)),
              ((2, "CA", altloc), (2, "CB", altloc)),
              ((2, "CB", altloc), (2, "CG", altloc))]
  got = selections(h, bond_table(h, pairs))
  assert [n for n in got["B"] if n[0] == 2] == [
    (2, name, "B") for name in ["C", "CA", "CB", "CG", "N", "SE"]], got["B"]

def test_two_sites_of_one_number():
  """Two residues of one number, each under two names and each with atoms
  without an altloc under one of them, stay two residues where their atoms
  without an altloc are not bonded: LIG 5 with a C1 without an altloc and
  C2 in A and LG2 5 in B at its place; after ALA 6, LIG 5 with a C1 without
  an altloc 2.1 A from the first and C2 in C, and LG3 5 in D at its place,
  bonded to LG2."""
  h = hierarchy([
    atom(1, " C1", " ", "LIG", 5, 0.0, record="HETATM"),
    atom(2, " C2", "A", "LIG", 5, 1.5, 0.5, record="HETATM"),
    atom(3, " C2", "B", "LG2", 5, 1.6, 0.5, record="HETATM"),
    atom(4, " N", " ", "ALA", 6, 20.0),
    atom(5, " C1", " ", "LIG", 5, -2.1, record="HETATM"),
    atom(6, " C2", "C", "LIG", 5, -3.6, 0.5, record="HETATM"),
    atom(7, " C2", "D", "LG3", 5, -3.7, 0.5, record="HETATM")])
  names = []
  for groups in conformers.residues(h, bond_table(h, [
      ((5, "C2", "D"), (5, "C2", "B"))])):
    names.append([(ag.resname, ag.altloc) for ag, i_seqs in groups])
  assert names == [[("LIG", ""), ("LIG", "A"), ("LG2", "B")], [("ALA", "")],
                   [("LIG", ""), ("LIG", "C"), ("LG3", "D")]], names

def test_two_names_in_any_layout():
  """A residue under two names, whatever the names and the layout, neither
  conformer holding the atoms of the other: a NAG with its C2 without an
  altloc and C1 in A and an NDG with C1 in B bonded to that C2, also with
  C1 listed first; a NAG in A and an NDG in B after altloc completion; a
  CYS in A and a SEC in B after altloc completion; a SER in B listed after
  GLY 23 and bonded to the N of PRO 22; PRO A and SER B read from mmCIF, in
  one residue group; a LEU backbone and CB without an altloc and an ILE
  CG1 in B and C, polymer residues: B holds one residue, ILE. A water of
  number 22 in C listed before PRO A and SER B: PRO and SER are one
  residue, whatever their order of joining."""
  h = hierarchy([atom(1, " C2", " ", "NAG", 401, 0.0, record="HETATM"),
                 atom(2, " C1", "A", "NAG", 401, 1.5, 0.5, record="HETATM"),
                 atom(3, " C1", "B", "NDG", 401, 1.6, 0.5, record="HETATM")])
  bonded = bond_table(h, [((401, "C2", ""), (401, "C1", "A")),
                          ((401, "C2", ""), (401, "C1", "B"))])
  assert len(conformers.residues(h, bonded)) == 1, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)
  assert got == {"A": [(401, "C1", "A"), (401, "C2", "")],
                 "B": [(401, "C1", "B"), (401, "C2", "")]}, got
  # the same with C1 listed first, which a PDB file reads as one residue
  # group of C1 A and C1 B and one of C2
  h = hierarchy([atom(1, " C1", "A", "NAG", 401, 1.5, 0.5, record="HETATM"),
                 atom(2, " C1", "B", "NDG", 401, 1.6, 0.5, record="HETATM"),
                 atom(3, " C2", " ", "NAG", 401, 0.0, record="HETATM")])
  bonded = bond_table(h, [((401, "C2", ""), (401, "C1", "A")),
                          ((401, "C2", ""), (401, "C1", "B"))])
  assert len(conformers.residues(h, bonded)) == 1, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)
  assert got == {"A": [(401, "C1", "A"), (401, "C2", "")],
                 "B": [(401, "C1", "B"), (401, "C2", "")]}, got
  # after altloc completion: NAG all in A and NDG all in B, not bonded to
  # each other, each bonded to the ND2 of an ASN without an altloc
  h = hierarchy([atom(1, " ND2", " ", "ASN", 90, 0.0),
                 atom(2, " C1", "A", "NAG", 401, 1.5, 0.5, record="HETATM"),
                 atom(3, " C2", "A", "NAG", 401, 3.0, 0.5, record="HETATM"),
                 atom(4, " C1", "B", "NDG", 401, 1.6, 0.5, record="HETATM"),
                 atom(5, " C2", "B", "NDG", 401, 3.1, 0.5, record="HETATM")])
  bonded = bond_table(h, [((90, "ND2", ""), (401, "C1", "A")),
    ((90, "ND2", ""), (401, "C1", "B")), ((401, "C1", "A"), (401, "C2", "A")),
    ((401, "C1", "B"), (401, "C2", "B"))])
  assert len(conformers.residues(h, bonded)) == 2, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)
  assert got == {"A": [(90, "ND2", ""), (401, "C1", "A"), (401, "C2", "A")],
                 "B": [(90, "ND2", ""), (401, "C1", "B"), (401, "C2", "B")]}, \
    got
  # CYS in A and SEC in B after altloc completion, both bonded to GLY 1
  h = hierarchy([atom(1, " C", " ", "GLY", 1, 0.0),
                 atom(2, " N", "A", "CYS", 2, 1.3, 0.6),
                 atom(3, " CA", "A", "CYS", 2, 2.8, 0.6),
                 atom(4, " SG", "A", "CYS", 2, 4.6, 0.6),
                 atom(5, " N", "B", "SEC", 2, 1.4, 0.4),
                 atom(6, " CA", "B", "SEC", 2, 2.9, 0.4),
                 atom(7, " SE", "B", "SEC", 2, 4.8, 0.4, element="SE")])
  bonded = bond_table(h, [((1, "C", ""), (2, "N", "A")),
    ((1, "C", ""), (2, "N", "B")), ((2, "N", "A"), (2, "CA", "A")),
    ((2, "CA", "A"), (2, "SG", "A")), ((2, "N", "B"), (2, "CA", "B")),
    ((2, "CA", "B"), (2, "SE", "B"))])
  assert len(conformers.residues(h, bonded)) == 2, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)
  assert got == {"A": [(1, "C", ""), (2, "CA", "A"), (2, "N", "A"),
                       (2, "SG", "A")],
                 "B": [(1, "C", ""), (2, "CA", "B"), (2, "N", "B"),
                       (2, "SE", "B")]}, got
  # PRO 22 with its CA in A, GLY 23, then SER 22 with its CA in B bonded
  # to the N of PRO 22, without an altloc
  h = hierarchy([atom(1, " N", " ", "PRO", 22, 0.0),
                 atom(2, " CA", "A", "PRO", 22, 1.5, 0.5),
                 atom(3, " N", " ", "GLY", 23, 10.0),
                 atom(4, " CA", "B", "SER", 22, 1.6, 0.5)])
  bonded = bond_table(h, [((22, "N", ""), (22, "CA", "A")),
                          ((22, "N", ""), (22, "CA", "B"))])
  assert len(conformers.residues(h, bonded)) == 2, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)["B"]
  assert got == [(22, "CA", "B"), (22, "N", ""), (23, "N", "")], got
  # PRO in A and SER in B read from mmCIF, one residue group
  h = hierarchy([atom(1, " C", " ", "THR", 21, 0.0),
                 atom(2, " N", "A", "PRO", 22, 1.3, 0.5),
                 atom(3, " CA", "A", "PRO", 22, 2.8, 0.5),
                 atom(4, " N", "B", "SER", 22, 1.4, 0.5),
                 atom(5, " CA", "B", "SER", 22, 2.9, 0.5)])
  h = iotbx.pdb.input(source_info=None,
    lines=h.as_mmcif_string()).construct_hierarchy()
  assert [len(rg.atom_groups()) for rg in h.residue_groups()] == [1, 2], \
    residue_groups(h)
  got = selections(h, bond_table(h, [((21, "C", ""), (22, "N", "A")),
    ((21, "C", ""), (22, "N", "B")), ((22, "N", "A"), (22, "CA", "A")),
    ((22, "N", "B"), (22, "CA", "B"))]))
  assert got == {"A": [(21, "C", ""), (22, "CA", "A"), (22, "N", "A")],
                 "B": [(21, "C", ""), (22, "CA", "B"), (22, "N", "B")]}, got
  h = hierarchy([atom(1, " N", " ", "LEU", 25, 0.0),
                 atom(2, " CA", " ", "LEU", 25, 1.5),
                 atom(3, " C", " ", "LEU", 25, -1.5),
                 atom(4, " CB", " ", "LEU", 25, 1.6),
                 atom(5, " CG1", "B", "ILE", 25, 3.1, 0.5),
                 atom(6, " CG1", "C", "ILE", 25, 3.2, 0.5)])
  pairs = [((25, "N", ""), (25, "CA", "")), ((25, "CA", ""), (25, "C", "")),
           ((25, "CA", ""), (25, "CB", "")), ((25, "CB", ""), (25, "CG1", "B")),
           ((25, "CB", ""), (25, "CG1", "C"))]
  assert len(conformers.residues(h, bond_table(h, pairs))) == 1, \
    conformers.residues(h, bond_table(h, pairs))
  single = single_conformers(h, pairs)["B"][1]
  assert residue_groups(single) == [
    ("A", 25, [("", "ILE", ["N", "CA", "C", "CB", "CG1"])])], \
    residue_groups(single)
  # an H of LEU without an altloc and without bonds stays
  h = hierarchy([atom(1, " N", " ", "LEU", 25, 0.0),
                 atom(2, " CA", " ", "LEU", 25, 1.5),
                 atom(3, " C", " ", "LEU", 25, -1.5),
                 atom(4, " CB", " ", "LEU", 25, 1.6),
                 atom(5, " HA", " ", "LEU", 25, 1.4),
                 atom(6, " CG1", "B", "ILE", 25, 3.1, 0.5),
                 atom(7, " CG1", "C", "ILE", 25, 3.2, 0.5)])
  got = [n for n in selections(h, bond_table(h, pairs))["B"]
         if n[1] == "HA"]
  assert got == [(25, "HA", "")], got
  # an H of LEU without an altloc and a D of ILE in A on its N: one name
  h = hierarchy([atom(1, " N", " ", "LEU", 25, 0.0),
                 atom(2, " CA", " ", "LEU", 25, 1.5),
                 atom(3, " CB", " ", "LEU", 25, 1.6),
                 atom(4, " H", " ", "LEU", 25, -1.0),
                 atom(5, " CG1", "A", "ILE", 25, 3.1, 0.5),
                 atom(6, " D", "A", "ILE", 25, -1.05, 0.5, element="D"),
                 atom(7, " CG1", "B", "ILE", 25, 3.2, 0.5)])
  pairs = [((25, "N", ""), (25, "CA", "")), ((25, "CA", ""), (25, "CB", "")),
           ((25, "CB", ""), (25, "CG1", "A")),
           ((25, "CB", ""), (25, "CG1", "B")),
           ((25, "N", ""), (25, "H", "")), ((25, "N", ""), (25, "D", "A"))]
  found = selections(h, bond_table(h, pairs))
  hydrogens = dict((a, [n for n in found[a] if n[1] in ("H", "D")])
                   for a in "AB")
  assert hydrogens == {"A": [(25, "D", "A")], "B": [(25, "H", "")]}, \
    hydrogens
  # a NAG with C1 in A and in B and an NDG with C1 in C at the place of A
  h = hierarchy([atom(1, " C1", "A", "NAG", 401, 0.0, 0.4, record="HETATM"),
                 atom(2, " C1", "B", "NAG", 401, 5.0, 0.3, record="HETATM"),
                 atom(3, " C1", "C", "NDG", 401, 0.3, 0.3, record="HETATM")])
  assert len(conformers.residues(h, {})) == 1, conformers.residues(h, {})
  h = hierarchy([atom(1, " O", "C", "HOH", 22, 9.0, 0.3, record="HETATM"),
                 atom(2, " N", " ", "PRO", 22, 0.0),
                 atom(3, " CA", "A", "PRO", 22, 1.5, 0.4),
                 atom(4, " CA", "B", "SER", 22, 1.6, 0.3)])
  got = [sorted(set(ag.resname for ag, i_seqs in groups))
         for groups in conformers.residues(h, {})]
  assert got == [["HOH"], ["PRO", "SER"]], got

def test_two_residues_of_one_number():
  """Two bonded residue groups of one number are two residues where both have
  blank atoms (ALA 1 with its CB in A and the ACE 1 on its N with its CH3 in
  B), under two names without an atom name in common at one place (that ACE
  all in B; a SER 5 in A and B and an SO4 5 in C; a LIG 7 in A and a MIG 7
  in B whose C1 are 3.0 A apart, not 1.0 A, or that have only an H name in
  common), one name in two places apart (an NA 301 in A and one without an
  altloc 8 A away), an altloc in common (PRO A
  and SER A), or one has no altloc (LYS 1 and a LIG 1 in A and B bonded to
  its NZ, in either order), H only in its altlocs counting as none (LYS 1
  with HZ1 in A and B and a LIG 1 in C on its NZ, also with an NZ of its own
  at its place: neither A nor B holds the LIG), or one name has no altloc and
  atom names of the other (ALA 1 in A and a DAL 1 bonded to it without an
  altloc, both with N and CA: conformer A holds both; with a SER 1 in B of
  those names too, DAL is one residue still). A residue of insertion
  code A is a residue of its own (SER 52 and ALA 52A in B), and so is a
  residue of another name whose residue group is not next to that of the
  first (SER 5, GLY 6, then an ALA 5 in C: C holds SER 5 with its atoms of
  A), and a SER 5 used twice, each with blank atoms (A holds the second with
  its CB in B). Residues come in the order of their first atoms."""
  h = hierarchy([atom(1, " N", " ", "ALA", 1, 0.0),
                 atom(2, " CA", " ", "ALA", 1, 1.5),
                 atom(3, " CB", "A", "ALA", 1, 1.6, 0.5),
                 atom(4, " C", " ", "ACE", 1, -1.4, record="HETATM"),
                 atom(5, " O", " ", "ACE", 1, -2.6, record="HETATM"),
                 atom(6, " CH3", "B", "ACE", 1, -1.5, 0.5, record="HETATM")])
  assert len(h.only_chain().residue_groups()) == 2, \
    len(h.only_chain().residue_groups())
  bonded = bond_table(h, [((1, "N", ""), (1, "CA", "")),
                          ((1, "CA", ""), (1, "CB", "A")),
                          ((1, "N", ""), (1, "C", "")),
                          ((1, "C", ""), (1, "O", "")),
                          ((1, "C", ""), (1, "CH3", "B"))])
  residues = conformers.residues(h, bonded)
  assert len(residues) == 2, residues
  # the ACE all in B, its C and O 2.8 and 4.0 A from the CB of ALA; and a
  # SER 5 in A and B and an unbonded SO4 5 in C: no atom name in common at
  # one place
  h = hierarchy([atom(1, " N", " ", "ALA", 1, 0.0),
                 atom(2, " CA", " ", "ALA", 1, 1.5),
                 atom(3, " CB", "A", "ALA", 1, 1.6, 0.5),
                 atom(4, " C", "B", "ACE", 1, -1.4, 0.5, record="HETATM"),
                 atom(5, " O", "B", "ACE", 1, -2.6, 0.5, record="HETATM"),
                 atom(6, " CH3", "B", "ACE", 1, -1.5, 0.5, record="HETATM")])
  assert len(conformers.residues(h, {})) == 2, conformers.residues(h, {})
  h = hierarchy([atom(1, " N", " ", "SER", 5, 0.0),
                 atom(2, " CA", " ", "SER", 5, 1.5),
                 atom(3, " CB", "A", "SER", 5, 3.0, 0.5),
                 atom(4, " CB", "B", "SER", 5, 3.1, 0.5),
                 atom(5, " S", "C", "SO4", 5, 15.0, 0.4, record="HETATM"),
                 atom(6, " O1", "C", "SO4", 5, 16.5, 0.4, record="HETATM")])
  assert len(conformers.residues(h, {})) == 2, conformers.residues(h, {})
  for x, n in ((1.0, 1), (3.0, 2)):
    h = hierarchy([atom(1, " C1", "A", "LIG", 7, 0.0, 0.5, record="HETATM"),
                   atom(2, " C2", "A", "LIG", 7, 1.5, 0.5, record="HETATM"),
                   atom(3, " C1", "B", "MIG", 7, x, 0.5, record="HETATM"),
                   atom(4, " C3", "B", "MIG", 7, x + 1.5, 0.5,
                        record="HETATM")])
    residues = conformers.residues(h, {})
    assert len(residues) == n, (x, residues)
  # a LIG 7 in A and a MIG 7 in B with only an H name in common at one place
  h = hierarchy([atom(1, " C1", "A", "LIG", 7, 0.0, 0.5, record="HETATM"),
                 atom(2, " H1", "A", "LIG", 7, 1.0, 0.5, record="HETATM"),
                 atom(3, " C5", "B", "MIG", 7, 2.0, 0.5, record="HETATM"),
                 atom(4, " H1", "B", "MIG", 7, 1.1, 0.5, record="HETATM")])
  assert len(conformers.residues(h, {})) == 2, conformers.residues(h, {})
  lines = [l.replace("BSER", "ASER") for l in two_residue_groups]
  h = hierarchy(lines)
  pairs = [(p, q) for p, q in two_residue_groups_bonds
           if "B" not in (p[2], q[2])]
  pairs.append(((22, "N", ""), (22, "OG", "A")))
  residues = conformers.residues(h, bond_table(h, pairs))
  assert len(residues) == 2, residues
  for lines in (lys_lig, lys_lig[3:] + lys_lig[:3]):
    h = hierarchy(lines)
    residues = conformers.residues(h, bond_table(h, lys_lig_bonds))
    assert len(residues) == 2, residues
  h = hierarchy([atom(1, " NZ", " ", "LYS", 1, 0.0),
                 atom(2, " HZ1", "A", "LYS", 1, 1.0, 0.5, element="H"),
                 atom(3, " HZ1", "B", "LYS", 1, 1.1, 0.5, element="H"),
                 atom(4, " C1", "C", "LIG", 1, 1.5, 0.3, record="HETATM"),
                 atom(5, " NZ", "C", "LIG", 1, 0.2, 0.3, record="HETATM")])
  bonded = bond_table(h, [((1, "NZ", ""), (1, "HZ1", "A")),
                          ((1, "NZ", ""), (1, "HZ1", "B")),
                          ((1, "NZ", ""), (1, "C1", "C"))])
  assert len(conformers.residues(h, bonded)) == 2, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)
  assert got["A"] == [(1, "HZ1", "A"), (1, "NZ", "")], got["A"]
  assert got["B"] == [(1, "HZ1", "B"), (1, "NZ", "")], got["B"]
  h = hierarchy([atom(1, " N", "A", "ALA", 1, 0.0, 0.5),
                 atom(2, " CA", "A", "ALA", 1, 1.5, 0.5),
                 atom(3, " C", "A", "ALA", 1, 3.0, 0.5),
                 atom(4, " N", " ", "DAL", 1, 4.3),
                 atom(5, " CA", " ", "DAL", 1, 5.8)])
  bonded = bond_table(h, [((1, "N", "A"), (1, "CA", "A")),
                          ((1, "CA", "A"), (1, "C", "A")),
                          ((1, "C", "A"), (1, "N", "")),
                          ((1, "N", ""), (1, "CA", ""))])
  residue_names = []
  for groups in conformers.residues(h, bonded):
    residue_names.append(sorted(set(ag.resname for ag, i_seqs in groups)))
  assert residue_names == [["ALA"], ["DAL"]], residue_names
  got = selections(h, bonded)
  assert got == {"A": [(1, "C", "A"), (1, "CA", ""), (1, "CA", "A"),
                       (1, "N", ""), (1, "N", "A")]}, got
  # ALA also with a CB in B, its atom group after that of A
  h = hierarchy([atom(1, " N", "A", "ALA", 1, 0.0, 0.5),
                 atom(2, " CA", "A", "ALA", 1, 1.5, 0.5),
                 atom(3, " C", "A", "ALA", 1, 3.0, 0.5),
                 atom(4, " CB", "B", "ALA", 1, 1.9, 0.5),
                 atom(5, " N", " ", "DAL", 1, 4.3),
                 atom(6, " CA", " ", "DAL", 1, 5.8)])
  residue_names = []
  for groups in conformers.residues(h, bond_table(h, [
      ((1, "N", "A"), (1, "CA", "A")), ((1, "CA", "A"), (1, "C", "A")),
      ((1, "C", "A"), (1, "N", "")), ((1, "N", ""), (1, "CA", ""))])):
    residue_names.append(sorted(set(ag.resname for ag, i_seqs in groups)))
  assert residue_names == [["ALA"], ["DAL"]], residue_names
  # with a SER in B of the same atom names too, DAL is one residue still
  h = hierarchy([atom(1, " N", "A", "ALA", 1, 0.0, 0.5),
                 atom(2, " CA", "A", "ALA", 1, 1.5, 0.5),
                 atom(3, " N", "B", "SER", 1, 0.1, 0.5),
                 atom(4, " CA", "B", "SER", 1, 1.6, 0.5),
                 atom(5, " N", " ", "DAL", 1, 4.3),
                 atom(6, " CA", " ", "DAL", 1, 5.8)])
  residue_names = []
  for groups in conformers.residues(h, {}):
    residue_names.append(sorted(set(ag.resname for ag, i_seqs in groups)))
  assert residue_names == [["ALA", "SER"], ["DAL"]], residue_names
  h = hierarchy(insertion)
  residues = conformers.residues(h, bond_table(h, insertion_bonds))
  assert len(residues) == 2, residues
  h = hierarchy([atom(1, " N", " ", "SER", 5, 0.0),
                 atom(2, " CA", " ", "SER", 5, 1.5),
                 atom(3, " CB", "A", "SER", 5, 3.0, 0.5),
                 atom(4, " CB", "B", "SER", 5, 3.1, 0.5),
                 atom(5, " N", " ", "GLY", 6, 6.0),
                 atom(6, " CA", " ", "GLY", 6, 7.5),
                 atom(7, " N", "C", "ALA", 5, 30.0, 0.3),
                 atom(8, " CA", "C", "ALA", 5, 31.5, 0.3)])
  bonded = bond_table(h, [((5, "N", ""), (5, "CA", "")),
    ((5, "CA", ""), (5, "CB", "A")), ((5, "CA", ""), (5, "CB", "B")),
    ((6, "N", ""), (6, "CA", ""))])
  residues = conformers.residues(h, bonded)
  assert [r[0][0].resname for r in residues] == ["SER", "GLY", "ALA"], \
    residues
  got = selections(h, bonded)["C"]
  assert got == [(5, "CA", ""), (5, "CA", "C"), (5, "CB", "A"), (5, "N", ""),
                 (5, "N", "C"), (6, "CA", ""), (6, "N", "")], got
  h = hierarchy([atom(1, " N", " ", "SER", 5, 0.0),
                 atom(2, " CB", "A", "SER", 5, 1.5, 0.5),
                 atom(3, " N", " ", "GLY", 6, 10.0),
                 atom(4, " N", " ", "SER", 5, 20.0),
                 atom(5, " CB", "B", "SER", 5, 21.5, 0.5)])
  assert len(conformers.residues(h, {})) == 3, conformers.residues(h, {})
  got = selections(h, {})["A"]
  assert got == [(5, "CB", "A"), (5, "CB", "B"), (5, "N", ""), (5, "N", ""),
                 (6, "N", "")], got
  # an NA 301 in A at 0.5 and an NA 301 without an altloc 8 A away: two
  # residues, the one in A out of B
  h = hierarchy([atom(1, " CA", " ", "SER", 1, 0.0),
                 atom(2, " CB", "A", "SER", 1, 1.5, 0.5),
                 atom(3, " CB", "B", "SER", 1, 1.6, 0.5),
                 atom(4, "NA", "A", " NA", 301, 16.0, 0.5, "NA", "HETATM"),
                 atom(5, " O", " ", "HOH", 302, 20.0, record="HETATM"),
                 atom(6, "NA", " ", " NA", 301, 24.0, 1.0, "NA", "HETATM")])
  bonded = bond_table(h, [((1, "CA", ""), (1, "CB", "A")),
                          ((1, "CA", ""), (1, "CB", "B"))])
  assert len(conformers.residues(h, bonded)) == 4, \
    conformers.residues(h, bonded)
  got = selections(h, bonded)
  assert [n for n in got["B"] if n[0] == 301] == [(301, "NA", "")], got["B"]

# SER 1 with its side chain in A and B, the atoms of B after GLY 2
split_lines = model_lines[:4] + model_lines[6:10] + model_lines[4:6]
# no bond between the two parts of SER 1, as in the restraints of a model
split_bonds = [b for b in model_bonds if b[0][0] in (1, 2) and
               b[1][0] in (1, 2) and "H" not in (b[0][1], b[1][1]) and
               b != ((1, "CA", ""), (1, "CB", "B"))]

def test_residue_in_two_places():
  """The B atoms of SER 1, listed after GLY 2, are read as a residue
  group of their own, not bonded to the first; they are still SER 1, by
  its name: A holds SER A only, B SER B only. So are its blank atoms
  listed before or after GLY 2 and its A and B atoms on the other side:
  SER 1 joins C with A. A GLU 4 with CB in A, then GLY 5, then its CB in
  B and its OXT without an altloc: one residue, each conformer with its
  own CB; an H of it alone listed there joins it, and its CB in B 30 A
  away does where a bond joins them, not without; an H in B near only its
  H, not its N, does not; an OE1 in B 0.9 A from its H, not near its
  heavy atoms, does. A SER 1 all in A at full occupancy, listed before and
  after GLY 2, joins B with the atoms of both places, and the D of B on
  its N and the DG of B on its OG, one in each place, take the place of
  its H and HG of A."""
  h = hierarchy(split_lines)
  numbers = [rg.resseq_as_int() for rg in h.only_chain().residue_groups()]
  assert numbers == [1, 2, 1], numbers
  found = selections(h, bond_table(h, split_bonds))
  ser = [n for n in found["A"] if n[0] == 1]
  assert ser == sorted([(1, "N", ""), (1, "CA", "")] + ser_a), ser
  ser = [n for n in found["B"] if n[0] == 1]
  assert ser == sorted([(1, "N", ""), (1, "CA", "")] + ser_b), ser
  bonds = [b for b in split_bonds if b[0] != (1, "CA", "")]
  for lines in (model_lines[:2] + model_lines[6:10] + model_lines[2:6],
                model_lines[2:6] + model_lines[6:10] + model_lines[:2]):
    h = hierarchy(lines + [model_lines[15]])
    found = selections(h, bond_table(h, bonds))
    ser = [n for n in found["C"] if n[0] == 1]
    assert ser == sorted([(1, "N", ""), (1, "CA", "")] + ser_a), ser
  glu = [atom(1, " N", " ", "GLU", 4, 0.0), atom(2, " CA", " ", "GLU", 4, 1.5),
         atom(3, " C", " ", "GLU", 4, 3.0), atom(4, " O", " ", "GLU", 4, 4.2),
         atom(5, " CB", "A", "GLU", 4, 2.9, 0.5),
         atom(6, " N", " ", "GLY", 5, 6.0), atom(7, " CA", " ", "GLY", 5, 7.5)]
  late = [atom(8, " CB", "B", "GLU", 4, 0.5, 0.5),
          atom(9, " OXT", " ", "GLU", 4, 2.6)]
  h = hierarchy(glu + late)
  bonded = bond_table(h, [((4, "N", ""), (4, "CA", "")),
    ((4, "CA", ""), (4, "C", "")), ((4, "C", ""), (4, "O", "")),
    ((4, "CA", ""), (4, "CB", "A")), ((4, "CA", ""), (4, "CB", "B")),
    ((4, "C", ""), (4, "OXT", ""))])
  assert len(conformers.residues(h, bonded)) == 2, \
    conformers.residues(h, bonded)
  found = selections(h, bonded)
  cb = dict((a, [n for n in found[a] if n[1] == "CB"]) for a in "AB")
  assert cb == {"A": [(4, "CB", "A")], "B": [(4, "CB", "B")]}, cb
  h = hierarchy(glu + [atom(8, " HA", "A", "GLU", 4, 2.5, 0.5)])
  assert len(conformers.residues(h, {})) == 2, conformers.residues(h, {})
  h = hierarchy(glu + [atom(8, " CB", "B", "GLU", 4, 30.0, 0.5)])
  bonded = bond_table(h, [((4, "CA", ""), (4, "CB", "B"))])
  assert len(conformers.residues(h, bonded)) == 2, \
    conformers.residues(h, bonded)
  assert len(conformers.residues(h, {})) == 3, conformers.residues(h, {})
  h = hierarchy([atom(1, " H", " ", "GLU", 4, -1.0)] + glu
                + [atom(9, " HB2", "B", "GLU", 4, -1.9, 0.5)])
  assert len(conformers.residues(h, {})) == 3, conformers.residues(h, {})
  h = hierarchy([atom(1, " H", " ", "GLU", 4, -1.0)] + glu
                + [atom(9, " OE1", "B", "GLU", 4, -1.9, 0.5)])
  assert len(conformers.residues(h, {})) == 2, conformers.residues(h, {})
  h = hierarchy([atom(1, " N", "A", "SER", 1, 0.0),
                 atom(2, " CA", "A", "SER", 1, 1.5),
                 atom(3, " N", " ", "GLY", 2, 10.0),
                 atom(4, " CA", "A", "GLY", 2, 11.5, 0.5),
                 atom(5, " CA", "B", "GLY", 2, 11.6, 0.5),
                 atom(6, " CB", "A", "SER", 1, 2.9),
                 atom(7, " OG", "A", "SER", 1, 4.3)])
  bonded = bond_table(h, [((1, "N", "A"), (1, "CA", "A")),
    ((1, "CA", "A"), (1, "CB", "A")), ((1, "CB", "A"), (1, "OG", "A")),
    ((2, "N", ""), (2, "CA", "A")), ((2, "N", ""), (2, "CA", "B"))])
  got = [n for n in selections(h, bonded)["B"] if n[0] == 1]
  assert got == [(1, "CA", "A"), (1, "CB", "A"), (1, "N", "A"),
                 (1, "OG", "A")], got
  h = hierarchy([atom(1, " N", "A", "SER", 1, 0.0),
                 atom(2, " CA", "A", "SER", 1, 1.5),
                 atom(3, " H", "A", "SER", 1, -1.0, 0.5),
                 atom(4, " D", "B", "SER", 1, -1.05, 0.5, element="D"),
                 atom(5, " N", " ", "GLY", 2, 10.0),
                 atom(6, " CA", "A", "GLY", 2, 11.5, 0.5),
                 atom(7, " CA", "B", "GLY", 2, 11.6, 0.5),
                 atom(8, " CB", "A", "SER", 1, 2.9),
                 atom(9, " OG", "A", "SER", 1, 4.3),
                 atom(10, " HG", "A", "SER", 1, 5.2, 0.5),
                 atom(11, " DG", "B", "SER", 1, 5.25, 0.5, element="D")])
  bonded = bond_table(h, [((1, "N", "A"), (1, "CA", "A")),
    ((1, "CA", "A"), (1, "CB", "A")), ((1, "CB", "A"), (1, "OG", "A")),
    ((1, "N", "A"), (1, "H", "A")), ((1, "N", "A"), (1, "D", "B")),
    ((1, "OG", "A"), (1, "HG", "A")), ((1, "OG", "A"), (1, "DG", "B")),
    ((2, "N", ""), (2, "CA", "A")), ((2, "N", ""), (2, "CA", "B"))])
  got = [n for n in selections(h, bonded)["B"]
         if n[0] == 1 and n[1] in ("H", "D", "HG", "DG")]
  assert got == [(1, "D", "B"), (1, "DG", "B")], got

def test_joining_needs_a_bond_in_the_conformer():
  """A residue without atoms of X and without atoms without an altloc
  joins X only where it is bonded to an atom of another residue that is
  in X: an acetate in A bonded to SG A of a CYS is not in B; a ligand of
  two residues in A, over a water in B, is not in B; the same ligand
  bonded to a blank CA of the CYS, the water of B away from it, is in B
  with its A atoms: LIG 202 through the CA, LIG 201 through LIG 202. Of
  an acetate in A bonded to OG A of a SER and in B bonded to OG B, C,
  which holds SER B (its water on CB A), takes the acetate of B."""
  cys = [atom(1, " CA", " ", "CYS", 1, 0.0),
         atom(2, " CB", " ", "CYS", 1, 1.5),
         atom(3, " SG", "A", "CYS", 1, 3.3, 0.5),
         atom(4, " SG", "B", "CYS", 1, 3.4, 0.5)]
  cys_bonds = [((1, "CA", ""), (1, "CB", "")), ((1, "CB", ""), (1, "SG", "A")),
               ((1, "CB", ""), (1, "SG", "B"))]
  h = hierarchy(cys + [
    atom(5, " C1", "A", "ACT", 101, 5.1, 0.5, record="HETATM"),
    atom(6, " C2", "A", "ACT", 101, 6.6, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, cys_bonds + [
    ((1, "SG", "A"), (101, "C1", "A")), ((101, "C1", "A"), (101, "C2", "A"))]))
  assert [n for n in found["B"] if n[0] == 101] == [], found["B"]
  assert [n for n in found["A"] if n[0] == 101] == [
    (101, "C1", "A"), (101, "C2", "A")], found["A"]
  ligand = [atom(5, " C1", "A", "LIG", 201, 20.0, 0.5, record="HETATM"),
            atom(6, " C2", "A", "LIG", 202, 21.5, 0.5, record="HETATM"),
            atom(7, " O", "B", "HOH", 203, 20.0, 0.5, record="HETATM")]
  ligand_bonds = [((201, "C1", "A"), (202, "C2", "A"))]
  h = hierarchy(cys + ligand)
  found = selections(h, bond_table(h, cys_bonds + ligand_bonds))
  assert [n for n in found["B"] if n[0] > 200] == [(203, "O", "B")], \
    found["B"]
  h = hierarchy(cys + ligand[:2] +
                [atom(7, " O", "B", "HOH", 203, 30.0, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, cys_bonds + ligand_bonds +
                                   [((1, "CA", ""), (202, "C2", "A"))]))
  assert [n for n in found["B"] if n[0] > 200] == [
    (201, "C1", "A"), (202, "C2", "A"), (203, "O", "B")], found["B"]
  h = hierarchy([atom(1, " N", " ", "SER", 1, 0.0),
                 atom(2, " CA", " ", "SER", 1, 1.5),
                 atom(3, " CB", "A", "SER", 1, 3.0, 0.4),
                 atom(4, " OG", "A", "SER", 1, 4.5, 0.4),
                 atom(5, " CB", "B", "SER", 1, 13.0, 0.4),
                 atom(6, " OG", "B", "SER", 1, 14.5, 0.4),
                 atom(7, " C", "A", "ACT", 2, 6.0, 0.4, record="HETATM"),
                 atom(8, " C", "B", "ACT", 2, 16.0, 0.4, record="HETATM"),
                 atom(9, " O", "C", "HOH", 3, 1.34, 0.2, record="HETATM")])
  found = selections(h, bond_table(h, [((1, "N", ""), (1, "CA", "")),
    ((1, "CA", ""), (1, "CB", "A")), ((1, "CB", "A"), (1, "OG", "A")),
    ((1, "CA", ""), (1, "CB", "B")), ((1, "CB", "B"), (1, "OG", "B")),
    ((1, "OG", "A"), (2, "C", "A")), ((1, "OG", "B"), (2, "C", "B"))]))
  assert [n for n in found["C"] if n[0] in (1, 2) and n[2]] == [
    (1, "CB", "B"), (1, "OG", "B"), (2, "C", "B")], found["C"]

def test_no_joining_where_x_adds_an_h():
  """An acetate in A bonded to a blank SG is not in B where B gives that
  SG more H than A (HG B). A ligand in A bonded to a blank SG without HG
  is not in B, whose water is 0.2 A from its C1, or 1.5 A from its C2,
  and is in C, which holds nothing on its site; a water of B H-bonded to
  it (its D 1.8 A from O1, or its O 1.8 A from the ligand's H1) leaves it
  in B. A LYS with its side chain in A only joins B with its atoms without
  an altloc only, where a water of B sits on its NZ. GLY
  1, in A only, joins B, a conformer through its water, through the N of
  GLY 2, which has an H in A and a D in B: B gives that N no more H than
  A."""
  h = hierarchy([atom(1, " CB", " ", "CYS", 32, 0.0),
                 atom(2, " SG", " ", "CYS", 32, 1.8),
                 atom(3, " HG", "B", "CYS", 32, 3.0, 0.4),
                 atom(4, " C1", "A", "ACT", 101, 3.6, 0.6, record="HETATM"),
                 atom(5, " C2", "A", "ACT", 101, 5.1, 0.6, record="HETATM"),
                 atom(6, " O", "B", "HOH", 201, 30.0, 0.4, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((32, "CB", ""), (32, "SG", "")), ((32, "SG", ""), (32, "HG", "B")),
    ((32, "SG", ""), (101, "C1", "A")), ((101, "C1", "A"), (101, "C2", "A"))]))
  assert found == {
    "A": [(32, "CB", ""), (32, "SG", ""), (101, "C1", "A"), (101, "C2", "A")],
    "B": [(32, "CB", ""), (32, "HG", "B"), (32, "SG", ""), (201, "O", "B")]}, \
    found
  h = hierarchy([atom(1, " CB", " ", "CYS", 1, 3.0),
                 atom(2, " SG", " ", "CYS", 1, 4.8),
                 atom(3, " C1", "A", "LIG", 2, 6.6, 0.6, record="HETATM"),
                 atom(4, " C2", "A", "LIG", 2, 8.1, 0.6, record="HETATM"),
                 atom(5, " O", "B", "HOH", 3, 6.8, 0.4, record="HETATM"),
                 atom(6, " O", "C", "HOH", 4, 30.0, 0.2, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "CB", ""), (1, "SG", "")), ((1, "SG", ""), (2, "C1", "A")),
    ((2, "C1", "A"), (2, "C2", "A"))]))
  cys = [(1, "CB", ""), (1, "SG", "")]
  lig = [(2, "C1", "A"), (2, "C2", "A")]
  assert found == {"A": cys + lig, "B": cys + [(3, "O", "B")],
                   "C": cys + lig + [(4, "O", "C")]}, found
  h = hierarchy([atom(1, " CB", " ", "CYS", 1, 3.0),
                 atom(2, " SG", " ", "CYS", 1, 4.8),
                 atom(3, " C1", "A", "LIG", 2, 6.6, 0.6, record="HETATM"),
                 atom(4, " O1", "A", "LIG", 2, 8.0, 0.6, record="HETATM"),
                 atom(5, " O", "B", "HOH", 3, 10.8, 0.4, record="HETATM"),
                 atom(6, " D1", "B", "HOH", 3, 9.8, 0.4, element="D",
                      record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "CB", ""), (1, "SG", "")), ((1, "SG", ""), (2, "C1", "A")),
    ((2, "C1", "A"), (2, "O1", "A")), ((3, "O", "B"), (3, "D1", "B"))]))
  assert found["B"] == cys + [(2, "C1", "A"), (2, "O1", "A"), (3, "D1", "B"),
                              (3, "O", "B")], found["B"]
  cys_lines = [atom(1, " CB", " ", "CYS", 1, 3.0),
               atom(2, " SG", " ", "CYS", 1, 4.8)]
  cys_pairs = [((1, "CB", ""), (1, "SG", "")), ((1, "SG", ""), (2, "C1", "A"))]
  # a water of B 1.5 A from C2
  h = hierarchy(cys_lines + [
    atom(3, " C1", "A", "LIG", 2, 6.6, 0.6, record="HETATM"),
    atom(4, " C2", "A", "LIG", 2, 8.1, 0.6, record="HETATM"),
    atom(5, " O", "B", "HOH", 3, 9.6, 0.4, record="HETATM")])
  found = selections(h, bond_table(h, cys_pairs +
                                   [((2, "C1", "A"), (2, "C2", "A"))]))
  assert [n for n in found["B"] if n[0] == 2] == [], found["B"]
  # a water of B 1.8 A from the ligand's H1 and 2.8 A from its C1
  h = hierarchy(cys_lines + [
    atom(3, " C1", "A", "LIG", 2, 6.6, 0.6, record="HETATM"),
    atom(4, " H1", "A", "LIG", 2, 7.6, 0.6, record="HETATM"),
    atom(5, " O", "B", "HOH", 3, 9.4, 0.4, record="HETATM")])
  found = selections(h, bond_table(h, cys_pairs +
                                   [((2, "C1", "A"), (2, "H1", "A"))]))
  assert [n for n in found["B"] if n[0] == 2] == [
    (2, "C1", "A"), (2, "H1", "A")], found["B"]
  h = hierarchy([atom(1, " N", " ", "LYS", 1, 0.0),
                 atom(2, " CA", " ", "LYS", 1, 1.5),
                 atom(3, " CB", " ", "LYS", 1, 3.0),
                 atom(4, " CG", "A", "LYS", 1, 4.5, 0.5),
                 atom(5, " CD", "A", "LYS", 1, 6.0, 0.5),
                 atom(6, " CE", "A", "LYS", 1, 7.5, 0.5),
                 atom(7, " NZ", "A", "LYS", 1, 9.0, 0.5),
                 atom(8, " O", "B", "HOH", 2, 9.1, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "N", ""), (1, "CA", "")), ((1, "CA", ""), (1, "CB", "")),
    ((1, "CB", ""), (1, "CG", "A")), ((1, "CG", "A"), (1, "CD", "A")),
    ((1, "CD", "A"), (1, "CE", "A")), ((1, "CE", "A"), (1, "NZ", "A"))]))
  assert found["B"] == [(1, "CA", ""), (1, "CB", ""), (1, "N", ""),
                        (2, "O", "B")], found["B"]
  h = hierarchy([atom(1, " CA", "A", "GLY", 1, -1.5, 0.5),
                 atom(2, " C", "A", "GLY", 1, 0.0, 0.5),
                 atom(3, " N", " ", "GLY", 2, 1.33),
                 atom(4, " CA", " ", "GLY", 2, 2.8),
                 atom(5, " H", "A", "GLY", 2, 2.33, 0.5),
                 atom(6, " D", "B", "GLY", 2, 2.33, 0.5, element="D"),
                 atom(7, " O", "B", "HOH", 9, 30.0, 0.5, record="HETATM")])
  found = selections(h, bond_table(h, [
    ((1, "CA", "A"), (1, "C", "A")), ((1, "C", "A"), (2, "N", "")),
    ((2, "N", ""), (2, "CA", "")), ((2, "N", ""), (2, "H", "A")),
    ((2, "N", ""), (2, "D", "B"))]))
  assert found == {
    "A": [(1, "C", "A"), (1, "CA", "A"), (2, "CA", ""), (2, "H", "A"),
          (2, "N", "")],
    "B": [(1, "C", "A"), (1, "CA", "A"), (2, "CA", ""), (2, "D", "B"),
          (2, "N", ""), (9, "O", "B")]}, found

def test_no_joining_onto_atoms_of_x():
  """A residue does not join conformer X where a non-H atom of altloc X
  lies within conformers.SAME_PLACE_DISTANCE of one of its non-H atoms:
  two ligands at one place, MIG in B and LIG in A 0.9 A apart, each
  bonded to an SG without an altloc, are each in their own conformer only
  (7LD9 1103 and 1104), and a conformer C takes LIG only, as residues
  join in the order of their first altloc; a water in A at full occupancy
  is in C but not in B, whose OD1 of an Asp it sits on (7TWJ 314). A
  residue in A whose atom is at bonding distance (1.4 A) from an atom of B
  joins B. A SER all in A and B, with a water of C on its OG in A, joins C
  with B."""
  h = hierarchy([atom(1, " CB", " ", "CYS", 32, 0.0),
                 atom(2, " SG", " ", "CYS", 32, 1.8),
                 atom(3, " C1", "B", "MIG", 39, 4.5, 0.5, record="HETATM"),
                 atom(4, " C2", "B", "MIG", 39, 6.0, 0.5, record="HETATM"),
                 atom(5, " C1", "A", "LIG", 40, 3.6, 0.5, record="HETATM"),
                 atom(6, " C2", "A", "LIG", 40, 5.1, 0.5, record="HETATM"),
                 atom(7, " O", "C", "HOH", 50, 30.0, 0.3, record="HETATM")])
  got = selections(h, bond_table(h, [
    ((32, "CB", ""), (32, "SG", "")), ((32, "SG", ""), (40, "C1", "A")),
    ((40, "C1", "A"), (40, "C2", "A")), ((32, "SG", ""), (39, "C1", "B")),
    ((39, "C1", "B"), (39, "C2", "B"))]))
  cys = [(32, "CB", ""), (32, "SG", "")]
  assert got == {"A": cys + [(40, "C1", "A"), (40, "C2", "A")],
                 "B": cys + [(39, "C1", "B"), (39, "C2", "B")],
                 "C": cys + [(40, "C1", "A"), (40, "C2", "A"),
                             (50, "O", "C")]}, got
  h = hierarchy([atom(1, " CB", " ", "ASP", 5, 0.0),
                 atom(2, " CG", " ", "ASP", 5, 1.5),
                 atom(3, " OD1", "A", "ASP", 5, 2.7, 0.5),
                 atom(4, " OD1", "B", "ASP", 5, 4.0, 0.5),
                 atom(5, " O", "A", "HOH", 9, 4.3, 1.0, record="HETATM"),
                 atom(6, " O", "C", "HOH", 10, 30.0, 0.3, record="HETATM")])
  got = selections(h, bond_table(h, [
    ((5, "CB", ""), (5, "CG", "")), ((5, "CG", ""), (5, "OD1", "A")),
    ((5, "CG", ""), (5, "OD1", "B"))]))
  water = (9, "O", "A")
  assert [water in got[a] for a in "ABC"] == [True, False, True], got
  # only atoms of the residue's own MODEL keep it out: LIG in A, bonded to
  # an SG without an altloc, is in B in MODEL 1, not in MODEL 2 with a
  # water of B 1.5 A from it, nor in MODEL 3 with MIG in B at its place
  others = [[], [atom(5, " O", "B", "HOH", 50, 6.6, 0.5, record="HETATM")],
            [atom(5, " C1", "B", "MIG", 39, 4.5, 0.5, record="HETATM")]]
  lines = []
  for k, other in enumerate(others):
    lines += ["MODEL     %4d" % (k + 1), atom(1, " CB", " ", "CYS", 32, 0.0),
              atom(2, " SG", " ", "CYS", 32, 1.8),
              atom(3, " C1", "A", "LIG", 40, 3.6, 0.5, record="HETATM"),
              atom(4, " C2", "A", "LIG", 40, 5.1, 0.5, record="HETATM")]
    lines += other + ["ENDMDL"]
  h = hierarchy(lines)
  bonded = {}
  offset = 0
  for model in h.models():
    for i, j in ((0, 1), (1, 2), (2, 3)):
      for k, l in ((i, j), (j, i)):
        if offset + k not in bonded:
          bonded[offset + k] = set()
        bonded[offset + k].add(offset + l)
    offset += model.atoms_size()
  got = dict(conformers.conformer_selections(h, bonded))
  in_b = [got["B"][model.atoms()[2].i_seq] for model in h.models()]
  assert in_b == [True, False, False], in_b
  lines = [atom(1, " C", " ", "GLY", 1, -1.5)]
  for k, altloc in enumerate("AB"):
    lines += [atom(2 + 4 * k, " N", altloc, "SER", 2, 0.0, 0.5),
              atom(3 + 4 * k, " CA", altloc, "SER", 2, 1.5, 0.5),
              atom(4 + 4 * k, " C", altloc, "SER", 2, 3.0, 0.5),
              atom(5 + 4 * k, " OG", altloc, "SER", 2, 10.0 + 10 * k, 0.5)]
  lines += [atom(10, " N", " ", "GLY", 3, 4.5),
            atom(11, " O", "C", "HOH", 4, 10.3, 0.3, record="HETATM")]
  h = hierarchy(lines)
  pairs = []
  for altloc in "AB":
    pairs += [((1, "C", ""), (2, "N", altloc)), ((2, "C", altloc), (3, "N", "")),
              ((2, "N", altloc), (2, "CA", altloc)),
              ((2, "CA", altloc), (2, "C", altloc)),
              ((2, "CA", altloc), (2, "OG", altloc))]
  got = selections(h, bond_table(h, pairs))
  assert [n for n in got["C"] if n[0] == 2] == [(2, "C", "B"), (2, "CA", "B"),
    (2, "N", "B"), (2, "OG", "B")], got["C"]
  h = hierarchy([atom(1, " C", "B", "ALA", 2, 0.0, 0.5),
                 atom(2, " CA", "B", "ALA", 2, -1.5, 0.5),
                 atom(3, " N", "A", "ALA", 3, 1.4, 0.5),
                 atom(4, " CA", "A", "ALA", 3, 2.9, 0.5),
                 atom(5, " N", " ", "GLY", 4, 4.3)])
  got = selections(h, bond_table(h, [
    ((2, "CA", "B"), (2, "C", "B")), ((2, "C", "B"), (3, "N", "A")),
    ((3, "N", "A"), (3, "CA", "A")), ((3, "CA", "A"), (4, "N", ""))]))
  assert (3, "N", "A") in got["B"], got["B"]

# SER 1 with its CB in A, B and C: the conformers of the two tests below
ser_abc = [atom(1, " N", " ", "SER", 1, 0.0),
           atom(2, " CA", " ", "SER", 1, 1.5),
           atom(3, " CB", "A", "SER", 1, 3.0, 0.4),
           atom(4, " CB", "B", "SER", 1, 3.1, 0.4),
           atom(5, " CB", "C", "SER", 1, 3.2, 0.2)]

def test_no_joining_through_atoms_kept_out():
  """No residue joins a conformer through an atom without an altloc that
  its residue keeps out of it (rule 2): an ethanol in A only, bonded to the
  OXT that an acetate in A and B at 0.4 shares, is in B and stays out of C;
  with the acetate in B and C and the ethanol in B, it stays out of A and
  is in C. Of two ligands at one place, LG1 in A on the OXT of one such
  acetate and LG2 in B on that of another, C holds neither."""
  for first, second, out in (("A", "B", "C"), ("B", "C", "A")):
    h = hierarchy(ser_abc + [
      atom(6, " OXT", " ", "ACT", 2, 18.8, 0.4, record="HETATM"),
      atom(7, " C", first, "ACT", 2, 20.0, 0.4, record="HETATM"),
      atom(8, " O", first, "ACT", 2, 21.2, 0.4, record="HETATM"),
      atom(9, " C", second, "ACT", 2, 20.1, 0.4, record="HETATM"),
      atom(10, " O", second, "ACT", 2, 21.3, 0.4, record="HETATM"),
      atom(11, " C1", first, "EOH", 3, 17.4, 0.4, record="HETATM"),
      atom(12, " O1", first, "EOH", 3, 16.0, 0.4, record="HETATM")])
    got = selections(h, bond_table(h, [
      ((2, "C", first), (2, "O", first)), ((2, "C", first), (2, "OXT", "")),
      ((2, "C", second), (2, "O", second)),
      ((2, "C", second), (2, "OXT", "")),
      ((3, "C1", first), (3, "O1", first)),
      ((3, "C1", first), (2, "OXT", ""))]))
    assert [n for n in got[out] if n[0] > 1] == [], got[out]
    assert [n for n in got[second] if n[0] > 1] == [
      (2, "C", second), (2, "O", second), (2, "OXT", ""),
      (3, "C1", first), (3, "O1", first)], got[second]
  # LG1 joins C through the OXT of acetate 2, kept out; without it LG2
  # joins through that of acetate 3, kept out too
  lines = [atom(10, " C1", "A", "LG1", 4, 30.0, 0.4, record="HETATM"),
           atom(11, " C1", "B", "LG2", 5, 30.3, 0.4, record="HETATM")]
  pairs = [((4, "C1", "A"), (2, "OXT", "")), ((5, "C1", "B"), (3, "OXT", ""))]
  for resseq, x in ((2, 18.8), (3, 38.8)):
    lines += [
      atom(20, " OXT", " ", "ACT", resseq, x, 0.4, record="HETATM"),
      atom(21, " C", "A", "ACT", resseq, x + 1.2, 0.4, record="HETATM"),
      atom(22, " C", "B", "ACT", resseq, x + 1.3, 0.4, record="HETATM")]
    pairs += [((resseq, "OXT", ""), (resseq, "C", "A")),
              ((resseq, "OXT", ""), (resseq, "C", "B"))]
  h = hierarchy(ser_abc + lines)
  got = selections(h, bond_table(h, pairs))["C"]
  assert [n for n in got if n[0] > 1] == [], got

def test_joining_through_atoms_of_residues_that_join():
  """An atom without an altloc of a residue that joins a conformer counts
  for rule 2(d): an acetate in A on the C1, at 0.3, of a LIG in A and B
  that joins C is in C, and the water whose A site is 0.5 A from it joins C
  with its B site, wherever the water is listed. Where a residue has joined
  through such an atom and the atom is then kept out, it counts once its
  residue has joined: ethanol 3 in A at the place of acetate 2 in B and C,
  bonded to its OXT, stays out of D, which the acetate, bonded to a LIG
  without an altloc, joins; ethanol 4 in A on that OXT joins D after the
  acetate, whichever of ethanol 3 and the acetate is listed first."""
  act = [atom(6, " C1", "A", "ACT", 4, 10.0, 0.5, record="HETATM"),
         atom(7, " C2", "A", "ACT", 4, 11.5, 0.5, record="HETATM")]
  lig = [atom(8, " C1", " ", "LIG", 5, 8.5, 0.3, record="HETATM"),
         atom(9, " C2", "A", "LIG", 5, 7.0, 0.5, record="HETATM"),
         atom(10, " C2", "B", "LIG", 5, 6.9, 0.5, record="HETATM")]
  hoh = [atom(11, " O", "A", "HOH", 6, 12.0, 0.5, record="HETATM"),
         atom(12, " O", "B", "HOH", 6, 20.0, 0.5, record="HETATM")]
  for listed in (ser_abc + act + lig + hoh, ser_abc + act + hoh + lig):
    h = hierarchy(listed)
    got = selections(h, bond_table(h, [
      ((4, "C1", "A"), (4, "C2", "A")), ((4, "C1", "A"), (5, "C1", "")),
      ((5, "C1", ""), (5, "C2", "A")), ((5, "C1", ""), (5, "C2", "B"))]))
    assert [n for n in got["C"] if n[0] > 1] == [
      (4, "C1", "A"), (4, "C2", "A"), (5, "C1", ""), (5, "C2", "A"),
      (6, "O", "B")], got["C"]
  act = [atom(1, " OXT", " ", "ACT", 2, 18.8, 0.4, record="HETATM"),
         atom(2, " C", "B", "ACT", 2, 20.0, 0.4, record="HETATM"),
         atom(3, " O", "B", "ACT", 2, 21.2, 0.4, record="HETATM"),
         atom(4, " C", "C", "ACT", 2, 20.1, 0.4, record="HETATM"),
         atom(5, " O", "C", "ACT", 2, 21.3, 0.4, record="HETATM")]
  eoh = [atom(6, " C1", "A", "EOH", 3, 20.4, 0.2, record="HETATM"),
         atom(7, " O1", "A", "EOH", 3, 21.6, 0.2, record="HETATM")]
  rest = [atom(8, " C1", "A", "EOH", 4, 17.4, 0.2, record="HETATM"),
          atom(9, " O1", "A", "EOH", 4, 16.0, 0.2, record="HETATM"),
          atom(10, " C1", " ", "LIG", 5, 22.6, record="HETATM"),
          atom(11, " O", "D", "HOH", 9, 60.0, 0.2, record="HETATM")]
  pairs = [((2, "OXT", ""), (2, "C", "B")), ((2, "OXT", ""), (2, "C", "C")),
           ((2, "C", "B"), (2, "O", "B")), ((2, "C", "C"), (2, "O", "C")),
           ((3, "C1", "A"), (3, "O1", "A")), ((3, "C1", "A"), (2, "OXT", "")),
           ((4, "C1", "A"), (4, "O1", "A")), ((4, "C1", "A"), (2, "OXT", "")),
           ((5, "C1", ""), (2, "O", "B")), ((5, "C1", ""), (2, "O", "C"))]
  for listed in (eoh + act + rest, act + eoh + rest):
    h = hierarchy(listed)
    got = selections(h, bond_table(h, pairs))["D"]
    assert got == [(2, "C", "B"), (2, "O", "B"), (2, "OXT", ""),
                   (4, "C1", "A"), (4, "O1", "A"), (5, "C1", ""),
                   (9, "O", "D")], got

def test_no_joining_through_atoms_rule_1_leaves_out():
  """No residue joins a conformer through an atom without an altloc that
  rule 1 leaves out of it once residues have joined: LEU 25 without an
  altloc but its CG in B, ILE 25 in A with its CB 1.5 A from that of LEU,
  and a water in C; an acetate in B bonded to the CB of LEU stays out of C,
  which ILE joins, and so does one in A listed before the residue, which
  would join C before ILE does. Such an atom counts where its residue does
  not join after all: LEU at 0.5, ILE in A at 0.3, which joins C only
  through the OXT that an acetate keeps out of C, and ILE in B at the place
  of LEU; an ethanol in A bonded to the CB of LEU is in C, with LEU. Where
  that ILE in A is bonded to the ethanol instead, it joins C through the
  ethanol, and C holds ILE and the ethanol."""
  lines = [atom(1, " N", " ", "LEU", 25, 0.0),
           atom(2, " CA", " ", "LEU", 25, 1.5),
           atom(3, " C", " ", "LEU", 25, 3.0),
           atom(4, " CB", " ", "LEU", 25, -1.5),
           atom(5, " CG", "B", "LEU", 25, -3.0, 0.5),
           atom(6, " CB", "A", "ILE", 25, -3.0, 0.5),
           atom(7, " CG1", "A", "ILE", 25, -4.5, 0.5),
           atom(8, " O", "C", "HOH", 99, 30.0, 0.3, record="HETATM")]
  pairs = [((25, "N", ""), (25, "CA", "")), ((25, "CA", ""), (25, "C", "")),
           ((25, "CA", ""), (25, "CB", "")), ((25, "CB", ""), (25, "CG", "B")),
           ((25, "CA", ""), (25, "CB", "A")),
           ((25, "CB", "A"), (25, "CG1", "A"))]
  for act in "BA":
    acetate = [atom(9, " C1", act, "ACT", 30, 10.0, 0.5, record="HETATM"),
               atom(10, " C2", act, "ACT", 30, 11.5, 0.5, record="HETATM")]
    listed = lines + acetate
    if act == "A":
      listed = acetate + lines
    h = hierarchy(listed)
    got = selections(h, bond_table(h, pairs + [
      ((30, "C1", act), (30, "C2", act)), ((30, "C1", act), (25, "CB", ""))]))
    assert got["C"] == [(25, "C", ""), (25, "CA", ""), (25, "CB", "A"),
      (25, "CG1", "A"), (25, "N", ""), (99, "O", "C")], (act, got["C"])
  lines = [atom(1, " N", " ", "LEU", 25, 0.0, 0.5),
           atom(2, " CA", " ", "LEU", 25, 1.5, 0.5),
           atom(3, " C", " ", "LEU", 25, 3.0, 0.5),
           atom(4, " CB", " ", "LEU", 25, -1.5, 0.5),
           atom(5, " CB", "A", "ILE", 25, -3.0, 0.3),
           atom(6, " CG1", "A", "ILE", 25, -4.5, 0.3),
           atom(7, " CB", "B", "ILE", 25, -1.0, 0.3),
           atom(8, " CG1", "B", "ILE", 25, 5.0, 0.3),
           atom(9, " OXT", " ", "ACT", 2, 10.0, 0.4, record="HETATM"),
           atom(10, " C", "A", "ACT", 2, 11.2, 0.4, record="HETATM"),
           atom(11, " C", "B", "ACT", 2, 11.3, 0.4, record="HETATM"),
           atom(12, " C1", "A", "EOH", 3, 20.0, 0.5, record="HETATM"),
           atom(13, " O1", "A", "EOH", 3, 21.4, 0.5, record="HETATM"),
           atom(14, " O", "C", "HOH", 99, 50.0, 0.3, record="HETATM")]
  pairs = [((25, "N", ""), (25, "CA", "")), ((25, "CA", ""), (25, "C", "")),
           ((25, "CA", ""), (25, "CB", "")), ((25, "CA", ""), (25, "CB", "A")),
           ((25, "CB", "A"), (25, "CG1", "A")),
           ((25, "CA", ""), (25, "CB", "B")),
           ((25, "CB", "B"), (25, "CG1", "B")),
           ((2, "OXT", ""), (2, "C", "A")), ((2, "OXT", ""), (2, "C", "B")),
           ((3, "C1", "A"), (3, "O1", "A")), ((3, "C1", "A"), (25, "CB", ""))]
  h = hierarchy(lines)
  for other, held in (((2, "OXT", ""), [(25, "CB", "")]),
                      ((3, "O1", "A"), [(25, "CB", "A"), (25, "CG1", "A")])):
    got = selections(h, bond_table(h, pairs + [((25, "CG1", "A"), other)]))
    assert got["C"] == [(3, "C1", "A"), (3, "O1", "A"), (25, "C", ""),
      (25, "CA", "")] + held + [(25, "N", ""), (99, "O", "C")], got["C"]

def single_conformers(h, pairs):
  """{altloc: (selection, hierarchy of the conformer)}: the selected atoms
  of h with their altlocs cleared; pairs as bond_table takes them."""
  result = {}
  bonded = bond_table(h, pairs)
  residue_of = conformers.residue_indices(h, bonded)
  for altloc, selection in conformers.conformer_selections(h, bonded):
    single = h.select(selection, copy_atoms=True)
    single.atoms().reset_i_seq()
    conformers.clear_altlocs(single, residue_of.select(selection))
    result[altloc] = (selection, single)
  return result

def residue_groups(h):
  """(chain id, resseq, [(altloc, resname, atom names)]) per residue
  group."""
  result = []
  for chain in h.chains():
    for rg in chain.residue_groups():
      groups = []
      for ag in rg.atom_groups():
        groups.append((ag.altloc, ag.resname,
                       [a.name.strip() for a in ag.atoms()]))
      result.append((chain.id, rg.resseq_as_int(), groups))
  return result

def test_single_conformer_atoms():
  """The hierarchy of a conformer has its atoms in their order in the
  model, with their coordinates and occupancies, and no altlocs: one
  atom group per residue group. joined_residues names the residues that
  join conformer C with heavy atoms of altloc A (SER 1, the acetate), not
  GLY 2, whose H of A C takes by rule 4."""
  h = hierarchy(model_lines)
  for altloc, (selection, single) in single_conformers(h,
      model_bonds).items():
    assert list(single.altloc_indices().keys()) == [""], altloc
    original = h.atoms().select(selection)
    assert [a.name for a in single.atoms()] == \
      [a.name for a in original], altloc
    assert list(single.atoms().extract_occ()) == \
      list(original.extract_occ()), altloc
    assert single.atoms().extract_xyz().as_double().all_eq(
      original.extract_xyz().as_double()), altloc
  selection, single = single_conformers(h, model_bonds)["C"]
  assert residue_groups(single) == [
    ("A", 1, [("", "SER", ["N", "CA", "CB", "OG"])]),
    ("A", 2, [("", "GLY", ["N", "CA", "C", "O", "H"])]),
    ("A", 3, [("", "ACT", ["C1", "C2"])]),
    ("A", 201, [("", "HOH", ["O"])])], residue_groups(single)
  joined = conformers.joined_residues(h, "C", selection)
  assert joined == ["SER A 1", "ACT A 3"], joined

def test_single_conformer_residue_names():
  """Residue groups of one residue that come out next to each other become
  one, named by its first selected atom group with an altloc that holds a
  non-H atom: SER in conformer B of 1ejg residue 22, sharing the blank N;
  PRO in C, the blank N in a SER residue group, the water of chain B in its
  chain; SER in B also after a residue with altlocs (SER 1). LYS 1 and the
  LIG 1 bonded to it, two residues, stay two residue groups; a residue group
  that holds three residues of conformer A (LIG, a water and a Na+, each in
  altloc A) becomes three, the atoms in their order. The residues are those
  of the model: the LIG 1 in A, bonded to a LYS 1 with its CB in A and B,
  stays apart in conformer B too, and NAG 401 (C2 without an altloc, C1 in
  A) with NDG 401 (C1 in B) is one residue in B, NDG."""
  h = hierarchy(two_residue_groups)
  found = single_conformers(h, two_residue_groups_bonds)
  assert residue_groups(found["A"][1]) == [
    ("A", 22, [("", "PRO", ["N", "CA", "CB"])])], \
    residue_groups(found["A"][1])
  assert residue_groups(found["B"][1]) == [
    ("A", 22, [("", "SER", ["N", "CA", "CB", "OG"])])], \
    residue_groups(found["B"][1])
  lines = [two_residue_groups[0].replace("PRO", "SER")]
  lines += two_residue_groups[3:] + two_residue_groups[1:3]
  lines.append(atom(7, " O", "C", "HOH", 9, 30.0, 0.3, record="HETATM",
                    chain="B"))
  h = hierarchy(lines)
  found = single_conformers(h, two_residue_groups_bonds)
  assert residue_groups(found["C"][1]) == [
    ("A", 22, [("", "PRO", ["N", "CA", "CB"])]),
    ("B", 9, [("", "HOH", ["O"])])], residue_groups(found["C"][1])
  chains = [c.id for c in found["A"][1].chains()]
  assert chains == ["A"], chains
  h = hierarchy(model_lines[:6] + two_residue_groups)
  bonds = [b for b in model_bonds if b[0][0] == 1 and b[1][0] == 1]
  single = single_conformers(h, bonds + two_residue_groups_bonds)["B"][1]
  names = [(rg.resseq_as_int(), rg.atom_groups()[0].resname)
           for rg in single.residue_groups()]
  assert names == [(1, "SER"), (22, "SER")], names
  h = hierarchy(lys_lig)
  single = single_conformers(h, lys_lig_bonds)["A"][1]
  assert residue_groups(single) == [
    ("A", 1, [("", "LYS", ["N", "CA", "NZ"])]),
    ("A", 1, [("", "LIG", ["C1"])])], residue_groups(single)
  h = hierarchy(lys_lig[:4] + [
    atom(6, " O", "A", "HOH", 1, 20.0, 0.5, record="HETATM"),
    atom(7, "NA", "A", " NA", 1, 30.0, 0.5, "NA", "HETATM")])
  names = []
  for chain_id, resseq, groups in residue_groups(h):
    names.append([resname for altloc, resname, atom_names in groups])
  assert names == [["LYS"], ["LIG", "HOH", " NA"]], residue_groups(h)
  single = single_conformers(h, lys_lig_bonds[:2])["A"][1]
  assert residue_groups(single) == [
    ("A", 1, [("", "LYS", ["N", "CA", "NZ"])]),
    ("A", 1, [("", "LIG", ["C1"])]),
    ("A", 1, [("", "HOH", ["O"])]),
    ("A", 1, [("", " NA", ["NA"])])], residue_groups(single)
  # the residues of a conformer are those of the model, also where the
  # conformer holds a residue in another altloc (LIG 1 in B) or not the
  # atoms that join a residue in the model (C1 A of NAG 401 in B)
  h = hierarchy(lys_lig[:2] + [
    atom(3, " CB", "A", "LYS", 1, 3.0, 0.5),
    atom(4, " CB", "B", "LYS", 1, 3.1, 0.5)] + lys_lig[2:4])
  found = single_conformers(h, lys_lig_bonds[:2] + [
    ((1, "CA", ""), (1, "CB", "A")), ((1, "CA", ""), (1, "CB", "B"))])
  for altloc in ("A", "B"):
    assert residue_groups(found[altloc][1]) == [
      ("A", 1, [("", "LYS", ["N", "CA", "NZ", "CB"])]),
      ("A", 1, [("", "LIG", ["C1"])])], residue_groups(found[altloc][1])
  h = hierarchy([
    atom(1, " C2", " ", "NAG", 401, 0.0, record="HETATM"),
    atom(2, " C1", "A", "NAG", 401, 1.5, 0.5, record="HETATM"),
    atom(3, " C1", "B", "NDG", 401, 1.6, 0.5, record="HETATM")])
  single = single_conformers(h, [((401, "C2", ""), (401, "C1", "A")),
                                 ((401, "C2", ""), (401, "C1", "B"))])["B"][1]
  assert residue_groups(single) == [
    ("A", 401, [("", "NDG", ["C2", "C1"])])], residue_groups(single)

def test_single_conformer_h_only_atom_group():
  """An atom group with only an H names a residue only where none of its
  atom groups holds a non-H atom: SER 22 in B, which takes the H in A of ALA
  22 on their N without an altloc, stays SER, also where N and CA have no
  altloc and that H is at 0.5; CYS 249 without an altloc, with the H in A of
  CSO 249 on its N, stays CYS in B, the CSO listed before it or after it."""
  # an atom group that gives a conformer only an H does not name it: ALA 22
  # in A and SER 22 in B on an N without an altloc, whose H, in A at full
  # occupancy, B takes
  lines = [atom(1, " C", " ", "GLY", 21, -1.3),
           atom(2, " N", " ", "ALA", 22, 0.0),
           atom(3, " CA", "A", "ALA", 22, 1.5, 0.5),
           atom(4, " CB", "A", "ALA", 22, 3.0, 0.5),
           atom(5, " H", "A", "ALA", 22, -0.9),
           atom(6, " CA", "B", "SER", 22, 1.6, 0.5),
           atom(7, " CB", "B", "SER", 22, 3.1, 0.5),
           atom(8, " OG", "B", "SER", 22, 4.6, 0.5)]
  pairs = [((21, "C", ""), (22, "N", "")), ((22, "N", ""), (22, "H", "A")),
           ((22, "CB", "B"), (22, "OG", "B"))]
  for altloc in "AB":
    pairs += [((22, "N", ""), (22, "CA", altloc)),
              ((22, "CA", altloc), (22, "CB", altloc))]
  found = single_conformers(hierarchy(lines), pairs)
  assert residue_groups(found["A"][1])[1] == (
    "A", 22, [("", "ALA", ["N", "CA", "CB", "H"])]), \
    residue_groups(found["A"][1])
  assert residue_groups(found["B"][1])[1] == (
    "A", 22, [("", "SER", ["N", "H", "CA", "CB", "OG"])]), \
    residue_groups(found["B"][1])
  # also with SER listed before ALA, and with the H of ALA listed first,
  # then SER, and the N last
  h_first = lines[:1] + lines[4:5] + lines[5:] + lines[2:4] + lines[1:2]
  for listed in (lines[:2] + lines[5:] + lines[2:5], h_first):
    found = single_conformers(hierarchy(listed), pairs)
    names = [(rg.resseq_as_int(), rg.atom_groups()[0].resname)
             for rg in found["B"][1].residue_groups()]
    assert names == [(21, "GLY"), (22, "SER")], names
  # with N and CA without an altloc, B takes the H in A at 0.5 too
  lines = lines[:2] + [atom(3, " CA", " ", "ALA", 22, 1.5),
                       atom(4, " CB", "A", "ALA", 22, 3.0, 0.5),
                       atom(5, " H", "A", "ALA", 22, -0.9, 0.5),
                       atom(6, " CB", "B", "SER", 22, 3.1, 0.5),
                       atom(7, " OG", "B", "SER", 22, 4.6, 0.5)]
  pairs = [((21, "C", ""), (22, "N", "")), ((22, "N", ""), (22, "CA", "")),
           ((22, "N", ""), (22, "H", "A")), ((22, "CA", ""), (22, "CB", "A")),
           ((22, "CA", ""), (22, "CB", "B")),
           ((22, "CB", "B"), (22, "OG", "B"))]
  for listed in (lines, lines[:3] + lines[5:] + lines[3:5]):
    found = single_conformers(hierarchy(listed), pairs)
    groups = residue_groups(found["B"][1])[1]
    assert groups[:2] == ("A", 22) and groups[2][0][1] == "SER", groups
    assert sorted(groups[2][0][2]) == ["CA", "CB", "H", "N", "OG"], groups
  # an atom group that gives only an H does not name a residue when it
  # comes first either: CSO 249 in A, with an H on the N of CYS 249 without
  # an altloc, listed before the CYS or after it; B holds CYS with that H
  cso = [atom(1, " H", "A", "CSO", 249, -0.9, 0.5, record="HETATM"),
         atom(2, " CB", "A", "CSO", 249, 5.6, 0.5, record="HETATM"),
         atom(3, " SG", "A", "CSO", 249, 7.4, 0.5, record="HETATM"),
         atom(4, " OD", "A", "CSO", 249, 9.0, 0.5, record="HETATM")]
  cys = [atom(5, " N", " ", "CYS", 249, 0.0),
         atom(6, " CA", " ", "CYS", 249, 1.4),
         atom(7, " CB", " ", "CYS", 249, 5.7),
         atom(8, " SG", " ", "CYS", 249, 7.5)]
  ser = [atom(9, " CA", "A", "SER", 300, 30.0, 0.5),
         atom(10, " CA", "B", "SER", 300, 31.0, 0.5)]
  pairs = [((249, "N", ""), (249, "CA", "")),
           ((249, "CA", ""), (249, "CB", "")),
           ((249, "CB", ""), (249, "SG", "")),
           ((249, "N", ""), (249, "H", "A")),
           ((249, "CA", ""), (249, "CB", "A")),
           ((249, "CB", "A"), (249, "SG", "A")),
           ((249, "SG", "A"), (249, "OD", "A"))]
  for listed in (cso + cys + ser, cys + cso + ser):
    found = single_conformers(hierarchy(listed), pairs)
    groups = residue_groups(found["B"][1])[0]
    assert groups[:2] == ("A", 249) and groups[2][0][1] == "CYS", groups
    assert sorted(groups[2][0][2]) == ["CA", "CB", "H", "N", "SG"], groups

def test_single_conformer_layout():
  """A residue in two places, with a residue of the conformer between,
  stays in two residue groups; residue groups keep their insertion codes
  and link_to_previous, also those split from one. ALA 1 (CB in A) and
  ACE 1 (CH3 in B) read from mmCIF, the atom groups of the two alternating
  in one residue group: each run gets a residue group, no atom moves. A
  residue whose atom group with an altloc comes before the one without
  takes the name of the first: SER, not PRO."""
  h = hierarchy(split_lines)
  single = single_conformers(h, split_bonds)["B"][1]
  assert residue_groups(single) == [
    ("A", 1, [("", "SER", ["N", "CA"])]),
    ("A", 2, [("", "GLY", ["N", "CA", "C", "O"])]),
    ("A", 1, [("", "SER", ["CB", "OG"])])], residue_groups(single)
  h = hierarchy(insertion)
  single = single_conformers(h, insertion_bonds)["B"][1]
  assert [(rg.resseq_as_int(), rg.icode, rg.atom_groups()[0].resname)
          for rg in single.residue_groups()] == [
    (52, " ", "SER"), (52, "A", "ALA")], residue_groups(single)
  # a residue group of SER 52A in A and B and a water 52A in C, split
  h = hierarchy([atom(1, " N", "A", "SER", 52, 0.0, 0.5, icode="A"),
                 atom(2, " CA", "A", "SER", 52, 1.5, 0.5, icode="A"),
                 atom(3, " N", "B", "SER", 52, 0.1, 0.5, icode="A"),
                 atom(4, " CA", "B", "SER", 52, 1.6, 0.5, icode="A"),
                 atom(5, " O", "C", "HOH", 52, 20.0, 0.3, record="HETATM",
                      icode="A")])
  assert len(h.only_chain().residue_groups()) == 1, residue_groups(h)
  bonded = bond_table(h, [((52, "N", "A"), (52, "CA", "A")),
                          ((52, "N", "B"), (52, "CA", "B"))])
  selection = dict(conformers.conformer_selections(h, bonded))["C"]
  # with a chain break before the residue group split, or without
  for link in (False, True):
    single = h.select(selection, copy_atoms=True)
    single.atoms().reset_i_seq()
    single.only_chain().residue_groups()[0].link_to_previous = link
    conformers.clear_altlocs(single,
      conformers.residue_indices(h, bonded).select(selection))
    assert [(rg.resseq_as_int(), rg.icode, rg.atom_groups()[0].resname,
             rg.link_to_previous) for rg in single.residue_groups()] == [
      (52, "A", "SER", link), (52, "A", "HOH", link)], residue_groups(single)
  h = hierarchy([atom(1, " N", " ", "ALA", 1, 0.0),
                 atom(2, " CA", " ", "ALA", 1, 1.5),
                 atom(3, " C", " ", "ACE", 1, -1.3),
                 atom(4, " O", " ", "ACE", 1, -2.5),
                 atom(5, " CB", "A", "ALA", 1, 2.0, 0.5),
                 atom(6, " CH3", "B", "ACE", 1, -4.0, 0.5)])
  h = iotbx.pdb.input(source_info=None,
    lines=h.as_mmcif_string()).construct_hierarchy()
  assert [[(ag.resname, ag.altloc) for ag in rg.atom_groups()]
          for rg in h.residue_groups()] == [[("ALA", "")],
    [("ACE", ""), ("ALA", "A"), ("ACE", "B")]], residue_groups(h)
  pairs = [((1, "N", ""), (1, "CA", "")), ((1, "CA", ""), (1, "CB", "A")),
           ((1, "C", ""), (1, "O", "")), ((1, "C", ""), (1, "CH3", "B")),
           ((1, "C", ""), (1, "N", ""))]
  selection, single = single_conformers(h, pairs)["A"]
  assert residue_groups(single) == [
    ("A", 1, [("", "ALA", ["N", "CA"])]),
    ("A", 1, [("", "ACE", ["C", "O"])]),
    ("A", 1, [("", "ALA", ["CB"])]),
    ("A", 1, [("", "ACE", ["CH3"])])], residue_groups(single)
  assert [a.name for a in single.atoms()] == [
    a.name for a in h.select(selection).atoms()]
  h = hierarchy([atom(1, " CA", "B", "SER", 22, 1.6, 0.5),
                 atom(2, " N", " ", "PRO", 22, 0.0),
                 atom(3, " CA", "A", "PRO", 22, 1.5, 0.5)])
  pairs = [((22, "N", ""), (22, "CA", "A")), ((22, "N", ""), (22, "CA", "B"))]
  single = single_conformers(h, pairs)["B"][1]
  assert residue_groups(single) == [
    ("A", 22, [("", "SER", ["CA", "N"])])], residue_groups(single)

def test_same_number_unbonded():
  """ASP 1 and a water numbered 1, in altloc B, stay two residues; ASP 1
  joins conformer B with its side chain of altloc A. Waters numbered 1 in
  chains A (altloc A) and B (altloc B) are two residues, each at 0.5,
  and stay out of conformer C. SER 5, all in A and B, and a water 5 in C
  stay two residues: C holds SER 5 of A, bonded to GLY 4 and GLY 6."""
  h = hierarchy([atom(1, " N", " ", "ASP", 1, 0.0),
                 atom(2, " CA", " ", "ASP", 1, 1.5),
                 atom(3, " CB", "A", "ASP", 1, 3.0, 0.5),
                 atom(4, " O", "B", "HOH", 1, 9.0, 0.5, record="HETATM")])
  single = single_conformers(h, [((1, "N", ""), (1, "CA", "")),
                                 ((1, "CA", ""), (1, "CB", "A"))])["B"][1]
  assert residue_groups(single) == [
    ("A", 1, [("", "ASP", ["N", "CA", "CB"])]),
    ("A", 1, [("", "HOH", ["O"])])], residue_groups(single)
  h = hierarchy([
    atom(1, " O", "A", "HOH", 1, 0.0, 0.5, record="HETATM", chain="A"),
    atom(2, " O", "B", "HOH", 1, 5.0, 0.5, record="HETATM", chain="B"),
    atom(3, " O", "C", "HOH", 2, 10.0, 0.5, record="HETATM", chain="B")])
  got = selections(h, {})["C"]
  assert got == [(2, "O", "C")], got
  h = hierarchy([atom(1, " C", " ", "GLY", 4, 0.0),
                 atom(2, " N", "A", "SER", 5, 1.3, 0.5),
                 atom(3, " C", "A", "SER", 5, 2.6, 0.5),
                 atom(4, " N", "B", "SER", 5, 1.4, 0.5),
                 atom(5, " C", "B", "SER", 5, 2.7, 0.5),
                 atom(6, " N", " ", "GLY", 6, 4.0),
                 atom(7, " O", "C", "HOH", 5, 9.0, 0.3, record="HETATM")])
  got = selections(h, bond_table(h, [
    ((4, "C", ""), (5, "N", "A")), ((4, "C", ""), (5, "N", "B")),
    ((5, "N", "A"), (5, "C", "A")), ((5, "N", "B"), (5, "C", "B")),
    ((5, "C", "A"), (6, "N", "")), ((5, "C", "B"), (6, "N", ""))]))["C"]
  assert got == [(4, "C", ""), (5, "C", "A"), (5, "N", "A"), (5, "O", "C"),
                 (6, "N", "")], got

if __name__ == "__main__":
  test_without_altlocs()
  test_conformers()
  test_conformer_altlocs()
  test_linked_atoms()
  test_full_occupancy()
  test_alternatives_at_one_place()
  test_atoms_shared_by_completion()
  test_h_sites()
  test_h_sites_of_a_residue()
  test_h_sites_beside_altlocs()
  test_h_neighbour_copies()
  test_h_partner_state()
  test_h_parent_distance()
  test_residue_under_two_names()
  test_cys_and_cso_of_one_number()
  test_two_names_at_one_place()
  test_two_sites_of_one_number()
  test_two_names_in_any_layout()
  test_two_residues_of_one_number()
  test_residue_in_two_places()
  test_joining_needs_a_bond_in_the_conformer()
  test_no_joining_where_x_adds_an_h()
  test_no_joining_onto_atoms_of_x()
  test_no_joining_through_atoms_kept_out()
  test_joining_through_atoms_of_residues_that_join()
  test_no_joining_through_atoms_rule_1_leaves_out()
  test_single_conformer_atoms()
  test_single_conformer_residue_names()
  test_single_conformer_h_only_atom_group()
  test_single_conformer_layout()
  test_same_number_unbonded()
  print("OK")
