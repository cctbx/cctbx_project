"""flip_symmetric_amino_acids() and the H and D of a pair: names with the
digit first (1HD1 for HD11), and a pair of one H and one D."""
import iotbx.pdb
from iotbx.pdb import tst_hierarchy_flip_symmetric as flip_tests
from iotbx.pdb.tst_hierarchy_flip_symmetric import (
  rows_of, split, exchange, flip, assert_swapped, assert_only_swapped,
  pdb_1us0_phe_276)

# the pair of the residue, the H on each of its atoms and how many
PAIR_H = {"LEU": ("CD", "HD", 3), "VAL": ("CG", "HG", 3),
          "ARG": ("NH", "HH", 2)}

def element_by_name(name, altloc):
  return name.lstrip("123")[0]

def make(code, rows, element=element_by_name):
  """Hierarchy of one residue; the digits of 1HD1 are not its element."""
  return flip_tests.make(code, rows, element=element)

def with_pair_h(code, isotope="H", digit_first=lambda atom, altloc: True,
    altlocs=False):
  """Heavy atoms of the residue with H or D on both atoms of its pair, each
  0.97 A from its parent; named with the digit first (1HD1 for HD11) where
  digit_first(1 or 2, altloc). altlocs: the pair in conformers A and B."""
  heavy, h, n = PAIR_H[code]
  rows = rows_of(code)
  if altlocs: rows = split(rows, [heavy + "1", heavy + "2"])
  offsets = ((0, 0, 0.97), (0, 0.97, 0), (0.97, 0, 0))
  for name, altloc, xyz in list(rows):
    if name not in (heavy + "1", heavy + "2"): continue
    for k in range(n):
      h_name = "%s%s%s%d" % (isotope, h[1], name[2], k + 1)
      if digit_first(int(name[2]), altloc): h_name = h_name[3] + h_name[:3]
      rows.append([h_name, altloc,
        tuple(x + d for x, d in zip(xyz, offsets[k]))])
  return rows

def pair_h_parents(code, hierarchy):
  """[(altloc, name of an H or D of the pair, distance to the atom it is
  named after, distance to the other atom of the pair)]"""
  heavy = PAIR_H[code][0]
  result = []
  for ag in hierarchy.only_residue_group().atom_groups():
    for atom in ag.atoms():
      name = atom.name.strip()
      if len(name) != 4: continue
      tail = name[2:] if name[0] in "123" else name[1:3]
      parent = ag.get_atom(heavy[0] + tail)
      other = ag.get_atom(heavy[0] + tail[0] + "12".replace(tail[1], ""))
      result.append((ag.altloc.strip(), name, atom.distance(parent),
        atom.distance(other)))
  return result

def assert_h_on_parents(code, hierarchy, n_expected):
  found = pair_h_parents(code, hierarchy)
  assert len(found) == n_expected, (code, found)
  for altloc, name, d_parent, d_other in found:
    assert d_parent < 1.2 and d_other > 1.2, (code, found)

def renamed(hierarchy):
  pairs = []
  hierarchy.flip_symmetric_amino_acids(swapped_pairs=pairs)
  return pairs

def exercise_h_named_with_the_digit_first():
  """1HD1 for HD11 of Leu, 1HG1 of Val, 1HH1 of Arg, and the D: they go
  with the atom they are named after."""
  for code, (heavy, h, n) in sorted(PAIR_H.items()):
    pair = (heavy + "1", heavy + "2")
    for isotope in "HD":
      hierarchy = make(code, with_pair_h(code, isotope))
      assert_h_on_parents(code, hierarchy, 2 * n)
      before, after, info = flip(hierarchy)
      swapped = [("",) + pair]
      for k in range(1, n + 1):
        swapped.append(("",) + tuple(
          "%d%s%s%s" % (k, isotope, h[1], i) for i in "12"))
      assert_only_swapped(before, after, swapped)
      assert_h_on_parents(code, hierarchy, 2 * n)
      assert "Time to flip 1 residue(s)" in info, info
      # a second call renames nothing
      assert renamed(hierarchy) == [], (code, isotope)
    # one H of a pair missing: as for HD11 without HD21
    first_on_2 = "1H%s2" % h[1]
    rows = [r for r in with_pair_h(code) if r[0] != first_on_2]
    before, after, info = flip(make(code, rows))
    assert_only_swapped(before, after, [])
    assert '"A %s   11": not complete - not flipped' % code in info, info
    # the pair in altlocs A and B, the digit first in B only
    hierarchy = make(code, with_pair_h(code, altlocs=True,
      digit_first=lambda atom, altloc: altloc == "B"))
    assert_h_on_parents(code, hierarchy, 4 * n)
    before, after, info = flip(hierarchy)
    for altloc in "AB":
      assert_swapped(before, after, altloc, *pair)
    assert_h_on_parents(code, hierarchy, 4 * n)
    assert renamed(hierarchy) == [], code
    # the H of one atom named each way: no pair of H is complete, so the
    # residue is not flipped (as before these names were known)
    rows = with_pair_h(code, digit_first=lambda atom, altloc: atom == 2)
    before, after, info = flip(make(code, rows))
    assert_only_swapped(before, after, [])
    assert '"A %s   11": not complete - not flipped' % code in info, info

def exercise_digit_first_h_are_no_heavy_pairs():
  """Arg in A and B with H on placeholder sites: the conformers correspond
  by NH1 and NH2 alone and are decided together. H counted as heavy pairs
  would give no correspondence, and B alone would flip."""
  rows = [["CD", "", (1, 0, 0)], ["NE", "", (0, 0, 0)], ["CZ", "", (0, 0, 1.3)]]
  for altloc, dx in (("A", 0.10), ("B", -0.05)):
    for i, sign in (("1", 1), ("2", -1)):
      rows.append(["NH" + i, altloc, (sign * dx, sign * 1.1, 1.95)])
      for n in "12":
        rows.append([n + "HH" + i, altloc, (0, 0, 0)])
  hierarchy = make("ARG", rows)
  pairs = []
  info = hierarchy.flip_symmetric_amino_acids(swapped_pairs=pairs)
  assert pairs == [], pairs
  assert "decided together - not flipped" in info, info

def isotope_sites(hierarchy):
  """{(altloc, element, xyz)} of the H and D: which isotope is where."""
  result = set()
  for ag in hierarchy.only_residue_group().atom_groups():
    for atom in ag.atoms():
      element = atom.element.strip().upper()
      if element in ("H", "D"):
        result.add((ag.altloc.strip(), element, atom.xyz))
  return result

MIXED = "H and D would swap sites%s - not flipped"

def exercise_pair_of_h_and_d():
  """HD11 of element D with HD21 of element H (and so on): the residue is
  not flipped, so no D goes to the site of an H."""
  for code, (heavy, h, n) in sorted(PAIR_H.items()):
    pair = (heavy + "1", heavy + "2")
    for digit_first in (False, True):
      rows = with_pair_h(code, digit_first=lambda atom, altloc: digit_first)
      def spelled(k, i):
        name = "H%s%s%d" % (h[1], i, k)
        return name[3] + name[:3] if digit_first else name
      # the first H on atom 1 is D; every H on atom 1 is D (CD3 beside CH3)
      for d_names in ([spelled(1, "1")],
                      [spelled(k, "1") for k in range(1, n + 1)]):
        def element(name, altloc):
          if name in d_names: return "D"
          return element_by_name(name, altloc)
        hierarchy = make(code, rows, element=element)
        where = isotope_sites(hierarchy)
        assert len([s for s in where if s[1] == "D"]) == len(d_names)
        for call in range(2): # a second call changes nothing either
          before, after, info = flip(hierarchy)
          assert_only_swapped(before, after, [])
          assert isotope_sites(hierarchy) == where, (code, d_names, call)
          assert ('"A %s   11": ' % code) + MIXED % "" in info, info
          assert "Time to flip 0 residue(s)" in info, info
      # controls that flip: both H; both of element D with the names of H
      for element in (element_by_name, lambda name, altloc:
          "D" if name.lstrip("123")[0] == "H" else name[0]):
        hierarchy = make(code, rows, element=element)
        where = isotope_sites(hierarchy)
        before, after, info = flip(hierarchy)
        swapped = [("",) + pair] + [("", spelled(k, "1"), spelled(k, "2"))
          for k in range(1, n + 1)]
        assert_only_swapped(before, after, swapped)
        assert isotope_sites(hierarchy) == where
        assert "Time to flip 1 residue(s)" in info, info
        assert renamed(hierarchy) == []
    # DD11 with HD21: the names differ too, no pair by name (as before)
    rows = with_pair_h(code, digit_first=lambda atom, altloc: False)
    for row in rows:
      if row[0] == "H%s11" % h[1]: row[0] = "D%s11" % h[1]
    hierarchy = make(code, rows)
    where = isotope_sites(hierarchy)
    before, after, info = flip(hierarchy)
    assert_only_swapped(before, after, [])
    assert isotope_sites(hierarchy) == where
    assert '"A %s   11": not complete - not flipped' % code in info, info

def exercise_pair_of_h_and_d_in_one_altloc():
  """Leu in A and B, the D in A only: B flips, A does not."""
  rows = with_pair_h("LEU", altlocs=True,
    digit_first=lambda atom, altloc: False)
  hierarchy = make("LEU", rows, element=lambda name, altloc:
    "D" if (name, altloc) == ("HD11", "A") else element_by_name(name, altloc))
  where = isotope_sites(hierarchy)
  before, after, info = flip(hierarchy)
  assert_only_swapped(before, after, [("B", "CD1", "CD2")] +
    [("B", "HD1%d" % k, "HD2%d" % k) for k in (1, 2, 3)])
  assert isotope_sites(hierarchy) == where
  assert '"A LEU   11": ' + MIXED % " in altloc A" in info, info
  assert "Time to flip 1 residue(s)" in info, info

def exercise_ring_pair_of_h_and_d():
  """Phe with HD1 of element D and HD2 of element H: not flipped. With HD1
  and HD2 both D it flips."""
  rows = rows_of("PHE", keep=("HD1", "HD2", "HE1", "HE2"))
  assert len([r for r in rows if r[0][0] == "H"]) == 4
  hierarchy = make("PHE", rows, element=lambda name, altloc:
    "D" if name == "HD1" else name[0])
  where = isotope_sites(hierarchy)
  before, after, info = flip(hierarchy)
  assert_only_swapped(before, after, [])
  assert isotope_sites(hierarchy) == where
  assert '"A PHE   11": ' + MIXED % "" in info, info
  hierarchy = make("PHE", rows, element=lambda name, altloc:
    "D" if name in ("HD1", "HD2") else name[0])
  where = isotope_sites(hierarchy)
  before, after, info = flip(hierarchy)
  assert_only_swapped(before, after, [("", "CD1", "CD2"), ("", "CE1", "CE2"),
    ("", "HD1", "HD2"), ("", "HE1", "HE2")])
  assert isotope_sites(hierarchy) == where

# elements of the first H or D on atom 1 and on atom 2 of the pair; "" is an
# empty field, where the name gives the isotope
PARTIAL = (("H", ""), ("D", ""), ("", "H"), ("", "D"), ("", ""))

def exercise_empty_element():
  """HD11 of element D beside HD21 without an element (and so on): the name
  gives the isotope of the atom without one, an explicit element stays in
  force. Isotopes that differ: not flipped. Isotopes that agree: flipped."""
  for code, (heavy, h, n) in sorted(PAIR_H.items()):
    for digit_first in (False, True):
      for named in "HD": # names of H, names of D
        rows = with_pair_h(code, isotope=named,
          digit_first=lambda atom, altloc: digit_first)
        names = [named + h[1] + i + "1" for i in "12"]
        if digit_first: names = [name[3] + name[:3] for name in names]
        for elements in PARTIAL:
          case = (code, names, elements)
          given = dict(zip(names, elements))
          hierarchy = make(code, rows, element=lambda name, altloc:
            given.get(name, element_by_name(name, altloc)))
          def state():
            return [(a.name, a.element, a.xyz) for a in hierarchy.atoms()]
          before = state()
          assert tuple(e.strip() for name in names for a, e, xyz in before
            if a.strip() == name) == elements, case
          pairs = []
          info = hierarchy.flip_symmetric_amino_acids(swapped_pairs=pairs)
          if set(e or named for e in elements) == set("HD"):
            assert pairs == [], case
            assert state() == before, case
            assert ('"A %s   11": ' % code) + MIXED % "" in info, (case, info)
          else:
            assert len(pairs) == n + 1, (case, len(pairs))
            assert [s[:2] for s in state()] == [s[:2] for s in before], case
            assert_h_on_parents(code, hierarchy, 2 * n)
          assert renamed(hierarchy) == [], case
          assert [s[:2] for s in state()] == [s[:2] for s in before], case

def phe_276(occ_a, occ_b, d=(), shift_b=0., occ_c=None):
  """Phe A 276 of 1us0 (A and B correspond) with HD1 and HD2 in both
  altlocs, 1 A from CD1 and CD2; d: (name, altloc) of those that are D.
  shift_b: B moved along y. occ_c: a third altloc C, the sites of A 0.01 A
  away with the names of the ring pairs exchanged."""
  occ = {"A": occ_a, "B": occ_b, "C": occ_c}
  atoms = []
  for line in pdb_1us0_phe_276.splitlines():
    name, altloc = line[12:16].strip(), line[16]
    xyz = [float(line[i:i + 8]) for i in (30, 38, 46)]
    if altloc == "B": xyz[1] += shift_b
    atoms.append((name, altloc, xyz))
    if name in ("CD1", "CD2"):
      atoms.append(("H" + name[1:], altloc, [xyz[0], xyz[1], xyz[2] + 1]))
  if occ_c is not None:
    other = {"1": "2", "2": "1"}
    for name, altloc, xyz in list(atoms):
      if altloc != "A": continue
      if name[1:] in ("D1", "D2", "E1", "E2"): name = name[:2] + other[name[2]]
      atoms.append((name, "C", [xyz[0] + 0.01, xyz[1], xyz[2]]))
  lines = []
  for i, (name, altloc, xyz) in enumerate(atoms):
    lines.append(
      "ATOM  %5d  %-3s%s%s%8.3f%8.3f%8.3f%6.2f%6.2f          %2s" % (
      i + 1, name, altloc, "PHE A 276    ", xyz[0], xyz[1], xyz[2],
      occ[altloc], 10., "D" if (name, altloc) in d else name[0]))
  return iotbx.pdb.input(source_info=None,
    lines="\n".join(lines)).construct_hierarchy()

def exercise_h_and_d_beside_a_flipped_altloc():
  """Altlocs A and B of a Phe match by name. With HD1 of B a D, B stays
  and A flips alone: the heavy pairs end crossed, and the result names B."""
  line = ('Residue "A PHE  276": H and D would swap sites in altloc B'
    ' - not flipped')
  def ring(altloc):
    return [(altloc, n + "1", n + "2") for n in ("CD", "CE", "HD")]
  for occ_a, occ_b in ((0.38, 0.62), (0.62, 0.38)):
    case = (occ_a, occ_b)
    hierarchy = phe_276(occ_a, occ_b, d=[("HD1", "B")])
    where = isotope_sites(hierarchy)
    assert len([s for s in where if s[1] == "D"]) == 1, where
    before, after, info = flip(hierarchy)
    assert_only_swapped(before, after, ring("A"))
    assert isotope_sites(hierarchy) == where, case
    assert info.count(line) == 1, (case, info)
    assert "decided together" not in info, (case, info)
    assert "Time to flip 1 residue(s)" in info, (case, info)
    # a second call: no conformer flips, so no line
    before, after, info = flip(hierarchy)
    assert_only_swapped(before, after, [])
    assert info == "", (case, info)
  # controls, all H: decided together, no line
  for occ_a, occ_b, swapped in ((0.38, 0.62, []),
                                (0.62, 0.38, ring("A") + ring("B"))):
    before, after, info = flip(phe_276(occ_a, occ_b))
    assert_only_swapped(before, after, swapped)
    assert "altlocs A, B correspond, decided together" in info, info
    assert "H and D" not in info, info
  # B moved 2 A along y: no clear mapping of the pairs, so no line
  hierarchy = phe_276(0.38, 0.62, d=[("HD1", "B")], shift_b=2.)
  before, after, info = flip(hierarchy)
  assert_only_swapped(before, after, ring("A"))
  assert "Residue" not in info and "Time to flip 1 residue(s)" in info, info
  # a third altloc C on the sites of A, named as A will be: only B ends
  # crossed with A
  hierarchy = phe_276(0.38, 0.31, d=[("HD1", "B"), ("HD1", "C")], occ_c=0.31)
  where = isotope_sites(hierarchy)
  assert len([s for s in where if s[1] == "D"]) == 2, where
  before, after, info = flip(hierarchy)
  assert_only_swapped(before, after, ring("A"))
  assert isotope_sites(hierarchy) == where
  assert info.count(line) == 1 and info.count("H and D") == 1, info

def exercise_h_and_d_in_an_altloc_named_by_iupac():
  """Leu and Val in A and B, B named by IUPAC with a D on its first branch,
  A reversed: A flips, the names then match, and the result has no line."""
  for code in ("LEU", "VAL"):
    heavy, h, n = PAIR_H[code]
    names = [(heavy + "1", heavy + "2")] + [
      ("%s1%d" % (h, k), "%s2%d" % (h, k)) for k in range(1, n + 1)]
    rows = with_pair_h(code, altlocs=True,
      digit_first=lambda atom, altloc: False)
    for name1, name2 in names: exchange(rows, "B", name1, name2)
    hierarchy = make(code, rows, element=lambda name, altloc:
      "D" if (name, altloc) == (h + "11", "B") else name[0])
    where = isotope_sites(hierarchy)
    assert len([s for s in where if s[1] == "D"]) == 1, where
    before, after, info = flip(hierarchy)
    assert_only_swapped(before, after, [("A",) + pair for pair in names])
    assert isotope_sites(hierarchy) == where, code
    assert "H and D" not in info, (code, info)
    assert "Time to flip 1 residue(s)" in info, (code, info)

if __name__ == "__main__":
  exercise_h_named_with_the_digit_first()
  exercise_digit_first_h_are_no_heavy_pairs()
  exercise_pair_of_h_and_d()
  exercise_pair_of_h_and_d_in_one_altloc()
  exercise_ring_pair_of_h_and_d()
  exercise_empty_element()
  exercise_h_and_d_beside_a_flipped_altloc()
  exercise_h_and_d_in_an_altloc_named_by_iupac()
  print("OK")
