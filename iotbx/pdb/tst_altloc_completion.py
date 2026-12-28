"""Test iotbx.pdb.altloc_completion and root.complete_altlocs"""
import iotbx.pdb
from iotbx.pdb import altloc_completion
from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry
from six.moves import cStringIO as StringIO

def atom_line(name, altloc, resname, resseq, xyz, element, chain="A",
              occ=0.50):
  return "ATOM      1 %-4s%1s%3s %1s%4d    %8.3f%8.3f%8.3f%6.2f 20.00" \
    "          %2s" % (" "+name if len(name) < 4 else name, altloc, resname,
    chain, resseq, xyz[0], xyz[1], xyz[2], occ, element)

def hierarchy(lines):
  return iotbx.pdb.input(source_info=None, lines=lines).construct_hierarchy()

def xxx(atoms, resname="XXX"):
  """atoms: list of (name, altloc, xyz, occ), all carbon"""
  return [atom_line(name, altloc, resname, 1, xyz, "C", occ=occ)
    for name, altloc, xyz, occ in atoms]

def atom_named(h, name, altloc=None):
  result = [a for a in h.atoms() if a.name.strip() == name and
    (altloc is None or a.parent().altloc == altloc)]
  assert len(result) == 1, result
  return result[0]

def occupancies_of(h, name):
  return dict([(a.parent().altloc, a.occ) for a in h.atoms()
    if a.name.strip() == name])

def single_source_lines(resname="XXX"):
  return xxx([
    ("C1", "",  (0,   0,   0), 1.00),
    ("C2", "A", (1.5, 0,   0), 0.46),
    ("C3", "A", (3.0, 0,   0), 0.46),
    ("C3", "B", (3.0, 1.5, 0), 0.54)], resname=resname)

def multi_source_lines(occ_c2_a=0.81, occ_c3_d=0.20):
  # 1R6J SER 205 pattern
  return xxx([
    ("C1", "",  (0,   0,   0), 1.00),
    ("C2", "A", (1.5, 0,   0), occ_c2_a),
    ("C2", "B", (1.5, 0.7, 0), 0.19),
    ("C3", "A", (2.9, 0,   0), 0.43),
    ("C3", "B", (2.9, 0.7, 0), 0.10),
    ("C3", "C", (2.2, 1.1, 0), 0.18),
    ("C3", "D", (2.5, 1.3, 0), occ_c3_d)])

def exercise_single_source_shared():
  h = hierarchy(single_source_lines())
  rg_id = " XXX A   1 "
  r = h.complete_altlocs()
  assert r.shared == [(rg_id, "C2", "A")]
  assert r.copied == []
  assert r.truncated == []
  assert r.changed
  a = atom_named(h, "C2")
  assert a.parent().altloc == ""
  assert approx_equal(a.occ, 0.46)
  assert altloc_completion.report_lines(r) == [
    "%s C2: altloc A -> shared (needed by B)" % rg_id]
  assert list(h.atoms().extract_i_seq()) == list(range(h.atoms_size()))
  # C2 only in A and C3 only in B are both shared: the emptied atom groups
  # are removed
  h = hierarchy(xxx([
    ("C1", "",  (0,    0, 0), 1.00),
    ("C2", "A", (1.5,  0, 0), 0.50),
    ("C3", "B", (-1.5, 0, 0), 0.50)]))
  r = h.complete_altlocs()
  assert sorted(x[1:] for x in r.shared) == [("C2", "A"), ("C3", "B")], \
    r.shared
  assert [(ag.altloc, ag.atoms_size()) for ag in h.atom_groups()] == [
    ("", 3)], [(ag.altloc, ag.atoms_size()) for ag in h.atom_groups()]

def exercise_nothing_to_complete():
  """A model without altlocs, and a residue group whose atom group
  remove_atom emptied, are left as they are."""
  h = hierarchy(xxx([("C1", "", (0, 0, 0), 1.00),
                     ("C2", "", (1.5, 0, 0), 1.00)]))
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert not r.changed and h.as_pdb_string() == s0
  # a residue group whose atom group remove_atom emptied, with and without
  # altlocs: no site, nothing to complete
  for altloc in ("A", ""):
    h = hierarchy([atom_line("C1", altloc, "XXX", 1, (0, 0, 0), "C"),
                   atom_line("O", "", "HOH", 2, (5, 0, 0), "O")])
    ag = h.only_chain().residue_groups()[1].only_atom_group()
    ag.remove_atom(0)
    assert altloc_completion.microheterogeneity_sites(h) == []
    assert not h.complete_altlocs().changed

def exercise_multi_source_copies():
  h = hierarchy(multi_source_lines())
  rg_id = " XXX A   1 "
  r = h.complete_altlocs()
  copied = sorted(r.copied)
  assert [c[:4] for c in copied] == [
    (rg_id, "C2", "A", "C"), (rg_id, "C2", "A", "D")]
  assert approx_equal([c[4] for c in copied], [0.18, 0.20])
  occ = occupancies_of(h, "C2")
  assert sorted(occ.keys()) == ["A", "B", "C", "D"]
  assert approx_equal([occ[k] for k in "ABCD"], [0.43, 0.19, 0.18, 0.20])
  assert approx_equal(atom_named(h, "C2", "C").xyz, (1.5, 0, 0))
  assert r.shared == []
  assert r.inconsistent == []
  assert r.changed
  assert altloc_completion.report_lines(r) == [
    "%s C2: copied A -> C" % rg_id, "%s C2: copied A -> D" % rg_id]

def exercise_inconsistent_occupancies():
  # occ_R of A, C, D sum to 0.81, source has 0.90: split proportionally
  h = hierarchy(multi_source_lines(occ_c2_a=0.90))
  rg_id = " XXX A   1 "
  r = h.complete_altlocs()
  assert r.inconsistent == [rg_id]
  occ = occupancies_of(h, "C2")
  assert approx_equal(occ["A"] + occ["C"] + occ["D"], 0.90)
  assert approx_equal([occ[k] for k in "ACD"],
    [0.90*0.43/0.81, 0.90*0.18/0.81, 0.90*0.20/0.81])

def exercise_ambiguous_sorry():
  h = hierarchy(multi_source_lines(occ_c3_d=0.45))
  s0 = h.as_pdb_string()
  try: h.complete_altlocs()
  except Sorry as e:
    s = str(e)
    assert 'residue " XXX A   1 "' in s, s
    assert "atom C2 could come from" in s and "conformer D" in s, s
    assert "altloc A (1.50 A from C1, occ 0.81)" in s, s
    assert "altloc B (1.17 A from C3, occ 0.19)" in s, s
    assert "fix the model by hand" in s, s
  else: raise AssertionError("Sorry expected")
  assert h.as_pdb_string() == s0

def exercise_shared_then_copy_into_same_group():
  # CD is label C's only atom and is shared (C atom group empties), then
  # CG A is copied into C: the copy must not be lost
  lines = xxx([
    ("C1", "",  (0,   0, 0), 1.0),
    ("CG", "A", (3,   0, 0), 0.4),
    ("CG", "B", (0,   3, 0), 0.4),
    ("CD", "C", (1.5, 0, 0), 0.2)])
  h = hierarchy(lines)
  totals0 = {}
  for a in h.atoms():
    totals0[a.name.strip()] = totals0.get(a.name.strip(), 0) + a.occ
  r = h.complete_altlocs()
  assert r.shared == [(" XXX A   1 ", "CD", "C")]
  assert [c[:4] for c in r.copied] == [(" XXX A   1 ", "CG", "A", "C")]
  assert h.atoms_size() == 5
  totals1 = {}
  for a in h.atoms():
    totals1[a.name.strip()] = totals1.get(a.name.strip(), 0) + a.occ
  assert sorted(totals1.keys()) == sorted(totals0.keys())
  for name in totals0:
    assert approx_equal(totals1[name], totals0[name])
  occ = occupancies_of(h, "CG")
  assert approx_equal([occ[k] for k in "ABC"], [0.4*2/3, 0.4, 0.4/3])
  assert atom_named(h, "CD").parent().altloc == ""
  assert [ag.altloc for ag in h.only_residue_group().atom_groups()] == \
    ["", "A", "B", "C"]

def exercise_truncated():
  # 1R6J ASP 195 pattern
  h = hierarchy(xxx([
    ("C1", "A", (0,   0, 0), 0.5),
    ("C1", "B", (0,   3, 0), 0.5),
    ("C2", "A", (1.5, 0, 0), 0.5)]))
  rg_id = " XXX A   1 "
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert r.truncated == [(rg_id, "B", ["C2"], "C2: A copy is 3.4 A from C1 B")]
  assert r.shared == [] and r.copied == [] and not r.changed
  assert h.as_pdb_string() == s0
  assert altloc_completion.report_lines(r) == [
    "%s C2: A copy is 3.4 A from C1 B, not borrowed; truncated in B" % rg_id]

def exercise_capping_h_not_borrowed():
  # H11 B caps C1 B where B is truncated (no C2): bonded to C1 A, but its
  # parent C1 B is not in A, so A does not borrow it
  lines = xxx([
    ("C1", "A", (0,   0,   0), 0.5),
    ("C1", "B", (0,   2.2, 0), 0.5),
    ("C2", "A", (1.5, 0,   0), 0.5)])
  lines.append(atom_line("H11", "B", "XXX", 1, (0, 1.2, 0), "H"))
  h = hierarchy(lines)
  assert altloc_completion.bonded(atom_named(h, "H11"), atom_named(h, "C1",
    "A"))
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert r.shared == [] and r.copied == [] and not r.changed
  # the gap H11 stays open in A and is reported like any open gap
  rg_id = " XXX A   1 "
  assert [t[:3] for t in r.truncated] == [
    (rg_id, "A", ["H11"]), (rg_id, "B", ["C2"])]
  assert h.as_pdb_string() == s0

def exercise_cap_h_is_no_anchor():
  # H11 B caps C1 B (1.0 A) and is 1.0 A from C2 A: C2 A is bonded in B
  # only through H11, so B does not borrow it, nor A H11
  lines = xxx([
    ("C1", "A", (0,   0,   0), 0.5),
    ("C1", "B", (1.5, 2.3, 0), 0.5),
    ("C2", "A", (1.5, 0,   0), 0.5)])
  lines.append(atom_line("H11", "B", "XXX", 1, (1.5, 1.3, 0), "H"))
  h = hierarchy(lines)
  h11, c2a = atom_named(h, "H11"), atom_named(h, "C2")
  assert altloc_completion.bonded(h11, c2a)
  assert not altloc_completion.bonded(atom_named(h, "C1", "B"), c2a)
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert r.shared == [] and r.copied == [] and not r.changed
  rg_id = " XXX A   1 "
  assert [t[:3] for t in r.truncated] == [
    (rg_id, "A", ["H11"]), (rg_id, "B", ["C2"])]
  assert h.as_pdb_string() == s0

def exercise_zero_occupancy_sorry():
  # C borrows C2 from A and A borrows C3 from C (copies: B has C2 only)
  h = hierarchy(xxx([
    ("C2", "A", (0,   0, 0), 0),
    ("C2", "B", (0,   3, 0), 0),
    ("C3", "C", (1.5, 0, 0), 0)]))
  s0 = h.as_pdb_string()
  try: h.complete_altlocs()
  except Sorry as e:
    assert str(e) == 'all conformers of residue " XXX A   1 " have zero ' \
      'occupancy; cannot split', str(e)
  else: raise AssertionError("Sorry expected")
  assert h.as_pdb_string() == s0

def exercise_hydrogens_follow():
  lines = single_source_lines()
  lines.insert(2, atom_line("H21", "A", "XXX", 1, (1.5, 1.0, 0), "H",
    occ=0.46))
  lines.insert(3, atom_line("H22", "A", "XXX", 1, (1.5, -1.0, 0), "H",
    occ=0.46))
  h = hierarchy(lines)
  r = h.complete_altlocs()
  assert sorted(n for _, n, _ in r.shared) == ["C2", "H21", "H22"]
  for name in ["C2", "H21", "H22"]:
    assert atom_named(h, name).parent().altloc == ""
  assert r.copied == [] and r.truncated == []

def h_and_d_on_c1(c2, h_and_d):
  """C1 blank, C2 (label, xyz, occ) of each conformer, and each (name,
  label, occ) or (name, label, occ, element) of h_and_d an H or D on C1,
  of the element the first letter of its name gives where none is given"""
  lines = xxx([("C1", "", (0, 0, 0), 1.0)] +
    [("C2", p, xyz, occ) for p, xyz, occ in c2])
  for entry in h_and_d:
    name, p, occ = entry[:3]
    element = name[0]
    if (len(entry) > 3): element = entry[3]
    lines.append(atom_line(name, p, "XXX", 1, (-0.5, 0.9, 0), element,
      occ=occ))
  return lines

TWO = [("A", (1.5, 0, 0), 0.5), ("B", (1.5, 1.0, 0), 0.5)]
THREE = [("A", (1.5, 0, 0), 0.34), ("B", (1.5, 1.0, 0), 0.33),
  ("C", (1.5, -1.0, 0), 0.33)]

def exercise_hydrogen_only_label():
  """A hydrogen-only label is no conformer. An H whose name it also has
  (an H or a D) is copied, not made blank, also at occupancy zero: a blank
  H would be in the conformer of that label too, beside that atom."""
  lines = xxx([
    ("C1", "",  (0,   0,   0), 1.0),
    ("C2", "A", (1.5, 0,   0), 0.5),
    ("C2", "B", (1.5, 1.0, 0), 0.5)])
  lines.append(atom_line("H11", "C", "XXX", 1, (-0.5, 0.9, 0), "H"))
  h = hierarchy(lines)
  rg = h.only_residue_group()
  assert altloc_completion.conformer_labels(rg) == ["A", "B"]
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert not r.changed and r.truncated == []
  assert h.as_pdb_string() == s0
  # an H in A and a D of its name in C: the H is copied into B, so that
  # conformer C keeps one atom of the name; the D counts in the occupancy
  # of the site
  h = hierarchy(h_and_d_on_c1(TWO, [("H11", "A", 0.5), ("D11", "C", 0.5)]))
  r = h.complete_altlocs()
  assert r.shared == [] and r.inconsistent == [], (r.shared, r.inconsistent)
  assert [(n, p, x) for _, n, p, x, _ in r.copied] == [("H11", "A", "B")], \
    r.copied
  for conformer in h.only_chain().conformers():
    names = sorted(a.name.strip() for a in conformer.atoms())
    if (conformer.altloc == "C"):
      assert names == ["C1", "D11"], names
    else:
      assert names == ["C1", "C2", "H11"], (conformer.altloc, names)
  # also where the D has occupancy zero, and with an H in C
  for other in (("D11", "C", 0.0), ("H11", "C", 0.5)):
    r = hierarchy(h_and_d_on_c1(TWO,
      [("H11", "A", 0.5), other])).complete_altlocs()
    assert r.shared == [], (other, r.shared)
    assert [c[1:4] for c in r.copied] == [("H11", "A", "B")], (other,
      r.copied)
  # a SER and a LEU of one number, each with its CA without an altloc, are
  # two residues, no site, also in one residue group: E, which holds only
  # an HA in SER, is a hydrogen-only label of SER, so the HA of A copied
  # into B is checked against A, B and E, and SER is inconsistent
  lines = [
    atom_line("CA", "",  "SER", 1, (0,    0,   0), "C", occ=1.0),
    atom_line("CB", "A", "SER", 1, (1.5,  0,   0), "C", occ=0.3),
    atom_line("HA", "A", "SER", 1, (-0.5, 0.9, 0), "H", occ=0.6),
    atom_line("CB", "B", "SER", 1, (1.5,  0.3, 0), "C", occ=0.3),
    atom_line("HA", "E", "SER", 1, (-0.5, 0.9, 0), "H", occ=0.4),
    atom_line("CA", "",  "LEU", 1, (6,    0,   0), "C", occ=1.0),
    atom_line("CB", "E", "LEU", 1, (7.5,  0,   0), "C", occ=0.4)]
  for merge in (False, True):
    h = hierarchy(lines)
    if (merge):
      chain = h.only_chain()
      rgs = chain.residue_groups()
      chain.merge_residue_groups(primary=rgs[0], secondary=rgs[1])
    r = h.complete_altlocs()
    assert [c[1:4] for c in r.copied] == [("HA", "A", "B")], (merge,
      r.copied)
    assert r.inconsistent == [" SER A   1 "], (merge, r.inconsistent)
  # at a microheterogeneity site a label is hydrogen-only by the labels of
  # the site: CYS 1 in A, with its N without an altloc, and SER 1 in B and
  # C, alternates listed atom by atom, so that the residue group of SER also
  # holds the HG of CYS A. A, a conformer of the site, is no hydrogen-only
  # label there: the OG and HG of SER B that C borrows are copied, not
  # shared (CYS A does not borrow them), and the HG of CYS A does not count
  # in their occupancy; so with a GLY 2 after the site
  gly = [atom_line("N", "", "GLY", 2, (6.0, 0, 0), "N", occ=1.0),
         atom_line("CA", "", "GLY", 2, (7.5, 0, 0), "C", occ=1.0)]
  for after in ([], gly):
    lines = [
      atom_line("N",  "",  "CYS", 1, (0,    0,     0),   "N", occ=1.0),
      atom_line("CA", "A", "CYS", 1, (1.46, 0,     0),   "C", occ=0.4),
      atom_line("CB", "A", "CYS", 1, (2.0,  1.4,   0),   "C", occ=0.4),
      atom_line("SG", "A", "CYS", 1, (3.8,  1.4,   0),   "S", occ=0.4),
      atom_line("CA", "B", "SER", 1, (1.46, 0.1,   0),   "C", occ=0.3),
      atom_line("CB", "B", "SER", 1, (2.0,  -1.4,  0),   "C", occ=0.3),
      atom_line("OG", "B", "SER", 1, (3.4,  -1.4,  0),   "O", occ=0.6),
      atom_line("HG", "B", "SER", 1, (3.7,  -2.3,  0),   "H", occ=0.6),
      atom_line("CA", "C", "SER", 1, (1.47, 0.15,  0),   "C", occ=0.3),
      atom_line("CB", "C", "SER", 1, (2.0,  -1.45, 0.2), "C", occ=0.3),
      atom_line("HG", "A", "CYS", 1, (4.1,  2.6,   0),   "H", occ=0.4)]
    h = hierarchy(lines + after)
    layout = []
    for rg in h.only_chain().residue_groups():
      layout.append([(ag.resname, ag.altloc) for ag in rg.atom_groups()])
    assert layout[:2] == [[("CYS", ""), ("CYS", "A")],
                          [("SER", "B"), ("SER", "C"), ("CYS", "A")]], layout
    r = h.complete_altlocs()
    assert [c[1:4] for c in r.copied] == [("OG", "B", "C"),
                                          ("HG", "B", "C")], r.copied
    assert r.shared == [] and r.inconsistent == [], \
      (r.shared, r.inconsistent)

def exercise_normalized_name():
  """normalized_name reads as H the D that begins the name of a D atom
  after any digits"""
  import iotbx.pdb.hierarchy
  for name, element, normalized in (("DD21", "D", "HD21"),
      ("1DB ", "D", "1HB "), (" D  ", "D", " H  "), ("HD21", "D", "HD21"),
      ("1DB ", "H", "1DB ")):
    atom = iotbx.pdb.hierarchy.atom()
    atom.set_name(name)
    atom.set_element(element)
    assert altloc_completion.normalized_name(atom) == normalized, (name,
      element, altloc_completion.normalized_name(atom))

def exercise_h_and_d_of_one_name():
  """An H and a D of one name (H11 and D11; HD21 of element H and of
  element D) are one atom: under two conformer labels neither conformer
  lacks it, and a third conformer takes the one with occupancy to give."""
  for h_and_d in ([("H11", "A", 0.5), ("D11", "B", 0.5)],
                  [("HD21", "A", 0.5), ("HD21", "B", 0.5, "D")]):
    h = hierarchy(h_and_d_on_c1(TWO, h_and_d))
    s0 = h.as_pdb_string()
    r = h.complete_altlocs()
    assert not r.changed and r.truncated == [], (r.shared, r.copied)
    assert h.as_pdb_string() == s0
  r = hierarchy(h_and_d_on_c1(THREE,
    [("H11", "A", 0.67), ("D11", "B", 0.33)])).complete_altlocs()
  assert [(n, p, x) for _, n, p, x, _ in r.copied] == [("H11", "A", "C")], \
    r.copied

def exercise_h_and_d_undecided():
  """Where occupancies do not tell a further conformer which label to take
  an H or a D of one name from, and the labels offer different atoms (an
  H, a D, or both), its gap stays open until a borrow by another conformer
  decides; a name left undecided goes to no conformer, in any order of the
  conformers. Labels that offer the same atom raise Sorry."""
  rg_id = " XXX A   1 "
  # an H of A and a D of B, also both written HD1, and an H and a D of A
  # against a D of B, at occupancies that pick neither
  for h_and_d, name in (([("H11", "A", 0.5), ("D11", "B", 0.5)], "H11"),
      ([("HD1", "A", 0.5), ("HD1", "B", 0.5, "D")], "HD1"),
      ([("H11", "A", 0.2), ("D11", "A", 0.2), ("D11", "B", 0.33)], "D11")):
    r = hierarchy(h_and_d_on_c1(THREE, h_and_d)).complete_altlocs()
    assert r.shared == [] and r.copied == [], (name, r.shared, r.copied)
    assert [t[:3] for t in r.truncated] == [(rg_id, "C", [name])], \
      r.truncated
  # four conformers: C finds both with occupancy to give, D takes the D11,
  # and then C the H11, in one run
  four = [("A", (1.5, 0, 0), 0.1), ("B", (1.5, 1.0, 0), 0.2),
    ("C", (1.5, -1.0, 0), 0.3), ("D", (1.5, 0, 1.0), 0.4)]
  h = hierarchy(h_and_d_on_c1(four, [("H11", "A", 0.4), ("D11", "B", 0.6)]))
  r = h.complete_altlocs()
  assert sorted((n, p, x) for _, n, p, x, _ in r.copied) == [
    ("D11", "B", "D"), ("H11", "A", "C")], r.copied
  assert r.truncated == [], r.truncated
  r = h.complete_altlocs()
  assert not r.changed, altloc_completion.report_lines(r)
  # what the labels offer decides, not the names: an H in A and in B and a
  # D in C leave the gap of D open, also in a second run; a D written DD1
  # in A and one written HD1 in B are two copies of one D, Sorry
  quarter = [("A", (1.5, 0, 0), 0.25), ("B", (1.5, 1.0, 0), 0.25),
    ("C", (1.5, -1.0, 0), 0.25), ("D", (1.5, 0, 1.0), 0.25)]
  h = hierarchy(h_and_d_on_c1(quarter,
    [("H11", "A", 0.25), ("H11", "B", 0.25), ("D11", "C", 0.25)]))
  r = h.complete_altlocs()
  assert [t[:3] for t in r.truncated] == [(rg_id, "D", ["H11"])], \
    r.truncated
  r = h.complete_altlocs()
  assert not r.changed, altloc_completion.report_lines(r)
  lines = h_and_d_on_c1(THREE, [("DD1", "A", 0.5), ("HD1", "B", 0.5, "D")])
  try: hierarchy(lines).complete_altlocs()
  except Sorry as e: assert "atom DD1/HD1 could come from" in str(e), str(e)
  else: raise AssertionError("Sorry expected")
  # D11 of A has occupancy to give to C or to D, not to both, and H11 of
  # B to neither: which one took it would depend on their order, so
  # neither does, in either order
  lines = multi_source_lines()
  lines.append(atom_line("D11", "A", "XXX", 1, (-0.5, 0.9, 0), "D",
    occ=0.70))
  lines.append(atom_line("H11", "B", "XXX", 1, (-0.5, 0.9, 0), "H",
    occ=0.19))
  for order in (lines, lines[:5] + [lines[6], lines[5]] + lines[7:]):
    r = hierarchy(order).complete_altlocs()
    assert [c for c in r.copied if c[1] in ("D11", "H11")] == [], r.copied
    assert sorted(t[:3] for t in r.truncated) == [
      (rg_id, "C", ["D11"]), (rg_id, "D", ["D11"])], r.truncated

def exercise_h_and_d_lent_together():
  """The H and D of one name in one label are lent together, with their
  summed occupancy to give: H11 and D11 of A at 0.34 each give conformer C
  both, where either alone has too little, each copy with its share of
  the atom's occupancy. Where neither label has enough, Sorry names each
  label once."""
  r = hierarchy(h_and_d_on_c1(TWO,
    [("H11", "A", 0.25), ("D11", "A", 0.25)])).complete_altlocs()
  assert sorted((x[1], x[2]) for x in r.shared) == \
    [("D11", "A"), ("H11", "A")], (r.shared, r.copied)
  r = hierarchy(h_and_d_on_c1(THREE, [("H11", "A", 0.34),
    ("D11", "A", 0.34), ("H11", "B", 0.33)])).complete_altlocs()
  assert sorted((n, p, x) for _, n, p, x, _ in r.copied) == \
    [("D11", "A", "C"), ("H11", "A", "C")], (r.shared, r.copied)
  assert approx_equal([x[4] for x in r.copied], [0.34 * 0.33 / 0.67] * 2)
  assert r.inconsistent == [], r.inconsistent
  lines = h_and_d_on_c1(THREE, [("H11", "A", 0.2), ("D11", "A", 0.2),
    ("H11", "B", 0.17), ("D11", "B", 0.16)])
  try: hierarchy(lines).complete_altlocs()
  except Sorry as e:
    s = str(e)
    assert "atom D11/H11 could come from" in s, s
    assert s.count("altloc A") == 1 and "occ 0.40" in s, s
  else: raise AssertionError("Sorry expected")

def exercise_duplicate_atom_labels():
  """Two atoms of one written name in one label (duplicate atom labels)
  that could fill a gap raise Sorry: an HD21 of element H and one of
  element D in A"""
  lines = h_and_d_on_c1(THREE, [("HD21", "A", 0.34), ("HD21", "B", 0.33),
    ("HD21", "A", 0.33, "D")])
  try: hierarchy(lines).complete_altlocs()
  except Sorry as e:
    assert "altloc A has two atoms HD21" in str(e), str(e)
  else: raise AssertionError("Sorry expected")

def exercise_truncation_names():
  """A gap left open is listed under the name it has in the first atom
  group that has it, and its reason names the nearest copy as it is
  written: a D21 of A only, and an H21 of A and a D21 of B that C lacks"""
  rg_id = " XXX A   1 "
  lines = xxx([
    ("C1", "",  (0, 0,   0), 1.0),
    ("C2", "A", (1.5, 0, 0), 0.5),
    ("C2", "B", (0, 1.5, 0), 0.5)])
  lines.append(atom_line("D21", "A", "XXX", 1, (2.0, 0.9, 0), "D"))
  r = hierarchy(lines).complete_altlocs()
  assert r.truncated == [
    (rg_id, "B", ["D21"], "D21: A copy is 2.1 A from C2 B")], r.truncated
  lines = xxx([
    ("C1", "",  (0,    0,   0), 1.0),
    ("C2", "A", (1.5,  0,   0), 0.34),
    ("C2", "B", (0,    1.5, 0), 0.33),
    ("C2", "C", (-1.5, 0,   0), 0.33)])
  lines.append(atom_line("H21", "A", "XXX", 1, (2.5, 0, 0), "H",
    occ=0.34))
  lines.append(atom_line("D21", "B", "XXX", 1, (-0.5, 2.3, 0), "D",
    occ=0.33))
  r = hierarchy(lines).complete_altlocs()
  assert r.truncated == [
    (rg_id, "C", ["H21"], "D21: B copy is 2.4 A from C1 C")], r.truncated

def exercise_single_label():
  h = hierarchy(xxx([
    ("C1", "",  (0,   0, 0), 1.0),
    ("C2", "A", (1.5, 0, 0), 0.5),
    ("C3", "A", (3.0, 0, 0), 0.5)]))
  r = h.complete_altlocs()
  assert not r.changed and r.truncated == []

def exercise_water_and_ligand():
  h = hierarchy([
    atom_line("O", "A", "HOH", 1, (0, 0, 0), "O"),
    atom_line("O", "B", "HOH", 1, (0, 1.2, 0), "O")])
  r = h.complete_altlocs()
  assert not r.changed and r.truncated == []
  h = hierarchy(single_source_lines(resname="LIG"))
  rg_id = " LIG A   1 "
  r = h.complete_altlocs()
  assert r.shared == [(rg_id, "C2", "A")]
  assert atom_named(h, "C2").parent().altloc == ""

def microheterogeneity_lines(n_altloc="", n_occ=1.0, ser_n=False, d_ser=0.3):
  # 1EJG 22 pattern: Pro A / Ser B, C at one position, N without altloc.
  # Reading gives two residue groups: (blank, A) PRO and (B, C) SER
  lines = [
    atom_line("N",  n_altloc, "PRO", 1, (0,   0,   0), "N", occ=n_occ),
    atom_line("CA", "A", "PRO", 1, (1.4, 0,   0), "C", occ=0.57),
    atom_line("C",  "A", "PRO", 1, (2.0, 1.3, 0), "C", occ=0.57),
    atom_line("CB", "A", "PRO", 1, (2.0, -1.3, 0), "C", occ=0.57)]
  if (ser_n):
    lines += [
      atom_line("N",  "B", "SER", 1, (0, 0.1, 0), "N", occ=0.21),
      atom_line("N",  "C", "SER", 1, (0, 0.2, 0), "N", occ=0.22)]
  lines += [
    atom_line("CA", "B", "SER", 1, (1.4, d_ser,     0), "C", occ=0.21),
    atom_line("C",  "B", "SER", 1, (2.0, d_ser+1.3, 0), "C", occ=0.21),
    atom_line("CA", "C", "SER", 1, (1.4, -d_ser,     0), "C", occ=0.22),
    atom_line("C",  "C", "SER", 1, (2.0, -d_ser+1.3, 0), "C", occ=0.22)]
  return lines

def groups_of(h):
  return [(ag.altloc, ag.resname, sorted(a.name.strip() for a in ag.atoms()))
    for ag in h.atom_groups()]

def exercise_microheterogeneity():
  # The blank N belongs to every conformer at the position, but it is stored
  # in the PRO residue group: the SER conformers have no N of their own (no
  # N-H bond in the restraints, no H on N, charge -1 in each). It is copied
  # into every conformer, under the conformer's residue name
  h = hierarchy(microheterogeneity_lines())
  assert len(h.only_chain().residue_groups()) == 2
  pro, ser = " PRO A   1 ", " SER A   1 "
  r = h.complete_altlocs()
  assert r.changed
  assert r.shared == [] and r.copied == [] and r.truncated == []
  assert r.inconsistent == []
  assert [d[:4] for d in r.distributed] == [
    (pro, "N", pro, "A"), (pro, "N", ser, "B"), (pro, "N", ser, "C")]
  assert approx_equal([d[4] for d in r.distributed], [0.57, 0.21, 0.22])
  # a conformer never borrows from the other residue: no CB in SER
  assert groups_of(h) == [
    ("A", "PRO", ["C", "CA", "CB", "N"]),
    ("B", "SER", ["C", "CA", "N"]),
    ("C", "SER", ["C", "CA", "N"])], groups_of(h)
  occ = occupancies_of(h, "N")
  assert approx_equal([occ[k] for k in "ABC"], [0.57, 0.21, 0.22])
  for a in h.atoms():
    if (a.name.strip() == "N"): assert approx_equal(a.xyz, (0, 0, 0))
  assert altloc_completion.report_lines(r) == [
    "%s N: blank -> A, B (SER), C (SER)" % pro]
  assert list(h.atoms().extract_i_seq()) == list(range(h.atoms_size()))
  # second call: nothing left to do
  s1 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert not r.changed and r.distributed == []
  assert h.as_pdb_string() == s1
  # the C of SER C missing, that of SER B with the occupancy of both: C
  # borrows it as a copy; made blank, it would be in conformer A (PRO) too
  lines = microheterogeneity_lines(d_ser=0.0)
  lines[5] = atom_line("C", "B", "SER", 1, (2.0, 1.3, 0), "C", occ=0.43)
  r = altloc_completion.run(hierarchy(lines[:-1]), microheterogeneity=False)
  assert r.shared == [] and [c[:4] for c in r.copied] == [
    (ser, "C", "B", "C")], (r.shared, r.copied)
  h = hierarchy(lines[:-1])
  for check_only in [True, False]:
    r = h.complete_altlocs(check_only=check_only)
    assert r.shared == [] and r.inconsistent == [], \
      (r.shared, r.inconsistent)
    assert [c[:4] for c in r.copied] == [(ser, "C", "B", "C")], r.copied
  assert groups_of(h) == [
    ("A", "PRO", ["C", "CA", "CB", "N"]),
    ("B", "SER", ["C", "CA", "N"]),
    ("C", "SER", ["C", "CA", "N"])], groups_of(h)
  # a water of the site's number in a residue group of the site is no
  # conformer of it, far from the N or at bonding distance
  for water_x in (-6.0, -1.3):
    h = hierarchy([
      atom_line("N",  "",  "PRO", 22, (0,       0,   0), "N", occ=1.0),
      atom_line("CA", "A", "PRO", 22, (1.46,    0,   0), "C", occ=0.6),
      atom_line("CA", "B", "SER", 22, (1.47,    0.2, 0), "C", occ=0.4),
      atom_line("O",  "C", "HOH", 22, (water_x, 0,   0), "O", occ=0.3)])
    r = h.complete_altlocs()
    assert [(d[2], d[3]) for d in r.distributed] == [
      (" PRO A  22 ", "A"), (" SER A  22 ", "B")], (water_x, r.distributed)
    assert r.truncated == [], (water_x, r.truncated)
  # an H of the PRO listed after the next residue, as a file that lists H
  # after the heavy atoms gives: the residue groups next to each other are
  # the site
  lines = microheterogeneity_lines() + [
    atom_line("N",  "",  "GLY", 2, (3.0, 2.0,  0),   "N", occ=1.0),
    atom_line("CA", "",  "GLY", 2, (4.0, 3.0,  0),   "C", occ=1.0),
    atom_line("HA", "A", "PRO", 1, (1.8, -0.5, 0.9), "H", occ=0.57)]
  sites = altloc_completion.microheterogeneity_sites(hierarchy(lines))
  assert [len(rgs) for rgs in sites] == [2], sites
  r = hierarchy(lines).complete_altlocs()
  assert [(d[1], d[2], d[3]) for d in r.distributed] == [
    ("N", pro, "A"), ("N", ser, "B"), ("N", ser, "C")], r.distributed
  # the same with a CG of the PRO listed there: the run of that residue
  # group, of one name, is no part of the site
  lines[-1] = atom_line("CG", "A", "PRO", 1, (3.2, -1.3, 0.8), "C",
                        occ=0.57)
  h = hierarchy(lines)
  sites = altloc_completion.microheterogeneity_sites(h)
  assert [[rg.parent().find_residue_group_index(rg) for rg in rgs]
          for rgs in sites] == [[0, 1]], sites
  r = h.complete_altlocs()
  assert [(d[1], d[2], d[3]) for d in r.distributed] == [
    ("N", pro, "A"), ("N", ser, "B"), ("N", ser, "C")], r.distributed

def h_on_n(name, label, resname, occ):
  """An H or a D, by the first letter of name, on the N of
  microheterogeneity_lines"""
  return atom_line(name, label, resname, 1, (-0.5, 0.85, 0), name[0],
    occ=occ)

def hydrogens_of(h):
  """(altloc, name) of the H and D atoms of h, sorted"""
  return sorted((a.parent().altloc, a.name.strip()) for a in h.atoms()
                if a.element_is_hydrogen())

def exercise_microheterogeneity_h_and_d():
  """At a microheterogeneity site an H and a D of one name are one atom. A
  blank H goes to no conformer that holds an atom of its name: where a
  conformer of the other residue holds one, it goes to its own conformers
  and those that take it, also where the N has an altloc in every
  conformer or a conformer takes the N only later, by borrowing. With an
  atom of its name in every conformer it stays. Two residues of one
  number, each with atoms without an altloc, are no site; each is
  completed on its own, also in one residue group."""
  # a conformer with a D of its name, of the other residue (SER B) or of
  # its own (PRO A), keeps the D and takes no H; the H is divided among
  # the other conformers
  for label, resname in (("B", "SER"), ("A", "PRO")):
    d_occ = {"A": 0.57, "B": 0.21}[label]
    lines = microheterogeneity_lines()
    lines.insert(1, h_on_n("H", "", "PRO", 1 - d_occ))
    lines.insert({"A": 3, "B": 7}[label], h_on_n("D", label, resname, d_occ))
    h = hierarchy(lines)
    r = h.complete_altlocs()
    assert r.inconsistent == [], (label, r.inconsistent)
    copies = sorted((x[3], round(x[4], 2)) for x in r.distributed
                    if x[1] == "H")
    assert copies == {"B": [("A", 0.57), ("C", 0.22)],
                      "A": [("B", 0.21), ("C", 0.22)]}[label], (label, copies)
    want = [("A", "H"), ("B", "H"), ("C", "H")]
    want[{"A": 0, "B": 1}[label]] = (label, "D")
    assert hydrogens_of(h) == want, (label, hydrogens_of(h))
  # a D, or an H, of its name in every conformer of the other residue: the
  # blank H goes to its own conformer, A, and stays beside neither
  for name in ("D", "H"):
    lines = microheterogeneity_lines()
    lines.insert(1, h_on_n("H", "", "PRO", 0.57))
    lines.insert(7, h_on_n(name, "B", "SER", 0.21))
    lines.append(h_on_n(name, "C", "SER", 0.22))
    h = hierarchy(lines)
    r = h.complete_altlocs()
    assert sorted((x[1], x[3]) for x in r.distributed) == [("H", "A"),
      ("N", "A"), ("N", "B"), ("N", "C")], (name, r.distributed)
    assert hydrogens_of(h) == [("A", "H"), ("B", name), ("C", name)], \
      (name, hydrogens_of(h))
  # a D in SER B, and SER C with only a CB, bonded to the CA of SER B and
  # not to the N: C takes no blank atom and later borrows the N and the D
  # from B, so the blank H goes to A and stays beside neither D
  lines = microheterogeneity_lines()[:-2]
  lines.insert(1, h_on_n("H", "", "PRO", 0.57))
  lines.insert(7, h_on_n("D", "B", "SER", 0.43))
  lines.append(atom_line("CB", "C", "SER", 1, (2.0, -1.0, 0), "C",
    occ=0.22))
  h = hierarchy(lines)
  r = h.complete_altlocs()
  assert sorted((x[1], x[3]) for x in r.distributed) == [("H", "A"),
    ("N", "A"), ("N", "B")], r.distributed
  assert hydrogens_of(h) == [("A", "H"), ("B", "D"), ("C", "D")], \
    hydrogens_of(h)
  # the same where the N has an altloc in every conformer, so that the H is
  # the only blank atom of the site
  lines = microheterogeneity_lines(n_altloc="A", n_occ=0.57, ser_n=True)
  lines.insert(1, h_on_n("H", "", "PRO", 0.57))
  lines.insert(5, h_on_n("D", "B", "SER", 0.21))
  lines.insert(7, h_on_n("D", "C", "SER", 0.22))
  h = hierarchy(lines)
  r = h.complete_altlocs()
  assert [(x[1], x[3]) for x in r.distributed] == [("H", "A")], r.distributed
  assert hydrogens_of(h) == [("A", "H"), ("B", "D"), ("C", "D")], \
    hydrogens_of(h)
  # a D of its name in every conformer: the blank H has no conformer to go
  # to and stays, the N is distributed
  lines = microheterogeneity_lines()
  lines.insert(1, h_on_n("H", "", "PRO", 0.5))
  lines.insert(3, h_on_n("D", "A", "PRO", 0.2))
  lines.insert(8, h_on_n("D", "B", "SER", 0.15))
  lines.append(h_on_n("D", "C", "SER", 0.15))
  r = hierarchy(lines).complete_altlocs()
  assert sorted((x[1], x[3]) for x in r.distributed) == [("N", "A"),
    ("N", "B"), ("N", "C")], r.distributed
  # a SER (A, B, C) whose HA in A and DA in B occupancies do not decide for
  # C, and a LEU (D, E) with an HA in D, two residues of one number (each
  # has its CA without an altloc: no site): the gap of SER C stays open and
  # LEU E takes the HA of D, which is shared, read as two residue groups or
  # as one; a second run changes nothing
  lines = [
    atom_line("CA", "",  "SER", 1, (0,    0,   0), "C", occ=1.0),
    atom_line("CB", "A", "SER", 1, (1.5,  0,   0), "C", occ=0.2),
    atom_line("HA", "A", "SER", 1, (-0.5, 0.9, 0), "H", occ=0.2),
    atom_line("CB", "B", "SER", 1, (1.5,  0.3, 0), "C", occ=0.2),
    atom_line("DA", "B", "SER", 1, (-0.5, 0.9, 0), "D", occ=0.2),
    atom_line("CB", "C", "SER", 1, (1.5, -0.3, 0), "C", occ=0.2),
    atom_line("CA", "",  "LEU", 1, (6,    0,   0), "C", occ=1.0),
    atom_line("CB", "D", "LEU", 1, (7.5,  0,   0), "C", occ=0.2),
    atom_line("HA", "D", "LEU", 1, (5.5,  0.9, 0), "H", occ=0.4),
    atom_line("CB", "E", "LEU", 1, (7.5,  0.3, 0), "C", occ=0.2)]
  for merge in (False, True):
    h = hierarchy(lines)
    if (merge):
      chain = h.only_chain()
      rgs = chain.residue_groups()
      chain.merge_residue_groups(primary=rgs[0], secondary=rgs[1])
    r = h.complete_altlocs()
    assert r.copied == [], (merge, r.copied)
    assert r.shared == [(" LEU A   1 ", "HA", "D")], (merge, r.shared)
    assert [t[:3] for t in r.truncated] == [(" SER A   1 ", "C", ["HA"])], \
      (merge, r.truncated)
    assert r.inconsistent == [], (merge, r.inconsistent)
    r = h.complete_altlocs()
    assert not r.changed, (merge, altloc_completion.report_lines(r))

def exercise_microheterogeneity_one_residue_group():
  # the same site read from mmCIF: one residue group with both residue names
  h = hierarchy(microheterogeneity_lines())
  chain = h.only_chain()
  rgs = chain.residue_groups()
  chain.merge_residue_groups(primary=rgs[0], secondary=rgs[1])
  assert len(chain.residue_groups()) == 1
  pro, ser = " PRO A   1 ", " SER A   1 "
  r = h.complete_altlocs()
  assert r.shared == [] and r.copied == [] and r.truncated == []
  assert [d[:4] for d in r.distributed] == [
    (pro, "N", pro, "A"), (pro, "N", ser, "B"), (pro, "N", ser, "C")]
  assert approx_equal([d[4] for d in r.distributed], [0.57, 0.21, 0.22])
  assert groups_of(h) == [
    ("A", "PRO", ["C", "CA", "CB", "N"]),
    ("B", "SER", ["C", "CA", "N"]),
    ("C", "SER", ["C", "CA", "N"])], groups_of(h)
  assert altloc_completion.report_lines(r) == [
    "%s N: blank -> A, B (SER), C (SER)" % pro]
  r = h.complete_altlocs()
  assert not r.changed
  # switched off: the site is left as it is
  h = hierarchy(microheterogeneity_lines())
  s0 = h.as_pdb_string()
  r = altloc_completion.run(h, microheterogeneity=False)
  assert not r.changed and r.distributed == [] and r.truncated == []
  assert h.as_pdb_string() == s0

def exercise_microheterogeneity_check_only():
  h = hierarchy(microheterogeneity_lines())
  s0 = h.as_pdb_string()
  r = h.complete_altlocs(check_only=True)
  assert r.changed and len(r.distributed) == 3
  assert h.as_pdb_string() == s0

def exercise_microheterogeneity_left_alone():
  # every conformer of the other residue has its own N: nothing to copy
  h = hierarchy(microheterogeneity_lines(n_altloc="A", n_occ=0.57, ser_n=True))
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert not r.changed and r.distributed == [] and r.truncated == []
  assert h.as_pdb_string() == s0
  # the blank N is not bonded to the SER conformers (3.2 A from their CA):
  # not copied, the SER conformers are reported as truncated
  h = hierarchy(microheterogeneity_lines(d_ser=3.0))
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert not r.changed and r.distributed == []
  assert [t[:3] for t in r.truncated] == [
    (" SER A   1 ", "B", ["N"]), (" SER A   1 ", "C", ["N"])], r.truncated
  assert h.as_pdb_string() == s0
  # the other residue of the site without a conformer label: the blank N
  # and H stay
  lines = microheterogeneity_lines()[:4]
  lines.insert(1, h_on_n("H", "", "PRO", 0.57))
  lines.append(atom_line("CA", "", "SER", 1, (1.4, 0.3, 0), "C"))
  h = hierarchy(lines)
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert r.distributed == [] and h.as_pdb_string() == s0, r.distributed
  # a water numbered like the PRO, its O under B and away from it: the
  # blank O of the PRO stays, a heavy atom is not held by its name
  lines = microheterogeneity_lines()[:4]
  lines.insert(1, atom_line("O", "", "PRO", 1, (2.0, 2.5, 0), "O", occ=1.0))
  lines.append(atom_line("O", "B", "HOH", 1, (8.0, 8.0, 8.0), "O"))
  h = hierarchy(lines)
  s0 = h.as_pdb_string()
  r = h.complete_altlocs()
  assert r.distributed == [] and h.as_pdb_string() == s0, r.distributed
  # one residue name in two residue groups is not a microheterogeneity site
  lines = microheterogeneity_lines()
  lines = [l[:17] + "PRO" + l[20:] for l in lines]
  h = hierarchy(lines)
  r = h.complete_altlocs()
  assert r.distributed == []
  # two residues of one number (iotbx.pdb.conformers.residues) are no
  # site: an ALA 1 with CB in A and an ACE 1 with CH3 in B, each with atoms
  # without an altloc, or with all its atoms in B, keep their atoms; so do
  # a SER 1 and an SO4 1 in C, and an acetate 1 in A and a water 1 in B
  # on its O; a water numbered 1 in C beside a
  # SER 1 in A and B is not truncated; the OG in A only of a SER 1 beside
  # an ACE 1 in C is shared with B, as in a SER alone
  def residue_and_other(residue, other):
    lines = []
    for name, atoms in (residue, other):
      for n, p, xyz, o in atoms:
        lines.append(atom_line(n, p, name, 1, xyz, n[0], occ=o))
    return lines
  backbone = [("N", "", (10.0, 10.0, 10.0), 1.0),
              ("CA", "", (11.46, 10.0, 10.0), 1.0),
              ("C", "", (12.01, 11.42, 10.0), 1.0),
              ("O", "", (11.25, 12.39, 10.0), 1.0)]
  ace = [("C", "", (9.3, 8.85, 10.0), 1.0), ("O", "", (9.85, 7.75, 10.0), 1.0)]
  cases = [
    (("ALA", backbone + [("CB", "A", (11.99, 9.23, 8.8), 0.5)]),
     ("ACE", ace + [("CH3", "B", (7.8, 8.95, 10.0), 0.5)])),
    (("SER", backbone + [("CB", "A", (11.99, 9.23, 8.8), 0.5),
                         ("CB", "B", (11.99, 9.23, 11.2), 0.5)]),
     ("HOH", [("O", "C", (16.0, 16.0, 16.0), 0.5)])),
    (("SER", backbone + [("CB", "A", (11.99, 9.23, 8.8), 0.5),
                         ("OG", "A", (13.39, 9.23, 8.8), 0.5),
                         ("CB", "B", (11.99, 9.23, 8.95), 0.5)]),
     ("ACE", ace + [("CH3", "C", (7.8, 8.95, 10.0), 0.5)])),
    (("ALA", backbone + [("CB", "A", (11.99, 9.23, 8.8), 0.5)]),
     ("ACE", [("C", "B", (9.3, 8.85, 10.0), 0.5),
              ("O", "B", (9.85, 7.75, 10.0), 0.5),
              ("CH3", "B", (7.8, 8.95, 10.0), 0.5)])),
    (("SER", backbone + [("CB", "A", (11.99, 9.23, 8.8), 0.5),
                         ("CB", "B", (11.99, 9.23, 11.2), 0.5)]),
     ("SO4", [("S", "C", (25.0, 10.0, 10.0), 0.5),
              ("O1", "C", (26.45, 10.0, 10.0), 0.5)])),
    (("ACT", [("C", "", (0.0, 0.0, 0.0), 1.0),
              ("CH3", "", (-1.5, 0.0, 0.0), 1.0),
              ("O", "A", (0.7, 1.1, 0.0), 0.5),
              ("OXT", "A", (0.7, -1.1, 0.0), 0.5)]),
     ("HOH", [("O", "B", (0.75, 1.15, 0.0), 0.5)]))]
  for residue, other in cases:
    h = hierarchy(residue_and_other(residue, other))
    assert len(h.only_chain().residue_groups()) == 2, other[0]
    assert altloc_completion.microheterogeneity_sites(h) == [], other[0]
    r = h.complete_altlocs()
    assert r.distributed == [] and r.truncated == [], (other[0],
      r.distributed, r.truncated)
    assert [n for _, n, _ in r.shared] == ["OG"] * (residue[0] == "SER" and
      other[0] == "ACE"), (other[0], r.shared)
    assert r.copied == [], (other[0], r.copied)

def exercise_microheterogeneity_scattering_neutral():
  lines = ["CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1"]
  lines += microheterogeneity_lines()
  def f_calc(xrs):
    return xrs.structure_factors(d_min=1.5, algorithm="direct").f_calc()
  pdb_inp = iotbx.pdb.input(source_info=None, lines=lines)
  f0 = f_calc(pdb_inp.xray_structure_simple())
  h = pdb_inp.construct_hierarchy()
  r = h.complete_altlocs()
  assert len(r.distributed) == 3
  f1 = f_calc(h.extract_xray_structure(
    crystal_symmetry=pdb_inp.crystal_symmetry()))
  from cctbx.array_family import flex
  d = flex.abs(f1.data() - f0.data())
  assert flex.max(d) < 1.e-6 * flex.max(flex.abs(f0.data()))

def exercise_check_only_and_idempotent():
  h = hierarchy(single_source_lines())
  s0 = h.as_pdb_string()
  r1 = h.complete_altlocs(check_only=True)
  assert r1.changed
  assert h.as_pdb_string() == s0
  log = StringIO()
  r2 = h.complete_altlocs(log=log)
  assert r2.shared == r1.shared
  assert log.getvalue().splitlines() == altloc_completion.report_lines(r2)
  assert h.as_pdb_string() != s0
  r3 = h.complete_altlocs()
  assert not r3.changed and r3.shared == [] and r3.copied == []
  assert altloc_completion.report_lines(r3) == []

def exercise_scattering_neutral():
  lines = ["CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1"]
  lines += multi_source_lines()
  def f_calc(xrs):
    return xrs.structure_factors(d_min=1.5, algorithm="direct").f_calc()
  pdb_inp = iotbx.pdb.input(source_info=None, lines=lines)
  f0 = f_calc(pdb_inp.xray_structure_simple())
  h = pdb_inp.construct_hierarchy()
  r = h.complete_altlocs()
  assert len(r.copied) == 2
  xrs = h.extract_xray_structure(
    crystal_symmetry=pdb_inp.crystal_symmetry())
  assert xrs.scatterers().size() == 9
  f1 = f_calc(xrs)
  assert f1.indices().all_eq(f0.indices())
  from cctbx.array_family import flex
  d = flex.abs(f1.data() - f0.data())
  assert flex.max(d) < 1.e-6 * flex.max(flex.abs(f0.data()))

def exercise_label_occupancy_and_bonded():
  h = hierarchy(multi_source_lines())
  rg = h.only_residue_group()
  assert approx_equal(altloc_completion.label_occupancy(rg, "A"), 0.43)
  assert approx_equal(altloc_completion.label_occupancy(rg, "B"), 0.10)
  assert altloc_completion.conformer_labels(rg) == ["A", "B", "C", "D"]
  h = hierarchy(xxx([
    ("C1", "", (0,    0, 0), 1.0),
    ("C2", "", (1.9,  0, 0), 1.0),
    ("C3", "", (0, 1.93, 0), 1.0)]))
  c1, c2, c3 = [atom_named(h, n) for n in ["C1", "C2", "C3"]]
  assert altloc_completion.bonded(c1, c2)
  assert not altloc_completion.bonded(c1, c3)
  # at a distance given, such as the ideal one of a bond edit
  assert altloc_completion.bonded(c1, c3, distance=1.9)
  assert not altloc_completion.bonded(c1, c2, distance=1.93)
  # no bond at exactly the limit
  from cctbx.eltbx import covalent_radii
  limit = 2 * covalent_radii.table("C").radius() + \
    altloc_completion.BOND_TOLERANCE
  assert not altloc_completion.bonded(c1, c2, distance=limit)
  # the parent of an H: the nearest heavy atom bonded to it
  h = hierarchy([atom_line("N", "", "XXX", 1, (0, 0, 0), "N"),
                 atom_line("CA", "", "XXX", 1, (1.4, 0, 0), "C"),
                 atom_line("H", "A", "XXX", 1, (-0.5, 0.8, 0), "H"),
                 atom_line("H2", "A", "XXX", 1, (-1.5, 0.8, 0), "H")])
  n, ca, h1, h2 = [atom_named(h, x) for x in ["N", "CA", "H", "H2"]]
  assert altloc_completion.h_parent(h1, [ca, n]) == n
  assert altloc_completion.h_parent(h2, [ca, n]) is None
  # of two bonded, the nearest
  h3 = hierarchy([atom_line("H", "A", "XXX", 1, (0.9, 0.5, 0), "H")]).atoms()[0]
  assert altloc_completion.h_parent(h3, [n, ca]) == ca
  assert altloc_completion.h_parent(h3, [ca, n]) == ca

def run():
  exercise_single_source_shared()
  exercise_nothing_to_complete()
  exercise_multi_source_copies()
  exercise_inconsistent_occupancies()
  exercise_ambiguous_sorry()
  exercise_shared_then_copy_into_same_group()
  exercise_truncated()
  exercise_capping_h_not_borrowed()
  exercise_cap_h_is_no_anchor()
  exercise_zero_occupancy_sorry()
  exercise_hydrogens_follow()
  exercise_hydrogen_only_label()
  exercise_normalized_name()
  exercise_h_and_d_of_one_name()
  exercise_h_and_d_undecided()
  exercise_h_and_d_lent_together()
  exercise_duplicate_atom_labels()
  exercise_truncation_names()
  exercise_single_label()
  exercise_water_and_ligand()
  exercise_microheterogeneity()
  exercise_microheterogeneity_h_and_d()
  exercise_microheterogeneity_one_residue_group()
  exercise_microheterogeneity_check_only()
  exercise_microheterogeneity_left_alone()
  exercise_microheterogeneity_scattering_neutral()
  exercise_check_only_and_idempotent()
  exercise_scattering_neutral()
  exercise_label_occupancy_and_bonded()
  print("OK")

if (__name__ == "__main__"):
  run()
