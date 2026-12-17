"""
mmtbx.validation.clashscore2 with clash_overlap="line_dot" and
count_symmetry_clashes=True: the line dot of a contact with a symmetry mate
lies on the sphere of the model atom, on the line to the centre of the copy.
What tst_clashscore2_symmetry_clashes.py tests for a clash with a mate stays:
one clash per contact, its operator, the weight and the occupancy rule.
"""
import itertools
import json
import os
import shutil
import tempfile
from io import StringIO
from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry
from scitbx.matrix import col
from mmtbx.regression import tst_clashscore2_line_dot as line_dot
from mmtbx.regression.tst_clashscore2_line_dot import leu_str
from mmtbx.validation import clashscore2 as cs2
from mmtbx.validation.regression.tst_probe2_symmetry_copies import (
  f1_str, f2_str, cyclic_str, atom_line, with_atoms)
from mmtbx.regression.tst_clashscore2_symmetry_clashes import (
  CELL_20, MATE, TWOFOLD, cl_crystal, conformer, cys_h_str, distance, inside,
  labels, lines_of, mates, operator, pair, score, text_of, three_cb)

ALL_VALUES = ("dots", "line_dot")

_runs = {}

def scored(text, value, rule="none"):
  """One run with mates per text and values, for results that are only
  read."""
  key = (text, value, rule)
  if key not in _runs:
    _runs[key] = score(text, count_symmetry_clashes=True, clash_overlap=value,
      short_hydrogen_bonds=rule)
  return _runs[key]

def listed(text, value, rule="none"):
  """(atom 1, atom 2, operator of atom 2, weight) of each clash"""
  return [labels(c) + (operator(c), getattr(c, "weight", None))
          for c in scored(text, value, rule).results]

def across(v, other="C", first=(5, 5, 5)):
  """P 1, a = 20 A: Ala A CB at first, and at v from it the image x-1,y,z of
  Ala B CB, or of the O of a water whose H point away from CB (v along x)."""
  x, y, z = [a + b for a, b in zip(first, v)]
  x += 20
  text = CELL_20 + atom_line(1, " CB", "ALA", "A", first, "C") + "TER\n"
  if other == "C":
    text += atom_line(2, " CB", "ALA", "B", (x, y, z), "C") + "TER\n"
    x, y, z = 12, 20, 20                # its H keep the H of the input
  return (text + atom_line(3, " O", "HOH", "W", (x, y, z), "O", "HETATM")
    + atom_line(4, " H1", "HOH", "W", (x+0.6, y+0.75, z), "H", "HETATM")
    + atom_line(5, " H2", "HOH", "W", (x+0.6, y-0.75, z), "H", "HETATM")
    + "END\n")

def reported(result):
  """{(atom 1, atom 2): (overlap, operator, xyz)}, xyz as given to Coot and
  in the JSON"""
  coot = result.as_coot_data()
  flat = json.loads(result.as_JSON())["flat_results"]
  assert len(coot) == len(flat) == len(result.results)
  ret = {}
  for c, (atom_1, atom_2, overlap, xyz), entry in zip(result.results, coot,
                                                      flat):
    assert (atom_1, atom_2) == tuple(a.id_str() for a in c.atoms_info)
    assert tuple(entry["xyz"]) == xyz, (entry["xyz"], xyz)
    assert entry["overlap"] == overlap == c.overlap
    assert entry["target_symop"] == operator(c)
    assert labels(c) not in ret, labels(c)
    ret[labels(c)] = (overlap, operator(c), xyz)
  return ret

def assert_reported(result, expected):
  found = reported(result)
  assert sorted(found) == sorted(expected), found
  for pair, (overlap, op, xyz) in expected.items():
    assert found[pair][1] == op, (pair, found[pair])
    assert approx_equal(found[pair][0], overlap, eps=1.1e-3), pair
    assert approx_equal(found[pair][2], xyz, eps=1.1e-3), pair

# two C (radius 1.7 A): the centre overlap is 0.410 A, the deepest dot of the
# pattern has 0.394 A
BETWEEN_DOTS = (-1.786, 0.699, -2.294)

def test_between_the_dots():
  """A contact with a mate between the dots of the pattern. probe2 has a line
  dot of it from each atom: it is one clash, on the line of the centres."""
  text = across(BETWEEN_DOTS)
  assert listed(text, "dots") == []
  r = scored(text, "line_dot")
  assert listed(text, "line_dot") == \
    [("A ALA 1 CB", "B ALA 1 CB", "x-1,y,z", 1.0)], lines_of(r.results)
  c = r.results[0]
  assert approx_equal(c.overlap, -0.410, eps=1.1e-3)
  d = distance(BETWEEN_DOTS, (0, 0, 0))
  image = [5 + x for x in BETWEEN_DOTS]
  assert approx_equal(distance(c.xyz, (5, 5, 5)) + distance(c.xyz, image),
    d, eps=2e-3), c.xyz
  assert approx_equal(r.clashscore, 500.)
  assert r.clash_dict_inside_model[''] == 0
  summary = json.loads(r.as_JSON())["summary_results"][""]
  assert summary["clash_overlap"] == "line_dot", summary
  assert summary["symmetry_clashes_counted"] is True, summary
  assert summary["num_clashes"] == summary["num_symmetry_clashes"] == 1
  print("test_between_the_dots OK")

def test_water_almost_on_an_atom():
  """A water O 0.8 A from LEU CB in 26 directions, with its H and without, no
  mates: the bonded atoms of CB mask its line dot in most of them, and the
  water has none. The pair is a clash in all."""
  cb = line_dot.coordinates(leu_str, "CB")
  points = [cb + 0.8 * col(v).normalize()
            for v in itertools.product((-1, 0, 1), repeat=3) if any(v)]
  for make in (lambda x: line_dot.water(90, x), line_dot.water_o):
    r = line_dot.scored(line_dot.ensemble([leu_str + make(x) for x in points]),
      "line_dot")
    found = [line_dot.pairs_of(v).get(("HOH 90 O", "LEU 71 CB"))
             for v in r.list_dict.values()]
    assert len(found) == 26 and None not in found, found
    assert approx_equal(found, [2.3] * 26, eps=2e-3), found
  print("test_water_almost_on_an_atom OK")

def test_water_almost_on_an_atom_of_a_mate():
  """The same contact with mates, in one direction: a clash with the same
  overlap inside the cell and across its edge, there with the operator. None
  across it where the occupancies sum to 1."""
  contacts = [("A LEU 71 CB", "W HOH 1 O", 2.300),
              ("A LEU 71 CA", "W HOH 1 O", 1.786)]
  for shift, op, weight in ((0, None, None), (20, "x-1,y,z", 1.0)):
    text = CELL_20 + leu_str + "TER\n" + atom_line(90, " O", "HOH", "W",
      (34.652 + shift, 36.102, 22.445), "O", "HETATM") + "END\n"
    assert listed(text, "line_dot") == [c[:2] + (op, weight)
      for c in contacts], (shift, listed(text, "line_dot"))
    assert approx_equal([-c.overlap for c in scored(text, "line_dot").results],
      [c[2] for c in contacts], eps=1.1e-3)
    # the midpoints: CA - O is 1.31 A
    for c, xyz in zip(contacts, ((34.883, 36.333, 22.676),
                                 (34.399, 35.787, 22.963))):
      found = reported(scored(text, "line_dot"))[c[:2]]
      assert approx_equal(found[2], xyz, eps=1.1e-3), (shift, c, found)
  half = text.replace("  1.00", "  0.50")
  assert listed(half, "line_dot") == [], listed(half, "line_dot")
  print("test_water_almost_on_an_atom_of_a_mate OK")

def test_reported_point():
  """The point of two very close heavy atoms is the midpoint of their centres,
  whichever is first in the file: two C 0.2 A apart or at the same place. That
  of any other pair is the line dot. It depends on the order for two C 1.8 A
  apart. A C 0.8 A from LEU HD11, or DD11, and 1.77 A from CD1: both points lie
  on the sphere of the atom of LEU."""
  def cb(chain, x, y):
    return line_dot.atom_line(1, " CB", "ALA", chain, 1, (x, y, 0), "C")
  leu = leu_str + line_dot.atom_line(90, " CB", "ALA", "B", 70,
    (33.653, 36.053, 20.309), "C")
  with_d = "".join(line[:12] + line[12:16].replace("H", "D") + line[16:76]
    + line[76:].replace("H", "D") + "\n" for line in leu.splitlines())
  text = (cb("C", 0, 0) + cb("D", 0.2, 0) + cb("F", 0.2, 10) + cb("E", 0, 10)
    + cb("G", 0, 20) + cb("H", 0, 20)
    + cb("I", 0, -10) + cb("J", 1.8, -10)
    + cb("L", 1.8, -20) + cb("K", 0, -20)
    + leu + line_dot.shifted(with_d, 40, {"A": "M", "B": "N"}))
  def two(a, b):
    return ("%s ALA 1 CB" % a, "%s ALA 1 CB" % b)
  expected = {
    two("C", "D"): (-3.2, None, (0.1, 0, 0)),
    two("E", "F"): (-3.2, None, (0.1, 10, 0)),
    two("G", "H"): (-3.4, None, (0, 20, 0)),
    two("I", "J"): (-1.6, None, (1.7, -10, 0)),
    two("K", "L"): (-1.6, None, (0.1, -20, 0))}
  for chain, other, h, dx in (("A", "B", "HD11", 0), ("M", "N", "DD11", 40)):
    expected[(chain + " LEU 71 " + h, other + " ALA 70 CB")] = \
      (-2.12, None, (33.333 + dx, 36.283, 20.164))
    expected[(chain + " LEU 71 CD1", other + " ALA 70 CB")] = \
      (-1.629, None, (34.949 + dx, 35.123, 20.896))
  r = line_dot.scored(text, "line_dot")
  assert_reported(r, expected)
  assert approx_equal(r.clashscore, 9 * 1000. / 50)
  print("test_reported_point OK")

def test_reported_point_with_a_mate():
  """The same with mates: the midpoint of atom 1 and the image of atom 2. Not
  that of the two atoms of the model, which are 20 A apart. A water O is atom 1
  of its pair but makes no dot: the point is at its place in the model. Two C
  1.8 A apart keep the line dot of the first in the file. Two atoms of one
  element at the same place across a cell edge are no contact, with each value:
  sym_equiv_residue_groups() takes the copy for the atom that is there."""
  cb = ("A ALA 1 CB", "B ALA 1 CB")
  for d, overlap, points in ((0.2, -3.2, (5.1, 5.1)),
                             (1.8, -1.6, (6.7, 5.1))):
    text = across((d, 0, 0))
    cell, first, ter, second, rest = text.split("\n", 4)
    for t, x in zip((text, "\n".join([cell, second, ter, first, rest])),
                    points):
      r = scored(t, "line_dot")
      assert_reported(r, {cb: (overlap, "x-1,y,z", (x, 5, 5))})
      assert approx_equal(r.clashscore, 500.)
  text = across((-0.2, 0, 0), other="O").replace("ALA A", "ALA X")
  found = reported(scored(text, "line_dot"))[("W HOH 1 O", "X ALA 1 CB")]
  assert found[1] == "x+1,y,z", found
  assert approx_equal(found[0], -2.9, eps=1.1e-3), found
  assert approx_equal(found[2], (24.9, 5, 5), eps=1.1e-3), found
  for value in ALL_VALUES:
    assert listed(across((0, 0, 0)), value) == []
  print("test_reported_point_with_a_mate OK")

def test_very_close_but_allowed():
  """Very close is not always a clash: a water O 1.10 A from an F overlaps by
  1.49 A. The allowance for a hydrogen bond leaves 0.400 or 0.390 A of it."""
  text = (line_dot.atom_line(1, " F", "PFF", "A", 1, (0, 0, 0), "F")
    + line_dot.atom_line(2, " CZ", "PFF", "A", 1, (1.36, 0, 0), "C")
    + line_dot.water_o((-1.10, 0, 0)) + line_dot.water(100, (20, 0, 0)))
  for allowance, found in ((1.09, [0.400]), (1.10, [])):
    r = line_dot.score(text, allowance=allowance, clash_overlap="line_dot")
    assert approx_equal([-c.overlap for c in r.results], found), allowance
  print("test_very_close_but_allowed OK")

def test_own_image():
  """A Cl 1 A from a twofold axis: one clash with its own image, which counts
  one half. The overlap of the line dot is that of the spheres (radius
  1.67 A)."""
  text = cl_crystal([(1, 5, 0)])
  overlaps = []
  for value in ALL_VALUES:
    assert listed(text, value) == \
      [("C CL 1 CL", "C CL 1 CL", TWOFOLD, 0.5)], (value, listed(text, value))
    r = scored(text, value)
    assert approx_equal(r.clashscore, 125.), (value, r.clashscore)
    overlaps.append(-r.results[0].overlap)
  assert approx_equal(overlaps, [1.315, 1.34], eps=1.1e-3), overlaps
  assert "[weight 0.5]" in text_of(scored(text, "line_dot"))
  # nearer to the axis the overlap is 2 r - d. At 0.25 A or less an atom of
  # occupancy 1 is taken as on the axis: there is no image
  for x, overlap in ((0.3, 2.74), (0.25, None), (0., None)):
    text = cl_crystal([(x, 5, 0)])
    r = scored(text, "line_dot")
    if overlap is None:
      assert r.results == [], (x, lines_of(r.results))
      continue
    assert listed(text, "line_dot") == \
      [("C CL 1 CL", "C CL 1 CL", TWOFOLD, 0.5)], (x, listed(text, "line_dot"))
    assert approx_equal(-r.results[0].overlap, overlap, eps=1.1e-3), x
    # the midpoint of the atom and its image is on the axis
    assert approx_equal(r.results[0].xyz, (0, 5, 0), eps=1.1e-3), x
    for altloc in (" ", "A"):
      half = conformer(text, "C", 0.5, altloc)
      assert listed(half, "line_dot") == [], (x, altloc)
  print("test_own_image OK")

def test_two_images_and_inside():
  """Two images of one pair are two clashes, and a pair inside the model is
  one more, with the same two labels."""
  assert sorted(listed(pair(7.8), "line_dot")) == [
    ("A ALA 1 CB", "B ALA 1 CB", "x-1,y,z", 1.0),
    ("A ALA 1 CB", "B ALA 1 CB", "x-2,y,z", 1.0)]
  r = scored(pair(2.68), "line_dot")
  assert [operator(c) for c in r.results] == ["x-1,y,z", None]
  assert approx_equal([c.overlap for c in r.results], [-0.88, -0.72], eps=2e-3)
  assert approx_equal(r.clash_dict_inside_model[''], 500.)
  assert approx_equal(r.clashscore, 1000.)
  print("test_two_images_and_inside OK")

def test_heavy_atoms_behind_a_hydrogen_bond():
  """Asp OD2 is 2.14 A from Ser OG of the mate, with HG between them. HG
  masks the line dot on OG (bonded to it) and that on OD2 (nearer to it, and
  there HG is an atom of a copy)."""
  heavy = ("A SER 1 OG", "B ASP 1 OD2", MATE, 1.0)
  assert listed(f2_str, "dots") == [heavy]
  assert listed(f2_str, "line_dot") == []
  print("test_heavy_atoms_behind_a_hydrogen_bond OK")

def test_short_hydrogen_bonds():
  """The rules for hydrogen bonds that are too short, with mates. The same
  contact: HG is 1.43 A from OD2, which leaves 0.42 A after the allowance of
  0.6 A. With a water the line dot is on the other atom only. Asp OD1 and a
  water of the mate at 2.30 A: the H between them is a Phantom Hydrogen of
  the copy. Ser OG and a water of the mate in the place of OD2: it is HG."""
  og, hg, od2 = "A SER 1 OG", "A SER 1 HG", "B ASP 1 OD2"
  for rule, atom, overlap in (("heavy_atoms", og, 0.66),
                              ("through_h", hg, 0.42)):
    assert listed(f2_str, "line_dot", rule) == [(atom, od2, MATE, 1.0)], \
      (rule, listed(f2_str, "line_dot", rule))
    r = scored(f2_str, "line_dot", rule)
    assert approx_equal(-r.results[0].overlap, overlap, eps=0.005), rule
  text = with_atoms(f1_str,
    atom_line(31, " O", "HOH", "W", (24.124, 20.909, 14.457), "O", "HETATM"))
  contact = ("B ASP 1 OD1", "W HOH 1 O", MATE, 1.0)
  for rule, found in (("none", []), ("through_h", []),
                      ("heavy_atoms", [contact])):
    assert listed(text, "line_dot", rule) == found, \
      (rule, listed(text, "line_dot", rule))
  text = f2_str[:f2_str.index("TER\n")] + "TER\n" + atom_line(31, " O", "HOH",
    "W", (5.304, 24.272, 16.069), "O", "HETATM") + "END\n"
  contact = (og, "W HOH 1 O", MATE, 1.0)
  assert contact not in listed(text, "line_dot"), listed(text, "line_dot")
  assert contact in listed(text, "line_dot", "heavy_atoms")
  print("test_short_hydrogen_bonds OK")

def test_partners_without_a_hydrogen_bond_dot():
  """With an allowance of 0 no dot is a hydrogen-bond dot: HG and OD2 of the
  mate are partners all the same."""
  import iotbx.phil
  from iotbx.data_manager import DataManager
  from libtbx.utils import null_out
  from mmtbx.probe import Helpers
  dm = DataManager(["model"])
  dm.process_model_str("model", f2_str)
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  params.uncharged_hydrogen_cutoff = 0.
  for rule, found in (("none", []),
                      ("through_h", [("A SER 1 HG", "B ASP 1 OD2")])):
    r = cs2.clashscore2(params, data_manager=dm, out=null_out(),
      keep_hydrogens=True, count_symmetry_clashes=True,
      clash_overlap="line_dot", short_hydrogen_bonds=rule)
    assert [labels(c) for c in mates(r.results)] == found, lines_of(r.results)
  print("test_partners_without_a_hydrogen_bond_dot OK")

def test_mate_masks_a_pair_of_the_model():
  """The mate of C lies between A and B, which overlap by 0.5 A: A and B are
  a clash without the mates, and none with them. The same with C written in
  the cell."""
  without = score(three_cb(21.48), clash_overlap="line_dot")
  assert [labels(c) for c in without.results] == [("A ALA 1 CB", "B ALA 1 CB")]
  for x, op, weight in ((21.48, "x-1,y,z", 1.0), (1.48, None, None)):
    found = listed(three_cb(x), "line_dot")
    assert sorted(found) == [("A ALA 1 CB", "C ALA 1 CB", op, weight),
                             ("B ALA 1 CB", "C ALA 1 CB", op, weight)], found
  print("test_mate_masks_a_pair_of_the_model OK")

def test_water_of_a_mate():
  """A water makes no dots, so there is one line dot, on CB, whichever of the
  two is first in the file."""
  text = across((2.65, 0, 0), other="O")
  cell, cb, ter, rest = text.split("\n", 3)
  water_first = "\n".join([cell, rest.replace("END\n", "TER"), cb, "END\n"])
  for t in (text, water_first):
    assert listed(t, "line_dot") == \
      [("A ALA 1 CB", "W HOH 1 O", "x-1,y,z", 1.0)], listed(t, "line_dot")
    assert approx_equal(scored(t, "line_dot").results[0].overlap, -0.45,
      eps=1.1e-3)
  print("test_water_of_a_mate OK")

def test_occupancies():
  """No clash with a mate when the two occupancies sum to 1 or less, whatever
  the altlocs, as with the dots of the pattern."""
  one = cl_crystal([(1.2, 5, 0)])
  two = conformer(conformer(cl_crystal([(1.2, 5, 0), (-1.2, 5.4, 0)]),
    "C", 0.5, "A"), "D", 0.5, "B")
  for value in ALL_VALUES:
    for text in (conformer(one, "C", 0.5, " "), conformer(one, "C", 0.5, "A"),
                 two):
      assert listed(text, value) == [], (value, listed(text, value))
  text = conformer(one, "C", 0.6, "A")
  assert listed(text, "line_dot") == \
    [("C CL 1 CL", "C CL 1 CL", TWOFOLD, 0.5)], listed(text, "line_dot")
  print("test_occupancies OK")

def test_bonds_and_special_position():
  """Atoms bonded across symmetry and their neighbours are no clash. The
  contact of an atom on the twofold and one beside it is a clash inside the
  model, and is not listed again with the mate."""
  for text in (cys_h_str, cyclic_str):
    assert listed(text, "line_dot") == [], listed(text, "line_dot")
  text = with_atoms(f1_str,
    atom_line(31, " CB", "ALA", "C", (15, 10, 15), "C", occ=0.5),
    atom_line(32, " CB", "ALA", "D", (17.6, 10, 15), "C"))
  r = scored(text, "line_dot")
  assert mates(r.results) == [] and len(inside(r.results)) == 1, \
    lines_of(r.results)
  assert sorted(labels(r.results[0])) == ["C ALA 1 CB", "D ALA 1 CB"]
  print("test_bonds_and_special_position OK")

def test_refusals():
  """What has no contact records is refused, with mates as without."""
  def assert_sorry(word, **kw):
    try:
      score(f2_str, count_symmetry_clashes=True, clash_overlap="line_dot",
        **kw)
    except Sorry as e:
      assert "clash_overlap" in str(e) and word in str(e), str(e)
    else:
      raise AssertionError("no Sorry: %s" % word)
  assert_sorry("fast", fast=True, condensed_probe=True)
  assert_sorry("condensed_probe", condensed_probe=True)
  cs2.probe_clashscore_manager.use_contact_records = False
  try:
    assert_sorry("use_contact_records")
  finally:
    cs2.probe_clashscore_manager.use_contact_records = True
  print("test_refusals OK")

def test_program():
  """The program takes the two options together."""
  from iotbx.cli_parser import run_program
  from mmtbx.programs import clashscore2
  tmp = tempfile.mkdtemp(prefix="tst_cs2_line_dot_mates_")
  try:
    file_name = os.path.join(tmp, "m.pdb")
    with open(file_name, "w") as f:
      f.write(across(BETWEEN_DOTS))
    log = StringIO()
    run_program(program_class=clashscore2.Program, logger=log,
      args=[file_name, "keep_hydrogens=True", "count_symmetry_clashes=True",
            "clash_overlap=line_dot"])
    assert ":0.410 (x-1,y,z)\nclashscore = 500.00\n" in log.getvalue(), \
      log.getvalue()
  finally:
    shutil.rmtree(tmp)
  print("test_program OK")

if __name__ == "__main__":
  test_between_the_dots()
  test_water_almost_on_an_atom()
  test_water_almost_on_an_atom_of_a_mate()
  test_reported_point()
  test_reported_point_with_a_mate()
  test_very_close_but_allowed()
  test_own_image()
  test_two_images_and_inside()
  test_heavy_atoms_behind_a_hydrogen_bond()
  test_short_hydrogen_bonds()
  test_partners_without_a_hydrogen_bond_dot()
  test_mate_masks_a_pair_of_the_model()
  test_water_of_a_mate()
  test_occupancies()
  test_bonds_and_special_position()
  test_refusals()
  test_program()
  print("OK")
