"""reduce2: an H that reduce2 adds within 0.5 A of its own symmetry mate is
left out and reported. A heavy atom that clashes with its own mate (CE2 of
Phe A 1 here, 2.31 A across a twofold axis) can get such an H. The X-ray
structure that ends the run (min_distance_sym_equiv 0.5 A) moved it onto the
axis, 1.16 A from CE2, and the written file did not read back: "Polymer
crosses special position element". The rule is
reduce_hydrogen.leave_out_h_on_own_mate(). Here: the rule, also with
approach=place, by mmtbx.hydrogens.place_and_optimize_hydrogens() and with a
neutron option that writes D; an H of the input at such a place stays and is
named. The inputs and helpers of ..._2.py to ..._4.py.
"""
import os
import tempfile
from io import StringIO
from cctbx import crystal
import iotbx.pdb
import mmtbx.model
from iotbx.cli_parser import run_program
from iotbx.data_manager import DataManager
from libtbx.utils import null_out
from mmtbx.hydrogens import place_and_optimize_hydrogens
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.programs import reduce2

# the heavy atoms of a Phe-Leu-Phe-Leu peptide in P 1 2 1 (flfl)
flfl_str = '''\
CRYST1   16.361    9.585   22.352  90.00 109.62  90.00 P 1 2 1
ATOM      1  N   PHE A   1      -1.477  -2.427   7.702  1.00  4.44           N
ATOM      2  CA  PHE A   1      -0.041  -2.052   7.601  1.00  5.61           C
ATOM      3  C   PHE A   1       0.541  -2.639   6.319  1.00  2.00           C
ATOM      4  O   PHE A   1       0.564  -3.878   6.174  1.00  2.00           O
ATOM      5  CB  PHE A   1       0.660  -2.559   8.865  1.00  5.30           C
ATOM      6  CG  PHE A   1       1.307  -1.477   9.716  1.00 15.70           C
ATOM      7  CD1 PHE A   1       0.533  -0.638  10.506  1.00 18.80           C
ATOM      8  CD2 PHE A   1       2.686  -1.304   9.722  1.00 18.73           C
ATOM      9  CE1 PHE A   1       1.124   0.346  11.282  1.00 20.97           C
ATOM     10  CE2 PHE A   1       3.271  -0.319  10.500  1.00 20.70           C
ATOM     11  CZ  PHE A   1       2.490   0.504  11.277  1.00 29.16           C
ATOM     23  N   LEU A   2       1.004  -1.770   5.415  1.00  3.38           N
ATOM     24  CA  LEU A   2       1.606  -2.228   4.139  1.00  5.56           C
ATOM     25  C   LEU A   2       3.007  -1.612   4.007  1.00  3.43           C
ATOM     26  O   LEU A   2       3.124  -0.385   4.182  1.00  3.81           O
ATOM     27  CB  LEU A   2       0.669  -1.773   3.020  1.00  2.00           C
ATOM     28  CG  LEU A   2       1.013  -2.177   1.583  1.00  5.37           C
ATOM     29  CD1 LEU A   2       1.812  -1.112   0.853  1.00  2.24           C
ATOM     30  CD2 LEU A   2       1.628  -3.553   1.423  1.00  2.90           C
ATOM     42  N   PHE A   3       4.019  -2.430   3.707  1.00  4.02           N
ATOM     43  CA  PHE A   3       5.391  -1.905   3.475  1.00  9.06           C
ATOM     44  C   PHE A   3       5.901  -2.529   2.175  1.00  9.28           C
ATOM     45  O   PHE A   3       6.054  -3.764   2.127  1.00 15.73           O
ATOM     46  CB  PHE A   3       6.202  -2.245   4.726  1.00  9.86           C
ATOM     47  CG  PHE A   3       6.569  -1.075   5.626  1.00 16.59           C
ATOM     48  CD1 PHE A   3       5.691  -0.016   5.819  1.00 15.64           C
ATOM     49  CD2 PHE A   3       7.792  -1.043   6.283  1.00 17.53           C
ATOM     50  CE1 PHE A   3       6.029   1.045   6.643  1.00 20.59           C
ATOM     51  CE2 PHE A   3       8.126   0.021   7.104  1.00 16.06           C
ATOM     52  CZ  PHE A   3       7.245   1.061   7.284  1.00 27.58           C
ATOM     62  N   LEU A   4       6.108  -1.713   1.139  1.00 11.39           N
ATOM     63  CA  LEU A   4       6.537  -2.243  -0.180  1.00 11.21           C
ATOM     64  C   LEU A   4       7.941  -1.712  -0.503  1.00 11.95           C
ATOM     65  O   LEU A   4       8.096  -0.473  -0.435  1.00 14.74           O
ATOM     66  CB  LEU A   4       5.529  -1.818  -1.242  1.00 14.40           C
ATOM     67  CG  LEU A   4       4.250  -2.657  -1.311  1.00 12.99           C
ATOM     68  CD1 LEU A   4       3.455  -2.355  -2.566  1.00 17.68           C
ATOM     69  CD2 LEU A   4       4.571  -4.136  -1.221  1.00  9.91           C
TER
END
'''

# Tyr A 2 of 1l9g (P 43 21 2): OH is 1.90 A from its own mate
tyr_str = '''\
CRYST1   60.500   60.500  127.400  90.00  90.00  90.00 P 43 21 2     8
ATOM      9  N   TYR A   2      45.839  21.043  91.803  1.00 53.70           N
ATOM     10  CA  TYR A   2      45.525  21.541  93.128  1.00 51.15           C
ATOM     11  C   TYR A   2      46.765  22.026  93.852  1.00 48.08           C
ATOM     12  O   TYR A   2      47.863  21.526  93.617  1.00 48.97           O
ATOM     13  CB  TYR A   2      44.832  20.452  93.934  1.00 52.59           C
ATOM     14  CG  TYR A   2      43.446  20.869  94.302  1.00 55.54           C
ATOM     15  CD1 TYR A   2      42.674  21.613  93.410  1.00 57.04           C
ATOM     16  CD2 TYR A   2      42.909  20.563  95.543  1.00 56.07           C
ATOM     17  CE1 TYR A   2      41.404  22.049  93.748  1.00 57.72           C
ATOM     18  CE2 TYR A   2      41.635  20.992  95.896  1.00 57.12           C
ATOM     19  CZ  TYR A   2      40.887  21.738  94.993  1.00 57.56           C
ATOM     20  OH  TYR A   2      39.628  22.181  95.335  1.00 56.48           O
END
'''

# on the twofold axis (along b through the origin): C1 and its H1; beside
# it: H2, 0.2 A from its own mate, and its parent C2
axis_str = '''\
CRYST1   16.361    9.585   22.352  90.00 109.62  90.00 P 1 2 1
HETATM    1  C1  BNZ A   1       0.000   6.390   0.000  1.00 10.00           C
HETATM    2  C2  BNZ A   1       1.030   4.000   0.000  1.00 10.00           C
HETATM    3  H1  BNZ A   1       0.000   7.320   0.000  1.00 10.00           H
HETATM    4  H2  BNZ A   1       0.100   4.000   0.000  1.00 10.00           H
END
'''

CAUSE = "a polymer file may not read back: left out"
AXIS_CELL = "CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1 2 1"

def on_axis(lines, x0, z0):
  """the atom lines in AXIS_CELL, with (x0, y, z0) on the twofold along y"""
  def line(l):
    x, y, z = [float(l[i:i+8]) for i in (30, 38, 46)]
    return l[:30] + "%8.3f%8.3f%8.3f" % (x - x0, y, z - z0) + l[54:]
  return "\n".join([AXIS_CELL] + [line(l) for l in lines] + ["END", ""])

def moved(text, dx):
  """every atom moved by dx along x"""
  return "".join([l[:30] + "%8.3f" % (float(l[30:38]) + dx) + l[38:] + "\n"
    if l.startswith(("ATOM", "HETATM")) else l + "\n"
    for l in text.splitlines()])

def with_occupancy(text, occ):
  return "".join([l[:54] + "%6.2f" % occ + l[60:] + "\n"
    if l.startswith(("ATOM", "HETATM")) else l + "\n"
    for l in text.splitlines()])

def reduce2_on(text, *args, **kw):
  """mmtbx.reduce2 on the model: the written file and the description; with
  log=True also the log; name: the file name of the input (in.pdb)"""
  log = StringIO() if kw.get("log") else null_out()
  with tempfile.TemporaryDirectory() as tmp:
    fn_in, fn_out, fn_desc = [os.path.join(tmp, fn) for fn in (
      kw.get("name", "in.pdb"), "out.pdb", "out.txt")]
    with open(fn_in, "w") as f:
      f.write(text)
    run_program(program_class=reduce2.Program, logger=log, args=[
      fn_in, "output.filename=" + fn_out,
      "output.description_file_name=" + fn_desc] + list(args))
    with open(fn_out) as f:
      out = f.read()
    with open(fn_desc) as f:
      desc = f.read()
  if kw.get("log"): return out, desc, log.getvalue()
  return out, desc

def hierarchy_of(text):
  return iotbx.pdb.input(source_info=None, lines=text.splitlines()
    ).construct_hierarchy()

def h_names(text, resseq):
  h = hierarchy_of(text)
  return sorted(a.name.strip() for a in h.atoms()
    if a.element.strip() in ("H", "D")
    and a.parent().parent().resseq_as_int() == resseq)

def atom(text, resseq, name):
  h = hierarchy_of(text)
  found = [a for a in h.atoms() if a.name.strip() == name
    and a.parent().parent().resseq_as_int() == resseq]
  assert len(found) == 1, (resseq, name, len(found))
  return found[0]

def reads_back(text):
  """a plain process() takes the file, and every X-H length is the one of
  its restraints. The processed model"""
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=text.splitlines()), log=null_out())
  model.process(make_restraints=True)
  atoms = model.get_hierarchy().atoms()
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  n = 0
  for p in simple:
    pair = [atoms[i] for i in p.i_seqs]
    if [a for a in pair if a.element.strip() in ("H", "D")]:
      n += 1
      assert abs(pair[0].distance(pair[1]) - p.distance_ideal) < 0.005, (
        pair[0].id_str(), pair[1].id_str(), pair[0].distance(pair[1]))
  assert n > 0
  return model

def assert_left_out(out, desc, resseq, h, others, parent, distance, n_h):
  """h is not written, the other H of the residue are; the file reads back;
  the description lists h in H atoms not placed, with its parent"""
  assert h_names(out, resseq) == others, h_names(out, resseq)
  assert len([a for a in hierarchy_of(out).atoms()
    if a.element.strip() in ("H", "D")]) == n_h
  reads_back(out)
  assert "H atoms not placed: 1 H, 1 residue" in desc, desc
  assert CAUSE in desc, desc
  line = "%s on %s (%s %s A from its own symmetry mate)" % (h, parent, parent,
    distance)
  assert desc.count(line) == 1, desc
  assert "What to do: Look at the contact" in desc, desc

phe_h = ["H1", "H2", "H3", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HZ"]

def test_riding_h():
  """HE2 of Phe A 1, riding on CE2, would be 0.47 A from its own mate"""
  out, desc = reduce2_on(flfl_str)
  assert_left_out(out, desc, 1, "HE2", phe_h, "CE2", "2.31", 41)
  assert "PHE A 1: HE2 on CE2" in desc, desc

def test_rotator():
  """HH of Tyr A 2: the Optimizer turns it to 0.24 A from its own mate"""
  out, desc = reduce2_on(tyr_str)
  assert_left_out(out, desc, 2, "HH", ["H", "HA", "HB2", "HB3", "HD1", "HD2",
    "HE1", "HE2"], "OH", "1.90", 8)

def test_just_over_the_limit():
  """every atom 0.03 A along -x: HE2 is 0.53 A from its mate and written"""
  out, desc = reduce2_on(moved(flfl_str, -0.03))
  assert h_names(out, 1) == sorted(phe_h + ["HE2"]), h_names(out, 1)
  assert CAUSE not in desc and "not placed" not in desc, desc
  reads_back(out)

def test_occupancy_below_one():
  """occupancy 0.5: no atom is on a special position for cctbx; HE2 is
  written where riding puts it, 0.93 A from CE2"""
  out, desc = reduce2_on(with_occupancy(flfl_str, 0.5))
  assert h_names(out, 1) == sorted(phe_h + ["HE2"]), h_names(out, 1)
  assert CAUSE not in desc, desc
  assert abs(atom(out, 1, "HE2").distance(atom(out, 1, "CE2")) - 0.93) < 0.002
  reads_back(out)

def test_parent_on_the_axis():
  """an H on the axis that its parent is on belongs there and stays; the H
  beside it, whose parent is off the axis, goes. On the function: placement
  puts no H on a parent on a special position"""
  inp = iotbx.pdb.input(source_info=None, lines=axis_str.splitlines())
  h = inp.construct_hierarchy()
  result = reduce_hydrogen.leave_out_h_on_own_mate(h, inp.crystal_symmetry())
  assert [a.name.strip() for a in h.atoms()] == ["C1", "C2", "H1"]
  assert [r.record.h_name for r in result.left_out] == ["H2"]
  assert result.left_out[0].record.detail == \
    "C2 2.06 A from its own symmetry mate", result.left_out[0].record.detail
  assert result.kept == []

def test_parent_at_an_intersection_of_axes():
  """H1 at the origin, where the axes meet, C1 on one of them: the distance
  is the one to the mate of C1 by the operators that move C1, not 0.00"""
  for symbol in ("P 2 2 2", "P 4 2 2"):
    h = hierarchy_of(axis_str)
    atoms = dict((a.name.strip(), a) for a in h.atoms())
    atoms["C1"].xyz = (0, 0, 0.93)
    atoms["H1"].xyz = (0, 0, 0)
    result = reduce_hydrogen.leave_out_h_on_own_mate(h,
      crystal.symmetry((40, 40, 40, 90, 90, 90), symbol))
    details = [e.record.detail for e in result.left_out
      if e.record.h_name == "H1"]
    assert details == ["C1 1.86 A from its own symmetry mate"], details

def test_approach_place():
  out, desc = reduce2_on(flfl_str, "approach=place")
  assert_left_out(out, desc, 1, "HE2", phe_h, "CE2", "2.31", 41)

def test_library_path():
  """place_and_optimize_hydrogens(): HE2 is not in the returned model, and
  the log has a line on it"""
  dm = DataManager(["model"])
  dm.process_model_str("flfl.pdb", flfl_str)
  log = StringIO()
  model = place_and_optimize_hydrogens(model=dm.get_model(), log=log)
  names = sorted(a.name.strip() for a in model.get_hierarchy().atoms()
    if a.element.strip() == "H" and a.parent().parent().resseq_as_int() == 1)
  assert names == phe_h, names
  assert model.get_hd_selection().count(True) == 41
  lines = [l for l in log.getvalue().splitlines() if "HE2" in l]
  assert len(lines) == 1 and "own symmetry mate" in lines[0], log.getvalue()

def test_supplied_h():
  """an H of the input that is 0.47 A from its own mate, approach=optimize:
  it stays, and the description says that the file may not read back"""
  with_h, unused = reduce2_on(with_occupancy(flfl_str, 0.5))
  supplied = with_occupancy(with_h, 1)
  assert "HE2" in h_names(supplied, 1)
  out, desc = reduce2_on(supplied, "approach=optimize")
  assert h_names(out, 1) == sorted(phe_h + ["HE2"]), h_names(out, 1)
  assert "H atoms not placed" not in desc, desc
  assert desc.count("HE2 on CE2 (CE2 2.31 A from its own symmetry mate)"
    ) == 1, desc
  assert "may not read back" in desc, desc

def test_neutron_option():
  """neutron_option=all_d: neither HE2 nor DE2 is written, and the check
  of the neutron output passes"""
  out, desc = reduce2_on(flfl_str, "neutron_option=all_d")
  names = h_names(out, 1)
  assert "DE1" in names and "DZ" in names, names
  assert "HE2" not in names and "DE2" not in names, names
  assert len(names) == len(phe_h), names
  assert CAUSE in desc, desc

if __name__ == "__main__":
  test_riding_h()
  test_rotator()
  test_just_over_the_limit()
  test_occupancy_below_one()
  test_parent_on_the_axis()
  test_parent_at_an_intersection_of_axes()
  test_approach_place()
  test_library_path()
  test_supplied_h()
  test_neutron_option()
  print("OK")
