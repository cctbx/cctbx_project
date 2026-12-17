"""
mmtbx.validation.clashscore2 with clash_overlap=line_dot: one dot per pair of
atoms on the line between their centres (the line dot) decides, in place of the
dots of probe2. Two very close heavy atoms are a clash without it. With the
default (dots) nothing changes. short_hydrogen_bonds: two rules for hydrogen
bonds that are too short, with line_dot.
"""
import itertools
import json
import math
import os
import pickle
import shutil
import tempfile
from io import StringIO
from iotbx.data_manager import DataManager
import iotbx.phil
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
from scitbx.matrix import col
from mmtbx.probe import Helpers
from mmtbx.validation import clashscore2 as cs2

ALL_VALUES = ("dots", "line_dot")
RULES = ("none", "through_h", "heavy_atoms")

# 1ubq, H from mmtbx.reduce2
leu_str = """\
ATOM   1131  N   LEU A  71      32.763  35.831  23.090  1.00 12.71           N
ATOM   1132  CA  LEU A  71      34.145  35.472  23.481  1.00 16.06           C
ATOM   1133  C   LEU A  71      34.239  35.353  24.979  1.00 18.09           C
ATOM   1134  O   LEU A  71      33.707  36.197  25.728  1.00 19.26           O
ATOM   1135  CB  LEU A  71      35.114  36.564  22.907  1.00 17.10           C
ATOM   1136  CG  LEU A  71      35.926  35.979  21.737  1.00 19.37           C
ATOM   1137  CD1 LEU A  71      35.003  35.084  20.920  1.00 17.51           C
ATOM   1138  CD2 LEU A  71      36.533  37.087  20.917  1.00 19.57           C
ATOM   1139  H   LEU A  71      32.592  36.673  23.124  1.00 12.71           H
ATOM   1140  HA  LEU A  71      34.416  34.614  23.119  1.00 16.06           H
ATOM   1141  HB2 LEU A  71      34.599  37.320  22.584  1.00 17.10           H
ATOM   1142  HB3 LEU A  71      35.728  36.853  23.601  1.00 17.10           H
ATOM   1143  HG  LEU A  71      36.669  35.442  22.053  1.00 19.37           H
ATOM   1144 HD11 LEU A  71      34.263  35.615  20.585  1.00 17.51           H
ATOM   1145 HD12 LEU A  71      35.503  34.708  20.178  1.00 17.51           H
ATOM   1146 HD13 LEU A  71      34.669  34.372  21.488  1.00 17.51           H
ATOM   1147 HD21 LEU A  71      37.119  37.614  21.483  1.00 19.57           H
ATOM   1148 HD22 LEU A  71      37.039  36.698  20.187  1.00 19.57           H
ATOM   1149 HD23 LEU A  71      35.822  37.646  20.566  1.00 19.57           H
"""

arg_str = """\
ATOM   1150  N   ARG A  72      34.930  34.384  25.451  1.00 21.47           N
ATOM   1151  CA  ARG A  72      35.161  34.174  26.896  1.00 25.83           C
ATOM   1152  C   ARG A  72      36.671  34.296  27.089  1.00 27.74           C
ATOM   1153  O   ARG A  72      37.305  33.233  26.795  1.00 30.65           O
ATOM   1154  CB  ARG A  72      34.717  32.760  27.286  1.00 28.49           C
ATOM   1155  CG  ARG A  72      35.752  32.054  28.160  1.00 31.79           C
ATOM   1156  CD  ARG A  72      35.612  30.577  28.044  1.00 34.05           C
ATOM   1157  NE  ARG A  72      35.040  30.252  26.730  1.00 35.08           N
ATOM   1158  CZ  ARG A  72      34.338  29.103  26.650  1.00 34.67           C
ATOM   1159  NH1 ARG A  72      34.110  28.437  27.768  1.00 35.02           N
ATOM   1160  NH2 ARG A  72      34.014  28.657  25.457  1.00 34.97           N
ATOM   1161  H   ARG A  72      35.309  33.787  24.961  1.00 21.47           H
ATOM   1162  HA  ARG A  72      34.671  34.801  27.451  1.00 25.83           H
ATOM   1163  HB2 ARG A  72      33.886  32.813  27.783  1.00 28.49           H
ATOM   1164  HB3 ARG A  72      34.589  32.233  26.482  1.00 28.49           H
ATOM   1165  HG2 ARG A  72      36.644  32.303  27.873  1.00 31.79           H
ATOM   1166  HG3 ARG A  72      35.620  32.305  29.088  1.00 31.79           H
ATOM   1167  HD2 ARG A  72      36.482  30.155  28.122  1.00 34.05           H
ATOM   1168  HD3 ARG A  72      35.019  30.246  28.737  1.00 34.05           H
ATOM   1169  HE  ARG A  72      35.147  30.766  26.049  1.00 35.08           H
ATOM   1170 HH11 ARG A  72      34.406  28.739  28.517  1.00 35.02           H
ATOM   1171 HH12 ARG A  72      33.665  27.701  27.747  1.00 35.02           H
ATOM   1172 HH21 ARG A  72      34.249  29.095  24.756  1.00 34.97           H
ATOM   1173 HH22 ARG A  72      33.567  27.927  25.378  1.00 34.97           H
"""

# 8jjc, parts of residues, H from mmtbx.reduce2: SER OG - GLU OE1 2.17 A
ser_glu_str = """\
ATOM   2676  CA  SER A 178      16.607  70.310  51.210  1.00 59.64           C
ATOM   2679  CB  SER A 178      17.563  69.608  52.173  1.00 59.80           C
ATOM   2680  OG  SER A 178      18.753  69.243  51.498  1.00 57.54           O
ATOM   2682  HA  SER A 178      17.072  71.048  50.786  1.00 59.64           H
ATOM   2683  HB2 SER A 178      17.782  70.211  52.901  1.00 59.80           H
ATOM   2684  HB3 SER A 178      17.136  68.809  52.520  1.00 59.80           H
ATOM   2685  HG  SER A 178      19.160  68.651  51.933  1.00 57.54           H
ATOM   2747  CG  GLU A 183      22.358  68.165  52.821  1.00 53.26           C
ATOM   2748  CD  GLU A 183      21.201  69.116  53.080  1.00 60.87           C
ATOM   2749  OE1 GLU A 183      20.049  68.635  53.129  1.00 67.93           O
ATOM   2750  OE2 GLU A 183      21.439  70.335  53.249  1.00 55.51           O
ATOM   2755  HG2 GLU A 183      23.107  68.686  52.491  1.00 53.26           H
ATOM   2756  HG3 GLU A 183      22.076  67.525  52.148  1.00 53.26           H
"""

# 8jjc: SER HG - SER HG overlap by 0.60 A, no dot of the pattern between them
ser_ser_str = """\
ATOM   8780  CA  SER B 145      22.567  48.455  21.609  1.00 48.42           C
ATOM   8783  CB  SER B 145      21.933  47.070  21.583  1.00 50.65           C
ATOM   8784  OG  SER B 145      22.282  46.363  22.756  1.00 52.33           O
ATOM   8786  HA  SER B 145      22.379  48.871  22.465  1.00 48.42           H
ATOM   8787  HB2 SER B 145      20.968  47.160  21.539  1.00 50.65           H
ATOM   8788  HB3 SER B 145      22.257  46.584  20.808  1.00 50.65           H
ATOM   8789  HG  SER B 145      22.647  46.882  23.307  1.00 52.33           H
ATOM   9456  CA  SER B 188      24.602  46.037  26.662  1.00 47.83           C
ATOM   9459  CB  SER B 188      23.388  46.652  25.966  1.00 51.47           C
ATOM   9460  OG  SER B 188      23.508  46.596  24.555  1.00 53.68           O
ATOM   9462  HA  SER B 188      25.403  46.431  26.282  1.00 47.83           H
ATOM   9463  HB2 SER B 188      22.594  46.162  26.232  1.00 51.47           H
ATOM   9464  HB3 SER B 188      23.310  47.580  26.236  1.00 51.47           H
ATOM   9465  HG  SER B 188      23.200  45.869  24.269  1.00 53.68           H
"""

# 8jjc: LYS O - THR HG1 1.37 A
lys_thr_str = """\
ATOM  29591  CA  LYS F  79      16.326  66.332  97.000  1.00 86.73           C
ATOM  29592  C   LYS F  79      15.275  67.220  96.346  1.00 82.44           C
ATOM  29593  O   LYS F  79      15.242  68.428  96.603  1.00 83.01           O
ATOM  29600  HA  LYS F  79      16.549  66.718  97.862  1.00 86.73           H
ATOM  29676  CB  THR F  83      15.992  71.524  97.033  1.00 81.36           C
ATOM  29677  OG1 THR F  83      15.744  70.445  96.121  1.00 83.34           O
ATOM  29678  CG2 THR F  83      17.184  71.192  97.925  1.00 80.23           C
ATOM  29681  HB  THR F  83      16.216  72.323  96.530  1.00 81.36           H
ATOM  29682  HG1 THR F  83      15.673  69.722  96.543  1.00 83.34           H
ATOM  29683 HG21 THR F  83      16.996  70.397  98.448  1.00 80.23           H
ATOM  29684 HG22 THR F  83      17.971  71.032  97.381  1.00 80.23           H
ATOM  29685 HG23 THR F  83      17.363  71.930  98.528  1.00 80.23           H
"""

# 5ogx: ASP OD1 - HOH O 2.20 A
asp_hoh_str = """\
ATOM    167  CA  ASP A  13      20.763  21.626  45.537  1.00 29.26           C
ATOM    170  CB  ASP A  13      21.089  20.203  45.985  1.00 38.36           C
ATOM    171  CG  ASP A  13      22.007  20.193  47.188  1.00 49.25           C
ATOM    172  OD1 ASP A  13      23.195  20.549  47.025  1.00 47.57           O
ATOM    173  OD2 ASP A  13      21.534  19.868  48.298  1.00 55.37           O
ATOM    175  HA  ASP A  13      21.622  22.064  45.434  1.00 29.26           H
ATOM    176  HB2 ASP A  13      20.267  19.747  46.225  1.00 38.36           H
ATOM    177  HB3 ASP A  13      21.531  19.732  45.261  1.00 38.36           H
HETATM 5153  O   HOH A 502      24.676  19.942  45.514  1.00 46.54           O
"""

leu_arg_str = leu_str + arg_str

def atom_line(serial, name, resname, chain, resseq, xyz, element, altloc=" ",
              occ=1.0):
  return ("%-6s%5d %-4s%s%3s %s%4d    %8.3f%8.3f%8.3f%6.2f 20.00"
    "          %2s\n") % ("ATOM", serial, name, altloc, resname, chain, resseq,
    xyz[0], xyz[1], xyz[2], occ, element)

def water(serial, xyz):
  """A water whose H point away from the origin, along x."""
  x, y, z = xyz
  return (atom_line(serial, " O", "HOH", "W", serial, (x, y, z), "O")
    + atom_line(serial + 1, " H1", "HOH", "W", serial, (x+0.6, y+0.75, z), "H")
    + atom_line(serial + 2, " H2", "HOH", "W", serial, (x+0.6, y-0.75, z), "H"))

def two_cb(v, altlocs=("A", "A"), occ=1.0):
  """Two carbon atoms (radius 1.7 A), the second at v from the first. The
  water far away has the H that keep the H of the input."""
  if altlocs is None:
    altlocs = (" ", " ")
  return (
    atom_line(1, " CB", "ALA", "A", 1, (0, 0, 0), "C", altlocs[0], occ)
    + atom_line(2, " CB", "ALA", "B", 2, v, "C", altlocs[1], occ)
    + water(10, (20, 0, 0)))

# centre overlap 0.410 A, the deepest dot of the pattern has 0.394 A
BETWEEN_DOTS = (-1.786, 0.699, -2.294)

def score(text, allowance=None, **kw):
  """allowance: that of probe2 for a hydrogen bond without two charges"""
  dm = DataManager(["model"])
  dm.process_model_str("model", text)
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  if allowance is not None:
    params.uncharged_hydrogen_cutoff = allowance
  return cs2.clashscore2(params, data_manager=dm, out=null_out(),
    keep_hydrogens=True, **kw)

_runs = {}

def scored(text, clash_overlap, rule="none"):
  """One run per text and values, for results that are only read."""
  key = (text, clash_overlap, rule)
  if key not in _runs:
    _runs[key] = score(text, clash_overlap=clash_overlap,
      short_hydrogen_bonds=rule)
  return _runs[key]

def label(a):
  return "%s %s %s" % (a.resname.strip(), str(a.resseq).strip(),
    a.name.strip())

def pairs_of(clashes):
  """{(atom 1, atom 2): overlap, positive}"""
  ret = {}
  for c in clashes:
    key = tuple(sorted(label(a) for a in c.atoms_info))
    assert key not in ret, key
    ret[key] = -c.overlap
  return ret

def pairs(text, clash_overlap, rule="none"):
  return pairs_of(scored(text, clash_overlap, rule).results)

def text_of(result):
  s = StringIO()
  result.show_old_output(out=s)
  result.show(out=s)
  return s.getvalue()

def snapshot(result):
  """Text, JSON and attributes of a result."""
  return dict(text=text_of(result), json=result.as_JSON(),
    clashscore=result.clashscore, clash_dict=dict(result.clash_dict),
    clashscore_b_cutoff=result.clashscore_b_cutoff,
    n_outliers=result.n_outliers, coot=result.as_coot_data(),
    list_dict=dict((k, [(c.id_str(), c.overlap, c.max_b_factor, tuple(c.xyz),
      c.probe_type, c.outlier) for c in v])
      for k, v in result.list_dict.items()))

def test_default_is_dots():
  """Nothing changes: without the keyword and with 'dots'."""
  text = leu_arg_str + asp_hoh_str
  absent = snapshot(score(text, b_factor_cutoff=18))
  dots = snapshot(score(text, b_factor_cutoff=18, clash_overlap="dots"))
  assert absent == dots
  assert "clash_overlap" not in absent["json"]
  print("test_default_is_dots OK")

def test_between_the_dots():
  """Centre overlap just over 0.4 A, and no dot of the pattern reaches
  0.4 A: a clash only with the line dot, with the overlap of the line dot."""
  text = two_cb(BETWEEN_DOTS)
  expected = 2*1.7 - math.sqrt(sum(x*x for x in BETWEEN_DOTS))
  assert 0.4 < expected < 0.415, expected
  assert pairs(text, "dots") == {}
  r = scored(text, "line_dot")
  found = pairs_of(r.results)
  assert list(found) == [("ALA 1 CB", "ALA 2 CB")], found
  assert approx_equal(found[("ALA 1 CB", "ALA 2 CB")], expected, eps=6e-4)
  # two atoms count (no water)
  assert approx_equal(r.clashscore, 500.)
  # the clash point is the line dot: on the line, 1.7 A from one centre
  x = r.results[0].xyz
  from_1 = math.sqrt(sum(a*a for a in x))
  from_2 = math.sqrt(sum((a-b)**2 for a, b in zip(x, BETWEEN_DOTS)))
  assert approx_equal(from_1 + from_2, 3.4 - expected, eps=2e-3)
  assert approx_equal(max(from_1, from_2), 1.7, eps=2e-3)
  print("test_between_the_dots OK")

def test_pair_without_a_dot():
  """The line dot is tested for every pair that is near enough, not only for
  those that have a dot of the pattern."""
  pair = ("SER 145 HG", "SER 188 HG")
  assert pair not in pairs(apart_str, "dots")
  found = pairs(apart_str, "line_dot")
  assert approx_equal(found.get(pair, 0), 0.598, eps=1.1e-3), found
  print("test_pair_without_a_dot OK")

def test_h_pair_five_bonds_apart():
  """LEU HA - HD13: the line dot lies inside a bonded atom on both sides.
  line_dot drops the pair."""
  pair = ("LEU 71 HA", "LEU 71 HD13")
  text = leu_arg_str + ser_glu_str
  assert approx_equal(pairs(text, "dots")[pair], 0.451)
  assert list(pairs(text, "line_dot")) == [("ARG 72 HG2", "ARG 72 O")]
  print("test_h_pair_five_bonds_apart OK")

def test_heavy_atoms_behind_a_hydrogen_bond():
  """SER OG - GLU OE1 with HG between them."""
  pair = ("GLU 183 OE1", "SER 178 OG")
  # The ARG is far away. Without it the small overlaps and the bumps of this
  # pair are consecutive runs, and are merged into one that is no bump.
  text = leu_arg_str + ser_glu_str
  assert approx_equal(pairs(text, "dots")[pair], 0.627, eps=1.1e-3)
  assert list(pairs(text, "line_dot")) == [("ARG 72 HG2", "ARG 72 O")]
  print("test_heavy_atoms_behind_a_hydrogen_bond OK")

def test_pair_with_hydrogen_bond_dots():
  """LYS O - THR HG1: the line dot overlaps by 0.485 A after the allowance
  for hydrogen bonds. It is no clash with any value: the pair also has
  hydrogen-bond dots, and with line_dot the two are partners."""
  for value in ALL_VALUES:
    assert ("LYS 79 O", "THR 83 HG1") not in pairs(apart_str, value), value
  print("test_pair_with_hydrogen_bond_dots OK")

def test_water():
  """No line dot on water: a pair with water is judged from the other atom.
  CB - O: the line dot on CB is kept. ASP OD1 - O: that on OD1 is nearer to
  a Phantom Hydrogen of the water, that on O would be kept."""
  v = (2.65, 0., 0.)
  text = (atom_line(1, " CB", "ALA", "A", 1, (0, 0, 0), "C")
    + atom_line(2, " CB", "ALA", "B", 2, (0, 20, 0), "C") + water(10, v))
  found = pairs(text, "line_dot")
  assert list(found) == [("ALA 1 CB", "HOH 10 O")], found
  assert approx_equal(found[("ALA 1 CB", "HOH 10 O")], 1.7 + 1.4 - 2.65)
  pair = ("ASP 13 OD1", "HOH 502 O")
  dots = pairs(apart_str, "dots")
  assert pair in dots, dots
  assert pair not in pairs(apart_str, "line_dot")
  print("test_water OK")

def test_occupancy_and_altloc():
  """The rules of probe2 for the pattern hold for the line dot: no overlap
  where one altloc is blank and the occupancies sum to 1 or less, none
  between two altlocs."""
  text = ensemble([two_cb(BETWEEN_DOTS, **kw) for kw in (
    dict(altlocs=None, occ=0.5), dict(altlocs=None, occ=0.51),
    dict(altlocs=("A", "A"), occ=0.5), dict(altlocs=("A", "B"), occ=0.6))])
  found = [len(x) for x in overlaps(text, "line_dot")]
  assert found == [0, 1, 1, 0], found
  print("test_occupancy_and_altloc OK")

def ensemble(texts):
  """One MODEL per text."""
  return "".join("MODEL     %4d\n%sENDMDL\n" % (n + 1, t)
    for n, t in enumerate(texts)) + "END\n"

def shifted(text, dx, chains=None, resseq=0):
  """text moved along x, with other chain names and residue numbers"""
  out = ""
  for line in text.splitlines():
    chain = (chains or {}).get(line[21], line[21])
    out += "%s%s%4d%s%8.3f%s\n" % (line[:21], chain,
      int(line[22:26]) + resseq, line[26:30], float(line[30:38]) + dx,
      line[38:])
  return out

def overlaps(text, value, **kw):
  """The overlaps of the clashes, a list per MODEL"""
  r = score(text, clash_overlap=value, **kw) if kw else scored(text, value)
  return [[-c.overlap for c in r.list_dict[k]] for k in sorted(r.list_dict)]

def test_centre_inside_the_other_sphere():
  """The overlap is r1 + r2 - d at every distance: 2.2 A for two C 1.2 A
  apart, where the line dot is 1.2 A deep, and 3.4 A for two at the same
  place. It is none with two altlocs, or where one altloc is blank and the
  occupancies sum to 1. A water 0.2 A from a C lies inside its sphere."""
  texts = [two_cb((d, 0., 0.), altlocs=None) for d in (1.2, 0.6, 0.2, 0.)]
  texts += [two_cb((d, 0., 0.), **kw) for d in (0.2, 0.)
    for kw in (dict(altlocs=("A", "B")), dict(altlocs=None, occ=0.5))]
  texts.append(atom_line(1, " CB", "ALA", "A", 1, (0, 0, 0), "C")
    + water(10, (0.2, 0., 0.)))
  found = overlaps(ensemble(texts), "line_dot")
  assert approx_equal(found[:4], [[2.2], [2.8], [3.2], [3.4]]), found
  assert found[4:8] == [[]] * 4, found
  assert approx_equal(max(found[8]), 1.7 + 1.4 - 0.2), found
  print("test_centre_inside_the_other_sphere OK")

def test_small_atom_inside_a_large_one():
  """A water O 0.2 A from SER CB lies inside its sphere, and the line dot of
  CB lies beyond the water: inside the bonded CA when the O is towards CA,
  nearer to another C, or free. All three are a clash, the two are very close.
  In place of the O an H of the water, which makes no dot either: that rule is
  for heavy atoms, so the first two are masked. An H at the same place has no
  line. No clash with a Phantom Hydrogen whose centre lies in the sphere of a
  C."""
  cb, ca = coordinates(ser_str, "CB"), coordinates(ser_str, "CA")
  v = (ca - cb).normalize()
  def towards(d, name):
    # the O or the H1 at d from CB, the O of that H1 on its other side
    text = atom_line(90, " O", "HOH", "W", 90, cb + d * v, "O")
    if name == "H1":
      o = cb + (d - math.copysign(0.97, d)) * v
      text = atom_line(90, " O", "HOH", "W", 90, o, "O") \
        + atom_line(92, " H1", "HOH", "W", 90, cb + d * v, "H")
    return ser_str + text
  third = atom_line(91, " CB", "ALA", "C", 91, cb - 3. * v, "C")
  r = scored(ensemble([
    towards(d, "O") + more
    + shifted(towards(d, "H1") + more, 40., {"A": "E", "W": "F", "C": "G"}, 1)
    for d, more in ((0.2, ""), (-0.2, third), (-0.2, ""), (0., ""))]),
    "line_dot")
  for pair, expected in ((("HOH 90 O", "SER 178 CB"), [True] * 4),
      (("HOH 91 H1", "SER 179 CB"), [False, False, True, True])):
    found = [pair in pairs_of(r.list_dict[k]) for k in sorted(r.list_dict)]
    assert found == expected, (pair, found)
  phantom = (24.44, 20.039, 45.755)     # of the water, towards OD1
  text = asp_hoh_str + atom_line(92, " CB", "ALA", "D", 92,
    col(phantom) + col((0., 0.2, 0.)), "C")
  found = pairs(text, "line_dot")
  assert ("ALA 92 CB", "HOH 502 O") in found, found
  assert not [p for p in found if "H?" in "".join(p)], found
  print("test_small_atom_inside_a_large_one OK")

def water_o(xyz):
  """A water without H. (Another atom must have the H that keep the H of the
  input.)"""
  return atom_line(90, " O", "HOH", "W", 90, xyz, "O")

def ca_cb(serial, chain, xyz, sign, altloc=" ", occ=1.0):
  """CB at xyz and its CA, which masks the line dot of CB along sign * x."""
  x, y, z = xyz
  return (atom_line(serial, " CA", "ALA", chain, serial,
      (x + sign * 0.9, y + sign * 1.24, z), "C", altloc, occ)
    + atom_line(serial + 1, " CB", "ALA", chain, serial, xyz, "C", altloc, occ))

def test_very_close_limit():
  """Two heavy atoms are very close when their distance is smaller than the
  smaller radius: two CB (1.7 A), CB and a water O (1.4 A). Their CA mask the
  line dots, so only very close pairs are a clash, wherever the model lies:
  just below the limit, not at it or above. (From 1.1 to 2.8 A along x the
  distance is 1.7 - 2e-16 A, from 2.7 to 4.1 A it is 1.4 - 4e-16 A.) None of
  them where the occupancies sum to 1, or with two altlocs."""
  far = water(10, (20, 0, 0))
  def two(d, altlocs=(" ", " "), occ=1.0):
    return (ca_cb(1, "A", (0, 0, 0), 1, altlocs[0], occ)
      + ca_cb(3, "B", (d, 0, 0), -1, altlocs[1], occ) + far)
  def with_o(d):
    return ca_cb(1, "A", (0, 0, 0), 1) + water_o((d, 0, 0)) + far
  for make, pair, limit, above in (
      (two, ("ALA 1 CB", "ALA 3 CB"), 1.7, 1.8),
      (with_o, ("ALA 1 CB", "HOH 90 O"), 1.4, 1.6)):
    texts = [shifted(make(d), dx) for d, dx in ((limit - 0.001, 0.),
      (limit, 0.), (limit, 1.1), (limit, 2.7), (limit + 0.001, 0.),
      (above, 0.))]
    r = scored(ensemble(texts), "line_dot")
    found = [pairs_of(r.list_dict[k]).get(pair, 0) for k in sorted(r.list_dict)]
    overlap = 1.7 + limit - (limit - 0.001)
    assert approx_equal(found, [overlap] + [0] * 5), (pair, found)
  found = overlaps(ensemble([two(1.2, occ=0.5), two(1.2, ("A", " "), 0.5),
    two(1.2, ("A", "B"), 0.6)]), "line_dot")
  assert found == [[]] * 3, found
  print("test_very_close_limit OK")

def test_very_close_and_bonded():
  """No clash of heavy atoms that are bonded, or bonded to the same atom, at a
  short distance: CA - CB 1.0 A, CA - OG 1.2 A, and two O that are bonded to
  one Zn (ionic), 1.2 A apart."""
  y = math.sqrt(1.9**2 - 0.6**2)
  text = (atom_line(1, " CA", "SER", "A", 1, (40, 0, 0), "C")
    + atom_line(2, " CB", "SER", "A", 1, (41, 0, 0), "C")
    + atom_line(3, " OG", "SER", "A", 1, (40.72, 0.96, 0), "O")
    + atom_line(4, " O", "GLY", "B", 2, (-0.6, y, 0), "O")
    + atom_line(5, " O", "GLY", "C", 3, (0.6, y, 0), "O")
    + water(10, (20, 0, 0)))
  assert list(pairs(text, "line_dot")) == [("GLY 2 O", "GLY 3 O")]
  text += atom_line(6, "ZN", "ZN", "D", 4, (0, 0, 0), "ZN")
  assert pairs(text, "line_dot") == {}
  print("test_very_close_and_bonded OK")

def test_very_close_hydrogen():
  """The rule is for heavy atoms. A water O on the bond CB - HB2, 0.8 A from
  HB2: CB masks the line dot of HB2, and the pair is no clash. CB and the O
  are one. The same with D."""
  h, cb = coordinates(leu_str, "HB2"), coordinates(leu_str, "CB")
  text = leu_str + water_o(h + 0.8 * (cb - h).normalize())
  with_d = "".join(
    (line[:12] + line[12:16].replace("H", "D") + line[16:76]
      + line[76:78].replace("H", "D") if line[17:20] == "LEU" else line) + "\n"
    for line in text.splitlines())
  assert with_d.count(" D\n") == text.count(" H\n") > 0
  for t, name in ((text, "HB2"), (with_d, "DB2")):
    found = pairs(t, "line_dot")
    assert ("HOH 90 O", "LEU 71 CB") in found, found
    assert ("HOH 90 O", "LEU 71 " + name) not in found, found
  print("test_very_close_hydrogen OK")

def test_very_close_partners():
  """A water O 0.8 A from a carbonyl O, two acceptors, is a clash with each
  rule for hydrogen bonds. So is one 0.8 A from an F, the one heavy atom that
  probe2 takes as a donor: overlap 1.19 + 1.4 - 0.8 A, less the allowance of
  0.6 A. The C bonded to F masks the line dot of F on one side. At 1.3 A the
  rules differ, as for an H and its acceptor."""
  text = leu_str + water_o(coordinates(leu_str, "O") + col((0.8, 0., 0.)))
  for n, x in ((1, 0.8), (2, -0.8), (3, -1.3)):
    text += shifted(atom_line(1, " F", "PFF", "A", 0, (0, 0, 0), "F")
      + atom_line(2, " CZ", "PFF", "A", 0, (1.36, 0, 0), "C")
      + water_o((x, 0, 0)), 50. + 20. * n, {"A": "BCD"[n-1], "W": "XYZ"[n-1]},
      n)
  for rule, overlap in (("none", 0), ("through_h", 0.69), ("heavy_atoms", 0)):
    found = pairs(text, "line_dot", rule)
    assert approx_equal([found.get(p, 0) for p in (("HOH 90 O", "LEU 71 O"),
      ("HOH 91 O", "PFF 1 F"), ("HOH 92 O", "PFF 2 F"),
      ("HOH 93 O", "PFF 3 F"))], [2.0, 1.19, 1.19, overlap], eps=2e-3), \
      (rule, found)
  print("test_very_close_partners OK")

def test_limit():
  """Two C are a clash at 3.000 A, the limit, wherever the model lies: at
  1.4 and 4.4 A along x the distance is 3 + 4e-16 A."""
  texts = [shifted(two_cb((d, 0., 0.), altlocs=None), dx)
           for d, dx in ((2.999, 0.), (3.000, 0.), (3.000, 0.5), (3.000, 1.4),
                         (3.001, 0.))]
  found = overlaps(ensemble(texts), "line_dot")
  assert approx_equal(found, [[0.401]] + [[0.400]]*3 + [[]]), found
  print("test_limit OK")

# 8jjc SER A 178 without GLU
ser_str = "".join(line + "\n" for line in ser_glu_str.splitlines()
  if line[17:20] == "SER")

def coordinates(text, name):
  for line in text.splitlines():
    if line[12:16].strip() == name:
      return col([float(line[30+8*k:38+8*k]) for k in range(3)])

def with_acceptor(text, donor, h, distance, angle=0., away_from="CB",
                  *more):
  """text and a lone carbonyl O at distance from the donor atom. angle, in
  degrees, is that between the H and the O, seen from the donor, in the plane
  of the atom away_from and on the side away from it."""
  d = coordinates(text, donor)
  u = (coordinates(text, h) - d).normalize()
  v = coordinates(text, away_from) - d
  v = -(v - u * v.dot(u)).normalize()
  a = math.radians(angle)
  o = d + (u * math.cos(a) + v * math.sin(a)) * distance
  return (text + atom_line(90, " O", "GLY", "B", 90, o, "O")), \
    (o - coordinates(text, h)).length()

# fixtures that are far apart, for tests that share their runs: a short
# hydrogen bond of 8jjc, a carboxylate with a water, two SER, a LEU with an O
# 2.6 A from CD1 on the line through HD11
apart_str = lys_thr_str + asp_hoh_str + ser_ser_str + shifted(
  with_acceptor(leu_str, "CD1", "HD11", 2.6, 0., "CG")[0], -60.,
  {"A": "L", "B": "M"})

def test_straight_hydrogen_bond():
  """H to O at 1.40 A: radii 1.05 and 1.40 A and the allowance of 0.6 A leave
  an overlap of 0.45 A. (H to O at 1.60 A: see test_program.)"""
  o_h = (coordinates(ser_str, "HG") - coordinates(ser_str, "OG")).length()
  pair = ("GLY 90 O", "SER 178 HG")
  heavy = ("GLY 90 O", "SER 178 OG")
  text, h_o = with_acceptor(ser_str, "OG", "HG", o_h + 1.40)
  assert approx_equal(h_o, 1.40)
  # a water as the acceptor makes no dots: the line dot on OG decides, and HG
  # is an atom bonded to OG
  text += shifted(text.replace("GLY B", "HOH B"), 25., {"A": "C", "B": "D"}, 1)
  assert pairs(text, "line_dot") == {}
  found = pairs(text, "line_dot", "through_h")
  assert sorted(found) == [pair, ("HOH 91 O", "SER 179 HG")], found
  assert approx_equal(found[pair], 0.45, eps=2e-3)
  found = pairs(text, "line_dot", "heavy_atoms")
  assert sorted(found) == [heavy, ("HOH 91 O", "SER 179 OG")], found
  assert approx_equal(found[heavy], 2.8 - o_h - 1.40, eps=2e-3)
  # a pair of 8jjc
  pair = ("LYS 79 O", "THR 83 HG1")
  assert approx_equal(pairs(apart_str, "line_dot", "through_h")[pair],
    0.485, eps=1.1e-3)
  print("test_straight_hydrogen_bond OK")

def two_ser_with_water():
  """Two SER, each with a water on the line O - H, 1.44 and 1.40 A from the
  H."""
  o_h = (coordinates(ser_str, "HG") - coordinates(ser_str, "OG")).length()
  first, second = [with_acceptor(ser_str, "OG", "HG", o_h + d)[0].replace(
    "GLY B", "HOH B") for d in (1.44, 1.40)]
  return first + shifted(second, 25., chains={"A": "C", "B": "D"}, resseq=1)

def test_hydrogen_bonds_in_all_orientations():
  """The two SER with a water. The same list in 24 orientations: in 20 of
  them the hydrogen-bond dots of the second are merged into a bump."""
  both = two_ser_with_water()
  for rule, expected in (("none", []),
      ("through_h", [("HOH 90 O", "SER 178 HG"), ("HOH 91 O", "SER 179 HG")]),
      ("heavy_atoms", [("HOH 90 O", "SER 178 OG"),
                       ("HOH 91 O", "SER 179 OG")])):
    # the LEU and the ARG are those of test_rotation, which has "none"
    text = both + (leu_arg_str if rule == "none" else "")
    r = scored(in_all_orientations(text), "line_dot", rule)
    found = [sorted(p for p in pairs_of(v) if "ARG" not in p[0])
             for v in r.list_dict.values()]
    assert found == [expected] * 24, (rule, found)
  print("test_hydrogen_bonds_in_all_orientations OK")

def test_partners_without_a_hydrogen_bond_dot():
  """With an allowance of 0 no dot is a hydrogen-bond dot. The H and its
  acceptor are partners all the same: no clash, except with through_h."""
  o_h = (coordinates(ser_str, "HG") - coordinates(ser_str, "OG")).length()
  text, h_o = with_acceptor(ser_str, "OG", "HG", o_h + 1.40)
  pair = ("GLY 90 O", "SER 178 HG")
  for rule, expected in (("none", {}), ("through_h", {pair: 1.05}),
                         ("heavy_atoms", None)):
    found = pairs_of(score(text, allowance=0., clash_overlap="line_dot",
      short_hydrogen_bonds=rule).results)
    if rule == "heavy_atoms":
      assert list(found) == [("GLY 90 O", "SER 178 OG")], found
    else:
      assert list(found) == list(expected), (rule, found)
      assert approx_equal(list(found.values()), list(expected.values()),
        eps=2e-3), (rule, found)
  # with dots the allowance of the caller is not used
  assert pairs_of(score(text, allowance=0.).results) == {}
  print("test_partners_without_a_hydrogen_bond_dot OK")

def test_charges():
  """pair_overlap() gives the overlap type and the gap of check_dot() for
  every donor, acceptor and charge. In a model: HG and O 1.20 A apart are
  partners when O has a charge, and a plain clash when both are negative."""
  import mmtbx_probe_ext as probeExt
  from libtbx import group_args
  import iotbx.pdb
  probe = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  atoms = iotbx.pdb.input(source_info=None, lines=two_cb((1.45, 0., 0.))
    ).construct_hierarchy().atoms()
  atoms.reset_i_seq()
  a, b = atoms[0], atoms[1]
  n_partners = 0
  for kinds in (((False, True), (True, False)), ((True, False), (False, True)),
                ((True, True), (True, False)), ((True, False), (True, False)),
                ((False, False), (False, True))):
    for charges in itertools.product((-1, 0, 1), repeat=2):
      extra = probeExt.ExtraAtomInfoMap([], [])
      for atom, radius, (acceptor, donor), charge in zip((a, b), (1.05, 1.40),
          kinds, charges):
        extra.setMappingFor(atom, probeExt.ExtraAtomInfo(radius, acceptor,
          donor, False, False, charge, ""))
      dot = Helpers.createDotScorer(extra, probe).check_dot(a, (1.05, 0., 0.),
        probe.probe_radius, [b], [], 0.5)
      overlap_type, gap, partners = cs2.pair_overlap(group_args(
        _extraAtomInfo=extra, params=group_args(probe=probe)), a, b)
      assert overlap_type == dot.overlapType, (kinds, charges)
      assert approx_equal(gap, dot.gap), (kinds, charges, gap, dot.gap)
      assert partners == (gap > -0.9), (kinds, charges, gap)
      n_partners += partners
  assert n_partners == 3 * 7, n_partners
  o_h = (coordinates(ser_str, "HG") - coordinates(ser_str, "OG")).length()
  text, h_o = with_acceptor(ser_str, "OG", "HG", o_h + 1.20)
  one = text.replace("           O\n", "           O1-\n")
  both = one.replace("           H\n", "           H1-\n")
  assert one != text and both != one
  # (no ensemble: each MODEL would get the charges of the first)
  found = overlaps(one, "line_dot") + overlaps(both, "line_dot")
  assert approx_equal(found, [[], [1.25]], eps=2e-3), found
  print("test_charges OK")

def test_bent_hydrogen_bond():
  """O to O at 2.2 A, the H 30 degrees off the line: H to O is 1.53 A. The
  H masks the line dot of the two O from both sides. (From 32 degrees on the
  one on the acceptor is nearer to the donor than to the H, and is kept.) An
  atom that is not the H still masks it. An ordinary hydrogen bond, O to O at
  2.8 A, is no clash with any rule."""
  heavy = ("GLY 90 O", "SER 178 OG")
  text, h_o = with_acceptor(ser_str, "OG", "HG", 2.2, angle=30.)
  assert 1.5 < h_o < 1.6, h_o
  middle = (coordinates(text, "OG") + coordinates(text, "O")) / 2
  far = middle + col((0., 30., 0.))
  ordinary = with_acceptor(ser_str, "OG", "HG", 2.8)[0]
  # a carbon atom far away, or on the line and nearer to the line dot of
  # either O
  text = ensemble([t + atom_line(91, " CB", "ALA", "C", 91, site, "C")
    for t, site in ((text, far), (text, middle), (ordinary, far))])
  for value in ALL_VALUES:
    assert overlaps(text, value)[2] == [], value
  for rule in RULES:
    r = scored(text, "line_dot", rule)
    found, behind, none = [pairs_of(r.list_dict[k])
                           for k in sorted(r.list_dict)]
    assert none == {}, (rule, none)
    assert heavy not in behind, (rule, behind)
    if rule == "heavy_atoms":
      assert list(found) == [heavy], found
      assert approx_equal(found[heavy], 0.6, eps=2e-3)
    else:
      assert found == {}, (rule, found)
  print("test_bent_hydrogen_bond OK")

def test_heavy_atoms_behind_a_carbon_bound_h():
  """LEU CD1 - O at 2.6 A with HD11 between them: HD11 is no donor and masks
  the line dot of CD1 and O with every rule."""
  for rule in RULES:
    found = pairs(apart_str, "line_dot", rule)
    assert ("GLY 90 O", "LEU 71 HD11") in found, (rule, found)
    assert ("GLY 90 O", "LEU 71 CD1") not in found, (rule, found)
  print("test_heavy_atoms_behind_a_carbon_bound_h OK")

def test_carboxylate_and_water():
  """ASP OD1 - HOH O at 2.20 A, the H between them is a Phantom Hydrogen."""
  pair = ("ASP 13 OD1", "HOH 502 O")
  for rule in ("none", "through_h"):
    assert pair not in pairs(apart_str, "line_dot", rule), rule
  found = pairs(apart_str, "line_dot", "heavy_atoms")
  assert approx_equal(found.get(pair, 0), 0.599, eps=1.1e-3), found
  print("test_carboxylate_and_water OK")

def test_short_hydrogen_bonds_option():
  """The default is none, for the list, the text and the JSON. The rules
  need line_dot. The value is in summary_results."""
  text = apart_str
  absent = snapshot(score(text, clash_overlap="line_dot"))
  assert snapshot(scored(text, "line_dot", "none")) == absent
  assert "short_hydrogen_bonds" not in absent["json"]
  for rule in ("through_h", "heavy_atoms"):
    try:
      score(leu_str, short_hydrogen_bonds=rule)
    except Sorry as e:
      assert "short_hydrogen_bonds" in str(e) and "line_dot" in str(e)
    else:
      raise AssertionError("no Sorry: %s" % rule)
    data = json.loads(scored(text, "line_dot", rule).as_JSON())
    summary = data["summary_results"][""]
    assert summary["clash_overlap"] == "line_dot", summary
    assert summary["short_hydrogen_bonds"] == rule, summary
  try:
    score(leu_str, clash_overlap="line_dot", short_hydrogen_bonds="all")
  except Sorry as e:
    assert "all" in str(e), str(e)
  else:
    raise AssertionError("no Sorry for an unknown value")
  r = scored(leu_str, "line_dot")
  state = r.__getstate__()
  del state["short_hydrogen_bonds"]
  old = cs2.clashscore2.__new__(cs2.clashscore2)
  old.__setstate__(state)
  assert old.short_hydrogen_bonds == "none"
  assert old.as_JSON() == r.as_JSON()
  print("test_short_hydrogen_bonds_option OK")

def rotations():
  """The 24 rotations that swap and negate axes, as (axis order, signs)."""
  ret = []
  for p in itertools.permutations(range(3)):
    parity = 1 if p in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
    for s in itertools.product((1, -1), repeat=3):
      if parity * s[0] * s[1] * s[2] == 1:
        ret.append((p, s))
  assert len(ret) == 24
  return ret

def in_all_orientations(text, n_max=24):
  """One MODEL per rotation, the first n_max of them. Only fields are swapped
  and negated: the coordinates are exact."""
  out = []
  for n, (p, s) in enumerate(rotations()[:n_max]):
    out.append("MODEL     %4d\n" % (n + 1))
    for line in text.splitlines():
      xyz = [float(line[30+8*k:38+8*k]) for k in range(3)]
      out.append(line[:30] + "%8.3f%8.3f%8.3f" % tuple(
        s[k] * xyz[p[k]] for k in range(3)) + line[54:] + "\n")
    out.append("ENDMDL\n")
  return "".join(out) + "END\n"

def test_rotation():
  """The clash list with line_dot does not depend on the orientation, that
  with dots does."""
  lists = {}
  for value, n in (("dots", 4), ("line_dot", 24)):
    # the run of test_hydrogen_bonds_in_all_orientations
    r = scored(in_all_orientations(two_ser_with_water() + leu_arg_str, n),
      value)
    assert len(r.list_dict) == n
    lists[value] = [pairs_of(v) for v in r.list_dict.values()]
  assert len(set(tuple(sorted(x)) for x in lists["dots"])) >= 2
  first = lists["line_dot"][0]
  assert list(first) == [("ARG 72 HG2", "ARG 72 O")], first
  for x in lists["line_dot"]:
    assert list(x) == list(first), x
    assert approx_equal(list(x.values()), list(first.values()))
  print("test_rotation OK")

def assert_sorry(word, **kw):
  try:
    score(leu_str, clash_overlap="line_dot", **kw)
  except Sorry as e:
    assert "clash_overlap" in str(e) and word in str(e), str(e)
  else:
    raise AssertionError("no Sorry: %s" % word)

def test_refusals():
  assert_sorry("fast", fast=True, condensed_probe=True)
  assert_sorry("condensed_probe", condensed_probe=True)
  cs2.probe_clashscore_manager.use_contact_records = False
  try:
    assert_sorry("use_contact_records")
  finally:
    cs2.probe_clashscore_manager.use_contact_records = True
  try:
    score(leu_str, clash_overlap="line_dots")
  except Sorry as e:
    assert "line_dots" in str(e), str(e)
  else:
    raise AssertionError("no Sorry for an unknown value")
  print("test_refusals OK")

def test_json_and_pickle():
  """The value is in summary_results, per MODEL. A result pickled before the
  option loads with the default."""
  text = two_cb(BETWEEN_DOTS)
  r = scored(text, "line_dot")
  data = json.loads(r.as_JSON())
  assert data["summary_results"] == {"": {"clashscore": 500.,
    "num_clashes": 1, "clash_overlap": "line_dot"}}, data["summary_results"]
  assert pickle.loads(pickle.dumps(r)).as_JSON() == r.as_JSON()
  r = scored(leu_str, "dots")
  state = r.__getstate__()
  del state["clash_overlap"]
  old = cs2.clashscore2.__new__(cs2.clashscore2)
  old.__setstate__(state)
  assert old.clash_overlap == "dots"
  assert old.as_JSON() == r.as_JSON()
  print("test_json_and_pickle OK")

def test_program():
  """The parameters of mmtbx.programs.clashscore2 reach the class."""
  from iotbx.cli_parser import run_program
  from mmtbx.programs import clashscore2
  tmp = tempfile.mkdtemp(prefix="tst_cs2_line_dot_")
  try:
    file_name = os.path.join(tmp, "leu.pdb")
    with open(file_name, "w") as f:
      f.write(leu_str)
    for args, value, n in (([], "dots", 1),
        (["clash_overlap=line_dot", "short_hydrogen_bonds=none"],
         "line_dot", 0)):
      log = StringIO()
      r = run_program(program_class=clashscore2.Program, logger=log,
        args=[file_name, "keep_hydrogens=True"] + args)
      assert r.clash_overlap == value, (args, r.clash_overlap)
      assert r.short_hydrogen_bonds == "none", r.short_hydrogen_bonds
      assert len(r.results) == n, (args, text_of(r))
      assert "\nclashscore = %.2f\n" % (n * 1000. / 19) in log.getvalue(), \
        log.getvalue()
    # the allowance: H to O at 1.60 A leaves 0.25 or 0.45 A
    o_h = (coordinates(ser_str, "HG") - coordinates(ser_str, "OG")).length()
    with open(file_name, "w") as f:
      f.write(with_acceptor(ser_str, "OG", "HG", o_h + 1.60)[0])
    for allowance, n in ((0.6, 0), (0.4, 1)):
      r = run_program(program_class=clashscore2.Program, logger=StringIO(),
        args=[file_name, "keep_hydrogens=True", "clash_overlap=line_dot",
              "short_hydrogen_bonds=through_h",
              "probe.uncharged_hydrogen_cutoff=%s" % allowance])
      assert r.short_hydrogen_bonds == "through_h"
      assert len(r.results) == n, (allowance, text_of(r))
  finally:
    shutil.rmtree(tmp)
  print("test_program OK")

if __name__ == "__main__":
  test_default_is_dots()
  test_between_the_dots()
  test_pair_without_a_dot()
  test_h_pair_five_bonds_apart()
  test_heavy_atoms_behind_a_hydrogen_bond()
  test_pair_with_hydrogen_bond_dots()
  test_water()
  test_occupancy_and_altloc()
  test_centre_inside_the_other_sphere()
  test_small_atom_inside_a_large_one()
  test_very_close_limit()
  test_very_close_and_bonded()
  test_very_close_hydrogen()
  test_very_close_partners()
  test_limit()
  test_straight_hydrogen_bond()
  test_hydrogen_bonds_in_all_orientations()
  test_partners_without_a_hydrogen_bond_dot()
  test_charges()
  test_bent_hydrogen_bond()
  test_heavy_atoms_behind_a_carbon_bound_h()
  test_carboxylate_and_water()
  test_short_hydrogen_bonds_option()
  test_rotation()
  test_refusals()
  test_json_and_pickle()
  test_program()
  print("OK")
