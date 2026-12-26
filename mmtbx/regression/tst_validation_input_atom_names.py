"""Validation names atoms as the input file does: the functions that add H
for it (mmtbx.hydrogens) give the symmetric atoms that placement renames to
IUPAC (Glu OE1/OE2, Arg NH1/NH2, the rings of Phe and Tyr, ...) their input
names again."""
from __future__ import absolute_import, division, print_function
from collections import Counter
from libtbx.utils import null_out
from mmtbx import hydrogens as reduce_switch
from mmtbx.regression.tst_reduce_switch import model_from_str

def input_names_str():
  """Cut from 5cvr with the names as deposited, which are not IUPAC in Arg
  189, Glu 190 and Phe 191. OE2 of Glu 190 is 2.28 A from OG1 of Thr 232.
  The water is added, 2.2 A from OE1 of Glu 190."""
  return """\
CRYST1   75.270   75.270  212.430  90.00  90.00  90.00 I 4 2 2
ATOM   1123  N   ARG A 189       4.517  11.422 -33.058  1.00 93.80           N
ATOM   1124  CA  ARG A 189       4.441  11.044 -34.456  1.00 86.94           C
ATOM   1125  C   ARG A 189       3.038  10.789 -34.974  1.00 84.04           C
ATOM   1126  O   ARG A 189       2.816  10.998 -36.160  1.00 78.71           O
ATOM   1127  CB  ARG A 189       5.329   9.834 -34.735  1.00 82.97           C
ATOM   1128  CG  ARG A 189       4.802   8.497 -34.386  1.00 89.42           C
ATOM   1129  CD  ARG A 189       5.841   7.449 -34.816  1.00 91.85           C
ATOM   1130  NE  ARG A 189       5.980   7.364 -36.272  1.00 88.44           N
ATOM   1131  CZ  ARG A 189       6.154   6.222 -36.933  1.00 82.46           C
ATOM   1132  NH1 ARG A 189       6.254   6.211 -38.262  1.00 68.60           N
ATOM   1133  NH2 ARG A 189       6.211   5.085 -36.256  1.00 84.68           N
ATOM   1134  N   GLU A 190       2.088  10.372 -34.138  1.00 80.85           N
ATOM   1135  CA  GLU A 190       0.710  10.311 -34.646  1.00 84.98           C
ATOM   1136  C   GLU A 190      -0.289  11.236 -33.927  1.00 79.81           C
ATOM   1137  O   GLU A 190      -0.453  11.184 -32.711  1.00 79.13           O
ATOM   1138  CB  GLU A 190       0.184   8.886 -34.602  1.00 96.62           C
ATOM   1139  CG  GLU A 190      -1.235   8.734 -35.177  1.00103.51           C
ATOM   1140  CD  GLU A 190      -1.323   7.610 -36.193  1.00111.09           C
ATOM   1141  OE1 GLU A 190      -2.439   7.119 -36.463  1.00115.04           O
ATOM   1142  OE2 GLU A 190      -0.259   7.224 -36.731  1.00108.75           O
ATOM   1143  N   PHE A 191      -0.971  12.079 -34.687  1.00 80.71           N
ATOM   1144  CA  PHE A 191      -2.005  12.904 -34.092  1.00 75.94           C
ATOM   1145  C   PHE A 191      -3.158  13.139 -35.063  1.00 72.97           C
ATOM   1146  O   PHE A 191      -3.017  12.962 -36.258  1.00 70.04           O
ATOM   1147  CB  PHE A 191      -1.406  14.232 -33.615  1.00 76.77           C
ATOM   1148  CG  PHE A 191      -0.709  15.022 -34.700  1.00 72.45           C
ATOM   1149  CD1 PHE A 191       0.653  14.889 -34.914  1.00 71.17           C
ATOM   1150  CD2 PHE A 191      -1.420  15.900 -35.500  1.00 68.57           C
ATOM   1151  CE1 PHE A 191       1.294  15.626 -35.913  1.00 65.32           C
ATOM   1152  CE2 PHE A 191      -0.804  16.619 -36.488  1.00 62.50           C
ATOM   1153  CZ  PHE A 191       0.553  16.486 -36.698  1.00 64.20           C
ATOM   1461  N   ILE A 231      -2.570  12.191 -38.870  1.00 64.95           N
ATOM   1462  CA  ILE A 231      -1.275  12.533 -39.428  1.00 64.49           C
ATOM   1463  C   ILE A 231      -0.228  11.731 -38.707  1.00 65.31           C
ATOM   1464  O   ILE A 231      -0.227  11.637 -37.480  1.00 65.79           O
ATOM   1465  CB  ILE A 231      -0.948  14.053 -39.302  1.00 62.78           C
ATOM   1466  CG1 ILE A 231      -1.982  14.902 -40.062  1.00 58.91           C
ATOM   1467  CG2 ILE A 231       0.451  14.352 -39.838  1.00 59.83           C
ATOM   1468  CD1 ILE A 231      -1.893  14.822 -41.608  1.00 58.98           C
ATOM   1469  N   THR A 232       0.652  11.120 -39.472  1.00 62.55           N
ATOM   1470  CA  THR A 232       1.746  10.400 -38.861  1.00 71.42           C
ATOM   1471  C   THR A 232       3.009  11.058 -39.325  1.00 65.74           C
ATOM   1472  O   THR A 232       3.211  11.204 -40.529  1.00 63.56           O
ATOM   1473  CB  THR A 232       1.738   8.896 -39.222  1.00 80.34           C
ATOM   1474  OG1 THR A 232       0.637   8.264 -38.554  1.00 84.14           O
ATOM   1475  CG2 THR A 232       3.037   8.223 -38.786  1.00 80.15           C
ATOM   1476  N   ILE A 233       3.846  11.489 -38.386  1.00 65.97           N
ATOM   1477  CA  ILE A 233       5.130  12.050 -38.776  1.00 70.92           C
ATOM   1478  C   ILE A 233       6.206  10.976 -38.836  1.00 73.99           C
ATOM   1479  O   ILE A 233       6.509  10.318 -37.848  1.00 81.01           O
ATOM   1480  CB  ILE A 233       5.567  13.172 -37.838  1.00 71.58           C
ATOM   1481  CG1 ILE A 233       4.453  14.205 -37.745  1.00 68.21           C
ATOM   1482  CG2 ILE A 233       6.820  13.832 -38.389  1.00 69.58           C
ATOM   1483  CD1 ILE A 233       4.777  15.380 -36.887  1.00 68.24           C
HETATM 9001  O   HOH A 401      -4.405   6.254 -36.939  1.00 40.00           O
END
"""

INPUT_NAMES_H = ((189, "HH11", "NH1"), (189, "HH12", "NH1"),
  (189, "HH21", "NH2"), (189, "HH22", "NH2"), (191, "HD1", "CD1"),
  (191, "HD2", "CD2"), (191, "HE1", "CE1"), (191, "HE2", "CE2"))
INPUT_NAMES_PAIRS = {189: ("NH1", "NH2"), 191: ("CD1", "CD2", "CE1", "CE2")}

def input_names_h_parents(model, nuclear=False, residues=(189, 191)):
  """{(resseq, altloc, element, name): [(name of the bonded atom, bond
  length)]} of the H and D of residues (None: all), from the restraints of
  the model. Made here if it has none, as probe2 makes them: the default
  processing would exchange the names under test."""
  if model.get_restraints_manager() is None:
    from mmtbx.programs import probe2
    model.process(make_restraints=True,
      pdb_interpretation_params=probe2.getPdbInterpretationParams(nuclear))
  atoms = model.get_atoms()
  bonded = model.get_restraints_manager().geometry.shell_sym_tables[
    0].full_simple_connectivity()
  result = {}
  for h in atoms:
    resseq = h.parent().parent().resseq_as_int()
    if not h.element_is_hydrogen(): continue
    if residues is not None and resseq not in residues: continue
    for i in bonded[h.i_seq]:
      result.setdefault((resseq, h.parent().altloc, h.element.strip(),
        h.name.strip()), []).append(
        (atoms[i].name.strip(), h.distance(atoms[i])))
  return result

def check_input_names(model, input_str, expected, nuclear=False,
    residues=(189, 191)):
  """The heavy atoms of the model are those of input_str (by residue,
  altloc and name), none off its site, and each of expected, (resseq,
  altloc, element, name, parent name), is there once, bonded to that parent
  and on it; no other H or D of the residue has the name of one of them."""
  def key(a):
    return (a.parent().parent().resseq_as_int(), a.parent().altloc, a.name)
  def heavy(m):
    return [a for a in m.get_hierarchy().atoms()
      if not a.element_is_hydrogen()]
  input_model = model_from_str(input_str) # held: atoms need their model
  input_atoms = heavy(input_model)
  counts = Counter(key(a) for a in heavy(model))
  counts.subtract(Counter(key(a) for a in input_atoms))
  differ = sorted((k, n) for k, n in counts.items() if n != 0)
  assert not differ, differ
  sites = dict((key(a), a.xyz) for a in input_atoms)
  for a in heavy(model):
    assert max(abs(x - y) for x, y in zip(a.xyz, sites[key(a)])) < 1.e-3, \
      key(a)
  parents = input_names_h_parents(model, nuclear, residues)
  for resseq, altloc, element, name, parent in expected:
    found = parents.get((resseq, altloc, element, name))
    assert found is not None and len(found) == 1, (
      resseq, altloc, element, name, found, sorted(parents))
    assert found[0][0] == parent and found[0][1] < 1.3, (
      resseq, altloc, name, found)
  names = set((e[0], e[3][1:]) for e in expected)
  listed = set(e[:4] for e in expected)
  extra = [k for k in parents if (k[0], k[3][1:]) in names
    and k not in listed]
  assert not extra, extra

def with_altlocs(names, altlocs):
  """INPUT_NAMES_H in each of altlocs, as (resseq, altloc, element, name,
  parent name)"""
  return [(resseq, altloc, name[0], name, parent)
    for resseq, name, parent in INPUT_NAMES_H if name in names
    for altloc in altlocs]

ALL_INPUT_NAMES = [name for _, name, _ in INPUT_NAMES_H]

def test_input_atom_names_kept():
  """The helpers that add H for validation leave the names of symmetric
  atoms as in the input (no exchange to IUPAC): every heavy atom keeps its
  site, and the H are named after the atom they are bonded to."""
  s = input_names_str()
  m = model_from_str(s)
  h = reduce_switch.hierarchy_with_hydrogens(
    pdb_hierarchy    = m.get_hierarchy(),
    crystal_symmetry = m.crystal_symmetry())
  h_model = model_from_str(h.as_pdb_string(
    crystal_symmetry=m.crystal_symmetry()))
  added = reduce_switch.add_hydrogens(model_from_str(s), old=False,
    log=null_out())
  # supplied H on the renamed atoms
  kept = reduce_switch.add_hydrogens(model_from_str(added.model_as_pdb()),
    old=False, keep_existing_H=True, log=null_out())
  expected = with_altlocs(ALL_INPUT_NAMES, ("",))
  for model in (h_model, added, kept):
    check_input_names(model, s, expected)
  print("test_input_atom_names_kept OK")

def _input_names_lines(s, select, change):
  """s with change(line) -> [lines] in the place of each atom line that
  select(resseq, name) takes"""
  result = []
  for line in s.splitlines():
    if (line.startswith(("ATOM", "HETATM")) and
        select(int(line[22:26]), line[12:16].strip())):
      result.extend(change(line))
    else:
      result.append(line)
  return "\n".join(result) + "\n"

def _in_altloc(line, altloc, occ=None, dx=0., xyz=None, name=None,
    element=None):
  x, y, z = xyz or [float(line[i:i+8]) for i in (30, 38, 46)]
  return "%s%s%s%s%8.3f%8.3f%8.3f%s%s%s" % (line[:12],
    line[12:16] if name is None else name, altloc, line[17:30], x + dx, y, z,
    line[54:60] if occ is None else "%6.2f" % occ, line[60:76],
    line[76:] if element is None else element.rjust(2))

def test_input_atom_names_h_in_other_groups():
  """The same where an H is not in the atom group of its parent: with
  shared parents placement puts the H into the lettered groups. The H found
  by its bond gets its parent's name."""
  s = input_names_str()
  # the carbonyl O of Arg 189 and Phe 191 in A and B: the H are in A and B
  split_o = _input_names_lines(s,
    lambda resseq, name: resseq in INPUT_NAMES_PAIRS and name == "O",
    lambda l: [_in_altloc(l, "A", 0.5), _in_altloc(l, "B", 0.5, dx=0.2)])
  added = reduce_switch.add_hydrogens(model_from_str(split_o), old=False,
    log=null_out())
  check_input_names(added, split_o, with_altlocs(ALL_INPUT_NAMES, "AB"))
  print("test_input_atom_names_h_in_other_groups OK")

def test_input_atom_names_h_in_blank_group():
  """The reverse: the atoms of the pairs in A only, their H placed in the
  blank group."""
  s = input_names_str()
  pairs_a = _input_names_lines(s,
    lambda resseq, name: name in INPUT_NAMES_PAIRS.get(resseq, ()),
    lambda l: [_in_altloc(l, "A")])
  added = reduce_switch.add_hydrogens(model_from_str(pairs_a), old=False,
    log=null_out())
  check_input_names(added, pairs_a, with_altlocs(ALL_INPUT_NAMES, ("",)))
  print("test_input_atom_names_h_in_blank_group OK")

def test_input_atom_names_one_conformer_exchanged():
  """The pairs in A and B, with the names of B as IUPAC has them (B at the
  partner's site of A, 0.1 A off): only A is exchanged in processing, and
  only A gets its names back."""
  s = input_names_str()
  sites = dict(((int(l[22:26]), l[12:16].strip()),
    [float(l[i:i+8]) for i in (30, 38, 46)]) for l in s.splitlines()
    if l.startswith("ATOM"))
  def partner(resseq, name):
    return sites[resseq, name[:-1] + {"1": "2", "2": "1"}[name[-1]]]
  both = _input_names_lines(s,
    lambda resseq, name: name in INPUT_NAMES_PAIRS.get(resseq, ()),
    lambda l: [_in_altloc(l, "A", 0.5), _in_altloc(l, "B", 0.5, dx=0.1,
      xyz=partner(int(l[22:26]), l[12:16].strip()))])
  added = reduce_switch.add_hydrogens(model_from_str(both), old=False,
    log=null_out())
  check_input_names(added, both, with_altlocs(ALL_INPUT_NAMES, "AB"))
  print("test_input_atom_names_one_conformer_exchanged OK")

# H on NH1 and NH2 of Arg 189 of input_names_str(), at nuclear distances,
# each named after its N as the input names it
INPUT_NAMES_ARG_HH = """\
ATOM   9011 HH11 ARG A 189       6.197   7.085 -38.785  1.00 68.60           H
ATOM   9012 HH12 ARG A 189       6.387   5.329 -38.756  1.00 68.60           H
ATOM   9013 HH21 ARG A 189       6.122   5.091 -35.240  1.00 84.68           H
ATOM   9014 HH22 ARG A 189       6.344   4.203 -36.751  1.00 84.68           H
"""

def test_input_atom_names_supplied_h_and_d():
  """Supplied H in A and D in B on the blank NH1 and NH2 of Arg 189, kept,
  with nuclear distances: each keeps the name of its N."""
  hh = INPUT_NAMES_ARG_HH.splitlines()
  supplied = [_in_altloc(l, "A", 0.5) for l in hh] + [_in_altloc(l, "B", 0.5,
    name="D" + l[13:16], element="D") for l in hh]
  h_and_d = _input_names_lines(input_names_str(),
    lambda resseq, name: resseq == 189 and name == "NH2",
    lambda l: [l] + supplied)
  kept = reduce_switch.add_hydrogens(model_from_str(h_and_d), old=False,
    keep_existing_H=True, nuclear=True, log=null_out())
  names = [l[12:16] for l in hh]
  expected = with_altlocs(names, "A") + [(resseq, "B", "D", "D" + name[1:],
    parent) for resseq, _, _, name, parent in with_altlocs(names, "A")]
  expected += with_altlocs(("HD1", "HD2", "HE1", "HE2"), ("",))
  check_input_names(kept, h_and_d, expected, nuclear=True)
  print("test_input_atom_names_supplied_h_and_d OK")

def test_input_atom_names_other_h_name_kept():
  """An H bonded to an exchanged atom whose name is not made from its
  parent's keeps its name. The restraints bond an H only under a name they
  know, so the name is set after the processing here: HXA for HH11."""
  from mmtbx.hydrogens import reduce_hydrogen
  model = model_from_str(_input_names_lines(input_names_str(),
    lambda resseq, name: resseq == 189 and name == "NH2",
    lambda l: [l] + INPUT_NAMES_ARG_HH.splitlines()))
  def named(name):
    return [a for a in model.get_hierarchy().atoms() if a.name.strip() == name
      and a.parent().parent().resseq_as_int() == 189]
  sites = dict((n, named(n)[0].xyz) for n in ("NH1", "HH11", "HH12"))
  def at(name, site): # processing moves a site by 1e-14 A
    return [a.name for a in named(name)
      if max(abs(x - y) for x, y in zip(a.xyz, sites[site])) < 1.e-3]
  before = reduce_hydrogen.atom_group_sites(model.get_hierarchy())
  model.process(make_restraints=True) # exchanges NH1 and NH2, and their H
  renames = reduce_hydrogen.symmetric_renames(before, model.get_hierarchy())
  assert at("NH2", "NH1") and at("HH21", "HH11") and at("HH22", "HH12")
  named("HH21")[0].name = " HXA"
  reduce_switch._name_symmetric_atoms_as_input(model, renames)
  assert at("NH1", "NH1") and at("HH12", "HH12")
  assert at("HXA", "HH11"), [a.name for a in model.get_hierarchy().atoms()
    if a.distance(sites["HH11"]) < 1.e-3]
  print("test_input_atom_names_other_h_name_kept OK")

def input_names_methyl_str():
  """Cut from 5cvr, with CD1 and CD2 of Leu 98 and CG1 and CG2 of Val 99
  named the other way round (constructed: not as deposited)."""
  return """\
ATOM    400  N   ASP A  97      -4.776  24.483 -22.775  1.00101.10           N
ATOM    401  CA  ASP A  97      -4.804  25.906 -23.096  1.00100.27           C
ATOM    402  C   ASP A  97      -5.969  26.622 -22.406  1.00104.26           C
ATOM    403  O   ASP A  97      -7.050  26.061 -22.229  1.00112.54           O
ATOM    404  CB  ASP A  97      -4.875  26.114 -24.615  1.00100.55           C
ATOM    405  CG  ASP A  97      -3.705  25.461 -25.357  1.00 99.29           C
ATOM    406  OD1 ASP A  97      -2.984  24.640 -24.745  1.00 96.76           O
ATOM    407  OD2 ASP A  97      -3.509  25.747 -26.562  1.00102.53           O
ATOM    408  N   LEU A  98      -5.717  27.865 -22.006  1.00 96.18           N
ATOM    409  CA  LEU A  98      -6.724  28.742 -21.422  1.00 99.42           C
ATOM    410  C   LEU A  98      -7.241  29.741 -22.471  1.00 95.24           C
ATOM    411  O   LEU A  98      -6.486  30.180 -23.335  1.00100.93           O
ATOM    412  CB  LEU A  98      -6.134  29.472 -20.216  1.00109.95           C
ATOM    413  CG  LEU A  98      -7.099  30.195 -19.280  1.00120.34           C
ATOM    414  CD2 LEU A  98      -8.207  29.262 -18.808  1.00123.77           C
ATOM    415  CD1 LEU A  98      -6.344  30.737 -18.089  1.00120.19           C
ATOM    416  N   VAL A  99      -8.518  30.101 -22.387  1.00 91.22           N
ATOM    417  CA  VAL A  99      -9.184  30.857 -23.447  1.00 94.21           C
ATOM    418  C   VAL A  99      -9.892  32.123 -22.950  1.00103.93           C
ATOM    419  O   VAL A  99     -10.846  32.054 -22.166  1.00112.91           O
ATOM    420  CB  VAL A  99     -10.229  29.974 -24.172  1.00 91.91           C
ATOM    421  CG2 VAL A  99     -11.083  30.799 -25.129  1.00 91.13           C
ATOM    422  CG1 VAL A  99      -9.553  28.824 -24.889  1.00 85.86           C
ATOM    423  N   GLY A 100      -9.443  33.282 -23.425  1.00 98.40           N
ATOM    424  CA  GLY A 100     -10.078  34.529 -23.040  1.00102.29           C
ATOM    425  C   GLY A 100      -9.074  35.579 -22.609  1.00 99.56           C
ATOM    426  O   GLY A 100      -9.442  36.713 -22.303  1.00104.61           O
END
"""

def _h_keys(model):
  return Counter((a.parent().parent().resseq_as_int(), a.parent().altloc,
    a.element.strip(), a.name.strip())
    for a in model.get_hierarchy().atoms() if a.element_is_hydrogen())

def test_input_atom_names_supplied_digit_first():
  """Supplied H and D named with the digit first (1HH1 on NH1 of Arg, 2HD1
  on CD1 of Leu, 3HG2 on CG2 of Val), kept: each is named after the atom it
  is bonded to as the input names it, also when read from the PDB file
  again. A control: the same with the H replaced."""
  digit_last = {189: ("HH11", "HH12", "HH21", "HH22"),
    98: tuple("HD%d%d" % (i, j) for i in (1, 2) for j in (1, 2, 3)),
    99: tuple("HG%d%d" % (i, j) for i in (1, 2) for j in (1, 2, 3))}
  heavy = {"HH": "NH", "HD": "CD", "HG": "CG"}
  for s in (input_names_str(), input_names_methyl_str()):
    with_h = reduce_switch.add_hydrogens(model_from_str(s), old=False,
      log=null_out()).model_as_pdb()
    here = sorted(set(digit_last).intersection(
      int(l[22:26]) for l in s.splitlines() if l.startswith("ATOM")))
    for isotope in "HD":
      nuclear = isotope == "D"
      # HH12 as 2HH1 or 2DH1, at the site of the H
      supplied = _input_names_lines(with_h,
        lambda resseq, name: name in digit_last.get(resseq, ()),
        lambda l: [_in_altloc(l, " ", name=l[15] + isotope + l[13:15],
          element=isotope)])
      expected = [(resseq, "", isotope, name[3] + isotope + name[1:3],
        heavy[name[:2]] + name[2]) for resseq in here
        for name in digit_last[resseq]]
      control = [(resseq, "", "H", name, heavy[name[:2]] + name[2])
        for resseq in here for name in digit_last[resseq]]
      assert len(expected) == len(control) == (4 if 189 in here else 12)
      for keep, names in ((True, expected), (False, control)):
        placed = reduce_switch.add_hydrogens(model_from_str(supplied),
          old=False, keep_existing_H=keep, nuclear=nuclear, log=null_out())
        # each supplied H and D is there, once, as that element
        if keep: assert _h_keys(placed) == _h_keys(model_from_str(supplied))
        else: assert set(_h_keys(placed).values()) == set([1])
        for model in (placed, model_from_str(placed.model_as_pdb())):
          assert _h_keys(model) == _h_keys(placed)
          check_input_names(model, s, names, nuclear=nuclear, residues=here)
          # every H and D of the model on one atom
          parents = input_names_h_parents(model, nuclear, residues=None)
          assert sorted(parents) == sorted(_h_keys(model))
          for key, found in parents.items():
            assert len(found) == 1 and found[0][1] < 1.3, (key, found)
  print("test_input_atom_names_supplied_digit_first OK")

def test_input_atom_names_supplied_h_named_after_the_other_atom():
  """Supplied H named after the other atom of their parent's pair (HH21 on
  NH1 of Arg, HD2 on CD1 of Phe, HD21 on CD1 of Leu), kept: in the placed
  model each is at its site, named after the atom it is on as the input
  names that atom."""
  def other(name): # HD1 - HD2, HH12 - HH22, HD13 - HD23
    return name[:2] + {"1": "2", "2": "1"}[name[2]] + name[3:]
  for s, expected in (
      (input_names_str(), with_altlocs(ALL_INPUT_NAMES, ("",))),
      (input_names_methyl_str(), [(98, "", "H", "HD%d%d" % (i, j),
        "CD%d" % i) for i in (1, 2) for j in (1, 2, 3)])):
    residues = sorted(set(e[0] for e in expected))
    names = set((e[0], e[3]) for e in expected)
    with_h = reduce_switch.add_hydrogens(model_from_str(s), old=False,
      log=null_out()).model_as_pdb()
    supplied = _input_names_lines(with_h,
      lambda resseq, name: (resseq, name) in names,
      lambda l: [_in_altloc(l, " ", name=("%-4s" if len(l[12:16].strip())
        == 4 else " %-3s") % other(l[12:16].strip()))])
    def h_sites(model):
      return sorted(a.xyz for a in model.get_hierarchy().atoms()
        if a.element_is_hydrogen()
        and a.parent().parent().resseq_as_int() in residues)
    # as supplied, none of these H is on the atom its name gives
    crossed = [d for key, bonds in input_names_h_parents(
      model_from_str(supplied), residues=residues).items()
      if (key[0], key[3]) in names for _, d in bonds]
    assert len(crossed) == len(names) and min(crossed) > 1.5, crossed
    kept = reduce_switch.add_hydrogens(model_from_str(supplied), old=False,
      keep_existing_H=True, log=null_out())
    check_input_names(kept, s, expected, residues=residues)
    given = h_sites(model_from_str(supplied))
    assert len(h_sites(kept)) == len(given)
    for x, y in zip(h_sites(kept), given):
      assert max(abs(u - v) for u, v in zip(x, y)) < 1.e-3, (x, y)
  print("test_input_atom_names_supplied_h_named_after_the_other_atom OK")

if __name__ == "__main__":
  test_input_atom_names_kept()
  test_input_atom_names_h_in_other_groups()
  test_input_atom_names_h_in_blank_group()
  test_input_atom_names_one_conformer_exchanged()
  test_input_atom_names_supplied_h_and_d()
  test_input_atom_names_supplied_digit_first()
  test_input_atom_names_other_h_name_kept()
  test_input_atom_names_supplied_h_named_after_the_other_atom()
  print("OK")
