"""
mmtbx.validation.clashscore2 with count_symmetry_clashes=True: the clashes
with symmetry mates are counted, one per contact in the crystal, and listed
with the other clashes, each with the operator of its atom 2. A contact of an
atom with its own image under an operator that is its own inverse counts one
half. With the option off no score and no clash list changes.
"""
import json
import os
import pickle
import shutil
import sys
import tempfile
from io import StringIO
from cctbx import crystal, sgtbx
from iotbx.data_manager import DataManager
import iotbx.pdb
import mmtbx.model
from mmtbx.programs import probe2
import iotbx.phil
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
from mmtbx.probe import Helpers
from mmtbx.validation import clashscore2 as cs2
from mmtbx.validation.regression.tst_probe2_symmetry_copies import (
  f1_str, f2_str, cys_str, cyclic_str, atom_line, with_atoms, ensemble)

MATE = '-x+1,y,-z+1'
P1_CELL = "CRYST1    5.200   30.000   30.000  90.00  90.00  90.00 P 1\n"
PLACEHOLDER = "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1\n"

def pair(x, cell=P1_CELL):
  """Ala A CB at (0, 5, 0) and Ala B CB at (x, 5, 0). The water far away has
  the H that keeps the H of the input, and is not counted: 2 atoms."""
  return (cell
    + atom_line(1, " CB", "ALA", "A", (0, 5, 0), "C") + "TER\n"
    + atom_line(2, " CB", "ALA", "B", (x, 5, 0), "C") + "TER\n"
    + atom_line(3, " O", "HOH", "W", (1, 13, 0), "O", "HETATM")
    + atom_line(4, " H1", "HOH", "W", (1.9, 13, 0), "H", "HETATM")
    + atom_line(5, " H2", "HOH", "W", (0.7, 13.8, 0), "H", "HETATM")
    + "END\n")

# cys_str with one H, so that the H of the input are kept
cys_h_str = cys_str + (
  "ATOM      8  HA  CYS A   1       4.119   5.525   0.923"
  "  1.00 10.00           H\n")

def cys_moved(dx):
  lines = []
  for line in cys_h_str.splitlines():
    if line.startswith("ATOM"):
      line = line[:30] + "%8.3f" % (float(line[30:38]) + dx) + line[38:]
    lines.append(line)
  return "\n".join(lines) + "\n"

def cys_ensemble(offsets):
  return ensemble(cys_h_str.splitlines()[0], [cys_moved(dx) for dx in offsets])

def score(text, shift=None, width=45, original=None, box=None, **kw):
  """shift: the model is moved by it into a P 1 box of width x 45 x 45 A in
  memory, or into box; original: the cell to record as the one before the
  box."""
  dm = DataManager(["model"])
  dm.process_model_str("model", text)
  if shift is not None:
    if box is None:
      box = crystal.symmetry((width, 45, 45, 90, 90, 90), "P 1")
    dm.get_model().shift_model_and_set_crystal_symmetry(shift_cart=shift,
      crystal_symmetry=box, unit_cell_crystal_symmetry=original)
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  kw.setdefault("keep_hydrogens", True)
  return cs2.clashscore2(params, data_manager=dm, out=null_out(), **kw)

_runs = {}

def scored(text, **kw):
  """score(), one run per text and options: for results that are only
  read."""
  key = (text, tuple(sorted(kw.items())))
  if key not in _runs:
    _runs[key] = score(text, **kw)
  return _runs[key]

def mates(clashes):
  return [c for c in clashes if isinstance(c, cs2.symmetry_clash)]

def inside(clashes):
  return [c for c in clashes if not isinstance(c, cs2.symmetry_clash)]

def operator(c):
  return c.atoms_info[1].symop

def lines_of(clashes):
  return [c.format_old() for c in clashes]

def leaves(d):
  """The number of entries of hierarchical_results."""
  if isinstance(d, list):
    return len(d)
  return sum(leaves(v) for v in d.values())

def text_of(result):
  s = StringIO()
  result.show_old_output(out=s)
  return s.getvalue()

def show_of(result):
  s = StringIO()
  result.show(out=s)
  return s.getvalue()

def snapshot(result):
  """Text, JSON and attributes of a result: what the option off has too."""
  return dict(
    text=text_of(result), show=show_of(result), json=result.as_JSON(),
    clashscore=result.clashscore,
    clashscore_b_cutoff=result.clashscore_b_cutoff,
    clash_dict=dict(result.clash_dict),
    clash_dict_b_cutoff=dict(result.clash_dict_b_cutoff),
    n_outliers=result.n_outliers,
    results=[(c.id_str(), c.overlap) for c in result.results],
    list_dict=dict((k, [(c.id_str(), c.overlap, c.max_b_factor,
                         tuple(c.xyz), c.probe_type, c.outlier) for c in v])
                   for k, v in result.list_dict.items()),
    coot=result.as_coot_data())

def off_cases():
  return [
    ("f2", f2_str, {}),
    ("f2_b", f2_str, dict(b_factor_cutoff=40)),
    ("pair_ensemble", ensemble(P1_CELL.strip(), [pair(2.68), pair(7.8)]),
     dict(b_factor_cutoff=40)),
    ("cys_ensemble", cys_ensemble((1.00, 0.00)), {}),
    ("no_cell", pair(2.68, cell=""), dict(b_factor_cutoff=40)),
  ]

def scores(result):
  return dict(
    clashscore=result.clashscore,
    clashscore_b_cutoff=result.clashscore_b_cutoff,
    clash_dict=dict(result.clash_dict),
    clash_dict_b_cutoff=dict(result.clash_dict_b_cutoff),
    n_clashes=dict((k, len(v)) for k, v in result.list_dict.items()))

# scores() of off_cases() without the option
OFF_EXPECTED = {
  "f2": dict(clashscore=0.0, clashscore_b_cutoff=None,
    clash_dict={'': 0.0}, clash_dict_b_cutoff={'': None}, n_clashes={'': 0}),
  "f2_b": dict(clashscore=0.0, clashscore_b_cutoff=0.0,
    clash_dict={'': 0.0}, clash_dict_b_cutoff={'': 0.0}, n_clashes={'': 0}),
  "pair_ensemble": dict(clashscore=500.0, clashscore_b_cutoff=500.0,
    clash_dict={'   1': 500.0, '   2': 0.0},
    clash_dict_b_cutoff={'   1': 500.0, '   2': 0.0},
    n_clashes={'   1': 1, '   2': 0}),
  "cys_ensemble": dict(clashscore=0.0, clashscore_b_cutoff=None,
    clash_dict={'   1': 0.0, '   2': 0.0},
    clash_dict_b_cutoff={'   1': None, '   2': None},
    n_clashes={'   1': 0, '   2': 0}),
  "no_cell": dict(clashscore=500.0, clashscore_b_cutoff=500.0,
    clash_dict={'': 500.0}, clash_dict_b_cutoff={'': 500.0},
    n_clashes={'': 1}),
}

def labels(c):
  return tuple("%s %s %s %s" % (a.chain_id.strip(), a.resname.strip(),
    str(a.resseq).strip(), a.name.strip()) for a in c.atoms_info)

def site(text, chain, name):
  for line in text.splitlines():
    if (line.startswith(("ATOM", "HETATM")) and line[21] == chain
        and line[12:16].strip() == name):
      return tuple(float(line[30+8*k:38+8*k]) for k in range(3))
  raise AssertionError((chain, name))

def moved_by(text, xyz, operator):
  uc = iotbx.pdb.input(source_info=None, lines=text).crystal_symmetry(
    ).unit_cell()
  return uc.orthogonalize(sgtbx.rt_mx(operator) * uc.fractionalize(xyz))

def distance(a, b):
  return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5

def with_b(text, chain, name, b):
  """text with the B of one atom set."""
  lines = []
  for line in text.splitlines():
    if (line.startswith(("ATOM", "HETATM")) and line[21] == chain
        and line[12:16].strip() == name):
      line = line[:60] + "%6.2f" % b + line[66:]
    lines.append(line)
  assert lines != text.splitlines(), (chain, name)
  return "\n".join(lines) + "\n"

def counted(result, expected):
  """The JSON as a dictionary without "symmetry_clashes_counted", which is
  expected ({MODEL id: bool}) in summary_results."""
  data = json.loads(result.as_JSON())
  found = dict((k, v.pop("symmetry_clashes_counted"))
               for k, v in data["summary_results"].items())
  assert found == expected, found
  return data

def test_off_is_unchanged():
  """Without the option: the scores and the numbers of clashes of the tree
  before the option, and no key of the option in the JSON. With it False:
  the same text, JSON and attributes. An ensemble takes its path: the
  restraints of the first MODEL serve the second."""
  # the managers probe2 gets
  real = cs2.probe_clashscore_manager.run_probe_clashscore
  seen = []
  def spy(self, data_manager, model, processed=False, **kw):
    seen.append((model, processed, model.get_restraints_manager(), kw))
    return real(self, data_manager, model, processed=processed, **kw)
  cs2.probe_clashscore_manager.run_probe_clashscore = spy
  managers = {}
  try:
    for name, text, kw in off_cases():
      del seen[:]
      plain = score(text, **kw)
      _runs[(text, tuple(sorted(kw.items())))] = plain
      managers[name] = list(seen)
      assert scores(plain) == OFF_EXPECTED[name], (name, scores(plain))
      assert "symmetry" not in plain.as_JSON()
      assert "weight" not in plain.as_JSON()
      assert plain.count_symmetry_clashes is False
      assert plain.clash_dict_inside_model == {}
      assert plain.clash_dict_b_cutoff_inside_model == {}
      if name in ("f2_b", "pair_ensemble"):
        off = score(text, count_symmetry_clashes=False, **kw)
        assert snapshot(off) == snapshot(plain), name
  finally:
    cs2.probe_clashscore_manager.run_probe_clashscore = real
  seen = managers["cys_ensemble"]                # no water: one manager
  assert len(seen) == 2 and seen[0][0] is seen[1][0], seen
  assert seen[0][1] and seen[1][1]
  assert seen[0][3] == {} and seen[1][3] == {}, seen
  seen = managers["pair_ensemble"]
  assert len(seen) == 2 and seen[0][0] is not seen[1][0]
  assert seen[0][1] and seen[1][1]
  assert seen[0][3] == {} and seen[1][3] == {}, seen
  print("test_off_is_unchanged OK")

def test_clash_with_a_mate():
  """f2_str: Asp OD2 is 2.14 A from Ser OG of the mate. One clash, in the
  one list, from Ser OG, with the operator in the symop of Asp OD2; the clash
  point lies between Ser OG and that image of Asp OD2."""
  r = scored(f2_str, count_symmetry_clashes=True)
  assert r.count_symmetry_clashes is True
  found = r.list_dict['']
  assert len(found) == 1, lines_of(found)
  assert r.results is found and r.n_outliers == 1
  c = found[0]
  assert isinstance(c, cs2.symmetry_clash)
  assert labels(c) == ("A SER 1 OG", "B ASP 1 OD2"), labels(c)
  assert c.atoms_info[0].symop is None and operator(c) == MATE, operator(c)
  assert approx_equal(c.overlap, -0.618, eps=0.01)
  assert c.outlier and c.is_outlier()
  assert approx_equal(c.max_b_factor, 20.0)
  assert c.weight == 1.0
  assert approx_equal(r.clashscore, 1000. / 29, eps=1.e-6)
  assert approx_equal(r.get_clashscore(), 34.48, eps=0.005)
  assert approx_equal(r.clash_dict[''], 1000. / 29, eps=1.e-6)
  assert r.clash_dict_inside_model[''] == 0
  og = site(f2_str, "A", "OG")
  od2 = moved_by(f2_str, site(f2_str, "B", "OD2"), MATE)
  assert approx_equal(distance(og, od2), 2.14, eps=0.01)
  assert distance(c.xyz, og) < 2.0, distance(c.xyz, og)
  assert distance(c.xyz, od2) < 2.0, distance(c.xyz, od2)
  # the line of any clash, then the operator
  assert c.format_old() == "%s %s :%.3f (%s)" % (c.atoms_info[0].id_str(),
    c.atoms_info[1].id_str(), 0.618, MATE), c.format_old()
  assert c.id_str() == "%s %s" % (c.atoms_info[0].id_str(),
    c.atoms_info[1].id_str())
  # what the separate list had is gone
  for name in ("symmetry_list_dict", "symmetry_not_counted",
               "show_symmetry_clashes"):
    assert not hasattr(r, name), name
  assert "target_symmetry_operator" not in cs2.symmetry_clash.__slots__
  # the text
  assert text_of(r) == """\
Bad Clashes >= 0.4 Angstrom:
 A   1  SER  OG   B   1  ASP  OD2 :0.618 (-x+1,y,-z+1)
clashscore = 34.48
clashscore inside the model = 0.00
""", text_of(r)
  assert show_of(r) == """\
 A   1  SER  OG       B   1  ASP  OD2        0.618 (-x+1,y,-z+1)
clashscore = 34.48
clashscore inside the model = 0.00
""", show_of(r)
  assert str(c) == c.as_string() == show_of(r).splitlines()[0]
  # the JSON
  data = json.loads(r.as_JSON())
  assert "symmetry_results" not in data
  assert len(data["flat_results"]) == 1
  assert leaves(data["hierarchical_results"]) == 1
  entry = data["flat_results"][0]
  assert entry["target_symop"] == MATE and entry["symop"] is None
  assert entry["weight"] == 1.0
  assert (entry["chain_id"].strip(), entry["name"].strip()) == ("A", "OG")
  assert (entry["target_chain_id"].strip(), entry["target_name"].strip()) \
    == ("B", "OD2")
  assert approx_equal(entry["overlap"], c.overlap)
  assert approx_equal(entry["xyz"], c.xyz)
  flat_keys = set(json.loads(scored(pair(2.68)).as_JSON())["flat_results"][0])
  assert set(entry) == flat_keys | set(["weight"]), \
    sorted(set(entry) ^ flat_keys)
  summary = data["summary_results"][""]
  assert summary["symmetry_clashes_counted"] is True
  assert summary["num_clashes"] == 1 and summary["num_symmetry_clashes"] == 1
  assert approx_equal(summary["clashscore"], 1000. / 29, eps=1.e-6)
  assert summary["clashscore_inside_model"] == 0
  # as_coot_data(): the two labels and the point at the contact
  assert r.as_coot_data() == [(c.atoms_info[0].id_str(),
    c.atoms_info[1].id_str(), c.overlap, c.xyz)], r.as_coot_data()
  print("test_clash_with_a_mate OK")

def test_b_factor_cutoff():
  """The higher B of the two atoms decides whether a clash with a mate is
  in the B-cutoff score, whichever atom has it."""
  for b_og, b_od2 in ((10., 50.), (50., 10.)):
    text = with_b(with_b(f2_str, "A", "OG", b_og), "B", "OD2", b_od2)
    r = score(text, count_symmetry_clashes=True, b_factor_cutoff=40)
    found = r.list_dict['']
    assert len(found) == 1 and labels(found[0]) == ("A SER 1 OG", "B ASP 1 OD2")
    assert operator(found[0]) == MATE
    assert approx_equal(found[0].max_b_factor, 50.0), found[0].max_b_factor
    assert approx_equal(r.clashscore, 1000. / 29, eps=1.e-6)
    assert r.clashscore_b_cutoff == 0, (b_og, b_od2, r.clashscore_b_cutoff)
    assert r.clash_dict_b_cutoff_inside_model[''] == 0
  # a cutoff above both: the score with mates
  r = score(text, count_symmetry_clashes=True, b_factor_cutoff=60)
  assert approx_equal(r.clashscore_b_cutoff, 1000. / 29, eps=1.e-6)
  assert approx_equal(r.clash_dict_b_cutoff[''], 1000. / 29, eps=1.e-6)
  assert r.clash_dict_b_cutoff_inside_model[''] == 0
  assert text_of(r).endswith("""\
clashscore = 34.48
clashscore inside the model = 0.00
clashscore (B factor cutoff = 60) = 34.482759
clashscore inside the model (B factor cutoff = 60) = 0.000000
"""), text_of(r)
  print("test_b_factor_cutoff OK")

def test_two_images_of_one_pair():
  """P 1, a = 5.2 A: B has two images next to A, at +2.6 and -2.6 A. Two
  entries with the same two labels, each once though probe2 has each from
  both sides: the operator keeps them apart."""
  r = score(pair(7.8), count_symmetry_clashes=True)
  found = r.list_dict['']
  assert len(found) == 2 and len(mates(found)) == 2, lines_of(found)
  assert r.n_outliers == 2
  assert sorted(operator(c) for c in found) == ["x-1,y,z", "x-2,y,z"], \
    lines_of(found)
  for c in found:
    assert labels(c) == ("A ALA 1 CB", "B ALA 1 CB")
    assert approx_equal(c.overlap, -0.79, eps=0.01)
    image = moved_by(pair(7.8), (7.8, 5, 0), operator(c))
    assert approx_equal(abs(image[0]), 2.6, eps=1.e-3)
    # the point is on the side of that image
    assert distance(c.xyz, (0, 5, 0)) < 2.0 and distance(c.xyz, image) < 2.0, \
      (c.xyz, image)
  assert approx_equal(r.clashscore, 1000.)
  assert r.clash_dict_inside_model[''] == 0
  data = json.loads(r.as_JSON())
  assert data["summary_results"][""]["num_clashes"] == 2
  assert data["summary_results"][""]["num_symmetry_clashes"] == 2
  assert leaves(data["hierarchical_results"]) == 2
  print("test_two_images_of_one_pair OK")

def test_inside_and_across():
  """B at x = 2.68: 2.68 A from A inside the model and 2.52 A from the image
  of A. Two entries with the same two labels, the worst first; the score
  inside the model is that of the option off."""
  off = scored(pair(2.68))
  assert approx_equal(off.clashscore, 500.)
  r = score(pair(2.68), count_symmetry_clashes=True, b_factor_cutoff=40)
  found = r.list_dict['']
  assert len(found) == 2 and r.n_outliers == 2 and r.results is found
  assert [labels(c) for c in found] == [("A ALA 1 CB", "B ALA 1 CB")] * 2
  assert [operator(c) for c in found] == ["x-1,y,z", None], lines_of(found)
  assert [isinstance(c, cs2.symmetry_clash) for c in found] == [True, False]
  assert approx_equal([c.overlap for c in found], [-0.866, -0.707], eps=0.01)
  assert approx_equal(r.clash_dict_inside_model[''], 500.)
  assert approx_equal(r.clashscore, 1000.)
  assert approx_equal(r.clash_dict_b_cutoff_inside_model[''], 500.)
  assert approx_equal(r.clashscore_b_cutoff, 1000.)
  assert [(c.id_str(), c.overlap) for c in inside(found)] == \
    [(c.id_str(), c.overlap) for c in off.list_dict['']]
  assert text_of(r) == """\
Bad Clashes >= 0.4 Angstrom:
 A   1  ALA  CB   B   1  ALA  CB  :0.866 (x-1,y,z)
 A   1  ALA  CB   B   1  ALA  CB  :0.707
clashscore = 1000.00
clashscore inside the model = 500.00
clashscore (B factor cutoff = 40) = 1000.000000
clashscore inside the model (B factor cutoff = 40) = 500.000000
""", text_of(r)
  data = json.loads(r.as_JSON())
  assert [e["target_symop"] for e in data["flat_results"]] == ["x-1,y,z", None]
  assert ["weight" in e for e in data["flat_results"]] == [True, False]
  assert leaves(data["hierarchical_results"]) == 2
  assert data["summary_results"][""]["num_clashes"] == 2
  assert data["summary_results"][""]["num_symmetry_clashes"] == 1
  assert approx_equal(data["summary_results"][""]["clashscore_inside_model"],
                      500.)
  assert len(r.as_coot_data()) == 2
  print("test_inside_and_across OK")

CELL_20 = "CRYST1   20.000   30.000   30.000  90.00  90.00  90.00 P 1\n"
CELL_2_6 = "CRYST1    2.600   30.000   30.000  90.00  90.00  90.00 P 1\n"

def three_cb(x):
  """Ala A CB and Ala B CB 2.90 A apart, and Ala C CB at x."""
  return with_atoms(pair(2.90, cell=CELL_20),
    atom_line(6, " CB", "ALA", "C", (x, 5, 0), "C"))

def test_mate_between_two_atoms():
  """The score inside the model is that of the clashes between atoms of the
  model as they are seen in the crystal. The mate of C lies between A and B
  and takes the dots of their clash, as an atom of the model there does:
  with C in the next cell or written in the cell the score is the same."""
  def listed(clashes):
    return [(labels(c), round(abs(c.overlap), 3), operator(c))
            for c in clashes]
  a_c = (("A ALA 1 CB", "C ALA 1 CB"), 1.450)
  b_c = (("B ALA 1 CB", "C ALA 1 CB"), 1.397)
  # C in the next cell
  off = score(three_cb(21.48))
  assert listed(off.list_dict['']) == \
    [(("A ALA 1 CB", "B ALA 1 CB"), 0.489, None)], listed(off.list_dict[''])
  assert approx_equal(off.clashscore, 1000. / 3)
  r = score(three_cb(21.48), count_symmetry_clashes=True)
  assert r.clash_dict_inside_model[''] == 0
  assert listed(r.list_dict['']) == \
    [a_c + ("x-1,y,z",), b_c + ("x-1,y,z",)], lines_of(r.list_dict[''])
  assert approx_equal(r.clashscore, 2000. / 3)
  assert text_of(r).endswith(
    "clashscore = 666.67\nclashscore inside the model = 0.00\n"), text_of(r)
  # C written in the cell
  r = score(three_cb(1.48), count_symmetry_clashes=True)
  assert listed(r.list_dict['']) == [a_c + (None,), b_c + (None,)], \
    lines_of(r.list_dict[''])
  assert approx_equal(r.clashscore, 2000. / 3)
  assert approx_equal(r.clash_dict_inside_model[''], 2000. / 3)
  print("test_mate_between_two_atoms OK")

TWOFOLD = "-x,y,-z"

def cl_crystal(sites, both=False):
  """Cl at sites and three distant Cl in P 1 2 1, cell 30 A; the twofold
  runs along b through the origin. both: the same crystal written in P 1,
  the mates under -x,y,-z as chains of their own. The waters have the H
  that keep the H of the input, and are not counted."""
  lines = ["CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 %s\n"
           % ("P 1" if both else "P 1 2 1")]
  chains = iter("CDEFGHIJKLMN")
  for mate in ((False, True) if both else (False,)):
    def at(xyz):
      return (-xyz[0], xyz[1], -xyz[2]) if mate else xyz
    for xyz in list(sites) + [(10, 10, 10), (10, 20, 10), (10, 10, 20)]:
      lines.append(atom_line(len(lines), "CL", " CL", next(chains), at(xyz),
                             "CL", "HETATM") + "TER\n")
    for name, xyz, element in ((" O", (20, 13, 20), "O"),
        (" H1", (20.9, 13, 20), "H"), (" H2", (19.7, 13.8, 20), "H")):
      lines.append(atom_line(len(lines), name, "HOH", "X" if mate else "W",
                             at(xyz), element, "HETATM"))
  return "".join(lines) + "END\n"

def test_one_crystal_in_two_settings():
  """The cases below, with all atoms on general positions, give the same
  score after expansion to P 1. A Cl 1 A from the twofold and three distant
  Cl: 125.0 in P 1 2 1, one clash with the same label twice, at weight 0.5
  and marked in the text (the twofold is its own inverse: two asymmetric
  units share the contact), and 125.0 in P 1 with both copies. Also in the
  B-cutoff score. A pair of two different atoms across the twofold counts 1
  in both: 200.0, no mark."""
  own = [(1, 5, 0)]
  r = score(cl_crystal(own), count_symmetry_clashes=True, b_factor_cutoff=40)
  found = r.list_dict['']
  assert len(found) == 1, lines_of(found)
  assert labels(found[0]) == ("C CL 1 CL", "C CL 1 CL")
  assert operator(found[0]) == TWOFOLD
  assert found[0].weight == 0.5
  for xyz in ((1, 5, 0), (-1, 5, 0)):
    assert distance(found[0].xyz, xyz) < 2.0, (found[0].xyz, xyz)
  assert r.clash_dict_inside_model[''] == 0
  assert approx_equal(r.clashscore, 125.) and approx_equal(
    r.clashscore_b_cutoff, 125.), (r.clashscore, r.clashscore_b_cutoff)
  assert r.clash_dict_b_cutoff_inside_model[''] == 0
  data = json.loads(r.as_JSON())
  assert [e["weight"] for e in data["flat_results"]] == [0.5]
  assert data["summary_results"][""]["num_clashes"] == 1
  assert data["summary_results"][""]["num_symmetry_clashes"] == 1
  assert approx_equal(data["summary_results"][""]["clashscore"], 125.)
  assert text_of(r) == """\
Bad Clashes >= 0.4 Angstrom:
 C   1   CL CL    C   1   CL CL   :1.315 (-x,y,-z) [weight 0.5]
clashscore = 125.00
clashscore inside the model = 0.00
clashscore (B factor cutoff = 40) = 125.000000
clashscore inside the model (B factor cutoff = 40) = 0.000000
""", text_of(r)
  assert show_of(r).splitlines()[0] == found[0].as_string() == (
    " C   1   CL CL        C   1   CL CL          1.315 (-x,y,-z) [weight 0.5]"
    ), show_of(r)
  # a cutoff below the B of the atom takes the half out
  r = score(cl_crystal(own), count_symmetry_clashes=True, b_factor_cutoff=10)
  assert approx_equal(r.clashscore, 125.) and r.clashscore_b_cutoff == 0
  # the same crystal in P 1: the clash is inside the model
  r = score(cl_crystal(own, both=True), count_symmetry_clashes=True,
            b_factor_cutoff=40)
  assert [(labels(c), operator(c)) for c in r.list_dict['']] == \
    [(("C CL 1 CL", "G CL 1 CL"), None)], lines_of(r.list_dict[''])
  assert approx_equal(r.clashscore, 125.) and approx_equal(
    r.clashscore_b_cutoff, 125.), (r.clashscore, r.clashscore_b_cutoff)
  # two different atoms: C with the mate of D, and D with the mate of C
  two = [(3, 5, 0), (-3, 7, 0)]
  r = score(cl_crystal(two), count_symmetry_clashes=True)
  found = r.list_dict['']
  assert len(found) == 1, lines_of(found)
  assert labels(found[0]) == ("C CL 1 CL", "D CL 1 CL")
  assert operator(found[0]) == TWOFOLD
  assert found[0].weight == 1.0
  assert "weight" not in text_of(r) + show_of(r), text_of(r)
  assert approx_equal(r.clashscore, 200.), r.clashscore
  r = score(cl_crystal(two, both=True), count_symmetry_clashes=True)
  assert len(r.list_dict['']) == 2 and mates(r.list_dict['']) == []
  assert approx_equal(r.clashscore, 200.), r.clashscore
  print("test_one_crystal_in_two_settings OK")

def conformer(text, chain, occ, altloc):
  """text with the occupancy and the altloc of the atoms of one chain set."""
  lines = []
  for line in text.splitlines():
    if line.startswith(("ATOM", "HETATM")) and line[21] == chain:
      line = line[:16] + altloc + line[17:54] + "%6.2f" % occ + line[60:]
    lines.append(line)
  assert lines != text.splitlines(), chain
  return "\n".join(lines) + "\n"

def test_alternate_conformations():
  """A contact with a mate is left out when the two occupancies sum to 1 or
  less, whatever the altlocs: the altloc of an image does not say which
  conformer the neighbouring molecule has. A Cl 1.2 A from the twofold at
  occupancy 0.5: no clash with its own image, with altloc A as without an
  altloc. At 0.6 the clash is there. Two Cl in altlocs A and B at 0.5 each,
  each next to its own image and to the image of the other: no clash."""
  one = cl_crystal([(1.2, 5, 0)])
  for altloc in (" ", "A"):
    r = score(conformer(one, "C", 0.5, altloc), count_symmetry_clashes=True)
    assert r.list_dict[''] == [], (altloc, lines_of(r.list_dict['']))
    assert r.clashscore == 0, (altloc, r.clashscore)
  r = score(conformer(one, "C", 0.6, "A"), count_symmetry_clashes=True)
  found = r.list_dict['']
  assert len(found) == 1 and found[0].weight == 0.5, lines_of(found)
  assert operator(found[0]) == TWOFOLD
  assert approx_equal(r.clashscore, 125.)
  two = cl_crystal([(1.2, 5, 0), (-1.2, 5.4, 0)])
  text = conformer(conformer(two, "C", 0.5, "A"), "D", 0.5, "B")
  r = score(text, count_symmetry_clashes=True)
  assert r.list_dict[''] == [], lines_of(r.list_dict[''])
  assert r.clashscore == 0, r.clashscore
  print("test_alternate_conformations OK")

def test_own_image_under_a_translation():
  """P 1, a = 2.6 A: an atom 2.6 A from its own images at +a and -a. They
  are one contact, and a translation is not its own inverse: one clash, at
  full weight, listed with the operator whose text sorts first."""
  text = (CELL_2_6
    + atom_line(1, " CB", "ALA", "A", (0, 5, 0), "C") + "TER\n"
    + atom_line(3, " O", "HOH", "W", (1, 13, 0), "O", "HETATM")
    + atom_line(4, " H1", "HOH", "W", (1.9, 13, 0), "H", "HETATM")
    + atom_line(5, " H2", "HOH", "W", (0.7, 13.8, 0), "H", "HETATM")
    + "END\n")
  r = score(text, count_symmetry_clashes=True)
  found = r.list_dict['']
  assert len(found) == 1, lines_of(found)
  assert labels(found[0]) == ("A ALA 1 CB", "A ALA 1 CB")
  assert operator(found[0]) == "x+1,y,z", found[0].format_old()
  assert found[0].weight == 1.0
  assert "weight" not in found[0].format_old(), found[0].format_old()
  assert approx_equal(found[0].overlap, -0.79, eps=0.01)
  assert approx_equal(r.clashscore, 1000.)
  print("test_own_image_under_a_translation OK")

def test_special_position():
  """A C on the twofold (M) and a C 2.6 A from it (B): B with M inside the
  model and M with the mate of B are one contact. One clash, inside the
  model. (probe2 gives no clash for a Cl 2.6 A from a C.)"""
  text = with_atoms(f1_str,
    atom_line(31, " CB", "ALA", "C", (15, 10, 15), "C", occ=0.5),
    atom_line(32, " CB", "ALA", "D", (17.6, 10, 15), "C"))
  off = score(text)
  assert len(off.list_dict['']) == 1, lines_of(off.results)
  r = score(text, count_symmetry_clashes=True)
  assert len(r.list_dict['']) == 1 and mates(r.list_dict['']) == [], \
    lines_of(r.list_dict[''])
  assert sorted(labels(r.list_dict[''][0])) == ["C ALA 1 CB", "D ALA 1 CB"]
  assert r.list_dict[''][0].overlap == off.list_dict[''][0].overlap
  assert approx_equal(r.clashscore, off.clashscore)
  assert approx_equal(r.clash_dict_inside_model[''], off.clashscore)
  print("test_special_position OK")

def test_hydrogen_bond_per_image():
  """The rules inside a model hold per key (two labels and the image): the
  worst overlap of a contact, and a hydrogen bond takes out the clash of its
  own contact only. On records made by hand."""
  from libtbx import group_args
  from mmtbx.validation import atom_info
  cs = crystal.symmetry((5.2, 30, 30, 90, 90, 90), "P 1")
  def atom(chain, name, xyz):
    return (group_args(xyz=xyz, b=20.0), atom_info(model_id="", chain_id=chain,
      resseq=1, icode="", resname="SER", altloc="", name=name))
  hg, info_hg = atom("A", " HG ", (0, 5, 0))
  def record(kind, op, gap, reverse=False):
    # HG with the copy of O under op; reverse: the same contact seen from O
    rt = sgtbx.rt_mx(op)
    copy, info_o = atom("B", " O  ", cs.unit_cell().orthogonalize(
      rt * cs.unit_cell().fractionalize((2.0, 5, 0))))
    if not reverse:
      return (kind, hg, copy, rt, gap, (1, 5, 0), info_hg, info_o)
    o = group_args(xyz=(2.0, 5, 0), b=20.0)
    back = group_args(b=20.0, xyz=cs.unit_cell().orthogonalize(
      rt.inverse() * cs.unit_cell().fractionalize(hg.xyz)))
    return (kind, o, back, rt.inverse(), gap, (1, 5, 0), info_o, info_hg)
  manager = cs2.probe_clashscore_manager()
  def clashes(*records):
    return [(operator(c), c.overlap)
            for c in manager.symmetry_clashes_of(list(records), cs)]
  one = record("bo", "x-1,y,z", -0.9)
  assert clashes(one) == [("x-1,y,z", -0.9)]
  # a hydrogen bond to another image leaves it; one to this image takes it out
  assert clashes(one, record("hb", "x+1,y,z", -0.2)) == [("x-1,y,z", -0.9)]
  assert clashes(one, record("hb", "x-1,y,z", -0.2)) == []
  # also when the hydrogen bond is seen from the other atom
  assert clashes(one, record("hb", "x-1,y,z", -0.2, reverse=True)) == []
  assert clashes(one, record("hb", "x+1,y,z", -0.2, reverse=True)) == \
    [("x-1,y,z", -0.9)]
  # the worst overlap per image, from either side; worst image first
  assert clashes(one, record("bo", "x-1,y,z", -1.1, reverse=True),
                 record("bo", "x+1,y,z", -0.5), record("bo", "x+1,y,z", -0.45)
                 ) == [("x-1,y,z", -1.1), ("x+1,y,z", -0.5)]
  print("test_hydrogen_bond_per_image OK")

def test_bonds_across_symmetry():
  """A disulfide onto the own mate and a peptide closed onto a mate: bonded
  atoms and their neighbours do not clash."""
  for text in (cys_h_str, cyclic_str):
    r = score(text, count_symmetry_clashes=True)
    assert r.list_dict[''] == [], lines_of(r.list_dict[''])
    assert r.clashscore == 0, r.clashscore
  print("test_bonds_across_symmetry OK")

def test_ensemble():
  """Every MODEL is processed at its own coordinates: the bond across
  symmetry of one MODEL is not that of the other (SG - SG of the mate is
  4.04 then 2.04 A; 2.04 then 3.14 A). The clash of SG with its own image
  under the twofold counts one half. results and n_outliers are those of
  the first MODEL."""
  r = score(cys_ensemble((1.00, 0.00)), count_symmetry_clashes=True)
  ids = sorted(r.list_dict)
  assert len(ids) == 2 and ids == sorted(r.clash_dict_inside_model), ids
  for k in ids:
    assert r.list_dict[k] == [], (k, lines_of(r.list_dict[k]))
    assert r.clash_dict[k] == 0 and r.clash_dict_inside_model[k] == 0
  # the managers probe2 gets: one per MODEL, each with restraints of its own
  real = cs2.probe_clashscore_manager.run_probe_clashscore
  seen = []
  def spy(self, data_manager, model, processed=False, **kw):
    seen.append((model, processed, model.get_restraints_manager()))
    return real(self, data_manager, model, processed=processed, **kw)
  cs2.probe_clashscore_manager.run_probe_clashscore = spy
  try:
    r = score(cys_ensemble((0.00, 0.55)), count_symmetry_clashes=True)
  finally:
    cs2.probe_clashscore_manager.run_probe_clashscore = real
  assert len(seen) == 2 and seen[0][1] and seen[1][1]
  assert seen[0][0] is not seen[1][0]
  assert seen[0][2].geometry is not seen[1][2].geometry
  assert r.list_dict[ids[0]] == []
  assert r.results is r.list_dict[ids[0]] and r.n_outliers == 0
  found = r.list_dict[ids[1]]
  assert len(found) == 1, lines_of(found)
  assert labels(found[0]) == ("A CYS 1 SG", "A CYS 1 SG")
  assert operator(found[0]) == "-x,y,-z"
  assert approx_equal(found[0].overlap, -0.450, eps=0.005)
  assert found[0].weight == 0.5
  assert r.clash_dict[ids[0]] == 0
  assert approx_equal(r.clash_dict[ids[1]], 62.5)
  assert r.clash_dict_inside_model[ids[1]] == 0
  assert text_of(r) == """\
Bad Clashes >= 0.4 Angstrom MODEL%(m1)s
Bad Clashes >= 0.4 Angstrom MODEL%(m2)s
 A   1  CYS  SG   A   1  CYS  SG  :0.450 (-x,y,-z) [weight 0.5]
MODEL %(m1)s clashscore = 0.00
MODEL %(m1)s clashscore inside the model = 0.00
MODEL %(m2)s clashscore = 62.50
MODEL %(m2)s clashscore inside the model = 0.00
""" % dict(m1=ids[0], m2=ids[1]), text_of(r)
  data = counted(r, {ids[0]: True, ids[1]: True})
  assert [e["model_id"] for e in data["flat_results"]] == [ids[1]]
  assert data["summary_results"][ids[0]]["num_symmetry_clashes"] == 0
  assert data["summary_results"][ids[1]]["num_symmetry_clashes"] == 1
  assert data["summary_results"][ids[1]]["num_clashes"] == 1
  print("test_ensemble OK")

def blank_elements(text, records=("ATOM", "HETATM")):
  return "".join(l[:66] + "\n" if l.startswith(records) else
                 l + "\n" for l in text.splitlines())

def test_no_element_columns():
  """A Zn 1.6 A from Asp OD1 of a mate: the copy of the Zn is an ion, and
  bound, not clashing. Also when the file has no element columns (no H is
  seen then, and the H are placed again), and when only the Zn has none (the
  H are kept, and the Zn gets its element when the model is processed: the
  copies are made after that)."""
  text = with_atoms(f1_str, atom_line(40, "ZN", " ZN", "Z",
    (23.854, 21.336, 14.940), "ZN", "HETATM"))
  zn_blank = blank_elements(text, ("HETATM",))
  real = cs2.check_and_add_hydrogen
  placed = []
  def spy(**kw):
    out = real(**kw)
    placed.append(out[1])
    return out
  cs2.check_and_add_hydrogen = spy
  try:
    for t in (text, blank_elements(text), zn_blank):
      r = score(t, count_symmetry_clashes=True)
      assert r.list_dict[''] == [], lines_of(r.list_dict[''])
  finally:
    cs2.check_and_add_hydrogen = real
  assert placed == [False, True, False], placed
  print("test_no_element_columns OK")

def test_model_that_is_not_processed():
  """With the option the model is processed in clashscore2.__init__, and
  only a processed model gets copies. An exception of process() goes to the
  caller; a model that comes back without restraints stops with a Sorry."""
  original = mmtbx.model.manager.process
  def run(replacement):
    def process(manager, *args, **kwargs):
      if sys._getframe(1).f_code is cs2.clashscore2.__init__.__code__:
        return replacement()
      return original(manager, *args, **kwargs)
    mmtbx.model.manager.process = process
    try:
      return score(f2_str, count_symmetry_clashes=True)
    finally:
      mmtbx.model.manager.process = original
  def fail():
    raise RuntimeError("processing made to fail")
  try:
    run(fail)
  except RuntimeError as e:
    assert "processing made to fail" in str(e)
  else:
    raise AssertionError("the exception of process() did not come through")
  try:
    run(lambda: None)
  except Sorry as e:
    assert "count_symmetry_clashes" in str(e) and "restraints" in str(e), \
      str(e)
  else:
    raise AssertionError("no Sorry for a model without restraints")
  print("test_model_that_is_not_processed OK")

def test_show_one_numbered_model():
  """A file with one MODEL 1 has its results under '   1': show() gives the
  list of that MODEL and the summary. A fault of master, option off too."""
  def one(text):
    return ensemble(text.splitlines()[0], [text])
  # option off: the lines of the file without a MODEL record
  for text in (f2_str, pair(2.68)):
    plain = scored(text)
    r = score(one(text))
    assert list(r.list_dict) == ['   1'] and list(plain.list_dict) == ['']
    assert show_of(r) == show_of(plain), show_of(r)
    assert show_of(r) == (
      " A   1  ALA  CB       B   1  ALA  CB         0.707\n"
      "clashscore = 500.00\n" if text != f2_str else "clashscore = 0.00\n"), \
      show_of(r)
  # option on
  r = score(one(pair(2.68)), count_symmetry_clashes=True)
  assert show_of(r) == """\
 A   1  ALA  CB       B   1  ALA  CB         0.866 (x-1,y,z)
 A   1  ALA  CB       B   1  ALA  CB         0.707
clashscore = 1000.00
clashscore inside the model = 500.00
""", show_of(r)
  print("test_show_one_numbered_model OK")

NEW_ATTRIBUTES = dict(count_symmetry_clashes=False,
  clash_dict_inside_model={}, clash_dict_b_cutoff_inside_model={})

def test_pickle():
  """A result pickled before the option has none of its attributes: loaded,
  it has their values of the option off and reports as it did. A result
  with clashes with mates comes back with them."""
  r = scored(f2_str, b_factor_cutoff=40)
  before = snapshot(r)
  assert scores(r) == OFF_EXPECTED["f2_b"]
  # the state such a pickle holds, through a pickle, into a new object
  state = r.__getstate__()
  for name in NEW_ATTRIBUTES:
    del state[name]
  old = cs2.clashscore2.__new__(cs2.clashscore2)
  old.__setstate__(pickle.loads(pickle.dumps(state)))
  for name, value in NEW_ATTRIBUTES.items():
    assert getattr(old, name) == value, (name, getattr(old, name))
  assert snapshot(old) == before
  s = StringIO()
  old.show_summary(out=s)
  assert s.getvalue() == ("clashscore = 0.00\n"
    "clashscore (B factor cutoff = 40) = 0.000000\n"), s.getvalue()
  r = score(f2_str, count_symmetry_clashes=True, b_factor_cutoff=40)
  back = pickle.loads(pickle.dumps(r))
  assert back.count_symmetry_clashes is True
  found = back.list_dict['']
  assert len(found) == 1 and isinstance(found[0], cs2.symmetry_clash)
  assert operator(found[0]) == MATE and found[0].weight == 1.0
  assert back.n_outliers == 1 and len(back.results) == 1
  assert back.clash_dict_inside_model == {'': 0.0}
  assert back.clash_dict_b_cutoff_inside_model == {'': 0.0}
  assert text_of(back) == text_of(r) and show_of(back) == show_of(r)
  assert back.as_JSON() == r.as_JSON()
  print("test_pickle OK")

def test_no_cell():
  """No cell, or the CRYST1 1 1 1 placeholder: no mates. The scores of the
  option off, one line that says so, and in the JSON
  "symmetry_clashes_counted": false."""
  off = scored(pair(2.68, cell=""), b_factor_cutoff=40)
  for cell in ("", PLACEHOLDER):
    r = score(pair(2.68, cell=cell), count_symmetry_clashes=True,
              b_factor_cutoff=40)
    assert r.count_symmetry_clashes is True
    assert r.clash_dict_inside_model == {}
    assert r.clash_dict_b_cutoff_inside_model == {}
    assert approx_equal(r.clashscore, 500.) and r.clashscore == off.clashscore
    assert r.clashscore_b_cutoff == off.clashscore_b_cutoff
    line = "No unit cell: clashes with symmetry mates are not counted.\n"
    assert text_of(r) == text_of(off) + line, text_of(r)
    assert show_of(r) == show_of(off) + line, show_of(r)
    assert counted(r, {'': False}) == json.loads(off.as_JSON())
  print("test_no_cell OK")

def assert_sorry(word, text, **kw):
  try:
    score(text, count_symmetry_clashes=True, **kw)
  except Sorry as e:
    assert word in str(e), str(e)
  else:
    raise AssertionError("no Sorry (%s)" % word)

def test_refusals():
  """Not counted: the paths that do not go through the contact records."""
  assert_sorry("fast", f2_str, fast=True, condensed_probe=True)
  assert_sorry("condensed_probe", f2_str, condensed_probe=True)
  cs2.probe_clashscore_manager.use_contact_records = False
  try:
    assert_sorry("use_contact_records", f2_str)
  finally:
    cs2.probe_clashscore_manager.use_contact_records = True
  # without the option a model with a shift runs
  score(f2_str, shift=(10., 20., 30.))
  # a shift of zero is no shift
  dm = DataManager(["model"])
  dm.process_model_str("model", f2_str)
  dm.get_model().set_unit_cell_crystal_symmetry_and_shift_cart()
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  r = cs2.clashscore2(params, data_manager=dm, out=null_out(),
    keep_hydrogens=True, count_symmetry_clashes=True)
  assert len(mates(r.list_dict[''])) == 1
  print("test_refusals OK")

SHIFT = (10., 20., 30.)

def model_state(model):
  cs, ucs = model.crystal_symmetry(), model.unit_cell_crystal_symmetry()
  return (list(model.get_sites_cart()), tuple(model.shift_cart()),
    cs.unit_cell().parameters(), cs.space_group(),
    ucs.unit_cell().parameters(), ucs.space_group())

def shifted_and_not(text, **kw):
  """clashscore2 on text and on text shifted by SHIFT into a P 1 box in
  memory, its own cell kept as the cell of the crystal: both results. The
  shifted model the caller gave is as before the call."""
  kw.setdefault("count_symmetry_clashes", True)
  plain = score(text, **kw)
  dm = DataManager(["model"])
  dm.process_model_str("model", text)
  model = dm.get_model()
  model.shift_model_and_set_crystal_symmetry(shift_cart=SHIFT,
    crystal_symmetry=crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1"))
  before = model_state(model)
  assert before[1] == SHIFT and before[2] != before[4]
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  kw.setdefault("keep_hydrogens", True)
  shifted = cs2.clashscore2(params, data_manager=dm, out=null_out(), **kw)
  assert dm.get_model() is model
  assert model_state(model) == before
  return plain, shifted

def listed(result):
  """Per MODEL: the clashes without their points."""
  return dict((k, [(c.id_str(), operator(c), getattr(c, "weight", None),
    c.overlap, c.max_b_factor, c.probe_type, c.outlier) for c in v])
    for k, v in result.list_dict.items())

def assert_as_unshifted(plain, shifted):
  """The clashes, their operators and weights and the scores of the
  shifted model are those of the model in the crystal; the clash points are
  in the frame of the caller."""
  assert listed(shifted) == listed(plain), (listed(shifted), listed(plain))
  for name in ("clashscore", "clashscore_b_cutoff", "clash_dict",
      "clash_dict_b_cutoff", "clash_dict_inside_model",
      "clash_dict_b_cutoff_inside_model", "n_outliers"):
    assert getattr(shifted, name) == getattr(plain, name), name
  assert [c.id_str() for c in shifted.results] == [
    c.id_str() for c in plain.results]
  for key in plain.list_dict:
    for a, b in zip(plain.list_dict[key], shifted.list_dict[key]):
      assert max(abs(y - x - d) for x, y, d in zip(a.xyz, b.xyz, SHIFT)) \
        < 2.e-3, (a.xyz, b.xyz)
  for a, b in zip(plain.as_coot_data(), shifted.as_coot_data()):
    assert a[:3] == b[:3] and max(abs(y - x - d)
      for x, y, d in zip(a[3], b[3], SHIFT)) < 2.e-3, (a, b)
  assert json.loads(shifted.as_JSON())["flat_results"] and [
    (d.get("target_symop"), d.get("weight")) for d in
    json.loads(shifted.as_JSON())["flat_results"]] == [
    (d.get("target_symop"), d.get("weight")) for d in
    json.loads(plain.as_JSON())["flat_results"]]

def test_shifted_model():
  """A model that a program cut into a box in memory carries a shift and
  the cell of the crystal. Its clashes with mates are those of the model in
  the crystal, with the same operators and scores; the clash points are
  shifted, as the model is. H kept and H added."""
  plain, shifted = shifted_and_not(f2_str, b_factor_cutoff=40)
  assert len(mates(plain.list_dict[''])) == 1
  assert operator(mates(plain.list_dict[''])[0]) == MATE
  assert_as_unshifted(plain, shifted)
  assert len(mates(shifted.list_dict[''])) == 1
  assert approx_equal(shifted.clashscore, 1000. / 29, eps=1.e-6)
  # the model with H is in the frame of the caller, the processed model in
  # the frame of the crystal
  plain, shifted = shifted_and_not(f2_str, keep_processed_model=True)
  for result, shift, cell in ((plain, None, 30.), (shifted, SHIFT, 45.)):
    h = result.hydrogenated_model
    assert h.shift_cart() is None if shift is None else \
      tuple(h.shift_cart()) == shift
    assert h.crystal_symmetry().unit_cell().parameters()[0] == cell
  assert approx_equal(
    shifted.hydrogenated_model.get_sites_cart().as_double(),
    (plain.hydrogenated_model.get_sites_cart() + SHIFT).as_double(),
    eps=1.e-6)
  p = shifted.processed_model
  assert p.crystal_symmetry().unit_cell().parameters()[0] == 30.
  assert approx_equal(p.get_sites_cart().as_double(),
    plain.processed_model.get_sites_cart().as_double(), eps=1.e-6)
  # H added, with the mates in view: Ser OG and Asp OD2 of the mate stay
  # 2.14 A apart
  plain, shifted = shifted_and_not(f2_str, keep_hydrogens=False)
  assert len(mates(plain.list_dict[''])) >= 1, lines_of(plain.list_dict[''])
  assert_as_unshifted(plain, shifted)
  assert approx_equal(
    shifted.hydrogenated_model.get_sites_cart().as_double(),
    (plain.hydrogenated_model.get_sites_cart() + SHIFT).as_double(),
    eps=1.e-3)
  assert tuple(shifted.hydrogenated_model.shift_cart()) == SHIFT
  print("test_shifted_model OK")

def test_shifted_model_own_image_and_occupancy():
  """Shifted as in the crystal: an atom with its own image across the
  twofold counts one half; at an occupancy sum of 1 the contact is left
  out."""
  one = cl_crystal([(1.2, 5, 0)])
  plain, shifted = shifted_and_not(conformer(one, "C", 0.6, "A"))
  found = shifted.list_dict['']
  assert len(found) == 1 and found[0].weight == 0.5, lines_of(found)
  assert operator(found[0]) == TWOFOLD
  assert "[weight 0.5]" in found[0].format_old()
  assert approx_equal(shifted.clashscore, 125.)
  assert_as_unshifted(plain, shifted)
  # the point of the clash: between the Cl at x = 1.2 and its image at
  # x = -1.2 in the crystal, shifted
  x, y, z = found[0].xyz
  assert abs(x - 10) < 1.2 and abs(y - 25) < 0.3 and abs(z - 30) < 0.3, \
    found[0].xyz
  off = score(conformer(one, "C", 0.5, "A"), shift=SHIFT,
    count_symmetry_clashes=True)
  assert off.list_dict[''] == [] and off.clashscore == 0
  assert counted(off, {'': True})
  print("test_shifted_model_own_image_and_occupancy OK")

def score_model(model, keep_hydrogens=True):
  """The model as it is, in memory, with the mates counted."""
  dm = DataManager(["model"])
  dm.add_model("model", model)
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  return cs2.clashscore2(params, data_manager=dm, out=null_out(),
    keep_hydrogens=keep_hydrogens, count_symmetry_clashes=True)

def again(result):
  """A second call, on the model with H that the first returned."""
  return score_model(result.hydrogenated_model)

def cells_of(model):
  """The first cell edge of the working cell and of the original one"""
  return tuple(None if cs is None else cs.unit_cell().parameters()[0]
    for cs in (model.crystal_symmetry(), model.unit_cell_crystal_symmetry()))

def test_zero_shift_with_another_cell():
  """A model in a box with a shift of zero and the cell of the crystal as
  its original cell: counted in the crystal, and the model that is returned
  still has that cell, so that a second call counts the same."""
  for keep in (True, False):
    r = score(f2_str, shift=(0., 0., 0.), count_symmetry_clashes=True,
      keep_hydrogens=keep)
    for result in (r, again(r)):
      assert approx_equal(result.clashscore, 1000. / 29, eps=1.e-6), keep
      found = mates(result.list_dict[''])
      assert len(found) == 1 and operator(found[0]) == MATE, keep
      h = result.hydrogenated_model
      assert tuple(h.shift_cart()) == (0, 0, 0), keep
      assert cells_of(h) == (45., 30.), (keep, cells_of(h))
      assert h.unit_cell_crystal_symmetry().space_group() == \
        sgtbx.space_group_info("P 1 2 1").group(), keep
  print("test_zero_shift_with_another_cell OK")

REAL_P1 = "CRYST1   10.000   45.000   45.000  90.00  90.00  90.00 P 1\n"

def test_zero_shift_with_a_cell_near_the_working_cell():
  """A shift of zero and a working cell that differs from the cell of the
  crystal by under 1 % in one edge: counted in the crystal, also in a
  second call. The mate moves with the edge, and with it the overlap."""
  near = crystal.symmetry((30.27, 30, 30, 90, 90, 90), "P 1 2 1")
  for text, kw, expected, line, edges in (
      (f2_str, dict(box=near), 1000. / 29,
        " A   1  SER  OG   B   1  ASP  OD2 :0.618 (-x+1,y,-z+1)",
        (30.27, 30.)),
      (pair(7.05, cell=REAL_P1), dict(width=10.08), 500.,
        " A   1  ALA  CB   B   1  ALA  CB  :0.439 (x-1,y,z)", (10.08, 10.))):
    for keep in (True, False):
      r = score(text, shift=(0., 0., 0.), count_symmetry_clashes=True,
        keep_hydrogens=keep, **kw)
      for i_call, result in enumerate((r, again(r))):
        case = (line, keep, i_call)
        assert approx_equal(result.clashscore, expected, eps=1.e-6), case
        found = lines_of(mates(result.list_dict['']))
        assert found == [line], (case, found)
        h = result.hydrogenated_model
        assert h.shift_cart() is not None, case
        assert tuple(h.shift_cart()) == (0, 0, 0), case
        assert max(abs(x - y) for x, y in zip(cells_of(h), edges)) < 1.e-6, (
          case, cells_of(h))
  print("test_zero_shift_with_a_cell_near_the_working_cell OK")

def saved_dots(result):
  return json.loads(result.probe_clashscore_manager.probe_json)[
    "flat_results"]

def test_shifted_model_saved_dots():
  """save_probe_output: the saved dots of a shifted model are in the frame
  of the caller, as the model with H and the clash points are. Each loc
  and spike is that of the model in the crystal plus the shift; nothing
  else of a dot differs."""
  for keep in (True, False):
    plain, shifted = shifted_and_not(f2_str, keep_hydrogens=keep,
      save_probe_output=True)
    assert_as_unshifted(plain, shifted)
    u, v = saved_dots(plain), saved_dots(shifted)
    assert len(u) == len(v) > 0
    for a, b in zip(u, v):
      for key in ("loc", "spike"):
        assert max(abs(y - x - d) for x, y, d in zip(a[key], b[key], SHIFT)) \
          < 2.e-3, (keep, key, a[key], b[key])
      assert dict((k, a[k]) for k in a if k not in ("loc", "spike")) == \
        dict((k, b[k]) for k in b if k not in ("loc", "spike")), (a, b)
  print("test_shifted_model_saved_dots OK")

def test_placement():
  """With the option alone, H are placed with the mates in view: Ser HG
  points at Asp OD2 of the mate, as with include_symmetric_copies=True."""
  from mmtbx.regression.tst_reduce_switch import _hg_to_asp
  from mmtbx.regression import tst_reduce2_symmetry_copies as tsc
  d = _hg_to_asp(score(tsc.ser_asp_str, keep_hydrogens=False,
                       ).hydrogenated_model)
  assert d > 2.5, d
  r = score(tsc.ser_asp_str, keep_hydrogens=False, count_symmetry_clashes=True)
  d = _hg_to_asp(r.hydrogenated_model)
  assert d < 2.0, d
  assert r.list_dict[''] == []
  print("test_placement OK")

def test_second_run_and_processed_model():
  """save_probe_output: of the two runs of probe2 only the first gets
  copies, and the result is the same. keep_processed_model: the first MODEL
  as processed. With a water 2.9 A from Ser O, which gets a Phantom
  Hydrogen, probe2 runs on a copy of the kept model."""
  real_run, real_copies = probe2.Program.run, \
    probe2.Program.overrideSymmetryCopies
  calls = []
  def run(self):
    calls.append("run")
    return real_run(self)
  def copies(self, *args, **kw):
    calls.append("copies")
    return real_copies(self, *args, **kw)
  probe2.Program.run, probe2.Program.overrideSymmetryCopies = run, copies
  try:
    r = score(f2_str, count_symmetry_clashes=True, save_probe_output=True,
              keep_processed_model=True)
  finally:
    probe2.Program.run, probe2.Program.overrideSymmetryCopies = \
      real_run, real_copies
  assert calls == ["copies", "run", "run"], calls
  assert lines_of(r.list_dict['']) == lines_of(
    scored(f2_str, count_symmetry_clashes=True).list_dict[''])
  assert approx_equal(r.clashscore, 1000. / 29, eps=1.e-6)
  assert r.probe_clashscore_manager.probe_json is not None
  assert r.processed_model is not None
  assert r.processed_model is r.processed_master
  assert r.processed_model.get_restraints_manager() is not None
  assert r.processed_model.get_number_of_atoms() == 29
  text = with_atoms(f2_str,
    atom_line(31, " O", "HOH", "W", (25.913, 29.563, 13.105), "O", "HETATM"))
  real = cs2.probe_clashscore_manager.run_probe_clashscore
  seen = []
  def spy(self, data_manager, model, **kw):
    seen.append(model)
    return real(self, data_manager, model, **kw)
  cs2.probe_clashscore_manager.run_probe_clashscore = spy
  try:
    r = score(text, count_symmetry_clashes=True, keep_processed_model=True)
  finally:
    cs2.probe_clashscore_manager.run_probe_clashscore = real
  assert len(mates(r.list_dict[''])) == 1
  assert approx_equal(r.clashscore, 1000. / 29, eps=1.e-6)
  assert r.processed_model is r.processed_master
  assert len(seen) == 1 and seen[0] is not r.processed_model
  assert seen[0].get_number_of_atoms() == 30
  assert r.processed_model.get_number_of_atoms() == 30
  print("test_second_run_and_processed_model OK")

def test_program():
  """The parameter of mmtbx.programs.clashscore2 reaches the class; the text
  has both scores and the clash in the list, the JSON has it in
  flat_results."""
  from iotbx.cli_parser import run_program
  from mmtbx.programs import clashscore2
  tmp = tempfile.mkdtemp(prefix="tst_cs2_symmetry_clashes_")
  try:
    _program(run_program, clashscore2, os.path.join(tmp, "f2.pdb"))
  finally:
    shutil.rmtree(tmp)
  print("test_program OK")

def _program(run_program, clashscore2, file_name):
  with open(file_name, "w") as f:
    f.write(f2_str)
  args = [file_name, "keep_hydrogens=True"]
  log = StringIO()
  r = run_program(program_class=clashscore2.Program, logger=log, args=args)
  assert r.count_symmetry_clashes is False and r.list_dict[''] == []
  assert "inside the model" not in log.getvalue()
  assert "symmetry" not in r.as_JSON()
  log = StringIO()
  r = run_program(program_class=clashscore2.Program, logger=log,
    args=args + ["count_symmetry_clashes=True"])
  assert r.count_symmetry_clashes is True
  assert len(mates(r.list_dict[''])) == 1
  text = log.getvalue()
  assert """\
Bad Clashes >= 0.4 Angstrom:
 A   1  SER  OG   B   1  ASP  OD2 :0.618 (-x+1,y,-z+1)
clashscore = 34.48
clashscore inside the model = 0.00
""" in text, text
  assert [e["target_symop"] for e in json.loads(r.as_JSON())["flat_results"]] \
    == [MATE]
  # without verbose: one number, the score with mates
  log = StringIO()
  run_program(program_class=clashscore2.Program, logger=log,
    args=args + ["count_symmetry_clashes=True", "verbose=False"])
  assert "\nStarting job\n%s\n34.48\n" % ("=" * 79) in log.getvalue(), \
    log.getvalue()

if __name__ == "__main__":
  test_off_is_unchanged()
  test_clash_with_a_mate()
  test_b_factor_cutoff()
  test_two_images_of_one_pair()
  test_inside_and_across()
  test_mate_between_two_atoms()
  test_one_crystal_in_two_settings()
  test_alternate_conformations()
  test_own_image_under_a_translation()
  test_special_position()
  test_hydrogen_bond_per_image()
  test_bonds_across_symmetry()
  test_ensemble()
  test_no_element_columns()
  test_model_that_is_not_processed()
  test_show_one_numbered_model()
  test_pickle()
  test_no_cell()
  test_refusals()
  test_shifted_model()
  test_shifted_model_own_image_and_occupancy()
  test_zero_shift_with_another_cell()
  test_zero_shift_with_a_cell_near_the_working_cell()
  test_shifted_model_saved_dots()
  test_placement()
  test_second_run_and_processed_model()
  test_program()
  print("OK")
