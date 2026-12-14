"""
mmtbx.validation.clashscore2 with count_symmetry_clashes=True: the clashes
with symmetry mates are counted, one per contact in the crystal, and listed
with the operator of atom 2. With the option off nothing changes.
"""
from __future__ import absolute_import, division, print_function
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

def score(text, shift=None, **kw):
  dm = DataManager(["model"])
  dm.process_model_str("model", text)
  if shift is not None:
    dm.get_model().shift_model_and_set_crystal_symmetry(shift_cart=shift,
      crystal_symmetry=crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1"))
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  kw.setdefault("keep_hydrogens", True)
  return cs2.clashscore2(params, data_manager=dm, out=null_out(), **kw)

def text_of(result):
  s = StringIO()
  result.show_old_output(out=s)
  return s.getvalue()

def show_of(result):
  s = StringIO()
  result.show(out=s)
  return s.getvalue()

def snapshot(result):
  """Text, JSON and attributes of a result, as they are without the option."""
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

# snapshot() of off_cases() on cctbx_project 934d1938f6 (before the option)
OFF_EXPECTED = {'cys_ensemble': {'clash_dict': {'   1': 0.0, '   2': 0.0},
                  'clash_dict_b_cutoff': {'   1': None, '   2': None},
                  'clashscore': 0.0,
                  'clashscore_b_cutoff': None,
                  'coot': [],
                  'json': '{\n'
                          '  "validation_type": "clashscore",\n'
                          '  "flat_results": [],\n'
                          '  "hierarchical_results": {},\n'
                          '  "summary_results": {\n'
                          '    "   1": {\n'
                          '      "clashscore": 0.0,\n'
                          '      "num_clashes": 0\n'
                          '    },\n'
                          '    "   2": {\n'
                          '      "clashscore": 0.0,\n'
                          '      "num_clashes": 0\n'
                          '    }\n'
                          '  }\n'
                          '}',
                  'list_dict': {'   1': [], '   2': []},
                  'n_outliers': 0,
                  'results': [],
                  'show': 'MODEL    1 clashscore = 0.00\n'
                          'MODEL    2 clashscore = 0.00\n',
                  'text': 'Bad Clashes >= 0.4 Angstrom MODEL   1\n'
                          'Bad Clashes >= 0.4 Angstrom MODEL   2\n'
                          'MODEL    1 clashscore = 0.00\n'
                          'MODEL    2 clashscore = 0.00\n'},
 'f2': {'clash_dict': {'': 0.0},
        'clash_dict_b_cutoff': {'': None},
        'clashscore': 0.0,
        'clashscore_b_cutoff': None,
        'coot': [],
        'json': '{\n'
                '  "validation_type": "clashscore",\n'
                '  "flat_results": [],\n'
                '  "hierarchical_results": {},\n'
                '  "summary_results": {\n'
                '    "": {\n'
                '      "clashscore": 0.0,\n'
                '      "num_clashes": 0\n'
                '    }\n'
                '  }\n'
                '}',
        'list_dict': {'': []},
        'n_outliers': 0,
        'results': [],
        'show': 'clashscore = 0.00\n',
        'text': 'Bad Clashes >= 0.4 Angstrom:\nclashscore = 0.00\n'},
 'f2_b': {'clash_dict': {'': 0.0},
          'clash_dict_b_cutoff': {'': 0.0},
          'clashscore': 0.0,
          'clashscore_b_cutoff': 0.0,
          'coot': [],
          'json': '{\n'
                  '  "validation_type": "clashscore",\n'
                  '  "flat_results": [],\n'
                  '  "hierarchical_results": {},\n'
                  '  "summary_results": {\n'
                  '    "": {\n'
                  '      "clashscore": 0.0,\n'
                  '      "num_clashes": 0\n'
                  '    }\n'
                  '  }\n'
                  '}',
          'list_dict': {'': []},
          'n_outliers': 0,
          'results': [],
          'show': 'clashscore = 0.00\n'
                  'clashscore (B factor cutoff = 40) = 0.000000\n',
          'text': 'Bad Clashes >= 0.4 Angstrom:\n'
                  'clashscore = 0.00\n'
                  'clashscore (B factor cutoff = 40) = 0.000000\n'},
 'no_cell': {'clash_dict': {'': 500.0},
             'clash_dict_b_cutoff': {'': 500.0},
             'clashscore': 500.0,
             'clashscore_b_cutoff': 500.0,
             'coot': [(' A   1  ALA  CB ',
                       ' B   1  ALA  CB ',
                       -0.707,
                       (1.695, 5.006, -0.127))],
             'json': '{\n'
                     '  "validation_type": "clashscore",\n'
                     '  "flat_results": [\n'
                     '    {\n'
                     '      "atom_selection": null,\n'
                     '      "xyz": [\n'
                     '        1.695,\n'
                     '        5.006,\n'
                     '        -0.127\n'
                     '      ],\n'
                     '      "outlier": true,\n'
                     '      "score": null,\n'
                     '      "overlap": -0.707,\n'
                     '      "probe_type": "bo",\n'
                     '      "max_b_factor": 20.0,\n'
                     '      "chain_id": "A",\n'
                     '      "resseq": 1,\n'
                     '      "icode": "",\n'
                     '      "resname": "ALA",\n'
                     '      "altloc": "",\n'
                     '      "segid": null,\n'
                     '      "name": " CB ",\n'
                     '      "element": null,\n'
                     '      "symop": null,\n'
                     '      "occupancy": null,\n'
                     '      "b_iso": null,\n'
                     '      "model_id": "",\n'
                     '      "target_chain_id": "B",\n'
                     '      "target_resseq": 1,\n'
                     '      "target_icode": "",\n'
                     '      "target_resname": "ALA",\n'
                     '      "target_altloc": "",\n'
                     '      "target_segid": null,\n'
                     '      "target_name": " CB ",\n'
                     '      "target_element": null,\n'
                     '      "target_symop": null,\n'
                     '      "target_occupancy": null,\n'
                     '      "target_b_iso": null,\n'
                     '      "target_model_id": ""\n'
                     '    }\n'
                     '  ],\n'
                     '  "hierarchical_results": {\n'
                     '    "": {\n'
                     '      "A": {\n'
                     '        "   1 ": {\n'
                     '          "": [\n'
                     '            {\n'
                     '              "atom_selection": null,\n'
                     '              "xyz": [\n'
                     '                1.695,\n'
                     '                5.006,\n'
                     '                -0.127\n'
                     '              ],\n'
                     '              "outlier": true,\n'
                     '              "score": null,\n'
                     '              "overlap": -0.707,\n'
                     '              "probe_type": "bo",\n'
                     '              "max_b_factor": 20.0,\n'
                     '              "chain_id": "A",\n'
                     '              "resseq": 1,\n'
                     '              "icode": "",\n'
                     '              "resname": "ALA",\n'
                     '              "altloc": "",\n'
                     '              "segid": null,\n'
                     '              "name": " CB ",\n'
                     '              "element": null,\n'
                     '              "symop": null,\n'
                     '              "occupancy": null,\n'
                     '              "b_iso": null,\n'
                     '              "model_id": "",\n'
                     '              "target_chain_id": "B",\n'
                     '              "target_resseq": 1,\n'
                     '              "target_icode": "",\n'
                     '              "target_resname": "ALA",\n'
                     '              "target_altloc": "",\n'
                     '              "target_segid": null,\n'
                     '              "target_name": " CB ",\n'
                     '              "target_element": null,\n'
                     '              "target_symop": null,\n'
                     '              "target_occupancy": null,\n'
                     '              "target_b_iso": null,\n'
                     '              "target_model_id": ""\n'
                     '            }\n'
                     '          ]\n'
                     '        }\n'
                     '      }\n'
                     '    }\n'
                     '  },\n'
                     '  "summary_results": {\n'
                     '    "": {\n'
                     '      "clashscore": 500.0,\n'
                     '      "num_clashes": 1\n'
                     '    }\n'
                     '  }\n'
                     '}',
             'list_dict': {'': [(' A   1  ALA  CB   B   1  ALA  CB ',
                                 -0.707,
                                 20.0,
                                 (1.695, 5.006, -0.127),
                                 'bo',
                                 True)]},
             'n_outliers': 1,
             'results': [(' A   1  ALA  CB   B   1  ALA  CB ', -0.707)],
             'show': ' A   1  ALA  CB       B   1  ALA  CB         0.707\n'
                     'clashscore = 500.00\n'
                     'clashscore (B factor cutoff = 40) = 500.000000\n',
             'text': 'Bad Clashes >= 0.4 Angstrom:\n'
                     ' A   1  ALA  CB   B   1  ALA  CB  :0.707\n'
                     'clashscore = 500.00\n'
                     'clashscore (B factor cutoff = 40) = 500.000000\n'},
 'pair_ensemble': {'clash_dict': {'   1': 500.0, '   2': 0.0},
                   'clash_dict_b_cutoff': {'   1': 500.0, '   2': 0.0},
                   'clashscore': 500.0,
                   'clashscore_b_cutoff': 500.0,
                   'coot': [(' A   1  ALA  CB ',
                             ' B   1  ALA  CB ',
                             -0.707,
                             (1.695, 5.006, -0.127))],
                   'json': '{\n'
                           '  "validation_type": "clashscore",\n'
                           '  "flat_results": [\n'
                           '    {\n'
                           '      "atom_selection": null,\n'
                           '      "xyz": [\n'
                           '        1.695,\n'
                           '        5.006,\n'
                           '        -0.127\n'
                           '      ],\n'
                           '      "outlier": true,\n'
                           '      "score": null,\n'
                           '      "overlap": -0.707,\n'
                           '      "probe_type": "bo",\n'
                           '      "max_b_factor": 20.0,\n'
                           '      "chain_id": "A",\n'
                           '      "resseq": 1,\n'
                           '      "icode": "",\n'
                           '      "resname": "ALA",\n'
                           '      "altloc": "",\n'
                           '      "segid": null,\n'
                           '      "name": " CB ",\n'
                           '      "element": null,\n'
                           '      "symop": null,\n'
                           '      "occupancy": null,\n'
                           '      "b_iso": null,\n'
                           '      "model_id": "   1",\n'
                           '      "target_chain_id": "B",\n'
                           '      "target_resseq": 1,\n'
                           '      "target_icode": "",\n'
                           '      "target_resname": "ALA",\n'
                           '      "target_altloc": "",\n'
                           '      "target_segid": null,\n'
                           '      "target_name": " CB ",\n'
                           '      "target_element": null,\n'
                           '      "target_symop": null,\n'
                           '      "target_occupancy": null,\n'
                           '      "target_b_iso": null,\n'
                           '      "target_model_id": "   1"\n'
                           '    }\n'
                           '  ],\n'
                           '  "hierarchical_results": {\n'
                           '    "   1": {\n'
                           '      "A": {\n'
                           '        "   1 ": {\n'
                           '          "": [\n'
                           '            {\n'
                           '              "atom_selection": null,\n'
                           '              "xyz": [\n'
                           '                1.695,\n'
                           '                5.006,\n'
                           '                -0.127\n'
                           '              ],\n'
                           '              "outlier": true,\n'
                           '              "score": null,\n'
                           '              "overlap": -0.707,\n'
                           '              "probe_type": "bo",\n'
                           '              "max_b_factor": 20.0,\n'
                           '              "chain_id": "A",\n'
                           '              "resseq": 1,\n'
                           '              "icode": "",\n'
                           '              "resname": "ALA",\n'
                           '              "altloc": "",\n'
                           '              "segid": null,\n'
                           '              "name": " CB ",\n'
                           '              "element": null,\n'
                           '              "symop": null,\n'
                           '              "occupancy": null,\n'
                           '              "b_iso": null,\n'
                           '              "model_id": "   1",\n'
                           '              "target_chain_id": "B",\n'
                           '              "target_resseq": 1,\n'
                           '              "target_icode": "",\n'
                           '              "target_resname": "ALA",\n'
                           '              "target_altloc": "",\n'
                           '              "target_segid": null,\n'
                           '              "target_name": " CB ",\n'
                           '              "target_element": null,\n'
                           '              "target_symop": null,\n'
                           '              "target_occupancy": null,\n'
                           '              "target_b_iso": null,\n'
                           '              "target_model_id": "   1"\n'
                           '            }\n'
                           '          ]\n'
                           '        }\n'
                           '      }\n'
                           '    }\n'
                           '  },\n'
                           '  "summary_results": {\n'
                           '    "   1": {\n'
                           '      "clashscore": 500.0,\n'
                           '      "num_clashes": 1\n'
                           '    },\n'
                           '    "   2": {\n'
                           '      "clashscore": 0.0,\n'
                           '      "num_clashes": 0\n'
                           '    }\n'
                           '  }\n'
                           '}',
                   'list_dict': {'   1': [(' A   1  ALA  CB   B   1  ALA  '
                                           'CB ',
                                           -0.707,
                                           20.0,
                                           (1.695, 5.006, -0.127),
                                           'bo',
                                           True)],
                                 '   2': []},
                   'n_outliers': 1,
                   'results': [(' A   1  ALA  CB   B   1  ALA  CB ', -0.707)],
                   'show': ' A   1  ALA  CB       B   1  ALA  CB         '
                           '0.707\n'
                           'MODEL    1 clashscore = 500.00\n'
                           'MODEL   1 clashscore (B factor cutoff = 40) = '
                           '500.000000\n'
                           'MODEL    2 clashscore = 0.00\n'
                           'MODEL   2 clashscore (B factor cutoff = 40) = '
                           '0.000000\n',
                   'text': 'Bad Clashes >= 0.4 Angstrom MODEL   1\n'
                           ' A   1  ALA  CB   B   1  ALA  CB  :0.707\n'
                           'Bad Clashes >= 0.4 Angstrom MODEL   2\n'
                           'MODEL    1 clashscore = 500.00\n'
                           'MODEL   1 clashscore (B factor cutoff = 40) = '
                           '500.000000\n'
                           'MODEL    2 clashscore = 0.00\n'
                           'MODEL   2 clashscore (B factor cutoff = 40) = '
                           '0.000000\n'}}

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

def test_off_is_unchanged():
  """Without the option, and with it False: the text, the JSON and the
  attributes of the tree before the option. An ensemble takes its path: the
  restraints of the first MODEL serve the second."""
  for options in ({}, dict(count_symmetry_clashes=False)):
    for name, text, kw in off_cases():
      kw = dict(kw)
      kw.update(options)
      got = snapshot(score(text, **kw))
      expected = OFF_EXPECTED[name]
      assert sorted(got) == sorted(expected)
      for key in expected:
        assert got[key] == expected[key], (name, key, got[key], expected[key])
  # the managers probe2 gets for the two MODELs
  real = cs2.probe_clashscore_manager.run_probe_clashscore
  seen = []
  def spy(self, data_manager, model, processed=False, **kw):
    seen.append((model, processed, model.get_restraints_manager(), kw))
    return real(self, data_manager, model, processed=processed, **kw)
  cs2.probe_clashscore_manager.run_probe_clashscore = spy
  try:
    r = score(cys_ensemble((1.00, 0.00)))       # no water: one manager
    assert len(seen) == 2 and seen[0][0] is seen[1][0], seen
    assert seen[0][1] and seen[1][1]
    assert seen[0][3] == {} and seen[1][3] == {}, seen
    del seen[:]
    r = score(ensemble(P1_CELL.strip(), [pair(2.68), pair(7.8)]))
    assert len(seen) == 2 and seen[0][0] is not seen[1][0]
    assert seen[0][1] and seen[1][1]
    assert seen[0][3] == {} and seen[1][3] == {}, seen
  finally:
    cs2.probe_clashscore_manager.run_probe_clashscore = real
  assert r.count_symmetry_clashes is False
  assert r.symmetry_list_dict == {} and r.clash_dict_inside_model == {}
  assert r.clash_dict_b_cutoff_inside_model == {}
  print("test_off_is_unchanged OK")

def test_clash_with_a_mate():
  """f2_str: Asp OD2 is 2.14 A from Ser OG of the mate. One clash with a
  mate, listed from Ser OG, with the operator of Asp OD2; the clash point
  lies between Ser OG and that image of Asp OD2."""
  r = score(f2_str, count_symmetry_clashes=True)
  assert r.count_symmetry_clashes is True
  assert r.list_dict[''] == [] and r.results == [] and r.n_outliers == 0
  found = r.symmetry_list_dict['']
  assert len(found) == 1, [c.format_old() for c in found]
  c = found[0]
  assert isinstance(c, cs2.symmetry_clash)
  assert labels(c) == ("A SER 1 OG", "B ASP 1 OD2"), labels(c)
  assert c.target_symmetry_operator == MATE, c.target_symmetry_operator
  assert approx_equal(c.overlap, -0.618, eps=0.01)
  assert c.outlier and c.is_outlier()
  assert approx_equal(c.max_b_factor, 20.0)
  assert approx_equal(r.clashscore, 1000. / 29, eps=1.e-6)
  assert approx_equal(r.get_clashscore(), 34.48, eps=0.005)
  assert approx_equal(r.clash_dict[''], 1000. / 29, eps=1.e-6)
  assert r.clash_dict_inside_model[''] == 0
  og = site(f2_str, "A", "OG")
  od2 = moved_by(f2_str, site(f2_str, "B", "OD2"), MATE)
  assert approx_equal(distance(og, od2), 2.14, eps=0.01)
  assert distance(c.xyz, og) < 2.0, distance(c.xyz, og)
  assert distance(c.xyz, od2) < 2.0, distance(c.xyz, od2)
  assert c.format_old() == "%s - %s (%s) :%.3f" % (c.atoms_info[0].id_str(),
    c.atoms_info[1].id_str(), MATE, 0.618), c.format_old()
  # the text
  assert text_of(r) == """\
Bad Clashes >= 0.4 Angstrom:
Bad Clashes >= 0.4 Angstrom with symmetry mates:
 A   1  SER  OG  -  B   1  ASP  OD2 (-x+1,y,-z+1) :0.618
clashscore = 34.48
clashscore inside the model = 0.00
""", text_of(r)
  assert show_of(r) == """\
Bad Clashes >= 0.4 Angstrom with symmetry mates:
 A   1  SER  OG  -  B   1  ASP  OD2 (-x+1,y,-z+1) :0.618
clashscore = 34.48
clashscore inside the model = 0.00
""", show_of(r)
  # the JSON
  data = json.loads(r.as_JSON())
  assert data["flat_results"] == [] and data["hierarchical_results"] == {}
  assert len(data["symmetry_results"]) == 1
  entry = data["symmetry_results"][0]
  assert entry["target_symmetry_operator"] == MATE
  assert (entry["chain_id"].strip(), entry["name"].strip()) == ("A", "OG")
  assert (entry["target_chain_id"].strip(), entry["target_name"].strip()) \
    == ("B", "OD2")
  assert approx_equal(entry["overlap"], c.overlap)
  assert approx_equal(entry["xyz"], c.xyz)
  flat_keys = set(json.loads(score(pair(2.68)).as_JSON())["flat_results"][0])
  assert set(entry) == flat_keys | set(["target_symmetry_operator"]), \
    sorted(set(entry) ^ flat_keys)
  summary = data["summary_results"][""]
  assert summary["num_clashes"] == 0 and summary["num_symmetry_clashes"] == 1
  assert approx_equal(summary["clashscore"], 1000. / 29, eps=1.e-6)
  assert summary["clashscore_inside_model"] == 0
  # as_coot_data() has the clashes inside the model only
  assert r.as_coot_data() == []
  print("test_clash_with_a_mate OK")

def test_b_factor_cutoff():
  """A cutoff that takes every atom gives the score with mates."""
  r = score(f2_str, count_symmetry_clashes=True, b_factor_cutoff=1000)
  assert approx_equal(r.clashscore_b_cutoff, 1000. / 29, eps=1.e-6)
  assert approx_equal(r.clash_dict_b_cutoff[''], 1000. / 29, eps=1.e-6)
  assert r.clash_dict_b_cutoff_inside_model[''] == 0
  assert text_of(r).endswith("""\
clashscore = 34.48
clashscore inside the model = 0.00
clashscore (B factor cutoff = 1000) = 34.482759
clashscore inside the model (B factor cutoff = 1000) = 0.000000
"""), text_of(r)
  # a cutoff below the B of the two atoms (20) takes the clash out
  r = score(f2_str, count_symmetry_clashes=True, b_factor_cutoff=10)
  assert len(r.symmetry_list_dict['']) == 1
  assert r.clashscore_b_cutoff == 0
  print("test_b_factor_cutoff OK")

def test_two_images_of_one_pair():
  """P 1, a = 5.2 A: B has two images next to A, at +2.6 and -2.6 A. Two
  clashes, each once though probe2 has each from both sides."""
  r = score(pair(7.8), count_symmetry_clashes=True)
  found = r.symmetry_list_dict['']
  assert len(found) == 2, [c.format_old() for c in found]
  assert sorted(c.target_symmetry_operator for c in found) == \
    ["x-1,y,z", "x-2,y,z"], [c.format_old() for c in found]
  for c in found:
    assert labels(c) == ("A ALA 1 CB", "B ALA 1 CB")
    assert approx_equal(c.overlap, -0.79, eps=0.01)
    image = moved_by(pair(7.8), (7.8, 5, 0), c.target_symmetry_operator)
    assert approx_equal(abs(image[0]), 2.6, eps=1.e-3)
    # the point is on the side of that image
    assert distance(c.xyz, (0, 5, 0)) < 2.0 and distance(c.xyz, image) < 2.0, \
      (c.xyz, image)
  assert r.list_dict[''] == []
  assert approx_equal(r.clashscore, 1000.)
  assert r.clash_dict_inside_model[''] == 0
  print("test_two_images_of_one_pair OK")

def test_inside_and_across():
  """B at x = 2.68: 2.68 A from A inside the model and 2.52 A from the image
  of A. Two clashes; the score without mates is that of the option off."""
  off = score(pair(2.68))
  assert approx_equal(off.clashscore, 500.)
  r = score(pair(2.68), count_symmetry_clashes=True)
  assert len(r.list_dict['']) == 1 and r.n_outliers == 1
  assert labels(r.list_dict[''][0]) == ("A ALA 1 CB", "B ALA 1 CB")
  assert approx_equal(r.list_dict[''][0].overlap, -0.707, eps=0.01)
  assert not isinstance(r.list_dict[''][0], cs2.symmetry_clash)
  found = r.symmetry_list_dict['']
  assert len(found) == 1, [c.format_old() for c in found]
  assert found[0].target_symmetry_operator == "x-1,y,z"
  assert approx_equal(found[0].overlap, -0.866, eps=0.01)
  assert approx_equal(r.clash_dict_inside_model[''], 500.)
  assert approx_equal(r.clashscore, 1000.)
  assert [(c.id_str(), c.overlap) for c in r.list_dict['']] == \
    [(c.id_str(), c.overlap) for c in off.list_dict['']]
  data = json.loads(r.as_JSON())
  assert len(data["flat_results"]) == 1
  assert len(data["symmetry_results"]) == 1
  assert data["summary_results"][""]["num_clashes"] == 1
  assert data["summary_results"][""]["num_symmetry_clashes"] == 1
  assert approx_equal(data["summary_results"][""]["clashscore_inside_model"],
                      500.)
  print("test_inside_and_across OK")

CELL_20 = "CRYST1   20.000   30.000   30.000  90.00  90.00  90.00 P 1\n"

def three_cb(x):
  """Ala A CB and Ala B CB 2.90 A apart, and Ala C CB at x."""
  return with_atoms(pair(2.90, cell=CELL_20),
    atom_line(6, " CB", "ALA", "C", (x, 5, 0), "C"))

def test_mate_between_two_atoms():
  """The score inside the model is that of the clashes between atoms of the
  model as they are seen in the crystal. The mate of C lies between A and B
  and takes the dots of their clash, as an atom of the model there does:
  with C in the next cell or written in the cell the score is the same."""
  def inside(r):
    return [(labels(c), round(abs(c.overlap), 3)) for c in r.list_dict['']]
  a_c = (("A ALA 1 CB", "C ALA 1 CB"), 1.450)
  b_c = (("B ALA 1 CB", "C ALA 1 CB"), 1.397)
  # C in the next cell
  off = score(three_cb(21.48))
  assert inside(off) == [(("A ALA 1 CB", "B ALA 1 CB"), 0.489)], inside(off)
  assert approx_equal(off.clashscore, 1000. / 3)
  r = score(three_cb(21.48), count_symmetry_clashes=True)
  assert inside(r) == [], inside(r)
  assert r.clash_dict_inside_model[''] == 0
  assert [(labels(c), round(abs(c.overlap), 3), c.target_symmetry_operator)
          for c in r.symmetry_list_dict['']] == \
    [a_c + ("x-1,y,z",), b_c + ("x-1,y,z",)], \
    [c.format_old() for c in r.symmetry_list_dict['']]
  assert approx_equal(r.clashscore, 2000. / 3)
  assert text_of(r).endswith(
    "clashscore = 666.67\nclashscore inside the model = 0.00\n"), text_of(r)
  # C written in the cell
  for options in ({}, dict(count_symmetry_clashes=True)):
    r = score(three_cb(1.48), **options)
    assert inside(r) == [a_c, b_c], inside(r)
    assert approx_equal(r.clashscore, 2000. / 3)
    if options:
      assert r.symmetry_list_dict[''] == []
      assert approx_equal(r.clash_dict_inside_model[''], 2000. / 3)
  print("test_mate_between_two_atoms OK")

def test_atom_next_to_its_own_copy():
  """A Cl 1.0 A from the twofold, 2.0 A from its own mate: one clash, the
  same label twice."""
  text = with_atoms(f1_str,
    atom_line(31, "CL", " CL", "C", (15, 20, 16), "CL", "HETATM"))
  r = score(text, count_symmetry_clashes=True)
  found = r.symmetry_list_dict['']
  assert len(found) == 1, [c.format_old() for c in found]
  assert labels(found[0]) == ("C CL 1 CL", "C CL 1 CL")
  assert found[0].target_symmetry_operator == MATE
  assert approx_equal(found[0].overlap, -1.331, eps=0.01)
  for xyz in ((15, 20, 16), moved_by(text, (15, 20, 16), MATE)):
    assert distance(found[0].xyz, xyz) < 2.0, (found[0].xyz, xyz)
  assert approx_equal(r.clashscore, 1000. / 30, eps=1.e-6)
  print("test_atom_next_to_its_own_copy OK")

def test_special_position():
  """A C on the twofold (M) and a C 2.6 A from it (B): B with M inside the
  model and M with the mate of B are one contact. One clash, inside the
  model. (probe2 gives no clash for a Cl 2.6 A from a C.)"""
  text = with_atoms(f1_str,
    atom_line(31, " CB", "ALA", "C", (15, 10, 15), "C", occ=0.5),
    atom_line(32, " CB", "ALA", "D", (17.6, 10, 15), "C"))
  off = score(text)
  assert len(off.list_dict['']) == 1, [c.format_old() for c in off.results]
  r = score(text, count_symmetry_clashes=True)
  assert len(r.list_dict['']) == 1
  assert sorted(labels(r.list_dict[''][0])) == ["C ALA 1 CB", "D ALA 1 CB"]
  assert r.list_dict[''][0].overlap == off.list_dict[''][0].overlap
  assert r.symmetry_list_dict[''] == [], \
    [c.format_old() for c in r.symmetry_list_dict['']]
  assert approx_equal(r.clashscore, off.clashscore)
  assert approx_equal(r.clash_dict_inside_model[''], off.clashscore)
  print("test_special_position OK")

def test_hydrogen_bond_to_a_mate():
  """f1_str: Ser HG donates to Asp OD2 of the mate. No clash."""
  r = score(f1_str, count_symmetry_clashes=True)
  assert r.symmetry_list_dict[''] == [], \
    [c.format_old() for c in r.symmetry_list_dict['']]
  assert r.clashscore == 0 and r.clash_dict_inside_model[''] == 0
  print("test_hydrogen_bond_to_a_mate OK")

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
    return [(c.target_symmetry_operator, c.overlap)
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
    assert r.symmetry_list_dict[''] == [], \
      [c.format_old() for c in r.symmetry_list_dict['']]
    assert r.clashscore == 0, r.clashscore
  print("test_bonds_across_symmetry OK")

def test_ensemble():
  """Every MODEL is processed at its own coordinates: the bond across
  symmetry of one MODEL is not that of the other (SG - SG of the mate is
  4.04 then 2.04 A; 2.04 then 3.14 A)."""
  r = score(cys_ensemble((1.00, 0.00)), count_symmetry_clashes=True)
  ids = sorted(r.symmetry_list_dict)
  assert len(ids) == 2 and ids == sorted(r.list_dict), ids
  for k in ids:
    assert r.list_dict[k] == [] and r.symmetry_list_dict[k] == [], \
      (k, [c.format_old() for c in r.symmetry_list_dict[k]])
    assert r.clash_dict[k] == 0 and r.clash_dict_inside_model[k] == 0
  r = score(cys_ensemble((0.00, 0.55)), count_symmetry_clashes=True)
  assert r.symmetry_list_dict[ids[0]] == []
  found = r.symmetry_list_dict[ids[1]]
  assert len(found) == 1, [c.format_old() for c in found]
  assert labels(found[0]) == ("A CYS 1 SG", "A CYS 1 SG")
  assert found[0].target_symmetry_operator == "-x,y,-z"
  assert approx_equal(found[0].overlap, -0.450, eps=0.005)
  assert r.clash_dict[ids[0]] == 0
  assert approx_equal(r.clash_dict[ids[1]], 125.)
  assert r.clash_dict_inside_model[ids[1]] == 0
  text = text_of(r)
  assert "Bad Clashes >= 0.4 Angstrom with symmetry mates MODEL%s\n" % ids[1] \
    in text, text
  assert "MODEL %s clashscore = 125.00\n" % ids[1] in text, text
  assert "MODEL %s clashscore inside the model = 0.00\n" % ids[1] \
    in text, text
  data = json.loads(r.as_JSON())
  assert [e["model_id"] for e in data["symmetry_results"]] == [ids[1]]
  assert data["summary_results"][ids[0]]["num_symmetry_clashes"] == 0
  assert data["summary_results"][ids[1]]["num_symmetry_clashes"] == 1
  # the managers probe2 gets: one per MODEL, each with restraints of its own
  real = cs2.probe_clashscore_manager.run_probe_clashscore
  seen = []
  def spy(self, data_manager, model, processed=False, **kw):
    seen.append((model, processed, model.get_restraints_manager()))
    return real(self, data_manager, model, processed=processed, **kw)
  cs2.probe_clashscore_manager.run_probe_clashscore = spy
  try:
    score(cys_ensemble((0.00, 0.55)), count_symmetry_clashes=True)
  finally:
    cs2.probe_clashscore_manager.run_probe_clashscore = real
  assert len(seen) == 2 and seen[0][1] and seen[1][1]
  assert seen[0][0] is not seen[1][0]
  assert seen[0][2].geometry is not seen[1][2].geometry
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
      assert r.symmetry_list_dict[''] == [], \
        [c.format_old() for c in r.symmetry_list_dict['']]
      assert r.list_dict[''] == []
  finally:
    cs2.check_and_add_hydrogen = real
  assert placed == [False, True, False], placed
  print("test_no_element_columns OK")

def test_model_that_cannot_be_processed():
  """A MODEL that clashscore2 cannot process in its cell is scored by
  probe2 with the H it has at that point, without contacts to symmetry
  mates, and gets one line. The case: a Zn of a mate with a blank element,
  which a copy made before the processing would keep. Here the H are those
  of the input: the scores of the option off."""
  zn = atom_line(40, "ZN", " ZN", "Z", (23.854, 21.336, 14.940), "ZN",
                 "HETATM")
  f1_zn = blank_elements(with_atoms(f1_str, zn), ("HETATM",))
  # in the second MODEL the Zn is away from everything
  f2_zn = blank_elements(with_atoms(f2_str, atom_line(40, "ZN", " ZN", "Z",
    (15, 10, 12), "ZN", "HETATM")), ("HETATM",))
  original = mmtbx.model.manager.process
  def score_failing_first(text, **kw):
    calls = []
    def fail_first(manager, *args, **kwargs):
      calls.append(1)
      if len(calls) == 1:
        raise RuntimeError("first processing made to fail")
      return original(manager, *args, **kwargs)
    mmtbx.model.manager.process = fail_first
    try:
      return score(text, **kw)
    finally:
      mmtbx.model.manager.process = original
  off = score(f1_zn)
  r = score_failing_first(f1_zn, count_symmetry_clashes=True)
  assert r.list_dict[''] == []
  assert r.symmetry_list_dict == {} and r.clash_dict_inside_model == {}
  assert r.symmetry_not_counted == ['']
  assert r.clashscore == 0 and r.clash_dict == off.clash_dict
  line = ("The model could not be processed in its cell: clashes with "
          "symmetry mates are not counted.\n")
  assert text_of(r) == text_of(off) + line, text_of(r)
  assert show_of(r) == show_of(off) + line, show_of(r)
  assert r.as_JSON() == off.as_JSON()
  # processed, the same model has its mates counted
  r = score(f1_zn, count_symmetry_clashes=True)
  assert r.symmetry_list_dict == {'': []} and r.symmetry_not_counted == []
  # two MODELs, the first fails: the second has its mates counted
  r = score_failing_first(ensemble(f1_str.splitlines()[0], [f1_zn, f2_zn]),
                          count_symmetry_clashes=True)
  ids = sorted(r.list_dict)
  assert len(ids) == 2 and r.symmetry_not_counted == [ids[0]]
  assert sorted(r.symmetry_list_dict) == [ids[1]]
  assert r.list_dict[ids[0]] == [] and r.clash_dict[ids[0]] == 0
  found = r.symmetry_list_dict[ids[1]]
  assert len(found) == 1 and labels(found[0]) == ("A SER 1 OG", "B ASP 1 OD2"), \
    [c.format_old() for c in found]
  assert approx_equal(r.clash_dict[ids[1]], 1000. / 30)
  assert text_of(r) == """\
Bad Clashes >= 0.4 Angstrom MODEL%(m1)s
Bad Clashes >= 0.4 Angstrom MODEL%(m2)s
Bad Clashes >= 0.4 Angstrom with symmetry mates MODEL%(m2)s
 A   1  SER  OG  -  B   1  ASP  OD2 (-x+1,y,-z+1) :0.618
MODEL %(m1)s clashscore = 0.00
MODEL %(m1)s could not be processed in its cell: clashes with symmetry mates \
are not counted.
MODEL %(m2)s clashscore = 33.33
MODEL %(m2)s clashscore inside the model = 0.00
""" % dict(m1=ids[0], m2=ids[1]), text_of(r)
  data = json.loads(r.as_JSON())
  assert [e["model_id"] for e in data["symmetry_results"]] == [ids[1]]
  assert sorted(data["summary_results"][ids[0]]) == ["clashscore",
                                                     "num_clashes"]
  assert data["summary_results"][ids[1]]["num_symmetry_clashes"] == 1
  print("test_model_that_cannot_be_processed OK")

def score_not_processed(text, **kw):
  """The option on, and the processing of the first MODEL in
  clashscore2.__init__ made to raise once. The placement of H before it and
  the processing by probe2 after it run as they are."""
  original = mmtbx.model.manager.process
  failed = []
  def fail_once(manager, *args, **kwargs):
    caller = sys._getframe(1).f_code
    if not failed and caller is cs2.clashscore2.__init__.__code__:
      failed.append(manager.get_hierarchy().only_model().id)
      raise RuntimeError("processing made to fail")
    return original(manager, *args, **kwargs)
  mmtbx.model.manager.process = fail_once
  try:
    r = score(text, count_symmetry_clashes=True, **kw)
  finally:
    mmtbx.model.manager.process = original
  assert failed and r.symmetry_not_counted == failed, (failed,
    r.symmetry_not_counted)
  return r

def test_unprocessed_model_keeps_its_placed_h():
  """A MODEL that cannot be processed in its cell is scored by probe2 with
  the H it has at that point, without contacts to symmetry mates. The case:
  a His whose two sulfates are one cell away, so only with the mates in
  view does it get HD1 and HE2. Two Xe 3.45 A apart are the one clash. For
  this single model the score equals the one of include_symmetric_copies
  alone (not so in every ensemble: the restraints can differ)."""
  from mmtbx.regression import tst_reduce_switch
  lines = []
  for row in tst_reduce_switch._his_fragment_str().splitlines():
    if row.startswith("CRYST1"):
      lines.append(row)
    elif row.startswith(("ATOM", "HETATM")) and row[21] == "C":
      if row.startswith("HETATM"):
        row = row[:30] + "%8.3f" % (float(row[30:38]) + 100.0) + row[38:]
      lines.append(row)
  text = ("\n".join(lines) + "\n"
    + atom_line(802, "XE", " XE", "Q", (20, 5, 4), "XE", "HETATM") + "TER\n"
    + atom_line(803, "XE", " XE", "R", (23.45, 5, 4), "XE", "HETATM")
    + "END\n")
  def ring_h(r):
    return sorted(a.name.strip()
      for a in r.hydrogenated_model.get_hierarchy().atoms()
      if a.name.strip() in ("HD1", "HE2"))
  off = score(text, keep_hydrogens=False)
  placed = score(text, keep_hydrogens=False, include_symmetric_copies=True)
  r = score_not_processed(text, keep_hydrogens=False)
  assert ring_h(off) == ["HD1"] and approx_equal(off.clashscore, 1000. / 31)
  assert ring_h(placed) == ["HD1", "HE2"]
  assert approx_equal(placed.clashscore, 1000. / 32)
  assert ring_h(r) == ["HD1", "HE2"], ring_h(r)
  assert approx_equal(r.clashscore, 1000. / 32), r.clashscore
  assert r.symmetry_list_dict == {} and r.clash_dict_inside_model == {}
  assert [(c.id_str(), c.overlap) for c in r.list_dict['']] == \
    [(c.id_str(), c.overlap) for c in placed.list_dict['']]
  assert len(r.list_dict['']) == 1
  assert text_of(r) == text_of(placed) + (
    "The model could not be processed in its cell: clashes with symmetry "
    "mates are not counted.\n"), text_of(r)
  assert r.as_JSON() == placed.as_JSON()
  print("test_unprocessed_model_keeps_its_placed_h OK")

def test_json_dictionary_used_twice():
  """as_JSON() writes into the dictionary it is given. A result without
  mates takes the symmetry_results of an earlier result out of it."""
  counted = score(f2_str, count_symmetry_clashes=True)
  for other in (score_not_processed(f2_str), score(f2_str),
                score(pair(2.68))):
    caller = {"model_name": "F2"}
    first = json.loads(counted.as_JSON(caller))
    assert len(first["symmetry_results"]) == 1
    assert sorted(caller) == ["flat_results", "hierarchical_results",
      "model_name", "summary_results", "symmetry_results", "validation_type"]
    text = other.as_JSON(caller)
    assert "symmetry_results" not in json.loads(text), text
    assert text == other.as_JSON({"model_name": "F2"})
    # the caller's dictionary holds what it holds on master
    assert sorted(caller) == ["flat_results", "hierarchical_results",
      "model_name", "summary_results", "validation_type"], sorted(caller)
    assert caller["summary_results"] == json.loads(text)["summary_results"]
    assert caller["flat_results"] == json.loads(text)["flat_results"]
  # with mates after without: they are there
  caller = {"model_name": "F2"}
  score(f2_str).as_JSON(caller)
  assert len(json.loads(counted.as_JSON(caller))["symmetry_results"]) == 1
  # an empty dictionary is not written into, as on master
  caller = {}
  assert "symmetry_results" in json.loads(counted.as_JSON(caller))
  assert caller == {}
  print("test_json_dictionary_used_twice OK")

def test_show_one_numbered_model():
  """A file with one MODEL 1 has its results under '   1': show() gives the
  list of that MODEL and the summary. A fault of master, option off too."""
  def one(text):
    return ensemble(text.splitlines()[0], [text])
  # option off: the lines of the file without a MODEL record
  for text in (f2_str, pair(2.68)):
    plain = score(text)
    r = score(one(text))
    assert list(r.list_dict) == ['   1'] and list(plain.list_dict) == ['']
    assert show_of(r) == show_of(plain), show_of(r)
  assert show_of(score(one(pair(2.68)))) == (
    " A   1  ALA  CB       B   1  ALA  CB         0.707\n"
    "clashscore = 500.00\n"), show_of(score(one(pair(2.68))))
  assert show_of(score(one(f2_str))) == "clashscore = 0.00\n"
  # option on
  r = score(one(pair(2.68)), count_symmetry_clashes=True)
  assert show_of(r) == """\
 A   1  ALA  CB       B   1  ALA  CB         0.707
Bad Clashes >= 0.4 Angstrom with symmetry mates MODEL   1
 A   1  ALA  CB  -  B   1  ALA  CB  (x-1,y,z) :0.866
clashscore = 1000.00
clashscore inside the model = 500.00
""", show_of(r)
  r = score(one(f2_str), count_symmetry_clashes=True)
  assert show_of(r) == """\
Bad Clashes >= 0.4 Angstrom with symmetry mates MODEL   1
 A   1  SER  OG  -  B   1  ASP  OD2 (-x+1,y,-z+1) :0.618
clashscore = 34.48
clashscore inside the model = 0.00
""", show_of(r)
  # the MODEL that cannot be processed
  r = score_not_processed(one(f2_str))
  assert r.symmetry_not_counted == ['   1']
  assert show_of(r) == ("clashscore = 0.00\n"
    "The model could not be processed in its cell: clashes with symmetry "
    "mates are not counted.\n"), show_of(r)
  # without a MODEL record: as it was
  r = score(f2_str, count_symmetry_clashes=True)
  assert show_of(r) == """\
Bad Clashes >= 0.4 Angstrom with symmetry mates:
 A   1  SER  OG  -  B   1  ASP  OD2 (-x+1,y,-z+1) :0.618
clashscore = 34.48
clashscore inside the model = 0.00
""", show_of(r)
  print("test_show_one_numbered_model OK")

NEW_ATTRIBUTES = dict(count_symmetry_clashes=False, symmetry_list_dict={},
  clash_dict_inside_model={}, clash_dict_b_cutoff_inside_model={},
  symmetry_not_counted=[])

def test_pickle():
  """A result pickled before the option has none of its attributes: loaded,
  it has their values of the option off and reports as it did. A result
  with clashes with mates comes back with them."""
  r = score(f2_str, b_factor_cutoff=40)
  before = snapshot(r)
  assert before == OFF_EXPECTED["f2_b"]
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
  found = back.symmetry_list_dict['']
  assert len(found) == 1 and isinstance(found[0], cs2.symmetry_clash)
  assert found[0].target_symmetry_operator == MATE
  assert back.clash_dict_inside_model == {'': 0.0}
  assert back.clash_dict_b_cutoff_inside_model == {'': 0.0}
  assert text_of(back) == text_of(r) and show_of(back) == show_of(r)
  assert back.as_JSON() == r.as_JSON()
  print("test_pickle OK")

def test_no_cell():
  """No cell, or the CRYST1 1 1 1 placeholder: no mates. The scores of the
  option off, and one line that says so."""
  off = score(pair(2.68, cell=""), b_factor_cutoff=40)
  for cell in ("", PLACEHOLDER):
    r = score(pair(2.68, cell=cell), count_symmetry_clashes=True,
              b_factor_cutoff=40)
    assert r.count_symmetry_clashes is True
    assert r.symmetry_list_dict == {} and r.clash_dict_inside_model == {}
    assert r.clash_dict_b_cutoff_inside_model == {}
    assert r.symmetry_not_counted == []
    assert approx_equal(r.clashscore, 500.) and r.clashscore == off.clashscore
    assert r.clashscore_b_cutoff == off.clashscore_b_cutoff
    line = "No unit cell: clashes with symmetry mates are not counted.\n"
    assert text_of(r) == text_of(off) + line, text_of(r)
    assert show_of(r) == show_of(off) + line, show_of(r)
    assert r.as_JSON() == off.as_JSON()
  print("test_no_cell OK")

def assert_sorry(word, text, **kw):
  try:
    score(text, count_symmetry_clashes=True, **kw)
  except Sorry as e:
    assert word in str(e), str(e)
  else:
    raise AssertionError("no Sorry (%s)" % word)

def test_refusals():
  """Not counted yet: a model that carries a shift; the paths that do not
  go through the contact records."""
  assert_sorry("shift", f2_str, shift=(10., 20., 30.))
  assert_sorry("fast", f2_str, fast=True, condensed_probe=True)
  assert_sorry("condensed_probe", f2_str, condensed_probe=True)
  cs2.probe_clashscore_manager.use_contact_records = False
  try:
    assert_sorry("use_contact_records", f2_str)
  finally:
    cs2.probe_clashscore_manager.use_contact_records = True
  # without the option they run
  score(f2_str, shift=(10., 20., 30.))
  score(f2_str, fast=True, condensed_probe=True)
  score(f2_str, condensed_probe=True)
  # a shift of zero is no shift
  dm = DataManager(["model"])
  dm.process_model_str("model", f2_str)
  dm.get_model().set_unit_cell_crystal_symmetry_and_shift_cart()
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  r = cs2.clashscore2(params, data_manager=dm, out=null_out(),
    keep_hydrogens=True, count_symmetry_clashes=True)
  assert len(r.symmetry_list_dict['']) == 1
  print("test_refusals OK")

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
  assert r.symmetry_list_dict[''] == []
  print("test_placement OK")

def test_second_run_and_processed_model():
  """save_probe_output: the second run of probe2 gets no copies and the
  result is the same. keep_processed_model: the first MODEL as processed."""
  r = score(f2_str, count_symmetry_clashes=True, save_probe_output=True,
            keep_processed_model=True)
  assert len(r.symmetry_list_dict['']) == 1
  assert approx_equal(r.clashscore, 1000. / 29, eps=1.e-6)
  assert r.probe_clashscore_manager.probe_json is not None
  assert r.processed_model is not None
  assert r.processed_model is r.processed_master
  assert r.processed_model.get_restraints_manager() is not None
  assert r.processed_model.get_number_of_atoms() == 29
  print("test_second_run_and_processed_model OK")

def test_program():
  """The parameter of mmtbx.programs.clashscore2 reaches the class; the text
  has both scores and the list, the JSON has the key."""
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
  assert r.count_symmetry_clashes is False and r.symmetry_list_dict == {}
  assert "symmetry mates" not in log.getvalue()
  assert "symmetry_results" not in r.as_JSON()
  log = StringIO()
  r = run_program(program_class=clashscore2.Program, logger=log,
    args=args + ["count_symmetry_clashes=True"])
  assert r.count_symmetry_clashes is True
  assert len(r.symmetry_list_dict['']) == 1
  text = log.getvalue()
  assert """\
Bad Clashes >= 0.4 Angstrom:
Bad Clashes >= 0.4 Angstrom with symmetry mates:
 A   1  SER  OG  -  B   1  ASP  OD2 (-x+1,y,-z+1) :0.618
clashscore = 34.48
clashscore inside the model = 0.00
""" in text, text
  assert len(json.loads(r.as_JSON())["symmetry_results"]) == 1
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
  test_atom_next_to_its_own_copy()
  test_special_position()
  test_hydrogen_bond_to_a_mate()
  test_hydrogen_bond_per_image()
  test_bonds_across_symmetry()
  test_ensemble()
  test_no_element_columns()
  test_model_that_cannot_be_processed()
  test_unprocessed_model_keeps_its_placed_h()
  test_json_dictionary_used_twice()
  test_show_one_numbered_model()
  test_pickle()
  test_no_cell()
  test_refusals()
  test_placement()
  test_second_run_and_processed_model()
  test_program()
  print("OK")
