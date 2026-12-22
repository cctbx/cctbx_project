"""H placement by mmtbx.validation.clashscore2."""
from libtbx.utils import null_out
from iotbx.data_manager import DataManager
from mmtbx import hydrogens as reduce_switch
from mmtbx.regression.tst_reduce_switch import (
  model_from_str, pdb_str, _his_fragment_str, _ring_h_and_heavy_shift,
  _hg_to_asp)
from mmtbx.regression.tst_validation_input_atom_names import (
  input_names_str, input_names_h_parents)

def test_clashscore2_places_h_with_reduce2_defaults():
  """check_and_add_hydrogen places H with reduce2's own probe settings, not
  the probe2 scope the caller gives it, whose weights differ."""
  import inspect
  import iotbx.phil
  import mmtbx.hydrogens
  import mmtbx.probe.Helpers
  from mmtbx.validation import clashscore2
  scoring = iotbx.phil.parse(
    mmtbx.probe.Helpers.probe_phil_parameters).extract().probe
  scoring.bump_weight = 1.234
  real = mmtbx.hydrogens.place_and_optimize_hydrogens
  seen = []
  def spy(*args, **kwargs):
    call = inspect.signature(real).bind(*args, **kwargs)
    seen.append(call.arguments.get("probe_phil"))
    return real(*args, **kwargs)
  mmtbx.hydrogens.place_and_optimize_hydrogens = spy
  try:
    clashscore2.check_and_add_hydrogen(
      probe_parameters=scoring, data_manager_model=model_from_str(pdb_str),
      keep_hydrogens=False, log=null_out())
  finally:
    mmtbx.hydrogens.place_and_optimize_hydrogens = real
  assert len(seen) == 1, seen
  def fields(scope):
    return dict((k, v) for k, v in vars(scope).items() if not k.startswith("_"))
  used = seen[0]
  if used is None:
    used = reduce_switch.default_probe_phil()
  expected = fields(reduce_switch.default_probe_phil())
  assert fields(used) == expected, fields(used)
  print("test_clashscore2_places_h_with_reduce2_defaults OK")

def test_clashscore2_his_protonation_without_flips():
  """check_and_add_hydrogen passes optimize_his_protonation through: with
  do_flips=False it picks each His protonation and flips nothing. By its
  default both ring N keep an H."""
  from mmtbx.validation import clashscore2
  s = _his_fragment_str()
  for optimize, expected in ((False, dict((c, "HD1+HE2") for c in "ABCD")),
      (True, {"A": "HD1", "B": "HE2", "C": "HD1+HE2", "D": "HD1"})):
    model, _ = clashscore2.check_and_add_hydrogen(
      probe_parameters=reduce_switch.default_probe_phil(),
      data_manager_model=model_from_str(s), keep_hydrogens=False,
      do_flips=False, optimize_his_protonation=optimize, log=null_out())
    ring_h, shift = _ring_h_and_heavy_shift(model, model_from_str(s))
    assert ring_h == expected, (optimize, ring_h)
    assert shift < 1.e-3, shift
  print("test_clashscore2_his_protonation_without_flips OK")

def test_clashscore2_program_his_protonation():
  """phenix.clashscore2 chooses His protonation by default;
  optimize_his_protonation=False puts H on both ring N."""
  from iotbx.cli_parser import run_program
  from mmtbx.programs import clashscore2
  s = _his_fragment_str()
  with open("tst_cs2_program_his.pdb", "w") as f:
    f.write(s)
  for args, expected in (([], {"A": "HD1", "B": "HE2", "C": "HD1+HE2",
      "D": "HD1"}), (["optimize_his_protonation=False"],
      dict((c, "HD1+HE2") for c in "ABCD"))):
    result = run_program(program_class=clashscore2.Program, logger=null_out(),
      args=["tst_cs2_program_his.pdb", "verbose=False"] + args)
    ring_h, _ = _ring_h_and_heavy_shift(result.hydrogenated_model,
                                        model_from_str(s))
    assert ring_h == expected, (args, ring_h)
  print("test_clashscore2_program_his_protonation OK")

def test_clashscore2_places_h_as_reduce2_with_its_options():
  """With optimize_his_protonation, metal_bound_amines_as_nh2 and
  include_symmetric_copies, clashscore2 places the H that mmtbx.reduce2
  writes by default on protein fragments: His protonation without flips, a
  Ser HG turned to an Asp of a symmetry mate, and a metal-bound Lys NZ as
  NH2. By default the last two do not happen. The names are the input's,
  where the program exchanges those of a symmetric pair."""
  import os
  import iotbx.pdb
  from iotbx.cli_parser import run_program
  from mmtbx.programs import reduce2
  from mmtbx.validation import clashscore2
  from mmtbx.regression import tst_reduce2_symmetry_copies as tsc
  from mmtbx.regression.reduce2_metal_amine_utils import pdb_lys_cd
  def atoms(h):
    return dict(((a.parent().parent().parent().id,
                  a.parent().parent().resseq_as_int(), a.name.strip()), a.xyz)
                for a in h.atoms())
  def by_clashscore2(s, **options):
    dm = DataManager(["model"])
    dm.process_model_str("in.pdb", s)
    cs = clashscore2.clashscore2(
      probe_parameters=reduce_switch.default_probe_phil(), data_manager=dm,
      keep_hydrogens=False, out=null_out(), **options)
    return cs.hydrogenated_model
  options = dict(optimize_his_protonation=True, metal_bound_amines_as_nh2=True,
                 include_symmetric_copies=True)
  for name, s in (("his", _his_fragment_str()), ("ser_asp", tsc.ser_asp_str),
                  ("lys_cd", pdb_lys_cd)):
    fn = "tst_cs2_as_reduce2_%s.pdb" % name
    out = "tst_cs2_as_reduce2_%sH.pdb" % name
    with open(fn, "w") as f:
      f.write(s)
    if os.path.exists(out): os.remove(out)
    run_program(program_class=reduce2.Program, logger=null_out(),
      args=[fn, "output.filename=" + out, "overwrite=True"])
    program = atoms(iotbx.pdb.input(out).construct_hierarchy())
    library = atoms(by_clashscore2(s, **options).get_hierarchy())
    assert sorted(library) == sorted(program), (
      name, sorted(set(library) ^ set(program)))
    def same(a, b):
      return max(abs(x - y) for x, y in zip(a, b)) <= 0.01
    moved = [k for k in library if not same(library[k], program[k])]
    # the program renames the O of Asp B 1 to IUPAC, clashscore2 keeps the
    # input's names: each is at the site of the other
    renamed = [("B", 1, "OD1"), ("B", 1, "OD2")] if name == "ser_asp" else []
    assert sorted(moved) == renamed, (name, moved)
    for k, other in zip(renamed, reversed(renamed)):
      assert same(library[k], program[other]), (name, k)
  default = by_clashscore2(tsc.ser_asp_str)
  assert _hg_to_asp(default) > 2.5, _hg_to_asp(default)
  default = by_clashscore2(pdb_lys_cd)
  nz_h = [a for a in default.get_hierarchy().atoms()
          if a.name.strip().startswith("HZ")]
  assert len(nz_h) == 3, len(nz_h)
  print("test_clashscore2_places_h_as_reduce2_with_its_options OK")

def test_clashscore2_symmetry_for_copies():
  """With include_symmetric_copies, copies use the model's own symmetry, as
  mmtbx.reduce2 does, whether or not the caller has processed the model. A
  model without a cell gets none. A model shifted into a box is placed in its
  original frame and returned in the caller's."""
  import iotbx.pdb
  from cctbx import crystal
  from mmtbx.validation import clashscore2
  from mmtbx.regression import tst_reduce2_symmetry_copies as tsc
  cs = iotbx.pdb.input(source_info=None,
    lines=tsc.ser_asp_str).crystal_symmetry()
  no_cell = "".join(l + "\n" for l in tsc.ser_asp_str.splitlines()
                    if l.startswith("ATOM")) + "END\n"
  box = crystal.symmetry((50, 60, 70, 90, 90, 90), "P 1")
  def hg_to_asp(s, processed, model_cs=None, shift=None):
    dm = DataManager(["model"])
    dm.process_model_str("in.pdb", s)
    if model_cs is not None:
      dm.get_model().set_crystal_symmetry(model_cs)
    if processed:
      dm.get_model().process(make_restraints=True)
    if shift is not None:
      dm.get_model().shift_model_and_set_crystal_symmetry(
        shift_cart=shift, crystal_symmetry=box)
      xyz = dm.get_model().get_sites_cart().deep_copy()
    model = clashscore2.clashscore2(
      probe_parameters=reduce_switch.default_probe_phil(), data_manager=dm,
      keep_hydrogens=False, out=null_out(),
      include_symmetric_copies=True).hydrogenated_model
    if shift is not None:
      assert tuple(model.shift_cart()) == shift, model.shift_cart()
      assert model.crystal_symmetry().is_similar_symmetry(box)
      assert tuple(dm.get_model().shift_cart()) == shift
      assert dm.get_model().get_sites_cart().max_distance(xyz) < 1.e-6
    return _hg_to_asp(model)
  for processed in (False, True):
    for s, kwargs, copies in (
        (tsc.ser_asp_str, {}, True),
        (tsc.ser_asp_str, {"shift": (10, 20, 30)}, True),
        (no_cell, {}, False),
        (no_cell, {"model_cs": cs}, True)):
      d = hg_to_asp(s, processed, **kwargs)
      assert (d < 2.0) == copies, (processed, sorted(kwargs), d)
  print("test_clashscore2_symmetry_for_copies OK")

def test_clashscore2_names_atoms_as_the_input():
  """H added by clashscore2: a listed clash names the atom that has the
  clashing site in the input file. In 5cvr that is OE2 of Glu 190, 2.28 A
  from OG1 of Thr 232; IUPAC would call it OE1. The water is at the other
  O."""
  from mmtbx.validation import clashscore2
  s = input_names_str()
  dm = DataManager()
  dm.process_model_str("names", s)
  cs = clashscore2.clashscore2(
    probe_parameters=reduce_switch.default_probe_phil(), data_manager=dm,
    keep_hydrogens=False, out=null_out())
  assert _ring_h_and_heavy_shift(cs.hydrogenated_model,
    model_from_str(s))[1] < 1.e-3
  listed = [tuple((int(a.resseq), a.name.strip()) for a in r.atoms_info)
    for r in cs.results]
  assert ((190, "OE2"), (232, "OG1")) in listed, listed
  assert ((190, "OE1"), (401, "O")) in listed, listed       # the water
  print("test_clashscore2_names_atoms_as_the_input OK")

# Lys 28 to Pro 30 of chain C of 1hlq, names as deposited (the ring of Tyr
# 29 is not IUPAC); its carbonyl O is split, so the H of Tyr 29 are placed
# in A and B on shared parents. The water is added, 1.8 A beyond the H on
# CD2.
pdb_1hlq_tyr = """\
ATOM   1327  N   LYS C  28      33.648  -0.144  16.398  1.00 23.64           N
ATOM   1328  CA  LYS C  28      33.040  -0.139  17.715  1.00 23.19           C
ATOM   1329  C   LYS C  28      31.723  -0.897  17.705  1.00 23.06           C
ATOM   1330  O   LYS C  28      31.284  -1.380  18.750  1.00 24.29           O
ATOM   1331  CB  LYS C  28      32.721   1.274  18.202  1.00 23.00           C
ATOM   1332  CG  LYS C  28      33.922   2.061  18.694  1.00 24.40           C
ATOM   1333  CD  LYS C  28      33.458   3.485  18.970  1.00 25.29           C
ATOM   1334  CE  LYS C  28      34.600   4.384  19.411  1.00 26.72           C
ATOM   1335  NZ  LYS C  28      34.128   5.802  19.404  1.00 28.37           N
ATOM   1336  N   TYR C  29      30.994  -0.835  16.592  1.00 22.49           N
ATOM   1337  CA  TYR C  29      29.663  -1.402  16.453  1.00 22.01           C
ATOM   1338  C   TYR C  29      29.521  -2.354  15.285  1.00 22.20           C
ATOM   1339  O  ATYR C  29      28.979  -2.104  14.210  0.70 22.20           O
ATOM   1340  O  BTYR C  29      28.572  -2.248  14.491  0.30 22.62           O
ATOM   1341  CB  TYR C  29      28.626  -0.240  16.267  1.00 20.96           C
ATOM   1342  CG  TYR C  29      28.823   0.839  17.304  1.00 20.49           C
ATOM   1343  CD1 TYR C  29      29.298   2.099  16.971  1.00 20.45           C
ATOM   1344  CD2 TYR C  29      28.625   0.571  18.661  1.00 20.85           C
ATOM   1345  CE1 TYR C  29      29.523   3.068  17.920  1.00 21.24           C
ATOM   1346  CE2 TYR C  29      28.863   1.522  19.626  1.00 21.29           C
ATOM   1347  CZ  TYR C  29      29.302   2.775  19.252  1.00 21.74           C
ATOM   1348  OH  TYR C  29      29.527   3.737  20.195  1.00 23.60           O
ATOM   1349  N   PRO C  30      30.060  -3.581  15.449  1.00 23.27           N
ATOM   1350  CA  PRO C  30      29.998  -4.604  14.424  1.00 24.47           C
ATOM   1351  C   PRO C  30      28.599  -5.080  14.077  1.00 25.51           C
ATOM   1352  O   PRO C  30      28.394  -5.654  13.004  1.00 26.53           O
ATOM   1353  CB  PRO C  30      30.886  -5.710  14.992  1.00 24.13           C
ATOM   1354  CG  PRO C  30      30.798  -5.537  16.471  1.00 24.09           C
ATOM   1355  CD  PRO C  30      30.763  -4.044  16.675  1.00 23.52           C
HETATM 9001  O   HOH C 401      27.744  -1.901  19.415  1.00 20.00           O
END
"""

def test_clashscore2_names_h_as_the_input_parent():
  """An H in another atom group than its parent is named after the parent
  as the input names it: the H on CD2 of Tyr 29 is HD2 in A and in B, in
  the model that probe2 gets and in the listed clashes."""
  from mmtbx.validation import clashscore2
  dm = DataManager()
  dm.process_model_str("tyr", pdb_1hlq_tyr)
  cs = clashscore2.clashscore2(
    probe_parameters=reduce_switch.default_probe_phil(), data_manager=dm,
    keep_hydrogens=False, keep_processed_model=True, out=null_out())
  found = dict((key[1:], [(parent, round(d, 2)) for parent, d in bonds])
    for key, bonds in input_names_h_parents(cs.processed_model,
      residues=(29,)).items() if key[3] in ("HD1", "HD2", "HE1", "HE2"))
  expected = dict(((altloc, "H", "H" + x), [("C" + x, 0.93)])
    for altloc in "AB" for x in ("D1", "D2", "E1", "E2"))
  assert found == expected, found
  listed = sorted(tuple(a.id_str() for a in r.atoms_info) for r in cs.results
    if any(int(a.resseq) == 401 for a in r.atoms_info))
  assert listed == [(" C  29 ATYR  HD2", " C 401  HOH  O  "),
    (" C  29 BTYR  HD2", " C 401  HOH  O  ")], listed
  # the H stay where placement with IUPAC names puts them: the hydroxyl H
  # is 1.58 A away when the ring is placed under the input names
  hh = dict((a.parent().altloc, a.xyz)
    for a in cs.processed_model.get_hierarchy().atoms()
    if a.name.strip() == "HH" and a.parent().parent().resseq_as_int() == 29)
  assert sorted(hh) == ["A", "B"], sorted(hh)
  for altloc, xyz in hh.items():
    assert max(abs(x - y) for x, y in zip(xyz, (29.789, 4.445, 19.826))) \
      < 0.01, (altloc, xyz)
  print("test_clashscore2_names_h_as_the_input_parent OK")

if __name__ == "__main__":
  test_clashscore2_places_h_with_reduce2_defaults()
  test_clashscore2_his_protonation_without_flips()
  test_clashscore2_program_his_protonation()
  test_clashscore2_places_h_as_reduce2_with_its_options()
  test_clashscore2_symmetry_for_copies()
  test_clashscore2_names_atoms_as_the_input()
  test_clashscore2_names_h_as_the_input_parent()
  print("OK")
