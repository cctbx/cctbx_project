"""H placement by mmtbx.validation.clashscore2."""
from libtbx.utils import null_out
from iotbx.data_manager import DataManager
from mmtbx import hydrogens as reduce_switch
from mmtbx.regression.tst_reduce_switch import (
  model_from_str, pdb_str, _his_fragment_str, _ring_h_and_heavy_shift,
  _hg_to_asp)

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
  NH2. By default the last two do not happen."""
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
    moved = [k for k in library
             if max(abs(x - y) for x, y in zip(library[k], program[k])) > 0.01]
    assert not moved, (name, moved)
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

if __name__ == "__main__":
  test_clashscore2_places_h_with_reduce2_defaults()
  test_clashscore2_his_protonation_without_flips()
  test_clashscore2_program_his_protonation()
  test_clashscore2_places_h_as_reduce2_with_its_options()
  test_clashscore2_symmetry_for_copies()
  print("OK")
