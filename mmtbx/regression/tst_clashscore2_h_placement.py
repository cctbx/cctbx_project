"""H placement by mmtbx.validation.clashscore2."""
from libtbx.utils import null_out
from mmtbx import hydrogens as reduce_switch
from mmtbx.regression.tst_reduce_switch import (
  model_from_str, pdb_str, _his_fragment_str, _ring_h_and_heavy_shift)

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

if __name__ == "__main__":
  test_clashscore2_places_h_with_reduce2_defaults()
  test_clashscore2_his_protonation_without_flips()
  test_clashscore2_program_his_protonation()
  print("OK")
