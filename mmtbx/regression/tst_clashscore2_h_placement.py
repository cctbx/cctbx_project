"""H placement by mmtbx.validation.clashscore2."""
from libtbx.utils import null_out
from mmtbx import hydrogens as reduce_switch
from mmtbx.regression.tst_reduce_switch import (
  model_from_str, pdb_str)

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

if __name__ == "__main__":
  test_clashscore2_places_h_with_reduce2_defaults()
  print("OK")
