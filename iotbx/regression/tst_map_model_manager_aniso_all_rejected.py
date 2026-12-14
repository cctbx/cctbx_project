"""
Anisotropic scaling in map_model_manager when every direction is rejected.

Objective: in overall anisotropic scaling, when no direction vector has
scale factors (every direction is rejected, for example for a low CC with
the model map), no zero map is made: the map is left as it was and no
scaled map is made.
Means and expected results:
  sharpen      _sharpen_map, model-based and anisotropic, with a comparison
               map unrelated to the map: every direction is skipped, the log
               says the dataset cannot be scaled and scaling is not applied,
               no scaled map is installed and the map is unchanged
  apply        _apply_scale_factors_in_shells with nine direction vectors:
               no scale factors in any direction gives None and the log
               says every direction was rejected (one direction without
               scale factors: the plain message); scale factors in any one
               direction only give a scaled map that is not zero
  model        model_sharpen, anisotropic, with every direction rejected
               (minimum_low_res_cc above 1): no sharpened map is made; a map
               already under the output id and the input map (output id
               the same as the input id) are left unchanged. Control: with
               a map made from the model, the sharpened map is copied back
  pipeline     model_sharpen with overall sharpening before and after
               local sharpening, every overall direction rejected: each
               overall stage passes its starting map on unchanged (also
               replacing a map from an earlier run) and the run ends with
               a sharpened map
Each case can be run alone:
  libtbx.python tst_map_model_manager_aniso_all_rejected.py apply
"""
import sys, random
from io import StringIO
from libtbx import group_args
from scitbx.array_family import flex

def _get_mmm(seed = 173):
  from cctbx import crystal
  from iotbx.map_manager import map_manager
  from iotbx.map_model_manager import map_model_manager
  rnd = random.Random(seed)
  a = flex.double([rnd.gauss(0, 1) for i in range(8000)])
  a.reshape(flex.grid(20, 20, 20))
  cs = crystal.symmetry(unit_cell = (40, 40, 40, 90, 90, 90),
    space_group_symbol = "P 1")
  mm = map_manager(map_data = a, unit_cell_grid = (20, 20, 20),
    unit_cell_crystal_symmetry = cs, wrapping = False, resolution = 4.)
  log = StringIO()
  mmm = map_model_manager(map_manager = mm, log = log)
  return mmm, log

def exercise_sharpen():
  """Every direction rejected in _sharpen_map: the map is kept."""
  mmm, log = _get_mmm()
  rnd = random.Random(174)
  b = flex.double([rnd.gauss(0, 1) for i in range(8000)])
  b.reshape(flex.grid(20, 20, 20))
  mmm.add_map_manager_by_id(mmm.map_manager().customized_copy(map_data = b),
    "comparison")
  before = mmm.map_data().deep_copy()
  n_dv = mmm._get_aniso_direction_vectors("map_manager").size()
  mmm._sharpen_map(map_id = "map_manager", map_id_1 = "map_manager",
    map_id_2 = "comparison", map_id_to_be_scaled_list = ["map_manager"],
    map_id_scaled_list = ["map_manager"],
    exclude_points_outside_density = False, resolution = 4., d_min = 4.,
    n_bins = 4, n_boxes = 1, local_sharpen = False,
    anisotropic_sharpen = True, is_model_based = True,
    spectral_scaling = False, minimum_low_res_cc = 0.2,
    remove_overall_anisotropy = False, nproc = 1)
  text = log.getvalue()
  n_skipped = text.count("Skipping scaling with low_res_cc")
  print("sharpen: %d of %d directions skipped" % (n_skipped, n_dv))
  assert n_skipped == n_dv
  assert "Unable to scale dataset" in text
  assert "Not applying scaling" in text
  assert "Scaled map is" not in text
  assert flex.max(flex.abs(mmm.map_data() - before)) == 0.
  print("sharpen: OK")

def exercise_apply():
  """No scale factors in any direction: no scaled map."""
  mmm, log = _get_mmm()
  n_bins, d_min = 4, 4.
  map_coeffs = mmm.map_manager().map_as_fourier_coefficients(d_min = d_min)
  direction_vectors = mmm._get_aniso_direction_vectors("map_manager")
  def scaling_group_info(i_with_factors = None):
    return group_args(scaling_info_list = [group_args(
      target_scale_factors = flex.double(n_bins, 1.)
        if i == i_with_factors else None)
      for i in range(direction_vectors.size())])
  result = mmm._apply_scale_factors_in_shells(map_coeffs, n_bins, d_min,
    scaling_group_info = scaling_group_info(),
    direction_vectors = direction_vectors)
  print("apply: no scale factors in any direction:", result)
  assert result is None
  assert "Unable to scale dataset: every direction was rejected" in \
    log.getvalue()
  # One direction (isotropic) without scale factors: plain message
  log.seek(0)
  log.truncate()
  result = mmm._apply_scale_factors_in_shells(map_coeffs, n_bins, d_min,
    scaling_group_info = group_args(scaling_info_list = [
      group_args(target_scale_factors = None)]),
    direction_vectors = [None])
  assert result is None
  text = log.getvalue()
  assert "Unable to scale dataset" in text and \
    "every direction was rejected" not in text, text
  for i in range(direction_vectors.size()):
    result = mmm._apply_scale_factors_in_shells(map_coeffs, n_bins, d_min,
      scaling_group_info = scaling_group_info(i_with_factors = i),
      direction_vectors = direction_vectors)
    rms = result.map_data().as_1d().standard_deviation_of_the_sample()
    print("apply: scale factors in direction %d only: rms of map %.3f" % (
      i, rms))
    assert rms > 0.01
  print("apply: OK")

def _get_mmm_with_model(seed = 173):
  """Map of random values (or the map of the model) with 30 random atoms"""
  import iotbx.pdb, mmtbx.model
  mmm, log = _get_mmm(seed)
  rnd = random.Random(seed + 2)
  lines = ["ATOM  %5d  CA  GLY A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
    "           C" % ((i + 1, i + 1) + tuple(rnd.uniform(12, 28)
    for k in range(3))) for i in range(30)]
  model = mmtbx.model.manager(model_input = iotbx.pdb.input(
    source_info = None, lines = lines),
    crystal_symmetry = mmm.map_manager().crystal_symmetry())
  mmm.add_model_by_id(model, "model")
  return mmm, log

_MODEL_KW = dict(resolution = 4., anisotropic_sharpen = True,
  find_k_sol_b_sol = False, n_bins = 4, local_sharpen = False)

def exercise_model():
  """model_sharpen, every direction rejected: nothing changes."""
  # No map before: none after
  mmm, log = _get_mmm_with_model()
  before = mmm.map_data().deep_copy()
  mmm.model_sharpen(map_id_scaled_list = ["sharpened"],
    minimum_low_res_cc = 1.01, **_MODEL_KW)
  text = log.getvalue()
  assert "Unable to scale dataset: every direction was rejected" in text
  assert mmm.map_dict().get("sharpened") is None
  assert "No sharpened map obtained" in text
  assert flex.max(flex.abs(mmm.map_data() - before)) == 0.
  # A map already under the output id is left as it is
  mmm, log = _get_mmm_with_model()
  earlier = mmm.map_data() * 2.
  mmm.add_map_manager_by_id(mmm.map_manager().customized_copy(
    map_data = earlier.deep_copy()), "sharpened")
  mmm.model_sharpen(map_id_scaled_list = ["sharpened"],
    minimum_low_res_cc = 1.01, **_MODEL_KW)
  text = log.getvalue()
  diff = flex.max(flex.abs(mmm.map_dict()["sharpened"].map_data() - earlier))
  print("model: earlier map under output id changed by %.3g" % diff)
  assert diff == 0.
  assert "Copying map 'sharpened'" not in text
  # Output id the same as the input id: the input map is left as it is
  mmm, log = _get_mmm_with_model()
  before = mmm.map_data().deep_copy()
  mmm.model_sharpen(map_id_scaled_list = ["map_manager"],
    minimum_low_res_cc = 1.01, **_MODEL_KW)
  diff = flex.max(flex.abs(mmm.map_data() - before))
  print("model: input map (also the output id) changed by %.3g" % diff)
  assert diff == 0.
  # Control: map made from the model is scaled and copied back
  mmm, log = _get_mmm_with_model()
  mmm.generate_map(model = mmm.model(), d_min = 4., map_id = "map_manager")
  mmm.model_sharpen(map_id_scaled_list = ["sharpened"], **_MODEL_KW)
  text = log.getvalue()
  assert "Unable to scale dataset" not in text
  assert "Copying map 'sharpened'" in text
  assert mmm.map_dict().get("sharpened") is not None
  print("model: OK")

def exercise_pipeline():
  """Overall, local, overall sharpening with every overall direction
  rejected: each stage passes its starting map on and the run finishes."""
  mmm, log = _get_mmm_with_model()
  before = mmm.map_data().deep_copy()
  # A map from an earlier run under the id of the first stage is replaced
  mmm.add_map_manager_by_id(mmm.map_manager().customized_copy(
    map_data = before * 2.), "map_manager_overall")
  kw = dict(_MODEL_KW, local_sharpen = True,
    overall_sharpen_before_and_after_local = True, n_boxes = 8)
  mmm.model_sharpen(map_id_scaled_list = ["sharpened"],
    minimum_low_res_cc = 1.01, **kw)
  text = log.getvalue()
  n = text.count("Unable to scale dataset")
  print("pipeline: %d overall stages could not scale" % n)
  assert n == 2
  assert "No sharpened map 'map_manager_overall' made: using 'map_manager'" \
    " unchanged" in text
  assert "No sharpened map 'sharpened' made: using " \
    "'map_manager_overall_local' unchanged" in text
  assert mmm.map_dict().get("sharpened") is not None
  assert flex.max(flex.abs(mmm.map_data() - before)) == 0.
  passed_on = mmm.map_dict()["map_manager_overall"]
  assert flex.max(flex.abs(passed_on.map_data() - before)) == 0.
  assert passed_on is not mmm.map_manager(), "starting map passed on itself"
  assert "every direction was rejected" in text
  print("pipeline: OK")

def run(args):
  """
  Run the cases named in args, or all of them.

  Parameters
  ----------
  args : list of str
      Names of cases to run (sharpen, apply, model, pipeline); all when
      empty.
  """
  cases = {"sharpen": exercise_sharpen, "apply": exercise_apply,
    "model": exercise_model, "pipeline": exercise_pipeline}
  for name in (args or ["sharpen", "apply", "model", "pipeline"]):
    cases[name]()

if __name__ == "__main__":
  run(sys.argv[1:])
  print("OK")
