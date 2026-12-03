"""
segment_and_split_map.score_map: with sharpening_target = kurtosis the score
is the kurtosis of the map (with or without a solvent fraction); with
adjusted_sa it is the adjusted surface area, and with adjusted_path_length
the adjusted path length.
"""
from libtbx.utils import null_out
from cctbx.array_family import flex
from cctbx import crystal
import cctbx.maptbx.segment_and_split_map as ssm

def kurtosis(values):
  n = len(values)
  mean = sum(values) / n
  variance = sum((v - mean)**2 for v in values) / n
  return sum((v - mean)**4 for v in values) / n / variance**2

def exercise_score_map():
  values = [10.] + [float(2 * (i % 2) - 1) for i in range(1, 512)]  # one peak
  for sharpening_target, solvent_fraction in (("kurtosis", None),
      ("kurtosis", 0.5), ("adjusted_sa", 0.5),
      ("adjusted_path_length", 0.5)):
    map_data = flex.double(values)
    map_data.reshape(flex.grid(8, 8, 8))
    params = ssm.master_phil.extract()
    params.map_modification.sharpening_target = sharpening_target
    params.crystal_info.use_sg_symmetry = False
    params.crystal_info.resolution = 3.
    info = ssm.sharpening_info()
    info.update_with_params(params = params,
      solvent_fraction = solvent_fraction)
    info.crystal_symmetry = crystal.symmetry((16, 16, 16, 90, 90, 90), "P1")
    result = ssm.score_map(map_data = map_data, sharpening_info_obj = info,
      out = null_out())
    if sharpening_target == "kurtosis":
      expected = kurtosis(values)
    elif sharpening_target == "adjusted_path_length":
      expected = result.adjusted_path_length
    else:
      expected = result.adjusted_sa
    print("%s, solvent fraction %s: score %s, kurtosis %s, adjusted_sa %s, "
      "adjusted_path_length %s" % (sharpening_target, solvent_fraction,
      result.score, result.kurtosis, result.adjusted_sa,
      result.adjusted_path_length))
    assert result.score is not None and expected is not None
    assert abs(result.score - expected) < 1.e-8, \
      "%s, solvent fraction %s: score %s, expected %s" % (
      sharpening_target, solvent_fraction, result.score, expected)
  # the adjusted_path_length case must not score the adjusted surface area
  assert result.adjusted_sa != result.adjusted_path_length

if (__name__ == "__main__"):
  exercise_score_map()
  print("OK")
