from __future__ import absolute_import, division, print_function
import libtbx.load_env
from iotbx.regression.tst_map_model_manager_model_sharpening_5 import test_01
# ----------------------------------------------------------------------------

def exercise_local_resolution_weights():
  """local_resolution_map interpolates between the shell above the cutoff
  and the shell below it with the weights on the right shells."""
  import cctbx.maptbx.segment_and_split_map as segment_and_split_map
  from iotbx.map_model_manager import map_model_manager
  from libtbx.utils import null_out
  mmm = map_model_manager(log = null_out())
  mmm.generate_map(d_min = 3, n_residues = 5)
  for map_id in ("map_manager_1", "map_manager_2"):
    mmm.add_map_manager_by_id(mmm.map_manager().deep_copy(), map_id)
  mmm.set_resolution(3)
  cutoff = 0.143
  n_above = 5  # number of shells well above the cutoff before the two

  def local_resolution(cc_above, cc_below):
    # Local correlation by shell, coarse to fine: n_above shells at 0.95,
    #  one at cc_above, one at cc_below, the rest at 0
    cc_by_shell = [0.95] * n_above + [cc_above, cc_below]
    n_calls = [0]
    def constant_cc_map(map_data_1, map_data_2, **kw):
      i = n_calls[0]
      n_calls[0] += 1
      cc_map = map_data_1.deep_copy()
      cc_map *= 0
      cc_map += (cc_by_shell[i] if i < len(cc_by_shell) else 0.)
      return cc_map
    saved = segment_and_split_map.get_smoothed_cc_map
    segment_and_split_map.get_smoothed_cc_map = constant_cc_map
    try:
      result = mmm.local_resolution_map(n_bins = 10, d_min = 3.,
        fsc_cutoff = cutoff, smooth_at_end = False)
    finally:
      segment_and_split_map.get_smoothed_cc_map = saved
    assert n_calls[0] > len(cc_by_shell), (
      "too few resolution shells for this test", n_calls[0])
    values = result.map_data().as_1d().min_max_mean()
    assert values.max - values.min < 1.e-6, (values.min, values.max)
    return values.mean

  at_above = local_resolution(cutoff, 0.)
  at_below = local_resolution(0.9, cutoff - 1.e-6)
  midway = local_resolution(cutoff + 0.1, cutoff - 0.1)
  two_thirds = local_resolution(cutoff + 0.2, cutoff - 0.1)
  print("local_resolution_weights: resolution %.4f A with the cutoff at "
    "the correlation of the shell above, %.4f A midway, %.4f A at that of "
    "the shell below, %.4f A two thirds of the way" % (
    at_above, midway, at_below, two_thirds))
  assert at_above > midway > at_below, (
    "resolution with the cutoff at the correlation of the shell above "
    "(%.4f A), midway (%.4f A) and at that of the shell below (%.4f A) "
    "are not in the order coarse to fine" % (at_above, midway, at_below))
  assert abs(midway - 0.5 * (at_above + at_below)) < 1.e-3, (
    midway, at_above, at_below)
  expected = at_above + (2. / 3.) * (at_below - at_above)
  assert abs(two_thirds - expected) < 1.e-3, (
    "cutoff two thirds of the way from the shell above to the shell "
    "below gives %.4f A, expected %.4f A" % (two_thirds, expected))

if (__name__ == '__main__'):
  exercise_local_resolution_weights()
  if libtbx.env.find_in_repositories(relative_path='chem_data') is not None:
    test_01(method = 'local_resolution_map')
  else:
    print('Skip test_01, chem_data not available')
  print ("OK")

