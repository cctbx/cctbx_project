import time
import iotbx.phil
from libtbx import Auto
from mmtbx.refinement import weights

def params(optimize_xyz_weight = Auto, **kw):
  result = iotbx.phil.parse(weights.core_params_str).extract()
  result.optimize_xyz_weight = optimize_xyz_weight
  for k, v in kw.items():
    assert hasattr(result, k), k
    setattr(result, k, v)
  return result

def run():
  """
  optimize_xyz_weight=Auto: the weight of coordinate refinement is searched
  for at resolution 1.2 A or better, unless the weight is set by the user.
  True and False are obeyed at any resolution.
  """
  f = weights.xyz_weight_search_requested
  limit = weights.weight_search_d_min_limit
  assert limit == 1.2
  # the default
  assert iotbx.phil.parse(
    weights.core_params_str).extract().optimize_xyz_weight is Auto
  # Auto: by resolution
  for d_min, expected in [(0.6, True), (1.0, True), (limit, True),
                          (limit + 0.01, False), (2.0, False), (4.0, False)]:
    assert f(params = params(), d_min = d_min) is expected, d_min
  # None is how the GUI sends Auto
  for d_min, expected in [(1.0, True), (limit, True), (2.0, False)]:
    p = params(optimize_xyz_weight = None)
    assert f(params = p, d_min = d_min) is expected, d_min
  # Auto: not if the weight is set by the user
  for kw in [dict(fix_wxc = 5.), dict(wxc_scale = 1.), dict(wxc_scale = 0.),
             dict(wc = 0.5), dict(wc = 0.)]:
    assert f(params = params(**kw), d_min = 1.0) is False, kw
  # True and False: as asked, whatever the resolution and the weights
  for d_min in [0.6, 1.0, 1.5, 3.0]:
    for kw in [dict(), dict(fix_wxc = 5.), dict(wxc_scale = 1.), dict(wc = 2.)]:
      for value in [True, False]:
        p = params(optimize_xyz_weight = value, **kw)
        assert f(params = p, d_min = d_min) is value, (d_min, kw, value)

if(__name__ == "__main__"):
  t0 = time.time()
  run()
  print("Time: %6.4f"%(time.time()-t0))
  print("OK")
