from mmtbx.refinement import adp_refinement
from libtbx import group_args, Auto
from libtbx.test_utils import approx_equal
import time

def r_free_of_scale_1(scale):
  # flat for scale >= 16, growing towards tight restraints
  return 15. + max(0, 16./scale - 1)*0.1

def r_free_of_scale_2(scale):
  # sharp minimum at scale = 1/16
  return 20. + abs(scale*16 - 1)*0.05 + abs(1./(scale*16) - 1)*0.05

def run_search(r_free_of_scale, scale_start, wx = 0.3, d_min = 2.):
  """
  The search as done by refine_adp, with R-free given by a function of the
  scale in place of refinement. Returns scales tried (in order) and the
  scale chosen.
  """
  o = object.__new__(adp_refinement.refine_adp)
  scales = o.first_trial_scales(scale_start = scale_start, d_min = d_min)
  tried = [wx*scale for scale in scales]
  def result(w):
    return group_args(weight = w, r_work = 10., r_free = r_free_of_scale(w/wx))
  results = [result(w) for w in tried]
  while True:
    w = o.next_trial_weight(results = results, tried = tried, wx = wx)
    if(w is None): break
    tried.append(w)
    results.append(result(w))
  i = o.preferred_trial(weights = tried,
    r_frees = [r.r_free for r in results], weight_start = tried[0])
  return [w/wx for w in tried], tried[i]/wx

def exercise_search():
  # Start on the plateau: three trials, the starting scale is kept (in the
  # next search too: no drift)
  for start in [16, 64, 256]:
    tried, best = run_search(r_free_of_scale_1, start)
    assert approx_equal(tried[0], start)
    assert len(tried) == (3 if start < 256 else 2), tried
    assert approx_equal(best, start)
  assert approx_equal(run_search(r_free_of_scale_1, 16)[0], [16, 4, 64])
  # Start below the plateau: moves up until no gain above the noise level,
  # the tightest of equivalent ones is chosen
  tried, best = run_search(r_free_of_scale_1, 1)
  assert approx_equal(tried, [1, 0.25, 4, 16, 64])
  assert approx_equal(best, 16)
  # Minimum is far below the start: moves down, one step beyond the best
  tried, best = run_search(r_free_of_scale_2, 16)
  assert approx_equal(tried, [16, 4, 64, 1, 0.25, 1./16, 1./64])
  assert approx_equal(best, 1./16)
  # Minimum is inside the first three trials
  tried, best = run_search(r_free_of_scale_2, 1./16)
  assert approx_equal(tried, [1./16, 1./64, 0.25])
  assert approx_equal(best, 1./16)
  # Several searches one after another, each starts from the result of the
  # previous one: the result does not change once found
  best = None
  for i in range(5):
    tried, best = run_search(r_free_of_scale_1, best, d_min = 1.)
    assert approx_equal(best, 16)
    assert len(tried) == 3
  # The range of scales is never left, whatever R-free does
  o = adp_refinement.refine_adp
  for start in [o.weight_search_scale_min/10, o.weight_search_scale_min, 1,
                o.weight_search_scale_max, o.weight_search_scale_max*10]:
    for f in [lambda s: s, lambda s: -s]:
      tried, best = run_search(f, start)
      for s in tried+[best]:
        assert s >= o.weight_search_scale_min*0.999, s
        assert s <= o.weight_search_scale_max*1.001, s

def exercise_first_scales():
  o = object.__new__(adp_refinement.refine_adp)
  # no previous result: depends on resolution
  assert approx_equal(o.first_trial_scales(None, d_min = 1.0), [16, 4, 64])
  assert approx_equal(o.first_trial_scales(None, d_min = 1.2), [16, 4, 64])
  assert approx_equal(o.first_trial_scales(None, d_min = 1.21), [1, 0.25, 4])
  # previous result is used whatever the resolution
  assert approx_equal(o.first_trial_scales(4, d_min = 1.0), [4, 1, 16])
  assert approx_equal(o.first_trial_scales(4, d_min = 3.0), [4, 1, 16])

def exercise_requested():
  o = object.__new__(adp_refinement.refine_adp)
  def twp(opt, fix_wxu = None, wxu_scale = 1.):
    return group_args(optimize_adp_weight = opt, fix_wxu = fix_wxu,
      wxu_scale = wxu_scale)
  # Auto: by resolution, and not if the user sets the weight
  assert o.weight_search_requested(twp(Auto), d_min = 1.2) is True
  assert o.weight_search_requested(twp(Auto), d_min = 0.8) is True
  assert o.weight_search_requested(twp(Auto), d_min = 1.3) is False
  assert o.weight_search_requested(twp(Auto, fix_wxu=1.), d_min=1.) is False
  assert o.weight_search_requested(twp(Auto, wxu_scale=2.), d_min=1.) is False
  # as requested otherwise
  for d_min in [0.8, 3.]:
    assert o.weight_search_requested(twp(True), d_min = d_min) is True
    assert o.weight_search_requested(twp(False), d_min = d_min) is False
  assert o.weight_search_requested(twp(True, wxu_scale=2.), d_min=3.) is True

def exercise_preferred():
  o = object.__new__(adp_refinement.refine_adp)
  eps = o.weight_search_r_free_eps
  w = [1., 4., 16.]
  # starting weight if it is as good as the best
  assert o.preferred_trial(w, [15., 15.+eps/2, 15.], weight_start = 4.) == 1
  assert o.preferred_trial(w, [15.+eps/2, 15., 15.], weight_start = 1.) == 0
  # otherwise the smallest of those as good as the best
  assert o.preferred_trial(w, [15.+eps/2, 15.+2*eps, 15.], weight_start=4.)==0
  assert o.preferred_trial(w, [15.+2*eps, 15.+2*eps, 15.], weight_start=4.)==2
  # trials may come in any order
  assert o.preferred_trial([16., 1., 4.], [15., 15.+eps/2, 15.+2*eps],
    weight_start = 4.) == 1

def exercise_failed_trials():
  # Trials that gave no result are not used; fewer than two: no next trial
  o = object.__new__(adp_refinement.refine_adp)
  r = group_args(weight = 1., r_work = 10., r_free = 12.)
  bad = group_args(weight = 4., r_work = None, r_free = None)
  assert o.next_trial_weight(results=[r, bad, None], tried=[1., 4., 0.25],
    wx=1.) is None
  # A weight is not tried twice
  r2 = group_args(weight = 4., r_work = 10., r_free = 11.)
  assert approx_equal(
    o.next_trial_weight(results=[r, r2], tried=[1., 4.], wx=1.), 16.)
  assert o.next_trial_weight(results=[r, r2], tried=[1., 4., 16.],
    wx=1.) is None

if(__name__ == "__main__"):
  t0 = time.time()
  exercise_search()
  exercise_first_scales()
  exercise_requested()
  exercise_preferred()
  exercise_failed_trials()
  print("Time: %6.2f"%(time.time()-t0))
  print("OK")
