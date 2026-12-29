from mmtbx.refinement import adp_refinement, tst_minimization_adp
from libtbx import group_args, Auto
from libtbx.test_utils import approx_equal
from io import StringIO
import time

def r_free_of_scale_1(scale):
  # flat for scale >= 16, growing towards tight restraints
  return 15. + max(0, 16./scale - 1)*0.1

def r_free_of_scale_2(scale):
  # sharp minimum at scale = 1/16
  return 20. + abs(scale*16 - 1)*0.05 + abs(1./(scale*16) - 1)*0.05

def run_search(r_free_of_scale, scale_start, wx = 0.3, d_min = 2.,
      r_work = None, delta_b_of_scale = None):
  """
  refine_adp.weight_search with R-free (and optionally <Bi-Bj>) given by a
  function of the scale in place of refinement; R-work is 2 below R-free
  unless given. Returns scales tried (in order) and the scale chosen.
  """
  o = object.__new__(adp_refinement.refine_adp)
  o.log = StringIO()
  tried = []
  def try_weights(weights, nproc, parallel, print_stats=True):
    tried.extend(weights)
    result = []
    for w in weights:
      r_free = r_free_of_scale(w/wx)
      delta_b = 1.
      if(delta_b_of_scale is not None): delta_b = delta_b_of_scale(w/wx)
      rw = r_work
      if(rw is None): rw = r_free-2.
      result.append(group_args(weight = w, r_work = rw, r_free = r_free,
        r_gap = r_free-rw, delta_b = delta_b))
    return result
  o.try_weights = try_weights
  results, w_best, w_start = o.weight_search(
    wx                 = wx,
    scale_start        = scale_start,
    d_min              = d_min,
    r_free_r_work_gap  = 6.,
    r_free_range_width = 0.,
    delta_b_target     = 10.,
    nproc              = 1,
    parallel           = False)
  assert len(results) == len(tried)
  return [w/wx for w in tried], w_best/wx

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
  # R-free below R-work in all trials: still the best R-free
  tried, best = run_search(r_free_of_scale_2, 1./16, r_work = 30.)
  assert approx_equal(best, 1./16)
  # R-free above R-work by more than allowed: such trials are not used
  tried, best = run_search(lambda s: 20.-s/64., 1., r_work = 15.)
  assert approx_equal(tried, [1, 0.25, 4, 16, 64, 256])
  assert approx_equal(best, 256)
  tried, best = run_search(lambda s: 20.+(8. if s>10 else 0)-s/64., 1.,
    r_work = 15.)
  assert approx_equal(best, 4)
  # <Bi-Bj> above the limit: such trials are not used
  # (without the limit the starting scale, 64, would be kept)
  tried, best = run_search(r_free_of_scale_1, 64,
    delta_b_of_scale = lambda s: s/4.)
  assert approx_equal(tried, [64, 16, 256])
  assert approx_equal(best, 16)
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
  def twp(opt, fix_wxu = None, wxu_scale = 1., wu = 1.):
    return group_args(optimize_adp_weight = opt, fix_wxu = fix_wxu,
      wxu_scale = wxu_scale, wu = wu)
  # Auto: by resolution, and not if the user sets the weight
  assert o.weight_search_requested(twp(Auto), d_min = 1.2) is True
  assert o.weight_search_requested(twp(Auto), d_min = 0.8) is True
  assert o.weight_search_requested(twp(Auto), d_min = 1.3) is False
  # None is how the GUI sends Auto
  assert o.weight_search_requested(twp(None), d_min = 1.2) is True
  assert o.weight_search_requested(twp(None), d_min = 1.3) is False
  assert o.weight_search_requested(twp(Auto, fix_wxu=1.), d_min=1.) is False
  assert o.weight_search_requested(twp(Auto, wxu_scale=2.), d_min=1.) is False
  assert o.weight_search_requested(twp(Auto, wu=2.), d_min=1.) is False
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

class refine_adp_recording(adp_refinement.refine_adp):
  # keeps the weights tried, in order
  def try_weights(self, weights, nproc, parallel, print_stats=True):
    self.tried.extend(weights)
    return adp_refinement.refine_adp.try_weights(self, weights=weights,
      nproc=nproc, parallel=parallel, print_stats=print_stats)

class search_at_any_resolution(object):
  # as if the data were at resolution where Auto means a search
  def weight_search_requested(self, twp, d_min):
    return twp.optimize_adp_weight is not False

def get_inputs(optimize_adp_weight, wx):
  model, fmodels, refined, n_parameters = \
    tst_minimization_adp.get_model_and_fmodels("all", h = None)
  target_weights = tst_minimization_adp.target_weights(wx = wx, w = 1)
  target_weights.twp = group_args(
    optimize_adp_weight = optimize_adp_weight,
    fix_wxu             = None,
    wxu_scale           = 1.,
    wu                  = 1.)
  all_params = group_args(
    main = group_args(nproc = 1, scattering_table = "n_gaussian"),
    ncs  = group_args(constraints = group_args(apply_to_adp = False)),
    target_weights = group_args(weight_selection_criteria = group_args(
      r_free_minus_r_work             = None,
      r_free_range_width              = None,
      mean_diff_b_iso_bonded_fraction = None,
      min_diff_b_iso_bonded           = None)))
  return model, fmodels, target_weights, all_params

def run_refine_adp(optimize_adp_weight, wx = 1., weight_scale_start = None,
      weight_scale_confirmed = False, high_resolution = False,
      start_preferred = False, failing = False):
  model, fmodels, target_weights, all_params = get_inputs(
    optimize_adp_weight = optimize_adp_weight, wx = wx)
  if(high_resolution):
    from mmtbx.refinement import weights
    d_min = fmodels.fmodel_xray().f_obs().d_min()
    assert d_min > weights.weight_search_d_min_limit
    class recording(search_at_any_resolution, refine_adp_recording): pass
  else: recording = refine_adp_recording
  if(start_preferred):
    # as if the search found the weight it started from to be the best
    class recording(recording):
      def weight_search(self, wx, scale_start, d_min, **kwds):
        results, w_best, w_start = super().weight_search(wx = wx,
          scale_start = scale_start, d_min = d_min, **kwds)
        assert w_best is not None
        return results, w_start, w_start
  if(failing):
    # as if no trial gave a result
    class recording(recording):
      def try_weights(self, weights, nproc, parallel, print_stats=True):
        return [None]*len(weights)
  refine_adp_recording.tried = []
  log = StringIO()
  o = recording(
    model                 = model,
    fmodels               = fmodels,
    target_weights        = target_weights,
    individual_adp_params = adp_refinement.individual_adp_master_params.\
      extract(),
    adp_restraints_params = adp_refinement.adp_restraints_master_params.\
      extract(),
    h_params              = group_args(refine = None),
    log                   = log,
    all_params            = all_params,
    weight_scale_start    = weight_scale_start,
    weight_scale_confirmed = weight_scale_confirmed)
  assert fmodels.fmodel_xray().xray_structure is model.get_xray_structure()
  return o, target_weights.adp_weights_result, log.getvalue()

def exercise_refine_adp():
  """
  refine_adp as phenix.refine calls it (1.5 A data): the search is done or
  not as requested, starts where told, reports the scale it found and leaves
  the weight and the model of the chosen trial.
  """
  wx = 0.7
  # no search: one trial with the weight given
  for optimize_adp_weight in [False, Auto]:
    o, w, log = run_refine_adp(optimize_adp_weight, wx = wx)
    assert approx_equal(o.tried, [wx])
    assert o.weight_scale is None
    assert o.weight_scale_confirmed is False
    assert approx_equal(w.wx, wx)
    assert log.count("Best ADP weight") == 0
  # search
  # (the last one starts from the scale the other two end at)
  for scale_start, first, confirmed in [
        (None, [1, 0.25, 4], False),
        (16.,  [16, 4, 64],  False),
        (256., [256, 64],    True)]:
    o, w, log = run_refine_adp(True, wx = wx,
      weight_scale_start = scale_start)
    assert approx_equal([t/wx for t in o.tried[:len(first)]], first)
    assert o.weight_scale is not None
    assert min([abs(o.weight_scale-t/wx) for t in o.tried]) < 1.e-6
    assert approx_equal(w.wx, wx*o.weight_scale)
    assert approx_equal(w.wx_scale, 1)
    assert log.count("Best ADP weight") == 1
    assert len(o.tried) <= 8, o.tried
    # confirmed: the search returned the scale it started from
    assert approx_equal(o.weight_scale, 256)
    assert o.weight_scale_confirmed is confirmed
  # the first search of a run (no scale to start from) does not confirm,
  # even if it returns the scale it started from
  o, w, log = run_refine_adp(True, wx = wx, start_preferred = True)
  assert approx_equal(o.weight_scale, 1)
  assert o.weight_scale_confirmed is False
  o, w, log = run_refine_adp(True, wx = wx, weight_scale_start = 1.,
    start_preferred = True)
  assert approx_equal(o.weight_scale, 1)
  assert o.weight_scale_confirmed is True
  # a scale confirmed by the previous search, the search is on by Auto (or
  # None, which is how the GUI sends Auto): used, no search
  for auto in [Auto, None]:
    o, w, log = run_refine_adp(auto, wx = wx, weight_scale_start = 4.,
      weight_scale_confirmed = True, high_resolution = True)
    assert approx_equal(o.tried, [wx*4])
    assert approx_equal(o.weight_scale, 4)
    assert o.weight_scale_confirmed is True
    assert approx_equal(w.wx, wx*4)
    assert approx_equal(w.wx_scale, 1)
    assert log.count("Best ADP weight") == 1
    assert log.count("ADP weight search is not repeated") == 1
  # the refinement with a confirmed scale gives no result: no scale, and
  # nothing confirmed
  o, w, log = run_refine_adp(Auto, wx = wx, weight_scale_start = 4.,
    weight_scale_confirmed = True, high_resolution = True, failing = True)
  assert o.weight_scale is None
  assert o.weight_scale_confirmed is False
  # the same with the search asked for (True): it is always done
  o, w, log = run_refine_adp(True, wx = wx, weight_scale_start = 4.,
    weight_scale_confirmed = True)
  assert approx_equal([t/wx for t in o.tried[:3]], [4, 1, 16])
  assert log.count("ADP weight search is not repeated") == 0
  # nothing to confirm without a scale: search
  o, w, log = run_refine_adp(Auto, wx = wx, weight_scale_confirmed = True,
    high_resolution = True)
  assert approx_equal([t/wx for t in o.tried[:3]], [1, 0.25, 4])
  assert log.count("ADP weight search is not repeated") == 0
  # search not asked for: the scale is not used
  o, w, log = run_refine_adp(False, wx = wx, weight_scale_start = 4.,
    weight_scale_confirmed = True)
  assert approx_equal(o.tried, [wx])
  assert o.weight_scale is None
  assert o.weight_scale_confirmed is False
  # no data term: no search (and no division by zero)
  o, w, log = run_refine_adp(True, wx = 0.)
  assert approx_equal(o.tried, [0])
  assert o.weight_scale is None

def run_manager(optimize_adp_weight, wx, **kwds):
  model, fmodels, target_weights, all_params = get_inputs(
    optimize_adp_weight = optimize_adp_weight, wx = wx)
  log = StringIO()
  o = adp_refinement.manager(
    fmodels               = fmodels,
    model                 = model,
    all_params            = all_params,
    refine_adp_individual = True,
    tan_b_iso_max         = 0,
    target_weights        = target_weights,
    macro_cycle           = 2,
    log                   = log,
    h_params              = group_args(refine = None),
    **kwds)
  return o, log.getvalue()

def exercise_manager():
  """
  adp_refinement.manager, which is what phenix.refine calls: the scale and
  its confirmation are passed to the search and reported back.
  """
  wx = 0.7
  # no search
  o, log = run_manager(False, wx = wx)
  assert o.adp_weight_scale is None
  assert o.adp_weight_scale_confirmed is False
  # a search that returns the scale it started from confirms it
  for scale_start, confirmed in [(16., False), (256., True)]:
    o, log = run_manager(True, wx = wx, adp_weight_scale_start = scale_start)
    assert approx_equal(o.adp_weight_scale, 256)
    assert o.adp_weight_scale_confirmed is confirmed
    assert log.count("Best ADP weight") == 1
  # a confirmed scale is used without a search (Auto)
  refine_adp = adp_refinement.refine_adp
  class refine_adp_auto(search_at_any_resolution, refine_adp): pass
  adp_refinement.refine_adp = refine_adp_auto
  try:
    for confirmed, n in [(True, 1), (False, 0)]:
      o, log = run_manager(Auto, wx = wx, adp_weight_scale_start = 4.,
        adp_weight_scale_confirmed = confirmed)
      assert log.count("ADP weight search is not repeated") == n
      if(confirmed):
        assert approx_equal(o.adp_weight_scale, 4)
        assert o.adp_weight_scale_confirmed is True
  finally:
    adp_refinement.refine_adp = refine_adp

if(__name__ == "__main__"):
  t0 = time.time()
  exercise_search()
  exercise_first_scales()
  exercise_requested()
  exercise_preferred()
  exercise_failed_trials()
  exercise_refine_adp()
  exercise_manager()
  print("Time: %6.2f"%(time.time()-t0))
  print("OK")
