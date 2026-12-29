from __future__ import absolute_import, division, print_function
import mmtbx.refinement.group
from mmtbx.refinement import minimization
from mmtbx.refinement import print_statistics
from mmtbx import utils
from mmtbx.tls import tools
import iotbx.phil
from cctbx import adptbx
from cctbx.array_family import flex
import scitbx.lbfgs
from libtbx.test_utils import approx_equal
from libtbx import adopt_init_args, Auto
from libtbx.utils import user_plus_sys_time

time_adp_refinement_py = 0.0

def show_times(out = None):
  if(out is None): out = sys.stdout
  total = time_adp_refinement_py
  if(total > 0.01):
     print("ADP refinement:", file=out)
     print("  time spent in adp_refinement.py          = %-7.2f" % time_adp_refinement_py, file=out)
  return total

group_adp_master_params = iotbx.phil.parse("""\
  number_of_macro_cycles   = 3
    .type = int
    .expert_level = 1
  max_number_of_iterations = 25
    .type = int
    .expert_level = 1
  convergence_test         = False
    .type = bool
    .expert_level = 3
  run_finite_differences_test = False
    .type = bool
    .expert_level = 3
  use_restraints = True
    .type = bool
    .expert_level = 0
  restraints_weight = None
    .type = float
    .expert_level = 0
""")

tls_master_params = iotbx.phil.parse("""\
  one_residue_one_group       = None
    .type = bool
    .style = tribool
  refine_T                    = True
    .type = bool
  refine_L                    = True
    .type = bool
  refine_S                    = True
    .type = bool
  number_of_macro_cycles      = 2
    .type = int
  max_number_of_iterations    = 25
    .type = int
  start_tls_value             = None
    .type = float
  run_finite_differences_test = False
    .type = bool
    .help = Test with finite differences instead of gradients.  FOR \
      DEVELOPMENT PURPOSES ONLY.
    .expert_level = 3
  eps                         = 1.e-6
    .type = float
    .help = Finite difference setting.
    .expert_level = 3
  min_tls_group_size = 5
    .type = int
    .help = min number of atoms allowed per TLS group
  verbose = True
    .type = bool
""")

individual_adp_master_params = iotbx.phil.parse("""\
  iso {
    max_number_of_iterations = 25
      .type = int
    scaling {
      scale_max       = 3.0
        .type = float
      scale_min       = 10.0
        .type = float
    }
  }
""")

adp_restraints_master_params = iotbx.phil.parse("""\
  iso {
    use_u_local_only = False
      .type = bool
    sphere_radius = 5.0
      .type = float
    distance_power = 1.69
      .type = float
    average_power = 1.03
      .type = float
    wilson_b_weight_auto = False
      .type = bool
    wilson_b_weight = None
      .type = float
    plain_pairs_radius = 5.0
      .type = float
    refine_ap_and_dp = False
      .type = bool
  }
""")

class manager(object):
  def __init__(
            self,
            fmodels,
            model,
            all_params,
            group_adp_selections   = None,
            group_adp_selections_h = None,
            group_adp_params       = None,
            tls_selections         = None,
            tls_params             = tls_master_params.extract(),
            individual_adp_params  = individual_adp_master_params.extract(),
            adp_restraints_params  = adp_restraints_master_params.extract(),
            refine_adp_individual  = None,
            refine_adp_group       = None,
            refine_tls             = None,
            tan_b_iso_max          = None,
            restraints_manager     = None,
            target_weights         = None,
            macro_cycle            = None,
            log                    = None,
            h_params               = None,
            nproc                  = None,
            adp_weight_scale_start = None,
            adp_weight_scale_confirmed = False):
    global time_adp_refinement_py
    # Scale found by the search for ADP weight (see refine_adp), if any, and
    # whether the search need not be repeated
    self.adp_weight_scale = None
    self.adp_weight_scale_confirmed = False
    if(group_adp_params is None):
      group_adp_params = group_adp_master_params.extract()
    scatterers = fmodels.fmodel_xray().xray_structure.scatterers()
    timer = user_plus_sys_time()
    if(log is None): log = sys.stdout
    tan_u_iso = False
    param = 0
    if(tan_b_iso_max > 0.0):
       tan_u_iso = True
       param = int(tan_b_iso_max)
    if(macro_cycle == 1):
       offset = True
    else:
       offset = False

    if(refine_tls):
       print_statistics.make_sub_header(text = "TLS refinement",
                                        out  = log)
       tls_sel_st = flex.size_t()
       for ts in tls_selections:
         tls_sel_st.extend(ts)
       tls_sel_bool = flex.bool(scatterers.size(), flex.size_t(tls_sel_st))
       ### totally ad hoc fix
       tmp_site_t = flex.size_t()
       for gs in group_adp_selections:
         for gs_ in gs:
           tmp_site_t.append(gs_)
       ###
       if(macro_cycle == 1 or tmp_site_t.size() != scatterers.size()):
          gbr_selections = []
          for s in tls_selections:
            gbr_selections.append(s)
       else:
          gbr_selections = []
          for gs in group_adp_selections:
            gbr_selection = flex.size_t()
            for gs_ in gs:
              if(tls_sel_bool[gs_]):
                gbr_selection.append(gs_)
            if(gbr_selection.size() > 0):
              gbr_selections.append(gbr_selection)
       gbr_selections_one_arr = flex.size_t()
       for gbs in gbr_selections:
         gbr_selections_one_arr.extend(gbs)
       scatterers = fmodels.fmodel_xray().xray_structure.scatterers()
       for gbr_selection in gbr_selections_one_arr:
         scatterers[gbr_selection].flags.set_use_u_iso(True)
       group_b_manager = mmtbx.refinement.group.manager(
          fmodel                   = fmodels.fmodel_xray(),
          selections               = gbr_selections,
          convergence_test         = group_adp_params.convergence_test,
          max_number_of_iterations = 50,
          number_of_macro_cycles   = 1,
          refine_adp               = True,
          use_restraints           = False, #XXX do not use in TLS refinement for now
          log                      = log)
       scatterers = fmodels.fmodel_xray().xray_structure.scatterers()
       for tls_selection_ in tls_selections:
         for tls_selection__ in tls_selection_:
           scatterers[tls_selection__].flags.set_use_u_aniso(True)
       model.show_groups(tls = True, out = log)
       current_target_name = fmodels.fmodel_xray().target_name
       fmodels.fmodel_xray().update(target_name = "ls_wunit_k1")
       tools.split_u(fmodels.fmodel_xray().xray_structure, tls_selections, offset)
       self.tls_refinement_manager = tools.tls_refinement(
          fmodel                      = fmodels.fmodel_xray(),
          model                       = model,
          selections                  = tls_selections,
          selections_1d               = tls_sel_st,
          refine_T                    = tls_params.refine_T,
          refine_L                    = tls_params.refine_L,
          refine_S                    = tls_params.refine_S,
          number_of_macro_cycles      = tls_params.number_of_macro_cycles,
          max_number_of_iterations    = tls_params.max_number_of_iterations,
          start_tls_value             = tls_params.start_tls_value,
          run_finite_differences_test = tls_params.run_finite_differences_test,
          eps                         = tls_params.eps,
          out                         = log,
          macro_cycle = macro_cycle,
          verbose = tls_params.verbose)
       fmodels.fmodel_xray().update(target_name = current_target_name)
       fmodels.update_xray_structure(
            xray_structure = self.tls_refinement_manager.fmodel.xray_structure,
            update_f_calc  = True)
       model.set_xray_structure(fmodels.fmodel_xray().xray_structure)

    if(refine_adp_individual):
       individual = refine_adp(
         model                 = model,
         fmodels               = fmodels,
         target_weights        = target_weights,
         individual_adp_params = individual_adp_params,
         adp_restraints_params = adp_restraints_params,
         h_params              = h_params,
         log                   = log,
         all_params            = all_params,
         nproc                 = nproc,
         weight_scale_start    = adp_weight_scale_start,
         weight_scale_confirmed = adp_weight_scale_confirmed)
       self.adp_weight_scale = individual.weight_scale
       self.adp_weight_scale_confirmed = individual.weight_scale_confirmed

    if(refine_adp_group):
      print_statistics.make_sub_header(
        text= "group isotropic ADP refinement", out = log)
      group_b_manager = mmtbx.refinement.group.manager(
        fmodel                   = fmodels.fmodel_xray(),
        selections               = group_adp_selections,
        convergence_test         = group_adp_params.convergence_test,
        max_number_of_iterations = group_adp_params.max_number_of_iterations,
        number_of_macro_cycles   = group_adp_params.number_of_macro_cycles,
        run_finite_differences_test = group_adp_params.run_finite_differences_test,
        use_restraints           = group_adp_params.use_restraints,
        restraints_weight        = group_adp_params.restraints_weight,
        refine_adp               = True,
        log                      = log)
    time_adp_refinement_py += timer.elapsed()

class refine_adp(object):

  # Search for the ADP weight (optimize_adp_weight): the weight is
  # weight_scale * wxu, with wxu from mmtbx.refinement.weights. The scales
  # tried first are the starting one and those weight_search_step times
  # smaller and larger. While the smallest or the largest scale tried gives
  # R-free lower than all others by more than weight_search_r_free_eps (%),
  # the next scale in that direction is tried. No scale outside
  # weight_search_scale_min .. weight_search_scale_max is tried. Of the
  # scales that give R-free within weight_search_r_free_eps of the best, the
  # starting one is used if it is one of them (so that the result does not
  # drift from one search to the next where R-free does not depend on the
  # scale), otherwise the smallest one (the tightest restraints).
  # The search starts from the scale found by the previous search
  # (weight_scale_start) if any. If none: at resolution of
  # mmtbx.refinement.weights.weight_search_d_min_limit and better the data
  # define ADP well and the
  # best scale is typically 16 to 64, so the search starts from
  # weight_search_scale_start_high_resolution, otherwise from 1.
  # A search that returns the scale it started from confirms that scale
  # (weight_scale_confirmed). If the search is on by Auto, it is not repeated
  # for a confirmed scale (weight_scale_start with
  # weight_scale_confirmed=True): the scale is used as it is, in one
  # refinement. With optimize_adp_weight=True the search is always done.
  # optimize_adp_weight=Auto: the search is done at that resolution and
  # better, unless the weight is set by the user (fix_wxu, or wxu_scale or
  # wu other than 1), see mmtbx.refinement.weights.weight_search_requested.
  weight_search_step = 4.
  weight_search_r_free_eps = 0.02
  weight_search_scale_min = 1./64
  weight_search_scale_max = 256.
  weight_search_scale_start_high_resolution = 16.

  def __init__(
            self,
            model,
            fmodels,
            target_weights,
            individual_adp_params,
            adp_restraints_params,
            h_params,
            log,
            all_params,
            nproc=None,
            weight_scale_start=None,
            weight_scale_confirmed=False):
    adopt_init_args(self, locals())
    d_min = fmodels.fmodel_xray().f_obs().d_min()
    # Scale found by the weight search (None if there was no search), and
    # whether it is confirmed: see the comment at the top of the class
    self.weight_scale = None
    self.weight_scale_confirmed = False
    optimize_adp_weight = self.weight_search_requested(
      twp = self.target_weights.twp, d_min = d_min)
    # initialize with defaults...
    if(self.fmodels.fmodel_xray().f_obs().d_min()<3): # This logic is only good for high_res
      if(target_weights is not None):
        import mmtbx.refinement.weights_params
        wcp = mmtbx.refinement.weights_params.tw_customizations_params.extract()
        for w_s_c in wcp.weight_selection_criteria:
          if(d_min >= w_s_c.d_min and d_min < w_s_c.d_max):
            r_free_range_width = w_s_c.r_free_range_width
            r_free_r_work_gap = w_s_c.r_free_minus_r_work
            mean_diff_b_iso_bonded_fraction = w_s_c.mean_diff_b_iso_bonded_fraction
            min_diff_b_iso_bonded = w_s_c.min_diff_b_iso_bonded
            break
        # ...then customize
        wsc = all_params.target_weights.weight_selection_criteria
        if(wsc.r_free_minus_r_work is not None):
          r_free_r_work_gap = wsc.r_free_minus_r_work
        if(wsc.r_free_range_width is not None):
          r_free_range_width = wsc.r_free_range_width
        if(wsc.mean_diff_b_iso_bonded_fraction is not None):
          mean_diff_b_iso_bonded_fraction = wsc.mean_diff_b_iso_bonded_fraction
        if(wsc.min_diff_b_iso_bonded is not None):
          min_diff_b_iso_bonded = wsc.min_diff_b_iso_bonded
    else: # Worse than 3A: better yet ad hoc criteria.
      r_free_r_work_gap = 6
      r_free_range_width = 1.5
      mean_diff_b_iso_bonded_fraction = 0.2
      min_diff_b_iso_bonded = 20
    #
    print_statistics.make_sub_header(text="Individual ADP refinement", out = log)
    assert fmodels.fmodel_xray().xray_structure is model.get_xray_structure()
    #
    fmodels.create_target_functors()
    assert approx_equal(self.fmodels.fmodel_xray().target_w(),
      self.fmodels.target_functor_result_xray(
        compute_gradients=False).target_work())
    if(self.target_weights is not None):
      fmth ="    R-FACTORS      <Bi-Bj>  <B>   WEIGHT       TARGETS"
      print(fmth, file=self.log)
      print(" work  free  delta                           data restr", file=self.log)
    else:
      print("Unresrained refinement...", file=self.log)
    self.save_scatterers = self.fmodels.fmodel_xray().xray_structure.\
        deep_copy_scatterers().scatterers()
    wx = None
    if(self.target_weights is not None):
      default_weight = self.target_weights.adp_weights_result.wx*\
          self.target_weights.adp_weights_result.wx_scale
      wx = self.target_weights.adp_weights_result.wx
      # no data term (wxu_scale=0): nothing to search for
      if(wx <= 0): optimize_adp_weight = False
      if(optimize_adp_weight):
        self.wx_scale = 1
      else:
        self.wx_scale = self.target_weights.adp_weights_result.wx_scale
    else:
      default_weight = 1
      optimize_adp_weight = False
      wx = 1
      self.wx_scale = 1
    self.show(weight=default_weight)
    if nproc is None:
      nproc =  all_params.main.nproc
    accepted_result = None
    w_best = None
    if(optimize_adp_weight and weight_scale_confirmed and
       weight_scale_start is not None and
       self.target_weights.twp.optimize_adp_weight is not True):
      print("ADP weight search is not repeated: scale %g was confirmed by"
        " the previous search"%weight_scale_start, file=self.log)
      weight = wx*weight_scale_start
      trial_results = self.try_weights(weights=[weight], nproc=nproc,
        parallel=False)
      if(trial_results[0] is not None):
        w_best = weight
        self.weight_scale_confirmed = True
    elif(optimize_adp_weight):
      delta_b_target = max(min_diff_b_iso_bonded, flex.mean(self.fmodels.
        fmodel_xray().xray_structure.extract_u_iso_or_u_equiv()*
          adptbx.u_as_b(1))*mean_diff_b_iso_bonded_fraction)
      trial_results, w_best = self.weight_search(
        wx                 = wx,
        scale_start        = weight_scale_start,
        d_min              = d_min,
        r_free_r_work_gap  = r_free_r_work_gap,
        r_free_range_width = r_free_range_width,
        delta_b_target     = delta_b_target,
        nproc              = nproc,
        parallel           = (nproc is Auto) or (nproc > 1))
      if(w_best is not None):
        scale_first = self.first_trial_scales(
          scale_start = weight_scale_start, d_min = d_min)[0]
        # (the first search of a run does not confirm: it starts from a
        # default scale, and may be made before the model is refined)
        self.weight_scale_confirmed = weight_scale_start is not None and \
          abs(w_best/wx-scale_first) <= 1.e-6*scale_first
    else:
      trial_results = self.try_weights(weights=[wx], nproc=nproc,
        parallel=False)
    if(w_best is not None):
      self.weight_scale = w_best/wx
      print("Best ADP weight: %8.3f"%w_best, file=self.log)
      #
      self.target_weights.adp_weights_result.wx = w_best
      self.target_weights.adp_weights_result.wx_scale = 1
      best_u_star = None
      best_u_iso = None
      for result in trial_results :
        if(result is not None and result.r_work is not None and
           abs(result.weight-w_best)<=1.e-6*w_best):
          best_u_star = result.u_star
          best_u_iso = result.u_iso
          accepted_result = result
          break
      if(best_u_iso is None) : # XXX this probably shouldn't happen...
        self.fmodels.fmodel_xray().xray_structure.replace_scatterers(
          self.save_scatterers.deep_copy())
      else :
        assert (best_u_star is not None)
        xrs = self.fmodels.fmodel_xray().xray_structure
        xrs.set_u_iso(values=best_u_iso)
        xrs.scatterers().set_u_star(best_u_star)
        new_u_iso = xrs.scatterers().extract_u_iso()
        assert (new_u_iso.all_eq(best_u_iso))
      self.fmodels.update_xray_structure(
        xray_structure = self.fmodels.fmodel_xray().xray_structure,
        update_f_calc  = True)
      print("Accepted refinement result:", file=self.log)
      # reset alpha/beta parameters - if this is not done, the assertion
      # below will fail
      fmodels.create_target_functors()
      if(self.fmodels.fmodel_neutron() is None):
        assert approx_equal(self.fmodels.fmodel_xray().r_work()*100,
          accepted_result.r_work, eps=0.001)
        # this needs to be done again again, just in case
        fmodels.create_target_functors()
      self.show(weight=w_best)
    if(accepted_result is None):
      for result in trial_results:
        if(result is not None):
          accepted_result = result
          break
    self._show_n_iterations(accepted_result)
    self.fmodels.fmodel_xray().xray_structure.tidy_us()
    self.fmodels.update_xray_structure(
      xray_structure = self.fmodels.fmodel_xray().xray_structure,
      update_f_calc  = True)
    fmodels.create_target_functors()
    assert approx_equal(self.fmodels.fmodel_xray().target_w(),
       self.fmodels.target_functor_result_xray(
         compute_gradients=False).target_work())
    self.model.set_xray_structure(self.fmodels.fmodel_xray().xray_structure)

  def weight_search(self, wx, scale_start, d_min, r_free_r_work_gap,
        r_free_range_width, delta_b_target, nproc, parallel):
    """
    The weight search: see the comment at the top of the class. wx: weight
    that the scales multiply. Returns results of all trials and the weight
    chosen (None if no trial gave a result).
    """
    log = self.log
    scales = self.first_trial_scales(scale_start = scale_start, d_min = d_min)
    weight_start = wx*scales[0]
    weights = [wx*scale for scale in scales]
    results = self.try_weights(weights=weights, nproc=nproc,
      parallel=parallel)
    while True:
      weight = self.next_trial_weight(results=results, tried=weights, wx=wx)
      if(weight is None): break
      weights.append(weight)
      results.extend(self.try_weights(weights=[weight], nproc=nproc,
        parallel=False, print_stats=not parallel))
    rw     = flex.double()
    rf     = flex.double()
    rfrw   = flex.double()
    deltab = flex.double()
    w      = flex.double()
    for result in results:
      if(result is not None) and (result.r_work is not None):
        if(parallel):
          result.show(out=log)
        rw     .append(result.r_work)
        rf     .append(result.r_free)
        rfrw   .append(result.r_gap)
        deltab .append(result.delta_b)
        w      .append(result.weight)
    if(rw.size() == 0): return results, None
    # filter by rfree-rwork: the upper limit only, a model with R-free below
    # R-work is not rejected for that
    rw,rf,rfrw,deltab,w = self.score(rw=rw,rf=rf,rfrw=rfrw,deltab=deltab,w=w,
      score_target=rfrw,score_target_value=r_free_r_work_gap,
      secondary_target=deltab, positive_only=False)
    # filter by rfree
    r_free_range_width = max(r_free_range_width,
      self.weight_search_r_free_eps)
    rw,rf,rfrw,deltab,w = self.score(rw=rw,rf=rf,rfrw=rfrw,deltab=deltab,w=w,
      score_target=rf,score_target_value=flex.min(rf)+r_free_range_width)
    # filter by <Bi-Bj>
    print("  max suggested <Bi-Bj> for this run: %7.2f"%delta_b_target, file=log)
    print("  max allowed Rfree-Rwork gap: %5.1f"%r_free_r_work_gap, file=log)
    print("  range of equivalent Rfree: %5.2f"%r_free_range_width, file=log)
    rw,rf,rfrw,deltab,w = self.score(rw=rw,rf=rf,rfrw=rfrw,deltab=deltab,w=w,
      score_target=deltab,score_target_value=delta_b_target)
    i_best = self.preferred_trial(
      weights = w, r_frees = rf, weight_start = weight_start)
    return results, w[i_best]

  def try_weights(self, weights, nproc, parallel, print_stats=True):
    if(parallel):
      from libtbx import easy_mp
      stdout_and_results = easy_mp.pool_map(
        processes=nproc,
        fixed_func=self.try_weight,
        args=weights,
        func_wrapper="buffer_stdout_stderr") # XXX safer for phenix GUI
      return [ r for so, r in stdout_and_results ]
    return [self.try_weight(weight, print_stats=print_stats)
      for weight in weights]

  def weight_search_requested(self, twp, d_min):
    """
    True if ADP weight is to be searched for (see the comment at the top of
    the class); twp: target_weights parameters.
    """
    from mmtbx.refinement import weights
    return weights.weight_search_requested(
      value         = twp.optimize_adp_weight,
      d_min         = d_min,
      weight_is_set = twp.fix_wxu is not None or twp.wxu_scale != 1 or
                      twp.wu != 1)

  def first_trial_scales(self, scale_start, d_min):
    """
    Scales the weight search tries first, the starting one first (see the
    comment at the top of the class).
    """
    scale = scale_start
    if(scale is None):
      scale = 1.
      from mmtbx.refinement import weights
      if(d_min <= weights.weight_search_d_min_limit):
        scale = self.weight_search_scale_start_high_resolution
    s_min, s_max = self.weight_search_scale_min, self.weight_search_scale_max
    scale = min(max(scale, s_min), s_max)
    result = [scale]
    for s in [scale/self.weight_search_step, scale*self.weight_search_step]:
      if(s >= s_min*(1-1.e-6) and s <= s_max*(1+1.e-6)): result.append(s)
    return result

  def preferred_trial(self, weights, r_frees, weight_start):
    """
    Index of the trial to use, of those left by the selection criteria: see
    the comment at the top of the class.
    """
    r_free_max = min(r_frees)+self.weight_search_r_free_eps
    equivalent = [i for i in range(len(r_frees)) if r_frees[i] < r_free_max]
    for i in equivalent:
      if(abs(weights[i]-weight_start) <= 1.e-6*weight_start): return i
    return min(equivalent, key=lambda i: weights[i])

  def next_trial_weight(self, results, tried, wx):
    """
    The next weight to try in the weight search (see the comment at the top
    of the class), or None if the search is over.
    """
    ok = [r for r in results if r is not None and r.r_work is not None]
    if(len(ok) < 2): return None
    ok.sort(key=lambda r: r.weight)
    eps = self.weight_search_r_free_eps
    weight = None
    if(ok[-1].r_free < min([r.r_free for r in ok[:-1]])-eps):
      weight = ok[-1].weight*self.weight_search_step
    elif(ok[0].r_free < min([r.r_free for r in ok[1:]])-eps):
      weight = ok[0].weight/self.weight_search_step
    if(weight is None): return None
    tol = 1.e-6
    if(weight < wx*self.weight_search_scale_min*(1-tol) or
       weight > wx*self.weight_search_scale_max*(1+tol)): return None
    for t in tried:
      if(abs(weight-t) <= tol*t): return None
    return weight

  # XXX parallelized
  def try_weight(self, weight, print_stats=False):
    if(self.target_weights is not None):
      self.fmodels.fmodel_xray().xray_structure.replace_scatterers(
        self.save_scatterers.deep_copy())
      self.fmodels.update_xray_structure(
        xray_structure = self.fmodels.fmodel_xray().xray_structure,
        update_f_calc  = True)
      self.target_weights.adp_weights_result.wx = weight
      self.target_weights.adp_weights_result.wx_scale = self.wx_scale
    n_iterations, n_fun = self.minimize()
    wt = weight*self.wx_scale
    result = self.show(weight=wt, print_stats=print_stats,
      n_iterations=n_iterations, n_fun=n_fun)
    return result

  def show(self, weight = None, prefix = "", show_neutron=True,
      print_stats=True, n_iterations=None, n_fun=None):
    deltab = self.model.rms_b_iso_or_b_equiv_bonded()
    r_work = self.fmodels.fmodel_xray().r_work()*100.
    r_free = self.fmodels.fmodel_xray().r_free()*100.
    mean_b = flex.mean(
      self.model.get_xray_structure().extract_u_iso_or_u_equiv())*adptbx.u_as_b(1)
    if(deltab is None):
      print("  r_work=%5.2f r_free=%5.2f"%(r_work, r_free), file=self.log)
      return None
    neutron_r_work = neutron_r_free = None
    if (show_neutron) and (self.fmodels.fmodel_neutron() is not None):
      neutron_r_work = self.fmodels.fmodel_neutron().r_work()*100.
      neutron_r_free = self.fmodels.fmodel_neutron().r_free()*100.
    xrs = self.fmodels.fmodel_xray().xray_structure
    result = weight_result(
      r_work=r_work,
      r_free=r_free,
      delta_b=deltab,
      mean_b=mean_b,
      weight=weight,
      xray_target=self.fmodels.fmodel_xray().target_w(),
      neutron_r_work=neutron_r_work,
      neutron_r_free=neutron_r_free,
      u_star=xrs.scatterers().extract_u_star(),
      u_iso=xrs.scatterers().extract_u_iso(),
      n_iterations=n_iterations,
      n_fun=n_fun)
    if (print_stats):
      result.show(out=self.log)
    return result

  def score(self, rw, rf, rfrw, deltab, w, score_target, score_target_value,
            secondary_target=None, positive_only=True):
    sel  = score_target < score_target_value
    if(positive_only): sel &= score_target > 0
    if(sel.count(True)>0):
      rw,rf,rfrw,deltab,w = self.select(
        rw=rw,rf=rf,rfrw=rfrw,deltab=deltab,w=w, sel=sel)
    else:
      if(secondary_target is None):
        sel = flex.sort_permutation(score_target)
      else:
        sel = flex.sort_permutation(secondary_target)
      rw,rf,rfrw,deltab,w = self.select(
        rw=rw,rf=rf,rfrw=rfrw,deltab=deltab,w=w, sel=sel)
      #
      rw     = flex.double([rw    [0]])
      rf     = flex.double([rf    [0]])
      rfrw   = flex.double([rfrw  [0]])
      deltab = flex.double([deltab[0]])
      w      = flex.double([w     [0]])
    return rw, rf, rfrw, deltab, w

  def select(self, rw, rf, rfrw, deltab, w, sel):
    rw     = rw    .select(sel)
    rf     = rf    .select(sel)
    rfrw   = rfrw  .select(sel)
    deltab = deltab.select(sel)
    w      = w     .select(sel)
    return rw, rf, rfrw, deltab, w

  def _show_n_iterations(self, result):
    # Number of ADP-refinement minimizer iterations for the accepted weight.
    # Reported in the main process (after weight selection) so it survives the
    # weight-optimization + nproc>1 path, where minimizations run in pool_map
    # workers whose stdout is discarded.
    if(result is None): return
    import mmtbx.refinement
    mmtbx.refinement.show_number_of_minimizer_iterations(
      n_iterations = getattr(result, "n_iterations", None),
      n_fun        = getattr(result, "n_fun", None),
      log          = self.log)

  def minimize(self):
    utils.assert_xray_structures_equal(
      x1 = self.fmodels.fmodel_xray().xray_structure,
      x2 = self.model.get_xray_structure())
    self.model.set_refine_individual_adp()
    minimized = self.run_lbfgs()
    self.model.set_xray_structure(self.fmodels.fmodel_xray().xray_structure)
    #assert minimized.xray_structure is self.model.get_xray_structure()
    #utils.assert_xray_structures_equal(
    #  x1 = minimized.xray_structure,
    #  x2 = self.model.get_xray_structure())
    n_iterations, n_fun = None, None
    mm = getattr(minimized, "minimizer", None)
    if(mm is not None):
      n_iterations, n_fun = mm.iter(), mm.nfun()
    return n_iterations, n_fun

  def run_lbfgs(self):
    if(not self.model.ncs_constraints_present() or
       not self.all_params.ncs.constraints.apply_to_adp):
      lbfgs_termination_params = scitbx.lbfgs.termination_parameters(
        max_iterations = self.individual_adp_params.iso.max_number_of_iterations)
      is_neutron_scat_table = False
      if(self.all_params.main.scattering_table == "neutron"):
        is_neutron_scat_table = True
      minimized = minimization.lbfgs(
        restraints_manager       = self.model.restraints_manager,
        fmodels                  = self.fmodels,
        model                    = self.model,
        refine_adp               = True,
        is_neutron_scat_table    = is_neutron_scat_table,
        lbfgs_termination_params = lbfgs_termination_params,
        iso_restraints           = self.adp_restraints_params.iso,
        verbose                  = 0,
        target_weights           = self.target_weights,
        h_params                 = self.h_params)
    elif(self.all_params.ncs.constraints.apply_to_coordinates):
      fmodel = self.fmodels.fmodel_xray()
      # update NCS groups
      import mmtbx.ncs.ncs_utils as nu
      nu.get_list_of_best_ncs_copy_map_correlation(
        ncs_groups = self.model.get_ncs_groups(),
        fmodel     = fmodel)
      assert "individual_adp" in self.all_params.refine.strategy
      minimized = minimization.run_constrained(
        model         = self.model,
        fmodel        = fmodel,
        target_weight = self.target_weights.xyz_weights_result.wx,
        log           = self.log,
        params        = self.all_params,
        refine_u_iso  = True,
        prefix        = "NCS constrained ADP refinement").minimized
      self.model.set_xray_structure(fmodel.xray_structure)
    else: raise RuntimeError("Bad ncs options.")
    return minimized

class weight_result(object):
  def __init__(self, r_work, r_free, delta_b, mean_b, weight, xray_target,
      neutron_r_work, neutron_r_free, u_star, u_iso,
      n_iterations=None, n_fun=None):
    adopt_init_args(self, locals())
    self.r_gap = r_free - r_work

  def show(self, out, prefix=""):
    if (out is None) : return
    if(len(prefix.strip())>0): prefix += " "
    format = prefix+"%5.2f %5.2f %6.2f %6.3f  %6.3f %6.3f   %6.3f"
    print(format % (self.r_work, self.r_free, self.r_gap, self.delta_b,
      self.mean_b, self.weight, self.xray_target), file=out)
    if (self.neutron_r_work is not None):
      print("", file=out)
      print("Neutron data: r_work=%5.2f r_free=%5.2f"%(
        self.neutron_r_work, self.neutron_r_free), file=out)
