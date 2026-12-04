# Preliminary H_0 experiment for the one-type refinements of B (isotropic
# ADP, variable u_iso) and occupancy q, the companion of h0_xyz.py:
#
#   B only:  mmtbx/refinement/wrappers.py simple_fsr, its _refine_adp step
#            (L-BFGS-B on u_iso of all atoms, harness data weight, bounds
#            B in [1, 200]); xyz kept at the truth, B shaken in the start
#            model; 3 macro-cycles of 25 iterations as in the test.
#   q only:  the occupancy step of wrappers.unrestrained_qbr_fsr (L-BFGS-B
#            on q of a selection, no data weight, bounds [0.004, 1],
#            50 iterations, 3 macro-cycles), run here as its own loop;
#            xyz and B kept at the truth, q of the selection shaken to
#            random values in [0, 1) (shake_occupancies), truth q = 1.
#
# Variants as in h0_xyz.py (lbfgsb, lbfgs, lbfgsb_scaled, lbfgs_scaled,
# lbfgs_once, lbfgs_always, optional floormax variants); the curvature is
# the phase-averaged Gauss-Newton diagonal of the weighted target, derivation
# document eq. 42, B and q parts, in the units of the refined variable:
#   H_uu(j) = sum_h hbar_h |k_eff dF_j/du|^2,  dF_j/du = -2 pi^2 s^2 F_j
#   H_qq(j) = sum_h hbar_h |k_eff F_j / q_j|^2
# with hbar from h0_xyz.reflection_scalars (LS: w k^2 / 2 w k^2 centric;
# ML: w a^2/sigma). The observed ("exact") diagonal is computed as well
# (t2, t1 terms; for q the second derivative of F vanishes) and both are
# checked against a central finite difference of the harness gradient.
#
# Run with <root>/build/bin/libtbx.python h0_bq.py [d_min] [--b] [--q]
# [--b-spread] [--bshake=<A^2>] [--qsel=waters|all] [--no-conv-test]
# [--floormax] [--checks-only] [--direct] from an empty scratch directory;
# writes h0_b_d<d_min><tag>.{out,json} and h0_q_d<d_min><tag>.{out,json}
# next to this file (the .out is the stdout, redirect it). Without --b or
# --q both experiments run. --b-spread uses the wide B distribution of
# h0_xyz.b_classes as the truth (mc 10, sc 40..80, wat 80..120), otherwise
# the uniform B = 20 of the test. --bshake is the half-width of the
# uniform additive B shake of the start model (default 10 A^2, the
# magnitude of the test's shake_adp). --qsel selects the atoms whose q is
# refined (waters, as in the production call from ordered_solvent, or all
# atoms). --no-conv-test as in h0_xyz.py.
import sys, math, json, time, random
import numpy as np
import iotbx.pdb
import mmtbx.model
import mmtbx.refinement.refinement_flags
import mmtbx.refinement.data
import mmtbx.refinement.restraints
from scitbx.array_family import flex
from scitbx import minimizers
from libtbx.utils import null_out
from libtbx import group_args
from cctbx import adptbx
from mmtbx.refinement import wrappers, calculators

from mmtbx.refinement.curvature_experiments.prelim import h0_xyz as X

VARIANTS = list(X.VARIANTS)
TARGETS = list(X.TARGETS)
NO_CONV_TEST = False
CHECKS_ONLY = False
Q_MIN, Q_MAX = 0.004, 1.0       # unrestrained_qbr_fsr as called by ordered_solvent
Q_MAX_ITERATIONS = 50           # unrestrained_qbr_fsr default
Q_MACRO_CYCLES = 3              # unrestrained_qbr_fsr default
B_ERR_THRESHOLDS = (5., 2., 1., 0.5)      # A^2
Q_ERR_THRESHOLDS = (0.2, 0.1, 0.05, 0.02)

def rms(d):
  if d.size() == 0:
    return float("nan")
  return math.sqrt(flex.mean(d * d))

# ---------------------------------------------------------------------------
# curvature diagonals for one scalar parameter per atom

def curvature_diagonals(fmodel, target_name, alpha_beta, selection, param):
  """GN and observed Hessian diagonals of the unweighted data target with
  respect to u_iso (param "u") or occupancy (param "q"), numpy arrays of
  length n_atoms; entries of unselected atoms are set to the median of the
  selected ones (they are fixed by their bounds and never used)."""
  rs = X.reflection_scalars(fmodel, target_name, alpha_beta)
  xrs = fmodel.xray_structure
  deriv = X.atom_derivatives(xrs, fmodel.f_model().indices())
  n = xrs.scatterers().size()
  gn = np.zeros(n)
  exact = np.zeros(n)
  tan = np.where(rs.fm_abs > 0, rs.t1 / np.where(rs.fm_abs > 0, rs.fm_abs, 1), 0)
  isel = list(selection.iselection())
  for i in isel:
    Fj, D, S2 = deriv(i)
    Fj = Fj * rs.k_eff
    if param == "u":
      c = -2 * np.pi ** 2 * deriv.s2
      Dp = c * Fj
      S2p = c * c * Fj
    else:
      q = max(xrs.scatterers()[i].occupancy, 1.e-6)
      Dp = Fj / q
      S2p = np.zeros_like(Fj)
    gn[i] = np.sum(rs.hbar * np.abs(Dp) ** 2)
    Dpp = Dp * rs.phase
    exact[i] = np.sum(rs.t2 * Dpp.real ** 2 + tan * Dpp.imag ** 2
                      + rs.t1 * (S2p * rs.phase).real)
  fill = np.median(gn[isel])
  unsel = np.ones(n, dtype=bool)
  unsel[isel] = False
  gn[unsel] = fill
  exact[unsel] = fill
  return gn, exact, rs.info

def compare_diagonals(label, fd, gn, exact, weight, info, r_work, selection):
  sel = np.array(selection)
  fd, gn, exact = fd[sel], gn[sel], exact[sel]
  print("  FD check at %s (r_work %.4f, %s, data weight wx=%.4g, %d atoms)" % (
    label, r_work, info, weight, sel.sum()))
  if np.abs(fd).max() == 0:
    print("    FD diagonal is identically zero: degenerate target; skipped")
    return
  print("    weighted GN diagonal: min %.4g max %.4g  max/min %.1f" % (
    gn.min(), gn.max(), gn.max() / gn.min()))
  print("    FD diagonal: %d of %d entries <= 0" % ((fd <= 0).sum(), fd.size))
  X.ratio_stats("FD / exact", fd, exact)
  X.ratio_stats("GN / exact", gn, exact)
  X.ratio_stats("FD / GN", fd, gn)

# ---------------------------------------------------------------------------
# variant plumbing shared by the two harnesses

def variant_calculator(inner, tr, variant, gn):
  """traced_calculator for the variant; gn is the weighted GN diagonal
  (numpy, length of x) or None for the scalar variants. Returns
  (calculator, mode, diag_mode)."""
  base, floor, floor_ref = X.parse_variant(variant)
  scale = None
  inverse_diag = None
  diag_mode = None
  if base in ("lbfgsb_scaled", "lbfgs_scaled", "lbfgs_once", "lbfgs_always"):
    assert gn is not None and gn.min() > 0
    if floor is not None:
      ref = np.median(gn) if floor_ref == "median" else gn.max()
      gn = np.maximum(gn, floor * ref)
  if base in ("lbfgsb_scaled", "lbfgs_scaled"):
    gm = math.exp(np.mean(np.log(gn)))
    scale = flex.double(np.sqrt(gn / gm).tolist())
  if base in ("lbfgs_once", "lbfgs_always"):
    inverse_diag = flex.double((1.0 / gn).tolist())
    diag_mode = base.split("_")[1]
  mode = "lbfgsb" if base.startswith("lbfgsb") else "lbfgs"
  calc = X.traced_calculator(inner, trace=tr, scale=scale,
                             inverse_diag=inverse_diag)
  return calc, mode, diag_mode

def needs_curvature(variant):
  base = X.parse_variant(variant)[0]
  return base in ("lbfgsb_scaled", "lbfgs_scaled", "lbfgs_once", "lbfgs_always")

# (variant, kind) of every run the core ended on a line-search error;
# "rounding" is the normal end of an unbounded run, the others are failures
LINE_SEARCH_STOPS = []

def stop_kind(error):
  s = str(error)
  if "Rounding errors" in s: return "rounding"
  if "maxfev" in s: return "maxfev"
  if "xtol" in s: return "xtol"
  if "lower bound" in s or "upper bound" in s: return "bound"
  return s

def minimise(calc, max_iterations, mode, diag_mode, variant):
  if NO_CONV_TEST and mode == "lbfgsb":
    X.run_lbfgsb_no_conv(calc, max_iterations)
    return
  # plain L-BFGS has no bounds: with an inverse-curvature H_0 a nearly
  # invisible atom can be sent to u < 0 or q >> 1 and the line search then
  # fails (maxfev); keep the last accepted x as the harness's lbfgsb path
  # does, and count the events
  import scitbx.lbfgs
  eh = scitbx.lbfgs.exception_handling_parameters(
    ignore_line_search_failed_rounding_errors=True,
    ignore_line_search_failed_step_at_lower_bound=True,
    ignore_line_search_failed_step_at_upper_bound=True,
    ignore_line_search_failed_maxfev=True,
    ignore_line_search_failed_xtol=True)
  m = minimizers.lbfgs(
    calculator                = calc,
    max_iterations            = max_iterations,
    min_iterations            = max_iterations if NO_CONV_TEST else 0,
    mode                      = mode,
    diag_mode                 = diag_mode,
    exception_handling_params = eh)
  # with the ignore flags above the wrapper never raises: the core records
  # the failure on the returned object and stops at the best x seen
  error = getattr(m.minimizer, "error", None)
  if error is not None:
    kind = stop_kind(error)
    LINE_SEARCH_STOPS.append((variant, kind))
    if kind != "rounding":
      print("  %s %s stopped: %s" % (variant, mode, error))

class param_trace(object):
  """Per-evaluation trace of r_work and of the RMS error of one scalar
  parameter per atom against the truth, over the refined selection and
  per B class."""

  def __init__(self, fmodel, truth, extract, selection, classes):
    self.fmodel = fmodel
    self.truth = truth
    self.extract = extract
    self.selection = selection
    self.classes = {}
    for name, sel in classes.items():
      both = sel & selection
      if both.count(True) > 0:
        self.classes[name] = both
    self.rows = []
    self.n_eval_total = 0
    self.macro_cycle = 0

  def errors(self):
    """err: RMS error over the selection; err_c: the same after removing
    the mean error over the selection (a common B offset or q factor is
    absorbed by the overall scale that update_all_scales refits, so it is
    a null direction of the data target); per class: mean removed."""
    d = self.extract(self.fmodel.xray_structure) - self.truth
    ds = d.select(self.selection)
    mean = flex.mean(ds)
    result = dict(err=rms(ds), err_c=rms(ds - mean), mean=mean,
                  err_max=flex.max(flex.abs(ds - mean)))
    for name, sel in self.classes.items():
      result["err_" + name] = rms(d.select(sel) - mean)
    return result

  def record(self, calc):
    self.n_eval_total += 1
    row = dict(mc=self.macro_cycle, n_eval=self.n_eval_total,
               n_eval_mc=calc.n_eval, t_data=calc.inner.data.target(),
               r_work=self.fmodel.r_work())
    row.update(self.errors())
    self.rows.append(row)

  def record_start(self):
    self.n_eval_total = 0
    row = dict(mc=0, n_eval=0, n_eval_mc=0, t_data=None,
               r_work=self.fmodel.r_work())
    row.update(self.errors())
    self.rows.append(row)

def extract_b(xrs):
  return xrs.extract_u_iso_or_u_equiv() * adptbx.u_as_b(1)

def extract_q(xrs):
  return xrs.scatterers().extract_occupancies()

# ---------------------------------------------------------------------------
# B only: simple_fsr with a pluggable ADP minimiser, xyz untouched

class fsr_b(wrappers.simple_fsr):
  def __init__(self, variant, b_true, classes, label, check_only=False, **kw):
    self.variant = variant
    self.b_true = b_true
    self.classes = classes
    self.label = label
    self.check_only = check_only
    self.alpha_beta = None
    self.tr = None
    self.curvature_time = 0.
    super(fsr_b, self).__init__(**kw)
    n = self.fmodel.xray_structure.scatterers().size()
    self.selection = flex.bool(n, True)
    self.tr = param_trace(self.fmodel, truth=b_true, extract=extract_b,
                          selection=self.selection, classes=classes)

  def _check_and_setup(self):
    super(fsr_b, self)._check_and_setup()
    if self.fmodel.target_name == "ml":
      self.alpha_beta = self.fmodel.alpha_beta()

  def _set_sites_cart(self, sites_cart):
    super(fsr_b, self)._set_sites_cart(sites_cart)
    self.tr.macro_cycle = 0
    self.tr.record_start()

  def _clamp(self):
    """Plain L-BFGS has no bounds; an atom whose u left [u_min, u_max] is
    put back on the bound between macro-cycles (the weight calculation
    shakes the ADPs around their mean and asserts on absurd values).
    Counted in n_clamped; the bounded variants never trigger this."""
    xrs = self.fmodel.xray_structure
    u = xrs.extract_u_iso_or_u_equiv()
    lo, hi = adptbx.b_as_u(self.b_min), adptbx.b_as_u(self.b_max)
    out = (u < lo) | (u > hi)
    n = out.count(True)
    if n == 0:
      return
    self.n_clamped += n
    u.set_selected(u < lo, lo)
    u.set_selected(u > hi, hi)
    xrs.set_u_iso(values=u)
    self.fmodel.update_xray_structure(update_f_calc=True)

  def _macrocycle(self):
    self.n_clamped = 0
    for mc in range(self.macro_cycles):
      self.tr.macro_cycle = mc + 1
      self._clamp()
      self._call(msg="weights   ", func=self._compute_weights)
      self._call(msg="refine adp", func=self._refine_adp)
      self._clamp()
      self.fmodel.update_all_scales(remove_outliers=False)
    if self.n_clamped:
      print("  %s: %d parameter values outside [b_min, b_max] clamped between"
            " macro-cycles" % (self.label, self.n_clamped))

  def weighted_diagonal(self, wx):
    t0 = time.time()
    gn, exact, info = curvature_diagonals(
      self.fmodel, self.fmodel.target_name, self.alpha_beta, self.selection, "u")
    self.curvature_time += time.time() - t0
    return wx * gn, wx * exact, info

  def _refine_adp(self):
    weights = self.weights.adp_weights_result
    wx = weights.wx * weights.wx_scale
    inner = calculators.adp(
      data              = self.data,
      data_weight       = wx,
      restraints_weight = 1,
      restraints        = self.restraints,
      u_min             = adptbx.b_as_u(self.b_min),
      u_max             = adptbx.b_as_u(self.b_max)).calculator()
    if self.check_only:
      gn, exact, info = self.weighted_diagonal(wx)
      fd = X.fd_diagonal(inner, h=1.e-3)
      compare_diagonals(self.label, fd, gn, exact, wx, info,
                        self.fmodel.r_work(), self.selection)
      return
    gn = None
    if needs_curvature(self.variant):
      gn = self.weighted_diagonal(wx)[0]
    calc, mode, diag_mode = variant_calculator(inner, self.tr, self.variant, gn)
    minimise(calc, self.max_iterations, mode, diag_mode, self.variant)

def run_b_variant(data, target_name, variant, i_start, check_only=False,
                  truth_model=False):
  xrs = data.xrs_true if truth_model else data.b_starts[i_start]
  model, fmodel = X.make_model_and_fmodel(data, target_name, xrs)
  label = "%s %s" % (target_name, "true model" if truth_model else variant)
  o = fsr_b(variant=variant, b_true=data.b_true, classes=data.classes,
    label=label, check_only=check_only, model=model, fmodel=fmodel,
    sites_cart_list=[data.truth], refine_xyz=False, refine_adp=True,
    macro_cycles=1 if check_only else 3, log=null_out())
  t0 = time.time()
  o.run()
  return o.tr, time.time() - t0, o.curvature_time

# ---------------------------------------------------------------------------
# q only: the occupancy loop of unrestrained_qbr_fsr with a pluggable
# minimiser

def run_q_variant(data, target_name, variant, i_start, check_only=False,
                  truth_model=False):
  xrs = data.xrs_true if truth_model else data.q_starts[i_start]
  model, fmodel = X.make_model_and_fmodel(data, target_name, xrs)
  n = model.size()
  rf = mmtbx.refinement.refinement_flags.manager(
    individual_sites   = True,
    individual_adp     = True,
    occupancies        = True,
    sites_individual   = flex.bool(n, True),
    adp_individual_iso = flex.bool(n, True),
    s_occupancies      = flex.bool(n, True))
  model.set_refinement_flags(flags=rf)
  alpha_beta = None
  if target_name == "ml":
    alpha_beta = fmodel.alpha_beta()
  dfs = mmtbx.refinement.data.fs(fmodel=fmodel)
  restraints = mmtbx.refinement.restraints.manager(model=model, use_target=False)
  label = "%s %s" % (target_name, "true model" if truth_model else variant)
  tr = param_trace(fmodel, truth=data.q_true, extract=extract_q,
                   selection=data.q_selection, classes=data.classes)
  tr.record_start()
  t0 = time.time()
  curvature_time = 0.
  for mc in range(Q_MACRO_CYCLES):
    tr.macro_cycle = mc + 1
    inner = calculators.occ(
      data       = dfs,
      restraints = restraints,
      selection  = data.q_selection,
      q_min      = Q_MIN,
      q_max      = Q_MAX).calculator()
    gn = None
    if check_only or needs_curvature(variant):
      t1 = time.time()
      gn, exact, info = curvature_diagonals(
        fmodel, target_name, alpha_beta, data.q_selection, "q")
      curvature_time += time.time() - t1
    if check_only:
      fd = X.fd_diagonal(inner, h=1.e-3)
      compare_diagonals(label, fd, gn, exact, 1.0, info, fmodel.r_work(),
                        data.q_selection)
      return tr, 0., curvature_time
    calc, mode, diag_mode = variant_calculator(inner, tr, variant, gn)
    minimise(calc, Q_MAX_ITERATIONS, mode, diag_mode, variant)
  return tr, time.time() - t0, curvature_time

# ---------------------------------------------------------------------------
# data: 1yjp as in the tests, truth with uniform or wide B

def make_data(d_min, b_spread, b_shake, q_sel_name):
  random.seed(0)
  flex.set_random_seed(0)
  pdb_inp = iotbx.pdb.input(source_info=None, lines=X.W.pdb_str)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  model.process(make_restraints=True)
  class_names, classes, b = X.b_classes(model)
  if b_spread:
    model.set_b_iso(values=b)
  xrs = model.get_xray_structure()
  n = xrs.scatterers().size()
  f_obs = abs(xrs.structure_factors(d_min=d_min).f_calc())
  r_free_flags = f_obs.generate_r_free_flags()
  b_true = extract_b(xrs)
  q_true = extract_q(xrs)
  b_starts = []
  for it in range(3):
    x = xrs.deep_copy_scatterers()
    b_new = b_true + (flex.random_double(n) * 2 - 1) * b_shake
    b_new.set_selected(b_new < 2.0, 2.0)
    x.set_b_iso(values=b_new)
    b_starts.append(x)
  if q_sel_name == "waters":
    q_selection = model.selection(string="water")
  else:
    q_selection = flex.bool(n, True)
  q_starts = []
  for it in range(3):
    x = xrs.deep_copy_scatterers()
    x.shake_occupancies(selection=q_selection)
    q_starts.append(x)
  return group_args(truth=xrs.sites_cart(), f_obs=f_obs,
    r_free_flags=r_free_flags, xrs_true=xrs, b_true=b_true, q_true=q_true,
    b_starts=b_starts, q_starts=q_starts, q_selection=q_selection,
    class_names=class_names, classes=classes)

# ---------------------------------------------------------------------------
# reporting

def mean_reach(values):
  got = [v for v in values if v is not None]
  if not got:
    return "   -(0/%d)" % len(values)
  return "%5.1f(%d/%d)" % (np.mean(got), len(got), len(values))

def first_at(rows, key, thr):
  for r in rows:
    if r[key] <= thr:
      return r["n_eval"]
  return None

def report(runs, variants, class_names, unit, thresholds, budget):
  starts_of = dict((v, X.split_starts(runs[v]["rows"])) for v in variants)
  n_starts = len(starts_of[variants[0]])
  classes = [c for c in class_names if "err_" + c in starts_of[variants[0]][0][0]]
  for i_start in range(n_starts):
    s0 = starts_of[variants[0]][i_start][0]
    print("start %d: r_work %.4f, start RMS error %.3f %s, mean removed %.3f"
          " (max %.3f)%s" % (
      i_start, s0["r_work"], s0["err"], unit, s0["err_c"], s0["err_max"],
      "".join("; %s %.3f" % (c, s0["err_" + c]) for c in classes)))
    print("  %-26s %6s %6s %6s %6s %5s %7s %7s | %5s %6s %7s %7s %7s %7s" % (
      "variant", "r@0", "r@5", "r@10", "r@mc1", "n_mc1", "err1", "errc1",
      "n_tot", "r_fin", "errF", "errcF", "meanF", "errmaxF"))
    for v in variants:
      rows = starts_of[v][i_start]
      mc1 = [r for r in rows if r["mc"] <= 1]
      end1 = mc1[-1]
      print("  %-26s %6.4f %6.4f %6.4f %6.4f %5d %7.3f %7.3f | %5d %6.4f %7.3f"
            " %7.3f %7.3f %7.3f" % (
        v, rows[0]["r_work"], X.value_at(mc1, 5)["r_work"],
        X.value_at(mc1, 10)["r_work"], end1["r_work"], end1["n_eval"],
        end1["err"], end1["err_c"], rows[-1]["n_eval"], rows[-1]["r_work"],
        rows[-1]["err"], rows[-1]["err_c"], rows[-1]["mean"], rows[-1]["err_max"]))
    if classes:
      print("  error (mean removed) per B class after 5 / 10 / %d evaluations"
            " of macro-cycle 1 and at the end" % budget)
      print("  %-26s " % "variant" + " | ".join("%-27s" % c for c in classes))
      for v in variants:
        rows = starts_of[v][i_start]
        mc1 = [r for r in rows if r["mc"] <= 1]
        cells = []
        for c in classes:
          k = "err_" + c
          cells.append("%6.3f %6.3f %6.3f %6.3f" % (
            X.value_at(mc1, 5)[k], X.value_at(mc1, 10)[k],
            X.value_at(mc1, budget)[k], rows[-1][k]))
        print("  %-26s " % v + " | ".join(cells))
  print("evaluations to reach an RMS error (mean removed; mean over starts"
        " that reached it, count reached) and mean error at budgets")
  budgets = (5, 10, budget, 2 * budget, 3 * budget)
  print("  %-26s | %s | %s" % ("variant",
    " ".join("err<=%-6g" % t for t in thresholds),
    " ".join("err@%-4d" % b for b in budgets)))
  for v in variants:
    starts = starts_of[v]
    c1 = [mean_reach([first_at(s, "err_c", t) for s in starts]) for t in thresholds]
    c2 = ["%8.3f" % np.mean([X.value_at(s, b)["err_c"] for s in starts])
          for b in budgets]
    print("  %-26s | %s | %s" % (v, " ".join(c1), " ".join(c2)))
  if LINE_SEARCH_STOPS:
    print("  runs ended on a line-search condition, per variant (rounding ="
          " normal end of an unbounded run; any other kind is a failure and"
          " the run kept the best x seen):")
    for v in variants:
      kinds = sorted(set(k for vv, k in LINE_SEARCH_STOPS if vv == v))
      if kinds:
        print("    %-26s %s" % (v, "  ".join(
          "%s x%d" % (k, sum(1 for vv, kk in LINE_SEARCH_STOPS
                              if vv == v and kk == k)) for k in kinds)))
    del LINE_SEARCH_STOPS[:]
  print("  wall time per variant (s), curvature part in brackets:",
        "  ".join("%s %.1f (%.1f)" % (v, runs[v]["time"], runs[v]["curvature_time"])
                  for v in variants))

# ---------------------------------------------------------------------------

def run_experiment(name, data, variants, runner, unit, thresholds, budget,
                   d_min, tag):
  print("=" * 78)
  print("%s: finite-difference checks of the supplied diagonal (h = 1e-3)" % name)
  print("=" * 78)
  for target_name in TARGETS:
    runner(data, target_name, "lbfgsb", 0, check_only=True, truth_model=True)
    runner(data, target_name, "lbfgsb", 0, check_only=True)
  print()
  if CHECKS_ONLY:
    return
  results = {}
  for target_name in TARGETS:
    print("=" * 78)
    print("%s, target %s" % (name, target_name))
    print("=" * 78)
    runs = {}
    for variant in variants:
      rows = []
      t_sum = 0.
      c_sum = 0.
      for i_start in range(3):
        tr, dt, ct = runner(data, target_name, variant, i_start)
        rows.extend(tr.rows)
        t_sum += dt
        c_sum += ct
      runs[variant] = dict(rows=rows, time=t_sum, curvature_time=c_sum)
    results[target_name] = runs
    report(runs, variants, data.class_names, unit, thresholds, budget)
    print()
  out = "h0_%s_d%.1f%s.json" % (name, d_min, tag)
  with open(out, "w") as f:
    json.dump(dict(d_min=d_min, variants=variants, results=results), f, indent=1)
  print("traces written to", out)

def main():
  global NO_CONV_TEST, CHECKS_ONLY
  args = [a for a in sys.argv[1:] if not a.startswith("--")]
  flags = [a for a in sys.argv[1:] if a.startswith("--")]
  d_min = float(args[0]) if args else 1.0
  do_b = "--b" in flags or "--q" not in flags
  do_q = "--q" in flags or "--b" not in flags
  b_spread = "--b-spread" in flags
  b_shake = 10.
  q_sel_name = "waters"
  for f in flags:
    if f.startswith("--bshake="):
      b_shake = float(f.split("=")[1])
    if f.startswith("--qsel="):
      q_sel_name = f.split("=")[1]
  assert q_sel_name in ("waters", "all")
  NO_CONV_TEST = "--no-conv-test" in flags
  CHECKS_ONLY = "--checks-only" in flags
  variants = list(VARIANTS)
  if "--floormax" in flags:
    variants = ["lbfgsb"] + X.FLOORMAX_VARIANTS
  if "--direct" in flags:
    X.SF_ALGORITHM = "direct"
    print("structure factors and gradients by direct summation")
  tag = ""
  if b_spread:
    tag += "_bspread"
  if b_shake != 10.:
    tag += "_bs%g" % b_shake
  if "--floormax" in flags:
    tag += "_floormax"
  if NO_CONV_TEST:
    tag += "_noconv"
  t_all = time.time()
  data = make_data(d_min, b_spread=b_spread, b_shake=b_shake,
                   q_sel_name=q_sel_name)
  n = data.xrs_true.scatterers().size()
  print("variants:", " ".join(variants), "; convergence tests %s" % (
    "disabled" if NO_CONV_TEST else "as in scitbx"))
  print("1yjp, d_min %.2f A: %d reflections, %d free, %d atoms" % (
    d_min, data.f_obs.size(), data.r_free_flags.data().count(True), n))
  print("true B: %s" % (", ".join(
    "%s n=%d B %.0f..%.0f" % (c, data.classes[c].count(True),
      flex.min(data.b_true.select(data.classes[c])),
      flex.max(data.b_true.select(data.classes[c])))
    for c in data.class_names)))
  print("B starts: true B + uniform(-%.0f, %.0f) A^2, floored at 2; start RMS"
        " B error %s" % (b_shake, b_shake, " ".join(
          "%.2f" % rms(extract_b(x) - data.b_true) for x in data.b_starts)))
  print("q starts: %s (%d atoms) shaken to random q in [0, 1); start RMS q"
        " error %s" % (q_sel_name, data.q_selection.count(True), " ".join(
          "%.3f" % rms((extract_q(x) - data.q_true).select(data.q_selection))
          for x in data.q_starts)))
  print("columns: r@n = r_work after n evaluations of the first minimisation;"
        " n_mc1 = evaluations in macro-cycle 1; err1 = RMS error after"
        " macro-cycle 1; n_tot, r_fin, errF, errmaxF: same after all"
        " macro-cycles, errmaxF = largest error")
  print()
  if do_b:
    run_experiment("b", data, variants, run_b_variant, "A^2", B_ERR_THRESHOLDS,
                   26, d_min, tag)
  if do_q:
    run_experiment("q", data, variants, run_q_variant, "", Q_ERR_THRESHOLDS,
                   Q_MAX_ITERATIONS + 1, d_min,
                   tag + ("_qall" if q_sel_name == "all" else ""))
  print("total time %.1f s" % (time.time() - t_all))

if __name__ == "__main__":
  main()
