# Preliminary H_0 experiment: does a phase-averaged Gauss-Newton curvature
# diagonal help the L-BFGS family in the simple xyz refinement of
# mmtbx/refinement/wrappers.py (simple_fsr)?
#
# Setting: the 1yjp harness of mmtbx/regression/tst_mmtbx_refinement_wrappers_1
# (noise-free |Fcalc| to d_min, free flags, three 0.3 A shakes, shaken
# ADPs, 3 macro-cycles), xyz only (refine_adp=False), LS (ls_wunit_k1) and
# ML targets.  Variants per start and target:
#   lbfgsb        current harness: L-BFGS-B with box bounds, scalar H_0
#   lbfgs         plain L-BFGS, scalar H_0 (s'y/y'y)
#   lbfgsb_scaled L-BFGS-B on scaled variables x' = D^{1/2} x (bounds scaled
#                 too), D = GN diagonal of the weighted target
#   lbfgs_scaled  plain L-BFGS on the same scaled variables
#   lbfgs_once    plain L-BFGS, diag_mode="once": H_0 = D^{-1} at iteration 1
#   lbfgs_always  plain L-BFGS, diag_mode="always": H_0 = D^{-1} every iteration
# Before any minimisation the supplied diagonal is compared with a central
# finite difference of the harness's own weighted gradient, at the true
# model and at the first start.
#
# Curvature (derivation document eq. 42, xyz part, Cartesian):
#   H_xx(j) = sum_h hbar_h |dF_h/dx_j|^2,  dF/dx = k_eff(h) dFcalc/dx
#   ML: hbar = w a^2/sigma (a = k alpha, sigma = eps beta k^2, w = 1/N_work)
#   LS: hbar = w k^2 (acentric), 2 w k^2 (centric), w = 1/sum_work Fo^2,
#       k the optimal scale of ls_wunit_k1 (held fixed in the curvature)
# Run with <root>/build/bin/libtbx.python h0_xyz.py [d_min] [--checks-only]
# [--direct] [--b-spread] [--shake=<A>] from any directory; writes
# h0_xyz_d<d_min>[_bspread][_s<shake>].json next to this file. --direct
# computes structure factors and gradients by direct summation (the FD
# check then isolates the model error from the FFT error); --checks-only
# stops after the FD checks. --b-spread replaces the uniform B = 20 of the
# test (shaken once) by a wide distribution kept exact in the start model:
# main chain 10, side chains 40..80, waters 80..120 A^2 (classes mc, sc,
# wat), so that only xyz is wrong. --shake sets the mean shake (default
# 0.3 A as in the test). --no-shake-adp keeps the true B in the start
# model also without --b-spread (tag _exactb). --floor adds the
# FLOOR_VARIANTS: the GN diagonal floored at a fraction of its median
# before use (scaled L-BFGS-B and diag_mode="always"); --floormax runs
# the baseline plus the FLOORMAX_VARIANTS, floored at a fraction of the
# largest entry (the median sits at the side-chain level in the wide-B
# case, so a median floor leaves the waters untouched). --no-conv-test
# disables the minimisers' own convergence tests (L-BFGS traditional
# test via min_iterations = max_iterations; L-BFGS-B factr = pgtol = 0)
# so that every macro-cycle runs to the evaluation budget (tag _noconv).
import sys, math, json, time, random
import numpy as np
import iotbx.pdb
import mmtbx.model
import mmtbx.f_model
import mmtbx.refinement.refinement_flags
from scitbx.array_family import flex
from scitbx import minimizers
from libtbx.utils import null_out
from libtbx import group_args
from cctbx import adptbx
from mmtbx.refinement import wrappers, calculators, curvatures
from mmtbx.regression import tst_mmtbx_refinement_wrappers_1 as W

VARIANTS = ["lbfgsb", "lbfgs", "lbfgsb_scaled", "lbfgs_scaled",
            "lbfgs_once", "lbfgs_always"]
TARGETS = ["ls_wunit_k1", "ml"]
FLOOR_VARIANTS = ["lbfgsb_scaled_floor0.1", "lbfgsb_scaled_floor0.3",
                  "lbfgs_always_floor0.1", "lbfgs_always_floor0.3"]
# floor relative to the largest diagonal entry instead of the median
FLOORMAX_VARIANTS = ["lbfgsb_scaled_floormax0.03", "lbfgsb_scaled_floormax0.1",
                     "lbfgs_always_floormax0.03", "lbfgs_always_floormax0.1"]
NO_CONV_TEST = False

def parse_variant(variant):
  """Base variant, floor fraction (None without a floor) and the reference
  of the floor ("median" or "max")."""
  if "_floormax" in variant:
    base, frac = variant.split("_floormax")
    return base, float(frac), "max"
  if "_floor" in variant:
    base, frac = variant.split("_floor")
    return base, float(frac), "median"
  return variant, None, None

class lbfgsb_evaluator(object):
  def __init__(self, calc):
    self.calc = calc
    self.x = calc.x
  def compute_functional_and_gradients(self):
    self.calc.update(x=self.x)
    return self.x, self.calc.target(), self.calc.gradients()

def run_lbfgsb_no_conv(calc, max_iterations):
  """scitbx.lbfgsb.run with the convergence tests disabled (factr = 0,
  pgtol = 0): stops at the first completed iteration after
  max_iterations evaluations, as the harness's loop does."""
  from scitbx import lbfgsb
  ev = lbfgsb_evaluator(calc)
  m = lbfgsb.minimizer(n=ev.x.size(), l=calc.lower_bound, u=calc.upper_bound,
                       nbd=calc.bound_flags, factr=0., pgtol=0.)
  x, f, g = ev.compute_functional_and_gradients()
  icall = 0
  try:
    while True:
      if m.process(x, f, g):
        x, f, g = ev.compute_functional_and_gradients()
        icall += 1
        continue
      if m.is_terminated():
        break
      if icall > max_iterations:
        break
  except RuntimeError as e:
    # the harness's lbfgsb.run also stops here and keeps the last x
    print("  lbfgsb stopped: %s (after %d evaluations)" % (e, icall))

# ---------------------------------------------------------------------------
# per-atom structure-factor derivatives (direct summation, numpy)

class atom_derivatives(object):
  """F_j(h), dF_j/dx (Cartesian, 3 x n) and the diagonal of d2F_j/dx2 for
  one scatterer, by direct summation over the symmetry copies."""

  def __init__(self, xrs, indices):
    uc = xrs.unit_cell()
    self.xrs = xrs
    self.Fm = np.array(uc.fractionalization_matrix()).reshape(3, 3)
    self.ops = [(np.array(op.r().as_double()).reshape(3, 3),
                 np.array(op.t().as_double())) for op in xrs.space_group()]
    self.H = np.array([list(h) for h in indices], dtype=float)
    d_star_sq = uc.d_star_sq(indices)
    self.s2 = np.array(d_star_sq)
    reg = xrs.scattering_type_registry()
    self.f0 = {}
    for sc in xrs.scatterers():
      t = sc.scattering_type
      if t not in self.f0:
        self.f0[t] = np.array(
          reg.gaussian_not_optional(t).at_d_star_sq(d_star_sq))
    # S[m] = dalpha/dx_cart / (2 pi) for symmetry copy m, shape (3, n)
    self.S = [((self.H @ R) @ self.Fm).T for R, t in self.ops]

  def __call__(self, i):
    sc = self.xrs.scatterers()[i]
    assert not sc.flags.use_u_aniso()
    b = adptbx.u_as_b(sc.u_iso)
    ff = (self.f0[sc.scattering_type] + sc.fp + 1j * sc.fdp) * sc.occupancy \
       * np.exp(-b * self.s2 / 4)
    xf = np.array(sc.site)
    n = self.H.shape[0]
    Fj = np.zeros(n, dtype=complex)
    D = np.zeros((3, n), dtype=complex)
    S2 = np.zeros((3, n), dtype=complex)
    for (R, t), S in zip(self.ops, self.S):
      G = ff * np.exp(2j * np.pi * (self.H @ (R @ xf + t)))
      Fj += G
      D += 2j * np.pi * S * G
      S2 += -4 * np.pi ** 2 * S * S * G
    return Fj, D, S2

# ---------------------------------------------------------------------------
# per-reflection scalars of the two targets, in the harness's conventions

def reflection_scalars(fmodel, target_name, alpha_beta):
  """Returns (hbar_gn, t1, t2, phase, k_eff): work-weighted GN radial
  scalar, observed radial first and second derivative (zero on the test
  set), e^{-i phi} of F_model, and F_model / (Fcalc + k_mask Fmask)."""
  f_model = fmodel.f_model()
  fm = np.array(f_model.data())
  fm_abs = np.abs(fm)
  fo = np.array(fmodel.f_obs().data())
  work = ~np.array(fmodel.r_free_flags().data())
  centric_flex = fmodel.f_obs().centric_flags().data()
  centric = np.array(centric_flex)
  no_scales = np.array(fmodel.f_model_no_scales().data())
  k_eff = np.real(fm / no_scales)
  assert np.abs(np.imag(fm / no_scales)).max() < 1e-8
  phase = np.exp(-1j * np.angle(fm))
  if target_name.startswith("ls_wunit"):
    S = np.sum(fo[work] ** 2)
    if target_name == "ls_wunit_k1":
      k = np.sum(fo[work] * fm_abs[work]) / np.sum(fm_abs[work] ** 2)
    else:
      assert target_name == "ls_wunit_k1_fixed"
      k = fmodel.scale_k1_w()
    w = work / S
    hbar = np.where(centric, 2 * w * k * k, w * k * k)
    t1 = -2 * k * w * (fo - k * fm_abs)
    t2 = 2 * k * k * w
    info = "k_ls=%.5f" % k
  else:
    assert target_name == "ml"
    alpha, beta = alpha_beta
    k = fmodel.scale_ml_wrapper()
    if k is None or k <= 0:
      k = 1.0
    a = np.array(alpha.data()) * k
    sigma = np.array(fmodel.epsilons) * np.array(beta.data()) * k * k
    w = work / float(work.sum())
    # cctbx/xray/targets/mlf.h (target_one_h line 33, d_target_one_h_over_fc
    # line 87) drops reflections with alpha <= 0 or beta <= 1e-3 from the
    # target and its gradient; the curvature must drop them too (2026-11-13;
    # before this the analytic diagonal exceeded the FD one wherever
    # noise-free data drove beta below 1e-3, e.g. the 0.42 at the true model)
    ok = (sigma > 0) & (np.array(alpha.data()) > 0) \
       & (np.array(beta.data()) > 1.e-3)
    hbar = np.where(ok, w * a * a / np.where(ok, sigma, 1), 0)
    t1f, t2f = curvatures.rice_radial_derivatives(
      f_obs=fmodel.f_obs().data(), f_calc_abs=flex.abs(f_model.data()),
      a=flex.double(a.tolist()), sigma=flex.double(sigma.tolist()),
      centric_flags=centric_flex)
    t1 = np.where(ok, np.array(t1f) * w, 0)
    t2 = np.where(ok, np.array(t2f) * w, 0)
    info = "k_ml=%.3f alpha %.3f..%.3f beta %.3g..%.3g" % (
      k, a.min() / k, a.max() / k, flex.min(beta.data()), flex.max(beta.data()))
  return group_args(hbar=hbar, t1=t1, t2=t2, phase=phase, k_eff=k_eff,
                    fm_abs=fm_abs, info=info)

def curvature_diagonals(fmodel, target_name, alpha_beta):
  """GN and observed (exact, fixed k and alpha/beta) Hessian diagonals of
  the unweighted data target with respect to Cartesian coordinates, as
  numpy arrays of length 3 n_atoms."""
  rs = reflection_scalars(fmodel, target_name, alpha_beta)
  xrs = fmodel.xray_structure
  deriv = atom_derivatives(xrs, fmodel.f_model().indices())
  n_atoms = xrs.scatterers().size()
  gn = np.zeros(3 * n_atoms)
  exact = np.zeros(3 * n_atoms)
  tan = np.where(rs.fm_abs > 0, rs.t1 / np.where(rs.fm_abs > 0, rs.fm_abs, 1), 0)
  for i in range(n_atoms):
    Fj, D, S2 = deriv(i)
    D = D * rs.k_eff
    S2 = S2 * rs.k_eff
    gn[3 * i:3 * i + 3] = np.sum(rs.hbar * np.abs(D) ** 2, axis=1)
    Dp = D * rs.phase
    exact[3 * i:3 * i + 3] = np.sum(
      rs.t2 * Dp.real ** 2 + tan * Dp.imag ** 2
      + rs.t1 * (S2 * rs.phase).real, axis=1)
  return gn, exact, rs.info

# ---------------------------------------------------------------------------
# calculator wrapper: evaluation counting, traces, variable scaling,
# inverse-diagonal curvatures

class traced_calculator(object):
  """Wraps a calculators.individual. x' = scale * x if scale is given (the
  bounds are scaled the same way). inverse_diag, if given, is returned by
  curvatures() (the L-BFGS core takes the INVERSE Hessian diagonal). A
  repeated update at the identical x is not re-evaluated and not counted
  (diag_mode="always" re-requests f and g at the same point)."""

  def __init__(self, inner, trace, scale=None, inverse_diag=None):
    self.inner = inner
    self.trace = trace
    self.scale = scale
    self.inverse_diag = inverse_diag
    if scale is None:
      self.x = inner.x.deep_copy()
      self.lower_bound = inner.lower_bound
      self.upper_bound = inner.upper_bound
    else:
      self.x = inner.x * scale
      self.lower_bound = inner.lower_bound * scale
      self.upper_bound = inner.upper_bound * scale
    self.bound_flags = inner.bound_flags
    self.last_x = self.x.deep_copy()
    self.n_eval = 0

  def update(self, x):
    if x.size() == self.last_x.size() and (x == self.last_x).all_eq(True) \
       and self.n_eval > 0:
      self.x = x
      return
    self.last_x = x.deep_copy()
    self.x = x
    if self.scale is None:
      self.inner.update(x=x)
    else:
      self.inner.update(x=x / self.scale)
    self.n_eval += 1
    self.trace.record(self)

  def target(self):
    return self.inner.target()

  def gradients(self):
    g = self.inner.gradients()
    if self.scale is None:
      return g
    return g / self.scale

  def curvatures(self):
    assert self.inverse_diag is not None
    return self.inverse_diag

class trace(object):
  def __init__(self, fmodel, truth, label, classes=None):
    self.fmodel = fmodel
    self.truth = truth
    self.label = label
    self.classes = classes or {}
    self.rows = []
    self.n_eval_total = 0
    self.macro_cycle = 0

  def rmsd(self):
    """RMSD to the truth, the same after removing the mean shift (the
    target is invariant to a collective shift along b in P 1 21 1), and
    the mean shift along y (= b in cctbx's orthogonalisation)."""
    d = self.fmodel.xray_structure.sites_cart() - self.truth
    mean = d.mean()
    dc = d - mean
    result = dict(rmsd=math.sqrt(flex.mean(d.dot())),
                  rmsd_c=math.sqrt(flex.mean(dc.dot())), drift_y=mean[1])
    for name, sel in self.classes.items():
      result["rmsd_" + name] = math.sqrt(flex.mean(dc.select(sel).dot()))
    return result

  def record(self, calc):
    self.n_eval_total += 1
    row = dict(
      mc=self.macro_cycle, n_eval=self.n_eval_total, n_eval_mc=calc.n_eval,
      t_data=calc.inner.data.target(), r_work=self.fmodel.r_work())
    row.update(self.rmsd())
    self.rows.append(row)

  def record_start(self):
    self.n_eval_total = 0
    row = dict(mc=0, n_eval=0, n_eval_mc=0, t_data=None,
               r_work=self.fmodel.r_work())
    row.update(self.rmsd())
    self.rows.append(row)

# ---------------------------------------------------------------------------
# finite-difference check of a diagonal against the harness's gradient

def fd_diagonal(calc, h=1.e-3):
  x0 = calc.x.deep_copy()
  n = x0.size()
  d = flex.double(n, 0)
  for i in range(n):
    xp = x0.deep_copy(); xp[i] += h
    calc.update(x=xp); gp = calc.gradients()[i]
    xm = x0.deep_copy(); xm[i] -= h
    calc.update(x=xm); gm = calc.gradients()[i]
    d[i] = (gp - gm) / (2 * h)
  calc.update(x=x0)
  return np.array(d)

def ratio_stats(name, num, den):
  r = num / den
  print("    %-14s median %8.4f  min %8.4f  max %8.4f  (|1-r| max %.3g)" % (
    name, np.median(r), r.min(), r.max(), np.abs(1 - r).max()))

def compare_diagonals(label, fd, gn, exact, weight, info, r_work):
  print("  FD check at %s (r_work %.4f, %s, data weight wx=%.4g)" % (
    label, r_work, info, weight))
  if np.abs(fd).max() == 0:
    print("    FD diagonal is identically zero: degenerate target; skipped")
    return
  print("    weighted GN diagonal: min %.4g max %.4g  max/min %.1f;"
        " per-atom anisotropy (max/min of x,y,z) median %.2f max %.2f" % (
    gn.min(), gn.max(), gn.max() / gn.min(),
    np.median(gn.reshape(-1, 3).max(1) / gn.reshape(-1, 3).min(1)),
    (gn.reshape(-1, 3).max(1) / gn.reshape(-1, 3).min(1)).max()))
  print("    FD diagonal: %d of %d entries <= 0" % ((fd <= 0).sum(), fd.size))
  ratio_stats("FD / exact", fd, exact)
  ratio_stats("GN / exact", gn, exact)
  ratio_stats("FD / GN", fd, gn)

# ---------------------------------------------------------------------------
# the harness with a pluggable xyz minimiser

class fsr_h0(wrappers.simple_fsr):
  """simple_fsr whose _refine_xyz runs one of the VARIANTS; records traces;
  optionally only runs the FD check (check_only)."""

  def __init__(self, variant, truth, label, check_only=False, classes=None,
               **kw):
    self.variant = variant
    self.truth = truth
    self.label = label
    self.check_only = check_only
    self.alpha_beta = None
    self.tr = None
    self.curvature_time = 0.
    super(fsr_h0, self).__init__(**kw)
    self.tr = trace(self.fmodel, truth, label, classes=classes)

  def _check_and_setup(self):
    super(fsr_h0, self)._check_and_setup()
    # data.fs builds the target functor once; for ML this freezes alpha,
    # beta (and the ML scale) at the present fmodel state for the whole run
    if self.fmodel.target_name == "ml":
      self.alpha_beta = self.fmodel.alpha_beta()

  def _set_sites_cart(self, sites_cart):
    super(fsr_h0, self)._set_sites_cart(sites_cart)
    self.tr.macro_cycle = 0
    self.tr.record_start()

  def _macrocycle(self):
    for mc in range(self.macro_cycles):
      self.tr.macro_cycle = mc + 1
      self._call(msg="weights   ", func=self._compute_weights)
      self._call(msg="refine xyz", func=self._refine_xyz)
      self._call(msg="refine adp", func=self._refine_adp)
      self.fmodel.update_all_scales(remove_outliers=False)

  def weighted_gn_diagonal(self, wx):
    t0 = time.time()
    gn, exact, info = curvature_diagonals(
      self.fmodel, self.fmodel.target_name, self.alpha_beta)
    self.curvature_time += time.time() - t0
    return wx * gn, wx * exact, info

  def _refine_xyz(self):
    weights = self.weights.xyz_weights_result
    wx = weights.wx * weights.wx_scale
    inner = calculators.xyz(
      data              = self.data,
      data_weight       = wx,
      restraints_weight = 1,
      restraints        = self.restraints,
      max_shift         = self.max_xyz_shift).calculator()
    if self.check_only:
      gn, exact, info = self.weighted_gn_diagonal(wx)
      fd = fd_diagonal(inner)
      compare_diagonals(self.label, fd, gn, exact, wx, info,
                        self.fmodel.r_work())
      return
    scale = None
    inverse_diag = None
    diag_mode = None
    base, floor, floor_ref = parse_variant(self.variant)
    if base in ("lbfgsb_scaled", "lbfgs_scaled", "lbfgs_once", "lbfgs_always"):
      gn, exact, info = self.weighted_gn_diagonal(wx)
      assert gn.min() > 0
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
    calc = traced_calculator(inner, trace=self.tr, scale=scale,
                             inverse_diag=inverse_diag)
    if NO_CONV_TEST and mode == "lbfgsb":
      run_lbfgsb_no_conv(calc, self.max_iterations)
      return
    minimizers.lbfgs(
      calculator     = calc,
      max_iterations = self.max_iterations,
      min_iterations = self.max_iterations if NO_CONV_TEST else 0,
      mode           = mode,
      diag_mode      = diag_mode)

# ---------------------------------------------------------------------------
# data and models, identical to the regression test

def b_classes(model):
  """Atom classes for the wide B distribution: main chain, side chain,
  water; returns (names, flex.bool per class, B values per atom)."""
  atoms = model.get_hierarchy().atoms()
  n = atoms.size()
  mc = flex.bool(n, False); sc = flex.bool(n, False); wat = flex.bool(n, False)
  for i, a in enumerate(atoms):
    resname = a.parent().resname
    if resname == "HOH":
      wat[i] = True
    elif a.name.strip() in ("N", "CA", "C", "O", "OXT"):
      mc[i] = True
    else:
      sc[i] = True
  b = flex.double(n, 10.0)
  for sel, lo, hi in ((sc, 40., 80.), (wat, 80., 120.)):
    idx = sel.iselection()
    for j, i in enumerate(idx):
      b[i] = lo + (hi - lo) * j / max(1, idx.size() - 1)
  return ["mc", "sc", "wat"], dict(mc=mc, sc=sc, wat=wat), b

def make_data(d_min, b_spread=False, shake=0.3, shake_adp=True):
  random.seed(0)
  flex.set_random_seed(0)
  pdb_inp = iotbx.pdb.input(source_info=None, lines=W.pdb_str)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  model.process(make_restraints=True)
  class_names, classes, b = b_classes(model)
  if b_spread:
    model.set_b_iso(values=b)
  xrs = model.get_xray_structure()
  f_obs = abs(xrs.structure_factors(d_min=d_min).f_calc())
  r_free_flags = f_obs.generate_r_free_flags()
  sites_cart_list = []
  for it in range(3):
    xrs_dc = xrs.deep_copy_scatterers()
    xrs_dc.shake_sites_in_place(mean_distance=shake)
    sites_cart_list.append(xrs_dc.sites_cart())
  if not b_spread and shake_adp:
    xrs_dc.shake_adp()
  return group_args(truth=xrs.sites_cart(), f_obs=f_obs,
    r_free_flags=r_free_flags, sites_cart_list=sites_cart_list,
    xrs_start=xrs_dc, xrs_true=xrs, class_names=class_names,
    classes=classes, b_values=xrs.extract_u_iso_or_u_equiv() * adptbx.u_as_b(1))

SF_ALGORITHM = None   # None: harness default (fft); "direct" for checks

def make_model_and_fmodel(data, target_name, xrs):
  pdb_inp = iotbx.pdb.input(source_info=None, lines=W.pdb_str)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  model.process(make_restraints=True)
  xrs = xrs.deep_copy_scatterers()
  model.set_xray_structure(xrs)
  rf = mmtbx.refinement.refinement_flags.manager(
    individual_sites   = True,
    individual_adp     = True,
    sites_individual   = flex.bool(model.size(), True),
    adp_individual_iso = flex.bool(model.size(), True))
  model.set_refinement_flags(flags = rf)
  sfg_params = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  if SF_ALGORITHM is not None:
    sfg_params.algorithm = SF_ALGORITHM
  fmodel = mmtbx.f_model.manager(
    f_obs          = data.f_obs,
    r_free_flags   = data.r_free_flags,
    target_name    = target_name,
    xray_structure = xrs,
    sf_and_grads_accuracy_params = sfg_params)
  fmodel.update_all_scales()
  assert model.get_xray_structure() == fmodel.xray_structure
  return model, fmodel

def run_variant(data, target_name, variant, check_only=False, truth_model=False):
  xrs = data.xrs_true if truth_model else data.xrs_start
  model, fmodel = make_model_and_fmodel(data, target_name, xrs)
  label = "%s %s" % (target_name, "true model" if truth_model else variant)
  if truth_model:
    sites = [data.truth]
  elif check_only:
    sites = data.sites_cart_list[:1]
  else:
    sites = data.sites_cart_list
  o = fsr_h0(variant=variant, truth=data.truth, label=label,
    check_only=check_only, classes=data.classes, model=model, fmodel=fmodel,
    sites_cart_list=sites, refine_adp=False,
    macro_cycles=1 if check_only else 3, log=null_out())
  t0 = time.time()
  o.run()
  return o, time.time() - t0

# ---------------------------------------------------------------------------
# reporting

def value_at(rows, n_eval):
  """Last trace row with cumulative n_eval <= n_eval."""
  best = rows[0]
  for r in rows:
    if r["n_eval"] <= n_eval:
      best = r
  return best

def split_starts(rows):
  starts, cur = [], None
  for r in rows:
    if r["n_eval"] == 0:
      cur = []
      starts.append(cur)
    cur.append(r)
  return starts

def main():
  global SF_ALGORITHM, NO_CONV_TEST
  args = [a for a in sys.argv[1:] if not a.startswith("--")]
  flags = [a for a in sys.argv[1:] if a.startswith("--")]
  d_min = float(args[0]) if args else 1.0
  checks_only = "--checks-only" in flags
  b_spread = "--b-spread" in flags
  shake = 0.3
  for f in flags:
    if f.startswith("--shake="):
      shake = float(f.split("=")[1])
  shake_adp = "--no-shake-adp" not in flags
  variants = list(VARIANTS)
  if "--floor" in flags:
    variants += FLOOR_VARIANTS
  if "--floormax" in flags:
    variants = ["lbfgsb"] + FLOORMAX_VARIANTS
  NO_CONV_TEST = "--no-conv-test" in flags
  tag = ""
  if b_spread:
    tag += "_bspread"
  if shake != 0.3:
    tag += "_s%g" % shake
  if not shake_adp and not b_spread:
    tag += "_exactb"
  if "--floor" in flags:
    tag += "_floor"
  if "--floormax" in flags:
    tag += "_floormax"
  if NO_CONV_TEST:
    tag += "_noconv"
  if "--direct" in flags:
    SF_ALGORITHM = "direct"
    print("structure factors and gradients by direct summation")
  t_all = time.time()
  data = make_data(d_min, b_spread=b_spread, shake=shake, shake_adp=shake_adp)
  print("variants:", " ".join(variants), "; convergence tests %s" % (
    "disabled" if NO_CONV_TEST else "as in scitbx"))
  print("1yjp, d_min %.2f A: %d reflections, %d free, %d atoms, %d parameters" % (
    d_min, data.f_obs.size(), data.r_free_flags.data().count(True),
    data.truth.size(), 3 * data.truth.size()))
  print("mean shake %.2f A; B-factors: %s" % (shake,
    "wide (true in the start model): " + ", ".join(
      "%s n=%d B %.0f..%.0f" % (c, data.classes[c].count(True),
        flex.min(data.b_values.select(data.classes[c])),
        flex.max(data.b_values.select(data.classes[c])))
      for c in data.class_names)
    if b_spread else ("uniform 20, shaken once in the start model (as the test)"
                      if shake_adp else "uniform 20, true in the start model")))
  print("start RMSD to truth of the three shakes:",
        " ".join("%.3f" % math.sqrt(flex.mean((s - data.truth).dot()))
                 for s in data.sites_cart_list))
  print("columns: r@n = r_work after n evaluations of the first minimisation;"
        " n_mc1 = evaluations in macro-cycle 1; rmsd1/rmsc1 = RMSD to truth"
        " (raw / mean shift removed) after macro-cycle 1; n_tot, r_fin,"
        " rmsdF, rmscF, dyF: same after the three macro-cycles, dyF = mean"
        " shift along y (polar axis)")
  print()
  print("=" * 78)
  print("Finite-difference checks of the supplied diagonal (h = 1e-3 A)")
  print("=" * 78)
  for target_name in TARGETS + ["ls_wunit_k1_fixed"]:
    run_variant(data, target_name, "lbfgsb", check_only=True, truth_model=True)
    run_variant(data, target_name, "lbfgsb", check_only=True)
  print()
  if checks_only:
    return
  results = {}
  for target_name in TARGETS:
    print("=" * 78)
    print("target %s" % target_name)
    print("=" * 78)
    runs = {}
    for variant in variants:
      o, dt = run_variant(data, target_name, variant)
      rows = o.tr.rows
      runs[variant] = dict(rows=rows, time=dt, curvature_time=o.curvature_time,
        final=[(r.r_work, math.sqrt(flex.mean((r.sites_cart_final - data.truth).dot())))
               for r in o.results])
    results[target_name] = runs
    for i_start in range(3):
      print("start %d" % i_start)
      print("  %-22s %6s %6s %6s %6s %5s %6s %6s | %5s %6s %6s %6s %6s" % (
        "variant", "r@0", "r@5", "r@10", "r@mc1", "n_mc1", "rmsd1", "rmsc1",
        "n_tot", "r_fin", "rmsdF", "rmscF", "dyF"))
      for variant in variants:
        rows = split_starts(runs[variant]["rows"])[i_start]
        mc1 = [r for r in rows if r["mc"] <= 1]
        end1 = mc1[-1]
        print("  %-22s %6.4f %6.4f %6.4f %6.4f %5d %6.3f %6.3f | %5d %6.4f %6.3f %6.3f %6.3f" % (
          variant, rows[0]["r_work"], value_at(mc1, 5)["r_work"],
          value_at(mc1, 10)["r_work"], end1["r_work"], end1["n_eval"],
          end1["rmsd"], end1["rmsd_c"], rows[-1]["n_eval"], rows[-1]["r_work"],
          rows[-1]["rmsd"], rows[-1]["rmsd_c"], rows[-1]["drift_y"]))
    for i_start in range(3):
      start0 = split_starts(runs["lbfgsb"]["rows"])[i_start][0]
      print("start %d, RMSD per B class (mean shift removed) after 5 / 10 /"
            " 26 evaluations of macro-cycle 1 and at the end; start values %s" % (
        i_start, " ".join("%s %.3f" % (c, start0["rmsd_" + c]) for c in data.class_names)))
      print("  %-22s " % "variant" + " | ".join("%-27s" % c for c in data.class_names))
      for variant in variants:
        rows = split_starts(runs[variant]["rows"])[i_start]
        mc1 = [r for r in rows if r["mc"] <= 1]
        cells = []
        for c in data.class_names:
          k = "rmsd_" + c
          cells.append("%6.3f %6.3f %6.3f %6.3f" % (
            value_at(mc1, 5)[k], value_at(mc1, 10)[k], value_at(mc1, 26)[k],
            rows[-1][k]))
        print("  %-22s " % variant + " | ".join(cells))
    print("  wall time per variant (s), curvature part in brackets:",
          "  ".join("%s %.1f (%.1f)" % (v, runs[v]["time"], runs[v]["curvature_time"])
                    for v in variants))
    print()
  out = "h0_xyz_d%.1f%s.json" % (d_min, tag)
  with open(out, "w") as f:
    json.dump(dict(d_min=d_min, variants=variants, results=results), f, indent=1)
  print("traces written to", out)
  print("total time %.1f s" % (time.time() - t_all))

if __name__ == "__main__":
  main()
