# Preliminary experiment for the JOINT refinement of coordinates and B
# (isotropic ADP, variable u_iso) in mmtbx/refinement/wrappers.py simple_fsr,
# using the branch code (feature/add_curvatures): data.fs joint mode,
# restraints.manager.set_use_xyz_adp, calculators.xyz_adp and
# calculators.scaled, curvatures.gauss_newton_weights and
# gauss_newton_diagonal_sites_u_iso (C++ site block, Cartesian diagonal).
#
# Variables x = (sites_cart of all atoms | u_iso of all atoms), L-BFGS-B
# with the harness bounds (xyz +- 5 A, B in [1, 200]), the harness's xyz
# data weight, no restraints. Every variant gets the same evaluation
# budget per macro-cycle: the sequential harness spends 25 iterations on
# xyz then 25 on B; the joint variants run one minimisation of 50.
#
#   sequential     A  the harness as it is (xyz step then B step)
#   joint          B  joint L-BFGS-B in natural units (A and A^2)
#   joint_block    C  scaled variables, one factor per block: sqrt of the
#                     geometric mean of the block's GN diagonal
#   joint_atom_u   D  as C on the coordinates, per atom sqrt(GN) on u
#   joint_atom     E  per entry sqrt(GN) on both blocks
#
# The phase-averaged GN diagonal is sum_h w hbar k^2 |dF_j/dp|^2 in the
# variables of x (derivation document eq. 42 with the u = B/8pi^2
# conversion); the scale is rebuilt at the start of every macro-cycle and
# normalised to geometric mean 1 over all 4n entries (a common factor has
# no effect on L-BFGS-B). --checks-only compares the branch diagonal with
# the numpy direct-summation diagonals of h0_xyz.py / h0_bq.py at the
# start model and at the truth.
#
# Run with <root>/build/bin/libtbx.python h0_xyzb.py [d_min] [--b-spread]
# [--shake=<A>] [--bshake=<A^2>] [--checks-only] [--direct] from an empty
# scratch directory; writes h0_xyzb_d<d_min><tag>.json next to this file
# (redirect stdout to the matching .out). Truth: 1yjp with uniform B = 20
# or, with --b-spread, the wide B distribution of h0_xyz.b_classes (mc 10,
# sc 40..80, wat 80..120). Starts: sites shaken by 0.3 A (mean distance)
# and B by uniform(-10, 10) A^2 floored at 2, three starts.
import sys, math, json, time, random
import numpy as np
import iotbx.pdb
import mmtbx.model
from scitbx.array_family import flex
from scitbx import minimizers
from libtbx.utils import null_out
from libtbx import group_args
from cctbx import adptbx
from mmtbx.refinement import wrappers, calculators, curvatures

from mmtbx.refinement.curvature_experiments.prelim import h0_xyz as X
from mmtbx.refinement.curvature_experiments.prelim import h0_bq as BQ

VARIANTS = ["sequential", "joint", "joint_block", "joint_atom_u", "joint_atom"]
TARGETS = list(X.TARGETS)
CHECKS_ONLY = False
MACRO_CYCLES = 3
MAX_ITERATIONS = 25          # harness: per xyz and per adp step
B_MIN, B_MAX = 1, 200        # harness
MAX_XYZ_SHIFT = 5.           # harness

def rms(d):
  return math.sqrt(flex.mean(d * d)) if d.size() else 0.

# ---------------------------------------------------------------------------
# traces

class joint_trace(object):
  """Per-evaluation trace: r_work, RMSD to the true sites (mean shift
  removed) and RMS B error (mean removed), overall and per B class."""

  def __init__(self, fmodel, truth_sites, truth_b, classes):
    self.fmodel = fmodel
    self.truth_sites = truth_sites
    self.truth_b = truth_b
    self.classes = classes
    self.rows = []
    self.n_eval_total = 0
    self.macro_cycle = 0

  def errors(self):
    xrs = self.fmodel.xray_structure
    d = xrs.sites_cart() - self.truth_sites
    dc = d - d.mean()
    db = BQ.extract_b(xrs) - self.truth_b
    dbc = db - flex.mean(db)
    result = dict(rmsd=math.sqrt(flex.mean(d.dot())),
                  rmsd_c=math.sqrt(flex.mean(dc.dot())),
                  err=rms(db), err_c=rms(dbc), err_max=flex.max(flex.abs(dbc)))
    for name, sel in self.classes.items():
      result["rmsd_" + name] = math.sqrt(flex.mean(dc.select(sel).dot()))
      result["err_" + name] = rms(dbc.select(sel))
    return result

  def record(self, n_eval_mc, t_data):
    self.n_eval_total += 1
    row = dict(mc=self.macro_cycle, n_eval=self.n_eval_total,
               n_eval_mc=n_eval_mc, t_data=t_data, r_work=self.fmodel.r_work())
    row.update(self.errors())
    self.rows.append(row)

  def record_start(self):
    self.n_eval_total = 0
    row = dict(mc=0, n_eval=0, n_eval_mc=0, t_data=None,
               r_work=self.fmodel.r_work())
    row.update(self.errors())
    self.rows.append(row)

class traced(object):
  """Outermost calculator wrapper: counts evaluations and records the trace.
  inner is a calculators.individual or a calculators.scaled around one."""

  def __init__(self, inner, data, trace):
    self.inner = inner
    self.data = data
    self.trace = trace
    self.x = inner.x
    self.lower_bound = inner.lower_bound
    self.upper_bound = inner.upper_bound
    self.bound_flags = inner.bound_flags
    self.n_eval = 0

  def update(self, x):
    self.x = x
    self.inner.update(x=x)
    self.n_eval += 1
    self.trace.record(self.n_eval, self.data.target())

  def target(self):
    return self.inner.target()

  def gradients(self):
    return self.inner.gradients()

# ---------------------------------------------------------------------------
# the harness with a joint step

class fsr_joint(wrappers.simple_fsr):
  def __init__(self, variant, truth_sites, truth_b, classes, label,
               check_only=False, **kw):
    self.variant = variant
    self.truth_sites = truth_sites
    self.truth_b = truth_b
    self.classes = classes
    self.label = label
    self.check_only = check_only
    self.alpha_beta = None
    self.tr = None
    self.curvature_time = 0.
    super(fsr_joint, self).__init__(**kw)
    self.tr = joint_trace(self.fmodel, truth_sites=truth_sites,
                          truth_b=truth_b, classes=classes)

  def _check_and_setup(self):
    super(fsr_joint, self)._check_and_setup()
    if self.fmodel.target_name == "ml":
      self.alpha_beta = self.fmodel.alpha_beta()

  def _set_sites_cart(self, sites_cart):
    super(fsr_joint, self)._set_sites_cart(sites_cart)
    self.tr.macro_cycle = 0
    self.tr.record_start()

  def _macrocycle(self):
    for mc in range(self.macro_cycles):
      self.tr.macro_cycle = mc + 1
      self._call(msg="weights   ", func=self._compute_weights)
      if self.variant == "sequential":
        self._call(msg="refine xyz", func=self._refine_xyz)
        self._call(msg="refine adp", func=self._refine_adp)
      else:
        self._call(msg="refine joint", func=self._refine_joint)
      self.fmodel.update_all_scales(remove_outliers=False)

  def _minimise(self, inner, max_iterations):
    calc = traced(inner, self.data, self.tr)
    minimizers.lbfgs(calculator=calc, max_iterations=max_iterations,
                     mode="lbfgsb")

  def _refine_xyz(self):
    weights = self.weights.xyz_weights_result
    wx = weights.wx * weights.wx_scale
    inner = calculators.xyz(
      data=self.data, data_weight=wx, restraints_weight=1,
      restraints=self.restraints, max_shift=self.max_xyz_shift).calculator()
    self._minimise(inner, self.max_iterations)

  def _refine_adp(self):
    weights = self.weights.adp_weights_result
    wx = weights.wx * weights.wx_scale
    inner = calculators.adp(
      data=self.data, data_weight=wx, restraints_weight=1,
      restraints=self.restraints, u_min=adptbx.b_as_u(self.b_min),
      u_max=adptbx.b_as_u(self.b_max)).calculator()
    self._minimise(inner, self.max_iterations)

  def gn_diagonal(self):
    """Branch GN diagonal of the unweighted target: (sites 3n, u n)."""
    t0 = time.time()
    w = curvatures.gauss_newton_weights(self.fmodel)
    sites, u = curvatures.gauss_newton_diagonal_sites_u_iso(
      xray_structure=self.fmodel.xray_structure,
      miller_indices=self.fmodel.f_model().indices(), weights=w)
    self.curvature_time += time.time() - t0
    return sites, u

  def scale_for(self, variant):
    sites, u = self.gn_diagonal()
    d_all = sites.concatenate(u)
    if flex.min(d_all) <= 0:
      # noise-free ML near the truth: beta <= 1e-3 drops reflections and
      # the diagonal degenerates; run this macro-cycle unscaled
      print("  %s: %d zero entries in the GN diagonal (r_work %.4f), macro-"
            "cycle %d run unscaled" % (self.label, (d_all <= 0).count(True),
            self.fmodel.r_work(), self.tr.macro_cycle))
      return None
    g = math.exp(flex.mean(flex.log(d_all)))
    gm_sites = math.exp(flex.mean(flex.log(sites)))
    gm_u = math.exp(flex.mean(flex.log(u)))
    if variant == "joint_block":
      s_sites = flex.double(sites.size(), gm_sites)
      s_u = flex.double(u.size(), gm_u)
    elif variant == "joint_atom_u":
      s_sites = flex.double(sites.size(), gm_sites)
      s_u = u
    elif variant == "joint_atom":
      s_sites, s_u = sites, u
    else:
      assert 0, variant
    return flex.sqrt(s_sites.concatenate(s_u) * (1.0 / g))

  def _refine_joint(self):
    weights = self.weights.xyz_weights_result
    wx = weights.wx * weights.wx_scale
    inner = calculators.xyz_adp(
      data=self.data, restraints=self.restraints, data_weight=wx,
      max_shift=self.max_xyz_shift, u_min=adptbx.b_as_u(self.b_min),
      u_max=adptbx.b_as_u(self.b_max)).calculator()
    if self.check_only:
      self.check_diagonal(wx)
      return
    if self.variant != "joint":
      scale = self.scale_for(self.variant)
      if scale is not None:
        inner = calculators.scaled(calculator=inner, scale=scale)
    self._minimise(inner, 2 * self.max_iterations)

  def check_diagonal(self, wx):
    """Branch GN diagonal against the numpy direct-summation diagonals of
    the prelim scripts (which were checked against finite differences)."""
    sites, u = self.gn_diagonal()
    gn_xyz = X.curvature_diagonals(
      self.fmodel, self.fmodel.target_name, self.alpha_beta)[0]
    n = u.size()
    gn_u = BQ.curvature_diagonals(
      self.fmodel, self.fmodel.target_name, self.alpha_beta,
      flex.bool(n, True), "u")[0]
    rx = np.array(sites) / gn_xyz
    ru = np.array(u) / gn_u
    print("  %s (r_work %.4f): branch GN diagonal / prelim numpy diagonal:"
          " xyz %.6f..%.6f  u %.6f..%.6f; xyz range %.3g..%.3g, u range"
          " %.3g..%.3g (unweighted; data weight wx %.4g)" % (
      self.label, self.fmodel.r_work(), rx.min(), rx.max(), ru.min(),
      ru.max(), flex.min(sites), flex.max(sites), flex.min(u), flex.max(u),
      wx))

# ---------------------------------------------------------------------------
# data: 1yjp as in the tests, truth with uniform or wide B, joint shakes

def make_data(d_min, b_spread, shake, b_shake):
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
  b_true = BQ.extract_b(xrs)
  starts = []
  for it in range(3):
    x = xrs.deep_copy_scatterers()
    x.shake_sites_in_place(mean_distance=shake)
    b_new = b_true + (flex.random_double(n) * 2 - 1) * b_shake
    b_new.set_selected(b_new < 2.0, 2.0)
    x.set_b_iso(values=b_new)
    starts.append(x)
  return group_args(truth=xrs.sites_cart(), f_obs=f_obs,
    r_free_flags=r_free_flags, xrs_true=xrs, b_true=b_true, starts=starts,
    class_names=class_names, classes=classes)

def run_variant(data, target_name, variant, i_start, check_only=False,
                truth_model=False):
  xrs = data.xrs_true if truth_model else data.starts[i_start]
  model, fmodel = X.make_model_and_fmodel(data, target_name, xrs)
  label = "%s %s" % (target_name, "true model" if truth_model else
                     "start %d" % i_start if check_only else variant)
  o = fsr_joint(variant=variant, truth_sites=data.truth, truth_b=data.b_true,
    classes=data.classes, label=label, check_only=check_only, model=model,
    fmodel=fmodel, sites_cart_list=[xrs.sites_cart()],
    macro_cycles=1 if check_only else MACRO_CYCLES,
    max_iterations=MAX_ITERATIONS, max_xyz_shift=MAX_XYZ_SHIFT,
    b_min=B_MIN, b_max=B_MAX, log=null_out())
  t0 = time.time()
  o.run()
  return o.tr, time.time() - t0, o.curvature_time

# ---------------------------------------------------------------------------
# reporting

def report(runs, variants, class_names, budget):
  starts_of = dict((v, X.split_starts(runs[v]["rows"])) for v in variants)
  n_starts = len(starts_of[variants[0]])
  for i_start in range(n_starts):
    s0 = starts_of[variants[0]][i_start][0]
    print("start %d: r_work %.4f, RMSD %.3f A (mean shift removed %.3f), RMS"
          " B error %.2f A^2 (mean removed %.2f)" % (
      i_start, s0["r_work"], s0["rmsd"], s0["rmsd_c"], s0["err"], s0["err_c"]))
    print("  %-13s %6s %5s %6s %6s | %5s %6s %6s %6s | %s" % (
      "variant", "r@mc1", "n_mc1", "rmsd1", "errB1", "n_tot", "r_fin",
      "rmsdF", "errBF", "  ".join("rmsd/errB %s" % c for c in class_names)))
    for v in variants:
      rows = starts_of[v][i_start]
      mc1 = [r for r in rows if r["mc"] <= 1]
      e1, eF = mc1[-1], rows[-1]
      print("  %-13s %6.4f %5d %6.3f %6.2f | %5d %6.4f %6.3f %6.2f | %s" % (
        v, e1["r_work"], e1["n_eval"], e1["rmsd_c"], e1["err_c"],
        eF["n_eval"], eF["r_work"], eF["rmsd_c"], eF["err_c"],
        "  ".join("%.3f/%6.2f   " % (eF["rmsd_" + c], eF["err_" + c])
                  for c in class_names)))
  print("mean over starts at evaluation budgets (RMSD A / RMS B error A^2,"
        " mean removed)")
  budgets = (10, 25, budget, 2 * budget, 3 * budget)
  print("  %-13s %s" % ("variant", " ".join("   @%-4d      " % b for b in budgets)))
  for v in variants:
    starts = starts_of[v]
    cells = []
    for b in budgets:
      cells.append("%.3f/%6.2f  " % (
        np.mean([X.value_at(s, b)["rmsd_c"] for s in starts]),
        np.mean([X.value_at(s, b)["err_c"] for s in starts])))
    print("  %-13s %s" % (v, " ".join(cells)))
  print("  wall time per variant (s), curvature part in brackets:",
        "  ".join("%s %.1f (%.1f)" % (v, runs[v]["time"], runs[v]["curvature_time"])
                  for v in variants))

def main():
  global CHECKS_ONLY
  args = [a for a in sys.argv[1:] if not a.startswith("--")]
  flags = [a for a in sys.argv[1:] if a.startswith("--")]
  d_min = float(args[0]) if args else 1.0
  b_spread = "--b-spread" in flags
  CHECKS_ONLY = "--checks-only" in flags
  shake, b_shake = 0.3, 10.
  for f in flags:
    if f.startswith("--shake="):
      shake = float(f.split("=")[1])
    if f.startswith("--bshake="):
      b_shake = float(f.split("=")[1])
  if "--direct" in flags:
    X.SF_ALGORITHM = "direct"
    print("structure factors and gradients by direct summation")
  tag = ""
  if b_spread: tag += "_bspread"
  if shake != 0.3: tag += "_s%g" % shake
  if b_shake != 10.: tag += "_bs%g" % b_shake
  t_all = time.time()
  data = make_data(d_min, b_spread=b_spread, shake=shake, b_shake=b_shake)
  n = data.xrs_true.scatterers().size()
  print("variants:", " ".join(VARIANTS))
  print("1yjp, d_min %.2f A: %d reflections, %d free, %d atoms" % (
    d_min, data.f_obs.size(), data.r_free_flags.data().count(True), n))
  print("true B: %s" % (", ".join(
    "%s n=%d B %.0f..%.0f" % (c, data.classes[c].count(True),
      flex.min(data.b_true.select(data.classes[c])),
      flex.max(data.b_true.select(data.classes[c])))
    for c in data.class_names)))
  print("starts: sites shaken by %.2f A, B by uniform(-%.0f, %.0f) A^2"
        " floored at 2: RMSD %s; RMS B error %s" % (shake, b_shake, b_shake,
    " ".join("%.3f" % math.sqrt(flex.mean((x.sites_cart() - data.truth).dot()))
             for x in data.starts),
    " ".join("%.2f" % rms(BQ.extract_b(x) - data.b_true) for x in data.starts)))
  print("budget per macro-cycle: sequential %d + %d iterations, joint %d" % (
    MAX_ITERATIONS, MAX_ITERATIONS, 2 * MAX_ITERATIONS))
  print()
  print("=" * 78)
  print("branch GN diagonal against the prelim numpy diagonals")
  print("=" * 78)
  for target_name in TARGETS:
    run_variant(data, target_name, "joint", 0, check_only=True, truth_model=True)
    run_variant(data, target_name, "joint", 0, check_only=True)
  print()
  if CHECKS_ONLY:
    return
  results = {}
  for target_name in TARGETS:
    print("=" * 78)
    print("joint xyz+B, target %s" % target_name)
    print("=" * 78)
    runs = {}
    for variant in VARIANTS:
      rows, t_sum, c_sum = [], 0., 0.
      for i_start in range(3):
        tr, dt, ct = run_variant(data, target_name, variant, i_start)
        rows.extend(tr.rows)
        t_sum += dt
        c_sum += ct
      runs[variant] = dict(rows=rows, time=t_sum, curvature_time=c_sum)
    results[target_name] = runs
    report(runs, VARIANTS, data.class_names, 2 * MAX_ITERATIONS + 2)
    print()
  out = "h0_xyzb_d%.1f%s.json" % (d_min, tag)
  with open(out, "w") as f:
    json.dump(dict(d_min=d_min, variants=VARIANTS, results=results), f, indent=1)
  print("traces written to", out)
  print("total time %.1f s" % (time.time() - t_all))

if __name__ == "__main__":
  main()
