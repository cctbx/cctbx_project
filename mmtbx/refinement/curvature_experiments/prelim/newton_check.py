# Why does the Gauss-Newton diagonal H_0 fail with a wide B distribution,
# and does a Newton-type step (damped Gauss-Newton, Levenberg-Marquardt)
# do better?  Same setting as h0_xyz.py --b-spread: 1yjp, noise-free data
# to d_min, wide B (mc 10, sc 40..80, wat 80..120 A^2) exact in the model,
# xyz only, three shaken starts, unweighted data target (the weight is a
# common scalar and drops out of every direction below).
#
# For each target and start:
#   1. gradient check: radial-formula gradient against the harness gradient
#   2. the full GN matrix H = sum_h hbar |dF/dx><dF/dx| (3n x 3n), its
#      spectrum and the size of the between-atom coupling per B class
#   3. on the linear model g = -H Delta (Delta = truth - x): the error of
#      the Jacobi step -D^{-1} g relative to Delta, per class
#   4. one actual step along steepest descent, Jacobi, block-Jacobi and
#      damped GN directions with an exact line search on the target:
#      per-class RMSD to the truth before and after
#   5. a damped GN (LM) refinement with the harness protocol (3 rounds of
#      at most 26 target evaluations, update_all_scales between rounds),
#      compared with the lbfgsb trace from h0_xyz_d<d_min>_bspread*.json
# Run with <root>/build/bin/libtbx.python newton_check.py [d_min]
# [--shake=<A>] [--targets=ls_wunit_k1,ml] [--cap=<A>] [--direct] (cap:
# largest atom shift per damped-GN step; --direct: structure factors and
# gradients by direct summation instead of FFT; --levenberg: mu mean(d) I
# damping instead of Marquardt mu diag(H); --mu0=<f>: initial mu;
# --mu-min=<f>: mu is never lowered below this value)
import os, sys, math, json, time
import numpy as np
from mmtbx.refinement.curvature_experiments.prelim import h0_xyz as H
from scitbx.array_family import flex
from scipy.optimize import minimize_scalar
import mmtbx.refinement.data
import mmtbx.refinement.restraints
from mmtbx.refinement import calculators

def setup(data, target_name, sites):
  """Model, fmodel, calculator and frozen alpha/beta in the same order as
  simple_fsr: fs (target functor) built at xrs_start, then the start
  sites set and the scales updated."""
  model, fmodel = H.make_model_and_fmodel(data, target_name, data.xrs_start)
  fs = mmtbx.refinement.data.fs(fmodel=fmodel)
  alpha_beta = fmodel.alpha_beta() if target_name == "ml" else None
  model.set_sites_cart(sites_cart=sites)
  fmodel.update_xray_structure(xray_structure=model.get_xray_structure(),
                               update_f_calc=True, update_f_mask=True)
  fmodel.update_all_scales(remove_outliers=False)
  restraints = mmtbx.refinement.restraints.manager(model=model)
  calc = calculators.xyz(data=fs, data_weight=1., restraints_weight=1,
                         restraints=restraints, max_shift=5.).calculator()
  return model, fmodel, calc, alpha_beta

def gn_matrix(fmodel, target_name, alpha_beta):
  """Full GN matrix of the unweighted data target w.r.t. Cartesian
  coordinates and the radial-formula gradient sum_h t1 Re(dF/dx e^{-i phi})."""
  rs = H.reflection_scalars(fmodel, target_name, alpha_beta)
  xrs = fmodel.xray_structure
  deriv = H.atom_derivatives(xrs, fmodel.f_model().indices())
  n = xrs.scatterers().size()
  J = np.zeros((3 * n, len(rs.hbar)), dtype=complex)
  for i in range(n):
    Fj, D, S2 = deriv(i)
    J[3 * i:3 * i + 3] = D * rs.k_eff
  Hm = np.real((J * rs.hbar) @ J.conj().T)
  g_rad = np.sum(rs.t1 * np.real(J * rs.phase), axis=1)
  return Hm, g_rad

def block_diag(Hm):
  B = np.zeros_like(Hm)
  for i in range(0, Hm.shape[0], 3):
    B[i:i + 3, i:i + 3] = Hm[i:i + 3, i:i + 3]
  return B

def class_rms(vec, classes):
  """Per-class RMS length of a 3n vector after removing its mean 3-vector
  (as trace.rmsd in h0_xyz does; the target is invariant to a collective
  shift along b)."""
  d = vec.reshape(-1, 3)
  d = d - d.mean(axis=0)
  out = {"all": math.sqrt((d ** 2).sum(axis=1).mean())}
  for name, sel in classes.items():
    s = np.array(sel)
    out[name] = math.sqrt((d[s] ** 2).sum(axis=1).mean())
  return out

def fmt(d, keys=("all", "mc", "sc", "wat")):
  return " ".join("%s %.3f" % (k, d[k]) for k in keys)

def rmsd_now(fmodel, truth, classes):
  return class_rms(np.array(fmodel.xray_structure.sites_cart().as_double())
                   - truth, classes)

def line_search_step(calc, fmodel, x0, p, truth, classes, max_shift=1.0):
  """Minimise the target along x0 + a p, a in [0, a_max] with a_max the
  step at which the largest atom shift is max_shift; returns the RMSD
  per class and r_work at the minimiser and the number of evaluations."""
  shifts = np.sqrt((p.reshape(-1, 3) ** 2).sum(axis=1))
  a_max = max_shift / shifts.max()
  count = [0]
  def f(a):
    calc.update(flex.double((x0 + a * p).tolist()))
    count[0] += 1
    return calc.target()
  res = minimize_scalar(f, bounds=(0., a_max), method="bounded",
                        options=dict(xatol=1e-3 * a_max))
  f(res.x)
  out = rmsd_now(fmodel, truth, classes)
  out["r_work"] = fmodel.r_work()
  out["alpha"] = res.x
  out["max_shift"] = shifts.max() * res.x
  out["n_eval"] = count[0]
  calc.update(flex.double(x0.tolist()))
  return out

def lm_refine(calc, fmodel, target_name, alpha_beta, truth, classes,
              rounds=3, evals_per_round=26, mu0=1e-3, cap=None,
              damping="marquardt", mu_min=1e-12):
  """Damped Gauss-Newton with the harness protocol; counts every target
  evaluation (each a structure-factor calculation) and every GN build.
  cap: if given, the step is shortened so that no atom moves more than
  cap (A) in one step (direction kept). damping: "marquardt" solves
  (H + mu diag(H)) p = -g, "levenberg" (H + mu mean(diag H) I) p = -g."""
  rows = []
  n_eval = 0
  n_hess = 0
  row = dict(n_eval=0, round=0, r_work=fmodel.r_work())
  row.update(rmsd_now(fmodel, truth, classes))
  rows.append(row)
  for rnd in range(rounds):
    if rnd > 0:
      fmodel.update_all_scales(remove_outliers=False)
    x = np.array(calc.x)
    calc.update(flex.double(x.tolist()))
    n_eval += 1
    f = calc.target()
    mu = mu0
    used = 1
    while used < evals_per_round:
      Hm, g_rad = gn_matrix(fmodel, target_name, alpha_beta)
      n_hess += 1
      g = np.array(calc.gradients())
      d = np.diag(Hm)
      if damping == "marquardt":
        Dm = np.diag(d)
      else:
        Dm = np.eye(len(d)) * d.mean()
      accepted = False
      while used < evals_per_round:
        p = np.linalg.solve(Hm + mu * Dm, -g)
        if cap is not None:
          big = np.sqrt((p.reshape(-1, 3) ** 2).sum(axis=1)).max()
          if big > cap:
            p = p * (cap / big)
        calc.update(flex.double((x + p).tolist()))
        n_eval += 1
        used += 1
        f_new = calc.target()
        row = dict(n_eval=n_eval, round=rnd + 1, r_work=fmodel.r_work(),
                   mu=mu, accepted=bool(f_new < f))
        row.update(rmsd_now(fmodel, truth, classes))
        rows.append(row)
        if f_new < f:
          x = x + p
          f = f_new
          mu = max(mu / 3., mu_min)
          accepted = True
          break
        mu *= 10.
      if not accepted:
        # the state is at a rejected point; return to x (one evaluation)
        calc.update(flex.double(x.tolist()))
        n_eval += 1
        break
  return rows, n_hess

def lbfgsb_rows(d_min, shake, target_name):
  name = "h0_xyz_d%s_bspread%s.json" % (d_min, "" if shake == 0.3 else
                                        "_s%s" % shake)
  path = name
  if not os.path.isfile(path):
    return None, name
  d = json.load(open(path))
  rows = d["results"][target_name]["lbfgsb"]["rows"]
  starts = []
  for r in rows:
    if r["mc"] == 0:
      starts.append([])
    starts[-1].append(r)
  return starts, name

def at_eval(rows, n):
  best = rows[0]
  for r in rows:
    if r["n_eval"] <= n:
      best = r
  return best

def run(d_min, shake, target_name, cap=None, damping="marquardt", mu0=1e-3,
        mu_min=1e-12):
  data = H.make_data(d_min, b_spread=True, shake=shake)
  truth = np.array(data.truth.as_double())
  classes = data.classes
  lb_starts, lb_name = lbfgsb_rows(d_min, shake, target_name)
  for s, sites in enumerate(data.sites_cart_list):
    print("\n==== %s  d_min %.1f  shake %.1f  start %d ====" % (
      target_name, d_min, shake, s))
    model, fmodel, calc, alpha_beta = setup(data, target_name, sites)
    x0 = np.array(calc.x)
    delta = truth - x0
    g = np.array(calc.gradients())
    t0 = time.time()
    Hm, g_rad = gn_matrix(fmodel, target_name, alpha_beta)
    t_h = time.time() - t0
    rs_info = H.reflection_scalars(fmodel, target_name, alpha_beta).info
    print("r_work %.4f  %s  GN matrix %dx%d in %.2f s" % (
      fmodel.r_work(), rs_info, Hm.shape[0], Hm.shape[1], t_h))
    # 1. gradient check
    print("gradient check |g_rad - g|/|g| = %.2e" % (
      np.linalg.norm(g_rad - g) / np.linalg.norm(g)))
    # 2. spectrum and coupling
    d = np.diag(Hm)
    w = np.linalg.eigvalsh(Hm)
    print("GN eigenvalues: min %.3e, 2nd %.3e, 3rd %.3e, max %.3e;"
          " cond (excl. smallest) %.1e" % (w[0], w[1], w[2], w[-1],
                                           w[-1] / w[1]))
    print("GN diagonal: min %.3e max %.3e ratio %.0f" % (
      d.min(), d.max(), d.max() / d.min()))
    for name, sel in classes.items():
      idx = np.repeat(np.array(sel), 3)
      print("  diag %-3s mean %.3e" % (name, d[idx].mean()))
    # 3. linear model: g_lin = -H Delta; Jacobi error D^{-1}(H - D) Delta
    g_lin = -Hm @ delta
    cos = g_lin @ g / (np.linalg.norm(g_lin) * np.linalg.norm(g))
    print("linear model: cos(g_lin, g) %.3f, |g|/|g_lin| %.3f" % (
      cos, np.linalg.norm(g) / np.linalg.norm(g_lin)))
    B = block_diag(Hm)
    own = -(d * delta)
    coupling = g_lin - own
    err_jacobi = (Hm - np.diag(d)) @ delta / d
    err_block = np.linalg.solve(B, (Hm - B) @ delta)
    print("  per class, RMS over atoms (mean shift removed):")
    print("    Delta (start error)      ", fmt(class_rms(delta, classes)))
    print("    coupling part of g_lin / own part (ratio of RMS):", " ".join(
      "%s %.2f" % (k, class_rms(coupling, classes)[k] /
                   class_rms(own, classes)[k]) for k in ("all", "mc", "sc", "wat")))
    print("    Jacobi step error        ", fmt(class_rms(err_jacobi, classes)))
    print("    block-Jacobi step error  ", fmt(class_rms(err_block, classes)))
    print("    (GN step error on the linear model is 0 by construction)")
    # 4. one actual step with a line search on the target
    print("one step + exact line search on the target (RMSD after, R after,"
          " step scale, largest shift, evals):")
    before = rmsd_now(fmodel, truth, classes)
    print("    %-14s %s  R %.4f" % ("start", fmt(before), fmodel.r_work()))
    dirs = [("steepest", -g), ("jacobi", -g / d),
            ("block-jacobi", -np.linalg.solve(B, g))]
    for mu in (1e-3, 1e-1):
      dirs.append(("GN mu=%g" % mu, np.linalg.solve(Hm + mu * np.diag(d), -g)))
    for mu in (1e-2, 1e-1, 1.0):
      dirs.append(("Levenb. mu=%g" % mu, np.linalg.solve(
        Hm + mu * d.mean() * np.eye(len(d)), -g)))
    for frac in (0.1, 0.3):
      dirs.append(("jacobi floor %.1f" % frac,
                   -g / np.maximum(d, frac * np.median(d))))
    for name, p in dirs:
      r = line_search_step(calc, fmodel, x0, p, truth, classes)
      print("    %-14s %s  R %.4f  a %.3g  max %.2f A  %d ev" % (
        name, fmt(r), r["r_work"], r["alpha"], r["max_shift"], r["n_eval"]))
    # 5. LM refinement vs lbfgsb trace
    calc.update(flex.double(x0.tolist()))
    rows, n_hess = lm_refine(calc, fmodel, target_name, alpha_beta, truth,
                             classes, cap=cap, damping=damping, mu0=mu0,
                             mu_min=mu_min)
    n_acc = sum(1 for r in rows if r.get("accepted"))
    print("damped GN refinement (%s damping, mu0 %g, mu_min %g, cap %s A): %d"
          " evaluations, %d GN builds, %d accepted steps, final mu %.1e" % (
            damping, mu0, mu_min, cap, rows[-1]["n_eval"], n_hess, n_acc,
            rows[-1].get("mu", float("nan"))))
    print("    %6s  %-28s | %-28s" % ("n_eval", "damped GN: R  rmsd mc sc wat",
                                       "lbfgsb (%s)" % lb_name))
    for n in (0, 2, 3, 5, 10, 26, 52, 78):
      a = at_eval(rows, n)
      line = "    %6d  %.4f %.3f %.3f %.3f %.3f" % (
        a["n_eval"], a["r_work"], a["all"], a["mc"], a["sc"], a["wat"])
      if lb_starts is not None and s < len(lb_starts):
        b = at_eval(lb_starts[s], n)
        line += " | %.4f %.3f %.3f %.3f %.3f (%d)" % (
          b["r_work"], b["rmsd_c"], b["rmsd_mc"], b["rmsd_sc"],
          b["rmsd_wat"], b["n_eval"])
      print(line)
    sys.stdout.flush()

def main():
  d_min = 1.0
  shake = 0.3
  targets = ["ls_wunit_k1", "ml"]
  cap = None
  damping = "marquardt"
  mu0 = 1e-3
  mu_min = 1e-12
  for arg in sys.argv[1:]:
    if arg.startswith("--mu-min="):
      mu_min = float(arg.split("=")[1])
      continue
    if arg == "--levenberg":
      damping = "levenberg"
      continue
    if arg.startswith("--mu0="):
      mu0 = float(arg.split("=")[1])
      continue
    if arg.startswith("--shake="):
      shake = float(arg.split("=")[1])
    elif arg.startswith("--cap="):
      cap = float(arg.split("=")[1])
    elif arg == "--direct":
      H.SF_ALGORITHM = "direct"
    elif arg.startswith("--targets="):
      targets = arg.split("=")[1].split(",")
    else:
      d_min = float(arg)
  for target_name in targets:
    run(d_min, shake, target_name, cap=cap, damping=damping, mu0=mu0,
        mu_min=mu_min)

if __name__ == "__main__":
  main()
