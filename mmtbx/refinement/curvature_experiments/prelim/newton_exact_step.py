# Where does the Gauss-Newton step go wrong?  For start 0 of the wide-B
# setting (LS, direct summation so that gradients are exact):
#   1. exact (observed) vs GN Hessian diagonal per B class
#   2. the GN step error p - Delta projected on the GN eigenvectors, by
#      eigenvalue band, against the model error eps = g + H Delta
#   3. one Newton step with the EXACT Hessian from central finite
#      differences of the gradient (2 x 3n gradient evaluations), with the
#      same exact line search as newton_check.py, per-class RMSD after
# Run with <root>/build/bin/libtbx.python newton_exact_step.py [d_min]
# [--shake=<A>]
import sys, time
import numpy as np
from mmtbx.refinement.curvature_experiments.prelim import h0_xyz as H
from mmtbx.refinement.curvature_experiments.prelim import newton_check as N
from scitbx.array_family import flex

def demean(v):
  a = v.reshape(-1, 3)
  a = a - a.mean(axis=0)
  return a.ravel()

def fd_hessian(calc, x0, h=1e-4):
  n = x0.size
  Hf = np.zeros((n, n))
  for i in range(n):
    xp = x0.copy(); xp[i] += h
    calc.update(flex.double(xp.tolist()))
    gp = np.array(calc.gradients())
    xm = x0.copy(); xm[i] -= h
    calc.update(flex.double(xm.tolist()))
    gm = np.array(calc.gradients())
    Hf[i] = (gp - gm) / (2 * h)
  calc.update(flex.double(x0.tolist()))
  return 0.5 * (Hf + Hf.T)

def run(d_min, shake):
  H.SF_ALGORITHM = "direct"
  target_name = "ls_wunit_k1"
  data = H.make_data(d_min, b_spread=True, shake=shake)
  truth = np.array(data.truth.as_double())
  classes = data.classes
  model, fmodel, calc, alpha_beta = N.setup(data, target_name,
                                            data.sites_cart_list[0])
  print("\n==== %s d_min %.1f shake %.1f start 0, r_work %.4f ====" % (
    target_name, d_min, shake, fmodel.r_work()))
  x0 = np.array(calc.x)
  delta = truth - x0
  g = np.array(calc.gradients())
  gn, exact, info = H.curvature_diagonals(fmodel, target_name, alpha_beta)
  print("1. exact / GN Hessian diagonal per class:")
  for name, sel in classes.items():
    idx = np.repeat(np.array(sel), 3)
    r = exact[idx] / gn[idx]
    print("   %-3s median %.2f  10%% %.2f  90%% %.2f  min %.2f  frac<0 %.2f"
          % (name, np.median(r), np.percentile(r, 10), np.percentile(r, 90),
             r.min(), (exact[idx] < 0).mean()))
  Hm, g_rad = N.gn_matrix(fmodel, target_name, alpha_beta)
  w, V = np.linalg.eigh(Hm)
  d = np.diag(Hm)
  p = np.linalg.solve(Hm + 1e-3 * np.diag(d), -g)
  e = demean(p - delta)
  dl = demean(delta)
  eps = g + Hm @ delta
  ce, cd, cp = V.T @ e, V.T @ dl, V.T @ eps
  print("2. GN step error by eigenvalue band (|eps|/|g| = %.3f):" % (
    np.linalg.norm(eps) / np.linalg.norm(g)))
  order = np.argsort(w)
  n = len(w)
  nb = 4
  for b in range(nb):
    sl = order[1 + b * (n - 1) // nb: 1 + (b + 1) * (n - 1) // nb]
    print("   band %d lambda %.1e..%.1e  |Delta| %.3f  |p - Delta| %.3f"
          "  |eps| %.1e  |eps|/lambda %.3f" % (
            b, w[sl].min(), w[sl].max(), np.linalg.norm(cd[sl]),
            np.linalg.norm(ce[sl]), np.linalg.norm(cp[sl]),
            np.linalg.norm(cp[sl] / w[sl])))
  # which atoms carry the soft eigenvectors?
  soft = order[1:1 + (n - 1) // nb]
  weight = (V[:, soft] ** 2).sum(axis=1).reshape(-1, 3).sum(axis=1)
  for name, sel in classes.items():
    s = np.array(sel)
    print("   softest quarter of eigenvectors: weight on %-3s %.2f"
          " (fraction of atoms %.2f)" % (name, weight[s].sum() / weight.sum(),
                                         s.mean()))
  t0 = time.time()
  He = fd_hessian(calc, x0)
  we = np.linalg.eigvalsh(He)
  print("3. exact Hessian by FD in %.0f s: %d of %d eigenvalues negative,"
        " min %.2e max %.2e; |He - H_GN|_F / |H_GN|_F = %.3f" % (
          time.time() - t0, (we < 0).sum(), n, we.min(), we.max(),
          np.linalg.norm(He - Hm) / np.linalg.norm(Hm)))
  before = N.rmsd_now(fmodel, truth, classes)
  print("   %-22s %s  R %.4f" % ("start", N.fmt(before), fmodel.r_work()))
  dirs = [("steepest", -g), ("GN mu=0.001", p)]
  for mu in (1e-3, 1e-1):
    shift = mu * d - min(0., we.min()) * 1.0
    dirs.append(("exact Newton mu=%g" % mu,
                 np.linalg.solve(He + np.diag(shift), -g)))
  for name, pp in dirs:
    r = N.line_search_step(calc, fmodel, x0, pp, truth, classes)
    print("   %-22s %s  R %.4f  a %.3g  max %.2f A" % (
      name, N.fmt(r), r["r_work"], r["alpha"], r["max_shift"]))
  # exact-Newton step error by GN eigen band
  pe = np.linalg.solve(He + np.diag(1e-3 * d - min(0., we.min())), -g)
  ce2 = V.T @ demean(pe - delta)
  for b in range(nb):
    sl = order[1 + b * (n - 1) // nb: 1 + (b + 1) * (n - 1) // nb]
    print("   band %d |p_exact - Delta| %.3f" % (b, np.linalg.norm(ce2[sl])))
  sys.stdout.flush()

def main():
  d_min = 1.0
  shakes = [0.1, 0.3]
  for arg in sys.argv[1:]:
    if arg.startswith("--shake="):
      shakes = [float(arg.split("=")[1])]
    else:
      d_min = float(arg)
  for shake in shakes:
    run(d_min, shake)

if __name__ == "__main__":
  main()
