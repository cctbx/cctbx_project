# Stage 4, refinement trials: the check that the deposited model is not
# the minimum of our target. B-only refinement of 1yjo at the deposited
# sites with B shaken by +-10 A^2 (seed 0): L-BFGS-B run to convergence
# (100 iterations) against Newton steps with the GN u-diagonal + ADP
# restraint pair matrix, plain, with servalcat's 30 A^2 clip, and with
# Marquardt damping. All reach the same point (same target), whose RMS B
# difference to the deposited values is 3.1 A^2: that difference is a
# property of the target, not of the minimizer, so restrained_trials.py
# measures distances to a converged reference instead.
# Run with build/bin/libtbx.python b_only_check.py; output b_only_check.out.
import numpy as np
from mmtbx.refinement.curvature_experiments.stage4 import (
  restrained_trials as RT)
from cctbx.array_family import flex
from scitbx import minimizers
import scipy.linalg


def b_range(fmodel):
  b = np.array(fmodel.xray_structure.extract_u_iso_or_u_equiv()) * RT.EIGHT_PI_SQ
  return b.min(), b.max()


def main():
  log = RT.Tee("b_only_check.out")
  name, pdb, mtz = RT.S.CASES[0]
  RT.SHAKE_SITES = 0.0
  for variant in ("lbfgsb_100", "newton_u", "newton_u_clip", "newton_u_lm"):
    model, fmodel = RT.setup(name, pdb, mtz)
    xrs0 = fmodel.xray_structure
    truth_sites = np.array(xrs0.sites_cart())
    truth_b = np.array(xrs0.extract_u_iso_or_u_equiv()) * RT.EIGHT_PI_SQ
    RT.shake_in_place(model, fmodel, 0)
    tr = RT.trace(fmodel, truth_sites, truth_b, RT.S.atom_classes(model))
    tr.record()
    wx, wxu = RT.phenix_weights(model, fmodel)
    calc = RT.target(model, fmodel, "adp", wxu, 1.0, tr)
    log("%s: start err_B %.2f (to deposited B) r_work %.4f target %.6f B %.1f..%.1f wxu %.3e" % (
      (variant, tr.rows[-1]["err_b"], fmodel.r_work(), calc.t) + b_range(fmodel) + (wxu,)))
    if variant == "lbfgsb_100":
      minimizers.lbfgs(calculator=calc, max_iterations=100, mode="lbfgsb")
      r = tr.rows[-1]
      log("  n_eval %3d err_B %.2f r_work %.4f target %.6f (data %.6f adp %.6f) B %.1f..%.1f" % (
        (r["n_eval"], r["err_b"], r["r_work"], calc.t, calc.t_data, calc.t_adp) + b_range(fmodel)))
      continue
    mb = RT.matrices(calc, log)
    x = np.array(calc.x); f = calc.t; g = np.array(calc.g); mu = 0.1
    for k in range(12):
      mats = mb.build(need_full=False, need_u=True)
      A = wxu * np.diag(mats["Hu_diag"]) + mats["Ha"]
      if variant == "newton_u_lm":
        D = np.diag(A).copy()
        while True:
          d = scipy.linalg.solve(A + mu * np.diag(D), -g, assume_a="pos")
          calc.update(flex.double(x + d))
          if calc.t < f:
            mu = max(mu / 3, 1e-9); break
          mu *= 4
      else:
        d = scipy.linalg.solve(A, -g, assume_a="pos")
        if variant == "newton_u_clip":
          d = np.clip(d, -RT.SERVAL_CLIP_U, RT.SERVAL_CLIP_U)
        for i in range(4):
          calc.update(flex.double(x + d * 0.5 ** i))
          if calc.t < f: break
      x = np.array(calc.x); f = calc.t; g = np.array(calc.g)
      r = tr.rows[-1]
      log("  step %2d err_B %.2f r_work %.4f target %.6f (data %.6f adp %.6f) |g| %.1e max|dB| %6.2f B %.1f..%.1f" % (
        (k + 1, r["err_b"], r["r_work"], calc.t, calc.t_data, calc.t_adp,
         np.linalg.norm(g), np.abs(d).max() * RT.EIGHT_PI_SQ) + b_range(fmodel)))


if __name__ == "__main__":
  main()
