# Per-reflection statistics of the mlf target on the 1yjp fixture of
# mmtbx/regression/tst_refinement_curvatures.py, true model, two noise levels.
# Run with build/bin/libtbx.python.
from mmtbx.regression import tst_refinement_curvatures as T
from cctbx.array_family import flex
from mmtbx.refinement import curvatures
for nf in (0.05, 0.5):
  model, fmodel = T.get_fmodel(noise_fraction=nf)
  args = T.mlf_arguments(fmodel)
  f_calc = fmodel.f_model().data(); fc = flex.abs(f_calc)
  a = args["alpha"]; sigma = args["epsilons"] * args["beta"]; cen = args["centric_flags"]
  t1, t2 = curvatures.rice_radial_derivatives(f_obs=args["f_obs"], f_calc_abs=fc, a=a, sigma=sigma, centric_flags=cen)
  gn = 2 * a * a / sigma
  gn.set_selected(cen, (a * a / sigma).select(cen))
  iso = (t2 + t1 / fc) / 2
  zeta = a * fc / flex.sqrt(sigma)
  print("noise %.2f: n=%d (centric %d) d_min=%.2f  k=%.3f  alpha %.3f..%.3f  beta %.2f..%.2f" % (
    nf, fc.size(), cen.count(True), fmodel.f_obs().d_min(), args["scale_factor"],
    flex.min(a), flex.max(a), flex.min(args["beta"]), flex.max(args["beta"])))
  for name, sel in (("acentric", ~cen), ("centric", cen)):
    z = zeta.select(sel); r = (t2 / gn).select(sel); ri = (iso / gn).select(sel)
    zs = sorted(z)
    print("  %-8s zeta quartiles %.1f %.1f %.1f  T''<0: %5.1f%%  mean T''/GN %.3f  mean iso/GN %.3f  mean (T'/fc)/GN %.3f" % (
      name, zs[len(zs)//4], zs[len(zs)//2], zs[3*len(zs)//4], 100.0 * (r < 0).count(True) / r.size(),
      flex.mean(r), flex.mean(ri), flex.mean(((t1 / fc) / gn).select(sel))))
