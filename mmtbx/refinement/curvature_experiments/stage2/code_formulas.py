# Stage 2, step 4: the per-atom curvature formulas of the three codes
# transcribed and compared with the exact block (step 2) and with the
# GN phase-averaged block (the strong-signal approximation of the
# expected block) on 1yjp.
#
# Phenix: cctbx/xray/curvatures_simple.h is the exact observed diagonal,
#   model term included; shown equal to the exact block in step 2, not
#   repeated here.
# servalcat (src/refine/ll.hpp make_fisher_table_diag_direct +
#   fisher_diag_from_table, refine/xtal.py calc_grad): per atom, with the
#   per-reflection weight w_c = d2ll/d|Fc|^2 (= t2, observed radial),
#     P  = fac sum_h w_c (4 pi^2/3) s^2 q^2 f^2 e^{-B s^2/2}  (each of x,y,z)
#     B  = fac sum_h w_c (1/16) s^4 q^2 f^2 e^{-B s^2/2}
#     Q  = fac sum_h w_c f^2 e^{-B s^2/2}
#     QB = fac sum_h w_c (-1/4) s^2 q f^2 e^{-B s^2/2}
#   fac = order(G) x (2 if non-centrosymmetric); the 2 matches the target
#   convention calc_target() -> ret * 2 (Friedel mates), so the tables are
#   compared with twice our block.
# Randy Read (origin/llgi-target mmtbx/refinement/llgi_curvature.py
#   data_curvatures): xyz only, 40 resolution bins,
#     H = (4 pi^2/3) n_sym q^2 / N_work sum_bins [sum_h I_h s^2] f^2(s_bin) e^{-B s_bin^2/2}
#   with I_h = D^2/V x (1/2 acentric, 1 centric); in mlf terms D^2/V -> a^2/Sigma,
#   which is half the acentric strong-signal radial curvature 2 a^2/Sigma
#   (discrepancy D3).
# Our mlf weights w_h = 1/N_work on the working set are applied to every
# form. Run with build/bin/libtbx.python.
import math
import numpy as np
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
T = AB.T
from cctbx import adptbx

def atom_f2(calc, i):
  """q, B and f(s)^2 e^{-B s^2/2} per reflection for atom i."""
  sc = calc.xrs.scatterers()[i]
  f0 = np.array(calc.reg.gaussian_not_optional(sc.scattering_type)
                .at_d_star_sq(calc.xrs.unit_cell().d_star_sq(calc.indices)))
  b = adptbx.u_as_b(sc.u_iso)
  return sc.occupancy, b, f0 ** 2 * np.exp(-b * calc.s2 / 2)

def servalcat_tables(calc, i, w_c):
  """P, B, Q, QB of servalcat for atom i with per-reflection weight w_c,
  divided by the Friedel factor 2 so that they refer to our target."""
  q, b, f2 = atom_f2(calc, i)
  n_sym = calc.xrs.space_group().order_z()
  s2 = calc.s2
  wf = calc.w * w_c * f2
  P = n_sym * np.sum(wf * (4 * math.pi ** 2 / 3) * s2) * q * q
  B = n_sym * np.sum(wf * s2 * s2 / 16) * q * q
  Q = n_sym * np.sum(wf)
  QB = -n_sym * np.sum(wf * s2 / 4) * q
  return P, B, Q, QB

def randy_curvature(calc, i, info, n_bins=40):
  """data_curvatures of llgi_curvature.py with per-reflection information
  'info' (already including the 1/2 for acentric reflections)."""
  q, b, f2 = atom_f2(calc, i)
  dss = calc.s2
  order = np.argsort(dss)
  n = len(dss)
  sc = calc.xrs.scatterers()[i]
  g = calc.reg.gaussian_not_optional(sc.scattering_type)
  h = 0.0
  for k in range(n_bins):
    sel = order[k * n // n_bins:(k + 1) * n // n_bins]
    if len(sel) == 0: continue
    s2m = dss[sel].mean()
    wsum = np.sum((calc.w * info)[sel] * dss[sel])
    h += wsum * g.at_d_star_sq(s2m) ** 2 * math.exp(-b * s2m / 2)
  n_sym = calc.xrs.space_group().order_z()
  return 4 * math.pi ** 2 / 3 * n_sym * q * q * h

def stats(r):
  r = np.asarray(r)
  return "%.3f (%.3f..%.3f)" % (np.median(r), np.percentile(r, 10), np.percentile(r, 90))

def report(label, fmodel):
  print("=" * 78); print(label)
  calc = AB.atom_block_calculator(fmodel)
  cen = calc.centric
  tan = calc.t1 / calc.fc_abs
  hbar = np.where(cen, calc.t2, 0.5 * (calc.t2 + tan))
  hbar_gn = np.where(cen, calc.gn, 0.5 * calc.gn)
  # Randy's constants in mlf terms: D^2/V -> a^2/Sigma = gn (centric) or gn/2
  # (acentric); then x 1/2 for acentric.
  a2_over_sigma = np.where(cen, calc.gn, 0.5 * calc.gn)
  randy_info = a2_over_sigma * np.where(cen, 1.0, 0.5)
  rows = {k: [] for k in ("svP/ex", "svP/exp", "svB/ex", "svQ/ex", "svQB/ex",
                          "svP(hbar)/ex", "svP(GN)/exp", "randy/ex", "randy/exp",
                          "randy(fix)/exp")}
  n_neg = 0
  for i in range(calc.xrs.scatterers().size()):
    Hd, Hm = calc.blocks(i); H = Hd + Hm
    Hexp = calc.averaged_blocks(i, radial=calc.gn, tangential=np.zeros_like(calc.t1))
    ex = np.array([np.trace(H[:3, :3]) / 3, H[3, 3], H[4, 4], H[3, 4]])
    exp_ = np.array([np.trace(Hexp[:3, :3]) / 3, Hexp[3, 3], Hexp[4, 4], Hexp[3, 4]])
    sv = np.array(servalcat_tables(calc, i, calc.t2))
    if sv[0] <= 0: n_neg += 1
    sv_h = np.array(servalcat_tables(calc, i, hbar))
    sv_gn = np.array(servalcat_tables(calc, i, hbar_gn))
    r = randy_curvature(calc, i, randy_info)
    r_fix = randy_curvature(calc, i, hbar_gn)
    rows["svP/ex"].append(sv[0] / ex[0]); rows["svP/exp"].append(sv[0] / exp_[0])
    rows["svB/ex"].append(sv[1] / ex[1]); rows["svQ/ex"].append(sv[2] / ex[2])
    rows["svQB/ex"].append(sv[3] / ex[3])
    rows["svP(hbar)/ex"].append(sv_h[0] / ex[0]); rows["svP(GN)/exp"].append(sv_gn[0] / exp_[0])
    rows["randy/ex"].append(r / ex[0]); rows["randy/exp"].append(r / exp_[0])
    rows["randy(fix)/exp"].append(r_fix / exp_[0])
  print("  centric fraction of work reflections %.2f; weight of centric in sum w t2 s^2: %.2f" % (
    cen[calc.work].mean(),
    np.sum((calc.w * calc.t2 * calc.s2)[cen]) / np.sum(calc.w * calc.t2 * calc.s2)))
  print("  servalcat tables (Friedel factor removed) / exact block, median (10%..90%) over atoms:")
  for k in ("svP/ex", "svB/ex", "svQ/ex", "svQB/ex"):
    print("    %-14s %s" % (k, stats(rows[k])))
  print("  servalcat P / GN phase-averaged block: %s; atoms with P <= 0: %d" % (stats(rows["svP/exp"]), n_neg))
  print("  servalcat structure with hbar instead of t2 / exact: %s" % stats(rows["svP(hbar)/ex"]))
  print("  servalcat structure with GN hbar / GN phase-averaged: %s" % stats(rows["svP(GN)/exp"]))
  print("  Randy data_curvatures / exact xx: %s;  / GN phase-averaged: %s" % (stats(rows["randy/ex"]), stats(rows["randy/exp"])))
  print("  Randy's form with the corrected constant / GN phase-averaged: %s" % stats(rows["randy(fix)/exp"]))

if __name__ == "__main__":
  for d_min in (1.5, 3.0):
    model, fmodel = T.get_fmodel(d_min=d_min, noise_fraction=0.05)
    report("1yjp, true model, d_min %.1f A" % d_min, fmodel)
  model, fmodel = T.get_fmodel(d_min=1.5, noise_fraction=0.05)
  xrs = fmodel.xray_structure.deep_copy_scatterers()
  xrs.shake_sites_in_place(mean_distance=0.5)
  xrs.shake_adp()
  fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  report("1yjp, shaken model, d_min 1.5 A", fmodel)
