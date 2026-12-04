# Stage 2, step 2: the per-atom 5x5 block (x, y, z, B, q) of the mlf target
# Hessian on 1yjp.
#
# For each reflection h (working set, weight w = 1/N_work) and atom j:
#   data term   H_d[p,p'] = w [ t2 Re(D_p e^{-i phi}) Re(D_p' e^{-i phi})
#                            + (t1/fc) Im(D_p e^{-i phi}) Im(D_p' e^{-i phi}) ]
#   model term  H_m[p,p'] = w t1 Re(S_pp' e^{-i phi})
# with D_p = dF_j/dp, S_pp' = d2F_j/dp dp' (step 1), phi the phase of the
# total F_c, and t1, t2 the radial derivatives of stage 1.
# Checks: (1) H_d + H_m against finite differences of phenix's own gradient
# (fixed alpha, beta); (2) the diagonal against cctbx's curvatures_simple;
# (3) the size of the model term and of the x-B, x-q cross terms, the B-q
# correlation, the anisotropy of the xx block, and the error of the
# phase-averaged forms (isotropic mean (t2 + t1/fc)/2, full 3x3 s s^T) and
# of the direction-averaged scalar (4 pi^2/3) s^2, and of t2-only weights.
# True model and a shaken model. Run with build/bin/libtbx.python.
import math
import numpy as np
from mmtbx.regression import tst_refinement_curvatures as T
from cctbx import xray, adptbx
from cctbx.array_family import flex
from mmtbx.refinement import curvatures
import mmtbx.refinement.targets

EIGHT_PI_SQ = 8 * math.pi ** 2
PICK = (0, 10, 30, 58, 62)

class atom_block_calculator(object):
  """Exact per-atom blocks from the step-1 formulas (numpy)."""

  def __init__(self, fmodel, alpha_beta=None):
    """alpha_beta: the (alpha, beta) arrays the target functor froze; by
    default re-estimated from the present fmodel (as the weight
    calculation does)."""
    self.fmodel = fmodel
    xrs = fmodel.xray_structure
    self.xrs = xrs
    args = T.mlf_arguments(fmodel)
    if alpha_beta is not None:
      args["alpha"] = alpha_beta[0].data()
      args["beta"] = alpha_beta[1].data()
    self.args = args
    f_model = fmodel.f_model()
    self.indices = f_model.indices()
    self.fc = np.array(f_model.data())
    # Real data carry a scale and a bulk-solvent term: F_model = k_model
    # (F_calc + sum k_mask F_mask) with k_model = k_isotropic k_anisotropic
    # k_isotropic_exp, i.e. fmodel.k_total() without its scale_k1 factor,
    # which f_model() does not apply (checked: F_model == F_calc exactly
    # on an unscaled fmodel whose scale_k1 is 0.957).  The mask does not
    # move with the atoms, so every atomic derivative is k_model times the
    # unscaled one; the synthetic fixture has k_model = 1 and no mask.
    self.k_total = np.array(fmodel.k_total()) / fmodel.scale_k1()
    self.f_bulk = self.fc - self.k_total * np.array(fmodel.f_calc().data())
    k = args["scale_factor"]
    if k <= 0: k = 1.0
    assert k == 1.0
    a = args["alpha"] * k
    sigma = args["epsilons"] * args["beta"] * (k * k)
    t1, t2 = curvatures.rice_radial_derivatives(
      f_obs=args["f_obs"], f_calc_abs=flex.abs(f_model.data()), a=a,
      sigma=sigma, centric_flags=args["centric_flags"])
    self.work = np.array(~args["r_free_flags"])
    self.w = self.work / float(self.work.sum())
    self.t1 = np.array(t1); self.t2 = np.array(t2)
    self.fc_abs = np.abs(self.fc)
    self.phase = np.exp(-1j * np.angle(self.fc))
    uc = xrs.unit_cell()
    self.gn = np.array(2 * a * a / sigma)
    cen = np.array(args["centric_flags"])
    self.gn[cen] = np.array(a * a / sigma)[cen]
    self.centric = cen
    self.O = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
    self.Fm = np.array(uc.fractionalization_matrix()).reshape(3, 3)
    self.ops = [(np.array(op.r().as_double()).reshape(3, 3),
                 np.array(op.t().as_double())) for op in xrs.space_group()]
    self.H = np.array([list(h) for h in self.indices], dtype=float)
    self.s2 = np.array([uc.d_star_sq(h) for h in self.indices])
    self.reg = xrs.scattering_type_registry()

  def derivatives(self, i):
    """D_p (5 complex arrays over reflections) and S_pp' (5x5 of arrays).
    F_j = q F_1 is linear in the occupancy q, so the occupancy entries are
    the unit-occupancy contribution F_1 and its x and B derivatives, which
    are finite (and generally nonzero) at q = 0."""
    sc = self.xrs.scatterers()[i]
    f0 = np.array(self.reg.gaussian_not_optional(sc.scattering_type)
                  .at_d_star_sq(self.xrs.unit_cell().d_star_sq(self.indices)))
    b = adptbx.u_as_b(sc.u_iso); q = sc.occupancy
    xf = np.array(sc.site)
    n = len(self.indices)
    F1 = np.zeros(n, dtype=complex)
    dF1dx = np.zeros((3, n), dtype=complex)
    d2F1dx2 = np.zeros((3, 3, n), dtype=complex)
    for R, t in self.ops:
      alpha = 2 * np.pi * (self.H @ (R @ xf + t))
      G = f0 * np.exp(-b * self.s2 / 4) * np.exp(1j * alpha) * self.k_total
      S = ((self.H @ R) @ self.Fm).T                     # (3, n)
      F1 += G
      dF1dx += 2j * np.pi * S * G
      d2F1dx2 += -4 * np.pi ** 2 * S[:, None, :] * S[None, :, :] * G
    s2 = self.s2
    Fj = q * F1
    dFdx = q * dF1dx
    D = [dFdx[0], dFdx[1], dFdx[2], -s2 / 4 * Fj, F1]
    S2 = [[None] * 5 for _ in range(5)]
    for a_ in range(3):
      for b_ in range(3):
        S2[a_][b_] = q * d2F1dx2[a_, b_]
      S2[a_][3] = S2[3][a_] = -s2 / 4 * dFdx[a_]
      S2[a_][4] = S2[4][a_] = dF1dx[a_]
    S2[3][3] = (s2 / 4) ** 2 * Fj
    S2[4][4] = np.zeros(n, dtype=complex)
    S2[3][4] = S2[4][3] = -s2 / 4 * F1
    return Fj, D, S2

  def blocks(self, i, radial=None, tangential=None):
    """Data and model terms of the 5x5 block of atom i. radial/tangential
    override t2 and t1/fc (per-reflection arrays) for the approximations."""
    Fj, D, S2 = self.derivatives(i)
    t2 = self.t2 if radial is None else radial
    tan = self.t1 / self.fc_abs if tangential is None else tangential
    Dr = [(d * self.phase).real for d in D]
    Di = [(d * self.phase).imag for d in D]
    Hd = np.zeros((5, 5)); Hm = np.zeros((5, 5))
    for p in range(5):
      for pp in range(5):
        Hd[p, pp] = np.sum(self.w * (t2 * Dr[p] * Dr[pp] + tan * Di[p] * Di[pp]))
        Hm[p, pp] = np.sum(self.w * self.t1 * (S2[p][pp] * self.phase).real)
    return Hd, Hm

  def averaged_blocks(self, i, radial=None, tangential=None, scalar_xx=False):
    """Phase-averaged block: every entry built from the isotropic mean
    (t2 + t1/fc)/2 for acentric reflections, t2 for centric ones (where
    every derivative is collinear with F_c), and |D_p||D_p'| with the sign
    of the same-phase products; x-B and x-q zero, model term zero.
    scalar_xx replaces s s^T by s^2/3."""
    Fj, D, S2 = self.derivatives(i)
    t2 = self.t2 if radial is None else radial
    tan = self.t1 / self.fc_abs if tangential is None else tangential
    hbar = np.where(self.centric, t2, 0.5 * (t2 + tan))
    c = self.w * hbar * np.abs(Fj) ** 2
    c1 = self.w * hbar * np.abs(D[4]) ** 2      # unit occupancy, F_j = q F_1
    sc = self.xrs.scatterers()[i]
    q = sc.occupancy; s2 = self.s2
    H = np.zeros((5, 5))
    # xx: sum over copies of 4 pi^2 s_m s_m^T |G_m|^2 ~ |F_j|^2 times the
    # per-copy s s^T; with the copies' cross terms dropped this is
    # n_sym-fold the P1 value. We use the exact |dF/dx|^2 structure instead:
    for a_ in range(3):
      for b_ in range(3):
        H[a_, b_] = np.sum(self.w * hbar * (D[a_] * np.conj(D[b_])).real)
    if scalar_xx:
      tr = np.trace(H[:3, :3])
      H[:3, :3] = np.eye(3) * tr / 3
    H[3, 3] = np.sum(c * (s2 / 4) ** 2)
    H[4, 4] = np.sum(c1)
    H[3, 4] = H[4, 3] = -q * np.sum(c1 * s2 / 4)
    return H

def phenix_gradient(fmodel, functor):
  xray.set_scatterer_grad_flags(scatterers=fmodel.xray_structure.scatterers(),
                                site=True, u_iso=True, occupancy=True)
  tg = functor(compute_gradients=True)
  g = np.array(tg.gradients_wrt_atomic_parameters().packed())
  g = g.reshape(-1, 5)                       # site(3), u_iso, occupancy
  g[:, 3] /= EIGHT_PI_SQ                     # d/du -> d/dB
  return g

def fd_block(fmodel, functor, i, hx=1e-3, hB=0.05, hq=0.005):
  """Finite-difference Hessian rows of atom i (5 x n_params) from phenix's
  gradient at fixed alpha, beta."""
  xrs0 = fmodel.xray_structure
  rows = []
  for p in range(5):
    gs = []
    for sign in (1, -1):
      xrs = xrs0.deep_copy_scatterers()
      sc = xrs.scatterers()[i]
      if p < 3:
        sites = xrs.sites_cart(); x = list(sites[i]); x[p] += sign * hx
        sites[i] = tuple(x); xrs.set_sites_cart(sites); h = hx
      elif p == 3:
        sc.u_iso = adptbx.b_as_u(adptbx.u_as_b(sc.u_iso) + sign * hB); h = hB
      else:
        sc.occupancy += sign * hq; h = hq
      fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
      gs.append(phenix_gradient(fmodel, functor))
    rows.append((gs[0] - gs[1]) / (2 * h))
  fmodel.update_xray_structure(xray_structure=xrs0, update_f_calc=True)
  return np.array(rows)                      # (5, n_atoms, 5)

def cctbx_diagonal(calc, i):
  """Hessian diagonal of atom i from cctbx curvatures_simple with the
  stage-1 (daa, dbb, dab)."""
  args = calc.args
  f_model = calc.fmodel.f_model()
  hess = curvatures.mlf_hessians_work(f_calc=f_model.data(), **args)
  grads = xray.mlf_target_and_gradients(
    f_calc=f_model.data(), compute_gradients=True, **args).gradients_work()
  work = ~args["r_free_flags"]
  gact = calc.xrs.grads_and_curvs_target_simple(
    miller_indices=f_model.indices().select(work), da_db=grads,
    daa_dbb_dab=hess)
  c = np.array(gact.curvs).reshape(-1, 7)    # site(3), u_iso, occ, fp, fdp
  d = c[i, :5].copy()
  d[3] /= EIGHT_PI_SQ ** 2
  return d

def rel(a, b):
  return np.abs(a - b).max() / np.abs(b).max()

def report(label, fmodel):
  print("=" * 78); print(label)
  calc = atom_block_calculator(fmodel)
  print("r_work %.4f  alpha %.3f..%.3f  beta %.2f..%.2f  median zeta %.1f" % (
    fmodel.r_work(), flex.min(calc.args["alpha"]), flex.max(calc.args["alpha"]),
    flex.min(calc.args["beta"]), flex.max(calc.args["beta"]),
    np.median((np.array(calc.args["alpha"]) * calc.fc_abs
               / np.sqrt(np.array(calc.args["epsilons"] * calc.args["beta"])))[calc.work])))
  alpha, beta = fmodel.alpha_beta()
  functor = mmtbx.refinement.targets.target_functor(manager=fmodel,
                                                    alpha_beta=(alpha, beta))
  print("%4s | %9s %9s %9s | %8s %8s %8s | %7s %7s | %7s %7s %7s %7s" % (
    "atom", "exact-FD", "diag-cctbx", "modelfrac", "xB/geo", "xq/geo", "Bq corr",
    "xx aniso", "", "avg3x3", "scalar", "t2only", "GN"))
  for i in PICK:
    Hd, Hm = calc.blocks(i)
    H = Hd + Hm
    fd = fd_block(fmodel, functor, i)[:, i, :]
    e_fd = rel(H, 0.5 * (fd + fd.T))
    # cctbx returns site curvatures per fractional coordinate
    mine = np.concatenate([np.diag(calc.O.T @ H[:3, :3] @ calc.O), [H[3, 3], H[4, 4]]])
    e_cc = np.abs(cctbx_diagonal(calc, i) / mine - 1).max()
    model_frac = np.abs(Hm).max() / np.abs(Hd).max()
    geo_xB = np.abs(H[:3, 3]).max() / math.sqrt(np.trace(H[:3, :3]) / 3 * H[3, 3])
    geo_xq = np.abs(H[:3, 4]).max() / math.sqrt(np.trace(H[:3, :3]) / 3 * H[4, 4])
    corr_Bq = H[3, 4] / math.sqrt(H[3, 3] * H[4, 4])
    ev = np.linalg.eigvalsh(H[:3, :3])
    aniso = ev.max() / ev.min()
    def err(Happrox):
      # relative error of the four surviving blocks against the exact block
      ref = np.array([np.trace(H[:3, :3]), H[3, 3], H[4, 4], H[3, 4]])
      got = np.array([np.trace(Happrox[:3, :3]), Happrox[3, 3], Happrox[4, 4], Happrox[3, 4]])
      return np.abs(got / ref - 1).max()
    e_avg = err(calc.averaged_blocks(i))
    e_sca = err(calc.averaged_blocks(i, scalar_xx=True))
    e_t2 = err(calc.averaged_blocks(i, tangential=np.zeros_like(calc.t1)))
    e_gn = err(calc.averaged_blocks(i, radial=calc.gn, tangential=np.zeros_like(calc.t1)))
    print("%4d | %9.1e %9.1e %9.3f | %8.3f %8.3f %8.3f | %7.2f %7s | %7.3f %7.3f %7.3f %7.3f" % (
      i, e_fd, e_cc, model_frac, geo_xB, geo_xq, corr_Bq, aniso, "", e_avg, e_sca, e_t2, e_gn))
  # whole-structure statistics of the approximations
  rows = []
  for i in range(calc.xrs.scatterers().size()):
    Hd, Hm = calc.blocks(i); H = Hd + Hm
    Ha = calc.averaged_blocks(i)
    prod = H[3, 3] * H[4, 4]
    rows.append([np.trace(Ha[:3, :3]) / np.trace(H[:3, :3]), Ha[3, 3] / H[3, 3],
                 Ha[4, 4] / H[4, 4], Ha[3, 4] / H[3, 4],
                 H[3, 4] / math.sqrt(prod) if prod > 0 else np.nan,
                 np.abs(Hm).max() / np.abs(Hd).max()])
  rows = np.array(rows)
  print("all atoms: averaged/exact  xx %.3f+-%.3f  BB %.3f+-%.3f  qq %.3f+-%.3f  Bq %.3f+-%.3f | Bq corr %.3f+-%.3f | model frac %.3f+-%.3f" % tuple(
    v for k in range(6) for v in (np.nanmean(rows[:, k]), np.nanstd(rows[:, k]))))

if __name__ == "__main__":
  model, fmodel = T.get_fmodel(noise_fraction=0.05)
  report("1yjp, true model, 5%% noise, %d reflections" % fmodel.f_obs().size(), fmodel)
  xrs = fmodel.xray_structure.deep_copy_scatterers()
  xrs.shake_sites_in_place(mean_distance=0.5)
  xrs.shake_adp()
  fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  report("1yjp, shaken model (0.5 A mean shift, shaken B)", fmodel)
