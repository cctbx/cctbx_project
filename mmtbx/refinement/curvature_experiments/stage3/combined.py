# Stage 3, step 4: the combined coordinate Hessian under phenix.refine's
# weights, on 1yjp. Correctness check only; no conditioning claims.
#
# phenix.refine minimises T = wxc * wxc_scale * E_x + wc * E_geom over
# Cartesian shifts, E_x the ml target divided by N_work, E_geom the
# restraint sum divided by the number of restraints (nonbonded included),
# wxc = |grad E_geom| / |grad E_x| on a shaken copy, wxc_scale = 0.5,
# wc = 1. Checks: (1) the calculators.xyz path of the branch reproduces
# the production functional and gradient (fmodels.target_and_gradients +
# restraints_manager_energies_sites) to rounding; (2) the combined exact
# Hessian wx H_x + H_geom, H_x the full stage-2 data Hessian (pair blocks
# and per-atom model term) and H_geom the assembled step-2 exact matrix
# over the number of restraints, agrees with central differences of that
# gradient; (3) the gradient-norm weight against the isotropic-shake
# estimate sigma |H_geom|_F / |g_x|. Illustrations: the shares of the
# combined matrix held by its diagonal, its per-atom blocks and the
# bonded pair pattern; null space and spectrum of the exact and clamped
# Gauss-Newton forms. Run with build/bin/libtbx.python; output combined.out.
import math, random
import numpy as np
import mmtbx.model
import mmtbx.f_model
import mmtbx
import mmtbx.refinement.weights
import mmtbx.refinement.data
import mmtbx.refinement.restraints
import mmtbx.refinement.calculators
from cctbx.array_family import flex
from mmtbx.refinement.curvature_experiments.stage3 import assembly as ASM
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage2 import atom_coupling as AC
from mmtbx.regression import tst_refinement_curvatures as T


class Tee(object):
  def __init__(self, path):
    self.f = open(path, "w")
  def __call__(self, *args):
    s = " ".join(str(a) for a in args)
    print(s); self.f.write(s + "\n"); self.f.flush()


def fresh_fmodel(fmodel0, xrs):
  sfg = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg.algorithm = "direct"
  return mmtbx.f_model.manager(
    f_obs=fmodel0.f_obs(), r_free_flags=fmodel0.r_free_flags(),
    xray_structure=xrs, target_name="ml", sf_and_grads_accuracy_params=sfg)


def data_gradient(fmodel, sites):
  """Cartesian ml gradient (1/N_work) at the given sites, structure restored."""
  xrs0 = fmodel.xray_structure
  xs = xrs0.deep_copy_scatterers()
  xs.set_sites_cart(flex.vec3_double(sites))
  xs.scatterers().flags_set_grads(state=False)
  xs.scatterers().flags_set_grad_site(
    iselection=flex.size_t(range(xs.scatterers().size())))
  fmodel.update_xray_structure(xray_structure=xs, update_f_calc=True)
  g = np.array(fmodel.one_time_gradients_wrt_atomic_parameters(site=True).packed())
  fmodel.update_xray_structure(xray_structure=xrs0, update_f_calc=True)
  return g.reshape(-1, 3)


def geom_gradient(rm, sites):
  e = rm.energies_sites(sites_cart=flex.vec3_double(sites), compute_gradients=True)
  return np.array(list(e.gradients)).ravel(), e.target, e.number_of_restraints


def rel(a, b):
  return np.linalg.norm(a - b) / np.linalg.norm(b)


def census(M, tol=1e-9):
  lam = np.linalg.eigvalsh(0.5 * (M + M.T)); big = abs(lam).max()
  return lam, int((abs(lam) <= tol * big).sum()), int((lam < -tol * big).sum()), lam[lam > tol * big]


def spectrum(label, M, log):
  lam, null, neg, pos = census(M)
  d = np.diag(M); J = M / np.sqrt(np.outer(d, d)); pj = census(J)[3]
  log("  %-30s null %d  neg %d  lam>0 %.2e .. %.2e  median %.2e  kappa %.1e  Jacobi %.1e" % (
    label, null, neg, pos.min(), pos.max(), np.median(pos), pos.max() / pos.min(),
    pj.max() / pj.min()))


def shares(H, n, pattern):
  tot = np.linalg.norm(H) ** 2
  diag = np.linalg.norm(np.diag(H)) ** 2
  B = H.reshape(n, 3, n, 3)
  blocks = sum(np.linalg.norm(B[i, :, i, :]) ** 2 for i in range(n))
  patt = sum(np.linalg.norm(B[i, :, j, :]) ** 2 for i in range(n) for j in range(n)
             if i != j and pattern[i, j])
  return diag / tot, blocks / tot, (blocks + patt) / tot


def main():
  out = "combined.out"
  log = Tee(out)
  flex.set_random_seed(0); random.seed(0)
  model, fmodel0 = T.get_fmodel(1.5, 0.05)
  model.process(make_restraints=True)
  xrs = model.get_xray_structure()
  assert model.get_hd_selection().count(True) == 0
  fmodel = fresh_fmodel(fmodel0, xrs)
  rm = model.get_restraints_manager(); grm = rm.geometry
  uc = xrs.unit_cell()
  sites0 = np.array(xrs.sites_cart()); n = len(sites0)
  log("1yjp, %d atoms, d_min 1.5 A, n_work %d, r_work %.4f" % (
    n, (~fmodel.r_free_flags().data()).count(True), fmodel.r_work()))

  # ---- geometry matrices (step 2), normalised by the restraint count
  terms = list(ASM.proxy_terms(grm, sites0, uc))
  G, Hgn, Hgnc, Hex, count, ncl = ASM.assemble(terms, n)
  g_geom0, e_geom0, N_r = geom_gradient(rm, sites0)
  log("restraint count N_r = %d (bonded %d, nonbonded listings %d); E_geom %.5f" % (
    N_r, count["bond"] + count["angle"] + count["dihedral"] + count["chirality"]
    + count["planarity"], count["nonbonded"], e_geom0))
  Hgeom = ASM.flat(ASM.total(Hex, ASM.TYPES)) / N_r
  Hgeom_gn = ASM.flat(ASM.total(Hgnc, ASM.TYPES)) / N_r
  g_asm = np.concatenate([G[k].ravel() for k in ASM.TYPES]).reshape(len(ASM.TYPES), -1).sum(axis=0) / N_r
  log("assembled normalised geometry gradient vs restraints manager: %.1e" % rel(g_asm, g_geom0))

  # ---- data matrices (stage 2) at the same sites, full data Hessian
  calc = AB.atom_block_calculator(fmodel)
  D = AC.all_derivatives(calc)
  Hx = AC.exact_blocks(calc, D)[:, :3, :, :3].copy()
  for i in range(n):
    Hd, Hm = calc.blocks(i)
    Hx[i, :, i, :] += Hm[:3, :3]
  Hx = Hx.reshape(3 * n, 3 * n)
  Hx_gn = AC.gn_blocks(calc, D, exact_phase=True)[:, :3, :, :3].reshape(3 * n, 3 * n)

  # ---- the weight: gradient norms on a shaken copy
  rng = np.random.RandomState(0)
  sigma = 0.1 / math.sqrt(3)                       # 0.1 A rms displacement
  delta = rng.normal(size=(n, 3)) * sigma
  g_geom_s, _, _ = geom_gradient(rm, sites0 + delta)
  g_x_s = data_gradient(fmodel, sites0 + delta)
  g_x_0 = data_gradient(fmodel, sites0)
  wxc = np.linalg.norm(g_geom_s) / np.linalg.norm(g_x_s)
  wxc_scale = 0.5; wc = 1.0
  wx = wxc * wxc_scale
  log("shake 0.1 A rms: |g_geom| %.3e (at rest %.3e, |H_geom delta| %.3e, sigma |H_geom|_F %.3e)" % (
    np.linalg.norm(g_geom_s), np.linalg.norm(g_geom0),
    np.linalg.norm(Hgeom @ delta.ravel()), sigma * np.linalg.norm(Hgeom)))
  log("               |g_x| %.3e (at rest %.3e, |H_x delta| %.3e)" % (
    np.linalg.norm(g_x_s), np.linalg.norm(g_x_0), np.linalg.norm(Hx @ delta.ravel())))
  # the same data gradient with alpha, beta held at their rest values
  xrs.scatterers().flags_set_grads(state=False)
  xrs.scatterers().flags_set_grad_site(iselection=flex.size_t(range(n)))
  ab = fmodel.alpha_beta()
  functor_rest = fmodel.target_functor(alpha_beta=ab)
  xs = xrs.deep_copy_scatterers(); xs.set_sites_cart(flex.vec3_double(sites0 + delta))
  xs.scatterers().flags_set_grads(state=False)
  xs.scatterers().flags_set_grad_site(iselection=flex.size_t(range(n)))
  fmodel.update_xray_structure(xray_structure=xs, update_f_calc=True)
  g_x_fixed = np.array(functor_rest(compute_gradients=True).d_target_d_site_cart().as_double())
  ab_s = fmodel.alpha_beta(); r_s = fmodel.r_work()
  fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  log("               |g_x| with alpha, beta held at rest %.3e; re-estimated on the shaken model: median beta %.2f -> %.2f, median alpha %.3f -> %.3f, r_work %.3f -> %.3f" % (
    np.linalg.norm(g_x_fixed), np.median(np.array(ab[1].data())), np.median(np.array(ab_s[1].data())),
    np.median(np.array(ab[0].data())), np.median(np.array(ab_s[0].data())), fmodel.r_work(), r_s))
  log("wxc = %.4e (with alpha, beta held: %.4e); isotropic-shake estimate sigma |H_geom|_F / |g_x| = %.4e (held: %.4e); wx = wxc*0.5 = %.4e" % (
    wxc, np.linalg.norm(g_geom_s) / np.linalg.norm(g_x_fixed),
    sigma * np.linalg.norm(Hgeom) / np.linalg.norm(g_x_s),
    sigma * np.linalg.norm(Hgeom) / np.linalg.norm(g_x_fixed), wx))

  # ---- production functional and gradient at the rest sites
  model.set_refine_individual_sites()
  fmodel.xray_structure.scatterers().flags_set_grads(state=False)
  fmodel.xray_structure.scatterers().flags_set_grad_site(
    iselection=flex.size_t(range(n)))
  w = mmtbx.refinement.weights.weights(wx=wxc, wx_scale=wxc_scale, w=wc)
  fmodels = mmtbx.fmodels(fmodel_xray=fmodel)
  fmodels.update_xray_structure(update_f_calc=True)
  tg = fmodels.target_and_gradients(weights=w, compute_gradients=True)
  es = model.restraints_manager_energies_sites(compute_gradients=True)
  f_prod = tg.target() + es.target * wc
  g_prod = np.array(tg.gradients()) + np.array(es.gradients.as_double()) * wc

  # ---- calculators path of the branch
  data = mmtbx.refinement.data.fs(fmodel)
  restr = mmtbx.refinement.restraints.manager(model, use_target=True)
  cx = mmtbx.refinement.calculators.xyz(
    data=data, restraints=restr, data_weight=wx, restraints_weight=wc,
    max_shift=3.0).calculator()
  f_c, g_c = cx.target_and_gradients()
  g_c = np.array(g_c)
  log("production vs calculators path: f %.8e vs %.8e (rel %.1e), gradient rel %.1e" % (
    f_prod, f_c, abs(f_prod - f_c) / abs(f_prod), rel(g_c, g_prod)))

  # ---- combined Hessian against finite differences of the calculator gradient
  Hc = wx * Hx + wc * Hgeom
  Hc_gn = wx * Hx_gn + wc * Hgeom_gn
  x0 = np.array(cx.x); h = 1e-4
  Hfd = np.zeros((3 * n, 3 * n))
  for k in range(3 * n):
    gs = []
    for sgn in (1, -1):
      x = x0.copy(); x[k] += sgn * h
      cx.update(flex.double(list(x)))
      gs.append(np.array(cx.g))
    Hfd[k] = (gs[0] - gs[1]) / (2 * h)
  cx.update(flex.double(list(x0)))
  Hfd = 0.5 * (Hfd + Hfd.T)
  log("combined exact Hessian vs FD of the calculator gradient (h = 1e-4 A): rel %.1e" % rel(Hc, Hfd))
  log("  data part alone vs FD minus geometry: rel %.1e; geometry part vs FD minus data: rel %.1e" % (
    rel(wx * Hx, Hfd - wc * Hgeom), rel(wc * Hgeom, Hfd - wx * Hx)))
  log("  clamped Gauss-Newton form vs exact: rel %.3f (data part %.3f, geometry part %.3f)" % (
    rel(Hc_gn, Hc), rel(Hx_gn, Hx), rel(Hgeom_gn, Hgeom)))

  # ---- illustration: shares and spectra
  pattern = np.zeros((n, n), dtype=bool)
  Bg = Hgeom.reshape(n, 3, n, 3)
  for i in range(n):
    for j in range(n):
      pattern[i, j] = np.abs(Bg[i, :, j, :]).max() > 0
  log("illustration (1yjp only):")
  log("  trace: wx*data %.3e, geometry %.3e, ratio geometry/data %.2f" % (
    np.trace(wx * Hx), np.trace(Hgeom), np.trace(Hgeom) / np.trace(wx * Hx)))
  for label, M in (("combined exact", Hc), ("combined GN", Hc_gn),
                   ("wx*data GN", wx * Hx_gn), ("geometry GN", Hgeom_gn)):
    s = shares(M, n, pattern)
    log("  %-16s Frobenius share: diagonal %.3f, per-atom blocks %.3f, blocks + bonded pairs %.3f" % (
      label, s[0], s[1], s[2]))
  spectrum("combined exact", Hc, log)
  spectrum("combined GN (clamped)", Hc_gn, log)
  spectrum("wx*data GN", wx * Hx_gn, log)
  spectrum("geometry GN", Hgeom_gn + 1e-30 * np.eye(3 * n), log)
  # null vector of the combined GN form against the polar-axis translation
  lam, V = np.linalg.eigh(Hc_gn)
  t_b = np.zeros((n, 3)); t_b[:, 1] = 1; t_b = t_b.ravel() / math.sqrt(n)
  log("  combined GN softest eigenvalue %.2e, overlap with the b translation %.4f" % (
    lam[0], abs(V[:, 0] @ t_b)))


if __name__ == "__main__":
  main()
