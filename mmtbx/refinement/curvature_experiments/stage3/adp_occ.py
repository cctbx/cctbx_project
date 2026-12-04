# Stage 3, step 3: ADP restraints and occupancy constraints on 1yjp.
#
# Part A, the isotropic ADP restraint of phenix.refine (cctbx
# adp_iso_local_sphere_restraints_energies): per pair f = w (u_i-u_j)^2 / A,
# A = ((u_i+u_j)/2)^p_a, w = d^-p_d, with the exact 2x2 Hessian and its
# Gauss-Newton (GN) form derived in curvature_derivations.tex. Checks: the
# assembled gradient against cctbx's energies_adp_iso gradient and the
# assembled exact Hessian against central differences of that gradient, at
# the deposited and at shaken u. Measurements: pairs per atom, Frobenius
# share of the diagonal, spectra (null, negative, kappa raw and Jacobi), the
# Rayleigh quotient and null-space projection of the uniform shift, the
# per-pair determinant sign for p_a = 1.03, 1.0, 0.97, the data u-block of
# stage 2 (exact: pair blocks plus the per-atom model term, checked against
# central differences of phenix's gradient; and Gauss-Newton) and the two
# combined, each with its own restraint form, under a wxu-like
# gradient-norm ratio.
# Part B, the sum-to-one occupancy constraint of a two-conformer group:
# an artificial conformer B of one residue, displaced by delta, with
# q_A = 0.6, q_B = 0.4. The reduced curvature of x = q_A (q_B = 1 - x),
# H_x = H_AA + H_BB - 2 H_AB summed over the atoms of each conformer, from
# the exact and GN pair blocks of stage 2, against central differences of
# phenix's occupancy gradient; next to it the diagonal-only estimate that
# drops all pair blocks, and the group (one parameter for all atoms of A)
# curvature against its diagonal-only estimate, at d_min 1.5 and 3.0 A.
# Run with build/bin/libtbx.python; output saved as adp_occ.out.
import math, random
import numpy as np
import mmtbx.model
import mmtbx.refinement.targets
import mmtbx.refinement.adp_refinement
from cctbx import xray, adptbx
from cctbx.array_family import flex
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage2 import atom_coupling as AC
from mmtbx.regression import tst_refinement_curvatures as T

EIGHT_PI_SQ = 8 * math.pi ** 2


class Tee(object):
  def __init__(self, path):
    self.f = open(path, "w")
  def __call__(self, *args):
    s = " ".join(str(a) for a in args)
    print(s); self.f.write(s + "\n"); self.f.flush()


# ---------------------------------------------------------------- part A

def pair_list(grm, xrs, sphere_radius):
  """(i, j, d) for every pair of the plain pair table within the sphere,
  each pair once (j_seq >= i_seq in the table), symmetry mates included."""
  uc = xrs.unit_cell()
  sites = xrs.sites_frac()
  table = grm.plain_pair_sym_table
  out = []
  for i in range(table.size()):
    for j, ops in table[i].items():
      for rt in ops:
        d = uc.orthogonalize(tuple(np.array(sites[i]) - np.array(rt * sites[j])))
        d = math.sqrt(sum(c * c for c in d))
        if d <= sphere_radius and d > 0:
          out.append((i, j, max(d, 0.1)))
  return out


def pair_terms(ui, uj, d, p_d, p_a):
  """f, gradient (2,), exact Hessian (2,2), GN Hessian (2,2) of one pair."""
  w = d ** (-p_d)
  s = ui + uj; delta = ui - uj
  A = (s / 2) ** p_a
  a = p_a * delta / s
  c = p_a * (1 + p_a) * delta ** 2 / s ** 2
  f = w * delta ** 2 / A
  g = (w / A) * np.array([2 * delta - p_a * delta ** 2 / s,
                          -2 * delta - p_a * delta ** 2 / s])
  H = (w / A) * np.array([[2 - 4 * a + c, -2 + c],
                          [-2 + c, 2 + 4 * a + c]])
  gr = A ** -0.5 * np.array([1 - a / 2, -1 - a / 2])     # grad of residual
  Hgn = 2 * w * np.outer(gr, gr)
  return f, g, H, Hgn


def assemble_adp(pairs, u, p_d, p_a):
  n = len(u)
  f = 0.0; g = np.zeros(n); H = np.zeros((n, n)); Hgn = np.zeros((n, n))
  neg_pairs = 0
  for i, j, d in pairs:
    if u[i] < 0 or u[j] < 0 or u[i] + u[j] < 1e-6: continue
    fp, gp, Hp, Hg = pair_terms(u[i], u[j], d, p_d, p_a)
    if np.linalg.det(Hp) < -1e-14 * abs(Hp).max() ** 2: neg_pairs += 1
    f += fp
    # explicit loops: a pair of an atom with its own image has i == j
    for a, ia in enumerate((i, j)):
      g[ia] += gp[a]
      for b, ib in enumerate((i, j)):
        H[ia, ib] += Hp[a, b]
        Hgn[ia, ib] += Hg[a, b]
  return f, g, H, Hgn, neg_pairs


def cctbx_adp(rm, xrs, params):
  e = rm.energies_adp_iso(xray_structure=xrs, parameters=params,
                          use_u_local_only=False, use_hd=False,
                          compute_gradients=True)
  return e.target, np.array(e.gradients), e.number_of_restraints


def set_u(xrs, u):
  xrs.set_u_iso(values=flex.double(list(u)))


def fd_adp_hessian(rm, xrs, params, u, h=1e-6):
  n = len(u); H = np.zeros((n, n))
  for i in range(n):
    gs = []
    for sgn in (1, -1):
      up = u.copy(); up[i] += sgn * h
      set_u(xrs, up)
      gs.append(cctbx_adp(rm, xrs, params)[1])
    H[i] = (gs[0] - gs[1]) / (2 * h)
  set_u(xrs, u)
  return 0.5 * (H + H.T)


def census(M, tol=1e-9):
  lam = np.linalg.eigvalsh(0.5 * (M + M.T))
  big = abs(lam).max()
  null = int((abs(lam) <= tol * big).sum())
  neg = int((lam < -tol * big).sum())
  pos = lam[lam > tol * big]
  return lam, null, neg, pos


def spectrum_line(label, M, log):
  lam, null, neg, pos = census(M)
  d = np.diag(M)
  if (d > 0).all():
    J = M / np.sqrt(np.outer(d, d))
    kJ = census(J)[3]
    kJ = kJ.max() / kJ.min()
  else:
    kJ = float("nan")
  log("  %-34s null %2d  neg %2d  lam>0 %.2e .. %.2e  median %.2e  kappa %.1e  Jacobi %.1e" % (
    label, null, neg, pos.min(), pos.max(), np.median(pos), pos.max() / pos.min(), kJ))
  return lam


def rel(a, b):
  return np.linalg.norm(a - b) / np.linalg.norm(b)


def data_u_blocks(calc):
  """
  Exact and Gauss-Newton u-blocks of the data term. The exact one is the
  stage-2 pair blocks plus the per-atom model term (second derivative of
  F_j with respect to B, zero between atoms); the GN one the exact-phase
  Gauss-Newton pair blocks, the strong-signal weights of the other scripts
  (not the exact Fisher information).

  Parameters
  ----------
  calc : atom_blocks.atom_block_calculator
    Calculator at the state to be measured.

  Returns
  -------
  tuple of numpy.ndarray
    (exact, GN), each (n_atoms, n_atoms) in fmodel atom order and u
    units (u = B / 8 pi^2), with the target's 1/N_work normalisation.
  """
  D = AC.all_derivatives(calc)
  H = AC.exact_blocks(calc, D)[:, 3, :, 3]
  for i in range(H.shape[0]):
    H[i, i] += calc.blocks(i)[1][3, 3]
  Hgn = AC.gn_blocks(calc, D, exact_phase=True)[:, 3, :, 3]
  return H * EIGHT_PI_SQ ** 2, Hgn * EIGHT_PI_SQ ** 2


def fd_data_u_block(calc, atoms=None, h_b=1e-3):
  """
  Rows of the data u-block by central differences of phenix's gradient
  with respect to each atom's B. The perturbations work on copies of the
  structure; the fmodel is left at its initial structure.

  Parameters
  ----------
  calc : atom_blocks.atom_block_calculator
    Calculator with a ``functor`` attribute, the target functor with the
    alpha and beta the calculator uses frozen in.
  atoms : sequence of int, optional
    Atoms whose rows to compute, in fmodel order; all atoms by default.
  h_b : float
    Step in B (A^2).

  Returns
  -------
  numpy.ndarray
    (len(atoms), n_atoms) in fmodel atom order and u units.
  """
  fmodel = calc.fmodel
  xrs0 = fmodel.xray_structure
  n = xrs0.scatterers().size()
  if atoms is None:
    atoms = range(n)
  rows = np.zeros((len(atoms), n))
  for r, i in enumerate(atoms):
    gs = []
    for sgn in (1, -1):
      xr = xrs0.deep_copy_scatterers()
      sc = xr.scatterers()[i]
      sc.u_iso = adptbx.b_as_u(adptbx.u_as_b(sc.u_iso) + sgn * h_b)
      fmodel.update_xray_structure(xray_structure=xr, update_f_calc=True)
      gs.append(AB.phenix_gradient(fmodel, calc.functor)[:, 3])   # d/dB
    rows[r] = (gs[0] - gs[1]) / (2 * h_b)
  fmodel.update_xray_structure(xray_structure=xrs0, update_f_calc=True)
  return rows * EIGHT_PI_SQ ** 2


def adp_report(label, rm, xrs, params, pairs, u, log, norm, calc_data=None,
               perm=None):
  log("-" * 78); log("ADP restraint, " + label)
  p_d, p_a = params.distance_power, params.average_power
  set_u(xrs, u)
  t_cc, g_cc, n_cc = cctbx_adp(rm, xrs, params)
  f, g, H, Hgn, neg_pairs = assemble_adp(pairs, u, p_d, p_a)
  N = len(pairs)
  assert n_cc == N, (n_cc, N)
  log("  pairs %d (%.1f per atom, max %d, %d self-image pairs)" % (
    N, 2.0 * N / len(u), max(np.bincount([p[0] for p in pairs] + [p[1] for p in pairs])),
    sum(1 for p in pairs if p[0] == p[1])))
  f *= norm; g *= norm; H *= norm; Hgn *= norm
  log("  target: mine %.6e cctbx %.6e  abs diff %.1e" % (f, t_cc, abs(f - t_cc)))
  log("  gradient: abs diff %.1e (norm %.2e)" % (np.abs(g - g_cc).max(), np.linalg.norm(g_cc)))
  Hfd = fd_adp_hessian(rm, xrs, params, u)
  log("  exact Hessian vs FD of cctbx gradient: rel %.1e" % rel(H, Hfd))
  log("  GN vs exact (Frobenius): %.3f;  pairs with det < 0: %d of %d" % (
    rel(Hgn, H), neg_pairs, N))
  log("  Frobenius share of the diagonal: exact %.3f  GN %.3f" % (
    np.linalg.norm(np.diag(H)) ** 2 / np.linalg.norm(H) ** 2,
    np.linalg.norm(np.diag(Hgn)) ** 2 / np.linalg.norm(Hgn) ** 2))
  lam = spectrum_line("exact", H, log)
  lamg = spectrum_line("GN", Hgn, log)
  n = len(u); one = np.ones(n) / math.sqrt(n)
  w_, V = np.linalg.eigh(H)
  log("  uniform shift: Rayleigh quotient exact %.2e GN %.2e (lam_max %.2e); overlap with softest mode %.3f" % (
    one @ H @ one, one @ Hgn @ one, w_.max(), abs(one @ V[:, 0])))
  # participation of the softest / stiffest modes
  for k, name in ((0, "softest"), (n - 1, "stiffest")):
    v = V[:, k] ** 2
    log("  %s mode lam %.2e: atoms holding 90%% of it: %d" % (
      name, w_[k], int((np.cumsum(np.sort(v)[::-1]) < 0.9).sum() + 1)))
  # average-power variants
  for pa in (1.03, 1.0, 0.97):
    _, _, Hx, _, nx = assemble_adp(pairs, u, p_d, pa)
    lx, nullx, negx, posx = census(Hx)
    log("  p_a = %.2f: pairs with det < 0 %3d, assembled negative %2d, null %2d, min eigen %.2e" % (
      pa, nx, negx, nullx, lx.min()))
  if calc_data is not None:
    # data u-block: exact (pair blocks plus model term) and Gauss-Newton
    Hd, Hd_gn = data_u_blocks(calc_data)
    log("  data u-block exact vs FD of phenix's gradient: rel %.1e" % rel(
      Hd, fd_data_u_block(calc_data)))
    Hd = Hd[perm][:, perm]
    Hd_gn = Hd_gn[perm][:, perm]
    spectrum_line("data u-block (exact, 1/N_work)", Hd, log)
    spectrum_line("data u-block (GN, 1/N_work)", Hd_gn, log)
    log("  trace: restraint %.3e  data %.3e  ratio %.2e" % (
      np.trace(H), np.trace(Hd), np.trace(H) / np.trace(Hd)))
    # a wxu-like ratio: gradient norms after a +-10 A^2 B shake
    rng = np.random.RandomState(1)
    b = adptbx.u_as_b(1.0) * u
    bs = np.maximum(b + rng.uniform(-10, 10, size=n), 1.0)
    us = bs / EIGHT_PI_SQ
    set_u(xrs, us)
    _, gr_s, _ = cctbx_adp(rm, xrs, params)
    set_u(xrs, u)
    functor = calc_data.functor
    xr = calc_data.fmodel.xray_structure.deep_copy_scatterers()
    xr0 = calc_data.fmodel.xray_structure
    xr.set_u_iso(values=flex.double(list(us[np.argsort(perm)])))
    calc_data.fmodel.update_xray_structure(xray_structure=xr, update_f_calc=True)
    gx = AB.phenix_gradient(calc_data.fmodel, functor)[:, 3] * EIGHT_PI_SQ
    calc_data.fmodel.update_xray_structure(xray_structure=xr0, update_f_calc=True)
    wxu = np.linalg.norm(gr_s) / np.linalg.norm(gx)
    log("  wxu-like ratio |g_restr|/|g_data| at B shaken by +-10: %.3e" % wxu)
    Hc = wxu * Hd + H
    spectrum_line("wxu*data + restraint (both exact)", Hc, log)
    Hcg = wxu * Hd_gn + Hgn
    spectrum_line("wxu*data + restraint (both GN)", Hcg, log)
    log("  combined: Frobenius share of the diagonal %.3f; share of restraint in trace %.3f" % (
      np.linalg.norm(np.diag(Hc)) ** 2 / np.linalg.norm(Hc) ** 2,
      np.trace(H) / np.trace(Hc)))


# ---------------------------------------------------------------- part B

def two_conformer_structure(xrs, sel, delta, direction, qa=0.6):
  """Copy of xrs with the atoms in sel duplicated, displaced by delta along
  direction (Cartesian, A), occupancies qa and 1 - qa. Returns the new
  structure and the index lists of conformers A and B."""
  xs = xrs.deep_copy_scatterers()
  uc = xs.unit_cell()
  scs = xs.scatterers()
  new = flex.xray_scatterer()
  A = list(sel); B = []
  shift = np.array(direction) / np.linalg.norm(direction) * delta
  for i in A:
    sc = scs[i]
    sc.occupancy = qa
    site = np.array(uc.orthogonalize(sc.site)) + shift
    c = sc.customized_copy(site=uc.fractionalize(tuple(site)), occupancy=1 - qa)
    new.append(c)
  n0 = scs.size()
  xs.add_scatterers(new)
  B = list(range(n0, n0 + len(A)))
  return xs, A, B


def occ_report(d_min, sel, deltas, log):
  log("=" * 78)
  log("occupancy constraint, d_min %.1f A, two-conformer group of %d atoms" % (
    d_min, len(sel)))
  flex.set_random_seed(0); random.seed(0)
  model, fmodel = T.get_fmodel(d_min, 0.05)
  xrs0 = fmodel.xray_structure
  log("  %-6s | %10s %10s %10s | %10s %10s | %10s %10s | %8s %8s" % (
    "delta", "H_x exact", "H_x FD", "H_x GN", "diag-only", "ratio",
    "group A", "diag-only", "rel FD", "n_work"))
  for delta in deltas:
    xs, A, B = two_conformer_structure(xrs0, sel, delta, (1.0, 1.0, 1.0))
    fmodel.update_xray_structure(xray_structure=xs, update_f_calc=True)
    calc = AB.atom_block_calculator(fmodel)
    D = AC.all_derivatives(calc)
    Hq = AC.exact_blocks(calc, D)[:, 4, :, 4]
    Hg = AC.gn_blocks(calc, D, exact_phase=True)[:, 4, :, 4]
    def reduced(M):
      return (M[np.ix_(A, A)].sum() + M[np.ix_(B, B)].sum()
              - 2 * M[np.ix_(A, B)].sum())
    def diag_only(M):
      d = np.diag(M); return d[A].sum() + d[B].sum()
    hx = reduced(Hq); hxg = reduced(Hg); hd = diag_only(Hq)
    grpA = Hq[np.ix_(A, A)].sum(); grpA_d = np.diag(Hq)[A].sum()
    # finite differences of phenix's gradient in x = q_A
    alpha, beta = fmodel.alpha_beta()
    functor = mmtbx.refinement.targets.target_functor(
      manager=fmodel, alpha_beta=(alpha, beta))
    h = 1e-3; gs = []
    for sgn in (1, -1):
      xr = xs.deep_copy_scatterers()
      occ = xr.scatterers().extract_occupancies()
      for i in A: occ[i] = 0.6 + sgn * h
      for i in B: occ[i] = 0.4 - sgn * h
      xr.set_occupancies(occ)
      fmodel.update_xray_structure(xray_structure=xr, update_f_calc=True)
      g = AB.phenix_gradient(fmodel, functor)[:, 4]
      gs.append(g[A].sum() - g[B].sum())
    fmodel.update_xray_structure(xray_structure=xs, update_f_calc=True)
    hfd = (gs[0] - gs[1]) / (2 * h)
    log("  %6.2f | %10.4e %10.4e %10.4e | %10.4e %10.2f | %10.4e %10.4e | %8.1e %8d" % (
      delta, hx, hfd, hxg, hd, hd / hx if hx != 0 else float("inf"),
      grpA, grpA_d, abs(hx - hfd) / abs(hfd), int(calc.work.sum())))
  fmodel.update_xray_structure(xray_structure=xrs0, update_f_calc=True)


# ---------------------------------------------------------------- main

def main():
  out = "adp_occ.out"
  log = Tee(out)
  flex.set_random_seed(0); random.seed(0)
  model, fmodel = T.get_fmodel(1.5, 0.05)
  sites_ref = np.array(fmodel.xray_structure.sites_cart())
  model.process(make_restraints=True)
  rm = model.get_restraints_manager()
  xrs = model.get_xray_structure()
  xray.set_scatterer_grad_flags(scatterers=xrs.scatterers(), u_iso=True)
  params = mmtbx.refinement.adp_refinement.adp_restraints_master_params.extract().iso
  pairs = pair_list(rm.geometry, xrs, params.sphere_radius)
  u0 = np.array(xrs.extract_u_iso_or_u_equiv())
  log("1yjp: %d atoms, u range %.3f .. %.3f A^2 (B %.1f .. %.1f); sphere %.1f A, p_d %.2f, p_a %.2f" % (
    len(u0), u0.min(), u0.max(), adptbx.u_as_b(u0.min()), adptbx.u_as_b(u0.max()),
    params.sphere_radius, params.distance_power, params.average_power))
  # processed order -> fmodel order
  sites = np.array(xrs.sites_cart())
  dist = np.linalg.norm(sites[:, None, :] - sites_ref[None, :, :], axis=2)
  perm = dist.argmin(axis=1)
  assert dist.min(axis=1).max() < 1e-6 and len(set(perm)) == len(perm)
  calc = AB.atom_block_calculator(fmodel)
  alpha, beta = fmodel.alpha_beta()
  calc.functor = mmtbx.refinement.targets.target_functor(
    manager=fmodel, alpha_beta=(alpha, beta))
  # cctbx divides target and gradient by the number of restraints
  t_cc = cctbx_adp(rm, xrs, params)[0]
  f_raw = assemble_adp(pairs, u0, params.distance_power, params.average_power)[0]
  norm = 1.0 / len(pairs)
  assert abs(f_raw * norm - t_cc) < 1e-12 * t_cc, (f_raw * norm, t_cc)
  adp_report("deposited u", rm, xrs, params, pairs, u0, log, norm, calc, perm)
  rng = np.random.RandomState(0)
  u1 = u0 * (1 + 0.3 * rng.uniform(-1, 1, size=len(u0)))
  adp_report("u shaken by +-30%", rm, xrs, params, pairs, u1, log, norm)
  u2 = np.full(len(u0), u0.mean())
  adp_report("uniform u", rm, xrs, params, pairs, u2, log, norm)
  set_u(xrs, u0)
  # part B: residue 4 (GLN) of 1yjp
  hier = model.get_hierarchy()
  sel = [a.i_seq for a in hier.atoms() if a.parent().parent().resseq_as_int() == 4]
  sel = [int(perm[i]) for i in sel]
  for d_min in (1.5, 3.0):
    occ_report(d_min, sel, (0.0, 0.25, 0.5, 1.0, 2.0), log)


if __name__ == "__main__":
  main()
