# Stage 4, measurement 1: the combined (data + restraint) Gauss-Newton
# matrix on 1yjp with increasingly non-uniform B, true and shaken models.
#
# For each B truth (uniform 20; deposited; prelim classes mc 10 / sc 40-80 /
# wat 80-120; wider mc 10 / sc 40-150 / wat 100-200) synthetic amplitudes
# are made from the model (direct summation, 5 % noise, ml target), and at
# the true model and at a shaken start (sites 0.3 A, B +-10 A^2) the script
# measures, with phenix.refine's own weights (wxc on a 0.1 A isotropic
# shake with alpha, beta re-estimated; wxu on a +-10 A^2 B shake):
#   - per-atom balance of wx*data against geometry curvature, by atom class;
#   - the spread of the per-atom data curvature across atoms;
#   - condition number of the combined xyz GN matrix raw, after Jacobi
#     (option a), after per-atom 3x3 block scaling (option b), and after
#     the servalcat-structure preconditioner (geometry pair blocks + data
#     per-atom blocks; a stand-in for option c);
#   - PCG iterations on the full combined GN system with those three
#     preconditioners, right-hand side = the actual combined gradient;
#   - negative directions of the exact combined matrix;
#   - the same for the u (B) block and for the joint xyz+u matrix with one
#     data weight (wx) and the ADP restraint rescaled by wx/wxu.
# Directions that are not refinement variables (continuous allowed origin
# shifts of the space group; forbidden directions of special-position
# atoms) are removed from the coordinate space before any number is taken.
# Run with build/bin/libtbx.python; output wideb.out and wideb.json.
import os, math, random, json
import numpy as np
import libtbx.load_env
import iotbx.pdb
import mmtbx.model
import mmtbx.f_model
import mmtbx.refinement.adp_refinement
from cctbx import adptbx
from cctbx.array_family import flex
from libtbx.utils import null_out
from mmtbx.refinement.curvature_experiments.stage3 import assembly as ASM
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage2 import atom_coupling as AC
from mmtbx.refinement.curvature_experiments.stage3 import adp_occ as ADP

EIGHT_PI_SQ = 8 * math.pi ** 2


class Tee(object):
  def __init__(self, path):
    self.f = open(path, "w")
  def __call__(self, *args):
    s = " ".join(str(a) for a in args)
    print(s); self.f.write(s + "\n"); self.f.flush()


# ------------------------------------------------------------- structures

def load_model():
  pdb_file = libtbx.env.find_in_repositories(
    relative_path=os.path.join("iotbx", "regression", "data", "1yjp.pdb"),
    test=os.path.isfile)
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(file_name=pdb_file),
                              log=null_out())
  model.process(make_restraints=True)
  assert model.get_hd_selection().count(True) == 0
  return model


def atom_classes(model):
  names = []
  for a in model.get_hierarchy().atoms():
    if a.parent().resname == "HOH": names.append("wat")
    elif a.name.strip() in ("N", "CA", "C", "O", "OXT"): names.append("mc")
    else: names.append("sc")
  return np.array(names)


def b_truth(kind, classes, b_dep):
  n = len(classes)
  if kind == "uniform20": return np.full(n, 20.0)
  if kind == "deposited": return b_dep.copy()
  ranges = {"wide": dict(sc=(40., 80.), wat=(80., 120.)),
            "wider": dict(sc=(40., 150.), wat=(100., 200.))}[kind]
  b = np.full(n, 10.0)
  for cls, (lo, hi) in ranges.items():
    idx = np.where(classes == cls)[0]
    for j, i in enumerate(idx):
      b[i] = lo + (hi - lo) * j / max(1, len(idx) - 1)
  return b


def make_fmodel(xrs, d_min, noise=0.05):
  f_obs = abs(xrs.structure_factors(d_min=d_min, algorithm="direct").f_calc())
  sig = f_obs.data() * noise
  z = (flex.random_double(f_obs.data().size(), 1.0) - 0.5) * (12 ** 0.5)
  f_obs = f_obs.customized_copy(data=flex.abs(f_obs.data() + sig * z), sigmas=sig)
  flags = f_obs.generate_r_free_flags(fraction=0.1)
  sfg = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg.algorithm = "direct"
  return mmtbx.f_model.manager(f_obs=f_obs, r_free_flags=flags,
                               xray_structure=xrs, target_name="ml",
                               sf_and_grads_accuracy_params=sfg)


def with_structure(fmodel, xrs):
  """fmodel for the same data at another structure (alpha, beta re-fitted)."""
  return mmtbx.f_model.manager(
    f_obs=fmodel.f_obs(), r_free_flags=fmodel.r_free_flags(),
    xray_structure=xrs, target_name="ml",
    sf_and_grads_accuracy_params=fmodel.sfg_params)


# -------------------------------------------------------------- gradients

def data_gradient(fmodel, xrs, site=False, u_iso=False):
  """ml gradient (1/N_work) at structure xrs with alpha, beta re-fitted
  there and the scales (k_total, bulk solvent) kept, as phenix.refine's
  weight calculation does; Cartesian sites."""
  fm = fmodel.deep_copy()
  fm.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  sc = fm.xray_structure.scatterers()
  sc.flags_set_grads(state=False)
  isel = flex.size_t(range(sc.size()))
  if site: sc.flags_set_grad_site(iselection=isel)
  if u_iso: sc.flags_set_grad_u_iso(iselection=isel)
  g = fm.one_time_gradients_wrt_atomic_parameters(site=site, u_iso=u_iso)
  if site: g = g.packed()          # vec3_double for sites, double for u_iso
  return np.array(g)


def geom_gradient(rm, sites):
  e = rm.energies_sites(sites_cart=flex.vec3_double(sites), compute_gradients=True)
  return np.array(list(e.gradients)).ravel(), e.number_of_restraints


# ---------------------------------------------------------------- algebra

def census(M, tol=1e-9):
  lam = np.linalg.eigvalsh(0.5 * (M + M.T)); big = abs(lam).max()
  null = int((abs(lam) <= tol * big).sum()); neg = int((lam < -tol * big).sum())
  return lam, null, neg, lam[lam > tol * big]


def kappa(M):
  pos = census(M)[3]
  return pos.max() / pos.min()


def block_inv_sqrt(M, m):
  n = M.shape[0] // m; B = np.zeros_like(M)
  for i in range(n):
    sl = slice(i * m, (i + 1) * m)
    w, V = np.linalg.eigh(M[sl, sl]); w = np.abs(w)
    if w.max() == 0: B[sl, sl] = np.eye(m); continue
    w[w < 1e-12 * w.max()] = w.max()
    B[sl, sl] = V @ np.diag(1 / np.sqrt(w)) @ V.T
  return B


def block_scaled(M, m):
  B = block_inv_sqrt(M, m); return B @ M @ B


def jacobi_scaled(M):
  d = np.sqrt(np.abs(np.diag(M))); d[d == 0] = 1.0
  return M / np.outer(d, d)


def precond_scaled(M, P):
  """L^-1 M L^-T with P = L L^T (P positive definite)."""
  L = np.linalg.cholesky(P)
  Li = np.linalg.inv(L)
  return Li @ M @ Li.T


def pcg(M, g, solve, tol=1e-8, maxit=3000):
  x = np.zeros_like(g); r = g.copy(); z = solve(r); p = z.copy()
  rz = r @ z; g0 = np.linalg.norm(g)
  for it in range(1, maxit + 1):
    Mp = M @ p; alpha = rz / (p @ Mp)
    x += alpha * p; r -= alpha * Mp
    if np.linalg.norm(r) < tol * g0: return it
    z = solve(r); rz_new = r @ z
    p = z + (rz_new / rz) * p; rz = rz_new
  return maxit


def block_diag_of(M, m):
  n = M.shape[0] // m; P = np.zeros_like(M)
  for i in range(n):
    sl = slice(i * m, (i + 1) * m); P[sl, sl] = M[sl, sl]
  return P


def solvers(M, m, P_sparse):
  """Inverse preconditioners: Jacobi, per-atom block, sparse structure."""
  d = np.diag(M).copy(); d[d <= 0] = d[d > 0].min()
  Bd = np.linalg.pinv(block_diag_of(M, m), hermitian=True)
  Ps = np.linalg.pinv(P_sparse, hermitian=True)
  return {"jacobi": lambda r: r / d, "block": lambda r: Bd @ r,
          "sparse": lambda r: Ps @ r}


def per_atom_trace(M, m):
  n = M.shape[0] // m
  return np.array([np.trace(M[i * m:(i + 1) * m, i * m:(i + 1) * m]) for i in range(n)])


def class_line(label, v, classes, log):
  parts = []
  for c in ("mc", "sc", "wat"):
    s = v[classes == c]
    if len(s) == 0: continue
    parts.append("%s %.2e (%.1e..%.1e)" % (c, np.median(s), s.min(), s.max()))
  log("  %-34s %s" % (label, "; ".join(parts)))


# ---------------------------------------------------------------- one case

def removal_directions(xrs, log=None):
  """Directions of the 3N coordinate space that are not refinement
  variables: continuous allowed origin shifts of the space group (polar
  axes, exact null directions of data and geometry) and the forbidden
  directions of atoms on special positions (site symmetry evaluated afresh
  with the structure's own tolerance, whether or not the model flagged
  them). Returns (shifts, forbidden), two lists of 3N vectors. The two
  are treated differently: a forbidden direction is not a variable and is
  eliminated; an origin shift is a variable with zero curvature along
  which the minimizer drifts harmlessly, so it is excluded in the metric
  of each preconditioner (the near-null mode of P^-1/2 M P^-1/2 is
  P^1/2 t, not t)."""
  n = xrs.scatterers().size(); uc = xrs.unit_cell()
  O = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
  out = []; shifts = []; n_sp = 0
  ss = xrs.space_group_info().structure_seminvariants()
  assert ss.continuous_shifts_are_principal()
  for axis, free in enumerate(ss.principal_continuous_shift_flags()):
    if not free: continue
    e = np.zeros(3); e[axis] = 1.0
    t = np.tile(O @ e, n).reshape(n, 3)
    shifts.append(t.ravel() / np.linalg.norm(t))
  sps = xrs.special_position_settings()
  Oi = np.linalg.inv(O)
  for i, sc in enumerate(xrs.scatterers()):
    site_sym = sps.site_symmetry(sc.site)
    if site_sym.is_point_group_1(): continue
    n_sp += 1
    # average rotation of the site-symmetry group, in Cartesian axes
    mats = site_sym.matrices()
    Rbar = sum(np.array(m.r().as_double()).reshape(3, 3) for m in mats) / len(mats)
    Rc = O @ Rbar @ Oi
    w, V = np.linalg.eig(Rc)
    for k in range(3):
      if abs(w[k]) < 1e-8:                # forbidden: averaged away
        v = np.zeros((n, 3)); v[i] = V[:, k].real
        out.append(v.ravel() / np.linalg.norm(v))
  if log is not None:
    log("  removed directions: %d origin shift(s), %d special-position atom(s), %d forbidden direction(s)" % (
      len(shifts), n_sp, len(out)))
  return shifts, out


def complement_basis(remove, dim):
  if not remove: return np.eye(dim)
  Q, _ = np.linalg.qr(np.array(remove).T)
  w, V = np.linalg.eigh(np.eye(dim) - Q @ Q.T)
  return V[:, w > 0.5]


def embed_joint(remove, n, m):
  """xyz-space removal vectors into the (n, m)-per-atom joint space."""
  out = []
  for v in remove:
    vj = np.zeros((n, m)); vj[:, :3] = v.reshape(n, 3); out.append(vj.ravel())
  return out


def gen_kappa(M, P):
  """Condition number of P^-1/2 M P^-1/2 on its non-null directions."""
  L = np.linalg.cholesky(P); Li = np.linalg.inv(L)
  return kappa(Li @ M @ Li.T)


def metrics(M, M_ex, g, Ps, Qc, nulls):
  """Qc eliminates the forbidden directions. nulls (vectors of the
  reduced space) are zero-curvature variables: for each preconditioner P
  the pencil (M, P) is restricted to the complement of P t, which is the
  subspace the preconditioned iteration actually works in. Returns
  null/neg counts of the exact and GN forms, condition numbers raw and
  after each preconditioner, and PCG iterations with each."""
  Mr = Qc.T @ M @ Qc; gr = Qc.T @ g; Mr_ex = Qc.T @ M_ex @ Qc
  d = Mr.shape[0]
  def restricted(P):
    Qn = complement_basis([P @ t for t in nulls], d)
    return Qn.T @ Mr @ Qn, Qn.T @ P @ Qn, Qn.T @ gr, Qn
  Mn, _, gn, Qn = restricted(np.eye(d))
  lam, null, neg, pos = census(Qn.T @ Mr_ex @ Qn)
  lamg, nullg, negg, posg = census(Mn)
  kap = {"raw": posg.max() / posg.min()}; its = {}
  for name, P in Ps.items():
    Mn, Pn, gn, Qn = restricted(Qc.T @ P @ Qc)
    kap[name] = gen_kappa(Mn, Pn)
    Pinv = np.linalg.inv(Pn)
    its[name] = pcg(Mn, -gn, lambda r: Pinv @ r)
  return dict(null=null, neg=neg, nullg=nullg, negg=negg), kap, its


def measure(tag, model, fmodel, xrs, sites, classes, params, pairs, log, rec,
            remove=None):
  """All measurements at structure xrs (sites, u) with data fmodel.
  remove: (shifts, forbidden) from removal_directions; None keeps
  everything."""
  n = len(sites); rm = model.get_restraints_manager(); grm = rm.geometry
  uc = xrs.unit_cell()
  u = np.array(xrs.extract_u_iso_or_u_equiv())
  shifts, forbidden = remove if remove is not None else ([], [])
  log("=" * 78); log(tag)
  log("  r_work %.4f, B range %.1f..%.1f, median alpha %.3f beta %.2f" % (
    fmodel.r_work(), adptbx.u_as_b(u.min()), adptbx.u_as_b(u.max()),
    np.median(np.array(fmodel.alpha_beta()[0].data())),
    np.median(np.array(fmodel.alpha_beta()[1].data()))))
  # geometry
  terms = list(ASM.proxy_terms(grm, sites, uc))
  G, Hgn, Hgnc, Hex, count, ncl = ASM.assemble(terms, n)
  g_geom, N_r = geom_gradient(rm, sites)
  Hg = ASM.flat(ASM.total(Hgnc, ASM.TYPES)) / N_r
  Hg_ex = ASM.flat(ASM.total(Hex, ASM.TYPES)) / N_r
  # ADP restraint
  norm = 1.0 / len(pairs)
  _, g_adp, Ha_ex, Ha, _ = ADP.assemble_adp(pairs, u, params.distance_power,
                                             params.average_power)
  g_adp *= norm; Ha *= norm; Ha_ex *= norm
  # data (5x5 blocks per atom pair; index 3 is B, converted to u)
  calc = AB.atom_block_calculator(fmodel)
  D = AC.all_derivatives(calc)
  Bgn = AC.gn_blocks(calc, D, exact_phase=True)
  Bex = AC.exact_blocks(calc, D)
  for i in range(n):
    Bex[i, :, i, :] += calc.blocks(i)[1]
  conv = np.array([1, 1, 1, EIGHT_PI_SQ, 1.0])
  Bgn = Bgn * conv[None, :, None, None] * conv[None, None, None, :]
  Bex = Bex * conv[None, :, None, None] * conv[None, None, None, :]
  Hx = Bgn[:, :3, :, :3].reshape(3 * n, 3 * n)
  Hx_ex = Bex[:, :3, :, :3].reshape(3 * n, 3 * n)
  Hu = Bgn[:, 3, :, 3]; Hu_ex = Bex[:, 3, :, 3]
  # weights as phenix.refine: xyz on a 0.1 A isotropic shake, adp on +-10 B
  rng = np.random.RandomState(0)
  delta = rng.normal(size=(n, 3)) * (0.1 / math.sqrt(3))
  xs = xrs.deep_copy_scatterers(); xs.set_sites_cart(flex.vec3_double(sites + delta))
  gg_s, _ = geom_gradient(rm, sites + delta)
  gx_s = data_gradient(fmodel, xs, site=True)
  wxc = np.linalg.norm(gg_s) / np.linalg.norm(gx_s); wx = 0.5 * wxc
  b = adptbx.u_as_b(1.0) * u
  bs = np.maximum(b + rng.uniform(-10, 10, size=n), 1.0)
  xu = xrs.deep_copy_scatterers(); xu.set_u_iso(values=flex.double(list(bs / EIGHT_PI_SQ)))
  _, ga_s, _, _, _ = ADP.assemble_adp(pairs, bs / EIGHT_PI_SQ, params.distance_power,
                                      params.average_power)
  gu_s = data_gradient(fmodel, xu, u_iso=True)
  wxu = np.linalg.norm(ga_s * norm) / np.linalg.norm(gu_s)
  log("  weights: wxc %.3e (wx = wxc/2 = %.3e), wxu %.3e; N_r %d, ADP pairs %d" % (
    wxc, wx, wxu, N_r, len(pairs)))
  # the actual combined gradients at this structure
  gx = data_gradient(fmodel, xrs, site=True); gu = data_gradient(fmodel, xrs, u_iso=True)
  g_x_tot = wx * gx + g_geom
  g_u_tot = wxu * gu + g_adp
  # ---- xyz block
  Mx = wx * Hx + Hg; Mx_ex = wx * Hx_ex + Hg_ex
  tx_d = per_atom_trace(wx * Hx, 3); tx_g = per_atom_trace(Hg, 3)
  log("  xyz: trace wx*data %.3e, geometry %.3e; per-atom data trace max/min %.1e" % (
    tx_d.sum(), tx_g.sum(), tx_d.max() / tx_d.min()))
  class_line("per-atom wx*data trace", tx_d, classes, log)
  class_line("per-atom geometry/(wx*data)", tx_g / tx_d, classes, log)
  Qx = complement_basis(forbidden, 3 * n)
  P_sparse = Hg + wx * block_diag_of(Hx, 3)
  cx, kx, itx = metrics(Mx, Mx_ex, g_x_tot,
                        {"jacobi": np.diag(np.diag(Mx)), "block": block_diag_of(Mx, 3),
                         "sparse": P_sparse}, Qx, [Qx.T @ t for t in shifts])
  log("  xyz (%d of %d directions): exact null %d neg %d; GN null %d neg %d" % (
    Qx.shape[1], 3 * n, cx["null"], cx["neg"], cx["nullg"], cx["negg"]))
  log("  xyz kappa: raw %.1e  Jacobi %.1e  block %.1e  sparse(geom+data blocks) %.1e" % (
    kx["raw"], kx["jacobi"], kx["block"], kx["sparse"]))
  log("  xyz PCG iterations (rhs = combined gradient, 1e-8): Jacobi %d  block %d  sparse %d" % (
    itx["jacobi"], itx["block"], itx["sparse"]))
  # ---- u block
  Mu = wxu * Hu + Ha; Mu_ex = wxu * Hu_ex + Ha_ex
  tu_d = wxu * np.diag(Hu); tu_a = np.diag(Ha)
  log("  u: trace wxu*data %.3e, ADP restraint %.3e; per-atom data max/min %.1e" % (
    tu_d.sum(), tu_a.sum(), tu_d.max() / tu_d.min()))
  class_line("per-atom wxu*data (u)", tu_d, classes, log)
  class_line("per-atom restraint/(wxu*data) (u)", tu_a / tu_d, classes, log)
  cu, ku, itu = metrics(Mu, Mu_ex, g_u_tot,
                        {"jacobi": np.diag(np.diag(Mu)),
                         "sparse": Ha + wxu * np.diag(np.diag(Hu))}, np.eye(n), [])
  log("  u exact: null %d neg %d; GN: null %d neg %d; kappa raw %.1e Jacobi %.1e sparse %.1e; PCG Jacobi %d sparse %d" % (
    cu["null"], cu["neg"], cu["nullg"], cu["negg"], ku["raw"], ku["jacobi"], ku["sparse"],
    itu["jacobi"], itu["sparse"]))
  # ---- joint xyz+u with one data weight wx; ADP restraint scaled by wx/wxu
  m = 4
  J = np.zeros((m * n, m * n))
  Bj = J.reshape(n, m, n, m)
  Bj[:, :3, :, :3] = wx * Bgn[:, :3, :, :3] + Hg.reshape(n, 3, n, 3)
  Bj[:, 3, :, 3] = wx * Hu + (wx / wxu) * Ha
  Bj[:, :3, :, 3] = wx * Bgn[:, :3, :, 3]
  Bj[:, 3, :, :3] = wx * Bgn[:, 3, :, :3]
  J = 0.5 * (J + J.T)
  J_ex = np.zeros((m * n, m * n))
  Bje = J_ex.reshape(n, m, n, m)
  Bje[:, :3, :, :3] = wx * Bex[:, :3, :, :3] + Hg_ex.reshape(n, 3, n, 3)
  Bje[:, 3, :, 3] = wx * Hu_ex + (wx / wxu) * Ha_ex
  Bje[:, :3, :, 3] = wx * Bex[:, :3, :, 3]
  Bje[:, 3, :, :3] = wx * Bex[:, 3, :, :3]
  J_ex = 0.5 * (J_ex + J_ex.T)
  Pj = block_diag_of(J, m).copy()
  Pj_bj = Pj.reshape(n, m, n, m)
  Pj_bj[:, :3, :, :3] += Hg.reshape(n, 3, n, 3) - block_diag_of(Hg, 3).reshape(n, 3, n, 3)
  Pj_bj[:, 3, :, 3] += (wx / wxu) * (Ha - np.diag(np.diag(Ha)))
  Jx = J.reshape(n, m, n, m)
  cross = np.linalg.norm(Jx[:, :3, :, 3]) ** 2 * 2
  cpl = np.array([np.linalg.norm(Jx[i, :3, i, 3]) / math.sqrt(
    np.linalg.norm(Jx[i, :3, i, :3]) * abs(Jx[i, 3, i, 3])) for i in range(n)])
  g_joint = np.concatenate([(wx * gx + g_geom).reshape(n, 3),
                            (wx * gu + (wx / wxu) * g_adp)[:, None]], axis=1).ravel()
  Qj = complement_basis(embed_joint(forbidden, n, m), m * n)
  cj, kj, itj = metrics(J, J_ex, g_joint,
                        {"jacobi": np.diag(np.diag(J)), "block": block_diag_of(J, m),
                         "sparse": Pj}, Qj, [Qj.T @ t for t in embed_joint(shifts, n, m)])
  log("  joint xyz+u (data weight wx, ADP restraint * wx/wxu): exact null %d neg %d; GN null %d neg %d; x-u share of |J|_F^2 %.3f" % (
    cj["null"], cj["neg"], cj["nullg"], cj["negg"], cross / np.linalg.norm(J) ** 2))
  class_line("per-atom |H_xu|/sqrt(|H_xx||H_uu|)", cpl, classes, log)
  log("  joint kappa: raw %.1e  Jacobi %.1e  4x4 block %.1e  sparse %.1e; PCG Jacobi %d block %d sparse %d" % (
    kj["raw"], kj["jacobi"], kj["block"], kj["sparse"], itj["jacobi"], itj["block"], itj["sparse"]))
  rec[tag] = dict(r_work=fmodel.r_work(), wxc=wxc, wxu=wxu,
                  data_trace_spread=tx_d.max() / tx_d.min(),
                  u_data_spread=tu_d.max() / tu_d.min(),
                  xyz_neg_exact=int(cx["neg"]), xyz_kappa=kx, xyz_pcg=itx,
                  u_kappa=ku, u_pcg=itu, joint_kappa=kj, joint_pcg=itj,
                  joint_cross_share=cross / np.linalg.norm(J) ** 2,
                  n_removed=len(shifts) + len(forbidden),
                  ratio_by_class=dict((c, float(np.median((tx_g / tx_d)[classes == c])))
                                      for c in ("mc", "sc", "wat") if (classes == c).any()))


def main():
  log = Tee("wideb.out")
  rec = {}
  model0 = load_model()
  classes = atom_classes(model0)
  b_dep = np.array(model0.get_xray_structure().extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
  params = mmtbx.refinement.adp_refinement.adp_restraints_master_params.extract().iso
  log("1yjp: %d atoms (%d mc, %d sc, %d wat); synthetic ml data, 5%% noise" % (
    len(classes), (classes == "mc").sum(), (classes == "sc").sum(), (classes == "wat").sum()))
  for kind, d_min in (("uniform20", 1.5), ("deposited", 1.5), ("wide", 1.5),
                      ("wider", 1.5), ("wide", 3.0)):
    flex.set_random_seed(0); random.seed(0)
    model = load_model()
    b = b_truth(kind, classes, b_dep)
    model.set_b_iso(values=flex.double(list(b)))
    xrs = model.get_xray_structure()
    fmodel = make_fmodel(xrs, d_min)
    pairs = ADP.pair_list(model.get_restraints_manager().geometry, xrs, params.sphere_radius)
    sites = np.array(xrs.sites_cart())
    remove = removal_directions(xrs, log)
    measure("%s, d_min %.1f A, true model" % (kind, d_min), model, fmodel, xrs,
            sites, classes, params, pairs, log, rec, remove)
    # shaken start: sites 0.3 A mean distance, B +-10 floored at 2
    xs = xrs.deep_copy_scatterers()
    xs.shake_sites_in_place(mean_distance=0.3)
    bshake = np.maximum(b + (np.array(flex.random_double(len(b))) * 2 - 1) * 10.0, 2.0)
    xs.set_u_iso(values=flex.double(list(bshake / EIGHT_PI_SQ)))
    fm_s = with_structure(fmodel, xs)
    measure("%s, d_min %.1f A, shaken start (0.3 A, +-10 A^2)" % (kind, d_min), model,
            fm_s, xs, np.array(xs.sites_cart()), classes, params, pairs, log, rec, remove)
  # summary table
  log("=" * 78)
  log("summary: condition numbers of the combined GN matrix after each preconditioner, and PCG iterations")
  log("%-44s %7s %7s %7s %7s | %5s %5s %5s | %6s %6s %6s | %5s %5s %5s" % (
    "case", "raw", "Jacobi", "block", "sparse", "it-J", "it-B", "it-S",
    "u-raw", "u-Jac", "u-sp", "jt-J", "jt-B", "jt-S"))
  for tag, r in rec.items():
    k = r["xyz_kappa"]; it = r["xyz_pcg"]; ku = r["u_kappa"]; ij = r["joint_pcg"]
    log("%-44s %7.1e %7.1e %7.1e %7.1e | %5d %5d %5d | %6.0e %6.0e %6.0e | %5d %5d %5d" % (
      tag[:44], k["raw"], k["jacobi"], k["block"], k["sparse"],
      it["jacobi"], it["block"], it["sparse"], ku["raw"], ku["jacobi"], ku["sparse"],
      ij["jacobi"], ij["block"], ij["sparse"]))
  log("per-atom wx*data trace spread (max/min) and median geometry/(wx*data) by class:")
  for tag, r in rec.items():
    log("  %-44s spread %.1e; mc %.2f sc %.2f wat %.2f; wxc %.2e wxu %.2e" % (
      tag[:44], r["data_trace_spread"], r["ratio_by_class"]["mc"],
      r["ratio_by_class"]["sc"], r["ratio_by_class"]["wat"], r["wxc"], r["wxu"]))
  with open("wideb.json", "w") as f:
    json.dump(rec, f, indent=1, default=float)


if __name__ == "__main__":
  main()
