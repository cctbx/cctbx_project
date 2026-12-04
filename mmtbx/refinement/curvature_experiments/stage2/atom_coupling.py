# Stage 2, step 3: coupling between atoms through the data on 1yjp.
#
# The off-diagonal block between atoms j and k (j != k) has no model term
# (d2F/dp_j dp'_k = 0) and is, per reflection h with weight w,
#   H^{jk}[p,p'] = w [ t2 Re(D^j_p e^{-i phi}) Re(D^k_p' e^{-i phi})
#                    + (t1/fc) Im(D^j_p e^{-i phi}) Im(D^k_p' e^{-i phi}) ],
# whose phase average is  w hbar Re(D^j_p conj(D^k_p'))  with the step-2
# hbar (acentric (t2 + t1/fc)/2, centric t2): the same formula as the
# diagonal block with j = k. The whole averaged Hessian is therefore the
# Gram matrix of the derivative vectors, positive semidefinite.
# Checks: (1) exact pair blocks against finite differences of phenix's
# gradient (rows of atom j, all k); (2) averaged against exact; (3) decay
# of the normalised coupling with the (symmetry-minimum) distance at
# d_min 1.5 and 3.0 A, the Frobenius-norm share of the block diagonal and
# of the pairs within a cutoff, and the x_j-B_k cross coupling; (4) the
# condition number of the xyz and xyzBq data Hessians before and after
# diagonal and per-atom block Jacobi scaling. Run with build/bin/libtbx.python.
import numpy as np
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
T = AB.T
import mmtbx.refinement.targets

BINS = [(1.0, 1.7, "1-2 (bond)"), (1.7, 2.7, "1-3"), (2.7, 3.5, "1-4/contact"),
        (3.5, 5.0, "3.5-5"), (5.0, 8.0, "5-8"), (8.0, 1e9, ">8")]

def all_derivatives(calc):
  """D^j_p for every atom: array (n_atoms, 5, n_refl) complex."""
  n_at = calc.xrs.scatterers().size()
  D = np.empty((n_at, 5, len(calc.indices)), dtype=complex)
  for i in range(n_at):
    Fj, Di, S2 = calc.derivatives(i)
    D[i] = np.array(Di)
  return D

def exact_blocks(calc, D):
  """Data term H^{jk} for all pairs, shape (n_at, 5, n_at, 5)."""
  Dr = (D * calc.phase).real; Di = (D * calc.phase).imag
  tan = calc.t1 / calc.fc_abs
  return (np.einsum("h,iph,kqh->ipkq", calc.w * calc.t2, Dr, Dr)
          + np.einsum("h,iph,kqh->ipkq", calc.w * tan, Di, Di))

def averaged_blocks(calc, D):
  hbar = np.where(calc.centric, calc.t2, 0.5 * (calc.t2 + calc.t1 / calc.fc_abs))
  return np.einsum("h,iph,kqh->ipkq", calc.w * hbar, D, np.conj(D)).real

def min_distances(calc):
  """Minimum distance between atom j and any symmetry image of atom k."""
  sites = np.array(calc.xrs.sites_frac()); n = len(sites)
  shifts = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1)
                     for c in (-1, 0, 1)], dtype=float)
  dmin = np.full((n, n), np.inf)
  for R, t in calc.ops:
    img = sites @ R.T + t
    diff = sites[:, None, :] - img[None, :, :]
    diff -= np.round(diff)
    for sh in shifts:
      d = np.linalg.norm((diff + sh) @ calc.O.T, axis=2)
      dmin = np.minimum(dmin, d)
  return dmin

def block_norms(H, sub_j, sub_k):
  """Frobenius norm of every (j,k) sub-block restricted to parameter lists."""
  Hs = H[:, sub_j][:, :, :, sub_k]
  return np.sqrt(np.einsum("ipkq,ipkq->ik", Hs, Hs))

def normalised_coupling(H, sub):
  nrm = block_norms(H, sub, sub)
  d = np.diag(nrm)
  return nrm / np.sqrt(np.outer(d, d))

def cross_coupling(H, sub_j, sub_k):
  """|H^{jk}[sub_j, sub_k]| / sqrt(|H^{jj}[sub_j,sub_j]| |H^{kk}[sub_k,sub_k]|)."""
  nrm = block_norms(H, sub_j, sub_k)
  dj = np.diag(block_norms(H, sub_j, sub_j)); dk = np.diag(block_norms(H, sub_k, sub_k))
  return nrm / np.sqrt(np.outer(dj, dk))

def pairs(n):
  iu = np.triu_indices(n, 1)
  return iu

def bin_table(label, C, dist):
  n = C.shape[0]; iu = pairs(n)
  c = C[iu]; d = dist[iu]
  print("  %-14s %6s %8s %8s %8s %8s" % (label, "n", "median", "mean", "90%", "max"))
  for lo, hi, name in BINS:
    sel = (d >= lo) & (d < hi)
    if sel.sum() == 0: continue
    v = c[sel]
    print("  %-14s %6d %8.3f %8.3f %8.3f %8.3f" % (
      name, sel.sum(), np.median(v), v.mean(), np.percentile(v, 90), v.max()))

def norm_shares(H, sub, dist, cutoffs=(2.0, 3.0, 4.0, 6.0)):
  nrm2 = block_norms(H, sub, sub) ** 2
  total = nrm2.sum()
  out = ["diag %.3f" % (np.trace(nrm2) / total)]
  for r in cutoffs:
    out.append("<%g A %.3f" % (r, nrm2[dist < r].sum() / total))
  return "  ".join(out)

def matrix(H, sub):
  n = H.shape[0]; m = len(sub)
  M = H[:, sub][:, :, :, sub].reshape(n * m, n * m)
  return 0.5 * (M + M.T)

def conditioning(H, sub, label):
  """Eigenvalue census and effective condition number (largest over the
  smallest eigenvalue above 1e-10 of the largest) of the Hessian restricted
  to the parameters in sub, raw and after diagonal and per-atom block
  Jacobi scaling."""
  M = matrix(H, sub); n = H.shape[0]; m = len(sub)
  def census(A):
    e = np.linalg.eigvalsh(A); tol = 1e-10 * e.max()
    pos = e[e > tol]
    return e.max() / pos.min(), (e < -tol).sum(), (np.abs(e) <= tol).sum()
  k0, neg, null = census(M)
  d = np.sqrt(np.abs(np.diag(M))); d[d == 0] = 1.0
  kJ = census(M / np.outer(d, d))[0]
  Binvh = np.zeros_like(M)
  for i in range(n):
    sl = slice(i * m, (i + 1) * m)
    w_, V = np.linalg.eigh(M[sl, sl])
    w_ = np.abs(w_); w_[w_ == 0] = 1.0
    Binvh[sl, sl] = V @ np.diag(1 / np.sqrt(w_)) @ V.T
  kB = census(Binvh @ M @ Binvh)[0]
  print("    %-9s n=%3d  negative %3d  null %3d  kappa raw %8.1e  Jacobi %8.1e  block-Jacobi %8.1e" % (
    label, n * m, neg, null, k0, kJ, kB))

def gn_blocks(calc, D, exact_phase):
  """Gauss-Newton pair blocks (the strong-signal approximation of the
  expected blocks): with exact_phase the projection
  on the phase of F_c, sum w gn Re(D e^{-i phi}) Re(D' e^{-i phi}); else the
  phase average hbar = gn/2 (acentric), gn (centric)."""
  if exact_phase:
    Dr = (D * calc.phase).real
    return np.einsum("h,iph,kqh->ipkq", calc.w * calc.gn, Dr, Dr)
  hbar = np.where(calc.centric, calc.gn, 0.5 * calc.gn)
  return np.einsum("h,iph,kqh->ipkq", calc.w * hbar, D, np.conj(D)).real

def report(label, fmodel, fd_atoms=(0, 30, 62), do_fd=True):
  print("=" * 78); print(label)
  calc = AB.atom_block_calculator(fmodel)
  print("r_work %.4f  n_work %d  n_atoms %d  median zeta %.1f" % (
    fmodel.r_work(), int(calc.work.sum()), calc.xrs.scatterers().size(),
    np.median((np.array(calc.args["alpha"]) * calc.fc_abs
               / np.sqrt(np.array(calc.args["epsilons"] * calc.args["beta"])))[calc.work])))
  D = all_derivatives(calc)
  He = exact_blocks(calc, D)
  Ha = averaged_blocks(calc, D)
  n = He.shape[0]
  dist = min_distances(calc)
  if do_fd:
    alpha, beta = fmodel.alpha_beta()
    functor = mmtbx.refinement.targets.target_functor(manager=fmodel,
                                                      alpha_beta=(alpha, beta))
    for j in fd_atoms:
      fd = AB.fd_block(fmodel, functor, j)            # (5, n_atoms, 5)
      others = [k for k in range(n) if k != j]
      e = max(np.abs(He[j, :, k, :] - fd[:, k, :]).max() for k in others)
      scale = max(np.abs(He[j, :, k, :]).max() for k in others)
      print("  atom %2d: off-diagonal blocks vs FD  max|diff|/max|block| = %.1e" % (j, e / scale))
  # averaged vs exact, pairs with a non-negligible block
  xyz = [0, 1, 2]; BB = [3]; qq = [4]
  Ce = normalised_coupling(He, xyz); Ca = normalised_coupling(Ha, xyz)
  iu = pairs(n)
  n_c = int(calc.centric[calc.work].sum()); n_w = int(calc.work.sum())
  print("  N_work %d = %d acentric + %d centric: rank of GN with exact phases <= %d, of the phase-averaged Gram form <= %d" % (
    n_w, n_w - n_c, n_c, n_w, 2 * (n_w - n_c) + n_c))
  rel = (block_norms(Ha - He, xyz, xyz) / block_norms(He, xyz, xyz))[iu]
  d = dist[iu]
  for lo, hi, name in BINS[:2]:
    sel = (d >= lo) & (d < hi)
    print("  averaged vs exact xx pair blocks, %s pairs: |Ha-He|_F/|He|_F median %.3f  90%% %.3f" % (
      name, np.median(rel[sel]), np.percentile(rel[sel], 90)))
  print("  normalised coupling |H^jk|_F / sqrt(|H^jj|_F |H^kk|_F), exact blocks, by distance:")
  bin_table("xx", Ce, dist)
  bin_table("BB", normalised_coupling(He, BB), dist)
  bin_table("qq", normalised_coupling(He, qq), dist)
  bin_table("x_j-B_k", cross_coupling(He, xyz, BB), dist)
  bin_table("x_j-q_k", cross_coupling(He, xyz, qq), dist)
  print("  share of |H|_F^2 (xx): " + norm_shares(He, xyz, dist))
  print("  share of |H|_F^2 (BB): " + norm_shares(He, BB, dist))
  print("  share of |H|_F^2 (qq): " + norm_shares(He, qq, dist))
  bonded = [(a, b) for a, b in zip(*iu) if dist[a, b] < 1.7]
  traces = np.array([np.trace(He[a, :3, b, :3]) for a, b in bonded])
  print("  trace of the xx coupling block for %d bonded pairs: %d positive, %d negative" % (
    len(bonded), (traces > 0).sum(), (traces <= 0).sum()))
  Hex = He.copy()
  for i in range(n):
    Hd, Hm = calc.blocks(i)
    Hex[i, :, i, :] = Hd + Hm
  Hg = gn_blocks(calc, D, exact_phase=True)
  Hga = gn_blocks(calc, D, exact_phase=False)
  print("  eigenvalue census and effective condition numbers of the data Hessian:")
  for name, Hm_ in (("exact (observed, with model term)", Hex),
                    ("observed, phase-averaged hbar", Ha),
                    ("Gauss-Newton, exact phases", Hg),
                    ("Gauss-Newton, phase-averaged", Hga)):
    print("   " + name)
    conditioning(Hm_, xyz, "xyz")
    conditioning(Hm_, [0, 1, 2, 3], "xyzB")
    conditioning(Hm_, [0, 1, 2, 3, 4], "xyzBq")

if __name__ == "__main__":
  for d_min in (1.5, 3.0):
    model, fmodel = T.get_fmodel(d_min=d_min, noise_fraction=0.05)
    report("1yjp, true model, d_min %.1f A, 5%% noise" % d_min, fmodel)
  model, fmodel = T.get_fmodel(d_min=1.5, noise_fraction=0.05)
  xrs = fmodel.xray_structure.deep_copy_scatterers()
  xrs.shake_sites_in_place(mean_distance=0.5)
  xrs.shake_adp()
  fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  report("1yjp, shaken model, d_min 1.5 A", fmodel, fd_atoms=(0,))
