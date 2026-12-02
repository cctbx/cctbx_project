# Stage 3, step 2: assembly and conditioning of the geometry Hessian on 1yjp.
#
# The per-proxy blocks of step 1 (restraint_blocks.py) are summed into the
# full 3N x 3N geometry Hessian, in its Gauss-Newton (GN) and exact forms,
# with the symmetry-copy rule for the nonbonded contacts that cross the
# asymmetric unit (block of a copy = R^T block R, R the Cartesian rotation
# of the symmetry operation). Checks: (1) the assembled gradient against
# cctbx's energies_sites() gradient; (2) the assembled exact matrix against
# central differences of that gradient. Measurements: sparsity, Frobenius
# shares of the diagonal and of the per-atom blocks, null space (rigid
# modes with and without the lattice contacts), negative directions of the
# exact form, effective condition numbers raw / Jacobi / block-Jacobi,
# conjugate-gradient iteration counts with the three preconditioners, the
# spectrum per restraint type, and the same spectra for the data GN matrix
# of stage 2 at d_min 1.5 and 3.0 A. Deposited and 0.3 A-shaken geometry.
# Run with build/bin/libtbx.python; output saved as assembly.out.
import sys, random
import numpy as np
from mmtbx.refinement.curvature_experiments.stage3 import restraint_blocks as RB
import mmtbx.model
from scitbx.array_family import flex
from mmtbx.regression import tst_refinement_curvatures as T

BONDED = ("bond", "angle", "dihedral", "chirality", "planarity")
TYPES = BONDED + ("nonbonded", "nonbonded_sym")

# ---------------------------------------------------------------- terms

def cart_rot(uc, rt):
  """Cartesian rotation matrix of a symmetry operation."""
  O = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
  Fm = np.array(uc.fractionalization_matrix()).reshape(3, 3)
  Rf = np.array(rt.r().as_double()).reshape(3, 3)
  return O @ Rf @ Fm

def nb_term(x, vdw, nbf):
  """Gradient, GN and exact blocks of one prolsq contact at sites x (2,3)."""
  q, g, G = RB.nonbonded_q(x)
  gap = vdw - q
  if gap <= 0:
    return None
  r1, r2 = -4 * nbf.c_rep * gap ** 3, 12 * nbf.c_rep * gap ** 2
  gf = g.reshape(-1)
  gn = (r2 * np.outer(gf, gf)).reshape(2, 3, 2, 3)
  return dict(grad=r1 * g, gn=gn, exact=gn + r1 * G, rho2=r2)

def proxy_terms(grm, sites, uc):
  """Yield (type, atoms, rotations, grad, gn, exact) for every active proxy.
  atoms: i_seqs of the support; rotations: Cartesian R per support atom
  (identity except for the image atom of a symmetry contact); the blocks
  are in the coordinates of the copies."""
  sc = flex.vec3_double(sites)
  pp = grm.pair_proxies(sites_cart=sc)
  nbf = grm.nonbonded_function
  I = np.eye(3)
  simple = [("bond", pp.bond_proxies.simple), ("angle", grm.angle_proxies),
            ("dihedral", grm.dihedral_proxies),
            ("chirality", grm.chirality_proxies),
            ("planarity", grm.planarity_proxies)]
  assert pp.bond_proxies.asu.size() == 0
  for kind, proxies in simple:
    for p in proxies:
      an = RB.analytic(kind, sites, p, None)
      exact = an["exact"]
      if exact is None:                         # dihedral: numeric exact
        exact = RB.fd_hessian(kind, sites, p, None)
      iseqs = list(p.i_seqs)
      yield kind, iseqs, [I] * len(iseqs), an["grad"], an["gn"], exact, an["rho2"]
  for p in pp.nonbonded_proxies.simple:
    iseqs = list(p.i_seqs)
    t = nb_term(sites[iseqs], p.vdw_distance, nbf)
    if t is not None:
      yield "nonbonded", iseqs, [I, I], t["grad"], t["gn"], t["exact"], t["rho2"]
  am = pp.nonbonded_proxies.asu_mappings()
  def mapped(i_seq, i_sym):
    """Site of copy i_sym of atom i_seq and the Cartesian rotation of the
    operation that produces it (copy 0 is the atom mapped into the asu,
    not necessarily the identity)."""
    rt = am.get_rt_mx(i_seq, i_sym)
    y = np.array(uc.orthogonalize(rt * uc.fractionalize(tuple(sites[i_seq]))))
    return y, cart_rot(uc, rt)
  for p in pp.nonbonded_proxies.asu:
    xi, Ri = mapped(p.i_seq, 0)
    yj, Rj = mapped(p.j_seq, p.j_sym)
    t = nb_term(np.array([xi, yj]), p.vdw_distance, nbf)
    if t is not None:
      # cctbx lists every pair with j_sym != 0 twice (from both atoms),
      # halves its residual and adds its gradient to the i atom only
      # (nonbonded.h, nonbonded_residual_sum and add_gradients); summing
      # the full two-atom term with weight 1/2 over both listings is the
      # same total.
      f = 1.0 if p.j_sym == 0 else 0.5
      yield ("nonbonded_sym", [p.i_seq, p.j_seq], [Ri, Rj], f * t["grad"],
             f * t["gn"], f * t["exact"], t["rho2"])

def assemble(terms, n_atoms):
  """Sum the terms into per-type gradients and (N,3,N,3) matrices."""
  G = dict((k, np.zeros((n_atoms, 3))) for k in TYPES)
  Hgn = dict((k, np.zeros((n_atoms, 3, n_atoms, 3))) for k in TYPES)
  Hex = dict((k, np.zeros((n_atoms, 3, n_atoms, 3))) for k in TYPES)
  Hgnc = dict((k, np.zeros((n_atoms, 3, n_atoms, 3))) for k in TYPES)
  count = dict((k, 0) for k in TYPES); n_clamped = 0
  for kind, atoms, rots, g, gn, ex, rho2 in terms:
    count[kind] += 1
    if rho2 < 0: n_clamped += 1
    for a, (ia, Ra) in enumerate(zip(atoms, rots)):
      G[kind][ia] += Ra.T @ g[a]
      for b, (ib, Rb) in enumerate(zip(atoms, rots)):
        blk = Ra.T @ gn[a, :, b, :] @ Rb
        Hgn[kind][ia, :, ib, :] += blk
        if rho2 >= 0: Hgnc[kind][ia, :, ib, :] += blk
        Hex[kind][ia, :, ib, :] += Ra.T @ ex[a, :, b, :] @ Rb
  return G, Hgn, Hgnc, Hex, count, n_clamped

def total(Hd, keys):
  return sum(Hd[k] for k in keys)

def flat(H):
  n = H.shape[0] * 3
  M = H.reshape(n, n)
  return 0.5 * (M + M.T)

# ---------------------------------------------------------------- cctbx

def cctbx_gradient(grm, sites):
  e = grm.energies_sites(sites_cart=flex.vec3_double(sites),
                         compute_gradients=True)
  return np.array(list(e.gradients)), e.target

def fd_total_hessian(grm, sites, h=1.e-5):
  n = sites.shape[0]
  H = np.zeros((n, 3, n, 3))
  for b in range(n):
    for beta in range(3):
      sp = sites.copy(); sm = sites.copy()
      sp[b, beta] += h; sm[b, beta] -= h
      H[:, :, b, beta] = (cctbx_gradient(grm, sp)[0]
                          - cctbx_gradient(grm, sm)[0]) / (2 * h)
  return H

# ---------------------------------------------------------------- analysis

def census(M, tol_rel=1e-9):
  """Eigenvalues, number negative, number null, effective condition number
  (largest over smallest eigenvalue above tol)."""
  e = np.linalg.eigvalsh(M)
  tol = tol_rel * np.abs(e).max()
  neg = int((e < -tol).sum()); null = int((np.abs(e) <= tol).sum())
  pos = e[e > tol]
  kappa = pos.max() / pos.min() if len(pos) else float("nan")
  return e, neg, null, kappa

def jacobi_scaled(M):
  d = np.sqrt(np.abs(np.diag(M))); d[d == 0] = 1.0
  return M / np.outer(d, d)

def block_inv_sqrt(M, m=3):
  n = M.shape[0] // m
  B = np.zeros_like(M)
  for i in range(n):
    sl = slice(i * m, (i + 1) * m)
    w, V = np.linalg.eigh(M[sl, sl])
    w = np.abs(w)
    if w.max() == 0:                       # atom without any restraint
      B[sl, sl] = np.eye(m); continue
    w[w < 1e-12 * w.max()] = w.max()
    B[sl, sl] = V @ np.diag(1 / np.sqrt(w)) @ V.T
  return B

def block_scaled(M):
  B = block_inv_sqrt(M)
  return B @ M @ B

def pcg_iterations(M, g, precond, tol=1e-8, maxit=2000):
  """Preconditioned conjugate gradient on M x = g; returns iterations to
  |r| < tol |g| (or maxit). precond(r) applies the inverse preconditioner."""
  x = np.zeros_like(g); r = g.copy(); z = precond(r); p = z.copy()
  rz = r @ z; g0 = np.linalg.norm(g)
  for it in range(1, maxit + 1):
    Mp = M @ p
    alpha = rz / (p @ Mp)
    x += alpha * p; r -= alpha * Mp
    if np.linalg.norm(r) < tol * g0:
      return it
    z = precond(r); rz_new = r @ z
    p = z + (rz_new / rz) * p; rz = rz_new
  return maxit

def rigid_modes(sites):
  """Orthonormal basis of the six rigid-body motions (3N vectors)."""
  n = sites.shape[0]; c = sites.mean(axis=0)
  V = []
  for k in range(3):
    v = np.zeros((n, 3)); v[:, k] = 1.0; V.append(v.reshape(-1))
  for k in range(3):
    w = np.zeros(3); w[k] = 1.0
    V.append(np.cross(w, sites - c).reshape(-1))
  Q, _ = np.linalg.qr(np.array(V).T)
  return Q                                           # (3N, 6)

def null_capture(M, Q, tol_rel=1e-9):
  """For each rigid mode, the squared fraction lying in the null space."""
  e, U = np.linalg.eigh(M)
  tol = tol_rel * np.abs(e).max()
  N = U[:, np.abs(e) <= tol]
  return ((N.T @ Q) ** 2).sum(axis=0) if N.shape[1] else np.zeros(Q.shape[1])

def frob_shares(H):
  """Frobenius-norm-squared shares of the diagonal and of the per-atom
  blocks, and the number of coupled atoms per atom."""
  n = H.shape[0]
  M = flat(H); tot = (M ** 2).sum()
  diag = (np.diag(M) ** 2).sum()
  blk = sum((H[a, :, a, :] ** 2).sum() for a in range(n))
  bn = np.sqrt((H ** 2).sum(axis=(1, 3)))                # (n, n) block norms
  coupled = (bn > 0).sum(axis=1) - (np.diag(bn) > 0)
  return diag / tot, blk / tot, coupled

def quantiles(e, tol_rel=1e-9):
  tol = tol_rel * np.abs(e).max()
  pos = np.sort(e[e > tol])
  return pos.min(), np.percentile(pos, 10), np.median(pos), \
    np.percentile(pos, 90), pos.max()

def spectrum_line(label, M, log):
  e, neg, null, kappa = census(M)
  q = quantiles(e)
  print("  %-34s neg %3d null %2d  lambda>0: min %.2e 10%% %.2e med %.2e 90%% %.2e max %.2e  kappa %.1e" % (
    (label, neg, null) + q + (kappa,)), file=log)
  return e

def rayleigh_by_type(Hgn, keys, M, which, log):
  """Rayleigh quotients of the eigenvectors `which` of M per type."""
  e, U = np.linalg.eigh(M)
  for idx in which:
    v = U[:, idx]
    parts = ["%s %.3g" % (k[:4], v @ flat(Hgn[k]) @ v) for k in keys]
    print("    eigenvalue %.3e: " % e[idx] + "  ".join(parts), file=log)

# ---------------------------------------------------------------- driver

def geometry_report(name, grm, sites, uc, log, do_fd=True):
  n = sites.shape[0]
  print("\n=== %s geometry" % name, file=log)
  G, Hgn, Hgnc, Hex, count, n_clamped = assemble(proxy_terms(grm, sites, uc), n)
  print("active terms:", " ".join("%s %d" % (k, count[k]) for k in TYPES),
        "; terms with rho'' < 0 (dropped in the clamped GN):", n_clamped,
        file=log)
  gtot = total(G, TYPES)
  gc, target = cctbx_gradient(grm, sites)
  print("assembled gradient vs energies_sites: rel %.1e  (target %.3f)" % (
    RB.rel(gtot, gc), target), file=log)
  Hg = total(Hgn, TYPES); He = total(Hex, TYPES)
  if do_fd:
    Hfd = fd_total_hessian(grm, sites)
    print("assembled exact Hessian vs FD of energies_sites: rel %.1e ;"
          " GN vs FD: %.3f" % (RB.rel(He, Hfd), RB.rel(Hg, Hfd)), file=log)
  Mg = flat(Hg); Me = flat(He); Mgc = flat(total(Hgnc, TYPES))
  # sparsity and shares
  ds, bs, coupled = frob_shares(Hg)
  print("GN total: Frobenius share diagonal %.3f  per-atom blocks %.3f ;"
        " coupled atoms per atom mean %.1f max %d ; fill %.3f" % (
        ds, bs, coupled.mean(), coupled.max(),
        ((np.sqrt((Hg ** 2).sum(axis=(1, 3))) > 0).sum() / float(n * n))),
        file=log)
  for k in TYPES:
    if count[k] == 0: continue
    ds, bs, coupled = frob_shares(Hgn[k])
    print("  %-14s share diag %.3f blocks %.3f  coupled/atom mean %.1f" % (
      k, ds, bs, coupled.mean()), file=log)
  bn = np.sqrt((Hg ** 2).sum(axis=(1, 3)))
  zero = [a for a in range(n) if bn[a, a] == 0]
  bn1 = np.sqrt((total(Hgn, TYPES[:-1]) ** 2).sum(axis=(1, 3)))
  zero1 = [a for a in range(n) if bn1[a, a] == 0]
  print("atoms with zero GN block: %d (without lattice contacts %d) of %d;"
        " atoms without bonded restraints: %d" % (
        len(zero), len(zero1), n,
        sum(1 for a in range(n)
            if np.sqrt((total(Hgn, BONDED) ** 2).sum(axis=(1, 3)))[a, a] == 0)),
        file=log)
  # spectra
  print("spectra (A^-2):", file=log)
  spectrum_line("GN total", Mg, log)
  spectrum_line("GN clamped (rho''>=0)", Mgc, log)
  spectrum_line("exact total", Me, log)
  Mg_p1 = flat(total(Hgnc, TYPES[:-1]))
  spectrum_line("GN without lattice contacts", Mg_p1, log)
  for k in TYPES:
    if count[k]: spectrum_line("GN " + k, flat(Hgn[k]), log)
  spectrum_line("GN bonded types only", flat(total(Hgn, BONDED)), log)
  # null space
  Q = rigid_modes(sites)
  cap = null_capture(Mgc, Q); cap1 = null_capture(Mg_p1, Q)
  print("rigid modes in the GN null space (fraction captured), tx ty tz rx ry rz:",
        file=log)
  print("  with lattice contacts:    " + " ".join("%.3f" % c for c in cap), file=log)
  print("  without lattice contacts: " + " ".join("%.3f" % c for c in cap1), file=log)
  cape = null_capture(Me, Q)
  print("  exact total:              " + " ".join("%.3f" % c for c in cape), file=log)
  bonded_atoms = np.array([a for a in range(n)
                           if np.sqrt((total(Hgn, BONDED) ** 2).sum(axis=(1, 3)))[a, a] > 0])
  free_atoms = np.array([a for a in range(n) if a not in set(bonded_atoms)])
  e, U = np.linalg.eigh(Mgc); tol = 1e-9 * e.max()
  N = U[:, np.abs(e) <= tol].reshape(n, 3, -1)
  on_free = (N[free_atoms] ** 2).sum(axis=(0, 1))
  print("null vectors of the clamped GN: %d, of which %d lie (>99%%) on the %d"
        " atoms without bonded restraints; fractions on those atoms: %s" % (
        N.shape[2], int((on_free > 0.99).sum()), len(free_atoms),
        " ".join("%.2f" % f for f in sorted(on_free))), file=log)
  print("trace shares per type of the clamped GN:", " ".join(
    "%s %.3f" % (k, np.trace(flat(Hgnc[k])) / np.trace(Mgc)) for k in TYPES
    if count[k]), file=log)
  # principal submatrix on the bonded atoms (waters held fixed)
  idx = np.concatenate([3 * bonded_atoms + k for k in range(3)]); idx.sort()
  Msub = Mgc[np.ix_(idx, idx)]
  spectrum_line("GN clamped, bonded atoms only", Msub, log)
  print("  bonded atoms only: kappa raw %.1e  Jacobi %.1e  block-Jacobi %.1e" % (
    census(Msub)[3], census(jacobi_scaled(Msub))[3],
    census(block_scaled(Msub))[3]), file=log)
  es, Us = np.linalg.eigh(Msub); tols = 1e-9 * es.max()
  nb = len(bonded_atoms)
  for j in range(3):
    v = Us[:, j].reshape(nb, 3); pa = np.sort((v ** 2).sum(axis=1))[::-1]
    n90 = int(np.searchsorted(np.cumsum(pa), 0.9)) + 1
    vf = np.zeros((n, 3)); vf[bonded_atoms] = v; vf = vf.reshape(-1)
    print("  softest mode %d: lambda %.2e, %d of %d atoms carry 90%% of it; "
          "Rayleigh quotients: %s" % (j + 1, es[j], n90, nb, " ".join(
          "%s %.2e" % (k[:4], vf @ flat(Hgnc[k]) @ vf) for k in TYPES
          if count[k])), file=log)
  for j in (-1, -2, -3):
    v = Us[:, j].reshape(nb, 3); pa = np.sort((v ** 2).sum(axis=1))[::-1]
    n90 = int(np.searchsorted(np.cumsum(pa), 0.9)) + 1
    print("  stiffest mode %d: lambda %.2e, %d of %d atoms carry 90%% of it" % (
      -j, es[j], n90, nb), file=log)
  gs = gtot.reshape(-1)[idx]; Ns = Us[:, np.abs(es) <= tols]
  gs = gs - Ns @ (Ns.T @ gs)
  Bs = block_inv_sqrt(Msub); Bs2 = Bs @ Bs; ds = np.diag(Msub)
  print("  CG iterations, bonded atoms only: none %d  Jacobi %d  block-Jacobi %d" % (
    pcg_iterations(Msub, gs, lambda r: r),
    pcg_iterations(Msub, gs, lambda r: r / ds),
    pcg_iterations(Msub, gs, lambda r: Bs2 @ r)), file=log)
  # conditioning
  for label, M in (("GN clamped", Mgc), ("GN clamped without lattice", Mg_p1)):
    k0 = census(M)[3]; kJ = census(jacobi_scaled(M))[3]
    kB = census(block_scaled(M))[3]
    print("%s: kappa raw %.1e  Jacobi %.1e  block-Jacobi %.1e" % (
      label, k0, kJ, kB), file=log)
  # which types carry the extreme eigenvectors
  print("Rayleigh quotients per type of the top three and the three softest"
        " nonzero eigenvectors of the GN total:", file=log)
  e, U = np.linalg.eigh(Mgc); tol = 1e-9 * e.max()
  nnull = int((np.abs(e) <= tol).sum())
  rayleigh_by_type(Hgnc, [k for k in TYPES if count[k]], Mgc,
                   [-1, -2, -3, nnull, nnull + 1, nnull + 2], log)
  # PCG on the clamped GN system with the assembled gradient projected on
  # the range (the null-space part of g is not solvable)
  g = gtot.reshape(-1)
  N = U[:, np.abs(e) <= tol]
  g = g - N @ (N.T @ g)
  d = np.diag(Mgc).copy()
  Binv = block_inv_sqrt(Mgc); Binv2 = Binv @ Binv
  its = (pcg_iterations(Mgc, g, lambda r: r),
         pcg_iterations(Mgc, g, lambda r: r / d),
         pcg_iterations(Mgc, g, lambda r: Binv2 @ r))
  print("CG iterations on clamped GN x = g to 1e-8: none %d  Jacobi %d"
        "  block-Jacobi %d" % its, file=log)
  return Hgnc, Hex, G

def data_report(d_min, sites_ref, log):
  from mmtbx.refinement.curvature_experiments.stage2 import atom_coupling as AC
  from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
  model, fmodel = T.get_fmodel(d_min=d_min, noise_fraction=0.05)
  # model.process() reorders the atoms: map the processed order (sites_ref)
  # onto the order of the unprocessed model behind fmodel
  sites = np.array(fmodel.xray_structure.sites_cart())
  dist = np.linalg.norm(sites_ref[:, None, :] - sites[None, :, :], axis=2)
  perm = dist.argmin(axis=1)
  assert dist.min(axis=1).max() < 1e-6 and len(set(perm)) == len(perm)
  calc = AB.atom_block_calculator(fmodel)
  D = AC.all_derivatives(calc)
  Hd = AC.gn_blocks(calc, D, exact_phase=True)[:, :3, :, :3]
  Hd = Hd[perm][:, :, perm]
  M = flat(Hd)
  print("data GN (exact phase), d_min %.1f A, n_work %d:" % (
    d_min, int(calc.work.sum())), file=log)
  spectrum_line("data GN xyz", M, log)
  ds, bs, coupled = frob_shares(Hd)
  print("  Frobenius share diagonal %.3f  per-atom blocks %.3f" % (ds, bs),
        file=log)
  kJ = census(jacobi_scaled(M))[3]; kB = census(block_scaled(M))[3]
  print("  kappa Jacobi %.1e  block-Jacobi %.1e" % (kJ, kB), file=log)
  return Hd

def main():
  log = open("assembly.out", "w")
  class Tee:
    def write(self, s): sys.stdout.write(s); log.write(s)
    def flush(self): sys.stdout.flush(); log.flush()
  tee = Tee()
  random.seed(0); flex.set_random_seed(0)
  model, fmodel = T.get_fmodel(d_min=1.5, noise_fraction=0.05)
  model.process(make_restraints=True)
  grm = model.get_restraints_manager().geometry
  xrs = model.get_xray_structure()
  uc = xrs.unit_cell()
  sites0 = np.array(xrs.sites_cart())
  print("1yjp: %d atoms, %s, %s" % (sites0.shape[0], xrs.space_group_info(),
                                    uc), file=tee)
  Hgn0, Hex0, G0 = geometry_report("deposited", grm, sites0, uc, tee)
  xs = xrs.deep_copy_scatterers(); xs.shake_sites_in_place(mean_distance=0.3)
  sites1 = np.array(xs.sites_cart())
  geometry_report("shaken 0.3 A", grm, sites1, uc, tee)
  print("\n=== data term at the deposited geometry (stage 2 calculator)",
        file=tee)
  for d_min in (1.5, 3.0):
    Hd = data_report(d_min, sites0, tee)
    Mg = flat(total(Hgn0, TYPES)); Md = flat(Hd)
    print("  trace ratio geometry GN / data GN: %.1f ;  lambda_max ratio: %.1f"
          % (np.trace(Mg) / np.trace(Md),
             np.linalg.eigvalsh(Mg).max() / np.linalg.eigvalsh(Md).max()),
          file=tee)
  log.close()

if __name__ == "__main__":
  main()
