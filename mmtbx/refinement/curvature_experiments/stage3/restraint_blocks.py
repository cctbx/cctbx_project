# Stage 3, step 1: one geometry restraint at a time on 1yjp.
#
# A restraint is a penalty rho(q) of one scalar geometric function q(x) of
# a few atoms (bond length, angle, dihedral, chiral volume, contact
# distance) or, for planarity, of the vector of plane distances. Its
# Hessian is
#   H = rho''(q) grad q grad q^T + rho'(q) grad^2 q
# (the "GN" term and the residual term). Checks: (1) the analytic gradient
# rho' grad q against cctbx's own gradients(); (2) the analytic Hessian
# blocks (per-atom and pair blocks) against central finite differences of
# cctbx's gradients(); for the dihedral only the end-atom blocks are
# analytic; for planarity the exact matrix comes from second-order
# eigenvalue perturbation of lambda_min and the GN term from the Jacobian; (3) the angle diagonal against
# cctbx's angle.grads_and_curvs(); (4) the size of the residual term, the
# rank of the GN term and the number of negative eigenvalues of the exact
# per-restraint matrix, at the deposited and at a shaken (0.3 A) geometry;
# (5) synthetic cases: a regular hexagon (exact planar curvature equals
# (n-3)/(n-1) of the fixed-plane term), a three-atom plane (zero), an angle
# near 180 degrees. Run with build/bin/libtbx.python; output saved as
# restraint_blocks.out.
import sys, math, random
import numpy as np
import iotbx.pdb
import mmtbx.model
from scitbx.array_family import flex
from libtbx.utils import null_out
from cctbx import geometry_restraints as gr
from mmtbx.regression import tst_mmtbx_refinement_wrappers_1 as W

K = 180.0 / math.pi
I3 = np.eye(3)

def skew(v):
  return np.array([[0., -v[2], v[1]], [v[2], 0., -v[0]], [-v[1], v[0], 0.]])

def unit(v):
  n = np.linalg.norm(v)
  return v / n, n

# ---------------------------------------------------------------- penalties
# rho as a function of the geometric coordinate q; delta = q0 - q.

def harmonic(delta, w, slack):
  """rho = w delta_s^2; returns (d rho/dq, d2 rho/dq2)."""
  if delta > slack: ds = delta - slack
  elif delta >= -slack: ds = 0.
  else: ds = delta + slack
  rho2 = 2 * w if (slack == 0 or ds != 0) else 0.
  return -2 * w * ds, rho2

def sinusoidal(delta, w, P):
  """rho = w 9600/P^2 (1 - cos(P delta)), delta in degrees."""
  a = P * delta / K
  return -w * 9600. / P / K * math.sin(a), w * 9600. / K / K * math.cos(a)

# ---------------------------------------------------------------- geometry
# Each returns q, grad q (n,3) and grad^2 q (n,3,n,3) or None.

def bond_q(x):
  b, d = x[0] - x[1], np.linalg.norm(x[0] - x[1])
  bh = b / d
  P = (I3 - np.outer(bh, bh)) / d
  g = np.array([bh, -bh])
  G = np.array([[P, -P], [-P, P]]).transpose(0, 2, 1, 3)
  return d, g, G

def angle_q(x):
  """Angle at x[1] in degrees."""
  u, r0 = unit(x[0] - x[1]); v, r2 = unit(x[2] - x[1])
  c = max(-1., min(1., u @ v)); th = math.acos(c); s = math.sin(th)
  e0 = (v - c * u) / s; e2 = (u - c * v) / s
  n = np.cross(u, e0)
  G00 = (np.outer(u, e0) + np.outer(e0, u) + c / s * np.outer(n, n)) / r0 ** 2
  G22 = (np.outer(v, e2) + np.outer(e2, v) + c / s * np.outer(n, n)) / r2 ** 2
  G02 = -np.outer(n, n) / (r0 * r2 * s)
  G01 = -(G00 + G02); G21 = -(G22 + G02.T)
  G11 = G00 + G22 + G02 + G02.T
  g = np.array([-e0 / r0, e0 / r0 + e2 / r2, -e2 / r2])
  G = np.array([[G00, G01, G02], [G01.T, G11, G21.T], [G02.T, G21, G22]])
  return K * th, K * g, K * G.transpose(0, 2, 1, 3)

def dihedral_q(x):
  """Dihedral in degrees with cctbx's sign; exact end-atom blocks only."""
  d01, d21, d23 = x[0] - x[1], x[2] - x[1], x[2] - x[3]
  A = np.cross(d01, d21); B = np.cross(d21, d23)
  G2 = d21 @ d21; Gn = math.sqrt(G2)
  cs = max(-1., min(1., A @ B / math.sqrt((A @ A) * (B @ B))))
  chi = math.acos(cs)
  if d21 @ np.cross(A, B) < 0: chi = -chi
  g0 = Gn * A / (A @ A); g3 = -Gn * B / (B @ B)
  cF = (d01 @ d21) / G2; cH = (d21 @ d23) / G2
  g1 = (cF - 1) * g0 - cH * g3; g2 = (cH - 1) * g3 - cF * g0
  a = d21 / Gn
  p0 = d01 - (d01 @ a) * a; rh0, rho0 = unit(p0); e0 = rho0 * g0
  x32 = x[3] - x[2]
  p3 = x32 - (x32 @ a) * a; rh3, rho3 = unit(p3); e3 = rho3 * g3
  H00 = -(np.outer(rh0, e0) + np.outer(e0, rh0)) / rho0 ** 2
  H33 = -(np.outer(rh3, e3) + np.outer(e3, rh3)) / rho3 ** 2
  ends = {(0, 0): K * H00, (3, 3): K * H33, (0, 3): np.zeros((3, 3))}
  return K * chi, K * np.array([g0, g1, g2, g3]), ends

def chirality_q(x, sign):
  """q = -sign * V, V = d01 . (d02 x d03); cctbx delta = V0 + sign V."""
  d01, d02, d03 = x[1] - x[0], x[2] - x[0], x[3] - x[0]
  V = d01 @ np.cross(d02, d03)
  g1, g2, g3 = np.cross(d02, d03), np.cross(d03, d01), np.cross(d01, d02)
  g = np.array([-(g1 + g2 + g3), g1, g2, g3])
  G = np.zeros((4, 3, 4, 3))
  blocks = {(1, 2): -skew(d03), (1, 3): skew(d02), (2, 3): -skew(d01),
            (0, 1): skew(x[2] - x[3]), (0, 2): skew(x[3] - x[1]),
            (0, 3): skew(x[1] - x[2])}
  for (a, b), M in blocks.items():
    G[a, :, b, :] = M; G[b, :, a, :] = M.T
  return -sign * V, -sign * g, -sign * G

def plane_q(x, w, nref=None):
  """Plane distances delta_c, their Jacobian J[c,b,:] (with the turning of
  the normal), the fixed-plane Jacobian, and the normal."""
  n = len(x); Wt = w.sum()
  y = x - (w[:, None] * x).sum(0) / Wt
  M = (w[:, None, None] * y[:, :, None] * y[:, None, :]).sum(0)
  lam, v = np.linalg.eigh(M)
  nh = v[:, 0]
  if nref is not None and nh @ nref < 0: nh = -nh; v = -v
  delta = y @ nh
  J = np.zeros((n, n, 3)); Jfp = np.zeros((n, n, 3))
  for c in range(n):
    for b in range(n):
      Jfp[c, b] = nh * ((c == b) - w[b] / Wt)
      J[c, b] = Jfp[c, b].copy()
      for k in (1, 2):
        vk = v[:, k]
        J[c, b] += w[b] * (vk @ y[c]) / (lam[0] - lam[k]) * (
          delta[b] * vk + (y[b] @ vk) * nh)
  return delta, J, Jfp, nh, lam, v, y

def plane_exact(x, w, nref=None):
  """Exact Hessian of lambda_min by second-order eigenvalue perturbation:
  H_ab = 2 w_a (d_ab - w_b/W) n n^T + 2 sum_k v_a^k v_b^k^T / (l_1 - l_k),
  v_a^k = w_a [delta_a n_k + (y_a . n_k) n]."""
  delta, J, Jfp, nh, lam, v, y = plane_q(x, w, nref)
  n = len(x); Wt = w.sum()
  H = np.zeros((n, 3, n, 3))
  for a in range(n):
    for b in range(n):
      H[a, :, b, :] = 2 * w[a] * ((a == b) - w[b] / Wt) * np.outer(nh, nh)
      for k in (1, 2):
        vk = v[:, k]
        va = w[a] * (delta[a] * vk + (y[a] @ vk) * nh)
        vb = w[b] * (delta[b] * vk + (y[b] @ vk) * nh)
        H[a, :, b, :] += 2 * np.outer(va, vb) / (lam[0] - lam[k])
  return H

def nonbonded_q(x):
  return bond_q(x)

# ---------------------------------------------------------------- cctbx side

def cctbx_object(kind, sites, p, extra):
  sc = flex.vec3_double(sites)
  if kind == "bond": return gr.bond(sites_cart=sc, proxy=p)
  if kind == "angle": return gr.angle(sites_cart=sc, proxy=p)
  if kind == "dihedral": return gr.dihedral(sites_cart=sc, proxy=p)
  if kind == "chirality": return gr.chirality(sites_cart=sc, proxy=p)
  if kind == "planarity": return gr.planarity(sites_cart=sc, proxy=p)
  if kind == "nonbonded":
    return gr.nonbonded_prolsq(sites_cart=sc, proxy=p, function=extra)
  raise RuntimeError(kind)

def cctbx_grad(kind, sites, p, extra):
  return np.array(list(cctbx_object(kind, sites, p, extra).gradients()))

def fd_hessian(kind, sites, p, extra, h=1.e-5):
  """Central differences of cctbx's gradients(); (n,3,n,3)."""
  iseqs = list(p.i_seqs); n = len(iseqs)
  H = np.zeros((n, 3, n, 3))
  for b in range(n):
    for beta in range(3):
      sp = sites.copy(); sm = sites.copy()
      sp[iseqs[b], beta] += h; sm[iseqs[b], beta] -= h
      H[:, :, b, beta] = (cctbx_grad(kind, sp, p, extra)
                          - cctbx_grad(kind, sm, p, extra)) / (2 * h)
  return H

# ---------------------------------------------------------------- analytic

def analytic(kind, sites, p, extra):
  """Returns dict with grad (n,3), gn (n,3,n,3), exact (n,3,n,3) or None,
  partial exact blocks, rho2."""
  x = sites[list(p.i_seqs)]
  obj = cctbx_object(kind, sites, p, extra)
  out = {}
  if kind in ("bond", "angle", "dihedral", "chirality"):
    if kind == "bond":
      q, g, G = bond_q(x)
      assert not p.top_out
      r1, r2 = harmonic(obj.delta, p.weight, p.slack)
    elif kind == "angle":
      q, g, G = angle_q(x)
      r1, r2 = harmonic(obj.delta, p.weight, p.slack)
      out["cctbx_curvs"] = np.array(list(obj.grads_and_curvs()))[3:6]
    elif kind == "dihedral":
      q, g, G = dihedral_q(x)
      assert not p.top_out
      if p.periodicity > 0: r1, r2 = sinusoidal(obj.delta, p.weight, p.periodicity)
      else: r1, r2 = harmonic(obj.delta, p.weight, p.slack)
    else:
      q, g, G = chirality_q(x, obj.delta_sign)
      r1, r2 = harmonic(obj.delta, p.weight, 0.)
    out["q"] = q
    if kind == "bond": out["cctbx_q"] = obj.distance_model
    elif kind == "chirality": out["cctbx_q"] = -obj.delta_sign * obj.volume_model
    else: out["cctbx_q"] = obj.angle_model
    out["grad"] = r1 * g
    gf = g.reshape(-1)
    out["gn"] = (r2 * np.outer(gf, gf)).reshape(g.shape + g.shape)
    out["rho2"] = r2
    if kind == "dihedral":
      out["exact"] = None
      out["blocks"] = dict((ab, out["gn"][ab[0], :, ab[1], :] + r1 * M)
                           for ab, M in G.items())
    else:
      out["exact"] = out["gn"] + r1 * G
  elif kind == "nonbonded":
    q, g, G = nonbonded_q(x)
    gap = p.vdw_distance - q
    if gap <= 0: r1 = r2 = 0.
    else: r1, r2 = -4 * extra.c_rep * gap ** 3, 12 * extra.c_rep * gap ** 2
    out["q"] = q; out["cctbx_q"] = obj.delta
    out["grad"] = r1 * g
    gf = g.reshape(-1)
    out["gn"] = (r2 * np.outer(gf, gf)).reshape(g.shape + g.shape)
    out["exact"] = out["gn"] + r1 * G
    out["rho2"] = r2; out["gap"] = gap
  elif kind == "planarity":
    w = np.array(list(p.weights))
    nref = np.array(obj.normal())
    delta, J, Jfp, nh, lam, v, y = plane_q(x, w, nref=nref)
    n = len(x)
    out["cctbx_q"] = np.array(list(obj.deltas())); out["q"] = delta
    out["grad"] = 2 * (w * delta)[:, None] * nh[None, :]
    Jf = J.reshape(n, -1); Jfpf = Jfp.reshape(n, -1)
    out["gn"] = (2 * (Jf.T * w) @ Jf).reshape(n, 3, n, 3)
    out["gn_fixed"] = (2 * (Jfpf.T * w) @ Jfpf).reshape(n, 3, n, 3)
    out["exact"] = plane_exact(x, w, nref=nref)
    out["J"] = J; out["lam"] = lam; out["normal"] = nh
    out["rho2"] = 2 * w.max()
  return out

def fd_plane_jacobian(x, w, nref, h=1.e-6):
  n = len(x); J = np.zeros((n, n, 3))
  for b in range(n):
    for beta in range(3):
      xp = x.copy(); xm = x.copy(); xp[b, beta] += h; xm[b, beta] -= h
      J[:, b, beta] = (plane_q(xp, w, nref)[0] - plane_q(xm, w, nref)[0]) / (2 * h)
  return J

# ---------------------------------------------------------------- driver

def rel(a, b):
  nb = np.linalg.norm(b)
  return np.linalg.norm(a - b) / nb if nb > 0 else np.linalg.norm(a - b)

def eig_census(H):
  n = H.shape[0] * 3
  lam = np.linalg.eigvalsh(H.reshape(n, n))
  scale = max(abs(lam).max(), 1e-300)
  return ((lam < -1e-8 * scale).sum(), (abs(lam) <= 1e-8 * scale).sum(),
          (lam > 1e-8 * scale).sum())

def run_kind(kind, proxies, sites, extra, log):
  stats = dict(n=0, grad=0., q=0., hess=0., curvs=0., jac=0., gn_only=0.,
               resid=[], neg=0, rank_gn=set(), rank_ex=set(), null_ex=set(),
               rho2neg=0, active=0, blocks=0., gn_eig=[], rho2zero=0)
  for p in proxies:
    an = analytic(kind, sites, p, extra)
    gc = cctbx_grad(kind, sites, p, extra)
    stats["n"] += 1
    if kind == "nonbonded" and an["gap"] <= 0:
      assert np.abs(gc).max() == 0
      continue
    stats["active"] += 1
    stats["q"] = max(stats["q"], np.abs(an["q"] - an["cctbx_q"]).max())
    stats["grad"] = max(stats["grad"], rel(an["grad"], gc))
    Hfd = fd_hessian(kind, sites, p, extra)
    if an["rho2"] < 0: stats["rho2neg"] += 1
    if an["rho2"] == 0: stats["rho2zero"] += 1
    ng = an["gn"].shape[0] * 3
    stats["gn_eig"].append(np.linalg.eigvalsh(an["gn"].reshape(ng, ng)).max())
    if an["exact"] is not None:
      stats["hess"] = max(stats["hess"], rel(an["exact"], Hfd))
    if kind == "dihedral":
      for (a, b), M in an["blocks"].items():
        stats["blocks"] = max(stats["blocks"], rel(M, Hfd[a, :, b, :]))
    if kind == "angle":
      d = np.array([an["exact"][a, :, a, :].diagonal() for a in range(3)])
      stats["curvs"] = max(stats["curvs"], rel(d, an["cctbx_curvs"]))
    if kind == "planarity":
      w = np.array(list(p.weights)); x = sites[list(p.i_seqs)]
      Jfd = fd_plane_jacobian(x, w, nref=an["normal"])
      stats["jac"] = max(stats["jac"], rel(an["J"], Jfd))
    stats["resid"].append(rel(Hfd, an["gn"]))
    neg, null, pos = eig_census(Hfd)
    if neg > 0: stats["neg"] += 1
    stats["rank_ex"].add(pos + neg); stats["null_ex"].add(null)
    stats["rank_gn"].add(eig_census(an["gn"])[2])
  r = np.array(stats["resid"])
  print("%-10s n=%3d active=%3d |q-q_cctbx|=%.1e grad=%.1e hess=%.1e"
        " blocks=%.1e curvs=%.1e jac=%.1e" % (
        kind, stats["n"], stats["active"], stats["q"], stats["grad"],
        stats["hess"], stats["blocks"], stats["curvs"], stats["jac"]), file=log)
  print("           |H-GN|/|GN|: median %.3f  90%% %.3f  max %.3f ;"
        " proxies with neg. eigenvalue %d ; rho''<0: %d ; rank GN %s ;"
        " rank exact %s ; null exact %s" % (
        np.median(r), np.percentile(r, 90), r.max(), stats["neg"],
        stats["rho2neg"], sorted(stats["rank_gn"]), sorted(stats["rank_ex"]),
        sorted(stats["null_ex"])), file=log)
  e = np.array(stats["gn_eig"])
  print("           largest GN eigenvalue (A^-2): median %.3g  min %.3g  max %.3g ;"
        " rho''=0: %d" % (np.median(e), e.min(), e.max(), stats["rho2zero"]),
        file=log)
  return stats

def synthetic(log):
  print("\nSynthetic cases", file=log)
  # regular hexagon, planar: exact curvature = GN with turning normal
  w0 = 1 / 0.02 ** 2
  for n in (3, 4, 6):
    x = np.array([[1.4 * math.cos(2 * math.pi * i / n),
                   1.4 * math.sin(2 * math.pi * i / n), 0.] for i in range(n)])
    w = np.full(n, w0)
    p = gr.planarity_proxy(i_seqs=list(range(n)), weights=flex.double(w))
    an = analytic("planarity", x, p, None)
    Hfd = fd_hessian("planarity", x, p, None)
    dg = np.array([an["gn"][a, 2, a, 2] for a in range(n)])
    dfp = np.array([an["gn_fixed"][a, 2, a, 2] for a in range(n)])
    print("  %d-gon: |H_fd-GN|/|GN| = %.1e ; zz diag GN/(2w) = %s ;"
          " fixed-plane/(2w) = %s ; (n-3)/n = %.4f (n-1)/n = %.4f ;"
          " rank GN %d" % (n, rel(Hfd, an["gn"]) if n > 3 else
          np.abs(Hfd).max(), np.round(dg / (2 * w0), 4)[0],
          np.round(dfp / (2 * w0), 4)[0], (n - 3.) / n, (n - 1.) / n,
          eig_census(an["gn"])[2]), file=log)
  # angle near 180 degrees: formula vs finite differences
  for th in (120., 170., 179.):
    a = th / K
    x = np.array([[1.5, 0, 0], [0, 0, 0], [1.5 * math.cos(a), 1.5 * math.sin(a), 0]])
    p = gr.angle_proxy(i_seqs=(0, 1, 2), angle_ideal=th - 5., weight=1 / 1.5 ** 2)
    an = analytic("angle", x, p, None)
    Hfd = fd_hessian("angle", x, p, None)
    # exact out-of-plane vertex curvature: rho_q' K d2theta_zz with
    # rho_q' = -2 w delta, delta = ideal - model = -5 deg, and
    # d2theta_zz = -2 tan(theta/2)/r^2 for equal arms
    delta = -5.
    formula = -2 * p.weight * delta * K * (-2 * math.tan(a / 2) / 1.5 ** 2)
    print("  angle %5.1f deg: |H-H_fd|/|H_fd| = %.1e ; vertex zz curvature"
          " %.6e (formula 4 w delta K tan(th/2)/r^2: %.6e)" % (
          th, rel(an["exact"], Hfd), an["exact"][1, 2, 1, 2], formula),
          file=log)

def main():
  log = open("restraint_blocks.out", "w")
  class Tee:
    def write(self, s): sys.stdout.write(s); log.write(s)
    def flush(self): sys.stdout.flush(); log.flush()
  tee = Tee()
  random.seed(0); flex.set_random_seed(0)
  pdb_inp = iotbx.pdb.input(source_info=None, lines=W.pdb_str)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  model.process(make_restraints=True)
  grm = model.get_restraints_manager().geometry
  xrs = model.get_xray_structure()
  nbf = grm.nonbonded_function
  print("nonbonded function:", type(nbf).__name__, "c_rep", nbf.c_rep,
        "k_rep", nbf.k_rep, "irexp", nbf.irexp, "rexp", nbf.rexp, file=tee)
  geoms = [("deposited", np.array(xrs.sites_cart()))]
  xs = xrs.deep_copy_scatterers(); xs.shake_sites_in_place(mean_distance=0.3)
  geoms.append(("shaken 0.3 A", np.array(xs.sites_cart())))
  for name, sites in geoms:
    print("\n=== %s geometry" % name, file=tee)
    pp = grm.pair_proxies(sites_cart=flex.vec3_double(sites))
    kinds = [("bond", pp.bond_proxies.simple, None),
             ("angle", grm.angle_proxies, None),
             ("dihedral", grm.dihedral_proxies, None),
             ("chirality", grm.chirality_proxies, None),
             ("planarity", grm.planarity_proxies, None),
             ("nonbonded", pp.nonbonded_proxies.simple, nbf)]
    nper = {}
    for kind, proxies, extra in kinds:
      if kind == "dihedral":
        per = [p.periodicity for p in proxies]
        print("dihedral periodicities:", dict((v, per.count(v)) for v in set(per)),
              file=tee)
      run_kind(kind, proxies, sites, extra, tee)
  synthetic(tee)
  log.close()

if __name__ == "__main__":
  main()
