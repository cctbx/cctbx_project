# Stage 4, refinement trials: restrained refinement of the four small
# real-data structures of small_set.py from shaken starts, comparing the
# current Phenix minimizer with the curvature-based steps of section 6.
#
# All variants share: ml target, direct summation, phenix.refine's weights
# (mmtbx.refinement.weights, wxc_scale 0.5) or servalcat's weight rule,
# the geometry restraints of the model, the isotropic ADP restraints of
# mmtbx (sphere 5 A), three macro-cycles with alpha/beta and the scales
# (k_total, bulk solvent) re-estimated at the start of each, box bounds
# where the minimizer takes them (xyz +-5 A, B in [1, 200]).
#
#   lbfgsb        1  what Phenix does today: per macro-cycle 25 L-BFGS-B
#                    iterations on xyz (wx*data + geometry), then 25 on
#                    u_iso (wxu*data + ADP restraint)
#   lbfgs_jacobi  2  xyz step by plain L-BFGS in variables scaled by the
#                    square root of the diagonal of the combined GN matrix
#                    (restraints + wx*data); u step as 1
#   lbfgs_sparse  3  as 2, scaled by the Cholesky factor of the sparse form
#                    (restraint pair blocks + wx*per-atom data blocks)
#   newton_full   4  xyz step by damped Gauss-Newton with the full combined
#                    GN matrix, Marquardt damping mu*diag, dense solve, up
#                    to NEWTON_ITERATIONS accepted steps; u step as 1
#   serval_*      5  servalcat's step on the joint (xyz, u) problem: matrix
#                    = restraint GN pair blocks + w*per-atom data blocks
#                    (+ ADP restraint pair terms), Jacobi scaling, CG on
#                    A + gamma*1 with servalcat's gamma rule
#                    (src/refine/cgsolve.hpp), shifts clipped (1 A, 30 A^2)
#                    and halved up to twice until the target decreases
#                    (refine/refine.py run_cycle); NEWTON_ITERATIONS cycles
#                    per macro-cycle; the data weight is phenix's wx
#                    (serval_phenix_w) or servalcat's exp(0.9104 d_min +
#                    0.2162) converted to our normalisation and adjusted by
#                    the bond rms Z rule (serval_serval_w); the ADP
#                    restraint carries wx/wxu in both. As in servalcat
#                    (src/refine/geom.hpp, calc_adp_restraint), the ADP
#                    restraint weights depend on the current interatomic
#                    distances but only their u derivatives enter the
#                    gradient and the matrix, so the joint gradient omits
#                    w_adp dA/dx
#   serval_full   5' as serval_phenix_w with the full data GN matrix
#                    (inter-atom data coupling kept)
#
# The matrices are those of wideb.py / small_set.py (stage 2 and 3
# formulas: exact-phase Gauss-Newton data blocks, clamped GN restraint
# blocks, GN ADP pair terms), rebuilt at the current structure from a
# per-atom Jacobian (restrained_trials.jacobian) instead of the pair-block
# einsum, with the alpha, beta the target functor froze.
#
# Reference = the deposited model refined to convergence with our own
# target by the baseline (REF_MACRO_CYCLES macro-cycles from the deposited
# model; cached in restrained_trials_ref.json). The deposited model is
# not the minimum of our target (different programs, weights, and for
# 1yjo anisotropic ADPs converted to isotropic), so distances to it would
# penalise whichever method converges fastest; the B-only check that
# settled this is b_only_check.py / .out. The shaken start is 0.3 A mean
# shift and B +-10 A^2 from the deposited model. Per evaluation the trace
# records r_work, r_free, RMSD to the reference sites (raw and with the
# mean shift removed), RMS B error against the reference (mean removed)
# and wall time; per macro-cycle the per-class RMSD and the bond rms
# deviation; the final sites and B are stored.
#
# Run with build/bin/libtbx.python restrained_trials.py [--smoke]
# [--structures=1yjo,1akg] [--variants=a,b] [--starts=N]; output
# restrained_trials.out / .json next to this file.
import os, sys, math, json, time, random
import numpy as np
import libtbx.load_env
import mmtbx.refinement.data
import mmtbx.refinement.weights
import mmtbx.refinement.refinement_flags
import mmtbx.refinement.adp_refinement
from scitbx import minimizers
from cctbx import adptbx
from cctbx.array_family import flex
from libtbx.utils import null_out
import scipy.linalg
from mmtbx.refinement.curvature_experiments.stage3 import assembly as ASM
from mmtbx.refinement.curvature_experiments.stage3 import restraint_blocks as RB
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage3 import adp_occ as ADP
from mmtbx.refinement.curvature_experiments.stage4 import wideb as W
from mmtbx.refinement.curvature_experiments.stage4 import small_set as S

EIGHT_PI_SQ = 8 * math.pi ** 2
MACRO_CYCLES = 3
LBFGS_ITERATIONS = 25
NEWTON_ITERATIONS = 10
MAX_XYZ_SHIFT = 5.0
B_MIN, B_MAX = 1.0, 200.0
SHAKE_SITES, SHAKE_B = 0.3, 10.0
N_STARTS = 3
REF_MACRO_CYCLES = 8
VARIANTS = ["lbfgsb", "lbfgs_jacobi", "lbfgs_sparse", "newton_full",
            "serval_phenix_w", "serval_serval_w", "serval_full"]
SERVAL_CLIP_X = 1.0                    # A, per coordinate
SERVAL_CLIP_U = 30.0 / EIGHT_PI_SQ     # 30 A^2


class Tee(object):
  def __init__(self, path, append=False):
    self.f = open(path, "a" if append else "w")
  def __call__(self, *args):
    s = " ".join(str(a) for a in args)
    print(s); sys.stdout.flush(); self.f.write(s + "\n"); self.f.flush()


def rms(v):
  v = np.asarray(v, dtype=float)
  return math.sqrt(np.mean(v * v)) if v.size else 0.0


# ------------------------------------------------------------------ setup

def setup(name, pdb, mtz):
  """Model with restraints and refinement flags, fmodel with scales, as
  small_set.load (seeded first: the free set is generated there);
  returns (model, fmodel)."""
  flex.set_random_seed(0); random.seed(0)
  model, fmodel = S.load(name, pdb, mtz)
  rf = mmtbx.refinement.refinement_flags.manager(
    individual_sites=True, individual_adp=True,
    sites_individual=flex.bool(model.size(), True),
    adp_individual_iso=flex.bool(model.size(), True))
  model.set_refinement_flags(flags=rf)
  return model, fmodel


def shake_in_place(model, fmodel, seed):
  flex.set_random_seed(seed); random.seed(seed)
  xrs = model.get_xray_structure()
  assert xrs is fmodel.xray_structure
  xrs.shake_sites_in_place(mean_distance=SHAKE_SITES)
  b = np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
  b = np.maximum(b + (np.array(flex.random_double(len(b))) * 2 - 1) * SHAKE_B, 2.0)
  xrs.set_u_iso(values=flex.double(list(b / EIGHT_PI_SQ)))
  sync_model(model, fmodel)
  fmodel.update_xray_structure(update_f_calc=True, update_f_mask=True)
  fmodel.update_all_scales(remove_outliers=False, log=null_out())


def sync_model(model, fmodel):
  xrs = fmodel.xray_structure
  model.set_sites_cart(sites_cart=xrs.sites_cart())
  model.set_b_iso(values=xrs.extract_u_iso_or_u_equiv() * adptbx.u_as_b(1.0))
  assert model.get_xray_structure() is fmodel.xray_structure


def phenix_weights(model, fmodel):
  """phenix.refine's wx (xyz) and wxu (adp), scales applied."""
  params = mmtbx.refinement.weights.master_params.extract()
  w = mmtbx.refinement.weights.weight(
    fmodel=fmodel, model=model, correct_special_position_tolerance=1.0,
    target_weights_params=params, macro_cycle=0, show_summary=False,
    log=null_out())
  return (w.xyz_weights_result.wx * w.xyz_weights_result.wx_scale,
          w.adp_weights_result.wx * w.adp_weights_result.wx_scale)


def servalcat_weight(d_min):
  """servalcat refine_xtal.py: weight = exp(0.9104 reso + 0.2162) on its
  target w*LL + geom with LL = 2 * sum over work reflections of -log p
  and geom = sum of (delta/sigma)^2. Our target is wx * (1/N_work) sum
  (-log p) + (1/N_r) sum (delta/sigma)^2, so the same balance needs
  wx = 2 * w * N_work / N_r (N_r = number of geometry restraints incl.
  nonbonded); the conversion is done by the caller."""
  return math.exp(0.9104 * d_min + 0.2162)


def bond_rmsz(model):
  grm = model.get_restraints_manager().geometry
  sc = model.get_sites_cart()
  bp = grm.pair_proxies(sites_cart=sc).bond_proxies
  deltas = np.array(bp.simple.deltas(sites_cart=sc))
  w = np.array([p.weight for p in bp.simple])
  rmsd = rms(deltas)
  return rmsd, math.sqrt(np.mean(deltas * deltas * w))


# ------------------------------------------------------------------ trace

class trace(object):
  def __init__(self, fmodel, truth_sites, truth_b, classes):
    self.fmodel = fmodel
    self.truth_sites = truth_sites
    self.truth_b = truth_b
    self.classes = classes
    self.rows = []
    self.mc_rows = []
    self.n_eval = 0
    self.mc = 0
    self.step = "start"
    self.t0 = time.time()
    self.matrix_time = 0.0
    self.n_matrix = 0

  def errors(self):
    xrs = self.fmodel.xray_structure
    d = np.array(xrs.sites_cart()) - self.truth_sites
    dc = d - d.mean(axis=0)
    b = np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
    db = b - self.truth_b; dbc = db - db.mean()
    return dict(rmsd=rms(np.linalg.norm(d, axis=1)),
                rmsd_c=rms(np.linalg.norm(dc, axis=1)),
                err_b=rms(dbc)), dc, dbc

  def record(self, target=None):
    e, dc, dbc = self.errors()
    row = dict(n_eval=self.n_eval, t=time.time() - self.t0, mc=self.mc,
               step=self.step, target=target, r_work=self.fmodel.r_work(),
               r_free=self.fmodel.r_free())
    row.update(e)
    self.rows.append(row)
    return row

  def record_macro_cycle(self, model, wx, wxu, w_adp):
    e, dc, dbc = self.errors()
    row = dict(mc=self.mc, n_eval=self.n_eval, t=time.time() - self.t0,
               r_work=self.fmodel.r_work(), r_free=self.fmodel.r_free(),
               wx=wx, wxu=wxu, w_adp=w_adp, matrix_time=self.matrix_time,
               n_matrix=self.n_matrix)
    row.update(e)
    for c in ("mc", "sc", "wat"):
      sel = self.classes == c
      if sel.any():
        row["rmsd_" + c] = rms(np.linalg.norm(dc[sel], axis=1))
        row["err_b_" + c] = rms(dbc[sel])
    row["bond_rmsd"], row["bond_rmsz"] = bond_rmsz(model)
    self.mc_rows.append(row)
    return row


# --------------------------------------------------- restrained target

class target(object):
  """wx * data + geometry (xyz) + w_adp * ADP restraint (u) over the
  variables of one mode: "xyz" (sites_cart, 3n), "adp" (u_iso, n) or
  "joint" (sites_cart | u_iso, 4n). Counts evaluations into the trace.
  Interface of scitbx.minimizers.lbfgs calculators.
  In "joint" mode the ADP restraint is evaluated at the current sites but
  only its u gradient is added, as servalcat does: the coordinate
  gradient is not the derivative of the target (see the header)."""

  def __init__(self, model, fmodel, mode, wx, w_adp, tr):
    self.model, self.fmodel, self.mode = model, fmodel, mode
    self.wx, self.w_adp, self.tr = wx, w_adp, tr
    self.rm = model.get_restraints_manager()
    self.adp_params = mmtbx.refinement.adp_refinement.\
      adp_restraints_master_params.extract().iso
    self.n = model.size()
    # alpha, beta as the functor freezes them (same fmodel state)
    self.alpha_beta = fmodel.alpha_beta()
    self.data = mmtbx.refinement.data.fs(fmodel=fmodel)
    if mode == "xyz": self.data.set_refine_sites()
    elif mode == "adp": self.data.set_refine_u_iso()
    else: self.data.set_refine_sites_and_u_iso()
    self.x = self.data.get_x()
    n = self.n
    lo, up = [], []
    if mode in ("xyz", "joint"):
      s = np.array(self.x[:3 * n])
      lo.append(s - MAX_XYZ_SHIFT); up.append(s + MAX_XYZ_SHIFT)
    if mode in ("adp", "joint"):
      lo.append(np.full(n, adptbx.b_as_u(B_MIN)))
      up.append(np.full(n, adptbx.b_as_u(B_MAX)))
    self.lower_bound = flex.double(np.concatenate(lo))
    self.upper_bound = flex.double(np.concatenate(up))
    self.bound_flags = flex.int(self.x.size(), 2)
    self.n_restraints = None
    self.n_adp_restraints = None
    self.update(self.x)

  def update(self, x):
    self.x = x
    self.data.update(x=x)
    xrs = self.fmodel.xray_structure
    n = self.n
    t = self.wx * self.data.target()
    g = self.wx * np.array(self.data.gradients())
    self.t_data = self.data.target()
    if self.mode in ("xyz", "joint"):
      e = self.rm.energies_sites(sites_cart=xrs.sites_cart(),
                                 compute_gradients=True)
      t += e.target
      g[:3 * n] += np.array(e.gradients.as_double())
      self.n_restraints = e.number_of_restraints
      self.t_geom = e.target
    if self.mode in ("adp", "joint"):
      ea = self.rm.energies_adp_iso(
        xray_structure=xrs, parameters=self.adp_params,
        use_u_local_only=False, use_hd=False, compute_gradients=True)
      t += self.w_adp * ea.target
      g[-n:] += self.w_adp * np.array(ea.gradients)
      self.n_adp_restraints = ea.number_of_restraints
      self.t_adp = ea.target
    self.t = t
    self.g = flex.double(g)
    self.tr.n_eval += 1
    self.tr.record(target=t)

  def target(self): return self.t
  def gradients(self): return self.g

  def sites(self):
    return np.array(self.fmodel.xray_structure.sites_cart())

  def u(self):
    return np.array(self.fmodel.xray_structure.extract_u_iso_or_u_equiv())


class scaled_general(object):
  """Present a target in variables x' = L^T x (L lower triangular, so
  that the Hessian L^-1 H L^-T is near the identity when L L^T
  approximates H); gradient g' = L^-1 g. For plain L-BFGS (no bounds)."""

  def __init__(self, inner, L):
    self.inner = inner
    self.L = L
    self.x = flex.double(L.T @ np.array(inner.x))

  def update(self, x):
    self.x = x
    xx = scipy.linalg.solve_triangular(self.L.T, np.array(x), lower=False)
    self.inner.update(flex.double(xx))

  def target(self): return self.inner.target()

  def gradients(self):
    g = scipy.linalg.solve_triangular(self.L, np.array(self.inner.gradients()),
                                      lower=True)
    return flex.double(g)


# -------------------------------------------------------------- matrices

def gn_terms(grm, sites, uc):
  """As assembly.proxy_terms but Gauss-Newton blocks only (no exact
  Hessians, so no finite differences for dihedrals): yields (type, atoms,
  rotations, grad, gn, rho2)."""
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
      iseqs = list(p.i_seqs)
      yield kind, iseqs, [I] * len(iseqs), an["grad"], an["gn"], an["rho2"]
  for p in pp.nonbonded_proxies.simple:
    iseqs = list(p.i_seqs)
    t = ASM.nb_term(sites[iseqs], p.vdw_distance, nbf)
    if t is not None:
      yield "nonbonded", iseqs, [I, I], t["grad"], t["gn"], t["rho2"]
  am = pp.nonbonded_proxies.asu_mappings()
  def mapped(i_seq, i_sym):
    rt = am.get_rt_mx(i_seq, i_sym)
    y = np.array(uc.orthogonalize(rt * uc.fractionalize(tuple(sites[i_seq]))))
    return y, ASM.cart_rot(uc, rt)
  for p in pp.nonbonded_proxies.asu:
    xi, Ri = mapped(p.i_seq, 0)
    yj, Rj = mapped(p.j_seq, p.j_sym)
    t = ASM.nb_term(np.array([xi, yj]), p.vdw_distance, nbf)
    if t is not None:
      f = 1.0 if p.j_sym == 0 else 0.5
      yield ("nonbonded_sym", [p.i_seq, p.j_seq], [Ri, Rj], f * t["grad"],
             f * t["gn"], t["rho2"])


def geometry_matrix(grm, sites, uc, n):
  """Clamped GN restraint matrix (3n, 3n) and gradient (3n), unnormalised
  (the caller divides by the number of restraints)."""
  H = np.zeros((3 * n, 3 * n)); G = np.zeros((n, 3))
  for kind, atoms, rots, g, gn, rho2 in gn_terms(grm, sites, uc):
    for a, (ia, Ra) in enumerate(zip(atoms, rots)):
      G[ia] += Ra.T @ g[a]
      if rho2 < 0: continue
      for b, (ib, Rb) in enumerate(zip(atoms, rots)):
        H[3 * ia:3 * ia + 3, 3 * ib:3 * ib + 3] += Ra.T @ gn[a, :, b, :] @ Rb
  return 0.5 * (H + H.T), G.ravel()


def jacobian(calc, with_u):
  """Real Jacobian of the data residual: Jx (n_refl, 3n) = Re(dF/dx_cart
  e^{-i phi}) and, with_u, Ju (n_refl, n) = Re(dF/du_iso e^{-i phi}),
  both times k_model (atom_block_calculator conventions). Also returns
  the relative error of sum_j F_j against k_model F_calc."""
  xrs = calc.xrs
  n = xrs.scatterers().size(); m = len(calc.indices)
  Jx = np.empty((m, 3 * n)); Ju = np.empty((m, n)) if with_u else None
  Fsum = np.zeros(m, dtype=complex)
  f0_cache = {}
  s2f = flex.double(calc.s2)
  for i, sc in enumerate(xrs.scatterers()):
    if sc.scattering_type not in f0_cache:
      f0_cache[sc.scattering_type] = np.array(
        calc.reg.gaussian_not_optional(sc.scattering_type).at_d_star_sq(s2f))
    f0 = f0_cache[sc.scattering_type]
    b = adptbx.u_as_b(sc.u_iso); q = sc.occupancy
    xf = np.array(sc.site)
    Fj = np.zeros(m, dtype=complex)
    dFdx = np.zeros((3, m), dtype=complex)
    env = q * f0 * np.exp(-b * calc.s2 / 4) * calc.k_total
    for R, t in calc.ops:
      alpha = 2 * np.pi * (calc.H @ (R @ xf + t))
      G = env * np.exp(1j * alpha)
      Sm = ((calc.H @ R) @ calc.Fm).T
      Fj += G
      dFdx += 2j * np.pi * Sm * G
    Jx[:, 3 * i:3 * i + 3] = (dFdx * calc.phase).real.T
    if with_u:
      Ju[:, i] = ((-calc.s2 / 4) * Fj * EIGHT_PI_SQ * calc.phase).real
    Fsum += Fj
  ref = calc.k_total * np.array(calc.fmodel.f_calc().data())
  err = np.linalg.norm(Fsum - ref) / np.linalg.norm(ref)
  return Jx, Ju, err


class matrices(object):
  """GN matrices at the current structure of a target object: geometry
  (normalised as the restraints manager does), data (weights w*gn per
  reflection, exact phase), ADP restraint pairs."""

  def __init__(self, calc, log):
    self.calc = calc
    self.log = log
    self.checked = False

  def build(self, need_full, need_u):
    c = self.calc; tr = c.tr
    t0 = time.time()
    xrs = c.fmodel.xray_structure
    n = c.n; uc = xrs.unit_cell()
    sites = c.sites()
    Hg, gg = geometry_matrix(c.rm.geometry, sites, uc, n)
    e = c.rm.energies_sites(sites_cart=xrs.sites_cart(), compute_gradients=True)
    N_r = e.number_of_restraints
    Hg /= N_r; gg /= N_r
    t1 = time.time()
    ab = AB.atom_block_calculator(c.fmodel, alpha_beta=c.alpha_beta)
    Jx, Ju, err = jacobian(ab, need_u)
    t2 = time.time()
    wgn = ab.w * ab.gn
    out = dict(Hg=Hg, N_r=N_r, sum_err=err)
    tr.part_times = getattr(tr, "part_times", [])
    tr.part_times.append([t1 - t0, t2 - t1])
    Wx = wgn[:, None] * Jx
    out["Hx_blocks"] = np.einsum("hia,hib->iab", Jx.reshape(-1, n, 3),
                                 Wx.reshape(-1, n, 3))
    if need_full:
      out["Hx"] = Jx.T @ Wx
    if need_u:
      u = c.u()
      pairs = ADP.pair_list(c.rm.geometry, xrs, c.adp_params.sphere_radius)
      fa, ga, Ha_ex, Ha, _ = ADP.assemble_adp(
        pairs, u, c.adp_params.distance_power, c.adp_params.average_power)
      ea = c.rm.energies_adp_iso(
        xray_structure=xrs, parameters=c.adp_params, use_u_local_only=False,
        use_hd=False, compute_gradients=True)
      N_a = ea.number_of_restraints
      out["Ha"] = Ha / N_a; out["N_a"] = N_a
      out["Hu_diag"] = np.einsum("hi,hi->i", Ju, wgn[:, None] * Ju)
      out["Hxu_blocks"] = np.einsum("hia,hi->ia", Jx.reshape(-1, n, 3),
                                    wgn[:, None] * Ju)
      if need_full:
        out["Hu"] = Ju.T @ (wgn[:, None] * Ju)
        out["Hxu"] = Jx.T @ (wgn[:, None] * Ju)
      if not self.checked:
        rel_a = np.linalg.norm(ga / N_a - np.array(ea.gradients)) / \
          np.linalg.norm(np.array(ea.gradients))
        self.log("    check: ADP restraint gradient (assembled/cctbx) rel. diff %.1e, pairs %d, cctbx count %d" % (
          rel_a, len(pairs), N_a))
    if not self.checked:
      rel_g = np.linalg.norm(gg - np.array(e.gradients.as_double())) / \
        np.linalg.norm(np.array(e.gradients.as_double()))
      self.log("    check: geometry gradient (assembled/cctbx) rel. diff %.1e, N_r %d; sum_j F_j vs k_model F_calc rel. %.1e" % (
        rel_g, N_r, err))
      assert rel_g < 1e-6, rel_g
      assert err < 1e-3, err
      self.checked = True
    tr.part_times[-1].append(time.time() - t2)
    tr.matrix_time += time.time() - t0
    tr.n_matrix += 1
    return out


def block_diag(blocks):
  """(n, m, m) blocks to a dense (n m, n m) block-diagonal matrix."""
  n, m, _ = blocks.shape
  M = np.zeros((n * m, n * m))
  for i in range(n):
    M[m * i:m * i + m, m * i:m * i + m] = blocks[i]
  return M


def xyz_matrices(mats, wx):
  """Combined xyz GN matrix (if the full data part is present) and the
  sparse form, for the data weight wx."""
  P = mats["Hg"] + wx * block_diag(mats["Hx_blocks"])
  M = mats["Hg"] + wx * mats["Hx"] if "Hx" in mats else None
  return M, P


def joint_matrix(mats, wx, w_adp, full):
  """(4n, 4n) joint matrix in block order (sites | u): restraints +
  wx*data (per-atom blocks or full) + w_adp * ADP restraint pairs."""
  n = mats["Hx_blocks"].shape[0]
  A = np.zeros((4 * n, 4 * n))
  if full:
    A[:3 * n, :3 * n] = mats["Hg"] + wx * mats["Hx"]
    A[:3 * n, 3 * n:] = wx * mats["Hxu"]
    A[3 * n:, 3 * n:] = w_adp * mats["Ha"] + wx * mats["Hu"]
  else:
    A[:3 * n, :3 * n] = mats["Hg"] + wx * block_diag(mats["Hx_blocks"])
    for i in range(n):
      A[3 * i:3 * i + 3, 3 * n + i] = wx * mats["Hxu_blocks"][i]
    A[3 * n:, 3 * n:] = w_adp * mats["Ha"] + wx * np.diag(mats["Hu_diag"])
  A[3 * n:, :3 * n] = A[:3 * n, 3 * n:].T
  return 0.5 * (A + A.T)


def shift_projector(xrs, joint):
  """Projector onto the complement of the continuous allowed origin
  shifts (zero-curvature directions; a refinement program fixes the
  origin). Identity when the space group has none. For the joint
  variables the shift acts on the coordinate block only."""
  shifts = W.removal_directions(xrs)[0]
  n = xrs.scatterers().size()
  if not shifts:
    return lambda v: v
  T = []
  for t in shifts:
    if joint:
      T.append(np.concatenate([t, np.zeros(n)]))
    else:
      T.append(t)
  T = np.array(T)
  def proj(v):
    return v - T.T @ (T @ v)
  return proj


SCALE_FLOOR = 0.01


def scaling_factor(P, jacobi):
  """Lower-triangular L with L L^T = P + lambda 1 (or its diagonal for
  the Jacobi variant), lambda = SCALE_FLOOR times the median diagonal.
  Without the floor the softest restraint modes (a side chain at
  occupancy 0.17 and B 70 in 3jqh: eigenvalue 1e-3 against a median
  diagonal of 1.6) are amplified 30-fold in the scaled variables and the
  unbounded line search of plain L-BFGS carried atoms 60 A away along
  them; the floor caps the amplification at 1/sqrt(SCALE_FLOOR)."""
  d = np.diag(P)
  lam = SCALE_FLOOR * np.median(d)
  if jacobi:
    return np.diag(np.sqrt(d + lam))
  return np.linalg.cholesky(P + lam * np.eye(len(d)))


# ---------------------------------------------------------- minimizers

def run_lbfgs(calc, bounded):
  """L-BFGS-B as the harness, or plain L-BFGS for the scaled variables.
  The plain core raises on a failed line search where L-BFGS-B stops
  quietly; the failures are made non-fatal so both end the step the
  same way (the minimizer puts the best x back and re-syncs the
  calculator)."""
  if bounded:
    minimizers.lbfgs(calculator=calc, max_iterations=LBFGS_ITERATIONS,
                     mode="lbfgsb")
    return
  import scitbx.lbfgs
  ehp = scitbx.lbfgs.exception_handling_parameters(
    ignore_line_search_failed_rounding_errors=True,
    ignore_line_search_failed_step_at_lower_bound=True,
    ignore_line_search_failed_step_at_upper_bound=True,
    ignore_line_search_failed_maxfev=True,
    ignore_line_search_failed_xtol=True,
    ignore_search_direction_not_descent=True)
  minimizers.lbfgs(calculator=calc, max_iterations=LBFGS_ITERATIONS,
                   mode="lbfgs", exception_handling_params=ehp)


def damped_newton(calc, mats_builder, wx, n_iter, log, state, proj):
  """Gauss-Newton steps on the xyz target with Marquardt damping
  (M + mu diag M) d = -g, mu adapted by the gain ratio, dense solve;
  gradient and step projected off the origin shifts. Returns the number
  of accepted steps and rejected trials."""
  mu = state.get("mu", 0.1)
  x = np.array(calc.x); f = calc.t; g = proj(np.array(calc.g))
  n_acc = n_rej = 0
  for k in range(n_iter):
    mats = mats_builder.build(need_full=True, need_u=False)
    M, _ = xyz_matrices(mats, wx)
    D = np.diag(M).copy()
    D = np.maximum(D, 1e-12 * D.max())
    accepted = False
    while mu < 1e8:
      d = proj(scipy.linalg.solve(M + mu * np.diag(D), -g, assume_a="pos"))
      pred = -(g @ d + 0.5 * d @ (M @ d))
      calc.update(flex.double(x + d))
      f_new = calc.t
      if f_new < f:
        rho = (f - f_new) / pred if pred > 0 else 1.0
        x = x + d; f = f_new; g = proj(np.array(calc.g))
        if rho > 0.75: mu = max(mu / 3.0, 1e-12)
        elif rho < 0.25: mu *= 2.0
        n_acc += 1; accepted = True
        break
      mu *= 4.0; n_rej += 1
    if not accepted:
      calc.update(flex.double(x))
      log("    newton: no decrease found at mu %.1e, stopping after %d steps" % (mu, n_acc))
      break
  state["mu"] = mu
  return n_acc, n_rej


def cg_gamma(A, v, gamma, toler=1e-4, ncycle=2000, max_gamma_cyc=500):
  """servalcat src/refine/cgsolve.hpp CgSolve::solve, identity
  preconditioner, on the already Jacobi-scaled A: conjugate gradients on
  (A + gamma 1) dv = v with gamma raised when the iteration misbehaves
  and lowered when it converges; returns dv, gamma, (CG iterations,
  gamma cycles)."""
  n = len(v)
  dv = np.zeros(n); dv_save = np.zeros(n)
  gamma_save = 0.0; gamma_flag = False; conver_flag = False
  vnorm2 = v @ v
  test_lim = max(toler * toler * vnorm2, np.finfo(float).tiny)
  step = 0.05
  n_it = 0; gamma_cyc = 0
  while gamma_cyc < max_gamma_cyc:
    r = v - (A @ dv + gamma * dv)
    rnorm2 = r @ r
    if rnorm2 < test_lim: break
    p = r.copy(); rho0 = r @ p
    exit_flag = False
    for itr in range(ncycle):
      tmp = A @ p + gamma * p
      alpha = rho0 / (p @ tmp)
      dv += alpha * p; r -= alpha * tmp
      rnorm2 = r @ r; n_it += 1
      if rnorm2 < test_lim:
        if not gamma_flag:
          exit_flag = True; break
        elif conver_flag:
          step *= 1.01; exit_flag = True; break
        else:
          conver_flag = True; gamma_save = gamma; dv_save = dv.copy()
          gamma = max(0.0, gamma - step / 5.0); step = max(step / 1.1, 1e-4)
          exit_flag = True; break
      z = r
      rho1 = rho0; rho0 = r @ z
      if rho0 > 4 * rho1:
        step *= 1.05; break
      beta = rho0 / rho1
      p = z + beta * p
    if exit_flag: break
    gamma_flag = True
    if not conver_flag: dv[:] = 0.0
    else: dv = dv_save.copy(); gamma = gamma_save
    gamma_cyc += 1; gamma += step
  return dv, gamma, (n_it, gamma_cyc)


def clip_shifts(dx, n):
  out = dx.copy()
  out[:3 * n] = np.clip(out[:3 * n], -SERVAL_CLIP_X, SERVAL_CLIP_X)
  out[3 * n:] = np.clip(out[3 * n:], -SERVAL_CLIP_U, SERVAL_CLIP_U)
  return out


def servalcat_cycles(calc, mats_builder, wx, w_adp, full, n_cycles, log, state,
                     proj):
  """servalcat refine/refine.py run_cycle on the joint target: one linear
  system per cycle, Jacobi scaling, cg_gamma, clipped shift tried at
  scale 1, 1/2, 1/4 until the target decreases (kept at 1/4 otherwise,
  as servalcat does); gradient and shift projected off the origin
  shifts."""
  gamma = state.get("gamma", 0.0)
  n = calc.n
  n_fail = 0; cg_its = []
  for cyc in range(n_cycles):
    x0 = np.array(calc.x); f0 = calc.t; g = proj(np.array(calc.g))
    mats = mats_builder.build(need_full=full, need_u=True)
    A = joint_matrix(mats, wx, w_adp, full)
    diag = np.diag(A).copy()
    diag[diag <= 0] = 1.0
    s = 1.0 / np.sqrt(diag)
    As = s[:, None] * A * s[None, :]
    As[np.arange(4 * n), np.arange(4 * n)] = np.where(np.diag(A) <= 0, 1.0, np.diag(As))
    vs = s * g
    dv, gamma, its = cg_gamma(As, vs, gamma)
    cg_its.append(its)
    dx = proj(s * dv)
    f1 = None
    for i in range(3):
      shift = clip_shifts(dx * 0.5 ** i, n)
      calc.update(flex.double(x0 - shift))
      f1 = calc.t
      if f1 < f0: break
    else:
      n_fail += 1
  state["gamma"] = gamma
  return n_fail, cg_its


# ----------------------------------------------------------------- runs

def baseline_macro_cycle(model, fmodel, tr):
  wx, wxu = phenix_weights(model, fmodel)
  tr.step = "xyz"
  run_lbfgs(target(model, fmodel, "xyz", wx, None, tr), bounded=True)
  sync_model(model, fmodel)
  tr.step = "adp"
  run_lbfgs(target(model, fmodel, "adp", wxu, 1.0, tr), bounded=True)
  sync_model(model, fmodel)
  fmodel.update_all_scales(remove_outliers=False, log=null_out())
  return wx, wxu


def reference(name, pdb, mtz, log):
  """The deposited model refined by the baseline for REF_MACRO_CYCLES
  macro-cycles, cached in restrained_trials_ref.json: sites_cart, B,
  r_work, r_free and the distance moved from the deposited model."""
  path = "restrained_trials_ref.json"
  cache = {}
  if os.path.exists(path):
    with open(path) as f: cache = json.load(f)
  if name in cache and cache[name]["macro_cycles"] == REF_MACRO_CYCLES:
    return cache[name]
  model, fmodel = setup(name, pdb, mtz)
  xrs = fmodel.xray_structure
  dep_sites = np.array(xrs.sites_cart())
  dep_b = np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
  tr = trace(fmodel, dep_sites, dep_b, S.atom_classes(model))
  log("  %s reference: deposited r_work %.4f r_free %.4f" % (
    name, fmodel.r_work(), fmodel.r_free()))
  for mc in range(REF_MACRO_CYCLES):
    tr.mc = mc + 1
    baseline_macro_cycle(model, fmodel, tr)
    row = tr.record_macro_cycle(model, None, None, None)
    log("    mc %d: n_eval %4d r_work %.4f r_free %.4f moved %.3f A (centred %.3f), B %.2f A^2, bond rmsd %.4f" % (
      mc + 1, row["n_eval"], row["r_work"], row["r_free"], row["rmsd"],
      row["rmsd_c"], row["err_b"], row["bond_rmsd"]))
  xrs = fmodel.xray_structure
  cache[name] = dict(
    macro_cycles=REF_MACRO_CYCLES, r_work=fmodel.r_work(), r_free=fmodel.r_free(),
    sites=np.array(xrs.sites_cart()).tolist(),
    b=(np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ).tolist(),
    moved=row["rmsd"], moved_c=row["rmsd_c"], b_moved=row["err_b"],
    last_mc_change=abs(tr.mc_rows[-1]["rmsd_c"] - tr.mc_rows[-2]["rmsd_c"]))
  with open(path, "w") as f: json.dump(cache, f)
  return cache[name]


def run(name, pdb, mtz, variant, seed, log, ref, smoke=False):
  model, fmodel = setup(name, pdb, mtz)
  xrs0 = fmodel.xray_structure
  dep_sites = np.array(xrs0.sites_cart())
  dep_b = np.array(xrs0.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
  truth_sites = np.array(ref["sites"])
  truth_b = np.array(ref["b"])
  classes = S.atom_classes(model)
  shake_in_place(model, fmodel, seed)
  tr = trace(fmodel, truth_sites, truth_b, classes)
  start = tr.record()
  tr.step = "run"
  log("  %s %s start %d: r_work %.4f r_free %.4f rmsd %.3f (centred %.3f) err_B %.2f" % (
    name, variant, seed, start["r_work"], start["r_free"], start["rmsd"],
    start["rmsd_c"], start["err_b"]))
  d_min = fmodel.f_obs().d_min()
  n_work = (~fmodel.r_free_flags().data()).count(True)
  state = {}
  proj_xyz = shift_projector(fmodel.xray_structure, joint=False)
  proj_joint = shift_projector(fmodel.xray_structure, joint=True)
  serval_w = servalcat_weight(d_min) if variant == "serval_serval_w" else None
  rmsz_hist = []
  macro_cycles = 1 if smoke else MACRO_CYCLES
  for mc in range(macro_cycles):
    tr.mc = mc + 1
    wx, wxu = phenix_weights(model, fmodel)
    w_adp = wx / wxu
    if variant.startswith("serval"):
      tr.step = "joint"
      if serval_w is not None:
        # N_r from the geometry energies at the current structure
        e = model.get_restraints_manager().energies_sites(
          sites_cart=fmodel.xray_structure.sites_cart(), compute_gradients=False)
        wx = 2.0 * serval_w * n_work / e.number_of_restraints
        w_adp = wx / wxu
      calc = target(model, fmodel, "joint", wx, w_adp, tr)
      mb = matrices(calc, log)
      full = (variant == "serval_full")
      n_cycles = 2 if smoke else NEWTON_ITERATIONS
      if serval_w is None:
        n_fail, its = servalcat_cycles(calc, mb, wx, w_adp, full, n_cycles, log,
                                       state, proj_joint)
      else:
        # weight adjusted per cycle by the bond rms Z rule (run_cycles)
        n_fail = 0; its = []
        for cyc in range(n_cycles):
          if calc.wx != wx:
            calc.wx = wx; calc.w_adp = wx / wxu
            calc.update(calc.x)
          nf, it = servalcat_cycles(calc, mb, wx, wx / wxu, full, 1, log, state,
                                    proj_joint)
          n_fail += nf; its += it
          sync_model(model, fmodel)
          rmsz_hist.append(bond_rmsz(model)[1])
          if len(rmsz_hist) > 2:
            rmsz, rmsz0 = rmsz_hist[-1], rmsz_hist[-2]
            if rmsz > 1.0 and rmsz > rmsz0: serval_w /= 1.1
            elif rmsz < 0.5 and rmsz0 < 0.5 and rmsz < rmsz0: serval_w *= 1.3
            elif rmsz > 1.5 * rmsz0: serval_w /= 1.1
            wx = 2.0 * serval_w * n_work / e.number_of_restraints
      log("    mc %d: wx %.3e w_adp %.3e; %d cycles, %d without decrease, gamma %.3f, CG iterations %s" % (
        mc + 1, wx, w_adp, n_cycles, n_fail, state["gamma"],
        " ".join("%d" % i[0] for i in its)))
    else:
      tr.step = "xyz"
      calc = target(model, fmodel, "xyz", wx, None, tr)
      if variant == "lbfgsb":
        run_lbfgs(calc, bounded=True)
      elif variant in ("lbfgs_jacobi", "lbfgs_sparse"):
        mb = matrices(calc, log)
        mats = mb.build(need_full=False, need_u=False)
        _, P = xyz_matrices(mats, wx)
        L = scaling_factor(P, jacobi=(variant == "lbfgs_jacobi"))
        run_lbfgs(scaled_general(calc, L), bounded=False)
      elif variant == "newton_full":
        mb = matrices(calc, log)
        n_acc, n_rej = damped_newton(calc, mb, wx, 2 if smoke else NEWTON_ITERATIONS,
                                     log, state, proj_xyz)
        log("    mc %d: newton %d accepted, %d rejected trials, mu %.2e" % (
          mc + 1, n_acc, n_rej, state["mu"]))
      sync_model(model, fmodel)
      tr.step = "adp"
      calc = target(model, fmodel, "adp", wxu, 1.0, tr)
      run_lbfgs(calc, bounded=True)
    sync_model(model, fmodel)
    fmodel.update_all_scales(remove_outliers=False, log=null_out())
    row = tr.record_macro_cycle(model, wx, wxu, w_adp)
    log("    mc %d: n_eval %4d t %6.1f s (matrix %5.1f s, %d) r_work %.4f r_free %.4f rmsd %.3f/%.3f err_B %.2f bond rmsd %.4f" % (
      mc + 1, row["n_eval"], row["t"], row["matrix_time"], row["n_matrix"],
      row["r_work"], row["r_free"], row["rmsd"], row["rmsd_c"], row["err_b"],
      row["bond_rmsd"]))
    if getattr(tr, "part_times", None):
      pt = np.array(tr.part_times)
      log("    matrix time split (geometry, data Jacobian, products+ADP), s per build: %s" % (
        " ".join("%.1f" % v for v in pt.sum(axis=0) / len(pt))))
      tr.part_times = []
  xrs = fmodel.xray_structure
  final_sites = np.array(xrs.sites_cart())
  final_b = np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
  d = final_sites - dep_sites; dc = d - d.mean(axis=0)
  return dict(name=name, variant=variant, seed=seed, start=start,
              rows=tr.rows, mc_rows=tr.mc_rows, d_min=d_min, n_work=n_work,
              rmsd_dep=rms(np.linalg.norm(d, axis=1)),
              rmsd_dep_c=rms(np.linalg.norm(dc, axis=1)),
              err_b_dep=rms(final_b - dep_b - (final_b - dep_b).mean()),
              final_sites=final_sites.tolist(), final_b=final_b.tolist())


def summary(results, log):
  log("=" * 78)
  log("final values after %d macro-cycles, mean over starts" % MACRO_CYCLES)
  log("%-6s %-16s %6s %6s %6s %6s %6s %6s %6s %5s %7s" % (
    "", "variant", "r_work", "r_free", "rmsd", "rmsd_c", "err_B", "bond",
    "n_eval", "n_mat", "time s"))
  names = []
  for r in results:
    if r["name"] not in names: names.append(r["name"])
  for name in names:
    for v in VARIANTS:
      sel = [r for r in results if r["name"] == name and r["variant"] == v
             and "mc_rows" in r]
      n_failed = len([r for r in results if r["name"] == name
                      and r["variant"] == v and "failed" in r])
      if n_failed:
        log("%-6s %-16s %d run(s) failed" % (name, v, n_failed))
      if not sel: continue
      last = [r["mc_rows"][-1] for r in sel]
      m = lambda k: np.mean([l[k] for l in last])
      log("%-6s %-16s %6.4f %6.4f %6.3f %6.3f %6.2f %6.4f %6.0f %5.0f %7.1f" % (
        name, v, m("r_work"), m("r_free"), m("rmsd"), m("rmsd_c"), m("err_b"),
        m("bond_rmsd"), m("n_eval"), m("n_matrix"), m("t")))
    s0 = [r["start"] for r in results if r["name"] == name and "start" in r]
    log("%-6s %-16s %6.4f %6.4f %6.3f %6.3f %6.2f" % (
      name, "(start)", np.mean([s["r_work"] for s in s0]),
      np.mean([s["r_free"] for s in s0]), np.mean([s["rmsd"] for s in s0]),
      np.mean([s["rmsd_c"] for s in s0]), np.mean([s["err_b"] for s in s0])))


def main(argv):
  global SHAKE_SITES, SHAKE_B, NEWTON_ITERATIONS, MACRO_CYCLES
  smoke = "--smoke" in argv
  structures = [c for c in S.CASES]
  variants = list(VARIANTS)
  n_starts = 1 if smoke else N_STARTS
  tag = "_smoke" if smoke else ""
  for a in argv:
    if a.startswith("--structures="):
      want = a.split("=", 1)[1].split(",")
      structures = [c for c in S.CASES if c[0] in want]
    if a.startswith("--variants="):
      variants = a.split("=", 1)[1].split(",")
    if a.startswith("--starts="):
      n_starts = int(a.split("=", 1)[1])
    if a.startswith("--shake-sites="):
      SHAKE_SITES = float(a.split("=", 1)[1])
    if a.startswith("--shake-b="):
      SHAKE_B = float(a.split("=", 1)[1])
    if a.startswith("--cycles="):
      NEWTON_ITERATIONS = int(a.split("=", 1)[1])
    if a.startswith("--macro-cycles="):
      MACRO_CYCLES = int(a.split("=", 1)[1])
    if a.startswith("--tag="):
      tag = "_" + a.split("=", 1)[1]
  log = Tee("restrained_trials%s.out" % tag)
  log("restrained refinement trials: structures %s, variants %s, %d start(s), %d macro-cycle(s), %d L-BFGS iterations, %d Newton iterations" % (
    ",".join(c[0] for c in structures), ",".join(variants), n_starts,
    1 if smoke else MACRO_CYCLES, LBFGS_ITERATIONS, NEWTON_ITERATIONS))
  results = []
  for name, pdb, mtz in structures:
    log("#" * 78)
    ref = reference(name, pdb, mtz, log)
    log("  %s reference (%d baseline macro-cycles from the deposited model): r_work %.4f r_free %.4f, moved %.3f A (centred %.3f), B %.2f A^2" % (
      name, ref["macro_cycles"], ref["r_work"], ref["r_free"], ref["moved"],
      ref["moved_c"], ref["b_moved"]))
    for seed in range(n_starts):
      for v in variants:
        t0 = time.time()
        try:
          results.append(run(name, pdb, mtz, v, seed, log, ref, smoke=smoke))
          log("  done in %.1f s" % (time.time() - t0))
        except RuntimeError as e:
          # a step that broke the model (e.g. an atom carried away: the
          # restraints manager refuses bonds beyond 50 A); recorded, the
          # batch goes on
          log("  FAILED after %.1f s: %s" % (time.time() - t0, str(e).splitlines()[0]))
          results.append(dict(name=name, variant=v, seed=seed, failed=str(e)))
        with open("restrained_trials%s.json" % tag, "w") as f:
          json.dump(results, f, default=float)
  summary(results, log)


if __name__ == "__main__":
  main(sys.argv[1:])
