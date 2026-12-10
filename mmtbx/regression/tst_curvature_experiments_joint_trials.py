# The stage-5 assembly of
# mmtbx.refinement.curvature_experiments.stage5.joint_trials on the
# alternate-conformer fixture of tst_curvature_experiments_occ_groups with
# restraints: the target over (sites_cart, u_iso, q) and its gradient
# against their pieces, the flag-aware unpacking of the packed gradient
# against separate single-flag requests (atoms without an occupancy
# variable included), central differences of the scalar target in q and
# u_iso (in x the difference is the omitted coordinate derivative of the
# ADP restraint, review item R2, measured here), the full data
# Gauss-Newton matrix in (x, u, q) against an independent Gram matrix of
# isolated-atom direct-summation structure factors, the sparse forms
# against masks built here with their smallest eigenvalues recorded, the
# rank of the q block for coincident and separated conformers, and the
# constraint block and penalties left intact by the data-coupling
# ablations.
import math
import random
import numpy as np
import iotbx.pdb
import mmtbx.model
import mmtbx.refinement.targets
from cctbx.array_family import flex
from libtbx.utils import null_out, format_cpu_times
from mmtbx.regression.tst_curvature_experiments_atom_blocks import assert_close
from mmtbx.regression.tst_curvature_experiments_occ_groups import (
  PDB, fmodel_from)
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage5 import occ_groups as OG
from mmtbx.refinement.curvature_experiments.stage5 import joint_trials as JT

EIGHT_PI_SQ = 8 * math.pi ** 2
WX, W_ADP = 3.0, 0.7          # arbitrary, distinct from 1 and from each other
MEMBERS = [[11], [12], [2], [3], [5, 6], [7, 8], [9, 10]]
GROUP_VARS = [[2, 3], [4, 5, 6]]
Q_ATOMS = [2, 3, 5, 6, 7, 8, 9, 10, 11, 12]
LAM = np.array([0.3, -0.2])
MU = np.array([5.0, 8.0])

def fixture(target_name="ml"):
  """Model with restraints from the fixture PDB and simulated amplitudes
  from it; the structure is then shaken (sites 0.2 A mean, B +-10 A^2,
  seeded) so that no gradient vanishes. Returns (model, fmodel); the
  fmodel's xray_structure is the model's."""
  flex.set_random_seed(0); random.seed(0)
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=PDB), log=null_out())
  model.process(make_restraints=True)
  xrs = model.get_xray_structure()
  fmodel = fmodel_from(xrs, target_name=target_name)
  assert fmodel.xray_structure is xrs
  xrs.shake_sites_in_place(mean_distance=0.2)
  b = np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
  b += (np.array(flex.random_double(len(b))) * 2 - 1) * 10.0
  xrs.set_u_iso(values=flex.double(list(b / EIGHT_PI_SQ)))
  fmodel.update_xray_structure(update_f_calc=True)
  return model, fmodel

def atom_mask(n, atoms):
  m = np.zeros(n)
  m[atoms] = 1
  return m

# ------------------------------------------------------------- variables

def exercise_variables(model):
  var = JT.occupancy_variables(model)
  assert var.members == MEMBERS, var.members
  assert var.group_vars == GROUP_VARS, var.group_vars
  assert var.n_vars == 7 and var.n_atoms == 13
  assert var.q_atoms == Q_ATOMS, var.q_atoms
  assert var.variable_of == {11: 0, 12: 1, 2: 2, 3: 3, 5: 4, 6: 4, 7: 5,
                             8: 5, 9: 6, 10: 6}
  assert var.P.shape == (13, 7) and var.P.sum() == 10
  assert var.Pq.shape == (10, 7) and var.Pq.sum() == 10
  assert_close(var.P[Q_ATOMS], var.Pq, eps=1.e-12)
  # P1 cell, no symmetry element: the box is [q_min, 1] everywhere
  assert_close(var.lower, np.full(7, OG.Q_MIN), eps=1.e-12)
  assert_close(var.upper, np.ones(7), eps=1.e-12)
  return var

# ------------------------------------------------------ gradient unpacking

def single_flag_gradients(fmodel, functor):
  """Site, u_iso and occupancy gradients of every atom from three
  separate requests, each with one kind of gradient flag set on every
  atom (the per-type accessors follow the flags too, so an atom without
  the occupancy flag would get zero from them)."""
  sc = fmodel.xray_structure.scatterers()
  n = sc.size()
  everyone = flex.size_t(range(n))
  out = []
  for setter in (sc.flags_set_grad_site, sc.flags_set_grad_u_iso,
                 sc.flags_set_grad_occupancy):
    sc.flags_set_grads(state=False)
    setter(iselection=everyone)
    out.append(np.array(functor(compute_gradients=True)
                        .gradients_wrt_atomic_parameters().packed()))
  return out[0].reshape(n, 3), out[1], out[2]

def exercise_unpacking(fmodel, var):
  xrs = fmodel.xray_structure
  n = xrs.scatterers().size()
  functor = mmtbx.refinement.targets.target_functor(manager=fmodel)
  JT.set_gradient_flags(xrs, var.q_atoms)
  packed = np.array(functor(compute_gradients=True)
                    .gradients_wrt_atomic_parameters().packed())
  assert packed.size == 4 * n + len(var.q_atoms), packed.size
  gs, gu, gq = JT.unpack_gradient(xrs.scatterers(), packed)
  gs_ref, gu_ref, gq_ref = single_flag_gradients(fmodel, functor)
  qmask = atom_mask(n, var.q_atoms)
  assert_close(gs, gs_ref, eps=1.e-10)
  assert_close(gu, gu_ref, eps=1.e-10)
  assert_close(gq, gq_ref * qmask, eps=1.e-10)
  assert (gq[[0, 1, 4]] == 0).all()          # N, CA, N: no variable
  assert (gq_ref[[0, 1, 4]] != 0).all()      # but a nonzero derivative
  # an uneven pattern: u_iso flags on the first five atoms only
  sc = xrs.scatterers()
  sc.flags_set_grads(state=False)
  sc.flags_set_grad_site(iselection=flex.size_t(range(n)))
  sc.flags_set_grad_u_iso(iselection=flex.size_t(range(5)))
  sc.flags_set_grad_occupancy(iselection=flex.size_t(var.q_atoms))
  packed = np.array(functor(compute_gradients=True)
                    .gradients_wrt_atomic_parameters().packed())
  assert packed.size == 3 * n + 5 + len(var.q_atoms), packed.size
  gs, gu, gq = JT.unpack_gradient(sc, packed)
  assert_close(gs, gs_ref, eps=1.e-10)
  assert_close(gu, gu_ref * atom_mask(n, range(5)), eps=1.e-10)
  assert_close(gq, gq_ref * qmask, eps=1.e-10)

# ---------------------------------------------------------------- target

def exercise_target(model, fmodel, var):
  """The assembled target and gradient against their pieces computed
  here at the same state; the fixture's groups sum to one, so the
  constraint gradient at c = 0 is -lambda per group variable and must
  survive the wrapper."""
  n = model.size()
  q_atoms_before = np.array(
    fmodel.xray_structure.scatterers().extract_occupancies())
  al = OG.augmented_lagrangian(var.group_vars, var.n_vars, lam=LAM, mu=MU)
  calc = JT.target(model, fmodel, WX, W_ADP, var, al)
  x0 = np.array(calc.x)
  assert x0.size == 4 * n + var.n_vars
  q = x0[4 * n:]
  assert_close(q, OG.reduce_values(q_atoms_before, var.members), eps=1.e-12)
  assert_close(OG.group_sums(q, var.group_vars), np.ones(2), eps=1.e-12)
  assert calc.n_eval == 1
  xrs = fmodel.xray_structure
  functor = mmtbx.refinement.targets.target_functor(
    manager=fmodel, alpha_beta=calc.alpha_beta)
  JT.set_gradient_flags(xrs, var.q_atoms)
  t_data = functor(compute_gradients=False).target_work()
  rm = model.get_restraints_manager()
  e = rm.energies_sites(sites_cart=xrs.sites_cart(), compute_gradients=True)
  # the ADP restraint gradient follows the u_iso gradient flags: with the
  # target's flags in force here, before the single-flag requests
  ea = rm.energies_adp_iso(
    xray_structure=xrs, parameters=calc.adp_params, use_u_local_only=False,
    use_hd=False, compute_gradients=True)
  assert ea.target > 0 and e.target > 0
  gs, gu, gq = single_flag_gradients(fmodel, functor)
  assert_close(calc.t_data, t_data, eps=1.e-12)
  assert_close(calc.t_geom, e.target, eps=1.e-12)
  assert_close(calc.t_adp, ea.target, eps=1.e-12)
  assert_close(calc.t_al, al.value(q), eps=1.e-12)
  assert_close(calc.target(),
               WX * t_data + e.target + W_ADP * ea.target + al.value(q),
               eps=1.e-12)
  assert_close(calc.t_phys, calc.target() - al.value(q), eps=1.e-12)
  g = np.array(calc.gradients())
  assert_close(g[:3 * n], WX * gs.ravel() + np.array(e.gradients.as_double()),
               eps=1.e-10)
  assert_close(g[3 * n:4 * n], WX * gu + W_ADP * np.array(ea.gradients),
               eps=1.e-10)
  gq_vars = var.P.T @ (gq * atom_mask(n, var.q_atoms))
  assert_close(g[4 * n:], WX * gq_vars + al.gradient(q), eps=1.e-10)
  g_al = g[4 * n:] - WX * gq_vars
  assert_close(g_al[:2], np.zeros(2), eps=1.e-10, scale=[1])
  assert_close(g_al[2:4], np.full(2, -LAM[0]), eps=1.e-10, scale=[1])
  assert_close(g_al[4:7], np.full(3, -LAM[1]), eps=1.e-10, scale=[1])
  # bounds: the step-1 box on q, stage 4's on sites and u
  lo = np.array(calc.lower_bound); up = np.array(calc.upper_bound)
  assert_close(lo[4 * n:], var.lower, eps=1.e-12)
  assert_close(up[4 * n:], var.upper, eps=1.e-12)
  assert_close(up[:3 * n] - lo[:3 * n], np.full(3 * n, 2 * JT.MAX_XYZ_SHIFT),
               eps=1.e-12)
  assert_close(lo[3 * n:4 * n], np.full(n, JT.B_MIN / EIGHT_PI_SQ), eps=1.e-12)
  assert_close(up[3 * n:4 * n], np.full(n, JT.B_MAX / EIGHT_PI_SQ), eps=1.e-12)
  assert list(calc.bound_flags) == [2] * x0.size
  return calc

def exercise_finite_differences(model, fmodel, var, eps):
  """Central differences of the assembled scalar target: in every q
  variable and in three u_iso the assembled gradient is the derivative
  (to eps; the ml target's own value/gradient inconsistency sets the
  tolerance, see tst_curvature_experiments_occ_groups.check_reduction);
  in three coordinates the difference between the two is the omitted
  coordinate derivative of the ADP restraint (review item R2), checked
  against central differences of that restraint alone."""
  n = model.size()
  al = OG.augmented_lagrangian(var.group_vars, var.n_vars, lam=LAM, mu=MU)
  calc = JT.target(model, fmodel, WX, W_ADP, var, al)
  x0 = np.array(calc.x); g0 = np.array(calc.gradients())
  def f(x):
    calc.update(flex.double(x))
    return calc.target()
  def fd(k, h):
    e = np.zeros_like(x0); e[k] = h
    return (f(x0 + e) - f(x0 - e)) / (2 * h)
  idx = list(range(4 * n, 4 * n + var.n_vars))
  assert_close(g0[idx], [fd(k, 1.e-4) for k in idx], eps=eps)
  idx = [3 * n + i for i in (0, 6, 12)]
  assert_close(g0[idx], [fd(k, 1.e-5) for k in idx], eps=eps)
  rm = model.get_restraints_manager()
  xrs = fmodel.xray_structure
  def adp_energy(x):
    calc.update(flex.double(x))
    return rm.energies_adp_iso(
      xray_structure=xrs, parameters=calc.adp_params, use_u_local_only=False,
      use_hd=False, compute_gradients=False).target
  idx = [0, 3 * 3 + 1, 3 * 6]            # atoms N 1, CB B 1, CB A 2
  h = 1.e-4
  fd_x = np.array([fd(k, h) for k in idx])
  omitted = []
  for k in idx:
    e = np.zeros_like(x0); e[k] = h
    omitted.append(W_ADP * (adp_energy(x0 + e) - adp_energy(x0 - e)) / (2 * h))
  omitted = np.array(omitted)
  # the discrepancy is the omitted term to 1 percent of that term (the
  # finite-difference noise is about 1e-6 absolute on this fixture, the
  # omitted entries about 1e-3)
  assert_close(fd_x - g0[idx], omitted, eps=1.e-2)
  print("%s: omitted w_adp dA/dx is %.2e of the largest site gradient entry"
        % (fmodel.target_name,
           np.abs(omitted).max() / np.abs(g0[:3 * n]).max()))
  calc.update(flex.double(x0))
  assert_close(np.array(calc.gradients()), g0, eps=1.e-12)

# -------------------------------------------------------------- matrices

def independent_jacobian(fmodel, q_atoms, h=1.e-4):
  """Isolated-atom structure factors by direct summation: for every atom
  i, F_i (times k_model) from a structure holding that atom alone;
  columns Re(dF_i/dx_cart e^{-i phi}) by central differences of F_i in
  the Cartesian coordinates, 8 pi^2 Re(-s^2/4 F_i e^{-i phi}) for u_iso
  and Re(F_i/q_i e^{-i phi}) for the occupancy of the atoms in q_atoms."""
  xrs = fmodel.xray_structure
  f_model = fmodel.f_model()
  fc = np.array(f_model.data())
  phase = np.exp(-1j * np.angle(fc))
  s2 = np.array(f_model.d_star_sq().data())
  k_model = np.array(fmodel.k_total()) / fmodel.scale_k1()
  def sf(xs):
    return np.array(fmodel.f_obs().structure_factors_from_scatterers(
      xray_structure=xs, algorithm="direct").f_calc().data()) * k_model
  n = xrs.scatterers().size(); m = fc.size
  Jx = np.zeros((m, 3 * n)); Ju = np.zeros((m, n))
  Jq = np.zeros((m, len(q_atoms)))
  total = np.zeros(m, dtype=complex)
  for i in range(n):
    one = xrs.select(flex.size_t([i]))
    f_i = sf(one)
    total += f_i
    Ju[:, i] = EIGHT_PI_SQ * (-s2 / 4 * f_i * phase).real
    if i in q_atoms:
      q_i = one.scatterers()[0].occupancy
      Jq[:, q_atoms.index(i)] = (f_i / q_i * phase).real
    site = np.array(one.sites_cart()[0])
    for a in range(3):
      shifted = []
      for sign in (1, -1):
        s = site.copy(); s[a] += sign * h
        xs = one.deep_copy_scatterers()
        xs.set_sites_cart(flex.vec3_double([tuple(s)]))
        shifted.append(sf(xs))
      Jx[:, 3 * i + a] = ((shifted[0] - shifted[1]) / (2 * h) * phase).real
  assert_close(total, fc, eps=1.e-8)
  return Jx, Ju, Jq

def exercise_matrices(model, fmodel, var):
  """The full data Gauss-Newton matrix in (x, u, q) and stage 4's
  per-atom x-u blocks against the independent Gram matrix
  J^T diag(w gn) J; the within-atom x-q and u-q entries against the
  independent columns; the full data matrix positive semidefinite."""
  n = model.size(); nv = var.n_vars
  al = OG.augmented_lagrangian(var.group_vars, nv, lam=np.zeros(2), mu=MU)
  calc = JT.target(model, fmodel, WX, W_ADP, var, al)
  mats = JT.matrices(calc, log=null_out()).build(need_full=True)
  ab = AB.atom_block_calculator(fmodel, alpha_beta=calc.alpha_beta)
  wgn = ab.w * ab.gn
  Jx, Ju, Jq = independent_jacobian(fmodel, var.q_atoms)
  J = np.hstack([Jx, Ju, Jq @ var.Pq])
  G = J.T @ (wgn[:, None] * J)
  x = slice(0, 3 * n); u = slice(3 * n, 4 * n); q = slice(4 * n, 4 * n + nv)
  assert_close(mats["Hx"], G[x, x], eps=1.e-6)
  assert_close(mats["Hxu"], G[x, u], eps=1.e-6)
  assert_close(mats["Hu"], G[u, u], eps=1.e-6)
  assert_close(mats["Hxq"], G[x, q], eps=1.e-6)
  assert_close(mats["Huq"], G[u, q], eps=1.e-6)
  assert_close(mats["Hq"], G[q, q], eps=1.e-6)
  for i in range(n):
    assert_close(mats["Hx_blocks"][i], G[3 * i:3 * i + 3, 3 * i:3 * i + 3],
                 eps=1.e-6)
    assert_close(mats["Hxu_blocks"][i], G[3 * i:3 * i + 3, 3 * n + i],
                 eps=1.e-6)
  assert_close(mats["Hu_diag"], np.diag(G[u, u]), eps=1.e-6)
  Hxq_atom = np.zeros((3 * n, nv)); Huq_atom = np.zeros((n, nv))
  for k, i in enumerate(var.q_atoms):
    v = var.variable_of[i]
    Hxq_atom[3 * i:3 * i + 3, v] = Jx[:, 3 * i:3 * i + 3].T @ (wgn * Jq[:, k])
    Huq_atom[i, v] = Ju[:, i] @ (wgn * Jq[:, k])
  assert_close(mats["Hxq_atom"], Hxq_atom, eps=1.e-6)
  assert_close(mats["Huq_atom"], Huq_atom, eps=1.e-6)
  # a shared variable: the within-atom entry differs from the reduced one
  assert np.abs(Hxq_atom[15:18, 4] - G[15:18, 4 * n + 4]).max() > \
    1.e-3 * np.abs(G[x, q]).max()
  w = np.linalg.eigvalsh(G)
  assert w.min() >= -1.e-10 * w.max(), (w.min(), w.max())
  assert mats["N_r"] == calc.n_restraints
  assert mats["N_a"] == calc.n_adp_restraints
  return calc, mats, G

def exercise_forms(calc, mats, var, G):
  """Every coupling level against a mask built here (the `atom` level
  against the independent within-atom entries); the x-u part and the
  constraint block unchanged by the q levels; mu_0 from the full reduced
  block; the smallest eigenvalue of each data form recorded, with the
  full form positive semidefinite."""
  n = calc.n; nv = var.n_vars
  x = slice(0, 3 * n); u = slice(3 * n, 4 * n); q = slice(4 * n, 4 * n + nv)
  qv = np.array(calc.x)[4 * n:]
  al = calc.al
  mu_before = al.mu.copy()
  Hal = al.hessian(qv)
  assert_close(Hal[np.ix_([2, 3], [2, 3])], MU[0] * np.ones((2, 2)), eps=1.e-12)
  assert_close(Hal[np.ix_([4, 5, 6], [4, 5, 6])], MU[1] * np.ones((3, 3)),
               eps=1.e-12)
  assert np.abs(Hal[:2]).max() == 0 and np.abs(Hal[:, :2]).max() == 0
  Mg = np.zeros((nv, nv)); grouped = np.zeros(nv, dtype=bool)
  for grp in var.group_vars:
    Mg[np.ix_(grp, grp)] = 1; grouped[grp] = True
  for v in range(nv):
    if not grouped[v]:
      Mg[v, v] = 1
  Mc = np.zeros((n, nv))
  for v, atoms in enumerate(var.members):
    Mc[atoms, v] = 1
  Mc3 = np.repeat(Mc, 3, axis=0)
  Mxx = np.kron(np.eye(n), np.ones((3, 3)))
  Mxu = np.kron(np.eye(n), np.ones((3, 1)))
  Hq, Hxq, Huq = G[q, q], G[x, q], G[u, q]
  expect_q = dict(full=Hq, group=Hq * Mg, diag=np.diag(np.diag(Hq)))
  expect_xq = dict(full=Hxq, conformer=Hxq * Mc3, atom=mats["Hxq_atom"],
                   none=np.zeros_like(Hxq))
  expect_uq = dict(full=Huq, conformer=Huq * Mc, atom=mats["Huq_atom"],
                   none=np.zeros_like(Huq))
  assert set(expect_q) == set(JT.Q_LEVELS)
  assert set(expect_xq) == set(JT.COUPLING_LEVELS)
  for full in (True, False):
    for qq in expect_q:
      for xq in expect_xq:
        for uq in expect_uq:
          D = JT.data_matrix(mats, var, full=full, qq=qq, xq=xq, uq=uq)
          assert_close(D, D.T, eps=1.e-12)
          if full:
            assert_close(D[:4 * n, :4 * n], G[:4 * n, :4 * n], eps=1.e-6)
          else:
            assert_close(D[x, x], G[x, x] * Mxx, eps=1.e-6)
            assert_close(D[x, u], G[x, u] * Mxu, eps=1.e-6)
            assert_close(D[u, u], np.diag(np.diag(G[u, u])), eps=1.e-6)
          assert_close(D[q, q], expect_q[qq], eps=1.e-6, scale=Hq)
          assert_close(D[x, q], expect_xq[xq], eps=1.e-6, scale=Hxq)
          assert_close(D[u, q], expect_uq[uq], eps=1.e-6, scale=Huq)
          A = JT.joint_matrix(mats, WX, W_ADP, Hal, var, full=full, qq=qq,
                              xq=xq, uq=uq)
          R = np.zeros_like(A)
          R[x, x] = mats["Hg"]; R[u, u] = W_ADP * mats["Ha"]; R[q, q] = Hal
          assert_close(A, R + WX * D, eps=1.e-12)
  assert (al.mu == mu_before).all() and (al.lam == 0).all()
  mu0 = OG.initial_mu(WX * mats["Hq"], var.group_vars)
  assert_close(mu0, [10 * WX * np.trace(Hq[2:4, 2:4]) / 2,
                     10 * WX * np.trace(Hq[4:7, 4:7]) / 3], eps=1.e-12)
  forms = [(True, "full", "full", "full"), (True, "group", "full", "full"),
           (True, "group", "conformer", "conformer"),
           (True, "group", "atom", "atom"), (True, "group", "none", "none"),
           (False, "group", "atom", "atom"), (False, "diag", "none", "none")]
  for full, qq, xq, uq in forms:
    D = JT.data_matrix(mats, var, full=full, qq=qq, xq=xq, uq=uq)
    w = np.linalg.eigvalsh(D)
    print("data GN form x-u %s, q-q %s, x-q %s, u-q %s: smallest eigenvalue "
          "%.3e (largest %.3e)" % ("full" if full else "blocks", qq, xq, uq,
                                   w.min(), w.max()))
    if (full, qq, xq, uq) == (True, "full", "full", "full"):
      assert w.min() >= -1.e-10 * w.max(), (w.min(), w.max())

def exercise_rank(fmodel):
  """The reduced q block of an artificial two-conformer group (atoms N
  and CA of ALA 1 copied): coincident copies give a rank-one block whose
  null direction is the occupancy contrast; copies 0.7 A apart do not."""
  xrs = fmodel.xray_structure
  sel = [0, 1]
  for delta in (0.0, 0.7):
    xs, conformers = OG.multi_conformer_structure(
      xrs, sel, [delta], [(1.0, 0.0, 0.0)], (0.5, 0.5))
    fm = fmodel_from(xs)
    q_atoms = sorted(i for atoms in conformers for i in atoms)
    assert q_atoms == [0, 1, 13, 14]
    P = OG.placement(xs.scatterers().size(), conformers)
    ab = AB.atom_block_calculator(fm)
    Jx, Ju, Jq, err = JT.jacobian(ab, q_atoms)
    assert err < 1.e-6, err
    assert Jx.shape == (len(ab.indices), 45)
    assert Ju.shape == (len(ab.indices), 15)
    Jqv = Jq @ P[q_atoms]
    K = Jqv.T @ ((ab.w * ab.gn)[:, None] * Jqv)
    w, V = np.linalg.eigh(K)
    ratio = w[0] / w[1]
    print("two-conformer q block, separation %.1f A: eigenvalue ratio %.3e"
          % (delta, ratio))
    if delta == 0:
      assert ratio < 1.e-12, ratio
      assert_close(np.abs(V[:, 0]), np.full(2, 1 / math.sqrt(2)), eps=1.e-8)
    else:
      assert ratio > 1.e-3, ratio

def run():
  model, fmodel = fixture()
  var = exercise_variables(model)
  exercise_unpacking(fmodel, var)
  exercise_target(model, fmodel, var)
  exercise_finite_differences(model, fmodel, var, eps=1.e-5)
  calc, mats, G = exercise_matrices(model, fmodel, var)
  exercise_forms(calc, mats, var, G)
  exercise_rank(fmodel)
  model, fmodel = fixture(target_name="ls_wunit_k1")
  exercise_finite_differences(model, fmodel, JT.occupancy_variables(model),
                              eps=1.e-7)
  print(format_cpu_times())
  print("OK")

if __name__ == "__main__":
  run()
