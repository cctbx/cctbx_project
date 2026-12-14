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
# ablations. Step 3 (section 9 of the plan): the principal-block partition
# on the fixture against a mask built here, the snapshot and restoration
# of the target, the block calculators, shift limits and the joint origin
# projector, the inner and outer measures, an inner augmented-Lagrangian
# step that stays sum-infeasible followed by the separate final repair,
# the reference solve (converged, and budget-limited nonconverged) with
# its cache and provenance, the saved starts, and one cell of each
# schedule and solver run on the fixture with a small budget. Step 4: the
# pooled budget (too small for the initialisation, exhausted between
# macro-cycles, the final repair's allowance), the run to the outer
# criterion with its trial repair and censoring, the penalty scale and the
# L-BFGS-B stopping tolerance in the run's protocol, the pre-repair
# occupancies and target, and the coverage count summed over the
# macro-cycles in the aggregate; the final repair's evaluation as the one
# beyond the pool in every branch of the reference's rule (a failed trial
# repair kept as the final repair when the run stops there), and the
# initialisation of a run in a fresh model and fmodel independent of what
# ran before in other instances, with the setup policy in the protocol;
# and main's records (the driver run on the fixture with its setup,
# reference, starts and one failing cell stubbed): a fresh setup per
# attempt, the protocol in a caught failure's record as in a completed
# run's.
import json
import math
import os
import random
import numpy as np
import iotbx.pdb
import mmtbx.model
import mmtbx.refinement.adp_refinement
import mmtbx.refinement.targets
from cctbx.array_family import flex
from libtbx.utils import null_out, format_cpu_times
from mmtbx.regression.tst_curvature_experiments_atom_blocks import assert_close
from mmtbx.regression.tst_curvature_experiments_occ_groups import (
  PDB, fmodel_from)
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage5 import occ_groups as OG
from mmtbx.refinement.curvature_experiments.stage5 import joint_trials as JT
from mmtbx.refinement.curvature_experiments.stage5 import joint_solvers as JS

EIGHT_PI_SQ = 8 * math.pi ** 2
WX, W_ADP = 3.0, 0.7          # arbitrary, distinct from 1 and from each other
MEMBERS = [[11], [12], [2], [3], [5, 6], [7, 8], [9, 10]]
GROUP_VARS = [[2, 3], [4, 5, 6]]
Q_ATOMS = [2, 3, 5, 6, 7, 8, 9, 10, 11, 12]
LAM = np.array([0.3, -0.2])
MU = np.array([5.0, 8.0])

def regularise_geometry(model, xrs):
  """Ideal geometry (cctbx's geometry minimiser) before the data are
  simulated, so that the restraints and the data agree and the target's
  minimum is well posed; the fixture PDB as written is strained (its
  geometry term is 290 against a weighted data term of 1.5 at the start,
  and the target's minimum lies behind nonbonded walls that a Gauss-Newton
  matrix does not see until a step crosses them)."""
  import cctbx.geometry_restraints.lbfgs
  sites = xrs.sites_cart().deep_copy()
  cctbx.geometry_restraints.lbfgs.lbfgs(
    sites_cart=sites,
    geometry_restraints_manager=model.get_restraints_manager().geometry)
  xrs.set_sites_cart(sites)
  model.set_sites_cart(sites_cart=sites)

def fixture(target_name="ml", shake=True, regularise=False):
  """Model with restraints from the fixture PDB and simulated amplitudes
  from it; the structure is then shaken (sites 0.2 A mean, B +-10 A^2,
  seeded) so that no gradient vanishes, unless shake is False (the
  "deposited" state of the reference solve). With regularise the
  geometry is idealised before the data are simulated (the step-3
  convergence cases). Returns (model, fmodel); the fmodel's
  xray_structure is the model's."""
  flex.set_random_seed(0); random.seed(0)
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=PDB), log=null_out())
  model.process(make_restraints=True)
  xrs = model.get_xray_structure()
  if regularise:
    regularise_geometry(model, xrs)
  fmodel = fmodel_from(xrs, target_name=target_name)
  assert fmodel.xray_structure is xrs
  if not shake:
    fmodel.update_all_scales(remove_outliers=False, log=null_out())
    return model, fmodel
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

def exercise_frozen_pairs(model, fmodel, var):
  """The restraint pair lists are the production lists at construction
  and are held for the life of a target, whatever the trials in between;
  the normalisation is the production one."""
  rm = model.get_restraints_manager(); grm = rm.geometry
  xrs = fmodel.xray_structure
  default = mmtbx.refinement.adp_refinement.\
    adp_restraints_master_params.extract().iso
  al = OG.augmented_lagrangian(var.group_vars, var.n_vars, mu=np.ones(2))
  # the production geometry term at these coordinates: cctbx's default
  # buffer, the list rebuilt here
  grm.nonbonded_buffer = JT.NONBONDED_BUFFER
  grm.effective_nonbonded_buffer = -1.0
  grm.pair_proxies(sites_cart=xrs.sites_cart())
  e0 = rm.energies_sites(sites_cart=xrs.sites_cart(), compute_gradients=True)
  count0, target0 = e0.number_of_restraints, e0.target
  # a manager left with a larger buffer must not change the objective
  grm.nonbonded_buffer = 3.0
  calc = JT.target(model, fmodel, WX, W_ADP, var, al)
  assert grm.nonbonded_buffer == JT.NONBONDED_BUFFER
  assert calc.n_restraints == count0, (calc.n_restraints, count0)
  assert_close(calc.t_geom, target0, eps=1.e-12)
  assert grm.effective_nonbonded_buffer >= JT.NO_REBUILD
  assert calc.adp_params.sphere_radius == JT.FROZEN_SPHERE
  def adp(params):
    return rm.energies_adp_iso(xray_structure=xrs, parameters=params,
                               use_u_local_only=False, use_hd=False,
                               compute_gradients=True)
  e_frozen, e_live = adp(calc.adp_params), adp(default)
  assert e_frozen.number_of_restraints == e_live.number_of_restraints
  assert_close(e_frozen.target, e_live.target, eps=1.e-12)
  assert_close(np.array(e_frozen.gradients), np.array(e_live.gradients),
               eps=1.e-12)
  # the reviewer's history probe: the same y evaluated before and after a
  # rejected excursion beyond the buffer gives the same target, gradient
  # and matrices; no rebuild happens, the excursion is counted
  n_rebuilds = grm.n_updates_pair_proxies
  mb = JT.matrices(calc, log=null_out())
  snap = calc.snapshot()
  x0 = np.array(calc.x)
  y = x0.copy(); y[0] += 0.2
  calc.update(flex.double(y))
  t_y = calc.target(); g_y = np.array(calc.gradients())
  m_y = mb.build(need_full=False)
  calc.restore(snap)
  z = x0.copy(); z[0] += 2.1
  calc.update(flex.double(z))
  assert calc.beyond_coverage == 1, calc.beyond_coverage
  assert_close(calc.max_displacement(), 2.1, eps=1.e-9)
  calc.restore(snap)
  calc.update(flex.double(y))
  assert calc.target() == t_y, (calc.target(), t_y)
  assert_close(np.array(calc.gradients()), g_y, eps=0.0)
  m = mb.build(need_full=False)
  for key in ("Hg", "Hq", "Ha"):
    assert_close(m[key], m_y[key], eps=1.e-12)
  assert grm.n_updates_pair_proxies == n_rebuilds
  assert adp(calc.adp_params).number_of_restraints == \
    e_frozen.number_of_restraints
  calc.restore(snap)
  # a new target rebuilds at the current sites
  JT.target(model, fmodel, WX, W_ADP, var, al)
  assert grm.n_updates_pair_proxies == n_rebuilds + 1


TWO_WATERS = """CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  O   HOH A   1      10.000  10.000  10.000  1.00 20.00           O
HETATM    2  O   HOH A   2      20.000  10.000  10.000  1.00 30.00           O
END
"""


def exercise_coverage():
  """The reviewer's two-water example: the 1 A list buffer is a margin on
  the pair distance, so two atoms each moving 0.7 A towards each other
  close 1.4 A and clash where the held list has no pair; the coverage
  radius of 0.5 A per atom flags the evaluation, the 1 A rule would not."""
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=TWO_WATERS),
    log=null_out())
  model.process(make_restraints=True)
  xrs = model.get_xray_structure()
  grm = model.get_restraints_manager().geometry
  cutoff = grm.nonbonded_params.find_max_vdw_distance(
    nonbonded_types=grm.nonbonded_types)
  xrs.set_sites_cart(flex.vec3_double([(10.0, 10.0, 10.0),
                                       (10.0 + cutoff + 1.2, 10.0, 10.0)]))
  fmodel = fmodel_from(xrs)
  var = JT.occupancy_variables(model)
  al = OG.augmented_lagrangian(var.group_vars, var.n_vars, mu=np.zeros(0))
  calc = JT.target(model, fmodel, WX, W_ADP, var, al)
  assert grm.pair_proxies().nonbonded_proxies.n_total() == 0
  n = var.n_atoms
  x = np.array(calc.x)
  x[0] += 0.7; x[3] -= 0.7                 # towards each other, 0.7 A each
  calc.update(flex.double(x))
  assert_close(calc.max_displacement(), 0.7, eps=1.e-9)
  assert JT.COVERAGE < calc.max_displacement() <= JT.NONBONDED_BUFFER
  assert calc.beyond_coverage == 1, calc.beyond_coverage
  # the held list misses the contact that a rebuild at these sites finds
  held = grm.energies_sites(sites_cart=xrs.sites_cart(),
                            compute_gradients=False)
  assert grm.pair_proxies().nonbonded_proxies.n_total() == 0
  assert held.nonbonded_residual_sum == 0.0
  grm.effective_nonbonded_buffer = -1.0
  fresh = grm.energies_sites(sites_cart=xrs.sites_cart(),
                             compute_gradients=False)
  assert grm.pair_proxies().nonbonded_proxies.n_total() == 1
  assert fresh.nonbonded_residual_sum > 0.1, fresh.nonbonded_residual_sum
  print("two waters %.2f A apart moved 0.7 A each: distance %.2f under the "
        "cutoff %.2f, nonbonded residual %.3f after a rebuild, 0 with the "
        "held list; flagged beyond the coverage radius %.1f A" % (
          cutoff + 1.2, cutoff - 0.2, cutoff, fresh.nonbonded_residual_sum,
          JT.COVERAGE))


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

# ---------------------------------------------------------------- step 3

def exercise_partition(mats, var):
  sets = JT.partition_sets(var)
  expected = set([(frozenset([0]), frozenset()), (frozenset([1]), frozenset()),
                  (frozenset([4]), frozenset()),
                  (frozenset([2, 3]), frozenset([2, 3])),
                  (frozenset([5, 6, 7, 8, 9, 10]), frozenset([4, 5, 6])),
                  (frozenset([11]), frozenset([0])),
                  (frozenset([12]), frozenset([1]))])
  got = set((frozenset(a), frozenset(v)) for a, v in sets)
  assert got == expected, got
  atoms = [a for a, v in sets]; vs = [v for a, v in sets]
  assert sorted(sum(atoms, [])) == list(range(13))
  assert sorted(sum(vs, [])) == list(range(7))
  n = var.n_atoms; nv = var.n_vars
  # the mask: block-diagonal over the sets in every block of (x | u | q)
  idx = []
  for a, v in sets:
    rows = []
    for i in a:
      rows += [3 * i, 3 * i + 1, 3 * i + 2, 3 * n + i]
    rows += [4 * n + k for k in v]
    idx.append(rows)
  mask = np.zeros((4 * n + nv, 4 * n + nv))
  for rows in idx:
    mask[np.ix_(rows, rows)] = 1
  D_full = JT.data_matrix(mats, var, full=True)
  P = JT.partition_matrix(mats, var)
  assert_close(P, D_full * mask, eps=1.e-12)
  w = np.linalg.eigvalsh(P)
  assert w[0] > -1.e-10 * w[-1], w
  print("partition on the fixture: smallest eigenvalue %.3e (largest %.3e); "
        "full data matrix %.3e" % (w[0], w[-1], np.linalg.eigvalsh(D_full)[0]))
  assert_close(JT.data_form(mats, var, "partition"), P, eps=0.0)
  assert_close(JT.data_form(mats, var, "blocks/group/atom"),
               JT.data_matrix(mats, var, full=False, qq="group", xq="atom",
                              uq="atom"), eps=0.0)
  assert_close(JT.data_form(mats, var, "full"), D_full, eps=0.0)
  Hal = np.zeros((nv, nv)); Hal[2:4, 2:4] = 5.0; Hal[4:7, 4:7] = 8.0
  A = JT.joint_from_data(mats, WX, W_ADP, Hal, var, D_full)
  assert_close(A, JT.joint_matrix(mats, WX, W_ADP, Hal, var, full=True),
               eps=1.e-12)
  assert_close(A[4 * n:, 4 * n:] - WX * D_full[4 * n:, 4 * n:], Hal,
               eps=1.e-12)
  names = JT.form_names()
  assert "partition" in names and "full" in names
  assert "blocks/group/atom" in names and "blocks/diag/none" in names
  for name in names:
    JT.data_form(mats, var, name)


def exercise_snapshot(calc):
  n = calc.n
  x0 = np.array(calc.x); t0 = calc.target(); g0 = np.array(calc.gradients())
  pieces0 = (calc.t_data, calc.t_geom, calc.t_adp, calc.t_al, calc.t_phys)
  f0 = np.array(calc.fmodel.f_calc().data())
  mb = JT.matrices(calc, log=null_out())
  Hq0 = mb.build(need_full=False)["Hq"]
  n_eval = calc.n_eval
  snap = calc.snapshot()
  x1 = x0.copy(); x1[:3 * n] += 0.05; x1[3 * n:4 * n] *= 1.1
  x1[4 * n:] = np.clip(x1[4 * n:] - 0.1, 0.01, 1.0)
  calc.update(flex.double(x1))
  assert calc.target() != t0
  assert np.abs(np.array(calc.fmodel.f_calc().data()) - f0).max() > 1.e-6
  calc.restore(snap)
  assert calc.n_eval == n_eval + 1
  assert calc.target() == t0
  assert_close(np.array(calc.gradients()), g0, eps=0.0)
  assert_close(np.array(calc.x), x0, eps=0.0)
  assert (calc.t_data, calc.t_geom, calc.t_adp, calc.t_al, calc.t_phys) == \
    pieces0
  xrs = calc.fmodel.xray_structure
  # sites_cart round-trips through fractional coordinates
  assert_close(np.array(xrs.sites_cart()).ravel(), x0[:3 * n], eps=1.e-12)
  assert_close(np.array(xrs.extract_u_iso_or_u_equiv()), x0[3 * n:4 * n],
               eps=1.e-12)
  assert_close(calc.q(), x0[4 * n:], eps=0.0)
  assert_close(np.array(calc.fmodel.f_calc().data()), f0, eps=0.0)
  # the restored fmodel state carries the phases: the matrices agree
  assert_close(mb.build(need_full=False)["Hq"], Hq0, eps=1.e-12)
  # and a fresh evaluation reproduces the restored values
  calc.update(calc.x)
  assert_close(calc.target(), t0, eps=1.e-12)
  assert_close(np.array(calc.gradients()), g0, eps=1.e-12)


def exercise_blocks(calc, var):
  n = var.n_atoms; nv = var.n_vars
  limits = JT.shift_limits(n, nv)
  assert limits.shape == (4 * n + nv,)
  assert_close(limits[:3 * n], np.full(3 * n, 1.0), eps=0.0)
  assert_close(limits[3 * n:4 * n], np.full(n, 30.0 / EIGHT_PI_SQ), eps=1.e-15)
  assert_close(limits[4 * n:], np.full(nv, 0.5), eps=0.0)
  xrs = calc.fmodel.xray_structure
  proj = JT.joint_shift_projector(xrs, nv)
  v = np.concatenate([np.tile([1.0, 0.0, 0.0], n), np.ones(n), np.ones(nv)])
  pv = proj(v)
  assert np.abs(pv[:3 * n]).max() < 1.e-12, pv     # P1: three shifts
  assert_close(pv[3 * n:], v[3 * n:], eps=0.0)
  rng = np.random.RandomState(3)
  w = rng.normal(size=4 * n + nv)
  assert_close(proj(proj(w)), proj(w), eps=1.e-12)
  for block, (lo, hi) in (("x", (0, 3 * n)), ("u", (3 * n, 4 * n)),
                          ("q", (4 * n, 4 * n + nv)), ("xu", (0, 4 * n)),
                          ("xuq", (0, 4 * n + nv))):
    assert JT.block_indices(block, n, nv) == list(range(lo, hi)), block
  assert JT.SCHEDULES == {"joint": ["xuq"], "xu_then_q": ["xu", "q"],
                          "sequential": ["x", "u", "q"], "xu": ["xu"],
                          "q": ["q"]}
  # the block calculator over q
  idx = JT.block_indices("q", n, nv)
  bc = JT.block_calculator(calc, idx)
  assert_close(np.array(bc.x), calc.q(), eps=0.0)
  assert_close(np.array(bc.lower_bound), var.lower, eps=0.0)
  assert_close(np.array(bc.upper_bound), var.upper, eps=0.0)
  assert bc.target() == calc.target()
  assert_close(np.array(bc.gradients()), np.array(calc.gradients())[idx],
               eps=0.0)
  sites0 = np.array(xrs.sites_cart()); snap = bc.snapshot()
  q1 = np.clip(calc.q() - 0.05, 0.01, 1.0)
  bc.update(flex.double(q1))
  assert_close(calc.q(), q1, eps=0.0)
  assert_close(np.array(xrs.sites_cart()), sites0, eps=1.e-12)
  assert bc.target() == calc.target()
  bc.restore(snap)
  assert_close(np.array(bc.x), np.array(snap_q(snap, n, nv)), eps=0.0)
  # the block projector removes the translations from an x block and is
  # the identity on q
  px = JT.block_projector(proj, JT.block_indices("x", n, nv), 4 * n + nv)
  assert np.abs(px(np.tile([0.0, 1.0, 0.0], n))).max() < 1.e-12
  pq = JT.block_projector(proj, idx, 4 * n + nv)
  assert_close(pq(np.ones(nv)), np.ones(nv), eps=0.0)
  # measures
  inner = JT.inner_measures(calc)
  assert set(inner) == set(["x", "u", "q"]) and all(
    v >= 0 for v in inner.values()), inner
  outer = JT.outer_measures(calc)
  assert set(outer) == set(["residual_max", "q_stationarity", "x_measure",
                            "u_measure"]), outer
  assert_close(outer["x_measure"], inner["x"], eps=0.0)
  assert_close(outer["u_measure"], inner["u"], eps=0.0)
  assert outer["residual_max"] < 1.e-12, outer
  # L-BFGS-B on a block through the adapter: the budget is exact and the
  # calculator is left consistent with its x
  n0 = calc.n_eval
  res = JT.lbfgsb_block(calc, "x", 1)
  assert calc.n_eval == n0 + 1, (calc.n_eval, n0)
  assert res["stop"] == "budget" and res["error"] is None, res
  t = calc.target(); g = np.array(calc.gradients())
  calc.update(calc.x.deep_copy())
  assert_close(calc.target(), t, eps=1.e-12)
  assert_close(np.array(calc.gradients()), g, eps=1.e-10)
  # with a tolerance the block stops at the inner measure the matrix
  # solvers stop at, and says so, instead of at the core's own rule
  res = JT.lbfgsb_block(calc, "u", 200, tol=JT.INNER_TOL)
  assert res["stop"] == "converged" and res["converged"], res
  assert res["measure"] < JT.INNER_TOL, res


def snap_q(snap, n, nv):
  return np.array(snap["x"])[4 * n:]


def exercise_repair(model, fmodel, var):
  al = OG.augmented_lagrangian(var.group_vars, var.n_vars, mu=np.ones(2))
  calc = JT.target(model, fmodel, WX, W_ADP, var, al)
  n = var.n_atoms; nv = var.n_vars
  rng = np.random.RandomState(5)
  q_inf = OG.perturb_infeasible(calc.q(), var.group_vars, var.lower,
                                var.upper, 0.1, 0.9, rng)
  idx = JT.block_indices("q", n, nv)
  bc = JT.block_calculator(calc, idx)
  bc.update(flex.double(q_inf))
  assert_close(OG.group_sums(calc.q(), var.group_vars), [0.9, 0.9],
               eps=1.e-10)
  mb = JT.matrices(calc, log=null_out())
  def build():
    mats = mb.build(need_full=False)
    A = JT.joint_from_data(mats, WX, W_ADP, al.hessian(calc.q()), var,
                           JT.data_form(mats, var, "blocks/group/atom"))
    return A[np.ix_(idx, idx)]
  diag = JS.diagnostics()
  res = JS.damped_cycles(bc, build, JT.shift_limits(n, nv)[idx],
                         JT.block_projector(JT.joint_shift_projector(
                           fmodel.xray_structure, nv), idx, 4 * n + nv),
                         {}, diag, 3, 30)
  assert res["status"] in ("converged", "budget"), res
  assert any(row["accepted"] for row in diag.rows), diag.rows
  # the inner steps stay inside the box and need not restore the sums
  q = calc.q()
  assert np.all(q >= var.lower - 1.e-12) and np.all(q <= var.upper + 1.e-12)
  c = np.abs(al.residuals(q)).max()
  assert c > 1.e-3, c
  rep = JT.final_repair(calc)
  assert_close(OG.group_sums(calc.q(), var.group_vars), [1.0, 1.0],
               eps=1.e-10)
  assert rep["before"]["residual_max"] > 1.e-3
  assert rep["after"]["residual_max"] < 1.e-10
  for key in ("t_phys", "residual_max", "q_stationarity"):
    assert key in rep["before"] and key in rep["after"], rep
  assert rep["correction"] > 1.e-3, rep
  assert_close(rep["after"]["t_phys"], calc.t_phys, eps=0.0)
  t = calc.target()
  calc.update(calc.x)
  assert_close(calc.target(), t, eps=1.e-12)
  print("inner step from sums 0.9: residual %.3e before, %.1e after the "
        "repair; correction %.3e" % (c, rep["after"]["residual_max"],
                                      rep["correction"]))


def exercise_reference():
  model, fmodel = fixture(shake=False, regularise=True)
  var = JT.occupancy_variables(model)
  e = model.get_restraints_manager().energies_sites(
    sites_cart=fmodel.xray_structure.sites_cart(), compute_gradients=False)
  print("regularised fixture: geometry term %.3e, r_work %.4f" % (
    e.target, fmodel.r_work()))
  ref = JT.reference_solve(model, fmodel, var, log=null_out(),
                           max_macro_cycles=20)
  assert ref["status"] == "converged", ref["status"]
  assert 1 <= ref["macro_cycles"] <= 20, ref["macro_cycles"]
  assert ref["history"][-1]["within_coverage"] is True, ref["history"][-1]
  assert ref["history"][-1]["repair_ok"] is True, ref["history"][-1]
  assert all(r["repair_ok"] in (None, False) for r in ref["history"][:-1])
  before, after = ref["measures_before"], ref["measures_after"]
  print("reference measures before the repair %s, after %s, correction %.1e"
        % ({k: "%.1e" % v for k, v in before.items()},
           {k: "%.1e" % v for k, v in after.items()}, ref["correction"]))
  assert before["residual_max"] < JT.FEASIBILITY_TOL, before
  assert before["q_stationarity"] < JT.OUTER_TOL, before
  assert before["x_measure"] < JT.INNER_TOL and \
    before["u_measure"] < JT.INNER_TOL, before
  # the repair's correction is below the feasibility tolerance and leaves
  # the measures within theirs
  assert after["residual_max"] < 1.e-10, after
  assert ref["correction"] < JT.FEASIBILITY_TOL, ref["correction"]
  assert after["q_stationarity"] < JT.OUTER_TOL, after
  assert after["x_measure"] < JT.INNER_TOL and \
    after["u_measure"] < JT.INNER_TOL, after
  for key in ("sites", "b", "q", "r_work", "r_free", "lam", "mu", "n_eval"):
    assert key in ref, key
  assert len(ref["sites"]) == 13 and len(ref["q"]) == 7
  assert_close(OG.group_sums(np.array(ref["q"]), var.group_vars), [1.0, 1.0],
               eps=1.e-10)
  print("reference on the fixture: %d macro-cycles, %d evaluations, r_work "
        "%.4f, measures before repair x %.1e u %.1e q %.1e c %.1e" % (
          ref["macro_cycles"], ref["n_eval"], ref["r_work"],
          before["x_measure"], before["u_measure"], before["q_stationarity"],
          before["residual_max"]))
  # a budget-limited solve from the shaken start reports nonconverged
  model2, fmodel2 = fixture()
  var2 = JT.occupancy_variables(model2)
  limited = JT.reference_solve(model2, fmodel2, var2, log=null_out(),
                               max_macro_cycles=1, lbfgs_iterations=2)
  assert limited["status"] == "nonconverged", limited["status"]
  assert limited["macro_cycles"] == 1
  assert "measures_before" in limited and "measures_after" in limited
  assert limited["reason"] is not None and ref["reason"] is None
  assert limited["history"][-1]["repair_ok"] is None
  # the reference's macro-cycle budget is part of its cache provenance
  prov_full = JT.reference_provenance(fmodel, var, "a.pdb", "a.mtz")
  prov_short = JT.reference_provenance(fmodel, var, "a.pdb", "a.mtz",
                                       max_macro_cycles=1)
  assert prov_full["settings"]["ref_macro_cycles_max"] == \
    JT.REF_MACRO_CYCLES_MAX
  assert prov_short["settings"]["ref_macro_cycles_max"] == 1
  assert prov_full != prov_short
  # the status needs the measures before and after the repair
  good = dict(residual_max=0.0, q_stationarity=0.0, x_measure=0.0,
              u_measure=0.0)
  bad_q = dict(good, q_stationarity=10 * JT.OUTER_TOL)
  bad_c = dict(good, residual_max=10 * JT.FEASIBILITY_TOL)
  assert JT.reference_status(good, good) == ("converged", None)
  assert JT.reference_status(good, bad_q)[0] == "nonconverged"
  assert JT.reference_status(bad_c, good)[0] == "nonconverged"
  assert JT.reference_status(good, bad_q)[1] != \
    JT.reference_status(bad_c, good)[1]
  # cache with provenance
  prov = JT.provenance(fmodel, var)
  for key in ("n_atoms", "members", "group_vars", "lower", "upper", "units",
              "n_reflections", "n_free", "free_hash", "target_name",
              "settings"):
    assert key in prov, key
  # the pair policy is part of the provenance
  for key in ("pair_policy", "nonbonded_buffer", "coverage",
              "frozen_sphere"):
    assert key in prov["settings"], key
  sphere = JT.FROZEN_SPHERE
  JT.FROZEN_SPHERE = 4.0
  prov_other = JT.provenance(fmodel, var)
  JT.FROZEN_SPHERE = sphere
  assert prov_other != prov
  path = "joint_trials_ref_test.json"
  if os.path.exists(path): os.remove(path)
  JT.save_cached(path, "fixture", ref, prov)
  loaded = JT.load_cached(path, "fixture", prov)
  assert loaded is not None
  assert_close(np.array(loaded["q"]), np.array(ref["q"]), eps=0.0)
  assert loaded["status"] == "converged"
  prov2 = dict(prov); prov2["members"] = [[11], [12]]
  assert JT.load_cached(path, "fixture", prov2) is None
  assert JT.load_cached(path, "other", prov) is None
  os.remove(path)
  return ref


def exercise_starts(ref):
  model, fmodel = fixture(shake=False, regularise=True)
  var = JT.occupancy_variables(model)
  xrs = fmodel.xray_structure
  sites0 = np.array(xrs.sites_cart())
  b0 = np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
  q0 = OG.reduce_values(np.array(xrs.scatterers().extract_occupancies()),
                        var.members)
  r0 = fmodel.r_work()
  starts = JT.make_starts(model, fmodel, var, seeds=[0, 1],
                          infeasible_sums=(0.9, 1.1))
  assert len(starts) == 4, len(starts)
  families = [(st["seed"], st["family"]) for st in starts]
  assert families == [(0, "feasible"), (1, "feasible"), (0, "infeasible_0.9"),
                      (0, "infeasible_1.1")], families
  for st in starts:
    sites = np.array(st["sites"]); b = np.array(st["b"]); q = np.array(st["q"])
    assert sites.shape == (13, 3) and b.shape == (13,) and q.shape == (7,)
    d = np.sqrt(np.mean(np.sum((sites - sites0) ** 2, axis=1)))
    assert 0.15 < d < 0.6, d
    assert np.abs(b - b0).max() > 1.0
    assert np.all(q >= var.lower - 1.e-12) and np.all(q <= var.upper + 1.e-12)
    sums = OG.group_sums(q, var.group_vars)
    if st["family"] == "feasible":
      assert_close(sums, [1.0, 1.0], eps=1.e-10)
    else:
      assert_close(sums, [st["sum"]] * 2, eps=1.e-10)
    assert np.abs(q - q0).max() > 0.01
  # the structure is back at the deposited state
  assert_close(np.array(xrs.sites_cart()), sites0, eps=1.e-12)
  assert_close(np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ, b0,
               eps=1.e-12)
  assert abs(fmodel.r_work() - r0) < 1.e-3, (fmodel.r_work(), r0)
  # the two feasible starts differ
  assert np.abs(np.array(starts[0]["q"]) - np.array(starts[1]["q"])).max() > \
    0.01
  prov = JT.provenance(fmodel, var)
  for key in ("shake_sites", "shake_b", "infeasible_seed", "q_shake"):
    assert key in prov["settings"], key
  path = "joint_trials_starts_test.json"
  if os.path.exists(path): os.remove(path)
  JT.save_cached(path, "fixture", starts, prov)
  loaded = JT.load_cached(path, "fixture", prov)
  assert loaded is not None and len(loaded) == 4
  assert_close(np.array(loaded[2]["q"]), np.array(starts[2]["q"]), eps=0.0)
  os.remove(path)
  # the cache is read by (seed, family): a request for other families or
  # seeds generates what is missing and reuses what is there
  three = JT.make_starts(model, fmodel, var, seeds=[0, 1, 2])
  JT.save_cached(path, "fixture", three, prov)
  sel = JT.starts_for(model, fmodel, var, [0], (0.9, 1.1), path, "fixture",
                      prov)
  assert [(st["seed"], st["family"]) for st in sel] == [
    (0, "feasible"), (0, "infeasible_0.9"), (0, "infeasible_1.1")], sel
  assert_close(np.array(sel[0]["q"]), np.array(three[0]["q"]), eps=0.0)
  assert len(JT.load_cached(path, "fixture", prov)) == 5
  sel = JT.starts_for(model, fmodel, var, [2, 1], (), path, "fixture", prov)
  assert [(st["seed"], st["family"]) for st in sel] == [
    (2, "feasible"), (1, "feasible")], sel
  assert_close(np.array(sel[0]["q"]), np.array(three[2]["q"]), eps=0.0)
  assert len(JT.load_cached(path, "fixture", prov)) == 5
  os.remove(path)
  # restoring a start sets the structure and refreshes the scales
  JT.restore_start(model, fmodel, var, starts[0])
  assert_close(np.array(xrs.sites_cart()), np.array(starts[0]["sites"]),
               eps=1.e-12)
  assert_close(np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ,
               np.array(starts[0]["b"]), eps=1.e-9)
  assert_close(OG.reduce_values(
    np.array(xrs.scatterers().extract_occupancies()), var.members),
    np.array(starts[0]["q"]), eps=1.e-12)
  assert fmodel.r_work() != r0
  # metrics against the reference on known inputs
  m = JT.q_metrics(np.array(ref["q"]), np.array(ref["q"]), var)
  assert m["q_rms_water"] == 0.0 and m["q_rms_conf"] == 0.0, m
  q = np.array(ref["q"]).copy(); q[0] = var.lower[0]; q[2] = var.upper[2]
  m = JT.q_metrics(q, np.array(ref["q"]), var)
  assert m["n_at_lower"] == 1 and m["n_at_upper"] == 1, m
  assert m["q_rms_water"] > 0 and m["q_rms_conf"] > 0, m
  assert_close(JT.qb_correlation(np.array([0.1, 0.2, 0.3]),
                                 np.array([1.0, 2.0, 3.0])), 1.0, eps=1.e-12)
  assert JT.qb_correlation(np.zeros(3), np.array([1.0, 2.0, 3.0])) == 0.0
  return model, fmodel, var, starts


def exercise_cells(model, fmodel, var, starts, ref):
  cells = [dict(schedule="xu_then_q", solver="lbfgsb", form=None),
           dict(schedule="joint", solver="newton", form="partition"),
           dict(schedule="sequential", solver="serval",
                form="blocks/group/atom")]
  for cell in cells:
    res = JT.run_cell(model, fmodel, var, cell, starts[0], ref, budget=60,
                      log=null_out(), macro_cycles=1, cycles=2,
                      lbfgs_iterations=5)
    assert res["cell"] == cell and res["seed"] == 0
    assert res["family"] == "feasible"
    assert len(res["mc_rows"]) == 1 and len(res["blocks"]) == len(
      JT.SCHEDULES[cell["schedule"]]), res["blocks"]
    for blk in res["blocks"]:
      assert blk["status"] in ("converged", "budget", "failed", "degenerate",
                               "lbfgsb"), blk
    assert res["n_eval"] > 0
    # the pool bounds every evaluation but the final repair's; the run
    # says what ended it and under which protocol
    assert res["n_eval"] <= 60 + 1, res["n_eval"]
    assert res["stop"] == "macro_cycles", res["stop"]
    assert res["protocol"]["budget"] == 60 and \
      res["protocol"]["macro_cycles"] == 1 and \
      res["protocol"]["cycles"] == 2 and \
      res["protocol"]["lbfgs_iterations"] == 5 and \
      res["protocol"]["kappa"] == JT.KAPPA and \
      res["protocol"]["until_converged"] is False and \
      res["protocol"]["lbfgs_tol"] is None and \
      res["protocol"]["init"] is None, res["protocol"]
    row = res["mc_rows"][0]
    for key in ("r_work", "r_free", "rmsd", "err_b", "q_rms_water",
                "q_rms_conf", "n_at_lower", "n_at_upper", "qb_corr",
                "residual_max", "wx", "w_adp"):
      assert key in row, key
    assert row["within_coverage"] in (True, False), row
    assert row["repair_ok"] is None, row
    assert res["outer_before"]["residual_max"] >= 0
    # the state before the repair is kept: the measures with the target
    # values and the occupancies, so that solvers can be compared there
    for key in ("t_phys", "t", "x_measure", "u_measure", "q_stationarity"):
      assert key in res["outer_before"], key
    assert len(res["q_before_repair"]) == var.n_vars
    assert res["outer_after"]["residual_max"] < 1.e-10, res["outer_after"]
    if res["repair"]["correction"] > 0:
      assert np.abs(np.array(res["q_before_repair"]) -
                    np.array(res["final_q"])).max() > 0
    q = np.array(res["final_q"])
    assert np.all(q >= var.lower - 1.e-12) and np.all(q <= var.upper + 1.e-12)
    assert "counts" in res["diagnostics"]
    assert res["reference_valid"] is True
    assert res["reference_status"] == "converged"
    # the matrix work is reported: the penalty's build plus the solver's
    counts = res["diagnostics"]["counts"]
    if cell["solver"] == "lbfgsb":
      assert counts["matrix"] == 0 and row["n_matrix"] == 1, (counts, row)
    else:
      assert counts["matrix"] > 0, counts
      assert row["n_matrix"] == counts["matrix"] + 1, (row["n_matrix"], counts)
      assert counts["solve_time"] > 0, counts
    assert row["matrix_time"] > 0 and row["solve_time"] >= 0, row
    assert isinstance(row["pair_beyond_coverage"], int)
    assert row["pair_beyond_coverage"] >= 0
    print("cell %s/%s/%s on the fixture: %d evaluations, blocks %s, r_work "
          "%.4f -> %.4f, %d evaluations beyond the coverage radius" % (
            cell["schedule"], cell["solver"], cell["form"], res["n_eval"],
            " ".join(b["status"] for b in res["blocks"]),
            res["start"]["r_work"], row["r_work"],
            row["pair_beyond_coverage"]))
  # the pooled budget: too small for the initialisation (the target at the
  # start and its re-evaluation with the penalties set) is refused
  newton = dict(schedule="joint", solver="newton", form="partition")
  try:
    JT.run_cell(model, fmodel, var, newton, starts[0], ref,
                budget=JT.INIT_EVALS - 1, log=null_out())
  except ValueError as e:
    assert "initialisation" in str(e), e
  else:
    raise AssertionError("a budget below the initialisation was accepted")
  # exactly the initialisation: no block runs, the run ends on the budget
  # after one macro-cycle of three, and the final repair's evaluation is
  # the one allowed beyond the pool
  res = JT.run_cell(model, fmodel, var, newton, starts[0], ref,
                    budget=JT.INIT_EVALS, log=null_out(), macro_cycles=3,
                    cycles=2)
  assert res["stop"] == "budget", res["stop"]
  assert len(res["mc_rows"]) == 1 and len(res["blocks"]) == 1, res["blocks"]
  assert res["blocks"][0]["status"] == "budget" and \
    res["blocks"][0]["n_eval"] == 0, res["blocks"]
  assert res["n_eval"] == JT.INIT_EVALS + 1, res["n_eval"]
  assert res["repair"] is not None and "outer_after" in res
  # exhausted between macro-cycles: the next macro-cycle's target is not
  # built on an empty pool
  budget = JT.INIT_EVALS + 2
  res = JT.run_cell(model, fmodel, var, newton, starts[0], ref,
                    budget=budget, log=null_out(), macro_cycles=3, cycles=1)
  assert res["stop"] == "budget", res["stop"]
  assert len(res["mc_rows"]) < 3, len(res["mc_rows"])
  assert res["n_eval"] <= budget + 1, (res["n_eval"], budget)
  assert res["mc_rows"][-1]["n_eval"] == res["n_eval"]
  assert res["repair"] is not None and "outer_after" in res
  print("budget %d: %d macro-cycle(s), %d evaluations, blocks %s" % (
    budget, len(res["mc_rows"]), res["n_eval"],
    " ".join(b["status"] for b in res["blocks"])))
  # the run to the outer criterion: the reference's rule (the measures
  # within tolerance within the coverage radius, a trial repair kept only
  # when they still pass) ends a run from the reference's own state with
  # its multipliers at once, while the macro-cycle limit censors a run
  # from the shaken start (whose group sums the multiplier updates bring
  # within 1e-4 only over many macro-cycles: mu grows only while |c| is
  # at least 0.01)
  full = dict(schedule="joint", solver="newton", form="full")
  at_ref = dict(starts[0], sites=ref["sites"], b=ref["b"], q=ref["q"],
                lam=ref["lam"], mu=ref["mu"])
  res = JT.run_cell(model, fmodel, var, full, at_ref, ref, budget=600,
                    log=null_out(), macro_cycles=12, cycles=40,
                    until_converged=True)
  assert res["stop"] == "converged", (res["stop"], res["outer_before"])
  assert res["protocol"]["until_converged"] is True
  assert JT.outer_converged(res["outer_before"]), res["outer_before"]
  assert JT.outer_converged(res["outer_after"]), res["outer_after"]
  last = res["mc_rows"][-1]
  assert last["repair_ok"] is True and last["within_coverage"] is True, last
  assert all(r["repair_ok"] in (None, False) for r in res["mc_rows"][:-1])
  assert len(res["mc_rows"]) < 12 and res["n_eval"] <= 600 + 1
  print("to the outer criterion from the reference state: %d macro-cycle(s), "
        "%d evaluations" % (len(res["mc_rows"]), res["n_eval"]))
  res = JT.run_cell(model, fmodel, var, full, starts[0], ref, budget=600,
                    log=null_out(), macro_cycles=2, cycles=40,
                    until_converged=True)
  assert res["stop"] == "macro_cycles", res["stop"]
  assert len(res["mc_rows"]) == 2
  assert all(r["repair_ok"] in (None, False) for r in res["mc_rows"])
  assert res["repair"] is not None and "outer_after" in res
  print("censored at 2 macro-cycles from the shaken start: measures %s" % (
    {k: "%.1e" % v for k, v in res["outer_before"].items()}))
  # the penalty scale is in the protocol and sets mu_0 in proportion
  res10 = JT.run_cell(model, fmodel, var, newton, starts[0], ref, budget=20,
                      log=null_out(), macro_cycles=1, cycles=1)
  res1 = JT.run_cell(model, fmodel, var, newton, starts[0], ref, budget=20,
                     log=null_out(), macro_cycles=1, cycles=1, kappa=1.0)
  assert res1["protocol"]["kappa"] == 1.0 and \
    res10["protocol"]["kappa"] == JT.KAPPA
  assert_close(np.array(res1["mc_rows"][0]["mu"]),
               0.1 * np.array(res10["mc_rows"][0]["mu"]), eps=1.e-10)
  # the L-BFGS-B stopping tolerance is in the protocol and reaches the
  # blocks
  res = JT.run_cell(model, fmodel, var, cells[0], starts[0], ref, budget=60,
                    log=null_out(), macro_cycles=1, lbfgs_iterations=5,
                    lbfgs_tol=JT.INNER_TOL)
  assert res["protocol"]["lbfgs_tol"] == JT.INNER_TOL
  assert all(b["stop"] in ("converged", "budget", "terminated")
             for b in res["blocks"]), res["blocks"]
  # how the caller set the model and fmodel up is in the protocol too
  # (main: a fresh setup per run)
  res = JT.run_cell(model, fmodel, var, newton, starts[0], ref, budget=20,
                    log=null_out(), macro_cycles=1, cycles=1, init="fresh")
  assert res["protocol"]["init"] == "fresh", res["protocol"]
  # the coverage count of a run is the sum over its macro-cycles, not the
  # last macro-cycle's count
  two = dict(res, mc_rows=[dict(res["mc_rows"][0], pair_beyond_coverage=5),
                           dict(res["mc_rows"][0], pair_beyond_coverage=0)],
             name="fixture", cell_name="x")
  agg = JT.aggregate([two])[0]
  assert agg["pair_beyond_coverage"]["mean"] == 5, agg["pair_beyond_coverage"]
  # the isolated q-solver comparison: one x-u prefix, its state saved as a
  # checkpoint, every q solver restored to it with the same q-only budget
  prefix = dict(schedule="xu", solver="serval", form="blocks/group/atom")
  res = JT.run_cell(model, fmodel, var, prefix, starts[0], ref, budget=30,
                    log=null_out(), macro_cycles=1, cycles=2, repair=False)
  assert res["repair"] is None and "outer_after" not in res
  checkpoint = JT.checkpoint_from(res, starts[0])
  assert checkpoint["family"] == "checkpoint" and checkpoint["seed"] == 0
  assert_close(np.array(checkpoint["q"]), np.array(starts[0]["q"]), eps=0.0)
  assert np.abs(np.array(checkpoint["sites"]) -
                np.array(starts[0]["sites"])).max() > 1.e-6
  assert "lam" in checkpoint and "mu" in checkpoint
  q_results = []
  for solver in ("lbfgsb", "newton"):
    cell = dict(schedule="q", solver=solver, form="blocks/group/atom")
    r = JT.run_cell(model, fmodel, var, cell, checkpoint, ref, budget=12,
                    log=null_out(), macro_cycles=1, cycles=3,
                    lbfgs_iterations=8)
    assert r["family"] == "checkpoint" and len(r["blocks"]) == 1
    assert r["blocks"][0]["block"] == "q"
    assert r["n_eval"] <= 12, r["n_eval"]
    q_results.append(r)
  # the same checkpoint state for both: same starting target and penalties
  assert_close(q_results[0]["start"]["r_work"], q_results[1]["start"]["r_work"],
               eps=1.e-12)
  assert q_results[0]["mu"] == q_results[1]["mu"]
  assert_close(np.array(q_results[0]["final_sites"]),
               np.array(q_results[1]["final_sites"]), eps=1.e-12)
  # the paired summary: one row per structure, cell and family with the
  # mean, the range and the failure count
  rows = JT.aggregate([dict(r, name="fixture", cell_name="q:%s" % r["cell"][
    "solver"]) for r in q_results] + [dict(name="fixture", cell_name="q:lbfgsb",
                                           seed=1, family="checkpoint",
                                           failed="broken")])
  by = dict(((r["name"], r["cell"], r["family"]), r) for r in rows)
  row = by[("fixture", "q:lbfgsb", "checkpoint")]
  assert row["n"] == 1 and row["failed"] == 1, row
  assert row["r_free"]["min"] == row["r_free"]["max"] == row["r_free"]["mean"]
  for key in ("rmsd_c", "err_b", "q_rms_water", "q_rms_conf", "n_eval",
              "matrix_time", "pair_beyond_coverage", "residual_max",
              "stalled_or_failed_blocks"):
    assert key in row, key
  # the feasibility before the repair is the run's outer measure, not the
  # last macro-cycle row's value, which is recorded after the repair
  run_q = [r for r in q_results if r["cell"]["solver"] == "lbfgsb"][0]
  assert row["residual_before"]["mean"] == \
    run_q["outer_before"]["residual_max"], row
  assert by[("fixture", "q:newton", "checkpoint")]["failed"] == 0
  # a reference that is not converged is not used for the error metrics
  bad_ref = dict(ref); bad_ref["status"] = "nonconverged"
  res = JT.run_cell(model, fmodel, var, cells[0], starts[0], bad_ref,
                    budget=20, log=null_out(), macro_cycles=1, cycles=1,
                    lbfgs_iterations=2)
  assert res["reference_valid"] is False
  assert res["reference_status"] == "nonconverged"
  row = res["mc_rows"][0]
  for key in ("rmsd", "rmsd_c", "err_b", "q_rms_water", "q_rms_conf"):
    assert row[key] is None and res["start"][key] is None, key
  assert all(r["rmsd"] is None for r in res["rows"])
  assert row["r_work"] > 0 and row["residual_max"] >= 0
  agg = JT.aggregate([dict(res, name="fixture", cell_name="x")])[0]
  assert agg["rmsd_c"] is None and agg["r_free"]["mean"] > 0, agg


def exercise_repair_accounting(model, fmodel, var, starts, ref):
  """The one evaluation allowed beyond the pool is the final repair's in
  every branch of the reference's rule: a trial repair that passes is the
  final repair; one that fails when the run stops in that macro-cycle is
  kept as the final repair (the same projection of the same state), not
  undone and recomputed; one that fails while the run goes on, or when no
  final repair is wanted, is undone. The kept state is reported
  consistently: final_q is the projection of q_before_repair, the repair
  record and outer_after belong to it, and a failed check never reads
  "converged"."""
  newton = dict(schedule="joint", solver="newton", form="partition")
  # the runs with blocks start at the reference's state: a trial repair
  # is made only within the coverage radius, which the steps from the
  # shaken start leave on this fixture
  at_ref = dict(starts[0], sites=ref["sites"], b=ref["b"], q=ref["q"],
                lam=ref["lam"], mu=ref["mu"])
  def projection(res):
    return OG.project(np.array(res["q_before_repair"]), var.group_vars,
                      var.lower, var.upper)[0]
  def evaluations(res):
    return JT.INIT_EVALS + sum(b["n_eval"] for b in res["blocks"])
  # the measures are forced to pass: a restored state passes them only
  # under the objective it was certified for, which the refit at the end
  # of its macro-cycle has changed (on the fixture by 1e-2 in the x
  # measure), and a state whose measures pass before the projection and
  # fail after it is rarer still
  real_measures, real_repair = JT.outer_measures, JT.final_repair
  def passing(calc):
    return dict(residual_max=0., q_stationarity=0., x_measure=0.,
                u_measure=0.)
  def failing(calc):
    out = real_repair(calc)
    out["after"]["q_stationarity"] = 1.
    return out
  JT.outer_measures = passing
  try:
    # the pool spent and the trial repair passes: it is the exempt
    # evaluation and the run converges
    res = JT.run_cell(model, fmodel, var, newton, starts[0], ref,
                      budget=JT.INIT_EVALS, log=null_out(), macro_cycles=3,
                      cycles=1, until_converged=True)
    assert res["stop"] == "converged", res["stop"]
    assert res["n_eval"] == evaluations(res) + 1 == JT.INIT_EVALS + 1, \
      res["n_eval"]
    assert res["mc_rows"][-1]["repair_ok"] is True
    assert "outer_after" in res and res["repair"] is not None
    assert_close(np.array(res["final_q"]), projection(res), eps=1.e-12)
    JT.final_repair = failing
    # the pool spent: the failed trial repair is the final repair, one
    # evaluation beyond the pool, and the run is not "converged"
    res = JT.run_cell(model, fmodel, var, newton, starts[0], ref,
                      budget=JT.INIT_EVALS, log=null_out(), macro_cycles=3,
                      cycles=1, until_converged=True)
    assert res["stop"] == "budget", res["stop"]
    assert res["n_eval"] == JT.INIT_EVALS + 1, res["n_eval"]
    assert res["mc_rows"][-1]["repair_ok"] is False, res["mc_rows"][-1]
    assert res["repair"] is not None
    assert res["outer_after"]["q_stationarity"] == 1., res["outer_after"]
    assert_close(np.array(res["final_q"]), projection(res), eps=1.e-12)
    # the macro-cycle limit reached: the same
    res = JT.run_cell(model, fmodel, var, newton, at_ref, ref, budget=40,
                      log=null_out(), macro_cycles=1, cycles=2,
                      until_converged=True)
    assert res["stop"] == "macro_cycles", res["stop"]
    assert res["n_eval"] == evaluations(res) + 1, (res["n_eval"],
                                                   res["blocks"])
    assert res["mc_rows"][-1]["repair_ok"] is False
    assert res["repair"] is not None and "outer_after" in res
    assert_close(np.array(res["final_q"]), projection(res), eps=1.e-12)
    # no final repair wanted: the failed trial repair is undone, its
    # evaluation counted
    res = JT.run_cell(model, fmodel, var, newton, at_ref, ref, budget=40,
                      log=null_out(), macro_cycles=1, cycles=2,
                      until_converged=True, repair=False)
    assert res["stop"] == "macro_cycles", res["stop"]
    assert res["n_eval"] == evaluations(res) + 1, (res["n_eval"],
                                                   res["blocks"])
    assert res["repair"] is None and "outer_after" not in res
    assert res["mc_rows"][-1]["repair_ok"] is False
    assert_close(np.array(res["final_q"]), np.array(res["q_before_repair"]),
                 eps=0.0)
    # the run goes on after a failed trial repair (undone, counted) and
    # stops at the second macro-cycle, whose failed trial repair is the
    # final repair: the second macro-cycle's target and two repairs
    res = JT.run_cell(model, fmodel, var, newton, at_ref, ref, budget=40,
                      log=null_out(), macro_cycles=2, cycles=1,
                      until_converged=True)
    assert res["stop"] == "macro_cycles" and len(res["mc_rows"]) == 2
    assert all(r["repair_ok"] is False for r in res["mc_rows"])
    assert res["n_eval"] == evaluations(res) + 3, (res["n_eval"],
                                                   res["blocks"])
    assert_close(np.array(res["final_q"]), projection(res), eps=1.e-12)
  finally:
    JT.outer_measures = real_measures; JT.final_repair = real_repair
  print("repair accounting: the final repair is the one evaluation beyond "
        "the pool in every branch")


def exercise_fresh_initialisation(starts, ref):
  """A run's initialisation in a fresh model and fmodel (the target and
  its gradient at the start, the target change for a perturbation, mu_0,
  the fitted scales, alpha, beta and F_obs) does not depend on what ran
  before in other instances, whichever cell that was: main sets every
  attempt up afresh for that reason, since the fit at a restored start in
  a shared fmodel depends on where the fmodel was before."""
  def initialisation(start):
    model, fmodel = fixture(shake=False, regularise=True)
    var = JT.occupancy_variables(model)
    JT.ensure_refinement_flags(model)
    JT.restore_start(model, fmodel, var, start)
    al, calc = JT.initial_target(model, fmodel, var, ref["wx"],
                                 ref["wx"] / ref["wxu"], null_out())
    x = np.array(calc.x); t = calc.t; g = np.array(calc.g)
    y = x.copy()
    y[0] += 0.01; y[3 * var.n_atoms] += 0.001; y[4 * var.n_atoms] -= 0.01
    calc.update(flex.double(y))
    alpha, beta = fmodel.alpha_beta()
    return dict(t=t, g=g, dt=calc.t - t, mu=np.array(al.mu),
                k_iso=np.array(fmodel.k_isotropic()),
                k_mask=np.array(fmodel.k_masks()[0]),
                alpha=np.array(alpha.data()), beta=np.array(beta.data()),
                f_obs=np.array(fmodel.f_obs().data()))
  first = initialisation(starts[0])
  assert first["g"].size == 4 * len(starts[0]["b"]) + len(starts[0]["q"])
  for cell in (dict(schedule="joint", solver="newton", form="partition"),
               dict(schedule="xu_then_q", solver="lbfgsb", form=None)):
    model, fmodel = fixture(shake=False, regularise=True)
    var = JT.occupancy_variables(model)
    JT.run_cell(model, fmodel, var, cell, starts[1], ref, budget=20,
                log=null_out(), macro_cycles=1, cycles=2, lbfgs_iterations=5)
    again = initialisation(starts[0])
    for key in first:
      assert_close(np.asarray(again[key]), np.asarray(first[key]),
                   eps=1.e-12)
  print("fresh initialisation: target %.6f, mu_0 %s, the same after either "
        "cell in another instance" % (
          first["t"], ["%.3f" % v for v in first["mu"]]))


def exercise_main_records(ref, starts):
  """main sets every attempt up afresh and records the protocol of a
  caught failure as it records a completed run's, so that a failed run
  under one setup policy is never merged with an older job's record of
  the same start and cell. The driver runs on the fixture: its structure
  setup, reference and starts are stubbed, and run_cell fails on one of
  the two cells."""
  stubbed = dict(cases=JT.S.CASES, setup=JT.RT.setup, reference=JT.reference,
                 starts_for=JT.starts_for, run_cell=JT.run_cell)
  calls = []
  def setup(name, pdb, mtz):
    calls.append(name)
    return fixture(shake=False, regularise=True)
  model0, fmodel0 = fixture(shake=False, regularise=True)
  var0 = JT.occupancy_variables(model0)
  def reference(name, pdb, mtz, log, path, max_macro_cycles):
    return ref, JT.reference_provenance(fmodel0, var0, pdb, mtz,
                                        max_macro_cycles)
  def starts_for(model, fmodel, var, seeds, sums, path, name, prov):
    return [starts[0]]
  def run_cell(model, fmodel, var, cell, start, ref, budget, log, **kw):
    if cell["form"] == "full":
      raise RuntimeError("controlled failed run")
    return stubbed["run_cell"](model, fmodel, var, cell, start, ref, budget,
                               log, **kw)
  out = "joint_trials_main_test"
  JT.S.CASES = [("fixture", "fixture.pdb", "fixture.mtz")]
  JT.RT.setup = setup; JT.reference = reference
  JT.starts_for = starts_for; JT.run_cell = run_cell
  try:
    JT.main(["--structures=fixture",
             "--cells=joint:newton:full;joint:newton:partition",
             "--budget=20", "--macro-cycles=1", "--cycles=1",
             "--lbfgs-iterations=2", "--tag=records", "--out=" + out])
  finally:
    JT.S.CASES = stubbed["cases"]; JT.RT.setup = stubbed["setup"]
    JT.reference = stubbed["reference"]; JT.starts_for = stubbed["starts_for"]
    JT.run_cell = stubbed["run_cell"]
  with open(os.path.join(out, "joint_trials_records.json")) as f:
    records = json.load(f)
  assert len(records) == 2, [r["cell_name"] for r in records]
  failed, done = records
  assert "failed" in failed and "mc_rows" in done, records
  assert failed["failed"] == "controlled failed run"
  expected = JT.run_protocol(20, macro_cycles=1, cycles=1,
                             lbfgs_iterations=2, init="fresh")
  assert failed["protocol"] == expected, failed["protocol"]
  assert done["protocol"] == expected, done["protocol"]
  assert expected["init"] == "fresh" and expected["repair"] is True and \
    expected["fixed_weights"] is True and expected["kappa"] == JT.KAPPA
  # one setup for the structure's starts, then one per attempt
  assert calls == ["fixture"] * 3, calls
  rows = JT.aggregate(records)
  by = dict(((r["cell"], r["family"]), r) for r in rows)
  assert by[("joint:newton:full", "feasible")]["failed"] == 1
  assert by[("joint:newton:partition", "feasible")]["n"] == 1
  print("main on the fixture: %d records, a fresh setup per attempt, the "
        "protocol in the failure record" % len(records))


def run():
  model, fmodel = fixture()
  var = exercise_variables(model)
  exercise_unpacking(fmodel, var)
  exercise_frozen_pairs(model, fmodel, var)
  exercise_coverage()
  exercise_target(model, fmodel, var)
  exercise_finite_differences(model, fmodel, var, eps=1.e-5)
  calc, mats, G = exercise_matrices(model, fmodel, var)
  exercise_forms(calc, mats, var, G)
  exercise_rank(fmodel)
  exercise_partition(mats, var)
  exercise_snapshot(calc)
  exercise_blocks(calc, var)
  exercise_repair(model, fmodel, var)
  model, fmodel = fixture(target_name="ls_wunit_k1")
  exercise_finite_differences(model, fmodel, JT.occupancy_variables(model),
                              eps=1.e-7)
  ref = exercise_reference()
  model, fmodel, var, starts = exercise_starts(ref)
  exercise_cells(model, fmodel, var, starts, ref)
  exercise_repair_accounting(model, fmodel, var, starts, ref)
  exercise_fresh_initialisation(starts, ref)
  exercise_main_records(ref, starts)
  print(format_cpu_times())
  print("OK")

if __name__ == "__main__":
  run()
