# Stage 5, joint refinement with occupancies: the restrained joint target
# of stage 4 (restrained_trials.py, left untouched so that its stored
# results stay comparable) extended by the occupancy variables of
# occ_groups.py, and the Gauss-Newton matrices in (sites_cart, u_iso, q).
# Review item R1, experiment E3 (curvature_review_R1_plan.md, section 3;
# steps 2 and 3 of section 9: the assembly and its checks, then the
# safeguarded solvers of joint_solvers.py, the schedules, the reference
# solution, the saved starts and the metrics; step 4 runs them).
#
# Target: wx * data + geometry + w_adp * ADP restraint + augmented
# Lagrangian of the complete group sums (occ_groups.augmented_lagrangian,
# step 1), over x = (sites_cart of every atom | u_iso of every atom | one
# q per water and per alternate conformer). The data gradient is the
# target functor's packed gradient with the site and u_iso flags on
# every scatterer and the occupancy flag on the atoms carrying a
# variable, unpacked per scatterer by its flags; the occupancy gradient
# is reduced to the variables by the placement P. As in stage 4 the ADP
# restraint is evaluated at the current sites and only its u gradient is
# added (servalcat's live-geometry treatment, review item R2): the
# coordinate gradient is not the derivative of the target.
#
# Matrices: stage 4's geometry, data and ADP restraint blocks, plus the
# occupancy columns of the data Jacobian, Re(F_1j e^{-i phi}) with F_1j
# the unit-occupancy contribution of atom j, weighted as stage 4 (exact
# phase, w gn per reflection) and reduced by P before any block is
# defined, so that a shared variable's diagonal entry includes the cross
# terms among its atoms. The variables are u_iso, not B (stage 2's B
# derivatives convert as g_u = c g_B, H_uu = c^2 H_BB, H_xu = c H_xB,
# H_uq = c H_Bq, c = 8 pi^2; the Jacobian here carries the factor).
#
# Coupling levels of data_matrix, each a mask of the full reduced matrix
# except `atom`:
#   q-q   full | group (block-diagonal over the constraint groups, waters
#         diagonal) | diag
#   x-q,  full | conformer (an atom with the whole of its own variable,
#   u-q   i.e. with every atom sharing it) | atom (an atom with its own
#         unit-occupancy column only) | none
# The x-u part keeps stage 4's two forms (full, per-atom blocks). The
# constraint Hessian mu 1 1^T is added by joint_matrix in every form.
# The sparse forms are sparsified approximations: they are not positive
# semidefinite by construction (a kept group block with a dropped
# inter-atom x-q entry can have a negative eigenvalue that mu 1 1^T,
# acting along the sum, does not remove), so a solver must regularise
# them before a solve that needs a positive definite matrix. The
# regression tst_curvature_experiments_joint_trials.py records the
# smallest eigenvalue of each form; the reviewer's spectra on the four
# structures (curvature_checks/review_e3_step2/) show several forms
# indefinite on 3jqh and 1d56.
#
# Step 3 (trials): the positive semidefinite comparator `partition`, the
# block-diagonal partition of the full data matrix over the variable
# sets of partition_sets (one per constraint group with the sites, u and
# conformer variables of its atoms, one per water with its (x, u, q),
# one per other atom), the restraint and constraint matrices added
# unpartitioned; the solvers of joint_solvers.py (L-BFGS-B on the box,
# damped Gauss-Newton by Cholesky attempts, the safeguarded
# servalcat-style step) on the blocks of a schedule (joint x-u-q; joint
# x-u then q; sequential x, u, q) through block_calculator, with the
# shift limits of section 3.3 and the origin-shift projector extended by
# zero occupancy components; one evaluation budget per cell over all
# blocks, rejected trials included. Two stopping rules, never
# interchanged: the inner one (joint_solvers.inner_measure of the
# augmented gradient, lambda and mu fixed) and the outer one
# (outer_measures: group feasibility, constrained stationarity of the
# physical occupancy gradient, box-projected site and u measures).
# Inner trials are box-only and keep the full augmented term; the final
# repair (final_repair, occ_groups.project) is a separate step reported
# before and after. The restraint pair lists are those of production at
# construction and are held for the life of a target object, one
# macro-cycle (freeze_restraint_pairs): cctbx rebuilds the nonbonded list
# and the plain pair table of the ADP restraint when the atoms have moved
# more than its 1 A buffer, and the isotropic ADP restraint filters the
# table by the live distance against its 5 A sphere, so a pair on that
# boundary enters or leaves with an infinitesimal move and the evaluated
# target jumps (2.4e-5 on 1yjo near the stationary point of the supplied
# gradient, where the minimiser pins the structure against such a
# boundary). At construction the lists are rebuilt with cctbx's default
# buffer, so the restraint count that normalises the geometry term is the
# production one, and rebuilds are then disabled, so no trial, accepted or
# rejected, can change the objective within the macro-cycle; the ADP
# distance filter is switched off, so its pairs are the table with live
# weights. The lists are complete while every atom is within half the
# buffer of the construction sites (two atoms may close twice the per-atom
# move); an evaluation beyond that coverage radius may miss a new contact
# and is counted (target.beyond_coverage). The target is continuous within the
# macro-cycle, as servalcat's per-cycle pair list makes it; the omitted
# coordinate gradient of the ADP restraint (R2) remains. The reference
# solution (reference_solve) and the
# starts (make_starts) are cached with a provenance record that a load
# checks (save_cached/load_cached). run_cell runs one cell; main runs the
# default cells of section 3.4 on the four structures (step 4).
import hashlib
import json
import math
import os
import sys
import time
import numpy as np
import mmtbx.refinement.adp_refinement
import mmtbx.refinement.refinement_flags
import mmtbx.refinement.targets
from cctbx import adptbx
from cctbx.array_family import flex
from libtbx.utils import null_out, Sorry
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage3 import adp_occ as ADP
from mmtbx.refinement.curvature_experiments.stage4 import (
  restrained_trials as RT)
from mmtbx.refinement.curvature_experiments.stage4 import small_set as S
from mmtbx.refinement.curvature_experiments.stage5 import occ_groups as OG
from mmtbx.refinement.curvature_experiments.stage5 import joint_solvers as JS

EIGHT_PI_SQ = RT.EIGHT_PI_SQ
MAX_XYZ_SHIFT = RT.MAX_XYZ_SHIFT
B_MIN, B_MAX = RT.B_MIN, RT.B_MAX
Q_LEVELS = ("full", "group", "diag")
COUPLING_LEVELS = ("full", "conformer", "atom", "none")
CLIP_X = RT.SERVAL_CLIP_X           # A per coordinate, per trial
CLIP_U = RT.SERVAL_CLIP_U           # 30 A^2 as u_iso
CLIP_Q = 0.5                        # per occupancy variable
INNER_TOL = JS.INNER_TOL            # inner rule, target units
OUTER_TOL = 1.e-4                   # constrained stationarity of q
FEASIBILITY_TOL = 1.e-4             # |sum q - 1| before the repair; the
                                    # measures are tested again after it
REFERENCE_RULE = "outer measures within tolerance before the repair and " \
                 "after a trial repair, within the coverage radius"
KAPPA = 10.0                        # mu_0 = kappa tr(K_gg) / m_g
Q_SHAKE = 0.2                       # occupancy perturbation of a start
MACRO_CYCLES = RT.MACRO_CYCLES
CYCLES = RT.NEWTON_ITERATIONS
LBFGS_ITERATIONS = RT.LBFGS_ITERATIONS
REF_MACRO_CYCLES_MAX = 30
REF_POLISH_CYCLES = 60              # full-matrix Newton cycles per macro-cycle
INFEASIBLE_SEED = 0                 # the shake of the infeasible starts
NONBONDED_BUFFER = 1.0              # cctbx's default: the production list
COVERAGE = NONBONDED_BUFFER / 2     # per-atom move the held lists cover
NO_REBUILD = 1.e6                   # effective buffer that disables rebuilds
FROZEN_SPHERE = 1.e3                # the frozen table is the ADP sphere
REFERENCE_KEYS = ("rmsd", "rmsd_c", "err_b", "rmsd_mc", "rmsd_sc",
                  "rmsd_wat", "err_b_mc", "err_b_sc", "err_b_wat",
                  "q_rms_water", "q_rms_conf")   # metrics against the reference
BUDGET_PER_CELL = 270               # evaluations pooled over the cell
INIT_EVALS = 2                      # a cell's initialisation: the target at
                                    # the start and its re-evaluation with
                                    # the penalties set
SCHEDULES = {"joint": ["xuq"], "xu_then_q": ["xu", "q"],
             "sequential": ["x", "u", "q"], "xu": ["xu"], "q": ["q"]}
SOLVERS = ("lbfgsb", "newton", "serval")
PIECES = ("t_data", "t_geom", "t_adp", "t_al", "t_phys", "t",
          "n_restraints", "n_adp_restraints")


# ------------------------------------------------------------- variables

class occupancy_variables(object):
  """The occupancy variables of a model, built once per run.

  Parameters
  ----------
  model : mmtbx.model.manager
    Its hierarchy gives the waters and alternate-conformer groups, its
    xray structure the bounds.
  q_min, q_max : float
    The box, see occ_groups.bounds.

  Attributes
  ----------
  members : list of list of int
    The atoms of each variable: waters first, then the conformers of
    each group (occ_groups.variables).
  group_vars : list of list of int
    The variables of each complete group-sum constraint.
  n_vars, n_atoms : int
  q_atoms : list of int
    The atoms carrying a variable, sorted.
  variable_of : dict
    Atom index to variable index, for the atoms in q_atoms.
  P : numpy.ndarray, shape (n_atoms, n_vars)
    The placement (occ_groups.placement).
  Pq : numpy.ndarray, shape (len(q_atoms), n_vars)
    The rows of P of the atoms in q_atoms, in that order.
  lower, upper : numpy.ndarray, length n_vars
    The box bounds (occ_groups.bounds), fixed for the run.
  """

  def __init__(self, model, q_min=OG.Q_MIN, q_max=OG.Q_MAX):
    hierarchy = model.get_hierarchy()
    xrs = model.get_xray_structure()
    groups = OG.conformer_groups(hierarchy)
    waters = OG.water_atoms(hierarchy)
    self.members, self.group_vars = OG.variables(waters, groups)
    self.n_vars = len(self.members)
    self.n_atoms = xrs.scatterers().size()
    self.variable_of = {}
    for v, atoms in enumerate(self.members):
      for i in atoms:
        self.variable_of[i] = v
    self.q_atoms = sorted(self.variable_of)
    self.P = OG.placement(self.n_atoms, self.members)
    self.Pq = self.P[self.q_atoms]
    self.lower, self.upper = OG.bounds(xrs, self.members, q_min=q_min,
                                       q_max=q_max)


def set_gradient_flags(xrs, q_atoms):
  """Site and u_iso gradient flags on every scatterer, the occupancy flag
  on the atoms carrying a variable only.

  Parameters
  ----------
  xrs : cctbx.xray.structure
    All scatterers isotropic.
  q_atoms : sequence of int
  """
  assert xrs.use_u_aniso().count(True) == 0
  scatterers = xrs.scatterers()
  scatterers.flags_set_grads(state=False)
  everyone = flex.size_t(range(scatterers.size()))
  scatterers.flags_set_grad_site(iselection=everyone)
  scatterers.flags_set_grad_u_iso(iselection=everyone)
  scatterers.flags_set_grad_occupancy(iselection=flex.size_t(list(q_atoms)))


def unpack_gradient(scatterers, packed):
  """Per-scatterer unpacking of cctbx's packed gradient by the flags.

  cctbx packs, per scatterer, the gradients of the parameters whose
  gradient flags are set, in the order site (3, Cartesian), u_iso,
  u_aniso (6), occupancy, fp, fdp (packing_order_convention 2).
  Anisotropic U, fp and fdp flags are not handled (an assertion fails).

  Parameters
  ----------
  scatterers : cctbx.xray.scatterer array
  packed : numpy.ndarray
    The packed gradient of the same structure.

  Returns
  -------
  g_site : numpy.ndarray, shape (n_atoms, 3)
  g_u, g_q : numpy.ndarray, length n_atoms
    Zero where the flag is unset.
  """
  n = scatterers.size()
  g_site = np.zeros((n, 3)); g_u = np.zeros(n); g_q = np.zeros(n)
  pos = 0
  for i, sc in enumerate(scatterers):
    f = sc.flags
    assert not (f.grad_u_aniso() or f.grad_fp() or f.grad_fdp())
    if f.grad_site():
      g_site[i] = packed[pos:pos + 3]
      pos += 3
    if f.grad_u_iso():
      g_u[i] = packed[pos]
      pos += 1
    if f.grad_occupancy():
      g_q[i] = packed[pos]
      pos += 1
  assert pos == len(packed), (pos, len(packed))
  return g_site, g_u, g_q


# ---------------------------------------------------------------- target

class target(object):
  """wx * data + geometry + w_adp * ADP restraint + constraint terms over
  x = (sites_cart | u_iso | q), with the interface of
  scitbx.minimizers.lbfgs calculators (x, bounds, target(),
  gradients()).

  The ADP restraint is evaluated at the current sites but only its u
  gradient is added, as servalcat does (see the header). The constraint
  term is the augmented Lagrangian passed in, whose multipliers and
  penalties the caller holds fixed during an inner minimisation. The
  restraint pair lists are frozen at construction (freeze_restraint_pairs;
  the header), so the target is continuous for the object's life; an
  evaluation with an atom more than COVERAGE from the construction sites
  may miss a new contact and is counted in beyond_coverage.

  Parameters
  ----------
  model : mmtbx.model.manager
    Provides the restraints manager; its xray structure must be the
    fmodel's.
  fmodel : mmtbx.f_model.manager
  wx, w_adp : float
    The data weight and the ADP restraint weight.
  var : occupancy_variables
  al : occ_groups.augmented_lagrangian

  Attributes
  ----------
  x : flex.double
    The current variables, length 4 n_atoms + n_vars.
  lower_bound, upper_bound : flex.double
    Sites within MAX_XYZ_SHIFT of the start, u_iso within [B_MIN, B_MAX]
    (as B), q within var's box.
  t_data, t_geom, t_adp, t_al : float
    The unweighted pieces at the current x.
  t_phys : float
    The target without the constraint term.
  n_eval : int
    The number of evaluations.
  trace : restrained_trials.trace or None
    When set, every evaluation is counted and recorded there.
  g_al : numpy.ndarray
    The augmented-Lagrangian gradient at the current x, length n_vars.
  beyond_coverage : int
    Evaluations with an atom more than COVERAGE from the sites the pair
    lists were built at.
  """

  def __init__(self, model, fmodel, wx, w_adp, var, al):
    self.model, self.fmodel = model, fmodel
    self.wx, self.w_adp, self.var, self.al = wx, w_adp, var, al
    assert model.get_xray_structure() is fmodel.xray_structure
    self.rm = model.get_restraints_manager()
    self.adp_params = mmtbx.refinement.adp_refinement.\
      adp_restraints_master_params.extract().iso
    # the pair lists of this macro-cycle: the plain pair table is the ADP
    # sphere at the current sites, and the live distance filter is off
    assert self.rm.geometry.plain_pairs_radius == self.adp_params.sphere_radius
    freeze_restraint_pairs(self.rm.geometry, fmodel.xray_structure)
    self.adp_params.sphere_radius = FROZEN_SPHERE
    self.pair_generation = self.rm.geometry.n_updates_pair_proxies
    self.freeze_sites = np.array(fmodel.xray_structure.sites_cart())
    self.beyond_coverage = 0
    self.n = var.n_atoms
    # alpha, beta frozen for the inner minimisation (same fmodel state)
    self.alpha_beta = fmodel.alpha_beta()
    self.functor = mmtbx.refinement.targets.target_functor(
      manager=fmodel, alpha_beta=self.alpha_beta)
    xrs = fmodel.xray_structure
    n = self.n
    sites = np.array(xrs.sites_cart()).ravel()
    u = np.array(xrs.extract_u_iso_or_u_equiv())
    q = OG.reduce_values(np.array(xrs.scatterers().extract_occupancies()),
                         var.members)
    x = np.concatenate([sites, u, q])
    self.lower_bound = flex.double(np.concatenate([
      sites - MAX_XYZ_SHIFT, np.full(n, adptbx.b_as_u(B_MIN)), var.lower]))
    self.upper_bound = flex.double(np.concatenate([
      sites + MAX_XYZ_SHIFT, np.full(n, adptbx.b_as_u(B_MAX)), var.upper]))
    self.bound_flags = flex.int(x.size, 2)
    self.n_restraints = None
    self.n_adp_restraints = None
    self.n_eval = 0
    self.trace = None
    self.update(flex.double(x))

  def update(self, x):
    """Set the structure from x and evaluate the target and gradient.

    Parameters
    ----------
    x : flex.double
      (sites_cart | u_iso | q).
    """
    self.x = x
    xa = np.array(x)
    n = self.n
    xrs = self.fmodel.xray_structure
    xrs.set_sites_cart(flex.vec3_double(flex.double(xa[:3 * n])))
    xrs.set_u_iso(values=flex.double(xa[3 * n:4 * n]))
    q = xa[4 * n:]
    occ = np.array(xrs.scatterers().extract_occupancies())
    xrs.set_occupancies(flex.double(OG.expand(q, self.var.members, occ)))
    self.fmodel.update_xray_structure(update_f_calc=True)
    # before the restraints too: the ADP restraint gradient follows the
    # u_iso gradient flags
    set_gradient_flags(xrs, self.var.q_atoms)
    tg = self.functor(compute_gradients=True)
    self.t_data = tg.target_work()
    g_site, g_u, g_q = unpack_gradient(
      xrs.scatterers(), np.array(tg.gradients_wrt_atomic_parameters().packed()))
    g = np.empty(xa.size)
    g[:3 * n] = self.wx * g_site.ravel()
    g[3 * n:4 * n] = self.wx * g_u
    g[4 * n:] = self.wx * (self.var.P.T @ g_q)
    e = self.rm.energies_sites(sites_cart=xrs.sites_cart(),
                               compute_gradients=True)
    self.t_geom = e.target
    g[:3 * n] += np.array(e.gradients.as_double())
    self.n_restraints = e.number_of_restraints
    ea = self.rm.energies_adp_iso(
      xray_structure=xrs, parameters=self.adp_params, use_u_local_only=False,
      use_hd=False, compute_gradients=True)
    self.t_adp = ea.target
    g[3 * n:4 * n] += self.w_adp * np.array(ea.gradients)
    self.n_adp_restraints = ea.number_of_restraints
    assert self.rm.geometry.n_updates_pair_proxies == self.pair_generation
    if self.max_displacement() > COVERAGE:
      self.beyond_coverage += 1
    self.t_al = self.al.value(q)
    self.g_al = self.al.gradient(q)
    g[4 * n:] += self.g_al
    self.t_phys = self.wx * self.t_data + self.t_geom + self.w_adp * self.t_adp
    self.t = self.t_phys + self.t_al
    self.g = flex.double(g)
    self.n_eval += 1
    if self.trace is not None:
      self.trace.n_eval += 1
      self.trace.record(target=self.t)

  def target(self):
    """The augmented target at the current x.

    Returns
    -------
    float
      wx * data + geometry + w_adp * ADP restraint + the augmented-
      Lagrangian term (t_phys plus t_al).
    """
    return self.t

  def gradients(self):
    """The gradient of the augmented target at the current x.

    Returns
    -------
    flex.double
      Length 4 n_atoms + n_vars in the order of x: the Cartesian site
      gradient (three entries per atom, per A), the u_iso gradient (one
      per atom, per A^2) and the gradient in the reduced occupancy
      variables (one per variable, the atom gradients summed by P^T).
    """
    return self.g

  def sites(self):
    """The current Cartesian sites.

    Returns
    -------
    numpy.ndarray
      Shape (n_atoms, 3), in A, in scatterer order.
    """
    return np.array(self.fmodel.xray_structure.sites_cart())

  def u(self):
    """The current isotropic displacement parameters.

    Returns
    -------
    numpy.ndarray
      Length n_atoms, u_iso in A^2, in scatterer order.
    """
    return np.array(self.fmodel.xray_structure.extract_u_iso_or_u_equiv())

  def q(self):
    """The current reduced occupancy variables.

    Returns
    -------
    numpy.ndarray
      Length n_vars, one occupancy per variable in the order of
      var.members.
    """
    return np.array(self.x)[4 * self.n:]

  def max_displacement(self):
    """The largest distance of an atom from the sites the pair lists were
    built at; the lists are complete while it is at most COVERAGE.

    Returns
    -------
    float
      In A.
    """
    moved = np.array(self.fmodel.xray_structure.sites_cart()) - \
      self.freeze_sites
    return float(np.sqrt((moved * moved).sum(axis=1)).max())

  def physical_gradient(self):
    """The gradient of the physical target (the augmented-Lagrangian
    gradient removed from the q block).

    Returns
    -------
    numpy.ndarray
      Length 4 n_atoms + n_vars, in the order of x.
    """
    g = np.array(self.g)
    g[4 * self.n:] -= self.g_al
    return g

  def snapshot(self):
    """The state to return to when a trial is rejected.

    Returns
    -------
    dict
      x, g : flex.double copies; f_calc : the fmodel's f_calc array
      (copy), so that the restored fmodel carries the phases of x; g_al :
      numpy.ndarray; the pieces of PIECES.
    """
    snap = dict(x=self.x.deep_copy(), g=self.g.deep_copy(),
                f_calc=self.fmodel.f_calc().deep_copy(),
                g_al=self.g_al.copy())
    for name in PIECES:
      snap[name] = getattr(self, name)
    return snap

  def restore(self, snap):
    """Return to a snapshot without an evaluation: the scatterers take the
    snapshot's x, the fmodel its f_calc, and the target, gradient and
    pieces are copied back.

    Parameters
    ----------
    snap : dict
      snapshot() output.
    """
    self.x = snap["x"].deep_copy()
    xa = np.array(self.x)
    n = self.n
    xrs = self.fmodel.xray_structure
    xrs.set_sites_cart(flex.vec3_double(flex.double(xa[:3 * n])))
    xrs.set_u_iso(values=flex.double(xa[3 * n:4 * n]))
    occ = np.array(xrs.scatterers().extract_occupancies())
    xrs.set_occupancies(
      flex.double(OG.expand(xa[4 * n:], self.var.members, occ)))
    self.fmodel.update(f_calc=snap["f_calc"])
    self.g = snap["g"].deep_copy()
    self.g_al = snap["g_al"].copy()
    for name in PIECES:
      setattr(self, name, snap[name])


def freeze_restraint_pairs(grm, xrs):
  """Rebuild the geometry manager's pair lists at the current sites with
  cctbx's default buffer and hold them until the next call.

  cctbx rebuilds the nonbonded proxies and the plain pair table (the
  isotropic ADP restraint's pairs) when the atoms have moved more than
  the manager's effective buffer since the last rebuild. The rebuild here
  uses NONBONDED_BUFFER, cctbx's default, so the lists and the restraint
  count that normalises the geometry term are the production ones at
  these sites; the effective buffer is then set to NO_REBUILD, so no
  later evaluation rebuilds them, whatever the move. The buffer is a
  margin on the pair distance, so the lists are complete while every atom
  is within half of it (COVERAGE) of these sites. The ADP
  restraint's own distance filter is switched off by the caller
  (FROZEN_SPHERE), so its pairs are the table.

  Parameters
  ----------
  grm : cctbx.geometry_restraints.manager.manager
  xrs : cctbx.xray.structure
  """
  grm.nonbonded_buffer = NONBONDED_BUFFER
  grm.effective_nonbonded_buffer = -1.0
  grm.pair_proxies(sites_cart=xrs.sites_cart())
  grm.effective_nonbonded_buffer = NO_REBUILD


# -------------------------------------------------------------- matrices

def jacobian(calc, q_atoms):
  """Real Jacobian of the data residual with occupancy columns.

  As restrained_trials.jacobian: Jx[h, 3i + a] = Re(dF_i/dx_a e^{-i phi}),
  Ju[h, i] = Re(dF_i/du_iso e^{-i phi}), both times k_model, plus
  Jq[h, k] = Re(F_1j e^{-i phi}) for the k-th atom j of q_atoms, with
  F_1j the unit-occupancy contribution of atom j (finite at q = 0).

  Parameters
  ----------
  calc : stage2.atom_blocks.atom_block_calculator
  q_atoms : sequence of int
    The atoms carrying an occupancy variable, in column order.

  Returns
  -------
  Jx : numpy.ndarray, shape (n_refl, 3 n_atoms)
  Ju : numpy.ndarray, shape (n_refl, n_atoms)
  Jq : numpy.ndarray, shape (n_refl, len(q_atoms))
  err : float
    The relative error of sum_j F_j against k_model F_calc.
  """
  xrs = calc.xrs
  n = xrs.scatterers().size(); m = len(calc.indices)
  column = {}
  for k, j in enumerate(q_atoms):
    column[j] = k
  Jx = np.empty((m, 3 * n)); Ju = np.empty((m, n))
  Jq = np.zeros((m, len(q_atoms)))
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
    F1 = np.zeros(m, dtype=complex)
    dF1dx = np.zeros((3, m), dtype=complex)
    env = f0 * np.exp(-b * calc.s2 / 4) * calc.k_total
    for R, t in calc.ops:
      alpha = 2 * np.pi * (calc.H @ (R @ xf + t))
      G = env * np.exp(1j * alpha)
      Sm = ((calc.H @ R) @ calc.Fm).T
      F1 += G
      dF1dx += 2j * np.pi * Sm * G
    Jx[:, 3 * i:3 * i + 3] = (q * dF1dx * calc.phase).real.T
    Ju[:, i] = ((-calc.s2 / 4) * q * F1 * EIGHT_PI_SQ * calc.phase).real
    if i in column:
      Jq[:, column[i]] = (F1 * calc.phase).real
    Fsum += q * F1
  ref = calc.k_total * np.array(calc.fmodel.f_calc().data())
  err = np.linalg.norm(Fsum - ref) / np.linalg.norm(ref)
  return Jx, Ju, Jq, err


class matrices(object):
  """Gauss-Newton matrices at the current structure of a target object:
  stage 4's geometry, data and ADP restraint parts and the occupancy
  parts reduced to the variables.

  Parameters
  ----------
  calc : target
  log : file-like
    The one-time consistency checks are printed here.
  """

  def __init__(self, calc, log=sys.stdout):
    self.calc = calc
    self.log = log
    self.checked = False

  def build(self, need_full):
    """Assemble the matrices. When the target carries a trace, the build
    is counted and timed there (n_matrix, matrix_time).

    Parameters
    ----------
    need_full : bool
      Also build the full data x-x, x-u and u-u matrices (the occupancy
      parts are always full; they are small).

    Returns
    -------
    dict
      Hg, N_r (geometry, normalised); Hx_blocks (n, 3, 3), Hxu_blocks
      (n, 3), Hu_diag (n) and with need_full Hx, Hxu, Hu (data, weights
      w gn, exact phase); Ha, N_a (ADP restraint pairs, normalised);
      Hq (n_vars, n_vars), Hxq (3n, n_vars), Huq (n, n_vars): the full
      data blocks reduced by P; Hxq_atom, Huq_atom: the within-atom
      entries only, an atom with its own unit-occupancy column, placed
      at its variable; sum_err: the structure-factor consistency error.
    """
    t0 = time.time()
    c = self.calc; var = c.var
    xrs = c.fmodel.xray_structure
    n = c.n; uc = xrs.unit_cell()
    sites = c.sites()
    Hg, gg = RT.geometry_matrix(c.rm.geometry, sites, uc, n)
    e = c.rm.energies_sites(sites_cart=xrs.sites_cart(), compute_gradients=True)
    N_r = e.number_of_restraints
    Hg /= N_r; gg /= N_r
    ab = AB.atom_block_calculator(c.fmodel, alpha_beta=c.alpha_beta)
    Jx, Ju, Jq, err = jacobian(ab, var.q_atoms)
    wgn = ab.w * ab.gn
    out = dict(Hg=Hg, N_r=N_r, sum_err=err)
    Wx = wgn[:, None] * Jx
    Wu = wgn[:, None] * Ju
    Wq = wgn[:, None] * Jq
    out["Hx_blocks"] = np.einsum("hia,hib->iab", Jx.reshape(-1, n, 3),
                                 Wx.reshape(-1, n, 3))
    out["Hu_diag"] = np.einsum("hi,hi->i", Ju, Wu)
    out["Hxu_blocks"] = np.einsum("hia,hi->ia", Jx.reshape(-1, n, 3), Wu)
    if need_full:
      out["Hx"] = Jx.T @ Wx
      out["Hu"] = Ju.T @ Wu
      out["Hxu"] = Jx.T @ Wu
    # occupancy parts: reduced by P before any block is defined
    Pq = var.Pq
    out["Hq"] = Pq.T @ (Jq.T @ Wq) @ Pq
    out["Hxq"] = (Jx.T @ Wq) @ Pq
    out["Huq"] = (Ju.T @ Wq) @ Pq
    Hxq_atom = np.zeros((3 * n, var.n_vars))
    Huq_atom = np.zeros((n, var.n_vars))
    for k, i in enumerate(var.q_atoms):
      v = var.variable_of[i]
      Hxq_atom[3 * i:3 * i + 3, v] = Jx[:, 3 * i:3 * i + 3].T @ Wq[:, k]
      Huq_atom[i, v] = Ju[:, i] @ Wq[:, k]
    out["Hxq_atom"] = Hxq_atom
    out["Huq_atom"] = Huq_atom
    u = c.u()
    pairs = ADP.pair_list(c.rm.geometry, xrs, c.adp_params.sphere_radius)
    fa, ga, Ha_ex, Ha, _ = ADP.assemble_adp(
      pairs, u, c.adp_params.distance_power, c.adp_params.average_power)
    ea = c.rm.energies_adp_iso(
      xray_structure=xrs, parameters=c.adp_params, use_u_local_only=False,
      use_hd=False, compute_gradients=True)
    N_a = ea.number_of_restraints
    out["Ha"] = Ha / N_a; out["N_a"] = N_a
    if not self.checked:
      g_ref = np.array(e.gradients.as_double())
      rel_g = np.linalg.norm(gg - g_ref) / np.linalg.norm(g_ref)
      ga_ref = np.array(ea.gradients)
      rel_a = np.linalg.norm(ga / N_a - ga_ref)
      if np.linalg.norm(ga_ref) > 0:      # zero when all B are equal
        rel_a /= np.linalg.norm(ga_ref)
      print("    check: geometry gradient (assembled/cctbx) rel. diff %.1e, "
            "N_r %d; ADP restraint gradient rel. diff %.1e, pairs %d, cctbx "
            "count %d; sum_j F_j vs k_model F_calc rel. %.1e" % (
              rel_g, N_r, rel_a, len(pairs), N_a, err), file=self.log)
      assert rel_g < 1e-6, rel_g
      assert err < 1e-3, err
      self.checked = True
    if c.trace is not None:
      c.trace.n_matrix += 1
      c.trace.matrix_time += time.time() - t0
    return out


def q_mask(var, level):
  """Mask of the reduced q-q block for a coupling level.

  Parameters
  ----------
  var : occupancy_variables
  level : str
    "full", "group" (block-diagonal over the constraint groups, every
    other variable diagonal) or "diag".

  Returns
  -------
  numpy.ndarray, shape (n_vars, n_vars)
  """
  nv = var.n_vars
  if level == "full":
    return np.ones((nv, nv))
  if level == "diag":
    return np.eye(nv)
  if level == "group":
    M = np.eye(nv)
    for grp in var.group_vars:
      M[np.ix_(grp, grp)] = 1
    return M
  raise ValueError("unknown q-q coupling level %r" % level)


def conformer_mask(var):
  """Mask with a one at (i, v) for every atom i of variable v.

  Parameters
  ----------
  var : occupancy_variables

  Returns
  -------
  numpy.ndarray, shape (n_atoms, n_vars)
  """
  M = np.zeros((var.n_atoms, var.n_vars))
  for v, atoms in enumerate(var.members):
    M[atoms, v] = 1
  return M


def coupling(full, atom, mask, level):
  """One mixed block (x-q or u-q) at a coupling level.

  Parameters
  ----------
  full : numpy.ndarray
    The full reduced block.
  atom : numpy.ndarray
    The within-atom entries placed at the variables (matrices.build).
  mask : numpy.ndarray
    The conformer mask with the rows of full.
  level : str
    "full", "conformer" (full masked), "atom" or "none".

  Returns
  -------
  numpy.ndarray, the shape of full
  """
  if level == "full":
    return full
  if level == "conformer":
    return full * mask
  if level == "atom":
    return atom
  if level == "none":
    return np.zeros_like(full)
  raise ValueError("unknown mixed coupling level %r" % level)


def data_matrix(mats, var, full, qq="full", xq="full", uq="full"):
  """The data Gauss-Newton approximation in (sites | u | q), unweighted.

  Parameters
  ----------
  mats : dict
    matrices.build output (with the full x-u parts when full is set).
  var : occupancy_variables
  full : bool
    The x-u part full, else stage 4's per-atom blocks.
  qq : str
    The q-q level, see q_mask.
  xq, uq : str
    The x-q and u-q levels, see coupling.

  Returns
  -------
  numpy.ndarray, shape (4 n_atoms + n_vars,) squared, symmetric
  """
  n = var.n_atoms; nv = var.n_vars
  N = 4 * n + nv
  D = np.zeros((N, N))
  if full:
    D[:3 * n, :3 * n] = mats["Hx"]
    D[:3 * n, 3 * n:4 * n] = mats["Hxu"]
    D[3 * n:4 * n, 3 * n:4 * n] = mats["Hu"]
  else:
    D[:3 * n, :3 * n] = RT.block_diag(mats["Hx_blocks"])
    for i in range(n):
      D[3 * i:3 * i + 3, 3 * n + i] = mats["Hxu_blocks"][i]
    D[3 * n:4 * n, 3 * n:4 * n] = np.diag(mats["Hu_diag"])
  mask = conformer_mask(var)
  D[4 * n:, 4 * n:] = mats["Hq"] * q_mask(var, qq)
  D[:3 * n, 4 * n:] = coupling(mats["Hxq"], mats["Hxq_atom"],
                               np.repeat(mask, 3, axis=0), xq)
  D[3 * n:4 * n, 4 * n:] = coupling(mats["Huq"], mats["Huq_atom"], mask, uq)
  upper = np.triu(D, 1)
  return np.diag(np.diag(D)) + upper + upper.T


def joint_matrix(mats, wx, w_adp, Hal, var, full, qq="full", xq="full",
                 uq="full"):
  """Restraints + wx * data + w_adp * ADP restraint pairs + constraint
  Hessian, in block order (sites | u | q).

  Parameters
  ----------
  mats : dict
    matrices.build output.
  wx, w_adp : float
  Hal : numpy.ndarray, shape (n_vars, n_vars)
    The augmented Lagrangian's Hessian (occ_groups.augmented_lagrangian
    .hessian), added whatever the data coupling levels.
  var : occupancy_variables
  full, qq, xq, uq
    As data_matrix.

  Returns
  -------
  numpy.ndarray, shape (4 n_atoms + n_vars,) squared, symmetric
  """
  return joint_from_data(mats, wx, w_adp, Hal, var,
                         data_matrix(mats, var, full, qq, xq, uq))


def joint_from_data(mats, wx, w_adp, Hal, var, D):
  """Restraints + wx * D + w_adp * ADP restraint pairs + constraint
  Hessian for a data matrix D of any form, in block order (sites | u | q).

  Parameters
  ----------
  mats : dict
    matrices.build output.
  wx, w_adp : float
  Hal : numpy.ndarray, shape (n_vars, n_vars)
  var : occupancy_variables
  D : numpy.ndarray
    The unweighted data matrix, shape (4 n_atoms + n_vars,) squared; not
    modified.

  Returns
  -------
  numpy.ndarray, the shape of D
  """
  n = var.n_atoms
  A = wx * D
  A[:3 * n, :3 * n] += mats["Hg"]
  A[3 * n:4 * n, 3 * n:4 * n] += w_adp * mats["Ha"]
  A[4 * n:, 4 * n:] += Hal
  return A


# ------------------------------------------------------------ partition

def partition_sets(var):
  """The variable sets of the principal-block partition.

  One set per constraint group (the atoms of all its conformers with the
  group's variables), one per water (the atom with its variable), one
  per remaining atom (no variable). Every atom and every variable is in
  exactly one set.

  Parameters
  ----------
  var : occupancy_variables

  Returns
  -------
  list of (list of int, list of int)
    (atoms, variables) per set.
  """
  sets = []
  in_group = set()
  for grp in var.group_vars:
    atoms = []
    for v in grp:
      in_group.add(v)
      for i in var.members[v]:
        if i not in atoms:
          atoms.append(i)
    sets.append((sorted(atoms), list(grp)))
  for v, atoms in enumerate(var.members):
    if v not in in_group:
      sets.append((list(atoms), [v]))
  assigned = set()
  for atoms, vs in sets:
    assigned.update(atoms)
  for i in range(var.n_atoms):
    if i not in assigned:
      sets.append(([i], []))
  return sets


def partition_indices(sets, n):
  """The index sets in (sites | u | q) of partition_sets' output.

  Parameters
  ----------
  sets : list of (list of int, list of int)
  n : int
    The number of atoms.

  Returns
  -------
  list of list of int
  """
  out = []
  for atoms, vs in sets:
    rows = []
    for i in atoms:
      rows += [3 * i, 3 * i + 1, 3 * i + 2, 3 * n + i]
    rows += [4 * n + k for k in vs]
    out.append(rows)
  return out


def partition_matrix(mats, var):
  """The block-diagonal partition of the full data Gauss-Newton matrix
  over partition_sets: a direct sum of principal submatrices, positive
  semidefinite by construction, with the x-q and u-q coupling kept inside
  each group and each water. It can remain singular, but it need not keep
  the null directions of the full matrix that cancel across the blocks.
  The restraint and constraint matrices are added unpartitioned by
  joint_from_data.

  Parameters
  ----------
  mats : dict
    matrices.build output with the full x-u parts.
  var : occupancy_variables

  Returns
  -------
  numpy.ndarray, shape (4 n_atoms + n_vars,) squared
  """
  D = data_matrix(mats, var, full=True)
  return JS.apply_partition(
    D, partition_indices(partition_sets(var), var.n_atoms))


def form_names():
  """The names data_form accepts.

  Returns
  -------
  list of str
    "full", "partition" and "<xu>/<qq>/<mixed>" with xu in full | blocks,
    qq in Q_LEVELS and mixed (both x-q and u-q) in COUPLING_LEVELS.
  """
  names = ["full", "partition"]
  for xu in ("full", "blocks"):
    for qq in Q_LEVELS:
      for mixed in COUPLING_LEVELS:
        names.append("%s/%s/%s" % (xu, qq, mixed))
  return names


def form_needs_full(name):
  """Whether a form needs the full x-u data matrices of matrices.build.

  Parameters
  ----------
  name : str

  Returns
  -------
  bool
  """
  return name in ("full", "partition") or name.startswith("full/")


def data_form(mats, var, name):
  """The unweighted data matrix of a named form.

  Parameters
  ----------
  mats : dict
    matrices.build output (with the full x-u parts when form_needs_full).
  var : occupancy_variables
  name : str
    See form_names.

  Returns
  -------
  numpy.ndarray, shape (4 n_atoms + n_vars,) squared
  """
  if name == "full":
    return data_matrix(mats, var, full=True)
  if name == "partition":
    return partition_matrix(mats, var)
  xu, qq, mixed = name.split("/")
  assert xu in ("full", "blocks"), name
  return data_matrix(mats, var, full=(xu == "full"), qq=qq, xq=mixed,
                     uq=mixed)


# ---------------------------------------------------- shifts and blocks

def shift_limits(n, n_vars):
  """The largest shift per variable in one trial (section 3.3 of the
  plan), also the characteristic shift of the inner measure.

  Parameters
  ----------
  n, n_vars : int

  Returns
  -------
  numpy.ndarray, length 4 n + n_vars
    CLIP_X per coordinate, CLIP_U per u_iso, CLIP_Q per variable.
  """
  return np.concatenate([np.full(3 * n, CLIP_X), np.full(n, CLIP_U),
                         np.full(n_vars, CLIP_Q)])


def joint_shift_projector(xrs, n_vars):
  """Stage 4's origin-shift projector on (sites | u) extended by zero
  occupancy components: the allowed origin shifts act on the coordinate
  block only.

  Parameters
  ----------
  xrs : cctbx.xray.structure
  n_vars : int

  Returns
  -------
  callable
    On vectors of length 4 n_atoms + n_vars.
  """
  p4 = RT.shift_projector(xrs, joint=True)
  n4 = 4 * xrs.scatterers().size()
  def proj(v):
    out = np.array(v, dtype=float)
    out[:n4] = p4(out[:n4])
    return out
  return proj


def block_projector(proj, indices, size):
  """The projector restricted to a block: the block vector is embedded
  with zeros elsewhere, projected and read back.

  Parameters
  ----------
  proj : callable
    joint_shift_projector output.
  indices : sequence of int
  size : int
    4 n_atoms + n_vars.

  Returns
  -------
  callable
  """
  idx = np.array(indices, dtype=int)
  def p(v):
    full = np.zeros(size)
    full[idx] = v
    return proj(full)[idx]
  return p


def block_indices(block, n, n_vars):
  """The indices of a schedule block in (sites | u | q).

  Parameters
  ----------
  block : str
    "x", "u", "q", "xu" or "xuq".
  n, n_vars : int

  Returns
  -------
  list of int
  """
  ranges = dict(x=(0, 3 * n), u=(3 * n, 4 * n),
                q=(4 * n, 4 * n + n_vars), xu=(0, 4 * n),
                xuq=(0, 4 * n + n_vars))
  lo, hi = ranges[block]
  return list(range(lo, hi))


class block_calculator(object):
  """A target restricted to a subset of its variables, the others held
  at their current values: the calculator a schedule block hands to a
  solver. Evaluations go to the inner target and its trace.

  Parameters
  ----------
  inner : target
  indices : sequence of int
    The block's variables in the inner x.

  Attributes
  ----------
  x, lower_bound, upper_bound : flex.double
    The block's values and box.
  bound_flags : flex.int
  """

  def __init__(self, inner, indices):
    self.inner = inner
    self.idx = np.array(indices, dtype=int)
    self.lower_bound = flex.double(np.array(inner.lower_bound)[self.idx])
    self.upper_bound = flex.double(np.array(inner.upper_bound)[self.idx])
    self.bound_flags = flex.int(len(self.idx), 2)
    self.x = flex.double(np.array(inner.x)[self.idx])

  def update(self, x):
    """Set the block and evaluate the inner target.

    Parameters
    ----------
    x : flex.double
    """
    self.x = x
    full = np.array(self.inner.x)
    full[self.idx] = np.array(x)
    self.inner.update(flex.double(full))

  def target(self):
    """The inner target.

    Returns
    -------
    float
    """
    return self.inner.target()

  def gradients(self):
    """The inner gradient on the block.

    Returns
    -------
    flex.double
    """
    return flex.double(np.array(self.inner.gradients())[self.idx])

  def snapshot(self):
    """The inner target's snapshot.

    Returns
    -------
    dict
      target.snapshot() output.
    """
    return self.inner.snapshot()

  def restore(self, snap):
    """Restore the inner target and re-read the block.

    Parameters
    ----------
    snap : dict
    """
    self.inner.restore(snap)
    self.x = flex.double(np.array(self.inner.x)[self.idx])


# -------------------------------------------------------------- measures

def inner_measures(calc):
  """The inner stopping measure per block of the augmented gradient.

  Parameters
  ----------
  calc : target

  Returns
  -------
  dict
    "x", "u", "q" : float (joint_solvers.inner_measure).
  """
  n, nv = calc.n, calc.var.n_vars
  x = np.array(calc.x); g = np.array(calc.gradients())
  lo = np.array(calc.lower_bound); up = np.array(calc.upper_bound)
  limits = shift_limits(n, nv)
  out = {}
  for block in ("x", "u", "q"):
    idx = block_indices(block, n, nv)
    out[block] = JS.inner_measure(x[idx], g[idx], lo[idx], up[idx],
                                  limits[idx])
  return out


def outer_measures(calc):
  """The outer measures at the current point: group feasibility and the
  constrained stationarity of the physical occupancy gradient, with the
  box-projected site and u measures of the physical objective.

  Parameters
  ----------
  calc : target

  Returns
  -------
  dict
    residual_max, q_stationarity, x_measure, u_measure : float.
  """
  n, nv = calc.n, calc.var.n_vars
  g = calc.physical_gradient()
  x = np.array(calc.x)
  lo = np.array(calc.lower_bound); up = np.array(calc.upper_bound)
  limits = shift_limits(n, nv)
  out = {}
  for block, key in (("x", "x_measure"), ("u", "u_measure")):
    idx = block_indices(block, n, nv)
    out[key] = JS.inner_measure(x[idx], g[idx], lo[idx], up[idx],
                                limits[idx])
  q = JS.outer_measure(calc.q(), g[4 * n:], calc.al, calc.var.lower,
                       calc.var.upper)
  out["residual_max"] = q["residual_max"]
  out["q_stationarity"] = q["stationarity"]
  return out


def outer_converged(m):
  """Whether the outer measures pass the stated tolerances.

  Parameters
  ----------
  m : dict
    outer_measures output.

  Returns
  -------
  bool
  """
  return (m["residual_max"] < FEASIBILITY_TOL and
          m["q_stationarity"] < OUTER_TOL and
          m["x_measure"] < INNER_TOL and m["u_measure"] < INNER_TOL)


def final_repair(calc):
  """The final projection of the occupancy variables onto box and group
  sums (occ_groups.project), a separate step after the inner solves:
  the target and the outer measures are recomputed and reported next to
  the pre-repair values, so that the repair conceals no unconverged run.

  Parameters
  ----------
  calc : target

  Returns
  -------
  dict
    before, after : dict, outer_measures plus t_phys and t;
    correction : float, the largest change of a variable; taus : list of
    float, the shift per group.
  """
  before = outer_measures(calc)
  before["t_phys"] = calc.t_phys; before["t"] = calc.t
  q = calc.q()
  q_new, info = OG.project(q, calc.var.group_vars, calc.var.lower,
                           calc.var.upper)
  x = np.array(calc.x)
  x[4 * calc.n:] = q_new
  calc.update(flex.double(x))
  after = outer_measures(calc)
  after["t_phys"] = calc.t_phys; after["t"] = calc.t
  return dict(before=before, after=after,
              correction=float(np.abs(q_new - q).max()) if len(q) else 0.0,
              taus=[float(i["tau"]) for i in info])


def ensure_refinement_flags(model):
  """Phenix's weight rule reads the model's refinement flags; stage 4's
  setup sets them and a bare model (the regression fixture) has none.

  Parameters
  ----------
  model : mmtbx.model.manager
  """
  if model.refinement_flags is None:
    rf = mmtbx.refinement.refinement_flags.manager(
      individual_sites=True, individual_adp=True,
      sites_individual=flex.bool(model.size(), True),
      adp_individual_iso=flex.bool(model.size(), True))
    model.set_refinement_flags(flags=rf)


def initial_target(model, fmodel, var, wx, w_adp, log, kappa=KAPPA,
                   trace=None, multipliers=None):
  """The target at the common start with the augmented Lagrangian's
  penalties set from it: mu_0 = kappa tr(K_gg) / m_g with K = wx P^T H P
  of the full reduced q block (occ_groups.initial_mu), lambda = 0; or
  with the multipliers of a checkpoint.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  wx, w_adp : float
  log : file-like
  kappa : float
  trace : restrained_trials.trace or None
    Set on the target before anything is evaluated or built, so that the
    penalty's matrix build and the first evaluations are counted.
  multipliers : (lam, mu) or None
    Given (a checkpoint's), used instead of computing mu_0.

  Returns
  -------
  al : occ_groups.augmented_lagrangian
  calc : target
  """
  n_g = len(var.group_vars)
  al = OG.augmented_lagrangian(var.group_vars, var.n_vars, mu=np.ones(n_g))
  calc = target(model, fmodel, wx, w_adp, var, al)
  calc.trace = trace
  if trace is not None:
    trace.n_eval += 1
    trace.record(target=calc.t)
  if multipliers is not None:
    al.lam = np.array(multipliers[0], dtype=float)
    al.mu = np.array(multipliers[1], dtype=float)
    calc.update(calc.x)
  elif n_g:
    mats = matrices(calc, log).build(need_full=False)
    al.mu = OG.initial_mu(wx * mats["Hq"], var.group_vars, kappa)
    calc.update(calc.x)
  return al, calc


# ------------------------------------------------------ caches and starts

def provenance(fmodel, var, settings=None):
  """What a cached reference or start must match to be used.

  Parameters
  ----------
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  settings : dict or None
    Added to the stored settings.

  Returns
  -------
  dict
    n_atoms, members, group_vars, lower, upper, units, n_reflections,
    n_free, free_hash (sha1 of the free flags), target_name, settings
    (the objective's and solvers' constants).
  """
  flags = fmodel.r_free_flags().data()
  digest = hashlib.sha1(np.array(flags, dtype=np.uint8).tobytes()).hexdigest()
  prov = dict(
    n_atoms=var.n_atoms, members=[list(m) for m in var.members],
    group_vars=[list(g) for g in var.group_vars],
    lower=[float(v) for v in var.lower], upper=[float(v) for v in var.upper],
    units="sites_cart A; B A^2 stored, u_iso internal; q",
    n_reflections=fmodel.f_obs().size(), n_free=flags.count(True),
    free_hash=digest, target_name=fmodel.target_name,
    settings=dict(q_min=OG.Q_MIN, q_max=OG.Q_MAX, kappa=KAPPA,
                  inner_tol=INNER_TOL, outer_tol=OUTER_TOL,
                  feasibility_tol=FEASIBILITY_TOL, max_xyz_shift=MAX_XYZ_SHIFT,
                  b_min=B_MIN, b_max=B_MAX, clip_x=CLIP_X,
                  clip_u_b=CLIP_U * EIGHT_PI_SQ, clip_q=CLIP_Q,
                  q_shake=Q_SHAKE, shake_sites=RT.SHAKE_SITES,
                  shake_b=RT.SHAKE_B, infeasible_seed=INFEASIBLE_SEED,
                  pair_policy="lists rebuilt at construction with cctbx's "
                  "default buffer and held; ADP pairs the plain pair table "
                  "with live weights", nonbonded_buffer=NONBONDED_BUFFER,
                  coverage=COVERAGE, frozen_sphere=FROZEN_SPHERE,
                  reference_rule=REFERENCE_RULE))
  if settings:
    prov["settings"].update(settings)
  return prov


def _json_default(obj):
  """json.dump's conversion of numpy scalars and arrays."""
  if isinstance(obj, np.ndarray):
    return obj.tolist()
  if isinstance(obj, np.integer):
    return int(obj)
  if isinstance(obj, np.bool_):
    return bool(obj)
  return float(obj)


def save_cached(path, key, entry, prov):
  """Store an entry under a key with its provenance.

  Parameters
  ----------
  path : str
    A JSON file holding a dict of key -> {provenance, entry}; created
    or updated.
  key : str
  entry : JSON-serialisable
  prov : dict
    provenance output.
  """
  cache = {}
  if os.path.exists(path):
    with open(path) as f:
      cache = json.load(f)
  cache[key] = dict(provenance=prov, entry=entry)
  with open(path, "w") as f:
    json.dump(cache, f, default=_json_default)


def load_cached(path, key, prov):
  """The entry stored under a key, if its provenance matches.

  Parameters
  ----------
  path, key : str
  prov : dict

  Returns
  -------
  The entry, or None when the file, the key or the provenance does not
  match.
  """
  if not os.path.exists(path):
    return None
  with open(path) as f:
    cache = json.load(f)
  if key not in cache:
    return None
  if cache[key]["provenance"] != json.loads(json.dumps(prov,
                                                      default=_json_default)):
    return None
  return cache[key]["entry"]


def set_structure(model, fmodel, var, sites, u, q):
  """Set sites_cart (A), u_iso (A^2) and the occupancy variables, update
  f_calc, f_mask and all scales: the common initialisation of every
  restored start.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  sites : array-like, shape (n_atoms, 3)
  u : array-like, length n_atoms
  q : array-like, length n_vars
  """
  xrs = fmodel.xray_structure
  xrs.set_sites_cart(flex.vec3_double(
    flex.double(np.asarray(sites, dtype=float).ravel())))
  xrs.set_u_iso(values=flex.double(np.asarray(u, dtype=float)))
  occ = np.array(xrs.scatterers().extract_occupancies())
  xrs.set_occupancies(flex.double(OG.expand(np.asarray(q, dtype=float),
                                            var.members, occ)))
  RT.sync_model(model, fmodel)
  fmodel.update_xray_structure(update_f_calc=True, update_f_mask=True)
  fmodel.update_all_scales(remove_outliers=False, log=null_out())


def current_state(fmodel, var):
  """The current structure as lists.

  Parameters
  ----------
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables

  Returns
  -------
  dict
    sites : list of [x, y, z] in A per atom; b : list of B in A^2 per
    atom; q : list of the occupancy variables.
  """
  xrs = fmodel.xray_structure
  q = OG.reduce_values(np.array(xrs.scatterers().extract_occupancies()),
                       var.members)
  return dict(sites=np.array(xrs.sites_cart()).tolist(),
              b=(np.array(xrs.extract_u_iso_or_u_equiv()) *
                 EIGHT_PI_SQ).tolist(),
              q=q.tolist())


def restore_start(model, fmodel, var, start):
  """Put the structure at a saved start and run the common scale
  initialisation.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  start : dict
    sites, b, q as make_starts saves them.
  """
  set_structure(model, fmodel, var, start["sites"],
                np.array(start["b"]) / EIGHT_PI_SQ, start["q"])


def make_starts(model, fmodel, var, seeds, infeasible_sums=(),
                infeasible_seed=INFEASIBLE_SEED):
  """The saved starts from the current (deposited) structure: the stage-4
  shake of sites and B plus a feasible occupancy perturbation
  (occ_groups.perturb_feasible, amount Q_SHAKE) per seed, and one
  infeasible start per requested group sum (perturb_infeasible) with the
  shake of infeasible_seed. The structure is returned to its state.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  seeds : sequence of int
  infeasible_sums : sequence of float
    Group sums of the infeasible family (3jqh in the plan); needs groups.
  infeasible_seed : int

  Returns
  -------
  list of dict
    seed, family ("feasible" or "infeasible_<sum>"), sum, sites, b, q.
  """
  dep = current_state(fmodel, var)
  q0 = np.array(dep["q"])
  starts = []
  def shaken(seed):
    RT.shake_in_place(model, fmodel, seed)
    return np.random.RandomState(seed)
  def back():
    set_structure(model, fmodel, var, dep["sites"],
                  np.array(dep["b"]) / EIGHT_PI_SQ, dep["q"])
  for seed in seeds:
    rng = shaken(seed)
    q = OG.perturb_feasible(q0, var.group_vars, var.lower, var.upper,
                            Q_SHAKE, rng)
    st = current_state(fmodel, var)
    st.update(seed=seed, family="feasible", sum=1.0, q=q.tolist())
    starts.append(st)
    back()
  for total in infeasible_sums:
    assert var.group_vars, "the infeasible family needs constraint groups"
    rng = shaken(infeasible_seed)
    q = OG.perturb_infeasible(q0, var.group_vars, var.lower, var.upper,
                              Q_SHAKE, total, rng)
    st = current_state(fmodel, var)
    st.update(seed=infeasible_seed, family="infeasible_%g" % total,
              sum=total, q=q.tolist())
    starts.append(st)
    back()
  return starts


def starts_for(model, fmodel, var, seeds, infeasible_sums, path, key, prov):
  """The requested starts from the cache, identified by (seed, family);
  the missing ones are generated and added to the cache.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  seeds : sequence of int
    The feasible starts wanted.
  infeasible_sums : sequence of float
    The infeasible starts wanted (seed INFEASIBLE_SEED).
  path, key : str
    The cache file and the structure's key in it.
  prov : dict
    provenance output; a cache that does not match it is not used.

  Returns
  -------
  list of dict
    make_starts entries in the requested order: the feasible start of
    each seed, then the infeasible start of each sum.
  """
  cached = load_cached(path, key, prov)
  if cached is None:
    cached = []
  wanted = [(seed, "feasible") for seed in seeds]
  wanted += [(INFEASIBLE_SEED, "infeasible_%g" % total)
             for total in infeasible_sums]
  have = {}
  for st in cached:
    have[(st["seed"], st["family"])] = st
  missing_seeds = [seed for seed in seeds if (seed, "feasible") not in have]
  missing_sums = [total for total in infeasible_sums
                  if (INFEASIBLE_SEED, "infeasible_%g" % total) not in have]
  if missing_seeds or missing_sums:
    new = make_starts(model, fmodel, var, missing_seeds, missing_sums)
    cached = cached + new
    save_cached(path, key, cached, prov)
    for st in new:
      have[(st["seed"], st["family"])] = st
  return [have[k] for k in wanted]


# --------------------------------------------------------------- metrics

def q_metrics(q, q_ref, var, tol=1.e-8):
  """Occupancy metrics against the reference.

  Parameters
  ----------
  q, q_ref : numpy.ndarray, length n_vars
  var : occupancy_variables
  tol : float
    A variable within tol of a bound counts as on it.

  Returns
  -------
  dict
    q_rms_water, q_rms_conf : float, RMS differences from the reference
    over the water and the conformer variables (zero when there are
    none); n_at_lower, n_at_upper : int, the bound activity;
    residual_max : float, the largest |sum q - 1| over the groups.
  """
  conf = []
  for grp in var.group_vars:
    conf += list(grp)
  water = [v for v in range(var.n_vars) if v not in conf]
  d = np.asarray(q, dtype=float) - np.asarray(q_ref, dtype=float)
  sums = OG.group_sums(q, var.group_vars)
  return dict(
    q_rms_water=RT.rms(d[water]) if water else 0.0,
    q_rms_conf=RT.rms(d[conf]) if conf else 0.0,
    n_at_lower=int(np.sum(q <= var.lower + tol)),
    n_at_upper=int(np.sum(q >= var.upper - tol)),
    residual_max=float(np.abs(sums - 1.0).max()) if len(sums) else 0.0)


def qb_correlation(dq, db):
  """Pearson correlation of the occupancy and B shifts over the atoms
  carrying a variable; zero when either has no variance.

  Parameters
  ----------
  dq, db : numpy.ndarray, same length

  Returns
  -------
  float
  """
  dq = np.asarray(dq, dtype=float) - np.mean(dq)
  db = np.asarray(db, dtype=float) - np.mean(db)
  nq = math.sqrt(float(dq @ dq)); nb = math.sqrt(float(db @ db))
  if nq == 0.0 or nb == 0.0:
    return 0.0
  return float(dq @ db) / (nq * nb)


# ------------------------------------------------------------- reference

def lbfgsb_block(calc, block, budget, factr=None, tol=None):
  """L-BFGS-B on one block of the target within an evaluation budget;
  converged means the inner measure of the block afterwards, never the
  line search's stop. With tol the run also stops at a new best point
  whose inner measure is below it, the stop the matrix solvers use.

  Parameters
  ----------
  calc : target
  block : str
    See block_indices.
  budget : int
    joint_solvers.run_lbfgsb's evaluation budget.
  factr : float or None
    joint_solvers.run_lbfgsb's stopping parameter.
  tol : float or None
    The inner tolerance to stop at; the core's own stops (the relative
    reduction of the target, its projected gradient) are then moved to
    the noise floor so that the measure decides. None for the core's
    rule alone.

  Returns
  -------
  dict
    block; status "lbfgsb" (the solver); stop, task, error, n_calls :
    run_lbfgsb's status, task string, error and evaluations; measure :
    float; converged : bool.
  """
  n, nv = calc.n, calc.var.n_vars
  idx = block_indices(block, n, nv)
  bc = block_calculator(calc, idx)
  limits = shift_limits(n, nv)[idx]
  if tol is None:
    res = JS.run_lbfgsb(bc, budget, factr=factr)
  else:
    res = JS.run_lbfgsb(bc, budget, factr=10.0 if factr is None else factr,
                        pgtol=0.0, limits=limits, tol=tol)
  m = JS.inner_measure(np.array(bc.x), np.array(bc.gradients()),
                       np.array(bc.lower_bound), np.array(bc.upper_bound),
                       limits)
  return dict(block=block, status="lbfgsb", stop=res["status"],
              task=res["task"], error=res["error"], n_calls=res["n_calls"],
              measure=m, converged=bool(m < INNER_TOL))


def reference_status(before, after):
  """The reference's status from the outer measures before and after the
  final repair: converged only when both pass outer_converged.

  Parameters
  ----------
  before, after : dict
    outer_measures output.

  Returns
  -------
  status : str
    "converged" or "nonconverged".
  reason : str or None
    Which test failed.
  """
  if not outer_converged(before):
    return "nonconverged", "measures before the repair outside tolerance"
  if not outer_converged(after):
    return "nonconverged", "measures after the repair outside tolerance"
  return "converged", None


def reference_solve(model, fmodel, var, log,
                    max_macro_cycles=REF_MACRO_CYCLES_MAX,
                    lbfgs_iterations=LBFGS_ITERATIONS,
                    polish_cycles=REF_POLISH_CYCLES, kappa=KAPPA):
  """The reference solution: from the current model, with Phenix's
  weights estimated once there and held fixed (the estimate is
  randomised and the objective must not move between macro-cycles),
  macro-cycles of the baseline's L-BFGS-B passes over the x, u and q
  blocks of the augmented target, each followed, while the outer test
  fails, by a polish of joint damped Gauss-Newton cycles with the full
  matrix (the x-u-q coupling that the block passes crawl along); the
  multiplier update of occ_groups, the scales and alpha, beta between
  the macro-cycles; until the outer measures pass at a point within
  COVERAGE of the sites the macro-cycle's pair lists were built at (so
  that the objective tested is the production one there) and pass again
  after a trial repair, which is then the final repair (REFERENCE_RULE);
  a macro-cycle whose repair moves the measures outside tolerance is
  undone and followed by another. Not ground truth: a stationary point of
  the fixed objective, certified by the gradient tests, not by the
  matrix.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  log : file-like
  max_macro_cycles : int
    The budget; a solve that reaches it is reported nonconverged.
  lbfgs_iterations : int
    Per block and macro-cycle.
  polish_cycles : int
    Damped Gauss-Newton cycles per macro-cycle; zero for the block passes
    alone.
  kappa : float

  Returns
  -------
  dict
    status "converged" | "nonconverged" (reference_status: the measures
    before and after the repair); reason : str or None; macro_cycles,
    n_eval : int; wx, wxu : the fixed weights; history : one dict per
    macro-cycle (n_eval, r_work, the outer measures, the polish status,
    pair_beyond_coverage, within_coverage, repair_ok: None when no repair
    was tried, else whether the repaired measures passed);
    polish_counts : joint_solvers.diagnostics counts; measures_before,
    measures_after : outer_measures plus t_phys and t, before and after
    the repair; correction : float; sites, b (A^2), q, lam, mu : lists;
    r_work, r_free : float.
  """
  ensure_refinement_flags(model)
  xrs = fmodel.xray_structure
  n, nv = var.n_atoms, var.n_vars
  al = None
  c_prev = np.zeros(len(var.group_vars))
  n_eval = 0; n_mc = 0
  wx, wxu = RT.phenix_weights(model, fmodel)
  w_adp = wx / wxu
  state = {}; diag = JS.diagnostics(); history = []
  proj = joint_shift_projector(xrs, nv); limits = shift_limits(n, nv)
  repair = None
  for mc in range(max_macro_cycles):
    n_mc = mc + 1
    if al is None:
      al, calc = initial_target(model, fmodel, var, wx, w_adp, log, kappa)
    else:
      calc = target(model, fmodel, wx, w_adp, var, al)
    for block in ("x", "u", "q"):
      lbfgsb_block(calc, block, lbfgs_iterations)
    m = outer_measures(calc)
    polish = None
    if polish_cycles and not outer_converged(m):
      mb = matrices(calc, log)
      def build():
        mats = mb.build(need_full=True)
        return joint_from_data(mats, wx, w_adp, al.hessian(calc.q()), var,
                               data_form(mats, var, "full"))
      polish = JS.damped_cycles(calc, build, limits, proj, state, diag,
                                polish_cycles, 10 ** 9)
      m = outer_measures(calc)
    n_eval += calc.n_eval
    within = calc.max_displacement() <= COVERAGE
    repair_ok = None
    if outer_converged(m) and within:
      snap = calc.snapshot()
      repair = final_repair(calc)
      n_eval += 1
      repair_ok = outer_converged(repair["after"])
      if not repair_ok:
        calc.restore(snap)
        repair = None
    row = dict(mc=n_mc, n_eval=n_eval, r_work=fmodel.r_work(),
               polish=None if polish is None else polish["status"],
               pair_beyond_coverage=calc.beyond_coverage,
               within_coverage=within, repair_ok=repair_ok)
    row.update(m)
    history.append(row)
    print("  reference mc %d: n_eval %d r_work %.4f x %.1e u %.1e q %.1e "
          "c %.1e%s%s%s" % (n_mc, n_eval, fmodel.r_work(), m["x_measure"],
                            m["u_measure"], m["q_stationarity"],
                            m["residual_max"], "" if polish is None else
                            " polish %s (%d accepted)" % (
                              polish["status"], polish["n_accepted"]),
                            "" if within else "; moved beyond the coverage",
                            "" if repair_ok is None else
                            "; repair %s" % ("kept" if repair_ok else
                                             "undone, outside tolerance")),
          file=log, flush=True)
    if repair_ok:
      break
    if mc + 1 < max_macro_cycles:
      c_prev = al.update(calc.q(), c_prev)
      RT.sync_model(model, fmodel)
      fmodel.update_all_scales(remove_outliers=False, log=null_out())
  if repair is None:
    repair = final_repair(calc)
    n_eval += 1
  RT.sync_model(model, fmodel)
  status, reason = reference_status(repair["before"], repair["after"])
  if status == "converged" and not history[-1]["within_coverage"]:
    status, reason = "nonconverged", ("budget of %d macro-cycles: the point "
                                      "moved beyond the coverage radius" %
                                      max_macro_cycles)
  elif status != "converged" and not outer_converged(repair["before"]):
    reason = "budget of %d macro-cycles: %s" % (max_macro_cycles, reason)
  out = dict(status=status, reason=reason, macro_cycles=n_mc, n_eval=n_eval,
             wx=wx, wxu=wxu, history=history, polish_counts=diag.counts,
             measures_before=repair["before"], measures_after=repair["after"],
             correction=repair["correction"], r_work=fmodel.r_work(),
             r_free=fmodel.r_free(), lam=al.lam.tolist(), mu=al.mu.tolist())
  out.update(current_state(fmodel, var))
  return out


def reference_provenance(fmodel, var, pdb, mtz,
                         max_macro_cycles=REF_MACRO_CYCLES_MAX):
  """The provenance of a reference: the structure's with the files and
  the reference protocol's budgets (ref_macro_cycles_max is the budget
  actually given to reference_solve, so a cached entry is reused only
  under the same budget).

  Parameters
  ----------
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  pdb, mtz : str
  max_macro_cycles : int

  Returns
  -------
  dict
  """
  return provenance(fmodel, var, dict(
    pdb=pdb, mtz=mtz, lbfgs_iterations=LBFGS_ITERATIONS,
    ref_polish_cycles=REF_POLISH_CYCLES,
    ref_macro_cycles_max=max_macro_cycles))


def reference(name, pdb, mtz, log, path,
              max_macro_cycles=REF_MACRO_CYCLES_MAX):
  """The cached reference of a structure, computed when the cache has no
  entry whose provenance matches.

  Parameters
  ----------
  name, pdb, mtz : str
    A small_set.CASES entry.
  log : file-like
  path : str
    The cache file.
  max_macro_cycles : int
    The macro-cycle budget of reference_solve, part of the provenance.

  Returns
  -------
  ref : dict
    reference_solve output. A nonconverged entry is returned with its
    status and reported; run_cell then records the status and leaves the
    metrics against the reference out.
  prov : dict
  """
  model, fmodel = RT.setup(name, pdb, mtz)
  var = occupancy_variables(model)
  prov = reference_provenance(fmodel, var, pdb, mtz, max_macro_cycles)
  ref = load_cached(path, name, prov)
  if ref is None:
    print("  %s: computing the reference" % name, file=log, flush=True)
    ref = reference_solve(model, fmodel, var, log,
                          max_macro_cycles=max_macro_cycles)
    save_cached(path, name, ref, prov)
  if ref["status"] != "converged":
    print("  %s: the reference is NOT converged (%d macro-cycles; %s): the "
          "cells run without the metrics against the reference" % (
            name, ref["macro_cycles"], ref["reason"]), file=log, flush=True)
  return ref, prov


def blank_reference_metrics(row):
  """Remove the metrics against the reference from a trace row (a
  reference that is not converged must not be compared with).

  Parameters
  ----------
  row : dict
    A trace row or macro-cycle row; its REFERENCE_KEYS are set to None.
  """
  for key in REFERENCE_KEYS:
    if key in row:
      row[key] = None


def _fmt(value, spec):
  """A number or "-" for None."""
  return "-" if value is None else spec % value


# ------------------------------------------------------------------ cells

def solver_for(cell, block):
  """The solver of a block: cell["solver"] is one name for every block
  or a dict block -> name.

  Parameters
  ----------
  cell : dict
  block : str

  Returns
  -------
  str
  """
  solver = cell["solver"]
  if isinstance(solver, dict):
    return solver[block]
  return solver


def run_protocol(budget, macro_cycles=MACRO_CYCLES, cycles=CYCLES,
                 lbfgs_iterations=LBFGS_ITERATIONS, kappa=KAPPA,
                 fixed_weights=True, repair=True, until_converged=False,
                 lbfgs_tol=None, init=None):
  """The protocol record of a run: run_cell's arguments, with its
  defaults. Written into every completed run's result by run_cell and
  into a caught failure's record by main, so that a failed run is
  distinguished from another job's run of the same start and cell under
  another protocol or setup policy.

  Parameters
  ----------
  budget : int
  macro_cycles, cycles, lbfgs_iterations : int
  kappa : float
  fixed_weights, repair, until_converged : bool
  lbfgs_tol : float or None
  init : str or None
    As run_cell.

  Returns
  -------
  dict
    budget, macro_cycles, cycles, lbfgs_iterations, kappa,
    fixed_weights, repair, until_converged, lbfgs_tol, init.
  """
  return dict(budget=budget, macro_cycles=macro_cycles, cycles=cycles,
              lbfgs_iterations=lbfgs_iterations, kappa=kappa,
              fixed_weights=fixed_weights, repair=repair,
              until_converged=until_converged, lbfgs_tol=lbfgs_tol,
              init=init)


def run_cell(model, fmodel, var, cell, start, ref, budget, log,
             macro_cycles=MACRO_CYCLES, cycles=CYCLES,
             lbfgs_iterations=LBFGS_ITERATIONS, kappa=KAPPA,
             fixed_weights=True, repair=True, until_converged=False,
             lbfgs_tol=None, init=None):
  """One cell of the comparison from one saved start.

  Per macro-cycle: the weights (the reference's, so that every cell
  minimises the reference's objective; or Phenix's rule re-estimated per
  macro-cycle for an adaptive run with the matched policy), the target
  (the penalties set at the common start, the multipliers updated by
  occ_groups between macro-cycles, the scales and alpha, beta
  re-estimated), then the blocks of the schedule, each solved on a
  block_calculator by the cell's solver within the remaining budget;
  after the last macro-cycle the outer measures, the final repair and
  the measures again. Every evaluation, rejected trials included, counts
  against the one budget. The run ends after macro_cycles macro-cycles
  or when the pool cannot fund another macro-cycle's target; with
  until_converged it ends earlier under the reference's rule
  (REFERENCE_RULE: outer_converged within the coverage radius before a
  trial repair and again after it, a trial repair that fails undone and
  its evaluation counted), so that macro_cycles and budget censor the
  run. A trial repair that fails when the run stops in that macro-cycle
  is kept as the final repair (the same projection of the same state)
  instead of being undone and recomputed, so that no branch spends more
  than the final repair's one evaluation beyond the pool.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  var : occupancy_variables
  cell : dict
    schedule (SCHEDULES key), solver (SOLVERS name or dict per block),
    form (form_names entry; None for L-BFGS-B only).
  start : dict
    make_starts entry, or a checkpoint (checkpoint_from), whose
    multipliers are then used instead of computing mu_0.
  ref : dict
    reference output. Only a converged reference is compared with: for
    any other status the metrics against it (REFERENCE_KEYS) are None in
    every row and the result carries reference_status and
    reference_valid.
  budget : int
    Evaluations pooled over the whole cell (every macro-cycle and block,
    the initialisation included, which needs INIT_EVALS: a smaller
    budget is a ValueError; the final repair's evaluation is reported in
    n_eval but not budgeted).
  log : file-like
  macro_cycles, cycles, lbfgs_iterations : int
  kappa : float
  fixed_weights : bool
    The reference's wx, wxu throughout (default), or Phenix's rule per
    macro-cycle.
  repair : bool
    Apply the final repair after the last macro-cycle (default); False
    for a prefix whose state becomes a checkpoint.
  until_converged : bool
    Stop under the reference's rule (above); macro_cycles is then the
    limit.
  lbfgs_tol : float or None
    lbfgsb_block's tol: the L-BFGS-B blocks also stop at this inner
    measure, the matrix solvers' stop; None for the core's rule alone.
  init : str or None
    How the caller set model and fmodel up, recorded in the protocol:
    main gives "fresh" (a fresh RT.setup per run, so that the fit at the
    start depends on the start alone); None for a caller's own instances.

  Returns
  -------
  dict
    cell, seed, family, protocol (run_protocol of the arguments), stop
    ("macro_cycles" | "budget" |
    "converged": what ended the run), start (the trace row at the
    start), mc_rows (the stage-4 macro-cycle rows plus q_metrics,
    qb_corr, within_coverage and repair_ok: None when no trial repair
    was made in that macro-cycle), blocks (one status dict per block and
    macro-cycle), n_eval, outer_before (the measures before the repair
    with t_phys and t there), q_before_repair, outer_after, repair
    (correction, taus), final_sites, final_b, final_q, lam, mu,
    diagnostics (counts, rows), state (nu, gamma), reference_status,
    reference_valid; outer_after and repair only when repair was applied
    (repair is None otherwise); the macro-cycle rows carry n_matrix and
    matrix_time (every build of the cell, the penalty's included, from
    the trace) and solve_time, n_matrix_solver (the solvers'
    diagnostics), all cumulative over the cell, and pair_beyond_coverage
    of that macro-cycle's target alone.
  """
  if budget < INIT_EVALS:
    raise ValueError("budget %d: the initialisation alone needs %d "
                     "evaluations" % (budget, INIT_EVALS))
  ensure_refinement_flags(model)
  restore_start(model, fmodel, var, start)
  xrs = fmodel.xray_structure
  n, nv = var.n_atoms, var.n_vars
  valid = ref["status"] == "converged"
  truth = ref if valid else start
  ref_q = np.array(truth["q"])
  tr = RT.trace(fmodel, np.array(truth["sites"]), np.array(truth["b"]),
                S.atom_classes(model))
  start_row = tr.record()
  start_row.update(q_metrics(np.array(start["q"]), ref_q, var))
  if not valid:
    blank_reference_metrics(start_row)
  tr.step = "run"
  q_start = np.array(start["q"]); b_start = np.array(start["b"])
  proj = joint_shift_projector(xrs, nv)
  limits = shift_limits(n, nv)
  state = {}; diag = JS.diagnostics()
  blocks = []; mc_rows = []
  al = None; c_prev = np.zeros(len(var.group_vars))
  outer = None; repaired = None; stop = None; q_before = None
  multipliers = (start["lam"], start["mu"]) if "lam" in start else None
  for mc in range(macro_cycles):
    tr.mc = mc + 1
    if fixed_weights:
      wx, wxu = ref["wx"], ref["wxu"]
    else:
      wx, wxu = RT.phenix_weights(model, fmodel)
    w_adp = wx / wxu
    if al is None:
      al, calc = initial_target(model, fmodel, var, wx, w_adp, log, kappa,
                                trace=tr, multipliers=multipliers)
    else:
      calc = target(model, fmodel, wx, w_adp, var, al)
      calc.trace = tr
      tr.n_eval += 1
      tr.record(target=calc.t)
    mb = matrices(calc, log)
    for block in SCHEDULES[cell["schedule"]]:
      remaining = budget - tr.n_eval
      if remaining <= 0:
        blocks.append(dict(mc=mc + 1, block=block, status="budget",
                           n_eval=0))
        break
      tr.step = block
      solver = solver_for(cell, block)
      if solver == "lbfgsb":
        res = lbfgsb_block(calc, block, min(lbfgs_iterations, remaining),
                           tol=lbfgs_tol)
      else:
        idx = block_indices(block, n, nv)
        bc = block_calculator(calc, idx)
        form = cell["form"]
        def build():
          mats = mb.build(need_full=form_needs_full(form))
          A = joint_from_data(mats, wx, w_adp, al.hessian(calc.q()), var,
                              data_form(mats, var, form))
          return A[np.ix_(idx, idx)]
        fn = JS.damped_cycles if solver == "newton" else JS.cg_cycles
        res = fn(bc, build, limits[idx],
                 block_projector(proj, idx, 4 * n + nv), state, diag, cycles,
                 remaining)
        res.update(block=block)
      res.update(mc=mc + 1, solver=solver)
      blocks.append(res)
    outer = outer_measures(calc)
    outer["t_phys"] = calc.t_phys; outer["t"] = calc.t
    q_before = calc.q()
    within = calc.max_displacement() <= COVERAGE
    repair_ok = None
    if until_converged and outer_converged(outer) and within:
      snap = calc.snapshot()
      repaired = final_repair(calc)
      repair_ok = outer_converged(repaired["after"])
    if repair_ok:
      stop = "converged"
    elif mc + 1 == macro_cycles:
      stop = "macro_cycles"
    elif tr.n_eval >= budget:
      stop = "budget"
    if repaired is not None and not repair_ok and (stop is None or
                                                   not repair):
      # a failed trial repair is undone when the run goes on or no final
      # repair is wanted; when the run stops here it stays as the final
      # repair, the same projection of the same state, so that no second
      # evaluation is spent beyond the pool
      calc.restore(snap)
      repaired = None
    if stop is None:
      c_prev = al.update(calc.q(), c_prev)
    elif repair and repaired is None:
      repaired = final_repair(calc)
    RT.sync_model(model, fmodel)
    fmodel.update_all_scales(remove_outliers=False, log=null_out())
    row = tr.record_macro_cycle(model, wx, wxu, w_adp)
    q = calc.q()
    row.update(q_metrics(q, ref_q, var))
    b = np.array(xrs.extract_u_iso_or_u_equiv()) * EIGHT_PI_SQ
    dq_atoms = var.P @ (q - q_start)
    row["qb_corr"] = qb_correlation(dq_atoms[var.q_atoms],
                                    (b - b_start)[var.q_atoms])
    row["lam"] = al.lam.tolist(); row["mu"] = al.mu.tolist()
    row["solve_time"] = diag.counts["solve_time"]
    row["n_matrix_solver"] = diag.counts["matrix"]
    row["pair_beyond_coverage"] = calc.beyond_coverage
    row["within_coverage"] = within; row["repair_ok"] = repair_ok
    if not valid:
      blank_reference_metrics(row)
    mc_rows.append(row)
    print("    mc %d: n_eval %d r_work %.4f r_free %.4f rmsd %s err_B %s "
          "q_rms wat %s conf %s c %.1e matrices %d blocks %s" % (
            mc + 1, tr.n_eval, row["r_work"], row["r_free"],
            _fmt(row["rmsd"], "%.3f"), _fmt(row["err_b"], "%.2f"),
            _fmt(row["q_rms_water"], "%.3f"), _fmt(row["q_rms_conf"], "%.3f"),
            row["residual_max"], row["n_matrix"], " ".join(
              "%s:%s" % (bl["block"], bl["status"]) for bl in blocks
              if bl["mc"] == mc + 1)), file=log, flush=True)
    if stop is not None:
      break
  if not valid:
    for r in tr.rows:
      blank_reference_metrics(r)
  protocol = run_protocol(budget, macro_cycles=macro_cycles, cycles=cycles,
                          lbfgs_iterations=lbfgs_iterations, kappa=kappa,
                          fixed_weights=fixed_weights, repair=repair,
                          until_converged=until_converged,
                          lbfgs_tol=lbfgs_tol, init=init)
  out = dict(cell=cell, seed=start["seed"], family=start["family"],
             protocol=protocol, stop=stop,
             start=start_row, mc_rows=mc_rows, blocks=blocks,
             n_eval=tr.n_eval, outer_before=outer,
             q_before_repair=q_before.tolist(), repair=None,
             lam=al.lam.tolist(), mu=al.mu.tolist(),
             diagnostics=dict(counts=diag.counts, rows=diag.rows),
             state=dict(state), rows=tr.rows,
             reference_status=ref["status"], reference_valid=valid)
  if repaired is not None:
    out["outer_after"] = repaired["after"]
    out["repair"] = dict(correction=repaired["correction"],
                         taus=repaired["taus"])
  final = current_state(fmodel, var)
  out.update(final_sites=final["sites"], final_b=final["b"],
             final_q=final["q"])
  return out


def checkpoint_from(res, start):
  """The state after a prefix cell as a start for the isolated q-solver
  comparison: every q solver is restored to it and gets the same q-only
  budget, so the comparison is on one fixed q subproblem.

  Parameters
  ----------
  res : dict
    run_cell output of the prefix (schedule "xu", repair False).
  start : dict
    The start the prefix ran from (seed, sum).

  Returns
  -------
  dict
    A start with family "checkpoint", the prefix's final sites, b and q,
    its multipliers lam, mu and the prefix cell.
  """
  return dict(seed=start["seed"], family="checkpoint", sum=start["sum"],
              sites=res["final_sites"], b=res["final_b"], q=res["final_q"],
              lam=res["lam"], mu=res["mu"], prefix=res["cell"])


def saved_prefix(records, name, cell_name, start):
  """The saved prefix run of one start among loaded result records, so
  that the q solvers of a later job start from the checkpoint the
  earlier job saved, not from a rerun of the prefix.

  Parameters
  ----------
  records : list of dict
    Result records (main's output files), name and cell_name included.
  name : str
    The structure.
  cell_name : str
    The prefix's cell name.
  start : dict
    The start (seed, family).

  Returns
  -------
  dict
    The record.

  Raises
  ------
  Sorry
    When there is none: no solver is compared from another checkpoint.
  """
  for r in records:
    if (r.get("name") == name and r.get("cell_name") == cell_name and
        r.get("seed") == start["seed"] and
        r.get("family") == start["family"] and "mc_rows" in r):
      return r
  raise Sorry("no saved prefix %s for %s start %d %s" % (
    cell_name, name, start["seed"], start["family"]))


DEFAULT_CELLS = [
  # solvers on the q block after a joint x-u servalcat-style step
  "xu_then_q:serval+lbfgsb:blocks/group/atom",
  "xu_then_q:serval+newton:blocks/group/atom",
  "xu_then_q:serval+serval:blocks/group/atom",
  # schedules, damped Gauss-Newton on the partition
  "joint:newton:partition",
  "xu_then_q:newton:partition",
  "sequential:newton:partition",
  # couplings, joint damped Gauss-Newton
  "joint:newton:full",
  "joint:newton:blocks/group/atom",
  "joint:newton:blocks/group/full",
  "joint:newton:blocks/group/none",
  "joint:newton:blocks/diag/none",
  "joint:newton:full/group/atom",
  # today's path with a q step
  "sequential:lbfgsb:-",
]


def parse_cell(text):
  """A cell from "<schedule>:<solver>:<form>", the solver one name or
  names joined by "+" in the order of the schedule's blocks, the form
  "-" for none.

  Parameters
  ----------
  text : str

  Returns
  -------
  dict
    run_cell's cell.
  """
  schedule, solver, form = text.split(":")
  assert schedule in SCHEDULES, schedule
  names = solver.split("+")
  for name in names:
    assert name in SOLVERS, name
  if len(names) > 1:
    blocks = SCHEDULES[schedule]
    assert len(names) == len(blocks), (names, blocks)
    solver = dict(zip(blocks, names))
  else:
    solver = names[0]
  return dict(schedule=schedule, solver=solver,
              form=None if form == "-" else form)


METRICS = ("r_work", "r_free", "rmsd_c", "err_b", "q_rms_water",
           "q_rms_conf", "residual_max")
FAILED_BLOCK = ("failed", "stalled", "factorisation", "breakdown",
                "degenerate")


def stats(values):
  """mean, min and max of a list, or None when it is empty or has a None
  (a metric against a reference that is not converged).

  Parameters
  ----------
  values : list

  Returns
  -------
  dict or None
  """
  values = list(values)
  if not values or any(v is None for v in values):
    return None
  return dict(mean=float(np.mean(values)), min=float(min(values)),
              max=float(max(values)))


def aggregate(results):
  """One row per structure, cell and start family: the paired runs'
  mean and range of every metric, the failure counts and the solver
  diagnostics. Coordinate, B and q differences are deviations from the
  numerical reference, not errors against a known truth.

  Parameters
  ----------
  results : list of dict
    run_cell outputs with name and cell_name added, or the failure
    records of main.

  Returns
  -------
  list of dict
    name, cell, family, n (completed runs), failed, seeds; for every
    METRICS entry (from the last macro-cycle row, which is recorded after
    the final repair) and for n_eval, matrix_time, solve_time,
    pair_beyond_coverage (summed over the macro-cycles of a run),
    repair_correction, residual_before and q_stationarity_before (the
    outer measures before the repair) a stats dict or None;
    stalled_or_failed_blocks : int; reference_valid : bool or None.
  """
  keys = []
  for r in results:
    key = (r["name"], r["cell_name"], r.get("family", "-"))
    if key not in keys:
      keys.append(key)
  rows = []
  for key in keys:
    same = [r for r in results
            if (r["name"], r["cell_name"], r.get("family", "-")) == key]
    runs = [r for r in same if "mc_rows" in r]
    last = [r["mc_rows"][-1] for r in runs]
    row = dict(name=key[0], cell=key[1], family=key[2], n=len(runs),
               failed=len([r for r in same if "failed" in r]),
               seeds=[r["seed"] for r in runs])
    for m in METRICS:
      row[m] = stats([l[m] for l in last])
    row["n_eval"] = stats([r["n_eval"] for r in runs])
    for m in ("matrix_time", "solve_time"):
      row[m] = stats([l[m] for l in last])
    coverage = []
    for r in runs:
      coverage.append(sum(m["pair_beyond_coverage"] for m in r["mc_rows"]))
    row["pair_beyond_coverage"] = stats(coverage)
    row["repair_correction"] = stats(
      [r["repair"]["correction"] for r in runs if r["repair"] is not None])
    row["residual_before"] = stats(
      [r["outer_before"]["residual_max"] for r in runs])
    row["q_stationarity_before"] = stats(
      [r["outer_before"]["q_stationarity"] for r in runs])
    n_bad = 0
    for r in runs:
      for b in r["blocks"]:
        if b["status"] in FAILED_BLOCK:
          n_bad += 1
    row["stalled_or_failed_blocks"] = n_bad
    row["reference_valid"] = (all(r["reference_valid"] for r in runs)
                              if runs else None)
    rows.append(row)
  return rows


def summary(results, log):
  """The aggregate as a table: mean and range over the paired starts,
  failures, evaluations and the coverage count. Deviations from the
  numerical reference, "-" where it was not converged.

  Parameters
  ----------
  results : list of dict
    As aggregate.
  log : file-like
  """
  def rng(st, spec):
    if st is None:
      return "-"
    return (spec + " [" + spec + ", " + spec + "]") % (
      st["mean"], st["min"], st["max"])
  print("=" * 78, file=log)
  print("final values after the last macro-cycle: mean [min, max] over the "
        "starts; rmsd, dB and dq are deviations from the numerical "
        "reference, not errors against a known truth", file=log)
  for row in aggregate(results):
    print("%s %s %s: %d run(s), %d failed, %d stalled or failed blocks" % (
      row["name"], row["cell"], row["family"], row["n"], row["failed"],
      row["stalled_or_failed_blocks"]), file=log)
    if not row["n"]:
      continue
    print("    r_work %s  r_free %s" % (rng(row["r_work"], "%.4f"),
                                       rng(row["r_free"], "%.4f")), file=log)
    print("    rmsd %s A  dB %s A^2  dq water %s  dq conformer %s" % (
      rng(row["rmsd_c"], "%.3f"), rng(row["err_b"], "%.2f"),
      rng(row["q_rms_water"], "%.3f"), rng(row["q_rms_conf"], "%.3f")),
      file=log)
    print("    n_eval %s  matrix %s s  beyond coverage %s  c before repair "
          "%s  q stationarity %s" % (
            rng(row["n_eval"], "%.0f"), rng(row["matrix_time"], "%.1f"),
            rng(row["pair_beyond_coverage"], "%.0f"),
            rng(row["residual_before"], "%.1e"),
            rng(row["q_stationarity_before"], "%.1e")), file=log)


def main(argv):
  """Run the cells on the four structures (step 4 of the plan).

  Parameters
  ----------
  argv : list of str
    Options: --structures=1yjo,1akg --cells=<cell>;<cell> (parse_cell)
    --starts=N or --seeds=0,2 --infeasible (adds the 0.9 and 1.1 family
    where there are groups) --budget=N (evaluations pooled over a cell)
    --macro-cycles=N --cycles=N --smoke --out=DIR --tag=NAME (a suffix
    of the result files, so that jobs sharing the caches in DIR do not
    overwrite each other); the isolated q-solver comparison:
    --q-solvers=lbfgsb,newton,serval --q-prefix=<solver>:<form> (the
    common x-u prefix, default serval:blocks/group/atom)
    --q-prefix-budget=N --q-budget=N --q-checkpoints=FILE,FILE (the
    q solvers start from the prefix records saved in these result files
    instead of rerunning the prefix); --ref-macro-cycles=N the
    macro-cycle budget of the reference (default REF_MACRO_CYCLES_MAX,
    part of its cache provenance); --until-converged (every cell runs
    under the reference's rule until it passes or its macro-cycle or
    evaluation limit censors it) --kappa=K (the penalty scale)
    --lbfgs-iterations=N (per block and macro-cycle) --lbfgs-tol=T (the
    L-BFGS-B blocks also stop at this inner measure). Writes joint_trials.out,
    joint_trials.json, joint_trials_summary.json and the caches
    joint_trials_ref.json, joint_trials_starts.json in DIR. Every run (a
    cell, a prefix or a q solver from a checkpoint) is set up in a fresh
    model and fmodel (protocol init "fresh"), so that the fit at its
    start depends on the start alone and not on what the job ran before;
    a run that a RuntimeError ends (a step that broke the model) leaves
    a record with the error and the same protocol as a completed run.
    The weights are the reference's; scales, multipliers and pair lists
    are re-estimated per macro-cycle, so a multi-macro-cycle cell
    compares refinement policies, not one fixed objective.
  """
  smoke = "--smoke" in argv
  structures = list(S.CASES)
  cells = list(DEFAULT_CELLS)
  seeds = list(range(1 if smoke else RT.N_STARTS))
  tag = "_smoke" if smoke else ""
  infeasible = "--infeasible" in argv
  budget = BUDGET_PER_CELL // (1 if not smoke else MACRO_CYCLES)
  macro_cycles = 1 if smoke else MACRO_CYCLES
  cycles = 2 if smoke else CYCLES
  q_solvers = []
  q_prefix = "serval:blocks/group/atom"
  q_prefix_budget = 60; q_budget = 30
  q_checkpoints = []
  ref_macro_cycles = REF_MACRO_CYCLES_MAX
  until_converged = "--until-converged" in argv
  kappa = KAPPA
  lbfgs_iterations = LBFGS_ITERATIONS
  lbfgs_tol = None
  out_dir = "."
  for a in argv:
    if a.startswith("--structures="):
      want = a.split("=", 1)[1].split(",")
      structures = [c for c in S.CASES if c[0] in want]
    if a.startswith("--cells="):
      cells = [c for c in a.split("=", 1)[1].split(";") if c]
    if a.startswith("--starts="):
      seeds = list(range(int(a.split("=", 1)[1])))
    if a.startswith("--seeds="):
      seeds = [int(v) for v in a.split("=", 1)[1].split(",")]
    if a.startswith("--tag="):
      tag = "_" + a.split("=", 1)[1]
    if a.startswith("--budget="):
      budget = int(a.split("=", 1)[1])
    if a.startswith("--macro-cycles="):
      macro_cycles = int(a.split("=", 1)[1])
    if a.startswith("--cycles="):
      cycles = int(a.split("=", 1)[1])
    if a.startswith("--q-solvers="):
      q_solvers = a.split("=", 1)[1].split(",")
    if a.startswith("--q-prefix="):
      q_prefix = a.split("=", 1)[1]
    if a.startswith("--q-prefix-budget="):
      q_prefix_budget = int(a.split("=", 1)[1])
    if a.startswith("--q-budget="):
      q_budget = int(a.split("=", 1)[1])
    if a.startswith("--q-checkpoints="):
      q_checkpoints = a.split("=", 1)[1].split(",")
    if a.startswith("--ref-macro-cycles="):
      ref_macro_cycles = int(a.split("=", 1)[1])
    if a.startswith("--kappa="):
      kappa = float(a.split("=", 1)[1])
    if a.startswith("--lbfgs-iterations="):
      lbfgs_iterations = int(a.split("=", 1)[1])
    if a.startswith("--lbfgs-tol="):
      lbfgs_tol = float(a.split("=", 1)[1])
    if a.startswith("--out="):
      out_dir = a.split("=", 1)[1]
  if not os.path.isdir(out_dir):
    os.makedirs(out_dir)
  log = RT.Tee(os.path.join(out_dir, "joint_trials%s.out" % tag))
  log_file = log.f
  log("joint trials with occupancies: structures %s; cells %s; q solvers %s "
      "from the prefix %s (budgets %d and %d%s); seeds %s%s; budget %d "
      "evaluations pooled per cell, %d macro-cycle(s)%s, %d cycles, %d "
      "L-BFGS-B iterations per block%s, kappa %g; a fresh model and fmodel "
      "per run; the weights are the reference's, scales, multipliers and "
      "pair lists are re-estimated per macro-cycle" % (
        ",".join(c[0] for c in structures), "; ".join(cells),
        ",".join(q_solvers) or "none", q_prefix, q_prefix_budget, q_budget,
        "; checkpoints saved in %s" % ",".join(q_checkpoints)
        if q_checkpoints else "",
        ",".join(str(v) for v in seeds),
        " + infeasible" if infeasible else "", budget, macro_cycles,
        " at most, to the outer criterion" if until_converged else "",
        cycles, lbfgs_iterations,
        "" if lbfgs_tol is None else " stopping at %g" % lbfgs_tol, kappa))
  saved_prefixes = []
  for path in q_checkpoints:
    with open(path) as f:
      saved_prefixes.extend(json.load(f))
  ref_path = os.path.join(out_dir, "joint_trials_ref.json")
  starts_path = os.path.join(out_dir, "joint_trials_starts.json")
  results = []
  def save():
    with open(os.path.join(out_dir, "joint_trials%s.json" % tag), "w") as f:
      json.dump(results, f, default=_json_default)
    with open(os.path.join(out_dir, "joint_trials_summary%s.json" % tag),
              "w") as f:
      json.dump(aggregate(results), f, default=_json_default)
  def attempt(case, text, cell, start, cell_budget, **kw):
    name, pdb, mtz = case
    log("  %s %s start %d %s" % (name, text, start["seed"], start["family"]))
    options = dict(macro_cycles=macro_cycles, cycles=cycles,
                   lbfgs_iterations=lbfgs_iterations, kappa=kappa,
                   until_converged=until_converged, lbfgs_tol=lbfgs_tol,
                   init="fresh")
    options.update(kw)
    # a fresh model and fmodel per run: the scale, bulk-solvent and alpha,
    # beta fit at a restored start (and F_obs, which update_all_scales
    # rescales when the scale is more than 10 % off) depend on where a
    # shared fmodel was before; here they depend on the start alone
    model, fmodel = RT.setup(name, pdb, mtz)
    var = occupancy_variables(model)
    if reference_provenance(fmodel, var, pdb, mtz, ref_macro_cycles) != prov:
      raise Sorry("%s: the fresh setup of a run does not match the cached "
                  "provenance" % name)
    try:
      res = run_cell(model, fmodel, var, cell, start, ref, cell_budget,
                     log_file, **options)
      res.update(name=name, cell_name=text)
    except RuntimeError as e:
      # a step that broke the model (the restraints manager refuses bonds
      # beyond 50 A); recorded, the batch goes on
      log("  FAILED: %s" % str(e).splitlines()[0])
      res = dict(name=name, cell_name=text, seed=start["seed"],
                 family=start["family"], failed=str(e),
                 protocol=run_protocol(cell_budget, **options))
    results.append(res)
    save()
    return res
  for case in structures:
    name, pdb, mtz = case
    log("#" * 78)
    ref, prov = reference(name, pdb, mtz, log_file, ref_path,
                          max_macro_cycles=ref_macro_cycles)
    log("  %s reference: %s after %d macro-cycles, r_work %.4f r_free %.4f"
        % (name, ref["status"], ref["macro_cycles"], ref["r_work"],
           ref["r_free"]))
    model, fmodel = RT.setup(name, pdb, mtz)
    var = occupancy_variables(model)
    sums = (0.9, 1.1) if (infeasible and var.group_vars) else ()
    starts = starts_for(model, fmodel, var, seeds, sums, starts_path, name,
                        prov)
    for start in starts:
      for text in cells:
        attempt(case, text, parse_cell(text), start, budget)
      if q_solvers:
        prefix_solver, prefix_form = q_prefix.split(":")
        prefix = dict(schedule="xu", solver=prefix_solver, form=prefix_form)
        prefix_name = "xu:%s (prefix)" % q_prefix
        if q_checkpoints:
          res = saved_prefix(saved_prefixes, name, prefix_name, start)
          log("  %s %s start %d %s: saved, %d evaluations" % (
            name, prefix_name, start["seed"], start["family"],
            res["n_eval"]))
        else:
          res = attempt(case, prefix_name, prefix, start, q_prefix_budget,
                        macro_cycles=1, repair=False, until_converged=False)
          if "failed" in res:
            continue
        checkpoint = checkpoint_from(res, start)
        for solver in q_solvers:
          cell = dict(schedule="q", solver=solver, form=prefix_form)
          attempt(case, "q:%s:%s@%s" % (solver, prefix_form, q_prefix), cell,
                  checkpoint, q_budget, macro_cycles=1,
                  until_converged=False)
  summary(results, log_file)


if __name__ == "__main__":
  main(sys.argv[1:])
