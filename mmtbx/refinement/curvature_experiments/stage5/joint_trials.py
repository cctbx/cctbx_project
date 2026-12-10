# Stage 5, joint refinement with occupancies: the restrained joint target
# of stage 4 (restrained_trials.py, left untouched so that its stored
# results stay comparable) extended by the occupancy variables of
# occ_groups.py, and the Gauss-Newton matrices in (sites_cart, u_iso, q).
# Review item R1, experiment E3 (curvature_review_R1_plan.md, section 3;
# step 2 of section 9: assembly and its checks, no trial driver yet).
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
# smallest eigenvalue of each form.
import sys
import numpy as np
import mmtbx.refinement.adp_refinement
import mmtbx.refinement.targets
from cctbx import adptbx
from cctbx.array_family import flex
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage3 import adp_occ as ADP
from mmtbx.refinement.curvature_experiments.stage4 import (
  restrained_trials as RT)
from mmtbx.refinement.curvature_experiments.stage5 import occ_groups as OG

EIGHT_PI_SQ = RT.EIGHT_PI_SQ
MAX_XYZ_SHIFT = RT.MAX_XYZ_SHIFT
B_MIN, B_MAX = RT.B_MIN, RT.B_MAX
Q_LEVELS = ("full", "group", "diag")
COUPLING_LEVELS = ("full", "conformer", "atom", "none")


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
  penalties the caller holds fixed during an inner minimisation.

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
  """

  def __init__(self, model, fmodel, wx, w_adp, var, al):
    self.model, self.fmodel = model, fmodel
    self.wx, self.w_adp, self.var, self.al = wx, w_adp, var, al
    assert model.get_xray_structure() is fmodel.xray_structure
    self.rm = model.get_restraints_manager()
    self.adp_params = mmtbx.refinement.adp_refinement.\
      adp_restraints_master_params.extract().iso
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
    self.t_al = self.al.value(q)
    g[4 * n:] += self.al.gradient(q)
    self.t_phys = self.wx * self.t_data + self.t_geom + self.w_adp * self.t_adp
    self.t = self.t_phys + self.t_al
    self.g = flex.double(g)
    self.n_eval += 1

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
    """Assemble the matrices.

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
      rel_a = np.linalg.norm(ga / N_a - ga_ref) / np.linalg.norm(ga_ref)
      print("    check: geometry gradient (assembled/cctbx) rel. diff %.1e, "
            "N_r %d; ADP restraint gradient rel. diff %.1e, pairs %d, cctbx "
            "count %d; sum_j F_j vs k_model F_calc rel. %.1e" % (
              rel_g, N_r, rel_a, len(pairs), N_a, err), file=self.log)
      assert rel_g < 1e-6, rel_g
      assert err < 1e-3, err
      self.checked = True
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
  n = var.n_atoms
  A = wx * data_matrix(mats, var, full, qq, xq, uq)
  A[:3 * n, :3 * n] += mats["Hg"]
  A[3 * n:4 * n, 3 * n:4 * n] += w_adp * mats["Ha"]
  A[4 * n:, 4 * n:] += Hal
  return A
