# Occupancy variables, bounds and group-sum constraints of
# mmtbx.refinement.curvature_experiments.stage5.occ_groups: group discovery
# from a hierarchy and the placement of atoms on shared occupancy
# variables; the 1/s cap for an atom stored as general whose site symmetry
# has order s; the augmented-Lagrangian terms against central differences
# (at a zero residual with a nonzero multiplier, at a nonzero residual and
# at a bound); servalcat's multiplier update on a scripted residual
# sequence; the Euclidean projection onto box and group sum with a bound
# active; the constrained stationarity measure; the elimination map; the
# perturbed starts; and, on the 1yjp fixture with an artificial two- and
# three-conformer group: the placement reduction of the production
# occupancy gradient against central differences of the target with the
# conformer occupancies set directly, the exact (observed) occupancy
# Hessian of stage 2 reduced to the conformer variables against central
# differences of that gradient (the Gauss-Newton form is a different
# construction and is checked in step 2), and the agreement of the
# eliminated-variable and the augmented-Lagrangian solutions of the
# occupancy-only problem, with stationarity rechecked after the final
# projection.
import numpy as np
import iotbx.pdb
import mmtbx.f_model
import mmtbx.refinement.targets
from cctbx import crystal, xray
from cctbx.array_family import flex
from libtbx.utils import format_cpu_times
from mmtbx.regression import tst_refinement_curvatures as T
from mmtbx.regression.tst_curvature_experiments_atom_blocks import assert_close
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage5 import occ_groups as OG

PDB = """\
CRYST1   10.000   20.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 10.00           N
ATOM      2  CA  ALA A   1       2.000   1.000   1.000  1.00 10.00           C
ATOM      3  CB AALA A   1       2.500   2.000   1.000  0.60 10.00           C
ATOM      4  CB BALA A   1       2.500   0.000   1.000  0.40 10.00           C
ATOM      5  N   SER A   2       4.000   1.000   1.000  1.00 10.00           N
ATOM      6  OG ASER A   2       5.000   2.000   1.000  0.50 10.00           O
ATOM      7  CB ASER A   2       5.000   2.000   2.000  0.50 10.00           C
ATOM      8  OG BSER A   2       5.000   0.000   1.000  0.30 10.00           O
ATOM      9  CB BSER A   2       5.000   0.000   2.000  0.30 10.00           C
ATOM     10  OG CSER A   2       5.000   1.000   3.000  0.20 10.00           O
ATOM     11  CB CSER A   2       5.000   1.000   4.000  0.20 10.00           C
HETATM   12  O   HOH A   3       7.000   7.000   7.000  1.00 20.00           O
HETATM   13  O   HOH A   4       8.000   8.000   8.000  0.50 20.00           O
END
"""
GROUP_VARS = [[2, 3], [4, 5, 6]]
N_VARS = 7

def exercise_discovery():
  """Two alternate-conformer groups (two and three conformers) and two
  waters from a hierarchy; placement, reduction and group sums."""
  h = iotbx.pdb.input(source_info=None, lines=PDB).construct_hierarchy()
  h.atoms().reset_i_seq()
  groups = OG.conformer_groups(h)
  assert groups == [[[2], [3]], [[5, 6], [7, 8], [9, 10]]], groups
  waters = OG.water_atoms(h)
  assert waters == [11, 12], waters
  members, group_vars = OG.variables(waters, groups)
  assert members == [[11], [12], [2], [3], [5, 6], [7, 8], [9, 10]], members
  assert group_vars == GROUP_VARS, group_vars
  P = OG.placement(13, members)
  assert P.shape == (13, 7)
  assert P.sum() == 10
  occ = np.array(h.atoms().extract_occ())
  q = OG.reduce_values(occ, members)
  assert_close(q, [1.0, 0.5, 0.6, 0.4, 0.5, 0.3, 0.2], eps=1.e-12)
  g = np.arange(13, dtype=float)
  assert_close(P.T @ g, [11, 12, 2, 3, 11, 15, 19], eps=1.e-12)
  assert_close(OG.group_sums(q, group_vars), [1.0, 1.0], eps=1.e-12)
  occ2 = OG.expand(q + 0.1, members, occ)
  assert_close(occ2[[0, 1, 4]], [1.0, 1.0, 1.0], eps=1.e-15)
  assert_close(occ2[[2, 3, 5, 6, 11, 12]], [0.7, 0.5, 0.6, 0.6, 1.1, 0.6],
               eps=1.e-12)
  # atoms sharing a variable must share its value
  occ[6] = 0.49
  failed = False
  try:
    OG.reduce_values(occ, members)
  except ValueError:
    failed = True
  assert failed

def exercise_bounds():
  """P 2: an atom 0.4 A from its two-fold image but stored as a general
  position (built with a 0.01 A tolerance) is capped at 1/2 under the
  0.5 A tolerance; an atom on the axis with proper multiplicity and a
  general atom far from the axis are not. A shared variable takes the
  smallest cap of its atoms."""
  cs = crystal.symmetry(unit_cell=(10, 10, 10, 90, 90, 90),
                        space_group_symbol="P 2")
  sps = cs.special_position_settings(min_distance_sym_equiv=0.01)
  scs = flex.xray_scatterer([
    xray.scatterer(label="near", site=(0.02, 0.3, 0.0), occupancy=0.5),
    xray.scatterer(label="on", site=(0.0, 0.3, 0.0), occupancy=1.0),
    xray.scatterer(label="far", site=(0.3, 0.3, 0.3), occupancy=1.0)])
  xrs = xray.structure(special_position_settings=sps, scatterers=scs)
  m = [sc.multiplicity() for sc in xrs.scatterers()]
  assert m == [2, 1, 2], m
  lo, up = OG.bounds(xrs, [[0], [1], [2]], tolerance=0.5)
  assert_close(lo, [0.004] * 3, eps=1.e-15)
  assert_close(up, [0.5, 1.0, 1.0], eps=1.e-15)
  lo, up = OG.bounds(xrs, [[0, 2], [1]], tolerance=0.5, q_min=0.0,
                     q_max=0.9)
  assert_close(lo, [0.0, 0.0], eps=1.e-15)
  assert_close(up, [0.5, 0.9], eps=1.e-15)

def quadratic(n, rng):
  A = rng.normal(size=(n, n))
  return A @ A.T + n * np.eye(n), rng.normal(size=n)

def exercise_augmented_lagrangian():
  """Value, gradient and Hessian of the constraint terms against central
  differences on a quadratic model, at c = 0 with nonzero multipliers, at
  c != 0 and at a point with bounds active; the term survives at c = 0;
  waters carry no term; servalcat's update rule; the initial penalty from
  the reduced curvature."""
  rng = np.random.RandomState(0)
  n = N_VARS
  al = OG.augmented_lagrangian(GROUP_VARS, n, lam=[0.3, -0.2], mu=[5.0, 7.0])
  A, b = quadratic(n, rng)
  def f(q):
    return 0.5 * q @ A @ q + b @ q + al.value(q)
  def g(q):
    return A @ q + b + al.gradient(q)
  def H(q):
    return A + al.hessian(q)
  points = [np.array([0.7, 0.5, 0.6, 0.4, 0.5, 0.3, 0.2]),
            np.array([0.7, 0.5, 0.7, 0.4, 0.6, 0.3, 0.3]),
            np.array([0.004, 0.5, 0.996, 0.004, 0.5, 0.3, 0.2])]
  assert_close(al.residuals(points[0]), [0, 0], eps=1.e-12, scale=[1])
  assert_close(al.residuals(points[1]), [0.1, 0.2], eps=1.e-12, scale=[1])
  assert al.value(points[0]) == 0
  expected = np.zeros(n)
  expected[[2, 3]] = -0.3
  expected[[4, 5, 6]] = 0.2
  assert_close(al.gradient(points[0]), expected, eps=1.e-12)
  assert_close(al.value(points[1]),
               -0.3 * 0.1 + 0.5 * 5 * 0.01 + 0.2 * 0.2 + 0.5 * 7 * 0.04,
               eps=1.e-12)
  I = np.eye(n)
  h = 1.e-6
  for q in points:
    fd_g = np.array([(f(q + h * e) - f(q - h * e)) / (2 * h) for e in I])
    assert_close(g(q), fd_g, eps=1.e-7)
    fd_H = np.array([(g(q + h * e) - g(q - h * e)) / (2 * h) for e in I])
    assert_close(H(q), fd_H, eps=1.e-6)
  Hc = al.hessian(points[0])
  assert_close(Hc[2:4, 2:4], 5.0 * np.ones((2, 2)), eps=1.e-12)
  assert_close(Hc[4:, 4:], 7.0 * np.ones((3, 3)), eps=1.e-12)
  assert Hc[:2].any() == False and Hc[2:4, 4:].any() == False
  # update rule: lambda -= mu c; mu *= 1.1 only when
  # |c| >= max(0.01, 0.25 |c_prev|)
  al = OG.augmented_lagrangian(GROUP_VARS, n, lam=[0.0, 0.0], mu=[10.0, 10.0])
  c = al.update(points[1], c_prev=[0.1, 1.0])
  assert_close(c, [0.1, 0.2], eps=1.e-12, scale=[1])
  assert_close(al.lam, [-1.0, -2.0], eps=1.e-12)
  assert_close(al.mu, [11.0, 10.0], eps=1.e-12)
  c = al.update(points[0], c_prev=c)
  assert_close(al.lam, [-1.0, -2.0], eps=1.e-12)
  assert_close(al.mu, [11.0, 10.0], eps=1.e-12)
  # initial penalty: kappa trace(K_gg) / m_g, zero curvature refused
  K = np.diag([1., 2., 3., 4., 5., 6., 7.])
  K[2, 3] = K[3, 2] = 0.5
  assert_close(OG.initial_mu(K, GROUP_VARS, kappa=10.0),
               [10 * 7 / 2., 10 * 18 / 3.], eps=1.e-12)
  failed = False
  try:
    OG.initial_mu(np.zeros((n, n)), GROUP_VARS)
  except ValueError as e:
    failed = "group 0" in str(e)
  assert failed

def exercise_projection():
  """Euclidean projection onto box and sum: a lower bound active, an
  upper bound active, an already feasible point, an infeasible box, and
  all groups at once with the waters untouched."""
  lower = np.full(3, 0.004)
  upper = np.ones(3)
  q = np.array([0.9, 0.3, 0.002])
  qp, tau = OG.project_group(q, lower, upper)
  assert abs(qp.sum() - 1) < 1.e-12
  assert (qp >= lower).all() and (qp <= upper).all()
  assert qp[2] == 0.004
  assert_close(qp[0] - qp[1], 0.6, eps=1.e-12)
  free = (qp > lower) & (qp < upper)
  assert_close(qp[free], (q - tau)[free], eps=1.e-12)
  assert ((q - tau)[~free] <= lower[~free]).all()
  q0 = np.array([0.5, 0.3, 0.2])
  qp0, tau0 = OG.project_group(q0, lower, upper)
  assert_close(qp0, q0, eps=1.e-12)
  assert abs(tau0) < 1.e-10
  q = np.array([0.9, 0.1, 0.1])
  up = np.array([0.5, 1.0, 1.0])
  qp, tau = OG.project_group(q, lower, up)
  assert qp[0] == 0.5 and abs(qp.sum() - 1) < 1.e-12
  assert_close(qp[1:], [0.25, 0.25], eps=1.e-12)
  assert abs(tau + 0.15) < 1.e-10
  qp, tau = OG.project_group(q0, lower, upper, total=0.9)
  assert abs(qp.sum() - 0.9) < 1.e-12
  assert_close(qp - q0, np.full(3, -0.1 / 3), eps=1.e-12, scale=[1])
  failed = False
  try:
    OG.project_group(q, np.full(3, 0.4), upper)
  except ValueError:
    failed = True
  assert failed
  n = N_VARS
  qa = np.array([0.7, 0.5, 0.7, 0.4, 0.9, 0.3, 0.002])
  lo = np.full(n, 0.004)
  upn = np.ones(n)
  qpa, info = OG.project(qa, GROUP_VARS, lo, upn)
  assert_close(qpa[:2], qa[:2], eps=1.e-15)
  assert_close(OG.group_sums(qpa, GROUP_VARS), [1, 1], eps=1.e-12, scale=[1])
  assert len(info) == 2
  assert abs(info[0]["c_before"] - 0.1) < 1.e-12
  assert abs(info[0]["c_after"]) < 1.e-12
  assert abs(info[1]["c_before"] - 0.202) < 1.e-12
  assert info[1]["max_shift"] > 0.09

def exercise_stationarity():
  """Tangential gradient, the constrained KKT measure with interior and
  bound-active variables, and the projected gradient of the box problem."""
  n = N_VARS
  lo = np.full(n, 0.004)
  up = np.ones(n)
  q = np.array([0.5, 0.004, 0.6, 0.4, 0.7, 0.296, 0.004])
  g = np.array([0.0, 0.3, 1.5, 1.5, 2.0, 2.0, 2.5])
  tg = OG.tangential_gradient(g, GROUP_VARS)
  assert_close(tg[:2], g[:2], eps=1.e-15)
  assert_close(tg[2:4], np.zeros(2), eps=1.e-12, scale=[1])
  assert_close(tg[4:], [-1 / 6., -1 / 6., 1 / 3.], eps=1.e-12)
  r = OG.constrained_stationarity(q, g, GROUP_VARS, lo, up)
  assert r["max_violation"] < 1.e-12
  assert_close(r["multipliers"], [1.5, 2.0], eps=1.e-12)
  g2 = g.copy()
  g2[1] = -0.3
  r = OG.constrained_stationarity(q, g2, GROUP_VARS, lo, up)
  assert_close(r["max_violation"], 0.3, eps=1.e-12)
  g3 = g.copy()
  g3[6] = 1.0
  r = OG.constrained_stationarity(q, g3, GROUP_VARS, lo, up)
  assert_close(r["max_violation"], 1.0, eps=1.e-12)
  g4 = g.copy()
  g4[2] = 1.7
  r = OG.constrained_stationarity(q, g4, GROUP_VARS, lo, up)
  assert_close(r["max_violation"], 0.1, eps=1.e-12)
  # a group with every variable at a bound: the multiplier must fit
  # between the upper-active and lower-active gradients; when it cannot,
  # the midpoint multiplier gives each side half the gap
  qb = np.array([0.5, 0.5, 1.0, 0.004, 0.5, 0.3, 0.2])
  gb = np.array([0.0, 0.0, 1.0, 2.0, 1.0, 1.0, 1.0])
  r = OG.constrained_stationarity(qb, gb, GROUP_VARS, lo, up)
  assert r["max_violation"] < 1.e-12
  gb[2], gb[3] = 2.0, 1.0
  r = OG.constrained_stationarity(qb, gb, GROUP_VARS, lo, up)
  assert_close(r["max_violation"], 0.5, eps=1.e-12)
  pg = OG.projected_gradient(q, g2, lo, up)
  assert_close(pg, [0.0, -0.3, 1.5, 1.5, 2.0, 2.0, 0.0], eps=1.e-12)

def exercise_elimination():
  """q = C z + d keeps every group sum at one; the reduced Hessian of a
  two-conformer group is H_AA + H_BB - 2 H_AB and the reduced gradient
  g_A - g_B."""
  n = N_VARS
  C, d = OG.elimination(GROUP_VARS, n)
  assert C.shape == (7, 5) and d.shape == (7,)
  z = np.array([0.7, 0.5, 0.6, 0.5, 0.3])
  assert_close(C @ z + d, [0.7, 0.5, 0.6, 0.4, 0.5, 0.3, 0.2], eps=1.e-12)
  rng = np.random.RandomState(1)
  H = rng.normal(size=(n, n))
  H = H @ H.T
  Hz = OG.reduced_hessian(H, C)
  assert Hz.shape == (5, 5)
  assert_close(Hz[2, 2], H[2, 2] + H[3, 3] - 2 * H[2, 3], eps=1.e-12)
  g = rng.normal(size=n)
  gz = OG.reduced_gradient(g, C)
  assert_close(gz[2], g[2] - g[3], eps=1.e-12)
  assert_close(gz[3:], [g[4] - g[6], g[5] - g[6]], eps=1.e-12)
  q = C @ rng.normal(size=5) + d
  assert_close(OG.group_sums(q, GROUP_VARS), [1, 1], eps=1.e-12, scale=[1])

def exercise_starts():
  """Feasible starts satisfy box and sum after the perturbation; the
  infeasible family hits the requested sums inside the box."""
  n = N_VARS
  lo = np.full(n, 0.004)
  up = np.ones(n)
  up[1] = 0.5
  q = np.array([1.0, 0.5, 0.6, 0.4, 0.5, 0.3, 0.2])
  rng = np.random.RandomState(0)
  qf = OG.perturb_feasible(q, GROUP_VARS, lo, up, amount=0.2, rng=rng)
  assert (qf >= lo).all() and (qf <= up).all()
  assert_close(OG.group_sums(qf, GROUP_VARS), [1, 1], eps=1.e-12, scale=[1])
  assert np.abs(qf - q).max() > 0.05
  assert np.abs(qf[2:] - q[2:]).max() > 0.05
  qi = OG.perturb_infeasible(q, GROUP_VARS, lo, up, amount=0.2,
                             target_sum=0.9, rng=rng)
  assert (qi >= lo).all() and (qi <= up).all()
  assert_close(OG.group_sums(qi, GROUP_VARS), [0.9, 0.9], eps=1.e-12,
               scale=[1])

# ------------------------------------------------- fixture: q-only problem

def fmodel_from(xrs, d_min=1.5, noise_fraction=0.05, target_name="ml"):
  """Simulated amplitudes from xrs, as the fixture of
  tst_refinement_curvatures.get_fmodel, but from the given structure so
  that artificial conformers are present in the data."""
  f_calc = xrs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
  f_obs = abs(f_calc)
  sigmas = f_obs.data() * noise_fraction
  noise = flex.random_double(f_obs.data().size(), 1.0) - 0.5
  noise = noise * (12 ** 0.5)
  f_obs = f_obs.customized_copy(
    data=flex.abs(f_obs.data() + sigmas * noise), sigmas=sigmas)
  r_free_flags = f_obs.generate_r_free_flags(fraction=0.1)
  sfg_params = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg_params.algorithm = "direct"
  return mmtbx.f_model.manager(
    f_obs=f_obs, r_free_flags=r_free_flags, xray_structure=xrs,
    target_name=target_name, sf_and_grads_accuracy_params=sfg_params)

class q_problem(object):
  """The ml target in the occupancy variables with sites, ADPs, alpha and
  beta fixed: value, gradient reduced by the placement, and the exact-phase
  Gauss-Newton block reduced to the variables."""

  def __init__(self, fmodel, members):
    self.fmodel = fmodel
    self.xrs0 = fmodel.xray_structure
    self.n_atoms = self.xrs0.scatterers().size()
    self.members = members
    self.P = OG.placement(self.n_atoms, members)
    self.alpha_beta = fmodel.alpha_beta()
    self.functor = mmtbx.refinement.targets.target_functor(
      manager=fmodel, alpha_beta=self.alpha_beta)
    self.n_eval = 0

  def set(self, q):
    xrs = self.xrs0.deep_copy_scatterers()
    occ = np.array(xrs.scatterers().extract_occupancies())
    xrs.set_occupancies(flex.double(OG.expand(q, self.members, occ)))
    self.fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)

  def value_gradient(self, q):
    self.set(q)
    self.n_eval += 1
    f = self.functor(compute_gradients=False).target_work()
    g = AB.phenix_gradient(self.fmodel, self.functor)[:, 4]
    return f, self.P.T @ g

  def gauss_newton(self, q):
    """Exact-phase Gauss-Newton q block of the atoms carrying a variable,
    sum_h w_h gn_h Re(F1_i e^{-i phi}) Re(F1_j e^{-i phi}) with F1 the
    unit-occupancy contribution, reduced by the placement."""
    self.set(q)
    calc = AB.atom_block_calculator(self.fmodel, alpha_beta=self.alpha_beta)
    idx = sorted(i for atoms in self.members for i in atoms)
    J = np.array([(calc.derivatives(i)[1][4] * calc.phase).real for i in idx])
    Hq = np.zeros((self.n_atoms, self.n_atoms))
    Hq[np.ix_(idx, idx)] = np.einsum("h,ih,jh->ij", calc.w * calc.gn, J, J)
    return self.P.T @ Hq @ self.P

  def exact_q_block(self, q):
    """Observed occupancy Hessian of the atoms carrying a variable, the
    stage-2 formula sum_h w_h [t2 Re(F1_i e^{-i phi}) Re(F1_j e^{-i phi})
    + (t1/|F_c|) Im(F1_i e^{-i phi}) Im(F1_j e^{-i phi})] with F1 the
    unit-occupancy contribution (the model term vanishes: F is linear in
    q), reduced by the placement. Not the Gauss-Newton form."""
    self.set(q)
    calc = AB.atom_block_calculator(self.fmodel, alpha_beta=self.alpha_beta)
    idx = sorted(i for atoms in self.members for i in atoms)
    D = np.array([calc.derivatives(i)[1][4] * calc.phase for i in idx])
    Hsel = (np.einsum("h,ih,jh->ij", calc.w * calc.t2, D.real, D.real)
            + np.einsum("h,ih,jh->ij", calc.w * calc.t1 / calc.fc_abs,
                        D.imag, D.imag))
    Hq = np.zeros((self.n_atoms, self.n_atoms))
    Hq[np.ix_(idx, idx)] = Hsel
    return self.P.T @ Hq @ self.P

  def restore(self):
    self.fmodel.update_xray_structure(xray_structure=self.xrs0,
                                      update_f_calc=True)

def target_direct(prob, conformers, q):
  """The ml target with the occupancy of every atom of conformer k set
  to q[k] directly on the scatterers, independently of the placement."""
  xrs = prob.xrs0.deep_copy_scatterers()
  scatterers = xrs.scatterers()
  for k, atoms in enumerate(conformers):
    for i in atoms:
      scatterers[i].occupancy = q[k]
  prob.fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  return prob.functor(compute_gradients=False).target_work()

def check_reduction(prob, conformers, q, eps_g, h=1.e-3, hessian=True):
  """The placement reduction of the production occupancy gradient agrees
  with central differences of the target in the conformer occupancies
  set directly (to eps_g); with hessian, the exact occupancy Hessian
  reduced by the placement agrees with central differences of that
  reduced gradient.

  eps_g: with the least-squares target the gradient check is exact to the
  finite-difference error, which falls as h^2; with the ml target the
  analytical gradient and the target value disagree by about 3e-6 of the
  gradient independently of h (the value uses an approximation of ln I0,
  the gradient one of I1/I0, and on this fixture the two are not
  derivative-consistent at that level), so the ml check carries a 1e-5
  tolerance that the least-squares check sharpens to 1e-7."""
  m = len(q)
  I = np.eye(m)
  f, g = prob.value_gradient(q)
  fd_g = np.array([(target_direct(prob, conformers, q + h * e)
                    - target_direct(prob, conformers, q - h * e)) / (2 * h)
                   for e in I])
  assert_close(g, fd_g, eps=eps_g)
  if not hessian:
    return
  fd_H = np.array([(prob.value_gradient(q + h * e)[1]
                    - prob.value_gradient(q - h * e)[1]) / (2 * h) for e in I])
  H = prob.exact_q_block(q)
  assert_close(H, H.T, eps=1.e-12)
  assert_close(H, fd_H, eps=1.e-5)
  # the Gauss-Newton block is a different construction; reported, not
  # asserted
  K = prob.gauss_newton(q)
  print("exact vs Gauss-Newton occupancy block, %d conformers: largest "
        "entry difference %.3g (largest entry %.3g)" % (
          m, np.abs(H - K).max(), np.abs(H).max()))

def newton_eliminated(prob, C, d, z, tol=1.e-7, max_iter=30):
  """Damped Newton on the eliminated variables z (q = C z + d), no
  bounds (the solution must be interior); returns z and the final
  reduced gradient norm."""
  f, g = prob.value_gradient(C @ z + d)
  for it in range(max_iter):
    gz = OG.reduced_gradient(g, C)
    if np.abs(gz).max() < tol:
      break
    Kz = OG.reduced_hessian(prob.gauss_newton(C @ z + d), C)
    step = -np.linalg.solve(Kz + 1.e-8 * np.trace(Kz) * np.eye(len(z)), gz)
    alpha = 1.0
    accepted = False
    while alpha > 1.e-4:
      f_new, g_new = prob.value_gradient(C @ (z + alpha * step) + d)
      if f_new < f:
        z = z + alpha * step
        f, g = f_new, g_new
        accepted = True
        break
      alpha *= 0.5
    if not accepted:
      break
  return z, np.abs(OG.reduced_gradient(g, C)).max()

def newton_augmented(prob, al, q, lower, upper, tol_in=1.e-7, tol_c=1.e-6,
                     max_outer=12, max_inner=30):
  """Projected damped Newton on the augmented function inside the box,
  with the multipliers updated and the penalty raised tenfold after each
  outer iteration until the residuals are below tol_c; returns q, the
  outer iteration count and the final projected gradient norm. The
  tenfold increase makes this a generic cross-check of the two constraint
  treatments; servalcat's 1.1 schedule is tested on its own by
  exercise_augmented_lagrangian and drives the stage 5 trials."""
  for outer in range(max_outer):
    f, g = prob.value_gradient(q)
    f += al.value(q)
    g = g + al.gradient(q)
    for it in range(max_inner):
      pg = OG.projected_gradient(q, g, lower, upper)
      if np.abs(pg).max() < tol_in:
        break
      K = prob.gauss_newton(q) + al.hessian(q)
      step = -np.linalg.solve(K + 1.e-8 * np.trace(K) * np.eye(len(q)), g)
      alpha = 1.0
      accepted = False
      while alpha > 1.e-4:
        q_new = np.clip(q + alpha * step, lower, upper)
        f_new, g_new = prob.value_gradient(q_new)
        f_new += al.value(q_new)
        if f_new < f:
          q = q_new
          f, g = f_new, g_new + al.gradient(q_new)
          accepted = True
          break
        alpha *= 0.5
      if not accepted:
        break
    c = al.residuals(q)
    if np.abs(c).max() < tol_c:
      return q, outer + 1, np.abs(pg).max()
    al.lam = al.lam - al.mu * c
    al.mu = al.mu * 10.0
  return q, max_outer, np.abs(pg).max()

def exercise_fixture_agreement(fmodel0, xrs_base, conformer_qs, start_q, sel):
  """An artificial group of len(conformer_qs) conformers of the atoms in
  sel is written into the data; from the perturbed start the eliminated
  and the augmented-Lagrangian solutions of the occupancy-only problem
  agree, both are constrained-stationary, and the final projection does
  not move the augmented solution."""
  m = len(conformer_qs)
  deltas = [0.7] * (m - 1)
  directions = [(1.0, 1.0, 1.0), (1.0, -1.0, 0.0)][:m - 1]
  xrs, conformers = OG.multi_conformer_structure(
    xrs_base, sel, deltas, directions, conformer_qs)
  flex.set_random_seed(0)
  fmodel = fmodel_from(xrs)
  members, group_vars = OG.variables([], [conformers])
  assert group_vars == [list(range(m))]
  prob = q_problem(fmodel, members)
  n_atoms = xrs.scatterers().size()
  lower, upper = OG.bounds(xrs, members)
  assert_close(upper, np.ones(m), eps=1.e-15)
  q0 = np.array(start_q)
  assert abs(q0.sum() - 1) < 1.e-12
  check_reduction(prob, conformers, q0, eps_g=1.e-5)
  flex.set_random_seed(0)
  prob_ls = q_problem(fmodel_from(xrs, target_name="ls_wunit_k1"), members)
  check_reduction(prob_ls, conformers, q0, eps_g=1.e-7, h=1.e-4,
                  hessian=False)
  prob_ls.restore()
  # eliminated variables
  C, d = OG.elimination(group_vars, m)
  z0 = q0[:-1]
  z, gz = newton_eliminated(prob, C, d, z0)
  q_el = C @ z + d
  assert gz < 1.e-7, gz
  assert (q_el > lower).all() and (q_el < upper).all(), q_el
  # augmented Lagrangian from the reduced curvature at the start
  K0 = prob.gauss_newton(q0)
  mu0 = OG.initial_mu(K0, group_vars, kappa=10.0)
  al = OG.augmented_lagrangian(group_vars, m, lam=[0.0], mu=mu0)
  q_al, n_outer, pg = newton_augmented(prob, al, q0.copy(), lower, upper)
  c = al.residuals(q_al)
  assert np.abs(c).max() < 1.e-6, c
  assert pg < 1.e-7, pg
  # agreement and stationarity of the physical gradient
  assert_close(q_al, q_el, eps=1.e-4, scale=[1])
  f_el, g_el = prob.value_gradient(q_el)
  f_al, g_al = prob.value_gradient(q_al)
  for q, g in ((q_el, g_el), (q_al, g_al)):
    r = OG.constrained_stationarity(q, g, group_vars, lower, upper)
    assert r["max_violation"] < 1.e-6, r
  assert abs(f_al - f_el) < 1.e-8 * abs(f_el), (f_al, f_el)
  # the final projection is a no-op within the residual, and the
  # projected point is feasible and stationary
  q_proj, info = OG.project(q_al, group_vars, lower, upper)
  assert np.abs(q_proj - q_al).max() < 1.e-6
  assert np.abs(al.residuals(q_proj)).max() < 1.e-12
  assert (q_proj >= lower).all() and (q_proj <= upper).all()
  f_p, g_p = prob.value_gradient(q_proj)
  r = OG.constrained_stationarity(q_proj, g_p, group_vars, lower, upper)
  assert r["max_violation"] < 1.e-6, r
  # the true occupancies are recovered to within the noise
  assert np.abs(q_el - np.array(conformer_qs)).max() < 0.05, q_el
  prob.restore()
  return prob.n_eval

def exercise_fixture():
  model, fmodel = T.get_fmodel()
  xrs_base = fmodel.xray_structure.deep_copy_scatterers()
  sel = list(range(4, 12))
  n2 = exercise_fixture_agreement(fmodel, xrs_base, (0.6, 0.4),
                                  (0.75, 0.25), sel)
  n3 = exercise_fixture_agreement(fmodel, xrs_base, (0.5, 0.3, 0.2),
                                  (0.6, 0.2, 0.2), sel)
  print("fixture evaluations: two conformers %d, three conformers %d" % (
    n2, n3))

def run():
  exercise_discovery()
  exercise_bounds()
  exercise_augmented_lagrangian()
  exercise_projection()
  exercise_stationarity()
  exercise_elimination()
  exercise_starts()
  exercise_fixture()

if __name__ == "__main__":
  run()
  print(format_cpu_times())
  print("OK")
