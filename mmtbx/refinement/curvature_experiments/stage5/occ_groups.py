# Stage 5: occupancy variables for the restrained joint experiments.
#
# Individual water occupancies and alternate-conformer groups whose
# occupancies sum to one. One variable per water and one per conformer,
# shared by the conformer's atoms; the placement P (atoms x variables)
# maps variables to atoms, so atom gradients reduce as P^T g and blocks
# as P^T H P. The group sum is imposed by an augmented Lagrangian as
# servalcat's joint path does (curvature_servalcat_occupancy_paths.md):
# for a complete group c = sum(q) - 1 and
#   L = T - lambda c + mu c^2 / 2,
# gradient (mu c - lambda) 1, Hessian mu 1 1^T in the group's variables,
# the term always present (servalcat skips it at c == 0; the general
# derivative keeps -lambda 1 there). Phenix's elimination of the last
# conformer (mmtbx.refinement.occupancies.pack_unpack) is kept as the
# cross-check. Bounds are a box, [0.004, 1] by default; an atom stored as
# a general position whose site symmetry has order s > 1 is capped at 1/s
# (the half-occupied 3jqh waters on two-fold axes keep their population
# convention). Regression test:
# mmtbx/regression/tst_curvature_experiments_occ_groups.py.
#
# Conventions: "atoms" are scatterer indices of the xray structure (the
# hierarchy's i_seq); "variables" are the occupancy variables of
# `variables`; a group's variables are disjoint from every other group's
# and from the waters; vectors over variables are numpy arrays of length
# n_vars; lower and upper are the box bounds over the variables.
import numpy as np
from cctbx.array_family import flex

Q_MIN = 0.004
Q_MAX = 1.0
WATER_NAMES = ("HOH", "WAT", "H2O", "DOD", "D2O")


# ------------------------------------------------------------- variables

def conformer_groups(hierarchy):
  """Alternate-conformer groups of a hierarchy.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    With i_seq set on its atoms, in scatterer order.

  Returns
  -------
  list of list of list of int
    One entry per residue group with at least two atom groups carrying an
    altloc; the entry lists the conformers, each the sorted atom indices
    of one altloc. Atoms with a blank altloc are shared by the conformers
    and belong to none.
  """
  groups = []
  for rg in hierarchy.residue_groups():
    conformers = []
    for ag in rg.atom_groups():
      if ag.altloc.strip() == "":
        continue
      conformers.append(sorted(a.i_seq for a in ag.atoms()))
    if len(conformers) >= 2:
      groups.append(conformers)
  return groups


def water_atoms(hierarchy):
  """Water atoms of a hierarchy.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
    With i_seq set on its atoms, in scatterer order.

  Returns
  -------
  list of int
    Sorted atom indices of the atoms whose residue name is in WATER_NAMES.
  """
  out = []
  for ag in hierarchy.atom_groups():
    if ag.resname.strip() in WATER_NAMES:
      out.extend(a.i_seq for a in ag.atoms())
  return sorted(out)


def variables(waters, groups):
  """Occupancy variables: the waters first, one atom each, then the
  conformers group by group.

  Parameters
  ----------
  waters : sequence of int
    Atom indices refined individually.
  groups : list of list of list of int
    As conformer_groups returns: groups[g][k] are the atoms of conformer
    k of group g. Groups must be disjoint from each other and from the
    waters.

  Returns
  -------
  members : list of list of int
    members[k] are the atoms sharing variable k (n_vars entries).
  group_vars : list of list of int
    group_vars[g] are the variable indices of group g, in conformer
    order.
  """
  members = [[i] for i in waters]
  group_vars = []
  for conformers in groups:
    idx = []
    for atoms in conformers:
      idx.append(len(members))
      members.append(list(atoms))
    group_vars.append(idx)
  return members, group_vars


def placement(n_atoms, members):
  """Placement matrix of the variables on the atoms.

  Parameters
  ----------
  n_atoms : int
  members : list of list of int
    As variables returns.

  Returns
  -------
  numpy.ndarray, shape (n_atoms, n_vars)
    P[i, k] = 1 when atom i carries variable k, else 0; every row has at
    most one 1 (asserted). Atom gradients reduce as P^T g, atom blocks
    as P^T H P.
  """
  P = np.zeros((n_atoms, len(members)))
  for k, atoms in enumerate(members):
    P[atoms, k] = 1.0
  assert (P.sum(axis=1) <= 1).all()
  return P


def reduce_values(values, members, tolerance=1.e-6):
  """Per-variable value from per-atom values.

  Parameters
  ----------
  values : sequence of float, length n_atoms
  members : list of list of int
  tolerance : float
    The atoms of one variable must agree within it.

  Returns
  -------
  numpy.ndarray, length n_vars
    The value of the first atom of each variable.

  Raises
  ------
  ValueError
    When the atoms of a variable differ by more than tolerance.
  """
  values = np.asarray(values, dtype=float)
  out = np.empty(len(members))
  for k, atoms in enumerate(members):
    v = values[atoms]
    if v.max() - v.min() > tolerance:
      raise ValueError("variable %d: atoms %s carry different values %s" % (
        k, atoms, v))
    out[k] = v[0]
  return out


def expand(q, members, values):
  """Per-atom values with the variables written in.

  Parameters
  ----------
  q : sequence of float, length n_vars
  members : list of list of int
  values : sequence of float, length n_atoms
    Values of every atom; atoms carrying no variable keep theirs.

  Returns
  -------
  numpy.ndarray, length n_atoms
    A copy of values with the atoms of variable k set to q[k].
  """
  out = np.array(values, dtype=float)
  for k, atoms in enumerate(members):
    out[atoms] = q[k]
  return out


def group_sums(q, group_vars):
  """Sum of the variables of each group.

  Parameters
  ----------
  q : sequence of float, length n_vars
  group_vars : list of list of int

  Returns
  -------
  numpy.ndarray, length n_groups
  """
  q = np.asarray(q, dtype=float)
  return np.array([q[list(idx)].sum() for idx in group_vars])


def bounds(xrs, members, q_min=Q_MIN, q_max=Q_MAX, tolerance=0.5):
  """Box bounds per variable.

  Every variable gets [q_min, q_max]; an atom stored as a general
  position (multiplicity equal to the group order, or unset) whose site
  symmetry under the given tolerance has order s > 1 is capped at
  min(q_max, 1/s), because its coincident symmetry images already carry
  the population s q; a shared variable takes the smallest cap of its
  atoms. A proper special-position atom (multiplicity below the group
  order) keeps q_max: cctbx's weight already divides by the site order.

  Parameters
  ----------
  xrs : cctbx.xray.structure
  members : list of list of int
  q_min, q_max : float
  tolerance : float
    min_distance_sym_equiv (A) of the site-symmetry test.

  Returns
  -------
  lower, upper : numpy.ndarray, length n_vars
  """
  sps = xrs.crystal_symmetry().special_position_settings(
    min_distance_sym_equiv=tolerance)
  order_z = xrs.space_group().order_z()
  scatterers = xrs.scatterers()
  caps = np.full(scatterers.size(), q_max)
  for i, sc in enumerate(scatterers):
    if sc.multiplicity() not in (0, order_z):
      continue
    s = len(sps.site_symmetry(sc.site).matrices())
    if s > 1:
      caps[i] = min(q_max, 1.0 / s)
  lower = np.full(len(members), q_min)
  upper = np.array([caps[atoms].min() for atoms in members])
  return lower, upper


# ----------------------------------------------------------- constraints

class augmented_lagrangian(object):
  """Augmented-Lagrangian terms of complete occupancy groups.

  For group g with variables idx and residual c = sum(q[idx]) - 1 the
  term is -lambda_g c + mu_g c^2 / 2, with gradient (mu_g c - lambda_g)
  on idx and Hessian mu_g on every pair of idx; it is present at c = 0
  too, where the gradient is -lambda_g. Variables outside the groups
  carry no term. The groups must be disjoint. Every method takes q as a
  sequence of length n_vars and returns numpy arrays over the variables
  or the groups.

  Parameters
  ----------
  group_vars : list of list of int
  n_vars : int
  lam : sequence of float, length n_groups
    Multipliers; zero by default.
  mu : sequence of float, length n_groups
    Penalties, required (see initial_mu).

  Attributes
  ----------
  lam, mu : numpy.ndarray, length n_groups
    Updated in place by update.
  """

  def __init__(self, group_vars, n_vars, lam=None, mu=None):
    self.group_vars = [list(idx) for idx in group_vars]
    self.n_vars = n_vars
    n_g = len(self.group_vars)
    self.lam = np.zeros(n_g) if lam is None else np.array(lam, dtype=float)
    assert mu is not None, "mu per group is required (see initial_mu)"
    self.mu = np.array(mu, dtype=float)
    assert self.lam.shape == (n_g,) and self.mu.shape == (n_g,)

  def residuals(self, q):
    """Group residuals c = sum(q[idx]) - 1.

    Parameters
    ----------
    q : sequence of float, length n_vars

    Returns
    -------
    numpy.ndarray, length n_groups
    """
    return group_sums(q, self.group_vars) - 1.0

  def value(self, q):
    """Sum over the groups of -lambda c + mu c^2 / 2.

    Parameters
    ----------
    q : sequence of float, length n_vars

    Returns
    -------
    float
    """
    c = self.residuals(q)
    return float(np.sum(-self.lam * c + 0.5 * self.mu * c * c))

  def gradient(self, q):
    """Gradient of value with respect to q.

    Parameters
    ----------
    q : sequence of float, length n_vars

    Returns
    -------
    numpy.ndarray, length n_vars
      mu c - lambda on each group's variables, zero elsewhere.
    """
    c = self.residuals(q)
    g = np.zeros(self.n_vars)
    for idx, ci, li, mi in zip(self.group_vars, c, self.lam, self.mu):
      g[idx] += mi * ci - li
    return g

  def hessian(self, q):
    """Hessian of value with respect to q.

    Parameters
    ----------
    q : sequence of float, length n_vars
      Accepted for a uniform interface; the Hessian does not depend on q.

    Returns
    -------
    numpy.ndarray, shape (n_vars, n_vars)
      mu on every pair of a group's variables, zero elsewhere.
    """
    H = np.zeros((self.n_vars, self.n_vars))
    for idx, mi in zip(self.group_vars, self.mu):
      H[np.ix_(idx, idx)] += mi
    return H

  def update(self, q, c_prev, alpha=1.1, eta=0.25, tol=0.01):
    """servalcat's update after an outer cycle, applied in place.

    lambda -= mu c for every group, then mu *= alpha for the groups
    with abs(c) >= max(tol, eta abs(c_prev)); the defaults are
    servalcat's.

    Parameters
    ----------
    q : sequence of float, length n_vars
      The point reached in the cycle.
    c_prev : sequence of float, length n_groups
      The residuals at the end of the previous cycle.
    alpha, eta, tol : float

    Returns
    -------
    numpy.ndarray, length n_groups
      The residuals c at q, to pass as c_prev next time.
    """
    c = self.residuals(q)
    c_prev = np.asarray(c_prev, dtype=float)
    self.lam = self.lam - self.mu * c
    grow = np.abs(c) >= np.maximum(tol, eta * np.abs(c_prev))
    self.mu = np.where(grow, self.mu * alpha, self.mu)
    return c


def initial_mu(K, group_vars, kappa=10.0):
  """Initial penalty per group from the data curvature.

  mu_g = kappa trace(K_gg) / m_g, the mean diagonal of K over the m_g
  variables of group g.

  Parameters
  ----------
  K : numpy.ndarray, shape (n_vars, n_vars)
    The weighted data curvature in the occupancy variables (the atom
    block reduced by the placement, data weight included).
  group_vars : list of list of int
  kappa : float

  Returns
  -------
  numpy.ndarray, length n_groups

  Raises
  ------
  ValueError
    When a group's reference curvature is not positive and finite; the
    message names the group.
  """
  out = []
  for g, idx in enumerate(group_vars):
    idx = list(idx)
    t = np.trace(K[np.ix_(idx, idx)]) / len(idx)
    if not np.isfinite(t) or t <= 0:
      raise ValueError("initial_mu: reference curvature %r of group %d is "
                       "not positive and finite" % (t, g))
    out.append(kappa * t)
  return np.array(out)


def project_group(q, lower, upper, total=1.0, tol=1.e-12, max_iter=200):
  """Euclidean projection of one group onto its box and sum.

  q' = clip(q - tau, lower, upper) with tau such that sum(q') = total
  within tol, found by bisection on the monotone sum.

  Parameters
  ----------
  q, lower, upper : sequence of float, the group's variables only
  total : float
    The required sum; sum(lower) <= total <= sum(upper) is required.
  tol : float
    Tolerance on the sum.
  max_iter : int
    Bisection steps.

  Returns
  -------
  q_new : numpy.ndarray, same length as q
  tau : float

  Raises
  ------
  ValueError
    When the box cannot hold the sum.
  """
  q = np.asarray(q, dtype=float)
  lower = np.asarray(lower, dtype=float)
  upper = np.asarray(upper, dtype=float)
  if lower.sum() > total + tol or upper.sum() < total - tol:
    raise ValueError("project_group: the box cannot hold the sum %g "
                     "(bounds sum to %g and %g)" % (
                       total, lower.sum(), upper.sum()))
  lo = (q - upper).min()
  hi = (q - lower).max()
  mid = 0.5 * (lo + hi)
  for it in range(max_iter):
    mid = 0.5 * (lo + hi)
    v = np.clip(q - mid, lower, upper).sum() - total
    if abs(v) <= tol:
      break
    if v > 0:
      lo = mid
    else:
      hi = mid
  return np.clip(q - mid, lower, upper), mid


def project(q, group_vars, lower, upper, total=1.0, tol=1.e-12):
  """project_group applied to every group.

  Parameters
  ----------
  q : sequence of float, length n_vars
  lower, upper : numpy.ndarray, length n_vars
  group_vars : list of list of int
    Disjoint groups; variables outside them are untouched.
  total, tol : float
    As project_group.

  Returns
  -------
  q_new : numpy.ndarray, length n_vars
  info : list of dict, one per group
    Keys group, tau, c_before, c_after (the sum minus total before and
    after) and max_shift (the largest change of a variable).
  """
  q = np.asarray(q, dtype=float)
  out = q.copy()
  info = []
  for g, idx in enumerate(group_vars):
    idx = list(idx)
    qg, tau = project_group(out[idx], lower[idx], upper[idx], total, tol)
    info.append(dict(group=g, tau=tau, c_before=q[idx].sum() - total,
                     c_after=qg.sum() - total,
                     max_shift=np.abs(qg - q[idx]).max()))
    out[idx] = qg
  return out, info


# ---------------------------------------------------------- stationarity

def tangential_gradient(g, group_vars):
  """Gradient component in the null space of the group-sum constraints.

  Parameters
  ----------
  g : sequence of float, length n_vars
  group_vars : list of list of int

  Returns
  -------
  numpy.ndarray, length n_vars
    g with each group's mean removed on the group's variables; variables
    outside the groups unchanged.
  """
  out = np.array(g, dtype=float)
  for idx in group_vars:
    idx = list(idx)
    out[idx] -= out[idx].mean()
  return out


def projected_gradient(q, g, lower, upper, tol=1.e-10):
  """Projected gradient of the box-constrained problem.

  Parameters
  ----------
  q, g : sequence of float, length n_vars
  lower, upper : numpy.ndarray, length n_vars
  tol : float
    A variable within tol of a bound counts as on it.

  Returns
  -------
  numpy.ndarray, length n_vars
    g where the variable is interior, min(g, 0) at a lower bound,
    max(g, 0) at an upper bound; zero at a stationary point of the box
    problem.
  """
  q = np.asarray(q, dtype=float)
  g = np.asarray(g, dtype=float)
  pg = g.copy()
  at_lower = q <= lower + tol
  at_upper = q >= upper - tol
  pg[at_lower] = np.minimum(g[at_lower], 0.0)
  pg[at_upper] = np.maximum(g[at_upper], 0.0)
  return pg


def constrained_stationarity(q, g, group_vars, lower, upper, tol=1.e-10):
  """Stationarity measure of min T(q) subject to the group sums and the
  box, from the gradient g of T (not of the augmented function).

  Stationarity only: the measure does not test feasibility. Check the
  group sums with group_sums and the box separately; a point can have a
  zero measure while violating the sums.

  For a variable outside the groups the violation is the projected
  gradient. In a group the free (interior) variables share a multiplier
  nu, estimated as the mean of their gradients; the violations are
  abs(g - nu) on the free variables, max(0, nu - g) at a lower bound
  (the bound multiplier g - nu must be nonnegative) and max(0, g - nu)
  at an upper bound. When no variable is free, nu is the midpoint of the
  interval [max upper-active g, min lower-active g], which minimises the
  largest violation.

  Parameters
  ----------
  q, g : sequence of float, length n_vars
  lower, upper : numpy.ndarray, length n_vars
  group_vars : list of list of int
    Disjoint groups.
  tol : float
    A variable within tol of a bound counts as on it.

  Returns
  -------
  dict
    max_violation : float, the largest per-variable violation (zero at a
    stationary point); multipliers : numpy.ndarray of the nu per group;
    per_variable : numpy.ndarray, length n_vars.
  """
  q = np.asarray(q, dtype=float)
  g = np.asarray(g, dtype=float)
  n = len(q)
  violation = np.zeros(n)
  in_group = np.zeros(n, dtype=bool)
  at_lower = q <= lower + tol
  at_upper = q >= upper - tol
  multipliers = []
  for idx in group_vars:
    idx = np.array(list(idx))
    in_group[idx] = True
    gi = g[idx]
    la = at_lower[idx]
    ua = at_upper[idx]
    free = ~(la | ua)
    if free.any():
      nu = gi[free].mean()
    else:
      hi = gi[la].min() if la.any() else np.inf
      lo = gi[ua].max() if ua.any() else -np.inf
      if np.isfinite(lo) and np.isfinite(hi):
        nu = 0.5 * (lo + hi)
      elif np.isfinite(lo):
        nu = lo
      else:
        nu = hi
    v = np.zeros(len(idx))
    v[free] = np.abs(gi[free] - nu)
    v[la] = np.maximum(0.0, nu - gi[la])
    v[ua] = np.maximum(0.0, gi[ua] - nu)
    violation[idx] = v
    multipliers.append(nu)
  rest = ~in_group
  violation[rest] = np.abs(projected_gradient(q, g, lower, upper, tol))[rest]
  return dict(max_violation=float(violation.max()) if n else 0.0,
              multipliers=np.array(multipliers), per_variable=violation)


# ----------------------------------------------------------- elimination

def elimination(group_vars, n_vars):
  """Phenix's elimination as an affine map q = C z + d.

  z keeps every variable except the last conformer of each group, which
  becomes one minus the sum of the group's other variables.

  Parameters
  ----------
  group_vars : list of list of int
    Disjoint groups, each with at least two variables.
  n_vars : int

  Returns
  -------
  C : numpy.ndarray, shape (n_vars, n_vars - n_groups)
  d : numpy.ndarray, length n_vars
    Reduced gradient C^T g, reduced Hessian C^T H C.
  """
  eliminated = {}
  for idx in group_vars:
    idx = list(idx)
    eliminated[idx[-1]] = idx[:-1]
  kept = [k for k in range(n_vars) if k not in eliminated]
  column = {}
  for j, k in enumerate(kept):
    column[k] = j
  C = np.zeros((n_vars, len(kept)))
  d = np.zeros(n_vars)
  for k in kept:
    C[k, column[k]] = 1.0
  for last, others in eliminated.items():
    d[last] = 1.0
    for k in others:
      C[last, column[k]] = -1.0
  return C, d


def reduced_gradient(g, C):
  """C^T g.

  Parameters
  ----------
  g : sequence of float, length n_vars
  C : numpy.ndarray, shape (n_vars, n_reduced), from elimination

  Returns
  -------
  numpy.ndarray, length n_reduced
  """
  return C.T @ np.asarray(g, dtype=float)


def reduced_hessian(H, C):
  """C^T H C.

  Parameters
  ----------
  H : numpy.ndarray, shape (n_vars, n_vars)
  C : numpy.ndarray, shape (n_vars, n_reduced), from elimination

  Returns
  -------
  numpy.ndarray, shape (n_reduced, n_reduced)
  """
  return C.T @ np.asarray(H, dtype=float) @ C


# ---------------------------------------------------------------- starts

def _group_direction(m, amount, rng):
  """Random zero-sum direction over m variables scaled to a largest
  entry of amount: occupancy moved between the conformers."""
  if m == 2:
    sign = 1.0 if rng.uniform() < 0.5 else -1.0
    return np.array([sign, -sign]) * amount
  t = rng.normal(size=m)
  t -= t.mean()
  return t / np.abs(t).max() * amount


def perturb_feasible(q, group_vars, lower, upper, amount, rng):
  """Perturbed start inside the box with every group sum kept at one.

  Variables outside the groups move by uniform(-amount, amount) and are
  clipped to the box; each group moves along a zero-sum direction with
  largest entry amount and is projected onto box and sum.

  Parameters
  ----------
  q : sequence of float, length n_vars
  lower, upper : numpy.ndarray, length n_vars
  group_vars : list of list of int
  amount : float
  rng : numpy.random.RandomState

  Returns
  -------
  numpy.ndarray, length n_vars
  """
  q = np.asarray(q, dtype=float)
  out = np.clip(q + rng.uniform(-amount, amount, size=len(q)), lower, upper)
  for idx in group_vars:
    idx = list(idx)
    out[idx] = q[idx] + _group_direction(len(idx), amount, rng)
  out, _ = project(out, group_vars, lower, upper)
  return out


def perturb_infeasible(q, group_vars, lower, upper, amount, target_sum,
                       rng):
  """As perturb_feasible, but each group is projected onto the sum
  target_sum instead of one, inside its box.

  Parameters
  ----------
  q : sequence of float, length n_vars
  lower, upper : numpy.ndarray, length n_vars
  group_vars : list of list of int
  amount : float
  target_sum : float
    sum(lower) <= target_sum <= sum(upper) for every group.
  rng : numpy.random.RandomState

  Returns
  -------
  numpy.ndarray, length n_vars
  """
  q = np.asarray(q, dtype=float)
  out = np.clip(q + rng.uniform(-amount, amount, size=len(q)), lower, upper)
  for idx in group_vars:
    idx = list(idx)
    out[idx] = q[idx] + _group_direction(len(idx), amount, rng)
  out, _ = project(out, group_vars, lower, upper, total=target_sum)
  return out


# ------------------------------------------------ artificial conformers

def multi_conformer_structure(xrs, sel, deltas, directions, occupancies):
  """Copy of xrs with an artificial alternate-conformer group.

  The atoms in sel become conformer 0 with occupancies[0]; for each
  k >= 1 a copy of them displaced by deltas[k-1] A along directions[k-1]
  is appended with occupancies[k].

  Parameters
  ----------
  xrs : cctbx.xray.structure
  sel : sequence of int
    Scatterer indices of conformer 0.
  deltas : sequence of float, length len(occupancies) - 1
  directions : sequence of 3-tuples, same length, Cartesian
  occupancies : sequence of float
    One per conformer.

  Returns
  -------
  structure : cctbx.xray.structure
  conformers : list of list of int
    conformers[k] are the scatterer indices of conformer k.
  """
  xs = xrs.deep_copy_scatterers()
  uc = xs.unit_cell()
  scatterers = xs.scatterers()
  conformers = [list(sel)]
  for i in sel:
    scatterers[i].occupancy = occupancies[0]
  n0 = scatterers.size()
  new = flex.xray_scatterer()
  for k in range(1, len(occupancies)):
    shift = np.array(directions[k - 1], dtype=float)
    shift = shift / np.linalg.norm(shift) * deltas[k - 1]
    for i in sel:
      sc = scatterers[i]
      site = np.array(uc.orthogonalize(sc.site)) + shift
      new.append(sc.customized_copy(site=uc.fractionalize(tuple(site)),
                                    occupancy=occupancies[k]))
    conformers.append(list(range(n0, n0 + len(sel))))
    n0 += len(sel)
  xs.add_scatterers(new)
  return xs, conformers
