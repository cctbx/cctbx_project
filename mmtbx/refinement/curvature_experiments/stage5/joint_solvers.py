# Stage 5, safeguarded solvers for the joint refinement with occupancies
# (review item R1, experiment E3 step 3; curvature_review_R1_plan.md,
# section 9 item 3). Stage 4's restrained_trials.py is left untouched so
# that its stored results stay comparable; the routines here add the
# safeguards that its damped_newton, cg_gamma and servalcat_cycles lack:
#
# - the conjugate-gradient solve tests the curvature denominator
#   p^T (A + gamma 1) p before dividing (stage 4's routine returns an
#   uphill step from diag(-1, 2) without raising gamma), treats a
#   nonpositive or near-zero value as a detection that raises gamma and
#   restarts, stops at once on nonfinite arithmetic, and returns a status
#   (converged, curvature, breakdown, limit) and the residual of the
#   system actually solved; reaching the iteration or gamma limit is never
#   reported as convergence, and no SPD certification is made before the
#   solve: a converged CG result is not treated as one;
# - the damped solve (M + nu D) d = -g is a Cholesky attempt on the
#   Jacobi-scaled matrix, nu raised from a positive restart value until
#   the factorisation succeeds, with an attempt limit and a failure
#   status; D = max(diag M, floor) with the floor a stated fraction of the
#   largest diagonal entry (M itself is never modified), and a zero or
#   nonfinite largest entry is a degeneracy status, not something cured
#   by damping;
# - the gradient handed to a solve is projected off the allowed origin
#   shifts, as stage 4 does: the data matrix has no curvature along them
#   (an exact null direction of the atomic Gauss-Newton matrix), so the
#   gradient's small component there (the bulk-solvent mask fixes the
#   origin weakly) would otherwise be amplified by 1/nu into the solved
#   direction and leak into the other variables through the matrix's
#   coupling; the step is projected again afterwards;
# - a variable pressed against a bound by the gradient (at the lower
#   bound with g > 0, at the upper bound with g < 0) is held there: the
#   system is solved on the free variables only (an active set), so that
#   the box projection does not undo the solved direction one component
#   at a time and reject it for a negative prediction;
# - a trial is tested on the displacement s = y - x after the origin
#   projection, the shift limits, the step scaling and the box projection
#   (an SPD direction can turn uphill after the box projection): s finite
#   and nonzero, g . s < 0, prediction -g . s - s^T M s / 2 above a
#   tolerance with M including the constraint curvature and excluding the
#   damping, then the actual decrease of the target at y; a rejected trial
#   restores the calculator to x (no trial is kept because it was the last
#   one tried, no rho = 1 fallback), the reason is counted, the damping is
#   raised and the solve retried up to a limit on the attempts and on the
#   damping itself (NU_MAX, GAMMA_MAX: a damping that only grows would
#   drive every later step below the resolution of x and the shifted
#   matrix into overflow), after which the cycle ends with a failure
#   status; a displacement that rounds to zero or a positive prediction
#   below the resolution of an evaluation ends the cycle at once as
#   "stalled" (more damping only shrinks the step further), which is where
#   the inner measure decides; a prediction that is not positive ("model":
#   the clipped displacement is not a descent direction of the model) is
#   retried with more damping like an evaluated trial without decrease;
# - the inner stopping rule is the box-projected gradient of the full
#   augmented objective times the characteristic shift of each variable
#   (the shift limits), the multipliers fixed; the outer rule (group
#   feasibility and the constrained stationarity of the physical
#   gradient) is a different test and is never substituted for it;
# - curvature detections, residual-growth restarts, gamma attempts,
#   factorisation failures and rejected trials are counted apart.
#
# The matrices are plain numpy arrays; the calculators follow the
# interface of scitbx.minimizers.lbfgs (x, bounds, target(), gradients())
# plus snapshot()/restore() for the restoration of a rejected trial.
import math
import time
import numpy as np
from cctbx.array_family import flex
from mmtbx.refinement.curvature_experiments.stage5 import occ_groups as OG

DIAG_FLOOR = 1.e-8          # floor on the scaling diagonal, fraction of max
NU_START = 0.1              # stage 4's initial Marquardt damping
NU_RESTART = 1.e-4          # damping restart when nu is zero
NU_FACTOR = 4.0             # raise on a failed factorisation or trial
NU_MAX_ATTEMPTS = 25        # factorisations or trials per cycle
NU_MAX = 1.e8               # damping beyond which a cycle fails (stage 4)
GAMMA_RETRY_STEP = 0.05     # gamma raised by max(gamma, this) per retry
GAMMA_MAX = 1.e8            # shift beyond which a cycle fails
CG_MAX_ATTEMPTS = 25        # CG solves per cycle
CG_TOLER = 1.e-4            # servalcat's relative residual
CG_NCYCLE = 2000            # servalcat's CG iteration limit
CG_MAX_GAMMA_CYC = 500      # servalcat's gamma cycle limit
CG_CURVATURE_TOL = 1.e-10   # p^T A p <= tol p^T p counts as a detection
PRED_TOL = 1.e-14           # prediction tolerance, relative to max(1, |f|)
INNER_TOL = 1.e-4           # inner stopping rule, target units
STALL_REASONS = set(["prediction", "zero"])   # below the resolution


# ------------------------------------------------------------- matrices

def scale_diagonal(M, fraction=DIAG_FLOOR):
  """The positive diagonal D of the damping and the Jacobi scaling.

  Parameters
  ----------
  M : numpy.ndarray, square
  fraction : float
    Entries below fraction times the largest diagonal entry are raised to
    that floor.

  Returns
  -------
  D : numpy.ndarray or None
    max(diag M, fraction max diag M); None when the largest diagonal
    entry is zero, negative or nonfinite.
  status : str
    "ok" or "degenerate".
  """
  d = np.diag(M)
  if not np.all(np.isfinite(d)):
    return None, "degenerate"
  dmax = d.max() if len(d) else 0.0
  if not dmax > 0:
    return None, "degenerate"
  return np.maximum(d, fraction * dmax), "ok"


def apply_partition(M, sets):
  """Block-diagonal partition of M over disjoint index sets.

  A direct sum of principal submatrices: positive semidefinite when M is,
  singular where a retained block is, but without the null directions of
  M that need cancellation across the blocks.

  Parameters
  ----------
  M : numpy.ndarray, square
  sets : list of sequence of int
    Every index of M in exactly one set.

  Returns
  -------
  numpy.ndarray
    M with every entry outside the diagonal blocks set to zero.
  """
  seen = []
  for idx in sets:
    seen += list(idx)
  assert sorted(seen) == list(range(len(M))), "sets must partition the index"
  out = np.zeros_like(M)
  for idx in sets:
    idx = list(idx)
    out[np.ix_(idx, idx)] = M[np.ix_(idx, idx)]
  return out


# --------------------------------------------------------------- solves

def cg_safeguarded(A, v, gamma, toler=CG_TOLER, ncycle=CG_NCYCLE,
                   max_gamma_cyc=CG_MAX_GAMMA_CYC,
                   curvature_tol=CG_CURVATURE_TOL):
  """servalcat's conjugate gradients on (A + gamma 1) dv = v with the
  curvature and breakdown checks.

  The gamma schedule is restrained_trials.cg_gamma's (src/refine/
  cgsolve.hpp): gamma is raised by a step when the iteration misbehaves
  and lowered after a convergence under a raised gamma. Added here: the
  curvature denominator p^T (A + gamma 1) p is tested before the division
  and a value at or below curvature_tol p^T p counts as a detection that
  raises gamma; nonfinite arithmetic stops the solve at once; the result
  carries a status and the residual of the system solved with gamma_used.

  Parameters
  ----------
  A : numpy.ndarray, square, symmetric (Jacobi-scaled)
  v : numpy.ndarray
  gamma : float
    The shift to start from.
  toler : float
    Relative residual for convergence.
  ncycle, max_gamma_cyc : int
    Iteration and gamma cycle limits.
  curvature_tol : float

  Returns
  -------
  dict
    dv : numpy.ndarray, the solution (zero when none was reached);
    gamma : float, the shift for the next call; gamma_used : float, the
    shift dv was computed with; status : "converged" | "curvature" |
    "breakdown" | "limit"; residual : float, ||v - (A + gamma_used) dv||
    / ||v||; n_it, gamma_cyc, curvature, growth, iteration_limit : int,
    the iterations, gamma cycles, curvature detections, residual-growth
    restarts and exhausted inner iteration loops.
  """
  n = len(v)
  dv = np.zeros(n); dv_save = np.zeros(n)
  gamma_save = 0.0; gamma_flag = False; conver_flag = False
  vnorm = math.sqrt(float(v @ v))
  test_lim = max(toler * toler * vnorm * vnorm, np.finfo(float).tiny)
  step = 0.05
  counts = dict(n_it=0, gamma_cyc=0, curvature=0, growth=0,
                iteration_limit=0)
  status = "limit"
  gamma_used = gamma
  last = None
  while counts["gamma_cyc"] < max_gamma_cyc:
    r = v - (A @ dv + gamma * dv)
    rnorm2 = float(r @ r)
    if not np.isfinite(rnorm2):
      status = "breakdown"
      break
    if rnorm2 < test_lim:
      status = "converged"; gamma_used = gamma
      break
    p = r.copy(); rho0 = rnorm2
    converged = False
    misbehaved = None
    for itr in range(ncycle):
      tmp = A @ p + gamma * p
      denom = float(p @ tmp)
      if not (np.isfinite(denom) and np.isfinite(rho0)):
        misbehaved = "breakdown"
        break
      if denom <= curvature_tol * float(p @ p):
        counts["curvature"] += 1
        misbehaved = "curvature"
        break
      alpha = rho0 / denom
      dv += alpha * p; r -= alpha * tmp
      rnorm2 = float(r @ r); counts["n_it"] += 1
      if rnorm2 < test_lim:
        converged = True; gamma_used = gamma
        if gamma_flag and not conver_flag:
          conver_flag = True; gamma_save = gamma; dv_save = dv.copy()
          gamma = max(0.0, gamma - step / 5.0); step = max(step / 1.1, 1e-4)
        elif gamma_flag:
          step *= 1.01
        break
      rho1 = rho0; rho0 = rnorm2
      if rho0 > 4 * rho1:
        counts["growth"] += 1
        misbehaved = "growth"
        step *= 1.05
        break
      p = r + (rho0 / rho1) * p
    if converged:
      status = "converged"
      break
    if misbehaved == "breakdown":
      status = "breakdown"
      break
    if misbehaved is None:
      counts["iteration_limit"] += 1
    last = misbehaved
    gamma_flag = True
    if conver_flag:
      dv = dv_save.copy(); gamma = gamma_save
    else:
      dv[:] = 0.0
    counts["gamma_cyc"] += 1
    gamma += step
  if status == "breakdown":
    dv = dv_save.copy() if conver_flag else np.zeros(n)
  elif status != "converged":
    status = "curvature" if last == "curvature" else "limit"
  r = v - (A @ dv + gamma_used * dv)
  rnorm = math.sqrt(float(r @ r)) if np.all(np.isfinite(r)) else np.inf
  residual = rnorm / vnorm if vnorm > 0 else rnorm
  out = dict(dv=dv, gamma=gamma, gamma_used=gamma_used, status=status,
             residual=residual)
  out.update(counts)
  return out


def damped_solve(M, g, nu, D, restart=NU_RESTART, factor=NU_FACTOR,
                 max_attempts=NU_MAX_ATTEMPTS):
  """Solve (M + nu D) d = -g by a Cholesky attempt on the D-scaled
  matrix, nu raised until the factorisation succeeds.

  Parameters
  ----------
  M : numpy.ndarray, square, symmetric
  g : numpy.ndarray
  nu : float
    The damping to start from; zero restarts at `restart`.
  D : numpy.ndarray
    The positive diagonal of scale_diagonal.
  restart, factor : float
  max_attempts : int

  Returns
  -------
  dict
    d : numpy.ndarray or None; nu : float, the damping used (or reached);
    n_fail : int, the failed factorisations; status : "ok" |
    "factorisation" (attempts exhausted) | "breakdown" (nonfinite d).
  """
  s = 1.0 / np.sqrt(D)
  As = s[:, None] * M * s[None, :]
  gs = s * g
  eye = np.eye(len(g))
  n_fail = 0
  while True:
    try:
      L = np.linalg.cholesky(As + nu * eye)
    except np.linalg.LinAlgError:
      n_fail += 1
      if n_fail >= max_attempts:
        return dict(d=None, nu=nu, n_fail=n_fail, status="factorisation")
      nu = restart if nu == 0.0 else nu * factor
      continue
    ds = np.linalg.solve(L.T, np.linalg.solve(L, -gs))
    d = s * ds
    if not np.all(np.isfinite(d)):
      return dict(d=None, nu=nu, n_fail=n_fail, status="breakdown")
    return dict(d=d, nu=nu, n_fail=n_fail, status="ok")


# ---------------------------------------------------------------- trials

def trial_point(x, d, scale, proj, limits, lower, upper):
  """The trial point from a solved direction: origin projection, shift
  limits, step scaling, box projection, in that order.

  Parameters
  ----------
  x : numpy.ndarray
    The accepted point.
  d : numpy.ndarray
    The solved direction.
  scale : float
    The step scaling (1, 1/2, 1/4 in servalcat's rule).
  proj : callable
    The origin-shift projector on vectors of x's length.
  limits : numpy.ndarray
    The largest allowed shift per variable.
  lower, upper : numpy.ndarray
    The box.

  Returns
  -------
  numpy.ndarray
    y; the displacement actually proposed is y - x.
  """
  s = proj(np.asarray(d, dtype=float))
  s = np.clip(s, -limits, limits) * scale
  return np.clip(x + s, lower, upper)


def displacement_test(s, g, M, pred_tol):
  """The tests on a displacement before the target is evaluated.

  Parameters
  ----------
  s : numpy.ndarray
    y - x after every projection and clipping.
  g : numpy.ndarray
    The supplied gradient at x.
  M : numpy.ndarray
    The matrix of the model, constraint curvature included, damping
    excluded.
  pred_tol : float
    The smallest acceptable predicted decrease.

  Returns
  -------
  dict
    ok : bool; reason : None | "nonfinite" | "zero" | "uphill" | "model"
    (pred <= 0) | "prediction" (0 < pred <= pred_tol); slope : float,
    g . s; pred : float, -g . s - s^T M s / 2.
  """
  if not np.all(np.isfinite(s)):
    return dict(ok=False, reason="nonfinite", slope=None, pred=None)
  if not np.any(s):
    return dict(ok=False, reason="zero", slope=0.0, pred=0.0)
  slope = float(g @ s)
  pred = float(-slope - 0.5 * s @ (M @ s))
  if slope >= 0:
    return dict(ok=False, reason="uphill", slope=slope, pred=pred)
  if not pred > 0:
    return dict(ok=False, reason="model", slope=slope, pred=pred)
  if not pred > pred_tol:
    return dict(ok=False, reason="prediction", slope=slope, pred=pred)
  return dict(ok=True, reason=None, slope=slope, pred=pred)


# -------------------------------------------------------------- measures

def free_variables(x, g, lower, upper, tol=1.e-10):
  """The variables a step may move: not at a bound, or at a bound with
  the gradient pointing into the box.

  Parameters
  ----------
  x, g : numpy.ndarray
  lower, upper : numpy.ndarray
  tol : float
    A variable within tol of a bound counts as on it.

  Returns
  -------
  numpy.ndarray of bool
  """
  at_lower = x <= lower + tol
  at_upper = x >= upper - tol
  return ~((at_lower & (g > 0)) | (at_upper & (g < 0)))


def inner_measure(x, g, lower, upper, limits):
  """The inner stopping measure: the largest entry of the box-projected
  gradient times the characteristic shift of its variable.

  Parameters
  ----------
  x, g : numpy.ndarray
    The point and the gradient of the augmented objective on the
    variables being optimised.
  lower, upper : numpy.ndarray
  limits : numpy.ndarray
    The shift limits, so that the measure is in target units.

  Returns
  -------
  float
  """
  if len(x) == 0:
    return 0.0
  pg = OG.projected_gradient(x, g, lower, upper)
  return float(np.abs(pg * limits).max())


def outer_measure(q, g_phys, al, lower, upper):
  """The outer measures on the occupancy variables: group feasibility and
  the constrained stationarity of the physical gradient.

  Parameters
  ----------
  q : numpy.ndarray
  g_phys : numpy.ndarray
    The gradient of the physical target (without the augmented terms).
  al : occ_groups.augmented_lagrangian
  lower, upper : numpy.ndarray

  Returns
  -------
  dict
    residual_max : float, max |sum q - 1| over the groups (zero without
    groups); stationarity : float, occ_groups.constrained_stationarity's
    max_violation; multipliers : numpy.ndarray, its nu per group.
  """
  c = al.residuals(q)
  st = OG.constrained_stationarity(q, g_phys, al.group_vars, lower, upper)
  return dict(residual_max=float(np.abs(c).max()) if len(c) else 0.0,
              stationarity=st["max_violation"],
              multipliers=st["multipliers"])


class diagnostics(object):
  """Counters and per-cycle rows of the solver drivers.

  Attributes
  ----------
  counts : dict
    matrix, accepted, factorisation_failures, cg_curvature, cg_growth,
    cg_iteration_limit, cg_gamma_cycles, cg_iterations, cg_not_converged
    : int; matrix_time, solve_time : float, seconds spent in the matrix
    builds and in the damped or conjugate-gradient solves (retries
    included), cumulative over the object's life; rejected : dict of
    reason -> int.
  rows : list of dict
    One per cycle: accepted and, when accepted, pred, actual, rho, slope,
    step, measure (the inner measure at the cycle's start) and the
    damping (nu) or shift (gamma) used.
  """

  def __init__(self):
    self.counts = dict(matrix=0, accepted=0, factorisation_failures=0,
                       cg_curvature=0, cg_growth=0, cg_iteration_limit=0,
                       cg_gamma_cycles=0, cg_iterations=0,
                       cg_not_converged=0, matrix_time=0.0, solve_time=0.0,
                       rejected={})
    self.rows = []

  def count(self, name, k=1):
    """Add to a counter.

    Parameters
    ----------
    name : str
      A key of counts other than rejected.
    k : int or float
      The increment.
    """
    self.counts[name] += k

  def reject(self, reason):
    """Count a rejected trial.

    Parameters
    ----------
    reason : str
      displacement_test's reason or "no decrease".
    """
    self.counts["rejected"][reason] = self.counts["rejected"].get(reason, 0) + 1

  def cycle(self, **row):
    """Record a cycle.

    Parameters
    ----------
    **row
      The cycle's entries (see rows).
    """
    self.rows.append(row)


# ---------------------------------------------------------------- cycles

def _evaluate(calc, y, f, snap, diag):
  """Evaluate the trial y; on no decrease restore the snapshot. Returns
  the new target or None."""
  calc.update(flex.double(y))
  f_new = calc.target()
  if np.isfinite(f_new) and f_new < f:
    return f_new
  calc.restore(snap)
  diag.reject("no decrease")
  return None


def damped_cycles(calc, build, limits, proj, state, diag, n_cycles, budget,
                  tol=INNER_TOL):
  """Damped Gauss-Newton cycles with the safeguards of the header.

  Parameters
  ----------
  calc : calculator
    x, lower_bound, upper_bound, update(x), target(), gradients(),
    snapshot(), restore(snap).
  build : callable
    Returns the matrix M at the current point (constraint curvature
    included, damping excluded).
  limits : numpy.ndarray
    The shift limits of the variables.
  proj : callable
    The origin-shift projector.
  state : dict
    Carries "nu" across calls.
  diag : diagnostics
  n_cycles : int
  budget : int
    Evaluations allowed in this call (rejected trials included).
  tol : float
    The inner stopping rule.

  Returns
  -------
  dict
    status : "converged" | "budget" | "failed" (no acceptable trial) |
    "stalled" (every attempt rejected before an evaluation, for a
    negligible prediction or a zero displacement) |
    "factorisation" | "breakdown" | "degenerate"; n_accepted, n_eval :
    int; measure : float, the inner measure at the last point tested.
  """
  nu = min(state.get("nu", NU_START), NU_MAX)
  lower = np.array(calc.lower_bound); upper = np.array(calc.upper_bound)
  n_eval = 0; n_accepted = 0
  status = None; measure = None
  for cyc in range(n_cycles):
    x = np.array(calc.x); f = calc.target(); g = np.array(calc.gradients())
    measure = inner_measure(x, g, lower, upper, limits)
    if measure < tol:
      status = "converged"
      break
    if n_eval >= budget:
      status = "budget"
      break
    t0 = time.time()
    M = build()
    diag.count("matrix"); diag.count("matrix_time", time.time() - t0)
    free = free_variables(x, g, lower, upper)
    Mf = M[np.ix_(free, free)]
    D, scale_status = scale_diagonal(Mf)
    if D is None:
      status = "degenerate"
      break
    gp = proj(g)
    snap = calc.snapshot()
    pred_tol = PRED_TOL * max(1.0, abs(f))
    accepted = None
    reasons = set()
    for attempt in range(NU_MAX_ATTEMPTS):
      t0 = time.time()
      sol = damped_solve(Mf, gp[free], nu, D)
      diag.count("solve_time", time.time() - t0)
      diag.count("factorisation_failures", sol["n_fail"])
      nu = sol["nu"]
      if sol["status"] != "ok":
        status = sol["status"]
        break
      d = np.zeros(len(x)); d[free] = sol["d"]
      y = trial_point(x, d, 1.0, proj, limits, lower, upper)
      s = y - x
      test = displacement_test(s, g, M, pred_tol)
      if not test["ok"]:
        diag.reject(test["reason"]); reasons.add(test["reason"])
        if test["reason"] in STALL_REASONS:
          break
        nu = restart_nu(nu)
        if nu > NU_MAX:
          break
        continue
      if n_eval >= budget:
        status = "budget"
        break
      f_new = _evaluate(calc, y, f, snap, diag); n_eval += 1
      if f_new is None:
        reasons.add("no decrease")
        nu = restart_nu(nu)
        if nu > NU_MAX:
          break
        continue
      accepted = dict(pred=test["pred"], actual=f - f_new,
                      rho=(f - f_new) / test["pred"], slope=test["slope"],
                      step=float(np.abs(s).max()), nu=nu, measure=measure)
      break
    if accepted is None:
      if status is None:
        status = "stalled" if reasons <= STALL_REASONS else "failed"
      diag.cycle(accepted=False, status=status, nu=nu)
      break
    n_accepted += 1; diag.count("accepted")
    if accepted["rho"] > 0.75:
      nu = max(nu / 3.0, 1.e-12)
    elif accepted["rho"] < 0.25:
      nu *= 2.0
    diag.cycle(accepted=True, **accepted)
  state["nu"] = nu
  if status is None:
    x = np.array(calc.x); g = np.array(calc.gradients())
    measure = inner_measure(x, g, lower, upper, limits)
    status = "converged" if measure < tol else "budget"
  return dict(status=status, n_accepted=n_accepted, n_eval=n_eval,
              measure=measure)


def restart_nu(nu):
  """The damping after a rejected trial.

  Parameters
  ----------
  nu : float

  Returns
  -------
  float
    NU_RESTART when nu is zero, else nu times NU_FACTOR.
  """
  return NU_RESTART if nu == 0.0 else nu * NU_FACTOR


def restart_gamma(gamma):
  """The shift after a rejected trial or an unconverged solve.

  Parameters
  ----------
  gamma : float

  Returns
  -------
  float
    The larger of twice gamma and gamma plus GAMMA_RETRY_STEP.
  """
  return max(2.0 * gamma, gamma + GAMMA_RETRY_STEP)


def cg_cycles(calc, build, limits, proj, state, diag, n_cycles, budget,
              tol=INNER_TOL):
  """Safeguarded servalcat-style cycles: Jacobi scaling, cg_safeguarded,
  the shift limits, the step scaling 1, 1/2, 1/4 and the acceptance rule
  of the header; the shift is raised and the solve repeated when every
  scale is rejected.

  Parameters
  ----------
  As damped_cycles; state carries "gamma".

  Returns
  -------
  dict
    As damped_cycles.
  """
  gamma = min(state.get("gamma", 0.0), GAMMA_MAX)
  lower = np.array(calc.lower_bound); upper = np.array(calc.upper_bound)
  n_eval = 0; n_accepted = 0
  status = None; measure = None
  for cyc in range(n_cycles):
    x = np.array(calc.x); f = calc.target(); g = np.array(calc.gradients())
    measure = inner_measure(x, g, lower, upper, limits)
    if measure < tol:
      status = "converged"
      break
    if n_eval >= budget:
      status = "budget"
      break
    t0 = time.time()
    M = build()
    diag.count("matrix"); diag.count("matrix_time", time.time() - t0)
    free = free_variables(x, g, lower, upper)
    Mf = M[np.ix_(free, free)]
    D, scale_status = scale_diagonal(Mf)
    if D is None:
      status = "degenerate"
      break
    s_scale = 1.0 / np.sqrt(D)
    As = s_scale[:, None] * Mf * s_scale[None, :]
    vs = s_scale * proj(g)[free]
    snap = calc.snapshot()
    pred_tol = PRED_TOL * max(1.0, abs(f))
    accepted = None
    reasons = set()
    for attempt in range(CG_MAX_ATTEMPTS):
      t0 = time.time()
      res = cg_safeguarded(As, vs, gamma)
      diag.count("solve_time", time.time() - t0)
      diag.count("cg_curvature", res["curvature"])
      diag.count("cg_growth", res["growth"])
      diag.count("cg_iteration_limit", res["iteration_limit"])
      diag.count("cg_gamma_cycles", res["gamma_cyc"])
      diag.count("cg_iterations", res["n_it"])
      gamma = res["gamma"]
      if res["status"] == "breakdown":
        status = "breakdown"
        break
      if res["status"] != "converged":
        diag.count("cg_not_converged")
        gamma = restart_gamma(gamma)
        continue
      d = np.zeros(len(x)); d[free] = -(s_scale * res["dv"])
      stall = False
      for scale in (1.0, 0.5, 0.25):
        y = trial_point(x, d, scale, proj, limits, lower, upper)
        s = y - x
        test = displacement_test(s, g, M, pred_tol)
        if not test["ok"]:
          diag.reject(test["reason"]); reasons.add(test["reason"])
          if test["reason"] in STALL_REASONS:
            stall = True
            break
          continue
        if n_eval >= budget:
          status = "budget"
          break
        f_new = _evaluate(calc, y, f, snap, diag); n_eval += 1
        if f_new is None:
          reasons.add("no decrease")
          continue
        accepted = dict(pred=test["pred"], actual=f - f_new,
                        rho=(f - f_new) / test["pred"], slope=test["slope"],
                        step=float(np.abs(s).max()), gamma=res["gamma_used"],
                        scale=scale, cg_iterations=res["n_it"],
                        cg_residual=res["residual"], measure=measure)
        break
      if accepted is not None or status == "budget" or stall:
        break
      gamma = restart_gamma(gamma)
      if gamma > GAMMA_MAX:
        break
    if accepted is None:
      if status is None:
        status = "stalled" if reasons <= STALL_REASONS else "failed"
      diag.cycle(accepted=False, status=status, gamma=gamma)
      break
    n_accepted += 1; diag.count("accepted")
    diag.cycle(accepted=True, **accepted)
  state["gamma"] = gamma
  if status is None:
    x = np.array(calc.x); g = np.array(calc.gradients())
    measure = inner_measure(x, g, lower, upper, limits)
    status = "converged" if measure < tol else "budget"
  return dict(status=status, n_accepted=n_accepted, n_eval=n_eval,
              measure=measure)


def run_lbfgsb(calc, budget, factr=None, pgtol=None, limits=None,
               tol=INNER_TOL):
  """L-BFGS-B on the calculator's box (scitbx.lbfgsb.run's loop, from
  the calculator's current evaluation), with a hard evaluation budget
  and the core's termination reported instead of assumed. With shift
  limits the run also stops where the matrix solvers stop: at a new best
  point whose inner measure is below tol.

  The budget is checked before every evaluation the core requests, so a
  line search cannot overrun it. On every exit (the core's termination,
  the budget, an exception) the calculator is restored to the best point
  it evaluated, x, target and gradient in agreement: the core writes its
  next trial into x before asking for its evaluation and restores its own
  x after an abnormal line search, never the calculator's state, so the
  restoration is unconditional.

  Parameters
  ----------
  calc : calculator
    As damped_cycles, with bound_flags; x is updated in place.
  budget : int
    The evaluations allowed in this call.
  factr, pgtol : float or None
    The core's stopping parameters (relative reduction of f in units of
    the machine precision; projected gradient); None for its defaults,
    1e7 and 1e-5.
  limits : numpy.ndarray or None
    inner_measure's shift limits, one per variable; None for the core's
    stop alone.
  tol : float
    The inner tolerance, with limits.

  Returns
  -------
  dict
    status : "terminated" (the core stopped; task says how) | "budget" |
    "converged" (the inner measure at the best point below tol) |
    "error"; task : str, the core's final task string; error : str or
    None; n_calls : int, the evaluations made.
  """
  from scitbx import lbfgsb
  x = calc.x
  core = lbfgsb.minimizer(n=x.size(), l=calc.lower_bound, u=calc.upper_bound,
                          nbd=calc.bound_flags, factr=factr, pgtol=pgtol)
  f = calc.target(); g = calc.gradients()
  best_f = f; best = calc.snapshot()
  n_calls = 0; error = None; status = "terminated"
  try:
    while True:
      if core.process(x, f, g):
        if n_calls >= budget:
          status = "budget"
          break
        calc.update(x)
        f = calc.target(); g = calc.gradients()
        n_calls += 1
        if f < best_f:
          best_f = f; best = calc.snapshot()
          if limits is not None and inner_measure(
              np.array(x), np.array(g), np.array(calc.lower_bound),
              np.array(calc.upper_bound), limits) < tol:
            status = "converged"
            break
        continue
      if core.is_terminated():
        break
  except RuntimeError as e:
    error = str(e); status = "error"
  calc.restore(best)
  return dict(status=status, task=core.task(), error=error, n_calls=n_calls)
