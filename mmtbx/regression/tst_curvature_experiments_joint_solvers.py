# The safeguarded solvers of
# mmtbx.refinement.curvature_experiments.stage5.joint_solvers on
# constructed matrices and quadratic calculators (review item R1,
# experiment E3 step 3, curvature_review_R1_plan.md section 9): the
# diagonal floor and its degeneracy status, the principal-block partition
# and the null directions it keeps or loses, the conjugate-gradient solve
# with curvature, near-zero and nonfinite detection (stage 4's routine
# returns an uphill step on the reviewer's probe), the damped solve by
# Cholesky attempts, the acceptance test on the displacement after the box
# projection (an SPD direction that turns uphill), the inner and outer
# stopping rules on the reviewer's quadratic, the cycle drivers (gain
# ratio from the projected displacement, restoration after every trial is
# rejected, negative-curvature encounters counted, degenerate scale) and
# the L-BFGS-B driver's status.
import numpy as np
from cctbx.array_family import flex
from libtbx.utils import format_cpu_times
from mmtbx.regression.tst_curvature_experiments_atom_blocks import assert_close
from mmtbx.refinement.curvature_experiments.stage4 import (
  restrained_trials as RT)
from mmtbx.refinement.curvature_experiments.stage5 import occ_groups as OG
from mmtbx.refinement.curvature_experiments.stage5 import joint_solvers as JS

IDENTITY = lambda v: v


class quadratic(object):
  """f = x^T H x / 2 + b^T x on a box, with the calculator interface the
  solvers need (x, bounds, target(), gradients(), snapshot(), restore())
  and a count of the evaluations."""

  def __init__(self, H, b, x0, lower, upper):
    self.H = np.array(H, dtype=float); self.b = np.array(b, dtype=float)
    self.lower_bound = flex.double(list(lower))
    self.upper_bound = flex.double(list(upper))
    self.bound_flags = flex.int(len(x0), 2)
    self.n_eval = 0
    self.update(flex.double(list(x0)))

  def update(self, x):
    self.x = x
    xa = np.array(x)
    self.t = 0.5 * xa @ self.H @ xa + self.b @ xa
    self.g = flex.double(self.H @ xa + self.b)
    self.n_eval += 1

  def target(self): return self.t
  def gradients(self): return self.g

  def snapshot(self):
    return (self.x.deep_copy(), self.t, self.g.deep_copy())

  def restore(self, snap):
    self.x = snap[0].deep_copy(); self.t = snap[1]
    self.g = snap[2].deep_copy()


class stubborn(quadratic):
  """Constant target with a nonzero reported gradient: no trial can
  decrease it, so every attempt must be rejected and the state restored."""

  def update(self, x):
    self.x = x
    self.t = 1.0
    self.g = flex.double([1.0] * len(x))
    self.n_eval += 1


class rejecting(quadratic):
  """Every point but the start is worse (a discontinuous target with a
  constant reported gradient), so a line search must fail: the wrapper
  has to leave the calculator at the start, x, target and gradient in
  agreement."""

  def __init__(self, x0, lower, upper):
    self.start = np.array(x0, dtype=float)
    quadratic.__init__(self, np.eye(2), [0.0, 0.0], x0, lower, upper)

  def update(self, x):
    self.x = x
    self.t = 1.0 if np.array_equal(np.array(x), self.start) else 2.0
    self.g = flex.double([1.0, 1.0])
    self.n_eval += 1


def exercise_scaling():
  D, status = JS.scale_diagonal(np.zeros((2, 2)))
  assert D is None and status == "degenerate", (D, status)
  D, status = JS.scale_diagonal(np.array([[np.nan, 0.0], [0.0, 1.0]]))
  assert D is None and status == "degenerate", (D, status)
  D, status = JS.scale_diagonal(np.array([[-1.0, 0.0], [0.0, -2.0]]))
  assert D is None and status == "degenerate", (D, status)
  D, status = JS.scale_diagonal(np.diag([1.0, 0.0]))
  assert status == "ok"
  assert_close(D, [1.0, JS.DIAG_FLOOR], eps=1.e-15)
  D, status = JS.scale_diagonal(np.diag([2.0, 1.e-20, -0.5]))
  assert_close(D, [2.0, 2 * JS.DIAG_FLOOR, 2 * JS.DIAG_FLOOR], eps=1.e-15)


def exercise_partition():
  # the reviewer's example: a null direction that needs cancellation across
  # the blocks is lost (singleton partition of [[1, -1], [-1, 1]])
  M = np.array([[1.0, -1.0], [-1.0, 1.0]])
  assert abs(np.linalg.eigvalsh(M)[0]) < 1.e-12
  P = JS.apply_partition(M, [[0], [1]])
  assert_close(P, np.eye(2), eps=1.e-15)
  # a null direction inside a retained block survives, the matrix stays PSD
  # and is singular
  M = np.array([[1.0, -1.0, 0.5], [-1.0, 1.0, 0.5], [0.5, 0.5, 1.0]])
  P = JS.apply_partition(M, [[0, 1], [2]])
  assert_close(P, [[1, -1, 0], [-1, 1, 0], [0, 0, 1]], eps=1.e-15)
  w = np.linalg.eigvalsh(P)
  assert abs(w[0]) < 1.e-12 and w[1] > 0, w
  assert_close(P @ np.array([1.0, 1.0, 0.0]), np.zeros(3), eps=1.e-12)
  # every index exactly once, in any order
  P = JS.apply_partition(np.ones((4, 4)), [[3, 1], [0], [2]])
  expected = np.zeros((4, 4))
  for s in ([3, 1], [0], [2]):
    expected[np.ix_(s, s)] = 1
  assert_close(P, expected, eps=1.e-15)


def exercise_cg():
  # the reviewer's probe: stage 4's routine returns an uphill step from an
  # indefinite matrix without raising gamma
  A = np.diag([-1.0, 2.0]); v = np.array([1.0, 0.0])
  dv, gamma, its = RT.cg_gamma(A, v, 0.0)
  assert gamma == 0.0 and v @ dv < 0, (dv, gamma, its)
  # the safeguarded solve detects the curvature, raises gamma and converges
  # to a descent step (the step is -dv in the stage-4 convention)
  res = JS.cg_safeguarded(A, v, 0.0)
  assert res["status"] == "converged", res
  assert res["curvature"] >= 1 and res["gamma_used"] > 1.0, res
  assert v @ res["dv"] > 0, res
  r = v - (A @ res["dv"] + res["gamma_used"] * res["dv"])
  assert_close(res["residual"], np.linalg.norm(r) / np.linalg.norm(v),
               eps=1.e-12)
  assert res["residual"] < JS.CG_TOLER
  # a near-zero curvature denominator counts as a detection
  res = JS.cg_safeguarded(np.diag([0.0, 1.0]), v, 0.0, max_gamma_cyc=1)
  assert res["status"] == "curvature" and res["curvature"] == 1, res
  assert res["gamma_cyc"] == 1 and not np.any(res["dv"]), res
  # nonfinite arithmetic is a breakdown, reported at once
  res = JS.cg_safeguarded(np.array([[np.nan, 0.0], [0.0, 1.0]]), v, 0.0)
  assert res["status"] == "breakdown" and res["gamma_cyc"] == 0, res
  assert res["gamma"] == 0.0 and not np.any(res["dv"]), res
  # an exhausted gamma budget is not convergence
  res = JS.cg_safeguarded(A, v, 0.0, max_gamma_cyc=5)
  assert res["status"] == "curvature" and res["gamma_cyc"] == 5, res
  assert_close(res["gamma"], 5 * 0.05, eps=1.e-12)
  # a positive definite system converges without touching gamma
  A = np.array([[2.0, 0.5], [0.5, 1.0]]); v = np.array([1.0, 2.0])
  res = JS.cg_safeguarded(A, v, 0.0)
  assert res["status"] == "converged" and res["gamma"] == 0.0, res
  assert res["curvature"] == 0 and res["growth"] == 0, res
  assert_close(res["dv"], np.linalg.solve(A, v), eps=1.e-3)
  assert res["residual"] < JS.CG_TOLER


def exercise_damped_solve():
  M = np.array([[1.0, 2.0], [2.0, 1.0]])
  assert np.linalg.eigvalsh(M)[0] < 0
  g = np.array([0.3, -0.7])
  D, status = JS.scale_diagonal(M)
  res = JS.damped_solve(M, g, 0.0, D)
  assert res["status"] == "ok", res
  assert res["n_fail"] == 8, res
  assert_close(res["nu"], JS.NU_RESTART * JS.NU_FACTOR ** 7, eps=1.e-12)
  assert g @ res["d"] < 0, res
  assert_close((M + res["nu"] * np.diag(D)) @ res["d"], -g, eps=1.e-10)
  res = JS.damped_solve(M, g, 0.0, D, max_attempts=3)
  assert res["status"] == "factorisation" and res["n_fail"] == 3, res
  M = np.array([[2.0, 0.5], [0.5, 1.0]])
  res = JS.damped_solve(M, g, 0.0, D)
  assert res["status"] == "ok" and res["n_fail"] == 0 and res["nu"] == 0.0
  assert_close(res["d"], -np.linalg.solve(M, g), eps=1.e-12)


def exercise_displacement():
  # the reviewer's counterexample: an SPD direction uphill after the box
  # projection
  M = np.array([[5.0, -3.0], [-3.0, 2.0]]); g = np.array([-2.0, 1.0])
  x = np.array([1.0, 0.5]); lower = np.zeros(2); upper = np.ones(2)
  d = np.linalg.solve(M, -g)
  assert_close(d, [1.0, 1.0], eps=1.e-12)
  assert g @ d < 0
  y = JS.trial_point(x, d, 1.0, IDENTITY, np.ones(2), lower, upper)
  s = y - x
  assert_close(s, [0.0, 0.5], eps=1.e-12)
  t = JS.displacement_test(s, g, M, 1.e-12)
  assert not t["ok"] and t["reason"] == "uphill", t
  assert_close(t["slope"], 0.5, eps=1.e-12)
  assert_close(t["pred"], -0.75, eps=1.e-12)
  # zero displacement at the corner
  y = JS.trial_point(np.ones(2), d, 1.0, IDENTITY, np.ones(2), lower, upper)
  t = JS.displacement_test(y - np.ones(2), g, M, 1.e-12)
  assert not t["ok"] and t["reason"] == "zero", t
  t = JS.displacement_test(np.array([np.nan, 0.0]), g, M, 1.e-12)
  assert not t["ok"] and t["reason"] == "nonfinite", t
  # a negligible prediction
  t = JS.displacement_test(np.array([1.e-20, 1.e-20]), np.array([-1.0, -1.0]),
                           M, 1.e-12)
  assert not t["ok"] and t["reason"] == "prediction", t
  # a descent slope whose model decrease is not positive (a clipped step)
  t = JS.displacement_test(np.array([0.0, 2.0]), np.array([2.0, -1.0]), M,
                           1.e-12)
  assert not t["ok"] and t["reason"] == "model", t
  assert_close(t["slope"], -2.0, eps=1.e-12)
  assert_close(t["pred"], -2.0, eps=1.e-12)
  # the shift limits and the scaling apply before the box
  y = JS.trial_point(np.array([0.5, 0.5]), np.array([3.0, -3.0]), 0.5,
                     IDENTITY, np.array([1.0, 0.25]), lower, upper)
  assert_close(y, [1.0, 0.375], eps=1.e-12)
  # the origin projector applies first
  proj = lambda v: v - np.mean(v)
  y = JS.trial_point(np.array([0.5, 0.5]), np.array([0.3, 0.1]), 1.0, proj,
                     np.ones(2), lower, upper)
  assert_close(y, [0.6, 0.4], eps=1.e-12)
  # an accepted displacement
  H = np.eye(2); g = H @ np.array([0.9, 0.9]) + np.array([-2.0, -2.0])
  y = JS.trial_point(np.array([0.9, 0.9]), np.array([1.1, 1.1]), 1.0,
                     IDENTITY, np.ones(2), lower, upper)
  t = JS.displacement_test(y - np.array([0.9, 0.9]), g, H, 1.e-12)
  assert t["ok"], t
  assert_close(t["slope"], -0.22, eps=1.e-12)
  assert_close(t["pred"], 0.21, eps=1.e-12)


def exercise_measures():
  lower = np.zeros(2); upper = np.ones(2); limits = np.ones(2)
  # inner: the box-projected gradient times the characteristic shift
  assert_close(JS.inner_measure(np.array([0.5, 0.5]), np.array([-0.3, -0.3]),
                                lower, upper, limits), 0.3, eps=1.e-12)
  assert_close(JS.inner_measure(np.array([0.0, 0.5]), np.array([0.4, 0.0]),
                                lower, upper, limits), 0.0, eps=1.e-12)
  assert_close(JS.inner_measure(np.array([0.0, 0.5]), np.array([0.4, 0.1]),
                                lower, upper, np.array([1.0, 0.5])),
               0.05, eps=1.e-12)
  # the reviewer's quadratic separates the inner and the outer rule
  al = OG.augmented_lagrangian([[0, 1]], 2, lam=[0.0], mu=[1.0])
  for q, inner, residual in (([0.5, 0.5], 0.3, 0.0),
                             ([0.6, 0.6], 0.0, 0.2)):
    q = np.array(q)
    g_phys = q - 0.8
    g_aug = g_phys + al.gradient(q)
    assert abs(JS.inner_measure(q, g_aug, lower, upper, limits) - inner) < \
      1.e-12
    outer = JS.outer_measure(q, g_phys, al, lower, upper)
    assert abs(outer["residual_max"] - residual) < 1.e-12, outer
    assert abs(outer["stationarity"]) < 1.e-12, outer


def run_damped(calc, build, n_cycles=20, budget=200, **kw):
  diag = JS.diagnostics()
  state = {}
  res = JS.damped_cycles(calc, build, np.ones(len(calc.x)), IDENTITY, state,
                         diag, n_cycles, budget, **kw)
  return res, diag, state


def exercise_damped_cycles():
  lower = np.zeros(2); upper = np.ones(2)
  # a positive definite quadratic with an interior minimum converges
  H = np.array([[2.0, 0.5], [0.5, 1.0]]); b = np.array([-1.0, -1.0])
  calc = quadratic(H, b, [0.9, 0.1], lower, upper)
  res, diag, state = run_damped(calc, lambda: H, tol=1.e-6)
  assert res["status"] == "converged", res
  assert_close(np.array(calc.x), np.linalg.solve(H, -b), eps=1.e-5)
  assert all(row["accepted"] for row in diag.rows), diag.rows
  assert diag.counts["matrix"] == len(diag.rows) + 1 or \
    diag.counts["matrix"] == len(diag.rows), (diag.counts, len(diag.rows))
  assert "nu" in state and state["nu"] > 0
  # a tolerance below what an evaluation can confirm: the predicted
  # decrease is negligible and the cycle reports a stall, not a failure
  res, diag, state = run_damped(calc, lambda: H, tol=1.e-12)
  assert res["status"] == "stalled", res
  assert set(diag.counts["rejected"]) <= JS.STALL_REASONS, diag.counts
  assert "prediction" in diag.counts["rejected"], diag.counts
  # the gain ratio uses the displacement after the box projection: with the
  # exact Hessian the actual decrease equals the prediction
  calc = quadratic(np.eye(2), [-2.0, -2.0], [0.9, 0.9], lower, upper)
  res, diag, state = run_damped(calc, lambda: np.eye(2), n_cycles=1)
  row = diag.rows[0]
  assert row["accepted"], row
  assert_close(np.array(calc.x), [1.0, 1.0], eps=1.e-12)
  assert_close(row["pred"], 0.21, eps=1.e-12)
  assert_close(row["actual"], 0.21, eps=1.e-12)
  assert_close(row["rho"], 1.0, eps=1.e-10)
  # an indefinite matrix handed to the solver: factorisations fail until
  # the shift makes it definite, every accepted trial decreases the target
  H = np.array([[1.0, 2.0], [2.0, 1.0]]); b = np.array([0.1, -0.1])
  assert np.linalg.eigvalsh(H)[0] < 0
  calc = quadratic(H, b, [0.2, 0.3], -np.ones(2), np.ones(2))
  f0 = calc.target()
  res, diag, state = run_damped(calc, lambda: H)
  assert res["status"] in ("converged", "budget"), res
  assert diag.counts["factorisation_failures"] > 0, diag.counts
  accepted = [row for row in diag.rows if row["accepted"]]
  assert accepted and all(row["actual"] > 0 for row in accepted)
  assert calc.target() < f0
  # every trial rejected: the state is restored and the failure reported
  calc = stubborn(np.eye(2), [0.0, 0.0], [0.5, 0.5], lower, upper)
  x0 = np.array(calc.x); t0 = calc.target(); n0 = calc.n_eval
  res, diag, state = run_damped(calc, lambda: np.eye(2))
  assert res["status"] == "failed", res
  assert_close(np.array(calc.x), x0, eps=0.0)
  assert calc.target() == t0
  rejected = diag.counts["rejected"]
  assert sum(rejected.values()) <= JS.NU_MAX_ATTEMPTS, rejected
  assert rejected["no decrease"] >= 10, rejected   # until nu exceeds NU_MAX
  assert state["nu"] > JS.NU_MAX, state
  assert calc.n_eval == n0 + rejected["no decrease"], (calc.n_eval, n0)
  # a carried damping beyond the cap is clamped, so the next cycle can
  # still propose a step
  calc = quadratic(np.eye(2), [-1.0, -1.0], [0.5, 0.5], lower, upper)
  diag = JS.diagnostics(); state = dict(nu=1.e30)
  res = JS.damped_cycles(calc, lambda: np.eye(2), np.ones(2), IDENTITY, state,
                         diag, 60, 200, tol=1.e-6)
  assert res["status"] == "converged" and res["n_accepted"] > 0, res
  assert state["nu"] < 1.0, state
  # a variable pressed against its bound is held there and the system is
  # solved on the free variable: the box-constrained minimum in few cycles
  H = np.array([[2.0, 0.5], [0.5, 1.0]]); b = np.array([-1.0, -3.0])
  assert np.linalg.solve(H, -b)[1] > 1.0     # unconstrained minimum outside
  calc = quadratic(H, b, [0.9, 1.0], lower, upper)
  res, diag, state = run_damped(calc, lambda: H, tol=1.e-6)
  assert res["status"] == "converged", res
  assert_close(np.array(calc.x), [0.25, 1.0], eps=1.e-6)
  assert len(diag.rows) <= 4 and all(r["accepted"] for r in diag.rows)
  assert "prediction" not in diag.counts["rejected"], diag.counts
  # a degenerate scale ends the cycle with its own status
  calc = quadratic(np.eye(2), [-1.0, -1.0], [0.5, 0.5], lower, upper)
  res, diag, state = run_damped(calc, lambda: np.zeros((2, 2)))
  assert res["status"] == "degenerate", res
  # the evaluation budget is respected and reported
  H = np.array([[2.0, 0.5], [0.5, 1.0]]); b = np.array([-1.0, -1.0])
  calc = quadratic(H, b, [0.9, 0.1], lower, upper)
  res, diag, state = run_damped(calc, lambda: H, budget=2, tol=1.e-10)
  assert res["status"] == "budget" and res["n_eval"] <= 2, res


def run_cg(calc, build, n_cycles=30, budget=400, **kw):
  diag = JS.diagnostics()
  state = {}
  res = JS.cg_cycles(calc, build, np.ones(len(calc.x)), IDENTITY, state,
                     diag, n_cycles, budget, **kw)
  return res, diag, state


def exercise_cg_cycles():
  lower = np.zeros(2); upper = np.ones(2)
  H = np.array([[2.0, 0.5], [0.5, 1.0]]); b = np.array([-1.0, -1.0])
  calc = quadratic(H, b, [0.9, 0.1], lower, upper)
  res, diag, state = run_cg(calc, lambda: H, tol=1.e-6)
  assert res["status"] == "converged", res
  assert_close(np.array(calc.x), np.linalg.solve(H, -b), eps=1.e-4)
  assert diag.counts["cg_curvature"] == 0, diag.counts
  assert "gamma" in state
  # indefinite: negative curvature met and counted, decrease at every
  # accepted trial
  H = np.array([[1.0, 2.0], [2.0, 1.0]]); b = np.array([0.1, -0.1])
  calc = quadratic(H, b, [0.2, 0.3], -np.ones(2), np.ones(2))
  f0 = calc.target()
  res, diag, state = run_cg(calc, lambda: H)
  assert res["status"] in ("converged", "budget"), res
  assert diag.counts["cg_curvature"] > 0, diag.counts
  accepted = [row for row in diag.rows if row["accepted"]]
  assert accepted and all(row["actual"] > 0 for row in accepted)
  assert calc.target() < f0
  # every trial rejected at all three step scales: restored, failed
  calc = stubborn(np.eye(2), [0.0, 0.0], [0.5, 0.5], lower, upper)
  x0 = np.array(calc.x); n0 = calc.n_eval
  res, diag, state = run_cg(calc, lambda: np.eye(2))
  assert res["status"] == "failed", res
  assert_close(np.array(calc.x), x0, eps=0.0)
  rejected = diag.counts["rejected"]
  assert sum(rejected.values()) == 3 * JS.CG_MAX_ATTEMPTS, rejected
  assert calc.n_eval == n0 + rejected["no decrease"]
  assert state["gamma"] > 0


def exercise_lbfgsb():
  H = np.array([[2.0, 0.5], [0.5, 1.0]]); b = np.array([-1.0, -1.0])
  calc = quadratic(H, b, [0.9, 0.1], np.zeros(2), np.ones(2))
  res = JS.run_lbfgsb(calc, 50)
  assert res["error"] is None and isinstance(res["task"], str), res
  assert res["status"] == "terminated" and 0 < res["n_calls"] <= 50, res
  m = JS.inner_measure(np.array(calc.x), np.array(calc.gradients()),
                       np.zeros(2), np.ones(2), np.ones(2))
  assert m < 1.e-4, m
  # with shift limits the run stops where the matrix solvers stop, at an
  # inner measure below the tolerance at the best point evaluated, and
  # reports that stop; the budget still binds first
  calc = quadratic(H, b, [0.9, 0.1], np.zeros(2), np.ones(2))
  res = JS.run_lbfgsb(calc, 50, limits=np.ones(2), tol=1.e-4)
  assert res["status"] == "converged" and res["error"] is None, res
  m = JS.inner_measure(np.array(calc.x), np.array(calc.gradients()),
                       np.zeros(2), np.ones(2), np.ones(2))
  assert m < 1.e-4, m
  calc = quadratic(H, b, [0.9, 0.1], np.zeros(2), np.ones(2))
  res = JS.run_lbfgsb(calc, 1, limits=np.ones(2), tol=1.e-4)
  assert res["status"] == "budget" and res["n_calls"] == 1, res
  # the budget is a hard limit on the evaluations, checked before each one
  # (a failing line search would otherwise take about twenty)
  for budget in (0, 1, 2):
    calc = stubborn(np.eye(2), [0.0, 0.0], [0.5, 0.5], np.zeros(2),
                    np.ones(2))
    n0 = calc.n_eval
    res = JS.run_lbfgsb(calc, budget)
    assert res["n_calls"] == budget and calc.n_eval == n0 + budget, (
      budget, res, calc.n_eval - n0)
    assert res["status"] == "budget", res
  # on a budget exit the core has already moved x to the next trial: the
  # calculator must come back to its best evaluated point, x, target and
  # gradient in agreement (the reviewer's reproduction, budget 1)
  def value(xa):
    return 0.5 * xa @ H @ xa + b @ xa
  for budget in (1, 2, 3):
    calc = quadratic(H, b, [0.9, 0.1], np.zeros(2), np.ones(2))
    res = JS.run_lbfgsb(calc, budget)
    assert res["status"] == "budget", res
    xa = np.array(calc.x)
    assert_close(calc.target(), value(xa), eps=1.e-12)
    assert_close(np.array(calc.gradients()), H @ xa + b, eps=1.e-12)
    assert calc.target() <= value(np.array([0.9, 0.1]))   # the best point
  # a failed line search leaves the calculator at its best evaluated point
  calc = rejecting([0.5, 0.5], np.zeros(2), np.ones(2))
  res = JS.run_lbfgsb(calc, 50)
  assert res["task"].startswith("ABNORMAL"), res
  assert res["status"] == "terminated" and res["n_calls"] > 1, res
  assert_close(np.array(calc.x), [0.5, 0.5], eps=0.0)
  assert calc.target() == 1.0, calc.target()
  assert_close(np.array(calc.gradients()), [1.0, 1.0], eps=0.0)


def run():
  exercise_scaling()
  exercise_partition()
  exercise_cg()
  exercise_damped_solve()
  exercise_displacement()
  exercise_measures()
  exercise_damped_cycles()
  exercise_cg_cycles()
  exercise_lbfgsb()
  print(format_cpu_times())
  print("OK")

if __name__ == "__main__":
  run()
