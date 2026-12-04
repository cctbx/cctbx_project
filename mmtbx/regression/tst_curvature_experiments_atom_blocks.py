# Occupancy entries of the per-atom curvature blocks of
# mmtbx.refinement.curvature_experiments.stage2.atom_blocks at unit, small
# and zero occupancy. The atomic contribution F_j = q F_1 is linear in the
# occupancy, so dF/dq = F_1 and the mixed x-q and B-q derivatives are the
# derivatives of F_1: finite, and nonzero, at q = 0. The references are
# central differences of direct-summation structure factors and of the ml
# gradient at fixed alpha and beta.
import numpy as np
from cctbx import adptbx
from libtbx.utils import format_cpu_times
import mmtbx.refinement.targets
from mmtbx.regression import tst_refinement_curvatures as T
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB

ATOM = 0
OCCUPANCIES = (1.0, 1.e-3, 0.0)
H_SITE, H_B, H_Q = 1.e-4, 1.e-3, 1.e-3   # A, A^2, occupancy

def f_calc(fmodel, xrs):
  """F_calc of xrs on the reflections of fmodel by direct summation."""
  return np.array(fmodel.f_obs().structure_factors_from_scatterers(
    xray_structure=xrs, algorithm="direct").f_calc().data())

def perturbed(xrs, i, p, step):
  """Copy of xrs with parameter p of atom i (0-2 Cartesian site in A,
  3 B in A^2, 4 occupancy) moved by step."""
  xrs = xrs.deep_copy_scatterers()
  sc = xrs.scatterers()[i]
  if p < 3:
    sites = xrs.sites_cart()
    x = list(sites[i])
    x[p] += step
    sites[i] = tuple(x)
    xrs.set_sites_cart(sites)
  elif p == 3:
    sc.u_iso = adptbx.b_as_u(adptbx.u_as_b(sc.u_iso) + step)
  else:
    sc.occupancy += step
  return xrs

def fd_occupancy_derivatives(fmodel, xrs, i):
  """dF/dq and the mixed d2F/dp dq, p = x, y, z, B, of atom i by central
  differences of direct-summation structure factors."""
  plus = f_calc(fmodel, perturbed(xrs, i, 4, H_Q))
  minus = f_calc(fmodel, perturbed(xrs, i, 4, -H_Q))
  d_q = (plus - minus) / (2 * H_Q)
  mixed = []
  for p, h in zip(range(4), (H_SITE, H_SITE, H_SITE, H_B)):
    total = 0
    for sign_p in (1, -1):
      xrs_p = perturbed(xrs, i, p, sign_p * h)
      for sign_q in (1, -1):
        f = f_calc(fmodel, perturbed(xrs_p, i, 4, sign_q * H_Q))
        total = total + sign_p * sign_q * f
    mixed.append(total / (4 * h * H_Q))
  return d_q, mixed

def assert_close(got, reference, eps, scale=None):
  """max|got - reference| <= eps max|scale| (scale defaults to the
  reference); a non-finite entry fails."""
  if scale is None:
    scale = reference
  error = np.abs(np.asarray(got) - reference).max()
  limit = eps * np.abs(scale).max()
  assert error <= limit, (error, limit)

def exercise_occupancy(fmodel, functor, xrs0, alpha_beta, q):
  """Derivatives, exact block and averaged block of ATOM at occupancy q."""
  xrs = xrs0.deep_copy_scatterers()
  xrs.scatterers()[ATOM].occupancy = q
  fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  calc = AB.atom_block_calculator(fmodel, alpha_beta=alpha_beta)
  Fj, D, S2 = calc.derivatives(ATOM)
  assert np.isfinite(Fj).all()
  for p in range(5):
    assert np.isfinite(D[p]).all(), (q, p)
    for pp in range(5):
      assert np.isfinite(S2[p][pp]).all(), (q, p, pp)
      assert_close(S2[p][pp], S2[pp][p], eps=1.e-12)
  assert not S2[4][4].any()
  # dF/dq, the mixed derivatives and F_j = q dF/dq against direct summation
  d_q, mixed = fd_occupancy_derivatives(fmodel, xrs, ATOM)
  d_q = d_q * calc.k_total
  assert_close(D[4], d_q, eps=1.e-9)
  for p in range(4):
    assert_close(S2[p][4], mixed[p] * calc.k_total, eps=1.e-6)
  assert_close(Fj, q * d_q, eps=1.e-9, scale=d_q)
  # the exact block against finite differences of the ml gradient
  Hd, Hm = calc.blocks(ATOM)
  H = Hd + Hm
  fd = AB.fd_block(fmodel, functor, ATOM, hx=H_SITE, hB=H_B, hq=H_Q)
  fd = fd[:, ATOM, :]
  fd = 0.5 * (fd + fd.T)
  assert_close(H, fd, eps=1.e-6)
  # the phase-averaged block against the same weights applied to the
  # finite-difference dF/dq
  Ha = calc.averaged_blocks(ATOM)
  assert np.isfinite(Ha).all()
  assert Ha[3, 4] == Ha[4, 3]
  hbar = np.where(calc.centric, calc.t2,
                  0.5 * (calc.t2 + calc.t1 / calc.fc_abs))
  c1 = calc.w * hbar * np.abs(d_q) ** 2
  s2 = calc.s2 / 4
  qq = np.sum(c1)
  assert_close(Ha[4, 4], qq, eps=1.e-9)
  assert_close(Ha[3, 4], -q * np.sum(c1 * s2), eps=1.e-9, scale=qq)
  assert_close(Ha[3, 3], q * q * np.sum(c1 * s2 ** 2), eps=1.e-9, scale=qq)
  if q == 0:
    # the atom contributes nothing: the x, B sub-block vanishes and only
    # the occupancy cross terms (model term) and the q-q entry survive
    assert not H[:4, :4].any()
    assert np.abs(H[:4, 4]).min() > 0
    assert H[4, 4] > 0
    assert Ha[3, 3] == 0 and Ha[3, 4] == 0
    assert Ha[4, 4] > 0

def exercise():
  model, fmodel = T.get_fmodel()
  xrs0 = fmodel.xray_structure
  f_calc_0 = np.array(fmodel.f_calc().data())
  alpha_beta = fmodel.alpha_beta()
  functor = mmtbx.refinement.targets.target_functor(
    manager=fmodel, alpha_beta=alpha_beta)
  for q in OCCUPANCIES:
    exercise_occupancy(fmodel, functor, xrs0, alpha_beta, q)
  # the perturbations worked on copies: the baseline is intact
  assert xrs0.scatterers().extract_occupancies().all_eq(1.0)
  fmodel.update_xray_structure(xray_structure=xrs0, update_f_calc=True)
  assert np.array_equal(np.array(fmodel.f_calc().data()), f_calc_0)

if __name__ == "__main__":
  exercise()
  print(format_cpu_times())
  print("OK")
