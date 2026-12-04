# The data u-block of mmtbx.refinement.curvature_experiments.stage3.adp_occ
# on the 1yjp fixture: the exact form (stage-2 pair blocks plus the
# per-atom model term) against central differences of the ml gradient at
# fixed alpha and beta, and the Gauss-Newton form against the
# phase-projected weighted Gram matrix of structure-factor derivatives
# computed here by direct summation, one atom at a time.
import math
import numpy as np
from cctbx.array_family import flex
from libtbx.utils import format_cpu_times
import mmtbx.refinement.targets
from mmtbx.regression import tst_refinement_curvatures as T
from mmtbx.regression.tst_curvature_experiments_atom_blocks import assert_close
from mmtbx.refinement.curvature_experiments.stage2 import atom_blocks as AB
from mmtbx.refinement.curvature_experiments.stage3 import adp_occ

ATOMS = (0, 10, 30)
EIGHT_PI_SQ = 8 * math.pi ** 2

def gn_reference(fmodel, alpha_beta):
  """Exact-phase Gauss-Newton u-block, J diag(w gn) J^T with
  J[i, h] = 8 pi^2 Re(-s^2/4 F_i,h e^{-i phi_h}), from the direct-summation
  structure factors F_i of each atom alone; gn = 2 a^2/sigma (acentric),
  a^2/sigma (centric); w = 1/N_work on the working set."""
  xrs = fmodel.xray_structure
  f_model = fmodel.f_model()
  fc = np.array(f_model.data())
  phase = np.exp(-1j * np.angle(fc))
  s2 = np.array(f_model.d_star_sq().data())
  k_model = np.array(fmodel.k_total()) / fmodel.scale_k1()
  n = xrs.scatterers().size()
  J = np.zeros((n, len(fc)))
  total = np.zeros(len(fc), dtype=complex)
  for i in range(n):
    one = xrs.select(flex.size_t([i]))
    f_i = np.array(fmodel.f_obs().structure_factors_from_scatterers(
      xray_structure=one, algorithm="direct").f_calc().data()) * k_model
    total += f_i
    J[i] = EIGHT_PI_SQ * (-s2 / 4 * f_i * phase).real
  # the per-atom contributions add up to F_calc: the route is independent
  f_calc = np.array(fmodel.f_calc().data()) * k_model
  assert_close(total, f_calc, eps=1.e-10)
  k = fmodel.scale_ml_wrapper()
  if k is None or k <= 0:
    k = 1.0
  a = np.array(alpha_beta[0].data()) * k
  sigma = np.array(fmodel.epsilons) * np.array(alpha_beta[1].data()) * k * k
  gn = 2 * a * a / sigma
  centric = np.array(fmodel.f_obs().centric_flags().data())
  gn[centric] = (a * a / sigma)[centric]
  work = np.array(~fmodel.r_free_flags().data())
  w = work / float(work.sum())
  return np.einsum("h,ih,kh->ik", w * gn, J, J)

def exercise():
  """The exact data u-block of adp_occ agrees with finite differences of
  the ml gradient (rows of atoms 0, 10, 30 to 1e-6) and its Gauss-Newton
  block with an independent weighted Gram matrix (1e-9), on the 1yjp
  fixture; both are finite and symmetric and the fixture is left intact."""
  model, fmodel = T.get_fmodel()
  xrs0 = fmodel.xray_structure
  f_calc_0 = np.array(fmodel.f_calc().data())
  alpha_beta = fmodel.alpha_beta()
  calc = AB.atom_block_calculator(fmodel, alpha_beta=alpha_beta)
  calc.functor = mmtbx.refinement.targets.target_functor(
    manager=fmodel, alpha_beta=alpha_beta)
  H, H_gn = adp_occ.data_u_blocks(calc)
  n = xrs0.scatterers().size()
  assert H.shape == (n, n) and H_gn.shape == (n, n)
  assert np.isfinite(H).all() and np.isfinite(H_gn).all()
  assert_close(H, H.T, eps=1.e-12)
  assert_close(H_gn, H_gn.T, eps=1.e-12)
  # exact rows against finite differences of the ml gradient
  fd = adp_occ.fd_data_u_block(calc, atoms=ATOMS)
  assert_close(H[list(ATOMS)], fd, eps=1.e-6)
  # Gauss-Newton form against the independent weighted Gram matrix
  assert_close(H_gn, gn_reference(fmodel, alpha_beta), eps=1.e-9)
  # the perturbations worked on copies: the baseline is intact
  assert fmodel.xray_structure is xrs0
  assert np.array_equal(np.array(fmodel.f_calc().data()), f_calc_0)

if __name__ == "__main__":
  exercise()
  print(format_cpu_times())
  print("OK")
