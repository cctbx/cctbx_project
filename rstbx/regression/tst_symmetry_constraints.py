import random

from cctbx import sgtbx, uctbx
from cctbx.array_family import flex
from cctbx.crystal_orientation import crystal_orientation
from libtbx.test_utils import approx_equal
from rstbx.symmetry.constraints import AGconvert
from rstbx.symmetry.constraints.g_gradients import g_gradients
from rstbx.symmetry.constraints.parameter_reduction import \
  symmetrize_reduce_enlarge
from scitbx import matrix

# One space group per Bravais lattice, with a cell that obeys its symmetry
cases = [
  ("P 1", (10.1, 11.3, 12.7, 81.0, 85.0, 77.0)),
  ("P 1 2 1", (10.1, 11.3, 12.7, 90.0, 103.0, 90.0)),
  ("C 1 2 1", (14.2, 9.3, 12.7, 90.0, 97.0, 90.0)),
  ("P 2 2 2", (10.1, 11.3, 12.7, 90.0, 90.0, 90.0)),
  ("C 2 2 2", (10.1, 15.3, 12.7, 90.0, 90.0, 90.0)),
  ("I 2 2 2", (10.1, 11.3, 16.7, 90.0, 90.0, 90.0)),
  ("F 2 2 2", (14.1, 15.3, 16.7, 90.0, 90.0, 90.0)),
  ("P 4", (10.1, 10.1, 12.7, 90.0, 90.0, 90.0)),
  ("I 4", (10.1, 10.1, 16.7, 90.0, 90.0, 90.0)),
  ("P 6", (10.1, 10.1, 12.7, 90.0, 90.0, 120.0)),
  ("R 3 :H", (10.1, 10.1, 22.7, 90.0, 90.0, 120.0)),
  ("P 2 3", (10.1, 10.1, 10.1, 90.0, 90.0, 90.0)),
  ("I 2 3", (12.1, 12.1, 12.1, 90.0, 90.0, 90.0)),
  ("F 2 3", (15.1, 15.1, 15.1, 90.0, 90.0, 90.0)),
]

def random_orientations():
  """Yield (space group, reciprocal-space orientation) for each case."""
  for symbol, cell in cases:
    space_group = sgtbx.space_group_info(symbol).group()
    B = matrix.sqr(uctbx.unit_cell(cell).fractionalization_matrix()).transpose()
    U = matrix.sqr(flex.random_double_r3_rotation_matrix())
    yield space_group, crystal_orientation(U * B, True)

def exercise_get_all_da():
  """Derivatives of A* with respect to the three angles and the six metrical
  matrix elements agree with central finite differences of AGconvert.back()."""
  for space_group, orientation in random_orientations():
    adaptor = AGconvert()
    adaptor.forward(orientation)
    all_da = g_gradients(agadaptor=adaptor, symred=None).get_all_da()
    assert len(all_da) == 9
    values = [adaptor.phi, adaptor.psi, adaptor.theta] + list(adaptor.G)
    for i in range(9):
      step = 1.e-7 if i < 3 else 1.e-6 * max(values[3:6])
      backs = []
      for sign in (-1, 1):
        shifted = list(values)
        shifted[i] += sign * step
        perturbed = AGconvert()
        perturbed.setAngles(*shifted[:3])
        perturbed.G = tuple(shifted[3:])
        backs.append(flex.double(perturbed.back()))
      finite_difference = (backs[1] - backs[0]) / (2 * step)
      scale = flex.max(flex.abs(finite_difference))
      assert approx_equal(all_da[i], finite_difference, eps=1.e-7 * scale)

def exercise_forward_gradients():
  """Derivatives of B with respect to the independent metrical matrix
  parameters agree with central finite differences of backward_orientation."""
  for space_group, orientation in random_orientations():
    S = symmetrize_reduce_enlarge(space_group)
    S.set_orientation(orientation=orientation)
    X = S.forward_independent_parameters()
    dB_dp = S.forward_gradients()
    assert len(dB_dp) == len(X) == S.constraints.n_independent_params()
    step = 1.e-6 * max(abs(x) for x in X)
    for i in range(len(X)):
      backs = []
      for sign in (-1, 1):
        shifted = list(X)
        shifted[i] += sign * step
        B = S.backward_orientation(shifted).reciprocal_matrix()
        backs.append(flex.double(B))
      finite_difference = (backs[1] - backs[0]) / (2 * step)
      scale = flex.max(flex.abs(finite_difference))
      assert approx_equal(dB_dp[i], finite_difference, eps=1.e-7 * scale)

if __name__ == "__main__":
  random.seed(0)
  flex.set_random_seed(0)
  exercise_get_all_da()
  exercise_forward_gradients()
  print("OK")
