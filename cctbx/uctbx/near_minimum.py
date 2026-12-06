from __future__ import absolute_import, division, print_function
import numpy as np
from cctbx import uctbx

MAX_SEARCH_INDEX = 10

# The 7 order-2 supercell transformations (det = 2) and their inverses, the
# 7 order-2 subcell transformations (det = 1/2).
SUPERCELL_TRANSFORMS = [
  np.array([[2, 0, 0], [0, 1, 0], [0, 0, 1]]),  # double a
  np.array([[1, 0, 0], [0, 2, 0], [0, 0, 1]]),  # double b
  np.array([[1, 0, 0], [0, 1, 0], [0, 0, 2]]),  # double c
  np.array([[1, 1, 0], [-1, 1, 0], [0, 0, 1]]),  # C-face diagonal
  np.array([[1, 0, 1], [0, 1, 0], [-1, 0, 1]]),  # B-face diagonal
  np.array([[1, 0, 0], [0, 1, 1], [0, -1, 1]]),  # A-face diagonal
  np.array([[1, 1, 0], [0, 1, 1], [1, 0, 1]]),  # u+v+w even (all-face-centred)
]
SUBCELL_TRANSFORMS = [np.linalg.inv(S) for S in SUPERCELL_TRANSFORMS]


def _metric_tensor(cell):
  g11, g22, g33, g12, g13, g23 = uctbx.unit_cell(cell).metrical_matrix()
  return np.array([[g11, g12, g13], [g12, g22, g23], [g13, g23, g33]])


def _cell_in_basis(cell, P):
  """Parameters of `cell` expressed in the basis whose columns are P."""
  return uctbx.unit_cell(cell).change_basis(P.ravel().tolist()).parameters()


def p3_features(params):
  """
  P3 linearization of unit-cell parameters (Andrews & Bernstein, Acta Cryst.
  (2026) A82, 128-131): [a cos(alpha), a sin(alpha), b cos(beta),
  b sin(beta), c cos(gamma), c sin(gamma)]. The P3 distance between two
  cells is the Euclidean norm of the difference of their P3 vectors.

  params: array-like, shape (..., 6), (a, b, c, alpha, beta, gamma) with
  angles in degrees. Returns shape (..., 6).
  """
  p = np.asarray(params, dtype=float)
  lengths, angles = p[..., :3], np.radians(p[..., 3:])
  return np.stack(
    [lengths * np.cos(angles), lengths * np.sin(angles)], axis=-1
  ).reshape(p.shape[:-1] + (6,))


def _squared_length_sensitivities(cell, vectors):
  """
  Derivatives of |v|^2 for integer vectors v (shape (..., 3)) with respect
  to the axis lengths (a, b, c) and to the angles (gamma, beta, alpha), as
  two arrays of shape (..., 3).
  """
  a, b, c, alpha, beta, gamma = cell
  cos_alpha, sin_alpha = np.cos(np.radians(alpha)), np.sin(np.radians(alpha))
  cos_beta, sin_beta = np.cos(np.radians(beta)), np.sin(np.radians(beta))
  cos_gamma, sin_gamma = np.cos(np.radians(gamma)), np.sin(np.radians(gamma))
  n1, n2, n3 = vectors[..., 0], vectors[..., 1], vectors[..., 2]
  wrt_lengths = np.stack([
    2 * a * n1 * (n1 * a + n2 * b * cos_gamma + n3 * c * cos_beta),
    2 * b * n2 * (n2 * b + n1 * a * cos_gamma + n3 * c * cos_alpha),
    2 * c * n3 * (n3 * c + n1 * a * cos_beta + n2 * b * cos_alpha),
  ], axis=-1)
  wrt_angles = np.stack([
    2 * n1 * n2 * a * b * sin_gamma,
    2 * n1 * n3 * a * c * sin_beta,
    2 * n2 * n3 * b * c * sin_alpha,
  ], axis=-1)
  return wrt_lengths, wrt_angles


def _quick_crossing_check(cell, vec1, vec2, delta_length_frac, delta_angle_deg):
  """
  Say whether integer vec1 is "competitive" with integer vec2: it
  is, or could become, no longer than vec2 when the cell parameters
  are perturbed by up to delta_length_frac (fractional) and
  delta_angle_deg (degrees), using first-order
  sensitivities. vec1 or vec2 may be (N, 3) array, in both of which cases the
  result is a (N,) array.
  """
  G = _metric_tensor(cell)
  current_diff = (
    np.sum((vec1 @ G) * vec1, axis=-1) - np.sum((vec2 @ G) * vec2, axis=-1))

  lengths1, angles1 = _squared_length_sensitivities(cell, vec1)
  lengths2, angles2 = _squared_length_sensitivities(cell, vec2)
  max_change = (
    np.abs(lengths1 - lengths2).sum(axis=-1) * delta_length_frac +
    np.abs(angles1 - angles2).sum(axis=-1) * np.radians(delta_angle_deg))
  return current_diff <= max_change


def _find_settings_of_cell(cell, length_tolerance, angle_tolerance):
  """
  Right-handed bases (a, b, c) of the lattice of `cell` such that, under the
  given perturbations of the cell, (1) a is competitive with every lattice
  vector, (2) b is competitive with every vector not parallel to a, and (3) c
  is competitive with every vector not coplanar with a and b. Returns dicts
  with the basis matrix 'P' (columns a, b, c in terms of the input basis) and
  the 'cell' parameters in that basis, sorted by sum of axis lengths.
  """
  G = _metric_tensor(cell)
  n = MAX_SEARCH_INDEX
  grid = np.mgrid[-n:n+1, -n:n+1, -n:n+1]
  indices = grid.reshape(3, -1).T
  indices = indices[indices.any(axis=1)]
  lengths = np.sqrt(np.sum((indices @ G) * indices, axis=1))
  indices = indices[np.argsort(lengths)]

  # Pool: vectors competitive with s0, s1 or s2, the successive minima of the
  # unperturbed lattice (shortest vector; shortest not parallel to s0;
  # shortest not coplanar with s0 and s1). The third successive minimum of any
  # perturbed lattice is no longer than the longest of the perturbed s0, s1,
  # s2, so no other vector can be a, b or c.
  s0 = indices[0]
  s1 = indices[np.cross(s0, indices).any(axis=1).argmax()]
  s2 = indices[(indices @ np.cross(s0, s1) != 0).argmax()]
  pool = np.zeros(len(indices), dtype=bool)
  for s in (s0, s1, s2):
    pool |= _quick_crossing_check(
      cell, indices, s, length_tolerance, angle_tolerance)
  indices = indices[pool]
  # competitive[i, j]: vector i is, or could become, no longer than vector j
  competitive = np.array([
    _quick_crossing_check(cell, v, indices, length_tolerance, angle_tolerance)
    for v in indices])

  def candidates(in_class):
    # vectors in in_class competitive with every vector in in_class
    return np.flatnonzero(in_class & competitive[:, in_class].all(axis=1))

  results = []
  # criteria (1), (2), (3) in turn
  for ia in candidates(np.ones(len(indices), dtype=bool)):
    for ib in candidates(np.cross(indices[ia], indices).any(axis=1)):
      normal = np.cross(indices[ia], indices[ib])
      for ic in candidates(indices @ normal != 0):
        if indices[ic] @ normal != 1:  # not right-handed (or not unimodular)
          continue
        P = np.column_stack([indices[ia], indices[ib], indices[ic]])
        results.append({
          'P': P,
          'cell': _cell_in_basis(cell, P),
        })

  results.sort(key=lambda x: sum(x['cell'][:3]))
  return results


def find_near_minimum_settings(
  cell,
  length_tolerance=0.03,
  angle_tolerance=3.0,
  test_multiples=False
):
  """
  Find nearly-reduced settings of cell (a, b, c, alpha, beta, gamma), as dicts
  with keys 'P' (transformation matrix) and 'cell' (transformed parameters),
  sorted by sum of axis lengths. Each setting's cell is within
  length_tolerance (fractional) and angle_tolerance (degrees) perturbations
  of a reduced cell. With test_multiples, the 7 order-2 supercells and 7
  order-2 subcells are searched too ('P' then includes the super/subcell
  transformation, and may be non-integer).
  """
  results = _find_settings_of_cell(cell, length_tolerance, angle_tolerance)

  if test_multiples:
    for S in SUPERCELL_TRANSFORMS + SUBCELL_TRANSFORMS:
      cell_multiple = _cell_in_basis(cell, S)
      for result in _find_settings_of_cell(
          cell_multiple, length_tolerance, angle_tolerance):
        P = S @ result['P']
        results.append({
          'P': P,
          'cell': _cell_in_basis(cell, P),
        })

  results.sort(key=lambda x: sum(x['cell'][:3]))
  return results
