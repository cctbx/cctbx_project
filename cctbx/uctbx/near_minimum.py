from __future__ import absolute_import, division, print_function
import numpy as np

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


def cell_to_metric_tensor(cell):
    """Metric tensor (3x3) of cell parameters (a, b, c, alpha, beta, gamma)."""
    a, b, c, alpha, beta, gamma = cell
    cos_alpha = np.cos(np.radians(alpha))
    cos_beta = np.cos(np.radians(beta))
    cos_gamma = np.cos(np.radians(gamma))
    return np.array([
        [a**2, a*b*cos_gamma, a*c*cos_beta],
        [a*b*cos_gamma, b**2, b*c*cos_alpha],
        [a*c*cos_beta, b*c*cos_alpha, c**2]
    ])


def metric_tensor_to_cell(G):
    """Cell parameters (a, b, c, alpha, beta, gamma) of a metric tensor."""
    a = np.sqrt(G[0, 0])
    b = np.sqrt(G[1, 1])
    c = np.sqrt(G[2, 2])
    cos_alpha = np.clip(G[1, 2] / (b * c), -1, 1)
    cos_beta = np.clip(G[0, 2] / (a * c), -1, 1)
    cos_gamma = np.clip(G[0, 1] / (a * b), -1, 1)
    return (a, b, c,
            np.degrees(np.arccos(cos_alpha)),
            np.degrees(np.arccos(cos_beta)),
            np.degrees(np.arccos(cos_gamma)))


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


def _quick_crossing_check(cell, vec1, vec2_array, delta_length_frac, delta_angle_deg):
    """
    For each integer vector in vec2_array (N, 3), say whether its length could
    become shorter than that of vec1 when the cell parameters are perturbed by
    up to delta_length_frac (fractional) and delta_angle_deg (degrees), using
    first-order sensitivities. Returns a boolean array of shape (N,).
    """
    G = cell_to_metric_tensor(cell)
    len1_sq = vec1 @ G @ vec1
    len2_sq = np.sum((vec2_array @ G) * vec2_array, axis=1)
    current_diff = len1_sq - len2_sq

    lengths1, angles1 = _squared_length_sensitivities(cell, vec1)
    lengths2, angles2 = _squared_length_sensitivities(cell, vec2_array)
    max_change = (
        np.abs(lengths1 - lengths2).sum(axis=-1) * delta_length_frac +
        np.abs(angles1 - angles2).sum(axis=-1) * np.radians(delta_angle_deg))
    return np.abs(current_diff) <= max_change


def _find_settings_of_cell(cell, length_tolerance, angle_tolerance):
    """
    Right-handed bases (a, b, c) of the lattice of `cell` whose vectors could
    each be the shortest of their kind under the given perturbations of the
    cell. Returns dicts with the basis matrix 'P' (columns a, b, c in terms of
    the input basis) and the 'cell' parameters in that basis, sorted by sum of
    axis lengths.
    """
    G = cell_to_metric_tensor(cell)
    n = MAX_SEARCH_INDEX
    grid = np.mgrid[-n:n+1, -n:n+1, -n:n+1]
    indices = grid.reshape(3, -1).T
    indices = indices[indices.any(axis=1)]
    lengths = np.sqrt(np.sum((indices @ G) * indices, axis=1))
    indices = indices[np.argsort(lengths)]

    def candidates_shorter_than_first(vectors):
        can_cross = _quick_crossing_check(
            cell, vectors[0], vectors, length_tolerance, angle_tolerance)
        return vectors[can_cross]

    results = []
    for a_vec in candidates_shorter_than_first(indices):
        non_parallel = indices[np.cross(a_vec, indices).any(axis=1)]
        for b_vec in candidates_shorter_than_first(non_parallel):
            normal = np.cross(a_vec, b_vec)
            non_coplanar = indices[indices @ normal != 0]
            for c_vec in candidates_shorter_than_first(non_coplanar):
                if c_vec @ normal != 1:  # not right-handed (or not unimodular)
                    continue
                P = np.column_stack([a_vec, b_vec, c_vec])
                results.append({
                    'P': P,
                    'cell': metric_tensor_to_cell(P.T @ G @ P),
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
        G = cell_to_metric_tensor(cell)
        for S in SUPERCELL_TRANSFORMS + SUBCELL_TRANSFORMS:
            cell_multiple = metric_tensor_to_cell(S.T @ G @ S)
            for result in _find_settings_of_cell(
                    cell_multiple, length_tolerance, angle_tolerance):
                P = S @ result['P']
                results.append({
                    'P': P,
                    'cell': metric_tensor_to_cell(P.T @ G @ P),
                })

    results.sort(key=lambda x: sum(x['cell'][:3]))
    return results
