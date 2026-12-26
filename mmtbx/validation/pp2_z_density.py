"""Periodic 4D (phi1,psi1,phi2,psi2) density on a 10-degree grid and
gzipped-JSON reference I/O for (phi,psi)2-Z.

Probabilities (mass, independent_mass) are per-cell masses on the
10-degree grid (the 36**4 array sums to 1), multilinearly interpolated
between cell centres so values are continuous across cell edges. After
smoothing, the 4D array and its 2D marginals are floored at EPS so that FFT
round-off in cells far from any data never reaches the results.
"""
import gzip
import json
import zlib
import numpy as np
from libtbx.utils import Sorry

GRID_STEP = 10
N_BINS = 36
N_CELLS = N_BINS ** 4
EPS = 1e-15
REFERENCE_FORMAT = "pp2_z_reference"
REFERENCE_VERSION = 7


def _bins(angle):
  a = np.asarray(angle, dtype=np.float64)
  return np.floor((a + 180.0) / GRID_STEP).astype(np.int64) % N_BINS


def cell_index(phi1, psi1, phi2, psi2):
  """
  Grid cell of a pair, ((i1*36+j1)*36+i2)*36+j2.

  Parameters
  ----------
  phi1, psi1, phi2, psi2 : float or numpy.ndarray
      Angles in degrees.

  Returns
  -------
  numpy.ndarray of int64
      Flat index into the 4D array.
  """
  i1, j1, i2, j2 = [_bins(x) for x in (phi1, psi1, phi2, psi2)]
  return ((i1 * N_BINS + j1) * N_BINS + i2) * N_BINS + j2


def _corners(angle):
  """Lower/upper neighbouring cell indices (periodic) and the fractional
  weight of the upper one, for linear interpolation between cell centres."""
  x = (np.asarray(angle, dtype=np.float64) + 180.0) / GRID_STEP - 0.5
  i0 = np.floor(x)
  f = x - i0
  i0 = i0.astype(np.int64) % N_BINS
  return i0, (i0 + 1) % N_BINS, f


def _interp2(p, a, b):
  """Bilinear interpolation of a periodic 36x36 array at angles (a, b)."""
  a0, a1, fa = _corners(a)
  b0, b1, fb = _corners(b)
  return ((1 - fa) * (1 - fb) * p[a0, b0] + (1 - fa) * fb * p[a0, b1]
          + fa * (1 - fb) * p[a1, b0] + fa * fb * p[a1, b1])


def _kernel_fft(sigma_bins):
  """FFT and rFFT of the 1D wrapped Gaussian kernel (periodic distance)."""
  k = np.arange(N_BINS)
  d = np.minimum(k, N_BINS - k).astype(np.float64)
  g = np.exp(-0.5 * (d / sigma_bins) ** 2)
  g /= g.sum()
  return np.fft.fft(g), np.fft.rfft(g)


def _smooth(arr, sigma_bins):
  """Periodic Gaussian smoothing along all axes of a 4D or 2D array."""
  if sigma_bins <= 0:
    return arr.copy()
  full, half = _kernel_fft(sigma_bins)
  f = np.fft.rfftn(arr, axes=tuple(range(arr.ndim)))
  shape = [1] * arr.ndim
  for ax in range(arr.ndim - 1):
    s = list(shape)
    s[ax] = N_BINS
    f = f * full.reshape(s)
  s = list(shape)
  s[-1] = N_BINS // 2 + 1
  f = f * half.reshape(s)
  return np.fft.irfftn(f, s=arr.shape, axes=tuple(range(arr.ndim)))


class density_4d(object):
  """Normalised 4D probability-mass array plus its 2D marginals."""

  def __init__(self, p4, p1, p2):
    self.p4 = p4.reshape(-1)
    self.p1 = p1
    self.p2 = p2

  @classmethod
  def from_counts(cls, index, count, sigma_bins, mix_lambda):
    """
    Smoothed density of counted pairs.

    Parameters
    ----------
    index, count : sequence of int
        Occupied cells, see cell_index, and the pairs in each.
    sigma_bins : float
        Width of the Gaussian smoothing in cells.
    mix_lambda : float
        Share of the product of the marginals mixed in, 0 to 1.

    Returns
    -------
    density_4d
        Normalised to 1.
    """
    index = np.asarray(index, dtype=np.int64)
    count = np.asarray(count, dtype=np.float64)
    h = np.bincount(index, weights=count, minlength=N_CELLS)
    h = h.reshape((N_BINS,) * 4)
    tot = h.sum()
    if not tot > 0:
      raise ValueError("pp2_z_density: no counts")
    s = _smooth(h / tot, sigma_bins)
    np.maximum(s, EPS, out=s)  # deterministic floor below FFT round-off
    p1 = s.sum(axis=(2, 3))
    p2 = s.sum(axis=(0, 1))
    s /= s.sum()
    p1 /= p1.sum()
    p2 /= p2.sum()
    prod = p1[:, :, None, None] * p2[None, None, :, :]
    p4 = (1.0 - mix_lambda) * s + mix_lambda * prod
    p4 /= p4.sum()
    return cls(p4, p1, p2)

  def blend(self, other, weight):
    """
    Weighted mean of two densities.

    Parameters
    ----------
    other : density_4d
        Density with weight 1 - weight.
    weight : float
        Weight of this density, 0 to 1.

    Returns
    -------
    density_4d
        Normalised if both are.
    """
    w = float(weight)
    return density_4d(w * self.p4 + (1.0 - w) * other.p4,
                      w * self.p1 + (1.0 - w) * other.p1,
                      w * self.p2 + (1.0 - w) * other.p2)

  def mass(self, phi1, psi1, phi2, psi2):
    """
    Probability of a cell around the given angles, multilinearly interpolated
    between cell centres.

    Parameters
    ----------
    phi1, psi1, phi2, psi2 : float or numpy.ndarray
        Angles in degrees.

    Returns
    -------
    numpy.ndarray
        One probability per pair.
    """
    c = [_corners(x) for x in (phi1, psi1, phi2, psi2)]
    out = 0.0
    for s in range(16):
      w = 1.0
      flat = 0
      for ax, (lo, hi, f) in enumerate(c):
        up = (s >> (3 - ax)) & 1
        w = w * (f if up else 1.0 - f)
        flat = flat * N_BINS + (hi if up else lo)
      out = out + w * self.p4[flat]
    return out

  def marginal1(self, phi, psi):
    """
    As mass, for the first residue alone.

    Parameters
    ----------
    phi, psi : float or numpy.ndarray
        Angles in degrees.

    Returns
    -------
    numpy.ndarray
        One probability per residue.
    """
    return _interp2(self.p1, phi, psi)

  def marginal2(self, phi, psi):
    """
    As mass, for the second residue alone.

    Parameters
    ----------
    phi, psi : float or numpy.ndarray
        Angles in degrees.

    Returns
    -------
    numpy.ndarray
        One probability per residue.
    """
    return _interp2(self.p2, phi, psi)

  def independent_mass(self, phi1, psi1, phi2, psi2):
    """
    Probability of a cell if the two residues were independent.

    Parameters
    ----------
    phi1, psi1, phi2, psi2 : float or numpy.ndarray
        Angles in degrees.

    Returns
    -------
    numpy.ndarray
        Product of the two marginals.
    """
    return self.marginal1(phi1, psi1) * self.marginal2(phi2, psi2)


def write_reference(path, payload):
  """
  Write a reference file.

  Parameters
  ----------
  path : str
      Name of the gzipped-JSON file.
  payload : dict
      Its contents.
  """
  with gzip.open(path, 'wt', encoding='utf-8') as f:
    json.dump(payload, f)


def read_reference(path):
  """
  Read a reference file and check its format and version.

  Parameters
  ----------
  path : str
      Name of the gzipped-JSON file.

  Returns
  -------
  dict
      Its contents.

  Raises
  ------
  Sorry
      If the file cannot be read, or is of another format or version.
  """
  try:
    with open(path, 'rb') as f:
      head = f.read(64)
    if head.startswith(b'version https://git-lfs'):
      raise Sorry("(phi,psi)2-Z reference file %s is a Git LFS pointer, "
                  "not the data; "
                  "run 'git lfs pull' in the chem_data repository." % path)
    with gzip.open(path, 'rt', encoding='utf-8') as f:
      payload = json.load(f)
  except (OSError, EOFError, ValueError, zlib.error) as e:
    raise Sorry("(phi,psi)2-Z reference file %s is not a valid gzipped-JSON "
                "reference (%s)." % (path, e))
  if not isinstance(payload, dict) or \
      payload.get("format") != REFERENCE_FORMAT:
    raise Sorry("(phi,psi)2-Z reference file %s: unknown format "
                "(expected '%s')."
                % (path, REFERENCE_FORMAT))
  if payload.get("version") != REFERENCE_VERSION:
    raise Sorry("(phi,psi)2-Z reference file %s has version %s; "
                "this program needs "
                "version %d. Update chem_data." % (
                  path, payload.get("version"), REFERENCE_VERSION))
  return payload
