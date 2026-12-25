from __future__ import absolute_import, division, print_function
import gzip
import os
import tempfile
import numpy as np
from pathlib import Path
from libtbx.utils import Sorry
from mmtbx.validation import pp2_z_density as pd

def _centres():
  c = -175.0 + 10.0 * np.arange(36)
  g = np.meshgrid(c, c, c, c, indexing='ij')
  return [x.ravel() for x in g]

def exercise_index():
  assert pd.GRID_STEP == 10 and pd.N_BINS == 36
  assert pd.cell_index(-180, -180, -180, -180) == 0
  assert pd.cell_index(179.9, 179.9, 179.9, 179.9) == 36**4 - 1
  assert pd.cell_index(180, 0, 0, 0) == pd.cell_index(-180, 0, 0, 0)
  assert pd.cell_index(np.array([0.]), 0, 0, 0).dtype == np.int64

def exercise_normalised():
  rng = np.random.RandomState(1)
  a = rng.uniform(-180, 180, size=(4, 5000))
  idx = pd.cell_index(*a)
  u, c = np.unique(idx, return_counts=True)
  d = pd.density_4d.from_counts(u, c, sigma_bins=1.0, mix_lambda=0.01)
  tot = np.sum(2.0**d.log2_joint(*_centres()))
  assert abs(tot - 1.0) < 1e-9, tot

def exercise_wrap():
  d = pd.density_4d.from_counts(
    np.array([pd.cell_index(-175, -175, -175, -175)]), np.array([1]),
    sigma_bins=1.0, mix_lambda=0.01)
  a = d.log2_joint(-165., -175., -175., -175.)
  b = d.log2_joint(-185., -175., -175., -175.)
  assert abs(a - b) < 1e-12, (a, b)
  assert np.isfinite(a)

def exercise_interpolation():
  rng = np.random.RandomState(3)
  d = pd.density_4d(rng.random_sample(36**4), rng.random_sample((36, 36)),
                    rng.random_sample((36, 36)))
  # at cell centres interpolation equals the stored cell values
  c = [rng.randint(0, 36, 50) * 10. - 175. for _ in range(4)]
  assert np.allclose(d.mass(*c), d.p4[pd.cell_index(*c)])
  assert np.allclose(d.marginal1(c[0], c[1]), d.p1[pd._bins(c[0]), pd._bins(c[1])])
  assert np.allclose(d.marginal2(c[2], c[3]), d.p2[pd._bins(c[2]), pd._bins(c[3])])
  # continuous across a cell edge; at the edge it is the mean of the two
  # neighbouring centres
  lo, hi = d.mass(-65., -20. - 1e-9, -65., -45.), d.mass(-65., -20. + 1e-9, -65., -45.)
  assert abs(lo - hi) < 1e-8
  mid = 0.5 * (d.mass(-65., -25., -65., -45.) + d.mass(-65., -15., -65., -45.))
  assert abs(d.mass(-65., -20., -65., -45.) - mid) < 1e-12
  # periodic: between the -175 and 175 centres
  assert abs(d.mass(180., 5., 5., 5.) - d.mass(-180., 5., 5., 5.)) < 1e-12
  e = 0.5 * (d.mass(-175., 5., 5., 5.) + d.mass(175., 5., 5., 5.))
  assert abs(d.mass(180., 5., 5., 5.) - e) < 1e-12
  # pairing consistent with its parts
  a = [rng.uniform(-180, 180, 200) for _ in range(4)]
  assert np.allclose(d.log2_pairing(*a), np.log2(d.mass(*a))
    - np.log2(d.marginal1(a[0], a[1])) - np.log2(d.marginal2(a[2], a[3])))
  assert np.allclose(d.independent_mass(*a),
                     d.marginal1(a[0], a[1]) * d.marginal2(a[2], a[3]))

def _sample(rng, n):
  def cloud(centre, k):
    return (rng.normal(np.array(centre)[:, None], 15.0, size=(2, k)) + 180) % 360 - 180
  k = n // 2
  v1 = np.concatenate([cloud((-60, -45), k), cloud((-120, 130), n - k)],
                      axis=1)
  v1 = v1[:, rng.permutation(n)]
  v2 = np.concatenate([cloud((60, 40), k), cloud((-70, 150), n - k)], axis=1)
  v2 = v2[:, rng.permutation(n)]
  return v1[0], v1[1], v2[0], v2[1]

def exercise_pairing_independent():
  rng = np.random.RandomState(12345)
  train = _sample(rng, 50000)
  test = _sample(rng, 50000)
  u, c = np.unique(pd.cell_index(*train), return_counts=True)
  d = pd.density_4d.from_counts(u, c, sigma_bins=1.0, mix_lambda=0.01)
  m = float(np.mean(d.log2_pairing(*test)))
  assert abs(m) < 0.1, m
  # blend keeps joint and marginals consistent
  d2 = pd.density_4d.from_counts(u[:100], c[:100], sigma_bins=1.0,
                                 mix_lambda=0.01)
  b = d.blend(d2, 0.7)
  assert abs(b.p4.sum() - 1) < 1e-9
  assert abs(b.p1.sum() - 1) < 1e-9 and abs(b.p2.sum() - 1) < 1e-9
  assert np.all(np.isfinite(b.log2_pairing(*test)))

def exercise_floor():
  # remote cells hold FFT round-off without a floor: results must be finite
  # and deterministic (clipped at EPS) even with mix_lambda=0
  for lam in (0.0, 0.01):
    d = pd.density_4d.from_counts(
      np.array([pd.cell_index(-65, -45, -65, -45)]), np.array([1000]),
      sigma_bins=0.5, mix_lambda=lam)
    assert d.p4.min() > 0 and d.p1.min() > 0 and d.p2.min() > 0
    far = (115., 135., 115., 135.)
    assert np.isfinite(d.log2_joint(*far)) and np.isfinite(d.log2_pairing(*far))
    assert d.p4.min() >= pd.EPS * 0.5, d.p4.min()
    assert abs(d.mass(-65., -45., -65., -45.) - d.p4.max()) < 1e-15
  assert pd.EPS == 1e-15

def _expect_sorry(fn, path, text):
  try:
    fn(path)
  except Sorry as e:
    assert text in str(e), str(e)
  else:
    raise AssertionError("no Sorry for %s" % text)

def exercise_bad_files():
  tmp = tempfile.mkdtemp()
  try:
    lfs = os.path.join(tmp, 'lfs.json.gz')
    with open(lfs, 'w') as f:
      f.write("version https://git-lfs.github.com/spec/v1\n"
              "oid sha256:abc\nsize 123\n")
    _expect_sorry(pd.read_reference, lfs, "git lfs pull")
    junk = os.path.join(tmp, 'junk.json.gz')
    with open(junk, 'w') as f:
      f.write("not a reference")
    _expect_sorry(pd.read_reference, junk, "not a valid")
    # valid gzip header, damaged compressed data
    broken = os.path.join(tmp, 'broken.json.gz')
    with open(broken, 'wb') as f:
      f.write(gzip.compress(b'{"format": 1}')[:10] + b'\xff' * 40)
    _expect_sorry(pd.read_reference, broken, "not a valid")
    v1 = os.path.join(tmp, 'v1.json.gz')
    pd.write_reference(v1, {"format": "pp2_z_reference", "version": 1})
    _expect_sorry(pd.read_reference, v1, "version 1")
    v2 = os.path.join(tmp, 'v2.json.gz')
    pd.write_reference(v2, {"format": "pp2_z_reference", "version": 2})
    _expect_sorry(pd.read_reference, v2, "version 2")
    v3 = os.path.join(tmp, "v3.json.gz")
    pd.write_reference(v3, {"format": "pp2_z_reference", "version": 3})
    _expect_sorry(pd.read_reference, v3, "version 3")
    v4 = os.path.join(tmp, "v4.json.gz")
    pd.write_reference(v4, {"format": "pp2_z_reference", "version": 4})
    _expect_sorry(pd.read_reference, v4, "version 4")
    v5 = os.path.join(tmp, "v5.json.gz")
    pd.write_reference(v5, {"format": "pp2_z_reference", "version": 5})
    _expect_sorry(pd.read_reference, v5, "version 5")
    other = os.path.join(tmp, 'other.json.gz')
    pd.write_reference(other, {"format": "something", "version": 2})
    _expect_sorry(pd.read_reference, other, "format")
  finally:
    import shutil
    shutil.rmtree(tmp)

def exercise_roundtrip():
  bounds = dict(joint_lo=-20.0, joint_hi=-5.0, pairing_lo=-6.0,
                pairing_hi=8.0)
  payload = {"format": "pp2_z_reference", "version": 6, "grid_step": 10,
    "sigma_bins": 1.0, "mix_lambda": 0.01, "kappa": 5.0,
    "pooled": dict(bounds, n_pairs=3, index=[0, 5], count=[1, 2]),
    "classes": {"A|B": dict(bounds, n_pairs=3, index=[0], count=[3],
      mean_joint=-1.5, sd_joint=0.5, mean_pairing=0.1, sd_pairing=0.2)},
    "calibration": {"joint": [1.0, 0.0], "pairing": [1.0, 0.0]},
    "provenance": {"source": "s", "date": "d", "filters": "f", "split": "x"}}
  fd, fn = tempfile.mkstemp(suffix='.json.gz')
  os.close(fd)
  try:
    pd.write_reference(fn, payload)
    with open(fn, 'rb') as f:
      assert f.read(2) == b'\x1f\x8b'
    assert pd.read_reference(fn) == payload
  finally:
    os.remove(fn)
  src = Path(pd.__file__).read_text()
  assert 'pickle' not in src.lower()

def run():
  exercise_index()
  exercise_normalised()
  exercise_wrap()
  exercise_interpolation()
  exercise_pairing_independent()
  exercise_floor()
  exercise_bad_files()
  exercise_roundtrip()
  print("OK")

if __name__ == '__main__':
  run()
