from mmtbx.polygon import r_work_vs_resolution
from mmtbx.polygon.r_work_vs_resolution import typical_r_work
from libtbx.test_utils import approx_equal

def exercise_00():
  """
  The table: bins follow each other, each holds its mean resolution.
  """
  t = r_work_vs_resolution.table
  for b1, b2 in zip(t[:-1], t[1:]):
    assert b1[1] == b2[0]
  for d_low, d_high, n, d_mean, r_work in t:
    assert d_low < d_mean < d_high
    assert n >= 50
    assert 0.05 < r_work < 0.35

def exercise_01():
  """
  Lookup: bin values, interpolation between two bins, values outside.
  """
  for d_min, r_work in [(0.712, 0.108), (0.849, 0.116), (0.959, 0.134),
      (1.038, 0.143), (1.140, 0.149), (1.237, 0.154), (1.533, 0.176),
      (1.930, 0.189), (2.520, 0.208), (3.058, 0.224), (4.155, 0.269)]:
    assert approx_equal(typical_r_work(d_min = d_min), r_work)
  # half way between the bins at 1.930 (0.189) and 2.022 (0.194)
  assert approx_equal(typical_r_work(d_min = 1.976), 0.1915)
  # one quarter of the way from 3.058 (0.224) to 3.259 (0.231)
  assert approx_equal(typical_r_work(d_min = 3.10825), 0.22575)
  assert approx_equal(typical_r_work(d_min = 0.5), 0.108)
  assert approx_equal(typical_r_work(d_min = 0.712), 0.108)
  assert approx_equal(typical_r_work(d_min = 5.799), 0.260)
  assert approx_equal(typical_r_work(d_min = 8.0), 0.260)

def exercise_02():
  """
  Lookup gives a value for any resolution, growing with it up to 4 A.
  """
  previous = 0
  for i in range(30, 1000):
    d_min = i/100.
    r = typical_r_work(d_min = d_min)
    if d_min <= 4.0:
      assert r >= previous
      previous = r
  # not a positive number
  for d_min in [float("nan"), 0, -1.5]:
    try: typical_r_work(d_min = d_min)
    except ValueError: pass
    else: raise RuntimeError("ValueError expected")

if (__name__ == "__main__"):
  exercise_00()
  exercise_01()
  exercise_02()
  print("OK")
