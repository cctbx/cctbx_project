"""
Small fixes in cctbx.maptbx.refine_sharpening, one test function per fix.
Each function fails without its fix. Function names given on the command
line run only those functions.
"""
import sys

def tst_nearest_lattice_points():
  """get_nearest_lattice_points gives back the indices that the
  reciprocal-space vectors were made from, in any cell."""
  from cctbx import uctbx
  from cctbx.array_family import flex
  from cctbx.maptbx.refine_sharpening import get_nearest_lattice_points
  indices = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (3, -2, 5), (-4, 7, 1),
    (2, 2, -6)]
  for parameters in [
      (30, 40, 50, 90, 90, 90),    # orthogonal
      (30, 40, 50, 90, 110, 90),   # monoclinic
      (40, 40, 50, 90, 90, 120),   # hexagonal
      (30, 40, 50, 80, 95, 105)]:  # triclinic
    unit_cell = uctbx.unit_cell(parameters)
    vectors = flex.vec3_double(
      [unit_cell.reciprocal_space_vector(h) for h in indices])
    found = get_nearest_lattice_points(unit_cell, vectors)
    assert list(found) == indices, (parameters, list(found))
  # vectors that are not at lattice points: no lattice point within three
  # indices of the one found is nearer (rounding each index separately is
  # not enough in a skew cell)
  from scitbx import matrix
  import itertools
  fractional = [(0.49, -0.49, 0), (0.45, 0.45, 0.3), (-2.4, 1.45, 3.55),
    (0.3, 0.2, -0.1), (5.5, -3.48, 0.51), (0.4, 0.45, 0)]
  for parameters in [
      (30, 40, 50, 90, 90, 90),
      (30, 30, 40, 90, 90, 60),
      (30, 300, 40, 90, 90, 60), # nearest up to three indices from rounded
      (40, 40, 50, 90, 90, 120),
      (30, 40, 50, 80, 95, 105),
      (30, 40, 50, 65, 115, 70)]:
    unit_cell = uctbx.unit_cell(parameters)
    f_transpose = matrix.sqr(unit_cell.fractionalization_matrix()).transpose()
    vectors = flex.vec3_double([f_transpose*matrix.col(u) for u in fractional])
    found = get_nearest_lattice_points(unit_cell, iter(vectors))
    assert found.size() == vectors.size()
    for s, h in zip(vectors, found):
      def dist(index):
        return (f_transpose*matrix.col(index) - matrix.col(s)).length()
      d_found = dist(h)
      for offset in itertools.product(range(-3, 4), repeat = 3):
        other = tuple(a + b for a, b in zip(h, offset))
        assert d_found <= dist(other) + 1.e-9, (parameters, s, h, other)
  # two points at the same distance to within rounding error (here
  # (1, 0, 0) and (0, 0, 0)): the one from rounding each index is given
  unit_cell = uctbx.unit_cell((30, 30, 40, 90, 90, 60))
  f_transpose = matrix.sqr(unit_cell.fractionalization_matrix()).transpose()
  vectors = flex.vec3_double([f_transpose*matrix.col((0.6 - 1.e-12, 0.2, 0))])
  found = get_nearest_lattice_points(unit_cell, vectors)
  assert list(found) == [(1, 0, 0)], list(found)

TESTS = [tst_nearest_lattice_points]

def run(args):
  names = [t.__name__ for t in TESTS]
  for arg in args:
    assert arg in names, "Unknown test %s (tests: %s)" % (arg, " ".join(names))
  for t in TESTS:
    if args and t.__name__ not in args:
      continue
    t()
    print("%s OK" % t.__name__)

if (__name__ == "__main__"):
  run(sys.argv[1:])
  print("OK")
