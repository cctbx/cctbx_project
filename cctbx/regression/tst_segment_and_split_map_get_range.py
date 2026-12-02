"""
segment_and_split_map.get_range: the grid box returned for a set of sites
runs from the lowest to the highest grid point nearest to the sites (along
each cell edge) in the unit cell given, orthogonal or not; a box that comes
within boundary_tolerance of the first cell face starts at that face.
"""
from cctbx import maptbx, uctbx
from cctbx.array_family import flex
from cctbx.maptbx.segment_and_split_map import get_range
from libtbx.utils import null_out

def exercise_get_range():
  # Two density points at grid (20, 40, 50) and (25, 45, 55) of a
  # 100 x 100 x 100 map, and sites at the same fractional coordinates.
  map_data = flex.double(flex.grid(100, 100, 100), 0.)
  map_data[20, 40, 50] = 7.
  map_data[25, 45, 55] = 11.
  sites_frac = flex.vec3_double([(0.2, 0.4, 0.5), (0.25, 0.45, 0.55)])
  for parameters in ((100, 100, 100, 90, 90, 90),
      (100, 100, 100, 90, 90, 60),
      (80, 100, 120, 80, 100, 110),
      (100, 100, 100, 80, 100, 110)):
    unit_cell = uctbx.unit_cell(parameters)
    sites_cart = unit_cell.orthogonalize(sites_frac)
    for boundary_tolerance in (0, 3):
      lower_bounds, upper_bounds = get_range(sites = sites_cart,
        unit_cell = unit_cell, map_data = map_data,
        boundary_tolerance = boundary_tolerance, out = null_out())
      print("cell %s, tolerance %s: grid %s to %s" % (
        parameters, boundary_tolerance, lower_bounds, upper_bounds))
      assert lower_bounds == [20, 40, 50] and upper_bounds == [25, 45, 55], \
        "cell %s: grid %s to %s, expected [20, 40, 50] to [25, 45, 55]" % (
        parameters, lower_bounds, upper_bounds)
      box = maptbx.copy(map_data, tuple(lower_bounds), tuple(upper_bounds))
      assert flex.sum(box.as_1d()) == 18.

def exercise_get_range_near_cell_edge():
  # A site 1 A along the cell edge from the first face (fractional x 0.01;
  # its distance from that face is at most 1 A in these cells): with
  # boundary_tolerance 3 the box starts at grid 0, with 0 at grid 1.
  map_data = flex.double(flex.grid(100, 100, 100), 0.)
  sites_frac = flex.vec3_double([(0.01, 0.4, 0.5), (0.25, 0.45, 0.55)])
  for parameters in ((100, 100, 100, 90, 90, 90),
      (100, 100, 100, 90, 90, 60),
      (100, 100, 100, 80, 100, 110)):
    unit_cell = uctbx.unit_cell(parameters)
    sites_cart = unit_cell.orthogonalize(sites_frac)
    for boundary_tolerance, i_min in ((0, 1), (3, 0)):
      lower_bounds, upper_bounds = get_range(sites = sites_cart,
        unit_cell = unit_cell, map_data = map_data,
        boundary_tolerance = boundary_tolerance, out = null_out())
      assert lower_bounds == [i_min, 40, 50] and \
        upper_bounds == [25, 45, 55], \
        "cell %s, tolerance %s: grid %s to %s" % (
        parameters, boundary_tolerance, lower_bounds, upper_bounds)

if (__name__ == "__main__"):
  exercise_get_range()
  exercise_get_range_near_cell_edge()
  print("OK")
