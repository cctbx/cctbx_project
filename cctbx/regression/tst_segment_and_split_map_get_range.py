"""
segment_and_split_map.get_range: the grid box returned for a set of sites
runs from the lowest to the highest grid point nearest to the sites (along
each cell edge) in the unit cell given, orthogonal or not, and stays inside
the map; a box that comes within boundary_tolerance (along the cell edge) of
the cell origin starts there, and a box near the far faces stays ordered.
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
      assert flex.sum(box.as_1d()) == 18., \
        "cell %s: box %s to %s misses a density point" % (
        parameters, lower_bounds, upper_bounds)

def exercise_get_range_near_faces():
  # One site at fractional (u, u, u), u = 0.02, 0.98 or 0.996, of a
  # 100 x 100 x 100 map, with the density point at its nearest grid point
  # in the map: the box is ordered, inside the map and holds that point;
  # with boundary_tolerance 3 a box near the origin starts there, and a box
  # near the far faces does not move.
  for parameters in ((100, 100, 100, 90, 90, 90),
      (100, 100, 100, 90, 90, 120)):
    unit_cell = uctbx.unit_cell(parameters)
    for u, i_site, bounds_by_tolerance in (
        (0.02, 2, ((0, 2, 2), (3, 0, 2))),
        (0.98, 98, ((0, 98, 98), (3, 98, 98))),
        (0.996, 99, ((0, 99, 99), (3, 99, 99)))):  # nearest grid point 100
      map_data = flex.double(flex.grid(100, 100, 100), 0.)
      map_data[i_site, i_site, i_site] = 1.
      sites_cart = unit_cell.orthogonalize(flex.vec3_double([(u, u, u)]))
      for boundary_tolerance, i_min, i_max in bounds_by_tolerance:
        lower_bounds, upper_bounds = get_range(sites = sites_cart,
          unit_cell = unit_cell, map_data = map_data,
          boundary_tolerance = boundary_tolerance, out = null_out())
        assert lower_bounds == [i_min] * 3 and upper_bounds == [i_max] * 3, \
          "cell %s, x %s, tolerance %s: grid %s to %s" % (parameters, u,
          boundary_tolerance, lower_bounds, upper_bounds)
        box = maptbx.copy(map_data, tuple(lower_bounds), tuple(upper_bounds))
        assert flex.sum(box.as_1d()) == 1., \
          "cell %s, x %s, tolerance %s: box %s to %s misses the site" % (
          parameters, u, boundary_tolerance, lower_bounds, upper_bounds)

if (__name__ == "__main__"):
  exercise_get_range()
  exercise_get_range_near_faces()
  print("OK")
