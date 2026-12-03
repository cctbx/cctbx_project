"""
segment_and_split_map.mask_from_sites_and_map: the mask marks only grid
points near the sites, whatever the map values (here a map of whole numbers,
almost all exactly 1).
"""
from cctbx.array_family import flex
from cctbx import uctbx
from cctbx.maptbx.segment_and_split_map import mask_from_sites_and_map

def exercise_site_mask():
  unit_cell = uctbx.unit_cell((16, 16, 16, 90, 90, 90))
  map_data = flex.double(flex.grid(8, 8, 8), 1.)  # 2 A grid, values 1
  map_data[0, 0, 0] = 0.
  map_data[1, 1, 1] = 2.
  for sites_cart, expected in (
      (flex.vec3_double(), []),                         # no sites: empty
      (flex.vec3_double([(4., 4., 4.)]), [(2, 2, 2)])):  # one grid point
    mask = mask_from_sites_and_map(map_data = map_data,
      unit_cell = unit_cell, sites_cart = sites_cart, radius = 0.1)
    marked = [i for i in flex.nested_loop(mask.all()) if mask[i]]
    print("%d sites: %d points marked" % (sites_cart.size(), len(marked)))
    assert marked == expected, "%d sites: %d points marked, first %s" % (
      sites_cart.size(), len(marked), marked[:3])

if (__name__ == "__main__"):
  exercise_site_mask()
  print("OK")
