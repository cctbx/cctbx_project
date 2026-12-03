"""
segment_and_split_map.get_bounds_for_au_box: the bounds it returns are grid
points of the original map, so a box cut from the original map with them
holds the asymmetric-unit sites it found, also when the density-selected box
does not start at the map origin.
"""
import os
import libtbx.load_env
from libtbx.utils import null_out
from iotbx.data_manager import DataManager
from cctbx.maptbx.segment_and_split_map import get_params_from_args, \
  get_bounds_for_au_box
from mmtbx.command_line.map_box import run as run_map_box

def exercise_au_box_bounds_on_original_map():
  data_dir = libtbx.env.find_in_repositories(
    relative_path = "phenix_regression/segment_and_split_map",
    test = os.path.isdir)
  if data_dir is None:
    print("Skipping: phenix_regression not available")
    return
  dm = DataManager()
  mm = dm.get_real_map(os.path.join(data_dir, "short.ccp4"))
  ncs_object = dm.get_ncs_spec(os.path.join(data_dir, "short.ncs_spec"))
  map_data = mm.map_data()
  crystal_symmetry = mm.crystal_symmetry()
  params = get_params_from_args(["resolution=3", "random_points=10",
    "n_au_box=1", "write_output_maps=False"])
  # The density-selected box, as segment_and_split_map makes it
  box = run_map_box(["density_select = True", "output_format = ccp4",
      "keep_input_unit_cell_and_grid = False"],
    map_data = map_data, crystal_symmetry = crystal_symmetry,
    ncs_object = ncs_object, write_output_files = False, wrapping = False,
    log = null_out())
  assert tuple(box.shift_cart) != (0, 0, 0), box.shift_cart
  lower_bounds, upper_bounds, sites_cart = get_bounds_for_au_box(params,
    box = box, out = null_out())
  assert lower_bounds is not None, "no au box found"
  # Every site of the asymmetric unit is inside the bounds, in grid units of
  # the original map
  unit_cell = crystal_symmetry.unit_cell()
  n_real = map_data.all()
  grids = [[u * n for u, n in zip(unit_cell.fractionalize(s), n_real)]
    for s in sites_cart]
  outside = []
  for grid in grids:
    if not all(l - 0.5 <= g <= u + 0.5
        for g, l, u in zip(grid, lower_bounds, upper_bounds)):
      outside.append(tuple(round(g, 1) for g in grid))
  print("bounds %s to %s; %d of %d sites outside" % (
    lower_bounds, upper_bounds, len(outside), sites_cart.size()))
  assert not outside, "bounds %s to %s; %d of %d sites outside, first %s" % (
    lower_bounds, upper_bounds, len(outside), sites_cart.size(), outside[0])
  # and the bounds are close to the sites: within the boundary tolerance
  #  (the resolution) plus one grid point
  for k, (a, n) in enumerate(zip(unit_cell.parameters()[:3], n_real)):
    margin = params.crystal_info.resolution * n / a + 1
    g_min = min(g[k] for g in grids)
    g_max = max(g[k] for g in grids)
    assert g_min - margin <= lower_bounds[k] and \
        upper_bounds[k] <= g_max + margin, \
      "axis %d: bounds %s to %s, sites %.1f to %.1f, margin %.1f" % (
      k, lower_bounds[k], upper_bounds[k], g_min, g_max, margin)

if (__name__ == "__main__"):
  exercise_au_box_bounds_on_original_map()
  print("OK")
