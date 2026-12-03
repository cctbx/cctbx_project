"""
segment_and_split_map writes the sharpened map with the unit cell of the
input, whether the map comes from a file or as map_data.
"""
import os, shutil, tempfile
from io import StringIO

def sharpened_map(args, **kw):
  """Run segment_and_split_map up to the shift and read the sharpened map."""
  import iotbx.mrcfile
  from cctbx.maptbx.segment_and_split_map import run
  run(["resolution = 3", "b_iso = 50", "solvent_content = 0.5",
    "shift_only = True", "density_select = False"] + args,
    out = StringIO(), **kw)
  return iotbx.mrcfile.map_reader(
    file_name = os.path.join("segmented_maps", "sharpened_map.ccp4"))

def exercise():
  """Sharpen a generated map given as map_data, and a box of it in a file."""
  from iotbx.map_model_manager import map_model_manager
  from libtbx.test_utils import approx_equal
  start_dir = os.getcwd()
  work_dir = tempfile.mkdtemp(prefix = "tst_ssm_map_data_")
  os.chdir(work_dir)
  try:
    mmm = map_model_manager()
    mmm.generate_map(d_min = 3)
    mm = mmm.map_manager()
    cell = mm.crystal_symmetry().unit_cell().parameters()
    # map as map_data: no file to take the unit cell from
    m = sharpened_map([], map_data = mm.map_data(),
      crystal_symmetry = mm.crystal_symmetry())
    assert approx_equal(m.unit_cell().parameters(), cell, eps = 0.01), \
      (m.unit_cell().parameters(), cell)
    assert tuple(m.unit_cell_grid) == tuple(mm.unit_cell_grid), \
      (m.unit_cell_grid, mm.unit_cell_grid)
    # box of the map in a file: the sharpened map keeps the full cell
    mmm.box_all_maps_with_bounds_and_shift_origin(lower_bounds = (5, 5, 5),
      upper_bounds = (20, 25, 20))
    mmm.map_manager().write_map("box.ccp4")
    m = sharpened_map(["map_file = box.ccp4"])
    assert approx_equal(m.unit_cell().parameters(), cell, eps = 0.01), \
      (m.unit_cell().parameters(), cell)
    assert tuple(m.unit_cell_grid) == tuple(mm.unit_cell_grid), \
      (m.unit_cell_grid, mm.unit_cell_grid)
  finally:
    os.chdir(start_dir)
    shutil.rmtree(work_dir)

if (__name__ == "__main__"):
  exercise()
  print("OK")
