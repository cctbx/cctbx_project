"""
The segmentation that local sharpening runs (get_target_boxes) writes its
files under the output directory it is given, not into ./segmented_maps of
the current directory, and its log to the output stream it is given, not to
standard output. Two regions done in one working directory then do not
share files.
"""
import contextlib, os
from io import StringIO

def run_get_target_boxes(map_data, crystal_symmetry, output_directory):
  """get_target_boxes as local sharpening calls it; returns its log and
  what it wrote to standard output."""
  from cctbx.maptbx.segment_and_split_map import sharpening_info, \
    get_target_boxes
  si = sharpening_info(n_real = map_data.all())
  si.crystal_symmetry = crystal_symmetry
  si.resolution = 3
  si.solvent_fraction = 0.88
  si.box_size = [40, 40, 40]
  si.target_n_overlap = 10
  si.output_directory = output_directory
  out = StringIO()
  stdout = StringIO()
  with contextlib.redirect_stdout(stdout):
    get_target_boxes(si = si, map = map_data.deep_copy(), out = out)
  return out.getvalue(), stdout.getvalue()

def exercise():
  """Two regions, each with its own directory."""
  from iotbx.map_model_manager import map_model_manager
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  map_data = mmm.map_manager().map_data()
  crystal_symmetry = mmm.map_manager().crystal_symmetry()
  start_dir = os.getcwd()
  work_dir = os.path.join(start_dir, "tst_local_sharpening_output")
  os.mkdir(work_dir)
  os.chdir(work_dir)
  try:
    names = ["region_1", "region_2"]
    for name in names:
      os.mkdir(name)
      log, stdout = run_get_target_boxes(map_data, crystal_symmetry, name)
      assert sorted(os.listdir(".")) == sorted(names[:names.index(name)+1]), \
        "output_directory = %s: files written outside it: %s" % (
        name, sorted(os.listdir(".")))
      assert stdout == "", "output_directory = %s: %d lines on stdout" % (
        name, len(stdout.splitlines()))
      assert os.path.isfile(os.path.join(name, "segmented_maps",
        "segment_and_split_map_info.pkl")), os.listdir(name)
      assert "Writing summary information to: %s" % os.path.join(name,
        "segmented_maps", "segment_and_split_map_info.pkl") in log
  finally:
    os.chdir(start_dir)

if __name__ == "__main__":
  exercise()
  print("OK")
