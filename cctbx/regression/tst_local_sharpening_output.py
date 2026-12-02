"""
The segmentation that local sharpening runs (get_target_boxes) writes its
files under the output directory it is given, not into ./segmented_maps of
the current directory, and its log to the output stream it is given, not to
standard output. Two regions done in one working directory then do not
share files. With the default output directory, segmented_maps, the files
stay in ./segmented_maps.
"""
import os, shutil, sys, tempfile
from io import StringIO

def run_get_target_boxes(map_data, crystal_symmetry, output_directory):
  """get_target_boxes as local sharpening calls it; returns its log and
  what reached file descriptor 1 (standard output) meanwhile. The capture is
  at the descriptor because the out = sys.stdout defaults in
  segment_and_split_map are bound at import, so replacing sys.stdout does
  not see them."""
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
  sys.stdout.flush()
  saved_fd = os.dup(1)
  with tempfile.TemporaryFile(mode = "w+") as captured:
    os.dup2(captured.fileno(), 1)
    try:
      get_target_boxes(si = si, map = map_data.deep_copy(), out = out)
    finally:
      sys.stdout.flush()
      sys.__stdout__.flush()
      os.dup2(saved_fd, 1)
      os.close(saved_fd)
    captured.seek(0)
    stdout = captured.read()
  return out.getvalue(), stdout

def exercise():
  """Three regions, each with its own directory (one with a name that PHIL
  would change if it were not quoted), then the default directory, then two
  other spellings of the default directory."""
  from iotbx.map_model_manager import map_model_manager
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  map_data = mmm.map_manager().map_data()
  crystal_symmetry = mmm.map_manager().crystal_symmetry()
  start_dir = os.getcwd()
  work_dir = tempfile.mkdtemp(prefix = "tst_local_sharpening_output_")
  os.chdir(work_dir)
  try:
    names = ["region_1", "region_2", "region  3;x", "segmented_maps"]
    for name in names:
      os.mkdir(name)
      log, stdout = run_get_target_boxes(map_data, crystal_symmetry, name)
      assert sorted(os.listdir(".")) == sorted(names[:names.index(name)+1]), \
        "output_directory = %s: files written outside it: %s" % (
        name, sorted(os.listdir(".")))
      assert stdout == "", "output_directory = %s: written to stdout:\n%s" % (
        name, stdout)
      if name == "segmented_maps":
        info_file = os.path.join(name, "segment_and_split_map_info.pkl")
      else:
        info_file = os.path.join(name, "segmented_maps",
          "segment_and_split_map_info.pkl")
      assert os.path.isfile(info_file), \
        "output_directory = %s: no %s; it has %s" % (
        name, info_file, os.listdir(name))
      for text in ["Writing summary information to: %s" % info_file,
          "Atoms written to %s" % os.path.join(name, "sharpening_centers.pdb"),
          "Atoms written to %s" % os.path.join(name,
            "ncs_sharpening_centers.pdb")]:
        assert text in log, "output_directory = %s: not in the log: %s" % (
          name, text)
    # Other spellings of the default directory, before it exists
    os.mkdir("spelled")
    os.chdir("spelled")
    for name in ["segmented_maps" + os.sep, os.path.join(".", "segmented_maps")]:
      log, stdout = run_get_target_boxes(map_data, crystal_symmetry, name)
      info_file = os.path.join("segmented_maps", "segment_and_split_map_info.pkl")
      assert os.path.isfile(info_file), "output_directory = %s: no %s" % (
        name, info_file)
      shutil.rmtree("segmented_maps")
  finally:
    os.chdir(start_dir)
    shutil.rmtree(work_dir)

if __name__ == "__main__":
  exercise()
  print("OK")
