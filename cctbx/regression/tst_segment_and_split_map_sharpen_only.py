"""
segment_and_split_map with sharpen_only = True stops after sharpening and
returns the tracking data, with the solvent fraction from the sharpening
step.
"""
import os, shutil, tempfile
from io import StringIO

def exercise_sharpen_only():
  """Sharpen a small generated map with resolution_dependent_b and stop."""
  from iotbx.map_model_manager import map_model_manager
  from cctbx.maptbx.segment_and_split_map import run
  start_dir = os.getcwd()
  work_dir = tempfile.mkdtemp(prefix = "tst_ssm_sharpen_only_")
  os.chdir(work_dir)
  try:
    mmm = map_model_manager()
    mmm.generate_map(d_min = 3)
    mmm.map_manager().write_map("map.ccp4")
    log = StringIO()
    map_data, ncs_obj, tracking_data = run(["map_file = map.ccp4",
      "resolution = 3", "resolution_dependent_b = 0.5 1 1.5",
      "sharpen_only = True"], out = log)
    assert (map_data, ncs_obj) == (None, None), (map_data, ncs_obj)
    assert "Stopping after sharpening" in log.getvalue(), \
      "no stop after sharpening in the log:\n" + log.getvalue()[-500:]
    assert tracking_data.solvent_fraction is not None, \
      tracking_data.solvent_fraction
  finally:
    os.chdir(start_dir)
    shutil.rmtree(work_dir)

if (__name__ == "__main__"):
  exercise_sharpen_only()
  print("OK")
