"""
Small fixes in cctbx.maptbx.segment_and_split_map, one test function per
fix. Each function fails without its fix. Files are written in the current
folder, under names that start with tst_ssm_small_, and in ./segmented_maps
only when that is absent (it is then removed); output of an earlier run is
removed first. Function names given on the command line run only
those functions.
"""
import math
import os
import random
import shutil
import sys
from io import StringIO

PREFIX = "tst_ssm_small_"

def tst_unrecognised_arguments():
  """Arguments that are not used are reported in the log, once each; used
  arguments are not; set_up_si writes the note to the log it was given."""
  from cctbx import crystal
  from scitbx.array_family import flex
  from cctbx.maptbx.segment_and_split_map import get_params, set_up_si
  note = "NOTE: argument not recognised and ignored: "
  def get(args):
    log = StringIO()
    params = get_params(args, return_params_only = True, out = log)
    return params, log.getvalue()
  # unknown arguments are ignored, as before, and noted once each
  params, log = get(["nonsense_name = 3", "resolution = 3.5",
    "resolution_dependent_b_sharpen = 1 2 3", "bare_word"])
  assert params.crystal_info.resolution == 3.5, \
    "resolution %s" % params.crystal_info.resolution
  assert params.map_modification.resolution_dependent_b is None, \
    "resolution_dependent_b %s" % params.map_modification.resolution_dependent_b
  for arg in ("nonsense_name = 3", "resolution_dependent_b_sharpen = 1 2 3",
      "bare_word"):
    assert log.count(note + arg + "\n") == 1, (arg, log)
  assert log.count(note) == 3, log
  # full and partial names, a choice, a list, a parameter file, a sequence
  #  file given by name alone and an empty argument give no note
  eff_file = PREFIX + "args.eff"
  seq_file = PREFIX + "args_seq.dat"
  with open(eff_file, "w") as f:
    f.write("crystal_info {\n  solvent_content = 0.4\n}\n")
  with open(seq_file, "w") as f:
    f.write("> one chain\nMKVLAAGIVGLLLAQPSQE\n")
  params, log = get(["resolution = 3.5", "crystal_info.chain_type = RNA",
    "map_modification.b_iso = 80", "auto_sharpen_methods = *b_iso",
    "resolution_dependent_b = 1 2 3", "soft_mask = False",
    "--verbose", "", eff_file, seq_file])
  assert note not in log, log
  ci = params.crystal_info
  mm = params.map_modification
  for name, value, expected in (
      ("resolution", ci.resolution, 3.5),
      ("chain_type", ci.chain_type, "RNA"),
      ("b_iso", mm.b_iso, 80),
      ("auto_sharpen_methods", mm.auto_sharpen_methods, ["b_iso"]),
      ("resolution_dependent_b", mm.resolution_dependent_b, [1, 2, 3]),
      ("soft_mask", mm.soft_mask, False),
      ("verbose", params.control.verbose, True),
      ("solvent_content", ci.solvent_content, 0.4),
      ("seq_file", os.path.basename(str(params.input_files.seq_file)),
        seq_file)):
    assert value == expected, "%s: %s, expected %s" % (name, value, expected)
  # set_up_si forwards use_local_aniso, which is not a parameter; the note
  #  goes to the log set_up_si was given (if use_local_aniso is no longer
  #  forwarded, use another trigger, such as an empty output_directory)
  log = StringIO()
  set_up_si(var_dict = {"resolution": 3, "use_local_aniso": True},
    crystal_symmetry = crystal.symmetry((20, 20, 20, 90, 90, 90), "P1"),
    map = flex.double(flex.grid(8, 8, 8), 0), out = log)
  assert log.getvalue().count(note + "use_local_aniso = True\n") == 1, \
    log.getvalue()

TESTS = [tst_unrecognised_arguments]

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
