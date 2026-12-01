import os
from io import StringIO
from cctbx.maptbx.segment_and_split_map import get_params

note = "NOTE: argument not recognised and ignored: "

def get(args):
  """The parameters segment_and_split_map reads from args, and its log."""
  log = StringIO()
  params = get_params(args, return_params_only = True, out = log)
  return params, log.getvalue()

def exercise_unknown_argument_is_reported():
  # an argument with a name the program does not have is ignored, as
  #  before, and the log now says so, once for each
  params, log = get(["nonsense_name = 3", "resolution = 3.5",
    "resolution_dependent_b_sharpen = 1 2 3", "bare_word"])
  assert params.crystal_info.resolution == 3.5
  assert params.map_modification.resolution_dependent_b is None
  for arg in ("nonsense_name = 3", "resolution_dependent_b_sharpen = 1 2 3",
      "bare_word"):
    assert log.count(note + arg + "\n") == 1, (arg, log)
  assert log.count(note) == 3, log

def exercise_known_arguments_are_not_reported():
  # full and partial names, a multiple choice, a list, a parameter file, a
  #  sequence file given by name alone, and an empty argument
  with open("tst_ssm_args.eff", "w") as f:
    f.write("crystal_info {\n  solvent_content = 0.4\n}\n")
  with open("tst_ssm_args_seq.dat", "w") as f:
    f.write("> one chain\nMKVLAAGIVGLLLAQPSQE\n")
  params, log = get(["resolution = 3.5", "crystal_info.chain_type = RNA",
    "map_modification.b_iso = 80", "auto_sharpen_methods = *b_iso",
    "resolution_dependent_b = 1 2 3", "soft_mask = False",
    "--verbose", "", "tst_ssm_args.eff", "tst_ssm_args_seq.dat"])
  assert note not in log, log
  assert "not recognised" not in log, log
  assert params.crystal_info.resolution == 3.5
  assert params.crystal_info.chain_type == "RNA"
  assert params.map_modification.b_iso == 80
  assert params.map_modification.auto_sharpen_methods == ["b_iso"]
  assert params.map_modification.resolution_dependent_b == [1, 2, 3]
  assert params.map_modification.soft_mask is False
  assert params.control.verbose is True
  assert params.crystal_info.solvent_content == 0.4
  assert os.path.basename(params.input_files.seq_file) == \
    "tst_ssm_args_seq.dat"

if (__name__ == "__main__"):
  exercise_unknown_argument_is_reported()
  exercise_known_arguments_are_not_reported()
  print("OK")
