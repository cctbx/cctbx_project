"""
Arguments of segment_and_split_map that are not used are reported in the
log, once each, and arguments that are used are not.
"""
import os
from io import StringIO
from cctbx import crystal
from scitbx.array_family import flex
from cctbx.maptbx.segment_and_split_map import get_params, set_up_si

note = "NOTE: argument not recognised and ignored: "

def get(args):
  """The parameters segment_and_split_map reads from args, and its log."""
  log = StringIO()
  params = get_params(args, return_params_only = True, out = log)
  return params, log.getvalue()

def exercise_unknown_argument_is_reported():
  """An argument with a name the program does not have is ignored, as
  before, and the log says so, once for each."""
  params, log = get(["nonsense_name = 3", "resolution = 3.5",
    "resolution_dependent_b_sharpen = 1 2 3", "bare_word"])
  assert params.crystal_info.resolution == 3.5
  assert params.map_modification.resolution_dependent_b is None
  for arg in ("nonsense_name = 3", "resolution_dependent_b_sharpen = 1 2 3",
      "bare_word"):
    assert log.count(note + arg + "\n") == 1, (arg, log)
  assert log.count(note) == 3, log

def exercise_known_arguments_are_not_reported():
  """Full and partial names, a multiple choice, a list, a parameter file, a
  sequence file given by name alone, and an empty argument give no note."""
  eff_file = "tst_ssm_args.eff"
  seq_file = "tst_ssm_args_seq.dat"
  with open(eff_file, "w") as f:
    f.write("crystal_info {\n  solvent_content = 0.4\n}\n")
  with open(seq_file, "w") as f:
    f.write("> one chain\nMKVLAAGIVGLLLAQPSQE\n")
  try:
    params, log = get(["resolution = 3.5", "crystal_info.chain_type = RNA",
      "map_modification.b_iso = 80", "auto_sharpen_methods = *b_iso",
      "resolution_dependent_b = 1 2 3", "soft_mask = False",
      "--verbose", "", eff_file, seq_file])
  finally:
    os.remove(eff_file)
    os.remove(seq_file)
  assert note not in log, log
  assert params.crystal_info.resolution == 3.5
  assert params.crystal_info.chain_type == "RNA"
  assert params.map_modification.b_iso == 80
  assert params.map_modification.auto_sharpen_methods == ["b_iso"]
  assert params.map_modification.resolution_dependent_b == [1, 2, 3]
  assert params.map_modification.soft_mask is False
  assert params.control.verbose is True
  assert params.crystal_info.solvent_content == 0.4
  assert os.path.basename(params.input_files.seq_file) == seq_file

def exercise_set_up_si_writes_note_to_its_log():
  """set_up_si forwards use_local_aniso, which is not a parameter; the note
  goes to the log set_up_si was given. This relies on set_up_si forwarding
  use_local_aniso; if that name is removed from its list, switch to another
  trigger, such as an empty value: {"resolution": 3, "output_directory": ""}
  gives "output_directory = "."""
  log = StringIO()
  set_up_si(var_dict = {"resolution": 3, "use_local_aniso": True},
    crystal_symmetry = crystal.symmetry((20, 20, 20, 90, 90, 90), "P1"),
    map = flex.double(flex.grid(8, 8, 8), 0), out = log)
  assert log.getvalue().count(note + "use_local_aniso = True\n") == 1, \
    log.getvalue()

if (__name__ == "__main__"):
  exercise_unknown_argument_is_reported()
  exercise_known_arguments_are_not_reported()
  exercise_set_up_si_writes_note_to_its_log()
  print("OK")
