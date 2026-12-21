"""A space group given in the advice is compared with the data file by its
symmetry operations, not by its number.

P 2 21 21 and P 21 21 2 are two settings of space group 18: the same number
and different operations. A command for data recorded in one must not get
the other as crystal_symmetry.space_group.

Each case is checked on both routes of postprocess_command: the directive
(inject_crystal_symmetry) and a space group already in the command
(sanitize_command). The MTZ files are written in the current folder.
"""

from __future__ import absolute_import, division, print_function

import os
import shlex
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from agent.command_postprocessor import postprocess_command

PROGRAM = "phenix.refine"

def write_mtz(file_name, setting):
  from cctbx import crystal, miller
  from cctbx.array_family import flex
  symmetry = crystal.symmetry(
    unit_cell=(50, 70, 90, 90, 90, 90), space_group_symbol=setting)
  miller_set = miller.set(symmetry, flex.miller_index([(1, 2, 3)]), False)
  amplitudes = miller.array(miller_set, flex.double([100]), flex.double([2]))
  amplitudes.set_observation_type_xray_amplitude()
  amplitudes.as_mtz_dataset(column_root_label="F").mtz_object().write(
    file_name)

def check_setting(file_name, setting, expected):
  """expected: the given setting stays in (True) or is kept out of (False)
  the command."""
  command = '%s model.pdb %s' % (PROGRAM, file_name)
  parameter = "crystal_symmetry.space_group=" + setting
  directives = {"program_settings": {"default": {"space_group": setting}}}
  for route, result in (
      ("directive", postprocess_command(
        command, PROGRAM, directives=directives)),
      ("in command", postprocess_command(
        command + ' crystal_symmetry.space_group="%s"' % setting, PROGRAM)),
      ):
    found = parameter in shlex.split(result)
    assert found == expected, (
      "%s, %s with space group %r: in command %s, expected %s; command %r"
      % (route, file_name, setting, found, expected, result))

def test_other_setting_of_same_number():
  write_mtz("tst_command_symmetry_setting_p22121.mtz", "P 2 21 21")
  check_setting("tst_command_symmetry_setting_p22121.mtz", "P 21 21 2", False)

def test_same_setting_other_spelling():
  write_mtz("tst_command_symmetry_setting_p22121.mtz", "P 2 21 21")
  check_setting("tst_command_symmetry_setting_p22121.mtz", "P22121", True)

def test_same_setting_in_other_file():
  write_mtz("tst_command_symmetry_setting_p21212.mtz", "P 21 21 2")
  check_setting("tst_command_symmetry_setting_p21212.mtz", "P 21 21 2", True)

def test_other_number():
  write_mtz("tst_command_symmetry_setting_p22121.mtz", "P 2 21 21")
  check_setting("tst_command_symmetry_setting_p22121.mtz", "P 1", False)

def test_no_data_file_to_compare():
  missing = "tst_command_symmetry_setting_missing.mtz"
  assert not os.path.exists(missing)
  check_setting(missing, "P 21 21 2", True)

def run_all_tests():
  try:
    # what write_mtz and the comparison use; a source tree of cctbx
    # without its compiled extensions also ends here
    from cctbx import crystal, miller  # noqa: F401
    from cctbx.array_family import flex  # noqa: F401
    from iotbx import mtz  # noqa: F401
  except ImportError:
    print("  SKIP (cctbx or iotbx unavailable)")
    return
  for test in (test_other_setting_of_same_number,
      test_same_setting_other_spelling, test_same_setting_in_other_file,
      test_other_number, test_no_data_file_to_compare):
    test()
    print("  PASS: %s" % test.__name__)

if __name__ == "__main__":
  run_all_tests()
  print("OK")
