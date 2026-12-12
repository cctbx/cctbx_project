"""
Small faults in the commands the agent writes.

1. sanitize_command cut a file argument whose path has "word=" in it
   (work/foo=options.phil became work/).  A setting's name now has to
   start an argument.

Run with: libtbx.python tests/tst_command_small_fixes.py
"""

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(_HERE)
if _PARENT not in sys.path:
    sys.path.insert(0, _PARENT)

from agent import command_postprocessor as cp


# ---- 1. file arguments with "word=" in the path -----------------------

def test_a_file_path_with_an_equals_sign_is_kept():
    """The path is kept whole; a setting beside it is still examined."""
    for name in ("work/foo=options.phil", "work/foo=model.pdb.gz",
                 "/data/a=b/c=d.eff.gz", "../foo=1", "work/unit_cell=None",
                 "work/space_group=determination", "work/my-file=x.phil",
                 "C:\\data\\foo=options.phil",
                 '"my dir/foo=options.phil"', "'work/foo=options.phil'",
                 '"work/a=b =options.phil"'):
        for program in ("phenix.refine", "phenix.autobuild",
                        "phenix.map_symmetry"):
            command = "%s model.pdb %s data.mtz" % (program, name)
            logs = []
            cleaned = cp.sanitize_command(
                command + " foo=1", program, log=logs.append)
            assert cleaned == command, (command, cleaned)
            # one log line, for foo=1
            assert len(logs) == 1 and "'foo=1'" in logs[0], logs
    # also when the word is on the list of settings not to be used
    cleaned = cp.sanitize_command(
        "phenix.refine model.pdb work/ncs=a.phil data.mtz ncs=True",
        "phenix.refine", bad_inject_params=set(["ncs"]))
    assert cleaned == "phenix.refine model.pdb work/ncs=a.phil data.mtz", \
        cleaned
    # the "Not <word>" pass leaves such a path alone too
    command = 'phenix.refine "my dir/unit_cell=Not available" data.mtz'
    assert cp.sanitize_command(command, "phenix.refine") == command, \
        cp.sanitize_command(command, "phenix.refine")
    # a path that ends in "=" does not take the next argument with it
    for bad in ("space_group=determination", "space_group=None", "foo=1"):
        command = "phenix.refine model.pdb work/a= %s data.mtz" % bad
        cleaned = cp.sanitize_command(command, "phenix.refine")
        assert cleaned == "phenix.refine model.pdb work/a= data.mtz", \
            (command, cleaned)


def test_settings_that_start_an_argument_are_cleaned():
    """After white space, after a closing quote, and with dashes."""
    for command, expected in (
            ("phenix.refine m.pdb d.mtz foo=1 nproc=2",
             "phenix.refine m.pdb d.mtz nproc=2"),
            ("phenix.refine m.pdb d.mtz\tfoo=1\nnproc=2",
             "phenix.refine m.pdb d.mtz\nnproc=2"),
            ("foo=1 phenix.refine m.pdb", "phenix.refine m.pdb"),
            ("phenix.refine m.pdb d.mtz space_group = None nproc=2",
             "phenix.refine m.pdb d.mtz nproc=2"),
            ('phenix.refine m.pdb d.mtz foo="a b" nproc=2',
             "phenix.refine m.pdb d.mtz nproc=2"),
            ('phenix.refine "dir/model.pdb"space_group=None d.mtz',
             'phenix.refine "dir/model.pdb" d.mtz'),
            ("phenix.refine 'dir/model.pdb'space_group=None d.mtz",
             "phenix.refine 'dir/model.pdb' d.mtz"),
            ('phenix.refine m.pdb d.mtz '
             'crystal_symmetry.space_group="None"foo=1',
             "phenix.refine m.pdb d.mtz"),
            # a setting whose value holds a path with "=" is one argument
            ('phenix.refine m.pdb d.mtz job_title="see work/a=b" foo=1',
             'phenix.refine m.pdb d.mtz job_title="see work/a=b"'),
            ("phenix.refine m.pdb d.mtz foo=work/options.phil",
             "phenix.refine m.pdb d.mtz foo=work/options.phil"),
            ("phenix.refine m.pdb d.mtz xray_data.high_resolution=2.5",
             "phenix.refine m.pdb d.mtz xray_data.high_resolution=2.5")):
        cleaned = cp.sanitize_command(command, "phenix.refine")
        assert cleaned == expected, (command, cleaned)
    # with dashes the setting is found (the dashes are not part of it)
    for command in ("phenix.refine m.pdb d.mtz --foo=bar nproc=2",
                    "phenix.refine m.pdb d.mtz -foo=bar nproc=2",
                    "phenix.refine m.pdb d.mtz --space_group=determination"):
        cleaned = cp.sanitize_command(command, "phenix.refine")
        assert "foo" not in cleaned and "space_group" not in cleaned, \
            (command, cleaned)


def run_all_tests():
    try:
        import yaml  # noqa: F401 (the agent's rules come from YAML)
    except ImportError:
        print("Skipping tst_command_small_fixes: PyYAML not available")
        return
    test_a_file_path_with_an_equals_sign_is_kept()
    test_settings_that_start_an_argument_are_cleaned()


if __name__ == "__main__":
    run_all_tests()
    print("OK")
