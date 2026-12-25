"""
Tests that a named data file gives way to the locked R-free flag file
for the programs marked for it (phenix.refine and phenix.autobuild).

After the first refinement the session locks one data file, the one that
holds the R-free flags (session_info["rfree_mtz"]).  When the command
builder chooses the data file it takes the locked file, for every
program but phenix.autosol.  When the reply of the language model names
another data file, the locked file used to be put back for
phenix.refine only: phenix.autobuild was run on the original data file,
which has no R-free flags, and so built and refined with another test
set.

Which programs put the locked file back is set in
knowledge/programs.yaml (keep_locked_rfree_data).

The file names are made up; no file is opened and no program is run.

Run with: python tests/tst_rfree_lock_named_data.py
"""

from __future__ import absolute_import, division, print_function
import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
  assert_equal, assert_true, assert_in, run_tests_with_fail_fast)


# ---------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------

BETA = "/data/beta-blip/beta_blip_P3221.mtz"       # original, no flags
LOCK = "/run/sub_03_refine/refine_001_data.mtz"    # locked, has flags
MODEL = "/run/sub_04_refine/refine_002_001.pdb"
MAP = "/run/sub_04_refine/refine_002_001.mtz"
SEQ = "/data/beta-blip/sequence.fa"
FILES = [BETA, LOCK, MODEL, MAP, SEQ]
RMAP = {"beta_blip_P3221.mtz": False, "refine_001_data.mtz": True}

# The programs that put the locked file back in place of a named file
KEEP = ("phenix.refine", "phenix.autobuild")


def _build(program, named=None, lock=LOCK, strategy=None, rmap=RMAP,
           files_local=None):
  """Build a command as the graph does: the files the reply names are
  state["corrected_files"].  Returns (command, log lines, notes to the
  user)."""
  from agent.command_builder import CommandBuilder, CommandContext
  state = {
    "session_info": {
      "experiment_type": "xray",
      "rfree_mtz": lock,
      "mtz_rfree_map": rmap,
    },
    "directives": {},
  }
  if files_local is not None:
    state["files_local"] = files_local
  if named:
    state["corrected_files"] = named
  if strategy:
    state["strategy"] = strategy
  context = CommandContext.from_state(state)
  logs = []
  context.log = logs.append
  builder = CommandBuilder()
  command = builder.build(program, list(FILES), context)
  return command, logs, list(builder._user_notes)


def _data_files(command):
  """The data files of a command: every word that is, or ends in,
  one of the two data file names."""
  found = []
  for word in (command or "").split():
    value = word.split("=")[-1]
    if value in (BETA, LOCK):
      found.append(value)
  return found


# ---------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------

def test_autobuild_named_data_gives_way_to_the_locked_file():
  """The reported case: the reply names the original data file for
  phenix.autobuild after a refinement has made the R-free flags."""
  print("Test: autobuild_named_data_gives_way_to_the_locked_file")
  for named in ({"data_mtz": BETA},
                {"data_mtz": BETA, "model": MODEL},
                {"data_mtz": BETA, "model": MODEL, "seq_file": SEQ}):
    command, logs, notes = _build("phenix.autobuild", named)
    assert_true(command, "a command is built: %s" % named)
    assert_true(command.startswith("phenix.autobuild "), command)
    assert_equal(_data_files(command), [LOCK], command)
    assert_in("data=%s" % LOCK, command.split(), command)
    assert_in(MODEL, command, command)
    # the user is told, in the words used for phenix.refine
    assert_equal(notes, [
      "phenix.autobuild: %s was not used as a data file. %s, which has "
      "the R-free flags of this session, is the data file"
      % (BETA, LOCK)], notes)
    assert_true(any("reconciled data_mtz -> locked R-free MTZ" in line
                    for line in logs), logs)
  print("  PASSED")


def test_a_named_file_of_unknown_flags_gives_way_too():
  """Nothing is known about the R-free flags of the named file (no
  record of it, and on the server no file can be read): it gives way to
  the locked file all the same, for phenix.autobuild as for
  phenix.refine."""
  print("Test: a_named_file_of_unknown_flags_gives_way_too")
  for program in KEEP:
    for files_local in (False, True, None):
      for rmap in ({}, None, {"refine_001_data.mtz": True}):
        command, logs, notes = _build(
          program, {"data_mtz": BETA, "model": MODEL}, rmap=rmap,
          files_local=files_local)
        tag = "%s, files_local=%s, %r" % (program, files_local, rmap)
        assert_true(command, tag)
        assert_equal(_data_files(command), [LOCK], tag)
        assert_equal(notes, [
          "%s: %s was not used as a data file. %s, which has the R-free "
          "flags of this session, is the data file"
          % (program, BETA, LOCK)], tag)
        assert_true(any(
          "reconciled data_mtz -> locked R-free MTZ "
          "(beta_blip_P3221.mtz was unverified)" in line
          for line in logs), "%s: %s" % (tag, logs))
  print("  PASSED")


def test_the_command_is_the_one_the_builder_makes_by_itself():
  """With the locked file put back, the command is the one built when
  the reply names no data file."""
  print("Test: the_command_is_the_one_the_builder_makes_by_itself")
  for program in KEEP:
    chosen, _, notes = _build(program, {"model": MODEL})
    assert_true(chosen, program)
    assert_equal(_data_files(chosen), [LOCK], chosen)
    assert_equal(notes, [], notes)
    named, _, notes = _build(program, {"data_mtz": BETA, "model": MODEL})
    assert_equal(named, chosen, program)
    assert_equal(len(notes), 1, notes)
  print("  PASSED")


def test_refine_is_as_before():
  """phenix.refine put the locked file back before; it still does."""
  print("Test: refine_is_as_before")
  command, logs, notes = _build(
    "phenix.refine", {"data_mtz": BETA, "model": MODEL})
  assert_true(command.startswith("phenix.refine "), command)
  assert_equal(_data_files(command), [LOCK], command)
  assert_equal(notes, [
    "phenix.refine: %s was not used as a data file. %s, which has "
    "the R-free flags of this session, is the data file"
    % (BETA, LOCK)], notes)
  print("  PASSED")


def test_nothing_is_put_back_where_it_does_not_apply():
  """No locked file, the locked file named, or no data file named: the
  command is built as before, with no note."""
  print("Test: nothing_is_put_back_where_it_does_not_apply")
  for program in KEEP:
    # no file is locked: the named file is the data file
    command, logs, notes = _build(
      program, {"data_mtz": BETA, "model": MODEL}, lock=None)
    assert_equal(_data_files(command), [BETA], command)
    assert_equal(notes, [], notes)
    # the locked file is the one named
    command, logs, notes = _build(
      program, {"data_mtz": LOCK, "model": MODEL})
    assert_equal(_data_files(command), [LOCK], command)
    assert_equal(notes, [], notes)
    assert_true(not any("reconciled" in line for line in logs), logs)
  print("  PASSED")


def test_other_programs_keep_the_named_file():
  """The programs not marked keep the data file the reply names, as
  before: the analysis of a named data file (phenix.xtriage), molecular
  replacement, and phenix.autosol, which never takes the locked file."""
  print("Test: other_programs_keep_the_named_file")
  for program in ("phenix.xtriage", "phenix.model_vs_data",
                  "phenix.phaser", "phenix.autosol",
                  "phenix.autobuild_denmod"):
    command, logs, notes = _build(
      program, {"data_mtz": BETA, "model": MODEL})
    assert_true(command, program)
    assert_equal(_data_files(command), [BETA], command)
    assert_equal(notes, [], notes)
  print("  PASSED")


def test_the_marked_programs_are_in_the_yaml():
  """The setting is read from programs.yaml: the two programs have it
  and no other has."""
  print("Test: the_marked_programs_are_in_the_yaml")
  from knowledge.yaml_loader import load_programs
  programs = load_programs()
  marked = sorted(name for name, entry in programs.items()
                  if (entry or {}).get("keep_locked_rfree_data"))
  assert_equal(marked, sorted(KEEP))
  for name in marked:
    assert_true(programs[name]["keep_locked_rfree_data"] is True, name)
  # the validator of the YAML knows the field
  from agent.yaml_tools import validate_yaml_structure
  issues = validate_yaml_structure(programs, "programs.yaml")
  about = [issue for issue in issues
           if "keep_locked_rfree_data" in str(issue)]
  assert_equal(about, [])
  # ... and takes true or false only
  for value in ("yes", "true", 1, None, [], {}):
    wrong = dict(programs)
    wrong["phenix.autobuild"] = dict(programs["phenix.autobuild"])
    wrong["phenix.autobuild"]["keep_locked_rfree_data"] = value
    issues = validate_yaml_structure(wrong, "programs.yaml")
    about = [issue for issue in issues
             if "keep_locked_rfree_data" in str(issue)]
    assert_equal(about, [("error", "Program 'phenix.autobuild' "
      "keep_locked_rfree_data must be true or false")], repr(value))
  for value in (True, False):
    right = dict(programs)
    right["phenix.xtriage"] = dict(programs["phenix.xtriage"])
    right["phenix.xtriage"]["keep_locked_rfree_data"] = value
    issues = validate_yaml_structure(right, "programs.yaml")
    assert_equal([issue for issue in issues
                  if "keep_locked_rfree_data" in str(issue)], [])
  print("  PASSED")


def test_the_setting_is_true_or_it_is_not_set():
  """The reader of the setting: only true in the program's entry puts
  the locked file back; a program with no entry, an entry without the
  setting, false, and a value that is not a boolean do not."""
  print("Test: the_setting_is_true_or_it_is_not_set")
  from agent.command_builder import CommandBuilder
  builder = CommandBuilder()
  for program in KEEP:
    assert_true(builder._keeps_locked_rfree_data(program) is True, program)
  for program in ("phenix.xtriage", "phenix.autosol",
                  "phenix.autobuild_denmod", "phenix.no_such_program",
                  "", None):
    assert_true(builder._keeps_locked_rfree_data(program) is False,
                program)
  for entry, expected in ((None, False), ({}, False),
                          ({"keep_locked_rfree_data": False}, False),
                          ({"keep_locked_rfree_data": "yes"}, False),
                          ({"keep_locked_rfree_data": "true"}, False),
                          ({"keep_locked_rfree_data": 1}, False),
                          ({"keep_locked_rfree_data": True}, True)):

    class Registry(object):
      def get_program(self, program, entry=entry):
        return entry

    stub = CommandBuilder()
    stub._registry = Registry()
    assert_true(stub._keeps_locked_rfree_data("phenix.x") is expected,
                entry)
  print("  PASSED")


def test_build_follows_the_setting():
  """build() follows the setting of the program's entry, not a list of
  program names: with it turned off phenix.autobuild and phenix.refine
  keep the named file, and with it turned on phenix.xtriage and
  phenix.model_vs_data give way to the locked file."""
  print("Test: build_follows_the_setting")
  from agent.command_builder import CommandBuilder, CommandContext

  def build(program, value):
    state = {
      "session_info": {"experiment_type": "xray", "rfree_mtz": LOCK,
                       "mtz_rfree_map": RMAP},
      "directives": {},
      "corrected_files": {"data_mtz": BETA, "model": MODEL},
    }
    context = CommandContext.from_state(state)
    context.log = lambda line: None
    builder = CommandBuilder()
    get_program = builder._registry.get_program

    def with_setting(name):
      entry = dict(get_program(name) or {})
      if name == program:
        if value is None:
          entry.pop("keep_locked_rfree_data", None)
        else:
          entry["keep_locked_rfree_data"] = value
      return entry

    builder._registry.get_program = with_setting
    try:
      command = builder.build(program, list(FILES), context)
    finally:
      del builder._registry.get_program
    return command, list(builder._user_notes)

  for program in ("phenix.autobuild", "phenix.refine",
                  "phenix.xtriage", "phenix.model_vs_data"):
    for value, data in ((True, LOCK), (False, BETA), (None, BETA),
                        ("yes", BETA)):
      command, notes = build(program, value)
      tag = "%s, %r" % (program, value)
      assert_true(command, tag)
      assert_equal(_data_files(command), [data], tag)
      assert_equal(len(notes), 1 if data == LOCK else 0, tag)
  print("  PASSED")


def test_the_other_settings_of_the_command_stay():
  """Only the data file changes: the settings of the reply are in the
  command as they are when the builder chooses the data file."""
  print("Test: the_other_settings_of_the_command_stay")
  strategy = {"refinement_data": "original", "n_cycle_build_max": 3}
  chosen, _, _ = _build(
    "phenix.autobuild", {"model": MODEL}, strategy=dict(strategy))
  named, _, notes = _build(
    "phenix.autobuild", {"data_mtz": BETA, "model": MODEL},
    strategy=dict(strategy))
  assert_equal(named, chosen)
  assert_equal(_data_files(named), [LOCK], named)
  for word in ("refinement_data=original", "n_cycle_build_max=3"):
    assert_in(word, named.split(), named)
  assert_equal(len(notes), 1, notes)
  print("  PASSED")


def test_with_data_files_that_can_be_read():
  """The same with small MTZ files on this disk (written by the helper
  of tst_rfree_lock_flag_settings.py): a named file without flags and
  a named file with other flags both give way to the locked file, on
  this computer and as on the server, where the files are not read."""
  print("Test: with_data_files_that_can_be_read")
  import shutil
  import tempfile
  from tests.tst_rfree_lock_flag_settings import _write_files
  from agent.command_builder import CommandBuilder, CommandContext
  folder = tempfile.mkdtemp(prefix="tst_rfree_lock_named_data_")
  try:
    paths = _write_files(folder)
    if paths is None:
      print("    SKIP (cctbx not available)")
      return
    rmap = {"lock.mtz": True, "other.mtz": True, "noflags.mtz": False}
    available = [paths["lock"], paths["other"], paths["noflags"],
                 MODEL, MAP, SEQ]

    def build(named, files_local):
      state = {
        "session_info": {"experiment_type": "xray",
                         "rfree_mtz": paths["lock"],
                         "mtz_rfree_map": rmap},
        "directives": {},
        "files_local": files_local,
        "corrected_files": named,
      }
      context = CommandContext.from_state(state)
      logs = []
      context.log = logs.append
      builder = CommandBuilder()
      command = builder.build("phenix.autobuild", list(available), context)
      return command, logs, list(builder._user_notes)

    for files_local in (True, False):
      chosen, _, notes = build({"model": MODEL}, files_local)
      assert_in("data=%s" % paths["lock"], chosen.split(), chosen)
      assert_equal(notes, [])
      for name, log_text in (
          ("noflags", "reconciled data_mtz -> locked R-free MTZ "
                      "(noflags.mtz was flagless)"),
          ("other", "is kept for data_mtz so that the test set does "
                    "not change")):
        command, logs, notes = build(
          {"data_mtz": paths[name], "model": MODEL}, files_local)
        tag = "%s, files_local=%s" % (name, files_local)
        assert_equal(command, chosen, tag)
        assert_true(paths[name] not in command, tag)
        assert_equal(notes, [
          "phenix.autobuild: %s was not used as a data file. %s, which "
          "has the R-free flags of this session, is the data file"
          % (paths[name], paths["lock"])], tag)
        assert_true(any(log_text in line for line in logs),
                    "%s: %s" % (tag, logs))
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


# =============================================================================
# RUN ALL TESTS
# =============================================================================

def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
