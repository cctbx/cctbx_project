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

A named file that carries phases (the phased MTZ of AutoSol) stays the
source of the phases of phenix.autobuild (phases_of_replaced_data), and
a locked file that is found to be gone is not put into a command.

The file names are made up and no program is run.  The tests that need
paths that exist (a locked file that is there, or gone) make small
files in a temporary folder with a blank in its name, so the commands
they read have a quoted file name.

Run with: python tests/tst_rfree_lock_named_data.py
"""

import copy
import os
import shlex
import shutil
import sys
import tempfile

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
  assert_equal, assert_true, assert_in, run_tests_with_fail_fast)


# ---------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------

# The made-up files are under a folder that is on no disk (_build
# checks it), so that a command built with the files taken as the
# agent's own (files_local, the default) finds none of them on any
# machine: what a test sees does not depend on the files of the host.
ROOT = "/no_such_folder_tst_rfree_lock_named_data"
BETA = ROOT + "/data/beta-blip/beta_blip_P3221.mtz"     # original, no flags
LOCK = ROOT + "/run/sub_03_refine/refine_001_data.mtz"  # locked, has flags
MODEL = ROOT + "/run/sub_04_refine/refine_002_001.pdb"
MAP = ROOT + "/run/sub_04_refine/refine_002_001.mtz"
SEQ = ROOT + "/data/beta-blip/sequence.fa"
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
  assert_true(not os.path.exists(ROOT), ROOT)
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


def _words(command):
  """The words of a command, read as the builder writes them
  (program_registry._quote_if_needed): separated by blanks, and a word
  with a blank in it in the quotes of shlex.quote.  A backslash is a
  character of the word (a Windows path), which shlex.split would
  drop.  The temporary folders of this file have a blank in their
  name, so each command that names a file on disk is read this way.

  Parameters
  ----------
  command : str
      A command line, as the builder returns it (may be None).

  Returns
  -------
  list of str
  """
  reader = shlex.shlex(command or "", posix=True)
  reader.whitespace_split = True
  reader.escape = ""
  reader.commenters = ""
  return list(reader)


def _values(command):
  """The words of a command without their keywords (data=x gives x).

  Parameters
  ----------
  command : str
      A command line, as the builder returns it (may be None).

  Returns
  -------
  list of str
  """
  return [word.split("=")[-1] for word in _words(command)]


def _data_files(command):
  """The data files of a command: every word that is, or ends in,
  one of the two data file names."""
  found = []
  for word in _words(command):
    value = word.split("=")[-1]
    if value in (BETA, LOCK):
      found.append(value)
  return found


# ---------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------

def test_a_command_is_read_as_the_builder_writes_it():
  """_words is the inverse of the builder's quoting, also for a path
  with a blank, a backslash or a quote in it."""
  print("Test: a_command_is_read_as_the_builder_writes_it")
  from agent.program_registry import _quote_if_needed
  for path in ("/d/data.mtz", "/tmp/a b/data.mtz", "/tmp/a  b c/d e.mtz",
               "C:\\Users\\x\\data.mtz",
               "C:\\Users\\First Last\\AppData\\Local\\Temp\\d.mtz",
               "/home/pat o'brien/my data.mtz",
               '/tmp/a "b" c/d.mtz', "/tmp/#1 set/d.mtz"):
    for form in ("%s", "data=%s", "xray_data.file_name=%s"):
      word = form % path
      command = "phenix.refine %s %s nproc=4" % (
        form % _quote_if_needed(path), _quote_if_needed("/m/model.pdb"))
      assert_equal(_words(command),
                   ["phenix.refine", word, "/m/model.pdb", "nproc=4"],
                   command)
      assert_equal(_values(command)[1], path, command)
  # (a path with a quote and no blank is written as it is, so it
  # cannot be read back: not a path of these tests)
  assert_equal(_quote_if_needed("/home/o'brien/data.mtz"),
               "/home/o'brien/data.mtz")
  assert_equal(_words(""), [])
  assert_equal(_words(None), [])
  print("  PASSED")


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
    assert_in("data=%s" % LOCK, _words(command), command)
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
    assert_in(word, _words(named), named)
  assert_equal(len(notes), 1, notes)
  # A label of the named file, which has flags of its own, does not
  # go to the locked file: AutoBuild's own setting as the others
  flagged = dict(RMAP)
  flagged[os.path.basename(BETA)] = True
  for key in ("labels", "input_labels", "autobuild.input_labels"):
    command, _, _ = _build(
      "phenix.autobuild", {"data_mtz": BETA, "model": MODEL},
      strategy={key: "IMEAN SIGIMEAN"}, rmap=flagged)
    assert_equal(_data_files(command), [LOCK], command)
    assert_true("IMEAN" not in command, "%s: %s" % (key, command))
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
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")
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
      assert_in("data=%s" % paths["lock"], _words(chosen), chosen)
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

PHASED = ROOT + "/run/AutoSol_run_1_/ha_phased.mtz"  # data with phases
PHASE_NOTE = "phenix.autobuild: the phases are read from %s"


def _built(program, files, named, lock=LOCK, files_local=False,
           capabilities=("voyager_mr",), categories_by_name=False):
  """Build a command from these files, with the categories the agent
  gives them (categories_by_name: the ones it gives them where it
  cannot read them, for files on disk that are empty).  Returns
  (command, log lines, notes to the user, the builder)."""
  from agent.command_builder import CommandBuilder, CommandContext
  from agent.workflow_state import _categorize_files
  state = {
    "session_info": {
      "experiment_type": "xray", "rfree_mtz": lock,
      "client_capabilities": list(capabilities)},
    "directives": {},
    "workflow_state": {
      "state": "xray_refined", "experiment_type": "xray",
      "categorized_files": _categorize_files(
        list(files),
        files_local=files_local and not categories_by_name)},
    "files_local": files_local,
    "corrected_files": named,
  }
  context = CommandContext.from_state(state)
  logs = []
  context.log = logs.append
  builder = CommandBuilder()
  command = builder.build(program, list(files), context)
  return command, logs, list(builder._user_notes), builder


def _data_note(program, named, lock=LOCK):
  return ("%s: %s was not used as a data file. %s, which has the R-free "
          "flags of this session, is the data file" % (program, named, lock))


def test_a_named_phased_file_stays_the_phase_source():
  """The data file named for phenix.autobuild is the phased MTZ of
  AutoSol.  The locked file is the data file, and the named file is
  the source of the phases: also when the builder by itself would have
  taken the map coefficients of a refinement for them, which left the
  named file out of the command altogether."""
  print("Test: a_named_phased_file_stays_the_phase_source")
  program = "phenix.autobuild"
  for capabilities in (("voyager_mr",), ()):
    tag = "capabilities %r" % (capabilities,)
    # the only file with phases: it was the builder's choice already
    command, logs, notes, _ = _built(
      program, [PHASED, LOCK, SEQ], {"data_mtz": PHASED},
      capabilities=capabilities)
    assert_in("data=" + LOCK, _words(command), tag)
    assert_in("map_file=" + PHASED, _words(command), tag)
    assert_equal(notes, [_data_note(program, PHASED)], tag)
    # the map coefficients of a refinement are there too
    for files in ([PHASED, LOCK, MAP, SEQ], [MAP, SEQ, LOCK, PHASED],
                  [PHASED, LOCK, MAP, MODEL, SEQ]):
      # (what the builder makes of these files by itself)
      alone, _, _, _ = _built(program, files, None,
                              capabilities=capabilities)
      assert_in("map_file=" + MAP, _words(alone), tag)
      command, logs, notes, builder = _built(
        program, files, {"data_mtz": PHASED}, capabilities=capabilities)
      words = _words(command)
      assert_in("data=" + LOCK, words, tag)
      assert_in("map_file=" + PHASED, words, tag)
      assert_equal([w for w in words if w.startswith("map_file=")],
                   ["map_file=" + PHASED], tag)
      assert_true(PHASED not in [w.split("=")[-1] for w in words
                                 if not w.startswith("map_file=")], command)
      assert_equal(notes, [_data_note(program, PHASED),
                           PHASE_NOTE % PHASED], tag)
      assert_true(any("map_coeffs -> ha_phased.mtz, the named data file"
                      in line for line in logs), logs)
      assert_equal(builder._selection_details["map_coeffs"]["reason"],
                   "phases_of_replaced_data", tag)
      # nothing else in the command is other than without the name
      assert_equal(sorted(w for w in words if not w.startswith("map_file=")),
                   sorted(w for w in _words(alone)
                          if not w.startswith("map_file=")), tag)
    # a file asked for by name as the source of the phases stays, and
    # the user is told that the named data file is not used
    command, logs, notes, _ = _built(
      program, [PHASED, LOCK, MAP, SEQ],
      {"data_mtz": PHASED, "map_coeffs": MAP}, capabilities=capabilities)
    words = _words(command)
    assert_in("data=" + LOCK, words, tag)
    assert_in("map_file=" + MAP, words, tag)
    assert_true(PHASED not in command, command)
    assert_equal(notes, [
      _data_note(program, PHASED),
      "phenix.autobuild: the phases are read from %s, which was asked "
      "for, and not from %s" % (MAP, PHASED)], tag)
    # ... and one that is the named data file itself is nothing to tell
    command, logs, notes, _ = _built(
      program, [PHASED, LOCK, MAP, SEQ],
      {"data_mtz": PHASED, "map_coeffs": PHASED}, capabilities=capabilities)
    assert_in("map_file=" + PHASED, _words(command), tag)
    assert_equal(notes, [_data_note(program, PHASED)], tag)
    # a named file without phases: the phases are the builder's choice,
    # as before
    alone, _, _, _ = _built(program, [BETA, LOCK, MAP, SEQ], None,
                            capabilities=capabilities)
    command, logs, notes, _ = _built(
      program, [BETA, LOCK, MAP, SEQ], {"data_mtz": BETA},
      capabilities=capabilities)
    assert_equal(command, alone, tag)
    assert_equal(notes, [_data_note(program, BETA)], tag)
    # the locked file named: nothing is replaced, nothing is told
    alone, _, _, _ = _built(program, [PHASED, LOCK, MAP, SEQ], None,
                            capabilities=capabilities)
    command, logs, notes, _ = _built(
      program, [PHASED, LOCK, MAP, SEQ], {"data_mtz": LOCK},
      capabilities=capabilities)
    assert_equal(command, alone, tag)
    assert_equal(notes, [], tag)
  # phenix.refine has no slot for it: its command is the one it makes
  # with the locked file, and the one note is about the data file
  alone, _, _, _ = _built("phenix.refine", [PHASED, LOCK, MODEL], None)
  command, logs, notes, _ = _built(
    "phenix.refine", [PHASED, LOCK, MODEL],
    {"data_mtz": PHASED, "model": MODEL})
  assert_equal(command, alone)
  assert_equal(notes, [_data_note("phenix.refine", PHASED)])
  print("  PASSED")


def test_the_slot_for_the_phases_is_in_the_yaml():
  """phases_of_replaced_data: phenix.autobuild alone has it, it names
  the slot of map_file=, and the checker of the YAML holds it to one
  of the program's own slots and to a program that keeps the locked
  file."""
  print("Test: the_slot_for_the_phases_is_in_the_yaml")
  from knowledge.yaml_loader import load_programs
  from agent.yaml_tools import validate_yaml_structure
  programs = load_programs()
  marked = dict((name, entry["phases_of_replaced_data"])
                for name, entry in programs.items()
                if "phases_of_replaced_data" in (entry or {}))
  assert_equal(marked, {"phenix.autobuild": "map_coeffs"})
  slot = programs["phenix.autobuild"]["inputs"]["optional"]["map_coeffs"]
  assert_equal(slot["flag"], "map_file=")

  def issues_about(entries):
    return [issue for issue in
            validate_yaml_structure(entries, "programs.yaml")
            if "phases_of_replaced_data" in str(issue)]

  assert_equal(issues_about(programs), [])
  for value in ("no_such_slot", "map_file", "", None, True, ["map_coeffs"]):
    wrong = dict(programs)
    wrong["phenix.autobuild"] = dict(programs["phenix.autobuild"])
    wrong["phenix.autobuild"]["phases_of_replaced_data"] = value
    assert_equal(issues_about(wrong), [("error",
      "Program 'phenix.autobuild' phases_of_replaced_data must name one "
      "of its input slots")], repr(value))
  right = dict(programs)
  right["phenix.autobuild"] = dict(programs["phenix.autobuild"])
  right["phenix.autobuild"]["phases_of_replaced_data"] = "model"
  assert_equal(issues_about(right), [])
  # a slot the locked file goes into is not one for the phases (the
  # lock would be undone); the checker and the reader know the same
  from agent.command_builder import CommandBuilder
  assert_equal(CommandBuilder._LOCKED_DATA_SLOTS,
               ("data_mtz", "hkl_file", "data"))
  for slot_name in CommandBuilder._LOCKED_DATA_SLOTS:
    wrong = dict(programs)
    entry = dict(programs["phenix.autobuild"])
    entry["inputs"] = dict(entry["inputs"])
    entry["inputs"]["optional"] = dict(
      entry["inputs"]["optional"], **{slot_name: {"flag": "x="}})
    entry["phases_of_replaced_data"] = slot_name
    wrong["phenix.autobuild"] = entry
    assert_equal(issues_about(wrong), [("error",
      "Program 'phenix.autobuild' phases_of_replaced_data must not name "
      "a data slot (the locked R-free flag file goes there)")], slot_name)
  for keep in (False, None):
    wrong = dict(programs)
    wrong["phenix.autobuild"] = dict(programs["phenix.autobuild"])
    if keep is None:
      del wrong["phenix.autobuild"]["keep_locked_rfree_data"]
    else:
      wrong["phenix.autobuild"]["keep_locked_rfree_data"] = keep
    assert_equal(issues_about(wrong), [("error",
      "Program 'phenix.autobuild' phases_of_replaced_data needs "
      "keep_locked_rfree_data: true")], repr(keep))
  # a slot that takes several files
  for field in ("multiple", "multiple_with_capability"):
    wrong = copy.deepcopy(programs)
    wrong["phenix.autobuild"]["inputs"]["optional"]["map_coeffs"][
      field] = True if field == "multiple" else "voyager_mr"
    assert_equal(issues_about(wrong), [("error",
      "Program 'phenix.autobuild' phases_of_replaced_data must name a "
      "slot that takes one file")], field)
  # the same for a slot that is one of the required inputs: allowed if
  # it takes one file, not if it takes several
  def as_required(entries):
    entry = entries["phenix.autobuild"]
    inputs = entry["inputs"]
    inputs.setdefault("required", {})["map_coeffs"] = inputs[
      "optional"].pop("map_coeffs")
    return entries
  assert_equal(issues_about(as_required(copy.deepcopy(programs))), [])
  for field in ("multiple", "multiple_with_capability"):
    wrong = as_required(copy.deepcopy(programs))
    wrong["phenix.autobuild"]["inputs"]["required"]["map_coeffs"][
      field] = True if field == "multiple" else "voyager_mr"
    assert_equal(issues_about(wrong), [("error",
      "Program 'phenix.autobuild' phases_of_replaced_data must name a "
      "slot that takes one file")], field)
  # (a value there that is not true or false has its own error, once)
  wrong = dict(programs)
  wrong["phenix.autobuild"] = dict(
    programs["phenix.autobuild"], keep_locked_rfree_data="true")
  assert_equal(issues_about(wrong), [])
  # the reader: a slot named for a program without the setting, a
  # value that is no name, or a slot of the locked file, does nothing
  for value in (None, {}, {"phases_of_replaced_data": None},
                {"phases_of_replaced_data": ""},
                {"phases_of_replaced_data": ["map_coeffs"]},
                {"phases_of_replaced_data": True},
                {"phases_of_replaced_data": "data_mtz"},
                {"phases_of_replaced_data": "hkl_file"},
                {"phases_of_replaced_data": "data"}):
    files, notes, _ = _phases_kept(value, {"data_mtz": LOCK,
                                           "map_coeffs": MAP})
    assert_equal(files, {"data_mtz": LOCK, "map_coeffs": MAP}, value)
    assert_equal(notes, [], value)
  # the slot is the one the entry names, whatever its name
  for slot_name in ("map_coeffs", "phases", "any_slot"):
    files, notes, details = _phases_kept(
      {"phases_of_replaced_data": slot_name},
      {"data_mtz": LOCK, "map_coeffs": MAP})
    expected = {"data_mtz": LOCK, "map_coeffs": MAP}
    expected[slot_name] = PHASED
    assert_equal(files, expected, slot_name)
    assert_equal(notes, ["phenix.x: the phases are read from %s" % PHASED])
    assert_equal(details[slot_name]["reason"], "phases_of_replaced_data")
  print("  PASSED")


def _phases_kept(entry, files, reason=None, replaced=(PHASED,)):
  """CommandBuilder._keep_phases_of_replaced_data by itself, for a
  program with this entry in programs.yaml and these files selected
  (reason: how the file in map_coeffs was selected).  Returns (the
  files, the notes to the user, the selection details)."""
  from agent.command_builder import CommandBuilder

  class Registry(object):
    def get_program(self, program):
      return entry

  class Context(object):
    categorized_files = {"phased_data_mtz": [PHASED]}
    log = None

    def _log(self, message):
      pass

  stub = CommandBuilder()
  stub._registry = Registry()
  stub._selection_details = {}
  if reason:
    stub._selection_details["map_coeffs"] = {"reason": reason}
  stub._user_notes = []
  files = dict(files)
  stub._keep_phases_of_replaced_data(
    "phenix.x", files, Context(), list(replaced))
  return files, list(stub._user_notes), stub._selection_details


def test_a_file_asked_for_by_any_way_stays_the_phase_source():
  """The file in the slot for the phases stays if it was asked for:
  by the reply, by the user's file preferences or by an error
  recovery.  One the builder chose by itself gives way."""
  print("Test: a_file_asked_for_by_any_way_stays_the_phase_source")
  from agent.command_builder import CommandBuilder
  entry = {"phases_of_replaced_data": "map_coeffs"}
  selected = {"data_mtz": LOCK, "map_coeffs": MAP}
  asked = ("llm_selected", "llm_selected_append", "file_preference",
           "recovery_preferred")
  assert_equal(sorted(CommandBuilder._REASONS_ASKED_FOR), sorted(asked))
  for reason in asked:
    files, notes, _ = _phases_kept(entry, selected, reason)
    assert_equal(files, selected, reason)
    assert_equal(notes, [
      "phenix.x: the phases are read from %s, which was asked for, and "
      "not from %s" % (MAP, PHASED)], reason)
  for reason in ("auto_selected", "best_files", "best_files_required",
                 "best_files_fallback", "category_multiple",
                 "also_listed_patterns", "collect_all_categories",
                 "rfree_locked", "rfree_lock_reconcile", None):
    files, notes, _ = _phases_kept(entry, selected, reason)
    assert_equal(files, {"data_mtz": LOCK, "map_coeffs": PHASED}, reason)
    assert_equal(notes, ["phenix.x: the phases are read from %s" % PHASED],
                 reason)
  # a replaced file without phases, and none replaced: nothing
  for replaced in ((BETA,), ()):
    files, notes, _ = _phases_kept(entry, selected, None, replaced)
    assert_equal(files, selected, replaced)
    assert_equal(notes, [], replaced)
  # of two replaced files, the first with phases
  files, notes, _ = _phases_kept(entry, selected, None, (BETA, PHASED))
  assert_equal(files["map_coeffs"], PHASED)
  # a file is known by its path as given: another file of the same
  # name in the slot gives way (or stays, if asked for), and a path
  # that only abspath makes equal to the phased file's is not it
  other = "/old/" + os.path.basename(PHASED)
  files, notes, _ = _phases_kept(
    entry, {"data_mtz": LOCK, "map_coeffs": other}, "auto_selected")
  assert_equal(files, {"data_mtz": LOCK, "map_coeffs": PHASED})
  files, notes, _ = _phases_kept(
    entry, {"data_mtz": LOCK, "map_coeffs": other}, "llm_selected")
  assert_equal(files, {"data_mtz": LOCK, "map_coeffs": other})
  assert_equal(notes, [
    "phenix.x: the phases are read from %s, which was asked for, and "
    "not from %s" % (other, PHASED)])
  through_a_link = os.path.join(
    os.path.dirname(PHASED), "link", "..", os.path.basename(PHASED))
  assert_equal(os.path.abspath(through_a_link), os.path.abspath(PHASED))
  files, notes, _ = _phases_kept(entry, selected, None, (through_a_link,))
  assert_equal(files, selected)
  assert_equal(notes, [])
  # the file in the slot already: nothing to do or to say
  files, notes, _ = _phases_kept(
    entry, {"data_mtz": LOCK, "map_coeffs": PHASED}, "auto_selected")
  assert_equal(files, {"data_mtz": LOCK, "map_coeffs": PHASED})
  assert_equal(notes, [])
  # several files in the slot (the checker of the YAML allows no such
  # slot): they stay, however they were selected, and the user is told
  several = {"data_mtz": LOCK, "map_coeffs": [MAP, BETA]}
  for reason in ("auto_selected", "llm_selected", None):
    for held in ([MAP, BETA], (MAP,), [PHASED, MAP]):
      files, notes, _ = _phases_kept(
        entry, dict(several, map_coeffs=held), reason)
      assert_equal(files, dict(several, map_coeffs=held), reason)
      assert_equal(notes, [
        "phenix.x: the phases are not read from %s (map_coeffs holds "
        "several files)" % PHASED], reason)
  # ... and an empty list is an empty slot
  for empty in ([], ()):
    files, notes, _ = _phases_kept(
      entry, dict(several, map_coeffs=empty), "auto_selected")
    assert_equal(files, {"data_mtz": LOCK, "map_coeffs": PHASED})
    assert_equal(notes, ["phenix.x: the phases are read from %s" % PHASED])
  print("  PASSED")


def test_the_phases_stay_where_the_files_can_be_read():
  """The same with the agent's own files (files that are on disk): the
  named phased file is the source of the phases, the locked file the
  data file, with the map coefficients of a refinement there too.
  (The files are empty, so their categories are the ones their names
  give.)"""
  print("Test: the_phases_stay_where_the_files_can_be_read")
  program = "phenix.autobuild"
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")
  try:
    paths = {}
    for key, name in (("phased", "AutoSol_run_1_/ha_phased.mtz"),
                      ("lock", "sub_03_refine/refine_001_data.mtz"),
                      ("map", "sub_04_refine/refine_002_001.mtz"),
                      ("seq", "sequence.fa")):
      paths[key] = os.path.join(folder, *name.split("/"))
      if not os.path.isdir(os.path.dirname(paths[key])):
        os.makedirs(os.path.dirname(paths[key]))
      with open(paths[key], "w", encoding="utf-8") as handle:
        handle.write("")
    files = [paths[key] for key in ("phased", "lock", "map", "seq")]
    alone, _, _, _ = _built(program, files, None, lock=paths["lock"],
                            files_local=True, categories_by_name=True)
    assert_in("data=" + paths["lock"], _words(alone))
    assert_in("map_file=" + paths["map"], _words(alone))
    command, logs, notes, _ = _built(
      program, files, {"data_mtz": paths["phased"]}, lock=paths["lock"],
      files_local=True, categories_by_name=True)
    words = _words(command)
    assert_in("data=" + paths["lock"], words)
    assert_equal([w for w in words if w.startswith("map_file=")],
                 ["map_file=" + paths["phased"]])
    assert_equal(notes, [
      _data_note(program, paths["phased"], paths["lock"]),
      PHASE_NOTE % paths["phased"]])
    assert_equal(sorted(w for w in words if not w.startswith("map_file=")),
                 sorted(w for w in _words(alone)
                        if not w.startswith("map_file=")))
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


def test_a_locked_file_that_is_gone_is_not_put_in():
  """The files are the agent's own, another file of the command is on
  disk and the locked file is not: no command is built (the path of a
  file that is not there would fail the program, and with the named
  file the test set of the session would not be kept), and the reason
  names the locked file.  Where nothing can be looked at (the server;
  file names that are on no disk) the locked file is taken to be
  there, as before."""
  print("Test: a_locked_file_that_is_gone_is_not_put_in")
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")
  try:
    data = os.path.join(folder, "data.mtz")
    seq = os.path.join(folder, "seq.fa")
    model = os.path.join(folder, "refine_002_001.pdb")
    lock = os.path.join(folder, "refine_001_data.mtz")
    for path in (data, seq, model):
      with open(path, "w", encoding="utf-8") as handle:
        handle.write("")
    files = [data, seq, model]
    for program in KEEP:
      named = {"data_mtz": data, "model": model}
      assert_true(not os.path.exists(lock))
      command, logs, notes, builder = _built(
        program, files, named, lock=lock, files_local=True)
      assert_true(command is None, "%s: %r" % (program, command))
      assert_equal(builder._last_missing_slots, [
        "the locked R-free flag file %s (not found: put it back to keep "
        "the test set of this session)" % lock], program)
      assert_true(any("the locked R-free flag file %s is not found"
                      % lock in line for line in logs), logs)
      # on the server the same names cannot be looked at: as before
      command, logs, notes, builder = _built(
        program, files, named, lock=lock, files_local=False)
      assert_in(lock, _values(command), program)
      assert_true(data not in command, command)
      # the locked file is there: it is the data file
      with open(lock, "w", encoding="utf-8") as handle:
        handle.write("")
      try:
        command, logs, notes, builder = _built(
          program, files + [lock], named, lock=lock, files_local=True)
        assert_in(lock, _values(command),
                  program)
        assert_true(data not in command, command)
        assert_equal(notes, [_data_note(program, data, lock)], program)
      finally:
        os.remove(lock)
      # several data files named, one of them on disk, in either
      # order: no command either
      gone = os.path.join(folder, "no_such_data.mtz")
      for several in ([gone, data], [data, gone]):
        command, logs, notes, builder = _built(
          program, files + [gone], {"data_mtz": several, "model": model},
          lock=lock, files_local=True)
        assert_true(command is None, "%s: %r" % (program, command))
        assert_true(any("the locked R-free flag file %s is not found"
                        % lock in line for line in logs), logs)
      # the named data file is not on disk either, but the model is:
      # the files of this session are on this disk, and the locked
      # one is gone
      command, logs, notes, builder = _built(
        program, [gone, seq, model], {"data_mtz": gone, "model": model},
        lock=lock, files_local=True)
      assert_true(command is None, "%s: %r" % (program, command))
      # no file of the command is on disk: nothing is known, as before
      gone_model = os.path.join(folder, "no_such_model.pdb")
      gone_seq = os.path.join(folder, "no_such_seq.fa")
      command, logs, notes, builder = _built(
        program, [gone, gone_seq, gone_model],
        {"data_mtz": gone, "model": gone_model}, lock=lock,
        files_local=True)
      assert_in(lock, _values(command), program)
      # the folder of the locked file is not on this disk (a server
      # that sees the input files and not the session's folder):
      # nothing is known of the locked file, as before
      elsewhere = os.path.join(
        folder, "not on this disk", "refine_001_data.mtz")
      for chosen in ({"data_mtz": data, "model": model}, {"model": model}):
        command, logs, notes, builder = _built(
          program, files, chosen, lock=elsewhere, files_local=True)
        assert_in(elsewhere, _values(command), program)
        assert_true(data not in command, command)
    # A session folder that was moved: a named data file that is on
    # disk and has the file name of the locked file is the locked file
    # in its new place.  It stays the data file, and the user is told.
    # Not named, nothing says where the locked file went: no command,
    # and the reason names the recorded path.
    moved_to = os.path.join(folder, "new place")
    os.mkdir(moved_to)
    moved = os.path.join(moved_to, os.path.basename(lock))
    with open(moved, "w", encoding="utf-8") as handle:
      handle.write("")
    for program in KEEP:
      command, logs, notes, builder = _built(
        program, [moved, seq, model], {"data_mtz": moved, "model": model},
        lock=lock, files_local=True)
      assert_true(command is not None, "%s: %s" % (program, logs))
      assert_in(moved, _values(command), program)
      assert_true(lock not in _values(command), command)
      assert_equal(notes, [
        "%s: %s is used as the data file with the R-free flags of this "
        "session: the file recorded for them, %s, is not found, and "
        "this file has its name" % (program, moved, lock)], program)
      command, logs, notes, builder = _built(
        program, [moved, seq, model], {"model": model}, lock=lock,
        files_local=True)
      assert_true(command is None, "%s: %r" % (program, command))
      assert_equal(builder._last_missing_slots, [
        "the locked R-free flag file %s (not found: put it back to keep "
        "the test set of this session)" % lock], program)
    # A folder that is a link: "link/../x" is not the file that
    # abspath makes of it.  The files are looked up as they are named.
    if os.name != "nt":
      real = os.path.join(folder, "store", "run")
      os.makedirs(os.path.join(real, "subdir"))
      work = os.path.join(folder, "work")
      os.makedirs(work)
      os.symlink(os.path.join(real, "subdir"), os.path.join(work, "link"))
      for name in ("seq.fa", "m.pdb", "data.mtz"):
        with open(os.path.join(work, name), "w", encoding="utf-8") as handle:
          handle.write("")
      seq_w, model_w, data_w = [
        os.path.join(work, n) for n in ("seq.fa", "m.pdb", "data.mtz")]
      # the locked file is there, though not where abspath puts it
      with open(os.path.join(real, "refine_001_data.mtz"), "w",
                encoding="utf-8") as handle:
        handle.write("")
      linked_lock = os.path.join(work, "link", "..", "refine_001_data.mtz")
      assert_true(os.path.exists(linked_lock))
      assert_true(not os.path.exists(os.path.abspath(linked_lock)))
      # a named file that is there, though not where abspath puts it
      with open(os.path.join(real, "named.mtz"), "w",
                encoding="utf-8") as handle:
        handle.write("")
      linked_data = os.path.join(work, "link", "..", "named.mtz")
      assert_true(os.path.exists(linked_data))
      assert_true(not os.path.exists(os.path.abspath(linked_data)))
      gone_lock = os.path.join(work, "no_such_lock.mtz")
      for program in KEEP:
        command, logs, notes, builder = _built(
          program, [data_w, seq_w, model_w, linked_lock],
          {"data_mtz": data_w, "model": model_w}, lock=linked_lock,
          files_local=True)
        assert_true(command is not None, "%s: %s" % (program, logs))
        assert_in(linked_lock, _values(command),
                  program)
        command, logs, notes, builder = _built(
          program, [linked_data, seq_w, model_w],
          {"data_mtz": linked_data, "model": model_w}, lock=gone_lock,
          files_local=True)
        assert_true(command is None, "%s: %r" % (program, command))
        # ... also where it is the one file of the command on disk
        command, logs, notes, builder = _built(
          program, [linked_data, gone_seq, gone_model],
          {"data_mtz": linked_data, "model": gone_model}, lock=gone_lock,
          files_local=True)
        assert_true(command is None, "%s: %r" % (program, command))
      # A named file that is there and has the file name of a locked
      # file that is gone (here the path that abspath makes of it):
      # it is taken for the locked file in another place, and stays
      # the data file, also where it is the one file on disk.
      same_name_lock = os.path.abspath(linked_data)
      assert_true(not os.path.exists(same_name_lock))
      for program in KEEP:
        for others in ((seq_w, model_w), (gone_seq, gone_model)):
          command, logs, notes, builder = _built(
            program, [linked_data, others[0], others[1]],
            {"data_mtz": linked_data, "model": others[1]},
            lock=same_name_lock, files_local=True)
          assert_true(command is not None, "%s: %s" % (program, logs))
          assert_in(linked_data, _values(command), program)
          assert_true(same_name_lock not in _values(command), command)
          assert_equal(len(notes), 1, notes)
      # ... and a program that keeps the data file it was given is
      # not held up by it
      command, logs, notes, builder = _built(
        "phenix.xtriage", [linked_data, seq_w],
        {"data_mtz": linked_data}, lock=same_name_lock, files_local=True)
      assert_true(command and linked_data in command, command)
    else:
      print("  (the cases with a linked folder are not run on Windows)")
    # a program that keeps the named file is not held up
    command, logs, notes, builder = _built(
      "phenix.xtriage", files, {"data_mtz": data}, lock=lock,
      files_local=True)
    assert_true(command and data in command, command)
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


# (200 residues: a file with a few atoms is taken for a ligand where
# the files can be read)
ATOM = "".join(
  "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n"
  % (n, n, 1.0 + 3.8 * n, 2.0, 3.0) for n in range(1, 201)) + "END\n"


def _session_on_disk(folder):
  """A data file, a sequence and a placed model in the folder, and
  the name of a locked file that is not there."""
  data = os.path.join(folder, "data.mtz")
  seq = os.path.join(folder, "seq.fa")
  model = os.path.join(folder, "PHASER.1.pdb")
  lock = os.path.join(folder, "refine_001_data.mtz")
  with open(data, "wb") as handle:
    handle.write(b"MTZ ")
  with open(seq, "w", encoding="utf-8") as handle:
    handle.write(">test\nMAETFLA\n")
  with open(model, "w", encoding="utf-8") as handle:
    handle.write(ATOM)
  return data, seq, model, lock


def test_a_locked_file_that_is_gone_is_not_chosen_either():
  """The builder chooses the locked file by itself for a data slot
  (no file is named: the rules-only path, and the fallback after
  three failed builds).  Where the files are the agent's own, another
  file of the command is on disk and the locked file is not, no
  command is built and the reason names the locked file: for every
  program that would get it."""
  print("Test: a_locked_file_that_is_gone_is_not_chosen_either")
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")
  try:
    data, seq, model, lock = _session_on_disk(folder)
    files = [data, seq, model]
    reason = ["the locked R-free flag file %s (not found: put it back to "
              "keep the test set of this session)" % lock]
    # (phenix.xtriage: a program that is not in KEEP gets the locked
    # file too where no data file is named)
    for program in KEEP + ("phenix.xtriage",):
      # on the server the names cannot be looked at: as before
      command, logs, notes, builder = _built(
        program, files, None, lock=lock, files_local=False)
      assert_in(lock, _values(command), program)
      command, logs, notes, builder = _built(
        program, files, None, lock=lock, files_local=True)
      assert_true(command is None, "%s: %r" % (program, command))
      assert_equal(builder._last_missing_slots, reason, program)
      assert_true(any("the locked R-free flag file %s is not found"
                      % lock in line for line in logs), logs)
      # the locked file is there: it is the data file, as before
      with open(lock, "wb") as handle:
        handle.write(b"MTZ ")
      try:
        command, logs, notes, builder = _built(
          program, files + [lock], None, lock=lock, files_local=True)
        assert_in(lock, _values(command),
                  program)
      finally:
        os.remove(lock)
    # a program that reads no data file is not held up
    command, logs, notes, builder = _built(
      "phenix.molprobity", files, None, lock=lock, files_local=True)
    assert_true(command and lock not in command, command)
    # no file of the command is on disk: nothing is known, as before
    names = [os.path.join(folder, "none", n)
             for n in ("data.mtz", "seq.fa", "PHASER.1.pdb")]
    for program in KEEP:
      command, logs, notes, builder = _built(
        program, names, None, lock=lock, files_local=True,
        categories_by_name=True)
      assert_in(lock, _values(command), program)
  finally:
    shutil.rmtree(folder)
  print("  PASSED")


def test_which_commands_a_gone_locked_file_holds_up():
  """CommandBuilder._locked_file_is_gone by itself: the files of the
  command, slot by slot (a slot may hold several files)."""
  print("Test: which_commands_a_gone_locked_file_holds_up")
  from agent.command_builder import CommandBuilder, CommandContext
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")
  try:
    data, seq, model, lock = _session_on_disk(folder)
    assert_true(not os.path.exists(lock))
    nowhere = os.path.join(folder, "no_such_folder")
    gone_model, gone_cif = [
      os.path.join(nowhere, n) for n in ("m.pdb", "a.cif")]
    cif = os.path.join(folder, "lig.cif")
    with open(cif, "w", encoding="utf-8") as handle:
      handle.write("data_lig\n")

    def gone(program, files, local=True, the_lock=lock):
      context = CommandContext.from_state({
        "session_info": {"experiment_type": "xray", "rfree_mtz": the_lock},
        "directives": {}, "files_local": local,
        "workflow_state": {"state": "xray_refined",
                           "experiment_type": "xray",
                           "categorized_files": {}}})
      return CommandBuilder()._locked_file_is_gone(program, files, context)

    refine, xtriage = "phenix.refine", "phenix.xtriage"
    # the locked file in the command, and another file of it on disk
    assert_equal(gone(refine, {"model": model, "data_mtz": lock}), True)
    assert_equal(gone(xtriage, {"data_mtz": lock, "seq_file": seq}), True)
    # ... as the second file of a slot, and with the file on disk the
    # second of its slot
    assert_equal(gone(refine, {"model": gone_model,
                               "data_mtz": [data, lock]}), True)
    assert_equal(gone(refine, {"model": gone_model, "data_mtz": lock,
                               "restraints": [gone_cif, cif]}), True)
    assert_equal(gone(refine, {"model": gone_model, "data_mtz": lock,
                               "restraints": [gone_cif]}), False)
    # another data file, which the locked one would replace
    assert_equal(gone(refine, {"model": model, "data_mtz": data}), True)
    assert_equal(gone(refine, {"model": gone_model,
                               "hkl_file": [gone_cif, data]}), True)
    # ... not for a program that keeps the data file it was given
    assert_equal(gone(xtriage, {"data_mtz": data, "seq_file": seq}), False)
    # a command with no data file at all is not held up
    assert_equal(gone(refine, {"model": model}), False)
    assert_equal(gone(refine, {"model": model, "restraints": [cif]}), False)
    assert_equal(gone(refine, {"model": model, "data_mtz": None}), False)
    assert_equal(gone(refine, {}), False)
    assert_equal(gone(refine, None), False)
    # nothing is looked at on the server, without a lock, or with a
    # locked file that is there
    assert_equal(gone(refine, {"model": model, "data_mtz": lock},
                      local=False), False)
    assert_equal(gone(refine, {"model": model, "data_mtz": data},
                      the_lock=None), False)
    assert_equal(gone(refine, {"model": model, "data_mtz": data},
                      the_lock=data), False)
    # the files of a slot may come as a tuple
    assert_equal(gone(xtriage, {"data_mtz": (lock,), "seq_file": seq}), True)
    assert_equal(gone(xtriage, {"data_mtz": (data,), "seq_file": (seq,)}),
                 False)
    # the locked file is known by its name however it is spelled
    spelled = os.path.join(folder, ".", os.path.basename(lock))
    assert_true(spelled != lock)
    assert_equal(gone(xtriage, {"data_mtz": spelled, "seq_file": seq}), True)
    # Which file a path leads to tells the locked file, not the text
    # of the path: where a folder is a link, "link/../flags.mtz" is
    # another file than the one abspath names
    if os.name != "nt":
      store = os.path.join(folder, "store", "run")
      os.makedirs(os.path.join(store, "subdir"))
      os.symlink(os.path.join(store, "subdir"), os.path.join(folder, "link"))
      stored = os.path.join(store, "flags.mtz")
      with open(stored, "wb") as handle:
        handle.write(b"MTZ ")
      there = os.path.join(folder, "link", "..", "flags.mtz")
      not_there = os.path.abspath(there)
      assert_true(os.path.exists(there) and not os.path.exists(not_there))
      assert_equal(gone(xtriage, {"data_mtz": there, "seq_file": seq},
                        the_lock=not_there), False)
      assert_equal(gone(refine, {"model": gone_model, "data_mtz": there},
                        the_lock=not_there), True)
      assert_equal(gone(refine, {"model": gone_model,
                                 "data_mtz": [not_there, there]},
                        the_lock=not_there), True)
      # (the same name with nothing on disk under it is the locked file)
      assert_equal(gone(xtriage, {"data_mtz": not_there, "seq_file": seq},
                        the_lock=not_there), True)
      # ... also with neither file on disk: the path
      # through the link is the stored file, not the one abspath names
      os.remove(stored)
      assert_true(not os.path.exists(there))
      assert_equal(os.path.realpath(there), os.path.realpath(stored))
      # the stored file is the lock: the path through the link is it
      assert_equal(gone(xtriage, {"data_mtz": there, "seq_file": seq},
                        the_lock=stored), True)
      assert_equal(gone(refine, {"model": model, "data_mtz": there},
                        the_lock=stored), True)
      # the file abspath names is the lock: the path through the link
      # is another file, which xtriage keeps and refine would not
      assert_equal(gone(xtriage, {"data_mtz": there, "seq_file": seq},
                        the_lock=not_there), False)
      assert_equal(gone(refine, {"model": model, "data_mtz": there},
                        the_lock=not_there), True)
      assert_equal(gone(refine, {"model": gone_model, "data_mtz": there},
                        the_lock=not_there), False)
      # a link that leads nowhere, set as the lock, is the lock under
      # both of its names
      os.symlink(stored, os.path.join(folder, "flags_link.mtz"))
      link = os.path.join(folder, "flags_link.mtz")
      assert_true(not os.path.exists(link))
      for name in (link, stored):
        assert_equal(gone(xtriage, {"data_mtz": name, "seq_file": seq},
                          the_lock=link), True)
      # a lock whose own path cannot be followed (a link through a
      # folder that is gone): realpath makes the name of a file that
      # is on disk of it, and a file that is on disk is not the file
      # that is gone
      odd = os.path.join(folder, "locked_link.mtz")
      os.symlink(os.path.join("deleted_dir", "..", os.path.basename(data)),
                 odd)
      assert_true(os.path.exists(data) and not os.path.exists(odd))
      assert_equal(os.path.realpath(odd), os.path.realpath(data))
      assert_equal(gone(refine, {"model": gone_model, "data_mtz": data},
                        the_lock=odd), True)
      assert_equal(gone(refine, {"model": model, "data_mtz": [data, odd]},
                        the_lock=odd), True)
      assert_equal(gone(xtriage, {"data_mtz": data, "seq_file": seq},
                        the_lock=odd), False)
      assert_equal(gone(xtriage, {"data_mtz": odd, "seq_file": seq},
                        the_lock=odd), True)
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


def test_the_fallback_does_not_put_a_gone_locked_file_back():
  """Build, validate and the fallback of the graph, with
  phenix.autobuild the only program that can run: the build with a
  named data file gives no command and names the locked file; after
  the third failure the fallback, which lets the builder choose the
  files, gives no phenix.autobuild command with the file that is gone
  but stops, and the reason names the file."""
  print("Test: the_fallback_does_not_put_a_gone_locked_file_back")
  from agent import graph_nodes
  from agent.workflow_state import _categorize_files
  AUTO = "phenix.autobuild"
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")

  def run(files, named, lock, local):
    workflow = dict(
      state="xray_refined", experiment_type="xray",
      valid_programs=[AUTO, "STOP"],
      categorized_files=_categorize_files(files, files_local=local))
    state = dict(
      session_info=dict(experiment_type="xray", rfree_mtz=lock,
                        client_capabilities=["voyager_mr"]),
      available_files=files, workflow_state=workflow, history=[],
      directives={}, cycle_number=4, files_local=local, attempt_number=2,
      intent=dict(program=AUTO, files={"data_mtz": named}, strategy={}),
      previous_attempts=[], bad_inject_params={})
    built = graph_nodes.build(state)
    checked = graph_nodes.validate(built)
    if checked.get("stop") or not checked.get("validation_error"):
      return built, checked, graph_nodes.output_node(checked)
    assert_true(checked["attempt_number"] >= 3, checked["attempt_number"])
    return built, checked, graph_nodes.output_node(
      graph_nodes.fallback(checked))

  try:
    data, seq, model, lock = _session_on_disk(folder)
    files = [data, seq, model]
    built, checked, final = run(files, data, lock, True)
    assert_true(not built.get("command"), built.get("command"))
    assert_in(lock, built.get("validation_error") or "")
    command = final.get("command") or ""
    assert_true(lock not in command, command)
    assert_true(not command.startswith(AUTO + " "), command)
    assert_equal(final.get("stop"), True)
    assert_in("the locked R-free flag file %s (not found" % lock,
              final.get("abort_message") or "")
    # the controls: with the locked file there, and on the server
    with open(lock, "wb") as handle:
      handle.write(b"MTZ ")
    try:
      built, checked, final = run(files + [lock], data, lock, True)
      assert_in("data=" + lock, _words(final.get("command")))
    finally:
      os.remove(lock)
    built, checked, final = run(files, data, lock, False)
    assert_in("data=" + lock, _words(final.get("command")))
  finally:
    shutil.rmtree(folder)
  print("  PASSED")


def test_a_gone_locked_file_that_is_the_only_file_of_the_command():
  """The locked file can be the only file of a command: it takes the
  place of the one data file of the session (phenix.xtriage with no
  sequence).  No other file of the command is then there to show
  that the names are of this disk; the session's own files show it.
  No command is built, and the reason names the locked file."""
  print("Test: a_gone_locked_file_that_is_the_only_file_of_the_command")
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")
  XTRIAGE = "phenix.xtriage"
  try:
    data = os.path.join(folder, "data.mtz")
    with open(data, "wb") as handle:
      handle.write(b"MTZ ")
    lock = os.path.join(folder, "deleted.mtz")
    reason = ["the locked R-free flag file %s (not found: put it back to "
              "keep the test set of this session)" % lock]

    words = _values

    # the session has its data file alone, or files that are of no
    # use to the command (a model): the locked file is the command's
    # only file
    model = os.path.join(folder, "PHASER.1.pdb")
    with open(model, "w", encoding="utf-8") as handle:
      handle.write(ATOM)
    gone = os.path.join(folder, "none", "other.pdb")
    # (... or the session's data file is gone too and a model alone
    # is on disk: any file of the session shows the disk)
    gone_data = os.path.join(folder, "none", "missing_data.mtz")
    for files in ([data], [data, model], [model, data], [gone, data],
                  [data, gone], [gone_data, model]):
      command, logs, notes, builder = _built(
        XTRIAGE, files, None, lock=lock, files_local=True)
      assert_true(command is None, "%r: %r" % (files, command))
      assert_equal(builder._last_missing_slots, reason)
      assert_true(any("the locked R-free flag file %s is not found"
                      % lock in line for line in logs), logs)
      # on the server the names cannot be looked at: as before
      command, logs, notes, builder = _built(
        XTRIAGE, files, None, lock=lock, files_local=False)
      assert_in(lock, words(command))
    # the controls.  The locked file is there: it is the data file
    with open(lock, "wb") as handle:
      handle.write(b"MTZ ")
    try:
      command, logs, notes, builder = _built(
        XTRIAGE, [data, lock], None, lock=lock, files_local=True)
      assert_in(lock, words(command))
    finally:
      os.remove(lock)
    # no lock: the data file of the session
    command, logs, notes, builder = _built(
      XTRIAGE, [data], None, lock=None, files_local=True)
    assert_in(data, words(command))
    # no file of the session is on disk: nothing is known, as before
    nowhere = os.path.join(folder, "none", "data.mtz")
    command, logs, notes, builder = _built(
      XTRIAGE, [nowhere], None, lock=lock, files_local=True,
      categories_by_name=True)
    assert_in(lock, words(command))
    # a program that reads no data file is not held up by the session's
    # files being there
    command, logs, notes, builder = _built(
      "phenix.molprobity", [data, model], None, lock=lock,
      files_local=True)
    assert_true(command and lock not in command, command)
    # the guard itself, where a named data file gives way to the
    # locked one (the lock is not among the chosen files) and only
    # a file of the session shows the disk
    from agent.command_builder import CommandBuilder, CommandContext
    context = CommandContext.from_state({
      "session_info": {"experiment_type": "xray", "rfree_mtz": lock},
      "directives": {}, "workflow_state": {}, "files_local": True})
    chosen = {"data_mtz": os.path.join(folder, "none", "other.mtz")}
    gone_too = os.path.join(folder, "none", "other.pdb")
    is_gone = CommandBuilder()._locked_file_is_gone
    for program, session, expected in (
        ("phenix.autobuild", [model], True),
        ("phenix.refine", [gone_too, model], True),
        ("phenix.autobuild", [gone_too], False),
        ("phenix.autobuild", [], False),
        ("phenix.autobuild", None, False),
        # a program that keeps the data it was given
        ("phenix.xtriage", [model], False)):
      assert_equal(is_gone(program, chosen, context, session), expected,
                   "%s %r" % (program, session))
  finally:
    shutil.rmtree(folder)
  print("  PASSED")


def test_the_fallback_gives_no_command_of_a_gone_locked_file_alone():
  """The same through the graph's fallback, which lets the builder
  choose the files after three failed builds: no phenix.xtriage
  command with the file that is gone; the run stops and the reason
  names the file."""
  print("Test: the_fallback_gives_no_command_of_a_gone_locked_file_alone")
  from agent import graph_nodes
  from agent.workflow_state import detect_workflow_state
  XTRIAGE = "phenix.xtriage"
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")

  def run(files, lock, local=True):
    session = dict(experiment_type="xray", rfree_mtz=lock)
    workflow = detect_workflow_state(
      [], files, analysis=None, directives={}, session_info=session,
      files_local=local)
    assert_in(XTRIAGE, workflow["valid_programs"])
    state = dict(
      available_files=files, session_info=session, workflow_state=workflow,
      history=[], directives={}, cycle_number=3, attempt_number=3,
      files_local=local, previous_attempts=[], bad_inject_params={},
      validation_error="earlier build failed")
    return graph_nodes.output_node(graph_nodes.fallback(state))

  try:
    data = os.path.join(folder, "data.mtz")
    with open(data, "wb") as handle:
      handle.write(b"MTZ ")
    lock = os.path.join(folder, "deleted.mtz")
    final = run([data], lock)
    command = final.get("command") or ""
    assert_true(lock not in command, command)
    assert_true(not command.startswith(XTRIAGE + " "), command)
    assert_equal(final.get("stop"), True)
    assert_in("the locked R-free flag file %s (not found" % lock,
              final.get("abort_message") or "")
    # the controls: the locked file is there; and on the server
    with open(lock, "wb") as handle:
      handle.write(b"MTZ ")
    try:
      final = run([data, lock], lock)
      assert_equal(_words(final.get("command")), [XTRIAGE, lock])
    finally:
      os.remove(lock)
    final = run([data], lock, local=False)
    assert_equal(_words(final.get("command")), [XTRIAGE, lock])
  finally:
    shutil.rmtree(folder)
  print("  PASSED")


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
