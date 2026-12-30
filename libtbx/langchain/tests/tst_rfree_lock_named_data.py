"""
Tests that the locked R-free flag file is used where another data file
is named: in its place for phenix.refine, and beside it, as the file
for refinement, for phenix.autobuild.

After the first refinement the session locks one data file, the one that
holds the R-free flags (session_info["rfree_mtz"]).  When the command
builder chooses the data file it takes the locked file, for every
program but phenix.autosol.  When the reply of the language model names
another data file, the locked file used to be put back for
phenix.refine only: phenix.autobuild was run on the original data file,
which has no R-free flags, and so built and refined with another test
set.

Which programs put the locked file back is set in
knowledge/programs.yaml (keep_locked_rfree_data), and so is the slot
in which a program takes it beside the named file
(locked_rfree_data_as: phenix.autobuild, refinement_file).  AutoBuild
merges that file with the data file: the phases come from the data
file and the R-free flags from the file for refinement, so a named
file that carries phases stays the source of the phases.

A locked file that is found to be gone is not put into a command.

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
KEEP = ("phenix.refine",)
# ... that take it beside the named file, as the file for refinement
BESIDE = ("phenix.autobuild",)
BOTH = KEEP + BESIDE

# the setting that goes with the locked file beside the data file
WITH_LOCK = "refinement_data=original"
FLAGS_NOTE = ("%s: %s stays the data file (its phases are used). The "
              "refinement is against the original observations in %s, "
              "with the R-free flags of this session")
# ... and where the setting is not given
FLAGS_ONLY_NOTE = ("%s: %s stays the data file. The R-free flags of this "
                   "session are read from %s, the file for refinement")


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
  one of the two data file names, but for the file for refinement."""
  found = []
  for word in _words(command):
    value = word.split("=")[-1]
    if value in (BETA, LOCK) and not word.startswith("refinement_file="):
      found.append(value)
  return found


def _flag_files(command):
  """The files a command gives as the file for refinement."""
  return [word.split("=", 1)[1] for word in _words(command)
          if word.startswith("refinement_file=")]


def _uses_lock(program, command, named, lock, tag=None):
  """The command uses the locked file as its program does: in place
  of the named data file, or beside it as the file for refinement."""
  values = _values(command)
  tag = tag or program
  assert_in(lock, values, tag)
  if program in BESIDE:
    assert_in(named, values, tag)
    assert_equal(_flag_files(command), [lock], tag)
  else:
    assert_true(named not in values, "%s: %s" % (tag, command))
    assert_equal(_flag_files(command), [], tag)


def _lock_note(program, named, lock):
  """What the user is told where the locked file is used."""
  if program in BESIDE:
    return FLAGS_NOTE % (program, named, lock)
  return ("%s: %s was not used as a data file. %s, which has the R-free "
          "flags of this session, is the data file" % (program, named, lock))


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


def test_autobuild_named_data_stays_and_the_flags_are_the_locked_ones():
  """The reported case: the reply names the original data file for
  phenix.autobuild after a refinement has made the R-free flags.  The
  named file stays the data file and the locked file is the file for
  refinement; nothing else of the command changes."""
  print("Test: autobuild_named_data_stays_and_the_flags_are_the_locked_ones")
  for named in ({"data_mtz": BETA},
                {"data_mtz": BETA, "model": MODEL},
                {"data_mtz": BETA, "model": MODEL, "seq_file": SEQ}):
    command, logs, notes = _build("phenix.autobuild", named)
    assert_true(command, "a command is built: %s" % named)
    assert_true(command.startswith("phenix.autobuild "), command)
    assert_equal(_data_files(command), [BETA], command)
    assert_in("data=%s" % BETA, _words(command), command)
    assert_equal(_flag_files(command), [LOCK], command)
    assert_in(MODEL, command, command)
    assert_equal(notes, [FLAGS_NOTE % ("phenix.autobuild", BETA, LOCK)],
                 notes)
    assert_true(any("refinement_file -> locked R-free MTZ" in line
                    for line in logs), logs)
    # the command of a session with no locked file, and one word more
    without, _, _ = _build("phenix.autobuild", named, lock=None)
    assert_equal(sorted(set(_words(command)) - set(_words(without))),
                 [WITH_LOCK, "refinement_file=%s" % LOCK], command)
    assert_equal(sorted(set(_words(without)) - set(_words(command))), [],
                 without)
  print("  PASSED")


def test_a_named_file_of_unknown_flags_gives_way_too():
  """Nothing is known about the R-free flags of the named file (no
  record of it, and on the server no file can be read): it gives way to
  the locked file all the same for phenix.refine, and
  phenix.autobuild gets the locked file for refinement."""
  print("Test: a_named_file_of_unknown_flags_gives_way_too")
  for files_local in (False, True, None):
    for rmap in ({}, None, {"refine_001_data.mtz": True}):
      command, logs, notes = _build(
        "phenix.autobuild", {"data_mtz": BETA, "model": MODEL}, rmap=rmap,
        files_local=files_local)
      tag = "phenix.autobuild, files_local=%s, %r" % (files_local, rmap)
      assert_equal(_data_files(command), [BETA], tag)
      assert_equal(_flag_files(command), [LOCK], tag)
      assert_equal(notes, [FLAGS_NOTE % ("phenix.autobuild", BETA, LOCK)],
                   tag)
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
  # phenix.autobuild: the builder's own choice is the locked file as
  # the data file, with no file for refinement
  for program in BESIDE:
    chosen, _, notes = _build(program, {"model": MODEL})
    assert_equal(_data_files(chosen), [LOCK], chosen)
    assert_equal(_flag_files(chosen), [], chosen)
    assert_equal(notes, [], notes)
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
  for program in BOTH:
    # no file is locked: the named file is the data file
    command, logs, notes = _build(
      program, {"data_mtz": BETA, "model": MODEL}, lock=None)
    assert_equal(_data_files(command), [BETA], command)
    assert_equal(_flag_files(command), [], command)
    assert_equal(notes, [], notes)
    # the locked file is the one named
    command, logs, notes = _build(
      program, {"data_mtz": LOCK, "model": MODEL})
    assert_equal(_data_files(command), [LOCK], command)
    assert_equal(_flag_files(command), [], command)
    assert_equal(notes, [], notes)
    assert_true(not any("reconciled" in line for line in logs), logs)
    assert_true(not any("refinement_file" in line for line in logs), logs)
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
    assert_equal(_flag_files(command), [], command)
    assert_equal(notes, [], notes)
  print("  PASSED")


def test_the_marked_programs_are_in_the_yaml():
  """The setting is read from programs.yaml: phenix.refine has it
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
  for program in BESIDE + ("phenix.xtriage", "phenix.autosol",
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
  program names: with it turned off phenix.refine keeps the named
  file, and with it turned on phenix.xtriage and phenix.model_vs_data
  give way to the locked file."""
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

  for program in ("phenix.refine",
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
  """Only the file for refinement is added, with its setting: the
  settings of the reply
  are in the command, and so is a label given for the named data
  file, which is still the data file."""
  print("Test: the_other_settings_of_the_command_stay")
  strategy = {"refinement_data": "original", "n_cycle_build_max": 3}
  named, _, notes = _build(
    "phenix.autobuild", {"data_mtz": BETA, "model": MODEL},
    strategy=dict(strategy))
  assert_equal(_data_files(named), [BETA], named)
  assert_equal(_flag_files(named), [LOCK], named)
  for word in ("refinement_data=original", "n_cycle_build_max=3"):
    assert_in(word, _words(named), named)
  assert_equal(len(notes), 1, notes)
  flagged = dict(RMAP)
  flagged[os.path.basename(BETA)] = True
  for key in ("labels", "input_labels", "autobuild.input_labels"):
    command, _, _ = _build(
      "phenix.autobuild", {"data_mtz": BETA, "model": MODEL},
      strategy={key: "IMEAN SIGIMEAN"}, rmap=flagged)
    without, _, _ = _build(
      "phenix.autobuild", {"data_mtz": BETA, "model": MODEL},
      strategy={key: "IMEAN SIGIMEAN"}, rmap=flagged, lock=None)
    assert_equal(_data_files(command), [BETA], command)
    assert_equal(sorted(set(_words(command)) - set(_words(without))),
                 [WITH_LOCK, "refinement_file=%s" % LOCK],
                 "%s: %s" % (key, command))
    assert_equal(sorted(set(_words(without)) - set(_words(command))), [],
                 key)
  print("  PASSED")


def test_with_data_files_that_can_be_read():
  """The same with small MTZ files on this disk (written by the helper
  of tst_rfree_lock_flag_settings.py): a named file without flags and
  a named file with other flags both stay the data file of
  phenix.autobuild, with the locked file for refinement, on this
  computer and as on the server, where the files are not read."""
  print("Test: with_data_files_that_can_be_read")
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
      assert_equal(_flag_files(chosen), [], chosen)
      for name in ("noflags", "other"):
        command, logs, notes = build(
          {"data_mtz": paths[name], "model": MODEL}, files_local)
        tag = "%s, files_local=%s" % (name, files_local)
        assert_in("data=%s" % paths[name], _words(command), tag)
        assert_equal(_flag_files(command), [paths["lock"]], tag)
        assert_equal(notes, [FLAGS_NOTE % (
          "phenix.autobuild", paths[name], paths["lock"])], tag)
        assert_true(any("refinement_file -> locked R-free MTZ" in line
                        for line in logs), "%s: %s" % (tag, logs))
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


# =============================================================================
# RUN ALL TESTS
# =============================================================================

PHASED = ROOT + "/run/AutoSol_run_1_/ha_phased.mtz"  # data with phases
# (a phased file whose name says nothing: on the server, where no file
# is read, it is in no category of phased data)
NEUTRAL = ROOT + "/run/AutoSol_run_1_/my_data.mtz"


def _built(program, files, named, lock=LOCK, files_local=False,
           capabilities=("voyager_mr",), categories_by_name=False,
           recovery=None):
  """Build a command from these files, with the categories the agent
  gives them (categories_by_name: the ones it gives them where it
  cannot read them, for files on disk that are empty; recovery: the
  recovery strategies of the session, by file).  Returns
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
  if recovery:
    state["session_info"]["recovery_strategies"] = recovery
  context = CommandContext.from_state(state)
  logs = []
  context.log = logs.append
  builder = CommandBuilder()
  command = builder.build(program, list(files), context)
  return command, logs, list(builder._user_notes), builder


def _held_up(program, command, lock, data_on_disk=True):
  """A data file is named and the locked file is found to be gone.
  phenix.refine gets no command.  phenix.autobuild, which takes the
  locked file beside the data file, gets its command, without the
  locked file where the named data file is seen on disk."""
  if program in KEEP:
    assert_true(command is None, "%s: %r" % (program, command))
  else:
    assert_true(command is not None, program)
    if data_on_disk:
      assert_true(lock not in _values(command), command)


def test_a_named_phased_file_stays_the_data_file():
  """The data file named for phenix.autobuild is the phased MTZ of
  AutoSol, or a phased file with a name that says nothing, or a
  phased .hkl file.  It stays the data file, so AutoBuild reads its
  phases as it did; the locked file is the file for refinement; and
  nothing else of the command changes (the command of a session with
  no locked file, and one word more)."""
  print("Test: a_named_phased_file_stays_the_data_file")
  program = "phenix.autobuild"
  hkl = ROOT + "/run/AutoSol_run_1_/phased.hkl"
  for phased in (PHASED, NEUTRAL, hkl):
    files = [phased, LOCK, MODEL, SEQ]
    for files_local in (False, True):
      for capabilities in (("voyager_mr",), ()):
        command, logs, notes, builder = _built(
          program, files, {"data_mtz": phased, "model": MODEL},
          files_local=files_local, capabilities=capabilities)
        tag = "%s, %s, %r" % (phased, files_local, capabilities)
        assert_true(command, tag)
        assert_in("data=%s" % phased, _words(command), tag)
        assert_equal(_flag_files(command), [LOCK], tag)
        without = _built(
          program, files, {"data_mtz": phased, "model": MODEL}, lock=None,
          files_local=files_local, capabilities=capabilities)[0]
        assert_equal(
          [word for word in _words(command)
           if not word.startswith("refinement_file=")
           and word != WITH_LOCK],
          _words(without), tag)
        assert_equal(notes, [FLAGS_NOTE % (program, phased, LOCK)], tag)
  print("  PASSED")


def test_the_slot_for_the_locked_file_is_in_the_yaml():
  """locked_rfree_data_as: phenix.autobuild alone has it, it names an
  optional slot of the program that takes one file, is written
  refinement_file= and is never filled by the builder's own choice.
  The checker of the YAML holds it to that."""
  print("Test: the_slot_for_the_locked_file_is_in_the_yaml")
  from knowledge.yaml_loader import load_programs
  from agent.yaml_tools import validate_yaml_structure
  programs = load_programs()
  marked = dict((name, entry["locked_rfree_data_as"])
                for name, entry in programs.items()
                if "locked_rfree_data_as" in (entry or {}))
  assert_equal(marked, {"phenix.autobuild": "refinement_file"})
  slot = programs["phenix.autobuild"]["inputs"]["optional"][
    "refinement_file"]
  assert_equal(slot["flag"], "refinement_file=")
  assert_true(slot["auto_fill"] is False)
  assert_true(not slot.get("multiple"))

  def issues_about(entries):
    return [issue for issue in
            validate_yaml_structure(entries, "programs.yaml")
            if "locked_rfree_data_as" in str(issue)]

  assert_equal(issues_about(programs), [])
  AUTO = "phenix.autobuild"

  def changed(**fields):
    entries = copy.deepcopy(programs)
    entries[AUTO].update(fields)
    return entries

  not_a_slot = [("error", "Program 'phenix.autobuild' "
    "locked_rfree_data_as must name one of its input slots")]
  for value in ("no_such_slot", "", None, ["refinement_file"], True, 3):
    assert_equal(issues_about(changed(locked_rfree_data_as=value)),
                 not_a_slot, repr(value))
  assert_equal(issues_about(changed(locked_rfree_data_as="model")), [])
  # not a slot the data file is in
  for name in ("data_mtz", "hkl_file", "data"):
    wrong = copy.deepcopy(programs)
    wrong[AUTO]["inputs"]["optional"][name] = dict(slot)
    wrong[AUTO]["inputs"]["required"].pop(name, None)
    wrong[AUTO]["locked_rfree_data_as"] = name
    assert_equal(issues_about(wrong), [("error",
      "Program 'phenix.autobuild' locked_rfree_data_as must not name "
      "a data slot")], name)
  # a slot that takes one file
  for field in ("multiple", "multiple_with_capability"):
    wrong = copy.deepcopy(programs)
    wrong[AUTO]["inputs"]["optional"]["refinement_file"][
      field] = True if field == "multiple" else "voyager_mr"
    assert_equal(issues_about(wrong), [("error",
      "Program 'phenix.autobuild' locked_rfree_data_as must name a "
      "slot that takes one file")], field)
  # one way or the other for a program, not both
  assert_equal(issues_about(changed(keep_locked_rfree_data=True)),
    [("error", "Program 'phenix.autobuild' locked_rfree_data_as is not "
      "for a program with keep_locked_rfree_data: true")])
  for keep in (False, "true"):
    assert_equal(issues_about(changed(keep_locked_rfree_data=keep)), [])
  # inputs that are not written as mappings: the checker goes on, as
  # it did before the setting was there, and the slot is not found
  for malformed in ("model", ["refinement_file"],
                    {"required": ["refinement_file"]},
                    {"optional": "refinement_file"}):
    assert_in(not_a_slot[0], issues_about(changed(inputs=malformed)),
              repr(malformed))
  print("  PASSED")


def test_the_slot_is_read_from_the_entry():
  """The reader of the setting: the name of a slot of the program, or
  None (no entry, no setting, a name that is not a slot, a value that
  is not a text)."""
  print("Test: the_slot_is_read_from_the_entry")
  from agent.command_builder import CommandBuilder
  builder = CommandBuilder()
  assert_equal(builder._slot_for_locked_rfree_data("phenix.autobuild"),
               "refinement_file")
  for program in KEEP + ("phenix.xtriage", "phenix.no_such_program",
                         "", None):
    assert_true(builder._slot_for_locked_rfree_data(program) is None,
                program)
  inputs = {"required": {"data_mtz": {}}, "optional": {"other": {}}}
  for entry, expected in (
      (None, None), ({}, None),
      ({"locked_rfree_data_as": "other"}, None),
      ({"locked_rfree_data_as": "other", "inputs": inputs}, "other"),
      ({"locked_rfree_data_as": "data_mtz", "inputs": inputs}, None),
      ({"locked_rfree_data_as": "absent", "inputs": inputs}, None),
      ({"locked_rfree_data_as": ["other"], "inputs": inputs}, None),
      ({"locked_rfree_data_as": True, "inputs": inputs}, None),
      ({"locked_rfree_data_as": "other", "inputs": "other"}, None)):

    class Registry(object):
      def get_program(self, program, entry=entry):
        return entry

    stub = CommandBuilder()
    stub._registry = Registry()
    assert_equal(stub._slot_for_locked_rfree_data("phenix.x"), expected,
                 repr(entry))
  print("  PASSED")


def test_a_file_for_refinement_that_was_asked_for_stays():
  """A file named for the slot itself stays there, and the user is
  told that the R-free flags are not read from the locked file."""
  print("Test: a_file_for_refinement_that_was_asked_for_stays")
  program = "phenix.autobuild"
  other = ROOT + "/data/beta-blip/other_flags.mtz"
  files = [BETA, other, LOCK, MODEL, SEQ]
  command, logs, notes, builder = _built(
    program, files,
    {"data_mtz": BETA, "model": MODEL, "refinement_file": other})
  assert_true(command, logs)
  assert_in("data=%s" % BETA, _words(command), command)
  assert_equal(_flag_files(command), [other], command)
  assert_true(LOCK not in _values(command), command)
  assert_equal(notes, [
    "%s: the R-free flags are read from %s, which was asked for as the "
    "file for refinement, and not from %s, which has the R-free flags "
    "of this session" % (program, other, LOCK)], notes)
  # the locked file asked for there: as it is, with no note
  command, logs, notes, builder = _built(
    program, files,
    {"data_mtz": BETA, "model": MODEL, "refinement_file": LOCK})
  assert_equal(_flag_files(command), [LOCK], command)
  assert_equal(notes, [], notes)
  # ... with the setting that goes with it, as where the builder puts
  # it there
  assert_in(WITH_LOCK, _words(command), command)
  # only the file for refinement is named, and the locked file is the
  # data file the builder chooses: the user is told the same
  command, logs, notes, builder = _built(
    program, [other, LOCK, MODEL, SEQ],
    {"model": MODEL, "refinement_file": other})
  assert_in("data=%s" % LOCK, _words(command), command)
  assert_equal(_flag_files(command), [other], command)
  assert_equal(notes, [
    "%s: the R-free flags are read from %s, which was asked for as the "
    "file for refinement, and not from %s, which has the R-free flags "
    "of this session" % (program, other, LOCK)], notes)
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
    for program in BOTH:
      named = {"data_mtz": data, "model": model}
      assert_true(not os.path.exists(lock))
      command, logs, notes, builder = _built(
        program, files, named, lock=lock, files_local=True)
      _held_up(program, command, lock)
      if program in KEEP:
        assert_equal(builder._last_missing_slots, [
          "the locked R-free flag file %s (not found: put it back to "
          "keep the test set of this session)" % lock], program)
      assert_true(any("the locked R-free flag file %s is not found"
                      % lock in line for line in logs), logs)
      # on the server the same names cannot be looked at: as before
      command, logs, notes, builder = _built(
        program, files, named, lock=lock, files_local=False)
      _uses_lock(program, command, data, lock)
      # the locked file is there: it is used
      with open(lock, "w", encoding="utf-8") as handle:
        handle.write("")
      try:
        command, logs, notes, builder = _built(
          program, files + [lock], named, lock=lock, files_local=True)
        _uses_lock(program, command, data, lock)
        assert_equal(notes, [_lock_note(program, data, lock)], program)
      finally:
        os.remove(lock)
      # several data files named, one of them on disk, in either
      # order: no command either
      gone = os.path.join(folder, "no_such_data.mtz")
      for several in ([gone, data], [data, gone]):
        command, logs, notes, builder = _built(
          program, files + [gone], {"data_mtz": several, "model": model},
          lock=lock, files_local=True)
        _held_up(program, command, lock)
        assert_true(any("the locked R-free flag file %s is not found"
                        % lock in line for line in logs), logs)
      # the named data file is not on disk either, but the model is:
      # the files of this session are on this disk, and the locked
      # one is gone
      command, logs, notes, builder = _built(
        program, [gone, seq, model], {"data_mtz": gone, "model": model},
        lock=lock, files_local=True)
      _held_up(program, command, lock, data_on_disk=False)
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
        if "data_mtz" in chosen and program in BESIDE:
          # (beside a named data file that is on disk, a locked file
          # that is not on disk is left out, with its folder or
          # without: the command for the data file alone)
          assert_true(elsewhere not in _values(command), command)
          assert_in(data, _values(command), command)
          continue
        assert_in(elsewhere, _values(command), program)
        if "data_mtz" in chosen:
          _uses_lock(program, command, data, elsewhere)
        else:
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
    for program in BOTH:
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
      for program in BOTH:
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
        _held_up(program, command, gone_lock)
        # ... also where it is the one file of the command on disk
        command, logs, notes, builder = _built(
          program, [linked_data, gone_seq, gone_model],
          {"data_mtz": linked_data, "model": gone_model}, lock=gone_lock,
          files_local=True)
        _held_up(program, command, gone_lock)
      # A named file that is there and has the file name of a locked
      # file that is gone (here the path that abspath makes of it):
      # it is taken for the locked file in another place, and stays
      # the data file, also where it is the one file on disk.
      same_name_lock = os.path.abspath(linked_data)
      assert_true(not os.path.exists(same_name_lock))
      for program in BOTH:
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
    # (phenix.xtriage: a program that is not in BOTH gets the locked
    # file too where no data file is named)
    for program in BOTH + ("phenix.xtriage",):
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
    for program in BOTH:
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
    # (not for a program that takes the locked file beside its data
    # file: the named data file is its data file whatever is locked)
    assert_equal(gone("phenix.autobuild",
                      {"model": model, "data_mtz": data}), False)
    assert_equal(gone("phenix.autobuild",
                      {"model": model, "data_mtz": lock}), True)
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
  named data file gives the command for that file, without the locked
  file that is gone (this session has no phases, so validate turns
  the command down); after the third failure the fallback, which lets
  the builder choose the files, gives no phenix.autobuild command
  with the file that is gone but stops, and the reason names the
  file."""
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
    assert_in("data=" + data, _words(built.get("command")))
    assert_true(lock not in _values(built.get("command")),
                built.get("command"))
    command = final.get("command") or ""
    assert_true(lock not in command, command)
    assert_true(not command.startswith(AUTO + " "), command)
    assert_equal(final.get("stop"), True)
    assert_in("the locked R-free flag file %s (not found" % lock,
              final.get("abort_message") or "")
    # the controls: with the locked file there, and on the server
    # (the build keeps the named file and adds the locked one for
    # refinement; this session has no phases, so validate turns that
    # command down and the fallback's own choice is the locked file)
    with open(lock, "wb") as handle:
      handle.write(b"MTZ ")
    try:
      built, checked, final = run(files + [lock], data, lock, True)
      assert_in("data=" + data, _words(built.get("command")))
      assert_in("refinement_file=" + lock, _words(built.get("command")))
      assert_in("data=" + lock, _words(final.get("command")))
    finally:
      os.remove(lock)
    built, checked, final = run(files, data, lock, False)
    assert_in("data=" + data, _words(built.get("command")))
    assert_in("refinement_file=" + lock, _words(built.get("command")))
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
        ("phenix.refine", [model], True),
        ("phenix.refine", [gone_too, model], True),
        ("phenix.refine", [gone_too], False),
        ("phenix.refine", [], False),
        ("phenix.refine", None, False),
        # a program that takes the locked file beside its data file
        # is not held up by a named data file
        ("phenix.autobuild", [model], False),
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


def test_a_gone_locked_file_does_not_hold_up_a_named_data_file_beside_it():
  """phenix.autobuild takes the locked file beside the data file.
  Where the locked file is found to be gone and a data file is named,
  the command is the one built with no file locked, as before the
  locked file was given beside the data, and the user is told that
  the R-free flags are read from the data file."""
  print("Test: a_gone_locked_file_does_not_hold_up_a_named_data_file"
        "_beside_it")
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
    named = {"data_mtz": data, "model": model}
    for program in BESIDE:
      no_lock = _built(program, files, named, lock=None, files_local=True)[0]
      assert_true(no_lock, program)
      command, logs, notes, builder = _built(
        program, files, named, lock=lock, files_local=True)
      assert_equal(command, no_lock, program)
      assert_equal(notes, [
        "%s: the R-free flags are read from the data file, %s: the file "
        "recorded for the R-free flags of this session, %s, is not found"
        % (program, data, lock)], program)
    # phenix.refine reads the flags from its data file only: no
    # command, as before
    for program in KEEP:
      command = _built(program, files, named, lock=lock, files_local=True)[0]
      assert_true(command is None, "%s: %r" % (program, command))
  finally:
    shutil.rmtree(folder)
  print("  PASSED")


def test_a_recovery_for_the_locked_file_is_for_it_as_the_data_file():
  """A recovery setting stored for a file (use_hl_if_present=False
  for a data file of phenix.autobuild that has HL coefficients and no
  phases) goes with that file as the data file.  The locked file
  beside a named data file does not bring its own into the command;
  the recovery of the data file itself is used as before."""
  print("Test: a_recovery_for_the_locked_file_is_for_it_as_the_data_file")
  program = "phenix.autobuild"
  files = [BETA, LOCK, MODEL, SEQ]
  named = {"data_mtz": BETA, "model": MODEL}
  def stored(path):
    return {path: {"flags": {"use_hl_if_present": False},
                   "program_scope": [program], "reason": "HL, no PHIB"}}
  plain = _built(program, files, named)[0]
  assert_equal(_flag_files(plain), [LOCK], plain)
  assert_true("use_hl_if_present=False" not in _words(plain), plain)
  command = _built(program, files, named, recovery=stored(LOCK))[0]
  assert_equal(command, plain)
  command = _built(program, files, named, recovery=stored(BETA))[0]
  assert_in("use_hl_if_present=False", _words(command), command)
  # the locked file as the data file: its recovery is used
  command = _built(program, files, {"data_mtz": LOCK, "model": MODEL},
                   recovery=stored(LOCK))[0]
  assert_in("use_hl_if_present=False", _words(command), command)
  print("  PASSED")


def test_the_original_observations_go_with_the_locked_file():
  """Where the locked file is given beside the data file,
  phenix.autobuild is told to refine against the original
  observations of that file (locked_rfree_data_settings:
  refinement_data=original).  Not where a refinement_data is set
  already, and not where the locked file is not given beside the
  data."""
  print("Test: the_original_observations_go_with_the_locked_file")
  from knowledge.yaml_loader import load_programs
  from agent.yaml_tools import validate_yaml_structure
  from agent.command_builder import CommandBuilder
  AUTO = "phenix.autobuild"
  WORD = "refinement_data=original"
  programs = load_programs()
  marked = dict((name, entry["locked_rfree_data_settings"])
                for name, entry in programs.items()
                if "locked_rfree_data_settings" in (entry or {}))
  assert_equal(marked, {AUTO: {"refinement_data": "original"}})
  named = {"data_mtz": BETA, "model": MODEL}
  command, logs, notes = _build(AUTO, named)
  assert_equal(_flag_files(command), [LOCK], command)
  assert_in(WORD, _words(command), command)
  without, _, _ = _build(AUTO, named, lock=None)
  assert_equal(sorted(set(_words(command)) - set(_words(without))),
               ["refinement_data=original", "refinement_file=%s" % LOCK],
               command)
  assert_true(WORD not in _words(without), without)
  # a setting that is there already stays
  command, logs, notes = _build(
    AUTO, named, strategy={"refinement_data": "sharpened"})
  assert_equal(_flag_files(command), [LOCK], command)
  assert_in("refinement_data=sharpened", _words(command), command)
  assert_true(WORD not in _words(command), command)
  # the locked file is the data file: it is not given beside it
  command, logs, notes = _build(AUTO, {"data_mtz": LOCK, "model": MODEL})
  assert_equal(_flag_files(command), [], command)
  assert_true(WORD not in _words(command), command)
  # a file asked for as the file for refinement: not the locked one
  other = ROOT + "/data/beta-blip/other_flags.mtz"
  command = _built(AUTO, [BETA, other, LOCK, MODEL, SEQ],
                   {"data_mtz": BETA, "model": MODEL,
                    "refinement_file": other})[0]
  assert_true(WORD not in _words(command), command)
  # phenix.refine has no such setting
  command, logs, notes = _build("phenix.refine", named)
  assert_true(WORD not in _words(command), command)
  # a locked file that AutoBuild or AutoSol wrote (the session locked
  # it before any phenix.refine ran) has no record of its original
  # data, and phenix.autobuild stops if asked for them: the file is
  # given for refinement without the setting
  # (AutoBuild's rule for the name: any *_refine_data.mtz, so the
  # file of phenix.predict_and_build too; the user is then told of
  # the R-free flags only)
  for own in ("overall_best_refine_data.mtz",
              "PredictAndBuild_0_refine_data.mtz",
              "exptl_fobs_phases_freeR_flags_1.mtz"):
    lock = ROOT + "/run/AutoBuild_run_1_/" + own
    command, logs, notes, builder = _built(
      AUTO, [BETA, lock, MODEL, SEQ], named, lock=lock)
    assert_equal(_flag_files(command), [lock], command)
    assert_true(WORD not in _words(command), command)
    assert_equal(notes, [FLAGS_ONLY_NOTE % (AUTO, BETA, lock)], notes)
  # ... and a file that phenix.refine wrote is given with it; so is
  # a name that differs in its case (AutoBuild's rule is for the exact
  # letters, and it takes the original data of such a file)
  for refined in ("refine_001_data.mtz", "model_refine_001_data.mtz",
                  "Model_Refine_data.mtz", "x_refine_data.MTZ",
                  "Exptl_fobs_phases_freeR_flags_1.mtz"):
    lock = ROOT + "/run/sub_03_refine/" + refined
    command = _built(AUTO, [BETA, lock, MODEL, SEQ], named, lock=lock)[0]
    assert_equal(_flag_files(command), [lock], command)
    assert_in(WORD, _words(command), command)
  # the reader of the setting
  builder = CommandBuilder()
  assert_equal(builder._settings_with_locked_rfree_data(AUTO),
               {"refinement_data": "original"})
  for program in KEEP + ("phenix.xtriage", "phenix.no_such_program", None):
    assert_equal(builder._settings_with_locked_rfree_data(program), {},
                 program)
  inputs = {"required": {"data_mtz": {}}, "optional": {"other": {}}}
  for entry, expected in (
      ({"locked_rfree_data_settings": {"a": "b"}}, {}),
      ({"locked_rfree_data_as": "other", "inputs": inputs}, {}),
      ({"locked_rfree_data_as": "other", "inputs": inputs,
        "locked_rfree_data_settings": {"a": "b"}}, {"a": "b"}),
      ({"locked_rfree_data_as": "other", "inputs": inputs,
        "locked_rfree_data_settings": ["a"]}, {}),
      ({"locked_rfree_data_as": "other", "inputs": inputs,
        "locked_rfree_data_settings": "a=b"}, {})):

    class Registry(object):
      def get_program(self, program, entry=entry):
        return entry

    stub = CommandBuilder()
    stub._registry = Registry()
    assert_equal(stub._settings_with_locked_rfree_data("phenix.x"),
                 expected, repr(entry))

  # the checker of the YAML
  def issues_about(entries):
    return [issue for issue in
            validate_yaml_structure(entries, "programs.yaml")
            if "locked_rfree_data_settings" in str(issue)]

  def changed(**fields):
    entries = copy.deepcopy(programs)
    entries[AUTO].update(fields)
    return entries

  assert_equal(issues_about(programs), [])
  for value in ("refinement_data=original", ["refinement_data"], True,
                {"no_such_flag": "original"}):
    assert_equal(issues_about(changed(locked_rfree_data_settings=value)),
      [("error", "Program 'phenix.autobuild' locked_rfree_data_settings "
        "must map strategy flags of the program to values")], repr(value))
  wrong = changed()
  del wrong[AUTO]["locked_rfree_data_as"]
  assert_equal(issues_about(wrong),
    [("error", "Program 'phenix.autobuild' locked_rfree_data_settings "
      "is only for a program with locked_rfree_data_as")])
  print("  PASSED")


def test_a_locked_file_whose_folder_is_gone_is_not_given_beside():
  """The folder of the locked file is gone with it, or the locked
  file is a bare name that is not there, and the named data file is
  on disk: phenix.autobuild gets the command for the data file alone,
  as before the locked file was given beside the data."""
  print("Test: a_locked_file_whose_folder_is_gone_is_not_given_beside")
  folder = tempfile.mkdtemp(prefix="tst rfree lock ")
  try:
    data = os.path.join(folder, "data.mtz")
    seq = os.path.join(folder, "seq.fa")
    model = os.path.join(folder, "refine_002_001.pdb")
    for path in (data, seq, model):
      with open(path, "w", encoding="utf-8") as handle:
        handle.write("")
    files = [data, seq, model]
    named = {"data_mtz": data, "model": model}
    program = "phenix.autobuild"
    no_lock = _built(program, files, named, lock=None, files_local=True)[0]
    for lock in (os.path.join(folder, "gone", "refine_001_data.mtz"),
                 "no_such_refine_001_data.mtz"):
      assert_true(not os.path.exists(lock), lock)
      command, logs, notes, builder = _built(
        program, files, named, lock=lock, files_local=True)
      assert_equal(command, no_lock, lock)
      assert_equal(len(notes), 1, notes)
      assert_in("is not found", notes[0])
      # on the server nothing can be looked at: the locked file is
      # given, as before
      command = _built(program, files, named, lock=lock,
                       files_local=False)[0]
      assert_equal(_flag_files(command), [lock], command)
  finally:
    shutil.rmtree(folder)
  print("  PASSED")


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
