"""
Tests for what the command builder does and says when the locked R-free
flag file becomes the data file of phenix.refine in place of another
(the last point also when it is chosen itself):

- the user is told which file was not used (get_user_notes(), which the
  BUILD node puts in state["warnings"]; the build log is shown at verbose
  only);
- an xray_data.r_free_flags.test_flag_value with which phenix.refine
  finds no flags in the locked file, and without which it finds them,
  is removed; every other one stays, and so does every value when the
  locked file cannot be read;
- a request for new R-free flags in the user's advice is not added to
  the command while a file is locked, and the user is told.

The MTZ files are written by the tests; the tests that need them skip
without cctbx.

Run with: python3 tests/tst_rfree_lock_flag_settings.py
"""

import os
import shutil
import sys
import tempfile

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, PROJECT_ROOT)

from tests.tst_utils import (
  assert_equal, assert_true, assert_false, run_tests_with_fail_fast,
)

TEST_FLAG = "xray_data.r_free_flags.test_flag_value"
FLAG_LABEL = "xray_data.r_free_flags.label"
MODEL = "/run/sub_03_refine/refine_001_001.pdb"


def _write_files(folder):
  """Write the MTZ files of the tests into folder; return their paths
  (dict), or None without cctbx.

  lock.mtz      amplitudes, flags "R-free-flags" with the values 0 and 1
  lock20.mtz    amplitudes, flags "R-free-flags" with the values 0 to 19
  other.mtz     amplitudes, flags "FreeR_flag" with the values 0 to 9
  other30.mtz   amplitudes, flags "FreeR_flag" with the values 0 to 29
  noflags.mtz   amplitudes only
  two.mtz       amplitudes, flags "R-free-flags" with the values 0 and 1
                and flags "CUSTOM" with the values 0 to 19
  """
  try:
    from cctbx import crystal, miller
    from cctbx.array_family import flex
  except ImportError:
    return None
  symmetry = crystal.symmetry(
    unit_cell=(30, 40, 50, 90, 90, 90), space_group_symbol="P212121")
  miller_set = miller.build_set(symmetry, anomalous_flag=False, d_min=4.0)
  n = miller_set.size()
  f_obs = miller_set.array(
    data=flex.double([10.0 + (i % 7) for i in range(n)]),
    sigmas=flex.double([1.0] * n)).set_observation_type_xray_amplitude()
  paths = {}
  binary = [1 if i % 10 == 7 else 0 for i in range(n)]
  for name, flags in (
      ("lock", [("R-free-flags", binary)]),
      ("lock20", [("R-free-flags", [i % 20 for i in range(n)])]),
      ("other", [("FreeR_flag", [i % 10 for i in range(n)])]),
      ("other30", [("FreeR_flag", [i % 30 for i in range(n)])]),
      ("noflags", []),
      ("two", [("R-free-flags", binary),
               ("CUSTOM", [i % 20 for i in range(n)])])):
    dataset = f_obs.as_mtz_dataset(column_root_label="FOBS")
    for label, values in flags:
      dataset.add_miller_array(
        miller_set.array(data=flex.int(values)), column_root_label=label)
    paths[name] = os.path.join(folder, name + ".mtz")
    dataset.mtz_object().write(paths[name])
  return paths


def _file_note(paths, name):
  """The sentence for the user about paths[name] not being used."""
  return ("phenix.refine: %s was not used as a data file. %s, which has "
          "the R-free flags of this session, is the data file"
          % (paths[name], paths["lock"]))


def _build(paths, selected, strategy=None, lock="lock", files_local=True):
  """Run build() for phenix.refine with the data slot holding
  paths[selected] (a name, or a list of names for a list in the slot)
  and the lock paths[lock] (lock None: no file is locked).  Returns
  (command, log lines, the builder)."""
  from agent.command_builder import CommandBuilder, CommandContext
  builder = CommandBuilder()
  if isinstance(selected, list):
    data = [paths[name] for name in selected]
  else:
    data = paths[selected]
  files = {"model": MODEL, "data_mtz": data}
  builder._select_files = lambda program, available, context: dict(files)
  rmap = {"lock.mtz": True, "lock20.mtz": True, "other.mtz": True,
          "noflags.mtz": False, "two.mtz": True}
  state = {"session_info": {"experiment_type": "xray",
                            "rfree_mtz": paths[lock] if lock else None,
                            "mtz_rfree_map": rmap},
           "files_local": files_local}
  if strategy:
    state["strategy"] = dict(strategy)
  context = CommandContext.from_state(state)
  logs = []
  context.log = logs.append
  command = builder.build(
    "phenix.refine", [paths[name] for name in sorted(paths)] + [MODEL],
    context)
  return command, logs, builder


def _with_files(test):
  """Run test(paths) with the MTZ files in a temporary folder."""
  folder = tempfile.mkdtemp(prefix="tst_rfree_lock_flag_settings_")
  try:
    paths = _write_files(folder)
    if paths is None:
      print("    SKIP (cctbx not available)")
      return
    test(paths)
  finally:
    shutil.rmtree(folder, ignore_errors=True)


def test_flags_found_in_a_file():
  """mtz_inspector.rfree_flags_found: what the routine phenix.refine
  selects its flags with answers for a test flag value; None for what
  cannot be read as MTZ."""
  from agent.mtz_inspector import rfree_flags_found
  def check(paths):
    for name, value, expected in (
        ("lock", None, True), ("lock", 1, True), ("lock", 3, False),
        ("lock20", 3, True), ("noflags", None, False),
        # two flag arrays: without a value the one named like flags is
        # taken; only the other has the value 3
        ("two", None, True), ("two", 3, True), ("two", 25, False)):
      assert_equal(rfree_flags_found(paths[name], value), expected,
                   "%s.mtz value=%r" % (name, value))
    from agent.mtz_inspector import rfree_flag_array_count
    for name, expected in (("lock", 1), ("lock20", 1), ("noflags", 0),
                           ("two", 2)):
      assert_equal(rfree_flag_array_count(paths[name]), expected,
                   "flag arrays of %s.mtz" % name)
    assert_equal(rfree_flag_array_count(paths["lock"] + ".missing"), None,
                 "flag arrays of a missing file")
    text = os.path.join(os.path.dirname(paths["lock"]), "text.mtz")
    with open(text, "w", encoding="utf-8") as f:
      f.write("not an MTZ file\n")
    assert_equal(rfree_flags_found(text), None, "a text file")
    assert_equal(rfree_flags_found(paths["lock"] + ".missing"), None,
                 "a missing file")
  _with_files(check)


def test_setting_that_cannot_work_is_removed():
  """A test_flag_value that the locked file's flags do not have is
  removed, logged and told to the user."""
  def check(paths):
    for key, value in ((TEST_FLAG, "3"),
                       ("refinement.input." + TEST_FLAG, 3),
                       # a whole number as phenix.refine reads it
                       (TEST_FLAG, "3."), (TEST_FLAG, 3.0),
                       # (in quotes)
                       (TEST_FLAG, "'3'")):
      command, logs, builder = _build(paths, "other", {key: value})
      assert_true(command and "lock.mtz" in command and
                  "other.mtz" not in command,
                  "got: %s; logs=%r" % (command, logs))
      assert_false("%s=" % key in command,
                   "%s was left in: %s" % (key, command))
      assert_true(any("WARNING" in m and "%s=%s not used" % (key, value) in m
                      for m in logs), "no warning for %s; logs=%r"
                  % (key, logs))
      notes = builder.get_user_notes()
      assert_true(any(m.startswith("%s=%s was not used" % (key, value))
                      and paths["lock"] in m for m in notes),
                  "no note for %s; notes=%r" % (key, notes))
    # the value in two spellings of the key: both go; with the locked
    # file named as the flag file, and with switches that are off
    for more in ({"refinement.input." + TEST_FLAG: "3."},
                 {"xray_data.r_free_flags.file_name": paths["lock"]},
                 # (not set)
                 {"xray_data.r_free_flags.file_name": None},
                 # (None, also read as off)
                 {"xray_data.r_free_flags.ignore_r_free_flags": "None"},
                 # (by its bare name, from another folder: the builder
                 # makes it the path of the available file)
                 {"xray_data.r_free_flags.file_name": "lock.mtz"},
                 {"xray_data.r_free_flags.ignore_r_free_flags": "False",
                  "xray_data.r_free_flags.disable_suitability_test": False},
                 # (off as libtbx.phil reads a bool)
                 {"xray_data.r_free_flags.ignore_r_free_flags": "no"},
                 {"xray_data.r_free_flags.ignore_r_free_flags": "Off"},
                 {"xray_data.r_free_flags.ignore_r_free_flags": 0},
                 {"xray_data.r_free_flags.disable_suitability_test": "0"}):
      command, logs, builder = _build(
        paths, "other", dict(more, **{TEST_FLAG: 3}))
      assert_true(command and "test_flag_value" not in command,
                  "%r: got: %s; logs=%r" % (more, command, logs))
    # several files replaced: the value works on one of them
    command, logs, builder = _build(
      paths, ["noflags", "other30"], {TEST_FLAG: "25"})
    assert_true(command and "test_flag_value" not in command,
                "two replaced: got: %s; logs=%r" % (command, logs))
    # the label setting is not looked at (phenix.refine does not select
    # the flags with it): it stays, and the value is judged without it
    command, logs, builder = _build(
      paths, "other", {FLAG_LABEL: "FreeR_flag", TEST_FLAG: 5})
    assert_true(command and "%s=FreeR_flag" % FLAG_LABEL in command
                and "test_flag_value" not in command,
                "got: %s; logs=%r" % (command, logs))
  _with_files(check)


def test_setting_that_fits_the_locked_file_stays():
  """A value with which phenix.refine finds flags in the locked file
  stays (it can have been set for the locked file): also the value of
  an array that is not named like flags, with or without a label."""
  def check(paths):
    # (two.mtz, value 25: no array has it, but without it phenix.refine
    # could take another array than the session's: not removed)
    # (lock.mtz, value 25: it fits neither the locked file nor the one
    # replaced, so it was not made for that one: not removed)
    for strategy, lock in (({TEST_FLAG: "1"}, "lock"),
                           ({TEST_FLAG: "25"}, "two"),
                           ({TEST_FLAG: "25"}, "lock"),
                           ({TEST_FLAG: "3"}, "lock20"),
                           ({TEST_FLAG: "3"}, "two"),
                           ({TEST_FLAG: "3", FLAG_LABEL: "R-free-flags"},
                            "two"),
                           ({FLAG_LABEL: "CUSTOM"}, "two")):
      command, logs, builder = _build(paths, "other", strategy, lock=lock)
      for key in strategy:
        assert_true(command and "%s=%s" % (key, strategy[key]) in command,
                    "%s was removed (lock %s): %s; logs=%r"
                    % (key, lock, command, logs))
      assert_false(any(m.startswith(key + "=") for key in strategy
                       for m in builder.get_user_notes()),
                   "notes=%r" % builder.get_user_notes())
    # value 25 works on the replaced other30.mtz and not on the locked
    # file.  Locked lock.mtz (one flag array): removed.  Locked two.mtz
    # (two arrays): it stays, only because of the two arrays
    command, logs, builder = _build(
      paths, "other30", {TEST_FLAG: "25"}, lock="lock")
    assert_true(command and "test_flag_value" not in command,
                "one array: got: %s; logs=%r" % (command, logs))
    command, logs, builder = _build(
      paths, "other30", {TEST_FLAG: "25"}, lock="two")
    assert_true(command and "%s=25" % TEST_FLAG in command,
                "two arrays: got: %s; logs=%r" % (command, logs))
    assert_false(any(m.startswith(TEST_FLAG + "=")
                     for m in builder.get_user_notes()),
                 "notes=%r" % builder.get_user_notes())
    # not judged: a value that is not a whole number; a value given
    # with a flag file of its own; the flags of the neutron data
    for strategy in ([{TEST_FLAG: value}
                      for value in ("None", "2.5", "nan", "inf", "1e400")]
                     + [{TEST_FLAG: "3",
                         "xray_data.r_free_flags.file_name": "flags.mtz"},
                        # (a file can have this name)
                        {TEST_FLAG: "3",
                         "xray_data.r_free_flags.file_name": "false"},
                        {TEST_FLAG: "3",
                         "xray_data.r_free_flags.disable_suitability_test":
                           "True"},
                        {TEST_FLAG: "3",
                         "xray_data.r_free_flags.ignore_r_free_flags":
                           "True"},
                        {TEST_FLAG: "3",
                         "xray_data.r_free_flags.ignore_r_free_flags":
                           "yes"},
                        {TEST_FLAG: "3",
                         "xray_data.r_free_flags.ignore_r_free_flags":
                           "Auto"},
                        # two spellings of the key with different values
                        {TEST_FLAG: "3",
                         "refinement.input." + TEST_FLAG: "4"},
                        {"neutron_data.r_free_flags.test_flag_value": "3"}]):
      command, logs, builder = _build(paths, "other", strategy)
      for key in strategy:
        assert_true(command and "%s=%s" % (key, strategy[key]) in command,
                    "got: %s; logs=%r" % (command, logs))
  _with_files(check)


def test_setting_stays_when_flags_are_not_found_without_it():
  """One array that can be the flags, but phenix.refine does not find
  them without a test flag value either (values 0, 2 and 5, with 0 in
  most reflections: the routine takes the value 1, which no reflection
  has).  Removing the value would not help, so it stays."""
  def check(paths):
    """Rewrite paths["lock"] with such flags and build."""
    # (cctbx is there: _with_files wrote the files)
    from cctbx import crystal, miller
    from cctbx.array_family import flex
    from agent import mtz_inspector
    symmetry = crystal.symmetry(
      unit_cell=(30, 40, 50, 90, 90, 90), space_group_symbol="P212121")
    miller_set = miller.build_set(symmetry, anomalous_flag=False,
                                  d_min=4.0)
    n = miller_set.size()
    values = [2 if i % 50 == 0 else 5 if i % 50 == 25 else 0
              for i in range(n)]
    dataset = miller_set.array(
      data=flex.double([10.0 + (i % 7) for i in range(n)]),
      sigmas=flex.double([1.0] * n)).set_observation_type_xray_amplitude(
      ).as_mtz_dataset(column_root_label="FOBS")
    dataset.add_miller_array(miller_set.array(data=flex.int(values)),
                             column_root_label="R-free-flags")
    dataset.mtz_object().write(paths["lock"])
    # (the file is as described)
    found = mtz_inspector.rfree_flags_found
    assert_true(mtz_inspector.rfree_flag_array_count(paths["lock"]) == 1
                and found(paths["lock"], None) is False
                and found(paths["lock"], 3) is False,
                "lock.mtz is not as the test needs")
    command, logs, builder = _build(paths, "other", {TEST_FLAG: 3})
    assert_true(command and "%s=3" % TEST_FLAG in command
                and "lock.mtz" in command and "other.mtz" not in command,
                "got: %s; logs=%r" % (command, logs))
  _with_files(check)


def test_setting_stays_when_the_flags_are_not_read():
  """Files not on this disk (the server), or a locked file that cannot
  be read: the setting stays, as before."""
  def check(paths):
    command, logs, builder = _build(
      paths, "other", {TEST_FLAG: "3"}, files_local=False)
    assert_true(command and "%s=3" % TEST_FLAG in command
                and "lock.mtz" in command and "other.mtz" not in command,
                "files not local: %s; logs=%r" % (command, logs))
    unreadable = dict(paths)
    unreadable["lock"] = os.path.join(
      os.path.dirname(paths["lock"]), "refine_001_data.mtz")
    with open(unreadable["lock"], "w", encoding="utf-8") as f:
      f.write("not an MTZ file\n")
    command, logs, builder = _build(unreadable, "other", {TEST_FLAG: "3"})
    assert_true(command and "%s=3" % TEST_FLAG in command
                and "refine_001_data.mtz" in command
                and "other.mtz" not in command,
                "lock not readable: %s; logs=%r" % (command, logs))
  _with_files(check)


def test_no_replacement_no_change():
  """The locked file selected itself: nothing is removed and there is
  nothing to tell, whatever the setting."""
  def check(paths):
    command, logs, builder = _build(paths, "lock", {TEST_FLAG: "3"})
    assert_true(command and "%s=3" % TEST_FLAG in command,
                "got: %s; logs=%r" % (command, logs))
    assert_equal(builder.get_user_notes(), [], "notes")
  _with_files(check)


def test_user_is_told_which_file_was_not_used():
  """One sentence for each file not used, naming it and the locked
  file: for a file recorded as having flags, for one without, and for
  each file of a list; none when the locked file was selected."""
  def check(paths):
    for selected in ("other", "noflags"):
      command, logs, builder = _build(paths, selected)
      notes = builder.get_user_notes()
      assert_equal(len(notes), 1, "%s: notes=%r" % (selected, notes))
      assert_equal(notes[0], _file_note(paths, selected),
                   "note for %s" % selected)
      # a copy: the caller cannot change what the builder holds
      builder.get_user_notes().append("x")
      assert_equal(builder.get_user_notes(), notes, "a copy is returned")
      assert_true(builder.get_user_notes() is not builder.get_user_notes(),
                  "a new list each time")
    command, logs, builder = _build(paths, "lock")
    assert_equal(builder.get_user_notes(), [], "lock selected")
    # observation labels of the replaced file, removed with it
    command, logs, builder = _build(
      paths, "other", {"xray_data.labels": "F_OTHER,SIGF_OTHER"})
    notes = builder.get_user_notes()
    assert_true(command and "F_OTHER" not in command and len(notes) == 2
                and notes[1].startswith(
                  "xray_data.labels=F_OTHER,SIGF_OTHER was not used: it "
                  "was set for %s" % paths["other"]),
                "got: %s; notes=%r; logs=%r" % (command, notes, logs))
    # a list in the slot: one sentence for each other file, also when
    # the locked file is the first of the list
    for selected in (["other", "noflags"], ["lock", "other", "noflags"]):
      command, logs, builder = _build(paths, selected)
      assert_equal(builder.get_user_notes(),
                   [_file_note(paths, "other"), _file_note(paths, "noflags")],
                   "notes for the list %r" % (selected,))
    # on the server the paths are the client's: they are shown as
    # they were given (a Windows client, a server that is not)
    client = {"lock": "C:\\Users\\u\\proj\\lock.mtz",
              "other": "C:\\Users\\u\\proj\\other.mtz"}
    command, logs, builder = _build(
      client, ["other"], {"xray_data.labels": "F_OTHER,SIGF_OTHER"},
      files_local=False)
    notes = builder.get_user_notes()
    assert_equal(len(notes), 2, "two sentences: %r" % notes)
    assert_equal(notes[0], _file_note(client, "other"), "client paths")
    assert_true(notes[1].startswith(
      "xray_data.labels=F_OTHER,SIGF_OTHER was not used: it was set for "
      "%s, and %s," % (client["other"], client["lock"])),
      "label sentence: %r" % notes[1])
    for note in notes:
      assert_true(os.getcwd() not in note, "server folder in %r" % note)
    # the notes are those of the last build
    command, logs, builder = _build(paths, "other")
    files = {"model": MODEL, "data_mtz": paths["lock"]}
    builder._select_files = lambda program, available, context: dict(files)
    from agent.command_builder import CommandContext
    context = CommandContext.from_state({"session_info": {
      "experiment_type": "xray", "rfree_mtz": paths["lock"]}})
    builder.build("phenix.refine", [paths["lock"], MODEL], context)
    assert_equal(builder.get_user_notes(), [], "after a second build")
  _with_files(check)


def _node_state(paths):
  """A graph state for phenix.refine with other.mtz chosen as the data
  file, lock.mtz locked, and test_flag_value=3 in the directives (the
  way such a setting reaches the builder: the BUILD node takes it out
  of a strategy of the language model as not recognised)."""
  from agent.graph_state import create_initial_state
  folder = os.path.dirname(paths["lock"])
  model = os.path.join(folder, "model.pdb")
  lines = ["CRYST1   30.000   40.000   50.000  90.00  90.00  90.00 "
           "P 21 21 21"]
  serial = 0
  for residue in range(1, 41):
    for name, element in (("N", "N"), ("CA", "C"), ("C", "C"),
                          ("O", "O"), ("CB", "C")):
      serial += 1
      lines.append(
        "ATOM  %5d  %-3s ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
        "           %s" % (serial, name, residue, 1.0 + residue,
                           1.0 + serial * 0.1, 1.0, element))
  with open(model, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\nEND\n")
  state = dict(create_initial_state(
    available_files=[model, paths["other"], paths["lock"]],
    log_text="", history=[], user_advice=""))
  state["session_info"] = {
    "experiment_type": "xray", "rfree_mtz": paths["lock"],
    "mtz_rfree_map": {"lock.mtz": True, "other.mtz": True},
    "best_files": {"model": model, "data_mtz": paths["other"]}}
  state["directives"] = {
    "file_preferences": {"data_mtz": paths["other"]},
    "program_settings": {"phenix.refine": {TEST_FLAG: 3}}}
  state["intent"] = {
    "program": "phenix.refine", "strategy": {}, "reasoning": "test",
    "files": {"model": model, "data_mtz": paths["other"]}}
  state["workflow_state"] = {
    "valid_programs": ["phenix.refine"], "state": "xray_refined",
    "categorized_files": {"model": [model],
                          "data_mtz": [paths["other"], paths["lock"]]}}
  return state


def _check_node_result(paths, result):
  command = result.get("command") or ""
  assert_true("lock.mtz" in command and "other.mtz" not in command
              and "test_flag_value" not in command,
              "got: %r (%r)" % (command, result.get("validation_error")))
  warnings = result.get("warnings") or []
  assert_true(_file_note(paths, "other") in warnings,
              "warnings=%r" % warnings)
  assert_true(any(m.startswith("%s=3 was not used" % TEST_FLAG)
                  for m in warnings), "warnings=%r" % warnings)


def test_build_node_tells_the_user():
  """The BUILD node (_build_with_new_builder): the command is for the
  locked file without the setting, and state["warnings"] has the
  sentence about the file and the one about the setting."""
  from agent import graph_nodes
  def check(paths):
    _check_node_result(
      paths, graph_nodes._build_with_new_builder(_node_state(paths)))
  _with_files(check)


def test_advice_does_not_bring_a_removed_setting_back():
  """The setting is also in the user's advice, with a scope that
  phenix.refine accepts: neither node adds it back after the builder
  removed it.  The same for observation labels removed under another
  name than the advice's, also with a quoted value with a space.  An
  advice value that is not the one removed stays (it was not
  judged)."""
  from agent import graph_nodes
  nodes = (graph_nodes._build_with_new_builder,
           graph_nodes._fallback_with_new_builder)
  def check(paths):
    """Run the cases on the files in paths."""
    for node in nodes:
      state = _node_state(paths)
      state["user_advice"] = ("Please use data_manager.fmodel.%s=3"
                              % TEST_FLAG)
      _check_node_result(paths, node(state))
      for advice in ("refinement.input.xray_data.labels=FOBS_X,SIGFOBS_X",
                     'refinement.input.xray_data.labels="FOBS_X SIGFOBS_X"'):
        state = _node_state(paths)
        state["directives"]["program_settings"]["phenix.refine"] = {
          "obs_labels": "FOBS_X,SIGFOBS_X"}
        state["user_advice"] = "Please use " + advice
        result = node(state)
        command = result.get("command") or ""
        assert_true("lock.mtz" in command and "FOBS_X" not in command
                    and '"' not in command
                    and "FOBS_X" not in str(result.get(
                      "last_injected_params")),
                    "%s: got: %r" % (advice, command))
      state = _node_state(paths)
      state["user_advice"] = ("Please use refinement.input.%s=1"
                              % TEST_FLAG)
      command = node(state).get("command") or ""
      assert_true("lock.mtz" in command and "%s=3" % TEST_FLAG
                  not in command and "%s=1" % TEST_FLAG in command,
                  "another value: got: %r" % command)
      # (and other labels: FOBS is not among those removed)
      state = _node_state(paths)
      state["directives"]["program_settings"]["phenix.refine"] = {
        "obs_labels": "FOBS_X,SIGFOBS_X"}
      state["user_advice"] = (
        "Please use refinement.input.xray_data.labels=FOBS")
      command = node(state).get("command") or ""
      assert_true("FOBS_X" not in command and
                  "refinement.input.xray_data.labels=FOBS" in command,
                  "other labels: got: %r" % command)
  _with_files(check)


def test_advice_does_not_bring_new_flags_beside_the_lock():
  """A request for new R-free flags in the user's advice, written as a
  PHIL path, is not added to the command while a file is locked: the
  builder decided that no new test set is made (with the path through
  data_manager phenix.refine makes one; the path through
  refinement.input it does not accept).  The user is told.  The
  request written as false stays (it asks for no new flags), and so
  does the same setting of the neutron data.  A bare generate=True,
  on which phenix.refine stops as ambiguous, is never added."""
  from agent import graph_nodes
  generate = "xray_data.r_free_flags.generate"
  def check(paths):
    """Run the cases on the files in paths."""
    for node in (graph_nodes._build_with_new_builder,
                 graph_nodes._fallback_with_new_builder):
      # (the locked file in place of another, and chosen itself)
      for selected in ("other", "lock"):
        for scope, value in (("data_manager.fmodel.", "True"),
                             ("data_manager.fmodel.", "Auto"),
                             ("refinement.input.", "True"),
                             ("refinement.input.", "yes"),
                             ("REFINEMENT.INPUT.", "TRUE")):
          setting = "%s%s=%s" % (scope, generate, value)
          if scope.isupper():
            setting = setting.upper()
          state = _node_state(paths)
          state["directives"] = {
            "file_preferences": {"data_mtz": paths[selected]}}
          state["user_advice"] = "Please use " + setting
          result = node(state)
          command = result.get("command") or ""
          assert_true("lock.mtz" in command
                      and "generate=" not in command.lower()
                      and not result.get("last_injected_params"),
                      "%s, %s selected: got: %r (%r)"
                      % (setting, selected, command,
                         result.get("last_injected_params")))
          note = ("%s was not used: the R-free flags of this session "
                  "are in %s, and no new ones are made"
                  % (setting, paths["lock"]))
          assert_equal((result.get("warnings") or []).count(note), 1,
                       "%s: warnings=%r"
                       % (setting, result.get("warnings")))
      for locked in (True, False):
        state = _node_state(paths)
        state["directives"] = {
          "file_preferences": {"data_mtz": paths["other"]}}
        if not locked:
          del state["session_info"]["rfree_mtz"]
        state["user_advice"] = "Please use generate=True"
        command = node(state).get("command") or ""
        assert_true(command and "generate=True" not in command.split(),
                    "bare, locked %s: got: %r" % (locked, command))
        # (a guard: without a lock the builder itself writes the
        # request, scoped, as it did before)
        assert_equal("xray_data.r_free_flags.generate=True"
                     in command.split(), not locked,
                     "bare, locked %s: got: %r" % (locked, command))
      for setting in (
          "refinement.input.%s=False" % generate,
          "refinement.input.neutron_data.r_free_flags.generate=True"):
        state = _node_state(paths)
        state["directives"] = {
          "file_preferences": {"data_mtz": paths["other"]}}
        state["user_advice"] = "Please use " + setting
        result = node(state)
        command = result.get("command") or ""
        assert_true("lock.mtz" in command and setting in command.split(),
                    "%s: got: %r" % (setting, command))
        assert_false(any("no new ones are made" in w
                         for w in (result.get("warnings") or [])),
                     "%s: warnings=%r" % (setting, result.get("warnings")))
    # the same request twice in the command: taken out, one sentence
    setting = "data_manager.fmodel.%s=True" % generate
    command, _logs, builder = _build(paths, "other")
    command, kept = builder.without_removed_settings(
      "%s %s %s" % (command, setting, setting), [setting])
    assert_true("generate=" not in command and not kept,
                "twice: got: %r" % command)
    assert_equal(len([note for note in builder.get_user_notes()
                      if "no new ones are made" in note]), 1,
                 "twice: notes=%r" % builder.get_user_notes())
  _with_files(check)


def test_advice_for_new_flags_stays_without_a_lock():
  """Without a locked file, on data that has R-free flags, build()
  makes no new flags, and a request for new flags that the user's
  advice adds afterwards (a PHIL path) stays in the command with no
  sentence for the user: only a lock takes it out."""
  setting = "data_manager.fmodel.xray_data.r_free_flags.generate=True"
  def check(paths):
    """Build without a lock, then add the setting as the nodes do."""
    command, _logs, builder = _build(paths, "lock", lock=None)
    assert_true("lock.mtz" in command and "generate" not in command,
                "got: %r" % command)
    command, kept = builder.without_removed_settings(
      command + " " + setting, [setting])
    assert_true(setting in command.split(), "got: %r" % command)
    assert_equal(kept, [setting])
    assert_equal(builder.get_user_notes(), [])
  _with_files(check)


def test_label_for_the_locked_file_stays():
  """A label the builder sets for the locked file after it removed the
  replaced file's labels (lock.mtz written here with amplitudes and
  intensities, so the observation labels are filled in) stays in the
  command."""
  from agent import graph_nodes
  def check(paths):
    """Rewrite paths["lock"] with two data arrays and run both nodes."""
    # (cctbx is there: _with_files wrote the files)
    from cctbx import crystal, miller
    from cctbx.array_family import flex
    symmetry = crystal.symmetry(
      unit_cell=(30, 40, 50, 90, 90, 90), space_group_symbol="P212121")
    miller_set = miller.build_set(symmetry, anomalous_flag=False,
                                  d_min=4.0)
    n = miller_set.size()
    dataset = miller_set.array(
      data=flex.double([10.0 + (i % 7) for i in range(n)]),
      sigmas=flex.double([1.0] * n)).set_observation_type_xray_amplitude(
      ).as_mtz_dataset(column_root_label="FOBS")
    dataset.add_miller_array(miller_set.array(
      data=flex.double([100.0 + (i % 7) for i in range(n)]),
      sigmas=flex.double([1.0] * n)).set_observation_type_xray_intensity(),
      column_root_label="IOBS")
    dataset.add_miller_array(miller_set.array(
      data=flex.int([1 if i % 10 == 7 else 0 for i in range(n)])),
      column_root_label="R-free-flags")
    dataset.mtz_object().write(paths["lock"])
    state = _node_state(paths)
    state["directives"]["program_settings"]["phenix.refine"] = {
      "xray_data.labels": "FOBS_X,SIGFOBS_X", TEST_FLAG: 3}
    # (the advice repeats the value removed: it is taken out again,
    # and the labels filled in stay)
    state["user_advice"] = ("Please use data_manager.fmodel.%s=3"
                            % TEST_FLAG)
    for node in (graph_nodes._build_with_new_builder,
                 graph_nodes._fallback_with_new_builder):
      command = node(dict(state)).get("command") or ""
      assert_true("lock.mtz" in command and "FOBS_X" not in command
                  and 'xray_data.labels="IOBS,SIGIOBS"' in command
                  and "test_flag_value" not in command,
                  "got: %r" % command)
  _with_files(check)


def test_fallback_node_tells_the_user():
  """The fallback node (_fallback_with_new_builder): the same."""
  from agent import graph_nodes
  def check(paths):
    _check_node_result(
      paths, graph_nodes._fallback_with_new_builder(_node_state(paths)))
  _with_files(check)


def test_notes_reach_the_warnings():
  """graph_nodes._builder_notes_to_warnings: the notes are added to
  state["warnings"] once, after what is there; the state given is not
  changed."""
  from agent.graph_nodes import _builder_notes_to_warnings
  class Builder(object):
    def __init__(self, notes):
      self.notes = notes
    def get_user_notes(self):
      return list(self.notes)
  state = {"warnings": ["earlier"]}
  new_state = _builder_notes_to_warnings(state, Builder(["a", "b"]))
  assert_equal(new_state["warnings"], ["earlier", "a", "b"], "added")
  assert_equal(state["warnings"], ["earlier"], "the state given")
  # a new build replaces what the earlier one added
  again = _builder_notes_to_warnings(new_state, Builder(["a"]))
  assert_equal(again["warnings"], ["earlier", "a"], "replaced")
  assert_equal(again["builder_notes"], ["a"], "recorded")
  # a sentence that was there before is not taken out with them
  kept = _builder_notes_to_warnings(
    _builder_notes_to_warnings({"warnings": ["a"]}, Builder(["a", "b"])),
    None)
  assert_equal(kept["warnings"], ["a"], "a sentence from before stays")
  gone = _builder_notes_to_warnings(again, None)
  assert_equal(gone["warnings"], ["earlier"], "taken out")
  empty = _builder_notes_to_warnings({}, Builder([]))
  assert_equal(empty, {}, "nothing to tell")
  first = _builder_notes_to_warnings({"warnings": None}, Builder(["a"]))
  assert_equal(first["warnings"], ["a"], "warnings None")


def test_sentences_of_a_command_not_run_go():
  """The sentences of a build whose command is not run go: the build
  and fallback nodes start without them (validation can send the cycle
  back to build another program), and so does the output of a cycle
  that stops."""
  from agent import graph_nodes
  state = {"warnings": ["earlier", "note"], "builder_notes": ["note"],
           "stop": True, "debug_log": []}
  for node in (graph_nodes.build, graph_nodes.fallback,
               graph_nodes.output_node):
    result = node(dict(state))
    assert_equal(result["warnings"], ["earlier"], node.__name__)
  ran = graph_nodes.output_node(dict(state, stop=False))
  assert_equal(ran["warnings"], ["earlier", "note"], "a command is run")


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
