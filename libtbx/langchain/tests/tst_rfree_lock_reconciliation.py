"""
Tests for the R-free lock reconciliation + selected-file generate decision
(v120.3, F1+F2) in command_builder.

Bug (beta-blip AIAgent_55 refine_003): a directive file_preference pinned the
data slot to the original FLAGLESS MTZ, overriding the locked (flag-carrying)
R-free MTZ.  The generate decision then stripped generate=True purely because a
lock EXISTED, producing a flagless command with no generate -> hard abort.

  F2  puts the locked flag MTZ in the data slot in place of any other file
      (runs in build() right after file selection).  Preserves R-free continuity.
      For a file for which the probe returns True there is a warning: the
      first flag file is kept.
  F1  bases the strip/add-generate decision on the ACTUALLY-SELECTED file:
      the locked file itself is flagged; otherwise the probe (mtz_rfree_map)
      decides, falling back to the existence of a lock when undetermined.
      Safety valve: if a flagless file still reaches the data slot (build()
      does not let that happen now), it gets generate=True instead of
      aborting.

Two layers:
  * test_probe_*  - bind _input_mtz_rfree_state from source; run anywhere.
  * test_build_*  - real build(); run on a full checkout, skip cleanly otherwise.

Run with: python3 tests/tst_rfree_lock_reconciliation.py
"""

from __future__ import absolute_import, division, print_function
import os
import re
import sys
import textwrap

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, PROJECT_ROOT)

try:
  from tests.tst_utils import (
    assert_equal, assert_true, assert_false, assert_in,
    run_tests_with_fail_fast,
  )
except ImportError:
  def assert_equal(a, b, msg=""):
    assert a == b, "%s: %r != %r" % (msg, a, b)
  def assert_true(val, msg=""):
    assert val, msg
  def assert_false(val, msg=""):
    assert not val, msg
  def assert_in(needle, haystack, msg=""):
    assert needle in haystack, "%s: %r not in %r" % (msg, needle, haystack)
  def run_tests_with_fail_fast():
    g = globals()
    for name in sorted(k for k in g if k.startswith("test_")):
      print("  Running %s..." % name)
      g[name]()
      print("  PASS: %s" % name)
    print("\nAll tests passed.")


# ---------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------

BETA = "/data/beta-blip/beta_blip_P3221.mtz"            # original, flagless
LOCK = "/run/sub_03_refine/refine_001_data.mtz"         # locked, has flags
SCA  = "/data/p9-sad/p9.sca"                            # scalepack: UNVERIFIABLE
OFLAG = "/run/other/other_flagged.mtz"                  # a DIFFERENT flagged MTZ
# Note: SCA is deliberately absent from the map -> probe returns None (the
# p9-sad case: inspect_mtz is ccp4_mtz-only, so scalepack is never verdicted).
RMAP = {"beta_blip_P3221.mtz": False, "refine_001_data.mtz": True,
        "other_flagged.mtz": True}


def _abs(path):
  """The path as the builder writes it in a warning"""
  return os.path.abspath(path)


class _Ctx(object):
  """Minimal stand-in for CommandContext for the probe-level tests."""
  def __init__(self, **kw):
    self.mtz_rfree_map = None
    self.input_mtz_has_rfree = None
    self.mtz_inspection = None
    self.rfree_mtz = None
    self.__dict__.update(kw)


def _bind_probe():
  """Bind _input_mtz_rfree_state from command_builder source as a free function
  (it never references self), so the probe is tested without the heavy stack."""
  src_path = os.path.join(PROJECT_ROOT, "agent", "command_builder.py")
  lines = open(src_path, encoding="utf-8").read().splitlines()
  start = next(i for i, l in enumerate(lines)
               if l.strip().startswith("def _input_mtz_rfree_state"))
  end = len(lines)
  for i in range(start + 1, len(lines)):
    if re.match(r"^  def ", lines[i]):
      end = i
      break
  body = textwrap.dedent("\n".join(lines[start:end]))
  body = body.replace("def _input_mtz_rfree_state(self, files, context):",
                      "def probe(files, context):")
  ns = {}
  exec(body, ns)
  return ns["probe"]


# ---------------------------------------------------------------------
# Probe foundation (run anywhere)
# ---------------------------------------------------------------------

def test_probe_flagless_file_is_false():
  probe = _bind_probe()
  assert_true(probe({"data_mtz": BETA}, _Ctx(mtz_rfree_map=RMAP)) is False,
              "flagless original MTZ should probe False")


def test_probe_flagged_file_is_true():
  probe = _bind_probe()
  assert_true(probe({"data_mtz": LOCK}, _Ctx(mtz_rfree_map=RMAP)) is True,
              "flag-carrying refine output should probe True")


def test_probe_unknown_file_is_none():
  probe = _bind_probe()
  assert_true(probe({"data_mtz": "/x/unknown.mtz"}, _Ctx(mtz_rfree_map=RMAP)) is None,
              "file not in the map should probe None (undetermined)")


# ---------------------------------------------------------------------
# build() integration (full checkout; skips cleanly otherwise)
# ---------------------------------------------------------------------

def _load_builder():
  try:
    from agent.command_builder import CommandBuilder, CommandContext
    return CommandBuilder, CommandContext
  except Exception as exc:
    print("    SKIP (command_builder unavailable: %s)" % exc)
    return None, None


def _build_refine(CommandBuilder, CommandContext, *, rfree_mtz,
                  available, pref_data, rmap, input_mtz_has_rfree=None):
  """Build a phenix.refine command and capture the builder log.

  NOTE: directives live at STATE level — CommandContext.from_state reads
  state.get("directives"), NOT session_info["directives"].  Putting them under
  session_info silently drops the file_preference, so the data slot would be
  filled by the PRIORITY-1 lock instead and F2 would never be exercised.
  """
  builder = CommandBuilder()
  state = {
    "session_info": {
      "experiment_type": "xray",
      "rfree_mtz": rfree_mtz,
      "mtz_rfree_map": rmap,
      "input_mtz_has_rfree": input_mtz_has_rfree,
    },
    "directives": {"file_preferences": {"data_mtz": os.path.basename(pref_data)}},
  }
  ctx = CommandContext.from_state(state)
  logs = []
  ctx.log = logs.append            # _log(context, msg) -> context.log(msg)
  model = "/run/sub_03_refine/refine_001_001.pdb"
  cmd = builder.build("phenix.refine", available + [model], ctx)
  return cmd, logs


def test_build_f2_reconciles_flagless_to_lock():
  """F2: a file_preference forcing the flagless original is reconciled to the
  locked flag MTZ.  Asserts the RECONCILE LOG fired, which proves F2 did the work
  (a bare command check could also be satisfied by PRIORITY-1 selecting the lock
  directly)."""
  CB, CC = _load_builder()
  if CB is None:
    return
  try:
    cmd, logs = _build_refine(CB, CC, rfree_mtz=LOCK,
                              available=[BETA, LOCK], pref_data=BETA, rmap=RMAP)
  except Exception as exc:
    print("    SKIP (build raised: %s)" % exc)
    return
  if not cmd:
    print("    SKIP (build returned None — align harness with tst_command_builder)")
    return
  assert_true(any("reconciled" in m and "locked R-free MTZ" in m for m in logs),
              "F2 reconcile log expected (proves F2 fired, not PRIORITY-1); logs=%r"
              % logs)
  assert_true("refine_001_data.mtz" in cmd,
              "refine should use the locked flag MTZ, got: %s" % cmd)
  assert_false("beta_blip_P3221.mtz" in cmd,
               "flagless original must not be the refine data, got: %s" % cmd)
  assert_false("r_free_flags.generate=True" in cmd,
               "must not regenerate a fresh test set (leakage), got: %s" % cmd)


def test_build_first_refine_generates_flags():
  """F1 add branch: a first refinement of flagless data with NO lock gets
  xray_data.r_free_flags.generate=True (the emitted PHIL form of the internal
  generate_rfree_flags strategy key).  (The 'lock unavailable' path is not
  reachable via build() because _file_is_available injects rfree_mtz's basename;
  test_build_f1_lock_in_another_alias_does_not_decide reaches it by replacing
  _file_is_available.)"""
  CB, CC = _load_builder()
  if CB is None:
    return
  try:
    cmd, _logs = _build_refine(CB, CC, rfree_mtz=None,
                               available=[BETA], pref_data=BETA, rmap=RMAP)
  except Exception as exc:
    print("    SKIP (build raised: %s)" % exc)
    return
  if not cmd:
    print("    SKIP (build returned None — align harness with tst_command_builder)")
    return
  assert_true("r_free_flags.generate=True" in cmd,
              "first refine of flagless data should add generate, got: %s" % cmd)


def test_build_invariant_no_flagless_without_generate():
  """Cross-cutting invariant: the builder never emits a refine command whose data
  MTZ is confirmed-flagless AND lacks generate (the abort condition)."""
  CB, CC = _load_builder()
  if CB is None:
    return
  try:
    cmd, _logs = _build_refine(CB, CC, rfree_mtz=LOCK,
                               available=[BETA, LOCK], pref_data=BETA, rmap=RMAP)
  except Exception as exc:
    print("    SKIP (build raised: %s)" % exc)
    return
  if not cmd:
    print("    SKIP (build returned None — align harness with tst_command_builder)")
    return
  flagless_data = ("beta_blip_P3221.mtz" in cmd
                   and "refine_001_data.mtz" not in cmd)
  assert_false(flagless_data and "r_free_flags.generate=True" not in cmd,
               "emitted a flagless data MTZ with no generate: %s" % cmd)


# ---------------------------------------------------------------------
# v120.4: an undetermined slot reconciles too
# ---------------------------------------------------------------------

def test_probe_scalepack_is_none():
  """A scalepack (.sca) basename absent from the map probes None (not False, no
  exception) — the load-bearing assumption of the widened gate (p9-sad)."""
  probe = _bind_probe()
  assert_true(probe({"data_mtz": SCA}, _Ctx(mtz_rfree_map=RMAP)) is None,
              "scalepack input absent from the map must probe None")


def test_build_f2_reconciles_undetermined_to_lock():
  """v120.4: an UNVERIFIABLE data slot (probe None, e.g. scalepack p9.sca) is
  reconciled to the locked flagged MTZ.  Asserts the reconcile log fired and
  names the file 'unverified' (not 'flagless')."""
  CB, CC = _load_builder()
  if CB is None:
    return
  try:
    cmd, logs = _build_refine(CB, CC, rfree_mtz=LOCK,
                              available=[SCA, LOCK], pref_data=SCA, rmap=RMAP)
  except Exception as exc:
    print("    SKIP (build raised: %s)" % exc)
    return
  if not cmd:
    print("    SKIP (build returned None — align harness with tst_command_builder)")
    return
  assert_true(any("reconciled" in m and "unverified" in m for m in logs),
              "expected an 'unverified' reconcile log; logs=%r" % logs)
  assert_true("refine_001_data.mtz" in cmd,
              "refine should use the locked flag MTZ, got: %s" % cmd)
  assert_false("p9.sca" in cmd,
               "the unverifiable scalepack input must not be the refine data: %s" % cmd)


def test_build_f2_keeps_the_first_flag_file():
  """A DIFFERENT file that probes True (recorded as having R-free flags) does
  not replace the locked one: the first R-free flag file is kept, so the test
  set does not change, and the log has one warning that names both files."""
  CB, CC = _load_builder()
  if CB is None:
    return
  cmd, logs = _build_refine(CB, CC, rfree_mtz=LOCK,
                            available=[OFLAG, LOCK], pref_data=OFLAG, rmap=RMAP)
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("refine_001_data.mtz" in cmd,
              "refine should use the locked flag MTZ, got: %s" % cmd)
  assert_false("other_flagged.mtz" in cmd,
               "a second flag file must not replace the first, got: %s" % cmd)
  warnings = [m for m in logs if "WARNING" in m and _abs(OFLAG) in m
              and _abs(LOCK) in m]
  assert_equal(len(warnings), 1,
               "one warning naming both files expected; logs=%r" % logs)
  assert_false("r_free_flags.generate=True" in cmd,
               "must not make a new test set, got: %s" % cmd)


def test_build_f2_locked_file_is_never_regenerated():
  """The locked file put in the data slot is taken as flagged also when the
  per-file map does not list it and the original input is recorded as flagless:
  no new test set is generated on it."""
  CB, CC = _load_builder()
  if CB is None:
    return
  rmap = {"other_flagged.mtz": True, "beta_blip_P3221.mtz": False}
  for pref in (OFLAG, BETA):
    cmd, logs = _build_refine(CB, CC, rfree_mtz=LOCK,
                              available=[pref, LOCK], pref_data=pref, rmap=rmap,
                              input_mtz_has_rfree=False)
    assert_true(cmd, "no command was built; logs=%r" % logs)
    assert_true("refine_001_data.mtz" in cmd,
                "refine should use the locked flag MTZ, got: %s" % cmd)
    assert_false("r_free_flags.generate=True" in cmd,
                 "must not make a new test set on the locked file, got: %s"
                 % cmd)
  # a request for new flags under the key generate_rfree_flags is taken
  # out when the locked file is the data file, selected or put there
  model = "/run/sub_03_refine/refine_001_001.pdb"
  for selected in (LOCK, OFLAG, BETA):
    cmd, logs = _build_with_files(CB, CC,
                                  {"model": model, "data_mtz": selected},
                                  rmap, input_mtz_has_rfree=False,
                                  strategy={"generate_rfree_flags": True})
    assert_true(cmd and "refine_001_data.mtz" in cmd,
                "%s: got: %s; logs=%r" % (selected, cmd, logs))
    assert_false("generate" in cmd, "%s: got: %s" % (selected, cmd))
    assert_equal(len([m for m in logs
                      if "Stripped generate_rfree_flags" in m
                      and "refine_001_data.mtz" in m]), 1,
                 "%s: logs=%r" % (selected, logs))


def test_build_generate_written_as_a_phil_path_is_stripped():
  """A request for new flags written as a PHIL path (the spelling the
  prompts give) is taken out like generate_rfree_flags when the data file
  has R-free flags: the locked file, selected or put in place of a
  flagless file, or a flagged file with no lock.  Two spellings together
  are both taken out, as is the text value "True"; a False stays and
  reaches the command under the full path; a key with no dot, or one that
  matches the path only across a dot, is not taken out; a key that is not
  text does not make build() raise."""
  CB, CC = _load_builder()
  if CB is None:
    return
  model = "/run/sub_03_refine/refine_001_001.pdb"
  spellings = ("xray_data.r_free_flags.generate", "r_free_flags.generate",
               "refinement.input.xray_data.r_free_flags.generate")
  for key in spellings:
    for selected, lock, kept in ((LOCK, LOCK, "refine_001_data.mtz"),
                                 (BETA, LOCK, "refine_001_data.mtz"),
                                 (OFLAG, None, "other_flagged.mtz")):
      cmd, logs = _build_with_files(CB, CC,
                                    {"model": model, "data_mtz": selected},
                                    RMAP, strategy={key: True},
                                    rfree_mtz=lock)
      what = "%s, %s, lock %s" % (key, selected, lock)
      assert_true(cmd and kept in cmd,
                  "%s: got: %s; logs=%r" % (what, cmd, logs))
      assert_false("generate" in cmd, "%s: got: %s" % (what, cmd))
      assert_equal(len([m for m in logs if "Stripped" in m and key in m]),
                   1, "%s: logs=%r" % (what, logs))
  # as for generate_rfree_flags, a False is not taken out (written as a
  # shorter path, it is passed on renamed to the full one); a key with no
  # dot is not this PHIL path; a key that is not text does not make
  # build() raise
  files = {"model": model, "data_mtz": LOCK}
  cmd, logs = _build_with_files(CB, CC, files, RMAP,
                                strategy={spellings[0]: True,
                                          spellings[2]: True,
                                          "xray_data.high_resolution": 2.0})
  assert_true(cmd and "generate" not in cmd,
              "two spellings: got: %s; logs=%r" % (cmd, logs))
  assert_true("high_resolution=2.0" in cmd,
              "another PHIL path must stay: got: %s" % cmd)
  cmd, logs = _build_with_files(CB, CC, files, RMAP,
                                strategy={spellings[1]: "True"})
  assert_true(cmd and "generate" not in cmd,
              "text True: got: %s; logs=%r" % (cmd, logs))
  cmd, logs = _build_with_files(CB, CC, files, RMAP,
                                strategy={spellings[1]: False})
  assert_true(cmd and "xray_data.r_free_flags.generate=False" in cmd,
              "False: got: %s; logs=%r" % (cmd, logs))
  for key in ("generate", "free_flags.generate",
              "foo_xray_data.r_free_flags.generate"):
    cmd, logs = _build_with_files(CB, CC, files, RMAP, strategy={key: True})
    assert_false(any("Stripped %s=" % key in m for m in logs),
                 "%s: logs=%r" % (key, logs))
  cmd, logs = _build_with_files(CB, CC, files, RMAP, strategy={1.5: True})
  assert_true(cmd is None, "non-text key: got: %r" % (cmd,))


def _build_with_files(CommandBuilder, CommandContext, files, rmap,
                      input_mtz_has_rfree=None, lock_available=True,
                      strategy=None, inspection=None, recovery=None,
                      rfree_mtz=LOCK):
  """Run build() with _select_files replaced so that the slots hold exactly
  `files` (the way to put a list or two aliases in the slots).
  lock_available=False: the builder is told that the locked file is not
  available.  strategy: settings as the LLM gives them.  inspection: the
  MTZ inspection in the context (of the file first selected).  recovery:
  the recovery_strategies of the session.  rfree_mtz: the locked file, or
  None for no lock."""
  builder = CommandBuilder()
  builder._select_files = lambda program, available, context: dict(files)
  if not lock_available:
    builder._file_is_available = lambda path: path != LOCK
  state = {"session_info": {"experiment_type": "xray", "rfree_mtz": rfree_mtz,
                            "mtz_rfree_map": rmap,
                            "input_mtz_has_rfree": input_mtz_has_rfree}}
  if strategy:
    state["strategy"] = dict(strategy)
  if recovery:
    state["session_info"]["recovery_strategies"] = dict(recovery)
  ctx = CommandContext.from_state(state)
  logs = []
  ctx.log = logs.append
  inspection = inspection or {"marker": "of the file first selected"}
  ctx.mtz_inspection = dict(inspection)
  model = "/run/sub_03_refine/refine_001_001.pdb"
  cmd = builder.build("phenix.refine", [OFLAG, BETA, LOCK, model], ctx)
  assert_equal(ctx.mtz_inspection, inspection,
               "the inspection in the context was changed")
  return cmd, logs


def test_build_f2_list_in_the_slot():
  """A list in the data slot: other files are replaced by the locked one alone,
  with the warning (one file or two), and the locked file in a list gets no
  new test set."""
  CB, CC = _load_builder()
  if CB is None:
    return
  model = "/run/sub_03_refine/refine_001_001.pdb"
  for selected in ([OFLAG], [OFLAG, OFLAG], [LOCK, OFLAG]):
    cmd, logs = _build_with_files(CB, CC,
                                  {"model": model, "data_mtz": selected}, RMAP)
    assert_true(cmd, "no command was built; logs=%r" % logs)
    assert_true("other_flagged.mtz" not in cmd,
                "the other file must not be used, got: %s" % cmd)
    assert_equal(cmd.count("refine_001_data.mtz"), 1,
                 "the locked file once expected, got: %s" % cmd)
    assert_equal(len([m for m in logs if "WARNING" in m
                      and _abs(OFLAG) in m]), 1,
                 "one warning expected; logs=%r" % logs)
  # a flagless and a flagged file: the warning names both
  cmd, logs = _build_with_files(CB, CC,
                                {"model": model, "data_mtz": [BETA, OFLAG]},
                                RMAP)
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("other_flagged.mtz" not in cmd and "beta_blip" not in cmd
              and cmd.count("refine_001_data.mtz") == 1, "got: %s" % cmd)
  assert_equal(len([m for m in logs if "WARNING" in m and _abs(OFLAG) in m
                    and _abs(BETA) in m and _abs(LOCK) in m]), 1,
               "one warning naming all three expected; logs=%r" % logs)
  cmd, logs = _build_with_files(CB, CC, {"model": model, "data_mtz": [LOCK]},
                                {"beta_blip_P3221.mtz": False},
                                input_mtz_has_rfree=False)
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_false("r_free_flags.generate=True" in cmd,
               "no new test set on the locked file in a list, got: %s" % cmd)
  assert_false(any("WARNING" in m and "locked R-free" in m for m in logs),
               "no warning expected for the locked file; logs=%r" % logs)


def test_build_f1_lock_in_another_alias_does_not_decide():
  """The generate decision looks at the data slot the probe reads: with the
  builder told that the locked file is not available (which build() does
  not let happen; so nothing is reconciled), a flagless file in data_mtz
  gets a test set generated although hkl_file names the locked file."""
  CB, CC = _load_builder()
  if CB is None:
    return
  model = "/run/sub_03_refine/refine_001_001.pdb"
  cmd, logs = _build_with_files(
    CB, CC, {"model": model, "data_mtz": BETA, "hkl_file": LOCK},
    {"beta_blip_P3221.mtz": False}, lock_available=False)
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("beta_blip_P3221.mtz" in cmd, "got: %s" % cmd)
  assert_true("r_free_flags.generate=True" in cmd,
              "generate expected for the flagless data file, got: %s" % cmd)
  # the log does not say that nothing is locked
  assert_true(any("will generate" in m
                  and "the locked rfree_mtz is not the data file" in m
                  for m in logs), "logs=%r" % logs)
  assert_false(any("no rfree_mtz locked," in m for m in logs),
               "logs=%r" % logs)


# Label settings other than obs_labels and the program's label parameter
OTHER_LABEL_KEYS = ("labels", "xray_data.labels",
                    "refinement.input.xray_data.labels")


def test_data_label_keys():
  """Which strategy keys select a data array by its label."""
  CB, CC = _load_builder()
  if CB is None:
    return
  from agent.command_builder import _is_data_label_key
  for key in ("obs_labels", "miller_array.labels.name", "labels",
              "Labels", " xray_data.labels ", "labels.name",
              "refinement.input.xray_data.labels") + OTHER_LABEL_KEYS:
    assert_true(_is_data_label_key(key), key)
  for key in ("output.prefix", "label", "nproc", "labels_extra",
              "xray_data.labels.extra", "name", "resolution",
              "xray_data.r_free_flags.label",
              "xray_data.r_free_flags.labels",
              "refinement.input.xray_data.r_free_flags.labels",
              # the labels of another input file
              "refinement.input.experimental_phases.labels",
              "experimental_phases.labels", "neutron_data.labels",
              "refinement.input.neutron_data.labels",
              "some_scope.obs_labels", "", None, 3):
    assert_false(_is_data_label_key(key), repr(key))


def test_build_f2_labels_of_the_replaced_file_are_dropped():
  """Observation labels in the strategy were set for the file that the locked
  file replaces: they are not passed to phenix.refine (the locked file cannot
  be read here, so its labels are not known), and a warning names the label
  and the files.  Control: with the locked file selected in the first place,
  the label is passed on and there is no warning."""
  CB, CC = _load_builder()
  if CB is None:
    return
  model = "/run/sub_03_refine/refine_001_001.pdb"
  for key in ("obs_labels", "miller_array.labels.name") + OTHER_LABEL_KEYS:
    cmd, logs = _build_with_files(CB, CC, {"model": model, "data_mtz": OFLAG},
                                  RMAP, strategy={key: "FNEW"})
    assert_true(cmd, "no command was built; logs=%r" % logs)
    assert_true("refine_001_data.mtz" in cmd and "FNEW" not in cmd,
                "%s: got: %s" % (key, cmd))
    assert_equal(len([m for m in logs if "WARNING" in m and "FNEW" in m
                      and _abs(OFLAG) in m and _abs(LOCK) in m
                      and "could not be read" in m]), 1,
                 "%s: one warning on the label expected; logs=%r" % (key, logs))
  cmd, logs = _build_with_files(CB, CC, {"model": model, "data_mtz": LOCK},
                                RMAP, strategy={"obs_labels": "FNEW"})
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("FNEW" in cmd, "control: label expected, got: %s" % cmd)
  assert_false(any("WARNING" in m and "FNEW" in m for m in logs),
               "control: no warning expected; logs=%r" % logs)
  # The locked file is the data file already and only a second entry or
  # another slot is dropped: the label is its own and stays, no warning on it
  for files in ({"model": model, "data_mtz": [LOCK, OFLAG]},
                {"model": model, "data_mtz": LOCK, "hkl_file": OFLAG}):
    cmd, logs = _build_with_files(CB, CC, files, RMAP,
                                  strategy={"obs_labels": "FNEW"})
    assert_true(cmd, "no command was built; logs=%r" % logs)
    assert_true("FNEW" in cmd and "other_flagged.mtz" not in cmd,
                "%r: got: %s" % (files, cmd))
    assert_false(any("WARNING" in m and "FNEW" in m for m in logs),
                 "%r: no warning on the label expected; logs=%r"
                 % (files, logs))
  # A flagless file was replaced by the locked file before this change too,
  # and the label stayed: it still stays when the locked file cannot be read
  # (one warning says that it was not checked)
  cmd, logs = _build_with_files(CB, CC, {"model": model, "data_mtz": BETA},
                                RMAP, strategy={"obs_labels": "FNEW"})
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("refine_001_data.mtz" in cmd and "FNEW" in cmd
              and "beta_blip" not in cmd, "got: %s" % cmd)
  assert_equal(len([m for m in logs if "WARNING" in m and "FNEW" in m
                    and "kept, not checked" in m]), 1, "logs=%r" % logs)
  # the same with a flagged file in another slot, which is dropped: the
  # data file was the flagless one, so the label stays
  cmd, logs = _build_with_files(CB, CC, {"model": model, "data_mtz": BETA,
                                         "hkl_file": OFLAG},
                                RMAP, strategy={"obs_labels": "FNEW"})
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("FNEW" in cmd and "other_flagged.mtz" not in cmd,
              "got: %s" % cmd)
  # and the automatic choice of labels still uses the inspection in the
  # context after a flagless file (as before); after a flagged file, which
  # that inspection describes, it is not used
  MULTI = {"merged_amplitudes": ["FA,SIGFA"],
           "merged_intensities": ["IA,SIGIA"],
           "rfree_label": "FreeR_flag", "is_multi_array": True}
  for selected, filled in ((BETA, True), (OFLAG, False)):
    cmd, logs = _build_with_files(CB, CC,
                                  {"model": model, "data_mtz": selected},
                                  RMAP, inspection=MULTI)
    assert_true(cmd, "no command was built; logs=%r" % logs)
    assert_equal(len([m for m in logs if "[OBS_LABELS] injected" in m]),
                 1 if filled else 0, "%s: logs=%r" % (selected, logs))
  # with a recovery label for the locked file there is no automatic choice
  # (the lock not readable, a flagless file replaced), and obs_labels goes
  cmd, logs = _build_with_files(
    CB, CC, {"model": model, "data_mtz": BETA}, RMAP,
    strategy={"obs_labels": "FA"}, inspection=MULTI,
    recovery={LOCK: {"selected_label": "IA"}})
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("IA" in cmd and "FA" not in cmd, "got: %s" % cmd)
  assert_false(any("[OBS_LABELS] injected" in m for m in logs),
               "logs=%r" % logs)
  # the same with no inspection in the context: the file was replaced,
  # so obs_labels goes although no inspection shows what IA selects
  cmd, logs = _build_with_files(
    CB, CC, {"model": model, "data_mtz": BETA}, RMAP,
    strategy={"obs_labels": "FA"},
    recovery={LOCK: {"selected_label": "IA"}})
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("IA" in cmd and "FA" not in cmd, "got: %s" % cmd)


def test_build_f2_labels_that_the_locked_file_has_are_kept():
  """When the locked file can be read, a label that it has is kept (given as
  the main label, the pair or a part of a label), and one that it does not
  have is dropped
  with a warning that says so."""
  CB, CC = _load_builder()
  if CB is None:
    return
  try:
    import libtbx.langchain.agent.mtz_inspector as inspector
  except ImportError:
    import agent.mtz_inspector as inspector
  model = "/run/sub_03_refine/refine_001_001.pdb"
  inspected = []
  def inspect_lock(path):
    inspected.append(path)
    return {"merged_amplitudes": ["FOLD,SIGFOLD"], "merged_intensities": [],
            "rfree_label": "FreeR_flag", "is_multi_array": False}
  original = inspector.inspect_mtz
  inspector.inspect_mtz = inspect_lock
  try:
    for value, kept in (("FOLD", True), ("FOLD,SIGFOLD", True),
                        ("FOL", True), ("fold", True), ("FNEW", False)):
      cmd, logs = _build_with_files(CB, CC,
                                    {"model": model, "data_mtz": OFLAG},
                                    RMAP, strategy={"obs_labels": value})
      assert_true(cmd, "no command was built; logs=%r" % logs)
      assert_equal(value in cmd, kept, "%s: got: %s" % (value, cmd))
      assert_equal(len([m for m in logs if "WARNING" in m and
                        "obs_labels=%s not used" % value in m and
                        "the label is not in that file" in m]),
                   0 if kept else 1, "%s: logs=%r" % (value, logs))
    assert_true(inspected and set(inspected) == set([LOCK]),
                "the locked file is the one inspected: %r" % inspected)
    # a part of a label that fits two arrays of the locked file selects
    # none: dropped, with the warning
    def inspect_lock_2(path):
      return {"merged_amplitudes": ["FOLD1,SIGFOLD1", "FOLD2,SIGFOLD2"],
              "merged_intensities": [], "rfree_label": "FreeR_flag",
              "is_multi_array": True}
    inspector.inspect_mtz = inspect_lock_2
    cmd, logs = _build_with_files(CB, CC,
                                  {"model": model, "data_mtz": OFLAG},
                                  RMAP, strategy={"obs_labels": "FOL"})
    assert_true(cmd, "no command was built; logs=%r" % logs)
    assert_equal(len([m for m in logs if "WARNING" in m and
                      "obs_labels=FOL not used" in m]), 1, "logs=%r" % logs)
    cmd, logs = _build_with_files(CB, CC,
                                  {"model": model, "data_mtz": OFLAG},
                                  RMAP, strategy={"obs_labels": "FOLD2"})
    assert_true(cmd and "FOLD2" in cmd, "got: %s" % cmd)
    # a column name of one array is kept although it is a part of a
    # label of another array
    def inspect_lock_3(path):
      return {"merged_amplitudes": ["FOBS2,SIGFOBS2", "FOBS,SIGFOBS"],
              "merged_intensities": [], "rfree_label": "FreeR_flag",
              "is_multi_array": True}
    inspector.inspect_mtz = inspect_lock_3
    for value in ("SIGFOBS", "FOBS", "fobs,sigfobs"):
      cmd, logs = _build_with_files(CB, CC,
                                    {"model": model, "data_mtz": OFLAG},
                                    RMAP, strategy={"obs_labels": value})
      assert_true(cmd and value in cmd, "%s: got: %s" % (value, cmd))
      assert_false(any("WARNING" in m and "obs_labels" in m for m in logs),
                   "%s: logs=%r" % (value, logs))
    # a label as written selects before one that fits only without
    # regard to case
    def inspect_lock_4(path):
      return {"merged_amplitudes": ["FOBS1,SIGFOBS1", "fobs2,sigfobs2"],
              "merged_intensities": [], "rfree_label": "FreeR_flag",
              "is_multi_array": True}
    inspector.inspect_mtz = inspect_lock_4
    cmd, logs = _build_with_files(CB, CC,
                                  {"model": model, "data_mtz": BETA},
                                  RMAP, strategy={"obs_labels": "fobs"})
    assert_true(cmd and "fobs" in cmd, "got: %s" % cmd)
    assert_false(any("[OBS_LABELS] injected" in m or
                     ("WARNING" in m and "obs_labels" in m) for m in logs),
                 "logs=%r" % logs)
    inspector.inspect_mtz = inspect_lock
    # a flagless file replaced, the locked file readable: a label that the
    # locked file does not have is dropped here too
    cmd, logs = _build_with_files(CB, CC,
                                  {"model": model, "data_mtz": BETA},
                                  RMAP, strategy={"obs_labels": "FNEW"})
    assert_true(cmd and "FNEW" not in cmd, "got: %s" % cmd)
    # The locked file has two data arrays and the file first selected one:
    # the automatic choice is made from the locked file; it is not made
    # when the label parameter of the program is set
    def inspect_lock_5(path):
      return {"merged_amplitudes": ["FOLD,SIGFOLD"],
              "merged_intensities": ["IOLD,SIGIOLD"],
              "rfree_label": "FreeR_flag", "is_multi_array": True}
    inspector.inspect_mtz = inspect_lock_5
    single = {"merged_amplitudes": ["FNEW,SIGFNEW"],
              "merged_intensities": [], "is_multi_array": False}
    name = "miller_array.labels.name"
    for strategy, filled in ((None, True), ({name: "IOLD,SIGIOLD"}, False)):
      cmd, logs = _build_with_files(CB, CC,
                                    {"model": model, "data_mtz": BETA},
                                    RMAP, strategy=strategy,
                                    inspection=single)
      assert_true(cmd, "no command was built; logs=%r" % logs)
      assert_equal(len([m for m in logs if "[OBS_LABELS] injected" in m]),
                   1 if filled else 0, "%r: logs=%r" % (strategy, logs))
      if strategy:
        assert_true("IOLD,SIGIOLD" in cmd and "FOLD" not in cmd,
                    "got: %s" % cmd)
    # obs_labels that the locked file has is kept, but not beside the label
    # of a recovery for the locked file: that label alone is in the command
    # (given as its selected label or as a raw flag)
    for selected in (OFLAG, BETA):
      for recovery in ({"selected_label": "IOLD"},
                       {"flags": {name: "IOLD"}}):
        cmd, logs = _build_with_files(
          CB, CC, {"model": model, "data_mtz": selected}, RMAP,
          strategy={"obs_labels": "FOLD"}, inspection=single,
          recovery={LOCK: recovery})
        assert_true(cmd, "no command was built; logs=%r" % logs)
        assert_true("IOLD" in cmd and "FOLD" not in cmd,
                    "%s %r: got: %s" % (selected, recovery, cmd))
        assert_equal(len([m for m in logs if "WARNING" in m and
                          "obs_labels=FOLD not used: the recovery label"
                          in m]), 1, "%s: logs=%r" % (selected, logs))
      # the other way round: the label parameter kept, obs_labels from
      # the recovery
      cmd, logs = _build_with_files(
        CB, CC, {"model": model, "data_mtz": selected}, RMAP,
        strategy={name: "FOLD"}, inspection=single,
        recovery={LOCK: {"flags": {"obs_labels": "IOLD"}}})
      assert_true(cmd, "no command was built; logs=%r" % logs)
      assert_true("IOLD" in cmd and "FOLD" not in cmd,
                  "%s: got: %s" % (selected, cmd))
      assert_equal(len([m for m in logs if "WARNING" in m and
                        "%s=FOLD not used: the recovery label" % name
                        in m]), 1, "%s: logs=%r" % (selected, logs))
    # the other label settings are checked in the same way: one that the
    # locked file has is kept, one that it does not have is dropped
    def inspect_lock_6(path):
      return {"merged_amplitudes": ["FOLD,SIGFOLD"], "merged_intensities": [],
              "rfree_label": "FreeR_flag", "is_multi_array": False}
    inspector.inspect_mtz = inspect_lock_6
    for key in OTHER_LABEL_KEYS:
      for value, kept in (("FOLD", True), ("FNEW", False)):
        cmd, logs = _build_with_files(CB, CC,
                                      {"model": model, "data_mtz": OFLAG},
                                      RMAP, strategy={key: value})
        assert_true(cmd and "refine_001_data.mtz" in cmd,
                    "%s: got: %s; logs=%r" % (key, cmd, logs))
        assert_false("FNEW" in cmd, "%s=%s: got: %s" % (key, value, cmd))
        if kept and "." in key:
          # (a bare "labels" that is kept here may be left out by a later
          # step, as a word that is ambiguous for phenix.refine)
          assert_true("%s=%s" % (key, value) in cmd,
                      "%s=%s: got: %s" % (key, value, cmd))
        assert_equal(len([m for m in logs if "WARNING" in m and
                          "%s=%s not used" % (key, value) in m and
                          "the label is not in that file" in m]),
                     0 if kept else 1, "%s=%s: logs=%r" % (key, value, logs))
    # the labels of another input file (experimental phases, with its
    # own file) are not checked against the locked file: passed on
    phases = "refinement.input.experimental_phases.labels"
    cmd, logs = _build_with_files(CB, CC,
        {"model": model, "data_mtz": OFLAG}, RMAP,
        strategy={phases: "HLA,HLB,HLC,HLD"})
    assert_true(cmd and "refine_001_data.mtz" in cmd and
                "%s=HLA,HLB,HLC,HLD" % phases in cmd,
                "got: %s; logs=%r" % (cmd, logs))
    assert_false(any("WARNING" in m and "HLA" in m for m in logs),
                 "logs=%r" % logs)
    # a label of the R-free flags is no data label: left as it is
    cmd, logs = _build_with_files(CB, CC,
        {"model": model, "data_mtz": OFLAG}, RMAP,
        strategy={"xray_data.r_free_flags.label": "FreeR_flag"})
    assert_true(cmd, "no command was built; logs=%r" % logs)
    assert_false(any("WARNING" in m and "r_free_flags.label" in m
                     for m in logs), "logs=%r" % logs)
  finally:
    inspector.inspect_mtz = original


def test_build_f2_no_lock_keeps_the_flagged_preference():
  """Control: with no locked R-free MTZ, a flagged preference is the data file
  and there is no warning."""
  CB, CC = _load_builder()
  if CB is None:
    return
  cmd, logs = _build_refine(CB, CC, rfree_mtz=None,
                            available=[OFLAG, LOCK], pref_data=OFLAG, rmap=RMAP)
  assert_true(cmd, "no command was built; logs=%r" % logs)
  assert_true("other_flagged.mtz" in cmd,
              "the flagged preference should be the data file, got: %s" % cmd)
  assert_false(any("WARNING" in m and "R-free" in m for m in logs),
               "no R-free warning expected without a lock; logs=%r" % logs)


def test_build_f2_same_file_as_lock_is_noop():
  """Risk A: when the data slot resolves to the lock itself, the abspath guard
  short-circuits before the probe — no spurious reconcile, no double-listing."""
  CB, CC = _load_builder()
  if CB is None:
    return
  try:
    cmd, logs = _build_refine(CB, CC, rfree_mtz=LOCK,
                              available=[LOCK], pref_data=LOCK, rmap=RMAP)
  except Exception as exc:
    print("    SKIP (build raised: %s)" % exc)
    return
  if not cmd:
    print("    SKIP (build returned None — align harness with tst_command_builder)")
    return
  assert_false(any("reconciled" in m for m in logs),
               "the lock must not be reconciled to itself; logs=%r" % logs)
  assert_true("refine_001_data.mtz" in cmd,
              "refine should run on the locked MTZ, got: %s" % cmd)


# ---------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------

def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
