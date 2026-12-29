"""
The data array of a file with several is chosen before the first run.

For a data file with several equally suitable arrays of observations,
phenix.xtriage stops ("Multiple equally suitable arrays of observed
xray data found") and the client's recovery then chooses an array and
stores the choice for the programs that follow.  The same choice is
made before the run: mtz_inspector.ambiguous_data_message asks iotbx
what phenix.xtriage asks it, and ErrorAnalyzer.choose_before_run gives
the answer to the recovery's own code.

Run with: python tests/tst_data_array_choice_before_run.py
"""

import os
import shutil
import sys
import tempfile

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# The agent modules import each other as libtbx.langchain.agent.<name>:
# make those names load from this tree.  The real libtbx is kept when it
# is there.
if 'libtbx.langchain' not in sys.modules:
  import types
  _base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
  try:
    import libtbx
  except ImportError:
    libtbx = types.ModuleType('libtbx')
    libtbx.__path__ = [_base_dir]
    sys.modules['libtbx'] = libtbx
  libtbx.langchain = types.ModuleType('libtbx.langchain')
  libtbx.langchain.__path__ = [_base_dir]
  libtbx.langchain.agent = types.ModuleType('libtbx.langchain.agent')
  libtbx.langchain.agent.__path__ = [os.path.join(_base_dir, 'agent')]
  libtbx.langchain.knowledge = types.ModuleType('libtbx.langchain.knowledge')
  libtbx.langchain.knowledge.__path__ = [os.path.join(_base_dir, 'knowledge')]
  sys.modules['libtbx.langchain'] = libtbx.langchain
  sys.modules['libtbx.langchain.agent'] = libtbx.langchain.agent
  sys.modules['libtbx.langchain.knowledge'] = libtbx.langchain.knowledge

import knowledge.yaml_loader
if 'libtbx.langchain.knowledge.yaml_loader' not in sys.modules:
  sys.modules['libtbx.langchain.knowledge.yaml_loader'] = knowledge.yaml_loader

from tests.tst_utils import assert_equal, assert_true

# Imported here, not inside a try: a failed import must fail the test.
from agent import error_analyzer
from agent import mtz_inspector

XTRIAGE = "phenix.xtriage"
PARAMETER = "scaling.input.xray_data.obs_labels"
TIE = "Multiple equally suitable arrays of observed xray data found."
ANOMALOUS = "I(+),SIGI(+),I(-),SIGI(-)"
MERGED = "IMEAN,SIGIMEAN"


def _have_cctbx():
  try:
    import cctbx.miller  # noqa: F401 (the files need cctbx)
    import iotbx.reflection_file_utils  # noqa: F401
  except ImportError:
    return False
  return True


def _array(anomalous, d_min, amplitudes=False, sigmas=True, value=100.0):
  from cctbx import crystal, miller
  from cctbx.array_family import flex
  symmetry = crystal.symmetry(unit_cell=(60, 70, 80, 90, 90, 90),
                              space_group_symbol="P212121")
  indices = miller.build_set(symmetry, anomalous_flag=anomalous,
                             d_min=d_min)
  n = indices.size()
  array = miller.array(indices, flex.double(n, value),
                       flex.double(n, 2.0) if sigmas else None)
  if amplitudes:
    return array.set_observation_type_xray_amplitude()
  return array.set_observation_type_xray_intensity()


def _write(path, parts):
  dataset = None
  for array, root in parts:
    if dataset is None:
      dataset = array.as_mtz_dataset(column_root_label=root)
    else:
      dataset.add_miller_array(array, column_root_label=root)
  dataset.mtz_object().write(path)
  return path


class _Files(object):
  """Data files of the kinds the tests need, in a folder of their own."""

  def __init__(self):
    self.folder = tempfile.mkdtemp()
    name = lambda base: os.path.join(self.folder, base)
    # merged and anomalous intensities to the same resolution
    self.tie = _write(name("tie.mtz"), [
      (_array(False, 3.0), "IMEAN"), (_array(True, 3.0), "I")])
    # anomalous intensities to a lower resolution than the merged ones
    self.lower = _write(name("lower.mtz"), [
      (_array(False, 2.5), "IMEAN"), (_array(True, 4.5), "I")])
    # calculated amplitudes before measured ones: no tie for iotbx
    self.calculated = _write(name("calculated.mtz"), [
      (_array(False, 3.0, amplitudes=True, sigmas=False), "FC"),
      (_array(False, 3.0, amplitudes=True), "FP")])
    self.one = _write(name("one.mtz"), [(_array(False, 3.0), "IMEAN")])
    # a second array of intensities that are all zero: no tie for iotbx
    self.zeros = _write(name("zeros.mtz"), [
      (_array(False, 3.0), "IMEAN"), (_array(False, 3.0, value=0.0), "IZERO")])
    self.no_mtz = name("text.mtz")
    with open(self.no_mtz, "w", encoding="utf-8") as f:
      f.write("not a reflection file\n")
    self.missing = name("missing.mtz")

  def remove(self):
    shutil.rmtree(self.folder, ignore_errors=True)


class _Session(object):
  """The parts of the client's session the choice uses."""

  def __init__(self, **data):
    self.data = dict(data)

  def save(self):
    pass

  def get_recovery_strategy(self, file_path):
    return self.data.get("recovery_strategies", {}).get(file_path)

  def set_recovery_strategy(self, file_path, flags, program, reason,
                            selected_label="", selected_label_pair=""):
    self.data.setdefault("recovery_strategies", {})[file_path] = {
      "flags": flags, "program_scope": [], "reason": reason,
      "selected_label": selected_label,
      "selected_label_pair": selected_label_pair}
    self.save()


def _xtriage_stop(path):
  """What phenix.xtriage itself writes when it stops on path; None if
  it reads the file, or if mmtbx is not there.  The file is named by
  its parameter: given alone, a file the test wrote was read as a
  parameter file on one platform."""
  try:
    from mmtbx.scaling import xtriage
    from libtbx.utils import Sorry
    from io import StringIO
  except ImportError:
    return None
  # (the list of choices goes to the error stream: both are caught, as
  # the log of a command has both)
  out = StringIO()
  here = os.getcwd()
  error_stream = sys.stderr
  work = tempfile.mkdtemp()
  os.chdir(work)
  sys.stderr = out
  try:
    xtriage.run(args=["scaling.input.xray_data.file_name=%s" % path],
                out=out)
  except Sorry as e:
    return out.getvalue() + "\nSorry: %s\n" % e
  finally:
    sys.stderr = error_stream
    os.chdir(here)
    shutil.rmtree(work, ignore_errors=True)
  return None


def test_a_message_only_where_iotbx_finds_a_tie():
  """The message is iotbx's own, with the list of choices and the name
  of the parameter; there is none for a file iotbx reads without help
  (one array, or calculated amplitudes beside measured ones), for a
  file that is no MTZ file and for one that is not there."""
  print("Test: a_message_only_where_iotbx_finds_a_tie")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  try:
    for path in (files.tie, files.lower):
      message = mtz_inspector.ambiguous_data_message(path, PARAMETER)
      assert_true(message and TIE in message, message)
      assert_true("Possible choices:" in message, message)
      for labels in (MERGED, ANOMALOUS):
        assert_true("%s:%s" % (path, labels) in message, message)
      assert_true("Please use %s\nto specify" % PARAMETER in message,
                  message)
    for path in (files.calculated, files.one, files.zeros, files.no_mtz,
                 files.missing, None, ""):
      assert_equal(mtz_inspector.ambiguous_data_message(path, PARAMETER),
                   None)
  finally:
    files.remove()
  print("  PASSED")


def test_the_message_names_the_choices_xtriage_names():
  """phenix.xtriage stops on the files the message is made for, with
  the same list of choices, and reads the others."""
  print("Test: the_message_names_the_choices_xtriage_names")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  try:
    from mmtbx.scaling import xtriage  # noqa: F401
  except ImportError:
    print("  SKIPPED (mmtbx unavailable)")
    return
  files = _Files()
  try:
    def choices(text):
      lines = text.split("\n")
      start = lines.index("Possible choices:")
      found = []
      for line in lines[start + 1:]:
        if not line.strip():
          break
        found.append(line.strip())
      return found
    for path in (files.tie, files.lower):
      stop = _xtriage_stop(path)
      assert_true(stop and TIE in stop and "Possible choices:" in stop)
      message = mtz_inspector.ambiguous_data_message(path, PARAMETER)
      assert_equal(choices(message), choices(stop))
    for path in (files.calculated, files.one, files.zeros):
      assert_equal(_xtriage_stop(path), None)
  finally:
    files.remove()
  print("  PASSED")


def test_the_choice_is_the_one_of_the_recovery():
  """choose_before_run returns what analyze returns for the text of
  the stop: the anomalous array for xtriage where it goes as far as
  the merged one, the merged array where it does not, and the label
  stored for the programs that follow.  No choice where there is no
  tie."""
  print("Test: the_choice_is_the_one_of_the_recovery")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  try:
    analyzer = error_analyzer.ErrorAnalyzer()
    context = {"project_advice": "Solve the structure by molecular "
               "replacement.", "history": [], "experiment_type": "xray"}
    for path, for_xtriage in ((files.tie, "I(+)"), (files.lower, "IMEAN")):
      early = analyzer.choose_before_run(path, context)
      assert_true(early is not None, path)
      assert_equal(early.error_type, "ambiguous_data_labels")
      assert_equal(early.affected_file, path)
      assert_equal(early.flags[PARAMETER], for_xtriage)
      assert_equal(early.selected_label, "IMEAN")
      assert_equal(early.selected_label_pair, MERGED)
      stop = _xtriage_stop(path)
      if stop is not None:
        late = analyzer.analyze(log_text=stop, program=XTRIAGE,
                                context=context, session=None,
                                full_log=stop)
        for name in ("error_type", "affected_file", "flags", "reason",
                     "retry_program", "selected_choice", "all_choices",
                     "selected_label", "selected_label_pair",
                     "strip_flags"):
          assert_equal(getattr(early, name), getattr(late, name))
    for path in (files.calculated, files.one, files.no_mtz, files.missing):
      assert_equal(analyzer.choose_before_run(path, context), None)
  finally:
    files.remove()
  print("  PASSED")


def test_the_choice_is_stored_for_the_one_data_file():
  """choose_data_arrays_before_run stores the recovery for the data
  file of a session that has one, as the client stores it after a
  stop, under the file's full path, and returns it.  It is not counted
  as a recovery attempt and no retry is forced."""
  print("Test: the_choice_is_stored_for_the_one_data_file")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  here = os.getcwd()
  try:
    session = _Session()
    given = [os.path.join(files.folder, "model.pdb"), None, files.tie,
             os.path.join(files.folder, "seq.fa")]
    stored = error_analyzer.choose_data_arrays_before_run(
      session, given, context={"project_advice": "", "history": []})
    assert_equal([recovery.affected_file for recovery in stored],
                 [files.tie])
    assert_equal(list(session.data["recovery_strategies"]), [files.tie])
    kept = session.data["recovery_strategies"][files.tie]
    assert_equal(kept["flags"][PARAMETER], "I(+)")
    assert_equal(kept["selected_label"], "IMEAN")
    assert_equal(kept["selected_label_pair"], MERGED)
    assert_equal(kept["program_scope"], [])
    assert_true("force_retry_program" not in session.data)
    assert_true("recovery_attempts" not in session.data, session.data)
    # a second call: the stored recovery is left as it is
    kept["reason"] = "kept"
    assert_equal(error_analyzer.choose_data_arrays_before_run(
      session, [files.tie]), [])
    assert_equal(session.data["recovery_strategies"][files.tie]["reason"],
                 "kept")
    # a relative path, and the file named twice: one file, full path
    os.chdir(files.folder)
    session = _Session()
    stored = error_analyzer.choose_data_arrays_before_run(
      session, ["lower.mtz", os.path.join(".", "lower.mtz")])
    full = os.path.abspath("lower.mtz")
    assert_equal([recovery.affected_file for recovery in stored], [full])
    assert_equal(list(session.data["recovery_strategies"]), [full])
    assert_equal(
      session.data["recovery_strategies"][full]["flags"][PARAMETER],
      "IMEAN")
  finally:
    os.chdir(here)
    files.remove()
  print("  PASSED")


def test_no_choice_where_the_session_is_not_the_plain_case():
  """Nothing is stored for a session with two data files (a stored
  choice would make the agent prefer one of them), with a data label
  among the directives (the stored choice would replace it), without a
  tie, without files or without a session."""
  print("Test: no_choice_where_the_session_is_not_the_plain_case")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  try:
    choose = error_analyzer.choose_data_arrays_before_run
    for given in ([files.tie, files.one], [files.tie, files.lower],
                  [files.tie, files.no_mtz], [files.one],
                  [files.calculated], [files.no_mtz], [files.missing],
                  [], None):
      session = _Session()
      assert_equal(choose(session, given), [])
      assert_true("recovery_strategies" not in session.data, given)
    for settings in ({"default": {"obs_labels": "IMEAN"}},
                     {"phenix.xtriage": {
                       "scaling.input.xray_data.obs_labels": "IMEAN"}},
                     {"phenix.refine": {"xray_data.labels": "IMEAN"}},
                     {"phenix.phaser": {"phaser.hklin.labin": "IMEAN"}}):
      session = _Session(directives={"program_settings": settings})
      assert_equal(choose(session, [files.tie]), [])
      assert_true("recovery_strategies" not in session.data, settings)
    # a directive that sets no data label does not prevent the choice
    session = _Session(directives={
      "program_settings": {"phenix.refine": {"resolution": 2.5}},
      "stop_conditions": {"after_program": "phenix.refine"}})
    assert_equal(len(choose(session, [files.tie])), 1)
    assert_equal(choose(None, [files.tie]), [])
  finally:
    files.remove()
  print("  PASSED")


def test_the_users_request_reaches_the_choice():
  """The label stored for the other programs is the anomalous one when
  the user asks for experimental phasing, in the context or in the
  session's own record of the request, as after a stop."""
  print("Test: the_users_request_reaches_the_choice")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  try:
    choose = error_analyzer.choose_data_arrays_before_run
    sad = "Solve the structure by SAD phasing with the selenium sites."
    mr = "Solve the structure by molecular replacement."
    for session, context, label in (
        (_Session(), {"project_advice": sad}, "I(+)"),
        (_Session(raw_advice=sad), {"project_advice": mr}, "I(+)"),
        (_Session(raw_advice=mr), {"project_advice": mr}, "IMEAN"),
        (_Session(), None, "IMEAN")):
      stored = choose(session, [files.tie], context=context)
      assert_equal([recovery.selected_label for recovery in stored],
                   [label])
      assert_equal(
        session.data["recovery_strategies"][files.tie]["selected_label"],
        label)
  finally:
    files.remove()
  print("  PASSED")


def test_the_notice_names_the_label_of_every_program():
  """The lines the client prints give the labels of the programs that
  get their own and the label the other programs get."""
  print("Test: the_notice_names_the_label_of_every_program")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  try:
    stored = error_analyzer.choose_data_arrays_before_run(
      _Session(), [files.tie])
    text = "\n".join(error_analyzer.early_choice_notice(stored[0]))
    assert_true("tie.mtz" in text, text)
    assert_true('%s="I(+)"' % PARAMETER in text, text)
    assert_true('Other programs: "%s"' % MERGED in text, text)
  finally:
    files.remove()
  print("  PASSED")


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
