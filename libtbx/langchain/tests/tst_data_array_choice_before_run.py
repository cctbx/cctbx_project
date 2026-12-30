"""
The data array of a file with several is chosen before xtriage runs.

For a data file with several equally suitable arrays of observations,
phenix.xtriage stops ("Multiple equally suitable arrays of observed
xray data found") and the client's recovery then chooses an array and
stores the choice for the programs that follow.  The same choice is
made when a phenix.xtriage command of the form the agent builds (the
data file and nothing that selects data) is about to run on such a
file: mtz_inspector.ambiguous_data_message asks iotbx
what phenix.xtriage asks it, ErrorAnalyzer.choose_before_run gives the
answer to the recovery's own code, and
error_analyzer.label_command_before_run adds the label to the command
and stores the recovery.

Run with: python tests/tst_data_array_choice_before_run.py
"""

import os
import re
import shlex
import shutil
import sys
import tempfile
from io import StringIO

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
    # two arrays of intensities that are all zero: no tie for iotbx,
    # which leaves an array of zeros out (it finds no data)
    self.zeros = _write(name("zeros.mtz"), [
      (_array(False, 3.0, value=0.0), "IZERO"),
      (_array(False, 3.0, value=0.0), "IZERO2")])
    # the tie, in a file without its symmetry records
    self.no_symmetry = name("nosym.mtz")
    with open(self.tie, "rb") as f:
      records = f.read()
    for key in (b"SYMINF", b"SYMM"):
      records = re.sub(re.escape(key) + b" [^\x00]{%d}" % (79 - len(key)),
                       b" " * 80, records)
    with open(self.no_symmetry, "wb") as f:
      f.write(records)
    self.sequence = name("seq.fa")
    with open(self.sequence, "w", encoding="utf-8") as f:
      f.write(">a\n" + "ACDEFGHIKLMNPQRSTVWY" * 5 + "\n")
    self.no_mtz = name("text.mtz")
    with open(self.no_mtz, "w", encoding="utf-8") as f:
      f.write("not a reflection file\n")
    self.missing = name("missing.mtz")

  def remove(self):
    shutil.rmtree(self.folder, ignore_errors=True)


def _session(files, **data):
  """The client's session, in a folder of its own, with data added."""
  from agent.session import AgentSession
  session = AgentSession(session_dir=tempfile.mkdtemp(dir=files.folder))
  session.data.update(data)
  return session


def _nothing_stored(session):
  return not session.data.get("recovery_strategies") \
    and not session.data.get("recovery_attempts")


def _xtriage_stop(path, more=()):
  """What phenix.xtriage itself writes when it stops on path (with the
  further arguments of more); None if it reads the file, or if mmtbx
  is not there.  The file is named by its parameter: given alone, a
  file the test wrote was read as a parameter file on one platform."""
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
    xtriage.run(args=["scaling.input.xray_data.file_name=%s" % path]
                + list(more), out=out)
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
  file that is no MTZ file, for one that is not there, and for a file
  without symmetry, on which phenix.xtriage stops before it selects
  the data."""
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
                 files.missing, files.no_symmetry, None, ""):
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
    for path in (files.calculated, files.one):
      assert_equal(_xtriage_stop(path), None)
    for path in (files.zeros, files.no_symmetry):
      stop = _xtriage_stop(path)
      assert_true(stop and TIE not in stop, stop)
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
      early = analyzer.choose_before_run(path, context, None)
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
      assert_equal(analyzer.choose_before_run(path, context, None), None)
  finally:
    files.remove()
  print("  PASSED")


def _command(*arguments):
  return " ".join((XTRIAGE,) + arguments)


def _label(command, session, context=None):
  """label_command_before_run with the words of the command as the
  client gives them (its _safe_shlex_split: on Windows the backslashes
  of a path are kept and the quotes around a word removed)."""
  try:
    if os.name == "nt":
      words = [word.strip('"').strip("'")
               for word in shlex.split(command, posix=False)]
    else:
      words = shlex.split(command)
  except ValueError:
    words = command.split()
  return error_analyzer.label_command_before_run(
    command, words, session, context)


def test_the_agents_xtriage_command_gets_the_label():
  """label_command_before_run adds the label of the recovery to a
  phenix.xtriage command of the form the agent builds that would stop,
  and stores the recovery in the client's session as the client stores
  it after the stop: under the path as phenix.xtriage reads it, counted
  as one recovery attempt, with no retry forced.  The commands of the
  agent's own builder (ProgramRegistry.build_command) are among them.
  phenix.xtriage reads the file with the added label."""
  print("Test: the_agents_xtriage_command_gets_the_label")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  try:
    from agent.program_registry import ProgramRegistry
    label = _label
    sequence = "scaling.input.asu_contents.sequence_file=%s" % files.sequence
    for path, for_xtriage in ((files.tie, "I(+)"), (files.lower, "IMEAN")):
      built = [
        ProgramRegistry().build_command(XTRIAGE, inputs) for inputs in (
          {"data_mtz": path},
          {"data_mtz": path, "sequence": files.sequence})]
      assert_equal(built, [_command(path), _command(path, sequence)])
      for command in built + [_command('"%s"' % path, sequence)]:
        session = _session(files)
        new_command, recovery = label(command, session, {"history": []})
        assert_equal(new_command,
                     "%s %s=%s" % (command, PARAMETER, for_xtriage))
        assert_equal(recovery.affected_file, path)
        assert_equal(list(session.data["recovery_strategies"]), [path])
        kept = session.get_recovery_strategy(path)
        assert_equal(kept["flags"][PARAMETER], for_xtriage)
        assert_equal(kept["selected_label"], "IMEAN")
        assert_equal(kept["selected_label_pair"], MERGED)
        assert_equal(kept["reason"], recovery.reason)
        assert_true(recovery.reason)
        assert_true(not session.data.get("force_retry_program"))
        assert_equal(session.data["recovery_attempts"][
          "ambiguous_data_labels"]["count"], 1)
        # the same command once more: the stored recovery is left alone
        kept["reason"] = "kept"
        assert_equal(label(command, session), (command, None))
        assert_equal(session.get_recovery_strategy(path)["reason"], "kept")
      # another spelling of the path: stored as phenix.xtriage reads
      # it, which is the path the stop names
      folder, name = os.path.split(path)
      session = _session(files)
      new_command, recovery = label(
        _command(os.path.join(folder, ".", name)), session)
      assert_equal(recovery.affected_file, path)
      assert_equal(list(session.data["recovery_strategies"]), [path])
      # the program itself: stops without the label, reads with it
      if _xtriage_stop(path) is not None:
        assert_equal(
          _xtriage_stop(path, ["%s=%s" % (PARAMETER, for_xtriage)]), None)
  finally:
    files.remove()
  print("  PASSED")


def test_any_other_command_is_left_as_it_is():
  """Nothing is added and nothing stored for a command of another
  program, and for a phenix.xtriage command that is not of the form
  the agent builds: anything that may select the data (a label under
  any name PHIL accepts, alone or after a file setting in one
  argument, even where a file has that whole name, a parameter file, a second reflection file, a file named
  by a parameter, a space group or unit cell), a path that is not
  absolute, a file that is no MTZ file, or one on which the program
  would not stop with the tie.  A path with a blank is left as well:
  the recovery cannot read its choices."""
  print("Test: any_other_command_is_left_as_it_is")
  if not _have_cctbx():
    print("  SKIPPED (cctbx unavailable)")
    return
  files = _Files()
  try:
    label = _label
    blank = os.path.join(files.folder, "my data")
    os.mkdir(blank)
    shutil.copy(files.tie, blank)
    sequence = "scaling.input.asu_contents.sequence_file=%s" % files.sequence
    # the tie under a name that is not an MTZ file's
    as_scalepack = os.path.join(files.folder, "tie.sca")
    shutil.copy(files.tie, as_scalepack)
    # a file whose own name holds a second setting
    with_semicolon = "%s;%s=IMEAN" % (files.sequence, PARAMETER)
    shutil.copy(files.sequence, with_semicolon)
    # the tie, and a sequence file, under paths with a character that
    # PHIL interprets: phenix.xtriage does not read these files
    in_phil = []
    for name in ("a$b", "a;b", "a{b", "a}b"):
      os.mkdir(os.path.join(files.folder, name))
      shutil.copy(files.tie, os.path.join(files.folder, name))
      in_phil.append(
        _command("'%s'" % os.path.join(files.folder, name, "tie.mtz")))
    with_dollar = os.path.join(files.folder, "s$q.fa")
    shutil.copy(files.sequence, with_dollar)
    in_phil.append(_command(
      files.tie, "'scaling.input.asu_contents.sequence_file=%s'" % with_dollar))
    # a path that is no file, though its shortened form is one
    try:
      os.makedirs(os.path.join(files.folder, "deep", "er"))
      os.symlink(os.path.join(files.folder, "deep", "er"),
                 os.path.join(files.folder, "link"))
      in_phil.append(_command(
        os.path.join(files.folder, "link", os.pardir, "tie.mtz")))
    except (OSError, NotImplementedError, AttributeError):
      pass
    def beside(name):
      path = os.path.join(files.folder, name)
      with open(path, "w", encoding="utf-8") as f:
        f.write("%s=IMEAN\n" % PARAMETER)
      return path
    file_name = "scaling.input.xray_data.file_name=%s"
    commands = [
      "phenix.refine %s model.pdb" % files.tie,
      "phenix.phaser %s model.pdb phaser.mode=MR_AUTO" % files.tie,
      "phenix.autosol autosol.data=%s" % files.tie,
      "phenix.xtriage_extra %s" % files.tie,
      _command(files.tie, "obs_labels=IMEAN"),
      _command(files.tie, "%s=IMEAN" % PARAMETER),
      _command(files.tie, '%s="I(+),SIGI(+),I(-),SIGI(-)"' % PARAMETER),
      _command(files.tie, "xray_data.obs_labels=IMEAN"),
      _command(files.tie, "obs=IMEAN"), _command(files.tie, "obs_label=IMEAN"),
      _command(files.tie, "--obs_labels=IMEAN"),
      _command(files.tie, "labels=IMEAN"),
      _command(files.tie, beside("p.eff")),
      _command(files.tie, beside("p.phil")),
      _command(file_name % files.tie),
      _command(file_name % files.tie, file_name % beside("other.ref")),
      _command(files.tie, files.lower),
      _command(files.tie, beside("peak.sca")),
      _command(files.tie, beside("peak.hkl")),
      _command(files.tie, "scaling.input.xray_data.space_group=P1"),
      _command(files.tie, "unit_cell=60,70,80,90,90,90"),
      _command(files.tie, "--verbose"),
      _command(files.tie, "'%s;%s=IMEAN'" % (sequence, PARAMETER)),
      _command(files.tie, sequence + ".missing"),
      _command(files.tie, "%s%s" % (
        "scaling.input.asu_contents.sequence_file=", with_semicolon)),
      _command('"%s"' % os.path.join(blank, "tie.mtz")),
      _command(files.one), _command(files.calculated), _command(files.zeros),
      _command(files.no_mtz), _command(files.missing), _command(),
      _command(files.no_symmetry),
      _command(files.tie, '"unbalanced'),
      ""] + in_phil
    for command in commands:
      session = _session(files)
      assert_equal(label(command, session), (command, None))
      assert_true(_nothing_stored(session), (command, session.data))
    # a relative path, from the folder of the file
    here = os.getcwd()
    os.chdir(files.folder)
    try:
      command = _command(os.path.basename(files.tie))
      session = _session(files)
      assert_equal(label(command, session), (command, None))
      assert_true(_nothing_stored(session), session.data)
    finally:
      os.chdir(here)
    # a name that is not an MTZ file's: the file is not opened
    # (the agent code takes the module by either of its two names)
    inspectors = [mtz_inspector]
    try:
      from libtbx.langchain.agent import mtz_inspector as by_full_name
      inspectors.append(by_full_name)
    except ImportError:
      pass
    probes = [module.ambiguous_data_message for module in inspectors]
    opened = []
    def recorded(*args, **kw):
      opened.append(args)
      return probes[0](*args, **kw)
    for module in inspectors:
      module.ambiguous_data_message = recorded
    try:
      session = _session(files)
      assert_equal(label(_command(as_scalepack), session),
                   (_command(as_scalepack), None))
      assert_true(_nothing_stored(session), session.data)
      assert_equal(opened, [])
      label(_command(files.tie), _session(files))
      assert_equal(len(opened), 1)
    finally:
      for module, probe in zip(inspectors, probes):
        module.ambiguous_data_message = probe
    # a session that has used up its recoveries of this kind
    session = _session(files, recovery_attempts={
      "ambiguous_data_labels": {"count": 3, "files_tried": {}}})
    printed, sys.stdout = sys.stdout, StringIO()
    try:
      result = label(_command(files.tie), session)
      text = sys.stdout.getvalue()
    finally:
      sys.stdout = printed
    assert_equal(result, (_command(files.tie), None))
    assert_true(not session.data.get("recovery_strategies"))
    # the warning is for the stop, which has not happened
    assert_true("RECOVERY LIMIT" not in text, text)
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
    sad = "Solve the structure by SAD phasing with the selenium sites."
    mr = "Solve the structure by molecular replacement."
    for session, context, stored_label in (
        (_session(files), {"project_advice": sad}, "I(+)"),
        (_session(files, raw_advice=sad), {"project_advice": mr}, "I(+)"),
        (_session(files, raw_advice=mr), {"project_advice": mr}, "IMEAN"),
        (_session(files), None, "IMEAN")):
      new_command, recovery = _label(_command(files.tie), session, context)
      assert_equal(recovery.selected_label, stored_label)
      assert_equal(
        session.get_recovery_strategy(files.tie)["selected_label"],
        stored_label)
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
    new_command, recovery = _label(_command(files.tie), _session(files))
    text = "\n".join(error_analyzer.early_choice_notice(recovery))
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
