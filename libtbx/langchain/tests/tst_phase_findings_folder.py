"""The ten audit tests that write a findings file (tst_phaseN_*.py, N = 0
to 9) write it to a folder "findings" under the current working directory
at the time of writing, not to a fixed place in the source tree: run from
a scratch folder, a test run leaves the source tree as it was, and the
source tree of an installation can be read-only. Run from libtbx/langchain
itself, the folder is libtbx/langchain/findings, which .gitignore there
names.

Run with: python tests/tst_phase_findings_folder.py
"""

import glob
import os
import re
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
LANGCHAIN_DIR = os.path.dirname(TESTS_DIR)
SOURCE_FINDINGS = os.path.join(LANGCHAIN_DIR, "findings")


def _audit_tests():
  return sorted(glob.glob(os.path.join(TESTS_DIR, "tst_phase[0-9]_*.py")))


def _source_findings_state():
  """Names, sizes and modification times of the files in the source
  tree's findings folder (None if there is no such folder)."""
  if not os.path.isdir(SOURCE_FINDINGS):
    return None
  state = {}
  for name in sorted(os.listdir(SOURCE_FINDINGS)):
    info = os.stat(os.path.join(SOURCE_FINDINGS, name))
    state[name] = (info.st_size, info.st_mtime)
  return state


def _tracked_by_git():
  """True if git tracks this test file: these sources are then a git
  checkout (a .git folder above an installed copy does not make one)."""
  from libtbx import easy_run
  try:
    done = easy_run.fully_buffered(
      ["git", "ls-files", "--error-unmatch", os.path.basename(__file__)],
      cwd=TESTS_DIR, use_shell_in_subprocess=False)
  except OSError:  # no git program
    return False
  return done.return_code == 0


def _run(arguments, cwd):
  """Run a command in the folder cwd; return its exit status and the
  last lines of its output."""
  from libtbx import easy_run
  print("  " + " ".join(arguments))
  done = easy_run.fully_buffered(
    arguments, cwd=cwd, join_stdout_stderr=True,
    use_shell_in_subprocess=False)
  return done.return_code, "\n".join(done.stdout_lines[-40:])


def test_findings_folder_is_named_when_writing():
  """Each audit test that names a findings folder names it from the
  current working directory inside a function (so at the time of
  writing, not when the module is imported), and names it only once."""
  print("Test: findings_folder_is_named_when_writing")
  writers = 0
  for path in _audit_tests():
    with open(path, encoding="utf-8") as f:
      text = f.read()
    if not re.search(r"""['"]findings['"]""", text):
      continue
    writers += 1
    name = os.path.basename(path)
    named = re.findall(r"""^.*['"]findings['"].*$""", text, re.MULTILINE)
    assert len(named) == 1, (name, named)
    assert named[0].startswith("    "), (name, named)
    assert "os.path.join(os.getcwd(), 'findings')" in named[0], (name, named)
    assert not re.search(r"^FINDINGS_DIR\b", text, re.MULTILINE), name
  assert writers == 10, writers
  print("  PASSED")


def test_findings_folder_in_the_source_tree_is_ignored():
  """Run from libtbx/langchain, the tests write libtbx/langchain/findings:
  the .gitignore of that folder names it."""
  print("Test: findings_folder_in_the_source_tree_is_ignored")
  path = os.path.join(LANGCHAIN_DIR, ".gitignore")
  if not os.path.isfile(path):
    assert not _tracked_by_git(), path
    print("  SKIPPED (sources not tracked by git)")
    return
  with open(path, encoding="utf-8") as f:
    lines = [line.strip() for line in f]
  assert "/findings/" in lines, lines
  print("  PASSED")


def test_static_audit_writes_in_the_run_folder():
  """tst_phase0_static_audit, run in another folder, succeeds, writes its
  file there and changes nothing in the source tree's findings folder."""
  print("Test: static_audit_writes_in_the_run_folder")
  before = _source_findings_state()
  work_dir = tempfile.mkdtemp(prefix="tst_phase_findings_")
  try:
    script = os.path.join(TESTS_DIR, "tst_phase0_static_audit.py")
    result = _run([sys.executable, script], work_dir)
    assert result[0] == 0, result
    written = os.path.join(work_dir, "findings", "phase_0_static_audit.yaml")
    assert os.path.isfile(written), result
    assert os.listdir(os.path.join(work_dir, "findings")) == [
      "phase_0_static_audit.yaml"]
  finally:
    shutil.rmtree(work_dir, ignore_errors=True)
  assert _source_findings_state() == before, (
    before, _source_findings_state())
  print("  PASSED")


def test_folder_is_the_one_current_when_writing():
  """A module imported in one folder and run after a change to another
  writes in the second."""
  print("Test: folder_is_the_one_current_when_writing")
  first = tempfile.mkdtemp(prefix="tst_phase_findings_a_")
  second = tempfile.mkdtemp(prefix="tst_phase_findings_b_")
  try:
    script = os.path.join(first, "import_then_change_folder.py")
    with open(script, "w", encoding="utf-8") as f:
      f.write(
        "import os, sys\n"
        "sys.path.insert(0, %r)\n"
        "import tests.tst_phase0_static_audit as m\n"
        "os.chdir(%r)\n"
        "m.run_all_tests()\n" % (LANGCHAIN_DIR, second))
    result = _run([sys.executable, script], first)
    assert result[0] == 0, result
    assert os.path.isfile(os.path.join(
      second, "findings", "phase_0_static_audit.yaml")), result
    assert not os.path.exists(os.path.join(first, "findings")), result
  finally:
    shutil.rmtree(first, ignore_errors=True)
    shutil.rmtree(second, ignore_errors=True)
  print("  PASSED")


def run_all_tests():
  test_findings_folder_is_named_when_writing()
  test_findings_folder_in_the_source_tree_is_ignored()
  test_static_audit_writes_in_the_run_folder()
  test_folder_is_the_one_current_when_writing()
  print("OK")


if __name__ == "__main__":
  run_all_tests()
