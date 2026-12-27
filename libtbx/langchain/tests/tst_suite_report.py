"""
A skip is not a pass, and a test file that is not run is not a pass.

Tests of what the two runners say at their end:

- tests/tst_utils.py, run_tests_with_fail_fast: a test function that said
  SKIP is not counted as passed;
- tests/run_all_tests.py: the last lines of a suite run give the lines
  that said SKIP, file by file, and the test files in the folder that the
  run did not run; a full run with such a file fails.

Run with:  libtbx.python tests/tst_suite_report.py
"""

import io
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
  assert_equal, assert_in, assert_not_in, assert_true,
  run_tests_with_fail_fast)
from tests import tst_utils
from tests import run_all_tests as suite

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))


def _output_of(fn, *args, **kwargs):
  """What fn printed, the value it returned and the exception it raised.

  What it wrote to sys.stderr (the traceback of a test that is meant to
  fail) is not shown.
  """
  saved = sys.stdout, sys.stderr
  sys.stdout = captured = io.StringIO()
  sys.stderr = io.StringIO()
  result = error = None
  try:
    result = fn(*args, **kwargs)
  except Exception as e:
    error = e
  finally:
    sys.stdout, sys.stderr = saved
  return captured.getvalue(), result, error


def test_which_lines_say_skip():
  says = tst_utils.says_skip
  for line in (
      "  SKIP (ai_agent.py not found)",
      "SKIP \u2014 ai_agent.py source not found",
      "  SKIPPED (prompts not available)",
      "  (skip) ai_agent.py not found in this checkout",
      "    (skip)",
      "      SKIP: test_x (libtbx import path bypasses sandbox fakes)",
      "SKIPPING the corpus tests",
      "\u26a0\ufe0f  SKIP: corpus not present",
      "  - SKIPPED: No tutorials available",
      "SKIP"):
    assert_true(says(line), line)
  for line in (
      "",
      "  PASS: test_skip_programs",
      "\u2705 tst_skip_to_program PASSED (0.05s)",
      "  Skip to Program                \u2705 PASSED (0.05s)",
      "Skip conditions",
      "Skipped rebuild (correct \u2014 R-free < 0.28)",
      "Skipped stages: ['molecular_replacement']",
      "skip_programs = ['phenix.autobuild']",
      "SKIP_PROGRAMS = 3",
      "SKIPS",
      "*** 1 SKIPPED, and a skip is not a pass.",
      "13 passed, 0 failed, 2 skipped, 15 total",
      "Gate at model_rebuilding: skip (skip_if met)",
      "  NOT ALL RUN: test_x said: SKIP (no corpus)"):
    assert_true(not says(line), line)


def test_the_reader_passes_everything_on():
  target = io.StringIO()
  reader = tst_utils.SkipLines(target)
  reader.write("one\n  SK")
  reader.write("IP (first)\nplain")
  reader.writelines([" text\n", "(skip) second\n"])
  reader.write("SKIPPED (no end of line)")
  assert_equal(reader.lines, ["SKIP (first)", "(skip) second"])
  reader.end()
  assert_equal(reader.lines,
    ["SKIP (first)", "(skip) second", "SKIPPED (no end of line)"])
  reader.end()
  assert_equal(len(reader.lines), 3)
  # After the end, what is written is passed on and not read.
  reader.write("\nSKIP (after the end)\n")
  assert_equal(len(reader.lines), 3)
  assert_equal(target.getvalue(),
    "one\n  SKIP (first)\nplain text\n(skip) second\n"
    "SKIPPED (no end of line)\nSKIP (after the end)\n")
  # What a caller asks of the stream reaches the stream.
  assert_equal(reader.getvalue(), target.getvalue())
  lines = io.StringIO(u"a\nb\n")
  reader_of_lines = tst_utils.SkipLines(lines)
  assert_equal(next(reader_of_lines), "a\n")
  assert_equal(list(reader_of_lines), ["b\n"])
  with reader_of_lines as entered:
    # What is written to the result of "with" is still read.
    assert_true(entered is reader_of_lines)
    entered.write(u"SKIP (inside with)\n")
    assert_equal(lines.closed, False)
  assert_equal(lines.closed, True)
  assert_equal(reader_of_lines.lines, ["SKIP (inside with)"])
  reader.flush()
  assert_equal(reader.isatty(), False)
  # The value the stream's write returns is passed on.
  assert_equal(reader.write("abc"), 3)
  # Bytes given to a stream that takes them are passed on, not read.
  raw = io.BytesIO()
  reader = tst_utils.SkipLines(raw)
  reader.write(b"SKIP (bytes)\n")
  assert_equal(raw.getvalue(), b"SKIP (bytes)\n")
  assert_equal(reader.lines, [])
  # An object that was never set up says so, and does not ask for ever.
  empty = tst_utils.SkipLines.__new__(tst_utils.SkipLines)
  try:
    empty.encoding
  except AttributeError:
    pass
  else:
    raise AssertionError("no AttributeError")


def test_stdout_is_given_back():
  saved = sys.stdout
  try:
    sys.stdout = outer = io.StringIO()
    with tst_utils.reading_skip_lines() as said:
      assert_true(sys.stdout is said)
      print("  SKIP (one)")
    assert_true(sys.stdout is outer)
    assert_equal(said.lines, ["SKIP (one)"])
    assert_equal(outer.getvalue(), "  SKIP (one)\n")
    # A function that replaced sys.stdout and put back what it found.
    with tst_utils.reading_skip_lines() as said:
      found = sys.stdout
      sys.stdout = io.StringIO()
      print("SKIP (not through the reader)")
      sys.stdout = found
      print("SKIP (two)")
    assert_true(sys.stdout is outer)
    assert_equal(said.lines, ["SKIP (two)"])
    # A function that left another stream in place: it stays, as it
    # would without the reader.
    other = io.StringIO()
    with tst_utils.reading_skip_lines() as said:
      sys.stdout = other
    assert_true(sys.stdout is other)
    sys.stdout = outer
    # An exception passes through; the lines so far are kept, the last
    # one too, and sys.stdout is given back.
    raised = None
    try:
      with tst_utils.reading_skip_lines() as said:
        sys.stdout.write("SKIP (before the failure)")
        raise ValueError("the test failed")
    except ValueError as e:
      raised = e
    assert_true(raised is not None)
    assert_true(sys.stdout is outer)
    assert_equal(said.lines, ["SKIP (before the failure)"])
    # No sys.stdout at all: print() does nothing, as it did, and the
    # runner does not fail for it.
    sys.stdout = None
    with tst_utils.reading_skip_lines() as said:
      assert_true(sys.stdout is None)
      print("SKIP (nobody hears this)")
    assert_true(sys.stdout is None)
    assert_equal(said.lines, [])
    assert_equal(run_tests_with_fail_fast([_says_skip], verbose=False), True)
    assert_true(sys.stdout is None)
  finally:
    sys.stdout = saved


def _passes():
  pass


def _says_skip():
  print("  SKIP (no corpus)")


def _says_skip_twice():
  print("  (skip) first part")
  print("  SKIPPED (second part)")


def _fails():
  raise AssertionError("wrong value")


def _says_skip_and_fails():
  print("  SKIP (no corpus)")
  raise AssertionError("wrong value")


def test_a_test_that_said_skip_is_not_counted_as_passed():
  text, result, error = _output_of(run_tests_with_fail_fast,
    [_passes, _says_skip, _passes, _says_skip_twice])
  assert_true(error is None, repr(error))
  assert_equal(result, True)
  assert_equal(text,
    "  PASS: _passes\n"
    "  SKIP (no corpus)\n"
    "  NOT ALL RUN: _says_skip said: SKIP (no corpus)\n"
    "  PASS: _passes\n"
    "  (skip) first part\n"
    "  SKIPPED (second part)\n"
    "  NOT ALL RUN: _says_skip_twice said: (skip) first part\n"
    "\n2 passed, 0 failed, 2 not all run (they said SKIP)\n")
  # Without a skip the output is what it was before.
  text, result, error = _output_of(run_tests_with_fail_fast,
    [_passes, _passes])
  assert_equal(text, "  PASS: _passes\n  PASS: _passes\n\n2 passed, 0 failed\n")
  assert_equal(result, True)
  # Not verbose: the last line only, and the test's own lines.
  text, result, error = _output_of(run_tests_with_fail_fast,
    [_passes, _says_skip], verbose=False)
  assert_equal(text,
    "  SKIP (no corpus)\n"
    "\n1 passed, 0 failed, 1 not all run (they said SKIP)\n")
  # A failure is a failure, with or without a skip line, and stops the run.
  for failing in (_fails, _says_skip_and_fails):
    text, result, error = _output_of(run_tests_with_fail_fast,
      [_says_skip, failing, _passes])
    assert_true(isinstance(error, AssertionError), repr(error))
    assert_in("First failure: %s" % failing.__name__, str(error))
    assert_in("\n0 passed, 1 failed, 1 not all run (they said SKIP)\n", text)
    assert_not_in("PASS: _passes", text)
    assert_not_in("NOT ALL RUN: %s" % failing.__name__, text)


def _a_file_with_its_own_loop():
  print("  SKIP (ai_agent.py not found)")
  print("  PASS: test_one")
  print("  (skip) fixture not found")
  return True


def _a_file_that_uses_the_shared_runner():
  return run_tests_with_fail_fast([_passes, _says_skip], verbose=True)


def _a_file_that_fails():
  print("SKIPPED (set X to enable)")
  return False


def test_the_suite_runner_keeps_the_skip_lines_of_each_file():
  saved = dict(suite.SKIP_LINES)
  suite.SKIP_LINES.clear()
  try:
    text, result, error = _output_of(suite.run_test_module,
      "tst_own_loop", _a_file_with_its_own_loop)
    assert_true(error is None, repr(error))
    assert_equal(result[0], True)
    assert_in("\u2705 tst_own_loop PASSED", text)
    assert_equal(suite.SKIP_LINES, {"tst_own_loop": [
      "SKIP (ai_agent.py not found)", "(skip) fixture not found"]})
    # What the shared runner says about a skip is not a second skip.
    text, result, error = _output_of(suite.run_test_module,
      "tst_shared", _a_file_that_uses_the_shared_runner)
    assert_equal(result[0], True)
    assert_in("NOT ALL RUN: _says_skip", text)
    assert_equal(suite.SKIP_LINES["tst_shared"], ["SKIP (no corpus)"])
    # A stream the file kept writes on, and adds nothing to the file's lines.
    kept = []
    def _keeps_its_stream():
      kept.append(sys.stdout)
      print("SKIP (while it runs)")
    text, result, error = _output_of(suite.run_test_module,
      "tst_keeps", _keeps_its_stream)
    saved_stdout = sys.stdout
    sys.stdout = later = io.StringIO()
    try:
      kept[0].write("SKIP (later)\n")
    finally:
      sys.stdout = saved_stdout
    assert_equal(suite.SKIP_LINES["tst_keeps"], ["SKIP (while it runs)"])
    # A file with no skip line has none, also when it had some before.
    text, result, error = _output_of(suite.run_test_module,
      "tst_plain", _passes)
    assert_equal(result[0], True)
    assert_equal(suite.SKIP_LINES["tst_plain"], [])
    text, result, error = _output_of(suite.run_test_module,
      "tst_own_loop", _passes)
    assert_equal(suite.SKIP_LINES["tst_own_loop"], [])
    # A file that fails still fails, and its lines are kept.
    text, result, error = _output_of(suite.run_test_module,
      "tst_fails", _a_file_that_fails)
    assert_equal(result[0], False)
    assert_equal(suite.SKIP_LINES["tst_fails"], ["SKIPPED (set X to enable)"])
    text, result, error = _output_of(suite.run_test_module,
      "tst_raises", _says_skip_and_fails)
    assert_equal(result[0], False)
    assert_equal(suite.SKIP_LINES["tst_raises"], ["SKIP (no corpus)"])
  finally:
    suite.SKIP_LINES.clear()
    suite.SKIP_LINES.update(saved)


RESULTS = [
  ("API Schema", "tst_api_schema", True, 1.0),
  ("Own loop", "tst_own_loop", True, 0.25),
  ("Shared", "tst_shared", True, 0.25),
]


def test_the_last_lines_of_a_suite_run():
  skips = {"tst_own_loop": ["SKIP (a)"],
           "tst_shared": ["SKIP (b)", "(skip) c"],
           "tst_api_schema": []}
  lines, code = suite.summary(RESULTS, skips, [], None, 1.5)
  text = "\n".join(lines)
  assert_equal(code, 0)
  assert_in("  Total: 3 passed, 0 failed (1.50s)\n", text)
  assert_in("  Said SKIP (a skip is not a pass): 3 lines in 2 test files\n"
            "      2  tst_shared\n"
            "      1  tst_own_loop\n", text)
  assert_in("  Test files this run did not run: none\n", text)
  # No test failed, and the last line does not say that all passed.
  assert_not_in("ALL TESTS PASSED", text)
  assert_true(lines[-1].endswith(
    "NO TEST FAILED; SOME SAID SKIP (3 lines in 2 test files)"), lines[-1])
  # The line of each file: unchanged without a skip, marked with one.
  assert_in("  %-30s \u2705 PASSED (1.00s)\n" % "API Schema", text)
  assert_in("  %-30s \u2705 PASSED (0.25s), said SKIP 1 time\n" % "Own loop",
            text)
  assert_in("  %-30s \u2705 PASSED (0.25s), said SKIP 2 times\n" % "Shared",
            text)
  # One line in one file.
  lines, code = suite.summary(RESULTS, {"tst_shared": ["SKIP (b)"]}, [],
    None, 1.5)
  assert_equal(code, 0)
  assert_true(lines[-1].endswith(
    "NO TEST FAILED; SOME SAID SKIP (1 line in 1 test file)"), lines[-1])
  # No skip at all: all passed, as the last line says.
  for skips in ({}, {"tst_shared": [], "tst_own_loop": []}):
    lines, code = suite.summary(RESULTS, skips, [], None, 1.5)
    assert_equal(code, 0)
    assert_in("  Said SKIP (a skip is not a pass): none", lines)
    assert_true(lines[-1].endswith("ALL TESTS PASSED"), lines[-1])
    assert_not_in("SAID SKIP", "\n".join(lines))
  # A test file that was not run: a full run fails and says what to do.
  lines, code = suite.summary(RESULTS, {}, ["tst_new", "tst_other"], None, 1.5)
  text = "\n".join(lines)
  assert_equal(code, 1)
  assert_in("  Test files this run did not run: 2\n"
            "      tst_new\n"
            "      tst_other\n", text)
  assert_in("TEST FILES WERE NOT RUN", text)
  assert_in("run_all_tests.py", text)
  assert_not_in("ALL TESTS PASSED", text)
  # With --quick the slow files are left out on purpose: named, no failure.
  lines, code = suite.summary(RESULTS, {}, ["tst_new"], None, 1.5,
    quick=True)
  text = "\n".join(lines)
  assert_equal(code, 0)
  assert_in("  Test files this run did not run: 1 (--quick leaves some out)\n"
            "      tst_new\n", text)
  assert_true(lines[-1].endswith("ALL TESTS PASSED"), lines[-1])
  # A skip and a test file that was not run: the run fails, and its last
  # lines are those of the failure.
  lines, code = suite.summary(RESULTS, {"tst_shared": ["SKIP (b)"]},
    ["tst_new"], None, 1.5)
  text = "\n".join(lines)
  assert_equal(code, 1)
  assert_in("TEST FILES WERE NOT RUN", text)
  assert_not_in("NO TEST FAILED", text)
  assert_not_in("ALL TESTS PASSED", text)
  # A failure: as before, with the lines to run the file again.
  results = RESULTS + [("Broken", "tst_broken", False, 0.5)]
  lines, code = suite.summary(results, {"tst_broken": ["SKIP (x)"]}, [],
    None, 2.0)
  text = "\n".join(lines)
  assert_equal(code, 1)
  assert_in("  Total: 3 passed, 1 failed (2.00s)\n", text)
  assert_in("  %-30s \u274c FAILED (0.50s), said SKIP 1 time\n" % "Broken",
            text)
  assert_in("SOME TESTS FAILED", text)
  assert_not_in("NO TEST FAILED", text)
  assert_in("  # Broken\n", text)
  assert_in("langchain/tests/tst_broken.py", text)
  assert_not_in("TEST FILES WERE NOT RUN", text)
  # A failure and a test file that was not run: both are said.
  lines, code = suite.summary(results, {}, ["tst_new"], None, 2.0)
  text = "\n".join(lines)
  assert_equal(code, 1)
  assert_in("SOME TESTS FAILED", text)
  assert_in("langchain/tests/tst_broken.py", text)
  assert_in("SOME TEST FILES WERE NOT RUN", text)
  assert_not_in("ALL TESTS PASSED", text)
  # The nightly list, where it could be read.  Only test files are counted.
  results = RESULTS + [("Audit", "audit_phase_rename", True, 0.1)]
  lines, code = suite.summary(results, {}, [], ["tst_shared", "tst_own_loop"],
    1.5)
  assert_equal(code, 0)
  assert_in("  Not in the nightly list (tests/cctbx_test_list.py): "
            "2 of 3 test files", lines)
  assert_not_in("      tst_own_loop", lines)
  lines, code = suite.summary(RESULTS, {}, [], ["tst_shared"], 1.5,
    verbose=True)
  assert_in("      tst_shared", lines)
  lines, code = suite.summary(RESULTS, {}, [], [], 1.5)
  assert_in("  Not in the nightly list (tests/cctbx_test_list.py): "
            "0 of 3 test files", lines)
  lines, code = suite.summary(RESULTS, {}, [], None, 1.5)
  assert_true(not [l for l in lines if "nightly" in l], lines)


def _folder(names):
  top = tempfile.mkdtemp(prefix="tst_suite_report_")
  for name in names:
    path = os.path.join(top, name)
    if not os.path.isdir(os.path.dirname(path)):
      os.makedirs(os.path.dirname(path))
    with open(path, "w", encoding="utf-8") as f:
      f.write("")
  return top


def test_a_test_file_that_was_not_run_is_found():
  top = _folder(["tst_a.py", "tst_b.py", "tst_c.py", "tst_utils.py",
    "helper.py", "tst_notes.txt", "tst_d.pyc", "run_all_tests.py",
    os.path.join("llm", "tst_e.py")])
  try:
    # A folder is not a test file, whatever its name.
    os.makedirs(os.path.join(top, "tst_folder.py"))
    results = [("A", "tst_a", True, 0.1), ("C", "tst_c", False, 0),
               ("Audit", "audit_phase_rename", True, 0.1)]
    assert_equal(suite.not_run(top, results), ["tst_b"])
    assert_equal(suite.not_run(top, []), ["tst_a", "tst_b", "tst_c"])
    results.append(("B", "tst_b", True, 0.1))
    assert_equal(suite.not_run(top, results), [])
  finally:
    shutil.rmtree(top)
  # The helpers that are not test files are files of this folder.
  for name in suite.NOT_TEST_FILES:
    assert_true(os.path.isfile(os.path.join(TESTS_DIR, name + ".py")), name)


def test_the_provider_lock_tests_use_the_shared_runner():
  """tst_provider_lock.py had a loop of its own.

  Its run function said "All 10 tests passed." and its file, run by
  itself, "10 passed, 0 failed", also where tests had said (skip).  Both
  now report as the shared runner does.
  """
  from tests import tst_provider_lock
  listed = tst_provider_lock._TESTS
  try:
    tst_provider_lock._TESTS = [_passes, _says_skip]
    text, result, error = _output_of(tst_provider_lock.run_all_tests)
    assert_true(error is None, repr(error))
    assert_equal(result, True)
    assert_equal(text,
      "  PASS: _passes\n"
      "  SKIP (no corpus)\n"
      "  NOT ALL RUN: _says_skip said: SKIP (no corpus)\n"
      "\n1 passed, 0 failed, 1 not all run (they said SKIP)\n")
    tst_provider_lock._TESTS = [_passes, _fails, _passes]
    text, result, error = _output_of(tst_provider_lock.run_all_tests)
    assert_true(isinstance(error, AssertionError), repr(error))
    assert_in("First failure: _fails", str(error))
  finally:
    tst_provider_lock._TESTS = listed
  # Every test of the file is in the list that is run, once.
  assert_equal(sorted(fn.__name__ for fn in listed),
               sorted(name for name in vars(tst_provider_lock)
                      if name.startswith("test_")))
  # The file run by itself, as a copy in a folder that has none of the
  # files of the installation it reads: each of its tests says (skip),
  # whatever the installation, and none is counted as passed.
  top = tempfile.mkdtemp(prefix="tst_suite_report_")
  try:
    tests = os.path.join(top, "tree", "libtbx", "langchain", "tests")
    os.makedirs(tests)
    for name in ("tst_provider_lock.py", "tst_utils.py"):
      shutil.copy(os.path.join(TESTS_DIR, name), tests)
    _write(os.path.join(tests, "__init__.py"), "")
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    # Not the installation's files, by a setting either.
    for name in ("UTILITIES_PY", "INSTALL_AI_TOOLS_PY", "AI_ANALYSIS_PY",
                 "AI_AGENT_PY", "GUI_AIAGENT_PY", "GUI_AIANALYSIS_PY"):
      env.pop(name, None)
    done = subprocess.run(
      [sys.executable, os.path.join(tests, "tst_provider_lock.py")],
      cwd=top, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
      stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
    text = done.stdout
    assert_equal(done.returncode, 0, text[-2000:])
    lines = text.rstrip().split("\n")
    assert_equal([line.split(" said: ")[0] for line in lines
                  if line.startswith("  NOT ALL RUN: ")],
                 ["  NOT ALL RUN: %s" % fn.__name__ for fn in listed])
    assert_equal(lines[-1], "0 passed, 0 failed, %d not all run "
                 "(they said SKIP)" % len(listed))
    assert_not_in("  PASS: ", text)
    assert_not_in("tests passed", text)
  finally:
    shutil.rmtree(top)


def test_the_nightly_list():
  names = suite.nightly_names([
    "$D/langchain/tests/tst_a.py",
    ["$D/langchain/tests/tst_b.py", "--quick"],
    "$D/langchain/tests/tst_c.py --verbose",
    "$D/tst_elsewhere.py",
    "$D/notlangchain/tests/tst_f.py",
    "$D/langchain/nottests/tst_g.py",
    "$D/langchain/tests/llm/tst_e.py",
    "$D/langchain/tests/helper.py"])
  assert_equal(sorted(names), ["tst_a", "tst_b", "tst_c"])
  results = [("A", "tst_a", True, 0.1), ("X", "tst_x", True, 0.1),
             ("Audit", "audit_phase_rename", True, 0.1)]
  assert_equal(suite.not_in_nightly_list(results, names), ["tst_x"])
  assert_equal(suite.not_in_nightly_list(results, None), None)
  # The real list: every entry is a test file of this folder, once.  (The
  # suite runner goes on without the list; this test does not: cctbx's
  # own nightly runner imports it.)
  from tests import cctbx_test_list
  listed = [os.path.basename(str(entry)) for entry in cctbx_test_list.tst_list]
  assert_equal(len(listed), len(set(listed)))
  for entry in cctbx_test_list.tst_list:
    if isinstance(entry, (list, tuple)):
      entry = entry[0]
    assert_true(str(entry).startswith("$D/langchain/tests/tst_"), entry)
  real = suite.nightly_names(cctbx_test_list.tst_list)
  assert_equal(len(real), len(listed))
  for name in sorted(real):
    assert_true(os.path.isfile(os.path.join(TESTS_DIR, name + ".py")), name)


def _run_the_suite(top, *arguments):
  """Run tests/run_all_tests.py of the folder *top*: (exit status, output)."""
  env = dict(os.environ)
  env["PYTHONDONTWRITEBYTECODE"] = "1"
  env["PYTHONIOENCODING"] = "utf-8"
  # As text: the ends of lines are "\n" on every system.
  done = subprocess.run(
    [sys.executable, os.path.join(top, "tests", "run_all_tests.py")]
    + list(arguments),
    cwd=top, env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
    stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
  return done.returncode, done.stdout


def _write(path, text):
  with open(path, "w", encoding="utf-8") as f:
    f.write(text)


# A stand-in for a test file: whatever the suite asks it for is there, as
# a run function that does what %s says and returns its value, and as an
# empty list of tests.
_STAND_IN = """
class _Anything(list):
  def __call__(self, *args, **kwargs):
    return %s

def __getattr__(name):
  if name.startswith("__"):
    raise AttributeError(name)
  return _Anything()
"""
_PASSING_FILE = _STAND_IN % "None"


def test_the_suite_runner_from_its_command_line():
  """main() of run_all_tests.py, on a folder of stand-in test files.

  The folder has the real runner and tst_utils.py.  Every test file the
  runner names is a stand-in that passes; which names those are is taken
  from the runner itself (a first run, in which it cannot import them).
  One file says SKIP, one is not named by the runner.  The nightly list
  of the folder is written here, so that what this test expects does not
  depend on which files the real list names (test_the_nightly_list reads
  the real one).
  """
  top = tempfile.mkdtemp(prefix="tst_suite_report_")
  try:
    tests = os.path.join(top, "tests")
    os.makedirs(tests)
    for name in ("run_all_tests.py", "tst_utils.py"):
      shutil.copy(os.path.join(TESTS_DIR, name), tests)
    _write(os.path.join(tests, "__init__.py"), "")
    def nightly_list(entries):
      """Write the folder's nightly list from the source of its entries."""
      _write(os.path.join(tests, "cctbx_test_list.py"),
             "tst_list = [\n%s]\n" % "".join(
               "  %s\n" % entry for entry in entries))
    nightly_list([])
    status, text = _run_the_suite(top)
    named = sorted(set(re.findall(r"Could not import (\w+):", text)))
    assert_true(len(named) > 100, text[-2000:])
    assert_equal(status, 1)
    for name in named:
      _write(os.path.join(tests, name + ".py"), _PASSING_FILE)
    # Every file passes and none says SKIP: all tests passed.
    status, text = _run_the_suite(top)
    assert_equal(status, 0, text[-3000:])
    assert_in("  Said SKIP (a skip is not a pass): none\n", text)
    assert_true(text.rstrip().endswith("ALL TESTS PASSED"), text[-300:])
    says = [name for name in named if name.startswith("tst_")][0]
    _write(os.path.join(tests, says + ".py"),
      _STAND_IN % "print('  SKIP (made up)')")
    # Every file the runner names is there and passes; one says SKIP,
    # in every run from here on: the last line says so.
    said_skip = "NO TEST FAILED; SOME SAID SKIP (1 line in 1 test file)"
    status, text = _run_the_suite(top)
    assert_equal(status, 0, text[-3000:])
    assert_in("  Total: %d passed, 0 failed (" % len(named), text)
    assert_in("  Said SKIP (a skip is not a pass): 1 line in 1 test file\n"
              "      1  %s\n" % says, text)
    assert_in(", said SKIP 1 time\n", text)
    assert_in("  Test files this run did not run: none\n", text)
    # The nightly list was empty: no test file is in it.
    test_files = [name for name in named if name.startswith("tst_")]
    not_in_list = ("  Not in the nightly list (tests/cctbx_test_list.py): "
                   "%d of %d test files\n")
    assert_in(not_in_list % (len(test_files), len(test_files)), text)
    assert_true(text.rstrip().endswith(said_skip), text[-300:])
    assert_not_in("ALL TESTS PASSED", text)
    # A list that names every test file: none is missing from it, and
    # the run passes.
    entry = '"$D/langchain/tests/%s.py",'
    nightly_list([entry % name for name in test_files])
    status, text = _run_the_suite(top)
    assert_equal(status, 0, text[-3000:])
    assert_in(not_in_list % (0, len(test_files)), text)
    assert_true(text.rstrip().endswith(said_skip), text[-300:])
    # A list that names every second test file, in the forms an entry may
    # have.  What only a comment names, or an entry for another folder,
    # is not in the list.  A test file that the list names and the run
    # did not run is not counted.
    in_nightly, not_nightly = test_files[::2], test_files[1::2]
    assert_true(len(in_nightly) >= 2 and len(not_nightly) >= 3)
    only_listed = "tst_only_in_the_list"
    while only_listed in named:
      only_listed += "_x"
    nightly_list(
      ['["$D/langchain/tests/%s.py", "--quick"],' % in_nightly[0],
       '"$D/langchain/tests/%s.py --verbose",' % in_nightly[1]]
      + [entry % name for name in in_nightly[2:]]
      + [entry % only_listed,
         '# ' + entry % not_nightly[0],
         '"$D/langchain/tests/llm/%s.py",' % not_nightly[1],
         '"$D/elsewhere/tests/%s.py",' % not_nightly[2]])
    status, text = _run_the_suite(top)
    assert_equal(status, 0, text[-3000:])
    assert_in(not_in_list % (len(not_nightly), len(test_files)), text)
    assert_true(text.rstrip().endswith(said_skip), text[-300:])
    # A test file that the runner does not name: the run fails for it.
    _write(os.path.join(tests, "tst_zz_not_named.py"), _PASSING_FILE)
    status, text = _run_the_suite(top)
    assert_equal(status, 1, text[-3000:])
    assert_in("  Total: %d passed, 0 failed (" % len(named), text)
    assert_in("  Test files this run did not run: 1\n"
              "      tst_zz_not_named\n", text)
    assert_in("SOME TEST FILES WERE NOT RUN", text)
    assert_not_in("SOME TESTS FAILED", text)
    assert_not_in("ALL TESTS PASSED", text)
    assert_not_in("NO TEST FAILED", text)
    # With --quick the run leaves files out, names them, and passes.
    status, text = _run_the_suite(top, "--quick")
    assert_equal(status, 0, text[-3000:])
    assert_in("(--quick leaves some out)\n", text)
    assert_in("      tst_zz_not_named\n", text)
    assert_true(text.rstrip().endswith(said_skip), text[-300:])
    # It did leave out files that the full run runs, and names each.
    quick_total = int(re.search(r"  Total: (\d+) passed, 0 failed", text)
                      .group(1))
    assert_true(quick_total < len(named), quick_total)
    left_out = int(re.search(
      r"Test files this run did not run: (\d+) ", text).group(1))
    assert_equal(left_out, len(named) - quick_total + 1)
    # --verbose names the files that are not in the nightly list.
    os.remove(os.path.join(tests, "tst_zz_not_named.py"))
    status, text = _run_the_suite(top, "--verbose")
    assert_equal(status, 0, text[-3000:])
    listed = text.split("Not in the nightly list")[1].split("=" * 60)[0]
    assert_equal(re.findall(r"\n      (tst_\w+)", listed),
                 sorted(not_nightly))
    # Without the nightly list the run says so and goes on.
    os.remove(os.path.join(tests, "cctbx_test_list.py"))
    status, text = _run_the_suite(top)
    assert_equal(status, 0, text[-3000:])
    assert_in("Could not read tests/cctbx_test_list.py", text)
    assert_not_in("Not in the nightly list", text)
    # A file that fails: the run fails, as it did.
    _write(os.path.join(tests, says + ".py"), _STAND_IN % "False")
    status, text = _run_the_suite(top)
    assert_equal(status, 1, text[-3000:])
    assert_in("  Total: %d passed, 1 failed (" % (len(named) - 1), text)
    assert_in("SOME TESTS FAILED", text)
    assert_not_in("NO TEST FAILED", text)
    assert_in("langchain/tests/%s.py" % says, text)
  finally:
    shutil.rmtree(top)


def _the_runner_shows_a_failure():
  """The shared runner raises for a test that fails.

  Checked without the runner: a runner that hid failures would hide the
  failures of the tests above too.
  """
  for tests, last in (([_fails], "0 passed, 1 failed"),
                      ([_passes, _fails], "1 passed, 1 failed")):
    text, result, error = _output_of(run_tests_with_fail_fast, tests)
    if not isinstance(error, AssertionError) or last not in text:
      raise AssertionError(
        "run_tests_with_fail_fast did not raise for a test that fails")
    text, result, error = _output_of(run_tests_with_fail_fast, tests,
      verbose=False)
    if not isinstance(error, AssertionError):
      raise AssertionError(
        "run_tests_with_fail_fast(verbose=False) did not raise for a "
        "test that fails")


def run_all_tests():
  _the_runner_shows_a_failure()
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
