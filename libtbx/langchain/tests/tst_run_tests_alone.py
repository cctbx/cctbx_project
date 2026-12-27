"""
Tests of tests/run_tests_alone.py, which runs every test file of the agent
by itself.

The suite (run_all_tests.py) imports all test files into one process, after
libtbx has been imported.  A file whose own stand-in modules lack a name, or
hide the real libtbx, passes there and fails when it is run by itself, as a
nightly run does.  run_tests_alone.py is the check for that.  These tests
use small test files made in a temporary folder; they run no agent test.
"""
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, assert_false, assert_in,
  run_tests_with_fail_fast)
from libtbx.langchain.tests import run_tests_alone as rta


def _tests_dir(files, sub_files=None, modules=None):
  """A folder <tmp>/libtbx/langchain/tests with the given test files.

  Parameters
  ----------
  files : dict
      File name to text, written into the tests folder.
  sub_files : dict, optional
      File name to text, written into its sub-folder ``llm``.
  modules : dict, optional
      File name to text, written beside the tests folder (the tree's
      libtbx/langchain).

  Returns
  -------
  tuple of str
      The temporary folder (to remove) and the tests folder.
  """
  top = tempfile.mkdtemp(prefix="tst_run_tests_alone_")
  langchain = os.path.join(top, "libtbx", "langchain")
  tests = os.path.join(langchain, "tests")
  os.makedirs(os.path.join(tests, "llm"))
  for folder, texts in ((tests, files),
                        (os.path.join(tests, "llm"), sub_files or {}),
                        (langchain, modules or {})):
    for name, text in texts.items():
      with open(os.path.join(folder, name), "w", encoding="utf-8") as f:
        f.write(text)
  return top, tests


def _by_name(results):
  return dict((r["name"], r) for r in results)



def test_only_the_test_files_of_the_folder_itself():
  """tst_*.py of the folder, sorted; no helper, nothing of a sub-folder.

  tst_utils.py is the tests' shared helper, not a test file, whatever
  its name: the suite does not run it either.  tests/llm holds tests
  that call a language model: they are never run, not through a link in
  the folder either.
  """
  top, tests = _tests_dir(
    {"tst_b.py": "", "tst_a.py": "", "helper.py": "", "tst_c.txt": "",
     "tst_utils.py": "", "tst_utils_of_mine.py": ""},
    sub_files={"tst_model_call.py": ""})
  try:
    try:
      os.symlink(os.path.join(tests, "llm", "tst_model_call.py"),
                 os.path.join(tests, "tst_link.py"))
      refused = ["tst_model_call.py", "tst_link.py"]
    except (OSError, NotImplementedError, AttributeError):
      refused = ["tst_model_call.py"]  # no links here
    os.mkdir(os.path.join(tests, "tst_a_folder.py"))  # nor is a folder
    assert_equal(rta.test_files(tests),
                 ["tst_a.py", "tst_b.py", "tst_utils_of_mine.py"])
    assert_equal(rta.test_files(tests, names=["tst_b.py"]), ["tst_b.py"])
    assert_equal(rta.test_files(tests, names=["tst_b"]), ["tst_b.py"])
    assert_equal(rta.NOT_TEST_FILES, ("tst_utils.py",))
    for name in refused + ["tst_a_folder.py", "helper.py", "tst_utils.py",
                           "tst_utils"]:
      try:
        rta.test_files(tests, names=[name])
      except ValueError as e:
        assert_in(name, str(e))
      else:
        raise AssertionError("taken as a test file of the folder: " + name)
  finally:
    shutil.rmtree(top)


def test_a_test_of_a_sub_folder_is_not_run():
  """Not by a whole run, and not through a link to it in the folder."""
  top, tests = _tests_dir({"tst_ok.py": "print('all fine')\n"})
  ran = os.path.join(top, "ran.txt")
  with open(os.path.join(tests, "llm", "tst_model_call.py"), "w",
            encoding="utf-8") as f:
    f.write("open(%r, 'w').close()\n" % ran)
  try:
    try:
      os.symlink(os.path.join(tests, "llm", "tst_model_call.py"),
                 os.path.join(tests, "tst_link.py"))
    except (OSError, NotImplementedError, AttributeError):
      pass  # no links here
    # ... nor is the helper, which would count as a file that passed
    with open(os.path.join(tests, "tst_utils.py"), "w",
              encoding="utf-8") as f:
      f.write("open(%r, 'w').close()\n" % ran)
    for from_tree in (False, True):
      results = rta.run_all(tests, nproc=2, from_tree=from_tree)
      assert_equal([(r["name"], r["exit"]) for r in results],
                   [("tst_ok.py", "0")])
      assert_false(os.path.exists(ran))
  finally:
    shutil.rmtree(top)


def test_a_failure_is_reported_with_its_last_line():
  top, tests = _tests_dir({
    "tst_ok.py": "print('all fine')\n",
    "tst_bad.py": "import sys\nprint('first')\nprint('broken here')\n"
                  "sys.exit(3)\n",
    "tst_raises.py": "raise ValueError('no such thing')\n"})
  try:
    results = _by_name(rta.run_all(tests, nproc=2))
    assert_equal(sorted(results), ["tst_bad.py", "tst_ok.py",
                                   "tst_raises.py"])
    assert_equal(results["tst_ok.py"]["exit"], "0")
    assert_equal(results["tst_ok.py"]["last_line"], "all fine")
    assert_equal(results["tst_bad.py"]["exit"], "3")
    assert_equal(results["tst_bad.py"]["last_line"], "broken here")
    assert_equal(results["tst_raises.py"]["exit"], "1")
    assert_in("no such thing", results["tst_raises.py"]["last_line"])
    assert_equal(rta.failed(results.values()),
                 ["tst_bad.py", "tst_raises.py"])
  finally:
    shutil.rmtree(top)



def test_each_file_runs_in_an_empty_folder_of_its_own():
  """What a test does to its working folder is not left anywhere.

  A file written there; a file, or a link, put in the working folder's
  place (it goes as what it is; what a link points to is not touched).
  Nor is a compiled file left in the tests folder for a module the test
  imports from there. Each in both ways of running a file, with nothing
  in the environment that would keep Python from writing compiled files.
  """
  writer = ("import os\n"
            "import helper_beside\n"
            "assert os.listdir('.') == [], os.listdir('.')\n"
            "open('left_behind.txt', 'w').write('x')\n"
            "print(os.path.realpath(os.getcwd()))\n")
  in_its_place = ("import os\n"
                  "work = os.path.realpath(os.getcwd())\n"
                  "print(work)\n"
                  "os.chdir(os.path.dirname(work))\n"
                  "os.rmdir(work)\n"
                  "%s\n")
  a_file = in_its_place % "open(work, 'w').close()"
  top, tests = _tests_dir({"helper_beside.py": "X = 1\n"})
  kept = os.path.join(top, "kept")
  os.mkdir(kept)
  with open(os.path.join(kept, "inside.txt"), "w", encoding="utf-8") as f:
    f.write("x")
  a_link = in_its_place % (
    "try:\n"
    "  os.symlink(%r, work)\n"
    "except (OSError, NotImplementedError, AttributeError):\n"
    "  pass" % kept)
  files = {"tst_w1.py": writer, "tst_w2.py": writer, "tst_w3.py": a_file,
           "tst_w4.py": a_link}
  for name, text in files.items():
    with open(os.path.join(tests, name), "w", encoding="utf-8") as f:
      f.write(text)
  names = sorted(files)
  no_bytecode = os.environ.pop("PYTHONDONTWRITEBYTECODE", None)
  try:
    for from_tree in (False, True):
      results = _by_name(rta.run_all(tests, nproc=2, from_tree=from_tree))
      folders = [results[n]["last_line"] for n in names]
      assert_equal([results[n]["exit"] for n in names], ["0"] * 4)
      assert_equal(len(set(folders)), 4)
      for folder in folders:
        assert_false(os.path.lexists(folder), folder)
        assert_true(folder != os.path.realpath(tests))
      assert_equal([results[n]["left_behind"] for n in names], [""] * 4)
      assert_equal(sorted(os.listdir(tests)),
                   ["helper_beside.py", "llm"] + names)
      assert_equal(os.listdir(kept), ["inside.txt"])
  finally:
    if no_bytecode is not None:
      os.environ["PYTHONDONTWRITEBYTECODE"] = no_bytecode
    shutil.rmtree(top)



def test_what_cannot_be_removed_stays_and_is_not_taken_for_gone():
  """Nothing is repaired; a folder, a file or a link that stays is
  reported as there. Also a link that points nowhere: it is still there.
  """
  top = tempfile.mkdtemp(prefix="tst_run_alone_")
  folder = os.path.join(top, "work")
  a_file = os.path.join(top, "output")
  real = (rta.os.unlink, rta.shutil.rmtree, rta.os.chmod)
  def refuse(path, *args, **kwargs):
    raise OSError("refused for the test")
  def not_called(*args, **kwargs):
    raise AssertionError("the tool changed a permission")
  try:
    os.makedirs(os.path.join(folder, "deeper"))
    with open(a_file, "w", encoding="utf-8") as f:
      f.write("x")
    paths = [folder, a_file]
    try:
      os.symlink(os.path.join(top, "no_such_place"),
                 os.path.join(top, "link"))
      paths.append(os.path.join(top, "link"))
    except (OSError, NotImplementedError, AttributeError):
      print("  (no symbolic links here: a folder and a file only)")
    rta.os.unlink = refuse
    rta.shutil.rmtree = lambda path, ignore_errors=False: None
    rta.os.chmod = not_called
    try:
      assert_equal([rta._remove(path) for path in paths],
                   [False] * len(paths))
    finally:
      rta.os.unlink, rta.shutil.rmtree, rta.os.chmod = real
    assert_equal([os.path.lexists(path) for path in paths],
                 [True] * len(paths))
    assert_equal([rta._remove(path) for path in paths], [True] * len(paths))
    assert_equal(os.listdir(top), [])
  finally:
    shutil.rmtree(top)



def test_libtbx_is_not_imported_before_the_file():
  """As `libtbx.python file` starts it, in both ways of running a file.

  The file says which way it was run: "mapped" where libtbx.langchain is
  mapped to the tree, "direct" where the file is simply started. It also
  writes down every module that is loaded before it starts: the same in
  both ways, but for importlib.machinery and what that loads itself.
  """
  check = ("import sys\n"
           "assert 'libtbx' not in sys.modules\n"
           "assert sys.argv[0].endswith('tst_fresh.py'), sys.argv\n"
           "assert sys.argv[1:] == [], sys.argv\n"
           "assert __name__ == '__main__'\n"
           "loaded = sorted(sys.modules)\n"
           "way = ('mapped' if any(type(f).__name__ == '_TreeFinder'\n"
           "                       for f in sys.meta_path) else 'direct')\n"
           "with open(sys.argv[0] + '.' + way, 'w') as f:\n"
           "  f.write(' '.join(loaded))\n"
           "print(way)\n"
           "assert __builtins__.open is open\n"
           "import __main__\n"
           "assert __main__.__dict__ is globals()\n"
           "assert __main__.__file__ == sys.argv[0]\n"
           "assert not hasattr(__main__, 'PACKAGE')\n"
           "import os\n"
           "assert sys.path[0] == os.path.dirname(\n"
           "  os.path.realpath(__file__)), (sys.path[0], __file__)\n")
  top, tests = _tests_dir({"tst_fresh.py": check})
  saved = rta.tree_is_installed
  def way_and_loaded(**keywords):
    result = rta.run_all(tests, nproc=1, **keywords)[0]
    assert_equal(result["exit"], "0", result["last_line"])
    way = result["last_line"]
    with open(os.path.join(tests, "tst_fresh.py." + way),
              encoding="utf-8") as f:
      return way, set(f.read().split())
  try:
    way, loaded_direct = way_and_loaded(from_tree=False)
    assert_equal(way, "direct")
    way, loaded_mapped = way_and_loaded(from_tree=True)
    assert_equal(way, "mapped")
    assert_equal(sorted(loaded_direct - loaded_mapped), [])
    assert_equal(sorted(m for m in loaded_mapped - loaded_direct
                        if m != "warnings"
                        and m.split(".")[0] != "importlib"), [])
    # Through a link to the tests folder, the first folder of the module
    # search path is the one the file is really in, in both ways.
    link = os.path.join(top, "link")
    try:
      os.symlink(tests, link)
    except (OSError, NotImplementedError, AttributeError):
      link = None
    if link:
      for from_tree in (False, True):
        result = rta.run_all(link, nproc=1, from_tree=from_tree)[0]
        assert_equal(result["exit"], "0", result["last_line"])
    # Left to the tool: mapped only where the tree is known not to be the
    # installed one.
    for answer, expected in ((True, "direct"), (None, "direct"),
                             (False, "mapped")):
      rta.tree_is_installed = lambda tests_dir, answer=answer: answer
      assert_equal((answer, way_and_loaded()[0]), (answer, expected))
  finally:
    rta.tree_is_installed = saved
    shutil.rmtree(top)


def test_a_relative_tests_folder():
  """The file is found although it runs in another working folder."""
  top, tests = _tests_dir({"tst_ok.py": "print('all fine')\n"})
  here = os.getcwd()
  try:
    os.chdir(os.path.dirname(tests))
    for from_tree in (False, True):
      results = rta.run_all("tests", nproc=1, from_tree=from_tree)
      assert_equal((from_tree, results[0]["exit"], results[0]["last_line"]),
                   (from_tree, "0", "all fine"))
      result = rta.run_one("tests", "tst_ok.py", from_tree)
      assert_equal((from_tree, result["exit"], result["last_line"]),
                   (from_tree, "0", "all fine"))
  finally:
    os.chdir(here)
    shutil.rmtree(top)


def test_a_tree_that_is_not_the_installed_one_supplies_the_agent():
  """libtbx.langchain is then the tree's, and only the tree's.

  A module the tree does not have is not taken from the installed copy:
  the tree may have deleted it. A test's stand-in for the package, or for
  libtbx, is not looked past.
  """
  top, tests = _tests_dir(
    {"tst_tree.py": "import importlib.util\n"
                    "from libtbx.langchain.where_from import WHERE\n"
                    "import libtbx.langchain.sub.deeper as d\n"
                    "assert importlib.util.find_spec(\n"
                    "  'libtbx.langchain.not_there') is None\n"
                    "print(WHERE, d.WHERE)\n",
     "tst_not_in_tree.py": "import libtbx.langchain.agent\n",
     "tst_stand_in.py": "import sys, types\n"
                        "import libtbx\n"
                        "sys.modules['libtbx.langchain'] = types.ModuleType(\n"
                        "  'libtbx.langchain')\n"
                        "from libtbx.langchain.where_from import WHERE\n",
     "tst_stand_in_parent.py": "import sys, types\n"
                               "parent = types.ModuleType('libtbx')\n"
                               "parent.__path__ = []\n"
                               "sys.modules['libtbx'] = parent\n"
                               "import libtbx.langchain\n",
     "tst_other_libtbx.py": "import libtbx.utils\nprint('real libtbx')\n"},
    modules={"where_from.py": "WHERE = 'the tree'\n"})
  os.makedirs(os.path.join(os.path.dirname(tests), "sub"))
  # A folder of a module's name, with no __init__.py, does not hide the
  # module.
  os.makedirs(os.path.join(os.path.dirname(tests), "where_from"))
  with open(os.path.join(os.path.dirname(tests), "sub", "deeper.py"),
            "w", encoding="utf-8") as f:
    f.write("WHERE = 'and its sub-folder'\n")
  try:
    assert_equal(rta.tree_is_installed(tests), False)
    results = _by_name(rta.run_all(tests, nproc=2))
    assert_equal(results["tst_tree.py"]["exit"], "0")
    assert_equal(results["tst_tree.py"]["last_line"],
                 "the tree and its sub-folder")
    assert_equal(results["tst_not_in_tree.py"]["exit"], "1")
    assert_in("libtbx.langchain.agent",
              results["tst_not_in_tree.py"]["last_line"])
    assert_equal(results["tst_other_libtbx.py"]["exit"], "0")
    # A stand-in for the package hides the tree's modules, as it hides
    # the installed ones where the tree is the installed one.
    assert_equal(results["tst_stand_in.py"]["exit"], "1")
    assert_in("is not a package", results["tst_stand_in.py"]["last_line"])
    assert_equal(results["tst_stand_in_parent.py"]["exit"], "1")
    assert_in("No module named 'libtbx.langchain'",
              results["tst_stand_in_parent.py"]["last_line"])
    # The installed tree is recognized as such.
    installed = os.path.join(os.path.dirname(
      importlib.util.find_spec("libtbx").origin), "langchain", "tests")
    if os.path.isdir(installed):
      assert_equal(rta.tree_is_installed(installed), True)
  finally:
    shutil.rmtree(top)


def test_the_package_file_of_the_tree_is_run():
  """libtbx/langchain/__init__.py of the tree, where it has one."""
  top, tests = _tests_dir(
    {"tst_init.py": "import libtbx.langchain\n"
                    "from libtbx.langchain import inside\n"
                    "print(libtbx.langchain.MARK, inside.X)\n"},
    modules={"__init__.py": "MARK = 'initialized'\n",
             "inside.py": "X = 'and a module'\n"})
  try:
    results = rta.run_all(tests, nproc=1)
    assert_equal((results[0]["exit"], results[0]["last_line"]),
                 ("0", "initialized and a module"))
  finally:
    shutil.rmtree(top)


def test_a_stand_in_libtbx_does_not_stop_the_tool():
  """A stand-in module has no spec: that reads as "no libtbx here"."""
  import types
  real = sys.modules.get("libtbx")
  sys.modules["libtbx"] = types.ModuleType("libtbx")
  try:
    assert_equal(rta.tree_is_installed(os.path.dirname(
      os.path.abspath(__file__))), None)
  finally:
    if real is None:
      del sys.modules["libtbx"]
    else:
      sys.modules["libtbx"] = real


def test_a_file_that_does_not_end_is_stopped():
  """After time_limit seconds; what it had written is kept."""
  top, tests = _tests_dir({
    "tst_hangs.py": "import time\nprint('started', flush=True)\n"
                    "time.sleep(30)\n",
    "tst_ok.py": "print('all fine')\n"})
  try:
    out = os.path.join(top, "results.tsv")
    status = rta.main(["time_limit=2", "nproc=2", "out=%s" % out],
                      tests_dir=tests, log=lambda text: None)
    results = _by_name(rta.read_results(out))
    assert_equal(status, 1)
    assert_equal(results["tst_hangs.py"]["exit"], "timeout")
    assert_equal(results["tst_hangs.py"]["last_line"], "started")
    assert_equal(results["tst_ok.py"]["exit"], "0")
    assert_equal(rta.failed(results.values()), ["tst_hangs.py"])
  finally:
    shutil.rmtree(top)


def test_a_process_the_file_left_running_does_not_count():
  """A file has ended when its own process has.

  The process it started here outlives the time limit; the file itself
  ends at once and passes.
  """
  leaves = ("import subprocess, sys\n"
            "subprocess.Popen([sys.executable, '-c',\n"
            "                  'import time; time.sleep(6)'])\n"
            "print('ended')\n")
  top, tests = _tests_dir({"tst_leaves.py": leaves})
  try:
    results = rta.run_all(tests, nproc=1, time_limit=4)
    assert_equal((results[0]["exit"], results[0]["last_line"]),
                 ("0", "ended"))
    assert_true(float(results[0]["seconds"]) < 4)
  finally:
    shutil.rmtree(top)


def test_comparison_with_a_baseline():
  """Only a baseline run says which failures were there before."""
  def rows(pairs):
    return [{"name": n, "exit": e, "seconds": "0.1", "last_line": ""}
            for n, e in pairs]
  now = rows([("tst_a.py", "1"), ("tst_b.py", "1"), ("tst_c.py", "0"),
              ("tst_d.py", "timeout"), ("tst_e.py", "0")])
  baseline = rows([("tst_a.py", "0"), ("tst_b.py", "1"), ("tst_c.py", "1"),
                   ("tst_e.py", "0"), ("tst_gone.py", "0"),
                   ("tst_gone_bad.py", "1")])
  c = rta.compare(now, baseline)
  assert_equal(c["new_failures"], ["tst_a.py", "tst_d.py"])
  assert_equal(c["failed_in_both"], ["tst_b.py"])
  assert_equal(c["fixed"], ["tst_c.py"])
  assert_equal(c["not_in_baseline"], ["tst_d.py"])
  assert_equal(c["not_run_now"], ["tst_gone.py", "tst_gone_bad.py"])
  # The exit status: a new failure with a baseline, any failure without.
  assert_equal(rta.exit_status(now, baseline), 1)
  assert_equal(rta.exit_status(rows([("tst_b.py", "1")]), baseline), 0)
  assert_equal(rta.exit_status(rows([("tst_b.py", "1")]), None), 1)
  assert_equal(rta.exit_status(rows([("tst_c.py", "0")]), None), 0)


def test_nothing_is_left_in_the_folder_for_temporary_files():
  """Neither a working folder nor the file a test's output went to."""
  top, tests = _tests_dir({"tst_ok.py": "print('all fine')\n",
                           "tst_bad.py": "raise SystemExit(3)\n"})
  own = os.path.join(top, "temporary")
  os.mkdir(own)
  saved = tempfile.tempdir
  tempfile.tempdir = own
  try:
    results = _by_name(rta.run_all(tests, nproc=2))
  finally:
    tempfile.tempdir = saved
  try:
    assert_equal(results["tst_ok.py"]["last_line"], "all fine")
    assert_equal(results["tst_bad.py"]["exit"], "3")
    assert_equal(os.listdir(own), [])
  finally:
    shutil.rmtree(top)


def test_results_file_round_trip():
  rows = [{"name": "tst_a.py", "exit": "0", "seconds": "1.5",
           "last_line": "12 passed"},
          {"name": "tst_b.py", "exit": "timeout", "seconds": "600.0",
           "last_line": "a line\twith a tab"},
          {"name": "tst_c.py", "exit": "-11", "seconds": "0",
           "last_line": ""}]
  top = tempfile.mkdtemp(prefix="tst_run_tests_alone_")
  try:
    path = os.path.join(top, "results.tsv")
    rta.write_results(path, rows)
    back = rta.read_results(path)
    assert_equal([r["name"] for r in back],
                 ["tst_a.py", "tst_b.py", "tst_c.py"])
    assert_equal(back[1]["exit"], "timeout")
    assert_equal(back[1]["last_line"], "a line with a tab")
    assert_equal(back[0]["seconds"], "1.5")
    assert_equal(back[2], rows[2])
    assert_equal(rta.failed(back), ["tst_b.py", "tst_c.py"])
    # A file name is written as it is: names that differ only in their
    # white space stay two files, and the failure of one is not taken
    # for the failure of the other.
    def named(pairs):
      return [{"name": n, "exit": e, "seconds": "0.1", "last_line": ""}
              for n, e in pairs]
    names = ["tst_a  b.py", "tst_a b.py", " tst_a b.py", "tst_a b.py "]
    rta.write_results(path, named((n, "1") for n in names))
    assert_equal([r["name"] for r in rta.read_results(path)], names)
    rta.write_results(path, named([("tst_a  b.py", "1")]))
    now = named([("tst_a  b.py", "0"), ("tst_a b.py", "1")])
    c = rta.compare(now, rta.read_results(path))
    assert_equal(c["new_failures"], ["tst_a b.py"])
    assert_equal(c["failed_in_both"], [])
    assert_equal(c["fixed"], ["tst_a  b.py"])
    # A name that a line cannot hold is refused, and the file is left
    # as it was.
    for name in ("tst_a\tb.py", "tst_a\nb.py", "tst_a\rb.py"):
      try:
        rta.write_results(path, named([("tst_ok.py", "0"), (name, "1")]))
      except ValueError as e:
        assert_in(repr(name), str(e))
        assert_in(path, str(e))
      else:
        raise AssertionError("a file name with a tab or a line end")
      assert_equal([r["name"] for r in rta.read_results(path)],
                   ["tst_a  b.py"])
  finally:
    shutil.rmtree(top)


def test_a_baseline_that_is_not_as_written_is_refused():
  """A baseline says which failures were there before, so it is read
  strictly.  A line cut short, an exit status that is no number and a
  file named on two lines each made a new failure one that "failed in
  both"; now the file is refused, with the line, before any test file
  is run."""
  top, tests = _tests_dir({"tst_new.py": "raise SystemExit(3)\n"})
  base = os.path.join(top, "base.tsv")
  runs = []
  saved = rta.run_all
  def with_baseline(text, log=lambda line: None):
    """The exit status, or the message of the refusal."""
    with open(base, "wb") as f:
      f.write(text if isinstance(text, bytes) else text.encode("utf-8"))
    try:
      return rta.main(["baseline=%s" % base], tests_dir=tests, log=log)
    except ValueError as e:
      return str(e)
  def counted(*args, **keywords):
    runs.append(1)
    return saved(*args, **keywords)
  rta.run_all = counted
  try:
    # as written: the file failed before (0), or passed before (1)
    assert_equal(with_baseline("tst_new.py\t3\t0.4\tfailed\n"), 0)
    assert_equal(with_baseline("tst_new.py\t0\t0.4\tOK\n"), 1)
    # ... also with a negative status, a timeout, whole seconds, no last
    # line, an empty line, and line ends of another system
    for text in ("tst_new.py\t-11\t0\t\n",
                 "tst_new.py\ttimeout\t600.0\t\n",
                 "\ntst_gone.py\t0\t1\tOK\r\n\r\ntst_new.py\t1\t2\t\r\n"):
      assert_equal((text, with_baseline(text)), (text, 0))
    # a baseline without the file excuses nothing
    for text in ("", "\n", "tst_gone.py\t1\t0.4\tfailed\n"):
      assert_equal((text, with_baseline(text)), (text, 1))
    # ... and an empty one is still a baseline: the report says what is new
    lines = []
    assert_equal(with_baseline("", log=lines.append), 1)
    assert_in("Failed now, not in the baseline (1):", lines)
    assert_equal(len(runs), 9)
    row = "tst_new.py\t%s\t0.4\tOK\n"
    for text, line, what in (
        ("tst_new.py", 1, "1 field,"),
        ("tst_new.py\n", 1, "1 field,"),
        ("tst_ok.py\t0\t0.4\tOK\ntst_new.py\t3", 2, "2 fields,"),
        ("tst_new.py\t3\t0.4", 1, "3 fields,"),
        ("tst_new.py\t3\t0.4\tfailed\tmore\n", 1, "5 fields,"),
        ("tst_new.py 3 0.4 failed\n", 1, "1 field,"),
        (row % "ZERO", 1, "exit status 'ZERO' "),
        (row % "", 1, "exit status '' "),
        (row % "00", 1, "exit status '00' "),
        (row % "-0", 1, "exit status '-0' "),
        (row % "+3", 1, "exit status '+3' "),
        (row % "3.0", 1, "exit status '3.0' "),
        (row % " 3", 1, "exit status ' 3' "),
        (row % "3 ", 1, "exit status '3 ' "),
        (row % "Timeout", 1, "exit status 'Timeout' "),
        (row % "None", 1, "exit status 'None' "),
        # digits of another script are not the digits str() writes
        (row % "1\u0660", 1, "exit status '1\u0660' "),
        ("tst_new.py\t3\t0.\u0664\tfailed\n", 1, "seconds '0.\u0664' "),
        ("\t3\t0.4\tfailed\n", 1, "no file name"),
        ("tst_new.py\t3\tfast\tfailed\n", 1, "seconds 'fast' "),
        ("tst_new.py\t3\t\tfailed\n", 1, "seconds '' "),
        ("tst_new.py\t3\t-1\tfailed\n", 1, "seconds '-1' "),
        # a file cut off inside the seconds of its last line
        ("tst_ok.py\t0\t0.4\tOK\ntst_new.py\t3\t0.\t", 2, "seconds '0.' "),
        ("tst_ok.py\t0\t0.4\tOK\ntst_new.py\t3\t0.", 2, "3 fields,"),
        # a file named twice, whatever the two lines say
        ("tst_ok.py\t0\t0.1\tOK\ntst_new.py\t0\t0.1\tOK\n\n"
         "tst_new.py\t1\t0.2\tfail\n", 4, "tst_new.py is also on line 2"),
        ("tst_new.py\t1\t0.2\tfail\ntst_new.py\t1\t0.2\tfail\n", 2,
         "tst_new.py is also on line 1"),
        ("\ntst_new.py\t0\t0.1\tOK\ntst_new.py\t1\t0.2\tfail\n", 3,
         "tst_new.py is also on line 2"),
        # the first line that is wrong is named
        ("tst_ok.py\t0\t0.1\tOK\ntst_a.py\tx\t0.1\t\ntst_b.py\n", 2,
         "exit status 'x' ")):
      message = with_baseline(text)
      assert_true(isinstance(message, str), (text, message))
      # the file, the line and what is wrong; where a second line number
      # is given, it ends the message
      start = "%s, line %d: " % (base, line)
      assert_true(message.startswith(start), (start, message))
      if "also on line" in what:
        assert_equal(message, start + what)
      else:
        assert_true(message[len(start):].startswith(what), (what, message))
    # a file that cannot be read, or is not text
    for unreadable in (b"tst_new.py\t3\t0.4\t\xff\xfe\n",):
      message = with_baseline(unreadable)
      assert_true(isinstance(message, str), message)
      assert_in(base, message)
      assert_in("cannot be read", message)
    os.remove(base)
    try:
      rta.main(["baseline=%s" % base], tests_dir=tests,
               log=lambda line: None)
    except ValueError as e:
      assert_in(base, str(e))
      assert_in("cannot be read", str(e))
    else:
      raise AssertionError("a baseline file that is not there")
    # none of the refused baselines let a test file run
    assert_equal(len(runs), 9)
    # read_results refuses the same when it is called itself
    with open(base, "w", encoding="utf-8") as f:
      f.write("tst_new.py\tZERO\t0.4\tOK\n")
    try:
      rta.read_results(base)
    except ValueError as e:
      assert_in("line 1:", str(e))
    else:
      raise AssertionError("a status that is no number")
  finally:
    rta.run_all = saved
    shutil.rmtree(top)


def test_main_runs_the_named_files_and_writes_the_results():
  top, tests = _tests_dir({"tst_ok.py": "print('all fine')\n",
                           "tst_bad.py": "import sys\n"
                                         "print('said before failing')\n"
                                         "sys.stderr.write('an error\\n')\n"
                                         "print('x' * 300)\n"
                                         "raise SystemExit(2)\n"})
  saved = rta._remove
  try:
    out = os.path.join(top, "now.tsv")
    logs = os.path.join(top, "logs")
    status = rta.main(["nproc=2", "out=%s" % out, "log_dir=%s" % logs],
                      tests_dir=tests, log=lambda text: None)
    assert_equal(status, 1)
    assert_equal(rta.failed(rta.read_results(out)), ["tst_bad.py"])
    # Only a failing file's output is kept.
    assert_equal(os.listdir(logs), ["tst_bad.py.txt"])
    with open(os.path.join(logs, "tst_bad.py.txt"), encoding="utf-8") as f:
      assert_equal(sorted(f.read().splitlines()),
                   ["an error", "said before failing", "x" * 300])
    # With that run as the baseline nothing is new.
    status = rta.main(["baseline=%s" % out, "tst_bad.py", "tst_ok.py"],
                      tests_dir=tests, log=lambda text: None)
    assert_equal(status, 0)
    # Names after the options run only those files.
    only = os.path.join(top, "only.tsv")
    status = rta.main(["out=%s" % only, "tst_ok"], tests_dir=tests,
                      log=lambda text: None)
    assert_equal(status, 0)
    assert_equal([r["name"] for r in rta.read_results(only)], ["tst_ok.py"])
    try:
      rta.main(["nprocs=2"], tests_dir=tests, log=lambda text: None)
    except ValueError as e:
      assert_in("nprocs", str(e))
    else:
      raise AssertionError("an option the tool does not know")
    # A working folder and an output file that could not be removed are
    # named, and are not a failure. (Here they are removed, and the tool
    # is told they were not.)
    for gone, lines_expected in ((True, 0), (False, 1)):
      rta._remove = lambda folder, gone=gone: saved(folder) and gone
      lines = []
      status = rta.main(["tst_ok.py"], tests_dir=tests, log=lines.append)
      assert_equal(status, 0)
      named = [l for l in lines if l.startswith("  tst_ok.py: ")]
      assert_equal(len(named), lines_expected)
      for line in named:
        assert_in("run_alone_output_", line)
        assert_equal(len(line.split()), 3, line)
      assert_equal(len([l for l in lines if "Could not be removed" in l]),
                   lines_expected)
  finally:
    rta._remove = saved
    shutil.rmtree(top)


def test_the_tool_as_a_program():
  """A copy of the tool in the temporary tests folder, run as a program."""
  top, tests = _tests_dir({"tst_ok.py": "print('all fine')\n",
                           "tst_bad.py": "raise SystemExit(3)\n"})
  try:
    tool = os.path.join(tests, "run_tests_alone.py")
    shutil.copy(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "run_tests_alone.py"), tool)
    def program(*args):
      done = subprocess.run(
        [sys.executable, tool] + list(args), cwd=top,
        stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, universal_newlines=True)
      return done.returncode, done.stdout
    status, text = program("nproc=2")
    assert_equal(status, 1)
    assert_in("tst_bad.py: exit 3", text)
    assert_in("run by themselves: 2; passed: 1; failed: 1", text)
    status, text = program("tst_ok.py")
    assert_equal(status, 0)
    assert_in("run by themselves: 1; passed: 1; failed: 0", text)
    # The report with a baseline says which group a file is in.
    def baseline(ok, bad):
      rta.write_results(os.path.join(top, "base.tsv"), [
        {"name": "tst_ok.py", "exit": ok, "seconds": "0", "last_line": ""},
        {"name": "tst_bad.py", "exit": bad, "seconds": "0",
         "last_line": ""}])
      return program("baseline=" + os.path.join(top, "base.tsv"))
    status, text = baseline("1", "1")
    assert_equal(status, 0)
    assert_in("Failed in both (1):\n  tst_bad.py: exit 3", text)
    assert_in("Failed in the baseline, passed now (1):\n  tst_ok.py\n", text)
    assert_false("In the baseline" in text or "Not in the" in text)
    status, text = baseline("0", "0")
    assert_equal(status, 1)
    assert_in("Failed now, not in the baseline (1):\n  tst_bad.py: exit 3",
              text)
    assert_false("Failed in" in text)
    rta.write_results(os.path.join(top, "base.tsv"), [
      {"name": "tst_ok.py", "exit": "0", "seconds": "0", "last_line": ""},
      {"name": "tst_gone.py", "exit": "0", "seconds": "0",
       "last_line": ""}])
    status, text = program("baseline=" + os.path.join(top, "base.tsv"))
    assert_equal(status, 1)
    assert_in("Not in the baseline (1):\n  tst_bad.py: exit 3", text)
    assert_in("In the baseline, not run now (1):\n  tst_gone.py\n", text)
    # A file that replaced sys.exit is run once and ends the child.
    count = os.path.join(top, "count.txt")
    with open(os.path.join(tests, "tst_exit.py"), "w",
              encoding="utf-8") as f:
      f.write("import os, sys\n"
              "with open(%r, 'a') as f:\n"
              "  f.write('x')\n"
              "if os.path.getsize(%r) < 3:\n"
              "  sys.exit = lambda *args: None\n"
              "print('went on')\n" % (count, count))
    status, text = program("tst_exit.py")
    assert_equal(status, 0)
    assert_in("mapped", text)
    assert_equal(os.path.getsize(count), 1)
    os.remove(os.path.join(tests, "tst_exit.py"))
    for wrong in ("nprocs=2", "tst_not_there.py"):
      status, text = program(wrong)
      assert_equal((wrong, status), (wrong, 2))
      assert_in(wrong.split("=")[0], text)
      assert_false("Traceback" in text)
    # A baseline that is not as written: status 2, and nothing is run.
    for text_of_baseline, said in (
        ("tst_bad.py", ", line 1: 1 field,"),
        ("tst_bad.py\tZERO\t0.4\tOK\n", ", line 1: exit status 'ZERO' "),
        ("tst_bad.py\t0\t0.1\tOK\ntst_bad.py\t1\t0.2\tfail\n",
         ", line 2: tst_bad.py is also on line 1\n"),
        (None, " cannot be read: ")):
      path = os.path.join(top, "damaged.tsv")
      if text_of_baseline is not None:
        with open(path, "w", encoding="utf-8") as f:
          f.write(text_of_baseline)
      else:
        os.remove(path)
      status, text = program("baseline=" + path)
      assert_equal((said, status), (said, 2))
      assert_in(path + said, text)
      assert_false("Traceback" in text)
      assert_false("run by themselves" in text)
  finally:
    shutil.rmtree(top)


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
