"""
Run every test file of the agent by itself, as a nightly run does.

  libtbx.python <tree>/libtbx/langchain/tests/run_tests_alone.py [nproc=4]
      [out=FILE] [baseline=FILE] [log_dir=FOLDER] [time_limit=600]
      [tst_one.py tst_two.py ...]

The suite (run_all_tests.py) imports all test files into one process, after
libtbx has been imported.  A test file whose stand-in modules lack a name,
or hide the real libtbx, passes there and fails when it is run by itself.
This tool starts each tst_*.py of this folder in a fresh process, with libtbx
not imported before it, in an empty working folder of its own, which is
removed afterwards (the report names one that could not be).  It is a check
to run by hand (some minutes); it is not part of the suite or of the nightly
list.  The test files of sub-folders are never run: tests/llm calls language
models.  Nor is tst_utils.py, the tests' shared helper, which is not a test
file (NOT_TEST_FILES; the suite leaves it out too).

Which agent code the files see
  The tree this tool is in.  Where that tree is the one libtbx.langchain is
  imported from (the installation's own checkout), each file is run as
  `libtbx.python file` runs it.  In any other tree (a git worktree, a copy)
  each file is started with libtbx.langchain mapped to this tree, and only
  libtbx.langchain: the rest of libtbx, and every other module, is the
  installation's.  The first line of output says which of the two it is.
  A file started that way finds loaded, beyond what a fresh Python has,
  only importlib.machinery and what that loads itself.

Which failures count
  Without baseline=, any failure: the exit status is 1.  No list of expected
  failures is kept here, because they differ between machines.  To allow for
  failures that master has on the same machine, run this tool in a tree at
  master with out=FILE and give that file as baseline=: the exit status is
  then 1 only for a file that fails now and did not fail there.  The exit
  status is 2 for an option or a file name this tool does not know, for
  a test file whose name out=FILE cannot hold (a tab, a line end), and
  for a baseline that is not as out=FILE writes it (a line cut short, an
  exit status that is no number, a file named on two lines): such a line
  could make a new failure look like one master had, so the file is
  refused, with the line, before any test file is run.

out=FILE writes one line per file: name, exit status ("timeout" for a file
stopped after time_limit seconds), seconds, last line of output.  Only the
process this tool started is stopped then, not one the file started itself.
log_dir=FOLDER keeps the whole output of each failing file.
"""
import importlib.machinery
import os
import sys

PACKAGE = "libtbx.langchain"


class _TreeFinder(object):
  """Find the package libtbx.langchain in one folder.

  Only the package itself. Its modules are found by the ordinary import
  system on the package's path, which is that folder alone: a module the
  folder does not have is not found (the installed copy does not stand in
  for a module the tree deleted), and everything else is as Python does
  it, a probe with importlib.util.find_spec included.

  And only where Python itself finds the package: a test's stand-in for
  libtbx that has no such package is not looked past.
  """

  def __init__(self, folder):
    self.folder = folder

  def find_spec(self, name, path=None, target=None):
    if (name != PACKAGE
        or importlib.machinery.PathFinder.find_spec(name, path) is None):
      return None
    init = os.path.join(self.folder, "__init__.py")
    if os.path.isfile(init):
      spec = importlib.machinery.ModuleSpec(
        name, importlib.machinery.SourceFileLoader(name, init),
        origin=init, is_package=True)
      spec.has_location = True
    else:
      spec = importlib.machinery.ModuleSpec(name, None, is_package=True)
    spec.submodule_search_locations = [self.folder]
    return spec


def _run_from_tree(langchain_dir, path):
  """Run one file as its own program with libtbx.langchain from a tree.

  This is what a child process of this tool does in a tree that is not
  the installed one. The file is the module __main__, as when Python is
  given the file. Before it starts, nothing is loaded beyond what a fresh
  Python has but importlib.machinery and what that loads itself (no
  libtbx, no runpy, none of the modules the tool uses to run files).
  """
  sys.meta_path.insert(0, _TreeFinder(langchain_dir))
  # As Python does it for a file it is given: the folder the file is
  # really in, with links followed.
  sys.path[0] = os.path.dirname(os.path.realpath(path))
  sys.argv = [path]
  with open(path, "rb") as f:
    code = compile(f.read(), path, "exec", dont_inherit=True)
  tool = sys.modules["__main__"]  # kept: this function is running in it
  main = type(sys)("__main__")
  main.__file__ = path
  main.__loader__ = importlib.machinery.SourceFileLoader("__main__", path)
  main.__cached__ = None
  main.__builtins__ = sys.modules["builtins"]
  sys.modules["__main__"] = main
  exec(code, main.__dict__)
  del tool


if (__name__ == "__main__" and len(sys.argv) == 4
    and sys.argv[1] == "--from-tree"):
  # A child of this tool. It runs its file and ends here, before the
  # imports the tool itself needs: a module loaded before the file starts
  # could hide a fault of the file, as libtbx would.
  _run_from_tree(sys.argv[2], sys.argv[3])
  raise SystemExit(0)  # not sys.exit: the file may have replaced it

import importlib.util
import re
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FIELDS = ("name", "exit", "seconds", "last_line")
# Files named like test files that are not: helpers the test files import.
# The suite has the same list (NOT_TEST_FILES of run_all_tests.py, there
# without ".py").
NOT_TEST_FILES = ("tst_utils.py",)
OPTIONS = ("nproc", "out", "baseline", "log_dir", "time_limit")


def test_files(tests_dir, names=None):
  """List the test files to run.

  Parameters
  ----------
  tests_dir : str
      The tests folder.
  names : list of str, optional
      Run only these (with or without ".py"). Default: every tst_*.py.

  Returns
  -------
  list of str
      File names, sorted. Only files of the folder itself: a sub-folder's
      test files are never run, nor is a link to a file elsewhere, nor
      a helper (NOT_TEST_FILES).

  Raises
  ------
  ValueError
      If a name is not a test file of the folder.
  """
  real_dir = os.path.realpath(tests_dir)
  def in_the_folder(name):
    real = os.path.realpath(os.path.join(tests_dir, name))
    return os.path.isfile(real) and os.path.dirname(real) == real_dir
  found = sorted(n for n in os.listdir(tests_dir)
                 if n.startswith("tst_") and n.endswith(".py")
                 and n not in NOT_TEST_FILES and in_the_folder(n))
  if not names:
    return found
  wanted = [n if n.endswith(".py") else n + ".py" for n in names]
  unknown = [n for n in wanted if n not in found]
  if unknown:
    raise ValueError("not a test file of %s: %s"
                     % (tests_dir, ", ".join(unknown)))
  return sorted(set(wanted))


def tree_is_installed(tests_dir):
  """Say whether libtbx.langchain is imported from the tree of tests_dir.

  libtbx is located, not imported.

  Parameters
  ----------
  tests_dir : str
      The tests folder (<tree>/libtbx/langchain/tests).

  Returns
  -------
  bool or None
      None where there is no libtbx at all.
  """
  try:
    spec = importlib.util.find_spec("libtbx")
  except ValueError:  # a stand-in libtbx in sys.modules has no spec
    spec = None
  if spec is None or not spec.origin:
    return None
  installed = os.path.join(os.path.dirname(spec.origin), "langchain")
  return (os.path.realpath(installed)
          == os.path.realpath(os.path.dirname(tests_dir)))


def _last_line(text):
  lines = [l.strip() for l in text.splitlines() if l.strip()]
  return " ".join(lines[-1].split())[:200] if lines else ""


def _remove(path):
  """Remove a working folder, or the file an output went to, and say
  whether it is gone.

  Nothing is repaired: no permission is changed, and a link or a file in
  a folder's place is removed as what it is. What stays is named in the
  report.
  """
  try:
    if os.path.isdir(path) and not os.path.islink(path):
      shutil.rmtree(path, ignore_errors=True)
    else:
      os.unlink(path)
  except OSError:
    pass
  return not os.path.lexists(path)


def run_one(tests_dir, name, from_tree, time_limit=600, log_dir=None):
  """Run one test file by itself in an empty folder of its own.

  Parameters
  ----------
  tests_dir : str
      The tests folder.
  name : str
      The file's name.
  from_tree : bool
      Map libtbx.langchain to the tree of tests_dir.
  time_limit : float
      Seconds after which the file is stopped.
  log_dir : str, optional
      Folder that gets the whole output of a failing file.

  Returns
  -------
  dict
      name, exit ("0", another status, or "timeout"), seconds, last_line,
      and left_behind: the working folder and the file the output went to,
      whichever could not be removed, otherwise "".
  """
  tests_dir = os.path.abspath(tests_dir)
  path = os.path.join(tests_dir, name)
  if from_tree:
    command = [sys.executable, os.path.abspath(__file__), "--from-tree",
               os.path.dirname(os.path.abspath(tests_dir)), path]
  else:
    command = [sys.executable, path]
  env = dict(os.environ)
  env["PYTHONDONTWRITEBYTECODE"] = "1"
  # The output goes to a file, not a pipe: a process the test left
  # running would keep a pipe open, and the test would not count as
  # ended until that process ends. The file is read through a second
  # opening of it: such a process may still be writing through the first,
  # and reading there would move the place it writes to.
  handle = output = folder = None
  start = time.time()
  try:
    handle, output = tempfile.mkstemp(prefix="run_alone_output_")
    folder = tempfile.mkdtemp(prefix="run_alone_")
    try:
      done = subprocess.run(
        command, cwd=folder, env=env, stdin=subprocess.DEVNULL,
        stdout=handle, stderr=subprocess.STDOUT, timeout=time_limit)
      status = str(done.returncode)
    except subprocess.TimeoutExpired:
      status = "timeout"
    seconds = time.time() - start
    with open(output, "rb") as f:
      text = f.read().decode("utf-8", "replace")
  finally:
    if handle is not None:
      os.close(handle)
    left = [path for path in (folder, output)
            if path is not None and not _remove(path)]
  if status != "0" and log_dir:
    with open(os.path.join(log_dir, name + ".txt"), "w",
              encoding="utf-8") as f:
      f.write(text)
  return {"name": name, "exit": status, "seconds": "%.1f" % seconds,
          "last_line": _last_line(text),
          "left_behind": " ".join(left)}


def run_all(tests_dir, names=None, nproc=4, from_tree=None, time_limit=600,
            log_dir=None):
  """Run the test files, nproc at a time.

  Parameters
  ----------
  tests_dir : str
      The tests folder.
  names : list of str, optional
      Run only these.
  nproc : int
      Files run at the same time.
  from_tree : bool, optional
      Default: True where the tree of tests_dir is not the installed one.
  time_limit : float
      Seconds after which a file is stopped.
  log_dir : str, optional
      Folder that gets the whole output of each failing file.

  Returns
  -------
  list of dict
      One per file, in the order of the names (see run_one).
  """
  tests_dir = os.path.abspath(tests_dir)
  if from_tree is None:
    from_tree = tree_is_installed(tests_dir) is False
  if log_dir and not os.path.isdir(log_dir):
    os.makedirs(log_dir)
  files = test_files(tests_dir, names)
  with ThreadPoolExecutor(max_workers=max(1, int(nproc))) as pool:
    return list(pool.map(
      lambda name: run_one(tests_dir, name, from_tree,
                           time_limit=time_limit, log_dir=log_dir),
      files))


def failed(results):
  """Names of the files that did not end with status 0, sorted."""
  return sorted(r["name"] for r in results if r["exit"] != "0")


def compare(results, baseline):
  """Sort this run's files by what a baseline run of them gave.

  Parameters
  ----------
  results, baseline : list of dict
      As run_all returns and read_results reads.

  Returns
  -------
  dict
      Sorted lists of names: new_failures (fail now; passed in the
      baseline or were not in it), failed_in_both, fixed, not_in_baseline,
      not_run_now.
  """
  now = dict((r["name"], r["exit"]) for r in results)
  then = dict((r["name"], r["exit"]) for r in baseline)
  bad_now = set(failed(results))
  bad_then = set(n for n, e in then.items() if e != "0")
  return {
    "new_failures": sorted(bad_now - bad_then),
    "failed_in_both": sorted(bad_now & bad_then),
    "fixed": sorted(n for n in bad_then if now.get(n) == "0"),
    "not_in_baseline": sorted(set(now) - set(then)),
    "not_run_now": sorted(set(then) - set(now)),
  }


def exit_status(results, baseline=None):
  """1 for a new failure with a baseline, for any failure without one."""
  if baseline is None:
    return 1 if failed(results) else 0
  return 1 if compare(results, baseline)["new_failures"] else 0


def write_results(path, results):
  """Write one tab-separated line per file: the FIELDS, in their order.

  The file name is written as it is, so that two files never share a
  line's name; in the other fields each run of white space becomes one
  space.

  Raises
  ------
  ValueError
      For a file name with a tab or a line end, which a line cannot hold.
      Nothing is written then.
  """
  for r in results:
    if any(c in r["name"] for c in "\t\n\r"):
      raise ValueError("%s is not written: the file name %r has a tab or "
                       "a line end" % (path, r["name"]))
  with open(path, "w", encoding="utf-8") as f:
    for r in results:
      f.write("\t".join(
        [r["name"]]
        + [" ".join(str(r[k]).split()) for k in FIELDS[1:]]) + "\n")


def read_results(path):
  """Read a file that write_results wrote, and nothing else.

  The file may be a baseline, which decides whether a failure is new, so
  nothing in it is guessed.  Empty lines are passed over.

  Parameters
  ----------
  path : str
      The file.

  Returns
  -------
  list of dict
      One per line, with the FIELDS as keys and text as values.

  Raises
  ------
  ValueError
      If the file cannot be read as UTF-8 text, or at the first line that
      does not have the four FIELDS, has no file name, has an exit status
      that is neither a whole number as str() writes it nor "timeout",
      has seconds that are no number, or names a file an earlier line
      named.  The message has the file and the number of the line.
  """
  try:
    with open(path, encoding="utf-8") as f:
      lines = f.read().split("\n")
  except (OSError, UnicodeError) as e:
    raise ValueError("%s cannot be read: %s" % (path, e))
  results = []
  first_line = {}
  for number, line in enumerate(lines, 1):
    if not line:
      continue
    def wrong(what):
      return ValueError("%s, line %d: %s" % (path, number, what))
    cells = line.split("\t")
    if len(cells) != len(FIELDS):
      raise wrong("%d field%s, not the %d of a results line (%s)"
                  % (len(cells), "" if len(cells) == 1 else "s",
                     len(FIELDS), ", ".join(FIELDS)))
    row = dict(zip(FIELDS, cells))
    if not row["name"]:
      raise wrong("no file name")
    if not (row["exit"] == "timeout"
            or re.fullmatch("0|-?[1-9][0-9]*", row["exit"])):
      raise wrong("exit status %r is neither a whole number nor timeout"
                  % row["exit"])
    if not re.fullmatch(r"[0-9]+(\.[0-9]+)?", row["seconds"]):
      raise wrong("seconds %r is not a number" % row["seconds"])
    if row["name"] in first_line:
      raise wrong("%s is also on line %d"
                  % (row["name"], first_line[row["name"]]))
    first_line[row["name"]] = number
    results.append(row)
  return results


def main(args, tests_dir=HERE, log=print):
  """Run the files and report.

  Parameters
  ----------
  args : list of str
      option=value settings (OPTIONS) and the names of files to run.
  tests_dir : str
      The tests folder. Default: the folder of this file.
  log : callable
      Gets each line of the report.

  Returns
  -------
  int
      The exit status (see exit_status).

  Raises
  ------
  ValueError
      For an option this tool does not have, a name that is not a test
      file of the folder, a baseline that read_results refuses, or a
      file name that write_results refuses.
  """
  options = {"nproc": "4", "time_limit": "600"}
  names = []
  for arg in args:
    if "=" in arg:
      key, value = arg.split("=", 1)
      if key not in OPTIONS:
        raise ValueError("no such option: %s (there are: %s)"
                         % (key, ", ".join(OPTIONS)))
      options[key] = value
    else:
      names.append(arg)
  installed = tree_is_installed(tests_dir)
  tree = os.path.dirname(os.path.abspath(tests_dir))
  if installed is None:
    log("No libtbx here: each file is run as it is.")
  elif installed:
    log("The tree is the installed one: each file is run as it is.")
  else:
    log("The tree is not the installed one: %s is mapped to %s"
        % (PACKAGE, tree))
  baseline = None
  if options.get("baseline"):
    baseline = read_results(options["baseline"])
  results = run_all(
    tests_dir, names=names, nproc=int(options["nproc"]),
    time_limit=float(options["time_limit"]),
    log_dir=options.get("log_dir"))
  if options.get("out"):
    write_results(options["out"], results)
  by_name = dict((r["name"], r) for r in results)
  def show(title, group):
    if group:
      log("%s (%d):" % (title, len(group)))
      for name in group:
        r = by_name.get(name)
        log("  %s%s" % (name, (": exit %s | %s" % (r["exit"],
                                                  r["last_line"]))
                        if r and r["exit"] != "0" else ""))
  if baseline is None:
    show("Failed", failed(results))
  else:
    c = compare(results, baseline)
    show("Failed now, not in the baseline", c["new_failures"])
    show("Failed in both", c["failed_in_both"])
    show("Failed in the baseline, passed now", c["fixed"])
    show("Not in the baseline", c["not_in_baseline"])
    show("In the baseline, not run now", c["not_run_now"])
  show("Could not be removed (not a failure)",
       ["%s: %s" % (r["name"], r["left_behind"]) for r in results
        if r.get("left_behind")])
  log("Test files run by themselves: %d; passed: %d; failed: %d"
      % (len(results), len(results) - len(failed(results)),
         len(failed(results))))
  return exit_status(results, baseline)


if __name__ == "__main__":
  try:
    sys.exit(main(sys.argv[1:]))
  except ValueError as e:
    print("run_tests_alone.py: %s" % e)
    sys.exit(2)
