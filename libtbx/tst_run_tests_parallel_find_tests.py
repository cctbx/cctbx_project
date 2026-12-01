import os
import shutil
import tempfile

from libtbx.test_utils import parallel
from libtbx.utils import format_cpu_times


def exercise_find_tests_order():
  """find_tests returns the tests sorted by path, in whatever order the
  file system lists the entries of a directory."""
  top = tempfile.mkdtemp(prefix="tst_find_tests_")
  try:
    expected = []
    for parts in [("tst_b.py",), ("tst_a.py",), ("tst_c.csh",),
                  ("sub_b", "tst_a.sh"), ("sub_b", "tst_z.py"),
                  ("sub_a", "tst_m.py"), ("sub_a", "deeper", "tst_k.py")]:
      path = os.path.join(top, *parts)
      if not os.path.isdir(os.path.dirname(path)):
        os.makedirs(os.path.dirname(path))
      with open(path, "w") as f:
        f.write("\n")
      expected.append(path)
    expected.sort(key=lambda p: p.replace(os.sep, "/"))
    real_walk = os.walk

    def walk_last_first(dir_name):
      # the same entries, each directory listed in reverse order
      for root, dirnames, filenames in real_walk(dir_name):
        dirnames.sort(reverse=True)
        yield root, dirnames, sorted(filenames, reverse=True)

    for walk in (real_walk, walk_last_first):
      os.walk = walk
      try:
        found = parallel.find_tests(top)
      finally:
        os.walk = real_walk
      assert found == expected, "%s:\n%s\nexpected:\n%s" % (
        walk.__name__, "\n".join(found), "\n".join(expected))
  finally:
    shutil.rmtree(top)


def exercise_find_tests_order_windows_paths():
  """find_tests gives the same order with Windows paths as with POSIX
  paths: "sub" before "sub1", although "\\" sorts after "1" and "/"
  before it."""
  import ntpath
  top = tempfile.mkdtemp(prefix="tst_find_tests_")
  windows_top = "C:\\tests"

  def windows_walk(dir_name):
    yield windows_top, ["sub1", "sub"], []
    yield windows_top + "\\sub1", [], ["tst_b.py"]
    yield windows_top + "\\sub", [], ["tst_a.py"]

  real = (os.walk, os.sep, os.path.join)
  os.walk, os.sep, os.path.join = windows_walk, "\\", ntpath.join
  try:
    found = parallel.find_tests(top)
  finally:
    os.walk, os.sep, os.path.join = real
    shutil.rmtree(top)
  expected = ["C:\\tests\\sub\\tst_a.py", "C:\\tests\\sub1\\tst_b.py"]
  assert found == expected, "%s\nexpected:\n%s" % (
    "\n".join(found), "\n".join(expected))


if __name__ == "__main__":
  exercise_find_tests_order()
  exercise_find_tests_order_windows_paths()
  print(format_cpu_times())
  print("OK")
