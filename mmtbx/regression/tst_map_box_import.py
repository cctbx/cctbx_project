"""
mmtbx.command_line.map_box imports without the Phenix GUI package wxGUI2,
as in an installation of cctbx alone. wxGUI2 is blocked here so that the
test means the same with and without Phenix.
"""
import importlib
import sys

class block_wxGUI2(object):
  def find_spec(self, fullname, path = None, target = None):
    if fullname == "wxGUI2" or fullname.startswith("wxGUI2."):
      raise ImportError("wxGUI2 is blocked in this test")
    return None

def exercise():
  assert "wxGUI2" not in sys.modules, "wxGUI2 was imported before the test"
  sys.meta_path.insert(0, block_wxGUI2())
  importlib.import_module("mmtbx.command_line.map_box")

if __name__ == "__main__":
  exercise()
  print("OK")
