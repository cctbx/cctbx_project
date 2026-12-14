"""
reduce2 copies its input only when flipkins are requested (the flipkin passes
restart from that copy): the copy cost 50 to 100 MiB on a model of 80,000
heavy atoms.

1. Default add makes no copy of the input in Program.run(); the model in the
   data manager is not changed, and a second run in the same process gives the
   same file.
2. With add_flip_movers=True and a flipkin directory the copy is made and both
   flipkin files are written; the model written is the one of the run without
   the flipkin directory.
3. approach=optimize with a floating H in the input, without flipkins (no
   snapshot to remove it from) and with them.
"""
from __future__ import absolute_import, division, print_function
import os, sys, shutil, tempfile
from io import StringIO
import mmtbx.model
from libtbx.utils import null_out
from iotbx.cli_parser import CCTBXParser
from mmtbx.programs import reduce2
from mmtbx.regression.tst_reduce2_protonation import frag_two_his_str

PREFIX = "tst_reduce2_input_copy"

def run(prefix, fn, args):
  """One run in this process. Returns the task, the output file's text, the
  description, the log and the number of model copies made in Program.run()."""
  copies = []
  original = mmtbx.model.manager.deep_copy
  def counted(self):
    frame = sys._getframe(1)
    if (frame.f_code.co_name == "run" and
        os.path.basename(frame.f_code.co_filename).startswith("reduce2.py")):
      copies.append(1)
    return original(self)
  log = StringIO()
  parser = CCTBXParser(program_class=reduce2.Program, logger=null_out())
  parser.parse_args([fn, "output.filename=%s.pdb" % prefix,
    "output.description_file_name=%s.txt" % prefix, "output.overwrite=True"] +
    args)
  task = reduce2.Program(parser.data_manager, parser.working_phil.extract(),
    master_phil=parser.master_phil, logger=log)
  input_model = task.data_manager.get_model()
  before = atom_records(input_model)
  task.validate()
  mmtbx.model.manager.deep_copy = counted
  try:
    task.run()
  finally:
    mmtbx.model.manager.deep_copy = original
  # the caller's model
  assert task.data_manager.get_model() is input_model
  assert atom_records(input_model) == before
  with open(prefix + ".pdb") as f: text = f.read()
  with open(prefix + ".txt") as f: description = f.read()
  return task, text, description, log.getvalue(), len(copies)

def atom_records(model):
  return [(a.id_str(), a.xyz, a.occ, a.b, a.element)
          for a in model.get_hierarchy().atoms()]

def write(name, text):
  with open(name, "w") as f: f.write(text)
  return name

def flipkin_folder(root, name):
  # a new one under the test's own temporary root
  return tempfile.mkdtemp(prefix=name + "_", dir=root)

def kin_files(folder):
  return sorted(f for f in os.listdir(folder) if f.endswith(".kin"))

def test_default_makes_no_copy():
  fn = write(PREFIX + "_in.pdb", frag_two_his_str())
  task, first, description, log, copies = run(PREFIX + "_1", fn, [])
  assert copies == 0, copies
  assert " H" in first
  # a second run in the same process
  task, second, description, log, copies = run(PREFIX + "_2", fn, [])
  assert copies == 0, copies
  assert second == first
  # add_flip_movers alone writes no flipkins: no copy either
  task, text, description, log, copies = run(PREFIX + "_3", fn,
    ["add_flip_movers=True"])
  assert copies == 0, copies
  assert "Producing flipkins" not in log

def test_flipkins_restart_from_the_input():
  # all folders of this test are under a temporary root of its own
  root = tempfile.mkdtemp()
  try: flipkins_restart_from_the_input(root)
  finally: shutil.rmtree(root)

def flipkins_restart_from_the_input(root):
  fn = write(PREFIX + "_in.pdb", frag_two_his_str())
  task, plain, description, log, copies = run(PREFIX + "_flip0", fn,
    ["add_flip_movers=True"])
  # a file beside the flipkin folder, in a folder of the name used before
  os.mkdir(os.path.join(root, PREFIX + "_kin"))
  note_text = "not a flipkin\n"
  note = write(os.path.join(root, PREFIX + "_kin", "note.txt"), note_text)
  folder = flipkin_folder(root, PREFIX + "_kin")
  # after a run without flipkins in the same process
  task, text, description, log, copies = run(PREFIX + "_flip1", fn,
    ["add_flip_movers=True", "output.flipkin_directory=" + folder])
  # the snapshot, and one copy of it per flipkin pass (2 kinds, 2 passes each)
  assert copies == 5, copies
  assert "Producing flipkins" in log
  assert len(kin_files(folder)) == 2, kin_files(folder)
  for name in kin_files(folder):
    with open(os.path.join(folder, name)) as f: kin = f.read()
    assert "@kinemage" in kin and "@vectorlist" in kin, name
  assert text == plain
  shutil.rmtree(folder)
  with open(note) as f: assert f.read() == note_text

def test_optimize_floating_h():
  root = tempfile.mkdtemp()
  try: optimize_floating_h(root)
  finally: shutil.rmtree(root)

def optimize_floating_h(root):
  # a H 8 A from every atom: no covalent partner, removed before the Optimizer
  fn = write(PREFIX + "_in.pdb", frag_two_his_str())
  task, added, description, log, copies = run(PREFIX + "_h", fn, [])
  lines = added.splitlines()
  last = [l for l in lines if l.startswith("ATOM")][-1]
  x, y, z = float(last[30:38]), float(last[38:46]), float(last[46:54])
  floating = (last[:12] + " HXX" + last[16:30] +
    "%8.3f%8.3f%8.3f" % (x + 8, y + 8, z + 8) + last[54:76] + " H")
  i = lines.index(last)
  fn2 = write(PREFIX + "_float.pdb", "\n".join(lines[:i + 1] + [floating] +
    lines[i + 1:]) + "\n")
  task, text, description, log, copies = run(PREFIX + "_opt", fn2,
    ["approach=optimize"])
  assert copies == 0, copies
  assert " HXX" not in text
  assert "HXX" in description, description
  folder = flipkin_folder(root, PREFIX + "_optkin")
  task, text2, description, log, copies = run(PREFIX + "_optflip", fn2,
    ["approach=optimize", "add_flip_movers=True",
     "output.flipkin_directory=" + folder])
  assert copies >= 1, copies
  assert " HXX" not in text2
  # the fragment's His have their H: only the Asn/Gln flipkin is made
  assert len(kin_files(folder)) >= 1, kin_files(folder)
  for name in kin_files(folder):
    with open(os.path.join(folder, name)) as f: assert "HXX" not in f.read()

if __name__ == "__main__":
  test_default_makes_no_copy()
  test_flipkins_restart_from_the_input()
  test_optimize_floating_h()
  print("OK")
