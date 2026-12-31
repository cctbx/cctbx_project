import os
import pickle
import tempfile
from iotbx.data_manager import DataManager
from libtbx import easy_run
from libtbx.utils import null_out, Sorry
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
The Sorry of H placement. clashscore2.check_and_add_hydrogen() raises it as
it is, so mmtbx.clashscore2 ends with one "Sorry:" line.
clashscore2.clashscore2_of_model() raises hydrogen_placement_error in its
place, without the first error chained to it; that class after
reset_module(), as the callback of the GUI sends it.
No H placed in the statistics and in MolProbity:
tst_clashscore2_model_entry_5.py. Two processes: _9.
'''

def test_placement_raises_plain_sorry():
  """a residue without restraints: check_and_add_hydrogen() raises Sorry
  itself"""
  dm = DataManager(["model"])
  dm.process_model_str("model", t.models[2][1])
  try:
    clashscore2.check_and_add_hydrogen(
      probe_parameters=hydrogens.default_probe_phil(),
      data_manager_model=dm.get_model(), nuclear=False, keep_hydrogens=True,
      do_flips=False, log=null_out())
  except Sorry as e:
    assert type(e) is Sorry, type(e)
    assert "UNL" in str(e), str(e)
  else:
    raise AssertionError("H placed on a residue without restraints")

def test_command_prints_one_sorry_line():
  """mmtbx.clashscore2 on the peptide with UNL, H to be placed: the message
  once, on a line that starts with Sorry"""
  with tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "unl.pdb")
    with open(file_name, "w") as f:
      f.write(t.models[1][1])
    result = easy_run.fully_buffered(
      'mmtbx.clashscore2 "%s" keep_hydrogens=False' % file_name)
  lines = result.stdout_lines + result.stderr_lines
  assert result.return_code != 0, lines
  message = [l for l in lines if "Restraints were not found" in l]
  assert len(message) == 1 and message[0].startswith("Sorry:"), lines
  assert not [l for l in lines if "During handling" in l or
              "Traceback" in l or "hydrogen_placement_error" in l], lines

def test_entry_raises_placement_error():
  """H placement fails in clashscore2_of_model(): hydrogen_placement_error
  with the message, nothing chained. After reset_module() (the callback of
  the GUI calls it before it sends an exception) it is pickled and read
  back as a Sorry of that class"""
  error_class = clashscore2.hydrogen_placement_error
  saved = hydrogens.place_and_optimize_hydrogens
  def stop(*args, **kwds):
    raise Sorry("no H")
  try:
    hydrogens.place_and_optimize_hydrogens = stop
    clashscore2.clashscore2_of_model(t.model_from_str(t.models[0][1]))
  except Sorry as e:
    assert type(e) is error_class, type(e)
    assert str(e) == "no H", str(e)
    assert e.__cause__ is None and e.__suppress_context__
    module = error_class.__module__
    try:
      e.reset_module()
      assert error_class.__module__ == clashscore2.__name__, (
        error_class.__module__)
      back = pickle.loads(pickle.dumps(e))
    finally:
      error_class.__module__ = module
    assert type(back) is error_class
    assert isinstance(back, Sorry)
    assert str(back) == "no H", str(back)
  else:
    raise AssertionError("no error without H placement")
  finally:
    hydrogens.place_and_optimize_hydrogens = saved
  # Sorry itself is as it was
  assert Sorry.__orig_module__ == "libtbx.utils"

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_placement_raises_plain_sorry()
    test_command_prints_one_sorry_line()
    test_entry_raises_placement_error()
    print("OK")
