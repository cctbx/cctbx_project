import os
import sys
import tempfile
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
The model statistics with mmtbx.hydrogens.USE_OLD_REDUCE = False in two
processes (geometry_statistics(nproc=2)): an error of the clash analysis
that is not a Sorry is raised in the parent, and the process that had it
prints its traceback (CAUGHT EXCEPTION, as libtbx.easy_mp does for the
other parts), so the failing line is known as with one process. A Sorry
is raised with its message and prints nothing.
The errors with two processes: tst_clashscore2_model_entry_9.py.
'''

message = "probe2 stops here"

class probe2_asserts(object):
  """the run of probe2 for the clashscore replaced by a failing assert"""
  def __enter__(self):
    self.saved = clashscore2.probe_clashscore_manager.run_probe_clashscore
    def run_probe_clashscore(manager, *args, **kwds):
      assert 0, message
    clashscore2.probe_clashscore_manager.run_probe_clashscore = \
      run_probe_clashscore
  def __exit__(self, *args):
    clashscore2.probe_clashscore_manager.run_probe_clashscore = self.saved

def printed_by(call):
  """what call() and its processes write to stdout (the file descriptor:
  the processes are forks), and the error it ends with"""
  error = None
  sys.stdout.flush()
  saved = os.dup(1)
  with tempfile.TemporaryFile(mode="w+") as f:
    os.dup2(f.fileno(), 1)
    try:
      try:
        call()
      except Exception as e:
        error = e
      sys.stdout.flush()
    finally:
      os.dup2(saved, 1)
      os.close(saved)
    f.seek(0)
    return f.read(), error

def test_traceback_of_a_worker():
  """probe2 fails an assert in the process of the clash analysis: the
  parent raises the AssertionError, and the traceback with the failing
  frame is printed, once"""
  def statistics(nproc):
    model = t.model_from_str(t.models[0][1])
    with t.flag_off(), probe2_asserts():
      model.geometry_statistics(fast_clash=False, condensed_probe=False,
        nproc=nproc).clash()
  text, error = printed_by(lambda: statistics(2))
  assert isinstance(error, AssertionError), repr(error)
  assert str(error) == message, str(error)
  assert text.count("CAUGHT EXCEPTION") == 1, text
  assert text.count("Traceback (most recent call last)") == 1, text
  for frame in ("in _compute_part", "in clashscore2_of_model",
                "in run_probe_clashscore", "AssertionError: " + message):
    assert frame in text, (frame, text)
  # one process: the error itself has the frames, and nothing is printed
  text, error = printed_by(lambda: statistics(1))
  assert isinstance(error, AssertionError) and str(error) == message
  assert text == "", text

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_traceback_of_a_worker()
    print("OK")
