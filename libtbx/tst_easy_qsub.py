"""
The --dry option of libtbx.easy_qsub. The submission is replaced by a recorder,
so no queue is needed: with --dry nothing is submitted or run, without it the
same input is.
"""
from libtbx import easy_run
from libtbx.command_line import easy_qsub
from contextlib import redirect_stdout
from io import StringIO
import os

class recorded_qsub(object):
  """Stands in for easy_run and keeps the qsub commands."""

  # for the fake queue, whose processes inherit this object on Linux
  call = staticmethod(easy_run.call)

  def __init__(self):
    self.commands = []

  def fully_buffered(self, command):
    self.commands.append(command)
    return self

  def show_stdout(self, out):
    print('Your job-array 123.1-2:1 ("tst") has been submitted', file=out)

  def show_stderr(self, out):
    pass

def submit(*options):
  with open("tst_easy_qsub_setpaths.csh", "w") as f:
    f.write("\n")
  with open("tst_easy_qsub_commands.txt", "w") as f:
    f.write("echo 1 > ran_1.txt\necho 2 > ran_2.txt\n")
  qsub = recorded_qsub()
  easy_qsub.easy_run = qsub
  try:
    kwds = easy_qsub.process_args([
      "phenix_source=tst_easy_qsub_setpaths.csh",
      "commands=tst_easy_qsub_commands.txt"]+list(options))
    job_id = easy_qsub.run(**kwds)
  finally:
    easy_qsub.easy_run = easy_run
  return job_id, qsub.commands

def exercise_dry_run():
  # --dry writes the scripts but does not submit them
  job_id, commands = submit("--dry")
  assert commands==[], commands
  assert job_id is None, job_id
  assert os.path.isfile("easy_qsub_qsub_script.sh")
  # without it the same input is submitted once
  job_id, commands = submit()
  assert len(commands)==1, commands
  assert job_id==123, job_id

def exercise_dry_run_fake_queue():
  # the fake queue runs the commands on this machine, but not with --dry
  for filename in ("ran_1.txt", "ran_2.txt"):
    if os.path.exists(filename): os.remove(filename)
  submit("fake_queue=True", "--dry")
  assert not os.path.exists("ran_1.txt")
  submit("fake_queue=True")
  assert os.path.isfile("ran_1.txt") and os.path.isfile("ran_2.txt")

def exercise_qsub_output():
  # what qsub prints is shown, above all why it refused the jobs
  with open("tst_easy_qsub_qsub.py", "w") as f:
    f.write("import sys\n"
      "print('from stdout')\n"
      "print('Unable to run job: job rejected', file=sys.stderr)\n"
      "sys.exit(1)\n")
  with open("tst_easy_qsub_commands.txt", "w") as f:
    f.write("echo 1\n")
  out = StringIO()
  with redirect_stdout(out):
    job_id = easy_qsub.run(phenix_source="tst_easy_qsub_setpaths.csh",
      commands="tst_easy_qsub_commands.txt",
      qsub_cmd="libtbx.python tst_easy_qsub_qsub.py")
  assert job_id is None, job_id
  for expected in ("from stdout", "Unable to run job: job rejected"):
    assert expected in out.getvalue(), out.getvalue()

if __name__=="__main__":
  exercise_dry_run()
  exercise_dry_run_fake_queue()
  exercise_qsub_output()
  print("OK")
