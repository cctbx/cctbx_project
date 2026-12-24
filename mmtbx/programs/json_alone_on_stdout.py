'''
For a program that prints its results as JSON to stdout with json=True
'''
import sys
from libtbx.utils import multi_out

class log_to_stderr_with_json(object):
  '''
  Send what a program logs to stdout to stderr when json=True.

  What the program and its program template print to the logger is then not
  on stdout with the JSON. This is done before the template's custom_init,
  which may print (the Phenix template does). Only stdout is replaced: a
  logger without it (--quiet, a logger of the caller) is left as it is, and
  the other files of a multi_out still get the output. For a Program with a
  json parameter: put this class before the program template in its bases.
  '''
  def custom_init(self):
    if self.params.json: self.logger = _stderr_for_stdout(self.logger)
    super(log_to_stderr_with_json, self).custom_init()

def _stderr_for_stdout(logger):
  '''
  The logger with stderr in the place of stdout: for stdout itself, and for
  a multi_out with stdout among its files (a new multi_out with the same
  other files; stdout is left out if stderr is among them already). Any
  other logger is returned as it is.
  '''
  if logger is sys.stdout: return sys.stderr
  if not isinstance(logger, multi_out): return logger
  files = logger.file_objects
  if not any(f is sys.stdout for f in files): return logger
  has_stderr = any(f is sys.stderr for f in files)
  result = multi_out()
  for label, f, send_to in zip(logger.labels, files, logger.atexit_send_to):
    if f is sys.stdout:
      if has_stderr: continue
      f = sys.stderr
    result.register(label, f, atexit_send_to=send_to)
  return result
