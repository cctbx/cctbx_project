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
  the other files of a multi_out still get the output. For a Program that
  prints its JSON with print() to stdout, not to self.logger (JSON printed
  to the logger would go to stderr too): put this class before the program
  template in its bases.
  '''
  def custom_init(self):
    if self.params.json: self.logger = _stderr_for_stdout(self.logger)
    super(log_to_stderr_with_json, self).custom_init()

def _stderr_for_stdout(logger):
  '''
  The logger with stderr in the place of stdout: for stdout itself, and for
  a multi_out with stdout among its files (a new multi_out with the same
  other files; stdout is left out if stderr is among them already). A file
  that the given multi_out writes out when the program ends is still written
  out by it, not by the new one. Any other logger is returned as it is.
  '''
  if logger is sys.stdout: return sys.stderr
  if not isinstance(logger, multi_out): return logger
  files = logger.file_objects
  if not any(f is sys.stdout for f in files): return logger
  has_stderr = any(f is sys.stderr and f is not sys.stdout for f in files)
  result = multi_out()
  for label, f in zip(logger.labels, files):
    if f is sys.stdout:
      if has_stderr: continue
      f = sys.stderr
    result.register(label, f)
  return result
