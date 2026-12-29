'''
clashscore2, ramalyze and cablam with json=True: what the program template
prints to the logger when the program starts (Phenix's template: a notice
when PHENIX_OVERWRITE_ALL is set) is on stderr, and stdout parses as JSON.
Without json=True it is on stdout. Of a logger of the caller, only stdout
is replaced. Each program runs in this process as its command
runs it, with a template that prints a line at the start.
'''
import json
import os
import sys
import tempfile
from io import StringIO
from iotbx.cli_parser import run_program
from libtbx.utils import multi_out
from mmtbx.programs import cablam, clashscore2, ramalyze
from mmtbx.programs.json_alone_on_stdout import _stderr_for_stdout
from mmtbx.regression.tst_clashscore2_json_stdout import with_h

LINE = 'start-up message of the template'

class other_logger(StringIO):
  '''
  A logger that is not a multi_out and has an attribute of that name
  '''
  file_objects = None

def run(module, args, as_json, get_logger=None):
  '''
  (stdout, stderr) of the program of the module on a small model.
  get_logger() gives the logger for the run; it is called when stdout and
  stderr are the ones this function returns.
  '''
  template = module.ProgramTemplate
  def custom_init(self):
    print(LINE, file=self.logger)
  original = template.custom_init
  out, err = sys.stdout, sys.stderr
  try:
    template.custom_init = custom_init
    with tempfile.TemporaryDirectory(prefix='tst_json_alone_on_stdout_') as tmp:
      file_name = os.path.join(tmp, 'start.pdb')
      with open(file_name, 'w') as f: f.write(with_h)
      sys.stdout, sys.stderr = StringIO(), StringIO()
      logger = None
      if get_logger is not None: logger = get_logger()
      run_program(program_class=module.Program,
        args=[file_name, 'json=%s' % as_json] + args, logger=logger,
        hide_parsing_output=True)
      return sys.stdout.getvalue(), sys.stderr.getvalue()
  finally:
    template.custom_init = original
    sys.stdout, sys.stderr = out, err

def check(module, args, key, value):
  result, messages = run(module, args, as_json=True)
  assert LINE not in result, ('json=True, on stdout', result)
  assert json.loads(result)[key] == value, result
  assert messages.count(LINE) == 1, ('json=True, stderr', messages)
  text, messages = run(module, args, as_json=False)
  assert text.count(LINE) == 1, ('json=False, stdout', text)
  assert LINE not in messages, ('json=False, on stderr', messages)
  # loggers of the caller: without stdout, with stdout, with stdout and
  # stderr, stdout itself, not a multi_out
  kept = StringIO()
  def without_stdout():
    log = multi_out()
    log.register('kept', kept)
    return log
  result, messages = run(module, args, True, get_logger=without_stdout)
  assert kept.getvalue().count(LINE) == 1, ('own logger', kept.getvalue())
  assert LINE not in messages, ('own logger, on stderr', messages)
  assert json.loads(result)[key] == value, result
  kept = StringIO()
  def with_stdout():
    log = without_stdout()
    log.register('stdout', sys.stdout)
    return log
  result, messages = run(module, args, True, get_logger=with_stdout)
  assert kept.getvalue().count(LINE) == 1, ('with stdout', kept.getvalue())
  assert messages.count(LINE) == 1, ('with stdout, stderr', messages)
  assert json.loads(result)[key] == value, result
  kept = StringIO()
  def with_both():
    log = with_stdout()
    log.register('stderr', sys.stderr)
    return log
  result, messages = run(module, args, True, get_logger=with_both)
  assert kept.getvalue().count(LINE) == 1, ('with both', kept.getvalue())
  assert messages.count(LINE) == 1, ('with both, stderr', messages)
  assert json.loads(result)[key] == value, result
  result, messages = run(module, args, True, get_logger=lambda: sys.stdout)
  assert messages.count(LINE) == 1, ('stdout itself, stderr', messages)
  assert json.loads(result)[key] == value, result
  kept = other_logger()
  result, messages = run(module, args, True, get_logger=lambda: kept)
  assert kept.getvalue().count(LINE) == 1, ('other logger', kept.getvalue())
  assert LINE not in messages, ('other logger, on stderr', messages)
  assert json.loads(result)[key] == value, result

def test_clashscore2():
  check(clashscore2, ['keep_hydrogens=True'], 'validation_type', 'clashscore')

def test_ramalyze():
  check(ramalyze, [], 'validation_type', 'ramalyze')

def test_cablam():
  check(cablam, [], 'validation_type', 'cablam')

def test_exit_dump():
  '''
  A file of the caller's logger that is written out when the program ends
  is written out once: by the caller's logger, not by its replacement too.
  '''
  kept, target = StringIO(), StringIO()
  log = multi_out()
  log.register('stdout', sys.stdout)
  log.register('kept', kept, atexit_send_to=target)
  result = _stderr_for_stdout(log)
  assert result is not log
  print(LINE, file=kept)
  for logger in (log, result): logger._atexit()
  assert target.getvalue().count(LINE) == 1, ('exit dump', target.getvalue())

def test_one_stream():
  '''
  With stdout and stderr the same object (as libtbx.easy_mp sets them for a
  job), what is logged is still written to it, once.
  '''
  def one_stream():
    sys.stderr = sys.stdout
  result, messages = run(ramalyze, [], True, get_logger=one_stream)
  assert result.count(LINE) == 1, ('one stream', result)
  out, err = sys.stdout, sys.stderr
  try:
    sys.stdout = sys.stderr = both = StringIO()
    kept = StringIO()
    log = multi_out()
    log.register('stdout', sys.stdout)
    log.register('kept', kept)
    print(LINE, file=_stderr_for_stdout(log))
  finally:
    sys.stdout, sys.stderr = out, err
  assert both.getvalue().count(LINE) == 1, ('one stream', both.getvalue())
  assert kept.getvalue().count(LINE) == 1, ('one stream', kept.getvalue())

if __name__ == '__main__':
  test_clashscore2()
  test_ramalyze()
  test_cablam()
  test_exit_dump()
  test_one_stream()
  print('OK')
