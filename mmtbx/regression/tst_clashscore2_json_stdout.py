'''
mmtbx.clashscore2 and mmtbx.undowser2_validation with json=True, as commands:
stdout is the JSON alone, whatever is done with the H. The verbose lines, the
report of placement and the CCD reader's message are on stderr.
'''
import json
import os
import tempfile
from libtbx import easy_run
from mmtbx.regression import tst_clashscore2_ccd_ligand as ccd
from mmtbx.regression.tst_reduce_switch import pdb_str

water = '''\
HETATM   16  O   HOH A 101       4.000   4.000   4.000  1.00 20.00           O
'''
water_h = '''\
HETATM   17  H1  HOH A 101       4.000   4.000   4.960  1.00 20.00           H
HETATM   18  H2  HOH A 101       3.070   4.000   3.760  1.00 20.00           H
'''
# 3 residues and a water; with_h: only the water has its H
no_h = pdb_str.replace('TER\n', 'TER\n' + water)
with_h = pdb_str.replace('TER\n', 'TER\n' + water + water_h)

ADDING = 'Trimming and adding hydrogens with mmtbx.reduce2...'
ADDED = 'Number of hydrogen atoms added to the input model: 15'
ANY_ADDED = ADDED[:-2]
TRIMMED = 'Number of hydrogen atoms trimmed from input model: 2'
KEPT = 'Using input model H/D atoms...'
ELECTRON = 'Using electron cloud x-H distances and vdW radii'
NUCLEAR = 'Using nuclear cloud x-H distances and vdW radii'
PROBE = 'Finding clashes with mmtbx.probe2...'
READER = 'Could not read CCD entry FCO: '
SORRY = 'Sorry: Restraints were not found for the following residues: FCO'

def run_text(command, name, model_str, *args):
  '''
  (return code, stdout, stderr lines) of the command on the model. The
  command runs in a temporary directory with the model file.
  '''
  file_name = name + '.pdb'
  with tempfile.TemporaryDirectory(
      prefix='tst_clashscore2_json_stdout_') as tmp:
    with open(os.path.join(tmp, file_name), 'w') as f: f.write(model_str)
    result = easy_run.fully_buffered(' '.join(
      [command, file_name] + list(args)), cwd=tmp)
  return (result.return_code, '\n'.join(result.stdout_lines),
    [l.rstrip() for l in result.stderr_lines])

def run(command, name, model_str, *args):
  '''
  The same with json=True
  '''
  return run_text(command, name, model_str, 'json=True', *args)

def starting(messages, start):
  return [l for l in messages if l.startswith(start)]

def check(command, name, model_str, args, expected, absent=(), once=()):
  '''
  The run finishes, the whole stdout is one JSON document, each line of
  expected is on stderr once, and one line starts with each of once; the JSON
  and lines that start as absent are not there.
  '''
  code, printed, messages = run(command, name, model_str, *args)
  assert code == 0, (code, messages)
  result = json.loads(printed)
  for line in expected:
    assert messages.count(line) == 1, (line, messages)
  for start in once:
    assert len(starting(messages, start)) == 1, (start, messages)
  for start in absent:
    assert not starting(messages, start), (start, messages)
  assert not [l for l in messages if 'validation_type' in l], messages
  return result

def test_h_added():
  result = check('mmtbx.clashscore2', 'added', no_h, (),
    (ELECTRON, ADDING, ADDED, PROBE), (KEPT, TRIMMED[:-1]))
  assert result['validation_type'] == 'clashscore', result

def test_h_added_quiet():
  check('mmtbx.clashscore2', 'quiet', no_h, ('verbose=False',),
    (ADDED,), (ELECTRON, ADDING, PROBE))

def test_h_kept():
  check('mmtbx.clashscore2', 'kept', with_h, ('keep_hydrogens=True',),
    (ELECTRON, KEPT, PROBE), (ADDING, ANY_ADDED))

def test_h_trimmed_and_added():
  check('mmtbx.clashscore2', 'trimmed', with_h, (),
    (ELECTRON, ADDING, TRIMMED, ADDED, PROBE), (KEPT,))

def test_nuclear():
  check('mmtbx.clashscore2', 'nuclear', no_h, ('nuclear=True',),
    (NUCLEAR, ADDING, ADDED, PROBE), (ELECTRON,))

def test_text_mode():
  '''
  Without json=True the lines stay on stdout, before the result
  '''
  code, printed, messages = run_text('mmtbx.clashscore2', 'text', no_h)
  assert code == 0, (code, messages)
  printed = [l.rstrip() for l in printed.splitlines()]
  for line in (ELECTRON, ADDING, ADDED, PROBE):
    assert printed.count(line) == 1, (line, printed)
    assert line not in messages, (line, messages)
  assert len(starting(printed, 'clashscore = ')) == 1, printed
  assert printed.index(PROBE) < printed.index(
    starting(printed, 'clashscore = ')[0]), printed

def test_ccd_reader_message():
  '''
  FCO: the CCD reader cannot use its entry, and placement asks it first
  '''
  check('mmtbx.clashscore2', 'fco', ccd.pdb_fco,
    ('ignore_missing_restraints=True', 'verbose=False'), (), once=(READER,))

def test_ccd_reader_message_two_models():
  '''
  The same in a file with two MODELs, which are placed one at a time
  '''
  lines = ccd.pdb_fco.strip().splitlines()
  atoms = [l for l in lines if l.startswith('HETATM')]
  two = '\n'.join(lines[:1] + ['MODEL        1'] + atoms + ['ENDMDL',
    'MODEL        2'] + atoms + ['ENDMDL', 'END']) + '\n'
  check('mmtbx.clashscore2', 'fco_two', two,
    ('ignore_missing_restraints=True', 'verbose=False'), (), once=(READER,))

def test_sorry():
  '''
  No restraints for FCO: the run stops, with nothing on stdout
  '''
  for command in ('mmtbx.clashscore2', 'mmtbx.undowser2_validation'):
    code, printed, messages = run(command, 'sorry', ccd.pdb_fco)
    assert code == 1, (command, code, messages)
    assert printed == '', (command, printed)
    assert len(starting(messages, READER)) == 1, (command, messages)
    assert messages.count(SORRY) == 1, (command, messages)

def test_undowser2():
  '''
  A control: the JSON of undowser2 was alone on stdout before too
  '''
  result = check('mmtbx.undowser2_validation', 'undowser2', no_h, (), ())
  assert result['validation_type'] == 'undowser', result

if __name__ == '__main__':
  test_h_added()
  test_h_added_quiet()
  test_h_kept()
  test_h_trimmed_and_added()
  test_nuclear()
  test_text_mode()
  test_undowser2()
  if ccd.available('FCO'):
    test_ccd_reader_message()
    test_ccd_reader_message_two_models()
    test_sorry()
  print('OK')
