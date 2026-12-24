import json
import os
import pickle
import shutil
import sys
import tempfile
import iotbx.pdb
from io import StringIO
from iotbx.cli_parser import run_program
from mmtbx.programs import clashscore2 as clashscore2_program
from mmtbx.validation import clashscore2
from mmtbx.regression.tst_clashscore2_ccd_ligand import fco_reader_reset
from mmtbx.regression.tst_clashscore2_unrestrained_residue import (
  N6_CLASHES, ala, atom_names, cryst1, fco, from_ccd, left_out, one_atom,
  pdb_ala, pdb_fco_ala, pdb_ions, rna, rna_lines, run_class, water,
  x1_named_a)

'''
clashscore2 on residues without restraints (see
tst_clashscore2_unrestrained_residue.py): which residues are reported, and
the text, the JSON and the program.
'''

def test_same_name_two_answers():
  '''The library answers per residue name and atom names: a one-atom group
  named A has no entry, the nucleotide A has one. The nucleotide keeps its
  clashes whichever of the two comes first. The one-atom group is reported
  only where placement finds no restraints for it either: it finds the
  entry A of the CCD when it can read the CCD.'''
  expected = [] if from_ccd('A') else [('A', 'B', '2', 0)]
  for body in (x1_named_a + rna, rna + x1_named_a):
    cs = run_class(cryst1 + body + water + 'END\n', keep_hydrogens=True,
      ignore_missing_restraints=True)
    assert atom_names(cs) == N6_CLASHES, atom_names(cs)
    assert left_out(cs) == expected, left_out(cs)
    assert abs(cs.get_clashscore() - 3000. / 23) < 1.e-6, cs.get_clashscore()

def test_one_group_of_a_residue_unknown():
  '''A residue with a blank group that alone has no answer from the library
  (one atom with an unknown name) and the alternatives A and B, which have
  one: the residue has restraints and keeps its clashes.'''
  def in_altloc(line, altloc, dx):
    return (line[:16] + altloc + line[17:30]
      + '%8.3f' % (float(line[30:38]) + dx) + line[38:54] + '  0.50'
      + line[60:])
  x1 = one_atom.replace('UNL B   2', '  A R   1').replace('HETATM', 'ATOM  ')
  body = x1 + ''.join(in_altloc(l, altloc, dx) + '\n'
    for altloc, dx in (('A', 0.), ('B', 0.2)) for l in rna_lines)
  cs = run_class(cryst1 + body + water + 'END\n', keep_hydrogens=True,
    ignore_missing_restraints=True)
  assert atom_names(cs) == sorted(N6_CLASHES * 2), atom_names(cs)
  assert sorted(set(a.altloc.strip() for c in cs.results
    for a in c.atoms_info)) == ['A', 'B']
  assert cs.residues_without_restraints == {}, cs.residues_without_restraints

def test_two_models_one_with_the_residue():
  '''Two MODELs, FCO in the second only: the residue and its count belong
  to that MODEL, in the result, the text and the JSON'''
  body = ala + water
  two = (cryst1 + 'MODEL        1\n' + body + 'ENDMDL\nMODEL        2\n'
    + body + fco + 'ENDMDL\nEND\n')
  cs = run_class(two, keep_hydrogens=True, ignore_missing_restraints=True)
  first, second = sorted(cs.clash_dict)
  assert sorted(cs.residues_without_restraints) == [second], \
    cs.residues_without_restraints
  assert left_out(cs, second) == [('FCO', 'L', '499', 9)], left_out(cs, second)
  assert cs.list_dict[first] == [] and len(cs.list_dict[second]) == 1
  assert cs.clash_dict[first] == 0
  assert abs(cs.clash_dict[second] - 1000. / 12) < 1.e-6, cs.clash_dict
  out = StringIO()
  cs.show_summary(out=out)
  notes = [l for l in out.getvalue().splitlines() if 'without restraints' in l]
  assert notes == ['MODEL %s Residues without restraints: FCO L 499' % second], \
    out.getvalue()
  summary = json.loads(cs.as_JSON())['summary_results']
  assert 'num_clashes_left_out' not in summary[first], summary
  assert summary[second]['num_clashes_left_out'] == 9, summary

def test_model_with_restraints():
  '''nothing to leave out: no entry, no line, no JSON field. Also with
  ions that the library knows (Zn) and that have their restraints from the
  CCD, as for placement (Cd, Gd); H kept and H added.'''
  cases = [(pdb_ala, True, {}),
           (pdb_ala, True, {'ignore_missing_restraints': True})]
  if from_ccd('CD') and from_ccd('GD'):
    cases += [(pdb_ions, True, {}), (pdb_ions, False, {})]
  for model_str, keep_hydrogens, kwargs in cases:
    cs = run_class(model_str, keep_hydrogens=keep_hydrogens, **kwargs)
    assert cs.residues_without_restraints == {}, cs.residues_without_restraints
    out = StringIO()
    cs.show_summary(out=out)
    assert out.getvalue() == 'clashscore = %.2f\n' % cs.get_clashscore(), \
      out.getvalue()
    summary = json.loads(cs.as_JSON())['summary_results']['']
    assert sorted(summary) == ['clashscore', 'num_clashes'], summary

_fco_ala = []
def fco_ala():
  '''pdb_fco_ala with its H kept, scored once'''
  if not _fco_ala:
    _fco_ala.append(run_class(pdb_fco_ala, keep_hydrogens=True,
      ignore_missing_restraints=True))
  return _fco_ala[0]

def summary_of(cs):
  out = StringIO()
  cs.show_summary(out=out)
  return out.getvalue().splitlines()

def test_more_than_twenty_and_blank_chain():
  '''21 one-atom residues without restraints, with a blank chain id: the
  line names the first 20, without a gap for the chain id, and says how many
  more there are; the JSON has all 21'''
  atoms = ''.join(
    'HETATM%5d  X1  UNL  %4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n'
    % (9100 + i, i, 5. * (i % 5), 5. * (i // 5), 60.) for i in range(1, 22))
  cs = run_class(cryst1 + atoms + water.replace(' L ', '   ') + 'END\n',
    keep_hydrogens=True, ignore_missing_restraints=True)
  assert not cs.results, [c.id_str() for c in cs.results]
  lines = summary_of(cs)
  assert lines[1] == 'Residues without restraints: ' + ', '.join(
    ['UNL %d' % i for i in range(1, 21)] + ['and 1 more']), lines
  assert lines[2].endswith(': 0'), lines
  records = json.loads(cs.as_JSON())['summary_results']['']\
    ['residues_without_restraints']
  assert [(r['chain_id'], r['resseq']) for r in records] == [
    ('', str(i)) for i in range(1, 22)], records

def test_result_pickled_before():
  '''A result pickled before this change has no residues_without_restraints:
  loaded, it has none of these residues, and the summary and the JSON are
  without them. A result of today comes back with them.'''
  cs = fco_ala()
  assert pickle.loads(pickle.dumps(cs)).residues_without_restraints == \
    cs.residues_without_restraints != {}
  state = cs.__getstate__()
  del state['residues_without_restraints']
  old = clashscore2.clashscore2.__new__(clashscore2.clashscore2)
  old.__setstate__(pickle.loads(pickle.dumps(state)))
  assert old.residues_without_restraints == {}, old.residues_without_restraints
  assert summary_of(old) == ['clashscore = %.2f' % cs.get_clashscore()], \
    summary_of(old)
  summary = json.loads(old.as_JSON())['summary_results']['']
  assert sorted(summary) == ['clashscore', 'num_clashes'], summary

def test_text_and_json():
  cs = fco_ala()
  n = cs.residues_without_restraints[''][0]['num_clashes_left_out']
  out = StringIO()
  cs.show_summary(out=out)
  lines = out.getvalue().splitlines()
  assert lines[1:] == [
    'Residues without restraints: FCO L 499',
    '  clashes inside them, not listed and not counted: %d' % n,
    '  no H are added to them: their clashes with other residues are '
    'incomplete'], lines
  data = json.loads(cs.as_JSON())
  for entry in data['flat_results']:
    assert [entry['resname'], entry['target_resname']] != ['FCO', 'FCO'], entry
  summary = data['summary_results']['']
  assert summary['num_clashes'] == len(cs.results), summary
  assert summary['num_clashes_left_out'] == n, summary
  assert summary['residues_without_restraints'] == [{'chain_id': 'L',
    'resseq': '499', 'icode': '', 'resname': 'FCO',
    'num_clashes_left_out': n}], summary

def test_large_residue_number():
  '''mmCIF, chain LONGCHAIN, residue number 10000 (hybrid-36 A000 in the
  hierarchy), insertion code X: the lines and the JSON name the residue as
  the clash list does'''
  pdb_inp = iotbx.pdb.input(lines=pdb_fco_ala, source_info=None)
  h = pdb_inp.construct_hierarchy()
  for rg in h.residue_groups():
    if rg.atom_groups()[0].resname == 'FCO':
      rg.parent().id, rg.resseq, rg.icode = 'LONGCHAIN', 'A000', 'X'
  cif = h.as_mmcif_string(crystal_symmetry=pdb_inp.crystal_symmetry())
  assert ' 10000 ' in cif
  for options in ({}, dict(count_symmetry_clashes=True),
                  dict(fast=True, condensed_probe=True)):
    cs = run_class(cif, keep_hydrogens=True, **options)
    out = StringIO()
    cs.show_summary(out=out)
    assert ('Residues without restraints: FCO LONGCHAIN 10000X' in
      out.getvalue().splitlines()), (options, out.getvalue())
    data = json.loads(cs.as_JSON())
    assert data['summary_results']['']['residues_without_restraints'] == [
      {'chain_id': 'LONGCHAIN', 'resseq': '10000', 'icode': 'X',
       'resname': 'FCO', 'num_clashes_left_out': 9}], (options, data)
    assert abs(cs.get_clashscore() - 1000. / 12) < 1.e-6, (options,
      cs.get_clashscore())
    if options.get('fast'): continue # no list
    assert len(data['flat_results']) == 1, (options, data)
    entry = data['flat_results'][0]
    assert sorted([entry['resname'], entry['target_resname']]) == [
      'ALA', 'FCO'], entry
    target = '' if entry['resname'] == 'FCO' else 'target_'
    assert (entry[target + 'chain_id'].strip(), str(entry[target + 'resseq']),
      entry[target + 'icode'].strip()) == ('LONGCHAIN', '10000', 'X'), entry
    assert 'LONGCHAIN10000X' in cs.results[0].id_str(), cs.results[0].id_str()

class _capture(StringIO):
  '''stays readable: with --quiet the parser closes its logger'''
  def close(self): pass

def program_output(model_str, *args, **kwargs):
  '''(stdout, stderr) of the program, run in this process as the command'''
  tmp = tempfile.mkdtemp(prefix='tst_clashscore2_unrestrained_residue_')
  out, err = sys.stdout, sys.stderr
  try:
    file_name = os.path.join(tmp, 'model.pdb')
    with open(file_name, 'w') as f: f.write(model_str)
    sys.stdout, sys.stderr = _capture(), _capture()
    run_program(program_class=clashscore2_program.Program,
      args=[file_name, 'keep_hydrogens=True'] + list(args),
      hide_parsing_output=True, **kwargs)
    result = sys.stdout.getvalue(), sys.stderr.getvalue()
  finally:
    sys.stdout, sys.stderr = out, err
    shutil.rmtree(tmp)
  return result

def test_program():
  '''
  The program: the list and the summary (the default) have the lines after
  the score, and the JSON has the fields. With verbose=False stdout is the
  score alone, as before, and the lines go to stderr; a logger of the
  caller gets them after the score; --quiet shows nothing. That also in a
  run that is the first to look FCO up in the CCD (the reader's state for
  FCO is cleared before the call): its line is on stderr, once.
  '''
  lines = ['Residues without restraints: FCO L 499',
    '  clashes inside them, not listed and not counted: 9',
    '  no H are added to them: their clashes with other residues are '
    'incomplete']
  note = lines[0]
  reader = 'Could not read CCD entry FCO'
  with_reader = fco_reader_reset() # False without the CCD or RDKit
  stdout, stderr = program_output(pdb_fco_ala,
    'ignore_missing_restraints=True')
  assert [l for l in stdout.splitlines() if l in lines] == lines, stdout
  assert 'Residues without restraints' not in stderr, stderr
  # the score alone on stdout; also for the call that promises the number
  # alone, and without the option (the H are kept: nothing stops)
  for args in (['ignore_missing_restraints=True'], [],
               ['fast=True', 'condensed_probe=True']):
    if with_reader: fco_reader_reset()
    stdout, stderr = program_output(pdb_fco_ala, 'verbose=False', *args)
    assert stdout == '83.33\n', (args, stdout)
    assert float(stdout) == 83.33
    if with_reader: assert stderr.count(reader) == 1, (args, stderr)
    assert [l for l in stderr.splitlines() if l in lines] == lines, (args,
      stderr)
  # the logger of a caller gets them, and stdout and stderr nothing
  log = StringIO()
  stdout, stderr = program_output(pdb_fco_ala,
    'ignore_missing_restraints=True', 'verbose=False', logger=log)
  assert log.getvalue().splitlines()[-4:] == ['83.33'] + lines, log.getvalue()
  assert 'Residues without restraints' not in stdout + stderr, (stdout, stderr)
  if with_reader: fco_reader_reset()
  stdout, stderr = program_output(pdb_fco_ala, 'verbose=False', '--quiet')
  assert stdout == '' and note not in stderr, (stdout, stderr)
  stdout, stderr = program_output(pdb_fco_ala,
    'ignore_missing_restraints=True', 'json=True')
  summary = json.loads(stdout)['summary_results']['']
  assert summary['num_clashes_left_out'] >= 6, summary
  assert note not in stdout, stdout
  # a model without such a residue: no lines
  stdout, stderr = program_output(pdb_ala, 'ignore_missing_restraints=True',
    'verbose=False')
  assert 'Residues without restraints' not in stdout + stderr, stderr

if __name__ == '__main__':
  test_same_name_two_answers()
  test_one_group_of_a_residue_unknown()
  test_two_models_one_with_the_residue()
  test_model_with_restraints()
  test_more_than_twenty_and_blank_chain()
  test_result_pickled_before()
  test_text_and_json()
  test_large_residue_number()
  test_program()
  print('OK')
