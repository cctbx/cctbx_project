from __future__ import absolute_import, division, print_function
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import iotbx.pdb
from six.moves import cStringIO as StringIO
from iotbx.cli_parser import run_program
from iotbx.data_manager import DataManager
from libtbx.utils import null_out, Sorry
from mmtbx.hydrogens import tst_add_hydrogen_22
from mmtbx.programs import clashscore2 as clashscore2_program
from mmtbx.validation import clashscore2

'''
clashscore2 on a residue without restraints (FCO: no library entry, and the
CCD reader cannot use its entry): probe2 has no bonds inside it, so its bonded
atoms would be clashes. They are left out, and the output says so.
Residue groups with the same labels:
tst_clashscore2_unrestrained_residue_2.py.
'''

cryst1 = 'CRYST1  110.390   63.700   99.580  90.00  90.00  90.00 P 21 21 21\n'

# FCO of 1cc1
fco = '''\
HETATM 5890 FE   FCO L 499      37.915   8.881  46.642  1.00 21.64          FE
HETATM 5891  C1  FCO L 499      37.605   8.324  48.404  1.00 22.28           C
HETATM 5892  N1  FCO L 499      37.561   7.902  49.504  1.00 16.70           N
HETATM 5893  C2  FCO L 499      39.589   8.016  46.622  1.00 23.66           C
HETATM 5894  N2  FCO L 499      40.563   7.357  46.576  1.00 20.64           N
HETATM 5895  C3  FCO L 499      36.799   7.586  45.825  1.00 28.98           C
HETATM 5896  O3  FCO L 499      36.116   6.653  45.546  1.00 28.98           O
'''

# the same, 6 A along z: its C3 is 2.46 A from N1 of L 499
fco_2 = '''\
HETATM 5990 FE   FCO L 500      37.915   8.881  52.642  1.00 21.64          FE
HETATM 5991  C1  FCO L 500      37.605   8.324  54.404  1.00 22.28           C
HETATM 5992  N1  FCO L 500      37.561   7.902  55.504  1.00 16.70           N
HETATM 5993  C2  FCO L 500      39.589   8.016  52.622  1.00 23.66           C
HETATM 5994  N2  FCO L 500      40.563   7.357  52.576  1.00 20.64           N
HETATM 5995  C3  FCO L 500      36.799   7.586  51.825  1.00 28.98           C
HETATM 5996  O3  FCO L 500      36.116   6.653  51.546  1.00 28.98           O
'''

# CB is 2.6 A from O3 of FCO L 499
ala = '''\
ATOM   9010  N   ALA A   1      32.367   3.652  44.996  1.00 20.00           N
ATOM   9011  CA  ALA A   1      33.746   3.416  44.578  1.00 20.00           C
ATOM   9012  C   ALA A   1      34.303   2.145  45.213  1.00 20.00           C
ATOM   9013  O   ALA A   1      35.457   1.780  44.978  1.00 20.00           O
ATOM   9014  CB  ALA A   1      34.623   4.614  44.936  1.00 20.00           C
'''

# far from the others; its H make the model one with H to keep
water = '''\
HETATM 9001  O   HOH L 601      44.200  15.000  40.000  1.00 30.00           O
HETATM 9002  H1  HOH L 601      44.200  15.000  40.960  1.00 30.00           H
HETATM 9003  H2  HOH L 601      43.270  15.000  39.760  1.00 30.00           H
'''

# the same atoms as an unknown ligand
unl = fco.replace('FCO', 'UNL')

# one atom of an unknown ligand: the library has no entry for UNL
one_atom = '''\
HETATM 9030  X1  UNL B   2      37.561   7.902  56.504  1.00 20.00           C
'''

# an ion the library knows
zn = '''\
HETATM 9031 ZN    ZN B   3      42.561   7.902  56.504  1.00 20.00          ZN
'''

def moved_n6(lines):
  '''N6 of the nucleotide 2.5 A along z from P: it clashes with P, OP1 and
  OP2, which are not bonded to it'''
  p = [l for l in lines if l[12:16] == ' P  '][0]
  site = p[30:46] + '%8.3f' % (float(p[46:54]) + 2.5)
  return [l[:30] + site + l[54:] if l[12:16] == ' N6 ' else l for l in lines]

# the nucleotide A R 1, which the library knows by its atom names
rna_lines = moved_n6([l for l in tst_add_hydrogen_22.pdb_str.splitlines()
  if l.startswith('ATOM') and l[17:26] == '  A R   1'])
assert len(rna_lines) == 22
rna = '\n'.join(rna_lines) + '\n'
N6_CLASHES = [('N6', 'OP1'), ('N6', 'OP2'), ('N6', 'P')]

# one atom with the residue name A: the library does not know this group
x1_named_a = one_atom.replace('UNL', '  A')

pdb_fco_ala = cryst1 + ala + fco + water + 'END\n'
pdb_ala = cryst1 + ala + water + 'END\n'
pdb_two_fco = cryst1 + fco + fco_2 + water + 'END\n'
# P 1, a = 6.5 A: N2 is 2.40 A from O3 of the mate one cell along a
pdb_fco_mate = ('CRYST1    6.500   40.000   40.000  90.00  90.00  90.00 P 1\n'
  + fco + water + 'END\n')

def has_rdkit():
  '''placement needs RDKit to look a residue up in the CCD'''
  if importlib.util.find_spec('rdkit') is None:
    print('Skipping: no RDKit'); return False
  return True

def run_class(model_str, keep_hydrogens, **kwargs):
  dm = DataManager()
  dm.process_model_str('model', model_str)
  return clashscore2.clashscore2(probe_parameters=None, data_manager=dm,
    keep_hydrogens=keep_hydrogens, out=null_out(),
    ccd_message_out=null_out(), **kwargs)

def residue_names(clash):
  return [a.resname.strip() for a in clash.atoms_info]

def atom_names(cs):
  return sorted(tuple(sorted(a.name.strip() for a in c.atoms_info))
    for c in cs.results)

def left_out(cs, model_id=''):
  '''the residues without restraints with the number of clashes left out,
  whatever the order of the list'''
  return sorted((r['resname'], r['chain_id'], r['resseq'],
    r['num_clashes_left_out'])
    for r in cs.residues_without_restraints.get(model_id, []))

def residues(clash):
  return sorted((a.resname.strip(), int(a.resseq))
    for a in clash.atoms_info)

def check_fco_ala(cs, keep_hydrogens):
  inside = [c.id_str() for c in cs.results
    if residue_names(c) == ['FCO', 'FCO']]
  assert not inside, inside
  # the contact with the neighbour stays
  with_ala = [c for c in cs.results if sorted(residue_names(c)) == ['ALA', 'FCO']]
  assert with_ala, [c.id_str() for c in cs.results]
  assert len(cs.results) == len(with_ala), [c.id_str() for c in cs.results]
  left = cs.residues_without_restraints['']
  assert len(left) == 1, left
  assert (left[0]['chain_id'], left[0]['resseq'], left[0]['icode'],
    left[0]['resname']) == ('L', '499', '', 'FCO'), left
  # the six bonds of FCO at least
  assert left[0]['num_clashes_left_out'] >= 6, left
  # the score counts what is listed
  n_atoms = 12 + (0 if keep_hydrogens else 7)
  expected = 1000. * len(cs.results) / n_atoms
  assert abs(cs.get_clashscore() - expected) < 1.e-6, (
    cs.get_clashscore(), expected)

def test_h_kept():
  cs = run_class(pdb_fco_ala, keep_hydrogens=True, b_factor_cutoff=40,
    ignore_missing_restraints=True)
  check_fco_ala(cs, keep_hydrogens=True)
  # every atom is below the B cutoff: the same score
  assert abs(cs.get_clashscore_b_cutoff() - cs.get_clashscore()) < 1.e-6, (
    cs.get_clashscore_b_cutoff(), cs.get_clashscore())

def test_h_added():
  if not has_rdkit(): return
  cs = run_class(pdb_fco_ala, keep_hydrogens=False,
    ignore_missing_restraints=True)
  check_fco_ala(cs, keep_hydrogens=False)

def test_fast():
  '''fast=True counts without a list: the same count'''
  cs = run_class(pdb_fco_ala, keep_hydrogens=True, fast=True,
    condensed_probe=True, ignore_missing_restraints=True)
  full = run_class(pdb_fco_ala, keep_hydrogens=True,
    ignore_missing_restraints=True)
  assert abs(cs.get_clashscore() - full.get_clashscore()) < 1.e-6, (
    cs.get_clashscore(), full.get_clashscore())
  assert cs.residues_without_restraints == full.residues_without_restraints, (
    cs.residues_without_restraints, full.residues_without_restraints)

def test_per_dot_output():
  '''the list made from probe2's per-dot output: the same list'''
  original = clashscore2.probe_clashscore_manager.use_contact_records
  clashscore2.probe_clashscore_manager.use_contact_records = False
  try:
    cs = run_class(pdb_fco_ala, keep_hydrogens=True,
      ignore_missing_restraints=True)
  finally:
    clashscore2.probe_clashscore_manager.use_contact_records = original
  check_fco_ala(cs, keep_hydrogens=True)

def test_stops_without_option():
  '''H added, option off: the Sorry of placement, as before'''
  if not has_rdkit(): return
  try:
    run_class(pdb_fco_ala, keep_hydrogens=False)
  except Sorry as e:
    assert str(e) == ('Restraints were not found for the following '
      'residues: FCO'), str(e)
  else:
    raise AssertionError('no Sorry')

def test_two_residues_without_restraints():
  '''a clash between two such residues is a clash'''
  cs = run_class(pdb_two_fco, keep_hydrogens=True,
    ignore_missing_restraints=True)
  pairs = [residues(c) for c in cs.results]
  assert pairs, pairs
  for pair in pairs:
    assert pair == [('FCO', 499), ('FCO', 500)], pairs
  left = cs.residues_without_restraints['']
  assert [r['resseq'] for r in left] == ['499', '500'], left
  assert left[0]['num_clashes_left_out'] == left[1]['num_clashes_left_out'] \
    >= 6, left

def test_unl():
  '''an unknown ligand'''
  cs = run_class(cryst1 + unl + water + 'END\n', keep_hydrogens=True,
    ignore_missing_restraints=True)
  assert not cs.results, [c.id_str() for c in cs.results]
  left = cs.residues_without_restraints['']
  assert [r['resname'] for r in left] == ['UNL'], left
  assert left[0]['num_clashes_left_out'] >= 6, left

def test_one_atom():
  '''an unknown residue of one atom is reported, with nothing left out (it
  can clash with others); an ion that the library knows is not'''
  cs = run_class(cryst1 + fco + one_atom + zn + water + 'END\n',
    keep_hydrogens=True, ignore_missing_restraints=True)
  assert left_out(cs) == [('FCO', 'L', '499', 9), ('UNL', 'B', '2', 0)], \
    left_out(cs)

def test_h_kept_without_option():
  '''H kept, ignore_missing_restraints off: nothing stops, and the clashes
  inside the residue are left out as with the option'''
  cs = run_class(pdb_fco_ala, keep_hydrogens=True)
  check_fco_ala(cs, keep_hydrogens=True)
  assert left_out(cs) == [('FCO', 'L', '499', 9)], left_out(cs)

def test_same_name_two_answers():
  '''The library answers per residue name and atom names: a one-atom group
  named A has no entry, the nucleotide A has one. The nucleotide keeps its
  clashes whichever of the two comes first, and only the one-atom group is
  reported.'''
  for body in (x1_named_a + rna, rna + x1_named_a):
    cs = run_class(cryst1 + body + water + 'END\n', keep_hydrogens=True,
      ignore_missing_restraints=True)
    assert atom_names(cs) == N6_CLASHES, atom_names(cs)
    assert left_out(cs) == [('A', 'B', '2', 0)], left_out(cs)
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

def test_other_scores():
  '''The score below the B cutoff and, with count_symmetry_clashes, the
  score inside the model are without the clashes inside the residue'''
  # the one clash that is listed has O3 of FCO, B 28.98
  cs = run_class(pdb_fco_ala, keep_hydrogens=True, b_factor_cutoff=25,
    ignore_missing_restraints=True)
  assert len(cs.results) == 1 and cs.results[0].max_b_factor > 25
  assert cs.get_clashscore_b_cutoff() == 0, cs.get_clashscore_b_cutoff()
  # the clash with the mate is the only one
  cs = run_class(pdb_fco_mate, keep_hydrogens=True,
    count_symmetry_clashes=True, ignore_missing_restraints=True)
  assert cs.get_clashscore() > 0, cs.get_clashscore()
  assert cs.clash_dict_inside_model[''] == 0, cs.clash_dict_inside_model
  assert left_out(cs) == [('FCO', 'L', '499', 9)], left_out(cs)

def test_symmetry_mate():
  '''a clash of the residue with its own symmetry mate is a clash'''
  cs = run_class(pdb_fco_mate, keep_hydrogens=True,
    count_symmetry_clashes=True, ignore_missing_restraints=True)
  inside = [c for c in cs.results if residue_names(c) == ['FCO', 'FCO']]
  assert inside, [c.id_str() for c in cs.results]
  for c in inside:
    assert isinstance(c, clashscore2.symmetry_clash), c.id_str()
  assert cs.residues_without_restraints['']

def test_model_with_restraints():
  '''nothing to leave out: no entry, no line, no JSON field'''
  for kwargs in ({}, {'ignore_missing_restraints': True}):
    cs = run_class(pdb_ala, keep_hydrogens=True, **kwargs)
    assert cs.residues_without_restraints == {}, cs.residues_without_restraints
    out = StringIO()
    cs.show_summary(out=out)
    assert out.getvalue() == 'clashscore = %.2f\n' % cs.get_clashscore(), \
      out.getvalue()
    summary = json.loads(cs.as_JSON())['summary_results']['']
    assert sorted(summary) == ['clashscore', 'num_clashes'], summary

def test_text_and_json():
  cs = run_class(pdb_fco_ala, keep_hydrogens=True,
    ignore_missing_restraints=True)
  n = cs.residues_without_restraints[''][0]['num_clashes_left_out']
  out = StringIO()
  cs.show_summary(out=out)
  lines = out.getvalue().splitlines()
  assert lines[1:] == [
    'Residues without restraints: FCO L 499',
    '  clashes inside them, not listed and not counted (no bonds for '
    'probe2): %d' % n,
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

def program_output(model_str, *args):
  '''(stdout, stderr) of the program, run in this process as the command'''
  tmp = tempfile.mkdtemp(prefix='tst_clashscore2_unrestrained_residue_')
  out, err = sys.stdout, sys.stderr
  try:
    file_name = os.path.join(tmp, 'model.pdb')
    with open(file_name, 'w') as f: f.write(model_str)
    sys.stdout, sys.stderr = StringIO(), StringIO()
    run_program(program_class=clashscore2_program.Program,
      args=[file_name, 'keep_hydrogens=True'] + list(args),
      hide_parsing_output=True)
    result = sys.stdout.getvalue(), sys.stderr.getvalue()
  finally:
    sys.stdout, sys.stderr = out, err
    shutil.rmtree(tmp)
  return result

def test_program():
  '''
  The program: the list and the summary (the default) have the lines after
  the score; with verbose=False stdout stays as it is and the lines go to
  stderr; the JSON has the fields.
  '''
  note = 'Residues without restraints: FCO L 499'
  stdout, stderr = program_output(pdb_fco_ala,
    'ignore_missing_restraints=True')
  assert note in stdout.splitlines(), stdout
  assert 'Residues without restraints' not in stderr, stderr
  stdout, stderr = program_output(pdb_fco_ala,
    'ignore_missing_restraints=True', 'verbose=False')
  assert 'Residues without restraints' not in stdout, stdout
  assert note in stderr.splitlines(), stderr
  stdout, stderr = program_output(pdb_fco_ala,
    'ignore_missing_restraints=True', 'json=True')
  summary = json.loads(stdout)['summary_results']['']
  assert summary['num_clashes_left_out'] >= 6, summary
  # a model without such a residue: no lines
  stdout, stderr = program_output(pdb_ala, 'ignore_missing_restraints=True',
    'verbose=False')
  assert 'Residues without restraints' not in stdout + stderr, stderr

if __name__ == '__main__':
  test_h_kept()
  test_h_added()
  test_fast()
  test_per_dot_output()
  test_stops_without_option()
  test_two_residues_without_restraints()
  test_unl()
  test_one_atom()
  test_h_kept_without_option()
  test_same_name_two_answers()
  test_one_group_of_a_residue_unknown()
  test_two_models_one_with_the_residue()
  test_other_scores()
  test_symmetry_mate()
  test_model_with_restraints()
  test_text_and_json()
  test_large_residue_number()
  test_program()
  print('OK')
