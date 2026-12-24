import json
import iotbx.cif
from iotbx.data_manager import DataManager
from libtbx.utils import null_out
from mmtbx.monomer_library import server
from mmtbx.validation import clashscore2
from mmtbx.regression.tst_clashscore2_unrestrained_residue import (
  N6_CLASHES, ala, atom_names, chain_of_five, chain_of_five_cif,
  check_restraints_of_the_user, cryst1, fco, fco_2, from_ccd, has_rdkit,
  left_out, rna, run_class, water, x1_named_a)

'''
clashscore2 on residues without restraints (see
tst_clashscore2_unrestrained_residue.py): two residue groups of the input
with the same chain, number and insertion code. And a residue that only a
restraint file of the user knows, in the interpreter of the test; what a
call leaves on the model and the library server of the caller.
'''

def test_same_labels_in_two_residue_groups():
  '''Two residue groups of the input with the same chain, number and name
  on both sides of a TER are two residues: the clash between them (N1 with
  C3, 2.46 A) is listed, and each has its own count. As with different
  numbers; without the TER they are one residue. Also when H are placed:
  placement joins the two into one residue group.'''
  def fragment(text, names, segid='    '):
    return ''.join(l.replace('FCO', 'UNL')[:72] + segid + l[76:] + '\n'
      for l in text.splitlines() if l[12:16].strip() in names)
  left = ala + fragment(fco, ('C1', 'N1'))
  right = fragment(fco_2, ('C3', 'O3'))
  same = right.replace('L 500', 'L 499')
  two = ([('C3', 'N1')], [('UNL', 'L', '499', 1), ('UNL', 'L', '499', 1)])
  rows = [ # model, keep_hydrogens, atoms scored, (clashes, left out)
    (left + 'TER\n' + same + water, True, 9, two),
    (left + 'TER\n' + right + water, True, 9,
      ([('C3', 'N1')], [('UNL', 'L', '499', 1), ('UNL', 'L', '500', 1)])),
    (left + same + water, True, 9, ([], [('UNL', 'L', '499', 3)]))]
  if has_rdkit():
    rows += [
      (left + 'TER\n' + same + water, False, 16, two),
      # no H in the input: they are placed, whatever keep_hydrogens says
      (left + 'TER\n' + same, True, 16, two),
      (ala + fragment(fco, ('C1', 'N1'), 'SEG1') + 'TER\n' + fragment(fco_2,
        ('C3', 'O3'), 'SEG2').replace('L 500', 'L 499') + water, False, 16,
        two),
      (left + 'TER\n' + right + water, False, 16,
        ([('C3', 'N1')], [('UNL', 'L', '499', 1), ('UNL', 'L', '500', 1)])),
      (left + same + water, False, 16, ([], [('UNL', 'L', '499', 3)]))]
  for body, keep, n_atoms, (pairs, expected) in rows:
    cs = run_class(cryst1 + body + 'END\n', keep_hydrogens=keep,
      ignore_missing_restraints=True)
    assert atom_names(cs) == pairs, (atom_names(cs), pairs, body)
    assert left_out(cs) == expected, (left_out(cs), expected, body)
    assert abs(cs.get_clashscore() - 1000. * len(pairs) / n_atoms) < 1.e-6, \
      (cs.get_clashscore(), n_atoms, body)

def test_labels_that_do_not_tell_the_residue_group():
  '''Two residue groups with the same labels and an atom of the same name
  (in other columns: with the same columns the model is refused): a clash
  with that atom is kept, because the labels do not say which group it is
  in. Also when every atom name is in both: the two are reported, with
  nothing left out. With the two in different alternate conformations the
  labels do say it. A residue with restraints that has the labels of one without keeps
  its clashes (the one-atom group A is without only where placement cannot
  read the entry A of the CCD).'''
  def fragment(text, names, rename={}, altloc=' '):
    lines = [l.replace('FCO', 'UNL') for l in text.splitlines()
      if l[12:16].strip() in names]
    return ''.join(l[:12] + rename.get(l[12:16], l[12:16]) + altloc + l[17:]
      + '\n' for l in lines)
  # N1 on both sides of the TER: C1 - N1, N1 - N1 (2.46 A) and N1 - O3
  left = fragment(fco, ('C1', 'N1'))
  right = fragment(fco_2, ('C3', 'O3'), {' C3 ': 'N1  '}).replace(
    'L 500', 'L 499')
  cs = run_class(cryst1 + left + 'TER\n' + right + water + 'END\n',
    keep_hydrogens=True, ignore_missing_restraints=True)
  assert atom_names(cs) == [('C1', 'N1'), ('N1', 'N1'), ('N1', 'O3')], \
    atom_names(cs)
  assert left_out(cs) == [('UNL', 'L', '499', 0), ('UNL', 'L', '499', 0)], \
    left_out(cs)
  # every atom name in both groups (C1 and N1, 6 A apart, segids): both
  # are reported
  cs = run_class(cryst1 + piece(fco, ('C1', 'N1'), 'SEG1') + 'TER\n'
    + piece(fco_2, ('C1', 'N1'), 'SEG2') + water + 'END\n',
    keep_hydrogens=True, ignore_missing_restraints=True)
  assert left_out(cs) == [('UNL', 'L', '499', 0), ('UNL', 'L', '499', 0)], \
    left_out(cs)
  # C1 and N1 in A, and the same names 6 A away in B
  left = fragment(fco, ('C1', 'N1'), altloc='A')
  right = fragment(fco_2, ('C1', 'N1'), altloc='B').replace('L 500', 'L 499')
  cs = run_class(cryst1 + left + 'TER\n' + right + water + 'END\n',
    keep_hydrogens=True, ignore_missing_restraints=True)
  assert atom_names(cs) == [], atom_names(cs)
  assert left_out(cs) == [('UNL', 'L', '499', 1), ('UNL', 'L', '499', 1)], \
    left_out(cs)
  # the nucleotide A R 1 and, after a TER, a one-atom group A R 1
  cs = run_class(cryst1 + rna + 'TER\n' + x1_named_a.replace('B   2',
    'R   1') + water + 'END\n', keep_hydrogens=True,
    ignore_missing_restraints=True)
  assert atom_names(cs) == N6_CLASHES, atom_names(cs)
  assert left_out(cs) == ([] if from_ccd('A') else [('A', 'R', '1', 0)]), \
    left_out(cs)

def piece(text, names, segid, rename=False):
  '''the atoms in names of text as UNL L 499 with the segid; rename: C3 is
  called N1, in the same columns, with the element N'''
  out = []
  for l in text.splitlines():
    if l[12:16].strip() not in names: continue
    l = l.replace('L 500', 'L 499').replace('FCO', 'UNL')
    if rename and l[12:16] == ' C3 ': l = l[:12] + ' N1 ' + l[16:76] + ' N'
    out.append(l[:72] + segid + l[76:] + '\n')
  return ''.join(out)

def test_double_n1():
  '''Two UNL L 499 with SEG1 and SEG2 on both sides of a TER, and the same
  atom name N1 in the same columns in both (the segids let the model
  through); H placed. No clash with an N1 can be put into one residue: C1
  with N1, N1 with N1 and N1 with O3 are all listed, nothing is left out.'''
  if not has_rdkit(): return
  first = piece(fco, ('C1', 'N1'), 'SEG1')
  second = piece(fco_2, ('C3', 'O3'), 'SEG2', rename=True)
  cs = run_class(cryst1 + ala + first + 'TER\n' + second + water + 'END\n',
    keep_hydrogens=False, ignore_missing_restraints=True)
  assert atom_names(cs) == [('C1', 'N1'), ('N1', 'N1'), ('N1', 'O3')], \
    atom_names(cs)
  assert abs(cs.get_clashscore() - 187.5) < 1.e-6, cs.get_clashscore()
  # the JSON as it is written, not sorted
  records = json.loads(cs.as_JSON())['summary_results']['']\
    ['residues_without_restraints']
  assert [r['num_clashes_left_out'] for r in records] == [0, 0], records

def test_two_models_with_the_same_labels():
  '''Two MODELs with the same atoms and labels: UNL L 499 is one residue
  in the first, and in the second a TER makes two of it. H placed. Each
  MODEL goes by its own residue groups: the clash of C3 and N1 across the
  TER is listed in the second MODEL only, and the counts are 3 for the one
  residue and 1 and 1 for the two.'''
  if not has_rdkit(): return
  left = piece(fco, ('C1', 'N1'), '    ')
  right = piece(fco_2, ('C3', 'O3'), '    ')
  def model(i, ter):
    return ('MODEL     %4d\n' % i + ala + left + ter + right + water
      + 'ENDMDL\n')
  cs = run_class(cryst1 + model(1, '') + model(2, 'TER\n') + 'END\n',
    keep_hydrogens=False, ignore_missing_restraints=True)
  first, second = sorted(cs.clash_dict)
  listed = [sorted(tuple(sorted(a.name.strip() for a in c.atoms_info))
    for c in cs.list_dict[k]) for k in (first, second)]
  assert listed == [[], [('C3', 'N1')]], listed
  assert left_out(cs, first) == [('UNL', 'L', '499', 3)], left_out(cs, first)
  assert left_out(cs, second) == [('UNL', 'L', '499', 1)] * 2, \
    left_out(cs, second)
  assert cs.clash_dict[first] == 0, cs.clash_dict
  assert abs(cs.clash_dict[second] - 62.5) < 1.e-6, cs.clash_dict

def test_restraints_of_the_user():
  '''A residue that only a restraint file of the user knows, in this
  interpreter: with RDKit the lookup of placement answers. Without RDKit:
  test_library_alone() of tst_clashscore2_unrestrained_residue.py.'''
  check_restraints_of_the_user()

def five_q_q(with_cif, mon_lib_srv):
  '''data manager of Ala, the chain of five Q_Q and the water; its model
  has the library server mon_lib_srv'''
  dm = DataManager()
  dm.process_model_str('model', cryst1 + ala + chain_of_five('Q_Q') + water
    + 'END\n')
  if with_cif:
    dm.add_restraint('user.cif', iotbx.cif.reader(
      input_string=chain_of_five_cif('Q_Q')).model())
  dm.get_model().set_mon_lib_srv(mon_lib_srv)
  return dm

def score(dm, keep_hydrogens=True):
  return clashscore2.clashscore2(probe_parameters=None, data_manager=dm,
    keep_hydrogens=keep_hydrogens, ignore_missing_restraints=True,
    out=null_out(), ccd_message_out=null_out())

def check_q_q(cs, with_cif, with_cif_score=100.):
  '''with the CIF the clash of C1 and C5; without it Q_Q is reported and
  its eight contacts are left out'''
  if with_cif:
    assert atom_names(cs) == [('C1', 'C5')], atom_names(cs)
    assert left_out(cs) == [], left_out(cs)
    assert abs(cs.get_clashscore() - with_cif_score) < 0.005, \
      cs.get_clashscore()
  else:
    assert left_out(cs) == [('Q_Q', 'Z', '201', 8)], (cs.get_clashscore(),
      left_out(cs), atom_names(cs))
    assert atom_names(cs) == [], atom_names(cs)
    assert cs.get_clashscore() == 0, cs.get_clashscore()

def test_cif_given_then_removed():
  '''One data manager scored with the CIF of Q_Q and again after the CIF
  is removed: the second call does not know Q_Q. And a call leaves the
  model that was given as it was: its library server (which learns no
  component), its restraint objects, no restraints manager, its atoms.'''
  def state(model, srv):
    atoms = model.get_hierarchy().atoms()
    return (model.get_mon_lib_srv() is srv, sorted(srv.comp_comp_id_dict),
      [(name, id(o)) for name, o in model.get_restraint_objects()],
      model.get_restraints_manager() is None, list(atoms.extract_name()),
      list(atoms.extract_element()), list(atoms.extract_xyz()),
      model.get_hierarchy().as_pdb_string())
  for keep_hydrogens, with_cif_score in ((True, 100.), (False, 58.82)):
    if not keep_hydrogens and not has_rdkit(): continue
    srv = server.server()
    dm = five_q_q(with_cif=True, mon_lib_srv=srv)
    model = dm.get_model()
    before = state(model, srv)
    assert before[0] and before[3], before[:4]
    check_q_q(score(dm, keep_hydrogens), True, with_cif_score)
    after = state(model, srv)
    assert dm.get_model() is model
    for was, now in zip(before, after):
      assert was == now, (keep_hydrogens, was, now)
    dm.remove_restraint('user.cif')
    assert not dm.get_restraint_names()
    check_q_q(score(dm, keep_hydrogens), False)

def test_two_models_one_server():
  '''Two models that share a library server, the CIF of Q_Q for the first
  alone: the second does not know Q_Q.'''
  srv = server.server()
  check_q_q(score(five_q_q(with_cif=True, mon_lib_srv=srv)), True)
  check_q_q(score(five_q_q(with_cif=False, mon_lib_srv=srv)), False)

if __name__ == '__main__':
  test_same_labels_in_two_residue_groups()
  test_labels_that_do_not_tell_the_residue_group()
  test_double_n1()
  test_two_models_with_the_same_labels()
  test_restraints_of_the_user()
  test_cif_given_then_removed()
  test_two_models_one_server()
  print('OK')
