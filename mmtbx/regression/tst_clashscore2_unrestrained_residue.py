import importlib.util
import json
import os
import sys
from io import StringIO
import iotbx.cif
from iotbx.data_manager import DataManager
from libtbx import easy_run
from libtbx.utils import null_out
from mmtbx.chemical_components import get_cif_filename
from mmtbx.hydrogens import tst_add_hydrogen_22
from mmtbx.validation import clashscore2

'''
clashscore2 on a residue without restraints (FCO: no library entry, and the
CCD reader cannot use its entry): probe2 has no bonds inside it, so its bonded
atoms would be clashes. They are left out, and the output says so.
Residue groups with the same labels:
tst_clashscore2_unrestrained_residue_2.py. Which residues are reported, and
the text, the JSON and the program: tst_clashscore2_unrestrained_residue_3.py.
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

# two ions that have their restraints from the CCD, not from the library
cd_gd = '''\
HETATM 9032 CD    CD B   4      47.561   7.902  56.504  1.00 20.00          CD
HETATM 9033 GD    GD B   5      52.561   7.902  56.504  1.00 20.00          GD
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

# one atom with the residue name A: the library does not know this group,
# the CCD has an entry of this name
x1_named_a = one_atom.replace('UNL', '  A')

pdb_fco_ala = cryst1 + ala + fco + water + 'END\n'
pdb_ala = cryst1 + ala + water + 'END\n'
pdb_ions = cryst1 + ala + zn + cd_gd + water + 'END\n'
# P 1, a = 6.5 A: N2 is 2.40 A from O3 of the mate one cell along a
pdb_fco_mate = ('CRYST1    6.500   40.000   40.000  90.00  90.00  90.00 P 1\n'
  + fco + water + 'END\n')

def chain_of_five(resname):
  '''An open chain C1 to C5 in one plane, as the residue Z 201. C1 and C5
  are 2.60 A apart and four bonds apart: a clash that probe2 counts when it
  has the four bonds.'''
  sites = ((5., 5.), (5., 6.53), (6.3, 7.337), (7.6, 6.53), (7.6, 5.))
  return ''.join('HETATM %4d  C%d  %3s Z 201    %8.3f%8.3f%8.3f  1.00 15.00'
    '           C\n' % (9040 + i, i, resname, x, y, 10.)
    for i, (x, y) in enumerate(sites, 1))

def chain_of_five_cif(resname):
  '''restraints for chain_of_five(): the four bonds'''
  lines = ['data_comp_list', 'loop_', '_chem_comp.id',
    '_chem_comp.three_letter_code', '_chem_comp.name', '_chem_comp.group',
    '_chem_comp.number_atoms_all', '_chem_comp.number_atoms_nh',
    '_chem_comp.desc_level',
    "%s %s 'test ligand' ligand 5 5 ." % (resname, resname),
    'data_comp_%s' % resname, 'loop_', '_chem_comp_atom.comp_id',
    '_chem_comp_atom.atom_id', '_chem_comp_atom.type_symbol',
    '_chem_comp_atom.type_energy', '_chem_comp_atom.partial_charge']
  lines += ['%s C%d C %s 0' % (resname, i, 'CH3' if i in (1, 5) else 'CH2')
    for i in range(1, 6)]
  lines += ['loop_', '_chem_comp_bond.comp_id', '_chem_comp_bond.atom_id_1',
    '_chem_comp_bond.atom_id_2', '_chem_comp_bond.type',
    '_chem_comp_bond.value_dist', '_chem_comp_bond.value_dist_esd']
  lines += ['%s C%d C%d single 1.530 0.020' % (resname, i, i + 1)
    for i in range(1, 5)]
  return '\n'.join(lines) + '\n'

def run_chain_of_five(resname, with_cif):
  '''Ala, the chain of five and the water, H kept'''
  dm = DataManager()
  dm.process_model_str('model', cryst1 + ala + chain_of_five(resname) + water
    + 'END\n')
  if with_cif:
    dm.add_restraint('user.cif', iotbx.cif.reader(
      input_string=chain_of_five_cif(resname)).model())
  return clashscore2.clashscore2(probe_parameters=None, data_manager=dm,
    keep_hydrogens=True, ignore_missing_restraints=True, out=null_out(),
    ccd_message_out=null_out())

def has_rdkit():
  '''placement needs RDKit to look a residue up in the CCD'''
  if importlib.util.find_spec('rdkit') is None:
    print('Skipping: no RDKit'); return False
  return True

def from_ccd(resname):
  '''placement finds a residue of this name in the CCD: RDKit and the entry
  are there'''
  return (importlib.util.find_spec('rdkit') is not None
    and os.path.isfile(get_cif_filename(resname)))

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
  return sorted((a.resname.strip(), int(a.resseq), a.icode.strip())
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
  '''Also: the line of the CCD reader about FCO, which it cannot read, is
  once in the stream given as ccd_message_out and not on stdout or stderr
  (the reader's state for FCO is cleared before the call).'''
  with_reader = from_ccd('FCO')
  if with_reader:
    from mmtbx.ligands import rdkit_utils
    rdkit_utils.ccd_read_errors.pop('FCO', None)
  dm = DataManager()
  dm.process_model_str('model', pdb_fco_ala)
  reader = StringIO()
  out, err = sys.stdout, sys.stderr
  try:
    sys.stdout, sys.stderr = StringIO(), StringIO()
    cs = clashscore2.clashscore2(probe_parameters=None, data_manager=dm,
      keep_hydrogens=True, b_factor_cutoff=40,
      ignore_missing_restraints=True, out=null_out(), ccd_message_out=reader)
    printed = sys.stdout.getvalue() + sys.stderr.getvalue()
  finally:
    sys.stdout, sys.stderr = out, err
  if with_reader:
    assert reader.getvalue().count('Could not read CCD entry FCO') == 1, \
      reader.getvalue()
  assert 'CCD' not in printed, printed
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

def test_two_residues_without_restraints():
  '''A clash between two such residues is a clash. The two differ in the
  insertion code alone, and the second (L 499A) is first in the file: they
  are reported in the order of their labels.'''
  cs = run_class(cryst1 + fco_2.replace('L 500 ', 'L 499A') + fco + water
    + 'END\n', keep_hydrogens=True, ignore_missing_restraints=True)
  pairs = [residues(c) for c in cs.results]
  assert pairs, pairs
  for pair in pairs:
    assert pair == [('FCO', 499, ''), ('FCO', 499, 'A')], pairs
  left = cs.residues_without_restraints['']
  assert [(r['resseq'], r['icode']) for r in left] == [('499', ''),
    ('499', 'A')], left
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

# an H of FCO with a residue number of its own, after the water
h_alone = '''\
HETATM 5897  H1  FCO L 500      38.300   9.900  46.200  1.00 21.64           H
'''

def test_h_alone_removed():
  '''A residue of H (or D) alone, H regenerated: placement removes it, so
  it is not reported and the CCD is not asked for it. A residue of one
  heavy atom is still reported.'''
  if not has_rdkit(): return
  from mmtbx.ligands import rdkit_utils
  d_alone = h_alone.replace(' H1 ', ' D1 ')[:77] + 'D\n'
  for alone in (h_alone, d_alone):
    cs = run_class(cryst1 + ala + fco + one_atom + water + alone + 'END\n',
      keep_hydrogens=False, ignore_missing_restraints=True)
    assert left_out(cs) == [('FCO', 'L', '499', 9), ('UNL', 'B', '2', 0)], \
      left_out(cs)
    assert atom_names(cs) == [('CB', 'O3')], atom_names(cs)
  # the model that is scored has no FCO
  rdkit_utils.ccd_read_errors.pop('FCO', None)
  dm = DataManager()
  dm.process_model_str('model', cryst1 + ala + water + h_alone + 'END\n')
  reader = StringIO()
  cs = clashscore2.clashscore2(probe_parameters=None, data_manager=dm,
    keep_hydrogens=False, ignore_missing_restraints=True, out=null_out(),
    ccd_message_out=reader)
  assert cs.residues_without_restraints == {}, cs.residues_without_restraints
  assert reader.getvalue() == '', reader.getvalue()
  summary = json.loads(cs.as_JSON())['summary_results']['']
  assert 'residues_without_restraints' not in summary, summary
  assert 'num_clashes_left_out' not in summary, summary
  text = StringIO()
  cs.show_summary(out=text)
  assert 'Residues without restraints' not in text.getvalue(), text.getvalue()

def check_restraints_of_the_user():
  '''A residue that only a restraint file of the user knows (Q_Q, not in
  the CCD) has restraints: its clash of C1 and C5 is kept and counted, and
  it is not reported. The same atoms and file under the name UNL: reported,
  and the clash is left out, because different unidentified ligands can
  share that name. UNL without a file: all eight contacts inside left
  out.'''
  cs = run_chain_of_five('Q_Q', with_cif=True)
  assert atom_names(cs) == [('C1', 'C5')], atom_names(cs)
  assert left_out(cs) == [], left_out(cs)
  assert abs(cs.get_clashscore() - 100.) < 1.e-6, cs.get_clashscore()
  for with_cif, n in ((True, 1), (False, 8)):
    cs = run_chain_of_five('UNL', with_cif=with_cif)
    assert atom_names(cs) == [], (with_cif, atom_names(cs))
    assert left_out(cs) == [('UNL', 'Z', '201', n)], (with_cif, left_out(cs))
    assert cs.get_clashscore() == 0, (with_cif, cs.get_clashscore())

def test_library_alone():
  '''Without RDKit there is no CCD reader and the library alone answers,
  with the restraint files of the user: in a new interpreter that cannot
  import RDKit, so that this is tested on every machine. Also there: the
  one-atom group named A is reported, and a residue of which one group
  alone is unknown keeps its clashes.'''
  code = """
import sys
sys.path[:0] = %r
sys.modules["rdkit"] = None
from mmtbx.regression import tst_clashscore2_unrestrained_residue as t
from mmtbx.regression import tst_clashscore2_unrestrained_residue_3 as t3
assert not t.from_ccd("A")
t.check_restraints_of_the_user()
t3.test_same_name_two_answers()
t3.test_one_group_of_a_residue_unknown()
assert "mmtbx.ligands.rdkit_utils" not in sys.modules
print("library alone OK")
""" % ([p for p in sys.path if p],)
  result = easy_run.fully_buffered([sys.executable, '-c', code],
    use_shell_in_subprocess=False)
  assert result.return_code == 0, '\n'.join(result.stderr_lines)
  assert 'library alone OK' in result.stdout_lines, result.stdout_lines

def test_h_kept_without_option():
  '''H kept, ignore_missing_restraints off: nothing stops, and the clashes
  inside the residue are left out as with the option'''
  cs = run_class(pdb_fco_ala, keep_hydrogens=True)
  check_fco_ala(cs, keep_hydrogens=True)
  assert left_out(cs) == [('FCO', 'L', '499', 9)], left_out(cs)

_fco_mate = []
def fco_mate():
  '''pdb_fco_mate with the clashes with symmetry mates, scored once'''
  if not _fco_mate:
    _fco_mate.append(run_class(pdb_fco_mate, keep_hydrogens=True,
      count_symmetry_clashes=True, ignore_missing_restraints=True))
  return _fco_mate[0]

def test_other_scores():
  '''The score below the B cutoff and, with count_symmetry_clashes, the
  score inside the model are without the clashes inside the residue'''
  # the one clash that is listed has O3 of FCO, B 28.98
  cs = run_class(pdb_fco_ala, keep_hydrogens=True, b_factor_cutoff=25,
    ignore_missing_restraints=True)
  assert len(cs.results) == 1 and cs.results[0].max_b_factor > 25
  assert cs.get_clashscore_b_cutoff() == 0, cs.get_clashscore_b_cutoff()
  # the clash with the mate is the only one
  cs = fco_mate()
  assert cs.get_clashscore() > 0, cs.get_clashscore()
  assert cs.clash_dict_inside_model[''] == 0, cs.clash_dict_inside_model
  assert left_out(cs) == [('FCO', 'L', '499', 9)], left_out(cs)

def test_symmetry_mate():
  '''a clash of the residue with its own symmetry mate is a clash'''
  cs = fco_mate()
  inside = [c for c in cs.results if residue_names(c) == ['FCO', 'FCO']]
  assert inside, [c.id_str() for c in cs.results]
  for c in inside:
    assert isinstance(c, clashscore2.symmetry_clash), c.id_str()
  assert cs.residues_without_restraints['']

if __name__ == '__main__':
  test_h_kept()
  test_h_added()
  test_fast()
  test_per_dot_output()
  test_two_residues_without_restraints()
  test_unl()
  test_one_atom()
  test_h_alone_removed()
  test_library_alone()
  test_h_kept_without_option()
  test_other_scores()
  test_symmetry_mate()
  print('OK')
