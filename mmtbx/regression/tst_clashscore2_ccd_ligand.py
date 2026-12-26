'''
clashscore2 on a ligand that reduce2 describes from the CCD (TPT, not in the
monomer library or GeoStd): probe2's model has the bonds of the dictionary
that placement generates, whether clashscore2 adds the H or keeps them.
'''
import json
import os
import shutil
import sys
import tempfile
import threading
import iotbx.pdb
import iotbx.phil
import mmtbx.model
from io import StringIO
from iotbx.cli_parser import run_program
from iotbx.data_manager import DataManager
from libtbx import easy_run
from libtbx.utils import null_out
from mmtbx.chemical_components import get_cif_filename
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.probe import Helpers
from mmtbx.validation import clashscore2

# TPT with the H of mmtbx.reduce2; the water O is 2.0 A from H14
pdb_str = '''
HETATM    1  C1  TPT A 480      78.516  46.105  25.353  0.90 24.43           C
HETATM    2  C10 TPT A 480      78.824  43.518  30.221  0.90 45.38           C
HETATM    3  C11 TPT A 480      77.914  42.468  29.673  0.90 50.45           C
HETATM    4  C12 TPT A 480      77.607  41.469  30.550  0.90 16.84           C
HETATM    5  C13 TPT A 480      76.825  40.413  30.196  0.90 19.26           C
HETATM    6  C14 TPT A 480      76.289  40.309  28.936  0.90100.00           C
HETATM    7  C15 TPT A 480      76.635  41.239  28.023  0.90 40.27           C
HETATM    8  C2  TPT A 480      79.155  47.284  25.061  0.90 89.68           C
HETATM    9  C3  TPT A 480      79.930  47.925  26.024  0.90 94.93           C
HETATM   10  C4  TPT A 480      80.086  47.379  27.281  0.90100.00           C
HETATM   11  C5  TPT A 480      79.435  46.213  27.578  0.90  7.99           C
HETATM   12  C6  TPT A 480      79.564  45.502  28.929  0.90 29.55           C
HETATM   13  C7  TPT A 480      80.274  45.923  30.032  0.90100.00           C
HETATM   14  C8  TPT A 480      80.250  45.167  31.210  0.90100.00           C
HETATM   15  C9  TPT A 480      79.554  43.959  31.301  0.90 45.52           C
HETATM   16  N1  TPT A 480      78.596  45.649  26.606  0.90 13.24           N
HETATM   17  N2  TPT A 480      78.869  44.331  29.089  0.90 27.53           N
HETATM   18  N3  TPT A 480      77.426  42.244  28.444  0.90 21.02           N
HETATM   19 PT1  TPT A 480      77.954  43.783  27.190  0.90 63.06          PT
HETATM   20  H1  TPT A 480      78.043  45.637  24.704  0.90 24.43           H
HETATM   21  H2  TPT A 480      79.068  47.656  24.213  0.90 89.68           H
HETATM   22  H3  TPT A 480      80.348  48.730  25.819  0.90 94.93           H
HETATM   23  H12 TPT A 480      77.940  41.507  31.417  0.90 16.84           H
HETATM   24  H13 TPT A 480      76.651  39.748  30.822  0.90 19.26           H
HETATM   25  H14 TPT A 480      75.705  39.619  28.718  0.90100.00           H
HETATM   26  H15 TPT A 480      76.342  41.191  27.142  0.90 40.27           H
HETATM   27  H4  TPT A 480      80.625  47.799  27.912  0.90100.00           H
HETATM   28  H7  TPT A 480      80.770  46.709  29.997  0.90100.00           H
HETATM   29  H8  TPT A 480      80.712  45.479  31.954  0.90100.00           H
HETATM   30  H9  TPT A 480      79.586  43.461  32.086  0.90 45.52           H
HETATM   31  O   HOH A 501      74.449  38.135  28.250  1.00 30.00           O
END
'''

water_h = '''\
HETATM   32  H1  HOH A 501      74.449  38.135  29.210  1.00 30.00           H
HETATM   33  H2  HOH A 501      73.520  38.135  28.010  1.00 30.00           H
'''

# FCO (1cc1): the CCD reader cannot use its entry; one water with H
pdb_fco = '''
CRYST1  110.390   63.700   99.580  90.00  90.00  90.00 P 21 21 21
HETATM 5890 FE   FCO L 499      37.915   8.881  46.642  1.00 21.64          FE
HETATM 5891  C1  FCO L 499      37.605   8.324  48.404  1.00 22.28           C
HETATM 5892  N1  FCO L 499      37.561   7.902  49.504  1.00 16.70           N
HETATM 5893  C2  FCO L 499      39.589   8.016  46.622  1.00 23.66           C
HETATM 5894  N2  FCO L 499      40.563   7.357  46.576  1.00 20.67           N
HETATM 5895  C3  FCO L 499      36.799   7.586  45.825  1.00 28.98           C
HETATM 5896  O3  FCO L 499      36.116   6.653  45.546  1.00 28.98           O
HETATM 9001  O   HOH L 601      34.200   5.000  45.000  1.00 30.00           O
HETATM 9002  H1  HOH L 601      34.200   5.000  45.960  1.00 30.00           H
HETATM 9003  H2  HOH L 601      33.270   5.000  44.760  1.00 30.00           H
END
'''

def pdb_str_without_ligand_h():
  '''
  pdb_str with no H on TPT; the water has its H, so the model has H to keep
  '''
  return ''.join(l + '\n' for l in pdb_str.splitlines()
    if l[76:78].strip() != 'H' and not l.startswith('END')) + water_h

def available(name='TPT'):
  if not os.path.isfile(get_cif_filename(name)):
    print('Skipping: no CCD'); return False
  try: import rdkit # import dependency
  except ImportError:
    print('Skipping: no RDKit'); return False
  return True

def placement_bonds():
  '''
  Bonds (atom name pairs) of the dictionary that placement generates for TPT,
  between atoms of the model (its CL1 is not there)
  '''
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=pdb_str), log=null_out())
  o = reduce_hydrogen.place_hydrogens(model=model)
  o.run()
  assert o.auto_restraint_names == ['auto_TPT'], o.auto_restraint_names
  # placement drops its dictionary from the model
  assert not o.get_model().get_restraint_objects()
  comp = o._auto_restraint_objects[0]['comp_TPT']
  bonds = set(frozenset(pair) for pair in zip(
    comp['_chem_comp_bond.atom_id_1'], comp['_chem_comp_bond.atom_id_2']))
  assert len(bonds) == 35, len(bonds)
  names = set(a.name.strip() for a in o.get_model().get_hierarchy().atoms())
  return set(b for b in bonds if b <= names)

def run_clashscore2(keep_hydrogens, model_str=pdb_str):
  dm = DataManager()
  dm.process_model_str('model', model_str)
  probe_params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract()
  return clashscore2.clashscore2(probe_parameters=probe_params.probe,
    data_manager=dm, keep_hydrogens=keep_hydrogens, keep_processed_model=True,
    out=null_out())

def ligand_bonds(model):
  '''
  Bonds (atom name pairs) between TPT atoms in the model's restraints
  '''
  atoms = model.get_hierarchy().atoms()
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  assert asu.size() == 0
  result = set()
  for p in simple:
    pair = [atoms[i] for i in p.i_seqs]
    if [a for a in pair if a.parent().resname != 'TPT']: continue
    result.add(frozenset(a.name.strip() for a in pair))
  return result

def check(keep_hydrogens):
  expected = placement_bonds()
  assert len(expected) == 34, len(expected)
  cs = run_clashscore2(keep_hydrogens=keep_hydrogens)
  # the one clash is the water on H14; none inside the ligand
  clashes = [sorted((a.resname.strip(), a.name.strip())
    for a in c.atoms_info) for c in cs.results]
  assert clashes == [[('HOH', 'O'), ('TPT', 'H14')]], clashes
  # probe2's model has the bonds of placement's dictionary
  bonds = ligand_bonds(cs.processed_model)
  assert bonds == expected, (sorted(map(sorted, bonds ^ expected)))
  # a ligand that has its restraints from the CCD is not reported as one
  # without restraints
  assert cs.residues_without_restraints == {}, cs.residues_without_restraints
  out = StringIO()
  cs.show_summary(out=out)
  assert 'without restraints' not in out.getvalue(), out.getvalue()
  # the model handed on has no generated dictionary
  assert not [name for name, _ in
    cs.hydrogenated_model.get_restraint_objects() or []
    if name.startswith('auto_')]
  return cs

def test_adds_h():
  '''
  clashscore2 adds the H: it stopped with "Found Hydrogen with no neigbors"
  '''
  check(keep_hydrogens=False)

def test_keeps_h():
  '''
  The H of the input are kept, no placement runs: the same result
  '''
  check(keep_hydrogens=True)

def test_same_clashes():
  added = check(keep_hydrogens=False)
  kept = check(keep_hydrogens=True)
  ids = lambda cs: [c.id_str() for c in cs.results]
  assert ids(added) == ids(kept)
  assert added.get_clashscore() == kept.get_clashscore()

def test_no_clash_inside_ligand():
  '''
  TPT without H, the H of the input (those of the water) kept: it finished
  before too, but with no bonds in TPT its bonded atoms were 52 clashes.
  '''
  cs = run_clashscore2(keep_hydrogens=True,
    model_str=pdb_str_without_ligand_h())
  inside = [c.id_str() for c in cs.results
    if [a.resname.strip() for a in c.atoms_info] == ['TPT', 'TPT']]
  assert not inside, (len(inside), inside[:3])

def test_other_import_error():
  '''
  With RDKit there, an ImportError from the CCD lookup is not swallowed
  '''
  def broken(model, ccd_message_out=None):
    raise ImportError('not RDKit')
  original = reduce_hydrogen.add_ccd_restraint_objects
  reduce_hydrogen.add_ccd_restraint_objects = broken
  try:
    clashscore2.restraint_objects_with_ccd(fco_model())
  except ImportError as e:
    assert str(e) == 'not RDKit', e
  else:
    raise AssertionError('the ImportError was swallowed')
  finally:
    reduce_hydrogen.add_ccd_restraint_objects = original

def test_no_rdkit():
  '''
  Without RDKit there is no CCD reader. A model that keeps its H needed none
  before (TPT without H, unbonded; the water has the H): it still finishes.
  '''
  code = """
import sys
sys.path[:0] = %r
sys.modules["rdkit"] = None
from mmtbx.regression import tst_clashscore2_ccd_ligand as t
cs = t.run_clashscore2(keep_hydrogens=True,
  model_str=t.pdb_str_without_ligand_h())
assert "mmtbx.ligands.rdkit_utils" not in sys.modules
print("clashscore", cs.get_clashscore() is not None)
""" % ([p for p in sys.path if p],)
  result = easy_run.fully_buffered([sys.executable, "-c", code],
    use_shell_in_subprocess=False)
  assert result.return_code == 0, "\n".join(result.stderr_lines)
  assert "clashscore True" in result.stdout_lines, result.stdout_lines

def fco_reader_reset():
  '''
  The CCD reader prints its message once per process and residue name: make
  the next FCO lookup print it. False without the CCD or RDKit.
  '''
  if not available('FCO'): return False
  from mmtbx.ligands import rdkit_utils
  rdkit_utils.ccd_read_errors.pop('FCO', None)
  return True

def fco_model():
  return mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=pdb_fco), log=null_out())

def program_output(program_class, *args):
  '''
  (stdout, stderr) of the program on pdb_fco, run in this process as the
  command runs it. None without the CCD or RDKit. The model file is in a
  temporary directory.
  '''
  if not fco_reader_reset(): return None
  tmp = tempfile.mkdtemp(prefix='tst_clashscore2_ccd_ligand_')
  out, err = sys.stdout, sys.stderr
  try:
    file_name = os.path.join(tmp, 'fco.pdb')
    with open(file_name, 'w') as f: f.write(pdb_fco)
    sys.stdout, sys.stderr = StringIO(), StringIO()
    run_program(program_class=program_class, args=[file_name] + list(args),
      hide_parsing_output=True)
    result = sys.stdout.getvalue(), sys.stderr.getvalue()
  finally:
    sys.stdout, sys.stderr = out, err
    shutil.rmtree(tmp)
  return result

def test_json_stdout():
  '''
  The program with json=True and the H kept: stdout is the JSON alone. The
  CCD reader's message (new with restraint_objects_with_ccd()) is on stderr.
  '''
  from mmtbx.programs import clashscore2 as program
  result = program_output(program.Program, 'keep_hydrogens=True',
    'verbose=False', 'json=True')
  if result is None: return
  printed, messages = result
  assert json.loads(printed)['validation_type'] == 'clashscore'
  assert 'Could not read CCD entry FCO' in messages, messages

def test_working_directory_untouched():
  '''
  program_output() and the two programs write nothing into the working
  directory, and not over a file of the name the helper once used. In a
  directory of its own: parallel tests can share theirs.
  '''
  from mmtbx.programs import clashscore2, undowser2
  name, content = 'tst_clashscore2_ccd_ligand_fco.pdb', b'planted\n'
  start = os.getcwd()
  tmp = tempfile.mkdtemp(prefix='tst_clashscore2_ccd_ligand_cwd_')
  try:
    os.chdir(tmp)
    with open(name, 'wb') as f: f.write(content)
    for program, args in ((clashscore2, ('verbose=False',)), (undowser2, ())):
      if program_output(program.Program, 'keep_hydrogens=True', 'json=True',
          *args) is None: return
      with open(name, 'rb') as f: assert f.read() == content
      assert os.listdir('.') == [name], os.listdir('.')
  finally:
    os.chdir(start)
    shutil.rmtree(tmp)

def test_message_stream():
  '''
  The CCD reader's message goes to the stream given; to stdout without one
  '''
  for given in (True, False):
    if not fco_reader_reset(): return
    out, sys.stdout = sys.stdout, StringIO()
    stream = StringIO()
    try:
      if given:
        reduce_hydrogen.add_ccd_restraint_objects(fco_model(),
          ccd_message_out=stream)
      else:
        reduce_hydrogen.add_ccd_restraint_objects(fco_model())
      printed = sys.stdout.getvalue()
    finally:
      sys.stdout = out
    texts = (stream.getvalue(), printed) if given else (printed,
      stream.getvalue())
    assert texts[0].startswith('Could not read CCD entry FCO: '), texts
    assert len(texts[0].splitlines()) == 1 and texts[1] == '', texts

def test_overlapping_calls():
  '''
  Two restraint_objects_with_ccd() in threads, the second inside the CCD
  lookup while the first returns: sys.stdout stays what it was (a redirect
  around the lookup left it pointing at stderr).
  '''
  entered = [threading.Event(), threading.Event()]
  leave = [threading.Event(), threading.Event()]
  original = reduce_hydrogen.add_ccd_restraint_objects
  def gated(*args, **kwargs):
    i = int(threading.current_thread().name)
    entered[i].set()
    try: return original(*args, **kwargs)
    finally: assert leave[i].wait(60)
  errors = []
  def work(model):
    try: clashscore2.restraint_objects_with_ccd(model)
    except BaseException as e: errors.append(e)
  threads = [threading.Thread(name=str(i), args=(fco_model(),), target=work)
    for i in (0, 1)]
  out, err = sys.stdout, sys.stderr
  printed, messages = StringIO(), StringIO()
  sys.stdout, sys.stderr = printed, messages
  reduce_hydrogen.add_ccd_restraint_objects = gated
  try:
    for i in (0, 1):
      threads[i].start()
      assert entered[i].wait(60)
    print('both inside')
    leave[0].set(); threads[0].join()
    leave[1].set(); threads[1].join()
    print('after')
  finally:
    reduce_hydrogen.add_ccd_restraint_objects = original
    sys.stdout, sys.stderr = out, err
  # an exception in a worker does not come through join()
  if errors: raise errors[0]
  assert printed.getvalue() == 'both inside\nafter\n', (printed.getvalue(),
    messages.getvalue())

if __name__ == '__main__':
  test_no_rdkit()
  test_json_stdout()
  test_working_directory_untouched()
  test_message_stream()
  if available():
    test_overlapping_calls()
    test_adds_h()
    test_keeps_h()
    test_same_clashes()
    test_no_clash_inside_ligand()
    test_other_import_error()
  print('OK')
