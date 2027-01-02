import copy
import csv
import gzip
import os
import random
import shutil
import tempfile
import numpy as np
import iotbx.pdb
import mmtbx
from iotbx.cli_parser import run_program
from libtbx.utils import Sorry, null_out
from mmtbx.programs import pp2_z_reference
from mmtbx.validation import pp2_z
from mmtbx.validation.pp2_z_pairs import extract_pairs
from scitbx.array_family import flex
from io import StringIO

P9 = os.path.join(os.path.dirname(os.path.abspath(mmtbx.__file__)),
  'regression', 'pdbs', 'p9.pdb')
SPLITS = {}  # PDB id of the test input: split
for _i, _split in enumerate(['density'] * 3 + ['calibration'] * 6 +
                            ['test'] * 2):
  SPLITS['1ab%s' % 'abcdefghijk'[_i]] = _split

def _cluster(split, start):
  """First cluster number from start on that belongs to a split."""
  while pp2_z_reference.split_of(str(start)) != split: start += 1
  return start

def _inputs(tmp):
  """Top2018-like files: distorted p9 chains with a high B factor in residue 21
  and a partial occupancy in residue 61."""
  random.seed(0)
  flex.set_random_seed(0)
  pdb_dir, cif_dir = os.path.join(tmp, 'pdbs'), os.path.join(tmp, 'cifs')
  os.makedirs(os.path.join(pdb_dir, 'a', 'b'))
  os.mkdir(cif_dir)
  rows, cluster = [], 0
  for pdbid, split in SPLITS.items():
    cluster = _cluster(split, cluster + 1)
    h = iotbx.pdb.input(P9).construct_hierarchy()
    atoms = h.atoms()
    # mmCIF needs the elements, and would use the segid as chain id
    atoms.set_chemical_element_simple_if_necessary()
    for atom in atoms: atom.segid = '    '
    atoms.set_b(flex.double(atoms.size(), 10.))
    atoms.set_occ(flex.double(atoms.size(), 1.))
    atoms.set_xyz(atoms.extract_xyz() + flex.vec3_double(
      flex.random_double(3 * atoms.size()) * 0.2))
    chain = h.only_model().chains()[0]
    chain.id = 'A'
    for ag in h.atom_groups(): ag.resname = 'ALA'  # few pairs: one class
    for i, b, occ in ((20, 50., 1.), (60, 10., 0.5)):
      residue = chain.residue_groups()[i].atoms()
      residue.set_b(flex.double(residue.size(), b))
      residue.set_occ(flex.double(residue.size(), occ))
    h.write_pdb_file(os.path.join(pdb_dir, 'a', 'b',
                                  '%s_A_pruned_all.pdb' % pdbid))
    # the entry has another chain, which is not in the Top2018 set
    other = chain.detached_copy()
    other.id = 'B'
    other.atoms().set_xyz(other.atoms().extract_xyz() + (100., 0., 0.))
    h.only_model().append_chain(other)
    with gzip.open(os.path.join(cif_dir, pdbid + '.cif.gz'), 'wt') as f:
      f.write(h.as_mmcif_string())
    rows.append((pdbid.upper(), 'A', '%d.0' % cluster))
  for pdbid in ('2bad', '2emp'):  # density chains, see exercise_problems
    rows.append((pdbid, 'A', '%d' % _cluster('density', cluster + 1)))
  metadata = os.path.join(tmp, 'metadata.csv')
  with open(metadata, 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['PDB ID', 'Chain ID', 'Cluster Number for 30%  Seq. Identity'])
    w.writerows(rows)
  return pdb_dir, cif_dir, metadata

def _build(inputs, out, args=(), log=None):
  return run_program(program_class=pp2_z_reference.Program,
    args=['pdb_dir=%s' % inputs[0], 'cif_dir=%s' % inputs[1],
          'metadata=%s' % inputs[2], 'output_file=%s' % out] + list(args),
    logger=log or null_out())

def _expect_sorry(text, *args, **kw):
  try:
    _build(*args, **kw)
  except Sorry as e:
    assert text in str(e), str(e)
  else:
    raise AssertionError("no error: %s" % text)

def exercise_split():
  """The split depends on the cluster number, however it is written."""
  assert pp2_z_reference.split_of('13.0') == pp2_z_reference.split_of(' 13')
  splits = [pp2_z_reference.split_of(str(i)) for i in range(1000)]
  assert 750 < splits.count('density') < 850
  assert splits.count('calibration') > 60 and splits.count('test') > 60

def exercise_build(inputs, out):
  result = _build(inputs, out)
  assert result.problems == [], result.problems
  payload = pp2_z.load_reference(out).payload
  # 133 pairs in p9; residues 21 and 61 are each in the four-residue fragments
  # of 4 pairs
  assert payload['pooled']['n_pairs'] == 3 * (133 - 8), payload['pooled']
  assert sum(c['n_pairs'] for c in payload['classes'].values()) == 3 * 125
  assert 'typical' in payload
  assert '%%' not in str(payload['provenance'])
  # calibrated on all residues of the calibration chains, and on nothing else
  tables = []
  for pdbid, split in SPLITS.items():
    if split != 'calibration': continue
    t = extract_pairs(iotbx.pdb.input(os.path.join(
      inputs[1], pdbid + '.cif.gz')).construct_hierarchy())
    t = {k: v[t['chain_id'] == 'A'] for k, v in t.items()}
    assert len(t['phi1']) == 133
    t['pdbid'] = np.array([pdbid] * 133)
    tables.append(t)
  direct = copy.deepcopy(payload)
  pp2_z.fit_calibration(direct, {k: np.concatenate([t[k] for t in tables])
                                 for k in tables[0]})
  for kind in pp2_z.KINDS:
    for key in payload['calibration'][kind]:
      assert np.allclose(direct['calibration'][kind][key],
        payload['calibration'][kind][key], rtol=1e-9, atol=1e-9), (kind, key)
  checks = dict(((c.split, c.kind), c) for c in result.checks)
  for kind, name in zip(pp2_z.KINDS, pp2_z.VALUES):
    c = checks[('calibration', name)]
    assert (c.n_chains, c.n_pairs) == (6, 6 * 133), (c.n_chains, c.n_pairs)
    # SD 1, or less if the few chains differ less than expected by chance;
    # then nothing is left for the spread between chains
    assert abs(c.mean) < 0.05 and 0 < c.sd < 1 + 1e-6, (c.mean, c.sd)
    s_between = payload['calibration'][kind]['s_between']
    assert c.sd > 1 - 1e-6 or s_between < 1e-6, (c.sd, s_between)
    assert checks[('test', name)].n_chains == 2

def exercise_output_file(inputs, out):
  """Checked before the work starts; an existing file is kept."""
  with open(out, 'rb') as f: before = f.read()
  _expect_sorry('already exists', inputs, out)
  with open(out, 'rb') as f: assert f.read() == before
  _expect_sorry('output_file', inputs, os.path.join(out + '_none', 'a.gz'))
  _expect_sorry('output_file', inputs, None)
  _build(inputs, out, args=['--overwrite'])

def exercise_problems(inputs, tmp):
  """Files that cannot be used are listed, also if the build fails."""
  pdb_dir = os.path.join(tmp, 'pdbs_bad')
  shutil.copytree(inputs[0], pdb_dir)
  good = os.path.join(pdb_dir, 'a', 'b', '1aba_A_pruned_all.pdb')
  shutil.copy(good, os.path.join(pdb_dir, '3new_A_pruned_all.pdb'))
  shutil.copy(good, os.path.join(pdb_dir, '1aba_A_pruned_all.pdb'))
  open(os.path.join(pdb_dir, '2emp_A_pruned_all.pdb'), 'w').close()
  open(os.path.join(pdb_dir, '3odd_pruned_all.pdb'), 'w').close()
  with open(good) as f: line = f.readline()
  with open(os.path.join(pdb_dir, '2bad_A_pruned_all.pdb'), 'w') as f:
    f.write(line[:30] + 'not a number' + line[42:])
  cif_dir = os.path.join(tmp, 'cifs_bad')
  shutil.copytree(inputs[1], cif_dir)
  os.remove(os.path.join(cif_dir, '1abk.cif.gz'))
  out = os.path.join(tmp, 'bad.json.gz')
  log = StringIO()
  result = _build((pdb_dir, cif_dir, inputs[2]), out, log=log)
  assert len(result.problems) == 6, result.problems
  for name, text in (('3new_A', 'not in the metadata'),
                     ('3odd', 'not in the metadata'),
                     ('1aba_A', 'more than one file'),
                     ('2emp_A', 'no pairs'), ('2bad_A', 'Error'),
                     ('1abk', 'not found')):
    found = [p for p in result.problems if name in p]
    assert len(found) == 1 and text in found[0], (name, result.problems)
    assert found[0] in log.getvalue()
  # the repeated chain counts once
  assert pp2_z.load_reference(out).payload['pooled']['n_pairs'] == 3 * 125
  # all or nearly all complete entries missing
  for pdbid, split in SPLITS.items():
    if split == 'calibration' and pdbid != '1abd':
      os.remove(os.path.join(cif_dir, pdbid + '.cif.gz'))
  log = StringIO()
  _expect_sorry('Only 1 calibration chain', (inputs[0], cif_dir, inputs[2]),
                out + '2', log=log)
  assert '1abe.cif.gz: file not found' in log.getvalue()
  empty = os.path.join(tmp, 'empty')
  os.mkdir(empty)
  _expect_sorry('1abd.cif.gz: file not found', (inputs[0], empty, inputs[2]),
                out + '3')

def exercise_few_pairs():
  """A class without spread is named; the reference is not to blame."""
  n = 200
  pairs = {k: np.full(n, v) for k, v in (('phi1', -63.), ('psi1', -42.),
                                         ('phi2', -63.), ('psi2', -42.))}
  pairs.update(pair_class=np.array(['general|glycine'] * n),
               ss1=np.array(['H'] * n), ss2=np.array(['H'] * n),
               split=np.array(['density'] * n))
  try:
    pp2_z_reference.build_payload(pairs, pairs)
  except Sorry as e:
    assert 'general|glycine' in str(e) and '200' in str(e), str(e)
  else:
    raise AssertionError("class without spread accepted")

def exercise_missing_input(tmp):
  try:
    run_program(program_class=pp2_z_reference.Program, logger=null_out(),
                args=['pdb_dir=%s' % tmp, 'cif_dir=%s' % tmp])
  except Sorry as e:
    assert 'metadata' in str(e), str(e)
  else:
    raise AssertionError("missing metadata accepted")

def exercise_bad_metadata(tmp):
  """The column or row at fault is named."""
  cluster = pp2_z_reference.CLUSTER_COLUMN
  for header, row, text in (
      (['PDB ID', 'Chain ID', cluster], ['1abc', 'A', ''], '1abc A'),
      (['PDB', 'Chain ID', cluster], ['1abc', 'A', '1'], '"PDB ID"'),
      (['PDB ID', 'Chain ID', 'x'], ['1abc', 'A', '1'], cluster)):
    metadata = os.path.join(tmp, 'bad.csv')
    with open(metadata, 'w', newline='') as f:
      csv.writer(f).writerows([header, row])
    try:
      pp2_z_reference.read_splits(metadata)
    except Sorry as e:
      assert text in str(e), str(e)
    else:
      raise AssertionError("bad metadata accepted: %s" % text)

def run():
  exercise_split()
  exercise_few_pairs()
  with tempfile.TemporaryDirectory() as tmp:
    inputs = _inputs(tmp)
    out = os.path.join(tmp, 'reference.json.gz')
    exercise_build(inputs, out)
    exercise_output_file(inputs, out)
    exercise_problems(inputs, tmp)
    exercise_missing_input(tmp)
    exercise_bad_metadata(tmp)
  print("OK")

if __name__ == '__main__':
  run()
