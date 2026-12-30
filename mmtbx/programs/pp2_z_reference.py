"""
Build the reference file of the (phi,psi)2-Z score (phenix.phi_psi_2_Z),
chem_data/pp2_z/top2018_pp2_z_reference.json.gz, from the Top2018 chains.
For developers, so it has no command; run it as

  libtbx.python mmtbx/programs/pp2_z_reference.py pdb_dir=... cif_dir=... \\
    metadata=... nproc=4
"""

import csv
import datetime
import os
import zlib

import numpy as np
import iotbx.pdb
from libtbx import easy_mp, group_args
from libtbx.program_template import ProgramTemplate
from libtbx.str_utils import format_value
from libtbx.utils import Sorry
from mmtbx.validation import pp2_z, pp2_z_density
from mmtbx.validation.pp2_z_pairs import extract_pairs

# Smoothing width (grid cells), share of the independence model and shrinkage
# towards the pooled density: the best likelihood of held-out pairs on a grid
# of values.
SIGMA_BINS = 0.5
MIX_LAMBDA = 0.01
KAPPA = 1000.
MAX_B = 30.      # density pairs: all four residues below this, occupancy 1
MIN_PAIRS = 10   # chains with fewer pairs are not used for the calibration
MIN_CHAINS = 5   # the calibration has four coefficients
PDB_SUFFIX = '_pruned_all.pdb'
CLUSTER_COLUMN = 'Cluster Number for 30% Seq. Identity'


def split_of(cluster):
  """
  Split of a sequence cluster, so that similar chains are never in two splits.

  Parameters
  ----------
  cluster : str
      Cluster number; "13" and "13.0" are the same.

  Returns
  -------
  str
      'density' (8 of 10 clusters), 'calibration' or 'test'.
  """
  m = zlib.crc32(str(int(float(cluster))).encode()) % 10
  if m < 8: return 'density'
  return 'calibration' if m == 8 else 'test'


def read_splits(metadata):
  """
  Split of each chain in the Top2018 metadata.

  Parameters
  ----------
  metadata : str
      Name of the csv file.

  Returns
  -------
  dict
      {(PDB id in lower case, chain id): split}
  """
  with open(metadata, newline='') as f:
    reader = csv.DictReader(f)
    columns = {}  # the file has two blanks in one of the names
    for c in reader.fieldnames or []: columns[' '.join(c.split())] = c
    for name in ('PDB ID', 'Chain ID', CLUSTER_COLUMN):
      if name not in columns:
        raise Sorry('No column "%s" in %s' % (name, metadata))
    splits = {}
    for row in reader:
      pdbid, chain, cluster = [(row[columns[name]] or '').strip() for name in (
        'PDB ID', 'Chain ID', CLUSTER_COLUMN)]
      try:
        splits[(pdbid.lower(), chain)] = split_of(cluster)
      except ValueError:
        raise Sorry('Bad cluster number "%s" for %s %s in %s' % (
          cluster, pdbid, chain, metadata))
    return splits


def _extract(job):
  """(pair table, None) of the wanted chains of a file (all if chains is
  None), or (None, problem)."""
  file_name, pdbid, chains, split, filtered = job
  try:
    pairs = extract_pairs(iotbx.pdb.input(file_name).construct_hierarchy())
  except Exception as e:  # one bad file in thousands: report it and go on
    return None, '%s: %s: %s' % (file_name, type(e).__name__, e)
  keep = np.ones(len(pairs['phi1']), dtype=bool)
  if chains is not None:
    keep &= np.isin(pairs['chain_id'], chains)
  if filtered:
    keep &= (pairs['max_b'] < MAX_B) & (pairs['min_occ'] == 1.0)
  pairs = {k: v[keep] for k, v in pairs.items()}
  pairs['pdbid'] = np.array([pdbid] * keep.sum(), dtype=str)
  pairs['split'] = np.array([split] * keep.sum(), dtype=str)
  if chains is None:
    return pairs, None if keep.any() else '%s: no pairs' % file_name
  missing = sorted(set(chains) - set(pairs['chain_id'].tolist()))
  if missing:
    return pairs, '%s: no pairs in chain %s' % (file_name, missing)
  return pairs, None


def _extract_all(jobs, problems, nproc):
  """(joined pair table, problems) of a list of jobs for _extract; problems:
  those met before."""
  results = easy_mp.pool_map(processes=nproc, func=_extract, iterable=jobs,
                             chunksize=8)
  tables = [t for t, problem in results if t is not None and len(t['phi1'])]
  problems = problems + [p for t, p in results if p is not None]
  if not tables:
    raise Sorry("No (phi,psi) pairs found in %d input files. %s" % (
      len(jobs), ' '.join(problems[:3])))
  return ({k: np.concatenate([t[k] for t in tables]) for k in tables[0]},
          problems)


def _select(pairs, selection):
  return {k: v[selection] for k, v in pairs.items()}


def filtered_pairs(pdb_dir, splits, nproc=1):
  """
  Well-ordered pairs of the Top2018 chains.

  Parameters
  ----------
  pdb_dir : str
      Folder with files <PDB id>_<chain id>_pruned_all.pdb at any depth.
  splits : dict
      See read_splits; chains that are not in it are left out.
  nproc : int, optional

  Returns
  -------
  tuple of (dict, list of str)
      Pair table with pdbid and split, and the problems met.
  """
  jobs, problems, seen = [], [], set()
  for folder, dirs, files in sorted(os.walk(pdb_dir)):
    for name in sorted(files):
      if not name.endswith(PDB_SUFFIX): continue
      pdbid, _, chain = name[:-len(PDB_SUFFIX)].partition('_')
      split = splits.get((pdbid.lower(), chain))
      if split is None:
        problems.append('%s: not in the metadata' % name)
      elif (pdbid.lower(), chain) in seen:
        problems.append('%s: more than one file; the first is used' % name)
      else:
        seen.add((pdbid.lower(), chain))
        jobs.append((os.path.join(folder, name), pdbid.lower(), None, split,
                     True))
  return _extract_all(jobs, problems, nproc)


def complete_chain_pairs(cif_dir, pairs, nproc=1):
  """
  All pairs of the calibration and test chains in the deposited models, since
  a model is scored on every residue, not only on the well-ordered ones.

  Parameters
  ----------
  cif_dir : str
      Folder with the PDB entries as <PDB id in lower case>.cif.gz.
  pairs : dict
      See filtered_pairs; tells which chains are used.
  nproc : int, optional

  Returns
  -------
  tuple of (dict, list of str)
      Pair table with pdbid and split, and the problems met.
  """
  wanted = {}
  for pdbid, split, chain in sorted(set(zip(*[
      pairs[k].tolist() for k in ('pdbid', 'split', 'chain_id')]))):
    if split == 'density': continue
    if (pdbid, split) not in wanted: wanted[(pdbid, split)] = []
    wanted[(pdbid, split)].append(chain)
  jobs, problems = [], []
  for (pdbid, split), chains in wanted.items():
    file_name = os.path.join(cif_dir, pdbid + '.cif.gz')
    if os.path.isfile(file_name):
      jobs.append((file_name, pdbid, chains, split, False))
    else:
      problems.append('%s: file not found' % file_name)
  return _extract_all(jobs, problems, nproc)


def build_payload(pairs, complete):
  """
  Contents of the reference file.

  Parameters
  ----------
  pairs, complete : dict
      Pair tables of filtered_pairs and complete_chain_pairs.

  Returns
  -------
  dict
  """
  density = _select(pairs, pairs['split'] == 'density')
  calibration = _select(complete, complete['split'] == 'calibration')
  index = pp2_z_density.cell_index(*[density[k] for k in pp2_z.ANGLES])

  def counts(selection):
    cells, n = np.unique(index[selection], return_counts=True)
    return {'n_pairs': int(n.sum()), 'index': cells.tolist(),
            'count': n.tolist()}
  classes = density['pair_class']
  payload = {
    'format': pp2_z_density.REFERENCE_FORMAT,
    'version': pp2_z_density.REFERENCE_VERSION,
    'grid_step': pp2_z_density.GRID_STEP,
    'sigma_bins': SIGMA_BINS, 'mix_lambda': MIX_LAMBDA, 'kappa': KAPPA,
    'pooled': counts(np.ones(len(index), dtype=bool)),
    'classes': {c: counts(classes == c)
                for c in sorted(set(classes.tolist()))},
    'calibration': pp2_z.null_calibration(),
    'typical': pp2_z.null_typical(),
    'provenance': {
      'source': 'Top2018 chains; built by mmtbx/programs/pp2_z_reference.py',
      'date': datetime.date.today().isoformat(),
      'filters': 'density: B < %g and occupancy 1 for all four residues of '
                 'the fragment' % MAX_B,
      'split': 'crc32(30% identity cluster) % 10: 0-7 density, '
               '8 calibration, 9 test',
      'calibration': 'complete deposited chains, no B or occupancy filter'}}
  pp2_z.fit_reference_constants(payload, density)
  # a constant value cannot be normalised (its SD can be a rounding error)
  for c, entry in payload['classes'].items():
    for e in [entry] + list(entry.get('ss', {}).values()):
      if min(e['sd_joint'], e['sd_pairing']) < 1e-6:
        raise Sorry('Not enough density pairs to normalise class %s: %d pairs '
                    'without any spread.' % (c, e['n_pairs']))
  n_chains = sum(np.unique(pp2_z.chain_keys(calibration),
                           return_counts=True)[1] >= MIN_PAIRS)
  if n_chains < MIN_CHAINS:
    raise Sorry('Only %d calibration chain(s) with %d pairs or more; at least '
                '%d are needed.' % (n_chains, MIN_PAIRS, MIN_CHAINS))
  pp2_z.fit_calibration(payload, calibration, MIN_PAIRS)
  pp2_z.fit_typical(payload, calibration, MIN_PAIRS)
  return payload


def check_reference(reference, complete):
  """
  Z-scores of the complete chains. The calibration chains have mean about 0
  and SD 1 by construction; the test chains should come close.

  Parameters
  ----------
  reference : mmtbx.validation.pp2_z.reference
  complete : dict
      See complete_chain_pairs.

  Returns
  -------
  list of group_args
      split, kind, n_chains, n_pairs, mean and sd.
  """
  checks = []
  for split in ('calibration', 'test'):
    pairs = _select(complete, complete['split'] == split)
    key = pp2_z.chain_keys(pairs)
    order = np.argsort(key, kind='stable')
    starts = np.unique(key[order], return_index=True)[1]
    results = [pp2_z.score_pair_table(_select(pairs, rows), reference,
                                      MIN_PAIRS)
               for rows in np.split(order, starts[1:])
               if len(rows) >= MIN_PAIRS]
    for kind in pp2_z.VALUES:
      z = [getattr(r, kind) for r in results]
      values = np.array([x.value for x in z])
      checks.append(group_args(split=split, kind=kind, n_chains=len(z),
        n_pairs=sum(x.n for x in z),
        mean=float(values.mean()) if z else None,
        sd=float(values.std()) if z else None))
  return checks


class Program(ProgramTemplate):

  description = '''
Build the reference file of the (phi,psi)2-Z score from the Top2018 chains.

Inputs:
  pdb_dir   Top2018 chains (residue-filtered, 70% homology level), files
            <PDB id>_<chain id>_pruned_all.pdb
  metadata  the csv file that comes with them, with the sequence clusters
  cif_dir   the PDB entries of the calibration and test chains, files
            <PDB id in lower case>.cif.gz; missing ones are listed
  '''

  datatypes = ['phil']

  master_phil_str = """\
  pdb_dir = None
    .type = path
    .help = Folder with the Top2018 chains
  cif_dir = None
    .type = path
    .help = Folder with the complete PDB entries
  metadata = None
    .type = path
    .help = Top2018 metadata (csv)
  output_file = top2018_pp2_z_reference.json.gz
    .type = path
    .help = Reference file to write
  nproc = 1
    .type = int(value_min=1)
    .help = Number of processes
"""

  def validate(self):
    for name, exists in (('pdb_dir', os.path.isdir),
                         ('cif_dir', os.path.isdir),
                         ('metadata', os.path.isfile)):
      path = getattr(self.params, name)
      if path is None or not exists(path):
        raise Sorry('%s not found: %s' % (name, path))
    out = self.params.output_file
    if out is None or not os.path.isdir(os.path.dirname(os.path.abspath(out))):
      raise Sorry('Folder of output_file not found: %s' % out)
    if os.path.isdir(out):
      raise Sorry('output_file is a folder: %s' % out)
    if os.path.exists(out) and not self.data_manager.get_overwrite():
      raise Sorry('%s already exists; use --overwrite to replace it.' % out)

  def _show_problems(self, problems):
    print('%d problems' % len(problems), file=self.logger)
    for problem in problems:
      print('  ' + problem, file=self.logger)

  def run(self):
    p = self.params
    pairs, problems = filtered_pairs(p.pdb_dir, read_splits(p.metadata),
                                     p.nproc)
    print('%d pairs in the Top2018 chains' % len(pairs['phi1']),
          file=self.logger)
    self._show_problems(problems)
    complete, more = complete_chain_pairs(p.cif_dir, pairs, p.nproc)
    print('%d pairs in the complete calibration and test chains' %
          len(complete['phi1']), file=self.logger)
    self._show_problems(more)
    pp2_z_density.write_reference(p.output_file,
                                  build_payload(pairs, complete))
    checks = check_reference(pp2_z.load_reference(p.output_file), complete)
    for c in checks:
      print('%-11s %-8s Z of %d chains: mean %s, SD %s' % (c.split, c.kind,
        c.n_chains, format_value('%.3f', c.mean), format_value('%.3f', c.sd)),
        file=self.logger)
    print('Wrote %s' % p.output_file, file=self.logger)
    self.result = group_args(checks=checks, problems=problems + more)

  def get_results(self):
    return self.result


if __name__ == '__main__':
  from iotbx.cli_parser import run_program
  run_program(program_class=Program)
