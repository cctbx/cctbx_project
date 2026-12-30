import iotbx.pdb
import mmtbx
from pathlib import Path
from mmtbx.validation import pp2_z_pairs

KEYS = ['phi1', 'psi1', 'phi2', 'psi2', 'pair_class', 'ss1',
        'ss2', 'max_b', 'min_occ', 'chain_id', 'resid1',
        'resname1', 'resname2', 'resid2', 'chain_copy']

def _p9_file():
  return str(Path(mmtbx.__file__).parent / 'regression' / 'pdbs' / 'p9.pdb')

def _p9_lines():
  fn = _p9_file()
  with open(fn) as f:
    return [l.rstrip('\n') for l in f if l.startswith('ATOM')]

def _residues(lines):
  """Group ATOM lines by residue number, preserving order."""
  res = []
  for l in lines:
    if not res or res[-1][0] != l[22:27]:
      res.append((l[22:27], []))
    res[-1][1].append(l)
  return [r[1] for r in res]

def _chain(first=0, n=6, renumber=None, modify=None):
  """Take n consecutive residues from p9, renumber from 1 (or with the
  given list of numbers), optionally modify(index, line) -> list of lines."""
  residues = _residues(_p9_lines())[first:first+n]
  out = []
  for i, atoms in enumerate(residues):
    num = renumber[i] if renumber else i+1
    for l in atoms:
      l = l[:17] + 'ALA' + l[20:22] + '%4d' % num + ' ' + l[27:]
      if l[12:16].strip() not in ('N', 'CA', 'C', 'O'): continue
      new = modify(i, l) if modify else [l]
      out.extend(new)
  return out

def _hierarchy(lines):
  return iotbx.pdb.input(source_info=None, lines=lines).construct_hierarchy()

def _find_alpha_stretch():
  # a stretch of p9 whose 6 residues are consecutive, trans and all
  # have phi/psi: found by trying
  n_all = len(_residues(_p9_lines()))
  for first in range(n_all-6):
    h = _hierarchy(_chain(first=first))
    if len(pp2_z_pairs.extract_pairs(h, assign_ss=False)['phi1']) == 3:
      return first
  raise RuntimeError('no suitable stretch')

def exercise_residue_class():
  rc = pp2_z_pairs.residue_class
  assert rc('GLY', 'PRO') == 'glycine'
  assert rc('PRO', 'PRO') == 'trans-proline'
  assert rc('ALA', 'PRO') == 'pre-proline'
  assert rc('MSE', 'ALA') == 'general'
  assert rc('ALA', None) == 'general'

def exercise_p9():
  h = iotbx.pdb.input(file_name=_p9_file()).construct_hierarchy()
  n_res = len(list(h.only_model().residue_groups()))
  d = pp2_z_pairs.extract_pairs(h)
  assert sorted(d.keys()) == sorted(KEYS), sorted(d.keys())
  n = len(d['phi1'])
  assert 0 < n <= n_res-3, (n, n_res)
  for k in KEYS: assert len(d[k]) == n, k
  for k in ['phi1', 'psi1', 'phi2', 'psi2']:
    assert d[k].dtype.kind == 'f'
    assert ((d[k] >= -180) & (d[k] <= 180)).all()
  for k in range(n):
    for c in d['pair_class'][k].split('|'):
      assert c in ('general', 'glycine', 'trans-proline', 'pre-proline'), c
  assert set(d['ss1']) == set('SL')  # no helix is found in p9
  assert (d['max_b'] > 0).all() and (d['min_occ'] <= 1).all()
  d0 = pp2_z_pairs.extract_pairs(h, assign_ss=False)
  assert len(d0['phi1']) == n
  assert set(d0['ss1']) == {'L'} and set(d0['ss2']) == {'L'}

def exercise_altloc():
  first = _find_alpha_stretch()
  def altlocs(i, l):
    if i != 2: return [l]
    a = l[:16] + 'A' + l[17:54] + '  0.60' + l[60:]
    b = l[:16] + 'B' + l[17:54] + '  0.40' + l[60:]
    return [a, b]
  d = pp2_z_pairs.extract_pairs(_hierarchy(_chain(first=first)))
  da = pp2_z_pairs.extract_pairs(
    _hierarchy(_chain(first=first, modify=altlocs)))
  assert len(d['phi1']) == 3
  assert len(da['phi1']) == 3, len(da['phi1'])
  # every fragment contains the altloc residue (first conformer, occ 0.6)
  assert (da['min_occ'] <= 0.6 + 1e-6).all(), da['min_occ']

def exercise_break():
  first = _find_alpha_stretch()
  # residue 4 (index 3) lacks N: fragments are residues (1..4), (2..5), (3..6);
  # all contain residue 4
  def noN(i, l):
    if i == 3 and l[12:16].strip() == 'N': return []
    return [l]
  d = pp2_z_pairs.extract_pairs(_hierarchy(_chain(first=first, modify=noN)))
  assert len(d['phi1']) == 0, len(d['phi1'])
  for k in KEYS: assert len(d[k]) == 0
  # chain break 3 -> 5: renumbered and the C-N distance made non-bonded
  # (linkage in the fragment generator is geometric, not by numbering)
  def shift(i, l):
    if i < 3: return [l]
    return [l[:30] + '%8.3f' % (float(l[30:38]) + 10.) + l[38:]]
  d = pp2_z_pairs.extract_pairs(_hierarchy(
    _chain(first=first, renumber=[1, 2, 3, 5, 6, 7], modify=shift)),
    assign_ss=False)
  assert len(d['phi1']) == 0, len(d['phi1'])
  # a longer chain broken in the middle keeps pairs only within each side
  d = pp2_z_pairs.extract_pairs(_hierarchy(
    _chain(first=first, n=8, renumber=[1, 2, 3, 4, 6, 7, 8, 9],
           modify=lambda i, l: [l] if i < 4 else
           [l[:30] + '%8.3f' % (float(l[30:38]) + 10.) + l[38:]])),
    assign_ss=False)
  assert list(d['resid1']) == ['2', '7'], list(d['resid1'])

def _make_cis(lines):
  """Rotate everything after residue 3 about the C(3)-N(4) axis by 180
  degrees, making omega(3,4) approx 0 (cis)."""
  from scitbx import matrix
  atoms = {}
  for l in lines:
    atoms[(int(l[22:26]), l[12:16].strip())] = matrix.col(
      [float(l[30:38]), float(l[38:46]), float(l[46:54])])
  c3 = atoms[(3, 'C')]
  n4 = atoms[(4, 'N')]
  axis = (n4 - c3).normalize()
  r = axis.axis_and_angle_as_r3_rotation_matrix(180, deg=True)
  out = []
  for l in lines:
    if int(l[22:26]) >= 4:
      p = matrix.col([float(l[30:38]), float(l[38:46]), float(l[46:54])])
      p = r * (p - n4) + n4
      l = l[:30] + '%8.3f%8.3f%8.3f' % tuple(p) + l[54:]
    out.append(l)
  return out

def exercise_cis():
  first = _find_alpha_stretch()
  lines = _chain(first=first, n=8)
  d = pp2_z_pairs.extract_pairs(_hierarchy(lines), assign_ss=False)
  assert len(d['phi1']) == 5, len(d['phi1'])
  cis = _make_cis(lines)
  # sanity: the cis omega is really cis
  from mmtbx.conformation_dependent_library import generate_protein_fragments
  h = _hierarchy(cis)
  n_cis = 0
  for f in generate_protein_fragments(h, geometry=None, length=4):
    if f.cis_group(): n_cis += 1
  assert n_cis > 0
  d = pp2_z_pairs.extract_pairs(h, assign_ss=False)
  # fragments (1-4) .. (5-8): those containing the 3-4 peptide are
  # (1-4), (2-5), (3-6) -> excluded; (4-7), (5-8) remain
  assert len(d['phi1']) == 2, len(d['phi1'])
  assert list(d['resid1']) == ['5', '6'], list(d['resid1'])

def exercise_cis_skipped():
  """Positions lost to cis peptides are reported on request."""
  first = _find_alpha_stretch()
  def skipped(lines):
    out = []
    d = pp2_z_pairs.extract_pairs(_hierarchy(lines), assign_ss=False,
                                  cis_skipped=out)
    return d, out
  lines = _chain(first=first, n=8)
  d, out = skipped(lines)
  assert out == [] and len(d['phi1']) == 5
  chain = d['chain_id'][0]
  # peptide 3-4 is cis: pairs starting at 2, 3, 4 are lost
  d, out = skipped(_make_cis(lines))
  assert len(d['phi1']) == 2
  assert [(o['chain_id'], o['resid1'], o['resid2']) for o in out] == [
    (chain, '2', '3'), (chain, '3', '4'), (chain, '4', '5')], out
  assert [o['non_proline'] for o in out] == [True] * 3
  # the same peptide preceding proline 4 is an ordinary cis proline
  pro = _chain(first=first, n=8, modify=lambda i, l: [
    l[:17] + ('PRO' if i == 3 else 'ALA') + l[20:]])
  d, out = skipped(_make_cis(pro))
  assert [o['non_proline'] for o in out] == [False] * 3, out
  # a position scored in another conformation is not lost
  cis, trans = _make_cis(lines), lines
  alt = []
  for a, b in zip(cis, trans):
    if int(a[22:26]) < 4:
      alt.append(a)
    else:
      alt.append(a[:16] + 'A' + a[17:54] + '  0.50' + a[60:])
  for a, b in zip(cis, trans):
    if int(a[22:26]) >= 4:
      alt.append(b[:16] + 'B' + b[17:54] + '  0.50' + b[60:])
  d, out = skipped(alt)
  assert len(d['phi1']) == 5, len(d['phi1'])
  assert out == [], out
  # positions that could not be scored anyway (no N at residue 6, so no
  # angles for the pairs starting at 4 and 5) are not counted as lost to cis
  noN = [l for l in _make_cis(lines)
         if not (int(l[22:26]) == 6 and l[12:16].strip() == 'N')]
  d, out = skipped(noN)
  assert [o['resid1'] for o in out] == ['2', '3'], out

def _as_chain(lines, chain_id=None, dx=0., altloc=None):
  """The lines with another chain id or altloc, moved by dx, ended by TER."""
  out = []
  for l in lines:
    l = l[:30] + '%8.3f' % (float(l[30:38]) + dx) + l[38:]
    if chain_id is not None: l = l[:21] + chain_id + l[22:]
    if altloc is not None: l = l[:16] + altloc + l[17:]
    out.append(l)
  return out + ['TER']

def exercise_repeated_chain_id():
  """Chains that share an id and residue numbers are all extracted."""
  first = _find_alpha_stretch()
  lines = _chain(first=first)
  for chain_id in ('A', ' '):
    d = pp2_z_pairs.extract_pairs(_hierarchy(
      _as_chain(lines, chain_id) + _as_chain(lines, chain_id, dx=50.)))
    assert list(d['chain_copy']) == [0] * 3 + [1] * 3, d['chain_copy']
    assert list(d['resid1']) == ['2', '3', '4'] * 2, d['resid1']
    # also without TER, when the file is read as one chain
    d = pp2_z_pairs.extract_pairs(_hierarchy(
      _as_chain(lines, chain_id)[:-1] + _as_chain(lines, chain_id, dx=50.)))
    assert list(d['chain_copy']) == [0] * 3 + [1] * 3, d['chain_copy']
  # one chain written in two parts, with other residue numbers, stays one
  other = _chain(first=first, renumber=[11, 12, 13, 14, 15, 16])
  d = pp2_z_pairs.extract_pairs(_hierarchy(
    _as_chain(lines, 'A') + _as_chain(other, 'A', dx=50.)))
  assert list(d['chain_copy']) == [0] * 6, d['chain_copy']
  # so do alternate conformations written one after the other
  d = pp2_z_pairs.extract_pairs(_hierarchy(
    _as_chain(lines, 'A', altloc='A') + _as_chain(lines, 'A', altloc='B')))
  assert len(d['phi1']) == 3, len(d['phi1'])
  # positions lost to cis peptides are told apart as well
  cis = []
  pp2_z_pairs.extract_pairs(_hierarchy(_as_chain(lines, 'A') +
    _as_chain(_make_cis(lines), 'A', dx=50.)), assign_ss=False,
    cis_skipped=cis)
  assert [(c['resid1'], c['chain_copy']) for c in cis] == [
    ('2', 1), ('3', 1), ('4', 1)], cis

def exercise_repeats_without_ter():
  """Copies without TER lose no pairs if residue numbers go back within a
  copy, or if the first copy starts later."""
  def n_pairs(*copies):
    lines = []
    for i, c in enumerate(copies):
      lines += _as_chain(c, 'A', dx=100. * i)[:-1]
    d = pp2_z_pairs.extract_pairs(_hierarchy(lines), assign_ss=False)
    return len(d['phi1']), sorted(set(d['chain_copy'].tolist()))
  numbers = [n + 100 if 11 <= n <= 20 else n for n in range(1, 41)]
  one = _chain(n=40, renumber=numbers)
  n = n_pairs(one)[0]
  assert n > 30, n
  for k in (2, 3):
    assert n_pairs(*[one] * k) == (k * n, list(range(k))), k
  full = _chain(n=40)
  short = [l for l in full if int(l[22:26]) > 5]
  assert n_pairs(short, full) == (2 * n - 5, [0, 1])

def exercise_first_model():
  """Only the first model of a file is used."""
  lines = _chain(first=_find_alpha_stretch(), n=8)
  one = pp2_z_pairs.extract_pairs(_hierarchy(lines), assign_ss=False)
  two = pp2_z_pairs.extract_pairs(_hierarchy(
    ['MODEL        1'] + lines + ['ENDMDL', 'MODEL        2'] +
    _make_cis(lines) + ['ENDMDL']), assign_ss=False)
  assert list(two['phi1']) == list(one['phi1']) and len(two['phi1']) == 5

def exercise_secondary_structure():
  """Helix is labelled H, and different chains that share an id keep their own
  labels."""
  from mmtbx.secondary_structure.build import ss_idealization as ssb
  h = ssb.secondary_structure_from_sequence(ssb.alpha_helix_str, 'A' * 30)
  # numbered 41 to 70: residues that p9 has as well
  helix = [l[:22] + '%4d' % (int(l[22:26]) + 40) + l[26:]
           for l in h.as_pdb_string().splitlines() if l.startswith('ATOM')]
  d = pp2_z_pairs.extract_pairs(_hierarchy(_as_chain(helix, 'A')))
  assert list(d['ss1']).count('H') > 20, d['ss1']
  assert 'S' not in d['ss1'], d['ss1']
  def labels(id1, id2):
    d = pp2_z_pairs.extract_pairs(_hierarchy(
      _as_chain(helix, id1) + _as_chain(_p9_lines(), id2, dx=100.)))
    return list(d['ss1']), list(d['ss2'])
  expected = labels('A', 'B')
  assert set(expected[0]) == set('HSL'), expected
  for chain_id in ('A', ' '):
    assert labels(chain_id, chain_id) == expected, chain_id
  # without TER
  d = pp2_z_pairs.extract_pairs(_hierarchy(
    _as_chain(helix, 'A')[:-1] + _as_chain(_p9_lines(), 'A', dx=100.)))
  assert list(d['ss1']) == expected[0], d['ss1']

def exercise_digit_insertion_codes():
  """Residue 1 with insertion code 1 is not residue 11: no pair is lost."""
  h = iotbx.pdb.input(file_name=_p9_file()).construct_hierarchy()
  n = len(pp2_z_pairs.extract_pairs(h, assign_ss=False)['phi1'])
  for codes in ('AB', '12'):
    # 0, 1 with the first code, 1 with the second code, 2, 3, ...
    for i, rg in enumerate(h.only_model().chains()[0].residue_groups()):
      rg.resseq = '%4d' % (i if i < 2 else i - 1)
      rg.icode = codes[i - 1] if i in (1, 2) else ' '
    d = pp2_z_pairs.extract_pairs(h, assign_ss=False)
    assert len(d['phi1']) == n, (codes, len(d['phi1']), n)
    positions = list(zip(d['chain_id'], d['resid1'], d['resid2']))
    assert len(set(positions)) == n, codes
  assert '1:2' in d['resid1'] and '11' in d['resid1'], d['resid1']

def exercise_gly_pro_classes():
  first = _find_alpha_stretch()
  names = {2: 'GLY', 4: 'PRO'}
  def rename(i, l):
    return [l[:17] + names.get(i, 'ALA') + l[20:]]
  d = pp2_z_pairs.extract_pairs(
    _hierarchy(_chain(first=first, modify=rename)), assign_ss=False)
  # pairs are residues (2,3), (3,4), (4,5); residue 4 precedes PRO 5
  assert list(d['resname1']) == ['ALA', 'GLY', 'ALA'], list(d['resname1'])
  assert list(d['pair_class']) == ['general|glycine', 'glycine|pre-proline',
    'pre-proline|trans-proline'], list(d['pair_class'])

def run():
  exercise_residue_class()
  exercise_p9()
  exercise_altloc()
  exercise_break()
  exercise_cis()
  exercise_cis_skipped()
  exercise_repeated_chain_id()
  exercise_repeats_without_ter()
  exercise_first_model()
  exercise_secondary_structure()
  exercise_gly_pro_classes()
  exercise_digit_insertion_codes()
  print("OK")

if __name__ == '__main__':
  run()
