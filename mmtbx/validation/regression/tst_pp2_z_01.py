import json
import os
import tempfile
from io import StringIO
import numpy as np
import iotbx.pdb
import libtbx.load_env
import mmtbx
import mmtbx.model
from libtbx import easy_run, group_args
from mmtbx.validation import pp2_z, pp2_z_density
from mmtbx.validation.regression import tst_pp2_z_pairs as tp

from libtbx.utils import Sorry

AA = (-63., -42.)
BB = (-120., 130.)

def _complete(t, chain='A'):
  """Add the columns that tell chains, residues and SS apart: one chain of
  ALA, all loop."""
  n = len(t['phi1'])
  t.update(chain_id=np.array([chain] * n), chain_copy=np.zeros(n, dtype=int),
           resid1=np.arange(1, n + 1).astype(str),
           resid2=np.arange(2, n + 2).astype(str),
           resname1=np.array(['ALA'] * n), resname2=np.array(['ALA'] * n),
           ss1=np.array(['L'] * n), ss2=np.array(['L'] * n))
  return t

def _coupled(rng, n, shuffle=False):
  """Synthetic pair table: both residues helix or both strand (coupled);
  shuffle=True permutes the second residue (same marginals, no coupling)."""
  state = rng.randint(0, 2, size=n)
  centre = np.array([AA, BB])[state]
  v1 = centre + rng.normal(0, 8.0, size=(n, 2))
  v2 = centre + rng.normal(0, 8.0, size=(n, 2))
  if shuffle:
    v2 = v2[rng.permutation(n)]
  t = {'phi1': v1[:, 0], 'psi1': v1[:, 1], 'phi2': v2[:, 0],
       'psi2': v2[:, 1]}
  for k in t:
    t[k] = (t[k] + 180.) % 360. - 180.
  t['pair_class'] = np.array(['general|general'] * n)
  return _complete(t)

def _payload(train, mix_lambda=0.05, version=7):
  idx = pp2_z_density.cell_index(
    *[train[k] for k in ('phi1', 'psi1', 'phi2', 'psi2')])
  u, c = np.unique(idx, return_counts=True)
  entry = {"n_pairs": int(c.sum()), "index": u.tolist(), "count": c.tolist()}
  payload = {"format": "pp2_z_reference", "version": version,
    "grid_step": 10, "sigma_bins": 0.5, "mix_lambda": mix_lambda,
    "kappa": 50.0, "pooled": dict(entry),
    "classes": {"general|general": dict(entry)},
    "calibration": pp2_z.null_calibration(),
    "typical": pp2_z.null_typical(),
    "provenance": {}}
  pp2_z.fit_reference_constants(payload, train)
  return payload

_REF = {}

def _ref(tmp, mix_lambda=0.05):
  if mix_lambda not in _REF:
    p = os.path.join(tmp, "ref_%g.json.gz" % mix_lambda)
    train = _coupled(np.random.RandomState(7), 6000)
    pp2_z_density.write_reference(p, _payload(train, mix_lambda))
    _REF[mix_lambda] = pp2_z.load_reference(p)
  return _REF[mix_lambda]

def _model(lines):
  inp = iotbx.pdb.input(source_info=None, lines=lines)
  return mmtbx.model.manager(model_input=inp)

def _table(pairs):
  n = len(pairs)
  t = {k: np.array([p[j] for p in pairs], dtype=float)
       for j, k in enumerate(('phi1', 'psi1', 'phi2', 'psi2'))}
  t['pair_class'] = np.array(['general|general'] * n)
  return _complete(t)

def exercise_tiny(tmp):
  ref = _ref(tmp)
  first = tp._find_alpha_stretch()
  lines = tp._chain(first=first)
  r = pp2_z.pp2_z([_model(lines)], reference=ref).get_result()
  assert r.joint.value is None and r.joint.n == 3
  assert r.coupling.value is None and r.coupling.n == 3
  ca = [l for l in lines if l[12:16].strip() == 'CA']
  r = pp2_z.pp2_z([_model(ca)], reference=ref).get_result()
  assert r.joint.n == 0 and r.joint.value is None

def exercise_helix_vs_mixed(tmp):
  ref = _ref(tmp)
  helix = _table([(AA[0], AA[1], AA[0], AA[1])] * 30)
  mixed = _table([AA + (-120., 130.), (-120., 130.) + AA] * 15)
  zh = pp2_z.score_pair_table(helix, ref).joint
  zm = pp2_z.score_pair_table(mixed, ref).joint
  assert zh.n == 30 and zh.value > zm.value, (zh.value, zm.value)
  assert zh.std is not None

def exercise_as_string(tmp):
  """The verdict box is last, with one headline value; the rest is above."""
  ref = _ref(tmp)
  r = pp2_z.score_pair_table(_table([(AA[0], AA[1], AA[0], AA[1])] * 30), ref)
  s = r.as_string()
  lines = s.splitlines()
  box = [i for i, l in enumerate(lines) if l == "*" * 79]
  assert len(box) == 2 and box[1] == len(lines) - 1, s
  above, inside = lines[:box[0]], lines[box[0] + 1:box[1]]
  value = "%.2f (%.2f)" % (r.coupling.value, r.coupling.std)
  assert inside[0].startswith("(phi,psi)2-Z = %s" % value), inside[0]
  assert "30 residue pairs" in inside[0], inside[0]
  assert any(l.startswith("VERDICT: ") for l in inside), s
  assert "Joint score" not in "".join(inside), s
  assert any("Joint score" in l for l in above), s
  assert any("Coupling, fixed scale" in l for l in above), s
  r = pp2_z.score_pair_table(_table([(AA[0], AA[1], AA[0], AA[1])] * 3), ref)
  s = r.as_string()
  assert "(phi,psi)2-Z = None" in s and "VERDICT: NONE" in s, s
  assert "Fewer than 10 residue pairs can be scored." in s, s

def exercise_verdict():
  """The verdict follows the thresholds, with Rama-Z beside a low score."""
  def word(z): return pp2_z.verdict(z, 0.01)[0]
  assert [word(z) for z in (-9., -3., -2.9, -2., -1.9, 0., 1.9, 2., 9.)] == [
    "POOR", "POOR", "SUSPICIOUS", "SUSPICIOUS", "GOOD", "GOOD", "GOOD",
    "UNUSUAL", "UNUSUAL"]
  assert word(None) == "NONE"
  def text(*args): return " ".join(pp2_z.verdict(*args)[1])
  assert "Rama-Z" not in text(-6., 0.1)
  assert "Rama-Z (-1.55) does not show this." in text(-6., 0.1, -1.55)
  assert "Rama-Z (-4.26) is low as well." in text(-6., 0.1, -4.26)
  assert "Rama-Z (2.39) is high" in text(-6., 0.1, 2.39)
  assert "over-restrained" in text(-6., 0.1, 2.39)
  assert "over-restrained" not in text(-6., 0.1, -1.55)
  assert "Rama-Z (-4.26) is not good" in text(0., 0.1, -4.26)
  assert "Rama-Z" not in text(0., 0.1, -1.)
  # close to a threshold compared with the uncertainty
  assert "close to the limit for POOR" in text(-2.9, 0.4)
  assert "close to the limit for SUSPICIOUS" in text(-3.1, 0.4)
  assert "close to the limit for SUSPICIOUS" in text(-1.8, 0.4)
  assert "close to the limit for GOOD" in text(-2.1, 0.4)
  assert "close to the limit for GOOD" in text(2.1, 0.4)
  assert "close to the limit" not in text(-6., 0.9)
  assert "close to the limit" not in text(0., 0.9)

def exercise_scale_bar():
  bar, labels, words = pp2_z.scale_bar(-6.)
  assert labels[bar.index("X") - 1:bar.index("X") + 1] == "-6", (bar, labels)
  assert pp2_z.scale_bar(0.)[0].index("X") == labels.index(" 0") + 1
  # beyond the ends
  assert "<" in pp2_z.scale_bar(-20.)[0] and ">" in pp2_z.scale_bar(9.)[0]

def exercise_width(tmp):
  """No line is longer than 79 characters, also with long names."""
  payload, chains = _typical_ref(tmp)
  ref = pp2_z.reference(payload)
  t = _chain_copy_table(np.random.RandomState(5), 80, ['AAAA', 'B'],
                        {'B': 2.0})
  t['chain_id'][:] = 'AAAA'
  t['chain_copy'] = np.repeat([0, 12], 80)
  for k in ('resid1', 'resid2'):
    t[k] = np.array(['-%dA' % (int(x) + 100) for x in t[k]])
  cis = [{'chain_id': 'AAAA', 'chain_copy': 0, 'resid1': str(i),
          'resid2': str(i + 1), 'non_proline': True} for i in range(12345)]
  r = pp2_z.score_pair_table(t, ref, cis_skipped=cis)
  r.coupling.value, r.coupling.n = -12.34, 123456
  s = r.details_as_string(n_worst=10) + "\n" + r.as_string(
    rama_z=group_args(value=-12.34, std=0.12, n=123456))
  assert "AAAA#12" in s and "repeat the residues" in s, s
  for l in s.splitlines(): assert len(l) < 80, (len(l), l)
  for z in (-9., -2.9, -2.1, 0., 2.1):
    for rama in (None, -4., 0., 4.):
      for l in pp2_z.verdict(z, 0.5, rama)[1]: assert len(l) < 80, l

def exercise_bounds(tmp):
  ref = _ref(tmp)
  dens, norm = ref.class_density('general|general')
  for k in ('joint_lo', 'joint_hi', 'pairing_lo', 'pairing_hi'):
    assert np.isfinite(norm[k]), k
  # (0,0,0,0) is empty and so are its marginals: joint gets the class floor,
  # coupling stays near 0 (no evidence about coupling)
  t0 = _table([(0., 0., 0., 0.)])
  s = pp2_z.pair_scores(t0, ref)
  assert norm['n_pairs'] * dens.independent_mass(0., 0., 0., 0.) < 0.5
  bnd = pp2_z.raw_pair_values(t0, ref)['pairing'][0]
  assert abs(bnd - np.clip(0., norm['pairing_lo'], norm['pairing_hi'])) < 0.01
  jlo = (norm['joint_lo'] - norm['mean_joint']) / norm['sd_joint']
  assert abs(s['joint'][0] - jlo) < 1e-12
  raw = pp2_z.raw_pair_values(_coupled(np.random.RandomState(3), 2000), ref)
  for k in pp2_z.KINDS:
    assert raw[k].min() >= norm[k + '_lo'] and raw[k].max() <= norm[k + '_hi']
  # mix_lambda=0: no -inf/NaN anywhere
  ref0 = _ref(tmp, mix_lambda=0.0)
  t = _coupled(np.random.RandomState(4), 200)
  t['phi1'][:5] = 0.; t['psi1'][:5] = 0.; t['phi2'][:5] = 90.
  for k, v in pp2_z.pair_scores(t, ref0).items():
    assert np.all(np.isfinite(v)), k
  # helix then strand: both marginals well populated, cell empty (no mixing)
  # -> anti-coupled, so coupling gets the floor too
  d0, n0 = ref0.class_density('general|general')
  hs = (AA[0], AA[1], BB[0], BB[1])
  assert n0['n_pairs'] * d0.mass(*hs) < 0.5
  assert n0['n_pairs'] * d0.independent_mass(*hs) >= 0.5
  raw = pp2_z.raw_pair_values(_table([hs]), ref0)
  assert raw['pairing'][0] == n0['pairing_lo'], (raw['pairing'][0], n0)
  assert raw['joint'][0] == n0['joint_lo']

def exercise_soft_support(tmp):
  """Half a pair is added to the observed and to the expected count, so the
  values fade out where data run out instead of jumping at a threshold."""
  ref = _ref(tmp, mix_lambda=0.)
  dens, norm = ref.class_density('general|general')
  n = norm['n_pairs']
  # from the helix cell to the empty helix -> strand cell
  f = np.linspace(0., 1., 2001)[:, None]
  hh, hs = np.array(AA + AA), np.array(AA + BB)
  path = _table((hh + f * (hs - hh)).tolist())
  args = [path[k] for k in pp2_z.ANGLES]
  observed, expected = n * dens.mass(*args), n * dens.independent_mass(*args)
  assert observed.max() > 0.5 > observed.min()  # crosses the support limit
  raw = pp2_z.raw_pair_values(path, ref)
  for k, v in (('joint', np.log2((observed + 0.5) / n)),
               ('pairing', np.log2((observed + 0.5) / (expected + 0.5)))):
    v = np.clip(v, norm[k + '_lo'], norm[k + '_hi'])
    assert np.allclose(raw[k], v, rtol=0, atol=1e-9), k
    assert np.abs(np.diff(raw[k])).max() < 0.1, k

def exercise_monotone(tmp):
  ref = _ref(tmp)
  t = _coupled(np.random.RandomState(11), 224)
  prev = None
  for k in (0, 1, 3, 5, 10, 30, 100):
    q = {kk: v.copy() for kk, v in t.items()}
    idx = np.arange(k) * 2
    for kk, val in (('phi1', 0.), ('psi1', 0.), ('phi2', 5.), ('psi2', 5.)):
      q[kk][idx] = val
    z = pp2_z.score_pair_table(q, ref).coupling.value
    assert prev is None or z <= prev + 1e-12, (k, z, prev)
    prev = z

def exercise_coupling_direction(tmp):
  ref = _ref(tmp)
  coupled = _coupled(np.random.RandomState(21), 300)
  shuffled = _coupled(np.random.RandomState(21), 300, shuffle=True)
  zc = pp2_z.score_pair_table(coupled, ref).coupling.value
  zs = pp2_z.score_pair_table(shuffled, ref).coupling.value
  assert zs < zc, (zs, zc)

def exercise_reference_errors(tmp):
  def expect(path, text):
    try:
      pp2_z.load_reference(path)
    except Sorry as e:
      assert text in str(e), str(e)
    else:
      raise AssertionError(text)
  oldcal = os.path.join(tmp, "oldcal.json.gz")
  pp2_z_density.write_reference(oldcal, dict(_ref(tmp).payload,
    calibration={"joint": [0.0, 1.0], "pairing": [0.0, 1.0]}))
  expect(oldcal, "malformed")
  lfs = os.path.join(tmp, "lfs.json.gz")
  with open(lfs, "w") as f:
    f.write("version https://git-lfs.github.com/spec/v1\noid sha256:0\n")
  expect(lfs, "git lfs pull")
  bad = dict(_ref(tmp).payload)
  g = "general|general"
  bad["classes"] = {g: {k: v for k, v in bad["classes"][g].items()
                        if k != "pairing_lo"}}
  nolo = os.path.join(tmp, "nolo.json.gz")
  pp2_z_density.write_reference(nolo, bad)
  expect(nolo, "malformed")
  # contents that would end in a traceback or a NaN score
  def changed(entry=None, **kw):
    p = json.loads(json.dumps(_ref(tmp).payload))
    (p if entry is None else p["classes"][entry]).update(kw)
    return p
  def calibration(**kw):
    p = changed()
    p["calibration"]["pairing"].update(kw)
    return p
  def typical(**kw):
    return changed(typical=dict(pp2_z.null_typical(), **kw))
  index = _ref(tmp).payload["classes"][g]["index"]
  wrong = os.path.join(tmp, "wrong.json.gz")
  for name, p in (("sigma_bins", changed(sigma_bins=None)),
                  ("sigma_bins", changed(sigma_bins=0)),
                  ("mix_lambda", changed(mix_lambda=float('nan'))),
                  ("grid_step", changed(grid_step=5)),
                  ("sd_pairing", changed(g, sd_pairing=0)),
                  ("pairing_lo", changed(g, pairing_lo=float('nan'))),
                  ("index", changed(g, index=index[:-1])),
                  ("index", changed(g, index=[36 ** 4] + index[1:])),
                  ("kappa", changed(kappa=-1.)),
                  ("mix_lambda", changed(mix_lambda=5)),
                  ("count", changed(g, count=[None] * len(index))),
                  ("count", changed(g, count=[0] * len(index))),
                  ("count", changed(g, n_pairs=1)),
                  ("pairing_lo", changed(g, pairing_lo=99., pairing_hi=9.)),
                  ("beta", calibration(beta=[float('nan')] * 4)),
                  ("s_between", calibration(s_between=0., s_within=0.)),
                  ("sigma_bins", changed(sigma_bins="0.5")),
                  ("sigma_bins", changed(sigma_bins=True)),
                  ("index", changed(g, index=[[i] for i in index])),
                  ("typical", typical(prob=[1., 0.])),
                  ("typical", typical(pair_z=[0., float('nan')]))):
    pp2_z_density.write_reference(wrong, p)
    expect(wrong, "malformed (missing or bad field '%s')" % name)
  # a file that cannot be read (root can read anything)
  os.chmod(wrong, 0)
  if not os.access(wrong, os.R_OK):
    expect(wrong, "not a valid")
  os.chmod(wrong, 0o600)

def exercise_models_arg(tmp):
  ref = _ref(tmp)
  try:
    pp2_z.pp2_z([], reference=ref)
  except Sorry:
    pass
  else:
    raise AssertionError("empty models accepted")
  # the scorer assigns secondary structure (per-SS normalisation)
  seen = []
  orig = pp2_z.extract_pairs
  def spy(h, **kw):
    seen.append(kw)
    return orig(h, **kw)
  pp2_z.extract_pairs = spy
  try:
    lines = tp._chain(first=tp._find_alpha_stretch())
    pp2_z.pp2_z([_model(lines)], reference=ref)
  finally:
    pp2_z.extract_pairs = orig
  assert [k['assign_ss'] for k in seen] == [True], seen

def exercise_json(tmp):
  ref = _ref(tmp)
  r = pp2_z.score_pair_table(_table([(AA[0], AA[1], AA[0], AA[1])] * 30), ref)
  d = json.loads(r.as_json())
  for k in ('joint', 'coupling'):
    assert sorted(d[k].keys()) == ['fixed_std', 'fixed_value', 'n_pairs',
                                   'std', 'value']
    assert d[k]['n_pairs'] == 30
  assert (d['n_chains'], d['n_unique_chains']) == (1, 1)
  assert d['verdict'] == pp2_z.verdict(d['coupling']['value'], 1.)[0]

def exercise_missing_class(tmp):
  """A reference without a class of the model is refused, not guessed at."""
  t = _table([(AA[0], AA[1], AA[0], AA[1])] * 12)
  t['pair_class'] = np.array(['glycine|general'] * 12)
  try:
    pp2_z.score_pair_table(t, _ref(tmp))
  except Sorry as e:
    assert "no pair class glycine|general" in str(e), str(e)
  else:
    raise AssertionError("missing class accepted")

def _ss_table(rng, n, chain='A'):
  """Coupled table with ss columns: helix-centred pairs 'H', strand 'S'."""
  t = _coupled(rng, n)
  h = t['phi1'] < -90  # crude: strand centre phi -120, helix -63
  t['ss1'] = np.where(h, 'S', 'H'); t['ss2'] = t['ss1'].copy()
  t['chain_id'] = np.array([chain] * n)
  return t

def exercise_ss_constants(tmp):
  train = _ss_table(np.random.RandomState(5), 6000)
  payload = _payload(train)
  entry = payload["classes"]["general|general"]
  assert sorted(entry["ss"].keys()) == ['H', 'S'], entry.get("ss")
  for s in ('H', 'S'):
    assert entry["ss"][s]["n_pairs"] >= pp2_z.SS_MIN_PAIRS
  ref = pp2_z.reference(payload)
  t = _ss_table(np.random.RandomState(6), 400)
  raw = pp2_z.raw_pair_values(t, ref)['pairing']
  got = pp2_z.pair_scores(t, ref)['pairing']
  ss = pp2_z.pair_ss(t)
  for s in ('H', 'S'):
    c = entry["ss"][s]; m = ss == s
    exp = (raw[m] - c['mean_pairing']) / c['sd_pairing']
    assert np.allclose(got[m], exp)
  # mixed-SS pair -> 'L'; (class, L) absent here -> class constants
  t3 = dict(t); t3['ss2'] = np.where(t['ss1'] == 'H', 'S', 'H')
  assert set(pp2_z.pair_ss(t3).tolist()) == {'L'}
  got3 = pp2_z.pair_scores(t3, ref)['pairing']
  assert np.allclose(got3, (raw - entry['mean_pairing']) / entry['sd_pairing'])

def _cal_table(rng, sizes):
  """Calibration-like table: one chain per entry of sizes."""
  parts = []
  for i, n in enumerate(sizes):
    t = _ss_table(rng, n, chain='c%d' % i)
    parts.append(t)
  return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}

def exercise_calibration(tmp):
  rng = np.random.RandomState(9)
  train = _ss_table(np.random.RandomState(5), 6000)
  payload = _payload(train)
  sizes = list(rng.randint(10, 400, size=120))
  cal = _cal_table(rng, sizes)
  pp2_z.fit_calibration(payload, cal)
  for k in pp2_z.KINDS:
    c = payload["calibration"][k]
    assert sorted(c.keys()) == ['beta', 'fixed_sd', 's_between', 's_within']
    assert len(c["beta"]) == 4 and c["s_between"] >= 0 and c["fixed_sd"] > 0
  ref = pp2_z.reference(payload)
  z, zf = [], []
  for i in range(len(sizes)):
    m = cal['chain_id'] == 'c%d' % i
    r = pp2_z.score_pair_table({kk: v[m] for kk, v in cal.items()}, ref)
    z.append(r.coupling.value); zf.append(r.coupling.fixed_value)
    # both scales share the numerator
    c = ref.calibration['pairing']
    scale = np.sqrt(c['s_between'] ** 2 + c['s_within'] ** 2 / r.coupling.n)
    p, sd = r.coupling, c['fixed_sd']
    assert abs(p.value * scale - p.fixed_value * sd) < 1e-9
    assert abs(p.std * scale - p.fixed_std * sd) < 1e-9
  assert abs(np.std(z) - 1) < 1e-6, np.std(z)
  assert abs(np.mean(z)) < 0.05
  assert abs(np.mean(zf)) < 1e-9 and abs(np.std(zf) - 1) < 1e-9
  # null calibration: Z is the plain mean of normalised pair values
  ref0 = _ref(tmp)
  t = _coupled(np.random.RandomState(12), 50)
  r = pp2_z.score_pair_table(t, ref0)
  mean = pp2_z.pair_scores(t, ref0)['pairing'].mean()
  assert abs(r.coupling.value - mean) < 1e-12
  assert abs(r.coupling.value - r.coupling.fixed_value) < 1e-12

def exercise_chain_sizes(tmp):
  """Expected mean uses each chain's size, not the model total."""
  cal = {"beta": np.array([0.3, -0.1, 0.0, 0.0]), "s_between": 0.1,
         "s_within": 1.0, "fixed_sd": 0.15}
  def mean(n, chains='A', pdbid=None):  # chains of equal size
    t = _table([(0., 0., 0., 0.)] * n)
    t['chain_id'] = np.repeat(np.array(list(chains)), n // len(chains))
    if pdbid: t['pdbid'] = np.repeat(np.array(pdbid), n // len(pdbid))
    return pp2_z.expected_mean(t, np.zeros(n), cal)
  mu1 = mean(100)
  assert abs(mu1 - (0.3 - 0.1 * np.log(100))) < 1e-12
  assert abs(mean(400, 'ABCD') - mu1) < 1e-12
  assert abs(mean(400) - (0.3 - 0.1 * np.log(400))) < 1e-12
  # weighted by the number of pairs
  t = _table([(0., 0., 0., 0.)] * 400)
  t['chain_id'] = np.array(['A'] * 100 + ['B'] * 300)
  mu = 0.3 - 0.1 * (0.25 * np.log(100) + 0.75 * np.log(300))
  assert abs(pp2_z.expected_mean(t, np.zeros(400), cal) - mu) < 1e-12
  # size clamp: chains below 50 pairs use the 50-pair size term
  assert pp2_z.SIZE_CLAMP == (50, 1000)
  for n in (3, 20):
    assert abs(mean(n) - (0.3 - 0.1 * np.log(50))) < 1e-12
  assert abs(mean(5000) - (0.3 - 0.1 * np.log(1000))) < 1e-12
  # pdbid also separates chains (reference tables)
  assert abs(mean(200, pdbid=['1abc', '2xyz']) - mu1) < 1e-12

def _chain_copy_table(rng, n, chains, noise=None):
  """n random coupled pairs repeated as the given chains; noise[c] is added
  to every angle of chain c (degrees)."""
  base = _coupled(rng, n)
  parts = []
  for c in chains:
    t = {k: np.array(v) for k, v in base.items()}
    for a in pp2_z.ANGLES:
      t[a] = t[a] + rng.normal(0., (noise or {}).get(c, 0.), n)
    parts.append(_complete(t, c))
  return {k: np.concatenate([t[k] for t in parts]) for k in parts[0]}

def exercise_identical_copies(tmp):
  """Identical chain copies (symmetry expansion) are counted once."""
  ref = _ref(tmp)
  one = _chain_copy_table(np.random.RandomState(5), 80, ['A'])
  r1 = pp2_z.score_pair_table(one, ref)
  assert (r1.n_chains, r1.n_unique_chains) == (1, 1)
  # exact and coordinate-rounding copies score exactly as / like one chain
  many = _chain_copy_table(np.random.RandomState(5), 80, list('ABCDEF'))
  rm = pp2_z.score_pair_table(many, ref)
  for k in pp2_z.VALUES:
    a, b = getattr(r1, k), getattr(rm, k)
    assert a.n == b.n == 80
    for f in ('value', 'std', 'fixed_value', 'fixed_std'):
      assert abs(getattr(a, f) - getattr(b, f)) < 1e-12, (k, f)
  assert (rm.n_chains, rm.n_unique_chains) == (6, 1)
  near = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'], {'B': 0.1})
  assert pp2_z.score_pair_table(near, ref).n_unique_chains == 1
  assert "6 chains, 1 unique" in rm.as_string()
  assert "unique" not in r1.as_string()
  # chains that differ (NCS-restrained, not expanded) all count
  ncs = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'], {'B': 2.0})
  rn = pp2_z.score_pair_table(ncs, ref)
  assert rn.coupling.n == 160 and rn.n_unique_chains == 2
  # angle differences are periodic
  wrap = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'])
  wrap['phi1'][80:] += 360.0
  assert pp2_z.score_pair_table(wrap, ref).n_unique_chains == 1
  # same angles but different residues or positions are not copies
  for k in ('resname1', 'resid1'):
    diff = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'])
    diff[k] = diff[k].astype('U8')
    diff[k][80] = 'GLY' if k == 'resname1' else '999'
    assert pp2_z.score_pair_table(diff, ref).n_unique_chains == 2, k
  # the same chain in two entries is not a copy
  two = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'])
  two['pdbid'] = np.repeat(np.array(['1abc', '2xyz']), 80)
  assert pp2_z.score_pair_table(two, ref).n_unique_chains == 2
  # the caller's table is not modified
  assert len(many['phi1']) == 480

def exercise_repeated_chain_id(tmp):
  """Chains that share an id, or come from several models, are separate."""
  ref = _ref(tmp)
  t = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'], {'B': 2.0})
  exp = pp2_z.score_pair_table(t, ref)
  t['chain_id'][:] = 'A'
  t['chain_copy'] = np.repeat([0, 1], 80)
  r = pp2_z.score_pair_table(t, ref)
  assert (r.coupling.n, r.n_chains, r.n_unique_chains) == (160, 2, 2)
  assert abs(r.coupling.value - exp.coupling.value) < 1e-12
  names = [(c, i) for c, i, v in r.residue_scores()]
  assert set(c for c, i in names) == {'A', 'A#1'}
  assert len(names) == len(set(names)) == 162
  # chains of different entries are not mixed
  two = dict(t, chain_copy=np.zeros(160, dtype=int),
             pdbid=np.repeat(np.array(['1abc', '2xyz']), 80))
  assert len(pp2_z.score_pair_table(two, ref).residue_scores()) == 162
  # the pairs listed tell them apart
  assert set(x['chain_copy'] for x in r.worst_pairs(160)) == {0, 1}
  s = r.details_as_string(n_worst=160, histogram=False)
  assert "  A      ALA" in s and "  A#1    ALA" in s, s
  # skipped pairs of a dropped copy are dropped by copy, not by id
  same = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'A'])
  same['chain_copy'] = np.repeat([0, 1], 80)
  cis = [{'chain_id': 'A', 'chain_copy': k, 'resid1': '1', 'resid2': '2',
          'non_proline': True} for k in (0, 1)]
  r = pp2_z.score_pair_table(same, ref, cis_skipped=cis)
  assert (r.n_unique_chains, r.n_skipped_cis) == (1, 1)
  # the same model given twice is one chain and its copy
  m = _model(tp._chain(n=60))
  one = pp2_z.pp2_z([m], reference=ref).get_result()
  two = pp2_z.pp2_z([m, m], reference=ref).get_result()
  assert (two.n_chains, two.n_unique_chains) == (2, 1)
  assert two.coupling.n == one.coupling.n, two.coupling.n
  assert abs(two.coupling.value - one.coupling.value) < 1e-12

def exercise_no_pairs(tmp):
  """A model without protein has no chains and no values."""
  water = ("HETATM    1  O   HOH A   1      10.000  10.000  10.000  1.00 20.00"
           "           O")
  r = pp2_z.pp2_z([_model([water])], reference=_ref(tmp)).get_result()
  d = json.loads(r.as_json())
  assert (d['n_chains'], d['n_unique_chains']) == (0, 0), d
  assert d['coupling']['value'] is None and d['coupling']['n_pairs'] == 0

def exercise_uncertainty(tmp):
  """The uncertainty is the jackknife standard error of the mean."""
  ref = _ref(tmp)
  t = _chain_copy_table(np.random.RandomState(7), 60, ['A'])
  r = pp2_z.score_pair_table(t, ref).coupling
  z = pp2_z.pair_scores(t, ref)['pairing']
  assert abs(r.std * r.scale - np.std(z, ddof=1) / np.sqrt(60)) < 1e-12

def exercise_shrinkage(tmp):
  """A class with kappa pairs is halfway between its own and all pairs."""
  rng = np.random.RandomState(7)
  helix = _table([AA + AA] * 100)
  payload = _payload(_coupled(rng, 6000))
  small = _payload(helix)
  payload["classes"]["general|general"] = small["classes"]["general|general"]
  p = {}
  for kappa in (0., 100., 1e12):
    # identical pairs have no spread, so there are no constants to check
    ref = pp2_z.reference(dict(payload, kappa=kappa), check_constants=False)
    p[kappa] = float(ref.class_density("general|general")[0].mass(
      *[np.array([v]) for v in AA + AA])[0])
  assert p[0.] > 1.5 * p[1e12], p
  assert abs(p[100.] - 0.5 * (p[0.] + p[1e12])) < 1e-6, p

def exercise_similar_chains(tmp):
  """The output warns when chains repeat the same residues."""
  ref = _ref(tmp)
  t = _chain_copy_table(np.random.RandomState(5), 80, list('ABC'),
                        {'B': 2.0, 'C': 2.0})
  r = pp2_z.score_pair_table(t, ref)
  assert r.n_similar_chains == 2, r.n_similar_chains
  assert "2 of 3 chains repeat the residues of another" in r.as_string()
  assert json.loads(r.as_json())['n_similar_chains'] == 2
  # still seen if the chains lack different residues
  part = {k: np.delete(v, range(80, 90)) for k, v in t.items()}
  assert pp2_z.score_pair_table(part, ref).n_similar_chains == 2
  # not for exact copies (counted once), one chain or other residues
  same = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'])
  assert pp2_z.score_pair_table(same, ref).n_similar_chains == 0
  assert "repeat the residues" not in \
    pp2_z.score_pair_table(same, ref).as_string()
  other = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'],
                            {'B': 2.0})
  other['resname1'][80:] = 'GLY'
  assert pp2_z.score_pair_table(other, ref).n_similar_chains == 0

def _renumber(t, chain, offset):
  """Copy of a pair table with the residue numbers of one chain shifted."""
  t = dict(t)
  for k in ('resid1', 'resid2'):
    t[k] = np.array([str(int(r) + offset) if c == chain else r
                     for c, r in zip(t['chain_id'], t[k])])
  return t

def exercise_offset_copies(tmp):
  """Copies are recognised if their residue numbers differ by a constant."""
  ref = _ref(tmp)
  one = pp2_z.score_pair_table(
    _chain_copy_table(np.random.RandomState(5), 80, ['A']), ref)
  t = _chain_copy_table(np.random.RandomState(5), 80, ['A', 'B'])
  # 9950: from residue 10000 on numbers are hybrid-36 in a PDB file
  for offset in (300, -40, 9950):
    r = pp2_z.score_pair_table(_renumber(t, 'B', offset), ref)
    assert (r.n_chains, r.n_unique_chains) == (2, 1), offset
    assert r.coupling.value == one.coupling.value
  hy = _renumber(t, 'B', 9950)
  for k in ('resid1', 'resid2'):
    hy[k] = np.array([iotbx.pdb.resseq_encode(int(r)).strip()
                      for r in hy[k]])
  assert 'A00A' in hy['resid1']
  assert pp2_z.score_pair_table(hy, ref).n_unique_chains == 1
  # not exact: reported, also if the chains lack different residues
  near = _renumber(_chain_copy_table(np.random.RandomState(5), 80,
                                     ['A', 'B'], {'B': 2.0}), 'B', 300)
  r = pp2_z.score_pair_table(near, ref)
  assert (r.n_unique_chains, r.n_similar_chains) == (2, 1)
  part = {k: np.delete(v, range(80, 90)) for k, v in near.items()}
  assert pp2_z.score_pair_table(part, ref).n_similar_chains == 1
  # a short peptide matches part of a long chain by chance
  short = {k: v[:83] for k, v in near.items()}
  assert pp2_z.score_pair_table(short, ref).n_similar_chains == 0
  # blank residue numbers, with and without insertion code
  blank = dict(near)
  blank['resid1'] = np.array(['', 'A'] + near['resid1'].tolist()[2:])
  assert pp2_z.score_pair_table(blank, ref).coupling.n == 160
  # a different gap in the numbering is a different chain, not a copy
  gap = _renumber(t, 'B', 300)
  for k in ('resid1', 'resid2'):
    gap[k] = np.array([str(int(r) + 5) if i >= 120 else r
                       for i, r in enumerate(gap[k])])
  assert pp2_z.score_pair_table(gap, ref).n_unique_chains == 2

def exercise_high_coupling_note(tmp):
  """The output says that a high value need not mean a poor model."""
  r = pp2_z.score_pair_table(
    _chain_copy_table(np.random.RandomState(5), 80, ['A']), _ref(tmp))
  for value, expected in ((3.1, True), (2.0, True), (1.9, False), (-3.1, False),
                          (None, False)):
    r.coupling.value = value
    assert ("short sequence repeats" in r.as_string()) == expected, value

def exercise_cis_skipped(tmp):
  """Pairs lost to cis peptides are reported and never change the score."""
  ref = _ref(tmp)
  t = _chain_copy_table(np.random.RandomState(5), 80, list('AB'))
  def sk(chain, n_non, n_pro):
    return [{'chain_id': chain, 'chain_copy': 0, 'resid1': str(i),
             'resid2': str(i + 1), 'non_proline': i < n_non}
            for i in range(n_non + n_pro)]
  base = pp2_z.score_pair_table(t, ref)
  # not given (a bare pair table): unknown, nothing printed
  assert base.n_skipped_cis is None
  assert base.n_skipped_cis_non_proline is None
  assert "Skipped" not in base.as_string()
  # a dropped copy's skipped pairs are dropped with it
  r = pp2_z.score_pair_table(t, ref,
                             cis_skipped=sk('A', 14, 6) + sk('B', 14, 6))
  assert (r.n_chains, r.n_unique_chains) == (2, 1)
  assert (r.n_skipped_cis, r.n_skipped_cis_non_proline) == (20, 14)
  assert r.coupling.n == 80 and r.coupling.value == base.coupling.value
  # 20 of 80 + 20
  s = r.as_string()
  assert "Skipped, cis peptides  : 20 of 100 pairs (20%)" in s, s
  assert "Skipped, cis non-Pro   : 14 pairs" in s, s
  d = json.loads(r.as_json())
  assert d['n_skipped_cis'] == 20 and d['n_skipped_cis_non_proline'] == 14
  # only ordinary cis prolines
  r = pp2_z.score_pair_table(t, ref, cis_skipped=sk('A', 0, 3))
  assert "Skipped, cis peptides  : 3 of 83 pairs (4%)" in r.as_string()
  assert "non-Pro" not in r.as_string()
  # none skipped: said in JSON, not printed
  r = pp2_z.score_pair_table(t, ref, cis_skipped=[])
  assert r.n_skipped_cis == 0 and r.n_skipped_cis_non_proline == 0
  assert "Skipped" not in r.as_string()
  assert json.loads(r.as_json())['n_skipped_cis'] == 0
  # a chain with no scored pair at all still counts
  r = pp2_z.score_pair_table(t, ref, cis_skipped=sk('C', 2, 0))
  assert r.n_skipped_cis == 2
  # too few pairs to score: still reported
  few = {k: v[:5] for k, v in t.items()}
  r = pp2_z.score_pair_table(few, ref, cis_skipped=sk('A', 15, 0))
  assert r.coupling.value is None
  assert "15 of 20 pairs (75%)" in r.as_string()

def exercise_worst_pairs(tmp):
  """Largest contributors: ranked, adding up to the whole-model Z."""
  ref = _ref(tmp)
  t = _chain_copy_table(np.random.RandomState(7), 60, ['A'])
  # one anti-coupled pair (helix then strand)
  for a, v in zip(pp2_z.ANGLES, AA + BB):
    t[a][29] = v
  r = pp2_z.score_pair_table(t, ref)
  w = r.worst_pairs(60)
  assert len(w) == 60
  assert abs(sum(x['contribution'] for x in w) - r.coupling.value) < 1e-9
  assert [x['z'] for x in w] == sorted(x['z'] for x in w)
  top = w[0]
  assert (top['chain_id'], top['resname1'], top['resid1'], top['resname2'],
          top['resid2']) == ('A', 'ALA', '30', 'ALA', '31'), top
  assert (top['phi1'], top['psi1'], top['phi2'], top['psi2']) == AA + BB
  assert len(r.worst_pairs(5)) == 5 and r.worst_pairs(0) == []
  assert r.worst_pairs(5) == w[:5]
  # copies are listed once
  many = _chain_copy_table(np.random.RandomState(7), 60, ['A', 'B', 'C'])
  assert set(x['chain_id'] for x in
             pp2_z.score_pair_table(many, ref).worst_pairs(60)) == {'A'}
  # too few pairs to score: nothing to list
  few = {k: v[:3] for k, v in t.items()}
  assert pp2_z.score_pair_table(few, ref).worst_pairs(5) == []

def exercise_at_floor(tmp):
  """Pairs at the class floor are marked: their order is not meaningful."""
  ref = _ref(tmp, mix_lambda=0.)
  t = _chain_copy_table(np.random.RandomState(7), 60, ['A'])
  for j in (10, 40):
    for a, v in zip(pp2_z.ANGLES, AA + BB):
      t[a][j] = v
  w = pp2_z.score_pair_table(t, ref).worst_pairs(60)
  assert [x['resid1'] for x in w if x['at_floor']] == ['11', '41']

def exercise_residue_scores(tmp):
  """A residue's score is the mean z of the pairs it belongs to."""
  ref = _ref(tmp)
  t = _chain_copy_table(np.random.RandomState(7), 60, ['A'])
  z = pp2_z.pair_scores(t, ref)['pairing']
  r = pp2_z.score_pair_table(t, ref)
  q = dict(((c, i), v) for c, i, v in r.residue_scores())
  assert len(q) == 61
  assert abs(q[('A', '1')] - z[0]) < 1e-12
  assert abs(q[('A', '30')] - 0.5 * (z[28] + z[29])) < 1e-12
  assert abs(q[('A', '61')] - z[59]) < 1e-12
  h = r.residue_histogram()
  assert sum(n for lo, hi, n in h) == 61
  assert h[0][0] is None and h[-1][1] is None  # open-ended end bins
  for lo, hi, n in h:
    assert n == sum(1 for v in q.values() if (lo is None or v >= lo)
                    and (hi is None or v < hi))

def exercise_details_string(tmp):
  ref = _ref(tmp)
  t = _chain_copy_table(np.random.RandomState(7), 60, ['A'])
  r = pp2_z.score_pair_table(t, ref)
  s = r.details_as_string(n_worst=4, histogram=True)
  assert "Largest contributors" in s and "Per-residue coupling scores" in s
  assert len([l for l in s.splitlines() if l.startswith("  A  ")]) == 4, s
  assert "Per-residue" not in r.details_as_string(n_worst=4, histogram=False)
  assert "Largest" not in r.details_as_string(n_worst=0, histogram=True)
  assert r.details_as_string(n_worst=0, histogram=False) == ""
  d = json.loads(r.as_json(n_worst=4, histogram=True))
  assert len(d['worst_pairs']) == 4
  assert sum(b['n'] for b in d['residue_histogram']) == 61
  assert 'worst_pairs' not in json.loads(r.as_json())

def _typical_ref(tmp):
  """Reference with calibration and typical values from synthetic chains."""
  payload = _payload(_coupled(np.random.RandomState(0), 4000))
  train = _coupled(np.random.RandomState(0), 4000)
  pp2_z.fit_reference_constants(payload, train)
  parts = [_chain_copy_table(np.random.RandomState(100 + i), 60 + 10 * (i % 9),
                             ['c%d' % i]) for i in range(60)]
  chains = {k: np.concatenate([t[k] for t in parts]) for k in parts[0]}
  pp2_z.fit_calibration(payload, chains)
  pp2_z.fit_typical(payload, chains)
  return payload, chains

def exercise_typical(tmp):
  """Typical values: spread of pair scores and per-residue histogram."""
  payload, chains = _typical_ref(tmp)
  t = json.loads(json.dumps(payload["typical"]))  # JSON-serialisable
  ref = pp2_z.reference(payload)
  z = pp2_z.pair_scores(chains, ref)['pairing']
  assert len(t["prob"]) == len(t["pair_z"])
  assert t["prob"] == sorted(t["prob"])
  assert (t["prob"][0], t["prob"][-1]) == (0., 1.)
  assert t["pair_z"] == sorted(t["pair_z"])
  assert len(t["residue_fraction"]) == len(pp2_z.HIST_EDGES) + 1
  assert abs(sum(t["residue_fraction"]) - 1.) < 1e-9
  # the prediction for the k lowest of n pairs equals direct simulation
  known = dict(t, prob=[0., 0.5, 1.], pair_z=[-2., 0., 2.])  # uniform [-2, 2]
  payload["typical"] = known
  kr = pp2_z.reference(payload)
  rng = np.random.RandomState(3)
  for n, k in ((100, 10), (40, 5), (30, 30)):
    direct = np.array([np.sort(rng.uniform(-2, 2, n))[:k].sum()
                       for _ in range(4000)]) / (n * 0.1)
    lo, mid, hi = pp2_z.typical_worst_share(kr.typical, n, k, 0.1)
    q = np.percentile(direct, [5, 50, 95])
    assert np.max(np.abs(q - (lo, mid, hi))) < 0.06 * (q[2] - q[0]) + 0.05, (
      n, k, q, lo, mid, hi)
    assert pp2_z.typical_worst_share(kr.typical, n, k, 0.1) == (lo, mid, hi)
  # k > n is the whole model
  assert pp2_z.typical_worst_share(kr.typical, 20, 99, 0.1) == \
    pp2_z.typical_worst_share(kr.typical, 20, 20, 0.1)

def exercise_typical_output(tmp):
  payload, chains = _typical_ref(tmp)
  ref = pp2_z.reference(payload)
  t = _chain_copy_table(np.random.RandomState(7), 60, ['A'])
  r = pp2_z.score_pair_table(t, ref)
  w = r.worst_summary(10)
  total = w['worst_vs_typical'] + w['rest_vs_typical']
  assert abs(total - r.coupling.value) < 1e-9
  # the shares add up to Z also when the expected mean is not 0
  assert abs(r.coupling.mu) > 1e-3, r.coupling.mu
  total = sum(x['contribution'] for x in r.worst_pairs(60))
  assert abs(total - r.coupling.value) < 1e-9
  assert w['typical_low'] < w['typical'] < w['typical_high']
  s = r.details_as_string(n_worst=10)
  assert "typical" in s
  # says whether the lowest pairs explain a low score
  few = "Much of the low score comes from these few pairs."
  many = "The low score comes from the whole model, not from these few pairs."
  assert few not in s and many not in s, s  # not low
  low = pp2_z.score_pair_table(t, ref)
  low.coupling.value = -4.
  low.worst_summary = lambda n: dict(w, worst_vs_typical=-3.)
  assert few in low.details_as_string(n_worst=10)
  low.worst_summary = lambda n: dict(w, worst_vs_typical=-1.)
  assert many in low.details_as_string(n_worst=10)
  d = json.loads(r.as_json(n_worst=10, histogram=True))
  assert d['worst_pairs_summary']['typical'] == w['typical']
  total = sum(b['typical_fraction'] for b in d['residue_histogram'])
  assert abs(total - 1.) < 1e-9
  # malformed typical values are refused
  for bad in ({}, dict(payload["typical"], prob=[0., 1.]),
              dict(payload["typical"], residue_fraction=[1.])):
    try:
      pp2_z.reference(dict(payload, typical=bad))
    except Sorry:
      pass
    else:
      raise AssertionError("malformed typical accepted: %s" % bad)

P9 = os.path.join(os.path.dirname(os.path.abspath(mmtbx.__file__)),
  'regression', 'pdbs', 'p9.pdb')
# expected p9 values: (value, std, n)
# reference v7 (SS + size adjusted, calibrated on complete chains, soft
# support rule, size clamp 50, interpolated density lookup); fixed-scale
# values checked separately
P9_COUPLING = (1.9285976057775176, 0.7638840946734996, 133)
P9_JOINT = (0.6328890575826008, 0.6303893665290389, 133)
P9_FIXED = {'coupling': (2.098213009897674, 0.8310658173049401),
            'joint': (0.6534058361893113, 0.6508251110156035)}

def _run(*args):
  """(program output, result) of the command, run in this process with a
  synthetic reference that has the same density for all pair classes."""
  from iotbx.cli_parser import run_program
  from mmtbx.programs import pp2_z as prog
  if 'program' not in _REF:
    payload = _payload(_coupled(np.random.RandomState(7), 6000))
    entry = payload["classes"]["general|general"]
    names = ('general', 'glycine', 'trans-proline', 'pre-proline')
    payload["classes"] = {a + '|' + b: entry for a in names for b in names}
    _REF['program'] = pp2_z.reference(payload)
  log = StringIO()
  load = pp2_z.load_reference
  pp2_z.load_reference = lambda: _REF['program']
  try:
    result = run_program(program_class=prog.Program, args=list(args),
                         logger=log)
  finally:
    pp2_z.load_reference = load
  return log.getvalue(), result

def _json(out):
  return json.loads(out[out.index('{\n  "'):out.rindex('}') + 1])

def exercise_n_worst_none():
  """n_worst=None lists no pairs, like 0."""
  d = _json(_run(P9, "json=True", "n_worst=None")[0])
  assert 'worst_pairs' not in d and d['coupling']['n_pairs'] == 133, d

def exercise_function_p9():
  m = _model(open(P9).read().splitlines())
  ref = pp2_z.load_reference()
  r = pp2_z.pp2_z([m], reference=ref).get_result()
  for got, exp in ((r.coupling, P9_COUPLING), (r.joint, P9_JOINT)):
    assert abs(got.value - exp[0]) < 1e-5, got.value
    assert abs(got.std - exp[1]) < 1e-5, got.std
    assert got.n == exp[2], got.n
    assert type(got.value) is float and type(got.std) is float
  for k, (fv, fs) in P9_FIXED.items():
    got = getattr(r, k)
    assert abs(got.fixed_value - fv) < 1e-5 and abs(got.fixed_std - fs) < 1e-5
  # real reference: forbidden general|general pair is finite, joint at the
  # floor, coupling near 0 (its marginals are empty as well: no evidence)
  dens, norm = ref.class_density('general|general')
  raw = pp2_z.raw_pair_values(_table([(0., 0., 0., 0.)]), ref)
  assert abs(raw['pairing'][0]) < 0.01
  assert raw['joint'][0] == norm['joint_lo']

def exercise_cmd_line():
  r = easy_run.fully_buffered("phenix.phi_psi_2_Z %s" % P9)
  assert r.return_code == 0, r.stderr_lines
  out = "\n".join(r.stdout_lines)
  assert "  Rama-Z " in out and "VERDICT: GOOD" in out, out
  assert out.index("  Rama-Z ") < out.index("(phi,psi)2-Z = ")

def exercise_program_details():
  out = _run(P9)[0]
  assert "Largest contributors" in out and "Per-residue coupling" in out
  assert out.index("Per-residue coupling") < out.index("VERDICT: "), out
  assert "  Rama-Z " in out
  body = out[out.index("Largest contributors"):]
  assert max(len(l) for l in body.splitlines()) < 80, body
  out = _run(P9, "n_worst=0", "histogram=False", "show_rama_z=False")[0]
  assert "Largest contributors" not in out and "Per-residue" not in out
  assert "Rama-Z" not in out[out.index("Other values"):], out
  d = _json(_run(P9, "json=True", "n_worst=3")[0])
  assert d['coupling']['n_pairs'] == 133
  assert len(d['worst_pairs']) == 3 and len(d['residue_histogram']) > 0
  assert d['n_skipped_cis'] >= d['n_skipped_cis_non_proline'] >= 0

def exercise_multimodel(tmp):
  lines = open(P9).read().splitlines()
  body = [l for l in lines if l.startswith(('ATOM', 'HETATM'))]
  fn = os.path.join(tmp, 'two.pdb')
  with open(fn, 'w') as f:
    for k in (1, 2):
      f.write("MODEL     %4d\n" % k)
      f.write("\n".join(body) + "\nENDMDL\n")
  out, two = _run(fn, "show_rama_z=False")
  assert "Only the first model is scored" in out
  one = _run(P9, "show_rama_z=False")[1]
  assert (two.coupling.value, two.coupling.n) == (one.coupling.value,
                                                one.coupling.n)
  _json(_run(fn, "json=True")[0])
  assert "Only the first" not in _run(P9, "show_rama_z=False")[0]
  try:
    _run(P9, fn)
  except Sorry as e:
    assert "(phi,psi)2-Z scores one model file at a time" in str(e), str(e)
  else:
    raise AssertionError("two model files accepted")

def run():
  with tempfile.TemporaryDirectory() as tmp:
    exercise_tiny(tmp)
    exercise_helix_vs_mixed(tmp)
    exercise_as_string(tmp)
    exercise_verdict()
    exercise_scale_bar()
    exercise_width(tmp)
    exercise_json(tmp)
    exercise_missing_class(tmp)
    exercise_bounds(tmp)
    exercise_soft_support(tmp)
    exercise_monotone(tmp)
    exercise_coupling_direction(tmp)
    exercise_ss_constants(tmp)
    exercise_calibration(tmp)
    exercise_chain_sizes(tmp)
    exercise_identical_copies(tmp)
    exercise_repeated_chain_id(tmp)
    exercise_no_pairs(tmp)
    exercise_uncertainty(tmp)
    exercise_shrinkage(tmp)
    exercise_similar_chains(tmp)
    exercise_offset_copies(tmp)
    exercise_high_coupling_note(tmp)
    exercise_cis_skipped(tmp)
    exercise_worst_pairs(tmp)
    exercise_at_floor(tmp)
    exercise_residue_scores(tmp)
    exercise_details_string(tmp)
    exercise_typical(tmp)
    exercise_typical_output(tmp)
    exercise_reference_errors(tmp)
    exercise_models_arg(tmp)
    exercise_n_worst_none()
    exercise_program_details()
    exercise_multimodel(tmp)
    if libtbx.env.find_in_repositories(relative_path=pp2_z.REFERENCE_RELPATH,
                                       test=os.path.isfile) is None:
      print("Skipping tests of the distributed reference: %s not found" %
            pp2_z.REFERENCE_RELPATH)
    else:
      exercise_function_p9()
      exercise_cmd_line()
  print("OK")

if __name__ == '__main__':
  run()
