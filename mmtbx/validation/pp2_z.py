"""
(phi,psi)2-Z: whole-model Z-score of the (phi,psi) of consecutive residues,
reported alongside Rama-Z. "pp2" in names stands for (phi,psi)2.

Two scores are computed from the same class-specific 4D density of
consecutive (phi,psi) pairs: 'coupling' (log2 p(v1,v2) - log2 p(v1) -
log2 p(v2)), the headline value, and 'joint' (log2 joint density),
secondary. Half a pair (SOFT_COUNT) is added to the observed count n_class * p4
and to the count n_class * p1 * p2 that independence predicts, so the values
fade out where the reference has no data: 'coupling' is negative where a cell is
emptier than its marginals explain, and near 0 (independence) where the
single-residue regions are rare themselves.
Every raw per-pair log2 value is clipped to the class [lo, hi] (0.1th /
99.9th percentiles of the training values). Values are then normalised per
pair class and pair secondary structure (H: both residues helix, S: both
strand, L: otherwise; CA-based assignment as in Rama-Z), and averaged over the
model.

Size and composition adjustment: the expected model mean is
sum_c n_c * mu_c / N over chains c, mu_c = b0 + b1 ln(n_c) + b2 fH_c + b3 fS_c
(n_c pairs, clamped to SIZE_CLAMP; below its lower end the reference has too
few chains to fit; fH_c, fS_c fractions of H and S pairs), fitted on complete
deposited reference chains (calibration split, no B/occupancy filter, since
models are scored on every residue; the densities come from the filtered
density split). The headline Z divides (mean - mu) by
sqrt(s_between**2 + s_within**2 / N), so reference chains have mean 0, SD 1
at every size. The fixed-scale Z divides by one constant (SD of the adjusted
chain means), as Rama-Z does, for comparison.

Identical chain copies (an assembly built from one subunit by exact symmetry)
carry no independent evidence, so each set is counted once; see
collapse_copies. Chains that differ (NCS-restrained) all count, as if they were
independent: for such models |Z| can be too large and the uncertainty too
small. The output says so when chains repeat the same residues. Both tests
allow residue numbers that differ by a constant between the chains; copies
under one chain id are told apart only if their residue numbers overlap.

The uncertainty (jackknife) takes the pairs as independent. Neighbouring pairs
share a residue and are weakly correlated, so it is somewhat too small: by 5 to
10% for the reference chains, by about 20% for low-resolution models.

Negative coupling Z: neighbouring conformations are less coupled than in
reference structures; this is seen both in poorly built and in
over-restrained models (compare the sign of Rama-Z).

Positive coupling Z: neighbouring conformations are more coupled than in
reference structures. A protein made of short sequence repeats can score far
above 3 without being poorly built.
"""

from collections import Counter
import json
import numbers
import os
import re

import numpy as np
import libtbx.load_env
from iotbx.pdb import hy36decode
from libtbx import group_args
from libtbx.str_utils import format_value
from libtbx.utils import Sorry

from mmtbx.validation import pp2_z_density
from mmtbx.validation.pp2_z_pairs import extract_pairs

REFERENCE_RELPATH = "chem_data/pp2_z/top2018_pp2_z_reference.json.gz"
KINDS = ('joint', 'pairing')     # names in the reference file
VALUES = ('joint', 'coupling')   # the same two as reported
ANGLES = ('phi1', 'psi1', 'phi2', 'psi2')
SOFT_COUNT = 0.5     # added to the observed and to the expected pair count
BOUND_PERCENTILES = (0.1, 99.9)
NORM_KEYS = ("mean_joint", "sd_joint", "mean_pairing", "sd_pairing")
BOUND_KEYS = ("joint_lo", "joint_hi", "pairing_lo", "pairing_hi")
PAIR_SS = ('H', 'S', 'L')
SS_MIN_PAIRS = 50          # min training pairs for a (class, SS) constant
SIZE_CLAMP = (50, 1000)    # chain pair count range used in the size term;
                           # lower end: few reference chains below 50 pairs
COPY_RMS_MAX = 0.5         # degrees; chains closer than this are exact copies
                           # (coordinate rounding gives about 0.05)
MIN_SHARED = 5             # pairs two chains must share to be called similar
                           # if their residue numbers are offset
COPY_KEYS = ('resid1', 'resid2', 'resname1', 'resname2')
HIST_EDGES = (-4, -3, -2, -1, 0, 1, 2)   # per-residue scores; open-ended ends
TYPICAL_PROB = np.concatenate([[0.], np.logspace(-5, -2, 61)[:-1],
  np.linspace(0.01, 1.0, 397)])          # where the pair-score spread is stored
TYPICAL_DRAWS = 2000
HIST_WIDTH = 40            # characters of the longest histogram bar
LIMITS = ((-3., "POOR", "SUSPICIOUS"), (-2., "SUSPICIOUS", "GOOD"),
          (2., "GOOD", "UNUSUAL"))       # headline Z, verdicts on either side
BOX_WIDTH = 79
SCALE_RANGE = (-8, 4)      # ends of the drawn scale, 5 characters per unit


def null_calibration():
  """
  Identity calibration: Z = mean normalised pair value (tests, builds).

  Returns
  -------
  dict
      Payload entry 'calibration'.
  """
  return {k: {"beta": [0.0, 0.0, 0.0, 0.0], "s_between": 1.0,
              "s_within": 0.0, "fixed_sd": 1.0} for k in KINDS}


def null_typical():
  """
  Typical values that say nothing (tests, builds).

  Returns
  -------
  dict
      Payload entry 'typical'.
  """
  n = len(HIST_EDGES) + 1
  return {"prob": [0.0, 1.0], "pair_z": [0.0, 0.0],
          "residue_fraction": [1.0 / n] * n}


def _number(entry, key, positive=False):
  """entry[key] as a float; KeyError unless it is a finite number (and > 0, if
  positive)."""
  x = entry[key]
  if isinstance(x, bool) or not isinstance(x, numbers.Real):
    raise KeyError(key)
  if not np.isfinite(x) or (positive and x <= 0):
    raise KeyError(key)
  return float(x)


class reference(object):
  """
  Reference payload plus lazily built (and cached) per-class densities.

  Parameters
  ----------
  payload : dict
      Contents of the reference file.
  check_constants : bool, optional
      Also check the bounds and normalisation constants, which are missing
      while a reference is built.

  Raises
  ------
  Sorry
      If a field is missing or cannot be used.
  """

  def __init__(self, payload, check_constants=True):
    try:
      self.kappa = _number(payload, "kappa")
      _number(payload, "sigma_bins", positive=True)
      if self.kappa < 0:
        raise KeyError("kappa")
      if not 0 <= _number(payload, "mix_lambda") <= 1:
        raise KeyError("mix_lambda")
      if payload["grid_step"] != pp2_z_density.GRID_STEP:
        raise KeyError("grid_step")
      self.calibration = {}
      for k in KINDS:
        c = payload["calibration"][k]
        beta = [float(x) for x in c["beta"]]
        if len(beta) != 4 or not np.all(np.isfinite(beta)):
          raise KeyError("beta")
        self.calibration[k] = dict(beta=np.array(beta),
          s_between=_number(c, "s_between"), s_within=_number(c, "s_within"),
          fixed_sd=_number(c, "fixed_sd", positive=True))
        if not self.calibration[k]["s_between"] ** 2 + \
            self.calibration[k]["s_within"] ** 2 > 0:
          raise KeyError("s_between")
      # for display only
      self.typical = {k: np.array(payload["typical"][k], dtype=np.float64)
                      for k in ("prob", "pair_z", "residue_fraction")}
      n_prob = len(self.typical["prob"])
      if (n_prob < 2 or n_prob != len(self.typical["pair_z"]) or
          len(self.typical["residue_fraction"]) != len(HIST_EDGES) + 1 or
          not all(np.all(np.isfinite(v)) for v in self.typical.values()) or
          not np.all(np.diff(self.typical["prob"]) > 0)):
        raise KeyError("typical")
      entries = list(payload["classes"].values())
      for e in [payload["pooled"]] + entries:
        n_pairs = _number(e, "n_pairs", positive=True)
        index = np.asarray(e["index"], dtype=np.int64)
        count = np.asarray(e["count"], dtype=np.float64)
        if index.ndim != 1 or index.shape != count.shape or np.any(
            (index < 0) | (index >= pp2_z_density.N_CELLS)):
          raise KeyError("index")
        if not np.all(count >= 0) or count.sum() != n_pairs:
          raise KeyError("count")
      if check_constants:
        for key in BOUND_KEYS:
          for e in entries:
            _number(e, key)
        for k in KINDS:
          if any(e[k + "_lo"] > e[k + "_hi"] for e in entries):
            raise KeyError(k + "_lo")
        for key in NORM_KEYS:
          positive = key.startswith("sd_")
          for e in entries:
            _number(e, key, positive)
            for ss in e.get("ss", {}).values():
              _number(ss, key, positive)
    except (KeyError, TypeError, ValueError, AttributeError,
            OverflowError) as e:
      raise Sorry("(phi,psi)2-Z reference is malformed "
                  "(missing or bad field %s)."
                  % e)
    self.payload = payload
    self._pooled = None
    self._densities = {}

  def _density_from(self, entry):
    p = self.payload
    return pp2_z_density.density_4d.from_counts(
      entry["index"], entry["count"], p["sigma_bins"], p["mix_lambda"])

  def pooled_density(self):
    """
    Density of all pair classes together.

    Returns
    -------
    pp2_z_density.density_4d
        Built at the first call.
    """
    if self._pooled is None:
      self._pooled = self._density_from(self.payload["pooled"])
    return self._pooled

  def class_density(self, pair_class):
    """
    Density of a pair class, shrunk towards the pooled one.

    Parameters
    ----------
    pair_class : str
        Such as 'general|glycine'.

    Returns
    -------
    tuple of (pp2_z_density.density_4d, dict)
        Density and payload entry of the class.
    """
    if pair_class not in self._densities:
      entry = self.payload["classes"].get(pair_class)
      if entry is None:
        raise Sorry("(phi,psi)2-Z reference has no pair class %s." %
                    pair_class)
      n = float(entry["n_pairs"])
      dens = self._density_from(entry).blend(
        self.pooled_density(), n / (n + self.kappa))
      self._densities[pair_class] = (dens, entry)
    return self._densities[pair_class]


def load_reference(path=None):
  """
  Load and check the reference file.

  Parameters
  ----------
  path : str, optional
      File name; by default the file in chem_data.

  Returns
  -------
  reference
      Raises Sorry if the file is missing or cannot be used.
  """
  if path is None:
    path = libtbx.env.find_in_repositories(
      relative_path=REFERENCE_RELPATH, test=os.path.isfile)
    if path is None:
      raise Sorry("(phi,psi)2-Z reference file not found: %s" %
                  REFERENCE_RELPATH)
  elif not os.path.isfile(path):
    raise Sorry("(phi,psi)2-Z reference file not found: %s" % path)
  return reference(pp2_z_density.read_reference(path))


def _raw(dens, args, n_pairs):
  """Raw log2 values {kind: array}, not clipped; n_pairs: training pairs of
  the class."""
  observed = n_pairs * dens.mass(*args) + SOFT_COUNT
  expected = n_pairs * dens.independent_mass(*args) + SOFT_COUNT
  return {'joint': np.log2(observed / n_pairs),
          'pairing': np.log2(observed / expected)}


def raw_pair_values(pairs, reference):
  """
  Raw log2 values of the pairs, clipped to the class [lo, hi].

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  reference : reference
      Loaded reference.

  Returns
  -------
  dict
      {kind: numpy.ndarray} with one value per pair.
  """
  n = len(pairs['phi1'])
  out = {k: np.zeros(n) for k in KINDS}
  pc = np.asarray(pairs['pair_class'])
  for cls in sorted(set(pc.tolist())):
    sel = np.flatnonzero(pc == cls)
    dens, norm = reference.class_density(cls)
    args = [np.asarray(pairs[k], dtype=np.float64)[sel] for k in ANGLES]
    raw = _raw(dens, args, norm['n_pairs'])
    for k in KINDS:
      out[k][sel] = np.clip(raw[k], norm[k + '_lo'], norm[k + '_hi'])
  return out


def pair_ss(pairs):
  """
  Secondary structure of the pairs.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.

  Returns
  -------
  numpy.ndarray
      H (both residues helix), S (both strand) or L.
  """
  s1 = np.asarray(pairs['ss1']).astype(str)
  s2 = np.asarray(pairs['ss2']).astype(str)
  return np.where((s1 == s2) & ((s1 == 'H') | (s1 == 'S')), s1, 'L')


def pair_scores(pairs, reference):
  """
  Normalised pair values (clipped log2 - mean)/sd, with the constants of the
  (class, SS) of the pair when the reference has them, else of the class.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  reference : reference
      Loaded reference.

  Returns
  -------
  dict
      {kind: numpy.ndarray} with one value per pair.
  """
  raw = raw_pair_values(pairs, reference)
  out = {k: np.zeros(len(raw[k])) for k in KINDS}
  pc = np.asarray(pairs['pair_class'])
  ss = pair_ss(pairs)
  for cls in sorted(set(pc.tolist())):
    in_cls = pc == cls
    norm = reference.class_density(cls)[1]
    by_ss = norm.get("ss", {})
    for s in PAIR_SS:
      sel = np.flatnonzero(in_cls & (ss == s))
      if len(sel) == 0:
        continue
      c = by_ss.get(s, norm)
      for k in KINDS:
        out[k][sel] = (raw[k][sel] - c['mean_' + k]) / c['sd_' + k]
  return out


def _chain_label(chain_id, copy):
  """Chain id, marked from the second chain on if several share the id."""
  return "%s#%d" % (chain_id, copy) if copy else str(chain_id)


def chain_keys(pairs):
  """
  Label that tells the chains of a pair table apart: chain_id and chain_copy,
  after pdbid if present.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.

  Returns
  -------
  numpy.ndarray of str
      One label per pair.
  """
  key = np.array([_chain_label(c, k) for c, k in
                  zip(pairs['chain_id'], pairs['chain_copy'])], dtype=str)
  if 'pdbid' in pairs:
    key = np.char.add(np.char.add(np.asarray(pairs['pdbid']).astype(str),
                                  '_'), key)
  return key


def select_pairs(pairs, selection):
  """
  Some rows of a pair table.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  selection : numpy.ndarray
      Flags or indices.

  Returns
  -------
  dict
      New pair table.
  """
  return {k: np.asarray(v)[selection] for k, v in pairs.items()}


def chain_rows(pairs):
  """
  Row indices of the chains of a pair table, told apart as in chain_keys.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.

  Returns
  -------
  list of numpy.ndarray
      Indices of each chain, chains in the order of their labels.
  """
  key = chain_keys(pairs)
  order = np.argsort(key, kind='stable')
  starts = np.unique(key[order], return_index=True)[1]
  return np.split(order, starts[1:])


def _split_resid(resid):
  """(residue number, insertion code) of a resid without blanks. The number
  can be missing: 0, as for a blank field in a PDB file."""
  number, icode = re.match(
    r"(-?\d+|[A-Za-z]\w{3}|)(.*)$", resid).groups()
  if number[:1].isalpha():
    number = hy36decode(4, number)
  return int(number or 0), icode


def _chain_residues(pairs, sel):
  """[(number of the first residue, identity of the pair)] for the selected
  pairs. The identity does not depend on a constant numbering offset."""
  out = []
  for r1, r2, n1, n2 in zip(*[np.asarray(pairs[k])[sel].tolist()
                              for k in COPY_KEYS]):
    i1, c1 = _split_resid(r1)
    i2, c2 = _split_resid(r2)
    out.append((i1, (i2 - i1, c1, c2, n1, n2)))
  return out


def collapse_copies(pairs):
  """
  Drop chains that copy an earlier chain of the same entry: the same residues at
  the same positions, apart from a constant offset of the residue numbers, and
  an RMS (periodic) dihedral difference below COPY_RMS_MAX.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.

  Returns
  -------
  tuple of (dict, int, int)
      Remaining pairs, number of chains and number of unique chains.
  """
  key = chain_keys(pairs)
  if len(key) == 0:
    return pairs, 0, 0
  chains = list(dict.fromkeys(key.tolist()))
  if len(chains) == 1:
    return pairs, 1, 1
  angles = np.column_stack([np.asarray(pairs[a], dtype=np.float64)
                            for a in ANGLES])
  pdbid = (np.asarray(pairs['pdbid']).astype(str) if 'pdbid' in pairs
           else None)
  keep = np.zeros(len(key), dtype=bool)
  seen = {}
  n_unique = 0
  for c in chains:
    sel = np.flatnonzero(key == c)
    residues = _chain_residues(pairs, sel)
    first = residues[0][0]
    sig = (None if pdbid is None else pdbid[sel[0]],
           tuple((i - first, identity) for i, identity in residues))
    if sig not in seen: seen[sig] = []
    others = seen[sig]
    v = angles[sel]
    if any(np.sqrt(np.mean(((v - o + 180.) % 360. - 180.) ** 2))
           < COPY_RMS_MAX for o in others):
      continue
    others.append(v)
    keep[sel] = True
    n_unique += 1
  if n_unique < len(chains):
    pairs = select_pairs(pairs, keep)
  return pairs, len(chains), n_unique


def count_similar_chains(pairs):
  """
  Number of chains that repeat at least half of the residue pairs (names and
  numbers, apart from a constant offset) of an earlier chain, or have half of
  theirs in it: probably NCS copies, whose evidence overlaps. With an offset,
  at least MIN_SHARED pairs: a short peptide can match by chance.

  Parameters
  ----------
  pairs : dict
      Pair table after collapse_copies.

  Returns
  -------
  int
  """
  key = chain_keys(pairs)
  chains = []
  for c in dict.fromkeys(key.tolist()):
    first = {}  # pair identity: numbers of the first residue
    residues = _chain_residues(pairs, np.flatnonzero(key == c))
    for i, identity in residues:
      if identity not in first: first[identity] = []
      first[identity].append(i)
    chains.append((len(residues), first))

  def similar(a, b):
    # pairs in common at each numbering offset
    offsets = Counter()
    for identity, numbers_a in a[1].items():
      for i in numbers_a:
        offsets.update(i - j for j in b[1].get(identity, ()))
    shared = max((n for offset, n in offsets.items()
                  if offset == 0 or n >= MIN_SHARED), default=0)
    return 2 * shared >= min(a[0], b[0])
  return sum(1 for i, a in enumerate(chains)
             if any(similar(a, b) for b in chains[:i]))


def chain_stats(pairs, values):
  """
  Statistics of the chains, told apart as in chain_keys.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  values : numpy.ndarray
      One value per pair.

  Returns
  -------
  tuple of numpy.ndarray
      Per chain: number of pairs, mean, variance within the chain, and
      fractions of H and S pairs.
  """
  inv = np.unique(chain_keys(pairs), return_inverse=True)[1]
  n = np.bincount(inv).astype(float)
  mean = np.bincount(inv, weights=values) / n
  var = np.bincount(inv, weights=values * values) / n - mean ** 2
  ss = pair_ss(pairs)
  fh = np.bincount(inv, weights=(ss == 'H') * 1.0) / n
  fs = np.bincount(inv, weights=(ss == 'S') * 1.0) / n
  return n, mean, var, fh, fs


def _design(n, fh, fs):
  nc = np.clip(n, SIZE_CLAMP[0], SIZE_CLAMP[1])
  return np.column_stack([np.ones(len(n)), np.log(nc), fh, fs])


def expected_mean(pairs, values, cal):
  """
  Expected mean of a model: that of its chains, weighted by their pairs.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  values : numpy.ndarray
      One value per pair.
  cal : dict
      Calibration of one kind, see fit_calibration.

  Returns
  -------
  float
      In units of the normalised pair values.
  """
  n, _, _, fh, fs = chain_stats(pairs, values)
  return float(np.sum(n * (_design(n, fh, fs) @ cal["beta"])) / np.sum(n))


def fit_calibration(payload, pairs, min_pairs=10):
  """
  Fill payload["calibration"] from complete reference chains.

  beta: least-squares fit of the chain means on (1, ln n, fH, fS);
  s_within**2: mean variance within a chain; s_between: such that the headline
  Z of these chains has SD 1 (mean 0 by the fit); fixed_sd: SD of the adjusted
  chain means.

  Parameters
  ----------
  payload : dict
      Reference payload with fitted constants; changed in place.
  pairs : dict
      Pair table of the calibration chains, with pdbid.
  min_pairs : int, optional
      Chains with fewer pairs are left out.

  Returns
  -------
  dict
      The payload.
  """
  payload["calibration"] = null_calibration()
  ref = reference(payload)
  scores = pair_scores(pairs, ref)
  for k in KINDS:
    n, mean, var, fh, fs = chain_stats(pairs, scores[k])
    keep = n >= min_pairs
    n, mean, var, fh, fs = n[keep], mean[keep], var[keep], fh[keep], fs[keep]
    X = _design(n, fh, fs)
    beta = np.linalg.lstsq(X, mean, rcond=None)[0]
    res = mean - X @ beta
    sw2 = float(np.mean(var))
    lo, hi = 0.0, float(np.var(res)) + 1.0
    for _ in range(200):
      mid = 0.5 * (lo + hi)
      if np.std(res / np.sqrt(mid + sw2 / n)) > 1.0:
        lo = mid
      else:
        hi = mid
    payload["calibration"][k] = {"beta": [float(b) for b in beta],
      "s_between": float(np.sqrt(0.5 * (lo + hi))),
      "s_within": float(np.sqrt(sw2)), "fixed_sd": float(np.std(res))}
  return payload


def fit_typical(payload, pairs, min_pairs=10):
  """
  Fill payload["typical"] from the calibration chains, after fit_calibration.

  Quantiles of (coupling z - expected chain mean) over all pairs, and the
  fraction of residues per histogram bin. Used only to show what is normal;
  scores do not depend on it.

  Parameters
  ----------
  payload : dict
      Calibrated reference payload; changed in place.
  pairs : dict
      Pair table of the calibration chains, with pdbid.
  min_pairs : int, optional
      Chains with fewer pairs are left out.

  Returns
  -------
  dict
      The payload.
  """
  ref = reference(payload)
  cal = ref.calibration['pairing']
  scores = pair_scores(pairs, ref)['pairing']
  resid, dev = [], []
  for rows in chain_rows(pairs):
    if len(rows) < min_pairs:
      continue
    t = select_pairs(pairs, rows)
    z = scores[rows]
    dev.append(z - expected_mean(t, z, cal))
    resid.extend(v for c, r, v in residue_means(t, z))
  payload["typical"] = {
    "prob": TYPICAL_PROB.tolist(),
    "pair_z": np.quantile(np.concatenate(dev), TYPICAL_PROB).tolist(),
    "residue_fraction": [n / float(len(resid))
                         for lo, hi, n in histogram_counts(resid)]}
  return payload


def typical_worst_share(typical, n, k, scale):
  """
  Share of the whole-model Z that the lowest pairs have in a typical model, for
  pairs drawn independently from the reference spread. The k smallest of n
  uniform numbers are generated from exponential spacings; the seed is fixed.

  Parameters
  ----------
  typical : dict
      Typical values of the reference.
  n, k : int
      Number of pairs, and how many of the lowest are added up.
  scale : float
      Divisor of the headline Z.

  Returns
  -------
  tuple of float
      5%, 50% and 95% quantiles.
  """
  k = min(k, n)
  m = max(200, min(TYPICAL_DRAWS, int(4e6 // max(k, 1))))
  rng = np.random.RandomState(0)
  s = np.cumsum(rng.exponential(size=(m, k)), axis=1)
  total = s[:, -1] + rng.gamma(n + 1 - k, size=m)
  z = np.interp(s / total[:, None], typical["prob"], typical["pair_z"])
  return tuple(float(v) for v in np.percentile(
    z.sum(axis=1) / (n * scale), [5, 50, 95]))


def residue_means(pairs, values):
  """
  Mean value of the one or two pairs each residue belongs to.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  values : numpy.ndarray
      One value per pair.

  Returns
  -------
  list of tuple
      (chain label, resid, mean). The label is the chain id, with #1, #2, ...
      for further chains that share it.
  """
  acc = {}
  for key, c, k, r1, r2, v in zip(
      chain_keys(pairs), pairs['chain_id'], pairs['chain_copy'],
      pairs['resid1'], pairs['resid2'], values):
    for r in (r1, r2):
      residue = (str(key), _chain_label(c, k), str(r))
      if residue not in acc: acc[residue] = []
      acc[residue].append(float(v))
  return [(c, r, sum(v) / len(v)) for (key, c, r), v in acc.items()]


def histogram_counts(values):
  """
  Counts of the values in the bins of HIST_EDGES.

  Parameters
  ----------
  values : sequence of float
      Values to count.

  Returns
  -------
  list of tuple
      (low, high, count); None marks an open end.
  """
  v = np.asarray(values, dtype=np.float64)
  edges = (None,) + HIST_EDGES + (None,)
  return [(lo, hi, int(np.sum((v >= (-np.inf if lo is None else lo)) &
                              (v < (np.inf if hi is None else hi)))))
          for lo, hi in zip(edges[:-1], edges[1:])]


def fit_reference_constants(payload, pairs):
  """
  Fill, in place, the class constants of a payload that has only counts.

  The [lo, hi] bounds are percentiles (BOUND_PERCENTILES) of the raw unclipped
  log2 values of the training pairs; the mean and sd, per class and per
  (class, SS), are those of the clipped values. The shrunk densities are the
  ones used for scoring.

  Parameters
  ----------
  payload : dict
      Reference payload; changed in place.
  pairs : dict
      Training (density split) pairs; every class of the payload must occur.

  Returns
  -------
  dict
      The payload.
  """
  ref = reference(payload, check_constants=False)
  pc = np.asarray(pairs['pair_class'])
  args = [np.asarray(pairs[k], dtype=np.float64) for k in ANGLES]
  def set_bounds(entry, raw):
    for k in KINDS:
      lo, hi = np.percentile(raw[k], BOUND_PERCENTILES)
      entry[k + '_lo'], entry[k + '_hi'] = float(lo), float(hi)
  for cls, entry in payload["classes"].items():
    m = pc == cls
    if not m.any():
      raise ValueError("pp2_z: class %s has no training pairs" % cls)
    set_bounds(entry, _raw(ref.class_density(cls)[0], [a[m] for a in args],
                           entry["n_pairs"]))
  raw = raw_pair_values(pairs, ref)
  ss = pair_ss(pairs)
  for cls, entry in payload["classes"].items():
    m = pc == cls
    for k in KINDS:
      entry['mean_' + k] = float(raw[k][m].mean())
      entry['sd_' + k] = float(raw[k][m].std())
    entry["ss"] = {}
    for s in PAIR_SS:
      ms = m & (ss == s)
      if ms.sum() >= SS_MIN_PAIRS:
        entry["ss"][s] = {"n_pairs": int(ms.sum())}
        for k in KINDS:
          entry["ss"][s]['mean_' + k] = float(raw[k][ms].mean())
          entry["ss"][s]['sd_' + k] = float(raw[k][ms].std())
  return payload


def pairs_at_floor(pairs, reference):
  """
  Pairs whose raw coupling value is clipped to the class floor: they are
  equally bad as far as the score can tell.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  reference : reference
      Loaded reference.

  Returns
  -------
  numpy.ndarray of bool
      One flag per pair.
  """
  raw = raw_pair_values(pairs, reference)['pairing']
  pc = np.asarray(pairs['pair_class'])
  out = np.zeros(len(raw), dtype=bool)
  for cls in set(pc.tolist()):
    m = pc == cls
    out[m] = raw[m] <= float(reference.class_density(cls)[1]['pairing_lo'])
  return out


def _z_and_std(pairs, values, cal, min_pairs):
  """Headline (size-aware) and fixed-scale Z with jackknife uncertainties
  (expected mean held fixed)."""
  n = len(values)
  mp = max(min_pairs, 2)
  if n < mp:
    return group_args(value=None, std=None, fixed_value=None,
                      fixed_std=None, n=n, min_pairs=mp, mu=None, scale=None)
  mu = expected_mean(pairs, values, cal)
  scale = float(np.sqrt(cal["s_between"] ** 2 + cal["s_within"] ** 2 / n))
  total = np.sum(values)
  jack = ((total - values) / (n - 1) - mu)
  jsd = float(np.std(jack) * ((n - 1) ** 0.5))
  d = total / n - mu
  return group_args(value=float(d / scale), std=jsd / scale,
                    fixed_value=float(d / cal["fixed_sd"]),
                    fixed_std=jsd / cal["fixed_sd"], n=n, min_pairs=mp,
                    mu=mu, scale=scale)


def score_pair_table(pairs, reference, min_pairs=10, cis_skipped=None):
  """
  Score a pair table.

  Parameters
  ----------
  pairs : dict
      Pair table, see extract_pairs.
  reference : reference
      Loaded reference.
  min_pairs : int, optional
      With fewer pairs no value is given.
  cis_skipped : list of dict, optional
      See extract_pairs; only reported. The entries of chains dropped as
      copies are dropped with them.

  Returns
  -------
  result
      Values with uncertainties and the scores behind them.
  """
  def labels(table):
    return set(chain_keys({k: v for k, v in table.items()
                           if k != 'pdbid'}).tolist())
  all_chains = labels(pairs)
  pairs, n_chains, n_unique = collapse_copies(pairs)
  if cis_skipped is not None:
    dropped = all_chains - labels(pairs)
    cis_skipped = [c for c in cis_skipped if _chain_label(
      c['chain_id'], c['chain_copy']) not in dropped]
  n = len(pairs['phi1'])
  if n == 0:
    scores = {k: np.zeros(0) for k in KINDS}
  else:
    scores = pair_scores(pairs, reference)
  r = {k: _z_and_std(pairs, scores[k], reference.calibration[k], min_pairs)
       for k in KINDS}
  return result(joint=r['joint'], coupling=r['pairing'], n_chains=n_chains,
                n_unique_chains=n_unique, pairs=pairs,
                coupling_scores=scores['pairing'],
                at_floor=pairs_at_floor(pairs, reference) if n else None,
                typical=reference.typical, cis_skipped=cis_skipped,
                n_similar_chains=count_similar_chains(pairs))


def verdict(value, std, rama_z=None):
  """
  Verdict on a headline Z. The limits are those of Rama-Z.

  Parameters
  ----------
  value, std : float or None
      Coupling Z and its uncertainty.
  rama_z : float, optional
      Whole-model Rama-Z, which helps to explain a low value.

  Returns
  -------
  tuple of (str, list of str)
      GOOD, SUSPICIOUS, POOR, UNUSUAL (high) or NONE, and lines that explain
      it.
  """
  if value is None:
    return "NONE", ["Too few residue pairs can be scored."]
  word = ("POOR" if value <= -3 else "SUSPICIOUS" if value <= -2 else
          "GOOD" if value < 2 else "UNUSUAL")
  out = {
    "POOR": [
      "Neighbouring residues do not fit together as in good structures.",
      "At 3 A or worse the backbone is likely to have errors in many places.",
      "At better resolution this is uncommon: inspect the backbone."],
    "SUSPICIOUS": [
      "Neighbouring residues fit together less well than in good structures.",
      "Inspect the backbone."],
    "GOOD": [
      "Neighbouring residues fit together as they do in good structures."],
    "UNUSUAL": [
      "Neighbouring residues are coupled more than in good structures.",
      "A protein made of short sequence repeats can score this high without",
      "being poorly built."]}[word]
  if rama_z is not None:
    if word in ("POOR", "SUSPICIOUS"):
      out.append("Rama-Z (%.2f) %s" % (rama_z,
        "is high: the model may be over-restrained." if rama_z >= 2 else
        "is low as well." if rama_z <= -2 else "does not show this."))
    elif abs(rama_z) >= 2:
      out.append("Rama-Z (%.2f) is not good: check the Ramachandran plot."
                 % rama_z)
  limit, below, above = min(LIMITS, key=lambda l: abs(value - l[0]))
  if abs(value - limit) <= std:
    out.append("The score is close to the limit for %s." %
               (below if word == above else above))
  return word, out


def scale_bar(value):
  """
  Drawing of a headline Z on a scale with the ranges of the verdicts.

  Parameters
  ----------
  value : float
      Beyond the ends of the scale it is drawn as < or >.

  Returns
  -------
  tuple of str
      The scale, its numbers and the verdicts.
  """
  lo, hi = SCALE_RANGE
  def column(z): return 4 + int(round(5 * (z - lo)))
  bar = [" "] * 4 + ["-"] * (column(hi) - 3) + [" "]
  labels, words = [[" "] * BOX_WIDTH for i in range(2)]
  def put(line, end, text): line[end - len(text) + 1:end + 1] = text
  bar[column(-3):column(-2)] = "~" * 5
  bar[column(-2):column(2)] = "=" * 20
  for z in (-8, -6, -4, -3, -2, 0, 2, 4):
    bar[column(z)] = "|"
    put(labels, column(z), "%2d" % z)
  for z, word in ((-5.5, "POOR"), (-2.5, "SUSPICIOUS"), (0, "GOOD"),
                  (3, "UNUSUAL")):
    put(words, column(z) + len(word) // 2, word)
  if value < lo: bar[column(lo) - 1] = "<"
  elif value > hi: bar[column(hi) + 1] = ">"
  else: bar[column(value)] = "X"
  return tuple("".join(l).rstrip() for l in (bar, labels, words))


class result(object):
  """Whole-model values, and the per-pair coupling scores behind them (pairs
  as scored, i.e. without identical copies)."""

  def __init__(self, joint, coupling, n_chains, n_unique_chains, pairs,
               coupling_scores, at_floor, typical, cis_skipped,
               n_similar_chains):
    self.joint = joint
    self.coupling = coupling
    self.n_chains = n_chains
    self.n_unique_chains = n_unique_chains
    self.n_similar_chains = n_similar_chains
    self.pairs = pairs
    self.coupling_scores = coupling_scores
    self.at_floor = at_floor
    self.typical = typical
    # pairs skipped because of cis peptides (None: not known)
    self.n_skipped_cis = None if cis_skipped is None else len(cis_skipped)
    self.n_skipped_cis_non_proline = (None if cis_skipped is None else
      sum(1 for c in cis_skipped if c['non_proline']))

  def worst_pairs(self, n):
    """
    The lowest-scoring pairs.

    Parameters
    ----------
    n : int
        Number of pairs.

    Returns
    -------
    list of dict
        Identity, angles and score of each pair. 'contribution' is its share of
        the headline coupling Z; the shares of all pairs add up to it.
    """
    if self.coupling.value is None or n <= 0:
      return []
    p, z, r = self.pairs, self.coupling_scores, self.coupling
    out = []
    for i in np.argsort(z, kind='stable')[:n]:
      d = {k: str(p[k][i]) for k in ('chain_id',) + COPY_KEYS}
      d['chain_copy'] = int(p['chain_copy'][i])
      d.update((k, float(p[k][i])) for k in ANGLES)
      d['z'] = float(z[i])
      d['contribution'] = float((z[i] - r.mu) / (len(z) * r.scale))
      d['at_floor'] = bool(self.at_floor[i])
      out.append(d)
    return out

  def residue_scores(self):
    """
    Mean coupling z of the (one or two) pairs a residue belongs to.

    Returns
    -------
    list of tuple
        (chain label, resid, score) in model order, see residue_means.
    """
    if self.coupling.value is None:
      return []
    return residue_means(self.pairs, self.coupling_scores)

  def residue_histogram(self):
    """
    Histogram of the residue scores.

    Returns
    -------
    list of tuple
        (low, high, count); None marks an open end.
    """
    v = [q[2] for q in self.residue_scores()]
    return histogram_counts(v) if v else []

  def worst_summary(self, n):
    """
    Share of the coupling Z of the lowest pairs, next to the typical share for a
    model of this size, and the Z split into what the worst pairs and all other
    pairs add beyond typical (the two parts add up to Z).

    Parameters
    ----------
    n : int
        Number of pairs.

    Returns
    -------
    dict or None
        None if there are no pairs to list.
    """
    worst = self.worst_pairs(n)
    if not worst:
      return None
    r, N = self.coupling, len(self.coupling_scores)
    share = sum(w['contribution'] for w in worst)
    lo, mid, hi = typical_worst_share(self.typical, N, len(worst), r.scale)
    return dict(n_worst=len(worst), n_at_floor=int(np.sum(self.at_floor)),
                share=share, typical=mid, typical_low=lo, typical_high=hi,
                worst_vs_typical=share - mid,
                rest_vs_typical=(r.value - share) + mid)

  def details_as_string(self, n_worst=10, histogram=True, prefix=''):
    """
    Largest contributors and per-residue histogram as text.

    Parameters
    ----------
    n_worst : int, optional
        Number of pairs to list.
    histogram : bool, optional
        Add the histogram.
    prefix : str, optional
        Put before each line.

    Returns
    -------
    str
        Empty if none asked for or too few pairs to score.
    """
    out = []
    worst = self.worst_pairs(n_worst)
    if worst:
      out.append("Largest contributors to the coupling score (share: part of "
                 "the score)")
      out.append("  chain  residue 1  residue 2   phi1  psi1   phi2  psi2"
                 "       z    share")
      for w in worst:
        out.append("  %-6s %3s %5s  %3s %5s  %5.0f %5.0f  %5.0f %5.0f  %6.2f%s"
                   "  %6.2f" % (
          _chain_label(w['chain_id'], w['chain_copy']), w['resname1'],
          w['resid1'], w['resname2'], w['resid2'], w['phi1'], w['psi1'],
          w['phi2'], w['psi2'], w['z'], "*" if w['at_floor'] else " ",
          w['contribution']))
      w = self.worst_summary(n_worst)
      if w['n_at_floor']:
        out.append("  * lowest possible value; %d pairs in all have it" %
                   w['n_at_floor'])
      out.append("  These %d of %d pairs give %.2f of the score of %.2f." % (
        w['n_worst'], len(self.coupling_scores), w['share'],
        self.coupling.value))
      out.append("  In a good model of this size they typically give %.2f "
                 "(%.2f to %.2f)." % (w['typical'], w['typical_low'],
                                      w['typical_high']))
      if self.coupling.value <= -2:
        few = w['worst_vs_typical'] < 0.5 * self.coupling.value
        out.append("  Much of the low score comes from these few pairs." if few
          else "  The low score comes from the whole model, not from these few "
          "pairs.")
    hist = self.residue_histogram() if histogram else []
    if hist:
      total = sum(n for lo, hi, n in hist)
      top = max(n for lo, hi, n in hist)
      if out: out.append("")
      out.append("Per-residue coupling scores (mean of the pairs of a residue; "
                 "%d residues)" % total)
      out.append("            residues   model  typical")
      for b, (lo, hi, n) in enumerate(hist):
        label = ("    < %2d" % hi if lo is None else
                 "   >= %2d" % lo if hi is None else
                 "%2d to %2d" % (lo, hi))
        bar = "#" * int(round(HIST_WIDTH * n / top))
        out.append(("  %8s  %8d  %5.1f%%   %5.1f%%  %s" % (
          label, n, 100. * n / total,
          100. * self.typical["residue_fraction"][b], bar)).rstrip())
    return "\n".join(prefix + l for l in out)

  def as_string(self, prefix='', rama_z=None):
    """
    Whole-model values as text: secondary values, then a box with the headline
    value and the verdict.

    Parameters
    ----------
    prefix : str, optional
        Put before each line.
    rama_z : libtbx.group_args, optional
        Whole-model Rama-Z with value, std and n (rama_z.result.whole).

    Returns
    -------
    str
    """
    def number(value, std):
      if value is None: return "None"
      return "%s (%s)" % (format_value("%5.2f", value),
                          format_value("%5.2f", std).strip())
    c = self.coupling
    out = ["Other values"]
    def row(label, text): out.append("  %-23s: %s" % (label, text))
    if rama_z is not None:
      row("Rama-Z", "%s   %s residues" % (number(rama_z.value, rama_z.std),
                                          format_value("%d", rama_z.n)))
    row("Joint score", number(self.joint.value, self.joint.std))
    row("Coupling, fixed scale", number(c.fixed_value, c.fixed_std))
    if self.n_unique_chains < self.n_chains:
      row("Identical copies", "%d chains, %d unique; copies are counted once"
          % (self.n_chains, self.n_unique_chains))
    if self.n_skipped_cis:
      total = self.n_skipped_cis + c.n
      row("Skipped, cis peptides", "%d of %d pairs (%.0f%%)" % (
        self.n_skipped_cis, total, 100. * self.n_skipped_cis / total))
      if self.n_skipped_cis_non_proline:
        row("Skipped, cis non-Pro", "%d pairs" % self.n_skipped_cis_non_proline)
    word, lines = verdict(c.value, c.std,
                          None if rama_z is None else rama_z.value)
    if c.value is None:
      lines = ["Fewer than %d residue pairs can be scored." % c.min_pairs]
    out += ["", "*" * BOX_WIDTH, "(phi,psi)2-Z = %s    %d residue pairs" % (
      number(c.value, c.std).strip(), c.n), ""]
    if c.value is not None:
      out += list(scale_bar(c.value)) + [""]
    out += ["VERDICT: " + word] + lines
    if self.n_similar_chains and c.value is not None:
      out += ["", "Note: %d of %d chains repeat the residues of another. If "
              "they are NCS" % (self.n_similar_chains, self.n_unique_chains),
              "copies, the score may be exaggerated and its uncertainty too "
              "small."]
    out.append("*" * BOX_WIDTH)
    return "\n".join(prefix + l for l in out)

  def as_json(self, n_worst=0, histogram=False):
    """
    Results as JSON.

    Parameters
    ----------
    n_worst : int, optional
        Number of lowest pairs to include.
    histogram : bool, optional
        Include the per-residue histogram.

    Returns
    -------
    str
        JSON object.
    """
    data = {'n_chains': self.n_chains,
            'n_unique_chains': self.n_unique_chains,
            'n_similar_chains': self.n_similar_chains,
            'n_skipped_cis': self.n_skipped_cis,
            'n_skipped_cis_non_proline': self.n_skipped_cis_non_proline}
    for name in VALUES:
      obj = getattr(self, name)
      data[name] = {'value': obj.value, 'std': obj.std, 'n_pairs': obj.n,
                    'fixed_value': obj.fixed_value,
                    'fixed_std': obj.fixed_std}
    data['verdict'] = verdict(self.coupling.value, self.coupling.std)[0]
    if n_worst > 0:
      data['worst_pairs'] = self.worst_pairs(n_worst)
      data['worst_pairs_summary'] = self.worst_summary(n_worst)
    if histogram:
      data['residue_histogram'] = [{'low': lo, 'high': hi, 'n': n}
        for lo, hi, n in self.residue_histogram()]
      for b, f in zip(data['residue_histogram'],
                      self.typical["residue_fraction"]):
        b['typical_fraction'] = float(f)
    return json.dumps(data, indent=2)


class pp2_z(object):
  """
  (phi,psi)2-Z of one or more models, scored together.

  Parameters
  ----------
  models : list of mmtbx.model.manager
      Models to score.
  reference : reference, optional
      By default the one in chem_data.
  """
  def __init__(self, models, reference=None):
    if not models:
      raise Sorry("(phi,psi)2-Z: no model to score.")
    self.reference = reference if reference is not None else load_reference()
    self.cis_skipped = []
    tables = []
    n_copies = 0  # number the copies through, so chains of models stay apart
    for m in models:
      skipped = []
      t = extract_pairs(m.get_hierarchy(), assign_ss=True, cis_skipped=skipped)
      t['chain_copy'] = t['chain_copy'] + n_copies
      for c in skipped: c['chain_copy'] += n_copies
      n_copies = 1 + max([n_copies] + t['chain_copy'].tolist() +
                         [c['chain_copy'] for c in skipped])
      tables.append(t)
      self.cis_skipped.extend(skipped)
    if len(tables) == 1:
      self.pairs = tables[0]
    else:
      self.pairs = {k: np.concatenate([t[k] for t in tables])
                    for k in tables[0]}
    self.result = None

  def get_result(self):
    """
    Score the models at the first call.

    Returns
    -------
    result
        Values with uncertainties and the scores behind them.
    """
    if self.result is None:
      self.result = score_pair_table(
        self.pairs, self.reference, cis_skipped=self.cis_skipped)
    return self.result
