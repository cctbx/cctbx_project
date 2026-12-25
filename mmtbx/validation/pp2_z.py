from __future__ import absolute_import, division, print_function

"""
(phi,psi)2-Z: whole-model Z-score of the (phi,psi) of consecutive residues,
reported alongside Rama-Z. "pp2" in names stands for (phi,psi)2.

Two scores are computed from the same class-specific 4D density of
consecutive (phi,psi) pairs: 'pairing' (log2 p(v1,v2) - log2 p(v1) -
log2 p(v2)), the headline value, and 'joint' (log2 joint density),
secondary. A pair in a cell without reference support (n_class * p4 < 0.5)
gets the class floor for 'joint'. For 'pairing' (reference version 4) the
floor applies only when independence predicts support (n_class * p1 * p2
>= 0.5), i.e. the cell is emptier than its marginals explain; a cell that is
rare only because its single-residue regions are rare carries no evidence
about coupling and gets raw pairing 0 (independence). Every raw per-pair log2 value is clipped to the class [lo, hi] (0.1th /
99.9th percentiles of the training values). Values are
then normalised per pair class and pair secondary structure (H: both
residues helix, S: both strand, L: otherwise; CA-based assignment as in
Rama-Z), and averaged over the model.

Size and composition adjustment (reference version 3): the expected model
mean is sum_c n_c * mu_c / N over chains c, mu_c = b0 + b1 ln(n_c) + b2 fH_c
+ b3 fS_c (n_c pairs, clamped to SIZE_CLAMP; from reference version 5 the
lower end is 50, below which the reference has too few chains to fit; fH_c,
fS_c fractions of H and S pairs), fitted on complete deposited reference chains (calibration split, no
B/occupancy filter, since models are scored on every residue; the densities
come from the filtered density split). The headline Z divides (mean - mu) by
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

Negative pairing Z: neighbouring conformations are less coupled than in
reference structures; this is seen both in poorly built and in
over-restrained models (compare the sign of Rama-Z).
"""

from collections import Counter
import json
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
KINDS = ('joint', 'pairing')
ANGLES = ('phi1', 'psi1', 'phi2', 'psi2')
SUPPORT_MIN = 0.5    # expected count n_class * p4[cell] below this: no support
BOUND_PERCENTILES = (0.1, 99.9)
NORM_KEYS = ("mean_joint", "sd_joint", "mean_pairing", "sd_pairing")
BOUND_KEYS = ("joint_lo", "joint_hi", "pairing_lo", "pairing_hi")
SIGN_NOTE = ("Negative pairing: neighbouring conformations less coupled than "
  "in reference structures; seen in poorly built and in over-restrained "
  "models (compare the sign of Rama-Z).")
ADJUST_NOTE = ("Adjusted for secondary structure and model size; [fixed "
  "scale] = same value with one Rama-Z-style divisor, for comparison.")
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
CAL_KEYS = ("beta", "s_between", "s_within", "fixed_sd")


def null_calibration():
  """Identity calibration: Z = mean normalised pair value (tests, builds)."""
  return {k: {"beta": [0.0, 0.0, 0.0, 0.0], "s_between": 1.0,
              "s_within": 0.0, "fixed_sd": 1.0} for k in KINDS}


def _number(entry, key, positive=False):
  """entry[key] as a float; KeyError unless finite (and > 0, if positive)."""
  try:
    x = float(entry[key])
  except (TypeError, ValueError):
    raise KeyError(key)
  if not np.isfinite(x) or (positive and x <= 0):
    raise KeyError(key)
  return x


class reference(object):
  """Reference payload plus lazily built (and cached) per-class densities."""

  def __init__(self, payload, check_constants=True):
    if payload.get("format") != pp2_z_density.REFERENCE_FORMAT:
      raise Sorry("Unsupported (phi,psi)2-Z reference file format.")
    if payload.get("version") != pp2_z_density.REFERENCE_VERSION:
      raise Sorry("(phi,psi)2-Z reference has version %s; this program needs "
        "version %d. Update chem_data." % (
          payload.get("version"), pp2_z_density.REFERENCE_VERSION))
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
      self.typical = payload.get("typical")  # optional, for display only
      if self.typical is not None:
        t = {k: np.array(self.typical[k], dtype=np.float64)
             for k in ("prob", "pair_z", "residue_fraction")}
        if (len(t["prob"]) < 2 or len(t["prob"]) != len(t["pair_z"])
            or len(t["residue_fraction"]) != len(HIST_EDGES) + 1):
          raise ValueError("typical")
        self.typical = t
      entries = [payload["pooled"]] + list(payload["classes"].values())
      for e in entries:
        n_pairs = _number(e, "n_pairs", positive=True)
        index = np.asarray(e["index"], dtype=np.int64)
        count = np.asarray(e["count"], dtype=np.float64)
        if len(index) != len(count) or np.any(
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
          for e in payload["classes"].values():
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
    self._pooled_norm = None

  def _density_from(self, entry):
    p = self.payload
    return pp2_z_density.density_4d.from_counts(
      entry["index"], entry["count"], p["sigma_bins"], p["mix_lambda"])

  def pooled_density(self):
    if self._pooled is None:
      self._pooled = self._density_from(self.payload["pooled"])
    return self._pooled

  def pooled_norm(self):
    """Constants used when a pair class is absent from the reference:
    the pooled n_pairs and [lo, hi] bounds, and normalisation constants
    (mean_joint, sd_joint, mean_pairing, sd_pairing). The 'pooled' entry
    carries no normalisation fields, so they are the n_pairs-weighted
    average of the per-class constants over all classes present."""
    if self._pooled_norm is None:
      classes = self.payload["classes"]
      if not classes:
        raise Sorry("(phi,psi)2-Z reference contains no pair classes.")
      tot = float(sum(c["n_pairs"] for c in classes.values()))
      pooled = self.payload["pooled"]
      self._pooled_norm = {"n_pairs": pooled["n_pairs"]}
      for key in BOUND_KEYS:
        self._pooled_norm[key] = pooled.get(key)
      for key in NORM_KEYS:
        self._pooled_norm[key] = sum(
          c["n_pairs"] * c.get(key, 0.0) for c in classes.values()) / tot
    return self._pooled_norm

  def class_density(self, pair_class):
    """(density, norm dict) for a pair class; pooled fallback if missing."""
    if pair_class in self._densities:
      return self._densities[pair_class]
    entry = self.payload["classes"].get(pair_class)
    if entry is None:
      res = (self.pooled_density(), self.pooled_norm())
    else:
      n = float(entry["n_pairs"])
      dens = self._density_from(entry).blend(
        self.pooled_density(), n / (n + self.kappa))
      res = (dens, entry)
    self._densities[pair_class] = res
    return res


def load_reference(path=None):
  if path is None:
    path = libtbx.env.find_in_repositories(
      relative_path=REFERENCE_RELPATH, test=os.path.isfile)
    if path is None:
      raise Sorry("(phi,psi)2-Z reference file not found: %s" %
                  REFERENCE_RELPATH)
  elif not os.path.isfile(path):
    raise Sorry("(phi,psi)2-Z reference file not found: %s" % path)
  return reference(pp2_z_density.read_reference(path))


def _raw(dens, args):
  return {'joint': dens.log2_joint(*args), 'pairing': dens.log2_pairing(*args)}


def raw_pair_values(pairs, reference, bounded=True):
  """Per-pair raw log2 values {kind: array}. With bounded=True (runtime) a
  pair whose cell lacks support (n_class * p4 < SUPPORT_MIN) gets the class
  lo for 'joint'; for 'pairing' it gets lo if n_class * p1 * p2 >=
  SUPPORT_MIN (independence predicted support: anti-coupled), else 0 (no
  evidence either way: independence). Every value is clipped to the class
  [lo, hi]."""
  n = len(pairs['phi1'])
  out = {k: np.zeros(n) for k in KINDS}
  pc = np.asarray(pairs['pair_class'])
  for cls in sorted(set(pc.tolist())):
    sel = np.flatnonzero(pc == cls)
    dens, norm = reference.class_density(cls)
    args = [np.asarray(pairs[k], dtype=np.float64)[sel] for k in ANGLES]
    raw = _raw(dens, args)
    if bounded:
      n_cls = norm['n_pairs']
      unsupported = n_cls * dens.mass(*args) < SUPPORT_MIN
      expected = n_cls * dens.independent_mass(*args) >= SUPPORT_MIN
    for k in KINDS:
      v = raw[k]
      if bounded:
        lo, hi = float(norm[k + '_lo']), float(norm[k + '_hi'])
        if k == 'pairing':
          v = np.where(unsupported, np.where(expected, lo, 0.0), v)
        else:
          v = np.where(unsupported, lo, v)
        v = np.clip(v, lo, hi)
      out[k][sel] = v
  return out


def pair_ss(pairs):
  """Pair secondary structure: 'H' (both residues helix), 'S' (both strand),
  else 'L'. None when the table carries no ss1/ss2 columns."""
  if 'ss1' not in pairs or 'ss2' not in pairs:
    return None
  s1 = np.asarray(pairs['ss1']).astype(str)
  s2 = np.asarray(pairs['ss2']).astype(str)
  return np.where((s1 == s2) & ((s1 == 'H') | (s1 == 'S')), s1, 'L')


def pair_scores(pairs, reference):
  """Per-pair normalised values (bounded log2 - mean)/sd, with the constants
  of the pair's (class, SS) when the reference has them, else the class."""
  raw = raw_pair_values(pairs, reference)
  out = {k: np.zeros(len(raw[k])) for k in KINDS}
  pc = np.asarray(pairs['pair_class'])
  ss = pair_ss(pairs)
  for cls in sorted(set(pc.tolist())):
    in_cls = pc == cls
    norm = reference.class_density(cls)[1]
    by_ss = norm.get("ss", {})
    groups = [(None, in_cls)] if ss is None else [
      (s, in_cls & (ss == s)) for s in PAIR_SS]
    for s, m in groups:
      sel = np.flatnonzero(m)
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
  """Chain label per pair (pdbid and chain_copy, if present, and chain_id);
  None for a table without chain_id."""
  if 'chain_id' not in pairs:
    return None
  key = np.asarray(pairs['chain_id']).astype(str)
  if 'chain_copy' in pairs:
    key = np.array([_chain_label(c, k) for c, k in
                    zip(key, pairs['chain_copy'])], dtype=str)
  if 'pdbid' in pairs:
    key = np.char.add(np.char.add(np.asarray(pairs['pdbid']).astype(str),
                                  '_'), key)
  return key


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
  """Drop chains that copy an earlier chain of the same entry: the same
  residues at the same positions, apart from a constant offset of the residue
  numbers, and an RMS (periodic) dihedral difference below COPY_RMS_MAX.
  Returns (pairs, n_chains, n_unique_chains). A table without chain or residue
  identities is returned as it is."""
  key = chain_keys(pairs)
  if key is None or len(key) == 0:
    return pairs, 1, 1
  chains = list(dict.fromkeys(key.tolist()))
  if len(chains) == 1 or any(k not in pairs for k in COPY_KEYS):
    return pairs, len(chains), len(chains)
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
    others = seen.setdefault(sig, [])
    v = angles[sel]
    if any(np.sqrt(np.mean(((v - o + 180.) % 360. - 180.) ** 2))
           < COPY_RMS_MAX for o in others):
      continue
    others.append(v)
    keep[sel] = True
    n_unique += 1
  if n_unique < len(chains):
    pairs = {k: np.asarray(v)[keep] for k, v in pairs.items()}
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
  if key is None or any(k not in pairs for k in COPY_KEYS):
    return 0
  chains = []
  for c in dict.fromkeys(key.tolist()):
    numbers = {}  # pair identity: residue numbers
    residues = _chain_residues(pairs, np.flatnonzero(key == c))
    for i, identity in residues:
      if identity not in numbers: numbers[identity] = []
      numbers[identity].append(i)
    chains.append((len(residues), numbers))

  def similar(a, b):
    # pairs in common at each numbering offset
    offsets = Counter(i - j for identity, numbers in a[1].items()
                      for i in numbers for j in b[1].get(identity, ()))
    shared = max((n for offset, n in offsets.items()
                  if offset == 0 or n >= MIN_SHARED), default=0)
    return 2 * shared >= min(a[0], b[0])
  return sum(1 for i, a in enumerate(chains)
             if any(similar(a, b) for b in chains[:i]))


def chain_stats(pairs, values):
  """Per-chain (n, mean, within-chain variance, fH, fS) for a values array.
  Chains are keyed by pdbid (if present) and chain_id; a table without
  chain_id is one chain."""
  n_all = len(values)
  key = chain_keys(pairs)
  if key is not None:
    u, inv = np.unique(key, return_inverse=True)
  else:
    inv = np.zeros(n_all, dtype=int)
  n = np.bincount(inv).astype(float)
  mean = np.bincount(inv, weights=values) / n
  var = np.bincount(inv, weights=values * values) / n - mean ** 2
  ss = pair_ss(pairs)
  if ss is None:
    fh = fs = np.zeros(len(n))
  else:
    fh = np.bincount(inv, weights=(ss == 'H') * 1.0) / n
    fs = np.bincount(inv, weights=(ss == 'S') * 1.0) / n
  return n, mean, var, fh, fs


def _design(n, fh, fs):
  nc = np.clip(n, SIZE_CLAMP[0], SIZE_CLAMP[1])
  return np.column_stack([np.ones(len(n)), np.log(nc), fh, fs])


def expected_mean(pairs, values, cal):
  """Expected model mean: pair-weighted mean of per-chain mu_c."""
  n, _, _, fh, fs = chain_stats(pairs, values)
  return float(np.sum(n * (_design(n, fh, fs) @ cal["beta"])) / np.sum(n))


def fit_calibration(payload, pairs, min_pairs=10):
  """Fill payload["calibration"] from reference chains (pairs: complete
  calibration-split chains, keyed by pdbid + chain_id) with >= min_pairs
  pairs: least-squares beta of chain means on
  (1, ln n, fH, fS); s_within**2 = mean within-chain variance; s_between
  such that the headline Z of these chains has SD 1 (mean 0 by the fit);
  fixed_sd = SD of the adjusted chain means."""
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
  """Fill payload["typical"] from the calibration chains (after
  fit_calibration): quantiles of (pairing z - expected chain mean) over all
  pairs, and the fraction of residues per histogram bin. Used only to show
  what is normal; scores do not depend on it."""
  payload.pop("typical", None)
  ref = reference(payload)
  cal = ref.calibration['pairing']
  scores = pair_scores(pairs, ref)['pairing']
  key = chain_keys(pairs)
  order = np.argsort(key, kind='stable')
  starts = np.unique(key[order], return_index=True)[1]
  resid, dev = [], []
  for rows in np.split(order, starts[1:]):
    if len(rows) < min_pairs:
      continue
    t = {k: np.asarray(v)[rows] for k, v in pairs.items()}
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
  """(5%, median, 95%) of the share of the whole-model Z that the k lowest of
  n pairs have in a typical model, for pairs drawn independently from the
  reference spread. The k smallest of n uniform numbers are generated from
  exponential spacings; the seed is fixed."""
  k = min(k, n)
  m = max(200, min(TYPICAL_DRAWS, int(4e6 // max(k, 1))))
  rng = np.random.RandomState(0)
  s = np.cumsum(rng.exponential(size=(m, k)), axis=1)
  total = s[:, -1] + rng.gamma(n + 1 - k, size=m)
  z = np.interp(s / total[:, None], typical["prob"], typical["pair_z"])
  return tuple(float(v) for v in np.percentile(
    z.sum(axis=1) / (n * scale), [5, 50, 95]))


def residue_means(pairs, values):
  """[(chain id, resid, mean value of the one or two pairs it belongs to)]."""
  acc = {}
  for key, c, r1, r2, v in zip(chain_keys(pairs), pairs['chain_id'],
                               pairs['resid1'], pairs['resid2'], values):
    for r in (r1, r2):
      acc.setdefault((str(key), str(c), str(r)), []).append(float(v))
  return [(c, r, sum(v) / len(v)) for (key, c, r), v in acc.items()]


def histogram_counts(values):
  """[(low, high, count)] over HIST_EDGES; None marks an open end."""
  v = np.asarray(values, dtype=np.float64)
  edges = (None,) + HIST_EDGES + (None,)
  return [(lo, hi, int(np.sum((v >= (-np.inf if lo is None else lo)) &
                              (v < (np.inf if hi is None else hi)))))
          for lo, hi in zip(edges[:-1], edges[1:])]


def fit_reference_constants(payload, pairs):
  """Fill, in place, the per-class and pooled [lo, hi] bounds (percentiles
  BOUND_PERCENTILES of the raw unbounded log2 values of the training pairs)
  and then the per-class mean/sd of the bounded values, using the same
  shrunk densities as at runtime. pairs: the training (density-split) pair
  table; every class in the payload must occur in it."""
  ref = reference(payload, check_constants=False)
  pc = np.asarray(pairs['pair_class'])
  args = [np.asarray(pairs[k], dtype=np.float64) for k in ANGLES]
  def set_bounds(entry, raw):
    for k in KINDS:
      lo, hi = np.percentile(raw[k], BOUND_PERCENTILES)
      entry[k + '_lo'], entry[k + '_hi'] = float(lo), float(hi)
  set_bounds(payload["pooled"], _raw(ref.pooled_density(), args))
  for cls, entry in payload["classes"].items():
    m = pc == cls
    if not m.any():
      raise ValueError("pp2_z: class %s has no training pairs" % cls)
    set_bounds(entry, _raw(ref.class_density(cls)[0], [a[m] for a in args]))
  ref._pooled_norm = None  # entries were updated in place; densities reused
  raw = raw_pair_values(pairs, ref)
  ss = pair_ss(pairs)
  for cls, entry in payload["classes"].items():
    m = pc == cls
    for k in KINDS:
      entry['mean_' + k] = float(raw[k][m].mean())
      entry['sd_' + k] = float(raw[k][m].std())
    entry.pop("ss", None)
    if ss is None:
      continue
    for s in PAIR_SS:
      ms = m & (ss == s)
      if ms.sum() >= SS_MIN_PAIRS:
        e = entry.setdefault("ss", {})[s] = {"n_pairs": int(ms.sum())}
        for k in KINDS:
          e['mean_' + k] = float(raw[k][ms].mean())
          e['sd_' + k] = float(raw[k][ms].std())
  return payload


def pairs_at_floor(pairs, reference):
  """True for each pair whose raw pairing value is the class floor (clipped
  or unsupported): such pairs are equally bad as far as the score can tell."""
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
  """Score a pair table. cis_skipped (see extract_pairs) is only reported; the
  entries of chains dropped as copies are dropped with them."""
  def labels(table):
    key = chain_keys({k: v for k, v in table.items() if k != 'pdbid'})
    return set() if key is None else set(key.tolist())
  all_chains = labels(pairs)
  pairs, n_chains, n_unique = collapse_copies(pairs)
  if cis_skipped is not None:
    dropped = all_chains - labels(pairs)
    cis_skipped = [c for c in cis_skipped if _chain_label(
      c['chain_id'], c.get('chain_copy', 0)) not in dropped]
  n = len(pairs['phi1'])
  if n == 0:
    scores = {k: np.zeros(0) for k in KINDS}
  else:
    scores = pair_scores(pairs, reference)
  r = {k: _z_and_std(pairs, scores[k], reference.calibration[k], min_pairs)
       for k in KINDS}
  return result(joint=r['joint'], pairing=r['pairing'], n_chains=n_chains,
                n_unique_chains=n_unique, pairs=pairs,
                pairing_scores=scores['pairing'],
                at_floor=pairs_at_floor(pairs, reference) if n else None,
                typical=reference.typical, cis_skipped=cis_skipped,
                n_similar_chains=count_similar_chains(pairs))


class result(object):
  """Whole-model values, and the per-pair pairing scores behind them (pairs
  as scored, i.e. without identical copies)."""

  def __init__(self, joint, pairing, n_chains=1, n_unique_chains=1,
               pairs=None, pairing_scores=None, at_floor=None, typical=None,
               cis_skipped=None, n_similar_chains=0):
    self.joint = joint
    self.pairing = pairing
    self.n_chains = n_chains
    self.n_unique_chains = n_unique_chains
    self.n_similar_chains = n_similar_chains
    self.pairs = pairs
    self.pairing_scores = pairing_scores
    self.at_floor = at_floor
    self.typical = typical
    # pairs skipped because of cis peptides (None: not known)
    self.n_skipped_cis = None if cis_skipped is None else len(cis_skipped)
    self.n_skipped_cis_non_proline = (None if cis_skipped is None else
      sum(1 for c in cis_skipped if c['non_proline']))

  def _has_details(self):
    return (self.pairing.value is not None and self.pairs is not None
            and 'chain_id' in self.pairs
            and all(k in self.pairs for k in COPY_KEYS))

  def worst_pairs(self, n):
    """The n lowest-scoring pairs (dicts). 'contribution' is the pair's share
    of the headline pairing Z; the shares of all pairs add up to it."""
    if not self._has_details() or n <= 0:
      return []
    p, z, r = self.pairs, self.pairing_scores, self.pairing
    out = []
    for i in np.argsort(z, kind='stable')[:n]:
      d = {k: str(p[k][i]) for k in ('chain_id',) + COPY_KEYS}
      d.update((k, float(p[k][i])) for k in ANGLES)
      d['z'] = float(z[i])
      d['contribution'] = float((z[i] - r.mu) / (len(z) * r.scale))
      d['at_floor'] = bool(self.at_floor[i])
      out.append(d)
    return out

  def residue_scores(self):
    """[(chain_id, resid, score)]: mean pairing z of the (one or two) pairs a
    residue belongs to, in model order."""
    if not self._has_details():
      return []
    return residue_means(self.pairs, self.pairing_scores)

  def residue_histogram(self):
    """[(low, high, count)] of the residue scores; None: open end."""
    v = [q[2] for q in self.residue_scores()]
    return histogram_counts(v) if v else []

  def worst_summary(self, n):
    """Share of the pairing Z of the n lowest pairs, next to the typical
    share for a model of this size, and the Z split into what the worst pairs
    and all other pairs add beyond typical (the two parts add up to Z)."""
    worst = self.worst_pairs(n)
    if not worst:
      return None
    r, N = self.pairing, len(self.pairing_scores)
    share = sum(w['contribution'] for w in worst)
    d = dict(n_worst=len(worst), share=share, typical=None, typical_low=None,
             typical_high=None, worst_vs_typical=None, rest_vs_typical=None)
    if self.typical is not None:
      lo, mid, hi = typical_worst_share(self.typical, N, len(worst), r.scale)
      d.update(typical=mid, typical_low=lo, typical_high=hi,
               worst_vs_typical=share - mid,
               rest_vs_typical=(r.value - share) + mid)
    return d

  def details_as_string(self, n_worst=10, histogram=True, prefix=''):
    """Largest contributors and per-residue histogram ('' if none asked for
    or the table has no residue identities)."""
    out = []
    worst = self.worst_pairs(n_worst)
    if worst:
      out.append("Largest contributors to pairing (z of the pair; share of the "
                 "whole-model Z; * at the floor score):")
      for w in worst:
        out.append("  %-2s %3s %5s - %3s %5s  (%4.0f,%4.0f) -> (%4.0f,%4.0f)"
                   "  z %6.2f%s  share %6.2f" % (
          w['chain_id'], w['resname1'], w['resid1'], w['resname2'],
          w['resid2'], w['phi1'], w['psi1'], w['phi2'], w['psi2'], w['z'],
          "*" if w['at_floor'] else " ", w['contribution']))
      w = self.worst_summary(n_worst)
      out.append("  These %d of %d pairs: %.2f of %.2f; pairs at the floor: %d"
                 % (w['n_worst'], len(self.pairing_scores), w['share'],
                    self.pairing.value, int(np.sum(self.at_floor))))
      if w['typical'] is not None:
        out.append("  A typical model of this size has %.2f (%.2f to %.2f) in "
                   "its worst %d." % (w['typical'], w['typical_low'],
                                      w['typical_high'], w['n_worst']))
        out.append("  Relative to typical: worst %d %.2f, all other pairs %.2f "
                   "(sum %.2f)" % (w['n_worst'], w['worst_vs_typical'],
                   w['rest_vs_typical'], self.pairing.value))
    hist = self.residue_histogram() if histogram else []
    if hist:
      total = sum(n for lo, hi, n in hist)
      top = max(n for lo, hi, n in hist)
      out.append("Per-residue pairing scores (mean z of the pairs a residue "
                 "is in; %d residues%s):" % (total, "" if self.typical is None
                 else "; last column: typical model"))
      for b, (lo, hi, n) in enumerate(hist):
        label = ("     < %2d" % hi if lo is None else
                 "    >= %2d" % lo if hi is None else
                 "%2d to %2d" % (lo, hi))
        bar = "#" * int(round(HIST_WIDTH * n / top))
        line = "  %8s %6d %5.1f%%  " % (label, n, 100. * n / total)
        if self.typical is not None:
          line += "%-*s  %5.1f%%" % (HIST_WIDTH, bar,
            100. * self.typical["residue_fraction"][b])
        else:
          line += bar
        out.append(line.rstrip())
    return "\n".join(prefix + l for l in out)

  def as_string(self, prefix=''):
    f = format_value
    p = prefix
    def line(label, r, tail=""):
      if r.value is None:
        v = "None (fewer than %d pairs)" % r.min_pairs
        fx = ""
      else:
        v = "%s (%s)" % (f("%5.2f", r.value), f("%5.2f", r.std).strip())
        fx = "  [fixed scale: %s (%s)]" % (f("%5.2f", r.fixed_value).strip(),
                                          f("%5.2f", r.fixed_std).strip())
      return "%s  %s: %s, pairs: %s%s%s" % (p, label, v, f("%d", r.n), fx,
                                            tail)
    strs = [
      "\n%s(phi,psi)2-Z values with (uncertainties):" % p,
      ("%sInterpretation: poor |(phi,psi)2-Z| > 3; "
       "suspicious 2 < |(phi,psi)2-Z| < 3; good |(phi,psi)2-Z| < 2.") % p,
      "%s%s" % (p, SIGN_NOTE),
      "%s%s" % (p, ADJUST_NOTE),
      line("pairing", self.pairing),
      line("joint  ", self.joint, "  (secondary)"),
    ]
    if self.n_unique_chains < self.n_chains:
      strs.append("%s  %d chains, %d unique: identical copies are counted once" %
                  (p, self.n_chains, self.n_unique_chains))
    if self.n_similar_chains:
      strs.append("%s  %d of %d chains repeat the residues of another: if they "
        "are NCS copies,\n%s  |Z| may be too large and the uncertainty too "
        "small" % (p, self.n_similar_chains, self.n_unique_chains, p))
    if self.n_skipped_cis:
      total = self.n_skipped_cis + self.pairing.n
      s = "%s  %d of %d pairs (%.0f%%) skipped for cis peptides" % (
        p, self.n_skipped_cis, total, 100. * self.n_skipped_cis / total)
      if self.n_skipped_cis_non_proline:
        s += ", %d of them for cis non-proline" % self.n_skipped_cis_non_proline
      strs.append(s)
    return "\n".join(strs)

  def as_json(self, n_worst=0, histogram=False):
    data = {'n_chains': self.n_chains,
            'n_unique_chains': self.n_unique_chains,
            'n_similar_chains': self.n_similar_chains,
            'n_skipped_cis': self.n_skipped_cis,
            'n_skipped_cis_non_proline': self.n_skipped_cis_non_proline}
    for name in KINDS:
      obj = getattr(self, name)
      data[name] = {'value': obj.value, 'std': obj.std, 'n_pairs': obj.n,
                    'fixed_value': obj.fixed_value,
                    'fixed_std': obj.fixed_std}
    if n_worst > 0:
      data['worst_pairs'] = self.worst_pairs(n_worst)
      data['worst_pairs_summary'] = self.worst_summary(n_worst)
    if histogram:
      data['residue_histogram'] = [{'low': lo, 'high': hi, 'n': n}
        for lo, hi, n in self.residue_histogram()]
      if self.typical is not None:
        for b, f in zip(data['residue_histogram'],
                        self.typical["residue_fraction"]):
          b['typical_fraction'] = float(f)
    return json.dumps(data, indent=2)


class pp2_z(object):
  def __init__(self, models, log, reference=None, min_pairs=10):
    self.log = log
    self.min_pairs = min_pairs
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
    if self.result is None:
      self.result = score_pair_table(
        self.pairs, self.reference, self.min_pairs, self.cis_skipped)
    return self.result
