"""
Fast building of alternative conformations at high resolution.

An alternative conformation that is missing from a refined model shows up
as positive mFo-DFc density. No refinement is used to find conformers:

  - shifted backbone stretches: for every residue all translations on a
    grid are scored by the difference density at its backbone atoms and the
    best field of shifts that changes smoothly along the chain is found by
    dynamic programming (segment_shifts);
  - for every residue backbone variants are made (as is, backrub rotations
    about the CA(i-1)-CA(i+1) axis, peptide flips about the CA(i)-CA(i+1)
    axis) and for each of them the side chain is re-grown torsion by
    torsion: all angles are scanned and those where the atoms placed by this
    torsion sit in difference density (or coincide with present atoms) are
    kept as branches. A leaf whose displaced atoms are all in difference
    density is a candidate; it is tuned against the map (residue_search);
  - candidates of different residues that claim the same density compete
    (resolve_competition);
  - the model is expanded to complete conformers and labels are arranged by
    mmtbx.building.split_into_conformers (complete_conformers);
  - copies that coincide are moved apart along the longest axis of the
    anisotropic ADP so that refinement can fit them to the data
    (diverge_by_adp).

run() does one such round. It can be applied again to its own refined
output: copies of a residue that still (nearly) coincide are searched again.
prune() removes, after refinement, conformers that have no density or
occupancy.
"""
from __future__ import absolute_import, division, print_function
import sys, math
import numpy as np
from scitbx.array_family import flex
from libtbx import group_args
import iotbx.pdb
import iotbx.phil
import mmtbx.refinement.real_space
import mmtbx.idealized_aa_residues.rotamer_manager

master_phil_str = """
  map_d_min = 0.6
    .type = float
    .help = Maps are computed at this resolution or at the resolution of \\
            the data if that is lower. Conformers of low occupancy show \\
            better in maps of full resolution
  grid_step = None
    .type = float
    .help = Map grid step (A). Default is a third of the resolution of the \\
            maps but not more than 0.25
  search_d_min = 1.0
    .type = float
    .help = Conformers are grown in a difference map of this resolution \\
            (or that of the data if it is lower): atoms placed with ideal \\
            geometry from the present backbone miss the sharp peaks of a \\
            map of very high resolution. They are then fitted to and \\
            judged by the map of full resolution
  t_grow = 0.5
    .type = float
    .help = Minimal mFo-DFc density (sigma) at the atoms placed while a \\
            side chain is grown. The final conformer has to satisfy \\
            t_low and t_mean
  t_low = 1.0
    .type = float
    .help = Minimal mFo-DFc density (sigma) at every displaced atom of a \
            new conformer
  t_mean = 3.0
    .type = float
    .help = Minimal mean mFo-DFc density (sigma) over the displaced atoms \
            of a new conformer
  min_peak_fraction = 0.10
    .type = float
    .help = Minimal mean mFo-DFc density at the displaced atoms of a new \\
            conformer as a fraction of the 2mFo-DFc density at the present \\
            atoms of the residue (both in absolute units)
  t_low_next_rounds = 0.5
    .type = float
    .help = t_low for the rounds after the first one
  t_mean_next_rounds = 2.5
    .type = float
    .help = t_mean for the rounds after the first one
  d_shared = 0.5
    .type = float
    .help = An atom this close (A) to a present atom of the residue is \
            shared with the present conformation
  angle_step = 6
    .type = int
    .help = Step of the coarse torsion angle scan (degrees)
  max_branches = 4
    .type = int
    .help = Maximal number of angles kept per torsion
  min_distinct_atoms = 2
    .type = int
    .help = The third and further conformers of a residue must differ from \
            the present and from each already accepted conformer in at \
            least this many side-chain atoms (in all of them if the side \
            chain has fewer beyond CB). One mobile atom at the end of a \
            long side chain is described by its ADP and is not split into \
            several conformers
  max_conformers = None
    .type = int
    .help = Maximal number of conformers per residue, the present one \
            included. Default: as many as the density supports. Each \
            further conformer has to put atoms into density that the \
            present and the already accepted conformers do not occupy
  backbone = True
    .type = bool
    .help = Try backrub rotations and peptide flips
  backrub_max = 30
    .type = int
    .help = Largest backrub rotation (degrees)
  backrub_step = 6
    .type = int
    .help = Step of backrub rotations (degrees)
  pivot_max = 16
    .type = int
    .help = Side chains are also grown from CB positions that differ from \
            the present one: the side chain is rotated about CA by up to \
            this angle (degrees). A conformer often has its CB a few \
            tenths of an A away, and then the density of the rest of the \
            side chain is out of reach of the present CB. 0: not done
  pivot_step = 8
    .type = int
    .help = Step of these rotations (degrees)
  segments = True
    .type = bool
    .help = Search for shifted backbone stretches
  seg_max_shift = 1.6
    .type = float
    .help = Largest shift (A) of a residue of a backbone stretch
  seg_step = 0.3
    .type = float
    .help = Step (A) of the grid of shifts
  seg_keep = 300
    .type = int
    .help = Number of best shifts of a residue kept for the search of the \\
            smooth field of shifts
  seg_level = 2.0
    .type = float
    .help = mFo-DFc density (sigma) a shifted backbone atom has to exceed \
            to count in favour of the shift
  seg_smooth = 10.
    .type = float
    .help = Penalty per A**2 for the change of shift between residues that \
            follow each other
  seg_min_score = 10.
    .type = float
    .help = Minimal sum of (density - seg_level) over the backbone atoms of \
            a shifted stretch
  tune = True
    .type = bool
    .help = Tune candidates against the map (CB pivot about CA, torsions)
  clash_distance = 2.1
    .type = float
    .help = Two non-bonded atoms of one conformer closer than this (A) clash
  sterics = True
    .type = bool
    .help = A new conformer must not have atoms of the residue too close \
            to each other (a side chain folded onto itself or onto its \
            backbone), and it must have a partner in every neighbouring \
            residue: a conformation, present or new, that it does not clash \
            with. Density alone does not tell this
  steric_overlap = 0.5
    .type = float
    .help = Two non-bonded atoms (four or more bonds apart) clash if they \
            are closer than the sum of their van der Waals radii less \
            this value (A)
  steric_polar = 2.4
    .type = float
    .help = Two N or O atoms (possible hydrogen bond or salt bridge) clash \
            if they are closer than this (A)
  same_density = 1.0
    .type = float
    .help = New atoms of two residues closer than this (A) claim the same \
            density: the better candidate is kept
  occupancy_new = 0.3
    .type = float
    .help = Starting occupancy of a new conformer
  allow_outliers = True
    .type = bool
    .help = Keep new conformers that are rotamer outliers
  complete = True
    .type = bool
    .help = Make complete conformers (every polymer atom in every conformer)
  diverge = True
    .type = bool
    .help = Move coinciding copies of an atom apart along the longest axis \
            of its anisotropic ADP
  diverge_scale = 1.0
    .type = float
    .help = Scale of the separation derived from the ADP
  diverge_max = 0.4
    .type = float
    .help = Maximal shift (A) of a copy
  diverge_min = 0.05
    .type = float
    .help = Smaller half-separations (A) are not applied
  regularize = True
    .type = bool
    .help = Regularize the geometry of the built model (restraints only) \
            before refinement: moving copies apart distorts it
  regularize_iterations = 100
    .type = int
    .help = Iterations of the geometry regularization
  prune_occ = 0.10
    .type = float
    .help = After refinement: minimal occupancy of a conformer
  prune_full_mean = 0.7
    .type = float
    .help = After refinement: minimal mean 2mFo-DFc density (sigma) at the \
            atoms that only this conformer has
  prune_full_min = -1.0
    .type = float
    .help = After refinement: minimal 2mFo-DFc density (sigma) at any atom \
            that only this conformer has
"""

def master_params():
  return iotbx.phil.parse(master_phil_str)

BACKBONE = ("N", "CA", "C", "O", "OXT")

def rotate(points, p1, p2, angles_deg):
  """Rotate points (n,3) about axis p1->p2 by angles (m,): result (m,n,3)."""
  k = p2-p1
  k = k/np.linalg.norm(k)
  v = points-p1
  a = np.radians(np.atleast_1d(np.asarray(angles_deg, dtype=float)))
  c = np.cos(a)[:, None, None]; s = np.sin(a)[:, None, None]
  kxv = np.cross(k, v)[None, :, :]
  kdv = (v @ k)[None, :, None]
  return p1+v[None, :, :]*c+kxv*s+k[None, None, :]*kdv*(1-c)

class maps(object):
  """Sigma-scaled mFo-DFc ("diff") and 2mFo-DFc ("full") maps with
  vectorized periodic trilinear interpolation. "coarse" is the mFo-DFc map
  at the resolution search_d_min (the same as "diff" if the data do not go
  beyond it)."""
  def __init__(self, fmodel, map_d_min, grid_step, log, search_d_min=None):
    from cctbx import maptbx
    uc = fmodel.xray_structure.unit_cell()
    self.frac = np.array(uc.fractionalization_matrix()).reshape(3, 3)
    self.d_min_data = fmodel.f_obs().d_min()
    d_min = max(self.d_min_data, map_d_min)
    if grid_step is None: grid_step = min(0.25, d_min/3.)
    edm = fmodel.electron_density_map()
    self.data = {}
    self.sigma = {} # of the maps before scaling: values()*sigma is e/A**3
    cg = None
    for key, mt in (("diff", "mFo-DFc"), ("full", "2mFo-DFc")):
      mc = edm.map_coefficients(map_type=mt, isotropize=True,
        fill_missing=False).resolution_filter(d_min=d_min)
      if cg is None:
        cg = maptbx.crystal_gridding(unit_cell=mc.unit_cell(),
          space_group_info=mc.space_group_info(), step=grid_step,
          symmetry_flags=maptbx.use_space_group_symmetry)
      fft_map = mc.fft_map(crystal_gridding=cg)
      self.sigma[key] = fft_map.statistics().sigma()
      fft_map.apply_sigma_scaling()
      self.data[key] = fft_map.real_map_unpadded().as_numpy_array().astype(
        np.float32)
    self.n = np.array(cg.n_real())
    # difference map of lower resolution, on the same grid
    self.data["coarse"] = self.data["diff"]
    self.sigma["coarse"] = self.sigma["diff"]
    self.two_scale = search_d_min is not None and search_d_min > d_min+0.01
    if self.two_scale:
      mc = edm.map_coefficients(map_type="mFo-DFc", isotropize=True,
        fill_missing=False).resolution_filter(d_min=search_d_min)
      fft_map = mc.fft_map(crystal_gridding=cg)
      self.sigma["coarse"] = fft_map.statistics().sigma()
      fft_map.apply_sigma_scaling()
      self.data["coarse"] = fft_map.real_map_unpadded().as_numpy_array(
        ).astype(np.float32)
    print("  maps: d_min=%.2f%s grid step=%.2f A grid=%s" % (d_min,
      (" and %.2f" % search_d_min) if self.two_scale else "", grid_step,
      str(cg.n_real())), file=log)

  def values(self, key, sites):
    """sites: (...,3) Cartesian -> (...) map values."""
    d = self.data[key]
    x = (sites @ self.frac.T)*self.n
    i0 = np.floor(x).astype(int)
    f = x-i0
    n = self.n
    i0 = i0 % n
    i1 = (i0+1) % n
    fx, fy, fz = f[..., 0], f[..., 1], f[..., 2]
    x0, y0, z0 = i0[..., 0], i0[..., 1], i0[..., 2]
    x1, y1, z1 = i1[..., 0], i1[..., 1], i1[..., 2]
    return (d[x0, y0, z0]*(1-fx)*(1-fy)*(1-fz)+d[x1, y0, z0]*fx*(1-fy)*(1-fz)+
            d[x0, y1, z0]*(1-fx)*fy*(1-fz)+d[x0, y0, z1]*(1-fx)*(1-fy)*fz+
            d[x1, y1, z0]*fx*fy*(1-fz)+d[x1, y0, z1]*fx*(1-fy)*fz+
            d[x0, y1, z1]*(1-fx)*fy*fz+d[x1, y1, z1]*fx*fy*fz)

MAX_NEW = 7 # new conformers of a residue: altloc labels A-H

# an atom that coordinates a metal ion can be as close as 1.8 A to it
METAL_RADIUS = 0.8
VDW = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "SE": 1.9, "P": 1.8}
def _vdw(elements):
  """Radii (A) and polar flags for element symbols."""
  e = [x.strip().upper() for x in elements]
  return (np.array([VDW.get(x, 1.7) for x in e]),
    np.array([x in ("N", "O") for x in e]))

def shift_grid(params):
  """Shifts (n,3) of a stretch that are tried: a grid of step seg_step
  within seg_max_shift, symmetric about zero, so that no shift is one of
  them."""
  m = params.seg_max_shift; st = params.seg_step
  n_g = int(m/st+1.e-6)
  g = st*np.arange(-n_g, n_g+1)
  T = np.array([(x, y, z) for x in g for y in g for z in g])
  return T[np.sqrt((T*T).sum(axis=1)) <= m+1.e-6]

def steric_limits(r1, p1, r2, p2, params):
  """Matrix of the shortest allowed distances for two sets of atoms."""
  lim = r1[:, None]+r2[None, :]-params.steric_overlap
  return np.where(p1[:, None] & p2[None, :], params.steric_polar, lim)

def _element_of_name(name):
  n = name.strip().upper()
  if n.startswith("SE"): return "SE"
  return n[:1]

def _sphere(n=40):
  i = np.arange(n)+0.5
  phi = np.arccos(1.-2.*i/n); th = math.pi*(1.+5**0.5)*i
  return np.stack([np.cos(th)*np.sin(phi), np.sin(th)*np.sin(phi),
    np.cos(phi)], axis=1)
SPHERE = _sphere()

class residue_search(object):
  """Candidates for new conformers of one residue (heavy atoms only).

  own: (n,3) present coordinates; names: atom names; clusters: side-chain
  torsions as (i_axis1, i_axis2, atoms_to_rotate); prev/nxt: dicts
  name->xyz of the backbone atoms of the bonded neighbours or None.
  """
  def __init__(self, names, own, clusters, prev, nxt, maps, params,
               ref=None, shift=None, shift_score=0., resname=None):
    self.names = names
    self.resname = resname
    self.own = own
    # present atoms of the residue (all its copies): "shared" is judged
    # against these
    self.ref = own if ref is None else ref
    self.maps = maps
    self.p = params
    self.clusters = clusters
    self.ix = dict((n, i) for i, n in enumerate(names))
    self.side = np.array([not n in BACKBONE for n in names])
    self.placed = []
    for k, cl in enumerate(clusters):
      nxt_set = set(clusters[k+1][2]) if k+1 < len(clusters) else set()
      self.placed.append(np.array([i for i in cl[2] if not i in nxt_set],
        dtype=int))
    self.candidates = [] # (score, mean, sites, edits)
    self._rho_own = None
    # sterics within the residue: pairs four or more bonds apart
    self.dmin = None
    if params.sterics and len(names) > 4:
      n = len(names)
      d = np.sqrt(((own[:, None, :]-own[None, :, :])**2).sum(axis=2))
      bonded = (d < 1.95) & ~np.eye(n, dtype=bool)
      topo = np.full((n, n), 99, dtype=int)
      for i in range(n):
        topo[i, i] = 0
        front = [i]; k = 0
        while front and k < 3:
          k += 1
          nxt_front = []
          for a in front:
            for b in np.where(bonded[a])[0]:
              if topo[i, b] > k: topo[i, b] = k; nxt_front.append(b)
          front = nxt_front
      r, p = _vdw([_element_of_name(x) for x in names])
      self.topo = topo
      # contacts as close as the present conformation has are allowed
      lim = np.minimum(steric_limits(r, p, r, p, params), d-0.05)
      self.dmin = np.where(topo >= 4, lim, 0.)
    # reference atoms for "shared": own atoms and neighbours' backbone
    variants = [(own, {})]
    if params.backbone and "CA" in self.ix:
      variants += self._backrubs(prev, nxt)
      variants += self._flips(nxt)
    variants += self._pivots()
    if shift is not None and self._sterics_ok(own+shift):
      # part of a shifted backbone stretch: the shifted residue is a
      # conformer whatever its side chain; the side chain is re-grown from
      # the shifted backbone and the best leaf is taken
      leaves = []
      self._grow(0, own+shift, leaves)
      if len(leaves) == 0: leaves = [own+shift]
      if self.side.any():
        if self.p.tune: leaves = [self._tune(l, "coarse") for l in leaves]
        obj = self._objective(np.array([l[self.side] for l in leaves]),
          "coarse")
        leaf = leaves[int(np.argmax(obj))]
      else: leaf = leaves[0]
      if not self._sterics_ok(leaf): leaf = own+shift
      self.candidates.append((1000.+shift_score, shift_score, leaf, {},
        None))
    for i_var, (sites, edits) in enumerate(variants):
      if i_var > 0 and not self._backbone_ok(sites): continue
      leaves = []
      self._grow(0, sites, leaves)
      if i_var == 0 and resname == "PRO":
        leaves += self._pro_pucker()
      for leaf in leaves:
        # grown in the map of lower resolution with low thresholds
        if self._evaluate(leaf, "coarse", loose=True) is None: continue
        best = None
        if not self._sterics_ok(leaf): continue
        if self.p.tune:
          tuned = self._tune(leaf, "coarse")
          if self._sterics_ok(tuned): leaf = tuned
        c = self._evaluate(leaf, "coarse")
        if c is not None: best = (c, leaf, "coarse")
        if self.p.tune:
          # fitted to the map of full resolution: the whole copy of the
          # residue can shift a little
          fitted = self._tune(leaf, "diff", translate=True)
          c = self._evaluate(fitted, "diff")
          if c is not None and self._sterics_ok(fitted):
            best = (c, fitted, "diff")
        if best is not None:
          self.candidates.append((best[0][0], best[0][1], best[1], edits,
            best[2]))

  # ---- sterics
  def _sterics_ok(self, sites):
    """No two atoms of the residue, four or more bonds apart, too close."""
    if self.dmin is None: return True
    d = np.sqrt(((sites[:, None, :]-sites[None, :, :])**2).sum(axis=2))
    return bool((d >= self.dmin).all())

  # ---- scoring
  def d_own(self, sites):
    """sites (...,3) -> (...) distance to the nearest present atom."""
    d = sites[..., None, :]-self.ref
    return np.sqrt((d*d).sum(axis=-1).min(axis=-1))

  def _evaluate(self, sites, key, loose=False):
    """Score and mean density of a conformer in the map 'key', or None if
    it is not acceptable. loose: the thresholds of growing."""
    return self._judge(self.maps.values(key,
      sites[self.d_own(sites) >= self.p.d_shared]), key, loose=loose)

  def _judge(self, v, key, loose=False):
    """The same for the density v at the atoms that are not at places
    already occupied: a conformer is what the density at these atoms
    supports, however close to the occupied places they are beyond
    d_shared."""
    if len(v) == 0: return None
    t_low = self.p.t_grow if loose else self.p.t_low
    t_mean = self.p.t_mean-1. if loose else self.p.t_mean
    if v.min() < min(t_low, self.p.t_low): return None
    # one strong peak (S, or an atom of another residue's conformer) must
    # not carry a conformer: the contribution of an atom is limited
    mean = float(np.minimum(v, 2*self.p.t_mean).mean())
    if mean < t_mean: return None
    # sigma of a difference map can be very small (little is missing): the
    # density also has to be a fraction of that of the present atoms
    if not loose and float(v.mean())*self.maps.sigma[key] < \
        self.p.min_peak_fraction*self.rho_own():
      return None
    return mean*math.sqrt(len(v)), mean

  def _pro_pucker(self):
    """The other pucker of the proline ring: CG on the other side of the
    plane of CB, CD and the middle of N-CA."""
    ix = self.ix
    if [n for n in ("N", "CA", "CB", "CG", "CD") if not n in ix]: return []
    x = self.own
    cb, cd = x[ix["CB"]], x[ix["CD"]]
    mid = 0.5*(x[ix["N"]]+x[ix["CA"]])
    normal = np.cross(cd-cb, mid-cb)
    norm = np.linalg.norm(normal)
    if norm < 1.e-6: return []
    normal = normal/norm
    sites = x.copy()
    cg = x[ix["CG"]]
    sites[ix["CG"]] = cg-2*np.dot(cg-cb, normal)*normal
    return [sites]

  def rho_own(self):
    if self._rho_own is None:
      self._rho_own = float(np.median(self.maps.values("full", self.own))
        )*self.maps.sigma["full"]
    return self._rho_own

  def _backbone_ok(self, sites):
    sel = ~self.side
    if "CB" in self.ix: sel = sel.copy(); sel[self.ix["CB"]] = True
    s = sites[sel]
    d = self.d_own(s)
    disp = d >= self.p.d_shared
    if not disp.any(): return True
    return self.maps.values("coarse", s[disp]).min() >= self.p.t_grow

  # ---- backbone variants
  def _backrubs(self, prev, nxt):
    if prev is None or nxt is None: return []
    if not "CA" in prev or not "CA" in nxt: return []
    p1, p2 = prev["CA"], nxt["CA"]
    m = self.p.backrub_max; st = self.p.backrub_step
    angles = [a for a in range(-m, m+1, st) if a != 0]
    rot = rotate(self.own, p1, p2, angles)
    result = []
    for i, a in enumerate(angles):
      pe = dict((n, rotate(prev[n][None, :], p1, p2, a)[0, 0])
        for n in ("C", "O") if n in prev)
      ne = dict((n, rotate(nxt[n][None, :], p1, p2, a)[0, 0])
        for n in ("N",) if n in nxt)
      edits = {-1: pe, 1: ne}
      result.append((rot[i], edits))
    return result

  def _pivots(self):
    """The side chain rotated about CA (two axes): other places of CB."""
    m = self.p.pivot_max; st = self.p.pivot_step
    if not m or not st or len(self.clusters) == 0: return []
    if [n for n in ("N", "CA", "C") if not n in self.ix]: return []
    side = np.where(self.side)[0]
    if len(side) == 0: return []
    x = self.own
    ca, n, c = x[self.ix["CA"]], x[self.ix["N"]], x[self.ix["C"]]
    angles = [a for a in range(-m, m+1, st) if a != 0]
    result = []
    for axis in (c-n, np.cross(n-ca, c-ca)):
      rot = rotate(x[side], ca, ca+axis, angles)
      for i in range(len(angles)):
        sites = x.copy()
        sites[side] = rot[i]
        result.append((sites, {}))
    return result

  def _flips(self, nxt):
    if nxt is None or not "CA" in nxt: return []
    if not "C" in self.ix or not "O" in self.ix: return []
    p1, p2 = self.own[self.ix["CA"]], nxt["CA"]
    step = self.p.angle_step
    angles = np.arange(30, 331, step)
    io, ic = self.ix["O"], self.ix["C"]
    pts = np.array([self.own[io], self.own[ic], nxt["N"]])
    rot = rotate(pts, p1, p2, angles) # (m,3,3)
    ref = np.concatenate([self.ref, nxt["N"][None, :]])
    d = rot[:, :, None, :]-ref[None, None, :, :]
    d = np.sqrt((d*d).sum(axis=-1).min(axis=-1)) # (m,3)
    v = self.maps.values("coarse", rot)
    ok = ((d < self.p.d_shared) | (v >= self.p.t_grow)).all(axis=1)
    ok &= (d[:, 0] >= self.p.d_shared) & (v[:, 0] >= self.p.t_mean)
    result = []
    n = len(angles)
    for i in range(n):
      if not ok[i]: continue
      if i > 0 and ok[i-1] and v[i-1, 0] > v[i, 0]: continue
      if i < n-1 and ok[i+1] and v[i+1, 0] >= v[i, 0]: continue
      sites = self.own.copy()
      sites[io] = rot[i, 0]; sites[ic] = rot[i, 1]
      result.append((sites, {1: {"N": rot[i, 2]}}))
    return result

  # ---- side chain tree
  def _scan(self, sites, k, angles):
    i1, i2, _ = self.clusters[k]
    rot = rotate(sites[self.placed[k]], sites[i1], sites[i2], angles)
    d = self.d_own(rot)
    disp = d >= self.p.d_shared
    v = self.maps.values("coarse", rot)
    ok = (~disp | (v >= self.p.t_grow)).all(axis=1)
    if self.dmin is not None:
      fixed = np.ones(len(self.names), dtype=bool)
      fixed[np.array(self.clusters[k][2], dtype=int)] = False
      if fixed.any():
        dd = rot[:, :, None, :]-sites[fixed][None, None, :, :]
        dd = np.sqrt((dd*dd).sum(axis=-1))
        ok &= (dd >= self.dmin[self.placed[k]][:, fixed][None, :, :]).all(
          axis=(1, 2))
    nd = disp.sum(axis=1)
    score = np.where(nd > 0, (v*disp).sum(axis=1)/np.maximum(nd, 1), 0.)
    return ok, score

  def _grow(self, k, sites, leaves):
    if k == len(self.clusters):
      leaves.append(sites); return
    step = self.p.angle_step
    angles = np.arange(0, 360, step)
    ok, score = self._scan(sites, k, angles)
    n = len(angles)
    peaks = []
    for i in range(n):
      if not ok[i]: continue
      im, ip = i-1, (i+1) % n
      if (not ok[im] or score[i] >= score[im]) and \
         (not ok[ip] or score[i] > score[ip]):
        fine = np.arange(angles[i]-step+1, angles[i]+step)
        ok2, s2 = self._scan(sites, k, fine)
        if ok2.any():
          j = int(np.argmax(np.where(ok2, s2, -1e9)))
          peaks.append((float(s2[j]), int(fine[j])))
    if ok[0] and not [1 for s, a in peaks if min(a % 360, 360-a % 360) < step]:
      peaks.append((float(score[0]), 0))
    if not [1 for s, a in peaks if a % 360 == 0] and ok[0]:
      # the present torsion is always a branch
      peaks.append((1.e-6, 0))
    peaks.sort(reverse=True)
    kept = []
    for s, a in peaks:
      if [1 for s_, a_ in kept
          if min(abs(a-a_) % 360, 360-abs(a-a_) % 360) < 2*step and a != 0]:
        continue
      kept.append((s, a))
    i1, i2, to_rotate = self.clusters[k]
    for s, a in kept[:self.p.max_branches]:
      new_sites = sites.copy()
      if a != 0:
        new_sites[to_rotate] = rotate(sites[to_rotate], sites[i1], sites[i2],
          a)[0]
      self._grow(k+1, new_sites, leaves)

  # ---- tuning of a candidate
  def _objective(self, sites_m, key):
    """sites_m: (m,n_side,3) -> (m,)"""
    d = self.d_own(sites_m)
    v = self.maps.values(key, sites_m)
    return np.where(d >= self.p.d_shared, v, self.p.t_low).sum(axis=1)

  _shifts = None
  def _translate(self, sites, key):
    """The best shift (up to 0.3 A) of the whole copy of the residue for
    the density at its side-chain atoms."""
    if residue_search._shifts is None:
      g = np.arange(-0.3, 0.3+1.e-6, 0.1)
      s = np.array([(x, y, z) for x in g for y in g for z in g])
      residue_search._shifts = s[(s*s).sum(axis=1) <= 0.3**2+1.e-6]
    shifts = residue_search._shifts
    obj = self._objective(sites[self.side][None, :, :]+shifts[:, None, :],
      key)
    j = int(np.argmax(obj))
    zero = int(np.argmin((shifts*shifts).sum(axis=1)))
    if obj[j] > obj[zero]+1.e-6: return sites+shifts[j]
    return sites

  def _tune(self, sites, key, translate=False):
    if not ("CA" in self.ix and "N" in self.ix and "C" in self.ix): return sites
    sites = sites.copy()
    side = np.where(self.side)[0]
    if len(side) == 0: return sites
    angles = np.arange(-20, 21, 2)
    for cycle in range(2):
      if translate: sites = self._translate(sites, key)
      ca = sites[self.ix["CA"]]
      u1 = sites[self.ix["C"]]-sites[self.ix["N"]]
      u2 = np.cross(sites[self.ix["N"]]-ca, sites[self.ix["C"]]-ca)
      dofs = [(ca, ca+u1, side), (ca, ca+u2, side)]
      for i1, i2, to_rotate in self.clusters:
        dofs.append((i1, i2, np.array(to_rotate, dtype=int)))
      for p1, p2, sel in dofs:
        if isinstance(p1, (int, np.integer)): p1, p2 = sites[p1], sites[p2]
        rot = rotate(sites[sel], p1, p2, angles) # (m,len(sel),3)
        trial = np.repeat(sites[side][None, :, :], len(angles), axis=0)
        pos = dict((j, i) for i, j in enumerate(side))
        trial[:, [pos[j] for j in sel], :] = rot
        obj = self._objective(trial, key)
        j = int(np.argmax(obj))
        if angles[j] != 0 and obj[j] > obj[len(angles)//2]+1.e-6:
          sites[sel] = rot[j]
    return sites

  def _residual(self, sites, key, peaks, r_max=2.0):
    """Density at sites that is not the tail (or a ripple) of the peaks
    of the atoms already taken. The present atoms are in Fcalc, so the
    difference map is free of them. The atoms of the conformers taken in
    this search are not: what such a peak gives at a distance is taken
    from the map as the median over the sphere of this radius about it."""
    v = self.maps.values(key, sites).copy()
    if len(peaks) == 0: return v
    for i, x in enumerate(sites):
      r = np.sqrt(((peaks-x)**2).sum(axis=1))
      tail = 0.
      for y, ry in zip(peaks[r < r_max], r[r < r_max]):
        if ry < 1.e-3: tail = max(tail, v[i]); continue
        tail = max(tail, float(np.median(
          self.maps.values(key, y+ry*SPHERE))))
      v[i] -= tail
    return v

  def _peak_sites(self, sites, step=0.15, n_steps=2):
    """Where the density (map of full resolution) is highest within
    step*n_steps (A) of each site: the peak a placed atom sits on can be
    centred a little away from the atom."""
    x = np.array(sites, dtype=float)
    if len(x) == 0: return x
    v = self.maps.values("diff", x)
    for i_step in range(n_steps):
      trial = x[:, None, :]+step*SPHERE[None, :, :]
      vt = self.maps.values("diff", trial)
      j = vt.argmax(axis=1)
      best = vt[np.arange(len(x)), j]
      move = best > v
      x[move] = trial[np.arange(len(x)), j][move]
      v = np.where(move, best, v)
    return x

  def conformers(self):
    """New conformers, best first: as many as the density supports. The
    best candidate is taken, then each next one has to pass the density
    tests with the atoms it puts where neither the present nor the already
    taken conformers have atoms."""
    chosen = []
    occupied = self.ref
    peaks = np.zeros((0, 3))
    taken = [self.ref] # sites of each conformer the next one must differ from
    n_side = int((self.side & np.array(
      [n != "CB" for n in self.names])).sum())
    n_distinct = min(self.p.min_distinct_atoms or 0, max(1, n_side))
    def distinct(a, x):
      d = a[self.side][:, None, :]-x[None, :, :]
      d = np.sqrt((d*d).sum(axis=2).min(axis=1))
      return int((d >= self.p.d_shared).sum())
    # of two fits of about the same quality the one that does not move the
    # backbone (and the neighbours with it) is taken
    # The score is capped (see _judge), so fits of strong density tie: of
    # these the one with most density at its displaced atoms (map of full
    # resolution) is taken. A badly placed fit taken first would leave the
    # density to a better fit of the same conformer, taken as one more.
    def rank(c):
      a = c[2]
      v = self.maps.values("diff", a[self.d_own(a) >= self.p.d_shared])
      return (round(c[0]*(0.9 if len(c[3]) > 0 else 1.), 3),
        float(v.mean()) if len(v) > 0 else 0.)
    for c in sorted(self.candidates, key=rank, reverse=True):
      if self.p.max_conformers is not None and \
          len(chosen) >= self.p.max_conformers-1: break
      if len(chosen) >= MAX_NEW: break
      a = c[2]
      if len(chosen) > 0:
        if c[4] is None: continue
        if min(distinct(a, x) for x in taken) < n_distinct: continue
        d = a[:, None, :]-occupied[None, :, :]
        d = np.sqrt((d*d).sum(axis=2).min(axis=1))
        if self._judge(self._residual(a[d >= self.p.d_shared], c[4], peaks),
            c[4]) is None: continue
      chosen.append(c)
      # a conformer takes the density peaks its displaced atoms sit on, not
      # only the places of the atoms: another fit of the same peaks (through
      # another backbone variant) is not one more conformer
      displaced = a[self.d_own(a) >= self.p.d_shared]
      at_peaks = self._peak_sites(displaced)
      taken.append(np.concatenate([a, at_peaks]))
      peaks = np.concatenate([peaks, displaced, at_peaks])
      occupied = np.concatenate([occupied, a, at_peaks])
    return chosen

def segment_shifts(items, maps, params, log):
  """Shifted backbone stretches.

  items: list (one chain, in order) of (id_str, backbone+CB sites (k,3),
  bonded_to_previous). For every residue all translations on a grid within
  seg_max_shift are scored by the difference density at its backbone atoms
  (no evidence for shifts below d_shared). The seg_keep best shifts of each
  residue, and all shifts below d_shared, are its states; the best field
  of shifts that changes smoothly along the chain is found by dynamic
  programming over these states.
  Returns {index: (shift (3,), score)} for residues of accepted stretches.
  """
  n = len(items)
  if n < 2: return {}
  T = shift_grid(params)
  r = np.sqrt((T*T).sum(axis=1))
  far = r >= params.d_shared
  i_near = np.where(~far)[0]
  i_far = np.where(far)[0]
  states = [] # per residue: indices into T
  scores = [] # per residue: score of each state
  for i, (id_str, x, bonded) in enumerate(items):
    if len(x) == 0:
      states.append(i_near); scores.append(np.zeros(len(i_near))); continue
    v = maps.values("coarse", x[None, :, :]+T[i_far][:, None, :])
    # one strong peak (an atom of a side-chain conformer, a water) must
    # not make a shift: the contribution of an atom is limited and most
    # atoms have to be in density
    s = (np.clip(v, -params.seg_level, 2*params.seg_level)
      -params.seg_level).sum(axis=1)
    supported = (v >= params.t_grow).sum(axis=1) >= max(1, len(x)-1)
    s = np.where(supported, s, np.minimum(s, 0.)-params.seg_level)
    keep = np.argsort(-s)[:params.seg_keep]
    states.append(np.concatenate([i_near, i_far[keep]]))
    scores.append(np.concatenate([np.zeros(len(i_near)), s[keep]]))
  best = [scores[0]]
  back = [None]
  for i in range(1, n):
    if items[i][2]:
      d = T[states[i-1]][:, None, :]-T[states[i]][None, :, :]
      tot = best[i-1][:, None]-params.seg_smooth*(d*d).sum(axis=2)
      b = np.argmax(tot, axis=0)
      back.append(b)
      best.append(tot[b, np.arange(len(states[i]))]+scores[i])
    else:
      b = int(np.argmax(best[i-1]))
      back.append(np.full(len(states[i]), b, dtype=int))
      best.append(best[i-1].max()+scores[i])
  k = int(np.argmax(best[-1]))
  path = [0]*n; S = [0.]*n
  for i in range(n-1, -1, -1):
    path[i] = int(states[i][k]); S[i] = float(scores[i][k])
    if i > 0: k = int(back[i][k])
  result = {}
  g = np.arange(-0.2, 0.2+1.e-6, 0.1)
  fine = np.array([(x, y, z) for x in g for y in g for z in g])
  i = 0
  is_far = [bool(far[path[k]]) for k in range(n)]
  while i < n:
    if not is_far[i]: i += 1; continue
    j = i
    while j < n and is_far[j] and (j == i or items[j][2]): j += 1
    score = sum(S[i:j])
    if score >= params.seg_min_score and j-i >= 2:
      print("   shifted stretch %s ... %s: %d residues, score %.1f, max shift "
        "%.1f A" % (items[i][0], items[j-1][0], j-i, score,
        max(r[path[k]] for k in range(i, j))), file=log)
      for k in range(i, j):
        # the shift is refined on a fine grid around the one found
        x = items[k][1]
        trial = T[path[k]]+fine
        v = maps.values("coarse", x[None, :, :]+trial[:, None, :])
        s = np.clip(v, -params.seg_level, None).sum(axis=1)
        result[k] = (trial[int(np.argmax(s))], S[k])
      # tapering neighbours move too (no density evidence of their own)
      # (only those bonded to the stretch: the shift of a residue across a
      # chain break is not related to that of the stretch)
      for k, bonded in ((i-1, items[i][2]), (j, j < n and items[j][2])):
        if bonded and 0 <= k < n and not k in result and \
            r[path[k]] >= 0.15 and len(items[k][1]) > 0:
          result[k] = (T[path[k]], 0.)
    i = j
  return result

def _bonded(rg1, rg2):
  c = [a for a in rg1.atoms() if a.name.strip() == "C"]
  n = [a for a in rg2.atoms() if a.name.strip() == "N"]
  if len(c) == 0 or len(n) == 0: return False
  return c[0].distance(n[0]) < 1.7

_SEARCH = None # (jobs, maps, params) for the processes forked by easy_mp

def _search_job(i):
  jobs, maps, params = _SEARCH
  j = jobs[i]
  return residue_search(j.names, j.own, j.clusters, j.prev, j.nxt, maps,
    params, ref=j.ref, shift=j.shift, shift_score=j.shift_score,
    resname=j.resname).conformers()

def _run_searches(jobs, maps, params, nproc):
  """Conformers for each job. Residues are independent of each other, so
  with nproc > 1 they are distributed over processes."""
  global _SEARCH
  _SEARCH = (jobs, maps, params)
  try:
    if nproc is not None and nproc > 1 and len(jobs) >= 2*nproc:
      from libtbx import easy_mp
      # no process pool here (platform, start method): one process
      if easy_mp.multiprocessing_Pool is not object:
        return easy_mp.pool_map(processes=nproc, fixed_func=_search_job,
          args=list(range(len(jobs))),
          chunksize=max(1, len(jobs)//(8*nproc)))
    return [_search_job(i) for i in range(len(jobs))]
  finally:
    _SEARCH = None

def find_conformers(hierarchy, mon_lib_srv, maps, params, log, nproc=1):
  get_class = iotbx.pdb.common_residue_names_get_class
  rotamer_evaluator = None
  if not params.allow_outliers:
    rotamer_evaluator = mmtbx.idealized_aa_residues.rotamer_manager.load(
      rotamers="favored_allowed").rotamer_evaluator
  found = []
  jobs = []
  for model in hierarchy.models()[:1]:
    for i_chain, chain in enumerate(model.chains()):
      rgs = list(chain.residue_groups())
      def backbone_of(rg):
        return dict((a.name.strip(), np.array(a.xyz))
          for a in rg.conformers()[0].residues()[0].atoms()
          if a.name.strip() in BACKBONE)
      shifts = {}
      if params.segments:
        items = []
        for i_rg, rg in enumerate(rgs):
          x = []
          if len(rg.atom_groups()) == 1 and \
              get_class(rg.atom_groups()[0].resname) == "common_amino_acid":
            x = [a.xyz for a in rg.atoms()
              if a.name.strip() in ("N", "CA", "C", "O", "CB")]
          items.append(("%s%s" % (rg.atom_groups()[0].resname, rg.resid()),
            np.array(x), i_rg > 0 and _bonded(rgs[i_rg-1], rg)))
        shifts = segment_shifts(items, maps, params, log)
      for i_rg, rg in enumerate(rgs):
        ags = rg.atom_groups()
        ag = ags[0]
        if get_class(ag.resname) != "common_amino_acid": continue
        if len(rg.conformers()[0].residues()) != 1: continue
        residue = rg.conformers()[0].residues()[0]
        atoms = residue.atoms()
        ref = None
        if len(ags) == 1:
          if min(atoms.extract_occ()) < 0.99: continue
        else:
          # complete copies that (nearly) coincide: the last one can be
          # replaced by a new conformer
          if [1 for g in ags if not g.altloc.strip()]: continue
          nm = [a.name for a in ags[0].atoms()]
          if [1 for g in ags[1:] if [a.name for a in g.atoms()] != nm]:
            continue
          x0 = np.array([a.xyz for a in ags[0].atoms()])
          xs = [np.array([a.xyz for a in g.atoms()]) for g in ags]
          if max(np.sqrt(((x-x0)**2).sum(axis=1)).max() for x in xs) >= \
              params.d_shared: continue
          ref = np.concatenate(xs)
        clusters = []
        if not ag.resname in ("GLY", "ALA", "PRO"):
          try:
            cls = mmtbx.refinement.real_space.aa_residue_axes_and_clusters(
              residue=residue, mon_lib_srv=mon_lib_srv,
              backbone_sample=False).clusters
            clusters = [(int(c.axis[0]), int(c.axis[1]),
              [int(i) for i in c.atoms_to_rotate]) for c in cls]
          except Exception:
            clusters = []
        prev = nxt = None
        if i_rg > 0 and _bonded(rgs[i_rg-1], rg):
          prev = backbone_of(rgs[i_rg-1])
        if i_rg+1 < len(rgs) and _bonded(rg, rgs[i_rg+1]):
          nxt = backbone_of(rgs[i_rg+1])
        if prev is not None and not "CA" in prev: prev = None
        if nxt is not None and not ("CA" in nxt and "N" in nxt): nxt = None
        names = [a.name.strip() for a in atoms]
        own = np.array([a.xyz for a in atoms])
        sh = shifts.get(i_rg, (None, 0.))
        jobs.append(group_args(names=names, own=own, clusters=clusters,
          prev=prev, nxt=nxt, ref=ref, shift=sh[0], shift_score=sh[1],
          resname=ag.resname, n_states=len(ags), i_chain=i_chain, i_rg=i_rg,
          residue=residue, chain_id=chain.id, resseq=rg.resseq_as_int(),
          resid=rg.resid(),
          id_str="%s %s%s" % (chain.id, ag.resname, rg.resid())))
  # hierarchy objects stay in this process
  light = [group_args(names=j.names, own=j.own, clusters=j.clusters,
    prev=j.prev, nxt=j.nxt, ref=j.ref, shift=j.shift,
    shift_score=j.shift_score, resname=j.resname) for j in jobs]
  results = _run_searches(light, maps, params, nproc)
  for j, confs in zip(jobs, results):
    if j.n_states > 1: confs = confs[:j.n_states-1]
    if rotamer_evaluator is not None:
      atoms = j.residue.atoms()
      keep = []
      for c in confs:
        atoms.set_xyz(flex.vec3_double(c[2].tolist()))
        if rotamer_evaluator.evaluate_residue(j.residue) != "OUTLIER":
          keep.append(c)
      atoms.set_xyz(flex.vec3_double(j.own.tolist()))
      confs = keep
    if len(confs) == 0: continue
    found.append(group_args(i_chain=j.i_chain, i_rg=j.i_rg, names=j.names,
      own=j.own, ref=j.own if j.ref is None else j.ref, id_str=j.id_str,
      chain_id=j.chain_id, resseq=j.resseq, resid=j.resid,
      conformers=confs))
  print("  residues searched: %d, with candidates: %d" % (len(jobs),
    len(found)), file=log)
  return found

def resolve_competition(found, params, log):
  """New atoms of different residues in the same density: best one wins."""
  items = []
  for f in found:
    for c in f.conformers:
      d = np.sqrt(((c[2][:, None, :]-f.ref[None, :, :])**2).sum(axis=2)
        ).min(axis=1)
      items.append((c[0], f, c, c[2][d >= params.d_shared]))
  items.sort(key=lambda x: x[0], reverse=True)
  accepted = []
  n_rej = 0
  for score, f, c, new in items:
    ok = True
    for _, f2, _, new2 in accepted:
      if f2 is f or len(new) == 0 or len(new2) == 0: continue
      d2 = ((new[:, None, :]-new2[None, :, :])**2).sum(axis=2)
      if d2.min() < params.same_density**2: ok = False; break
    if ok: accepted.append((score, f, c, new))
    else: n_rej += 1
  keep = {}
  for score, f, c, new in accepted: keep.setdefault(id(f), []).append(c)
  result = []
  for f in found:
    if id(f) in keep:
      f.conformers = keep[id(f)]; result.append(f)
  print("  candidates rejected (density taken by a better one): %d" % n_rej,
    file=log)
  return result

def resolve_sterics(found, hierarchy, params, log):
  """A new conformer is kept if in every other residue (or ligand) it
  comes close to there is a conformation it does not clash with: a present
  one or a new one that is kept. The others are left out, the weakest
  first. Water is not looked at: it is updated in refinement."""
  if not params.sterics or len(found) == 0: return found
  from iotbx.pdb import water_altlocs
  get_class = iotbx.pdb.common_residue_names_get_class
  # present atoms: per residue group, per conformation
  groups = [] # dict(key, xyz{altloc: (n,3)}, r, p, names per altloc)
  key_index = {}
  for i_chain, chain in enumerate(hierarchy.models()[0].chains()):
    for i_rg, rg in enumerate(chain.residue_groups()):
      ags = rg.atom_groups()
      if get_class(ags[0].resname) == "common_water": continue
      def judged(a):
        return a.element.strip().upper() not in ("H", "D")
      blank = [a for g in ags if not g.altloc.strip() for a in g.atoms()
        if judged(a)]
      alts = [g for g in ags if g.altloc.strip()]
      confs = []
      if len(alts) == 0:
        # atoms of partial occupancy and one position: alternates encoded
        # by occupancy, they do not block
        confs.append([a for a in blank if a.occ >= 0.9])
      else:
        for g in alts:
          confs.append(blank+[a for a in g.atoms() if judged(a)])
      confs = [c for c in confs if len(c) > 0]
      if len(confs) == 0: continue
      item = group_args(i_chain=i_chain, i_rg=i_rg, confs=[], new=[],
        id_str="%s %s %s" % (chain.id, ags[0].resname, rg.resid()))
      for c in confs:
        r, p = _vdw([a.element for a in c])
        # atoms coordinate a metal ion: it is a contact only if much closer
        for i, a in enumerate(c):
          if water_altlocs.is_metal(a): r[i] = METAL_RADIUS
        item.confs.append((np.array([a.xyz for a in c]), r, p,
          [a.name.strip() for a in c]))
      xyz = np.concatenate([c[0] for c in item.confs])
      item.center = xyz.mean(axis=0)
      item.radius = float(np.sqrt(((xyz-item.center)**2).sum(axis=1)).max())
      key_index[(i_chain, i_rg)] = len(groups)
      groups.append(item)
  centers = np.array([g.center for g in groups])
  radii = np.array([g.radius for g in groups])
  # separation in bonds across the peptide link, by atom name
  def link_sep(names_a, names_b, a_is_first):
    """(na,nb) bonds between atoms of residue a and of the bonded residue
    b. Lower bounds are enough: only 'four or more' matters."""
    first, second = (names_a, names_b) if a_is_first else (names_b, names_a)
    s1 = np.array([{"C": 0, "O": 1, "CA": 1, "OXT": 1}.get(n, 2 if n in
      ("N", "CB") else 3) for n in first])
    s2 = np.array([{"N": 0, "CA": 1, "CD": 1}.get(n, 2 if n in ("C", "CB",
      "CG") else 3) for n in second])
    m = s1[:, None]+1+s2[None, :]
    return m if a_is_first else m.T
  def clash(x1, r1, p1, n1, x2, r2, p2, n2, link):
    """link: None, or True if residue 1 precedes residue 2 (bonded), False
    if it follows it."""
    if len(x1) == 0 or len(x2) == 0: return False
    d = np.sqrt(((x1[:, None, :]-x2[None, :, :])**2).sum(axis=2))
    bad = d < steric_limits(r1, p1, r2, p2, params)
    if link is not None: bad &= link_sep(n1, n2, link) >= 4
    return bool(bad.any())
  # new conformers
  items = []
  for f in found:
    gi = key_index.get((f.i_chain, f.i_rg))
    r, p = _vdw([_element_of_name(n) for n in f.names])
    for c in f.conformers:
      d = np.sqrt(((c[2][:, None, :]-f.ref[None, :, :])**2).sum(axis=2)
        ).min(axis=1)
      sel = d >= params.d_shared
      it = group_args(f=f, c=c, gi=gi, x=c[2], r=r, p=p, names=list(f.names),
        sel=sel, alive=True, score=c[0])
      items.append(it)
      if gi is not None: groups[gi].new.append(it)
  def linked(f, g):
    if f.i_chain != g.i_chain: return None
    if g.i_rg == f.i_rg+1: return True
    if g.i_rg == f.i_rg-1: return False
    return None
  _bonded_cache = {}
  def bonded_groups(i, j):
    """Residues joined by a covalent bond other than the peptide bond
    (disulfide, link to a ligand): their atoms are not judged as
    non-bonded."""
    k = (min(i, j), max(i, j))
    if not k in _bonded_cache:
      result = False
      for xa in [c[0] for c in groups[i].confs]:
        for xb in [c[0] for c in groups[j].confs]:
          d2 = ((xa[:, None, :]-xb[None, :, :])**2).sum(axis=2)
          if d2.min() < 2.25**2: result = True
      _bonded_cache[k] = result
    return _bonded_cache[k]
  def partners_missing(it):
    """Residues in which the conformer has no partner."""
    if not it.sel.any(): return []
    x = it.x[it.sel]; r = it.r[it.sel]; p = it.p[it.sel]
    nm = [n for n, s in zip(it.names, it.sel) if s]
    c0 = x.mean(axis=0)
    reach = float(np.sqrt(((x-c0)**2).sum(axis=1)).max())+4.
    near = np.where(np.sqrt(((centers-c0)**2).sum(axis=1)) < radii+reach)[0]
    result = []
    for j in near:
      if j == it.gi: continue
      g = groups[j]
      link = linked(it.f, g)
      # backbone atoms moved together with the neighbour are not judged
      if link is not None and len(it.c[3]) > 0: continue
      if link is None and it.gi is not None and bonded_groups(it.gi, j):
        continue
      ok = False
      for xc, rc, pc, nc in g.confs:
        if not clash(x, r, p, nm, xc, rc, pc, nc, link): ok = True; break
      if not ok:
        for other in g.new:
          if other.alive and not clash(x, r, p, nm, other.x, other.r,
              other.p, other.names, link): ok = True; break
      if not ok: result.append(j)
    return result
  n_out = 0
  while True:
    bad = [it for it in items if it.alive and len(partners_missing(it)) > 0]
    if len(bad) == 0: break
    worst = min(bad, key=lambda it: it.score)
    worst.alive = False
    n_out += 1
    print("   left out (clashes with every conformation of a neighbour): %s"
      " (neighbour: %s)" % (worst.f.id_str, ", ".join(groups[j].id_str
      for j in partners_missing(worst))), file=log)
  result = []
  for f in found:
    f.conformers = [it.c for it in items if it.f is f and it.alive]
    if len(f.conformers) > 0: result.append(f)
  print("  candidates left out for clashes with neighbours: %d" % n_out,
    file=log)
  return result

def apply_conformers(found, hierarchy, params, labels="ABCDEFGH"):
  """Edit the hierarchy in place: residues with new conformers get atom
  groups A, B, .... H of these residues are removed. The hierarchy is the
  one that was searched or a copy of it."""
  all_rgs = [list(chain.residue_groups())
    for chain in hierarchy.models()[0].chains()]
  def strip_h(ag):
    for a in ag.atoms():
      if a.element.strip().upper() in ("H", "D"): ag.remove_atom(a)
  def split(rg, n_new):
    ags = rg.atom_groups()
    # An atom that is not fully occupied (zero occupancy, an alternate
    # encoded by occupancy) keeps its share of the occupancy of its copy
    def share(a, top): return 1. if a.occ >= 0.99*top else a.occ/top
    if len(ags) > 1:
      # complete copies exist: the last n_new get the new conformers
      for g in ags: strip_h(g)
      q = min(params.occupancy_new, 1./len(ags))
      rest = (1.-q*n_new)/(len(ags)-n_new)
      for i, g in enumerate(ags):
        occ = q if i >= len(ags)-n_new else rest
        top = max([a.occ for a in g.atoms()])
        for a in g.atoms():
          # a copy of zero occupancy has no shares to keep
          if top > 0: a.occ = occ*share(a, top)
          else: a.occ = occ
      return q
    ag = ags[0]
    strip_h(ag)
    q = min(params.occupancy_new, 1./(n_new+1))
    ag.altloc = labels[0]
    for i in range(n_new):
      ag2 = ag.detached_copy()
      ag2.altloc = labels[i+1]
      for a in ag2.atoms(): a.occ = q*share(a, 1.)
      rg.append_atom_group(ag2)
    for a in ag.atoms(): a.occ = (1.-q*n_new)*share(a, 1.)
    return q
  neighbour_edits = []
  for f in found:
    rgs = all_rgs[f.i_chain]
    rg = rgs[f.i_rg]
    q = split(rg, len(f.conformers))
    ags = rg.atom_groups()
    n_new = len(f.conformers)
    for i, c in enumerate(f.conformers):
      sites = dict(zip(f.names, c[2]))
      ag = ags[len(ags)-n_new+i]
      for a in ag.atoms():
        xyz = sites[a.name.strip()]
        # an atom that the conformer moves is there with the conformer,
        # whatever share of the occupancy it had where it was
        if a.occ < q and np.linalg.norm(xyz-np.array(a.xyz)) >= \
            params.d_shared: a.occ = q
        a.xyz = tuple(xyz)
      for shift, edit in c[3].items():
        j = f.i_rg+shift
        if 0 <= j < len(rgs) and len(edit) > 0:
          neighbour_edits.append((rgs[j], ag.altloc, edit))
  # a move of a backbone atom of a neighbour belongs to the conformer that
  # needs it: it goes to the neighbour's atom group with the same label
  n_copies = {} # for a neighbour with one conformation: copies to make
  for rg, altloc, edit in neighbour_edits:
    if len(rg.atom_groups()) == 1 and altloc in labels[1:]:
      k = rg.memory_id()
      n_copies[k] = (rg, max(n_copies.get(k, (rg, 0))[1],
        labels.index(altloc)))
  for rg, n in n_copies.values(): split(rg, n)
  for rg, altloc, edit in neighbour_edits:
    ags = rg.atom_groups()
    target = [g for g in ags[1:] if g.altloc == altloc]
    if len(target) == 0: continue
    ref = dict((a.name.strip(), a.xyz) for a in ags[0].atoms())
    for a in target[0].atoms():
      n = a.name.strip()
      if n in edit and n in ref and np.linalg.norm(np.array(a.xyz)-
          np.array(ref[n])) < params.d_shared: a.xyz = tuple(edit[n])

def label_waters(hierarchy, crystal_symmetry, log):
  """Waters that clash with a conformer they are present together with get
  the label of another conformer or are removed: the check that water
  picking does (mmtbx.solvent.ordered_solvent.fix_water_altlocs). Returns
  the hierarchy to use."""
  import mmtbx.model
  from libtbx.utils import null_out
  from mmtbx.solvent import ordered_solvent
  m = mmtbx.model.manager(model_input=None, pdb_hierarchy=hierarchy,
    crystal_symmetry=crystal_symmetry, log=null_out())
  r = ordered_solvent.fix_water_altlocs(model=m)
  print("  waters that clash with a conformer: %d relabelled, %d removed" % (
    r.n_relabelled, r.n_removed), file=log)
  if r.n_removed > 0: m = m.select(r.selection)
  return m.get_hierarchy()

def complete_conformers(hierarchy, model, log, nproc=1, clash_distance=2.1):
  """Complete conformers via split_into_conformers; waters are put back.
  Raises Sorry if split_into_conformers cannot make them."""
  import mmtbx.model
  from mmtbx.building import split_into_conformers
  asc = hierarchy.atom_selection_cache()
  waters = hierarchy.select(asc.selection("water"))
  m = mmtbx.model.manager(model_input=None, pdb_hierarchy=hierarchy,
    crystal_symmetry=model.crystal_symmetry(),
    restraint_objects=model.get_restraint_objects(), log=None)
  # the input model can have alternates that are encoded by occupancy only
  # (one position, partial occupancy): no reason to stop
  result = split_into_conformers.run(model=m,
    clash_distance=clash_distance, nproc=nproc, log=None,
    stop_on_unlabelled_alternates=False)
  r = result.report
  # nothing to do (only water has labels): the result is the input, with
  # its waters
  if r.nothing_done: return hierarchy
  h = result.hierarchy.deep_copy()
  print("  split_into_conformers: labels %s, moves %s, clash permutations %s, "
    "clashes left %d" % ("".join(r.labels), str(r.n_moves),
    str(r.n_clash_permutations), len(r.clashes)), file=log)
  if waters.atoms_size() > 0:
    n = _follow_labels(waters, hierarchy, h)
    if n > 0:
      print("  waters that follow the new label of their conformer: %d" % n,
        file=log)
    for chain in waters.only_model().chains():
      h.only_model().append_chain(chain.detached_copy())
  return h

def _follow_labels(waters, before, after, radius=5., together=2.2):
  """Labels of conformers can be exchanged when complete conformers are
  made. A water with a label gets the label that the nearest atom of its
  conformer (within radius) has now; if there is none, the label that most
  atoms of its conformer have now. The positions of one water (atom groups
  of one residue, or waters stored as separate residues that have
  different labels and are closer than together) are alternatives of each
  other and do not share a label: the position nearest to its conformer
  takes its label first, a position that would get the same one takes a
  label of this water that is left. waters is changed
  in place; before and after: the model without and with complete
  conformers (atoms are at the same places). Returns the number of water
  positions with a new label."""
  def labels_by_site(hierarchy):
    result = {}
    for chain in hierarchy.only_model().chains():
      for rg in chain.residue_groups():
        for ag in rg.atom_groups():
          if not ag.altloc.strip() or ag.resname in ("HOH", "DOD"): continue
          for a in ag.atoms():
            key = (chain.id, rg.resid(), a.name,
              tuple([round(v, 2) for v in a.xyz]))
            result.setdefault(key, set()).add(ag.altloc)
    return result
  old, new = labels_by_site(before), labels_by_site(after)
  # atoms that tell: one label before and one label now
  keys = [k for k in old if len(old[k]) == 1 and len(new.get(k, ())) == 1]
  if len(keys) == 0: return 0
  xyz = np.array([k[3] for k in keys])
  l_old = np.array([list(old[k])[0] for k in keys])
  l_new = np.array([list(new[k])[0] for k in keys])
  def most_common(labels):
    values, counts = np.unique(labels, return_counts=True)
    return str(values[int(np.argmax(counts))])
  def site(ag):
    return np.array([a.xyz for a in ag.atoms()
      if a.element.strip().upper() not in ("H", "D")] or
      [a.xyz for a in ag.atoms()])[0]
  # Positions that are alternates of each other: those of one residue, and
  # those of waters stored as separate residues that have different labels
  # and are too close to be present together (closer than water picking
  # lets two waters be, mmtbx.solvent.ordered_solvent)
  groups = [[ag for ag in rg.atom_groups() if ag.altloc.strip()]
    for rg in waters.residue_groups()]
  groups = [g for g in groups if len(g) > 0]
  owner = [i for i, g in enumerate(groups) for ag in g]
  x_all = np.array([site(ag) for g in groups for ag in g])
  if len(owner) > 1:
    for i, j in pairs_within(x_all, together):
      a, b = owner[i], owner[j]
      if a == b: continue
      labels = [ag.altloc for ag in groups[a]+groups[b]]
      if len(set(labels)) < len(labels): continue
      groups[a].extend(groups[b])
      groups[b] = []
      owner = [a if o == b else o for o in owner]
  n_changed = 0
  for group in groups:
    # per position: distance to the atom that tells, atom group, label
    wanted = []
    for ag in group:
      same = l_old == ag.altloc
      if not same.any():
        wanted.append((np.inf, ag, ag.altloc))
        continue
      d = np.where(same, np.sqrt(((xyz-site(ag))**2).sum(axis=1)), np.inf)
      i_min = int(np.argmin(d))
      label = str(l_new[i_min]) if d[i_min] <= radius else most_common(
        l_new[same])
      wanted.append((float(d[i_min]), ag, label))
    wanted.sort(key=lambda w: w[0])
    left = sorted([ag.altloc for d_min, ag, label in wanted])
    taken = []
    for d_min, ag, label in wanted:
      if label in taken:
        label = [l for l in left if l not in taken][0]
      taken.append(label)
      if label != ag.altloc:
        ag.altloc = label
        n_changed += 1
  return n_changed

def pairs_within(x, cutoff):
  """Pairs (i,j), i<j, of points x (n,3) closer than cutoff (sweep along the
  first coordinate)."""
  order = np.argsort(x[:, 0])
  xs = x[order]
  result = []
  n = len(xs)
  start = 0
  for i in range(n):
    while xs[i, 0]-xs[start, 0] > cutoff: start += 1
    if i > start:
      d2 = ((xs[start:i]-xs[i])**2).sum(axis=1)
      for j in np.where(d2 < cutoff*cutoff)[0]:
        a, b = int(order[start+j]), int(order[i])
        result.append((min(a, b), max(a, b)))
  return result

def diverge_signs(x, sep, differ, delta, axis, cutoff=4.0, bond=1.95):
  """Directions (+1 or -1 along axis) in which coincident copies are moved
  apart, chosen so that the two conformers stay untangled: neighbouring atoms
  of one conformer move the same way, and atoms next to copies that already
  differ follow them. This is the maximum of
    sum_ij w_ij (u_i.u_j) + sum_i w_ij (u_i.sep_j),  u_i = sign_i*delta_i*axis_i,
  over the signs; w is 1 for bonded atoms and falls off quickly with distance,
  so covalent neighbours dominate and non-bonded ones decide what is left.
  Strongest couplings are satisfied first (spanning forest), then single
  signs are changed while that improves the sum."""
  n = len(delta)
  sign = np.ones(n)
  J = [dict() for i in range(n)]
  h = np.zeros(n)
  edges = []
  for i, j in pairs_within(x, cutoff):
    d = math.sqrt(((x[i]-x[j])**2).sum())
    w = 1. if d < bond else (bond/d)**6
    if delta[i] > 0 and delta[j] > 0:
      c = w*delta[i]*delta[j]*float(np.dot(axis[i], axis[j]))
      if c == 0: continue
      J[i][j] = c; J[j][i] = c
      edges.append((abs(c), i, j))
    elif delta[i] > 0 and differ[j]:
      h[i] += 0.5*w*delta[i]*float(np.dot(axis[i], sep[j]))
    elif delta[j] > 0 and differ[i]:
      h[j] += 0.5*w*delta[j]*float(np.dot(axis[j], sep[i]))
  # spanning forest, strongest couplings first: parent and sign relative to it
  parent = list(range(n)); rel = [1.]*n
  def find(i):
    path = []
    while parent[i] != i:
      path.append(i); i = parent[i]
    s = 1.
    for k in reversed(path):
      s *= rel[k]; rel[k] = s; parent[k] = i
    return i
  edges.sort(reverse=True)
  for c, i, j in edges:
    ri, rj = find(i), find(j)
    if ri == rj: continue
    want = 1. if J[i][j] > 0 else -1.
    parent[ri] = rj; rel[ri] = want*rel[i]*rel[j]
  total = {}
  for i in range(n):
    if delta[i] == 0: continue
    r = find(i)
    sign[i] = rel[i] if i != r else 1.
    total[r] = total.get(r, 0.)+h[i]*sign[i]
  for i in range(n):
    if delta[i] > 0 and total[find(i)] < 0: sign[i] = -sign[i]
  for sweep in range(50):
    n_flip = 0
    for i in range(n):
      if delta[i] == 0: continue
      f = h[i]+sum(c*sign[j] for j, c in J[i].items())
      if f*sign[i] < 0: sign[i] = -sign[i]; n_flip += 1
    if n_flip == 0: break
  return sign

def diverge_by_adp(hierarchy, params, log):
  """Coincident copies of an atom (complete conformers made by copying) are
  moved apart along the longest axis of its anisotropic ADP, and the ADP is
  shortened along this axis so that mean position and second moments are
  kept. Signs are chosen so that bonded atoms of one conformer move the
  same way, starting from atoms next to conformers that already differ."""
  from mmtbx.building import split_into_conformers
  atoms = hierarchy.atoms()
  # copies: key (chain, resid, name) -> {altloc: atom}
  sites = {}
  for chain in hierarchy.chains():
    for rg in chain.residue_groups():
      # the residues that complete conformers have copies of (polymer):
      # copies of ligands, ions and waters stay
      if not split_into_conformers._is_polymer(rg): continue
      for ag in rg.atom_groups():
        if not ag.altloc.strip(): continue
        for a in ag.atoms():
          sites.setdefault((chain.id, rg.resid(), a.name), {})[ag.altloc] = a
  keys = [k for k, v in sites.items() if len(v) >= 2]
  if len(keys) == 0: return
  labels = sorted(set(l for k in keys for l in sites[k]))
  la, lb = labels[0], labels[1]
  keys = [k for k in keys if la in sites[k] and lb in sites[k]]
  xa = np.array([sites[k][la].xyz for k in keys])
  xb = np.array([sites[k][lb].xyz for k in keys])
  sep = xa-xb
  differ = np.sqrt((sep*sep).sum(axis=1)) > 0.02
  n = len(keys)
  delta = np.zeros(n); axis = np.zeros((n, 3))
  for i, k in enumerate(keys):
    if differ[i]: continue
    u = sites[k][la].uij
    if u[0] < 0: continue # isotropic
    m = np.array([[u[0], u[3], u[4]], [u[3], u[1], u[5]], [u[4], u[5], u[2]]])
    w, v = np.linalg.eigh(m)
    d2 = w[2]-0.5*(w[0]+w[1])
    if d2 <= 0: continue
    d = min(params.diverge_scale*math.sqrt(d2), params.diverge_max)
    # the copy with the smaller occupancy moves more (see below): it is not
    # moved by more than diverge_max
    qa = max(sites[k][la].occ, 0.05); qb = max(sites[k][lb].occ, 0.05)
    d = min(d, params.diverge_max*math.sqrt(min(qa, qb)/max(qa, qb)))
    if d < params.diverge_min: continue
    delta[i] = d; axis[i] = v[:, 2]
  sign = diverge_signs(xa, sep, differ, delta, axis)
  n_moved = 0
  for i, k in enumerate(keys):
    if delta[i] == 0: continue
    a, b = sites[k][la], sites[k][lb]
    qa, qb = max(a.occ, 0.05), max(b.occ, 0.05)
    e = axis[i]*sign[i]
    x = np.array(a.xyz)
    a.xyz = tuple(x+e*delta[i]*math.sqrt(qb/qa))
    b.xyz = tuple(x-e*delta[i]*math.sqrt(qa/qb))
    frac = (qa+qb) # third copy, if any, stays
    d2 = delta[i]**2*frac
    for at in sites[k].values():
      u = at.uij
      if u[0] < 0: continue # isotropic
      m = np.array([[u[0], u[3], u[4]], [u[3], u[1], u[5]], [u[4], u[5], u[2]]])
      # the copies can have different ADP and the separation can be larger
      # than what this ADP has along the axis: the smallest eigenvalue is
      # not made smaller than half of what it was
      w = np.linalg.eigvalsh(m)
      if w[0] <= 0: continue
      e = axis[i]
      t_max = 1./float(e.dot(np.linalg.solve(m-0.5*w[0]*np.eye(3), e)))
      m = m-min(d2, t_max)*np.outer(e, e)
      at.uij = (m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 2])
      at.b = float(np.trace(m))/3.*8*math.pi**2
    n_moved += 1
  print("  atoms with coincident copies moved apart along ADP: %d of %d, "
    "mean half-separation %.2f A" % (n_moved, int((~differ).sum()),
    delta[delta > 0].mean() if n_moved else 0), file=log)

def prune(hierarchy, maps, params, log):
  """After refinement: a conformer of a protein residue whose own atoms (those
  0.5 A or more from the atoms of the other conformers) have low occupancy
  or no density is replaced by a copy of the best conformer of the residue
  (coordinates and ADP; occupancies are kept)."""
  n_checked = n_pruned = 0
  get_class = iotbx.pdb.common_residue_names_get_class
  for rg in hierarchy.residue_groups():
    ags = [ag for ag in rg.atom_groups() if ag.altloc.strip()]
    if len(ags) < 2: continue
    if get_class(ags[0].resname) != "common_amino_acid": continue
    heavy = lambda g: [a for a in g.atoms()
      if a.element.strip().upper() not in ("H", "D")]
    bad = []
    for ag in ags:
      atoms = heavy(ag)
      others = np.array([a.xyz for g in ags if g.altloc != ag.altloc
        for a in heavy(g)])
      x = np.array([a.xyz for a in atoms])
      if len(x) == 0 or len(others) == 0: continue
      d = np.sqrt(((x[:, None, :]-others[None, :, :])**2).sum(axis=2)
        ).min(axis=1)
      sel = d >= params.d_shared
      if not sel.any(): continue
      n_checked += 1
      full = maps.values("full", x[sel])
      occ = np.array([a.occ for a in atoms])[sel].mean()
      if occ < params.prune_occ or full.mean() < params.prune_full_mean or \
          full.min() < params.prune_full_min:
        bad.append((ag, occ, float(full.mean()), float(full.min())))
    if len(bad) == 0: continue
    bad_ids = set(g.altloc for g, _, _, _ in bad)
    good = [g for g in ags if not g.altloc in bad_ids]
    if len(good) == 0:
      # keep the best of the bad ones
      best = max(bad, key=lambda b: b[1])
      bad = [b for b in bad if b is not best]; good = [best[0]]
    src = max(good, key=lambda g: g.atoms()[0].occ)
    ref = dict((a.name, a) for a in src.atoms())
    for ag, occ, fmean, fmin in bad:
      print("   pruned %s%s %s: occ %.2f, 2mFo-DFc mean %.2f min %.2f" % (
        ag.resname, rg.resid(), ag.altloc, occ, fmean, fmin), file=log)
      for a in ag.atoms():
        r = ref.get(a.name)
        if r is None: continue
        a.xyz = r.xyz; a.b = r.b; a.uij = r.uij
      n_pruned += 1
  print("  conformers checked: %d, pruned: %d" % (n_checked, n_pruned),
    file=log)
  return n_pruned

def _no_h(hierarchy):
  """Without H, except H of water: adding H to the built model does not
  bring those back."""
  asc = hierarchy.atom_selection_cache()
  return hierarchy.select(~asc.selection(
    "(element H or element D) and not water"))

def run(model, fmodel, params, log=None, later_round=False, last_round=True,
        nproc=1):
  """One round of building. model: mmtbx.model.manager (not changed);
  fmodel: mmtbx.f_model.manager of this model with scales up to date;
  params: extracted master_phil_str scope; later_round: use the thresholds
  of the rounds after the first one; last_round: if False complete
  conformers are not made, so that the residues that still have one
  conformation can be searched again after refinement; nproc: number of
  processes for the search and for split_into_conformers.

  Returns group_args: hierarchy (no H; H are to be added again), n_new
  (number of residues that got a new conformer).
  """
  if log is None: log = sys.stdout
  import copy
  params = copy.copy(params)
  if later_round:
    params.t_low = params.t_low_next_rounds
    params.t_mean = params.t_mean_next_rounds
  m = maps(fmodel, params.map_d_min, params.grid_step, log,
    search_d_min=params.search_d_min)
  hierarchy = _no_h(model.get_hierarchy().deep_copy())
  found = find_conformers(hierarchy, model.get_mon_lib_srv(), m, params, log,
    nproc=nproc)
  found = resolve_competition(found, params, log)
  found = resolve_sterics(found, hierarchy, params, log)
  for f in found:
    print("   %s  mean mFo-DFc: %s" % (f.id_str, " ".join(["%.1f" % c[1]
      for c in f.conformers])), file=log)
  searched = hierarchy
  # Complete conformers cannot be made if a new conformer clashes with what
  # is copied into every conformer: such conformers are left out
  import re
  from libtbx.utils import Sorry
  completed = False
  for attempt in range(5):
    hierarchy = searched.deep_copy()
    apply_conformers(found, hierarchy, params)
    has_altlocs = len([1 for ag in hierarchy.atom_groups()
      if ag.altloc.strip()]) > 0
    if not (params.complete and has_altlocs and last_round): break
    try:
      hierarchy = complete_conformers(hierarchy, model, log, nproc=nproc,
        clash_distance=params.clash_distance)
    except Sorry as e:
      # residue number and insertion code as text (hybrid-36 numbers)
      ids = set((m_.group(4).strip(), m_.group(5)+m_.group(6))
        for m_ in re.finditer(r'pdb="(.{4})(.)(.{3})(.{2})(.{4})(.)"', str(e)))
      drop = [f for f in found if (f.chain_id.strip(), f.resid) in ids]
      if len(drop) == 0 or attempt == 4:
        print("  complete conformers could not be made:\n  %s" % str(e)[:400],
          file=log)
        print("  the model keeps partial alternative conformations",
          file=log)
        break
      print("  new conformers left out (complete conformers would clash): "
        "%s" % ", ".join([f.id_str for f in drop]), file=log)
      found = [f for f in found if not f in drop]
      continue
    completed = True
    break
  print("  residues with new conformers: %d" % len(found), file=log)
  # waters are checked against the conformers as they are built: copies
  # that coincide are moved apart after that
  hierarchy = label_waters(hierarchy, model.crystal_symmetry(), log)
  if completed and params.diverge: diverge_by_adp(hierarchy, params, log)
  hierarchy.atoms().reset_serial()
  return group_args(hierarchy=hierarchy, n_new=len(found))

def run_prune(model, fmodel, params, log=None):
  """prune() for a refined model. Returns group_args: hierarchy (a copy,
  H kept), n_pruned."""
  if log is None: log = sys.stdout
  m = maps(fmodel, params.map_d_min, params.grid_step, log)
  hierarchy = model.get_hierarchy().deep_copy()
  n = prune(hierarchy, m, params, log)
  return group_args(hierarchy=hierarchy, n_pruned=n)
