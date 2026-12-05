from __future__ import absolute_import, division, print_function
import time
import numpy as np
from scitbx.array_family import flex
from libtbx.utils import null_out
from mmtbx.building import alt_conf_search as acs
from mmtbx.regression.tst_alt_conf_search import start_hierarchy, params
from mmtbx.regression.tst_alt_conf_search import shift_conformer
from mmtbx.regression.tst_alt_conf_search import get_model, get_fmodel
from mmtbx.regression.tst_alt_conf_search import conformer_sites
from mmtbx.regression.tst_alt_conf_search import truth_side_chains
from mmtbx.regression.tst_alt_conf_search import residue_group

VERBOSE = False

def exercise_segment():
  """A stretch of residues whose second conformation is shifted; the shift
  grows towards the middle of the stretch."""
  h_truth, cs = start_hierarchy()
  for resseq, f in ((3, 0.4), (4, 0.8), (5, 1.0), (6, 0.8), (7, 0.4)):
    shift_conformer(h_truth, (resseq,), (0.9*f, 0.5*f, 0.))
  h_start, cs = start_hierarchy()
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  # The residues are shifted as rigid bodies by different amounts: the
  # shifted LEU 4 comes too close to SER 2, which has one conformation.
  # Such a conformer is not built (sterics)...
  r = acs.run(model=start, fmodel=fmodel, params=params(complete=False),
    log=null_out())
  assert len(conformer_sites(r.hierarchy, 4, "B")) == 0
  for resseq in (5, 6):
    assert len(conformer_sites(r.hierarchy, resseq, "B")) > 0, resseq
  # ...unless contacts are not looked at. The shifted LYS 3 and LEU 4 are
  # in each other's density (different shifts of bonded residues): one of
  # the two is built, which one is a close call
  r = acs.run(model=start, fmodel=fmodel,
    params=params(complete=False, sterics=False), log=null_out())
  built = [resseq for resseq in (3, 4, 5, 6, 7)
    if len(conformer_sites(r.hierarchy, resseq, "B")) > 0]
  assert 5 in built and 6 in built, built
  assert 3 in built or 4 in built, built
  for resseq in built:
    t = conformer_sites(h_truth, resseq, "B")
    b = conformer_sites(r.hierarchy, resseq, "B")
    for n in ("N", "CA", "C", "O"):
      d = np.linalg.norm(b[n]-t[n])
      if VERBOSE: print(resseq, n, "%.2f" % d)
      assert d < 0.4, (resseq, n, d)
  # without the stretch search the shifted backbone is not found
  r = acs.run(model=start, fmodel=fmodel,
    params=params(complete=False, segments=False, backbone=False),
    log=null_out())
  b = conformer_sites(r.hierarchy, 5, "B")
  assert len(b) == 0 or np.linalg.norm(b["CA"]-
    conformer_sites(h_truth, 5, "B")["CA"]) > 0.4

class peak_maps(object):
  """Density at the given places only."""
  def __init__(self, sites): self.sites = sites
  def values(self, key, sites):
    d = np.sqrt(((sites[..., None, :]-self.sites)**2).sum(axis=-1)).min(axis=-1)
    return np.where(d < 0.2, 6., 0.)

def exercise_segment_flanks():
  """Residues next to a shifted stretch move with it (tapering), but not
  those across a chain break."""
  backbone = np.array([[0., 0., 0.], [1.5, 0., 0.], [2.2, 1.3, 0.],
    [1.6, 2.4, 0.], [2.2, -1.2, 0.5]])
  shift = np.array([0.9, 0.6, 0.])
  for breaks, expected in (((), [1, 2, 3, 4]), ((2,), [2, 3, 4]),
                           ((4,), [1, 2, 3]), ((2, 4), [2, 3])):
    items, density = [], []
    for i in range(6):
      x = backbone+np.array([3.8*i, 0., 0.])
      items.append(("R%d" % i, x, i > 0 and not i in breaks))
      if i in (2, 3): density.append(x+shift)
    r = acs.segment_shifts(items, peak_maps(np.concatenate(density)),
      params(), null_out())
    assert sorted(r.keys()) == expected, (breaks, sorted(r.keys()))
    for i in (2, 3):
      assert np.linalg.norm(r[i][0]-shift) < 0.3, r[i][0]
    for i in expected:
      if not i in (2, 3):
        # a part of the shift of the stretch
        d = np.linalg.norm(r[i][0])
        assert 0.15 <= d < params().d_shared, d
        assert r[i][0].dot(shift) > 0
  # no shift is one of the shifts that are tried
  g = acs.shift_grid(params())
  assert np.abs(g).sum(axis=1).min() == 0
  assert np.abs(g.min(axis=0)+g.max(axis=0)).max() < 1.e-9

def exercise_neighbour_edits():
  """A move of a backbone atom of the next residue that a new conformer
  needs goes to the copy of that residue with the label of the conformer."""
  from libtbx import group_args
  h, cs = start_hierarchy()
  rg = residue_group(h, 3)
  names = [a.name.strip() for a in rg.atoms()]
  own = np.array([a.xyz for a in rg.atoms()])
  n4 = np.array([a.xyz for a in residue_group(h, 4).atoms()
    if a.name.strip() == "N"][0])
  i_rg = [r.resseq_as_int() for r in h.only_chain().residue_groups()].index(3)
  # atoms of the next residue that are not fully occupied
  partial = {"CD1": 0., "CG": 0.5}
  for a in residue_group(h, 4).atoms():
    a.occ = partial.get(a.name.strip(), 1.)
  moves = [np.array([0.3, 0., 0.]), np.array([0., 0.3, 0.])]
  confs = [(10.-i, 5., own+1.+i, {1: {"N": n4+m}})
    for i, m in enumerate(moves)]
  f = group_args(i_chain=0, i_rg=i_rg, names=names, own=own, ref=own,
    id_str="x", chain_id="A", resseq=3, resid=rg.resid(), conformers=confs)
  acs.apply_conformers([f], h, params())
  assert [ag.altloc for ag in residue_group(h, 3).atom_groups()] == \
    ["A", "B", "C"]
  assert [ag.altloc for ag in residue_group(h, 4).atom_groups()] == \
    ["A", "B", "C"]
  for label, expected in (("A", n4), ("B", n4+moves[0]), ("C", n4+moves[1])):
    x = conformer_sites(h, 4, label)
    assert np.linalg.norm(x["N"]-expected) < 1.e-3, label
    # the other atoms are copies
    for n in x:
      if n != "N":
        assert np.linalg.norm(x[n]-conformer_sites(h, 4, "A")[n]) < 1.e-6
  occ = [ag.atoms()[0].occ for ag in residue_group(h, 4).atom_groups()]
  assert abs(sum(occ)-1) < 1.e-6, occ
  # ...and keep their share of the occupancy of the copy
  for ag, q in zip(residue_group(h, 4).atom_groups(), occ):
    for a in ag.atoms():
      assert abs(a.occ-q*partial.get(a.name.strip(), 1.)) < 1.e-6, a.occ

def exercise_diverge_adp():
  """Coinciding copies are moved apart along the longest axis of the ADP;
  the ADP stays positive definite whatever the scale of the separation and
  if the copies have different ADP."""
  def eigenvalues(a):
    u = a.uij
    return np.linalg.eigvalsh(np.array([[u[0], u[3], u[4]],
      [u[3], u[1], u[5]], [u[4], u[5], u[2]]]))
  for scale, u_b in ((1., None), (2., None), (1., (0.03, 0.03, 0.03, 0, 0, 0))):
    h, cs = start_hierarchy()
    for a in h.atoms(): a.uij = (0.10, 0.05, 0.04, 0.01, 0., 0.)
    for resseq in (2, 3, 4): shift_conformer(h, (resseq,), (0., 0., 0.))
    if u_b is not None:
      for ag in h.atom_groups():
        if ag.altloc == "B":
          for a in ag.atoms(): a.uij = u_b
    acs.diverge_by_adp(h, params(diverge_scale=scale), null_out())
    n_moved = 0
    for resseq in (2, 3, 4):
      a, b = [conformer_sites(h, resseq, l) for l in "AB"]
      n_moved += len([n for n in a if np.linalg.norm(a[n]-b[n]) > 0.05])
      for at in residue_group(h, resseq).atoms():
        assert eigenvalues(at).min() > 0.01, (scale, eigenvalues(at))
        assert at.b > 0
    assert n_moved > 10, n_moved
  # the copy with low occupancy moves more, but not more than diverge_max
  for occ in (0.4, 0.1):
    h, cs = start_hierarchy()
    for a in h.atoms(): a.uij = (0.30, 0.05, 0.04, 0.01, 0., 0.)
    s = conformer_sites(h, 3, "")
    shift_conformer(h, (3,), (0., 0., 0.), occ=occ)
    acs.diverge_by_adp(h, params(), null_out())
    moved = [max(np.linalg.norm(conformer_sites(h, 3, l)[n]-s[n]) for n in s)
      for l in "AB"]
    assert moved[0] < moved[1] <= params().diverge_max+1.e-6, moved
    assert moved[1] > 0.2, moved
  # copies of a ligand stay
  h, cs = start_hierarchy()
  for a in h.atoms(): a.uij = (0.30, 0.05, 0.04, 0.01, 0., 0.)
  shift_conformer(h, (3,), (0., 0., 0.))
  for ag in residue_group(h, 3).atom_groups(): ag.resname = "LIG"
  sites = h.atoms().extract_xyz().deep_copy()
  acs.diverge_by_adp(h, params(), null_out())
  assert h.atoms().extract_xyz().max_distance(sites) == 0

def exercise_metal():
  """A new conformer that coordinates a metal ion is not a clash with it."""
  from libtbx import group_args
  import iotbx.pdb
  h, cs = start_hierarchy()
  rg = residue_group(h, 2)
  names = [a.name.strip() for a in rg.atoms()]
  own = np.array([a.xyz for a in rg.atoms()])
  new = own.copy()
  new[names.index("OG")] = conformer_sites(truth_side_chains()[0], 2, "B")["OG"]
  ion = water_site(truth_side_chains()[0], new[names.index("OG")], 2.4)
  i_rg = [r.resseq_as_int() for r in h.only_chain().residue_groups()].index(2)
  def kept(element, ion=ion):
    line = "HETATM 9001 %2s    %2s M   1    %8.3f%8.3f%8.3f  1.00 10.00          %2s" % (
      element, element, ion[0], ion[1], ion[2], element)
    hi = h.deep_copy()
    hi.only_model().append_chain(iotbx.pdb.input(source_info=None,
      lines=[line]).construct_hierarchy().only_chain().detached_copy())
    f = group_args(i_chain=0, i_rg=i_rg, names=names, own=own, ref=own,
      id_str="x", chain_id="A", resseq=2, resid=rg.resid(),
      conformers=[(10., 5., new, {})])
    return len(acs.resolve_sterics([f], hi, params(), null_out()))
  assert kept("CA") == 1
  # an atom that is not a metal at this place is a clash
  assert kept(" C") == 0
  # on top of the ion: a clash
  og = new[names.index("OG")]
  best = None
  for t in np.linspace(0, np.pi, 19):
    for p in np.linspace(0, 2*np.pi, 36, endpoint=False):
      x = og+1.0*np.array([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)])
      d = np.sqrt(((own-x)**2).sum(axis=1)).min()
      if best is None or d > best[0]: best = (d, x)
  assert best[0] > 2.3, best[0] # not bonded to the present conformation
  assert kept("CA", ion=best[1]) == 0

def water_site(h, near, distance, away=3.0):
  """A place at the given distance from 'near' that is at least 'away' from
  all atoms of h."""
  x = np.array(h.atoms().extract_xyz())
  best = None
  for t in np.linspace(0, np.pi, 19):
    for p in np.linspace(0, 2*np.pi, 36, endpoint=False):
      s = near+distance*np.array([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p),
        np.cos(t)])
      d = np.sqrt(((x-s)**2).sum(axis=1))
      d = np.sort(d)[1] # the nearest is 'near'
      if best is None or d > best[0]: best = (d, s)
  assert best[0] >= away, best[0]
  return best[1]

def add_water(h, xyz, resseq, altloc=""):
  import iotbx.pdb
  line = "HETATM%5d  O  %1sHOH S%4d    %8.3f%8.3f%8.3f  1.00 10.00           O" % (
    9000+resseq, altloc, resseq, xyz[0], xyz[1], xyz[2])
  w = iotbx.pdb.input(source_info=None, lines=[line]).construct_hierarchy()
  chains = [c for c in h.only_model().chains() if c.id == "S"]
  if len(chains) == 0:
    h.only_model().append_chain(w.only_chain().detached_copy())
  else:
    chains[0].append_residue_group(w.only_residue_group().detached_copy())
  h.atoms().reset_i_seq()

def waters(h):
  return [ag for ag in h.atom_groups() if ag.resname == "HOH"]

def exercise_waters():
  """Waters stay in the model with complete conformers, once each. A water
  at the place that a new conformer needs gets the label of the other one."""
  h_truth, cs = truth_side_chains()
  h_start, cs = start_hierarchy()
  og_a = conformer_sites(h_truth, 2, "A")["OG"]
  og_b = conformer_sites(h_truth, 2, "B")["OG"]
  # 2.1 A from OG of the new conformer, H-bond distance from nothing else
  h_all, cs = truth_side_chains()
  w1 = water_site(h_all, og_b, 2.1)
  assert np.linalg.norm(w1-og_a) > 3.0
  w2 = np.array(h_start.atoms().extract_xyz()).max(axis=0)+3.0 # far away
  for h in (h_truth, h_start):
    add_water(h, w1, 1)
    add_water(h, w2, 2)
  for ag in waters(h_truth)[:1]:
    ag.altloc = "A"
    for a in ag.atoms(): a.occ = 0.6
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  r = acs.run(model=start, fmodel=fmodel, params=params(), log=null_out())
  assert r.n_new == 3, r.n_new
  ws = waters(r.hierarchy)
  assert len(ws) == 2, len(ws)
  assert sorted(set(ag.altloc for ag in r.hierarchy.atom_groups()
    if ag.resname != "HOH")) == ["A", "B"]
  # labels are arranged when complete conformers are made
  og = dict((l, conformer_sites(r.hierarchy, 2, l)["OG"]) for l in "AB")
  new = [l for l in "AB" if np.linalg.norm(og[l]-og_b) < 0.5]
  assert len(new) == 1, new
  for ag in ws:
    x = np.array(ag.atoms()[0].xyz)
    if np.linalg.norm(x-w1) < 1.e-3:
      assert ag.altloc == "AB".replace(new[0], ""), ag.altloc
      assert ag.atoms()[0].occ < 1
    else:
      assert np.linalg.norm(x-w2) < 1.e-3
      assert ag.altloc == "", ag.altloc
  # a water with a label follows its conformer when labels are exchanged
  h, cs = truth_side_chains()
  w3 = water_site(h, og_b, 2.8, away=2.7)
  add_water(h, w3, 3, altloc="B")
  before = h.deep_copy()
  for exchange in (False, True):
    after = before.deep_copy()
    if exchange:
      for ag in after.atom_groups():
        if ag.resname != "HOH" and ag.altloc in ("A", "B"):
          ag.altloc = "AB".replace(ag.altloc, "")
    ws = h.select(h.atom_selection_cache().selection("water")).deep_copy()
    n = acs._follow_labels(ws, before, after)
    assert n == int(exchange), n
    assert [ag.altloc for ag in waters(ws)] == ["A" if exchange else "B"]
  # the same when complete conformers are made: labels of a residue are
  # exchanged or not, whatever a neighbour does
  for occ_2, occ_3 in ((0.3, 0.6), (0.6, 0.3)):
    h, cs = truth_side_chains()
    for resseq, occ in ((2, occ_2), (3, occ_3)):
      for ag in residue_group(h, resseq).atom_groups():
        for a in ag.atoms():
          if ag.altloc: a.occ = occ if ag.altloc == "B" else 1-occ
    add_water(h, w3, 3, altloc="B")
    for a in waters(h)[0].atoms(): a.occ = occ_2
    r = acs.complete_conformers(h.deep_copy(), get_model(h, cs), null_out())
    now = [l for l in "AB" if np.linalg.norm(
      conformer_sites(r, 2, l)["OG"]-og_b) < 0.01]
    assert now == ["A" if occ_2 < 0.5 else "B"], now
    assert [ag.altloc for ag in waters(r)] == now
  # only waters have labels (no new conformer): the model is as it was
  h_start, cs = start_hierarchy()
  for i, d in enumerate((0., 1.2)):
    add_water(h_start, w2+np.array([d, 0., 0.]), 1+i, altloc="AB"[i])
  for ag in waters(h_start):
    for a in ag.atoms(): a.occ = 0.5
  h = acs.complete_conformers(h_start.deep_copy(), get_model(h_start, cs),
    null_out())
  assert h.atoms_size() == h_start.atoms_size()
  assert [ag.altloc for ag in waters(h)] == ["A", "B"]

def run():
  import random
  random.seed(0)
  flex.set_random_seed(0)
  for f in (exercise_segment, exercise_segment_flanks,
            exercise_neighbour_edits, exercise_diverge_adp, exercise_metal,
            exercise_waters):
    t0 = time.time()
    f()
    print("%s: %.1f s" % (f.__name__, time.time()-t0))
  print("OK")

if __name__ == "__main__":
  run()
