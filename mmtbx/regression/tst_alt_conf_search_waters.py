from __future__ import absolute_import, division, print_function
import time
import numpy as np
from scitbx.array_family import flex
from libtbx.utils import null_out
from mmtbx.building import alt_conf_search as acs
from mmtbx.regression.tst_alt_conf_search import start_hierarchy, params
from mmtbx.regression.tst_alt_conf_search import get_model, get_fmodel
from mmtbx.regression.tst_alt_conf_search import conformer_sites
from mmtbx.regression.tst_alt_conf_search import truth_side_chains
from mmtbx.regression.tst_alt_conf_search import residue_group

VERBOSE = False

from mmtbx.regression.tst_alt_conf_search_segments import water_site
from mmtbx.regression.tst_alt_conf_search_segments import add_water, waters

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
  # two positions of one water that follow different residues, of which one
  # has its labels exchanged, do not get the same label: the position
  # nearer to its conformer decides
  og_a = conformer_sites(h_all, 2, "A")["OG"]
  nz_b = conformer_sites(h_all, 3, "B")["NZ"]
  w4 = water_site(h_all, og_a, 2.8, away=2.7)
  w5 = water_site(h_all, nz_b, 3.0, away=2.7)
  for occ_2, occ_3 in ((0.3, 0.6), (0.6, 0.3)):
    h, cs = truth_side_chains()
    for resseq, occ in ((2, occ_2), (3, occ_3)):
      for ag in residue_group(h, resseq).atom_groups():
        for a in ag.atoms():
          if ag.altloc: a.occ = occ if ag.altloc == "B" else 1-occ
    add_water(h, w4, 4, altloc="A")
    ag = waters(h)[0]
    ag2 = ag.detached_copy()
    ag2.altloc = "B"
    ag2.atoms()[0].xyz = tuple(w5)
    ag.parent().append_atom_group(ag2)
    h.atoms().reset_i_seq()
    r = acs.complete_conformers(h.deep_copy(), get_model(h, cs), null_out())
    assert sorted([ag.altloc for ag in waters(r)]) == ["A", "B"]
    r.overall_counts().raise_duplicate_atom_labels_if_necessary()
    now = [l for l in "AB" if np.linalg.norm(
      conformer_sites(r, 2, l)["OG"]-og_a) < 0.01]
    assert [ag.altloc for ag in waters(r)
      if np.linalg.norm(np.array(ag.atoms()[0].xyz)-w4) < 1.e-3] == now
  # the same for two waters stored as separate residues that are too close
  # to be present together: A next to residue 2, B next to residue 3 whose
  # labels are exchanged
  before, cs = truth_side_chains()
  x = dict((l, [(rg.resseq_as_int(), np.array(a.xyz))
    for rg in before.residue_groups() for ag in rg.atom_groups()
    if ag.altloc == l for a in ag.atoms()]) for l in "AB")
  # atoms that tell which conformer is which: the two copies differ
  x = dict((l, [(resseq, xyz) for resseq, xyz in x[l]
    if min(np.linalg.norm(xyz-y) for r, y in x[m]) > 0.01])
    for l, m in ("AB", "BA"))
  def nearest(site, label):
    d = [np.linalg.norm(site-xyz) for resseq, xyz in x[label]]
    return x[label][int(np.argmin(d))][0], min(d)
  after = before.deep_copy()
  for ag in residue_group(after, 3).atom_groups():
    ag.altloc = "AB".replace(ag.altloc, "")
  for separation in (1.4, 2.3):
    pair = None
    for u in acs._sphere():
      for v in acs._sphere():
        s_a = og_a+2.8*u
        s_b = s_a+separation*v
        (r_a, d_a), (r_b, d_b) = nearest(s_a, "A"), nearest(s_b, "B")
        if r_a == 2 and r_b == 3 and abs(d_a-d_b) > 0.3 and \
           (pair is None or max(d_a, d_b) < pair[0]):
          pair = (max(d_a, d_b), s_a, s_b, d_a, d_b)
    assert pair is not None and pair[0] < 5
    s_a, s_b, d_a, d_b = pair[1:]
    h = before.deep_copy()
    add_water(h, s_a, 5, altloc="A")
    add_water(h, s_b, 6, altloc="B")
    ws = h.select(h.atom_selection_cache().selection("water"))
    n = acs._follow_labels(ws, h, after)
    if separation < 2.2:
      # the one that is nearer to its conformer has the label of the
      # conformer, the other one has the label that is left
      expected = ["A", "B"] if d_a < d_b else ["B", "A"]
    else:
      # two waters that can be present together: each follows its conformer
      expected = ["A", "A"]
    assert [ag.altloc for ag in waters(ws)] == expected, (separation,
      [ag.altloc for ag in waters(ws)], expected)
    assert n == len([l for l, e in zip("AB", expected) if l != e]), n

def exercise_waters_before_divergence():
  """Waters are checked against the conformers as they are built, before
  coinciding copies are moved apart: a water H-bonded to an atom that has
  one position keeps its label and its occupancy."""
  u = (0.30, 0.05, 0.04, 0.01, 0., 0.)
  axis = np.linalg.eigh(np.array([[u[0], u[3], u[4]], [u[3], u[1], u[5]],
    [u[4], u[5], u[2]]]))[1][:, 2]
  h_truth, cs = truth_side_chains()
  h_start, cs = start_hierarchy()
  cell = np.array(cs.unit_cell().parameters()[:3])
  x_all = np.array(h_truth.atoms().extract_xyz())
  def clearance(site, n_xyz):
    """Distance from site to the nearest atom (symmetry copies included)
    that is not at n_xyz."""
    d = x_all-site
    d = d-cell*np.round(d/cell)
    d = np.sqrt((d*d).sum(axis=1))
    return d[np.sqrt(((x_all-n_xyz)**2).sum(axis=1)) > 0.01].min()
  # 2.62 A from a backbone N, about along the axis the copies of this N are
  # moved along: one of them comes closer than a water can be. Nothing else
  # near
  best = None
  for a in h_start.atoms():
    if a.name.strip() != "N": continue
    n_xyz = np.array(a.xyz)
    for t in np.linspace(0, np.pi, 37):
      for p in np.linspace(0, 2*np.pi, 72, endpoint=False):
        v = np.array([np.sin(t)*np.cos(p), np.sin(t)*np.sin(p), np.cos(t)])
        if abs(v.dot(axis)) < 0.8: continue
        d = clearance(n_xyz+2.62*v, n_xyz)
        if best is None or d > best[0]:
          best = (d, n_xyz+2.62*v, a.parent().parent().resseq_as_int())
  assert best[0] > 3.3, best[0]
  site, resseq = best[1:]
  for h in (h_truth, h_start):
    for a in h.atoms(): a.uij = u
    add_water(h, site, 1)
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  r = acs.run(model=start, fmodel=fmodel, params=params(), log=null_out())
  assert r.n_new > 0, r.n_new
  n = [conformer_sites(r.hierarchy, resseq, l)["N"] for l in "AB"]
  assert np.linalg.norm(n[0]-n[1]) > 0.3, np.linalg.norm(n[0]-n[1])
  assert min(np.linalg.norm(x-site) for x in n) < 2.55
  (w,) = waters(r.hierarchy)
  assert w.altloc == "", w.altloc
  # ...also when the check is done on the result, as the next water update
  # does: copies that are this close are one atom for the water
  h = acs.label_waters(r.hierarchy.deep_copy(), cs, null_out())
  (w2,) = waters(h)
  assert w2.altloc == "", w2.altloc
  assert abs(w2.atoms()[0].occ-w.atoms()[0].occ) < 1.e-6
  assert w.atoms()[0].occ == 1, w.atoms()[0].occ

def exercise_retry():
  """A new conformer that complete conformers cannot be made with is left
  out and the others are built. The residue is told by its chain and
  residue id, also with a hybrid-36 residue number and an insertion code."""
  from libtbx.utils import Sorry
  real = acs.complete_conformers
  state = {}
  def stop_once(hierarchy, model, log, **kw):
    state["calls"] += 1
    if state["calls"] > 1: return real(hierarchy, model, log, **kw)
    rg = [g for g in hierarchy.residue_groups()
      if g.resid() == state["resid"]][0]
    raise Sorry("Some alternative conformations of residues are incomplete: "
      "%s" % rg.atoms()[0].id_str())
  for resseq, icode in ((None, None), ("A000", "B")):
    h_truth, cs = truth_side_chains()
    h_start, cs = start_hierarchy()
    for h in (h_truth, h_start):
      rg = residue_group(h, 3)
      if resseq is not None:
        rg.resseq = resseq
        rg.icode = icode
    state["calls"] = 0
    state["resid"] = rg.resid()
    truth, start = get_model(h_truth, cs), get_model(h_start, cs)
    fmodel = get_fmodel(truth, start)
    acs.complete_conformers = stop_once
    try:
      r = acs.run(model=start, fmodel=fmodel, params=params(),
        log=null_out())
    finally:
      acs.complete_conformers = real
    assert state["calls"] == 2, state["calls"]
    assert r.n_new == 2, r.n_new
    # the residue has its copies, none of them is a new conformer
    rg = [g for g in r.hierarchy.residue_groups()
      if g.resid() == state["resid"]][0]
    a, b = [g.atoms().extract_xyz() for g in rg.atom_groups()]
    assert a.max_distance(b) < 1.e-3

def run():
  import random
  random.seed(0)
  flex.set_random_seed(0)
  for f in (exercise_waters, exercise_waters_before_divergence,
            exercise_retry):
    t0 = time.time()
    f()
    print("%s: %.1f s" % (f.__name__, time.time()-t0))
  print("OK")

if __name__ == "__main__":
  run()
