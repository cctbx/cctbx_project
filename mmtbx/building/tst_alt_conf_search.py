from __future__ import absolute_import, division, print_function
import time
import numpy as np
import iotbx.pdb
import mmtbx.model
import mmtbx.f_model
from scitbx.array_family import flex
from libtbx.utils import null_out
from mmtbx.building import alt_conf_search as acs
from mmtbx.building.tst_split_into_conformers import base_str

D_MIN = 1.0
VERBOSE = False

def get_model(hierarchy, crystal_symmetry):
  return mmtbx.model.manager(model_input=None, pdb_hierarchy=hierarchy,
    crystal_symmetry=crystal_symmetry, log=null_out())

def start_hierarchy():
  inp = iotbx.pdb.input(source_info=None, lines=base_str)
  return inp.construct_hierarchy(), inp.crystal_symmetry()

def residue_group(hierarchy, resseq):
  return [rg for rg in hierarchy.residue_groups()
    if rg.resseq_as_int() == resseq][0]

def add_conformer(hierarchy, resseq, axis, moving, angle, occ=0.4):
  """Second conformer of a residue: atoms 'moving' rotated about the bond
  between the two atoms of 'axis'."""
  rg = residue_group(hierarchy, resseq)
  ag = rg.atom_groups()[0]
  ag.altloc = "A"
  ag2 = ag.detached_copy()
  ag2.altloc = "B"
  xyz = dict((a.name.strip(), np.array(a.xyz)) for a in ag2.atoms())
  for a in ag2.atoms():
    a.occ = occ
    if a.name.strip() in moving:
      a.xyz = tuple(acs.rotate(xyz[a.name.strip()][None, :], xyz[axis[0]],
        xyz[axis[1]], angle)[0, 0])
  for a in ag.atoms(): a.occ = 1.-occ
  rg.append_atom_group(ag2)

def shift_conformer(hierarchy, resseqs, shift, occ=0.4):
  for resseq in resseqs:
    rg = residue_group(hierarchy, resseq)
    ag = rg.atom_groups()[0]
    ag.altloc = "A"
    ag2 = ag.detached_copy()
    ag2.altloc = "B"
    for a in ag2.atoms():
      a.occ = occ
      a.xyz = tuple(np.array(a.xyz)+np.array(shift))
    for a in ag.atoms(): a.occ = 1.-occ
    rg.append_atom_group(ag2)

def get_fmodel(truth, start):
  """Data from the model 'truth', fmodel for the model 'start'."""
  f_obs = abs(truth.get_xray_structure().structure_factors(
    d_min=D_MIN).f_calc())
  # every 20th reflection is free: random flags are not the same on
  # all platforms
  flags = f_obs.array(data=flex.size_t_range(f_obs.data().size()) % 20
    == 0)
  fmodel = mmtbx.f_model.manager(f_obs=f_obs, r_free_flags=flags,
    xray_structure=start.get_xray_structure())
  fmodel.update_all_scales(remove_outliers=False, log=None)
  return fmodel

def conformer_sites(hierarchy, resseq, altloc):
  rg = residue_group(hierarchy, resseq)
  return dict((a.name.strip(), np.array(a.xyz))
    for ag in rg.atom_groups() if ag.altloc == altloc for a in ag.atoms())

def deviations(sites, truth, start, tolerance=0.4):
  """Atoms (name, distance) of a built conformer that are not where the
  conformer 'truth' has them. An atom that 'truth' has at a new place
  (d_shared or more from 'start') has to be there within the tolerance;
  LEU CD1/CD2 can be swapped, so the nearest atom is taken. An atom that
  stays is at the same place for the search, there is no density to tell
  where within d_shared of 'start' it is."""
  d_shared = acs.master_params().extract().d_shared
  result = []
  for n in sites:
    if np.linalg.norm(truth[n]-start[n]) >= d_shared:
      d = min(np.linalg.norm(sites[n]-x) for x in truth.values())
      if d >= tolerance: result.append((n, d))
    else:
      d = np.linalg.norm(sites[n]-start[n])
      if d >= d_shared: result.append((n, d))
  return result

def params(**kw):
  p = acs.master_params().extract()
  for k, v in kw.items():
    assert hasattr(p, k), k
    setattr(p, k, v)
  return p

def truth_side_chains():
  h, cs = start_hierarchy()
  add_conformer(h, 2, ("CA", "CB"), ("OG",), 120.)
  add_conformer(h, 3, ("CA", "CB"), ("CG", "CD", "CE", "NZ"), -110.)
  add_conformer(h, 4, ("CB", "CG"), ("CD1", "CD2"), 60.)
  return h, cs

def exercise_side_chains():
  """New side-chain conformers are found where the data have them, and
  nowhere else."""
  h_truth, cs = truth_side_chains()
  h_start, cs = start_hierarchy()
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  assert fmodel.r_work() > 0.05
  r = acs.run(model=start, fmodel=fmodel, params=params(complete=False),
    log=null_out())
  assert r.n_new == 3, r.n_new
  split = sorted([rg.resseq_as_int() for rg in r.hierarchy.residue_groups()
    if len(rg.atom_groups()) > 1])
  assert split == [2, 3, 4], split
  for resseq in (2, 3, 4):
    t = conformer_sites(h_truth, resseq, "B")
    b = conformer_sites(r.hierarchy, resseq, "B")
    a = conformer_sites(r.hierarchy, resseq, "A")
    assert sorted(t.keys()) == sorted(b.keys())
    s = conformer_sites(h_start, resseq, "")
    assert deviations(b, t, s) == [], (resseq, deviations(b, t, s))
    # the input conformer is not moved
    for n, x in conformer_sites(h_start, resseq, "").items():
      assert np.linalg.norm(a[n]-x) < 1.e-3
  # the same with several processes
  r2 = acs.run(model=start, fmodel=fmodel, params=params(complete=False),
    nproc=2, log=null_out())
  assert r2.n_new == 3
  d = r2.hierarchy.atoms().extract_xyz()-r.hierarchy.atoms().extract_xyz()
  assert d.max_distance(d*0) < 1.e-6 if hasattr(d, "max_distance") else \
    flex.max(d.dot()) < 1.e-10
  # nothing to find if the data are those of the start model
  fmodel = get_fmodel(start, start)
  r = acs.run(model=start, fmodel=fmodel, params=params(complete=False),
    log=null_out())
  assert r.n_new == 0
  assert r.hierarchy.atoms_size() == h_start.atoms_size()

def exercise_complete():
  """Complete conformers: every protein atom in every conformer, copies
  that coincide are moved apart only if the model has anisotropic ADP."""
  h_truth, cs = truth_side_chains()
  h_start, cs = start_hierarchy()
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  r = acs.run(model=start, fmodel=fmodel, params=params(), log=null_out())
  assert r.n_new == 3
  h = r.hierarchy
  assert h.atoms_size() == 2*h_start.atoms_size()
  assert sorted(set(ag.altloc for ag in h.atom_groups())) == ["A", "B"]
  occ = h.atoms().extract_occ()
  assert min(occ) > 0 and max(occ) < 1
  # isotropic model: unsplit residues are exact copies
  a = conformer_sites(h, 7, "A"); b = conformer_sites(h, 7, "B")
  for n in a: assert np.linalg.norm(a[n]-b[n]) < 1.e-3
  # anisotropic model: copies move apart along the longest ADP axis and
  # mean position is kept. The ADP of this model do not agree with the data
  # (isotropic): the difference density this makes at every atom can pass
  # for a shifted backbone, so that search is off here
  h_aniso = h_start.deep_copy()
  for atom in h_aniso.atoms():
    u = 10./(8*np.pi**2)
    atom.uij = (u*3, u, u, 0, 0, 0)
  start_aniso = get_model(h_aniso, cs)
  fmodel = get_fmodel(truth, start_aniso)
  r = acs.run(model=start_aniso, fmodel=fmodel, params=params(segments=False),
    log=null_out())
  assert r.n_new == 3, r.n_new
  a = conformer_sites(r.hierarchy, 7, "A")
  b = conformer_sites(r.hierarchy, 7, "B")
  s = conformer_sites(h_start, 7, "")
  rg = residue_group(r.hierarchy, 7)
  for n in a:
    d = a[n]-b[n]
    assert 0.1 < np.linalg.norm(d) <= 2*0.4+1.e-3, np.linalg.norm(d)
    assert abs(d[1]) < 1.e-3 and abs(d[2]) < 1.e-3 # along x
    assert np.linalg.norm((a[n]+b[n])/2-s[n]) < 1.e-3
  for atom in rg.atoms():
    assert atom.uij[0] < 3*10./(8*np.pi**2) # shortened along x
    assert atom.uij[0] >= atom.uij[1]-1.e-6

def exercise_second_round_and_prune():
  """A model that has complete conformers already: copies that coincide
  are searched again. A conformer without density is pruned."""
  h_truth, cs = truth_side_chains()
  # start: complete copies, residue 2 has its second conformer, 3 and 4 not
  h_start, cs = start_hierarchy()
  add_conformer(h_start, 2, ("CA", "CB"), ("OG",), 120.)
  for resseq in (1, 3, 4, 5, 6, 7, 8):
    shift_conformer(h_start, (resseq,), (0, 0, 0), occ=0.5)
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  r = acs.run(model=start, fmodel=fmodel, params=params(diverge=False),
    log=null_out())
  assert r.n_new == 2, r.n_new
  assert r.hierarchy.atoms_size() == h_start.atoms_size()
  for resseq in (3, 4):
    # labels are arranged by occupancy: the new conformer can be A or B
    t = conformer_sites(h_truth, resseq, "B")
    s = conformer_sites(h_truth, resseq, "A")
    dev = [deviations(conformer_sites(r.hierarchy, resseq, label), t, s)
      for label in "AB"]
    assert sorted(len(d) > 0 for d in dev) == [False, True], dev
  # prune: a conformer of residue 6 placed where there is no density
  h_bad = h_truth.deep_copy()
  add_conformer(h_bad, 6, ("CA", "CB"), ("CG", "CD", "OE1", "OE2"), 120.,
    occ=0.3)
  bad = get_model(h_bad, cs)
  fmodel = get_fmodel(truth, bad)
  r = acs.run_prune(model=bad, fmodel=fmodel, params=params(),
    log=null_out())
  assert r.n_pruned == 1, r.n_pruned
  a = conformer_sites(r.hierarchy, 6, "A")
  b = conformer_sites(r.hierarchy, 6, "B")
  for n in a: assert np.linalg.norm(a[n]-b[n]) < 1.e-3
  # true conformers stay
  for resseq in (2, 3, 4):
    t = conformer_sites(h_truth, resseq, "B")
    b = conformer_sites(r.hierarchy, resseq, "B")
    for n in t: assert np.linalg.norm(t[n]-b[n]) < 1.e-3

pro_str = """\
ATOM      1  N   PRO A   1       1.365  -0.268  -0.108  1.00 10.00           N
ATOM      2  CA  PRO A   1       0.000   0.000   0.325  1.00 10.00           C
ATOM      3  C   PRO A   1      -0.103   1.459   0.741  1.00 10.00           C
ATOM      4  O   PRO A   1       0.863   2.214   0.652  1.00 10.00           O
ATOM      5  CB  PRO A   1      -0.165  -0.943   1.520  1.00 10.00           C
ATOM      6  CG  PRO A   1       1.176  -1.008   2.149  1.00 10.00           C
ATOM      7  CD  PRO A   1       2.116  -1.030   0.979  1.00 10.00           C
"""

class no_maps(object):
  """Maps without density: nothing is accepted."""
  two_scale = False
  sigma = dict(diff=1., coarse=1., full=1.)
  def values(self, key, sites): return np.zeros(sites.shape[:-1])

def exercise_pro_pucker():
  """The second pucker of proline: CG is mirrored in the plane of CB, CD
  and the middle of N-CA, so its bonds keep their lengths."""
  h = iotbx.pdb.input(source_info=None, lines=pro_str).construct_hierarchy()
  names = [a.name.strip() for a in h.atoms()]
  own = np.array(h.atoms().extract_xyz())
  rs = acs.residue_search(names, own, [], None, None, no_maps(), params(),
    resname="PRO")
  assert len(rs.candidates) == 0
  (sites,) = rs._pro_pucker()
  ix = rs.ix
  moved = np.sqrt(((sites-own)**2).sum(axis=1))
  assert moved[ix["CG"]] > 0.5, moved[ix["CG"]]
  assert max(moved[i] for n, i in ix.items() if n != "CG") < 1.e-6
  for n in ("CB", "CD"):
    d0 = np.linalg.norm(own[ix["CG"]]-own[ix[n]])
    d1 = np.linalg.norm(sites[ix["CG"]]-sites[ix[n]])
    assert abs(d0-d1) < 1.e-6
  # not for other residues
  rs = acs.residue_search(names, own, [], None, None, no_maps(), params(),
    resname="ALA")
  assert rs.resname == "ALA"

def exercise_partial_occupancy():
  """Competition between candidates: of two that claim the same density the
  better one is kept. A model with a polymer atom of partial occupancy and
  one position that clashes with a neighbour (an alternate encoded by
  occupancy) is still made of complete conformers."""
  from libtbx import group_args
  own = np.zeros((2, 3))
  def candidate(score, xyz, id_str):
    sites = np.array([[0., 0., 0.], xyz])
    return group_args(i_chain=0, i_rg=0, names=["CA", "CB"], own=own,
      ref=own, id_str=id_str, chain_id="A", resseq=1,
      conformers=[(score, 5., sites, {})])
  p = params()
  a = candidate(10., [3., 0., 0.], "a")
  b = candidate(8., [3.5, 0., 0.], "b") # same density as a
  c = candidate(6., [0., 4., 0.], "c")
  r = acs.resolve_competition([a, b, c], p, null_out())
  assert [f.id_str for f in r] == ["a", "c"]
  #
  h_truth, cs = truth_side_chains()
  h_start, cs = start_hierarchy()
  # GLU 6 OE1 at half occupancy, 1.9 A from LYS 3 NZ
  nz = conformer_sites(h_start, 3, "")["NZ"]
  for h in (h_truth, h_start):
    for atom in residue_group(h, 6).atoms():
      if atom.name.strip() == "OE1":
        atom.xyz = tuple(nz+np.array([1.9, 0., 0.])); atom.occ = 0.5
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  r = acs.run(model=start, fmodel=fmodel, params=params(), log=null_out())
  assert r.n_new >= 2, r.n_new
  assert sorted(set(ag.altloc for ag in r.hierarchy.atom_groups())) == \
    ["A", "B"]
  assert r.hierarchy.atoms_size() == 2*h_start.atoms_size()

def run():
  import random
  random.seed(0)
  flex.set_random_seed(0)
  for f in (exercise_side_chains, exercise_complete,
            exercise_second_round_and_prune, exercise_pro_pucker,
            exercise_partial_occupancy):
    t0 = time.time()
    f()
    print("%s: %.1f s" % (f.__name__, time.time()-t0))
  print("OK")

if __name__ == "__main__":
  run()
