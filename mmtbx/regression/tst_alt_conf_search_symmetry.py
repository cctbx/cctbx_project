import time
import numpy as np
from cctbx import crystal
from scitbx.array_family import flex
from libtbx import group_args
from libtbx.utils import null_out
from io import StringIO
from mmtbx.building import alt_conf_search as acs
from mmtbx.regression.tst_alt_conf_search import start_hierarchy, params
from mmtbx.regression.tst_alt_conf_search import shift_conformer
from mmtbx.regression.tst_alt_conf_search import get_model, get_fmodel
from mmtbx.regression.tst_alt_conf_search import conformer_sites
from mmtbx.regression.tst_alt_conf_search import truth_side_chains
from mmtbx.regression.tst_alt_conf_search import residue_group

def p2(cell=40.):
  """Twofold axis along b through the origin: (x,y,z) -> (-x,y,-z)."""
  return crystal.symmetry(unit_cell=(cell, cell, cell, 90, 90, 90),
    space_group_symbol="P 1 2 1")

def exercise_symmetry_copies():
  """Copies by the operations of the space group and by lattice
  translations, compared with the fractional coordinates from cctbx."""
  cs = crystal.symmetry(unit_cell=(20, 30, 25, 90, 105, 90),
    space_group_symbol="P 1 21 1")
  uc = cs.unit_cell()
  x = np.array([[3., 4., 5.], [12., 20., 7.]])
  radii = np.array([1.5, 0.])
  # a target next to the copy of the first point by -x,y+1/2,-z moved by
  # one cell along a, and one next to the second point moved by -c
  ops = cs.space_group().all_ops()
  screw = [op for op in ops if not op.is_unit_mx()][0]
  f = np.array(screw*uc.fractionalize(tuple(x[0])))+np.array([1., 0., 0.])
  y0 = np.array(uc.orthogonalize(tuple(f)))
  y1 = np.array(uc.orthogonalize(tuple(np.array(uc.fractionalize(
    tuple(x[1])))-np.array([0., 0., 1.]))))
  targets = np.array([y0+np.array([2., 0., 0.]), y1+np.array([0., 0.5, 0.])])
  copies = acs.symmetry_copies(x, radii, targets, np.array([1., 1.]), cs)
  assert sorted([c[0] for c in copies]) == [0, 1], copies
  for i, r, t in copies:
    y = x[i].dot(r.T)+t
    assert np.linalg.norm(y-(y0, y1)[i]) < 1.e-6, (i, y)
  # out of reach: 2 A away, radius 1.5, reach 0.4
  assert len(acs.symmetry_copies(x[:1], radii[:1], targets[:1],
    np.array([0.4]), cs)) == 0
  # the points themselves are not their copies
  assert len(acs.symmetry_copies(x, radii, x, np.array([1., 1.]), cs)) == 0
  assert acs.symmetry_copies(x, radii, targets, np.array([1., 1.]),
    None) == []

def one_residue(new_og, cs=None, blocker=None):
  """SER 2 alone, with a new conformer that has OG at new_og; blocker: the
  place of a carbon atom of another residue. Number of conformers that
  resolve_sterics keeps."""
  import iotbx.pdb
  h, _ = start_hierarchy()
  h = h.select(h.atom_selection_cache().selection("resseq 2"))
  rg = residue_group(h, 2)
  names = [a.name.strip() for a in rg.atoms()]
  own = np.array([a.xyz for a in rg.atoms()])
  new = own.copy()
  new[names.index("OG")] = new_og
  if blocker is not None:
    line = "HETATM 9001  C1  LIG M   1    %8.3f%8.3f%8.3f  1.00 10.00           C" % (
      tuple(blocker))
    h.only_model().append_chain(iotbx.pdb.input(source_info=None,
      lines=[line]).construct_hierarchy().only_chain().detached_copy())
  f = group_args(i_chain=0, i_rg=0, names=names, own=own, ref=own,
    id_str="x", chain_id="A", resseq=2, resid=rg.resid(),
    conformers=[(10., 5., new, {})])
  return len(acs.resolve_sterics([f], h, params(), null_out(),
    crystal_symmetry=cs)), own

def exercise_sterics():
  """A new conformer that clashes with the symmetry copy of an atom, or
  with its own symmetry copy, is left out."""
  cs = p2()
  n, own = one_residue(np.zeros(3))
  # a place for the new OG that is 8 A or more from the axis and from the
  # copies of the residue (the residue itself is far from the axis)
  axis_distance = np.sqrt(own[:, 0]**2+own[:, 2]**2).min()
  assert axis_distance > 4, axis_distance
  far = own.mean(axis=0)+np.array([0., 6., 0.])
  assert one_residue(far)[0] == 1
  assert one_residue(far, cs=cs)[0] == 1
  # an atom of another residue next to the new OG: a clash
  assert one_residue(far, blocker=far+np.array([0., 2., 0.]))[0] == 0
  # the same atom at the place from which the twofold axis brings it there
  mate = (far+np.array([0., 2., 0.]))*np.array([-1., 1., -1.])
  assert one_residue(far, blocker=mate)[0] == 1
  assert one_residue(far, cs=cs, blocker=mate)[0] == 0
  # and at the place from which a lattice translation brings it there
  cell = far+np.array([0., 2., 0.])+np.array([40., 0., 0.])
  assert one_residue(far, blocker=cell)[0] == 1
  assert one_residue(far, cs=cs, blocker=cell)[0] == 0
  # the new OG next to the axis: 1.2 A from its own copy, which no present
  # atom is close to
  near_axis = np.array([0.6, own[:, 1].mean(), 0.])
  assert one_residue(near_axis)[0] == 1
  assert one_residue(near_axis, cs=cs)[0] == 0
  # 6 A from its own copy
  assert one_residue(np.array([3., own[:, 1].mean(), 0.]), cs=cs)[0] == 1

def exercise_competition():
  """New atoms of a residue in the density of the symmetry copy of new
  atoms of another residue, or of their own copy."""
  cs = p2()
  def found(sites):
    result = []
    for i, x in enumerate(sites):
      own = np.array([[10.+5*i, 0., 10.], [11.5+5*i, 0., 10.]])
      new = own.copy(); new[1] = x
      result.append(group_args(i_chain=0, i_rg=i, names=["CA", "CB"],
        own=own, ref=own, id_str="r%d" % i, conformers=[(10.-i, 5., new,
        {})]))
    return result
  a = np.array([6., 3., 7.])
  b = a*np.array([-1., 1., -1.])+np.array([0.3, 0., 0.]) # at the copy of a
  for cs_, expected in ((None, ["r0", "r1"]), (cs, ["r0"])):
    r = acs.resolve_competition(found([a, b]), params(), null_out(),
      crystal_symmetry=cs_)
    assert [f.id_str for f in r] == expected, (cs_, [f.id_str for f in r])
  # 3 A apart through the axis: no competition
  r = acs.resolve_competition(found([a, b+np.array([3., 0., 0.])]), params(),
    null_out(), crystal_symmetry=cs)
  assert len(r) == 2
  # its own copy
  c = np.array([0.3, 3., 0.])
  assert len(acs.resolve_competition(found([c]), params(), null_out())) == 1
  assert len(acs.resolve_competition(found([c]), params(), null_out(),
    crystal_symmetry=cs)) == 0

def add_copies(h, resseq, labels):
  rg = residue_group(h, resseq)
  ags = rg.atom_groups()
  for l in labels:
    ag = ags[0].detached_copy()
    ag.altloc = l
    rg.append_atom_group(ag)
  for ag in rg.atom_groups():
    for a in ag.atoms(): a.occ = 1./len(rg.atom_groups())

def exercise_diverge_all_labels():
  """No two copies of an atom stay at one place, whatever the number of
  conformers; the mean position is kept."""
  def distances(h, resseq, labels):
    s = [conformer_sites(h, resseq, l) for l in labels]
    return dict(((labels[i], labels[j]), min(np.linalg.norm(s[i][n]-s[j][n])
      for n in s[i])) for i in range(len(s)) for j in range(i))
  for labels in ("ABC", "ABCD", "ABCDE"):
    h, cs = start_hierarchy()
    for a in h.atoms(): a.uij = (0.30, 0.05, 0.04, 0.01, 0., 0.)
    start = conformer_sites(h, 3, "")
    for resseq in (2, 3, 4):
      shift_conformer(h, (resseq,), (0., 0., 0.))
      add_copies(h, resseq, labels[2:])
    log = StringIO()
    acs.diverge_by_adp(h, params(), log)
    d = distances(h, 3, labels)
    assert min(d.values()) > 0.05, (labels, d)
    # the second pair is half as far apart as the first one
    if len(labels) >= 4:
      assert abs(d[("B", "A")]-2*d[("D", "C")]) < 1.e-3, d
    for n in start:
      mean = sum(conformer_sites(h, 3, l)[n] for l in labels)/len(labels)
      assert np.linalg.norm(mean-start[n]) < 1.e-3, (labels, n)
    n_atoms = sum(len(conformer_sites(h, resseq, "A")) for resseq in (2, 3, 4))
    assert "moved apart along ADP: %d of %d," % (n_atoms, n_atoms) in \
      log.getvalue(), log.getvalue()
  # a conformer that differs (B) and copies of the first one (C, D): the
  # copies do not stay where the first one is
  h, cs = start_hierarchy()
  for a in h.atoms(): a.uij = (0.30, 0.05, 0.04, 0.01, 0., 0.)
  shift_conformer(h, (3,), (0.9, 0.5, 0.))
  b = conformer_sites(h, 3, "B")
  add_copies(h, 3, "CD")
  for l in "CD":
    for ag in residue_group(h, 3).atom_groups():
      if ag.altloc == l:
        ag.atoms().set_xyz(residue_group(h, 3).atom_groups()[0].atoms(
          ).extract_xyz())
  acs.diverge_by_adp(h, params(), null_out())
  d = distances(h, 3, "ABCD")
  assert min(d.values()) > 0.05, d
  for n in b:
    assert np.linalg.norm(conformer_sites(h, 3, "B")[n]-b[n]) < 1.e-6
  # unequal occupancies, for which the second pair would land on a copy of
  # the first one (sqrt(qb/qa) = 0.5*sqrt(qd/qc)): still no two copies at
  # one place, and the occupancy-weighted mean position is kept
  for occ in ((0.4, 0.1, 0.25, 0.25), (4/7., 1/7., 1/7., 1/7.)):
    h, cs = start_hierarchy()
    for a in h.atoms(): a.uij = (0.30, 0.05, 0.04, 0.01, 0., 0.)
    start = conformer_sites(h, 3, "")
    for resseq in (2, 3, 4):
      shift_conformer(h, (resseq,), (0., 0., 0.))
      add_copies(h, resseq, "CD")
      for ag, q in zip(residue_group(h, resseq).atom_groups(), occ):
        for a in ag.atoms(): a.occ = q
    acs.diverge_by_adp(h, params(), null_out())
    d = distances(h, 3, "ABCD")
    assert min(d.values()) > 2*acs.COINCIDE, (occ, d)
    for n in start:
      mean = sum(q*conformer_sites(h, 3, l)[n] for l, q in zip("ABCD", occ))
      assert np.linalg.norm(mean-start[n]) < 1.e-3, (occ, n)

def exercise_free_reflections():
  """Maps without the free reflections: the default of the search."""
  assert params().exclude_free_r_reflections
  h_truth, cs = truth_side_chains()
  h_start, cs = start_hierarchy()
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  n_free = fmodel.r_free_flags().data().count(True)
  assert n_free > 100
  sites = np.array(h_truth.atoms().extract_xyz())
  values = []
  for exclude in (False, True):
    log = StringIO()
    m = acs.maps(fmodel, 0.6, None, log, exclude_free_r_reflections=exclude)
    assert ("free reflections excluded" in log.getvalue()) == exclude
    values.append(m.values("diff", sites)*m.sigma["diff"])
    # without a fraction f of the reflections peaks are sqrt(1-f) times as
    # high in sigma: the maps are divided by it, absolute values stay
    f = n_free/float(fmodel.r_free_flags().data().size())
    scale = (1.-f)**0.5 if exclude else 1.
    assert abs(m.free_scale-scale) < 1.e-6, (m.free_scale, scale)
    for key in ("diff", "full", "coarse"):
      sd = flex.mean_and_variance(m.data[key].as_1d()
        ).unweighted_sample_standard_deviation()
      assert abs(sd*scale-1.) < 1.e-3, (key, sd, scale)
  # the maps differ, and not by much: one reflection of 20 is left out
  d = np.abs(values[0]-values[1])
  assert d.max() > 1.e-3, d.max()
  assert np.corrcoef(values[0], values[1])[0, 1] > 0.9
  # the same map is what run() uses, by default
  class record(object):
    def __init__(self): self.seen = []
    def __call__(self, *args, **kw):
      self.seen.append(kw.get("exclude_free_r_reflections")); raise RuntimeError
  for exclude in (True, False):
    r = record()
    original = acs.maps
    acs.maps = r
    try:
      acs.run(model=start, fmodel=fmodel,
        params=params(exclude_free_r_reflections=exclude), log=null_out())
    except RuntimeError: pass
    finally: acs.maps = original
    assert r.seen == [exclude], r.seen

def exercise_neighbour_with_fewer_copies():
  """A move of a backbone atom of the next residue that the third conformer
  of a residue needs, when the next residue has two conformers of its own:
  it gets a third copy with this move."""
  h, cs = start_hierarchy()
  def info(resseq):
    rg = residue_group(h, resseq)
    return (rg, [a.name.strip() for a in rg.atoms()],
      np.array([a.xyz for a in rg.atoms()]),
      [r.resseq_as_int() for r in h.only_chain().residue_groups()].index(
        resseq))
  rg3, names3, own3, i3 = info(3)
  rg4, names4, own4, i4 = info(4)
  n4 = own4[names4.index("N")]
  move = np.array([0., 0.4, 0.])
  f3 = group_args(i_chain=0, i_rg=i3, names=names3, own=own3, ref=own3,
    id_str="x", chain_id="A", resseq=3, resid=rg3.resid(),
    conformers=[(10., 5., own3+1., {}), (9., 5., own3+2., {1: {"N": n4+move}})])
  new4 = own4.copy()
  new4[names4.index("CD1")] += 1.5
  f4 = group_args(i_chain=0, i_rg=i4, names=names4, own=own4, ref=own4,
    id_str="y", chain_id="A", resseq=4, resid=rg4.resid(),
    conformers=[(8., 5., new4, {})])
  acs.apply_conformers([f3, f4], h, params())
  assert [ag.altloc for ag in residue_group(h, 4).atom_groups()] == \
    ["A", "B", "C"]
  x = conformer_sites(h, 4, "C")
  assert np.linalg.norm(x["N"]-(n4+move)) < 1.e-3
  for label in "AB":
    assert np.linalg.norm(conformer_sites(h, 4, label)["N"]-n4) < 1.e-3
  # the new conformer of the residue itself is where it was put
  assert np.linalg.norm(conformer_sites(h, 4, "B")["CD1"]-
    new4[names4.index("CD1")]) < 1.e-3
  occ = [ag.atoms()[0].occ for ag in residue_group(h, 4).atom_groups()]
  assert abs(sum(occ)-1) < 1.e-6, occ
  assert min(occ) > 0.1, occ

def exercise_chain_break():
  """Residues that follow each other in the file but are not bonded are
  not neighbours along the chain: their atoms are judged as non-bonded."""
  h, cs = start_hierarchy()
  rg = residue_group(h, 3)
  names = [a.name.strip() for a in rg.atoms()]
  own = np.array([a.xyz for a in rg.atoms()])
  i_rg = [r.resseq_as_int() for r in h.only_chain().residue_groups()].index(3)
  n4 = np.array([a.xyz for a in residue_group(h, 4).atoms()
    if a.name.strip() == "N"][0])
  # CB 2.2 A from N of the next residue: three bonds apart along the chain,
  # too close for atoms that are not bonded
  new = own.copy()
  direction = own[names.index("CB")]-n4
  new[names.index("CB")] = n4+2.2*direction/np.linalg.norm(direction)
  def kept(hierarchy):
    f = group_args(i_chain=0, i_rg=i_rg, names=names, own=own, ref=own,
      id_str="x", chain_id="A", resseq=3, resid=rg.resid(),
      conformers=[(10., 5., new, {})])
    return len(acs.resolve_sterics([f], hierarchy, params(), null_out()))
  assert kept(h) == 1
  # C of the residue moved away: no peptide bond, the same contact is one
  # across a chain break
  h2 = h.deep_copy()
  for a in residue_group(h2, 3).atoms():
    if a.name.strip() == "C":
      a.xyz = tuple(np.array(a.xyz)+3.*(np.array(a.xyz)-n4)/np.linalg.norm(
        np.array(a.xyz)-n4))
  assert not acs._bonded(residue_group(h2, 3), residue_group(h2, 4))
  assert kept(h2) == 0

def run():
  import random
  random.seed(0)
  flex.set_random_seed(0)
  for f in (exercise_symmetry_copies, exercise_sterics, exercise_competition,
            exercise_diverge_all_labels, exercise_free_reflections,
            exercise_neighbour_with_fewer_copies, exercise_chain_break):
    t0 = time.time()
    f()
    print("%s: %.1f s" % (f.__name__, time.time()-t0))
  print("OK")

if __name__ == "__main__":
  run()
