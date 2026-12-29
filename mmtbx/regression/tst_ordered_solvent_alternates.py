"""
Water that cannot be present at the same time (alternative conformations,
too close) in mmtbx.solvent.ordered_solvent: occupancies add up to one at
most.
"""
import time
from cctbx.array_family import flex
from scitbx import matrix
from libtbx.test_utils import approx_equal
from mmtbx.solvent import ordered_solvent
from mmtbx.regression import tst_ordered_solvent_altlocs as t

O, OGA = t.O, t.OGA

def exercise_limit_occupancies():
  """
  Water that cannot be present together with another water or with an atom
  of a conformer (different altlocs, closer than the exclusion distance):
  the occupancies add up to one at most.
  """
  limit = ordered_solvent.limit_occupancies_of_alternates
  w1 = O + matrix.col((0,2.8,0))
  def occ(model): return list(model.get_hierarchy().atoms().extract_occ())[7:]
  def check(model):
    assert approx_equal(model.get_hierarchy().atoms().extract_occ(),
      model.get_xray_structure().scatterers().extract_occupancies())
  # a pair: scaled so that the sum is one
  lines = t.ser_lines() + [
    t.hoh(1, w1, altloc="A", occ=0.9),
    t.hoh(2, w1 + matrix.col((1.3,0,0)), altloc="B", occ=0.8)]
  model = t.get_model(lines)
  assert limit(model = model) == 2
  assert approx_equal(occ(model), [0.9/1.7, 0.8/1.7])
  check(model)
  assert limit(model = model) == 0
  # one of the two cannot be changed: the other one gets what is left
  model = t.get_model(lines)
  refinable = flex.bool(model.size(), True)
  refinable[7] = False
  assert limit(model = model, refinable = refinable) == 1
  assert approx_equal(occ(model), [0.9, 0.1])
  # none of the two can be changed
  model = t.get_model(lines)
  assert limit(model = model, refinable = flex.bool(model.size(), False)) == 0
  assert approx_equal(occ(model), [0.9, 0.8])
  # nothing to do: sum is not above one, same altloc, no altloc, far apart
  for a1, a2, o1, o2, d in [
      ("A", "B", 0.6, 0.4, 1.3), ("A", "A", 0.9, 0.8, 1.3),
      ("A", " ", 0.9, 0.8, 1.3), ("A", "B", 0.9, 0.8, 2.3)]:
    model = t.get_model(t.ser_lines() + [t.hoh(1, w1, altloc=a1, occ=o1),
      t.hoh(2, w1 + matrix.col((d,0,0)), altloc=a2, occ=o2)])
    assert limit(model = model) == 0, (a1, a2, o1, o2, d)
    assert approx_equal(occ(model), [o1, o2])
  # across the cell boundary
  model = t.get_model(t.ser_lines() + [
    t.hoh(1, matrix.col((0.5,3,3)), altloc="A", occ=0.9),
    t.hoh(2, matrix.col((19.5,3,3)), altloc="B", occ=0.6)])
  assert limit(model = model) == 2
  assert approx_equal(occ(model), [0.6, 0.4])
  # three in a row, the middle one excludes both others: the pair with the
  # largest sum first, pairs that are fine after that are left alone
  model = t.get_model(t.ser_lines() + [
    t.hoh(1, w1, altloc="A", occ=0.9),
    t.hoh(2, w1 + matrix.col((1.3,0,0)), altloc="B", occ=0.9),
    t.hoh(3, w1 + matrix.col((2.6,0,0)), altloc="A", occ=0.5)])
  assert limit(model = model) == 2
  assert approx_equal(occ(model), [0.5, 0.5, 0.5])
  # water against an atom of a conformer: the atom stays, water gets the rest
  model = t.get_model(t.ser_lines(occ_a=0.7) + [
    t.hoh(1, OGA + matrix.col((0,0,1.5)), altloc="B", occ=0.6)])
  assert limit(model = model) == 1
  assert approx_equal(occ(model), [0.3])
  # a metal is coordinated, not excluded
  model = t.get_model(t.ser_lines() + [
    t.atom_line(50, "MG  ", w1 + matrix.col((2.1,0,0)), altloc="A", occ=0.9,
      resname=" MG", resseq=50, element="MG", het=True),
    t.hoh(1, w1, altloc="B", occ=0.8)])
  assert limit(model = model) == 0
  # H of water follow its O
  h1 = w1 + matrix.col((0,0.96,0))
  model = t.get_model(t.ser_lines() + [
    t.atom_line(101, " O  ", w1, altloc="A", occ=0.9, resname="HOH",
      resseq=101, het=True),
    t.atom_line(102, " H1 ", h1, altloc="A", occ=0.9, resname="HOH",
      resseq=101, element="H", het=True),
    t.hoh(2, w1 + matrix.col((1.3,0,0)), altloc="B", occ=0.9)])
  assert limit(model = model) == 2
  assert approx_equal(occ(model), [0.5, 0.5, 0.5])
  check(model)
  # ...and get its occupancy if it had none
  atoms = model.get_hierarchy().atoms()
  values = flex.double(model.size(), 0)
  values[7] = 0.6
  ordered_solvent.scale_h_of_water(atoms = atoms, occ = values, i_seq = 7,
    old = 0)
  assert approx_equal(values[7:], [0.6, 0.6, 0])
  # water against conformers B and C of one residue, which are never there
  # together: what they take adds up
  ogc = t.OGB + matrix.col((0,0,2.0))
  model = t.get_model(t.ser_lines()[:5] + [
    t.atom_line(6, " OG ", OGA, altloc="A", occ=0.4),
    t.atom_line(7, " OG ", t.OGB, altloc="B", occ=0.3),
    t.atom_line(8, " OG ", ogc, altloc="C", occ=0.2),
    t.hoh(1, (t.OGB+ogc)*0.5 + matrix.col((1.0,-0.6,0)), altloc="A",
      occ=0.8)])
  ex = ordered_solvent.exclusive_alternates(model = model)
  assert ex.others == {8: [6, 7]} and approx_equal(ex.fixed[8], 0.5)
  assert limit(model = model) == 1
  assert approx_equal(model.get_hierarchy().atoms().extract_occ()[8], 0.5)

def exercise_raise_weak_alternates():
  """
  A water that has less than the smallest occupancy that stays gets it, and
  no set of waters that cannot be present at the same time has more than
  one after that.
  """
  def run(occ, cliques, fixed = None):
    occ = flex.double(occ)
    changed = ordered_solvent.raise_weak_alternates(occ = occ,
      cliques = cliques, fixed = {} if fixed is None else fixed,
      occupancy_min = 0.2)
    return changed, list(occ)
  # a pair: the strongest gives what is needed
  assert approx_equal(run([0.95, 0.05], [[0, 1]]), ([0, 1], [0.8, 0.2]))
  # ...and nothing if the sum stays below one
  assert approx_equal(run([0.6, 0.05], [[0, 1]]), ([1], [0.6, 0.2]))
  # three in a row, the weak one in the middle: both sums are looked at
  changed, occ = run([0.9, 0.02, 0.98], [[0, 1], [1, 2]])
  assert changed == [0, 1, 2]
  assert approx_equal(occ, [0.8, 0.2, 0.8])
  # the strongest of five cannot give that much, an atom that does not
  # change leaves less: as it was
  occ = [0.24, 0.24, 0.24, 0.24, 0.04]
  assert approx_equal(run(occ, [[0, 1, 2, 3, 4]]), ([], occ))
  assert approx_equal(run([0.5, 0.05], [[0, 1]], {1: 0.9}), ([], [0.5, 0.05]))

def exercise_alternates_end_to_end():
  """
  The update of water and two waters that cannot be present at the same
  time (alternative conformations, 1.3 A apart).
  New: their occupancies are refined such that they add up to one at most.
  One of them is removed: the occupancy of the other one is refined again,
  it does not stay what the removed one left for it.
  What the update finds in the model is not changed.
  """
  w1 = O + matrix.col((0,2.8,0))
  w2 = w1 + matrix.col((1.3,0,0))
  lines = t.ser_lines()
  def pair(occ_1, occ_2):
    return [t.hoh(1, w1, altloc="A", occ=occ_1), t.hoh(2, w2, altloc="B",
      occ=occ_2)]
  def in_sync(o):
    assert approx_equal(o.fmodel.xray_structure.scatterers(
      ).extract_occupancies(), o.model.get_hierarchy().atoms().extract_occ())
  # new water, the data have 0.6 and 0.4
  o = t.run_manager(lines + pair(0.6, 0.4), lines, d_min=0.9)
  a1, a2 = t.find_water(o.model, w1), t.find_water(o.model, w2)
  assert a1.occ + a2.occ <= 1 + 1.e-6, (a1.occ, a2.occ)
  assert approx_equal([a1.occ, a2.occ], [0.6, 0.4], 0.05)
  in_sync(o)
  # new water, the data have more than can be there at the same time
  o = t.run_manager(lines + pair(0.9, 0.8), lines, d_min=0.9)
  a1, a2 = t.find_water(o.model, w1), t.find_water(o.model, w2)
  assert approx_equal(a1.occ + a2.occ, 1, 1.e-6), (a1.occ, a2.occ)
  assert a1.occ > 0.4 and a2.occ > 0.3, (a1.occ, a2.occ)
  in_sync(o)
  # new water next to one that is in the model: refined as if it were alone
  # it has enough occupancy to stay, and the two add up to more than one;
  # then the two are refined together
  q_min = ordered_solvent.master_params().extract().occupancy_min
  o = t.run_manager(lines + pair(1.0, 0.7), lines + [t.hoh(1, w1)],
    d_min=0.9)
  ws = t.waters(o.model)
  assert len(ws) == 2, len(ws)
  a1, a2 = t.find_water(o.model, w1), t.find_water(o.model, w2)
  assert approx_equal(a1.occ + a2.occ, 1, 1.e-6), (a1.occ, a2.occ)
  assert a2.occ > q_min and a1.occ > 0.5, (a1.occ, a2.occ)
  in_sync(o)
  # one of the two is too weak to stay, the other has H
  h1 = w1 + matrix.col((0,0.96,0))
  def with_h(occ):
    return [t.hoh(1, w1, altloc="A", occ=occ),
      t.atom_line(102, " H1 ", h1, altloc="A", occ=occ, resname="HOH",
        resseq=101, element="H", het=True)]
  params = ordered_solvent.master_params().extract()
  params.mode = "filter_only"
  o = t.run_manager(lines + with_h(0.9),
    lines + with_h(0.6) + [t.hoh(2, w2, altloc="B", occ=0.1)],
    d_min=0.9, params=params)
  ws = t.waters(o.model)
  assert len(ws) == 1, len(ws)
  # (not all the way to 0.9: overall scale is that of the starting model)
  assert 0.75 < ws[0].occ < 0.95, ws[0].occ
  h = [a for a in ws[0].parent().atoms() if a.element_is_hydrogen()]
  assert len(h) == 1 and approx_equal(h[0].occ, ws[0].occ, 1.e-6)
  in_sync(o)
  # what is in the model stays, even if it is not valid
  o = t.run_manager(lines + pair(0.6, 0.4), lines + pair(0.9, 0.7),
    d_min=0.9, params=params, map_filter=False)
  a1, a2 = t.find_water(o.model, w1), t.find_water(o.model, w2)
  assert approx_equal([a1.occ, a2.occ], [0.9, 0.7], 1.e-6)

def run():
  exercise_limit_occupancies()
  exercise_raise_weak_alternates()
  exercise_alternates_end_to_end()

if (__name__ == "__main__"):
  t0 = time.time()
  run()
  print("OK. Time: %6.2f"%(time.time()-t0))
