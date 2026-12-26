from __future__ import absolute_import, division, print_function
import time
import random
import iotbx.pdb
import mmtbx.model
import mmtbx.f_model
import mmtbx.refinement.refinement_flags
from mmtbx.refinement import occupancies
from cctbx.array_family import flex
from libtbx.utils import null_out
from libtbx.test_utils import approx_equal

# (atom name, altloc, residue name, residue number, x, y, z)
# true occupancy and B, starting occupancy and B (None: atom is not in truth)
atoms_info = [
  (" N  ", " ", "ALA", 1,  3.0,  3.0,  3.0, 1.0, 10, 1.0, 10),
  (" CA ", " ", "ALA", 1,  4.4,  3.3,  3.2, 1.0, 10, 1.0, 10),
  (" C  ", " ", "ALA", 1,  5.1,  2.2,  4.0, 1.0, 10, 1.0, 10),
  (" O  ", " ", "ALA", 1,  4.6,  1.1,  4.2, 1.0, 10, 1.0, 10),
  (" CB ", " ", "ALA", 1,  5.0,  4.6,  2.6, 1.0, 10, 1.0, 10),
  # two conformers
  (" N  ", " ", "SER", 2,  6.4,  2.5,  4.5, 1.0, 10, 1.0, 10),
  (" CA ", " ", "SER", 2,  7.2,  1.5,  5.3, 1.0, 10, 1.0, 10),
  (" C  ", " ", "SER", 2,  8.6,  2.0,  5.6, 1.0, 10, 1.0, 10),
  (" O  ", " ", "SER", 2,  9.0,  3.1,  5.2, 1.0, 10, 1.0, 10),
  (" CB ", "A", "SER", 2,  6.5,  1.1,  6.6, 0.7, 10, 0.5, 10),
  (" OG ", "A", "SER", 2,  6.3,  2.2,  7.5, 0.7, 12, 0.5, 12),
  (" CB ", "B", "SER", 2,  7.3,  0.2,  4.5, 0.3, 10, 0.5, 10),
  (" OG ", "B", "SER", 2,  8.3, -0.7,  5.0, 0.3, 12, 0.5, 12),
  # three conformers
  (" N  ", " ", "SER", 3,  9.4,  1.2,  6.3, 1.0, 10, 1.0, 10),
  (" CA ", " ", "SER", 3, 10.8,  1.5,  6.7, 1.0, 10, 1.0, 10),
  (" C  ", " ", "SER", 3, 11.7,  0.3,  6.4, 1.0, 10, 1.0, 10),
  (" O  ", " ", "SER", 3, 11.3, -0.7,  5.8, 1.0, 10, 1.0, 10),
  (" CB ", "A", "SER", 3, 10.9,  1.9,  8.2, 0.5, 10, 0.34, 10),
  (" OG ", "A", "SER", 3, 10.1,  3.0,  8.5, 0.5, 12, 0.34, 12),
  (" CB ", "B", "SER", 3, 11.3,  2.7,  5.9, 0.3, 10, 0.33, 10),
  (" OG ", "B", "SER", 3, 12.7,  2.9,  6.1, 0.3, 12, 0.33, 12),
  (" CB ", "C", "SER", 3, 11.6,  2.3,  7.6, 0.2, 10, 0.33, 10),
  (" OG ", "C", "SER", 3, 12.6,  3.1,  8.3, 0.2, 12, 0.33, 12),
  # individual occupancies: best value above 1 (B is too large in the model),
  # inside (0,1), and below or at 0 (atom is not in truth)
  (" O  ", " ", "HOH", 4,  2.0,  8.0,  8.0, 1.0, 10, 0.7, 20),
  (" O  ", " ", "HOH", 5,  8.0,  8.0,  2.0, 0.4, 15, 0.8, 15),
  (" O  ", " ", "HOH", 6,  2.0,  8.0,  2.0, None, None, 0.5, 15),
]

def pdb_str(truth, info=None):
  if(info is None): info = atoms_info
  lines = ["CRYST1   16.000   14.000   12.000  90.00  90.00  90.00 P 1"]
  for i, a in enumerate(info):
    name, altloc, resname, resseq, x, y, z, occ_t, b_t, occ_s, b_s = a
    if(truth):
      occ, b = occ_t, b_t
    else:
      occ, b = occ_s, b_s
    if(occ is None): continue
    record = "ATOM  "
    if(resname == "HOH"): record = "HETATM"
    lines.append("%s%5d %s%s%s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s"%(
      record, i+1, name, altloc, resname, resseq, x, y, z, occ, b,
      name.strip()[0]))
  lines.append("END")
  return "\n".join(lines)

def get_model_and_fmodels(target_name="ls_wunit_k1", info=None,
                          n_selections=(2, 3, 1, 1, 1)):
  xrs_true = iotbx.pdb.input(source_info=None,
    lines=pdb_str(truth=True, info=info)).xray_structure_simple()
  f_obs = abs(xrs_true.structure_factors(d_min=1.2).f_calc())
  r_free_flags = f_obs.generate_r_free_flags(fraction=0.1)
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(
      source_info=None, lines=pdb_str(truth=False, info=info)),
    log = null_out())
  fmodel = mmtbx.f_model.manager(
    f_obs          = f_obs,
    r_free_flags   = r_free_flags,
    xray_structure = model.get_xray_structure(),
    target_name    = target_name)
  selections = occupancies.occupancy_selections(model = model)
  assert [len(s) for s in selections] == list(n_selections)
  model.set_refinement_flags(
    flags = mmtbx.refinement.refinement_flags.manager(
      occupancies = True, s_occupancies = selections))
  return model, mmtbx.fmodels(fmodel_xray = fmodel), selections

def exercise_gradients():
  """
  Gradients given to the minimizer agree with finite differences.
  """
  model, fmodels, selections = get_model_and_fmodels()
  fmodels.fmodel_xray().sfg_params.algorithm = "direct"
  fmodels.update_xray_structure(update_f_calc = True)
  scatterers = fmodels.fmodel_xray().xray_structure.scatterers()
  scatterers.flags_set_grads(state=False)
  i_selection = flex.size_t()
  for s in selections:
    for ss in s: i_selection.extend(ss)
  scatterers.flags_set_grad_occupancy(iselection = i_selection)
  m = occupancies.minimizer(
    fmodels                  = fmodels,
    selections               = selections,
    par_initial = flex.double([0.6, 0.4, 0.5, 0.2, 0.3, 0.7, 0.8, 0.5]),
    max_number_of_iterations = 0)
  # one parameter per group of atoms, less one per constrained group
  assert m.x.size() == 6
  x0 = m.x.deep_copy()
  _, _, g = m.compute_functional_and_gradients()
  g = g.deep_copy()
  eps = 1.e-4
  for i in range(x0.size()):
    fs = []
    for sign in [1, -1]:
      m.x = x0.deep_copy()
      m.x[i] += sign*eps
      fs.append(m.compute_functional_and_gradients()[1])
    assert approx_equal(g[i], (fs[0]-fs[1])/(2*eps), 1.e-5*max(1, abs(g[i])))
  assert flex.max(flex.abs(g)) > 1.e-3

def exercise_refinement():
  """
  Refined occupancies match the truth, constrained groups add up to one, and
  occupancies whose best value is outside [0,1] end up at the bound.
  """
  for target_name in ["ls_wunit_k1", "ml"]:
    model, fmodels, selections = get_model_and_fmodels(target_name=target_name)
    r_start = fmodels.fmodel_xray().r_work()
    occupancies.manager(
      fmodels                  = fmodels,
      model                    = model,
      max_number_of_iterations = 50,
      number_of_macro_cycles   = 3,
      occupancy_max            = 1,
      occupancy_min            = 0,
      log                      = None)
    occ = model.get_xray_structure().scatterers().extract_occupancies()
    assert approx_equal(occ,
      fmodels.fmodel_xray().xray_structure.scatterers().extract_occupancies())
    q = []
    for s in selections:
      for ss in s:
        o = occ.select(ss)
        assert approx_equal(flex.min(o), flex.max(o))
        q.append(o[0])
    tol = 0.02
    assert approx_equal(q[0:2], [0.7, 0.3], tol)
    assert approx_equal(q[0]+q[1], 1, 1.e-6)
    assert approx_equal(q[2:5], [0.5, 0.3, 0.2], tol)
    assert approx_equal(q[2]+q[3]+q[4], 1, 1.e-6)
    assert approx_equal(q[5], 1, 1.e-6)
    assert approx_equal(q[6], 0.4, tol)
    assert q[7] < 0.03
    assert flex.min(occ) >= 0 and flex.max(occ) <= 1
    assert fmodels.fmodel_xray().r_work() < 0.7*r_start

def exercise_precalculated():
  """
  Contributions of large selections calculated once (structure factors are
  linear in occupancies) give the same target, gradients and refined
  occupancies as recalculating them at each evaluation: exactly with direct
  summation, within the accuracy of the FFT calculation otherwise (sampling
  of an atom depends on its occupancy).
  """
  for algorithm, tol in [("direct", 1.e-6), ("fft", 5.e-3)]:
    results = []
    for fraction, n_precalculated in [(None, 0), (0.05, 5), (0.5, 0)]:
      random.seed(0)
      flex.set_random_seed(0) # same free reflections each time
      model, fmodels, selections = get_model_and_fmodels(target_name = "ml")
      fmodels.fmodel_xray().sfg_params.algorithm = algorithm
      fmodels.update_xray_structure(update_f_calc = True)
      scatterers = fmodels.fmodel_xray().xray_structure.scatterers()
      scatterers.flags_set_grads(state=False)
      i_selection = flex.size_t()
      for s in selections:
        for ss in s: i_selection.extend(ss)
      scatterers.flags_set_grad_occupancy(iselection = i_selection)
      par_initial = flex.double([0.6, 0.4, 0.5, 0.2, 0.3, 0.7, 0.8, 0.5])
      m = occupancies.minimizer(
        fmodels                    = fmodels,
        selections                 = selections,
        par_initial                = par_initial,
        max_number_of_iterations   = 0,
        min_fraction_precalculated = fraction)
      # five selections of two atoms out of 13 selected atoms, three waters
      assert len(m.precalculated) == n_precalculated
      assert m.i_rest.size() == 13 - 2*n_precalculated
      _, _, g = m.compute_functional_and_gradients()
      g = g.deep_copy()
      f = fmodels.fmodel_xray().target_w()
      f_calc = fmodels.fmodel_xray().f_calc().data().deep_copy()
      m = occupancies.minimizer(
        fmodels                    = fmodels,
        selections                 = selections,
        par_initial                = par_initial,
        max_number_of_iterations   = 50,
        min_fraction_precalculated = fraction)
      results.append((f, g, f_calc, m.par_min))
    f0, g0, f_calc0, q0 = results[0]
    for f, g, f_calc, q in results[1:]:
      assert approx_equal(f, f0, tol*f0)
      assert flex.max(flex.abs(f_calc-f_calc0)) < \
        2*tol*flex.max(flex.abs(f_calc0))
      assert approx_equal(g, g0, 10*tol*flex.max(flex.abs(g0)))
      assert approx_equal(q, q0, 10*tol)

water_info = atoms_info[:5] + [
  # two that cannot be present at the same time, 1.3 A apart
  (" O  ", "A", "HOH", 4,  2.0,  8.0,  8.0, 0.9, 10, 0.5, 10),
  (" O  ", "B", "HOH", 5,  3.3,  8.0,  8.0, 0.8, 10, 0.5, 10),
  # far from both: not limited
  (" O  ", "B", "HOH", 6,  8.0,  8.0,  2.0, 0.8, 10, 0.5, 10),
  # three in a row: the middle one excludes both others
  (" O  ", "A", "HOH", 7, 12.0,  8.0,  8.0, 0.7, 10, 0.3, 10),
  (" O  ", "B", "HOH", 8, 13.3,  8.0,  8.0, 0.6, 10, 0.3, 10),
  (" O  ", "A", "HOH", 9, 14.6,  8.0,  8.0, 0.5, 10, 0.3, 10)]

def exercise_gradients_at_most_one():
  """
  Gradients wrt parameters match finite differences when occupancies of
  some selections add up to one at most: a pair, a set of three, a selection
  that is in two sets, occupancy that is taken by atoms that are not
  refined, and a selection that is limited by one of a larger constrained
  group.
  """
  model, fmodels, selections = get_model_and_fmodels()
  sel = model.selection
  selections = [
    [sel("resseq 1 and name N").iselection()],
    [sel("resseq 1 and name CA").iselection()],
    [sel("resseq 1 and name C").iselection()],
    [sel("resseq 2 and altloc A").iselection(),
     sel("resseq 2 and altloc B").iselection()],
    [sel("resseq 1 and name O").iselection()],
    [sel("resseq 1 and name CB").iselection()],
    [sel("resseq 4").iselection()]]
  i_selection = flex.size_t()
  for s in selections:
    for ss in s: i_selection.extend(ss)
  fmodels.fmodel_xray().xray_structure.scatterers().flags_set_grads(
    state=False)
  fmodels.fmodel_xray().xray_structure.scatterers().flags_set_grad_occupancy(
    iselection = i_selection)
  # indices of selections: 0 1 2 (3 4) 5 6 7
  at_most_one = [([0, 1], 0., []), ([1, 2, 5], 0.1, []), ([6], 0.3, []),
    ([7], 0., [3])]
  q = flex.double([0.3, 0.4, 0.2, 0.6, 0.4, 0.15, 0.5, 0.3])
  m = occupancies.minimizer(
    fmodels                  = fmodels,
    selections               = selections,
    par_initial              = q,
    max_number_of_iterations = 0,
    at_most_one              = at_most_one)
  assert m.x.size() == 7
  # q -> x -> q for a start that is valid
  assert approx_equal(m.x_as_q(x = m.x), q)
  assert approx_equal(m.x,
    [0.3, 0.4/0.7, 0.2/0.5, 0.6, 0.15/0.3, 0.5/0.7, 0.3/0.4])
  # whatever x, sums are one at most
  mt = flex.mersenne_twister(seed = 0)
  for trial in range(20):
    qt = m.x_as_q(x = mt.random_double(size = 7))
    assert qt[0]+qt[1] <= 1+1.e-9 and qt[1]+qt[2]+qt[5]+0.1 <= 1+1.e-9
    assert qt[6]+0.3 <= 1+1.e-9 and qt[7]+qt[3] <= 1+1.e-9
  # a start that is not valid becomes valid: a set that has too much is
  # scaled (not the first of its members kept and the others cut)
  bad = flex.double([0.9, 0.8, 0.2, 0.6, 0.4, 0.15, 0.9, 0.8])
  qb = m.x_as_q(x = m.q_as_x(q = bad))
  assert approx_equal(qb, [0.9/1.7, 0.8/1.7, 0.2, 0.6, 0.4, 0.15, 0.7, 0.4])
  bad = flex.double([0.2, 0.8, 0.5, 0.6, 0.4, 0.5, 0.1, 0.8])
  qb = m.x_as_q(x = m.q_as_x(q = bad))
  assert approx_equal(qb, [0.2, 0.4, 0.25, 0.6, 0.4, 0.25, 0.1, 0.4])
  x0 = m.x.deep_copy()
  _, _, g = m.compute_functional_and_gradients()
  g = g.deep_copy()
  eps = 1.e-4
  for i in range(x0.size()):
    fs = []
    for sign in [1, -1]:
      m.x = x0.deep_copy()
      m.x[i] += sign*eps
      fs.append(m.compute_functional_and_gradients()[1])
    assert approx_equal(g[i], (fs[0]-fs[1])/(2*eps), 1.e-5*max(1, abs(g[i])))
  assert flex.max(flex.abs(g)) > 1.e-3

def exercise_at_most_one_parameters():
  """
  Occupancies that add up to one at most, where the order of calculation is
  not the order of indices: occupancy 0 has what occupancy 1 leaves, and 1
  is limited itself, in a set with 2.
  """
  def f_and_g(p, x):
    q = x.deep_copy()
    p.set_q(x = x, q = q)
    c = flex.double([1.0, -2.0, 0.7])
    return flex.sum(c*q*q), p.gradients(x = x, q = q, gq = 2*c*q), q
  p = occupancies.at_most_one_parameters(
    sets = [([0], 0., [1]), ([1, 2], 0.1, [])], x_of_q = [0, 1, 2])
  assert p.order == [1, 0, 2], p.order
  mt = flex.mersenne_twister(seed = 1)
  for trial in range(10):
    x = mt.random_double(size = 3)
    f, g, q = f_and_g(p, x)
    assert q[0]+q[1] <= 1+1.e-9 and q[1]+q[2]+0.1 <= 1+1.e-9
    x_ = x.deep_copy()
    p.set_x(q = q, x = x_)
    assert approx_equal(x_, x)
    eps = 1.e-6
    for i in range(3):
      fs = []
      for sign in [1, -1]:
        xs = x.deep_copy()
        xs[i] += sign*eps
        fs.append(f_and_g(p, xs)[0])
      assert approx_equal(g[i], (fs[0]-fs[1])/(2*eps), 1.e-6)
  # the other occupancy is exactly zero: its derivative has the term
  p = occupancies.at_most_one_parameters(sets = [([0], 0., [1])],
    x_of_q = [0, 1])
  g = p.gradients(x = flex.double([0.5, 0]), q = flex.double([0.5, 0]),
    gq = flex.double([1, 0]))
  assert approx_equal(g, [1, -0.5])
  # two occupancies that limit each other
  try:
    occupancies.at_most_one_parameters(
      sets = [([0], 0., [1]), ([1], 0., [0])], x_of_q = [0, 1])
  except AssertionError as e:
    assert str(e) == "at_most_one: occupancies limit each other"
  else: raise RuntimeError("Exception expected")

def exercise_alternative_water():
  """
  Two waters in different alternative conformations, 1.3 A apart, cannot be
  present at the same time. Each has its own occupancy and the data ask for
  0.9 and 0.8: they are refined such that the sum is one at most, which fits
  the data better than refinement without this constraint followed by
  scaling. Same for three waters in a row, where the middle one excludes
  both others.
  """
  def r_work(fmodels, model, occ):
    xrs = model.get_xray_structure().deep_copy_scatterers()
    xrs.set_occupancies(occ)
    fmodel = fmodels.fmodel_xray().deep_copy()
    fmodel.update_xray_structure(xray_structure = xrs, update_f_calc = True)
    return fmodel.r_work()
  model, fmodels, selections = get_model_and_fmodels(info = water_info,
    n_selections = (1,)*6)
  occupancies.manager(
    fmodels                  = fmodels,
    model                    = model,
    max_number_of_iterations = 50,
    number_of_macro_cycles   = 3,
    occupancy_max            = 1,
    occupancy_min            = 0,
    log                      = None)
  assert sorted(occupancies.at_most_one_sets(model = model,
    selections = selections)) == [
    ([0, 1], 0., []), ([3, 4], 0., []), ([4, 5], 0., [])]
  occ = model.get_xray_structure().scatterers().extract_occupancies()
  assert approx_equal(occ,
    fmodels.fmodel_xray().xray_structure.scatterers().extract_occupancies())
  assert approx_equal(occ, model.get_hierarchy().atoms().extract_occ())
  assert approx_equal(occ[5]+occ[6], 1, 1.e-6)
  assert occ[8]+occ[9] <= 1+1.e-6 and occ[9]+occ[10] <= 1+1.e-6
  # the model cannot have all the scattering that the data have, so the
  # water that is not limited is not exactly right either
  assert 0.6 < occ[7] < 0.85, occ[7]
  # refinement without the constraint, then scaling: a worse fit
  scaled = occ.deep_copy()
  for i, v in [(5, 0.9/1.7), (6, 0.8/1.7), (8, 0.7/1.3), (9, 0.6/1.3),
               (10, 0.5)]:
    scaled[i] = v
  r_constrained = r_work(fmodels, model, occ)
  r_scaled = r_work(fmodels, model, scaled)
  assert r_constrained < r_scaled - 1.e-4, (r_constrained, r_scaled)

def exercise_water_and_conformers():
  """
  Water that cannot be present at the same time as a conformer whose
  occupancy is refined in the same minimization: the water has what the
  conformer leaves, whatever that becomes, and the conformers still add up
  to one. No occupancy is changed after minimization.
  """
  from scitbx import matrix
  from mmtbx.regression import tst_ordered_solvent_altlocs as t
  def refine(lines_true, lines_start):
    model_true, model = t.get_model(lines_true), t.get_model(lines_start)
    # Direct summation: with FFT the structure factors depend on the
    # occupancies the sampling of atoms is set up with (those of the start),
    # so the minimum is not exactly where the data were calculated.
    f_obs = abs(model_true.get_xray_structure().structure_factors(
      d_min = 1.0, algorithm = "direct").f_calc())
    fmodel = mmtbx.f_model.manager(
      f_obs          = f_obs,
      r_free_flags   = f_obs.generate_r_free_flags(fraction = 0.1),
      xray_structure = model.get_xray_structure(),
      target_name    = "ls_wunit_k1")
    fmodel.sfg_params.algorithm = "direct"
    selections = occupancies.occupancy_selections(model = model)
    sets = occupancies.at_most_one_sets(model = model,
      selections = selections)
    model.set_refinement_flags(
      flags = mmtbx.refinement.refinement_flags.manager(
        occupancies = True, s_occupancies = selections))
    occupancies.manager(
      fmodels                  = mmtbx.fmodels(fmodel_xray = fmodel),
      model                    = model,
      max_number_of_iterations = 25,
      number_of_macro_cycles   = 1,
      occupancy_max            = 1,
      occupancy_min            = 0,
      log                      = None)
    return sets, list(model.get_hierarchy().atoms().extract_occ())[5:]
  # OG of Ser in conformers A and B, water (B) where OG of A is
  w = t.OGA + matrix.col((0,0,1.5))
  def ser_and_water(occ_a, occ_w):
    return t.ser_lines(occ_a = occ_a) + [t.hoh(1, w, altloc = "B", occ = occ_w)]
  # the conformer loses occupancy, the water gets it in the same refinement
  sets, occ = refine(ser_and_water(0.3, 0.7), ser_and_water(0.5, 0.5))
  assert sets == [([2], 0., [0])], sets
  assert approx_equal(occ, [0.3, 0.7, 0.7], 1.e-3)
  # the data ask for more than can be there
  sets, occ = refine(ser_and_water(0.5, 0.8), ser_and_water(0.5, 0.5))
  assert approx_equal(occ[0]+occ[1], 1, 1.e-6)
  assert approx_equal(occ[0]+occ[2], 1, 1.e-6)
  assert occ[2] > 0.5, occ
  # a water in two conformers (A, B) and a water (B) next to its A
  w1 = t.O + matrix.col((0,2.8,0))
  def waters(occ_a, occ_b, occ_w):
    def line(serial, xyz, altloc, occ, resseq):
      return t.atom_line(serial, " O  ", xyz, altloc = altloc, occ = occ,
        resname = "HOH", resseq = resseq, het = True)
    return t.ser_lines() + [
      line(101, w1, "A", occ_a, 101),
      line(102, w1 + matrix.col((0,0,3.0)), "B", occ_b, 101),
      line(103, w1 + matrix.col((1.3,0,0)), "B", occ_w, 102)]
  sets, occ = refine(waters(0.8, 0.2, 0.45), waters(0.5, 0.5, 0.5))
  assert sets == [([4], 0., [2])], sets
  assert approx_equal(occ[2]+occ[3], 1, 1.e-6)
  assert approx_equal(occ[2]+occ[4], 1, 1.e-6)
  assert occ[2] > 0.6 and occ[4] > 0.2, occ
  # three conformers of OG, water (A) where B and C are: B and C are never
  # there together, the water has what both leave
  ogc = t.OGB + matrix.col((0,0,2.0))
  w = (t.OGB+ogc)*0.5 + matrix.col((1.0,-0.6,0))
  def three(occ_w):
    return t.ser_lines()[:5] + [
      t.atom_line(6, " OG ", t.OGA, altloc = "A", occ = 0.4),
      t.atom_line(7, " OG ", t.OGB, altloc = "B", occ = 0.3),
      t.atom_line(8, " OG ", ogc, altloc = "C", occ = 0.3),
      t.hoh(1, w, altloc = "A", occ = occ_w)]
  sets, occ = refine(three(0.8), three(0.3))
  assert sets == [([3], 0., [1, 2])], sets
  assert approx_equal(sum(occ[:3]), 1, 1.e-6)
  assert approx_equal(occ[1]+occ[2]+occ[3], 1, 1.e-6)

if(__name__ == "__main__"):
  t0 = time.time()
  random.seed(0)
  flex.set_random_seed(0)
  exercise_gradients()
  exercise_refinement()
  exercise_precalculated()
  exercise_gradients_at_most_one()
  exercise_at_most_one_parameters()
  exercise_alternative_water()
  exercise_water_and_conformers()
  print("Time: %6.2f"%(time.time()-t0))
  print("OK")
