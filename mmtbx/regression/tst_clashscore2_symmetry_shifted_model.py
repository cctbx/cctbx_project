"""
mmtbx.validation.clashscore2 with count_symmetry_clashes=True for a model
that carries a shift (a program cut it into a box in memory): it is counted
at its place in the crystal, and what is reported as coordinates is in the
frame of the caller. The other tests of the option are in
tst_clashscore2_symmetry_clashes.py, those of a box without a crystal in
tst_clashscore2_symmetry_boxes.py.
"""
import json
from cctbx import crystal, sgtbx
from iotbx.data_manager import DataManager
import iotbx.phil
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out
from mmtbx.probe import Helpers
from mmtbx.validation import clashscore2 as cs2
from mmtbx.validation.regression.tst_probe2_symmetry_copies import (
  f2_str, atom_line, with_atoms)
from mmtbx.regression.tst_clashscore2_symmetry_clashes import (
  MATE, TWOFOLD, pair, cys_ensemble, mates, operator, lines_of, counted,
  cl_crystal, conformer)

def score(text, shift=None, width=45, original=None, box=None, **kw):
  """shift: the model is moved by it into a P 1 box of width x 45 x 45 A in
  memory, or into box; original: the cell to record as the one before the
  box."""
  dm = DataManager(["model"])
  dm.process_model_str("model", text)
  if shift is not None:
    if box is None:
      box = crystal.symmetry((width, 45, 45, 90, 90, 90), "P 1")
    dm.get_model().shift_model_and_set_crystal_symmetry(shift_cart=shift,
      crystal_symmetry=box, unit_cell_crystal_symmetry=original)
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  kw.setdefault("keep_hydrogens", True)
  return cs2.clashscore2(params, data_manager=dm, out=null_out(), **kw)

SHIFT = (10., 20., 30.)

def model_state(model):
  cs, ucs = model.crystal_symmetry(), model.unit_cell_crystal_symmetry()
  return (list(model.get_sites_cart()), tuple(model.shift_cart()),
    cs.unit_cell().parameters(), cs.space_group(),
    ucs.unit_cell().parameters(), ucs.space_group())

def shifted_and_not(text, **kw):
  """clashscore2 on text and on text shifted by SHIFT into a P 1 box in
  memory, its own cell kept as the cell of the crystal: both results. The
  shifted model the caller gave is as before the call."""
  kw.setdefault("count_symmetry_clashes", True)
  plain = score(text, **kw)
  dm = DataManager(["model"])
  dm.process_model_str("model", text)
  model = dm.get_model()
  model.shift_model_and_set_crystal_symmetry(shift_cart=SHIFT,
    crystal_symmetry=crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1"))
  before = model_state(model)
  assert before[1] == SHIFT and before[2] != before[4]
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  kw.setdefault("keep_hydrogens", True)
  shifted = cs2.clashscore2(params, data_manager=dm, out=null_out(), **kw)
  assert dm.get_model() is model
  assert model_state(model) == before
  return plain, shifted

def listed(result):
  """Per MODEL: the clashes without their points."""
  return dict((k, [(c.id_str(), operator(c), getattr(c, "weight", None),
    c.overlap, c.max_b_factor, c.probe_type, c.outlier) for c in v])
    for k, v in result.list_dict.items())

def assert_as_unshifted(plain, shifted, shift=SHIFT):
  """The clashes, their operators and weights and the scores of the
  shifted model are those of the model in the crystal; the clash points are
  in the frame of the caller."""
  assert listed(shifted) == listed(plain), (listed(shifted), listed(plain))
  for name in ("clashscore", "clashscore_b_cutoff", "clash_dict",
      "clash_dict_b_cutoff", "clash_dict_inside_model",
      "clash_dict_b_cutoff_inside_model", "n_outliers"):
    assert getattr(shifted, name) == getattr(plain, name), name
  assert [c.id_str() for c in shifted.results] == [
    c.id_str() for c in plain.results]
  for key in plain.list_dict:
    for a, b in zip(plain.list_dict[key], shifted.list_dict[key]):
      assert max(abs(y - x - d) for x, y, d in zip(a.xyz, b.xyz, shift)) \
        < 2.e-3, (a.xyz, b.xyz)
  for a, b in zip(plain.as_coot_data(), shifted.as_coot_data()):
    assert a[:3] == b[:3] and max(abs(y - x - d)
      for x, y, d in zip(a[3], b[3], shift)) < 2.e-3, (a, b)
  assert json.loads(shifted.as_JSON())["flat_results"] and [
    (d.get("target_symop"), d.get("weight")) for d in
    json.loads(shifted.as_JSON())["flat_results"]] == [
    (d.get("target_symop"), d.get("weight")) for d in
    json.loads(plain.as_JSON())["flat_results"]]

def saved_dots(result):
  return json.loads(result.probe_clashscore_manager.probe_json)[
    "flat_results"]

def assert_saved_dots_shifted(plain, shifted, case):
  """save_probe_output: the saved dots of a shifted model are in the frame
  of the caller, as the model with H and the clash points are. Each loc
  and spike is that of the model in the crystal plus the shift; nothing
  else of a dot differs."""
  u, v = saved_dots(plain), saved_dots(shifted)
  assert len(u) == len(v) > 0
  for a, b in zip(u, v):
    for key in ("loc", "spike"):
      assert max(abs(y - x - d) for x, y, d in zip(a[key], b[key], SHIFT)) \
        < 2.e-3, (case, key, a[key], b[key])
    assert dict((k, a[k]) for k in a if k not in ("loc", "spike")) == \
      dict((k, b[k]) for k in b if k not in ("loc", "spike")), (a, b)

def test_shifted_model():
  """A model that a program cut into a box in memory carries a shift and
  the cell of the crystal. Its clashes with mates are those of the model in
  the crystal, with the same operators and scores; the clash points are
  shifted, as the model is, and the saved dots. H kept and H added."""
  plain, shifted = shifted_and_not(f2_str, b_factor_cutoff=40,
    save_probe_output=True)
  assert len(mates(plain.list_dict[''])) == 1
  assert operator(mates(plain.list_dict[''])[0]) == MATE
  assert_as_unshifted(plain, shifted)
  assert_saved_dots_shifted(plain, shifted, "H kept")
  assert len(mates(shifted.list_dict[''])) == 1
  assert approx_equal(shifted.clashscore, 1000. / 29, eps=1.e-6)
  # two MODELs, the clash in the second: its point too is in the frame of
  # the caller
  plain, shifted = shifted_and_not(cys_ensemble((0.00, 0.5)))
  assert [len(plain.list_dict[k]) for k in sorted(plain.list_dict)] == [0, 1]
  assert_as_unshifted(plain, shifted)
  # the model with H is in the frame of the caller, the processed model in
  # the frame of the crystal
  plain, shifted = shifted_and_not(f2_str, keep_processed_model=True)
  for result, shift, cell in ((plain, None, 30.), (shifted, SHIFT, 45.)):
    h = result.hydrogenated_model
    assert h.shift_cart() is None if shift is None else \
      tuple(h.shift_cart()) == shift
    assert h.crystal_symmetry().unit_cell().parameters()[0] == cell
  assert approx_equal(
    shifted.hydrogenated_model.get_sites_cart().as_double(),
    (plain.hydrogenated_model.get_sites_cart() + SHIFT).as_double(),
    eps=1.e-6)
  p = shifted.processed_model
  assert p.crystal_symmetry().unit_cell().parameters()[0] == 30.
  assert approx_equal(p.get_sites_cart().as_double(),
    plain.processed_model.get_sites_cart().as_double(), eps=1.e-6)
  assert approx_equal(shifted.processed_master.get_sites_cart().as_double(),
    plain.processed_master.get_sites_cart().as_double(), eps=1.e-6)
  # H added, with the mates in view: Ser OG and Asp OD2 of the mate stay
  # 2.14 A apart
  plain, shifted = shifted_and_not(f2_str, keep_hydrogens=False,
    save_probe_output=True)
  assert len(mates(plain.list_dict[''])) >= 1, lines_of(plain.list_dict[''])
  assert_as_unshifted(plain, shifted)
  assert_saved_dots_shifted(plain, shifted, "H added")
  assert approx_equal(
    shifted.hydrogenated_model.get_sites_cart().as_double(),
    (plain.hydrogenated_model.get_sites_cart() + SHIFT).as_double(),
    eps=1.e-3)
  assert tuple(shifted.hydrogenated_model.shift_cart()) == SHIFT
  print("test_shifted_model OK")

# f2 and three atoms of an Ala 18 A from the twofold of the clash
f2_far_ala = with_atoms(f2_str,
  atom_line(40, " N", "ALA", "D", (29.45, 10, 28), "N"),
  atom_line(41, " CA", "ALA", "D", (28, 10, 28), "C"),
  atom_line(42, " CB", "ALA", "D", (27.5, 11.4, 28.3), "C"))

def boxed_with_restraints(text, cushion=5.):
  """The model of text with restraints, then cut into a tight P 1 box in
  memory with CA of Ala D at its centre: (data manager, shift). In the
  fractional coordinates of the box this atom is on a twofold of the
  crystal's space group, which is what stopped the move back."""
  dm = DataManager(["model"])
  dm.process_model_str("model", text)
  model = dm.get_model()
  model.process(make_restraints=True)
  centre, = [a.xyz for a in model.get_hierarchy().atoms()
    if a.name == " CA " and a.parent().resname == "ALA"]
  sites = model.get_sites_cart()
  half = [max(c - lo, hi - c) + cushion
    for c, lo, hi in zip(centre, sites.min(), sites.max())]
  shift = tuple(h - c for h, c in zip(half, centre))
  model.shift_model_and_set_crystal_symmetry(shift_cart=shift,
    crystal_symmetry=crystal.symmetry(
      tuple(2 * h for h in half) + (90, 90, 90), "P 1"))
  assert model.get_restraints_manager() is not None
  return dm, shift

def test_boxed_model_that_has_restraints():
  """A model in P 1 2 1 that was processed with restraints and then cut
  into a tight P 1 box: counted as the same model without the box. The
  restraints of the model the caller gave stay. With the mates counted,
  and with the mates only in view of the H placement."""
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  for kw in (dict(keep_hydrogens=True, count_symmetry_clashes=True),
             dict(keep_hydrogens=False, count_symmetry_clashes=True),
             dict(keep_hydrogens=False, include_symmetric_copies=True)):
    plain = score(f2_far_ala, **kw)
    dm, shift = boxed_with_restraints(f2_far_ala)
    model = dm.get_model()
    before = model_state(model)
    grm = model.get_restraints_manager()
    shifted = cs2.clashscore2(params, data_manager=dm, out=null_out(), **kw)
    assert model_state(model) == before, kw
    assert model.get_restraints_manager() is grm, kw
    if kw.get("count_symmetry_clashes"):
      assert len(mates(plain.list_dict[''])) == 1, kw
      assert_as_unshifted(plain, shifted, shift)
    else:
      assert listed(shifted) == listed(plain), kw
      assert shifted.clashscore == plain.clashscore, kw
    assert approx_equal(
      shifted.hydrogenated_model.get_sites_cart().as_double(),
      (plain.hydrogenated_model.get_sites_cart() + shift).as_double(),
      eps=1.e-3), kw
  print("test_boxed_model_that_has_restraints OK")

def test_shifted_model_own_image_and_occupancy():
  """Shifted as in the crystal: an atom with its own image across the
  twofold counts one half; at an occupancy sum of 1 the contact is left
  out."""
  one = cl_crystal([(1.2, 5, 0)])
  plain, shifted = shifted_and_not(conformer(one, "C", 0.6, "A"))
  found = shifted.list_dict['']
  assert len(found) == 1 and found[0].weight == 0.5, lines_of(found)
  assert operator(found[0]) == TWOFOLD
  assert "[weight 0.5]" in found[0].format_old()
  assert approx_equal(shifted.clashscore, 125.)
  assert_as_unshifted(plain, shifted)
  # the point of the clash: between the Cl at x = 1.2 and its image at
  # x = -1.2 in the crystal, shifted
  x, y, z = found[0].xyz
  assert abs(x - 10) < 1.2 and abs(y - 25) < 0.3 and abs(z - 30) < 0.3, \
    found[0].xyz
  off = score(conformer(one, "C", 0.5, "A"), shift=SHIFT,
    count_symmetry_clashes=True)
  assert off.list_dict[''] == [] and off.clashscore == 0
  assert counted(off, {'': True})
  print("test_shifted_model_own_image_and_occupancy OK")

def score_model(model, keep_hydrogens=True):
  """The model as it is, in memory, with the mates counted."""
  dm = DataManager(["model"])
  dm.add_model("model", model)
  params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  return cs2.clashscore2(params, data_manager=dm, out=null_out(),
    keep_hydrogens=keep_hydrogens, count_symmetry_clashes=True)

def again(result):
  """A second call, on the model with H that the first returned."""
  return score_model(result.hydrogenated_model)

def cells_of(model):
  """The first cell edge of the working cell and of the original one"""
  return tuple(None if cs is None else cs.unit_cell().parameters()[0]
    for cs in (model.crystal_symmetry(), model.unit_cell_crystal_symmetry()))

def test_zero_shift_with_another_cell():
  """A model in a box with a shift of zero and the cell of the crystal as
  its original cell: counted in the crystal, and the model that is returned
  still has that cell, so that a second call counts the same."""
  for keep in (True, False):
    r = score(f2_str, shift=(0., 0., 0.), count_symmetry_clashes=True,
      keep_hydrogens=keep)
    for result in (r, again(r)):
      assert approx_equal(result.clashscore, 1000. / 29, eps=1.e-6), keep
      found = mates(result.list_dict[''])
      assert len(found) == 1 and operator(found[0]) == MATE, keep
      h = result.hydrogenated_model
      assert tuple(h.shift_cart()) == (0, 0, 0), keep
      assert cells_of(h) == (45., 30.), (keep, cells_of(h))
      assert h.unit_cell_crystal_symmetry().space_group() == \
        sgtbx.space_group_info("P 1 2 1").group(), keep
  print("test_zero_shift_with_another_cell OK")

REAL_P1 = "CRYST1   10.000   45.000   45.000  90.00  90.00  90.00 P 1\n"

def test_zero_shift_with_a_cell_near_the_working_cell():
  """A shift of zero and a working cell that differs from the cell of the
  crystal by under 1 % in one edge: counted in the crystal, also in a
  second call. The mate moves with the edge, and with it the overlap."""
  near = crystal.symmetry((30.27, 30, 30, 90, 90, 90), "P 1 2 1")
  for text, kw, expected, line, edges in (
      (f2_str, dict(box=near), 1000. / 29,
        " A   1  SER  OG   B   1  ASP  OD2 :0.618 (-x+1,y,-z+1)",
        (30.27, 30.)),
      (pair(7.05, cell=REAL_P1), dict(width=10.08), 500.,
        " A   1  ALA  CB   B   1  ALA  CB  :0.439 (x-1,y,z)", (10.08, 10.))):
    for keep in (True, False):
      r = score(text, shift=(0., 0., 0.), count_symmetry_clashes=True,
        keep_hydrogens=keep, **kw)
      for i_call, result in enumerate((r, again(r))):
        case = (line, keep, i_call)
        assert approx_equal(result.clashscore, expected, eps=1.e-6), case
        found = lines_of(mates(result.list_dict['']))
        assert found == [line], (case, found)
        h = result.hydrogenated_model
        assert h.shift_cart() is not None, case
        assert tuple(h.shift_cart()) == (0, 0, 0), case
        assert max(abs(x - y) for x, y in zip(cells_of(h), edges)) < 1.e-6, (
          case, cells_of(h))
  print("test_zero_shift_with_a_cell_near_the_working_cell OK")

if __name__ == "__main__":
  test_shifted_model()
  test_boxed_model_that_has_restraints()
  test_shifted_model_own_image_and_occupancy()
  test_zero_shift_with_another_cell()
  test_zero_shift_with_a_cell_near_the_working_cell()
  print("OK")
