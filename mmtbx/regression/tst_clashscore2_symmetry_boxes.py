"""
mmtbx.validation.clashscore2 with count_symmetry_clashes=True for a model in
a box in memory that has no crystal, or no working cell: a box is not taken
for a crystal, and the CRYST1 1 1 1 placeholder is never the working cell.
The other tests of the option are in tst_clashscore2_symmetry_clashes.py
and tst_clashscore2_symmetry_shifted_model.py.
"""
import json
import os
import shutil
import tempfile
from cctbx import crystal
from iotbx.data_manager import DataManager
import iotbx.pdb
import mmtbx.model
from mmtbx.regression.tst_clashscore2_symmetry_clashes import (
  PLACEHOLDER, pair, lines_of)
from mmtbx.regression.tst_clashscore2_symmetry_shifted_model import (
  REAL_P1, score, score_model, again, cells_of)

def score_and_flag(result):
  return (round(result.clashscore, 2), json.loads(result.as_JSON())[
    "summary_results"][""]["symmetry_clashes_counted"])

def test_box_is_not_a_crystal():
  """A model without a cell (none, or the CRYST1 1 1 1 placeholder) that a
  program put into a box in memory has no mates, whatever the box: two CB
  7.5 A apart are 2.5 A apart across a box of 10 A. A P 1 crystal with that
  cell has the clash. As for the model as read, and in a second call on the
  model that is returned, which has the box as its working cell and not as
  its original one. Each cell with the box that can show a fault: 10 A wide
  where there is no crystal (a box taken for the crystal gives the clash),
  45 A for the crystal; one wide box without a crystal for the flag, which
  a score of zero does not show."""
  one = crystal.unit_crystal_symmetry()
  shift = (1., 2., 3.)
  none, clash = (0., False), (500., True)
  # cell of the file, original cell in memory, expected, first edge of the
  # original cell that is returned, then (H kept, box width, second call,
  # the same box with a shift of zero)
  for cell, original, expected, edge, runs in (
      ("", None, none, 1., ((True, 10, True, True), (True, 45, False, False),
        (False, 10, True, False))),
      (PLACEHOLDER, None, none, 1., ((True, 10, False, False),)),
      ("", one, none, 1., ((False, 10, False, True),)),
      (REAL_P1, None, clash, 10., ((True, 45, True, False),))):
    text = pair(7.5, cell=cell)
    as_read = {}
    for keep, width, second, zero in runs:
      case = (cell, original is None, keep, width)
      kw = dict(count_symmetry_clashes=True, keep_hydrogens=keep,
        keep_processed_model=True)
      if keep not in as_read:
        as_read[keep] = score(text, **kw)
        assert score_and_flag(as_read[keep]) == expected, case
      working = as_read[keep].processed_model.crystal_symmetry()
      r = score(text, shift=shift, width=width, original=original, **kw)
      assert score_and_flag(r) == expected, (case, score_and_flag(r))
      assert lines_of(r.list_dict['']) == lines_of(as_read[keep].list_dict[''])
      # probe2 gets the model in the cell that the model as read has
      assert r.processed_model.crystal_symmetry().is_similar_symmetry(
        working), (case, str(r.processed_model.crystal_symmetry()))
      h = r.hydrogenated_model
      assert tuple(h.shift_cart()) == shift, case
      assert cells_of(h) == (width, edge), (case, cells_of(h))
      if second:
        r = again(r)
        assert score_and_flag(r) == expected, (case, score_and_flag(r))
        assert cells_of(r.hydrogenated_model) == (width, edge), case
      if zero:
        r = score(text, shift=(0., 0., 0.), width=width, original=original,
          **kw)
        assert score_and_flag(r) == expected, (case, score_and_flag(r))
        assert score_and_flag(again(r)) == expected, case
  print("test_box_is_not_a_crystal OK")

def test_model_without_working_cell():
  """A model in memory with a shift of zero and no working cell. What the
  reduce2 program returns for a model without a cell is one, with the
  CRYST1 1 1 1 placeholder as its original cell: no mates. The same with
  no cell at all. With a crystal as the original cell the mates count."""
  from mmtbx.regression import tst_reduce2_no_symmetry as no_symmetry
  made = []
  def from_reduce2():
    if not made:
      cwd = os.getcwd()
      tmp = tempfile.mkdtemp()
      try:
        os.chdir(tmp)
        made.append(no_symmetry.run_prog("placeholder",
          no_symmetry.cryst1_placeholder + no_symmetry.pdb_str,
          ["output.write_files=False"]).get_results().model)
      finally:
        os.chdir(cwd)
        shutil.rmtree(tmp)
    return made[0].deep_copy()
  def cb_pair():
    dm = DataManager(["model"])
    dm.process_model_str("model", pair(7.5, cell=""))
    return dm.get_model()
  def no_cell():
    model = cb_pair()
    model.set_shift_cart((0., 0., 0.))
    return model
  def crystal_only():
    model = cb_pair()
    model.set_unit_cell_crystal_symmetry(
      crystal.symmetry((10, 45, 45, 90, 90, 90), "P 1"))
    return model
  for make, expected, cells, keeps in (
      (from_reduce2, (0., False), (None, 1.), (True, False)),
      (no_cell, (0., False), (None, None), (False,)),
      (crystal_only, (500., True), (None, 10.), (True,))):
    for keep in keeps:
      case = (make.__name__, keep)
      model = make()
      assert model.shift_cart() is not None, case
      assert tuple(model.shift_cart()) == (0, 0, 0), case
      assert cells_of(model) == cells, (case, cells_of(model))
      r = score_model(model, keep_hydrogens=keep)
      assert score_and_flag(r) == expected, (case, score_and_flag(r))
      assert score_and_flag(again(r)) == expected, case
      # the model that was given is as it was
      assert cells_of(model) == cells, (case, cells_of(model))
  print("test_model_without_working_cell OK")

class _cell_of_1_a(Exception): pass

class no_tiny_cell_with_restraints(object):
  """While it is active, set_crystal_symmetry_and_sites_cart() of the model
  class raises instead of giving a model with restraints a cell with an edge
  under 2 A: the pair proxies would be built in it (gigabytes)."""
  def __enter__(self):
    cls = mmtbx.model.manager
    self.method = method = cls.set_crystal_symmetry_and_sites_cart
    def guarded(model, crystal_symmetry, sites_cart):
      if (crystal_symmetry is not None
          and crystal_symmetry.unit_cell() is not None
          and min(crystal_symmetry.unit_cell().parameters()[:3]) < 2
          and model.get_restraints_manager() is not None):
        raise _cell_of_1_a()
      return method(model, crystal_symmetry, sites_cart)
    cls.set_crystal_symmetry_and_sites_cart = guarded
  def __exit__(self, *args):
    mmtbx.model.manager.set_crystal_symmetry_and_sites_cart = self.method

def test_processed_model_without_crystal():
  """A boxed model with restraints whose original cell is the placeholder:
  the placeholder never becomes the working cell on the way. For a model
  that is given so, and for the model that is returned, processed and
  scored again."""
  one = crystal.unit_crystal_symmetry()
  box = crystal.symmetry((14, 45, 45, 90, 90, 90), "P 1")
  shift = (1., 2., 3.)
  def boxed(original):
    dm = DataManager(["model"])
    dm.process_model_str("model", pair(7.5, cell=""))
    model = dm.get_model()
    model.shift_model_and_set_crystal_symmetry(shift_cart=shift,
      crystal_symmetry=box, unit_cell_crystal_symmetry=original)
    return model
  def given():
    return boxed(one)
  def returned():
    return score_model(boxed(None)).hydrogenated_model
  method = mmtbx.model.manager.set_crystal_symmetry_and_sites_cart
  for make in (given, returned):
    model = make()
    model.process(make_restraints=True)
    assert model.get_restraints_manager() is not None
    assert cells_of(model) == (14., 1.), (make.__name__, cells_of(model))
    with no_tiny_cell_with_restraints():
      r = score_model(model)
    assert score_and_flag(r) == (0., False), (make.__name__,
      score_and_flag(r))
    for m in (model, r.hydrogenated_model):
      assert tuple(m.shift_cart()) == shift, make.__name__
      assert cells_of(m) == (14., 1.), (make.__name__, cells_of(m))
  assert mmtbx.model.manager.set_crystal_symmetry_and_sites_cart is method
  print("test_processed_model_without_crystal OK")

def test_missing_box_with_nonzero_shift():
  """A model with a recorded shift that is not zero, no working cell and
  no crystal (no original cell, or the CRYST1 1 1 1 placeholder): no
  mates, and the model that is returned is at the place of the one given,
  with a box as working cell and the placeholder as original cell. With a
  crystal as original cell the mates count."""
  one = crystal.unit_crystal_symmetry()
  real = crystal.symmetry((10, 45, 45, 90, 90, 90), "P 1")
  shift = (1., 2., 3.)
  cb_sites = [(1., 7., 3.), (8.5, 7., 3.)]
  def cb(model):
    return [a.xyz for a in model.get_hierarchy().atoms()
      if a.name.strip() == "CB"]
  def same_sites(model):
    sites = cb(model)
    if len(sites) != len(cb_sites):
      return False
    return max(abs(x - y) for a, b in zip(sites, cb_sites)
      for x, y in zip(a, b)) < 1.e-6
  for original, keep, expected, edge in ((None, True, (0., False), 1.),
      (one, False, (0., False), 1.), (real, True, (500., True), 10.)):
    case = (original is None or original.unit_cell().parameters()[0], keep)
    hierarchy = iotbx.pdb.input(source_info=None,
      lines=pair(7.5, cell="").splitlines()).construct_hierarchy()
    hierarchy.atoms().set_xyz(
      hierarchy.atoms().extract_xyz() + shift)
    model = hierarchy.as_model_manager(crystal_symmetry=None,
      force_no_crystal_symmetry=True, shift_cart=shift,
      unit_cell_crystal_symmetry=original)
    given = (cells_of(model), tuple(model.shift_cart()))
    assert given[0][0] is None and same_sites(model), case
    r = score_model(model, keep_hydrogens=keep)
    for result in (r, again(r)):
      assert score_and_flag(result) == expected, (case,
        score_and_flag(result))
      h = result.hydrogenated_model
      assert tuple(h.shift_cart()) == shift, case
      assert cells_of(h)[0] is not None and cells_of(h)[0] > 2, case
      assert cells_of(h)[1] == edge, (case, cells_of(h))
      assert same_sites(h), (case, cb(h))
    # the model that was given is as it was
    assert (cells_of(model), tuple(model.shift_cart())) == given, case
    assert same_sites(model), case
  print("test_missing_box_with_nonzero_shift OK")

if __name__ == "__main__":
  test_box_is_not_a_crystal()
  test_model_without_working_cell()
  test_processed_model_without_crystal()
  test_missing_box_with_nonzero_shift()
  print("OK")
