"""
Small fixes in iotbx.map_model_manager, one test function per fix.

half_maps  write_map with the default map_id ('map_manager') writes the
  average of the half maps when only half maps were supplied, without the
  full map being requested first. The average is not stored, so a later
  write reflects changes to the half maps, and write_map without a file
  name does nothing.
  A manager made from two 8^3 half maps (random values, different in each)
  has no full map. write_map(None) calculates no average and stores no full
  map. write_map('full.ccp4') writes (half 1 + half 2) / 2 and stores no
  full map; write_map for another missing map_id writes nothing. After the
  second half map is replaced, a second write_map writes the new average.
  The half maps are not changed by writing. With one half map left, nothing
  is written.
box_map_id  extract_all_maps_around_density and
  box_all_maps_around_density_and_shift_origin with map_id naming a map
  other than map_manager box around the density of that map and apply the
  same box to every map.
  A 32^3 P1 map_manager has a 5^3 block of value 10 at grid points 4-8
  (sum 1250) and a map 'reference' a 5^3 block of value 20 at 21-25 (sum
  2500). Boxing around 'reference', extracted or in place, keeps all of its
  block (sum 2500); map_manager has the same box (size and origin shift),
  which leaves out its own block (sum 0), and is still the map that
  get_any_map_manager() returns. map_id=None boxes around map_manager
  (sum 1250 kept). An unknown map_id is an error.
map_rmse_model  get_map_rmse with a model supplied by the caller works on a
  copy. The B values of the supplied model are unchanged, and a model in
  another frame than the map (the model before boxing, given to the boxed
  manager) keeps its coordinates and its shift.
local_fsc_ids  local_fsc with a model and no half maps compares the map
  named by map_id with a map calculated from the model named by model_id.
  A manager has map_manager (model density plus noise), 'other_map' (the
  same with ten times the noise), its model and 'moved_model' (the same
  atoms moved by 1.5 A). local_fsc(map_id = 'other_map') and
  local_fsc(model_id = 'moved_model') each give a local resolution more
  than 1 A coarser than local_fsc(), and after the call with 'moved_model'
  the stored 'model_map' matches 'moved_model', not the default model.
  A map stored as 'model_map' and given as map_id is compared and kept, and
  model_id works when the manager has no default model.
superpose_wrapping  superposed_map_manager_from_other takes the values of
  a wrapping map periodically.
  A map in a triclinic cell (8 x 10 x 12 grid) superposed on itself: with
  a translation of one cell edge a wrapping map is unchanged; with half the
  a edge a wrapping map is the map moved by four grid points along a, and a
  map that does not wrap is zero where the moved map is not defined. It is
  the wrapping of the other map that counts, in both directions: a map that
  does not wrap, superposed from a wrapping copy moved by one cell edge,
  gets the values of the copy; a wrapping map superposed from a copy that
  does not wrap is zero where the copy is not defined. With a rotation of
  90 degrees about z (a square cell, 8 x 8 x 12 grid) and a shift of half
  the a edge, a wrapping map gives the rotated and shifted map at every
  grid point.
Each function can be run alone:
  libtbx.python tst_map_model_manager_small_fixes.py box_map_id
"""
import os, random, sys
from io import StringIO
from scitbx.array_family import flex

def _symmetry():
  from cctbx import crystal
  return crystal.symmetry(unit_cell = (16, 16, 16, 90, 90, 90),
    space_group_symbol = "P1")

def _random_data(seed):
  rnd = random.Random(seed)
  data = flex.double([rnd.random() for i in range(512)])
  data.reshape(flex.grid(8, 8, 8))
  return data

def _half_map(seed):
  from iotbx.map_manager import map_manager
  return map_manager(map_data = _random_data(seed), unit_cell_grid = (8, 8, 8),
    unit_cell_crystal_symmetry = _symmetry(), wrapping = False)

def _write_and_compare(mmm, file_name, expected):
  from iotbx.map_manager import map_manager
  if os.path.isfile(file_name):
    os.remove(file_name)
  mmm.write_map(file_name)
  assert os.path.isfile(file_name), "no file written"
  written = map_manager(file_name).map_data().as_1d()
  diff = flex.max(flex.abs(written - expected.as_1d()))
  print("half_maps: wrote %s, max difference from average %.2e" % (
    file_name, diff))
  assert diff < 1.e-5, diff

def exercise_half_maps():
  """Default write_map with half maps only writes their current average."""
  from iotbx.map_model_manager import map_model_manager
  h1, h2 = _half_map(1), _half_map(2)
  d1, d2 = h1.map_data().deep_copy(), h2.map_data().deep_copy()
  mmm = map_model_manager(map_manager_1 = h1, map_manager_2 = h2)
  mmm.set_log(StringIO())
  assert mmm.map_dict().get("map_manager") is None, "full map at start"
  calls = []  # no file name: no average calculated, nothing stored
  average = mmm._average_of_half_maps
  mmm._average_of_half_maps = lambda: calls.append(1) or average()
  mmm.write_map(None)
  del mmm._average_of_half_maps
  assert not calls, "half-map average calculated without a file name"
  assert mmm.map_dict().get("map_manager") is None, "average stored"
  other = "tst_write_map_half_maps_other.ccp4"  # another id: no average
  if os.path.isfile(other):
    os.remove(other)
  mmm.write_map(other, map_id = "map_manager_3")
  assert not os.path.isfile(other), "average written for another map_id"
  _write_and_compare(mmm, "tst_write_map_half_maps_full.ccp4", (d1 + d2) * 0.5)
  assert mmm.map_dict().get("map_manager") is None, "average stored"
  assert flex.max(flex.abs(mmm.map_dict()["map_manager_1"].map_data() - d1)
    ) == 0, "half map 1 changed"
  assert flex.max(flex.abs(mmm.map_dict()["map_manager_2"].map_data() - d2)
    ) == 0, "half map 2 changed"
  d3 = _random_data(3)  # replace the second half map
  mmm.map_dict()["map_manager_2"].set_map_data(map_data = d3.deep_copy())
  _write_and_compare(mmm, "tst_write_map_half_maps_full_2.ccp4",
    (d1 + d3) * 0.5)
  # With one half map left there is no full map to write
  mmm.remove_map_manager_by_id("map_manager_2")
  one_half = "tst_write_map_half_maps_one_half.ccp4"
  if os.path.isfile(one_half):
    os.remove(one_half)
  mmm.write_map(one_half)
  assert not os.path.isfile(one_half), "full map written from one half map"

def _box_manager(extra_ids = ()):
  from cctbx import crystal
  from iotbx.map_manager import map_manager
  from iotbx.map_model_manager import map_model_manager
  cs = crystal.symmetry(unit_cell = (32, 32, 32, 90, 90, 90),
    space_group_symbol = "P1")
  def make_map(start, value):
    data = flex.double(flex.grid(32, 32, 32), 0)
    for i in range(start, start + 5):
      for j in range(start, start + 5):
        for k in range(start, start + 5):
          data[i, j, k] = value
    return map_manager(map_data = data, unit_cell_grid = (32, 32, 32),
      unit_cell_crystal_symmetry = cs, wrapping = False)
  mmm = map_model_manager(map_manager = make_map(4, 10),
    extra_map_manager_list = [make_map(21, 20)] + [
      make_map(12, 5) for id in extra_ids],
    extra_map_manager_id_list = ["reference"] + list(extra_ids))
  mmm.set_log(StringIO())
  return mmm

def _check_box(test, boxed):
  ref = boxed.get_map_manager_by_id("reference")
  mm = boxed.map_manager()
  ref_sum = flex.sum(ref.map_data().as_1d())
  mm_sum = flex.sum(mm.map_data().as_1d())
  print("box_map_id %s: reference sum %s, map_manager sum %s, box %s" % (
    test, ref_sum, mm_sum, ref.map_data().all()))
  assert ref_sum == 2500, (test, "reference density lost", ref_sum)
  assert mm_sum == 0, (test, "not boxed around the reference", mm_sum)
  assert ref.map_data().all() == mm.map_data().all(), (test, "box sizes")
  assert ref.shift_cart() == mm.shift_cart(), (test, "origin shifts")
  assert boxed.get_any_map_manager() is mm, (test,
    "map_manager is not the first map")

def exercise_box_map_id():
  """Boxing around density uses the map named by map_id."""
  kw = dict(box_cushion = 0, threshold = 0.05, get_half_height_width = False,
    soft_mask_around_edges = False)
  _check_box("extract", _box_manager().extract_all_maps_around_density(
    map_id = "reference", **kw))
  masked = _box_manager().extract_all_maps_around_density(
    map_id = "reference", box_cushion = 0, soft_mask_around_edges = True)
  assert masked.get_any_map_manager() is masked.map_manager(), (
    "soft mask: map_manager is not the first map")
  assert "mask" in masked.map_id_list(), "soft mask: mask map lost"
  mmm = _box_manager()
  mmm.box_all_maps_around_density_and_shift_origin(map_id = "reference",
    **kw)
  _check_box("in_place", mmm)
  # A map whose id sorts before 'map_manager': every map is boxed alike
  #  and map_manager is still the first map
  for test in ("extract", "in_place"):
    mmm = _box_manager(extra_ids = ("aaa", "zzz"))
    if test == "extract":
      boxed = mmm.extract_all_maps_around_density(map_id = "reference", **kw)
    else:
      mmm.box_all_maps_around_density_and_shift_origin(map_id = "reference",
        **kw)
      boxed = mmm
    _check_box("%s with aaa, zzz" %(test), boxed)
    ids = list(boxed.map_id_list())
    print("box_map_id %s: map ids %s" %(test, ids))
    assert ids == ["map_manager", "reference", "aaa", "zzz"], ids
    for id in ("aaa", "zzz"):
      other = boxed.get_map_manager_by_id(id)
      assert flex.sum(other.map_data().as_1d()) == 0, (test, id)
      assert other.map_data().all() == boxed.map_manager().map_data().all()
      assert other.shift_cart() == boxed.map_manager().shift_cart(), (test, id)
  default = _box_manager().extract_all_maps_around_density(map_id = None,
    **kw)
  assert flex.sum(default.map_manager().map_data().as_1d()) == 1250, (
    "map_id=None: not boxed around map_manager")
  try:
    _box_manager().extract_all_maps_around_density(map_id = "unknown", **kw)
  except AssertionError as e:
    assert str(e) == "No map with id 'unknown'", str(e)
  else:
    raise AssertionError("no error for an unknown map_id")

def exercise_map_rmse_model():
  """get_map_rmse with a model supplied by the caller leaves that model
  unchanged: its B values, and for a model in another frame than the map
  its coordinates and shift."""
  from iotbx.map_model_manager import map_model_manager
  from libtbx.utils import null_out
  mmm = map_model_manager(log = null_out())
  mmm.generate_map(d_min = 3, n_residues = 20)
  expected = mmm.get_map_rmse()
  supplied = mmm.model().deep_copy()
  supplied.set_b_iso(flex.double(supplied.get_sites_cart().size(), 80.))
  b_before = list(supplied.get_b_iso())
  mmm.get_map_rmse(model = supplied)
  b_change = max(abs(a - b) for a, b in zip(supplied.get_b_iso(), b_before))
  assert b_change == 0, "B values of the supplied model changed by up to %s" % (
    b_change)
  own = mmm.get_map_rmse(model = mmm.model())
  assert abs(own.map_rmse - expected.map_rmse) < 1.e-6, (
    "map_rmse with the manager's model supplied", own.map_rmse,
    "expected", expected.map_rmse)
  # a model in the frame before boxing, given to the boxed manager
  unboxed = mmm.model().deep_copy()
  sites_before = unboxed.get_sites_cart().deep_copy()
  shift_before = unboxed.shift_cart()
  boxed = mmm.extract_all_maps_around_model()
  boxed.set_log(null_out())
  boxed.get_map_rmse(model = unboxed)
  moved = flex.max((unboxed.get_sites_cart() - sites_before).norms())
  assert moved == 0, (
    "coordinates of the supplied model moved by up to %.3f A" % moved)
  assert unboxed.shift_cart() == shift_before, (
    "shift of the supplied model", unboxed.shift_cart(), "was", shift_before)

def exercise_local_fsc_ids():
  """local_fsc with a model and no half maps uses the map named by map_id
  and the model named by model_id."""
  from iotbx.map_model_manager import map_model_manager
  from libtbx.utils import null_out

  def get_manager():
    mmm = map_model_manager(log = null_out())
    mmm.generate_map(d_min = 3, n_residues = 20)
    mmm.set_resolution(3)
    # two maps: model density with noise, and with ten times that noise
    model_density = mmm.map_manager().deep_copy()
    for map_id, noise, seed in (("map_manager", 10, 23412),
        ("other_map", 100, 887241)):
      mm = model_density.deep_copy()
      mm.randomize(random_seed = seed, d_min = 3,
        high_resolution_fourier_noise_fraction = noise,
        low_resolution_noise_cutoff = 5)
      mmm.add_map_manager_by_id(mm, map_id)
    moved_model = mmm.model().deep_copy()
    moved_model.set_sites_cart(moved_model.get_sites_cart() + (1.5, 0, 0))
    mmm.add_model_by_id(moved_model, "moved_model")
    return mmm

  def mean_local_resolution(**kw):
    mmm = get_manager()
    local_resolution = mmm.local_fsc(n_boxes = 1, nproc = 1, **kw)
    assert local_resolution is not None, ("no local resolution map", kw)
    return mmm, local_resolution.map_data().as_1d().min_max_mean().mean

  mmm, default = mean_local_resolution()
  mmm, other_map = mean_local_resolution(map_id = "other_map")
  print("local_fsc_ids: local resolution %.2f A with map_manager, %.2f A "
    "with map_id = 'other_map'" % (default, other_map))
  assert other_map > default + 1, (
    "local_fsc(map_id = 'other_map') gives %.2f A, not more than 1 A "
    "coarser than the %.2f A of the less noisy map_manager" % (
    other_map, default))
  mmm, moved = mean_local_resolution(model_id = "moved_model")
  cc_default_model = mmm.map_model_cc(map_id = "model_map",
    model_id = "model")
  cc_moved_model = mmm.map_model_cc(map_id = "model_map",
    model_id = "moved_model")
  print("local_fsc_ids: local resolution %.2f A with model_id = "
    "'moved_model'; model_map CC to 'model' %.2f, to 'moved_model' %.2f" % (
    moved, cc_default_model, cc_moved_model))
  assert cc_moved_model > cc_default_model, (
    "model_map after local_fsc(model_id = 'moved_model') matches the "
    "default model (CC %.2f) better than 'moved_model' (CC %.2f)" % (
    cc_default_model, cc_moved_model))
  assert moved > default + 1, (
    "local_fsc(model_id = 'moved_model') gives %.2f A, not more than 1 A "
    "coarser than the %.2f A with the default model" % (moved, default))
  # a map named 'model_map' can be the map that is compared: it is not
  #  replaced by the calculated map
  mmm = get_manager()
  noisy = mmm.get_map_manager_by_id("other_map")
  mmm.add_map_manager_by_id(noisy.deep_copy(), "model_map")
  local_resolution = mmm.local_fsc(n_boxes = 1, nproc = 1,
    map_id = "model_map")
  assert local_resolution is not None
  as_model_map = local_resolution.map_data().as_1d().min_max_mean().mean
  assert abs(as_model_map - other_map) < 1.e-3, (as_model_map, other_map)
  assert mmm.get_map_manager_by_id("model_map").map_data().as_1d().all_eq(
    noisy.map_data().as_1d())
  # a model named by model_id is used when there is no default model
  mmm = get_manager()
  moved_model = mmm.get_model_by_id("moved_model")
  mmm.remove_model_by_id("model")
  assert mmm.model() is None
  local_resolution = mmm.local_fsc(n_boxes = 1, nproc = 1,
    model_id = "moved_model")
  assert local_resolution is not None
  only_named = local_resolution.map_data().as_1d().min_max_mean().mean
  assert abs(only_named - moved) < 1.e-3, (only_named, moved)

def exercise_superpose_wrapping():
  """superposed_map_manager_from_other takes the values of a wrapping map
  periodically."""
  import math
  from cctbx import crystal
  from iotbx.map_manager import map_manager
  from iotbx.map_model_manager import map_model_manager
  from libtbx import group_args
  from libtbx.utils import null_out
  from scitbx import matrix
  n = (8, 10, 12)
  symmetry = crystal.symmetry((20, 25, 30, 80, 95, 105), "P1")
  data = flex.double(flex.grid(n))
  for i in range(n[0]):
    for j in range(n[1]):
      for k in range(n[2]):
        data[i, j, k] = 2 + math.cos(2*math.pi*i/n[0]) + \
          0.3*math.sin(2*math.pi*j/n[1]) + 0.2*math.cos(2*math.pi*k/n[2])
  identity = matrix.sqr((1, 0, 0, 0, 1, 0, 0, 0, 1))
  def get_manager(wrapping):
    mm = map_manager(map_data = data.deep_copy(), unit_cell_grid = n,
      unit_cell_crystal_symmetry = symmetry, wrapping = wrapping)
    return map_model_manager(map_manager = mm, log = null_out())
  def superposed(wrapping, fractional_shift, wrapping_of_self = None):
    other = get_manager(wrapping)
    mmm = other
    if wrapping_of_self is not None:
      mmm = get_manager(wrapping_of_self)
    rt_info = group_args(r = identity, t = matrix.col(
      symmetry.unit_cell().orthogonalize(fractional_shift)))
    new_mm = mmm.superposed_map_manager_from_other(other = other,
      working_rt_info = rt_info)
    assert not new_mm.wrapping()
    return new_mm.map_data()
  # one cell edge: a wrapping map is unchanged
  result = superposed(True, (1, 0, 0))
  assert flex.max(flex.abs((result - data).as_1d())) < 1.e-6, \
    flex.max(flex.abs((result - data).as_1d()))
  # half the a edge: the map moved by four grid points along a
  result = superposed(True, (0.5, 0, 0))
  for i, j, k in ((0, 0, 0), (1, 2, 3), (5, 9, 11), (7, 4, 6)):
    assert abs(result[i, j, k] - data[(i - 4) % 8, j, k]) < 1.e-6, (
      i, j, k, result[i, j, k], data[(i - 4) % 8, j, k])
  # the wrapping of the other map is used, not that of this map
  result = superposed(True, (1, 0, 0), wrapping_of_self = False)
  assert flex.max(flex.abs((result - data).as_1d())) < 1.e-6
  result = superposed(False, (0.5, 0, 0), wrapping_of_self = True)
  for i in range(4):
    assert result[i, 2, 3] == 0, (i, result[i, 2, 3])
  # a rotation of 90 degrees about z in a square cell: every grid point
  # of the result is a grid point of the wrapping map, rotated and moved
  n_square = (8, 8, 12)
  square = crystal.symmetry((20, 20, 30, 90, 90, 90), "P1")
  square_data = flex.double(flex.grid(n_square))
  for i in range(n_square[0]):
    for j in range(n_square[1]):
      for k in range(n_square[2]):
        square_data[i, j, k] = 2 + math.cos(2*math.pi*i/8) + \
          0.5*math.sin(2*math.pi*j/8) + 0.3*math.sin(4*math.pi*j/8) + \
          0.2*math.cos(2*math.pi*k/12)
  mm = map_manager(map_data = square_data.deep_copy(),
    unit_cell_grid = n_square, unit_cell_crystal_symmetry = square,
    wrapping = True)
  square_mmm = map_model_manager(map_manager = mm, log = null_out())
  rotation = matrix.sqr((0, -1, 0, 1, 0, 0, 0, 0, 1))
  rt_info = group_args(r = rotation,
    t = matrix.col(square.unit_cell().orthogonalize((0.5, 0, 0))))
  result = square_mmm.superposed_map_manager_from_other(other = square_mmm,
    working_rt_info = rt_info).map_data()
  # the point x of the result has the value of other at r_inv * (x - t)
  for i in range(n_square[0]):
    for j in range(n_square[1]):
      for k in range(n_square[2]):
        x = rotation.inverse() * matrix.col((i - 4, j, k))
        expected = square_data[int(round(x[0])) % 8, int(round(x[1])) % 8,
          int(round(x[2])) % 12]
        assert abs(result[i, j, k] - expected) < 1.e-6, (
          i, j, k, result[i, j, k], expected)
  # a map that does not wrap: zero where the moved map is not defined
  result = superposed(False, (0.5, 0, 0))
  assert result[5, 2, 3] != 0 and abs(result[5, 2, 3] - data[1, 2, 3]) < 1.e-6
  for i in range(4):
    assert result[i, 2, 3] == 0, (i, result[i, 2, 3])

def run(args):
  """Run the named test functions (half_maps, box_map_id, map_rmse_model,
  local_fsc_ids, superpose_wrapping); all if none."""
  tests = {"half_maps": exercise_half_maps, "box_map_id": exercise_box_map_id,
    "map_rmse_model": exercise_map_rmse_model,
    "local_fsc_ids": exercise_local_fsc_ids,
    "superpose_wrapping": exercise_superpose_wrapping}
  for name in (args or sorted(tests)):
    tests[name]()

if __name__ == "__main__":
  run(sys.argv[1:])
  print("OK")
