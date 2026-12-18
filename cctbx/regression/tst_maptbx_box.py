from __future__ import absolute_import, division, print_function
import os
import iotbx.pdb
from libtbx.test_utils import approx_equal
from cctbx.sgtbx import space_group_info
from cctbx.development import random_structure
import cctbx.maptbx.box
from libtbx import group_args
import iotbx.pdb
from iotbx.map_manager import map_manager
from iotbx.map_model_manager import map_model_manager
from iotbx.data_manager import DataManager
import mmtbx.model
from scitbx.array_family import flex
import libtbx.load_env

def get_random_structure_and_map(
   use_static_structure = False,
   random_seed = 171413,
  ):

  if use_static_structure:
    mmm = map_model_manager()
    mmm.generate_map()
    return group_args(model = mmm.model(), mm = mmm.map_manager())
  import random
  random.seed(random_seed)
  i = random.randint(1, 714717)
  flex.set_random_seed(i)

  xrs = random_structure.xray_structure(
    space_group_info = space_group_info(19),
    volume_per_atom  = 25.,
    elements         = ('C', 'N', 'O', 'H')*10,
    min_distance     = 1.5)
  fc = xrs.structure_factors(d_min = 2).f_calc()
  fft_map = fc.fft_map(resolution_factor = 0.25)
  fft_map.apply_volume_scaling()
  ph = iotbx.pdb.input(
    source_info = None, lines = xrs.as_pdb_file()).construct_hierarchy()
  ph.atoms().set_xyz(xrs.sites_cart())
  map_data = fft_map.real_map_unpadded()
  mm = map_manager(
    unit_cell_grid             = map_data.accessor().all(),
    unit_cell_crystal_symmetry = fc.crystal_symmetry(),
    origin_shift_grid_units    = (0, 0, 0),
    map_data                   = map_data)
  model = mmtbx.model.manager(
    model_input = None, pdb_hierarchy = ph, crystal_symmetry = fc.crystal_symmetry())
  return group_args(model = model, mm = mm)

def exercise_around_model():

  from cctbx.maptbx.box import make_list_symmetric
  a=[3,4,5,3,9,1,6,3,2,5,6,6]
  new_a=make_list_symmetric(a)
  from scitbx.array_family import flex
  aa=flex.double(a)
  new_aa=flex.double(new_a)
  assert (aa.size(),new_aa.size())== (12, 12)
  assert aa.min_max_mean().mean == new_aa.min_max_mean().mean
  print (a,new_a)

  a=[3,4,5,3,8,1,6,7,3,2,5,6,6]
  new_a=make_list_symmetric(a)
  from scitbx.array_family import flex
  aa=flex.double(a)
  new_aa=flex.double(new_a)
  print (a,new_a)
  assert (aa.size(),new_aa.size())== (13, 13)
  assert aa.min_max_mean().mean == new_aa.min_max_mean().mean

  mam = get_random_structure_and_map(use_static_structure = True)

  map_data_orig   = mam.mm.map_data().deep_copy()
  sites_frac_orig = mam.model.get_sites_frac().deep_copy()
  sites_cart_orig = mam.model.get_sites_cart().deep_copy()
  cs_orig         = mam.model.crystal_symmetry()

  box = cctbx.maptbx.box.around_model(
    map_manager = mam.mm,
    model       = mam.model.deep_copy(),
    box_cushion     = 10,
    wrapping    = True)
  new_mm1 = box.map_manager()
  new_mm2 = box.apply_to_map(map_manager = mam.mm.deep_copy())
  assert approx_equal(new_mm1.map_data(), new_mm2.map_data())

  new_model1 = box.model()
  new_model2 = box.apply_to_model(model = mam.model.deep_copy())
  assert new_model1.crystal_symmetry().is_similar_symmetry(
         new_model2.crystal_symmetry())
  assert new_model1.crystal_symmetry().is_similar_symmetry(
         box.crystal_symmetry)

  assert approx_equal(new_model1.get_sites_cart()[0], (19.705233333333336, 15.631525, 13.5040625))
  # make sure things did change
  assert new_mm2.map_data().size() !=  map_data_orig.size()

  # make sure things are changed in-place and are therefore different from start
  assert box.map_manager().map_data().size() !=  map_data_orig.size()
  assert box.model().get_sites_frac() !=  sites_frac_orig
  assert box.model().get_sites_cart() !=   sites_cart_orig
  assert (not cs_orig.is_similar_symmetry(box.model().crystal_symmetry()))

  # make sure box, model and map_manager remember original crystal symmetry
  assert cs_orig.is_similar_symmetry(box.map_manager().unit_cell_crystal_symmetry())
  assert cs_orig.is_similar_symmetry(
    box.map_manager().unit_cell_crystal_symmetry())

  assert approx_equal (box.model().shift_cart(),
     [5.229233333333334, 5.061524999999999, 5.162062499999999])

  assert box.model().unit_cell_crystal_symmetry().is_similar_symmetry(cs_orig)
  assert (not box.model().crystal_symmetry().is_similar_symmetry(cs_orig))

  assert approx_equal(
     box.model()._figure_out_hierarchy_to_output(do_not_shift_back = False
       ).atoms().extract_xyz()[0],
        (14.476, 10.57, 8.342))

  # make sure we can stack shifts
  sel = box.model().selection("resseq 219:219")
  m_small = box.model().select(selection = sel)

  assert approx_equal(box.model().shift_cart(),
     m_small.shift_cart())

  # Now box again:
  small_box = cctbx.maptbx.box.around_model(
    map_manager = mam.mm,
    model       = mam.model.deep_copy(),
    box_cushion     = 5,
    wrapping    = True)

  # Make sure nothing was zeroed out in this map (wrapping = True)
  assert new_mm1.map_data().as_1d().count(0) == 0

  # Now without wrapping...
  box = cctbx.maptbx.box.around_model(
    map_manager = mam.mm,
    model       = mam.model.deep_copy(),
    box_cushion     = 10,
    wrapping    = False)

  # make sure things are changed in-place and are therefore different from start
  assert box.map_manager().map_data().size() !=  map_data_orig.size()
  assert box.model().get_sites_frac() !=  sites_frac_orig
  assert box.model().get_sites_cart() !=   sites_cart_orig
  assert (not cs_orig.is_similar_symmetry(box.model().crystal_symmetry()))

  # make sure box, model and map_manager remember original crystal symmetry
  assert cs_orig.is_similar_symmetry(box.model().unit_cell_crystal_symmetry())
  assert cs_orig.is_similar_symmetry(
    box.map_manager().unit_cell_crystal_symmetry())

  assert box.map_manager().map_data().as_1d().count(0) == 77925

  # Now specify bounds directly
  new_box = cctbx.maptbx.box.with_bounds(
    map_manager = mam.mm.deep_copy(),
    lower_bounds =  (-7, -7, -7),
    upper_bounds =  (37, 47, 39),
    wrapping    = False)

  new_model = new_box.apply_to_model(mam.model.deep_copy())
  # make sure things are changed in-place and are therefore different from start
  assert new_box.map_manager().map_data().size() !=  map_data_orig.size()
  assert new_model.get_sites_frac() !=  sites_frac_orig
  assert new_model.get_sites_cart() !=   sites_cart_orig
  assert (not cs_orig.is_similar_symmetry(new_model.crystal_symmetry()))

  # make sure box, model and map_manager remember original crystal symmetry
  assert cs_orig.is_similar_symmetry(box.model().unit_cell_crystal_symmetry())
  assert cs_orig.is_similar_symmetry(
    box.map_manager().unit_cell_crystal_symmetry())

  assert box.map_manager().map_data().as_1d().count(0) == 77925

  # Now specify bounds directly and init with model
  box = cctbx.maptbx.box.with_bounds(
    map_manager = mam.mm.deep_copy(),
    lower_bounds =  (-7, -7, -7),
    upper_bounds =  (37, 47, 39),
    wrapping    = False,
    model = mam.model.deep_copy())

  new_model = box.model()
  # make sure things are changed in-place and are therefore different from start
  assert box.map_manager().map_data().size() !=  map_data_orig.size()
  assert new_model.get_sites_frac() !=  sites_frac_orig
  assert new_model.get_sites_cart() !=   sites_cart_orig
  assert (not cs_orig.is_similar_symmetry(new_model.crystal_symmetry()))

  # make sure box, model and map_manager remember original crystal symmetry
  assert cs_orig.is_similar_symmetry(box.model().unit_cell_crystal_symmetry())
  assert cs_orig.is_similar_symmetry(
    box.map_manager().unit_cell_crystal_symmetry())

  assert box.map_manager().map_data().as_1d().count(0) == 77925

  # Extract using around_unique

  data_dir = os.path.dirname(os.path.abspath(__file__))
  data_ccp4 = os.path.join(data_dir, 'data', 'D7.ccp4')
  data_ncs =  os.path.join(data_dir, 'data', 'D7.ncs_spec')
  data_seq =  os.path.join(data_dir, 'data', 'D7.seq')

  dm = DataManager(['real_map', 'phil', 'ncs_spec', 'sequence'])
  dm.process_real_map_file(data_ccp4)
  mm = dm.get_real_map(data_ccp4)

  dm.process_ncs_spec_file(data_ncs)
  ncs_obj = dm.get_ncs_spec(data_ncs)

  dm.process_sequence_file(data_seq)
  sequence = dm.get_sequence(data_seq)
  sequence_as_text = sequence[0].sequence

  map_model_mgr=map_model_manager(map_manager=mm,ncs_object=ncs_obj)
  mm=map_model_mgr.map_manager()
  mm.show_summary()

  box = cctbx.maptbx.box.around_unique(
    map_manager = mm.deep_copy(),
    resolution = 3,
    box_cushion = 1,
    sequence = sequence_as_text,
    soft_mask = True,
    wrapping    = False,
   )

  box.map_manager().write_map('new_box.ccp4')

  # run again from map_manager

  map_model_mgr.box_all_maps_around_unique_and_shift_origin(
    resolution = 3,
    box_cushion= 1,
    sequence = sequence_as_text,
    soft_mask = True,
   )

  # Get bounds around density
  box = cctbx.maptbx.box.around_density(
    map_manager = mam.mm.deep_copy(),
    wrapping = False)

  # Create a mask

  mm = mam.mm.deep_copy()

  mm.create_mask_around_density(
        resolution = 3,
        molecular_mass = 2100,
        sequence = "GAVAGA",
        solvent_content = 0.5,
        )
  mask_mm = mm.get_mask_as_map_manager()
  assert approx_equal(
     (mask_mm.map_data().count(0), mask_mm.map_data().count(1),
      mask_mm.map_data().size()),
     (19184, 19216, 38400))

  # Box around the mask
  box = cctbx.maptbx.box.around_mask(
    map_manager = mam.mm.deep_copy(),
    mask_as_map_manager = mask_mm,
    wrapping = False,
    )

  assert (box.gridding_first, box.gridding_last) == ([0, 0, 0] , [29, 39, 31])

  # Box around the mask with cubic box
  box = cctbx.maptbx.box.around_mask(
    map_manager = mam.mm.deep_copy(),
    mask_as_map_manager = mask_mm,
    use_cubic_boxing = True,
    wrapping = False,
    )

  assert (box.gridding_first, box.gridding_last) == ([1, 6, 2], [30, 35, 31])

  #
  # IF you are about to change this - THINK TWICE!
  #
  from libtbx.introspection import getfullargspec
  r = getfullargspec(cctbx.maptbx.box.around_model.__init__)
  assert sorted(r.args)  == sorted(
        ['self', 'map_manager', 'model', 'box_cushion',
        'wrapping', 'model_can_be_outside_bounds', 'stay_inside_current_map',
        'use_cubic_boxing', 'require_match_unit_cell_crystal_symmetry',
        'log']), r.args
  r = getfullargspec(cctbx.maptbx.box.with_bounds.__init__)
  assert sorted(r.args)  ==  sorted(
       ['self', 'map_manager', 'lower_bounds', 'upper_bounds',
        'model', 'wrapping', 'model_can_be_outside_bounds',
        'stay_inside_current_map', 'use_cubic_boxing',
        'require_match_unit_cell_crystal_symmetry', 'log']), r.args

  print ("OK")

def exercise_box_overlapping_map_by_one_plane():
  # A box that shares only one grid plane with the map keeps that plane
  from cctbx import crystal
  map_data = flex.double(flex.grid(10, 10, 10), 1.)
  mm = map_manager(
    unit_cell_grid             = map_data.all(),
    unit_cell_crystal_symmetry = crystal.symmetry(
      unit_cell = (10, 10, 10, 90, 90, 90), space_group_symbol = "P1"),
    origin_shift_grid_units    = (0, 0, 0),
    map_data                   = map_data,
    wrapping                   = False)
  # 1 x 4 x 4 points of the first two boxes are inside the map
  for lower_bounds, upper_bounds, n_inside in (
      ((9, 2, 2), (14, 5, 5), 16),   # last plane in x
      ((-5, 2, 2), (0, 5, 5), 16),   # first plane in x
      ((10, 2, 2), (14, 5, 5), 0)):  # just past the last plane
    box = cctbx.maptbx.box.with_bounds(
      map_manager  = mm.deep_copy(),
      lower_bounds = lower_bounds,
      upper_bounds = upper_bounds,
      wrapping     = False)
    assert box.map_manager().map_data().as_1d().count(1) == n_inside, \
      (lower_bounds, upper_bounds)
  print ("OK")

def exercise_boxes_around_requested_centers():
  # A box around a requested center holds that center and has the size of
  # a box around a center in the middle of the map, also at the map's edges
  from cctbx import crystal
  from cctbx.maptbx.box import get_boxes_to_tile_map
  def bounds(center, target_for_boxes, n):
    info = get_boxes_to_tile_map(target_for_boxes = target_for_boxes,
      n_real = (n, n, n),
      crystal_symmetry = crystal.symmetry(unit_cell = (n, n, n, 90, 90, 90),
        space_group_symbol = "P1"),
      target_xyz_center_list = flex.vec3_double([center]))
    return info.lower_bounds_list[0], info.upper_bounds_list[0]
  # the box size for target_for_boxes = 8 in a map of 60 x 60 x 60 grid
  # points (one center per call)
  lb, ub = bounds((30, 30, 30), 8, 60)
  size = [u - l + 1 for l, u in zip(lb, ub)]
  assert size == [29, 29, 29] and tuple(lb) == (16, 16, 16), (lb, ub)
  for center in ((0, 30, 30), (0, 0, 30), (0, 0, 0), (59, 59, 59),
      (2, 57, 30)):
    lb, ub = bounds(center, 8, 60)
    assert [u - l + 1 for l, u in zip(lb, ub)] == size, (center, lb, ub)
    for l, u, c in zip(lb, ub, center):
      assert 0 <= l <= c <= u <= 59, (center, lb, ub)
  # one box for a map of 20 x 20 x 20 grid points: the box around any
  # center is the whole map, and keeps the density at a corner
  for center in ((0, 0, 0), (19, 0, 19), (10, 10, 10)):
    lb, ub = bounds(center, 1, 20)
    assert tuple(lb) == (0, 0, 0) and tuple(ub) == (19, 19, 19), \
      (center, lb, ub)
  # one box for an elongated map of 10 x 10 x 100 grid points, as without
  # centers: the whole map, not a cube around the center
  info = get_boxes_to_tile_map(target_for_boxes = 1, n_real = (10, 10, 100),
    crystal_symmetry = crystal.symmetry(unit_cell = (10, 10, 100, 90, 90, 90),
      space_group_symbol = "P1"),
    target_xyz_center_list = flex.vec3_double([(4, 4, 4), (5, 5, 90)]))
  assert info.lower_bounds_list == [(0, 0, 0)] and \
    info.upper_bounds_list == [(9, 9, 99)], \
    (info.lower_bounds_list, info.upper_bounds_list)
  # boxes longer than a short map axis are cut to that axis
  info = get_boxes_to_tile_map(target_for_boxes = 8, n_real = (10, 10, 100),
    crystal_symmetry = crystal.symmetry(unit_cell = (10, 10, 100, 90, 90, 90),
      space_group_symbol = "P1"),
    target_xyz_center_list = flex.vec3_double([(4, 4, 4), (5, 5, 90)]))
  for lower, upper in zip(info.lower_bounds_list, info.upper_bounds_list):
    assert min(lower) >= 0 and max(upper[:2]) <= 9 and upper[2] <= 99, \
      ("box outside the map", lower, upper)
  map_data = flex.double(flex.grid(20, 20, 20), 0.)
  map_data[0, 0, 0] = 7.
  mm = map_manager(
    unit_cell_grid             = map_data.all(),
    unit_cell_crystal_symmetry = crystal.symmetry(
      unit_cell = (20, 20, 20, 90, 90, 90), space_group_symbol = "P1"),
    origin_shift_grid_units    = (0, 0, 0),
    map_data                   = map_data,
    wrapping                   = False)
  info = mm.get_boxes_to_tile_map(target_for_boxes = 1, box_cushion = 0,
    target_xyz_center_list = flex.vec3_double([(0, 0, 0)]))
  box = cctbx.maptbx.box.with_bounds(
    map_manager  = mm.deep_copy(),
    lower_bounds = info.lower_bounds_with_cushion_list[0],
    upper_bounds = info.upper_bounds_with_cushion_list[0],
    wrapping     = False)
  assert approx_equal(flex.sum(box.map_manager().map_data()), 7.)
  print ("OK")

def exercise_boxes_around_several_centers():
  # Several centers in one call: boxes moved inside the map can coincide.
  # The four bound lists are used together, entry by entry, so they must
  # stay in step, and the box around each center must be kept
  from cctbx import crystal
  from cctbx.maptbx.box import get_boxes_to_tile_map
  n = 60
  centers = flex.vec3_double([(0, 30, 30), (10, 30, 30), (59, 30, 30)])
  for cushion, x_with_cushion in ((None, [(0, 28), (31, 59)]),
      ((0, 0, 0), [(0, 28), (31, 59)]), ((3, 3, 3), [(0, 31), (28, 59)]),
      # different boxes whose boxes with cushion are the same (whole map)
      # are both kept
      ((60, 60, 60), [(0, 59), (0, 59)])):
    info = get_boxes_to_tile_map(target_for_boxes = 8, n_real = (n, n, n),
      crystal_symmetry = crystal.symmetry(unit_cell = (n, n, n, 90, 90, 90),
        space_group_symbol = "P1"),
      cushion_nx_ny_nz = cushion,
      target_xyz_center_list = centers)
    lists = (info.lower_bounds_list, info.upper_bounds_list,
      info.lower_bounds_with_cushion_list, info.upper_bounds_with_cushion_list)
    assert [len(x) for x in lists] == [2, 2, 2, 2], (cushion, lists)
    records = list(zip(*lists))
    assert [(r[0][0], r[1][0]) for r in records] == [(0, 28), (31, 59)], \
      (cushion, records)
    assert [(r[2][0], r[3][0]) for r in records] == x_with_cushion, \
      (cushion, records)
    for lb, ub, lbc, ubc in records:
      # each box lies inside its box with cushion, and holds y = z = 30
      for l, u, lc, uc in zip(lb, ub, lbc, ubc):
        assert lc <= l <= u <= uc, (cushion, records)
      assert tuple(lb[1:]) == (16, 16) and tuple(ub[1:]) == (44, 44)
  print ("OK")

def exercise_cushion_in_skew_cells():
  """box_cushion is a distance in A, whatever the cell angles are.

  Boxes are cut around a model, a mask and density in orthogonal and skew
  cells. On every side of each box the distance from the model (or mask,
  or density) to the face of the box is at least the cushion and not more
  than the cushion plus two grid steps (plus the two grid steps that
  around_density adds; 2 A on this 1 A grid)."""
  from cctbx import crystal, uctbx
  from cctbx.maptbx import box as box_module
  import mmtbx.utils
  from libtbx.utils import null_out
  cushion = 5.
  n = (60, 60, 60)
  def empty_map(cell, n, block = None):
    map_data = flex.double(flex.grid(n), 0.)
    if block:
      for i in range(block[0], block[1] + 1):
        for j in range(block[0], block[1] + 1):
          for k in range(block[0], block[1] + 1):
            map_data[i, j, k] = 1.
    return map_manager(map_data = map_data, unit_cell_grid = n,
      unit_cell_crystal_symmetry = crystal.symmetry(cell, "P1"),
      wrapping = False)
  def check(label, cell, first, last, frac_min, frac_max, extra = 0.,
      cushion = cushion):
    # distances in A from the content to the faces of the box
    r = uctbx.unit_cell(cell).reciprocal_parameters()[:3]
    for i in range(3):
      step = 1./(r[i]*n[i])
      for margin in [(frac_min[i] - first[i]/n[i])/r[i],
                     (last[i]/n[i] - frac_max[i])/r[i]]:
        assert margin > cushion - 1.e-6, (label, cell, i, margin)
        assert margin < cushion + extra + 2*step + 1.e-6, (
          label, cell, i, margin)
  for gamma in [90, 60, 40, 120]:
    cell = (60, 60, 60, 90, 90, gamma)
    unit_cell = uctbx.unit_cell(cell)
    sites_frac = flex.vec3_double([(0.45, 0.45, 0.45), (0.55, 0.55, 0.55)])
    frac_min, frac_max = sites_frac.min(), sites_frac.max()
    mm = empty_map(cell, n)
    model = mmtbx.model.manager.from_sites_cart(
      unit_cell.orthogonalize(sites_frac),
      crystal_symmetry = mm.crystal_symmetry())
    info = box_module.get_bounds_around_model(map_manager = mm,
      model = model, box_cushion = cushion)
    check("around_model", cell, info.lower_bounds, info.upper_bounds,
      frac_min, frac_max)
    block = (27, 33)
    block_min, block_max = (block[0]/n[0],)*3, (block[1]/n[0],)*3
    box = box_module.around_mask(empty_map(cell, n),
      empty_map(cell, n, block), box_cushion = cushion, log = null_out())
    check("around_mask", cell, box.gridding_first, box.gridding_last,
      block_min, block_max)
    box = box_module.around_density(empty_map(cell, n, block),
      box_cushion = cushion, get_half_height_width = False,
      log = null_out())
    check("around_density", cell, box.gridding_first, box.gridding_last,
      block_min, block_max, extra = 2.)
    box = mmtbx.utils.extract_box_around_model_and_map(
      xray_structure = model.get_xray_structure(),
      map_data = empty_map(cell, n).map_data(), box_cushion = cushion)
    check("extract_box_around_model_and_map", cell, box.gridding_first,
      box.gridding_last, frac_min, frac_max)
  # one atom in a very skew cell: there is a box, with the atom inside it
  cell = (60, 60, 60, 90, 90, 30)
  mm = empty_map(cell, n)
  model = mmtbx.model.manager.from_sites_cart(
    uctbx.unit_cell(cell).orthogonalize(flex.vec3_double([(0.5, 0.5, 0.5)])),
    crystal_symmetry = mm.crystal_symmetry())
  info = box_module.get_bounds_around_model(map_manager = mm, model = model,
    box_cushion = 10.)
  check("one atom", cell, info.lower_bounds, info.upper_bounds,
    (0.5, 0.5, 0.5), (0.5, 0.5, 0.5), cushion = 10.)
  box_module.around_model(mm.deep_copy(), model.deep_copy(), 10.,
    log = null_out())

def exercise_stay_inside_on_each_axis():
  """stay_inside_current_map limits the bounds on each axis by the number
  of grid points along that axis.

  A box that is already inside the map is not changed. The bounds are the
  model plus cushion rounded outwards to grid points. Without wrapping, a
  model whose cushion starts one grid step or more past the end of the
  short first axis has its lower bound above its upper bound on that axis,
  as one whose cushion ends one grid step or more before the start has its
  upper bound below its lower bound, and around_model stops for both; a
  model across the start of an axis has its lower bound at 0. A model
  outside the map whose rounded bounds still reach the map gets a box of
  the planes they cover. With wrapping, a model past the end still gets a
  box one plane thick. The wrapping argument of around_model, if given,
  counts instead of the map's own."""
  from cctbx import crystal
  from cctbx.maptbx.box import get_bounds_around_model, around_model
  from libtbx.utils import null_out
  n = (80, 60, 20)
  mm = map_manager(map_data = flex.double(flex.grid(n), 0.),
    unit_cell_grid = n,
    unit_cell_crystal_symmetry = crystal.symmetry(
      (80, 60, 20, 90, 90, 90), "P1"),
    wrapping = False)
  model = mmtbx.model.manager.from_sites_cart(
    flex.vec3_double([(60., 40., 8.), (64., 44., 12.)]),
    crystal_symmetry = mm.crystal_symmetry())
  free = get_bounds_around_model(map_manager = mm, model = model,
    box_cushion = 3.)
  inside = get_bounds_around_model(map_manager = mm, model = model,
    box_cushion = 3., stay_inside_current_map = True)
  # the box is inside the map, and beyond the last axis's 20 points on x, y
  assert min(free.lower_bounds) >= 0
  assert [u < m for u, m in zip(free.upper_bounds, n)] == [True]*3
  assert free.lower_bounds[0] > 20 and free.lower_bounds[1] > 20
  assert inside.lower_bounds == free.lower_bounds, inside.lower_bounds
  assert inside.upper_bounds == free.upper_bounds, inside.upper_bounds
  # the first axis is the short one: a model beyond its end, and one
  #  across its start (coordinates between grid planes, so that the bounds
  #  do not depend on rounding)
  n = (20, 60, 80)
  mm = map_manager(map_data = flex.double(flex.grid(n), 0.),
    unit_cell_grid = n,
    unit_cell_crystal_symmetry = crystal.symmetry(
      (20, 60, 80, 90, 90, 90), "P1"),
    wrapping = False)
  for x, expected_x in ((30.5, (27, 19)), (-2.5, (0, 5))):
    model = mmtbx.model.manager.from_sites_cart(
      flex.vec3_double([(x, 30.5, 40.5), (x + 4., 34.5, 44.5)]),
      crystal_symmetry = mm.crystal_symmetry())
    free = get_bounds_around_model(map_manager = mm, model = model,
      box_cushion = 3.)
    inside = get_bounds_around_model(map_manager = mm, model = model,
      box_cushion = 3., stay_inside_current_map = True)
    assert (inside.lower_bounds[0], inside.upper_bounds[0]) == expected_x, (
      x, inside.lower_bounds, inside.upper_bounds)
    assert (free.lower_bounds[0], free.upper_bounds[0]) != expected_x
    assert inside.lower_bounds[1:] == free.lower_bounds[1:] == [27, 37]
    assert inside.upper_bounds[1:] == free.upper_bounds[1:] == [38, 48]
  # around_model (planes 0 to 19 on x, model x to x + 4, cushion 3): a
  #  cushion that starts a grid step or more past the last plane (23.5:
  #  from 20.5) or ends a grid step or more before the first (-12.5: at
  #  -5.5) stops; one that starts or ends within a grid step of the last
  #  plane (22.5: from 19.5) or the first (-7.5: at -0.5) gives that
  #  plane, and one that reaches further in (19.6: from 16.6; -5.5: to 1.5)
  #  gives the planes its rounded bounds cover. A map that wraps keeps the
  #  box past the last plane as before. The wrapping argument (None: the
  #  map's own) decides, not the map's wrapping.
  for x, wrapping, wrapping_argument, n_x in (
      (30.5, False, None, None), (23.5, False, None, None),
      (-12.5, False, None, None), (22.5, False, None, 1),
      (-7.5, False, None, 1), (19.6, False, None, 4),
      (-5.5, False, None, 3), (30.5, True, None, 1),
      (30.5, False, True, 1), (30.5, True, False, None)):
    mm = map_manager(map_data = flex.double(flex.grid(n), 0.),
      unit_cell_grid = n,
      unit_cell_crystal_symmetry = crystal.symmetry(
        (20, 60, 80, 90, 90, 90), "P1"),
      wrapping = wrapping)
    model = mmtbx.model.manager.from_sites_cart(
      flex.vec3_double([(x, 30.5, 40.5), (x + 4., 34.5, 44.5)]),
      crystal_symmetry = mm.crystal_symmetry())
    try:
      box = around_model(mm, model, 3., stay_inside_current_map = True,
        wrapping = wrapping_argument, log = null_out())
      result = box.map_manager().map_data().all()[0]
    except AssertionError as e:
      assert str(e).startswith("Sorry, model is entirely outside box"), (
        x, wrapping, wrapping_argument, str(e))
      result = None
    assert result == n_x, (x, wrapping, wrapping_argument, result, n_x)

def exercise_distance_from_cell_faces_in_skew_cells():
  """remove_model_outside_map(boundary) and the box_cushion of
  map_manager.get_boxes_to_tile_map are distances from the faces of the
  cell, also in a cell that is not orthogonal.

  In a hexagonal cell (axis a) and a triclinic cell (axis b), atoms 2.5 A
  and 3.5 A outside each face on that axis: boundary 3 keeps those 2.5 A
  out and removes those 3.5 A out. Atoms 2.5 A and 3.5 A inside: boundary
  -3 removes those 2.5 A in and keeps those 3.5 A in. In the same cells,
  the 3 A cushion of each tiling box, in grid points, is within half a grid
  step of 3 A on every axis, below the box and above it (a side of a box
  at the edge of the map is not compared)."""
  from cctbx import crystal, uctbx
  from libtbx.utils import null_out
  for cell, axis, n in (((60, 60, 100, 90, 90, 120), 0, (60, 60, 100)),
      ((40, 50, 60, 70, 80, 100), 1, (40, 50, 60))):
    unit_cell = uctbx.unit_cell(cell)
    r = unit_cell.reciprocal_parameters()[:3] # 1 / distance between faces
    mm = map_manager(map_data = flex.double(flex.grid(n), 0.),
      unit_cell_grid = n, wrapping = False,
      unit_cell_crystal_symmetry = crystal.symmetry(cell, "P1"))
    for boundary, kept_distances in ((3., (2.5,)), (-3., (-3.5,))):
      sites_frac = flex.vec3_double()
      for d in (2.5, 3.5) if boundary > 0 else (-2.5, -3.5):
        for face in (0, 1):  # d A outside the face (inside if negative)
          site = [0.5, 0.5, 0.5]
          site[axis] = face + (d if face else -d) * r[axis]
          sites_frac.append(site)
      model = mmtbx.model.manager.from_sites_cart(
        unit_cell.orthogonalize(sites_frac),
        crystal_symmetry = mm.crystal_symmetry())
      mmm = map_model_manager(map_manager = mm, model = model,
        log = null_out())
      kept = mmm.remove_model_outside_map(model = model, boundary = boundary,
        return_as_new_model = True)
      # (face, distance inside the cell from that face) of each atom kept:
      #  the atom at each of the two faces
      kept_d = sorted([(int(f[axis] > 0.5),
        round(min(f[axis], 1 - f[axis]) / r[axis], 3))
        for f in unit_cell.fractionalize(kept.get_sites_cart())])
      assert kept_d == [(face, round(-d, 3)) for d in kept_distances
        for face in (0, 1)], (cell, boundary, kept_d)
    info = mm.get_boxes_to_tile_map(target_for_boxes = 8, box_cushion = 3.)
    n_compared = 0
    for lower, lower_with_cushion, upper, upper_with_cushion in zip(
        info.lower_bounds_list, info.lower_bounds_with_cushion_list,
        info.upper_bounds_list, info.upper_bounds_with_cushion_list):
      for i in range(3):
        step = 1. / (n[i] * r[i])  # A between grid planes
        for at_edge, n_cushion in (
            (lower[i] == 0, lower[i] - lower_with_cushion[i]),
            (upper[i] == n[i] - 1, upper_with_cushion[i] - upper[i])):
          if not at_edge:
            n_compared += 1
            assert abs(n_cushion * step - 3.) <= step / 2 + 1.e-6, (
              cell, i, n_cushion, step)
    assert n_compared >= 12, n_compared

if (__name__  ==  "__main__"):
  exercise_cushion_in_skew_cells()
  exercise_stay_inside_on_each_axis()
  exercise_distance_from_cell_faces_in_skew_cells()
  exercise_box_overlapping_map_by_one_plane()
  exercise_boxes_around_requested_centers()
  exercise_boxes_around_several_centers()
  if libtbx.env.has_module('phenix'):
    exercise_around_model()
  else:
    print('phenix is not available, skipping test')
