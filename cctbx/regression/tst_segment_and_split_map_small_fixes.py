"""
Fixes in cctbx.maptbx.segment_and_split_map, one test function per fix.
Each function fails without its fix. Files are written in the current
folder (segmented_maps/ and tst_ssm_small_fixes_*.ccp4).
"""
from __future__ import absolute_import, division, print_function
import os
from io import StringIO
from libtbx.utils import null_out
from libtbx.test_utils import approx_equal
from cctbx.array_family import flex

def _kurtosis(values):
  n = len(values)
  mean = sum(values) / n
  variance = sum((v - mean)**2 for v in values) / n
  return sum((v - mean)**4 for v in values) / n / variance**2

def exercise_score_map():
  """score_map: with sharpening_target = kurtosis the score is the kurtosis
  of the map (with or without a solvent fraction); with adjusted_sa it is
  the adjusted surface area, and with adjusted_path_length the adjusted
  path length."""
  from cctbx import crystal
  import cctbx.maptbx.segment_and_split_map as ssm
  values = [10.] + [float(2 * (i % 2) - 1) for i in range(1, 512)]  # one peak
  for sharpening_target, solvent_fraction in (("kurtosis", None),
      ("kurtosis", 0.5), ("adjusted_sa", 0.5),
      ("adjusted_path_length", 0.5)):
    map_data = flex.double(values)
    map_data.reshape(flex.grid(8, 8, 8))
    params = ssm.master_phil.extract()
    params.map_modification.sharpening_target = sharpening_target
    params.crystal_info.use_sg_symmetry = False
    params.crystal_info.resolution = 3.
    info = ssm.sharpening_info()
    info.update_with_params(params = params,
      solvent_fraction = solvent_fraction)
    info.crystal_symmetry = crystal.symmetry((16, 16, 16, 90, 90, 90), "P1")
    result = ssm.score_map(map_data = map_data, sharpening_info_obj = info,
      out = null_out())
    if sharpening_target == "kurtosis":
      expected = _kurtosis(values)
    elif sharpening_target == "adjusted_path_length":
      expected = result.adjusted_path_length
    else:
      expected = result.adjusted_sa
    print("%s, solvent fraction %s: score %s, kurtosis %s, adjusted_sa %s, "
      "adjusted_path_length %s" % (sharpening_target, solvent_fraction,
      result.score, result.kurtosis, result.adjusted_sa,
      result.adjusted_path_length))
    assert result.score is not None and expected is not None, \
      "%s: score %s, expected %s" % (sharpening_target, result.score,
      expected)
    assert abs(result.score - expected) < 1.e-8, \
      "%s, solvent fraction %s: score %s, expected %s" % (
      sharpening_target, solvent_fraction, result.score, expected)
  # the adjusted_path_length case must not score the adjusted surface area
  assert result.adjusted_sa != result.adjusted_path_length, \
    "adjusted_sa and adjusted_path_length are both %s" % result.adjusted_sa

def exercise_site_mask():
  """mask_from_sites_and_map: the mask marks only grid points near the
  sites, whatever the map values (here a map of whole numbers, almost all
  exactly 1)."""
  from cctbx import uctbx
  from cctbx.maptbx.segment_and_split_map import mask_from_sites_and_map
  unit_cell = uctbx.unit_cell((16, 16, 16, 90, 90, 90))
  map_data = flex.double(flex.grid(8, 8, 8), 1.)  # 2 A grid, values 1
  map_data[0, 0, 0] = 0.
  map_data[1, 1, 1] = 2.
  for sites_cart, expected in (
      (flex.vec3_double(), []),                         # no sites: empty
      (flex.vec3_double([(4., 4., 4.)]), [(2, 2, 2)])):  # one grid point
    mask = mask_from_sites_and_map(map_data = map_data,
      unit_cell = unit_cell, sites_cart = sites_cart, radius = 0.1)
    marked = [i for i in flex.nested_loop(mask.all()) if mask[i]]
    print("%d sites: %d points marked" % (sites_cart.size(), len(marked)))
    assert marked == expected, "%d sites: %d points marked, first %s" % (
      sites_cart.size(), len(marked), marked[:3])

def exercise_sequence_copies():
  """get_solvent_content_from_seq_file: every chain in the sequence counts,
  also when the chains occur different numbers of times. Runs only where
  phenix is configured: extract_unique_part_of_sequences (mmtbx), which it
  calls, uses phenix sequence similarity."""
  import libtbx.load_env
  if not libtbx.env.has_module("phenix"):
    print("exercise_sequence_copies: phenix not available, skipping")
    return
  from cctbx.maptbx.segment_and_split_map import \
    get_solvent_content_from_seq_file
  a = "A" * 20   # 20-residue protein chain
  b = "G" * 10   # 10-residue protein chain
  map_volume = 100000.
  volume_per_residue = 110. * 1.23
  for chains, n_unique, n_total, ncs_copies in (
      ((a, b), 30, 30, 1),
      ((a, a, b), 50, 50, 1),            # unequal copies: 2 A, 1 B
      ((a, b, a, b), 30, 60, 1),         # two copies of A, B
      ((a, a, a, a, b, b), 50, 100, 1),  # two copies of A, A, B
      ((a, a, b, b, b), 70, 70, 1),      # 2 A, 3 B: not multiples
      ((a,)*4 + (b,)*6, 140, 140, 1),   # 4 A, 6 B: not multiples
      ((a, a, b), 50, 150, 3),           # unique unit given, 3 copies
      ((a, "*"), 20, 20, 1),             # a record with only "*" is not a chain
      ((a, a, b, b, b), 70, 140, 2),     # not multiples, 2 copies given
      (("",), 0, 0, 1)):                 # no chains
    text = "".join(">c%d\n%s\n" % (i, s) for i, s in enumerate(chains))
    solvent_fraction, n_residues, n_residues_times_ncs = \
      get_solvent_content_from_seq_file(None, sequence = text,
        overall_chain_type = "PROTEIN", ncs_copies = ncs_copies,
        map_volume = map_volume, out = null_out())
    expected_solvent = min(0.999,
      1. - n_total * volume_per_residue / map_volume)
    print("%s chains, ncs_copies %s: residues %s, %s; solvent %.5f" % (
      len(chains), ncs_copies, n_residues, n_residues_times_ncs,
      solvent_fraction))
    assert (n_residues, n_residues_times_ncs) == (n_unique, n_total), \
      "chains %s, ncs_copies %s: residues %s, %s; expected %s, %s" % (
      [len(s) for s in chains], ncs_copies, n_residues, n_residues_times_ncs,
      n_unique, n_total)
    assert approx_equal(solvent_fraction, expected_solvent, eps = 1.e-6), \
      (solvent_fraction, expected_solvent)

def exercise_get_range():
  """get_range: the grid box returned for a set of sites runs from the
  lowest to the highest grid point nearest to the sites (along each cell
  edge) in the unit cell given, orthogonal or not; a box whose start is
  within boundary_tolerance (measured along a cell edge) of the first cell
  face starts at that face."""
  from cctbx import maptbx, uctbx
  from cctbx.maptbx.segment_and_split_map import get_range
  # Two density points at grid (20, 40, 50) and (25, 45, 55) of a
  # 100 x 100 x 100 map, and sites at the same fractional coordinates.
  map_data = flex.double(flex.grid(100, 100, 100), 0.)
  map_data[20, 40, 50] = 7.
  map_data[25, 45, 55] = 11.
  sites_frac = flex.vec3_double([(0.2, 0.4, 0.5), (0.25, 0.45, 0.55)])
  for parameters in ((100, 100, 100, 90, 90, 90),
      (100, 100, 100, 90, 90, 60),
      (80, 100, 120, 80, 100, 110),
      (100, 100, 100, 80, 100, 110)):
    unit_cell = uctbx.unit_cell(parameters)
    sites_cart = unit_cell.orthogonalize(sites_frac)
    for boundary_tolerance in (0, 3):
      lower_bounds, upper_bounds = get_range(sites = sites_cart,
        unit_cell = unit_cell, map_data = map_data,
        boundary_tolerance = boundary_tolerance, out = null_out())
      print("cell %s, tolerance %s: grid %s to %s" % (
        parameters, boundary_tolerance, lower_bounds, upper_bounds))
      assert lower_bounds == [20, 40, 50] and upper_bounds == [25, 45, 55], \
        "cell %s: grid %s to %s, expected [20, 40, 50] to [25, 45, 55]" % (
        parameters, lower_bounds, upper_bounds)
      box = maptbx.copy(map_data, tuple(lower_bounds), tuple(upper_bounds))
      assert flex.sum(box.as_1d()) == 18., \
        "cell %s: density in box %s, expected 18" % (
        parameters, flex.sum(box.as_1d()))
  # A site 1 A along the cell edge from the first face (fractional x 0.01;
  # its distance from that face is at most 1 A in these cells): with
  # boundary_tolerance 3 the box starts at grid 0, with 0 at grid 1.
  sites_frac = flex.vec3_double([(0.01, 0.4, 0.5), (0.25, 0.45, 0.55)])
  for parameters in ((100, 100, 100, 90, 90, 90),
      (100, 100, 100, 90, 90, 60),
      (100, 100, 100, 80, 100, 110)):
    unit_cell = uctbx.unit_cell(parameters)
    sites_cart = unit_cell.orthogonalize(sites_frac)
    for boundary_tolerance, i_min in ((0, 1), (3, 0)):
      lower_bounds, upper_bounds = get_range(sites = sites_cart,
        unit_cell = unit_cell, map_data = map_data,
        boundary_tolerance = boundary_tolerance, out = null_out())
      assert lower_bounds == [i_min, 40, 50] and \
        upper_bounds == [25, 45, 55], \
        "cell %s, tolerance %s: grid %s to %s" % (
        parameters, boundary_tolerance, lower_bounds, upper_bounds)

def exercise_sharpen_only():
  """With sharpen_only = True, segment_and_split_map stops after sharpening
  and returns the tracking data, with the solvent fraction from the
  sharpening step."""
  from iotbx.map_model_manager import map_model_manager
  from cctbx.maptbx.segment_and_split_map import run
  file_name = "tst_ssm_small_fixes_sharpen_only.ccp4"
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  mmm.map_manager().write_map(file_name)
  log = StringIO()
  map_data, ncs_obj, tracking_data = run(["map_file = %s" % file_name,
    "resolution = 3", "resolution_dependent_b = 0.5 1 1.5",
    "sharpen_only = True"], out = log)
  assert (map_data, ncs_obj) == (None, None), (map_data, ncs_obj)
  assert "Stopping after sharpening" in log.getvalue(), \
    "no stop after sharpening in the log:\n" + log.getvalue()[-500:]
  assert tracking_data.solvent_fraction is not None, \
    tracking_data.solvent_fraction

def _sharpened_map(args, **kw):
  """Run segment_and_split_map up to the shift and read the sharpened map."""
  import iotbx.mrcfile
  from cctbx.maptbx.segment_and_split_map import run
  sharpened = os.path.join("segmented_maps", "sharpened_map.ccp4")
  if os.path.isfile(sharpened):
    os.remove(sharpened)  # from an earlier run of this test
  run(["resolution = 3", "b_iso = 50", "solvent_content = 0.5",
    "shift_only = True", "density_select = False"] + args,
    out = StringIO(), **kw)
  return iotbx.mrcfile.map_reader(file_name = sharpened)

def exercise_map_data():
  """segment_and_split_map writes the sharpened map with the unit cell of
  the input, whether the map comes from a file or as map_data."""
  from iotbx.map_model_manager import map_model_manager
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  mm = mmm.map_manager()
  cell = mm.crystal_symmetry().unit_cell().parameters()
  # map as map_data: no file to take the unit cell from
  m = _sharpened_map([], map_data = mm.map_data(),
    crystal_symmetry = mm.crystal_symmetry())
  assert approx_equal(m.unit_cell().parameters(), cell, eps = 0.01), \
    (m.unit_cell().parameters(), cell)
  assert tuple(m.unit_cell_grid) == tuple(mm.unit_cell_grid), \
    (m.unit_cell_grid, mm.unit_cell_grid)
  # box of the map in a file: the sharpened map keeps the full cell
  file_name = "tst_ssm_small_fixes_box.ccp4"
  mmm.box_all_maps_with_bounds_and_shift_origin(lower_bounds = (5, 5, 5),
    upper_bounds = (20, 25, 20))
  mmm.map_manager().write_map(file_name)
  m = _sharpened_map(["map_file = %s" % file_name])
  assert approx_equal(m.unit_cell().parameters(), cell, eps = 0.01), \
    (m.unit_cell().parameters(), cell)
  assert tuple(m.unit_cell_grid) == tuple(mm.unit_cell_grid), \
    (m.unit_cell_grid, mm.unit_cell_grid)

if (__name__ == "__main__"):
  exercise_score_map()
  exercise_site_mask()
  exercise_sequence_copies()
  exercise_get_range()
  exercise_sharpen_only()
  exercise_map_data()
  print("OK")
