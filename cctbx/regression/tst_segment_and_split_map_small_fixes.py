"""
Small fixes in cctbx.maptbx.segment_and_split_map, one test function per
fix, and the tests of cctbx.maptbx.refine_sharpening (residual_target,
reached through segment_and_split_map; nearest lattice points; removed
arguments; a sharpening run with each residual target). Each function
fails without its fix; tst_refine_sharpening_runs and tst_record_b_iso
guard code that was only tidied. Files are written in the current folder,
under names that start with tst_ssm_small_, and in ./segmented_maps only
when that is absent (it is then removed); output of an earlier run is
removed first. Function names given on the command line run only those
functions.
"""
import contextlib
import math
import os
import random
import shutil
import sys
from io import StringIO

PREFIX = "tst_ssm_small_"

def tst_unrecognised_arguments():
  """Arguments that are not used are reported in the log, once each; used
  arguments are not; set_up_si writes the note to the log it was given."""
  from cctbx import crystal
  from scitbx.array_family import flex
  from cctbx.maptbx.segment_and_split_map import get_params, set_up_si
  note = "NOTE: argument not recognised and ignored: "
  def get(args):
    log = StringIO()
    params = get_params(args, return_params_only = True, out = log)
    return params, log.getvalue()
  # unknown arguments are ignored, as before, and noted once each
  params, log = get(["nonsense_name = 3", "resolution = 3.5",
    "resolution_dependent_b_sharpen = 1 2 3", "bare_word"])
  assert params.crystal_info.resolution == 3.5, \
    "resolution %s" % params.crystal_info.resolution
  assert params.map_modification.resolution_dependent_b is None, \
    "resolution_dependent_b %s" % params.map_modification.resolution_dependent_b
  for arg in ("nonsense_name = 3", "resolution_dependent_b_sharpen = 1 2 3",
      "bare_word"):
    assert log.count(note + arg + "\n") == 1, (arg, log)
  assert log.count(note) == 3, log
  # full and partial names, a choice, a list, a parameter file, a sequence
  #  file given by name alone and an empty argument give no note
  eff_file = PREFIX + "args.eff"
  seq_file = PREFIX + "args_seq.dat"
  with open(eff_file, "w") as f:
    f.write("crystal_info {\n  solvent_content = 0.4\n}\n")
  with open(seq_file, "w") as f:
    f.write("> one chain\nMKVLAAGIVGLLLAQPSQE\n")
  params, log = get(["resolution = 3.5", "crystal_info.chain_type = RNA",
    "map_modification.b_iso = 80", "auto_sharpen_methods = *b_iso",
    "resolution_dependent_b = 1 2 3", "soft_mask = False",
    "--verbose", "", eff_file, seq_file])
  assert note not in log, log
  ci = params.crystal_info
  mm = params.map_modification
  for name, value, expected in (
      ("resolution", ci.resolution, 3.5),
      ("chain_type", ci.chain_type, "RNA"),
      ("b_iso", mm.b_iso, 80),
      ("auto_sharpen_methods", mm.auto_sharpen_methods, ["b_iso"]),
      ("resolution_dependent_b", mm.resolution_dependent_b, [1, 2, 3]),
      ("soft_mask", mm.soft_mask, False),
      ("verbose", params.control.verbose, True),
      ("solvent_content", ci.solvent_content, 0.4),
      ("seq_file", os.path.basename(str(params.input_files.seq_file)),
        seq_file)):
    assert value == expected, "%s: %s, expected %s" % (name, value, expected)
  # set_up_si forwards use_local_aniso, which is not a parameter; the note
  #  goes to the log set_up_si was given (if use_local_aniso is no longer
  #  forwarded, use another trigger, such as an empty output_directory)
  log = StringIO()
  set_up_si(var_dict = {"resolution": 3, "use_local_aniso": True},
    crystal_symmetry = crystal.symmetry((20, 20, 20, 90, 90, 90), "P1"),
    map = flex.double(flex.grid(8, 8, 8), 0), out = log)
  assert log.getvalue().count(note + "use_local_aniso = True\n") == 1, \
    log.getvalue()

def run_get_target_boxes(map_data, crystal_symmetry, output_directory):
  """get_target_boxes as local sharpening calls it; returns its log and what
  reached file descriptor 1 (standard output) meanwhile. The capture is at
  the descriptor because the out = sys.stdout defaults in
  segment_and_split_map are bound at import."""
  from cctbx.maptbx.segment_and_split_map import sharpening_info, \
    get_target_boxes
  si = sharpening_info(n_real = map_data.all())
  si.crystal_symmetry = crystal_symmetry
  si.resolution = 3
  si.solvent_fraction = 0.88
  si.box_size = [40, 40, 40]
  si.target_n_overlap = 10
  si.output_directory = output_directory
  out = StringIO()
  sys.stdout.flush()
  saved_fd = os.dup(1)
  with open(PREFIX + "stdout.txt", "w+") as captured:
    os.dup2(captured.fileno(), 1)
    try:
      get_target_boxes(si = si, map = map_data.deep_copy(), out = out)
    finally:
      sys.stdout.flush()
      sys.__stdout__.flush()
      os.dup2(saved_fd, 1)
      os.close(saved_fd)
    captured.seek(0)
    stdout = captured.read()
  os.remove(PREFIX + "stdout.txt")
  return out.getvalue(), stdout

def tst_local_sharpening_output_dir():
  """The segmentation that local sharpening runs (get_target_boxes) writes
  its files under the output directory it is given, not into ./segmented_maps,
  and its log to the stream it is given, not to standard output. With the
  default output directory, however spelled, the files stay in
  ./segmented_maps (checked only where the test creates that folder)."""
  from iotbx.map_model_manager import map_model_manager
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  map_data = mmm.map_manager().map_data()
  crystal_symmetry = mmm.map_manager().crystal_symmetry()
  # two regions, one with a name PHIL would change if it were not quoted
  names = [PREFIX + "region_1", PREFIX + "region  2;x"]
  for name in names:
    shutil.rmtree(name, ignore_errors = True)
  # other tests may write here at the same time: look only at our names
  def ours():
    return set(e for e in os.listdir(".") if e.startswith(PREFIX)
      or e in ("segmented_maps", "sharpening_centers.pdb",
        "ncs_sharpening_centers.pdb", "segment_and_split_map_info.pkl"))
  before = ours()
  for name in names:
    os.mkdir(name)
    log, stdout = run_get_target_boxes(map_data, crystal_symmetry, name)
    new = ours() - before
    assert new == set([name]), \
      "output_directory = %s: new entries here: %s" % (name, sorted(new))
    assert stdout == "", "output_directory = %s: written to stdout:\n%s" % (
      name, stdout)
    info_file = os.path.join(name, "segmented_maps",
      "segment_and_split_map_info.pkl")
    assert os.path.isfile(info_file), \
      "output_directory = %s: no %s; it has %s" % (
      name, info_file, os.listdir(name))
    for text in ["Writing summary information to: %s" % info_file,
        "Atoms written to %s" % os.path.join(name, "sharpening_centers.pdb"),
        "Atoms written to %s" % os.path.join(name,
          "ncs_sharpening_centers.pdb")]:
      assert text in log, "output_directory = %s: not in the log: %s" % (
        name, text)
    shutil.rmtree(name)
  # the default directory, in three spellings
  if os.path.exists("segmented_maps"):
    print("segmented_maps exists here: default-directory cases not run")
    return
  for name in ["segmented_maps", "segmented_maps" + os.sep,
      os.path.join(".", "segmented_maps")]:
    os.mkdir("segmented_maps")
    try:
      log, stdout = run_get_target_boxes(map_data, crystal_symmetry, name)
      info_file = os.path.join("segmented_maps",
        "segment_and_split_map_info.pkl")
      assert os.path.isfile(info_file), "output_directory = %s: no %s" % (
        name, info_file)
    finally:
      shutil.rmtree("segmented_maps")  # created by this test

def tst_sharpen_only():
  """With sharpen_only = True, segment_and_split_map stops after sharpening,
  returns the tracking data, with the solvent fraction from the sharpening
  step, and writes the sharpened map on the grid of the input map."""
  from iotbx.map_model_manager import map_model_manager
  from cctbx.maptbx.box import with_bounds
  from cctbx.maptbx.segment_and_split_map import run
  import iotbx.mrcfile
  from scitbx.array_family import flex
  map_file = PREFIX + "sharpen_only.ccp4"
  out_dir = PREFIX + "sharpen_only_out"
  shutil.rmtree(out_dir, ignore_errors = True)
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  # a box, so that the map file has an origin of (5, 5, 5) and a grid
  #  smaller than its unit_cell_grid; solvent_content is given so that
  #  the result does not depend on how it would be estimated
  with_bounds(mmm.map_manager(), lower_bounds = (5, 5, 5),
    upper_bounds = (24, 34, 26)).map_manager().write_map(map_file)
  log = StringIO()
  map_data, ncs_obj, tracking_data = run(["map_file = %s" % map_file,
    "resolution = 3", "solvent_content = 0.5",
    "resolution_dependent_b = 0.5 1 1.5", "sharpen_only = True",
    "output_directory = %s" % out_dir,
    "sharpened_map_file = sharpened.ccp4"], out = log)
  assert (map_data, ncs_obj) == (None, None), (map_data, ncs_obj)
  assert "Stopping after sharpening" in log.getvalue(), \
    "no stop after sharpening in the log:\n" + log.getvalue()[-500:]
  assert tracking_data.solvent_fraction is not None, \
    "no solvent_fraction in tracking_data"
  file_name = os.path.join(out_dir, "sharpened.ccp4")
  assert os.path.isfile(file_name), "no %s; %s has %s" % (
    file_name, out_dir, os.listdir(out_dir) if os.path.isdir(out_dir) else None)
  m_in = iotbx.mrcfile.map_reader(file_name = map_file)
  m_out = iotbx.mrcfile.map_reader(file_name = file_name)
  for name, v_in, v_out in (
      ("origin", m_in.data.origin(), m_out.data.origin()),
      ("grid", m_in.data.all(), m_out.data.all()),
      ("unit_cell_grid", m_in.unit_cell_grid, m_out.unit_cell_grid)):
    assert tuple(v_out) == tuple(v_in), (name, "in", v_in, "out", v_out)
  assert m_out.unit_cell().is_similar_to(m_in.unit_cell()), (
    m_in.unit_cell().parameters(), m_out.unit_cell().parameters())
  cc = flex.linear_correlation(m_in.data.as_double().as_1d(),
    m_out.data.as_double().as_1d()).coefficient()
  assert cc < 0.95, "written map is the input map (cc %.4f)" % cc

def tst_sharpened_map_cell_and_grid():
  """The sharpened map has the unit-cell grid and origin of the input map
  file, and the unit cell of the file or, with crystal_symmetry for the map
  in the file, that cell scaled to the unit-cell grid; for map_data, the
  given crystal_symmetry and the map's own grid. The map file without
  crystal_symmetry is the unchanged reference path. The space group written
  is that of crystal_symmetry for a full map (file or map_data) and that of
  the file for a box cut from a larger cell; a box cell whose full cell does
  not fit the file's space group is refused."""
  import iotbx.mrcfile
  from cctbx import crystal
  from iotbx.map_model_manager import map_model_manager
  from libtbx.test_utils import approx_equal
  from libtbx.utils import Sorry
  from scitbx.array_family import flex
  from cctbx.maptbx.segment_and_split_map import run
  out_dir = PREFIX + "map_data_out"
  box_file = PREFIX + "map_data_box.ccp4"
  logs = []
  def sharpened_map(args, **kw):
    shutil.rmtree(out_dir, ignore_errors = True)
    log = StringIO()
    try:
      run(["resolution = 3", "b_iso = 50", "solvent_content = 0.5",
        "shift_only = True", "density_select = False",
        "output_directory = %s" % out_dir] + args, out = log, **kw)
    finally:
      logs.append(log.getvalue())
    return iotbx.mrcfile.map_reader(
      file_name = os.path.join(out_dir, "sharpened_map.ccp4"))
  def check(m, mm, origin, case, scale = 1):
    cell = mm.crystal_symmetry().unit_cell().parameters()
    cell = [x * scale for x in cell[:3]] + list(cell[3:])
    assert approx_equal(m.unit_cell().parameters(), cell, eps = 0.01), \
      (case, m.unit_cell().parameters(), cell)
    assert tuple(m.unit_cell_grid) == tuple(mm.unit_cell_grid), \
      (case, m.unit_cell_grid, mm.unit_cell_grid)
    assert m.map_data().origin() == origin, (case, m.map_data().origin(),
      origin)
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  mm = mmm.map_manager()
  m = sharpened_map([], map_data = mm.map_data(),
    crystal_symmetry = mm.crystal_symmetry())
  check(m, mm, (0, 0, 0), "map_data")
  mmm.box_all_maps_with_bounds_and_shift_origin(lower_bounds = (5, 5, 5),
    upper_bounds = (20, 25, 20))
  mmm.map_manager().write_map(box_file)
  m = sharpened_map(["map_file = %s" % box_file])
  check(m, mm, (5, 5, 5), "box file")  # reference: right before the fix too
  box_symmetry = iotbx.mrcfile.map_reader(
    file_name = box_file).crystal_symmetry()
  m = sharpened_map(["map_file = %s" % box_file],
    crystal_symmetry = box_symmetry)
  check(m, mm, (5, 5, 5), "box file and crystal_symmetry")
  # the box in the file given a cell 1.25 times its own: the full cell
  #  written is 1.25 times that of the file
  p = box_symmetry.unit_cell().parameters()
  m = sharpened_map(["map_file = %s" % box_file],
    crystal_symmetry = crystal.symmetry(
      tuple([x * 1.25 for x in p[:3]]) + tuple(p[3:]), "P1"))
  check(m, mm, (5, 5, 5), "box file and crystal_symmetry * 1.25", 1.25)
  # space group. A full map in a P 4 file: crystal_symmetry gives the group
  #  written, as it does for map_data, with a note when it is not the file's
  p4_file = PREFIX + "map_data_p4.ccp4"
  p4 = crystal.symmetry((40, 40, 50, 90, 90, 90), "P 4")
  p1 = crystal.symmetry((40, 40, 50, 90, 90, 90), "P 1")
  n = mm.map_data().all()
  def write_p4(file_name, symmetry, unit_cell_grid):
    iotbx.mrcfile.write_ccp4_map(file_name = file_name,
      unit_cell = symmetry.unit_cell(), space_group = symmetry.space_group(),
      unit_cell_grid = unit_cell_grid, map_data = mm.map_data(),
      labels = flex.std_string(["p4"]))
  def group(m):
    return m.unit_cell_crystal_symmetry().space_group()
  p4_group, p1_group = p4.space_group(), p1.space_group()
  write_p4(p4_file, p4, n)
  note = "NOTE: space group P 1 of crystal_symmetry used instead of P 4"
  values = {}
  for case, args, kw, expected, noted in (
      ("P 4 file", ["map_file = %s" % p4_file], {}, p4_group, False),
      ("P 4 file and P 4", ["map_file = %s" % p4_file],
        {"crystal_symmetry": p4}, p4_group, False),
      ("P 4 file and P 1", ["map_file = %s" % p4_file],
        {"crystal_symmetry": p1}, p1_group, True),
      ("map_data and P 1", [], {"crystal_symmetry": p1,
        "map_data": iotbx.mrcfile.map_reader(
          file_name = p4_file).data.as_double()}, p1_group, False)):
    m = sharpened_map(args, **kw)
    assert group(m) == expected, (case, str(group(m).info()))
    assert logs[-1].count(note) == int(noted), (case, logs[-1])
    assert logs[-1].count("NOTE: space group") == int(noted), (case,
      logs[-1])
    assert approx_equal(m.unit_cell().parameters(), p4.unit_cell(
      ).parameters(), eps = 0.01), (case, m.unit_cell().parameters())
    values[case] = m.data.as_double().as_1d()
  assert approx_equal(values["P 4 file and P 1"], values["map_data and P 1"],
    eps = 1.e-4, out = None), "file and map_data routes differ"
  # the same file given a P 1 cell with a != b: that cell, in P 1
  m = sharpened_map(["map_file = %s" % p4_file], crystal_symmetry =
    crystal.symmetry((40, 44, 50, 90, 90, 90), "P1"))
  assert group(m) == p1_group, str(group(m).info())
  assert approx_equal(m.unit_cell().parameters()[:3], (40, 44, 50),
    eps = 0.01), m.unit_cell().parameters()
  # a box from a P 4 cell twice its size: crystal_symmetry is that of the
  #  box, the full cell keeps the file's group, and no note is written
  p4_box_file = PREFIX + "map_data_p4_box.ccp4"
  write_p4(p4_box_file, crystal.symmetry((80, 80, 100, 90, 90, 90), "P 4"),
    tuple([2 * x for x in n]))
  m = sharpened_map(["map_file = %s" % p4_box_file], crystal_symmetry = p1)
  assert group(m) == p4_group, str(group(m).info())
  assert "NOTE: space group" not in logs[-1], logs[-1]
  assert approx_equal(m.unit_cell().parameters()[:3], (80, 80, 100),
    eps = 0.01), m.unit_cell().parameters()
  # a box cell that gives a full cell with a != b is refused before anything
  #  is written
  try:
    sharpened_map(["map_file = %s" % p4_box_file], crystal_symmetry =
      crystal.symmetry((40, 44, 50, 90, 90, 90), "P1"))
  except Sorry as e:
    assert "does not fit the space group P 4" in str(e), str(e)
  else:
    raise AssertionError("P 4 box and cell 40 44 50: no Sorry")
  assert not os.path.exists(os.path.join(out_dir, "sharpened_map.ccp4")), \
    "P 4 box and cell 40 44 50: sharpened map written"

def tst_au_box_bounds_on_original_map():
  """get_bounds_for_au_box returns grid points of the original map, so a box
  cut from the original map with them holds the asymmetric-unit sites it
  returns, also when the density-selected box does not start at the map
  origin."""
  from libtbx import group_args
  from libtbx.utils import null_out
  from scitbx import matrix
  from cctbx import crystal, maptbx
  from cctbx.array_family import flex
  from cctbx.maptbx.segment_and_split_map import get_params_from_args, \
    get_bounds_for_au_box
  from mmtbx.ncs.ncs import ncs
  random.seed(0)
  flex.set_random_seed(0)
  # a 40 A P1 cell sampled at 1 A, with two copies of a three-atom blob
  #  related by a two-fold axis along z through (20, 20, z)
  cs = crystal.symmetry((40, 40, 40, 90, 90, 90), "P1")
  rotation = matrix.sqr((-1, 0, 0, 0, -1, 0, 0, 0, 1))
  translation = matrix.col((40, 40, 0))
  sites_a = [matrix.col(s) for s in ((10, 18, 20), (12, 22, 20), (14, 20, 24))]
  sites = sites_a + [rotation * s + translation for s in sites_a]
  map_data = flex.double(flex.grid(40, 40, 40), 0.)
  for s in sites:  # a Gaussian blob, 4 A around each site
    for d in flex.nested_loop((-4, -4, -4), (5, 5, 5), False):
      i = tuple(int(x) + k for x, k in zip(s, d))
      map_data[i] += math.exp(-(matrix.col(i) - s).length_sq() / 4.)
  ncs_object = ncs()
  ncs_object.import_ncs_group(ncs_rota_matr = [matrix.sqr(
    (1, 0, 0, 0, 1, 0, 0, 0, 1)), rotation],
    trans_orth = [matrix.col((0, 0, 0)), translation])
  # the density-selected box: grid points (5, 5, 10) to (35, 35, 36) of the
  #  original map, with its origin moved to (0, 0, 0)
  first, last = (5, 5, 10), (35, 35, 36)
  box_map = maptbx.copy(map_data, first, last)
  box_map = box_map.shift_origin()
  shift_cart = tuple(-i for i in first)  # 1 A grid
  box = group_args(map_box = box_map, gridding_first = first,
    shift_cart = shift_cart,
    box_crystal_symmetry = crystal.symmetry(
      tuple(box_map.all()) + (90, 90, 90), "P1"),
    ncs_object = ncs_object.coordinate_offset(
      coordinate_offset = matrix.col(shift_cart)))
  params = get_params_from_args(["resolution=3", "random_points=10",
    "n_au_box=1", "write_output_maps=False"])
  lower_bounds, upper_bounds, sites_cart = get_bounds_for_au_box(params,
    box = box, out = null_out())
  assert lower_bounds is not None, "no au box found"
  # every returned site (original frame, 1 A grid) is inside the bounds
  outside = [tuple(round(x, 1) for x in s) for s in sites_cart
    if not all(l - 0.5 <= x <= u + 0.5
      for x, l, u in zip(s, lower_bounds, upper_bounds))]
  assert not outside, "bounds %s to %s; %d of %d sites outside, first %s" % (
    lower_bounds, upper_bounds, len(outside), sites_cart.size(), outside[0])
  # and the box is close to the sites: within the boundary tolerance (the
  #  resolution, 3 A) plus one grid point on each side
  for k in range(3):
    x_min = min(s[k] for s in sites_cart)
    x_max = max(s[k] for s in sites_cart)
    assert x_min - 4 <= lower_bounds[k] and upper_bounds[k] <= x_max + 4, \
      "axis %d: bounds %s to %s, sites %.1f to %.1f" % (
      k, lower_bounds[k], upper_bounds[k], x_min, x_max)

def tst_kurtosis_score():
  """score_map with sharpening_target = kurtosis scores the map by its
  kurtosis, with or without a solvent fraction."""
  from libtbx.utils import null_out
  from cctbx.array_family import flex
  from cctbx import crystal
  import cctbx.maptbx.segment_and_split_map as ssm
  values = [10.] + [float(2 * (i % 2) - 1) for i in range(1, 512)]  # a peak
  n = len(values)
  mean = sum(values) / n
  variance = sum((v - mean)**2 for v in values) / n
  expected = sum((v - mean)**4 for v in values) / n / variance**2
  for solvent_fraction in (None, 0.5):
    map_data = flex.double(values)
    map_data.reshape(flex.grid(8, 8, 8))
    params = ssm.master_phil.extract()
    params.map_modification.sharpening_target = "kurtosis"
    params.crystal_info.use_sg_symmetry = False
    params.crystal_info.resolution = 3.
    info = ssm.sharpening_info()
    info.update_with_params(params = params,
      solvent_fraction = solvent_fraction)
    info.crystal_symmetry = crystal.symmetry((16, 16, 16, 90, 90, 90), "P1")
    result = ssm.score_map(map_data = map_data, sharpening_info_obj = info,
      out = null_out())
    assert result.score is not None and \
      abs(result.score - expected) < 1.e-8, \
      "solvent fraction %s: score %s, expected kurtosis %s" % (
      solvent_fraction, result.score, expected)

def tst_site_mask_empty():
  """mask_from_sites_and_map marks only grid points near the sites, whatever
  the map values (here almost all exactly 1)."""
  from cctbx.array_family import flex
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
    assert marked == expected, "%d sites: %d points marked, first %s" % (
      sites_cart.size(), len(marked), marked[:3])

def tst_magnification_map():
  """With a magnification other than 1, a map read from a file and no
  sharpening, the magnified map is written: cell lengths times the
  magnification, the same unit-cell grid, origin, grid and density values
  as the input map."""
  from iotbx.map_model_manager import map_model_manager
  from cctbx.maptbx.box import with_bounds
  from cctbx.maptbx.segment_and_split_map import run
  import iotbx.mrcfile
  from scitbx.array_family import flex
  map_file = PREFIX + "magnification.ccp4"
  out_dir = PREFIX + "magnification_out"
  shutil.rmtree(out_dir, ignore_errors = True)
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  # a box, so that the grid of the map differs from its unit_cell_grid;
  #  soft_mask = False because the soft mask needs phenix
  with_bounds(mmm.map_manager(), lower_bounds = (5, 5, 5),
    upper_bounds = (24, 34, 26)).map_manager().write_map(map_file)
  magnification = 1.25
  run(["map_file = %s" % map_file, "resolution = 3",
    "solvent_content = 0.5", "shift_only = True", "auto_sharpen = False",
    "soft_mask = False", "magnification = %s" % magnification,
    "output_directory = %s" % out_dir], out = StringIO())
  file_name = os.path.join(out_dir, "magnification_map.ccp4")
  assert os.path.isfile(file_name), "no %s; %s has %s" % (
    file_name, out_dir, os.listdir(out_dir) if os.path.isdir(out_dir) else None)
  m_in = iotbx.mrcfile.map_reader(file_name = map_file)
  m_out = iotbx.mrcfile.map_reader(file_name = file_name)
  cell_in = m_in.unit_cell().parameters()
  cell_out = m_out.unit_cell().parameters()
  expected = tuple(magnification * x for x in cell_in[:3]) + cell_in[3:]
  assert max(abs(a - b) for a, b in zip(cell_out, expected)) < 1.e-3, (
    "cell", cell_out, "expected", expected)
  for name, v_in, v_out in (
      ("origin", m_in.data.origin(), m_out.data.origin()),
      ("grid", m_in.data.all(), m_out.data.all()),
      ("unit_cell_grid", m_in.unit_cell_grid, m_out.unit_cell_grid)):
    assert tuple(v_out) == tuple(v_in), (name, "in", v_in, "out", v_out)
  difference = flex.max(flex.abs(
    m_out.data.as_double().as_1d() - m_in.data.as_double().as_1d()))
  assert difference < 1.e-6, "density changed by up to %s" % difference

def tst_helical_z_restriction():
  """restrict_z_distance_for_helical_symmetry is a distance in A along z: the
  number of grid points kept on each side of the middle follows from the
  spacing along z of the grid planes (cell edge c over the number of points
  if c is along z; less if c is tilted), not from the angle gamma."""
  from cctbx import crystal
  from scitbx.array_family import flex
  from libtbx import group_args
  from cctbx.maptbx.segment_and_split_map import \
    get_bounds_for_helical_symmetry
  params = group_args(map_modification = group_args(
    restrict_z_distance_for_helical_symmetry = 20.))
  n_z = 200
  box = group_args(
    map_data = flex.double(flex.grid(50, 50, n_z)),
    map_box = flex.double(flex.grid(50, 50, n_z//2)), # (not used for this)
    gridding_first = (0, 0, 0),
    gridding_last = (49, 49, n_z - 1))
  for c, beta, gamma in [(90., 90., 90.), (200., 90., 90.),
      (200., 90., 120.), (50., 90., 90.),
      (180., 30., 90.), (200., 60., 120.)]: # the last two: c tilted from z
    crystal_symmetry = crystal.symmetry((50., 50., c, 90., beta, gamma), "P1")
    lower_bounds, upper_bounds = get_bounds_for_helical_symmetry(
      params, box = box, crystal_symmetry = crystal_symmetry)
    # alpha is 90: planes of constant z index are this far apart
    cb, sg = math.cos(math.radians(beta)), math.sin(math.radians(gamma))
    n_each_side = int(0.5 + 20./((c/n_z)*math.sqrt(1 - cb**2/sg**2)))
    z_middle = (n_z - 1)//2
    expected = (max(0, z_middle - n_each_side),
      min(n_z - 1, z_middle + n_each_side))
    assert (lower_bounds[2], upper_bounds[2]) == expected, (
      c, beta, gamma, lower_bounds[2], upper_bounds[2], expected)
    assert lower_bounds[:2] == [0, 0] and upper_bounds[:2] == [49, 49]

def tst_optimizer_returns_its_best_map():
  """optimize_b_blur_or_d_cut_or_b_iso returns the map that goes with the
  settings it returns: when it finds better settings than the starting
  ones, the returned map is the one made with them (and carries their
  b_iso), not the starting map."""
  from scitbx.array_family import flex
  from libtbx.utils import null_out
  from cctbx.maptbx import segment_and_split_map as ssm
  from copy import deepcopy
  mm, map_coeffs = get_sharpening_test_map()
  crystal_symmetry = mm.crystal_symmetry()
  f_array, phases = ssm.map_coeffs_as_fp_phi(map_coeffs)
  original_b_iso = ssm.get_b_iso(f_array, d_min = 3.)
  si = get_sharpening_test_info(mm, b_iso = original_b_iso, b_sharpen = 0.)
  start_map_and_b = ssm.apply_sharpening(f_array = f_array, phases = phases,
    sharpening_info_obj = si, crystal_symmetry = crystal_symmetry,
    out = null_out())
  si = ssm.score_map(map_data = start_map_and_b.map_data,
    sharpening_info_obj = si, out = null_out())
  start_score = si.score
  new_si, new_map_and_b = ssm.optimize_b_blur_or_d_cut_or_b_iso(
    optimization_target = 'b_iso', local_best_si = si,
    local_best_map_and_b = start_map_and_b, si_id_list = [],
    si_score_list = [], delta_b = 20., original_b_iso = original_b_iso,
    f_array = f_array, phases = phases, out = null_out())
  # the optimizer improved on the start (otherwise this test shows nothing)
  assert new_si.score > start_score + 1, (new_si.score, start_score)
  assert abs(new_si.b_iso - original_b_iso) > 10, (new_si.b_iso,
    original_b_iso)
  # the returned map has the returned score and the returned b_iso
  score_of_returned_map = ssm.score_map(map_data = new_map_and_b.map_data,
    sharpening_info_obj = deepcopy(new_si), out = null_out()).score
  assert abs(score_of_returned_map - new_si.score) < 1.e-6, (
    score_of_returned_map, new_si.score)
  assert abs(new_map_and_b.final_b_iso - new_si.b_iso) < 1.e-3, (
    new_map_and_b.final_b_iso, new_si.b_iso)
  assert abs(new_map_and_b.starting_b_iso - original_b_iso) < 1.e-3
  # and it is the map that these settings give
  expected = ssm.apply_sharpening(f_array = f_array, phases = phases,
    sharpening_info_obj = deepcopy(new_si),
    crystal_symmetry = crystal_symmetry, out = null_out())
  cc = flex.linear_correlation(new_map_and_b.map_data.as_1d(),
    expected.map_data.as_1d()).coefficient()
  assert cc > 0.9999, cc
  # a best trial with no sharpening (the map as it is) also carries its
  # b_iso: start 20 above the b_iso of the map, one cycle, one step each way
  # (b_iso of the map as a whole number, so that the trial has b_sharpen 0
  # exactly on any platform)
  whole_b_iso = float(round(original_b_iso))
  si = ssm.sharpening_info(crystal_symmetry = crystal_symmetry,
    n_real = mm.map_data().all(), resolution = 3.,
    sharpening_method = 'b_iso', sharpening_target = 'kurtosis',
    b_iso = whole_b_iso + 20., b_sharpen = -20., n_bins = 20,
    k_sharpen = 0, b_blur_hires = 200., wrapping = False)
  si.solvent_fraction = None
  si.sa_percent = 30.
  si.max_regions_to_test = 30
  si.region_weight = 20.
  start_map_and_b = ssm.apply_sharpening(f_array = f_array, phases = phases,
    sharpening_info_obj = si, crystal_symmetry = crystal_symmetry,
    out = null_out())
  si = ssm.score_map(map_data = start_map_and_b.map_data,
    sharpening_info_obj = si, out = null_out())
  new_si, new_map_and_b = ssm.optimize_b_blur_or_d_cut_or_b_iso(
    optimization_target = 'b_iso', local_best_si = si,
    local_best_map_and_b = start_map_and_b, si_id_list = [],
    si_score_list = [], delta_b = 20., original_b_iso = whole_b_iso,
    f_array = f_array, phases = phases, n_cycle_optimize = 1, n_range = 1,
    out = null_out())
  assert new_si.b_sharpen == 0, new_si.b_sharpen
  assert new_map_and_b.final_b_iso is not None
  assert new_map_and_b.final_b_iso == whole_b_iso, (
    new_map_and_b.final_b_iso, whole_b_iso)

def tst_resolution_dependent_target_model():
  """Resolution-dependent sharpening (refine_sharpening.run, as called from
  segment_and_split_map) with residual_target = model, which has no route,
  stops with a Sorry that names the targets that can be used."""
  from libtbx.utils import Sorry, null_out
  import cctbx.maptbx.segment_and_split_map as ssm
  from cctbx.maptbx.refine_sharpening import run as refine_sharpening
  params = ssm.master_phil.extract()
  params.map_modification.residual_target = "model"
  params.crystal_info.resolution = 3.
  info = ssm.sharpening_info()
  info.update_with_params(params = params, solvent_fraction = 0.5)
  try:
    refine_sharpening(map_coeffs = None, sharpening_info_obj = info,
      out = null_out())
  except Sorry as e:
    message = str(e)
  else:
    message = None
  assert message == "residual_target must be kurtosis or adjusted_sa", \
    message

def tst_nearest_lattice_points():
  """get_nearest_lattice_points gives back the indices that the
  reciprocal-space vectors were made from, in any cell."""
  from cctbx import uctbx
  from cctbx.array_family import flex
  from cctbx.maptbx.refine_sharpening import get_nearest_lattice_points
  indices = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (3, -2, 5), (-4, 7, 1),
    (2, 2, -6)]
  for parameters in [
      (30, 40, 50, 90, 90, 90),    # orthogonal
      (30, 40, 50, 90, 110, 90),   # monoclinic
      (40, 40, 50, 90, 90, 120),   # hexagonal
      (30, 40, 50, 80, 95, 105)]:  # triclinic
    unit_cell = uctbx.unit_cell(parameters)
    vectors = flex.vec3_double(
      [unit_cell.reciprocal_space_vector(h) for h in indices])
    found = get_nearest_lattice_points(unit_cell, vectors)
    assert list(found) == indices, (parameters, list(found))
  # vectors that are not at lattice points: no lattice point within three
  # indices of the one found is nearer (rounding each index separately is
  # not enough in a skew cell)
  from scitbx import matrix
  import itertools
  fractional = [(0.49, -0.49, 0), (0.45, 0.45, 0.3), (-2.4, 1.45, 3.55),
    (0.3, 0.2, -0.1), (5.5, -3.48, 0.51), (0.4, 0.45, 0)]
  for parameters in [
      (30, 40, 50, 90, 90, 90),
      (30, 30, 40, 90, 90, 60),
      (30, 300, 40, 90, 90, 60), # nearest up to three indices from rounded
      (40, 40, 50, 90, 90, 120),
      (30, 40, 50, 80, 95, 105),
      (30, 40, 50, 65, 115, 70)]:
    unit_cell = uctbx.unit_cell(parameters)
    f_transpose = matrix.sqr(unit_cell.fractionalization_matrix()).transpose()
    vectors = flex.vec3_double([f_transpose*matrix.col(u) for u in fractional])
    found = get_nearest_lattice_points(unit_cell, iter(vectors))
    assert found.size() == vectors.size()
    for s, h in zip(vectors, found):
      def dist(index):
        return (f_transpose*matrix.col(index) - matrix.col(s)).length()
      d_found = dist(h)
      for offset in itertools.product(range(-3, 4), repeat = 3):
        other = tuple(a + b for a, b in zip(h, offset))
        assert d_found <= dist(other) + 1.e-9, (parameters, s, h, other)
  # two points at the same distance to within rounding error (here
  # (1, 0, 0) and (0, 0, 0)): the one from rounding each index is given
  unit_cell = uctbx.unit_cell((30, 30, 40, 90, 90, 60))
  f_transpose = matrix.sqr(unit_cell.fractionalization_matrix()).transpose()
  vectors = flex.vec3_double([f_transpose*matrix.col((0.6 - 1.e-12, 0.2, 0))])
  found = get_nearest_lattice_points(unit_cell, vectors)
  assert list(found) == [(1, 0, 0)], list(found)

def get_sharpening_test_map():
  """A small generated map and its map coefficients"""
  from libtbx.utils import null_out
  from iotbx.map_model_manager import map_model_manager
  mmm = map_model_manager(log = null_out())
  mmm.generate_map(n_residues = 10, d_min = 3., box_cushion = 3)
  mm = mmm.map_manager()
  return mm, mm.map_as_fourier_coefficients(d_min = 3.)

def get_sharpening_test_info(mm, b_iso, b_sharpen):
  """A sharpening_info for the map of get_sharpening_test_map: b_iso
  sharpening scored by the kurtosis alone"""
  import cctbx.maptbx.segment_and_split_map as ssm
  si = ssm.sharpening_info(crystal_symmetry = mm.crystal_symmetry(),
    n_real = mm.map_data().all(), resolution = 3.,
    sharpening_method = "b_iso", sharpening_target = "kurtosis",
    b_iso = b_iso, b_sharpen = b_sharpen, n_bins = 20, k_sharpen = 10,
    b_blur_hires = 200., wrapping = False)
  si.solvent_fraction = None # the score is then the kurtosis alone
  si.sa_percent = 30.
  si.max_regions_to_test = 30
  si.region_weight = 20.
  return si

def tst_refine_sharpening_removed_arguments():
  """refine_sharpening.run and refinery do not have the four arguments that
  were removed (rmsd, fraction_complete, target_sthol2,
  target_scale_factors)."""
  import inspect
  from cctbx.maptbx.refine_sharpening import run, refinery
  for name in ("rmsd", "fraction_complete", "target_sthol2",
      "target_scale_factors"):
    for function in (run, refinery):
      assert name not in inspect.signature(function).parameters, \
        "%s has the argument %s" % (function.__name__, name)

def tst_refine_sharpening_runs():
  """refine_sharpening.run with each residual_target that it offers sharpens
  a map (it calls refinery twice): the amplitudes change."""
  from libtbx.utils import null_out
  from cctbx.maptbx.refine_sharpening import run as refine_sharpening
  from scitbx.array_family import flex
  mm, coeffs = get_sharpening_test_map()
  starting = flex.abs(coeffs.data())
  for target in ("kurtosis", "adjusted_sa"):
    amplitudes, phases = refine_sharpening(map_coeffs = coeffs,
      resolution = 3., residual_target = target, solvent_fraction = .5,
      n_bins = 10, n_real = mm.map_data().all(), d_min_ratio = .833,
      out = null_out())
    assert amplitudes.size() == coeffs.size(), (target, amplitudes.size())
    assert phases.size() == coeffs.size(), (target, phases.size())
    # the relative change is about 0.95 for kurtosis and 0.33 for
    # adjusted_sa (0 without refinement)
    change = flex.sum(flex.abs(amplitudes.data() - starting)) / \
      flex.sum(starting)
    print(target, "relative change of amplitudes %.3f" % change)
    assert change > 0.05, (target, change)

def tst_record_b_iso():
  """run_sharpen_and_score records the starting and final b_iso of its map,
  and map_and_b_object.record_b_iso sets values only where they are not
  yet set (None and zero count as not set)."""
  from libtbx.utils import null_out
  import cctbx.maptbx.segment_and_split_map as ssm
  mm, coeffs = get_sharpening_test_map()
  f_array, phases = ssm.map_coeffs_as_fp_phi(coeffs)
  original_b = ssm.get_b_iso(f_array, d_min = 3.)
  si = get_sharpening_test_info(mm, b_iso = original_b - 20.,
    b_sharpen = 20.)
  result = ssm.run_sharpen_and_score(f_array = f_array, phases = phases,
    local_si = si, crystal_symmetry = mm.crystal_symmetry(),
    original_b_iso = original_b, m = "b_iso", return_bsi = True,
    out = null_out())
  assert result.local_map_and_b.starting_b_iso == original_b, (
    result.local_map_and_b.starting_b_iso, original_b)
  assert abs(result.local_map_and_b.final_b_iso - (original_b - 20.)) < 0.01, (
    result.local_map_and_b.final_b_iso, original_b)
  for start, final, expected in ((None, None, (10., 20.)),
      (0, 0, (10., 20.)), (5., None, (5., 20.)), (None, 7., (10., 7.)),
      (5., 7., (5., 7.))):
    map_and_b = ssm.map_and_b_object(starting_b_iso = start,
      final_b_iso = final)
    map_and_b.record_b_iso(10., 20.)
    assert (map_and_b.starting_b_iso, map_and_b.final_b_iso) == expected, (
      start, final, map_and_b.starting_b_iso, map_and_b.final_b_iso)

def tst_fraction_complete_removed():
  """The option fraction_complete of auto-sharpening, which was accepted and
  not used, is removed: auto_sharpen_map_or_map_coeffs refuses it and
  sharpening_info does not have it. Its parameter is deprecated: a command
  line that sets it still runs auto_sharpen and is read by
  segment_and_split_map, each giving a deprecation warning, and the
  parameter listing with the default value does not show it."""
  import warnings
  from libtbx.phil import PhilDeprecationWarning
  import cctbx.maptbx.segment_and_split_map as ssm
  from cctbx.maptbx import auto_sharpen
  error = ""
  try:
    ssm.auto_sharpen_map_or_map_coeffs(fraction_complete = 0.5)
  except TypeError as e: # the keyword is refused before the function runs
    error = str(e)
  except AssertionError: # the function ran (and stopped: no resolution)
    pass
  assert "fraction_complete" in error, (
    "auto_sharpen_map_or_map_coeffs takes fraction_complete", error)
  mm, _ = get_sharpening_test_map()
  def run_auto_sharpen(args, log):
    return auto_sharpen.run(args = args + ["resolution = 3",
      "auto_sharpen_methods = no_sharpening"], map_data = mm.map_data(),
      crystal_symmetry = mm.crystal_symmetry(), write_output_files = False,
      return_map_data_only = True, out = log)
  for args in ([], ["fraction_complete = 0.5"]):
    for name, get in (
        ("auto_sharpen", lambda log: run_auto_sharpen(args, log)),
        ("segment_and_split_map", lambda log: ssm.get_params(args,
          return_params_only = True, out = log))):
      log = StringIO()
      with warnings.catch_warnings(record = True) as caught:
        warnings.simplefilter("always")
        result = get(log)
      messages = [str(w.message) for w in caught
        if issubclass(w.category, PhilDeprecationWarning)]
      expected = ["map_modification.fraction_complete is deprecated - "
        "not recommended for use."] if args else []
      assert messages == expected, (name, args, messages)
      assert "not recognised" not in log.getvalue(), (name, args,
        log.getvalue())
      if not args: # not in the parameter listing auto_sharpen prints
        assert "fraction_complete" not in log.getvalue(), (name,
          log.getvalue())
      if name == "segment_and_split_map": # params of a sharpening_info
        si = ssm.sharpening_info()
        si.update_with_params(params = result,
          crystal_symmetry = mm.crystal_symmetry())
        assert not hasattr(si, "fraction_complete"), args

@contextlib.contextmanager
def phenix_not_importable():
  """Inside the block phenix (iterated_solvent_fraction) cannot be imported;
  afterwards the phenix modules that were loaded are back."""
  saved = dict((k, v) for k, v in sys.modules.items()
    if k == "phenix" or k.startswith("phenix."))
  for k in saved:
    del sys.modules[k]
  sys.modules["phenix"] = None
  try:
    yield
  finally:
    sys.modules.pop("phenix", None)
    sys.modules.update(saved)

def tst_box_solvent_fraction_without_phenix():
  """Without phenix, the solvent fraction of a box that local sharpening
  cuts out (select_box_map_data; the box keeps its position in the map as
  its origin) comes from the low-resolution mask of the box, as it does for
  the same box with its origin at (0, 0, 0). Called on that box directly,
  get_iterated_solvent_fraction gives the same fraction and a mask with the
  origin of the box."""
  from libtbx.utils import null_out
  from iotbx.map_model_manager import map_model_manager
  import cctbx.maptbx.segment_and_split_map as ssm
  mmm = map_model_manager(log = null_out())
  mmm.generate_map(d_min = 3)
  mm = mmm.map_manager()
  params = ssm.master_phil.extract()
  params.crystal_info.resolution = 3.
  params.map_modification.soft_mask = False
  si = ssm.sharpening_info(n_real = mm.map_data().all())
  si.update_with_params(params = params, solvent_fraction = 0.5)
  si.crystal_symmetry = mm.crystal_symmetry()
  si.box_size = [20, 20, 20]
  si.box_center = (20., 20., 20.)
  si.box_in_auto_sharpen = True
  with phenix_not_importable():
    result = ssm.select_box_map_data(si = si, map_data = mm.map_data(),
      out = null_out())
    box_map, box_crystal_symmetry, box_info = result[1], result[4], result[5]
    assert box_info is not None, "no box"
    mask, fraction = ssm.get_iterated_solvent_fraction(map = box_map,
      crystal_symmetry = box_crystal_symmetry,
      fraction_of_max_mask_threshold = si.fraction_of_max_mask_threshold,
      mask_resolution = si.resolution,
      return_mask_and_solvent_fraction = True, out = null_out())
  assert box_map.origin() != (0, 0, 0), \
    "box origin %s: not a box away from the origin" % str(box_map.origin())
  expected = ssm.get_solvent_fraction_from_low_res_mask(
    crystal_symmetry = box_crystal_symmetry,
    map_data = box_map.shift_origin(),
    fraction_of_max_mask_threshold = si.fraction_of_max_mask_threshold,
    mask_resolution = si.resolution, out = null_out())
  assert box_info.solvent_fraction == expected, \
    "box solvent fraction %s, expected %s" % (box_info.solvent_fraction,
    expected)
  assert fraction == expected, \
    "solvent fraction %s, expected %s" % (fraction, expected)
  assert mask.origin() == box_map.origin() and \
    mask.all() == box_map.all(), "mask origin %s size %s, box %s %s" % (
    str(mask.origin()), str(mask.all()), str(box_map.origin()),
    str(box_map.all()))

def tst_run_without_phenix_soft_mask():
  """Without phenix no soft mask is obtained (it comes from
  iterated_solvent_fraction); segment_and_split_map with soft_mask = True
  and density_select = True (the defaults) says so in the log and goes on
  without masking the map."""
  from iotbx.map_model_manager import map_model_manager
  from cctbx.maptbx.segment_and_split_map import run
  map_file = PREFIX + "no_phenix_soft_mask.ccp4"
  out_dir = PREFIX + "no_phenix_soft_mask_out"
  shutil.rmtree(out_dir, ignore_errors = True)
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  mmm.map_manager().write_map(map_file)
  log = StringIO()
  with phenix_not_importable():
    result = run(["map_file = %s" % map_file,
      "resolution = 3", "solvent_content = 0.5", "auto_sharpen = False",
      "soft_mask = True", "output_directory = %s" % out_dir], out = log)
  ncs_group_obj, tracking_data = result[0], result[2]
  text = log.getvalue()
  assert "Unable to get mask...skipping" in text, \
    "no line on the missing mask in the log:\n" + text[-500:]
  assert "Solvent fraction from soft mask procedure" not in text, \
    "a soft-mask solvent fraction in the log:\n" + text[-500:]
  assert ncs_group_obj is not None and tracking_data is not None, \
    (ncs_group_obj, tracking_data)
  info_file = os.path.join(out_dir, "segment_and_split_map_info.pkl")
  assert os.path.isfile(info_file), "no %s" % info_file

def tst_save_box_map_ncs_au_boxed_map():
  """With save_box_map_ncs_au = True the map, the mask and the half maps
  of the unique part are kept in the info object, at their place in the
  map that was given. For a map that the run boxed (density_select, the
  default, or bounds) they are moved back by the shift of the box, also
  where the unique part does not start at the corner of the box (bounds,
  helical symmetry), for a cell that is not orthogonal, and for a map with
  another origin that the run boxes twice (helical symmetry, au box) or
  does not box. Without a soft
  mask a kept half map is the half map that was given, wherever the mask
  is 1."""
  import random
  import iotbx.mrcfile
  from cctbx import crystal, maptbx
  from cctbx.array_family import flex
  from cctbx.maptbx.segment_and_split_map import run
  args, out_dir, map_all = write_map_and_half_maps("save_box_map_ncs_au")
  readers = [iotbx.mrcfile.map_reader(file_name = arg.split(" = ")[1])
    for arg in args[:3]]
  half_maps_given = [reader.data.as_double() for reader in readers[1:]]
  # the same three maps in a cell with beta = 110 degrees
  oblique_args = []
  for arg, reader in zip(args[:3], readers):
    name, file_name = arg.split(" = ")
    file_name = file_name.replace(".ccp4", "_oblique.ccp4")
    symmetry = crystal.symmetry(
      reader.unit_cell().parameters()[:4] + (110., 90.), "P1")
    iotbx.mrcfile.write_ccp4_map(file_name = file_name,
      unit_cell = symmetry.unit_cell(),
      space_group = symmetry.space_group(),
      map_data = reader.data.as_double(), labels = flex.std_string([""]))
    oblique_args.append("%s = %s" % (name, file_name))
  lower_bounds = (2, 2, 2)
  no_soft_mask = args + ["soft_mask = False"]
  helical = ["select_au_box = False", "ncs_file = %s" % (
    write_helical_ncs_file("save_box_map_ncs_au"))]
  # the same maps at another origin: boxed twice with helical symmetry
  map_origin = (5, 7, 9)
  origin_args, origin_out_dir = write_map_and_half_maps(
    "save_box_map_ncs_au_origin", map_origin = map_origin,
    half_map_origin = map_origin)[:2]
  for run_args, n_half_maps, origin in (
      ([args[0]] + args[3:], 0, (0, 0, 0)), # no half maps, soft mask
      (no_soft_mask, 2, (0, 0, 0)),
      (no_soft_mask + helical, 2, (0, 0, 0)),
      (origin_args + ["soft_mask = False"] + helical, 2, map_origin),
      # boxed twice for an au box, which is built from random points
      # (write_output_maps = False: no one_au.pdb in the working directory)
      (origin_args + ["soft_mask = False", "select_au_box = True",
        "write_output_maps = False", helical[1]], 2, map_origin),
      # not boxed: the shift is the origin of the map
      (origin_args + ["soft_mask = False", "density_select = False"], 2,
        map_origin),
      ([arg for arg in no_soft_mask if not arg.startswith("solvent_content")]
        + ["solvent_content = 0.9", "lower_bounds = %d,%d,%d" % lower_bounds,
        "upper_bounds = 57,69,57"], 2, (0, 0, 0)),
      (oblique_args + no_soft_mask[3:], 2, (0, 0, 0))):
    random.seed(0)
    flex.set_random_seed(0)
    tracking_data = run(run_args + ["save_box_map_ncs_au = True"],
      out = StringIO())[2]
    shutil.rmtree(out_dir, ignore_errors = True)
    shutil.rmtree(origin_out_dir, ignore_errors = True)
    assert tracking_data.origin_shift != (0, 0, 0) # the map was moved
    box_map = tracking_data.box_map_ncs_au_map_data
    mask = tracking_data.box_mask_ncs_au_map_data
    half_maps = tracking_data.box_map_ncs_au_half_map_data_list
    assert len(half_maps) == n_half_maps, len(half_maps)
    for map_data in [mask] + half_maps:
      assert map_data.origin() == box_map.origin(), (
        map_data.origin(), box_map.origin())
      assert map_data.all() == box_map.all(), (map_data.all(), box_map.all())
    for i in range(3): # inside the map that was given
      assert origin[i] <= box_map.origin()[i] and \
        box_map.focus()[i] <= origin[i] + map_all[i], (
        box_map.origin(), box_map.focus(), origin, map_all)
    inside = (mask.as_1d() == 1)
    assert inside.count(True) > 0 and flex.min(mask.as_1d()) == 0 and \
      flex.max(mask.as_1d()) == 1 and flex.max(box_map.as_1d()) > 1
    if "lower_bounds = %d,%d,%d" % lower_bounds in run_args:
      # the unique part does not start at the corner of the box
      assert box_map.origin() != lower_bounds, box_map.origin()
    # the grid points of the kept maps, counted from the corner of the map
    first = tuple([a - b for a, b in zip(box_map.origin(), origin)])
    last = tuple([a - b - 1 for a, b in zip(box_map.focus(), origin)])
    for half_map, half_map_given in zip(half_maps, half_maps_given):
      expected = maptbx.copy(half_map_given, first, last)
      assert flex.max(flex.abs(half_map.as_1d().select(inside) -
        expected.as_1d().select(inside))) == 0, "half map at another place"

def tst_helical_z_range_from_pitch():
  """With restrict_z_turns_for_helical_symmetry the z range is that number
  of turns times the pitch of the helix (60 degrees and 3 A a step: 18 A),
  wherever the helix axis is in the coordinate frame, for a rise of 1.41 A,
  for steps of 1, 179.4 and 180 degrees (the file has 4 decimals) and for
  a helix without rotation (pitch from the smallest angle used, 0.1
  degrees). For an axis tilted by 5 degrees from z it is the part of that
  length along z. With min_rise above the rise of a step, or with a rise
  of less than min_rise_fraction of the translation of the step, the whole
  translation of the step is taken as the rise."""
  from cctbx.maptbx.segment_and_split_map import master_phil, \
    get_max_z_range_for_helical_symmetry
  shifts = ((-20., -20., -20.), (0., 0., 0.), (30., -45., 7.))
  # the axis at x, y = (0, 0), (20, 20), (50, -25), also (130, 130) for the
  # step of 1 degree and (200, 200) for 179.4 degrees; the tilted axis at
  # one place that is_helical_along_z accepts
  for turns, step_deg, rise, tilt_deg, pitch, tolerance, shift_list in (
      (1., 60., 3., 0., 18., 1.e-3, shifts),
      (2.5, 60., 3., 0., 18., 1.e-3, shifts),
      (1., 22.03, 1.41, 0., 1.41 * 360. / 22.03, 1.e-3, shifts),
      (1., 60., 3., 5., 18. * math.cos(math.radians(5.)), 1.e-3,
        ((15., -40., 30.),)),
      (1., 1., 4.75, 0., 1710., 0.02, shifts + ((110., 110., 0.),)),
      (1., 179.4, 2.4, 0., 2.4 * 360. / 179.4, 1.e-3,
        shifts + ((180., 180., 0.),)),
      (1., 180., 2.4, 0., 4.8, 1.e-3, shifts),
      (1., 0., 3., 0., 10800., 1.e-3, shifts)):
    for i, shift_cart in enumerate(shift_list):
      params = master_phil.extract()
      params.input_files.ncs_file = write_helical_ncs_file(
        "helical_z_range_%d" % i, shift_cart, step_deg = step_deg,
        rise = rise, tilt_deg = tilt_deg)
      params.map_modification.restrict_z_turns_for_helical_symmetry = turns
      max_z = get_max_z_range_for_helical_symmetry(params, out = StringIO())
      assert abs(max_z - turns * pitch) < tolerance * turns * pitch, (
        turns, step_deg, tilt_deg, shift_cart, max_z)
  # a rise of min_rise or less is taken as the rounding of operators
  # without a rise, and the whole translation of a step is used (axis at
  # (20, 20): 6 steps of sqrt(20**2 + 20**2 + 3**2) A)
  params = master_phil.extract()
  params.input_files.ncs_file = write_helical_ncs_file("helical_min_rise")
  params.map_modification.restrict_z_turns_for_helical_symmetry = 1.
  for min_rise, pitch in ((2.9, 18.), (3.1, 6. * math.sqrt(809.))):
    max_z = get_max_z_range_for_helical_symmetry(params,
      min_rise = min_rise, out = StringIO())
    assert abs(max_z - pitch) < 1.e-3 * pitch, (min_rise, max_z)
  # part of a ring (no rise) with its axis tilted by 5 degrees and far from
  # the origin: the 4 decimals of the file leave a rise of 0.106 A, which
  # is less than min_rise_fraction of the translation of a step (1066 A),
  # so the whole translation is used
  params.input_files.ncs_file = write_helical_ncs_file("helical_far_ring",
    (480., 1980., 80.), step_deg = 30., rise = 0., tilt_deg = 5.)
  whole = get_max_z_range_for_helical_symmetry(params, min_rise = 1.e6,
    out = StringIO())
  max_z = get_max_z_range_for_helical_symmetry(params, out = StringIO())
  assert whole > 12000 and abs(max_z - whole) < 1.e-6 * whole, (max_z, whole)
  max_z = get_max_z_range_for_helical_symmetry(params,
    min_rise_fraction = 0., out = StringIO())
  assert max_z < 2., max_z
  # an axis along x through (20, 20, 20), which is_helical_along_z accepts
  # (5 degrees and 3 A a step): no rise along z, so the range is 3600
  # times the whole translation of a step
  params.input_files.ncs_file = write_helical_ncs_file("helical_across",
    step_deg = 5., tilt_deg = 90.)
  whole = 3600. * math.sqrt(3.**2 +
    (2. * math.sqrt(800.) * math.sin(math.radians(2.5)))**2)
  max_z = get_max_z_range_for_helical_symmetry(params, out = StringIO())
  assert abs(max_z - whole) < 1.e-3 * whole, (max_z, whole)

def tst_helical_default_turns_cut_nothing():
  """With the default of restrict_z_turns_for_helical_symmetry nothing is
  cut along z: all planes of a map 2000 A long are kept for a helix with a
  pitch of 4.8 A (179.4 degrees and 2.4 A a step). With 2 turns asked for
  (9.6 A), 10 planes are kept on each side of the middle. Nothing is cut
  either for part of a ring (5 degrees a step, no rise, axis tilted by 0.01
  degrees), where the 4 decimals of the file leave a rise of less than
  0.001 A, for part of a ring of 2 degree steps with its axis tilted by 5
  degrees and near the origin, which only min_rise catches, or for
  operators about an axis along x, which is_helical_along_z accepts and
  which have no rise along z. The default has to be a number: with None
  the run would also skip the second boxing, which selects the operators
  that stay in the box."""
  from cctbx import crystal
  from scitbx.array_family import flex
  from libtbx import group_args
  from cctbx.maptbx.segment_and_split_map import master_phil, \
    get_max_z_range_for_helical_symmetry, get_bounds_for_helical_symmetry
  n_z = 2000 # planes 1 A apart
  box = group_args(
    map_data = flex.double(flex.grid(2, 2, n_z)),
    map_box = flex.double(flex.grid(2, 2, n_z)), # (not used for this)
    gridding_first = (0, 0, 0),
    gridding_last = (1, 1, n_z - 1))
  crystal_symmetry = crystal.symmetry((2., 2., n_z, 90., 90., 90.), "P1")
  helix = dict(step_deg = 179.4, rise = 2.4)
  ring = dict(shift_cart = (10., 10., 30.), step_deg = 5., rise = 0.,
    tilt_deg = 0.01)
  # (an arc with its axis near the origin, which only min_rise catches)
  near_ring = dict(shift_cart = (-26.227, -21.133, -0.975), step_deg = 2.,
    rise = 0., tilt_deg = 5.)
  across = dict(step_deg = 5., tilt_deg = 90.)
  for turns, z_range, operators in ((None, (0, n_z - 1), helix),
      (2., (989, 1009), helix), (None, (0, n_z - 1), ring),
      (None, (0, n_z - 1), near_ring), (None, (0, n_z - 1), across)):
    params = master_phil.extract()
    params.input_files.ncs_file = write_helical_ncs_file(
      "helical_default_turns", **operators)
    if turns is not None:
      params.map_modification.restrict_z_turns_for_helical_symmetry = turns
    params.map_modification.restrict_z_distance_for_helical_symmetry = \
      get_max_z_range_for_helical_symmetry(params, out = StringIO())
    lower_bounds, upper_bounds = get_bounds_for_helical_symmetry(
      params, box = box, crystal_symmetry = crystal_symmetry)
    assert (lower_bounds[2], upper_bounds[2]) == z_range, (
      turns, lower_bounds, upper_bounds)

def tst_origin_shift_of_map_boxed_twice():
  """The origin shift of a run is the shift from the map that was given to
  the boxed map. A run with symmetry boxes the map twice (around the
  density, then a range of z for helical symmetry, or an au box). For a
  map that does not start at (0, 0, 0), given with its symmetry, the shift
  includes the origin of that map, as it does for a map that is boxed
  once, and the run ends with the symmetry operators, in the frame of the
  boxed map, that it has for the same map at (0, 0, 0)."""
  import random
  import iotbx.mrcfile
  from cctbx.array_family import flex
  from cctbx.maptbx.segment_and_split_map import run
  from mmtbx.ncs.ncs import ncs
  map_origin = (-9, -7, -5)
  for boxing, select_au_box in (("once", None), ("twice_helical", False),
      ("twice_au_box", True)):
    shifts, operators = [], []
    for origin in ((0, 0, 0), map_origin):
      tag = "origin_shift_%s_%d" % (boxing, origin[0])
      args, out_dir, map_all = write_map_and_half_maps(tag,
        map_origin = origin, half_map_origin = origin)
      origin_cart = iotbx.mrcfile.map_reader(
        file_name = args[0].split(" = ")[1]).unit_cell().orthogonalize(
        tuple([float(o) / n for o, n in zip(origin, map_all)]))
      run_args = [args[0]] + args[3:] + ["soft_mask = False"]
      if select_au_box is not None: # the symmetry is moved with the map
        # (write_output_maps = False: no one_au.pdb in the working directory)
        run_args += ["select_au_box = %s" % select_au_box,
          "write_output_maps = False",
          "ncs_file = %s" % write_helical_ncs_file(tag, origin_cart)]
      random.seed(0) # an au box is built from random points
      flex.set_random_seed(0)
      tracking_data = run(run_args, out = StringIO())[2]
      shifts.append(tracking_data.origin_shift)
      if select_au_box is not None: # the operators for the boxed map
        ncs_object = ncs()
        ncs_object.read_ncs(tracking_data.shifted_ncs_info.file_name,
          log = StringIO(), quiet = True)
        operators.append(sorted([tuple(r) + tuple(t) for r, t in zip(
          ncs_object.ncs_groups()[0].rota_matrices_inv(),
          ncs_object.ncs_groups()[0].translations_orth_inv())]))
      shutil.rmtree(out_dir, ignore_errors = True)
    for i in range(3):
      assert abs(shifts[1][i] - (shifts[0][i] - origin_cart[i])) < 1.e-3, (
        boxing, shifts, origin_cart)
    if operators:
      assert len(operators[0]) == len(operators[1]) > 1, (boxing, operators)
      if boxing == "twice_helical": # only the operators that stay in the
        # box (all 17 if it is not boxed again)
        assert len(operators[0]) == 2, (boxing, operators)
      for rt_0, rt_1 in zip(operators[0], operators[1]):
        assert max([abs(a - b) for a, b in zip(rt_0, rt_1)]) < 1.e-3, (
          boxing, rt_0, rt_1)

HALF_MAP_SCALES = (2., 4.) # exact in the single precision of map files

def write_map_and_half_maps(tag, map_origin = None, half_map_origin = None):
  """Write a generated map and two half maps that are HALF_MAP_SCALES times
  that map, with the origins given. Return the arguments for
  segment_and_split_map without sharpening, the output directory and the
  grid of the map."""
  from iotbx.map_model_manager import map_model_manager
  map_file = PREFIX + tag + ".ccp4"
  half_map_files = [PREFIX + tag + "_%d.ccp4" % i for i in (1, 2)]
  out_dir = PREFIX + tag + "_out"
  shutil.rmtree(out_dir, ignore_errors = True)
  for file_names, origin in (([map_file], map_origin),
      (half_map_files, half_map_origin)):
    mmm = map_model_manager()
    mmm.generate_map(d_min = 3, box_cushion = 15,
      origin_shift_grid_units = origin)
    mm = mmm.map_manager()
    for file_name, scale in zip(file_names, HALF_MAP_SCALES):
      if file_name == map_file:
        scale = 1.
      mm.customized_copy(map_data = scale * mm.map_data()).write_map(
        file_name)
  args = ["map_file = %s" % map_file,
    "half_map_file = %s" % half_map_files[0],
    "half_map_file = %s" % half_map_files[1], "resolution = 3",
    "solvent_content = 0.5", "auto_sharpen = False",
    "output_directory = %s" % out_dir]
  return args, out_dir, mm.map_data().all()

def write_helical_ncs_file(tag, shift_cart = (0., 0., 0.), step_deg = 60.,
    rise = 3., tilt_deg = 0.):
  """Write a file with helical symmetry along z (7 operators, step_deg
  degrees and rise A apart), its axis moved by shift_cart and tilted from
  z by tilt_deg degrees, and return its name."""
  from scitbx import matrix
  from mmtbx.ncs.ncs import ncs
  file_name = PREFIX + tag + ".ncs_spec"
  center = matrix.col((20., 20., 20.)) + matrix.col(shift_cart)
  c, s = math.cos(math.radians(tilt_deg)), math.sin(math.radians(tilt_deg))
  tilt = matrix.sqr((c, 0, s, 0, 1, 0, -s, 0, c))
  axis = tilt * matrix.col((0., 0., 1.))
  rotations, translations = [], []
  for i in range(-3, 4):
    c = math.cos(math.radians(i * step_deg))
    s = math.sin(math.radians(i * step_deg))
    rotation = tilt * matrix.sqr((c, -s, 0, s, c, 0, 0, 0, 1)) * tilt.inverse()
    rotations.append(rotation)
    translations.append(center - rotation * center + rise * i * axis)
  ncs_object = ncs()
  ncs_object.import_ncs_group(ncs_rota_matr = rotations,
    trans_orth = translations, chain_residue_id = [[None] * 7, [None] * 7])
  assert ncs_object.is_helical_along_z()
  ncs_object.format_all_for_group_specification(file_name = file_name)
  return file_name

def boxed_map_and_half_maps(out_dir):
  """The boxed map and the two cut-out half maps that a run wrote, which
  have the same cell."""
  import iotbx.mrcfile
  readers = [iotbx.mrcfile.map_reader(file_name = os.path.join(out_dir,
    file_name)) for file_name in ("density_select.ccp4",
    "cutout_half_map_1.ccp4", "cutout_half_map_2.ccp4")]
  cells = [reader.unit_cell().parameters() for reader in readers]
  assert cells[0] == cells[1] == cells[2], cells
  return [reader.data.as_double() for reader in readers]

def assert_half_maps_are_scaled_boxed_map(out_dir):
  from cctbx.array_family import flex
  boxed, half_map_1, half_map_2 = boxed_map_and_half_maps(out_dir)
  for half_map, scale in zip((half_map_1, half_map_2), HALF_MAP_SCALES):
    assert half_map.all() == boxed.all(), (half_map.all(), boxed.all())
    difference = flex.max(flex.abs(
      half_map.as_1d() - scale * boxed.as_1d()))
    assert difference == 0, \
      "a half map differs from %s times the boxed map by %s" % (
      scale, difference)
  return boxed

def tst_half_maps_boxed_like_map():
  """segment_and_split_map cuts its half maps out with the box of the map
  and in the same way. Half maps that are 2 and 4 times the map give
  cut-out half maps that are 2 and 4 times the boxed map: for the box that
  density_select finds, for bounds that reach outside the map, where a
  map boxed without wrapping is zero, and for a map that is boxed a second
  time (helical symmetry with a restricted range of z). With sharpening
  (the default) the
  half maps get the grid of the boxed map. With write_files = False no
  file is written. Without a soft mask, get_params returns the half maps
  that were written."""
  from cctbx.array_family import flex
  from cctbx.maptbx.segment_and_split_map import run, get_params
  args, out_dir, map_all = write_map_and_half_maps("half_maps_box")
  lower_bounds, upper_bounds = (-5, -5, -5), (20, 25, 20)
  bounds_all = tuple([1 + u - l for l, u in zip(lower_bounds, upper_bounds)])
  for bounds_args in ([], ["lower_bounds = %d,%d,%d" % lower_bounds,
      "upper_bounds = %d,%d,%d" % upper_bounds],
      ["ncs_file = %s" % write_helical_ncs_file("half_maps_box"),
      "select_au_box = False",
      "restrict_z_distance_for_helical_symmetry = 4"]):
    shutil.rmtree(out_dir, ignore_errors = True)
    log = StringIO()
    run(args + bounds_args, out = log)
    assert "NOTE: half map" not in log.getvalue(), log.getvalue()[-500:]
    boxed = assert_half_maps_are_scaled_boxed_map(out_dir)
    if bounds_args and bounds_args[0].startswith("lower_bounds"):
      assert boxed.all() == bounds_all, (boxed.all(), bounds_all)
      assert boxed.as_1d().count(0.) > 0, "no point of the box outside the map"
    elif bounds_args: # the density_select box, boxed again along z
      assert boxed.all()[:2] == density_select_all[:2] and \
        boxed.all()[2] < density_select_all[2], (
        boxed.all(), density_select_all)
    else: # a box smaller than the map
      density_select_all = boxed.all()
      assert boxed.size() < map_all[0] * map_all[1] * map_all[2], (
        boxed.all(), map_all)
  # without a soft mask the run goes on with the half maps written
  shutil.rmtree(out_dir, ignore_errors = True)
  returned = get_params(args + ["soft_mask = False"], out = StringIO())[2]
  written = boxed_map_and_half_maps(out_dir)[1:]
  assert len(returned) == len(written), len(returned)
  for half_map, written_half_map in zip(returned, written):
    assert half_map.all() == written_half_map.all(), half_map.all()
    assert flex.max(flex.abs(
      half_map.as_1d() - written_half_map.as_1d())) == 0
  shutil.rmtree(out_dir, ignore_errors = True)
  run([arg for arg in args if arg != "auto_sharpen = False"] + [
    "residual_target = kurtosis", "sharpening_target = kurtosis"],
    out = StringIO()) # the defaults need phenix (adjusted_sa with a box)
  boxed, half_map_1, half_map_2 = boxed_map_and_half_maps(out_dir)
  assert half_map_1.all() == half_map_2.all() == boxed.all(), (
    half_map_1.all(), half_map_2.all(), boxed.all())
  shutil.rmtree(out_dir, ignore_errors = True)
  result = run(args + ["write_files = False"], out = StringIO())
  assert result[0] is not None and result[2] is not None, result
  assert not os.path.exists(out_dir), "files written: %s" % out_dir

def tst_half_maps_other_origin_or_grid():
  """Where segment_and_split_map boxes its half maps: a map and half maps
  with the same origin, not (0, 0, 0), are cut alike and the log has no
  NOTE. Half maps with another origin than the map are cut out counting
  from their own first grid point, with a NOTE in the log. A half map with
  another number of grid points than the map is a Sorry."""
  from libtbx.utils import Sorry
  from iotbx.map_model_manager import map_model_manager
  from cctbx.maptbx.segment_and_split_map import run
  origin = (5, 7, 9)
  args, out_dir, map_all = write_map_and_half_maps("half_maps_origin",
    map_origin = origin, half_map_origin = origin)
  log = StringIO()
  run(args, out = log)
  assert "NOTE: half map" not in log.getvalue(), log.getvalue()[-500:]
  assert_half_maps_are_scaled_boxed_map(out_dir)
  args, out_dir, map_all = write_map_and_half_maps("half_maps_origins",
    map_origin = origin)
  log = StringIO()
  run(args, out = log)
  for i in (1, 2):
    assert "NOTE: half map %d has origin (0, 0, 0) and the map %s" % (
      i, str(origin)) in log.getvalue(), log.getvalue()[-500:]
  assert_half_maps_are_scaled_boxed_map(out_dir)
  other_grid_file = PREFIX + "half_maps_other_grid.ccp4"
  other = map_model_manager()
  other.generate_map(d_min = 3, box_cushion = 10)
  assert other.map_manager().map_data().all() != map_all
  other.map_manager().write_map(other_grid_file)
  try:
    run(args[:2] + ["half_map_file = %s" % other_grid_file] + args[3:],
      out = StringIO())
  except Sorry as e:
    assert "Half map 2 has" in str(e) and "grid points" in str(e), str(e)
  else:
    raise AssertionError("no Sorry for a half map with another grid size")
  # without boxing, the run with that half map finishes as before
  run(args[:2] + ["half_map_file = %s" % other_grid_file] + args[3:] + [
    "density_select = False", "shift_only = True"], out = StringIO())

def tst_half_maps_in_memory_wrapping_no_maps():
  """Where segment_and_split_map boxes its half maps: a half map given in
  memory keeps its origin. The map given as a half map too gets no NOTE
  (map_box moves the origin of the map, as in a run without half maps).
  With wrapping, a box that reaches outside the map is cut from half maps
  as from the map.
  With write_output_maps = False no cut-out half map is written."""
  import iotbx.mrcfile
  from cctbx.maptbx.segment_and_split_map import run
  origin = (5, 7, 9)
  args, out_dir, map_all = write_map_and_half_maps("half_maps_memory",
    map_origin = origin, half_map_origin = origin)
  map_reader, half_map_reader = [iotbx.mrcfile.map_reader(
    file_name = arg.split(" = ")[1]) for arg in args[:2]]
  map_data = map_reader.data.as_double()
  half_map_data = half_map_reader.data.as_double()
  assert map_data.origin() == half_map_data.origin() == origin
  log = StringIO()
  run(args[3:], map_data = map_data,
    half_map_data_list = [map_data, half_map_data],
    crystal_symmetry = map_reader.crystal_symmetry(), write_files = False,
    out = log)
  assert "NOTE: half map" not in log.getvalue(), log.getvalue()[-500:]
  assert half_map_data.origin() == origin, half_map_data.origin()
  args, out_dir, map_all = write_map_and_half_maps("half_maps_wrap")
  run(args + ["lower_bounds = -5,-5,-5", "upper_bounds = 20,25,20",
    "use_sg_symmetry = True"], out = StringIO())
  boxed = assert_half_maps_are_scaled_boxed_map(out_dir)
  assert boxed.as_1d().count(0.) == 0, "box not wrapped"
  shutil.rmtree(out_dir, ignore_errors = True)
  run(args + ["write_output_maps = False"], out = StringIO())
  assert not os.path.isfile(os.path.join(out_dir, "cutout_half_map_1.ccp4"))

def tst_half_maps_other_grid_messages():
  """Half maps that cannot be used with the map stop a run with a message
  that says why. Before, the run stopped with a bare assertion or a scitbx
  or Boost error: half maps with another cell, when they are read for
  sharpening; half maps with another number of grid points or another
  origin, when the mask of the map is applied to them
  (in sharpening, and in a run that does not box, with a soft mask and
  without). The same for the external map of auto_sharpen with another
  cell. A run that does not use the half maps (no soft mask and
  box_ncs_au = False) finishes, as before."""
  from libtbx.utils import Sorry
  from cctbx.array_family import flex
  from iotbx.map_model_manager import map_model_manager
  import cctbx.maptbx.segment_and_split_map as ssm
  args, out_dir, map_all = write_map_and_half_maps("half_maps_grid_message")
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3, box_cushion = 12) # the map has 15
  other_mm = mmm.map_manager()
  for arg in args[1:3]:
    other_mm.write_map(arg.split(" = ")[1])
  assert other_mm.map_data().all() != map_all
  import iotbx.mrcfile
  map_reader = iotbx.mrcfile.map_reader(file_name = args[0].split(" = ")[1])
  map_cell = str(map_reader.unit_cell())
  sharpen = [arg for arg in args if arg != "auto_sharpen = False"] + [
    "residual_target = kurtosis", "sharpening_target = kurtosis"]
  other_cell = "does not have the cell and space group of the map"
  other_grid = "the mask of the map cannot be applied to it"
  def sorry_of(run_it):
    try:
      run_it()
    except Sorry as e:
      return str(e)
    finally:
      shutil.rmtree(out_dir, ignore_errors = True)
    raise AssertionError("no Sorry for half maps that cannot be used")
  for run_args, expected in ((sharpen, other_cell),
      (args + ["density_select = False"], other_grid),
      (args + ["density_select = False", "box_ncs_au = False"], other_grid),
      (args + ["density_select = False", "soft_mask = False"], other_grid)):
    message = sorry_of(lambda: ssm.run(run_args, out = StringIO()))
    assert expected in message, message
    if expected == other_cell: # the file, its cell, then that of the map
      half_map_file = args[1].split(" = ")[1]
      assert "The map in %s, as it was read," % (
        half_map_file) in message, message
      assert message.index(str(other_mm.unit_cell())) < message.index(
        "the map: %s" % map_cell), message
  assert "Half map 1 has %s grid points and the map %s grid points:" % (
    str(other_mm.map_data().all()), str(map_all)) in message, message
  # the mask is not applied to the half maps: the run finishes
  ssm.run(args + ["density_select = False", "soft_mask = False",
    "box_ncs_au = False"], out = StringIO())
  shutil.rmtree(out_dir, ignore_errors = True)
  # half maps given in memory, like the map but for their origin
  half_map_data = map_reader.data.as_double()
  half_map_data.reshape(flex.grid((5, 7, 9),
    tuple([o + n for o, n in zip((5, 7, 9), map_all)])))
  message = sorry_of(lambda: ssm.run(args[3:] + ["density_select = False"],
    map_data = map_reader.data.as_double(),
    half_map_data_list = [half_map_data, half_map_data.deep_copy()],
    crystal_symmetry = map_reader.crystal_symmetry(), write_files = False,
    out = StringIO()))
  assert other_grid in message and ("Half map 1 has %s grid points "
    "starting at (5, 7, 9) and the map %s grid points starting at "
    "(0, 0, 0):" % (str(map_all), str(map_all))) in message, message
  from cctbx.maptbx.auto_sharpen import run as auto_sharpen
  message = sorry_of(lambda: auto_sharpen([args[0], "resolution = 3",
    "external_map_file = %s" % args[1].split(" = ")[1],
    "auto_sharpen_methods = external_map_sharpening"], out = StringIO()))
  assert other_cell in message, message
  # in sharpening the mask comes from phenix: one of ones stands in for it
  map_data = flex.double(flex.grid(map_all), 1.)
  get_mask_around_molecule = ssm.get_mask_around_molecule
  ssm.get_mask_around_molecule = lambda **kw: (map_data.deep_copy(), 0.5)
  try:
    message = sorry_of(lambda: ssm.get_and_apply_soft_mask_to_maps(
      resolution = 3, map_data = map_data,
      half_map_data_list = [other_mm.map_data()],
      crystal_symmetry = other_mm.crystal_symmetry(), out = StringIO()))
  finally:
    ssm.get_mask_around_molecule = get_mask_around_molecule
  assert "Half map 1 has" in message and other_grid in message, message

TESTS = [tst_unrecognised_arguments, tst_local_sharpening_output_dir,
  tst_sharpen_only, tst_sharpened_map_cell_and_grid,
  tst_au_box_bounds_on_original_map, tst_kurtosis_score, tst_site_mask_empty,
  tst_magnification_map, tst_helical_z_restriction,
  tst_optimizer_returns_its_best_map, tst_resolution_dependent_target_model,
  tst_nearest_lattice_points, tst_refine_sharpening_removed_arguments,
  tst_refine_sharpening_runs, tst_record_b_iso,
  tst_fraction_complete_removed,
  tst_helical_z_range_from_pitch, tst_helical_default_turns_cut_nothing,
  tst_origin_shift_of_map_boxed_twice, tst_save_box_map_ncs_au_boxed_map,
  tst_box_solvent_fraction_without_phenix,
  tst_run_without_phenix_soft_mask, tst_half_maps_boxed_like_map,
  tst_half_maps_other_origin_or_grid,
  tst_half_maps_in_memory_wrapping_no_maps,
  tst_half_maps_other_grid_messages]

def run(args):
  names = [t.__name__ for t in TESTS]
  for arg in args:
    assert arg in names, "Unknown test %s (tests: %s)" % (arg, " ".join(names))
  for t in TESTS:
    if args and t.__name__ not in args:
      continue
    t()
    print("%s OK" % t.__name__)

if (__name__ == "__main__"):
  run(sys.argv[1:])
  print("OK")
