import os
from cctbx import crystal
from cctbx.array_family import flex
from iotbx import mtz
from iotbx.map_manager import map_manager
from iotbx.mrcfile import map_reader
from libtbx.utils import null_out, Sorry
from mmtbx.command_line import map_box

pdb_str = """\
CRYST1   30.000   36.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  CA  ALA A   1       8.000  10.000  10.000  1.00 10.00           C
ATOM      2  CA  ALA A   2      14.000  10.000  16.000  1.00 10.00           C
END
"""

def run_map_box(prefix, extra_args, write_mask_file=True):
  map_box.run(args=["tst_mbmf.ccp4", "tst_mbmf.pdb", "mask_atoms=True",
    "mask_atoms_atom_radius=2.5", "write_mask_file=%s" % write_mask_file,
    "output_format=ccp4", "wrapping=False",
    "output_file_name_prefix=%s" % prefix] + extra_args, log=null_out())
  if write_mask_file:
    return map_reader(file_name=prefix+".ccp4"), map_reader(
      file_name=prefix+"_mask.ccp4")

def check(label, density, mask):
  for name in ("origin", "unit_cell_grid", "external_origin"):
    d, m = getattr(density, name), getattr(mask, name)
    assert tuple(d) == tuple(m), "%s: map %s %s but mask %s" % (
      label, name, d, m)
  d, m = density.unit_cell_parameters, mask.unit_cell_parameters
  assert flex.double(d).all_approx_equal(flex.double(m)), \
    "%s: map unit cell %s but mask %s" % (label, d, m)
  d, m = density.data.all(), mask.data.all()
  assert d == m, "%s: map grid %s but mask %s" % (label, d, m)
  sel_d = (density.data.as_1d() > 0.5)
  sel_m = (mask.data.as_1d() > 0.5)
  n_d, n_m = sel_d.count(True), sel_m.count(True)
  n_both = (sel_d & sel_m).count(True)
  assert n_d > 0 and n_d == n_m == n_both, \
    "%s: %d map voxels, %d mask voxels, %d in both" % (
      label, n_d, n_m, n_both)
  return n_d

def exercise_mask_file():
  """The mask file written with write_mask_file overlays the written map."""
  cs = crystal.symmetry(unit_cell=(30, 36, 40, 90, 90, 90),
    space_group_symbol="P 1")
  map_manager(map_data=flex.double(flex.grid(30, 36, 40), 1.0),
    unit_cell_grid=(30, 36, 40), unit_cell_crystal_symmetry=cs,
    wrapping=False).write_map("tst_mbmf.ccp4")
  with open("tst_mbmf.pdb", "w") as f:
    f.write(pdb_str)
  for label, extra in [
      ("default", []),  # control: also right on master
      ("invert_hand", ["invert_hand=True"]),
      ("new origin and grid", ["keep_origin=False",
        "keep_input_unit_cell_and_grid=False"]),
      ("external origin", ["output_external_origin=10,11,12"])]:
    prefix = "tst_mbmf_%s" % label.replace(" ", "_")
    density, mask = run_map_box(prefix, extra)
    n = check(label, density, mask)
    print("%s: map and mask agree, %d voxels" % (label, n))
    # the same options without a mask file
    run_map_box(prefix + "_no_mask", extra, write_mask_file=False)

def exercise_mtz_with_output_origin():
  """MTZ is written only with keep_map_size=True, or for output origin
  (0, 0, 0) and no non-zero output_external_origin."""
  cs = crystal.symmetry(unit_cell=(30, 36, 40, 90, 90, 90),
    space_group_symbol="P 1")
  data = flex.double([i % 7 for i in range(30 * 36 * 40)])
  data.reshape(flex.grid(30, 36, 40))
  map_manager(map_data=data, unit_cell_grid=(30, 36, 40),
    unit_cell_crystal_symmetry=cs, wrapping=False).write_map("tst_mbmf_v.ccp4")
  coeffs = {}
  box = ["lower_bounds=5,6,7", "upper_bounds=15,16,17"]
  for label, extra, mtz_expected in [
      ("keep_origin=False", box + ["keep_origin=False"], True),
      ("output_origin_grid_units=0,0,0",
        box + ["output_origin_grid_units=0,0,0"], True),
      ("output_origin_grid_units=3,4,5",
        box + ["output_origin_grid_units=3,4,5"], False),
      ("keep_origin=False with 3,4,5",
        box + ["keep_origin=False", "output_origin_grid_units=3,4,5"], False),
      ("output origin 0,0,0 with output_external_origin",
        box + ["output_origin_grid_units=0,0,0",
          "output_external_origin=10,11,12"], False),
      ("keep_origin=True", box, False),
      ("keep_map_size=True", ["keep_map_size=True"], True)]:
    prefix = "tst_mbmf_mtz_" + "".join(c for c in label if c.isalnum())
    if os.path.isfile(prefix + ".mtz"):  # from an earlier run
      os.remove(prefix + ".mtz")
    map_box.run(args=["tst_mbmf_v.ccp4", "output_format=mtz",
      "output_file_name_prefix=%s" % prefix] + extra, log=null_out())
    if not mtz_expected:
      assert not os.path.isfile(prefix + ".mtz"), "%s: MTZ written" % label
    else:
      assert os.path.isfile(prefix + ".mtz"), "%s: no MTZ file" % label
      coeffs[label] = mtz.object(prefix + ".mtz").as_miller_arrays()[0].data()
  a = coeffs["keep_origin=False"]
  b = coeffs["output_origin_grid_units=0,0,0"]
  assert a.size() > 0 and b.all_eq(a), \
    "output origin 0,0,0 MTZ differs from keep_origin=False MTZ"

def exercise_map_scale_factor():
  """map_scale_factor=0 stops with Sorry; other factors scale the map."""
  cs = crystal.symmetry(unit_cell=(30, 36, 40, 90, 90, 90),
    space_group_symbol="P 1")
  map_manager(map_data=flex.double(flex.grid(30, 36, 40), 1.0),
    unit_cell_grid=(30, 36, 40), unit_cell_crystal_symmetry=cs,
    wrapping=False).write_map("tst_mbmf_s.ccp4")
  for factor in (0, 2):  # 2 is a control: also right on master
    prefix = "tst_mbmf_scale_%s" % factor
    args = ["tst_mbmf_s.ccp4", "keep_map_size=True", "output_format=ccp4",
      "map_scale_factor=%s" % factor, "output_file_name_prefix=%s" % prefix]
    if factor == 0:
      try:
        map_box.run(args=args, log=null_out())
      except Sorry as e:
        assert "map_scale_factor=0" in str(e), str(e)
      else:
        raise AssertionError("map_scale_factor=0: no Sorry")
    else:
      map_box.run(args=args, log=null_out())
      data = map_reader(file_name=prefix + ".ccp4").data.as_1d()
      assert data.all_eq(factor), "map_scale_factor=%s: %s to %s" % (
        factor, flex.min(data), flex.max(data))

if __name__ == "__main__":
  exercise_mask_file()
  exercise_mtz_with_output_origin()
  exercise_map_scale_factor()
  print("OK")
