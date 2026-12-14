import os
import iotbx.pdb
import iotbx.mrcfile
import iotbx.xplor.map
import mmtbx.maps.superpose
from cctbx.array_family import flex
from scitbx import matrix
from libtbx.math_utils import ifloor
from libtbx.utils import null_out
from libtbx.test_utils import approx_equal

pdb_str = """\
CRYST1   24.000   26.000   28.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1       8.512  10.201  11.874  1.00 10.00           N
ATOM      2  CA  ALA A   1       9.633  11.012  12.341  1.00 10.00           C
ATOM      3  C   ALA A   1      10.927  10.223  12.297  1.00 10.00           C
ATOM      4  O   ALA A   1      10.943   9.020  12.553  1.00 10.00           O
ATOM      5  CB  ALA A   1       9.369  11.522  13.749  1.00 10.00           C
ATOM      6  N   SER A   2      12.021  10.914  11.972  1.00 10.00           N
ATOM      7  CA  SER A   2      13.328  10.278  11.889  1.00 10.00           C
ATOM      8  C   SER A   2      13.804   9.812  13.256  1.00 10.00           C
ATOM      9  O   SER A   2      13.478  10.421  14.275  1.00 10.00           O
ATOM     10  CB  SER A   2      14.351  11.239  11.283  1.00 10.00           C
ATOM     11  OG  SER A   2      14.011  11.566   9.947  1.00 10.00           O
ATOM     12  N   LEU A   3      14.583   8.731  13.270  1.00 10.00           N
ATOM     13  CA  LEU A   3      15.110   8.180  14.513  1.00 10.00           C
ATOM     14  C   LEU A   3      16.243   9.043  15.050  1.00 10.00           C
ATOM     15  O   LEU A   3      16.972   9.664  14.277  1.00 10.00           O
ATOM     16  CB  LEU A   3      15.604   6.748  14.297  1.00 10.00           C
END
"""

def _value(data, n_real, unit_cell, site_cart):
  # trilinear interpolation in a map box that has its origin in the header
  frac = unit_cell.fractionalize(site_cart)
  g = [f*n for f,n in zip(frac, n_real)]
  g0 = [ifloor(x) for x in g]
  w = [x-x0 for x,x0 in zip(g,g0)]
  result = 0
  for di in (0,1):
    for dj in (0,1):
      for dk in (0,1):
        weight = (w[0] if di else 1-w[0]) * (w[1] if dj else 1-w[1]) * \
                 (w[2] if dk else 1-w[2])
        result += weight * data[(g0[0]+di, g0[1]+dj, g0[2]+dk)]
  return result

def _read(file_name, format):
  if format == "ccp4":
    m = iotbx.mrcfile.map_reader(file_name=file_name)
    return m.data, m.unit_cell_grid, m.unit_cell()
  m = iotbx.xplor.map.reader(file_name=file_name)
  return m.data, m.gridding.n, m.unit_cell

def exercise_frame(translation, format, rotate=True):
  """
  The written map has to carry the density of the input map at the superposed
  coordinates, wherever these sit (also at negative coordinates).
  """
  pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
  xrs = pdb_inp.xray_structure_simple()
  fft_map = xrs.structure_factors(d_min=2.0).f_calc().fft_map(
    resolution_factor=0.25)
  fft_map.apply_sigma_scaling()
  map_data = fft_map.real_map_unpadded()
  # points on atoms and off atoms, to cover high and low density
  points = xrs.sites_cart().deep_copy()
  points.extend(xrs.sites_cart() + (1.5, 0.0, 0.0))
  points.extend(xrs.sites_cart() + (0.0, 2.5, -2.5))
  expected = flex.double([
    map_data.eight_point_interpolation(xrs.unit_cell().fractionalize(p))
    for p in points])
  # x_superposed = r * x_original + t; a rotation that mixes all three axes
  if rotate:
    r = matrix.col((1,2,3)).axis_and_angle_as_r3_rotation_matrix(
      angle=65, deg=True)
  else:
    r = matrix.identity(3)
  t = matrix.col(translation)
  hierarchy = pdb_inp.construct_hierarchy()
  sites_new = r.elems * hierarchy.atoms().extract_xyz() + t.elems
  hierarchy.atoms().set_xyz(sites_new)
  file_name = "tst_maps_superpose_%s.%s" % (
    "_".join(["%d" % x for x in translation]), format)
  xrs_out, map_out = mmtbx.maps.superpose.transform_map_by_lsq_fit(
    fft_map=fft_map,
    unit_cell=xrs.unit_cell(),
    lsq_fit_obj=matrix.rt((r, t)).inverse(),
    pdb_hierarchy=hierarchy,
    d_min=2.0,
    buffer=5.0,
    file_name=file_name,
    log=null_out(),
    format=format)
  # the model is left where it was
  assert approx_equal(hierarchy.atoms().extract_xyz(), sites_new)
  data, n_real, unit_cell = _read(file_name, format)
  points_new = r.elems * points + t.elems
  found = flex.double([_value(data, n_real, unit_cell, p) for p in points_new])
  cc = flex.linear_correlation(expected, found).coefficient()
  assert cc > 0.98, (translation, format, cc)
  # atoms sit in density
  n_atoms = xrs.scatterers().size()
  assert flex.min(found[:n_atoms]) > 1.5, (
    translation, format, flex.min(found[:n_atoms]))
  # the box covers the model plus the buffer and little more
  box_min = unit_cell.orthogonalize(
    [float(o)/n for o,n in zip(data.origin(), n_real)])
  box_max = unit_cell.orthogonalize(
    [float(l)/n for l,n in zip(data.last(False), n_real)])
  for i in range(3):
    assert sites_new.min()[i]-7 < box_min[i] <= sites_new.min()[i]-5+1.e-3
    assert sites_new.max()[i]+5-1.e-3 <= box_max[i] < sites_new.max()[i]+7
  # grid points of the box (every fourth plane and the last one, so all faces)
  # have the density of the input map at that position (the function
  # interpolates tricubically)
  rt_inv = matrix.rt((r, t)).inverse()
  first = data.origin()
  last = data.last(False)
  indices = []
  for i in range(3):
    indices.append(sorted(set(
      list(range(first[i], last[i]+1, 4)) + [last[i]])))
  max_diff = 0
  for i in indices[0]:
    for j in indices[1]:
      for k in indices[2]:
        site = unit_cell.orthogonalize(
          (float(i)/n_real[0], float(j)/n_real[1], float(k)/n_real[2]))
        site_orig = rt_inv.r * matrix.col(site) + rt_inv.t
        value = map_data.tricubic_interpolation(
          xrs.unit_cell().fractionalize(site_orig.elems))
        max_diff = max(max_diff, abs(value - data[(i,j,k)]))
  # the xplor header has the cell with six digits only, which moves grid
  # points far from the origin by up to 2.e-4 A
  tolerance = 1.e-3
  if format == "xplor":
    tolerance = 5.e-3
  assert max_diff < tolerance, (translation, format, max_diff)
  # returned model and map: the model at its input coordinates, the map
  # periodic with grid point (0,0,0) at the origin of these coordinates
  assert approx_equal(xrs_out.sites_cart(), sites_new)
  assert map_out.origin() == (0,0,0)
  assert map_out.all() == tuple(n_real)
  returned = flex.double([
    map_out.eight_point_interpolation(xrs_out.unit_cell().fractionalize(p))
    for p in points_new])
  cc = flex.linear_correlation(expected, returned).coefficient()
  assert cc > 0.98, (translation, format, cc)
  assert flex.min(returned[:n_atoms]) > 1.5, (
    translation, format, flex.min(returned[:n_atoms]))
  os.remove(file_name)

def exercise_mask():
  """
  With mask_map_grid=True the map is the same near the model and zero far
  from it.
  """
  pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
  xrs = pdb_inp.xray_structure_simple()
  fft_map = xrs.structure_factors(d_min=2.0).f_calc().fft_map(
    resolution_factor=0.25)
  fft_map.apply_sigma_scaling()
  t = matrix.col((-20, 3, -40))
  hierarchy = pdb_inp.construct_hierarchy()
  hierarchy.atoms().set_xyz(hierarchy.atoms().extract_xyz() + t.elems)
  maps = []
  for mask_map_grid in [False, True]:
    xrs_out, map_out = mmtbx.maps.superpose.transform_map_by_lsq_fit(
      fft_map=fft_map,
      unit_cell=xrs.unit_cell(),
      lsq_fit_obj=matrix.rt((matrix.identity(3), t)).inverse(),
      pdb_hierarchy=hierarchy,
      d_min=2.0,
      buffer=5.0,
      log=null_out(),
      mask_map_grid=mask_map_grid)
    maps.append(map_out)
  plain, masked = [m.as_1d() for m in maps]
  kept = masked != 0
  assert 0.2 < kept.count(True) / kept.size() < 0.95, kept.count(True)
  assert approx_equal(masked.select(kept), plain.select(kept))
  for site_frac in xrs_out.sites_frac():
    assert approx_equal(
      maps[1].eight_point_interpolation(site_frac),
      maps[0].eight_point_interpolation(site_frac))

def exercise():
  for translation in [
      (30, 30, 30),       # all coordinates positive
      (-8, -16, -11),     # the model straddles zero on all three axes
      (-60, -70, -80),    # all negative, beyond the buffer
      (-11, 300, -12)]:   # far from the origin on one axis
    for format in ["ccp4", "xplor"]:
      exercise_frame(translation=translation, format=format)
  # The model minus the buffer starts at zero, on a grid plane of any grid:
  # the lower faces of the written box must not wrap around.
  xyz_min = iotbx.pdb.input(
    source_info=None, lines=pdb_str).atoms().extract_xyz().min()
  translation = [ 5-x for x in xyz_min ]
  for format in ["ccp4", "xplor"]:
    exercise_frame(translation=translation, format=format, rotate=False)
  exercise_mask()

if __name__ == "__main__":
  exercise()
  print("OK")
