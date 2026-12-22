import threading
from cctbx import crystal, xray
from cctbx.array_family import flex
from mmtbx.maps import composite_omit_map


def random_structure(cell, n_sites):
  """Carbon atoms at seeded random fractional sites in 0.05..0.95, P1."""
  flex.set_random_seed(1)
  sites_frac = flex.vec3_double(flex.random_double(3*n_sites) * 0.9 + 0.05)
  return xray.structure(
    crystal_symmetry=crystal.symmetry(unit_cell=cell,
      space_group_symbol="P1"),
    scatterers=flex.xray_scatterer(
      [xray.scatterer("C", site=site) for site in sites_frac]))


def exercise_cushion_distance_in_skew_cells():
  """
  The atoms selected with an omit box are those inside the box with each
  face moved out by box_cushion_radius, measured perpendicular to the face,
  in non-orthogonal cells as in orthogonal ones.  Before, for 2.5 A, the
  cushion was 3.41 A on the a faces of the hexagonal cell and 1.35 A on
  the b faces of the triclinic cell.
  """
  d = 2.5
  tolerance = 0.05
  for cell in [(60, 60, 100, 90, 90, 120), (40, 50, 60, 70, 80, 100)]:
    xrs = random_structure(cell, n_sites=2000)
    sites_frac = xrs.sites_frac()
    groups = composite_omit_map.create_omit_regions(xray_structure=xrs,
      box_cushion_radius=d, optimize_binning=False)
    reciprocal_lengths = xrs.unit_cell().reciprocal_parameters()[:3]
    coordinates = sites_frac.parts()
    for group in groups:
      for box in group.boxes:
        selected = flex.bool(sites_frac.size(), False)
        selected.set_selected(box.selection, True)
        # largest perpendicular distance of each atom outside a box face
        distance = flex.double(sites_frac.size(), 0)
        for x, x_min, x_max, r in zip(coordinates, box.frac_min,
            box.frac_max, reciprocal_lengths):
          for outside in [(x_min - x) / r, (x - x_max) / r]:
            sel = outside > distance
            distance.set_selected(sel, outside.select(sel))
        inside_cushion = distance <= d - tolerance
        beyond_cushion = distance >= d + tolerance
        n_missed = (inside_cushion & ~selected).count(True)
        n_extra = (beyond_cushion & selected).count(True)
        assert n_missed == 0, "cell %s box %d: %d atoms within %.2f A " \
          "not omitted" % (str(cell), box.serial, n_missed, d - tolerance)
        assert n_extra == 0, "cell %s box %d: %d atoms omitted at %.2f A " \
          "or more, largest %.2f A" % (str(cell), box.serial, n_extra,
          d + tolerance, flex.max(distance.select(selected)))


def exercise_box_width_in_skew_cells():
  """
  Each omit box is cube_length wide perpendicular to each pair of faces,
  except where its upper limit is cut at 1.  Before, the boxes were 1.37
  times cube_length wide between the a faces of the hexagonal cell and
  0.54 times between the b faces of the triclinic cell.
  """
  n_sites = 200
  fraction_omit = 0.05
  # the rule of create_omit_regions (even_boxing=False): 9 A^3 per heavy
  # atom; cube_length = (n_omit_heavy_atoms * 9 * fraction_omit) ** (1/3)
  cube_length = (n_sites * 9.0 * fraction_omit) ** (1/3.)
  tolerance = 1.e-6
  for cell in [(60, 60, 100, 90, 90, 120), (40, 50, 60, 70, 80, 100)]:
    xrs = random_structure(cell, n_sites=n_sites)
    groups = composite_omit_map.create_omit_regions(xray_structure=xrs,
      fraction_omit=fraction_omit, optimize_binning=False)
    reciprocal_lengths = xrs.unit_cell().reciprocal_parameters()[:3]
    for group in groups:
      for box in group.boxes:
        for j in range(3):
          if box.frac_max[j] == 1.0: continue
          width = (box.frac_max[j] - box.frac_min[j]) / reciprocal_lengths[j]
          assert abs(width - cube_length) < tolerance, "cell %s box %d " \
            "axis %d: width %.3f A, cube_length %.3f A" % (str(cell),
            box.serial, j, width, cube_length)


def exercise_all_acute_cell():
  """
  In this cell fractionalize((d, d, d)) has a negative x component; box
  steps computed that way made create_omit_regions loop without end.  The
  call runs in a daemon thread so that the test fails after max_seconds
  instead of hanging.  Every atom must be in at least one omit region.
  """
  cell = (107.21, 197.39, 62.24, 81.76, 62.54, 65.09)
  max_seconds = 60
  xrs = random_structure(cell, n_sites=500)
  shifts = xrs.unit_cell().fractionalize((1, 1, 1))
  assert shifts[0] < 0, "precondition: negative x component expected, " \
    "got %s" % str(shifts)
  result = []
  def call():
    result.append(composite_omit_map.create_omit_regions(xray_structure=xrs))
  thread = threading.Thread(target=call)
  thread.daemon = True
  thread.start()
  thread.join(max_seconds)
  assert len(result) == 1, "create_omit_regions did not return within " \
    "%d s (or raised: see the traceback above)" % max_seconds
  in_a_region = flex.bool(xrs.scatterers().size(), False)
  for group in result[0]:
    in_a_region.set_selected(group.selection, True)
  assert in_a_region.all_eq(True), "%d atoms in no omit region" % \
    in_a_region.count(False)


if __name__ == "__main__":
  exercise_cushion_distance_in_skew_cells()
  exercise_box_width_in_skew_cells()
  exercise_all_acute_cell()
  print("OK")
