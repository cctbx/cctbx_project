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

if (__name__ == "__main__"):
  exercise_score_map()
  exercise_site_mask()
  exercise_sequence_copies()
  print("OK")
