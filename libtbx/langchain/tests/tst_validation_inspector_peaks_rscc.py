"""
Tests for the difference-peak search and the ligand RSCC of
agent/validation_inspector.py.

Run standalone:
  libtbx.python tests/tst_validation_inspector_peaks_rscc.py

Needs cctbx, iotbx and mmtbx (no phenix). The models and the
data are made here; the MTZ files are written in the current
folder and removed at the end.

2-space indentation, 80-char line width.
"""

import contextlib
import io
import itertools
import os
import sys
import traceback

# Ensure project root on sys.path
_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.dirname(_THIS_DIR)
if _PROJECT_ROOT not in sys.path:
  sys.path.insert(0, _PROJECT_ROOT)

from agent import validation_inspector as vi

# Resolution of the calculated data. Below 2 A, so that
# real_space_correlation would give per-atom results by
# default.
D_MIN = 1.8

# PDB entry 1yjp (space group P 1 21 1), the peptide.
CRYST1 = "CRYST1   21.937    4.866   23.477  90.00 107.08  90.00 P 1 21 1"

PEPTIDE = """\
ATOM      1  N   GLY A   1      -9.009   4.612   6.102  1.00 16.77           N
ATOM      2  CA  GLY A   1      -9.052   4.207   4.651  1.00 16.57           C
ATOM      3  C   GLY A   1      -8.015   3.140   4.419  1.00 16.16           C
ATOM      4  O   GLY A   1      -7.523   2.521   5.381  1.00 16.78           O
ATOM      5  N   ASN A   2      -7.656   2.923   3.155  1.00 15.02           N
ATOM      6  CA  ASN A   2      -6.522   2.038   2.831  1.00 14.10           C
ATOM      7  C   ASN A   2      -5.241   2.537   3.427  1.00 13.13           C
ATOM      8  O   ASN A   2      -4.978   3.742   3.426  1.00 11.91           O
ATOM      9  CB  ASN A   2      -6.346   1.881   1.341  1.00 15.38           C
ATOM     10  CG  ASN A   2      -7.584   1.342   0.692  1.00 14.08           C
ATOM     11  OD1 ASN A   2      -8.025   0.227   1.016  1.00 17.46           O
ATOM     12  ND2 ASN A   2      -8.204   2.155  -0.169  1.00 11.72           N
ATOM     13  N   ASN A   3      -4.438   1.590   3.905  1.00 12.26           N
ATOM     14  CA  ASN A   3      -3.193   1.904   4.589  1.00 11.74           C
ATOM     15  C   ASN A   3      -1.955   1.332   3.895  1.00 11.10           C
ATOM     16  O   ASN A   3      -1.872   0.119   3.648  1.00 10.42           O
ATOM     17  CB  ASN A   3      -3.259   1.378   6.042  1.00 12.15           C
ATOM     18  CG  ASN A   3      -2.006   1.739   6.861  1.00 12.82           C
ATOM     19  OD1 ASN A   3      -1.702   2.925   7.072  1.00 15.05           O
ATOM     20  ND2 ASN A   3      -1.271   0.715   7.306  1.00 13.48           N
ATOM     21  N   GLN A   4      -1.005   2.228   3.598  1.00 10.29           N
ATOM     22  CA  GLN A   4       0.384   1.888   3.199  1.00 10.53           C
ATOM     23  C   GLN A   4       1.435   2.606   4.088  1.00 10.24           C
ATOM     24  O   GLN A   4       1.547   3.843   4.115  1.00  8.86           O
ATOM     25  CB  GLN A   4       0.656   2.148   1.711  1.00  9.80           C
ATOM     26  CG  GLN A   4       1.944   1.458   1.213  1.00 10.25           C
ATOM     27  CD  GLN A   4       2.504   2.044  -0.089  1.00 12.43           C
ATOM     28  OE1 GLN A   4       2.744   3.268  -0.190  1.00 14.62           O
ATOM     29  NE2 GLN A   4       2.750   1.161  -1.091  1.00  9.05           N
ATOM     30  N   GLN A   5       2.154   1.821   4.871  1.00 10.38           N
ATOM     31  CA  GLN A   5       3.270   2.361   5.640  1.00 11.39           C
ATOM     32  C   GLN A   5       4.594   1.768   5.172  1.00 11.52           C
ATOM     33  O   GLN A   5       4.768   0.546   5.054  1.00 12.05           O
ATOM     34  CB  GLN A   5       3.056   2.183   7.147  1.00 11.96           C
ATOM     35  CG  GLN A   5       1.829   2.950   7.647  1.00 10.81           C
ATOM     36  CD  GLN A   5       1.344   2.414   8.954  1.00 13.10           C
ATOM     37  OE1 GLN A   5       0.774   1.325   9.002  1.00 10.65           O
ATOM     38  NE2 GLN A   5       1.549   3.187  10.039  1.00 12.30           N
ATOM     39  N   ASN A   6       5.514   2.664   4.856  1.00 11.99           N
ATOM     40  CA  ASN A   6       6.831   2.310   4.318  1.00 12.30           C
ATOM     41  C   ASN A   6       7.854   2.761   5.324  1.00 13.40           C
ATOM     42  O   ASN A   6       8.219   3.943   5.374  1.00 13.92           O
ATOM     43  CB  ASN A   6       7.065   3.016   2.993  1.00 12.13           C
ATOM     44  CG  ASN A   6       5.961   2.735   2.003  1.00 12.77           C
ATOM     45  OD1 ASN A   6       5.798   1.604   1.551  1.00 14.27           O
ATOM     46  ND2 ASN A   6       5.195   3.747   1.679  1.00 10.07           N
ATOM     47  N   TYR A   7       8.292   1.817   6.147  1.00 14.70           N
ATOM     48  CA  TYR A   7       9.159   2.144   7.299  1.00 15.18           C
ATOM     49  C   TYR A   7      10.603   2.331   6.885  1.00 15.91           C
ATOM     50  O   TYR A   7      11.041   1.811   5.855  1.00 15.76           O
ATOM     51  CB  TYR A   7       9.061   1.065   8.369  1.00 15.35           C
ATOM     52  CG  TYR A   7       7.665   0.929   8.902  1.00 14.45           C
ATOM     53  CD1 TYR A   7       6.771   0.021   8.327  1.00 15.68           C
ATOM     54  CD2 TYR A   7       7.210   1.756   9.920  1.00 14.80           C
ATOM     55  CE1 TYR A   7       5.480  -0.094   8.796  1.00 13.46           C
ATOM     56  CE2 TYR A   7       5.904   1.649  10.416  1.00 14.33           C
ATOM     57  CZ  TYR A   7       5.047   0.729   9.831  1.00 15.09           C
ATOM     58  OH  TYR A   7       3.766   0.589  10.291  1.00 14.39           O
ATOM     59  OXT TYR A   7      11.358   2.999   7.612  1.00 17.49           O
"""

# The waters of 1yjp: residue number -> (x, y, z, B)
WATERS = {
  8: (-6.471, 5.227, 7.124, 22.62),
  9: (10.431, 1.858, 3.216, 19.71),
  10: (-11.286, 1.756, -1.468, 17.08),
  11: (11.808, 4.179, 9.970, 23.99),
  12: (13.605, 1.327, 9.198, 26.17),
  13: (-2.749, 3.429, 10.024, 39.15),
  14: (-1.500, 0.682, 10.967, 43.49),
}

# Water 9 moved by -x,y+1/2,-z and one cell along a: the
# same crystal as with water 9 where the entry has it, but
# this copy is next to a symmetry copy of the peptide.
WATER_9_SYMMETRY_COPY = (11.506, 4.291, -3.216, 19.71)

# A larger cell for the peptide (same space group), with
# room for a site far from all atoms: 10.07 A from the
# nearest symmetry copy (of TYR 7), 16.17 A from the
# atoms as stored.
CRYST1_LARGE = (
  "CRYST1   40.000   20.000   40.000  90.00 107.08  90.00 P 1 21 1"
)
FAR_WATER = (23.387, 12.514, 2.506, 20.00)

# Cell for the RSCC model (space group P 1).
CRYST1_P1 = "CRYST1   30.000   20.000   22.000  90.00  90.00  90.00 P 1"

MTZ_NAME = "tst_validation_inspector_peaks_rscc.mtz"


# ── Helpers ──────────────────────────────────────────

def _water_line(resseq, x, y, z, b):
  return (
    "HETATM%5d  O   HOH A%4d    %8.3f%8.3f%8.3f  1.00%6.2f"
    "           O" % (60 + resseq, resseq, x, y, z, b)
  )


def _crystal_text(waters, cryst1=CRYST1):
  """PDB text: the peptide and the given waters.

  waters: dict resseq -> (x, y, z, b)
  """
  lines = [cryst1, PEPTIDE.rstrip("\n"), "TER"]
  for resseq in sorted(waters):
    lines.append(_water_line(resseq, *waters[resseq]))
  lines.append("END")
  return "\n".join(lines) + "\n"


def _model(pdb_text):
  import iotbx.pdb
  import mmtbx.model
  from libtbx.utils import null_out
  return mmtbx.model.manager(
    model_input=iotbx.pdb.input(
      source_info=None, lines=pdb_text.splitlines()
    ),
    log=null_out(),
  )


def _write_difference_mtz(truth, model, file_name=MTZ_NAME):
  """Write synthetic map coefficients.

  FWT,PHFWT: calculated structure factors of the full
  model (truth).
  FOFCWT,PHFOFCWT: those minus the calculated structure
  factors of the model.
  """
  fc_truth = truth.get_xray_structure().structure_factors(
    d_min=D_MIN
  ).f_calc()
  fc_model = fc_truth.structure_factors_from_scatterers(
    model.get_xray_structure()
  ).f_calc()
  diff = fc_truth.customized_copy(
    data=fc_truth.data() - fc_model.data()
  )
  dataset = fc_truth.as_mtz_dataset(column_root_label="FWT")
  dataset.add_miller_array(diff, column_root_label="FOFCWT")
  dataset.mtz_object().write(file_name)
  return file_name


def _nearest_with_symmetry(model, xyz):
  """Nearest atom of the model and its symmetry copies.

  Plain search over the symmetry operations and
  lattice translations. Returns (distance, residue
  label as "chain/resnameresseq").
  """
  xrs = model.get_xray_structure()
  unit_cell = xrs.unit_cell()
  space_group = xrs.space_group()
  atoms = model.get_hierarchy().atoms()
  site = unit_cell.fractionalize(xyz)
  shifts = list(itertools.product(
    (-1, 0, 1), (-3, -2, -1, 0, 1, 2, 3), (-1, 0, 1)
  ))
  best = (1.e9, None)
  for i_seq, scatterer in enumerate(xrs.scatterers()):
    for op in space_group:
      copy = op * scatterer.site
      for shift in shifts:
        d = unit_cell.distance(site, tuple(
          c + s for c, s in zip(copy, shift)
        ))
        if d < best[0]:
          best = (d, i_seq)
  atom_group = atoms[best[1]].parent()
  residue_group = atom_group.parent()
  return best[0], "%s/%s%d" % (
    residue_group.parent().id.strip(),
    atom_group.resname.strip(),
    residue_group.resseq_as_int(),
  )


def _symmetry_distance(model, xyz_1, xyz_2):
  """Distance of two positions under the symmetry of the model."""
  from cctbx import sgtbx
  xrs = model.get_xray_structure()
  unit_cell = xrs.unit_cell()
  return sgtbx.min_sym_equiv_distance_info(
    sgtbx.sym_equiv_sites(
      unit_cell=unit_cell,
      space_group=xrs.space_group(),
      original_site=unit_cell.fractionalize(xyz_1),
    ),
    unit_cell.fractionalize(xyz_2),
  ).dist()


def _nearest_stored(model, xyz):
  """Distance to the nearest atom as stored (no symmetry)."""
  from scitbx.array_family import flex
  return flex.min((model.get_sites_cart() - tuple(xyz)).norms())


def _all_waters_case():
  """Peaks for the peptide alone against the full crystal."""
  truth = _model(_crystal_text(WATERS))
  peptide = _model(_crystal_text({}))
  return peptide, _write_difference_mtz(truth, peptide)


def _ring_lines(center, hetatm=True, resname="BNZ", chain="L"):
  """A flat six-carbon ring as residue 201 of the chain (BNZ of
  chain L unless given)."""
  import math
  lines = []
  for i in range(6):
    angle = math.pi / 3 * i
    lines.append(
      "%-6s%5d  C%d  %3s %s 201    %8.3f%8.3f%8.3f  0.80 21.00"
      "           C" % (
        "HETATM" if hetatm else "ATOM", 200 + i, i + 1,
        resname, chain,
        center[0] + 1.39 * math.cos(angle),
        center[1],
        center[2] + 1.39 * math.sin(angle),
      )
    )
  return lines


def _ligand_text(ring_center, b_add_chain_b=0.0,
                 with_nucleotide=False):
  """PDB text: two strands (chains A, B) and the ring.

  Chain B is chain A moved by 4.866 A along y, with
  b_add_chain_b added to its B-factors.
  with_nucleotide: a second ring at NUCLEOTIDE_CENTER,
  named as a nucleotide (residue U of chain R, ATOM
  records).
  """
  lines = [CRYST1_P1, PEPTIDE.rstrip("\n"), "TER"]
  for line in PEPTIDE.splitlines():
    y = float(line[38:46]) + 4.866
    b = float(line[60:66]) + b_add_chain_b
    lines.append(
      line[:21] + "B" + line[22:38] + "%8.3f" % y
      + line[46:60] + "%6.2f" % b + line[66:]
    )
  lines.append("TER")
  lines.extend(_ring_lines(ring_center))
  if with_nucleotide:
    lines.append("TER")
    lines.extend(_ring_lines(
      NUCLEOTIDE_CENTER, hetatm=False, resname="  U", chain="R"))
  lines.append("END")
  return "\n".join(lines) + "\n"


RING_CENTER = (0.0, 15.0, 5.0)
RING_CENTER_DISPLACED = (3.0, 15.0, 5.0)
NUCLEOTIDE_CENTER = (10.0, 15.0, 5.0)


def _write_ligand_mtz(truth, with_map_coefficients,
                      file_name=MTZ_NAME, friedel_mates=False):
  """Data of the true crystal.

  with_map_coefficients: FWT,PHFWT (the true structure
  factors) are written; otherwise FOBS,SIGFOBS only.
  friedel_mates (data only): each reflection is written
  as its Friedel mate (-h,-k,-l), which is outside the
  asymmetric unit of cctbx.
  """
  from scitbx.array_family import flex
  fc = truth.get_xray_structure().structure_factors(
    d_min=D_MIN
  ).f_calc()
  if with_map_coefficients:
    dataset = fc.as_mtz_dataset(column_root_label="FWT")
  else:
    f_obs = abs(fc)
    f_obs = f_obs.customized_copy(
      sigmas=flex.double(f_obs.data().size(), 1.0)
    ).set_observation_type_xray_amplitude()
    if friedel_mates:
      from cctbx.array_family import flex as cctbx_flex
      f_obs = f_obs.customized_copy(
        indices=cctbx_flex.miller_index(
          [(-h, -k, -l) for h, k, l in f_obs.indices()]))
      assert not f_obs.is_in_asu()
    dataset = f_obs.as_mtz_dataset(column_root_label="FOBS")
  dataset.mtz_object().write(file_name)
  return file_name


def _silent(fn, *args, **kwds):
  """Call fn; it must not write to standard output."""
  out = io.StringIO()
  with contextlib.redirect_stdout(out):
    result = fn(*args, **kwds)
  assert out.getvalue() == "", (
    "%s wrote to standard output: %r"
    % (fn.__name__, out.getvalue()[:200])
  )
  return result


def _only_ligand(result, what):
  ligands = result["ligand_rscc"]
  assert len(ligands) == 1, (
    "%s: expected one ligand entry, got %r" % (what, ligands)
  )
  return ligands[0]


# ── Tests ────────────────────────────────────────────

def run_all_tests():
  """Run all tests."""
  passed = 0
  failed = 0

  def test(name, fn):
    nonlocal passed, failed
    try:
      fn()
      print("  PASS: %s" % name)
      passed += 1
    except Exception as e:
      print("  FAIL: %s — %s" % (name, e))
      traceback.print_exc()
      failed += 1

  print("=" * 60)
  print("validation_inspector: difference peaks and RSCC")
  print("module file: %s" % vi.__file__)
  print("=" * 60)

  try:
    test("omitted water is a positive peak",
      test_omitted_water_is_positive_peak)
    test("peak next to a symmetry copy",
      test_peak_next_to_symmetry_copy)
    test("all waters: unique peaks, highest first",
      test_all_waters_unique_and_sorted)
    test("extra atom is a negative peak",
      test_extra_atom_is_negative_peak)
    test("peak thresholds are parameters",
      test_peak_thresholds_are_parameters)
    test("peaks with no atom within search_distance",
      test_peaks_with_no_atom_within_search_distance)
    test("peak far from all atoms",
      test_peak_far_from_all_atoms)
    test("model in another cell gives no peaks",
      test_model_in_another_cell_gives_no_peaks)
    test("ligand RSCC from map coefficients",
      test_ligand_rscc_from_map_coefficients)
    test("ligand RSCC from data only",
      test_ligand_rscc_from_data_only)
    test("ligand RSCC with indices outside the asymmetric unit",
      test_ligand_rscc_with_indices_outside_asu)
    test("one entry per ligand, the lowest RSCC",
      test_one_entry_per_ligand_with_the_lowest_rscc)
    test("a nucleotide is not a ligand",
      test_nucleotide_is_no_ligand)
    test("RSCC lists the ligands of the model summary",
      test_rscc_lists_the_ligands_of_the_model_summary)
    test("an ion's name with a ligand-sized conformer is a ligand",
      test_ion_name_with_a_ligand_sized_conformer_is_a_ligand)
    test("a ligand's size is that of its largest conformer anywhere",
      test_ligand_size_is_that_of_its_largest_conformer_anywhere)
    test("counts and ions are those of the first model",
      test_counts_and_ions_are_those_of_the_first_model)
    test("a residue group is counted once",
      test_a_residue_group_is_counted_once)
    test("the chain list has one entry per chain",
      test_chain_completeness_has_one_entry_per_chain)
    test("no completeness where residue numbers repeat",
      test_no_completeness_where_residue_numbers_repeat)
    test("results reach the report and the structure model",
      test_results_reach_report_and_structure_model)
  finally:
    if os.path.isfile(MTZ_NAME):
      os.remove(MTZ_NAME)

  print("=" * 60)
  print(
    "Results: %d/%d passed, %d failed"
    % (passed, passed + failed, failed)
  )
  print("=" * 60)

  if failed > 0:
    sys.exit(1)


def test_omitted_water_is_positive_peak():
  # The model lacks water 9; the data have it.
  truth = _model(_crystal_text(WATERS))
  without_9 = dict(WATERS)
  x, y, z, b = without_9.pop(9)
  model = _model(_crystal_text(without_9))
  mtz = _write_difference_mtz(truth, model)

  # Called without the handler, so that an exception
  # (the TypeError of the unchanged code) is seen.
  result = _silent(vi._find_diff_peaks_inner, model, mtz)
  positive = result["positive"]
  assert len(positive) == 1, (
    "expected one positive peak, got %r" % (result,)
  )
  assert result["peak_count"] == 1, (
    "peak_count %r, expected 1" % (result["peak_count"],)
  )
  assert result["negative"] == [], (
    "expected no negative peak, got %r" % (result["negative"],)
  )
  peak = positive[0]
  assert peak["height"] > 4.0, "height %r" % (peak["height"],)
  d = sum(
    (p - w) ** 2 for p, w in zip(peak["xyz"], (x, y, z))
  ) ** 0.5
  assert d < 0.3, (
    "peak at %r is %.2f A from the omitted water at %r"
    % (peak["xyz"], d, (x, y, z))
  )
  # Water 9 is 2.71 A from O of TYR 7.
  assert peak["near_residue"] == "A/TYR7", (
    "near_residue %r, expected A/TYR7" % (peak["near_residue"],)
  )
  assert peak["near_chain"] == "A", (
    "near_chain %r" % (peak["near_chain"],)
  )
  # 2.71 A, given to one decimal
  assert peak["distance"] == 2.7, (
    "distance %r, expected 2.7" % (peak["distance"],)
  )

  # The wrapper, as run_validation calls it, gives the same.
  wrapped = vi._find_diff_peaks(model, mtz)
  assert wrapped == result, (
    "wrapper %r differs from inner %r" % (wrapped, result)
  )


def test_peak_next_to_symmetry_copy():
  # The data have the water next to a symmetry copy of
  # the peptide, far from the atoms as stored.
  peptide = _model(_crystal_text({}))
  x, y, z, b = WATER_9_SYMMETRY_COPY
  truth = _model(_crystal_text({9: WATER_9_SYMMETRY_COPY}))
  mtz = _write_difference_mtz(truth, peptide)

  d_stored = _nearest_stored(peptide, (x, y, z))
  d_true, residue_true = _nearest_with_symmetry(
    peptide, (x, y, z)
  )
  assert d_stored > 7.0 and abs(d_true - 2.71) < 0.02 \
      and residue_true == "A/TYR7", (
    "test set-up: stored %.2f, with symmetry %.2f %s"
    % (d_stored, d_true, residue_true)
  )

  result = vi._find_diff_peaks_inner(peptide, mtz)
  positive = result["positive"]
  assert len(positive) == 1, (
    "expected one positive peak, got %r" % (result,)
  )
  peak = positive[0]
  assert peak["near_residue"] == residue_true, (
    "near_residue %r, expected %s (%.2f A with symmetry; "
    "nearest atom as stored is %.2f A away)"
    % (peak["near_residue"], residue_true, d_true, d_stored)
  )
  assert peak["distance"] is not None and \
      abs(peak["distance"] - d_true) <= 0.2, (
    "distance %r, expected %.2f" % (peak["distance"], d_true)
  )
  # The reported position is the copy of the peak that
  # is next to the model as stored.
  d_reported = _nearest_stored(peptide, peak["xyz"])
  assert abs(d_reported - peak["distance"]) <= 0.15, (
    "reported xyz %r is %.2f A from the stored atoms, "
    "reported distance %r"
    % (peak["xyz"], d_reported, peak["distance"])
  )


def test_all_waters_unique_and_sorted():
  peptide, mtz = _all_waters_case()
  result = vi._find_diff_peaks_inner(peptide, mtz)
  positive = result["positive"]
  # Seven waters in the asymmetric unit (two symmetry
  # copies each in the cell).
  assert result["peak_count"] == 7 and len(positive) == 7, (
    "expected 7 peaks, got peak_count %r and %d listed"
    % (result["peak_count"], len(positive))
  )
  heights = [p["height"] for p in positive]
  assert heights == sorted(heights, reverse=True), (
    "heights not in descending order: %r" % (heights,)
  )
  # Each water site has its own peak.
  used = set()
  for resseq in sorted(WATERS):
    water_xyz = WATERS[resseq][:3]
    distances = [
      _symmetry_distance(peptide, water_xyz, p["xyz"])
      for p in positive
    ]
    i_peak = distances.index(min(distances))
    assert distances[i_peak] < 0.3, (
      "water %d at %r: nearest peak %r is %.2f A away "
      "(under symmetry)"
      % (resseq, water_xyz, positive[i_peak],
         distances[i_peak])
    )
    assert i_peak not in used, (
      "peak %r is the nearest peak of two waters "
      "(second: water %d); peaks %r"
      % (positive[i_peak], resseq, positive)
    )
    used.add(i_peak)
  for p in positive:
    d_true, residue_true = _nearest_with_symmetry(
      peptide, p["xyz"]
    )
    assert p["near_residue"] == residue_true, (
      "peak %r: expected %s at %.2f A"
      % (p, residue_true, d_true)
    )
    assert abs(p["distance"] - d_true) <= 0.1, (
      "peak %r: expected distance %.2f" % (p, d_true)
    )
    d_stored = _nearest_stored(peptide, p["xyz"])
    assert abs(d_stored - d_true) <= 0.1, (
      "peak %r: reported position is %.2f A from the "
      "stored atoms, nearest with symmetry %.2f A"
      % (p, d_stored, d_true)
    )


def test_extra_atom_is_negative_peak():
  # The model has water 9; the data do not.
  without_9 = dict(WATERS)
  x, y, z, b = without_9.pop(9)
  truth = _model(_crystal_text(without_9))
  model = _model(_crystal_text(WATERS))
  mtz = _write_difference_mtz(truth, model)
  result = vi._find_diff_peaks_inner(model, mtz)
  assert result["positive"] == [] and \
      result["peak_count"] == 0, (
    "expected no positive peak, got %r" % (result,)
  )
  negative = result["negative"]
  assert len(negative) == 1, (
    "expected one negative peak, got %r" % (negative,)
  )
  hole = negative[0]
  assert hole["height"] < -4.0, "height %r" % (hole["height"],)
  assert hole["near_residue"] == "A/HOH9", (
    "near_residue %r, expected A/HOH9" % (hole["near_residue"],)
  )
  assert hole["distance"] <= 0.2, (
    "distance %r, expected about 0" % (hole["distance"],)
  )


def test_peak_thresholds_are_parameters():
  peptide, mtz = _all_waters_case()
  default = vi._find_diff_peaks_inner(peptide, mtz)
  heights = [p["height"] for p in default["positive"]]
  # Two cut-offs between the peak heights
  low = (heights[5] + heights[4]) / 2.
  high = (heights[3] + heights[2]) / 2.

  result = vi._find_diff_peaks_inner(
    peptide, mtz, count_cutoff=low, list_cutoff=high,
  )
  assert result["peak_count"] == 5, (
    "count_cutoff %.1f with heights %r: peak_count %r"
    % (low, heights, result["peak_count"])
  )
  assert [p["height"] for p in result["positive"]] \
      == heights[:3], (
    "list_cutoff %.1f with heights %r: listed %r"
    % (high, heights, result["positive"])
  )

  # The two cut-offs the other way round: the list goes
  # below the counting cut-off.
  result = vi._find_diff_peaks_inner(
    peptide, mtz, count_cutoff=high, list_cutoff=low,
  )
  assert result["peak_count"] == 3, (
    "count_cutoff %.1f with heights %r: peak_count %r"
    % (high, heights, result["peak_count"])
  )
  assert [p["height"] for p in result["positive"]] \
      == heights[:5], (
    "list_cutoff %.1f (below count_cutoff %.1f) with "
    "heights %r: listed %r"
    % (low, high, heights, result["positive"])
  )

  result = vi._find_diff_peaks_inner(
    peptide, mtz, max_positive=2,
  )
  assert [p["height"] for p in result["positive"]] \
      == heights[:2] and result["peak_count"] == 7, (
    "max_positive=2: %r" % (result,)
  )

  # Through the wrapper as well
  result = vi._find_diff_peaks(peptide, mtz, max_positive=2)
  assert len(result["positive"]) == 2, (
    "wrapper with max_positive=2: %r" % (result,)
  )

  # A coarser map gives other peak heights.
  result = vi._find_diff_peaks_inner(
    peptide, mtz, resolution_factor=0.45,
  )
  coarse = [p["height"] for p in result["positive"]]
  assert len(coarse) == 7 and coarse != heights, (
    "resolution_factor=0.45: expected 7 peaks with "
    "heights other than those of 0.25 (%r), got %r"
    % (heights, coarse)
  )

  # Holes: the model has all waters, the data none.
  truth = _model(_crystal_text({}))
  model = _model(_crystal_text(WATERS))
  mtz = _write_difference_mtz(truth, model)
  default = vi._find_diff_peaks_inner(model, mtz)
  depths = [p["height"] for p in default["negative"]]
  assert len(depths) == 7 and depths == sorted(depths), (
    "expected 7 holes, deepest first: %r" % (depths,)
  )
  result = vi._find_diff_peaks_inner(
    model, mtz, max_negative=3,
  )
  assert [p["height"] for p in result["negative"]] \
      == depths[:3], (
    "max_negative=3: %r, all holes %r"
    % (result["negative"], depths)
  )
  # a negative limit lists nothing
  result = vi._find_diff_peaks_inner(
    model, mtz, max_positive=-1, max_negative=-1,
  )
  assert result["positive"] == [] and result["negative"] == [], result
  cut = -(depths[3] + depths[2]) / 2.
  result = vi._find_diff_peaks_inner(
    model, mtz, list_cutoff=cut,
  )
  assert [p["height"] for p in result["negative"]] \
      == depths[:3], (
    "list_cutoff %.1f: %r, all holes %r"
    % (cut, result["negative"], depths)
  )


def _peak_search_sites(model, mtz, map_cutoff):
  """Peak positions (Cartesian, rounded) from mmtbx.find_peaks.

  The search as _find_diff_peaks_inner makes it with its
  default resolution_factor (0.25), without the
  nearest-atom step.
  """
  import mmtbx.find_peaks
  from iotbx import mtz as iotbx_mtz
  from libtbx.utils import null_out
  coeffs = [
    ma for ma in
    iotbx_mtz.object(file_name=mtz).as_miller_arrays()
    if "FOFCWT" in ma.info().labels
  ][0]
  xrs = model.get_xray_structure()
  params = mmtbx.find_peaks.master_params.extract()
  params.grid_step = coeffs.d_min() * 0.25
  peaks = mmtbx.find_peaks.manager(
    map_cutoff=map_cutoff, xray_structure=xrs,
    params=params, log=null_out(), map_coeffs=coeffs,
  ).peaks()
  return [
    [round(c, 1) for c in xrs.unit_cell().orthogonalize(site)]
    for site in peaks.sites
  ]


def test_peaks_with_no_atom_within_search_distance():
  peptide, mtz = _all_waters_case()
  default = vi._find_diff_peaks_inner(peptide, mtz)
  result = vi._find_diff_peaks_inner(
    peptide, mtz, search_distance=3.0,
  )
  assert len(result["positive"]) == 7 and \
      result["peak_count"] == 7, (
    "search_distance=3.0: %r" % (result,)
  )
  search_sites = _peak_search_sites(peptide, mtz, 3.5)
  n_far = 0
  for i, (p_default, p) in enumerate(zip(
      default["positive"], result["positive"])):
    if p_default["distance"] > 3.0:
      n_far += 1
      assert p == {
        "height": p_default["height"],
        "xyz": search_sites[i],
        "near_residue": "(no atom within 3.0 A)",
        "near_chain": "?",
        "distance": None,
      }, (
        "peak with its nearest atom at %.1f A (default "
        "result %r): with search_distance=3.0 got %r, "
        "peak-search position %r"
        % (p_default["distance"], p_default, p,
           search_sites[i])
      )
    else:
      assert p == p_default, (
        "search_distance=3.0 gives %r, default %r"
        % (p, p_default)
      )
  # Waters 12, 13 and 14 are 3.1 to 3.2 A from the peptide.
  assert n_far == 3, (
    "expected 3 peaks farther than 3.0 A, got %d: %r"
    % (n_far, default["positive"])
  )

  # Holes: the model has all waters, the data none; a
  # hole is on its atom (distance 0.0 to 0.1 A).
  truth = _model(_crystal_text({}))
  model = _model(_crystal_text(WATERS))
  mtz = _write_difference_mtz(truth, model)
  default = vi._find_diff_peaks_inner(model, mtz)
  result = vi._find_diff_peaks_inner(
    model, mtz, search_distance=0.001,
  )
  search_sites = _peak_search_sites(model, mtz, -4.0)
  assert len(default["negative"]) == 7 and \
      len(result["negative"]) == 7, (
    "expected 7 holes: default %r, search_distance=0.001 %r"
    % (default["negative"], result["negative"])
  )
  for i, (p_default, p) in enumerate(zip(
      default["negative"], result["negative"])):
    assert p_default["near_residue"].startswith("A/HOH") \
        and p_default["distance"] <= 0.1, (
      "hole %r: expected on a water" % (p_default,)
    )
    assert p == {
      "height": p_default["height"],
      "xyz": search_sites[i],
      "near_residue": "(no atom within 0.0 A)",
      "near_chain": "?",
      "distance": None,
    }, (
      "hole %r: with search_distance=0.001 got %r, "
      "peak-search position %r"
      % (p_default, p, search_sites[i])
    )


def test_peak_far_from_all_atoms():
  # The data have a water 10 A from the nearest atom
  # (a symmetry copy of TYR 7).
  peptide = _model(_crystal_text({}, cryst1=CRYST1_LARGE))
  truth = _model(_crystal_text(
    {9: FAR_WATER}, cryst1=CRYST1_LARGE,
  ))
  mtz = _write_difference_mtz(truth, peptide)
  x, y, z, b = FAR_WATER
  d_stored = _nearest_stored(peptide, (x, y, z))
  d_true, residue_true = _nearest_with_symmetry(
    peptide, (x, y, z)
  )
  assert abs(d_true - 10.07) < 0.02 and d_stored > 16.0 \
      and residue_true == "A/TYR7", (
    "test set-up: stored %.2f, with symmetry %.2f %s"
    % (d_stored, d_true, residue_true)
  )
  search_sites = _peak_search_sites(peptide, mtz, 3.5)
  assert len(search_sites) == 1, (
    "test set-up: peak search gives %r" % (search_sites,)
  )

  # Default search_distance (6.0): the peak is listed,
  # where the peak search found it, with no residue.
  result = vi._find_diff_peaks_inner(peptide, mtz)
  assert result["peak_count"] == 1 and \
      len(result["positive"]) == 1, (
    "expected one positive peak, got %r" % (result,)
  )
  peak = result["positive"][0]
  assert peak["height"] > 4.0 and peak == {
    "height": peak["height"],
    "xyz": search_sites[0],
    "near_residue": "(no atom within 6.0 A)",
    "near_chain": "?",
    "distance": None,
  }, (
    "peak with its nearest atom at %.2f A: %r; "
    "peak-search position %r"
    % (d_true, peak, search_sites[0])
  )
  d_peak = _symmetry_distance(peptide, (x, y, z), peak["xyz"])
  assert d_peak < 0.3, (
    "peak %r is %.2f A (under symmetry) from the water "
    "at %r" % (peak, d_peak, (x, y, z))
  )

  # A search distance above the distance: the residue,
  # and the position next to the model.
  result = vi._find_diff_peaks_inner(
    peptide, mtz, search_distance=12.0,
  )
  found = result["positive"][0]
  assert found["near_residue"] == residue_true and \
      found["near_chain"] == "A" and \
      abs(found["distance"] - d_true) <= 0.2 and \
      found["height"] == peak["height"], (
    "search_distance=12.0: %r, expected %s at %.2f A"
    % (found, residue_true, d_true)
  )
  d_reported = _nearest_stored(peptide, found["xyz"])
  assert abs(d_reported - found["distance"]) <= 0.15, (
    "reported xyz %r is %.2f A from the stored atoms, "
    "reported distance %r"
    % (found["xyz"], d_reported, found["distance"])
  )

  # What the consumers show for the peak with no atom
  from agent.format_validation import format_validation_report
  from agent.structure_model import StructureModel
  validation_result = {
    "diff_peaks": vi._find_diff_peaks(peptide, mtz),
  }
  report = format_validation_report(
    validation_result, max_chars=5000,
  )
  expected = "Diff peaks (+): %.1f-sigma near (no atom " \
    "within 6.0 A)" % peak["height"]
  assert expected in report, (
    "%r not in report:\n%s" % (expected, report)
  )
  sm = StructureModel()
  sm.update_from_validation(
    validation_result, {}, cycle_number=1,
    program_name="phenix.refine",
  )
  descriptions = [
    p["description"] for p in sm.model_state["problems"]
  ]
  expected = "(strongest: %.1f\u03c3 near (no atom " \
    "within 6.0 A))" % peak["height"]
  assert len(descriptions) == 1 and \
      expected in descriptions[0], (
    "%r not in the problems %r" % (expected, descriptions)
  )


def test_model_in_another_cell_gives_no_peaks():
  peptide, mtz = _all_waters_case()
  other = _model(_crystal_text({}, cryst1=CRYST1_P1))
  result = vi._find_diff_peaks_inner(other, mtz)
  assert result == {
    "positive": [], "negative": [], "peak_count": 0,
  }, "model in another cell: %r" % (result,)
  # A cut-off of zero or below is refused: find_peaks
  # would take its sign as the sign of the peaks.
  for kw in ({"list_cutoff": 0}, {"count_cutoff": -1.0}):
    try:
      vi._find_diff_peaks_inner(other, mtz, **kw)
    except ValueError as e:
      assert "above zero" in str(e), e
    else:
      raise AssertionError("no ValueError for %r" % (kw,))


def _check_ligand_rscc(with_map_coefficients):
  # In the crystal chain B has higher B-factors than in
  # the models, so that the CC values of the protein
  # residues differ (needed for the Z-score).
  crystal = _model(_ligand_text(
    RING_CENTER, b_add_chain_b=10.0,
  ))
  truth = _model(_ligand_text(RING_CENTER))
  displaced = _model(_ligand_text(RING_CENTER_DISPLACED))
  mtz = _write_ligand_mtz(crystal, with_map_coefficients)
  what = (
    "map coefficients" if with_map_coefficients
    else "data only"
  )
  map_coeffs = mtz if with_map_coefficients else None

  good = _only_ligand(
    _silent(
      vi._validate_data_model_inner, truth, mtz, map_coeffs
    ),
    what + ", ligand in place",
  )
  # The displaced ligand goes through the wrapper, as
  # run_validation calls it: the wrapper is used with
  # either source of the map without a third calculation
  # (from data only each one makes an f_model manager).
  bad = _only_ligand(
    vi._validate_data_model(displaced, mtz, map_coeffs),
    what + ", ligand displaced by 3 A",
  )
  for entry in (good, bad):
    assert (entry["name"], entry["chain"], entry["resid"]) \
        == ("BNZ", "L", 201), (
      "%s: ligand identified as %r" % (what, entry)
    )
    assert entry["b_mean"] == 21.0 and \
        entry["occupancy"] == 0.8, (
      "%s: b_mean %r (expected 21.0), occupancy %r "
      "(expected 0.8)"
      % (what, entry["b_mean"], entry["occupancy"])
    )
    # 14 protein residues: the Z-score is available,
    # under both keys.
    assert isinstance(entry["rscc_z"], float) and \
        entry["z_rscc"] == entry["rscc_z"], (
      "%s: rscc_z %r, z_rscc %r"
      % (what, entry["rscc_z"], entry.get("z_rscc"))
    )
  assert good["rscc"] > 0.9, (
    "%s: RSCC of the ligand in place %r, expected > 0.9"
    % (what, good["rscc"])
  )
  # The protein residues of the Z-score are the 20 amino
  # acids and MSE: with every residue named UNK there
  # are none, and no Z-score.
  if with_map_coefficients:
    unknown = _model("\n".join(
      line[:17] + "UNK" + line[20:]
      if line.startswith("ATOM") and line[21] in "AB" else line
      for line in _ligand_text(RING_CENTER).splitlines()) + "\n")
    entry = _only_ligand(
      _silent(
        vi._validate_data_model_inner, unknown, mtz, map_coeffs
      ),
      what + ", residues named UNK",
    )
    assert entry["rscc_z"] is None, entry
  assert bad["rscc"] < good["rscc"] - 0.3, (
    "%s: RSCC displaced %r, in place %r"
    % (what, bad["rscc"], good["rscc"])
  )
  assert bad["rscc_z"] < good["rscc_z"], (
    "%s: Z displaced %r, in place %r"
    % (what, bad["rscc_z"], good["rscc_z"])
  )

  # The wrapper gives the same as the inner function.
  # Compared where the map is read from the file (fast);
  # the wrapper passes its arguments on unchanged.
  if with_map_coefficients:
    wrapped = vi._validate_data_model(truth, mtz, map_coeffs)
    assert wrapped == {"ligand_rscc": [good]}, (
      "%s: wrapper %r differs from inner %r"
      % (what, wrapped, good)
    )


def test_ligand_rscc_from_map_coefficients():
  _check_ligand_rscc(with_map_coefficients=True)


def test_ligand_rscc_from_data_only():
  _check_ligand_rscc(with_map_coefficients=False)
  # A file without amplitudes or intensities: no result.
  truth = _model(_ligand_text(RING_CENTER))
  mtz = _write_ligand_mtz(truth, with_map_coefficients=True)
  result = vi._validate_data_model_inner(truth, mtz, None)
  assert result == {"ligand_rscc": []}, (
    "no observations in the file: %r" % (result,)
  )
  # A map-coefficients file without 2mFo-DFc columns: the
  # map is calculated from the data.
  mtz = _write_ligand_mtz(truth, with_map_coefficients=False)
  entry = _only_ligand(
    vi._validate_data_model_inner(truth, mtz, mtz),
    "map-coefficients file without 2mFo-DFc columns")
  assert entry["name"] == "BNZ" and entry["rscc"] > 0.9, entry


def test_ligand_rscc_with_indices_outside_asu():
  """Data whose indices are not in the asymmetric unit of
  cctbx (as in files of other packages and many files
  with anomalous data) give the ligand RSCC as well."""
  truth = _model(_ligand_text(RING_CENTER))
  mtz = _write_ligand_mtz(
    truth, with_map_coefficients=False, friedel_mates=True)
  entry = _only_ligand(
    vi._validate_data_model_inner(truth, mtz, None),
    "data outside the asymmetric unit")
  assert entry["name"] == "BNZ" and entry["rscc"] > 0.9, entry


def test_one_entry_per_ligand_with_the_lowest_rscc():
  """A ligand with alternate conformers gets one entry, the one with
  the lowest RSCC (real_space_correlation gives one result per
  conformer)."""
  from agent.validation_inspector import _worst_entry_per_ligand
  def entry(name, resid, rscc):
    return {"name": name, "chain": "L", "resid": resid, "rscc": rscc}
  entries = [entry("BNZ", 201, 0.90), entry("ATP", 5, 0.80),
             entry("BNZ", 201, 0.60), entry("BNZ", 202, 0.95),
             entry("BNZ", 201, 0.70)]
  got = _worst_entry_per_ligand(
    entries,
    identities=[(e["name"], e["chain"], e["resid"]) for e in entries],
    correlations=[e["rscc"] for e in entries])
  assert got == [
    entry("BNZ", 201, 0.60), entry("ATP", 5, 0.80),
    entry("BNZ", 202, 0.95)], got
  assert _worst_entry_per_ligand([], [], []) == []
  # two ligands that differ by their insertion code are two entries;
  # the value to compare can be given unrounded (0.9, 0.9 as entries)
  entries = [entry("BNZ", 201, 0.95), entry("BNZ", 201, 0.40),
             entry("ATP", 5, 0.90), entry("ATP", 5, 0.90)]
  entries[3]["occupancy"] = 0.3
  got = _worst_entry_per_ligand(
    entries,
    identities=[("BNZ", "L", 201, "A"), ("BNZ", "L", 201, "B"),
                ("ATP", "L", 5, ""), ("ATP", "L", 5, "")],
    correlations=[0.95, 0.40, 0.90049, 0.89951])
  assert got == [entries[0], entries[1], entries[3]], got
  # through the search: the ring as conformers A (in its density)
  # and B (moved out of it)
  crystal = _model(_ligand_text(RING_CENTER, b_add_chain_b=10.0))
  in_place = _ring_lines(RING_CENTER)
  moved = _ring_lines(RING_CENTER_DISPLACED)
  split = ([line[:16] + "A" + line[17:] for line in in_place]
           + [line[:16] + "B" + line[17:] for line in moved])
  text = _ligand_text(RING_CENTER).replace(
    "\n".join(in_place), "\n".join(split))
  assert " ABNZ" in text and " BBNZ" in text, text
  mtz = _write_ligand_mtz(crystal, True)
  result = _silent(vi._validate_data_model_inner, _model(text), mtz, mtz)
  ligands = [e for e in result["ligand_rscc"] if e["name"] == "BNZ"]
  assert len(ligands) == 1, ligands
  good = _only_ligand(_silent(
    vi._validate_data_model_inner, _model(_ligand_text(RING_CENTER)),
    mtz, mtz), "one conformer")
  assert ligands[0]["rscc"] < good["rscc"] - 0.3, (ligands, good)
  # through the search: the same two rings as two residues, 201A (in
  # its density) and 201B (moved out of it): two entries
  two = ([line[:26] + "A" + line[27:] for line in in_place]
         + [line[:26] + "B" + line[27:] for line in moved])
  text = _ligand_text(RING_CENTER).replace(
    "\n".join(in_place), "\n".join(two))
  assert "201A" in text and "201B" in text, text
  result = _silent(vi._validate_data_model_inner, _model(text), mtz, mtz)
  values = sorted(
    e["rscc"] for e in result["ligand_rscc"] if e["name"] == "BNZ")
  assert len(values) == 2, result["ligand_rscc"]
  assert values[0] < good["rscc"] - 0.3 < values[1], (values, good)


def test_nucleotide_is_no_ligand():
  """A nucleotide is not listed as a ligand."""
  truth = _model(_ligand_text(RING_CENTER, with_nucleotide=True))
  assert "U" in [
    rg.unique_resnames()[0].strip()
    for rg in truth.get_hierarchy().residue_groups()]
  mtz = _write_ligand_mtz(truth, with_map_coefficients=True)
  entry = _only_ligand(
    vi._validate_data_model_inner(truth, mtz, mtz),
    "model with a nucleotide")
  assert entry["name"] == "BNZ", entry
  # Nor is a residue with ATOM records (a modified residue, UNK):
  # the model summary of the same file does not list it either
  for resname in ("UNK", "MLY"):
    text = _ligand_text(RING_CENTER, with_nucleotide=True).replace(
      "  U R", "%s R" % resname)
    assert (" %s R" % resname) in text
    model = _model(text)
    entry = _only_ligand(
      vi._validate_data_model_inner(model, mtz, mtz),
      "model with %s as ATOM records" % resname)
    assert entry["name"] == "BNZ", entry
    names = [d["name"] for d in vi._inspect_model(model)["ligands"]]
    assert names == ["BNZ"], names
  # A standard nucleotide and UNK are passed over by name, also when
  # they are written as HETATM records
  for resname in ("  U", "UNK"):
    lines = []
    for line in _ligand_text(
        RING_CENTER, with_nucleotide=True).splitlines():
      if line.startswith("ATOM") and line[17:22] == "  U R":
        line = "HETATM" + line[6:17] + resname + line[20:]
      lines.append(line)
    text = "\n".join(lines) + "\n"
    assert ("HETATM" in text) and ("%s R" % resname) in text
    entry = _only_ligand(
      vi._validate_data_model_inner(_model(text), mtz, mtz),
      "model with %s as HETATM records" % resname.strip())
    assert entry["name"] == "BNZ", entry


def _split_ring_lines(center, shared, split, chain="L", resseq=201,
                      hetatm=True):
  """The first shared + split atoms of the ring of _ring_lines: the
  first ones as they are, the others in conformers A and B (0.8 A
  apart)."""
  lines = []
  for i, line in enumerate(
      _ring_lines(center, hetatm=hetatm, chain=chain)):
    line = line[:22] + "%4d" % resseq + line[26:]
    if i < shared:
      lines.append(line)
    elif i < shared + split:
      x = float(line[30:38]) + 0.8
      lines.append(line[:16] + "A" + line[17:54] + "  0.50" + line[60:])
      lines.append(line[:16] + "B" + line[17:30] + "%8.3f" % x
                   + line[38:54] + "  0.50" + line[60:])
  return lines


def test_rscc_lists_the_ligands_of_the_model_summary():
  """The RSCC list names the ligands of the model summary of the same
  model and no other residue.  A ligand has a conformer of more than
  three atoms, one at least in a HETATM record."""
  copies = []  # the RSCC of each conformer that the last call kept
  def names(model, mtz):
    summary = [(d["name"], d["chain"], d["resid"])
               for d in vi._inspect_model(model)["ligands"]]
    worst_entry = vi._worst_entry_per_ligand
    def keep_copies(entries, identities, correlations):
      copies[:] = correlations
      return worst_entry(entries, identities, correlations)
    vi._worst_entry_per_ligand = keep_copies
    try:
      result = _silent(vi._validate_data_model_inner, model, mtz, mtz)
    finally:
      vi._worst_entry_per_ligand = worst_entry
    return summary, [(e["name"], e["chain"], e["resid"])
                     for e in result["ligand_rscc"]], result
  whole = _ligand_text(RING_CENTER)
  ring = "\n".join(_ring_lines(RING_CENTER))
  ligand = [("BNZ", "L", 201)]
  for shared, split in ((3, 1), (3, 3), (2, 4), (2, 1)):
    model = _model(whole.replace(ring, "\n".join(
      _split_ring_lines(RING_CENTER, shared, split))))
    summary, rscc, result = names(
      model, _write_ligand_mtz(model, with_map_coefficients=True))
    if shared + split > 3:
      assert summary == ligand and rscc == ligand, (
        shared, split, summary, rscc)
      n_atoms = vi._inspect_model(model)["ligands"][0]["n_atoms"]
      assert n_atoms == shared + split, (shared, split, n_atoms)
    else:
      assert summary == [] and rscc == [], (shared, split, summary, rscc)
  # Hydrogens count: three carbons and three hydrogens are a ligand
  # in both lists
  with_h = [line[:12] + " H%d " % (i + 1) + line[16:-1] + "H"
            if i > 2 else line
            for i, line in enumerate(_ring_lines(RING_CENTER))]
  model = _model(whole.replace(ring, "\n".join(with_h)))
  summary, rscc, result = names(
    model, _write_ligand_mtz(model, with_map_coefficients=True))
  assert summary == ligand and rscc == ligand, (summary, rscc)
  # Three shared atoms in ATOM records and a fourth as conformers A
  # and B in HETATM records: a ligand in both lists
  mixed = _split_ring_lines(RING_CENTER, 3, 1)
  mixed[:3] = _split_ring_lines(RING_CENTER, 3, 0, hetatm=False)
  model = _model(whole.replace(ring, "\n".join(mixed)))
  summary, rscc, result = names(
    model, _write_ligand_mtz(model, with_map_coefficients=True))
  assert summary == ligand and rscc == ligand, (summary, rscc)
  # A conformer counts by itself.  Two shared atoms, two more in A
  # and one in B: only conformer A is a ligand's (four atoms)
  model = _model(whole.replace(ring, "\n".join(
    _split_ring_lines(RING_CENTER, 2, 2)[:-1])))
  summary, rscc, result = names(
    model, _write_ligand_mtz(model, with_map_coefficients=True))
  assert summary == ligand and rscc == ligand, (summary, rscc)
  n_atoms = vi._inspect_model(model)["ligands"][0]["n_atoms"]
  assert n_atoms == 4 and len(copies) == 1, (n_atoms, copies)
  # Three atoms in HETATM records as A and six in ATOM records as B:
  # no conformer has more than three atoms and a HETATM record.  With
  # four as A, conformer A is a ligand's
  split = _split_ring_lines(RING_CENTER, 0, 6)
  in_a = [line for line in split if line[16] == "A"]
  in_b = [line for line in split if line[16] == "B"]
  for n_a in (3, 4):
    model = _model(whole.replace(ring, "\n".join(
      in_a[:n_a] + ["ATOM  " + line[6:] for line in in_b])))
    summary, rscc, result = names(
      model, _write_ligand_mtz(model, with_map_coefficients=True))
    if n_a == 3:
      assert summary == [] and rscc == [], (summary, rscc)
    else:
      assert summary == ligand and rscc == ligand, (summary, rscc)
      n_atoms = vi._inspect_model(model)["ligands"][0]["n_atoms"]
      assert n_atoms == 4 and len(copies) == 1, (n_atoms, copies)
  # Four atoms as one conformer and six as the other, both ligands':
  # n_atoms is that of the larger, whichever comes first
  for lines in (in_a[:4] + in_b, in_a + in_b[:4]):
    model = _model(whole.replace(ring, "\n".join(lines)))
    summary, rscc, result = names(
      model, _write_ligand_mtz(model, with_map_coefficients=True))
    assert summary == ligand and rscc == ligand, (summary, rscc)
    n_atoms = vi._inspect_model(model)["ligands"][0]["n_atoms"]
    assert n_atoms == 6 and len(copies) == 2, (n_atoms, copies)
  # An atom without an alternate location that has one as well: the
  # hierarchy has two conformers of three atoms, so no ligand
  line = ring.splitlines()[2]
  model = _model(whole.replace(ring, "\n".join(
    ring.splitlines()[:3] + [
      line[:16] + "A" + line[17:30]
      + "%8.3f" % (float(line[30:38]) + 0.8) + line[38:]])))
  sizes = [len(residue.atoms())
           for rg in model.get_hierarchy().residue_groups()
           if rg.atom_groups()[0].resname == "BNZ"
           for conformer in rg.conformers()
           for residue in conformer.residues()]
  assert sizes == [3, 3], sizes
  summary, rscc, result = names(
    model, _write_ligand_mtz(model, with_map_coefficients=True))
  assert summary == [] and rscc == [], (summary, rscc)
  # The same name in ATOM records, three atoms and three in each of
  # two conformers: no ligand, and not counted as a residue (as the
  # whole ring in ATOM records is not)
  n_residues = vi._inspect_model(_model(whole))["residue_count"]
  for lines in (_split_ring_lines(RING_CENTER, 3, 3, hetatm=False),
                _ring_lines(RING_CENTER, hetatm=False)):
    model = _model(whole.replace(ring, "\n".join(lines)))
    summary, rscc, result = names(
      model, _write_ligand_mtz(model, with_map_coefficients=True))
    assert summary == [] and rscc == [], (summary, rscc)
    n = vi._inspect_model(model)["residue_count"]
    assert n == n_residues, (n, n_residues)
  # With three atoms in all it is counted as a residue (as on master)
  model = _model(whole.replace(ring, "\n".join(
    _ring_lines(RING_CENTER, hetatm=False)[:3])))
  n = vi._inspect_model(model)["residue_count"]
  assert n == n_residues + 1, (n, n_residues)
  # Beside the ligand L 201: residues with its name that are no
  # ligands (L 202 and M 201, three atoms in a conformer; L 201A with
  # its chain and number, three HETATM atoms or six atoms in ATOM
  # records) and an ion
  mtz = _write_ligand_mtz(_model(whole), with_map_coefficients=True)
  zinc = ("HETATM  300 ZN    ZN L 301      10.000  15.000  14.000"
          "  1.00 20.00          ZN")
  for hetatm, n_atoms in ((True, 3), (False, 6)):
    more = [line[:26] + "A" + line[27:] for line in _ring_lines(
      NUCLEOTIDE_CENTER, hetatm=hetatm)[:n_atoms]]
    more.extend(_split_ring_lines((-10.0, 15.0, 5.0), 2, 1, resseq=202))
    more.extend([zinc, "TER"])
    more.extend(_split_ring_lines((0.0, 15.0, 14.0), 2, 1, chain="M"))
    model = _model(whole.replace("END\n", "\n".join(more) + "\nEND\n"))
    contents = vi._inspect_model(model)
    assert [d["name"] for d in contents["ions"]] == ["ZN"], contents
    assert set(contents["chains"]) == set("ABLM"), contents
    summary, rscc, result = names(model, mtz)
    assert summary == ligand and rscc == ligand, (
      hetatm, n_atoms, summary, rscc)
  # Two ligands that differ only by their insertion code: one entry
  # of the summary (it has no insertion code), two of the RSCC list
  more = [line[:26] + "A" + line[27:]
          for line in _ring_lines(NUCLEOTIDE_CENTER)]
  model = _model(whole.replace("END\n", "\n".join(more) + "\nEND\n"))
  summary, rscc, result = names(
    model, _write_ligand_mtz(model, with_map_coefficients=True))
  assert summary == ligand and rscc == ligand * 2, (summary, rscc)
  # One residue with two residue names (BNZ as conformer A, TOL as
  # conformer B) is two ligands in both lists
  two_names = [line[:16] + "A" + line[17:]
               for line in _ring_lines(RING_CENTER)]
  two_names.extend(line[:16] + "BTOL" + line[20:]
                   for line in _ring_lines(RING_CENTER_DISPLACED))
  model = _model(whole.replace(ring, "\n".join(two_names)))
  summary, rscc, result = names(
    model, _write_ligand_mtz(model, with_map_coefficients=True))
  assert summary == [("BNZ", "L", 201), ("TOL", "L", 201)], summary
  assert rscc == summary, rscc
  # Atoms are counted by residue name: with three atoms as TOL, or
  # with a standard residue (ALA in HETATM records) as conformer B,
  # only BNZ is a ligand
  for other in (two_names[6:9], [
      line[:17] + "ALA" + line[20:] for line in two_names[6:]]):
    model = _model(whole.replace(ring, "\n".join(two_names[:6] + other)))
    summary, rscc, result = names(
      model, _write_ligand_mtz(model, with_map_coefficients=True))
    assert summary == ligand and rscc == ligand, (summary, rscc)
  # Two models (MODEL records), the ligand moved in one of them, so
  # that its two copies differ in RSCC: one entry with the lower
  # RSCC, in either order
  body = "\n".join(
    line for line in whole.splitlines()
    if not line.startswith(("CRYST1", "END")))
  moved = body.replace(
    ring, "\n".join(_ring_lines(RING_CENTER_DISPLACED)))
  mtz = _write_ligand_mtz(_model(whole), with_map_coefficients=True)
  lowest = []
  for parts in ((body, moved), (moved, body)):
    lines = [CRYST1_P1]
    for i, part in enumerate(parts):
      lines.extend(["MODEL     %4d" % (i + 1), part, "ENDMDL"])
    model = _model("\n".join(lines) + "\nEND\n")
    assert len(model.get_hierarchy().models()) == 2
    summary, rscc, result = names(model, mtz)
    assert summary == ligand and rscc == ligand, (summary, rscc)
    lowest.append(result["ligand_rscc"][0]["rscc"])
    assert len(copies) == 2, copies
    assert abs(copies[0] - copies[1]) > 0.05, copies
    assert abs(lowest[-1] - min(copies)) < 0.001, (lowest, copies)
  assert lowest[0] == lowest[1], lowest
  # Models that differ in contents: a second ligand of the name
  # (outside the density) in both, the ligand itself in the first
  # only.  Each keeps its own RSCC, whichever label tells them apart
  for chain, resseq, icode in (("L", 202, " "), ("M", 201, " "),
                               ("L", 201, "A")):
    second = "\n".join(
      line[:26] + icode + line[27:] for line in _split_ring_lines(
        (13.0, 15.0, 5.0), 6, 0, chain=chain, resseq=resseq))
    model = _model("\n".join([
      CRYST1_P1, "MODEL        1", body, second, "ENDMDL",
      "MODEL        2", body.replace(ring, second), "ENDMDL",
      "END", ""]))
    summary, rscc, result = names(model, mtz)
    both = ligand + [("BNZ", chain, resseq)]
    # (one summary entry for two ligands that differ by insertion code)
    assert summary == (both if icode == " " else ligand), summary
    assert rscc == both, rscc
    in_place, outside = [e["rscc"] for e in result["ligand_rscc"]]
    assert in_place > 0.9 and outside < in_place - 0.3, result
  # A second segment of chain L (after chain M) with a residue of the
  # same name and number that is no ligand (three atoms, outside the
  # density): the entry is that of the ligand
  more = ["TER", zinc.replace(" L ", " M "), "TER"]
  more.extend(_ring_lines(NUCLEOTIDE_CENTER)[:3])
  model = _model(whole.replace("END\n", "\n".join(more) + "\nEND\n"))
  chain_ids = [chain.id for chain in model.get_hierarchy().chains()]
  assert chain_ids == ["A", "B", "L", "M", "L"], chain_ids
  summary, rscc, result = names(
    model, _write_ligand_mtz(_model(whole), with_map_coefficients=True))
  assert summary == ligand and rscc == ligand, (summary, rscc)
  assert result["ligand_rscc"][0]["rscc"] > 0.9, result
  # The same with a ligand in the second segment (moved out of its
  # density): two ligands with the same labels are one entry, as in
  # the summary, with the lower RSCC
  more[3:] = _ring_lines(NUCLEOTIDE_CENTER)
  truth = _model(whole.replace("END\n", "\n".join(more) + "\nEND\n"))
  more[3:] = _ring_lines((13.0, 15.0, 5.0))
  model = _model(whole.replace("END\n", "\n".join(more) + "\nEND\n"))
  summary, rscc, result = names(
    model, _write_ligand_mtz(truth, with_map_coefficients=True))
  assert summary == ligand and rscc == ligand, (summary, rscc)
  in_place, moved_out = copies
  assert in_place > 0.9 and moved_out < in_place - 0.3, copies
  lowest = result["ligand_rscc"][0]["rscc"]
  assert abs(lowest - moved_out) < 0.001, (lowest, copies)


def test_ion_name_with_a_ligand_sized_conformer_is_a_ligand():
  """A residue with a metal ion's name (CO here), in atom groups of at
  most two atoms, is listed as an ion, once however many atom groups
  it has, unless it is a ligand by the one rule: a conformer of more
  than three atoms, one at least in a HETATM record.  Then it is a
  ligand in the model summary and in the RSCC list, whether its atoms
  are split into alternate conformers or not."""
  whole = _ligand_text(RING_CENTER)
  ring = ("BNZ", "L", 201)
  cobalt = ("CO", "L", 301)

  def lists(shared, split, hetatm=True):
    """The summary's ligands (with size) and ions, and the RSCC list,
    with a residue CO of shared atoms and split more in each of the
    conformers A and B."""
    lines = [line[:17] + " CO" + line[20:] for line in _split_ring_lines(
      NUCLEOTIDE_CENTER, shared, split, resseq=301, hetatm=hetatm)]
    model = _model(whole.replace("END\n", "\n".join(lines) + "\nEND\n"))
    sizes = sorted(set(
      len(residue.atoms())
      for rg in model.get_hierarchy().residue_groups()
      if rg.atom_groups()[0].resname.strip() == "CO"
      for conformer in rg.conformers()
      for residue in conformer.residues()))
    contents = vi._inspect_model(model)
    mtz = _write_ligand_mtz(model, with_map_coefficients=True)
    result = _silent(vi._validate_data_model_inner, model, mtz, mtz)
    return (
      sizes,
      [(d["name"], d["chain"], d["resid"], d["n_atoms"])
       for d in contents["ligands"]],
      [(d["name"], d["chain"], d["resid"]) for d in contents["ions"]],
      [(e["name"], e["chain"], e["resid"]) for e in result["ligand_rscc"]])

  # Two atoms and two more in each of A and B: three atom groups of
  # two atoms, conformers of four.  A ligand in both lists, no ion
  sizes, ligands, ions, rscc = lists(2, 2)
  assert sizes == [4], sizes
  assert ligands == [ring + (6,), cobalt + (4,)], ligands
  assert ions == [], ions
  assert rscc == [ring, cobalt], rscc
  # The same four atoms in one conformer: a ligand in both lists
  sizes, ligands, ions, rscc = lists(4, 0)
  assert sizes == [4], sizes
  assert ligands == [ring + (6,), cobalt + (4,)], ligands
  assert ions == [] and rscc == [ring, cobalt], (ions, rscc)
  # Conformers of two atoms, and of three (three atom groups): an
  # ion, listed once, and no ligand
  for shared, split, size in ((1, 1, 2), (1, 2, 3)):
    sizes, ligands, ions, rscc = lists(shared, split)
    assert sizes == [size], (shared, split, sizes)
    assert ligands == [ring + (6,)], (shared, split, ligands)
    assert ions == [cobalt], (shared, split, ions)
    assert rscc == [ring], (shared, split, rscc)
  # One atom group of three atoms: neither an ion nor a ligand
  sizes, ligands, ions, rscc = lists(3, 0)
  assert sizes == [3], sizes
  assert ligands == [ring + (6,)] and ions == [], (ligands, ions)
  assert rscc == [ring], rscc
  # Conformers of four atoms in ATOM records are no ligand's: an ion
  sizes, ligands, ions, rscc = lists(2, 2, hetatm=False)
  assert sizes == [4], sizes
  assert ligands == [ring + (6,)], ligands
  assert ions == [cobalt], ions
  assert rscc == [ring], rscc


def test_ligand_size_is_that_of_its_largest_conformer_anywhere():
  """n_atoms of a ligand of the model summary is the size of its
  largest ligand conformer among all that share its entry (name,
  chain, number): in whichever model, segment of the chain or
  insertion code that conformer is, and in whichever order."""
  whole = _ligand_text(RING_CENTER)
  ring = _ring_lines(RING_CENTER)
  body = "\n".join(
    line for line in whole.splitlines()
    if not line.startswith(("CRYST1", "END")))

  def with_ring(n_atoms):
    return body.replace("\n".join(ring), "\n".join(ring[:n_atoms]))

  def ligands(pdb_text, n_models=1):
    model = _model(pdb_text)
    assert len(model.get_hierarchy().models()) == n_models
    return [(d["name"], d["chain"], d["resid"], d["n_atoms"])
            for d in vi._inspect_model(model)["ligands"]]

  # Models that hold the ligand at different sizes
  for sizes in ((4, 6), (6, 4), (4, 6, 5), (5, 4), (6, 6)):
    lines = [CRYST1_P1]
    for i, n_atoms in enumerate(sizes):
      lines.extend(
        ["MODEL     %4d" % (i + 1), with_ring(n_atoms), "ENDMDL"])
    found = ligands("\n".join(lines) + "\nEND\n", n_models=len(sizes))
    assert found == [("BNZ", "L", 201, max(sizes))], (sizes, found)
  # A model in which it is no ligand (three atoms) does not count
  lines = [CRYST1_P1, "MODEL        1", with_ring(3), "ENDMDL",
           "MODEL        2", with_ring(5), "ENDMDL"]
  found = ligands("\n".join(lines) + "\nEND\n", n_models=2)
  assert found == [("BNZ", "L", 201, 5)], found
  # One model.  A second ligand with the same name, chain and number
  # shares the entry: in a second segment of chain L (after chain M),
  # or with an insertion code
  zinc = ("HETATM  300 ZN    ZN M 301      10.000  15.000  14.000"
          "  1.00 20.00          ZN")
  for first, second in ((4, 6), (6, 4)):
    one = CRYST1_P1 + "\n" + with_ring(first) + "\n"
    other = _ring_lines(NUCLEOTIDE_CENTER)[:second]
    found = ligands(one + "\n".join(["TER", zinc, "TER"] + other)
                    + "\nEND\n")
    assert found == [("BNZ", "L", 201, 6)], (first, second, found)
    found = ligands(one + "\n".join(
      line[:26] + "A" + line[27:] for line in other) + "\nEND\n")
    assert found == [("BNZ", "L", 201, 6)], (first, second, found)
  # Another ligand keeps its own size
  found = ligands(CRYST1_P1 + "\n" + with_ring(6) + "\n" + "\n".join(
    _split_ring_lines(NUCLEOTIDE_CENTER, 4, 0, resseq=202))
    + "\nEND\n")
  assert found == [("BNZ", "L", 201, 6), ("BNZ", "L", 202, 4)], found


def test_counts_and_ions_are_those_of_the_first_model():
  """For a file with several models, the model summary counts the
  residues and the waters and lists the ions of the first model only:
  the same model written twice has them once.  Ligands and chains are
  listed over all models, as the RSCC list is."""
  whole = _ligand_text(RING_CENTER)
  zinc = ("HETATM  300 ZN    ZN L 301      10.000  15.000  14.000"
          "  1.00 20.00          ZN")
  ring = [("BNZ", "L", 201, 6)]

  def one(waters=(8,), with_zinc=True, with_ring=True, chains="AB",
          more=()):
    """The lines of one model: the strands of the given chains, the
    ring, the waters of these numbers, the zinc and more lines."""
    lines = [line for line in whole.splitlines()
             if line.startswith(("ATOM", "HETATM"))
             and line[21] in chains + ("L" if with_ring else "")]
    lines.extend(_water_line(n, *WATERS[n]) for n in waters)
    if with_zinc:
      lines.append(zinc)
    lines.extend(more)
    return "\n".join(lines)

  def summary(*models):
    """The model and its summary, as (residues, waters, ions,
    ligands), for a file of these models (no MODEL records for one)."""
    lines = [CRYST1_P1]
    for i, lines_of_model in enumerate(models):
      if len(models) > 1:
        lines.append("MODEL     %4d" % (i + 1))
      lines.append(lines_of_model)
      if len(models) > 1:
        lines.append("ENDMDL")
    model = _model("\n".join(lines) + "\nEND\n")
    assert len(model.get_hierarchy().models()) == len(models)
    contents = vi._inspect_model(model)
    return model, contents, (
      contents["residue_count"], contents["waters"],
      [(d["name"], d["chain"], d["resid"]) for d in contents["ions"]],
      [(d["name"], d["chain"], d["resid"], d["n_atoms"])
       for d in contents["ligands"]])

  # One model: two strands of seven residues, a water, a zinc, the ring
  model, contents_of_one, found = summary(one())
  assert found == (14, 1, [("ZN", "L", 301)], ring), found
  # The same model two and three times: the same summary
  for n_models in (2, 3):
    model, contents, found = summary(*[one()] * n_models)
    assert contents == contents_of_one, (n_models, contents)
  # A residue that is not a standard one, of three atoms in ATOM
  # records, is counted as a residue: once for two models as well
  small = _ring_lines(NUCLEOTIDE_CENTER, hetatm=False, chain="A")[:3]
  for n_models in (1, 2):
    model, contents, found = summary(*[one(more=small)] * n_models)
    assert found == (15, 1, [("ZN", "L", 301)], ring), (n_models, found)
  # Models that differ: the counts and ions are those of the first
  full = one(waters=(8, 9))
  less = one(waters=(), with_zinc=False, chains="A")
  model, contents, found = summary(full, less)
  assert found == (14, 2, [("ZN", "L", 301)], ring), found
  model, contents, found = summary(less, full)
  assert found == (7, 0, [], ring), found
  model, contents, found = summary(less, full, full)
  assert found == (7, 0, [], ring), found
  # A ligand of a later model only is listed, as in the RSCC list;
  # so is its chain
  mtz = _write_ligand_mtz(_model(whole), with_map_coefficients=True)
  no_chain_l = one(with_ring=False, with_zinc=False)
  for models, ions in (((no_chain_l, one()), []),
                       ((one(), no_chain_l), [("ZN", "L", 301)])):
    model, contents, found = summary(*models)
    assert found == (14, 1, ions, ring), found
    assert contents["chains"] == ["A", "B", "L"], contents
    result = _silent(vi._validate_data_model_inner, model, mtz, mtz)
    rscc = [(e["name"], e["chain"], e["resid"])
            for e in result["ligand_rscc"]]
    assert rscc == [("BNZ", "L", 201)], rscc


def _alt(line, altloc):
  """This atom line with the alternate-location letter."""
  return line[:16] + altloc + line[17:]


def _lines_of(chain, numbers=None):
  """The atom lines of this chain of _ligand_text (strands A and B of
  seven residues, the ring as chain L); of these residue numbers
  only, if given."""
  return [line for line in _ligand_text(RING_CENTER).splitlines()
          if line.startswith(("ATOM", "HETATM")) and line[21] == chain
          and (numbers is None or int(line[22:26]) in numbers)]


def _file_text(*models):
  """PDB text of these models (each a list of lines), with MODEL
  records if there is more than one."""
  lines = [CRYST1_P1]
  for i, lines_of_model in enumerate(models):
    if len(models) > 1:
      lines.append("MODEL     %4d" % (i + 1))
    lines.extend(lines_of_model)
    if len(models) > 1:
      lines.append("ENDMDL")
  return "\n".join(lines) + "\nEND\n"


def _run_validation_on(text):
  """What run_validation gives for a model file of this text."""
  import shutil
  import tempfile
  folder = tempfile.mkdtemp()
  try:
    path = os.path.join(folder, "model.pdb")
    with open(path, "w", encoding="utf-8") as f:
      f.write(text)
    result = _silent(vi.run_validation, path)
  finally:
    shutil.rmtree(folder)
  assert result is not None, "run_validation gave no result"
  return result


def test_a_residue_group_is_counted_once():
  """A residue, a water or an ion written with alternate conformers
  is one residue, one water or one ion in the model summary.  An ion
  site that holds two different ions is listed under each name, and
  two ions with the same number and different insertion codes are
  two ions."""
  strand_b = _lines_of("B")
  ring = _lines_of("L")
  gly = _lines_of("A", (1,))
  asn = _lines_of("A", (2,))
  asn_3 = _lines_of("A", (3,))
  main_chain = [line for line in asn
                if line[12:16].strip() in ("N", "CA", "C", "O")]
  side_chain = [line for line in asn if line not in main_chain]
  asp_3 = [line[:17] + "ASP" + line[20:] for line in asn_3
           if line[12:16].strip() != "ND2"]

  def both(lines):
    return [_alt(line, "A") for line in lines] + [
      _alt(line, "B") for line in lines]

  def summary(lines, n_models=1):
    contents = vi._inspect_model(
      _model(_file_text(*[lines] * n_models)))
    return (contents["residue_count"], contents["waters"],
            [(d["name"], d["chain"], d["resid"])
             for d in contents["ions"]])

  # Two strands of seven residues and the ring
  plain = _lines_of("A") + strand_b + ring
  assert summary(plain) == (14, 0, []), summary(plain)
  strands = {
    "all of GLY 1 in two conformers":
      both(gly) + _lines_of("A", range(2, 8)),
    "the side chain of ASN 2 in two conformers":
      gly + main_chain + both(side_chain)
      + _lines_of("A", range(3, 8)),
    "residue 3 is ASN in one conformer and ASP in the other":
      gly + asn + [_alt(line, "A") for line in asn_3]
      + [_alt(line, "B") for line in asp_3]
      + _lines_of("A", range(4, 8)),
  }
  for what in sorted(strands):
    for n_models in (1, 2):
      found = summary(strands[what] + strand_b + ring, n_models)
      assert found == (14, 0, []), (what, n_models, found)

  # Waters: one with two conformers and one without are two waters
  water_8 = _water_line(8, *WATERS[8])
  water_9 = _water_line(9, *WATERS[9])
  found = summary(plain + both([water_8]) + [water_9])
  assert found == (14, 2, []), found

  # Ions
  zinc = ("HETATM  300 ZN    ZN L 301      10.000  15.000  14.000"
          "  0.50 20.00          ZN")
  zinc_2 = ("HETATM  301 ZN    ZN L 301      10.300  15.000  14.000"
            "  0.50 20.00          ZN")
  magnesium = ("HETATM  301 MG    MG L 301      10.300  15.000  14.000"
               "  0.50 20.00          MG")
  found = summary(plain + [_alt(zinc, "A"), _alt(zinc_2, "B")])
  assert found == (14, 0, [("ZN", "L", 301)]), found
  found = summary(plain + [_alt(zinc, "A"), _alt(magnesium, "B")])
  assert found == (14, 0, [("ZN", "L", 301), ("MG", "L", 301)]), found
  with_code = zinc_2[:26] + "A" + zinc_2[27:]
  found = summary(plain + [zinc, with_code])
  assert found == (14, 0, [("ZN", "L", 301), ("ZN", "L", 301)]), found
  # A site that is a water in one conformer and a sodium in the other
  # is one water and one ion
  sodium = ("HETATM   68 NA    NA A   8    %8.3f%8.3f%8.3f  0.50 22.62"
            "          NA" % WATERS[8][:3])
  found = summary(plain + [_alt(water_8, "A"), _alt(sodium, "B")])
  assert found == (14, 1, [("NA", "A", 8)]), found

  # As run_validation gives it for a file, and as the structure model
  # and the validation history take it
  from agent.structure_model import StructureModel
  from agent.validation_history import ValidationHistory
  lines = (strands["all of GLY 1 in two conformers"] + strand_b + ring
           + both([water_8]) + [_alt(zinc, "A"), _alt(zinc_2, "B")])
  result = _run_validation_on(_file_text(lines))
  contents = result["model_contents"]
  assert contents["residue_count"] == 14, contents
  assert contents["waters"] == 1, contents
  assert len(contents["ions"]) == 1, contents
  sm = StructureModel()
  sm.update_from_validation(
    result, {}, cycle_number=1, program_name="phenix.refine")
  assert sm.model_state["waters"] == 1, sm.model_state["waters"]
  assert len(sm.model_state["ions"]) == 1, sm.model_state["ions"]
  history = ValidationHistory()
  history.record(1, "phenix.refine", result, {})
  for metric, expected in (("residue_count", 14), ("water_count", 1)):
    found = history.get_metric_series(metric)
    assert found == [(1, expected)], (metric, found)


def test_chain_completeness_has_one_entry_per_chain():
  """The chain list has one entry for each chain ID, from the first
  model: a file with several models does not list a chain once per
  model, and a chain written in two segments is one chain, with the
  residues between the segments as a gap."""
  strand_a = _lines_of("A")
  strand_b = _lines_of("B")
  ring = _lines_of("L")

  def chains(*models):
    result = vi._chain_completeness(_model(_file_text(*models)))
    return [(d["chain_id"], d["residues_built"],
             d["residues_expected"], d["completeness_fraction"],
             d["gaps"]) for d in result]

  whole = [("A", 7, 7, 1.0, []), ("B", 7, 7, 1.0, [])]
  both = strand_a + ["TER"] + strand_b + ring
  assert chains(both) == whole, chains(both)
  # The same model two and three times: the same list
  for n_models in (2, 3):
    found = chains(*[both] * n_models)
    assert found == whole, (n_models, found)
  # Models that differ: the chains are those of the first
  only_a = strand_a + ring
  assert chains(only_a, both) == whole[:1], chains(only_a, both)
  assert chains(both, only_a) == whole, chains(both, only_a)
  # Waters written under the ID of chain A after the other chains add
  # no entry and change none; the ring's chain L, which has no
  # residue, has no entry in any of these lists
  found = chains(both + ["TER", _water_line(8, *WATERS[8])])
  assert found == whole, found
  # A residue in two conformers is one residue built
  split = ([_alt(line, "A") for line in _lines_of("A", (1,))]
           + [_alt(line, "B") for line in _lines_of("A", (1,))]
           + _lines_of("A", range(2, 8)))
  found = chains(split + ["TER"] + strand_b)
  assert found == whole, found
  # Chain A as residues 1-3, then chain B, then residues 5-7 of A
  segments = (_lines_of("A", (1, 2, 3)) + ["TER"] + strand_b + ["TER"]
              + _lines_of("A", (5, 6, 7)) + ring)
  one_chain_a = [("A", 6, 7, 0.857, [{"start": 4, "end": 4}]),
                 ("B", 7, 7, 1.0, [])]
  for models in ((segments,), (segments, both)):
    found = chains(*models)
    assert found == one_chain_a, (len(models), found)

  # As run_validation gives it for a file, and as the structure model
  # takes it
  from agent.structure_model import StructureModel
  result = _run_validation_on(_file_text(segments, both))
  found = [(d["chain_id"], d["residues_built"], d["gaps"])
           for d in result["chain_completeness"]]
  assert found == [(c[0], c[1], c[4]) for c in one_chain_a], found
  sm = StructureModel()
  sm.update_from_validation(
    result, {}, cycle_number=1, program_name="phenix.refine")
  built = dict((ch["chain_id"], ch.get("residues_built"))
               for ch in sm.model_state["chains"])
  assert built.get("A") == 6 and built.get("B") == 7, built


def test_no_completeness_where_residue_numbers_repeat():
  """A chain ID whose residue numbers repeat (two segments that
  overlap, or the same numbers twice) has no completeness fraction:
  it cannot be more than 1, and which residues are the same one is
  not known.  The residues built are reported as they are, with the
  reason.  A residue with an insertion code is a residue of its own:
  one more than the numbers say where another residue has its
  number, and the one residue of its number where none has.  The
  structure model does not keep an earlier fraction and prints no
  percentage."""
  strand_b = _lines_of("B")
  ring = _lines_of("L")

  def renumbered(lines, by, code=" "):
    return [line[:22] + "%4d" % (int(line[22:26]) + by) + code
            + line[27:] for line in lines]

  def chain_a(lines, sequence_path=None):
    result = vi._chain_completeness(
      _model(_file_text(lines)), sequence_path)
    entry = [d for d in result if d["chain_id"] == "A"][0]
    assert [d["chain_id"] for d in result] == ["A", "B"], result
    return (entry["residues_built"], entry["residues_expected"],
            entry["completeness_fraction"], entry["gaps"],
            entry.get("completeness_note"))

  def two_segments(second):
    return (_lines_of("A", (1, 2, 3)) + ["TER"] + strand_b + ["TER"]
            + second + ring)

  repeat = "residue numbers repeat (6 residues, %d distinct numbers)"
  # 1-3 and 5-7: a gap, and a fraction
  found = chain_a(two_segments(_lines_of("A", (5, 6, 7))))
  assert found == (6, 7, 0.857, [{"start": 4, "end": 4}], None), found
  # 1-3 and 3-5: the segments overlap
  found = chain_a(two_segments(renumbered(_lines_of("A", (5, 6, 7)), -2)))
  assert found == (6, 5, None, [], repeat % 5), found
  # 1-3 and 1-3: the same numbers twice
  found = chain_a(two_segments(renumbered(_lines_of("A", (5, 6, 7)), -4)))
  assert found == (6, 3, None, [], repeat % 3), found
  # ... also in one segment
  found = chain_a(_lines_of("A", (1, 2, 3))
                  + renumbered(_lines_of("A", (5, 6, 7)), -4)
                  + ["TER"] + strand_b + ring)
  assert found[:3] == (6, 3, None) and found[4] == repeat % 3, found
  # 1, 2, 3, 3A, 4, 5, 6: seven residues, all there (it was 7 of 6)
  inserted = (_lines_of("A", (1, 2, 3))
              + renumbered(_lines_of("A", (4,)), -1, "A")
              + renumbered(_lines_of("A", (5, 6, 7)), -1)
              + ["TER"] + strand_b + ring)
  found = chain_a(inserted)
  assert found == (7, 7, 1.0, [], None), found
  # ... and 3A in a second segment is no repeat of 3
  found = chain_a(two_segments(
    renumbered(_lines_of("A", (5,)), -2, "A") + _lines_of("A", (6, 7))))
  assert found == (6, 8, 0.75, [{"start": 4, "end": 5}], None), found
  # 1A, 2 ... 7: the only residue of number 1 has an insertion
  # code; seven residues, all there (not seven of eight)
  first_coded = (renumbered(_lines_of("A", (1,)), 0, "A")
                 + _lines_of("A", range(2, 8)) + ["TER"] + strand_b + ring)
  found = chain_a(first_coded)
  assert found == (7, 7, 1.0, [], None), found
  # ... also within the chain (1, 2, 3A, 4 ... 7)
  found = chain_a(_lines_of("A", (1, 2))
                  + renumbered(_lines_of("A", (3,)), 0, "A")
                  + _lines_of("A", (4, 5, 6, 7)) + ["TER"] + strand_b + ring)
  assert found == (7, 7, 1.0, [], None), found
  # 1, 2, 3A, 3B, 4, 5, 6: two residues of number 3, neither without
  # a code: one more than the range has numbers for, not two more
  found = chain_a(_lines_of("A", (1, 2))
                  + renumbered(_lines_of("A", (3,)), 0, "A")
                  + renumbered(_lines_of("A", (4,)), -1, "B")
                  + renumbered(_lines_of("A", (5, 6, 7)), -1)
                  + ["TER"] + strand_b + ring)
  assert found == (7, 7, 1.0, [], None), found
  # A residue in two conformers is one residue, and no repeat
  split = ([_alt(line, "A") for line in _lines_of("A", (1,))]
           + [_alt(line, "B") for line in _lines_of("A", (1,))]
           + _lines_of("A", range(2, 8)) + ["TER"] + strand_b + ring)
  assert chain_a(split) == (7, 7, 1.0, [], None), chain_a(split)

  # With the length of the sequence (a stand-in gives it here)
  import shutil, tempfile
  folder = tempfile.mkdtemp(prefix="tst_completeness_")
  real = vi._expected_lengths_from_sequence

  def stand_in(lengths):
    vi._expected_lengths_from_sequence = (
      lambda hierarchy, sequence_path: lengths)
  try:
    path = os.path.join(folder, "seq.fa")
    with open(path, "w", encoding="utf-8") as f:
      f.write(">chain A\nGGGGGGGGGG\n")
    whole = _lines_of("A") + ["TER"] + strand_b + ring
    stand_in({"A": 10})
    found = chain_a(whole, path)
    assert found == (7, 10, 0.7, [], None), found
    # numbers that repeat are not counted against the sequence
    found = chain_a(two_segments(
      renumbered(_lines_of("A", (5, 6, 7)), -4)), path)
    assert found == (6, 10, None, [], repeat % 3), found
    # ... nor are residues with an insertion code that repeat
    # (1A, 2A, 3A twice)
    found = chain_a(
      renumbered(_lines_of("A", (1, 2, 3)), 0, "A") + ["TER"]
      + strand_b + ["TER"]
      + renumbered(_lines_of("A", (5, 6, 7)), -4, "A") + ring, path)
    assert found == (6, 10, None, [], repeat % 3), found
    # more residues than the sequence has: no fraction (it was 1.4)
    stand_in({"A": 5})
    found = chain_a(whole, path)
    assert found == (7, 5, None, [], "more residues than expected "
                     "(7 built, 5 expected)"), found
    # as many as it has
    stand_in({"A": 7})
    assert chain_a(whole, path) == (7, 7, 1.0, [], None)
    # the length of the sequence is what is expected whatever the
    # numbering: nothing is added to it for an insertion code
    assert chain_a(inserted, path) == (7, 7, 1.0, [], None)
    assert chain_a(first_coded, path) == (7, 7, 1.0, [], None)
    stand_in({"A": 10})
    assert chain_a(inserted, path) == (7, 10, 0.7, [], None)
    # a sequence of no residues: no fraction, with the reason
    stand_in({"A": 0})
    found = chain_a(whole, path)
    assert found == (7, 0, None, [], "more residues than expected "
                     "(7 built, 0 expected)"), found
  finally:
    vi._expected_lengths_from_sequence = real
    shutil.rmtree(folder, ignore_errors=True)

  # As run_validation gives it for a file, and as the structure model
  # takes and prints it: after a model with a fraction, one without
  from agent.structure_model import StructureModel
  good = _run_validation_on(_file_text(
    _lines_of("A") + ["TER"] + strand_b + ring))
  twice = _run_validation_on(_file_text(two_segments(
    renumbered(_lines_of("A", (5, 6, 7)), -4))))
  entry = twice["chain_completeness"][0]
  assert (entry["chain_id"], entry["residues_built"],
          entry["completeness_fraction"]) == ("A", 6, None), entry
  sm = StructureModel()
  sm.update_from_validation(
    good, {}, cycle_number=1, program_name="phenix.refine")
  chain = [ch for ch in sm.model_state["chains"]
           if ch["chain_id"] == "A"][0]
  assert chain["completeness"] == 1.0, chain
  assert "completeness_note" not in chain, chain
  def percentage_of_chain_a_is_shown():
    assert "(A: 100%, B: 100%, " in sm.get_summary("brief"), (
      sm.get_summary("brief"))
    assert "Chains: A: 100% complete, B: 100% complete, " in (
      sm.get_summary("normal")), sm.get_summary("normal")
    assert "Chain A: residues 7/7 (100% complete)" in (
      sm.get_summary("detailed")), sm.get_summary("detailed")
    assert "    A: 100% complete" in generate_final_report(sm, None)
  from knowledge.explanation_prompts import generate_final_report
  percentage_of_chain_a_is_shown()
  sm.update_from_validation(
    twice, {}, cycle_number=2, program_name="phenix.refine")
  chain = [ch for ch in sm.model_state["chains"]
           if ch["chain_id"] == "A"][0]
  assert chain["completeness"] is None, chain
  assert chain["residues_built"] == 6, chain
  assert chain["completeness_note"] == repeat % 3, chain
  for level in ("brief", "normal", "detailed"):
    text = sm.get_summary(level)
    # chain B still has its percentage; chain A has none: not that
    # of the model before, not 200%, not 0%
    assert "100%" in text, (level, text)
    for wrong in ("200%", " 0%", "A: 100%"):
      assert wrong not in text, (level, wrong, text)
  # (in the two short summaries chain A stands by its name alone)
  assert "(A, B: 100%, " in sm.get_summary("brief"), (
    sm.get_summary("brief"))
  assert "Chains: A, B: 100% complete, " in sm.get_summary("normal"), (
    sm.get_summary("normal"))
  detailed = sm.get_summary("detailed")
  assert "Chain A: residues 6/3 (completeness not given: %s)" % (
    repeat % 3) in detailed, detailed
  # (no percentage anywhere on chain A's line)
  line_a = [line for line in detailed.split("\n")
            if "Chain A:" in line]
  assert len(line_a) == 1 and "%" not in line_a[0], line_a
  # the final report: a percentage for chain B and none for chain A
  report = generate_final_report(sm, None)
  assert "    B: 100% complete" in report, report
  assert "    A:" not in report and "200%" not in report, report
  # a list with no fraction and no reason leaves the reason, and
  # the missing fraction, as they are
  sm.update_chain_completeness([
    {"chain_id": "A", "completeness_fraction": None}])
  assert chain["completeness"] is None, chain
  assert chain["completeness_note"] == repeat % 3, chain
  assert sm.get_summary("detailed") == detailed
  # ... and it comes back with the next model that has one
  sm.update_from_validation(
    good, {}, cycle_number=3, program_name="phenix.refine")
  chain = [ch for ch in sm.model_state["chains"]
           if ch["chain_id"] == "A"][0]
  assert chain["completeness"] == 1.0, chain
  assert "completeness_note" not in chain, chain
  percentage_of_chain_a_is_shown()
  # a list with no fraction and no reason changes nothing (as it
  # was)
  sm.update_chain_completeness([
    {"chain_id": "A", "completeness_fraction": None}])
  assert chain["completeness"] == 1.0, chain
  # a chain that comes new with a reason has it; one with a fraction
  # has none
  sm.update_chain_completeness([
    {"chain_id": "X", "residues_built": 6, "residues_expected": 3,
     "completeness_fraction": None, "completeness_note": repeat % 3},
    {"chain_id": "Y", "residues_built": 6, "residues_expected": 6,
     "completeness_fraction": 1.0, "completeness_note": None}])
  new = dict((ch["chain_id"], ch) for ch in sm.model_state["chains"])
  assert new["X"]["completeness"] is None, new["X"]
  assert new["X"]["completeness_note"] == repeat % 3, new["X"]
  assert new["Y"]["completeness"] == 1.0, new["Y"]
  assert "completeness_note" not in new["Y"], new["Y"]
  # the structure model read back from what it saves is the same
  sm.update_from_validation(
    twice, {}, cycle_number=4, program_name="phenix.refine")
  again = StructureModel.from_dict(sm.to_dict())
  assert again.get_summary("detailed") == sm.get_summary("detailed")
  assert generate_final_report(again, None) == generate_final_report(
    sm, None)


def test_results_reach_report_and_structure_model():
  from agent.format_validation import format_validation_report
  from agent.structure_model import StructureModel

  # Ligand displaced by 3 A; the model also lacks the
  # ring where the data have it.  Chain B has higher
  # B-factors in the data than in the model, so that
  # the protein CC values differ and there is a Z-score.
  truth = _model(_ligand_text(
    RING_CENTER, b_add_chain_b=10.0,
  ))
  displaced = _model(_ligand_text(RING_CENTER_DISPLACED))
  fc_truth = truth.get_xray_structure().structure_factors(
    d_min=D_MIN
  ).f_calc()
  fc_model = fc_truth.structure_factors_from_scatterers(
    displaced.get_xray_structure()
  ).f_calc()
  dataset = fc_truth.as_mtz_dataset(column_root_label="FWT")
  dataset.add_miller_array(
    fc_truth.customized_copy(
      data=fc_truth.data() - fc_model.data()
    ),
    column_root_label="FOFCWT",
  )
  dataset.mtz_object().write(MTZ_NAME)

  validation_result = {
    "model_contents": vi._inspect_model(displaced),
    "data_model": vi._validate_data_model(
      displaced, MTZ_NAME, MTZ_NAME
    ),
    "diff_peaks": vi._find_diff_peaks(displaced, MTZ_NAME),
  }
  rscc = _only_ligand(
    validation_result["data_model"], "displaced ligand"
  )
  assert rscc["rscc_z"] is not None, rscc
  peaks = validation_result["diff_peaks"]
  assert peaks["positive"] and peaks["negative"], (
    "expected positive and negative peaks: %r" % (peaks,)
  )

  # The text given to the thinking agent
  report = format_validation_report(
    validation_result, max_chars=5000,
  )
  expected = "BNZ (L/201): RSCC=%.2f, B=21" % rscc["rscc"]
  assert expected in report, (
    "%r not in report:\n%s" % (expected, report)
  )
  expected = "Diff peaks (+): %.1f-sigma near %s" % (
    peaks["positive"][0]["height"],
    peaks["positive"][0]["near_residue"],
  )
  assert expected in report, (
    "%r not in report:\n%s" % (expected, report)
  )
  expected = "Diff peaks (-): %.1f-sigma on L/BNZ201" % (
    -peaks["negative"][0]["height"]
  )
  assert expected in report, (
    "%r not in report:\n%s" % (expected, report)
  )

  # The structure model
  sm = StructureModel()
  sm.update_from_validation(
    validation_result, {}, cycle_number=1,
    program_name="phenix.refine",
  )
  ligands = sm.model_state["ligands"]
  assert len(ligands) == 1 and \
      ligands[0]["rscc"] == rscc["rscc"] and \
      ligands[0]["z_rscc"] == rscc["rscc_z"] and \
      ligands[0]["b_mean"] == 21.0 and \
      ligands[0]["occupancy"] == 0.8, (
    "structure model ligands %r, inspector %r"
    % (ligands, rscc)
  )
  assert sm.get_metric("ligand_rscc") == rscc["rscc"], (
    "metric ligand_rscc %r, inspector %r"
    % (sm.get_metric("ligand_rscc"), rscc["rscc"])
  )
  assert sm.get_metric("ligand_z_rscc") == rscc["rscc_z"], (
    "metric ligand_z_rscc %r, inspector %r"
    % (sm.get_metric("ligand_z_rscc"), rscc["rscc_z"])
  )
  assert sm.get_metric("positive_peak_count") \
      == len(peaks["positive"]), (
    "metric positive_peak_count %r, inspector %d"
    % (sm.get_metric("positive_peak_count"),
       len(peaks["positive"]))
  )
  problem_types = [
    p.get("type") for p in sm.model_state["problems"]
  ]
  for expected in ("poor_ligand_fit", "unmodeled_density",
                   "misplaced_atoms"):
    assert expected in problem_types, (
      "problem %r not detected: %r"
      % (expected, sm.model_state["problems"])
    )


# ── Entry point ──────────────────────────────────────

if __name__ == "__main__":
  run_all_tests()
