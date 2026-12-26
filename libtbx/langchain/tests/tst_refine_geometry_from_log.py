"""
Tests that the bond and angle RMSD read from a phenix.refine log are
those of the refined model.

The patterns for the two values (knowledge/programs.yaml, phenix.refine,
log_parsing) used to take the first line of a log with "bond" (or
"angle"), a colon and a number.  In a log of phenix.refine that is, for a
model with atoms missing, "Unresolved non-hydrogen bonds: 25": a count.
Otherwise it is "Bond : 0.015 ...", the model before refinement.  The
report then said "Bonds Rmsd: 25.00", and a good model was described as
badly distorted.

The values are read from the bonds and angles columns of the last row of
the log's table of refinement steps.

The fixtures are parts of the logs of two real phenix.refine runs; no
program is run and no file is opened.

Run with: python tests/tst_refine_geometry_from_log.py
"""

import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


# Parts of two logs of real phenix.refine runs (a seven-residue peptide;
# "..." marks lines left out).  Each has, before the result, numbers that
# were once read as the result:
#   - "Unresolved non-hydrogen bonds: 25" / "angles: 33": counts of
#     restraints that atoms are missing for (second log only);
#   - "Bond : 0.015 ..." / "Angle : 1.354 ...": the model before refinement;
#   - "Bond RMSD: 0.0200" / "Angle RMSD: 2.5000": targets of the weight
#     search.
# The values of the refined model are in the last row ("end:") of the table
# of refinement steps.

REFINE_LOG_COMPLETE_MODEL = """
        Number of residues, atoms: 7, 59
          Classifications: {'peptide': 7}
          Modifications used: {'COO': 1}
          Link IDs: {'TRANS': 6}
    Chain: "A"
      Number of atoms: 7
      Number of conformers: 1
      Conformer: ""
...
  Geometry Restraints Library: GeoStd + Monomer Library + CDL v1.2
  Deviations from Ideal Values - rmsd, rmsZ for bonds and angles.
    Bond      :  0.015   0.056     59  Z= 0.930
    Angle     :  1.354   4.692     79  Z= 0.826
    Chirality :  0.079   0.118      6
    Planarity :  0.006   0.012     13
...
Weight selection criteria:
  R_free deviation:  0.0000
  R_free-R_work gap: 5.0000
  Bond RMSD:         0.0200
  Angle RMSD:        2.5000

 R-FACTORS             RMSD           CLASH  RAMA  ROTA CBET WEIGHT
 work   free   delta   bonds   angl
 0.1823 0.1793 -0.0030  0.005   0.7    0.0   0.0   0.0    0   3.544
...
================= overall refinement statistics: step by step =================

****************** REFINEMENT STATISTICS STEP BY STEP ******************
leading digit, like 1_, means number of macro-cycle
0    : statistics at the very beginning when nothing is done yet
1_bss: bulk solvent correction and/or (anisotropic) scaling
1_xyz: refinement of coordinates
1_adp: refinement of ADPs (Atomic Displacement Parameters)
1_occ: refinement of occupancies
------------------------------------------------------------------------
 stage r-work r-free bonds angles b_min b_max b_ave n_water shift
      0    : 0.2095 0.1846 0.015  1.354   8.9  43.5  14.7   7      0.000
      1_bss: 0.1764 0.1421 0.015  1.354   8.9  43.5  14.7   7      0.000
1_settarget: 0.1764 0.1421 0.015  1.354   8.9  43.5  14.7   7      0.000
      1_nqh: 0.1764 0.1421 0.015  1.354   8.9  43.5  14.7   7      0.000
  1_realsrl: 0.1764 0.1421 0.015  1.354   8.9  43.5  14.7   7      0.000
   1_weight: 0.1764 0.1421 0.015  1.354   8.9  43.5  14.7   7      0.000
   1_xyzrec: 0.1823 0.1793 0.005  0.687   8.9  43.5  14.7   7      0.075
 1_realsrl2: 0.1823 0.1793 0.005  0.687   8.9  43.5  14.7   7      0.075
      1_adp: 0.1784 0.1916 0.005  0.687  10.4  38.5  15.1   7      0.075
      2_bss: 0.1742 0.1972 0.005  0.687  10.4  38.5  15.1   7      0.075
2_settarget: 0.1742 0.1972 0.005  0.687  10.4  38.5  15.1   7      0.075
2_updatecdl: 0.1742 0.1972 0.005  0.706  10.4  38.5  15.1   7      0.075
      2_nqh: 0.1742 0.1972 0.005  0.706  10.4  38.5  15.1   7      0.075
  2_realsrl: 0.1742 0.1972 0.005  0.706  10.4  38.5  15.1   7      0.075
   2_weight: 0.1742 0.1972 0.005  0.706  10.4  38.5  15.1   7      0.075
   2_xyzrec: 0.1736 0.2031 0.004  0.682  10.4  38.5  15.1   7      0.094
 2_realsrl2: 0.1736 0.2031 0.004  0.682  10.4  38.5  15.1   7      0.094
      2_adp: 0.1715 0.2007 0.004  0.682   9.9  35.3  15.3   7      0.094
        end: 0.1723 0.2011 0.004  0.682   9.9  35.3  15.3   7      0.094
"""

REFINE_LOG_SIDE_CHAINS_MISSING = """
        Number of residues, atoms: 7, 35
          Classifications: {'peptide': 7}
          Modifications used: {'COO': 1}
          Incomplete info: {'truncation_to_alanine': 5}
          Link IDs: {'TRANS': 6}
          Unresolved non-hydrogen bonds: 25
          Unresolved non-hydrogen angles: 33
          Unresolved non-hydrogen dihedrals: 20
...
  Geometry Restraints Library: GeoStd + Monomer Library + CDL v1.2
  Deviations from Ideal Values - rmsd, rmsZ for bonds and angles.
    Bond      :  0.016   0.056     34  Z= 1.086
    Angle     :  1.645   4.692     46  Z= 1.005
    Chirality :  0.079   0.118      6
    Planarity :  0.006   0.011      7
...
Weight selection criteria:
  R_free deviation:  0.0000
  R_free-R_work gap: 5.0000
  Bond RMSD:         0.0200
  Angle RMSD:        2.5000

 R-FACTORS             RMSD           CLASH  RAMA  ROTA CBET WEIGHT
 work   free   delta   bonds   angl
 0.4375 0.4169 -0.0206  0.005   1.0    0.0   0.0   0.0    0   4.818
...
================= overall refinement statistics: step by step =================

****************** REFINEMENT STATISTICS STEP BY STEP ******************
leading digit, like 1_, means number of macro-cycle
0    : statistics at the very beginning when nothing is done yet
1_bss: bulk solvent correction and/or (anisotropic) scaling
1_xyz: refinement of coordinates
1_adp: refinement of ADPs (Atomic Displacement Parameters)
1_occ: refinement of occupancies
------------------------------------------------------------------------
 stage r-work r-free bonds angles b_min b_max b_ave n_water shift
      0    : 0.5034 0.4361 0.016  1.645   8.9  43.5  15.5   7      0.000
      1_bss: 0.4522 0.4090 0.016  1.645   8.7  43.4  15.4   7      0.000
1_settarget: 0.4522 0.4090 0.016  1.645   8.7  43.4  15.4   7      0.000
      1_nqh: 0.4522 0.4090 0.016  1.645   8.7  43.4  15.4   7      0.000
  1_realsrl: 0.4522 0.4090 0.016  1.645   8.7  43.4  15.4   7      0.000
   1_weight: 0.4522 0.4090 0.016  1.645   8.7  43.4  15.4   7      0.000
   1_xyzrec: 0.4375 0.4169 0.005  1.024   8.7  43.4  15.4   7      0.158
 1_realsrl2: 0.4375 0.4169 0.005  1.024   8.7  43.4  15.4   7      0.158
      1_adp: 0.4204 0.4018 0.005  1.024   8.4  43.8  16.6   7      0.158
      2_bss: 0.4239 0.4286 0.005  1.024   8.2  43.6  16.4   7      0.158
2_settarget: 0.4239 0.4286 0.005  1.024   8.2  43.6  16.4   7      0.158
2_updatecdl: 0.4239 0.4286 0.005  1.038   8.2  43.6  16.4   7      0.158
      2_nqh: 0.4239 0.4286 0.005  1.038   8.2  43.6  16.4   7      0.158
  2_realsrl: 0.4239 0.4286 0.005  1.038   8.2  43.6  16.4   7      0.158
   2_weight: 0.4239 0.4286 0.005  1.038   8.2  43.6  16.4   7      0.158
   2_xyzrec: 0.4228 0.4196 0.005  0.926   8.2  43.6  16.4   7      0.213
 2_realsrl2: 0.4228 0.4196 0.005  0.926   8.2  43.6  16.4   7      0.213
      2_adp: 0.4209 0.4210 0.005  0.926  11.0  42.2  17.7   7      0.213
        end: 0.4107 0.4143 0.005  0.926   9.0  40.1  15.6   7      0.213
"""

# (log, bonds and angles of the row "end:", of the row before "1_adp:" of
# the first macro-cycle)
REFINE_LOGS = (
  (REFINE_LOG_COMPLETE_MODEL, (0.004, 0.682), (0.005, 0.687)),
  (REFINE_LOG_SIDE_CHAINS_MISSING, (0.005, 0.926), (0.005, 1.024)),
)


def _geometry(text, program="phenix.refine"):
  from knowledge.metric_patterns import extract_metrics_for_program
  metrics = extract_metrics_for_program(text, program)
  return metrics.get("bonds_rmsd"), metrics.get("angles_rmsd")


def _second_reader(text, program="phenix.refine"):
  from knowledge.yaml_loader import extract_metric_from_log
  return (extract_metric_from_log(text, "bonds_rmsd", program),
          extract_metric_from_log(text, "angles_rmsd", program))


def test_refine_geometry_is_the_refined_model():
  """Bond and angle RMSD of a phenix.refine log are those of the last
  row of its table of refinement steps: not a count of unresolved
  restraints, not the model before refinement, not a target."""
  for log_text, final, _ in REFINE_LOGS:
    assert "\n        end: " in log_text, "the fixture has its last row"
    assert _geometry(log_text) == final, (_geometry(log_text), final)
  # the numbers that were read before are in the fixtures
  assert "Unresolved non-hydrogen bonds: 25" in REFINE_LOGS[1][0]
  assert "Unresolved non-hydrogen angles: 33" in REFINE_LOGS[1][0]
  for log_text, _, _ in REFINE_LOGS:
    assert "  Bond RMSD:         0.0200" in log_text
    assert "    Bond      :  0.01" in log_text
  print("  test_refine_geometry_is_the_refined_model PASSED")


def test_refine_geometry_of_a_log_that_was_cut():
  """A log cut inside the table gives the last step it reached; a log
  cut before the table gives no value (and no count or target)."""
  for log_text, _, first_cycle in REFINE_LOGS:
    table = log_text.index(" stage r-work r-free bonds angles")
    cut = log_text[:log_text.index("      1_adp:", table)]
    assert "end:" not in cut
    assert _geometry(cut) == first_cycle, (_geometry(cut), first_cycle)
    # (also without the end of the last line, and with other line ends)
    assert _geometry(log_text.rstrip()) == _geometry(log_text)
    crlf = log_text.replace("\n", "\r\n")
    assert _geometry(crlf) == _geometry(log_text)
    assert _geometry(crlf.rstrip()) == _geometry(log_text)
    assert _second_reader(crlf) == _geometry(log_text)
    before_table = log_text[:table]
    assert "Bond RMSD:" in before_table
    assert _geometry(before_table) == (None, None), \
      _geometry(before_table)
    # the header of the table alone is no row
    header_only = log_text[:log_text.index("\n", table) + 1]
    assert _geometry(header_only) == (None, None)
  # A log cut inside a row: the row counts once its bonds and angles
  # are whole (the next column has begun); before that the row above
  # decides.  The two rows have different values.
  above = "      1_adp: 0.4204 0.4018 0.007  1.100   8.4  43.8  16.6   7\n"
  row = "        end: 0.4107 0.4143 0.005  0.926   9.0  40.1  15.6   7"
  for cut_at, expected in (
      ("0.926   9.0 ", (0.005, 0.926)),
      ("0.926   9.0", (0.007, 1.100)),
      ("0.926 ", (0.007, 1.100)),
      ("0.92", (0.007, 1.100)),
      ("0.005 ", (0.007, 1.100)),
      ("0.4143", (0.007, 1.100)),
      ("end:", (0.007, 1.100))):
    text = above + row[:row.index(cut_at) + len(cut_at)]
    assert _geometry(text) == expected, (cut_at, _geometry(text))
    assert _second_reader(text) == expected, (cut_at, "second reader")
  print("  test_refine_geometry_of_a_log_that_was_cut PASSED")


def test_refine_geometry_rows_of_the_table():
  """Each kind of row of the table is read, and nothing else is.  The
  rows are as mmtbx/refinement/print_statistics.py prints them:
  "<step>: %6.4f %6.4f %5.3f %6.3f %5.1f %5.1f %5.1f %3d <shift>"."""
  header = " stage r-work r-free bonds angles b_min b_max b_ave n_water shift"
  rows = (
    "      0    : 0.5034 0.4361 0.016  1.645   8.9  43.5  15.5   7   0.000",
    "      1_bss: 0.4522 0.4090 0.016  1.645   8.7  43.4  15.4   7   0.000",
    "1_settarget: 0.4522 0.4090 0.016  1.645   8.7  43.4  15.4   7   0.000",
    " 1_realsrl2: 0.4375 0.4169 0.005  1.024   8.7  43.4  15.4   7   0.158",
    "     12_adp: 0.4204 0.4018 0.007  1.100   8.4  43.8  16.6   7   0.158",
    "       bss: 0.4204 0.4018 0.007  1.101   8.4  43.8  16.6   7   0.158",
    "       squ: 0.4204 0.4018 0.007  1.102   8.4  43.8  16.6   7   0.158",
    # a badly distorted model, a negative B, R-factors over 1
    "      1_xyz: 1.0234 1.1000 1.234 25.678  -1.5 143.8  16.6 107   0.158",
    # each number can be wider than its column (%6.4f, %5.3f, %6.3f
    # give the least width)
    "      1_xyz: 0.4107 0.4143 12.345 25.678  -1.5 143.8  16.6 107  0.158",
    "      1_xyz: 0.4107 0.4143 12.345 0.926   9.0  40.1  15.6   7   0.213",
    "      1_xyz: 0.4107 0.4143 0.005 125.678 -11.5 143.8  16.6 107  0.158",
    "      1_xyz: 10.4107 0.4143 0.005  0.926   9.0  40.1  15.6   7  0.213",
    "      1_xyz: 0.4107 10.4143 0.005  0.926   9.0  40.1  15.6   7  0.213",
    "        end: 0.4107 0.4143 0.005  0.926   9.0  40.1  15.6   7   0.213",
  )
  for row in rows:
    words = row.split(":")[1].split()
    expected = (float(words[2]), float(words[3]))
    assert _geometry(header + "\n" + row + "\n") == expected, row
    assert _second_reader(header + "\n" + row + "\n") == expected, row
  # the last row decides, whatever its label
  assert _geometry("\n".join(rows[:5]) + "\n") == (0.007, 1.100)
  assert _geometry("\n".join(rows) + "\n") == (0.005, 0.926)
  # lines that are not rows of the table
  for line in (
      "0    : statistics at the very beginning when nothing is done",
      "1_bss: bulk solvent correction and/or (anisotropic) scaling",
      "          Unresolved non-hydrogen bonds: 25",
      "          Unresolved non-hydrogen angles: 33",
      "    Bond      :  0.016   0.056     34  Z= 1.086",
      "    Angle     :  1.645   4.692     46  Z= 1.005",
      "  Bond RMSD:         0.0200",
      "  Angle RMSD:        2.5000",
      " 0.4375 0.4169 -0.0206  0.005   1.0    0.0   0.0   0.0   4.818",
      "  Number of custom bonds: simple=0, symmetry=0",
      "  Bond restraints: 34",
      "  Bond angle restraints: 46",
      "   Overall:   11.04  42.17  17.66   3.79    42     0",
      "  end: 0.4107 0.4143",
      # a row is a whole line: a label, a colon, the numbers
      "  at the end: 0.4107 0.4143 0.005  0.926   9.0  40.1  15.6   7",
      "REMARK   3  end: 0.4107 0.4143 0.005  0.926   9.0  40.1  15.6   7",
      # the table of a model with no geometry (no bonds, angles)
      "        end: 0.4107 0.4143   9.0  40.1  15.6   7   0.213",
      # the agent's own report lines are not rows of the table
      "Bonds Rmsd: 0.0040",
      "Angles Rmsd: 0.6820",
      ):
    assert _geometry(line + "\n") == (None, None), line
  print("  test_refine_geometry_rows_of_the_table PASSED")


def test_refine_other_values_are_read_as_before():
  """The change is to the two geometry values only."""
  from knowledge.metric_patterns import extract_metrics_for_program
  metrics = extract_metrics_for_program(
    "Final R-work = 0.2150\nFinal R-free = 0.2580\n", "phenix.refine")
  assert metrics == {"r_work": 0.215, "r_free": 0.258}, metrics
  for log_text, final, _ in REFINE_LOGS:
    metrics = extract_metrics_for_program(log_text, "phenix.refine")
    assert sorted(metrics) == ["angles_rmsd", "bonds_rmsd"], metrics
  print("  test_refine_other_values_are_read_as_before PASSED")


def _made_up_patterns(text, extract, own_only, program="phenix.x",
                      own_pattern=r"X=(\d+)", entry=None, metric="m"):
  """yaml_loader.extract_metric_from_log with made-up patterns: X for
  the program (or the entry given), A and B for the metric in
  general."""
  from knowledge import yaml_loader
  saved = (yaml_loader.get_program_log_patterns,
           yaml_loader.get_metric_patterns)
  if entry is None:
    entry = {"pattern": own_pattern, "extract": extract, "type": "float"}
    if own_only is not None:
      entry["own_pattern_only"] = own_only
  yaml_loader.get_program_log_patterns = lambda name: {"m": entry}
  yaml_loader.get_metric_patterns = lambda name: [
    r"A=(\d+)", r"B=(\d+)"]
  try:
    return yaml_loader.extract_metric_from_log(text, metric, program)
  finally:
    (yaml_loader.get_program_log_patterns,
     yaml_loader.get_metric_patterns) = saved


def test_second_reader_program_pattern_decides():
  """An entry with own_pattern_only: true: where the program's own
  pattern matches, its matches alone are used; where it does not, the
  general patterns are pooled."""
  for text, first, last in (
      # the program's pattern matches: its first or last match
      ("X=5\nA=1\nB=2\n", 5.0, 5.0),
      ("A=1\nX=5\nX=6\nB=2\n", 5.0, 6.0),
      ("B=2\nA=1\nX=5\n", 5.0, 5.0),
      # it does not: the general patterns, pooled in their order
      ("A=1\nB=2\n", 1.0, 2.0),
      ("B=2\nA=1\nA=3\n", 1.0, 2.0),
      ("B=2\n", 2.0, 2.0),
      ("nothing\n", None, None)):
    assert _made_up_patterns(text, "first", True) == first, (text, "first")
    assert _made_up_patterns(text, "last", True) == last, (text, "last")
  # no program named: the general patterns only
  assert _made_up_patterns("X=5\nA=1\nB=2\n", "last", True,
                        program=None) == 1.0
  # an entry whose own pattern is empty: the general patterns, pooled
  for text, first, last in (("X=5\nA=7\n", 7.0, 7.0),
                            ("A=1\nB=2\nA=3\n", 1.0, 2.0),
                            ("X=5\n", None, None)):
    assert _made_up_patterns(text, "first", True, own_pattern="") == first
    assert _made_up_patterns(text, "last", True, own_pattern="") == last
  # the program has no entry for the metric: the general patterns
  assert _made_up_patterns("X=5\nA=1\nB=2\n", "first", True,
                        metric="other") == 1.0
  print("  test_second_reader_program_pattern_decides PASSED")


def test_second_reader_pools_for_every_other_entry():
  """Every entry without own_pattern_only: true is read as before the
  geometry fix: the matches of the program's pattern and of the
  general patterns are pooled in the order of the patterns."""
  for own_only in (None, False, "true", 1, "yes"):
    for text, first, last in (
        ("X=5\nA=1\nB=2\n", 5.0, 2.0),
        ("A=1\nX=5\nX=6\nB=2\n", 5.0, 2.0),
        ("B=2\nA=1\nX=5\n", 5.0, 2.0),
        ("X=5\nA=1\n", 5.0, 1.0),
        ("X=5\n", 5.0, 5.0),
        ("A=1\nB=2\n", 1.0, 2.0),
        ("nothing\n", None, None)):
      assert _made_up_patterns(text, "first", own_only) == first, (
        text, "first", own_only)
      assert _made_up_patterns(text, "last", own_only) == last, (
        text, "last", own_only)
  # an entry that is a pattern alone (no settings): pooled, the first
  for text, value in (("X=5\nA=1\nB=2\n", 5.0), ("A=1\nX=5\n", 5.0),
                      ("B=2\nA=1\n", 1.0), ("nothing\n", None)):
    assert _made_up_patterns(text, None, None,
                             entry=r"X=(\d+)") == value, text
  # the entries of programs.yaml that have it: the two of phenix.refine
  from knowledge.yaml_loader import (
    extract_metric_from_log, get_program_log_patterns, load_programs)
  have = sorted(
    (program, metric) for program in load_programs()
    for metric, entry in (get_program_log_patterns(program) or {}).items()
    if isinstance(entry, dict) and "own_pattern_only" in entry)
  assert have == [("phenix.refine", "angles_rmsd"),
                  ("phenix.refine", "bonds_rmsd")], have
  for metric in ("angles_rmsd", "bonds_rmsd"):
    assert get_program_log_patterns("phenix.refine")[metric][
      "own_pattern_only"] is True
  # the checker of the YAML files knows the field
  from agent import yaml_tools
  data, _ = yaml_tools.load_yaml_file(os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "knowledge", "programs.yaml"))
  unknown = [issue for issue in yaml_tools._validate_programs(data)
             if "unknown field" in str(issue) and "Log parsing" in
             str(issue)]
  assert unknown == [], unknown
  # AutoBuild's R-free: its own pattern reads "R-free = ", a general one
  # "RFREE"; the value of the general pattern is taken last, as before
  for log_text in ("Initial R-free = 0.4521\nFinal RFREE 0.2390\n",
                   "Initial R-free = 0.4521\nFinal R-free = 0.2390\n"):
    assert extract_metric_from_log(
      log_text, "r_free", "phenix.autobuild") == 0.2390, log_text
  # ... and the geometry of phenix.refine is still the last table row
  log_text = (
    "Unresolved non-hydrogen bonds: 25\n"
    "Unresolved non-hydrogen angles: 33\n"
    "Bond RMSD: 0.0200\nAngle RMSD: 2.5\n"
    "  stage r-work r-free bonds angles b_min b_max b_ave n_water shift\n"
    "  1_adp: 0.4204 0.4018 0.007  1.100   8.4  43.8  16.6   7\n"
    "    end: 0.4107 0.4143 0.005  0.926   9.0  40.1  15.6   7\n")
  assert extract_metric_from_log(
    log_text, "bonds_rmsd", "phenix.refine") == 0.005
  assert extract_metric_from_log(
    log_text, "angles_rmsd", "phenix.refine") == 0.926
  print("  test_second_reader_pools_for_every_other_entry PASSED")


def test_geometry_patterns_of_metrics_yaml():
  """The patterns of metrics.yaml (used when no program is named) need
  "bonds RMSD" / "angles RMSD": a count and a target of the weight
  search are not read."""
  from knowledge.yaml_loader import extract_metric_from_log
  for log_text, final, _ in REFINE_LOGS:
    for name, value in zip(("bonds_rmsd", "angles_rmsd"), final):
      assert extract_metric_from_log(log_text, name) is None, name
      assert extract_metric_from_log(
        log_text, name, "phenix.refine") == value, name
  # The program's own pattern decides where it matches: a line that the
  # patterns of metrics.yaml match, before or after the table, is not
  # taken in its place.  Without a row of the table it is still read.
  report = "Bonds RMSD: 0.015\nAngles RMSD: 1.354\n"
  row = "        end: 0.1723 0.2011 0.004  0.682   9.9  35.3  15.3   7\n"
  for text in (report + row, row + report, report + row + report):
    assert _second_reader(text) == (0.004, 0.682), text
  assert _second_reader(report) == (0.015, 1.354)
  assert _second_reader(row, program=None) == (None, None)
  # (and for a value read as the first match, as before)
  from knowledge.yaml_loader import extract_metric_from_log
  assert extract_metric_from_log(
    "Final R-free = 0.2580\nR-free: 0.3000\n", "r_free",
    "phenix.refine") == 0.258
  text = "Bonds RMSD: 0.0123\nAngles RMSD: 1.456\n"
  assert extract_metric_from_log(text, "bonds_rmsd") == 0.0123
  assert extract_metric_from_log(text, "angles_rmsd") == 1.456
  for line in ("Unresolved non-hydrogen bonds: 25",
                 "Unresolved non-hydrogen angles: 33",
                 "Bond restraints: 34", "Bonds: 12", "Angles = 7",
                 "  Bond RMSD:         0.0200",
                 "  Angle RMSD:        2.5000"):
    assert extract_metric_from_log(line, "bonds_rmsd") is None, line
    assert extract_metric_from_log(line, "angles_rmsd") is None, line
  print("  test_geometry_patterns_of_metrics_yaml PASSED")


# =============================================================================
# RUN ALL TESTS
# =============================================================================

def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
