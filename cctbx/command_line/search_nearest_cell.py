"""Search a PDB unit-cell database for the entries nearest a query cell,
correctly accounting for reduction-boundary settings.
"""
# LIBTBX_SET_DISPATCHER_NAME cctbx.search_nearest_cell

from __future__ import absolute_import, division, print_function

import os
import sys
import time
from six.moves import cStringIO as StringIO

import numpy as np

import iotbx.phil
from cctbx import crystal
from cctbx import sgtbx
from cctbx.uctbx.near_minimum import p3_features
from libtbx.utils import Sorry

master_phil_str = """
unit_cell = None
  .type = unit_cell
  .help = "Query unit cell, e.g. unit_cell=39.741,183.767,140.649,90,90,90"
space_group = None
  .type = space_group
  .help = "Query space group, e.g. space_group=C222"
data_file = None
  .type = path
  .help = "PDB cell CSV (format 1); default ~/.cctbx/pdb_cells.csv, written by cctbx.fetch_pdb_cells"
n_results = 10
  .type = int
  .help = "Number of top matches to display"
length_tolerance = 0.03
  .type = float
  .help = "Fractional length tolerance passed to nearest_setting"
angle_tolerance = 3.0
  .type = float
  .help = "Angle tolerance (degrees) passed to nearest_setting"
"""

master_phil = iotbx.phil.parse(master_phil_str)

usage_string = """\
cctbx.search_nearest_cell unit_cell=39.741,183.767,140.649,90,90,90 \\
  space_group=C222 n_results=10

Search the PDB unit-cell database (run cctbx.fetch_pdb_cells once to
download it) for the entries nearest a query cell.
The nearly-reduced settings of the query cell are computed once; each database
cell's minimum cell is compared against all of those settings, so that matches
which are only visible across a cell-reduction boundary are not missed.
Each match is reported transformed into the query's setting."""


def load_pdb_cells(path):
  """Parse a pdb_cells format-1 CSV (see cctbx.fetch_pdb_cells) into
  (rows, min_cell_params, cutoff).

  rows: list of (pdb_code, crystal.symmetry).
  min_cell_params: (N, 6) float ndarray, row-aligned with `rows`.
  cutoff: the file's rcsb_release_cutoff date string.
  """
  rows = []
  min_cell_rows = []
  sg_info_cache = {}
  with open(path) as f:
    assert f.readline() == "# cctbx pdb_cells format 1\n"
    cutoff = f.readline().split()[-1]
    f.readline()  # column names
    for line in f:
      entry = line.rstrip('\n').split(',')
      cell = [float(x) for x in entry[1:7]]
      sg_str = entry[7]
      if sg_str not in sg_info_cache:
        sg_info_cache[sg_str] = sgtbx.space_group_info(symbol=sg_str)
      cs = crystal.symmetry(unit_cell=cell, space_group_info=sg_info_cache[sg_str])
      rows.append((entry[0], cs))
      min_cell_rows.append([float(x) for x in entry[8:14]])
  return rows, np.array(min_cell_rows), cutoff


def run(args, out=sys.stdout):
  if (len(args) == 0):
    params_out = StringIO()
    master_phil.show(out=params_out, prefix="  ")
    print(usage_string, file=out)
    print("", file=out)
    print("Full parameters:", file=out)
    print(params_out.getvalue(), file=out)
    return

  cmdline = iotbx.phil.process_command_line_with_files(
    args=args,
    master_phil_string=master_phil_str,
    space_group_def="space_group",
    unit_cell_def="unit_cell",
    usage_string=usage_string)
  params = cmdline.work.extract()

  if (params.unit_cell is None):
    raise Sorry("Query unit_cell not specified.")
  if (params.space_group is None):
    raise Sorry("Query space_group not specified.")
  if (params.data_file is None):
    params.data_file = os.path.expanduser("~/.cctbx/pdb_cells.csv")
    if (not os.path.exists(params.data_file)):
      raise Sorry("%s not found; run cctbx.fetch_pdb_cells first." % params.data_file)

  cs_ref = crystal.symmetry(
    unit_cell=params.unit_cell,
    space_group_info=params.space_group)

  print("Query: unit_cell=%s  space_group=%s" % (
    cs_ref.unit_cell(), cs_ref.space_group_info()), file=out)
  print("Metric: P3", file=out)

  rows, precomputed, cutoff = load_pdb_cells(params.data_file)
  print("Loaded %d cells from %s (RCSB release cutoff %s)" % (
    len(rows), params.data_file, cutoff), file=out)

  print("Comparing nearly-reduced settings of the query against all database cells...",
        file=out)
  t0 = time.time()

  # Rank all database cells by their minimum-cell P3 distance to the closest
  # of the query's nearly-reduced settings (running elementwise minimum, no
  # (S,N) intermediate). The cb_op for display is then found for the top rows only.
  settings = cs_ref.near_minimum_settings_and_cb_ops(
    length_tolerance=params.length_tolerance,
    angle_tolerance=params.angle_tolerance,
    test_multiples=False)[0]
  query_feat = p3_features([s['cell'] for s in settings])  # (S,6)

  # min-cell params are precomputed at build time and loaded from the CSV
  db_feat = p3_features(precomputed)  # (N,6)

  best_dist = np.full(db_feat.shape[0], np.inf)
  for q_row in query_feat:
    np.minimum(best_dist, np.linalg.norm(db_feat - q_row, axis=-1), out=best_dist)

  top = []
  for idx in np.argsort(best_dist)[:params.n_results]:
    pdb_code, cs_row = rows[idx]
    cb_op = cs_ref.change_of_basis_op_to_nearest_setting(
      cs_row,
      length_tolerance=params.length_tolerance,
      angle_tolerance=params.angle_tolerance,
      test_multiples=False)
    top.append((best_dist[idx], pdb_code,
                cs_row.unit_cell().change_basis(cb_op).parameters(),
                not cb_op.is_identity_op()))
  elapsed = time.time() - t0
  print("done (%.1fs)" % elapsed, file=out)

  print("", file=out)
  print("%-6s%-8s%-9s%9s%10s%10s%9s%9s%9s   %s" % (
    "Rank", "PDB", "Distance", "a", "b", "c", "alpha", "beta", "gamma",
    "Reindexed"), file=out)
  for rank, (dist, pdb_code, params_uc, reindexed) in enumerate(top, start=1):
    a, b, c, al, be, ga = params_uc
    print("%-6d%-8s%-9.3f%9.3f%10.3f%10.3f%9.3f%9.3f%9.3f   %s" % (
      rank, pdb_code, dist, a, b, c, al, be, ga,
      "yes" if reindexed else "no"), file=out)


if (__name__ == "__main__"):
  run(sys.argv[1:])
