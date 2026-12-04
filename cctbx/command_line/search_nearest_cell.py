"""Search a PDB unit-cell database for the entries nearest a query cell,
correctly accounting for reduction-boundary settings.

This is a demo CLI that ports the logic prototyped in search_full.py (see
/Users/dwpaley/daily/20251120/search_full.py) onto the new
crystal.symmetry.change_of_basis_op_to_nearest_setting API, which fixes a
change-of-basis convention bug present in the original prototype (see the
TODO in search_full.py for details).
"""
# LIBTBX_SET_DISPATCHER_NAME cctbx.search_nearest_cell

from __future__ import absolute_import, division, print_function

import gzip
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
  .help = "Gzipped PDB cell CSV (format 1); default ~/.cctbx/pdb_cells.csv.gz, written by cctbx.fetch_pdb_cells"
n_results = 10
  .type = int
  .help = "Number of top matches to display"
length_tolerance = 0.03
  .type = float
  .help = "Fractional length tolerance passed to nearest_setting"
angle_tolerance = 3.0
  .type = float
  .help = "Angle tolerance (degrees) passed to nearest_setting"
max_search_index = 10
  .type = int
  .help = "Currently unused: change_of_basis_op_to_nearest_setting does not" \
          "expose this knob; the internal find_near_minimum_settings default applies"
"""

master_phil = iotbx.phil.parse(master_phil_str)

usage_string = """\
cctbx.search_nearest_cell unit_cell=39.741,183.767,140.649,90,90,90 \\
  space_group=C222 n_results=10

Search the PDB unit-cell database (run cctbx.fetch_pdb_cells once to download it) for the entries nearest a query cell.
The nearly-reduced settings of the query cell are computed once; each database
cell is then reduced to its minimum cell and compared against all of those
settings (via crystal.symmetry.change_of_basis_op_to_nearest_setting), so that
matches which are only visible across a cell-reduction boundary are not missed.
Each match is reported transformed into the query's setting."""


def load_pdb_cells(path):
  """Parse a gzipped pdb_cells format-1 CSV (see cctbx.fetch_pdb_cells) into
  (rows, min_cell_params, cutoff).

  rows: list of (pdb_code, crystal.symmetry).
  min_cell_params: (N, 6) float ndarray, row-aligned with `rows`.
  cutoff: the file's rcsb_release_cutoff date string.
  """
  rows = []
  min_cell_rows = []
  sg_info_cache = {}
  with gzip.open(path, 'rt') as f:
    assert f.readline() == "# cctbx pdb_cells format 1\n"
    cutoff = f.readline().split()[-1]
    f.readline()  # column names
    for line in f:
      entry = line.rstrip('\n').split(',')
      cell = [float(x) for x in entry[1:7]]
      sg_str = entry[7]
      try:
        if sg_str not in sg_info_cache:
          sg_info_cache[sg_str] = sgtbx.space_group_info(symbol=sg_str)
        cs = crystal.symmetry(unit_cell=cell, space_group_info=sg_info_cache[sg_str])
      except Exception:
        # bare rhombohedral "R ..." symbols may need the :R setting
        sg_str += ' :R'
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
    params.data_file = os.path.expanduser("~/.cctbx/pdb_cells.csv.gz")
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

  # Bulk architecture, ranking in the query's MINIMUM-CELL frame to match
  # change_of_basis_op_to_nearest_setting's own internal selection criterion
  # (it picks its best setting by minimizing the P3 distance between other's
  # minimum cell and self's cached nearly-reduced settings):
  # (1) get the query's S nearly-reduced settings once, as an (S,6) array of
  # their cell parameters; (2) load every database row's precomputed
  # minimum-cell params as an (N,6) array; (3) for each of the S settings,
  # take the P3 distance to all N rows and keep a running elementwise
  # minimum -- no (S,N,...) intermediate is ever built; (4) run the
  # unmodified, exact change_of_basis_op_to_nearest_setting API on only the
  # top-M candidates by this minimum-cell-frame distance for the final
  # ranking.
  settings, cbi_near_ops = cs_ref.near_minimum_settings_and_cb_ops(
    length_tolerance=params.length_tolerance,
    angle_tolerance=params.angle_tolerance,
    test_multiples=False)
  query_feat = p3_features([s['cell'] for s in settings])  # (S,6)

  # min-cell params are precomputed at build time and loaded from the CSV
  db_feat = p3_features(precomputed)  # (N,6)

  best_dist = np.full(db_feat.shape[0], np.inf)
  for q_row in query_feat:
    np.minimum(best_dist, np.linalg.norm(db_feat - q_row, axis=-1), out=best_dist)

  margin = max(100, 10 * params.n_results)
  top_idx = np.argpartition(best_dist, margin)[:margin] \
    if margin < len(best_dist) else np.arange(len(best_dist))
  top_idx = top_idx[np.argsort(best_dist[top_idx])]
  candidate_order = top_idx
  candidate_dist = best_dist[top_idx]

  results = []
  for idx, dist in zip(candidate_order, candidate_dist):
    pdb_code, cs_row = rows[idx]
    try:
      cb_op = cs_ref.change_of_basis_op_to_nearest_setting(
        cs_row,
        length_tolerance=params.length_tolerance,
        angle_tolerance=params.angle_tolerance,
        test_multiples=False)
    except Exception:
      continue  # search failure, same bucket as parse failures
    transformed_uc = cs_row.unit_cell().change_basis(cb_op)
    reindexed = not cb_op.is_identity_op()
    results.append((dist, pdb_code, transformed_uc.parameters(), reindexed))
  elapsed = time.time() - t0
  print("done (%.1fs)" % elapsed, file=out)

  results.sort(key=lambda r: r[0])
  top = results[:params.n_results]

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
