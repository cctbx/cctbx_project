"""Download the published PDB unit-cell database (built centrally, see
https://github.com/cctbx/uc_db) to ~/.cctbx/pdb_cells.csv.gz, where
cctbx.search_nearest_cell looks for it by default."""
# LIBTBX_SET_DISPATCHER_NAME cctbx.fetch_pdb_cells

from __future__ import absolute_import, division, print_function

import gzip
import os
import urllib.request

url = "https://github.com/cctbx/uc_db/releases/latest/download/pdb_cells.csv.gz"
path = os.path.expanduser("~/.cctbx/pdb_cells.csv.gz")


def run(args=None):
  os.makedirs(os.path.dirname(path), exist_ok=True)
  urllib.request.urlretrieve(url, path)
  with gzip.open(path, "rt") as f:
    f.readline()  # format line
    cutoff = f.readline().split()[-1]
  print("Wrote %s (RCSB release cutoff %s)" % (path, cutoff))


if (__name__ == "__main__"):
  run()
