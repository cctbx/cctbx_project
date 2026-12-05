"""Download the published PDB unit-cell database (built centrally, see
https://github.com/cctbx/uc_db) to ~/.cctbx/pdb_cells.csv, where
cctbx.search_nearest_cell looks for it by default."""
# LIBTBX_SET_DISPATCHER_NAME cctbx.fetch_pdb_cells

from __future__ import absolute_import, division, print_function

import os
import urllib.request

url = "https://raw.githubusercontent.com/cctbx/uc_db/main/pdb_cells.csv"
path = os.path.expanduser("~/.cctbx/pdb_cells.csv")


def run():
  os.makedirs(os.path.dirname(path), exist_ok=True)
  urllib.request.urlretrieve(url, path)
  with open(path) as f:
    f.readline()  # format line
    cutoff = f.readline().split()[-1]
  print("Wrote %s (RCSB release cutoff %s)" % (path, cutoff))


if (__name__ == "__main__"):
  run()
