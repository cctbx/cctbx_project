"""
Mean reported R-work of the X-ray entries of a PDB mirror as a function of
resolution: makes the table of mmtbx/polygon/r_work_vs_resolution.py.

Values are taken as reported in the entry (_refine.ls_d_res_high,
_refine.ls_R_factor_R_work); nothing is recomputed. An entry is used if
X-ray diffraction is its only method and both values are given and are
within D_MIN_RANGE and R_WORK_RANGE. Each file is read as text up to the
first atom record. The table is printed, one line for each resolution bin:
resolution limits, number of entries, their mean resolution, mean R-work.

Usage (the mirror is the folder PDB_MIRROR_MMCIF):
  libtbx.python r_work_vs_resolution.py [nproc=N]
"""
import gzip, shlex, sys, zlib
from libtbx import easy_mp
from libtbx.utils import Sorry
from pdb_mirror import get_path, get_model_files_dict

D_MIN_RANGE = (0.3, 10.)
R_WORK_RANGE = (0.02, 0.6)
BIN_LIMITS = [0.3, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9,
  2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.2, 3.4, 3.6, 3.8,
  4.0, 4.5, 10.]
MIN_ENTRIES_IN_BIN = 50

def reported_values(file_name):
  """
  Resolution and R-work reported in an X-ray entry.

  Parameters
  ----------
  file_name : str
      Gzipped mmCIF file of the entry.

  Returns
  -------
  tuple of float or None
      (resolution, R-work); None if X-ray diffraction is not the only
      method, if either value is missing or out of range, or if the file
      cannot be read.
  """
  methods = []
  values = {}
  # In a loop the method is one column of each row: i_method is its number
  # among the _exptl tags read so far, None outside of such a loop.
  i_method = None
  n_tags = 0
  try:
    with gzip.open(file_name, "rt", errors="replace") as f:
      for line in f:
        if line.startswith("_atom_site."): break
        fields = line.split(None, 1)
        if line.startswith("loop_"):
          i_method = None
          n_tags = 0
        elif line.startswith("_exptl."):
          if len(fields) == 2:
            if fields[0] == "_exptl.method":
              methods.append(fields[1].strip().strip("'\""))
          else:
            if fields[0] == "_exptl.method": i_method = n_tags
            n_tags += 1
        elif i_method is not None:
          if line[0] in "#_": i_method = None
          else:
            try: row = shlex.split(line)
            except ValueError: row = []
            if len(row) > i_method: methods.append(row[i_method])
            else: methods.append("")
        elif (line.startswith("_refine.ls_d_res_high ") or
              line.startswith("_refine.ls_R_factor_R_work ")):
          fields = line.split()
          if len(fields) == 2: values[fields[0]] = fields[1]
  except (OSError, EOFError, zlib.error): return None
  if len(methods) != 1 or not methods[0].startswith("X-RAY DIFFRACTION"):
    return None
  try:
    d_min = float(values["_refine.ls_d_res_high"])
    r_work = float(values["_refine.ls_R_factor_R_work"])
  except (KeyError, ValueError): return None
  if not D_MIN_RANGE[0] <= d_min < D_MIN_RANGE[1]: return None
  if not R_WORK_RANGE[0] <= r_work <= R_WORK_RANGE[1]: return None
  return d_min, r_work

def table(values):
  """
  Mean R-work in resolution bins.

  Parameters
  ----------
  values : list of tuple
      (resolution, R-work) of the entries.

  Returns
  -------
  list of tuple
      (low limit, high limit, number of entries, mean resolution, mean
      R-work) for each bin of BIN_LIMITS that holds MIN_ENTRIES_IN_BIN or
      more entries.
  """
  result = []
  for d_low, d_high in zip(BIN_LIMITS[:-1], BIN_LIMITS[1:]):
    in_bin = [v for v in values if d_low <= v[0] < d_high]
    n = len(in_bin)
    if n < MIN_ENTRIES_IN_BIN: continue
    result.append((d_low, d_high, n,
      sum(v[0] for v in in_bin)/n, sum(v[1] for v in in_bin)/n))
  return result

def run(cmdargs, nproc=128):
  """
  Print the table for the entries of the mirror.

  Parameters
  ----------
  cmdargs : list of str
      Command-line arguments; only nproc=N is known.
  nproc : int
      Number of processes, unless given in cmdargs.
  """
  for arg in cmdargs:
    if not arg.startswith("nproc="):
      raise Sorry("Unknown argument: %s"%arg)
    nproc = int(arg[len("nproc="):])
  files = sorted(get_model_files_dict(
    get_path("PDB_MIRROR_MMCIF")).values())
  results = easy_mp.pool_map(
    processes = nproc,
    fixed_func = reported_values,
    args = files,
    chunksize = 200)
  values = [r for r in results if r is not None]
  print("# entries read: %d, used: %d"%(len(files), len(values)))
  for row in table(values):
    print("  (%4.1f, %4.1f, %6d, %5.3f, %5.3f),"%row)

if (__name__ == "__main__"):
  run(sys.argv[1:])
