"""
Mean reported R-work of the X-ray entries of the PDB as a function of
resolution.

The table is made by misc_scripts/r_work_vs_resolution.py from the values
reported in the entries (nothing is recomputed): 206707 entries for which
X-ray diffraction is the only method, PDB as of December 2026.
"""
# Resolution bin (low, high limits), number of entries, their mean
# resolution, their mean R-work.
table = [
  ( 0.3,  0.8,     70, 0.712, 0.108),
  ( 0.8,  0.9,    241, 0.849, 0.116),
  ( 0.9,  1.0,   1043, 0.959, 0.134),
  ( 1.0,  1.1,   2483, 1.038, 0.143),
  ( 1.1,  1.2,   3030, 1.140, 0.149),
  ( 1.2,  1.3,   3780, 1.237, 0.154),
  ( 1.3,  1.4,   5217, 1.339, 0.161),
  ( 1.4,  1.5,   8091, 1.438, 0.169),
  ( 1.5,  1.6,  10584, 1.533, 0.176),
  ( 1.6,  1.7,  11971, 1.633, 0.180),
  ( 1.7,  1.8,  14147, 1.734, 0.182),
  ( 1.8,  1.9,  16828, 1.829, 0.185),
  ( 1.9,  2.0,  17600, 1.930, 0.189),
  ( 2.0,  2.1,  16894, 2.022, 0.194),
  ( 2.1,  2.2,  12574, 2.125, 0.197),
  ( 2.2,  2.3,  11961, 2.225, 0.200),
  ( 2.3,  2.4,  11415, 2.322, 0.203),
  ( 2.4,  2.5,   9071, 2.424, 0.206),
  ( 2.5,  2.6,   9355, 2.520, 0.208),
  ( 2.6,  2.7,   7259, 2.623, 0.211),
  ( 2.7,  2.8,   6538, 2.724, 0.214),
  ( 2.8,  2.9,   6409, 2.819, 0.218),
  ( 2.9,  3.0,   4402, 2.923, 0.220),
  ( 3.0,  3.2,   6727, 3.058, 0.224),
  ( 3.2,  3.4,   3895, 3.259, 0.231),
  ( 3.4,  3.6,   2170, 3.472, 0.241),
  ( 3.6,  3.8,    954, 3.663, 0.249),
  ( 3.8,  4.0,    655, 3.866, 0.259),
  ( 4.0,  4.5,    692, 4.155, 0.269),
  ( 4.5, 10.0,    651, 5.799, 0.260),
]

def typical_r_work(d_min):
  """
  Mean reported R-work of X-ray entries of the PDB at resolution d_min.

  Linear interpolation between the bins of the table, each taken at the
  mean resolution of its entries. Outside of them the value of the first
  or the last bin is returned.

  Parameters
  ----------
  d_min : float
      High-resolution limit of the data, in Angstrom.

  Returns
  -------
  float

  Raises
  ------
  ValueError
      If d_min is not a positive number.
  """
  if not d_min > 0: raise ValueError("Bad resolution: %s"%str(d_min))
  if d_min <= table[0][3]: return table[0][4]
  if d_min >= table[-1][3]: return table[-1][4]
  for b1, b2 in zip(table[:-1], table[1:]):
    d1, r1 = b1[3], b1[4]
    d2, r2 = b2[3], b2[4]
    if d1 <= d_min <= d2:
      return r1 + (r2-r1)*(d_min-d1)/(d2-d1)
