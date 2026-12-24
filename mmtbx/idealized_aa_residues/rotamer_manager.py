from __future__ import absolute_import, division, print_function
from libtbx import easy_pickle
import libtbx.load_env
from mmtbx.rotamer.rotamer_eval import RotamerEval

aa_codes = [
  "ala",
  "asn",
  "asp",
  "cys",
  "gln",
  "glu",
  "gly",
  "his",
  "ile",
  "leu",
  "met",
  "mse",
  "phe",
  "pro", # XXX BAD all-rotamers files
  "ser",
  "thr",
  "trp",
  "tyr",
  "val",
  "arg",
  "lys"
]

# Tables as arrays (see load.get_chi_angles_flat), shared by all load objects
# of a process: reading and sorting all of them takes several seconds. They
# are not to be changed in place. Key: (residue code, rotamers). Value:
# (array, number of angles in a set), both None if there is no table.
_flat_tables = {}

class load(object):
  """
  Tables of side-chain chi angles of favored (or favored and allowed) rotamers.
  The files are large (up to 23 Mb, ~7 s to read all of them), so each table is
  read when first asked for, unless a list of residues is given, in which case
  those are made into arrays right away.
  """
  def __init__(self, rotamers, residues=None):
    assert rotamers in ["favored", "favored_allowed"]
    self.rotamers = rotamers
    self.rotamer_evaluator = RotamerEval()
    self.path = libtbx.env.find_in_repositories("chem_data/rotamer_chi_angles")
    self.result = {}
    if(residues is not None):
      self.preload(resnames = residues)

  def _read(self, aa_code):
    try:
      chi_angles = easy_pickle.load(file_name = "/".join(
        [self.path, "%s_%s.pkl"%(aa_code, self.rotamers)]))
    except Exception:
      chi_angles = None
    return chi_angles

  def _load_one(self, aa_code):
    if(aa_code in self.result): return
    self.result[aa_code] = [self._read(aa_code = aa_code)]

  def preload(self, resnames):
    """
    Make tables as arrays for given residue names (those that are not amino
    acids are ignored). Use before starting parallel workers, otherwise each
    of them reads the tables it needs.
    """
    requested = set([resname.strip().lower() for resname in resnames])
    for aa_code in aa_codes:
      if(aa_code in requested):
        self.get_chi_angles_flat(resname = aa_code)

  def get_chi_angles(self, resname):
    """
    Table as it is in the file: list of sets of angles, None if there is no
    table. Large (700 Mb for all favored_allowed tables) and slow to read: use
    get_chi_angles_flat unless the lists are needed.
    """
    resname = resname.strip().lower()
    assert resname in aa_codes
    self._load_one(aa_code = resname)
    return self.result[resname][0]

  def _flat_table(self, resname):
    resname = resname.strip().lower()
    assert resname in aa_codes
    key = (resname, self.rotamers)
    if(not key in _flat_tables):
      if(resname in self.result): chi_angles = self.result[resname][0]
      else:                       chi_angles = self._read(aa_code = resname)
      if(chi_angles is None): _flat_tables[key] = (None, None)
      else:
        from scitbx.array_family import flex
        if(len(chi_angles) == 0): _flat_tables[key] = (flex.double(), None)
        else: # rows of equal length (flex checks)
          _flat_tables[key] = (
            flex.double(sorted(chi_angles)).as_1d(), len(chi_angles[0]))
    return _flat_tables[key]

  def get_chi_angles_flat(self, resname):
    """
    Same table as one array of numbers, sets of angles one after another,
    sorted by angles (first angle, then second, ...). Made once per residue
    type in a process, whatever the number of load objects. This is what
    mmtbx_rotamer_fit_ext.fit takes without converting half a million Python
    lists for every residue; sets next to each other share leading angles,
    which the search uses not to repeat work. None if there is no table.
    The array is shared: do not change it in place.
    """
    return self._flat_table(resname = resname)[0]

  def n_chi_angles(self, resname):
    """
    Number of chi angles in a set of the table of a residue.

    Parameters
    ----------
    resname : str
        Residue name, any case.

    Returns
    -------
    int or None
        None if there is no table or it is empty.
    """
    return self._flat_table(resname = resname)[1]

  def rotamer(self, residue):
    return self.rotamer_evaluator.evaluate_residue(residue)
