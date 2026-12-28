from __future__ import absolute_import, division, print_function
import time
from libtbx import easy_pickle
from libtbx.test_utils import approx_equal
from scitbx.array_family import flex
import libtbx.load_env
import mmtbx.idealized_aa_residues.rotamer_manager as rm

def exercise():
  """
  Rotamer chi angle tables are loaded on demand, once per residue type.
  """
  path = libtbx.env.find_in_repositories("chem_data/rotamer_chi_angles")
  o = rm.load(rotamers = "favored")
  assert len(o.result) == 0 # nothing is read until asked for
  ser = o.get_chi_angles(resname = " SER ")
  assert list(o.result.keys()) == ["ser"]
  assert ser == easy_pickle.load("%s/ser_favored.pkl"%path)
  assert o.get_chi_angles(resname = "ser") is ser # read once
  # preload: tables as arrays, names that are not amino acids are ignored
  rm._flat_tables.clear()
  o.preload(resnames = ["THR", "HOH", "ser", "thr"])
  assert sorted(rm._flat_tables.keys()) == [
    ("ser", "favored"), ("thr", "favored")]
  assert list(o.result.keys()) == ["ser"] # lists are not read for arrays
  thr = easy_pickle.load("%s/thr_favored.pkl"%path)
  thr_flat = o.get_chi_angles_flat(resname = "THR")
  assert approx_equal(thr_flat, flex.double(sorted(thr)).as_1d())
  assert o.n_chi_angles(resname = "THR") == len(thr[0])
  # arrays are made once in a process: another object gives the same one
  o_other = rm.load(rotamers = "favored")
  assert o_other.get_chi_angles_flat(resname = "thr") is thr_flat
  assert len(o_other.result) == 0
  # explicit list of residues: arrays made at construction
  o = rm.load(rotamers = "favored_allowed", residues = ["VAL"])
  assert ("val", "favored_allowed") in rm._flat_tables
  assert o.get_chi_angles("val") == \
    easy_pickle.load("%s/val_favored_allowed.pkl"%path)
  # no table for this one (file does not exist): None, as before
  assert o.get_chi_angles("ala") is None
  assert o.get_chi_angles_flat("ala") is None
  assert o.n_chi_angles("ala") is None
  # survives pickling (rotamer manager is passed to parallel workers)
  o.rotamer_evaluator.log = None # sys.stdout cannot be pickled
  o2 = easy_pickle.loads(easy_pickle.dumps(o))
  assert sorted(o2.result.keys()) == ["ala", "val"]
  assert o2.get_chi_angles("gly") is None
  # a manager that only has arrays, pickled and loaded where no arrays have
  # been made yet (a worker that is not a fork): they are made again there
  o = rm.load(rotamers = "favored", residues = ["THR"])
  assert len(o.result) == 0
  o.rotamer_evaluator.log = None
  pickled = easy_pickle.dumps(o)
  rm._flat_tables.clear()
  o2 = easy_pickle.loads(pickled)
  assert len(rm._flat_tables) == 0
  assert approx_equal(o2.get_chi_angles_flat("thr"), thr_flat)
  assert o2.n_chi_angles("thr") == len(thr[0])

if(__name__ == "__main__"):
  t0 = time.time()
  exercise()
  print("Time: %6.4f"%(time.time()-t0))
  print("OK")
