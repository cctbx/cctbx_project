from __future__ import absolute_import, division, print_function
import time
import numpy as np
from scitbx.array_family import flex
from libtbx.utils import null_out
from mmtbx.building import alt_conf_search as acs
from mmtbx.regression.tst_alt_conf_search import start_hierarchy, params
from mmtbx.regression.tst_alt_conf_search import shift_conformer
from mmtbx.regression.tst_alt_conf_search import get_model, get_fmodel
from mmtbx.regression.tst_alt_conf_search import conformer_sites

VERBOSE = False

def exercise_segment():
  """A stretch of residues whose second conformation is shifted; the shift
  grows towards the middle of the stretch."""
  h_truth, cs = start_hierarchy()
  for resseq, f in ((3, 0.4), (4, 0.8), (5, 1.0), (6, 0.8), (7, 0.4)):
    shift_conformer(h_truth, (resseq,), (0.9*f, 0.5*f, 0.))
  h_start, cs = start_hierarchy()
  truth, start = get_model(h_truth, cs), get_model(h_start, cs)
  fmodel = get_fmodel(truth, start)
  # The residues are shifted as rigid bodies by different amounts: the
  # shifted LEU 4 comes too close to SER 2, which has one conformation.
  # Such a conformer is not built (sterics)...
  r = acs.run(model=start, fmodel=fmodel, params=params(complete=False),
    log=null_out())
  assert len(conformer_sites(r.hierarchy, 4, "B")) == 0
  for resseq in (5, 6):
    assert len(conformer_sites(r.hierarchy, resseq, "B")) > 0, resseq
  # ...unless contacts are not looked at
  r = acs.run(model=start, fmodel=fmodel,
    params=params(complete=False, sterics=False), log=null_out())
  for resseq in (4, 5, 6):
    t = conformer_sites(h_truth, resseq, "B")
    b = conformer_sites(r.hierarchy, resseq, "B")
    assert len(b) > 0, resseq
    for n in ("N", "CA", "C", "O"):
      d = np.linalg.norm(b[n]-t[n])
      if VERBOSE: print(resseq, n, "%.2f" % d)
      assert d < 0.4, (resseq, n, d)
  # without the stretch search the shifted backbone is not found
  r = acs.run(model=start, fmodel=fmodel,
    params=params(complete=False, segments=False, backbone=False),
    log=null_out())
  b = conformer_sites(r.hierarchy, 5, "B")
  assert len(b) == 0 or np.linalg.norm(b["CA"]-
    conformer_sites(h_truth, 5, "B")["CA"]) > 0.4

def run():
  import random
  random.seed(0)
  flex.set_random_seed(0)
  t0 = time.time()
  exercise_segment()
  print("exercise_segment: %.1f s" % (time.time()-t0))
  print("OK")

if __name__ == "__main__":
  run()
