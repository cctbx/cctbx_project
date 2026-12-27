import os
import tempfile
import libtbx.load_env
from libtbx.test_utils import approx_equal
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore
from mmtbx.validation import clashscore2
import mmtbx.validation.molprobity

'''
The clashscore of the model statistics and of MolProbity where the old
programs still start (needs the reduce and probe modules):
mmtbx.hydrogens.USE_OLD_REDUCE = True, the default: old reduce and old probe,
and not clashscore2. False with the list of Asn/Gln/His flips: the list is
still that of old reduce (one start, -BUILD); the clashes are probe2's.
The new pair alone: tst_clashscore2_model_entry.py.
'''

class spies(object):
  """The starts of old reduce and old probe and the calls of the new entry;
  the flag as given."""
  def __init__(self, use_old_reduce):
    self.use_old_reduce = use_old_reduce
  def __enter__(self):
    self.saved = (hydrogens.USE_OLD_REDUCE, clashscore.run_reduce_with_timeout,
      clashscore.probe_clashscore_manager.run_probe_clashscore,
      clashscore2.clashscore2_of_model)
    self.reduce, self.probe, self.new = [], [], []
    def reduce_spy(*args, **kwds):
      self.reduce.append(kwds.get("parameters"))
      return self.saved[1](*args, **kwds)
    def probe_spy(manager, *args, **kwds):
      self.probe.append(manager.probe_txt)
      return self.saved[2](manager, *args, **kwds)
    def new_spy(*args, **kwds):
      self.new.append(kwds)
      return self.saved[3](*args, **kwds)
    hydrogens.USE_OLD_REDUCE = self.use_old_reduce
    clashscore.run_reduce_with_timeout = reduce_spy
    clashscore.probe_clashscore_manager.run_probe_clashscore = probe_spy
    clashscore2.clashscore2_of_model = new_spy
    return self
  def __exit__(self, *args):
    hydrogens.USE_OLD_REDUCE = self.saved[0]
    clashscore.run_reduce_with_timeout = self.saved[1]
    clashscore.probe_clashscore_manager.run_probe_clashscore = self.saved[2]
    clashscore2.clashscore2_of_model = self.saved[3]

def test_flips_from_old_reduce():
  """the flag off, the list of flips on: one start of old reduce, -BUILD"""
  model = t.model_from_str(t.models[0][1])
  with tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "probe.txt")
    with spies(use_old_reduce=False) as spy:
      result = mmtbx.validation.molprobity.molprobity(model=model,
        keep_hydrogens=False, save_probe_unformatted_file=file_name)
    with open(file_name) as f:
      overlaps, lines = t.bad_overlaps(f.read())
  assert spy.reduce == ["-BUILD -"], spy.reduce
  assert spy.probe == [], spy.probe
  assert len(spy.new) == 1
  assert result.nqh_flips is not None
  assert isinstance(result.clashes, clashscore2.clashscore2)
  assert overlaps == sorted(round(c.overlap, 3)
    for c in result.clashes.results), overlaps
  assert approx_equal(result.clashscore(), 1000. / 30, eps=1.e-3, out=None)

def test_default_is_old_pair():
  """the flag on (the default): old reduce and old probe as before"""
  assert hydrogens.USE_OLD_REDUCE is True
  model = t.model_from_str(t.models[0][1])
  before = t.atoms_of(model)
  with spies(use_old_reduce=True) as spy:
    stats = model.geometry_statistics(fast_clash=False, condensed_probe=False)
    clash = stats.clash()
  assert spy.new == []
  assert [p.split()[0] for p in spy.reduce] == ["-quiet", "-oh"], spy.reduce
  assert len(spy.probe) == 1 and "-u" in spy.probe[0].split(), spy.probe
  assert isinstance(clash.clashes, clashscore.clashscore)
  assert not isinstance(clash.clashes, clashscore2.clashscore2)
  assert clash.score is not None
  t.assert_unchanged(model, before, "old pair")
  # MolProbity and its Probe file
  model = t.model_from_str(t.models[0][1])
  with tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "probe.txt")
    with spies(use_old_reduce=True) as spy:
      result = mmtbx.validation.molprobity.molprobity(model=model,
        keep_hydrogens=False, flags=t.no_flips(),
        save_probe_unformatted_file=file_name)
    with open(file_name) as f:
      text = f.read()
  assert spy.new == []
  assert len(spy.reduce) == 2 and len(spy.probe) == 1, (spy.reduce, spy.probe)
  assert isinstance(result.clashes, clashscore.clashscore)
  assert text == result.clashes.probe_clashscore_manager.probe_unformatted
  assert len(text.splitlines()) > 0
  for line in text.splitlines():
    assert len(line.split(":")) == 19, line

if __name__ == "__main__":
  if not (libtbx.env.has_module("reduce") and libtbx.env.has_module("probe")):
    print("Skipping: needs the reduce and probe modules")
  elif t.data_available(validation=True):
    test_flips_from_old_reduce()
    test_default_is_old_pair()
    print("OK")
