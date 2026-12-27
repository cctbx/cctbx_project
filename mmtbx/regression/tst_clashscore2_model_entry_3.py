import os
import pickle
import tempfile
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
import mmtbx.validation.molprobity

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False, MolProbity's clashes are those of
reduce2 and probe2 and its Probe file for Coot is probe2's raw output, made
only when the file is asked for; the result can be pickled with and without
that text. The model statistics: tst_clashscore2_model_entry.py.
'''

def test_molprobity_probe_file():
  """MolProbity with the flag off: the Probe file is probe2's, with the
  clashes of the list; score and Coot data do not depend on the file"""
  model = t.model_from_str(t.models[0][1])
  before = t.atoms_of(model)
  with t.flag_off() as spy, tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "probe.txt")
    with_file = mmtbx.validation.molprobity.molprobity(model=model,
      keep_hydrogens=False, flags=t.no_flips(),
      save_probe_unformatted_file=file_name)
    with open(file_name) as f:
      text = f.read()
    model_2 = t.model_from_str(t.models[0][1])
    without = mmtbx.validation.molprobity.molprobity(model=model_2,
      keep_hydrogens=False, flags=t.no_flips())
  assert spy.calls == [], spy.calls
  t.assert_unchanged(model, before, "MolProbity")
  assert with_file.clashes.probe_file == file_name
  overlaps, lines = t.bad_overlaps(text)
  assert text == with_file.clashes.probe_clashscore_manager.probe_unformatted
  assert overlaps == sorted(round(c.overlap, 3)
    for c in with_file.clashes.results), (overlaps,
    t.clash_list(with_file.clashes))
  assert len(overlaps) == 1
  # the dots Coot shows beside the bad overlaps
  kinds = set(l.split(":")[2] for l in lines)
  assert kinds.issuperset(["bo", "so", "cc", "wc"]), kinds
  assert without.clashes.probe_file is None
  assert without.clashes.probe_clashscore_manager.probe_unformatted is None
  assert approx_equal(with_file.clashscore(), without.clashscore(),
    eps=1.e-6, out=None)
  assert approx_equal(with_file.clashscore(), 1000. / 30, eps=1.e-3, out=None)
  coot = with_file.clashes.as_coot_data()
  assert len(coot) == 1
  for a, b in zip(coot, without.clashes.as_coot_data()):
    assert a[:2] == b[:2]
    assert approx_equal(a[2], b[2], eps=1.e-3, out=None)
    assert approx_equal(a[3], b[3], eps=1.e-3, out=None)
  # asked after the score: the cached result gets the text, same list
  model_3 = t.model_from_str(t.models[0][1])
  with t.flag_off() as spy:
    stats = model_3.geometry_statistics(fast_clash=False,
      condensed_probe=False)
    first = t.clash_list(stats.clash().clashes)
    again = stats.clash(probe_unformatted=True).clashes
  assert t.clash_list(again) == first
  assert t.bad_overlaps(again.probe_clashscore_manager.probe_unformatted)[0] \
    == overlaps

def test_pickle():
  """the result is pickled with and without the text of the Probe file"""
  model = t.model_from_str(t.models[1][1])
  for wanted in (False, True):
    with t.flag_off():
      clash = model.geometry_statistics(fast_clash=False,
        condensed_probe=False).clash(probe_unformatted=wanted)
    back = pickle.loads(pickle.dumps(clash.clashes))
    assert approx_equal(back.get_clashscore(), clash.score, eps=1.e-6,
      out=None)
    assert t.clash_list(back) == t.clash_list(clash.clashes)
    assert back.as_coot_data() == clash.clashes.as_coot_data()
    assert back.residues_without_restraints == \
      clash.clashes.residues_without_restraints
    text = back.probe_clashscore_manager.probe_unformatted
    assert text == clash.clashes.probe_clashscore_manager.probe_unformatted
    assert (text is not None) == wanted
    # as the cryo-EM validation drops the text before it pickles
    back.probe_clashscore_manager.probe_unformatted = None
    again = pickle.loads(pickle.dumps(back))
    assert t.clash_list(again) == t.clash_list(back)
    if wanted:
      # a result pickled before there was a text: its manager has neither
      # attribute; the text can still be asked for
      manager = again.probe_clashscore_manager
      del manager.probe_unformatted, manager.save_probe_unformatted
      old = pickle.loads(pickle.dumps(again))
      old.add_probe_unformatted()
      assert old.probe_clashscore_manager.probe_unformatted == text
      assert not old.probe_clashscore_manager.save_probe_unformatted
      assert t.clash_list(old) == t.clash_list(back)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_molprobity_probe_file()
    test_pickle()
    print("OK")
