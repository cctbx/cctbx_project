import os
import tempfile
import iotbx.pdb
import mmtbx.model
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2
import mmtbx.validation.molprobity

'''
clashscore2.clashscore2_of_model() and MolProbity with
mmtbx.hydrogens.USE_OLD_REDUCE = False on several MODELs: the score, the
list for Coot and the text of the Probe file are of the same MODEL, the
first. And the entry on a model without a unit cell.
The text asked for after the score, and with the JSON:
tst_clashscore2_model_entry_7.py. The entry: tst_clashscore2_model_entry.py.
'''

body = t.pdb_str.split("\n", 1)[1]
# SER OG moved away from ALA N: no clash
no_clash = body.replace("11.800  12.950   9.000", "10.200  12.600   9.000")
assert no_clash != body

def two_models(first, second):
  return (t.cryst1 + "MODEL        1\n" + first + "ENDMDL\nMODEL        2\n"
    + second + "ENDMDL\nEND\n")

def text_of(result):
  return result.probe_clashscore_manager.probe_unformatted

cases = ((body, no_clash, 1000. / 30, [-0.457]), (no_clash, body, 0., []))

def test_two_models():
  """two MODELs with different clashes, in both orders: score, Coot list
  and Probe text are of the first MODEL, from the entry and from MolProbity"""
  for first, second, score, overlaps in cases:
    label = "first MODEL scores %.2f" % score
    text = two_models(first, second)
    with t.flag_off() as spy, tempfile.TemporaryDirectory() as tmp:
      result = clashscore2.clashscore2_of_model(
        t.model_from_str(text, process=False), probe_unformatted=True)
      file_name = os.path.join(tmp, "probe.txt")
      mp = mmtbx.validation.molprobity.molprobity(
        model=t.model_from_str(text), keep_hydrogens=False,
        flags=t.no_flips(), save_probe_unformatted_file=file_name)
      with open(file_name) as f:
        in_file = f.read()
    assert spy.calls == [], (label, spy.calls)
    assert in_file == text_of(result), label
    for r in (result, mp.clashes):
      assert approx_equal(r.get_clashscore(), score, eps=1.e-3, out=None), (
        label, r.get_clashscore())
      assert sorted(round(v, 2) for v in r.clash_dict.values()) == \
        [0., 33.33], (label, r.clash_dict)
      assert len(r.as_coot_data()) == len(overlaps), label
      assert t.bad_overlaps(text_of(r))[0] == overlaps, (label,
        t.bad_overlaps(text_of(r))[0])
    assert approx_equal(mp.clashscore(), score, eps=1.e-3, out=None), label

def test_no_unit_cell():
  """an unprocessed model without a unit cell: the score of the data
  manager route, and the model still has no cell"""
  text = t.models[0][1].split("\n", 1)[1]
  assert "CRYST1" not in text
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(
    lines=text.splitlines(), source_info=None), log=null_out())
  assert model.crystal_symmetry() is None and not model.processed()
  before = t.atoms_of(model)
  dm, expected = t.reference(text)
  with t.flag_off() as spy:
    result = clashscore2.clashscore2_of_model(model)
  assert spy.calls == [], spy.calls
  assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
    eps=1.e-6, out=None)
  assert approx_equal(result.get_clashscore(), 1000. / 30, eps=1.e-3, out=None)
  assert t.clash_list(result) == t.clash_list(expected)
  assert len(t.clash_list(result)) == 1
  assert model.crystal_symmetry() is None and not model.processed()
  t.assert_unchanged(model, before, "no cell")

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_two_models()
    test_no_unit_cell()
    print("OK")
