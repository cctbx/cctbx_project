import json
import tempfile
from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h_placement as tp
from mmtbx.regression import tst_clashscore2_unbonded_h_placement_2 as tp2
from mmtbx.regression import tst_clashscore2_unbonded_h_program as p
import mmtbx.validation.molprobity

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False, the heavy-atom peptide with one
H that has no bonded heavy atom, through MolProbity and through the program
of mmtbx.clashscore2 with keep_hydrogens=True: that atom is left out and
named, and H are placed (tst_clashscore2_unbonded_h_placement.py).
The entry and the statistics: tst_clashscore2_unbonded_h_placement_2.py.
'''

def test_molprobity():
  """HOH H1 alone, UNL with its three atoms and H11"""
  for label, text, without, record, n in tp.cases()[2:]:
    with t.flag_off() as spy:
      mp = mmtbx.validation.molprobity.molprobity(
        model=t.model_from_str(text), keep_hydrogens=True, flags=t.no_flips())
    assert spy.calls == [], (label, spy.calls)
    tp2.assert_placed(mp.clashes, record, n, label)
    assert approx_equal(mp.clashscore(), 1000. / n, eps=1.e-6, out=None)

def test_program():
  """the program: the score, the line and the JSON for UNL H11 alone. With
  the three atoms of UNL it stops for the missing restraints, as on the
  model without the H; with ignore_missing_restraints it scores"""
  cases = tp.cases()
  with tempfile.TemporaryDirectory() as tmp:
    label, text, without, record, n = cases[0]
    out, err, result = p.in_process(tmp, text)
    lines = out.splitlines()
    assert lines.count("clashscore = 33.33") == 1, lines
    assert lines.count(p.line + "UNL B 1 H11") == 1, lines
    tp2.assert_placed(result, record, n, label)
    label, text, without, record, n = cases[3]
    errors = []
    for body in (text, without):
      try:
        p.in_process(tmp, body)
      except Sorry as e:
        errors.append(str(e))
    assert len(errors) == 2 and errors[0] == errors[1], errors
    assert "UNL" in errors[0], errors[0]
    out, err, result = p.in_process(tmp, text, "json=True",
      "ignore_missing_restraints=True")
    tp2.assert_placed(result, record, n, label)
    summary = json.loads(out)["summary_results"][""]
    assert summary["hydrogens_left_out"] == [record], summary
    assert approx_equal(summary["clashscore"], 1000. / 33, eps=1.e-6,
      out=None), summary

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_molprobity()
    test_program()
    print("OK")
