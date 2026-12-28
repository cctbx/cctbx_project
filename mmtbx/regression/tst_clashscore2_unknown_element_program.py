import json
import tempfile
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_program as p
from mmtbx.regression import tst_clashscore2_unknown_element as x

'''
The program of mmtbx.clashscore2 on a model with an atom of element X
(tst_clashscore2_unknown_element.py): it goes on, gives the score of the
model without that atom and names it, once per MODEL, in its text and in
the JSON (unknown_element_left_out in the summary of the MODEL). With
json=True stdout is the JSON alone. The program runs in this process.
The command itself: tst_clashscore2_unknown_element_command.py.
'''

line = "Atoms of unknown element not scored: "
name = "UNX X 999 UNK"

def test_program_goes_on(peptide):
  """the model with its H and without H: the score, one line that names
  the atom, the list in the JSON; verbose=False: stdout is the number, the
  line is on stderr; json=True: stdout is the JSON. Two MODELs: a line for
  the one that has the atom. No such atom: no line, no key"""
  with tempfile.TemporaryDirectory() as tmp:
    for label, text, without in x.cases(peptide):
      score = t.reference(without)[1].get_clashscore()
      out, err, result = p.in_process(tmp, text)
      lines = out.splitlines()
      assert lines.count("clashscore = %.2f" % score) == 1, (label, lines)
      assert lines.count(line + name) == 1, (label, lines)
      assert out.count("not scored") == 1, (label, out)
      summary = p.summary_of(result)
      assert list(summary) == [""], (label, list(summary))
      assert summary[""]["unknown_element_left_out"] == [x.unx_record], (
        label, summary)
      assert "hydrogens_left_out" not in summary[""], (label, summary)
      assert approx_equal(summary[""]["clashscore"], score, eps=1.e-6,
        out=None), (label, summary)
      out, err, result = p.in_process(tmp, text, "json=True")
      assert json.loads(out)["summary_results"] == p.summary_of(result)
      assert p.summary_of(result) == summary, label
      assert "not scored" not in err, err
    label, text, without = x.cases(peptide)[0]
    score = t.reference(without)[1].get_clashscore()
    out, err, result = p.in_process(tmp, text, "verbose=False")
    assert out.strip() == "%s" % round(score, 2), out
    assert err.splitlines().count(line + name) == 1, err
    # two MODELs
    out, err, result = p.in_process(tmp,
      t6.two_models(peptide, peptide + x.unx))
    assert [l for l in out.splitlines() if "not scored" in l] == [
      "MODEL    2 " + line + name], out
    assert [v.get("unknown_element_left_out")
      for v in p.summary_of(result).values()] == [None, [x.unx_record]]
    # a model without such an atom
    out, err, result = p.in_process(tmp, t.cryst1 + peptide + "END\n")
    assert "not scored" not in out, out
    assert "unknown_element_left_out" not in p.summary_of(result)[""]

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_program_goes_on(h.peptide_with_h())
    print("OK")
