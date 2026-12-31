import contextlib
import json
import os
import tempfile
from io import StringIO
from iotbx.cli_parser import run_program
from libtbx.test_utils import approx_equal
from mmtbx.programs import clashscore2 as program
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_unbonded_h as h

'''
The program of mmtbx.clashscore2 with keep_hydrogens=True on a model with
an H or D that has no bonded heavy atom: it goes on, gives the score of the
model without that H and names it, once per MODEL, in its text and in the
JSON (hydrogens_left_out in the summary of the MODEL). With json=True
stdout is the JSON alone. The program runs in this process.
The command itself: tst_clashscore2_unbonded_h_command.py. The statistics
and MolProbity: tst_clashscore2_unbonded_h.py.
'''

line = "H or D not scored (no bonded heavy atom): "
unl_record = dict(chain_id="B", resseq="1", icode="", resname="UNL",
  altloc="", name="H11")

def unl_body(peptide):
  return peptide + t.unl.replace("TER\n", "") + t7.unl_h + "TER\n"

def in_process(tmp, text, *args):
  """(stdout, stderr, the result) of the program run in this process"""
  file_name = os.path.join(tmp, "model.pdb")
  with open(file_name, "w") as f:
    f.write(text)
  out, err = StringIO(), StringIO()
  with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
    result = run_program(program_class=program.Program,
      hide_parsing_output=True,
      args=[file_name, "keep_hydrogens=True"] + list(args))
  return out.getvalue(), err.getvalue(), result

def summary_of(result):
  return json.loads(result.as_JSON())["summary_results"]

def test_program_goes_on(peptide):
  """the three models: the score, one line that names the H, the list in
  the JSON; verbose=False: stdout is the number, the line is on stderr;
  json=True: stdout is the JSON. Two MODELs: a line for each. No such H: no
  line, no key"""
  models = [(label, text, record, t.reference(without)[1].get_clashscore())
    for label, text, without, record in h.cases(peptide)]
  models.append(("UNL H11", t.cryst1 + unl_body(peptide) + "END\n",
    unl_record, 1000. / 33))
  with tempfile.TemporaryDirectory() as tmp:
    for label, text, record, score in models:
      name = "%(resname)s %(chain_id)s %(resseq)s %(name)s" % record
      out, err, result = in_process(tmp, text)
      lines = out.splitlines()
      assert lines.count("clashscore = %.2f" % score) == 1, (label, lines)
      assert lines.count(line + name) == 1, (label, lines)
      assert out.count("H or D not scored") == 1, (label, out)
      summary = summary_of(result)
      assert list(summary) == [""], (label, list(summary))
      assert summary[""]["hydrogens_left_out"] == [record], (label, summary)
      assert approx_equal(summary[""]["clashscore"], score, eps=1.e-6,
        out=None), (label, summary)
    out, err, result = in_process(tmp, text, "verbose=False")
    assert out.strip() == "%s" % round(score, 2), out
    assert err.splitlines().count(line + name) == 1, err
    out, err, result = in_process(tmp, models[0][1], "json=True")
    assert json.loads(out)["summary_results"] == summary_of(result)
    assert summary_of(result)[""]["hydrogens_left_out"] == [h.water_record]
    assert "not scored" not in err, err
    # two MODELs
    body = unl_body(peptide)
    out, err, result = in_process(tmp, t6.two_models(body, body))
    assert [l for l in out.splitlines() if "H or D not scored" in l] == [
      "MODEL %s " % k + line + "UNL B 1 H11" for k in ("   1", "   2")], out
    assert [v["hydrogens_left_out"] for v in summary_of(result).values()] \
      == [[unl_record]] * 2
    # a model without such an H
    out, err, result = in_process(tmp, t.cryst1 + peptide + "END\n")
    assert "not scored" not in out, out
    assert "hydrogens_left_out" not in summary_of(result)[""]

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_program_goes_on(h.peptide_with_h())
    print("OK")
