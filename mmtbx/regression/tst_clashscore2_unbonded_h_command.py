import os
import tempfile
from libtbx import easy_run
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unbonded_h_program as p

'''
The command mmtbx.clashscore2 with keep_hydrogens=True on the peptide with
its H and UNL with one H (the model of tst_clashscore2_model_entry_7.py):
exit code 0, the score, and the line that names the H that is not scored.
The program in one process, the other models, the JSON:
tst_clashscore2_unbonded_h_program.py.
'''

def test_command_goes_on(peptide):
  with tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "unl_h.pdb")
    with open(file_name, "w") as f:
      f.write(t.cryst1 + p.unl_body(peptide) + "END\n")
    result = easy_run.fully_buffered(
      'mmtbx.clashscore2 "%s" keep_hydrogens=True' % file_name)
  lines = result.stdout_lines
  assert result.return_code == 0, lines + result.stderr_lines
  assert lines.count("clashscore = 30.30") == 1, lines
  assert lines.count(p.line + "UNL B 1 H11") == 1, lines
  assert lines[-1] == p.line + "UNL B 1 H11", lines

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_command_goes_on(h.peptide_with_h())
    print("OK")
