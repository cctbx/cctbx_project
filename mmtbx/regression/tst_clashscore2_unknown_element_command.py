import os
import tempfile
from libtbx import easy_run
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.regression import tst_clashscore2_unknown_element_program as p

'''
The command mmtbx.clashscore2 on the peptide and one atom of element X
(tst_clashscore2_unknown_element.py), with the H of the model kept: exit
code 0, the score, and the line that names the atom. Without H, the JSON:
tst_clashscore2_unknown_element_command_2.py. The program in one process:
tst_clashscore2_unknown_element_program.py.
'''

def test_command_goes_on(peptide):
  label, with_h, without = x.cases(peptide)[0]
  with tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "unx.pdb")
    with open(file_name, "w") as f:
      f.write(with_h)
    result = easy_run.fully_buffered(
      'mmtbx.clashscore2 "%s" keep_hydrogens=True' % file_name)
  lines = result.stdout_lines
  assert result.return_code == 0, lines + result.stderr_lines
  assert lines.count("clashscore = 33.33") == 1, lines
  assert lines[-1] == p.line + p.name, lines

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_command_goes_on(h.peptide_with_h())
    print("OK")
