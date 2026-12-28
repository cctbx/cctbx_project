import json
import os
import tempfile
from libtbx import easy_run
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unknown_element as x

'''
The command mmtbx.clashscore2 on the peptide without H and one atom of
element X (tst_clashscore2_unknown_element.py), with json=True: exit code
0, H are placed, and stdout is the JSON alone, with the score of the model
without that atom, and the atom. With the H of the model kept:
tst_clashscore2_unknown_element_command.py.
'''

def test_command_places_h():
  with tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "unx.pdb")
    with open(file_name, "w") as f:
      f.write(t.cryst1 + x.no_h + x.unx + "END\n")
    result = easy_run.fully_buffered(
      'mmtbx.clashscore2 "%s" json=True' % file_name)
  assert result.return_code == 0, result.stderr_lines
  summary = json.loads("\n".join(result.stdout_lines))["summary_results"]
  assert list(summary) == [""], summary
  assert summary[""]["unknown_element_left_out"] == [x.unx_record], summary
  assert summary[""]["num_clashes"] == 1, summary
  assert "%.2f" % summary[""]["clashscore"] == "33.33", summary

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_command_places_h()
    print("OK")
