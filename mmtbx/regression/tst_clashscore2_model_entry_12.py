import contextlib
import os
import tempfile
from io import StringIO
from libtbx import easy_run
from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t

'''
Two copies of a chain: pdb_interpretation reports that the restraints were
copied from one to the other. mmtbx.clashscore2 prints this as before; the
model statistics with mmtbx.hydrogens.USE_OLD_REDUCE = False
(clashscore2.clashscore2_of_model()) print nothing.
The entry: tst_clashscore2_model_entry.py.
'''

# the peptide again as chain C, 8 A along z
second = "".join(l[:21] + "C" + l[22:46] + "%8.3f" % (float(l[46:54]) + 8)
  + l[54:] + "\n" for l in t.pdb_str.splitlines() if l.startswith("ATOM"))
two_copies = t.pdb_str + second + "TER\nEND\n"

def test_command_reports_the_copied_restraints():
  """mmtbx.clashscore2: the two lines of pdb_interpretation on stdout, once,
  and the score"""
  with tempfile.TemporaryDirectory() as tmp:
    file_name = os.path.join(tmp, "two_copies.pdb")
    with open(file_name, "w") as f:
      f.write(two_copies)
    result = easy_run.fully_buffered(
      'mmtbx.clashscore2 "%s" keep_hydrogens=False' % file_name)
  lines = result.stdout_lines
  assert result.return_code == 0, lines + result.stderr_lines
  assert lines.count("  Restraints were copied for chains:") == 1, lines
  i = lines.index("  Restraints were copied for chains:")
  assert lines[i + 1] == "    C", lines[i:i + 2]
  assert lines[-1] == "clashscore = 33.33", lines[-1]

def test_statistics_print_nothing():
  """clash() on the same model prints nothing"""
  model = t.model_from_str(two_copies)
  out = StringIO()
  with t.flag_off(), contextlib.redirect_stdout(out):
    clash = model.geometry_statistics(fast_clash=False,
      condensed_probe=False).clash()
  assert approx_equal(clash.score, 1000. / 30, eps=1.e-3, out=None)
  assert out.getvalue() == "", out.getvalue()

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_command_reports_the_copied_restraints()
    test_statistics_print_nothing()
    print("OK")
