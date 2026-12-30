import os
import tempfile
import mmtbx.command_line.molprobity
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
In an interpreted model an atom without element whose scatterer is "?" is
given the element that its name reads as, as in a model as read; only an
atom whose name reads as no element is left out as of unknown element, and
an atom of the residue UNX or with the name UNK always: the PDB defines
UNX as an unknown atom or ion, and the name UNK would read as uranium. So
with mmtbx.hydrogens.USE_OLD_REDUCE = False a ligand without restraints
that was written without the element columns is scored by MolProbity as
the same file with the columns. The states of a model and the residue UNX:
tst_clashscore2_unknown_element_name_2.py. The atom name UNK:
..._name_3.py; UNK of UNX: tst_clashscore2_unknown_element.py and
..._states.py. The returned model: ..._unknown_element_scatterers.py.
'''

# no restraints; C1 is 2.6 A from ALA CB
ligand = """\
HETATM   16  C1  UNL B   1      17.210  10.170  11.160  1.00 20.00           C
HETATM   17  O1  UNL B   1      18.200  10.000  11.800  1.00 20.00           O
"""

def without_element_columns(text):
  return "".join([(l[:66] if l[:6] in ("ATOM  ", "HETATM") else l) + "\n"
    for l in text.splitlines()])

def molprobity_command(file_name, directory):
  """the command phenix.molprobity in directory; the result is its
  validation object"""
  here = os.getcwd()
  os.mkdir(directory)
  os.chdir(directory)
  try:
    validation, cmdline = mmtbx.command_line.molprobity.run(
      args=[file_name, "flags.nqh=False"], out=null_out(),
      ignore_missing_modules=True, return_input_objects=True)
    return validation
  finally:
    os.chdir(here)

def test_command_without_element_columns():
  """the peptide and the ligand through the MolProbity command, with the
  element columns and without: the same score and clashes, two of them at
  the ligand, and no atom left out"""
  text = t.pdb_str + ligand + "END\n"
  cut = without_element_columns(text)
  assert cut != text and len(cut.splitlines()) == len(text.splitlines())
  found = []
  with tempfile.TemporaryDirectory() as tmp:
    for name, content in (("columns", text), ("no_columns", cut)):
      file_name = os.path.join(tmp, name + ".pdb")
      with open(file_name, "w") as f:
        f.write(content)
      with t.flag_off() as spy:
        result = molprobity_command(file_name, os.path.join(tmp, name))
      assert spy.calls == [], (name, spy.calls)
      clashes = result.clashes
      assert isinstance(clashes, clashscore2.clashscore2), name
      assert clashes.unknown_element_left_out == {}, (name,
        clashes.unknown_element_left_out)
      assert approx_equal(clashes.get_clashscore(), 3000. / 32, eps=1.e-6,
        out=None), (name, clashes.get_clashscore())
      assert len([c for c in t.clash_list(clashes) if "UNL" in c[1]]) == 2, (
        name, t.clash_list(clashes))
      found.append(t.clash_list(clashes))
  assert found[0] == found[1], found

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_command_without_element_columns()
    print("OK")
