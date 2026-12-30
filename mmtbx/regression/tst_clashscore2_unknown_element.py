import libtbx.load_env
from libtbx.test_utils import approx_equal
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.validation import clashscore2
import mmtbx.validation.molprobity

'''
clashscore2 does not score an atom of element X (an UNX atom of the PDB):
the interpretation of the model, which probe2 needs, stops on an element it
does not know. The atom is taken out of the copy before H are placed, it is
named in unknown_element_left_out, and the score and the clashes are those
of the model without it. So with mmtbx.hydrogens.USE_OLD_REDUCE = False the
model statistics and MolProbity give a score for such a model, with its own
H and without. With the flag on nothing of this is used.
The options, a model in a box: tst_clashscore2_unknown_element_2.py. An H
of the atom, MODELs, the last H of the input: ..._3.py. The command:
..._program.py, ..._command.py and ..._command_2.py. A hierarchy beside
the model: ..._hierarchy.py and ..._hierarchy_2.py. The states of a model
(as read, without restraints, a selection, after a reset): ..._states.py
and ..._states_2.py. An atom without element whose name reads as an
element: ..._name.py and ..._name_2.py.
'''

# 2.0 A from GLY N: a clash if it were scored
unx = ("HETATM   99  UNK UNX X 999       6.000   8.000   8.000  1.00 20.00"
  "           X\n")
unx_record = dict(chain_id="X", resseq="999", icode="", resname="UNX",
  altloc="", name="UNK")
unx_h = ("HETATM  100  H1  UNX X 999       5.000   8.000   8.000  1.00 20.00"
  "           H\n")
unx_h_record = dict(unx_record, name="H1")
no_h = t.pdb_str.split("\n", 1)[1]

def cases(peptide):
  """(label, the model with the atom, the model without it)"""
  return (("with H", t.cryst1 + peptide + unx + "END\n",
            t.cryst1 + peptide + "END\n"),
          ("without H", t.cryst1 + no_h + unx + "END\n", t.pdb_str + "END\n"))

def assert_as_without(result, expected, label, hydrogens={}):
  assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
    eps=1.e-6, out=None), (label, result.get_clashscore())
  assert t.clash_list(result) == t.clash_list(expected), label
  assert result.unknown_element_left_out == {"": [unx_record]}, (label,
    result.unknown_element_left_out)
  assert result.hydrogens_left_out == hydrogens, (label,
    result.hydrogens_left_out)
  assert result.residues_without_restraints == \
    expected.residues_without_restraints, label
  atoms = result.hydrogenated_model.get_hierarchy().atoms()
  assert "UNX" not in [a.parent().resname for a in atoms], label
  assert atoms.size() == \
    expected.hydrogenated_model.get_hierarchy().atoms_size(), label

def test_statistics_and_molprobity(peptide):
  """the peptide and one atom of element X, with the H of reduce2 and
  without H: the class as the command runs it, the statistics and
  MolProbity give the score and the clashes of the model without that
  atom, and name it; the model that was given keeps it"""
  for label, text, without in cases(peptide):
    dm, expected = t.reference(without)
    assert expected.unknown_element_left_out == {}, label
    assert len(expected.results) == 1, label
    dm_2, result = t.reference(text)
    assert_as_without(result, expected, label)
    model = t.model_from_str(text)
    before = t.atoms_of(model)
    assert before[0][-1].count("UNX") == 1, before[0][-1]
    with t.flag_off() as spy:
      clash = model.geometry_statistics(use_hydrogens=True,
        fast_clash=False, condensed_probe=False).clash()
      mp = mmtbx.validation.molprobity.molprobity(
        model=t.model_from_str(text), keep_hydrogens=True,
        flags=t.no_flips())
    assert spy.calls == [], (label, spy.calls)
    assert t.atoms_of(model)[0] == before[0], label
    assert clash.clashes is not None, label
    assert_as_without(clash.clashes, expected, label)
    assert approx_equal(clash.score, expected.get_clashscore(), eps=1.e-6,
      out=None), (label, clash.score)
    assert approx_equal(mp.clashscore(), expected.get_clashscore(),
      eps=1.e-6, out=None), (label, mp.clashscore())
    assert mp.clashes.unknown_element_left_out == {"": [unx_record]}, label

def test_flag_on(peptide):
  """the flag on: the old pair scores the model, and its result has
  nothing of clashscore2"""
  label, text, without = cases(peptide)[0]
  assert hydrogens.use_old_reduce()
  clash = t.model_from_str(text).geometry_statistics(use_hydrogens=True,
    fast_clash=False, condensed_probe=False).clash()
  assert clash.score is not None
  assert not isinstance(clash.clashes, clashscore2.clashscore2)
  assert not hasattr(clash.clashes, "unknown_element_left_out")

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_h = h.peptide_with_h()
    test_statistics_and_molprobity(peptide_h)
    if libtbx.env.has_module("reduce") and libtbx.env.has_module("probe"):
      test_flag_on(peptide_h)
    else:
      print("Skipping test_flag_on: needs the reduce and probe modules")
    print("OK")
