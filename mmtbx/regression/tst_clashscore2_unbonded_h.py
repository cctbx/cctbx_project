import libtbx.load_env
from libtbx.test_utils import approx_equal
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.validation import clashscore2
import mmtbx.validation.molprobity

'''
clashscore2 does not score an H or D that has no bond to a heavy atom in
the model as probe2 gets it, in any residue: probe2 stops on an H without a
neighbour. The H is named in hydrogens_left_out, and the score and the
clashes are those of the model without it. So with
mmtbx.hydrogens.USE_OLD_REDUCE = False the model statistics and MolProbity
give a score for a water H without its O and for an H with a name that the
restraints do not have. With the flag on nothing of this is used.
In a residue without restraints: tst_clashscore2_model_entry_7.py. The
command: tst_clashscore2_unbonded_h_program.py. The last H of the input:
tst_clashscore2_unbonded_h_placement.py. MODELs that differ in a segid:
tst_clashscore2_unbonded_h_segid.py. A residue of which no atom stays:
tst_clashscore2_unbonded_h_same_labels.py. The processed model that is
kept: tst_clashscore2_unbonded_h_processed.py. An atom of element X:
tst_clashscore2_unknown_element.py.
'''

# a water H without its O
water_h = ("HETATM   31  H1  HOH W   1       5.000   5.000  15.000  1.00 20.00"
  "           H\n")
water_record = dict(chain_id="W", resseq="1", icode="", resname="HOH",
  altloc="", name="H1")
ala_record = dict(chain_id="A", resseq="3", icode="", resname="ALA",
  altloc="", name="HXX")

def peptide_with_h():
  """the peptide with the H of reduce2, without CRYST1 and END"""
  model = t7.scored_copy(t.model_from_str(t.models[0][1]))
  return t7.rows(model).split("\n", 1)[1] + "TER\n"

def cases(peptide):
  """(label, the model with the H, the model without it, its record)"""
  hb1 = [l for l in peptide.splitlines() if " HB1 ALA A   3" in l]
  assert len(hb1) == 1, hb1
  renamed = peptide.replace(hb1[0], hb1[0].replace(" HB1 ", " HXX "))
  return (
    ("water H", t.cryst1 + peptide + water_h + "END\n",
      t.cryst1 + peptide + "END\n", water_record),
    ("ALA HXX", t.cryst1 + renamed + "END\n",
      t.cryst1 + peptide.replace(hb1[0] + "\n", "") + "END\n", ala_record))

def assert_as_without(result, expected, record, label):
  assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
    eps=1.e-6, out=None), (label, result.get_clashscore())
  assert t.clash_list(result) == t.clash_list(expected), label
  assert result.hydrogens_left_out == {"": [record]}, (label,
    result.hydrogens_left_out)
  assert result.residues_without_restraints == \
    expected.residues_without_restraints, label
  assert (record["resname"], record["name"]) not in [
    (a.parent().resname, a.name.strip()) for a in
    result.hydrogenated_model.get_hierarchy().atoms()], label

def test_unbonded_h_in_a_residue_with_restraints(peptide):
  """a water H without its O, and ALA HB1 named HXX: the class as the
  command runs it, the statistics and MolProbity give the score and the
  clashes of the model without that H, and name it; the model keeps it"""
  for label, text, without, record in cases(peptide):
    dm, expected = t.reference(without)
    assert expected.hydrogens_left_out == {}, label
    assert len(expected.results) == 1, label
    dm_2, result = t.reference(text)
    assert_as_without(result, expected, record, label)
    model = t.model_from_str(text)
    n_h = model.get_hd_selection().count(True)
    with t.flag_off() as spy:
      clash = model.geometry_statistics(use_hydrogens=True,
        fast_clash=False, condensed_probe=False).clash()
      mp = mmtbx.validation.molprobity.molprobity(
        model=t.model_from_str(text), keep_hydrogens=True,
        flags=t.no_flips())
    assert spy.calls == [], (label, spy.calls)
    assert model.get_hd_selection().count(True) == n_h, label
    assert_as_without(clash.clashes, expected, record, label)
    assert approx_equal(clash.score, expected.get_clashscore(), eps=1.e-6,
      out=None), (label, clash.score)
    assert approx_equal(mp.clashscore(), expected.get_clashscore(),
      eps=1.e-6, out=None), (label, mp.clashscore())
    assert mp.clashes.hydrogens_left_out == {"": [record]}, label

def test_flag_on(peptide):
  """the flag on: the old pair scores the model, and its result has
  nothing of clashscore2"""
  label, text, without, record = cases(peptide)[0]
  assert hydrogens.use_old_reduce()
  clash = t.model_from_str(text).geometry_statistics(use_hydrogens=True,
    fast_clash=False, condensed_probe=False).clash()
  assert clash.score is not None
  assert not isinstance(clash.clashes, clashscore2.clashscore2)
  assert not hasattr(clash.clashes, "hydrogens_left_out")

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_h = peptide_with_h()
    test_unbonded_h_in_a_residue_with_restraints(peptide_h)
    if libtbx.env.has_module("reduce") and libtbx.env.has_module("probe"):
      test_flag_on(peptide_h)
    else:
      print("Skipping test_flag_on: needs the reduce and probe modules")
    print("OK")
