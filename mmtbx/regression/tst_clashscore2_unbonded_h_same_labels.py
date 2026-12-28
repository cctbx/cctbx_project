import json
from io import StringIO
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_model_entry_11 as t11
from mmtbx.regression import tst_clashscore2_unbonded_h as h

'''
clashscore2 with an H that is left out (no bonded heavy atom) and is alone
in its residue group, which has the labels of another residue group that
keeps its atoms: one residue without restraints is reported, not two.
Two residue groups with the same labels that both keep heavy atoms:
tst_clashscore2_model_entry_11.py. MODELs that differ in a segid:
tst_clashscore2_unbonded_h_segid.py.
'''

def lines_of(result):
  out = StringIO()
  result.show_summary(out=out)
  return out.getvalue().splitlines()

def test_residue_of_which_nothing_is_scored(peptide):
  """UNL B 1 with three heavy atoms, and H11 alone in a second UNL B 1
  across a TER, in both orders, the segids blank and different: one residue
  with 3 clashes left out, in the result, the text and the JSON, as for
  the model without the H"""
  for tags in (("    ", "    "), ("SEG1", "SEG2")):
    heavy = t11.with_segid(t11.unl, tags[0]) + "TER\n"
    light = t11.with_segid(t7.unl_h, tags[1]) + "TER\n"
    dm, expected = t.reference(t.cryst1 + peptide + heavy + "END\n")
    residues = expected.residues_without_restraints
    assert residues == {"": [dict(chain_id="B", resseq="1", icode="",
      resname="UNL", num_clashes_left_out=3)]}, residues
    for ligands in (heavy + light, light + heavy):
      dm_2, result = t.reference(t.cryst1 + peptide + ligands + "END\n")
      label = (tags, ligands == heavy + light)
      assert result.hydrogens_left_out == {"": [t11.h11]}, label
      assert result.residues_without_restraints == residues, (label,
        result.residues_without_restraints)
      assert result.clash_dict == expected.clash_dict, label
      assert t.clash_list(result) == t.clash_list(expected), label
      lines = lines_of(result)
      assert lines[:-1] == lines_of(expected), (label, lines)
      assert lines[-1].endswith("UNL B 1 H11"), lines[-1]
      assert lines.count("Residues without restraints: UNL B 1") == 1, lines
      summary = json.loads(result.as_JSON())["summary_results"][""]
      assert summary.pop("hydrogens_left_out") == [t11.h11], label
      assert summary == json.loads(expected.as_JSON())["summary_results"][
        ""], (label, summary)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_residue_of_which_nothing_is_scored(h.peptide_with_h())
    print("OK")
