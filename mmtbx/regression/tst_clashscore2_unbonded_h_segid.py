from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.regression import tst_clashscore2_model_entry_11 as t11
from mmtbx.regression import tst_clashscore2_unbonded_h as h

'''
clashscore2 with an H or D that is left out (no bonded heavy atom) in two
MODELs that differ in a segid: the second MODEL is not given the first
one's interpretation, and its H is found and named too.
A residue group that is only such an H:
tst_clashscore2_unbonded_h_same_labels.py.
'''

def test_another_segid_in_the_second_model(peptide):
  """UNL B 1 with H11, and a water H without its O: SEG1 in the first MODEL
  and SEG2 in the second. Both MODELs are scored, as without the H, and
  both H are named. The class; for UNL also the entry"""
  for label, light, heavy, record in (
      ("UNL", t7.unl_h, t11.unl, t11.h11),
      ("HOH", h.water_h, "", h.water_record)):
    def text(with_h):
      return t6.two_models(*[peptide + t11.with_segid(
        heavy + (light if with_h else ""), segid) + "TER\n"
        for segid in ("SEG1", "SEG2")])
    dm, expected = t.reference(text(False))
    dm_2, result = t.reference(text(True))
    results = [result]
    if heavy:
      with t.flag_off():
        model, entry = t11.score(text(True))
      results.append(entry)
    for r in results:
      assert len(r.clash_dict) == 2, (label, r.clash_dict)
      assert r.clash_dict == expected.clash_dict, (label, r.clash_dict)
      assert r.list_dict.keys() == expected.list_dict.keys(), label
      assert list(r.hydrogens_left_out.values()) == [[record], [record]], (
        label, r.hydrogens_left_out)
      assert r.residues_without_restraints == \
        expected.residues_without_restraints, label
      atoms = r.hydrogenated_model.get_hierarchy().atoms()
      assert sorted(set(a.segid for a in atoms if a.segid.strip())) == (
        ["SEG1", "SEG2"] if heavy else []), label

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_h = h.peptide_with_h()
    test_another_segid_in_the_second_model(peptide_h)
    print("OK")
