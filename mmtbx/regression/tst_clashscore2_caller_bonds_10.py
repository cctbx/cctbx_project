from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_caller_bonds_7 as b7
from mmtbx.regression import tst_clashscore2_caller_bonds_8 as b8
from mmtbx.regression import tst_clashscore2_caller_bonds_9 as b9
from mmtbx.regression import tst_clashscore2_model_entry as t

'''
The limit of tst_clashscore2_caller_bonds_9.py for the ideal length of a
geometry edit of the caller's interpretation: ALA CB and CYS SG 1.75 A
apart, and only the ideal length of the edit changes. 2.309 A and 2.310 A,
the limit, are within it; 2.311 A is not.
'''

def test_ideal_length_of_an_edit_at_the_limit():
  """no clash up to the ideal length 2.310 A; the seven clashes of two
  unlinked residues from 2.311 A on"""
  edit = b7.edit
  for old, new in (("chain A and resseq 2 and name OG", "chain A and name CB"),
      ("chain A and resseq 3 and name N", "chain B and name SG")):
    assert edit.count(old) == 1
    edit = edit.replace(old, new)
  assert edit.count("2.9") == 1
  for ideal, n_clashes in b9.ideals:
    model = b8.with_edit(b.ala_cys, edit.replace("2.9", "%.3f" % ideal))
    assert b.bonds_of(model) == (10, 0), b.bonds_of(model)
    b9.assert_clashes(model, n_clashes, ("edit", ideal))

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_ideal_length_of_an_edit_at_the_limit()
    print("OK")
