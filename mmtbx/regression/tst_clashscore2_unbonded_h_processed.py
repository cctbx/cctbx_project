from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.validation import clashscore2

'''
clashscore2 with keep_processed_model=True when an H without a bonded
heavy atom is left out and other H stay (tst_clashscore2_unbonded_h.py):
the model that is kept is the model without that H, with its restraints.
undowser2 takes it in place of interpreting the model again, and probe2
stops on such an H. When the last H is left out:
tst_clashscore2_unbonded_h_placement_5.py.
bonded_atoms() needs the selection of the H and D.
'''

def names(model):
  return [(a.parent().resname, a.name.strip())
    for a in model.get_hierarchy().atoms()]

def test_kept_model_is_without_the_h(peptide):
  """the peptide with its H and a water H without its O: processed_model
  and processed_master have no HOH H1 and as many atoms as
  hydrogenated_model. Two MODELs: processed_master is the first, without
  its H"""
  dm, result = t.reference(t.cryst1 + peptide + h.water_h + "END\n",
    keep_processed_model=True)
  assert result.hydrogens_left_out == {"": [h.water_record]}
  assert result.processed_model is not None
  assert result.processed_model is result.processed_master
  assert result.processed_model.get_restraints_manager() is not None
  for model in (result.processed_model, result.hydrogenated_model):
    assert ("HOH", "H1") not in names(model), names(model)
    assert model.get_hierarchy().atoms_size() == 30
  assert ("HOH", "H1") in names(dm.get_model())
  dm, two = t.reference(t6.two_models(peptide + h.water_h, peptide),
    keep_processed_model=True)
  assert two.hydrogens_left_out == {"   1": [h.water_record]}
  assert two.processed_model is None
  assert ("HOH", "H1") not in names(two.processed_master)
  assert two.processed_master.get_hierarchy().atoms_size() == 30
  return result.processed_model

def test_bonded_atoms_needs_hd(model):
  """no default for hd; with it, every atom of the peptide has a bond to
  a heavy atom"""
  try:
    clashscore2.bonded_atoms(model)
  except TypeError as e:
    assert "hd" in str(e), str(e)
  else:
    raise AssertionError("bonded_atoms() without hd")
  bonded, to_heavy = clashscore2.bonded_atoms(model, model.get_hd_selection())
  assert bonded.count(False) == 0 and to_heavy.count(False) == 0

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_bonded_atoms_needs_hd(
      test_kept_model_is_without_the_h(h.peptide_with_h()))
    print("OK")
