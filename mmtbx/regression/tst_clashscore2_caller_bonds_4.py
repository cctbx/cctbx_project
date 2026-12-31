from mmtbx.regression import tst_clashscore2_caller_bonds_3 as b3
from mmtbx.regression import tst_clashscore2_model_entry as t

'''
The ensemble of tst_clashscore2_caller_bonds_3.py with the bond of the
caller in the last MODEL alone and in every other MODEL: no further
interpretation, and the clashes by MODEL.
'''

def test_bond_in_later_models():
  """the bond in MODEL 5 alone; in MODELs 1, 3 and 5"""
  b3.check([4])
  b3.check([0, 2, 4])

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_bond_in_later_models()
    print("OK")
