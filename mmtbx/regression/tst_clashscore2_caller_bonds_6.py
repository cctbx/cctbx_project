from mmtbx.regression import tst_clashscore2_caller_bonds_5 as b5
from mmtbx.regression import tst_clashscore2_model_entry as t

'''
The hydrogen bonds that the secondary structure and a reference model
restrain are kept with the bonds of the caller's model. They are not
given to the model that probe2 runs on, with
mmtbx.hydrogens.USE_OLD_REDUCE = False: the clash of the two atoms is
counted. The restraints of water: tst_clashscore2_caller_bonds_5.py.
'''

i_og, i_n = 9, 10

def peptide():
  model = t.model_from_str(t.pdb_str + "END\n")
  atoms = model.get_hierarchy().atoms()
  assert (atoms[i_og].id_str(), atoms[i_n].id_str()) == (
    'pdb=" OG  SER A   2 "', 'pdb=" N   ALA A   3 "')
  return model

def test_hydrogen_bonds():
  """SER OG and ALA N, 2.48 A apart, are the one clash of the peptide,
  also with a restraint of the origin hydrogen bonds or reference
  hydrogen bonds on the two"""
  expected = b5.by_both(peptide(), "no restraint")
  b5.assert_as(expected, expected, 1, "no restraint")
  for origin in ("hydrogen bonds", "reference hydrogen bonds"):
    model = peptide()
    b5.add_proxy(model, i_og, i_n, origin)
    assert b5.n_of_origin(model, origin) == 1, origin
    b5.assert_as(b5.by_both(model, origin), expected, 1, origin)

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_hydrogen_bonds()
    print("OK")
