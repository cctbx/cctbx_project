from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unknown_element_name_2 as n
from mmtbx.regression import tst_clashscore2_unknown_element_name_4 as n4
from mmtbx.validation import clashscore2

'''
The H and D of tst_clashscore2_unknown_element_name_4.py, which the
interpretation of the caller's model left without element and linked to
an N, through the model statistics, through clashscore2_of_model() and
with a hierarchy given beside the model, written with a blank element and
with X: the link is not taken over, the atom is left out as an H or D
without a bonded atom, and the peptide gets its H.
'''

def by_statistics(model):
  return b.clash_of(model).clashes

def by_hierarchy(model):
  return clashscore2.clashscore2_of_model(model,
    pdb_hierarchy=model.get_hierarchy().deep_copy())

def test_h_and_d_without_element():
  """H1 and D1 of UNL, blank and X, in an interpreted model: the score and
  the clashes of the peptide alone (one clash in 30 atoms); the model that
  was given keeps the atom without element"""
  dm, expected = t.reference(t.pdb_str + "END\n")
  assert len(t.clash_list(expected)) == 1
  for name, element, route in (
      ("H1", " ", by_statistics), ("H1", " ", by_hierarchy),
      ("H1", "X", clashscore2.clashscore2_of_model),
      ("D1", " ", by_statistics), ("D1", " ", by_hierarchy),
      ("D1", "X", clashscore2.clashscore2_of_model)):
    label = (name, element, route.__name__)
    model = t.model_from_str(t.pdb_str + n.row % (name, "UNL", element) +
      "END\n")
    atom = model.get_hierarchy().atoms()[-1]
    assert (atom.name.strip(), atom.element.strip()) == (name, ""), label
    with t.flag_off() as spy:
      result = route(model)
    assert spy.calls == [], (label, spy.calls)
    assert result.hydrogens_left_out == {"": [n4.record(name)]}, (label,
      result.hydrogens_left_out)
    assert result.unknown_element_left_out == {}, (label,
      result.unknown_element_left_out)
    assert result.probe_clashscore_manager.n_atoms == 30, (label,
      result.probe_clashscore_manager.n_atoms)
    assert approx_equal(result.get_clashscore(), 1000. / 30, eps=1.e-6,
      out=None), (label, result.get_clashscore())
    assert t.clash_list(result) == t.clash_list(expected), (label,
      t.clash_list(result))
    assert model.get_hierarchy().atoms()[-1].element.strip() == "", label

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_h_and_d_without_element()
    print("OK")
