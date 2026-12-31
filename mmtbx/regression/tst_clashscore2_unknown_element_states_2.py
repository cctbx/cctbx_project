from libtbx.utils import Sorry
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.regression import tst_clashscore2_unknown_element_states as s
from mmtbx.validation import clashscore2

'''
See tst_clashscore2_unknown_element_states.py: the model as read, and the
model after reset_after_changing_hierarchy().
'''

def test_as_read(peptide):
  """read with a unit cell and not processed: element X, no X-ray
  structure. The entry does not build one to ask for the neutron table,
  and the class and the entry leave the atom out"""
  for label, text, without in x.cases(peptide):
    dm, expected = t.reference(without)
    for route in (s.by_class, clashscore2.clashscore2_of_model):
      model = s.in_state(text, "read")
      assert model.crystal_symmetry().unit_cell() is not None
      assert model.get_hierarchy().atoms()[-1].element == " X"
      assert model.scattering_dictionary() is None
      result = route(model)
      x.assert_as_without(result, expected, (label, route.__name__))
      assert model.scattering_dictionary() is None, (label, route.__name__)

def test_after_reset(peptide):
  """after reset_after_changing_hierarchy() the atom has no element and
  the scatterer U, the guess from the name UNK, as an atom would that
  never had an element: it is not taken for unknown. With H the
  interpretation of the copy stops, without H that of the placement"""
  for label, text, without in x.cases(peptide):
    for route in (s.by_class, clashscore2.clashscore2_of_model):
      model = s.in_state(text, "reset")
      assert model.get_hierarchy().atoms()[-1].element == ""
      assert s.scatterer(model) == "U", s.scatterer(model)
      assert model.processed()
      try:
        route(model)
      except Sorry as e:
        assert "Fatal problems interpreting model file" in str(e), (label,
          str(e))
        assert "unknown scattering type symbols: 1" in str(e), (label, str(e))
      else:
        raise AssertionError("no error: %s" % label)

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_h = h.peptide_with_h()
    test_as_read(peptide_h)
    test_after_reset(peptide_h)
    print("OK")
