from iotbx.data_manager import DataManager
from libtbx.utils import null_out
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.validation import clashscore2
from scitbx.array_family import flex

'''
An atom of element X in the states a model can be in, through the class
and through clashscore2_of_model(). As read, the element is X. After the
interpretation the element is empty and the scatterer is "?", with
restraints or without, after unset_restraints_manager() and in a
selection: the atom is left out and named. After
reset_after_changing_hierarchy() the scatterer is the guess from the atom
name (U for UNK), so the atom is no longer told from one with a blank
element: the run stops as it did. ..._states_2.py: as read, and the reset.
'''

def in_state(text, state):
  model = t.model_from_str(text, process=False)
  model.set_stop_for_unknowns(False)
  model.set_log(null_out())
  if state != "read":
    model.process(make_restraints=state in ("unset", "reset"))
  if state == "unset": model.unset_restraints_manager()
  if state == "reset": model.reset_after_changing_hierarchy()
  if state == "selection":
    model = model.select(flex.bool(model.get_number_of_atoms(), True))
  return model

def by_class(model):
  dm = DataManager(['model'])
  dm.add_model("test", model)
  return clashscore2.clashscore2(hydrogens.default_probe_phil(), dm,
    keep_hydrogens=True, ignore_missing_restraints=True, out=null_out(),
    ccd_message_out=null_out())

def scatterer(model):
  return model.get_xray_structure().scatterers()[-1].scattering_type

def assert_left_out(peptide, state, has_restraints, is_processed,
    with_h_only=False):
  for label, text, without in x.cases(peptide)[:1 if with_h_only else 2]:
    dm, expected = t.reference(without)
    for route in (by_class, clashscore2.clashscore2_of_model):
      model = in_state(text, state)
      atom = model.get_hierarchy().atoms()[-1]
      assert (atom.name, atom.element) == (" UNK", ""), state
      assert scatterer(model) == "?", (state, scatterer(model))
      assert (model.get_restraints_manager() is not None, model.processed()) \
        == (has_restraints, is_processed), state
      result = route(model)
      x.assert_as_without(result, expected, (state, label, route.__name__))
      assert model.get_hierarchy().atoms()[-1].element == "", state

def test_without_restraints(peptide):
  """processed with make_restraints=False, with H and without"""
  assert_left_out(peptide, "no restraints", False, True)

def test_restraints_unset(peptide):
  """processed, then unset_restraints_manager()"""
  assert_left_out(peptide, "unset", False, True, with_h_only=True)

def test_selection(peptide):
  """all atoms selected after processing without restraints: neither
  restraints nor processed()"""
  assert_left_out(peptide, "selection", False, False, with_h_only=True)

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_h = h.peptide_with_h()
    test_without_restraints(peptide_h)
    test_restraints_unset(peptide_h)
    test_selection(peptide_h)
    print("OK")
