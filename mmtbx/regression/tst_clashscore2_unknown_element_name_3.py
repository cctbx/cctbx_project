from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unknown_element_name_2 as n
from mmtbx.regression import tst_clashscore2_unknown_element_states as s
from mmtbx.validation import clashscore2

'''
The atom name UNK, with mmtbx.hydrogens.USE_OLD_REDUCE = False: an atom
that the interpretation of a model left without element (no element,
scatterer "?") and that is named UNK is of unknown element in any residue,
as the atoms of UNX are. Its name would read as uranium. An atom UNK that
was given as uranium is scored. The other names and the residue UNX:
tst_clashscore2_unknown_element_name_2.py.
'''

def test_the_atom_name_unk():
  """UNK of UNL, 2.0 A from GLY N, written with a blank element and with
  X: left out and named, the score that of the peptide alone (one clash in
  30 atoms). Written as U: scored, the same one clash, SER OG to ALA N, in
  31 atoms"""
  dm, expected = t.reference(t.pdb_str + "END\n")
  assert expected.probe_clashscore_manager.n_atoms == 30
  assert approx_equal(expected.get_clashscore(), 1000. / 30, eps=1.e-6,
    out=None)
  record = dict(chain_id="X", resseq="999", icode="", resname="UNL",
    altloc="", name="UNK")
  for element in (" ", "X", "U"):
    text = t.pdb_str + n.row % ("UNK", "UNL", element) + "END\n"
    for state, route in (("no restraints", s.by_class),
                         ("restraints", clashscore2.clashscore2_of_model)):
      label = (element, state)
      model = s.in_state(text, "read")
      model.process(make_restraints=state == "restraints")
      atom = model.get_hierarchy().atoms()[-1]
      given = "U" if element == "U" else ""
      assert (atom.name.strip(), atom.element.strip()) == ("UNK", given), label
      assert s.scatterer(model) == ("U" if given else "?"), label
      result = route(model)
      scored = [a.element.strip() for a in
        result.hydrogenated_model.get_hierarchy().atoms()
        if a.name.strip() == "UNK"]
      if given:
        assert result.unknown_element_left_out == {}, (label,
          result.unknown_element_left_out)
        assert scored == ["U"], (label, scored)
        assert result.probe_clashscore_manager.n_atoms == 31, label
        assert approx_equal(result.get_clashscore(), 1000. / 31, eps=1.e-6,
          out=None), (label, result.get_clashscore())
        assert t.clash_list(result) == t.clash_list(expected), label
        assert [("SER  OG" in c[0], "ALA  N" in c[1])
          for c in t.clash_list(result)] == [(True, True)], (label,
          t.clash_list(result))
      else:
        assert result.unknown_element_left_out == {"": [record]}, (label,
          result.unknown_element_left_out)
        assert scored == [], (label, scored)
        assert result.probe_clashscore_manager.n_atoms == 30, label
        assert approx_equal(result.get_clashscore(),
          expected.get_clashscore(), eps=1.e-6, out=None), (label,
          result.get_clashscore())
        assert t.clash_list(result) == t.clash_list(expected), label
      assert model.get_hierarchy().atoms()[-1].element.strip() == given, label

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_the_atom_name_unk()
    print("OK")
