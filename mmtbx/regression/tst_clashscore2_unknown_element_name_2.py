from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unknown_element_states as s
from mmtbx.validation import clashscore2

'''
The atoms that the interpretation of a model left without element (no
element, scatterer "?"), through the class and through
clashscore2_of_model(): the name decides. An atom whose name reads as an
element is scored as that element, one whose name reads as none is left
out and named, and an atom of the residue UNX is left out whatever its
name (the atom name UNK: tst_clashscore2_unknown_element_name_3.py). The
model that was given keeps its atoms without element.
The MolProbity command on a file without element columns:
tst_clashscore2_unknown_element_name.py.
'''

# an atom of element X, 2.0 A from GLY N
row = "HETATM   99  %-3s %s X 999       6.000   8.300   8.200  1.00 20.00" + \
  "           %s\n"

def test_the_name_and_the_residue_unx():
  """interpreted models with an atom that was read with element X (no
  element, scatterer "?"): C1 of UNL is scored as carbon; Q1 of UNL, whose
  name reads as no element, and C1 of UNX are left out and named"""
  for name, resname, scored in (("C1", "UNL", True), ("Q1", "UNL", False),
                                ("C1", "UNX", False)):
    text = t.pdb_str + row % (name, resname, "X") + "END\n"
    if scored: same = t.pdb_str + row % (name, resname, "C") + "END\n"
    else: same = t.pdb_str + "END\n"
    dm, expected = t.reference(same)
    record = dict(chain_id="X", resseq="999", icode="", resname=resname,
      altloc="", name=name)
    # with restraints: C1 of UNL only, for the time
    for state in ("no restraints", "restraints")[:2 if scored else 1]:
      for route in (s.by_class, clashscore2.clashscore2_of_model)[
          state == "restraints":]:
        label = (name, resname, state, route.__name__)
        model = s.in_state(text, "read")
        model.process(make_restraints=state == "restraints")
        atom = model.get_hierarchy().atoms()[-1]
        assert (atom.name.strip(), atom.element) == (name, ""), label
        assert s.scatterer(model) == "?", label
        result = route(model)
        assert result.unknown_element_left_out == (
          {} if scored else {"": [record]}), (label,
          result.unknown_element_left_out)
        assert approx_equal(result.get_clashscore(),
          expected.get_clashscore(), eps=1.e-6, out=None), (label,
          result.get_clashscore())
        assert t.clash_list(result) == t.clash_list(expected), label
        assert result.probe_clashscore_manager.n_atoms == \
          expected.probe_clashscore_manager.n_atoms, label
        assert model.get_hierarchy().atoms()[-1].element == "", label

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_the_name_and_the_residue_unx()
    print("OK")
