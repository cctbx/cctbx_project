from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.validation import clashscore2
import iotbx.pdb

'''
clashscore2_of_model() with a hierarchy beside the model. A blank element
in that hierarchy is no sign of an unknown element: the atom is scored as
before. An atom that the interpretation of the model could not resolve is
taken over to the hierarchy by MODEL and labels, with altloc and segid,
when that match is not ambiguous, and then left out and named.
No match, and the statistics without H: ..._hierarchy_2.py.
'''

def blanked(text, all_atoms=False):
  """the element columns blank: of SER OG, or of every atom"""
  return "".join([l[:76] + "  \n" if l.startswith(("ATOM", "HETATM")) and
    (all_atoms or l[12:16] == " OG ") else l for l in text.splitlines(True)])

def hierarchy_of(text):
  return iotbx.pdb.input(lines=text.splitlines(),
    source_info=None).construct_hierarchy()

def test_blank_element_in_the_hierarchy(peptide):
  """a processed peptide and a hierarchy made from text in which SER OG, or
  every atom, has no element: the score, the clash and the 30 atoms of the
  peptide, nothing named"""
  for label, text in (("with H", t.cryst1 + peptide + "END\n"),
                      ("without H", t.pdb_str + "END\n")):
    dm, expected = t.reference(text)
    assert round(expected.get_clashscore(), 2) == 33.33, label
    model = t.model_from_str(text)
    for all_atoms in (False, True):
      root = hierarchy_of(blanked(text, all_atoms))
      elements = list(root.atoms().extract_element())
      assert elements.count("  ") == (len(elements) if all_atoms else 1)
      result = clashscore2.clashscore2_of_model(model, pdb_hierarchy=root)
      assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
        eps=1.e-6, out=None), (label, all_atoms, result.get_clashscore())
      assert t.clash_list(result) == t.clash_list(expected), (label, all_atoms)
      assert result.unknown_element_left_out == {}, (label, all_atoms,
        result.unknown_element_left_out)
      assert result.hydrogens_left_out == {}, (label, all_atoms)
      assert result.hydrogenated_model.get_hierarchy().atoms_size() == 30
      assert list(root.atoms().extract_element()) == elements

def with_blank_og(model):
  root = model.get_hierarchy().deep_copy()
  for atom in root.atoms():
    if atom.name == " OG ": atom.element = ""
  return root

def test_unx_and_blank_og(peptide):
  """an UNX atom of the processed model and a SER OG that has no element
  in the hierarchy only: UNK is left out, OG is scored"""
  for label, text, without in x.cases(peptide):
    dm, expected = t.reference(without)
    model = t.model_from_str(text)
    result = clashscore2.clashscore2_of_model(model,
      pdb_hierarchy=with_blank_og(model))
    x.assert_as_without(result, expected, label)

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_h = h.peptide_with_h()
    test_blank_element_in_the_hierarchy(peptide_h)
    test_unx_and_blank_og(peptide_h)
    print("OK")
