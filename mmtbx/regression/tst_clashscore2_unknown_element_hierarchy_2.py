from libtbx.utils import Sorry
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unknown_element as x
from mmtbx.validation import clashscore2
import mmtbx.model.statistics

'''
See tst_clashscore2_unknown_element_hierarchy.py: a hierarchy in which the
unresolved atom of the model has no single match, and the hierarchy with H
that the statistics hand over beside the model without H.
'''

def test_no_match_is_not_taken_over(peptide):
  """UNK matches once on a copy of the hierarchy, and not when only the
  MODEL id or only the altloc differs. The hierarchy has the UNX atom
  under another segid, or twice: no atom is taken over, and the run stops
  as it did"""
  label, text, without = x.cases(peptide)[0]
  model = t.model_from_str(text)
  root = model.get_hierarchy().deep_copy()
  i, = clashscore2._without_element_in(root, model)
  assert root.atoms()[i].name == " UNK"
  root.only_model().id = "   9"
  assert clashscore2._without_element_in(root, model) == [], "MODEL"
  root.only_model().id = model.get_hierarchy().only_model().id
  assert clashscore2._without_element_in(root, model) == [i]
  root.atoms()[i].parent().altloc = "B"
  assert clashscore2._without_element_in(root, model) == [], "altloc"
  other = model.get_hierarchy().deep_copy()
  for atom in other.atoms():
    if atom.name == " UNK": atom.segid = "SEG9"
  twice = model.get_hierarchy().deep_copy()
  chain = twice.only_model().chains()[-1]
  chain.append_residue_group(chain.residue_groups()[-1].detached_copy())
  twice.atoms().reset_i_seq()
  for root, message in ((other, "unknown scattering type symbols: 1"),
                        (twice, "groups of duplicate atom labels: 1")):
    try:
      clashscore2.clashscore2_of_model(model, pdb_hierarchy=root)
    except Sorry as e:
      assert message in str(e), str(e)
    else:
      raise AssertionError("no Sorry")

def test_statistics_without_h(peptide):
  """the statistics of the model without its H: they set the H aside and
  hand the hierarchy with H over beside the model without"""
  label, text, without = x.cases(peptide)[0]
  dm, expected = t.reference(without)
  model = t.model_from_str(text)
  with t.flag_off() as spy:
    statistics = mmtbx.model.statistics.geometry(model=model,
      use_hydrogens=False, fast_clash=False, condensed_probe=False)
    assert statistics.hierarchy_with_h is not None
    assert statistics.model.get_hierarchy().atoms_size() < \
      statistics.hierarchy_with_h.atoms_size()
    clash = statistics.clash()
  assert spy.calls == [], spy.calls
  x.assert_as_without(clash.clashes, expected, label)

if __name__ == "__main__":
  if t.data_available(validation=True):
    peptide_h = h.peptide_with_h()
    test_no_match_is_not_taken_over(peptide_h)
    test_statistics_without_h(peptide_h)
    print("OK")
