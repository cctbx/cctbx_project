import gc
from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_model_entry_6 as t6
from mmtbx.regression import tst_clashscore2_model_entry_7 as t7
from mmtbx.validation import clashscore2

'''
clashscore2.clashscore2_of_model() with mmtbx.hydrogens.USE_OLD_REDUCE =
False when an H without a bonded atom is left out of the copy that is
scored (tst_clashscore2_model_entry_7.py): the atoms of that copy have
their parents in it; a MODEL of which no atom would stay stops with a
Sorry that names it; two residues with the same labels and different
segids lose their H both.
The order of the atoms: tst_clashscore2_model_entry_10.py.
'''

unl = t.unl.replace("TER\n", "")
unl_d = t7.unl_h.replace("H11", "D11").replace(" H\n", " D\n")
h11 = dict(chain_id="B", resseq="1", icode="", resname="UNL", altloc="",
  name="H11")

def with_segid(text, segid, dx=0.):
  return "".join(l[:30] + "%8.3f" % (float(l[30:38]) + dx) + l[38:72] + segid
    + l[76:] + "\n" for l in text.splitlines())

def score(text):
  """the model (held) and the result"""
  model = t.model_from_str(text, process=False)
  return model, clashscore2.clashscore2_of_model(model)

def parents_in_the_copy(result, label):
  """after a collection, every atom of the scored copy has its parent in
  that copy"""
  gc.collect()
  root = result.hydrogenated_model.get_hierarchy()
  groups = set(ag.memory_id() for ag in root.atom_groups())
  for atom in root.atoms():
    parent = atom.parent()
    assert parent is not None, (label, atom.name)
    assert parent.memory_id() in groups, (label, atom.id_str())
  assert "GLY" in root.atoms()[0].id_str(), label

def test_parents_and_two_models(peptide):
  """one MODEL and two, H11 left out of each: the parents of the atoms that
  were scored; the score of the first MODEL"""
  body = peptide + unl + t7.unl_h + "TER\n"
  with t.flag_off():
    model_1, one = score(t.cryst1 + body + "END\n")
    parents_in_the_copy(one, "one MODEL")
    model_2, two = score(t6.two_models(body, body))
    parents_in_the_copy(two, "two MODELs")
  assert one.hydrogens_left_out == {"": [h11]}, one.hydrogens_left_out
  assert sorted(k.strip() for k in two.hydrogens_left_out) == ["1", "2"]
  assert list(two.hydrogens_left_out.values()) == [[h11], [h11]]
  for result in (one, two):
    assert approx_equal(result.get_clashscore(), 1000. / 33, eps=1.e-3,
      out=None), result.get_clashscore()
  assert t.clash_list(two) == t.clash_list(one)
  assert len(two.clash_dict) == 2, two.clash_dict

def test_model_without_atoms_left(peptide):
  """a MODEL that is one H or D without a bonded atom, as the first and as
  the second: a Sorry that names it, not the score of the other MODEL and
  not an error of H placement. A residue that is only such an H, beside
  other atoms of its MODEL: the H is left out"""
  with t.flag_off():
    for first, second, name in ((t7.unl_h, peptide, "MODEL 1"),
        (peptide, unl_d, "MODEL 2"), (t7.unl_h, unl_d, "MODEL 1")):
      try:
        score(t6.two_models(first, second))
      except Sorry as e:
        assert type(e) is Sorry, type(e)
        assert name in str(e), str(e)
      else:
        raise AssertionError("a score without the atoms of %s" % name)
    model_1, result = score(t.cryst1 + peptide + t7.unl_h + "TER\nEND\n")
    model_2, expected = score(t.cryst1 + peptide + "END\n")
  assert result.hydrogens_left_out == {"": [h11]}, result.hydrogens_left_out
  assert expected.hydrogens_left_out == {}
  assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
    eps=1.e-6, out=None)
  assert approx_equal(result.get_clashscore(), 1000. / 30, eps=1.e-3, out=None)
  assert t.clash_list(result) == t.clash_list(expected)

def test_two_residues_with_the_same_labels(peptide):
  """UNL B 1 twice, after a TER and with another segid, each with H11: both
  H are left out and named; score, list and residues without restraints of
  the model without them"""
  def text(ligand):
    return (t.cryst1 + peptide + with_segid(ligand, "SEG1") + "TER\n"
      + with_segid(ligand, "SEG2", 6.) + "TER\nEND\n")
  with t.flag_off():
    model_1, result = score(text(unl + t7.unl_h))
    model_2, expected = score(text(unl))
  assert len(model_1.get_hierarchy().only_model().chains()[-1].atoms()) == 4
  assert result.hydrogens_left_out == {"": [h11, h11]}, (
    result.hydrogens_left_out)
  assert expected.hydrogens_left_out == {}
  assert approx_equal(result.get_clashscore(), expected.get_clashscore(),
    eps=1.e-6, out=None), result.get_clashscore()
  assert t.clash_list(result) == t.clash_list(expected)
  assert result.residues_without_restraints == \
    expected.residues_without_restraints
  assert len(result.residues_without_restraints[""]) == 2, (
    result.residues_without_restraints)

if __name__ == "__main__":
  if t.data_available():
    # the peptide with its H, without the CRYST1 record
    peptide_model = t7.scored_copy(t.model_from_str(t.models[0][1]))
    peptide_h = t7.rows(peptide_model).split("\n", 1)[1] + "TER\n"
    test_parents_and_two_models(peptide_h)
    test_model_without_atoms_left(peptide_h)
    test_two_residues_with_the_same_labels(peptide_h)
    print("OK")
