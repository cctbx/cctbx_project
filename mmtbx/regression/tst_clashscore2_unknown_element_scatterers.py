from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unbonded_h as h
from mmtbx.regression import tst_clashscore2_unknown_element_name as c
from mmtbx.regression import tst_clashscore2_unknown_element_name_2 as n
from mmtbx.regression import tst_clashscore2_unknown_element_states as s

'''
The model that clashscore2 returns (hydrogenated_model), with
mmtbx.hydrogens.USE_OLD_REDUCE = False, for an interpreted model with
atoms that the interpretation left without element and that are scored
as the element of their name: the atoms and their scatterers say the
same element, the scattering types have no "?" left, and the scattering
table that was active stays. The model that was given is not changed.
The score: tst_clashscore2_unknown_element_name.py and ..._name_2.py.
'''

def of_ligand(model):
  """(name, element, scattering type) of the atoms of UNL and UNX"""
  return [(a.name.strip(), a.element.strip(), sc.scattering_type)
    for a, sc in zip(model.get_hierarchy().atoms(),
      model.get_xray_structure().scatterers())
    if a.parent().resname in ("UNL", "UNX")]

_peptide = []
def h_peptide():
  """the peptide with the H of reduce2, made once"""
  if not _peptide: _peptide.append(h.peptide_with_h())
  return _peptide[0]

def returned(rows, given, expected, table=None):
  """the peptide with its H and the rows, interpreted, through the class
  with the H kept: the model that was given stays as given, and the model
  that is returned has expected; the result"""
  model = s.in_state(t.cryst1 + h_peptide() + rows + "END\n", "read")
  model.process(make_restraints=True)
  if table is not None:
    model.setup_scattering_dictionaries(scattering_table=table)
  label = (expected, table)
  assert of_ligand(model) == given, (label, of_ligand(model))
  before = model.get_scattering_table()
  types = sorted(model.scattering_dictionary())
  result = s.by_class(model)
  assert of_ligand(model) == given, (label, of_ligand(model))
  assert model.get_scattering_table() == before, label
  assert sorted(model.scattering_dictionary()) == types, label
  kept = result.hydrogenated_model
  assert of_ligand(kept) == expected, (label, of_ligand(kept))
  for atom, scatterer in zip(kept.get_hierarchy().atoms(),
      kept.get_xray_structure().scatterers()):
    assert atom.element.strip().upper() == \
      scatterer.scattering_type.upper(), (label, atom.id_str())
  assert "?" not in kept.scattering_dictionary(), (label,
    sorted(kept.scattering_dictionary()))
  assert kept.get_scattering_table() == before, (label,
    kept.get_scattering_table(), before)
  return result

def test_atoms_and_scatterers_agree():
  """C1 and O1 of a ligand written without the element columns: C and O in
  the atoms and in the scatterers of the returned model, as with the
  columns, and the same score"""
  with_columns = returned(c.ligand,
    [("C1", "C", "C"), ("O1", "O", "O")], [("C1", "C", "C"), ("O1", "O", "O")])
  result = returned(c.without_element_columns(c.ligand),
    [("C1", "", "?"), ("O1", "", "?")], [("C1", "C", "C"), ("O1", "O", "O")])
  assert result.unknown_element_left_out == {}
  assert approx_equal(result.get_clashscore(), with_columns.get_clashscore(),
    eps=1.e-6, out=None)
  assert t.clash_list(result) == t.clash_list(with_columns)
  assert len(t.clash_list(result)) == 3, t.clash_list(result)

def test_one_read_and_one_left_out():
  """C1 of UNL read from its name and UNK of UNX left out: the returned
  model has C1 as carbon and no atom of UNX"""
  row = n.row.replace("X 999       6.000", "Y 998      16.000")
  assert row != n.row
  result = returned(n.row % ("C1", "UNL", "X") + row % ("UNK", "UNX", "X"),
    [("C1", "", "?"), ("UNK", "", "?")], [("C1", "C", "C")])
  assert [r["resname"] for r in result.unknown_element_left_out[""]] == \
    ["UNX"], result.unknown_element_left_out

def test_neutron_table():
  """the neutron table of the model that was given is that of the returned
  model"""
  result = returned(c.without_element_columns(c.ligand),
    [("C1", "", "?"), ("O1", "", "?")], [("C1", "C", "C"), ("O1", "O", "O")],
    table="neutron")
  assert result.hydrogenated_model.get_scattering_table() == "neutron"
  assert result.hydrogenated_model.is_neutron()

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_atoms_and_scatterers_agree()
    test_one_read_and_one_left_out()
    test_neutron_table()
    print("OK")
