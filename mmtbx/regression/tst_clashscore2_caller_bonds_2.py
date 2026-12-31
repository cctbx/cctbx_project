import iotbx.cif
import iotbx.pdb
import iotbx.phil
import mmtbx.model
from libtbx.utils import null_out
from mmtbx.regression import tst_clashscore2_caller_bonds as b
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2

'''
A link and a modification that the caller applied from a restraint file
(apply_cif_link, apply_cif_modification), with
mmtbx.hydrogens.USE_OLD_REDUCE = False. The copy that is scored has the
restraint file, and not the parameters that apply it: the bond of the
link, and the bond to the atom that the modification adds, are taken over
from the restraints of the caller's model. The H are still those that
reduce2 places without the link or the modification: which H are there is
not tested here, only that the score and the clashes are those of the
bond, and that the atoms that are no H are those of the caller's model.
A bond to a symmetry mate is not taken over: this entry does not score
the mates. A model without restraints, and the class without a caller,
go as before.
A bond added in place, two MODELs: tst_clashscore2_caller_bonds.py.
'''

link_cif = """\
data_link_list
loop_
_chem_link.id
_chem_link.comp_id_1
_chem_link.mod_id_1
_chem_link.group_comp_1
_chem_link.comp_id_2
_chem_link.mod_id_2
_chem_link.group_comp_2
_chem_link.name
ALACYS ALA . . CYS . . 'CB-SG'
data_link_ALACYS
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
ALACYS 1 CB 2 SG single 1.81 0.02
"""
link_phil = """\
pdb_interpretation.apply_cif_link {
  data_link = ALACYS
  residue_selection_1 = chain A and resname ALA and resseq 1
  residue_selection_2 = chain B and resname CYS and resseq 1
}
"""
link_text = b.cryst1 + ("LINK         CB  ALA A   1                 SG  CYS B"
  "   1     1555   1555  1.75\n") + b.ala + b.cys + "END\n"

# SER with a methyl on OG, which is no atom of SER
ser = b.cryst1 + """\
ATOM      1  N   SER A   2      10.800   9.500   8.000  1.00 10.00           N
ATOM      2  CA  SER A   2      11.500  10.800   8.000  1.00 10.00           C
ATOM      3  C   SER A   2      13.000  10.600   8.000  1.00 10.00           C
ATOM      4  O   SER A   2      13.500   9.500   8.000  1.00 10.00           O
ATOM      5  CB  SER A   2      11.200  11.700   9.200  1.00 10.00           C
ATOM      6  OG  SER A   2      11.800  12.950   9.000  1.00 10.00           O
ATOM      7  CX  SER A   2      11.600  13.900  10.050  1.00 10.00           C
TER
END
"""
mod_cif = """\
data_mod_list
loop_
_chem_mod.id
_chem_mod.name
_chem_mod.comp_id
_chem_mod.group_id
OMX 'O-methyl' SER .
data_mod_OMX
loop_
_chem_mod_atom.mod_id
_chem_mod_atom.function
_chem_mod_atom.atom_id
_chem_mod_atom.new_atom_id
_chem_mod_atom.new_type_symbol
_chem_mod_atom.new_type_energy
_chem_mod_atom.new_partial_charge
OMX delete HG . . . .
OMX add . CX C CH3 0.0
loop_
_chem_mod_bond.mod_id
_chem_mod_bond.function
_chem_mod_bond.atom_id_1
_chem_mod_bond.atom_id_2
_chem_mod_bond.new_type
_chem_mod_bond.new_value_dist
_chem_mod_bond.new_value_dist_esd
OMX add OG CX single 1.43 0.02
"""
mod_phil = """\
pdb_interpretation.apply_cif_modification {
  data_mod = OMX
  residue_selection = chain A and resname SER and resseq 2
}
"""

def model_of(text, cif, phil, apply):
  """the model with the restraint file as an object; apply: processed with
  the parameters that apply its link or modification"""
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(lines=text.splitlines(), source_info=None),
    restraint_objects=[("user.cif",
      iotbx.cif.reader(input_string=cif).model())],
    stop_for_unknowns=False, log=null_out())
  scope = mmtbx.model.manager.get_default_pdb_interpretation_scope()
  if apply: scope = scope.fetch(iotbx.phil.parse(phil))
  model.process(pdb_interpretation_params=scope.extract(),
    make_restraints=True)
  return model

def scored(text, cif, phil, apply, n_bonds, n_heavy):
  model = model_of(text, cif, phil, apply)
  assert b.bonds_of(model) == (n_bonds, 0), b.bonds_of(model)
  before = t.atoms_of(model)
  with t.flag_off() as spy:
    clash = b.clash_of(model)
  assert spy.calls == [], spy.calls
  t.assert_unchanged(model, before, (apply, n_bonds))
  assert b.bonds_of(model) == (n_bonds, 0), b.bonds_of(model)
  assert (clash.clashes.hydrogens_left_out,
    clash.clashes.unknown_element_left_out,
    clash.clashes.residues_without_restraints) == ({}, {}, {})
  # the atoms that are no H are those of the caller's model, by labels
  heavy = [sorted([clashscore2._atom_key_with_segid(a)
    for a in m.get_hierarchy().atoms() if not a.element_is_hydrogen()])
    for m in (model, clash.clashes.hydrogenated_model)]
  assert heavy[0] == heavy[1] and len(heavy[0]) == n_heavy, heavy
  return clash.clashes

def test_link_of_the_caller():
  """the link CB-SG from a restraint file: applied by the caller, no clash
  at its bond; not applied, the seven clashes of two unlinked residues"""
  result = scored(link_text, link_cif, link_phil, False, 9, 11)
  assert len(b.at_the_bond(result)) == 7, t.clash_list(result)
  result = scored(link_text, link_cif, link_phil, True, 10, 11)
  assert t.clash_list(result) == [], t.clash_list(result)
  assert result.get_clashscore() == 0, result.get_clashscore()

def test_modification_of_the_caller():
  """the modification that adds CX to OG of SER: applied by the caller, no
  clash at CX; not applied, CX has no bond and clashes with OG, CB and HG"""
  result = scored(ser, mod_cif, mod_phil, False, 5, 7)
  pairs = sorted([(c[0][-4:].strip(), c[1][-4:].strip())
    for c in t.clash_list(result)])
  assert pairs == [("CB", "CX"), ("CX", "HG"), ("CX", "OG")], pairs
  result = scored(ser, mod_cif, mod_phil, True, 6, 7)
  assert t.clash_list(result) == [], t.clash_list(result)
  assert result.get_clashscore() == 0, result.get_clashscore()

def test_the_class_alone():
  """clashscore2 on the same atoms without the model of the caller: as
  before"""
  dm, result = t.reference(link_text)
  assert len(b.at_the_bond(result)) == 7, t.clash_list(result)

def test_bond_to_a_symmetry_mate():
  """the CYS one cell away: the bond of the caller is to a symmetry mate of
  SG. It is not taken over, and the atoms in the model, 30 A apart, are
  scored as without it"""
  moved = "".join([l[:30] + "%8.3f" % (float(l[30:38]) - 30) + l[38:] + "\n"
    if l.startswith("ATOM") else l + "\n" for l in b.cys.splitlines()])
  text = b.cryst1 + b.ala + moved + "END\n"
  with t.flag_off():
    expected = clashscore2.clashscore2_of_model(t.model_from_str(text))
    model = t.model_from_str(text)
    wanted = clashscore2._bonds_by_labels(model)
    assert [len(pairs) for pairs in wanted.values()] == [9], wanted
    b.add_bond(model, b.i_cb, b.i_sg)
    assert b.bonds_of(model) == (9, 1), b.bonds_of(model)
    # the bond to the mate is not among the bonds that are asked for
    assert clashscore2._bonds_by_labels(model) == wanted
    result = clashscore2.clashscore2_of_model(model)
  assert t.clash_list(result) == t.clash_list(expected) == []
  assert result.probe_clashscore_manager.n_atoms == 25

def test_no_restraints():
  """the model as read, and the processed model after
  unset_restraints_manager(): as before"""
  for unset in (False, True):
    model = t.model_from_str(b.ala_cys, process=unset)
    if unset:
      b.add_bond(model, b.i_cb, b.i_sg)
      model.unset_restraints_manager()
    assert model.get_restraints_manager() is None
    with t.flag_off():
      result = clashscore2.clashscore2_of_model(model)
    assert len(b.at_the_bond(result)) == 7, (unset, t.clash_list(result))

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_link_of_the_caller()
    test_modification_of_the_caller()
    test_the_class_alone()
    test_bond_to_a_symmetry_mate()
    test_no_restraints()
    print("OK")
