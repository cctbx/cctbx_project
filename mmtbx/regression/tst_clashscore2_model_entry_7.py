from libtbx.test_utils import approx_equal
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2
from scitbx import matrix
import mmtbx.validation.molprobity

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False, the model statistics and
MolProbity on a model that has its H and a residue without restraints with
an H: probe2 stops on an H without a bonded atom, so that H is left out of
the copy that is scored, and named (hydrogens_left_out). The neutron table
of the model gives nuclear X-H lengths and radii through
clashscore2.clashscore2_of_model(), also in the text of the Probe file.
An H without a bonded atom in a residue that has restraints:
tst_clashscore2_unbonded_h.py. The order of the atoms: _10. The parents
of the atoms, a MODEL that would be empty, the same labels twice: _11.
The entry: tst_clashscore2_model_entry.py.
'''

# an H of UNL: no restraints, so no bond
unl_h = ("HETATM   17  H11 UNL B   1      14.000   5.000   5.000  1.00 20.00"
  "           H\n")

def scored_copy(model):
  with t.flag_off():
    return clashscore2.clashscore2_of_model(model).hydrogenated_model

def rows(model):
  return "".join(l + "\n" for l in model.model_as_pdb().splitlines()
    if l[:6] in ("CRYST1", "ATOM  ", "HETATM"))

def distance(model, name_1, name_2):
  sites = dict((a.name.strip(), a.xyz)
    for a in model.get_hierarchy().atoms())
  return abs(matrix.col(sites[name_1]) - matrix.col(sites[name_2]))

def test_unbonded_h_is_left_out():
  """the peptide with its H, UNL with one H: a score, that of the model
  without this H, which is named; the model keeps it"""
  peptide = rows(scored_copy(t.model_from_str(t.models[0][1])))
  text = peptide + t.unl.replace("TER\n", "") + unl_h + "TER\nEND\n"
  dm, expected = t.reference(peptide + t.unl + "END\n")
  assert expected.hydrogens_left_out == {}
  named = {"": [dict(chain_id="B", resseq="1", icode="", resname="UNL",
    altloc="", name="H11")]}
  for use_hydrogens in (None, True):
    model = t.model_from_str(text)
    assert model.get_hd_selection().count(True) == 16
    with t.flag_off() as spy:
      clash = model.geometry_statistics(use_hydrogens=use_hydrogens,
        fast_clash=False, condensed_probe=False).clash()
    assert spy.calls == [], (use_hydrogens, spy.calls)
    assert model.get_hd_selection().count(True) == 16
    assert approx_equal(clash.score, expected.get_clashscore(), eps=1.e-6,
      out=None), (use_hydrogens, clash.score)
    assert approx_equal(clash.score, 1000. / 33, eps=1.e-3, out=None)
    assert t.clash_list(clash.clashes) == t.clash_list(expected)
    assert len(clash.clashes.results) == 1
    assert clash.clashes.hydrogens_left_out == named, (
      clash.clashes.hydrogens_left_out)
    assert clash.clashes.residues_without_restraints == \
      expected.residues_without_restraints
    assert "H11" not in [a.name.strip() for a in
      clash.clashes.hydrogenated_model.get_hierarchy().atoms()]
  with t.flag_off():
    mp = mmtbx.validation.molprobity.molprobity(
      model=t.model_from_str(text), keep_hydrogens=True, flags=t.no_flips())
  assert approx_equal(mp.clashscore(), expected.get_clashscore(), eps=1.e-6,
    out=None), mp.clashscore()
  assert mp.clashes.hydrogens_left_out == named

def test_neutron_table_gives_nuclear_lengths():
  """SER OG-HG of the scored copy: 0.84 A, and 0.98 A when the model has the
  neutron table"""
  model = t.model_from_str(t.models[0][1], process=False)
  assert approx_equal(distance(scored_copy(model), "OG", "HG"), 0.84,
    eps=0.01, out=None)
  model = t.model_from_str(t.models[0][1], process=False)
  model.setup_scattering_dictionaries(scattering_table="neutron")
  assert model.is_neutron()
  d = distance(scored_copy(model), "OG", "HG")
  assert approx_equal(d, 0.98, eps=0.01, out=None), d

# 2.8 A from SER OG: probe2 gives it Phantom Hydrogens
water = ("HETATM 9001  O   HOH W   1      11.800  15.600   9.900  1.00 15.00"
  "           O\n")

def test_neutron_table_in_the_probe_text():
  """the same atoms with their H and a water, without and with the neutron
  table: the text of the Probe file has other contacts with the Phantom
  Hydrogens of the water, which probe2 places at the nuclear O-H length"""
  text = rows(scored_copy(t.model_from_str(t.models[0][1]))) + water + "END\n"
  to_phantoms = []
  for neutron in (False, True):
    model = t.model_from_str(text, process=False)
    if neutron:
      model.setup_scattering_dictionaries(scattering_table="neutron")
    with t.flag_off():
      probe_text = clashscore2.clashscore2_of_model(model,
        probe_unformatted=True).probe_clashscore_manager.probe_unformatted
    to_phantoms.append([l for l in probe_text.splitlines() if "HOH  H?" in l])
    assert len(to_phantoms[-1]) > 10, probe_text
  assert to_phantoms[0] != to_phantoms[1]

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_unbonded_h_is_left_out()
    test_neutron_table_gives_nuclear_lengths()
    test_neutron_table_in_the_probe_text()
    print("OK")
