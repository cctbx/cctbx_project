from __future__ import absolute_import, division, print_function
import os, re
import iotbx.cif
import iotbx.pdb
import iotbx.phil
import mmtbx.model
from libtbx.utils import null_out
from mmtbx.kinemage.tst_validation import pdb_unknown_ligand_str, zzx_cif_str
from mmtbx.kinemage.validation import build_kinemage_from_model
from mmtbx.kinemage.tst_validation_names import (
  ARG_EXCHANGED, ARG_MOVED_EXCHANGED, arg_exchanged, arg_moved_exchanged,
  NH1_SITE, atoms_of, check_arg, drawn, for_probe2, from_builder, from_run,
  iupac, leu_exchanged, manager, marks, models, other_names)
from mmtbx.programs import probe2
from mmtbx.validation.rotalyze import rotalyze

"""
The kinemage judges a model with IUPAC names and labels it with the names of
the file (tst_validation_names.py). Here: the option for IUPAC labels, and
a model or a master that the caller has interpreted.
"""

def test_option_for_iupac_labels():
  """one MODEL with the option on: IUPAC labels, the same outliers"""
  option = "kinemage.pdb_interpretation.flip_symmetric_amino_acids=True"
  kin = from_run(arg_exchanged, option)
  (rota, deviations), = marks(kin)
  check_arg(deviations, other_names(ARG_EXCHANGED), "on")
  assert drawn(kin, " ".join(NH1_SITE.split())) == ["nh2"]
  (rota, deviations), = marks(from_run(leu_exchanged, option))
  assert rota == [], rota
  print("test_option_for_iupac_labels OK")

def test_model_that_has_restraints():
  """A model interpreted before with the names of the file (as for probe2)
  gives the outliers of a model that is not; its names, sites, restraints
  and parameters stay"""
  for text, expected in ((arg_exchanged, ARG_EXCHANGED),
      (arg_moved_exchanged, ARG_MOVED_EXCHANGED), (leu_exchanged, {})):
    m = for_probe2(text)
    before = atoms_of(m)
    grm = m.get_restraints_manager()
    p = m.get_current_pdb_interpretation_params()
    assert p.pdb_interpretation.flip_symmetric_amino_acids is False
    (rota, deviations), = marks(build_kinemage_from_model(m,
      probe_dots_kin=""))
    assert rota == [], rota
    check_arg(deviations, expected, "has restraints")
    assert atoms_of(m) == before
    assert m.get_restraints_manager() is grm
    assert m.get_current_pdb_interpretation_params() is p
    assert p.pdb_interpretation.flip_symmetric_amino_acids is False
  print("test_model_that_has_restraints OK")

def test_model_without_restraints_gets_them():
  """the documented side effect: restraints are attached to the caller's
  model, which keeps its names and sites"""
  for text in (arg_exchanged, iupac(arg_exchanged)):
    m = manager(text)
    before = sorted(atoms_of(m))
    assert m.get_restraints_manager() is None
    build_kinemage_from_model(m, probe_dots_kin="")
    assert m.get_restraints_manager() is not None
    assert sorted(atoms_of(m)) == before
  print("test_model_without_restraints_gets_them OK")

def test_processed_master():
  """several MODELs with the first interpreted for probe2: the outliers of
  the route that interprets every MODEL; the master stays as it is"""
  for text, expected in ((arg_exchanged, ARG_EXCHANGED), (leu_exchanged, {}),
      (iupac(arg_exchanged), other_names(ARG_EXCHANGED))):
    master = for_probe2(text)
    before = atoms_of(master)
    found = marks(from_builder(models(text, text), processed_master=master))
    assert len(found) == 2, found
    for rota, deviations in found:
      assert rota == [], rota
      check_arg(deviations, expected, "processed_master")
    assert atoms_of(master) == before
  print("test_processed_master OK")

def test_results_of_the_caller():
  """validator results that the caller gives are used as given"""
  h = manager(leu_exchanged).get_hierarchy()
  given = rotalyze(pdb_hierarchy=h, outliers_only=True)
  assert len(given.results) == 2    # judged on the names of the file
  (rota, deviations), = marks(from_builder(leu_exchanged, rot_outliers=given))
  assert rota == ["leu A 159", "leu A 160"], rota
  text = models(leu_exchanged, leu_exchanged)
  found = marks(from_builder(text, results_by_model={"2": {"rot_outliers": given}}))
  assert [rota for rota, deviations in found] == \
    [[], ["leu A 159", "leu A 160"]], found
  print("test_results_of_the_caller OK")

# a bond that only shows that the settings of the caller are in effect
EDIT = iotbx.phil.parse("""geometry_restraints.edits {
  bond {
    action = add
    atom_selection_1 = chain A and resseq 159 and name N
    atom_selection_2 = chain A and resseq 159 and name CB
    distance_ideal = 2.45
    sigma = 0.02
  }
}""")

def with_edit(m, make_restraints, neutron=False):
  """m interpreted with EDIT and the names of the file; the parameters"""
  p = m.get_default_pdb_interpretation_scope().fetch(source=EDIT).extract()
  p.pdb_interpretation.flip_symmetric_amino_acids = False
  p.pdb_interpretation.use_neutron_distances = neutron
  m.process(make_restraints=make_restraints, pdb_interpretation_params=p)
  return p

def has_edit(kin):
  """per MODEL group: True if N - CB of Leu 159 is drawn"""
  return [any("159" in l and "n   leu" in l and "cb  leu" in l
    for l in group.splitlines()) for group in kin.split("@group ")[1:]]

def test_settings_of_the_master():
  """a MODEL that is interpreted again, because its names are not IUPAC,
  has the settings of processed_master"""
  x, y = leu_exchanged, iupac(leu_exchanged)
  for first, second in ((y, y), (y, x), (x, y), (x, x)):
    master = manager(first)
    with_edit(master, make_restraints=True)
    kin = from_builder(models(first, second), processed_master=master)
    assert has_edit(kin) == [True, True], (first is x, second is x,
      has_edit(kin))
  print("test_settings_of_the_master OK")

def test_master_is_not_changed():
  """a second MODEL at other sites, with another occupancy and B: drawn
  there, and processed_master keeps its own"""
  y = iupac(leu_exchanged)
  z = "\n".join(l[:30] + "%8.3f" % (float(l[30:38]) + 1) + l[38:54] +
    "  0.81 55.55" + l[66:] if l.startswith("ATOM") else l
    for l in y.splitlines()) + "\n"
  master = for_probe2(y)
  before = atoms_of(master)
  kin = from_builder(models(y, z), processed_master=master)
  assert atoms_of(master) == before
  first, second = kin.split("@group ")[1:]
  # N of Met 157
  assert " 3.115 33.356 -35.503" in first and " 4.115 33.356" not in first
  assert " 4.115 33.356 -35.503" in second and " 3.115 33.356" not in second
  print("test_master_is_not_changed OK")

def plus_zzx(text):
  """the model of text plus the ligand ZZX"""
  ligand = [l.replace("HETATM", "ATOM  ")
    for l in pdb_unknown_ligand_str.splitlines() if " ZZX " in l]
  return text.replace("END\n", "\n".join(ligand + ["END", ""]))

def with_zzx_dictionary(text, given):
  """a model, with the dictionary of ZZX or without one"""
  objects = None
  if given:
    objects = [("zzx.cif", iotbx.cif.reader(input_string=zzx_cif_str).model())]
  return mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=text.splitlines()), restraint_objects=objects,
    stop_for_unknowns=False, log=null_out())

def zzx_bonds(kin):
  """per MODEL group of the kinemage: the sticks inside ZZX"""
  stick = re.compile(r"\{(....) zzx [^}]*\} P[^{]*\{(....) zzx [^}]*\} L")
  return [sorted(set(tuple(sorted(name.strip() for name in m.groups()))
    for m in map(stick.match, group.splitlines()) if m is not None))
    for group in kin.split("@group ")[1:]]

def test_ligand_of_the_master():
  """A ligand whose dictionary only processed_master has is drawn in every
  MODEL, also in one that is interpreted again (x: not IUPAC). And with the
  dictionary on the model that is given only: drawn in such a MODEL."""
  x, y = plus_zzx(leu_exchanged), plus_zzx(iupac(leu_exchanged))
  both = [("c1", "o1"), ("ho1", "o1")]
  for first, second, of_master in ((x, y, True), (y, x, True), (x, x, True),
      (x, x, False)):
    master = with_zzx_dictionary(first, of_master)
    master.process(make_restraints=True,
      pdb_interpretation_params=probe2.getPdbInterpretationParams())
    before = atoms_of(master)
    ensemble = with_zzx_dictionary(models(first, second), not of_master)
    kin = build_kinemage_from_model(ensemble, probe_dots_kin="",
      processed_master=master)
    assert zzx_bonds(kin) == [both, both], (first is x, second is x,
      of_master, zzx_bonds(kin))
    assert atoms_of(master) == before
  print("test_ligand_of_the_master OK")

def test_model_without_restraints_keeps_its_settings():
  """a model processed without restraints gets them with its own settings"""
  for text in (leu_exchanged, iupac(leu_exchanged)):
    m = manager(text)
    p = with_edit(m, make_restraints=False, neutron=True)
    assert m.get_restraints_manager() is None
    kin = build_kinemage_from_model(m, probe_dots_kin="")
    assert m.get_restraints_manager() is not None
    current = m.get_current_pdb_interpretation_params().pdb_interpretation
    assert current.use_neutron_distances is True
    assert current.flip_symmetric_amino_acids is False
    assert has_edit(kin) == [True], has_edit(kin)
    assert p.pdb_interpretation.use_neutron_distances is True
  print("test_model_without_restraints_keeps_its_settings OK")

if __name__ == "__main__":
  import tempfile, shutil
  here = os.getcwd()
  tmp = tempfile.mkdtemp()
  os.chdir(tmp)
  try:
    test_option_for_iupac_labels()
    test_model_that_has_restraints()
    test_model_without_restraints_gets_them()
    test_model_without_restraints_keeps_its_settings()
    test_processed_master()
    test_settings_of_the_master()
    test_master_is_not_changed()
    test_ligand_of_the_master()
    test_results_of_the_caller()
  finally:
    os.chdir(here)
    shutil.rmtree(tmp)
  print("OK")
