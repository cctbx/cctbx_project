"""phenix.qmready: defaults, Sorrys, output names, a model without CRYST1, a
ligand with a user restraint file, D input, the approaches optimize and
remove, a residue found only in the CCD, a model shifted in memory, an atom
with element X, the settings it always uses, the values the reduce2 run
gets, a run without files and model_id.
"""
import os
from libtbx.utils import Sorry, null_out
from io import StringIO
from iotbx.cli_parser import CCTBXParser, run_program
from mmtbx.programs import qmready
from mmtbx.regression.tst_qmready_charge import ccd_ligand_pdb
from mmtbx.regression.tst_reduce2_model_id import make_input
from scitbx.array_family import flex
import iotbx.pdb
import mmtbx.model

# 1yjp GLY 1 - ASN 3 and a water near the N of GLY 1
pdb_str = """\
CRYST1   21.937    4.866   23.477  90.00 107.08  90.00 P 1 21 1
ATOM      1  N   GLY A   1      -9.009   4.612   6.102  1.00 16.77           N
ATOM      2  CA  GLY A   1      -9.052   4.207   4.651  1.00 16.57           C
ATOM      3  C   GLY A   1      -8.015   3.140   4.419  1.00 16.16           C
ATOM      4  O   GLY A   1      -7.523   2.521   5.381  1.00 16.78           O
ATOM      5  N   ASN A   2      -7.656   2.923   3.155  1.00 15.02           N
ATOM      6  CA  ASN A   2      -6.522   2.038   2.831  1.00 14.10           C
ATOM      7  C   ASN A   2      -5.241   2.537   3.427  1.00 13.13           C
ATOM      8  O   ASN A   2      -4.978   3.742   3.426  1.00 11.91           O
ATOM      9  CB  ASN A   2      -6.346   1.881   1.341  1.00 15.38           C
ATOM     10  CG  ASN A   2      -7.584   1.342   0.692  1.00 14.08           C
ATOM     11  OD1 ASN A   2      -8.025   0.227   1.016  1.00 17.46           O
ATOM     12  ND2 ASN A   2      -8.204   2.155  -0.169  1.00 11.72           N
ATOM     13  N   ASN A   3      -4.438   1.590   3.905  1.00 12.26           N
ATOM     14  CA  ASN A   3      -3.193   1.904   4.589  1.00 11.74           C
ATOM     15  C   ASN A   3      -1.955   1.332   3.895  1.00 11.10           C
ATOM     16  O   ASN A   3      -1.872   0.119   3.648  1.00 10.42           O
ATOM     17  CB  ASN A   3      -3.259   1.378   6.042  1.00 12.15           C
ATOM     18  CG  ASN A   3      -2.006   1.739   6.861  1.00 12.82           C
ATOM     19  OD1 ASN A   3      -1.702   2.925   7.072  1.00 15.05           O
ATOM     20  ND2 ASN A   3      -1.271   0.715   7.306  1.00 13.48           N
HETATM   21  O   HOH A   8      -6.471   5.227   7.124  1.00 22.62           O
END
"""

# a ligand whose name is in no dictionary, and its restraint file
pdb_lig = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
HETATM    1  C1  QZ1 B   1      10.000  10.000  10.000  1.00 20.00           C
HETATM    2  O1  QZ1 B   1      11.430  10.000  10.000  1.00 20.00           O
END
"""

cif_lig = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
QZ1 QZ1 'methanol' ligand 6 2 .

data_comp_QZ1
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.partial_charge
QZ1 C1 C CH3 0.0
QZ1 O1 O OH1 0.0
QZ1 H11 H HCH3 0.0
QZ1 H12 H HCH3 0.0
QZ1 H13 H HCH3 0.0
QZ1 HO1 H HOH1 0.0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
QZ1 C1 O1 single 1.430 0.020
QZ1 C1 H11 single 0.970 0.020
QZ1 C1 H12 single 0.970 0.020
QZ1 C1 H13 single 0.970 0.020
QZ1 O1 HO1 single 0.850 0.020
loop_
_chem_comp_angle.comp_id
_chem_comp_angle.atom_id_1
_chem_comp_angle.atom_id_2
_chem_comp_angle.atom_id_3
_chem_comp_angle.value_angle
_chem_comp_angle.value_angle_esd
QZ1 O1 C1 H11 109.5 3.0
QZ1 O1 C1 H12 109.5 3.0
QZ1 O1 C1 H13 109.5 3.0
QZ1 H11 C1 H12 109.5 3.0
QZ1 H11 C1 H13 109.5 3.0
QZ1 H12 C1 H13 109.5 3.0
QZ1 C1 O1 HO1 109.5 3.0
loop_
_chem_comp_tor.comp_id
_chem_comp_tor.id
_chem_comp_tor.atom_id_1
_chem_comp_tor.atom_id_2
_chem_comp_tor.atom_id_3
_chem_comp_tor.atom_id_4
_chem_comp_tor.value_angle
_chem_comp_tor.value_angle_esd
_chem_comp_tor.period
QZ1 var_1 H11 C1 O1 HO1 180.0 10.0 3
"""

def write(text, file_name):
  with open(file_name, "w") as f:
    f.write(text)

def run(args, log=None):
  return run_program(program_class=qmready.Program, args=args,
    logger=log if log is not None else null_out())

def atoms(file_name):
  """(residue name, atom name, element) of every atom of a model file"""
  h = iotbx.pdb.input(file_name).construct_hierarchy()
  return [(a.parent().resname.strip(), a.name.strip(),
           a.element.strip().upper()) for a in h.atoms()]

def test_defaults():
  prefix = "tst_qmready_defaults"
  write(pdb_str, prefix + ".pdb")
  r = run([prefix + ".pdb", "overwrite=True"])
  for suffix in (".pdb", ".txt"):
    assert os.path.isfile(prefix + "H_charge0" + suffix), suffix
  assert r.total_charge == 0, r.total_charge
  water_h = [a for a in atoms(prefix + "H_charge0.pdb")
             if a[0] == "HOH" and a[2] == "H"]
  assert len(water_h) == 2, len(water_h)
  params = qmready.Program(None, None).master_phil.extract()
  assert params.keep_existing_H is True
  assert params.reconcile_his_charges is True
  assert params.his_conformers == "state", params.his_conformers
  # the default resolves as Auto: False with approach=remove
  for args, expected in (([], True), (["approach=remove"], False),
      (["approach=remove", "reconcile_his_charges=Auto"], False),
      (["reconcile_his_charges=False"], False)):
    parser = CCTBXParser(program_class=qmready.Program, logger=null_out())
    parser.parse_args([prefix + ".pdb", "overwrite=True"] + args)
    prog = qmready.Program(parser.data_manager, parser.working_phil.extract(),
      master_phil=parser.master_phil, logger=null_out())
    prog.validate()
    assert prog.params.reconcile_his_charges is expected, args

def test_no_qmready_parameter():
  prefix = "tst_qmready_no_qmready"
  write(pdb_str, prefix + ".pdb")
  try:
    run([prefix + ".pdb", "overwrite=True", "qmready=True"])
  except Sorry as e:
    assert "not recognized" in str(e), str(e)
  else:
    raise AssertionError("qmready=True accepted")

def test_sorrys():
  prefix = "tst_qmready_sorrys"
  write(pdb_str, prefix + ".pdb")
  for args, word in ((["neutron_option=all_d"], "neutron_option=all_d"),
                     (["approach=place"], "approach=place"),
                     (["capping=True", "approach=remove"], "capping=True"),
                     (["capping_guess_for_unknowns=True", "capping=False"],
                      "capping_guess_for_unknowns=True")):
    try:
      run([prefix + ".pdb", "overwrite=True"] + args)
    except Sorry as e:
      assert word in str(e), (word, str(e))
    else:
      raise AssertionError("no Sorry for %s" % " ".join(args))

def test_no_symmetry():
  prefix = "tst_qmready_no_symmetry"
  write("".join(l + "\n" for l in pdb_str.splitlines()
                if not l.startswith("CRYST1")), prefix + ".pdb")
  r = run([prefix + ".pdb", "overwrite=True"])
  assert r.total_charge == 0, r.total_charge
  fn = prefix + "H_charge0.pdb"
  assert iotbx.pdb.input(fn).crystal_symmetry() is None
  with open(fn) as f:
    assert "CRYST1" not in f.read()

def test_output_names():
  prefix = "tst_qmready_names"
  write(pdb_str, prefix + ".pdb")
  out, txt = prefix + "_x.pdb", prefix + "_x.txt"
  for fn in (out, txt):
    if os.path.exists(fn): os.remove(fn)
  args = [prefix + ".pdb", "output.filename=" + out,
          "output.description_file_name=" + txt]
  r = run(args + ["overwrite=True"])
  assert r.total_charge == 0, r.total_charge
  assert os.path.isfile(out) and os.path.isfile(txt)
  assert not os.path.exists(prefix + "_x_charge0.pdb")
  log = StringIO()
  try:
    run(args, log=log)
  except Sorry as e:
    assert "already exist" in str(e), str(e)
  else:
    raise AssertionError("existing output files overwritten")
  assert "Adding Hydrogens" not in log.getvalue()

def test_user_restraints():
  prefix = "tst_qmready_user_restraints"
  write(pdb_lig, prefix + ".pdb")
  write(cif_lig, prefix + ".cif")
  r = run([prefix + ".pdb", prefix + ".cif", "overwrite=True"])
  assert r.total_charge == 0, r.total_charge
  names = sorted(a[1] for a in atoms(prefix + "H_charge0.pdb")
                 if a[2] == "H")
  assert names == ["H11", "H12", "H13", "HO1"], names
  with open(prefix + "H_charge0.txt") as f:
    assert "Capped by element valence" not in f.read()

def test_d_input():
  # the H of GLY 1 N and ASN 2 ND2 given as D. Kept D need a neutron_option,
  # which phenix.qmready does not take: a Sorry, as with reduce2.
  # keep_existing_H=False places H at those sites, no D is written.
  prefix = "tst_qmready_d_input"
  d = ("ATOM     22  D1  GLY A   1      -9.950   4.950   6.300  1.00 16.77"
       "           D\n"
       "ATOM     23 DD21 ASN A   2      -8.990   1.900  -0.700  1.00 11.72"
       "           D\n")
  write(pdb_str.replace("HETATM   21", d + "HETATM   21"), prefix + ".pdb")
  try:
    run([prefix + ".pdb", "overwrite=True"])
  except Sorry as e:
    assert "input contains deuterium" in str(e), str(e)
  else:
    raise AssertionError("kept D accepted")
  run([prefix + ".pdb", "overwrite=True", "keep_existing_H=False"])
  hd = [a for a in atoms(prefix + "H_charge0.pdb") if a[2] in ("H", "D")]
  assert not [a for a in hd if a[2] == "D"]
  names = [a[1] for a in hd]
  for name in ("H1", "H2", "H3", "HD21", "HD22"):
    assert name in names, (name, names)

def test_approaches():
  prefix = "tst_qmready_approaches"
  write(pdb_str, prefix + ".pdb")
  r = run([prefix + ".pdb", "overwrite=True"])
  hydrogenated = prefix + "H_charge0.pdb"
  prefix_opt = "tst_qmready_approaches_opt"
  with open(hydrogenated) as f:
    write(f.read(), prefix_opt + ".pdb")
  r = run([prefix_opt + ".pdb", "overwrite=True", "approach=optimize"])
  assert r.total_charge is None, r.total_charge
  assert os.path.isfile(prefix_opt + "H.pdb")
  prefix_rm = "tst_qmready_approaches_rm"
  write(pdb_str, prefix_rm + ".pdb")
  r = run([prefix_rm + ".pdb", "overwrite=True", "approach=remove"])
  assert r.total_charge is None, r.total_charge
  written = atoms(prefix_rm + "H.pdb")
  assert not [a for a in written if a[2] in ("H", "D")]
  assert "OXT" in [a[1] for a in written]

def test_ccd_only_residue():
  # BGM is in the CCD only: total charge 0 (a neutral ligand), with all 13
  # CCD H on BGM.
  prefix = "tst_qmready_ccd"
  write("CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1\n" +
    ccd_ligand_pdb("BGM", center=(15, 15, 15)) + "END\n", prefix + ".pdb")
  r = run([prefix + ".pdb", "overwrite=True"])
  assert r.total_charge == 0, r.total_charge
  h = [a for a in atoms(prefix + "H_charge0.pdb") if a[2] == "H"]
  assert len(h) == 13, len(h)
  names = [n for n, o in r.model.get_restraint_objects() or []]
  assert "auto_BGM" not in names, names

def shifted_model():
  """pdb_str shifted by (10, 20, 30) into a 60 A P 1 working box, as boxing
  with a map does it"""
  from cctbx import crystal
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(
    lines=pdb_str.split("\n"), source_info=None), log=null_out())
  model.shift_model_and_set_crystal_symmetry(shift_cart=(10, 20, 30),
    crystal_symmetry=crystal.symmetry((60, 60, 60, 90, 90, 90), "P 1"))
  return model

def run_in_memory(program_class, prefix, args):
  """validate() and run() program_class on shifted_model() in memory;
  returns the results and the text of the written model"""
  parser = CCTBXParser(program_class=program_class, logger=null_out())
  parser.parse_args(["overwrite=True", "output.filename=" + prefix + ".pdb",
    "output.description_file_name=" + prefix + ".txt"] + args)
  parser.data_manager.add_model(prefix, shifted_model())
  prog = program_class(parser.data_manager, parser.working_phil.extract(),
    master_phil=parser.master_phil, logger=null_out())
  prog.validate()
  prog.run()
  with open(prefix + ".pdb") as f:
    return prog.get_results(), f.read()

def test_shifted_model_in_memory():
  # the model shifted in memory gives the file of a run on the unshifted
  # model, and the returned model is in the caller's frame: the input's
  # shift, working box and unit cell symmetry, and the sites of the
  # unshifted run moved by the shift
  prefix = "tst_qmready_shift_plain"
  write(pdb_str, prefix + ".pdb")
  plain = run([prefix + ".pdb", "overwrite=True",
    "output.filename=" + prefix + "_out.pdb",
    "output.description_file_name=" + prefix + "_out.txt"])
  with open(prefix + "_out.pdb") as f:
    plain_text = f.read()
  new, new_text = run_in_memory(qmready.Program, "tst_qmready_shift_new", [])
  assert new_text == plain_text
  assert new.total_charge == plain.total_charge == 0, new.total_charge
  a, b = plain.model, new.model
  ref = shifted_model()
  assert b.shift_cart() == ref.shift_cart() == (10, 20, 30), b.shift_cart()
  assert b.crystal_symmetry().is_identical_symmetry(ref.crystal_symmetry())
  assert b.unit_cell_crystal_symmetry().is_identical_symmetry(
    a.crystal_symmetry())
  assert [x.id_str() for x in a.get_hierarchy().atoms()] == \
    [x.id_str() for x in b.get_hierarchy().atoms()]
  assert flex.max(flex.sqrt((a.get_sites_cart() + (10, 20, 30) -
    b.get_sites_cart()).dot())) < 1.e-6

def test_element_x():
  # an atom with element X is removed and reported: total charge 0 and the
  # 41 atoms of the model without it written
  prefix = "tst_qmready_element_x"
  x = ("HETATM   22  UNK UNX A  20      -1.000   4.000   9.000  1.00 20.00"
       "           X\n")
  write(pdb_str.replace("END\n", x + "END\n"), prefix + ".pdb")
  r = run([prefix + ".pdb", "overwrite=True"])
  assert r.total_charge == 0, r.total_charge
  written = atoms(prefix + "H_charge0.pdb")
  assert len(written) == 41, len(written)
  assert not [a for a in written if a[2] == "X" or a[0] == "UNX"]
  with open(prefix + "H_charge0.txt") as f:
    text = f.read()
  assert ("Removed 1 atom(s) with element X: the element is unknown, so H "
    "cannot be placed around them; they are not in the output.\n"
    "  UNX A 20 UNK\n") in text, text

def test_forced_settings():
  # use_neutron_distances, n_terminal_charge and na_terminal_h are always
  # the values phenix.qmready shows as defaults: a different value given on
  # the command line is not used (the same model) and the log says so
  params = qmready.Program(None, None).master_phil.extract()
  assert params.use_neutron_distances is True
  assert params.n_terminal_charge == "all_chain_starts"
  assert params.na_terminal_h == "all_unlinked_ends"
  prefix = "tst_qmready_forced"
  write(pdb_str, prefix + ".pdb")
  texts = []
  logs = []
  for k, args in enumerate(([], ["n_terminal_charge=no_charge",
      "use_neutron_distances=False"])):
    out = "%s_%d" % (prefix, k)
    log = StringIO()
    run([prefix + ".pdb", "overwrite=True", "output.filename=%s.pdb" % out,
      "output.description_file_name=%s.txt" % out] + args, log=log)
    with open(out + ".pdb") as f:
      texts.append(f.read())
    logs.append(log.getvalue())
  assert texts[0] == texts[1]
  line = "phenix.qmready: use_neutron_distances set to True"
  assert line + "\n" in logs[0], logs[0]
  assert "not used" not in logs[0], logs[0]
  assert line + " (False given: not used)\n" in logs[1], logs[1]
  assert ("phenix.qmready: n_terminal_charge set to all_chain_starts "
    "(no_charge given: not used)\n") in logs[1], logs[1]

def test_inner_reduce2_values():
  # an explicit Auto or None for these is the phenix.qmready default, and the
  # reduce2 run gets plain values
  prefix = "tst_qmready_inner"
  write(pdb_str, prefix + ".pdb")
  for value in ("Auto", "None"):
    parser = CCTBXParser(program_class=qmready.Program, logger=null_out())
    parser.parse_args([prefix + ".pdb", "overwrite=True",
      "keep_existing_H=" + value, "reconcile_his_charges=" + value,
      "his_conformers=" + value])
    prog = qmready.Program(parser.data_manager, parser.working_phil.extract(),
      master_phil=parser.master_phil, logger=null_out())
    prog.validate()
    p = prog._MakeReduce2(parser.data_manager).params
    assert (p.keep_existing_H, p.reconcile_his_charges, p.his_conformers) \
      == (True, True, "state"), (value, p.keep_existing_H,
      p.reconcile_his_charges, p.his_conformers)

def test_no_files():
  # output.write_files=False: nothing written, the results set
  prefix = "tst_qmready_no_files"
  os.mkdir(prefix)
  fn = os.path.join(prefix, prefix + ".pdb")
  write(pdb_str, fn)
  cwd = os.getcwd()
  os.chdir(prefix)
  try:
    r = run([prefix + ".pdb", "output.write_files=False"])
  finally:
    os.chdir(cwd)
  assert os.listdir(prefix) == [prefix + ".pdb"], os.listdir(prefix)
  assert r.total_charge == 0, r.total_charge
  assert r.model is not None
  water_h = [a for a in r.model.get_hierarchy().atoms()
             if a.parent().resname == "HOH" and a.element.strip() == "H"]
  assert len(water_h) == 2, len(water_h)

def test_model_id():
  # model_id=1 of a two-MODEL input: one model written
  prefix = "tst_qmready_model_id"
  fn = make_input(prefix, [1, 2])
  out = prefix + "_out.pdb"
  run([fn, "model_id=1", "overwrite=True", "output.filename=" + out,
    "output.description_file_name=" + prefix + "_out.txt"])
  models = iotbx.pdb.input(out).construct_hierarchy().models()
  assert len(models) == 1, len(models)

if __name__ == "__main__":
  test_defaults()
  test_no_qmready_parameter()
  test_sorrys()
  test_no_symmetry()
  test_output_names()
  test_user_restraints()
  test_d_input()
  test_approaches()
  test_ccd_only_residue()
  test_shifted_model_in_memory()
  test_element_x()
  test_forced_settings()
  test_inner_reduce2_values()
  test_no_files()
  test_model_id()
  print("OK")
