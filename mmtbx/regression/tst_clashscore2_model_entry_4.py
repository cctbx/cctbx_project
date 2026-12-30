import os
import tempfile
import iotbx.cif
import iotbx.pdb
import mmtbx.model
import mmtbx.utils
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unrestrained_residue as u
from mmtbx.validation import clashscore2

'''
clashscore2.clashscore2_of_model() and the model statistics with
mmtbx.hydrogens.USE_OLD_REDUCE = False on a ligand whose restraints the
caller's model has from a file of the user: named in the monomer parameters,
given as a restraint object, or both. The ligand's bonds are known in all
three, so the clash of two of its atoms that are four bonds apart is counted
and none is left out. An object stands for the file of its own path only:
a file of the same name in another folder that is asked for and absent is
an error that names it. The entry: tst_clashscore2_model_entry.py.
'''

# Ala, the chain C1 to C5 (C1 and C5 2.60 A apart) and a water with H
ligand_text = u.cryst1 + u.ala + u.chain_of_five('Q_Q') + u.water + 'END\n'

def ligand_model(path, by_name, by_object, process=True):
  """the model with the restraint file at path named in its monomer
  parameters, given as an object, or both; the two lists as given"""
  params = mmtbx.utils.cif_params.extract()
  if by_name: params.file_name.append(path)
  objects = []
  if by_object:
    objects.append((path, iotbx.cif.reader(file_path=path).model()))
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(lines=ligand_text.splitlines(),
      source_info=None),
    restraint_objects=objects, monomer_parameters=params,
    stop_for_unknowns=False, log=null_out())
  if process: model.process(make_restraints=True)
  return model, params, objects

def check(result, with_restraints, n_atoms, label):
  names, left_out = u.atom_names(result), u.left_out(result)
  assert result.probe_clashscore_manager.n_atoms == n_atoms, (label,
    result.probe_clashscore_manager.n_atoms)
  if with_restraints:
    assert names == [('C1', 'C5')], (label, names)
    assert left_out == [], (label, left_out)
    assert approx_equal(result.get_clashscore(), 1000. / n_atoms, eps=1.e-6,
      out=None), (label, result.get_clashscore())
  else:
    assert names == [], (label, names)
    assert left_out == [('Q_Q', 'Z', '201', 8)], (label, left_out)
    assert result.get_clashscore() == 0, (label, result.get_clashscore())

def test_restraint_file_of_the_model():
  """by file name, by object, by both: the clash C1-C5, nothing left out,
  with the H kept (the entry) and with H placed (the statistics); by
  neither: no restraints. The caller's lists stay as they are."""
  with tempfile.TemporaryDirectory() as tmp:
    for by_name, by_object in ((True, False), (False, True), (True, True),
                               (False, False)):
      label = "name %s, object %s" % (by_name, by_object)
      path = os.path.join(tmp, 'Q_Q_%d%d.cif' % (by_name, by_object))
      with open(path, 'w') as f:
        f.write(u.chain_of_five_cif('Q_Q'))
      model, params, objects = ligand_model(path, by_name, by_object)
      assert len(model.get_restraints_manager().geometry.get_all_bond_proxies(
        sites_cart=model.get_sites_cart())[0]) == (
        10 if by_name or by_object else 6), label
      if by_object:
        # an object stands for its path: the file is not opened again
        os.remove(path)
      names, held = list(params.file_name), list(objects)
      before = t.atoms_of(model)
      with t.flag_off() as spy:
        kept = clashscore2.clashscore2_of_model(model)
        placed = model.geometry_statistics(fast_clash=False,
          condensed_probe=False).clash().clashes
      assert spy.calls == [], (label, spy.calls)
      # the 5 atoms of Ala and the 5 of the ligand; with 7 H on Ala
      check(kept, by_name or by_object, 10, label + ", H kept")
      check(placed, by_name or by_object, 17, label + ", H placed")
      assert list(params.file_name) == names, (label, params.file_name)
      assert model.get_monomer_parameters() is params, label
      assert len(objects) == len(held) and all(a is b for a, b in zip(
        objects, held)), label
      ids, sites = t.atoms_of(model)
      assert ids == before[0], label
      assert approx_equal(sites, before[1], eps=1.e-6, out=None), label

def test_restraint_file_not_readable():
  """a file of the monomer parameters that cannot be read: an error that
  names it"""
  with tempfile.TemporaryDirectory() as tmp:
    path = os.path.join(tmp, 'not_there.cif')
    with open(path, 'w') as f:
      f.write(u.chain_of_five_cif('Q_Q'))
    model, params, objects = ligand_model(path, True, False, process=False)
    os.remove(path)
    with t.flag_off():
      try:
        clashscore2.clashscore2_of_model(model)
      except Sorry as e:
        assert 'not_there.cif' in str(e), str(e)
      else:
        raise AssertionError("no error for a file that is not there")

def test_absent_file_beside_an_object_of_the_same_name():
  """an object named ligand.cif, given in the folder one, and the file
  two/ligand.cif in the monomer parameters, which is not there: the error
  names the absent file"""
  here = os.getcwd()
  with tempfile.TemporaryDirectory() as tmp:
    one, two = os.path.join(tmp, "one"), os.path.join(tmp, "two")
    os.mkdir(one)
    os.mkdir(two)
    absent = os.path.join(two, "ligand.cif")
    params = mmtbx.utils.cif_params.extract()
    params.file_name.append(absent)
    model = mmtbx.model.manager(
      model_input=iotbx.pdb.input(lines=ligand_text.splitlines(),
        source_info=None),
      restraint_objects=[("ligand.cif", iotbx.cif.reader(
        input_string=u.chain_of_five_cif('Q_Q')).model())],
      monomer_parameters=params, stop_for_unknowns=False, log=null_out())
    for folder in (one, tmp):
      os.chdir(folder)
      try:
        with t.flag_off():
          try:
            clashscore2.clashscore2_of_model(model)
          except Sorry as e:
            assert "Error reading CIF file" in str(e), str(e)
            assert absent in str(e), (absent, str(e))
          else:
            raise AssertionError("no error for a file that is not there")
      finally:
        os.chdir(here)

if __name__ == "__main__":
  if t.data_available():
    test_restraint_file_of_the_model()
    test_restraint_file_not_readable()
    test_absent_file_beside_an_object_of_the_same_name()
    print("OK")
