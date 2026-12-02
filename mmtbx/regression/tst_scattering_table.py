from __future__ import division, print_function
import time, os
import copy
import pickle
from io import StringIO
import iotbx.pdb
import mmtbx.model
from cctbx import crystal
from cctbx import xray
from cctbx.array_family import flex
from iotbx.data_manager import DataManager
from libtbx.utils import null_out

pdb_str = """
CRYST1    4.870   10.060   30.660  94.85  90.26  99.99 P 1           1
ATOM      1  N   GLN A   1       1.153   1.465  -2.445  1.00  9.04           N
ATOM      2  CA  GLN A   1       1.681   2.444  -1.508  1.00  4.57           C
ATOM      3  C   GLN A   1       1.010   2.351  -0.141  1.00  3.21           C
ATOM      4  O   GLN A   1      -0.214   2.379  -0.045  1.00  5.48           O
ATOM      5  CB  GLN A   1       1.514   3.851  -2.090  1.00  6.45           C
ATOM      6  CG  GLN A   1       2.245   4.927  -1.325  1.00  8.01           C
ATOM      7  CD  GLN A   1       1.858   6.297  -1.796  1.00  5.89           C
ATOM      8  OE1 GLN A   1       0.717   6.720  -1.624  1.00  7.78           O
ATOM      9  NE2 GLN A   1       2.793   6.997  -2.405  1.00  6.95           N
"""

def tst000():
  """
  Test scattering table consistency between model object and xray_structure.

  This function sets up an atomic model from a PDB string and assigns
  different scattering tables ("n_gaussian", "wk1995", "it1992", "electron").
  It then verifies that the scattering table assigned via
  `model.setup_scattering_dictionaries` matches the table retrieved from
  the `xray_structure` object.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If the scattering table retrieved from `xray_structure` does not match
      the expected table.
  """
  for deep_copy in [True, False]:
    for process in [True, False]:
      for table in ["n_gaussian", "wk1995", "it1992", "electron"]:
        print(deep_copy, process, table)
        pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
        model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
        # set the scattering table via model object
        model.setup_scattering_dictionaries(scattering_table=table)
        # check that this table is consistent with what can be accessed with xrs
        if process:
          model.process(make_restraints=True)
        if deep_copy:
          model = model.deep_copy()
        xrs = model.get_xray_structure()
        actual1 = xrs.scattering_type_registry_params.table
        assert actual1 == table, f"Expected {table}, got {actual1}"
        actual2 = xrs.get_scattering_table()
        assert actual2 == table, f"Expected {table}, got {actual2}"

# ------------------------------------------------------------------------------

def tst001():
  """
  Test the scattering table consistency between what is supplied in the data
  manager and the xray_structure retrieved from the fmodel object.

  This function writes atomic model from a PDB string to a file,
  and then uses different scattering tables to create an fmodel object via
  the data manager. It tests if the xray structure object correctly retains
  the assigned scattering table.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If the scattering table in xray_structure obtained from
      fmodel via the data manager does not match the assigned table.

  Notes
  -----
  - The generated model is saved as 'model.pdb'.
  - Structure factors are computed at d_min = 1.0 Å.
  """
  phil_str = '''
  data_manager {
      model {
        file = tst_scattering_table_tst_001_model.pdb
        type = %s
      }
      miller_array {
        file = tst_scattering_table_tst_001_data.mtz
        labels {
          name = FOBS
          type = %s
        }
        labels {
          name = R-free-flags
          type = %s
        }
    }
  }'''
  pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  pdb_fn = 'tst_scattering_table_tst_001_model.pdb'
  mtz_fn = 'tst_scattering_table_tst_001_data.mtz'
  label_fobs = 'FOBS'
  label_flag = 'R-free-flags'
  with open(pdb_fn,"w") as fo:
    fo.write(model.model_as_pdb())
  for table in ["n_gaussian", "wk1995", "it1992", "electron"]:
    if table in ["n_gaussian", "wk1995", "it1992"]:
      _type = '*x_ray neutron electron'
    else:
      _type = 'x_ray neutron *electron'
    model.setup_scattering_dictionaries(scattering_table=table)
    fc = model.get_xray_structure().structure_factors(d_min=1,
      algorithm="direct").f_calc()
    mtz_dataset = abs(fc).as_mtz_dataset(column_root_label = 'FOBS')
    mtz_dataset.add_miller_array(
      miller_array      = fc.generate_r_free_flags(),
      column_root_label = label_flag)
    mtz_object = mtz_dataset.mtz_object()
    mtz_object.write(file_name = mtz_fn)
    dm_phil = iotbx.phil.parse(phil_str%(_type + ' reference', _type, _type))
    dm = DataManager(['model', 'miller_array'])
    dm.load_phil_scope(dm_phil)
    fmodel = dm.get_fmodel(scattering_table=table)
    #print(fmodel.r_work())
    xrs = fmodel.xray_structure
    assert (xrs.get_scattering_table() == table)
    assert (xrs.scattering_type_registry_params.table == table)
  os.remove(pdb_fn)
  os.remove(mtz_fn)

# ------------------------------------------------------------------------------

def tst002():
  """
  Test scattering table consistency after selections.

  This function sets up an atomic model from a PDB string and assigns
  different scattering tables ("n_gaussian", "wk1995", "it1992", "electron").
  It then verifies that the scattering tables are consistent after xrs.select().

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If the scattering table retrieved after applying selections do not match
      the expected table.
  """
  for table in ["n_gaussian", "wk1995", "it1992", "electron"]:
    pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
    model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
    # get a selection
    sel = model.selection('name N or name CA or name C or name O')
    # copy model
    m1 = model.deep_copy()
    # -----
    # Test 1: check that table is consistent after applying xrs.select()
    # -----
    # set the scattering table via model object
    m1.setup_scattering_dictionaries(scattering_table=table)
    # check that this table is consistent with what can be accessed with xrs
    xrs1 = m1.get_xray_structure()
    assert (xrs1.scattering_type_registry_params.table == table)
    assert (xrs1.get_scattering_table() == table)
    # Check that xrs remembers scattering table after selection
    xrs_selected = xrs1.select(sel)
    assert (xrs_selected.get_scattering_table() == table)
    # -----
    # Test 2: check that table is consistent after deep_copy()
    # -----
    xrs_copy = xrs1.deep_copy_scatterers()
    assert (xrs_copy.get_scattering_table() == table)

# ------------------------------------------------------------------------------

def tst003():
  cs = crystal.symmetry((10, 20, 30, 90, 90, 90), "P 1")
  sp = crystal.special_position_settings(cs)
  scatterers = flex.xray_scatterer((
    xray.scatterer("o", (0.5, 0, 0)),
    xray.scatterer("c", (0, 0, 0))))
  xrs = xray.structure(sp, scatterers)
  # we have not set any scattering table yet, so it should be None
  assert (xrs.get_scattering_table() is None)
  #fc = xrs.structure_factors(d_min=1).f_calc()
  # here we create a default, which is n_gaussian
  xrs.scattering_type_registry()
  assert (xrs.get_scattering_table() == 'n_gaussian')
  # Now we set it explicitly
  xrs.scattering_type_registry(table = 'electron')
  assert (xrs.get_scattering_table() == 'electron')

# ------------------------------------------------------------------------------

def tst004():
  """
  Test scattering table consistency after pickling a model.

  mmtbx.model.manager.__getstate__ drops _xray_structure before pickling, so
  the unpickled model rebuilds it lazily from the hierarchy. Without restoring
  the scattering table the rebuilt xray_structure silently falls back to the
  default table and then computes *different* structure factors than the model
  that was pickled.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If the scattering table, its d_min, or the resulting scattering factors
      differ between the original and the unpickled model.
  """
  def gaussians(model):
    reg = model.get_xray_structure().scattering_type_registry()
    return dict((k, (v.n_terms(), tuple(v.array_of_a()), tuple(v.array_of_b()),
                     v.c()))
                for k, v in reg.as_type_gaussian_dict().items())
  for table in ["n_gaussian", "wk1995", "it1992", "electron"]:
    for d_min in [None, 2.0]:
      pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
      model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
      model.setup_scattering_dictionaries(scattering_table=table, d_min=d_min)
      expected = gaussians(model)
      #
      unpickled = pickle.loads(pickle.dumps(model, -1))
      xrs = unpickled.get_xray_structure()
      # the table must have survived the round trip ...
      assert (xrs.get_scattering_table() == table), \
        "table %s d_min %s: got %s" % (table, d_min, xrs.get_scattering_table())
      assert (xrs.scattering_type_registry_params.table == table)
      # ... together with the d_min it was set up with, because "n_gaussian"
      # at a different d_min is a different table
      assert (xrs.scattering_type_registry_params.d_min == d_min), \
        "table %s d_min %s: got %s" % (
          table, d_min, xrs.scattering_type_registry_params.d_min)
      # and, most importantly, the actual scattering factors must be identical
      assert (gaussians(unpickled) == expected), \
        "table %s d_min %s: scattering factors changed by pickling" % (
          table, d_min)

# ------------------------------------------------------------------------------

def tst005():
  """
  Test that a model can be processed after copy.deepcopy or pickling.

  The pickle of an xray_structure keeps the scattering factors but not the
  name of the table they came from: the name comes back as an empty string.
  For a model that had no scattering table set, process() then stopped with
  'Unknown scattering_table: ""'. A table that process() cannot restore
  (scattering factors given as a dictionary, standard factors passed that way
  included, or a name the model does not know) is replaced by the default
  table with a note in the log of the model.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If the copy of a model does not report the scattering table that
      model.deep_copy() reports, before or after process(), or if the note
      in the log of the model is not the expected one.
  """
  def by_deepcopy(model):
    return copy.deepcopy(model)
  def by_pickle(model):
    return pickle.loads(pickle.dumps(model, -1))
  def new_model(table, log=None):
    if log is None:
      log = null_out()
    pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
    model = mmtbx.model.manager(model_input=pdb_inp, log=log)
    if table is not None:
      model.setup_scattering_dictionaries(scattering_table=table)
    return model
  for copy_method in [by_deepcopy, by_pickle]:
    # No table set: process() of the copy works, and the copy has the default
    # table, as model.deep_copy() has, before and after process()
    model = new_model(table=None)
    expected = model.deep_copy().get_scattering_table()
    assert (expected == "n_gaussian"), expected
    copied = copy_method(model)
    copied.process(make_restraints=True)
    assert (copied.get_scattering_table() == expected), \
      "%s, no table set, after process: got %s" % (
        copy_method.__name__, repr(copied.get_scattering_table()))
    copied = copy_method(model)
    assert (copied.get_scattering_table() == expected), \
      "%s, no table set: got %s" % (
        copy_method.__name__, repr(copied.get_scattering_table()))
    # A table that was set is kept by the copy, and by process() of the copy
    for table in ["n_gaussian", "wk1995", "it1992", "electron", "neutron"]:
      copied = copy_method(new_model(table=table))
      assert (copied.get_scattering_table() == table), \
        "%s, table %s: got %s" % (
          copy_method.__name__, table, repr(copied.get_scattering_table()))
      copied.process(make_restraints=True)
      assert (copied.get_scattering_table() == table), \
        "%s, table %s, after process: got %s" % (
          copy_method.__name__, table, repr(copied.get_scattering_table()))
    # A table that was set on the xray_structure only (the model has no
    # scattering_dict_info) is kept by the copy, as model.deep_copy() keeps
    # it, and by process() of the copy
    for table in ["wk1995", "it1992", "electron", "neutron"]:
      model = new_model(table=None)
      model.get_xray_structure().scattering_type_registry(table=table)
      assert (model.deep_copy().get_scattering_table() == table)
      copied = copy_method(model)
      assert (copied.get_scattering_table() == table), \
        "%s, table %s on xrs: got %s" % (
          copy_method.__name__, table, repr(copied.get_scattering_table()))
      copied.process(make_restraints=True)
      assert (copied.get_scattering_table() == table), \
        "%s, table %s on xrs, after process: got %s" % (
          copy_method.__name__, table, repr(copied.get_scattering_table()))
  # An xray_structure that was pickled on its own has lost the name of its
  # table. process() of a model that holds it must not stop: it makes a new
  # xray_structure, as it does for a model that never had a table. The
  # default table is what that xray_structure had: no note.
  note = "NOTE: the scattering table of the model"
  def notes(log):
    return [line for line in log.getvalue().splitlines() if note in line]
  log = StringIO()
  model = new_model(table=None, log=log)
  xrs = model.get_xray_structure()
  xrs.scattering_type_registry()
  model.set_xray_structure(pickle.loads(pickle.dumps(xrs, -1)))
  assert (model.get_scattering_table() == ""), model.get_scattering_table()
  model.process(make_restraints=True)
  reference = new_model(table=None)
  reference.process(make_restraints=True)
  assert (model.get_scattering_table() == reference.get_scattering_table())
  assert (notes(log) == []), notes(log)
  # A table other than the default one is still named in
  # scattering_type_registry_params of the unpickled xray_structure:
  # process() keeps that table.
  log = StringIO()
  model = new_model(table=None, log=log)
  xrs = model.get_xray_structure()
  xrs.scattering_type_registry(table="electron")
  model.set_xray_structure(pickle.loads(pickle.dumps(xrs, -1)))
  assert (model.get_scattering_table() == ""), model.get_scattering_table()
  model.process(make_restraints=True)
  assert (model.get_scattering_table() == "electron"), \
    model.get_scattering_table()
  assert (notes(log) == []), notes(log)
  # Custom scattering factors (custom_dict) leave no table name: process()
  # replaces them by the default table and says so, also after a pickle of
  # the xray_structure.
  from cctbx.eltbx import xray_scattering
  custom_dict = {
    "N": xray_scattering.gaussian(7.0),
    "C": xray_scattering.gaussian(6.0),
    "O": xray_scattering.gaussian(8.0)}
  for pickled in [False, True]:
    log = StringIO()
    model = new_model(table=None, log=log)
    xrs = model.get_xray_structure()
    xrs.scattering_type_registry(custom_dict=custom_dict)
    if pickled:
      model.set_xray_structure(pickle.loads(pickle.dumps(xrs, -1)))
    assert (model.get_scattering_table() == ""), model.get_scattering_table()
    model.process(make_restraints=True)
    assert (model.get_scattering_table() == "n_gaussian"), \
      model.get_scattering_table()
    assert (notes(log) == ['%s (scattering factors given as a dictionary, '
      'not by table name) cannot be '
      'restored after processing: the default table (n_gaussian) is '
      'used.' % note]), ("custom_dict, pickled: %s" % pickled, notes(log))
  # A registry rebuilt from a full standard dictionary passed as custom_dict
  # (as fmodel_xray() in mmtbx/__init__.py does) keeps no table name either:
  # process() replaces those factors by the default table and says so.
  log = StringIO()
  model = new_model(table=None, log=log)
  xrs = model.get_xray_structure()
  standard_dict = xrs.scattering_type_registry(
    table="wk1995", d_min=2).as_type_gaussian_dict()
  xrs._scattering_type_registry = None
  xrs.scattering_type_registry(custom_dict=standard_dict)
  assert (model.get_scattering_table() == ""), model.get_scattering_table()
  model.process(make_restraints=True)
  assert (model.get_scattering_table() == "n_gaussian"), \
    model.get_scattering_table()
  assert (notes(log) == ['%s (scattering factors given as a dictionary, '
    'not by table name) cannot be '
    'restored after processing: the default table (n_gaussian) is '
    'used.' % note]), ("standard dictionary as custom_dict", notes(log))
  # "xray" is a name the xray_structure accepts for the default table and the
  # model does not know: process() gives the default table and does not stop,
  # and says so.
  log = StringIO()
  model = new_model(table=None, log=log)
  xrs = model.get_xray_structure()
  xrs.scattering_type_registry(table="xray")
  model.set_xray_structure(pickle.loads(pickle.dumps(xrs, -1)))
  model.process(make_restraints=True)
  assert (model.get_scattering_table() == "n_gaussian"), \
    model.get_scattering_table()
  assert (notes(log) == ['%s ("xray") cannot be restored after processing: '
    'the default table (n_gaussian) is used.' % note]), notes(log)

# ------------------------------------------------------------------------------

if(__name__ == "__main__"):
  """
  Run the scattering table tests.

  This script executes the following tests:
  - `tst000()`: Ensures cconsistency between model object and xray_structure.
  - `tst001()`: consistency between what is supplied in the data manager and
     the xray_structure retrieved from the fmodel object
  - `tst002()`: Ensure consistency after xrs.select()
  - `tst003()`: illustrate toy example
  - `tst004()`: Ensure consistency after pickling a model
  - `tst005()`: Ensure a copied or pickled model can be processed

  Returns
  -------
  None
  """
  t0 = time.time()
  tst000()
  tst001()
  tst002()
  tst003() # toy example
  tst004()
  tst005()
  print("OK. Time: %8.3f"%(time.time()-t0))
