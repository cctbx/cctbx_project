from __future__ import division, print_function
import time, os
import pickle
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

note = "NOTE: the scattering table of the model"

def new_model(table=None, log=None):
  """Return the model of pdb_str, with the scattering table set up if given."""
  if log is None:
    log = null_out()
  pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
  model = mmtbx.model.manager(model_input=pdb_inp, log=log)
  if table is not None:
    model.setup_scattering_dictionaries(scattering_table=table)
  return model

def gaussians(model):
  """Return the scattering factors of a model as comparable tuples."""
  reg = model.get_xray_structure().scattering_type_registry()
  return dict((k, (v.n_terms(), tuple(v.array_of_a()), tuple(v.array_of_b()),
                   v.c()))
              for k, v in reg.as_type_gaussian_dict().items())

def notes(log):
  """Return the lines of a log that are the note about the table."""
  return [line for line in log.getvalue().splitlines() if note in line]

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

  A copy of a model reports the scattering table that model.deep_copy()
  reports, and process() of the copy keeps it. An xray_structure pickled on
  its own keeps the name of its table. A registry that lost the name (one
  from a pickle made before the name was pickled) is processed with the table
  named in its scattering_type_registry_params. A table that process() cannot
  restore (scattering factors given as a dictionary, standard factors passed
  that way included, or a name the model does not know) is replaced by the
  default table with a note in the log of the model.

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
  import copy
  from io import StringIO
  def by_deepcopy(model):
    return copy.deepcopy(model)
  def by_pickle(model):
    return pickle.loads(pickle.dumps(model, -1))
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
    # A table that was set is kept by process() of the copy
    for table in ["n_gaussian", "wk1995", "it1992", "electron", "neutron"]:
      copied = copy_method(new_model(table=table))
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
    # A table set on the xray_structure after the model was set up with
    # another one: the copy has the table of the xray_structure, as
    # model.deep_copy() has
    model = new_model(table="electron")
    model.get_xray_structure().scattering_type_registry(table="wk1995")
    expected = model.deep_copy().get_scattering_table()
    assert (expected == "wk1995"), expected
    copied = copy_method(model)
    assert (copied.get_scattering_table() == expected), \
      "%s, electron set up, wk1995 on xrs: got %s" % (
        copy_method.__name__, repr(copied.get_scattering_table()))
  # An xray_structure pickled on its own keeps the name of its table, the
  # default one or another: process() of a model that holds it keeps that
  # table, with no note.
  for table in [None, "electron"]:
    log = StringIO()
    model = new_model(table=None, log=log)
    xrs = model.get_xray_structure()
    xrs.scattering_type_registry(table=table)
    expected = xrs.get_scattering_table()
    model.set_xray_structure(pickle.loads(pickle.dumps(xrs, -1)))
    assert (model.get_scattering_table() == expected), \
      "table %s, pickled xrs: got %s" % (
        table, repr(model.get_scattering_table()))
    model.process(make_restraints=True)
    assert (model.get_scattering_table() == expected), \
      "table %s, pickled xrs, after process: got %s" % (
        table, repr(model.get_scattering_table()))
    assert (notes(log) == []), notes(log)
  # A registry that lost its table name, as one from a pickle made before the
  # name was pickled: the table named in scattering_type_registry_params of
  # the xray_structure is kept.
  log = StringIO()
  model = new_model(table=None, log=log)
  xrs = model.get_xray_structure()
  xrs.scattering_type_registry(table="electron").set_last_table("")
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
  # A registry rebuilt from a full standard dictionary passed as custom_dict,
  # for a model with no scattering_dict_info, keeps no table name either:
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
  # "xray" is a name the xray_structure accepts for the default table: the
  # registry is named "n_gaussian", which process() keeps, also after a
  # pickle of the xray_structure, with no note.
  for pickled in [False, True]:
    log = StringIO()
    model = new_model(table=None, log=log)
    xrs = model.get_xray_structure()
    xrs.scattering_type_registry(table="xray")
    if pickled:
      model.set_xray_structure(pickle.loads(pickle.dumps(xrs, -1)))
    model.process(make_restraints=True)
    assert (model.get_scattering_table() == "n_gaussian"), \
      model.get_scattering_table()
    assert (notes(log) == []), ("xray, pickled: %s" % pickled, notes(log))
  # A registry that lost that name has "xray" left only in
  # scattering_type_registry_params, a name the model does not know:
  # process() gives the default table, does not stop, and says so.
  log = StringIO()
  model = new_model(table=None, log=log)
  xrs = model.get_xray_structure()
  xrs.scattering_type_registry(table="xray").set_last_table("")
  model.process(make_restraints=True)
  assert (model.get_scattering_table() == "n_gaussian"), \
    model.get_scattering_table()
  assert (notes(log) == ['%s ("xray") cannot be restored after processing: '
    'the default table (n_gaussian) is used.' % note]), notes(log)

# ------------------------------------------------------------------------------

def tst006():
  """
  Test that process() keeps the table of a registry rebuilt from a dictionary.

  mmtbx.fmodels.fmodel_xray() rebuilds the registry of the xray_structure from
  its scattering dictionary, with no table: the table name is then an empty
  string. scattering_dict_info of the model still names the table the model
  was set up with, and process() restores that table. If the dictionary held
  other factors than the model's own, process() says that they are replaced.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If process() changes the table or the scattering factors, or the note
      is not the expected one.
  """
  from io import StringIO
  for table in ["wk1995", "it1992", "electron"]:
    log = StringIO()
    model = new_model(table=table, log=log)
    expected = gaussians(model)
    xrs = model.get_xray_structure()
    own_dict = xrs.scattering_type_registry().as_type_gaussian_dict()
    xrs._scattering_type_registry = None
    xrs.scattering_type_registry(custom_dict=own_dict)
    assert (model.get_scattering_table() == ""), model.get_scattering_table()
    model.process(make_restraints=True)
    assert (model.get_scattering_table() == table), \
      "%s: got %s" % (table, repr(model.get_scattering_table()))
    assert (gaussians(model) == expected), \
      "%s: scattering factors changed by process()" % table
    assert (notes(log) == []), (table, notes(log))
  # A dictionary with other factors than those of the model holds custom
  # ones: process() restores the table and says so.
  from cctbx.eltbx import xray_scattering
  log = StringIO()
  model = new_model(table="wk1995", log=log)
  xrs = model.get_xray_structure()
  custom_dict = {
    "N": xray_scattering.gaussian(7.0),
    "C": xray_scattering.gaussian(6.0),
    "O": xray_scattering.gaussian(8.0)}
  xrs._scattering_type_registry = None
  xrs.scattering_type_registry(custom_dict=custom_dict)
  assert (model.get_scattering_table() == ""), model.get_scattering_table()
  model.process(make_restraints=True)
  assert (model.get_scattering_table() == "wk1995"), \
    model.get_scattering_table()
  assert (notes(log) == ['%s (scattering factors given as a dictionary, '
    'not by table name) cannot be restored after processing: the table '
    '"wk1995" is used.' % note]), notes(log)

# ------------------------------------------------------------------------------

def tst007():
  """
  Test the note for custom scattering factors set with a table name.

  process() sets up the named table again, which replaces the custom factors:
  it says so. The model's own factors passed with their table name (as
  fmodel_neutron() does) give no note, whether or not the registry keeps
  the name.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If the table or its factors are not the named table's after process(),
      or the note is not the expected one.
  """
  from io import StringIO
  from cctbx.eltbx import xray_scattering
  log = StringIO()
  model = new_model(table=None, log=log)
  xrs = model.get_xray_structure()
  custom_dict = {
    "N": xray_scattering.gaussian(1.0),
    "C": xray_scattering.gaussian(1.0),
    "O": xray_scattering.gaussian(1.0)}
  xrs.scattering_type_registry(table="electron", custom_dict=custom_dict)
  model.process(make_restraints=True)
  assert (model.get_scattering_table() == "electron"), \
    model.get_scattering_table()
  assert (gaussians(model) == gaussians(new_model(table="electron")))
  assert (notes(log) == ['%s (scattering factors given as a dictionary, '
    'not by table name) cannot be restored after processing: the table '
    '"electron" is used.' % note]), notes(log)
  # The model's own factors passed with the name of their table, as
  # mmtbx.fmodels.fmodel_neutron() does, are not custom ones: no note. With
  # a new registry (as fmodel_neutron() makes) the table name is empty; with
  # the registry kept, it stays.
  for new_registry in [True, False]:
    log = StringIO()
    model = new_model(table="neutron", log=log)
    xrs = model.get_xray_structure()
    if new_registry:
      xrs._scattering_type_registry = None
    xrs.scattering_type_registry(custom_dict=model.neutron_scattering_dict,
      table="neutron")
    model.process(make_restraints=True)
    assert (model.get_scattering_table() == "neutron"), \
      model.get_scattering_table()
    assert (notes(log) == []), ("new registry: %s" % new_registry, notes(log))

# ------------------------------------------------------------------------------

def tst008():
  """
  Test that process() keeps the d_min of a table set on the xray_structure.

  The model has no scattering_dict_info; its xray_structure has n_gaussian
  at d_min=3. process() gives the same scattering factors, whether or not
  the xray_structure went through a pickle.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If process() changes the scattering factors.
  """
  default = gaussians(new_model(table="n_gaussian"))
  for pickled in [False, True]:
    model = new_model(table=None)
    xrs = model.get_xray_structure()
    xrs.scattering_type_registry(table="n_gaussian", d_min=3)
    expected = gaussians(model)
    assert (expected != default)
    if pickled:
      model.set_xray_structure(pickle.loads(pickle.dumps(xrs, -1)))
    model.process(make_restraints=True)
    assert (model.get_scattering_table() == "n_gaussian"), \
      model.get_scattering_table()
    assert (gaussians(model) == expected), \
      "pickled %s: scattering factors changed by process()" % pickled

# ------------------------------------------------------------------------------

def tst009():
  """
  Test that process() keeps the inelastic form factors set up with a table.

  Returns
  -------
  None

  Raises
  ------
  AssertionError
      If fp or fdp of a scatterer, or the record of the inelastic form
      factors in scattering_dict_info, change in process().
  """
  def fp_fdp(model):
    return dict((sc.label, (sc.fp, sc.fdp))
                for sc in model.get_xray_structure().scatterers())
  model = new_model(table=None)
  model.setup_scattering_dictionaries(scattering_table="n_gaussian",
    set_inelastic_form_factors="sasaki", iff_wavelength=1.0)
  expected = fp_fdp(model)
  assert (max([abs(fp) for fp, fdp in expected.values()]) > 0)
  model.process(make_restraints=True)
  assert (fp_fdp(model) == expected), fp_fdp(model)
  sdi = model.scattering_dict_info
  assert (sdi.set_inelastic_form_factors == "sasaki"), \
    sdi.set_inelastic_form_factors
  assert (sdi.iff_wavelength == 1.0), sdi.iff_wavelength
  # A copy keeps them too when a table was set on the xray_structure after
  # the model was set up: the copy has the table of the xray_structure.
  model = new_model(table=None)
  model.setup_scattering_dictionaries(scattering_table="n_gaussian",
    set_inelastic_form_factors="sasaki", iff_wavelength=1.0)
  model.get_xray_structure().scattering_type_registry(table="wk1995")
  expected = fp_fdp(model)
  copied = pickle.loads(pickle.dumps(model, -1))
  assert (copied.get_scattering_table() == "wk1995"), \
    copied.get_scattering_table()
  assert (fp_fdp(copied) == expected), fp_fdp(copied)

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
  - `tst006()`: process() keeps the table of a registry rebuilt from a dict
  - `tst007()`: note for custom factors set with a table name
  - `tst008()`: process() keeps the d_min of a table set on xrs only
  - `tst009()`: process() keeps inelastic form factors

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
  tst006()
  tst007()
  tst008()
  tst009()
  print("OK. Time: %8.3f"%(time.time()-t0))
