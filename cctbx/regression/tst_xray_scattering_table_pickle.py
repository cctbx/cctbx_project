"""The table name of a scattering_type_registry survives pickle and copy."""
import time

def new_structure():
  """Return a P1 xray structure with one C and one O scatterer."""
  from cctbx import crystal, xray
  from cctbx.array_family import flex
  crystal_symmetry = crystal.symmetry((10, 20, 30, 90, 90, 90), "P 1")
  return xray.structure(
    crystal.special_position_settings(crystal_symmetry),
    flex.xray_scatterer((
      xray.scatterer(label="O1", site=(0.5, 0, 0), scattering_type="O"),
      xray.scatterer(label="C1", site=(0, 0, 0), scattering_type="C"))))

def gaussians(registry):
  """Return the scattering factors of a registry as comparable tuples."""
  result = {}
  for scattering_type, g in registry.as_type_gaussian_dict().items():
    result[scattering_type] = (
      tuple(g.array_of_a()), tuple(g.array_of_b()), g.c())
  return result

def exercise_copies():
  """
  The table name and the factors survive pickle and copy.deepcopy.

  For each table, an xray structure and its registry are pickled (protocols
  0 and highest) and deep-copied. The copy must report the table of the
  original and have the same scattering factors.

  Raises
  ------
  AssertionError
      If a copy reports another table name or other factors.
  """
  import copy
  import pickle
  for table in ["n_gaussian", "it1992", "wk1995", "electron", "neutron"]:
    xrs = new_structure()
    registry = xrs.scattering_type_registry(table=table)
    assert xrs.get_scattering_table() == table, xrs.get_scattering_table()
    copies = [
      ("deepcopy", copy.deepcopy(xrs)),
      ("pickle 0", pickle.loads(pickle.dumps(xrs, 0))),
      ("pickle highest",
        pickle.loads(pickle.dumps(xrs, pickle.HIGHEST_PROTOCOL)))]
    for label, copied in copies:
      assert copied.get_scattering_table() == table, \
        "%s, %s: got %s" % (table, label, repr(copied.get_scattering_table()))
      assert gaussians(copied.scattering_type_registry()) \
        == gaussians(registry), "%s, %s: factors differ" % (table, label)
    copied = pickle.loads(pickle.dumps(registry, pickle.HIGHEST_PROTOCOL))
    assert copied.last_table() == table, \
      "%s, registry pickle: got %s" % (table, repr(copied.last_table()))
    assert gaussians(copied) == gaussians(registry), \
      "%s, registry pickle: factors differ" % table
    copied = copy.deepcopy(registry)
    assert copied.last_table() == table, \
      "%s, registry deepcopy: got %s" % (table, repr(copied.last_table()))
    assert gaussians(copied) == gaussians(registry), \
      "%s, registry deepcopy: factors differ" % table

def exercise_older_reader():
  """
  A cctbx without __setstate__ can read a new registry pickle.

  The pickle is loaded with __setstate__ removed from the class, as in an
  older cctbx. The registry must then report the empty table name, as for
  a pickle made before the name was kept.

  Raises
  ------
  AssertionError
      If last_table() is hidden or reports a name.
  """
  import pickle
  from cctbx import xray
  registry = new_structure().scattering_type_registry(table="electron")
  pickled = pickle.dumps(registry, pickle.HIGHEST_PROTOCOL)
  cls = xray.scattering_type_registry
  setstate = cls.__setstate__
  del cls.__setstate__
  try:
    copied = pickle.loads(pickled)
    assert copied.last_table() == "", repr(copied.last_table())
  finally:
    cls.__setstate__ = setstate

if __name__ == "__main__":
  t0 = time.time()
  exercise_copies()
  exercise_older_reader()
  print("OK. Time: %8.3f" % (time.time() - t0))
