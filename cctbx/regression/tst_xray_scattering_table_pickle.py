"""The table name of a scattering_type_registry survives pickle and copy."""
import time

# pickle.dumps(registry, 2) of a registry with the wk1995 factors of C and O,
# made by the code before the table name was pickled: it holds no table name.
old_pickle = (
  b'\x80\x02ccctbx_xray_ext\nscattering_type_registry\nq\x00}q\x01(X\x01'
  b'\x00\x00\x00Cq\x02K\x01X\x01\x00\x00\x00Oq\x03K\x00u]q\x04(ccctbx_eltbx'
  b'_xray_scattering_ext\ngaussian\nq\x05((G@\x07\xae\xf4`\x00\x00\x00G@\x04'
  b'\x12\x0f \x00\x00\x00G?\xe4iJ\xc0\x00\x00\x00G?\xe7!} \x00\x00\x00G?\xf2H'
  b'\xba\x80\x00\x00\x00tq\x06(G@,]Q\x00\x00\x00\x00G@\x17\xbfW\xc0\x00\x00'
  b'\x00G?\xbc\xdb\x9c\x80\x00\x00\x00G@Az\xaf\x80\x00\x00\x00G?\xd8\xf9\xb1'
  b'@\x00\x00\x00tq\x07G?\x9b\xa9\x8e\xe0\x00\x00\x00\x88tq\x08Rq\th\x05((G@'
  b'\x05B\x92\x80\x00\x00\x00G?\xf1?\xcf\xc0\x00\x00\x00G?\xf7\xda\xc3`\x00'
  b'\x00\x00G\xc0\x10\xf6\xdb\x00\x00\x00\x00G?\xe6\xd7`@\x00\x00\x00tq\n(G@-'
  b'\x8f\xbf\x80\x00\x00\x00G?\xe8\xdbW@\x00\x00\x00G@E\x0b\x1d\xa0\x00\x00'
  b'\x00G\xbf3D\x80`\x00\x00\x00G?\xce\xa9\x15@\x00\x00\x00tq\x0bG@\x111"\x80'
  b'\x00\x00\x00\x88tq\x0cRq\recscitbx_array_family_flex_ext\nsize_t\nq\x0e)'
  b'Rq\x0fcscitbx_array_family_flex_ext\ngrid\nq\x10K\x00\x85q\x11K\x02\x85q'
  b'\x12\x88\x87q\x13Rq\x14K\x02\x85q\x15bc_codecs\nencode\nq\x16X\x06\x00\x00'
  b'\x00\x02\x02\x02\x01\x02\x01q\x17X\x06\x00\x00\x00latin1q\x18\x86q\x19Rq'
  b'\x1a\x86q\x1bb\x87q\x1cRq\x1d.')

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
    copied = copy.deepcopy(registry)
    assert copied.last_table() == table, \
      "%s, registry deepcopy: got %s" % (table, repr(copied.last_table()))

def exercise_old_pickle():
  """
  A registry pickle made without the table name still loads.

  It has the factors it had, and no table name, as before.

  Raises
  ------
  AssertionError
      If the old pickle loads with other factors or a table name.
  """
  import pickle
  registry = pickle.loads(old_pickle)
  assert registry.last_table() == "", repr(registry.last_table())
  expected = new_structure().scattering_type_registry(table="wk1995")
  assert gaussians(registry) == gaussians(expected)

if __name__ == "__main__":
  t0 = time.time()
  exercise_copies()
  exercise_old_pickle()
  print("OK. Time: %8.3f" % (time.time() - t0))
