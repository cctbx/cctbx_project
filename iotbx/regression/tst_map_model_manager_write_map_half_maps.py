"""
Writing the full map of a map_model_manager made from half maps only.

Objective: write_map with the default map_id ('map_manager') writes the
average of the half maps when only half maps were supplied, without the
full map being requested first. The average is not stored, so a later
write reflects changes to the half maps, and write_map without a file
name does nothing.
Means and expected results: a manager made from two 8^3 half maps (random
values, different in each) has no full map. write_map(None) calculates no
average and stores no full map. write_map('full.ccp4') writes
(half 1 + half 2) / 2 and stores no full map; write_map for another
missing map_id writes nothing. After the second
half map is replaced, a second write_map writes the new average. The half
maps are not changed by writing. With one half map left, nothing is
written.
"""
import os, random
from io import StringIO
from scitbx.array_family import flex

def _symmetry():
  from cctbx import crystal
  return crystal.symmetry(unit_cell = (16, 16, 16, 90, 90, 90),
    space_group_symbol = "P1")

def _random_data(seed):
  rnd = random.Random(seed)
  data = flex.double([rnd.random() for i in range(512)])
  data.reshape(flex.grid(8, 8, 8))
  return data

def _half_map(seed):
  from iotbx.map_manager import map_manager
  return map_manager(map_data = _random_data(seed), unit_cell_grid = (8, 8, 8),
    unit_cell_crystal_symmetry = _symmetry(), wrapping = False)

def _write_and_compare(mmm, file_name, expected):
  from iotbx.map_manager import map_manager
  if os.path.isfile(file_name):
    os.remove(file_name)
  mmm.write_map(file_name)
  assert os.path.isfile(file_name), "no file written"
  written = map_manager(file_name).map_data().as_1d()
  diff = flex.max(flex.abs(written - expected.as_1d()))
  print("half_maps: wrote %s, max difference from average %.2e" % (
    file_name, diff))
  assert diff < 1.e-5, diff

def exercise_half_maps():
  """Default write_map with half maps only writes their current average."""
  from iotbx.map_model_manager import map_model_manager
  h1, h2 = _half_map(1), _half_map(2)
  d1, d2 = h1.map_data().deep_copy(), h2.map_data().deep_copy()
  mmm = map_model_manager(map_manager_1 = h1, map_manager_2 = h2)
  mmm.set_log(StringIO())
  assert mmm.map_dict().get("map_manager") is None
  calls = []  # no file name: no average calculated, nothing stored
  average = mmm._average_of_half_maps
  mmm._average_of_half_maps = lambda: calls.append(1) or average()
  mmm.write_map(None)
  del mmm._average_of_half_maps
  assert not calls, "half-map average calculated without a file name"
  assert mmm.map_dict().get("map_manager") is None, "average stored"
  other = "tst_write_map_half_maps_other.ccp4"  # another id: no average
  if os.path.isfile(other):
    os.remove(other)
  mmm.write_map(other, map_id = "map_manager_3")
  assert not os.path.isfile(other), "average written for another map_id"
  _write_and_compare(mmm, "tst_write_map_half_maps_full.ccp4", (d1 + d2) * 0.5)
  assert mmm.map_dict().get("map_manager") is None, "average stored"
  assert flex.max(flex.abs(mmm.map_dict()["map_manager_1"].map_data() - d1)
    ) == 0
  assert flex.max(flex.abs(mmm.map_dict()["map_manager_2"].map_data() - d2)
    ) == 0
  d3 = _random_data(3)  # replace the second half map
  mmm.map_dict()["map_manager_2"].set_map_data(map_data = d3.deep_copy())
  _write_and_compare(mmm, "tst_write_map_half_maps_full_2.ccp4",
    (d1 + d3) * 0.5)
  # With one half map left there is no full map to write
  mmm.remove_map_manager_by_id("map_manager_2")
  one_half = "tst_write_map_half_maps_one_half.ccp4"
  if os.path.isfile(one_half):
    os.remove(one_half)
  mmm.write_map(one_half)
  assert not os.path.isfile(one_half), "full map written from one half map"

if __name__ == "__main__":
  exercise_half_maps()
  print("OK")
