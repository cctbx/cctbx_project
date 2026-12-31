"""reduce2: an added H within 0.5 A of its own symmetry mate is left out
(tst_reduce2_h_on_own_mate.py). Here: two MODELs. The exchange of symmetric
atom names in one MODEL is not applied to the same residue of another
MODEL, also when two MODEL blocks of a malformed file have the same number.
"""
from mmtbx.regression import tst_reduce2_h_on_own_mate as t
from mmtbx.regression import tst_reduce2_h_on_own_mate_2 as u

def block(text, number):
  return "MODEL     %4d\n" % number + "\n".join(
    text.splitlines()[1:-1]) + "\nENDMDL\n"

def two_blocks(supplied, second_number):
  """Phe A 1 of flfl twice, with one ring H of the input each. First block
  (MODEL 1): CD1/CD2 and CE1/CE2 named the other way round, 0.70 A away
  from the axis: an exchange, nothing to leave out. Second block: proper
  names, the H named supplied given; HE2 is the one near the axis"""
  other = {"HE1": "HE2", "HE2": "HE1"}[supplied]
  first = t.moved(u.phe_with(supplied), -0.7)
  second = "\n".join(u.swapped(u.phe_with(other).splitlines(), 1,
    [("CD1", "CD2"), ("CE1", "CE2"), ("HE1", "HE2")])) + "\n"
  return first.splitlines()[0] + "\n" + block(first, 1) + \
    block(second, second_number) + "END\n"

def ring_h_per_block(out):
  found = [dict((a.name.strip(), a.xyz) for a in m.atoms()
    if a.name.strip() in ("HE1", "HE2")) for m in t.hierarchy_of(out).models()]
  assert len(found) == 2 and sorted(found[0]) == ["HE1", "HE2"], found
  return found[1]

def supplied_he2_stays(run, second_number):
  out, desc, log = run(two_blocks("HE2", second_number))
  h = ring_h_per_block(out)
  assert sorted(h) == ["HE1", "HE2"], h
  assert u.near(h["HE2"], u.ON_AXIS) and u.near(h["HE1"], u.OFF_AXIS), h
  assert u.LEFT_OUT not in log, log
  lines = [l for l in log.splitlines() if u.SUPPLIED in l]
  assert len(lines) == 1 and "HE2 PHE A   1" in lines[0], log
  if desc is not None:
    assert u.SUPPLIED in desc and t.CAUSE not in desc, desc
    assert desc.count("model %d PHE A 1: HE2 on CE2 (CE2 2.31 A" %
      second_number) == 1, desc

def added_he2_left_out(run, second_number):
  out, desc, log = run(two_blocks("HE1", second_number))
  h = ring_h_per_block(out)
  assert sorted(h) == ["HE1"] and u.near(h["HE1"], u.OFF_AXIS), h
  assert u.reads(out)
  assert u.SUPPLIED not in log, log
  lines = [l for l in log.splitlines() if u.LEFT_OUT in l]
  assert len(lines) == 1 and "HE2 PHE A   1" in lines[0], log
  if desc is not None:
    assert u.SUPPLIED not in desc and t.CAUSE in desc, desc
    assert desc.count("model %d PHE A 1: HE2 on CE2 (CE2 2.31 A" %
      second_number) == 1, desc

def test_same_number_supplied_h_stays_add():
  supplied_he2_stays(u.by_program("add"), 1)

def test_same_number_added_h_left_out_add():
  added_he2_left_out(u.by_program("add"), 1)

def test_same_number_supplied_h_stays_place():
  supplied_he2_stays(u.by_program("place"), 1)

def test_same_number_added_h_left_out_place():
  added_he2_left_out(u.by_program("place"), 1)

def test_two_models_with_their_own_numbers():
  for approach in ("add", "place"):
    supplied_he2_stays(u.by_program(approach), 2)
    added_he2_left_out(u.by_program(approach), 2)

def test_two_models_library_path():
  for second_number in (1, 2):
    supplied_he2_stays(u.by_library, second_number)
    added_he2_left_out(u.by_library, second_number)

if __name__ == "__main__":
  test_same_number_supplied_h_stays_add()
  test_same_number_added_h_left_out_add()
  test_same_number_supplied_h_stays_place()
  test_same_number_added_h_left_out_place()
  test_two_models_with_their_own_numbers()
  test_two_models_library_path()
  print("OK")
