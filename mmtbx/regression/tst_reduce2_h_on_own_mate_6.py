"""reduce2: an added H within 0.5 A of its own symmetry mate is left out
(tst_reduce2_h_on_own_mate.py). Here: an H of the input whose name is
written left-justified ('HE2 ') is the same H as with the usual padding,
also when processing exchanges the names of the ring atoms. The H that
placement renames: tst_reduce2_h_on_own_mate_7.py.
"""
from mmtbx.regression import tst_reduce2_h_on_own_mate as t
from mmtbx.regression import tst_reduce2_h_on_own_mate_2 as u

def left_justified(text, name):
  """the atom name written from column 13"""
  lines = [l[:12] + name.ljust(4) + l[16:]
    if l.startswith("ATOM") and l[12:16].strip() == name else l
    for l in text.splitlines()]
  result = "\n".join(lines) + "\n"
  assert result != text
  return result

def own_mate_lines(log):
  return [l for l in log.splitlines() if "own symmetry mate" in l]

def as_with_the_usual_padding(text, name, kept, site):
  """place, add and the library path on the model with the name of the
  supplied H left-justified: the written model is the one of the usual
  padding, byte for byte, and so are the lines of the log. kept: the
  supplied H is the one near the axis, which stays and is named; else the
  added one is left out and the file reads back. site: of the supplied H;
  an H is written within 0.36 A of it (idealized: 0.30 A; moved onto the
  axis by the X-ray structure: 0.35 A; the other H is over 1.6 A away)"""
  for run in (u.by_program("place"), u.by_program("add"), u.by_library):
    out, desc, log = run(text)
    out_left, desc_left, log_left = run(left_justified(text, name))
    assert out_left == out, (name, out_left)
    assert own_mate_lines(log_left) == own_mate_lines(log), log_left
    assert (u.SUPPLIED in log_left) == kept, log_left
    assert (u.LEFT_OUT in log_left) != kept, log_left
    assert u.reads(out_left) != kept
    if desc_left is not None:
      assert (u.SUPPLIED in desc_left) == kept, desc_left
      assert (t.CAUSE in desc_left) != kept, desc_left
    assert [a for a in t.hierarchy_of(out_left).atoms()
      if a.element.strip() == "H" and a.distance(site) < 0.36], (name,
      out_left)

def test_added_ring_h_beside_a_left_justified_name():
  """the supplied 'HE2 ' is HE1 after the exchange; the new ring H, on its
  own mate, is not taken for it"""
  as_with_the_usual_padding(u.phe_with("HE2"), "HE2", False, u.OFF_AXIS)

def test_supplied_ring_h_with_a_left_justified_name():
  """the supplied 'HE1 ', HE2 after the exchange, is on its own mate"""
  as_with_the_usual_padding(u.phe_with("HE1"), "HE1", True, u.ON_AXIS)

if __name__ == "__main__":
  test_added_ring_h_beside_a_left_justified_name()
  test_supplied_ring_h_with_a_left_justified_name()
  print("OK")
