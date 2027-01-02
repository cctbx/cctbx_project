"""reduce2: an added H within 0.5 A of its own symmetry mate is left out
(tst_reduce2_h_on_own_mate.py). Here: an H of the input whose name is
written left-justified ('HB3 ') is the same H as with the usual padding,
also when placement renames it (the supplied HB3 becomes HB2).
"""
from mmtbx.regression import tst_reduce2_h_on_own_mate_2 as u
from mmtbx.regression import tst_reduce2_h_on_own_mate_6 as w

def test_added_hb3_beside_a_left_justified_name():
  """the supplied 'HB3 ' is renamed HB2; the new HB3 is not taken for it"""
  text, site = u.added_hb3_near_the_axis()
  w.as_with_the_usual_padding(text, "HB3", False, site)

def test_supplied_hb3_with_a_left_justified_name():
  """the supplied 'HB3 ', renamed HB2, is on its own mate"""
  text, site = u.on_the_side_of_hb2()
  w.as_with_the_usual_padding(text, "HB3", True, site)

if __name__ == "__main__":
  test_added_hb3_beside_a_left_justified_name()
  test_supplied_hb3_with_a_left_justified_name()
  print("OK")
