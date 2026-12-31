"""reduce2: an added H within 0.5 A of its own symmetry mate is left out
(tst_reduce2_h_on_own_mate.py). Here: which H is of the input, with
keep_existing_H=True. It is known by the atom, not by its name: placement
and the program rename H, and processing exchanges the names of two sites
(IUPAC names of symmetric side chains: Phe, Tyr, Leu here).
"""
from io import StringIO
from iotbx.data_manager import DataManager
from libtbx.utils import null_out
from libtbx.utils import Sorry
import iotbx.pdb
import mmtbx.model
from mmtbx.hydrogens import place_and_optimize_hydrogens
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.regression import tst_reduce2_h_on_own_mate as t
from mmtbx.regression import tst_reduce2_propeller_names as prop

SUPPLIED = "Supplied H within 0.5 A of their own symmetry mate, kept"
LEFT_OUT = "H left out, within 0.5 A of its own symmetry mate"

# Phe A 1 of flfl with one H on CB, named HB3, on the side of HB2
phe_lines = t.flfl_str.splitlines()[1:12] + [
  "ATOM     17  HB3 PHE A   1       0.305  -3.012   9.419  1.00  5.30"
  "           H"]

def on_the_side_of_hb2():
  """the twofold along y is 0.35 A from the supplied H, which placement
  names HB2. The model and the supplied site"""
  return t.on_axis(phe_lines, -0.045, 9.419), (0.350, -3.012, 0.000)

def added_hb3_near_the_axis():
  """the twofold is near the H that placement adds and names HB3"""
  return t.on_axis(phe_lines, 1.308, 8.602), (-1.003, -3.012, 0.817)

def by_program(approach):
  return lambda text: t.reduce2_on(text, "keep_existing_H=True",
    "approach=" + approach, log=True)

def by_library(text):
  dm = DataManager(["model"])
  dm.process_model_str("input.pdb", text)
  log = StringIO()
  model = place_and_optimize_hydrogens(dm.get_model(), keep_existing_H=True,
    log=log)
  return model.model_as_pdb(), None, log.getvalue()

def reads(text):
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=text.splitlines()), log=null_out())
  try:
    model.process(make_restraints=True)
  except Sorry:
    return False
  return True

def supplied_hb2_stays(run):
  text, site = on_the_side_of_hb2()
  out, desc, log = run(text)
  assert t.h_names(out, 1).count("HB2") == 1, t.h_names(out, 1)
  assert "HB3" in t.h_names(out, 1)
  # moved onto the axis by the X-ray structure, 0.35 A
  assert t.atom(out, 1, "HB2").distance(site) < 0.36
  assert LEFT_OUT not in log, log
  lines = [l for l in log.splitlines() if SUPPLIED in l]
  assert len(lines) == 1 and "HB2 PHE A   1" in lines[0], log
  if desc is not None:
    assert SUPPLIED in desc and t.CAUSE not in desc, desc
    assert desc.count("PHE A 1: HB2 on CB (CB ") == 1, desc

def added_hb3_left_out(run):
  text, site = added_hb3_near_the_axis()
  out, desc, log = run(text)
  assert "HB3" not in t.h_names(out, 1), t.h_names(out, 1)
  # idealized, 0.30 A; the place of HB3 is 1.6 A away
  assert t.atom(out, 1, "HB2").distance(site) < 0.31
  assert reads(out)
  assert SUPPLIED not in log, log
  lines = [l for l in log.splitlines() if LEFT_OUT in l]
  assert len(lines) == 1 and "HB3 PHE A   1" in lines[0], log
  if desc is not None:
    assert SUPPLIED not in desc and t.CAUSE in desc, desc
    assert desc.count("PHE A 1: HB3 on CB (CB ") == 1, desc

def test_supplied_h_renamed_by_placement_add():
  supplied_hb2_stays(by_program("add"))

def test_supplied_h_renamed_by_placement_place():
  supplied_hb2_stays(by_program("place"))

def test_supplied_h_renamed_by_placement_library():
  supplied_hb2_stays(by_library)

def test_added_h_with_the_supplied_name_add():
  added_hb3_left_out(by_program("add"))

def test_added_h_with_the_supplied_name_place():
  added_hb3_left_out(by_program("place"))

def test_added_h_with_the_supplied_name_library():
  added_hb3_left_out(by_library)

def test_supplied_h_renamed_after_the_optimizer():
  """1NA, only HM2 supplied: the Optimizer turns the methyl, the supplied
  atom comes to the site of HM1, near the axis, and is named HM1"""
  lines = [l for l in prop.pdb_1na.splitlines() if l.startswith("HETATM")]
  lines.append("HETATM   17  HM2 1NA A   1    %8.3f%8.3f%8.3f  1.00 20.00"
    "           H" % prop.sites_cm[1])
  out, desc, log = t.reduce2_on(t.on_axis(lines, 18.858, 15.869),
    "keep_existing_H=True", log=True)
  names = [n for n in t.h_names(out, 1) if n.startswith("HM")]
  assert names == ["HM1", "HM2", "HM3"], names
  x, y, z = prop.sites_cm[0]
  assert t.atom(out, 1, "HM1").distance((x - 18.858, y, z - 15.869)) < 0.3
  assert LEFT_OUT not in log, log
  lines = [l for l in log.splitlines() if SUPPLIED in l]
  assert len(lines) == 1 and "HM1 1NA A   1" in lines[0], log
  assert desc.count("1NA A 1: HM1 on CM (CM ") == 1, desc
  assert t.CAUSE not in desc, desc

ON_AXIS = (4.428, -0.214, 10.527)  # where the X-ray structure moves the H
OFF_AXIS = (0.595, 0.901, 11.808)

def swapped(lines, resseq, pairs):
  """the names of each pair of atoms of the residue exchanged, sites kept"""
  other = dict(pairs + [(b, a) for a, b in pairs])
  def line(l):
    name = l[12:16].strip()
    if not l.startswith("ATOM") or int(l[22:26]) != resseq \
        or name not in other: return l
    return l[:12] + l[12:16].replace(name, other[name]) + l[16:]
  return [line(l) for l in lines]

def phe_with(supplied):
  """Phe A 1 of flfl, CD1/CD2 and CE1/CE2 named the other way round, and
  one ring H of the input: HE1 near the axis, or HE2 away from it"""
  lines = swapped(t.flfl_str.splitlines()[:12], 1,
    [("CD1", "CD2"), ("CE1", "CE2")])
  lines.append({
    "HE1": "ATOM     21  HE1 PHE A   1       4.100  -0.214  10.497  1.00"
      " 20.70           H",
    "HE2": "ATOM     20  HE2 PHE A   1       0.595   0.901  11.808  1.00"
      " 20.97           H"}[supplied])
  return "\n".join(lines + ["END", ""])

def ring_h(out):
  return dict((a.name.strip(), a.xyz) for a in t.hierarchy_of(out).atoms()
    if a.name.strip() in ("HE1", "HE2"))

def near(a, b):
  return max(abs(x - y) for x, y in zip(a, b)) < 0.002

def supplied_site_gets_the_other_name(approach):
  """the supplied HE1 is HE2 after the exchange: it stays and is named"""
  out, desc, log = by_program(approach)(phe_with("HE1"))
  h = ring_h(out)
  assert sorted(h) == ["HE1", "HE2"], h
  assert near(h["HE2"], ON_AXIS) and near(h["HE1"], OFF_AXIS), h
  assert not reads(out)
  assert LEFT_OUT not in log, log
  lines = [l for l in log.splitlines() if SUPPLIED in l]
  assert len(lines) == 1 and "HE2 PHE A   1" in lines[0], log
  assert "HE1/HE2" in desc, desc
  assert SUPPLIED in desc and t.CAUSE not in desc, desc
  assert desc.count("PHE A 1: HE2 on CE2 (CE2 2.31 A") == 1, desc

def added_h_gets_the_supplied_name(approach):
  """the supplied HE2 is HE1 after the exchange; the added H, named HE2, is
  left out"""
  out, desc, log = by_program(approach)(phe_with("HE2"))
  h = ring_h(out)
  assert sorted(h) == ["HE1"] and near(h["HE1"], OFF_AXIS), h
  assert reads(out)
  assert SUPPLIED not in log, log
  lines = [l for l in log.splitlines() if LEFT_OUT in l]
  assert len(lines) == 1 and "HE2 PHE A   1" in lines[0], log
  assert "HE1/HE2" in desc, desc
  assert SUPPLIED not in desc and t.CAUSE in desc, desc
  assert desc.count("PHE A 1: HE2 on CE2 (CE2 2.31 A") == 1, desc

def test_supplied_site_gets_the_other_name_add():
  supplied_site_gets_the_other_name("add")

def test_supplied_site_gets_the_other_name_place():
  supplied_site_gets_the_other_name("place")

def test_added_h_gets_the_supplied_name_add():
  added_h_gets_the_supplied_name("add")

def test_added_h_gets_the_supplied_name_place():
  added_h_gets_the_supplied_name("place")

def test_library_path_with_the_names_of_the_input():
  """place_and_optimize_hydrogens() gives the atoms the names of the input
  again: the supplied H keeps its name and stays, the added one goes"""
  out, unused, log = by_library(phe_with("HE1"))
  h = ring_h(out)
  assert sorted(h) == ["HE1", "HE2"], h
  assert near(h["HE1"], ON_AXIS) and near(h["HE2"], OFF_AXIS), h
  assert LEFT_OUT not in log, log
  lines = [l for l in log.splitlines() if SUPPLIED in l]
  assert len(lines) == 1 and "HE1 PHE A   1" in lines[0], log
  out, unused, log = by_library(phe_with("HE2"))
  h = ring_h(out)
  assert sorted(h) == ["HE2"] and near(h["HE2"], OFF_AXIS), h
  assert reads(out)
  assert SUPPLIED not in log, log
  lines = [l for l in log.splitlines() if LEFT_OUT in l]
  assert len(lines) == 1 and "HE1 PHE A   1" in lines[0], log

def supplied_after_placement(text, resseq, pairs, name):
  """place_hydrogens on the residue with the names of the pairs exchanged
  and one H of the input, the site that has the name in the model with
  proper names. What it exchanged, and the names and the distances to that
  site of the H that h_origins() calls supplied"""
  proper = t.hierarchy_of(t.reduce2_on(text, "approach=place")[0])
  site = [a for a in proper.atoms() if a.name.strip() == name
    and a.parent().parent().resseq_as_int() == resseq][0]
  other = dict(pairs + [(b, a) for a, b in pairs])[name]
  lines = swapped(text.splitlines(), resseq, pairs[:-1])
  last = max(i for i, l in enumerate(lines)
    if l.startswith("ATOM") and int(l[22:26]) == resseq)
  record = site.format_atom_record()
  lines.insert(last + 1, record[:12] + record[12:16].replace(name, other) +
    record[16:])
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=lines), log=null_out())
  placement = reduce_hydrogen.place_hydrogens(model=model,
    keep_existing_H=True)
  placement.run()
  origins = placement.h_origins()
  found = [(a.name.strip(), a.distance(site))
    for a in placement.get_model().get_hierarchy().atoms()
    if a.memory_id() in origins.supplied]
  exchanged = [p for r in placement.renamed_symmetric_atoms for p in r.pairs]
  return exchanged, found

def test_tyr_ring_h():
  """Tyr A 2 of 1l9g: the supplied site, named HD2 in the input, is HD1"""
  exchanged, found = supplied_after_placement(t.tyr_str, 2,
    [("CD1", "CD2"), ("CE1", "CE2"), ("HD1", "HD2")], "HD1")
  assert ("HD1", "HD2") in exchanged, exchanged
  assert len(found) == 1 and found[0][0] == "HD1" and found[0][1] < 0.1, found

def test_leu_methyl_h():
  """Leu A 2 of flfl: the supplied site, named HD21 in the input, is on
  the atom that is CD1 after the exchange"""
  exchanged, found = supplied_after_placement(t.flfl_str, 2,
    [("CD1", "CD2"), ("HD11", "HD21")], "HD11")
  assert ("HD11", "HD21") in exchanged, exchanged
  assert len(found) == 1 and found[0][0].startswith("HD1") \
    and found[0][1] < 0.3, found

if __name__ == "__main__":
  test_supplied_h_renamed_by_placement_add()
  test_supplied_h_renamed_by_placement_place()
  test_supplied_h_renamed_by_placement_library()
  test_added_h_with_the_supplied_name_add()
  test_added_h_with_the_supplied_name_place()
  test_added_h_with_the_supplied_name_library()
  test_supplied_h_renamed_after_the_optimizer()
  test_supplied_site_gets_the_other_name_add()
  test_supplied_site_gets_the_other_name_place()
  test_added_h_gets_the_supplied_name_add()
  test_added_h_gets_the_supplied_name_place()
  test_library_path_with_the_names_of_the_input()
  test_tyr_ring_h()
  test_leu_methyl_h()
  print("OK")
