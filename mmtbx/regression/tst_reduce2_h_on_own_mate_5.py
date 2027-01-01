"""reduce2: an added H within 0.5 A of its own symmetry mate is left out
(tst_reduce2_h_on_own_mate.py). Here: a supplied H whose name is written
left-justified is still of the input; a hydroxyl H at a nucleic-acid end
that was left out is not listed as added, also with MODEL records or a
segid; kept methyl H stay on their sites when processing exchanges the names
of the two methyl groups; with a neutron option that writes an H/D pair the
H is left out as well.
"""
import iotbx.pdb
from mmtbx.regression import tst_reduce2_h_on_own_mate as t
from mmtbx.regression import tst_reduce2_h_on_own_mate_2 as u
from mmtbx.regression import tst_reduce2_h_on_own_mate_4 as m

HH_KEPT = "TYR A 2: HH on OH (OH 1.90 A from its own symmetry mate)"

def tyr_with_hh():
  """Tyr A 2 of 1l9g with the H of approach=place"""
  text = t.reduce2_on(t.tyr_str, "approach=place")[0]
  assert text.count(" HH  TYR") == 1, text
  return text

def assert_hh_kept(out, desc, log):
  assert "HH" in t.h_names(out, 2), t.h_names(out, 2)
  assert u.LEFT_OUT not in log, log
  assert len([l for l in log.splitlines() if u.SUPPLIED in l]) == 1, log
  assert "H atoms not placed" not in desc, desc
  assert u.SUPPLIED in desc and desc.count(HH_KEPT) == 1, desc

def test_supplied_h_with_a_left_justified_name():
  """HH of the input, which the Optimizer turns onto its own mate: it
  stays and is named, with the name as written and as 'HH  '"""
  text = tyr_with_hh()
  for name in (" HH ", "HH  "):
    out, desc, log = u.by_program("add")(text.replace(" HH  TYR",
      name + " TYR"))
    assert_hh_kept(out, desc, log)

def test_supplied_h_in_mmcif():
  inp = iotbx.pdb.input(source_info=None, lines=tyr_with_hh().splitlines())
  cif = inp.construct_hierarchy().as_mmcif_string(
    crystal_symmetry=inp.crystal_symmetry())
  out, desc, log = t.reduce2_on(cif, "keep_existing_H=True", log=True,
    name="in.cif")
  assert_hh_kept(out, desc, log)

# a DC with both ends free; the twofold along y is 0.2 A from where HO3' is
# placed, O3' 1.00 A from it
dc_lines = """\
ATOM      1  O5'  DC A   1      19.545  18.136  17.917  1.00  3.07           O
ATOM      2  C5'  DC A   1      19.769  17.119  18.884  1.00  2.46           C
ATOM      3  C4'  DC A   1      18.610  16.148  19.001  1.00  2.19           C
ATOM      4  O4'  DC A   1      17.462  16.852  19.514  1.00  2.62           O
ATOM      5  C3'  DC A   1      18.161  15.506  17.674  1.00  2.26           C
ATOM      6  O3'  DC A   1      17.782  14.139  17.875  1.00  2.47           O
ATOM      7  C2'  DC A   1      16.906  16.282  17.315  1.00  2.41           C
ATOM      8  C1'  DC A   1      16.340  16.624  18.692  1.00  2.34           C
ATOM      9  N1   DC A   1      15.516  17.837  18.704  1.00  2.30           N
ATOM     10  C2   DC A   1      14.145  17.720  18.492  1.00  2.34           C
ATOM     11  O2   DC A   1      13.658  16.581  18.329  1.00  3.07           O
ATOM     12  N3   DC A   1      13.385  18.831  18.454  1.00  2.35           N
ATOM     13  C4   DC A   1      13.943  20.039  18.611  1.00  2.37           C
ATOM     14  N4   DC A   1      13.161  21.108  18.580  1.00  2.79           N
ATOM     15  C5   DC A   1      15.357  20.189  18.812  1.00  2.71           C
ATOM     16  C6   DC A   1      16.103  19.061  18.841  1.00  2.68           C
""".splitlines()

NA_ENDS = "Hydroxyl H added at free nucleic-acid ends"

def test_na_end_hydroxyl_h_listed_once():
  """HO3' is left out: it is under H atoms not placed and not among the
  hydroxyl H added at the ends, where HO5' stays"""
  out, desc = t.reduce2_on(t.on_axis(dc_lines, 16.806, 17.648),
    "approach=place")
  names = t.h_names(out, 1)
  assert "HO3'" not in names and "HO5'" in names, names
  assert "H atoms not placed: 1 H, 1 residue" in desc, desc
  assert desc.count("DC A 1: HO3' on O3' (O3' 2.00 A") == 1, desc
  assert desc.count("HO3'") == 1, desc
  lines = desc.splitlines()
  assert lines[lines.index([l for l in lines if l.startswith(NA_ENDS)][0])
    + 2].split()[0] == "HO5'", desc

def test_na_end_without_an_added_hydroxyl_h():
  """no title without an H under it"""
  out, desc = t.reduce2_on(t.on_axis(dc_lines[1:], 16.806, 17.648),
    "approach=place")
  assert "HO3'" not in t.h_names(out, 1)
  assert NA_ENDS not in desc and desc.count("HO3'") == 1, desc

METHYL_H = ["HD11", "HD12", "HD13", "HD21", "HD22", "HD23"]

def na_end_h(text):
  """approach=place: the hydroxyl H at the ends in each written MODEL, and
  the lines under the title of those added"""
  out, desc = t.reduce2_on(text, "approach=place")
  assert "\x00" not in desc
  written = [sorted(a.name.strip() for a in model.atoms()
    if a.name.strip() in ("HO3'", "HO5'"))
    for model in t.hierarchy_of(out).models()]
  added = desc.partition(NA_ENDS)[2].partition("\n\n")[0].splitlines()[2:]
  return written, [" ".join(l.split()) for l in added], desc

DC = t.on_axis(dc_lines, 16.806, 17.648)

def test_na_end_list_with_a_model_record():
  written, added, desc = na_end_h(t.AXIS_CELL + "\n" + m.block(DC, 4) +
    "END\n")
  assert written == [["HO5'"]], written
  assert added == ["model= 4 HO5' DC A 1"], added
  assert desc.count("HO3'") == 1, desc

def test_na_end_list_with_a_segid():
  text = "\n".join(l[:72] + "TEST" + l[76:] if l.startswith("ATOM") else l
    for l in DC.splitlines()) + "\n"
  written, added, desc = na_end_h(text)
  assert written == [["HO5'"]], written
  assert len(added) == 1 and added[0].startswith("HO5' DC A 1"), added
  assert desc.count("HO3'") == 1, desc

def test_na_end_list_of_two_models():
  """MODEL 4 as it is, MODEL 7 4 A along x: HO3' is left out in the first
  and listed as added in the second"""
  written, added, desc = na_end_h(t.AXIS_CELL + "\n" + m.block(DC, 4) +
    m.block(t.moved(DC, 4.0), 7) + "END\n")
  assert written == [["HO5'"], ["HO3'", "HO5'"]], written
  assert added == ["model= 4 HO5' DC A 1", "model= 7 HO3' DC A 1",
    "model= 7 HO5' DC A 1"], added
  assert desc.count("model 4 DC A 1: HO3' on O3'") == 1, desc
  assert desc.count("HO3' on O3'") == 1, desc

def methyl_sites(text):
  return dict((name, t.atom(text, 2, name).xyz) for name in METHYL_H)

def test_kept_methyl_h_stay_on_their_sites():
  """Leu A 2 of the peptide, away from the axis, with its H; CD1/CD2 and
  their H named the other way round in the input. Processing exchanges the
  names: every kept H is on its site, under the name the site has now.
  With approach=add as from the input with proper names: the Optimizer
  staggers one methyl group"""
  proper = t.reduce2_on(t.moved(t.flfl_str, 4.0), "approach=place")[0]
  exchanged = "\n".join(u.swapped(proper.splitlines(), 2, [("CD1", "CD2"),
    ("HD11", "HD21"), ("HD12", "HD22"), ("HD13", "HD23")]) + [""])
  assert exchanged != proper
  for approach in ("place", "add"):
    out, desc, log = u.by_program(approach)(exchanged)
    assert "own symmetry mate" not in desc, desc
    assert "CD1/CD2" in desc, desc
    expected = methyl_sites(proper if approach == "place"
      else u.by_program(approach)(proper)[0])
    found = methyl_sites(out)
    for name in METHYL_H:
      assert max(abs(a - b) for a, b in zip(expected[name], found[name])
        ) < 0.01, (approach, name, expected[name], found[name])
    for carbon in ("CD1", "CD2"):
      assert u.near(t.atom(out, 2, carbon).xyz,
        t.atom(proper, 2, carbon).xyz), carbon

def test_neutron_option_with_h_and_d():
  """neutron_option=hd_and_h writes an exchangeable H as H and D at half
  occupancy: HH of Tyr A 2 is left out all the same, listed once, and the
  file reads back"""
  out, desc = t.reduce2_on(t.tyr_str, "neutron_option=hd_and_h")
  names = t.h_names(out, 2)
  assert "H" in names and "D" in names, names
  assert "HH" not in names and "DH" not in names, names
  assert "H atoms not placed: 1 H, 1 residue" in desc, desc
  assert desc.count("HH on OH (OH 1.90 A from its own symmetry mate)"
    ) == 1, desc
  assert u.reads(out)

if __name__ == "__main__":
  test_supplied_h_with_a_left_justified_name()
  test_supplied_h_in_mmcif()
  test_na_end_hydroxyl_h_listed_once()
  test_na_end_without_an_added_hydroxyl_h()
  test_na_end_list_with_a_model_record()
  test_na_end_list_with_a_segid()
  test_na_end_list_of_two_models()
  test_kept_methyl_h_stay_on_their_sites()
  test_neutron_option_with_h_and_d()
  print("OK")
