"""reduce2: an added H within 0.5 A of its own symmetry mate is left out
(tst_reduce2_h_on_own_mate.py). Here: its parent is the atom it is bonded
to, also for a supplied H whose parent has a second symmetry copy in bond
range; the protonation text says that it was left out; the Optimizer's
lines are in the description as the Optimizer wrote them.
"""
from mmtbx.reduce import Optimizers
from mmtbx.regression import tst_reduce2_h_on_own_mate as t
from mmtbx.regression import tst_reduce2_h_on_own_mate_2 as u
from mmtbx.regression import tst_reduce2_protonation as p

# Val F 97 of 2jdi, conformer B alone; CG1 at occupancy 0, 0.40 A from the
# place of HG23, which is bonded to CG2
val_lines = """\
ATOM  38042  N   VAL F  97      30.657  25.479 120.188  1.00  8.74           N
ATOM  38043  C   VAL F  97      32.557  25.732 121.837  1.00 11.66           C
ATOM  38044  O   VAL F  97      33.788  25.847 121.954  1.00 10.85           O
ATOM  38058  CA  VAL F  97      31.834  26.274 120.593  1.00 10.38           C
ATOM  38059  CB  VAL F  97      31.468  27.777 120.783  1.00 11.07           C
ATOM  38060  CG1 VAL F  97      32.704  28.617 121.138  0.00 40.00           C
ATOM  38061  CG2 VAL F  97      32.293  28.780 120.747  1.00  2.00           C
""".splitlines()

def hg23_left_out(x, z, distance):
  out, desc = t.reduce2_on(t.on_axis(val_lines, x, z))
  t.assert_left_out(out, desc, 97, "HG23",
    ["H", "HA", "HB", "HG11", "HG12", "HG13", "HG21", "HG22"],
    "CG2", distance, 8)

def test_parent_is_the_bonded_atom():
  """CG1 is 0.79 A from its own mate, the bonded CG2 1.93 A"""
  hg23_left_out(32.96, 121.442, "1.93")

def test_nearest_atom_on_the_axis_is_not_the_parent():
  """CG1 is within 0.5 A of its own mate: no reason to keep HG23 of CG2"""
  hg23_left_out(32.83, 121.30, "1.54")

def protonation_line(resname, resseq, state, h, x, z, approach):
  """the cut of the protonation test with the requested H on the twofold"""
  lines = [l[:54] + "  1.00" + l[60:] for l in p.frag_str.splitlines()
    if l[17:20] == resname]
  out, desc, log = p.run("%s_%s" % (resname, approach), t.on_axis(lines, x, z),
    [("resseq %d" % resseq, state)],
    ["approach=" + approach, "include_symmetric_copies=False"])
  assert h not in p.h_names(out, resseq), p.h_names(out, resseq)
  t.reads_back(out)
  for text in (desc, log):
    found = [l for l in text.splitlines() if "(%s)" % state in l]
    assert len(found) == 1, text
    assert h + " not placed" in found[0], found[0]
    assert h + " added" not in found[0], found[0]

def test_his_state_says_not_placed():
  for approach in ("add", "place"):
    protonation_line("HIS", 56, "his_hd1", "HD1", 7.982, -2.357, approach)

def test_acid_state_says_not_placed():
  for approach in ("add", "place"):
    protonation_line("ASP", 99, "protonated", "HD2", 7.545, -2.364, approach)

def test_optimizer_lines_as_the_optimizer_wrote_them():
  """Tyr A 2 of 1l9g: HH is left out after the optimization. The description
  has the report of the Optimizer unchanged, with the score line of the
  rotator of HH, and lists HH under H atoms not placed"""
  infos = []
  get_info = Optimizers.Optimizer.getInfo
  def spy(self):
    infos.append(get_info(self))
    return infos[-1]
  Optimizers.Optimizer.getInfo = spy
  try:
    out, desc = t.reduce2_on(t.tyr_str)
  finally:
    Optimizers.Optimizer.getInfo = get_info
  assert "HH" not in t.h_names(out, 2)
  assert len(infos) == 1 and infos[0] in desc, desc
  lines = [l for l in infos[0].splitlines() if " HH Initial score:" in l]
  assert len(lines) == 1 and lines[0].split()[:7] == ["SingleHydrogenRotator",
    "at", "chain", "A", "TYR", "2", "HH"], lines
  assert "left out" not in infos[0], infos[0]
  assert "H atoms not placed: 1 H, 1 residue" in desc, desc
  assert desc.count("TYR A 2: HH on OH (OH 1.90 A") == 1, desc

def val_with_h(x, z):
  """Val F 97 (val_lines) with its H, HG23 within 0.5 A of its own mate:
  placed at occupancy 0.5, then all at 1 but CG1 and its H at 0"""
  half = t.reduce2_on(t.with_occupancy(t.on_axis(val_lines, x, z), 0.5))[0]
  def line(l):
    if not l.startswith("ATOM"): return l
    zero = l[12:16].strip() in ("CG1", "HG11", "HG12", "HG13")
    return l[:54] + ("  0.00" if zero else "  1.00") + l[60:]
  return "\n".join([line(l) for l in half.splitlines()] + [""])

def supplied_hg23_on_cg2(x, z, distance):
  """approach=optimize: HG23 stays and is named with CG2, the one atom its
  restraints bond it to (as x,y,z and as -x,y,-z), not with the nearer CG1"""
  out, desc, log = u.by_program("optimize")(val_with_h(x, z))
  assert "HG23" in t.h_names(out, 97)
  line = "VAL F 97: HG23 on CG2 (CG2 %s A from its own symmetry mate)" % (
    distance)
  assert desc.count(line) == 1, desc
  assert desc.count("HG23") == 1, desc
  lines = [l for l in log.splitlines() if u.SUPPLIED in l]
  assert len(lines) == 1 and "on CG2 (CG2 %s A" % distance in lines[0], log

def test_supplied_h_parent_with_two_copies_far():
  supplied_hg23_on_cg2(32.96, 121.442, "1.93")

def test_supplied_h_parent_with_two_copies_close():
  supplied_hg23_on_cg2(32.83, 121.30, "1.54")

if __name__ == "__main__":
  test_parent_is_the_bonded_atom()
  test_nearest_atom_on_the_axis_is_not_the_parent()
  test_his_state_says_not_placed()
  test_acid_state_says_not_placed()
  test_optimizer_lines_as_the_optimizer_wrote_them()
  test_supplied_h_parent_with_two_copies_far()
  test_supplied_h_parent_with_two_copies_close()
  print("OK")
