"""reduce2: an added H within 0.5 A of its own symmetry mate is left out
(tst_reduce2_h_on_own_mate.py). Here: its parent is the atom it is bonded
to, also for a supplied H whose parent has a second symmetry copy in bond
range; the protonation text and the Optimizer's line say that it was left
out, with any chain ID and residue number.
"""
from mmtbx.programs import reduce2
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

NOTE = "HH left out after the optimization"

def test_optimizer_line_says_left_out():
  """Tyr A 2 of 1l9g: the score line of the rotator of HH says that HH was
  left out; the Movers of the description are still found"""
  out, desc = t.reduce2_on(t.tyr_str)
  assert "HH" not in t.h_names(out, 2)
  assert len([l for l in desc.splitlines()
    if l.startswith(" Added MoverSingleHydrogenRotator")
    and l.split()[4:9] == ["chain", "A", "TYR", "2", "HH"]]) == 1, desc
  lines = [l for l in desc.splitlines() if NOTE in l]
  assert len(lines) == 1, desc
  assert lines[0].split()[:7] == ["SingleHydrogenRotator", "at", "chain", "A",
    "TYR", "2", "HH"], lines[0]
  assert "final score:" in lines[0] and lines[0].rstrip().endswith(")")
  found = [(m.moverType, m.chain, m.resName, m.resId)
    for m in reduce2._FindMoversInOutputString(desc)]
  assert ("SingleHydrogenRotator", "A", "TYR", 2) in found, found
  assert len(found) == desc.count(" Added Mover"), (found, desc)

def test_optimizer_line_of_the_model():
  """two models, HH on its own mate only in the first: one note, in the
  report of that model"""
  def model(text, model_id):
    return "MODEL     %4d\n" % model_id + "\n".join(
      text.splitlines()[1:-1]) + "\nENDMDL\n"
  out, desc = t.reduce2_on(t.tyr_str.splitlines()[0] + "\n" +
    model(t.tyr_str, 4) + model(t.moved(t.tyr_str, 1.0), 7) + "END\n")
  assert desc.count("model 4 TYR A 2: HH on OH") == 1, desc
  assert desc.count(NOTE) == 1, desc
  assert desc.index("BEGIN REPORT: Model 0") < desc.index(NOTE) < \
    desc.index("BEGIN REPORT: Model 1"), desc

def test_optimizer_lines_without_such_an_h():
  out, desc = t.reduce2_on(t.moved(t.tyr_str, 1.0))
  assert "HH" in t.h_names(out, 2)
  assert "left out after" not in desc, desc

def one_note(text):
  out, desc = t.reduce2_on(text)
  assert "HH" not in [a.name.strip() for a in t.hierarchy_of(out).atoms()]
  assert desc.count("HH on OH (OH 1.90 A") == 1, desc
  lines = [l for l in desc.splitlines() if " HH Initial score:" in l]
  assert len(lines) == 1, desc
  assert lines[0].rstrip().endswith("deg . . (%s: within 0.5 A of its own "
    "symmetry mate)" % NOTE), lines[0]
  assert desc.count(NOTE) == 1, desc

def test_note_with_a_blank_chain_id():
  one_note(t.tyr_str.replace("TYR A   2 ", "TYR     2 "))

def test_note_with_residue_number_10000():
  """written A000 in the file, 10000 on the Optimizer's line"""
  one_note(t.tyr_str.replace("TYR A   2 ", "TYR AA000 "))

def test_note_with_a_conformer_letter():
  one_note(t.tyr_str.replace(" TYR A", "ATYR A"))

def test_note_with_an_insertion_code():
  one_note(t.tyr_str.replace("TYR A   2 ", "TYR A   2B"))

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
  test_optimizer_line_says_left_out()
  test_optimizer_line_of_the_model()
  test_optimizer_lines_without_such_an_h()
  test_note_with_a_blank_chain_id()
  test_note_with_residue_number_10000()
  test_note_with_a_conformer_letter()
  test_note_with_an_insertion_code()
  test_supplied_h_parent_with_two_copies_far()
  test_supplied_h_parent_with_two_copies_close()
  print("OK")
