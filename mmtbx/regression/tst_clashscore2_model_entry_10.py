import iotbx.cif
import iotbx.pdb
import mmtbx.model
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.regression import tst_clashscore2_unrestrained_residue as u
from mmtbx.validation import clashscore2

'''
clashscore2.clashscore2_of_model() with mmtbx.hydrogens.USE_OLD_REDUCE =
False on a residue without restraints in the library that has restraint
objects of the user for some of its atoms: which H is left out does not
depend on the order of the atoms. An H that the restraint objects bond is
scored, an H that they do not know is left out.
The H that is left out: tst_clashscore2_model_entry_7.py.
'''

# C1 to C5 with their four bonds, and C5-H51
cif = u.chain_of_five_cif("UNL")
for old, new in (("UNL C5 C CH3 0", "UNL H51 H HCH3 0"),
    ("UNL C4 C5 single 1.530 0.020", "UNL C5 H51 single 0.970 0.020")):
  assert cif.count(old) == 1
  cif = cif.replace(old, old + "\n" + new)
carbons = u.chain_of_five("UNL")
c5 = carbons.splitlines()[-1]

def atom_from(line, name, x, element):
  return (line[:12] + " %-3s" % name + line[16:30] + "%8.3f" % x + line[38:76]
    + " %s\n" % element)

h51 = atom_from(c5, "H51", 8.57, "H") # 0.97 A from C5, in the restraints
hx = atom_from(c5, "HX", 6.63, "H")   # 0.97 A from C5, not in them
c6 = atom_from(c5, "C6", 2.0, "C")    # not in them
# 2.0 A from H51: a clash that is counted only if H51 is scored
water = ("HETATM 9050  O   HOH W   1       8.570   5.000  12.000  1.00 15.00"
  "           O\n")

def conformer(lines, altloc):
  return "".join(l[:16] + altloc + l[17:54] + "  0.50" + l[60:] + "\n"
    for l in lines.splitlines())

def model_of(body):
  """the atoms in the order of body, with the restraint objects"""
  pdb_inp = iotbx.pdb.input(source_info=None,
    lines=(u.cryst1 + u.ala + body + water + "END\n").splitlines())
  return mmtbx.model.manager(
    model_input       = None,
    pdb_hierarchy     = pdb_inp.construct_hierarchy(sort_atoms=False),
    crystal_symmetry  = pdb_inp.crystal_symmetry(),
    restraint_objects = [("unl.cif", iotbx.cif.reader(
      input_string=cif).model())],
    stop_for_unknowns = False,
    log               = null_out())

def scored(body):
  """the model (held), the result and the (name, altloc) of the atoms of
  UNL that were scored"""
  model = model_of(body)
  names = [a.name.strip() for a in model.get_hierarchy().atoms()]
  result = clashscore2.clashscore2_of_model(model)
  assert [a.name.strip() for a in model.get_hierarchy().atoms()] == names
  atoms = sorted((a.name.strip(), ag.altloc.strip())
    for ag in result.hydrogenated_model.get_hierarchy().atom_groups()
    if ag.resname == "UNL" for a in ag.atoms())
  return model, result, atoms

def record(name, altloc=""):
  return dict(chain_id="Z", resseq="201", icode="", resname="UNL",
    altloc=altloc, name=name)

def same_result(one, two, label):
  assert approx_equal(one.get_clashscore(), two.get_clashscore(), eps=1.e-6,
    out=None), (label, one.get_clashscore(), two.get_clashscore())
  assert t.clash_list(one) == t.clash_list(two), label
  assert [c for c in t.clash_list(one) if "H51" in c[0] + c[1]], (label,
    t.clash_list(one))
  for name_1, name_2, overlap in t.clash_list(one):
    assert not ("H51" in name_1 + name_2 and " C5 " in name_1 + name_2), (
      label, name_1, name_2)

def test_order_of_the_atoms():
  """C6 and the bonded H51 in both orders: nothing is left out. H51 and HX
  in both orders: HX is left out, the score is that of the model without
  it. Two conformers: HX of one is left out, H51 stays in both"""
  names = [(n, "") for n in ("C1", "C2", "C3", "C4", "C5")]
  with t.flag_off() as spy:
    held = []
    for label, bodies, extra, left_out in (
        ("C6", (carbons + c6 + h51, carbons + h51 + c6),
          [("C6", ""), ("H51", "")], {}),
        ("HX", (carbons + h51, carbons + h51 + hx, carbons + hx + h51,
          hx + carbons + h51), [("H51", "")], {"": [record("HX")]})):
      results = []
      for i, body in enumerate(bodies):
        model, result, atoms = scored(body)
        held.append(model)
        assert atoms == sorted(names + extra), (label, i, atoms)
        expected = {} if (label, i) == ("HX", 0) else left_out
        assert result.hydrogens_left_out == expected, (label, i,
          result.hydrogens_left_out)
        results.append(result)
      for result in results[1:]:
        same_result(results[0], result, label)
    model, result, atoms = scored(carbons + conformer(hx + h51, "A")
      + conformer(h51, "B"))
    assert atoms == sorted(names + [("H51", "A"), ("H51", "B")]), atoms
    assert result.hydrogens_left_out == {"": [record("HX", "A")]}, (
      result.hydrogens_left_out)
  assert spy.calls == [], spy.calls

if __name__ == "__main__":
  if t.data_available():
    test_order_of_the_atoms()
    print("OK")
