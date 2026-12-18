"""
Formal charges of residues by mmtbx.ligands.formal_charges: protonation
states, bounds of the searches, open valences, complete models, carbonyls,
metals and lone ions, chain ends, extra_sigma_bonds, fragments. Models
with conformers or H and D, the methods, given charges and multiplicities
and electrons.run are in tst_formal_charges_run, the residue template
rules in tst_formal_charges_templates.
"""
from libtbx import group_args
from mmtbx.chemical_components import get_cif_dictionary
from mmtbx.ligands import formal_charges
from mmtbx.ligands import formal_charges_templates
from mmtbx.regression.formal_charges_utils import get_model, model_with_h
from mmtbx.regression.formal_charges_utils import ccd_residue, charges, i_seq_of
from mmtbx.regression.formal_charges_utils import assert_sorry, pdb_ala_ala_ala
from mmtbx.regression.formal_charges_utils import pdb_cys_zn
from mmtbx.regression.formal_charges_utils import chemical_components_present

# Fe(III)-O-Fe(III)
pdb_oxo_bridge = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1 FE    FE A   1      10.000  10.000  10.000  1.00 20.00          FE3+
HETATM    2 FE    FE A   2      13.400  10.000  10.000  1.00 20.00          FE3+
HETATM    3  O     O A   3      11.700  11.000  10.000  1.00 20.00           O
"""


# 1,2-dimethylhydrazine as a user restraint file, and its two N with their
# H alone in a model
cif_dimethylhydrazine = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
ZZH ZZH dimethylhydrazine non-polymer 12 4 .

data_comp_ZZH
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.charge
ZZH C1  C CH3 0
ZZH N1  N NH1 0
ZZH N2  N NH1 0
ZZH C2  C CH3 0
ZZH HN1 H HNH1 0
ZZH HN2 H HNH1 0
ZZH H11 H HCH3 0
ZZH H12 H HCH3 0
ZZH H13 H HCH3 0
ZZH H21 H HCH3 0
ZZH H22 H HCH3 0
ZZH H23 H HCH3 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
ZZH C1 N1  single 1.47 0.02
ZZH N1 N2  single 1.45 0.02
ZZH N2 C2  single 1.47 0.02
ZZH N1 HN1 single 1.01 0.02
ZZH N2 HN2 single 1.01 0.02
ZZH C1 H11 single 1.09 0.02
ZZH C1 H12 single 1.09 0.02
ZZH C1 H13 single 1.09 0.02
ZZH C2 H21 single 1.09 0.02
ZZH C2 H22 single 1.09 0.02
ZZH C2 H23 single 1.09 0.02
"""


pdb_hydrazine_n = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N1  ZZH A   1      10.000  10.000  10.000  1.00 20.00           N
HETATM    2  N2  ZZH A   1      11.450  10.000  10.000  1.00 20.00           N
HETATM    3  HN1 ZZH A   1       9.670  10.940  10.000  1.00 20.00           H
HETATM    4  HN2 ZZH A   1      11.780  10.940  10.000  1.00 20.00           H
"""


# ALA-ALA-ALA cut at N (one H left), CA (no CB) and C (no OXT)
ala_ala_ala_cut = [("1", "H2"), ("1", "H3"), ("3", "OXT"), ("3", "HXT"),
                   ("2", "CB"), ("2", "HB1"), ("2", "HB2"), ("2", "HB3")]


def ala_ala_ala_without(names):
  """pdb_ala_ala_ala without the atoms [(resseq, name)]."""
  return "\n".join(l for l in pdb_ala_ala_ala.splitlines()
    if not (l.startswith("ATOM") and
            (l[22:26].strip(), l[12:16].strip()) in names)) + "\n"


def his_but_nd1_ce1():
  """The atoms of HIS other than ND1, CE1 and their H."""
  return [a.atom_id for a in get_cif_dictionary("HIS")["_chem_comp_atom"]
          if a.atom_id not in ("ND1", "CE1", "HD1", "HE1")]


def test_protonation_states():
  """CCD residues at ideal coordinates, some without H, have the charges
  of their closed shells (HIS, ARG, ASP, LYS, CYS, TYR, ASN, SER, TRP,
  AZM, water, OH, NO, CYN, CMO, perchlorate). A residue with no H stops,
  alone or next to a water with H."""
  for code, drop, total, charged in (
      ("HIS", (), 1, [("ND1", 1)]),
      ("HIS", ("HE2",), 0, []),
      ("HIS", ("HD1",), 0, []),
      ("HIS", ("HD1", "HE2"), -1, [("NE2", -1)]),
      ("HIS", ("HXT",), 0, [("ND1", 1), ("OXT", -1)]),
      ("ARG", ("HH11",), 0, []),
      ("ASP", ("HD2",), -1, [("OD2", -1)]),
      ("LYS", ("HZ3",), 0, []),
      ("CYS", ("HG",), -1, [("SG", -1)]),
      ("TYR", ("HH",), -1, [("OH", -1)]),
      ("ASN", ("HD21", "HD22"), -2, [("ND2", -2)]),
      ("SER", ("HG",), -1, [("OG", -1)]),
      ("TRP", ("HE1",), -1, [("NE1", -1)]),
      ("AZM", ("HN12",), -1, [("N1", -1)]),
      ("HOH", ("H2",), -1, [("O", -1)]),
      ("HOH", ("H1", "H2"), -2, [("O", -2)]),
      ("OH", ("HO",), -2, [("O", -2)]),
      ("NO", (), -1, [("N", -1)]),
      ("CYN", (), -1, [("C", -1)]),
      ("CMO", (), 0, [("C", -1), ("O", 1)]),
      ("LCP", (), -1, [("CL", 1), ("O1", -1), ("O4", -1)])):
    r = charges(get_model(ccd_residue(code, drop)))
    assert (r.total, r.charged) == (total, charged), \
      (code, drop, r.total, r.charged)
  model = get_model(ccd_residue("ASP", ("H", "H2", "HA", "HB2", "HB3", "HD2",
                                        "HXT")))
  assert_sorry(lambda: formal_charges.run(model), "ASP A 1: no H")
  water = ccd_residue("HOH").split("\n", 1)[1].replace(" A   1 ", " A   2 ")
  lys = [a.atom_id for a in get_cif_dictionary("LYS")["_chem_comp_atom"]
         if a.type_symbol == "H"]
  model = get_model(ccd_residue("LYS", lys) + water)
  assert_sorry(lambda: formal_charges.run(model), "LYS A 1: no H")


def test_resonance_bound():
  """A resonance enumeration past formal_charges_templates._resonance_steps
  leaves the template's charges, with the same total: HIS without HE2,
  with no step and with one step fewer than its enumeration takes."""
  from rdkit import Chem
  supplier = Chem.ResonanceMolSupplier
  limits = []
  class recording(supplier):
    def SetProgressCallback(self, callback):
      limits.append(callback)
      supplier.SetProgressCallback(self, callback)
  model = get_model(ccd_residue("HIS", ("HE2",)))
  steps = formal_charges_templates._resonance_steps
  Chem.ResonanceMolSupplier = recording
  try:
    charges(model)
    for bound in (0, limits[0].n - 1):
      formal_charges_templates._resonance_steps = bound
      r = charges(model)
      assert (r.total, r.charged) == (0, [("ND1", 1), ("NE2", -1)]), \
        (bound, r.total, r.charged)
  finally:
    Chem.ResonanceMolSupplier = supplier
    formal_charges_templates._resonance_steps = steps


def test_search_bound():
  """A template-free search past _unit_search_steps stops, naming its
  units (TYR without HH, one step); the consensus then takes the
  templates (-1)."""
  model = get_model(ccd_residue("TYR", ("HH",)))
  steps = formal_charges._unit_search_steps
  formal_charges._unit_search_steps = 1
  try:
    assert_sorry(lambda: formal_charges.run(model, method="template_free"),
                 "TYR A 1 CG", "search too large")
    assert charges(model).total == -1
  finally:
    formal_charges._unit_search_steps = steps


def test_open_valences():
  """By default an atom that lacks a bond its template has keeps its charge,
  the bond counted as one to an atom the model lacks and listed in
  open_valences: a C short of a bond (HIS CE1, CYS CB, PHE CD1 CE1, THR CB
  without CG2, its O without H -1; of THR without HB, HG1 and HG21 and SER
  without HA, HB2 and HG the C beside the C=O); an atom short of a neighbour
  other than H (HIS cut to ND1 and CE1, the S of MET without CE, the O of
  SER alone, the N of SAR without CN); an amine N short of an H once it is
  neutral (ALA N, PRO N, the N of LYS with one H); an N short of an H that
  leaves on polymerisation (DHA N) once it is neutral (PEA without HN2: the
  NH3+ an amine), not the O of an acid whose H the CCD has as leaving (3LR
  O1A, -1). The OXT of a peptide leaves also where the CCD does not say so
  (3FG without it: C), not that of another acid (ACT without either O is
  -1). Of two like atoms of a group the lost one is the one with less charge
  and H: ASP without either O is -1, ARG without either N +1, PO4 without
  any O -3; the NH of benzamidine without its NH2 stays as it is. RDKit gets
  an open valence as a bond (CYS CB). By the templates, the N of
  hydroxylamine with one H is -1."""
  his = his_but_nd1_ce1()
  for code, drop, total, charged, open_valences in (
      ("HIS", ("HE1", "HD1"), 0, [], [("CE1", 1)]),
      ("CYS", ("HB2", "HG"), -1, [("SG", -1)], [("CB", 1)]),
      ("PHE", ("HD1", "HE1"), 0, [], [("CD1", 1), ("CE1", 1)]),
      ("HIS", his, 1, [("ND1", 1)], [("CE1", 1), ("ND1", 1)]),
      ("THR", ("CG2", "HG21", "HG22", "HG23", "HG1"), -1, [("OG1", -1)],
       [("CB", 1)]),
      ("THR", ("HB", "HG1", "HG21"), 0, [], [("CG2", 1)]),
      ("SER", ("HA", "HB2", "HG"), 0, [], [("CA", 1)]),
      ("MET", ("CE", "HE1", "HE2", "HE3"), 0, [], [("SD", 1)]),
      ("SER", [a.atom_id for a in get_cif_dictionary("SER")["_chem_comp_atom"]
               if a.atom_id not in ("OG", "HG")], 0, [], [("OG", 1)]),
      ("ASP", ("HD2", "OD1"), -1, [("OD2", -1)], [("CG", 2)]),
      ("ASP", ("HD2", "OD2"), -1, [("OD1", -1)], [("CG", 2)]),
      ("ARG", ("NH1", "HH11", "HH12"), 1, [("NH2", 1)], [("CZ", 1)]),
      ("ARG", ("NH2", "HH21", "HH22"), 1, [("NH1", 1)], [("CZ", 1)]),
      ("PO4", ("O1",), -3, [("O2", -1), ("O3", -1), ("O4", -1)], [("P", 2)]),
      ("PO4", ("O4",), -3, [("O1", -1), ("O2", -1), ("O3", -1)], [("P", 2)]),
      ("BEN", ("N2", "HN21", "HN22"), 0, [], [("C", 1)]),
      ("DHA", ("H2",), 0, [], [("N", 1)]),
      ("PEA", ("HN2",), 0, [], []),
      ("3LR", ("HO1A",), -1, [("O1A", -1)], []),
      ("3FG", ("OXT", "HXT"), 0, [], [("C", 1)]),
      ("ACT", ("OXT",), -1, [("O", -1)], [("C", 2)]),
      ("ACT", ("O",), -1, [("OXT", -1)], [("C", 2)]),
      ("ALA", ("H2",), 0, [], [("N", 1)]),
      ("PRO", ("H",), 0, [], [("N", 1)]),
      ("SAR", ("CN", "HN1", "HN2", "HN3"), 0, [], [("N", 1)]),
      ("LYS", ("HZ2", "HZ3"), 0, [], [("NZ", 1)])):
    r = charges(get_model(ccd_residue(code, drop)))
    assert (r.total, r.charged, r.open_valences) == (total, charged,
      open_valences), (code, drop, r.total, r.charged, r.open_valences)
  check = formal_charges_templates._check_residue
  checked = []
  def record(atoms, bonds, changed):
    checked.extend(atoms)
    return check(atoms, bonds, changed)
  formal_charges_templates._check_residue = record
  try:
    charges(get_model(ccd_residue("CYS", ("HB2", "HG"))), method="templates")
  finally:
    formal_charges_templates._check_residue = check
  assert [a[2] for a in checked if a[0] == "CB"] == [2], checked
  r = charges(get_model(ccd_residue("HOA", ("HN1",))), method="templates")
  assert (r.total, r.charged, r.open_valences) == (-1, [("N", -1)], []), \
    (r.total, r.charged, r.open_valences)


def test_complete_model():
  """With model_is_complete=True a C short of a bond stops naming it (CYS
  CB, HIS cut to ND1 and CE1), and an N, S or O short of a bond is -1 (ALA
  N, PRO N, DHA N, LYS NZ with one H, SAR N without CN, MET SD without CE,
  the enolate O of THR without HB, HG1 and HG21 and of SER without HA,
  HB2 and HG). A lone P (PO4 without its O) has no closed shell and stops
  by the templates too (RDKit allows P5- any valence); by default it is P
  with five bonds open."""
  for code, drop, name in (("CYS", ("HB2", "HG"), "CB"),
                           ("HIS", his_but_nd1_ce1(), "CE1")):
    model = get_model(ccd_residue(code, drop))
    assert_sorry(lambda: formal_charges.run(model, model_is_complete=True),
                 f"{code} A 1", f"{name} lack(s) a bond")
  for code, drop, name in (("ALA", ("H2",), "N"), ("PRO", ("H",), "N"),
                           ("DHA", ("H2",), "N"),
                           ("LYS", ("HZ2", "HZ3"), "NZ"),
                           ("SAR", ("CN", "HN1", "HN2", "HN3"), "N"),
                           ("MET", ("CE", "HE1", "HE2", "HE3"), "SD"),
                           ("THR", ("HB", "HG1", "HG21"), "OG1"),
                           ("SER", ("HA", "HB2", "HG"), "OG")):
    r = charges(get_model(ccd_residue(code, drop)), model_is_complete=True)
    assert (r.total, r.charged, r.open_valences) == (-1, [(name, -1)], []), \
      (code, drop, r.total, r.charged, r.open_valences)
  lone_p = get_model(ccd_residue("PO4", ("O1", "O2", "O3", "O4")))
  for method in ("consensus", "templates"):
    assert_sorry(lambda: formal_charges.run(lone_p, method=method,
      model_is_complete=True), "PO4 A 1", "no closed shell")
  r = charges(lone_p)
  assert (r.total, r.charged, r.open_valences) == (0, [], [("P", 5)]), \
    (r.total, r.charged, r.open_valences)


def test_carbonyl():
  """A C and its O that both lack an H are a carbonyl, with
  model_is_complete=True too (SER without HB2 and HG)."""
  for complete in (False, True):
    r = charges(get_model(ccd_residue("SER", ("HB2", "HG"))),
                model_is_complete=complete)
    assert (r.total, r.charged, r.open_valences) == (0, [], []), \
      (complete, r.total, r.charged, r.open_valences)


def test_metals():
  """Metals take the charge column, specific_atom_charges or the default
  (Zn2+), and atoms bonded to them the charge of their covalent bonds:
  an O2- between two Fe3+, heme, SF4, FC6, the C4- of ICS, CYS, SER and
  HIS on Zn; an O in another MODEL is not bonded to the metal. The C the
  restraints bond to the Hg of MBO is C- by its atoms too. A metal
  without a charge stops (metals_without_charge); a given selection of no
  atom is skipped; -2 on a water O with H stops."""
  r = charges(get_model(pdb_oxo_bridge))
  assert (r.total, r.charged) == (4, [("FE", 3), ("FE", 3), ("O", -2)]), \
    (r.total, r.charged)
  r = charges(get_model(ccd_residue("HEM", ("H2A", "H2D"), {"FE": "3+"})))
  assert (r.total, r.charged) == (-1, [("FE", 3), ("NA", -1), ("NC", -1),
    ("O2A", -1), ("O2D", -1)]), (r.total, r.charged)
  r = charges(get_model(ccd_residue("SF4", charges={"FE1": "3+", "FE2": "3+",
    "FE3": "2+", "FE4": "2+"})))
  assert r.total == 2, r.total
  assert [q for n, q in r.charged if n.startswith("S")] == [-2] * 4, r.charged
  r = charges(get_model(ccd_residue("FC6", charges={"FE2": "2+"})))
  assert r.total == -4, r.total
  assert [q for n, q in r.charged if n.startswith("C")] == [-1] * 6, r.charged
  metals = dict((a.atom_id, "3+") for a in
                get_cif_dictionary("ICS")["_chem_comp_atom"]
                if a.type_symbol.upper() in ("FE", "MO"))
  r = charges(get_model(ccd_residue("ICS", charges=metals)))
  assert dict(r.charged)["CX"] == -4 and r.total == 2, (r.total, r.charged)
  r = charges(model_with_h(pdb_cys_zn))
  assert (r.total, r.charged) == (1, [("N", 1), ("OXT", -1), ("SG", -1),
    ("ZN", 2)]), (r.total, r.charged)
  text = ccd_residue("SER", ("HG",)) + (
    "HETATM   20 ZN    ZN A   2      -1.494  -1.353  -3.679  1.00 20.00"
    "          ZN\n")
  r = charges(get_model(text))
  assert (r.total, r.charged) == (1, [("OG", -1), ("ZN", 2)]), \
    (r.total, r.charged)
  zn = ["HETATM   30 ZN    ZN A   2    %s  1.00 20.00          ZN\n" % xyz
        for xyz in ("   2.257  -3.610   3.896", "   6.962  -0.044   2.591")]
  for metals in (zn[0], zn[1]):
    r = charges(get_model(ccd_residue("HIS", ("HD1", "HE2")) + metals))
    assert (r.total, r.charged) == (1, [("NE2", -1), ("ZN", 2)]), \
      (metals, r.total, r.charged)
  r = charges(get_model(ccd_residue("HIS", ("HD1", "HE2")) + zn[0] +
    zn[1].replace("   30", "   31").replace(" A   2 ", " A   3 ")))
  assert (r.total, r.charged) == (3, [("NE2", -1), ("ZN", 2), ("ZN", 2)]), \
    (r.total, r.charged)
  copper = get_model(ccd_residue("CU"))
  e = assert_sorry(lambda: formal_charges.run(copper), "CU", "charge")
  assert e.metals_without_charge == [
    copper.get_hierarchy().atoms()[0].id_str()], e.metals_without_charge
  given = [group_args(atom_selection="element CU", charge=2),
           group_args(atom_selection="element ZN", charge=2)]
  assert charges(copper, specific_atom_charges=given).total == 2
  water = get_model(ccd_residue("HOH"))
  assert_sorry(lambda: formal_charges.run(water, specific_atom_charges=[
    group_args(atom_selection="element O", charge=-2)]),
    "-2 in specific_atom_charges")
  zn, o = (
    "HETATM    1 ZN    ZN A   1       5.000   5.000   5.000  1.00 20.00"
    "          ZN\n",
    "HETATM    2  O   HOH A   2       7.100   5.000   5.000  1.00 20.00"
    "           O\n")
  for text, bound in ((zn + o, {1}),
      ("MODEL        1\n" + zn + "ENDMDL\nMODEL        2\n" + o + "ENDMDL\n",
       set())):
    context = formal_charges._model_context(get_model(text), None, None, None,
                                           False)
    assert context.metal_bound == bound, (text, context.metal_bound)
  r = charges(get_model(ccd_residue("MBO", charges={"HG": "2+"})),
              method="template_free")
  assert (r.total, dict(r.charged)["CE1"]) == (1, -1), (r.total, r.charged)


def test_lone_ions():
  """An As or Sb bonded to nothing (ARS, SB) is an ion like a metal: it
  stops without a charge (metals_without_charge) and takes the one of
  specific_atom_charges or, for Sb3+, of the charge column."""
  for code, name in (("ARS", "AS"), ("SB", "SB")):
    model = get_model(ccd_residue(code), stop_for_unknowns=False)
    e = assert_sorry(lambda: formal_charges.run(model), "has no charge")
    assert len(e.metals_without_charge) == 1, e.metals_without_charge
    r = charges(model, specific_atom_charges=[group_args(
      atom_selection=f"element {name}", charge=5)])
    assert (r.total, r.charged) == (5, [(name, 5)]), (r.total, r.charged)
  r = charges(get_model(ccd_residue("SB", charges={"SB": "3+"}),
                        stop_for_unknowns=False))
  assert (r.total, r.charged) == (3, [("SB", 3)]), (r.total, r.charged)


def test_chain_ends():
  """Chain ends of ALA-ALA-ALA: NH3+, COO-, N2- in an NH2 cap without H
  (bonded to another residue: no amine). The first N with one H is in
  open_valences, and -1 with model_is_complete=True; cut at CA and C too
  these are in open_valences as well, and stop with
  model_is_complete=True."""
  without = ala_ala_ala_without
  r = charges(get_model(pdb_ala_ala_ala))
  assert (r.total, r.charged) == (1, [("N", 1)]), (r.total, r.charged)
  model = get_model(without([("1", "H2"), ("1", "H3")]))
  r = charges(model)
  assert (r.total, r.charged, r.open_valences) == (0, [], [("N", 1)]), \
    (r.total, r.charged, r.open_valences)
  r = charges(model, model_is_complete=True)
  assert (r.total, r.charged, r.open_valences) == (-1, [("N", -1)], []), \
    (r.total, r.charged, r.open_valences)
  r = charges(get_model(without([("3", "HXT")])))
  assert (r.total, r.charged) == (0, [("N", 1), ("OXT", -1)]), r.charged
  model = get_model(without(ala_ala_ala_cut))
  r = charges(model)
  assert (r.total, r.charged, r.open_valences) == (0, [],
    [("C", 1), ("CA", 1), ("N", 1)]), (r.total, r.charged, r.open_valences)
  assert_sorry(lambda: formal_charges.run(model, model_is_complete=True),
               "ALA A 2: CA lack(s)", "ALA A 3: C lack(s)")
  lines = []
  for l in pdb_ala_ala_ala.splitlines():
    if l[12:16].strip() == "OXT":
      lines.append("HETATM   33  N   NH2 A   4" + l[26:76] + " N")
    elif l[12:16].strip() != "HXT":
      lines.append(l)
  r = charges(get_model("\n".join(lines) + "\n"))
  assert (r.total, r.charged) == (-1, [("N", -2), ("N", 1)]), \
    (r.total, r.charged)


def test_extra_sigma_bonds():
  """Cuts given in extra_sigma_bonds. ALA-ALA-ALA cut at N, CA and C is 0 with
  no valence open; an unknown i_seq or a negative number of bonds stops; the
  N of ALA without H, with a bond given, is -1 (an amide N, no open
  valence); ASP without OD2, the bond of CG given, keeps OD1 as its C=O (0);
  GLU cut to CD and one O, the bond of CD given, is -1 with either O (the
  given bond stands for CG), as are acetate cut to C and one O with the bond
  of C given (for CH3) and DT cut to P and OP1 or OP2 with two bonds of P
  given (for O5' and in place of OP3). A water without H is OH-, ASP
  CG-OD1-OD2 or OD2 alone (by a water with H) -1."""
  model = get_model(ala_ala_ala_without(ala_ala_ala_cut))
  extra = dict((i_seq_of(model, resseq, name), 1)
               for resseq, name in ((1, "N"), (2, "CA"), (3, "C")))
  r = charges(model, extra_sigma_bonds=extra)
  assert (r.total, r.charged, r.open_valences) == (0, [], []), \
    (r.total, r.charged, r.open_valences)
  assert_sorry(lambda: formal_charges.run(model,
    extra_sigma_bonds={100000: 1}), "extra_sigma_bonds", "100000")
  assert_sorry(lambda: formal_charges.run(model,
    extra_sigma_bonds={0: -1}), "extra_sigma_bonds", "-1")
  acid = get_model(ccd_residue("ASP", ("OD2", "HD2")))
  r = charges(acid, extra_sigma_bonds={i_seq_of(acid, 1, "CG"): 1})
  assert (r.total, r.charged, r.open_valences) == (0, [], []), \
    (r.total, r.charged, r.open_valences)
  glu = [a.atom_id for a in get_cif_dictionary("GLU")["_chem_comp_atom"]
         if a.atom_id not in ("CD", "OE1", "OE2")]
  for lost in ("OE1", "OE2"):
    model = get_model(ccd_residue("GLU", glu + [lost]))
    r = charges(model, extra_sigma_bonds={i_seq_of(model, 1, "CD"): 1})
    assert (r.total, r.open_valences) == (-1, [("CD", 2)]), \
      (lost, r.total, r.charged, r.open_valences)
  for lost in ("O", "OXT"):
    model = get_model(ccd_residue("ACT", ("CH3", "H1", "H2", "H3", lost)))
    r = charges(model, extra_sigma_bonds={i_seq_of(model, 1, "C"): 1})
    assert (r.total, r.open_valences) == (-1, [("C", 2)]), \
      (lost, r.total, r.charged, r.open_valences)
  for lost in ("OP1", "OP2"):
    drop = [a.atom_id for a in get_cif_dictionary("DT")["_chem_comp_atom"]
            if a.atom_id not in ("P", "OP1", "OP2") or a.atom_id == lost]
    model = get_model(ccd_residue("DT", drop))
    r = charges(model, extra_sigma_bonds={i_seq_of(model, 1, "P"): 2})
    assert (r.total, r.open_valences) == (-1, [("P", 2)]), \
      (lost, r.total, r.charged, r.open_valences)
  amide = get_model(ccd_residue("ALA", ("H", "H2")))
  r = charges(amide, extra_sigma_bonds={i_seq_of(amide, 1, "N"): 1})
  assert (r.total, r.charged, r.open_valences) == (-1, [("N", -1)], []), \
    (r.total, r.charged, r.open_valences)
  model = get_model(ccd_residue("HOH", ("H1", "H2")))
  r = charges(model, extra_sigma_bonds={i_seq_of(model, 1, "O"): 1})
  assert (r.total, r.charged) == (-1, [("O", -1)]), (r.total, r.charged)
  drop = [a.atom_id for a in get_cif_dictionary("ASP")["_chem_comp_atom"]
          if a.atom_id not in ("CG", "OD1", "OD2")]
  water = ccd_residue("HOH").split("\n", 1)[1].replace(" A   1 ", " A   2 ")
  model = get_model(ccd_residue("ASP", drop) + water)
  r = charges(model, extra_sigma_bonds={i_seq_of(model, 1, "CG"): 1})
  assert (r.total, r.charged) == (-1, [("OD2", -1)]), (r.total, r.charged)
  drop = [a.atom_id for a in get_cif_dictionary("ASP")["_chem_comp_atom"]
          if a.atom_id != "OD2"]
  model = get_model(ccd_residue("ASP", drop) + water)
  r = charges(model, extra_sigma_bonds={i_seq_of(model, 1, "OD2"): 1})
  assert (r.total, r.charged) == (-1, [("OD2", -1)]), (r.total, r.charged)


def test_fragments():
  """The two NH of 1,2-dimethylhydrazine without their C: 0 with both N in
  open_valences; with model_is_complete=True the templates give -2, the
  atoms 0 and the consensus stops. A TYR ring cut on either side, the
  cuts given, is 0, also beside an ALA whose CB lacks an H."""
  model = get_model(pdb_hydrazine_n, cif_dimethylhydrazine)
  r = charges(model)
  assert (r.total, r.charged, r.open_valences) == (0, [],
    [("N1", 1), ("N2", 1)]), (r.total, r.charged, r.open_valences)
  r = charges(model, method="templates", model_is_complete=True)
  assert (r.total, r.charged) == (-2, [("N1", -1), ("N2", -1)]), \
    (r.total, r.charged)
  assert charges(model, method="template_free").total == 0
  assert_sorry(lambda: formal_charges.run(model, model_is_complete=True),
    "ZZH A 1 N1 N2: -2 from residue templates, 0 from its atoms and bonds "
    "alone")
  for drop, cut in ((("CE2", "CZ", "OH", "HE2", "HH"), ("CD2", "CE1")),
                    (("CE1", "CZ", "OH", "HE1", "HH"), ("CD1", "CE2"))):
    model = get_model(ccd_residue("TYR", drop))
    r = charges(model, extra_sigma_bonds=dict((i_seq_of(model, 1, n), 1)
                                              for n in cut))
    assert (r.total, r.charged) == (0, []), (cut, r.total, r.charged)
  lines = ccd_residue("TYR", ("CE2", "CZ", "OH", "HE2", "HH")).splitlines()
  for l in ccd_residue("ALA", ("HB1",)).splitlines()[1:]:
    l = l.replace(" A   1 ", " B   2 ")
    lines.append(l[:30] + "%8.3f" % (float(l[30:38]) + 15) + l[38:])
  model = get_model("\n".join(lines) + "\n")
  r = charges(model, extra_sigma_bonds=dict((i_seq_of(model, 1, n), 1)
                                            for n in ("CD2", "CE1")))
  assert (r.total, r.charged, r.open_valences) == (0, [], [("CB", 1)]), \
    (r.total, r.charged, r.open_valences)

if __name__ == "__main__":
  if not chemical_components_present():
    print("chem_data/chemical_components missing, skipping")
  else:
    test_protonation_states()
    test_resonance_bound()
    test_search_bound()
    test_open_valences()
    test_complete_model()
    test_carbonyl()
    test_metals()
    test_lone_ions()
    test_chain_ends()
    test_extra_sigma_bonds()
    test_fragments()
    print("OK")
