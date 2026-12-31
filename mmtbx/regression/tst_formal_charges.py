"""
Formal charges of residues by mmtbx.ligands.formal_charges: protonation
states, bounds of the searches, bonds given for missing atoms, the model as
it is, carbonyls, metals and lone ions, chain ends, extra_sigma_bonds,
fragments. Models with altlocs or H and D, the methods and given charges and
multiplicities are in tst_formal_charges_run, the residue template rules in
tst_formal_charges_templates.
"""
import sys
from mmtbx.chemical_components import get_cif_dictionary
from mmtbx.hydrogens import capping
from mmtbx.ligands import formal_charges
from mmtbx.ligands import formal_charges_templates
from mmtbx.regression.formal_charges_utils import (
  assert_charges, assert_stops, ccd_residue, charges, checked_residues,
  chemical_components_present, get_model, given_charge, i_seq_of,
  model_with_h, pdb_ala_ala_ala, pdb_cys_zn, restraint_cif)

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
    assert_charges(get_model(ccd_residue(code, drop)), total, charged)
  model = get_model(ccd_residue("ASP", ("H", "H2", "HA", "HB2", "HB3", "HD2",
                                        "HXT")))
  assert_stops(model, "ASP A 1: no H")
  water = ccd_residue("HOH").split("\n", 1)[1].replace(" A   1 ", " A   2 ")
  lys = [a.atom_id for a in get_cif_dictionary("LYS")["_chem_comp_atom"]
         if a.type_symbol == "H"]
  model = get_model(ccd_residue("LYS", lys) + water)
  assert_stops(model, "LYS A 1: no H")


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
      assert_charges(model, 0, [("ND1", 1), ("NE2", -1)])
  finally:
    Chem.ResonanceMolSupplier = supplier
    formal_charges_templates._resonance_steps = steps


def test_no_resonance_form():
  """RDKit has no resonance form for a diazo group (C=N+=N-): azaserine
  (AZS) without its acid H keeps the charges of its template, -1."""
  model = get_model(ccd_residue("AZS", ("HO",)), stop_for_unknowns=False)
  assert_charges(model, -1, [("NJ", 1), ("NK", -1), ("O", -1)])


def test_search_bound():
  """A template-free search past _unit_search_steps stops, naming its
  units (TYR without HH, one step); the consensus then takes the
  templates (-1). The search leaves out structures with more charges than
  the best one (FMN without H6, +1, in fewer than 600 steps) and ends at an
  uncharged one (adenine in fewer than 20). A unit deeper than Python's
  recursion limit (a polyene of 1500 C at a limit of 1000) has no result
  either."""
  model = get_model(ccd_residue("TYR", ("HH",)))
  steps = formal_charges._unit_search_steps
  formal_charges._unit_search_steps = 1
  try:
    assert_stops(model, "TYR A 1 CG", "search too large",
      method="template_free")
    assert charges(model).total == -1
    for code, drop, bound, total in (("FMN", ("H6",), 600, 1),
                                     ("ADE", (), 20, 0)):
      formal_charges._unit_search_steps = bound
      assert_charges(get_model(ccd_residue(code, drop),
        stop_for_unknowns=False), total, method="template_free")
  finally:
    formal_charges._unit_search_steps = steps
  n = 1500
  limit = sys.getrecursionlimit()
  sys.setrecursionlimit(1000)
  try:
    found = formal_charges.closed_shells(("C",) * n,
      (2,) + (1,) * (n - 2) + (2,), tuple((k, k + 1) for k in range(n - 1)),
      (False,) * n, (None,) * n, (0,) * n)
  finally:
    sys.setrecursionlimit(limit)
  assert found is None, found


def test_bonds_that_stay_single():
  """closed_shells puts no pi bond on a bond given as single: propene, whose
  C=C is the bond the search comes to from its higher atom, has no closed
  shell with it."""
  propene = (("C",) * 3, (3, 2, 1), ((0, 2), (1, 2)), (False,) * 3,
             (None,) * 3, (0,) * 3)
  found = formal_charges.closed_shells(*propene)
  assert found[0][2] == {(0, 2): 0, (1, 2): 1}, found
  found = formal_charges.closed_shells(*propene, single=((1, 2),))
  assert not found, found


def test_bonds_from_capping():
  """With capping's bonds for its dangling atoms as extra_sigma_bonds, a
  truncated residue, which stops as it is, has the charge of the capped one:
  ALA without OXT, ASP without HD2 and OD2, ARG without NH2 and LYS cut
  after CD are 0. Capping has no bond for an H that an N lacks: ALA without
  H2 is -1."""
  for code, drop, total in (
      ("ALA", ("OXT", "HXT"), 0), ("ASP", ("HD2", "OD2"), 0),
      ("ARG", ("NH2", "HH21", "HH22"), 0),
      ("LYS", ("CE", "NZ", "HE2", "HE3", "HZ1", "HZ2", "HZ3"), 0),
      ("ALA", ("H2",), -1)):
    model = get_model(ccd_residue(code, drop))
    if total == 0:
      assert_stops(model, "lack(s) a bond")
    assert_charges(model, total, extra_sigma_bonds=capping.extra_sigma_bonds(
      capping.find_dangling_atoms(model)))


def test_bonds_for_missing_atoms():
  """A bond to an atom the model lacks, given in extra_sigma_bonds, takes the
  place of an H or a neighbour: of a C (CYS without HB2; RDKit gets it as an
  H), of two C of a ring (PHE), of a C, S or N short of a neighbour (the ND1
  and CE1 of HIS alone, THR without CG2, MET without CE, ARG cut after NE,
  TRP without CD1, HIS without CD2), of the P of a phosphonate (PHS) or
  phosphinate (HP4) short of an H. An atom without such a bond is charged
  for the H it lacks (CYS SG, THR OG1); with the bond of CG2 given THR
  without HB, HG1 and HG21 is a ketone."""
  for code, drop, bonds, total, charged in (
      ("CYS", ("HB2", "HG"), {"CB": 1}, -1, [("SG", -1)]),
      ("PHE", ("HD1", "HE1"), {"CD1": 1, "CE1": 1}, 0, []),
      ("HIS", his_but_nd1_ce1(), {"CE1": 1, "ND1": 1}, 1, [("ND1", 1)]),
      ("THR", ("CG2", "HG21", "HG22", "HG23", "HG1"), {"CB": 1}, -1,
       [("OG1", -1)]),
      ("THR", ("HB", "HG1", "HG21"), {"CG2": 1}, 0, []),
      ("MET", ("CE", "HE1", "HE2", "HE3"), {"SD": 1}, 0, []),
      ("ARG", ("CZ", "NH1", "NH2", "HE", "HH11", "HH12", "HH21", "HH22"),
       {"NE": 2}, 0, []),
      ("TRP", ("CD1", "HD1", "HE1"), {"CG": 2, "NE1": 2}, 0, []),
      ("HIS", ("CD2", "HD2", "HE2"), {"CG": 2, "NE2": 1}, 0, []),
      ("PHS", ("HP1",), {"P": 1}, 0, []),
      ("HP4", ("H4",), {"P1": 1}, -1, [("O1", -1)])):
    model = get_model(ccd_residue(code, drop), stop_for_unknowns=False)
    extra = dict((i_seq_of(model, 1, name), n) for name, n in bonds.items())
    assert_charges(model, total, charged, extra_sigma_bonds=extra)
  cys = get_model(ccd_residue("CYS", ("HB2", "HG")))
  atoms, bonds = checked_residues(cys, method="templates",
    extra_sigma_bonds={i_seq_of(cys, 1, "CB"): 1})[0]
  assert [a[2] for a in atoms if a[0] == "CB"] == [2], atoms


def test_lost_like_atoms():
  """Of two like atoms of a group the lost one is the one with less charge and
  H: by the templates QFT (a nitro group) without one of its O, whichever, is
  -2, its other O an O- on an N-, and nitrate without one of its O -3, where
  their atoms alone give 0 and -1: both stop. A bond given stands for one lost
  atom only: nitrate without two O and with one bond of N is -2. ASP without
  one of its O, HD2 and HB2 stops for CG alone, which takes one of the two
  bonds it lacks from CB. Like N change roles only with as many H: the
  amidinium HVB without one of its N and an H of C2 keeps a C3=N and stops for
  C2 and C3, as does the amidine 273 without its NH2 and the H of C5 (for C5
  and C6). The OXT of a peptide leaves, also where the CCD does not say so,
  and its O stays a C=O: 3FG without OXT and HA stops for C and CA, which do
  not become C=C, and is 0 with their bonds given."""
  for code, names, total in (("QFT", ("O1", "O2"), -2),
                             ("NO3", ("O1", "O2", "O3"), -3)):
    for lost in names:
      model = get_model(ccd_residue(code, (lost,)), stop_for_unknowns=False)
      charged = [("N", -1)] + [(n, -1) for n in names if n != lost]
      assert_charges(model, total, charged, method="templates")
      assert_stops(model, f"{total} from residue templates")
  for lost in (("O1", "O2"), ("O1", "O3"), ("O2", "O3")):
    model = get_model(ccd_residue("NO3", lost), stop_for_unknowns=False)
    assert_charges(model, -2, method="templates",
      extra_sigma_bonds={i_seq_of(model, 1, "N"): 1})
  for code, drop, names in (
      ("ASP", ("OD1", "HD2", "HB2"), "CG"),
      ("ASP", ("OD2", "HD2", "HB2"), "CG"),
      ("HVB", ("N4", "H6", "H7", "H11"), "C2 C3"),
      ("HVB", ("N5", "H13", "H14", "H11"), "C2 C3"),
      ("273", ("N7", "H71", "H72", "H5"), "C5 C6"),
      ("3FG", ("OXT", "HXT", "HA"), "C CA")):
    model = get_model(ccd_residue(code, drop), stop_for_unknowns=False)
    assert_stops(model, f"{code} A 1: {names} lack(s) a bond")
  assert_charges(model, 0, [], extra_sigma_bonds={i_seq_of(model, 1, "C"): 1,
    i_seq_of(model, 1, "CA"): 1})


def test_valence_charge():
  """The charge of a valence: four bonds are B- and N+ (also on a metal), one
  is O-, three of a Si an anion; three of a C none fits, nor no bond of an N
  but on a metal (N3-). No valence fits a charge of the atomic number (O at
  +8)."""
  for element, valence, metal_bound, charge in (
      ("B", 4, False, -1), ("N", 4, False, 1), ("N", 4, True, 1),
      ("O", 1, False, -1), ("SI", 3, False, -1), ("C", 4, False, 0),
      ("C", 3, False, None), ("N", 0, False, None), ("N", 0, True, -3)):
    found = formal_charges.valence_charge(element, valence, metal_bound)
    assert found == charge, (element, valence, metal_bound, found)
  found = [formal_charges.valences("O", q) for q in (7, 8)]
  assert found == [[1], []], found


def test_model_as_it_is():
  """The model is taken as it is: a C short of a bond stops, as do the P of
  phosphonate without its H and the Cl+ of perchlorate without an O. A C= is
  not paired with a C that lacks an H (ACE without H and H1 stops for both),
  nor a C that lacks a neighbour with its O that lacks an H (THR without CG2
  and HG1), nor an O that lacks a C with a C that lacks an H (the ester UR9),
  and a C pairs with one C only (LYS without HB2, both HG and HD2 stops for CB
  and CG). An N, S or O short of a bond is -1 (the enolate O of THR without
  HB, HG1 and HG21 and of SER without HA, HB2 and HG). Glycerol without HO1,
  H11, H2, H31 and HO3 has two pairings that tie: four copies in one model
  have the same O charged, and no matching takes more than the five atoms of
  one.
  Choline without a CH3 on its N+ is 0, as are UJI (four O on an Sb+) without
  an O, and LLP without an H on C2' and C5', on two sides of its ring."""
  for code, drop, names in (
      ("CYS", ("HB2", "HG"), "CB"), ("HIS", his_but_nd1_ce1(), "CE1"),
      ("PHS", ("HP1",), "P"), ("LCP", ("O4",), "CL"),
      ("ACE", ("H", "H1"), "C CH3"),
      ("THR", ("CG2", "HG21", "HG22", "HG23", "HG1"), "CB"),
      ("UR9", ("C1", "H6"), "C C2"),
      ("LYS", ("HB2", "HG2", "HG3", "HD2"), "CB CG")):
    model = get_model(ccd_residue(code, drop), stop_for_unknowns=False)
    assert_stops(model, f"{code} A 1: {names} lack(s) a bond")
  for code, drop, name in (("ALA", ("H2",), "N"), ("PRO", ("H",), "N"),
                           ("DHA", ("H2",), "N"),
                           ("LYS", ("HZ2", "HZ3"), "NZ"),
                           ("SAR", ("CN", "HN1", "HN2", "HN3"), "N"),
                           ("MET", ("CE", "HE1", "HE2", "HE3"), "SD"),
                           ("THR", ("HB", "HG1", "HG21"), "OG1"),
                           ("SER", ("HA", "HB2", "HG"), "OG")):
    assert_charges(get_model(ccd_residue(code, drop), stop_for_unknowns=False),
      -1, [(name, -1)])
  gol = ccd_residue("GOL", ("HO1", "H11", "H2", "H31", "HO3")).splitlines()
  lines = [gol[0]]
  for k in range(4):
    for l in gol[1:]:
      l = l.replace(" A   1 ", f" A{k + 1:4d} ")
      lines.append(f"{l[:30]}{float(l[30:38]) + 15 * k:8.3f}{l[38:]}")
  model = get_model("\n".join(lines) + "\n", stop_for_unknowns=False)
  import networkx
  matching = networkx.max_weight_matching
  sizes = []
  def record(g, **kwargs):
    sizes.append(len(g))
    return matching(g, **kwargs)
  networkx.max_weight_matching = record
  try:
    r = assert_charges(model, -4)
  finally:
    networkx.max_weight_matching = matching
  assert len(r.charged) == 4 and len(set(r.charged)) == 1, r.charged
  assert sizes and max(sizes) == 5, sizes
  for code, drop in (("CHT", ("C6", "H61", "H62", "H63")),
                     ("UJI", ("O01", "H1")),
                     ("LLP", ("H2'2", "H5'2"))):
    assert_charges(get_model(ccd_residue(code, drop), stop_for_unknowns=False),
      0, [])


def test_lone_phosphate_p():
  """A lone P (PO4 without its O) stops for its bonds, and with P given 0, by
  the templates for want of a closed shell (RDKit allows P5- any valence);
  with its five bonds given it is 0."""
  lone_p = get_model(ccd_residue("PO4", ("O1", "O2", "O3", "O4")))
  for method in ("consensus", "templates"):
    assert_stops(lone_p, "PO4 A 1", "P lack(s) a bond", method=method)
  assert_stops(lone_p, "PO4 A 1", "no closed shell", method="templates",
    specific_atom_charges=given_charge("name P", 0))
  assert_charges(lone_p, 0, [], extra_sigma_bonds={0: 5})


def test_carbonyl():
  """A C and its O that both lack an H are a carbonyl (SER without HB2 and
  HG), also a C that is C=C with a C that lacks an H too (THR without CG2,
  HB, HG1 and HA: a ketene, 0)."""
  assert_charges(get_model(ccd_residue("SER", ("HB2", "HG"))), 0, [])
  assert_charges(get_model(ccd_residue("THR", ("CG2", "HG21", "HG22", "HG23",
    "HB", "HG1", "HA"))), 0, [])


def test_metals():
  """Atoms bonded to a metal take the charge of their covalent bonds: an O2-
  between two Fe3+, the N- of heme, the S2- of SF4, the C- of FC6, the C4-
  of ICS, the C- the restraints bond to the Hg of MBO (by its atoms); the
  S2- of an FeS cluster without its other S; OH- on Mn3+."""
  assert_charges(get_model(pdb_oxo_bridge), 4,
    [("FE", 3), ("FE", 3), ("O", -2)])
  assert_charges(get_model(ccd_residue("HEM", ("H2A", "H2D"), {"FE": "3+"})),
    -1, [("FE", 3), ("NA", -1), ("NC", -1), ("O2A", -1), ("O2D", -1)])
  r = assert_charges(get_model(ccd_residue("SF4", charges={"FE1": "3+", "FE2":
    "3+", "FE3": "2+", "FE4": "2+"})), 2)
  assert [q for n, q in r.charged if n.startswith("S")] == [-2] * 4, r.charged
  r = assert_charges(get_model(ccd_residue("FC6", charges={"FE2": "2+"})), -4)
  assert [q for n, q in r.charged if n.startswith("C")] == [-1] * 6, r.charged
  assert_charges(get_model(ccd_residue("FES", ("S2",), {"FE1": "2+",
    "FE2": "3+"})), 3, [("FE1", 2), ("FE2", 3), ("S1", -2)])
  kinds = {frozenset(("MN", "O1")): "deloc", frozenset(("O1", "H2")): "deloc"}
  assert_charges(get_model(ccd_residue("MH2", charges={"MN": "3+"}).replace(
    " MH2 ", " LIG "), restraint_cif("MH2", "LIG", kinds),
    stop_for_unknowns=False), 2, [("MN", 3), ("O1", -1)])
  metals = dict((a.atom_id, "3+") for a in
                get_cif_dictionary("ICS")["_chem_comp_atom"]
                if a.type_symbol.upper() in ("FE", "MO"))
  r = charges(get_model(ccd_residue("ICS", charges=metals)))
  assert dict(r.charged)["CX"] == -4 and r.total == 2, (r.total, r.charged)
  r = charges(get_model(ccd_residue("MBO", charges={"HG": "2+"})),
              method="template_free")
  assert (r.total, dict(r.charged)["CE1"]) == (1, -1), (r.total, r.charged)


def test_atoms_on_zn():
  """CYS, SER and HIS on Zn2+ (the default charge) are anions, HIS also
  between two, as is NH2 (DAZ); a water O beside a Zn is bonded to it."""
  assert_charges(model_with_h(pdb_cys_zn), 1,
    [("N", 1), ("OXT", -1), ("SG", -1), ("ZN", 2)])
  text = ccd_residue("SER", ("HG",)) + (
    "HETATM   20 ZN    ZN A   2      -1.494  -1.353  -3.679  1.00 20.00"
    "          ZN\n")
  assert_charges(get_model(text), 1, [("OG", -1), ("ZN", 2)])
  zn = ["HETATM   30 ZN    ZN A   2    %s  1.00 20.00          ZN\n" % xyz
        for xyz in ("   2.257  -3.610   3.896", "   6.962  -0.044   2.591")]
  for metals in (zn[0], zn[1]):
    assert_charges(get_model(ccd_residue("HIS", ("HD1", "HE2")) + metals), 1,
      [("NE2", -1), ("ZN", 2)])
  two = zn[0] + zn[1].replace("   30", "   31").replace(" A   2 ", " A   3 ")
  assert_charges(get_model(ccd_residue("HIS", ("HD1", "HE2")) + two), 3,
    [("NE2", -1), ("ZN", 2), ("ZN", 2)])
  daz = get_model(ccd_residue("DAZ"), stop_for_unknowns=False)
  assert_charges(daz, 0, [("N1", -1), ("N2", -1), ("ZN", 2)])
  zn, o = (
    "HETATM    1 ZN    ZN A   1       5.000   5.000   5.000  1.00 20.00"
    "          ZN\n",
    "HETATM    2  O   HOH A   2       7.100   5.000   5.000  1.00 20.00"
    "           O\n")
  context = formal_charges._model_context(get_model(zn + o), None, None, None)
  assert context.metal_bound == {1}, context.metal_bound


def test_metal_charges():
  """Metals of one common oxidation state have its charge. Another stops
  (metals_without_charge) unless it is given one, by each method; an entry
  that selects no atom is skipped. A given charge goes before the charge
  column (Fe with 3+ in the column, given 2). -2 on a water O with H
  stops."""
  expected = {"LI": 1, "NA": 1, "K": 1, "RB": 1, "CS": 1, "BE": 2, "MG": 2,
              "CA": 2, "SR": 2, "BA": 2, "ZN": 2, "CD": 2, "AL": 3}
  text = "CRYST1   99.000   99.000   99.000  90.00  90.00  90.00 P 1\n"
  for k, e in enumerate(expected):
    text += (f"HETATM{k + 1:5d} {e:>2s}   {e:>3s} A{k + 1:4d}    "
             f"{7. * k:8.3f}  10.000  10.000  1.00 20.00          {e:>2s}\n")
  model = get_model(text, stop_for_unknowns=False)
  found = formal_charges.run(model).atom_charges
  assert dict((a.element.strip(), found.get(a.i_seq))
              for a in model.get_hierarchy().atoms()) == expected, found
  copper = get_model(ccd_residue("CU"))
  e = assert_stops(copper, "CU", "charge")
  assert e.metals_without_charge == [
    copper.get_hierarchy().atoms()[0].id_str()], e.metals_without_charge
  given = given_charge("element CU", 2) + given_charge("element ZN", 2)
  for method in formal_charges.methods:
    assert_charges(copper, 2, specific_atom_charges=given, method=method)
  iron = get_model(ccd_residue("FE", charges={"FE": "3+"}),
                   stop_for_unknowns=False)
  assert_charges(iron, 3, [("FE", 3)])
  assert_charges(iron, 2, [("FE", 2)],
    specific_atom_charges=given_charge("element FE", 2))
  water = get_model(ccd_residue("HOH"))
  assert_stops(water, "-2 in specific_atom_charges",
    specific_atom_charges=given_charge("element O", -2))


def test_lone_ions():
  """An As or Sb bonded to nothing (ARS, SB) is an ion like a metal: it
  stops without a charge (metals_without_charge) and takes the one of
  specific_atom_charges or, for Sb3+, of the charge column."""
  for code, name in (("ARS", "AS"), ("SB", "SB")):
    model = get_model(ccd_residue(code), stop_for_unknowns=False)
    e = assert_stops(model, "has no charge")
    assert len(e.metals_without_charge) == 1, e.metals_without_charge
    assert_charges(model, 5, [(name, 5)],
      specific_atom_charges=given_charge(f"element {name}", 5))
  assert_charges(get_model(ccd_residue("SB", charges={"SB": "3+"}),
    stop_for_unknowns=False), 3, [("SB", 3)])


def test_chain_ends():
  """Chain ends of ALA-ALA-ALA: NH3+, COO-, N2- in an NH2 cap without H
  (bonded to another residue). The N of residue 2 without H is N-, the first N
  with one H -1; cut at CA and C too, the model stops for these."""
  without = ala_ala_ala_without
  assert_charges(get_model(pdb_ala_ala_ala), 1, [("N", 1)])
  model = get_model(without([("1", "H2"), ("1", "H3")]))
  assert_charges(model, -1, [("N", -1)])
  assert_charges(get_model(without([("2", "H")])), 0, [("N", -1), ("N", 1)])
  assert_charges(get_model(without([("3", "HXT")])), 0, [("N", 1), ("OXT",
    -1)])
  model = get_model(without(ala_ala_ala_cut))
  assert_stops(model, "ALA A 2: CA lack(s)", "ALA A 3: C lack(s)")
  lines = []
  for l in pdb_ala_ala_ala.splitlines():
    if l[12:16].strip() == "OXT":
      lines.append("HETATM   33  N   NH2 A   4" + l[26:76] + " N")
    elif l[12:16].strip() != "HXT":
      lines.append(l)
  assert_charges(get_model("\n".join(lines) + "\n"), -1, [("N", -2), ("N", 1)])


def test_extra_sigma_bonds():
  """Bonds given in extra_sigma_bonds. ALA-ALA-ALA cut at N, CA and C is 0; an
  unknown i_seq or a negative number of bonds stops, 0 bonds change nothing;
  the N of ALA without H, with a bond given, is -1 (an amide N). A water
  without H is OH-, the O of ethanol without its other atoms O-, ASP
  CG-OD1-OD2 or OD2 alone (by a water with H) -1."""
  model = get_model(ala_ala_ala_without(ala_ala_ala_cut))
  extra = dict((i_seq_of(model, resseq, name), 1)
               for resseq, name in ((1, "N"), (2, "CA"), (3, "C")))
  assert_charges(model, 0, [], extra_sigma_bonds=extra)
  assert_stops(model, "extra_sigma_bonds", "100000", extra_sigma_bonds={100000:
    1})
  assert_stops(model, "extra_sigma_bonds", "-1", extra_sigma_bonds={0: -1})
  assert_charges(get_model(pdb_ala_ala_ala), 1, extra_sigma_bonds={0: 0})
  amide = get_model(ccd_residue("ALA", ("H", "H2")))
  assert_charges(amide, -1, [("N", -1)], extra_sigma_bonds={i_seq_of(amide,
    1, "N"): 1})
  model = get_model(ccd_residue("HOH", ("H1", "H2")))
  assert_charges(model, -1, [("O", -1)], extra_sigma_bonds={i_seq_of(model, 1,
    "O"): 1})
  drop = [a.atom_id for a in get_cif_dictionary("EOH")["_chem_comp_atom"]
          if a.atom_id != "O"]
  model = get_model(ccd_residue("EOH", drop), stop_for_unknowns=False)
  assert_charges(model, -1, [("O", -1)], extra_sigma_bonds={i_seq_of(model,
    1, "O"): 1})
  drop = [a.atom_id for a in get_cif_dictionary("ASP")["_chem_comp_atom"]
          if a.atom_id not in ("CG", "OD1", "OD2")]
  water = ccd_residue("HOH").split("\n", 1)[1].replace(" A   1 ", " A   2 ")
  model = get_model(ccd_residue("ASP", drop) + water)
  assert_charges(model, -1, [("OD2", -1)], extra_sigma_bonds={i_seq_of(model,
    1, "CG"): 1})
  drop = [a.atom_id for a in get_cif_dictionary("ASP")["_chem_comp_atom"]
          if a.atom_id != "OD2"]
  model = get_model(ccd_residue("ASP", drop) + water)
  assert_charges(model, -1, [("OD2", -1)], extra_sigma_bonds={i_seq_of(model,
    1, "OD2"): 1})


def test_extra_sigma_bonds_and_like_atoms():
  """What a given bond stands for where one of two like atoms is lost. ASP
  without OD2, the bond of CG given, keeps OD1 as its C=O (0). With every bond
  given, GLU cut to CD and one O is -1 with either O, as are acetate cut to C
  and one O and DT cut to P and OP1 or OP2. The S of thiocyanate without its
  N does not stand for it (S-, -1)."""
  acid = get_model(ccd_residue("ASP", ("OD2", "HD2")))
  assert_charges(acid, 0, [], extra_sigma_bonds={i_seq_of(acid, 1, "CG"): 1})
  # either O replaced by the given bond: the entry has a double bond to OD1, O1
  # and the OXT of PE1, which leaves
  for code, centre, names, h, total in (
      ("ASP", "CG", ("OD1", "OD2"), ("HD2",), 0),
      ("PO4", "P", ("O1", "O2"), (), -2),
      ("PE1", "C", ("O", "OXT"), ("HB",), 0)):
    for lost in names:
      model = get_model(ccd_residue(code, (lost,) + h),
                        stop_for_unknowns=False)
      assert_charges(model, total, extra_sigma_bonds={
        i_seq_of(model, 1, centre): 1})
  # two O lost: the bonds given stand for the O with single bonds first (O2 of
  # the sulfonate TAU, O2 to O4 of PO4; SO4 has them on O3 and O4), then for
  # a =O
  for code, centre, pairs, h, bonds, total in (
      ("TAU", "S", (("O1", "O2"), ("O1", "O3"), ("O2", "O3")), ("H2",), 3, 0),
      ("PO4", "P", (("O1", "O2"), ("O2", "O3")), (), 3, -2),
      ("SO4", "S", (("O1", "O2"), ("O1", "O3"), ("O3", "O4")), (), 2, 0)):
    for lost in pairs:
      model = get_model(ccd_residue(code, lost + h), stop_for_unknowns=False)
      assert_charges(model, total,
        extra_sigma_bonds={i_seq_of(model, 1, centre): bonds})
  # a phosphate cut from its sugar O and its O3P (P=O), both bonds given
  model = get_model(ccd_residue("BG6", [a.atom_id for a in get_cif_dictionary(
    "BG6")["_chem_comp_atom"] if a.atom_id not in ("P", "O1P", "O2P")]))
  assert_charges(model, -1, extra_sigma_bonds={i_seq_of(model, 1, "P"): 2})
  # the OD2 of the acid has its H and takes no double bond
  acid = get_model(ccd_residue("ASP", ("OD1",)))
  assert_stops(acid, "CG lack(s) a bond",
               extra_sigma_bonds={i_seq_of(acid, 1, "CG"): 1})
  glu = [a.atom_id for a in get_cif_dictionary("GLU")["_chem_comp_atom"]
         if a.atom_id not in ("CD", "OE1", "OE2")]
  for lost in ("OE1", "OE2"):
    model = get_model(ccd_residue("GLU", glu + [lost]))
    assert_charges(model, -1, extra_sigma_bonds={i_seq_of(model, 1, "CD"): 3})
  for lost in ("O", "OXT"):
    model = get_model(ccd_residue("ACT", ("CH3", "H1", "H2", "H3", lost)))
    assert_charges(model, -1, extra_sigma_bonds={i_seq_of(model, 1, "C"): 3})
  for lost in ("OP1", "OP2"):
    drop = [a.atom_id for a in get_cif_dictionary("DT")["_chem_comp_atom"]
            if a.atom_id not in ("P", "OP1", "OP2") or a.atom_id == lost]
    model = get_model(ccd_residue("DT", drop))
    assert_charges(model, -1, extra_sigma_bonds={i_seq_of(model, 1, "P"): 4})
  model = get_model(ccd_residue("SCN", ("N",)), stop_for_unknowns=False)
  assert_charges(model, -1, [("S", -1)],
    extra_sigma_bonds={i_seq_of(model, 1, "C"): 3})


def test_fragments():
  """The two NH of 1,2-dimethylhydrazine without their C: the templates give
  -2, the atoms 0 and the consensus stops. A TYR ring cut on either side, the
  cuts given, is 0; cut at CD2 and CE1, its double bonds move to CD1=CE1 and
  CD2=CG. Beside an ALA whose CB lacks an H the model stops for that CB
  alone."""
  model = get_model(pdb_hydrazine_n, cif_dimethylhydrazine)
  assert_charges(model, -2, [("N1", -1), ("N2", -1)], method="templates")
  assert charges(model, method="template_free").total == 0
  assert_stops(model,
    "ZZH A 1 N1 N2: -2 from residue templates, 0 from its atoms and bonds "
    "alone")
  for drop, cut, ring in (
      (("CE2", "CZ", "OH", "HE2", "HH"), ("CD2", "CE1"),
       [("CD1", "CE1", 2), ("CD1", "CG", 1), ("CD2", "CG", 2)]),
      (("CE1", "CZ", "OH", "HE1", "HH"), ("CD1", "CE2"),
       [("CD1", "CG", 2), ("CD2", "CE2", 2), ("CD2", "CG", 1)])):
    model = get_model(ccd_residue("TYR", drop))
    extra = dict((i_seq_of(model, 1, n), 1) for n in cut)
    assert_charges(model, 0, [], extra_sigma_bonds=extra)
    atoms, bonds = checked_residues(model, extra_sigma_bonds=extra)[0]
    found = [b for b in bonds if b[0][:2] in ("CD", "CE") or b[1][:2] == "CD"]
    assert found == ring, found
  lines = ccd_residue("TYR", ("CE2", "CZ", "OH", "HE2", "HH")).splitlines()
  for l in ccd_residue("ALA", ("HB1",)).splitlines()[1:]:
    l = l.replace(" A   1 ", " B   2 ")
    lines.append(l[:30] + "%8.3f" % (float(l[30:38]) + 15) + l[38:])
  model = get_model("\n".join(lines) + "\n")
  stop = assert_stops(model, "ALA B 2: CB lack(s) a bond",
    extra_sigma_bonds=dict((i_seq_of(model, 1, n), 1) for n in ("CD2", "CE1")))
  assert "TYR" not in str(stop), str(stop)


if __name__ == "__main__":
  if not chemical_components_present():
    print("chem_data/chemical_components missing, skipping")
  else:
    test_protonation_states()
    test_resonance_bound()
    test_no_resonance_form()
    test_search_bound()
    test_bonds_that_stay_single()
    test_bonds_from_capping()
    test_bonds_for_missing_atoms()
    test_lost_like_atoms()
    test_valence_charge()
    test_model_as_it_is()
    test_lone_phosphate_p()
    test_carbonyl()
    test_metals()
    test_atoms_on_zn()
    test_metal_charges()
    test_lone_ions()
    test_chain_ends()
    test_extra_sigma_bonds()
    test_extra_sigma_bonds_and_like_atoms()
    test_fragments()
    print("OK")
