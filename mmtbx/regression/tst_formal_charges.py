"""
Formal charges of whole models by mmtbx.ligands.formal_charges and by
electrons.run(engine="formal_charges"); the residue template rules are
in tst_formal_charges_templates.
"""
import mmtbx.model
from libtbx.utils import null_out
from libtbx import group_args
from mmtbx.chemical_components import get_cif_dictionary
from mmtbx.ligands import electrons, formal_charges
from mmtbx.ligands import formal_charges_templates
from mmtbx.regression.formal_charges_utils import get_model, model_with_h
from mmtbx.regression.formal_charges_utils import ccd_residue
from mmtbx.regression.formal_charges_utils import ccd_residue_with_h, charges
from mmtbx.regression.formal_charges_utils import i_seq_of, assert_sorry
from mmtbx.regression.formal_charges_utils import pdb_ala_ala_ala, pdb_unl
from mmtbx.regression.formal_charges_utils import chemical_components_present

# ASP side chain in A and B, HD2 only in A
pdb_asp_altlocs = """\
CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1
ATOM     20  N   ASP A   5       9.580   7.432   8.699  1.00 37.74           N
ATOM     21  CA  ASP A   5      10.692   8.369   8.630  1.00 38.33           C
ATOM     22  C   ASP A   5      10.828   9.231   9.884  1.00 37.17           C
ATOM     23  O   ASP A   5      11.938   9.511  10.322  1.00 36.50           O
ATOM     24  H1  ASP A   5       9.676   6.724   7.944  1.00 37.74           H
ATOM     25  H2  ASP A   5       9.585   6.956   9.624  1.00 37.74           H
ATOM     26  H3  ASP A   5       8.685   7.947   8.579  1.00 37.74           H
ATOM     27  CB AASP A   5      10.625   9.197   7.354  0.50 39.43           C
ATOM     28  CG AASP A   5      11.281   8.467   6.194  0.50 43.72           C
ATOM     29  OD1AASP A   5      10.549   7.831   5.406  0.50 49.92           O
ATOM     30  OD2AASP A   5      12.531   8.382   6.067  0.50 51.10           O
ATOM     31  HA AASP A   5      11.619   7.797   8.584  0.50 38.33           H
ATOM     32  HB2AASP A   5       9.582   9.385   7.098  0.50 39.43           H
ATOM     33  HB3AASP A   5      11.147  10.141   7.507  0.50 39.43           H
ATOM     34  HD2AASP A   5      12.900   9.200   5.600  0.50 51.10           H
ATOM     35  CB BASP A   5      10.925   9.197   7.354  0.50 39.43           C
ATOM     36  CG BASP A   5      11.581   8.467   6.194  0.50 43.72           C
ATOM     37  OD1BASP A   5      10.849   7.831   5.406  0.50 49.92           O
ATOM     38  OD2BASP A   5      12.831   8.382   6.067  0.50 51.10           O
ATOM     39  HA BASP A   5      11.529   7.674   8.560  0.50 38.33           H
ATOM     40  HB2BASP A   5       9.959   9.558   7.001  0.50 39.43           H
ATOM     41  HB3BASP A   5      11.568  10.040   7.608  0.50 39.43           H
ATOM     42  N   GLY A   6       9.691   9.552  10.506  1.00 36.16           N
ATOM     43  CA  GLY A   6       9.668  10.262  11.762  1.00 35.61           C
ATOM     44  C   GLY A   6      10.374   9.397  12.850  1.00 34.61           C
ATOM     45  O   GLY A   6      11.228   9.895  13.566  1.00 33.43           O
ATOM     46  OXT GLY A   6      10.070   8.212  12.987  1.00 33.43           O
ATOM     47  H   GLY A   6       8.763   9.325  10.150  1.00 36.16           H
ATOM     48  HA2 GLY A   6      10.191  11.213  11.664  1.00 35.61           H
ATOM     49  HA3 GLY A   6       8.639  10.452  12.066  1.00 35.61           H
"""


# CYS SG 2.4 A from a ZN, no H
pdb_cys_zn = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48      21.448  18.823  19.531  1.00 99.72           N
ATOM      2  CA  CYS A  48      20.658  19.965  19.081  1.00106.82           C
ATOM      3  C   CYS A  48      20.863  21.161  20.006  1.00104.36           C
ATOM      4  O   CYS A  48      21.602  21.086  20.984  1.00104.56           O
ATOM      5  OXT CYS A  48      20.269  22.234  19.764  1.00104.36           O
ATOM      6  CB  CYS A  48      19.174  19.605  19.004  1.00105.79           C
ATOM      7  SG  CYS A  48      18.302  19.694  20.580  1.00101.00           S
HETATM    8  ZN   ZN A 102      17.687  17.434  21.052  1.00 98.67          ZN
"""


# LYS 69 of 6NAF (neutron): exchangeable H in altloc A, D in B, occupancies
# summing to 1 per N
pdb_lys_h_d = """\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM   1176  N   LYS A  69      31.933 -10.551  35.655  1.00 18.82           N
ATOM   1177  CA  LYS A  69      32.975 -10.026  36.528  1.00 25.04           C
ATOM   1178  C   LYS A  69      32.390  -9.402  37.792  1.00 31.26           C
ATOM   1179  O   LYS A  69      32.919  -9.585  38.887  1.00 41.37           O
ATOM   1180  CB  LYS A  69      33.807  -9.014  35.741  1.00 27.61           C
ATOM   1181  CG  LYS A  69      34.544  -9.595  34.621  1.00 25.11           C
ATOM   1182  CD  LYS A  69      35.018  -8.513  33.669  1.00 34.79           C
ATOM   1183  CE  LYS A  69      36.006  -7.610  34.334  1.00 47.75           C
ATOM   1184  NZ  LYS A  69      36.337  -6.550  33.363  1.00 59.91           N
ATOM   1185  H  ALYS A  69      31.815 -10.072  34.783  0.42 18.82           H
ATOM   1186  D  BLYS A  69      31.831 -10.051  34.778  0.58 18.82           D
ATOM   1187  HA  LYS A  69      33.640 -10.816  36.869  1.00 25.04           H
ATOM   1188  HB2 LYS A  69      33.125  -8.249  35.373  1.00 27.61           H
ATOM   1189  HB3 LYS A  69      34.510  -8.550  36.439  1.00 27.61           H
ATOM   1190  HG2 LYS A  69      35.464 -10.070  34.992  1.00 25.11           H
ATOM   1191  HG3 LYS A  69      33.935 -10.325  34.083  1.00 25.11           H
ATOM   1192  HD2 LYS A  69      35.489  -8.962  32.788  1.00 34.79           H
ATOM   1193  HD3 LYS A  69      34.173  -7.886  33.376  1.00 34.79           H
ATOM   1194  HE2 LYS A  69      35.597  -7.138  35.227  1.00 47.75           H
ATOM   1195  HE3 LYS A  69      36.917  -8.158  34.573  1.00 47.75           H
ATOM   1196  HZ1ALYS A  69      36.658  -5.701  33.871  0.82 59.91           H
ATOM   1197  DZ1BLYS A  69      35.803  -5.685  33.601  0.18 59.91           D
ATOM   1198  HZ2ALYS A  69      37.094  -6.882  32.731  0.19 59.91           H
ATOM   1199  DZ2BLYS A  69      37.361  -6.363  33.356  0.81 59.91           D
ATOM   1200  DZ3BLYS A  69      36.052  -6.906  32.427  1.00 59.91           D
"""


# D+ (D8U) of 3QZA
pdb_d8u = """\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
HETATM 6416  D   D8U A 401     -12.236 -13.695 -42.992  1.00 15.23           D
"""


# Fe(III)-O-Fe(III)
pdb_oxo_bridge = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1 FE    FE A   1      10.000  10.000  10.000  1.00 20.00          FE3+
HETATM    2 FE    FE A   2      13.400  10.000  10.000  1.00 20.00          FE3+
HETATM    3  O     O A   3      11.700  11.000  10.000  1.00 20.00           O
"""


# 1pq7 CYS A 41 (altlocs A, B) and CYS A 57 (blank), cut from the chain, H
# by reduce2: SG A 41 - SG 57 is a disulfide, HG B 57 an H-only group B
pdb_cys_hg = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM     25  N  ACYS A  41       5.508   7.360   1.752  0.59  3.97           N
ATOM     26  CA ACYS A  41       4.721   6.164   1.517  0.60  3.70           C
ATOM     27  C  ACYS A  41       3.333   6.308   2.146  0.60  3.80           C
ATOM     28  O  ACYS A  41       2.979   7.330   2.757  0.60  3.74           O
ATOM     29  CB ACYS A  41       5.431   4.898   2.010  0.61  3.50           C
ATOM     30  SG ACYS A  41       6.731   4.335   0.827  0.60  3.82           S
ATOM     31  H  ACYS A  41       5.397   7.692   2.538  0.59  3.97           H
ATOM     32  HA ACYS A  41       4.609   6.046   0.561  0.60  3.70           H
ATOM     33  HB2ACYS A  41       5.855   5.081   2.863  0.61  3.50           H
ATOM     34  HB3ACYS A  41       4.780   4.185   2.109  0.61  3.50           H
ATOM     35  N  BCYS A  41       5.374   7.503   1.660  0.40  4.85           N
ATOM     36  CA BCYS A  41       4.595   6.308   1.311  0.39  5.11           C
ATOM     37  C  BCYS A  41       3.340   6.305   2.209  0.40  4.25           C
ATOM     38  O  BCYS A  41       3.124   7.213   3.049  0.40  3.20           O
ATOM     39  CB BCYS A  41       5.483   5.140   1.450  0.40  7.12           C
ATOM     40  SG BCYS A  41       5.836   4.613   3.064  0.39 10.10           S
ATOM     41  H  BCYS A  41       5.164   7.892   2.398  0.40  4.85           H
ATOM     42  HA BCYS A  41       4.272   6.271   0.397  0.39  5.11           H
ATOM     43  HB2BCYS A  41       5.068   4.392   0.992  0.40  7.12           H
ATOM     44  HB3BCYS A  41       6.331   5.356   1.031  0.40  7.12           H
ATOM     45  HG BCYS A  41       6.022   3.427   3.056  0.39 10.10           H
ATOM     71  N   CYS A  57       9.445   0.516   1.315  1.00  4.44           N
ATOM     72  CA  CYS A  57       9.313   1.815   1.946  1.00  4.72           C
ATOM     73  C   CYS A  57      10.241   1.988   3.148  1.00  4.55           C
ATOM     74  O   CYS A  57      10.553   3.132   3.509  1.00  5.19           O
ATOM     75  CB  CYS A  57       7.875   2.020   2.439  1.00  5.19           C
ATOM     76  SG  CYS A  57       6.674   2.294   1.132  1.00  6.27           S
ATOM     77  H   CYS A  57       8.749   0.015   1.378  1.00  4.44           H
ATOM     78  HA  CYS A  57       9.546   2.481   1.280  1.00  4.72           H
ATOM     79  HB2 CYS A  57       7.600   1.229   2.929  1.00  5.19           H
ATOM     80  HB3 CYS A  57       7.856   2.795   3.022  1.00  5.19           H
ATOM     81  HG BCYS A  57       7.054   3.193   0.434  0.39  6.27           H
END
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


def test_conformers():
  """Charges per conformer. ASP-GLY with HD2 in altloc A only is A 0 and
  B -1, and get_total_charge stops naming ASP (A +1, B 0); without HD2
  it is -1. Equal in every conformer: 1pq7 CYS 41 and 57 (0), CL 101 in
  A and CL 102 in B (-3), ALA 2 or a cut LYS all in A and B beside a
  water in A, B and C. A CL in A only differs between the conformers, a
  water in B only does not; the total is then that of the first
  conformer."""
  def in_altlocs(lines, selected):
    out = []
    for l in lines:
      if selected(l):
        out.extend(l[:16] + a + l[17:54] + "  0.50" + l[60:] for a in "AB")
      else:
        out.append(l)
    return out
  water = []
  for a in "ABC":
    for l in ccd_residue("HOH").splitlines()[1:]:
      water.append(l[:16] + a + l[17:22] + "   9" + l[26:54] + "  0.33" +
                   l[60:])
  text = in_altlocs(pdb_ala_ala_ala.splitlines(), lambda l: l[22:26] == "   2")
  r = charges(get_model("\n".join(text + water) + "\n"))
  assert r.result.get_conformer_charges() == {"A": 1, "B": 1, "C": 1}, \
    r.result.get_conformer_charges()
  text = in_altlocs(ccd_residue("LYS", ("H2", "OXT", "HXT")).splitlines(),
                    lambda l: l.startswith("HETATM"))
  model = get_model("\n".join(text + water) + "\n")
  cuts = dict((a.i_seq, 1) for a in model.get_hierarchy().atoms()
              if a.parent().resname == "LYS" and a.name.strip() in ("N", "C"))
  r = charges(model, extra_sigma_bonds=cuts)
  assert (r.total, r.result.get_conformer_charges()) == (1, {"A": 1,
    "B": 1, "C": 1}), r.result.get_conformer_charges()
  model = get_model(pdb_asp_altlocs)
  result = formal_charges.run(model)
  assert result.get_conformer_charges() == {"A": 0, "B": -1}, \
    result.get_conformer_charges()
  e = assert_sorry(result.get_total_charge, "different total charges",
                   "A 5 (A: 1, B: 0)")
  assert e.conformer_charge_mismatch
  text = "\n".join(l for l in pdb_asp_altlocs.splitlines() if " HD2A" not in l)
  assert formal_charges.run(get_model(text + "\n")).get_total_charge() == -1
  model = get_model(pdb_cys_hg)
  cuts = dict((a.i_seq, 1) for a in model.get_hierarchy().atoms()
              if a.name.strip() in ("N", "C"))
  result = formal_charges.run(model, extra_sigma_bonds=cuts)
  assert result.get_conformer_charges() == {"A": 0, "B": 0}, \
    result.get_conformer_charges()
  chloride = "".join("HETATM%5d CL  %sCL  A %3d      %6.3f   5.000   5.000"
    "  0.50 20.00          CL1-\n" % (30 + k, a, 101 + k, 5.0 + 4 * k)
    for k, a in enumerate("AB"))
  result = formal_charges.run(get_model(ccd_residue("ASP", ("HD2", "HXT")) +
                                        chloride))
  assert result.get_conformer_charges() == {"A": -3, "B": -3}, \
    result.get_conformer_charges()
  water = "".join(l[:16] + "B" + l[17:22] + " 201" + l[26:54] + "  0.50" +
                  l[60:] + "\n" for l in ccd_residue("HOH").splitlines()[1:])
  model = get_model(ccd_residue("ASP", ("HD2", "HXT")) +
                    chloride.splitlines()[0] + "\n" + water)
  result = formal_charges.run(model)
  assert result.get_conformer_charge_differences() == [
    ("CL A 101", {"A": -1, "B": None})], \
    result.get_conformer_charge_differences()
  assert (result.get_conformer_charges(), result.get_total_charge()) == (
    {"A": -3, "B": -2}, -3), result.get_conformer_charges()


def test_his_tautomers_in_altlocs():
  """HIS (COO-) with HD1 in altloc A and HE2 in B, each at 0.5: each
  conformer is a neutral tautomer, -1 in total, the atom charges those of
  conformer A (O-)."""
  lines = []
  for l in ccd_residue("HIS", ("HXT",)).splitlines():
    if l[12:16].strip() in ("HD1", "HE2"):
      altloc = {"HD1": "A", "HE2": "B"}[l[12:16].strip()]
      l = l[:16] + altloc + l[17:54] + "  0.50" + l[60:]
    lines.append(l)
  r = charges(get_model("\n".join(lines) + "\n"))
  assert r.result.get_conformer_charges() == {"A": -1, "B": -1}, \
    r.result.get_conformer_charges()
  assert (r.total, r.charged) == (-1, [("O", -1)]), (r.total, r.charged)


def test_lys_h_and_d():
  """LYS 69 of 6NAF (H in A, D in B) is A 0 and B +1, and its total stops;
  with blank altlocs, or a DZ3 at 0.39 beside two H, NZ is +1."""
  model = get_model(pdb_lys_h_d)
  cuts = dict((i_seq_of(model, 69, n), 1) for n in ("N", "C"))
  result = formal_charges.run(model, extra_sigma_bonds=cuts)
  assert result.get_conformer_charges() == {"A": 0, "B": 1}, \
    result.get_conformer_charges()
  assert_sorry(result.get_total_charge, "different total charges",
               "A 69 (A: 0, B: 1)")
  blank = "\n".join(l[:16] + " " + l[17:] if l.startswith("ATOM") else l
                    for l in pdb_lys_h_d.splitlines()) + "\n"
  model = get_model(blank, stop_for_unknowns=False)
  cuts = dict((i_seq_of(model, 69, n), 1) for n in ("N", "C"))
  r = charges(model, extra_sigma_bonds=cuts)
  assert (r.total, r.charged) == (1, [("NZ", 1)]), (r.total, r.charged)
  lines = []
  for l in ccd_residue("LYS", ("HXT",)).splitlines():
    if l[12:16].strip() == "HZ3":
      l = l[:12] + " DZ3" + l[16:54] + "  0.39" + l[60:76] + " D" + l[78:]
    lines.append(l)
  r = charges(get_model("\n".join(lines) + "\n", stop_for_unknowns=False))
  assert (r.total, r.charged) == (0, [("NZ", 1), ("OXT", -1)]), \
    (r.total, r.charged)


def test_h_and_d_pairs():
  """Neutral: GLN and SER with H/D pairs on a site (in altlocs or blank,
  also of a name the restraints lack), and a cap H beside a D (occupancy 1
  or 0.5)."""
  lines = []
  for l in ccd_residue("GLN").splitlines():
    for name, altlocs in (("H", "AB"), ("HE21", "CD")):
      if l[12:16].strip() == name:
        h = l[:16] + altlocs[0] + l[17:54] + "  0.50" + l[60:]
        d_name = (" D" + name[1:]).ljust(4)
        if len(name) == 4:
          d_name = "D" + name[1:]
        d = (l[:12] + d_name + altlocs[1] + l[17:54] + "  0.50" +
             l[60:76] + " D" + l[78:])
        l = h + "\n" + d
    lines.append(l)
  r = charges(get_model("\n".join(lines) + "\n", stop_for_unknowns=False))
  assert r.result.get_conformer_charges() == dict((a, 0) for a in "ABCD"), \
    r.result.get_conformer_charges()
  water = ccd_residue("HOH").split("\n", 1)[1].replace(" A   1 ", " A   2 ")
  for altlocs, h, d, shift in (("AB", " HG ", " DG ", 1.2),
                               ("  ", " HG ", " DG ", 1.2),
                               ("AB", " HX ", " DX ", 0)):
    lines = []
    for l in ccd_residue("SER").splitlines():
      if l[12:16].strip() == "HG":
        x = float(l[30:38]) + shift
        l = (l[:12] + h + altlocs[0] + l[17:54] + "  0.50" + l[60:] + "\n" +
             l[:12] + d + altlocs[1] + l[17:30] + "%8.3f" % x +
             l[38:54] + "  0.50" + l[60:76] + " D" + l[78:])
      lines.append(l)
    if altlocs.strip():
      for a in "ABC":
        for w in water.splitlines():
          lines.append(w[:16] + a + w[17:54] + "  0.33" + w[60:])
    model = get_model("\n".join(lines) + "\n", stop_for_unknowns=False)
    r = charges(model)
    assert (r.total, r.charged) == (0, []), (altlocs, r.total, r.charged)
  from scitbx import matrix
  lines = pdb_ala_ala_ala.splitlines()
  sites = {}
  for l in lines[1:]:
    sites[(l[22:26].strip(), l[12:16].strip())] = matrix.col((float(l[30:38]),
      float(l[38:46]), float(l[46:54])))
  n2 = sites[("2", "N")]
  cap = n2 + (sites[("1", "C")] - n2).normalize() * 1.01
  for occupancy in ("1.00", "0.50"):
    text = [lines[0]]
    for l in lines[1:] + ["ATOM     40  H   ALA A   2    %8.3f%8.3f%8.3f  "
                          "1.00  0.00           H" % tuple(cap)]:
      if l[22:26] == "   1": continue
      if l[12:16] == " H  " and l[6:11] != "   40":
        l = l[:12] + " D  " + l[16:76] + " D"
      if l[22:26] == "   2":
        l = l[:54] + "  " + occupancy + l[60:]
      text.append(l)
    r = charges(get_model("\n".join(text) + "\n", stop_for_unknowns=False))
    assert (r.total, r.charged) == (0, []), (occupancy, r.total, r.charged)


def test_unbonded_hydrogens():
  """A lone H or D stops. Neutral: a water at occupancy 0 or with its H
  0.2 A apart. D8U is D+, -1 with its charge column; as a residue without
  a template it stops. An H more than 3 A from the atom its name bonds it
  to is the H of the nearest atom of its residue (the HB2 of ASP on OD2:
  an acid, CB in open_valences)."""
  r = charges(get_model(ccd_residue_with_h("ASP", ("HD2", "HB2"),
                                           {"HB2": ("OD2", "CG")})))
  assert (r.total, r.charged, r.open_valences) == (0, [], [("CB", 1)]), \
    (r.total, r.charged, r.open_valences)
  for text in (ccd_residue("HOH", ("O", "H2")),
               pdb_d8u.replace(" D   D8U", " H     H").replace(" D\n", " H\n")):
    model = get_model(text, stop_for_unknowns=False)
    assert_sorry(lambda: formal_charges.run(model),
                 "H without a bonded heavy atom")
  lines = ccd_residue("HOH").splitlines()
  h1 = [l for l in lines if l[12:16].strip() == "H1"][0]
  lines = [l if l[12:16].strip() != "H2" else
           l[:30] + "%8.3f" % (float(h1[30:38]) + 0.2) + h1[38:54] + l[54:]
           for l in lines]
  r = charges(get_model("\n".join(lines) + "\n"))
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  text = "".join(l[:54] + "  0.00" + l[60:] + "\n" for l in
                 ccd_residue("HOH").splitlines()[1:])
  r = charges(get_model(text))
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  r = charges(get_model(pdb_d8u))
  assert (r.total, r.charged) == (1, [("D", 1)]), (r.total, r.charged)
  r = charges(get_model(pdb_d8u.replace("           D\n", "           D1-\n")))
  assert (r.total, r.charged) == (-1, [("D", -1)]), (r.total, r.charged)
  model = get_model(pdb_d8u.replace("D8U", "UNL"), stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model),
               "H without a bonded heavy atom")


# CYS at the 2-fold axis of P2: SG 2.04 A from its own symmetry copy
pdb_cys_symmetry = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1 2 1
ATOM      1  N   CYS A   1       2.855   6.761  -1.701  1.00 20.00           N
ATOM      2  CA  CYS A   1       3.344   6.394  -0.365  1.00 20.00           C
ATOM      3  C   CYS A   1       4.851   6.394  -0.367  1.00 20.00           C
ATOM      4  O   CYS A   1       5.454   6.129  -1.378  1.00 20.00           O
ATOM      5  CB  CYS A   1       2.834   5.000   0.000  1.00 20.00           C
ATOM      6  SG  CYS A   1       1.020   5.000   0.000  1.00 20.00           S
ATOM      7  OXT CYS A   1       5.523   6.689   0.758  1.00 20.00           O
ATOM      8  H   CYS A   1       3.213   6.068  -2.341  1.00 20.00           H
ATOM      9  H2  CYS A   1       1.852   6.647  -1.683  1.00 20.00           H
ATOM     10  HA  CYS A   1       2.981   7.117   0.365  1.00 20.00           H
ATOM     11  HB2 CYS A   1       3.197   4.277  -0.731  1.00 20.00           H
ATOM     12  HB3 CYS A   1       3.198   4.729   0.991  1.00 20.00           H
ATOM     13  HG  CYS A   1       0.786   3.720   0.336  1.00 20.00           H
ATOM     14  HXT CYS A   1       6.489   6.688   0.757  1.00 20.00           H
"""


# acetate with its C on the 3-fold axis of I 41 3 2: its bonds to C are
# ASU proxies
pdb_act_special = """\
CRYST1   62.350   62.350   62.350  90.00  90.00  90.00 I 41 3 2
HETATM    1  C   ACT A   1       0.000   0.000   0.000  1.00 20.00           C
HETATM    2  O   ACT A   1      -0.610   1.056   0.000  1.00 20.00           O
HETATM    3  OXT ACT A   1      -0.610  -1.056   0.000  1.00 20.00           O
HETATM    4  CH3 ACT A   1       1.507   0.000   0.000  1.00 20.00           C
HETATM    5  H1  ACT A   1       1.871   0.000   1.028  1.00 20.00           H
HETATM    6  H2  ACT A   1       1.871  -0.890  -0.514  1.00 20.00           H
HETATM    7  H3  ACT A   1       1.871   0.890  -0.514  1.00 20.00           H
"""


def test_consensus_ties():
  """4-iodopyrazole without HN1 (PYZ): its atoms alone tie between -1 and
  1, the templates have -1 for the N that lacks its H, and it is -1; with
  other totals tied in place of these it stops. Tetraphenylarsonium
  (TTA), with every H of its template, and caffeine (CFF) without the
  methyl C of N7 as it is (model_is_complete=True) stop on their ties."""
  pyz = get_model(ccd_residue("PYZ", ("HN1",)))
  r = charges(pyz)
  assert (r.total, r.result.disagreements) == (-1, []), \
    (r.total, r.charged, r.result.disagreements)
  free = formal_charges._free_charges
  def other_totals(*args):
    result = free(*args)
    return result[:3] + (dict((i, (1, 3)) for i in result[3]),)
  formal_charges._free_charges = other_totals
  try:
    assert_sorry(lambda: formal_charges.run(pyz), "PYZ A 1 ",
                 "-1 from residue templates")
  finally:
    formal_charges._free_charges = free
  for code, drop, total in (("TTA", (), 1),
                            ("CFF", ("C14", "H141", "H142", "H143"), -1)):
    model = get_model(ccd_residue(code, drop))
    assert_sorry(lambda: formal_charges.run(model, model_is_complete=True),
      f"{code} A 1 ", f"{total} from residue templates; from its atoms and "
      f"bonds alone, totals -1 or 1 tie")


def test_consensus_templates_taken():
  """Paraquat (KHJ) has exactly the atoms of its template and only C and N
  in its unit: it takes the templates' +2 where its atoms alone give 0,
  and the result lists the unit in disagreements, once beside a water in
  altlocs A and B. Superoxide (2FK), whose template could not keep the
  charges of its CCD entry, stops."""
  model = get_model(ccd_residue("KHJ"), stop_for_unknowns=False)
  assert charges(model, method="template_free").total == 0
  r = charges(model)
  assert (r.total, r.charged) == (2, [("N1", 1), ("N2", 1)]), \
    (r.total, r.charged)
  assert len(r.result.disagreements) == 1 and "KHJ A 1 " in \
    r.result.disagreements[0] and "2 from residue templates, 0 from its " \
    "atoms and bonds alone" in r.result.disagreements[0], \
    r.result.disagreements
  water = ccd_residue("HOH").split("\n", 1)[1].replace(" A   1 ", " A   2 ")
  in_two = "".join(l[:16] + altloc + l[17:] + "\n" for altloc in "AB"
                   for l in water.splitlines())
  r = charges(get_model(ccd_residue("KHJ") + in_two,
                        stop_for_unknowns=False))
  assert (r.total, len(r.result.disagreements)) == (2, 1), \
    (r.total, r.result.disagreements)
  model = get_model(ccd_residue("2FK"), stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model), "2FK A 1 ",
    "-2 from residue templates, 0 from its atoms and bonds alone")


def test_consensus():
  """The consensus (default) against each method alone. SSD (also with
  Na+ on its sulfate O) and PO3 stop naming a unit where templates and
  atoms differ (-3, -1); PO3 is -3 with -1 given to each O, which the
  templates refuse for O1. PQQ on Ca2+ takes the templates' total with
  or without its acid H (its atoms then -3, O5- and N6-). NAD with an H
  on C4N stops by the templates and is NADH (one less, N1N neutral)."""
  model = get_model(ccd_residue("SSD"), stop_for_unknowns=False)
  assert charges(model, method="templates").total == -2
  assert charges(model, method="template_free").total == 0
  e = assert_sorry(lambda: formal_charges.run(model), "SSD A 1 ",
    "-3 from residue templates, -1 from its atoms and bonds alone")
  for name in ("O9", "O11", "O12", "O13", "S9"):
    assert f" {name}" in str(e), str(e)
  model = get_model(ccd_residue("PO3"), stop_for_unknowns=False)
  assert charges(model, method="templates").total == -3
  assert charges(model, method="template_free").total == -1
  assert_sorry(lambda: formal_charges.run(model), "PO3 A 1 ",
    "-3 from residue templates, -1 from its atoms")
  given = [group_args(atom_selection=f"name {n}", charge=-1)
           for n in ("O1", "O2", "O3")]
  assert charges(model, specific_atom_charges=given).total == -3
  assert_sorry(lambda: formal_charges.run(model, method="templates",
    specific_atom_charges=given), "O1 has charge -1 in specific_atom_charges")
  nad = charges(get_model(ccd_residue("NAD"), stop_for_unknowns=False)).total
  for drop in ((), ("HOB2", "HOB7", "HOB9")):
    text = ccd_residue("PQQ", drop) + ("HETATM   99 CA    CA A   2      "
      "15.679  53.662  72.978  1.00 20.00          CA2+\n")
    model = get_model(text, stop_for_unknowns=False)
    templates = charges(model, method="templates").total
    assert charges(model).total == templates == 2 - len(drop), \
      (drop, templates)
    if drop:
      free = charges(model, method="template_free")
      core = dict(free.charged)
      assert (free.total, core["O5"], core["N6"]) == (-3, -1, -1), \
        free.charged
  from scitbx import matrix
  lines = ccd_residue("SSD").splitlines()
  sites = dict((l[12:16].strip(), matrix.col((float(l[30:38]),
    float(l[38:46]), float(l[46:54])))) for l in lines[1:])
  for k, name in enumerate(("O11", "O12", "O13")):
    na = sites[name] + (sites[name] - sites["S9"]).normalize() * 2.4
    lines.append("HETATM%5d NA    NA A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
                 "          NA" % ((90 + k, 2 + k) + tuple(na)))
  model = get_model("\n".join(lines) + "\n", stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model), "SSD A 1 ",
               "-3 from residue templates, -1 from its atoms")
  model = get_model(ccd_residue_with_h("NAD", (), {"H4X": ("C4N", "N1N")}),
                    stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model, method="templates"),
               "C4N has 1 bond(s) more than its template allows")
  r = charges(model)
  assert r.total == nad - 1 and "N1N" not in dict(r.charged), \
    (nad, r.total, r.charged)


def test_template_free():
  """method="template_free": heme with its Fe3+ in the residue or apart
  has two N-, -1 in all; CMO is 0, CYN -1, HIS without HD1 and HE2 -1; on
  a metal a CO is C-O+ and a phenyl imido N N2-. A PHE C without its H
  stops though a Zn is 2 A away, phenanthroline with H on N1 stops on a
  tie (-1 or 1) and is 0 with H on both N; an atom of element X stops."""
  text = ccd_residue("HEM", ("H2A", "H2D"), {"FE": "3+"})
  separate = "".join((l[:17] + " FE A   2" + l[26:] if l[12:16] == "FE  "
                      else l) + "\n" for l in text.splitlines())
  for text in (text, separate):
    r = charges(get_model(text, stop_for_unknowns=False),
                method="template_free")
    assert r.total == -1, (r.total, r.charged)
    assert sorted(q for n, q in r.charged if n.startswith("N")) == [-1, -1], \
      r.charged
  for code, total, drop in (("CMO", 0, ()), ("CYN", -1, ()),
                            ("HIS", -1, ("HD1", "HE2"))):
    r = charges(get_model(ccd_residue(code, drop), stop_for_unknowns=False),
                method="template_free")
    assert r.total == total, (code, r.total, r.charged)
  unit = formal_charges._free_unit(("C", "O"), (0, 0), ((0, 1),),
    (True, False), (None, None), (0, 0))
  assert unit[:3] == ((-1, 1), None, False), unit
  unit = formal_charges._free_unit(("C",) * 6 + ("N",), (0, 1, 1, 1, 1, 1, 0),
    ((0, 1), (0, 5), (0, 6), (1, 2), (2, 3), (3, 4), (4, 5)),
    (False,) * 6 + (True,), (None,) * 7, (0,) * 7)
  assert unit[0] is not None and unit[0][6] == -2 and sum(unit[0]) == -2, \
    unit
  from scitbx import matrix
  sites = dict((l[12:16].strip(), matrix.col((float(l[30:38]),
    float(l[38:46]), float(l[46:54])))) for l in
    ccd_residue("PHE").splitlines()[1:])
  zn = sites["CZ"] + (sites["HZ"] - sites["CZ"]).normalize() * 2.0
  model = get_model(ccd_residue("PHE", ("HZ",)) + "HETATM   90 ZN    ZN A   2"
    "    %8.3f%8.3f%8.3f  1.00 20.00          ZN\n" % tuple(zn),
    stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model, method="template_free"),
               "no closed shell")
  model = get_model(ccd_residue_with_h("PHN", (), {"HN1": ("N1", "C4")}),
                    stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model, method="template_free"),
               "totals -1 or 1 tie")
  model = get_model(ccd_residue_with_h("PHN", (),
    {"HNA": ("N1", "C4"), "HNB": ("N10", "C7")}), stop_for_unknowns=False)
  assert charges(model, method="template_free").total == 0
  model = get_model(pdb_ala_ala_ala + "HETATM   40  UNK UNX A   9      "
    "35.000  35.000  35.000  1.00 20.00           X\n",
    stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model), "UNX A 9", "no element")
  assert_sorry(lambda: formal_charges.run(model, method="template_free"),
               "UNK of an element RDKit does not know")


def test_given_charges_and_multiplicities():
  """Given charges and multiplicities. TYR without HH is -1, and 0 with a
  doublet on OH (each method) or on the residue; ASP without HD2 and HXT
  with a doublet is -1 (OXT-). A doublet stays on the one atom it selects
  where that atom's charge is given (ASP without HD2, OD2 given 0: 0) and
  stops where the charge leaves it none (TYR OH given -1); among several, an
  atom of a given charge does not take it (LYS without HXT, NZ given +1, a
  doublet on the residue: +1). A triplet or a doublet on a Zn leave the
  charges; Zn given +1 is one less; MTN with a doublet is 0. A charge on an
  H or on a C of four single bonds stops, as does a doublet on TYR OH with
  HH (templates). FMN with H on N5 (+1 by the templates), or on N1 and N5,
  stops unless the N charges are given. The N of ALA with one H, given -1,
  is -1 and not in open_valences; nor is the CB of CYS without HB2 and HG,
  given 0. A doublet on the atoms of TYR with HH, none of them charged,
  stops (beside a lone H, on that H), as does one on an H only or on atoms
  of given charges only, and an entry without a charge; a doublet on no
  atom is skipped, one on the two altloc copies of OH is on each; a stop
  names the first 40 atoms of a unit (60C)."""
  tyr = get_model(ccd_residue("TYR"))
  doublet = [group_args(atom_selection="resname TYR", multiplicity=2)]
  assert_sorry(lambda: formal_charges.run(tyr,
    specific_atom_multiplicities=doublet), "specific_atom_multiplicities",
    "none of the 13 atoms of 'resname TYR'")
  for selection, text in (("name HH", "only H"),
                          ("name OH or name N", "a given charge")):
    assert_sorry(lambda: formal_charges.run(tyr, specific_atom_charges=[
      group_args(atom_selection="name OH or name N", charge=0)],
      specific_atom_multiplicities=[group_args(atom_selection=selection,
      multiplicity=2)]), "specific_atom_multiplicities", text)
  r = charges(tyr, specific_atom_multiplicities=[group_args(
    atom_selection="name QQ", multiplicity=2)])
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  lines = []
  for l in ccd_residue("TYR", ("HH",)).splitlines():
    if l[12:16].strip() == "OH":
      lines.append(l[:16] + "A" + l[17:54] + "  0.50" + l[60:])
      l = (l[:16] + "B" + l[17:30] + "%8.3f" % (float(l[30:38]) + 0.3) +
           l[38:54] + "  0.50" + l[60:])
    lines.append(l)
  r = charges(get_model("\n".join(lines) + "\n"),
    specific_atom_multiplicities=[group_args(atom_selection="name OH",
    multiplicity=2)])
  assert r.result.get_conformer_charges() == {"A": 0, "B": 0}, \
    r.result.get_conformer_charges()
  lone_h = ccd_residue("HOH", ("O", "H2")).split("\n", 1)[1].replace(
    " A   1 ", " A   2 ")
  model = get_model(ccd_residue("TYR") + lone_h)
  assert_sorry(lambda: formal_charges.run(model,
    specific_atom_multiplicities=doublet), "H without a bonded heavy atom")
  assert_sorry(lambda: formal_charges.run(tyr, specific_atom_charges=[
    group_args(atom_selection="name OH", charge=None)]), "no charge for")
  c60 = get_model(ccd_residue("60C"), stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(c60, specific_atom_charges=[
    group_args(atom_selection="name C1", charge=1)]), "and 20 more atoms")
  r = charges(get_model(ccd_residue("ALA", ("H2",))), specific_atom_charges=[
    group_args(atom_selection="name N", charge=-1)])
  assert (r.total, r.charged, r.open_valences) == (-1, [("N", -1)], []), \
    (r.total, r.charged, r.open_valences)
  r = charges(get_model(ccd_residue("CYS", ("HB2", "HG"))),
    specific_atom_charges=[group_args(atom_selection="name CB", charge=0)])
  assert (r.total, r.charged, r.open_valences) == (0, [], []), \
    (r.total, r.charged, r.open_valences)
  model = get_model(ccd_residue("TYR", ("HH",)))
  assert charges(model).total == -1
  radical = [group_args(atom_selection="name OH", multiplicity=2)]
  for method in formal_charges.methods:
    r = charges(model, specific_atom_multiplicities=radical, method=method)
    assert (r.total, r.charged) == (0, []), (method, r.total, r.charged)
  for selection, multiplicity, total in (("resname TYR", 2, 0),
                                         ("name OH", 3, -1)):
    r = charges(model, specific_atom_multiplicities=[group_args(
      atom_selection=selection, multiplicity=multiplicity)])
    assert r.total == total, (selection, multiplicity, r.total, r.charged)
  assert_sorry(lambda: formal_charges.run(model, specific_atom_charges=[
    group_args(atom_selection="name HA", charge=1)]), "an H bonded")
  r = charges(get_model(ccd_residue("ASP", ("HD2", "HXT"))),
    specific_atom_multiplicities=[group_args(atom_selection="resname ASP",
    multiplicity=2)])
  assert (r.total, r.charged) == (-1, [("OXT", -1)]), (r.total, r.charged)
  assert_sorry(lambda: formal_charges.run(model, specific_atom_charges=[
    group_args(atom_selection="name OH", charge=-1)],
    specific_atom_multiplicities=radical),
    "OH has charge -1 in specific_atom_charges")
  r = charges(get_model(ccd_residue("ASP", ("HD2",))), specific_atom_charges=[
    group_args(atom_selection="name OD2", charge=0)],
    specific_atom_multiplicities=[group_args(atom_selection="name OD2",
    multiplicity=2)])
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  r = charges(get_model(ccd_residue("LYS", ("HXT",))), specific_atom_charges=[
    group_args(atom_selection="name NZ", charge=1)],
    specific_atom_multiplicities=[group_args(atom_selection="resname LYS",
    multiplicity=2)])
  assert (r.total, r.charged) == (1, [("NZ", 1)]), (r.total, r.charged)
  assert_sorry(lambda: formal_charges.run(model, specific_atom_charges=[
    group_args(atom_selection="name CB", charge=1)]), "no closed shell")
  assert_sorry(lambda: formal_charges.run(get_model(ccd_residue("TYR")),
    method="templates", specific_atom_multiplicities=[group_args(
    atom_selection="name OH", multiplicity=2)]),
    "OH has an unpaired electron and no bond its template has for it")
  mtn = get_model(ccd_residue("MTN"), stop_for_unknowns=False)
  doublet = [group_args(atom_selection="resname MTN", multiplicity=2)]
  assert charges(mtn, specific_atom_multiplicities=doublet).total == 0
  model = model_with_h(pdb_cys_zn)
  total = charges(model).total
  zn = [group_args(atom_selection="element ZN", multiplicity=2)]
  assert charges(model, specific_atom_multiplicities=zn).total == total
  zn = [group_args(atom_selection="element ZN", charge=1)]
  assert charges(model, specific_atom_charges=zn).total == total - 1
  fmn = charges(get_model(ccd_residue("FMN"), stop_for_unknowns=False)).total
  model = get_model(ccd_residue_with_h("FMN", (), {"HN5": ("N5", "C10")}),
                    stop_for_unknowns=False)
  assert charges(model, method="templates").total == fmn + 1
  assert_sorry(lambda: formal_charges.run(model), "totals")
  for name, charge, total in (("N1", -1, fmn - 1), ("N5", 1, fmn + 1)):
    given = [group_args(atom_selection=f"name {name}", charge=charge)]
    assert charges(model, specific_atom_charges=given).total == total, name
  model = get_model(ccd_residue_with_h("FMN", (), {"HN5": ("N5", "C10"),
    "HN1": ("N1", "C10")}), stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model), "two protonations")
  given = [group_args(atom_selection=f"name {name}", charge=0)
           for name in ("N1", "N5")]
  assert charges(model, specific_atom_charges=given).total == fmn


def test_shared_atoms_and_symmetry():
  """A model on hierarchy.select() without copy_atoms has the charges of
  its source. Bonds to symmetry copies: CYS SG bonded to its own copy is
  0 with HG; without, SG is in open_valences (0), and -1 in a complete
  model; two CYS bonded through a copy are 0 (-2 complete); acetate with
  its C on a special position is -1 from its atoms."""
  from scitbx.array_family import flex
  model = get_model(pdb_ala_ala_ala)
  hierarchy = model.get_hierarchy()
  shared = mmtbx.model.manager(model_input=None, pdb_hierarchy=hierarchy.select(
    flex.bool(hierarchy.atoms_size(), True)),
    crystal_symmetry=model.crystal_symmetry(), log=null_out())
  shared.process(make_restraints=True)
  assert charges(shared).total == charges(model).total == 1
  assert charges(get_model(pdb_cys_symmetry)).total == 0
  model = get_model("".join(l + "\n" for l in pdb_cys_symmetry.splitlines()
                            if " HG " not in l))
  r = charges(model)
  assert (r.total, r.open_valences) == (0, [("SG", 1)]), \
    (r.total, r.charged, r.open_valences)
  assert charges(model, model_is_complete=True).total == -1
  lines = pdb_cys_symmetry.splitlines()
  text = [lines[0]]
  for chain, d in (("A", 2), ("B", -2)):
    for l in lines[1:]:
      if " HG " in l: continue
      text.append(l[:21] + chain + l[22:30] + "%8.3f" % (float(l[30:38]) + d)
                  + l[38:46] + "%8.3f" % (float(l[46:54]) + d) + l[54:])
  model = get_model("\n".join(text) + "\n")
  r = charges(model)
  assert (r.total, r.open_valences) == (0, [("SG", 1), ("SG", 1)]), \
    (r.total, r.charged, r.open_valences)
  assert charges(model, model_is_complete=True).total == -2
  model = get_model(pdb_act_special)
  assert charges(model, method="template_free").total == -1


def test_electrons_engine():
  """electrons.run(engine="formal_charges") gives the formal_charges
  total, or with return_formal_charges its charges in the interface of
  electron_distribution (electrons per i_seq, get_charged_atoms,
  validate, show, which also lists the atoms that lack bonds, the units
  where the templates were taken over the atoms and conformers of
  different charge (not those of a water in A and B), conformer
  charges). It passes on extra_sigma_bonds, model_is_complete and method
  (paraquat is 0 by its atoms alone); given charges and multiplicities
  work with either engine; an unknown engine is a ValueError."""
  model = get_model(pdb_unl, stop_for_unknowns=False)
  extra = dict((i_seq_of(model, 1, n), 4) for n in ("C1", "C2", "C3"))
  assert electrons.run(model=model, engine="formal_charges",
                       extra_sigma_bonds=extra) == 0
  model = get_model(ccd_residue("ASP", ("HD2",)))
  assert electrons.run(model=model, engine="formal_charges") == -1
  result = electrons.run(model=model, engine="formal_charges",
                         return_formal_charges=True)
  od2 = i_seq_of(model, 1, "OD2")
  assert result.get_total_charge() == -1 and dict(result) == {od2: 1}
  assert [(a.name.strip(), e) for a, e in result.get_charged_atoms()] == \
    [("OD2", 1)], result.get_charged_atoms()
  assert result.validate(ignore_water=True, raise_if_error=False) == {}
  assert result.hierarchy is model.get_hierarchy()
  assert "OD2" in result.show() and "-1" in result.show(), result.show()
  cys = get_model(ccd_residue("CYS", ("HB2", "HG")))
  result = electrons.run(model=cys, engine="formal_charges",
                         return_formal_charges=True)
  shown = [l for l in result.show().splitlines() if " CB " in l]
  assert len(shown) == 1 and "lacks 1 bond" in shown[0], result.show()
  assert_sorry(lambda: electrons.run(model=cys, engine="formal_charges",
    model_is_complete=True), "CB lack(s) a bond")
  khj = get_model(ccd_residue("KHJ"), stop_for_unknowns=False)
  result = electrons.run(model=khj, engine="formal_charges",
                         return_formal_charges=True)
  assert "2 from residue templates, 0 from its atoms" in result.show(), \
    result.show()
  assert electrons.run(model=khj, engine="formal_charges",
                       method="template_free") == 0
  model = model_with_h(pdb_cys_zn)
  zn = [group_args(atom_selection="element ZN", charge=1)]
  assert electrons.run(model=model, engine="formal_charges",
    specific_atom_charges=zn) == charges(model).total - 1
  assert electrons.run(model=model, specific_atom_charges=zn) == \
    electrons.run(model=model) - 1
  tyr = get_model(ccd_residue("TYR", ("HH",)))
  for engine, selection in (("formal_charges", "name OH"),
                            ("legacy", "resname TYR")):
    doublet = [group_args(atom_selection=selection, multiplicity=2)]
    assert electrons.run(model=tyr, engine=engine) == -1, engine
    assert electrons.run(model=tyr, engine=engine,
                         specific_atom_multiplicities=doublet) == 0, engine
  asp = get_model(pdb_asp_altlocs)
  result = electrons.run(model=asp, engine="formal_charges",
                         return_formal_charges=True)
  assert result.get_conformer_charges() == {"A": 0, "B": -1}, \
    result.get_conformer_charges()
  assert "conformers: A 0, B -1" in result.show(), result.show()
  water = ccd_residue("HOH").splitlines()
  in_two = [l[:16] + altloc + l[17:] for altloc in "AB" for l in water[1:]]
  waters = electrons.run(model=get_model("\n".join(water[:1] + in_two) + "\n"),
    engine="formal_charges", return_formal_charges=True)
  assert waters.get_conformer_charges() == {"A": 0, "B": 0} and \
    "conformers" not in waters.show(), waters.show()
  differences = result.get_conformer_charge_differences()
  assert differences and differences == formal_charges.run(
    asp).get_conformer_charge_differences(), differences
  message = None
  try:
    electrons.run(model=model, engine="other")
  except ValueError as e:
    message = str(e)
  assert message is not None and "other" in message, message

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
    test_conformers()
    test_his_tautomers_in_altlocs()
    test_lys_h_and_d()
    test_h_and_d_pairs()
    test_unbonded_hydrogens()
    test_consensus_ties()
    test_consensus_templates_taken()
    test_consensus()
    test_template_free()
    test_given_charges_and_multiplicities()
    test_shared_atoms_and_symmetry()
    test_electrons_engine()
    print("OK")
