"""
mmtbx.ligands.formal_charges_templates: bond orders from H, links, residue
and atom names, restraint files, template perception, missing templates.
"""
import os
import iotbx.cif
from mmtbx.chemical_components import get_cif_dictionary
from mmtbx.hydrogens import capping
from mmtbx.ligands import formal_charges, formal_charges_templates
from mmtbx.regression.formal_charges_utils import (
  assert_charges, assert_raises, assert_stops, bonded_model, ccd_residue,
  ccd_residue_with_h,
  charges, checked_residues, chemical_components_present, cif_sulfate, doublet,
  get_model, given_charge, i_seq_of, model_with_h, pdb_ala_ala_ala,
  pdb_sulfate, pdb_unl, restraint_cif)

# CYS 128 - CYS 232 disulfide, no H
pdb_disulfide = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A 128      20.467  17.512  18.745  1.00 11.73           N
ATOM      2  CA  CYS A 128      19.408  18.379  18.322  1.00 11.51           C
ATOM      3  C   CYS A 128      18.363  17.574  17.583  1.00 11.99           C
ATOM      4  O   CYS A 128      18.674  16.561  16.958  1.00 16.86           O
ATOM      5  OXT CYS A 128      17.169  17.942  17.608  1.00 11.99           O
ATOM      6  CB  CYS A 128      19.968  19.533  17.532  1.00 12.94           C
ATOM      7  SG  CYS A 128      21.122  20.540  18.463  1.00 12.36           S
ATOM      8  N   CYS A 232      19.014  22.068  22.852  1.00  4.75           N
ATOM      9  CA  CYS A 232      20.207  21.244  22.650  1.00  5.50           C
ATOM     10  C   CYS A 232      21.505  22.052  22.672  1.00  5.70           C
ATOM     11  O   CYS A 232      22.560  21.544  23.033  1.00  8.25           O
ATOM     12  OXT CYS A 232      21.489  23.250  22.316  1.00  5.70           O
ATOM     13  CB  CYS A 232      20.087  20.393  21.399  1.00  6.69           C
ATOM     14  SG  CYS A 232      19.969  21.413  19.863  1.00  7.70           S
"""


# ASN 114 - NAG 401, no H
pdb_asn_nag = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   ASN A 114      21.891  23.807  18.636  1.00  8.61           N
ATOM      2  CA  ASN A 114      22.241  23.467  19.985  1.00  9.29           C
ATOM      3  C   ASN A 114      23.611  23.952  20.437  1.00 10.96           C
ATOM      4  O   ASN A 114      24.057  23.663  21.528  1.00 15.40           O
ATOM      5  OXT ASN A 114      24.292  24.664  19.668  1.00 10.96           O
ATOM      6  CB  ASN A 114      22.069  21.988  20.335  1.00 11.35           C
ATOM      7  CG  ASN A 114      20.673  21.491  20.260  1.00 11.55           C
ATOM      8  OD1 ASN A 114      19.695  22.273  20.252  1.00 11.66           O
ATOM      9  ND2 ASN A 114      20.496  20.175  20.159  1.00 12.97           N
HETATM   10  C1  NAG A 401      19.225  19.596  20.144  1.00 13.79           C
HETATM   11  C2  NAG A 401      19.279  18.205  19.432  1.00 15.71           C
HETATM   12  C3  NAG A 401      17.827  17.650  19.434  1.00 17.70           C
HETATM   13  C4  NAG A 401      17.366  17.569  20.894  1.00 20.69           C
HETATM   14  C5  NAG A 401      17.395  19.019  21.500  1.00 21.37           C
HETATM   15  C6  NAG A 401      16.912  19.122  22.888  1.00 28.32           C
HETATM   16  C7  NAG A 401      20.719  18.030  17.433  1.00 17.48           C
HETATM   17  C8  NAG A 401      20.832  18.280  16.005  1.00 22.32           C
HETATM   18  N2  NAG A 401      19.575  18.463  18.023  1.00 15.00           N
HETATM   19  O3  NAG A 401      17.868  16.331  18.871  1.00 21.47           O
HETATM   20  O4  NAG A 401      16.001  17.117  20.883  1.00 25.59           O
HETATM   21  O5  NAG A 401      18.811  19.413  21.474  1.00 17.19           O
HETATM   22  O6  NAG A 401      17.687  18.343  23.765  1.00 38.39           O
HETATM   23  O7  NAG A 401      21.484  17.380  17.989  1.00 19.28           O
"""


# propanal (CBG) whose C1 bonds the NZ of a CCD LYS at ideal coordinates
# (an imine; CBG O1 absent)
pdb_cbg_on_lys = """\
HETATM   30  C1  CBG A   2      -5.795   0.334  -0.622  1.00 20.00           C
HETATM   31  C2  CBG A   2      -6.986  -0.293  -1.300  1.00 20.00           C
HETATM   32  C3  CBG A   2      -8.245  -0.018  -0.477  1.00 20.00           C
HETATM   33  H11 CBG A   2      -5.803   1.387  -0.380  1.00 20.00           H
HETATM   34  H21 CBG A   2      -6.833  -1.369  -1.382  1.00 20.00           H
HETATM   35  H22 CBG A   2      -7.103   0.135  -2.296  1.00 20.00           H
HETATM   36  H31 CBG A   2      -8.398   1.059  -0.395  1.00 20.00           H
HETATM   37  H32 CBG A   2      -9.106  -0.471  -0.967  1.00 20.00           H
HETATM   38  H33 CBG A   2      -8.128  -0.444   0.519  1.00 20.00           H
LINK         NZ  LYS A   1                 C1  CBG A   2     1555   1555  1.30
"""


# formic acid (FMT) whose C bonds the NZ of a CCD LYS at ideal coordinates
# (an amide; FMT O2 absent)
pdb_fmt_on_lys = """\
HETATM   30  C   FMT A   2      -5.795   0.334  -0.622  1.00 20.00           C
HETATM   31  O1  FMT A   2      -5.804   1.533  -0.347  1.00 20.00           O
HETATM   32  H   FMT A   2      -6.656  -0.120  -1.112  1.00 20.00           H
LINK         NZ  LYS A   1                 C   FMT A   2     1555   1555  1.30
"""


# methanol (MOH) whose O is on the OP3 site of a CCD DT at ideal
# coordinates (a phosphodiester, as in a chain)
pdb_moh_on_dt = """\
HETATM   40  C   MOH A   2      -5.095  -2.862   1.051  1.00 20.00           C
HETATM   41  O   MOH A   2      -3.912  -2.311   1.636  1.00 20.00           O
HETATM   42  H1  MOH A   2      -5.971  -2.362   1.463  1.00 20.00           H
HETATM   43  H2  MOH A   2      -5.068  -2.717  -0.029  1.00 20.00           H
HETATM   44  H3  MOH A   2      -5.148  -3.928   1.273  1.00 20.00           H
LINK         P    DT A   1                 O   MOH A   2     1555   1555  1.61
"""


# SER 195 OG of 3HGN added to the trifluoromethyl ketone C31 of FRW 246
# (neutron; FRW cut at N26)
pdb_ser_frw = """\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM   2965  N   SER A 195       6.896   2.647   1.073  1.00  5.51           N
ATOM   2966  CA  SER A 195       6.487   3.722   2.013  1.00  4.97           C
ATOM   2967  C   SER A 195       5.108   3.432   2.545  1.00  5.65           C
ATOM   2968  O   SER A 195       4.190   3.131   1.803  1.00  5.84           O
ATOM   2969  CB  SER A 195       6.378   5.028   1.252  1.00  5.36           C
ATOM   2970  OG  SER A 195       7.645   5.663   0.992  1.00  5.52           O
ATOM   2971  D   SER A 195       7.367   2.946   0.357  1.00  6.82           D
ATOM   2973  HA  SER A 195       7.119   3.895   2.801  1.00  3.28           H
ATOM   2974  HB2 SER A 195       5.930   4.814   0.398  1.00  4.84           H
ATOM   2975  HB3 SER A 195       5.790   5.650   1.742  1.00  5.17           H
HETATM 3841  N26 FRW A 246      10.036   6.870   0.638  1.00  6.34           N
HETATM 3842  C27 FRW A 246       9.733   5.669  -0.188  1.00  5.86           C
HETATM 3843  C28 FRW A 246      10.578   4.498   0.294  1.00  5.99           C
HETATM 3844  C29 FRW A 246      12.070   4.676   0.033  1.00  8.13           C
HETATM 3845  C30 FRW A 246      10.440   4.096   1.769  1.00  7.11           C
HETATM 3846  C31 FRW A 246       8.238   5.356  -0.351  1.00  5.32           C
HETATM 3847  O32 FRW A 246       7.973   4.197  -0.783  1.00  5.67           O
HETATM 3848  C33 FRW A 246       7.627   6.428  -1.291  1.00  7.81           C
HETATM 3849  F36 FRW A 246       7.764   7.711  -0.914  1.00  7.86           F
HETATM 3850  F34 FRW A 246       8.199   6.361  -2.519  1.00  8.27           F
HETATM 3851  F35 FRW A 246       6.329   6.253  -1.491  1.00  8.14           F
HETATM 3873 DN26 FRW A 246       9.948   6.927   1.590  1.00  7.23           D
HETATM 3874  H27 FRW A 246      10.188   5.897  -1.163  1.00  8.06           H
HETATM 3875  H28 FRW A 246      10.358   3.702  -0.411  1.00  5.75           H
HETATM 3876  H29 FRW A 246      12.325   4.921  -0.995  1.00  8.07           H
HETATM 3877 H29A FRW A 246      12.387   5.519   0.678  1.00 12.24           H
HETATM 3878 H29B FRW A 246      12.580   3.746   0.317  1.00  6.54           H
HETATM 3879  H30 FRW A 246      10.962   4.862   2.361  1.00  9.12           H
HETATM 3880 H30A FRW A 246       9.399   4.018   2.055  1.00  7.13           H
HETATM 3881 H30B FRW A 246      10.978   3.109   1.776  1.00  8.25           H
LINK         OG  SER A 195                 C31 FRW A 246     1555   1555  1.50
"""


# 2,3-dimethylthiazolium (mmtbx/ligands/tst_electrons_01.py), its user
# restraint file with aromatic ring bonds and charge 0 on every atom
pdb_thiazolium = """\
CRYST1   16.018   11.795   13.900  90.00  90.00  90.00 P 1
HETATM    1  C01 LIG A   1       5.361   5.910   7.544  1.00 20.00           C
HETATM    2  C02 LIG A   1       6.888   5.910   7.544  1.00 20.00           C
HETATM    3  C04 LIG A   1       9.411   5.910   7.976  1.00 20.00           C
HETATM    4  C06 LIG A   1      10.020   5.903   5.634  1.00 20.00           C
HETATM    5  C07 LIG A   1       7.744   5.910   6.455  1.00 20.00           C
HETATM    6  N05 LIG A   1       9.042   5.910   6.706  1.00 20.00           N
HETATM    7  S03 LIG A   1       7.954   5.910   8.900  1.00 20.00           S
HETATM    8 H011 LIG A   1       5.000   5.026   7.033  1.00 20.00           H
HETATM    9 H012 LIG A   1       5.000   6.795   7.033  1.00 20.00           H
HETATM   10 H013 LIG A   1       5.000   5.910   8.565  1.00 20.00           H
HETATM   11 H041 LIG A   1      10.424   5.910   8.359  1.00 20.00           H
HETATM   12 H061 LIG A   1      11.018   5.934   6.055  1.00 20.00           H
HETATM   13 H062 LIG A   1       9.905   5.000   5.046  1.00 20.00           H
HETATM   14 H063 LIG A   1       9.868   6.768   5.000  1.00 20.00           H
HETATM   15 H071 LIG A   1       7.366   5.910   5.440  1.00 20.00           H
"""


cif_thiazolium = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
LIG LIG thiazolium ligand 15 7 .

data_comp_LIG
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.charge
LIG C01  C CH3  0
LIG C02  C CR5  0
LIG S03  S S    0
LIG C04  C CR15 0
LIG N05  N NR5  0
LIG C06  C CH3  0
LIG C07  C CR15 0
LIG H011 H HCH3 0
LIG H012 H HCH3 0
LIG H013 H HCH3 0
LIG H041 H HCR5 0
LIG H061 H HCH3 0
LIG H062 H HCH3 0
LIG H063 H HCH3 0
LIG H071 H HCR5 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
LIG C02  C01 single   1.527 0.020
LIG S03  C02 aromatic 1.724 0.020
LIG C04  S03 aromatic 1.725 0.020
LIG N05  C04 aromatic 1.322 0.020
LIG C06  N05 single   1.452 0.020
LIG C07  N05 aromatic 1.322 0.020
LIG C02  C07 aromatic 1.385 0.020
LIG H011 C01 single   1.083 0.020
LIG H012 C01 single   1.083 0.020
LIG H013 C01 single   1.083 0.020
LIG H041 C04 single   1.083 0.020
LIG H061 C06 single   1.083 0.020
LIG H062 C06 single   1.083 0.020
LIG H063 C06 single   1.083 0.020
LIG H071 C07 single   1.083 0.020
"""


# 1ejg C 21-23 with PRO 22 (altloc A) only, without H
pdb_thr_pro_glu = """\
CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1
ATOM    386  N   THR A  21       4.056   9.404  -4.216  1.00  1.67           N
ATOM    387  CA  THR A  21       3.664  10.576  -3.461  1.00  1.43           C
ATOM    388  C   THR A  21       4.915  11.347  -3.001  1.00  1.58           C
ATOM    389  O   THR A  21       5.844  10.729  -2.478  1.00  2.25           O
ATOM    390  CB  THR A  21       2.932  10.113  -2.178  1.00  1.52           C
ATOM    391  OG1 THR A  21       1.964   9.124  -2.552  1.00  1.89           O
ATOM    392  CG2 THR A  21       2.280  11.274  -1.459  1.00  2.12           C
ATOM    400  N   PRO A  22       4.915  12.683  -3.102  1.00  1.83           N
ATOM    401  CA  PRO A  22       6.042  13.429  -2.601  1.00  1.82           C
ATOM    402  C   PRO A  22       6.387  13.122  -1.160  1.00  1.66           C
ATOM    403  O   PRO A  22       5.480  13.006  -0.345  1.00  2.09           O
ATOM    404  CB  PRO A  22       5.655  14.896  -2.744  1.00  2.86           C
ATOM    405  CG  PRO A  22       4.661  14.854  -4.058  1.00  2.66           C
ATOM    406  CD  PRO A  22       3.957  13.505  -3.910  1.00  2.27           C
ATOM    426  N   GLU A  23       7.651  13.190  -0.860  1.00  1.86           N
ATOM    427  CA  GLU A  23       8.108  13.002   0.513  1.00  1.81           C
ATOM    428  C   GLU A  23       7.394  13.968   1.459  1.00  1.66           C
ATOM    429  O   GLU A  23       7.064  13.585   2.589  1.00  1.97           O
ATOM    430  CB  GLU A  23       9.620  13.168   0.681  1.00  2.12           C
ATOM    431  CG  GLU A  23      10.459  12.148  -0.048  1.00  2.73           C
ATOM    433  CD  GLU A  23      11.942  12.208   0.242  1.00  4.60           C
ATOM    435  OE1 GLU A  23      12.418  13.330   0.541  1.00  7.57           O
ATOM    437  OE2 GLU A  23      12.629  11.211   0.128  1.00  7.42           O
"""


# propane with H without a restraint file
pdb_unl_h = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  C1  UNL A   1      21.189  20.478  19.985  1.00 20.00           C
HETATM    2  C2  UNL A   1      20.116  19.438  19.879  1.00 20.00           C
HETATM    3  C3  UNL A   1      18.722  19.992  20.061  1.00 20.00           C
HETATM    4  H1  UNL A   1      22.139  19.993  19.670  1.00 20.00           H
HETATM    5  H2  UNL A   1      21.058  21.362  19.360  1.00 20.00           H
HETATM    6  H3  UNL A   1      21.289  20.797  21.045  1.00 20.00           H
HETATM    7  H4  UNL A   1      20.285  18.729  20.730  1.00 20.00           H
HETATM    8  H5  UNL A   1      20.191  18.914  18.899  1.00 20.00           H
HETATM    9  H6  UNL A   1      18.097  19.276  20.652  1.00 20.00           H
HETATM   10  H7  UNL A   1      18.742  20.932  20.627  1.00 20.00           H
HETATM   11  H8  UNL A   1      18.172  20.089  19.092  1.00 20.00           H
"""


# acetate under the CCD code ACT, whose user restraint file has deloc C-O
# bonds and no formal charges
pdb_act = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  CH3 ACT A   1      20.000  20.000  20.000  1.00 20.00           C
HETATM    2  C   ACT A   1      21.520  20.000  20.000  1.00 20.00           C
HETATM    3  O   ACT A   1      22.150  21.080  20.000  1.00 20.00           O
HETATM    4  OXT ACT A   1      22.150  18.920  20.000  1.00 20.00           O
HETATM    5  H1  ACT A   1      19.640  21.030  20.000  1.00 20.00           H
HETATM    6  H2  ACT A   1      19.640  19.480  20.890  1.00 20.00           H
HETATM    7  H3  ACT A   1      19.640  19.480  19.110  1.00 20.00           H
"""


cif_act = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
ACT ACT acetate non-polymer 7 4 .

data_comp_ACT
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
ACT CH3 C CH3
ACT C   C C
ACT O   O OC
ACT OXT O OC
ACT H1  H HCH3
ACT H2  H HCH3
ACT H3  H HCH3
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
ACT CH3 C   single 1.520 0.020
ACT C   O   deloc  1.250 0.020
ACT C   OXT deloc  1.250 0.020
ACT CH3 H1  single 1.090 0.020
ACT CH3 H2  single 1.090 0.020
ACT CH3 H3  single 1.090 0.020
"""


# alanine as a user restraint file in the monomer library's in-chain form
# (no OXT, one H on N), under the code ZQA
cif_zqa = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
ZQA ZQA alanine L-peptide 10 5 .

data_comp_ZQA
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
ZQA N   N NH1
ZQA H   H HNH1
ZQA CA  C CH1
ZQA HA  H HCH1
ZQA CB  C CH3
ZQA HB1 H HCH3
ZQA HB2 H HCH3
ZQA HB3 H HCH3
ZQA C   C C
ZQA O   O O
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
ZQA N   H   single 0.860 0.020
ZQA N   CA  single 1.458 0.019
ZQA CA  HA  single 0.970 0.020
ZQA CA  CB  single 1.521 0.033
ZQA CB  HB1 single 0.970 0.020
ZQA CB  HB2 single 0.970 0.020
ZQA CB  HB3 single 0.970 0.020
ZQA CA  C   single 1.525 0.021
ZQA C   O   double 1.231 0.020
"""


# PLG B 2001 of 9O5G (neutron) with an H added on O3: a PLP aldimine with
# H on N, N1 (D29) and O3, one H on C4A
pdb_plg_aldimine = """\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
HETATM13096  N1  PLG B2001      15.595  10.340  13.284  1.00 17.19           N
HETATM13097  C2  PLG B2001      15.716  11.422  12.545  1.00 17.15           C
HETATM13098  C2A PLG B2001      16.470  11.434  11.271  1.00 17.48           C
HETATM13099  C3  PLG B2001      15.085  12.631  12.996  1.00 17.59           C
HETATM13100  O3  PLG B2001      15.215  13.664  12.286  1.00 19.78           O
HETATM13101  C4  PLG B2001      14.357  12.536  14.238  1.00 18.43           C
HETATM13102  C4A PLG B2001      13.738  13.721  14.706  1.00 21.06           C
HETATM13103  C5  PLG B2001      14.277  11.322  14.972  1.00 18.90           C
HETATM13104  C6  PLG B2001      14.913  10.228  14.456  1.00 18.73           C
HETATM13105  C5A PLG B2001      13.553  11.198  16.297  1.00 18.57           C
HETATM13106  OP4 PLG B2001      12.171  11.197  16.177  1.00 14.55           O
HETATM13107  P   PLG B2001      11.313  11.594  17.598  1.00  9.26           P
HETATM13108  OP1 PLG B2001      11.945  10.800  18.725  1.00 10.04           O
HETATM13109  OP2 PLG B2001       9.901  11.157  17.237  1.00 10.87           O
HETATM13110  OP3 PLG B2001      11.503  13.090  17.682  1.00 10.74           O
HETATM13111  C   PLG B2001      13.892  17.206  13.516  1.00 17.42           C
HETATM13112  O   PLG B2001      14.694  16.981  12.659  1.00 17.94           O
HETATM13113  OXT PLG B2001      13.365  18.252  13.799  1.00 17.31           O
HETATM13114  CA  PLG B2001      13.436  16.094  14.455  1.00 19.70           C
HETATM13115  N   PLG B2001      13.975  14.824  14.104  1.00 21.44           N
HETATM13116 H2A1 PLG B2001      17.275  12.174  11.322  1.00 14.95           H
HETATM13117 H2A2 PLG B2001      15.811  11.741  10.452  1.00 14.80           H
HETATM13118 H2A3 PLG B2001      16.896  10.456  11.044  1.00 14.55           H
HETATM13119 D4A1 PLG B2001      13.125  13.748  15.600  1.00 20.79           D
HETATM13120  H6  PLG B2001      14.924   9.258  14.926  1.00 20.99           H
HETATM13121 H5A1 PLG B2001      13.853  12.063  16.920  1.00 17.65           H
HETATM13122 H5A2 PLG B2001      13.897  10.293  16.819  1.00 15.99           H
HETATM13123  HA2 PLG B2001      13.733  16.357  15.478  1.00 19.62           H
HETATM13124  HA1 PLG B2001      12.338  16.017  14.416  1.00 20.73           H
HETATM13125  H   PLG B2001      14.585  14.801  13.284  1.00 20.85           H
HETATM13126  D29 PLG B2001      16.048   9.501  12.950  1.00 16.57           D
HETATM13127  HO3 PLG B2001      15.700  13.500  11.450  1.00 20.00           H
"""


# carbon dioxide as a user restraint file under a code the CCD does not
# have, with bond orders and no charges
cif_co2 = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
9QY 9QY co2 ligand 3 3 .

data_comp_9QY
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
9QY C  C C
9QY O1 O O
9QY O2 O O
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
9QY C O1 double 1.16 0.02
9QY C O2 double 1.16 0.02
loop_
_chem_comp_angle.comp_id
_chem_comp_angle.atom_id_1
_chem_comp_angle.atom_id_2
_chem_comp_angle.atom_id_3
_chem_comp_angle.value_angle
_chem_comp_angle.value_angle_esd
9QY O1 C O2 180.0 3.0
"""


pdb_co2 = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C   9QY A   1      10.000  10.000  10.000  1.00 20.00           C
HETATM    2  O1  9QY A   1      11.160  10.000  10.000  1.00 20.00           O
HETATM    3  O2  9QY A   1       8.840  10.000  10.000  1.00 20.00           O
"""


def test_bond_orders():
  """Missing and extra H set bond orders: succinate without two H and
  fumarate with two more are 0, boric acid with a fourth bond B-; by the
  templates an enol (acetone 0, its bonds C=C1 and C-O; pyruvate -1), a
  1,4-addition to fumarate 0, phenanthroline with H on N1 +1,
  dihydroxyacetone (2HA) with an H on its carbonyl C an alkoxide."""
  assert_charges(get_model(ccd_residue("SIN", ("H21", "H31"))), 0, [])
  text = ccd_residue("FUM") + (
    "HETATM   20 HX4  FUM A   1       0.510  -0.437   1.090  1.00 20.00"
    "           H\n"
    "HETATM   21 HX5  FUM A   1      -0.510   0.437  -1.090  1.00 20.00"
    "           H\n")
  assert_charges(get_model(text, stop_for_unknowns=False), 0, [])
  for code, drop, added, expected in (
      ("ACN", ("H13",), {"HO": ("O", "C")}, (0, [])),
      ("PYR", ("HB3", "HXT"), {"HO3": ("O3", "CA")}, (-1, [("OXT", -1)])),
      ("FUM", (), {"HX5": ("C5", "C6"), "HO": ("O", "C")}, (0, [])),
      ("PHN", (), {"HN1": ("N1", "C4")}, (1, [("N1", 1)])),
      ("2HA", (), {"HC2": ("C2", "O2")}, (-1, [("O2", -1)]))):
    text = ccd_residue_with_h(code, drop, added)
    assert_charges(get_model(text, stop_for_unknowns=False), *expected,
      method="templates")
  enol = get_model(ccd_residue_with_h("ACN", ("H13",), {"HO": ("O", "C")}),
                   stop_for_unknowns=False)
  assert checked_residues(enol, method="templates")[0][1] == (
    ("C", "C1", 2), ("C", "C2", 1), ("C", "O", 1))
  model = get_model(ccd_residue("BO3"))
  for method in ("consensus", "templates"):
    b = i_seq_of(model, 1, "B")
    assert_charges(model, -1, [("B", -1)], extra_sigma_bonds={b: 1},
      method=method)
    assert_stops(model, "BO3 A 1", "valence", extra_sigma_bonds={b: 2},
      method=method)


def test_extra_h_that_stop():
  """Extra H that stop: phenanthroline with H on N1 (unless N1 is given +1)
  or both N, benzoquinone (PLQ) with H on both O, PLG with H on N and N1 (-1
  with N and N1 given +1). The message on two H names the charges that
  settle them: 0 on one for the reduction, 1 on both for the two
  protonations."""
  model = get_model(ccd_residue_with_h("PHN", (), {"HN1": ("N1", "C4")}),
                    stop_for_unknowns=False)
  assert_stops(model, "PHN A 1 ", "1 from residue templates",
    "totals -1 or 1 tie")
  n1 = given_charge("name N1", 1)
  assert charges(model, specific_atom_charges=n1).total == 1
  model = get_model(pdb_plg_aldimine, stop_for_unknowns=False)
  assert_stops(model, "PLG B 2001",
    "the H of N and N1 make two protonations or a reduction")
  given = given_charge("name N1 or name N", 1)
  assert_charges(model, -1, specific_atom_charges=given)
  for code, added, names in (
      ("PLQ", {"HO2": ("O2", "C2"), "HO5": ("O5", "C5")}, "O2 and O5"),
      ("PHN", {"HNA": ("N1", "C4"), "HNB": ("N10", "C7")}, "N1 and N10")):
    model = get_model(ccd_residue_with_h(code, (), added),
                      stop_for_unknowns=False)
    first, second = names.split(" and ")
    assert_stops(model, f"{code} A 1", f"the H of {names} make two "
      f"protonations or a reduction, 2 charges apart (in "
      f"specific_atom_charges, 0 for {first} gives the reduction, 1 for both "
      f"the two protonations)")
    for name in (first, second):
      assert_charges(model, 0,
        specific_atom_charges=given_charge(f"name {name}", 0))
    assert_charges(model, 2, specific_atom_charges=given_charge(
      f"name {first} or name {second}", 1))


def test_more_bonds_than_the_template():
  """Bonds beyond the template's (extra_sigma_bonds), by the templates. One
  on the C of a carbonyl makes its O an anion (ACT -2), two stop. One on
  an O with its template's bonds makes it O+: each O of acetic acid, that of
  ethanol and an O of thiosulfate (THJ). Its multiple bond becomes single
  instead where the atom at the other end has an extra bond too (the N of a
  nitro group, P9P) or a C or N beyond it lacks an H: a tautomer of glyoxal
  (GXT, the other C), a nitrosamine (NSM, the CH3) and a hydroxamic acid (SD4,
  the N). The C of that bond still stops where it lacks an H itself (ACE
  without H and an H of CH3: C=CH3, C short of a bond)."""
  act = get_model(ccd_residue("ACT"), stop_for_unknowns=False)
  c = i_seq_of(act, 1, "C")
  assert_charges(act, -2, [("O", -1), ("OXT", -1)], extra_sigma_bonds={c: 1},
    method="templates")
  assert_stops(act, "C has 1 bond(s) more than its template allows",
    extra_sigma_bonds={c: 2}, method="templates")
  acy = get_model(ccd_residue("ACY"), stop_for_unknowns=False)
  assert_charges(acy, 2, [("O", 1), ("OXT", 1)], method="templates",
    extra_sigma_bonds={i_seq_of(acy, 1, "O"): 1, i_seq_of(acy, 1, "OXT"): 1})
  for code, drop, names, total, charged in (
      ("EOH", (), ("O",), 1, [("O", 1)]),
      ("GXT", ("H2",), ("O1",), 0, []),
      ("NSM", ("H11",), ("O1",), 0, []),
      ("THJ", (), ("O2",), -1, [("O2", 1), ("O3", -1), ("S2", -1)]),
      ("P9P", (), ("O06", "N05"), 0, [("N05", 1), ("O07", -1)]),
      ("SD4", ("H9",), ("OD1",), 0, [])):
    model = get_model(ccd_residue(code, drop), stop_for_unknowns=False)
    bonds = dict((i_seq_of(model, 1, name), 1) for name in names)
    assert_charges(model, total, charged, method="templates",
      extra_sigma_bonds=bonds)
  model = get_model(ccd_residue("ACE", ("H", "H1")), stop_for_unknowns=False)
  assert_stops(model, "ACE A 1: C lack(s) a bond", method="templates",
    extra_sigma_bonds={i_seq_of(model, 1, "O"): 1})


def test_links():
  """Links take the place of template H and leaving atoms: a disulfide and
  ASN-NAG are 0 (each free end NH3+ and COO-), propanal on LYS NZ an
  imine (NZ+ with one H, 0 without); an H bond restraint is no bond
  (ALA-ALA-ALA +1)."""
  for text, total, charged in (
      (pdb_disulfide, 0, [("N", 1), ("N", 1), ("OXT", -1), ("OXT", -1)]),
      (pdb_asn_nag, 0, [("N", 1), ("OXT", -1)])):
    assert_charges(model_with_h(text), total, charged)
  for drop, total, charged in ((("HZ2", "HZ3"), 1, [("NZ", 1)]),
                               (("HZ1", "HZ2", "HZ3"), 0, [])):
    assert_charges(get_model(ccd_residue("LYS", drop) + pdb_cbg_on_lys), total,
      charged)
  from cctbx import geometry_restraints
  from cctbx.geometry_restraints.linking_class import linking_class
  model = get_model(pdb_ala_ala_ala)
  proxy = geometry_restraints.bond_simple_proxy(
    i_seqs=(i_seq_of(model, 1, "O"), i_seq_of(model, 3, "N")),
    distance_ideal=2.9, weight=1,
    origin_id=linking_class().get_origin_id("hydrogen bonds"))
  model.get_restraints_manager().geometry.add_new_hbond_restraints_in_place(
    proxies=[proxy], sites_cart=model.get_sites_cart())
  assert_charges(model, 1, [("N", 1)])


def test_restraint_bonds():
  """Bonds between residues. A CH3 on O1 of glyoxal makes O1+ by the
  templates; by its atoms alone the total ties, so that the consensus stops.
  An amine N and the C of an ethane that lack H only do not become C=N: the
  C stops. An amine N without H on an atom of element X, which has no
  template, stops for the X. A methoxide on Zn2+ without a template is -1."""
  gxt = bonded_model(ccd_residue("GXT"), "O1", "MOH", "C", ("O", "HO"))
  assert_charges(gxt, 1, [("O1", 1)], method="templates")
  assert_stops(gxt, "totals -1 or 1 tie")
  amine = bonded_model(ccd_residue("LYS", ("HZ1", "HZ2", "HZ3")), "NZ", "EHN",
                       "C1", ("H1", "H2"))
  assert_stops(amine, "EHN A 2: C1 lack(s) a bond")
  amine = bonded_model(ccd_residue("LYS", ("HZ1", "HZ2", "HZ3")), "NZ", "UNX",
                       "UNK")
  assert_stops(amine, "UNK of an unknown element")
  kinds = dict((frozenset((b.atom_id_1, b.atom_id_2)), "deloc")
               for b in get_cif_dictionary("MOH")["_chem_comp_bond"])
  methoxide = ccd_residue("MOH", ("HO",)).replace(" MOH ", " 9QX ")
  assert_charges(bonded_model(methoxide, "O", "ZN", "ZN",
    cif_text=restraint_cif("MOH", "9QX", kinds)), 1,
    [("O", -1), ("ZN", 2)])


def test_links_and_lost_atoms():
  """What a link stands for. On an atom short of a template neighbour and an
  H, the H (set_edits): THR without CG2, HB and HG1, a methyl on its CB, stops
  for CB, which lacks CG2 and is no C=O. With the bonds of the missing atoms
  given, a disulfide CYS without CB and THR-PRO-GLU with its PRO cut to CB
  have the totals of the whole models. A link gains one bond order at most
  (LYS NZ without H on a propanal C1 without its H: C1 stops). Beside a link,
  the lost one of two like atoms is the one the link stands for (formic acid
  without O2 on LYS NZ: an amide, 0), unless the link stands for an atom that
  leaves (DT with methanol on its OP3 site: -1 without OP1 or OP2, the bonds
  of P given)."""
  assert_charges(get_model(ccd_residue("LYS", ("HZ2", "HZ3")) +
    pdb_fmt_on_lys), 0, [])
  assert_stops(bonded_model(ccd_residue("THR", ("CG2", "HG21", "HG22", "HG23",
    "HB", "HG1")), "CB", "MOH", "C", ("O", "HO")), "THR A 1: CB lack(s) a bond")
  for lost, charged, bonds in (((), [("OP2", -1)], 0),
                               (("OP1",), [("OP2", -1)], 2),
                               (("OP2",), [("OP1", -1)], 2)):
    dt = get_model(ccd_residue("DT", ("OP3", "HOP3", "HOP2") + lost) +
                   pdb_moh_on_dt)
    assert_charges(dt, -1, charged,
      extra_sigma_bonds={i_seq_of(dt, 1, "P"): bonds})
  whole = model_with_h(pdb_disulfide).model_as_pdb().splitlines()
  cut = [l for l in whole if l.startswith(("CRYST1", "ATOM")) and not (
    l[22:26].strip() == "128" and l[12:16].strip() in ("CB", "HB2", "HB3"))]
  model = get_model("\n".join(cut) + "\n")
  assert_charges(model, 0, extra_sigma_bonds=dict(
    (i_seq_of(model, 128, name), 1) for name in ("CA", "SG")))
  lys = ccd_residue("LYS", ("HZ1", "HZ2", "HZ3"))
  cbg = "\n".join(l for l in pdb_cbg_on_lys.splitlines()
                  if l[12:16].strip() != "H11") + "\n"
  assert_stops(get_model(lys + cbg), "C1 lack(s) a bond")
  whole = model_with_h(pdb_thr_pro_glu).model_as_pdb().splitlines()
  cut = [l for l in whole if l.startswith(("CRYST1", "ATOM")) and not (
    l[17:20] == "PRO" and l[12:16].strip() in ("CG", "CD", "HG2", "HG3",
                                                "HD2", "HD3"))]
  for lines, lacking in (
      ([l for l in whole if l.startswith(("CRYST1", "ATOM"))],
       ((23, "C"),)),
      (cut, ((23, "C"), (22, "CB"), (22, "N")))):
    model = get_model("\n".join(lines) + "\n")
    assert_charges(model, 0, extra_sigma_bonds=dict(
      (i_seq_of(model, resseq, name), 1) for resseq, name in lacking))


def test_solve():
  """What solve keeps besides the charges. The C=N of a link counts as two
  bonds of each atom in RDKit's check (LYS NZ with an H and propanal). An
  atom is recorded as charged for an H it lacks (ALA N with one H), not
  where a given bond or an unpaired electron takes the place of the H (TYR
  without HH and a doublet on OH)."""
  model = get_model(ccd_residue("LYS", ("HZ2", "HZ3")) + pdb_cbg_on_lys)
  others = {}
  for atoms, bonds in checked_residues(model):
    for name, element, n, charge in atoms:
      others[name] = n
  assert (others["NZ"], others["C1"]) == (3, 3), others
  model = get_model(ccd_residue("ALA", ("H2",)))
  for extra, deprotonated in (({i_seq_of(model, 1, "N"): 1}, []),
                              (None, ["N"])):
    context = formal_charges._model_context(model, extra, None, None)
    found = formal_charges_templates.solve(context,
      formal_charges._hydrogen_parents(context)).deprotonated
    assert [context.names[i].strip() for i in sorted(found)] == \
      deprotonated, (extra, found)
  tyr = get_model(ccd_residue("TYR", ("HH",)))
  for unpaired, deprotonated in ((None, ["OH"]), (doublet("name OH"), [])):
    context = formal_charges._model_context(tyr, None, None, unpaired)
    if unpaired:
      formal_charges._place_unpaired_electrons(context, "templates")
    found = formal_charges_templates.solve(context,
      formal_charges._hydrogen_parents(context)).deprotonated
    assert [context.names[i].strip() for i in sorted(found)] == \
      deprotonated, (unpaired, found)


def test_residue_identity():
  """Residue identity. ASP A 1 and HOH A 1 are two residues (-1), with or
  without TER, as are ALA 1 and a DAL 1 bonded to it (+1)."""
  water = ccd_residue("HOH").split("\n", 1)[1]
  for separator in ("TER\n", ""):
    assert_charges(get_model(ccd_residue("ASP", ("HD2",)) + separator + water),
      -1, [("OD2", -1)])
  lines = []
  for l in pdb_ala_ala_ala.splitlines():
    if l[22:26] == "   2":
      l = l[:17] + "DAL A   1" + l[26:]
    lines.append(l)
  assert_charges(get_model("\n".join(lines) + "\n"), 1, [("N", 1)])


def test_atom_names():
  """Old names map to the CCD: DA, G and DT with PDB v2 names (O1P, O2P, O3P,
  C5M) are -2 as with v3 names, ILE with CD for CD1 is -1, and the CNS name
  Gd takes the template of DG. DT without HO3' is -3. DT without OP3 stops for
  the bond P lacks, as a sulfate does without an O, and is -1 with the bond
  given. DT with C5M and without H71 stops for C5M."""
  r = assert_charges(get_model(ccd_residue("ILE", ("HXT",)).replace(" CD1 ILE",
    " CD  ILE")), -1, [("OXT", -1)])
  assert r.result.unchecked == [], r.result.unchecked
  for code in ("DA", "G", "DT"):
    v3 = ccd_residue(code, ("HOP2", "HOP3"))
    v2 = v3.replace(" OP1 ", " O1P ").replace(" OP2 ", " O2P ").replace(
      " OP3 ", " O3P ").replace(" C7  ", " C5M ")
    for text, names in ((v3, ["OP2", "OP3"]), (v2, ["O2P", "O3P"])):
      assert_charges(get_model(text), -2, [(n, -1) for n in names])
  model = get_model(ccd_residue("DT", ("HOP2", "HOP3", "HO3'")))
  assert_charges(model, -3, [("O3'", -1), ("OP2", -1), ("OP3", -1)])
  model = get_model(ccd_residue("DT", ("OP3", "HOP3", "HOP2")))
  assert_charges(model, -1, [("OP2", -1)],
    extra_sigma_bonds={i_seq_of(model, 1, "P"): 1})
  so3 = get_model(ccd_residue("SO4", ("O4",)), stop_for_unknowns=False)
  for method in ("templates", "consensus"):
    assert_stops(model, "P lack(s) a bond", method=method)
    assert_stops(so3, "S lack(s) a bond", method=method)
  heavy = [(a.atom_id.replace("'", "*").replace("OP", "O").replace("O1",
    "O1P").replace("O2", "O2P"), a.type_symbol.upper())
    for a in get_cif_dictionary("DG")["_chem_comp_atom"]
    if a.type_symbol != "H" and a.atom_id != "OP3"]
  template, mapping = formal_charges_templates.template_library(
    model.get_mon_lib_srv()).get("Gd", tuple(n for n, e in heavy),
    tuple(e for n, e in heavy))
  assert template.key == ("CCD", "DG"), mapping
  v2 = ccd_residue("DT", ("HOP2", "HOP3", "H71")).replace(" OP1 ", " O1P ")
  v2 = v2.replace(" OP2 ", " O2P ").replace(" OP3 ", " O3P ")
  assert_stops(get_model(v2.replace(" C7  ", " C5M ")), "C5M lack(s) a bond")


def test_entries_tried():
  """The entries tried for atoms none of them has: that of the residue and
  that of the DNA name it stands for (Gd), one for DG and for G, which stands
  for no one name. A name of one nucleotide (C5M for the C7 of DT) is not
  read in another residue (FMN)."""
  model = get_model(ccd_residue("ACT"))
  library = formal_charges_templates.template_library(model.get_mon_lib_srv())
  for name, atom, entries in (("Gd", "QX", ["Gd", "DG"]), ("DG", "QX", ["DG"]),
                              ("G", "QX", ["G"]), ("FMN", "C5M", ["FMN"])):
    template, reason = library.get(name, (atom,), ("C",))
    tried = [p.split()[-1] for p in reason.split("; ")
             if "not in the CCD entry" in p or "no CCD entry" in p]
    assert template is None and tried == entries, reason


def test_covalent_addition():
  """SER OG added to the ketone C31 of FRW: C31 keeps four bonds and the C=O
  pi bond becomes the O32 oxyanion: -1, the cuts (SER N and C, FRW N26)
  given as extra_sigma_bonds, by the templates and the consensus."""
  model = get_model(pdb_ser_frw)
  cuts = dict((i_seq_of(model, resseq, n), 1)
              for resseq, n in ((195, "N"), (195, "C"), (246, "N26")))
  for method in ("consensus", "templates"):
    assert_charges(model, -1, [("O32", -1)], extra_sigma_bonds=cuts,
      method=method)


def geostd_file(code):
  """Path of the GeoStd file of a residue name, None without one."""
  import libtbx.load_env
  return libtbx.env.find_in_repositories(relative_path=os.path.join(
    "chem_data", "geostd", code[0].lower(), f"data_{code}.cif"),
    test=os.path.isfile)


def test_restraint_file_without_charges():
  """A user restraint file without charges, of a name the CCD does not
  describe (LIG). With every bond order stated its charges are those of its
  bonds: paraquat is +2 and catechol drawn without its two H -2, both in
  disagreements (their atoms alone give 0); catechol without them against a
  file with them stops; G3P (a phosphate) is 0; nitrobenzene is 0 (N+, O-),
  drawn as in the CCD or with two N=O. The nitroxide MTN, whose O has an
  unpaired electron, stops: its bonds alone would make the O an anion."""
  hydroxyl = ("HO3", "HO4")
  for code, drop, total in (("KHJ", (), 2), ("CAQ", hydroxyl, -2)):
    model = get_model(ccd_residue(code, drop).replace(f" {code} ", " LIG "),
      restraint_cif(code, "LIG", drop=drop), stop_for_unknowns=False)
    for method in ("consensus", "templates"):
      assert_charges(model, total, method=method)
    r = charges(model)
    assert len(r.result.disagreements) == 1, r.result.disagreements
    assert r.result.unchecked == [], r.result.unchecked
  model = get_model(ccd_residue("G3P").replace(" G3P ", " LIG "),
    restraint_cif("G3P", "LIG"), stop_for_unknowns=False)
  assert charges(model, method="templates").total == 0
  model = get_model(ccd_residue("CAQ", hydroxyl).replace(" CAQ ", " LIG "),
    restraint_cif("CAQ", "LIG"), stop_for_unknowns=False)
  assert_stops(model,
    "-2 from residue templates, 0 from its atoms and bonds alone")
  model = get_model(ccd_residue("NBZ").replace(" NBZ ", " LIG "),
    restraint_cif("NBZ", "LIG"), stop_for_unknowns=False)
  assert charges(model, method="templates").total == 0
  kinds = {}
  for b in get_cif_dictionary("NBZ")["_chem_comp_bond"]:
    pair = frozenset((b.atom_id_1, b.atom_id_2))
    kinds[pair] = {"SING": "single", "DOUB": "double"}[b.value_order]
    if "N1" in pair and pair & set(("O1", "O2")):
      kinds[pair] = "double"
  model = get_model(ccd_residue("NBZ").replace(" NBZ ", " LIG "),
    restraint_cif("NBZ", "LIG", kinds), stop_for_unknowns=False)
  r = charges(model, method="templates")
  assert (r.total, sorted(q for n, q in r.charged)) == (0, [-1, 1]), \
    (r.total, r.charged)
  model = get_model(ccd_residue("MTN").replace(" MTN ", " LIG "),
    restraint_cif("MTN", "LIG"), stop_for_unknowns=False)
  assert_stops(model, "bond orders do not give them")


def test_restraint_file_without_orders():
  """A user restraint file without charges or bond orders (aromatic, deloc)
  gives no template: the total is that of the atoms alone and unchecked
  lists the unit (paraquat, 0); an alcohol O (ethanol) is not listed, a
  charged atom by itself is (the N+ of phenethylamine, the O- of ethanol
  without its H unless that charge is given)."""
  kinds = {}
  for b in get_cif_dictionary("KHJ")["_chem_comp_bond"]:
    pair = frozenset((b.atom_id_1, b.atom_id_2))
    kinds[pair] = "single"
    if str(b.pdbx_aromatic_flag).strip() == "Y":
      kinds[pair] = "aromatic"
  model = get_model(ccd_residue("KHJ").replace(" KHJ ", " LIG "),
    restraint_cif("KHJ", "LIG", kinds), stop_for_unknowns=False)
  r = charges(model)
  assert (r.total, len(r.result.unchecked)) == (0, 1), \
    (r.total, r.result.unchecked)
  text = r.result.unchecked[0]
  assert "LIG A 1 " in text and "0 from its atoms and bonds alone" in text \
    and "no formal charges in the file" in text, text
  kinds = {}
  for b in get_cif_dictionary("EOH")["_chem_comp_bond"]:
    kinds[frozenset((b.atom_id_1, b.atom_id_2))] = "deloc"
  model = get_model(ccd_residue("EOH").replace(" EOH ", " LIG "),
    restraint_cif("EOH", "LIG", kinds), stop_for_unknowns=False)
  r = charges(model)
  assert (r.total, r.result.unchecked) == (0, []), \
    (r.total, r.result.unchecked)
  assert_stops(model, "LIG A 1: no template", method="templates")
  model = get_model(ccd_residue("EOH", ("HO",)).replace(" EOH ", " LIG "),
    restraint_cif("EOH", "LIG", kinds), stop_for_unknowns=False)
  assert len(assert_charges(model, -1).result.unchecked) == 1
  r = assert_charges(model, -1,
    specific_atom_charges=given_charge("name O", -1))
  assert r.result.unchecked == [], r.result.unchecked
  kinds = {}
  for b in get_cif_dictionary("PEA")["_chem_comp_bond"]:
    kinds[frozenset((b.atom_id_1, b.atom_id_2))] = "deloc"
  model = get_model(ccd_residue("PEA").replace(" PEA ", " LIG "),
    restraint_cif("PEA", "LIG", kinds), stop_for_unknowns=False)
  r = assert_charges(model, 1, [("N", 1)])
  assert len([u for u in r.result.unchecked if u.startswith(
    "LIG A 1 N: 1 ")]) == 1, r.result.unchecked


def test_no_restraints():
  """A sulfate without restraints has no bonds in the model and stops, as
  does hydrogen peroxide, whose O have an H each; the O1 of the sulfate
  alone is -2 and listed in unchecked. With each charge given (O2-, S6+) the
  sulfate is -2. Trifluoroacetate, whose F have no bonds in the model, stops
  though it has a template. Hydrogen peroxide with its restraints is 0;
  where the model lacks the O-O bond of its template it is 0 by the
  template, with each O in disagreements (-1 by its bonds)."""
  model = get_model(pdb_sulfate, stop_for_unknowns=False)
  peroxide = get_model(ccd_residue("PEO").replace(" PEO ", " 9QX "),
                       stop_for_unknowns=False)
  for method in ("templates", "consensus"):
    assert_stops(model, "no bonds in the model on O1 O2 O3 O4 S",
      method=method)
    assert_stops(peroxide, "no bonds in the model on O1 O2", method=method)
  assert_charges(model, -2, specific_atom_charges=given_charge("element O", -2)
    + given_charge("element S", 6))
  o1 = [l for l in pdb_sulfate.splitlines() if l[12:16].strip() == "O1"]
  r = charges(get_model("\n".join(o1) + "\n", stop_for_unknowns=False))
  assert (r.total, len(r.result.unchecked)) == (-2, 1), \
    (r.total, r.result.unchecked)
  tfa = get_model(ccd_residue("TFA"), stop_for_unknowns=False)
  bond_table = capping.bond_table
  capping.bond_table = lambda *args, **kwargs: {}
  try:
    assert_stops(tfa, "TFA A 1 F1", "(the model has no bonds on it: give it "
      "restraints, or its charges in specific_atom_charges)")
  finally:
    capping.bond_table = bond_table
  peo = get_model(ccd_residue("PEO"), stop_for_unknowns=False)
  o_o = set(i_seq_of(peo, 1, name) for name in ("O1", "O2"))
  def without_o_o(*args, **kwargs):
    table = {}
    for i, bonded in bond_table(*args, **kwargs).items():
      table[i] = [j for j in bonded if set((i, j)) != o_o]
    return table
  assert_charges(peo, 0, [])
  capping.bond_table = without_o_o
  try:
    r = charges(peo)
  finally:
    capping.bond_table = bond_table
  assert r.total == 0 and len(r.result.disagreements) == 2 and all(
    "0 from residue templates, -1 from its atoms and bonds alone" in d
    for d in r.result.disagreements), (r.total, r.result.disagreements)


def test_restraint_files():
  """User restraint files. Acetate under the CCD code ACT with deloc bonds is
  -1 by the file's template, also with a charge column or other H names;
  GeoStd chlorophyll is 0 (Mg2+, NB-, ND-); IAY with H named otherwise than
  the CCD is 0."""
  cla = geostd_file("CLA")
  if cla is None:
    print("chem_data missing, skipping chlorophyll")
  else:
    with open(cla) as f:
      cif_cla = f.read()
    assert_charges(get_model(ccd_residue("CLA"), cif_cla), 0, [("MG", 2),
      ("NB", -1), ("ND", -1)])
  model = get_model(pdb_act, cif_act)
  r = charges(model)
  assert r.total == -1 and len(r.charged) == 1 and r.charged[0][1] == -1, \
    (r.total, r.charged)
  heavy = [a for a in model.get_hierarchy().atoms() if a.element.strip() != "H"]
  template = formal_charges_templates.template_library(
    model.get_mon_lib_srv()).get("ACT", tuple(a.name for a in heavy),
    tuple(a.element.strip() for a in heavy))[0]
  assert template.key == ("restraint file", "ACT"), template.key
  assert sum(template.charges.values()) == -1, template.charges
  cif = cif_act.replace("type_energy\n",
                        "type_energy\n_chem_comp_atom.charge\n")
  for name in ("CH3 C CH3", "C   C C", "OXT O OC", "H1  H HCH3", "H2  H HCH3",
               "H3  H HCH3"):
    cif = cif.replace(f"ACT {name}\n", f"ACT {name} 0\n")
  cif = cif.replace("ACT O   O OC\n", "ACT O   O OC -1\n")
  assert_charges(get_model(pdb_act, cif), -1, method="templates")
  renamed = cif_act
  pdb = pdb_act
  for k in (1, 2, 3):
    renamed = renamed.replace(f"ACT H{k}  H HCH3", f"ACT HA{k} H HCH3")
    renamed = renamed.replace(f"ACT CH3 H{k}  single", f"ACT CH3 HA{k} single")
    pdb = pdb.replace(f"  H{k}  ACT", f"  HA{k} ACT")
  assert_charges(get_model(pdb, renamed), -1, method="templates")
  assert_charges(get_model(ccd_residue("IAY"), stop_for_unknowns=False), 0, [])


def test_restraint_files_of_residues_in_chains():
  """The N of a first residue with one H, its file in the in-chain form (ZQA
  with a charge column, the same under ALA without), is -1, the bond of C
  given; with two H the residue is 0, and stops for C without that bond. A
  file with OXT and HXT is a peptide: ALA without them is 0 too, O neutral,
  and without HA stops for C and CA, which do not become C=C. In the file of
  a ligand OXT does not leave (acetate as 9QX without OXT and H1 stops for C
  alone). ALA in an in-chain file without charges (ZQA) has no template
  (ALA-ZQA-ALA +1)."""
  lines = []
  for line in cif_zqa.splitlines():
    if line.endswith("type_energy"):
      line += "\n_chem_comp_atom.charge"
    elif line.startswith("ZQA ") and len(line.split()) == 4:
      line += " 0"
    lines.append(line)
  for code, cif in (("ZQA", "\n".join(lines) + "\n"),
                    ("ALA", cif_zqa.replace("ZQA", "ALA"))):
    text = ccd_residue("ALA", ("H2", "OXT", "HXT")).replace("ALA", code)
    model = get_model(text, cif)
    assert_charges(model, -1, [("N", -1)],
      extra_sigma_bonds={i_seq_of(model, 1, "C"): 1})
    text = ccd_residue("ALA", ("OXT", "HXT")).replace("ALA", code)
    model = get_model(text, cif)
    assert_stops(model, f"{code} A 1: C lack(s) a bond")
    assert_charges(model, 0, [],
      extra_sigma_bonds={i_seq_of(model, 1, "C"): 1})
  free = "\n".join(lines) + "\n"
  free = free.replace("ZQA O   O O 0\n", "ZQA O   O O 0\nZQA H2  H HNH1 0\n"
                      "ZQA OXT O OH1 0\nZQA HXT H HOH1 0\n")
  free = free.replace("ZQA C   O   double 1.231 0.020\n",
                      "ZQA C   O   double 1.231 0.020\n"
                      "ZQA N   H2  single 0.860 0.020\n"
                      "ZQA C   OXT single 1.330 0.020\n"
                      "ZQA OXT HXT single 0.970 0.020\n")
  text = ccd_residue("ALA", ("OXT", "HXT")).replace("ALA", "ZQA")
  model = get_model(text, free)
  assert_charges(model, 0, [], extra_sigma_bonds={i_seq_of(model, 1, "C"): 1})
  text = ccd_residue("ALA", ("OXT", "HXT", "HA")).replace("ALA", "ZQA")
  assert_stops(get_model(text, free), "ZQA A 1: C CA lack(s) a bond")
  text = ccd_residue("ACT", ("OXT", "H1")).replace("ACT", "9QX")
  cif = restraint_cif("ACT", "9QX", charged=True).replace("9QX OXT O O 0",
                                                          "9QX OXT O O -1")
  assert_stops(get_model(text, cif, stop_for_unknowns=False),
               "9QX A 1: C lack(s) a bond")
  text = "\n".join(l[:17] + "ZQA" + l[20:] if l[22:26] == "   2" else l
                   for l in pdb_ala_ala_ala.splitlines()) + "\n"
  model = get_model(text, cif_zqa)
  assert_charges(model, 1, [("N", 1)])
  heavy = [a for a in model.get_hierarchy().atoms()
           if a.parent().resname == "ZQA" and a.element.strip() != "H"]
  template, reason = formal_charges_templates.template_library(
    model.get_mon_lib_srv()).get("ZQA", tuple(a.name for a in heavy),
    tuple(a.element.strip() for a in heavy))
  assert template is None and "no formal charges in the file" in reason, \
    reason


def test_restraint_file_of_a_nucleotide():
  """A file of a nucleotide (GeoStd DT as QDT) is the template of DT without
  OP3, which leaves in it: the model stops for the bond P lacks and is -1 with
  the bond given."""
  dt = geostd_file("DT")
  if dt is None:
    print("chem_data missing, skipping DT")
    return
  with open(dt) as f:
    cif_qdt = f.read().replace("data_comp_DT", "data_comp_QDT").replace(
      "DT ", "QDT ").replace(" DT\n", " QDT\n")
  text = ccd_residue("DT", ("OP3", "HOP3", "HOP2")).replace(" DT ", "QDT ")
  model = get_model(text, cif_qdt)
  assert_stops(model, "QDT A 1: P lack(s) a bond")
  assert_charges(model, -1, [("OP2", -1)],
    extra_sigma_bonds={i_seq_of(model, 1, "P"): 1})
  heavy = [a for a in model.get_hierarchy().atoms()
           if a.element.strip() != "H"]
  template, mapping = formal_charges_templates.template_library(
    model.get_mon_lib_srv()).get("QDT", tuple(a.name for a in heavy),
    tuple(a.element.strip() for a in heavy))
  assert (template.key, template.leaving) == (("restraint file", "QDT"),
                                              set(["OP3"])), template.leaving


def test_restraint_file_and_ccd_entry():
  """A file against the CCD entry of its code. What the file states stands:
  neutral paraquat under KHJ (the CCD's dication) is 0 with every charge and
  one bond typed coval, and with every bond order and no charge column; a file
  whose only atom without a charge is a metal (MBO, Hg ".") is taken as it is.
  Acetic acid under ACT, without charges, is 0, and acetate under ACY -1: an
  atom with H other than the CCD's takes the charge of its valence. HF2 has
  O3, which its CCD entry lacks: its GeoStd file is its template."""
  double = set(frozenset(p) for p in (("C10", "C6"), ("C4", "C3"),
    ("C8", "C12"), ("C7", "C11"), ("C9", "C5")))
  khj = get_cif_dictionary("KHJ")
  for charged, coval in ((True, True), (False, False)):
    kinds = {}
    for b in khj["_chem_comp_bond"]:
      pair = frozenset((b.atom_id_1, b.atom_id_2))
      kinds[pair] = "double" if pair in double else "single"
      if coval and pair == frozenset(("C14", "N2")):
        kinds[pair] = "coval"
    cif = restraint_cif("KHJ", "KHJ", kinds, charged)
    model = get_model(ccd_residue("KHJ"), cif,
                      stop_for_unknowns=False)
    for method in ("consensus", "templates"):
      assert_charges(model, 0, [], method=method)
  entries = ccd_entries("MBO", drop=("HZ2",), unknown=("OZ1", "OZ2"),
                        charges={"CE1": "-1", "OZ1": "-1", "HG": "."})
  filled = formal_charges_templates._filled_from_ccd("MBO", *entries)
  assert filled == entries, filled
  template = formal_charges_templates.make_template(
    ("restraint file", "MBO"), *filled)
  charged = sorted((n, q) for n, q in template.charges.items() if q)
  assert charged == [("CE1", -1), ("OZ1", -1)], charged
  acid = cif_act.replace("ACT H1  H HCH3\n",
                         "ACT H1  H HCH3\nACT HXT H HOH1\n")
  acid = acid.replace("ACT CH3 H1  single",
                      "ACT OXT HXT single 0.970 0.020\nACT CH3 H1  single")
  pdb = pdb_act + ("HETATM    8  HXT ACT A   1      23.120  18.920  20.000"
                   "  1.00 20.00           H\n")
  assert_charges(get_model(pdb, acid), 0, [], method="templates")
  acetate = get_model(ccd_residue("ACY", ("HXT",)),
    restraint_cif("ACY", "ACY", drop=("HXT",)), stop_for_unknowns=False)
  r = assert_charges(acetate, -1, [("OXT", -1)])
  assert r.result.unchecked == [], r.result.unchecked
  hf2 = geostd_file("HF2")
  if hf2 is None:
    print("chem_data missing, skipping HF2")
  else:
    atoms = iotbx.cif.reader(file_path=hf2).model()["comp_HF2"]
    columns = [atoms[f"_chem_comp_atom.{k}"]
               for k in ("atom_id", "type_symbol", "x", "y", "z")]
    text = "".join("HETATM%5d  %-3s HF2 A   1    %8.3f%8.3f%8.3f  1.00 20.00"
      "          %2s\n" % (k + 1, name, float(x), float(y), float(z), element)
      for k, (name, element, x, y, z) in enumerate(zip(*columns)))
    model = get_model(text)
    r = charges(model)
    assert (r.total, r.result.unchecked) == (-1, []), \
      (r.total, r.result.unchecked)
    heavy = [a for a in model.get_hierarchy().atoms()
             if a.element.strip() != "H"]
    template, mapping = formal_charges_templates.template_library(
      model.get_mon_lib_srv()).get("HF2", tuple(a.name for a in heavy),
      tuple(a.element.strip() for a in heavy))
    assert template.key == ("restraint file", "HF2"), template.key


def test_restraint_file_that_fits_no_orders():
  """A thiazolium file of aromatic bonds and charge 0: the templates stop,
  the consensus is +1."""
  model = get_model(pdb_thiazolium, cif_thiazolium)
  assert_stops(model, "fit its formal charges", method="templates")
  assert charges(model).total == 1


def test_filled_from_ccd():
  """What a restraint file without charges takes from the CCD entry of its
  name. The charges of ACT, whatever the names and bond types of its H; no
  charge where the file has a bond of unknown order that the entry lacks."""
  atoms, bonds = ccd_entries("ACT", charges=None)
  renamed = [("HX" if n == "H1" else n, e, q) for n, e, q in atoms]
  for swap in (False, True):
    entries = []
    for a, b, order in bonds:
      if b == "H1":
        b, order = "HX", None
      if swap:
        a, b = b, a
      entries.append((a, b, order))
    found = formal_charges_templates._filled_from_ccd("ACT", renamed, entries)
    assert dict((n, q) for n, e, q in found[0])["OXT"] == -1, found
  extra = bonds + [("CH3", "O", None)]
  found = formal_charges_templates._filled_from_ccd("ACT", atoms, extra)
  assert found == (atoms, extra), found


def ccd_entries(code, drop=(), unknown=(), aromatic=False, charges=True):
  """(atoms, bonds) of CCD entry code for make_template, without drop:
  order None for bonds to unknown, "aromatic" for flagged bonds if
  aromatic; charges True as in the entry, a dict (else "0") or None."""
  cif = get_cif_dictionary(code)
  atoms = []
  for a in cif["_chem_comp_atom"]:
    if a.atom_id in drop: continue
    q = a.charge
    if charges is not True:
      q = None
      if charges is not None:
        q = charges.get(a.atom_id, "0")
    atoms.append((a.atom_id, a.type_symbol, q))
  bonds = []
  for b in cif["_chem_comp_bond"]:
    if b.atom_id_1 in drop or b.atom_id_2 in drop: continue
    order = formal_charges_templates._bond_orders[b.value_order]
    if aromatic and str(b.pdbx_aromatic_flag).strip() == "Y":
      order = "aromatic"
    if b.atom_id_1 in unknown or b.atom_id_2 in unknown:
      order = None
    bonds.append((b.atom_id_1, b.atom_id_2, order))
  return atoms, bonds


def file_template(atoms, bonds):
  """(total charge, template) of the atoms and bonds of a restraint file."""
  template = formal_charges_templates.make_template(("restraint file", "X"),
                                                    atoms, bonds)
  return sum(template.charges.values()), template


def four_carbons(n_h, order):
  """(atoms, bonds) of four C in a row, C1 to C4 with n_h[0] to n_h[3] H and
  charges of 0, the outer bonds unknown and the middle one of the given
  order."""
  chain = ["C1", "C2", "C3", "C4"]
  atoms = [(n, "C", "0") for n in chain]
  bonds = [("C1", "C2", None), ("C2", "C3", order), ("C3", "C4", None)]
  for n, count in zip(chain, n_h):
    for k in range(count):
      atoms.append((f"H{n[1]}{k}", "H", "0"))
      bonds.append((n, f"H{n[1]}{k}", 1))
  return atoms, bonds


def assert_no_template(atoms, bonds, text):
  """Assert that file_template stops with text in its message."""
  assert_raises(formal_charges_templates.template_error,
                lambda: file_template(atoms, bonds), text)


def test_template_perception():
  """Bond orders perceived at the charges of a restraint file:
  cyclopentadienide keeps C1-, SO4 and NO3 of unknown bond orders are -2 and
  -1, a nitrobenzenesulfonate -1 (nitro N+), heme of unknown or aromatic
  bonds -4 (two N-), in-chain ASP -1 and ALA 0 with C and N open. The C1- of
  a cyclopentadienide stays with each C on an Fe. A single bond the file
  states in a ring of atoms that each have an aromatic bond can become double
  (a six-ring with C3-C4 and C6-C1 single and its other bonds aromatic); a
  stated order is held otherwise (benzene with C2-C3 double, or C1-C2
  single, and the other ring bonds unknown). The atoms of a stated single
  bond are solved together: a pyridinium carboxylate with every charge
  given as 0, its ring aromatic and its C-O bonds unknown, is N+ and O-."""
  ring = ["C1", "C2", "C3", "C4", "C5"]
  atoms = [(n, "C", "-1" if n == "C1" else "0") for n in ring]
  atoms += [("H" + n[1], "H", "0") for n in ring]
  bonds = [(ring[k], ring[(k + 1) % 5], "aromatic") for k in range(5)]
  bonds += [(n, "H" + n[1], 1) for n in ring]
  q, template = file_template(atoms, bonds)
  expected = dict((n, -1 if n == "C1" else 0) for n in ring)
  assert template.charges == expected, template.charges
  q, template = file_template(atoms + [("FE", "FE", "2")],
                              bonds + [(n, "FE", "metal") for n in ring])
  assert template.charges == expected, template.charges
  for code, expected in (("SO4", -2), ("NO3", -1)):
    atoms, bonds = ccd_entries(code, unknown=("S", "N"))
    assert file_template(atoms, bonds)[0] == expected, code
  ring = ["C1", "C2", "C3", "C4", "C5", "C6"]
  atoms = [(n, "C", "0") for n in ring] + [("S", "S", "0"), ("N", "N", "0")]
  atoms += [(f"O{k}", "O", "-1" if k == 1 else "0") for k in range(1, 6)]
  atoms += [(f"H{n[1]}", "H", "0") for n in ("C2", "C3", "C5", "C6")]
  bonds = [(ring[k], ring[(k + 1) % 6], "aromatic") for k in range(6)]
  bonds += [("C1", "S", 1), ("C4", "N", 1), ("N", "O4", 2), ("N", "O5", 2)]
  bonds += [("S", f"O{k}", None) for k in (1, 2, 3)]
  bonds += [(n, f"H{n[1]}", 1) for n in ("C2", "C3", "C5", "C6")]
  q, template = file_template(atoms, bonds)
  assert (q, template.charges["N"]) == (-1, 1), template.charges
  hem = [a.atom_id for a in get_cif_dictionary("HEM")["_chem_comp_atom"]
         if a.type_symbol != "H"]
  for aromatic in (False, True):
    atoms, bonds = ccd_entries("HEM", ("H2A", "H2D"),
      () if aromatic else hem, aromatic,
      dict((n, "-1") for n in ("NA", "NC", "O2A", "O2D")))
    q, template = file_template(atoms, bonds)
    assert q == -4, (aromatic, template.charges)
    assert sum(template.charges[n] for n in ("NA", "NB", "NC", "ND")) == -2, \
      (aromatic, template.charges)
  for code, drop, unknown, given, expected in (
      ("ASP", ("OXT", "HXT", "H2", "HD2"), ("OD1", "OD2"), {"OD2": "-1"}, -1),
      ("ALA", ("OXT", "HXT", "H2"), ("O",), {}, 0)):
    atoms, bonds = ccd_entries(code, drop, unknown, charges=given)
    q, template = file_template(atoms, bonds)
    assert q == expected, (code, template.charges)
    assert [n for n, v in sorted(template.open_valences.items()) if v] == \
      ["C", "N"], (code, template.open_valences)
  ring = [f"C{k}" for k in range(1, 7)]
  atoms = [(n, "C", "0") for n in ring] + [("H" + n[1], "H", "0") for n in ring]
  bonds = [(ring[k], ring[(k + 1) % 6], 1 if k in (2, 5) else "aromatic")
           for k in range(6)]
  bonds += [(n, "H" + n[1], 1) for n in ring]
  q, template = file_template(atoms, bonds)
  orders = [template.bonds[ring[k]][ring[(k + 1) % 6]] for k in range(6)]
  assert q == 0 and orders in ([1, 2, 1, 2, 1, 2], [2, 1, 2, 1, 2, 1]), orders
  for stated, order in ((1, 2), (0, 1)):
    bonds = [(ring[k], ring[(k + 1) % 6], order if k == stated else None)
             for k in range(6)]
    bonds += [(n, "H" + n[1], 1) for n in ring]
    q, template = file_template(atoms, bonds)
    orders = [template.bonds[ring[k]][ring[(k + 1) % 6]] for k in range(6)]
    assert (q, orders) == (0, [1, 2, 1, 2, 1, 2]), (stated, orders)
  ring = ["N1", "C2", "C3", "C4", "C5", "C6"]
  atoms = [(n, n[0], "0") for n in ring + ["C7", "O1", "O2", "C8"]]
  bonds = [(ring[k], ring[(k + 1) % 6], "aromatic") for k in range(6)]
  bonds += [("N1", "C8", 1), ("C3", "C7", 1), ("C7", "O1", None),
            ("C7", "O2", None)]
  for n, count in (("C2", 1), ("C4", 1), ("C5", 1), ("C6", 1), ("C8", 3)):
    for k in range(count):
      atoms.append((f"H{n[1]}{k}", "H", "0"))
      bonds.append((n, f"H{n[1]}{k}", 1))
  q, template = file_template(atoms, bonds)
  charged = sorted((n, c) for n, c in template.charges.items() if c)
  assert (q, template.bonds["C3"]["C7"]) == (0, 1), template.bonds["C3"]
  assert charged in ([("N1", 1), ("O1", -1)], [("N1", 1), ("O2", -1)]), charged


def test_nitro_group_without_charges():
  """A nitro group of deloc bonds without charges is N+ and one O-, with N+
  and an O- in the file these."""
  bonds = [("C1", "N1", 1), ("N1", "O1", None), ("N1", "O2", None)]
  bonds += [("C1", h, 1) for h in ("H1", "H2", "H3")]
  for given, expected in (({}, {"N1": 1, "O2": -1}),
                          ({"N1": "1", "O1": "-1"}, {"N1": 1, "O1": -1}),
                          ({"N1": "1", "O2": "-1"}, {"N1": 1, "O2": -1})):
    atoms = [(n, n[0], given.get(n, "0")) for n in ("C1", "N1", "O1", "O2",
                                                    "H1", "H2", "H3")]
    q, template = file_template(atoms, bonds)
    found = dict((n, q) for n, q in template.charges.items() if q)
    assert (q, found) == (0, expected), (given, found)


def test_template_perception_that_stops():
  """No template where a bond order is unknown or aromatic and the file has
  no charges (SO4, NO3, heme), nor where its charges fit no bond orders (a
  sulfate of charges 0, acetate with CH3 +1) or no valence; nor where no
  orders fit with a bond order the file states (four C with 2, 1, 1 and 2 H
  and the middle bond double, with 2, 0, 0 and 2 H and the middle bond
  triple, or with 3, 1, 1 and 3 H and the middle bond single, the others
  unknown). A stated single bond also stays single where only one of its
  atoms has an aromatic bond (the last four C with C1-C2 aromatic), and
  where it joins two aromatic rings in no ring of atoms with aromatic bonds
  (fulvalene, and fulvalene with a CH2 that bridges A2 and B2). The C- of a
  cyclopentadienide stays on the C the file gives it to."""
  for code, unknown in (("SO4", ("S",)), ("NO3", ("N",))):
    atoms, bonds = ccd_entries(code, unknown=unknown, charges=None)
    assert_no_template(atoms, bonds, "no formal charges")
  atoms, bonds = ccd_entries("HEM", ("H2A", "H2D"), aromatic=True,
                             charges=None)
  assert_no_template(atoms, bonds, "no formal charges")
  atoms, bonds = ccd_entries("SO4", unknown=("S",), charges={})
  assert_no_template(atoms, bonds, "fit its formal charges")
  atoms = [(n, e, "1" if n == "CH3" else "0") for n, e in (("CH3", "C"),
           ("C", "C"), ("O", "O"), ("OXT", "O"), ("H1", "H"), ("H2", "H"),
           ("H3", "H"))]
  bonds = [("CH3", "C", 1), ("C", "O", None), ("C", "OXT", None)]
  bonds += [("CH3", h, 1) for h in ("H1", "H2", "H3")]
  assert_no_template(atoms, bonds, "fit its formal charges")
  bonds[1:3] = [("C", "O", 2), ("C", "OXT", 1)]
  assert_no_template(atoms, bonds, "fits no valence")
  for n_h, order in (((2, 1, 1, 2), 2), ((2, 0, 0, 2), 3), ((3, 1, 1, 3), 1)):
    atoms, bonds = four_carbons(n_h, order)
    assert_no_template(atoms, bonds, "fit its formal charges")
  atoms, bonds = four_carbons((3, 1, 1, 3), 1)
  bonds[0] = ("C1", "C2", "aromatic")
  assert_no_template(atoms, bonds, "fit its formal charges")
  rings = [[f"{r}{k}" for k in range(1, 6)] for r in "AB"]
  atoms = [(n, "C", "0") for ring in rings for n in ring]
  bonds = [("A1", "B1", 1)]
  for ring in rings:
    bonds += [(ring[k], ring[(k + 1) % 5], "aromatic") for k in range(5)]
    for n in ring[1:]:
      atoms.append(("H" + n, "H", "0"))
      bonds.append((n, "H" + n, 1))
  assert_no_template(atoms, bonds, "fit its formal charges")
  atoms = [a for a in atoms if a[0] not in ("HA2", "HB2")]
  atoms += [("CX", "C", "0"), ("HX1", "H", "0"), ("HX2", "H", "0")]
  bonds = [b for b in bonds if b[1] not in ("HA2", "HB2")]
  bonds += [("A2", "CX", 1), ("B2", "CX", 1), ("CX", "HX1", 1),
            ("CX", "HX2", 1)]
  assert_no_template(atoms, bonds, "fit its formal charges")
  ring = [f"C{k}" for k in range(1, 6)]
  atoms = [(n, "C", "-1" if n == "C1" else "0") for n in ring]
  atoms += [("H" + n, "H", "0") for n in ring]
  bonds = [(ring[k], ring[(k + 1) % 5], None) for k in range(5)]
  bonds += [(n, "H" + n, 1) for n in ring]
  q, template = file_template(atoms, bonds)
  assert (q, template.charges["C1"]) == (-1, -1), template.charges


def test_aromatic_bonds():
  """Aromatic bonds are kekulized without a search: benzene has its template
  with a _unit_search_steps of 0."""
  ring = [f"C{k}" for k in range(1, 7)]
  atoms = [(n, "C", "0") for n in ring] + [("H" + n, "H", "0") for n in ring]
  bonds = [(ring[k], ring[(k + 1) % 6], "aromatic") for k in range(6)]
  bonds += [(n, "H" + n, 1) for n in ring]
  steps = formal_charges._unit_search_steps
  formal_charges._unit_search_steps = 0
  try:
    q, template = file_template(atoms, bonds)
  finally:
    formal_charges._unit_search_steps = steps
  orders = sorted(template.bonds["C1"].values())
  assert (q, orders) == (0, [1, 2]), template.bonds


def test_geostd_files():
  """GeoStd files with aromatic or deloc bonds beside other double bonds or
  charges have the charges of the files: EVM (a C- and P-O of deloc bonds),
  4YM (a C=O on a ring), 9PI (a chain of nine phosphates of deloc bonds),
  PTR (a phosphate with a P=O and two aromatic P-O)."""
  for code in ("EVM", "4YM", "9PI", "PTR"):
    path = geostd_file(code)
    if path is None:
      print("chem_data missing, skipping", code)
      continue
    block = iotbx.cif.reader(file_path=path).model()[f"comp_{code}"]
    atoms = [(n.strip(), e, q) for n, e, q in zip(*[
      block[f"_chem_comp_atom.{k}"] for k in ("atom_id", "type_symbol",
                                              "charge")])]
    bonds = [(a.strip(), b.strip(),
              formal_charges_templates._bond_orders.get(kind.upper()))
             for a, b, kind in zip(*[block[f"_chem_comp_bond.{k}"]
             for k in ("atom_id_1", "atom_id_2", "type")])]
    q, template = file_template(atoms, bonds)
    given = dict((n, round(float(q))) for n, e, q in atoms if float(q))
    found = dict((n, q) for n, q in template.charges.items() if q)
    assert found == given, (code, found, given)


def test_ccd_entry_without_charges():
  """A CCD entry of unknown charges takes those of its valences (the
  nitroxide MTN: O1-), nitrobenzene drawn with two N=O and one charge
  missing N+ and O-; without one that fits it has no template (ACT without
  an H; a C with five bonds, on an N with four). An atom without an element
  has none either; a D is an H."""
  def entry(atoms, bonds):
    template = formal_charges_templates.make_template(("CCD", "X"), atoms,
                                                      bonds)
    return dict((n, q) for n, q in template.charges.items() if q)
  found = entry(*ccd_entries("MTN", charges=None))
  assert found == {"O1": -1}, found
  atoms, bonds = ccd_entries("NBZ", charges={})
  atoms = [(n, e, None if n == "O1" else q) for n, e, q in atoms]
  bonds = [(a, b, 2 if set((a, b)) in ({"N1", "O1"}, {"N1", "O2"}) else order)
           for a, b, order in bonds]
  found = entry(atoms, bonds)
  assert found == {"N1": 1, "O2": -1}, found
  for entries, text in (
      (ccd_entries("ACT", drop=("H1",), charges=None), "no formal charge for"),
      (([("C1", "C", 0), ("N1", "N", 0), ("F1", "F", 0), ("F2", "F", 0),
         ("F3", "F", 0), ("F4", "F", 0), ("F5", "F", 0)],
        [("C1", "N1", 2), ("N1", "F1", 1), ("N1", "F2", 1), ("C1", "F3", 1),
         ("C1", "F4", 1), ("C1", "F5", 1)]), "no formal charge for C1"),
      (([("A", None, "0")], []), "A has no element")):
    assert_raises(formal_charges_templates.template_error,
                  lambda: entry(*entries), text)
  heavy_water = formal_charges_templates.make_template(("CCD", "DOD"),
    *ccd_entries("DOD"))
  assert heavy_water.n_h == {"O": 2}, heavy_water.n_h


def test_charges_from_bond_orders():
  """With every bond order and no charges, the charges of a restraint file
  are those of its bonds (acetate, -1, or the 0 it states for OXT; NCl3 and
  formaldoxime 0, borate -3, pyridine N-oxide drawn N=O N+ and O-, a C- with
  three bonds on an Fe), but there is no template where a C is short of a
  bond (acetate without an H) or a P has four (PO4 without O4): a residue in
  a chain. A bond to an atom the file lacks is left out, one of type metal is
  dative between any elements (hydroxide on ammonia)."""
  atoms, bonds = ccd_entries("ACT", charges=None)
  q, template = file_template(atoms, bonds)
  assert (q, template.charges["OXT"]) == (-1, -1), template.charges
  for bond in (("QQ", "C", 1), ("C", "QQ", 1)):
    assert file_template(atoms, bonds + [bond])[0] == -1, bond
  stated = [(n, e, "0" if n == "OXT" else q) for n, e, q in atoms]
  assert file_template(stated, bonds)[0] == 0
  ring = [("C2", "C3", 1), ("C3", "C4", 2), ("C4", "C5", 1), ("C5", "C6", 2),
          ("N1", "C2", 2), ("C6", "N1", 1), ("N1", "O1", 2)]
  ring += [(f"C{k}", f"H{k}", 1) for k in range(2, 7)]
  for names, bond_list, expected in (
      ("N1 CL1 CL2 CL3", [("N1", f"CL{k}", 1) for k in (1, 2, 3)], {}),
      ("C1 N1 O1 H1 H2 H3", [("C1", "N1", 2), ("N1", "O1", 1),
       ("O1", "H3", 1), ("C1", "H1", 1), ("C1", "H2", 1)], {}),
      ("B1 O1 O2 O3", [("B1", f"O{k}", 1) for k in (1, 2, 3)],
       {"O1": -1, "O2": -1, "O3": -1}),
      ("N1 C2 C3 C4 C5 C6 O1 H2 H3 H4 H5 H6", ring, {"N1": 1, "O1": -1}),
      ("C1 H1 H2 H3 FE1", [("C1", f"H{k}", 1) for k in (1, 2, 3)] +
       [("C1", "FE1", 1)], {"C1": -1}),
      ("O1 H1 N1 H2 H3 H4", [("O1", "H1", 1), ("O1", "N1", "metal")] +
       [("N1", f"H{k}", 1) for k in (2, 3, 4)], {"O1": -1})):
    q, template = file_template([(n, n.rstrip("123456"), None)
                                 for n in names.split()], bond_list)
    found = dict((n, c) for n, c in template.charges.items() if c)
    assert found == expected, (names, found)
  assert_no_template(atoms, [b for b in bonds if "H1" not in b],
                     "no formal charges")
  atoms, bonds = ccd_entries("PO4", ("O4",), charges=None)
  assert_no_template(atoms, bonds, "no formal charges")


def test_perception_of_groups():
  """The deloc bonds of an anion with aromatic rings (RR6 without its acid
  H, -6) are perceived group by group, and stop at _unit_search_steps."""
  # RR6 as an anion: its acid O and the =O of the same atom deloc
  neighbours = {}
  elements = dict((a.atom_id, a.type_symbol)
                  for a in get_cif_dictionary("RR6")["_chem_comp_atom"])
  for b in get_cif_dictionary("RR6")["_chem_comp_bond"]:
    for x, y in ((b.atom_id_1, b.atom_id_2), (b.atom_id_2, b.atom_id_1)):
      neighbours[x] = neighbours.get(x, []) + [y]
  acid_h, given, unknown = [], {}, []
  for n, others in sorted(neighbours.items()):
    centre = [x for x in others if elements[x] != "H"]
    if elements[n] != "O" or len(centre) != 1: continue
    oxygens = [x for x in neighbours[centre[0]] if elements[x] == "O"]
    if elements[centre[0]] not in ("P", "S") and len(oxygens) < 2: continue
    unknown.append(n)
    for x in others:
      if elements[x] == "H":
        acid_h.append(x)
        given[n] = "-1"
  atoms, bonds = ccd_entries("RR6", acid_h, unknown, True, given)
  assert len(given) == 6 and file_template(atoms, bonds)[0] == -6, given
  steps = formal_charges._unit_search_steps
  formal_charges._unit_search_steps = 1
  try:
    assert_no_template(atoms, bonds, "fit its formal charges")
  finally:
    formal_charges._unit_search_steps = steps


def test_template_atoms_on_metals():
  """Atoms an entry bonds to a metal take the charge of their bonds: CL1 NB-
  and ND- (no valence open), FCO C- and O+, a carbide C4-, a CO of unknown
  bond order C- and O+. An N-oxide drawn N=O on Zn is N+ and O-."""
  template = formal_charges_templates.make_template(("CCD", "CL1"),
    *ccd_entries("CL1"))
  pyrrole_n = [template.charges[n] for n in ("NA", "NB", "NC", "ND")]
  assert pyrrole_n == [0, -1, 0, -1], pyrrole_n
  assert not any(template.open_valences.values()), template.open_valences
  template = formal_charges_templates.make_template(("CCD", "FCO"),
    *ccd_entries("FCO"))
  ligands = [template.charges[n] for n in ("C1", "C2", "C3", "O3")]
  assert ligands == [-1, -1, -1, 1], ligands
  template = formal_charges_templates.make_template(("CCD", "CX"),
    [("FE", "FE", "0"), ("CX", "C", "0")], [("FE", "CX", 1)])
  assert template.charges == {"CX": -4}, template.charges
  q, template = file_template([("FE", "FE", "2"), ("C1", "C", "0"),
    ("O1", "O", "0")], [("C1", "FE", 1), ("C1", "O1", None)])
  assert template.charges == {"C1": -1, "O1": 1}, template.charges
  bonds = [("N1", "O1", 2), ("O1", "ZN", 1)]
  names = set(["N1", "O1", "ZN"])
  for k in (1, 2, 3):
    bonds.append(("N1", f"C{k}", 1))
    names.add(f"C{k}")
    for l in (1, 2, 3):
      bonds.append((f"C{k}", f"H{k}{l}", 1))
      names.add(f"H{k}{l}")
  q, template = file_template([(n, n.rstrip("123"), "0") for n in
                               sorted(names)], bonds)
  assert (template.charges["N1"], template.charges["O1"]) == (1, -1), \
    template.charges


def test_leaving_atoms():
  """The heavy atoms that leave on polymerisation are those of the entry
  (ALA: OXT, not its H). The OXT of a peptide leaves without a flag, as does
  the OP3 of a nucleotide; the CCD type says which (ALA, DT, U; ACT
  neither)."""
  atoms, bonds = ccd_entries("ALA")
  template = formal_charges_templates.make_template(("CCD", "ALA"), atoms,
    bonds, leaving=set(["H2", "OXT", "HXT"]))
  assert template.leaving == set(["OXT"]), template.leaving
  for polymer, leaving in (("peptide", set(["OXT"])), (None, set())):
    template = formal_charges_templates.make_template(("CCD", "ALA"), atoms,
      bonds, polymer=polymer)
    assert template.leaving == leaving, (polymer, template.leaving)
  template = formal_charges_templates.make_template(("CCD", "DT"),
    *ccd_entries("DT"), polymer="nucleotide")
  assert template.leaving == set(["OP3"]), template.leaving
  for code, polymer in (("ALA", "peptide"), ("DT", "nucleotide"),
                        ("U", "nucleotide"), ("ACT", None)):
    found = formal_charges_templates._ccd_entries(code)[3]
    assert found == polymer, (code, found)


def test_no_template():
  """Residues without a template. Propane (UNL) is 0 with its bonds as
  extra_sigma_bonds, also with an O for C3, and stops when they give C1 three
  or five; with H and capping's bonds by distance it is 0. Sulfate (9QX) from
  a file without charges is -2 from its atoms; CO2 (9QY) from one is 0 where
  it states the double bonds, else stops for its lack of H, and is 0 with its
  charges given."""
  model = get_model(pdb_unl, stop_for_unknowns=False)
  extra = dict((i_seq_of(model, 1, n), 4) for n in ("C1", "C2", "C3"))
  assert_charges(model, 0, [], extra_sigma_bonds=extra)
  ether = get_model(pdb_unl.replace("C3 ", "O3 ")[:-2] + "O\n",
                    stop_for_unknowns=False)
  assert_charges(ether, 0, [], extra_sigma_bonds={0: 4, 1: 4, 2: 2})
  extra[i_seq_of(model, 1, "C1")] = 3
  assert_stops(model, "UNL A 1", "no template", extra_sigma_bonds=extra)
  extra[i_seq_of(model, 1, "C1")] = 5
  assert_stops(model, "UNL A 1", "no template", extra_sigma_bonds=extra)
  model = get_model(pdb_unl_h, stop_for_unknowns=False)
  extra = capping.extra_sigma_bonds(capping.find_dangling_atoms(model,
    guess_for_unknowns=True))
  assert_charges(model, 0, [], extra_sigma_bonds=extra)
  assert charges(get_model(pdb_sulfate, cif_sulfate)).total == -2
  assert charges(get_model(pdb_co2, cif_co2)).total == 0
  model = get_model(pdb_co2, cif_co2.replace(" double ", " deloc "))
  assert_stops(model, "9QY A 1", "and no H")
  given = given_charge("resname 9QY", 0)
  assert charges(model, specific_atom_charges=given).total == 0


if __name__ == "__main__":
  if not chemical_components_present():
    print("chem_data/chemical_components missing, skipping")
  else:
    test_bond_orders()
    test_extra_h_that_stop()
    test_more_bonds_than_the_template()
    test_links()
    test_restraint_bonds()
    test_links_and_lost_atoms()
    test_solve()
    test_residue_identity()
    test_atom_names()
    test_entries_tried()
    test_covalent_addition()
    test_restraint_file_without_charges()
    test_restraint_file_without_orders()
    test_no_restraints()
    test_restraint_files()
    test_restraint_files_of_residues_in_chains()
    test_restraint_file_of_a_nucleotide()
    test_restraint_file_and_ccd_entry()
    test_restraint_file_that_fits_no_orders()
    test_filled_from_ccd()
    test_template_perception()
    test_nitro_group_without_charges()
    test_template_perception_that_stops()
    test_aromatic_bonds()
    test_geostd_files()
    test_ccd_entry_without_charges()
    test_charges_from_bond_orders()
    test_perception_of_groups()
    test_template_atoms_on_metals()
    test_leaving_atoms()
    test_no_template()
    print("OK")
