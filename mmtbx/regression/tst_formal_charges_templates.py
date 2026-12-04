"""
mmtbx.ligands.formal_charges_templates: bond orders from H, links, residue
and atom names, restraint files, template perception, missing templates.
"""
import os
from libtbx import group_args
from mmtbx.chemical_components import get_cif_dictionary
from mmtbx.hydrogens import capping
from mmtbx.ligands import formal_charges, formal_charges_templates
from mmtbx.regression.formal_charges_utils import get_model, model_with_h
from mmtbx.regression.formal_charges_utils import ccd_residue
from mmtbx.regression.formal_charges_utils import ccd_residue_with_h, charges
from mmtbx.regression.formal_charges_utils import i_seq_of, assert_sorry
from mmtbx.regression.formal_charges_utils import pdb_ala_ala_ala, pdb_unl
from mmtbx.regression.formal_charges_utils import chemical_components_present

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


# 1ejg C 21-23 (mmtbx/ligands/tst_electrons_altlocs.py): PRO 22 in A and
# SER 22 in B and C share the blank N; SER H, HB2, HB3 and HG added
pdb_two_residue_groups = """\
CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1
ATOM    386  N   THR A  21       4.056   9.404  -4.216  1.00  1.67           N
ATOM    387  CA  THR A  21       3.664  10.576  -3.461  1.00  1.43           C
ATOM    388  C   THR A  21       4.915  11.347  -3.001  1.00  1.58           C
ATOM    389  O   THR A  21       5.844  10.729  -2.478  1.00  2.25           O
ATOM    390  CB  THR A  21       2.932  10.113  -2.178  1.00  1.52           C
ATOM    391  OG1 THR A  21       1.964   9.124  -2.552  1.00  1.89           O
ATOM    392  CG2 THR A  21       2.280  11.274  -1.459  1.00  2.12           C
ATOM    393  H   THR A  21       3.676   8.507  -3.952  1.00  2.00           H
ATOM    394  HA  THR A  21       3.014  11.225  -4.064  1.00  1.71           H
ATOM    395  HB  THR A  21       3.666   9.650  -1.503  1.00  1.83           H
ATOM    396  HG1 THR A  21       2.092   8.329  -2.016  1.00  2.85           H
ATOM    397 HG21 THR A  21       1.606  11.800  -2.148  1.00  3.17           H
ATOM    398 HG22 THR A  21       3.056  11.968  -1.105  1.00  3.17           H
ATOM    399 HG23 THR A  21       1.706  10.898  -0.600  1.00  3.17           H
ATOM    400  N   PRO A  22       4.915  12.683  -3.102  1.00  1.83           N
ATOM    401  CA APRO A  22       6.042  13.429  -2.601  0.57  1.82           C
ATOM    402  C  APRO A  22       6.387  13.122  -1.160  0.57  1.66           C
ATOM    403  O  APRO A  22       5.480  13.006  -0.345  0.57  2.09           O
ATOM    404  CB APRO A  22       5.655  14.896  -2.744  0.57  2.86           C
ATOM    405  CG APRO A  22       4.661  14.854  -4.058  0.57  2.66           C
ATOM    406  CD APRO A  22       3.957  13.505  -3.910  0.57  2.27           C
ATOM    407  HA APRO A  22       6.915  13.244  -3.241  0.57  1.93           H
ATOM    408  HB2APRO A  22       5.112  15.266  -1.863  0.57  3.34           H
ATOM    409  HB3APRO A  22       6.516  15.539  -2.944  0.57  3.34           H
ATOM    410  HG2APRO A  22       3.919  15.683  -4.043  0.57  3.20           H
ATOM    411  HG3APRO A  22       5.214  14.903  -5.002  0.57  3.20           H
ATOM    412  HD2APRO A  22       2.984  13.625  -3.389  0.57  2.69           H
ATOM    413  HD3APRO A  22       3.752  13.060  -4.903  0.57  2.69           H
ATOM    414  CA BSER A  22       6.034  13.399  -2.687  0.21  1.55           C
ATOM    415  CA CSER A  22       6.112  13.653  -2.656  0.22  2.31           C
ATOM    416  C  BSER A  22       6.367  13.062  -1.223  0.21  2.92           C
ATOM    417  C  CSER A  22       6.354  13.275  -1.187  0.22  1.92           C
ATOM    418  O  BSER A  22       5.412  13.050  -0.345  0.21  1.87           O
ATOM    419  O  CSER A  22       5.636  12.705  -0.270  0.22  1.77           O
ATOM    420  CB BSER A  22       5.409  14.835  -2.876  0.21  2.60           C
ATOM    421  CB CSER A  22       5.605  15.097  -2.687  0.22  3.56           C
ATOM    422  OG BSER A  22       4.760  15.243  -1.635  0.21  2.11           O
ATOM    423  OG CSER A  22       6.750  15.771  -2.280  0.22  6.38           O
ATOM    424  HA BSER A  22       6.897  13.240  -3.349  0.21  4.26           H
ATOM    425  HA CSER A  22       7.013  13.518  -3.271  0.22  4.26           H
ATOM      0  HB2BSER A  22       6.212  15.538  -3.097  0.21  2.60           H
ATOM      0  HB3BSER A  22       4.657  14.787  -3.664  0.21  2.60           H
ATOM      0  HG BSER A  22       5.400  15.711  -1.077  0.21  2.60           H
ATOM      0  HB2CSER A  22       5.327  15.386  -3.700  0.22  3.56           H
ATOM      0  HB3CSER A  22       4.798  15.238  -1.968  0.22  3.56           H
ATOM      0  HG CSER A  22       7.281  16.002  -3.058  0.22  3.56           H
ATOM      0  H  BSER A  22       4.111  13.166  -3.476  0.21  1.55           H
ATOM      0  H  CSER A  22       4.091  13.116  -3.492  0.22  2.31           H
ATOM    426  N   GLU A  23       7.651  13.190  -0.860  1.00  1.86           N
ATOM    427  CA  GLU A  23       8.108  13.002   0.513  1.00  1.81           C
ATOM    428  C   GLU A  23       7.394  13.968   1.459  1.00  1.66           C
ATOM    429  O   GLU A  23       7.064  13.585   2.589  1.00  1.97           O
ATOM    430  CB  GLU A  23       9.620  13.168   0.681  1.00  2.12           C
ATOM    431  CG AGLU A  23      10.459  12.148  -0.048  0.58  2.73           C
ATOM    432  CG BGLU A  23      10.414  11.969   0.088  0.42  1.79           C
ATOM    433  CD AGLU A  23      11.942  12.208   0.242  0.58  4.60           C
ATOM    434  CD BGLU A  23      11.911  12.048   0.452  0.42  2.33           C
ATOM    435  OE1AGLU A  23      12.418  13.330   0.541  0.58  7.57           O
ATOM    436  OE1BGLU A  23      12.430  13.113   0.795  0.42  2.70           O
ATOM    437  OE2AGLU A  23      12.629  11.211   0.128  0.58  7.42           O
ATOM    438  OE2BGLU A  23      12.514  10.945   0.316  0.42  4.43           O
ATOM    439  H   GLU A  23       8.361  13.404  -1.574  1.00  2.23           H
ATOM    440  HA  GLU A  23       7.842  11.977   0.808  1.00  2.17           H
ATOM    441  HB2 GLU A  23       9.902  14.169   0.326  1.00  2.55           H
ATOM    442  HB3 GLU A  23       9.860  13.116   1.752  1.00  2.55           H
ATOM    443  HG2AGLU A  23      10.094  11.146   0.214  0.58  3.27           H
ATOM    444  HG2BGLU A  23       9.996  11.029   0.473  0.42  2.13           H
ATOM    445  HG3AGLU A  23      10.310  12.283  -1.128  0.58  3.27           H
ATOM    446  HG3BGLU A  23      10.306  11.966  -1.006  0.42  2.13           H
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


# sulfate as a user restraint file under a code the CCD does not have, deloc
# bonds and no charges
cif_sulfate = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
9QX 9QX sulfate ligand 5 5 .

data_comp_9QX
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
9QX S  S S
9QX O1 O OS
9QX O2 O OS
9QX O3 O OS
9QX O4 O OS
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
9QX S O1 deloc 1.47 0.02
9QX S O2 deloc 1.47 0.02
9QX S O3 deloc 1.47 0.02
9QX S O4 deloc 1.47 0.02
"""


pdb_sulfate = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  S   9QX A   1      10.000  10.000  10.000  1.00 20.00           S
HETATM    2  O1  9QX A   1      10.849  10.849  10.849  1.00 20.00           O
HETATM    3  O2  9QX A   1       9.151   9.151  10.849  1.00 20.00           O
HETATM    4  O3  9QX A   1       9.151  10.849   9.151  1.00 20.00           O
HETATM    5  O4  9QX A   1      10.849   9.151   9.151  1.00 20.00           O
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
  templates an enol (acetone 0, pyruvate -1), a 1,4-addition to fumarate
  0, phenanthroline with H on N1 +1. Stops: phenanthroline with H on N1
  (unless N1 is given +1) or both N, benzoquinone (PLQ) with H on both O,
  PLG with H on N and N1 (-1 with N and N1 given +1)."""
  r = charges(get_model(ccd_residue("SIN", ("H21", "H31"))))
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  text = ccd_residue("FUM") + (
    "HETATM   20 HX4  FUM A   1       0.510  -0.437   1.090  1.00 20.00"
    "           H\n"
    "HETATM   21 HX5  FUM A   1      -0.510   0.437  -1.090  1.00 20.00"
    "           H\n")
  r = charges(get_model(text, stop_for_unknowns=False))
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  for code, drop, added, expected in (
      ("ACN", ("H13",), {"HO": ("O", "C")}, (0, [])),
      ("PYR", ("HB3", "HXT"), {"HO3": ("O3", "CA")}, (-1, [("OXT", -1)])),
      ("FUM", (), {"HX5": ("C5", "C6"), "HO": ("O", "C")}, (0, [])),
      ("PHN", (), {"HN1": ("N1", "C4")}, (1, [("N1", 1)]))):
    text = ccd_residue_with_h(code, drop, added)
    r = charges(get_model(text, stop_for_unknowns=False), method="templates")
    assert (r.total, r.charged) == expected, (code, r.total, r.charged)
  model = get_model(ccd_residue_with_h("PHN", (), {"HN1": ("N1", "C4")}),
                    stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model), "PHN A 1 ",
    "1 from residue templates", "totals -1 or 1 tie")
  n1 = [group_args(atom_selection="name N1", charge=1)]
  assert charges(model, specific_atom_charges=n1).total == 1
  model = get_model(pdb_plg_aldimine, stop_for_unknowns=False)
  assert_sorry(lambda: formal_charges.run(model), "PLG B 2001",
               "the H of N and N1 make two protonations or a reduction")
  given = [group_args(atom_selection=f"name {n}", charge=1)
           for n in ("N1", "N")]
  assert charges(model, specific_atom_charges=given).total == -1
  for code, added, names in (
      ("PLQ", {"HO2": ("O2", "C2"), "HO5": ("O5", "C5")}, "O2 and O5"),
      ("PHN", {"HNA": ("N1", "C4"), "HNB": ("N10", "C7")}, "N1 and N10")):
    model = get_model(ccd_residue_with_h(code, (), added),
                      stop_for_unknowns=False)
    assert_sorry(lambda: formal_charges.run(model), f"{code} A 1",
                 f"the H of {names} make two protonations or a reduction")
  model = get_model(ccd_residue("BO3"))
  for method in ("consensus", "templates"):
    r = charges(model, extra_sigma_bonds={i_seq_of(model, 1, "B"): 1},
                method=method)
    assert (r.total, r.charged) == (-1, [("B", -1)]), \
      (method, r.total, r.charged)


def test_links():
  """Links take the place of template H and leaving atoms: a disulfide and
  ASN-NAG are 0 (each free end NH3+ and COO-), propanal on LYS NZ an
  imine (NZ+ with one H, 0 without); an H bond restraint is no bond
  (ALA-ALA-ALA +1)."""
  for text, total, charged in (
      (pdb_disulfide, 0, [("N", 1), ("N", 1), ("OXT", -1), ("OXT", -1)]),
      (pdb_asn_nag, 0, [("N", 1), ("OXT", -1)])):
    r = charges(model_with_h(text))
    assert (r.total, r.charged) == (total, charged), (r.total, r.charged)
  for drop, total, charged in ((("HZ2", "HZ3"), 1, [("NZ", 1)]),
                               (("HZ1", "HZ2", "HZ3"), 0, [])):
    r = charges(get_model(ccd_residue("LYS", drop) + pdb_cbg_on_lys))
    assert (r.total, r.charged) == (total, charged), \
      (drop, r.total, r.charged)
  from cctbx import geometry_restraints
  from cctbx.geometry_restraints.linking_class import linking_class
  model = get_model(pdb_ala_ala_ala)
  proxy = geometry_restraints.bond_simple_proxy(
    i_seqs=(i_seq_of(model, 1, "O"), i_seq_of(model, 3, "N")),
    distance_ideal=2.9, weight=1,
    origin_id=linking_class().get_origin_id("hydrogen bonds"))
  model.get_restraints_manager().geometry.add_new_hbond_restraints_in_place(
    proxies=[proxy], sites_cart=model.get_sites_cart())
  r = charges(model)
  assert (r.total, r.charged) == (1, [("N", 1)]), (r.total, r.charged)


def test_links_and_lost_atoms():
  """What a link stands for. On an atom short of a template neighbour and
  an H, the H (set_edits): the SG of a disulfide CYS without CB and the N
  of the PRO of THR-PRO-GLU cut to CB are in open_valences, the totals
  those of the whole models. A link gains one bond order at most (LYS NZ
  without H on a propanal C1 without its H: C1 in open_valences). An atom
  is recorded as charged for an H it lacks (ALA N with one H in a complete
  model), not where the H is an open valence. Beside a link, the lost one
  of two like atoms is the one the link stands for (formic acid without
  O2 on LYS NZ: an amide, 0), unless the link stands for an atom that
  leaves (DT with methanol on its OP3 site: -1 without OP1 or OP2)."""
  r = charges(get_model(ccd_residue("LYS", ("HZ2", "HZ3")) + pdb_fmt_on_lys))
  assert (r.total, r.charged, r.open_valences) == (0, [], []), \
    (r.total, r.charged, r.open_valences)
  for lost, charged, open_valences in (((), [("OP2", -1)], []),
                                       (("OP1",), [("OP2", -1)], [("P", 2)]),
                                       (("OP2",), [("OP1", -1)], [("P", 2)])):
    dt = ccd_residue("DT", ("OP3", "HOP3", "HOP2") + lost)
    r = charges(get_model(dt + pdb_moh_on_dt))
    assert (r.total, r.charged, r.open_valences) == (-1, charged,
      open_valences), (lost, r.total, r.charged, r.open_valences)
  whole = model_with_h(pdb_disulfide).model_as_pdb().splitlines()
  cut = [l for l in whole if l.startswith(("CRYST1", "ATOM")) and not (
    l[22:26].strip() == "128" and l[12:16].strip() in ("CB", "HB2", "HB3"))]
  r = charges(get_model("\n".join(cut) + "\n"))
  assert (r.total, r.open_valences) == (0, [("CA", 1), ("SG", 1)]), \
    (r.total, r.charged, r.open_valences)
  lys = ccd_residue("LYS", ("HZ1", "HZ2", "HZ3"))
  cbg = "\n".join(l for l in pdb_cbg_on_lys.splitlines()
                  if l[12:16].strip() != "H11") + "\n"
  r = charges(get_model(lys + cbg))
  assert (r.total, r.charged, r.open_valences) == (0, [], [("C1", 1)]), \
    (r.total, r.charged, r.open_valences)
  for complete, deprotonated in ((False, []), (True, ["N"])):
    model = get_model(ccd_residue("ALA", ("H2",)))
    context = formal_charges._model_context(model, None, None, None, complete)
    selected = [True] * context.size
    found = formal_charges_templates.solve(context, selected,
      formal_charges._hydrogen_parents(context, selected))[3]
    assert [context.names[i].strip() for i in sorted(found)] == \
      deprotonated, (complete, found)
  lines = pdb_two_residue_groups.splitlines()
  kept = [lines[0]]
  for l in lines[1:]:
    if (l.startswith("ATOM") and l[76:78].strip() != "H" and
        l[17:20] != "SER" and l[16] in " A"):
      kept.append(l[:16] + " " + l[17:54] + "  1.00" + l[60:])
  whole = model_with_h("\n".join(kept) + "\n").model_as_pdb().splitlines()
  cut = [l for l in whole if l.startswith(("CRYST1", "ATOM")) and not (
    l[17:20] == "PRO" and l[12:16].strip() in ("CG", "CD", "HG2", "HG3",
                                                "HD2", "HD3"))]
  expected = charges(get_model("\n".join(
    l for l in whole if l.startswith(("CRYST1", "ATOM"))) + "\n")).total
  r = charges(get_model("\n".join(cut) + "\n"))
  assert (r.total, r.open_valences) == (expected, [("C", 1), ("CB", 1),
    ("N", 1)]), (expected, r.total, r.charged, r.open_valences)


def test_residue_identity():
  """Residue identity. ASP A 1 and HOH A 1 are two residues (-1), with or
  without TER, also with the ASP side chain in altloc A and the water in
  B; the PRO and SER residue groups of 1ejg C 22, sharing the blank N,
  are one (-1 in each conformer); ALA 1 in altloc A and a DAL 1 bonded to
  it are two (+1)."""
  water = ccd_residue("HOH").split("\n", 1)[1]
  for separator in ("TER\n", ""):
    r = charges(get_model(ccd_residue("ASP", ("HD2",)) + separator + water))
    assert (r.total, r.charged) == (-1, [("OD2", -1)]), \
      (separator, r.total, r.charged)
  def altloc(line, label):
    return line[:16] + label + line[17:54] + "  0.50" + line[60:]
  asp = [altloc(l, "A") if l[12:16].strip() in ("CB", "CG", "OD1", "OD2",
         "HB2", "HB3") else l for l in ccd_residue("ASP", ("HD2",)).split("\n")]
  for separator in ("TER\n", ""):
    model = get_model("\n".join(asp) + separator + "\n".join(
      altloc(l, "B") for l in water.splitlines()) + "\n")
    assert formal_charges.run(model).get_total_charge() == -1, separator
  model = get_model(pdb_two_residue_groups)
  cuts = {i_seq_of(model, 21, "N"): 1, i_seq_of(model, 23, "C"): 1}
  result = formal_charges.run(model, extra_sigma_bonds=cuts)
  assert result.get_conformer_charges() == {"A": -1, "B": -1, "C": -1}, \
    result.get_conformer_charges()
  lines = []
  for l in pdb_ala_ala_ala.splitlines():
    if l[22:26] == "   1":
      l = l[:16] + "A" + l[17:]
    elif l[22:26] == "   2":
      l = l[:17] + "DAL A   1" + l[26:]
    lines.append(l)
  r = charges(get_model("\n".join(lines) + "\n"))
  assert (r.total, r.charged) == (1, [("N", 1)]), (r.total, r.charged)


def test_atom_names():
  """Old names map to the CCD: DA, G and DT with PDB v2 names (O1P, O2P,
  O3P, C5M) are -2 as with v3 names, ILE with CD for CD1 is -1, and the
  CNS name Gd takes the template of DG. DT without OP3 is -1 with its P
  in open_valences; as it is (model_is_complete=True) it stops: -2 by
  the templates (P-), 0 by its atoms. DT with C5M and without H71 has
  C5M in open_valences."""
  r = charges(get_model(ccd_residue("ILE", ("HXT",)).replace(" CD1 ILE",
    " CD  ILE")))
  assert (r.total, r.charged) == (-1, [("OXT", -1)]), (r.total, r.charged)
  for code in ("DA", "G", "DT"):
    v3 = ccd_residue(code, ("HOP2", "HOP3"))
    v2 = v3.replace(" OP1 ", " O1P ").replace(" OP2 ", " O2P ").replace(
      " OP3 ", " O3P ").replace(" C7  ", " C5M ")
    for text, names in ((v3, ["OP2", "OP3"]), (v2, ["O2P", "O3P"])):
      r = charges(get_model(text))
      assert (r.total, r.charged) == (-2, [(n, -1) for n in names]), \
        (code, r.total, r.charged)
  model = get_model(ccd_residue("DT", ("HOP2", "HOP3", "HO3'")))
  r = charges(model)
  assert (r.total, r.charged, r.open_valences) == (-2, [("OP2", -1),
    ("OP3", -1)], [("O3'", 1)]), (r.total, r.charged, r.open_valences)
  r = charges(model, model_is_complete=True)
  assert (r.total, r.charged) == (-3, [("O3'", -1), ("OP2", -1),
    ("OP3", -1)]), (r.total, r.charged)
  model = get_model(ccd_residue("DT", ("OP3", "HOP3", "HOP2")))
  r = charges(model)
  assert (r.total, r.charged, r.open_valences) == (-1, [("OP2", -1)],
    [("P", 1)]), (r.total, r.charged, r.open_valences)
  r = charges(model, method="templates", model_is_complete=True)
  assert (r.total, r.charged) == (-2, [("OP2", -1), ("P", -1)]), \
    (r.total, r.charged)
  assert_sorry(lambda: formal_charges.run(model, model_is_complete=True),
    "-2 from residue templates, 0 from its atoms")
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
  r = charges(get_model(v2.replace(" C7  ", " C5M ")))
  assert (r.total, r.charged, r.open_valences) == (-2, [("O2P", -1),
    ("O3P", -1)], [("C5M", 1)]), (r.total, r.charged, r.open_valences)


def test_covalent_addition():
  """SER OG added to the ketone C31 of FRW: C31 keeps four bonds and the C=O
  pi bond becomes the O32 oxyanion: -1, the cuts (SER N and C, FRW N26)
  given as extra_sigma_bonds, by the templates and the consensus."""
  model = get_model(pdb_ser_frw)
  cuts = dict((i_seq_of(model, resseq, n), 1)
              for resseq, n in ((195, "N"), (195, "C"), (246, "N26")))
  for method in ("consensus", "templates"):
    r = charges(model, extra_sigma_bonds=cuts, method=method)
    assert (r.total, r.charged) == (-1, [("O32", -1)]), \
      (method, r.total, r.charged)


def test_restraint_files():
  """User restraint files. Acetate under the CCD code ACT with deloc bonds
  is -1 by the file's template, also with a charge column or other H
  names; GeoStd chlorophyll is 0 (Mg2+, NB-, ND-), IAY with H named
  otherwise than the CCD 0. A thiazolium file of aromatic bonds and
  charge 0 fits no bond orders (templates stop, consensus +1); ALA in an
  in-chain file without charges (ZQA) has no template (ALA-ZQA-ALA +1).
  Acetic acid under ACT, without charges, is 0: an atom with H other than
  the CCD's takes the charge of its valence. The N of a first residue
  with one H, its file in the in-chain form (ZQA with a charge column,
  the same under ALA without), is in open_valences, and -1 in a complete
  model; with two H it is as its atoms are. A file with OXT and HXT is a
  peptide: ALA without them has C in open_valences, O neutral. A file of a
  nucleotide (GeoStd DT as QDT) has OP3 and HO3' leave: without OP3 -1,
  P in open_valences, and O3' too without HO3'."""
  import libtbx.load_env
  cla = libtbx.env.find_in_repositories(
    relative_path=os.path.join("chem_data", "geostd", "c", "data_CLA.cif"),
    test=os.path.isfile)
  if cla is None:
    print("chem_data missing, skipping chlorophyll")
  else:
    with open(cla) as f:
      cif_cla = f.read()
    r = charges(get_model(ccd_residue("CLA"), cif_cla))
    assert (r.total, r.charged) == (0, [("MG", 2), ("NB", -1), ("ND", -1)]), \
      (r.total, r.charged)
  model = get_model(pdb_act, cif_act)
  r = charges(model)
  assert r.total == -1 and len(r.charged) == 1 and r.charged[0][1] == -1, \
    (r.total, r.charged)
  heavy = [a for a in model.get_hierarchy().atoms() if a.element.strip() != "H"]
  template, mapping = formal_charges_templates.template_library(
    model.get_mon_lib_srv()).get("ACT", tuple(a.name for a in heavy),
    tuple(a.element.strip() for a in heavy))
  assert template.key == ("restraint file", "ACT"), template.key
  assert sum(template.charges.values()) == -1, template.charges
  cif = cif_act.replace("type_energy\n",
                        "type_energy\n_chem_comp_atom.charge\n")
  for name in ("CH3 C CH3", "C   C C", "OXT O OC", "H1  H HCH3", "H2  H HCH3",
               "H3  H HCH3"):
    cif = cif.replace(f"ACT {name}\n", f"ACT {name} 0\n")
  cif = cif.replace("ACT O   O OC\n", "ACT O   O OC -1\n")
  r = charges(get_model(pdb_act, cif))
  assert r.total == -1, (r.total, r.charged)
  renamed = cif_act
  pdb = pdb_act
  for k in (1, 2, 3):
    renamed = renamed.replace(f"ACT H{k}  H HCH3", f"ACT HA{k} H HCH3")
    renamed = renamed.replace(f"ACT CH3 H{k}  single", f"ACT CH3 HA{k} single")
    pdb = pdb.replace(f"  H{k}  ACT", f"  HA{k} ACT")
  r = charges(get_model(pdb, renamed), method="templates")
  assert r.total == -1, (r.total, r.charged)
  acid = cif_act.replace("ACT H1  H HCH3\n",
                         "ACT H1  H HCH3\nACT HXT H HOH1\n")
  acid = acid.replace("ACT CH3 H1  single",
                      "ACT OXT HXT single 0.970 0.020\nACT CH3 H1  single")
  pdb = pdb_act + ("HETATM    8  HXT ACT A   1      23.120  18.920  20.000"
                   "  1.00 20.00           H\n")
  r = charges(get_model(pdb, acid), method="templates")
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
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
    r = charges(model)
    assert (r.total, r.charged, r.open_valences) == (0, [], [("C", 1),
      ("N", 1)]), (code, r.total, r.charged, r.open_valences)
    r = charges(model, model_is_complete=True,
                extra_sigma_bonds={i_seq_of(model, 1, "C"): 1})
    assert (r.total, r.charged, r.open_valences) == (-1, [("N", -1)], []), \
      (code, r.total, r.charged, r.open_valences)
    text = ccd_residue("ALA", ("OXT", "HXT")).replace("ALA", code)
    r = charges(get_model(text, cif))
    assert (r.total, r.charged, r.open_valences) == (0, [], [("C", 1)]), \
      (code, r.total, r.charged, r.open_valences)
  free = "\n".join(lines) + "\n"
  free = free.replace("ZQA O   O O 0\n", "ZQA O   O O 0\nZQA H2  H HNH1 0\n"
                      "ZQA OXT O OH1 0\nZQA HXT H HOH1 0\n")
  free = free.replace("ZQA C   O   double 1.231 0.020\n",
                      "ZQA C   O   double 1.231 0.020\n"
                      "ZQA N   H2  single 0.860 0.020\n"
                      "ZQA C   OXT single 1.330 0.020\n"
                      "ZQA OXT HXT single 0.970 0.020\n")
  text = ccd_residue("ALA", ("OXT", "HXT")).replace("ALA", "ZQA")
  r = charges(get_model(text, free))
  assert (r.total, r.charged, r.open_valences) == (0, [], [("C", 1)]), \
    (r.total, r.charged, r.open_valences)
  dt = libtbx.env.find_in_repositories(
    relative_path=os.path.join("chem_data", "geostd", "d", "data_DT.cif"),
    test=os.path.isfile)
  if dt is None:
    print("chem_data missing, skipping DT")
  else:
    with open(dt) as f:
      cif_qdt = f.read().replace("data_comp_DT", "data_comp_QDT").replace(
        "DT ", "QDT ").replace(" DT\n", " QDT\n")
    for drop, open_valences in (((), [("P", 1)]),
                                (("HO3'",), [("O3'", 1), ("P", 1)])):
      text = ccd_residue("DT", ("OP3", "HOP3", "HOP2") + drop).replace(
        " DT ", "QDT ")
      r = charges(get_model(text, cif_qdt))
      assert (r.total, r.charged, r.open_valences) == (-1, [("OP2", -1)],
        open_valences), (drop, r.total, r.charged, r.open_valences)
  model = get_model(pdb_thiazolium, cif_thiazolium)
  assert_sorry(lambda: formal_charges.run(model, method="templates"),
               "fit no bond orders")
  assert charges(model).total == 1
  r = charges(get_model(ccd_residue("IAY"), stop_for_unknowns=False))
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  text = "\n".join(l[:17] + "ZQA" + l[20:] if l[22:26] == "   2" else l
                   for l in pdb_ala_ala_ala.splitlines()) + "\n"
  model = get_model(text, cif_zqa)
  r = charges(model)
  assert (r.total, r.charged) == (1, [("N", 1)]), (r.total, r.charged)
  heavy = [a for a in model.get_hierarchy().atoms()
           if a.parent().resname == "ZQA" and a.element.strip() != "H"]
  template, reason = formal_charges_templates.template_library(
    model.get_mon_lib_srv()).get("ZQA", tuple(a.name for a in heavy),
    tuple(a.element.strip() for a in heavy))
  assert template is None and "no formal charges in the file" in reason, \
    reason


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


def test_template_perception():
  """make_template, bond orders perceived at the given charges:
  cyclopentadienide keeps C1-, SO4 and NO3 of unknown bond orders are -2
  and -1, a nitrobenzenesulfonate -1 (nitro N+), heme of unknown or
  aromatic bonds -4 (two N-), in-chain ASP -1 and ALA 0 with C and N
  open. Stops: no charges, or acetate charges that fit no bond orders or
  no valence. Atoms a CCD entry bonds to a metal take the charge of their
  bonds: CL1 NB- and ND- (no valence open), FCO C- and O+, a carbide C4-.
  The H that leave on polymerisation count on the atoms that stay,
  whichever atom a bond names first (ALA: one on N, none on OXT). The OXT
  of a peptide leaves without a flag, as do the OP3 and HO3' of a
  nucleotide; the CCD type says which (ALA, DT, U; ACT neither)."""
  def stops(atoms, bonds, text):
    message = None
    try:
      formal_charges_templates.make_template(("restraint file", "X"), atoms,
                                             bonds)
    except formal_charges_templates.template_error as e:
      message = str(e)
    assert message is not None and text in message, message
  def total(code, atoms, bonds):
    template = formal_charges_templates.make_template(
      ("restraint file", code), atoms, bonds)
    return sum(template.charges.values()), template
  ring = ["C1", "C2", "C3", "C4", "C5"]
  atoms = [(n, "C", "-1" if n == "C1" else "0") for n in ring]
  atoms += [("H" + n[1], "H", "0") for n in ring]
  bonds = [(ring[k], ring[(k + 1) % 5], "aromatic") for k in range(5)]
  bonds += [(n, "H" + n[1], 1) for n in ring]
  q, template = total("CPD", atoms, bonds)
  assert template.charges == dict((n, -1 if n == "C1" else 0) for n in ring), \
    template.charges
  for code, expected in (("SO4", -2), ("NO3", -1)):
    atoms, bonds = ccd_entries(code, unknown=("S", "N"))
    assert total(code, atoms, bonds)[0] == expected, code
    atoms, bonds = ccd_entries(code, unknown=("S", "N"), charges=None)
    stops(atoms, bonds, "no formal charges")
  atoms = [(n, e, "1" if n == "CH3" else "0") for n, e in (("CH3", "C"),
           ("C", "C"), ("O", "O"), ("OXT", "O"), ("H1", "H"), ("H2", "H"),
           ("H3", "H"))]
  bonds = [("CH3", "C", 1), ("C", "O", None), ("C", "OXT", None)]
  bonds += [("CH3", h, 1) for h in ("H1", "H2", "H3")]
  stops(atoms, bonds, "fit no bond orders")
  bonds[1:3] = [("C", "O", 2), ("C", "OXT", 1)]
  stops(atoms, bonds, "fits no valence")
  stops([(n, e, None) for n, e, q in atoms], bonds, "no formal charges")
  ring = ["C1", "C2", "C3", "C4", "C5", "C6"]
  atoms = [(n, "C", "0") for n in ring] + [("S", "S", "0"), ("N", "N", "0")]
  atoms += [(f"O{k}", "O", "-1" if k == 1 else "0") for k in range(1, 6)]
  atoms += [(f"H{n[1]}", "H", "0") for n in ("C2", "C3", "C5", "C6")]
  bonds = [(ring[k], ring[(k + 1) % 6], "aromatic") for k in range(6)]
  bonds += [("C1", "S", 1), ("C4", "N", 1), ("N", "O4", 2), ("N", "O5", 2)]
  bonds += [("S", f"O{k}", None) for k in (1, 2, 3)]
  bonds += [(n, f"H{n[1]}", 1) for n in ("C2", "C3", "C5", "C6")]
  q, template = total("NBS", atoms, bonds)
  assert (q, template.charges["N"]) == (-1, 1), template.charges
  hem = [a.atom_id for a in get_cif_dictionary("HEM")["_chem_comp_atom"]
         if a.type_symbol != "H"]
  for aromatic in (False, True):
    atoms, bonds = ccd_entries("HEM", ("H2A", "H2D"),
      () if aromatic else hem, aromatic)
    q, template = total("HEM", atoms, bonds)
    assert q == -4, (aromatic, template.charges)
    assert sum(template.charges[n] for n in ("NA", "NB", "NC", "ND")) == -2, \
      (aromatic, template.charges)
    atoms, bonds = ccd_entries("HEM", ("H2A", "H2D"),
      () if aromatic else hem, aromatic, None)
    stops(atoms, bonds, "no formal charges")
  for code, drop, unknown, given, expected in (
      ("ASP", ("OXT", "HXT", "H2", "HD2"), ("OD1", "OD2"), {"OD2": "-1"}, -1),
      ("ALA", ("OXT", "HXT", "H2"), ("O",), {}, 0)):
    atoms, bonds = ccd_entries(code, drop, unknown, charges=given)
    q, template = total(code, atoms, bonds)
    assert q == expected, (code, template.charges)
    assert [n for n, v in sorted(template.open_valences.items()) if v] == \
      ["C", "N"], (code, template.open_valences)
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
  atoms, bonds = ccd_entries("ALA")
  for bond_list in (bonds, [(b, a, order) for a, b, order in bonds]):
    template = formal_charges_templates.make_template(("CCD", "ALA"), atoms,
      bond_list, leaving=set(["H2", "OXT", "HXT"]))
    assert (template.leaving_h["N"], template.leaving_h["OXT"],
            template.leaving) == (1, 0, set(["OXT"])), template.leaving_h
  for polymer, leaving in (("peptide", set(["OXT"])), (None, set())):
    template = formal_charges_templates.make_template(("CCD", "ALA"), atoms,
      bonds, polymer=polymer)
    assert template.leaving == leaving, (polymer, template.leaving)
  template = formal_charges_templates.make_template(("CCD", "DT"),
    *ccd_entries("DT"), polymer="nucleotide")
  assert (template.leaving, template.leaving_h["O3'"]) == (set(["OP3"]), 1), \
    (template.leaving, template.leaving_h)
  for code, polymer in (("ALA", "peptide"), ("DT", "nucleotide"),
                        ("U", "nucleotide"), ("ACT", None)):
    found = formal_charges_templates._ccd_entries(code)[3]
    assert found == polymer, (code, found)


def test_no_template():
  """Residues without a template. Propane (UNL) is 0 with its bonds as
  extra_sigma_bonds, and stops when they give C1 three or five; with H
  and capping's bonds by distance it is 0. An atom of element X stops by
  the consensus and the templates. Sulfate (9QX) from a file without
  charges is -2 from its atoms; CO2 (9QY) from one stops for its lack of
  H, and is 0 with its charges given."""
  model = get_model(pdb_unl, stop_for_unknowns=False)
  extra = dict((i_seq_of(model, 1, n), 4) for n in ("C1", "C2", "C3"))
  r = charges(model, extra_sigma_bonds=extra)
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  extra[i_seq_of(model, 1, "C1")] = 3
  assert_sorry(lambda: formal_charges.run(model, extra_sigma_bonds=extra),
               "UNL A 1", "short of a valence")
  extra[i_seq_of(model, 1, "C1")] = 5
  assert_sorry(lambda: formal_charges.run(model, extra_sigma_bonds=extra),
               "UNL A 1", "bonds of C1 fit no valence")
  model = get_model(pdb_unl_h, stop_for_unknowns=False)
  extra = capping.extra_sigma_bonds(capping.find_dangling_atoms(model,
    guess_for_unknowns=True))
  r = charges(model, extra_sigma_bonds=extra)
  assert (r.total, r.charged) == (0, []), (r.total, r.charged)
  model = get_model(pdb_ala_ala_ala +
    "HETATM   41  O1  UNL B   2      12.000  12.000  12.000  1.00 20.00"
    "           O\n"
    "HETATM   42  X1  UNL B   2      13.400  12.000  12.000  1.00 20.00"
    "           X\n"
    "HETATM   43  H1  UNL B   2      11.100  12.000  12.000  1.00 20.00"
    "           H\n", stop_for_unknowns=False)
  for method in ("consensus", "templates"):
    assert_sorry(lambda: formal_charges.run(model, method=method),
                 "UNL B 2", "X1 of an element RDKit does not know")
  assert charges(get_model(pdb_sulfate, cif_sulfate)).total == -2
  model = get_model(pdb_co2, cif_co2)
  assert_sorry(lambda: formal_charges.run(model), "9QY A 1", "and no H")
  given = [group_args(atom_selection=f"name {n}", charge=0)
           for n in ("C", "O1", "O2")]
  assert charges(model, specific_atom_charges=given).total == 0

if __name__ == "__main__":
  if not chemical_components_present():
    print("chem_data/chemical_components missing, skipping")
  else:
    test_bond_orders()
    test_links()
    test_links_and_lost_atoms()
    test_residue_identity()
    test_atom_names()
    test_covalent_addition()
    test_restraint_files()
    test_template_perception()
    test_no_template()
    print("OK")
