"""mmtbx.model.conformers: conformer_selections, the atoms of each
conformer, and conformer_models and conformer_model, a model of each, or
of one, without altlocs."""
import iotbx.cif
import iotbx.pdb
import mmtbx.model
from mmtbx.model.conformers import conformer_selections, conformer_models
from mmtbx.model.conformers import conformer_model
from libtbx.utils import null_out, Sorry

# ASP with a Na+ in altloc A 2.4 A from OD1 and a water in altloc B on the
# same site
pdb_str = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   ASP A   1      -0.317   1.688   0.066  1.00 20.00           N
ATOM      2  CA  ASP A   1      -0.470   0.286  -0.344  1.00 20.00           C
ATOM      3  C   ASP A   1      -1.868  -0.180  -0.029  1.00 20.00           C
ATOM      4  O   ASP A   1      -2.534   0.415   0.786  1.00 20.00           O
ATOM      5  CB  ASP A   1       0.539  -0.580   0.413  1.00 20.00           C
ATOM      6  CG  ASP A   1       1.938  -0.195   0.004  1.00 20.00           C
ATOM      7  OD1 ASP A   1       2.109   0.681  -0.810  1.00 20.00           O
ATOM      8  OD2 ASP A   1       2.992  -0.826   0.543  1.00 20.00           O
ATOM      9  OXT ASP A   1      -2.374  -1.256  -0.652  1.00 20.00           O
ATOM     10  H   ASP A   1      -0.928   2.289  -0.467  1.00 20.00           H
ATOM     11  H2  ASP A   1      -0.478   1.795   1.056  1.00 20.00           H
ATOM     12  HA  ASP A   1      -0.292   0.199  -1.416  1.00 20.00           H
ATOM     13  HB2 ASP A   1       0.419  -0.425   1.485  1.00 20.00           H
ATOM     14  HB3 ASP A   1       0.367  -1.630   0.176  1.00 20.00           H
HETATM   15 NA  A NA A 101       2.449   2.421  -2.427  0.60 20.00          NA1+
HETATM   16  O  BHOH A 201       2.449   2.421  -2.427  0.40 20.00           O
HETATM   17  H1 BHOH A 201       3.409   2.421  -2.427  0.40 20.00           H
HETATM   18  H2 BHOH A 201       2.209   3.351  -2.427  0.40 20.00           H
"""

# the Fe and the pyrrole N of 1a6m HEM 154, with its O2 (OXY 157) in
# altloc A and a water in altloc B on the site of O1
pdb_heme_oxy = """\
CRYST1   63.800   30.810   34.350  90.00 105.80  90.00 P 1 21 1
HETATM    1  NB  HEM A 154      13.664  26.679   6.009  1.00  6.82           N
HETATM    2  ND  HEM A 154      15.389  29.280   3.475  1.00  7.36           N
HETATM    3  NA  HEM A 154      14.784  29.263   6.257  1.00  7.42           N
HETATM    4  NC  HEM A 154      14.311  26.644   3.267  1.00  6.99           N
HETATM    5 FE   HEM A 154      14.515  27.975   4.750  1.00  6.87          FE
HETATM    6  O1 AOXY A 157      16.131  27.289   5.175  0.60  8.68           O
HETATM    7  O2 AOXY A 157      16.805  26.632   4.375  0.60 13.83           O
HETATM    8  O  BHOH A 900      16.131  27.289   5.175  0.40  8.68           O
"""

# 1ejg residues 21-23 with H: residue 22 is PRO in altloc A and SER in B
# and C, two residue groups that share the blank N; the H of the N is in
# B and C
pdb_1ejg_21_23 = """\
CRYST1   40.824   18.498   22.371  90.00  90.47  90.00 P 1 21 1
ATOM    400  N   THR A  21       4.056   9.404  -4.216  1.00  1.66           N
ATOM    401  CA  THR A  21       3.664  10.576  -3.461  1.00  1.42           C
ATOM    402  C   THR A  21       4.915  11.347  -3.001  1.00  1.58           C
ATOM    403  O   THR A  21       5.844  10.729  -2.478  1.00  2.24           O
ATOM    404  CB  THR A  21       2.932  10.113  -2.178  1.00  1.52           C
ATOM    405  OG1 THR A  21       1.964   9.124  -2.552  1.00  1.89           O
ATOM    406  CG2 THR A  21       2.280  11.274  -1.459  1.00  2.12           C
ATOM    407  H   THR A  21       3.693   8.677  -3.935  1.00  1.66           H
ATOM    408  HA  THR A  21       3.103  11.159  -3.997  1.00  1.42           H
ATOM    409  HB  THR A  21       3.562   9.731  -1.547  1.00  1.52           H
ATOM    410  HG1 THR A  21       2.138   8.394  -2.174  1.00  1.89           H
ATOM    411 HG21 THR A  21       1.631  11.701  -2.039  1.00  2.12           H
ATOM    412 HG22 THR A  21       1.829  10.958  -0.660  1.00  2.12           H
ATOM    413 HG23 THR A  21       2.952  11.926  -1.204  1.00  2.12           H
ATOM    414  N   PRO A  22       4.915  12.683  -3.102  1.00  1.83           N
ATOM    415  CA APRO A  22       6.042  13.429  -2.601  0.57  1.81           C
ATOM    416  C  APRO A  22       6.387  13.122  -1.160  0.57  1.66           C
ATOM    417  O  APRO A  22       5.480  13.006  -0.345  0.57  2.08           O
ATOM    418  CB APRO A  22       5.655  14.896  -2.744  0.57  2.86           C
ATOM    419  CG APRO A  22       4.661  14.854  -4.058  0.57  2.66           C
ATOM    420  CD APRO A  22       3.957  13.505  -3.910  0.57  2.27           C
ATOM    421  HA APRO A  22       6.806  13.247  -3.169  0.57  1.81           H
ATOM    422  HB2APRO A  22       5.190  15.207  -1.952  0.57  2.86           H
ATOM    423  HB3APRO A  22       6.439  15.444  -2.905  0.57  2.86           H
ATOM    424  HG2APRO A  22       4.029  15.589  -4.028  0.57  2.66           H
ATOM    425  HG3APRO A  22       5.179  14.895  -4.877  0.57  2.66           H
ATOM    426  HD2APRO A  22       3.114  13.608  -3.441  0.57  2.27           H
ATOM    427  HD3APRO A  22       3.806  13.100  -4.778  0.57  2.27           H
ATOM    428  CA BSER A  22       6.034  13.399  -2.687  0.21  1.55           C
ATOM    429  C  BSER A  22       6.367  13.062  -1.223  0.21  2.92           C
ATOM    430  O  BSER A  22       5.412  13.050  -0.345  0.21  1.87           O
ATOM    431  CB BSER A  22       5.409  14.835  -2.876  0.21  2.60           C
ATOM    432  OG BSER A  22       4.760  15.243  -1.635  0.21  2.11           O
ATOM    433  H  BSER A  22       4.230  13.094  -3.420  0.21  1.83           H
ATOM    434  HA BSER A  22       6.807  13.282  -3.261  0.21  1.55           H
ATOM    435  HB2BSER A  22       6.112  15.466  -3.095  0.21  2.60           H
ATOM    436  HB3BSER A  22       4.753  14.809  -3.590  0.21  2.60           H
ATOM    437  HG BSER A  22       4.463  14.569  -1.231  0.21  2.11           H
ATOM    438  CA CSER A  22       6.112  13.653  -2.656  0.22  2.31           C
ATOM    439  C  CSER A  22       6.354  13.275  -1.187  0.22  1.92           C
ATOM    440  O  CSER A  22       5.636  12.705  -0.270  0.22  1.77           O
ATOM    441  CB CSER A  22       5.605  15.097  -2.687  0.22  3.56           C
ATOM    442  OG CSER A  22       6.750  15.771  -2.280  0.22  6.38           O
ATOM    443  H  CSER A  22       4.213  13.052  -3.434  0.22  1.83           H
ATOM    444  HA CSER A  22       6.899  13.523  -3.207  0.22  2.31           H
ATOM    445  HB2CSER A  22       5.335  15.361  -3.580  0.22  3.56           H
ATOM    446  HB3CSER A  22       4.872  15.231  -2.065  0.22  3.56           H
ATOM    447  HG CSER A  22       6.567  16.293  -1.648  0.22  6.38           H
ATOM    448  N   GLU A  23       7.651  13.190  -0.860  1.00  1.86           N
ATOM    449  CA  GLU A  23       8.108  13.002   0.513  1.00  1.81           C
ATOM    450  C   GLU A  23       7.394  13.968   1.459  1.00  1.66           C
ATOM    451  O   GLU A  23       7.064  13.585   2.589  1.00  1.96           O
ATOM    452  CB  GLU A  23       9.620  13.168   0.681  1.00  2.12           C
ATOM    453  CG AGLU A  23      10.459  12.148  -0.048  0.58  2.73           C
ATOM    454  CD AGLU A  23      11.942  12.208   0.242  0.58  4.60           C
ATOM    455  OE1AGLU A  23      12.418  13.330   0.541  0.58  7.56           O
ATOM    456  OE2AGLU A  23      12.629  11.211   0.128  0.58  7.42           O
ATOM    457  H  AGLU A  23       8.280  13.344  -1.426  0.58  1.86           H
ATOM    458  HA AGLU A  23       7.901  12.085   0.753  0.58  1.81           H
ATOM    459  HB2AGLU A  23       9.872  14.043   0.347  0.58  2.12           H
ATOM    460  HB3AGLU A  23       9.833  13.099   1.625  0.58  2.12           H
ATOM    461  HG2AGLU A  23      10.151  11.263   0.201  0.58  2.73           H
ATOM    462  HG3AGLU A  23      10.345  12.282  -1.002  0.58  2.73           H
ATOM    463  CG BGLU A  23      10.414  11.969   0.088  0.42  1.79           C
ATOM    464  CD BGLU A  23      11.911  12.048   0.452  0.42  2.33           C
ATOM    465  OE1BGLU A  23      12.430  13.113   0.795  0.42  2.70           O
ATOM    466  OE2BGLU A  23      12.514  10.945   0.316  0.42  4.43           O
ATOM    467  H  BGLU A  23       8.285  13.389  -1.405  0.42  1.86           H
ATOM    468  HA BGLU A  23       7.901  12.085   0.753  0.42  1.81           H
ATOM    469  HB2BGLU A  23       9.904  13.975   0.223  0.42  2.12           H
ATOM    470  HB3BGLU A  23       9.829  13.232   1.626  0.42  2.12           H
ATOM    471  HG2BGLU A  23      10.057  11.140   0.443  0.42  1.79           H
ATOM    472  HG3BGLU A  23      10.334  11.978  -0.879  0.42  1.79           H
"""

# 1a6m residue 4 with H: GLU with its N, CA, C, O and H without altloc and
# its side chain in A and B, the H after the O
pdb_1a6m_4 = """\
CRYST1   63.800   30.810   34.350  90.00 105.80  90.00 P 1 21 1
ATOM     49  N   GLU A   4      -0.696  13.041  22.357  1.00 10.95           N
ATOM     50  CA  GLU A   4       0.324  13.366  23.335  1.00 11.34           C
ATOM     51  C   GLU A   4       1.454  12.362  23.271  1.00 10.71           C
ATOM     52  O   GLU A   4       2.652  12.739  23.385  1.00 10.83           O
ATOM     53  H   GLU A   4      -1.478  12.891  22.683  1.00 10.95           H
ATOM     54  CB AGLU A   4      -0.240  13.427  24.764  0.57 12.43           C
ATOM     55  CG AGLU A   4      -0.998  14.701  25.049  0.57 13.70           C
ATOM     56  CD AGLU A   4      -0.235  16.019  25.130  0.57 12.95           C
ATOM     57  OE1AGLU A   4       0.997  15.968  25.169  0.57 16.22           O
ATOM     58  OE2AGLU A   4      -0.894  17.080  25.119  0.57 12.43           O
ATOM     59  HA AGLU A   4       0.669  14.250  23.131  0.57 11.34           H
ATOM     60  HB2AGLU A   4      -0.848  12.682  24.894  0.57 12.43           H
ATOM     61  HB3AGLU A   4       0.495  13.369  25.394  0.57 12.43           H
ATOM     62  HG2AGLU A   4      -1.657  14.811  24.346  0.57 13.70           H
ATOM     63  HG3AGLU A   4      -1.441  14.590  25.905  0.57 13.70           H
ATOM     64  CB BGLU A   4      -0.348  13.314  24.713  0.43 12.28           C
ATOM     65  CG BGLU A   4       0.722  13.364  25.766  0.43 12.57           C
ATOM     66  CD BGLU A   4       1.620  14.595  25.723  0.43 12.08           C
ATOM     67  OE1BGLU A   4       1.176  15.696  25.424  0.43 11.14           O
ATOM     68  OE2BGLU A   4       2.821  14.287  25.928  0.43 12.02           O
ATOM     69  HA BGLU A   4       0.706  14.244  23.178  0.43 11.34           H
ATOM     70  HB2BGLU A   4      -0.939  14.075  24.823  0.43 12.28           H
ATOM     71  HB3BGLU A   4      -0.849  12.489  24.807  0.43 12.28           H
ATOM     72  HG2BGLU A   4       0.296  13.347  26.637  0.43 12.57           H
ATOM     73  HG3BGLU A   4       1.292  12.586  25.661  0.43 12.57           H
"""

# 1a6m GLY 5, to list the altloc B atoms of GLU 4 after it
gly_5 = """\
ATOM     74  N   GLY A   5       1.152  11.081  23.082  1.00 11.50           N
ATOM     75  CA  GLY A   5       2.196  10.084  23.022  1.00 11.46           C
ATOM     76  C   GLY A   5       3.092  10.319  21.831  1.00 10.28           C
ATOM     77  O   GLY A   5       4.331  10.166  21.921  1.00 10.90           O
ATOM     78  H   GLY A   5       0.354  10.774  22.987  1.00 11.50           H
ATOM     79  HA2 GLY A   5       2.732  10.123  23.829  1.00 11.46           H
ATOM     80  HA3 GLY A   5       1.801   9.201  22.947  1.00 11.46           H
"""

# a ligand the monomer library does not know, its O in altlocs A and B
zze_cif = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
ZZE ZZE ethanol non-polymer 9 3 .
data_comp_ZZE
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_energy
_chem_comp_atom.partial_charge
ZZE C1 CH2 0
ZZE C2 CH3 0
ZZE O OH1 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
ZZE C1 C2 single 1.51 0.02
ZZE C1 O single 1.43 0.02
"""

pdb_zze = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
HETATM    1  C1  ZZE A   1      10.000  10.000  10.000  1.00 10.00           C
HETATM    2  C2  ZZE A   1      11.510  10.000  10.000  1.00 10.00           C
HETATM    3  O  AZZE A   1       9.520  11.350  10.000  0.50 10.00           O
HETATM    4  O  BZZE A   1       9.520   9.330  11.170  0.50 10.00           O
"""

# 6e21 PHE 110: its ring without altlocs, its H and D in A and B; processed
# alone, conformer A would rename the ring
pdb_phe_6e21 = """\
CRYST1   59.332   79.898  100.292  90.00  90.00  90.00 P 21 21 21    4
ATOM   2075  N   PHE A 110     -10.261  19.182  -1.603  1.00 16.46           N
ATOM   2076  CA  PHE A 110      -9.741  19.708  -0.352  1.00 17.56           C
ATOM   2077  C   PHE A 110      -8.253  19.402  -0.291  1.00 17.98           C
ATOM   2078  O   PHE A 110      -7.705  18.787  -1.206  1.00 18.09           O
ATOM   2079  CB  PHE A 110     -10.486  19.099   0.852  1.00 17.37           C
ATOM   2080  CG  PHE A 110     -10.433  17.589   0.915  1.00 17.78           C
ATOM   2081  CD1 PHE A 110      -9.461  16.950   1.657  1.00 18.13           C
ATOM   2082  CD2 PHE A 110     -11.365  16.816   0.234  1.00 18.73           C
ATOM   2083  CE1 PHE A 110      -9.417  15.569   1.724  1.00 18.13           C
ATOM   2084  CE2 PHE A 110     -11.320  15.428   0.298  1.00 20.39           C
ATOM   2085  CZ  PHE A 110     -10.341  14.810   1.048  1.00 18.96           C
ATOM   2086  H   PHE A 110      -9.676  18.614  -2.172  1.00 16.39           H
ATOM   2087  DA  PHE A 110      -9.894  20.787  -0.371  1.00 17.72           D
ATOM   2088  DB2APHE A 110     -10.067  19.486   1.760  0.41 17.46           D
ATOM   2089  HB2BPHE A 110     -10.067  19.486   1.760  0.59 17.46           H
ATOM   2090  HB3 PHE A 110     -11.539  19.388   0.797  1.00 17.63           H
ATOM   2091  DD1APHE A 110      -8.732  17.544   2.192  0.23 18.21           D
ATOM   2092  HD1BPHE A 110      -8.732  17.544   2.192  0.77 18.21           H
ATOM   2093  DD2APHE A 110     -12.134  17.297  -0.357  0.60 18.67           D
ATOM   2094  HD2BPHE A 110     -12.134  17.297  -0.357  0.40 18.67           H
ATOM   2095  DE1APHE A 110      -8.656  15.083   2.305  0.32 18.29           D
ATOM   2096  HE1BPHE A 110      -8.656  15.083   2.305  0.68 18.29           H
ATOM   2097  DE2 PHE A 110     -12.058  14.830  -0.242  1.00 18.47           D
ATOM   2098  DZ APHE A 110     -10.297  13.745   1.104  0.94 18.45           D
ATOM   2099  HZ BPHE A 110     -10.297  13.745   1.104  0.06 18.45           H
"""

# 1jxt residues 24-26: residue 25 has its backbone without an altloc,
# named LEU, the side chain of LEU in A and those of ILE in B and C
pdb_1jxt_24_26 = """\
CRYST1   40.840   18.470   22.340  90.00  90.80  90.00 P 1 21 1      2
ATOM    422  N   ALA A  24       7.132  15.185   1.055  1.00  2.35           N
ATOM    423  CA  ALA A  24       6.567  16.162   1.976  1.00  2.15           C
ATOM    424  C   ALA A  24       5.148  15.788   2.393  1.00  2.50           C
ATOM    425  O   ALA A  24       4.761  16.012   3.542  1.00  2.61           O
ATOM    426  CB  ALA A  24       6.625  17.557   1.371  1.00  3.19           C
ATOM    427  H   ALA A  24       7.491  15.450   0.271  1.00  3.34           H
ATOM    428  HA  ALA A  24       7.128  16.193   2.789  1.00  1.51           H
ATOM    429 1HB  ALA A  24       6.147  17.580   0.511  1.00  1.40           H
ATOM    430 2HB  ALA A  24       6.209  18.216   1.972  1.00  3.37           H
ATOM    431 3HB  ALA A  24       7.560  17.820   1.208  1.00  1.72           H
ATOM    432  N   LEU A  25       4.381  15.233   1.453  1.00  2.14           N
ATOM    433  CA  LEU A  25       3.023  14.766   1.788  1.00  2.25           C
ATOM    434  C   LEU A  25       3.079  13.514   2.657  1.00  2.29           C
ATOM    435  O   LEU A  25       2.279  13.374   3.590  1.00  2.62           O
ATOM    436  CB  LEU A  25       2.167  14.556   0.515  1.00  2.22           C
ATOM    437  CG ALEU A  25       1.907  15.923  -0.217  0.50  5.20           C
ATOM    438  CD1ALEU A  25       1.204  15.637  -1.535  0.50  4.56           C
ATOM    439  CD2ALEU A  25       0.609  16.592   0.726  0.50  4.31           C
ATOM    440  H   LEU A  25       4.744  14.959   0.668  1.00  2.41           H
ATOM    441  HA  LEU A  25       2.569  15.477   2.289  1.00  1.96           H
ATOM    442 1HB ALEU A  25       2.784  14.070  -0.146  0.50  1.35           H
ATOM    443 2HB ALEU A  25       1.255  14.157   0.735  0.50  1.83           H
ATOM    444  HG ALEU A  25       1.242  16.400   0.348  0.50  1.00           H
ATOM    445 1HD1ALEU A  25       0.961  16.793   1.640  0.25  2.87           H
ATOM    446 2HD1ALEU A  25       0.372  17.429   0.239  0.25  5.17           H
ATOM    447 3HD1ALEU A  25      -0.194  16.010   0.771  0.25  1.28           H
ATOM    448 1HD2ALEU A  25       1.859  15.267  -2.193  0.25  2.71           H
ATOM    449 2HD2ALEU A  25       0.455  15.002  -1.411  0.25  7.37           H
ATOM    450 3HD2ALEU A  25       0.840  16.505  -1.907  0.25  4.78           H
ATOM    451  CG1BILE A  25       1.665  15.854  -0.091  0.50  1.91           C
ATOM    452  CG2BILE A  25       0.942  13.696   0.764  0.50  3.96           C
ATOM    453  CD1BILE A  25       0.609  16.592   0.726  0.25  4.31           C
ATOM    454  CD1CILE A  25       1.204  15.637  -1.535  0.25  4.56           C
ATOM    455  HB BILE A  25       2.759  14.094  -0.125  0.50  1.23           H
ATOM    456 1HG1BILE A  25       2.449  16.447  -0.195  0.50  1.75           H
ATOM    457 2HG1BILE A  25       1.272  15.664  -0.981  0.50  5.84           H
ATOM    458 1HG2BILE A  25       0.345  14.148   1.415  0.50  3.39           H
ATOM    459 2HG2BILE A  25       0.474  13.553  -0.099  0.50  1.44           H
ATOM    460 3HG2BILE A  25       1.224  12.819   1.133  0.50  3.75           H
ATOM    461  HD1BILE A  25       0.961  16.793   1.640  0.25  2.87           H
ATOM    462  HD2BILE A  25       0.372  17.429   0.239  0.25  5.17           H
ATOM    463  HD3BILE A  25      -0.194  16.010   0.771  0.25  1.28           H
ATOM    464  HD1CILE A  25       1.859  15.267  -2.193  0.25  2.71           H
ATOM    465  HD2CILE A  25       0.455  15.002  -1.411  0.25  7.37           H
ATOM    466  HD3CILE A  25       0.840  16.505  -1.907  0.25  4.78           H
ATOM    467  N   CYS A  26       3.984  12.598   2.316  1.00  2.21           N
ATOM    468  CA  CYS A  26       4.100  11.422   3.177  1.00  2.05           C
ATOM    469  C   CYS A  26       4.567  11.776   4.585  1.00  2.09           C
ATOM    470  O   CYS A  26       4.165  11.085   5.545  1.00  2.63           O
ATOM    471  CB  CYS A  26       5.004  10.367   2.522  1.00  2.56           C
ATOM    472  SG  CYS A  26       4.347   9.678   1.001  1.00  2.59           S
ATOM    473  H   CYS A  26       4.598  12.761   1.683  1.00  1.87           H
ATOM    474  HA  CYS A  26       3.224  10.982   3.239  1.00  1.15           H
ATOM    475 1HB  CYS A  26       5.865  10.773   2.310  1.00  2.01           H
ATOM    476 2HB  CYS A  26       5.156   9.628   3.142  1.00  1.94           H
"""

# 3ks3 HIS 119 with the HD1 of B on the ND1 that binds the Zn in A
pdb_his_zn = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM   1879  N   HIS A 119     -12.007  -2.579  14.904  1.00  5.23           N
ATOM   1880  CA  HIS A 119     -11.770  -1.354  15.657  1.00  5.23           C
ATOM   1881  C   HIS A 119     -12.476  -0.188  14.962  1.00  5.16           C
ATOM   1882  O   HIS A 119     -12.107   0.175  13.843  1.00  6.11           O
ATOM   1883  CB  HIS A 119     -10.277  -1.025  15.754  1.00  5.46           C
ATOM   1884  CG  HIS A 119      -9.561  -1.995  16.627  1.00  5.50           C
ATOM   1885  ND1 HIS A 119      -8.183  -2.179  16.617  1.00  5.96           N
ATOM   1886  CD2 HIS A 119     -10.070  -2.844  17.569  1.00  5.67           C
ATOM   1887  CE1 HIS A 119      -7.903  -3.111  17.520  1.00  5.93           C
ATOM   1888  NE2 HIS A 119      -9.018  -3.531  18.108  1.00  6.15           N
ATOM   1889  H   HIS A 119     -11.690  -2.544  14.105  1.00  5.23           H
ATOM   1890  HA  HIS A 119     -12.107  -1.474  16.559  1.00  5.23           H
ATOM   1891  HB2 HIS A 119      -9.882  -1.061  14.869  1.00  5.46           H
ATOM   1892  HB3 HIS A 119     -10.168  -0.137  16.130  1.00  5.46           H
ATOM   1893  HD2 HIS A 119     -10.966  -2.937  17.801  1.00  5.67           H
ATOM   1894  HE1 HIS A 119      -7.049  -3.425  17.713  1.00  5.93           H
ATOM   1895  HE2 HIS A 119      -9.069  -4.131  18.722  1.00  6.15           H
ATOM   1896  HD1BHIS A 119      -7.465  -1.864  15.980  0.40  5.96           H
HETATM 1897 ZN  A ZN A 262      -6.745  -1.548  15.342  0.60  5.63          ZN
"""

def get_model(text, restraint_objects=None, monomer_parameters=None):
  """The processed model of PDB text, metals linked."""
  params = mmtbx.model.manager.get_default_pdb_interpretation_scope().extract()
  params.pdb_interpretation.automatic_linking.link_metals = True
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=text),
    restraint_objects=restraint_objects,
    monomer_parameters=monomer_parameters, log=null_out())
  model.process(make_restraints=True, pdb_interpretation_params=params)
  return model

def residue_names(atoms):
  """The sorted residue names of atoms."""
  return sorted(set(a.parent().resname.strip() for a in atoms))

def test_metal_bond_does_not_link():
  """A bond to a metal atom does not link: the Na+, bonded to OD1 by a
  metal coordination restraint, stays in conformer A, the water in B (moved
  off the Na site, where it would keep the Na out by itself); a Se in A,
  which the linking treats as a metal, stays in A. The bonds of
  metal atoms count for H sites: A, holding the Zn bound to the ND1 of a
  His whose HD1 is in B only, takes no HD1, in its selection and its
  model."""
  from cctbx.geometry_restraints.linking_class import linking_class
  text = pdb_str
  for old, new in (("BHOH A 201       2.449", "BHOH A 201      10.449"),
                   ("BHOH A 201       3.409", "BHOH A 201      11.409"),
                   ("BHOH A 201       2.209", "BHOH A 201      10.209")):
    assert text.count(old) == 1, old
    text = text.replace(old, new)
  model = get_model(text)
  atoms = model.get_hierarchy().atoms()
  na = [a.i_seq for a in atoms if a.name.strip() == "NA"][0]
  proxies = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())[0]
  metal = linking_class().get_origin_id("metal coordination")
  assert [p.i_seqs for p in proxies
          if p.origin_id == metal and na in p.i_seqs], "no metal bond"
  result = conformer_selections(model)
  assert [a for a, s in result] == ["A", "B"], result
  found = dict((a, residue_names(atoms.select(s))) for a, s in result)
  assert found == {"A": ["ASP", "NA"], "B": ["ASP", "HOH"]}, found
  model = get_model(text.replace(
    "NA  A NA A 101       2.449   2.421  -2.427  0.60 20.00          NA1+",
    "SE  A SE A 101       2.449   2.421  -2.427  0.60 20.00          SE"))
  atoms = model.get_hierarchy().atoms()
  se = [a.i_seq for a in atoms if a.name.strip() == "SE"][0]
  proxies = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())[0]
  assert [p.i_seqs for p in proxies
          if p.origin_id == metal and se in p.i_seqs], "no metal bond of Se"
  found = dict((a, residue_names(atoms.select(s)))
               for a, s in conformer_selections(model))
  assert found == {"A": ["ASP", "SE"], "B": ["ASP", "HOH"]}, found
  model = get_model(pdb_his_zn)
  atoms = model.get_hierarchy().atoms()
  found = {}
  for a, s in conformer_selections(model):
    found[a] = [atoms[i].name.strip() for i in s.iselection()
                if atoms[i].name.strip() in ("HD1", "ZN")]
  assert found == {"A": ["ZN"], "B": ["HD1"]}, found
  found = {}
  for r in conformer_models(model):
    found[r.altloc] = [a.name.strip() for a in r.model.get_hierarchy().atoms()
                       if a.name.strip() in ("HD1", "ZN")]
  assert found == {"A": ["ZN"], "B": ["HD1"]}, found

def test_heme_iron_bond_does_not_link():
  """The O2 in altloc A bound to the heme Fe, by a restraint of another
  origin than metal coordination, stays in A, listed before or after the
  heme, with the water of B away from its site; a heme in A, its Fe bound
  to an O2 without altloc, stays in A."""
  from cctbx.geometry_restraints.linking_class import linking_class
  metal = linking_class().get_origin_id("metal coordination")
  lines = []
  for l in pdb_heme_oxy.splitlines():
    if l[17:20] == "HOH":
      l = l[:30] + "  20.000  20.000  20.000" + l[54:]
    lines.append(l)
  for text in ("\n".join(lines) + "\n",
               "\n".join(lines[:1] + lines[6:] + lines[1:6]) + "\n"):
    model = get_model(text)
    atoms = model.get_hierarchy().atoms()
    fe_o1 = set(a.i_seq for a in atoms if a.name.strip() in ("FE", "O1"))
    proxies = model.get_restraints_manager().geometry.get_all_bond_proxies(
      sites_cart=model.get_sites_cart())[0]
    assert [p.i_seqs for p in proxies
            if p.origin_id != metal and set(p.i_seqs) == fe_o1], "no Fe-O1"
    found = dict((a, residue_names(atoms.select(s)))
                 for a, s in conformer_selections(model))
    assert found == {"A": ["HEM", "OXY"], "B": ["HEM", "HOH"]}, found
  lines = []
  for l in pdb_heme_oxy.splitlines():
    if l[17:20] == "HEM":
      l = l[:16] + "A" + l[17:54] + "  0.60" + l[60:]
    elif l[17:20] == "OXY":
      l = l[:16] + " " + l[17:54] + "  1.00" + l[60:]
    elif l[17:20] == "HOH":
      l = l[:30] + "  20.000  20.000  20.000" + l[54:]
    lines.append(l)
  model = get_model("\n".join(lines) + "\n")
  atoms = model.get_hierarchy().atoms()
  found = dict((a, residue_names(atoms.select(s)))
               for a, s in conformer_selections(model))
  assert found == {"A": ["HEM", "OXY"], "B": ["HOH", "OXY"]}, found

def test_non_covalent_bond_does_not_link():
  """The restraints that ordered solvent (water coordination),
  restrain_selection_to_self_or_neighbors (solvent network) and a bond
  edit at H bond length add between the water in B and the OD1 it
  coordinates, 2.9 A away and off the site of the Na in A, are not
  covalent bonds: the water stays in B."""
  from cctbx import geometry_restraints
  from cctbx.geometry_restraints.linking_class import linking_class
  from mmtbx.solvent import ordered_solvent
  text = pdb_str
  for old, new in (("BHOH A 201       2.449   2.421  -2.427",
                    "BHOH A 201       1.857  -0.747  -3.321"),
                   ("BHOH A 201       3.409   2.421  -2.427",
                    "BHOH A 201       2.817  -0.747  -3.321"),
                   ("BHOH A 201       2.209   3.351  -2.427",
                    "BHOH A 201       1.617   0.183  -3.321")):
    assert text.count(old) == 1, old
    text = text.replace(old, new)
  for origin in ("water coordination", "solvent network", "edits"):
    model = get_model(text)
    atoms = model.get_hierarchy().atoms()
    origin_id = linking_class().get_origin_id(origin)
    if origin == "water coordination":
      n = ordered_solvent.update_coordination_restraints(model=model)
      assert n == 1, n
    elif origin == "solvent network":
      model.restrain_selection_to_self_or_neighbors("water")
    else:
      names = dict(((a.parent().resname, a.name.strip()), a.i_seq)
                   for a in atoms)
      proxy = geometry_restraints.bond_simple_proxy(
        i_seqs=(names[("HOH", "O")], names[("ASP", "OD1")]),
        distance_ideal=2.9, weight=1, origin_id=origin_id)
      model.get_restraints_manager().geometry.add_new_bond_restraints_in_place(
        proxies=[proxy], sites_cart=model.get_sites_cart())
    proxies = model.get_restraints_manager().geometry.get_all_bond_proxies(
      sites_cart=model.get_sites_cart())[0]
    assert [p.i_seqs for p in proxies if p.origin_id == origin_id], origin
    found = dict((a, residue_names(atoms.select(s)))
                 for a, s in conformer_selections(model))
    assert found == {"A": ["ASP", "NA"], "B": ["ASP", "HOH"]}, (origin, found)

def test_symmetry_bond_links():
  """A bond to a symmetry copy links: CYS B 1, all in altloc A, bonded by
  a disulfide across the cell edge to CYS A 1, joins conformer B."""
  text = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A   1      15.900  10.000  10.000  1.00 10.00           N
ATOM      2  CA  CYS A   1      16.600  11.200  10.400  1.00 10.00           C
ATOM      3  C   CYS A   1      15.800  12.400  10.000  1.00 10.00           C
ATOM      4  O   CYS A   1      14.600  12.400  10.200  1.00 10.00           O
ATOM      5  CB  CYS A   1      18.000  11.200   9.800  1.00 10.00           C
ATOM      6  SG  CYS A   1      19.100  12.500  10.300  1.00 10.00           S
ATOM      7  N  ACYS B   1       4.100  14.900  11.000  0.50 10.00           N
ATOM      8  CA ACYS B   1       3.400  13.700  10.600  0.50 10.00           C
ATOM      9  C  ACYS B   1       4.200  12.500  11.000  0.50 10.00           C
ATOM     10  O  ACYS B   1       5.400  12.500  10.800  0.50 10.00           O
ATOM     11  CB ACYS B   1       2.000  13.700  11.200  0.50 10.00           C
ATOM     12  SG ACYS B   1       0.900  12.400  10.700  0.50 10.00           S
HETATM   13  O  BHOH C   1       8.000   5.000   5.000  0.50 10.00           O
"""
  model = get_model(text)
  atoms = model.get_hierarchy().atoms()
  asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())[1]
  assert asu.size() > 0, asu.size()
  found = {}
  for a, s in conformer_selections(model):
    found[a] = sorted(set(x.parent().parent().parent().id
                          for x in atoms.select(s)))
  assert found == {"A": ["A", "B"], "B": ["A", "B", "C"]}, found

def test_conformer_models():
  """A model of each conformer: the atoms i_seqs gives, without altlocs,
  also in its scatterer labels and atom selections, with the restraints of
  the model selected for them, or rebuilt with its pdb_interpretation
  parameters (the Na-OD1 bond of link_metals), and the model's crystal
  symmetry, unit cell, shift, input format, monomer parameters,
  stop_for_unknowns and scattering table (neutron, also rebuilt); rebuilt,
  also its pdb_interpretation parameters (a
  copy of its own), and not its riding H manager, which a selected model
  carries. An atom moved in the hierarchy after the model's X-ray
  structure was made: each conformer model has it where the hierarchy has
  it, also in its X-ray structure."""
  import mmtbx.utils
  model = get_model(pdb_str, restraint_objects=[],
    monomer_parameters=mmtbx.utils.cif_params.extract())
  model.set_shift_cart((10.0, 0.0, 0.0))
  model.set_stop_for_unknowns(False)
  model.setup_riding_h_manager()
  model.setup_scattering_dictionaries(scattering_table="neutron")
  atoms = model.get_hierarchy().atoms()
  for rebuild in (False, True):
    check_models(model, atoms, conformer_models(model, rebuild=rebuild),
                 rebuild)
  model = get_model(pdb_str)
  model.get_xray_structure()
  atoms = model.get_hierarchy().atoms()
  moved = (atoms[0].xyz[0] + 0.01, atoms[0].xyz[1], atoms[0].xyz[2])
  atoms[0].set_xyz(moved)
  for rebuild in (False, True):
    for r in conformer_models(model, rebuild=rebuild):
      k = list(r.i_seqs).index(0)
      site = r.model.get_xray_structure().sites_cart()[k]
      d = max(abs(a - b) for a, b in zip(site, moved))
      assert d < 1.e-6, (rebuild, r.altloc, site)

def check_models(model, atoms, result, rebuild):
  """The checks of test_conformer_models on the result of one call."""
  assert [r.altloc for r in result] == ["A", "B"], result
  for r in result:
    hierarchy = r.model.get_hierarchy()
    assert list(hierarchy.altloc_indices().keys()) == [""], r.altloc
    assert list(r.model.get_site_labels()) == \
      [a.id_str() for a in hierarchy.atoms()], r.altloc
    assert r.model.selection("altloc ' '").count(True) == \
      hierarchy.atoms_size(), r.altloc
    if rebuild:
      params = r.model.get_current_pdb_interpretation_params()
      assert params.pdb_interpretation.automatic_linking.link_metals is True, \
        r.altloc
      assert params is not model.get_current_pdb_interpretation_params(), \
        r.altloc
      first = result[0].model.get_current_pdb_interpretation_params()
      assert params is not first or r is result[0], r.altloc
    assert [a.name for a in hierarchy.atoms()] == \
      [atoms[i].name for i in r.i_seqs], r.altloc
    assert r.model.crystal_symmetry().is_similar_symmetry(
      model.crystal_symmetry()), r.altloc
    assert r.model.shift_cart() == (10.0, 0.0, 0.0), r.model.shift_cart()
    assert r.model.get_stop_for_unknowns() is False, r.altloc
    table = r.model.get_xray_structure().get_scattering_table()
    assert table == "neutron", (rebuild, r.altloc, table)
    # selected from model, the riding H manager too
    assert (r.model.riding_h_manager is None) == rebuild, r.altloc
    assert r.model.input_model_format_pdb(), r.altloc
    assert r.model.get_monomer_parameters() is \
      model.get_monomer_parameters(), r.altloc
    assert r.model.unit_cell_crystal_symmetry().is_similar_symmetry(
      model.unit_cell_crystal_symmetry()), r.altloc
    grm = r.model.get_restraints_manager().geometry
    # A holds the Na and its bond to OD1, B no Na
    names = [a.name.strip() for a in r.model.get_hierarchy().atoms()]
    na_partners = []
    for proxy in grm.get_all_bond_proxies(
        sites_cart=r.model.get_sites_cart())[0]:
      i, j = proxy.i_seqs
      for k, l in ((i, j), (j, i)):
        if names[k] == "NA":
          na_partners.append(names[l])
    assert na_partners == {"A": ["OD1"], "B": []}[r.altloc], \
      (r.altloc, na_partners)
  names = residue_names(result[1].model.get_hierarchy().atoms())
  assert names == ["ASP", "HOH"], names

def test_conformer_models_rebuilt():
  """With rebuild=True the model of each conformer is processed on its
  own: those of 1ejg residues 21-23, the N of PRO 22 without H in
  conformer A, and those of a ligand known only from a restraint file,
  with the restraint objects of the model; their atoms are in the order
  of i_seqs (1a6m GLU 4, whose H follows the O), at the sites of those
  atoms (6e21 PHE 110, whose ring conformer A alone would rename). A
  residue number used twice in a chain under one name, the second residue
  wholly in altloc C, gives conformer C two atoms of one name: Sorry, also
  without rebuild. ALA 3, in A only, joins conformer B through GLY 4,
  without an altloc, beside ALA 2 B: the result names it, and the bond
  between ALA 2 and ALA 3 is in the model of B only when rebuilt. The
  riding H manager of the model, made for its atoms in their order before
  processing, is not carried into a rebuilt model (1a6m GLU 4), nor are
  NCS constraint groups, which a model selected from the model keeps."""
  for text, cif in ((pdb_1ejg_21_23, None), (pdb_1a6m_4, None),
                    (pdb_zze, zze_cif), (pdb_phe_6e21, None)):
    restraint_objects = None
    if cif is not None:
      restraint_objects = [("zze.cif",
                            iotbx.cif.reader(input_string=cif).model())]
    model = get_model(text, restraint_objects)
    if text == pdb_1a6m_4:
      model.setup_riding_h_manager()
    atoms = model.get_hierarchy().atoms()
    for r in conformer_models(model, rebuild=True):
      assert r.model.get_restraints_manager() is not None, r.altloc
      assert r.model.riding_h_manager is None, r.altloc
      processed = r.model.get_hierarchy().atoms()
      assert [a.name for a in processed] == \
        [atoms[i].name for i in r.i_seqs], r.altloc
      assert (processed.extract_xyz() -
              atoms.extract_xyz().select(r.i_seqs)).norms().all_lt(1.e-6), \
        r.altloc
      if text == pdb_1ejg_21_23 and r.altloc == "A":
        names = [a.name.strip() for a in r.model.get_hierarchy().atoms()
                 if a.parent().parent().resseq.strip() == "22"]
        assert "H" not in names and "N" in names, names
  model = get_model("""\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   5      10.000  10.000  10.000  1.00 10.00           N
ATOM      2  CA  ALA A   5      11.460  10.000  10.000  1.00 10.00           C
ATOM      3  C   ALA A   5      12.000  11.420  10.000  1.00 10.00           C
ATOM      4  O   ALA A   5      11.300  12.400  10.000  1.00 10.00           O
ATOM      5  CB AALA A   5      12.000   9.200  11.200  0.50 10.00           C
ATOM      6  CB BALA A   5      12.000   9.200   8.800  0.50 10.00           C
ATOM      7  N   GLY A   6      13.300  11.600  10.000  1.00 10.00           N
ATOM      8  CA  GLY A   6      13.900  12.900  10.000  1.00 10.00           C
ATOM      9  N  CALA A   5      20.000  10.000  10.000  0.30 10.00           N
ATOM     10  CA CALA A   5      21.460  10.000  10.000  0.30 10.00           C
ATOM     11  C  CALA A   5      22.000  11.420  10.000  0.30 10.00           C
ATOM     12  O  CALA A   5      21.300  12.400  10.000  0.30 10.00           O
ATOM     13  CB CALA A   5      22.000   9.200  11.200  0.30 10.00           C
""")
  for rebuild in (False, True):
    try:
      conformer_models(model, rebuild=rebuild)
    except Sorry as e:
      assert str(e).startswith("Conformer C (a residue number used twice")
      assert "duplicate atom labels" in str(e) and "ALA A   5" in str(e), \
        str(e)
    else:
      raise AssertionError(f"no Sorry, rebuild={rebuild}")
  model = get_model("""\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1       5.000  10.000  10.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       6.200  10.700  10.000  1.00 10.00           C
ATOM      3  C   GLY A   1       7.400   9.800  10.000  1.00 10.00           C
ATOM      4  O   GLY A   1       7.300   8.600  10.000  1.00 10.00           O
ATOM      5  N  AALA A   2       8.600  10.400  10.000  0.60 10.00           N
ATOM      6  CA AALA A   2       9.800   9.600  10.000  0.60 10.00           C
ATOM      7  C  AALA A   2      11.000  10.500  10.000  0.60 10.00           C
ATOM      8  O  AALA A   2      10.900  11.700  10.000  0.60 10.00           O
ATOM      9  CB AALA A   2       9.800   8.700  11.200  0.60 10.00           C
ATOM     10  N  BALA A   2       8.600  10.400  10.200  0.40 10.00           N
ATOM     11  CA BALA A   2       9.800   9.600  10.300  0.40 10.00           C
ATOM     12  C  BALA A   2      11.000  10.500  10.300  0.40 10.00           C
ATOM     13  O  BALA A   2      10.900  11.700  10.400  0.40 10.00           O
ATOM     14  CB BALA A   2       9.800   8.700   8.900  0.40 10.00           C
ATOM     15  N  AALA A   3      12.200   9.900  10.000  0.60 10.00           N
ATOM     16  CA AALA A   3      13.400  10.700  10.000  0.60 10.00           C
ATOM     17  C  AALA A   3      14.600   9.800  10.000  0.60 10.00           C
ATOM     18  O  AALA A   3      14.500   8.600  10.000  0.60 10.00           O
ATOM     19  CB AALA A   3      13.400  11.600  11.200  0.60 10.00           C
ATOM     20  N   GLY A   4      15.800  10.400  10.000  1.00 10.00           N
ATOM     21  CA  GLY A   4      17.000   9.600  10.000  1.00 10.00           C
""")
  for rebuild in (False, True):
    result = dict((r.altloc, r)
                  for r in conformer_models(model, rebuild=rebuild))
    assert result["A"].joined_residues == [], (rebuild,
      result["A"].joined_residues)
    assert result["B"].joined_residues == ["ALA A 3"], (rebuild,
      result["B"].joined_residues)
    atoms = result["B"].model.get_hierarchy().atoms()
    names = dict(((a.parent().parent().resseq.strip(), a.name.strip()),
                  a.i_seq) for a in atoms)
    pairs = [set(p.i_seqs) for p in result["B"].model.get_restraints_manager(
      ).geometry.get_all_bond_proxies(
      sites_cart=result["B"].model.get_sites_cart())[0]]
    bonded = set([names[("2", "C")], names[("3", "N")]]) in pairs
    assert bonded == rebuild, (rebuild, bonded)
  # 1a6m GLU 4 and GLY 5 in two chains, under NCS constraints
  lines = pdb_1a6m_4.splitlines()[1:] + gly_5.splitlines()
  chain_b = [f"{l[:21]}B{l[22:30]}{float(l[30:38]) + 12.0:8.3f}{l[38:]}"
             for l in lines]
  model = get_model("\n".join([pdb_1a6m_4.splitlines()[0]] + lines +
                               ["TER"] + chain_b + ["TER"]) + "\n")
  model.search_for_ncs()
  model.setup_ncs_constraints_groups(filter_groups=False)
  assert model.ncs_constraints_present()
  for rebuild in (False, True):
    for r in conformer_models(model, rebuild=rebuild):
      assert r.model.ncs_constraints_present() != rebuild, (rebuild,
        r.altloc)

def test_residue_in_two_places():
  """1a6m GLU 4 with its altloc B atoms listed after GLY 5, which the
  restraints do not bond to the rest of GLU 4: each conformer holds one
  side chain, with the CA-CB bond of B only when rebuilt; rebuilt, its
  atoms are in the order of i_seqs."""
  lines = pdb_1a6m_4.splitlines()
  text = "\n".join([l for l in lines if l[16:17] != "B"] +
                   gly_5.splitlines() +
                   [l for l in lines if l[16:17] == "B"]) + "\n"
  model = get_model(text)
  atoms = model.get_hierarchy().atoms()
  numbers = [rg.resseq_as_int()
             for rg in model.get_hierarchy().residue_groups()]
  assert numbers == [4, 5, 4], numbers
  for rebuild in (False, True):
    for r in conformer_models(model, rebuild=rebuild):
      found = dict((a.name.strip(), a.i_seq)
                   for a in r.model.get_hierarchy().atoms()
                   if a.parent().parent().resseq_as_int() == 4 and
                   not a.element_is_hydrogen())
      assert sorted(found) == sorted(
        ["N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"]), found
      pairs = [set(p.i_seqs) for p in
               r.model.get_restraints_manager().geometry.get_all_bond_proxies(
                 sites_cart=r.model.get_sites_cart())[0]]
      ca_cb = set([found["CA"], found["CB"]]) in pairs
      assert ca_cb == (rebuild or r.altloc == "A"), (rebuild, r.altloc)
  for r in conformer_models(model, rebuild=True):
    processed = r.model.get_hierarchy().atoms()
    got = [(a.parent().parent().resseq_as_int(), a.name) for a in processed]
    expected = [(atoms[i].parent().parent().resseq_as_int(), atoms[i].name)
                for i in r.i_seqs]
    assert got == expected, (r.altloc, got, expected)

def test_models_hold_the_selections():
  """A conformer model holds the atoms of conformer_selections, which
  i_seqs names in the model: the N without an altloc of 1ejg residue 22,
  shared by PRO A and SER B and C, is in each, bonded to the H of SER B and
  C only when rebuilt; THR 21 holds its own atoms, not the water numbered
  21 in a second chain A; an Na+ in altloc A in linked_atoms joins every
  conformer. conformer_model gives the model of one conformer as
  conformer_models does, and Sorry for an altloc that is no conformer. A
  selected model keeps the riding H manager, refinement flags, TLS and
  anomalous groups and restraint scale factors of the model, a rebuilt one
  none of them, and the pdb_interpretation parameters of the model are
  left as they were. A conformer truncated in the model stays truncated (a
  SER with CB in A only and OG in B only). An H in A and a D in B on the N
  of a GLY, an H/D exchange pair, are one conformer, A, and B is no
  conformer. In 1jxt residues 24-26 residue
  25 is LEU in A and ILE in B and C, without two atoms of one name."""
  text = pdb_1ejg_21_23 + """\
TER
HETATM  500  O   HOH A  21      20.000   5.000   5.000  1.00 10.00           O
HETATM  501 NA  A NA B 101      20.000  15.000   5.000  0.50 10.00          NA1+
"""
  model = get_model(text)
  model.setup_riding_h_manager()
  atoms = model.get_hierarchy().atoms()
  n22 = [a.i_seq for a in atoms if a.name == " N  " and
         a.parent().parent().resseq.strip() == "22"]
  assert len(n22) == 1, n22
  import mmtbx.refinement.refinement_flags
  from cctbx.xray import anomalous_scatterer_group
  from scitbx.array_family import flex
  model.set_refinement_flags(mmtbx.refinement.refinement_flags.manager(
    individual_sites=True,
    sites_individual=flex.bool(model.get_number_of_atoms(), True)))
  model.set_anomalous_scatterer_groups([anomalous_scatterer_group(
    iselection=flex.size_t(n22), f_prime=0, f_double_prime=0,
    refine=["f_prime", "f_double_prime"],
    selection_string="resseq 22 and name N")])
  import mmtbx.tls.tools
  model.tls_groups = mmtbx.tls.tools.tls_groups(selection_strings=["all"],
    iselections=[flex.size_t_range(model.get_number_of_atoms())])
  assert model.set_restraints_scale_hd(0.5)
  flip = model.get_current_pdb_interpretation_params(
    ).pdb_interpretation.flip_symmetric_amino_acids
  na = [a.i_seq for a in atoms if a.name.strip() == "NA"]
  selections = dict(conformer_selections(model, linked_atoms=na))
  for rebuild in (False, True):
    for r in conformer_models(model, linked_atoms=na, rebuild=rebuild):
      sub_atoms = r.model.get_hierarchy().atoms()
      for k, a in enumerate(sub_atoms):
        source = atoms[r.i_seqs[k]]
        assert source.name == a.name and source.distance(a) < 0.01, \
          (rebuild, r.altloc, a.id_str(), source.id_str())
      assert sorted(r.i_seqs) == list(selections[r.altloc].iselection()), \
        (rebuild, r.altloc)
      found = dict((a.name.strip(), a.i_seq) for a in sub_atoms
                   if a.parent().parent().resseq.strip() == "22")
      assert r.i_seqs[found["N"]] == n22[0], (rebuild, r.altloc)
      assert "NA" in residue_names(sub_atoms), (rebuild, r.altloc)
      assert ("NA B 101" in r.joined_residues) == (r.altloc != "A"), \
        (rebuild, r.altloc, r.joined_residues)
      assert (r.model.get_refinement_flags() is None) == rebuild, (rebuild,
        r.altloc)
      assert (not r.model.get_anomalous_scatterer_groups()) == rebuild, (
        rebuild, r.altloc)
      assert (r.model.tls_groups is None) == rebuild, (rebuild, r.altloc)
      assert (r.model.rsm is None) == rebuild, (rebuild, r.altloc)
      assert (r.model.riding_h_manager is None) == rebuild, (rebuild,
        r.altloc)
      grm = r.model.get_restraints_manager().geometry
      pairs = [set(p.i_seqs) for p in grm.get_all_bond_proxies(
        sites_cart=r.model.get_sites_cart())[0]]
      n_h = "H" in found and set([found["N"], found["H"]]) in pairs
      assert n_h == (rebuild and r.altloc != "A"), (rebuild, r.altloc,
        sorted(found))
      one = conformer_model(model, r.altloc, linked_atoms=na, rebuild=rebuild)
      assert one.altloc == r.altloc and list(one.i_seqs) == list(r.i_seqs), \
        (rebuild, r.altloc)
      assert [a.id_str() for a in one.model.get_hierarchy().atoms()] == \
        [a.id_str() for a in sub_atoms], (rebuild, r.altloc)
  try:
    conformer_model(model, "Z")
  except Sorry as e:
    assert str(e) == "No conformer 'Z' in the model (conformers: A, B, C)", \
      str(e)
  else:
    raise AssertionError("no Sorry")
  # the parameters of model, not a copy, are left as they were
  assert model.get_current_pdb_interpretation_params(
    ).pdb_interpretation.flip_symmetric_amino_acids == flip
  model = get_model("""\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   SER A   1       4.000   5.000   5.000  1.00 10.00           N
ATOM      2  CA  SER A   1       5.460   5.000   5.000  1.00 10.00           C
ATOM      3  C   SER A   1       6.000   6.400   5.000  1.00 10.00           C
ATOM      4  O   SER A   1       5.300   7.400   5.000  1.00 10.00           O
ATOM      5  CB ASER A   1       6.000   4.200   6.200  0.50 10.00           C
ATOM      6  OG BSER A   1       7.400   4.200   6.300  0.50 10.00           O
""")
  atoms = model.get_hierarchy().atoms()
  for rebuild in (False, True):
    result = conformer_models(model, rebuild=rebuild)
    got = {}
    for r in result:
      got[r.altloc] = sorted(atoms[i].name.strip() for i in r.i_seqs)
    assert got == {"A": ["C", "CA", "CB", "N", "O"],
                   "B": ["C", "CA", "N", "O", "OG"]}, (rebuild, got)
  # an H in A and a D in B on the N, an H/D exchange pair: one conformer, A
  model = get_model("""\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1       4.000   5.000   5.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       5.460   5.000   5.000  1.00 10.00           C
ATOM      3  C   GLY A   1       6.000   6.400   5.000  1.00 10.00           C
ATOM      4  O   GLY A   1       5.300   7.400   5.000  1.00 10.00           O
ATOM      5  H  AGLY A   1       3.500   4.150   5.000  0.40 10.00           H
ATOM      6  D  BGLY A   1       3.500   4.150   5.000  0.60 10.00           D
""")
  atoms = model.get_hierarchy().atoms()
  assert [a for a, s in conformer_selections(model)] == ["A"]
  for rebuild in (False, True):
    result = conformer_models(model, rebuild=rebuild)
    got = {}
    for r in result:
      got[r.altloc] = sorted(atoms[i].name.strip() for i in r.i_seqs)
    assert got == {"A": ["C", "CA", "H", "N", "O"]}, (rebuild, got)
  try:
    conformer_model(model, "B")
  except Sorry as e:
    assert str(e) == "No conformer 'B' in the model (conformers: A)", str(e)
  else:
    raise AssertionError("no Sorry")
  # a model without altlocs has no conformer
  model = get_model("""\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1       4.000   5.000   5.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       5.460   5.000   5.000  1.00 10.00           C
""")
  try:
    conformer_model(model, "A")
  except Sorry as e:
    assert str(e) == "No conformer 'A' in the model (conformers: none)", \
      str(e)
  else:
    raise AssertionError("no Sorry")
  model = get_model(pdb_1jxt_24_26)
  for rebuild in (False, True):
    for r in conformer_models(model, rebuild=rebuild):
      names = [(a.parent().parent().resseq.strip(), a.name.strip())
               for a in r.model.get_hierarchy().atoms()]
      assert len(set(names)) == len(names), (rebuild, r.altloc, names)
      resnames = set(a.parent().resname for a in r.model.get_hierarchy().atoms()
                     if a.parent().parent().resseq.strip() == "25")
      assert resnames == set([{"A": "LEU"}.get(r.altloc, "ILE")]), \
        (rebuild, r.altloc, resnames)

def test_without_altlocs():
  """A model without altlocs has no conformers, also without restraints;
  one with altlocs needs its restraints."""
  text = "\n".join(l for l in pdb_str.splitlines()
                   if not l.startswith("HETATM")) + "\n"
  model = get_model(text)
  for function in (conformer_selections, conformer_models):
    result = function(model)
    assert result == [], result
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=text), log=null_out())
  for function in (conformer_selections, conformer_models):
    result = function(model)
    assert result == [], result
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=pdb_str),
    log=null_out())
  for function in (conformer_selections, conformer_models):
    try:
      function(model)
    except AssertionError as e:
      assert "need its restraints" in str(e), str(e)
    else:
      raise AssertionError("no assertion")

if __name__ == "__main__":
  test_metal_bond_does_not_link()
  test_heme_iron_bond_does_not_link()
  test_non_covalent_bond_does_not_link()
  test_symmetry_bond_links()
  test_conformer_models()
  test_conformer_models_rebuilt()
  test_models_hold_the_selections()
  test_residue_in_two_places()
  test_without_altlocs()
  print("OK")
