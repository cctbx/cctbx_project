"""reduce2: the H on the carbon of a Schiff base. An aldehyde that has condensed
with Lys NZ (retinal C15 in 1cwq, PLP C4A in 1c0n) has lost its O; the carbon
keeps its H. place_hydrogens.exclude_H_on_links() counted the link 1, found the
carbon one bond short and removed the H as for a missing heavy neighbour.
The dictionaries of RET and PLP are those of GeoStd.
"""
from libtbx.utils import null_out
import libtbx.load_env
import os
import tempfile
import iotbx.cif
import iotbx.pdb
import iotbx.phil
import mmtbx.model
from iotbx.cli_parser import run_program
from iotbx.data_manager import DataManager
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.programs import reduce2
from scitbx import matrix

# Lys A 216 and retinal of 1cwq, conformer A
ret_str = '''\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N   LYS A 216     -21.574  34.703  -8.517  1.00 18.22           N
ATOM      2  CA  LYS A 216     -20.769  33.578  -8.962  1.00 19.08           C
ATOM      3  C   LYS A 216     -21.590  32.565  -9.761  1.00 19.79           C
ATOM      4  O   LYS A 216     -21.363  32.386 -10.964  1.00 20.78           O
ATOM      5  CB  LYS A 216     -20.105  32.909  -7.759  1.00 19.70           C
ATOM      6  CG  LYS A 216     -19.114  33.833  -7.048  1.00 17.90           C
ATOM      7  CD  LYS A 216     -18.267  33.098  -6.021  1.00 17.69           C
ATOM      8  CE  LYS A 216     -17.108  33.963  -5.514  1.00 18.82           C
ATOM      9  NZ  LYS A 216     -17.542  35.065  -4.661  1.00 17.03           N
HETATM   10  C1  RET A 601     -15.139  45.406   0.368  1.00 15.43           C
HETATM   11  C2  RET A 601     -14.834  46.402   1.579  1.00 15.10           C
HETATM   12  C3  RET A 601     -14.187  47.672   1.302  1.00 15.88           C
HETATM   13  C4  RET A 601     -14.744  48.418   0.102  1.00 14.40           C
HETATM   14  C5  RET A 601     -15.045  47.556  -1.131  1.00 15.84           C
HETATM   15  C6  RET A 601     -15.234  46.178  -1.068  1.00 14.91           C
HETATM   16  C7  RET A 601     -15.534  45.384  -2.365  1.00 15.22           C
HETATM   17  C8  RET A 601     -15.959  44.124  -2.542  1.00 15.67           C
HETATM   18  C9  RET A 601     -16.413  43.460  -3.748  1.00 16.38           C
HETATM   19  C10 RET A 601     -16.466  42.099  -3.718  1.00 17.94           C
HETATM   20  C11 RET A 601     -16.935  41.157  -4.734  1.00 19.08           C
HETATM   21  C12 RET A 601     -17.168  39.856  -4.495  1.00 19.42           C
HETATM   22  C13 RET A 601     -17.575  38.778  -5.424  1.00 19.86           C
HETATM   23  C14 RET A 601     -17.530  37.563  -4.851  1.00 19.77           C
HETATM   24  C15 RET A 601     -17.720  36.236  -5.349  1.00 19.41           C
HETATM   25  C16 RET A 601     -13.985  44.400   0.445  1.00 15.66           C
HETATM   26  C17 RET A 601     -16.424  44.697   0.813  1.00 15.02           C
HETATM   27  C18 RET A 601     -15.086  48.459  -2.367  1.00 13.86           C
HETATM   28  C19 RET A 601     -16.809  44.333  -4.922  1.00 14.23           C
HETATM   29  C20 RET A 601     -17.988  39.052  -6.862  1.00 21.55           C
END
'''

# both states of 1cwq with their letters
ret_two_states_str = '''\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N  ALYS A 216     -21.574  34.703  -8.517  0.65 18.22           N
ATOM      2  CA ALYS A 216     -20.769  33.578  -8.962  0.65 19.08           C
ATOM      3  C  ALYS A 216     -21.590  32.565  -9.761  0.65 19.79           C
ATOM      4  O  ALYS A 216     -21.363  32.386 -10.964  0.65 20.78           O
ATOM      5  CB ALYS A 216     -20.105  32.909  -7.759  0.65 19.70           C
ATOM      6  CG ALYS A 216     -19.114  33.833  -7.048  0.65 17.90           C
ATOM      7  CD ALYS A 216     -18.267  33.098  -6.021  0.65 17.69           C
ATOM      8  CE ALYS A 216     -17.108  33.963  -5.514  0.65 18.82           C
ATOM      9  NZ ALYS A 216     -17.542  35.065  -4.661  0.65 17.03           N
ATOM     10  N  BLYS B 216     -20.829  33.982  -7.623  0.35  8.33           N
ATOM     11  CA BLYS B 216     -20.094  32.735  -7.879  0.35  8.31           C
ATOM     12  C  BLYS B 216     -20.820  31.672  -8.710  0.35  8.14           C
ATOM     13  O  BLYS B 216     -20.182  30.825  -9.369  0.35  6.71           O
ATOM     14  CB BLYS B 216     -19.639  32.117  -6.542  0.35  9.33           C
ATOM     15  CG BLYS B 216     -18.478  32.857  -5.847  0.35 11.06           C
ATOM     16  CD BLYS B 216     -18.914  33.840  -4.790  0.35 11.34           C
ATOM     17  CE BLYS B 216     -17.783  34.765  -4.346  0.35 12.38           C
ATOM     18  NZ BLYS B 216     -17.299  35.616  -5.436  0.35 13.29           N
HETATM   19  C1 ARET A 601     -15.139  45.406   0.368  0.40 15.43           C
HETATM   20  C2 ARET A 601     -14.834  46.402   1.579  0.40 15.10           C
HETATM   21  C3 ARET A 601     -14.187  47.672   1.302  0.40 15.88           C
HETATM   22  C4 ARET A 601     -14.744  48.418   0.102  0.40 14.40           C
HETATM   23  C5 ARET A 601     -15.045  47.556  -1.131  0.40 15.84           C
HETATM   24  C6 ARET A 601     -15.234  46.178  -1.068  0.40 14.91           C
HETATM   25  C7 ARET A 601     -15.534  45.384  -2.365  0.40 15.22           C
HETATM   26  C8 ARET A 601     -15.959  44.124  -2.542  0.40 15.67           C
HETATM   27  C9 ARET A 601     -16.413  43.460  -3.748  0.40 16.38           C
HETATM   28  C10ARET A 601     -16.466  42.099  -3.718  0.40 17.94           C
HETATM   29  C11ARET A 601     -16.935  41.157  -4.734  0.40 19.08           C
HETATM   30  C12ARET A 601     -17.168  39.856  -4.495  0.40 19.42           C
HETATM   31  C13ARET A 601     -17.575  38.778  -5.424  0.40 19.86           C
HETATM   32  C14ARET A 601     -17.530  37.563  -4.851  0.40 19.77           C
HETATM   33  C15ARET A 601     -17.720  36.236  -5.349  0.40 19.41           C
HETATM   34  C16ARET A 601     -13.985  44.400   0.445  0.40 15.66           C
HETATM   35  C17ARET A 601     -16.424  44.697   0.813  0.40 15.02           C
HETATM   36  C18ARET A 601     -15.086  48.459  -2.367  0.40 13.86           C
HETATM   37  C19ARET A 601     -16.809  44.333  -4.922  0.40 14.23           C
HETATM   38  C20ARET A 601     -17.988  39.052  -6.862  0.40 21.55           C
HETATM   39  C1 BRET B 601     -15.001  45.271   0.336  0.60 15.27           C
HETATM   40  C2 BRET B 601     -14.707  46.212   1.580  0.60 15.12           C
HETATM   41  C3 BRET B 601     -14.880  47.660   1.445  0.60 15.95           C
HETATM   42  C4 BRET B 601     -14.703  48.319   0.075  0.60 14.97           C
HETATM   43  C5 BRET B 601     -14.977  47.443  -1.143  0.60 16.18           C
HETATM   44  C6 BRET B 601     -15.122  46.065  -1.076  0.60 15.56           C
HETATM   45  C7 BRET B 601     -15.393  45.258  -2.328  0.60 16.53           C
HETATM   46  C8 BRET B 601     -15.585  43.985  -2.748  0.60 20.71           C
HETATM   47  C9 BRET B 601     -16.151  43.520  -4.009  0.60 20.36           C
HETATM   48  C10BRET B 601     -16.172  42.203  -4.171  0.60 23.23           C
HETATM   49  C11BRET B 601     -16.729  41.353  -5.216  0.60 23.16           C
HETATM   50  C12BRET B 601     -17.147  40.093  -5.192  0.60 21.31           C
HETATM   51  C13BRET B 601     -17.721  39.346  -6.335  0.60 20.82           C
HETATM   52  C14BRET B 601     -17.788  37.947  -6.279  0.60 19.72           C
HETATM   53  C15BRET B 601     -17.222  36.968  -5.356  0.60 16.67           C
HETATM   54  C16BRET B 601     -13.838  44.266   0.252  0.60 15.18           C
HETATM   55  C17BRET B 601     -16.287  44.563   0.830  0.60 15.48           C
HETATM   56  C18BRET B 601     -15.044  48.367  -2.358  0.60 13.22           C
HETATM   57  C19BRET B 601     -16.675  44.480  -4.993  0.60 18.42           C
HETATM   58  C20BRET B 601     -18.200  40.167  -7.562  0.60 21.40           C
END
'''

# Lys A 226 and PLP of 1c0n
plp_str = '''\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N   LYS A 226      35.245  50.011   6.617  1.00 18.96           N
ATOM      2  CA  LYS A 226      34.391  51.060   7.161  1.00 12.38           C
ATOM      3  C   LYS A 226      34.998  51.558   8.463  1.00 17.63           C
ATOM      4  O   LYS A 226      34.644  52.626   8.962  1.00 26.77           O
ATOM      5  CB  LYS A 226      32.983  50.524   7.426  1.00  8.70           C
ATOM      6  CG  LYS A 226      32.060  50.549   6.220  1.00  6.86           C
ATOM      7  CD  LYS A 226      30.743  49.877   6.547  1.00 13.35           C
ATOM      8  CE  LYS A 226      29.885  49.700   5.309  1.00 18.18           C
ATOM      9  NZ  LYS A 226      28.765  48.957   5.854  1.00 13.54           N
HETATM   10  N1  PLP A 500      25.432  45.296   7.036  1.00  7.95           N
HETATM   11  C2  PLP A 500      25.467  46.589   7.460  1.00  8.34           C
HETATM   12  C2A PLP A 500      24.577  47.019   8.619  1.00  5.73           C
HETATM   13  C3  PLP A 500      26.296  47.496   6.837  1.00  4.58           C
HETATM   14  O3  PLP A 500      26.340  48.795   7.268  1.00  9.50           O
HETATM   15  C4  PLP A 500      27.085  47.101   5.784  1.00  4.91           C
HETATM   16  C4A PLP A 500      27.994  48.125   5.088  1.00  8.44           C
HETATM   17  C5  PLP A 500      27.036  45.780   5.360  1.00 11.72           C
HETATM   18  C6  PLP A 500      26.211  44.894   5.993  1.00 13.08           C
HETATM   19  C5A PLP A 500      27.860  45.289   4.171  1.00 12.01           C
HETATM   20  O4P PLP A 500      29.230  45.100   4.523  1.00 15.65           O
HETATM   21  P   PLP A 500      30.337  44.852   3.379  1.00 12.00           P
HETATM   22  O1P PLP A 500      29.969  45.626   2.170  1.00 14.70           O
HETATM   23  O2P PLP A 500      30.150  43.290   3.044  1.00 24.02           O
HETATM   24  O3P PLP A 500      31.663  45.031   4.000  1.00 22.24           O
END
'''

# a link LYS-PLP to give as a restraints file, for a GeoStd without it
lys_plp_link_cif = '''\
data_link_list
loop_
_chem_link.id
_chem_link.comp_id_1
_chem_link.mod_id_1
_chem_link.group_comp_1
_chem_link.comp_id_2
_chem_link.mod_id_2
_chem_link.group_comp_2
_chem_link.name
 LYS-PLP  LYS  .  .  PLP  .  .  other_description
data_link_LYS-PLP
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
 LYS-PLP  1  NZ  2  C4A  double  1.273  0.020
loop_
_chem_link_angle.link_id
_chem_link_angle.atom_1_comp_id
_chem_link_angle.atom_id_1
_chem_link_angle.atom_2_comp_id
_chem_link_angle.atom_id_2
_chem_link_angle.atom_3_comp_id
_chem_link_angle.atom_id_3
_chem_link_angle.value_angle
_chem_link_angle.value_angle_esd
 LYS-PLP  1  CE  1  NZ   2  C4A  119.260  3.000
 LYS-PLP  1  NZ  2  C4A  2  C4   120.090  3.000
 LYS-PLP  1  NZ  2  C4A  2  H4A  121.320  3.000
loop_
_chem_link_plane.link_id
_chem_link_plane.plane_id
_chem_link_plane.atom_comp_id
_chem_link_plane.atom_id
_chem_link_plane.dist_esd
 LYS-PLP  plan-1  1  CE   0.020
 LYS-PLP  plan-1  1  NZ   0.020
 LYS-PLP  plan-1  2  C4A  0.020
 LYS-PLP  plan-1  2  C4   0.020
'''

# Lys B 29 and its myristoyl group of 9lve: an amide
amide_str = '''\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N   LYS B  29      16.944   8.833 -22.601  1.00 38.74           N
ATOM      2  CA  LYS B  29      17.813   9.714 -23.374  1.00 36.45           C
ATOM      3  C   LYS B  29      19.045  10.106 -22.565  1.00 35.27           C
ATOM      4  O   LYS B  29      20.147  10.224 -23.100  1.00 35.37           O
ATOM      5  CB  LYS B  29      17.056  10.970 -23.816  1.00 35.87           C
ATOM      6  CG  LYS B  29      16.762  11.033 -25.307  1.00 35.33           C
ATOM      7  CD  LYS B  29      15.931   9.845 -25.758  1.00 36.92           C
ATOM      8  CE  LYS B  29      14.584   9.807 -25.050  1.00 37.79           C
ATOM      9  NZ  LYS B  29      13.830   8.562 -25.363  1.00 38.89           N
ATOM     10  OXT LYS B  29      18.963  10.311 -21.355  1.00 35.60           O
HETATM   11  C1  MYR B 104      13.493   8.640 -26.750  1.00 40.04           C
HETATM   12  O1  MYR B 104      12.731   9.210 -27.561  1.00 41.35           O
HETATM   13  C2  MYR B 104      13.804   7.169 -26.895  1.00 41.77           C
HETATM   14  C3  MYR B 104      14.520   6.936 -28.220  1.00 42.57           C
HETATM   15  C4  MYR B 104      13.983   5.687 -28.906  1.00 44.98           C
HETATM   16  C5  MYR B 104      12.469   5.777 -29.050  1.00 45.09           C
HETATM   17  C6  MYR B 104      11.926   4.646 -29.915  1.00 48.48           C
HETATM   18  C7  MYR B 104      10.410   4.738 -30.029  1.00 50.25           C
HETATM   19  C8  MYR B 104       9.898   3.886 -31.184  1.00 52.39           C
HETATM   20  C9  MYR B 104       8.392   4.047 -31.354  1.00 51.69           C
HETATM   21  C10 MYR B 104       7.619   3.029 -30.526  1.00 52.26           C
HETATM   22  C11 MYR B 104       7.461   1.726 -31.298  1.00 52.88           C
HETATM   23  C12 MYR B 104       6.992   0.610 -30.375  1.00 53.99           C
HETATM   24  C13 MYR B 104       5.594   0.864 -29.822  1.00 52.61           C
HETATM   25  C14 MYR B 104       5.240  -0.174 -28.760  1.00 53.69           C
END
'''

# Ser A 69 and aztreonam of 5ksc: an ester
ester_str = '''\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N   SER A  69      41.900 -22.368  10.575  1.00 27.46           N
ATOM      2  CA  SER A  69      40.676 -21.569  10.549  1.00 27.47           C
ATOM      3  C   SER A  69      39.443 -22.317  11.062  1.00 28.71           C
ATOM      4  O   SER A  69      38.324 -21.823  10.935  1.00 27.92           O
ATOM      5  CB  SER A  69      40.410 -21.068   9.127  1.00 29.30           C
ATOM      6  OG  SER A  69      41.421 -20.167   8.706  1.00 31.99           O
HETATM    7  C7  AZR A 301      41.186 -18.318   5.203  1.00 32.49           C
HETATM    8  S8  AZR A 301      49.617 -19.510   6.393  1.00 30.15           S
HETATM    9  O9  AZR A 301      42.802 -21.684   7.845  1.00 29.48           O
HETATM   10  O10 AZR A 301      44.381 -17.849   5.418  1.00 32.31           O
HETATM   11  O11 AZR A 301      44.881 -19.988   2.960  1.00 32.81           O
HETATM   12  N12 AZR A 301      40.547 -20.475   6.032  1.00 30.60           N
HETATM   13  N13 AZR A 301      43.946 -19.987   6.097  1.00 29.65           N
HETATM   14  N14 AZR A 301      46.072 -19.866   3.621  1.00 31.43           N
HETATM   15  N15 AZR A 301      47.626 -18.206   6.749  1.00 31.76           N
HETATM   16  N16 AZR A 301      49.825 -17.803   8.180  1.00 36.35           N
HETATM   17  S17 AZR A 301      40.071 -21.815   5.210  1.00 29.12           S
HETATM   18  C18 AZR A 301      41.652 -19.709   5.578  1.00 29.42           C
HETATM   19  C19 AZR A 301      42.700 -19.620   6.668  1.00 29.50           C
HETATM   20  C20 AZR A 301      42.346 -20.556   7.803  1.00 30.61           C
HETATM   21  C21 AZR A 301      44.751 -19.006   5.464  1.00 31.68           C
HETATM   22  C22 AZR A 301      46.071 -19.400   4.838  1.00 30.43           C
HETATM   23  C23 AZR A 301      45.015 -19.773   1.574  1.00 34.77           C
HETATM   24  C24 AZR A 301      47.366 -19.244   5.602  1.00 32.85           C
HETATM   25  C25 AZR A 301      48.571 -20.015   5.404  1.00 32.45           C
HETATM   26  C26 AZR A 301      48.965 -18.373   7.209  1.00 31.88           C
HETATM   27  C27 AZR A 301      43.633 -19.772   0.959  1.00 34.44           C
HETATM   28  C28 AZR A 301      45.668 -18.434   1.288  1.00 33.68           C
HETATM   29  C29 AZR A 301      45.820 -20.894   0.950  1.00 34.14           C
HETATM   30  O30 AZR A 301      46.097 -20.861  -0.279  1.00 34.89           O
HETATM   31  O31 AZR A 301      46.208 -21.865   1.651  1.00 35.52           O
HETATM   32  O32 AZR A 301      41.267 -22.617   4.755  1.00 29.88           O
HETATM   33  O33 AZR A 301      39.134 -22.656   6.040  1.00 30.32           O
HETATM   34  O34 AZR A 301      39.182 -21.455   4.045  1.00 29.69           O
END
'''

# Asn A 368 and its NAG of 3ib2: the link stands for O1, a single bond
glycan_str = '''\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N   ASN A 368      41.472   4.892  22.649  1.00 34.65           N
ATOM      2  CA  ASN A 368      40.646   6.073  22.902  1.00 35.47           C
ATOM      3  C   ASN A 368      39.164   5.714  23.224  1.00 34.28           C
ATOM      4  O   ASN A 368      38.487   6.449  23.939  1.00 34.33           O
ATOM      5  CB  ASN A 368      40.786   7.125  21.799  1.00 35.78           C
ATOM      6  CG  ASN A 368      42.071   7.977  21.957  1.00 42.06           C
ATOM      7  OD1 ASN A 368      42.690   8.015  23.036  1.00 37.49           O
ATOM      8  ND2 ASN A 368      42.470   8.657  20.868  1.00 52.08           N
HETATM    9  C1  NAG A 687      43.612   9.529  21.092  1.00 66.36           C
HETATM   10  C2  NAG A 687      43.878   9.849  19.615  1.00 73.21           C
HETATM   11  C3  NAG A 687      44.889  10.998  19.472  1.00 77.38           C
HETATM   12  C4  NAG A 687      44.711  12.179  20.461  1.00 80.52           C
HETATM   13  C5  NAG A 687      44.029  11.838  21.812  1.00 76.88           C
HETATM   14  C6  NAG A 687      43.179  13.004  22.335  1.00 76.97           C
HETATM   15  C7  NAG A 687      43.641   7.995  17.886  1.00 70.78           C
HETATM   16  C8  NAG A 687      44.491   7.092  17.041  1.00 70.75           C
HETATM   17  N2  NAG A 687      44.316   8.667  18.856  1.00 72.69           N
HETATM   18  O3  NAG A 687      44.756  11.519  18.159  1.00 78.75           O
HETATM   19  O4  NAG A 687      45.942  12.913  20.633  1.00 87.61           O
HETATM   20  O5  NAG A 687      43.163  10.712  21.751  1.00 72.32           O
HETATM   21  O6  NAG A 687      42.157  13.339  21.419  1.00 77.32           O
HETATM   22  O7  NAG A 687      42.420   8.033  17.659  1.00 67.08           O
END
'''

# 1cwq before its conformers had letters: NZ of chain B 0.75 A from C15 of
# the retinal of chain A, joined by automatic linking
false_link_str = '''\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N   LYS B 216     -20.829  33.982  -7.623  1.00  8.33           N
ATOM      2  CA  LYS B 216     -20.094  32.735  -7.879  1.00  8.31           C
ATOM      3  C   LYS B 216     -20.820  31.672  -8.710  1.00  8.14           C
ATOM      4  O   LYS B 216     -20.182  30.825  -9.369  1.00  6.71           O
ATOM      5  CB  LYS B 216     -19.639  32.117  -6.542  1.00  9.33           C
ATOM      6  CG  LYS B 216     -18.478  32.857  -5.847  1.00 11.06           C
ATOM      7  CD  LYS B 216     -18.914  33.840  -4.790  1.00 11.34           C
ATOM      8  CE  LYS B 216     -17.783  34.765  -4.346  1.00 12.38           C
ATOM      9  NZ  LYS B 216     -17.299  35.616  -5.436  1.00 13.29           N
HETATM   10  C1  RET A 601     -15.139  45.406   0.368  1.00 15.43           C
HETATM   11  C2  RET A 601     -14.834  46.402   1.579  1.00 15.10           C
HETATM   12  C3  RET A 601     -14.187  47.672   1.302  1.00 15.88           C
HETATM   13  C4  RET A 601     -14.744  48.418   0.102  1.00 14.40           C
HETATM   14  C5  RET A 601     -15.045  47.556  -1.131  1.00 15.84           C
HETATM   15  C6  RET A 601     -15.234  46.178  -1.068  1.00 14.91           C
HETATM   16  C7  RET A 601     -15.534  45.384  -2.365  1.00 15.22           C
HETATM   17  C8  RET A 601     -15.959  44.124  -2.542  1.00 15.67           C
HETATM   18  C9  RET A 601     -16.413  43.460  -3.748  1.00 16.38           C
HETATM   19  C10 RET A 601     -16.466  42.099  -3.718  1.00 17.94           C
HETATM   20  C11 RET A 601     -16.935  41.157  -4.734  1.00 19.08           C
HETATM   21  C12 RET A 601     -17.168  39.856  -4.495  1.00 19.42           C
HETATM   22  C13 RET A 601     -17.575  38.778  -5.424  1.00 19.86           C
HETATM   23  C14 RET A 601     -17.530  37.563  -4.851  1.00 19.77           C
HETATM   24  C15 RET A 601     -17.720  36.236  -5.349  1.00 19.41           C
HETATM   25  C16 RET A 601     -13.985  44.400   0.445  1.00 15.66           C
HETATM   26  C17 RET A 601     -16.424  44.697   0.813  1.00 15.02           C
HETATM   27  C18 RET A 601     -15.086  48.459  -2.367  1.00 13.86           C
HETATM   28  C19 RET A 601     -16.809  44.333  -4.922  1.00 14.23           C
HETATM   29  C20 RET A 601     -17.988  39.052  -6.862  1.00 21.55           C
END
'''

# the O of the aldehyde, on the C15 - NZ line of ret_str, 1.218 A from C15
o1_line = ('HETATM   30  O1  RET A 601     -17.562  35.195  -4.737  1.00 30.00'
  '           O')

def geostd_is_there():
  """the dictionaries of the ligands of these tests are in chem_data"""
  return all(libtbx.env.find_in_repositories(
    relative_path="chem_data/geostd/%s/data_%s.cif" % (code[0].lower(), code),
    test=os.path.isfile) is not None
    for code in ("RET", "PLP", "MYR", "AZR", "NAG"))

def model_of(text, restraint_objects=None):
  return mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=text.splitlines()), restraint_objects=restraint_objects,
    log=null_out())

def lys_plp_link_objects(link_cif=lys_plp_link_cif):
  """link_cif as the restraint_objects of model_of() and place()"""
  return [("lys_plp_link.cif",
    iotbx.cif.reader(input_string=link_cif).model())]

def place(text, restraint_objects=None, **kw):
  o = reduce_hydrogen.place_hydrogens(
    model=model_of(text, restraint_objects), **kw)
  o.run()
  return o

def find(model, resname, name, altloc=''):
  found = [a for a in model.get_hierarchy().atoms()
    if a.parent().resname.strip() == resname and a.name.strip() == name
    and a.parent().altloc.strip() == altloc]
  assert len(found) == 1, (resname, name, altloc, len(found))
  return found[0]

def bonded_h(model, parent):
  """the H/D bonded to parent in the restraints of the model"""
  if model.get_restraints_manager() is None:
    model.process(make_restraints=True, pdb_interpretation_params=
      reduce_hydrogen.get_reduce_pdb_interpretation_params(False))
  atoms = model.get_hierarchy().atoms()
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  out = []
  for p in simple:
    if parent.i_seq in p.i_seqs:
      other = atoms[p.i_seqs[0] if p.i_seqs[1] == parent.i_seq else p.i_seqs[1]]
      if other.element.strip() in ('H', 'D'): out.append(other)
  return sorted(out, key=lambda a: a.name)

def names(atoms):
  return [a.name.strip() for a in atoms]

def check_planar_h(model, resname, h, c, neighbour, altloc='',
    partner=('LYS', 'NZ')):
  """h is at C-H distance from c, in the plane of c, neighbour and partner
  (NZ of the Lys), and on the side away from both"""
  def get(resname, name):
    found = [a for a in model.get_hierarchy().atoms()
      if a.parent().resname.strip() == resname and a.name.strip() == name
      and a.parent().altloc.strip() in ('', altloc)]
    assert len(found) == 1, (resname, name, altloc, len(found))
    return found[0]
  lys = get(*partner)
  h, c, x = [get(resname, n) for n in (h, c, neighbour)]
  pc = matrix.col(c.xyz)
  v, a, b = [matrix.col(s.xyz) - pc for s in (h, x, lys)]
  assert 0.9 < v.length() < 1.12, v.length()
  normal = a.cross(b).normalize()
  assert abs(v.dot(normal)) < 0.02, v.dot(normal)
  for w in (a, b):
    assert 110 < v.angle(w, deg=True) < 130, v.angle(w, deg=True)

def not_placed_names(o, resname):
  return sorted(r.h_name for r in o.not_placed if r.resname == resname)

def without(text, resname):
  return '\n'.join(l for l in text.splitlines() if l[17:20] != resname) + '\n'

def test_schiff_base_carbon_keeps_its_h():
  """Lys-retinal and Lys-PLP: one H on the carbon, one on NZ."""
  for text, resname, c, h, neighbour in (
      (ret_str, 'RET', 'C15', 'H15', 'C14'),
      (plp_str, 'PLP', 'C4A', 'H4A', 'C4')):
    o = place(text)
    m = o.get_model()
    assert names(bonded_h(m, find(m, resname, c))) == [h], resname
    check_planar_h(m, resname, h, c, neighbour)
    assert h not in not_placed_names(o, resname), not_placed_names(o, resname)
    assert names(bonded_h(m, find(m, 'LYS', 'NZ'))) == ['HZ1'], resname
  print("test_schiff_base_carbon_keeps_its_h OK")

def test_what_stays():
  """No H on the carbon: the aldehyde without its Lys, an amide, an ester, a
  link too short to be a bond. The intact aldehyde and C1 of an N-glycan
  keep their H."""
  # the O is absent and nothing is in its place
  o = place(without(ret_str, 'LYS'))
  m = o.get_model()
  assert bonded_h(m, find(m, 'RET', 'C15')) == []
  assert [(r.h_name, r.cause) for r in o.not_placed if r.parent == 'C15'] == [
    ('H15', 'missing_neighbour')], [(r.h_name, r.cause) for r in o.not_placed]
  # the aldehyde with its O
  o = place(without(ret_str, 'LYS').replace('END', o1_line + '\nEND'))
  m = o.get_model()
  assert names(bonded_h(m, find(m, 'RET', 'C15'))) == ['H15']
  # amide: NZ - C1(=O1); O2 of the acid is absent
  o = place(amide_str)
  m = o.get_model()
  assert bonded_h(m, find(m, 'MYR', 'C1')) == []
  assert names(bonded_h(m, find(m, 'LYS', 'NZ'))) == ['HZ1']
  assert names(bonded_h(m, find(m, 'MYR', 'C2'))) == ['H21', 'H22']
  # ester: Ser OG - C20(=O9) of the opened lactam
  o = place(ester_str)
  m = o.get_model()
  assert bonded_h(m, find(m, 'AZR', 'C20')) == []
  assert bonded_h(m, find(m, 'SER', 'OG')) == []
  # N-glycan: ND2 - C1 where the dictionary has C1 - O1, single: C1 keeps H1
  o = place(glycan_str)
  m = o.get_model()
  assert names(bonded_h(m, find(m, 'NAG', 'C1'))) == ['H1']
  assert names(bonded_h(m, find(m, 'ASN', 'ND2'))) == ['HD21']
  # 0.75 A between NZ and C15: not a bond that stands for the O
  o = place(false_link_str)
  m = o.get_model()
  assert find(m, 'LYS', 'NZ').distance(find(m, 'RET', 'C15')) < 0.8
  assert bonded_h(m, find(m, 'RET', 'C15')) == []
  assert [(r.h_name, r.cause) for r in o.not_placed if r.parent == 'C15'] == [
    ('H15', 'missing_neighbour')]
  assert names(bonded_h(m, find(m, 'LYS', 'NZ'))) == ['HZ1']
  print("test_what_stays OK")

def test_command_two_states():
  """mmtbx.reduce2 on the two states of 1cwq as conformers A and B. Its files
  are in a temporary directory."""
  with tempfile.TemporaryDirectory() as tmp:
    fn_in, fn_out, fn_desc = [os.path.join(tmp, fn) for fn in (
      "two_states.pdb", "two_states_out.pdb", "two_states_out.txt")]
    with open(fn_in, "w") as f:
      f.write(ret_two_states_str)
    run_program(program_class=reduce2.Program, logger=null_out(), args=[
      fn_in, "approach=add", "output.filename=" + fn_out,
      "output.description_file_name=" + fn_desc])
    with open(fn_out) as f:
      m = model_of(f.read())
    with open(fn_desc) as f:
      assert 'H15' not in f.read()
  for altloc in 'AB':
    check_planar_h(m, 'RET', 'H15', 'C15', 'C14', altloc)
    hz = [a for a in m.get_hierarchy().atoms() if a.name.strip()[:2] == 'HZ'
      and a.parent().altloc == altloc]
    assert names(hz) == ['HZ1'], (altloc, names(hz))
  print("test_command_two_states OK")

def test_place_and_optimize():
  """place_and_optimize_hydrogens(): H4A of PLP is there."""
  from mmtbx.hydrogens import place_and_optimize_hydrogens
  dm = DataManager(['model'])
  dm.process_model_str("plp.pdb", plp_str)
  m = place_and_optimize_hydrogens(model=dm.get_model(), log=null_out())
  assert names(bonded_h(m, find(m, 'PLP', 'C4A'))) == ['H4A']
  check_planar_h(m, 'PLP', 'H4A', 'C4A', 'C4')
  assert names(bonded_h(m, find(m, 'LYS', 'NZ'))) == ['HZ1']
  print("test_place_and_optimize OK")

def test_clashscore2():
  """clashscore2 interprets the model with H again for probe2: C15 - H15 is
  a bond there, and no clash is listed on the link."""
  from mmtbx.probe import Helpers
  from mmtbx.validation import clashscore2
  dm = DataManager()
  dm.process_model_str('model', ret_str)
  probe = iotbx.phil.parse(Helpers.probe_phil_parameters).extract().probe
  cs = clashscore2.clashscore2(probe_parameters=probe, data_manager=dm,
    keep_hydrogens=False, keep_processed_model=True, out=null_out())
  m = cs.processed_model
  assert names(bonded_h(m, find(m, 'RET', 'C15'))) == ['H15']
  assert names(bonded_h(m, find(m, 'LYS', 'NZ'))) == ['HZ1']
  link = ('NZ', 'HZ1', 'C15', 'H15')
  on_link = [c.id_str() for c in cs.results if
    set(a.resname.strip() for a in c.atoms_info) == set(['LYS', 'RET'])
    and all(a.name.strip() in link for a in c.atoms_info)]
  assert on_link == [], on_link
  print("test_clashscore2 OK")

def with_h_on_c15(name, element):
  """ret_str with the H of C15 in the input, opposite C14 and NZ"""
  m = model_of(ret_str)
  c, a, n = [matrix.col(find(m, r, x).xyz) for r, x in
    (('RET', 'C15'), ('RET', 'C14'), ('LYS', 'NZ'))]
  h = c - ((a - c).normalize() + (n - c).normalize()).normalize() * 0.93
  line = ('HETATM   30  %s RET A 601    %8.3f%8.3f%8.3f  1.00 30.00'
    '           %s') % ((name,) + tuple(h) + (element,))
  return ret_str.replace('END', line + '\nEND')

def test_h_and_d_of_the_input():
  """H15 or D15 in the input, kept: it stays, one on C15."""
  for name, element in (('H15', 'H'), ('D15', 'D')):
    o = place(with_h_on_c15(name, element), keep_existing_H=True)
    m = o.get_model()
    on_c = bonded_h(m, find(m, 'RET', 'C15'))
    assert names(on_c) == [name], names(on_c)
    assert on_c[0].element.strip() == element
    check_planar_h(m, 'RET', name, 'C15', 'C14')
    assert name not in not_placed_names(o, 'RET')
    assert len(bonded_h(m, find(m, 'LYS', 'NZ'))) == 1
  print("test_h_and_d_of_the_input OK")

def bond_exists(model, a, b):
  bonded_h(model, a) # restraints, if the model has none yet
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  return any(set(p.i_seqs) == set((a.i_seq, b.i_seq)) for p in simple)

def test_link_length():
  """The Lys moved along C15 - NZ: with the bond proxy there, the H stays up
  to 1.25 x the ideal of the proxy (1.43 A: 1.7875 A)."""
  m = model_of(ret_str)
  c, n = [matrix.col(find(m, r, x).xyz) for r, x in
    (('RET', 'C15'), ('LYS', 'NZ'))]
  for distance, expected in ((1.78, ['H15']), (1.80, [])):
    move = (n - c).normalize() * (distance - (n - c).length())
    rows = []
    for l in ret_str.splitlines():
      if l[17:20] == 'LYS':
        xyz = matrix.col([float(l[i:i+8]) for i in (30, 38, 46)]) + move
        l = l[:30] + '%8.3f%8.3f%8.3f' % tuple(xyz) + l[54:]
      rows.append(l)
    m = place('\n'.join(rows) + '\n').get_model()
    carbon = find(m, 'RET', 'C15')
    assert bond_exists(m, carbon, find(m, 'LYS', 'NZ')), distance
    assert abs(carbon.distance(find(m, 'LYS', 'NZ')) - distance) < 0.002
    assert names(bonded_h(m, carbon)) == expected, distance
  print("test_link_length OK")

if __name__ == "__main__":
  if not geostd_is_there():
    print("chem_data missing, skipping test")
  else:
    test_schiff_base_carbon_keeps_its_h()
    test_what_stays()
    test_command_two_states()
    test_place_and_optimize()
    test_clashscore2()
    test_h_and_d_of_the_input()
    test_link_length()
  print("OK")
