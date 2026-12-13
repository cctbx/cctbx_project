"""reduce2 Optimizer: a rotatable H (OH, SH, SeH) is kept at least 2.0 A
(Movers.MetalFloorDistance) from the metals near its parent: in each altloc
from those of that altloc, and an H without altloc in a residue without
altlocs from those of every altloc. A metal at occupancy 0 does not count.
Models: 1MNZ, residues within 4 A of Mg 389 and Tris 392, whose O2 is on the
Mg (2.31 A). Without the rule, HO2 is placed 1.75 A from the Mg. 4DVO
(neutron), sorbitol A 404 with Ni A 401 (occupancy 0.50) and Ni A 403, all
outside placement's Ni-O window (to 2.15 A): O1 2.41 A from Ni 401, O2
between them (2.16 and 2.19 A); the deposited DO1 is 2.38 A from Ni 401, DO2
2.09 A from Ni 403; also with the residues and waters within 5 A of O2. 4QDW
(neutron and X-ray), residues within 5 A of O2 of arabinose A 404 (O2 2.37 A
from Ni A 401, 2.32 A from Ni A 403): the deposited HO2 is 2.05 A from Ni 403
and donates to Glu 181 OE2 (1.83 A). 3KCL (neutron and X-ray), residues within
5 A of O3 of glucose A 401 (O3 2.43 A from Cd A 392): the deposited DO3 is
2.95 A from the Cd and donates to water 1001 (1.67 A).
"""
from libtbx.utils import null_out
from iotbx.cli_parser import run_program
from scitbx import matrix
from mmtbx.programs import reduce2

pdb_1mnz = """\
CRYST1   93.880   99.680  102.900  90.00  90.00  90.00 I 2 2 2
ATOM    120  N   TRP A  16      36.520  25.459  63.264  1.00  8.60           N
ATOM    121  CA  TRP A  16      37.638  25.635  62.338  1.00  8.12           C
ATOM    122  C   TRP A  16      38.738  26.600  62.804  1.00  8.25           C
ATOM    123  O   TRP A  16      39.761  26.755  62.105  1.00  9.70           O
ATOM    124  CB  TRP A  16      37.084  26.170  60.971  1.00  8.52           C
ATOM    125  CG  TRP A  16      36.544  27.597  61.087  1.00  8.54           C
ATOM    126  CD1 TRP A  16      37.277  28.742  60.854  1.00  9.24           C
ATOM    127  CD2 TRP A  16      35.220  28.039  61.456  1.00  8.62           C
ATOM    128  NE1 TRP A  16      36.508  29.882  61.042  1.00  9.58           N
ATOM    129  CE2 TRP A  16      35.245  29.482  61.405  1.00  8.72           C
ATOM    130  CE3 TRP A  16      33.981  27.430  61.774  1.00  8.63           C
ATOM    131  CZ2 TRP A  16      34.115  30.257  61.714  1.00  9.40           C
ATOM    132  CZ3 TRP A  16      32.888  28.197  62.058  1.00  9.20           C
ATOM    133  CH2 TRP A  16      32.920  29.596  62.014  1.00  9.44           C
ATOM    426  N   HIS A  54      30.941  25.089  60.159  1.00  9.05           N
ATOM    427  CA  HIS A  54      30.530  24.791  58.796  1.00  9.16           C
ATOM    428  C   HIS A  54      30.043  23.327  58.743  1.00  9.74           C
ATOM    429  O   HIS A  54      30.631  22.475  59.437  1.00 10.37           O
ATOM    430  CB  HIS A  54      31.691  24.907  57.775  1.00  9.64           C
ATOM    431  CG  HIS A  54      32.374  26.255  57.723  1.00  9.11           C
ATOM    432  ND1 HIS A  54      33.365  26.613  58.583  1.00  9.90           N
ATOM    433  CD2 HIS A  54      32.234  27.356  56.900  1.00  9.79           C
ATOM    434  CE1 HIS A  54      33.751  27.857  58.306  1.00  9.83           C
ATOM    435  NE2 HIS A  54      33.088  28.362  57.306  1.00 10.23           N
ATOM    744  N   PHE A  94      33.328  26.974  49.745  1.00  9.23           N
ATOM    745  CA  PHE A  94      34.600  27.490  49.253  1.00  9.19           C
ATOM    746  C   PHE A  94      35.763  26.504  49.171  1.00  9.36           C
ATOM    747  O   PHE A  94      36.681  26.756  48.350  1.00  9.54           O
ATOM    748  CB  PHE A  94      35.049  28.758  50.093  1.00  9.53           C
ATOM    749  CG  PHE A  94      35.035  28.506  51.606  1.00  9.27           C
ATOM    750  CD1 PHE A  94      36.116  27.953  52.238  1.00 10.23           C
ATOM    751  CD2 PHE A  94      33.892  28.842  52.342  1.00  9.56           C
ATOM    752  CE1 PHE A  94      36.079  27.734  53.619  1.00 11.09           C
ATOM    753  CE2 PHE A  94      33.859  28.593  53.703  1.00 10.69           C
ATOM    754  CZ  PHE A  94      34.935  28.035  54.335  1.00 11.01           C
ATOM   1090  N   TRP A 137      29.188  33.441  54.097  1.00  9.40           N
ATOM   1091  CA  TRP A 137      30.400  34.126  53.616  1.00  8.29           C
ATOM   1092  C   TRP A 137      30.666  33.642  52.211  1.00  8.42           C
ATOM   1093  O   TRP A 137      31.113  32.493  51.989  1.00  9.33           O
ATOM   1094  CB  TRP A 137      31.650  33.819  54.498  1.00  9.33           C
ATOM   1095  CG  TRP A 137      32.910  34.378  53.901  1.00  8.65           C
ATOM   1096  CD1 TRP A 137      33.215  35.679  53.579  1.00 10.09           C
ATOM   1097  CD2 TRP A 137      34.094  33.624  53.519  1.00  8.27           C
ATOM   1098  NE1 TRP A 137      34.479  35.791  53.039  1.00 10.29           N
ATOM   1099  CE2 TRP A 137      35.048  34.530  52.997  1.00  8.43           C
ATOM   1100  CE3 TRP A 137      34.452  32.270  53.595  1.00  9.92           C
ATOM   1101  CZ2 TRP A 137      36.318  34.103  52.538  1.00  8.43           C
ATOM   1102  CZ3 TRP A 137      35.690  31.839  53.147  1.00 10.06           C
ATOM   1103  CH2 TRP A 137      36.611  32.767  52.628  1.00  9.03           C
ATOM   1440  N   GLU A 181      28.262  37.889  55.661  1.00  8.56           N
ATOM   1441  CA  GLU A 181      29.599  38.261  56.138  1.00  8.67           C
ATOM   1442  C   GLU A 181      30.427  38.877  55.014  1.00  8.96           C
ATOM   1443  O   GLU A 181      30.889  38.110  54.138  1.00 10.81           O
ATOM   1444  CB  GLU A 181      30.326  37.050  56.714  1.00  9.47           C
ATOM   1445  CG  GLU A 181      31.717  37.397  57.258  1.00  9.70           C
ATOM   1446  CD  GLU A 181      32.337  36.296  58.084  1.00  9.82           C
ATOM   1447  OE1 GLU A 181      31.613  35.343  58.472  1.00 11.75           O
ATOM   1448  OE2 GLU A 181      33.586  36.381  58.336  1.00 10.73           O
ATOM   1731  N   GLU A 217      33.218  41.215  60.192  1.00  7.18           N
ATOM   1732  CA  GLU A 217      34.456  40.673  60.814  1.00  6.79           C
ATOM   1733  C   GLU A 217      35.479  41.824  60.901  1.00  6.90           C
ATOM   1734  O   GLU A 217      35.767  42.522  59.902  1.00  6.89           O
ATOM   1735  CB  GLU A 217      35.029  39.504  59.997  1.00  7.32           C
ATOM   1736  CG  GLU A 217      36.329  38.941  60.615  1.00  7.61           C
ATOM   1737  CD  GLU A 217      36.949  37.728  59.910  1.00  7.88           C
ATOM   1738  OE1 GLU A 217      36.220  36.767  59.606  1.00  9.28           O
ATOM   1739  OE2 GLU A 217      38.175  37.818  59.611  1.00  8.85           O
ATOM   1751  N   HIS A 220      38.227  41.947  58.203  1.00  7.03           N
ATOM   1752  CA  HIS A 220      37.775  42.108  56.809  1.00  6.92           C
ATOM   1753  C   HIS A 220      37.573  43.597  56.467  1.00  6.71           C
ATOM   1754  O   HIS A 220      38.047  44.056  55.424  1.00  7.52           O
ATOM   1755  CB  HIS A 220      36.504  41.292  56.555  1.00  6.93           C
ATOM   1756  CG  HIS A 220      36.780  39.797  56.611  1.00  7.14           C
ATOM   1757  ND1 HIS A 220      35.818  38.812  56.464  1.00  7.87           N
ATOM   1758  CD2 HIS A 220      37.947  39.102  56.832  1.00  7.84           C
ATOM   1759  CE1 HIS A 220      36.415  37.604  56.606  1.00  7.92           C
ATOM   1760  NE2 HIS A 220      37.714  37.711  56.810  1.00  8.47           N
ATOM   1948  N   ASP A 245      32.001  38.778  64.054  1.00  8.57           N
ATOM   1949  CA  ASP A 245      33.247  38.003  64.118  1.00  8.47           C
ATOM   1950  C   ASP A 245      34.364  38.927  64.643  1.00  7.54           C
ATOM   1951  O   ASP A 245      34.685  39.978  64.042  1.00  8.30           O
ATOM   1952  CB  ASP A 245      33.703  37.433  62.765  1.00  9.27           C
ATOM   1953  CG  ASP A 245      33.057  36.168  62.290  1.00  8.98           C
ATOM   1954  OD1 ASP A 245      32.175  35.603  62.915  1.00 10.07           O
ATOM   1955  OD2 ASP A 245      33.511  35.653  61.196  1.00 12.00           O
ATOM   2281  N   ASP A 287      36.488  34.483  65.233  1.00  8.36           N
ATOM   2282  CA  ASP A 287      36.923  33.831  63.989  1.00  8.10           C
ATOM   2283  C   ASP A 287      38.410  34.122  63.851  1.00  7.55           C
ATOM   2284  O   ASP A 287      38.799  35.169  63.306  1.00  8.85           O
ATOM   2285  CB  ASP A 287      36.124  34.323  62.777  1.00  8.12           C
ATOM   2286  CG  ASP A 287      36.583  33.565  61.504  1.00  8.51           C
ATOM   2287  OD1 ASP A 287      37.353  32.592  61.608  1.00  9.02           O
ATOM   2288  OD2 ASP A 287      36.146  33.998  60.394  1.00 10.30           O
TER
HETATM 3076 MG    MG A 389      34.719  35.310  59.621  1.00  8.72          MG
HETATM 3078  N   TRS A 392      33.373  33.550  59.189  1.00 10.61           N
HETATM 3079  C   TRS A 392      33.735  32.634  58.095  1.00 12.66           C
HETATM 3080  C1  TRS A 392      34.731  31.531  58.435  1.00 18.88           C
HETATM 3081  C2  TRS A 392      34.369  33.522  57.041  1.00 14.10           C
HETATM 3082  C3  TRS A 392      32.500  31.852  57.652  1.00 12.06           C
HETATM 3083  O1  TRS A 392      36.136  31.939  58.199  1.00 33.72           O
HETATM 3084  O2  TRS A 392      35.424  34.387  57.627  1.00 12.13           O
HETATM 3085  O3  TRS A 392      32.743  31.018  56.515  1.00 11.60           O
HETATM 3115  O   HOH A1024      38.402  34.599  58.475  1.00 11.37           O
HETATM 3141  O   HOH A1050      30.383  30.638  55.083  1.00 13.42           O
HETATM 3162  O   HOH A1071      31.894  32.988  61.504  1.00 16.22           O
HETATM 3234  O   HOH A1146      38.726  30.997  57.974  1.00 28.52           O
HETATM 3271  O   HOH A1186      38.206  34.527  55.348  1.00 22.20           O
END
"""

pdb_4dvo = """\
CRYST1   94.061   99.428  102.798  90.00  90.00  90.00 I 2 2 2
HETATM 6429 NI    NI A 401      -9.151 -13.695 -44.805  0.50 21.69          NI
HETATM 6431 NI    NI A 403     -12.349 -14.379 -43.220  1.00 32.29          NI
HETATM 6432  C1  SOR A 404      -9.736 -16.043 -46.558  1.00 32.15           C
HETATM 6433  C2  SOR A 404     -11.125 -15.713 -45.978  1.00 31.50           C
HETATM 6434  C3  SOR A 404     -11.862 -16.988 -45.525  1.00 29.48           C
HETATM 6435  C4  SOR A 404     -13.336 -16.717 -45.128  1.00 30.51           C
HETATM 6436  C5  SOR A 404     -14.134 -18.009 -44.938  1.00 30.86           C
HETATM 6437  C6  SOR A 404     -15.634 -17.686 -44.789  1.00 31.52           C
HETATM 6452  O1  SOR A 404      -9.009 -14.877 -46.905  1.00 31.23           O
HETATM 6453  O2  SOR A 404     -10.969 -14.851 -44.860  1.00 31.24           O
HETATM 6454  O3  SOR A 404     -11.156 -17.553 -44.422  1.00 29.26           O
HETATM 6455  O4  SOR A 404     -13.427 -15.977 -43.916  1.00 31.12           O
HETATM 6456  O5  SOR A 404     -13.928 -18.883 -46.050  1.00 30.81           O
HETATM 6457  O6  SOR A 404     -16.092 -17.943 -43.456  1.00 35.54           O
END
"""

pdb_4dvo_site = """\
CRYST1   94.061   99.428  102.798  90.00  90.00  90.00 I 2 2 2
ATOM   2297  N   TRP A 137     -17.837 -16.326 -48.797  1.00 18.74           N
ATOM   2298  CA  TRP A 137     -16.628 -15.622 -49.215  1.00 18.88           C
ATOM   2299  C   TRP A 137     -16.318 -16.081 -50.637  1.00 18.50           C
ATOM   2300  O   TRP A 137     -15.825 -17.191 -50.836  1.00 19.17           O
ATOM   2301  CB  TRP A 137     -15.430 -15.942 -48.325  1.00 19.19           C
ATOM   2302  CG  TRP A 137     -14.158 -15.370 -48.892  1.00 19.35           C
ATOM   2303  CD1 TRP A 137     -13.915 -14.061 -49.209  1.00 19.45           C
ATOM   2304  CD2 TRP A 137     -12.969 -16.090 -49.232  1.00 19.31           C
ATOM   2305  NE1 TRP A 137     -12.651 -13.924 -49.729  1.00 18.42           N
ATOM   2306  CE2 TRP A 137     -12.044 -15.156 -49.750  1.00 18.81           C
ATOM   2307  CE3 TRP A 137     -12.591 -17.430 -49.148  1.00 18.29           C
ATOM   2308  CZ2 TRP A 137     -10.775 -15.521 -50.179  1.00 18.91           C
ATOM   2309  CZ3 TRP A 137     -11.329 -17.793 -49.577  1.00 19.41           C
ATOM   2310  CH2 TRP A 137     -10.435 -16.845 -50.084  1.00 18.70           C
ATOM   3010  N   GLU A 181     -18.696 -11.889 -47.243  1.00 17.14           N
ATOM   3011  CA  GLU A 181     -17.371 -11.487 -46.804  1.00 18.63           C
ATOM   3012  C   GLU A 181     -16.573 -10.920 -47.973  1.00 18.60           C
ATOM   3013  O   GLU A 181     -16.181 -11.657 -48.880  1.00 19.17           O
ATOM   3014  CB  GLU A 181     -16.625 -12.684 -46.242  1.00 20.32           C
ATOM   3015  CG  GLU A 181     -15.290 -12.298 -45.670  1.00 22.71           C
ATOM   3016  CD  GLU A 181     -14.629 -13.429 -44.970  1.00 23.65           C
ATOM   3017  OE1 GLU A 181     -15.360 -14.321 -44.490  1.00 25.45           O
ATOM   3018  OE2 GLU A 181     -13.387 -13.412 -44.871  1.00 27.33           O
ATOM   3619  N   GLU A 217     -13.611  -8.463 -42.659  1.00 16.19           N
ATOM   3620  CA  GLU A 217     -12.423  -8.991 -42.002  1.00 17.09           C
ATOM   3621  C   GLU A 217     -11.398  -7.876 -41.910  1.00 15.09           C
ATOM   3622  O   GLU A 217     -11.133  -7.207 -42.902  1.00 15.53           O
ATOM   3623  CB  GLU A 217     -11.835 -10.159 -42.786  1.00 18.22           C
ATOM   3624  CG  GLU A 217     -10.562 -10.688 -42.156  1.00 18.65           C
ATOM   3625  CD  GLU A 217     -10.151 -12.000 -42.735  1.00 20.66           C
ATOM   3626  OE1 GLU A 217     -10.992 -12.907 -42.725  1.00 24.23           O
ATOM   3627  OE2 GLU A 217      -8.998 -12.128 -43.174  1.00 25.56           O
ATOM   3660  N   HIS A 220      -8.688  -7.827 -44.639  1.00 15.27           N
ATOM   3661  CA  HIS A 220      -9.157  -7.623 -46.013  1.00 15.62           C
ATOM   3662  C   HIS A 220      -9.319  -6.146 -46.380  1.00 15.07           C
ATOM   3663  O   HIS A 220      -8.886  -5.723 -47.447  1.00 14.69           O
ATOM   3664  CB  HIS A 220     -10.469  -8.365 -46.266  1.00 16.48           C
ATOM   3665  CG  HIS A 220     -10.347  -9.851 -46.170  1.00 18.06           C
ATOM   3666  ND1 HIS A 220     -11.400 -10.702 -46.433  1.00 20.50           N
ATOM   3667  CD2 HIS A 220      -9.301 -10.645 -45.839  1.00 21.40           C
ATOM   3668  CE1 HIS A 220     -11.007 -11.951 -46.269  1.00 20.21           C
ATOM   3669  NE2 HIS A 220      -9.736 -11.946 -45.908  1.00 21.14           N
ATOM   4071  N   ASP A 245     -14.885 -10.890 -38.815  1.00 17.97           N
ATOM   4072  CA  ASP A 245     -13.673 -11.714 -38.781  1.00 17.58           C
ATOM   4073  C   ASP A 245     -12.530 -10.857 -38.254  1.00 17.27           C
ATOM   4074  O   ASP A 245     -12.198  -9.824 -38.832  1.00 17.77           O
ATOM   4075  CB  ASP A 245     -13.318 -12.233 -40.172  1.00 17.70           C
ATOM   4076  CG  ASP A 245     -14.080 -13.494 -40.547  1.00 20.16           C
ATOM   4077  OD1 ASP A 245     -14.963 -13.920 -39.780  1.00 20.37           O
ATOM   4078  OD2 ASP A 245     -13.812 -14.037 -41.630  1.00 21.37           O
ATOM   4237  N   ASP A 255      -2.428 -11.375 -47.887  1.00 18.81           N
ATOM   4238  CA  ASP A 255      -3.277 -11.538 -46.704  1.00 19.73           C
ATOM   4239  C   ASP A 255      -2.494 -12.354 -45.664  1.00 18.61           C
ATOM   4240  O   ASP A 255      -2.254 -13.542 -45.859  1.00 19.48           O
ATOM   4241  CB  ASP A 255      -4.561 -12.260 -47.150  1.00 24.15           C
ATOM   4242  CG  ASP A 255      -5.672 -12.223 -46.106  1.00 31.99           C
ATOM   4243  OD1 ASP A 255      -5.815 -11.204 -45.383  1.00 33.59           O
ATOM   4244  OD2 ASP A 255      -6.443 -13.208 -46.059  1.00 31.93           O
ATOM   4760  N   ASP A 287     -10.364 -15.173 -37.595  1.00 16.82           N
ATOM   4761  CA  ASP A 287     -10.020 -15.839 -38.835  1.00 16.58           C
ATOM   4762  C   ASP A 287      -8.555 -15.514 -39.025  1.00 16.11           C
ATOM   4763  O   ASP A 287      -8.199 -14.508 -39.634  1.00 18.00           O
ATOM   4764  CB  ASP A 287     -10.844 -15.316 -40.006  1.00 16.58           C
ATOM   4765  CG  ASP A 287     -10.705 -16.185 -41.227  1.00 19.01           C
ATOM   4766  OD1 ASP A 287      -9.815 -17.056 -41.234  1.00 21.60           O
ATOM   4767  OD2 ASP A 287     -11.471 -15.994 -42.183  1.00 23.69           O
TER
HETATM 6429 NI    NI A 401      -9.151 -13.695 -44.805  0.50 21.69          NI
HETATM 6430 NI    NI A 402      -7.579 -12.840 -44.598  0.50 17.48          NI
HETATM 6431 NI    NI A 403     -12.349 -14.379 -43.220  1.00 32.29          NI
HETATM 6432  C1  SOR A 404      -9.736 -16.043 -46.558  1.00 32.15           C
HETATM 6433  C2  SOR A 404     -11.125 -15.713 -45.978  1.00 31.50           C
HETATM 6434  C3  SOR A 404     -11.862 -16.988 -45.525  1.00 29.48           C
HETATM 6435  C4  SOR A 404     -13.336 -16.717 -45.128  1.00 30.51           C
HETATM 6436  C5  SOR A 404     -14.134 -18.009 -44.938  1.00 30.86           C
HETATM 6437  C6  SOR A 404     -15.634 -17.686 -44.789  1.00 31.52           C
HETATM 6452  O1  SOR A 404      -9.009 -14.877 -46.905  1.00 31.23           O
HETATM 6453  O2  SOR A 404     -10.969 -14.851 -44.860  1.00 31.24           O
HETATM 6454  O3  SOR A 404     -11.156 -17.553 -44.422  1.00 29.26           O
HETATM 6455  O4  SOR A 404     -13.427 -15.977 -43.916  1.00 31.12           O
HETATM 6456  O5  SOR A 404     -13.928 -18.883 -46.050  1.00 30.81           O
HETATM 6457  O6  SOR A 404     -16.092 -17.943 -43.456  1.00 35.54           O
HETATM 6458  O   HOH A1001      -8.616 -15.004 -43.343  1.00 28.66           O
HETATM 7136  O   HOH A1227      -8.467 -18.853 -44.602  0.50 34.23           O
HETATM 7196  O   HOH A1247      -6.627 -15.591 -46.144  1.00 41.33           O
END
"""

pdb_3kcl = """\
CRYST1   94.196   99.430  102.986  90.00  90.00  90.00 I 2 2 2
ATOM   2139  N   TRP A 137     -17.800 -16.360 -48.948  1.00 17.46           N
ATOM   2140  CA  TRP A 137     -16.581 -15.639 -49.314  1.00 17.95           C
ATOM   2141  C   TRP A 137     -16.286 -16.049 -50.760  1.00 17.65           C
ATOM   2142  O   TRP A 137     -15.884 -17.178 -51.022  1.00 18.76           O
ATOM   2143  CB  TRP A 137     -15.397 -15.985 -48.401  1.00 17.37           C
ATOM   2144  CG  TRP A 137     -14.080 -15.408 -48.923  1.00 19.85           C
ATOM   2145  CD1 TRP A 137     -13.764 -14.081 -49.067  1.00 20.61           C
ATOM   2146  CD2 TRP A 137     -12.928 -16.141 -49.371  1.00 20.75           C
ATOM   2147  NE1 TRP A 137     -12.505 -13.948 -49.614  1.00 22.07           N
ATOM   2148  CE2 TRP A 137     -11.956 -15.189 -49.786  1.00 20.30           C
ATOM   2149  CE3 TRP A 137     -12.622 -17.503 -49.463  1.00 21.41           C
ATOM   2150  CZ2 TRP A 137     -10.704 -15.559 -50.284  1.00 19.27           C
ATOM   2151  CZ3 TRP A 137     -11.373 -17.872 -49.954  1.00 21.13           C
ATOM   2152  CH2 TRP A 137     -10.425 -16.899 -50.355  1.00 20.08           C
ATOM   2801  N   GLU A 181     -18.615 -11.844 -47.226  1.00 15.68           N
ATOM   2802  CA  GLU A 181     -17.301 -11.436 -46.768  1.00 14.94           C
ATOM   2803  C   GLU A 181     -16.479 -10.920 -47.936  1.00 16.01           C
ATOM   2804  O   GLU A 181     -16.129 -11.692 -48.839  1.00 14.84           O
ATOM   2805  CB  GLU A 181     -16.543 -12.602 -46.150  1.00 16.20           C
ATOM   2806  CG  GLU A 181     -15.129 -12.189 -45.799  1.00 17.16           C
ATOM   2807  CD  GLU A 181     -14.396 -13.218 -44.982  1.00 18.93           C
ATOM   2808  OE1 GLU A 181     -15.026 -14.204 -44.559  1.00 20.14           O
ATOM   2809  OE2 GLU A 181     -13.192 -13.023 -44.737  1.00 17.57           O
ATOM   3373  N   GLU A 217     -13.609  -8.395 -42.723  1.00 14.46           N
ATOM   3374  CA  GLU A 217     -12.417  -8.938 -42.063  1.00 13.86           C
ATOM   3375  C   GLU A 217     -11.415  -7.812 -41.970  1.00 13.36           C
ATOM   3376  O   GLU A 217     -11.195  -7.095 -42.939  1.00 11.71           O
ATOM   3377  CB  GLU A 217     -11.784 -10.121 -42.827  1.00 13.76           C
ATOM   3378  CG  GLU A 217     -10.579 -10.705 -42.091  1.00 10.97           C
ATOM   3379  CD  GLU A 217      -9.712 -11.624 -42.941  1.00 12.66           C
ATOM   3380  OE1 GLU A 217     -10.160 -12.717 -43.332  1.00 13.22           O
ATOM   3381  OE2 GLU A 217      -8.565 -11.246 -43.235  1.00 13.23           O
ATOM   3411  N   HIS A 220      -8.600  -7.817 -44.772  1.00 14.77           N
ATOM   3412  CA  HIS A 220      -9.060  -7.631 -46.145  1.00 15.74           C
ATOM   3413  C   HIS A 220      -9.253  -6.152 -46.480  1.00 14.87           C
ATOM   3414  O   HIS A 220      -8.810  -5.703 -47.528  1.00 14.94           O
ATOM   3415  CB  HIS A 220     -10.348  -8.445 -46.401  1.00 13.66           C
ATOM   3416  CG  HIS A 220     -10.127  -9.931 -46.339  1.00 13.74           C
ATOM   3417  ND1 HIS A 220     -11.145 -10.853 -46.501  1.00 14.76           N
ATOM   3418  CD2 HIS A 220      -8.999 -10.650 -46.115  1.00 13.43           C
ATOM   3419  CE1 HIS A 220     -10.649 -12.075 -46.367  1.00 13.68           C
ATOM   3420  NE2 HIS A 220      -9.351 -11.983 -46.136  1.00 12.99           N
ATOM   3799  N   ASP A 245     -14.859 -10.840 -38.795  1.00 16.98           N
ATOM   3800  CA  ASP A 245     -13.644 -11.655 -38.744  1.00 17.56           C
ATOM   3801  C   ASP A 245     -12.506 -10.785 -38.214  1.00 16.71           C
ATOM   3802  O   ASP A 245     -12.185  -9.770 -38.810  1.00 15.29           O
ATOM   3803  CB  ASP A 245     -13.277 -12.139 -40.145  1.00 18.42           C
ATOM   3804  CG  ASP A 245     -13.907 -13.478 -40.489  1.00 20.39           C
ATOM   3805  OD1 ASP A 245     -14.866 -13.919 -39.826  1.00 18.73           O
ATOM   3806  OD2 ASP A 245     -13.450 -14.081 -41.459  1.00 18.08           O
ATOM   4439  N   ASP A 287     -10.305 -15.148 -37.610  1.00 16.30           N
ATOM   4440  CA  ASP A 287      -9.920 -15.846 -38.829  1.00 15.44           C
ATOM   4441  C   ASP A 287      -8.452 -15.522 -38.966  1.00 16.04           C
ATOM   4442  O   ASP A 287      -8.090 -14.489 -39.533  1.00 14.66           O
ATOM   4443  CB  ASP A 287     -10.676 -15.349 -40.040  1.00 14.95           C
ATOM   4444  CG  ASP A 287     -10.272 -16.075 -41.279  1.00 15.56           C
ATOM   4445  OD1 ASP A 287      -9.528 -17.062 -41.145  1.00 18.14           O
ATOM   4446  OD2 ASP A 287     -10.669 -15.655 -42.380  1.00 18.75           O
TER
HETATM 5984 CD    CD A 391      -7.890 -13.030 -44.599  1.00 15.26          CD
HETATM 5985 CD    CD A 392     -12.100 -14.154 -43.232  1.00 18.41          CD
HETATM 5986  C1  GLC A 401     -11.723 -18.799 -46.404  1.00 24.18           C
HETATM 5987  C2  GLC A 401     -11.205 -17.361 -46.482  1.00 24.86           C
HETATM 5988  C3  GLC A 401     -11.620 -16.640 -45.206  1.00 23.59           C
HETATM 5989  C4  GLC A 401     -13.215 -16.670 -45.141  1.00 23.24           C
HETATM 5990  C5  GLC A 401     -13.672 -18.202 -45.119  1.00 25.19           C
HETATM 5991  C6  GLC A 401     -15.171 -18.298 -45.228  1.00 26.79           C
HETATM 6004  O1  GLC A 401     -11.230 -19.443 -45.229  1.00 24.44           O
HETATM 6005  O2  GLC A 401      -9.777 -17.446 -46.579  1.00 24.58           O
HETATM 6006  O3  GLC A 401     -11.215 -15.267 -45.207  1.00 22.13           O
HETATM 6007  O4  GLC A 401     -13.516 -16.064 -43.910  1.00 21.43           O
HETATM 6008  O5  GLC A 401     -13.191 -18.843 -46.304  1.00 24.53           O
HETATM 6009  O6  GLC A 401     -15.721 -17.016 -45.714  1.00 28.78           O
HETATM 6010  O   HOH A1001      -8.719 -15.188 -44.500  1.00 25.61           O
HETATM 6319  O   HOH A1105      -7.966 -18.832 -44.951  1.00 35.95           O
HETATM 6481  O   HOH A1159      -8.776 -15.128 -47.630  1.00 26.20           O
TER
END
"""

pdb_4qdw = """\
CRYST1   94.190   99.670  102.940  90.00  90.00  90.00 I 2 2 2
ATOM   2291  N   TRP A 137     -17.813 -16.365 -48.897  1.00 21.79           N
ATOM   2292  CA  TRP A 137     -16.605 -15.661 -49.316  1.00 21.31           C
ATOM   2293  C   TRP A 137     -16.338 -16.115 -50.748  1.00 20.94           C
ATOM   2294  O   TRP A 137     -15.962 -17.266 -50.975  1.00 22.51           O
ATOM   2295  CB  TRP A 137     -15.398 -15.978 -48.428  1.00 21.40           C
ATOM   2296  CG  TRP A 137     -14.109 -15.407 -48.989  1.00 21.78           C
ATOM   2297  CD1 TRP A 137     -13.835 -14.090 -49.232  1.00 22.80           C
ATOM   2298  CD2 TRP A 137     -12.940 -16.139 -49.395  1.00 22.25           C
ATOM   2299  NE1 TRP A 137     -12.565 -13.955 -49.750  1.00 23.44           N
ATOM   2300  CE2 TRP A 137     -11.997 -15.197 -49.866  1.00 22.05           C
ATOM   2301  CE3 TRP A 137     -12.599 -17.494 -49.406  1.00 22.02           C
ATOM   2302  CZ2 TRP A 137     -10.740 -15.568 -50.342  1.00 22.07           C
ATOM   2303  CZ3 TRP A 137     -11.346 -17.864 -49.882  1.00 23.53           C
ATOM   2304  CH2 TRP A 137     -10.431 -16.902 -50.344  1.00 22.64           C
ATOM   3000  N   GLU A 181     -18.688 -11.896 -47.277  1.00 18.40           N
ATOM   3001  CA  GLU A 181     -17.359 -11.510 -46.818  1.00 20.08           C
ATOM   3002  C   GLU A 181     -16.528 -10.966 -47.977  1.00 19.58           C
ATOM   3003  O   GLU A 181     -16.115 -11.722 -48.853  1.00 20.21           O
ATOM   3004  CB  GLU A 181     -16.640 -12.705 -46.204  1.00 21.03           C
ATOM   3005  CG  GLU A 181     -15.282 -12.335 -45.662  1.00 21.78           C
ATOM   3006  CD  GLU A 181     -14.605 -13.475 -44.959  1.00 25.01           C
ATOM   3007  OE1 GLU A 181     -15.251 -14.523 -44.754  1.00 27.01           O
ATOM   3008  OE2 GLU A 181     -13.423 -13.303 -44.599  1.00 27.79           O
ATOM   3605  N   GLU A 217     -13.598  -8.502 -42.674  1.00 17.23           N
ATOM   3606  CA  GLU A 217     -12.395  -9.032 -42.036  1.00 17.06           C
ATOM   3607  C   GLU A 217     -11.368  -7.905 -41.979  1.00 17.51           C
ATOM   3608  O   GLU A 217     -11.127  -7.238 -42.983  1.00 17.24           O
ATOM   3609  CB  GLU A 217     -11.821 -10.212 -42.824  1.00 17.21           C
ATOM   3610  CG  GLU A 217     -10.533 -10.759 -42.213  1.00 18.58           C
ATOM   3611  CD  GLU A 217     -10.103 -12.071 -42.835  1.00 20.46           C
ATOM   3612  OE1 GLU A 217     -10.914 -13.004 -42.836  1.00 24.63           O
ATOM   3613  OE2 GLU A 217      -8.957 -12.168 -43.300  1.00 24.44           O
ATOM   3645  N   HIS A 220      -8.634  -7.842 -44.735  1.00 18.03           N
ATOM   3646  CA  HIS A 220      -9.123  -7.644 -46.096  1.00 17.68           C
ATOM   3647  C   HIS A 220      -9.289  -6.176 -46.459  1.00 16.93           C
ATOM   3648  O   HIS A 220      -8.865  -5.753 -47.529  1.00 17.37           O
ATOM   3649  CB  HIS A 220     -10.426  -8.396 -46.333  1.00 19.50           C
ATOM   3650  CG  HIS A 220     -10.280  -9.883 -46.258  1.00 17.93           C
ATOM   3651  ND1 HIS A 220     -11.333 -10.740 -46.486  1.00 22.44           N
ATOM   3652  CD2 HIS A 220      -9.212 -10.664 -45.970  1.00 22.59           C
ATOM   3653  CE1 HIS A 220     -10.924 -11.987 -46.338  1.00 22.75           C
ATOM   3654  NE2 HIS A 220      -9.640 -11.969 -46.028  1.00 22.84           N
ATOM   4051  N   ASP A 245     -14.885 -10.900 -38.811  1.00 19.84           N
ATOM   4052  CA  ASP A 245     -13.669 -11.723 -38.791  1.00 18.86           C
ATOM   4053  C   ASP A 245     -12.521 -10.867 -38.277  1.00 19.80           C
ATOM   4054  O   ASP A 245     -12.159  -9.865 -38.888  1.00 19.70           O
ATOM   4055  CB  ASP A 245     -13.312 -12.246 -40.187  1.00 19.71           C
ATOM   4056  CG  ASP A 245     -14.054 -13.520 -40.552  1.00 22.60           C
ATOM   4057  OD1 ASP A 245     -14.990 -13.913 -39.827  1.00 23.00           O
ATOM   4058  OD2 ASP A 245     -13.712 -14.115 -41.591  1.00 23.61           O
ATOM   4732  N   ASP A 287     -10.380 -15.206 -37.630  1.00 18.66           N
ATOM   4733  CA  ASP A 287     -10.029 -15.899 -38.853  1.00 19.24           C
ATOM   4734  C   ASP A 287      -8.571 -15.557 -39.029  1.00 19.61           C
ATOM   4735  O   ASP A 287      -8.224 -14.533 -39.616  1.00 20.38           O
ATOM   4736  CB  ASP A 287     -10.849 -15.405 -40.043  1.00 20.33           C
ATOM   4737  CG  ASP A 287     -10.592 -16.214 -41.296  1.00 20.56           C
ATOM   4738  OD1 ASP A 287      -9.755 -17.137 -41.250  1.00 23.36           O
ATOM   4739  OD2 ASP A 287     -11.203 -15.909 -42.342  1.00 24.17           O
TER
HETATM 6389 NI    NI A 401      -9.316 -13.718 -45.048  0.50 21.21          NI
HETATM 6390 NI    NI A 402      -7.619 -12.912 -44.682  0.50 19.06          NI
HETATM 6391 NI    NI A 403     -12.352 -14.432 -43.258  1.00 26.70          NI
HETATM 6392  C1  LAI A 404     -10.043 -15.995 -46.914  1.00 40.99           C
HETATM 6393  C2  LAI A 404     -11.439 -15.918 -46.213  1.00 41.52           C
HETATM 6394  C3  LAI A 404     -11.876 -17.285 -45.630  1.00 43.62           C
HETATM 6395  C4  LAI A 404     -13.076 -17.393 -44.639  1.00 43.81           C
HETATM 6396  C5  LAI A 404     -14.368 -17.858 -45.392  1.00 42.47           C
HETATM 6397  O1  LAI A 404      -9.166 -15.108 -47.046  1.00 36.30           O
HETATM 6398  O2  LAI A 404     -11.340 -14.938 -45.279  1.00 39.55           O
HETATM 6399  O3  LAI A 404     -10.857 -17.953 -44.810  1.00 47.00           O
HETATM 6400  O4  LAI A 404     -13.404 -16.252 -43.956  1.00 42.48           O
HETATM 6401  O5  LAI A 404     -14.117 -18.814 -46.394  1.00 43.95           O
HETATM 6411  O   HOH A1001      -8.551 -15.206 -43.998  1.00 26.72           O
END
"""

def run(prefix, pdb_str, args=()):
  '''reduce2 on a model string, with further arguments args; returns the
  hierarchy of its model'''
  fn = f'{prefix}_in.pdb'
  with open(fn, 'w') as f:
    f.write(pdb_str)
  result = run_program(program_class=reduce2.Program, logger=null_out(),
    args=[fn, f'output.filename={prefix}_out.pdb',
          f'output.description_file_name={prefix}.txt', '--overwrite'] +
         list(args))
  return result.model.get_hierarchy()

def h_xyz(hierarchy, resname, h_name):
  '''The site of H h_name of residue resname'''
  for a in hierarchy.atoms():
    if a.parent().resname.strip() == resname and a.name.strip() == h_name:
      return matrix.col(a.xyz)
  raise AssertionError((resname, h_name))

def metal_distance(hierarchy, resname, h_name, metal_xyz):
  '''The distance (A) from H h_name of residue resname to a metal at
  metal_xyz'''
  return (h_xyz(hierarchy, resname, h_name) - matrix.col(metal_xyz)).length()

MG_XYZ = (34.719, 35.310, 59.621)
NI_401 = (-9.151, -13.695, -44.805)
NI_403 = (-12.349, -14.379, -43.220)
MG_LINE = ('HETATM 3076 MG    MG A 389      34.719  35.310  59.621  1.00  8.72'
  '          MG\n')
TRS_LINES = [l for l in pdb_1mnz.splitlines(True) if 'TRS A 392' in l]
HO2_4QDW = (-12.137, -14.408, -45.298)
DO3_3KCL = (-10.217, -15.213, -45.248)
FAR_WATER = ('HETATM 9001  O   HOH A2001       5.000 -15.000 -45.000  1.00 30.00'
  '           O\n')

def with_altloc(line, altloc, occupancy):
  '''The PDB atom line with altloc and occupancy set'''
  return f'{line[:16]}{altloc}{line[17:54]}{occupancy:6.2f}{line[60:]}'

def test_1mnz_tris_o2():
  '''A hydroxyl on a metal keeps its H off the metal: reduce2 on 1MNZ places
  HO2 at least 2.0 A from the Mg'''
  h = run('tst_reduce2_metal_hydroxyl_1mnz', pdb_1mnz)
  d = metal_distance(h, 'TRS', 'HO2', MG_XYZ)
  assert d >= 2.0, d

def test_1mnz_mg_symmetry_mate():
  '''The metal can be a symmetry copy: with Mg 389 moved to its equivalent
  under -x,-y,z, reduce2 places HO2 at least 2.0 A from the Mg copy bound to
  O2 (where the Mg is in 1MNZ)'''
  moved = pdb_1mnz.replace('MG A 389      34.719  35.310  59.621',
                           'MG A 389     -34.719 -35.310  59.621')
  assert moved != pdb_1mnz
  h = run('tst_reduce2_metal_hydroxyl_1mnz_sym', moved)
  d = metal_distance(h, 'TRS', 'HO2', MG_XYZ)
  assert d >= 2.0, d

def test_1mnz_mg_occupancy_0():
  '''A metal at occupancy 0 does not count: with Mg 389 at occupancy 0,
  HO2 is where it is without the Mg'''
  assert MG_LINE in pdb_1mnz
  h_occ_0 = run('tst_reduce2_metal_hydroxyl_1mnz_occ0', pdb_1mnz.replace(
    MG_LINE, MG_LINE.replace(' 1.00  8.72 ', ' 0.00  8.72 ')))
  h_none = run('tst_reduce2_metal_hydroxyl_1mnz_nomg',
    pdb_1mnz.replace(MG_LINE, ''))
  d = (h_xyz(h_occ_0, 'TRS', 'HO2') - h_xyz(h_none, 'TRS', 'HO2')).length()
  assert d < 0.01, d

def test_4dvo_sorbitol():
  '''Metals outside placement's window count, at half occupancy too: HO1 is
  at least 2.0 A from Ni 401 (1.69 A without the rule). HO2, between the two
  Ni, can be 2.22 A from both at most; it is at least 2.0 A from each (1.51 A
  from Ni 403 without the rule), also with the residues and waters within 5 A
  of O2, whose contacts pull it towards Ni 403 (1.74 A without the rule); the
  same with a water in altlocs A and B 16 A away, where the metals without
  altloc count once in the second pass; and HO2 at least 2.0 A from each Ni
  at preference_magnitude=0, where only the coarse orientations avoid the
  metals'''
  h = run('tst_reduce2_metal_hydroxyl_4dvo', pdb_4dvo)
  d = metal_distance(h, 'SOR', 'HO1', NI_401)
  assert d >= 2.0, d
  ds = [metal_distance(h, 'SOR', 'HO2', ni) for ni in (NI_401, NI_403)]
  assert min(ds) >= 2.0, ds
  h = run('tst_reduce2_metal_hydroxyl_4dvo_pm0', pdb_4dvo,
    ['preference_magnitude=0'])
  ds = [metal_distance(h, 'SOR', 'HO2', ni) for ni in (NI_401, NI_403)]
  assert min(ds) >= 2.0, ds
  h = run('tst_reduce2_metal_hydroxyl_4dvo_site', pdb_4dvo_site)
  ds = [metal_distance(h, 'SOR', 'HO2', ni) for ni in (NI_401, NI_403)]
  assert min(ds) >= 2.0, ds
  h_ab = run('tst_reduce2_metal_hydroxyl_4dvo_site_ab', pdb_4dvo_site.replace(
    'END\n', with_altloc(FAR_WATER, 'A', 0.5) +
    with_altloc(FAR_WATER, 'B', 0.5) + 'END\n'))
  d = (h_xyz(h_ab, 'SOR', 'HO2') - h_xyz(h, 'SOR', 'HO2')).length()
  assert d < 0.01, d

def test_1mnz_altlocs():
  '''Each altloc keeps its H off the metals of that altloc: with the Tris in
  altlocs A and B and the Mg in A only (occupancy 0.50), HO2 of A is at least
  2.0 A from the Mg and HO2 of B is where it is without the Mg; HO2 of a Tris
  without altloc, with water 1050 in A, B and C, is at least 2.0 A from the Mg
  in A, in B and in C (1.79 A without the rule)'''
  trs = ''.join(TRS_LINES)
  trs_ab = ''.join([with_altloc(l, 'A', 0.5) for l in TRS_LINES] +
                   [with_altloc(l, 'B', 0.5) for l in TRS_LINES])
  mg_a = with_altloc(MG_LINE, 'A', 0.5)
  assert len(TRS_LINES) == 8 and trs in pdb_1mnz
  h = run('tst_reduce2_metal_hydroxyl_1mnz_ab',
    pdb_1mnz.replace(MG_LINE, mg_a).replace(trs, trs_ab))
  h_none = run('tst_reduce2_metal_hydroxyl_1mnz_ab_nomg',
    pdb_1mnz.replace(MG_LINE, '').replace(trs, trs_ab))
  ho2 = dict((a.parent().altloc, matrix.col(a.xyz)) for a in h.atoms()
    if a.name.strip() == 'HO2')
  ho2_none = dict((a.parent().altloc, matrix.col(a.xyz)) for a in
    h_none.atoms() if a.name.strip() == 'HO2')
  d = (ho2['A'] - matrix.col(MG_XYZ)).length()
  assert d >= 2.0, d
  d = (ho2['B'] - ho2_none['B']).length()
  assert d < 0.01, d
  water = [l for l in pdb_1mnz.splitlines(True) if 'HOH A1050' in l][0]
  water_abc = ''.join(with_altloc(water, altloc, 0.33) for altloc in 'ABC')
  for altloc in 'ABC':
    h = run(f'tst_reduce2_metal_hydroxyl_1mnz_mg_{altloc}', pdb_1mnz.replace(
      MG_LINE, with_altloc(MG_LINE, altloc, 0.33)).replace(water, water_abc))
    d = metal_distance(h, 'TRS', 'HO2', MG_XYZ)
    assert d >= 2.0, (altloc, d)

def test_4qdw_arabinose():
  '''An H-bond can hold the H within Movers.MetalRepulsionDistance of a metal:
  HO2 of arabinose A 404 is placed within 0.3 A of the deposited HO2 (0.85 A
  from it without the rule), also with preference_magnitude=9999, which does
  not scale the metal terms'''
  for args in ([], ['preference_magnitude=9999']):
    h = run('tst_reduce2_metal_hydroxyl_4qdw', pdb_4qdw, args)
    d = (h_xyz(h, 'LAI', 'HO2') - matrix.col(HO2_4QDW)).length()
    assert d < 0.3, (args, d)

def test_3kcl_glucose():
  '''The repulsion ends at Movers.MetalRepulsionDistance: HO3 of glucose A
  401 is placed within 0.3 A of the deposited DO3 (1.74 A from it without the
  rule), which is 2.95 A from Cd 392 and donates to water 1001'''
  h = run('tst_reduce2_metal_hydroxyl_3kcl', pdb_3kcl)
  d = (h_xyz(h, 'GLC', 'HO3') - matrix.col(DO3_3KCL)).length()
  assert d < 0.3, d

if __name__ == '__main__':
  test_1mnz_tris_o2()
  test_1mnz_mg_symmetry_mate()
  test_1mnz_mg_occupancy_0()
  test_4dvo_sorbitol()
  test_1mnz_altlocs()
  test_4qdw_arabinose()
  test_3kcl_glucose()
  print('OK')
