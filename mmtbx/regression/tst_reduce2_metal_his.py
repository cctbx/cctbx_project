"""reduce2 Optimizer at His bound to or near metals. The ion lock-down removes
the H of a ring N bound to an ion also when no His Mover can be built (a ring
atom in a link, so that its H is not placed), if the other ring N keeps an H,
is bound to an ion or has a bond outside the ring. A state of a His Mover that
keeps a ring N-H closer to a metal near the ring than 2.0 A
(Movers.MetalFloorDistance), or 0.2 A short of the farthest state of its
orientation where that is lower, gets -1000, and a ring H (N-H or C-H) closer
than 2.7 A (Movers.MetalRepulsionDistance) costs 10 per A, times the metal's
occupancy (1 for a metal with altloc).
Models: 1T69 (HDAC8 with SAHA), residues within 4 A of Zn A 378: His A 180
ND1 1.79 A from the Zn, CE1 2.18 A from SHH A 379 O2 (an automatic link, so
HE1 is not placed), the same without ND1 and with the Zn 2.05 A out from NE2,
and with HD1 its one ring H and a Cu 2.05 A out from NE2; 9PQF, residues
within 4 A of Mg A 201: His A 57 ND1 2.72 A from the Mg, outside the lock-down
window (to 2.45 A); 6CI0, residues within 5 A of Cd D 306: His D 285 NE2 2.82
A from the Cd; 6PW0, residues within 3 A of His A 284, whose NE2 is
crosslinked to Tyr A 288 CE2 (1.42 A, an automatic link) and ND1 2.22 A from
Cu A 617; 4FK9, residues within 4 A of His A 136, and Mg A 405, whose
symmetry copy (-x+1/2,y+1/2,-z) the HE2 of base reduce2 comes within 1.96 A
of; 7AQ6, residues within 4 A of His A 382, and the CuZ cluster A 709 (Cu at
occupancy 0.18-0.65), whose Cu1 is 2.59 A from NE2.
"""
from libtbx.utils import null_out
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2

pdb_1t69 = """\
CRYST1   80.761   80.761  105.615  90.00  90.00 120.00 P 31 2 1
ATOM      1  N   ASP A 178      24.325   0.902  -2.196  1.00 52.27           N
ATOM      2  CA  ASP A 178      24.876   0.888  -3.555  1.00 51.80           C
ATOM      3  C   ASP A 178      23.840   0.318  -4.513  1.00 52.41           C
ATOM      4  O   ASP A 178      23.037  -0.532  -4.135  1.00 52.75           O
ATOM      5  CB  ASP A 178      26.123  -0.009  -3.567  1.00 51.35           C
ATOM      6  CG  ASP A 178      26.774  -0.175  -4.960  1.00 49.36           C
ATOM      7  OD1 ASP A 178      28.013  -0.210  -4.978  1.00 47.76           O
ATOM      8  OD2 ASP A 178      26.183  -0.334  -6.056  1.00 44.58           O
ATOM      9  N   HIS A 180      24.048  -1.960  -6.611  1.00 55.35           N
ATOM     10  CA  HIS A 180      24.092  -3.415  -6.698  1.00 56.46           C
ATOM     11  C   HIS A 180      23.867  -4.076  -5.329  1.00 57.12           C
ATOM     12  O   HIS A 180      23.994  -3.424  -4.276  1.00 57.38           O
ATOM     13  CB  HIS A 180      25.432  -3.915  -7.276  1.00 56.59           C
ATOM     14  CG  HIS A 180      25.879  -3.219  -8.528  1.00 57.04           C
ATOM     15  ND1 HIS A 180      26.703  -2.114  -8.528  1.00 57.54           N
ATOM     16  CD2 HIS A 180      25.630  -3.499  -9.829  1.00 57.01           C
ATOM     17  CE1 HIS A 180      26.931  -1.738  -9.774  1.00 57.55           C
ATOM     18  NE2 HIS A 180      26.295  -2.565 -10.582  1.00 56.78           N
ATOM     19  N   ASP A 267      26.670   4.920  -7.458  1.00 58.93           N
ATOM     20  CA  ASP A 267      26.049   4.503  -8.723  1.00 58.74           C
ATOM     21  C   ASP A 267      24.499   4.518  -8.749  1.00 58.65           C
ATOM     22  O   ASP A 267      23.888   4.104  -9.729  1.00 58.82           O
ATOM     23  CB  ASP A 267      26.597   3.133  -9.151  1.00 58.59           C
ATOM     24  CG  ASP A 267      26.646   2.136  -8.008  1.00 58.21           C
ATOM     25  OD1 ASP A 267      26.009   2.373  -6.967  1.00 57.86           O
ATOM     26  OD2 ASP A 267      27.280   1.069  -8.066  1.00 59.19           O
ATOM     27  N   GLY A 304      30.298   1.775  -5.543  1.00 51.38           N
ATOM     28  CA  GLY A 304      30.168   2.091  -6.952  1.00 51.43           C
ATOM     29  C   GLY A 304      30.176   3.596  -7.106  1.00 51.40           C
ATOM     30  O   GLY A 304      29.790   4.303  -6.174  1.00 50.94           O
TER
HETATM   31 ZN    ZN A 378      27.517  -0.780  -7.657  1.00 50.42          ZN
HETATM   32  C1  SHH A 379      29.499  -2.209  -8.423  1.00 71.70           C
HETATM   33  C10 SHH A 379      29.957  -1.904 -18.404  1.00 74.01           C
HETATM   34  C11 SHH A 379      30.712  -1.244 -19.373  1.00 73.75           C
HETATM   35  C12 SHH A 379      31.977  -1.731 -19.703  1.00 74.63           C
HETATM   36  C13 SHH A 379      32.483  -2.878 -19.069  1.00 74.80           C
HETATM   37  C14 SHH A 379      31.729  -3.542 -18.101  1.00 73.59           C
HETATM   38  C2  SHH A 379      30.526  -3.079  -9.124  1.00 71.82           C
HETATM   39  C3  SHH A 379      30.229  -3.156 -10.617  1.00 72.15           C
HETATM   40  C4  SHH A 379      30.186  -4.583 -11.148  1.00 72.15           C
HETATM   41  C5  SHH A 379      29.016  -4.724 -12.115  1.00 72.63           C
HETATM   42  C6  SHH A 379      29.448  -5.172 -13.505  1.00 72.54           C
HETATM   43  C7  SHH A 379      29.148  -4.095 -14.538  1.00 72.73           C
HETATM   44  C8  SHH A 379      30.086  -4.253 -15.711  1.00 74.00           C
HETATM   45  C9  SHH A 379      30.466  -3.043 -17.761  1.00 74.37           C
HETATM   46  N1  SHH A 379      29.262  -2.508  -7.160  1.00 71.79           N
HETATM   47  N2  SHH A 379      29.683  -3.643 -16.831  1.00 74.85           N
HETATM   48  O1  SHH A 379      28.117  -2.383  -6.717  1.00 71.87           O
HETATM   49  O2  SHH A 379      28.907  -1.285  -8.966  1.00 70.89           O
HETATM   50  O3  SHH A 379      31.107  -4.924 -15.622  1.00 74.06           O
END
"""

pdb_9pqf = """\
CRYST1   50.944   62.974   64.705  90.00  90.00  90.00 I 2 2 2
ATOM      1  N   GLU A  48      17.251  18.290  -2.901  1.00 16.31           N
ATOM      2  CA  GLU A  48      18.568  18.872  -3.123  1.00 23.59           C
ATOM      3  C   GLU A  48      19.405  17.830  -3.844  1.00 27.88           C
ATOM      4  O   GLU A  48      19.500  16.691  -3.384  1.00 22.42           O
ATOM      5  CB  GLU A  48      19.258  19.259  -1.807  1.00 27.93           C
ATOM      6  CG  GLU A  48      18.688  20.471  -1.111  1.00 28.36           C
ATOM      7  CD  GLU A  48      19.294  20.707   0.276  1.00 39.12           C
ATOM      8  OE1 GLU A  48      20.047  19.837   0.771  1.00 36.56           O
ATOM      9  OE2 GLU A  48      19.003  21.760   0.878  1.00 35.90           O
ATOM     10  N   HIS A  57      19.415  14.678  -1.425  1.00 20.31           N
ATOM     11  CA  HIS A  57      18.839  14.907  -0.104  1.00 32.38           C
ATOM     12  C   HIS A  57      17.390  15.306  -0.271  1.00 27.72           C
ATOM     13  O   HIS A  57      17.060  16.075  -1.180  1.00 22.36           O
ATOM     14  CB  HIS A  57      19.487  16.079   0.639  1.00 27.72           C
ATOM     15  CG  HIS A  57      20.800  15.773   1.259  1.00 41.53           C
ATOM     16  ND1 HIS A  57      21.580  16.751   1.841  1.00 58.53           N
ATOM     17  CD2 HIS A  57      21.469  14.606   1.412  1.00 52.70           C
ATOM     18  CE1 HIS A  57      22.683  16.197   2.318  1.00 60.27           C
ATOM     19  NE2 HIS A  57      22.640  14.897   2.072  1.00 62.34           N
ATOM     20  N   HIS A  59      14.831  17.343   2.352  1.00 16.25           N
ATOM     21  CA  HIS A  59      14.603  18.012   3.626  1.00 16.63           C
ATOM     22  C   HIS A  59      13.108  18.199   3.818  1.00 22.72           C
ATOM     23  O   HIS A  59      12.459  18.797   2.957  1.00 20.39           O
ATOM     24  CB  HIS A  59      15.291  19.377   3.651  1.00 16.80           C
ATOM     25  CG  HIS A  59      16.782  19.310   3.672  1.00 18.42           C
ATOM     26  ND1 HIS A  59      17.499  19.137   4.837  1.00 28.65           N
ATOM     27  CD2 HIS A  59      17.698  19.431   2.685  1.00 23.14           C
ATOM     28  CE1 HIS A  59      18.788  19.143   4.563  1.00 28.00           C
ATOM     29  NE2 HIS A  59      18.940  19.314   3.261  1.00 22.44           N
ATOM     30  N   TYR A  99      14.792  27.648   5.093  1.00 22.03           N
ATOM     31  CA  TYR A  99      15.854  26.857   4.478  1.00 18.97           C
ATOM     32  C   TYR A  99      15.280  25.945   3.394  1.00 29.37           C
ATOM     33  O   TYR A  99      15.837  25.835   2.297  1.00 25.06           O
ATOM     34  CB  TYR A  99      16.609  26.029   5.527  1.00 18.94           C
ATOM     35  CG  TYR A  99      17.670  25.155   4.857  1.00 25.24           C
ATOM     36  CD1 TYR A  99      17.345  23.896   4.359  1.00 29.39           C
ATOM     37  CD2 TYR A  99      18.971  25.612   4.666  1.00 25.19           C
ATOM     38  CE1 TYR A  99      18.271  23.105   3.703  1.00 26.34           C
ATOM     39  CE2 TYR A  99      19.922  24.813   4.001  1.00 27.77           C
ATOM     40  CZ  TYR A  99      19.552  23.555   3.532  1.00 39.53           C
ATOM     41  OH  TYR A  99      20.437  22.734   2.869  1.00 35.51           O
TER
HETATM   42 MG    MG A 201      20.746  19.285   2.375  1.00  6.95          MG
HETATM   43  C1  MLI A 202      22.906  21.064   3.973  1.00 25.27           C
HETATM   44  C2  MLI A 202      23.255  20.680   2.531  1.00 36.44           C
HETATM   45  C3  MLI A 202      22.397  19.871   4.806  1.00 30.92           C
HETATM   46  O6  MLI A 202      22.387  20.051   1.879  1.00 32.29           O
HETATM   47  O7  MLI A 202      24.384  21.005   2.111  1.00 37.67           O
HETATM   48  O8  MLI A 202      21.662  19.050   4.234  1.00 29.20           O
HETATM   49  O9  MLI A 202      22.757  19.819   6.004  1.00 32.41           O
END
"""

pdb_6ci0 = """\
CRYST1  124.916  130.969  177.788  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   GLU D 280      33.656 130.051  61.834  1.00 60.71           N
ATOM      2  CA  GLU D 280      32.942 128.906  61.277  1.00 64.42           C
ATOM      3  C   GLU D 280      32.833 128.999  59.760  1.00 63.93           C
ATOM      4  O   GLU D 280      32.859 127.968  59.076  1.00 59.27           O
ATOM      5  CB  GLU D 280      31.552 128.782  61.912  1.00 54.85           C
ATOM      6  CG  GLU D 280      30.643 127.780  61.212  1.00 53.85           C
ATOM      7  CD  GLU D 280      31.174 126.357  61.315  1.00 66.74           C
ATOM      8  OE1 GLU D 280      30.871 125.533  60.425  1.00 52.44           O
ATOM      9  OE2 GLU D 280      31.903 126.061  62.286  1.00 54.41           O
ATOM     10  N   HIS D 283      35.793 127.114  58.422  1.00 70.70           N
ATOM     11  CA  HIS D 283      36.022 125.704  58.706  1.00 76.04           C
ATOM     12  C   HIS D 283      35.620 124.842  57.515  1.00 75.81           C
ATOM     13  O   HIS D 283      34.532 125.007  56.952  1.00 73.12           O
ATOM     14  CB  HIS D 283      35.245 125.274  59.950  1.00 63.91           C
ATOM     15  CG  HIS D 283      35.750 124.001  60.556  1.00 77.83           C
ATOM     16  ND1 HIS D 283      35.057 123.307  61.524  1.00 70.21           N
ATOM     17  CD2 HIS D 283      36.884 123.297  60.329  1.00 83.81           C
ATOM     18  CE1 HIS D 283      35.743 122.232  61.868  1.00 76.16           C
ATOM     19  NE2 HIS D 283      36.855 122.202  61.157  1.00 77.57           N
ATOM     20  N   HIS D 285      34.687 121.139  56.164  1.00 89.53           N
ATOM     21  CA  HIS D 285      34.193 119.839  56.609  1.00 89.21           C
ATOM     22  C   HIS D 285      34.737 118.711  55.739  1.00 97.05           C
ATOM     23  O   HIS D 285      34.598 118.735  54.517  1.00102.12           O
ATOM     24  CB  HIS D 285      32.664 119.811  56.593  1.00 80.78           C
ATOM     25  CG  HIS D 285      32.033 120.746  57.575  1.00 74.20           C
ATOM     26  ND1 HIS D 285      30.673 120.964  57.627  1.00 80.37           N
ATOM     27  CD2 HIS D 285      32.575 121.520  58.545  1.00 69.93           C
ATOM     28  CE1 HIS D 285      30.405 121.832  58.586  1.00 63.62           C
ATOM     29  NE2 HIS D 285      31.542 122.187  59.156  1.00 69.17           N
ATOM     30  OXT HIS D 285      35.316 117.745  56.237  1.00106.74           O
TER
HETATM   31 CD    CD D 306      32.310 123.693  61.414  1.00 62.72          CD
TER
END
"""

pdb_6pw0 = """\
CRYST1  124.905  131.477  176.601  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   GLY A 283       2.158 -23.592  22.695  1.00 43.97           N
ATOM      2  CA  GLY A 283       1.527 -24.638  21.910  1.00 36.26           C
ATOM      3  C   GLY A 283       0.317 -25.262  22.569  1.00 36.63           C
ATOM      4  O   GLY A 283      -0.651 -25.617  21.888  1.00 38.07           O
ATOM      5  N   HIS A 284       0.361 -25.460  23.892  1.00 38.97           N
ATOM      6  CA  HIS A 284      -0.890 -26.007  24.407  1.00 38.84           C
ATOM      7  C   HIS A 284      -1.977 -24.933  24.506  1.00 40.83           C
ATOM      8  O   HIS A 284      -3.102 -25.188  24.059  1.00 41.06           O
ATOM      9  CB  HIS A 284      -0.792 -26.692  25.768  1.00 34.31           C
ATOM     10  CG  HIS A 284      -2.129 -27.209  26.216  1.00 38.28           C
ATOM     11  ND1 HIS A 284      -2.545 -28.498  25.970  1.00 41.24           N
ATOM     12  CD2 HIS A 284      -3.190 -26.575  26.768  1.00 38.03           C
ATOM     13  CE1 HIS A 284      -3.779 -28.657  26.408  1.00 39.76           C
ATOM     14  NE2 HIS A 284      -4.202 -27.501  26.885  1.00 47.41           N
ATOM     15  N   PRO A 285      -1.718 -23.745  25.086  1.00 43.13           N
ATOM     16  CA  PRO A 285      -2.751 -22.693  25.047  1.00 40.78           C
ATOM     17  C   PRO A 285      -3.381 -22.531  23.680  1.00 38.41           C
ATOM     18  O   PRO A 285      -4.585 -22.264  23.596  1.00 39.68           O
ATOM     19  CB  PRO A 285      -1.975 -21.429  25.463  1.00 40.79           C
ATOM     20  CG  PRO A 285      -0.928 -21.929  26.373  1.00 35.86           C
ATOM     21  CD  PRO A 285      -0.523 -23.288  25.830  1.00 39.70           C
ATOM     22  N   GLU A 286      -2.603 -22.730  22.607  1.00 36.15           N
ATOM     23  CA  GLU A 286      -3.115 -22.578  21.248  1.00 38.27           C
ATOM     24  C   GLU A 286      -4.362 -23.422  21.008  1.00 39.27           C
ATOM     25  O   GLU A 286      -5.283 -22.987  20.308  1.00 36.97           O
ATOM     26  CB  GLU A 286      -2.028 -22.938  20.234  1.00 36.64           C
ATOM     27  CG  GLU A 286      -2.561 -23.499  18.935  1.00 34.96           C
ATOM     28  CD  GLU A 286      -2.843 -22.443  17.870  1.00 40.64           C
ATOM     29  OE1 GLU A 286      -2.620 -21.232  18.116  1.00 32.96           O
ATOM     30  OE2 GLU A 286      -3.303 -22.840  16.775  1.00 41.78           O
ATOM     31  N   VAL A 287      -4.415 -24.632  21.575  1.00 34.60           N
ATOM     32  CA  VAL A 287      -5.549 -25.496  21.272  1.00 37.31           C
ATOM     33  C   VAL A 287      -6.761 -25.101  22.105  1.00 42.26           C
ATOM     34  O   VAL A 287      -7.904 -25.334  21.694  1.00 36.89           O
ATOM     35  CB  VAL A 287      -5.193 -26.987  21.461  1.00 39.64           C
ATOM     36  CG1 VAL A 287      -3.856 -27.329  20.813  1.00 36.85           C
ATOM     37  CG2 VAL A 287      -5.259 -27.427  22.934  1.00 32.36           C
ATOM     38  N   TYR A 288      -6.548 -24.475  23.265  1.00 44.67           N
ATOM     39  CA  TYR A 288      -7.678 -23.961  24.023  1.00 38.12           C
ATOM     40  C   TYR A 288      -8.137 -22.617  23.471  1.00 38.96           C
ATOM     41  O   TYR A 288      -9.329 -22.284  23.552  1.00 38.30           O
ATOM     42  CB  TYR A 288      -7.300 -23.916  25.503  1.00 37.83           C
ATOM     43  CG  TYR A 288      -7.048 -25.317  26.004  1.00 40.02           C
ATOM     44  CD1 TYR A 288      -8.112 -26.163  26.295  1.00 37.77           C
ATOM     45  CD2 TYR A 288      -5.754 -25.828  26.100  1.00 33.10           C
ATOM     46  CE1 TYR A 288      -7.897 -27.463  26.716  1.00 37.14           C
ATOM     47  CE2 TYR A 288      -5.522 -27.137  26.520  1.00 34.44           C
ATOM     48  CZ  TYR A 288      -6.596 -27.946  26.823  1.00 37.33           C
ATOM     49  OH  TYR A 288      -6.393 -29.240  27.244  1.00 39.25           O
TER
HETATM   50 CU    CU A 617      -1.040 -29.779  24.958  1.00 38.43          CU
END
"""

pdb_4fk9 = """\
CRYST1   62.805  102.360   45.346  90.00  90.00  90.00 P 21 21 2
ATOM      1  N   TRP A  80      -1.333  13.540  -7.795  1.00  7.17           N
ATOM      2  CA  TRP A  80      -0.757  13.966  -6.521  1.00  8.43           C
ATOM      3  C   TRP A  80      -0.369  12.792  -5.622  1.00  8.15           C
ATOM      4  O   TRP A  80       0.321  12.996  -4.628  1.00  9.85           O
ATOM      5  CB  TRP A  80      -1.722  14.904  -5.776  1.00  9.31           C
ATOM      6  CG  TRP A  80      -2.088  16.106  -6.591  1.00  9.60           C
ATOM      7  CD1 TRP A  80      -1.241  16.922  -7.290  1.00 10.49           C
ATOM      8  CD2 TRP A  80      -3.401  16.608  -6.811  1.00  9.93           C
ATOM      9  NE1 TRP A  80      -1.962  17.901  -7.942  1.00 10.90           N
ATOM     10  CE2 TRP A  80      -3.291  17.730  -7.658  1.00 10.43           C
ATOM     11  CE3 TRP A  80      -4.662  16.223  -6.370  1.00 10.98           C
ATOM     12  CZ2 TRP A  80      -4.402  18.451  -8.084  1.00 11.72           C
ATOM     13  CZ3 TRP A  80      -5.758  16.938  -6.788  1.00 12.31           C
ATOM     14  CH2 TRP A  80      -5.627  18.038  -7.640  1.00 12.71           C
ATOM     15  N   VAL A 102      -7.255  11.901 -12.055  1.00  5.18           N
ATOM     16  CA  VAL A 102      -6.677  13.238 -12.106  1.00  5.61           C
ATOM     17  C   VAL A 102      -5.260  13.158 -12.678  1.00  5.24           C
ATOM     18  O   VAL A 102      -4.380  12.532 -12.075  1.00  5.58           O
ATOM     19  CB  VAL A 102      -6.633  13.875 -10.692  1.00  6.12           C
ATOM     20  CG1 VAL A 102      -6.056  15.281 -10.757  1.00  7.01           C
ATOM     21  CG2 VAL A 102      -8.025  13.878 -10.043  1.00  6.63           C
ATOM     22  N   LEU A 103      -5.054  13.807 -13.826  1.00  5.19           N
ATOM     23  CA  LEU A 103      -3.746  13.966 -14.454  1.00  5.32           C
ATOM     24  C   LEU A 103      -3.328  15.435 -14.397  1.00  5.33           C
ATOM     25  O   LEU A 103      -4.154  16.325 -14.180  1.00  5.87           O
ATOM     26  CB  LEU A 103      -3.781  13.559 -15.934  1.00  5.45           C
ATOM     27  CG  LEU A 103      -4.249  12.142 -16.254  1.00  5.99           C
ATOM     28  CD1 LEU A 103      -4.187  11.944 -17.761  1.00  6.55           C
ATOM     29  CD2 LEU A 103      -3.430  11.107 -15.509  1.00  6.56           C
ATOM     30  N   TRP A 109       1.066  21.409 -12.185  1.00  8.21           N
ATOM     31  CA  TRP A 109       1.576  20.288 -11.421  1.00  9.01           C
ATOM     32  C   TRP A 109       2.562  19.479 -12.263  1.00  9.08           C
ATOM     33  O   TRP A 109       3.116  19.996 -13.228  1.00  9.52           O
ATOM     34  CB  TRP A 109       0.410  19.476 -10.835  1.00 10.23           C
ATOM     35  CG  TRP A 109      -0.352  20.268  -9.813  1.00 10.18           C
ATOM     36  CD1 TRP A 109       0.091  20.621  -8.568  1.00 10.81           C
ATOM     37  CD2 TRP A 109      -1.672  20.820  -9.940  1.00 10.23           C
ATOM     38  NE1 TRP A 109      -0.863  21.348  -7.917  1.00 10.88           N
ATOM     39  CE2 TRP A 109      -1.959  21.482  -8.728  1.00 10.68           C
ATOM     40  CE3 TRP A 109      -2.647  20.809 -10.950  1.00 10.49           C
ATOM     41  CZ2 TRP A 109      -3.172  22.134  -8.497  1.00 11.63           C
ATOM     42  CZ3 TRP A 109      -3.858  21.461 -10.710  1.00 11.02           C
ATOM     43  CH2 TRP A 109      -4.106  22.111  -9.495  1.00 11.83           C
ATOM     44  N   GLU A 134      -8.598  13.184 -16.942  1.00  4.84           N
ATOM     45  CA  GLU A 134      -8.849  14.628 -16.934  1.00  5.18           C
ATOM     46  C   GLU A 134      -7.573  15.380 -16.591  1.00  5.11           C
ATOM     47  O   GLU A 134      -6.785  14.933 -15.769  1.00  5.98           O
ATOM     48  CB  GLU A 134      -9.991  14.987 -15.964  1.00  5.54           C
ATOM     49  CG  GLU A 134      -9.693  14.785 -14.487  1.00  5.98           C
ATOM     50  CD  GLU A 134      -9.167  16.011 -13.780  1.00  6.52           C
ATOM     51  OE1 GLU A 134      -8.833  17.027 -14.429  1.00  7.02           O
ATOM     52  OE2 GLU A 134      -9.106  15.931 -12.512  1.00  7.28           O
ATOM     53  N   VAL A 135      -7.359  16.512 -17.253  1.00  5.27           N
ATOM     54  CA  VAL A 135      -6.249  17.422 -16.937  1.00  5.54           C
ATOM     55  C   VAL A 135      -6.707  18.445 -15.894  1.00  5.27           C
ATOM     56  O   VAL A 135      -7.610  19.249 -16.159  1.00  5.62           O
ATOM     57  CB  VAL A 135      -5.747  18.140 -18.218  1.00  5.80           C
ATOM     58  CG1 VAL A 135      -4.874  19.341 -17.879  1.00  6.11           C
ATOM     59  CG2 VAL A 135      -4.992  17.165 -19.099  1.00  6.90           C
ATOM     60  N   HIS A 136      -6.062  18.462 -14.733  1.00  5.16           N
ATOM     61  CA  HIS A 136      -6.549  19.285 -13.634  1.00  5.48           C
ATOM     62  C   HIS A 136      -6.036  20.726 -13.699  1.00  5.50           C
ATOM     63  O   HIS A 136      -6.576  21.612 -13.022  1.00  6.11           O
ATOM     64  CB  HIS A 136      -6.165  18.676 -12.276  1.00  6.00           C
ATOM     65  CG  HIS A 136      -7.193  18.886 -11.216  1.00  6.37           C
ATOM     66  ND1 HIS A 136      -8.315  18.094 -11.127  1.00  6.85           N
ATOM     67  CD2 HIS A 136      -7.296  19.816 -10.234  1.00  7.59           C
ATOM     68  CE1 HIS A 136      -9.050  18.505 -10.112  1.00  7.39           C
ATOM     69  NE2 HIS A 136      -8.458  19.545  -9.551  1.00  7.54           N
ATOM     70  N   ASP A 137      -5.003  20.976 -14.501  1.00  5.49           N
ATOM     71  CA  ASP A 137      -4.281  22.254 -14.413  1.00  5.83           C
ATOM     72  C   ASP A 137      -5.107  23.461 -14.847  1.00  5.81           C
ATOM     73  O   ASP A 137      -4.742  24.586 -14.515  1.00  6.55           O
ATOM     74  CB  ASP A 137      -2.980  22.215 -15.224  1.00  6.05           C
ATOM     75  CG  ASP A 137      -2.117  21.016 -14.878  1.00  6.15           C
ATOM     76  OD1 ASP A 137      -2.602  19.879 -15.075  1.00  6.44           O
ATOM     77  OD2 ASP A 137      -0.960  21.205 -14.410  1.00  7.11           O
ATOM     78  N   THR A 138      -6.200  23.241 -15.578  1.00  5.83           N
ATOM     79  CA  THR A 138      -7.077  24.306 -16.035  1.00  6.02           C
ATOM     80  C   THR A 138      -7.956  24.896 -14.928  1.00  5.98           C
ATOM     81  O   THR A 138      -8.595  25.928 -15.138  1.00  6.47           O
ATOM     82  CB  THR A 138      -7.997  23.777 -17.162  1.00  5.91           C
ATOM     83  OG1 THR A 138      -8.584  22.533 -16.754  1.00  6.11           O
ATOM     84  CG2 THR A 138      -7.220  23.515 -18.436  1.00  6.41           C
ATOM     85  N   THR A 139      -8.013  24.238 -13.767  1.00  6.07           N
ATOM     86  CA  THR A 139      -8.980  24.580 -12.723  1.00  6.33           C
ATOM     87  C   THR A 139      -8.900  26.048 -12.327  1.00  6.47           C
ATOM     88  O   THR A 139      -7.861  26.524 -11.860  1.00  7.27           O
ATOM     89  CB  THR A 139      -8.745  23.701 -11.461  1.00  6.60           C
ATOM     90  OG1 THR A 139      -8.864  22.320 -11.808  1.00  6.55           O
ATOM     91  CG2 THR A 139      -9.753  24.005 -10.375  1.00  7.48           C
ATOM     92  N   ASN A 177     -10.327  20.025 -16.206  1.00  5.25           N
ATOM     93  CA  ASN A 177     -11.162  20.198 -15.028  1.00  5.37           C
ATOM     94  C   ASN A 177     -11.575  21.651 -14.842  1.00  5.42           C
ATOM     95  O   ASN A 177     -10.730  22.557 -14.934  1.00  5.85           O
ATOM     96  CB  ASN A 177     -10.394  19.777 -13.777  1.00  5.32           C
ATOM     97  CG  ASN A 177     -11.277  19.691 -12.558  1.00  5.31           C
ATOM     98  OD1 ASN A 177     -12.212  18.891 -12.514  1.00  6.04           O
ATOM     99  ND2 ASN A 177     -10.979  20.513 -11.547  1.00  5.95           N
ATOM    100  N   TRP A 303     -16.563  12.726  -5.526  1.00  6.38           N
ATOM    101  CA  TRP A 303     -15.249  13.256  -5.167  1.00  6.35           C
ATOM    102  C   TRP A 303     -15.024  13.031  -3.669  1.00  6.63           C
ATOM    103  O   TRP A 303     -15.872  13.482  -2.887  1.00  7.47           O
ATOM    104  CB  TRP A 303     -15.148  14.766  -5.484  1.00  7.17           C
ATOM    105  CG  TRP A 303     -13.762  15.273  -5.225  1.00  7.28           C
ATOM    106  CD1 TRP A 303     -13.245  15.632  -4.020  1.00  7.59           C
ATOM    107  CD2 TRP A 303     -12.693  15.392  -6.174  1.00  7.27           C
ATOM    108  NE1 TRP A 303     -11.922  15.979  -4.154  1.00  7.65           N
ATOM    109  CE2 TRP A 303     -11.560  15.834  -5.467  1.00  7.42           C
ATOM    110  CE3 TRP A 303     -12.581  15.162  -7.550  1.00  7.59           C
ATOM    111  CZ2 TRP A 303     -10.329  16.055  -6.086  1.00  8.07           C
ATOM    112  CZ3 TRP A 303     -11.353  15.390  -8.170  1.00  7.80           C
ATOM    113  CH2 TRP A 303     -10.247  15.825  -7.433  1.00  8.40           C
TER
HETATM  114 MG    MG A 405     -21.712 -30.025 -37.734  1.00 26.14          MG
HETATM  115  O   HOH A 837     -12.208  19.650  -9.070  1.00  9.36           O
END
"""

pdb_7aq6 = """\
CRYST1   69.054   76.590  108.629  90.00  93.34  90.00 P 1 21 1
ATOM      1  N   ASN A 241       4.761 -12.831  35.604  1.00 19.11           N
ATOM      2  CA  ASN A 241       3.918 -11.711  36.011  1.00 17.10           C
ATOM      3  C   ASN A 241       3.152 -12.044  37.290  1.00 19.09           C
ATOM      4  O   ASN A 241       3.077 -13.198  37.713  1.00 20.80           O
ATOM      5  CB  ASN A 241       2.951 -11.338  34.879  1.00 16.55           C
ATOM      6  CG  ASN A 241       3.689 -10.782  33.677  1.00 23.19           C
ATOM      7  OD1 ASN A 241       4.325  -9.741  33.766  1.00 32.76           O
ATOM      8  ND2 ASN A 241       3.672 -11.515  32.578  1.00 33.05           N
ATOM      9  N   HIS A 326       1.885 -16.510  30.871  1.00 19.63           N
ATOM     10  CA  HIS A 326       2.551 -15.223  30.923  1.00 20.41           C
ATOM     11  C   HIS A 326       1.739 -14.234  31.760  1.00 28.84           C
ATOM     12  O   HIS A 326       2.030 -14.045  32.948  1.00 25.04           O
ATOM     13  CB  HIS A 326       2.809 -14.741  29.486  1.00 21.55           C
ATOM     14  CG  HIS A 326       3.487 -13.418  29.410  1.00 23.63           C
ATOM     15  ND1 HIS A 326       4.781 -13.207  29.842  1.00 26.79           N
ATOM     16  CD2 HIS A 326       3.030 -12.220  28.987  1.00 27.65           C
ATOM     17  CE1 HIS A 326       5.095 -11.938  29.674  1.00 32.40           C
ATOM     18  NE2 HIS A 326       4.051 -11.323  29.151  1.00 30.65           N
ATOM     19  N   GLY A 327       0.703 -13.624  31.181  1.00 21.97           N
ATOM     20  CA  GLY A 327      -0.074 -12.658  31.932  1.00 21.87           C
ATOM     21  C   GLY A 327      -0.694 -13.254  33.183  1.00 18.62           C
ATOM     22  O   GLY A 327      -1.129 -14.403  33.212  1.00 20.46           O
ATOM     23  N   ASN A 329      -3.623 -11.750  35.708  1.00 21.71           N
ATOM     24  CA  ASN A 329      -4.479 -10.574  35.821  1.00 19.29           C
ATOM     25  C   ASN A 329      -5.713 -10.811  36.683  1.00 16.39           C
ATOM     26  O   ASN A 329      -6.522 -11.704  36.399  1.00 19.62           O
ATOM     27  CB  ASN A 329      -4.904 -10.112  34.425  1.00 15.66           C
ATOM     28  CG  ASN A 329      -3.698  -9.829  33.532  1.00 22.04           C
ATOM     29  OD1 ASN A 329      -3.394 -10.602  32.613  1.00 22.88           O
ATOM     30  ND2 ASN A 329      -3.025  -8.703  33.782  1.00 23.78           N
ATOM     31  N   ALA A 340      -2.712 -16.021  31.309  1.00 18.20           N
ATOM     32  CA  ALA A 340      -2.729 -16.120  29.858  1.00 22.31           C
ATOM     33  C   ALA A 340      -1.800 -17.256  29.436  1.00 27.23           C
ATOM     34  O   ALA A 340      -0.651 -17.311  29.889  1.00 25.92           O
ATOM     35  CB  ALA A 340      -2.291 -14.795  29.238  1.00 21.72           C
ATOM     36  N   LEU A 381      -1.437 -13.601  25.739  1.00 21.95           N
ATOM     37  CA  LEU A 381      -0.385 -13.086  26.590  1.00 18.91           C
ATOM     38  C   LEU A 381      -0.881 -12.291  27.793  1.00 25.18           C
ATOM     39  O   LEU A 381      -0.242 -12.340  28.841  1.00 20.84           O
ATOM     40  CB  LEU A 381       0.560 -12.207  25.776  1.00 23.80           C
ATOM     41  CG  LEU A 381       1.496 -12.919  24.798  1.00 25.91           C
ATOM     42  CD1 LEU A 381       2.421 -11.908  24.192  1.00 21.61           C
ATOM     43  CD2 LEU A 381       2.271 -13.965  25.575  1.00 23.68           C
ATOM     44  N   HIS A 382      -1.967 -11.520  27.671  1.00 19.69           N
ATOM     45  CA  HIS A 382      -2.391 -10.618  28.749  1.00 18.02           C
ATOM     46  C   HIS A 382      -3.891 -10.383  28.669  1.00 22.20           C
ATOM     47  O   HIS A 382      -4.508 -10.557  27.614  1.00 20.73           O
ATOM     48  CB  HIS A 382      -1.660  -9.267  28.702  1.00 22.28           C
ATOM     49  CG  HIS A 382      -0.250  -9.343  29.173  1.00 43.18           C
ATOM     50  ND1 HIS A 382       0.073  -9.496  30.503  1.00 43.77           N
ATOM     51  CD2 HIS A 382       0.924  -9.318  28.496  1.00 47.93           C
ATOM     52  CE1 HIS A 382       1.387  -9.578  30.623  1.00 49.37           C
ATOM     53  NE2 HIS A 382       1.928  -9.453  29.424  1.00 45.30           N
ATOM     54  N   THR A 383      -4.481  -9.984  29.805  1.00 20.84           N
ATOM     55  CA  THR A 383      -5.932  -9.843  29.894  1.00 19.04           C
ATOM     56  C   THR A 383      -6.275  -8.590  30.685  1.00 16.13           C
ATOM     57  O   THR A 383      -5.593  -8.263  31.666  1.00 17.88           O
ATOM     58  CB  THR A 383      -6.575 -11.070  30.560  1.00 21.61           C
ATOM     59  OG1 THR A 383      -6.195 -12.256  29.839  1.00 22.64           O
ATOM     60  CG2 THR A 383      -8.098 -10.956  30.539  1.00 18.32           C
ATOM     61  N   TYR A 392     -10.688  -8.929  27.985  1.00 17.75           N
ATOM     62  CA  TYR A 392     -10.065  -8.614  26.704  1.00 22.21           C
ATOM     63  C   TYR A 392      -8.650  -9.169  26.752  1.00 20.45           C
ATOM     64  O   TYR A 392      -7.866  -8.798  27.631  1.00 18.35           O
ATOM     65  CB  TYR A 392     -10.035  -7.097  26.441  1.00 18.12           C
ATOM     66  CG  TYR A 392     -11.410  -6.447  26.414  1.00 18.82           C
ATOM     67  CD1 TYR A 392     -12.127  -6.255  27.587  1.00 19.07           C
ATOM     68  CD2 TYR A 392     -11.964  -5.988  25.228  1.00 21.24           C
ATOM     69  CE1 TYR A 392     -13.405  -5.653  27.570  1.00 18.62           C
ATOM     70  CE2 TYR A 392     -13.228  -5.384  25.203  1.00 23.53           C
ATOM     71  CZ  TYR A 392     -13.927  -5.221  26.385  1.00 21.97           C
ATOM     72  OH  TYR A 392     -15.153  -4.614  26.377  1.00 23.04           O
ATOM     73  N   THR A 393      -8.312 -10.050  25.815  1.00 23.52           N
ATOM     74  CA  THR A 393      -7.018 -10.729  25.858  1.00 21.55           C
ATOM     75  C   THR A 393      -6.269 -10.502  24.555  1.00 24.47           C
ATOM     76  O   THR A 393      -6.870 -10.551  23.483  1.00 21.43           O
ATOM     77  CB  THR A 393      -7.231 -12.230  26.107  1.00 20.13           C
ATOM     78  OG1 THR A 393      -7.796 -12.402  27.408  1.00 20.07           O
ATOM     79  CG2 THR A 393      -5.929 -12.997  26.030  1.00 23.26           C
ATOM     80  N   THR A 394      -4.963 -10.230  24.651  1.00 19.62           N
ATOM     81  CA  THR A 394      -4.108 -10.150  23.460  1.00 21.63           C
ATOM     82  C   THR A 394      -3.769 -11.539  22.934  1.00 26.39           C
ATOM     83  O   THR A 394      -3.437 -12.443  23.705  1.00 22.21           O
ATOM     84  CB  THR A 394      -2.808  -9.423  23.765  1.00 21.37           C
ATOM     85  OG1 THR A 394      -2.232  -9.940  24.978  1.00 21.46           O
ATOM     86  CG2 THR A 394      -3.039  -7.913  23.888  1.00 19.12           C
ATOM     87  N   GLY A 432       1.311  -7.372  22.895  1.00 20.74           N
ATOM     88  CA  GLY A 432       1.805  -7.904  24.146  1.00 22.54           C
ATOM     89  C   GLY A 432       0.838  -7.620  25.282  1.00 20.27           C
ATOM     90  O   GLY A 432      -0.079  -8.402  25.548  1.00 22.30           O
ATOM     91  N   HIS A 433       1.027  -6.495  25.950  1.00 16.16           N
ATOM     92  CA  HIS A 433       0.107  -6.099  27.008  1.00 17.69           C
ATOM     93  C   HIS A 433      -1.079  -5.349  26.412  1.00 17.00           C
ATOM     94  O   HIS A 433      -1.000  -4.803  25.309  1.00 19.56           O
ATOM     95  CB  HIS A 433       0.811  -5.210  28.015  1.00 24.65           C
ATOM     96  CG  HIS A 433       1.563  -5.967  29.056  1.00 32.69           C
ATOM     97  ND1 HIS A 433       1.143  -6.046  30.364  1.00 33.76           N
ATOM     98  CD2 HIS A 433       2.722  -6.660  28.991  1.00 41.51           C
ATOM     99  CE1 HIS A 433       2.013  -6.749  31.062  1.00 35.45           C
ATOM    100  NE2 HIS A 433       2.966  -7.152  30.246  1.00 38.10           N
ATOM    101  N   LEU A 434      -2.181  -5.306  27.165  1.00 20.68           N
ATOM    102  CA  LEU A 434      -3.269  -4.371  26.870  1.00 18.70           C
ATOM    103  C   LEU A 434      -3.838  -3.879  28.203  1.00 24.90           C
ATOM    104  O   LEU A 434      -3.635  -4.496  29.258  1.00 19.19           O
ATOM    105  CB  LEU A 434      -4.358  -4.994  25.982  1.00 17.76           C
ATOM    106  CG  LEU A 434      -5.395  -5.935  26.617  1.00 21.88           C
ATOM    107  CD1 LEU A 434      -6.357  -6.497  25.541  1.00 20.93           C
ATOM    108  CD2 LEU A 434      -4.773  -7.068  27.430  1.00 19.92           C
TER
HETATM  109 CL    CL A 708       0.202  -9.402  33.617  0.66 19.44          CL
HETATM  110  S1  CUZ A 709       6.370  -8.674  29.704  0.58 37.18           S
HETATM  111 CU1  CUZ A 709       4.335  -9.340  28.464  0.45 50.33          CU
HETATM  112 CU2  CUZ A 709       7.753  -7.374  30.821  0.18 10.97          CU
HETATM  113 CU3  CUZ A 709       5.091  -7.336  30.882  0.55 24.87          CU
HETATM  114 CU4  CUZ A 709       6.315  -6.638  28.554  0.65 35.93          CU
HETATM  115  O   HOH A 827      -4.117 -12.800  31.600  1.00 22.38           O
HETATM  116  O   HOH A 836      -3.668  -6.755  30.892  1.00 48.17           O
HETATM  117  O   HOH A 897      -0.964  -6.414  31.950  1.00 34.98           O
END
"""

RING_H = ('HD1', 'HE2', 'HE1', 'HD2')

def ring_h(prefix, pdb_str, chain, resseq, element, args=()):
  '''reduce2 on a model string; returns {ring H name: distance to the nearest
  atom of the element} for His chain resseq, the description and the model'''
  fn = f'{prefix}_in.pdb'
  with open(fn, 'w') as f:
    f.write(pdb_str)
  result = run_program(program_class=reduce2.Program, logger=null_out(),
    args=[fn, f'output.filename={prefix}_out.pdb', '--overwrite'] + list(args))
  hierarchy = result.model.get_hierarchy()
  metals = [a for a in hierarchy.atoms()
    if a.element.strip().upper() == element]
  assert len(metals) > 0, element
  distances = {}
  for a in hierarchy.atoms():
    rg = a.parent().parent()
    if (a.parent().resname == 'HIS' and rg.parent().id.strip() == chain and
        rg.resseq.strip() == resseq and a.name.strip() in RING_H):
      d = None
      for m in metals:
        if d is None or a.distance(m) < d:
          d = a.distance(m)
      distances[a.name.strip()] = d
  return distances, result.description, result.model

def ring_nh(distances):
  '''the names of the ring N-H, sorted'''
  return sorted(n for n in distances if n in ('HD1', 'HE2'))

def test_1t69_his_without_mover():
  '''His A 180, with no Mover (HE1 not placed), loses HD1 to the ion
  lock-down and keeps HE2, with flips off (the default) and on. With
  approach=optimize and HD1 its one ring H, it keeps HD1, and says so; with a
  Cu also on NE2 (both ring N on ions) it loses HD1. A Cu at occupancy 0 there
  does not count: HD1 stays, and with approach=add HE2. Without ND1 and with the
  Zn on NE2, it keeps HE2, with flips off and on. Split into altlocs A and B
  with the Zn in A only, reconcile_his_charges=True keeps the two charges for
  A's ion lock'''
  for args in ([], ['add_flip_movers=True']):
    distances, description, model = ring_h('tst_reduce2_metal_his_1t69',
      pdb_1t69, 'A', '180', 'ZN', args)
    assert ring_nh(distances) == ['HE2'], (args, distances)
    assert 'Did not add MoverHisFlip to chain A HIS 180' in description, (
      args, description)
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_place',
    pdb_1t69, 'A', '180', 'ZN', ['approach=place'])
  assert ring_nh(distances) == ['HD1', 'HE2'], distances
  keep = model.get_hierarchy().atom_selection_cache().selection(
    'not (resname HIS and resseq 180 and name HE2)')
  assert keep.count(False) == 1, keep.count(False)
  hd1_only = model.select(keep).model_as_pdb()
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_hd1',
    hd1_only, 'A', '180', 'ZN', ['approach=optimize'])
  assert ring_nh(distances) == ['HD1'], distances
  assert ('Keeping Hydrogen on chain A HIS 180 ND1 (ionic bond to ZN): its one '
    'ring H') in description, description
  cu = ('HETATM 9001 CU    CU A 380      26.308  -2.453 -12.629  1.00 50.00'
    '          CU\n')
  two_ions = hd1_only.replace('END\n', cu + 'END\n')
  assert two_ions != hd1_only
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_two_ions',
    two_ions, 'A', '180', 'ZN', ['approach=optimize'])
  assert ring_nh(distances) == [], distances
  cu0 = cu.replace('  1.00 50.00', '  0.00 50.00')
  assert cu0 != cu
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_cu0',
    hd1_only.replace('END\n', cu0 + 'END\n'), 'A', '180', 'ZN',
    ['approach=optimize'])
  assert ring_nh(distances) == ['HD1'], distances
  pdb_cu0 = pdb_1t69.replace('END\n', cu0 + 'END\n')
  assert pdb_cu0 != pdb_1t69
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_cu0_add',
    pdb_cu0, 'A', '180', 'ZN')
  assert ring_nh(distances) == ['HE2'], distances
  nd1 = [l for l in pdb_1t69.splitlines(True) if ' ND1 HIS A 180' in l]
  zn = [l for l in pdb_1t69.splitlines(True) if 'ZN A 378' in l]
  assert len(nd1) == 1 and len(zn) == 1, (nd1, zn)
  pdb_no_nd1 = pdb_1t69.replace(nd1[0], '').replace(zn[0],
    zn[0][:30] + '  26.308  -2.453 -12.629' + zn[0][54:])
  for args in ([], ['add_flip_movers=True']):
    distances, description, model = ring_h('tst_reduce2_metal_his_1t69_no_nd1',
      pdb_no_nd1, 'A', '180', 'ZN', args)
    assert ring_nh(distances) == ['HE2'], (args, distances)
  pdb_split = ''
  for l in pdb_1t69.splitlines(True):
    if l.startswith(('ATOM', 'HETATM')) and (l[16:26] == ' HIS A 180' or
        'ZN A 378' in l):
      pdb_split += l[:16] + 'A' + l[17:54] + '  0.50' + l[60:]
      if l[17:20] == 'HIS':
        pdb_split += l[:16] + 'B' + l[17:54] + '  0.50' + l[60:]
    else:
      pdb_split += l
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_altloc',
    pdb_split, 'A', '180', 'ZN', ['reconcile_his_charges=True'])
  assert 'His A 180: A 0 B +1; kept: A ion lock (ZN)' in description, (
    description)

def test_9pqf_ring_h_off_mg():
  '''His A 57 keeps a ring H, none within 2.0 A of Mg A 201; with the Mg at
  occupancy 0 the Mg does not count and HD1 stays 1.88 A from it'''
  distances, description, model = ring_h('tst_reduce2_metal_his_9pqf',
    pdb_9pqf, 'A', '57', 'MG')
  assert len(ring_nh(distances)) > 0, distances
  assert min(distances.values()) >= 2.0, distances
  mg = [l for l in pdb_9pqf.splitlines(True) if 'MG A 201' in l]
  assert len(mg) == 1, mg
  pdb_occ0 = pdb_9pqf.replace(mg[0], mg[0][:54] + '  0.00' + mg[0][60:])
  distances, description, model = ring_h('tst_reduce2_metal_his_9pqf_occ0',
    pdb_occ0, 'A', '57', 'MG')
  assert ring_nh(distances) == ['HD1'], distances
  assert distances['HD1'] < 2.0, distances

def test_6ci0_no_flip_onto_cd():
  '''His D 285 keeps HD1 in its modelled orientation, no ring H within
  2.7 A of Cd D 306, with flips off, on, and on with the His set Unflipped (a
  flip would put HE1 where HE2 points, 2.01 A from the Cd); with flips off no
  flip is suggested'''
  for args in ([], ['add_flip_movers=True'], ['add_flip_movers=True',
      'set_flip_states=1 . D HIS 285 Unflipped']):
    distances, description, model = ring_h('tst_reduce2_metal_his_6ci0',
      pdb_6ci0, 'D', '285', 'CD', args)
    assert ring_nh(distances) == ['HD1'], (args, distances)
    assert min(distances.values()) >= 2.7, (args, distances)
    if args == []:
      assert 'Suggested flips (add_flip_movers=False, none made): 0' in (
        description), description

def test_6pw0_crosslinked_his():
  '''His A 284, with no Mover, loses HD1 to the ion lock-down; its NE2 has
  the crosslink and no H, so the ring keeps no N-H'''
  distances, description, model = ring_h('tst_reduce2_metal_his_6pw0',
    pdb_6pw0, 'A', '284', 'CU')
  assert ring_nh(distances) == [], distances
  assert 'Did not add MoverHisFlip to chain A HIS 284' in description, (
    description)

def test_4fk9_symmetry_mg():
  '''His A 136 keeps HD1 only: HE2 would come within 1.96 A of a symmetry
  copy of Mg A 405'''
  distances, description, model = ring_h('tst_reduce2_metal_his_4fk9',
    pdb_4fk9, 'A', '136', 'MG')
  assert ring_nh(distances) == ['HD1'], ring_nh(distances)

def test_7aq6_floor_at_partial_cu():
  '''His A 382 by the CuZ cluster keeps HD1 only, no ring N-H within 2.0 A of a
  Cu: HE2 would be 1.76 A from Cu1, where the repulsion, weighted by Cu1's
  occupancy (0.45), does not outweigh the contacts and the floor does'''
  distances, description, model = ring_h('tst_reduce2_metal_his_7aq6',
    pdb_7aq6, 'A', '382', 'CU')
  assert ring_nh(distances) == ['HD1'], distances
  assert distances['HD1'] >= 2.0, distances

if __name__ == '__main__':
  test_1t69_his_without_mover()
  test_9pqf_ring_h_off_mg()
  test_6ci0_no_flip_onto_cd()
  test_6pw0_crosslinked_his()
  test_4fk9_symmetry_mg()
  test_7aq6_floor_at_partial_cu()
  print('OK')
