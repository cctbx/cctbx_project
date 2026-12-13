"""reduce2 placement at alcohols bound to Ti, Zr, Hf, V, Mo or W: an O-H whose
O has one heavy neighbour, a C in no double, triple, aromatic or delocalized
bond, bound to one of these metals within the alcohol window (up to 0.15 A
short of the summed covalent radii) is taken as an alkoxide, and reduce2 does
not build its H. Farther out the alcohol is neutral and keeps its H, which
the Optimizer turns at least 2.0 A from the metal when the O is bonded to a
metal of another residue; an O-H on a metal of its own residue rotates as
any O-H.
Models: 1DMR (DMSO reductase), Ser 147 and Mo 784 (OG 1.90 A), and the same
with V or Zn in place of Mo; 1QGU (nitrogenase MoFe protein), homocitrate
C 501 and FeMo-co C 503 (O7-Mo1 2.35 A); 1N2C (nitrogenase complex),
homocitrate C 494 and FeMo-co C 496 (O7-Mo1 2.17 A, O7 the nearest atom of
the homocitrate); 4WES (MoFe protein), homocitrate C 601 and FeMo-co C 602
(O7-Mo1 2.17 A); 2D1G, Ser A 175 and the V of vanadate A 801 (OG 2.24 A),
as a V ion and as the vanadate, and the vanadate moved to OG 1.95 A and as
AlF4; 1H2F, His A 10 and the trivanadate A 1209 (NE2 1.77 A from V1);
1P0Z, citrate B 1636 and molybdate B 1635 (OHB 2.07 A from the Mo); 1J9B,
arsenite A 403 (As(OH)3) and the residues within 4 A of it.
"""
from libtbx.utils import null_out
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2

pdb_1dmr = """\
CRYST1   80.880   80.880  229.700  90.00  90.00  90.00 P 41 21 2
ATOM   1112  N   SER A 147      -6.606  44.166  35.173  1.00  4.11           N
ATOM   1113  CA  SER A 147      -7.656  45.096  34.808  1.00  7.64           C
ATOM   1114  C   SER A 147      -9.039  44.784  35.353  1.00  7.40           C
ATOM   1115  O   SER A 147      -9.760  45.685  35.789  1.00  8.68           O
ATOM   1116  CB  SER A 147      -7.865  45.106  33.276  1.00  8.66           C
ATOM   1117  OG  SER A 147      -6.653  45.391  32.634  1.00 10.06           O
HETATM 6067 MO   6MO A 784      -5.260  46.566  32.098  1.00 12.66          MO
END
"""

pdb_1qgu = """\
CRYST1  204.030   75.300  163.010  90.00 122.61  90.00 C 1 2 1
HETATM15617  C1  HCA C 501      96.547 -20.184  38.556  1.00 10.87           C
HETATM15618  C2  HCA C 501      95.213 -20.049  39.510  1.00  9.95           C
HETATM15619  C3  HCA C 501      94.168 -21.043  39.241  1.00  9.42           C
HETATM15620  C4  HCA C 501      93.402 -21.123  37.915  1.00  9.49           C
HETATM15621  C5  HCA C 501      92.165 -22.074  38.039  1.00 10.00           C
HETATM15622  C6  HCA C 501      91.532 -22.526  36.720  1.00 11.86           C
HETATM15623  C7  HCA C 501      93.096 -21.107  40.367  1.00 13.15           C
HETATM15624  O1  HCA C 501      97.036 -19.182  38.219  1.00 14.62           O
HETATM15625  O2  HCA C 501      96.788 -21.440  38.356  1.00 14.37           O
HETATM15626  O3  HCA C 501      92.357 -22.713  35.738  1.00 11.52           O
HETATM15627  O4  HCA C 501      90.312 -22.698  36.698  1.00 11.46           O
HETATM15628  O5  HCA C 501      92.878 -22.233  40.972  1.00  8.73           O
HETATM15629  O6  HCA C 501      92.485 -20.140  40.624  1.00 10.26           O
HETATM15630  O7  HCA C 501      94.771 -22.430  39.173  1.00 10.32           O
HETATM15631  S1A CFM C 503      99.172 -27.139  43.981  1.00 11.50           S
HETATM15632  S1B CFM C 503      96.230 -25.163  40.257  1.00 10.12           S
HETATM15633  S2A CFM C 503      98.402 -24.308  46.005  1.00 12.46           S
HETATM15634  S2B CFM C 503      99.085 -23.608  42.289  1.00 10.77           S
HETATM15635  S3A CFM C 503      95.770 -28.360  42.506  1.00 10.89           S
HETATM15636  S3B CFM C 503      95.540 -22.310  42.410  1.00 10.01           S
HETATM15637  S4A CFM C 503      96.310 -27.153  46.228  1.00 12.81           S
HETATM15638  S4B CFM C 503      93.369 -25.214  42.535  1.00 10.35           S
HETATM15639  S5  CFM C 503      94.497 -23.760  45.779  1.00 10.47           S
HETATM15640 FE1  CFM C 503      98.455 -26.515  46.066  1.00 13.45          FE
HETATM15641 FE2  CFM C 503      98.455 -24.979  43.889  1.00 12.40          FE
HETATM15642 FE3  CFM C 503      96.319 -25.007  45.553  1.00 12.09          FE
HETATM15643 FE4  CFM C 503      96.850 -27.165  44.033  1.00 12.50          FE
HETATM15644 FE5  CFM C 503      95.357 -26.176  42.143  1.00 11.88          FE
HETATM15645 FE6  CFM C 503      96.930 -23.985  42.044  1.00 11.39          FE
HETATM15646 FE7  CFM C 503      94.832 -24.050  43.644  1.00 11.29          FE
HETATM15647 MO1  CFM C 503      94.466 -23.866  41.010  1.00 12.29          MO
END
"""

pdb_1n2c = """\
CRYST1   79.000  299.700  334.500  90.00  90.00  90.00 C 2 2 21
HETATM24232  C1  HCA C 494     -11.544  58.720  36.330  1.00 23.96           C
HETATM24233  C2  HCA C 494     -11.460  59.820  37.381  1.00 23.96           C
HETATM24234  C3  HCA C 494     -12.574  60.866  37.301  1.00 23.96           C
HETATM24235  C4  HCA C 494     -12.392  61.727  36.053  1.00 23.96           C
HETATM24236  C5  HCA C 494     -13.554  62.686  35.900  1.00 23.96           C
HETATM24237  C6  HCA C 494     -13.174  63.961  35.188  1.00 23.96           C
HETATM24238  C7  HCA C 494     -12.535  61.756  38.562  1.00 23.96           C
HETATM24239  O1  HCA C 494     -12.593  57.954  36.199  1.00 23.96           O
HETATM24240  O2  HCA C 494     -10.441  58.250  35.811  1.00 23.96           O
HETATM24241  O3  HCA C 494     -13.099  65.088  35.845  1.00 23.96           O
HETATM24242  O4  HCA C 494     -13.521  64.020  33.942  1.00 23.96           O
HETATM24243  O5  HCA C 494     -13.587  61.626  39.533  1.00 23.96           O
HETATM24244  O6  HCA C 494     -11.628  62.534  38.742  1.00 23.96           O
HETATM24245  O7  HCA C 494     -13.824  60.145  37.227  1.00 23.96           O
HETATM24246  S1A CFM C 496     -19.064  55.544  40.230  1.00 23.96           S
HETATM24247  S1B CFM C 496     -16.618  58.962  37.557  1.00 23.96           S
HETATM24248  S2A CFM C 496     -16.283  55.391  42.606  1.00 23.96           S
HETATM24249  S2B CFM C 496     -15.348  55.561  38.895  1.00 23.96           S
HETATM24250  S3A CFM C 496     -19.811  59.355  39.717  1.00 23.96           S
HETATM24251  S3B CFM C 496     -13.816  58.975  40.030  1.00 23.96           S
HETATM24252  S4A CFM C 496     -19.122  57.708  43.237  1.00 23.96           S
HETATM24253  S4B CFM C 496     -16.613  61.252  40.551  1.00 23.96           S
HETATM24254  S5  CFM C 496     -15.555  59.075  43.601  1.00 23.96           S
HETATM24255 FE1  CFM C 496     -18.548  55.625  42.474  1.00 23.96          FE
HETATM24256 FE2  CFM C 496     -16.865  56.099  40.509  1.00 23.96          FE
HETATM24257 FE3  CFM C 496     -16.921  57.592  42.607  1.00 23.96          FE
HETATM24258 FE4  CFM C 496     -18.856  57.705  40.961  1.00 23.96          FE
HETATM24259 FE5  CFM C 496     -17.511  59.322  39.670  1.00 23.96          FE
HETATM24260 FE6  CFM C 496     -15.600  57.799  39.210  1.00 23.96          FE
HETATM24261 FE7  CFM C 496     -15.691  59.317  41.332  1.00 23.96          FE
HETATM24262 MO1  CFM C 496     -15.264  60.377  38.829  1.00 23.96          MO
END
"""

pdb_4wes = """\
CRYST1   72.701  170.581   87.540  90.00  91.63  90.00 P 1 21 1
HETATM15513  C1  HCA C 601      17.973  13.282  -2.045  1.00  9.96           C
HETATM15514  C2  HCA C 601      18.306  13.814  -0.677  1.00  8.45           C
HETATM15515  C3  HCA C 601      17.603  13.143   0.497  1.00  8.16           C
HETATM15516  C4  HCA C 601      16.132  13.570   0.678  1.00  8.29           C
HETATM15517  C5  HCA C 601      15.596  13.047   2.007  1.00  8.83           C
HETATM15518  C6  HCA C 601      14.134  12.925   2.217  1.00  8.44           C
HETATM15519  C7  HCA C 601      18.343  13.470   1.777  1.00  8.04           C
HETATM15520  O1  HCA C 601      18.122  14.026  -3.042  1.00 10.96           O
HETATM15521  O2  HCA C 601      17.570  12.108  -2.135  1.00 11.01           O
HETATM15522  O3  HCA C 601      13.415  12.485   1.283  1.00  9.51           O
HETATM15523  O4  HCA C 601      13.693  13.183   3.362  1.00  9.15           O
HETATM15524  O5  HCA C 601      18.497  14.662   2.105  1.00  8.36           O
HETATM15525  O6  HCA C 601      18.718  12.509   2.505  1.00  8.49           O
HETATM15526  O7  HCA C 601      17.622  11.715   0.309  1.00  8.78           O
HETATM15527  CX  ICS C 602      21.625   8.324   1.139  1.00 10.07           C
HETATM15528  S1A ICS C 602      22.389   5.546  -0.492  1.00 10.08           S
HETATM15529  S1B ICS C 602      18.514   8.642   0.170  1.00  9.25           S
HETATM15530  S2A ICS C 602      24.724   8.272  -0.071  1.00  9.91           S
HETATM15531  S2B ICS C 602      21.527   9.012  -2.116  1.00  9.39           S
HETATM15532  S3A ICS C 602      19.888   5.809   2.486  1.00  9.91           S
HETATM15533  S3B ICS C 602      20.792  11.485   0.580  1.00  8.95           S
HETATM15534  S4A ICS C 602      23.732   6.453   2.893  1.00 10.29           S
HETATM15535  S4B ICS C 602      19.776   9.519   3.532  1.00  9.24           S
HETATM15536  S5A ICS C 602      23.452  10.338   3.044  1.00  9.81           S
HETATM15537 FE1  ICS C 602      24.273   6.192   0.666  1.00  9.98          FE
HETATM15538 FE2  ICS C 602      22.556   7.812  -0.568  1.00  9.26          FE
HETATM15539 FE3  ICS C 602      23.498   8.465   1.846  1.00  9.39          FE
HETATM15540 FE4  ICS C 602      21.835   6.408   1.570  1.00  9.50          FE
HETATM15541 FE5  ICS C 602      19.822   7.987   1.892  1.00  9.07          FE
HETATM15542 FE6  ICS C 602      20.573   9.407  -0.192  1.00  8.91          FE
HETATM15543 FE7  ICS C 602      21.458  10.028   2.162  1.00  8.94          FE
HETATM15544 MO1  ICS C 602      18.888  10.495   1.586  1.00  8.55          MO
END
"""

vo4_2d1g = """\
HETATM 7543  O1  VO4 A 801      35.514  31.628  -0.119  1.00 16.41           O
HETATM 7544  O2  VO4 A 801      37.896  32.839  -1.212  1.00 15.25           O
HETATM 7545  O3  VO4 A 801      35.244  34.432  -0.759  1.00 16.46           O
HETATM 7546  O4  VO4 A 801      36.799  33.267   1.779  1.00 16.91           O
HETATM 7547  V   VO4 A 801      36.512  33.269  -0.048  1.00 20.49           V
"""

# the vanadate moved along OG-V until the V is 1.95 A from OG
vo4_2d1g_195 = """\
HETATM 7543  O1  VO4 A 801      35.664  31.861  -0.037  1.00 16.41           O
HETATM 7544  O2  VO4 A 801      38.046  33.072  -1.130  1.00 15.25           O
HETATM 7545  O3  VO4 A 801      35.394  34.665  -0.677  1.00 16.46           O
HETATM 7546  O4  VO4 A 801      36.949  33.500   1.861  1.00 16.91           O
HETATM 7547  V   VO4 A 801      36.662  33.502   0.034  1.00 20.49           V
"""

# AlF4 at the site of the vanadate
alf_2d1g = """\
HETATM 7543  F1  ALF A 801      35.514  31.628  -0.119  1.00 16.41           F
HETATM 7544  F2  ALF A 801      37.896  32.839  -1.212  1.00 15.25           F
HETATM 7545  F3  ALF A 801      35.244  34.432  -0.759  1.00 16.46           F
HETATM 7546  F4  ALF A 801      36.799  33.267   1.779  1.00 16.91           F
HETATM 7547 AL   ALF A 801      36.512  33.269  -0.048  1.00 20.49          AL
"""

pdb_2d1g = """\
CRYST1  112.081  144.399  123.859  90.00  90.00  90.00 C 2 2 21
ATOM   1313  N   SER A 175      35.748  37.126   0.029  1.00 24.84           N
ATOM   1314  CA  SER A 175      37.213  37.370   0.034  1.00 25.03           C
ATOM   1315  C   SER A 175      37.690  38.517  -0.852  1.00 24.79           C
ATOM   1316  O   SER A 175      38.573  39.310  -0.466  1.00 25.11           O
ATOM   1317  CB  SER A 175      37.934  36.084  -0.387  1.00 25.48           C
ATOM   1318  OG  SER A 175      37.673  35.075   0.585  1.00 27.96           O
HETATM 7547  V     V A 801      36.512  33.269  -0.048  1.00 20.49           V
END
"""

pdb_1h2f = """\
CRYST1   55.758   55.758  163.586  90.00  90.00  90.00 P 41 21 2
ATOM     66  N   HIS A  10      60.534 -28.699 -17.490  1.00 27.55           N
ATOM     67  CA  HIS A  10      59.246 -28.591 -18.185  1.00 26.33           C
ATOM     68  C   HIS A  10      58.717 -27.154 -18.099  1.00 32.14           C
ATOM     69  O   HIS A  10      58.976 -26.443 -17.119  1.00 32.69           O
ATOM     70  CB  HIS A  10      58.216 -29.559 -17.561  1.00 27.85           C
ATOM     71  CG  HIS A  10      57.928 -29.310 -16.106  1.00 34.89           C
ATOM     72  ND1 HIS A  10      57.049 -28.334 -15.669  1.00 32.42           N
ATOM     73  CD2 HIS A  10      58.406 -29.899 -14.982  1.00 29.74           C
ATOM     74  CE1 HIS A  10      57.007 -28.337 -14.353  1.00 34.10           C
ATOM     75  NE2 HIS A  10      57.827 -29.277 -13.898  1.00 43.70           N
TER
HETATM 1756  O0  VA3 A1209      57.724 -31.243 -11.782  1.00 40.98           O
HETATM 1757  O2  VA3 A1209      56.376 -26.899  -9.202  1.00 46.38           O
HETATM 1758  O3  VA3 A1209      57.289 -28.415 -11.321  1.00 46.14           O
HETATM 1759  O4  VA3 A1209      55.519 -29.601  -9.404  1.00 33.41           O
HETATM 1760  O6  VA3 A1209      58.196 -28.929  -8.535  1.00 47.94           O
HETATM 1761  O7  VA3 A1209      60.743 -29.879  -8.014  1.00 46.40           O
HETATM 1762  O8  VA3 A1209      58.558 -31.482  -7.306  1.00 35.72           O
HETATM 1763  O9  VA3 A1209      59.877 -29.349 -12.142  1.00 38.06           O
HETATM 1764  V1  VA3 A1209      58.157 -29.624 -12.199  1.00 35.97           V
HETATM 1765  V2  VA3 A1209      56.859 -28.520  -9.630  1.00 38.22           V
HETATM 1766  V3  VA3 A1209      59.166 -30.397  -8.507  1.00 39.35           V
END
"""

pdb_1p0z = """\
CRYST1   61.613   84.333   97.710 112.83 107.36  93.74 P 1
HETATM10510  CA  FLC B1636      15.483  -5.103  29.493  1.00 19.74           C
HETATM10511  CB  FLC B1636      15.836  -4.887  31.042  1.00 18.61           C
HETATM10512  OB1 FLC B1636      17.552  -3.149  30.737  1.00 19.04           O
HETATM10513  OB2 FLC B1636      16.080  -2.863  32.354  1.00 23.47           O
HETATM10514  CG  FLC B1636      16.671  -6.162  31.548  1.00 19.25           C
HETATM10515  OG1 FLC B1636      16.438  -5.434  33.812  1.00 18.81           O
HETATM10516  OG2 FLC B1636      17.945  -6.983  33.333  1.00 19.63           O
HETATM10517  CAC FLC B1636      14.383  -4.143  28.931  1.00 18.93           C
HETATM10518  CBC FLC B1636      16.559  -3.502  31.390  1.00 18.86           C
HETATM10519  CGC FLC B1636      17.058  -6.182  33.025  1.00 21.51           C
HETATM10520  OA1 FLC B1636      14.571  -2.942  28.895  1.00 20.82           O
HETATM10521  OA2 FLC B1636      13.354  -4.691  28.597  1.00 19.27           O
HETATM10522  OHB FLC B1636      14.652  -4.981  31.791  1.00 19.43           O
HETATM10555  OM1 OMO B1635      13.275  -2.860  33.334  1.00 20.24           O
HETATM10556  OM2 OMO B1635      15.501  -3.221  35.009  1.00 21.51           O
HETATM10557  OR1 OMO B1635      13.807  -5.299  34.335  1.00 18.40           O
HETATM10558 MO   OMO B1635      14.669  -4.078  33.657  1.00 19.97          MO
END
"""

pdb_1j9b = """\
CRYST1   86.613   86.613  116.672  90.00  90.00 120.00 P 61 2 2
ATOM      1  N   ARG A  60      12.825  60.670  57.251  1.00 14.08           N
ATOM      2  CA  ARG A  60      12.882  60.344  58.657  1.00 14.24           C
ATOM      3  C   ARG A  60      12.006  61.275  59.441  1.00 13.56           C
ATOM      4  O   ARG A  60      12.144  62.507  59.325  1.00 14.59           O
ATOM      5  CB  ARG A  60      14.319  60.401  59.143  1.00 16.38           C
ATOM      6  CG  ARG A  60      14.608  59.793  60.471  1.00 22.79           C
ATOM      7  CD  ARG A  60      16.062  59.978  60.837  1.00 24.34           C
ATOM      8  NE  ARG A  60      16.230  60.109  62.280  1.00 24.07           N
ATOM      9  CZ  ARG A  60      17.396  60.385  62.869  1.00 24.52           C
ATOM     10  NH1 ARG A  60      18.454  60.515  62.042  1.00 32.59           N
ATOM     11  NH2 ARG A  60      17.497  60.515  64.194  1.00 29.94           N
ATOM     12  N   ARG A  94      17.945  56.013  57.199  1.00 11.94           N
ATOM     13  CA  ARG A  94      19.224  55.331  57.215  1.00 11.82           C
ATOM     14  C   ARG A  94      19.161  53.934  57.776  1.00 10.27           C
ATOM     15  O   ARG A  94      18.244  53.662  58.565  1.00 13.24           O
ATOM     16  CB  ARG A  94      20.192  56.154  58.077  1.00 15.22           C
ATOM     17  CG  ARG A  94      20.004  56.133  59.575  1.00 14.44           C
ATOM     18  CD  ARG A  94      18.816  56.946  59.962  1.00 16.90           C
ATOM     19  NE  ARG A  94      18.779  57.150  61.400  1.00 17.94           N
ATOM     20  CZ  ARG A  94      17.704  56.954  62.150  1.00 22.74           C
ATOM     21  NH1 ARG A  94      16.512  56.538  61.761  1.00 24.04           N
ATOM     22  NH2 ARG A  94      17.913  57.238  63.458  1.00 23.68           N
ATOM     23  N   ARG A 107      16.012  49.021  56.556  1.00 10.73           N
ATOM     24  CA  ARG A 107      15.175  49.138  57.759  1.00 10.61           C
ATOM     25  C   ARG A 107      14.100  48.086  57.643  1.00 11.92           C
ATOM     26  O   ARG A 107      13.213  48.223  56.795  1.00 13.46           O
ATOM     27  CB  ARG A 107      14.611  50.534  57.884  1.00 12.44           C
ATOM     28  CG  ARG A 107      15.663  51.611  58.021  1.00 12.09           C
ATOM     29  CD  ARG A 107      15.086  52.985  58.319  1.00 13.01           C
ATOM     30  NE  ARG A 107      14.459  53.030  59.625  1.00 13.70           N
ATOM     31  CZ  ARG A 107      15.162  53.210  60.740  1.00 12.75           C
ATOM     32  NH1 ARG A 107      16.475  53.377  60.775  1.00 13.97           N
ATOM     33  NH2 ARG A 107      14.453  53.219  61.852  1.00 16.89           N
TER
HETATM   34  O1  TAS A 402      18.019  51.777  66.001  1.00 14.16           O
HETATM   35  O2  TAS A 402      19.514  53.166  68.148  1.00 21.34           O
HETATM   36  O3  TAS A 402      17.406  54.670  66.715  1.00 41.66           O
HETATM   37 AS   TAS A 402      17.868  53.017  67.324  1.00 24.51          AS
HETATM   38  O1  TAS A 403      14.691  54.944  64.880  1.00 43.10           O
HETATM   39  O2  TAS A 403      15.728  57.776  65.196  1.00 40.02           O
HETATM   40  O3  TAS A 403      14.231  56.980  62.664  1.00 47.75           O
HETATM   41 AS   TAS A 403      14.437  56.707  64.458  1.00 48.03          AS
HETATM   42  O   HOH A1081      12.390  55.832  60.997  1.00 24.49           O
HETATM   43  O   HOH A1222      12.104  58.362  62.485  1.00 41.83           O
HETATM   44  O   HOH A1233      13.630  59.658  63.907  1.00 54.09           O
HETATM   45  O   HOH A1242      14.734  54.659  67.299  1.00 56.63           O
END
"""

NOT_PLACED = ('Alcohol H not placed: the O is bound to Ti, Zr, Hf, V, Mo or '
  'W, taken as alkoxide')

def run(prefix, pdb_str, args=()):
  '''reduce2 on a model string; returns the names of the H of its model, the
  text of the description file and the hierarchy of the model'''
  fn = f'{prefix}_in.pdb'
  txt = f'{prefix}.txt'
  with open(fn, 'w') as f:
    f.write(pdb_str)
  result = run_program(program_class=reduce2.Program, logger=null_out(),
    args=[fn, f'output.filename={prefix}_out.pdb',
          f'output.description_file_name={txt}', '--overwrite'] + list(args))
  with open(txt) as f:
    description = f.read()
  hierarchy = result.model.get_hierarchy()
  names = set()
  for a in hierarchy.atoms():
    if a.element_is_hydrogen():
      names.add(a.name.strip())
  return names, description, hierarchy

def atoms_by_name(hierarchy):
  '''{atom name: atom} of a hierarchy (for models with unique names)'''
  atoms = {}
  for a in hierarchy.atoms():
    atoms[a.name.strip()] = a
  return atoms

def test_1dmr_mo_ser():
  '''Ser 147 on Mo loses HG and is listed, and so with V in place of Mo;
  with Zn it keeps HG. An HG supplied on Mo is kept and listed, with
  approach=optimize and with keep_existing_H=True'''
  names, description, hierarchy = run('tst_reduce2_metal_alkoxide_mo',
    pdb_1dmr)
  assert 'HG' not in names, sorted(names)
  lines = description.splitlines()
  assert NOT_PLACED in lines, description
  assert lines[lines.index(NOT_PLACED) + 1] == ('  HG  SER A 147  (OG  SER A '
    '147 - MO   6MO A 784 1.90 A (geometric))'), description
  pdb_v = pdb_1dmr.replace('MO   6MO A 784', ' V     V A 784').replace(
    '          MO\n', '           V\n')
  assert '6MO' not in pdb_v
  names, description, hierarchy = run('tst_reduce2_metal_alkoxide_v', pdb_v)
  assert 'HG' not in names, sorted(names)
  assert NOT_PLACED in description.splitlines(), description
  pdb_zn = pdb_1dmr.replace('MO   6MO A 784', 'ZN    ZN A 784').replace(
    '          MO\n', '          ZN\n')
  assert '6MO' not in pdb_zn
  names, description, hierarchy = run('tst_reduce2_metal_alkoxide_zn',
    pdb_zn)
  assert 'HG' in names, sorted(names)
  assert NOT_PLACED not in description, description
  with open('tst_reduce2_metal_alkoxide_zn_out.pdb') as f:
    supplied = f.read().replace('ZN    ZN A 784', 'MO   6MO A 784').replace(
      '          ZN\n', '          MO\n')
  assert '6MO A 784' in supplied
  for args in (['approach=optimize'], ['keep_existing_H=True']):
    names, description, hierarchy = run(
      'tst_reduce2_metal_alkoxide_supplied', supplied, args)
    assert 'HG' in names, (args, sorted(names))
    lines = description.splitlines()
    title = [l for l in lines if l.startswith('Supplied alcohol H at metal')]
    assert len(title) == 1, (args, description)
    assert lines[lines.index(title[0]) + 1].startswith('  HG  SER A 147  (OG'
      '  SER A 147 - MO   6MO A 784 1.90 A (geometric))'), (args, description)

def test_femoco_homocitrate():
  '''Homocitrate O7 on Mo1 of FeMo-co (2.35 A in 1QGU, 2.17 A in 1N2C and
  4WES, where O7 is the atom of the homocitrate nearest to the Mo; outside
  the alcohol window) keeps HO7, turned off the Mo, at least 2.0 A from it'''
  for name, pdb_str in (('1qgu', pdb_1qgu), ('1n2c', pdb_1n2c),
                        ('4wes', pdb_4wes)):
    prefix = f'tst_reduce2_metal_alkoxide_hca_{name}'
    names, description, hierarchy = run(prefix, pdb_str)
    assert 'HO7' in names, (name, sorted(names))
    assert NOT_PLACED not in description, (name, description)
    atoms = atoms_by_name(hierarchy)
    d = atoms['HO7'].distance(atoms['MO1'])
    assert d >= 2.0, (name, d)

def test_2d1g_ser_on_v_and_al():
  '''Ser 175 2.24 A from V, outside the alcohol window, keeps HG, at least
  2.0 A from the V, whether the V is an ion or the vanadate of the entry
  (bonded to OG). Inside the window (the vanadate moved to OG 1.95 A) HG
  goes, listed; the AlF4 bond is a link and HG goes, not listed as an
  alkoxide'''
  v_ion = [l for l in pdb_2d1g.splitlines(True) if 'V A 801' in l]
  assert len(v_ion) == 1, v_ion
  for name, metal, kept, listed in (
      ('v_ion', v_ion[0], True, False),
      ('vo4', vo4_2d1g, True, False),
      ('vo4_195', vo4_2d1g_195, False, True),
      ('alf', alf_2d1g, False, False)):
    prefix = f'tst_reduce2_metal_alkoxide_2d1g_{name}'
    names, description, hierarchy = run(prefix,
      pdb_2d1g.replace(v_ion[0], metal))
    assert ('HG' in names) == kept, (name, sorted(names))
    assert (NOT_PLACED in description) == listed, (name, description)
    if kept:
      atoms = atoms_by_name(hierarchy)
      d = atoms['HG'].distance(atoms['V'])
      assert d >= 2.0, (name, d)

def test_rotation_at_bonded_metal():
  '''Citrate OHB (1P0Z), 2.07 A from the Mo of molybdate and outside the
  alcohol window, keeps HOB, turned at least 2.0 A from the Mo. The H of
  arsenite A 403 (1J9B), on O bonded to its own As, rotate: none is within
  1.8 A of an H of another residue'''
  prefix = 'tst_reduce2_metal_alkoxide_1p0z'
  names, description, hierarchy = run(prefix, pdb_1p0z)
  assert 'HOB' in names, sorted(names)
  atoms = atoms_by_name(hierarchy)
  d = atoms['HOB'].distance(atoms['MO'])
  assert d >= 2.0, d
  prefix = 'tst_reduce2_metal_alkoxide_1j9b'
  names, description, hierarchy = run(prefix, pdb_1j9b)
  arsenite = []
  others = []
  for a in hierarchy.atoms():
    if not a.element_is_hydrogen():
      continue
    if a.parent().parent().resseq.strip() == '403':
      arsenite.append(a)
    else:
      others.append(a)
  assert len(arsenite) == 3, [a.name for a in arsenite]
  for h in arsenite:
    d = min(h.distance(o) for o in others)
    assert d >= 1.8, (h.name, d)

def test_1h2f_his_on_vanadate():
  '''Only an O is left to the metal rules: His A 10, its NE2 1.77 A from V1
  of the trivanadate (an automatic link), loses HE2 to the link rule
  (approach=place)'''
  names, description, hierarchy = run('tst_reduce2_metal_alkoxide_1h2f',
    pdb_1h2f, ['approach=place'])
  assert 'HE2' not in names, sorted(names)
  assert '  HIS A 10: HE2 on NE2 (Misc. bond)' in description, description

if __name__ == '__main__':
  test_1dmr_mo_ser()
  test_femoco_homocitrate()
  test_2d1g_ser_on_v_and_al()
  test_rotation_at_bonded_metal()
  test_1h2f_his_on_vanadate()
  print('OK')
