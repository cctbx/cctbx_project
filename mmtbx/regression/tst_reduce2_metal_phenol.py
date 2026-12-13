"""reduce2 placement at phenols bound to metals: an O-H whose O has one heavy
neighbour, a C in a double, triple, aromatic or delocalized bond (phenol,
enol; acids: tst_reduce2_metal_acid.py) or an N that is in such a bond or
bonded to such an atom (hydroxamic acid, N-hydroxy heterocycle), bound to a
metal of PHENOLATE_METAL_ELEMENTS is taken as deprotonated, and reduce2 does
not build its H. On alkali and alkaline-earth metals the H stays, but on Mg a
phenol, enol or N-OH whose O chelates the Mg with a keto, enol, phenol, amide
or ester O (not an acid) or an N 3 or 4 bonds away loses it. Supplied H are
kept with a note. Two O-H of one catechol on one Mg, Mn, Fe, Co, Ni, Cu, Zn or
Cd: the H on the shorter bond goes and the other stays, listed as unresolved
(a monoanion); a supplied H is the one that stays. On other metals both go.
An Fe with a charge of 3+, or with two or more catechols on it, is taken as
Fe(III) and both H go, unless it has a charge of 2+ or is residue FE2; on
such an Fe the H of a catechol O past the window, up to 2.53 A from it,
stays, listed as unresolved.
Models: 8RK1 (FutA with Fe(III), neutron), Tyr 13, 143, 199 and 200 on Fe 401
(1.93-2.19 A); none of the four OH carries D in the neutron model; the same
with Zn or Mg in place of Fe. 4X1D, Tyr 426 and 517 on Yb 701 (2.37 and 2.40
A). 1Y93, acetohydroxamate on Zn 264 (O 2.07 A), the same with Ga, Fe, Co, Ni,
Mn, Cd, Am or Mg in place of Zn, and with Am 2.45 A from O on the Zn-O line.
1GOG (galactose oxidase), Tyr 272 on Cu 700 (1.91 A) and Tyr 495 outside the
window (2.59 A). 4GHG
(homoprotocatechuate 2,3-dioxygenase), the catechol DHY C 403 on Fe(II) C 401
(residue FE2; O3 2.09 A, O4 2.19 A), the same with a charge of 3+ on the Fe
as residue FE and as FE2, with the Fe in altlocs A and B of which one has a
charge of 3+, with an Fe with a charge of 3+ and a Mn as altlocs A and B, as
Mn with a charge of 3+, with Mg and with Ti, with HO3 supplied,
and with O3 and O4 each on its own Fe 2.05 A out on the C-O line. 1L6M
(siderocalin with fragments of ferric enterobactin), DBH A 201 (O3 1.81 A, O6
2.32 A) and DBH A 202 (O3 1.89 A, O6 2.03 A) on Fe A 200, the same without
the O6 of DBH A 201, with DBH A 201 at occupancy 0.3 and 0 and on an Fe of
its own, and with the Fe as residue FE2 and with a charge of 2+; with DBH A
201 moved until its O6 is 2.26, 2.50 and 2.56 A from the Fe or its O3 2.30 A
(both O past the window, DBH A 202 in two conformers), in conformer A with
DBH A 202 in A and B, alone on the Fe with a charge of 3+, without its O3,
and on an Fe and a Zn in altlocs A and B. 5OD5 (CeuE with a synthetic
bis-catechol), the two catechols of 95B C 404 on Fe C 401 (1.97-2.07 A). 3O6R
(a chlorocatechol dioxygenase), pyrogallol PYG A 258 on Fe A 300 through O1
(1.99 A) and O2 (1.87 A). 2TRT (TetR),
tetracycline TAC A 222 chelating Mg 223 through O12 (enol, 1.84 A) and O11
(2.04 A), and the same with the Mg 2.0 A from O12 on the C12-O12 line, out of
reach of O11, with the Mg 2.05 A from O12 and the alcohol O1C, with the
Mg 2.05 A from O3 and the amide O21, with the Mg in altloc A and O11 in
altloc B, and with O11 at occupancy 0. Salicylate (SAL) with a Mg 2.05 A from
O2 and O1', the same as salicylic acid (SAX, restraints below) with HOX
supplied, and as methyl salicylate (MSX, the same restraints with a methyl on
O2'). In ideal coordinates with a Mg 2.05 A from two atoms: magnolol
(MLO) OAC and OAD, 5 bonds apart; quinolin-8-ol (HQY) OAA and NAH;
pyridin-2-ol (T5Y) O and N, 2 bonds apart.
"""
from libtbx.utils import null_out
from scitbx import matrix
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2

pdb_8rk1 = """\
CRYST1   39.542   78.316   47.893  90.00  97.36  90.00 P 1 21 1
ATOM    192  N   TYR A  13      23.356  -5.119  10.678  1.00 23.60           N
ATOM    193  CA  TYR A  13      22.877  -6.489  10.653  1.00 24.12           C
ATOM    194  C   TYR A  13      23.957  -7.423  10.098  1.00 27.53           C
ATOM    195  O   TYR A  13      23.844  -8.639  10.219  1.00 27.32           O
ATOM    196  CB  TYR A  13      21.596  -6.472   9.819  1.00 24.29           C
ATOM    197  CG  TYR A  13      20.430  -5.752  10.490  1.00 23.50           C
ATOM    198  CD1 TYR A  13      19.912  -6.221  11.699  1.00 23.00           C
ATOM    199  CD2 TYR A  13      19.855  -4.604   9.940  1.00 23.36           C
ATOM    200  CE1 TYR A  13      18.859  -5.581  12.336  1.00 21.91           C
ATOM    201  CE2 TYR A  13      18.802  -3.955  10.570  1.00 22.19           C
ATOM    202  CZ  TYR A  13      18.300  -4.454  11.762  1.00 21.50           C
ATOM    203  OH  TYR A  13      17.260  -3.814  12.362  1.00 21.87           O
ATOM   2580  N   TYR A 143      12.797   1.748  18.814  1.00 11.27           N
ATOM   2581  CA  TYR A 143      11.665   0.989  18.311  1.00 10.99           C
ATOM   2582  C   TYR A 143      10.446   1.285  19.180  1.00 10.74           C
ATOM   2583  O   TYR A 143       9.385   1.628  18.656  1.00 10.13           O
ATOM   2584  CB  TYR A 143      12.033  -0.499  18.356  1.00 11.05           C
ATOM   2585  CG  TYR A 143      13.160  -0.940  17.432  1.00 11.60           C
ATOM   2586  CD1 TYR A 143      13.594  -0.141  16.381  1.00 12.31           C
ATOM   2587  CD2 TYR A 143      13.808  -2.149  17.640  1.00 11.76           C
ATOM   2588  CE1 TYR A 143      14.622  -0.541  15.544  1.00 12.92           C
ATOM   2589  CE2 TYR A 143      14.845  -2.560  16.825  1.00 12.35           C
ATOM   2590  CZ  TYR A 143      15.251  -1.757  15.770  1.00 13.22           C
ATOM   2591  OH  TYR A 143      16.257  -2.180  14.951  1.00 13.34           O
ATOM   3536  N   TYR A 199      10.911  -8.879  11.791  1.00 12.96           N
ATOM   3537  CA  TYR A 199      12.039  -9.496  11.099  1.00 12.89           C
ATOM   3538  C   TYR A 199      12.918 -10.344  12.022  1.00 13.25           C
ATOM   3539  O   TYR A 199      13.518 -11.304  11.559  1.00 13.55           O
ATOM   3540  CB  TYR A 199      12.891  -8.477  10.337  1.00 12.84           C
ATOM   3541  CG  TYR A 199      13.479  -7.323  11.136  1.00 12.22           C
ATOM   3542  CD1 TYR A 199      14.685  -7.425  11.815  1.00 11.95           C
ATOM   3543  CD2 TYR A 199      12.811  -6.111  11.197  1.00 12.18           C
ATOM   3544  CE1 TYR A 199      15.192  -6.360  12.547  1.00 12.10           C
ATOM   3545  CE2 TYR A 199      13.296  -5.041  11.934  1.00 12.09           C
ATOM   3546  CZ  TYR A 199      14.492  -5.163  12.613  1.00 11.96           C
ATOM   3547  OH  TYR A 199      14.950  -4.091  13.318  1.00 12.22           O
ATOM   3557  N   TYR A 200      12.963 -10.037  13.324  1.00 13.46           N
ATOM   3558  CA  TYR A 200      13.689 -10.854  14.287  1.00 13.76           C
ATOM   3559  C   TYR A 200      13.044 -12.231  14.447  1.00 13.89           C
ATOM   3560  O   TYR A 200      13.746 -13.219  14.659  1.00 14.04           O
ATOM   3561  CB  TYR A 200      13.747 -10.185  15.663  1.00 14.03           C
ATOM   3562  CG  TYR A 200      14.561  -8.897  15.694  1.00 14.59           C
ATOM   3563  CD1 TYR A 200      15.905  -8.901  15.323  1.00 14.30           C
ATOM   3564  CD2 TYR A 200      13.999  -7.688  16.101  1.00 14.41           C
ATOM   3565  CE1 TYR A 200      16.661  -7.741  15.335  1.00 14.21           C
ATOM   3566  CE2 TYR A 200      14.757  -6.532  16.146  1.00 14.12           C
ATOM   3567  CZ  TYR A 200      16.083  -6.558  15.757  1.00 14.09           C
ATOM   3568  OH  TYR A 200      16.825  -5.413  15.775  1.00 14.13           O
HETATM 5556 FE    FE A 401      16.613  -4.028  14.445  1.00 11.87          FE
END
"""

pdb_4x1d = """\
CRYST1  156.502  136.863  107.843  90.00  90.41  90.00 C 1 2 1
ATOM   3166  N   TYR A 426     -55.552 -31.359 110.039  1.00 67.28           N
ATOM   3167  CA  TYR A 426     -56.245 -30.745 108.890  1.00 64.66           C
ATOM   3168  C   TYR A 426     -56.964 -31.817 108.022  1.00 62.14           C
ATOM   3169  O   TYR A 426     -56.929 -33.011 108.339  1.00 59.75           O
ATOM   3170  CB  TYR A 426     -55.307 -29.789 108.076  1.00 67.78           C
ATOM   3171  CG  TYR A 426     -54.161 -30.438 107.295  1.00 71.45           C
ATOM   3172  CD1 TYR A 426     -54.415 -31.137 106.136  1.00 73.02           C
ATOM   3173  CD2 TYR A 426     -52.825 -30.327 107.706  1.00 72.96           C
ATOM   3174  CE1 TYR A 426     -53.404 -31.743 105.420  1.00 74.39           C
ATOM   3175  CE2 TYR A 426     -51.797 -30.929 106.985  1.00 70.57           C
ATOM   3176  CZ  TYR A 426     -52.100 -31.646 105.834  1.00 73.64           C
ATOM   3177  OH  TYR A 426     -51.166 -32.304 105.047  1.00 62.65           O
ATOM   3862  N   TYR A 517     -50.433 -27.097  97.158  1.00 49.74           N
ATOM   3863  CA  TYR A 517     -51.879 -27.263  97.296  1.00 47.71           C
ATOM   3864  C   TYR A 517     -52.563 -26.381  96.267  1.00 43.89           C
ATOM   3865  O   TYR A 517     -53.418 -26.841  95.511  1.00 44.24           O
ATOM   3866  CB  TYR A 517     -52.408 -26.858  98.659  1.00 47.66           C
ATOM   3867  CG  TYR A 517     -51.804 -27.462  99.891  1.00 45.06           C
ATOM   3868  CD1 TYR A 517     -52.279 -28.677 100.418  1.00 44.74           C
ATOM   3869  CD2 TYR A 517     -50.830 -26.764 100.592  1.00 43.23           C
ATOM   3870  CE1 TYR A 517     -51.761 -29.194 101.598  1.00 43.94           C
ATOM   3871  CE2 TYR A 517     -50.300 -27.264 101.749  1.00 44.30           C
ATOM   3872  CZ  TYR A 517     -50.766 -28.469 102.257  1.00 48.05           C
ATOM   3873  OH  TYR A 517     -50.203 -28.910 103.436  1.00 56.79           O
HETATM10223 YB    YB A 701     -49.426 -31.118 103.955  1.00 49.88          YB
END
"""

pdb_1y93 = """\
CRYST1   50.913   59.552   53.497  90.00 115.14  90.00 C 1 2 1
HETATM 2416 ZN    ZN A 264       4.199  -1.587   4.821  1.00  6.40          ZN
HETATM 2421  N   HAE A 301       1.361  -2.059   5.185  1.00  8.42           N
HETATM 2422  O   HAE A 301       2.508  -1.997   5.938  1.00 11.90           O
HETATM 2423  C1  HAE A 301       0.171  -1.388   3.191  1.00 14.58           C
HETATM 2424  C2  HAE A 301       1.448  -1.511   3.991  1.00 12.17           C
HETATM 2425  O2  HAE A 301       2.529  -1.084   3.591  1.00 12.21           O
END
"""

pdb_1gog = """\
CRYST1   98.000   89.400   86.700  90.00 117.80  90.00 C 1 2 1
ATOM   2040  N   TYR A 272      20.451  14.716  32.308  1.00 13.05           N
ATOM   2041  CA  TYR A 272      19.682  13.577  32.758  1.00  9.35           C
ATOM   2042  C   TYR A 272      18.416  13.935  33.513  1.00  9.66           C
ATOM   2043  O   TYR A 272      17.843  13.060  34.151  1.00  9.24           O
ATOM   2044  CB  TYR A 272      20.392  12.498  33.598  1.00  6.95           C
ATOM   2045  CG  TYR A 272      21.347  11.602  32.873  1.00  5.03           C
ATOM   2046  CD1 TYR A 272      21.886  11.959  31.645  1.00  5.79           C
ATOM   2047  CD2 TYR A 272      21.790  10.411  33.536  1.00  5.00           C
ATOM   2048  CE1 TYR A 272      22.834  11.122  31.007  1.00 10.45           C
ATOM   2049  CE2 TYR A 272      22.646   9.513  32.892  1.00  9.00           C
ATOM   2050  CZ  TYR A 272      23.150   9.916  31.653  1.00 12.48           C
ATOM   2051  OH  TYR A 272      24.070   9.154  31.001  1.00 18.36           O
ATOM   3740  N   TYR A 495      21.472  -0.381  28.485  1.00  7.57           N
ATOM   3741  CA  TYR A 495      21.636   1.088  28.571  1.00  6.14           C
ATOM   3742  C   TYR A 495      21.849   1.831  27.280  1.00 10.12           C
ATOM   3743  O   TYR A 495      22.677   1.452  26.401  1.00 11.74           O
ATOM   3744  CB  TYR A 495      22.889   1.126  29.499  1.00 11.52           C
ATOM   3745  CG  TYR A 495      23.141   2.547  29.943  1.00 12.18           C
ATOM   3746  CD1 TYR A 495      22.185   3.078  30.827  1.00 17.63           C
ATOM   3747  CD2 TYR A 495      24.262   3.253  29.592  1.00 17.64           C
ATOM   3748  CE1 TYR A 495      22.250   4.366  31.315  1.00 13.47           C
ATOM   3749  CE2 TYR A 495      24.415   4.564  30.157  1.00 13.37           C
ATOM   3750  CZ  TYR A 495      23.415   5.070  30.982  1.00 18.91           C
ATOM   3751  OH  TYR A 495      23.616   6.326  31.488  1.00 25.81           O
ATOM   3752  N   HIS A 496      21.111   2.991  27.145  1.00  6.16           N
ATOM   3753  CA  HIS A 496      21.157   3.820  25.988  1.00  5.63           C
ATOM   3754  C   HIS A 496      20.320   3.297  24.796  1.00 10.66           C
ATOM   3755  O   HIS A 496      20.633   3.688  23.674  1.00  9.56           O
ATOM   3756  CB  HIS A 496      22.604   4.093  25.443  1.00 11.92           C
ATOM   3757  CG  HIS A 496      23.244   5.121  26.346  1.00 13.92           C
ATOM   3758  ND1 HIS A 496      24.595   5.340  26.260  1.00 16.84           N
ATOM   3759  CD2 HIS A 496      22.747   5.933  27.339  1.00 15.56           C
ATOM   3760  CE1 HIS A 496      24.965   6.276  27.127  1.00 13.37           C
ATOM   3761  NE2 HIS A 496      23.852   6.618  27.748  1.00 12.00           N
ATOM   4384  N   HIS A 581      17.371   7.295  27.543  1.00 10.00           N
ATOM   4385  CA  HIS A 581      17.596   6.832  28.914  1.00  5.36           C
ATOM   4386  C   HIS A 581      16.416   6.391  29.735  1.00 10.55           C
ATOM   4387  O   HIS A 581      16.316   6.704  30.950  1.00  7.29           O
ATOM   4388  CB  HIS A 581      18.173   8.095  29.718  1.00  7.86           C
ATOM   4389  CG  HIS A 581      19.583   8.358  29.225  1.00 12.63           C
ATOM   4390  ND1 HIS A 581      19.948   8.950  28.033  1.00 10.63           N
ATOM   4391  CD2 HIS A 581      20.731   8.053  29.859  1.00  5.00           C
ATOM   4392  CE1 HIS A 581      21.256   8.971  27.929  1.00  5.00           C
ATOM   4393  NE2 HIS A 581      21.690   8.555  29.025  1.00  9.77           N
TER
HETATM 4831 CU    CU A 700      23.768   7.991  29.515  1.00 24.89          CU
END
"""

pdb_4ghg = """\
CRYST1  110.540  150.785   96.276  90.00  90.00  90.00 P 21 21 2
HETATM11957 FE   FE2 C 401       1.070  34.215  36.491  1.00 14.63          FE
HETATM11977  C1  DHY C 403       4.488  38.223  36.945  1.00 18.00           C
HETATM11978  C2  DHY C 403       3.088  37.921  36.877  1.00 17.93           C
HETATM11979  C3  DHY C 403       2.681  36.595  36.606  1.00 15.99           C
HETATM11980  C4  DHY C 403       3.687  35.567  36.480  1.00 16.25           C
HETATM11981  C5  DHY C 403       5.054  35.844  36.747  1.00 16.16           C
HETATM11982  C6  DHY C 403       5.481  37.203  36.895  1.00 17.80           C
HETATM11983  C7  DHY C 403       4.874  39.677  37.073  1.00 18.88           C
HETATM11984  C8  DHY C 403       4.067  40.478  36.001  1.00 15.34           C
HETATM11985  O1  DHY C 403       4.539  40.690  34.893  1.00 20.28           O
HETATM11986  O2  DHY C 403       3.054  40.907  36.294  1.00 14.78           O
HETATM11987  O3  DHY C 403       1.373  36.284  36.430  1.00 13.98           O
HETATM11988  O4  DHY C 403       3.237  34.289  36.212  1.00 16.24           O
END
"""

pdb_1l6m = """\
CRYST1  115.078  115.078  115.221  90.00  90.00  90.00 P 41 21 2
HETATM 4137 FE    FE A 200      28.127  77.110  63.045  1.00 53.13          FE
HETATM 4143  O17 DBH A 201      31.109  76.408  66.218  1.00 74.11           O
HETATM 4144  C21 DBH A 201      32.003  75.620  65.591  1.00 74.67           C
HETATM 4145  O9  DBH A 201      33.018  75.248  66.196  1.00 74.46           O
HETATM 4146  C18 DBH A 201      31.645  75.192  64.143  1.00 74.95           C
HETATM 4147  C15 DBH A 201      32.482  74.204  63.433  1.00 74.42           C
HETATM 4148  C12 DBH A 201      32.196  73.770  62.137  1.00 74.71           C
HETATM 4149  C3  DBH A 201      30.514  75.689  63.415  1.00 75.57           C
HETATM 4150  O3  DBH A 201      29.637  76.589  63.888  1.00 76.35           O
HETATM 4151  C6  DBH A 201      30.233  75.212  62.049  1.00 74.93           C
HETATM 4152  C9  DBH A 201      31.081  74.254  61.424  1.00 74.59           C
HETATM 4153  O6  DBH A 201      29.139  75.742  61.461  1.00 75.26           O
HETATM 4154  O17 DBH A 202      25.315  74.034  64.276  1.00 89.03           O
HETATM 4155  C21 DBH A 202      24.686  74.666  65.333  1.00 87.35           C
HETATM 4156  O9  DBH A 202      23.860  74.062  66.035  1.00 88.26           O
HETATM 4157  C18 DBH A 202      25.111  76.126  65.569  1.00 86.19           C
HETATM 4158  C15 DBH A 202      24.605  76.919  66.723  1.00 85.79           C
HETATM 4159  C12 DBH A 202      24.978  78.233  66.949  1.00 85.33           C
HETATM 4160  C3  DBH A 202      26.012  76.771  64.713  1.00 85.56           C
HETATM 4161  O3  DBH A 202      26.573  76.203  63.620  1.00 84.59           O
HETATM 4162  C6  DBH A 202      26.390  78.138  64.963  1.00 85.30           C
HETATM 4163  C9  DBH A 202      25.877  78.865  66.081  1.00 85.32           C
HETATM 4164  O6  DBH A 202      27.253  78.625  64.077  1.00 85.71           O
END
"""

pdb_5od5 = """\
CRYST1   56.692   62.759   68.195  87.38  76.90  79.27 P 1
HETATM 6837 FE    FE C 401      32.286  31.893   6.980  1.00 28.70          FE
HETATM 6840  N   95B C 404      29.872  31.909  10.886  1.00 32.46           N
HETATM 6841  CA  95B C 404      30.072  31.461  12.270  1.00 36.86           C
HETATM 6842  C   95B C 404      31.247  32.205  12.925  1.00 43.59           C
HETATM 6843  CB  95B C 404      30.369  29.961  12.282  1.00 34.73           C
HETATM 6844  OXT 95B C 404      32.206  32.518  12.159  1.00 43.44           O
HETATM 6845  CAI 95B C 404      34.681  27.814   4.856  1.00 32.96           C
HETATM 6846  CAJ 95B C 404      27.107  32.244   6.937  1.00 30.46           C
HETATM 6847  CAK 95B C 404      34.323  29.149   4.629  1.00 32.40           C
HETATM 6848  CAL 95B C 404      28.202  32.094   6.101  1.00 26.71           C
HETATM 6849  CAM 95B C 404      34.409  27.209   6.052  1.00 31.03           C
HETATM 6850  CAN 95B C 404      27.288  32.328   8.282  1.00 35.42           C
HETATM 6851  CAO 95B C 404      31.722  28.012  11.400  1.00 36.57           C
HETATM 6852  CAP 95B C 404      31.517  29.524  11.386  1.00 30.77           C
HETATM 6853  CAQ 95B C 404      32.955  27.517  10.759  1.00 32.31           C
HETATM 6854  CAV 95B C 404      33.468  27.213   8.375  1.00 32.34           C
HETATM 6855  CAW 95B C 404      28.685  32.187  10.358  1.00 31.79           C
HETATM 6856  CAX 95B C 404      33.718  29.877   5.632  1.00 34.46           C
HETATM 6857  CAY 95B C 404      29.443  31.948   6.646  1.00 27.15           C
HETATM 6858  CAZ 95B C 404      33.419  29.255   6.841  1.00 26.71           C
HETATM 6859  CBA 95B C 404      29.627  32.026   8.016  1.00 26.20           C
HETATM 6860  CBB 95B C 404      33.740  27.892   7.076  1.00 30.05           C
HETATM 6861  CBC 95B C 404      28.565  32.261   8.864  1.00 29.35           C
HETATM 6862  NAS 95B C 404      33.095  27.991   9.388  1.00 31.04           N
HETATM 6863  OAB 95B C 404      33.566  25.971   8.505  1.00 34.38           O
HETATM 6864  OAC 95B C 404      27.670  32.207  11.041  1.00 36.28           O
HETATM 6865  OAE 95B C 404      33.413  31.211   5.499  1.00 34.25           O
HETATM 6866  OAF 95B C 404      30.603  31.709   5.970  1.00 27.16           O
HETATM 6867  OAG 95B C 404      32.743  30.009   7.718  1.00 24.79           O
HETATM 6868  OAH 95B C 404      30.917  31.999   8.393  1.00 28.59           O
END
"""

pdb_3o6r = """\
CRYST1   89.650   89.650  312.310  90.00  90.00 120.00 P 63 2 2
HETATM 4042 FE    FE A 300      22.884  59.186 300.360  1.00 53.06          FE
HETATM 4117  C1  PYG A 258      24.177  59.862 298.087  1.00 58.46           C
HETATM 4118  C2  PYG A 258      24.657  58.546 298.534  1.00 56.55           C
HETATM 4119  C3  PYG A 258      25.819  57.997 297.793  1.00 56.44           C
HETATM 4120  C4  PYG A 258      26.367  58.716 296.737  1.00 54.92           C
HETATM 4121  C5  PYG A 258      25.851  59.949 296.359  1.00 52.70           C
HETATM 4122  C6  PYG A 258      24.767  60.526 297.011  1.00 53.71           C
HETATM 4123  O1  PYG A 258      23.098  60.369 298.768  1.00 64.69           O
HETATM 4124  O2  PYG A 258      24.030  57.923 299.602  1.00 54.58           O
HETATM 4125  O3  PYG A 258      26.352  56.795 298.166  1.00 60.18           O
END
"""

pdb_2trt = """\
CRYST1   68.320   68.320  181.140  90.00  90.00  90.00 I 41 2 2
HETATM 1575  C1  TAC A 222      19.610  34.121  34.372  1.00 21.46           C
HETATM 1576  O1  TAC A 222      19.077  34.444  33.289  1.00 32.56           O
HETATM 1577  C2  TAC A 222      19.130  33.015  35.144  1.00 21.88           C
HETATM 1578  C21 TAC A 222      18.027  32.231  34.740  1.00 25.06           C
HETATM 1579  O21 TAC A 222      17.794  31.108  35.280  1.00 24.36           O
HETATM 1580  N21 TAC A 222      17.216  32.601  33.694  1.00 23.56           N
HETATM 1581  C3  TAC A 222      19.912  32.601  36.224  1.00 12.47           C
HETATM 1582  O3  TAC A 222      19.877  31.291  36.646  1.00 12.11           O
HETATM 1583  C4  TAC A 222      21.048  33.404  36.693  1.00 11.23           C
HETATM 1584  N4  TAC A 222      21.918  32.680  37.671  1.00 11.36           N
HETATM 1585  C42 TAC A 222      22.763  33.612  38.526  1.00 15.98           C
HETATM 1586  C43 TAC A 222      22.893  31.871  36.835  1.00 16.80           C
HETATM 1587  C41 TAC A 222      21.414  34.733  36.060  1.00 20.74           C
HETATM 1588  C5  TAC A 222      20.421  35.869  36.469  1.00 19.36           C
HETATM 1589  C51 TAC A 222      20.828  37.175  35.810  1.00 19.94           C
HETATM 1590  C6  TAC A 222      19.916  38.382  36.010  1.00 24.33           C
HETATM 1591  C62 TAC A 222      19.582  38.717  37.446  1.00 26.90           C
HETATM 1592  O6  TAC A 222      18.691  38.027  35.339  1.00 26.90           O
HETATM 1593  C61 TAC A 222      20.509  39.630  35.336  1.00 24.48           C
HETATM 1594  C7  TAC A 222      20.100  40.902  35.733  1.00 26.58           C
HETATM 1595  C8  TAC A 222      20.616  42.046  35.111  1.00 22.73           C
HETATM 1596  C9  TAC A 222      21.486  41.935  34.067  1.00 22.35           C
HETATM 1597  C10 TAC A 222      21.857  40.673  33.595  1.00 24.13           C
HETATM 1598  O10 TAC A 222      22.754  40.616  32.456  1.00 24.63           O
HETATM 1599  C1A TAC A 222      21.375  39.499  34.229  1.00 25.19           C
HETATM 1600  C11 TAC A 222      21.652  38.216  33.698  1.00 22.65           C
HETATM 1601  O11 TAC A 222      22.346  38.119  32.669  1.00 14.21           O
HETATM 1602  C1B TAC A 222      21.298  37.050  34.359  1.00 21.90           C
HETATM 1603  C12 TAC A 222      21.585  35.785  33.864  1.00 18.86           C
HETATM 1604  O12 TAC A 222      22.289  35.615  32.654  1.00 16.76           O
HETATM 1605  C1C TAC A 222      21.097  34.507  34.537  1.00 21.00           C
HETATM 1606  O1C TAC A 222      21.893  33.427  34.044  1.00 20.37           O
HETATM 1574 MG    MG A 223      23.342  36.691  31.599  1.00 39.33          MG
END
"""

pdb_sal = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C1' SAL A   1      10.160   9.880  11.642  1.00 20.00           C
HETATM    2  O1' SAL A   1       8.990   9.836  12.140  1.00 20.00           O
HETATM    3  O2' SAL A   1      11.208   9.889  12.292  1.00 20.00           O
HETATM    4  C1  SAL A   1      10.224   9.923  10.137  1.00 20.00           C
HETATM    5  C2  SAL A   1       9.036   9.908   9.379  1.00 20.00           C
HETATM    6  C3  SAL A   1       9.109   9.950   7.982  1.00 20.00           C
HETATM    7  C4  SAL A   1      10.339  10.004   7.351  1.00 20.00           C
HETATM    8  C5  SAL A   1      11.520  10.020   8.091  1.00 20.00           C
HETATM    9  C6  SAL A   1      11.447   9.979   9.473  1.00 20.00           C
HETATM   10  O2  SAL A   1       7.846   9.855   9.973  1.00 20.00           O
HETATM   20 MG    MG A   2       6.965   9.846  11.824  1.00 20.00          MG
END
"""

pdb_mlo = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  CAA MLO A   1      20.661  16.989  16.046  1.00 20.00           C
HETATM    2  CAB MLO A   1      11.283  18.424  14.020  1.00 20.00           C
HETATM    3  OAD MLO A   1      14.695  12.538  16.594  1.00 20.00           O
HETATM    4  CAE MLO A   1      19.355  16.814  16.204  1.00 20.00           C
HETATM    5  CAF MLO A   1      11.000  17.392  14.806  1.00 20.00           C
HETATM    6  CAG MLO A   1      17.566  13.656  13.700  1.00 20.00           C
HETATM    7  CAH MLO A   1      12.399  13.202  16.399  1.00 20.00           C
HETATM    8  CAI MLO A   1      18.232  14.817  14.057  1.00 20.00           C
HETATM    9  CAJ MLO A   1      11.454  14.053  15.840  1.00 20.00           C
HETATM   10  CAK MLO A   1      16.254  15.630  15.106  1.00 20.00           C
HETATM   11  CAL MLO A   1      13.175  15.154  14.615  1.00 20.00           C
HETATM   12  CAM MLO A   1      18.322  17.087  15.152  1.00 20.00           C
HETATM   13  CAN MLO A   1      10.813  15.982  14.331  1.00 20.00           C
HETATM   14  CAO MLO A   1      16.232  13.474  14.053  1.00 20.00           C
HETATM   15  CAP MLO A   1      13.741  13.324  16.059  1.00 20.00           C
HETATM   16  CAQ MLO A   1      17.585  15.829  14.759  1.00 20.00           C
HETATM   17  CAR MLO A   1      11.825  15.043  14.941  1.00 20.00           C
HETATM   18  CAS MLO A   1      15.563  14.467  14.775  1.00 20.00           C
HETATM   19  CAT MLO A   1      14.140  14.308  15.146  1.00 20.00           C
HETATM   20  OAC MLO A   1      15.537  12.374  13.705  1.00 20.00           O
HETATM   21 MG    MG A   2      15.176  11.070  15.246  1.00 20.00          MG
END
"""

pdb_hqy = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  OAA HQY A   1      16.791  16.969  14.836  1.00 20.00           O
HETATM    2  CAD HQY A   1      12.351  14.880  14.970  1.00 20.00           C
HETATM    3  CAE HQY A   1      12.886  16.183  14.899  1.00 20.00           C
HETATM    4  CAF HQY A   1      13.204  13.813  15.018  1.00 20.00           C
HETATM    5  CAG HQY A   1      16.895  13.330  15.017  1.00 20.00           C
HETATM    6  NAH HQY A   1      14.170  16.427  14.878  1.00 20.00           N
HETATM    7  CAI HQY A   1      15.564  13.005  15.042  1.00 20.00           C
HETATM    8  CAJ HQY A   1      16.411  15.687  14.902  1.00 20.00           C
HETATM    9  CAK HQY A   1      17.330  14.669  14.947  1.00 20.00           C
HETATM   10  CAL HQY A   1      14.599  14.036  14.996  1.00 20.00           C
HETATM   11  CAM HQY A   1      15.021  15.381  14.925  1.00 20.00           C
HETATM   12 MG    MG A   2      15.165  18.216  14.782  1.00 20.00          MG
END
"""

pdb_t5y = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C4  T5Y A   1      29.090 -11.565  19.133  1.00 20.00           C
HETATM    2  N   T5Y A   1      27.974 -12.293  18.824  1.00 20.00           N
HETATM    3  C   T5Y A   1      26.883 -11.588  18.401  1.00 20.00           C
HETATM    4  O   T5Y A   1      25.766 -12.292  18.079  1.00 20.00           O
HETATM    5  C1  T5Y A   1      26.830 -10.185  18.273  1.00 20.00           C
HETATM    6  C2  T5Y A   1      27.988  -9.481  18.586  1.00 20.00           C
HETATM    7  C3  T5Y A   1      29.133 -10.173  19.017  1.00 20.00           C
HETATM    8 MG    MG A   2      26.825 -13.973  18.581  1.00 20.00          MG
END
"""

cif_sax = '''\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 SAX  SAX  'salicylic acid'  ligand  16  10  .

data_comp_SAX
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.charge
_chem_comp_atom.x
_chem_comp_atom.y
_chem_comp_atom.z
 SAX  C1'  C  C      0   0.1598  -0.1204   1.6417
 SAX  O1'  O  O      0  -1.0099  -0.1640   2.1402
 SAX  O2'  O  OH1    0   1.2080  -0.1111   2.2923
 SAX  C1   C  CR6    0   0.2240  -0.0768   0.1369
 SAX  C2   C  CR6    0  -0.9637  -0.0918  -0.6213
 SAX  C3   C  CR16   0  -0.8907  -0.0504  -2.0175
 SAX  C4   C  CR16   0   0.3395   0.0041  -2.6487
 SAX  C5   C  CR16   0   1.5197   0.0197  -1.9093
 SAX  C6   C  CR16   0   1.4469  -0.0212  -0.5268
 SAX  O2   O  OH1    0  -2.1538  -0.1447  -0.0268
 SAX  H3   H  HCR6   0  -1.8054  -0.0622  -2.5980
 SAX  H4   H  HCR6   0   0.3782   0.0345  -3.7306
 SAX  H5   H  HCR6   0   2.4788   0.0641  -2.4082
 SAX  H6   H  HCR6   0   2.3547  -0.0096   0.0632
 SAX  HO2  H  HOH1   0  -1.9184  -0.1620   0.9706
 SAX  HOX  H  HOH1   0   2.0500  -0.1000   1.7900
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
_chem_comp_bond.value_dist_neutron
 SAX  C1'  O1'  double    1.234  0.020  1.234
 SAX  C1'  O2'  single    1.310  0.020  1.310
 SAX  C1'  C1   single    1.507  0.020  1.507
 SAX  C1   C2   aromatic  1.409  0.020  1.409
 SAX  C1   C6   aromatic  1.392  0.020  1.392
 SAX  C2   C3   aromatic  1.399  0.020  1.399
 SAX  C2   O2   single    1.331  0.020  1.331
 SAX  C3   C4   aromatic  1.384  0.020  1.384
 SAX  C3   H3   single    0.930  0.020  1.080
 SAX  C4   C5   aromatic  1.393  0.020  1.393
 SAX  C4   H4   single    0.930  0.020  1.080
 SAX  C5   C6   aromatic  1.385  0.020  1.385
 SAX  C5   H5   single    0.930  0.020  1.080
 SAX  C6   H6   single    0.930  0.020  1.080
 SAX  O2   HO2  single    0.850  0.020  0.980
 SAX  O2'  HOX  single    0.850  0.020  0.980
loop_
_chem_comp_angle.comp_id
_chem_comp_angle.atom_id_1
_chem_comp_angle.atom_id_2
_chem_comp_angle.atom_id_3
_chem_comp_angle.value_angle
_chem_comp_angle.value_angle_esd
 SAX  C1   C1'  O2'  119.36  3.000
 SAX  C1   C1'  O1'  115.56  3.000
 SAX  O2'  C1'  O1'  125.08  3.000
 SAX  C6   C1   C2   118.96  3.000
 SAX  C6   C1   C1'  120.96  3.000
 SAX  C2   C1   C1'  120.08  3.000
 SAX  O2   C2   C3   119.58  3.000
 SAX  O2   C2   C1   120.90  3.000
 SAX  C3   C2   C1   119.52  3.000
 SAX  H3   C3   C4   120.44  3.000
 SAX  H3   C3   C2   119.37  3.000
 SAX  C4   C3   C2   120.19  3.000
 SAX  H4   C4   C5   119.99  3.000
 SAX  H4   C4   C3   119.24  3.000
 SAX  C5   C4   C3   120.77  3.000
 SAX  H5   C5   C6   120.53  3.000
 SAX  H5   C5   C4   120.45  3.000
 SAX  C6   C5   C4   119.02  3.000
 SAX  H6   C6   C5   119.97  3.000
 SAX  H6   C6   C1   118.49  3.000
 SAX  C5   C6   C1   121.54  3.000
 SAX  HO2  O2   C2   103.29  3.000
 SAX  HOX  O2'  C1'  109.50  3.000
loop_
_chem_comp_tor.comp_id
_chem_comp_tor.id
_chem_comp_tor.atom_id_1
_chem_comp_tor.atom_id_2
_chem_comp_tor.atom_id_3
_chem_comp_tor.atom_id_4
_chem_comp_tor.value_angle
_chem_comp_tor.value_angle_esd
_chem_comp_tor.period
 SAX  Var_01  HO2  O2   C2   C1     0.20  30.0  2
 SAX  Var_02  HOX  O2'  C1'  C1   180.00  30.0  2
loop_
_chem_comp_plane_atom.comp_id
_chem_comp_plane_atom.plane_id
_chem_comp_plane_atom.atom_id
_chem_comp_plane_atom.dist_esd
 SAX  plan-1  C1'  0.020
 SAX  plan-1  C1   0.020
 SAX  plan-1  C2   0.020
 SAX  plan-1  C3   0.020
 SAX  plan-1  C4   0.020
 SAX  plan-1  C5   0.020
 SAX  plan-1  C6   0.020
 SAX  plan-1  O2   0.020
 SAX  plan-1  H3   0.020
 SAX  plan-1  H4   0.020
 SAX  plan-1  H5   0.020
 SAX  plan-1  H6   0.020
 SAX  plan-2  C1'  0.020
 SAX  plan-2  O1'  0.020
 SAX  plan-2  O2'  0.020
 SAX  plan-2  C1   0.020
'''

def methyl_salicylate_cif():
  '''cif_sax with a methyl CM on O2' in place of the acid H: the restraints
  of methyl salicylate (MSX)'''
  result = cif_sax.replace('SAX', 'MSX')
  for old, new in (
      ("'salicylic acid'  ligand  16  10",
       "'methyl salicylate'  ligand  19  11"),
      (" MSX  O2'  O  OH1    0", " MSX  O2'  O  O2     0"),
      (" MSX  HOX  H  HOH1   0   2.0500  -0.1000   1.7900\n",
       " MSX  CM   C  CH3    0   2.4540  -0.0950   1.5490\n"
       " MSX  HM1  H  HCH3   0   3.3000  -0.0800   2.2400\n"
       " MSX  HM2  H  HCH3   0   2.4900   0.7900   0.9100\n"
       " MSX  HM3  H  HCH3   0   2.4900  -0.9800   0.9100\n"),
      (" MSX  O2'  HOX  single    0.850  0.020  0.980\n",
       " MSX  O2'  CM   single    1.450  0.020  1.450\n"
       " MSX  CM   HM1  single    0.970  0.020  1.090\n"
       " MSX  CM   HM2  single    0.970  0.020  1.090\n"
       " MSX  CM   HM3  single    0.970  0.020  1.090\n"),
      (" MSX  HOX  O2'  C1'  109.50  3.000\n",
       " MSX  CM   O2'  C1'  116.00  3.000\n"
       " MSX  HM1  CM   O2'  109.50  3.000\n"
       " MSX  HM2  CM   O2'  109.50  3.000\n"
       " MSX  HM3  CM   O2'  109.50  3.000\n"
       " MSX  HM1  CM   HM2  109.50  3.000\n"
       " MSX  HM1  CM   HM3  109.50  3.000\n"
       " MSX  HM2  CM   HM3  109.50  3.000\n"),
      (" MSX  Var_02  HOX  O2'  C1'  C1   180.00  30.0  2\n",
       " MSX  Var_02  HM1  CM   O2'  C1'  180.00  30.0  3\n")):
    assert result.count(old) == 1, old
    result = result.replace(old, new)
  return result

NOT_PLACED = ('Phenol, enol or N-OH H not placed: the O is bound to a metal, '
  'taken as deprotonated')
UNRESOLVED = 'Phenol, enol or N-OH H placed at metal sites with unresolved'
SUPPLIED = 'Supplied phenol, enol or N-OH H at metal sites'

def run(prefix, pdb_str, args=()):
  '''reduce2 on a model string; returns the hierarchy of its model and the
  text of the description file'''
  fn = f'{prefix}_in.pdb'
  txt = f'{prefix}.txt'
  with open(fn, 'w') as f:
    f.write(pdb_str)
  result = run_program(program_class=reduce2.Program, logger=null_out(),
    args=[fn, f'output.filename={prefix}_out.pdb',
          f'output.description_file_name={txt}', '--overwrite'] + list(args))
  with open(txt) as f:
    description = f.read()
  return result.model.get_hierarchy(), description

def section(text, title):
  '''The lines, stripped, under the one report heading that starts with
  title'''
  lines = text.splitlines()
  starts = [i for i, l in enumerate(lines) if l.startswith(title)]
  assert len(starts) == 1, (title, text)
  result = []
  for l in lines[starts[0] + 1:]:
    if not l.startswith('  ') or l.strip().startswith('Time to'):
      break
    result.append(l.strip())
  return result

def l6m(selection):
  '''The lines of pdb_1l6m whose atom name, residue name, chain and residue
  number (columns 13 to 26) end with selection'''
  return ''.join(l for l in pdb_1l6m.splitlines(True)
                 if l[12:26].endswith(selection))

def edited(text, altloc=' ', occ='1.00', shift=(0., 0., 0.)):
  '''PDB atom lines with another altloc and occupancy, moved by shift'''
  result = ''
  for l in text.splitlines(True):
    xyz = [float(l[30 + 8 * i:38 + 8 * i]) + shift[i] for i in range(3)]
    result += (l[:16] + altloc + l[17:30] + '%8.3f%8.3f%8.3f' % tuple(xyz)
      + '  ' + occ + l[60:])
  return result

def phenol_h(hierarchy):
  '''The residue numbers of the Tyr that carry HH'''
  return sorted(a.parent().parent().resseq_as_int() for a in hierarchy.atoms()
                if a.name.strip() == 'HH')

def with_metal(pdb_str, old, new, resseq):
  '''pdb_str with the metal old of residue resseq replaced by new'''
  result = pdb_str.replace(f'{old}    {old} A {resseq}',
    f'{new}    {new} A {resseq}').replace(f'          {old}\n',
    f'          {new}\n')
  assert result.count(new) == 3, result
  return result

def test_8rk1_fe():
  '''Four Tyr on Fe(III): reduce2 places no HH and lists the four'''
  h, description = run('tst_reduce2_metal_phenol_fe', pdb_8rk1)
  assert phenol_h(h) == [], phenol_h(h)
  lines = section(description, NOT_PLACED)
  assert len(lines) == 4, lines
  assert lines[0].startswith('HH  TYR A  13'), lines

def test_8rk1_zn():
  '''The same site with Zn: the three Tyr inside the Zn-O window (1.93 to
  2.01 A) lose HH and are listed; Tyr 13 (2.19 A) keeps it'''
  h, description = run('tst_reduce2_metal_phenol_zn',
    with_metal(pdb_8rk1, 'FE', 'ZN', 401))
  assert phenol_h(h) == [13], phenol_h(h)
  lines = section(description, NOT_PLACED)
  assert [l[:13] for l in lines] == ['HH  TYR A 143', 'HH  TYR A 199',
    'HH  TYR A 200'], lines

def test_8rk1_mg():
  '''The same site with Mg: reduce2 places the four HH'''
  h, description = run('tst_reduce2_metal_phenol_mg',
    with_metal(pdb_8rk1, 'FE', 'MG', 401))
  assert phenol_h(h) == [13, 143, 199, 200], phenol_h(h)
  assert NOT_PLACED not in description, description

def test_8rk1_supplied():
  '''approach=optimize keeps supplied HH on Tyr bound to Fe, with a note'''
  h, description = run('tst_reduce2_metal_phenol_h',
    with_metal(pdb_8rk1, 'FE', 'MG', 401))
  with_h = pdb_8rk1.splitlines()[0] + '\n' + h.as_pdb_string()
  with_h = with_metal(with_h, 'MG', 'FE', 401)
  h, description = run('tst_reduce2_metal_phenol_supplied', with_h,
    ['approach=optimize'])
  assert phenol_h(h) == [13, 143, 199, 200], phenol_h(h)
  assert len([l for l in section(description, SUPPLIED)
              if l.startswith('HH')]) == 4, description

def test_4x1d_yb():
  '''Two Tyr on Yb: reduce2 places no HH and lists both'''
  h, description = run('tst_reduce2_metal_phenol_yb', pdb_4x1d)
  assert phenol_h(h) == [], phenol_h(h)
  assert len(section(description, NOT_PLACED)) == 2, description

def test_1y93_hydroxamate():
  '''Acetohydroxamate on Ga, Fe, Zn, Co, Ni, Mn, Cd or Am loses HO and
  keeps HN, and so on Mg, which the hydroxamate chelates, and with Am 2.45 A
  from O, as far out as Am-O often sits in HOPO complexes'''
  zn = matrix.col((4.199, -1.587, 4.821))
  o = matrix.col((2.508, -1.997, 5.938))
  x, y, z = o + (zn - o).normalize() * 2.45
  am = with_metal(pdb_1y93, 'ZN', 'AM', 264)
  line = [l for l in am.splitlines() if l[17:20] == ' AM']
  assert len(line) == 1
  am_far = am.replace(line[0], f'{line[0][:30]}{x:8.3f}{y:8.3f}{z:8.3f}'
    f'{line[0][54:]}')
  for metal in ('GA', 'FE', 'ZN', 'CO', 'NI', 'MN', 'CD', 'AM', 'MG',
                'AM_FAR'):
    pdb_str = pdb_1y93
    if metal == 'AM_FAR':
      pdb_str = am_far
    elif metal != 'ZN':
      pdb_str = with_metal(pdb_1y93, 'ZN', metal, 264)
    h, description = run(f'tst_reduce2_metal_phenol_hae_{metal.lower()}',
      pdb_str)
    names = sorted(a.name.strip() for a in h.atoms()
                   if a.name.strip() in ('HN', 'HO'))
    assert names == ['HN'], (metal, names)
    lines = section(description, NOT_PLACED)
    assert len(lines) == 1 and lines[0].startswith('HO  HAE A 301 '), lines

def test_1gog_cu():
  '''Tyr 272 on Cu loses HH; Tyr 495, outside the window, keeps it'''
  h, description = run('tst_reduce2_metal_phenol_cu', pdb_1gog)
  assert phenol_h(h) == [495], phenol_h(h)
  lines = section(description, NOT_PLACED)
  assert len(lines) == 1 and lines[0].startswith('HH  TYR A 272 '), lines

def test_4ghg_catechol():
  '''The catechol of 4GHG on Fe(II) (O3 2.09 A, O4 2.19 A) loses HO3, on the
  shorter bond, and keeps HO4, listed as unresolved, and so on Mg; on Ti(IV)
  both H go; with HO3 supplied HO3 stays and HO4 goes; with O3 and O4 each
  on its own Fe both H go'''
  mg = pdb_4ghg.replace('FE   FE2 C 401', 'MG    MG C 401').replace(
    '          FE\n', '          MG\n')
  assert mg.count('MG') == 3, mg
  for metal, pdb_str in (('fe', pdb_4ghg), ('mg', mg)):
    h, description = run(f'tst_reduce2_metal_phenol_catechol_{metal}',
      pdb_str)
    names = sorted(a.name.strip() for a in h.atoms()
                   if a.name.strip() in ('HO3', 'HO4'))
    assert names == ['HO4'], (metal, names)
    lines = section(description, NOT_PLACED)
    assert len(lines) == 1 and lines[0].startswith('HO3 DHY C 403 '), (
      metal, lines)
    lines = section(description, UNRESOLVED)
    assert len(lines) == 1 and lines[0].startswith(
      'HO4 DHY C 403: O4 and O3 of one catechol are both on'), (metal, lines)
  # Ti(IV), which has no +2 state here: a dianion, both H go
  ti = pdb_4ghg.replace('FE   FE2 C 401', 'TI    TI C 401').replace(
    '          FE\n', '          TI\n')
  assert ti.count('TI') == 3, ti
  h, description = run('tst_reduce2_metal_phenol_catechol_ti', ti)
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('HO3', 'HO4'))
  assert names == [], names
  lines = section(description, NOT_PLACED)
  assert len(lines) == 2, lines
  assert UNRESOLVED not in description, description
  # HO3 supplied: HO3 is the H that stays, HO4 is not placed
  ho3 = ('HETATM   19  HO3 DHY C 403       0.890  36.979  36.507  1.00 13.98'
    '           H\n')
  h, description = run('tst_reduce2_metal_phenol_catechol_supplied',
    pdb_4ghg.replace('END', ho3 + 'END'), ['keep_existing_H=True'])
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('HO3', 'HO4'))
  assert names == ['HO3'], names
  lines = section(description, NOT_PLACED)
  assert len(lines) == 1 and lines[0].startswith('HO4 DHY C 403 '), lines
  lines = [l for l in section(description, SUPPLIED) if l.startswith('HO')]
  assert len(lines) == 1 and lines[0].startswith('HO3 DHY C 403 '), lines
  assert UNRESOLVED not in description, description
  # O3 and O4 each on its own Fe: both H go
  fe = [l for l in pdb_4ghg.splitlines() if l[17:20] == 'FE2']
  assert len(fe) == 1
  two = []
  for resseq, c, o in (
      (401, (2.681, 36.595, 36.606), (1.373, 36.284, 36.430)),
      (402, (3.687, 35.567, 36.480), (3.237, 34.289, 36.212))):
    c, o = matrix.col(c), matrix.col(o)
    x, y, z = o + (o - c).normalize() * 2.05
    two.append(f'{fe[0][:22]}{resseq:4d}{fe[0][26:30]}{x:8.3f}{y:8.3f}{z:8.3f}'
      f'{fe[0][54:]}')
  h, description = run('tst_reduce2_metal_phenol_catechol_two_fe',
    pdb_4ghg.replace(fe[0], '\n'.join(two)))
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('HO3', 'HO4'))
  assert names == [], names
  lines = section(description, NOT_PLACED)
  assert len(lines) == 2, lines
  assert UNRESOLVED not in description, description

def test_catechol_fe_charge():
  '''The catechol of 4GHG with a charge on its metal: on residue FE with a
  charge of 3+ both H go. HO4 stays, listed as unresolved, on FE2 and on Mn
  with a charge of 3+, with the Fe in altlocs A and B of which one has a
  charge of 3+, and with an Fe with a charge of 3+ and a Mn as altlocs A and
  B, in either order'''
  fe2 = [l for l in pdb_4ghg.splitlines(True) if l[17:20] == 'FE2']
  assert len(fe2) == 1
  def metal(resname, charge, altloc=' ', occ='1.00'):
    line = (fe2[0][:16] + altloc + resname + fe2[0][20:56] + occ +
      fe2[0][60:78] + charge + '\n')
    if resname == ' MN':
      # 0.1 A from the Fe
      line = line.replace('FE', 'MN')
      line = line[:30] + '%8.3f' % (float(line[30:38]) + 0.1) + line[38:]
    return line
  def model(metals, occ='1.00'):
    # pdb_4ghg with the lines metals for its Fe, the catechol at occ
    result = ''
    for l in pdb_4ghg.replace(fe2[0], metals).splitlines(True):
      if l[17:20] == 'DHY': l = l[:56] + occ + l[60:]
      result += l
    return result
  for name, pdb_str, kept in (
      ('fe_3', model(metal(' FE', '3+')), []),
      ('fe2_3', model(metal('FE2', '3+')), ['HO4']),
      ('mn_3', model(metal(' MN', '3+')), ['HO4']),
      ('fe_3_none', model(metal(' FE', '3+', 'A', '0.50') +
       metal(' FE', '', 'B', '0.50')), ['HO4']),
      ('fe_none_3', model(metal(' FE', '', 'A', '0.50') +
       metal(' FE', '3+', 'B', '0.50')), ['HO4']),
      ('fe_3_mn', model(metal(' FE', '3+', 'A', '0.50') +
       metal(' MN', '', 'B', '0.50'), '0.50'), ['HO4']),
      ('mn_fe_3', model(metal(' MN', '', 'A', '0.50') +
       metal(' FE', '3+', 'B', '0.50'), '0.50'), ['HO4'])):
    h, description = run(f'tst_reduce2_metal_phenol_charge_{name}', pdb_str)
    names = sorted(a.name.strip() for a in h.atoms()
                   if a.name.strip() in ('HO3', 'HO4'))
    assert names == kept, (name, names)
    if kept:
      lines = section(description, UNRESOLVED)
      assert len(lines) == 1 and lines[0].startswith(
        'HO4 DHY C 403: O4 and O3 of one catechol are both on'), (name, lines)
    else:
      assert UNRESOLVED not in description, (name, description)

def test_two_catechols_on_fe():
  '''Two catechols on one Fe make it Fe(III): in 1L6M, DBH A 202 (O3 1.89 A,
  O6 2.03 A) on Fe A 200 loses HO3 and HO6 when DBH A 201 is on the Fe too
  (O3 1.81 A; its O6, 2.32 A away, keeps HO6, listed as unresolved), also at
  occupancy 0.3. DBH A 202 keeps HO6, listed as unresolved, with DBH A 201
  without its O6 (a phenol), at occupancy 0 or on an Fe of its own, and
  when the Fe is residue FE2 or has a charge of 2+. In 5OD5 the two
  catechols of one residue, 95B C 404, lose their four H on Fe C 401. The
  three O-H of the pyrogallol of 3O6R are one catechol: with O1 and O2 on
  Fe A 300 it loses HO2 and keeps HO1, listed as unresolved'''
  dbh_201, dbh_202, fe = l6m('DBH A 201'), l6m('DBH A 202'), l6m('FE A 200')
  both = [(201, 'HO6'), (202, 'HO6')]
  far = 'HO6 DBH A 201: O6 of a catechol is 2.32 A from'
  pair = ' A 202: O6 and O3 of one catechol are both on'
  for name, pdb_str, kept, note in (
      ('two', pdb_1l6m, [(201, 'HO6')], far),
      ('occ30', pdb_1l6m.replace(dbh_201, edited(dbh_201, occ='0.30')),
       [(201, 'HO6')], far),
      ('phenol', pdb_1l6m.replace(l6m('O6  DBH A 201'), ''), [(202, 'HO6')],
       'HO6 DBH' + pair),
      ('occ0', pdb_1l6m.replace(dbh_201, edited(dbh_201, occ='0.00')), both,
       'HO6 DBH' + pair),
      ('two_fe', pdb_1l6m.replace(dbh_201, edited(dbh_201 + fe[:22] + ' 300'
       + fe[26:], shift=(0., 0., 25.))), both, 'HO6 DBH' + pair),
      ('fe2', pdb_1l6m.replace(fe, fe[:17] + 'FE2' + fe[20:]), both,
       'HO6 DBH' + pair),
      ('fe_2', pdb_1l6m.replace(fe, fe[:78] + '2+\n'), both,
       'HO6 DBH' + pair)):
    h, description = run(f'tst_reduce2_metal_phenol_1l6m_{name}', pdb_str)
    names = sorted((a.parent().parent().resseq_as_int(), a.name.strip())
                   for a in h.atoms() if a.name.strip() in ('HO3', 'HO6'))
    assert names == kept, (name, names)
    lines = section(description, UNRESOLVED)
    assert len(lines) == 1 and lines[0].startswith(note), (name, lines)
  h, description = run('tst_reduce2_metal_phenol_5od5', pdb_5od5)
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('H1', 'H2', 'H21', 'H22'))
  assert names == [], names
  assert UNRESOLVED not in description, description
  h, description = run('tst_reduce2_metal_phenol_3o6r', pdb_3o6r)
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('HO1', 'HO2', 'HO3'))
  assert names == ['HO1', 'HO3'], names
  lines = section(description, UNRESOLVED)
  assert len(lines) == 1 and lines[0].startswith(
    'HO1 PYG A 258: O1 and O2 of one catechol are both on'), lines

def test_catechol_o_past_window():
  '''A catechol O past the window, up to 2.53 A from an Fe taken as Fe(III),
  keeps its H, listed as unresolved: in 1L6M HO6 of DBH A 201 with its O6
  2.26 and 2.50 A from Fe A 200, and with DBH A 201 alone on the Fe with a
  charge of 3+. No such line with the O6 at 2.56 A, on residue FE2, for a
  lone phenol O (DBH A 201 without O3), for a copy of DBH A 201 on an Fe of
  its own, with both O of DBH A 201 past the window beside DBH A 202 in two
  conformers, on an Fe and a Zn in altlocs A and B, or for a supplied H.
  Catechols are counted in one conformer: with DBH A 201 in A and DBH A 202
  in A and B, HO6 of DBH A 201 is listed and DBH A 202 keeps HO6 in B'''
  dbh_201, dbh_202, fe = l6m('DBH A 201'), l6m('DBH A 202'), l6m('FE A 200')
  def xyz(line):
    return matrix.col([float(line[30 + 8 * i:38 + 8 * i]) for i in range(3)])
  def at(name, d):
    # pdb_1l6m with DBH A 201 moved along the line from the Fe to its O
    # name, until that O is d from the Fe
    v = xyz(l6m(f'{name}  DBH A 201')) - xyz(fe)
    return pdb_1l6m.replace(dbh_201,
      edited(dbh_201, shift=v.normalize() * (d - v.length())))
  fe_3 = fe[:78] + '3+\n'
  dbh_202_ab = (edited(dbh_202, 'A', '0.50') +
    edited(dbh_202, 'B', '0.50', (0.05, 0., 0.)))
  both = [(201, 'HO6'), (202, 'HO6')]
  far = 'HO6 DBH A 201: O6 of a catechol is %s A from'
  pair = ' A 202: O6 and O3 of one catechol are both on'
  for name, pdb_str, kept, notes in (
      ('at226', at('O6', 2.26), [(201, 'HO6')], [far % '2.26']),
      ('at250', at('O6', 2.50), [(201, 'HO6')], [far % '2.50']),
      ('at256', at('O6', 2.56), [(201, 'HO6')], []),
      ('fe2', at('O6', 2.26).replace(fe, fe[:17] + 'FE2' + fe[20:]), both,
       ['HO6 DBH' + pair]),
      ('fe_3', pdb_1l6m.replace(dbh_202, '').replace(fe, fe_3),
       [(201, 'HO6')], [far % '2.32']),
      ('phenol', pdb_1l6m.replace(l6m('O3  DBH A 201'), '').replace(fe, fe_3),
       [(201, 'HO6')], []),
      ('copy', pdb_1l6m.replace('END', edited(dbh_201.replace('A 201',
       'A 301') + fe[:22] + ' 300' + fe[26:], shift=(0., 0., 25.)) + 'END'),
       [(201, 'HO6'), (301, 'HO6')], [far % '2.32']),
      ('conformers', at('O3', 2.30).replace(dbh_202, dbh_202_ab),
       [(201, 'HO3'), (201, 'HO6'), (202, 'HO6'), (202, 'HO6')],
       ['HO6ADBH' + pair, 'HO6BDBH' + pair]),
      ('altlocs', pdb_1l6m.replace(dbh_201, edited(dbh_201, 'A', '0.50')
       ).replace(dbh_202, dbh_202_ab), both,
       ['HO6ADBH A 201: O6 of a catechol is 2.32 A from', 'HO6BDBH' + pair]),
      ('fe_zn', pdb_1l6m.replace(fe, edited(fe, 'A', '0.50') + edited(
       fe.replace('FE', 'ZN'), 'B', '0.50', (0.1, 0., 0.))).replace(dbh_201,
       edited(dbh_201, occ='0.50')).replace(dbh_202, edited(dbh_202,
       occ='0.50')), both, ['HO6 DBH' + pair])):
    h, description = run(f'tst_reduce2_metal_phenol_far_{name}', pdb_str)
    names = sorted((a.parent().parent().resseq_as_int(), a.name.strip())
                   for a in h.atoms() if a.name.strip() in ('HO3', 'HO6'))
    assert names == kept, (name, names)
    lines = []
    if UNRESOLVED in description:
      lines = sorted(section(description, UNRESOLVED))
    assert len(lines) == len(notes), (name, lines)
    for line, note in zip(lines, notes):
      assert line.startswith(note), (name, lines)
  # every H supplied (built without the Fe): HO6 of DBH A 201 is not listed
  run('tst_reduce2_metal_phenol_far_no_fe', pdb_1l6m.replace(fe, ''))
  with open('tst_reduce2_metal_phenol_far_no_fe_out.pdb') as f:
    out = f.read()
  h, description = run('tst_reduce2_metal_phenol_far_supplied',
    out.replace('HETATM', fe + 'HETATM', 1), ['approach=optimize'])
  lines = [l for l in section(description, SUPPLIED) if l.startswith('HO')]
  assert sorted(l[:13] for l in lines) == ['HO3 DBH A 201', 'HO3 DBH A 202',
    'HO6 DBH A 202'], lines

def test_2trt_tetracycline():
  '''Tetracycline chelating Mg through O12 (enol) and O11 loses HO2 on O12
  and keeps HO1 on O10, outside the window; with the Mg on O12 alone or on
  O12 and the alcohol O1C it keeps HO2; chelating through O3 (enol) and the
  amide O21 it loses HO3; it keeps HO2 with the Mg in altloc A and O11 in
  altloc B (occupancies 1), and with O11 at occupancy 0'''
  h, description = run('tst_reduce2_metal_phenol_tetracycline', pdb_2trt)
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('HO1', 'HO2'))
  assert names == ['HO1'], names
  lines = section(description, NOT_PLACED)
  assert len(lines) == 1 and lines[0].startswith('HO2 TAC A 222 '), lines
  mg = [l for l in pdb_2trt.splitlines() if l[17:20] == ' MG']
  assert len(mg) == 1
  # the Mg 2.0 A from O12 on the C12-O12 line, out of reach of O11; 2.05 A
  # from O12 and the alcohol O1C; 2.05 A from O3 and the amide O21
  c12 = matrix.col((21.585, 35.785, 33.864))
  o12 = matrix.col((22.289, 35.615, 32.654))
  x, y, z = o12 + (o12 - c12).normalize() * 2.0
  for name, xyz, kept in (
      ('lone', f'{x:8.3f}{y:8.3f}{z:8.3f}', ['HO1', 'HO2', 'HO3']),
      ('alcohol', '  22.846  33.685  32.247', ['HO1', 'HO2', 'HO3']),
      ('amide', '  18.551  29.729  36.594', ['HO1', 'HO2'])):
    pdb_str = pdb_2trt.replace(mg[0], mg[0][:30] + xyz + mg[0][54:])
    h, description = run(f'tst_reduce2_metal_phenol_tetracycline_{name}',
      pdb_str)
    names = sorted(a.name.strip() for a in h.atoms()
                   if a.name.strip() in ('HO1', 'HO2', 'HO3'))
    assert names == kept, (name, names)
    if name == 'amide':
      lines = section(description, NOT_PLACED)
      assert len(lines) == 1 and lines[0].startswith('HO3 TAC A 222 '), lines
    else:
      assert NOT_PLACED not in description, (name, description)
  o11 = [l for l in pdb_2trt.splitlines() if l[12:16] == ' O11']
  assert len(o11) == 1
  for name, old, new in (
      ('altlocs', (mg[0], o11[0]), (mg[0][:16] + 'A' + mg[0][17:],
        o11[0][:16] + 'B' + o11[0][17:])),
      ('o11_occ0', (o11[0],), (o11[0][:54] + '  0.00' + o11[0][60:],))):
    pdb_str = pdb_2trt
    for o, n in zip(old, new):
      pdb_str = pdb_str.replace(o, n)
    h, description = run(f'tst_reduce2_metal_phenol_tetracycline_{name}',
      pdb_str)
    names = sorted(a.name.strip() for a in h.atoms()
                   if a.name.strip() in ('HO1', 'HO2'))
    assert names == ['HO1', 'HO2'], (name, names)
    assert NOT_PLACED not in description, (name, description)

def test_mg_salicylates():
  '''On Mg, chelating through the phenol O2 and O1': salicylate (a
  carboxylate partner) keeps HO2, and so does salicylic acid with its acid
  H supplied; methyl salicylate (an ester carbonyl partner) loses HO2'''
  h, description = run('tst_reduce2_metal_phenol_salicylate', pdb_sal)
  assert 'HO2' in [a.name.strip() for a in h.atoms()], description
  assert NOT_PLACED not in description, description
  with open('tst_reduce2_metal_phenol_sax.cif', 'w') as f:
    f.write(cif_sax)
  hox = ('HETATM   11  HOX SAX A   1      11.027   9.862  13.122  1.00 20.00'
    '           H\n')
  h, description = run('tst_reduce2_metal_phenol_salicylic_acid',
    pdb_sal.replace('SAL', 'SAX').replace('HETATM   20', hox + 'HETATM   20'),
    ['tst_reduce2_metal_phenol_sax.cif', 'keep_existing_H=True'])
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('HO2', 'HOX'))
  assert names == ['HO2', 'HOX'], names
  assert NOT_PLACED not in description, description
  with open('tst_reduce2_metal_phenol_msx.cif', 'w') as f:
    f.write(methyl_salicylate_cif())
  cm = ('HETATM   11  CM  MSX A   1      10.899   9.843  13.708  1.00 20.00'
    '           C\n')
  h, description = run('tst_reduce2_metal_phenol_methyl_salicylate',
    pdb_sal.replace('SAL', 'MSX').replace('HETATM   20', cm + 'HETATM   20'),
    ['tst_reduce2_metal_phenol_msx.cif'])
  assert 'HO2' not in [a.name.strip() for a in h.atoms()], description
  lines = section(description, NOT_PLACED)
  assert len(lines) == 1 and lines[0].startswith('HO2 MSX A   1 '), lines

def test_mg_chelate_partners():
  '''On Mg: magnolol with the Mg on both phenol O, 5 bonds apart (a
  7-membered ring), keeps HOAC and HOAD; quinolin-8-ol chelating through
  OAA and NAH loses HOAA; pyridin-2-ol with the Mg on O and N, 2 bonds apart
  (a 4-membered ring), keeps H'''
  h, description = run('tst_reduce2_metal_phenol_magnolol', pdb_mlo)
  names = sorted(a.name.strip() for a in h.atoms()
                 if a.name.strip() in ('HOAC', 'HOAD'))
  assert names == ['HOAC', 'HOAD'], names
  assert NOT_PLACED not in description, description
  h, description = run('tst_reduce2_metal_phenol_quinolinol', pdb_hqy)
  assert 'HOAA' not in [a.name.strip() for a in h.atoms()], description
  lines = section(description, NOT_PLACED)
  assert len(lines) == 1 and lines[0].startswith('HOAA HQY A   1 '), lines
  h, description = run('tst_reduce2_metal_phenol_pyridinol', pdb_t5y)
  assert 'H' in [a.name.strip() for a in h.atoms()], description
  assert NOT_PLACED not in description, description

if __name__ == '__main__':
  test_8rk1_fe()
  test_8rk1_zn()
  test_8rk1_mg()
  test_8rk1_supplied()
  test_4x1d_yb()
  test_1y93_hydroxamate()
  test_1gog_cu()
  test_4ghg_catechol()
  test_catechol_fe_charge()
  test_two_catechols_on_fe()
  test_catechol_o_past_window()
  test_2trt_tetracycline()
  test_mg_salicylates()
  test_mg_chelate_partners()
  print('OK')
