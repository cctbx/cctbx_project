"""
probe2 with oriented_contact_dots=True lays out each atom pair's dots around its point of deepest
contact, so the deepest dot is the exact overlap whatever the orientation of the model.
"""
from __future__ import absolute_import, division, print_function
import time
import iotbx.cli_parser
import iotbx.pdb
import iotbx.phil
import libtbx.load_env
from cctbx import crystal
from iotbx.data_manager import DataManager
from libtbx.utils import null_out
from scitbx import matrix
from mmtbx.probe import Helpers
from mmtbx.programs import probe2
from mmtbx.validation import clashscore2
from mmtbx.validation.regression.tst_probe2_contact_records import pdb_str_h, fresh_model

# A water 2.40 A out from Thr 28 O along C=O. Its Phantom Hydrogen overlaps that O by exactly the
# H-bond cutoff and is nearer than the water O to every point of their overlap.
water_line = "HETATM  190  O   HOH A 250      17.917   7.637  29.111  1.00  5.00           O\n"

# 1KIE chain B 228-232 with reduce2's H. Asn 231 N and ND2 overlap by 0.75 A beside the H of
# each, where default dots can miss the pair entirely.
asn_str = """\
ATOM   8289  N   GLU B 228      28.137  -5.865  30.817  1.00 16.38           N
ATOM   8290  CA  GLU B 228      29.350  -6.511  30.324  1.00 19.36           C
ATOM   8291  C   GLU B 228      29.560  -7.816  31.077  1.00 21.79           C
ATOM   8292  O   GLU B 228      30.450  -8.612  30.745  1.00 21.54           O
ATOM   8293  CB  GLU B 228      30.560  -5.610  30.566  1.00 20.41           C
ATOM   8294  CG  GLU B 228      30.435  -4.226  29.968  1.00 26.02           C
ATOM   8295  CD  GLU B 228      31.476  -3.271  30.526  1.00 33.71           C
ATOM   8296  OE1 GLU B 228      32.373  -3.748  31.248  1.00 29.17           O
ATOM   8297  OE2 GLU B 228      31.401  -2.057  30.243  1.00 32.92           O
ATOM   8298  H   GLU B 228      28.273  -5.267  31.420  1.00 16.38           H
ATOM   8299  HA  GLU B 228      29.272  -6.681  29.372  1.00 19.36           H
ATOM   8300  HB2 GLU B 228      30.683  -5.507  31.523  1.00 20.41           H
ATOM   8301  HB3 GLU B 228      31.342  -6.030  30.174  1.00 20.41           H
ATOM   8302  HG2 GLU B 228      30.558  -4.281  29.007  1.00 26.02           H
ATOM   8303  HG3 GLU B 228      29.556  -3.869  30.170  1.00 26.02           H
ATOM   8304  N   GLN B 229      28.700  -8.051  32.062  1.00 19.43           N
ATOM   8305  CA  GLN B 229      28.831  -9.221  32.920  1.00 21.36           C
ATOM   8306  C   GLN B 229      27.554 -10.022  33.060  1.00 21.89           C
ATOM   8307  O   GLN B 229      27.303 -10.590  34.125  1.00 27.92           O
ATOM   8308  CB  GLN B 229      29.266  -8.747  34.321  1.00 22.89           C
ATOM   8309  CG  GLN B 229      30.478  -7.840  34.299  1.00 25.23           C
ATOM   8310  CD  GLN B 229      30.873  -7.291  35.666  1.00 27.19           C
ATOM   8311  OE1 GLN B 229      31.937  -6.701  35.798  1.00 28.24           O
ATOM   8312  NE2 GLN B 229      30.018  -7.472  36.680  1.00 17.99           N
ATOM   8313  H   GLN B 229      28.031  -7.546  32.254  1.00 19.43           H
ATOM   8314  HA  GLN B 229      29.487  -9.814  32.522  1.00 21.36           H
ATOM   8315  HB2 GLN B 229      28.534  -8.256  34.727  1.00 22.89           H
ATOM   8316  HB3 GLN B 229      29.485  -9.523  34.860  1.00 22.89           H
ATOM   8317  HG2 GLN B 229      31.234  -8.340  33.954  1.00 25.23           H
ATOM   8318  HG3 GLN B 229      30.289  -7.083  33.722  1.00 25.23           H
ATOM   8319 HE21 GLN B 229      29.276  -7.886  36.548  1.00 17.99           H
ATOM   8320 HE22 GLN B 229      30.211  -7.174  37.463  1.00 17.99           H
ATOM   8321  N   THR B 230      26.755 -10.089  32.001  1.00 21.98           N
ATOM   8322  CA  THR B 230      25.493 -10.804  32.077  1.00 22.04           C
ATOM   8323  C   THR B 230      25.672 -12.304  32.251  1.00 26.58           C
ATOM   8324  O   THR B 230      24.713 -13.026  32.498  1.00 26.82           O
ATOM   8325  CB  THR B 230      24.621 -10.508  30.852  1.00 23.50           C
ATOM   8326  OG1 THR B 230      25.300 -10.942  29.669  1.00 20.84           O
ATOM   8327  CG2 THR B 230      24.336  -8.991  30.759  1.00 18.10           C
ATOM   8328  H   THR B 230      26.922  -9.732  31.237  1.00 21.98           H
ATOM   8329  HA  THR B 230      25.016 -10.507  32.868  1.00 22.04           H
ATOM   8330  HB  THR B 230      23.775 -10.977  30.926  1.00 23.50           H
ATOM   8331  HG1 THR B 230      25.327 -10.318  29.108  1.00 20.84           H
ATOM   8332 HG21 THR B 230      25.169  -8.501  30.678  1.00 18.10           H
ATOM   8333 HG22 THR B 230      23.784  -8.804  29.984  1.00 18.10           H
ATOM   8334 HG23 THR B 230      23.871  -8.691  31.556  1.00 18.10           H
ATOM   8335  N   ASN B 231      26.907 -12.772  32.128  1.00 24.16           N
ATOM   8336  CA  ASN B 231      27.194 -14.181  32.324  1.00 23.27           C
ATOM   8337  C   ASN B 231      27.167 -14.407  33.831  1.00 25.27           C
ATOM   8338  O   ASN B 231      27.186 -15.536  34.302  1.00 25.00           O
ATOM   8339  CB  ASN B 231      28.567 -14.525  31.746  1.00 32.03           C
ATOM   8340  CG  ASN B 231      29.554 -13.359  31.825  1.00 42.80           C
ATOM   8341  OD1 ASN B 231      30.659 -13.431  31.282  1.00 50.10           O
ATOM   8342  ND2 ASN B 231      29.159 -12.282  32.495  1.00 46.14           N
ATOM   8343  H   ASN B 231      27.594 -12.293  31.932  1.00 24.16           H
ATOM   8344  HA  ASN B 231      26.558 -14.760  31.875  1.00 23.27           H
ATOM   8345  HB2 ASN B 231      28.942 -15.269  32.243  1.00 32.03           H
ATOM   8346  HB3 ASN B 231      28.465 -14.768  30.813  1.00 32.03           H
ATOM   8347 HD21 ASN B 231      28.380 -12.264  32.859  1.00 46.14           H
ATOM   8348 HD22 ASN B 231      29.682 -11.603  32.565  1.00 46.14           H
ATOM   8349  N   PHE B 232      27.112 -13.314  34.588  1.00 21.63           N
ATOM   8350  CA  PHE B 232      27.091 -13.421  36.038  1.00 17.38           C
ATOM   8351  C   PHE B 232      25.744 -13.023  36.579  1.00 19.56           C
ATOM   8352  O   PHE B 232      25.279 -11.898  36.374  1.00 16.30           O
ATOM   8353  CB  PHE B 232      28.161 -12.540  36.672  1.00 19.53           C
ATOM   8354  CG  PHE B 232      29.560 -12.934  36.312  1.00 25.18           C
ATOM   8355  CD1 PHE B 232      30.263 -13.830  37.103  1.00 25.61           C
ATOM   8356  CD2 PHE B 232      30.197 -12.368  35.211  1.00 26.20           C
ATOM   8357  CE1 PHE B 232      31.587 -14.147  36.810  1.00 24.14           C
ATOM   8358  CE2 PHE B 232      31.513 -12.682  34.914  1.00 28.16           C
ATOM   8359  CZ  PHE B 232      32.209 -13.565  35.712  1.00 22.60           C
ATOM   8360  H   PHE B 232      27.086 -12.509  34.286  1.00 21.63           H
ATOM   8361  HA  PHE B 232      27.275 -14.342  36.280  1.00 17.38           H
ATOM   8362  HB2 PHE B 232      28.026 -11.626  36.378  1.00 19.53           H
ATOM   8363  HB3 PHE B 232      28.078 -12.594  37.637  1.00 19.53           H
ATOM   8364  HD1 PHE B 232      29.847 -14.223  37.836  1.00 25.61           H
ATOM   8365  HD2 PHE B 232      29.733 -11.772  34.668  1.00 26.20           H
ATOM   8366  HE1 PHE B 232      32.053 -14.746  37.347  1.00 24.14           H
ATOM   8367  HE2 PHE B 232      31.927 -12.297  34.176  1.00 28.16           H
ATOM   8368  HZ  PHE B 232      33.094 -13.771  35.516  1.00 22.60           H
HETATM10217  O   HOH B 967      31.864 -11.121  31.982  1.00 40.00           O
"""

# 10QF chain A Phe 138 and Tyr 160 to Asn 162 with H, Tyr 160 cut back to CB. The deepest point of
# Asn 162 N toward Tyr 160 C is a corner between the trim circles of Lys 161 C's two altlocs.
corner_str = """\
ATOM   1557  N   PHE A 138      -8.550  12.800  18.618  1.00 15.68           N
ATOM   1558  CA  PHE A 138      -8.150  14.162  18.336  1.00 15.33           C
ATOM   1559  C   PHE A 138      -9.358  15.051  18.097  1.00 14.76           C
ATOM   1560  O   PHE A 138     -10.449  14.567  17.801  1.00 15.57           O
ATOM   1561  CB  PHE A 138      -7.301  14.219  17.064  1.00 15.54           C
ATOM   1562  CG  PHE A 138      -5.948  13.584  17.205  1.00 16.84           C
ATOM   1563  CD1 PHE A 138      -5.810  12.214  17.219  1.00 18.00           C
ATOM   1564  CD2 PHE A 138      -4.834  14.376  17.395  1.00 17.16           C
ATOM   1565  CE1 PHE A 138      -4.565  11.627  17.410  1.00 19.54           C
ATOM   1566  CE2 PHE A 138      -3.580  13.794  17.505  1.00 18.33           C
ATOM   1567  CZ  PHE A 138      -3.449  12.426  17.549  1.00 19.48           C
ATOM   1568  H   PHE A 138      -9.037  12.451  18.001  1.00 15.68           H
ATOM   1569  HA  PHE A 138      -7.642  14.485  19.097  1.00 15.33           H
ATOM   1570  HB2 PHE A 138      -7.167  15.148  16.821  1.00 15.54           H
ATOM   1571  HB3 PHE A 138      -7.772  13.755  16.354  1.00 15.54           H
ATOM   1572  HD1 PHE A 138      -6.559  11.675  17.099  1.00 18.00           H
ATOM   1573  HD2 PHE A 138      -4.924  15.300  17.449  1.00 17.16           H
ATOM   1574  HE1 PHE A 138      -4.485  10.701  17.444  1.00 19.54           H
ATOM   1575  HE2 PHE A 138      -2.823  14.332  17.549  1.00 18.33           H
ATOM   1576  HZ  PHE A 138      -2.611  12.041  17.672  1.00 19.48           H
ATOM   1912  N   TYR A 160     -11.339  10.103  15.541  1.00 17.24           N
ATOM   1913  CA  TYR A 160     -10.885   8.968  16.303  1.00 18.56           C
ATOM   1914  C   TYR A 160      -9.534   8.464  15.753  1.00 19.32           C
ATOM   1915  O   TYR A 160      -9.346   8.409  14.538  1.00 19.03           O
ATOM   1916  CB  TYR A 160     -11.939   7.864  16.264  1.00 19.39           C
ATOM   1924  H   TYR A 160     -11.956   9.935  14.966  1.00 17.24           H
ATOM   1925  HA  TYR A 160     -10.753   9.215  17.232  1.00 18.56           H
ATOM   1926  HB2 TYR A 160     -11.582   7.078  16.706  1.00 19.39           H
ATOM   1927  HB3 TYR A 160     -12.142   7.661  15.338  1.00 19.39           H
ATOM   1933  N  ALYS A 161      -8.620   8.154  16.680  0.50 19.85           N
ATOM   1934  CA ALYS A 161      -7.362   7.461  16.419  0.50 20.78           C
ATOM   1935  C  ALYS A 161      -6.316   8.430  15.870  0.50 20.55           C
ATOM   1936  O  ALYS A 161      -5.154   8.352  16.273  0.50 20.87           O
ATOM   1937  CB ALYS A 161      -7.553   6.238  15.513  0.50 21.76           C
ATOM   1938  CG ALYS A 161      -8.381   5.115  16.139  0.50 22.46           C
ATOM   1939  CD ALYS A 161      -8.494   3.842  15.311  0.50 23.27           C
ATOM   1940  H  ALYS A 161      -8.714   8.347  17.513  0.50 19.85           H
ATOM   1941  HA ALYS A 161      -7.018   7.107  17.254  0.50 20.78           H
ATOM   1942  HB2ALYS A 161      -6.680   5.874  15.296  0.50 21.76           H
ATOM   1943  HB3ALYS A 161      -8.006   6.520  14.703  0.50 21.76           H
ATOM   1944  HG2ALYS A 161      -7.976   4.872  16.986  0.50 22.46           H
ATOM   1945  HG3ALYS A 161      -9.282   5.444  16.285  0.50 22.46           H
ATOM   1946  N  BLYS A 161      -8.589   8.196  16.664  0.50 20.02           N
ATOM   1947  CA BLYS A 161      -7.364   7.443  16.398  0.50 21.14           C
ATOM   1948  C  BLYS A 161      -6.305   8.260  15.660  0.50 20.79           C
ATOM   1949  O  BLYS A 161      -5.136   7.863  15.655  0.50 20.69           O
ATOM   1950  CB BLYS A 161      -7.628   6.173  15.584  0.50 22.62           C
ATOM   1951  CG BLYS A 161      -8.515   5.141  16.270  0.50 23.59           C
ATOM   1952  CD BLYS A 161      -8.130   4.879  17.706  0.50 24.85           C
ATOM   1953  H  BLYS A 161      -8.640   8.454  17.483  0.50 20.02           H
ATOM   1954  HA BLYS A 161      -7.017   7.197  17.270  0.50 21.14           H
ATOM   1955  HB2BLYS A 161      -6.777   5.746  15.396  0.50 22.62           H
ATOM   1956  HB3BLYS A 161      -8.063   6.425  14.754  0.50 22.62           H
ATOM   1957  HG2BLYS A 161      -9.431   5.459  16.262  0.50 23.59           H
ATOM   1958  HG3BLYS A 161      -8.451   4.302  15.788  0.50 23.59           H
ATOM   1959  N   ASN A 162      -6.721   9.313  14.946  1.00 19.68           N
ATOM   1960  CA  ASN A 162      -5.791  10.200  14.265  1.00 19.96           C
ATOM   1961  C   ASN A 162      -6.547  11.441  13.846  1.00 18.49           C
ATOM   1962  O   ASN A 162      -7.779  11.415  13.811  1.00 17.75           O
ATOM   1963  CB  ASN A 162      -5.102   9.537  13.059  1.00 21.19           C
ATOM   1964  CG  ASN A 162      -6.023   9.219  11.906  1.00 21.97           C
ATOM   1965  OD1 ASN A 162      -6.565  10.081  11.232  1.00 21.34           O
ATOM   1966  ND2 ASN A 162      -6.312   7.949  11.738  1.00 25.50           N
ATOM   1967  H   ASN A 162      -7.539   9.413  14.699  1.00 19.68           H
ATOM   1968  HA  ASN A 162      -5.064  10.434  14.863  1.00 19.96           H
ATOM   1969  HB2 ASN A 162      -4.415  10.136  12.728  1.00 21.19           H
ATOM   1970  HB3 ASN A 162      -4.702   8.703  13.352  1.00 21.19           H
ATOM   1971 HD21 ASN A 162      -5.923   7.352  12.220  1.00 25.50           H
ATOM   1972 HD22 ASN A 162      -6.890   7.714  11.146  1.00 25.50           H
"""

# 10QF Gln 125 and HOH 733 with H. HE21 and the water O overlap by 0.71 A, past the 0.6 A an
# H-bond may, so their deepest H-bond dots lie on a circle about the line of centres.
gln_str = """\
ATOM   1311  N   GLN A 125      -9.260  29.688  27.088  1.00 16.68           N
ATOM   1312  CA  GLN A 125      -9.594  28.403  27.660  1.00 17.96           C
ATOM   1313  C   GLN A 125      -9.585  27.375  26.542  1.00 17.05           C
ATOM   1314  O   GLN A 125     -10.214  27.627  25.509  1.00 16.04           O
ATOM   1315  CB  GLN A 125     -11.021  28.534  28.222  1.00 20.42           C
ATOM   1316  CG  GLN A 125     -11.462  27.325  28.991  1.00 25.75           C
ATOM   1317  CD  GLN A 125     -12.857  27.426  29.596  1.00 25.01           C
ATOM   1318  OE1 GLN A 125     -13.401  28.520  29.696  1.00 29.03           O
ATOM   1319  NE2 GLN A 125     -13.447  26.308  29.973  1.00 25.33           N
ATOM   1320  H   GLN A 125      -9.656  29.846  26.341  1.00 16.68           H
ATOM   1321  HA  GLN A 125      -8.976  28.143  28.361  1.00 17.96           H
ATOM   1322  HB2 GLN A 125     -11.055  29.297  28.819  1.00 20.42           H
ATOM   1323  HB3 GLN A 125     -11.639  28.661  27.485  1.00 20.42           H
ATOM   1324  HG2 GLN A 125     -10.838  27.179  29.720  1.00 25.75           H
ATOM   1325  HG3 GLN A 125     -11.458  26.561  28.394  1.00 25.75           H
ATOM   1326 HE21 GLN A 125     -13.037  25.556  29.890  1.00 25.33           H
ATOM   1327 HE22 GLN A 125     -14.241  26.330  30.303  1.00 25.33           H
HETATM 8346  O   HOH A 733     -12.235  24.120  29.322  1.00 43.71           O
"""

# 10QF Tyr 120, Tyr 454 and HOH 719 with H. HH and the water O overlap by 0.61 A, and Tyr 120
# claims part of the circle of their deepest H-bond dots.
tyr_str = """\
ATOM   1236  N   TYR A 120      -7.408  42.393  31.364  1.00 19.21           N
ATOM   1237  CA  TYR A 120      -6.512  42.405  30.227  1.00 20.52           C
ATOM   1238  C   TYR A 120      -5.306  41.567  30.587  1.00 20.37           C
ATOM   1239  O   TYR A 120      -4.852  41.639  31.719  1.00 22.06           O
ATOM   1240  CB  TYR A 120      -6.141  43.837  29.858  1.00 21.75           C
ATOM   1241  CG  TYR A 120      -5.318  43.906  28.615  1.00 22.15           C
ATOM   1242  CD1 TYR A 120      -3.955  43.705  28.687  1.00 23.81           C
ATOM   1243  CD2 TYR A 120      -5.924  44.027  27.365  1.00 24.20           C
ATOM   1244  CE1 TYR A 120      -3.182  43.685  27.537  1.00 26.03           C
ATOM   1245  CE2 TYR A 120      -5.166  43.991  26.208  1.00 25.67           C
ATOM   1246  CZ  TYR A 120      -3.795  43.822  26.306  1.00 27.03           C
ATOM   1247  OH  TYR A 120      -2.963  43.813  25.219  1.00 30.97           O
ATOM   1248  H   TYR A 120      -7.055  42.173  32.117  1.00 19.21           H
ATOM   1249  HA  TYR A 120      -6.923  42.034  29.431  1.00 20.52           H
ATOM   1250  HB2 TYR A 120      -5.628  44.229  30.582  1.00 21.75           H
ATOM   1251  HB3 TYR A 120      -6.953  44.348  29.712  1.00 21.75           H
ATOM   1252  HD1 TYR A 120      -3.551  43.582  29.516  1.00 23.81           H
ATOM   1253  HD2 TYR A 120      -6.846  44.133  27.308  1.00 24.20           H
ATOM   1254  HE1 TYR A 120      -2.260  43.580  27.593  1.00 26.03           H
ATOM   1255  HE2 TYR A 120      -5.572  44.079  25.376  1.00 25.67           H
ATOM   1256  HH  TYR A 120      -3.198  43.211  24.682  1.00 30.97           H
ATOM   6678  N   TYR A 454      -4.927  42.197  14.762  1.00 14.09           N
ATOM   6679  CA  TYR A 454      -4.869  41.787  16.138  1.00 13.46           C
ATOM   6680  C   TYR A 454      -4.449  40.320  16.171  1.00 13.16           C
ATOM   6681  O   TYR A 454      -5.146  39.457  15.630  1.00 12.71           O
ATOM   6682  CB  TYR A 454      -6.242  41.925  16.801  1.00 13.50           C
ATOM   6683  CG  TYR A 454      -6.233  41.420  18.214  1.00 14.04           C
ATOM   6684  CD1 TYR A 454      -5.581  42.122  19.212  1.00 15.34           C
ATOM   6685  CD2 TYR A 454      -6.891  40.243  18.567  1.00 14.33           C
ATOM   6686  CE1 TYR A 454      -5.537  41.642  20.519  1.00 16.25           C
ATOM   6687  CE2 TYR A 454      -6.859  39.753  19.854  1.00 15.79           C
ATOM   6688  CZ  TYR A 454      -6.193  40.464  20.841  1.00 16.01           C
ATOM   6689  OH  TYR A 454      -6.143  39.978  22.115  1.00 16.95           O
ATOM   6690  H   TYR A 454      -5.429  41.702  14.270  1.00 14.09           H
ATOM   6691  HA  TYR A 454      -4.244  42.340  16.633  1.00 13.46           H
ATOM   6692  HB2 TYR A 454      -6.498  42.861  16.814  1.00 13.50           H
ATOM   6693  HB3 TYR A 454      -6.892  41.410  16.298  1.00 13.50           H
ATOM   6694  HD1 TYR A 454      -5.165  42.928  19.007  1.00 15.34           H
ATOM   6695  HD2 TYR A 454      -7.364  39.776  17.916  1.00 14.33           H
ATOM   6696  HE1 TYR A 454      -5.069  42.110  21.173  1.00 16.25           H
ATOM   6697  HE2 TYR A 454      -7.281  38.950  20.060  1.00 15.79           H
ATOM   6698  HH  TYR A 454      -6.109  40.613  22.664  1.00 16.95           H
HETATM 8332  O   HOH A 719      -4.709  41.168  23.722  1.00 24.69           O
"""

SYMMETRY = crystal.symmetry((50, 50, 50, 90, 90, 90), "P 1")
ORIENTED = ["oriented_contact_dots=True"]

def hierarchy(lines):
  return iotbx.pdb.input(source_info=None, lines=lines).construct_hierarchy()

def with_water():
  return hierarchy(pdb_str_h.replace("END\n", water_line + "END\n"))

def rotated(h, axis, angle):
  h = h.deep_copy()
  xyz = h.atoms().extract_xyz()
  r = matrix.col(axis).axis_and_angle_as_r3_rotation_matrix(angle, deg=True)
  c = matrix.col(xyz.mean())
  h.atoms().set_xyz((r.elems * (xyz - c.elems)) + c.elems)
  return h

class contacts(object):
  """The smallest dot gap of each (source id, target id) of a probe2 run, the gap on the line of
  their centres, and which pairs have dots of each interaction type."""
  def __init__(self, h, args):
    parser = iotbx.cli_parser.CCTBXParser(program_class=probe2.Program, logger=null_out())
    parser.parse_args(args + ["output.write_files=False", "output.contact_records=True",
                              "ignore_lack_of_explicit_hydrogens=True"])
    model = fresh_model(h, SYMMETRY)
    dm = DataManager()
    dm.add_model("model", model)
    p2 = probe2.Program(dm, parser.working_phil.extract(), master_phil=parser.master_phil,
                        logger=null_out())
    p2.overrideModel(model)
    p2.run()
    import mmtbx_probe_ext as probeExt
    radius = lambda a: p2._extraAtomInfo.getMappingFor(a).vdwRadius
    self.gap, self.axis, self.types = {}, {}, {}
    for atomClass, itype, s, t, count, gap, loc in clashscore2.contact_record_runs(p2):
      k = (s.id_str(), t.id_str())
      self.gap[k] = min(gap, self.gap.get(k, gap))
      self.types.setdefault(k, set()).add(probeExt.DotScorer.interaction_type_short_name(itype))
      self.axis[k] = s.distance(t) - radius(s) - radius(t)

  def pairs(self, below=0):
    """The pairs with a gap under below and no H-bond dots, whose gaps are not comparable across
    modes near the too-close cutoff."""
    return set(k for k, g in self.gap.items() if g < below and "hb" not in self.types[k])

def exercise_exact_depth():
  # Nothing trims the line between these, so the deepest dot is on it.
  oriented, default = contacts(with_water(), ORIENTED), contacts(with_water(), [])
  for k in (('pdb=" O   HOH A 248 "', 'pdb=" CG2 VAL A  27 "'),
            ('pdb=" O   HOH A 250 "', 'pdb=" O   THR A  28 "')):
    assert abs(oriented.gap[k] - oriented.axis[k]) < 1.e-6, (k, oriented.gap[k], oriented.axis[k])
    assert default.gap[k] > oriented.gap[k] + 0.005, (k, default.gap[k], oriented.gap[k])
  for k in oriented.pairs(0.5):
    assert oriented.gap[k] >= oriented.axis[k] - 1.e-6, (k, oriented.gap[k], oriented.axis[k])

def exercise_dense_sampling():
  # Default dots at a high density approach the exact gap from above, checking independently the
  # searches for trimmed and claimed points. A pair's dots shrink to a point as its gap nears the
  # probe diameter, so the pair sets are compared below 0.35.
  found = {}
  for name, h in (("water", with_water()), ("asn", hierarchy(asn_str)),
                  ("corner", hierarchy(corner_str))):
    oriented, dense = contacts(h, ORIENTED), contacts(h, ["probe.density=4096"])
    assert oriented.pairs(0.35) <= set(dense.gap) and dense.pairs(0.35) <= set(oriented.gap), (
      name, oriented.pairs(0.35) ^ dense.pairs(0.35))
    for k in oriented.pairs(0.5) & dense.pairs(0.5):
      assert oriented.gap[k] < dense.gap[k] + 0.002, (name, k, oriented.gap[k], dense.gap[k])
    for k in oriented.pairs() & dense.pairs():
      assert oriented.gap[k] > dense.gap[k] - 0.01, (name, k, oriented.gap[k], dense.gap[k])
    found[name] = oriented
  n_nd2 = ('pdb=" N   ASN B 231 "', 'pdb=" ND2 ASN B 231 "')
  assert abs(found["asn"].gap[n_nd2] + 0.706) < 0.001, found["asn"].gap[n_nd2]
  assert abs(found["asn"].gap[n_nd2[::-1]] + 0.752) < 0.001, found["asn"].gap[n_nd2[::-1]]
  assert n_nd2 not in contacts(hierarchy(asn_str), []).gap
  n_c = ('pdb=" N   ASN A 162 "', 'pdb=" C   TYR A 160 "')
  assert abs(found["corner"].gap[n_c] + 0.148) < 0.001, found["corner"].gap[n_c]

def exercise_rotation():
  turns = [((1, 2, 3), 37), ((-2, 1, 0.5), 113), ((0, 1, -1), 251)]
  for h in (with_water(), hierarchy(asn_str), hierarchy(corner_str), hierarchy(gln_str)):
    for args, stable in ((ORIENTED, True), ([], False)):
      base = contacts(h, args).gap
      worst = 0
      for axis, angle in turns:
        gap = contacts(rotated(h, axis, angle), args).gap
        if stable:
          assert set(gap) == set(base)
        worst = max([worst] + [abs(gap[k] - base[k]) for k in set(gap) & set(base)])
      assert (worst < 1.e-5) if stable else (worst > 0.005), (args, worst)

def exercise_hydrogen_bond_cutoff():
  # The Phantom Hydrogen sits at exactly the cutoff; rounding must not make that dot a clash.
  oriented = contacts(with_water(), ORIENTED)
  pairs = [k for k in oriented.gap if 'HOH A 250' in k[0] + k[1] and 'THR A  28' in k[0] + k[1]
           and any(i.startswith('pdb=" H') for i in k)]
  assert len(pairs) == 2, pairs
  for k in pairs:
    assert oriented.types[k] == set(["hb"]), (k, oriented.types[k])
    assert abs(oriented.gap[k] + 0.6) < 1.e-6, (k, oriented.gap[k])

def exercise_too_close_hydrogen_bond():
  # The dots are warped to put one on that circle, on the ray where the circle was found, so
  # the deepest H-bond dot is at the cutoff.
  for lines, k in ((gln_str, ('pdb=" O   HOH A 733 "', 'pdb="HE21 GLN A 125 "')),
                   (tyr_str, ('pdb=" O   HOH A 719 "', 'pdb=" HH  TYR A 454 "'))):
    oriented = contacts(hierarchy(lines), ORIENTED)
    for pair in (k, k[::-1]):
      assert oriented.types[pair] == set(["hb", "so"]), (pair, oriented.types[pair])
      assert abs(oriented.gap[pair] + 0.6) < 2.e-6, (pair, oriented.gap[pair])

def exercise_clashscore2():
  # clashscore2 passes the option to probe2: the Asn N/ND2 overlap default dots miss is a clash.
  def n_nd2(**kwds):
    dm = DataManager()
    dm.add_model("model", fresh_model(hierarchy(asn_str), SYMMETRY))
    params = iotbx.phil.parse(Helpers.probe_phil_parameters).extract()
    cs = clashscore2.clashscore2(probe_parameters=params.probe, data_manager=dm,
                                 keep_hydrogens=True, out=null_out(), **kwds)
    return [r.overlap for r in cs.results
            if sorted((str(a.resseq).strip(), a.name.strip()) for a in r.atoms_info)
            == [("231", "N"), ("231", "ND2")]]
  assert n_nd2() == []
  found = n_nd2(oriented_contact_dots=True)
  assert len(found) == 1 and abs(found[0] + 0.752) < 0.001, found

if (__name__ == "__main__"):
  if (libtbx.env.has_module("probe")):
    t0 = time.time()
    exercise_exact_depth()
    exercise_dense_sampling()
    exercise_rotation()
    exercise_hydrogen_bond_cutoff()
    exercise_too_close_hydrogen_bond()
    exercise_clashscore2()
    print("OK. Time: %8.3f" % (time.time() - t0))
  else:
    print("Skipping tst_probe2_oriented_dots: probe not configured")
