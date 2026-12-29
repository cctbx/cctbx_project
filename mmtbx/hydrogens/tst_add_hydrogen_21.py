"""
Negative controls for tst_add_hydrogen_20.py. exclude_H_on_esterified_O() counts
the heavy neighbours of an O by residue group and atom name: the same atom in
two conformers is one neighbour, another atom is a second one whatever its
altloc letters. So an O bonded to a second atom is an ester or an ether and keeps
no H, also if that atom has other letters than the H copies. The mirror of
tst_add_hydrogen_20 on RNA: a blank 3' O on C3' A/B keeps its H.
Fragments: 1rrr A 2-3 with A 3 in A/B (A 2 with its base in A/B), 4d3w NGA B 1
with C6, O6 in A/B and GAL B 2 in A/B. A 2 is called AMP where O3' is bonded to
P: the polymer dictionary and the 3' end rule never offer an HO3' that bonds to
P, the AMP dictionary does, and only exclude_H_on_esterified_O() takes it away.
Nucleotides whose dictionary has * names (GTP, GDP, GSP, 2GP of the old monomer
library) in a model with ' names: the added H are named with ' and keep their
restraints; the test_star_* tests.
"""
import os
import iotbx.cif
import iotbx.pdb
import libtbx.load_env
import mmtbx.model
from libtbx.utils import null_out
from scitbx import matrix
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.monomer_library import server

pdb_rna = """\
CRYST1   80.000   80.000   80.000  90.00  90.00  90.00 P 1
ATOM     21  P     A A   2      10.342  -5.036   5.198  1.00  0.00           P
ATOM     22  OP1   A A   2      11.732  -5.326   5.616  1.00  0.00           O
ATOM     23  OP2   A A   2       9.245  -5.144   6.185  1.00  0.00           O
ATOM     24  O5'   A A   2      10.301  -3.545   4.582  1.00  0.00           O
ATOM     25  C5'   A A   2      11.387  -2.992   3.859  1.00  0.00           C
ATOM     26  C4'   A A   2      11.046  -1.560   3.437  1.00  0.00           C
ATOM     27  O4'   A A   2       9.807  -1.514   2.753  1.00  0.00           O
ATOM     28  C3'   A A   2      10.900  -0.617   4.629  1.00  0.00           C
ATOM     29  O3'   A A   2      12.167  -0.168   5.083  1.00  0.00           O
ATOM     30  C2'   A A   2      10.048   0.493   4.017  1.00  0.00           C
ATOM     31  O2'   A A   2      10.862   1.442   3.353  1.00  0.00           O
ATOM     32  C1'   A A   2       9.217  -0.242   2.962  1.00  0.00           C
ATOM     33  N9 A  A A   2       7.794  -0.369   3.344  0.60  0.00           N
ATOM     33  N9 B  A A   2       7.894  -0.369   3.344  0.40  0.00           N
ATOM     34  C8 A  A A   2       7.080  -1.486   3.707  0.60  0.00           C
ATOM     34  C8 B  A A   2       7.180  -1.486   3.707  0.40  0.00           C
ATOM     35  N7 A  A A   2       5.798  -1.279   3.832  0.60  0.00           N
ATOM     35  N7 B  A A   2       5.898  -1.279   3.832  0.40  0.00           N
ATOM     36  C5 A  A A   2       5.646   0.067   3.520  0.60  0.00           C
ATOM     36  C5 B  A A   2       5.746   0.067   3.520  0.40  0.00           C
ATOM     37  C6 A  A A   2       4.521   0.913   3.401  0.60  0.00           C
ATOM     37  C6 B  A A   2       4.621   0.913   3.401  0.40  0.00           C
ATOM     38  N6 A  A A   2       3.267   0.490   3.594  0.60  0.00           N
ATOM     38  N6 B  A A   2       3.367   0.490   3.594  0.40  0.00           N
ATOM     39  N1 A  A A   2       4.723   2.204   3.071  0.60  0.00           N
ATOM     39  N1 B  A A   2       4.823   2.204   3.071  0.40  0.00           N
ATOM     40  C2 A  A A   2       5.965   2.631   2.857  0.60  0.00           C
ATOM     40  C2 B  A A   2       6.065   2.631   2.857  0.40  0.00           C
ATOM     41  N3 A  A A   2       7.096   1.935   2.908  0.60  0.00           N
ATOM     41  N3 B  A A   2       7.196   1.935   2.908  0.40  0.00           N
ATOM     42  C4 A  A A   2       6.863   0.637   3.246  0.60  0.00           C
ATOM     42  C4 B  A A   2       6.963   0.637   3.246  0.40  0.00           C
ATOM     43  P  A  A A   3      12.341   0.647   6.465  0.60  0.00           P
ATOM     43  P  B  A A   3      12.441   0.647   6.465  0.40  0.00           P
ATOM     44  OP1A  A A   3      13.769   1.006   6.611  0.60  0.00           O
ATOM     44  OP1B  A A   3      13.869   1.006   6.611  0.40  0.00           O
ATOM     45  OP2A  A A   3      11.662  -0.117   7.534  0.60  0.00           O
ATOM     45  OP2B  A A   3      11.762  -0.117   7.534  0.40  0.00           O
ATOM     46  O5'A  A A   3      11.514   2.005   6.194  0.60  0.00           O
ATOM     46  O5'B  A A   3      11.614   2.005   6.194  0.40  0.00           O
ATOM     47  C5'A  A A   3      10.977   2.765   7.257  0.60  0.00           C
ATOM     47  C5'B  A A   3      11.077   2.765   7.257  0.40  0.00           C
ATOM     48  C4'A  A A   3      10.049   3.851   6.701  0.60  0.00           C
ATOM     48  C4'B  A A   3      10.149   3.851   6.701  0.40  0.00           C
ATOM     49  O4'A  A A   3       9.026   3.266   5.913  0.60  0.00           O
ATOM     49  O4'B  A A   3       9.126   3.266   5.913  0.40  0.00           O
ATOM     50  C3'A  A A   3       9.295   4.550   7.828  0.60  0.00           C
ATOM     50  C3'B  A A   3       9.395   4.550   7.828  0.40  0.00           C
ATOM     51  O3'   A A   3      10.040   5.574   8.463  1.00  0.00           O
ATOM     52  C2'A  A A   3       8.080   5.100   7.082  0.60  0.00           C
ATOM     52  C2'B  A A   3       8.180   5.100   7.082  0.40  0.00           C
ATOM     53  O2'A  A A   3       8.371   6.366   6.525  0.60  0.00           O
ATOM     53  O2'B  A A   3       8.471   6.366   6.525  0.40  0.00           O
ATOM     54  C1'A  A A   3       7.886   4.109   5.931  0.60  0.00           C
ATOM     54  C1'B  A A   3       7.986   4.109   5.931  0.40  0.00           C
ATOM     55  N9 A  A A   3       6.637   3.330   6.084  0.60  0.00           N
ATOM     55  N9 B  A A   3       6.737   3.330   6.084  0.40  0.00           N
ATOM     56  C8 A  A A   3       6.473   1.983   6.295  0.60  0.00           C
ATOM     56  C8 B  A A   3       6.573   1.983   6.295  0.40  0.00           C
ATOM     57  N7 A  A A   3       5.227   1.602   6.366  0.60  0.00           N
ATOM     57  N7 B  A A   3       5.327   1.602   6.366  0.40  0.00           N
ATOM     58  C5 A  A A   3       4.509   2.773   6.143  0.60  0.00           C
ATOM     58  C5 B  A A   3       4.609   2.773   6.143  0.40  0.00           C
ATOM     59  C6 A  A A   3       3.130   3.053   6.015  0.60  0.00           C
ATOM     59  C6 B  A A   3       3.230   3.053   6.015  0.40  0.00           C
ATOM     60  N6 A  A A   3       2.183   2.119   6.151  0.60  0.00           N
ATOM     60  N6 B  A A   3       2.283   2.119   6.151  0.40  0.00           N
ATOM     61  N1 A  A A   3       2.754   4.315   5.725  0.60  0.00           N
ATOM     61  N1 B  A A   3       2.854   4.315   5.725  0.40  0.00           N
ATOM     62  C2 A  A A   3       3.691   5.248   5.573  0.60  0.00           C
ATOM     62  C2 B  A A   3       3.791   5.248   5.573  0.40  0.00           C
ATOM     63  N3 A  A A   3       5.012   5.114   5.663  0.60  0.00           N
ATOM     63  N3 B  A A   3       5.112   5.114   5.663  0.40  0.00           N
ATOM     64  C4 A  A A   3       5.362   3.831   5.950  0.60  0.00           C
ATOM     64  C4 B  A A   3       5.462   3.831   5.950  0.40  0.00           C
END
"""

pdb_glycan = """\
CRYST1   67.843   26.790   30.439  90.00  90.00  90.00 P 1
HETATM  110  C1  NGA B   1      52.184  16.633  15.213  1.00 10.82           C
HETATM  111  C2  NGA B   1      51.328  15.445  15.648  1.00 10.31           C
HETATM  112  C3  NGA B   1      50.232  15.929  16.563  1.00  9.54           C
HETATM  113  C4  NGA B   1      50.840  16.728  17.712  1.00 10.02           C
HETATM  114  C5  NGA B   1      51.754  17.850  17.194  1.00 10.27           C
HETATM  115  C6 ANGA B   1      52.419  18.596  18.349  0.60 10.78           C
HETATM  115  C6 BNGA B   1      52.519  18.596  18.349  0.40 10.78           C
HETATM  116  C7  NGA B   1      51.064  13.601  14.053  1.00 10.97           C
HETATM  117  C8  NGA B   1      50.412  13.261  12.752  1.00 11.18           C
HETATM  118  N2  NGA B   1      50.777  14.837  14.457  1.00 10.28           N
HETATM  119  O1  NGA B   1      53.223  16.116  14.399  1.00 13.50           O
HETATM  120  O3  NGA B   1      49.470  14.809  17.068  1.00  7.48           O
HETATM  121  O4  NGA B   1      51.582  15.870  18.572  1.00 10.21           O
HETATM  122  O5  NGA B   1      52.747  17.304  16.339  1.00 10.70           O
HETATM  123  O6 ANGA B   1      52.951  19.847  17.881  0.60 11.05           O
HETATM  123  O6 BNGA B   1      53.051  19.847  17.881  0.40 11.05           O
HETATM  124  O7  NGA B   1      51.809  12.830  14.679  1.00 12.42           O
HETATM  140  C1 AGAL B   2      48.317  14.425  16.335  0.60  7.03           C
HETATM  141  C2 AGAL B   2      47.709  13.209  17.044  0.60  6.63           C
HETATM  142  C3 AGAL B   2      46.407  12.813  16.374  0.60  6.30           C
HETATM  143  C4 AGAL B   2      45.528  14.023  16.145  0.60  6.50           C
HETATM  144  C5 AGAL B   2      46.290  15.197  15.510  0.60  6.90           C
HETATM  145  C6 AGAL B   2      45.452  16.426  15.354  0.60  7.16           C
HETATM  146  O2 AGAL B   2      48.594  12.104  17.056  0.60  6.77           O
HETATM  147  O3 AGAL B   2      45.706  11.865  17.180  0.60  6.72           O
HETATM  148  O4 AGAL B   2      44.917  14.359  17.391  0.60  6.48           O
HETATM  149  O5 AGAL B   2      47.392  15.490  16.361  0.60  6.90           O
HETATM  150  O6 AGAL B   2      46.180  17.431  14.607  0.60  8.08           O
HETATM  140  C1 BGAL B   2      48.467  14.425  16.335  0.40  7.03           C
HETATM  141  C2 BGAL B   2      47.859  13.209  17.044  0.40  6.63           C
HETATM  142  C3 BGAL B   2      46.557  12.813  16.374  0.40  6.30           C
HETATM  143  C4 BGAL B   2      45.678  14.023  16.145  0.40  6.50           C
HETATM  144  C5 BGAL B   2      46.440  15.197  15.510  0.40  6.90           C
HETATM  145  C6 BGAL B   2      45.602  16.426  15.354  0.40  7.16           C
HETATM  146  O2 BGAL B   2      48.744  12.104  17.056  0.40  6.77           O
HETATM  147  O3 BGAL B   2      45.856  11.865  17.180  0.40  6.72           O
HETATM  148  O4 BGAL B   2      45.067  14.359  17.391  0.40  6.48           O
HETATM  149  O5 BGAL B   2      47.542  15.490  16.361  0.40  6.90           O
HETATM  150  O6 BGAL B   2      46.330  17.431  14.607  0.40  8.08           O
END
"""

# GTP A 501 and GDP B 506 of 8jjc; GSP and 2GP: the ideal sites of the CCD
pdb_star_dict = """\
CRYST1  200.000  200.000  200.000  90.00  90.00  90.00 P 1
HETATM    1  PG  GTP A 501      26.956  73.375  46.080  1.00 54.25           P
HETATM    2  O1G GTP A 501      27.913  74.178  45.233  1.00 54.75           O
HETATM    3  O2G GTP A 501      25.532  73.670  45.670  1.00 55.70           O
HETATM    4  O3G GTP A 501      27.227  71.898  45.927  1.00 53.59           O
HETATM    5  O3B GTP A 501      27.181  73.808  47.612  1.00 53.69           O
HETATM    6  PB  GTP A 501      26.338  75.049  48.188  1.00 53.76           P
HETATM    7  O1B GTP A 501      26.657  76.299  47.403  1.00 54.92           O
HETATM    8  O2B GTP A 501      26.588  75.231  49.666  1.00 53.15           O
HETATM    9  O3A GTP A 501      24.831  74.567  47.892  1.00 54.09           O
HETATM   10  PA  GTP A 501      23.603  74.882  48.881  1.00 53.55           P
HETATM   11  O1A GTP A 501      22.544  75.626  48.103  1.00 53.61           O
HETATM   12  O2A GTP A 501      24.039  75.648  50.107  1.00 52.98           O
HETATM   13  O5' GTP A 501      23.049  73.421  49.272  1.00 53.46           O
HETATM   14  C5' GTP A 501      21.681  73.207  49.541  1.00 53.47           C
HETATM   15  C4' GTP A 501      21.479  73.261  51.048  1.00 53.48           C
HETATM   16  O4' GTP A 501      21.996  74.493  51.529  1.00 53.09           O
HETATM   17  C3' GTP A 501      20.013  73.184  51.467  1.00 54.47           C
HETATM   18  O3' GTP A 501      19.679  71.901  51.921  1.00 56.07           O
HETATM   19  C2' GTP A 501      19.881  74.216  52.578  1.00 53.29           C
HETATM   20  O2' GTP A 501      19.946  73.596  53.839  1.00 53.08           O
HETATM   21  C1' GTP A 501      21.056  75.159  52.357  1.00 52.92           C
HETATM   22  N9  GTP A 501      20.607  76.374  51.659  1.00 52.87           N
HETATM   23  C8  GTP A 501      20.777  76.608  50.321  1.00 52.82           C
HETATM   24  N7  GTP A 501      20.244  77.812  50.020  1.00 53.01           N
HETATM   25  C5  GTP A 501      19.735  78.350  51.148  1.00 52.95           C
HETATM   26  C6  GTP A 501      19.088  79.553  51.390  1.00 53.98           C
HETATM   27  O6  GTP A 501      18.892  80.345  50.472  1.00 54.96           O
HETATM   28  N1  GTP A 501      18.665  79.851  52.667  1.00 53.71           N
HETATM   29  C2  GTP A 501      18.889  78.954  53.692  1.00 52.52           C
HETATM   30  N2  GTP A 501      18.480  79.244  54.923  1.00 52.71           N
HETATM   31  N3  GTP A 501      19.534  77.759  53.444  1.00 52.11           N
HETATM   32  C4  GTP A 501      19.953  77.458  52.190  1.00 52.62           C
HETATM   33  PB  GDP B 506      18.396  49.080  15.842  1.00 51.04           P
HETATM   34  O1B GDP B 506      18.789  48.044  14.817  1.00 50.18           O
HETATM   35  O2B GDP B 506      19.638  49.636  16.496  1.00 49.81           O
HETATM   36  O3B GDP B 506      17.631  50.192  15.169  1.00 53.44           O
HETATM   37  O3A GDP B 506      17.481  48.395  16.972  1.00 51.80           O
HETATM   38  PA  GDP B 506      15.927  48.053  16.738  1.00 53.42           P
HETATM   39  O1A GDP B 506      15.670  47.558  15.335  1.00 53.99           O
HETATM   40  O2A GDP B 506      15.103  49.281  17.038  1.00 53.98           O
HETATM   41  O5' GDP B 506      15.663  46.900  17.835  1.00 52.59           O
HETATM   42  C5' GDP B 506      14.416  46.216  17.962  1.00 53.53           C
HETATM   43  C4' GDP B 506      14.015  46.267  19.429  1.00 53.33           C
HETATM   44  O4' GDP B 506      14.044  47.644  19.827  1.00 53.01           O
HETATM   45  C3' GDP B 506      12.618  45.733  19.720  1.00 54.57           C
HETATM   46  O3' GDP B 506      12.681  44.600  20.582  1.00 54.79           O
HETATM   47  C2' GDP B 506      11.857  46.855  20.410  1.00 54.04           C
HETATM   48  O2' GDP B 506      11.587  46.540  21.776  1.00 53.73           O
HETATM   49  C1' GDP B 506      12.768  48.071  20.317  1.00 53.18           C
HETATM   50  N9  GDP B 506      12.188  49.059  19.381  1.00 53.11           N
HETATM   51  C8  GDP B 506      12.391  49.094  18.051  1.00 53.82           C
HETATM   52  N7  GDP B 506      11.712  50.126  17.487  1.00 54.09           N
HETATM   53  C5  GDP B 506      11.059  50.764  18.472  1.00 53.39           C
HETATM   54  C6  GDP B 506      10.162  51.935  18.572  1.00 53.65           C
HETATM   55  O6  GDP B 506       9.843  52.590  17.557  1.00 55.16           O
HETATM   56  N1  GDP B 506       9.697  52.266  19.784  1.00 53.61           N
HETATM   57  C2  GDP B 506      10.025  51.575  20.895  1.00 52.97           C
HETATM   58  N2  GDP B 506       9.522  51.965  22.091  1.00 53.32           N
HETATM   59  N3  GDP B 506      10.842  50.495  20.877  1.00 52.65           N
HETATM   60  C4  GDP B 506      11.376  50.056  19.717  1.00 52.88           C
HETATM   61  PG  GSP C   1      98.974  99.516 106.915  1.00 20.00           P
HETATM   62  O3B GSP C   1      98.985  98.802 105.472  1.00 20.00           O
HETATM   63  S1G GSP C   1      98.228 101.216 106.761  1.00 20.00           S
HETATM   64  O2G GSP C   1      98.100  98.637 107.942  1.00 20.00           O
HETATM   65  O3G GSP C   1     100.482  99.640 107.463  1.00 20.00           O
HETATM   66  PB  GSP C   1      99.872  99.730 104.500  1.00 20.00           P
HETATM   67  O1B GSP C   1      99.265 101.076 104.415  1.00 20.00           O
HETATM   68  O2B GSP C   1     101.365  99.850 105.089  1.00 20.00           O
HETATM   69  PA  GSP C   1     100.823 100.046 102.117  1.00 20.00           P
HETATM   70  O1A GSP C   1     100.201 101.388 102.069  1.00 20.00           O
HETATM   71  O2A GSP C   1     102.300 100.161 102.746  1.00 20.00           O
HETATM   72  O3A GSP C   1      99.926  99.072 103.031  1.00 20.00           O
HETATM   73  O5' GSP C   1     100.919  99.446 100.627  1.00 20.00           O
HETATM   74  C5' GSP C   1     101.724 100.350  99.869  1.00 20.00           C
HETATM   75  C4' GSP C   1     101.857  99.836  98.434  1.00 20.00           C
HETATM   76  O4' GSP C   1     100.559  99.764  97.804  1.00 20.00           O
HETATM   77  C3' GSP C   1     102.659 100.836  97.573  1.00 20.00           C
HETATM   78  O3' GSP C   1     104.023 100.424  97.466  1.00 20.00           O
HETATM   79  C2' GSP C   1     101.965 100.783  96.191  1.00 20.00           C
HETATM   80  O2' GSP C   1     102.881 100.339  95.188  1.00 20.00           O
HETATM   81  C1' GSP C   1     100.825  99.760  96.385  1.00 20.00           C
HETATM   82  N9  GSP C   1      99.634 100.176  95.642  1.00 20.00           N
HETATM   83  C8  GSP C   1      98.639 100.989  96.102  1.00 20.00           C
HETATM   84  N7  GSP C   1      97.737 101.148  95.178  1.00 20.00           N
HETATM   85  C5  GSP C   1      98.098 100.451  94.074  1.00 20.00           C
HETATM   86  C6  GSP C   1      97.520 100.259  92.797  1.00 20.00           C
HETATM   87  O6  GSP C   1      96.461 100.788  92.505  1.00 20.00           O
HETATM   88  N1  GSP C   1      98.173  99.481  91.907  1.00 20.00           N
HETATM   89  C2  GSP C   1      99.354  98.890  92.246  1.00 20.00           C
HETATM   90  N2  GSP C   1      99.992  98.100  91.323  1.00 20.00           N
HETATM   91  N3  GSP C   1      99.902  99.060  93.428  1.00 20.00           N
HETATM   92  C4  GSP C   1      99.315  99.823  94.359  1.00 20.00           C
HETATM   93  P   2GP D   1     142.565 100.512 100.405  1.00 20.00           P
HETATM   94  O1P 2GP D   1     142.875 101.655 101.292  1.00 20.00           O
HETATM   95  O2P 2GP D   1     143.933  99.785  99.969  1.00 20.00           O
HETATM   96  O3P 2GP D   1     141.797 101.045  99.094  1.00 20.00           O
HETATM   97  O5' 2GP D   1     136.829  99.373 104.536  1.00 20.00           O
HETATM   98  C5' 2GP D   1     138.098 100.021 104.426  1.00 20.00           C
HETATM   99  C4' 2GP D   1     138.887  99.405 103.269  1.00 20.00           C
HETATM  100  O4' 2GP D   1     138.184  99.596 102.023  1.00 20.00           O
HETATM  101  C3' 2GP D   1     140.231 100.141 103.080  1.00 20.00           C
HETATM  102  O3' 2GP D   1     141.290  99.421 103.714  1.00 20.00           O
HETATM  103  C2' 2GP D   1     140.434 100.167 101.547  1.00 20.00           C
HETATM  104  O2' 2GP D   1     141.626  99.466 101.188  1.00 20.00           O
HETATM  105  C1' 2GP D   1     139.186  99.446 100.993  1.00 20.00           C
HETATM  106  N9  2GP D   1     138.739 100.080  99.752  1.00 20.00           N
HETATM  107  C8  2GP D   1     137.868 101.125  99.647  1.00 20.00           C
HETATM  108  N7  2GP D   1     137.697 101.433  98.394  1.00 20.00           N
HETATM  109  C5  2GP D   1     138.445 100.606  97.623  1.00 20.00           C
HETATM  110  C6  2GP D   1     138.650 100.477  96.230  1.00 20.00           C
HETATM  111  O6  2GP D   1     138.083 101.216  95.443  1.00 20.00           O
HETATM  112  N1  2GP D   1     139.494  99.517  95.792  1.00 20.00           N
HETATM  113  C2  2GP D   1     140.117  98.692  96.679  1.00 20.00           C
HETATM  114  N2  2GP D   1     140.964  97.722  96.206  1.00 20.00           N
HETATM  115  N3  2GP D   1     139.936  98.802  97.976  1.00 20.00           N
HETATM  116  C4  2GP D   1     139.119  99.733  98.484  1.00 20.00           C
"""

# the H of GTP A 501 in the file, none on C5'
gtp_file_h = """\
HETATM  117  H4' GTP A 501      21.995  72.397  51.468  1.00 64.23           H
HETATM  118  H3' GTP A 501      19.334  73.378  50.637  1.00 65.41           H
HETATM  119 HO3' GTP A 501      19.574  71.917  52.896  1.00 67.33           H
HETATM  120  H2' GTP A 501      18.926  74.742  52.560  1.00 63.99           H
HETATM  121 HO2' GTP A 501      20.817  73.780  54.249  1.00 63.74           H
HETATM  122  H1' GTP A 501      21.482  75.427  53.323  1.00 63.55           H
HETATM  123  H8  GTP A 501      21.262  75.934  49.614  1.00 63.43           H
HETATM  124  HN1 GTP A 501      18.178  80.750  52.859  1.00 64.50           H
HETATM  125 HN21 GTP A 501      18.643  78.588  55.680  1.00 63.30           H
HETATM  126 HN22 GTP A 501      18.005  80.123  55.106  1.00 63.30           H
"""

def blank_residue(pdb_str, resseq):
  '''Residue resseq in conformer A alone, written blank at full occupancy.'''
  result = []
  for l in pdb_str.splitlines():
    if l[:6] in ('ATOM  ', 'HETATM') and l[22:26].strip() == resseq:
      if l[16] == 'B': continue
      if l[16] == 'A': l = l[:16] + ' ' + l[17:54] + '  1.00' + l[60:]
    result.append(l)
  return '\n'.join(result) + '\n'

def as_amp(pdb_str):
  '''Residue 2 of pdb_rna as AMP.'''
  return ''.join((l[:17] + 'AMP' + l[20:]
    if l[:4] == 'ATOM' and l[22:26].strip() == '2' else l) + '\n'
    for l in pdb_str.splitlines())

def other_letters(pdb_str, resseq_o, name_c, resseq_p):
  '''
  Own atom name_c in A and B (B 0.1 A off), residue resseq_p from A/B to C/D,
  as if the partner of the blank O had been built apart from its own residue.
  '''
  result = []
  for l in pdb_str.splitlines():
    if l[:6] in ('ATOM  ', 'HETATM'):
      if l[22:26].strip() == resseq_p and l[16] in 'AB':
        l = l[:16] + {'A':'C', 'B':'D'}[l[16]] + l[17:]
      if l[22:26].strip() == resseq_o and l[12:16].strip() == name_c:
        result.append(l[:16] + 'A' + l[17:54] + '  0.60' + l[60:])
        x = float(l[30:38]) + 0.1
        l = l[:16] + 'B' + l[17:30] + '%8.3f' % x + l[38:54] + '  0.40' + l[60:]
    result.append(l)
  return '\n'.join(result) + '\n'

def placed(pdb_str, **kw):
  '''H as (resseq, name, altloc) after placement.'''
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=pdb_str.splitlines()),
    stop_for_unknowns = False, log = null_out())
  obj = reduce_hydrogen.place_hydrogens(model = model, **kw)
  obj.run()
  return [
    (a.parent().parent().resseq.strip(), a.name.strip(), a.parent().altloc)
    for a in obj.get_model().get_hierarchy().atoms()
    if a.element.strip() == 'H']

def test_nucleotide_o3_with_split_p():
  # O3' of AMP 2: C3' and P of A 3 (A and B), two atoms. HO2' keeps its H.
  for pdb_str in (pdb_rna, blank_residue(pdb_rna, '2')):
    hs = placed(as_amp(pdb_str))
    assert [h for h in hs if h[:2] == ('2', "HO3'")] == [], hs
    assert [h for h in hs if h[:2] == ('2', "HO2'")] != [], hs

def test_glycosidic_o_with_split_c1():
  # O3 of NGA 1: C3 and C1 of GAL 2 (A and B), two atoms, C6 split or not.
  # exclude_H_on_links() removes this H too, so this guards the result only.
  for pdb_str in (pdb_glycan, blank_residue(pdb_glycan, '1')):
    hs = placed(pdb_str)
    assert [h for h in hs if h[:2] == ('1', 'HO3')] == [], hs
    assert [h for h in hs if h[:2] == ('1', 'HO4')] != [], hs

def test_partner_with_other_letters():
  # O bonded to C A/B of its own residue and to the next residue in C/D; the H
  # copies are in A and B. Not per altloc: H A sees C A alone and H would stay.
  # Here exclude_H_on_links() leaves the H: a link H is judged per conformer.
  for pdb_str in (pdb_rna, blank_residue(pdb_rna, '2')):
    hs = placed(as_amp(other_letters(pdb_str, '2', "C3'", '3')))
    assert [h for h in hs if h[:2] == ('2', "HO3'")] == [], hs
    assert [h for h in hs if h[:2] == ('2', "HO2'")] != [], hs
  for pdb_str in (pdb_glycan, blank_residue(pdb_glycan, '1')):
    hs = placed(other_letters(pdb_str, '1', 'C3', '2'))
    assert [h for h in hs if h[:2] == ('1', 'HO3')] == [], hs
    assert [h for h in hs if h[:2] == ('1', 'HO4')] != [], hs

def test_rna_terminal_o3_on_split_c3():
  # C3' A and B are one neighbour, as CZ A and B in tst_add_hydrogen_20
  hs = placed(pdb_rna, na_terminal_h = True)
  assert sorted(h[2] for h in hs if h[:2] == ('3', "HO3'")) == ['A', 'B'], hs

def place_obj(pdb_str, restraint_objects=None, **kw):
  '''The placement, run; it holds the placed model.'''
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=pdb_str.splitlines()),
    restraint_objects = restraint_objects,
    stop_for_unknowns = False, log = null_out())
  obj = reduce_hydrogen.place_hydrogens(model = model, **kw)
  obj.run()
  return obj

def chain_hd(model, chain, altloc=None):
  '''The H and D of a chain (of one altloc).'''
  return [a for a in model.get_hierarchy().atoms()
    if a.element.strip() in ('H', 'D')
    and a.parent().parent().parent().id == chain
    and altloc in (None, a.parent().altloc)]

def bond_names(model):
  '''The bonds as sorted pairs of (chain, altloc, atom name).'''
  grm = model.get_restraints_manager().geometry
  simple, asu = grm.get_all_bond_proxies(sites_cart = model.get_sites_cart())
  atoms = model.get_hierarchy().atoms()
  def key(i):
    a = atoms[i]
    return (a.parent().parent().parent().id, a.parent().altloc, a.name.strip())
  return sorted(
    [tuple(sorted((key(p.i_seqs[0]), key(p.i_seqs[1])))) for p in simple] +
    [tuple(sorted((key(p.i_seq), key(p.j_seq)))) for p in asu])

def interpreted(text, restraint_objects=None):
  '''A new model from text (PDB or mmCIF), with restraints.'''
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=text.splitlines()),
    restraint_objects = restraint_objects,
    stop_for_unknowns = False, log = null_out())
  model.process(make_restraints = True)
  return model

def as_mmcif(model):
  # model_as_mmcif() of the atoms alone: a model with restraints runs reduce
  # and probe for the statistics it writes too. No struct_conn row is lost:
  # these models have none.
  return mmtbx.model.manager(model_input = None,
    pdb_hierarchy = model.get_hierarchy().deep_copy(),
    crystal_symmetry = model.crystal_symmetry(),
    log = null_out()).model_as_mmcif()

def min_h_distance(hs):
  return min([abs(matrix.col(a.xyz) - matrix.col(b.xyz))
    for i, a in enumerate(hs) for b in hs[i+1:]])

def in_chain(pdb_str, chain, new, dx):
  '''The rows of a chain as chain new, moved by dx along x.'''
  return ''.join(
    l[:21] + new + l[22:30] + '%8.3f' % (float(l[30:38]) + dx) + l[38:] + '\n'
    for l in pdb_str.splitlines() if l[:6] == 'HETATM' and l[21] == chain)

def without(pdb_str, chain, names):
  return ''.join(l + '\n' for l in pdb_str.splitlines()
    if not (l[21:22] == chain and l[12:16].strip() in names))

def gtp_alone():
  return ''.join(l + '\n' for l in pdb_star_dict.splitlines()
    if l[:6] != 'HETATM' or l[21] == 'A')

# the H of the old monomer library entries, as written next to C1'
ribose_h = ["H1'", "H2'", "H3'", "H4'", "H5'1", "H5'2", "HO2'", "HO3'"]
star_dict_h = {
  'A': sorted(ribose_h + ['H8', 'HN1', 'HN21', 'HN22']),
  'B': sorted(ribose_h + ['H8', 'HN1', 'HN21', 'HN22']),
  'C': sorted(ribose_h + ['H8', 'HN3', 'HN21', 'HN22', 'HOG2', 'HOG3']),
  'D': sorted(ribose_h + ['H8', 'HN1', 'HN21', 'HN22', "HO5'"])}
star_dict_h['D'].remove("HO2'")
ribose_parent = {"H1'": "C1'", "H2'": "C2'", "H3'": "C3'", "H4'": "C4'",
  "H5'1": "C5'", "H5'2": "C5'", "HO2'": "O2'", "HO3'": "O3'", "HO5'": "O5'"}

def in_chem_data(path):
  return libtbx.env.find_in_repositories(
    relative_path = 'chem_data/' + path, test = os.path.isfile)

once = {}

def mon_lib_objects():
  '''
  The old monomer library entries of GTP, GDP, GSP and 2GP (* names) as
  restraint objects: the tests of the rule read them whatever entry the
  server finds first. None if a file is absent.
  '''
  if 'objects' not in once:
    paths = [in_chem_data('mon_lib/%s/%s.cif' % (code[0].lower(), code))
      for code in ('GTP', 'GDP', 'GSP', '2GP')]
    once['objects'] = None if None in paths else [
      (path, iotbx.cif.reader(file_path = path).model()) for path in paths]
  return once['objects']

def library_gtp_has_star():
  # the GTP that the server finds: an entry with * names?
  comp = server.server().get_comp_comp_id_direct('GTP')
  return comp is not None and any('*' in a.atom_id for a in comp.atom_list)

def gtp_as_prime(model):
  # _star_as_prime() of the first GTP of model against the mon_lib entry
  if 'server' not in once:
    once['server'] = server.server()
    for name, cif_object in mon_lib_objects():
      once['server'].process_cif_object(cif_object = cif_object,
        file_name = name)
  ag = [g for g in model.get_hierarchy().atom_groups()
    if g.resname == 'GTP'][0]
  parents, atom_dict = reduce_hydrogen._dictionary_h_parents(ag,
    once['server'])
  assert 'C1*' in atom_dict, sorted(atom_dict)
  return reduce_hydrogen._star_as_prime(atom_dict, ag)

def gtp_split_phosphate():
  # GTP: PG and its O in A (0.60) and B (0.40), the rest without altloc
  rows = []
  for l in gtp_alone().splitlines():
    if l[:6] == 'HETATM' and l[12:16].strip() in ('PG', 'O1G', 'O2G', 'O3G'):
      for letter, dx, occ in (('A', -0.12, 0.60), ('B', 0.18, 0.40)):
        rows.append(l[:16] + letter + l[17:30] + '%8.3f' % (float(l[30:38])
          + dx) + l[38:54] + '%6.2f' % occ + l[60:])
    else:
      rows.append(l)
  return '\n'.join(rows) + '\n'

ribose_atoms = ("C1'", "C2'", "C3'", "C4'", "C5'", "O2'", "O3'", "O4'", "O5'")

def gtp_ribose_in_a():
  # GTP: the nine ribose atoms in A only (0.60), the rest without altloc
  return ''.join((l[:16] + 'A' + l[17:54] + '%6.2f' % 0.60 + l[60:]
    if l[:6] == 'HETATM' and l[12:16].strip() in ribose_atoms else l) + '\n'
    for l in gtp_alone().splitlines())

def as_d(rows, name):
  # the H row of that name as D
  assert rows.count(' %s ' % name) == 1
  return ''.join((l[:12] + l[12:16].replace('H', 'D', 1) + l[16:77] + 'D'
    if l[12:16].strip() == name else l) + '\n' for l in rows.splitlines())

def shared_placement(name):
  '''
  The placements that the test_star_dictionary_* tests share, each run once,
  with the mon_lib entries; the copies of GTP are 30 A apart along x.
  plain: A to D as in pdb_star_dict; E: GTP written with *; F: GTP with PG
  and its O in A and B; G, H, I: GTP without O2', C5', C1'; J: GTP with C1*
  among ' names; K: GTP with the ribose in A only.
  kept (keep_existing_H): A: GTP with the ten H of the file; F, G: the split
  phosphate with H1', with the ten H.
  neutron (keep_existing_H, use_neutron_distances): A: the ten H, H1' as D1';
  F: the split phosphate with D1'.
  '''
  if name not in once:
    gtp, split = gtp_alone(), gtp_split_phosphate()
    h1 = ''.join(l + '\n' for l in gtp_file_h.splitlines() if " H1' " in l)
    if name == 'plain':
      text = (pdb_star_dict
        + in_chain(gtp, 'A', 'E', 30.).replace("'", '*')
        + in_chain(split, 'A', 'F', 60.)
        + in_chain(without(gtp, 'A', ["O2'"]), 'A', 'G', 90.)
        + in_chain(without(gtp, 'A', ["C5'"]), 'A', 'H', 120.)
        + in_chain(without(gtp, 'A', ["C1'"]), 'A', 'I', 150.)
        + in_chain(gtp, 'A', 'J', 180.).replace(" C1' ", " C1* ")
        + in_chain(gtp_ribose_in_a(), 'A', 'K', 210.))
      kw = {}
    elif name == 'kept':
      text = (gtp + gtp_file_h
        + in_chain(split + h1, 'A', 'F', 60.)
        + in_chain(split + gtp_file_h, 'A', 'G', 90.))
      kw = {'keep_existing_H': True}
    else:
      text = (gtp + as_d(gtp_file_h, "H1'")
        + in_chain(split + as_d(h1, "H1'"), 'A', 'F', 60.))
      kw = {'keep_existing_H': True, 'use_neutron_distances': True}
    once[name] = place_obj(text, mon_lib_objects(), **kw)
  return once[name]

def records(obj, chains):
  return sorted((r.chain, r.h_name, r.parent, r.cause) for r in obj.not_placed
    if r.chain in chains)

def test_star_dictionary_prime_model():
  # GTP, GDP, GSP, 2GP: the dictionary has C1*, H1*, the model C1'. The added
  # H are named with ' (as H1* next to C1' the ribose lost its restraints and
  # its 8 H). Chain E: GTP written with *, its H stay H1*.
  obj = shared_placement('plain')
  model = obj.get_model()
  wrong = []
  for chain in 'ABCD':
    names = sorted(a.name.strip() for a in chain_hd(model, chain))
    if names != star_dict_h[chain]: wrong.append((chain, names))
  assert not wrong, wrong
  names = sorted(a.name.strip() for a in chain_hd(model, 'E'))
  assert names == sorted(n.replace("'", '*') for n in star_dict_h['A']), names
  assert not records(obj, 'ABCDE'), records(obj, 'ABCDE')
  bonds = bond_names(model)
  for a in [h for c in 'ABCDE' for h in chain_hd(model, c)]:
    key = (a.parent().parent().parent().id, a.parent().altloc, a.name.strip())
    mine = [b for b in bonds if key in b]
    assert len(mine) == 1, (key, mine)
    name = key[2].replace('*', "'")
    if name in ribose_parent:
      other = [k for k in mine[0] if k != key][0][2].replace('*', "'")
      assert other == ribose_parent[name], (key, mine)
  atoms = model.get_hierarchy().atoms()
  grm = model.get_restraints_manager().geometry
  simple, asu = grm.get_all_bond_proxies(sites_cart = model.get_sites_cart())
  n_xh = 0
  for p in simple:
    a, b = atoms[p.i_seqs[0]], atoms[p.i_seqs[1]]
    if 'H' in (a.element.strip(), b.element.strip()):
      d = abs(matrix.col(a.xyz) - matrix.col(b.xyz))
      assert 0.9 < d < 1.15, (a.id_str(), b.id_str(), d)
      if a.parent().parent().parent().id in 'ABCDE': n_xh += 1
  assert n_xh == 12 + 12 + 14 + 12 + 12, n_xh
  # a new interpretation of what is written finds the same bonds
  for written in (model.model_as_pdb(), as_mmcif(model)):
    again = interpreted(written, mon_lib_objects())
    assert bond_names(again) == bonds, written[:80]

def test_star_dictionary_split_phosphate():
  # the ribose without altloc, PG and its O in A and B: no ' name in either
  # letter, the spelling is read from the conformer with its blank atoms
  obj = shared_placement('plain')
  model = obj.get_model()
  for letter, occ in (('A', 0.60), ('B', 0.40)):
    hs = chain_hd(model, 'F', letter)
    assert sorted(a.name.strip() for a in hs) == star_dict_h['A'], (letter,
      sorted(a.name.strip() for a in hs))
    assert [a.occ for a in hs] == [occ] * 12, (letter, [a.occ for a in hs])
  assert chain_hd(model, 'F', '') == []

def test_star_dictionary_ribose_in_one_letter():
  # the ribose in A only (0.60), base and phosphates without altloc: the H
  # are placed from the blank atoms, which see the ' names of A. All 12 H
  # (4 without that: H8 HN1 HN21 HN22). The ribose H are written without
  # altloc, with the occupancy of their parent in A
  obj = shared_placement('plain')
  model = obj.get_model()
  hs = chain_hd(model, 'K')
  assert sorted(a.name.strip() for a in hs) == star_dict_h['A'], sorted(
    a.name.strip() for a in hs)
  assert not records(obj, 'K'), records(obj, 'K')
  found = sorted((a.name.strip(), a.parent().altloc, a.occ) for a in hs)
  assert found == sorted((n, '', 0.60 if n in ribose_parent else 1.)
    for n in star_dict_h['A']), found
  bonds = bond_names(model)
  for name in star_dict_h['A']:
    mine = [b for b in bonds if ('K', '', name) in b]
    assert len(mine) == 1, (name, mine)
    if name in ribose_parent:
      other = [k for k in mine[0] if k[2] != name][0]
      assert other == ('K', 'A', ribose_parent[name]), (name, mine)

def test_star_dictionary_split_phosphate_kept_h():
  # a kept H or D without altloc counts for A and for B: it is not added
  # again in the letters (it was, and PG of B got bonds to the O of A)
  all_h = star_dict_h['A']
  file_h = sorted(l[12:16].strip() for l in gtp_file_h.splitlines())
  for label, name, chain, blank in (
      ("H1'", 'kept', 'F', ["H1'"]),
      ('ten H', 'kept', 'G', file_h),
      ("D1'", 'neutron', 'F', ["D1'"])):
    obj = shared_placement(name)
    model = obj.get_model()
    there = [n.replace('D', 'H', 1) for n in blank]
    lettered = [n for n in all_h if n not in there]
    for letter, names, occ in (('', sorted(blank), 1.), ('A', lettered, 0.60),
                               ('B', lettered, 0.40)):
      hs = chain_hd(model, chain, letter)
      found = sorted(a.name.strip() for a in hs)
      assert found == names, (label, letter, found)
      assert [a.occ for a in hs] == [occ] * len(hs), (label, letter)
      # sites inside one conformer; A and B may coincide
      if letter:
        assert min_h_distance(hs + chain_hd(model, chain, '')) > 0.5, (label,
          letter)
    assert not obj.not_placed, (label,
      [(r.chain, r.h_name, r.cause) for r in obj.not_placed])
    bonds = bond_names(model)
    for a in chain_hd(model, chain):
      key = (chain, a.parent().altloc, a.name.strip())
      mine = [b for b in bonds if key in b]
      assert len(mine) == 1, (label, key, mine)
    across = [b for b in bonds if sorted((b[0][1], b[1][1])) == ['A', 'B']]
    assert not across, (label, across)
    if label == "H1'": continue # the same model as 'ten H'
    for written in (model.model_as_pdb(), as_mmcif(model)):
      assert bond_names(interpreted(written, mon_lib_objects())) == bonds, (
        label, written[:80])

def test_star_dictionary_parent_absent():
  # without O2', C5' or C1' the other H are placed; the H on the absent atom
  # is recorded with that parent, not as a name to correct
  obj = shared_placement('plain')
  model = obj.get_model()
  for chain, parent, lost in (('G', "O2'", ["HO2'"]),
      ('H', "C5'", ["H5'1", "H5'2"]), ('I', "C1'", ["H1'"])):
    names = sorted(a.name.strip() for a in chain_hd(model, chain))
    assert names == [n for n in star_dict_h['A'] if n not in lost], (parent,
      names)
    assert records(obj, chain) == [(chain, h, parent, 'parent_missing')
      for h in lost], records(obj, chain)

def test_star_dictionary_mixed_names():
  # C1* among ' names: nothing is renamed. As before, the H of the base are
  # placed and the ribose H recorded under the dictionary's names
  obj = shared_placement('plain')
  names = sorted(a.name.strip() for a in chain_hd(obj.get_model(), 'J'))
  assert names == ['H8', 'HN1', 'HN21', 'HN22'], names
  assert [(r[1], r[2]) for r in records(obj, 'J')] == sorted(
    (h.replace("'", '*'), x.replace("'", '*'))
    for h, x in ribose_parent.items() if h != "HO5'"), records(obj, 'J')

def test_star_dictionary_kept_h():
  # the ten H of the file stay where they are, two are added on C5'
  model = shared_placement('kept').get_model()
  hs = chain_hd(model, 'A')
  sites = dict((a.name.strip(), a.xyz) for a in hs)
  assert sorted(sites) == star_dict_h['A'], sorted(sites)
  for l in gtp_file_h.splitlines():
    xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    # idealized where they are: the two hydroxyl H move 0.15 and 0.16 A
    d = abs(matrix.col(sites[l[12:16].strip()]) - matrix.col(xyz))
    assert d < 0.25, (l[12:16], d)
  assert min_h_distance(hs) > 0.5
  assert gtp_as_prime(model)["H5*1"] == "H5'1"
  # the CCD's H5', H5'' fit neither spelling: nothing is converted
  ccd = ''.join(l + '\n' for l in model.model_as_pdb().splitlines()
    if l[:6] != 'HETATM' or l[21] == 'A')
  ccd = ccd.replace("H5'1", " H5'").replace("H5'2", "H5''")
  assert ccd.count(" H5' ") == 1 and ccd.count("H5''") == 1
  assert gtp_as_prime(mmtbx.model.manager(model_input = iotbx.pdb.input(
    source_info=None, lines=ccd.splitlines()), log = null_out())) == {}
  # the 12 H then come from GeoStd's low pH entry (its names are the CCD's);
  # no second H goes on a site
  if in_chem_data('geostd/g/data_GTP_pH_low.cif'):
    obj2 = place_obj(ccd, mon_lib_objects(), keep_existing_H = True)
    model2 = obj2.get_model()
    hs = chain_hd(model2, 'A')
    assert len(hs) == 12, sorted(a.name.strip() for a in hs)
    assert min_h_distance(hs) > 0.5
  # D1' takes the site of H1'
  model3 = shared_placement('neutron').get_model()
  hs = chain_hd(model3, 'A')
  names = sorted(a.name.strip() for a in hs)
  assert names == sorted(["D1'"] + [n for n in star_dict_h['A']
    if n != "H1'"]), names
  assert [a.element.strip() for a in hs].count('D') == 1
  assert min_h_distance(hs) > 0.5

def test_star_dictionary_library():
  # the library as the server finds it, while its GTP has * names: the 12 H
  # with ' names, each bonded once, the ribose H to their parents
  obj = place_obj(gtp_alone())
  model = obj.get_model()
  names = sorted(a.name.strip() for a in chain_hd(model, 'A'))
  assert names == star_dict_h['A'], names
  assert not obj.not_placed, [(r.h_name, r.cause) for r in obj.not_placed]
  bonds = bond_names(model)
  for name in names:
    mine = [b for b in bonds if ('A', '', name) in b]
    assert len(mine) == 1, (name, mine)
    if name in ribose_parent:
      other = [k for k in mine[0] if k[2] != name][0][2]
      assert other == ribose_parent[name], (name, mine)

def test_star_named_rna():
  # never ' to *: RNA written with * against a dictionary with ' gets the H
  # that the same model with ' gets, under the same names
  prime = placed(pdb_rna)
  star = placed(pdb_rna.replace("'", '*'))
  assert sorted(star) == sorted(prime), (len(star), len(prime))

if (__name__ == "__main__"):
  test_nucleotide_o3_with_split_p()
  test_glycosidic_o_with_split_c1()
  test_partner_with_other_letters()
  test_rna_terminal_o3_on_split_c3()
  test_star_named_rna()
  if mon_lib_objects() is None:
    print("chem_data missing, skipping the tests of GTP, GDP, GSP and 2GP")
  else:
    test_star_dictionary_prime_model()
    test_star_dictionary_split_phosphate()
    test_star_dictionary_ribose_in_one_letter()
    test_star_dictionary_split_phosphate_kept_h()
    test_star_dictionary_parent_absent()
    test_star_dictionary_mixed_names()
    test_star_dictionary_kept_h()
    if library_gtp_has_star():
      test_star_dictionary_library()
    else:
      print("GTP of the library has no * names, skipping its test")
  print("OK")
