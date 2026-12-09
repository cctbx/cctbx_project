"""Formal charges of mmtbx.ligands.electrons (electron_distribution, the
path phenix.qmready, capping and qr.finalise use) residue by residue.

The 20 amino acids as free residues from 1PWM, H placed by
phenix.qmready (NH3+ and COO- on each; charged side chains; both ring H on
HIS): every residue is neutral but ARG and LYS (+1), ASP and GLU (-1) and
the doubly protonated HIS (+1). A second and third HIS lose HD1 or HE2 and
are neutral. NADP+ (NAP of 1PWM, H as reduce2 placed them): a pyridinium
N1N (+1) and four phosphate O- (-3 in all).

A ring N with three sigma bonds is first taken as pyrrole-like (no double
bond); when the ring is then left with an unpaired electron that N takes
the double bond instead and is N+: imidazolium, pyridinium. Before that
rule every such ring was counted as a carbanion, -1 in place of +1.

Cyanide (CYN of 1NGK) and carbon monoxide (CMO of 1A6G): a bond is at most
triple, so the cyanide C is -1 and CO is C- and O+; validate() accepts
the C- of a triple bond to N or O and the O+ on such a C-. Propargylamine
(RRA, GeoStd coordinates) without the alkyne H39 keeps C39- and is reported,
and so is the O+ of a GLY without OXT, whose C is neutral.

validate() reads the element with or without padding: a SER without H1
and H2 (N-) is reported either way.

The double bonds of a conjugated system are a maximum matching of its
atoms with an electron left, so the charges do not depend on an order of
trial: 6E8 (GeoStd ideal coordinates), a pyrazolo-pyrimidinone, has no
charged atom. Four N of one macrocycle bound to one metal keep two N-:
the heme of 1NGK with Fe(III) is -1 (Fe+3, two N-, two COO-), while a
quaterpyridine on Cu(II) has no charged N (+2). A HIS without HD1 and
HE2 is -1 on a ring N, +1 with a Zn on either ring N and +3 with a Zn on
each. An electron left in a conjugated system goes to an N of three sigma
bonds also outside a ring: AI0 (GeoStd), an iminium on a quinolinolate, is
N07+ and O08-. A system that pairs completely is two cations when its
rings are aromatic that way: paraquat (KHJ) is N+ in each ring, and 4PO,
a pyridine N-oxide with a nitrone, is N+ O- twice; two fused pyrazoles
(4KA) stay neutral, and with two electrons left a system gets no second
N+ (801, an amidinium with a phenolate, is 0). The azide of AZH, with
an H on its end N, is N+ in the middle; the tetrazolate YIP keeps its
electron on a ring N; two allenes joined by a single bond have no charged
atom, while a ring C without its H (PHE without HZ) keeps the electron
(KHJ, 4PO, 4KA, 801, AZH and YIP in GeoStd ideal coordinates).
"""
from __future__ import absolute_import, division, print_function
import random
import iotbx.cif
import iotbx.pdb
import mmtbx.model
from libtbx.utils import null_out
from mmtbx.ligands import electrons

pdb_amino_acids = """\
CRYST1   49.428   67.042   47.317  90.00  92.09  90.00 P 1 21 1
ATOM      1  N   SER A   2      13.277   9.887  39.185  1.00 13.02           N
ATOM      2  CA  SER A   2      13.196   8.500  38.644  1.00 12.26           C
ATOM      3  C   SER A   2      12.429   8.473  37.327  1.00  9.14           C
ATOM      4  O   SER A   2      12.499   7.499  36.578  1.00  8.70           O
ATOM      5  CB  SER A   2      12.531   7.568  39.660  1.00 16.80           C
ATOM      6  OG  SER A   2      11.199   7.968  39.931  1.00 21.92           O
ATOM      7  OXT SER A   2      11.721   9.421  36.984  1.00  8.70           O
ATOM      8  H1  SER A   2      13.636  10.526  38.448  1.00 13.02           H
ATOM      9  H2  SER A   2      12.331  10.199  39.483  1.00 13.02           H
ATOM     10  H3  SER A   2      13.921   9.903  40.002  1.00 13.02           H
ATOM     11  HA  SER A   2      14.204   8.131  38.457  1.00 12.26           H
ATOM     12  HB2 SER A   2      12.520   6.556  39.255  1.00 16.80           H
ATOM     13  HB3 SER A   2      13.103   7.592  40.587  1.00 16.80           H
ATOM     14  HG  SER A   2      10.917   8.651  39.287  1.00 21.92           H
ATOM     15  N   ILE A   4      10.678  10.667  33.754  1.00  9.10           N
ATOM     16  CA  ILE A   4      10.729  11.747  32.733  1.00  9.52           C
ATOM     17  C   ILE A   4       9.343  11.969  32.142  1.00  9.59           C
ATOM     18  O   ILE A   4       8.621  11.021  31.835  1.00  9.79           O
ATOM     19  CB  ILE A   4      11.756  11.419  31.630  1.00 10.21           C
ATOM     20  CG1 ILE A   4      11.943  12.622  30.703  1.00 13.02           C
ATOM     21  CG2 ILE A   4      11.326  10.188  30.837  1.00 12.12           C
ATOM     22  CD1 ILE A   4      13.201  12.552  29.862  1.00 14.85           C
ATOM     23  OXT ILE A   4       8.913  13.106  31.957  1.00  9.79           O
ATOM     24  H1  ILE A   4      10.056  10.957  34.536  1.00  9.10           H
ATOM     25  H2  ILE A   4      10.306   9.797  33.321  1.00  9.10           H
ATOM     26  H3  ILE A   4      11.635  10.489  34.120  1.00  9.10           H
ATOM     27  HA  ILE A   4      11.047  12.673  33.213  1.00  9.52           H
ATOM     28  HB  ILE A   4      12.710  11.198  32.108  1.00 10.21           H
ATOM     29 HG12 ILE A   4      11.092  12.678  30.025  1.00 13.02           H
ATOM     30 HG13 ILE A   4      11.997  13.527  31.309  1.00 13.02           H
ATOM     31 HG21 ILE A   4      10.358  10.383  30.376  1.00 12.12           H
ATOM     32 HG22 ILE A   4      12.070   9.983  30.068  1.00 12.12           H
ATOM     33 HG23 ILE A   4      11.249   9.338  31.516  1.00 12.12           H
ATOM     34 HD11 ILE A   4      13.162  11.659  29.239  1.00 14.85           H
ATOM     35 HD12 ILE A   4      13.258  13.441  29.234  1.00 14.85           H
ATOM     36 HD13 ILE A   4      14.067  12.507  30.522  1.00 14.85           H
ATOM     37  N   LEU A   6       6.780  12.618  29.342  1.00  9.51           N
ATOM     38  CA  LEU A   6       6.398  12.382  27.920  1.00  9.13           C
ATOM     39  C   LEU A   6       5.397  13.429  27.445  1.00  9.84           C
ATOM     40  O   LEU A   6       4.630  13.984  28.232  1.00 10.38           O
ATOM     41  CB  LEU A   6       5.809  10.980  27.746  1.00  8.94           C
ATOM     42  CG  LEU A   6       6.676   9.797  28.186  1.00  8.60           C
ATOM     43  CD1 LEU A   6       5.996   8.481  27.838  1.00 10.16           C
ATOM     44  CD2 LEU A   6       8.061   9.869  27.559  1.00  9.90           C
ATOM     45  OXT LEU A   6       5.334  13.741  26.256  1.00 10.38           O
ATOM     46  H1  LEU A   6       6.624  13.619  29.581  1.00  9.51           H
ATOM     47  H2  LEU A   6       6.199  12.019  29.961  1.00  9.51           H
ATOM     48  H3  LEU A   6       7.784  12.383  29.475  1.00  9.51           H
ATOM     49  HA  LEU A   6       7.290  12.453  27.297  1.00  9.13           H
ATOM     50  HB2 LEU A   6       4.887  10.930  28.327  1.00  8.94           H
ATOM     51  HB3 LEU A   6       5.591  10.837  26.688  1.00  8.94           H
ATOM     52  HG  LEU A   6       6.803   9.840  29.267  1.00  8.60           H
ATOM     53 HD11 LEU A   6       5.845   8.434  26.759  1.00 10.16           H
ATOM     54 HD12 LEU A   6       6.632   7.657  28.160  1.00 10.16           H
ATOM     55 HD13 LEU A   6       5.035   8.431  28.350  1.00 10.16           H
ATOM     56 HD21 LEU A   6       8.544  10.795  27.871  1.00  9.90           H
ATOM     57 HD22 LEU A   6       8.647   9.013  27.894  1.00  9.90           H
ATOM     58 HD23 LEU A   6       7.961   9.849  26.474  1.00  9.90           H
ATOM     59  N   ASN A   8       2.718  12.880  25.982  1.00 10.38           N
ATOM     60  CA  ASN A   8       1.293  12.500  26.195  1.00 10.61           C
ATOM     61  C   ASN A   8       0.851  12.825  27.617  1.00 10.80           C
ATOM     62  O   ASN A   8      -0.268  12.507  28.017  1.00 12.26           O
ATOM     63  CB  ASN A   8       1.083  11.012  25.903  1.00  9.94           C
ATOM     64  CG  ASN A   8       1.650  10.117  26.988  1.00  8.96           C
ATOM     65  OD1 ASN A   8       2.608  10.479  27.669  1.00  9.67           O
ATOM     66  ND2 ASN A   8       1.058   8.938  27.155  1.00  9.28           N
ATOM     67  OXT ASN A   8       1.603  13.410  28.399  1.00 12.26           O
ATOM     68  H1  ASN A   8       2.917  13.773  26.476  1.00 10.38           H
ATOM     69  H2  ASN A   8       3.336  12.132  26.357  1.00 10.38           H
ATOM     70  H3  ASN A   8       2.896  12.999  24.964  1.00 10.38           H
ATOM     71  HA  ASN A   8       0.666  13.068  25.508  1.00 10.61           H
ATOM     72  HB2 ASN A   8       0.014  10.812  25.826  1.00  9.94           H
ATOM     73  HB3 ASN A   8       1.579  10.761  24.965  1.00  9.94           H
ATOM     74 HD21 ASN A   8       0.266   8.679  26.568  1.00  9.28           H
ATOM     75 HD22 ASN A   8       1.396   8.294  27.870  1.00  9.28           H
ATOM     76  N   ALA A  10       2.056  11.622  30.570  1.00 10.86           N
ATOM     77  CA  ALA A  10       2.428  10.468  31.436  1.00 10.77           C
ATOM     78  C   ALA A  10       3.911  10.510  31.781  1.00  9.82           C
ATOM     79  O   ALA A  10       4.724  11.011  31.007  1.00 11.56           O
ATOM     80  CB  ALA A  10       2.082   9.157  30.748  1.00 11.61           C
ATOM     81  OXT ALA A  10       4.331  10.045  32.839  1.00 11.56           O
ATOM     82  H1  ALA A  10       2.667  12.434  30.792  1.00 10.86           H
ATOM     83  H2  ALA A  10       2.178  11.360  29.571  1.00 10.86           H
ATOM     84  H3  ALA A  10       1.063  11.879  30.741  1.00 10.86           H
ATOM     85  HA  ALA A  10       1.859  10.521  32.364  1.00 10.77           H
ATOM     86  HB1 ALA A  10       2.631   9.093  29.809  1.00 11.61           H
ATOM     87  HB2 ALA A  10       2.362   8.329  31.400  1.00 11.61           H
ATOM     88  HB3 ALA A  10       1.009   9.130  30.555  1.00 11.61           H
ATOM     89  N   MET A  12       7.351   8.291  32.665  1.00  7.83           N
ATOM     90  CA  MET A  12       8.105   7.093  32.202  1.00  7.54           C
ATOM     91  C   MET A  12       9.345   6.871  33.062  1.00  7.15           C
ATOM     92  O   MET A  12      10.232   7.721  33.130  1.00  7.75           O
ATOM     93  CB  MET A  12       8.506   7.249  30.734  1.00  7.92           C
ATOM     94  CG  MET A  12       9.219   6.036  30.157  1.00  7.43           C
ATOM     95  SD  MET A  12       9.409   6.130  28.366  1.00  7.90           S
ATOM     96  CE  MET A  12      10.067   4.504  28.010  1.00  8.49           C
ATOM     97  OXT MET A  12       9.491   5.832  33.704  1.00  7.75           O
ATOM     98  H1  MET A  12       7.278   8.275  33.703  1.00  7.83           H
ATOM     99  H2  MET A  12       7.851   9.152  32.366  1.00  7.83           H
ATOM    100  H3  MET A  12       6.398   8.282  32.250  1.00  7.83           H
ATOM    101  HA  MET A  12       7.461   6.218  32.279  1.00  7.54           H
ATOM    102  HB2 MET A  12       7.606   7.417  30.143  1.00  7.92           H
ATOM    103  HB3 MET A  12       9.177   8.102  30.644  1.00  7.92           H
ATOM    104  HG2 MET A  12      10.213   5.964  30.598  1.00  7.43           H
ATOM    105  HG3 MET A  12       8.643   5.140  30.389  1.00  7.43           H
ATOM    106  HE1 MET A  12       9.350   3.751  28.336  1.00  8.49           H
ATOM    107  HE2 MET A  12      10.235   4.417  26.936  1.00  8.49           H
ATOM    108  HE3 MET A  12      11.008   4.377  28.545  1.00  8.49           H
ATOM    109  N   GLY A  18      15.632  -4.585  30.116  1.00  5.20           N
ATOM    110  CA  GLY A  18      15.566  -5.177  28.793  1.00  5.28           C
ATOM    111  C   GLY A  18      15.342  -6.690  28.848  1.00  5.31           C
ATOM    112  O   GLY A  18      15.736  -7.354  29.806  1.00  5.79           O
ATOM    113  OXT GLY A  18      14.759  -7.251  27.920  1.00  5.79           O
ATOM    114  H1  GLY A  18      15.785  -3.560  30.030  1.00  5.20           H
ATOM    115  H2  GLY A  18      14.739  -4.762  30.620  1.00  5.20           H
ATOM    116  H3  GLY A  18      16.419  -5.009  30.647  1.00  5.20           H
ATOM    117  HA2 GLY A  18      14.744  -4.727  28.236  1.00  5.28           H
ATOM    118  HA3 GLY A  18      16.500  -4.986  28.264  1.00  5.28           H
ATOM    119  N   TRP A  20      15.411  -8.672  25.489  1.00  5.06           N
ATOM    120  CA  TRP A  20      15.879  -9.406  24.303  1.00  5.23           C
ATOM    121  C   TRP A  20      16.963 -10.391  24.712  1.00  5.34           C
ATOM    122  O   TRP A  20      17.930  -9.991  25.396  1.00  5.77           O
ATOM    123  CB  TRP A  20      16.423  -8.411  23.250  1.00  5.55           C
ATOM    124  CG  TRP A  20      17.023  -9.087  22.048  1.00  5.40           C
ATOM    125  CD1 TRP A  20      16.615 -10.208  21.399  1.00  5.63           C
ATOM    126  CD2 TRP A  20      18.225  -8.642  21.378  1.00  5.47           C
ATOM    127  NE1 TRP A  20      17.470 -10.516  20.372  1.00  5.94           N
ATOM    128  CE2 TRP A  20      18.464  -9.556  20.336  1.00  5.77           C
ATOM    129  CE3 TRP A  20      19.091  -7.555  21.548  1.00  5.99           C
ATOM    130  CZ2 TRP A  20      19.562  -9.429  19.467  1.00  6.59           C
ATOM    131  CZ3 TRP A  20      20.183  -7.421  20.696  1.00  6.40           C
ATOM    132  CH2 TRP A  20      20.395  -8.363  19.669  1.00  6.86           C
ATOM    133  OXT TRP A  20      16.889 -11.572  24.373  1.00  5.77           O
ATOM    134  H1  TRP A  20      15.190  -9.346  26.249  1.00  5.06           H
ATOM    135  H2  TRP A  20      16.155  -8.020  25.809  1.00  5.06           H
ATOM    136  H3  TRP A  20      14.557  -8.130  25.247  1.00  5.06           H
ATOM    137  HA  TRP A  20      15.058  -9.959  23.846  1.00  5.23           H
ATOM    138  HB2 TRP A  20      15.604  -7.780  22.905  1.00  5.55           H
ATOM    139  HB3 TRP A  20      17.198  -7.798  23.711  1.00  5.55           H
ATOM    140  HD1 TRP A  20      15.736 -10.780  21.657  1.00  5.63           H
ATOM    141  HE1 TRP A  20      17.387 -11.315  19.744  1.00  5.94           H
ATOM    142  HE3 TRP A  20      18.914  -6.831  22.329  1.00  5.99           H
ATOM    143  HZ2 TRP A  20      19.740 -10.142  18.675  1.00  6.59           H
ATOM    144  HZ3 TRP A  20      20.868  -6.595  20.822  1.00  6.40           H
ATOM    145  HH2 TRP A  20      21.247  -8.238  19.017  1.00  6.86           H
ATOM    146  N   PRO A  23      16.263 -15.887  28.260  1.00  7.98           N
ATOM    147  CA  PRO A  23      15.648 -17.173  27.930  1.00  8.44           C
ATOM    148  C   PRO A  23      14.285 -17.307  28.565  1.00  8.10           C
ATOM    149  O   PRO A  23      14.063 -16.822  29.679  1.00  8.33           O
ATOM    150  CB  PRO A  23      16.685 -18.167  28.499  1.00  9.03           C
ATOM    151  CG  PRO A  23      18.015 -17.470  28.435  1.00 10.37           C
ATOM    152  CD  PRO A  23      17.591 -16.089  28.903  1.00  8.84           C
ATOM    153  OXT PRO A  23      13.389 -17.904  27.968  1.00  8.33           O
ATOM    154  H2  PRO A  23      15.642 -15.369  28.914  1.00  7.98           H
ATOM    155  H3  PRO A  23      16.386 -15.334  27.388  1.00  7.98           H
ATOM    156  HA  PRO A  23      15.547 -17.349  26.859  1.00  8.44           H
ATOM    157  HB2 PRO A  23      16.428 -18.413  29.529  1.00  9.03           H
ATOM    158  HB3 PRO A  23      16.695 -19.072  27.892  1.00  9.03           H
ATOM    159  HG2 PRO A  23      18.737 -17.930  29.109  1.00 10.37           H
ATOM    160  HG3 PRO A  23      18.409 -17.458  27.419  1.00 10.37           H
ATOM    161  HD2 PRO A  23      17.502 -16.060  29.989  1.00  8.84           H
ATOM    162  HD3 PRO A  23      18.301 -15.333  28.567  1.00  8.84           H
ATOM    163  N   THR A  28      11.027 -15.080  33.578  1.00  8.05           N
ATOM    164  CA  THR A  28      10.001 -14.853  34.603  1.00  7.54           C
ATOM    165  C   THR A  28      10.661 -14.485  35.920  1.00  7.66           C
ATOM    166  O   THR A  28      10.312 -13.491  36.573  1.00  7.62           O
ATOM    167  CB  THR A  28       9.091 -16.091  34.766  1.00  8.16           C
ATOM    168  OG1 THR A  28       8.457 -16.360  33.490  1.00  9.38           O
ATOM    169  CG2 THR A  28       8.067 -15.892  35.867  1.00  9.26           C
ATOM    170  OXT THR A  28      11.569 -15.195  36.352  1.00  7.62           O
ATOM    171  H1  THR A  28      11.547 -14.196  33.406  1.00  8.05           H
ATOM    172  H2  THR A  28      11.688 -15.813  33.906  1.00  8.05           H
ATOM    173  H3  THR A  28      10.573 -15.393  32.696  1.00  8.05           H
ATOM    174  HA  THR A  28       9.351 -14.025  34.321  1.00  7.54           H
ATOM    175  HB  THR A  28       9.679 -16.959  35.066  1.00  8.16           H
ATOM    176  HG1 THR A  28       9.073 -16.850  32.906  1.00  9.38           H
ATOM    177 HG21 THR A  28       7.434 -15.035  35.637  1.00  9.26           H
ATOM    178 HG22 THR A  28       7.441 -16.779  35.959  1.00  9.26           H
ATOM    179 HG23 THR A  28       8.571 -15.715  36.817  1.00  9.26           H
ATOM    180  N   VAL A  31      12.237 -10.864  35.734  1.00  6.78           N
ATOM    181  CA  VAL A  31      11.276  -9.753  35.893  1.00  6.70           C
ATOM    182  C   VAL A  31      10.738  -9.696  37.324  1.00  6.54           C
ATOM    183  O   VAL A  31      10.542  -8.597  37.879  1.00  6.95           O
ATOM    184  CB  VAL A  31      10.172  -9.900  34.831  1.00  6.55           C
ATOM    185  CG1 VAL A  31       9.048  -8.895  35.082  1.00  7.29           C
ATOM    186  CG2 VAL A  31      10.747  -9.718  33.447  1.00  7.48           C
ATOM    187  OXT VAL A  31      10.498 -10.740  37.930  1.00  6.95           O
ATOM    188  H1  VAL A  31      12.742 -11.017  36.630  1.00  6.78           H
ATOM    189  H2  VAL A  31      11.725 -11.731  35.472  1.00  6.78           H
ATOM    190  H3  VAL A  31      12.921 -10.627  34.987  1.00  6.78           H
ATOM    191  HA  VAL A  31      11.764  -8.791  35.738  1.00  6.70           H
ATOM    192  HB  VAL A  31       9.750 -10.903  34.897  1.00  6.55           H
ATOM    193 HG11 VAL A  31       9.457  -7.886  35.035  1.00  7.29           H
ATOM    194 HG12 VAL A  31       8.282  -9.021  34.317  1.00  7.29           H
ATOM    195 HG13 VAL A  31       8.622  -9.078  36.069  1.00  7.29           H
ATOM    196 HG21 VAL A  31      11.512 -10.476  33.278  1.00  7.48           H
ATOM    197 HG22 VAL A  31       9.948  -9.826  32.714  1.00  7.48           H
ATOM    198 HG23 VAL A  31      11.187  -8.723  33.373  1.00  7.48           H
ATOM    199  N   ASP A  36      10.890  -6.674  42.382  0.96  6.74           N
ATOM    200  CA  ASP A  36      11.167  -6.706  43.846  0.96  7.81           C
ATOM    201  C   ASP A  36      12.217  -5.669  44.226  0.96  7.80           C
ATOM    202  O   ASP A  36      12.152  -5.072  45.300  0.96 10.17           O
ATOM    203  CB  ASP A  36      11.632  -8.101  44.271  0.96  8.38           C
ATOM    204  CG  ASP A  36      10.497  -9.105  44.318  0.96  8.06           C
ATOM    205  OD1 ASP A  36       9.324  -8.677  44.320  0.96  7.92           O
ATOM    206  OD2 ASP A  36      10.778 -10.322  44.353  0.96  9.71           O
ATOM    207  OXT ASP A  36      13.149  -5.401  43.467  0.96 10.17           O
ATOM    208  H1  ASP A  36      10.527  -5.735  42.119  0.96  6.74           H
ATOM    209  H2  ASP A  36      11.768  -6.865  41.858  0.96  6.74           H
ATOM    210  H3  ASP A  36      10.181  -7.398  42.147  0.96  6.74           H
ATOM    211  HA  ASP A  36      10.250  -6.475  44.388  0.96  7.81           H
ATOM    212  HB2 ASP A  36      12.373  -8.462  43.557  0.96  8.38           H
ATOM    213  HB3 ASP A  36      12.072  -8.041  45.267  0.96  8.38           H
ATOM    214  N   ARG A  40      10.451  -0.529  37.623  1.00  6.51           N
ATOM    215  CA  ARG A  40       9.010  -0.276  37.337  1.00  7.09           C
ATOM    216  C   ARG A  40       8.762  -0.152  35.840  1.00  7.32           C
ATOM    217  O   ARG A  40       7.691   0.280  35.426  1.00 13.18           O
ATOM    218  CB  ARG A  40       8.538   0.992  38.051  1.00  8.29           C
ATOM    219  CG  ARG A  40       8.587   0.901  39.569  1.00  8.71           C
ATOM    220  CD  ARG A  40       7.519  -0.037  40.111  1.00  9.19           C
ATOM    221  NE  ARG A  40       7.605  -0.196  41.559  1.00  9.88           N
ATOM    222  CZ  ARG A  40       8.320  -1.127  42.177  1.00  9.45           C
ATOM    223  NH1 ARG A  40       9.050  -2.003  41.504  1.00  9.18           N
ATOM    224  NH2 ARG A  40       8.304  -1.183  43.506  1.00 12.38           N
ATOM    225  OXT ARG A  40       9.618  -0.471  35.015  1.00 13.18           O
ATOM    226  H1  ARG A  40      10.944  -0.763  36.738  1.00  6.51           H
ATOM    227  H2  ARG A  40      10.875   0.322  38.043  1.00  6.51           H
ATOM    228  H3  ARG A  40      10.537  -1.324  38.289  1.00  6.51           H
ATOM    229  HA  ARG A  40       8.422  -1.116  37.708  1.00  7.09           H
ATOM    230  HB2 ARG A  40       9.176   1.822  37.748  1.00  8.29           H
ATOM    231  HB3 ARG A  40       7.505   1.191  37.764  1.00  8.29           H
ATOM    232  HG2 ARG A  40       9.562   0.523  39.876  1.00  8.71           H
ATOM    233  HG3 ARG A  40       8.420   1.891  39.994  1.00  8.71           H
ATOM    234  HD2 ARG A  40       6.534   0.366  39.873  1.00  9.19           H
ATOM    235  HD3 ARG A  40       7.640  -1.019  39.655  1.00  9.19           H
ATOM    236  HE  ARG A  40       7.077   0.457  42.139  1.00  9.88           H
ATOM    237 HH11 ARG A  40       9.590  -2.709  42.004  1.00  9.18           H
ATOM    238 HH12 ARG A  40       9.071  -1.971  40.484  1.00  9.18           H
ATOM    239 HH21 ARG A  40       8.849  -1.894  43.993  1.00 12.38           H
ATOM    240 HH22 ARG A  40       7.746  -0.515  44.038  1.00 12.38           H
ATOM    241  N   CYS A  44       9.835  -4.843  26.259  1.00  5.01           N
ATOM    242  CA  CYS A  44       9.412  -6.101  25.677  1.00  5.23           C
ATOM    243  C   CYS A  44       9.302  -6.006  24.172  1.00  4.91           C
ATOM    244  O   CYS A  44       9.306  -4.887  23.597  1.00  5.32           O
ATOM    245  CB  CYS A  44       8.030  -6.520  26.241  1.00  5.68           C
ATOM    246  SG  CYS A  44       7.899  -6.473  28.033  1.00  7.17           S
ATOM    247  OXT CYS A  44       9.208  -7.034  23.502  1.00  5.32           O
ATOM    248  H1  CYS A  44      10.810  -4.635  25.964  1.00  5.01           H
ATOM    249  H2  CYS A  44       9.205  -4.082  25.935  1.00  5.01           H
ATOM    250  H3  CYS A  44       9.794  -4.910  27.296  1.00  5.01           H
ATOM    251  HA  CYS A  44      10.154  -6.858  25.930  1.00  5.23           H
ATOM    252  HB2 CYS A  44       7.274  -5.845  25.840  1.00  5.68           H
ATOM    253  HB3 CYS A  44       7.823  -7.542  25.924  1.00  5.68           H
ATOM    254  HG  CYS A  44       8.126  -5.357  28.412  1.00  7.17           H
ATOM    255  N   HIS A  46       7.322  -8.522  20.730  1.00  5.67           N
ATOM    256  CA  HIS A  46       6.846  -9.794  20.217  1.00  5.95           C
ATOM    257  C   HIS A  46       7.970 -10.631  19.601  1.00  5.77           C
ATOM    258  O   HIS A  46       8.012 -11.853  19.778  1.00  6.21           O
ATOM    259  CB  HIS A  46       5.745  -9.523  19.152  1.00  6.93           C
ATOM    260  CG  HIS A  46       5.220 -10.771  18.559  1.00  7.32           C
ATOM    261  ND1 HIS A  46       4.484 -11.738  19.286  1.00  8.64           N
ATOM    262  CD2 HIS A  46       5.297 -11.281  17.313  1.00  9.05           C
ATOM    263  CE1 HIS A  46       4.159 -12.722  18.462  1.00  9.67           C
ATOM    264  NE2 HIS A  46       4.624 -12.489  17.273  1.00  9.73           N
ATOM    265  OXT HIS A  46       8.839 -10.082  18.924  1.00  6.21           O
ATOM    266  H1  HIS A  46       8.302  -8.627  21.061  1.00  5.67           H
ATOM    267  H2  HIS A  46       7.286  -7.808  19.975  1.00  5.67           H
ATOM    268  H3  HIS A  46       6.719  -8.220  21.522  1.00  5.67           H
ATOM    269  HA  HIS A  46       6.433 -10.380  21.038  1.00  5.95           H
ATOM    270  HB2 HIS A  46       4.915  -8.995  19.623  1.00  6.93           H
ATOM    271  HB3 HIS A  46       6.166  -8.917  18.350  1.00  6.93           H
ATOM    272  HD1 HIS A  46       4.245 -11.685  20.276  1.00  8.64           H
ATOM    273  HD2 HIS A  46       5.804 -10.819  16.478  1.00  9.05           H
ATOM    274  HE1 HIS A  46       3.588 -13.595  18.740  1.00  9.67           H
ATOM    275  HE2 HIS A  46       4.513 -13.089  16.456  1.00  9.73           H
ATOM    276  N   TYR A  48      10.904 -11.005  20.446  1.00  5.28           N
ATOM    277  CA  TYR A  48      11.779 -11.633  21.424  1.00  5.62           C
ATOM    278  C   TYR A  48      11.316 -13.035  21.824  1.00  5.56           C
ATOM    279  O   TYR A  48      12.084 -13.789  22.427  1.00  6.59           O
ATOM    280  CB  TYR A  48      11.947 -10.781  22.702  1.00  5.63           C
ATOM    281  CG  TYR A  48      12.492  -9.392  22.446  1.00  5.34           C
ATOM    282  CD1 TYR A  48      13.094  -9.011  21.244  1.00  5.14           C
ATOM    283  CD2 TYR A  48      12.386  -8.416  23.442  1.00  5.29           C
ATOM    284  CE1 TYR A  48      13.541  -7.710  21.039  1.00  5.16           C
ATOM    285  CE2 TYR A  48      12.821  -7.123  23.249  1.00  5.38           C
ATOM    286  CZ  TYR A  48      13.406  -6.752  22.046  1.00  5.02           C
ATOM    287  OH  TYR A  48      13.814  -5.448  21.846  1.00  5.46           O
ATOM    288  OXT TYR A  48      10.178 -13.411  21.544  1.00  6.59           O
ATOM    289  H1  TYR A  48      10.526 -11.730  19.803  1.00  5.28           H
ATOM    290  H2  TYR A  48      10.118 -10.533  20.937  1.00  5.28           H
ATOM    291  H3  TYR A  48      11.443 -10.303  19.899  1.00  5.28           H
ATOM    292  HA  TYR A  48      12.752 -11.717  20.940  1.00  5.62           H
ATOM    293  HB2 TYR A  48      10.974 -10.673  23.181  1.00  5.63           H
ATOM    294  HB3 TYR A  48      12.638 -11.290  23.374  1.00  5.63           H
ATOM    295  HD1 TYR A  48      13.215  -9.742  20.458  1.00  5.14           H
ATOM    296  HD2 TYR A  48      11.949  -8.684  24.393  1.00  5.29           H
ATOM    297  HE1 TYR A  48      13.994  -7.439  20.097  1.00  5.16           H
ATOM    298  HE2 TYR A  48      12.706  -6.394  24.038  1.00  5.38           H
ATOM    299  HH  TYR A  48      14.151  -5.339  20.932  1.00  5.46           H
ATOM    300  N   GLU A  51       7.300 -12.944  25.525  0.96  5.56           N
ATOM    301  CA  GLU A  51       6.325 -12.098  26.207  0.96  5.58           C
ATOM    302  C   GLU A  51       5.406 -12.892  27.145  0.96  5.72           C
ATOM    303  O   GLU A  51       4.997 -12.368  28.179  0.96  5.84           O
ATOM    304  CB  GLU A  51       5.521 -11.242  25.243  0.96  6.03           C
ATOM    305  CG  GLU A  51       6.371 -10.198  24.527  0.96  6.79           C
ATOM    306  CD  GLU A  51       5.608  -9.100  23.818  0.96  6.21           C
ATOM    307  OE1 GLU A  51       4.708  -9.443  23.001  0.96  7.04           O
ATOM    308  OE2 GLU A  51       5.943  -7.915  24.023  0.96  6.90           O
ATOM    309  OXT GLU A  51       5.081 -14.045  26.864  0.96  5.84           O
ATOM    310  H1  GLU A  51       7.867 -13.457  26.230  0.96  5.56           H
ATOM    311  H2  GLU A  51       6.802 -13.626  24.918  0.96  5.56           H
ATOM    312  H3  GLU A  51       7.925 -12.352  24.941  0.96  5.56           H
ATOM    313  HA  GLU A  51       6.890 -11.407  26.832  0.96  5.58           H
ATOM    314  HB2 GLU A  51       5.071 -11.886  24.487  0.96  6.03           H
ATOM    315  HB3 GLU A  51       4.742 -10.719  25.798  0.96  6.03           H
ATOM    316  HG2 GLU A  51       7.016  -9.719  25.264  0.96  6.79           H
ATOM    317  HG3 GLU A  51       6.976 -10.706  23.776  0.96  6.79           H
ATOM    318  N   GLN A  59       2.111 -10.397  36.105  1.00  7.84           N
ATOM    319  CA  GLN A  59       0.808 -10.805  36.700  1.00  7.99           C
ATOM    320  C   GLN A  59       0.997 -11.306  38.127  1.00  7.95           C
ATOM    321  O   GLN A  59       0.194 -11.005  39.011  1.00  8.84           O
ATOM    322  CB  GLN A  59       0.149 -11.888  35.841  1.00  9.00           C
ATOM    323  CG  GLN A  59      -1.144 -12.462  36.414  0.65  8.60           C
ATOM    324  CD  GLN A  59      -2.230 -11.421  36.658  0.65 17.11           C
ATOM    325  OE1 GLN A  59      -3.114 -11.632  37.487  0.65 19.90           O
ATOM    326  NE2 GLN A  59      -2.174 -10.303  35.939  0.65 19.10           N
ATOM    327  OXT GLN A  59       1.956 -12.017  38.426  1.00  8.84           O
ATOM    328  H1  GLN A  59       2.548  -9.662  36.697  1.00  7.84           H
ATOM    329  H2  GLN A  59       2.742 -11.222  36.054  1.00  7.84           H
ATOM    330  H3  GLN A  59       1.952 -10.022  35.147  1.00  7.84           H
ATOM    331  HA  GLN A  59       0.140  -9.944  36.731  1.00  7.99           H
ATOM    332  HB2 GLN A  59      -0.086 -11.460  34.866  1.00  9.00           H
ATOM    333  HB3 GLN A  59       0.852 -12.713  35.727  1.00  9.00           H
ATOM    334  HG2 GLN A  59      -1.541 -13.197  35.714  0.65  8.60           H
ATOM    335  HG3 GLN A  59      -0.922 -12.939  37.369  0.65  8.60           H
ATOM    336 HE21 GLN A  59      -2.880  -9.578  36.068  0.65 19.10           H
ATOM    337 HE22 GLN A  59      -1.426 -10.170  35.258  0.65 19.10           H
ATOM    338  N   LYS A  61       3.284 -10.390  40.212  1.00  7.32           N
ATOM    339  CA  LYS A  61       3.609  -9.300  41.175  1.00  7.55           C
ATOM    340  C   LYS A  61       2.433  -8.343  41.338  1.00  7.59           C
ATOM    341  O   LYS A  61       2.253  -7.743  42.397  1.00  8.98           O
ATOM    342  CB  LYS A  61       4.851  -8.534  40.712  1.00  7.67           C
ATOM    343  CG  LYS A  61       6.139  -9.343  40.770  1.00  7.50           C
ATOM    344  CD  LYS A  61       6.589  -9.594  42.203  1.00  7.73           C
ATOM    345  CE  LYS A  61       7.644 -10.682  42.273  1.00  8.07           C
ATOM    346  NZ  LYS A  61       7.802 -11.210  43.656  1.00  9.05           N
ATOM    347  OXT LYS A  61       1.636  -8.153  40.419  1.00  8.98           O
ATOM    348  H1  LYS A  61       2.291 -10.674  40.332  1.00  7.32           H
ATOM    349  H2  LYS A  61       3.433 -10.049  39.240  1.00  7.32           H
ATOM    350  H3  LYS A  61       3.903 -11.206  40.392  1.00  7.32           H
ATOM    351  HA  LYS A  61       3.822  -9.738  42.150  1.00  7.55           H
ATOM    352  HB2 LYS A  61       4.703  -8.221  39.679  1.00  7.67           H
ATOM    353  HB3 LYS A  61       4.980  -7.660  41.351  1.00  7.67           H
ATOM    354  HG2 LYS A  61       5.978 -10.308  40.290  1.00  7.50           H
ATOM    355  HG3 LYS A  61       6.930  -8.797  40.256  1.00  7.50           H
ATOM    356  HD2 LYS A  61       7.014  -8.678  42.613  1.00  7.73           H
ATOM    357  HD3 LYS A  61       5.733  -9.908  42.800  1.00  7.73           H
ATOM    358  HE2 LYS A  61       7.353 -11.507  41.623  1.00  8.07           H
ATOM    359  HE3 LYS A  61       8.602 -10.275  41.952  1.00  8.07           H
ATOM    360  HZ1 LYS A  61       6.883 -11.536  44.019  1.00  9.05           H
ATOM    361  HZ2 LYS A  61       8.468 -12.009  43.657  1.00  9.05           H
ATOM    362  HZ3 LYS A  61       8.168 -10.465  44.282  1.00  9.05           H
ATOM    363  N   PHE A  73       5.076   0.601  34.017  1.00  6.31           N
ATOM    364  CA  PHE A  73       5.293   1.140  32.648  1.00  6.11           C
ATOM    365  C   PHE A  73       5.841   0.057  31.727  1.00  5.66           C
ATOM    366  O   PHE A  73       7.033  -0.253  31.746  1.00  6.18           O
ATOM    367  CB  PHE A  73       6.251   2.333  32.682  1.00  6.48           C
ATOM    368  CG  PHE A  73       6.114   3.243  31.496  1.00  6.27           C
ATOM    369  CD1 PHE A  73       6.701   2.921  30.284  1.00  6.69           C
ATOM    370  CD2 PHE A  73       5.385   4.417  31.591  1.00  6.82           C
ATOM    371  CE1 PHE A  73       6.568   3.754  29.191  1.00  6.86           C
ATOM    372  CE2 PHE A  73       5.249   5.254  30.502  1.00  7.14           C
ATOM    373  CZ  PHE A  73       5.842   4.922  29.301  1.00  7.40           C
ATOM    374  OXT PHE A  73       5.102  -0.534  30.941  1.00  6.18           O
ATOM    375  H1  PHE A  73       4.384  -0.175  33.979  1.00  6.31           H
ATOM    376  H2  PHE A  73       5.976   0.244  34.396  1.00  6.31           H
ATOM    377  H3  PHE A  73       4.715   1.356  34.634  1.00  6.31           H
ATOM    378  HA  PHE A  73       4.342   1.487  32.246  1.00  6.11           H
ATOM    379  HB2 PHE A  73       6.050   2.919  33.578  1.00  6.48           H
ATOM    380  HB3 PHE A  73       7.275   1.961  32.701  1.00  6.48           H
ATOM    381  HD1 PHE A  73       7.269   2.007  30.193  1.00  6.69           H
ATOM    382  HD2 PHE A  73       4.918   4.680  32.528  1.00  6.82           H
ATOM    383  HE1 PHE A  73       7.033   3.492  28.252  1.00  6.86           H
ATOM    384  HE2 PHE A  73       4.680   6.167  30.590  1.00  7.14           H
ATOM    385  HZ  PHE A  73       5.737   5.575  28.447  1.00  7.40           H
ATOM    386  N   HIS A  83       3.256  -4.330   9.714  1.00  7.20           N
ATOM    387  CA  HIS A  83       3.044  -2.948   9.283  1.00  7.73           C
ATOM    388  C   HIS A  83       1.724  -2.578   8.658  1.00  9.75           C
ATOM    389  O   HIS A  83       1.367  -1.374   8.795  1.00 11.91           O
ATOM    390  CB  HIS A  83       4.237  -2.349   8.596  1.00  7.58           C
ATOM    391  CG  HIS A  83       5.411  -2.040   9.459  1.00  7.27           C
ATOM    392  ND1 HIS A  83       6.312  -1.045   9.099  1.00  7.97           N
ATOM    393  CD2 HIS A  83       5.872  -2.559  10.632  1.00  7.60           C
ATOM    394  CE1 HIS A  83       7.248  -1.007  10.015  1.00  8.28           C
ATOM    395  NE2 HIS A  83       7.029  -1.895  10.964  1.00  8.02           N
ATOM    396  OXT HIS A  83       1.036  -3.399   8.051  1.00 11.91           O
ATOM    397  H1  HIS A  83       2.343  -4.826   9.748  1.00  7.20           H
ATOM    398  H2  HIS A  83       3.886  -4.810   9.041  1.00  7.20           H
ATOM    399  H3  HIS A  83       3.690  -4.336  10.659  1.00  7.20           H
ATOM    400  HA  HIS A  83       2.943  -2.420  10.231  1.00  7.73           H
ATOM    401  HB2 HIS A  83       4.576  -3.050   7.833  1.00  7.58           H
ATOM    402  HB3 HIS A  83       3.926  -1.413   8.131  1.00  7.58           H
ATOM    403  HD1 HIS A  83       6.255  -0.452   8.271  1.00  7.97           H
ATOM    404  HD2 HIS A  83       5.410  -3.352  11.201  1.00  7.60           H
ATOM    405  HE1 HIS A  83       8.092  -0.333   9.995  1.00  8.28           H
ATOM    406  HE2 HIS A  83       7.608  -2.058  11.788  1.00  8.02           H
ATOM    407  N   HIS A 110       8.795  -1.074  15.798  1.00  5.28           N
ATOM    408  CA  HIS A 110      10.114  -1.596  16.168  1.00  5.08           C
ATOM    409  C   HIS A 110      11.215  -1.099  15.204  1.00  5.18           C
ATOM    410  O   HIS A 110      12.336  -0.815  15.643  1.00  5.42           O
ATOM    411  CB  HIS A 110      10.061  -3.124  16.251  1.00  5.02           C
ATOM    412  CG  HIS A 110      11.105  -3.778  17.108  1.00  5.27           C
ATOM    413  ND1 HIS A 110      10.783  -4.949  17.794  1.00  5.41           N
ATOM    414  CD2 HIS A 110      12.389  -3.496  17.364  1.00  5.30           C
ATOM    415  CE1 HIS A 110      11.908  -5.305  18.436  1.00  5.73           C
ATOM    416  NE2 HIS A 110      12.907  -4.460  18.205  1.00  5.70           N
ATOM    417  OXT HIS A 110      10.977  -0.986  14.002  1.00  5.42           O
ATOM    418  H1  HIS A 110       8.836  -0.036  15.743  1.00  5.28           H
ATOM    419  H2  HIS A 110       8.517  -1.460  14.873  1.00  5.28           H
ATOM    420  H3  HIS A 110       8.097  -1.356  16.516  1.00  5.28           H
ATOM    421  HA  HIS A 110      10.396  -1.228  17.154  1.00  5.08           H
ATOM    422  HB2 HIS A 110       9.090  -3.409  16.655  1.00  5.02           H
ATOM    423  HB3 HIS A 110      10.177  -3.523  15.243  1.00  5.02           H
ATOM    424  HD1 HIS A 110       9.885  -5.432  17.806  1.00  5.41           H
ATOM    425  HD2 HIS A 110      12.933  -2.648  16.974  1.00  5.30           H
ATOM    426  HE1 HIS A 110      11.991  -6.177  19.067  1.00  5.73           H
ATOM    427  HE2 HIS A 110      13.857  -4.513  18.572  1.00  5.70           H
TER
END
"""

pdb_nap = """\
CRYST1   49.428   67.042   47.317  90.00  92.09  90.00 P 1 21 1
HETATM 6531  C1B NAP A1318      25.174  -8.368  30.496  1.00  7.57           C
HETATM 6532  C1D NAP A1318      16.360  -3.542  23.985  1.00  5.04           C
HETATM 6533  C2A NAP A1318      28.237  -7.356  33.370  1.00 10.59           C
HETATM 6534  C2B NAP A1318      24.028  -9.367  30.341  1.00  7.14           C
HETATM 6535  C2D NAP A1318      16.098  -5.012  24.340  1.00  5.13           C
HETATM 6536  C2N NAP A1318      15.954  -2.932  21.621  1.00  5.03           C
HETATM 6537  C3B NAP A1318      23.819  -9.427  28.820  1.00  6.84           C
HETATM 6538  C3D NAP A1318      17.352  -5.397  25.134  1.00  5.04           C
HETATM 6539  C3N NAP A1318      16.344  -2.888  20.300  1.00  5.19           C
HETATM 6540  C4A NAP A1318      26.199  -7.391  32.550  1.00  7.81           C
HETATM 6541  C4B NAP A1318      24.334  -8.061  28.340  1.00  6.55           C
HETATM 6542  C4D NAP A1318      17.757  -4.075  25.755  1.00  5.03           C
HETATM 6543  C4N NAP A1318      17.578  -3.419  19.946  1.00  5.88           C
HETATM 6544  C5A NAP A1318      25.704  -6.670  33.616  1.00  7.77           C
HETATM 6545  C5B NAP A1318      23.211  -7.088  27.997  1.00  6.39           C
HETATM 6546  C5D NAP A1318      19.239  -3.892  26.095  1.00  5.23           C
HETATM 6547  C5N NAP A1318      18.387  -3.969  20.923  1.00  5.86           C
HETATM 6548  C6A NAP A1318      26.625  -6.298  34.605  1.00  8.69           C
HETATM 6549  C6N NAP A1318      17.946  -3.986  22.223  1.00  5.60           C
HETATM 6550  C7N NAP A1318      15.478  -2.301  19.225  1.00  5.39           C
HETATM 6551  C8A NAP A1318      24.052  -7.042  32.361  1.00  7.97           C
HETATM 6552  N1A NAP A1318      27.900  -6.656  34.449  1.00 10.17           N
HETATM 6553  N1N NAP A1318      16.755  -3.469  22.544  1.00  5.15           N
HETATM 6554  N3A NAP A1318      27.464  -7.767  32.380  1.00  9.08           N
HETATM 6555  N6A NAP A1318      26.272  -5.593  35.679  1.00  9.36           N
HETATM 6556  N7A NAP A1318      24.361  -6.465  33.478  1.00  8.09           N
HETATM 6557  N7N NAP A1318      14.399  -1.623  19.624  1.00  5.72           N
HETATM 6558  N9A NAP A1318      25.120  -7.625  31.742  1.00  7.62           N
HETATM 6559  O1A NAP A1318      23.716  -3.655  26.423  1.00  6.28           O
HETATM 6560  O1N NAP A1318      19.928  -6.584  25.646  1.00  6.00           O
HETATM 6561  O1X NAP A1318      21.976 -11.287  31.147  1.00  8.27           O
HETATM 6562  O2A NAP A1318      21.591  -4.538  27.640  1.00  5.96           O
HETATM 6563  O2B NAP A1318      24.447 -10.633  30.723  1.00  8.45           O
HETATM 6564  O2D NAP A1318      14.876  -5.138  25.006  1.00  5.27           O
HETATM 6565  O2N NAP A1318      20.947  -5.857  23.334  1.00  6.14           O
HETATM 6566  O2X NAP A1318      23.926 -12.901  31.576  1.00 10.73           O
HETATM 6567  O3  NAP A1318      22.284  -5.546  25.430  1.00  6.19           O
HETATM 6568  O3B NAP A1318      24.521 -10.506  28.276  1.00  7.01           O
HETATM 6569  O3D NAP A1318      17.019  -6.275  26.171  1.00  5.15           O
HETATM 6570  O3X NAP A1318      23.549 -10.874  33.125  1.00  9.18           O
HETATM 6571  O4B NAP A1318      25.134  -7.520  29.382  1.00  7.06           O
HETATM 6572  O4D NAP A1318      17.365  -3.078  24.796  1.00  5.16           O
HETATM 6573  O5B NAP A1318      23.769  -5.885  27.510  1.00  6.14           O
HETATM 6574  O5D NAP A1318      20.139  -4.164  25.053  1.00  5.29           O
HETATM 6575  O7N NAP A1318      15.798  -2.474  18.067  1.00  6.13           O
HETATM 6576  P2B NAP A1318      23.356 -11.513  31.755  1.00  8.76           P
HETATM 6577  PA  NAP A1318      22.805  -4.776  26.794  1.00  5.95           P
HETATM 6578  PN  NAP A1318      20.763  -5.668  24.808  1.00  5.69           P
HETATM 6579  H1B NAP A1318      26.132  -8.890  30.498  1.00  7.57           H
HETATM 6580  H1D NAP A1318      15.476  -2.915  24.095  1.00  5.04           H
HETATM 6581  H2A NAP A1318      29.282  -7.621  33.299  1.00 10.59           H
HETATM 6582  H2B NAP A1318      23.137  -9.043  30.878  1.00  7.14           H
HETATM 6583  H2D NAP A1318      16.113  -5.583  23.411  1.00  5.13           H
HETATM 6584  H2N NAP A1318      15.006  -2.545  21.966  1.00  5.03           H
HETATM 6585  H3B NAP A1318      22.766  -9.540  28.566  1.00  6.84           H
HETATM 6586  H3D NAP A1318      18.138  -5.788  24.488  1.00  5.04           H
HETATM 6587  H4B NAP A1318      24.979  -8.187  27.471  1.00  6.55           H
HETATM 6588  H4D NAP A1318      17.172  -3.890  26.657  1.00  5.03           H
HETATM 6589  H4N NAP A1318      17.903  -3.403  18.917  1.00  5.88           H
HETATM 6590  H5N NAP A1318      19.356  -4.384  20.688  1.00  5.86           H
HETATM 6591  H6N NAP A1318      18.531  -4.409  23.027  1.00  5.60           H
HETATM 6592  H8A NAP A1318      23.054  -7.068  31.949  1.00  7.97           H
HETATM 6593 H51A NAP A1318      22.602  -6.879  28.876  1.00  6.39           H
HETATM 6594 H51N NAP A1318      19.359  -2.863  26.433  1.00  5.23           H
HETATM 6595 H52A NAP A1318      22.549  -7.515  27.244  1.00  6.39           H
HETATM 6596 H52N NAP A1318      19.447  -4.539  26.947  1.00  5.23           H
HETATM 6597 H61A NAP A1318      26.974  -5.333  36.371  1.00  9.36           H
HETATM 6598 H62A NAP A1318      25.299  -5.314  35.808  1.00  9.36           H
HETATM 6599 H71N NAP A1318      14.160  -1.497  20.608  1.00  5.72           H
HETATM 6600 H72N NAP A1318      13.746  -1.191  18.970  1.00  5.72           H
HETATM 6601 HO2N NAP A1318      14.172  -4.727  24.462  1.00  5.27           H
HETATM 6602 HO3A NAP A1318      24.877 -10.171  27.426  1.00  7.01           H
HETATM 6603 HO3N NAP A1318      17.836  -6.733  26.458  1.00  5.15           H
END
"""

residue_charges = {
  "ARG": 1, "LYS": 1, "ASP": -1, "GLU": -1,
  "ALA": 0, "ASN": 0, "CYS": 0, "GLN": 0, "GLY": 0, "ILE": 0, "LEU": 0,
  "MET": 0, "PHE": 0, "PRO": 0, "SER": 0, "THR": 0, "TRP": 0, "TYR": 0,
  "VAL": 0,
  }

pdb_cyn = """\
CRYST1  187.034  187.034  274.861  90.00  90.00  90.00 I 41 2 2
HETATM12894  C   CYN A 800      75.805  -9.221  17.898  1.00 14.50           C
HETATM12895  N   CYN A 800      76.820  -9.146  17.327  1.00 11.26           N
"""

pdb_cmo = """\
CRYST1   63.800   30.630   34.420  90.00 105.80  90.00 P 1 21 1
HETATM 1417  C   CMO A 157      16.250  26.974   4.896  0.73 11.14           C
HETATM 1418  O   CMO A 157      17.216  26.470   4.820  0.73 15.03           O
"""

pdb_rra_no_h39 = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
HETATM    1  N03 RRA A   1       8.499  10.530  10.130  1.00 20.00           N
HETATM    2  C37 RRA A   1       9.414   9.411   9.956  1.00 20.00           C
HETATM    3  C38 RRA A   1      10.806   9.855  10.018  1.00 20.00           C
HETATM    4  C39 RRA A   1      11.949  10.225  10.060  1.00 20.00           C
HETATM    5 HN03 RRA A   1       8.539  11.122   9.310  1.00 20.00           H
HETATM    6 HN0A RRA A   1       7.555  10.167  10.160  1.00 20.00           H
HETATM    7  H37 RRA A   1       9.246   8.695  10.764  1.00 20.00           H
HETATM    8 H37A RRA A   1       9.275   8.853   9.022  1.00 20.00           H
"""

pdb_6e8 = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C10 6E8 A   1      17.590  16.610  15.036  1.00 20.00           C
HETATM    2  N12 6E8 A   1      15.585  15.963  15.015  1.00 20.00           N
HETATM    3  C13 6E8 A   1      14.177  16.026  15.006  1.00 20.00           C
HETATM    4  C15 6E8 A   1      18.762  14.351  15.020  1.00 20.00           C
HETATM    5  C01 6E8 A   1      11.403  15.240  16.237  1.00 20.00           C
HETATM    6  C03 6E8 A   1      11.433  15.291  13.703  1.00 20.00           C
HETATM    7  C04 6E8 A   1      13.540  14.727  14.985  1.00 20.00           C
HETATM    8  C05 6E8 A   1      14.294  13.587  14.982  1.00 20.00           C
HETATM    9  C06 6E8 A   1      13.730  12.202  14.961  1.00 20.00           C
HETATM   10  N07 6E8 A   1      15.658  13.647  14.993  1.00 20.00           N
HETATM   11  C08 6E8 A   1      16.303  14.822  15.008  1.00 20.00           C
HETATM   12  C09 6E8 A   1      17.640  15.194  15.021  1.00 20.00           C
HETATM   13  N11 6E8 A   1      16.367  17.062  15.033  1.00 20.00           N
HETATM   14  O14 6E8 A   1      13.637  17.110  15.016  1.00 20.00           O
HETATM   15  N16 6E8 A   1      19.686  13.658  15.020  1.00 20.00           N
HETATM   16  H1  6E8 A   1      18.432  17.284  15.050  1.00 20.00           H
HETATM   17  H2  6E8 A   1      10.327  15.059  16.237  1.00 20.00           H
HETATM   18  H3  6E8 A   1      11.820  14.769  17.128  1.00 20.00           H
HETATM   19  H4  6E8 A   1      11.557  16.314  16.317  1.00 20.00           H
HETATM   20  H5  6E8 A   1      11.751  13.609  14.937  1.00 20.00           H
HETATM   21  H6  6E8 A   1      11.583  16.369  13.671  1.00 20.00           H
HETATM   22  H7  6E8 A   1      11.873  14.860  12.803  1.00 20.00           H
HETATM   23  H8  6E8 A   1      10.358  15.106  13.668  1.00 20.00           H
HETATM   24  H9  6E8 A   1      13.176  12.025  14.039  1.00 20.00           H
HETATM   25  H10 6E8 A   1      14.514  11.451  15.027  1.00 20.00           H
HETATM   26  H11 6E8 A   1      13.047  12.046  15.794  1.00 20.00           H
HETATM   27  H12 6E8 A   1      16.196  12.793  14.997  1.00 20.00           H
HETATM   28  C02 6E8 A   1      12.028  14.664  14.965  1.00 20.00           C
"""

pdb_ai0 = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C10 AI0 A   1      19.224  14.573  14.335  1.00 20.00           C
HETATM    2  C13 AI0 A   1      19.501  11.990  15.344  1.00 20.00           C
HETATM    3  C15 AI0 A   1      19.710  14.368  15.623  1.00 20.00           C
HETATM    4  C17 AI0 A   1      13.661  18.041  14.952  1.00 20.00           C
HETATM    5  C20 AI0 A   1      10.797  16.390  16.637  1.00 20.00           C
HETATM    6  C21 AI0 A   1      11.371  15.140  16.940  1.00 20.00           C
HETATM    7  C02 AI0 A   1      12.670  14.861  16.595  1.00 20.00           C
HETATM    8  C03 AI0 A   1      13.446  15.850  15.917  1.00 20.00           C
HETATM    9  C05 AI0 A   1      15.448  16.448  14.953  1.00 20.00           C
HETATM   10  C06 AI0 A   1      16.786  15.962  14.660  1.00 20.00           C
HETATM   11  C09 AI0 A   1      19.059  15.960  13.802  1.00 20.00           C
HETATM   12  C11 AI0 A   1      18.885  13.471  13.553  1.00 20.00           C
HETATM   13  C12 AI0 A   1      19.020  12.185  14.055  1.00 20.00           C
HETATM   14  C14 AI0 A   1      19.848  13.083  16.127  1.00 20.00           C
HETATM   15  C16 AI0 A   1      14.947  17.732  14.615  1.00 20.00           C
HETATM   16  C18 AI0 A   1      12.850  17.102  15.622  1.00 20.00           C
HETATM   17  C19 AI0 A   1      11.513  17.361  15.991  1.00 20.00           C
HETATM   18  N04 AI0 A   1      14.711  15.554  15.583  1.00 20.00           N
HETATM   19  N07 AI0 A   1      17.730  16.598  14.036  1.00 20.00           N
HETATM   20  O08 AI0 A   1      17.655  17.764  13.569  1.00 20.00           O
HETATM   21  H1  AI0 A   1      19.609  10.986  15.736  1.00 20.00           H
HETATM   22  H2  AI0 A   1      19.985  15.220  16.235  1.00 20.00           H
HETATM   23  H3  AI0 A   1      13.252  19.014  14.706  1.00 20.00           H
HETATM   24  H4  AI0 A   1       9.771  16.573  16.926  1.00 20.00           H
HETATM   25  H5  AI0 A   1      10.775  14.393  17.453  1.00 20.00           H
HETATM   26  H6  AI0 A   1      17.009  14.963  14.998  1.00 20.00           H
HETATM   27  H8  AI0 A   1      19.198  15.990  12.721  1.00 20.00           H
HETATM   28  H9  AI0 A   1      19.781  16.643  14.250  1.00 20.00           H
HETATM   29  H10 AI0 A   1      18.513  13.621  12.547  1.00 20.00           H
HETATM   30  H11 AI0 A   1      18.755  11.335  13.440  1.00 20.00           H
HETATM   31  H12 AI0 A   1      20.229  12.935  17.129  1.00 20.00           H
HETATM   32  H13 AI0 A   1      15.569  18.446  14.103  1.00 20.00           H
HETATM   33  H14 AI0 A   1      11.071  18.321  15.759  1.00 20.00           H
HETATM   34  H15 AI0 A   1      12.668  13.095  17.301  1.00 20.00           H
HETATM   35  O01 AI0 A   1      13.278  13.695  16.855  1.00 20.00           O
"""

pdb_4po = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C1  4PO A   1      11.811  14.320  16.282  1.00 20.00           C
HETATM    2  N1  4PO A   1      13.481  15.575  14.937  1.00 20.00           N
HETATM    3  O1  4PO A   1      13.688  16.804  14.780  1.00 20.00           O
HETATM    4  C2  4PO A   1      11.773  14.242  13.761  1.00 20.00           C
HETATM    5  N2  4PO A   1      18.642  15.150  14.870  1.00 20.00           N
HETATM    6  O2  4PO A   1      19.907  15.253  14.824  1.00 20.00           O
HETATM    7  C3  4PO A   1      11.121  16.324  14.974  1.00 20.00           C
HETATM    8  C4  4PO A   1      12.034  15.108  14.992  1.00 20.00           C
HETATM    9  C5  4PO A   1      14.423  14.683  15.031  1.00 20.00           C
HETATM   10  C6  4PO A   1      15.842  14.926  14.970  1.00 20.00           C
HETATM   11  C7  4PO A   1      16.478  16.157  14.764  1.00 20.00           C
HETATM   12  C8  4PO A   1      17.849  16.237  14.719  1.00 20.00           C
HETATM   13  C9  4PO A   1      18.052  13.946  15.073  1.00 20.00           C
HETATM   14  C10 4PO A   1      16.689  13.820  15.124  1.00 20.00           C
HETATM   15  H1  4PO A   1      12.065  14.918  17.158  1.00 20.00           H
HETATM   16  H1A 4PO A   1      10.758  14.049  16.354  1.00 20.00           H
HETATM   17  H1B 4PO A   1      12.387  13.396  16.317  1.00 20.00           H
HETATM   18  H2  4PO A   1      10.726  13.937  13.750  1.00 20.00           H
HETATM   19  H2A 4PO A   1      11.971  14.796  12.842  1.00 20.00           H
HETATM   20  H2B 4PO A   1      12.381  13.338  13.754  1.00 20.00           H
HETATM   21  H3  4PO A   1      11.276  16.973  15.835  1.00 20.00           H
HETATM   22  H3A 4PO A   1      11.229  16.916  14.067  1.00 20.00           H
HETATM   23  H3B 4PO A   1      10.093  15.962  15.013  1.00 20.00           H
HETATM   24  H5  4PO A   1      14.102  13.661  15.165  1.00 20.00           H
HETATM   25  H7  4PO A   1      15.919  17.068  14.632  1.00 20.00           H
HETATM   26  H8  4PO A   1      18.369  17.169  14.558  1.00 20.00           H
HETATM   27  H9  4PO A   1      18.725  13.111  15.190  1.00 20.00           H
HETATM   28  H10 4PO A   1      16.282  12.831  15.290  1.00 20.00           H
"""

pdb_4ka = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C1  4KA A   1      15.273  14.158  14.998  1.00 20.00           C
HETATM    2  C2  4KA A   1      15.842  15.439  14.950  1.00 20.00           C
HETATM    3  N3  4KA A   1      13.633  15.658  14.886  1.00 20.00           N
HETATM    4  N4  4KA A   1      14.808  16.313  14.886  1.00 20.00           N
HETATM    5  C5  4KA A   1      13.862  14.368  14.954  1.00 20.00           C
HETATM    6  N6  4KA A   1      17.331  13.891  15.067  1.00 20.00           N
HETATM    7  N7  4KA A   1      16.201  13.203  15.070  1.00 20.00           N
HETATM    8  C8  4KA A   1      17.208  15.238  14.998  1.00 20.00           C
HETATM    9  C9  4KA A   1      12.767  13.362  14.974  1.00 20.00           C
HETATM   10  H1  4KA A   1      14.820  17.316  14.828  1.00 20.00           H
HETATM   11  H2  4KA A   1      18.207  13.395  15.119  1.00 20.00           H
HETATM   12  H3  4KA A   1      18.063  15.890  14.988  1.00 20.00           H
HETATM   13  H4  4KA A   1      12.812  12.751  15.877  1.00 20.00           H
HETATM   14  H5  4KA A   1      11.793  13.846  14.940  1.00 20.00           H
HETATM   15  H6  4KA A   1      12.841  12.684  14.123  1.00 20.00           H
"""

pdb_801 = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C1  801 A   1      18.215  15.283  15.039  1.00 20.00           C
HETATM    2  C2  801 A   1      18.027  13.896  15.191  1.00 20.00           C
HETATM    3  C3  801 A   1      16.762  13.345  15.244  1.00 20.00           C
HETATM    4  C4  801 A   1      15.687  14.217  15.131  1.00 20.00           C
HETATM    5  C5  801 A   1      15.854  15.610  14.974  1.00 20.00           C
HETATM    6  C6  801 A   1      17.130  16.152  14.931  1.00 20.00           C
HETATM    7  C7  801 A   1      19.575  15.825  15.002  1.00 20.00           C
HETATM    8  N1  801 A   1      19.816  17.008  15.520  1.00 20.00           N
HETATM    9  N2  801 A   1      20.541  15.125  14.452  1.00 20.00           N
HETATM   10  N3  801 A   1      14.344  14.038  15.135  1.00 20.00           N
HETATM   11  N4  801 A   1      14.637  16.229  14.883  1.00 20.00           N
HETATM   12  C8  801 A   1      13.748  15.266  14.985  1.00 20.00           C
HETATM   13  C1' 801 A   1      12.300  15.349  14.960  1.00 20.00           C
HETATM   14  N2' 801 A   1      11.689  14.164  15.086  1.00 20.00           N
HETATM   15  C3' 801 A   1      10.378  14.086  15.081  1.00 20.00           C
HETATM   16  C4' 801 A   1       9.579  15.231  14.944  1.00 20.00           C
HETATM   17  C5' 801 A   1      10.175  16.456  14.813  1.00 20.00           C
HETATM   18  C6' 801 A   1      11.607  16.606  14.814  1.00 20.00           C
HETATM   19  O6' 801 A   1      12.166  17.720  14.699  1.00 20.00           O
HETATM   20  HC2 801 A   1      18.882  13.243  15.303  1.00 20.00           H
HETATM   21  HC3 801 A   1      16.625  12.280  15.375  1.00 20.00           H
HETATM   22  HC6 801 A   1      17.263  17.217  14.788  1.00 20.00           H
HETATM   23 HH11 801 A   1      19.116  17.482  16.066  1.00 20.00           H
HETATM   24 HH12 801 A   1      20.725  17.441  15.469  1.00 20.00           H
HETATM   25 HH21 801 A   1      21.501  15.432  14.466  1.00 20.00           H
HETATM   26 HH22 801 A   1      20.338  14.286  13.934  1.00 20.00           H
HETATM   27  HN3 801 A   1      13.830  13.176  15.232  1.00 20.00           H
HETATM   28 HC3' 801 A   1       9.934  13.102  15.187  1.00 20.00           H
HETATM   29 HC4' 801 A   1       8.499  15.137  14.941  1.00 20.00           H
HETATM   30 HC5' 801 A   1       9.571  17.350  14.705  1.00 20.00           H
"""

pdb_azh = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  N   AZH A   1      12.492  16.028  15.514  1.00 20.00           N
HETATM    2  CA  AZH A   1      13.240  14.994  14.824  1.00 20.00           C
HETATM    3  CB  AZH A   1      14.469  14.457  15.582  1.00 20.00           C
HETATM    4  CG  AZH A   1      15.472  15.502  16.029  1.00 20.00           C
HETATM    5  ND  AZH A   1      15.961  16.258  14.846  1.00 20.00           N
HETATM    6  NE  AZH A   1      17.040  16.312  14.449  1.00 20.00           N
HETATM    7  NZ  AZH A   1      18.115  16.565  14.055  1.00 20.00           N
HETATM    8  C   AZH A   1      12.335  13.769  14.543  1.00 20.00           C
HETATM    9  O   AZH A   1      12.541  13.157  13.478  1.00 20.00           O
HETATM   10  OX0 AZH A   1      11.514  13.481  15.436  1.00 20.00           O
HETATM   11  H   AZH A   1      12.153  15.671  16.398  1.00 20.00           H
HETATM   12  HN2 AZH A   1      13.060  16.843  15.707  1.00 20.00           H
HETATM   13  HA  AZH A   1      13.577  15.405  13.867  1.00 20.00           H
HETATM   14 HB1C AZH A   1      14.139  13.971  16.504  1.00 20.00           H
HETATM   15 HB2C AZH A   1      14.982  13.699  14.987  1.00 20.00           H
HETATM   16 HG1C AZH A   1      15.014  16.265  16.657  1.00 20.00           H
HETATM   17 HG2C AZH A   1      16.327  15.071  16.546  1.00 20.00           H
HETATM   18  HZ  AZH A   1      18.486  15.924  13.343  1.00 20.00           H
"""

pdb_yip = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C3  YIP A   1      16.772  13.664  15.055  1.00 20.00           C
HETATM    2  C2  YIP A   1      18.102  14.035  15.045  1.00 20.00           C
HETATM    3  C14 YIP A   1      18.497  15.366  15.039  1.00 20.00           C
HETATM    4  C13 YIP A   1      17.507  16.334  15.050  1.00 20.00           C
HETATM    5  C12 YIP A   1      16.159  15.999  15.068  1.00 20.00           C
HETATM    6  C4  YIP A   1      15.787  14.656  15.069  1.00 20.00           C
HETATM    7  O5  YIP A   1      14.517  14.217  15.083  1.00 20.00           O
HETATM    8  C6  YIP A   1      13.458  15.172  15.039  1.00 20.00           C
HETATM    9  C7  YIP A   1      12.177  14.425  15.012  1.00 20.00           C
HETATM   10  N11 YIP A   1      11.570  14.017  13.905  1.00 20.00           N
HETATM   11  N10 YIP A   1      10.495  13.381  14.329  1.00 20.00           N
HETATM   12  N9  YIP A   1      10.456  13.404  15.630  1.00 20.00           N
HETATM   13  N8  YIP A   1      11.501  14.059  16.095  1.00 20.00           N
HETATM   14 CL1  YIP A   1      19.315  12.794  15.029  1.00 20.00          CL
HETATM   15  H13 YIP A   1      17.787  17.380  15.044  1.00 20.00           H
HETATM   16  H12 YIP A   1      15.425  16.791  15.075  1.00 20.00           H
HETATM   17  H14 YIP A   1      19.544  15.635  15.027  1.00 20.00           H
HETATM   18  H3  YIP A   1      16.483  12.620  15.056  1.00 20.00           H
HETATM   19 H61C YIP A   1      13.497  15.824  15.916  1.00 20.00           H
HETATM   20 H62C YIP A   1      13.549  15.795  14.144  1.00 20.00           H
"""

pdb_khj = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C14 KHJ A   1      19.954  15.010  15.098  1.00 20.00           C
HETATM    2  N2  KHJ A   1      18.487  14.991  15.087  1.00 20.00           N
HETATM    3  C12 KHJ A   1      17.828  16.104  14.740  1.00 20.00           C
HETATM    4  C8  KHJ A   1      16.456  16.139  14.741  1.00 20.00           C
HETATM    5  C4  KHJ A   1      15.740  15.001  15.101  1.00 20.00           C
HETATM    6  C6  KHJ A   1      16.450  13.859  15.452  1.00 20.00           C
HETATM    7  C10 KHJ A   1      17.825  13.884  15.439  1.00 20.00           C
HETATM    8  C3  KHJ A   1      14.268  15.009  15.108  1.00 20.00           C
HETATM    9  C5  KHJ A   1      13.545  13.896  14.689  1.00 20.00           C
HETATM   10  C9  KHJ A   1      12.172  13.935  14.703  1.00 20.00           C
HETATM   11  C7  KHJ A   1      13.564  16.130  15.534  1.00 20.00           C
HETATM   12  C11 KHJ A   1      12.190  16.110  15.530  1.00 20.00           C
HETATM   13  N1  KHJ A   1      11.521  15.028  15.118  1.00 20.00           N
HETATM   14  C13 KHJ A   1      10.054  15.048  15.080  1.00 20.00           C
HETATM   15  H1  KHJ A   1      20.293  15.634  15.921  1.00 20.00           H
HETATM   16  H2  KHJ A   1      20.323  13.999  15.228  1.00 20.00           H
HETATM   17  H3  KHJ A   1      20.312  15.411  14.155  1.00 20.00           H
HETATM   18  H4  KHJ A   1      18.425  16.959  14.462  1.00 20.00           H
HETATM   19  H5  KHJ A   1      15.964  17.052  14.438  1.00 20.00           H
HETATM   20  H6  KHJ A   1      15.956  12.948  15.757  1.00 20.00           H
HETATM   21  H7  KHJ A   1      18.415  13.023  15.712  1.00 20.00           H
HETATM   22  H8  KHJ A   1      14.031  13.000  14.332  1.00 20.00           H
HETATM   23  H9  KHJ A   1      11.571  13.099  14.379  1.00 20.00           H
HETATM   24  H10 KHJ A   1      14.064  17.018  15.893  1.00 20.00           H
HETATM   25  H11 KHJ A   1      11.605  16.955  15.858  1.00 20.00           H
HETATM   26  H12 KHJ A   1       9.730  15.318  14.079  1.00 20.00           H
HETATM   27  H13 KHJ A   1       9.677  14.065  15.341  1.00 20.00           H
HETATM   28  H14 KHJ A   1       9.688  15.777  15.795  1.00 20.00           H
"""

pdb_hem = """\
CRYST1  187.034  187.034  274.861  90.00  90.00  90.00 I 41 2 2
HETATM    1  NB  HEM A 700      73.398  -9.744  16.450  1.00 14.45           N
HETATM    2  ND  HEM A 700      74.648  -8.466  20.141  1.00 13.99           N
HETATM    3  C1A HEM A 700      74.303  -6.071  18.267  1.00 14.20           C
HETATM    4  C1B HEM A 700      73.283  -8.990  15.297  1.00 13.78           C
HETATM    5  C1C HEM A 700      73.504 -12.109  18.321  1.00 15.25           C
HETATM    6  C1D HEM A 700      74.923  -9.270  21.242  1.00 11.58           C
HETATM    7  C2A HEM A 700      74.305  -4.935  17.368  1.00 13.36           C
HETATM    8  C2B HEM A 700      72.771  -9.829  14.243  1.00 14.97           C
HETATM    9  C2C HEM A 700      73.681 -13.271  19.167  1.00 13.71           C
HETATM   10  C2D HEM A 700      75.253  -8.443  22.380  1.00 13.08           C
HETATM   11  C3A HEM A 700      74.035  -5.379  16.141  1.00 14.95           C
HETATM   12  C3B HEM A 700      72.595 -11.049  14.764  1.00 13.49           C
HETATM   13  C3C HEM A 700      74.237 -12.848  20.320  1.00 13.78           C
HETATM   14  C3D HEM A 700      75.119  -7.015  21.873  1.00 13.77           C
HETATM   15  C4A HEM A 700      73.854  -6.812  16.225  1.00 15.63           C
HETATM   16  C4B HEM A 700      72.986 -11.027  16.164  1.00 14.12           C
HETATM   17  C4C HEM A 700      74.410 -11.424  20.238  1.00 13.93           C
HETATM   18  C4D HEM A 700      74.741  -7.116  20.473  1.00 15.03           C
HETATM   19  CAA HEM A 700      74.593  -3.465  17.773  1.00 14.61           C
HETATM   20  CAB HEM A 700      72.066 -12.282  14.034  1.00 13.08           C
HETATM   21  CAC HEM A 700      74.651 -13.637  21.584  1.00 14.78           C
HETATM   22  CAD HEM A 700      75.340  -5.743  22.712  1.00 16.11           C
HETATM   23  CBA HEM A 700      76.099  -3.301  17.565  1.00 18.59           C
HETATM   24  CBB HEM A 700      71.147 -13.036  14.658  1.00 10.45           C
HETATM   25  CBC HEM A 700      74.440 -14.944  21.723  1.00 15.89           C
HETATM   26  CBD HEM A 700      74.093  -5.530  23.570  1.00 18.61           C
HETATM   27  CGA HEM A 700      76.589  -1.937  18.000  1.00 22.42           C
HETATM   28  CGD HEM A 700      74.347  -4.318  24.444  1.00 21.21           C
HETATM   29  CHA HEM A 700      74.528  -6.036  19.635  1.00 13.26           C
HETATM   30  CHB HEM A 700      73.576  -7.653  15.176  1.00 14.47           C
HETATM   31  CHC HEM A 700      72.963 -12.094  17.048  1.00 14.71           C
HETATM   32  CHD HEM A 700      74.933 -10.642  21.241  1.00 13.22           C
HETATM   33  CMA HEM A 700      73.920  -4.548  14.841  1.00 12.71           C
HETATM   34  CMB HEM A 700      72.499  -9.363  12.791  1.00 13.61           C
HETATM   35  CMC HEM A 700      73.312 -14.730  18.768  1.00 13.99           C
HETATM   36  CMD HEM A 700      75.639  -8.872  23.818  1.00 13.18           C
HETATM   37  NA  HEM A 700      74.021  -7.203  17.535  1.00 14.28           N
HETATM   38  NC  HEM A 700      73.951 -10.993  19.013  1.00 13.28           N
HETATM   39  O1A HEM A 700      76.786  -1.048  17.132  1.00 21.24           O
HETATM   40  O1D HEM A 700      73.928  -3.189  24.061  1.00 20.65           O
HETATM   41  O2A HEM A 700      76.813  -1.736  19.222  1.00 21.07           O
HETATM   42  O2D HEM A 700      74.989  -4.479  25.514  1.00 21.26           O
HETATM   43 FE   HEM A 700      74.029  -9.104  18.288  1.00 14.50          FE3+
HETATM   44  HAB HEM A 700      72.381 -12.511  13.156  1.00 13.08           H
HETATM   45  HAC HEM A 700      75.079 -13.163  22.301  1.00 14.78           H
HETATM   46  HHA HEM A 700      74.537  -5.150  20.054  1.00 13.26           H
HETATM   47  HHB HEM A 700      73.587  -7.271  14.273  1.00 14.47           H
HETATM   48  HHC HEM A 700      72.522 -12.914  16.743  1.00 14.71           H
HETATM   49  HHD HEM A 700      75.341 -11.096  22.008  1.00 13.22           H
HETATM   50 HAA1 HEM A 700      74.356  -3.312  18.701  1.00 14.61           H
HETATM   51 HAA2 HEM A 700      74.100  -2.850  17.208  1.00 14.61           H
HETATM   52 HAD1 HEM A 700      75.473  -4.981  22.127  1.00 16.11           H
HETATM   53 HAD2 HEM A 700      76.118  -5.854  23.281  1.00 16.11           H
HETATM   54 HBA1 HEM A 700      76.562  -3.979  18.082  1.00 18.59           H
HETATM   55 HBA2 HEM A 700      76.299  -3.419  16.623  1.00 18.59           H
HETATM   56 HBB1 HEM A 700      70.791 -13.826  14.222  1.00 10.45           H
HETATM   57 HBB2 HEM A 700      70.840 -12.791  15.545  1.00 10.45           H
HETATM   58 HBC1 HEM A 700      74.717 -15.396  22.535  1.00 15.89           H
HETATM   59 HBC2 HEM A 700      74.009 -15.444  21.012  1.00 15.89           H
HETATM   60 HBD1 HEM A 700      73.322  -5.374  23.002  1.00 18.61           H
HETATM   61 HBD2 HEM A 700      73.934  -6.311  24.124  1.00 18.61           H
HETATM   62 HMA1 HEM A 700      74.506  -3.765  14.901  1.00 12.71           H
HETATM   63 HMA2 HEM A 700      74.188  -5.099  14.076  1.00 12.71           H
HETATM   64 HMA3 HEM A 700      72.993  -4.254  14.722  1.00 12.71           H
HETATM   65 HMB1 HEM A 700      71.769  -9.880  12.416  1.00 13.61           H
HETATM   66 HMB2 HEM A 700      72.261  -8.423  12.792  1.00 13.61           H
HETATM   67 HMB3 HEM A 700      73.296  -9.494  12.254  1.00 13.61           H
HETATM   68 HMC1 HEM A 700      73.406 -14.837  17.809  1.00 13.99           H
HETATM   69 HMC2 HEM A 700      73.905 -15.349  19.222  1.00 13.99           H
HETATM   70 HMC3 HEM A 700      72.395 -14.914  19.025  1.00 13.99           H
HETATM   71 HMD1 HEM A 700      75.349  -8.185  24.453  1.00 13.18           H
HETATM   72 HMD2 HEM A 700      75.201  -9.722  24.034  1.00 13.18           H
HETATM   73 HMD3 HEM A 700      76.611  -8.981  23.877  1.00 13.18           H
"""

pdb_zn = """\
HETATM  901 ZN    ZN B 901       3.994 -11.626  21.274  1.00 20.00          ZN
HETATM  902 ZN    ZN B 902       4.386 -13.722  15.652  1.00 20.00          ZN
"""

pdb_qpt = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1 CU   QPT A   1      14.379  18.184  15.000  1.00 20.00          CU2+
HETATM    2  C2A QPT A   1      17.485  16.435  15.000  1.00 20.00           C
HETATM    3  C2B QPT A   1      16.204  15.695  15.000  1.00 20.00           C
HETATM    4  C2C QPT A   1      12.515  16.435  15.000  1.00 20.00           C
HETATM    5  C2D QPT A   1      11.311  20.000  15.000  1.00 20.00           C
HETATM    6  C3A QPT A   1      18.689  15.740  15.000  1.00 20.00           C
HETATM    7  C3B QPT A   1      16.204  14.305  15.000  1.00 20.00           C
HETATM    8  C3C QPT A   1      11.311  15.740  15.000  1.00 20.00           C
HETATM    9  C3D QPT A   1      10.107  20.695  15.000  1.00 20.00           C
HETATM   10  C4A QPT A   1      19.893  16.435  15.000  1.00 20.00           C
HETATM   11  C4B QPT A   1      15.000  13.610  15.000  1.00 20.00           C
HETATM   12  C4C QPT A   1      10.107  16.435  15.000  1.00 20.00           C
HETATM   13  C4D QPT A   1      10.107  22.085  15.000  1.00 20.00           C
HETATM   14  C5A QPT A   1      19.893  17.825  15.000  1.00 20.00           C
HETATM   15  C5B QPT A   1      13.796  14.305  15.000  1.00 20.00           C
HETATM   16  C5C QPT A   1      10.107  17.825  15.000  1.00 20.00           C
HETATM   17  C5D QPT A   1      11.311  22.780  15.000  1.00 20.00           C
HETATM   18  C6A QPT A   1      18.689  18.520  15.000  1.00 20.00           C
HETATM   19  C6B QPT A   1      13.796  15.695  15.000  1.00 20.00           C
HETATM   20  C6C QPT A   1      11.311  18.520  15.000  1.00 20.00           C
HETATM   21  C6D QPT A   1      12.515  22.085  15.000  1.00 20.00           C
HETATM   22  N1A QPT A   1      17.485  17.825  15.000  1.00 20.00           N
HETATM   23  N1B QPT A   1      15.000  16.390  15.000  1.00 20.00           N
HETATM   24  N1C QPT A   1      12.515  17.825  15.000  1.00 20.00           N
HETATM   25  N1D QPT A   1      12.515  20.695  15.000  1.00 20.00           N
HETATM   26  H3A QPT A   1      18.689  14.660  15.000  1.00 20.00           H
HETATM   27  H3B QPT A   1      17.139  13.765  15.000  1.00 20.00           H
HETATM   28  H3C QPT A   1      11.311  14.660  15.000  1.00 20.00           H
HETATM   29  H3D QPT A   1       9.172  20.155  15.000  1.00 20.00           H
HETATM   30  H4A QPT A   1      20.828  15.895  15.000  1.00 20.00           H
HETATM   31  H4B QPT A   1      15.000  12.530  15.000  1.00 20.00           H
HETATM   32  H4C QPT A   1       9.172  15.895  15.000  1.00 20.00           H
HETATM   33  H4D QPT A   1       9.172  22.625  15.000  1.00 20.00           H
HETATM   34  H5A QPT A   1      20.828  18.365  15.000  1.00 20.00           H
HETATM   35  H5B QPT A   1      12.861  13.765  15.000  1.00 20.00           H
HETATM   36  H5C QPT A   1       9.172  18.365  15.000  1.00 20.00           H
HETATM   37  H5D QPT A   1      11.311  23.860  15.000  1.00 20.00           H
HETATM   38  H6A QPT A   1      18.689  19.600  15.000  1.00 20.00           H
HETATM   39  H6D QPT A   1      13.450  22.625  15.000  1.00 20.00           H
"""

cif_qpt = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
QPT QPT "Cu quaterpyridine" non-polymer 39 25 .

data_comp_QPT
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.charge
QPT CU   CU CU   0
QPT C2A  C  CR6  0
QPT C2B  C  CR6  0
QPT C2C  C  CR6  0
QPT C2D  C  CR6  0
QPT C3A  C  CR16 0
QPT C3B  C  CR16 0
QPT C3C  C  CR16 0
QPT C3D  C  CR16 0
QPT C4A  C  CR16 0
QPT C4B  C  CR16 0
QPT C4C  C  CR16 0
QPT C4D  C  CR16 0
QPT C5A  C  CR16 0
QPT C5B  C  CR16 0
QPT C5C  C  CR16 0
QPT C5D  C  CR16 0
QPT C6A  C  CR16 0
QPT C6B  C  CR6  0
QPT C6C  C  CR6  0
QPT C6D  C  CR16 0
QPT N1A  N  NRD6 0
QPT N1B  N  NRD6 0
QPT N1C  N  NRD6 0
QPT N1D  N  NRD6 0
QPT H3A  H  HCR6 0
QPT H3B  H  HCR6 0
QPT H3C  H  HCR6 0
QPT H3D  H  HCR6 0
QPT H4A  H  HCR6 0
QPT H4B  H  HCR6 0
QPT H4C  H  HCR6 0
QPT H4D  H  HCR6 0
QPT H5A  H  HCR6 0
QPT H5B  H  HCR6 0
QPT H5C  H  HCR6 0
QPT H5D  H  HCR6 0
QPT H6A  H  HCR6 0
QPT H6D  H  HCR6 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
QPT N1B  C2B  aromatic 1.390 0.020
QPT C2B  C3B  aromatic 1.390 0.020
QPT C3B  C4B  aromatic 1.390 0.020
QPT C4B  C5B  aromatic 1.390 0.020
QPT C5B  C6B  aromatic 1.390 0.020
QPT C6B  N1B  aromatic 1.390 0.020
QPT N1A  C2A  aromatic 1.390 0.020
QPT C2A  C3A  aromatic 1.390 0.020
QPT C3A  C4A  aromatic 1.390 0.020
QPT C4A  C5A  aromatic 1.390 0.020
QPT C5A  C6A  aromatic 1.390 0.020
QPT C6A  N1A  aromatic 1.390 0.020
QPT C2B  C2A  single   1.480 0.020
QPT N1C  C2C  aromatic 1.390 0.020
QPT C2C  C3C  aromatic 1.390 0.020
QPT C3C  C4C  aromatic 1.390 0.020
QPT C4C  C5C  aromatic 1.390 0.020
QPT C5C  C6C  aromatic 1.390 0.020
QPT C6C  N1C  aromatic 1.390 0.020
QPT C6B  C2C  single   1.480 0.020
QPT N1D  C2D  aromatic 1.390 0.020
QPT C2D  C3D  aromatic 1.390 0.020
QPT C3D  C4D  aromatic 1.390 0.020
QPT C4D  C5D  aromatic 1.390 0.020
QPT C5D  C6D  aromatic 1.390 0.020
QPT C6D  N1D  aromatic 1.390 0.020
QPT C6C  C2D  single   1.480 0.020
QPT C3B  H3B  single   1.080 0.020
QPT C4B  H4B  single   1.080 0.020
QPT C5B  H5B  single   1.080 0.020
QPT C3A  H3A  single   1.080 0.020
QPT C4A  H4A  single   1.080 0.020
QPT C5A  H5A  single   1.080 0.020
QPT C6A  H6A  single   1.080 0.020
QPT C3C  H3C  single   1.080 0.020
QPT C4C  H4C  single   1.080 0.020
QPT C5C  H5C  single   1.080 0.020
QPT C3D  H3D  single   1.080 0.020
QPT C4D  H4D  single   1.080 0.020
QPT C5D  H5D  single   1.080 0.020
QPT C6D  H6D  single   1.080 0.020
QPT CU   N1B  single   1.898 0.020
QPT CU   N1A  single   3.128 0.020
QPT CU   N1C  single   1.898 0.020
QPT CU   N1D  single   3.128 0.020
"""

pdb_bsl = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C1  BSL A   1      12.960  17.269  15.000  1.00 20.00           C
HETATM    2  C2  BSL A   1      13.615  16.134  15.000  1.00 20.00           C
HETATM    3  C3  BSL A   1      14.270  15.000  15.000  1.00 20.00           C
HETATM    4  C4  BSL A   1      15.730  15.000  15.000  1.00 20.00           C
HETATM    5  C5  BSL A   1      16.385  13.866  15.000  1.00 20.00           C
HETATM    6  C6  BSL A   1      17.040  12.731  15.000  1.00 20.00           C
HETATM    7  H11 BSL A   1      12.690  17.737  15.935  1.00 20.00           H
HETATM    8  H12 BSL A   1      12.690  17.737  14.065  1.00 20.00           H
HETATM    9  H3  BSL A   1      13.730  14.065  15.000  1.00 20.00           H
HETATM   10  H4  BSL A   1      16.270  15.935  15.000  1.00 20.00           H
HETATM   11  H61 BSL A   1      17.310  12.263  15.935  1.00 20.00           H
HETATM   12  H62 BSL A   1      17.310  12.263  14.065  1.00 20.00           H
"""

cif_bsl = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
BSL BSL "hexa-1,2,4,5-tetraene" non-polymer 12 6 .

data_comp_BSL
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.charge
BSL C1   C  C2   0
BSL C2   C  CSP  0
BSL C3   C  C1   0
BSL C4   C  C1   0
BSL C5   C  CSP  0
BSL C6   C  C2   0
BSL H11  H  HCH2 0
BSL H12  H  HCH2 0
BSL H3   H  HCH1 0
BSL H4   H  HCH1 0
BSL H61  H  HCH2 0
BSL H62  H  HCH2 0
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
BSL C1   C2   double   1.310 0.020
BSL C2   C3   double   1.310 0.020
BSL C3   C4   single   1.460 0.020
BSL C4   C5   double   1.310 0.020
BSL C5   C6   double   1.310 0.020
BSL C1   H11  single   1.080 0.020
BSL C1   H12  single   1.080 0.020
BSL C3   H3   single   1.080 0.020
BSL C4   H4   single   1.080 0.020
BSL C6   H61  single   1.080 0.020
BSL C6   H62  single   1.080 0.020
"""

def get_model(text, cif_text=None):
  inp = iotbx.pdb.input(lines=text.splitlines(), source_info=None)
  restraint_objects = None
  if cif_text is not None:
    cif_object = iotbx.cif.reader(input_string=cif_text).model()
    restraint_objects = [("ligand.cif", cif_object)]
  model = mmtbx.model.manager(model_input=inp,
    restraint_objects=restraint_objects, log=null_out())
  model.process(make_restraints=True)
  return model

def charges_by_residue(ed):
  """{(resname, resseq): charge} summed over the atoms of each residue"""
  rc = {}
  for atom in ed.hierarchy.atoms():
    rg = atom.parent().parent()
    key = (rg.unique_resnames()[0], rg.resseq.strip())
    rc[key] = rc.get(key, 0) - ed[atom.i_seq]
  return rc

def his_variants(text):
  """the second HIS without HD1 (HIE), the third without HE2 (HID)"""
  his = []
  out = []
  for l in text.splitlines():
    if l.startswith("ATOM") and l[17:20] == "HIS":
      resseq = l[22:26]
      if resseq not in his:
        his.append(resseq)
      name = l[12:16].strip()
      i = his.index(resseq)
      if (i == 1 and name == "HD1") or (i == 2 and name == "HE2"):
        continue
    out.append(l)
  assert len(his) == 3, his
  return "\n".join(out) + "\n", his

def test_amino_acids():
  text, his = his_variants(pdb_amino_acids)
  ed = electrons.run(model=get_model(text), return_formal_charges=True)
  expected = dict(residue_charges)
  expected["HIS"] = None
  found = charges_by_residue(ed)
  assert len(found) == 22, len(found)
  for (resname, resseq), charge in sorted(found.items()):
    if resname == "HIS":
      want = {his[0].strip(): 1, his[1].strip(): 0, his[2].strip(): 0}[resseq]
    else:
      want = residue_charges[resname]
    assert charge == want, (resname, resseq, charge, want)
  assert ed.get_total_charge() == 1, ed.get_total_charge()
  # the charged atoms: the ring N of the HIS+, not a ring carbon
  for atom, e in ed.get_charged_atoms():
    if atom.parent().resname == "HIS":
      assert atom.name.strip() in ("N", "ND1", "NE2", "O", "OXT"), atom.quote()
      assert e == -1 or atom.name.strip() in ("O", "OXT"), (atom.quote(), e)

def his_anion(text):
  """the first HIS alone, without HD1 and HE2"""
  out = []
  resseq = None
  for l in text.splitlines():
    if l.startswith("CRYST1"):
      out.append(l)
    elif l.startswith("ATOM") and l[17:20] == "HIS":
      if resseq is None:
        resseq = l[22:26]
      if l[22:26] == resseq and l[12:16].strip() not in ("HD1", "HE2"):
        out.append(l)
  return "\n".join(out) + "\n"

def test_nadp():
  """-3 for any global random seed, and the global random state is left as
  it was"""
  model = get_model(pdb_nap)
  for i in range(5):
    random.seed(i)
    state = random.getstate()
    ed = electrons.run(model=model, return_formal_charges=True)
    assert random.getstate() == state, i
    assert ed.get_total_charge() == -3, (i, ed.get_total_charge())
    charged = dict((a.name.strip(), -e) for a, e in ed.get_charged_atoms())
    assert charged == {"N1N": 1, "O2A": -1, "O2N": -1, "O2X": -1, "O3X": -1}, \
      charged

def test_cyanide_and_co():
  """no bond above a triple: cyanide -1 on C, CO C- and O+, both passing
  validate(); an alkyne C without its H is still reported, and so is the O
  of a C terminus without OXT"""
  strange_c = ["Element has strange number of electrons  C  : 1"]
  no_oxt = ["Element has strange number of electrons  O  : -1",
            "Unlikely charge for GLY of -2"]
  gly = [l for l in pdb_amino_acids.splitlines()
         if l.startswith("CRYST1") or (l[17:26] == "GLY A  18" and
                                       l[12:16].strip() != "OXT")]
  pdb_gly_no_oxt = "\n".join(gly) + "\n"
  for text, total, charged, keys in (
      (pdb_cyn, -1, {"C": -1}, []),
      (pdb_cmo, 0, {"C": -1, "O": 1}, []),
      (pdb_rra_no_h39, -1, {"C39": -1}, strange_c),
      (pdb_gly_no_oxt, 2, {"N": 1, "O": 1}, no_oxt)):
    ed = electrons.run(model=get_model(text), return_formal_charges=True)
    assert ed.get_total_charge() == total, (text, ed.get_total_charge())
    found = dict((a.name.strip(), -e) for a, e in ed.get_charged_atoms())
    assert found == charged, (text, found)
    report = ed.validate(raise_if_error=False)
    assert list(report) == keys, (text, report)

def test_validate_padded_elements():
  """validate() reports the N- of a SER without H1 and H2 also when the
  elements are padded (' N')"""
  lines = []
  for l in pdb_amino_acids.splitlines():
    if l.startswith("CRYST1") or (l[17:26] == "SER A   2" and
                                  l[12:16].strip() not in ("H1", "H2")):
      lines.append(l)
  model = get_model("\n".join(lines) + "\n")
  hierarchy = model.get_hierarchy().deep_copy()
  for atom in hierarchy.atoms():
    atom.set_element(atom.element.strip().rjust(2))
  key = "Element has strange number of electrons  N  : 1"
  for h in (model.get_hierarchy(), hierarchy):
    ed = electrons.electron_distribution(h,
      model.get_restraints_manager().geometry, log=null_out())
    report = ed.validate(raise_if_error=False)
    assert list(report) == [key], report

def test_fused_rings():
  """6E8 (fused rings, an exocyclic C=O) has no charged atom for any
  global random seed"""
  model = get_model(pdb_6e8)
  for i in range(5):
    random.seed(i)
    ed = electrons.run(model=model, return_formal_charges=True)
    charged = [(a.name.strip(), -e) for a, e in ed.get_charged_atoms()]
    assert charged == [], (i, charged)

def test_metal_macrocycle():
  """four N of a macrocycle on one metal keep two N-: the heme with
  Fe(III) is -1 with two N- and two COO-; a quaterpyridine on Cu(II)
  (bonds from its own restraints) has no charged N"""
  ed = electrons.run(model=get_model(pdb_hem), return_formal_charges=True)
  assert ed.get_total_charge() == -1, ed.get_total_charge()
  charged = sorted((a.element.strip(), -e) for a, e in ed.get_charged_atoms())
  assert charged == [("FE", 3), ("N", -1), ("N", -1), ("O", -1), ("O", -1)], \
    charged
  ed = electrons.run(model=get_model(pdb_qpt, cif_qpt),
                     return_formal_charges=True)
  charged = [(a.name.strip(), -e) for a, e in ed.get_charged_atoms()]
  assert charged == [("CU", 2)], charged

def test_his_anion():
  """a HIS without HD1 and HE2 is -1 on a ring N, +1 with a Zn 2.05 A
  from ND1 or from NE2, +3 with both"""
  ed = electrons.run(model=get_model(his_anion(pdb_amino_acids)),
                     return_formal_charges=True)
  assert ed.get_total_charge() == -1, ed.get_total_charge()
  ring = [a.name.strip() for a, e in ed.get_charged_atoms()
          if a.name.strip() not in ("N", "O", "OXT")]
  assert len(ring) == 1 and ring[0] in ("ND1", "NE2"), ring
  nd1, ne2 = pdb_zn.splitlines()
  for zn, total in ((nd1, 1), (ne2, 1), (nd1 + "\n" + ne2, 3)):
    text = his_anion(pdb_amino_acids) + zn + "\n"
    ed = electrons.run(model=get_model(text), return_formal_charges=True)
    assert ed.get_total_charge() == total, (zn, ed.get_total_charge())

def test_iminium():
  """the electron left on the imine C of AI0 goes to its N, which is not in
  a ring: N07+ (and the O08- of the quinolinolate)"""
  ed = electrons.run(model=get_model(pdb_ai0), return_formal_charges=True)
  charged = sorted((a.name.strip(), -e) for a, e in ed.get_charged_atoms())
  assert charged == [("N07", 1), ("O08", -1)], charged

def test_two_cations():
  """a system that pairs completely is still two cations when that makes
  its rings aromatic: paraquat (KHJ, GeoStd) is N+ in each ring, not
  neutral with a double bond between the rings; 4PO (GeoStd), a pyridine
  N-oxide with a nitrone, is N+ O- twice. One more double bond in a ring
  is not enough: 4KA (GeoStd), two fused pyrazoles, has no charged atom"""
  for text, expected in (
      (pdb_khj, [("N1", 1), ("N2", 1)]),
      (pdb_4po, [("N1", 1), ("N2", 1), ("O1", -1), ("O2", -1)]),
      (pdb_4ka, [])):
    ed = electrons.run(model=get_model(text), return_formal_charges=True)
    charged = sorted((a.name.strip(), -e) for a, e in ed.get_charged_atoms())
    assert charged == expected, charged
  # two electrons left: 801 (GeoStd), an amidinium with a phenolate, is one
  # N+ and one C- (the phenolate, paired as C=O), not two N+
  ed = electrons.run(model=get_model(pdb_801), return_formal_charges=True)
  charged = sorted((a.element.strip(), -e) for a, e in ed.get_charged_atoms())
  assert charged == [("C", -1), ("N", 1)], charged

def test_azide():
  """three N in a row outside a ring, one electron on each (the azide of
  AZH, GeoStd, with its H on the end N): the middle N takes both double
  bonds and is N+"""
  ed = electrons.run(model=get_model(pdb_azh), return_formal_charges=True)
  charged = sorted((a.name.strip(), -e) for a, e in ed.get_charged_atoms())
  assert charged == [("NE", 1), ("OX0", -1)], charged

def test_azolate():
  """the electron left on a ring N stays there: a ring N next to it takes no
  second double bond (YIP, GeoStd, a tetrazolate, is -1 on a ring N)"""
  ed = electrons.run(model=get_model(pdb_yip), return_formal_charges=True)
  charged = [(a.name.strip(), -e) for a, e in ed.get_charged_atoms()]
  assert len(charged) == 1, charged
  assert charged[0][0] in ("N8", "N9", "N10", "N11"), charged
  assert charged[0][1] == -1, charged

def test_allene():
  """a C with two electrons left takes two double bonds outside a ring:
  two allenes joined by a single bond (bonds from their own restraints)
  have no charged atom. In a ring that C has lost its H and keeps the
  electron: PHE without HZ is -1 on CZ"""
  ed = electrons.run(model=get_model(pdb_bsl, cif_bsl),
                     return_formal_charges=True)
  charged = [(a.name.strip(), -e) for a, e in ed.get_charged_atoms()]
  assert charged == [], charged
  lines = []
  for l in pdb_amino_acids.splitlines():
    if l.startswith("CRYST1") or (l[17:20] == "PHE" and
                                  l[12:16].strip() != "HZ"):
      lines.append(l)
  ed = electrons.run(model=get_model("\n".join(lines) + "\n"),
                     return_formal_charges=True)
  charged = sorted((a.name.strip(), -e) for a, e in ed.get_charged_atoms())
  assert charged == [("CZ", -1), ("N", 1), ("OXT", -1)], charged

if __name__ == "__main__":
  test_amino_acids()
  test_nadp()
  test_cyanide_and_co()
  test_validate_padded_elements()
  test_fused_rings()
  test_metal_macrocycle()
  test_his_anion()
  test_iminium()
  test_two_cations()
  test_azide()
  test_azolate()
  test_allene()
  print("OK")
