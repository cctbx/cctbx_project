"""reduce2: no H on a backbone amide N (with a preceding residue), a
thymine/uracil N3, a sulfonamide N, an azolium N or a lactam N bound to a
metal (A5; a primary sulfonamide keeps one H). Alkali and alkaline-earth
metals do not count; other N-H next to a metal are kept and listed; His ring
N are left to the Optimizer. Same machinery as thiols
(tst_reduce2_metal_thiol.py): window, symmetry, occupancy coverage, supplied
H kept.
"""
from __future__ import absolute_import, division, print_function
import os
import iotbx.pdb
from six.moves import cStringIO as StringIO
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2
from mmtbx.hydrogens.reduce_hydrogen import residue_is_amino_acid
from mmtbx.monomer_library import server

# 1xmk: the ATCUN-type Ni site (Gly 288 chain start, Ser 289 and His 290
# amide N, His 290 ND1)
pdb_1xmk = """\
CRYST1   35.557   43.526   45.471  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   GLY A 288      12.334  23.080  30.892  1.00 20.00           N
ATOM      2  CA  GLY A 288      11.259  22.629  29.968  1.00 20.00           C
ATOM      3  C   GLY A 288      11.734  21.310  29.346  1.00 20.00           C
ATOM      4  O   GLY A 288      11.046  20.536  28.686  1.00 20.00           O
ATOM      5  N   SER A 289      12.992  21.082  29.673  1.00 20.00           N
ATOM      6  CA  SER A 289      13.766  20.002  29.117  1.00 20.00           C
ATOM      7  C   SER A 289      14.970  19.728  30.022  1.00 20.00           C
ATOM      8  O   SER A 289      15.660  18.700  29.826  1.00 20.00           O
ATOM      9  CB  SER A 289      14.288  20.329  27.695  1.00 20.00           C
ATOM     10  OG  SER A 289      14.983  21.589  27.736  1.00 20.00           O
ATOM     11  N   HIS A 290      15.185  20.681  30.963  1.00 20.00           N
ATOM     12  CA  HIS A 290      16.475  20.629  31.642  1.00 20.00           C
ATOM     13  C   HIS A 290      16.332  19.771  32.904  1.00 20.00           C
ATOM     14  O   HIS A 290      16.691  20.326  33.953  1.00 20.00           O
ATOM     15  CB  HIS A 290      17.030  22.019  31.962  1.00 20.00           C
ATOM     16  CG  HIS A 290      16.054  22.940  32.675  1.00 20.00           C
ATOM     17  ND1 HIS A 290      14.740  23.013  32.337  1.00 20.00           N
ATOM     18  CD2 HIS A 290      16.315  23.854  33.689  1.00 20.00           C
ATOM     19  CE1 HIS A 290      14.147  23.928  33.126  1.00 20.00           C
ATOM     20  NE2 HIS A 290      15.081  24.445  33.946  1.00 20.00           N
TER
HETATM   21 NI    NI A 398      13.849  21.950  30.990  1.00 20.00          NI
END
"""

# the same with supplied amide H on Ser 289 and His 290 (0.86 A, in plane)
pdb_1xmk_h = pdb_1xmk.replace(
  "ATOM     11  N   HIS A 290", "ATOM     30  H   SER A 289      13.367  21.603"
  "  30.245  1.00 20.00           H\nATOM     11  N   HIS A 290").replace(
  "TER\n", "ATOM     31  H   HIS A 290      14.596  21.280  31.148  1.00 20.00"
  "           H\nTER\n")

# 5gsk: thymine N3 on Hg (occupancy set to 1.00); the Hg of DT 3 is a
# symmetry mate (y,x,-z)
pdb_5gsk = """\
CRYST1   40.318   40.318   24.980  90.00  90.00  90.00 P 43 21 2
ATOM      1  P    DT A   3      10.011  19.045   4.108  1.00 20.00           P
ATOM      2  OP1  DT A   3      10.235  19.681   5.425  1.00 20.00           O
ATOM      3  OP2  DT A   3      10.906  17.959   3.643  1.00 20.00           O
ATOM      4  O5'  DT A   3       8.532  18.470   4.070  1.00 20.00           O
ATOM      5  C5'  DT A   3       7.452  19.242   4.612  1.00 20.00           C
ATOM      6  C4'  DT A   3       6.153  18.502   4.416  1.00 20.00           C
ATOM      7  O4'  DT A   3       5.899  18.337   3.006  1.00 20.00           O
ATOM      8  C3'  DT A   3       6.130  17.086   4.976  1.00 20.00           C
ATOM      9  O3'  DT A   3       5.798  17.096   6.359  1.00 20.00           O
ATOM     10  C2'  DT A   3       5.039  16.439   4.154  1.00 20.00           C
ATOM     11  C1'  DT A   3       5.228  17.096   2.794  1.00 20.00           C
ATOM     12  N1   DT A   3       6.037  16.289   1.874  1.00 20.00           N
ATOM     13  C2   DT A   3       5.382  15.302   1.178  1.00 20.00           C
ATOM     14  O2   DT A   3       4.185  15.095   1.285  1.00 20.00           O
ATOM     15  N3   DT A   3       6.183  14.567   0.341  1.00 20.00           N
ATOM     16  C4   DT A   3       7.540  14.721   0.135  1.00 20.00           C
ATOM     17  O4   DT A   3       8.121  13.998  -0.668  1.00 20.00           O
ATOM     18  C5   DT A   3       8.169  15.755   0.922  1.00 20.00           C
ATOM     19  C7   DT A   3       9.642  15.978   0.784  1.00 20.00           C
ATOM     20  C6   DT A   3       7.398  16.472   1.749  1.00 20.00           C
ATOM     21  P    DT A   6       6.997   3.938   7.325  1.00 20.00           P
ATOM     22  OP1  DT A   6       6.310   2.987   8.233  1.00 20.00           O
ATOM     23  OP2  DT A   6       8.123   4.774   7.822  1.00 20.00           O
ATOM     24  O5'  DT A   6       7.536   3.150   6.055  1.00 20.00           O
ATOM     25  C5'  DT A   6       6.736   2.142   5.437  1.00 20.00           C
ATOM     26  C4'  DT A   6       7.417   1.644   4.186  1.00 20.00           C
ATOM     27  O4'  DT A   6       7.577   2.730   3.251  1.00 20.00           O
ATOM     28  C3'  DT A   6       8.829   1.104   4.367  1.00 20.00           C
ATOM     29  O3'  DT A   6       8.835  -0.259   4.763  1.00 20.00           O
ATOM     30  C2'  DT A   6       9.378   1.210   2.965  1.00 20.00           C
ATOM     31  C1'  DT A   6       8.766   2.516   2.499  1.00 20.00           C
ATOM     32  N1   DT A   6       9.650   3.669   2.695  1.00 20.00           N
ATOM     33  C2   DT A   6      10.612   3.857   1.735  1.00 20.00           C
ATOM     34  O2   DT A   6      10.749   3.117   0.774  1.00 20.00           O
ATOM     35  N3   DT A   6      11.407   4.956   1.931  1.00 20.00           N
ATOM     36  C4   DT A   6      11.343   5.859   2.972  1.00 20.00           C
ATOM     37  O4   DT A   6      12.114   6.813   3.000  1.00 20.00           O
ATOM     38  C5   DT A   6      10.328   5.588   3.961  1.00 20.00           C
ATOM     39  C7   DT A   6      10.197   6.503   5.136  1.00 20.00           C
ATOM     40  C6   DT A   6       9.544   4.516   3.778  1.00 20.00           C
TER
HETATM   41 HG    HG A 101      12.924   5.399   0.656  1.00 20.00          HG
END
"""

# the 1xmk excerpt with the Gly 288 C (and O) in altloc A only, a shared
# Ser 289 N, and the rest of Ser 289 in A and B: H/B has no preceding C in its
# conformer
pdb_1xmk_altloc = """\
CRYST1   35.557   43.526   45.471  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   GLY A 288      12.334  23.080  30.892  1.00 20.00           N
ATOM      2  CA  GLY A 288      11.259  22.629  29.968  1.00 20.00           C
ATOM      3  C  AGLY A 288      11.734  21.310  29.346  0.50 20.00           C
ATOM      4  O  AGLY A 288      11.046  20.536  28.686  0.50 20.00           O
ATOM      5  N   SER A 289      12.992  21.082  29.673  1.00 20.00           N
ATOM      6  CA ASER A 289      13.766  20.002  29.117  0.50 20.00           C
ATOM      7  C  ASER A 289      14.970  19.728  30.022  0.50 20.00           C
ATOM      8  O  ASER A 289      15.660  18.700  29.826  0.50 20.00           O
ATOM      9  CB ASER A 289      14.288  20.329  27.695  0.50 20.00           C
ATOM     10  OG ASER A 289      14.983  21.589  27.736  0.50 20.00           O
ATOM     11  CA BSER A 289      13.766  20.002  29.117  0.50 20.00           C
ATOM     12  C  BSER A 289      14.970  19.728  30.022  0.50 20.00           C
ATOM     13  O  BSER A 289      15.660  18.700  29.826  0.50 20.00           O
ATOM     14  CB BSER A 289      14.388  20.129  27.695  0.50 20.00           C
ATOM     15  OG BSER A 289      13.583  21.089  27.036  0.50 20.00           O
ATOM     16  N   HIS A 290      15.185  20.681  30.963  1.00 20.00           N
ATOM     17  CA  HIS A 290      16.475  20.629  31.642  1.00 20.00           C
ATOM     18  C   HIS A 290      16.332  19.771  32.904  1.00 20.00           C
ATOM     19  O   HIS A 290      16.691  20.326  33.953  1.00 20.00           O
ATOM     20  CB  HIS A 290      17.030  22.019  31.962  1.00 20.00           C
ATOM     21  CG  HIS A 290      16.054  22.940  32.675  1.00 20.00           C
ATOM     22  ND1 HIS A 290      14.740  23.013  32.337  1.00 20.00           N
ATOM     23  CD2 HIS A 290      16.315  23.854  33.689  1.00 20.00           C
ATOM     24  CE1 HIS A 290      14.147  23.928  33.126  1.00 20.00           C
ATOM     25  NE2 HIS A 290      15.081  24.445  33.946  1.00 20.00           N
TER
HETATM   26 NI    NI A 398      13.849  21.950  30.990  1.00 20.00          NI
END
"""

# the same with the Gly 288 C shared and no O atoms at all: the peptide bond
# needs no observed carbonyl O
pdb_1xmk_altloc_no_o = "".join(l + "\n" for l in pdb_1xmk_altloc.splitlines()
  if not (l.startswith("ATOM") and l[76:78].strip() == "O")).replace(
  "ATOM      3  C  AGLY A 288      11.734  21.310  29.346  0.50",
  "ATOM      3  C   GLY A 288      11.734  21.310  29.346  1.00")

# a C-terminal amide cap: ligand NH2 (not an amino acid), its N bonded to the
# C of Gly 2, a fully occupied Ni 1.82 A from it
pdb_nh2_cap = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1       5.000   5.000   5.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       6.458   5.000   5.000  1.00 20.00           C
ATOM      3  C   ALA A   1       7.009   6.420   5.000  1.00 20.00           C
ATOM      4  O   ALA A   1       6.252   7.390   5.000  1.00 20.00           O
ATOM      5  CB  ALA A   1       6.986   4.235   6.210  1.00 20.00           C
ATOM      6  N   GLY A   2       8.330   6.540   5.000  1.00 20.00           N
ATOM      7  CA  GLY A   2       8.960   7.850   5.000  1.00 20.00           C
ATOM      8  C   GLY A   2      10.470   7.740   5.000  1.00 20.00           C
ATOM      9  O   GLY A   2      11.050   6.650   5.000  1.00 20.00           O
HETATM   10  N   NH2 A   3      11.130   8.890   5.000  1.00 20.00           N
HETATM   11 NI    NI A 101      10.580  10.620   5.000  1.00 20.00          NI
END
"""

# Trp (from 1r27) with a Zn 2.10 A from NE1 along the N-H direction
pdb_trp = """\
ATOM      1  N   TRP A   1       3.153 138.508 109.939  1.00 20.00           N
ATOM      2  CA  TRP A   1       3.837 138.040 108.735  1.00 20.00           C
ATOM      3  C   TRP A   1       3.699 136.515 108.549  1.00 20.00           C
ATOM      4  O   TRP A   1       3.729 136.015 107.423  1.00 20.00           O
ATOM      5  CB  TRP A   1       5.325 138.409 108.784  1.00 20.00           C
ATOM      6  CG  TRP A   1       6.132 137.483 109.640  1.00 20.00           C
ATOM      7  CD1 TRP A   1       6.330 137.566 110.993  1.00 20.00           C
ATOM      8  CD2 TRP A   1       6.773 136.276 109.213  1.00 20.00           C
ATOM      9  NE1 TRP A   1       7.052 136.479 111.432  1.00 20.00           N
ATOM     10  CE2 TRP A   1       7.337 135.671 110.362  1.00 20.00           C
ATOM     11  CE3 TRP A   1       6.923 135.641 107.969  1.00 20.00           C
ATOM     12  CZ2 TRP A   1       8.040 134.462 110.304  1.00 20.00           C
ATOM     13  CZ3 TRP A   1       7.622 134.437 107.914  1.00 20.00           C
ATOM     14  CH2 TRP A   1       8.172 133.861 109.076  1.00 20.00           C
TER
HETATM   15 ZN    ZN B 101       7.624 136.117 113.420  1.00 20.00          ZN
END
"""

# 6BCC (neutron, carbonic anhydrase II): ethoxzolamide N1, a primary
# sulfonamide, on Zn 301 (1.99 A); one D on N1 (DN1, as HN1 in pdb_6bcc_h)
pdb_6bcc = """\
CRYST1   42.800   41.700   72.900  90.00 104.60  90.00 P 1 21 1
HETATM 5202 ZN    ZN A 301      -6.880  -1.575  15.379  1.00 15.07          ZN
HETATM 5203  C1  EZL A 302      -5.300   2.313  16.112  1.00 15.81           C
HETATM 5204  C2  EZL A 302      -3.701   3.574  15.345  1.00 14.28           C
HETATM 5205  C3  EZL A 302      -4.808   4.300  14.866  1.00 16.55           C
HETATM 5206  C4  EZL A 302      -4.670   5.465  14.149  1.00 17.59           C
HETATM 5207  C5  EZL A 302      -3.421   5.946  13.861  1.00 20.50           C
HETATM 5208  C6  EZL A 302      -2.315   5.246  14.318  1.00 17.78           C
HETATM 5209  C7  EZL A 302      -2.425   4.065  15.050  1.00 17.32           C
HETATM 5210  C8  EZL A 302      -2.065   7.833  13.190  1.00 29.65           C
HETATM 5211  C9  EZL A 302      -1.991   8.420  14.582  1.00 30.59           C
HETATM 5213  N1  EZL A 302      -5.523  -0.404  16.246  1.00 15.25           N
HETATM 5214  N2  EZL A 302      -3.990   2.451  16.038  1.00 15.10           N
HETATM 5215  O1  EZL A 302      -7.553   1.144  16.775  1.00 16.21           O
HETATM 5216  O2  EZL A 302      -5.653   1.000  18.390  1.00 14.69           O
HETATM 5217  O3  EZL A 302      -3.284   7.129  13.109  1.00 24.39           O
HETATM 5218  S1  EZL A 302      -6.072   0.956  16.948  1.00 15.13           S
HETATM 5219  S2  EZL A 302      -6.250   3.503  15.347  1.00 16.10           S
END
"""
pdb_6bcc_h = pdb_6bcc.replace('HETATM 5213  N1 ', (
  'HETATM 5212  HN1 EZL A 302      -4.920  -0.808  16.798  1.00 18.86'
  '           H\nHETATM 5213  N1 '))
assert pdb_6bcc_h != pdb_6bcc
# the same D under the other name of the dictionary
pdb_6bcc_h1a = pdb_6bcc_h.replace(' HN1 EZL', 'HN1A EZL')
assert pdb_6bcc_h1a != pdb_6bcc_h
# ethoxzolamide in altlocs A and B
pdb_6bcc_altlocs = ''
for line in pdb_6bcc.splitlines(True):
  if line[17:20] == 'EZL':
    for altloc in 'AB':
      pdb_6bcc_altlocs += (line[:16] + altloc + line[17:54] + '  0.50' +
                           line[60:])
  else:
    pdb_6bcc_altlocs += line

# 6GCY (neutron): 3QR NAZ, an N between C=O and SO2, on Zn 301 (2.02 A);
# no D on NAZ
pdb_6gcy = """\
CRYST1   42.610   41.940   72.770  90.00 104.01  90.00 P 1 21 1
HETATM 4636 ZN    ZN A 301      -2.779  -0.535  85.951  1.00  5.96          ZN2+
HETATM 4637  C1  3QR A 302      -0.792  11.401  81.717  1.00 62.07           C
HETATM 4638  C2  3QR A 302      -1.791  12.513  81.356  1.00 74.03           C
HETATM 4639  C3  3QR A 302      -1.028  13.642  80.752  1.00 85.79           C
HETATM 4640  C4  3QR A 302      -0.211  14.376  81.807  1.00 84.41           C
HETATM 4641  C5  3QR A 302       0.849  13.346  82.141  1.00 78.66           C
HETATM 4642  C6  3QR A 302       1.483  13.568  83.446  1.00 38.53           C
HETATM 4643  CAB 3QR A 302      -1.104   5.661  85.259  1.00  9.65           C
HETATM 4644  CAC 3QR A 302      -0.815   7.816  84.385  1.00 29.16           C
HETATM 4645  CAD 3QR A 302      -1.292   9.075  84.724  1.00 20.49           C
HETATM 4646  CAG 3QR A 302      -1.010  10.407  83.995  1.00 21.67           C
HETATM 4647  CAT 3QR A 302      -0.357   5.058  84.241  1.00  8.99           C
HETATM 4648  CAU 3QR A 302      -0.184   3.743  84.213  1.00 11.84           C
HETATM 4649  CAV 3QR A 302      -0.792   3.085  85.168  1.00  8.15           C
HETATM 4650  CAW 3QR A 302      -1.594   3.623  86.240  1.00  8.21           C
HETATM 4651  CAX 3QR A 302      -1.752   4.982  86.239  1.00  7.01           C
HETATM 4652  CAY 3QR A 302      -0.756   1.491  85.307  1.00  8.10           C
HETATM 4657  NAA 3QR A 302      -1.296   7.049  85.266  1.00 13.55           N
HETATM 4658  NAE 3QR A 302      -2.061   8.998  85.731  1.00 50.17           N
HETATM 4659  NAF 3QR A 302      -2.115   7.676  86.078  1.00 15.46           N
HETATM 4660  NAZ 3QR A 302      -1.621   1.064  86.382  1.00  5.14           N
HETATM 4661  O1  3QR A 302      -1.097  10.291  82.561  1.00 66.97           O
HETATM 4662  O2  3QR A 302      -2.753  12.282  80.314  1.00 68.22           O
HETATM 4663  O3  3QR A 302      -2.062  14.438  80.053  1.00 78.63           O
HETATM 4664  O4  3QR A 302       0.527  15.586  81.518  1.00 77.65           O
HETATM 4665  O5  3QR A 302       0.354  11.982  82.368  1.00 70.10           O
HETATM 4666  O6  3QR A 302       1.628  12.210  83.813  1.00 52.51           O
HETATM 4667  OBB 3QR A 302      -3.761   2.243  87.332  1.00  5.60           O
HETATM 4668  OBC 3QR A 302      -1.452   2.450  88.667  1.00  5.30           O
HETATM 4669  OBD 3QR A 302      -0.300   0.714  84.636  1.00  8.68           O
HETATM 4670  SBA 3QR A 302      -2.201   2.296  87.335  1.00  4.88           S
END
"""

# 4PE3: imidazole A 402 N1 on Zn 407 (2.02 A; Zn occupancy 0.96 in 4PE3,
# set to 1.00)
pdb_4pe3 = """\
CRYST1   79.072   97.938   35.788  90.00  90.00  90.00 P 21 21 2
HETATM 4915  C2  IMD A 402       5.879  90.895  49.538  1.00 12.43           C
HETATM 4916  C4  IMD A 402       8.044  91.155  49.329  1.00 14.02           C
HETATM 4917  C5  IMD A 402       7.529  90.793  48.091  1.00 12.30           C
HETATM 4918  N1  IMD A 402       6.185  90.618  48.249  1.00 11.41           N
HETATM 4919  N3  IMD A 402       7.022  91.225  50.200  1.00 14.77           N
HETATM 4943 ZN    ZN A 407       4.830  90.129  46.839  1.00 10.75          ZN
END
"""

# the imidazolium restraints of the dictionary without formal charges
cif_imd_no_charges = '''\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
_chem_comp.initial_date
_chem_comp.modified_date
_chem_comp.source
 IMD  IMD  '1H-imidazol-3-ium'  ligand  10  5  .  2022-03-22  2022-03-22  .

data_comp_IMD
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.charge
_chem_comp_atom.partial_charge
_chem_comp_atom.x
_chem_comp_atom.y
_chem_comp_atom.z
 IMD N1 N NR15 0 -0.540 -13.5522 -13.4611 -0.3022
 IMD C2 C CR15 0 0.256 -14.3651 -12.4983 -0.6994
 IMD N3 N NR15 0 -0.539 -15.0541 -12.1022 0.3560
 IMD C4 C CR15 0 -0.064 -14.6769 -12.8254 1.4555
 IMD C5 C CR15 0 -0.064 -13.7222 -13.6904 1.0367
 IMD HN1 H HNR5 0 0.463 -12.9018 -13.9458 -0.9065
 IMD H2 H HCR5 0 0.361 -14.4495 -12.1073 -1.6988
 IMD HN3 H HNR5 0 0.463 -15.7550 -11.3728 0.3425
 IMD H4 H HCR5 0 0.332 -15.1107 -12.6694 2.4270
 IMD H5 H HCR5 0 0.332 -13.1602 -14.4339 1.5729

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
_chem_comp_bond.value_dist_neutron
 IMD  N1  C2   aromatic  1.321  0.020  1.321
 IMD  N1  C5   aromatic  1.369  0.020  1.369
 IMD  N1  HN1  single    0.860  0.020  1.020
 IMD  C2  N3   aromatic  1.321  0.020  1.321
 IMD  C2  H2   single    0.930  0.020  1.080
 IMD  N3  C4   aromatic  1.369  0.020  1.369
 IMD  N3  HN3  single    0.860  0.020  1.020
 IMD  C4  C5   aromatic  1.355  0.020  1.355
 IMD  C4  H4   single    0.930  0.020  1.080
 IMD  C5  H5   single    0.930  0.020  1.080

loop_
_chem_comp_angle.comp_id
_chem_comp_angle.atom_id_1
_chem_comp_angle.atom_id_2
_chem_comp_angle.atom_id_3
_chem_comp_angle.value_angle
_chem_comp_angle.value_angle_esd
 IMD  HN1  N1  C5  125.73  3.000
 IMD  HN1  N1  C2  124.42  3.000
 IMD  C5   N1  C2  109.85  3.000
 IMD  H2   C2  N3  126.29  3.000
 IMD  H2   C2  N1  126.30  3.000
 IMD  N3   C2  N1  107.41  3.000
 IMD  HN3  N3  C4  125.63  3.000
 IMD  HN3  N3  C2  124.53  3.000
 IMD  C4   N3  C2  109.84  3.000
 IMD  H4   C4  C5  131.02  3.000
 IMD  H4   C4  N3  122.53  3.000
 IMD  C5   C4  N3  106.45  3.000
 IMD  H5   C5  C4  130.98  3.000
 IMD  H5   C5  N1  122.58  3.000
 IMD  C4   C5  N1  106.44  3.000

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
 IMD CONST_01 C4 N3 0 N1 0.00 0.0 0
 IMD CONST_02 N3 C4 0 N1 0.00 0.0 0
 IMD CONST_03 C4 C5 0 C2 0.00 0.0 0
 IMD CONST_04 C5 C4 0 C2 0.00 0.0 0
 IMD CONST_05 C5 N1 0 N3 0.00 0.0 0
 IMD CONST_06 HN3 N3 0 N1 180.00 0.0 0
 IMD CONST_07 H4 C4 0 N1 180.00 0.0 0
 IMD CONST_08 H5 C5 0 C2 180.00 0.0 0
 IMD CONST_09 HN1 N1 0 N3 180.00 0.0 0
 IMD CONST_10 H2 C2 0 C4 180.00 0.0 0

loop_
_chem_comp_plane_atom.comp_id
_chem_comp_plane_atom.plane_id
_chem_comp_plane_atom.atom_id
_chem_comp_plane_atom.dist_esd
 IMD  plan-1  N1   0.020
 IMD  plan-1  C2   0.020
 IMD  plan-1  N3   0.020
 IMD  plan-1  C4   0.020
 IMD  plan-1  C5   0.020
 IMD  plan-1  HN1  0.020
 IMD  plan-1  H2   0.020
 IMD  plan-1  HN3  0.020
 IMD  plan-1  H4   0.020
 IMD  plan-1  H5   0.020

'''

# 6MFL: OPV A 402 NAM on Fe 401 (2.14 A), a neutral imidazole with H2 on
# NAM and none on NAO
pdb_6mfl = """\
CRYST1   37.762  137.055   56.208  90.00  90.02  90.00 P 1 21 1
HETATM 8826 FE    FE A 401      -1.011  -6.350 -10.509  1.00 14.46          FE
HETATM 8827  N   OPV A 402       1.335  -2.597 -10.595  1.00 15.78           N
HETATM 8828  CA  OPV A 402       0.907  -1.218 -10.699  1.00 16.68           C
HETATM 8829  C   OPV A 402      -0.504  -1.058 -10.087  1.00 13.05           C
HETATM 8830  O   OPV A 402      -0.892  -1.690  -9.083  1.00 15.83           O
HETATM 8831  CB  OPV A 402       0.517  -0.678 -12.125  1.00 19.64           C
HETATM 8832  OG1 OPV A 402      -0.486   0.294 -11.814  1.00 18.45           O
HETATM 8833  CG2 OPV A 402       1.659  -0.033 -12.954  1.00 16.15           C
HETATM 8834  CAF OPV A 402       4.189  -6.615  -9.638  1.00 16.56           C
HETATM 8835  CAG OPV A 402       3.113  -7.498  -9.853  1.00 14.03           C
HETATM 8836  CAH OPV A 402       4.032  -5.221  -9.762  1.00 19.27           C
HETATM 8837  CAI OPV A 402      -3.447  -4.494 -10.052  1.00 16.73           C
HETATM 8838  CAJ OPV A 402      -2.195  -3.635 -11.659  1.00 17.79           C
HETATM 8839  CAK OPV A 402      -3.309  -1.232 -12.004  1.00 12.10           C
HETATM 8840  CAL OPV A 402      -2.824  -0.154 -10.995  1.00 14.39           C
HETATM 8841  CAQ OPV A 402       2.562  -3.174 -10.208  1.00 14.72           C
HETATM 8842  CAS OPV A 402       1.836  -6.991 -10.167  1.00 13.34           C
HETATM 8843  CAT OPV A 402      -3.148  -2.639 -11.376  1.00 17.67           C
HETATM 8844  CAU OPV A 402       1.669  -5.580 -10.293  1.00 13.11           C
HETATM 8845  CAV OPV A 402       2.779  -4.676 -10.110  1.00 15.06           C
HETATM 8846  NAM OPV A 402      -2.395  -4.759 -10.851  1.00 13.91           N
HETATM 8847  NAO OPV A 402      -3.913  -3.204 -10.335  1.00 11.35           N
HETATM 8848  NAY OPV A 402      -1.301  -0.128 -10.770  1.00 13.65           N
HETATM 8849  OAB OPV A 402       3.454  -2.378  -9.858  1.00 17.85           O
HETATM 8850  OAD OPV A 402       0.751  -7.789 -10.367  1.00 12.77           O
HETATM 8851  OAE OPV A 402       0.459  -5.040 -10.656  1.00 10.90           O
END
"""

# At the coordinates of the dictionary, the metal 2.05 A from the N on its
# N-H line: 1-methylimidazolium N3 (charged in the dictionary) on Fe,
# 2-aminopyridinium N1 (charged) on Zn
pdb_1mz = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N1  1MZ A 201      20.677  20.014  19.991  1.00 20.00           N
HETATM    2  C2  1MZ A 201      19.889  18.958  19.885  1.00 20.00           C
HETATM    3  N3  1MZ A 201      18.635  19.376  19.914  1.00 20.00           N
HETATM    4  C4  1MZ A 201      18.608  20.736  20.041  1.00 20.00           C
HETATM    5  C5  1MZ A 201      19.899  21.141  20.090  1.00 20.00           C
HETATM    6  CM1 1MZ A 201      22.130  19.990  20.000  1.00 20.00           C
HETATM   10 FE    FE A 301      16.999  18.150  19.770  1.00 20.00          FE
END
"""

pdb_2ap = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N1  2AP A 201      20.235  18.876  20.019  1.00 20.00           N
HETATM    2  C2  2AP A 201      20.910  20.041  20.000  1.00 20.00           C
HETATM    3  C3  2AP A 201      20.150  21.230  19.988  1.00 20.00           C
HETATM    4  C4  2AP A 201      18.786  21.157  19.993  1.00 20.00           C
HETATM    5  C5  2AP A 201      18.124  19.914  20.012  1.00 20.00           C
HETATM    6  C6  2AP A 201      18.885  18.790  20.026  1.00 20.00           C
HETATM    7  N   2AP A 201      22.233  20.030  19.999  1.00 20.00           N
HETATM    8 ZN    ZN A 301      21.297  17.122  20.024  1.00 20.00          ZN
END
"""

# Orotate and uracil at the coordinates of the dictionary, Zn 2.05 A from N1
# on its N-H line
pdb_oro = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N1  ORO A 201      21.107  19.986  20.235  1.00 20.00           N
HETATM    2  C2  ORO A 201      21.290  20.006  18.883  1.00 20.00           C
HETATM    3  O2  ORO A 201      22.384  20.004  18.354  1.00 20.00           O
HETATM    4  N3  ORO A 201      20.117  20.030  18.171  1.00 20.00           N
HETATM    5  C4  ORO A 201      18.824  20.034  18.679  1.00 20.00           C
HETATM    6  O4  ORO A 201      17.870  20.055  17.919  1.00 20.00           O
HETATM    7  C5  ORO A 201      18.755  20.010  20.119  1.00 20.00           C
HETATM    8  C6  ORO A 201      19.891  19.987  20.843  1.00 20.00           C
HETATM    9  C7  ORO A 201      19.931  19.961  22.378  1.00 20.00           C
HETATM   10  O71 ORO A 201      18.835  19.957  22.948  1.00 20.00           O
HETATM   11  O72 ORO A 201      21.074  19.946  22.865  1.00 20.00           O
HETATM   12 ZN    ZN A 301      22.750  19.949  21.461  1.00 20.00          ZN
END
"""

pdb_ura = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N1  URA A 201      20.637  20.006  18.813  1.00 20.00           N
HETATM    2  C2  URA A 201      19.267  20.008  18.791  1.00 20.00           C
HETATM    3  O2  URA A 201      18.620  20.015  17.765  1.00 20.00           O
HETATM    4  N3  URA A 201      18.695  20.000  20.038  1.00 20.00           N
HETATM    5  C4  URA A 201      19.340  19.994  21.269  1.00 20.00           C
HETATM    6  O4  URA A 201      18.693  19.990  22.300  1.00 20.00           O
HETATM    7  C5  URA A 201      20.781  19.994  21.175  1.00 20.00           C
HETATM    8  C6  URA A 201      21.361  19.999  19.963  1.00 20.00           C
HETATM    9 ZN    ZN A 301      21.607  20.009  17.007  1.00 20.00          ZN
END
"""

# Uric acid at the coordinates of the dictionary, Zn 2.40 A from N9 on its
# N-H line
pdb_urc = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N1  URC A 201      20.732  19.997  18.017  1.00 20.00           N
HETATM    2  C2  URC A 201      19.364  19.967  17.886  1.00 20.00           C
HETATM    3  C6  URC A 201      21.511  20.023  19.178  1.00 20.00           C
HETATM    4  N3  URC A 201      18.674  19.967  19.077  1.00 20.00           N
HETATM    5  O11 URC A 201      18.805  19.942  16.810  1.00 20.00           O
HETATM    6  C4  URC A 201      19.343  19.990  20.252  1.00 20.00           C
HETATM    7  C5  URC A 201      20.698  20.015  20.341  1.00 20.00           C
HETATM    8  N9  URC A 201      18.832  19.992  21.504  1.00 20.00           N
HETATM    9  O13 URC A 201      22.727  20.048  19.124  1.00 20.00           O
HETATM   10  N7  URC A 201      21.006  20.035  21.695  1.00 20.00           N
HETATM   11  C8  URC A 201      19.868  20.019  22.439  1.00 20.00           C
HETATM   12  O24 URC A 201      19.744  20.028  23.648  1.00 20.00           O
HETATM   13 ZN    ZN A 301      16.508  19.957  22.102  1.00 20.00          ZN
END
"""

# 4X4 at the coordinates of the dictionary, Zn 2.05 A from N1 on its N-H
# line; C6, next to N1, carries the methoxy O3-C28
pdb_4x4 = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N1  4X4 A 201      21.272  22.640  19.771  1.00 20.00           N
HETATM    2  O1  4X4 A 201      23.706  16.654  17.617  1.00 20.00           O
HETATM    3  C2  4X4 A 201      20.041  22.070  20.130  1.00 20.00           C
HETATM    4  N2  4X4 A 201      17.992  22.065  21.147  1.00 20.00           N
HETATM    5  O2  4X4 A 201      21.089  16.120  20.025  1.00 20.00           O
HETATM    6  C3  4X4 A 201      19.111  22.901  20.928  1.00 20.00           C
HETATM    7  N3  4X4 A 201      16.778  18.710  20.484  1.00 20.00           N
HETATM    8  C4  4X4 A 201      19.412  24.188  21.309  1.00 20.00           C
HETATM    9  N4  4X4 A 201      21.984  18.057  19.198  1.00 20.00           N
HETATM   10  C5  4X4 A 201      20.659  24.715  20.920  1.00 20.00           C
HETATM   11  C6  4X4 A 201      21.548  23.937  20.181  1.00 20.00           C
HETATM   12  C7  4X4 A 201      19.504  20.816  19.881  1.00 20.00           C
HETATM   13  C8  4X4 A 201      18.214  20.796  20.532  1.00 20.00           C
HETATM   14  C10 4X4 A 201      16.775  22.119  21.800  1.00 20.00           C
HETATM   15  C11 4X4 A 201      16.179  20.851  21.621  1.00 20.00           C
HETATM   16  C12 4X4 A 201      17.077  20.013  20.824  1.00 20.00           C
HETATM   17  C14 4X4 A 201      15.613  18.234  20.929  1.00 20.00           C
HETATM   18  C15 4X4 A 201      14.674  18.989  21.714  1.00 20.00           C
HETATM   19  C16 4X4 A 201      14.951  20.288  22.058  1.00 20.00           C
HETATM   20  C17 4X4 A 201      20.097  19.686  19.129  1.00 20.00           C
HETATM   21  C18 4X4 A 201      21.125  18.950  20.014  1.00 20.00           C
HETATM   22  C20 4X4 A 201      21.880  16.688  19.260  1.00 20.00           C
HETATM   23  C21 4X4 A 201      22.789  15.913  18.396  1.00 20.00           C
HETATM   24  C22 4X4 A 201      22.963  14.567  18.175  1.00 20.00           C
HETATM   25  C23 4X4 A 201      24.029  14.438  17.218  1.00 20.00           C
HETATM   26  C24 4X4 A 201      24.448  15.709  16.913  1.00 20.00           C
HETATM   27  C28 4X4 A 201      23.298  25.611  20.079  1.00 20.00           C
HETATM   28  O3  4X4 A 201      22.795  24.276  19.747  1.00 20.00           O
HETATM   29 ZN    ZN A 301      22.646  21.594  18.666  1.00 20.00          ZN
END
"""

NOT_PLACED = ('N-H not placed: backbone amide N, thymine/uracil N3, '
  'sulfonamide, azolium or lactam N bound to a metal, taken as '
  'deprotonated')
UNRESOLVED = 'N-H placed at metal sites with unresolved protonation'
SUPPLIED = 'Supplied N-H at metal sites'
REPORTED = 'N-H next to a metal, not changed'

def run(prefix, pdb_str, args=()):
  '''reduce2 on pdb_str. :return: (output hierarchy, description, log).'''
  fn, out, txt = prefix + '_in.pdb', prefix + '_out.pdb', prefix + '.txt'
  with open(fn, 'w') as f:
    f.write(pdb_str)
  for n in (out, txt):
    if os.path.exists(n): os.remove(n)
  log = StringIO()
  run_program(program_class=reduce2.Program, logger=log, args=[fn,
    'output.filename=' + out, 'output.description_file_name=' + txt]
    + list(args))
  with open(txt) as f:
    description = f.read()
  return iotbx.pdb.input(out).construct_hierarchy(), description, log.getvalue()

def h_on(hierarchy, resseq, name):
  '''Names of the H/D within 1.2 A of atom name in residue resseq.'''
  atoms = list(hierarchy.atoms())
  parent = [a for a in atoms if a.parent().parent().resseq_as_int() == resseq
            and a.name.strip() == name]
  assert len(parent) == 1, (resseq, name)
  return sorted(a.name.strip() for a in atoms
    if a.element.strip() in ('H', 'D') and a.distance(parent[0]) < 1.2)

def section(text, title):
  '''The lines of a report section (after its title, up to a line not
  indented or the Optimizer's timing lines, which follow it in the
  description).'''
  lines = text.splitlines()
  assert title in lines, (title, text)
  result = []
  for l in lines[lines.index(title) + 1:]:
    if not l.startswith('  ') or l.strip().startswith('Time to'): break
    result.append(l.strip())
  return result

def metal_at(pdb_str, atom, metal, distance):
  '''pdb_str with its one atom named metal (columns 13-16) moved along the
  line from the atom whose columns 13-26 read atom, to distance from it.'''
  lines = pdb_str.splitlines(True)
  a = [l for l in lines if l[12:26] == atom]
  m = [l for l in lines if l[12:16] == metal]
  assert len(a) == 1 and len(m) == 1, (atom, metal)
  xyz_a = [float(a[0][30 + 8 * k:38 + 8 * k]) for k in range(3)]
  xyz_m = [float(m[0][30 + 8 * k:38 + 8 * k]) for k in range(3)]
  d = sum((p - q) ** 2 for p, q in zip(xyz_m, xyz_a)) ** 0.5
  xyz = [q + (p - q) * distance / d for p, q in zip(xyz_m, xyz_a)]
  moved = m[0][:30] + ''.join(f'{v:8.3f}' for v in xyz) + m[0][54:]
  return pdb_str.replace(m[0], moved)

def test_1xmk():
  h, description, log = run('tst_reduce2_metal_nh_1xmk', pdb_1xmk)
  assert h_on(h, 289, 'N') == [] and h_on(h, 290, 'N') == []
  # metal-bound chain start (metal_bound_amines_as_nh2, on by default): NH2,
  # listed there, no longer in the "not changed" list
  assert h_on(h, 288, 'N') == ['H2', 'H3']
  assert h_on(h, 290, 'ND1') == []
  for text in (description, log):
    assert section(text, NOT_PLACED) == [
      'H   SER A 289  (N   SER A 289 - NI    NI A 398 1.80 A (geometric))',
      'H   HIS A 290  (N   HIS A 290 - NI    NI A 398 1.84 A (geometric))'], text
    assert ('  N GLY A 288: metal-bound chain start, placed as NH2 '
      '(n_terminal_charge=residue_one would place 1 H, wrong for a terminus '
      'and for a chain break)') in text.splitlines(), text
    assert REPORTED not in text, text

def test_thymine_hg():
  '''Thymine N3 on Hg loses H3, also on a symmetry copy of the Hg and with
  the Hg 2.45 A away; with a Gd 2.40 A from O4 and 3.09 A from N3 it keeps
  H3'''
  h, description, log = run('tst_reduce2_metal_nh_5gsk', pdb_5gsk)
  assert h_on(h, 3, 'N3') == [] and h_on(h, 6, 'N3') == []
  lines = section(description, NOT_PLACED)
  assert len(lines) == 2, lines
  assert lines[0].startswith('H3   DT A   3') and 'sym y,x,-z' in lines[0], lines
  assert lines[1].startswith('H3   DT A   6') and 'sym' not in lines[1], lines
  # the Hg 2.45 A from N3 of DT 6
  h, description, log = run('tst_reduce2_metal_nh_5gsk_245',
    metal_at(pdb_5gsk, ' N3   DT A   6', 'HG  ', 2.45))
  assert h_on(h, 6, 'N3') == [], h_on(h, 6, 'N3')
  hg = [l for l in pdb_5gsk.splitlines(True) if l[12:16] == 'HG  ']
  assert len(hg) == 1
  gd = ('HETATM   41 GD    GD A 101      13.651   6.930   1.160  1.00 20.00'
    '          GD\n')
  h, description, log = run('tst_reduce2_metal_nh_5gsk_gd',
    pdb_5gsk.replace(hg[0], gd))
  assert h_on(h, 6, 'N3') == ['H3'], h_on(h, 6, 'N3')

def test_alkaline_earth():
  for metal in ('MG', 'CA'):
    pdb = pdb_1xmk.replace('NI    NI A 398', '%-5s %2s A 398' % (metal, metal)
      ).replace('          NI\n', '          %2s\n' % metal)
    h, description, log = run('tst_reduce2_metal_nh_%s' % metal.lower(), pdb)
    assert h_on(h, 289, 'N') == ['H'] and h_on(h, 290, 'N') == ['H'], metal
    assert 'N-H' not in description, description

def test_trp_reported():
  h, description, log = run('tst_reduce2_metal_nh_trp', pdb_trp)
  assert h_on(h, 1, 'NE1') == ['HE1']
  assert NOT_PLACED not in description
  assert section(description, REPORTED) == [
    'NE1 TRP A   1 (HE1)  (NE1 TRP A   1 - ZN    ZN B 101 2.10 A (geometric))'
    ], description

def test_supplied_kept():
  for args in (['keep_existing_H=True'], ['approach=optimize']):
    h, description, log = run('tst_reduce2_metal_nh_supplied', pdb_1xmk_h,
      args)
    assert h_on(h, 289, 'N') == ['H'] and h_on(h, 290, 'N') == ['H'], args
    lines = description.splitlines()
    title = [l for l in lines if l.startswith(SUPPLIED)]
    assert title == [SUPPLIED + ': kept as supplied; backbone amide N, '
      'thymine/uracil N3, sulfonamide, azolium and lactam N bound to metals '
      'are usually deprotonated'], lines
    entries = section(description, title[0])
    assert entries[0].startswith('H   SER A 289  (N   SER A 289 - NI'), entries
    assert entries[1].startswith('H   HIS A 290  (N   HIS A 290 - NI'), entries
    assert NOT_PLACED not in description

def test_supplied_d_name():
  '''a supplied D on a metal-bound N is listed under the name it has in the
  written model (D, not the H of the H-only working model)'''
  lines = []
  for l in pdb_1xmk_h.splitlines():
    if l.startswith('ATOM') and l[12:16] == ' H  ' and l[22:26] == ' 289':
      l = l[:12] + ' D  ' + l[16:76] + ' D' + l[78:]
    lines.append(l)
  pdb_d = '\n'.join(lines)
  assert pdb_d != pdb_1xmk_h
  for args in (['keep_existing_H=True'], ['approach=optimize']):
    h, description, log = run('tst_reduce2_metal_nh_supplied_d', pdb_d,
      args + ['neutron_option=all_d'])
    assert h_on(h, 289, 'N') == ['D'] and h_on(h, 290, 'N') == ['D'], args
    title = [l for l in description.splitlines() if l.startswith(SUPPLIED)]
    entries = section(description, title[0])
    assert entries[0].startswith('D   SER A 289  (N   SER A 289 - NI'), entries
    assert entries[1].startswith('D   HIS A 290  (N   HIS A 290 - NI'), entries
    # the log lists them earlier, under the names of the H-only model
    assert '  H   SER A 289: D   SER A 289' in log, log

def test_partial_metal():
  pdb = pdb_1xmk.replace('NI A 398      13.849  21.950  30.990  1.00',
                         'NI A 398      13.849  21.950  30.990  0.50')
  h, description, log = run('tst_reduce2_metal_nh_partial', pdb)
  assert h_on(h, 289, 'N') == ['H'] and h_on(h, 290, 'N') == ['H']
  lines = section(description, UNRESOLVED)
  assert len(lines) == 2, lines
  assert lines[0].startswith('H   SER A 289: N occupancy 1.00 exceeds '
    'coordinating NI occupancy 0.50.'), lines
  assert NOT_PLACED not in description

def test_ligand_n_kept():
  # an N bonded to another residue's C is an amide only when both residues
  # are amino acids
  h, description, log = run('tst_reduce2_metal_nh_cap', pdb_nh2_cap)
  assert h_on(h, 3, 'N') == ['HN1', 'HN2']
  assert NOT_PLACED not in description
  assert section(description, REPORTED) == [
    'N   NH2 A   3 (HN1, HN2)  (N   NH2 A   3 - NI    NI A 101 1.82 A '
    '(geometric))'], description

def test_sulfonamide():
  '''Sulfonamide N on Zn: ethoxzolamide loses HN1A and keeps HN1, at least
  2.0 A from the Zn (1.72 A without the rule), and on a
  rerun is left alone; with the deposited D supplied as HN1 or as HN1A it
  keeps only that one, listed with the other N-H next to a metal; in altlocs
  A and B each conformer keeps HN1; with the Zn 2.38 A from N1 (as in 4G0C)
  it still loses HN1A, at 2.70 A it keeps both, and so with a Gd 2.40 A from
  the sulfonyl O2 and 3.14 A from N1, unless O2 has occupancy 0; 3QR NAZ
  keeps no H'''
  h, description, log = run('tst_reduce2_metal_nh_6bcc', pdb_6bcc)
  assert h_on(h, 302, 'N1') == ['HN1'], h_on(h, 302, 'N1')
  atoms = dict((a.name.strip(), a) for a in h.atoms())
  d = atoms['HN1'].distance(atoms['ZN'])
  assert d >= 2.0, d
  assert section(description, NOT_PLACED) == ['HN1A EZL A 302  (N1  EZL A '
    '302 - ZN    ZN A 301 1.99 A (geometric))'], description
  # reduce2's output again: N1 has its one H, so nothing is judged
  with open('tst_reduce2_metal_nh_6bcc_out.pdb') as f:
    out = f.read()
  h, description, log = run('tst_reduce2_metal_nh_6bcc_rerun', out,
    ['approach=optimize'])
  assert h_on(h, 302, 'N1') == ['HN1'], h_on(h, 302, 'N1')
  assert SUPPLIED not in description, description
  # the deposited D, supplied under either name, is the H that stays
  for name, pdb_str in (('HN1', pdb_6bcc_h), ('HN1A', pdb_6bcc_h1a)):
    h, description, log = run(f'tst_reduce2_metal_nh_6bcc_{name}', pdb_str,
      ['keep_existing_H=True'])
    assert h_on(h, 302, 'N1') == [name], (name, h_on(h, 302, 'N1'))
    assert section(description, REPORTED) == [f'N1  EZL A 302 ({name})  (N1  '
      'EZL A 302 - ZN    ZN A 301 1.99 A (geometric))'], description
  h, description, log = run('tst_reduce2_metal_nh_6bcc_altlocs',
    pdb_6bcc_altlocs)
  hs = sorted((a.name.strip(), a.parent().altloc) for a in h.atoms()
              if a.name.strip() in ('HN1', 'HN1A'))
  assert hs == [('HN1', 'A'), ('HN1', 'B')], hs
  # the Zn farther out on the N1-Zn line
  for distance, names in ((2.38, ['HN1']), (2.70, ['HN1', 'HN1A'])):
    h, description, log = run(
      f'tst_reduce2_metal_nh_6bcc_{int(100 * distance)}',
      metal_at(pdb_6bcc, ' N1  EZL A 302', 'ZN  ', distance))
    assert h_on(h, 302, 'N1') == names, (distance, h_on(h, 302, 'N1'))
  zn = [l for l in pdb_6bcc.splitlines(True) if l[12:16] == 'ZN  ']
  assert len(zn) == 1
  gd = ('HETATM 5202 GD    GD A 301      -4.365  -0.885  19.130  1.00 15.07'
    '          GD\n')
  h, description, log = run('tst_reduce2_metal_nh_6bcc_gd',
    pdb_6bcc.replace(zn[0], gd))
  assert h_on(h, 302, 'N1') == ['HN1', 'HN1A'], h_on(h, 302, 'N1')
  o2 = [l for l in pdb_6bcc.splitlines(True) if l[12:26] == ' O2  EZL A 302']
  assert len(o2) == 1
  h, description, log = run('tst_reduce2_metal_nh_6bcc_gd_o2',
    pdb_6bcc.replace(zn[0], gd).replace(o2[0],
      o2[0][:54] + '  0.00' + o2[0][60:]))
  assert h_on(h, 302, 'N1') == ['HN1'], h_on(h, 302, 'N1')
  h, description, log = run('tst_reduce2_metal_nh_6gcy', pdb_6gcy)
  assert h_on(h, 302, 'NAZ') == [], h_on(h, 302, 'NAZ')

def test_azolium():
  '''Imidazolium on Zn (4PE3) loses HN1 on the bound N1 and keeps HN3, also
  with restraints that carry no formal charges; the neutral imidazole of OPV
  on Fe (6MFL) is no azolium: the dictionary's H2 on the bound NAM stays,
  listed as unresolved, and on a rerun with the other N-H next to a metal,
  also with the Fe at occupancy 0.5; 1-methylimidazolium on Fe and
  2-aminopyridinium on Zn, charged in the dictionary, lose the H on the
  bound N'''
  h, description, log = run('tst_reduce2_metal_nh_4pe3', pdb_4pe3)
  assert h_on(h, 402, 'N1') == [] and h_on(h, 402, 'N3') == ['HN3'], (
    h_on(h, 402, 'N1'), h_on(h, 402, 'N3'))
  assert section(description, NOT_PLACED) == ['HN1 IMD A 402  (N1  IMD A 402 '
    '- ZN    ZN A 407 2.02 A (geometric))'], description
  with open('tst_reduce2_metal_nh_imd.cif', 'w') as f:
    f.write(cif_imd_no_charges)
  h, description, log = run('tst_reduce2_metal_nh_4pe3_no_charges', pdb_4pe3,
    ['tst_reduce2_metal_nh_imd.cif'])
  assert h_on(h, 402, 'N1') == [] and h_on(h, 402, 'N3') == ['HN3'], (
    h_on(h, 402, 'N1'), h_on(h, 402, 'N3'))
  h, description, log = run('tst_reduce2_metal_nh_6mfl', pdb_6mfl)
  assert NOT_PLACED not in description, description
  assert h_on(h, 402, 'NAM') == ['H2'], h_on(h, 402, 'NAM')
  lines = section(description, UNRESOLVED)
  assert len(lines) == 1 and lines[0].startswith('H2  OPV A 402: NAM is '
    'bound to FE    FE A 401 and carries the only N-H of its ring'), lines
  assert REPORTED not in description, description
  fe = [l for l in pdb_6mfl.splitlines(True) if l[12:16] == 'FE  ']
  assert len(fe) == 1
  half = pdb_6mfl.replace(fe[0], fe[0][:54] + '  0.50' + fe[0][60:])
  h, description, log = run('tst_reduce2_metal_nh_6mfl_half', half)
  for name in ('6mfl', '6mfl_half'):
    with open(f'tst_reduce2_metal_nh_{name}_out.pdb') as f:
      out = f.read()
    for args in (['approach=optimize'], ['keep_existing_H=True']):
      h, description, log = run(f'tst_reduce2_metal_nh_{name}_rerun', out,
        args)
      assert SUPPLIED not in description, (name, args, description)
      assert section(description, REPORTED) == ['NAM OPV A 402 (H2)  (NAM '
        'OPV A 402 - FE    FE A 401 2.14 A (geometric))'], (name, args,
        description)
  for name, pdb_str, n, h_name in (('1mz', pdb_1mz, 'N3', 'HN3'),
      ('2ap', pdb_2ap, 'N1', 'HN1')):
    h, description, log = run(f'tst_reduce2_metal_nh_{name}', pdb_str)
    assert h_on(h, 201, n) == [], (name, h_on(h, 201, n))
    lines = section(description, NOT_PLACED)
    assert len(lines) == 1 and lines[0].startswith(h_name + ' '), (name, lines)

def test_lactam():
  '''Orotate and uracil with a Zn on N1, a ring N-H next to a C=O, lose HN1
  and keep HN3; orotate also with the Zn 2.40 A from N1, and uric acid N9,
  with N7-H in the same five-membered ring, loses HN9 at 2.40 A; with a Gd
  2.40 A from O4 and 2.74 A from N3 uracil loses HN3; 4X4 N1, next to a C
  with a methoxy O, keeps HN1 with a Zn 2.05 A from it, also without the
  methyl C'''
  for name, pdb_str in (('oro', pdb_oro), ('ura', pdb_ura)):
    h, description, log = run(f'tst_reduce2_metal_nh_{name}', pdb_str)
    assert h_on(h, 201, 'N1') == [] and h_on(h, 201, 'N3') == ['HN3'], (
      name, h_on(h, 201, 'N1'), h_on(h, 201, 'N3'))
    lines = section(description, NOT_PLACED)
    assert len(lines) == 1 and lines[0].startswith('HN1 '), (name, lines)
  h, description, log = run('tst_reduce2_metal_nh_oro_240',
    metal_at(pdb_oro, ' N1  ORO A 201', 'ZN  ', 2.40))
  assert h_on(h, 201, 'N1') == [], h_on(h, 201, 'N1')
  h, description, log = run('tst_reduce2_metal_nh_urc', pdb_urc)
  assert h_on(h, 201, 'N9') == [] and h_on(h, 201, 'N7') == ['HN7'], (
    h_on(h, 201, 'N9'), h_on(h, 201, 'N7'))
  zn = [l for l in pdb_ura.splitlines(True) if l[12:16] == 'ZN  ']
  assert len(zn) == 1
  gd = ('HETATM    9 GD    GD A 301      16.412  19.995  21.554  1.00 20.00'
    '          GD\n')
  h, description, log = run('tst_reduce2_metal_nh_ura_gd',
    pdb_ura.replace(zn[0], gd))
  assert h_on(h, 201, 'N3') == [] and h_on(h, 201, 'N1') == ['HN1'], (
    h_on(h, 201, 'N3'), h_on(h, 201, 'N1'))
  c28 = [l for l in pdb_4x4.splitlines(True) if l[12:16] == ' C28']
  assert len(c28) == 1
  for name, pdb_str in (('4x4', pdb_4x4),
                        ('4x4_no_c28', pdb_4x4.replace(c28[0], ''))):
    h, description, log = run(f'tst_reduce2_metal_nh_{name}', pdb_str)
    assert h_on(h, 201, 'N1') == ['HN1'], (name, h_on(h, 201, 'N1'))

def test_conformer_without_peptide_c():
  # Ser 289 H/A: Gly 288 C(A) and CA(A), an amide; H/B: no C of its
  # conformer bonded to N, kept and reported. His 290: Ser 289 C in A and B,
  # one H per conformer (A26), each judged and neither placed
  h, description, log = run('tst_reduce2_metal_nh_altloc', pdb_1xmk_altloc)
  n289 = [a for a in h.atoms() if a.parent().parent().resseq_as_int() == 289
          and a.name.strip() == 'N'][0]
  hs = [(a.name.strip(), a.parent().altloc) for a in h.atoms()
        if a.element.strip() == 'H' and a.distance(n289) < 1.2]
  assert hs == [('H', 'B')], hs
  assert section(description, NOT_PLACED) == [
    'H  ASER A 289  (N   SER A 289 - NI    NI A 398 1.80 A (geometric))',
    'H  AHIS A 290  (N   HIS A 290 - NI    NI A 398 1.84 A (geometric))',
    'H  BHIS A 290  (N   HIS A 290 - NI    NI A 398 1.84 A (geometric))'
    ], description
  assert 'N   SER A 289 (H altloc B)  (N   SER A 289 - NI    NI A 398 1.80 A '\
    '(geometric))' in section(description, REPORTED), description

def test_amino_acid_classification():
  # outside the residue-name classes: the dictionary's is_peptide()
  mon_lib_srv = server.server()
  for resname, expected in (('9FZ', True), ('9G2', True), ('NH2', False)):
    assert residue_is_amino_acid(resname, mon_lib_srv) == expected, resname

def test_peptide_without_o():
  h, description, log = run('tst_reduce2_metal_nh_no_o',
    pdb_1xmk_altloc_no_o)
  assert not [a for a in h.atoms() if a.element.strip() == 'O']
  n289 = [a for a in h.atoms() if a.parent().parent().resseq_as_int() == 289
          and a.name.strip() == 'N'][0]
  assert not [a for a in h.atoms()
              if a.element.strip() == 'H' and a.distance(n289) < 1.2]
  lines = section(description, NOT_PLACED)
  assert lines[:2] == [
    'H  ASER A 289  (N   SER A 289 - NI    NI A 398 1.80 A (geometric))',
    'H  BSER A 289  (N   SER A 289 - NI    NI A 398 1.80 A (geometric))'
    ], description

def test_rerun_stable():
  run('tst_reduce2_metal_nh_rerun0', pdb_1xmk)
  with open('tst_reduce2_metal_nh_rerun0_out.pdb') as f:
    first = f.read()
  for args in ([], ['approach=optimize']):
    h, description, log = run('tst_reduce2_metal_nh_rerun1', first, args)
    assert h_on(h, 289, 'N') == [] and h_on(h, 290, 'N') == [], args

if __name__ == '__main__':
  test_1xmk()
  test_thymine_hg()
  test_alkaline_earth()
  test_trp_reported()
  test_supplied_kept()
  test_supplied_d_name()
  test_partial_metal()
  test_ligand_n_kept()
  test_sulfonamide()
  test_azolium()
  test_lactam()
  test_conformer_without_peptide_c()
  test_amino_acid_classification()
  test_peptide_without_o()
  test_rerun_stable()
  print('OK')
