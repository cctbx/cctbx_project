from __future__ import absolute_import, division, print_function
'''
Tests for mmtbx.ligands.rdkit_utils.residue_molecule: the RDKit molecule of one
residue conformer of a processed model (bond orders and formal charges from
rdkit.Chem.rdDetermineBonds.DetermineBondOrders on the restraints' graph with the
total charge from the restraint file).

Restraint files inline (coordinates from RDKit embedding; nonbonded types by
element): ZAC acetate ('deloc' C-O, -1 on O2), ZZW taurine zwitterion ('deloc'
S-O, +1 on N1, -1 on O3), ZTP methyl triphosphate (total -4), ZPC acetate with
partial charges only and 'coval' bonds, ZQM the same with a charge column of
only '?', ZSH ethanethiol (thiol H), ZNC acetate with -1 on both O (inconsistent),
ZAH acetate with -1 on O2 and an H (HO21) on O2 in the file, ZGU methylguanidinium
with partial charges only (sum 1.548, rounds to 2), ZC5 a carbon with five H (no
valid structure at any total), ZNM nitromethane with partial charges only (sum
0; -2 valid for DetermineBondOrders, but its N1-O1 single contradicts the file);
derived in the exercises: ZAA acetic acid (from ZAH), ZZS ZSH with its Zn in the
residue, ZAC with an explicit C=C.
OFO (Fe-O-Fe-OH) inline from the CCD entry (ideal coordinates; Fe-O 'metal').
Library restraint files: ACT, GOL (GeoStd coordinates), GLY and SEP (chain), SER
(ester link), HEM (CCD ideal coordinates, no H).
'''
import os
import sys
import tempfile
import iotbx.cif
import iotbx.pdb
import iotbx.phil
import mmtbx.model
from libtbx.utils import null_out
from rdkit import Chem
from mmtbx.ligands import rdkit_utils

zac_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZAC  ZAC  'ZAC' ligand 7 4 .

data_comp_ZAC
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
 ZAC  C2   C  C     0   0.000  -0.6392  -0.0414   0.0138
 ZAC  C1   C  C     0   0.000   0.8764   0.0503  -0.0201
 ZAC  O1   O  O     0   0.000   1.4777  -1.0385  -0.2345
 ZAC  O2   O  O    -1   0.000   1.3412   1.2089   0.1715
 ZAC  HC21 H  H     0   0.000  -1.0086   0.2872   0.9898
 ZAC  HC22 H  H     0   0.000  -0.9807  -1.0667  -0.1580
 ZAC  HC23 H  H     0   0.000  -1.0668   0.6002  -0.7625

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZAC  C2   C1   single   1.519  0.020
 ZAC  C1   O1   deloc    1.262  0.020
 ZAC  C1   O2   deloc    1.263  0.020
 ZAC  C2   HC21 single   1.094  0.020
 ZAC  C2   HC22 single   1.094  0.020
 ZAC  C2   HC23 single   1.094  0.020
'''

zso_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZSO  ZSO  'ZSO' ligand 20 10 .

data_comp_ZSO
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
 ZSO  C1   C  CH3   0   0.000  -1.2656   1.0754  -1.0575
 ZSO  S1   S  S3    1   0.000  -1.7896  -0.1536   0.1695
 ZSO  C2   C  CH3   0   0.000  -2.2219  -1.4386  -1.0304
 ZSO  C3   C  CH2  -1   0.000  -0.1122  -0.8150   0.5428
 ZSO  C4   C  CH2   0   0.000   0.7073   0.1293   1.4183
 ZSO  O1   O  O2    0   0.000   1.2832   1.1673   0.6433
 ZSO  S2   S  S     0   0.000   2.8113   0.9731   0.1093
 ZSO  O2   O  OS   -1   0.000   2.9565   2.0319  -0.8835
 ZSO  O3   O  OS   -1   0.000   2.8264  -0.3794  -0.4423
 ZSO  O4   O  OS   -1   0.000   3.6160   1.1435   1.3148
 ZSO  H11  H  H     0   0.000  -0.8742   1.9531  -0.5389
 ZSO  H12  H  H     0   0.000  -2.1402   1.3797  -1.6385
 ZSO  H13  H  H     0   0.000  -0.5068   0.6712  -1.7317
 ZSO  H21  H  H     0   0.000  -3.1480  -1.1502  -1.5339
 ZSO  H22  H  H     0   0.000  -1.4327  -1.5746  -1.7738
 ZSO  H23  H  H     0   0.000  -2.3852  -2.3778  -0.4960
 ZSO  H31  H  H     0   0.000   0.3911  -1.0477  -0.3985
 ZSO  H32  H  H     0   0.000  -0.2851  -1.7491   1.0875
 ZSO  H41  H  H     0   0.000   0.0814   0.5945   2.1874
 ZSO  H42  H  H     0   0.000   1.4883  -0.4332   1.9436

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZSO  C1   S1   single   1.814  0.020
 ZSO  S1   C2   single   1.810  0.020
 ZSO  S1   C3   single   1.841  0.020
 ZSO  C3   C4   single   1.526  0.020
 ZSO  C4   O1   single   1.418  0.020
 ZSO  O1   S2   single   1.630  0.020
 ZSO  S2   O2   single   1.459  0.020
 ZSO  S2   O3   single   1.461  0.020
 ZSO  S2   O4   single   1.459  0.020
 ZSO  C1   H11  single   1.092  0.020
 ZSO  C1   H12  single   1.093  0.020
 ZSO  C1   H13  single   1.093  0.020
 ZSO  C2   H21  single   1.093  0.020
 ZSO  C2   H22  single   1.093  0.020
 ZSO  C2   H23  single   1.093  0.020
 ZSO  C3   H31  single   1.092  0.020
 ZSO  C3   H32  single   1.095  0.020
 ZSO  C4   H41  single   1.095  0.020
 ZSO  C4   H42  single   1.097  0.020
'''

zzw_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZZW  ZZW  'ZZW' ligand 14 7 .

data_comp_ZZW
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
 ZZW  N1   N  N     1   0.000  -1.5027   0.1813   0.4595
 ZZW  C1   C  C     0   0.000  -0.7130  -0.4747  -0.6253
 ZZW  C2   C  C     0   0.000   0.6175   0.2167  -0.8372
 ZZW  S1   S  S     0   0.000   1.5968   0.0032   0.6133
 ZZW  O1   O  O     0   0.000   1.8021  -1.4372   0.6304
 ZZW  O2   O  O     0   0.000   0.6590   0.4920   1.6344
 ZZW  O3   O  O    -1   0.000   2.7547   0.8408   0.3596
 ZZW  HN11 H  H     0   0.000  -2.2777  -0.3868   0.8070
 ZZW  HN12 H  H     0   0.000  -1.8052   1.1329   0.2383
 ZZW  HN13 H  H     0   0.000  -0.8405   0.3016   1.2769
 ZZW  HC11 H  H     0   0.000  -0.6067  -1.5254  -0.3391
 ZZW  HC12 H  H     0   0.000  -1.3323  -0.4180  -1.5251
 ZZW  HC21 H  H     0   0.000   0.4874   1.2898  -1.0104
 ZZW  HC22 H  H     0   0.000   1.1605  -0.2162  -1.6824

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZZW  N1   C1   single   1.494  0.020
 ZZW  C1   C2   single   1.514  0.020
 ZZW  C2   S1   single   1.763  0.020
 ZZW  S1   O1   deloc    1.455  0.020
 ZZW  S1   O2   deloc    1.470  0.020
 ZZW  S1   O3   deloc    1.451  0.020
 ZZW  N1   HN11 single   1.022  0.020
 ZZW  N1   HN12 single   1.023  0.020
 ZZW  N1   HN13 single   1.059  0.020
 ZZW  C1   HC11 single   1.094  0.020
 ZZW  C1   HC12 single   1.094  0.020
 ZZW  C2   HC21 single   1.095  0.020
 ZZW  C2   HC22 single   1.094  0.020
'''

ztp_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZTP  ZTP  'ZTP' ligand 17 14 .

data_comp_ZTP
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
 ZTP  C1   C  C     0   0.000   2.1660   0.7983   0.1225
 ZTP  O1   O  O     0   0.000   2.4232  -0.5322  -0.2750
 ZTP  P1   P  P     0   0.000   1.5478  -1.0917  -1.5320
 ZTP  O11  O  O     0   0.000   1.9457  -0.2167  -2.7224
 ZTP  O12  O  O    -1   0.000   1.8414  -2.5754  -1.6882
 ZTP  O2   O  O     0   0.000   0.0429  -0.7555  -1.1116
 ZTP  P2   P  P     0   0.000  -0.9076  -1.1054   0.1538
 ZTP  O21  O  O     0   0.000  -0.0307  -1.2273   1.3919
 ZTP  O22  O  O    -1   0.000  -1.7498  -2.3090  -0.2678
 ZTP  O3   O  O     0   0.000  -1.7918   0.2423   0.1382
 ZTP  P3   P  P     0   0.000  -2.7538   1.1195   1.0957
 ZTP  O31  O  O     0   0.000  -3.5193   2.0399   0.1272
 ZTP  O32  O  O    -1   0.000  -1.8528   1.9457   2.0181
 ZTP  O33  O  O    -1   0.000  -3.7069   0.1869   1.8421
 ZTP  HC11 H  H     0   0.000   1.1037   0.9758   0.3098
 ZTP  HC12 H  H     0   0.000   2.5221   1.4913  -0.6487
 ZTP  HC13 H  H     0   0.000   2.7199   0.9961   1.0464

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZTP  C1   O1   single   1.412  0.020
 ZTP  O1   P1   single   1.631  0.020
 ZTP  P1   O11  deloc    1.530  0.020
 ZTP  P1   O12  deloc    1.521  0.020
 ZTP  P1   O2   single   1.598  0.020
 ZTP  O2   P2   single   1.621  0.020
 ZTP  P2   O21  deloc    1.522  0.020
 ZTP  P2   O22  deloc    1.528  0.020
 ZTP  P2   O3   single   1.612  0.020
 ZTP  O3   P3   single   1.616  0.020
 ZTP  P3   O31  deloc    1.540  0.020
 ZTP  P3   O32  deloc    1.531  0.020
 ZTP  P3   O33  deloc    1.528  0.020
 ZTP  C1   HC11 single   1.093  0.020
 ZTP  C1   HC12 single   1.096  0.020
 ZTP  C1   HC13 single   1.095  0.020
'''

zpc_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZPC  ZPC  'ZPC' ligand 7 4 .

data_comp_ZPC
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.partial_charge
_chem_comp_atom.x
_chem_comp_atom.y
_chem_comp_atom.z
 ZPC  C2   C  C   -0.300  -0.6392  -0.0414   0.0138
 ZPC  C1   C  C    0.400   0.8764   0.0503  -0.0201
 ZPC  O1   O  O   -0.700   1.4777  -1.0385  -0.2345
 ZPC  O2   O  O   -0.700   1.3412   1.2089   0.1715
 ZPC  HC21 H  H    0.100  -1.0086   0.2872   0.9898
 ZPC  HC22 H  H    0.100  -0.9807  -1.0667  -0.1580
 ZPC  HC23 H  H    0.100  -1.0668   0.6002  -0.7625

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZPC  C2   C1   coval    1.519  0.020
 ZPC  C1   O1   coval    1.262  0.020
 ZPC  C1   O2   coval    1.263  0.020
 ZPC  C2   HC21 coval    1.094  0.020
 ZPC  C2   HC22 coval    1.094  0.020
 ZPC  C2   HC23 coval    1.094  0.020
'''

zsh_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZSH  ZSH  'ZSH' ligand 9 3 .

data_comp_ZSH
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
 ZSH  C2   C  C     0   0.000  -0.8750   0.3315  -0.0739
 ZSH  C1   C  C     0   0.000   0.2659  -0.6636   0.0255
 ZSH  S1   S  S     0   0.000   1.7093   0.0923   0.8229
 ZSH  HC21 H  H     0   0.000  -0.5973   1.2033  -0.6760
 ZSH  HC22 H  H     0   0.000  -1.7394  -0.1397  -0.5534
 ZSH  HC23 H  H     0   0.000  -1.1934   0.6782   0.9151
 ZSH  HC11 H  H     0   0.000   0.5547  -1.0098  -0.9714
 ZSH  HC12 H  H     0   0.000  -0.0429  -1.5341   0.6120
 ZSH  HS11 H  H     0   0.000   1.9180   1.0419  -0.1009

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZSH  C2   C1   single   1.517  0.020
 ZSH  C1   S1   single   1.814  0.020
 ZSH  C2   HC21 single   1.095  0.020
 ZSH  C2   HC22 single   1.095  0.020
 ZSH  C2   HC23 single   1.095  0.020
 ZSH  C1   HC11 single   1.094  0.020
 ZSH  C1   HC12 single   1.094  0.020
 ZSH  S1   HS11 single   1.341  0.020
'''

zah_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZAH  ZAH  'ZAH' ligand 8 4 .

data_comp_ZAH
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
 ZAH  C2   C  C     0   0.000  -0.9565  -0.0956  -0.0643
 ZAH  C1   C  C     0   0.000   0.4861   0.2884  -0.0648
 ZAH  O1   O  O     0   0.000   0.9554   1.3471  -0.4445
 ZAH  O2   O  O    -1   0.000   1.2772  -0.6877   0.4173
 ZAH  HC21 H  H     0   0.000  -1.5507   0.7309  -0.4644
 ZAH  HC22 H  H     0   0.000  -1.2854  -0.2993   0.9577
 ZAH  HC23 H  H     0   0.000  -1.1067  -0.9726  -0.6988
 ZAH  HO21 H  H     0   0.000   2.1805  -0.3112   0.3617

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZAH  C2   C1   single   1.493  0.020
 ZAH  C1   O1   deloc    1.219  0.020
 ZAH  C1   O2   deloc    1.346  0.020
 ZAH  C2   HC21 single   1.094  0.020
 ZAH  C2   HC22 single   1.093  0.020
 ZAH  C2   HC23 single   1.093  0.020
 ZAH  O2   HO21 single   0.980  0.020
'''

zgu_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZGU  ZGU  'ZGU' ligand 13 5 .

data_comp_ZGU
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.partial_charge
_chem_comp_atom.x
_chem_comp_atom.y
_chem_comp_atom.z
 ZGU  C1   C  C    0.000   1.7918  -0.2410  -0.1613
 ZGU  N1   N  N   -0.200   0.4158  -0.7338  -0.1517
 ZGU  C2   C  C    0.500  -0.6648   0.0343   0.0506
 ZGU  N2   N  N   -0.300  -0.5665   1.3482   0.2653
 ZGU  N3   N  N   -0.300  -1.8793  -0.5233   0.0384
 ZGU  HC11 H  H    0.231   2.0363   0.1874   0.8138
 ZGU  HC12 H  H    0.231   1.9163   0.4873  -0.9663
 ZGU  HC13 H  H    0.231   2.4579  -1.0877  -0.3489
 ZGU  HN11 H  H    0.231   0.2668  -1.7229  -0.3083
 ZGU  HN21 H  H    0.231   0.3325   1.8112   0.2828
 ZGU  HN22 H  H    0.231  -1.3824   1.9260   0.4177
 ZGU  HN31 H  H    0.231  -2.0100  -1.5142  -0.1198
 ZGU  HN32 H  H    0.231  -2.7144   0.0286   0.1877

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZGU  C1   N1   single   1.462  0.020
 ZGU  N1   C2   single   1.341  0.020
 ZGU  C2   N2   double   1.335  0.020
 ZGU  C2   N3   single   1.336  0.020
 ZGU  C1   HC11 single   1.093  0.020
 ZGU  C1   HC12 single   1.093  0.020
 ZGU  C1   HC13 single   1.094  0.020
 ZGU  N1   HN11 single   1.012  0.020
 ZGU  N2   HN21 single   1.011  0.020
 ZGU  N2   HN22 single   1.011  0.020
 ZGU  N3   HN31 single   1.012  0.020
 ZGU  N3   HN32 single   1.012  0.020
'''

znm_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZNM  ZNM  'ZNM' ligand 7 4 .

data_comp_ZNM
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.partial_charge
_chem_comp_atom.x
_chem_comp_atom.y
_chem_comp_atom.z
 ZNM  C1   C  C   -0.300  -0.6519  -0.0458   0.0124
 ZNM  N1   N  N    0.700   0.8315   0.0577  -0.0234
 ZNM  O1   O  O   -0.350   1.4709  -0.9962   0.0763
 ZNM  O2   O  O   -0.350   1.3133   1.1917  -0.1300
 ZNM  HC11 H  H    0.100  -0.9554   0.0310   1.0581
 ZNM  HC12 H  H    0.100  -0.9400  -1.0097  -0.4127
 ZNM  HC13 H  H    0.100  -1.0683   0.7713  -0.5807

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZNM  C1   N1   single   1.487  0.020
 ZNM  N1   O1   double   1.237  0.020
 ZNM  N1   O2   single   1.237  0.020
 ZNM  C1   HC11 single   1.092  0.020
 ZNM  C1   HC12 single   1.092  0.020
 ZNM  C1   HC13 single   1.092  0.020
'''

zc5_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZC5  ZC5  'ZC5' ligand 6 1 .

data_comp_ZC5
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
 ZC5  C1   C  C     0   0.000   0.0000   0.0000   0.0000
 ZC5  H1   H  H     0   0.000   1.0900   0.0000   0.0000
 ZC5  H2   H  H     0   0.000  -1.0900   0.0000   0.0000
 ZC5  H3   H  H     0   0.000   0.0000   1.0900   0.0000
 ZC5  H4   H  H     0   0.000   0.0000  -1.0900   0.0000
 ZC5  H5   H  H     0   0.000   0.0000   0.0000   1.0900

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZC5  C1   H1   single   1.090  0.020
 ZC5  C1   H2   single   1.090  0.020
 ZC5  C1   H3   single   1.090  0.020
 ZC5  C1   H4   single   1.090  0.020
 ZC5  C1   H5   single   1.090  0.020
'''

znc_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 ZNC  ZNC  'ZNC' ligand 7 4 .

data_comp_ZNC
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
 ZNC  C2   C  C     0   0.000  -0.6392  -0.0414   0.0138
 ZNC  C1   C  C     0   0.000   0.8764   0.0503  -0.0201
 ZNC  O1   O  O    -1   0.000   1.4777  -1.0385  -0.2345
 ZNC  O2   O  O    -1   0.000   1.3412   1.2089   0.1715
 ZNC  HC21 H  H     0   0.000  -1.0086   0.2872   0.9898
 ZNC  HC22 H  H     0   0.000  -0.9807  -1.0667  -0.1580
 ZNC  HC23 H  H     0   0.000  -1.0668   0.6002  -0.7625

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 ZNC  C2   C1   single   1.519  0.020
 ZNC  C1   O1   deloc    1.262  0.020
 ZNC  C1   O2   deloc    1.263  0.020
 ZNC  C2   HC21 single   1.094  0.020
 ZNC  C2   HC22 single   1.094  0.020
 ZNC  C2   HC23 single   1.094  0.020
'''

ofo_cif = '''
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
 OFO  OFO  'OFO' ligand 5 4 .

data_comp_OFO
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
 OFO  FE1  FE FE    ?   0.000   1.9080   0.6530  -0.7540
 OFO  O    O  O    -2   0.000   0.8030  -0.5330   0.0040
 OFO  FE2  FE FE    ?   0.000  -0.2920   0.9040   0.8130
 OFO  OH   O  O    -1   0.000   0.3370   0.3450   2.6600
 OFO  HO   H  H     0   0.000  -0.3500   0.1930   3.1650

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
 OFO  FE1  O    metal    1.900  0.050
 OFO  O    FE2  metal    1.900  0.050
 OFO  FE2  OH   metal    1.950  0.050
 OFO  OH   HO   single   0.960  0.020
'''

# GeoStd ACT (acetate; OXT -1) and GOL, at their dictionary coordinates
act_pdb = '''
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  C   ACT A   1      20.858  19.841  20.175  1.00 20.00           C
HETATM    2  O   ACT A   1      21.125  19.609  21.373  1.00 20.00           O
HETATM    3  OXT ACT A   1      21.670  19.900  19.230  1.00 20.00           O
HETATM    4  CH3 ACT A   1      19.375  20.104  19.853  1.00 20.00           C
HETATM    5  H1  ACT A   1      19.167  20.122  18.783  1.00 20.00           H
HETATM    6  H2  ACT A   1      18.733  19.354  20.319  1.00 20.00           H
HETATM    7  H3  ACT A   1      19.071  21.069  20.267  1.00 20.00           H
END
'''

gol_pdb = '''
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  C1  GOL A   1      19.128  19.265  20.755  1.00 20.00           C
HETATM    2  O1  GOL A   1      17.768  19.028  20.478  1.00 20.00           O
HETATM    3  C2  GOL A   1      19.737  20.066  19.624  1.00 20.00           C
HETATM    4  O2  GOL A   1      19.115  21.330  19.582  1.00 20.00           O
HETATM    5  C3  GOL A   1      21.239  20.197  19.824  1.00 20.00           C
HETATM    6  O3  GOL A   1      21.752  20.949  18.746  1.00 20.00           O
HETATM    7  H11 GOL A   1      19.263  19.814  21.697  1.00 20.00           H
HETATM    8  H12 GOL A   1      19.690  18.326  20.848  1.00 20.00           H
HETATM    9  HO1 GOL A   1      17.403  18.511  21.201  1.00 20.00           H
HETATM   10  H2  GOL A   1      19.567  19.516  18.684  1.00 20.00           H
HETATM   11  HO2 GOL A   1      19.581  21.862  18.928  1.00 20.00           H
HETATM   12  H31 GOL A   1      21.436  20.686  20.787  1.00 20.00           H
HETATM   13  H32 GOL A   1      21.687  19.197  19.868  1.00 20.00           H
HETATM   14  HO3 GOL A   1      22.634  21.254  18.977  1.00 20.00           H
END
'''

# HEM heavy atoms at the CCD ideal coordinates (monomer library names)
hem_pdb = '''
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  CHA HEM A   1      22.451  20.827  20.221  1.00 20.00           C
HETATM    2  CHB HEM A   1      18.190  23.025  20.485  1.00 20.00           C
HETATM    3  CHC HEM A   1      15.972  18.774  20.043  1.00 20.00           C
HETATM    4  CHD HEM A   1      20.248  16.558  20.152  1.00 20.00           C
HETATM    5  C1A HEM A   1      21.505  21.846  20.321  1.00 20.00           C
HETATM    6  C2A HEM A   1      21.753  23.203  20.408  1.00 20.00           C
HETATM    7  C3A HEM A   1      20.543  23.826  20.482  1.00 20.00           C
HETATM    8  C4A HEM A   1      19.574  22.851  20.430  1.00 20.00           C
HETATM    9  CMA HEM A   1      20.337  25.316  20.587  1.00 20.00           C
HETATM   10  CAA HEM A   1      23.106  23.870  20.422  1.00 20.00           C
HETATM   11  CBA HEM A   1      23.658  24.190  19.036  1.00 20.00           C
HETATM   12  CGA HEM A   1      25.033  24.851  19.038  1.00 20.00           C
HETATM   13  O1A HEM A   1      26.038  24.112  19.090  1.00 20.00           O
HETATM   14  O2A HEM A   1      25.083  26.098  18.986  1.00 20.00           O
HETATM   15  C1B HEM A   1      17.164  22.091  20.335  1.00 20.00           C
HETATM   16  C2B HEM A   1      15.800  22.363  20.274  1.00 20.00           C
HETATM   17  C3B HEM A   1      15.119  21.141  20.109  1.00 20.00           C
HETATM   18  C4B HEM A   1      16.120  20.169  20.131  1.00 20.00           C
HETATM   19  CMB HEM A   1      15.147  23.720  20.299  1.00 20.00           C
HETATM   20  CAB HEM A   1      13.635  21.025  20.019  1.00 20.00           C
HETATM   21  CBB HEM A   1      12.835  20.079  19.586  1.00 20.00           C
HETATM   22  C1C HEM A   1      16.921  17.751  20.009  1.00 20.00           C
HETATM   23  C2C HEM A   1      16.664  16.387  19.886  1.00 20.00           C
HETATM   24  C3C HEM A   1      17.898  15.709  19.888  1.00 20.00           C
HETATM   25  C4C HEM A   1      18.856  16.711  20.045  1.00 20.00           C
HETATM   26  CMC HEM A   1      15.317  15.732  19.722  1.00 20.00           C
HETATM   27  CAC HEM A   1      18.035  14.227  19.788  1.00 20.00           C
HETATM   28  CBC HEM A   1      19.042  13.439  19.486  1.00 20.00           C
HETATM   29  C1D HEM A   1      21.274  17.504  20.145  1.00 20.00           C
HETATM   30  C2D HEM A   1      22.629  17.270  20.120  1.00 20.00           C
HETATM   31  C3D HEM A   1      23.256  18.479  20.132  1.00 20.00           C
HETATM   32  C4D HEM A   1      22.268  19.444  20.186  1.00 20.00           C
HETATM   33  CMD HEM A   1      23.335  15.939  20.068  1.00 20.00           C
HETATM   34  CAD HEM A   1      24.746  18.711  20.116  1.00 20.00           C
HETATM   35  CBD HEM A   1      25.371  18.845  21.502  1.00 20.00           C
HETATM   36  CGD HEM A   1      26.848  19.231  21.497  1.00 20.00           C
HETATM   37  O1D HEM A   1      27.135  20.446  21.449  1.00 20.00           O
HETATM   38  O2D HEM A   1      27.694  18.313  21.540  1.00 20.00           O
HETATM   39  NA  HEM A   1      20.161  21.624  20.337  1.00 20.00           N
HETATM   40  NB  HEM A   1      17.380  20.750  20.265  1.00 20.00           N
HETATM   41  NC  HEM A   1      18.259  17.968  20.123  1.00 20.00           N
HETATM   42  ND  HEM A   1      21.042  18.847  20.193  1.00 20.00           N
HETATM   43  FE  HEM A   1      19.209  19.793  20.272  1.00 20.00          FE
END
'''

# Gly-SEP-Gly (RDKit embedding): H on SEP only (H, HA, HB2, HB3, HOP2, HOP3);
# peptide bonds from pdb_interpretation
chain_pdb = '''
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1      17.870  21.775  17.752  1.00 20.00           N
ATOM      2  CA  GLY A   1      18.413  22.821  18.643  1.00 20.00           C
ATOM      3  C   GLY A   1      19.403  22.190  19.625  1.00 20.00           C
ATOM      4  O   GLY A   1      20.441  22.738  19.988  1.00 20.00           O
HETATM    5  N   SEP A   2      19.028  20.929  20.039  1.00 20.00           N
HETATM    6  CA  SEP A   2      19.963  20.053  20.747  1.00 20.00           C
HETATM    7  CB  SEP A   2      19.219  18.983  21.544  1.00 20.00           C
HETATM    8  OG  SEP A   2      20.108  18.358  22.460  1.00 20.00           O
HETATM    9  P   SEP A   2      19.454  17.349  23.513  1.00 20.00           P
HETATM   10  O1P SEP A   2      18.547  16.296  22.986  1.00 20.00           O
HETATM   11  O2P SEP A   2      18.793  18.302  24.609  1.00 20.00           O
HETATM   12  O3P SEP A   2      20.721  16.782  24.300  1.00 20.00           O
HETATM   13  C   SEP A   2      20.866  19.417  19.670  1.00 20.00           C
HETATM   14  O   SEP A   2      20.700  18.287  19.218  1.00 20.00           O
ATOM     15  N   GLY A   3      21.822  20.285  19.169  1.00 20.00           N
ATOM     16  CA  GLY A   3      22.511  19.972  17.932  1.00 20.00           C
ATOM     17  C   GLY A   3      21.662  20.349  16.723  1.00 20.00           C
ATOM     18  O   GLY A   3      20.590  20.939  16.718  1.00 20.00           O
ATOM     19  OXT GLY A   3      22.242  19.981  15.560  1.00 20.00           O
HETATM   20  H   SEP A   2      18.353  20.501  19.402  1.00 20.00           H
HETATM   21  HA  SEP A   2      20.594  20.650  21.417  1.00 20.00           H
HETATM   22  HB2 SEP A   2      18.405  19.447  22.113  1.00 20.00           H
HETATM   23  HB3 SEP A   2      18.777  18.221  20.892  1.00 20.00           H
HETATM   24 HOP2 SEP A   2      18.360  17.778  25.305  1.00 20.00           H
HETATM   25 HOP3 SEP A   2      21.189  16.114  23.766  1.00 20.00           H
END
'''

# Ser A 1 O-acetyl ester: ACT B 2 without OXT, its C bonded to Ser OG (restraint
# edit below)
ester_pdb = '''
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   SER A   1      18.708  21.872  19.624  1.00 20.00           N
ATOM      2  CA  SER A   1      18.478  20.406  19.606  1.00 20.00           C
ATOM      3  CB  SER A   1      19.740  19.647  19.173  1.00 20.00           C
ATOM      4  OG  SER A   1      20.821  19.902  20.087  1.00 20.00           O
HETATM    5  C   ACT B   2      22.015  19.380  19.703  1.00 20.00           C
HETATM    6  CH3 ACT B   2      23.072  19.723  20.707  1.00 20.00           C
HETATM    7  O   ACT B   2      22.209  18.721  18.691  1.00 20.00           O
ATOM      8  C   SER A   1      17.970  19.937  20.973  1.00 20.00           C
ATOM      9  O   SER A   1      17.488  20.643  21.848  1.00 20.00           O
ATOM     10  OXT SER A   1      17.978  18.598  21.128  1.00 20.00           O
ATOM     11  HA  SER A   1      17.670  20.202  18.893  1.00 20.00           H
ATOM     12  HB2 SER A   1      19.551  18.568  19.143  1.00 20.00           H
ATOM     13  HB3 SER A   1      20.030  19.976  18.167  1.00 20.00           H
HETATM   14  H1  ACT B   2      23.172  20.809  20.783  1.00 20.00           H
HETATM   15  H2  ACT B   2      22.815  19.291  21.678  1.00 20.00           H
HETATM   16  H3  ACT B   2      24.029  19.307  20.382  1.00 20.00           H
END
'''

ester_edits = '''pdb_interpretation.geometry_restraints.edits {
  bond {
    atom_selection_1 = chain B and resseq 2 and name C
    atom_selection_2 = chain A and resseq 1 and name OG
    distance_ideal = 1.34
    sigma = 0.02
  }
}'''

zinc_edits = '''pdb_interpretation.geometry_restraints.edits {
  bond {
    atom_selection_1 = chain A and resseq 1 and name S1
    atom_selection_2 = chain Z and resseq 1 and name ZN
    distance_ideal = 2.30
    sigma = 0.05
  }
}'''

# EVB A 202 of PDB entry 6gd6 (sulfonato-calix[8]arene, 96 non-H atoms)
evb_pdb = '''\
CRYST1   82.003   82.003   82.535  90.00  90.00 120.00 P 1
HETATM 1004  C11 EVB A 202      12.013 -26.691  22.100  1.00 12.34           C
HETATM 1005  C12 EVB A 202      13.041 -26.834  21.144  1.00 11.50           C
HETATM 1006  C13 EVB A 202      12.727 -27.384  19.884  1.00 11.29           C
HETATM 1007  C14 EVB A 202      14.489 -26.387  21.456  1.00 12.32           C
HETATM 1008  C15 EVB A 202      10.803 -33.183  19.971  1.00 14.38           C
HETATM 1009  C17 EVB A 202      10.884 -35.320  18.681  1.00 15.99           C
HETATM 1010  C18 EVB A 202      11.559 -36.366  18.039  1.00 17.20           C
HETATM 1011  C19 EVB A 202      12.956 -36.247  17.965  1.00 15.85           C
HETATM 1012  C20 EVB A 202      13.652 -35.153  18.494  1.00 14.39           C
HETATM 1013  C21 EVB A 202      12.952 -34.126  19.124  1.00 13.73           C
HETATM 1014  C22 EVB A 202      14.610 -24.875  21.447  1.00 12.45           C
HETATM 1015  C23 EVB A 202      14.576 -24.189  20.230  1.00 11.98           C
HETATM 1016  C1  EVB A 202       8.904 -29.722  18.317  1.00 14.03           C
HETATM 1017  C2  EVB A 202      10.294 -29.715  18.478  1.00 12.16           C
HETATM 1018  C3  EVB A 202      10.925 -30.842  19.001  1.00 12.69           C
HETATM 1019  C4  EVB A 202      10.175 -31.967  19.350  1.00 13.92           C
HETATM 1020  C5  EVB A 202       8.784 -31.961  19.184  1.00 15.89           C
HETATM 1021  C6  EVB A 202       8.121 -30.846  18.652  1.00 15.57           C
HETATM 1022  C7  EVB A 202      11.091 -28.446  18.215  1.00 11.69           C
HETATM 1023  C8  EVB A 202      11.425 -27.795  19.593  1.00 11.27           C
HETATM 1024  C9  EVB A 202      10.432 -27.646  20.575  1.00 11.87           C
HETATM 1025  C10 EVB A 202      10.673 -27.071  21.842  1.00 12.82           C
HETATM 1026  C16 EVB A 202      11.569 -34.220  19.208  1.00 14.15           C
HETATM 1027  C24 EVB A 202      14.646 -22.795  20.191  1.00 12.74           C
HETATM 1028  C25 EVB A 202      14.767 -22.083  21.396  1.00 13.21           C
HETATM 1029  C26 EVB A 202      14.819 -22.737  22.649  1.00 13.53           C
HETATM 1030  C27 EVB A 202      14.742 -24.156  22.647  1.00 12.88           C
HETATM 1031  C28 EVB A 202      14.561 -22.037  18.862  1.00 12.66           C
HETATM 1032  C29 EVB A 202      15.157 -35.117  18.418  1.00 14.52           C
HETATM 1033  C30 EVB A 202      15.901 -21.741  18.222  1.00 12.83           C
HETATM 1034  C31 EVB A 202      16.545 -22.717  17.464  1.00 13.05           C
HETATM 1035  C32 EVB A 202      17.778 -22.449  16.877  1.00 13.15           C
HETATM 1036  C33 EVB A 202      18.351 -21.170  17.046  1.00 14.23           C
HETATM 1037  C34 EVB A 202      17.736 -20.155  17.802  1.00 15.19           C
HETATM 1038  C35 EVB A 202      16.495 -20.473  18.387  1.00 14.03           C
HETATM 1039  C36 EVB A 202      15.799 -34.367  17.284  1.00 14.30           C
HETATM 1040  C37 EVB A 202      16.181 -35.071  16.140  1.00 16.13           C
HETATM 1041  C38 EVB A 202      16.818 -34.445  15.053  1.00 17.10           C
HETATM 1042  C39 EVB A 202      17.065 -33.069  15.190  1.00 15.70           C
HETATM 1043  C40 EVB A 202      16.691 -32.352  16.335  1.00 13.78           C
HETATM 1044  C41 EVB A 202      16.058 -33.011  17.384  1.00 13.96           C
HETATM 1045  C42 EVB A 202      18.497 -23.531  16.062  1.00 12.83           C
HETATM 1046  C43 EVB A 202      16.948 -30.851  16.429  1.00 13.29           C
HETATM 1047  C44 EVB A 202      19.409 -24.390  16.944  1.00 13.85           C
HETATM 1048  C45 EVB A 202      18.895 -25.448  17.691  1.00 12.80           C
HETATM 1049  C46 EVB A 202      19.732 -26.221  18.496  1.00 13.08           C
HETATM 1050  C47 EVB A 202      21.107 -25.943  18.577  1.00 11.22           C
HETATM 1051  C48 EVB A 202      21.660 -24.883  17.822  1.00 15.04           C
HETATM 1052  C49 EVB A 202      20.786 -24.119  17.018  1.00 14.27           C
HETATM 1053  C50 EVB A 202      18.135 -30.432  17.287  1.00 13.55           C
HETATM 1054  C51 EVB A 202      19.250 -31.258  17.449  1.00 15.45           C
HETATM 1055  C52 EVB A 202      20.370 -30.869  18.197  1.00 17.61           C
HETATM 1056  C53 EVB A 202      20.308 -29.601  18.822  1.00 16.26           C
HETATM 1057  C54 EVB A 202      19.197 -28.745  18.658  1.00 14.36           C
HETATM 1058  C55 EVB A 202      18.115 -29.173  17.886  1.00 13.20           C
HETATM 1059  O1  EVB A 202      17.576 -25.758  17.633  1.00 13.47           O
HETATM 1060  O2  EVB A 202      15.971 -23.939  17.307  1.00 13.01           O
HETATM 1061  O3  EVB A 202      14.474 -24.919  19.073  1.00 12.50           O
HETATM 1062  O4  EVB A 202      13.688 -27.480  18.910  1.00 12.17           O
HETATM 1063  O5  EVB A 202      12.282 -30.835  19.142  1.00 12.28           O
HETATM 1064  O6  EVB A 202      13.608 -33.045  19.637  1.00 13.73           O
HETATM 1065  O7  EVB A 202      15.693 -32.318  18.494  1.00 13.33           O
HETATM 1066  O8  EVB A 202      17.034 -28.365  17.658  1.00 13.60           O
HETATM 1067  S64 EVB A 202      23.285 -24.545  17.882  1.00 20.66           S
HETATM 1068  S65 EVB A 202      18.451 -18.676  18.025  1.00 17.88           S
HETATM 1069  S66 EVB A 202      14.956 -21.906  24.089  1.00 15.86           S
HETATM 1070  S67 EVB A 202       9.441 -26.908  22.963  1.00 14.51           S
HETATM 1071  S68 EVB A 202       6.491 -30.822  18.470  1.00 18.91           S
HETATM 1072  S69 EVB A 202      10.784 -37.677  17.446  1.00 21.20           S
HETATM 1073  S70 EVB A 202      17.255 -35.282  13.707  1.00 23.19           S
HETATM 1074  S71 EVB A 202      21.670 -31.865  18.325  1.00 22.22           S
HETATM 1075  C72 EVB A 202      19.191 -27.383  19.345  1.00 14.06           C
HETATM 1076  O9  EVB A 202      23.890 -25.254  19.011  1.00 25.74           O
HETATM 1077  O10 EVB A 202      23.926 -24.996  16.636  1.00 29.35           O
HETATM 1078  O11 EVB A 202      23.482 -23.096  17.974  1.00 29.47           O
HETATM 1079  O12 EVB A 202      19.171 -18.319  16.802  1.00 22.43           O
HETATM 1080  O13 EVB A 202      17.402 -17.689  18.353  1.00 19.30           O
HETATM 1081  O14 EVB A 202      19.353 -18.799  19.191  1.00 21.60           O
HETATM 1082  O15 EVB A 202      16.057 -20.943  23.979  1.00 19.19           O
HETATM 1083  O16 EVB A 202      13.667 -21.229  24.321  1.00 19.05           O
HETATM 1084  O17 EVB A 202      15.203 -22.902  25.138  1.00 16.00           O
HETATM 1085  O18 EVB A 202       9.829 -25.934  23.976  1.00 15.42           O
HETATM 1086  O19 EVB A 202       9.151 -28.266  23.456  1.00 14.57           O
HETATM 1087  O20 EVB A 202       8.258 -26.361  22.207  1.00 16.56           O
HETATM 1088  O21 EVB A 202       5.965 -29.591  19.098  1.00 23.20           O
HETATM 1089  O22 EVB A 202       5.887 -32.012  19.077  1.00 24.27           O
HETATM 1090  O23 EVB A 202       6.235 -30.752  17.037  1.00 19.32           O
HETATM 1091  O24 EVB A 202       9.548 -37.924  18.197  1.00 21.99           O
HETATM 1092  O25 EVB A 202      11.635 -38.866  17.730  1.00 25.77           O
HETATM 1093  O26 EVB A 202      10.683 -37.579  16.018  1.00 26.13           O
HETATM 1094  O27 EVB A 202      17.325 -34.383  12.580  1.00 25.69           O
HETATM 1095  O28 EVB A 202      16.306 -36.388  13.496  1.00 28.74           O
HETATM 1096  O29 EVB A 202      18.573 -35.888  13.959  1.00 29.77           O
HETATM 1097  O30 EVB A 202      22.854 -31.061  18.595  1.00 25.96           O
HETATM 1098  O31 EVB A 202      21.382 -32.718  19.452  1.00 24.87           O
HETATM 1099  O32 EVB A 202      21.810 -32.685  17.104  1.00 27.28           O
END
'''

# ------------------------------------------------------------------------------

def get_model(pdb_str, cifs=(), edits=None):
  '''cifs: (code, restraint cif text); edits: pdb_interpretation PHIL.'''
  ro = [(code + '.cif', iotbx.cif.reader(input_string=t).model()) for code, t in cifs]
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(lines=pdb_str.split('\n'), source_info=None),
    restraint_objects=ro or None, log=null_out())
  if edits is None:
    model.process(make_restraints=True)
  else:
    p = mmtbx.model.manager.get_default_pdb_interpretation_scope().fetch(
      iotbx.phil.parse(edits)).extract()
    model.process(make_restraints=True, pdb_interpretation_params=p)
  return model

def pdb_from_cif(code, cif_text, drop=(), extra=()):
  '''One residue (chain A, resseq 1) at the restraint file's coordinates.'''
  b = iotbx.cif.reader(input_string=cif_text).model()['comp_%s' % code]
  ids, el = b['_chem_comp_atom.atom_id'], b['_chem_comp_atom.type_symbol']
  x, y, z = [b['_chem_comp_atom.%s' % c] for c in 'xyz']
  out = ['CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1']
  for k in range(len(ids)):
    if ids[k] in drop:
      continue
    n = ids[k] if len(ids[k]) == 4 else ' ' + ids[k]
    out.append('HETATM%5d %-4s %3s A   1    %8.3f%8.3f%8.3f  1.00 20.00          %2s' % (
      k + 1, n, code, float(x[k]) + 20, float(y[k]) + 20, float(z[k]) + 20, el[k]))
  return '\n'.join(out + list(extra) + ['END'])

def build(model, chain='A', resseq=1, altloc='', limit=False):
  '''limit: with the iteration limits (limit_iterations=True); default without.'''
  kw = dict(limit_iterations=True) if limit else {}
  for rg in model.get_hierarchy().residue_groups():
    if rg.parent().id == chain and rg.resseq_as_int() == resseq:
      return rdkit_utils.residue_molecule(model, rg, altloc=altloc, **kw)
  raise AssertionError('no residue %s %d' % (chain, resseq))

def smiles(r):
  '''Canonical SMILES of the fragment molecule, without stereo.'''
  return Chem.MolToSmiles(Chem.RemoveHs(r.fragment_mol), isomericSmiles=False)

def names(r):
  return sorted([a.GetProp('_Name') for a in r.mol.GetAtoms()])

def charged(r):
  return sorted([(a.GetProp('_Name'), a.GetFormalCharge()) for a in r.mol.GetAtoms()
    if a.GetFormalCharge()])

def zzs_cif():
  '''ZSH with a Zn in the residue bonded to S1 ('metal').'''
  t = zsh_cif.replace('ZSH', 'ZZS').replace("'ZZS' ligand 9 3", "'ZZS' ligand 10 4")
  t = t.replace(' ZZS  HS11 H  H     0   0.000   1.9180   1.0419  -0.1009\n',
    ' ZZS  HS11 H  H     0   0.000   1.9180   1.0419  -0.1009\n'
    ' ZZS  ZN1  ZN ZN    0   0.000   3.5394   1.0507   1.8340\n')
  t = t.rstrip('\n') + '\n ZZS  S1   ZN1  metal    2.300  0.050\n'
  assert t.count('ZN1') == 2
  return t

class captured(object):
  '''Everything written to the process's stdout and stderr (file descriptors).'''
  def __enter__(self):
    sys.stdout.flush()
    sys.stderr.flush()
    self.tmp = tempfile.TemporaryFile(mode='w+')
    self.saved = [os.dup(1), os.dup(2)]
    os.dup2(self.tmp.fileno(), 1)
    os.dup2(self.tmp.fileno(), 2)
    return self
  def __exit__(self, *args):
    sys.stdout.flush()
    sys.stderr.flush()
    os.dup2(self.saved[0], 1)
    os.dup2(self.saved[1], 2)
    for f in self.saved:
      os.close(f)
    self.tmp.seek(0)
    self.text = self.tmp.read()
    self.tmp.close()

# ------------------------------------------------------------------------------

limit_text = 'Max Iterations Exceeded in Determine Bond Orders'
charge_text = 'Final molecular charge (0) does not match input (-1); could not find ' \
  'valid bond ordering'

class stand_in(object):
  '''
  rdDetermineBonds.DetermineBondOrders replaced inside the block. stop(n, charge)
  (n: number of the call, from 1): an Exception: raised; true: RuntimeError with
  RDKit's text at the iteration limit; else the call is passed on with the
  arguments it was given. limits: the maxIterations of each call, None if not
  given; keywords: the keyword names of each call.
  '''
  def __init__(self, stop):
    self.stop, self.calls, self.limits, self.keywords = stop, 0, [], []
  def __enter__(self):
    from rdkit.Chem import rdDetermineBonds
    self.module, self.real = rdDetermineBonds, rdDetermineBonds.DetermineBondOrders
    def replaced(mol, **kw):
      self.calls += 1
      self.limits.append(kw.get('maxIterations'))
      self.keywords.append(sorted(kw))
      what = self.stop(self.calls, kw.get('charge', 0))
      if isinstance(what, Exception):
        raise what
      if what:
        raise RuntimeError(limit_text)
      return self.real(mol, **kw)
    rdDetermineBonds.DetermineBondOrders = replaced
    return self
  def __exit__(self, *args):
    self.module.DetermineBondOrders = self.real

def evb_model(name):
  '''
  The EVB model; None, with the skip message, without restraints for EVB (looked
  for before the model is processed, which would stop with a Sorry).
  '''
  from mmtbx.monomer_library import server
  if server.server().get_comp_comp_id_direct('EVB') is None:
    print('Skipping %s: no restraints for EVB' % name)
    return None
  return get_model(evb_pdb)

def exercise_carboxylate():
  ''''deloc' C-O and -1 on one O (G39/ACT style): carboxylate, total -1.'''
  for code, text in (('ZAC', zac_cif), ('ACT', None)):
    if text is None:
      r = build(get_model(act_pdb))
    else:
      r = build(get_model(pdb_from_cif(code, text), cifs=((code, text),)))
    assert r.ok, r.reason
    assert (r.total_charge, r.total_charge_source) == (-1, 'formal charges')
    assert r.charge_certain is True and r.hydrogens == 'model'
    assert r.h_differences == [] and r.uncertain_atoms == []
    assert smiles(r) == 'CC(=O)[O-]', smiles(r)
    assert r.differences == dict(bonds=[], charges=[]), r.differences
    assert r.caps == [] and r.added_h == []
    assert sorted(r.rdkit_to_iseq.values()) == list(range(r.mol.GetNumAtoms()))
    assert r.seconds < 1
    # sanitized: hybridization assigned
    c = [a for a in r.mol.GetAtoms() if a.GetSymbol() == 'C' and
      [n for n in a.GetNeighbors() if n.GetSymbol() == 'O']][0]
    assert c.GetHybridization() == Chem.HybridizationType.SP2
  # the -1 on the other O: resonance-equivalent, no difference reported either way
  other = zac_cif.replace(' ZAC  O1   O  O     0 ', ' ZAC  O1   O  O    -1 ').replace(
    ' ZAC  O2   O  O    -1 ', ' ZAC  O2   O  O     0 ')
  assert other != zac_cif
  r = build(get_model(pdb_from_cif('ZAC', other), cifs=(('ZAC', other),)))
  assert r.ok and r.total_charge == -1 and r.differences['charges'] == [], r.differences

def exercise_zwitterion():
  '''MES-style zwitterion: sulfonate ('deloc'), ammonium; total 0.'''
  r = build(get_model(pdb_from_cif('ZZW', zzw_cif), cifs=(('ZZW', zzw_cif),)))
  assert r.ok, r.reason
  assert r.total_charge == 0
  assert smiles(r) == '[NH3+]CCS(=O)(=O)[O-]', smiles(r)
  assert [(n[0], q) for n, q in charged(r)] == [('N', 1), ('O', -1)], charged(r)
  assert r.differences['charges'] == [], r.differences

def exercise_triphosphate():
  '''Methyl triphosphate: total -4, P neutral (no P+), the charges on terminal O.'''
  r = build(get_model(pdb_from_cif('ZTP', ztp_cif), cifs=(('ZTP', ztp_cif),)))
  assert r.ok, r.reason
  assert r.total_charge == -4
  q = charged(r)
  assert len(q) == 4 and set([c for n, c in q]) == set([-1]), q
  assert [n for n, c in q if n.startswith('P')] == []
  assert r.differences['charges'] == [], r.differences

def exercise_partial_charges():
  '''
  Partial charges only, 'coval' bonds: no formal charges, so the totals -10..+10 are
  searched; -1 is the only plausible one (-3 charges a carbon), uncertain; a charge
  column of only '?' counts as missing.
  '''
  r = build(get_model(pdb_from_cif('ZPC', zpc_cif), cifs=(('ZPC', zpc_cif),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source) == (-1, 'search'), r.total_charge_source
  assert r.charge_certain is False
  assert r.search['valid'] == [-3, -1] and r.search['set_aside'] == [-3], r.search
  assert r.search['calls'] == 21
  assert smiles(r) == 'CC(=O)[O-]'
  assert [n for n in r.charge_notes if n.startswith('sum of partial charges -1.000')]
  zqm = zpc_cif.replace('ZPC', 'ZQM').replace(
    '_chem_comp_atom.partial_charge', '_chem_comp_atom.charge\n_chem_comp_atom.partial_charge')
  lines = []
  for l in zqm.split('\n'):
    if l.startswith(' ZQM ') and len(l.split()) == 8:
      p = l.split()
      l = ' '.join(p[:4] + ['?'] + p[4:])
    lines.append(l)
  zqm = '\n'.join(lines)
  r = build(get_model(pdb_from_cif('ZQM', zqm), cifs=(('ZQM', zqm),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source, r.charge_certain) == (-1, 'search', False)

def exercise_chain_residue():
  '''
  SEP between two Gly: caps on N and C (polymer bonds), OXT absent and not capped,
  the phosphate as modelled (HOP2 and HOP3: neutral; GeoStd SEP has no charge
  column, so the total comes from the search: 0 is the only valid one; -2, with a
  single C-O, contradicts the file's C=O).
  '''
  model = get_model(chain_pdb)
  r = build(model, resseq=2)
  assert r.ok, r.reason
  atoms = model.get_hierarchy().atoms()
  assert sorted([(c['kind'], atoms[c['on']].name.strip(), atoms[c['partner']].name.strip(),
    atoms[c['partner']].parent().parent().resseq_as_int()) for c in r.caps]) == [
    ('linked', 'C', 'N', 3), ('linked', 'N', 'C', 1)], r.caps
  assert sorted([atoms[i].name.strip() for i in r.linked]) == ['C', 'N']
  assert r.missing_neighbour == []
  assert 'OXT' not in names(r)
  assert (r.total_charge, r.total_charge_source) == (0, 'search'), r.search
  assert r.search['disagree'] == {-2: ['C-O: restraint file 2, RDKit 1']}, r.search
  assert r.hydrogens == 'model' and r.h_differences == []
  assert charged(r) == []
  p = [b for b in r.mol.GetBonds() if 'P' in (b.GetBeginAtom().GetSymbol(),
    b.GetEndAtom().GetSymbol()) and b.GetBondType() == Chem.BondType.DOUBLE]
  assert len(p) == 1
  caps = [a for a in r.mol.GetAtoms() if a.HasProp('cap')]
  assert len(caps) == 2 and r.fragment_mol.GetNumAtoms() == r.mol.GetNumAtoms() - 2
  assert [r.rdkit_to_iseq.get(a.GetIdx()) for a in caps] == [None, None]
  # without any H: the restraint file's H; the peptide N keeps its one H (the
  # polymer bond does not replace it)
  no_h = '\n'.join([l for l in chain_pdb.split('\n') if not (l.startswith('HETATM') and
    l[76:78].strip() == 'H')])
  model = get_model(no_h)
  r = build(model, resseq=2)
  assert r.ok, r.reason
  assert len(r.added_h) == 6 and len(r.caps) == 2
  assert r.hydrogens == 'restraint file (no H in the model)' and r.h_differences == []
  assert sorted(r.uncertain_atoms) == ['N', 'O2P', 'O3P'], r.uncertain_atoms
  n = [a for a in r.mol.GetAtoms() if a.HasProp('_Name') and a.GetProp('_Name') == 'N'][0]
  assert sorted([x.GetSymbol() for x in n.GetNeighbors()]) == ['C', 'H', 'H']
  assert charged(r) == []

def exercise_covalent_link():
  '''
  An acyl ester to Ser OG: a cap on the ligand's C, OXT (leaving) not capped: no
  carboxylate. An ether GOL C3-O1 GOL: the link replaces the leaving O3, C3 keeps
  both H.
  '''
  model = get_model(ester_pdb, edits=ester_edits)
  r = build(model, chain='B', resseq=2)
  assert r.ok, r.reason
  atoms = model.get_hierarchy().atoms()
  assert [(c['kind'], atoms[c['on']].name.strip(), atoms[c['partner']].name.strip())
    for c in r.caps] == [('linked', 'C', 'OG')]
  assert r.missing_neighbour == []
  assert r.total_charge == 0 and charged(r) == []
  assert smiles(r) == 'CC=O', smiles(r)
  # GOL A without O3, its C3 bonded to O1 of GOL B (O3 the leaving atom): the link
  # replaces O3, not an H, so C3 keeps H31 and H32 (model H, and without H)
  a = [l for l in gol_pdb.split('\n') if l[12:16].strip() not in ('O3', 'HO3', 'END')]
  b = [l[:21] + 'B' + l[22:30] + '%8.3f' % (float(l[30:38]) + 6.0) + l[38:]
    for l in gol_pdb.split('\n') if l.startswith('HETATM')]
  edits = zinc_edits.replace('chain A and resseq 1 and name S1',
    'chain A and resseq 1 and name C3').replace('chain Z and resseq 1 and name ZN',
    'chain B and resseq 1 and name O1').replace('2.30', '1.43')
  model = get_model('\n'.join(a + b + ['END']), edits=edits)
  r = build(model)
  assert r.ok, r.reason
  atoms = model.get_hierarchy().atoms()
  assert [(c['kind'], atoms[c['on']].name.strip(), atoms[c['partner']].name.strip())
    for c in r.caps] == [('linked', 'C3', 'O1')]
  assert r.hydrogens == 'model' and r.h_differences == []
  assert smiles(r) == 'CC(O)CO', smiles(r)
  no_h = [l for l in a if not (l.startswith('HETATM') and l[12:16].strip().startswith('H'))]
  r = build(get_model('\n'.join(no_h + b + ['END']), edits=edits))
  assert r.ok, r.reason
  assert sorted([r.mol.GetAtomWithIdx(k).GetProp('_Name') for k in r.added_h]) == [
    'H11', 'H12', 'H2', 'H31', 'H32', 'HO1', 'HO2']

def exercise_metal():
  '''A thiolate on Zn: the thiol H missing on a metal-bound S counts as a deprotonation.'''
  zn = 'HETATM   99 ZN    ZN Z   1    %8.3f%8.3f%8.3f  1.00 20.00          ZN'
  b = iotbx.cif.reader(input_string=zsh_cif).model()['comp_ZSH']
  xyz = dict([(n, [float(b['_chem_comp_atom.%s' % c][k]) + 20 for c in 'xyz'])
    for k, n in enumerate(b['_chem_comp_atom.atom_id'])])
  s, c = xyz['S1'], xyz['C1']
  d = [s[k] - c[k] for k in range(3)]
  n = sum([v * v for v in d]) ** 0.5
  site = [s[k] + 2.3 * d[k] / n for k in range(3)]
  pdb = pdb_from_cif('ZSH', zsh_cif, drop=('HS11',), extra=(zn % tuple(site),))
  model = get_model(pdb, cifs=(('ZSH', zsh_cif),), edits=zinc_edits)
  r = build(model)
  assert r.ok, r.reason
  atoms = model.get_hierarchy().atoms()
  assert [atoms[i].name.strip() for i in r.metal_bound] == ['S1']
  assert r.total_charge == -1
  assert [x for x in r.charge_notes if 'deprotonation' in x], r.charge_notes
  assert r.h_differences == [dict(atom='S1', model=0, restraint_file=1,
    kind='deprotonation', added=[])], r.h_differences
  assert r.hydrogens == 'model' and r.uncertain_atoms == []
  assert smiles(r) == 'CC[S-]', smiles(r)
  assert 'ZN' not in [a.GetSymbol().upper() for a in r.mol.GetAtoms()]
  # the Zn belongs to another residue: not in the fragments
  rg = [g for g in model.get_hierarchy().residue_groups() if g.parent().id == 'A'][0]
  rc = rdkit_utils.residue_rigid_components(model, rg)
  assert rc.approximate is None
  assert [sorted([atoms[i].name.strip() for i in c]) for c in rc.components] == [
    ['C1', 'C2', 'HC11', 'HC12', 'HC21', 'HC22', 'HC23', 'S1']]

def exercise_no_h():
  '''A residue without H: the restraint file's H added (acetate: three).'''
  pdb = '\n'.join([l for l in act_pdb.split('\n') if not l[12:16].strip().startswith('H')])
  r = build(get_model(pdb))
  assert r.ok, r.reason
  assert len(r.added_h) == 3 and r.total_charge == -1
  assert r.hydrogens == 'restraint file (no H in the model)'
  assert r.h_differences == [] and r.uncertain_atoms == []
  assert smiles(r) == 'CC(=O)[O-]'
  assert [r.rdkit_to_iseq.get(k) for k in r.added_h] == [None] * 3

def exercise_missing_heavy_atoms():
  '''
  GOL without O3: a cap on C3 (C3 keeps its two H), HO3 left out (noted); acetate
  without OXT: a cap on C, total 0 (OXT's -1 drops out).
  '''
  pdb = '\n'.join([l for l in gol_pdb.split('\n') if l[12:16].strip() != 'O3'])
  model = get_model(pdb)
  r = build(model)
  assert r.ok, r.reason
  atoms = model.get_hierarchy().atoms()
  assert [(c['kind'], atoms[c['on']].name.strip(), c['partner']) for c in r.caps] == [
    ('missing', 'C3', 'O3')]
  assert [atoms[i].name.strip() for i in r.missing_neighbour] == ['C3']
  assert r.total_charge == 0 and smiles(r) == 'CC(O)CO', smiles(r)
  assert 'HO3' not in names(r)
  assert 'H without its heavy atom, left out: HO3' in r.charge_notes, r.charge_notes
  pdb = '\n'.join([l for l in act_pdb.split('\n') if l[12:16].strip() != 'OXT'])
  r = build(get_model(pdb))
  assert r.ok, r.reason
  assert [(c['kind'], c['partner']) for c in r.caps] == [('missing', 'OXT')]
  assert r.total_charge == 0 and smiles(r) == 'CC=O', smiles(r)

def exercise_split_oxygen():
  '''ACT with OXT in two conformers: one molecule per conformer, each with its own OXT.'''
  lines = []
  for l in act_pdb.split('\n'):
    if l[12:16].strip() == 'OXT':
      lines.append(l[:16] + 'A' + l[17:54] + '  0.50' + l[60:])
      x = float(l[30:38]) + 0.3
      lines.append(l[:16] + 'B' + l[17:30] + '%8.3f' % x + l[38:54] + '  0.50' + l[60:])
    else:
      lines.append(l)
  model = get_model('\n'.join(lines))
  atoms = model.get_hierarchy().atoms()
  for alt in ('A', 'B'):
    r = build(model, altloc=alt)
    assert r.ok, r.reason
    assert r.total_charge == -1 and smiles(r) == 'CC(=O)[O-]'
    oxt = [i for k, i in r.rdkit_to_iseq.items() if atoms[i].name.strip() == 'OXT']
    assert [atoms[i].parent().altloc for i in oxt] == [alt]
    assert r.mol.GetNumAtoms() == 7

def exercise_formal_total():
  '''
  With formal charges the total is tried first: ZAH (-1 on O2, the model has the
  file's HO21) and ZNC (-1 on both O) cannot be built at the formal total in the
  input, canonical and 10 random atom orders (12 calls), so the total is searched
  (21 calls) with a note: ZAH acetic acid 0, ZNC acetate -1, neither certain.
  '''
  note = 'restraint file formal charges inconsistent, total searched: '
  tail = ' (also in the canonical and 10 random atom orders)'
  for name, cif, formal, total, smi in (('ZAH', zah_cif, -1, 0, 'CC(=O)O'),
      ('ZNC', znc_cif, -2, -1, 'CC(=O)[O-]')):
    r = build(get_model(pdb_from_cif(name, cif), cifs=((name, cif),)))
    assert r.ok, r.reason
    assert r.total_charge == total and smiles(r) == smi, (r.total_charge, smiles(r))
    assert r.total_charge_source == 'search' and r.charge_certain is False
    assert r.search['calls'] == 12 + 21 and r.search['order'] is None
    notes = [n for n in r.charge_notes if n.startswith(note)]
    assert len(notes) == 1, r.charge_notes
    assert notes[0][len(note):].startswith(
      'DetermineBondOrders fails for %s with the formal total %d:' % (name, formal)), notes
    assert notes[0].endswith(tail), notes

def exercise_carbon_charge():
  '''
  A formal charge on a carbon with four bonds cannot be drawn: ZSO (GeoStd's SSD in
  small: -1 on the CH2 C3 next to the sulfonium S1, the sulfate as in the CCD, S2
  with three O-) fails at the file's total -3; without C3's charge the file's
  molecule, -2, certain, noted; not the search's 0. The carbons on S1 differ.
  '''
  r = build(get_model(pdb_from_cif('ZSO', zso_cif), cifs=(('ZSO', zso_cif),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source, r.charge_certain) == (
    -2, 'restraint file', True), (r.total_charge, r.total_charge_source)
  assert r.charge_notes == ['formal charge ignored on C3 (-1) (a carbon with four '
    'bonds): total -2, not -3'], r.charge_notes
  assert smiles(r) == 'C[S+](C)CCOS([O-])([O-])[O-]', smiles(r)
  assert r.search['calls'] == 12 and r.search['valid'] == [], r.search
  assert r.differences == {'bonds': [], 'charges': ['C1 C2 C3: restraint file -1, '
    'RDKit +0']}, r.differences

def exercise_file_first():
  '''
  Every bond between the heavy atoms present has an explicit order and the file has
  formal charges: the molecule from the file (ZAA acetic acid; ZSH thiolate on a
  Zn of the residue, the deprotonation applied to S1), no DetermineBondOrders call.
  Otherwise DetermineBondOrders, retried in other atom orders: GeoStd AQS with
  C1A-C2A made 'coval' fails in the input order at +2 and succeeds in a random one.
  '''
  zaa = zah_cif.replace('ZAH', 'ZAA').replace(' ZAA  O2   O  O    -1 ',
    ' ZAA  O2   O  O     0 ').replace(' ZAA  C1   O1   deloc ', ' ZAA  C1   O1   double'
    ).replace(' ZAA  C1   O2   deloc ', ' ZAA  C1   O2   single')
  r = build(get_model(pdb_from_cif('ZAA', zaa), cifs=(('ZAA', zaa),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source, r.charge_certain) == (0,
    'restraint file', True)
  assert r.search['calls'] == 0 and smiles(r) == 'CC(=O)O'
  model = get_model(pdb_from_cif('ZZS', zzs_cif(), drop=('HS11',)), cifs=(('ZZS', zzs_cif()),))
  r = build(model)
  assert r.ok and (r.total_charge, r.total_charge_source) == (-1, 'restraint file'), r.reason
  assert charged(r) == [('S1', -1)]
  # ZAC ('deloc' C-O): DetermineBondOrders
  r = build(get_model(pdb_from_cif('ZAC', zac_cif), cifs=(('ZAC', zac_cif),)))
  assert r.total_charge_source == 'formal charges' and r.search['order'] == 'input'
  import re
  from mmtbx.monomer_library import server
  path = os.path.join(server.server().geostd_path, 'a', 'data_AQS.cif')
  with open(path) as fh:
    text = fh.read()
  coval = re.sub(r'( AQS\s+C1A\s+C2A\s+)single', r'\1coval ', text)
  assert coval != text
  r = build(get_model(pdb_from_cif('AQS', text), cifs=(('AQS', text),)))
  assert r.ok and r.total_charge_source == 'restraint file', r.reason
  r = build(get_model(pdb_from_cif('AQS', coval), cifs=(('AQS', coval),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source) == (2, 'formal charges')
  assert r.search['order'].startswith('random (seed ') and r.search['calls'] > 2, r.search
  assert 'DetermineBondOrders succeeded in the %s atom order' % r.search['order'] in \
    r.charge_notes
  assert r.differences['bonds'] == [], r.differences

# GeoStd MH6 as it was until 2026-12-18: with H on the imine N
# Source: github.com/phenix-project/geostd, m/data_MH6.cif at revision
# 9003636d67
cif_mh6_old = """\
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
 MH6  MH6  '(2E)-3-hydroxy-2-iminopropanoic acid'  peptide  10  6  .  2022-03-22  2024-03-08
;
Directly from eLBOW using geometry from QM method PBEh-3c with CPCM solvent model
Validated by Mogul as PERFECT
Added dihedrals for adding hydrogens : 2024-03-08
Removed OXT atom : 2026-11-26
;

data_comp_MH6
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
 MH6  N    N  N     0  -0.566   0.4747   1.5940   0.0308
 MH6  CA   C  C     0   0.007   0.2616   0.3473   0.0181
 MH6  C    C  C     0   0.385  -1.1795  -0.1875   0.0217
 MH6  CB   C  CH2   0  -0.197   1.3462  -0.6987   0.0066
 MH6  OG   O  OH1   0  -0.678   2.6042  -0.0726  -0.0235
 MH6  O    O  O     0  -0.592  -1.2778  -1.4292   0.0758
 MH6  H    H  H     0   0.328   1.4774   1.7780   0.0306
 MH6  HB2  H  HCH2  0   0.220   1.2231  -1.3341   0.8923
 MH6  HB3  H  HCH2  0   0.218   1.1914  -1.3523  -0.8610
 MH6  HG   H  HOH1  0   0.463   3.2816  -0.7535   0.0006

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
_chem_comp_bond.value_dist_neutron
 MH6  N   CA   double  1.265  0.020  1.265
 MH6  CA  C    single  1.537  0.020  1.537
 MH6  CA  CB   single  1.507  0.020  1.507
 MH6  C   O    deloc   1.247  0.020  1.247
 MH6  CB  OG   single  1.406  0.020  1.406
 MH6  N   H    single  0.860  0.020  1.020
 MH6  CB  HB2  single  0.970  0.020  1.090
 MH6  CB  HB3  single  0.970  0.020  1.090
 MH6  OG  HG   single  0.850  0.020  0.980

loop_
_chem_comp_angle.comp_id
_chem_comp_angle.atom_id_1
_chem_comp_angle.atom_id_2
_chem_comp_angle.atom_id_3
_chem_comp_angle.value_angle
_chem_comp_angle.value_angle_esd
 MH6  H    N   CA   110.10  3.000
 MH6  CB   CA  C    115.68  3.000
 MH6  CB   CA  N    124.27  3.000
 MH6  C    CA  N    120.05  3.000
 MH6  O    C   CA   114.87  3.000
 MH6  HB3  CB  HB2  106.11  3.000
 MH6  HB3  CB  OG   112.00  3.000
 MH6  HB2  CB  OG   112.07  3.000
 MH6  HB3  CB  CA   108.55  3.000
 MH6  HB2  CB  CA   108.37  3.000
 MH6  OG   CB  CA   109.58  3.000
 MH6  HG   OG  CB   108.35  3.000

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
 MH6  Var_01  O   C   CA  N   -176.58  30.0  2
 MH6  Var_02  OG  CB  CA  N     -1.54  30.0  3
 MH6  Var_03  H   N   CA  C    179.73   0.0  2
 MH6  Var_04  HG  OG  CB  CA   178.05  30.0  3

loop_
_chem_comp_plane_atom.comp_id
_chem_comp_plane_atom.plane_id
_chem_comp_plane_atom.atom_id
_chem_comp_plane_atom.dist_esd
 MH6  plan-1  CA  0.020
 MH6  plan-1  C   0.020
 MH6  plan-1  O   0.020
 MH6  plan-2  N   0.020
 MH6  plan-2  CA  0.020
 MH6  plan-2  C   0.020
 MH6  plan-2  CB  0.020
 MH6  plan-2  H   0.020
"""

def exercise_peptide_ends():
  '''
  A peptide restraint file whose unlinked N or C has a valence open gets a cap for
  the absent neighbour residue: GeoStd 4GJ (N-CA and N-H single, no H2) alone:
  capped N, ok; MH6 with the imine N=CA and its H (cif_mh6_old; GeoStd's entry
  until 2026-12-18): no cap on N, ok. Without a terminal OXT (GeoStd amino acids
  since phenix-project/geostd#1) the C is capped as well (MH6: C only).
  GeoStd's MH6 as it is: N capped exactly when the entry has no H on N.
  '''
  from mmtbx.monomer_library import server
  geostd = server.server().geostd_path
  def library(code):
    with open(os.path.join(geostd, code[0].lower(), 'data_%s.cif' % code)) as fh:
      return fh.read()
  def h_on_n(text):
    # the H or D (by element) bonded to N, the bond row either way round
    block = iotbx.cif.reader(input_string=text).model()['comp_MH6']
    element = dict(zip(block['_chem_comp_atom.atom_id'],
      [e.strip().upper() for e in block['_chem_comp_atom.type_symbol']]))
    found = []
    for a, b in zip(block['_chem_comp_bond.atom_id_1'],
        block['_chem_comp_bond.atom_id_2']):
      for x, y in ((a, b), (b, a)):
        if x == 'N' and element[y] in ('H', 'D'): found.append(y)
    assert len(found) <= 1, found
    return found
  mh6 = library('MH6')
  row = ' MH6  N   H    single'
  assert cif_mh6_old.count(row) == 1
  reversed_row = cif_mh6_old.replace(row, ' MH6  H   N    single')
  assert h_on_n(cif_mh6_old) == h_on_n(reversed_row) == ['H']
  for code, text, n_capped in (('4GJ', library('4GJ'), True),
      ('MH6', cif_mh6_old, not h_on_n(cif_mh6_old)),
      ('MH6', reversed_row, not h_on_n(reversed_row)),
      ('MH6', mh6, not h_on_n(mh6))):
    model = get_model(pdb_from_cif(code, text), cifs=((code, text),))
    r = build(model)
    assert r.ok, (code, r.reason)
    atoms = model.get_hierarchy().atoms()
    caps = [(atoms[c['on']].name.strip(), c['partner']) for c in r.caps]
    expected = [('N', '(no preceding residue)')] if n_capped else []
    if 'OXT' not in [a.name.strip() for a in atoms]:
      expected.append(('C', '(no following residue)'))
    assert caps == expected, (code, caps)

def exercise_search():
  '''
  No formal charges: the totals -10..+10, one plausible total taken, uncertain. ZGU
  (partial sum 1.548): +1 (-1 contradicts the file's C2=N2); ZNM: 0 (-2 as
  CN([O-])[O-] contradicts the file's N1=O1); ZNM with 'coval' bonds: -2 and 0 both
  valid, ambiguous.
  '''
  r = build(get_model(pdb_from_cif('ZGU', zgu_cif), cifs=(('ZGU', zgu_cif),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source, r.charge_certain) == (1, 'search', False)
  assert 'sum of partial charges 1.548' in r.charge_notes, r.charge_notes
  assert smiles(r) in ('CNC(=[NH2+])N', 'CN=C([NH3+])N', 'C[NH+]=C(N)N', 'CNC(N)=[NH2+]'), smiles(r)
  assert r.search['calls'] == 21 and r.search['valid'] == [1], r.search
  assert r.search['disagree'] == {-1: ['C2-N2: restraint file 2, RDKit 1']}, r.search
  assert r.search['seconds'] >= 0
  r = build(get_model(pdb_from_cif('ZNM', znm_cif), cifs=(('ZNM', znm_cif),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source, r.charge_certain) == (0, 'search', False)
  assert r.search['valid'] == [0], r.search
  assert r.search['disagree'] == {-2: ['N1-O1: restraint file 2, RDKit 1']}, r.search
  assert smiles(r) == 'C[N+](=O)[O-]'
  coval = znm_cif.replace(' double ', ' coval  ').replace(' single ', ' coval  ')
  assert coval != znm_cif
  r = build(get_model(pdb_from_cif('ZNM', coval), cifs=(('ZNM', coval),)))
  assert not r.ok and r.reason == 'ambiguous total charge for ZNM (no formal charges): ' \
    '-2 +0', r.reason

def exercise_hydrogen_contract():
  '''
  The restraint file is the reference protonation. ZAC without HC21: HC21 added,
  total -1, C-C single, certain. ZAA (acetic acid) without the O-H: HO21 added, O2
  uncertain. A ZSH disulfide with the thiol H kept: the link cap replaces HS11, so
  the model's H is extra: failure, approximate fragments flagged.
  '''
  r = build(get_model(pdb_from_cif('ZAC', zac_cif, drop=('HC21',)), cifs=(('ZAC', zac_cif),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source, r.charge_certain) == (-1, 'formal charges',
    True)
  assert smiles(r) == 'CC(=O)[O-]', smiles(r)
  c = [b for b in r.mol.GetBonds() if b.GetBeginAtom().GetSymbol() == 'C' and
    b.GetEndAtom().GetSymbol() == 'C']
  assert len(c) == 1 and c[0].GetBondType() == Chem.BondType.SINGLE
  assert r.hydrogens == 'completed from the restraint file'
  assert r.h_differences == [dict(atom='C2', model=2, restraint_file=3, kind='added',
    added=['HC21'])], r.h_differences
  assert r.uncertain_atoms == []
  assert [r.mol.GetAtomWithIdx(k).GetProp('_Name') for k in r.added_h] == ['HC21']
  assert [r.rdkit_to_iseq.get(k) for k in r.added_h] == [None]
  assert 'H added from the restraint file: HC21' in r.charge_notes, r.charge_notes
  zaa = zah_cif.replace('ZAH', 'ZAA').replace(' ZAA  O2   O  O    -1 ',
    ' ZAA  O2   O  O     0 ').replace(' ZAA  C1   O1   deloc ', ' ZAA  C1   O1   double'
    ).replace(' ZAA  C1   O2   deloc ', ' ZAA  C1   O2   single')
  assert zaa.count('double') == 1 and zaa.count('-1 ') == 0
  r = build(get_model(pdb_from_cif('ZAA', zaa, drop=('HO21',)), cifs=(('ZAA', zaa),)))
  assert r.ok, r.reason
  assert (r.total_charge, r.charge_certain) == (0, True)
  assert smiles(r) == 'CC(=O)O', smiles(r)
  assert r.h_differences == [dict(atom='O2', model=0, restraint_file=1, kind='added',
    added=['HO21'])], r.h_differences
  assert r.uncertain_atoms == ['O2']
  # disulfide: two ZSH, S1-S1 bonded by an edit
  a = pdb_from_cif('ZSH', zsh_cif).split('\n')
  b = [l[:21] + 'B' + l[22:30] + '%8.3f' % (-float(l[30:38]) + 45.4686) + l[38:]
    for l in a if l.startswith('HETATM')]
  edits = zinc_edits.replace('chain Z and resseq 1 and name ZN',
    'chain B and resseq 1 and name S1').replace('2.30', '2.05')
  model = get_model('\n'.join(a[:-1] + b + ['END']), cifs=(('ZSH', zsh_cif),), edits=edits)
  rg = [g for g in model.get_hierarchy().residue_groups() if g.parent().id == 'A'][0]
  with captured() as c:
    rc = rdkit_utils.residue_rigid_components(model, rg)
  r = rc.molecule
  assert not r.ok and r.reason == 'H not in the restraint file: S1: 1 H in the model, ' \
    '0 in the restraint file', r.reason
  assert r.h_differences == [dict(atom='S1', model=1, restraint_file=0, kind='extra',
    added=[])], r.h_differences
  assert rc.approximate == 'approximate: ' + r.reason
  assert sorted([i for comp in rc.components for i in comp]) == list(range(9))
  assert c.text == '', repr(c.text)

def exercise_bond_order_agreement():
  '''
  A structure is accepted only if its bonds agree with the file's explicit orders:
  ZAC with C2-C1 'double' (the model's CH3 allows only a single bond): failure
  listing the bond, at the formal total (noted) and at each searched total.
  Resonance partners apart (ZGU's C2=N3 against the file's C2=N2, exercise_search).
  '''
  cc = zac_cif.replace(' ZAC  C2   C1   single ', ' ZAC  C2   C1   double ')
  assert cc != zac_cif
  r = build(get_model(pdb_from_cif('ZAC', cc), cifs=(('ZAC', cc),)))
  assert not r.ok and r.reason == 'no valid structure for ZAC with total charges ' \
    '-10..+10 (formal charges inconsistent): bond orders disagree with the restraint ' \
    'file at -3 (C2-C1: restraint file 2, RDKit 1); -1 (C2-C1: restraint file 2, ' \
    'RDKit 1)', r.reason
  assert 'restraint file formal charges inconsistent, total searched: bond orders ' \
    'disagree with the restraint file for ZAC at the formal total -1: C2-C1: restraint ' \
    'file 2, RDKit 1 (also in the canonical and 10 random atom orders)' in \
    r.charge_notes, r.charge_notes

def exercise_metal_fragments():
  '''
  The residue's metals are in the fragments (dative bonds from the residue's atoms,
  not cut). HEM (no H): all 43 heavy atoms, Fe with the porphyrin, as with the
  pre-B1 route (22f62b3fc6). ZZS (ZSH with its Zn in the residue, thiol H missing):
  deprotonation, S1 with the Zn (as pre-B1). OFO: from the file (oxide -2, hydroxide
  -1), one component (as pre-B1); with the oxide's charge '?' (counted 0) no
  structure, and the approximate molecule keeps the metals (dative bonds): one
  component.
  '''
  model = get_model(hem_pdb)
  atoms = model.get_hierarchy().atoms()
  rc = rdkit_utils.residue_rigid_components(model, model.get_hierarchy().only_residue_group())
  assert rc.approximate is None, rc.approximate
  part = sorted([sorted([atoms[i].name.strip() for i in c]) for c in rc.components])
  assert part == [['C1A', 'C1B', 'C1C', 'C1D', 'C2A', 'C2B', 'C2C', 'C2D', 'C3A', 'C3B',
    'C3C', 'C3D', 'C4A', 'C4B', 'C4C', 'C4D', 'CAA', 'CAD', 'CHA', 'CHB', 'CHC', 'CHD',
    'CMA', 'CMB', 'CMC', 'CMD', 'FE', 'NA', 'NB', 'NC', 'ND'], ['CAB', 'CBB'],
    ['CAC', 'CBC'], ['CBA', 'CGA', 'O1A', 'O2A'], ['CBD', 'CGD', 'O1D', 'O2D']], part
  r = rc.molecule
  assert sorted([atoms[i].name.strip() for i in r.metal_bound]) == ['NA', 'NB', 'NC', 'ND']
  fe = [a for a in r.fragment_mol.GetAtoms() if a.GetSymbol() == 'Fe']
  assert len(fe) == 1 and atoms[r.fragment_to_iseq[fe[0].GetIdx()]].name.strip() == 'FE'
  assert sorted([(b.GetBeginAtom().GetSymbol(), str(b.GetBondType()))
    for b in fe[0].GetBonds()]) == [('N', 'DATIVE')] * 4
  assert 'Fe' not in [a.GetSymbol() for a in r.mol.GetAtoms()]
  assert r.charge_certain is False
  # Zn in the residue
  zzs = zzs_cif()
  model = get_model(pdb_from_cif('ZZS', zzs, drop=('HS11',)), cifs=(('ZZS', zzs),))
  atoms = model.get_hierarchy().atoms()
  rc = rdkit_utils.residue_rigid_components(model, model.get_hierarchy().only_residue_group())
  r = rc.molecule
  assert r.ok and rc.approximate is None, r.reason
  assert r.total_charge == -1 and [d['kind'] for d in r.h_differences] == ['deprotonation']
  assert Chem.MolToSmiles(Chem.RemoveHs(r.fragment_mol)) == 'CC[S-]->[Zn]', \
    Chem.MolToSmiles(r.fragment_mol)
  part = sorted([sorted([atoms[i].name.strip() for i in c if atoms[i].element.strip() != 'H'])
    for c in rc.components])
  assert part == [['C1', 'C2'], ['S1', 'ZN1']], part
  assert sorted([i for c in rc.components for i in c]) == list(range(model.get_number_of_atoms()))
  # OFO: from the file
  model = get_model(pdb_from_cif('OFO', ofo_cif), cifs=(('OFO', ofo_cif),))
  atoms = model.get_hierarchy().atoms()
  rc = rdkit_utils.residue_rigid_components(model, model.get_hierarchy().only_residue_group())
  assert rc.approximate is None and rc.molecule.total_charge_source == 'restraint file'
  assert Chem.MolToSmiles(rc.molecule.fragment_mol) == '[H][O-]->[Fe]<-[O-2]->[Fe]', \
    Chem.MolToSmiles(rc.molecule.fragment_mol)
  assert [sorted([atoms[i].name.strip() for i in comp]) for comp in rc.components] == [
    ['FE1', 'FE2', 'HO', 'O', 'OH']], rc.components
  # the oxide's charge '?': approximate, with the metals
  q = ofo_cif.replace(' OFO  O    O  O    -2 ', ' OFO  O    O  O     ? ')
  assert q != ofo_cif
  model = get_model(pdb_from_cif('OFO', q), cifs=(('OFO', q),))
  atoms = model.get_hierarchy().atoms()
  rg = model.get_hierarchy().only_residue_group()
  with captured() as c:
    rc = rdkit_utils.residue_rigid_components(model, rg)
  assert rc.approximate == 'approximate: no valid structure for OFO with total charges ' \
    '-10..+10 (formal charges inconsistent)', rc.approximate
  assert [n for n in rc.molecule.charge_notes if n.startswith('restraint file formal '
    'charges inconsistent, total searched: DetermineBondOrders fails for OFO with the '
    'formal total -1:')], rc.molecule.charge_notes
  assert [sorted([atoms[i].name.strip() for i in comp]) for comp in rc.components] == [
    ['FE1', 'FE2', 'HO', 'O', 'OH']], rc.components
  mol, rdkit_to_iseq = rdkit_utils.approximate_residue_molecule(model, rg)
  assert sorted([atoms[i].name.strip() for i in rdkit_to_iseq.values()]) == [
    'FE1', 'FE2', 'HO', 'O', 'OH']
  bonds = sorted([(b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol(),
    str(b.GetBondType())) for b in mol.GetBonds()])
  assert bonds == [('O', 'Fe', 'DATIVE')] * 3 + [('O', 'H', 'SINGLE')], bonds
  assert c.text == '', repr(c.text)

def exercise_split_neighbour():
  '''The Gly after SEP split into A and B: SEP's C still gets one cap (one partner N).'''
  lines = []
  for l in chain_pdb.split('\n'):
    if l.startswith('ATOM') and l[22:26] == '   3':
      lines.append(l[:16] + 'A' + l[17:54] + '  0.50' + l[60:])
      lines.append(l[:16] + 'B' + l[17:30] + '%8.3f' % (float(l[30:38]) + 0.3) + l[38:54] +
        '  0.50' + l[60:])
    else:
      lines.append(l)
  model = get_model('\n'.join(lines))
  r = build(model, resseq=2)
  assert r.ok, r.reason
  atoms = model.get_hierarchy().atoms()
  assert sorted([(atoms[c['on']].name.strip(), atoms[c['partner']].name.strip())
    for c in r.caps]) == [('C', 'N'), ('N', 'C')], r.caps

def exercise_failure():
  '''
  A carbon with five bonds (ZC5): DetermineBondOrders fails at the formal total
  (noted) and at every searched total; failure with the reason, no molecule,
  nothing printed.
  '''
  model = get_model(pdb_from_cif('ZC5', zc5_cif), cifs=(('ZC5', zc5_cif),))
  with captured() as c:
    r = build(model)
  assert not r.ok and r.mol is None and r.fragment_mol is None
  assert r.reason == 'no valid structure for ZC5 with total charges -10..+10 ' \
    '(formal charges inconsistent)', r.reason
  assert [n for n in r.charge_notes if n.startswith('restraint file formal charges '
    'inconsistent, total searched: DetermineBondOrders fails for ZC5 with the formal '
    'total 0:')], r.charge_notes
  assert r.search['calls'] == 12 + 21 and r.search['valid'] == []
  assert c.text == '', repr(c.text)

def exercise_iteration_limit():
  '''
  EVB: DetermineBondOrders does not return in the input atom order (stopped
  after 10 min). With the iteration limits on residue_molecule returns: the
  molecule (total charge -8, eight sulfonates) if one of the atom orders or the
  restraint file gives it, else a failure that names the limit of the path
  taken: the one of the search if a searched total stopped (no formal charges
  in the restraint file), else the one of a formal total. The limit of a formal
  total is 10000 here, for the time: a call that stops takes 0.4 s, not 4 s.
  '''
  model = evb_model('exercise_iteration_limit')
  if model is None:
    return
  saved = rdkit_utils.bond_order_max_iterations
  rdkit_utils.bond_order_max_iterations = 10000
  try:
    r = build(model, resseq=202, limit=True)
  finally:
    rdkit_utils.bond_order_max_iterations = saved
  if r.ok:
    assert r.total_charge == -8, r.total_charge
    assert len([a for a in r.mol.GetAtoms() if a.GetAtomicNum() > 1]) == 96
  else:
    limit = rdkit_utils.bond_order_search_max_iterations \
      if r.search['at_limit'] else 10000
    assert 'reached the iteration limit (%d) for EVB' % limit in r.reason, \
      r.reason

def exercise_no_limit_by_default():
  '''
  By default DetermineBondOrders is called as before the limits: no call is given
  maxIterations, so none can stop there (no fixed limit keeps every ligand that
  is built without one). ZAC at its formal total, ZGU through the search of the
  totals, and residue_rigid_components. With limit_iterations=True every call
  is given one.
  '''
  zac = get_model(pdb_from_cif('ZAC', zac_cif), cifs=(('ZAC', zac_cif),))
  zgu = get_model(pdb_from_cif('ZGU', zgu_cif), cifs=(('ZGU', zgu_cif),))
  with stand_in(lambda n, q: None) as s:
    r = build(zac)
    assert r.ok and (r.total_charge, r.total_charge_source) == (-1, 'formal charges')
    assert smiles(r) == 'CC(=O)[O-]', smiles(r)
    assert s.calls == 1, s.calls
    r = build(zgu)
    assert r.ok and (r.total_charge, r.total_charge_source) == (1, 'search')
    assert r.search['calls'] == 21 and r.search['at_limit'] == [], r.search
    assert s.calls == 22, s.calls
    rc = rdkit_utils.residue_rigid_components(zac,
      zac.get_hierarchy().only_residue_group())
    assert rc.approximate is None and rc.molecule.ok and s.calls == 23
  assert s.limits == [None] * 23, s.limits
  assert not [k for k in s.keywords if 'maxIterations' in k], s.keywords
  with stand_in(lambda n, q: None) as s:
    build(zac, limit=True)
    build(zgu, limit=True)
    rdkit_utils.residue_rigid_components(zac,
      zac.get_hierarchy().only_residue_group(), limit_iterations=True)
  first = rdkit_utils.bond_order_max_iterations
  second = rdkit_utils.bond_order_search_max_iterations
  assert s.limits == [first] + [second] * 21 + [first], s.limits

def exercise_limit_values():
  '''
  The two values keep ligands that are built without a limit. Formal total:
  GeoStd's OXK (ideal coordinates) is built at -5; at 10000 it is refused
  (skipped without the file). Search of the totals: NDP and ONM need 524289
  iterations to rule out a total; a stand-in that finishes a total only when
  given that many, on ZGU.
  '''
  s = stand_in(None)
  s.stop = lambda n, q: s.limits[-1] is None or s.limits[-1] < 524289
  model = get_model(pdb_from_cif('ZGU', zgu_cif), cifs=(('ZGU', zgu_cif),))
  with s:
    r = build(model, limit=True)
  assert r.ok and (r.total_charge, r.total_charge_source) == (1, 'search'), r.reason
  assert s.calls == 21, s.calls
  from mmtbx.monomer_library import server
  path = server.server().geostd_path
  if path is not None:
    path = os.path.join(path, 'o', 'data_OXK.cif')
  if path is None or not os.path.isfile(path):
    print('Skipping the OXK part of exercise_limit_values: no GeoStd file for OXK')
    return
  with open(path) as f:
    model = get_model(pdb_from_cif('OXK', f.read()))
  r = build(model, limit=True)
  assert r.ok, r.reason
  assert (r.total_charge, r.total_charge_source) == (-5, 'formal charges'), \
    (r.total_charge, r.total_charge_source)

def exercise_limit_mixed_orders():
  '''
  A call that stops at the iteration limit decides nothing. ZAC at its formal
  total: eleven atom orders stop at the limit, one fails with another error. No
  molecule, the totals are not searched, the reason counts the orders, and
  the other causes when there are two.
  '''
  model = get_model(pdb_from_cif('ZAC', zac_cif), cifs=(('ZAC', zac_cif),))
  with stand_in(lambda n, q: ValueError(charge_text) if n == 2 else n <= 12) as s:
    r = build(model, limit=True)
  assert not r.ok and r.mol is None and r.fragment_mol is None
  assert r.total_charge is None and s.calls == 12 and r.search['calls'] == 12, r.search
  assert r.reason == 'DetermineBondOrders reached the iteration limit (%d) for ZAC ' \
    'at the formal total -1 in 11 of 12 atom orders; in the other 1: %s' % (
    rdkit_utils.bond_order_max_iterations, charge_text), r.reason
  assert 'inconsistent' not in r.reason + ' '.join(r.charge_notes), r.charge_notes
  # two other causes: counted by cause, the most frequent first
  with stand_in(lambda n, q: ValueError(charge_text) if n in (2, 3) else
      (ValueError('another cause') if n == 4 else n <= 12)) as s:
    r = build(model, limit=True)
  assert not r.ok and s.calls == 12, r.reason
  assert r.reason.endswith(' in 9 of 12 atom orders; in the other 3: 2: %s; '
    '1: another cause' % charge_text), r.reason

def exercise_limit_second_pass():
  '''
  ZSO with 'coval' bonds (the file's molecule is not taken): no order gives the
  formal total -3, none stops; without the charge on C3, at -2, eleven stop and
  one fails otherwise. No molecule, no search, both totals in the reason.
  '''
  coval = zso_cif.replace(' single ', ' coval  ')
  assert coval != zso_cif
  model = get_model(pdb_from_cif('ZSO', coval), cifs=(('ZSO', coval),))
  with stand_in(lambda n, q: ValueError(charge_text) if n <= 12 or n == 14
      else n <= 24) as s:
    r = build(model, limit=True)
  assert not r.ok and r.mol is None and s.calls == 24 and r.search['calls'] == 24
  assert r.reason == 'DetermineBondOrders reached the iteration limit (%d) for ZSO ' \
    'at the total -2 (the formal total -3 without the charge on a carbon with four ' \
    'bonds) in 11 of 12 atom orders; in the other 1: %s' % (
    rdkit_utils.bond_order_max_iterations, charge_text), r.reason
  assert 'inconsistent' not in r.reason + ' '.join(r.charge_notes), r.charge_notes

def exercise_limit_before_carbon_charge():
  '''
  The DetermineBondOrders calls without the charge on a carbon with four bonds
  run only if no order of the formal total stopped at the limit. ZSO with
  'coval' bonds (exercise_limit_second_pass: the file's molecule is not taken):
  one order stops at -3, the others fail otherwise. No molecule, the reason
  names the limit, the charge on C3 is not ignored, 12 calls. The same with all
  twelve stopped.
  '''
  head = 'DetermineBondOrders reached the iteration limit (%d) for ZSO at the ' \
    'formal total -3 in ' % rdkit_utils.bond_order_max_iterations
  coval = zso_cif.replace(' single ', ' coval  ')
  model = get_model(pdb_from_cif('ZSO', coval), cifs=(('ZSO', coval),))
  with stand_in(lambda n, q: n == 1) as s:
    r = build(model, limit=True)
  assert not r.ok and r.mol is None and r.fragment_mol is None, r.charge_notes
  assert r.total_charge is None and r.charge_certain is None
  assert r.reason.startswith(head + '1 of 12 atom orders; in the other 11: '), r.reason
  assert not [n for n in r.charge_notes if 'ignored' in n or 'inconsistent' in n], \
    r.charge_notes
  assert s.calls == 12 and r.search['calls'] == 12, r.search
  with stand_in(lambda n, q: True) as s:
    r = build(model, limit=True)
  assert not r.ok and r.mol is None and s.calls == 12 and r.search['calls'] == 12
  assert r.reason == head + 'all 12 atom orders', r.reason

def exercise_limit_search():
  '''
  The search of the totals ends at the first total that stops at its limit
  (search['at_limit']): the total charge is then not decided, whatever the later
  totals give, and none is taken; the valid totals found before it are in the
  reason. ZGU (+1 valid): a stop at -10, the first call, and at +10, the last.
  ZNM with 'coval' bonds (-2 and 0 valid): a stop at 0, after one valid total,
  and at +1, after both.
  '''
  head = 'DetermineBondOrders reached the iteration limit (%d) for ' % \
    rdkit_utils.bond_order_search_max_iterations
  end = ' (no formal charges), where the search of -10..+10 ends: the total ' \
    'charge is not decided'
  model = get_model(pdb_from_cif('ZGU', zgu_cif), cifs=(('ZGU', zgu_cif),))
  for q_stop, calls, valid, before in ((-10, 1, [], ''),
      (10, 21, [1], '; valid before it: +1')):
    with stand_in(lambda n, q: q == q_stop) as s:
      r = build(model, limit=True)
    assert not r.ok and r.mol is None and r.total_charge is None, r.total_charge
    assert r.fragment_mol is None and r.total_charge_source is None
    assert s.calls == calls and r.search['calls'] == calls, r.search
    assert r.search['valid'] == valid, r.search
    assert r.search['at_limit'] == [q_stop], r.search
    assert r.reason == head + 'ZGU at the total charge %+d' % q_stop + end + \
      before, r.reason
  # without a stop: at_limit is empty and the total is taken
  r = build(model, limit=True)
  assert r.ok and r.total_charge == 1 and r.search['at_limit'] == [], r.search
  assert r.search['calls'] == 21, r.search
  coval = znm_cif.replace(' double ', ' coval  ').replace(' single ', ' coval  ')
  model = get_model(pdb_from_cif('ZNM', coval), cifs=(('ZNM', coval),))
  for q_stop, calls, valid, before in ((0, 11, [-2], '-2'), (1, 12, [-2, 0], '-2 +0')):
    with stand_in(lambda n, q: q == q_stop) as s:
      r = build(model, limit=True)
    assert not r.ok and r.mol is None and r.total_charge is None, r.total_charge
    assert r.fragment_mol is None and r.total_charge_source is None
    assert s.calls == calls and r.search['calls'] == calls, r.search
    assert r.search['valid'] == valid, r.search
    assert r.search['at_limit'] == [q_stop], r.search
    assert r.reason == head + 'ZNM at the total charge %+d' % q_stop + end + \
      '; valid before it: ' + before, r.reason

def exercise_limit_of_search():
  '''
  Two limits. At a formal total a call that stops costs one atom order
  (bond_order_max_iterations); in the search every total has to finish
  (bond_order_search_max_iterations, higher). ZAC with its formal total failing
  in the 12 orders, none stopped: 12 calls with the first, 21 with the second.
  '''
  first = rdkit_utils.bond_order_max_iterations
  second = rdkit_utils.bond_order_search_max_iterations
  assert second > first, (first, second)
  model = get_model(pdb_from_cif('ZAC', zac_cif), cifs=(('ZAC', zac_cif),))
  with stand_in(lambda n, q: ValueError(charge_text) if n <= 12 else None) as s:
    r = build(model, limit=True)
  assert r.ok and (r.total_charge, r.total_charge_source) == (-1, 'search'), r.reason
  assert s.limits == [first] * 12 + [second] * 21, s.limits

def exercise_built_after_stopped_order():
  '''
  A stopped atom order decides nothing, so the next order is tried and its
  molecule is taken. ZAC: the input order stops at the limit, the canonical
  order builds: ok, -1, noted. Every DetermineBondOrders call is given the limit.
  '''
  limit = rdkit_utils.bond_order_max_iterations
  model = get_model(pdb_from_cif('ZAC', zac_cif), cifs=(('ZAC', zac_cif),))
  with stand_in(lambda n, q: n == 1) as s:
    r = build(model, limit=True)
    assert r.ok and r.mol is not None, r.reason
    assert (r.total_charge, r.total_charge_source, r.charge_certain) == (-1,
      'formal charges', True), (r.total_charge, r.total_charge_source)
    assert r.search['order'] == 'canonical' and r.search['calls'] == 2, r.search
    assert r.charge_notes == ['DetermineBondOrders succeeded in the canonical atom '
      'order'], r.charge_notes
    assert smiles(r) == 'CC(=O)[O-]', smiles(r)
    assert s.calls == 2 and s.limits == [limit, limit], s.limits
    r = build(model, limit=True)
    assert r.ok and r.search['order'] == 'input' and s.limits == [limit] * 3, s.limits

def exercise_limit_file_bonds():
  '''
  The file's own bonds need no DetermineBondOrders call, so a stop does not keep
  them from being taken. ZSO (exercise_carbon_charge): every order of the formal
  total -3 stops; the file's molecule without the charge on C3, -2, certain,
  noted; no call for that pass. With one bond 'coval' there is no molecule from
  the file: failure, the reason names the limit.
  '''
  model = get_model(pdb_from_cif('ZSO', zso_cif), cifs=(('ZSO', zso_cif),))
  with stand_in(lambda n, q: True) as s:
    r = build(model, limit=True)
  assert r.ok and r.mol is not None, r.reason
  assert (r.total_charge, r.total_charge_source, r.charge_certain) == (
    -2, 'restraint file', True), (r.total_charge, r.total_charge_source)
  assert r.charge_notes == ['formal charge ignored on C3 (-1) (a carbon with four '
    'bonds): total -2, not -3'], r.charge_notes
  assert smiles(r) == 'C[S+](C)CCOS([O-])([O-])[O-]', smiles(r)
  assert s.calls == 12 and r.search['calls'] == 12, r.search
  one = zso_cif.replace(' ZSO  C3   C4   single ', ' ZSO  C3   C4   coval  ')
  assert one != zso_cif
  model = get_model(pdb_from_cif('ZSO', one), cifs=(('ZSO', one),))
  with stand_in(lambda n, q: True) as s:
    r = build(model, limit=True)
  assert not r.ok and r.mol is None and r.total_charge is None, r.charge_notes
  assert r.reason == 'DetermineBondOrders reached the iteration limit (%d) for ZSO ' \
    'at the formal total -3 in all 12 atom orders' % \
    rdkit_utils.bond_order_max_iterations, r.reason
  assert not [n for n in r.charge_notes if 'ignored' in n], r.charge_notes
  assert s.calls == 12 and r.search['calls'] == 12, r.search

def exercise_limit_message():
  '''
  RDKit's own error at the limit, without library data: the limit at 1, so that
  every call reaches it. ZAC (formal charges): all 12 atom orders, the totals are
  not searched and the file's charges are not called inconsistent;
  residue_rigid_components then gives approximate components with that reason.
  ZGU (no formal charges): the first total. Fails if RDKit words its error at
  the limit differently.
  '''
  saved = (rdkit_utils.bond_order_max_iterations,
    rdkit_utils.bond_order_search_max_iterations)
  rdkit_utils.bond_order_max_iterations = 1
  rdkit_utils.bond_order_search_max_iterations = 1
  try:
    zac = get_model(pdb_from_cif('ZAC', zac_cif), cifs=(('ZAC', zac_cif),))
    r = build(zac, limit=True)
    assert not r.ok and r.mol is None and r.search['calls'] == 12, r.search
    reason = 'DetermineBondOrders reached the iteration limit (1) for ZAC ' \
      'at the formal total -1 in all 12 atom orders'
    assert r.reason == reason, r.reason
    assert r.fragment_mol is None and r.total_charge is None, r.total_charge
    assert 'inconsistent' not in r.reason + ' '.join(r.charge_notes), r.charge_notes
    assert r.search['valid'] == [] and r.search['at_limit'] == [], r.search
    rc = rdkit_utils.residue_rigid_components(zac,
      zac.get_hierarchy().only_residue_group(), limit_iterations=True)
    assert rc.approximate == 'approximate: ' + reason, rc.approximate
    assert len(rc.components) > 0
    assert sum([c.size() for c in rc.components]) > 0
    # by default the limit is not used: the same residue is built
    rc = rdkit_utils.residue_rigid_components(zac,
      zac.get_hierarchy().only_residue_group())
    assert rc.approximate is None and rc.molecule.ok, rc.approximate
    r = build(get_model(pdb_from_cif('ZGU', zgu_cif), cifs=(('ZGU', zgu_cif),)), limit=True)
    assert not r.ok and r.mol is None and r.search['calls'] == 1, r.search
    assert r.reason == 'DetermineBondOrders reached the iteration limit (1) for ZGU ' \
      'at the total charge -10 (no formal charges), where the search of -10..+10 ' \
      'ends: the total charge is not decided', r.reason
  finally:
    rdkit_utils.bond_order_max_iterations, \
      rdkit_utils.bond_order_search_max_iterations = saved

def exercise_rigid_components():
  '''
  residue_rigid_components: fragments from the builder's fragment_mol (ZTP: the
  phosphates split off; added H have no i_seq), and approximate fragments with the
  reason when the builder fails (ZC5), also written below the PNG.
  '''
  model = get_model(pdb_from_cif('ZTP', ztp_cif), cifs=(('ZTP', ztp_cif),))
  rg = model.get_hierarchy().only_residue_group()
  rc = rdkit_utils.residue_rigid_components(model, rg)
  assert rc.approximate is None and rc.molecule.ok
  n = sum([c.size() for c in rc.components])
  assert n == model.get_number_of_atoms(), (n, model.get_number_of_atoms())
  assert len(rc.components) > 1
  assert rdkit_utils.get_cctbx_isel_for_rigid_components(model, rg)[0].size() == \
    rc.components[0].size()
  # without H: added H are in the molecule but not in the components (ZTP is cut)
  b = iotbx.cif.reader(input_string=ztp_cif).model()['comp_ZTP']
  hs = [n for n, e in zip(b['_chem_comp_atom.atom_id'], b['_chem_comp_atom.type_symbol'])
    if e == 'H']
  model = get_model(pdb_from_cif('ZTP', ztp_cif, drop=hs), cifs=(('ZTP', ztp_cif),))
  rc = rdkit_utils.residue_rigid_components(model, model.get_hierarchy().only_residue_group())
  assert len(rc.molecule.added_h) == 3 and len(rc.components) > 1
  assert sorted([i for c in rc.components for i in c]) == list(range(model.get_number_of_atoms()))
  # failure: approximate fragments, the reason kept
  model = get_model(pdb_from_cif('ZC5', zc5_cif), cifs=(('ZC5', zc5_cif),))
  rg = model.get_hierarchy().only_residue_group()
  with captured() as c:
    rc = rdkit_utils.residue_rigid_components(model, rg)
  assert rc.approximate == 'approximate: no valid structure for ZC5 with total charges ' \
    '-10..+10 (formal charges inconsistent)', rc.approximate
  assert sorted([i for comp in rc.components for i in comp]) == list(range(6))
  assert c.text == '', repr(c.text)
  png = tempfile.NamedTemporaryFile(suffix='.png', delete=False)
  png.close()
  try:
    model = get_model(pdb_from_cif('ZTP', ztp_cif), cifs=(('ZTP', ztp_cif),))
    rc = rdkit_utils.residue_rigid_components(model, model.get_hierarchy().only_residue_group())
    from PIL import Image
    rdkit_utils.draw_colored_fragments(rc.mol, rc.frags, png.name)
    with Image.open(png.name) as im:
      h_plain = im.size[1]
    rdkit_utils.draw_colored_fragments(rc.mol, rc.frags, png.name,
      note='approximate: a reason written below the figure')
    with Image.open(png.name) as im:
      assert im.size[1] > h_plain
  finally:
    os.unlink(png.name)

def run():
  exercise_carboxylate()
  exercise_zwitterion()
  exercise_triphosphate()
  exercise_partial_charges()
  exercise_chain_residue()
  exercise_covalent_link()
  exercise_metal()
  exercise_no_h()
  exercise_missing_heavy_atoms()
  exercise_split_oxygen()
  exercise_formal_total()
  exercise_carbon_charge()
  exercise_file_first()
  exercise_peptide_ends()
  exercise_search()
  exercise_hydrogen_contract()
  exercise_bond_order_agreement()
  exercise_metal_fragments()
  exercise_split_neighbour()
  exercise_failure()
  exercise_iteration_limit()
  exercise_no_limit_by_default()
  exercise_limit_values()
  exercise_limit_mixed_orders()
  exercise_limit_second_pass()
  exercise_limit_before_carbon_charge()
  exercise_limit_search()
  exercise_limit_of_search()
  exercise_built_after_stopped_order()
  exercise_limit_file_bonds()
  exercise_limit_message()
  exercise_rigid_components()
  print('OK')

if __name__ == '__main__':
  run()
