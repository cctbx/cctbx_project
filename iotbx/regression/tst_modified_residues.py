from iotbx import pdb

#The test data, a trimmed version of PDB ID 4WB3, lists one chain with chain.id=D,
#with _entity_poly.type=="polydeoxyribonucleotide/polyribonucleotide hybrid".
#is_na() should report True for this chain.


lines="""
data_default
loop_
_entity.id
_entity.type
_entity.src_method
_entity.pdbx_description
_entity.formula_weight
_entity.pdbx_number_of_molecules
_entity.pdbx_ec
_entity.pdbx_mutation
_entity.pdbx_fragment
_entity.details
2 polymer     syn 'mixed L-RNA/L-DNA aptamer NOX-D20 (40-MER)' 12956.734 2   ? ? ? ?
#
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.nstd_linkage
_entity_poly.nstd_monomer
_entity_poly.pdbx_seq_one_letter_code
_entity_poly.pdbx_seq_one_letter_code_can
_entity_poly.pdbx_strand_id
_entity_poly.pdbx_target_identifier
2 'polydeoxyribonucleotide/polyribonucleotide hybrid' no yes
;(0G)(0C)(0G)(0A)(0U)(0G)
;
GCGXUG                                      D   ?
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
_entity_poly_seq.hetero
2 1  0G  n
2 2  0C  n
2 3  0G  n
2 4  0A  n
2 5  0U  n
2 6  0G  n

loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.ndb_seq_num
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.auth_seq_num
_pdbx_poly_seq_scheme.pdb_mon_id
_pdbx_poly_seq_scheme.auth_mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
_pdbx_poly_seq_scheme.pdb_ins_code
_pdbx_poly_seq_scheme.hetero
D 2 1  0G  1  1   1   0G  0G  D . n
D 2 2  0C  2  2   2   0C  0C  D . n
D 2 3  0G  3  3   3   0G  0G  D . n
D 2 4  0A  4  4   4   0A  0A  D . n
D 2 5  0U  5  5   5   0U  0U  D . n
D 2 6  0G  6  6   6   0G  0G  D . n
loop_
_struct_asym.id
_struct_asym.pdbx_blank_PDB_chainid_flag
_struct_asym.pdbx_modified
_struct_asym.entity_id
_struct_asym.details
D N N 2 ?
#
loop_
_atom_type.symbol
C
CA
MG
N
O
P
S
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
HETATM 1671 O  "O5'" . 0G  D 2 1  ? -12.495 32.500  13.233  1.00 44.21  ? 1   0G  D "O5'" 1
HETATM 1672 C  "C5'" . 0G  D 2 1  ? -11.260 33.192  13.149  1.00 39.77  ? 1   0G  D "C5'" 1
HETATM 1673 C  "C4'" . 0G  D 2 1  ? -11.178 34.046  11.907  1.00 38.03  ? 1   0G  D "C4'" 1
HETATM 1674 O  "O4'" . 0G  D 2 1  ? -12.216 35.059  11.905  1.00 35.34  ? 1   0G  D "O4'" 1
HETATM 1675 C  "C3'" . 0G  D 2 1  ? -11.313 33.324  10.567  1.00 34.29  ? 1   0G  D "C3'" 1
HETATM 1676 O  "O3'" . 0G  D 2 1  ? -10.089 32.834  10.071  1.00 35.64  ? 1   0G  D "O3'" 1
HETATM 1677 C  "C2'" . 0G  D 2 1  ? -11.993 34.345  9.661   1.00 34.34  ? 1   0G  D "C2'" 1
HETATM 1678 O  "O2'" . 0G  D 2 1  ? -11.045 35.264  9.130   1.00 35.05  ? 1   0G  D "O2'" 1
HETATM 1679 C  "C1'" . 0G  D 2 1  ? -12.854 35.107  10.653  1.00 33.43  ? 1   0G  D "C1'" 1
HETATM 1680 N  N9    . 0G  D 2 1  ? -14.208 34.534  10.767  1.00 36.50  ? 1   0G  D N9    1
HETATM 1681 C  C8    . 0G  D 2 1  ? -14.746 33.914  11.837  1.00 37.17  ? 1   0G  D C8    1
HETATM 1682 N  N7    . 0G  D 2 1  ? -16.025 33.525  11.581  1.00 35.70  ? 1   0G  D N7    1
HETATM 1683 C  C6    . 0G  D 2 1  ? -17.504 33.816  9.428   1.00 29.52  ? 1   0G  D C6    1
HETATM 1684 O  O6    . 0G  D 2 1  ? -18.559 33.279  9.820   1.00 31.47  ? 1   0G  D O6    1
HETATM 1685 C  C5    . 0G  D 2 1  ? -16.325 33.905  10.323  1.00 32.44  ? 1   0G  D C5    1
HETATM 1686 N  N1    . 0G  D 2 1  ? -17.408 34.338  8.197   1.00 30.07  ? 1   0G  D N1    1
HETATM 1687 C  C2    . 0G  D 2 1  ? -16.281 34.947  7.775   1.00 30.40  ? 1   0G  D C2    1
HETATM 1688 N  N2    . 0G  D 2 1  ? -16.241 35.460  6.527   1.00 29.98  ? 1   0G  D N2    1
HETATM 1689 N  N3    . 0G  D 2 1  ? -15.165 35.059  8.539   1.00 31.47  ? 1   0G  D N3    1
HETATM 1690 C  C4    . 0G  D 2 1  ? -15.126 34.568  9.796   1.00 32.91  ? 1   0G  D C4    1
HETATM 1691 P  P     . 0C  D 2 2  ? -10.064 31.470  9.221   1.00 36.13  ? 2   0C  D P     1
HETATM 1692 O  OP1   . 0C  D 2 2  ? -8.602  31.193  9.008   1.00 36.62  ? 2   0C  D OP1   1
HETATM 1693 O  OP2   . 0C  D 2 2  ? -10.978 30.470  9.881   1.00 38.31  ? 2   0C  D OP2   1
HETATM 1694 O  "O5'" . 0C  D 2 2  ? -10.732 31.868  7.841   1.00 35.37  ? 2   0C  D "O5'" 1
HETATM 1695 C  "C5'" . 0C  D 2 2  ? -10.089 32.790  6.980   1.00 32.71  ? 2   0C  D "C5'" 1
HETATM 1696 C  "C4'" . 0C  D 2 2  ? -10.901 33.039  5.740   1.00 29.67  ? 2   0C  D "C4'" 1
HETATM 1697 O  "O4'" . 0C  D 2 2  ? -12.130 33.750  6.052   1.00 33.96  ? 2   0C  D "O4'" 1
HETATM 1698 C  "C3'" . 0C  D 2 2  ? -11.353 31.804  4.976   1.00 29.91  ? 2   0C  D "C3'" 1
HETATM 1699 O  "O3'" . 0C  D 2 2  ? -10.365 31.254  4.132   1.00 31.68  ? 2   0C  D "O3'" 1
HETATM 1700 C  "C2'" . 0C  D 2 2  ? -12.607 32.275  4.261   1.00 28.72  ? 2   0C  D "C2'" 1
HETATM 1701 O  "O2'" . 0C  D 2 2  ? -12.258 33.048  3.125   1.00 29.70  ? 2   0C  D "O2'" 1
HETATM 1702 C  "C1'" . 0C  D 2 2  ? -13.199 33.224  5.294   1.00 34.16  ? 2   0C  D "C1'" 1
HETATM 1703 N  N1    . 0C  D 2 2  ? -14.171 32.533  6.177   1.00 24.84  ? 2   0C  D N1    1
HETATM 1704 C  C2    . 0C  D 2 2  ? -15.447 32.268  5.645   1.00 29.24  ? 2   0C  D C2    1
HETATM 1705 O  O2    . 0C  D 2 2  ? -15.715 32.607  4.467   1.00 29.80  ? 2   0C  D O2    1
HETATM 1706 N  N3    . 0C  D 2 2  ? -16.383 31.652  6.387   1.00 23.78  ? 2   0C  D N3    1
HETATM 1707 C  C4    . 0C  D 2 2  ? -16.106 31.265  7.645   1.00 26.26  ? 2   0C  D C4    1
HETATM 1708 N  N4    . 0C  D 2 2  ? -17.065 30.640  8.359   1.00 26.08  ? 2   0C  D N4    1
HETATM 1709 C  C5    . 0C  D 2 2  ? -14.847 31.505  8.192   1.00 25.63  ? 2   0C  D C5    1
HETATM 1710 C  C6    . 0C  D 2 2  ? -13.878 32.148  7.424   1.00 30.53  ? 2   0C  D C6    1
HETATM 1711 P  P     . 0G  D 2 3  ? -10.247 29.651  3.991   1.00 32.01  ? 3   0G  D P     1
HETATM 1712 O  OP1   . 0G  D 2 3  ? -9.049  29.424  3.109   1.00 34.45  ? 3   0G  D OP1   1
HETATM 1713 O  OP2   . 0G  D 2 3  ? -10.348 29.014  5.356   1.00 30.08  ? 3   0G  D OP2   1
HETATM 1714 O  "O5'" . 0G  D 2 3  ? -11.547 29.252  3.170   1.00 27.22  ? 3   0G  D "O5'" 1
HETATM 1715 C  "C5'" . 0G  D 2 3  ? -11.755 29.816  1.890   1.00 27.63  ? 3   0G  D "C5'" 1
HETATM 1716 C  "C4'" . 0G  D 2 3  ? -13.121 29.509  1.344   1.00 24.11  ? 3   0G  D "C4'" 1
HETATM 1717 O  "O4'" . 0G  D 2 3  ? -14.164 30.257  2.015   1.00 26.70  ? 3   0G  D "O4'" 1
HETATM 1718 C  "C3'" . 0G  D 2 3  ? -13.593 28.071  1.425   1.00 23.41  ? 3   0G  D "C3'" 1
HETATM 1719 O  "O3'" . 0G  D 2 3  ? -12.963 27.223  0.508   1.00 25.33  ? 3   0G  D "O3'" 1
HETATM 1720 C  "C2'" . 0G  D 2 3  ? -15.090 28.211  1.249   1.00 19.77  ? 3   0G  D "C2'" 1
HETATM 1721 O  "O2'" . 0G  D 2 3  ? -15.403 28.467  -0.108  1.00 25.53  ? 3   0G  D "O2'" 1
HETATM 1722 C  "C1'" . 0G  D 2 3  ? -15.351 29.497  2.036   1.00 22.67  ? 3   0G  D "C1'" 1
HETATM 1723 N  N9    . 0G  D 2 3  ? -15.681 29.143  3.416   1.00 21.28  ? 3   0G  D N9    1
HETATM 1724 C  C8    . 0G  D 2 3  ? -14.872 29.033  4.490   1.00 22.69  ? 3   0G  D C8    1
HETATM 1725 N  N7    . 0G  D 2 3  ? -15.582 28.597  5.564   1.00 22.95  ? 3   0G  D N7    1
HETATM 1726 C  C6    . 0G  D 2 3  ? -18.139 27.945  5.761   1.00 26.23  ? 3   0G  D C6    1
HETATM 1727 O  O6    . 0G  D 2 3  ? -18.209 27.629  6.966   1.00 25.08  ? 3   0G  D O6    1
HETATM 1728 C  C5    . 0G  D 2 3  ? -16.859 28.398  5.164   1.00 24.09  ? 3   0G  D C5    1
HETATM 1729 N  N1    . 0G  D 2 3  ? -19.226 27.899  4.960   1.00 28.10  ? 3   0G  D N1    1
HETATM 1730 C  C2    . 0G  D 2 3  ? -19.184 28.226  3.650   1.00 24.39  ? 3   0G  D C2    1
HETATM 1731 N  N2    . 0G  D 2 3  ? -20.309 28.157  2.887   1.00 24.11  ? 3   0G  D N2    1
HETATM 1732 N  N3    . 0G  D 2 3  ? -18.048 28.641  3.053   1.00 23.98  ? 3   0G  D N3    1
HETATM 1733 C  C4    . 0G  D 2 3  ? -16.898 28.745  3.742   1.00 20.91  ? 3   0G  D C4    1
HETATM 1734 P  P     . 0A  D 2 4  ? -12.572 25.716  0.909   1.00 21.33  ? 4   0A  D P     1
HETATM 1735 N  N1    . 0A  D 2 4  ? -8.560  28.626  -6.190  1.00 23.06  ? 4   0A  D N1    1
HETATM 1736 C  C2    . 0A  D 2 4  ? -9.382  27.671  -6.686  1.00 20.69  ? 4   0A  D C2    1
HETATM 1737 N  N3    . 0A  D 2 4  ? -10.307 27.013  -5.957  1.00 22.36  ? 4   0A  D N3    1
HETATM 1738 C  C4    . 0A  D 2 4  ? -10.452 27.315  -4.637  1.00 20.75  ? 4   0A  D C4    1
HETATM 1739 C  C5    . 0A  D 2 4  ? -9.585  28.327  -4.015  1.00 24.83  ? 4   0A  D C5    1
HETATM 1740 C  C6    . 0A  D 2 4  ? -8.600  29.005  -4.883  1.00 26.07  ? 4   0A  D C6    1
HETATM 1741 N  N6    . 0A  D 2 4  ? -7.778  29.958  -4.375  1.00 24.33  ? 4   0A  D N6    1
HETATM 1742 N  N7    . 0A  D 2 4  ? -9.935  28.406  -2.714  1.00 24.83  ? 4   0A  D N7    1
HETATM 1743 C  C8    . 0A  D 2 4  ? -10.925 27.517  -2.512  1.00 22.46  ? 4   0A  D C8    1
HETATM 1744 N  N9    . 0A  D 2 4  ? -11.219 26.867  -3.655  1.00 22.04  ? 4   0A  D N9    1
HETATM 1745 C  "C1'" . 0A  D 2 4  ? -12.263 25.858  -3.777  1.00 20.13  ? 4   0A  D "C1'" 1
HETATM 1746 C  "C2'" . 0A  D 2 4  ? -13.546 26.257  -3.059  1.00 21.99  ? 4   0A  D "C2'" 1
HETATM 1747 O  "O2'" . 0A  D 2 4  ? -14.359 27.120  -3.823  1.00 19.98  ? 4   0A  D "O2'" 1
HETATM 1748 C  "C3'" . 0A  D 2 4  ? -14.152 24.900  -2.723  1.00 19.43  ? 4   0A  D "C3'" 1
HETATM 1749 O  "O3'" . 0A  D 2 4  ? -14.829 24.417  -3.872  1.00 16.37  ? 4   0A  D "O3'" 1
HETATM 1750 C  "C4'" . 0A  D 2 4  ? -12.926 24.021  -2.475  1.00 19.71  ? 4   0A  D "C4'" 1
HETATM 1751 O  "O4'" . 0A  D 2 4  ? -11.821 24.663  -3.165  1.00 20.22  ? 4   0A  D "O4'" 1
HETATM 1752 C  "C5'" . 0A  D 2 4  ? -12.562 23.881  -1.015  1.00 18.99  ? 4   0A  D "C5'" 1
HETATM 1753 O  "O5'" . 0A  D 2 4  ? -12.115 25.136  -0.506  1.00 21.77  ? 4   0A  D "O5'" 1
HETATM 1754 O  OP1   . 0A  D 2 4  ? -13.808 25.009  1.409   1.00 24.22  ? 4   0A  D OP1   1
HETATM 1755 O  OP2   . 0A  D 2 4  ? -11.342 25.744  1.748   1.00 24.91  ? 4   0A  D OP2   1
HETATM 1756 P  P     . 0U  D 2 5  ? -16.053 23.401  -3.692  1.00 18.01  ? 5   0U  D P     1
HETATM 1757 O  OP1   . 0U  D 2 5  ? -16.363 22.867  -5.064  1.00 14.96  ? 5   0U  D OP1   1
HETATM 1758 O  OP2   . 0U  D 2 5  ? -15.751 22.476  -2.531  1.00 17.19  ? 5   0U  D OP2   1
HETATM 1759 O  "O5'" . 0U  D 2 5  ? -17.246 24.331  -3.229  1.00 19.75  ? 5   0U  D "O5'" 1
HETATM 1760 C  "C5'" . 0U  D 2 5  ? -17.782 25.309  -4.098  1.00 19.58  ? 5   0U  D "C5'" 1
HETATM 1761 C  "C4'" . 0U  D 2 5  ? -19.165 25.678  -3.654  1.00 19.06  ? 5   0U  D "C4'" 1
HETATM 1762 O  "O4'" . 0U  D 2 5  ? -19.104 26.522  -2.476  1.00 21.37  ? 5   0U  D "O4'" 1
HETATM 1763 C  "C3'" . 0U  D 2 5  ? -20.060 24.504  -3.268  1.00 17.60  ? 5   0U  D "C3'" 1
HETATM 1764 O  "O3'" . 0U  D 2 5  ? -20.751 23.943  -4.363  1.00 17.03  ? 5   0U  D "O3'" 1
HETATM 1765 C  "C2'" . 0U  D 2 5  ? -20.939 25.046  -2.138  1.00 18.44  ? 5   0U  D "C2'" 1
HETATM 1766 O  "O2'" . 0U  D 2 5  ? -22.063 25.760  -2.651  1.00 19.38  ? 5   0U  D "O2'" 1
HETATM 1767 C  "C1'" . 0U  D 2 5  ? -20.025 26.083  -1.506  1.00 18.46  ? 5   0U  D "C1'" 1
HETATM 1768 N  N1    . 0U  D 2 5  ? -19.297 25.632  -0.295  1.00 18.72  ? 5   0U  D N1    1
HETATM 1769 C  C2    . 0U  D 2 5  ? -20.031 25.393  0.880   1.00 19.96  ? 5   0U  D C2    1
HETATM 1770 O  O2    . 0U  D 2 5  ? -21.279 25.461  0.841   1.00 20.50  ? 5   0U  D O2    1
HETATM 1771 N  N3    . 0U  D 2 5  ? -19.401 25.070  2.016   1.00 19.31  ? 5   0U  D N3    1
HETATM 1772 C  C4    . 0U  D 2 5  ? -18.067 24.989  2.066   1.00 18.40  ? 5   0U  D C4    1
HETATM 1773 O  O4    . 0U  D 2 5  ? -17.523 24.708  3.160   1.00 21.72  ? 5   0U  D O4    1
HETATM 1774 C  C5    . 0U  D 2 5  ? -17.302 25.256  0.932   1.00 16.91  ? 5   0U  D C5    1
HETATM 1775 C  C6    . 0U  D 2 5  ? -17.954 25.582  -0.259  1.00 15.85  ? 5   0U  D C6    1
HETATM 1776 P  P     . 0G  D 2 6  ? -20.523 22.387  -4.695  1.00 16.75  ? 6   0G  D P     1
HETATM 1777 O  OP1   . 0G  D 2 6  ? -21.194 22.106  -6.013  1.00 15.17  ? 6   0G  D OP1   1
HETATM 1778 O  OP2   . 0G  D 2 6  ? -19.088 22.015  -4.460  1.00 14.96  ? 6   0G  D OP2   1
HETATM 1779 O  "O5'" . 0G  D 2 6  ? -21.425 21.697  -3.580  1.00 15.50  ? 6   0G  D "O5'" 1
HETATM 1780 C  "C5'" . 0G  D 2 6  ? -22.820 21.956  -3.607  1.00 15.68  ? 6   0G  D "C5'" 1
HETATM 1781 C  "C4'" . 0G  D 2 6  ? -23.513 21.629  -2.307  1.00 19.26  ? 6   0G  D "C4'" 1
HETATM 1782 O  "O4'" . 0G  D 2 6  ? -23.090 22.481  -1.219  1.00 18.87  ? 6   0G  D "O4'" 1
HETATM 1783 C  "C3'" . 0G  D 2 6  ? -23.352 20.224  -1.757  1.00 13.69  ? 6   0G  D "C3'" 1
HETATM 1784 O  "O3'" . 0G  D 2 6  ? -24.115 19.278  -2.459  1.00 20.04  ? 6   0G  D "O3'" 1
HETATM 1785 C  "C2'" . 0G  D 2 6  ? -23.769 20.397  -0.308  1.00 16.68  ? 6   0G  D "C2'" 1
HETATM 1786 O  "O2'" . 0G  D 2 6  ? -25.185 20.543  -0.236  1.00 17.27  ? 6   0G  D "O2'" 1
HETATM 1787 C  "C1'" . 0G  D 2 6  ? -23.187 21.768  -0.004  1.00 18.29  ? 6   0G  D "C1'" 1
HETATM 1788 N  N9    . 0G  D 2 6  ? -21.854 21.711  0.613   1.00 14.04  ? 6   0G  D N9    1
HETATM 1789 C  C8    . 0G  D 2 6  ? -20.681 22.074  0.072   1.00 13.47  ? 6   0G  D C8    1
HETATM 1790 N  N7    . 0G  D 2 6  ? -19.694 21.942  0.994   1.00 16.02  ? 6   0G  D N7    1
HETATM 1791 C  C6    . 0G  D 2 6  ? -19.811 21.164  3.510   1.00 19.12  ? 6   0G  D C6    1
HETATM 1792 O  O6    . 0G  D 2 6  ? -18.603 21.266  3.830   1.00 19.76  ? 6   0G  D O6    1
HETATM 1793 C  C5    . 0G  D 2 6  ? -20.259 21.494  2.137   1.00 14.04  ? 6   0G  D C5    1
HETATM 1794 N  N1    . 0G  D 2 6  ? -20.739 20.748  4.382   1.00 17.52  ? 6   0G  D N1    1
HETATM 1795 C  C2    . 0G  D 2 6  ? -22.041 20.631  4.063   1.00 20.31  ? 6   0G  D C2    1
HETATM 1796 N  N2    . 0G  D 2 6  ? -22.917 20.190  4.996   1.00 18.89  ? 6   0G  D N2    1
HETATM 1797 N  N3    . 0G  D 2 6  ? -22.524 20.937  2.835   1.00 19.11  ? 6   0G  D N3    1
HETATM 1798 C  C4    . 0G  D 2 6  ? -21.685 21.365  1.872   1.00 15.47  ? 6   0G  D C4    1
"""


def exercise():
  pdb_in=pdb.input(source_info=None, lines=lines)
  hierarchy=pdb_in.construct_hierarchy()
  found_chain_d=False
  for chain in hierarchy.chains():
    if chain.id=="D":
      assert chain.is_na()
      found_chain_d=True

  assert found_chain_d

if __name__=="__main__":
  exercise()
  print("OK")
