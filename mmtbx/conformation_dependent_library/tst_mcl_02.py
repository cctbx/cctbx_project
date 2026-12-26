from __future__ import absolute_import, division, print_function
import os
from libtbx import easy_run

pdb_string = '''
CRYST1  589.160  589.160  589.160  90.00  90.00  90.00 P 1
SCALE1      0.001697  0.000000  0.000000        0.00000
SCALE2      0.000000  0.001697  0.000000        0.00000
SCALE3      0.000000  0.000000  0.001697        0.00000
ATOM      1  N   CYS L 104     339.804 329.680 261.810  1.00 58.36           N
ATOM      2  CA  CYS L 104     338.530 329.122 261.395  1.00 60.90           C
ATOM      3  C   CYS L 104     337.438 329.433 262.396  1.00 63.21           C
ATOM      4  O   CYS L 104     336.436 330.048 262.048  1.00 65.22           O
ATOM      5  CB  CYS L 104     338.651 327.620 261.216  1.00 60.57           C
ATOM      6  SG  CYS L 104     339.341 326.788 262.654  1.00 60.22           S
ATOM      7  N   CYS L 108     338.113 325.778 267.745  1.00 68.92           N
ATOM      8  CA  CYS L 108     339.312 325.068 267.300  1.00 64.76           C
ATOM      9  C   CYS L 108     340.555 325.418 268.121  1.00 66.03           C
ATOM     10  O   CYS L 108     341.588 324.784 267.939  1.00 66.50           O
ATOM     11  CB  CYS L 108     339.571 325.286 265.807  1.00 60.82           C
ATOM     12  SG  CYS L 108     338.793 324.031 264.774  1.00 56.51           S
ATOM     13  N   CYS L 120     343.196 322.319 267.971  1.00 57.56           N
ATOM     14  CA  CYS L 120     342.863 321.598 266.735  1.00 57.89           C
ATOM     15  C   CYS L 120     344.051 321.463 265.784  1.00 59.16           C
ATOM     16  O   CYS L 120     344.945 322.303 265.759  1.00 57.82           O
ATOM     17  CB  CYS L 120     341.697 322.250 265.986  1.00 56.77           C
ATOM     18  SG  CYS L 120     341.374 321.502 264.369  1.00 53.53           S
ATOM     19  N   ILE L 121     344.035 320.383 265.006  1.00 61.55           N
ATOM     20  CA  ILE L 121     345.070 320.108 264.011  1.00 62.65           C
ATOM     21  C   ILE L 121     345.134 321.190 262.946  1.00 61.66           C
ATOM     22  O   ILE L 121     346.214 321.514 262.462  1.00 61.29           O
ATOM     23  CB  ILE L 121     344.869 318.724 263.337  1.00 64.79           C
ATOM     24  CG1 ILE L 121     346.106 318.329 262.529  1.00 65.49           C
ATOM     25  CG2 ILE L 121     343.629 318.694 262.442  1.00 64.60           C
ATOM     26  CD1 ILE L 121     346.129 316.868 262.147  1.00 66.90           C
ATOM     27  N   CYS L 122     343.982 321.748 262.588  1.00 64.24           N
ATOM     28  CA  CYS L 122     343.921 322.801 261.579  1.00 68.72           C
ATOM     29  C   CYS L 122     344.962 323.861 261.847  1.00 69.64           C
ATOM     30  O   CYS L 122     345.597 324.371 260.927  1.00 73.06           O
ATOM     31  CB  CYS L 122     342.536 323.448 261.549  1.00 70.95           C
ATOM     32  SG  CYS L 122     342.155 324.561 262.930  1.00 73.02           S
ATOM     33  N   CYS L 145     338.912 319.344 260.063  1.00 94.97           N
ATOM     34  CA  CYS L 145     338.541 318.949 261.422  1.00 92.47           C
ATOM     35  C   CYS L 145     337.032 318.807 261.564  1.00 88.78           C
ATOM     36  O   CYS L 145     336.270 319.314 260.742  1.00 89.04           O
ATOM     37  CB  CYS L 145     339.074 319.959 262.435  1.00 93.38           C
ATOM     38  SG  CYS L 145     338.049 321.426 262.672  1.00 97.07           S
ATOM     39  N   CYS L 148     334.801 322.398 262.418  1.00 90.56           N
ATOM     40  CA  CYS L 148     334.536 323.276 261.291  1.00 88.35           C
ATOM     41  C   CYS L 148     335.420 322.848 260.130  1.00 93.31           C
ATOM     42  O   CYS L 148     336.536 322.377 260.342  1.00 95.93           O
ATOM     43  CB  CYS L 148     334.872 324.701 261.685  1.00 84.75           C
ATOM     44  SG  CYS L 148     336.541 324.858 262.342  1.00 79.52           S
ATOM     45  N   CYS L 150     338.090 323.242 257.957  1.00 99.57           N
ATOM     46  CA  CYS L 150     339.243 324.167 257.968  1.00 99.81           C
ATOM     47  C   CYS L 150     340.562 323.546 257.510  1.00 98.81           C
ATOM     48  O   CYS L 150     341.485 323.322 258.299  1.00 93.05           O
ATOM     49  CB  CYS L 150     339.390 324.814 259.342  1.00 97.02           C
ATOM     50  SG  CYS L 150     339.376 323.663 260.725  1.00 94.12           S
TER
HETATM   51 ZN    ZN L1000     337.686 325.976 263.586  1.00 31.11          Zn
HETATM   52 ZN    ZN L1001     340.645 325.701 261.809  1.00 38.33          Zn
HETATM   53 ZN    ZN L1002     340.121 322.858 263.346  1.00 15.24          Zn
END
'''

# Zn A 401 of 7UHO with its three His
pdb_string_7uho = '''
CRYST1  105.853  105.853   99.100  90.00  90.00 120.00 P 64 2 2
ATOM    614  N   HIS A 116     -42.218  -8.138  14.696  1.00  7.04           N
ATOM    615  CA  HIS A 116     -42.358  -6.745  14.301  1.00  7.55           C
ATOM    616  C   HIS A 116     -41.820  -6.584  12.887  1.00  8.60           C
ATOM    617  O   HIS A 116     -40.967  -7.354  12.439  1.00  6.65           O
ATOM    618  CB  HIS A 116     -41.646  -5.793  15.270  1.00  6.35           C
ATOM    619  CG  HIS A 116     -40.161  -5.969  15.325  1.00  7.01           C
ATOM    620  ND1 HIS A 116     -39.557  -6.977  16.044  1.00  9.69           N
ATOM    621  CD2 HIS A 116     -39.158  -5.252  14.765  1.00 11.88           C
ATOM    622  CE1 HIS A 116     -38.245  -6.878  15.920  1.00 10.26           C
ATOM    623  NE2 HIS A 116     -37.977  -5.841  15.147  1.00 17.59           N
ATOM    629  N   HIS A 118     -39.674  -5.106  10.854  1.00  9.38           N
ATOM    630  CA  HIS A 118     -38.388  -4.488  10.574  1.00  9.90           C
ATOM    631  C   HIS A 118     -37.653  -5.292   9.509  1.00 12.85           C
ATOM    632  O   HIS A 118     -37.996  -6.441   9.219  1.00 11.81           O
ATOM    633  CB  HIS A 118     -37.538  -4.373  11.845  1.00 10.53           C
ATOM    634  CG  HIS A 118     -37.665  -3.049  12.534  1.00 11.20           C
ATOM    635  ND1 HIS A 118     -37.298  -2.854  13.848  1.00 12.38           N
ATOM    636  CD2 HIS A 118     -38.119  -1.854  12.090  1.00 11.64           C
ATOM    637  CE1 HIS A 118     -37.520  -1.596  14.184  1.00  8.95           C
ATOM    638  NE2 HIS A 118     -38.019  -0.967  13.134  1.00 10.72           N
ATOM   1162  N   HIS A 192     -40.298  -1.794  21.025  1.00 10.33           N
ATOM   1163  CA  HIS A 192     -39.373  -1.745  19.897  1.00 13.32           C
ATOM   1164  C   HIS A 192     -40.055  -1.155  18.669  1.00 14.86           C
ATOM   1165  O   HIS A 192     -39.529  -0.240  18.024  1.00 13.30           O
ATOM   1166  CB  HIS A 192     -38.843  -3.150  19.603  1.00 11.78           C
ATOM   1167  CG  HIS A 192     -37.615  -3.169  18.747  1.00 13.70           C
ATOM   1168  ND1 HIS A 192     -36.364  -2.856  19.232  1.00 16.94           N
ATOM   1169  CD2 HIS A 192     -37.446  -3.473  17.438  1.00 14.30           C
ATOM   1170  CE1 HIS A 192     -35.477  -2.962  18.258  1.00 17.79           C
ATOM   1171  NE2 HIS A 192     -36.108  -3.335  17.159  1.00 19.67           N
HETATM 1987 ZN    ZN A 401     -36.179  -4.406  15.125  0.49 18.61          ZN
END
'''

# the same with a Zn placed 2.6 A from Zn A 401, on the side away from the His
pdb_string_7uho_zn_pair = pdb_string_7uho.replace('END\n',
  'HETATM 1988 ZN    ZN A 501     -33.853  -5.377  14.488  1.00 20.00'
  '          ZN\nEND\n')

def metal_bonds(pdb_str):
  """Return the metal coordination bonds of a model.

  Parameters
  ----------
  pdb_str : str
    Model in PDB format.

  Returns
  -------
  list of (str, float, float)
    For each bond: the residue name of the atom bonded to the Zn, the
    ideal distance (A) and the weight.
  """
  import iotbx.pdb
  import mmtbx.model
  from cctbx.geometry_restraints import linking_class
  from libtbx.utils import null_out
  origin_id = linking_class.linking_class().get_origin_id('metal coordination')
  pdb_inp = iotbx.pdb.input(lines=pdb_str.split("\n"), source_info=None)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  model.process(make_restraints=True)
  atoms = model.get_hierarchy().atoms()
  grm = model.get_restraints_manager().geometry
  bond_proxies = grm.pair_proxies(sites_cart=atoms.extract_xyz()).bond_proxies
  bonds = []
  for p in bond_proxies.simple:
    if p.origin_id == origin_id:
      i_seq, j_seq = p.i_seqs
      if atoms[i_seq].name.strip() == 'ZN':
        i_seq = j_seq
      bonds.append((atoms[i_seq].parent().resname, p.distance_ideal, p.weight))
  for p in bond_proxies.asu:
    assert p.origin_id != origin_id
  return bonds

def exercise_second_zn():
  """
  A Zn placed 2.6 A from Zn A 401 of 7UHO, on the side away from its three
  His, is no ligand of it: the site keeps its three Zn-N(His) bonds, and
  there is no Zn-Zn bond.
  """
  resnames = [resname for resname, ideal, weight in
              metal_bonds(pdb_string_7uho_zn_pair)]
  assert resnames == ['HIS'] * 3, resnames

def exercise_other_ligands():
  """
  Ligand atoms of other residues: an NE2 of Gln gets the Zn-N value for
  other residues, 2.03 +- 0.25 A; an SG of element Se, for which
  bondlength_defaults has no Zn value, gets 2.30 +- 0.03 A.
  """
  import iotbx.pdb
  from libtbx.test_utils import approx_equal
  from mmtbx.conformation_dependent_library import metal_coordination_library
  pdb_str = """\
HETATM    1 ZN    ZN A 401     -36.179  -4.406  15.125  1.00 20.00          ZN
ATOM      2  NE2 GLN A 101     -36.179  -6.806  15.125  1.00 20.00           N
HETATM    3 SG   XSG A 601     -36.179  -4.406  17.525  1.00 20.00          SE
"""
  pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
  hierarchy = pdb_inp.construct_hierarchy()
  atoms = hierarchy.atoms()
  bonds = metal_coordination_library._default_bonds(
    {'metal': atoms[0], 'others': [atoms[1], atoms[2]]})
  assert len(bonds) == 2, bonds
  for p, (distance_ideal, sigma) in zip(bonds, [(2.03, 0.25), (2.3, 0.03)]):
    assert approx_equal(p.distance_ideal, distance_ideal)
    assert approx_equal(p.weight, 1/sigma**2)

def exercise_incomplete_sites():
  """
  Zn sites with fewer than four Cys/His ligands (Zn L1000 and L1001 of the
  Zn3 cluster above, three Cys each; Zn A 401 of 7UHO, three His): each
  Zn-ligand bond gets the value of its ligand, Zn-S(Cys) 2.31 +- 0.10 and
  Zn-N(His) 2.03 +- 0.05, not 2.30 +- 0.03 for all (#1301). Zn L1002, with
  five SG within 3 A, matches no entry and gets no bonds.
  """
  from libtbx.test_utils import approx_equal
  expected = {'CYS': (2.31, 0.10), 'HIS': (2.03, 0.05)}
  for pdb_str, n_bonds in [(pdb_string, 6), (pdb_string_7uho, 3)]:
    bonds = metal_bonds(pdb_str)
    assert len(bonds) == n_bonds, bonds
    for resname, distance_ideal, weight in bonds:
      ideal, sigma = expected[resname]
      assert approx_equal(distance_ideal, ideal), resname
      assert approx_equal(weight, 1/sigma**2), resname

def main():
  with open('tst_mcl_02.pdb', 'w') as f:
    f.write(pdb_string)
  cmd = 'phenix.pdb_interpretation tst_mcl_02.pdb write_geo=1'
  print (cmd)
  rc = easy_run.go(cmd)
  assert os.path.exists('tst_mcl_02.pdb.geo')
  return rc.return_code

if __name__ == '__main__':
  rc = main()
  assert not rc
  exercise_second_zn()
  exercise_other_ligands()
  exercise_incomplete_sites()
  print('OK')
