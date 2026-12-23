from __future__ import absolute_import, division, print_function
import mmtbx.model
import iotbx.pdb
import time
from libtbx.utils import null_out

pdb_str = """
CRYST1   20.645   25.843   29.055  90.00  90.00  90.00 P 1
SCALE1      0.048438  0.000000  0.000000        0.00000
SCALE2      0.000000  0.038695  0.000000        0.00000
SCALE3      0.000000  0.000000  0.034417        0.00000
ATOM      1  N   CYS C 284      13.554  13.652   6.082  1.00 43.53      EA   N
ATOM      2  CA  CYS C 284      14.504  14.116   7.088  1.00 43.46      EA   C
ATOM      3  C   CYS C 284      13.857  14.177   8.466  1.00 46.41      EA   C
ATOM      4  O   CYS C 284      14.509  13.899   9.480  1.00 34.73      EA   O
ATOM      5  CB  CYS C 284      15.043  15.493   6.699  1.00 37.37      EA   C
ATOM      6  SG  CYS C 284      15.645  15.628   5.000  1.00 30.55      EA   S
ATOM      7  N   HIS C 285      12.571  14.535   8.520  1.00 81.03      EA   N
ATOM      8  CA  HIS C 285      11.880  14.644   9.799  1.00 78.99      EA   C
ATOM      9  C   HIS C 285      11.736  13.290  10.481  1.00 78.91      EA   C
ATOM     10  O   HIS C 285      11.798  13.206  11.713  1.00 83.81      EA   O
ATOM     11  CB  HIS C 285      10.507  15.286   9.600  1.00 87.56      EA   C
ATOM     12  CG  HIS C 285       9.755  15.507  10.875  1.00100.53      EA   C
ATOM     13  ND1 HIS C 285      10.129  16.454  11.804  1.00102.57      EA   N
ATOM     14  CD2 HIS C 285       8.650  14.905  11.376  1.00110.92      EA   C
ATOM     15  CE1 HIS C 285       9.288  16.426  12.823  1.00110.54      EA   C
ATOM     16  NE2 HIS C 285       8.381  15.495  12.588  1.00115.69      EA   N
ATOM     17  N   GLU C 286      11.547  12.223   9.702  1.00 41.43      EA   N
ATOM     18  CA  GLU C 286      11.389  10.896  10.285  1.00 45.81      EA   C
ATOM     19  C   GLU C 286      12.742  10.245  10.550  1.00 45.31      EA   C
ATOM     20  O   GLU C 286      12.996   9.747  11.652  1.00 47.64      EA   O
ATOM     21  CB  GLU C 286      10.559  10.014   9.350  1.00 31.98      EA   C
ATOM     22  CG  GLU C 286       9.189  10.568   9.001  1.00 31.19      EA   C
ATOM     23  CD  GLU C 286       8.308  10.778  10.211  1.00 46.04      EA   C
ATOM     24  OE1 GLU C 286       7.157  11.227  10.033  1.00 37.93      EA   O
ATOM     25  OE2 GLU C 286       8.766  10.496  11.337  1.00 53.32      EA   O1-
ATOM     26  N   GLY C 289      14.202  12.615  13.228  1.00120.10      EA   N
ATOM     27  CA  GLY C 289      13.414  12.984  14.388  1.00114.20      EA   C
ATOM     28  C   GLY C 289      12.937  11.824  15.240  1.00106.50      EA   C
ATOM     29  O   GLY C 289      12.978  11.900  16.472  1.00135.13      EA   O
ATOM     30  N   HIS C 290      12.487  10.744  14.604  1.00 38.52      EA   N
ATOM     31  CA  HIS C 290      11.863   9.625  15.301  1.00 48.73      EA   C
ATOM     32  C   HIS C 290      12.756   8.398  15.399  1.00 53.95      EA   C
ATOM     33  O   HIS C 290      12.984   7.888  16.500  1.00 51.44      EA   O
ATOM     34  CB  HIS C 290      10.542   9.248  14.614  1.00 62.93      EA   C
ATOM     35  CG  HIS C 290       9.496  10.316  14.686  1.00 56.22      EA   C
ATOM     36  ND1 HIS C 290       9.507  11.425  13.869  1.00 61.73      EA   N
ATOM     37  CD2 HIS C 290       8.406  10.444  15.480  1.00 51.42      EA   C
ATOM     38  CE1 HIS C 290       8.469  12.190  14.155  1.00 65.43      EA   C
ATOM     39  NE2 HIS C 290       7.785  11.618  15.129  1.00 66.69      EA   N
ATOM     40  N   VAL C 291      13.265   7.902  14.267  1.00 73.68      EA   N
ATOM     41  CA  VAL C 291      13.909   6.587  14.249  1.00 64.37      EA   C
ATOM     42  C   VAL C 291      14.982   6.458  15.326  1.00 63.70      EA   C
ATOM     43  O   VAL C 291      14.977   5.453  16.052  1.00 75.32      EA   O
ATOM     44  CB  VAL C 291      14.446   6.282  12.842  1.00 66.63      EA   C
ATOM     45  CG1 VAL C 291      15.263   5.000  12.850  1.00 61.40      EA   C
ATOM     46  CG2 VAL C 291      13.298   6.187  11.848  1.00 83.70      EA   C
ATOM     47  N   VAL C 329       6.501  13.140  22.870  1.00 30.06      EA   N
ATOM     48  CA  VAL C 329       7.335  12.486  21.868  1.00 29.12      EA   C
ATOM     49  C   VAL C 329       7.839  13.498  20.849  1.00 29.42      EA   C
ATOM     50  O   VAL C 329       8.982  13.414  20.387  1.00 30.09      EA   O
ATOM     51  CB  VAL C 329       6.561  11.337  21.192  1.00 26.47      EA   C
ATOM     52  CG1 VAL C 329       7.384  10.727  20.069  1.00 25.53      EA   C
ATOM     53  CG2 VAL C 329       6.187  10.272  22.214  1.00 26.38      EA   C
ATOM     54  N   GLU C 330       7.004  14.476  20.493  1.00 54.98      EA   N
ATOM     55  CA  GLU C 330       7.375  15.437  19.461  1.00 50.88      EA   C
ATOM     56  C   GLU C 330       8.233  16.564  20.026  1.00 53.96      EA   C
ATOM     57  O   GLU C 330       9.287  16.890  19.469  1.00 56.09      EA   O
ATOM     58  CB  GLU C 330       6.115  16.006  18.806  1.00 54.40      EA   C
ATOM     59  CG  GLU C 330       6.312  16.485  17.380  1.00 54.09      EA   C
ATOM     60  CD  GLU C 330       6.616  15.348  16.429  1.00 51.73      EA   C
ATOM     61  OE1 GLU C 330       6.385  14.180  16.807  1.00 45.43      EA   O
ATOM     62  OE2 GLU C 330       7.084  15.620  15.304  1.00 72.06      EA   O1-
ATOM     63  N   PHE C 331       7.801  17.165  21.133  1.00 52.30      EA   N
ATOM     64  CA  PHE C 331       8.480  18.302  21.750  1.00 45.16      EA   C
ATOM     65  C   PHE C 331       8.595  18.100  23.255  1.00 38.54      EA   C
ATOM     66  O   PHE C 331       8.298  18.989  24.055  1.00 40.25      EA   O
ATOM     67  CB  PHE C 331       7.748  19.603  21.437  1.00 51.35      EA   C
ATOM     68  CG  PHE C 331       7.634  19.893  19.970  1.00 50.90      EA   C
ATOM     69  CD1 PHE C 331       8.639  20.575  19.305  1.00 48.59      EA   C
ATOM     70  CD2 PHE C 331       6.523  19.482  19.254  1.00 41.82      EA   C
ATOM     71  CE1 PHE C 331       8.537  20.843  17.953  1.00 56.15      EA   C
ATOM     72  CE2 PHE C 331       6.416  19.747  17.902  1.00 48.23      EA   C
ATOM     73  CZ  PHE C 331       7.423  20.429  17.251  1.00 52.08      EA   C
TER
HETATM   74 FE    FE E   9       6.958  14.164  13.719  1.00129.77          Fe
TER
HETATM   75  O   HOH G  21       5.000  12.310  14.576  1.00 60.96           O
HETATM   76  O   HOH G  22       5.115  15.599  12.863  1.00 38.47           O
HETATM   77  O   HOH G  23       6.308  12.238  11.815  1.00 68.93           O
TER
END"""

# His a490 and chlorophyll a835 of 8ASP (cryo-EM), Mg-NE2 1.90 A as deposited
pdb_str_cla = """
ATOM   3779  N   HIS a 490     301.525 235.402 258.018  1.00 59.72           N
ATOM   3780  CA  HIS a 490     301.584 236.825 258.330  1.00 53.86           C
ATOM   3781  C   HIS a 490     302.002 237.070 259.774  1.00 52.04           C
ATOM   3782  O   HIS a 490     302.561 238.128 260.082  1.00 52.20           O
ATOM   3783  CB  HIS a 490     300.238 237.489 258.040  1.00 45.78           C
ATOM   3784  CG  HIS a 490     299.961 237.667 256.580  1.00 43.58           C
ATOM   3785  ND1 HIS a 490     298.691 237.844 256.078  1.00 49.06           N
ATOM   3786  CD2 HIS a 490     300.795 237.699 255.514  1.00 49.83           C
ATOM   3787  CE1 HIS a 490     298.754 237.973 254.765  1.00 58.09           C
ATOM   3788  NE2 HIS a 490     300.020 237.891 254.397  1.00 60.43           N
HETATM19458  NB  CLA a 835     298.426 238.415 252.009  1.00 59.12           N
HETATM19459  ND  CLA a 835     302.271 237.714 253.010  1.00 70.08           N
HETATM19460  C1  CLA a 835     301.645 244.539 248.851  1.00 67.33           C
HETATM19461  C10 CLA a 835     298.295 245.640 241.859  1.00 62.93           C
HETATM19462  C11 CLA a 835     297.356 245.263 240.733  1.00 66.94           C
HETATM19463  C12 CLA a 835     298.097 244.866 239.472  1.00 67.44           C
HETATM19464  C13 CLA a 835     299.041 243.696 239.720  1.00 67.53           C
HETATM19465  C14 CLA a 835     300.415 243.979 239.146  1.00 65.06           C
HETATM19466  C15 CLA a 835     298.481 242.386 239.168  1.00 66.74           C
HETATM19467  C16 CLA a 835     298.876 242.148 237.725  1.00 63.38           C
HETATM19468  C17 CLA a 835     298.677 240.699 237.333  1.00 69.36           C
HETATM19469  C18 CLA a 835     299.182 240.409 235.926  1.00 67.11           C
HETATM19470  C19 CLA a 835     300.695 240.391 235.887  1.00 69.51           C
HETATM19471  C1A CLA a 835     301.667 240.664 253.797  1.00 57.65           C
HETATM19472  C1B CLA a 835     297.732 239.568 252.181  1.00 60.64           C
HETATM19473  C1C CLA a 835     299.194 235.606 251.169  1.00 59.64           C
HETATM19474  C1D CLA a 835     303.095 236.575 252.811  1.00 65.02           C
HETATM19475  C2  CLA a 835     300.636 245.494 248.328  1.00 68.39           C
HETATM19476  C20 CLA a 835     298.640 239.083 235.439  1.00 68.57           C
HETATM19477  C2A CLA a 835     301.357 242.094 254.229  1.00 52.79           C
HETATM19478  C2B CLA a 835     296.374 239.439 251.584  1.00 63.62           C
HETATM19479  C2C CLA a 835     299.505 234.252 250.738  1.00 62.15           C
HETATM19480  C2D CLA a 835     304.447 236.859 253.342  1.00 61.09           C
HETATM19481  C3  CLA a 835     300.105 245.380 247.099  1.00 68.78           C
HETATM19482  C3A CLA a 835     299.825 242.193 254.065  1.00 62.74           C
HETATM19483  C3B CLA a 835     296.296 238.177 251.051  1.00 62.48           C
HETATM19484  C3C CLA a 835     300.836 234.024 251.076  1.00 56.57           C
HETATM19485  C3D CLA a 835     304.418 238.171 253.778  1.00 61.97           C
HETATM19486  C4  CLA a 835     300.492 244.280 246.184  1.00 68.13           C
HETATM19487  C4A CLA a 835     299.465 240.903 253.334  1.00 62.28           C
HETATM19488  C4B CLA a 835     297.597 237.503 251.319  1.00 58.32           C
HETATM19489  C4C CLA a 835     301.327 235.235 251.720  1.00 56.14           C
HETATM19490  C4D CLA a 835     303.049 238.661 253.531  1.00 62.28           C
HETATM19491  C5  CLA a 835     299.094 246.361 246.608  1.00 65.41           C
HETATM19492  C6  CLA a 835     298.229 245.836 245.475  1.00 67.81           C
HETATM19493  C7  CLA a 835     298.505 246.585 244.183  1.00 65.94           C
HETATM19494  C8  CLA a 835     297.546 246.243 243.043  1.00 60.87           C
HETATM19495  C9  CLA a 835     296.441 245.307 243.488  1.00 62.36           C
HETATM19496  CAA CLA a 835     302.048 243.085 253.310  1.00 57.12           C
HETATM19497  CAB CLA a 835     295.207 237.541 250.362  1.00 64.33           C
HETATM19498  CAC CLA a 835     301.604 232.797 250.830  1.00 63.47           C
HETATM19499  CAD CLA a 835     305.156 239.251 254.405  1.00 58.79           C
HETATM19500  CBA CLA a 835     301.782 242.780 251.849  1.00 62.10           C
HETATM19501  CBB CLA a 835     294.525 236.494 250.831  1.00 66.10           C
HETATM19502  CBC CLA a 835     302.529 232.946 249.646  1.00 63.38           C
HETATM19503  CBD CLA a 835     304.207 240.489 254.452  1.00 58.44           C
HETATM19504  CED CLA a 835     304.793 242.770 257.321  1.00 63.15           C
HETATM19505  CGA CLA a 835     302.459 243.784 250.967  1.00 73.16           C
HETATM19506  CGD CLA a 835     304.068 241.041 255.843  1.00 64.70           C
HETATM19507  CHA CLA a 835     302.874 240.030 253.911  1.00 57.42           C
HETATM19508  CHB CLA a 835     298.188 240.718 252.843  1.00 64.58           C
HETATM19509  CHC CLA a 835     297.935 236.237 250.952  1.00 60.74           C
HETATM19510  CHD CLA a 835     302.631 235.424 252.211  1.00 59.31           C
HETATM19511  CMA CLA a 835     299.131 242.258 255.399  1.00 67.07           C
HETATM19512  CMB CLA a 835     295.376 240.504 251.611  1.00 60.93           C
HETATM19513  CMC CLA a 835     298.570 233.349 250.068  1.00 67.22           C
HETATM19514  CMD CLA a 835     305.553 235.905 253.356  1.00 60.33           C
HETATM19515  NA  CLA a 835     300.521 240.036 253.295  1.00 63.41           N
HETATM19516  NC  CLA a 835     300.289 236.167 251.767  1.00 62.76           N
HETATM19517  O1A CLA a 835     303.666 243.960 250.788  1.00 73.61           O
HETATM19518  O1D CLA a 835     303.205 240.765 256.681  1.00 67.39           O
HETATM19519  O2A CLA a 835     301.579 244.584 250.291  1.00 78.37           O
HETATM19520  O2D CLA a 835     305.026 241.948 256.177  1.00 70.66           O
HETATM19521  OBD CLA a 835     306.299 239.258 254.845  1.00 70.12           O
HETATM19522 MG   CLA a 835     300.343 238.102 252.541  1.00 80.18          MG
END
"""

def run(model_str=pdb_str, element="FE"):
  """
  Check metal linking (make sure CE1 is not included), and return the
  links of the metal.
  """
  pdb_inp = iotbx.pdb.input(lines=model_str, source_info=None)
  params = mmtbx.model.manager.get_default_pdb_interpretation_params()
  params.pdb_interpretation.automatic_linking.link_metals=True
  m = mmtbx.model.manager(
    model_input = pdb_inp,
    log         = null_out())
  m.process(pdb_interpretation_params=params, make_restraints=True)
  grm = m.get_restraints_manager()
  ph = m.get_hierarchy()
  atoms = list(ph.atoms())
  assert atoms[73].element.strip().upper() == element
  bond_proxies_simple, asu = grm.geometry.get_all_bond_proxies(
    sites_cart = ph.atoms().extract_xyz())
  expected_link_atoms = ['NE2', "OE2", "O", "O", "O"]
  expected_link_atoms.sort()
  linked_atoms_found = []
  for p in bond_proxies_simple:
    if(73 in p.i_seqs):
      i,j = p.i_seqs
      a1 = atoms[i].name.strip().upper()
      a2 = atoms[j].name.strip().upper()
      if(i!=73): linked_atoms_found.append(a1)
      else:      linked_atoms_found.append(a2)
  linked_atoms_found.sort()
  assert expected_link_atoms == linked_atoms_found, '%s != %s' % (expected_link_atoms, linked_atoms_found)
  return [p for p in bond_proxies_simple if 73 in p.i_seqs]

def exercise_chlorophyll_mg_his():
  """
  At default settings the Mg of a chlorophyll is linked to the NE2 of its
  His with the Mg-N(His) value of the metal table, 2.20 +- 0.05 A (#1300).
  Mg with the N of another residue, Lys NZ, gets the non-protein value
  built from it, 2.20 +- 0.25 A.
  """
  from libtbx.test_utils import approx_equal
  from mmtbx.monomer_library import bondlength_defaults
  pdb_inp = iotbx.pdb.input(lines=pdb_str_cla, source_info=None)
  m = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  m.process(make_restraints=True)
  grm = m.get_restraints_manager()
  atoms = m.get_hierarchy().atoms()
  mg = [a.i_seq for a in atoms if a.name.strip() == "MG"]
  ne2 = [a.i_seq for a in atoms if a.name.strip() == "NE2"]
  bond_proxies_simple, asu = grm.geometry.get_all_bond_proxies(
    sites_cart=atoms.extract_xyz())
  links = [p for p in bond_proxies_simple
           if sorted(p.i_seqs) == sorted([mg[0], ne2[0]])]
  assert len(links) == 1, links
  assert approx_equal(links[0].distance_ideal, 2.20)
  assert approx_equal(links[0].weight, 1/0.05**2)
  lys_str = """\
ATOM      1  NZ  LYS A   1       0.000   0.000   0.000  1.00 20.00           N
HETATM    2 MG    MG A 501       2.200   0.000   0.000  1.00 20.00          MG
"""
  lys_hierarchy = iotbx.pdb.input(source_info=None,
                                  lines=lys_str).construct_hierarchy()
  nz, mg_atom = lys_hierarchy.atoms()
  assert approx_equal(bondlength_defaults.run(nz, mg_atom), [2.20, 0.25])

def exercise_metal_without_value():
  """
  The Fe site of run() with a Ni, a metal the metal table has no value
  for, is linked to the same five atoms with sigma 0.25, not 0.01 (#1300).
  bondlength_defaults.run() gives Ni with Se of Sec sigma 0.25 in either
  order, and Se of Sec with SG of Cys, a pair without a metal, 0.01.
  """
  from libtbx.test_utils import approx_equal
  from mmtbx.monomer_library import bondlength_defaults
  ni_str = pdb_str.replace("FE    FE", "NI    NI").replace(
    "          Fe\n", "          Ni\n")
  for p in run(model_str=ni_str, element="NI"):
    assert approx_equal(p.weight, 1/0.25**2)
  se_str = """\
ATOM      1  SG  CYS A  27       0.000   0.000   0.000  1.00 20.00           S
HETATM    2 SE   SEC A 123       2.000   0.000   0.000  1.00 20.00          SE
HETATM    3 NI    NI A 501       4.400   0.000   0.000  1.00 20.00          NI
"""
  se_hierarchy = iotbx.pdb.input(source_info=None,
                                 lines=se_str).construct_hierarchy()
  sg, se, ni_atom = se_hierarchy.atoms()
  assert approx_equal(bondlength_defaults.run(sg, se)[1], 0.01)
  assert approx_equal(bondlength_defaults.run(se, ni_atom)[1], 0.25)
  assert approx_equal(bondlength_defaults.run(ni_atom, se)[1], 0.25)

if (__name__ == "__main__"):
  t0 = time.time()
  run()
  exercise_chlorophyll_mg_his()
  exercise_metal_without_value()
  print("Time: %6.3f"%(time.time()-t0))
