from __future__ import absolute_import, division, print_function
import random
import iotbx.pdb
import mmtbx.model
from mmtbx.refinement.geometry_minimization import geometry_violations
from libtbx.utils import null_out
from scitbx.array_family import flex

# 1yjp with riding H (reduce2), geometry-minimized in its cell: no bond
# outliers and no clashes, in the asymmetric unit or with symmetry mates.
pdb_str = """\
CRYST1   21.937    4.866   23.477  90.00 107.08  90.00 P 1 21 1
SCALE1      0.045585  0.000000  0.014006        0.00000
SCALE2      0.000000  0.205508  0.000000        0.00000
SCALE3      0.000000  0.000000  0.044560        0.00000
ATOM      1  N   GLY A   1      -9.184   4.057   6.379  1.00 16.77           N
ATOM      2  CA  GLY A   1      -9.321   3.478   5.012  1.00 16.57           C
ATOM      3  C   GLY A   1      -8.127   2.630   4.621  1.00 16.16           C
ATOM      4  O   GLY A   1      -7.823   1.632   5.273  1.00 16.78           O
ATOM      5  H1  GLY A   1      -9.903   4.546   6.568  1.00 16.77           H
ATOM      6  H2  GLY A   1      -9.108   3.399   6.974  1.00 16.77           H
ATOM      7  H3  GLY A   1      -8.458   4.572   6.412  1.00 16.77           H
ATOM      8  HA2 GLY A   1     -10.115   2.923   4.977  1.00 16.57           H
ATOM      9  HA3 GLY A   1      -9.409   4.197   4.367  1.00 16.57           H
ATOM     10  N   ASN A   2      -7.449   3.028   3.547  1.00 15.02           N
ATOM     11  CA  ASN A   2      -6.278   2.293   3.093  1.00 14.10           C
ATOM     12  C   ASN A   2      -5.059   2.671   3.925  1.00 13.13           C
ATOM     13  O   ASN A   2      -4.965   3.782   4.454  1.00 11.91           O
ATOM     14  CB  ASN A   2      -6.016   2.576   1.614  1.00 15.38           C
ATOM     15  CG  ASN A   2      -7.194   2.208   0.733  1.00 14.08           C
ATOM     16  OD1 ASN A   2      -7.711   1.094   0.803  1.00 17.46           O
ATOM     17  ND2 ASN A   2      -7.625   3.146  -0.103  1.00 11.72           N
ATOM     18  H   ASN A   2      -7.646   3.716   3.069  1.00 15.02           H
ATOM     19  HA  ASN A   2      -6.434   1.341   3.195  1.00 14.10           H
ATOM     20  HB2 ASN A   2      -5.839   3.523   1.499  1.00 15.38           H
ATOM     21  HB3 ASN A   2      -5.249   2.058   1.323  1.00 15.38           H
ATOM     22 HD21 ASN A   2      -8.290   2.986  -0.623  1.00 11.72           H
ATOM     23 HD22 ASN A   2      -7.238   3.914  -0.123  1.00 11.72           H
ATOM     24  N   ASN A   3      -4.120   1.735   4.040  1.00 12.26           N
ATOM     25  CA  ASN A   3      -2.903   1.924   4.816  1.00 11.74           C
ATOM     26  C   ASN A   3      -1.741   1.254   4.100  1.00 11.10           C
ATOM     27  O   ASN A   3      -1.909   0.191   3.494  1.00 10.42           O
ATOM     28  CB  ASN A   3      -3.056   1.350   6.228  1.00 12.15           C
ATOM     29  CG  ASN A   3      -1.929   1.767   7.152  1.00 12.82           C
ATOM     30  OD1 ASN A   3      -1.912   2.886   7.664  1.00 15.05           O
ATOM     31  ND2 ASN A   3      -0.978   0.865   7.369  1.00 13.48           N
ATOM     32  H   ASN A   3      -4.169   0.962   3.666  1.00 12.26           H
ATOM     33  HA  ASN A   3      -2.710   2.872   4.891  1.00 11.74           H
ATOM     34  HB2 ASN A   3      -3.890   1.666   6.610  1.00 12.15           H
ATOM     35  HB3 ASN A   3      -3.060   0.382   6.177  1.00 12.15           H
ATOM     36 HD21 ASN A   3      -0.317   1.054   7.886  1.00 13.48           H
ATOM     37 HD22 ASN A   3      -1.023   0.093   6.993  1.00 13.48           H
ATOM     38  N   GLN A   4      -0.566   1.877   4.171  1.00 10.29           N
ATOM     39  CA  GLN A   4       0.648   1.356   3.551  1.00 10.53           C
ATOM     40  C   GLN A   4       1.840   2.098   4.138  1.00 10.24           C
ATOM     41  O   GLN A   4       2.636   2.685   3.398  1.00  8.86           O
ATOM     42  CB  GLN A   4       0.603   1.511   2.030  1.00  9.80           C
ATOM     43  CG  GLN A   4       1.704   0.759   1.298  1.00 10.25           C
ATOM     44  CD  GLN A   4       2.114   1.437   0.006  1.00 12.43           C
ATOM     45  OE1 GLN A   4       2.408   2.633  -0.015  1.00 14.62           O
ATOM     46  NE2 GLN A   4       2.138   0.675  -1.081  1.00  9.05           N
ATOM     47  H   GLN A   4      -0.445   2.622   4.584  1.00 10.29           H
ATOM     48  HA  GLN A   4       0.739   0.413   3.760  1.00 10.53           H
ATOM     49  HB2 GLN A   4      -0.248   1.175   1.709  1.00  9.80           H
ATOM     50  HB3 GLN A   4       0.693   2.452   1.811  1.00  9.80           H
ATOM     51  HG2 GLN A   4       2.486   0.705   1.870  1.00 10.25           H
ATOM     52  HG3 GLN A   4       1.389  -0.133   1.083  1.00 10.25           H
ATOM     53 HE21 GLN A   4       2.364   1.014  -1.839  1.00  9.05           H
ATOM     54 HE22 GLN A   4       1.927  -0.157  -1.028  1.00  9.05           H
ATOM     55  N   GLN A   5       1.961   2.074   5.462  1.00 10.38           N
ATOM     56  CA  GLN A   5       3.058   2.722   6.169  1.00 11.39           C
ATOM     57  C   GLN A   5       4.373   2.083   5.746  1.00 11.52           C
ATOM     58  O   GLN A   5       4.739   1.015   6.247  1.00 12.05           O
ATOM     59  CB  GLN A   5       2.876   2.609   7.684  1.00 11.96           C
ATOM     60  CG  GLN A   5       1.680   3.380   8.221  1.00 10.81           C
ATOM     61  CD  GLN A   5       1.282   2.942   9.616  1.00 13.10           C
ATOM     62  OE1 GLN A   5       0.766   1.842   9.811  1.00 10.65           O
ATOM     63  NE2 GLN A   5       1.521   3.804  10.598  1.00 12.30           N
ATOM     64  H   GLN A   5       1.405   1.678   5.985  1.00 10.38           H
ATOM     65  HA  GLN A   5       3.085   3.663   5.936  1.00 11.39           H
ATOM     66  HB2 GLN A   5       2.752   1.675   7.914  1.00 11.96           H
ATOM     67  HB3 GLN A   5       3.670   2.955   8.119  1.00 11.96           H
ATOM     68  HG2 GLN A   5       1.901   4.324   8.253  1.00 10.81           H
ATOM     69  HG3 GLN A   5       0.922   3.237   7.633  1.00 10.81           H
ATOM     70 HE21 GLN A   5       1.314   3.602  11.407  1.00 12.30           H
ATOM     71 HE22 GLN A   5       1.884   4.564  10.423  1.00 12.30           H
ATOM     72  N   ASN A   6       5.076   2.738   4.826  1.00 11.99           N
ATOM     73  CA  ASN A   6       6.341   2.244   4.285  1.00 12.30           C
ATOM     74  C   ASN A   6       7.438   2.541   5.303  1.00 13.40           C
ATOM     75  O   ASN A   6       8.034   3.623   5.287  1.00 13.92           O
ATOM     76  CB  ASN A   6       6.645   2.887   2.935  1.00 12.13           C
ATOM     77  CG  ASN A   6       5.482   2.788   1.967  1.00 12.77           C
ATOM     78  OD1 ASN A   6       5.274   1.755   1.332  1.00 14.27           O
ATOM     79  ND2 ASN A   6       4.715   3.866   1.852  1.00 10.07           N
ATOM     80  H   ASN A   6       4.834   3.491   4.489  1.00 11.99           H
ATOM     81  HA  ASN A   6       6.287   1.284   4.165  1.00 12.30           H
ATOM     82  HB2 ASN A   6       6.845   3.827   3.069  1.00 12.13           H
ATOM     83  HB3 ASN A   6       7.407   2.439   2.535  1.00 12.13           H
ATOM     84 HD21 ASN A   6       4.043   3.861   1.316  1.00 10.07           H
ATOM     85 HD22 ASN A   6       4.892   4.571   2.313  1.00 10.07           H
ATOM     86  N   TYR A   7       7.703   1.582   6.184  1.00 14.70           N
ATOM     87  CA  TYR A   7       8.747   1.737   7.190  1.00 15.18           C
ATOM     88  C   TYR A   7      10.119   1.442   6.594  1.00 15.91           C
ATOM     89  O   TYR A   7      10.230   0.840   5.526  1.00 15.76           O
ATOM     90  CB  TYR A   7       8.485   0.817   8.383  1.00 15.35           C
ATOM     91  CG  TYR A   7       7.187   1.099   9.104  1.00 14.45           C
ATOM     92  CD1 TYR A   7       7.095   2.127  10.032  1.00 14.80           C
ATOM     93  CD2 TYR A   7       6.054   0.335   8.859  1.00 15.68           C
ATOM     94  CE1 TYR A   7       5.910   2.387  10.695  1.00 14.33           C
ATOM     95  CE2 TYR A   7       4.865   0.587   9.516  1.00 13.46           C
ATOM     96  CZ  TYR A   7       4.799   1.615  10.433  1.00 15.09           C
ATOM     97  OH  TYR A   7       3.618   1.870  11.091  1.00 14.39           O
ATOM     98  OXT TYR A   7      11.149   1.800   7.166  1.00 17.49           O
ATOM     99  H   TYR A   7       7.290   0.829   6.221  1.00 14.70           H
ATOM    100  HA  TYR A   7       8.745   2.652   7.512  1.00 15.18           H
ATOM    101  HB2 TYR A   7       8.455  -0.100   8.068  1.00 15.35           H
ATOM    102  HB3 TYR A   7       9.207   0.924   9.023  1.00 15.35           H
ATOM    103  HD1 TYR A   7       7.843   2.650  10.211  1.00 14.80           H
ATOM    104  HD2 TYR A   7       6.096  -0.359   8.241  1.00 15.68           H
ATOM    105  HE1 TYR A   7       5.863   3.080  11.314  1.00 14.33           H
ATOM    106  HE2 TYR A   7       4.114   0.067   9.341  1.00 13.46           H
ATOM    107  HH  TYR A   7       3.716   2.518  11.617  1.00 14.39           H
TER
END
"""

# The four Cys and the Zn of the second zinc site of 1nlt, as deposited:
# Zn-S 1.42-1.45 A (ideal 2.33 A), in a P 1 box.
pdb_str_zn = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM    378  N   CYS A 159      12.013  13.368  10.570  1.00110.29           N
ATOM    379  CA  CYS A 159      12.488  13.897  11.844  1.00113.35           C
ATOM    380  C   CYS A 159      11.702  15.147  12.219  1.00113.94           C
ATOM    381  O   CYS A 159      11.781  16.169  11.540  1.00114.95           O
ATOM    382  CB  CYS A 159      13.986  14.218  11.752  1.00116.26           C
ATOM    383  SG  CYS A 159      14.814  14.596  13.336  1.00122.23           S
ATOM    397  N   CYS A 162      13.752  18.065  13.267  1.00111.36           N
ATOM    398  CA  CYS A 162      14.535  18.562  12.141  1.00110.27           C
ATOM    399  C   CYS A 162      13.791  18.246  10.844  1.00106.35           C
ATOM    400  O   CYS A 162      14.004  17.199  10.234  1.00106.26           O
ATOM    401  CB  CYS A 162      15.922  17.902  12.137  1.00114.48           C
ATOM    402  SG  CYS A 162      15.946  16.075  11.960  1.00121.48           S
ATOM    581  N   CYS A 185      20.109  15.969  15.296  1.00126.58           N
ATOM    582  CA  CYS A 185      18.769  16.437  15.605  1.00128.99           C
ATOM    583  C   CYS A 185      18.093  15.342  16.425  1.00131.38           C
ATOM    584  O   CYS A 185      17.803  14.266  15.912  1.00133.18           O
ATOM    585  CB  CYS A 185      17.986  16.695  14.312  1.00128.16           C
ATOM    586  SG  CYS A 185      16.235  16.142  14.294  1.00127.20           S
ATOM    602  N   CYS A 188      17.870  12.001  15.168  1.00131.92           N
ATOM    603  CA  CYS A 188      18.374  11.947  13.807  1.00130.02           C
ATOM    604  C   CYS A 188      19.812  12.481  13.724  1.00129.02           C
ATOM    605  O   CYS A 188      20.504  12.583  14.740  1.00128.75           O
ATOM    606  CB  CYS A 188      17.436  12.725  12.855  1.00129.20           C
ATOM    607  SG  CYS A 188      17.277  14.534  13.113  1.00126.91           S
HETATM 1815 ZN    ZN A 352      16.052  15.301  13.150  1.00124.81          ZN
END
"""

# The three His and the Zn of the zinc site of 3ks3 (0.9 A resolution), the
# Zn moved 0.35 A towards NE2 of His 94: that Zn-N is 1.68 A, 0.35 A shorter
# than the ideal length of the restraints (2.03 A, sigma 0.05 A). In a P 1 box.
pdb_str_zn_his = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  N   HIS A  94      12.392  17.495  12.012  1.00  5.61           N
ATOM      2  CA  HIS A  94      13.287  16.516  11.401  1.00  5.74           C
ATOM      3  C   HIS A  94      13.217  15.243  12.239  1.00  5.45           C
ATOM      4  O   HIS A  94      12.590  15.222  13.310  1.00  6.10           O
ATOM      5  CB  HIS A  94      14.730  17.044  11.328  1.00  6.22           C
ATOM      6  CG  HIS A  94      15.289  17.320  12.686  1.00  5.64           C
ATOM      7  ND1 HIS A  94      15.136  18.518  13.335  1.00  6.13           N
ATOM      8  CD2 HIS A  94      15.924  16.500  13.561  1.00  5.94           C
ATOM      9  CE1 HIS A  94      15.673  18.435  14.543  1.00  6.19           C
ATOM     10  NE2 HIS A  94      16.143  17.211  14.716  1.00  5.87           N
ATOM     11  N   HIS A  96      15.531  11.510  13.517  1.00  5.49           N
ATOM     12  CA  HIS A  96      16.731  10.701  13.691  1.00  5.76           C
ATOM     13  C   HIS A  96      16.292   9.250  13.555  1.00  5.56           C
ATOM     14  O   HIS A  96      15.232   8.891  14.070  1.00  6.50           O
ATOM     15  CB  HIS A  96      17.370  10.931  15.068  1.00  6.23           C
ATOM     16  CG  HIS A  96      17.659  12.371  15.340  1.00  5.89           C
ATOM     17  ND1 HIS A  96      18.871  12.957  15.104  1.00  6.98           N
ATOM     18  CD2 HIS A  96      16.849  13.387  15.776  1.00  5.99           C
ATOM     19  CE1 HIS A  96      18.817  14.249  15.389  1.00  6.85           C
ATOM     20  NE2 HIS A  96      17.604  14.547  15.801  1.00  6.01           N
ATOM     21  N   HIS A 119      11.609  15.320  15.963  1.00  5.23           N
ATOM     22  CA  HIS A 119      11.846  16.545  16.716  1.00  5.23           C
ATOM     23  C   HIS A 119      11.140  17.711  16.021  1.00  5.16           C
ATOM     24  O   HIS A 119      11.509  18.074  14.902  1.00  6.11           O
ATOM     25  CB  HIS A 119      13.339  16.874  16.813  1.00  5.46           C
ATOM     26  CG  HIS A 119      14.055  15.904  17.686  1.00  5.50           C
ATOM     27  ND1 HIS A 119      15.433  15.720  17.676  1.00  5.96           N
ATOM     28  CD2 HIS A 119      13.546  15.055  18.628  1.00  5.67           C
ATOM     29  CE1 HIS A 119      15.713  14.788  18.579  1.00  5.93           C
ATOM     30  NE2 HIS A 119      14.598  14.368  19.167  1.00  6.15           N
HETATM   31 ZN    ZN A 262      16.745  16.499  16.110  1.00  5.63          ZN
END
"""

def get_model(pdb_str, make_restraints=True):
  pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  if(make_restraints):
    model.process(make_restraints=True)
  return model

def violations(model):
  model_ = model
  if(model.get_restraints_manager() is None):
    model_ = model.deep_copy()
    model_.process(make_restraints=True)
  return geometry_violations(
    geometry_restraints_manager = model_.get_restraints_manager().geometry,
    sites_cart                  = model_.get_sites_cart())

def shifts(model, sites_cart_start, selection):
  d = (model.get_sites_cart() - sites_cart_start).norms().select(selection)
  return flex.mean(d), flex.max(d)

def move_atom(model, atom_name, resseq, shift):
  sel = model.selection("name %s and resseq %d" % (atom_name, resseq))
  assert sel.count(True) == 1
  sites_cart = model.get_sites_cart()
  i = sel.iselection()[0]
  sites_cart[i] = tuple(x + s for x, s in zip(sites_cart[i], shift))
  model.set_sites_cart(sites_cart)

def residue_selection(model, resseqs):
  return model.selection("resseq %s" % " or resseq ".join(
    [str(r) for r in resseqs]))

def exercise_clean():
  """No violations: the model is not touched at all."""
  model = get_model(pdb_str)
  grm = model.get_restraints_manager()
  sites_cart_start = model.get_sites_cart().deep_copy()
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)
  r = model.regularize_geometry()
  assert not r.needed
  assert r.n_violations_start == 0
  assert r.n_violations_end == 0
  assert r.n_iterations == 0
  assert r.mean_shift == 0 and r.max_shift == 0
  assert (model.get_sites_cart() - sites_cart_start).norms().all_eq(0)
  assert model.get_restraints_manager() is grm

def perturb_sparse(model):
  # A stretched bond at the N-terminus and, at the C-terminus, OH of Tyr 7
  # pulled to 1.8 A from NE2 of Gln 5 (a clash and a stretched bond): the
  # peptide is a straight strand along a, the two ends are > 15 A apart.
  from scitbx import matrix
  move_atom(model, "C",  1, (0.30, 0.0, 0.0))
  sites_cart = model.get_sites_cart()
  oh = matrix.col(sites_cart[
    model.selection("resseq 7 and name OH").iselection()[0]])
  ne2 = matrix.col(sites_cart[
    model.selection("resseq 5 and name NE2").iselection()[0]])
  move_atom(model, "OH", 7, tuple(ne2 + (oh - ne2).normalize() * 1.8 - oh))

def exercise_sparse():
  """Few violations far apart: only their surroundings move."""
  model = get_model(pdb_str)
  grm = model.get_restraints_manager()
  perturb_sparse(model)
  sites_cart_start = model.get_sites_cart().deep_copy()
  v = violations(model)
  assert len(v.bonds) > 0, v.bonds
  assert len(v.clashes) > 0, v.clashes
  not_hd = ~model.get_hd_selection()
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_start == len(v.bonds) + len(v.clashes)
  assert r.n_violations_end == 0
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)
  assert r.max_shift <= 1.0 and r.mean_shift <= 0.3, (r.mean_shift, r.max_shift)
  # Residue 4 is more than 5 A from both violations: unchanged.
  far = residue_selection(model, [4]) & not_hd
  mean_far, max_far = shifts(model, sites_cart_start, far)
  assert max_far == 0, max_far
  # The ends moved.
  near = residue_selection(model, [1, 7]) & not_hd
  mean_near, max_near = shifts(model, sites_cart_start, near)
  assert max_near > 0.01, max_near
  # The restraints of the model are the ones it had.
  assert model.get_restraints_manager() is grm

def exercise_everywhere():
  """Violations throughout: the whole model moves."""
  random.seed(0)
  flex.set_random_seed(0)
  model = get_model(pdb_str)
  not_hd = ~model.get_hd_selection()
  sites_cart = model.get_sites_cart()
  n = sites_cart.size()
  noise = flex.vec3_double(flex.random_double(n*3)*0.3-0.15)
  noise.set_selected(~not_hd, (0.0, 0.0, 0.0))
  model.set_sites_cart(sites_cart + noise)
  sites_cart_start = model.get_sites_cart().deep_copy()
  v = violations(model)
  assert len(v.bonds) > 20, len(v.bonds)
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_end == 0
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)
  d = (model.get_sites_cart() - sites_cart_start).norms().select(not_hd)
  assert (d > 0.001).count(True) > 0.9 * d.size(), (d > 0.001).count(True)

def exercise_symmetry_clash():
  """Clashes with symmetry mates only (the whole model translated)."""
  model = get_model(pdb_str)
  model.set_sites_cart(model.get_sites_cart() + (-1.0, 0.0, 0.0))
  v = violations(model)
  assert len(v.bonds) == 0, v.bonds
  assert len(v.clashes) > 0
  for i, j, overlap, rt_mx in v.clashes:
    assert rt_mx is not None and not rt_mx.is_unit_mx(), rt_mx
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_start == len(v.clashes)
  assert r.n_violations_end == 0
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)

def exercise_mild():
  """Mild outliers (a 5 sigma bond, a 0.6 A overlap) are below the default
  thresholds: the model is not touched."""
  model = water_model(distance=2.2)
  move_atom(model, "C", 1, (0.12, 0.0, 0.0))
  sites_cart_start = model.get_sites_cart().deep_copy()
  grm = model.get_restraints_manager().geometry
  v = geometry_violations(grm, model.get_sites_cart(),
    bond_z_max=4.0, clash_overlap_max=0.4)
  assert len(v.bonds) == 2 and len(v.clashes) == 1, (v.bonds, v.clashes)
  assert max([z for i, j, z in v.bonds]) > 5, v.bonds
  assert v.clashes[0][2] > 0.5, v.clashes
  v = geometry_violations(grm, model.get_sites_cart(),
    bond_z_max=6.0, clash_overlap_max=1.0)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)
  r = model.regularize_geometry()
  assert not r.needed
  assert r.n_violations_start == 0
  assert (model.get_sites_cart() - sites_cart_start).norms().all_eq(0)

def exercise_force():
  """force=True minimizes a clean model within the shift budget."""
  model = get_model(pdb_str)
  sites_cart_start = model.get_sites_cart().deep_copy()
  r = model.regularize_geometry(force=True)
  assert not r.needed
  assert r.n_violations_start == 0
  assert r.n_violations_end == 0
  assert r.n_iterations > 0
  assert r.max_shift <= 1.0 and r.mean_shift <= 0.3, (r.mean_shift, r.max_shift)
  not_hd = ~model.get_hd_selection()
  mean_shift, max_shift = shifts(model, sites_cart_start, not_hd)
  assert max_shift > 0

def exercise_no_h():
  """Works without H atoms (no riding H)."""
  lines = [l for l in pdb_str.splitlines() if not l.endswith(" H")]
  model = get_model("\n".join(lines))
  assert not model.has_hd()
  perturb_sparse(model)
  v = violations(model)
  assert len(v.bonds) > 0
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_end == 0
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)

def water_model(distance=1.7):
  """The clean model in a P 1 box (no symmetry contacts) plus a water whose
  O is distance (A) from OE1 of Gln 5, a clash with the water O."""
  from scitbx import matrix
  pdb_str_box = pdb_str.replace(pdb_str.splitlines()[0],
    "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1")
  model = get_model(pdb_str_box, make_restraints=False)
  sites_cart = model.get_sites_cart()
  oe1 = matrix.col(sites_cart[
    model.selection("resseq 5 and name OE1").iselection()[0]])
  cd = matrix.col(sites_cart[
    model.selection("resseq 5 and name CD").iselection()[0]])
  d = (oe1 - cd).normalize()
  o = oe1 + distance * d
  h1 = o + 0.85 * d
  h2 = o + 0.85 * d.ortho().normalize()
  lines = []
  for name, site in [("O ", o), ("H1", h1), ("H2", h2)]:
    lines.append("HETATM  %3d  %-3s HOH A 201    %8.3f%8.3f%8.3f  1.00 20.00"
      "           %s" % (108 + len(lines), name, site[0], site[1], site[2],
      name[0]))
  return get_model(pdb_str_box.replace("END", "\n".join(lines) + "\nEND"))

def exercise_water():
  """Water O never moves (it would fly away), water H do: the clash with
  the water is resolved by the protein."""
  model = water_model()
  sites_cart_start = model.get_sites_cart().deep_copy()
  water_o = model.selection("water and not element H")
  assert water_o.count(True) == 1
  v = violations(model)
  assert len(v.clashes) > 0, v.clashes
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_end == 0
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)
  d = (model.get_sites_cart() - sites_cart_start).norms()
  assert d.select(water_o).all_eq(0)
  protein = ~model.selection("water") & ~model.get_hd_selection()
  assert flex.max(d.select(protein)) > 0.01

def water_pair_model(stretch_bond=False):
  """The clean model in a P 1 box, its non-H atoms shaken by 0.03 A (no
  violations, but not at the minimum of the restraints), plus two waters
  (O only) 1.6 A from each other and 3 A or more from OE1 of Gln 5: a
  clash that cannot be removed, as water O never move. stretch_bond: C of
  Gly 1 is moved by 0.3 A in addition, a bond outlier that can be
  removed."""
  from scitbx import matrix
  pdb_str_box = pdb_str.replace(pdb_str.splitlines()[0],
    "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1")
  model = get_model(pdb_str_box, make_restraints=False)
  sites_cart = model.get_sites_cart()
  oe1 = matrix.col(sites_cart[
    model.selection("resseq 5 and name OE1").iselection()[0]])
  cd = matrix.col(sites_cart[
    model.selection("resseq 5 and name CD").iselection()[0]])
  d = (oe1 - cd).normalize()
  lines = []
  for resseq, site in [(201, oe1 + 3.0 * d), (202, oe1 + 4.6 * d)]:
    lines.append("HETATM  %3d  O   HOH A %3d    %8.3f%8.3f%8.3f  1.00 20.00"
      "           O" % (108 + len(lines), resseq, site[0], site[1], site[2]))
  model = get_model(pdb_str_box.replace("END", "\n".join(lines) + "\nEND"))
  random.seed(0)
  flex.set_random_seed(0)
  sites_cart = model.get_sites_cart()
  shake = flex.vec3_double(flex.random_double(sites_cart.size() * 3) * 0.06
    - 0.03)
  free = ~model.selection("water") & ~model.get_hd_selection()
  shake.set_selected(~free, (0, 0, 0))
  model.set_sites_cart(sites_cart + shake)
  if(stretch_bond):
    move_atom(model, "C", 1, (0.30, 0.0, 0.0))
  return model

def exercise_unremovable():
  """The only violation cannot be removed (a clash of two waters): the
  non-H atoms do not move, and the H are put on their riding positions
  (HA of Gln 5 starts 0.22 A off)."""
  model = water_pair_model()
  move_atom(model, "HA", 5, (0.22, 0.0, 0.0))
  sites_cart_start = model.get_sites_cart().deep_copy()
  reference = model.deep_copy()
  reference.setup_riding_h_manager()
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 1, (v.bonds, v.clashes)
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_start == 1
  assert r.n_violations_end == 1
  assert r.mean_shift == 0 and r.max_shift == 0, (r.mean_shift, r.max_shift)
  d = (model.get_sites_cart() - sites_cart_start).norms()
  assert d.select(~model.get_hd_selection()).all_eq(0)
  riding = sites_cart_start.deep_copy()
  reference.get_riding_h_manager().idealize_riding_h_positions(
    sites_cart=riding)
  i_ha = model.selection("name HA and resseq 5").iselection()[0]
  assert (riding - sites_cart_start).norms()[i_ha] > 0.15
  d = (model.get_sites_cart() - riding).norms()
  assert d.select(model.get_hd_selection()).all_lt(1.e-3), flex.max(d)

def exercise_unremovable_made_smaller():
  """A violation that cannot be removed within the shift budget but gets
  smaller (O of Gly 1 pulled 1.6 A off along C-O, next to the clash of two
  waters): the step with the smallest violations is kept, not the start."""
  from scitbx import matrix
  model = water_pair_model()
  sites_cart = model.get_sites_cart()
  i_o = model.selection("resseq 1 and name O").iselection()[0]
  i_c = model.selection("resseq 1 and name C").iselection()[0]
  o, c = matrix.col(sites_cart[i_o]), matrix.col(sites_cart[i_c])
  sites_cart[i_o] = tuple(o + 1.6 * (o - c).normalize())
  model.set_sites_cart(sites_cart)
  v = violations(model)
  assert len(v.bonds) == 1 and len(v.clashes) == 1, (v.bonds, v.clashes)
  z_start = v.bonds[0][2]
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_start == 2 and r.n_violations_end == 2, r
  v = violations(model)
  assert len(v.bonds) == 1 and len(v.clashes) == 1, (v.bonds, v.clashes)
  assert v.bonds[0][2] < 0.6 * z_start, (v.bonds[0][2], z_start)
  assert r.max_shift > 0.5, r.max_shift

def exercise_partly_removable():
  """One violation can be removed (a stretched bond), one cannot (a clash
  of two waters): the model of the first step without the bond outlier is
  kept, not the one minimized further without reference restraints."""
  model = water_pair_model(stretch_bond=True)
  sites_cart_start = model.get_sites_cart().deep_copy()
  v = violations(model)
  assert len(v.bonds) > 0 and len(v.clashes) == 1, (v.bonds, v.clashes)
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_end == 1
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 1, (v.bonds, v.clashes)
  not_h = ~model.get_hd_selection()
  mean_shift, max_shift = shifts(model, sites_cart_start, not_h)
  assert max_shift > 0.01, max_shift
  # the residues far from the stretched bond stay close to where the shake
  # put them (0.006 and 0.04 A; 0.06 and 0.32 A if minimized to the end)
  far = residue_selection(model, [4, 5, 6, 7]) & not_h
  mean_far, max_far = shifts(model, sites_cart_start, far)
  assert mean_far < 0.02 and max_far < 0.1, (mean_far, max_far)

def exercise_no_restraints():
  """A model without restraints is regularized, and left without them."""
  model = get_model(pdb_str, make_restraints=False)
  assert model.get_restraints_manager() is None
  perturb_sparse(model)
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_end == 0
  assert model.get_restraints_manager() is None
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)

def zn_distances(model, names):
  atoms = model.get_atoms()
  zn = [a for a in atoms if a.element.strip().upper() == "ZN"]
  assert len(zn) == 1
  d = [(a.distance(zn[0]), a.name.strip()) for a in atoms]
  return [x[0] for x in d if x[1] in names and x[0] < 3]

def exercise_metal_coordination():
  """A collapsed bond to a metal (more than 0.5 A shorter than ideal) is a
  bond outlier: the Zn-S bonds of 1nlt are found and regularized to within
  0.2 A of the ideal 2.33 A."""
  model = get_model(pdb_str_zn)
  d = zn_distances(model, ["SG"])
  assert len(d) == 4 and max(d) < 1.5, d
  v = violations(model)
  assert len(v.bonds) == 4, v.bonds
  r = model.regularize_geometry()
  assert r.needed
  assert r.n_violations_start >= 4
  assert r.n_violations_end == 0
  d = zn_distances(model, ["SG"])
  assert min(d) > 2.13 and max(d) < 2.5, d
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)

def exercise_metal_coordination_untouched():
  """A bond to a metal many sigmas from the ideal length of the restraints
  but not collapsed is not an outlier: with the Zn of 3ks3 moved 0.35 A
  towards one His, that Zn-N bond is 7 sigma short of the ideal, and the
  site stays."""
  from cctbx.geometry_restraints.linking_class import linking_class
  model = get_model(pdb_str_zn_his)
  sites_cart_start = model.get_sites_cart().deep_copy()
  d = zn_distances(model, ["ND1", "NE2"])
  assert len(d) == 3 and 1.6 < min(d) < 1.75 and max(d) < 2.25, d
  metal = linking_class().get_origin_id('metal coordination')
  grm = model.get_restraints_manager().geometry
  bond_proxies = grm.pair_proxies(sites_cart=sites_cart_start).bond_proxies
  z = flex.sqrt(bond_proxies.residuals(sites_cart=sites_cart_start))
  z_metal = [z[k] for k, p in enumerate(bond_proxies.simple)
             if p.origin_id == metal]
  assert len(z_metal) == 3 and max(z_metal) > 6, z_metal
  v = violations(model)
  assert len(v.bonds) == 0 and len(v.clashes) == 0, (v.bonds, v.clashes)
  r = model.regularize_geometry()
  assert not r.needed
  assert (model.get_sites_cart() - sites_cart_start).norms().all_eq(0)

if (__name__ == "__main__"):
  exercise_clean()
  exercise_sparse()
  exercise_everywhere()
  exercise_symmetry_clash()
  exercise_mild()
  exercise_force()
  exercise_no_h()
  exercise_water()
  exercise_unremovable()
  exercise_unremovable_made_smaller()
  exercise_partly_removable()
  exercise_no_restraints()
  exercise_metal_coordination()
  exercise_metal_coordination_untouched()
  print("OK")
