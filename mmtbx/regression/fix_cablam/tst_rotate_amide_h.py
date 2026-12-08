import time
import iotbx.pdb
import mmtbx.model
from scitbx import matrix
from libtbx.utils import null_out
from mmtbx.building.cablam_idealization import cablam_idealization, master_phil

pdb_str = """\
CRYST1  110.960  127.920  130.050  90.00  90.00  90.00 P 21 21 21
ATOM  20132  N   MET D 233      28.614  39.696  43.507  1.00107.04           N
ATOM  20133  CA  MET D 233      29.599  40.178  44.484  1.00107.56           C
ATOM  20134  C   MET D 233      29.043  41.289  45.377  1.00111.43           C
ATOM  20135  O   MET D 233      29.264  41.285  46.592  1.00112.35           O
ATOM  20140  H   MET D 233      28.825  39.883  42.695  1.00107.04           H
ATOM  20141  HA  MET D 233      29.835  39.428  45.052  1.00107.56           H
ATOM  20149  N   HIS D 234      28.331  42.236  44.767  1.00114.19           N
ATOM  20150  CA  HIS D 234      27.684  43.327  45.500  1.00118.51           C
ATOM  20151  C   HIS D 234      26.390  42.866  46.180  1.00119.79           C
ATOM  20152  O   HIS D 234      25.797  43.603  46.973  1.00123.43           O
ATOM  20159  H   HIS D 234      28.205  42.271  43.917  1.00114.19           H
ATOM  20160  HA  HIS D 234      28.283  43.626  46.202  1.00118.51           H
ATOM  20167  N   GLY D 235      25.932  41.692  45.757  1.00117.21           N
ATOM  20168  CA  GLY D 235      24.852  40.955  46.379  1.00117.74           C
ATOM  20169  C   GLY D 235      25.272  40.446  47.742  1.00116.90           C
ATOM  20170  O   GLY D 235      24.489  40.415  48.689  1.00119.05           O
ATOM  20171  H   GLY D 235      26.252  41.282  45.072  1.00117.21           H
ATOM  20172  HA2 GLY D 235      24.079  41.532  46.484  1.00117.74           H
ATOM  20173  HA3 GLY D 235      24.608  40.198  45.823  1.00117.74           H
ATOM  20174  N   GLY D 236      26.533  40.030  47.820  1.00114.11           N
ATOM  20175  CA  GLY D 236      27.089  39.409  49.007  1.00113.34           C
ATOM  20176  C   GLY D 236      27.064  37.896  48.888  1.00110.11           C
ATOM  20177  O   GLY D 236      26.160  37.230  49.392  1.00110.56           O
ATOM  20178  H   GLY D 236      27.100  40.100  47.177  1.00114.11           H
ATOM  20179  HA2 GLY D 236      28.007  39.698  49.127  1.00113.34           H
ATOM  20180  HA3 GLY D 236      26.572  39.670  49.785  1.00113.34           H
ATOM  20181  N   ALA D 237      28.067  37.359  48.199  1.00107.15           N
ATOM  20182  CA  ALA D 237      28.192  35.922  47.976  1.00104.31           C
ATOM  20183  C   ALA D 237      29.657  35.502  47.857  1.00102.26           C
ATOM  20184  O   ALA D 237      30.523  36.329  47.589  1.00102.63           O
ATOM  20186  H   ALA D 237      28.702  37.816  47.842  1.00107.15           H
ATOM  20187  HA  ALA D 237      27.813  35.455  48.737  1.00104.31           H
ATOM  20191  N   ASN D 238      29.931  34.217  48.059  1.00100.52           N
ATOM  20192  CA  ASN D 238      31.295  33.697  47.975  1.00 99.09           C
ATOM  20193  C   ASN D 238      31.561  32.958  46.663  1.00 96.52           C
ATOM  20194  O   ASN D 238      30.793  32.083  46.269  1.00 95.64           O
ATOM  20199  H   ASN D 238      29.341  33.620  48.248  1.00100.52           H
ATOM  20200  HA  ASN D 238      31.905  34.451  48.010  1.00 99.09           H
END
"""

def run():
  """
  CaBLAM rotates the GLY D 235 - GLY D 236 peptide by 180 degrees. The amide
  H of GLY D 236 belongs to that peptide and must turn with it, keeping its
  distances to N 236 and C 235. Every other atom, including the amide H of
  GLY D 235 and the HA atoms, must stay put.
  """
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=pdb_str),
    log         = null_out())
  model.process(make_restraints=True)
  labels = [a.id_str() for a in model.get_hierarchy().atoms()]
  i_c, i_n, i_h = [labels.index(l) for l in (
    'pdb=" C   GLY D 235 "', 'pdb=" N   GLY D 236 "',
    'pdb=" H   GLY D 236 "')]
  sites_start = model.get_sites_cart().deep_copy()
  ci = cablam_idealization(
    model  = model,
    params = master_phil.extract().cablam_idealization,
    log    = null_out())
  n_rotated = ci.get_results().n_rotated_residues
  assert n_rotated == 1, n_rotated
  sites = model.get_sites_cart()
  moved = [labels[i] for i in ((sites - sites_start).norms() > 1.e-3)
    .iselection()]
  assert moved == ['pdb=" C   GLY D 235 "', 'pdb=" O   GLY D 235 "',
    'pdb=" N   GLY D 236 "', 'pdb=" H   GLY D 236 "'], moved
  for i, j in ((i_n, i_h), (i_c, i_h)):
    d_start = (matrix.col(sites_start[i]) - matrix.col(sites_start[j])).length()
    d = (matrix.col(sites[i]) - matrix.col(sites[j])).length()
    assert abs(d - d_start) < 1.e-3, (labels[i], labels[j], d_start, d)

if (__name__ == "__main__"):
  t0 = time.time()
  run()
  print("OK. Time: %8.3f" % (time.time()-t0))
