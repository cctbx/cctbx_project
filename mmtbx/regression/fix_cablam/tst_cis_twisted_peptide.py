import time
import iotbx.pdb
import mmtbx.model
from libtbx.utils import null_out
from scitbx.matrix import rotate_point_around_axis
from mmtbx.building.cablam_idealization import cablam_idealization, master_phil

# ASN D 33 - GLN D 34 is cis (omega -4.1); GLN D 34 is a CaBLAM outlier.
pdb_str = """\
CRYST1  110.960  127.920  130.050  90.00  90.00  90.00 P 21 21 21
ATOM  17103  N   THR D  32      60.343  37.471  14.191  1.00100.80           N
ATOM  17104  CA  THR D  32      61.188  38.640  14.411  1.00104.88           C
ATOM  17105  C   THR D  32      61.573  38.694  15.885  1.00105.61           C
ATOM  17106  O   THR D  32      60.784  39.134  16.726  1.00105.39           O
ATOM  17117  N   ASN D  33      62.781  38.232  16.198  1.00107.72           N
ATOM  17118  CA  ASN D  33      63.314  38.312  17.551  1.00110.23           C
ATOM  17119  C   ASN D  33      63.975  39.686  17.800  1.00114.91           C
ATOM  17120  O   ASN D  33      63.488  40.446  18.634  1.00116.27           O
ATOM  17131  N   GLN D  34      65.048  40.033  17.083  1.00118.20           N
ATOM  17132  CA  GLN D  34      65.728  39.175  16.110  1.00118.54           C
ATOM  17133  C   GLN D  34      66.967  38.495  16.689  1.00122.88           C
ATOM  17134  O   GLN D  34      67.867  39.156  17.214  1.00127.86           O
ATOM  17135  CB  GLN D  34      66.057  39.896  14.796  1.00120.83           C
ATOM  17148  N   ASN D  35      66.991  37.168  16.601  1.00121.93           N
ATOM  17149  CA  ASN D  35      68.066  36.365  17.173  1.00127.32           C
ATOM  17150  C   ASN D  35      68.398  35.173  16.283  1.00128.75           C
ATOM  17151  O   ASN D  35      67.515  34.402  15.900  1.00124.17           O
ATOM  17162  N   THR D  36      69.680  35.030  15.962  1.00136.13           N
ATOM  17163  CA  THR D  36      70.147  33.959  15.084  1.00140.01           C
ATOM  17164  C   THR D  36      70.214  32.592  15.781  1.00142.51           C
ATOM  17165  O   THR D  36      70.407  31.567  15.122  1.00145.70           O
END
"""

def exercise(turn):
  """
  Turning residues 34-36 by 'turn' degrees about the C 33 - N 34 bond sets
  omega of the outlier's peptide: -4.1 (cis) for 0, 65.9 (twisted) for 70.
  Rotation about the CA-CA axis cannot make such a peptide trans; it moved
  N 34 by 2.1 A and inverted CA 34. The peptide must be left untouched.
  """
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=pdb_str),
    log         = null_out())
  atoms = model.get_hierarchy().atoms()
  c33, n34 = atoms[6].xyz, atoms[8].xyz # C of ASN 33, N of GLN 34
  for atom in atoms:
    if atom.parent().parent().resseq_as_int() >= 34:
      atom.set_xyz(rotate_point_around_axis(axis_point_1=c33,
        axis_point_2=n34, point=atom.xyz, angle=turn, deg=True))
  model.set_sites_cart_from_hierarchy()
  model.process(make_restraints=True)
  sites_start = model.get_sites_cart().deep_copy()
  ci = cablam_idealization(
    model  = model,
    params = master_phil.extract().cablam_idealization,
    log    = null_out())
  n_tried = ci.get_results().n_tried_residues
  assert n_tried == 0, (turn, n_tried)
  shift = (model.get_sites_cart() - sites_start).norms()
  assert shift.all_eq(0), (turn, list(shift))

def run():
  for turn in (0, 70):
    exercise(turn)

if (__name__ == "__main__"):
  t0 = time.time()
  run()
  print("OK. Time: %8.3f" % (time.time()-t0))
