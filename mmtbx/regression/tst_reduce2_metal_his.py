"""reduce2 Optimizer at His bound to metals. The ion lock-down removes the H of
a ring N bound to an ion also when no His Mover can be built (a ring atom in a
link, so that its H is not placed), if the other ring N keeps an H, is bound
to an ion or has a bond outside the ring.
Models: 1T69 (HDAC8 with SAHA), residues within 4 A of Zn A 378: His A 180
ND1 1.79 A from the Zn, CE1 2.18 A from SHH A 379 O2 (an automatic link, so
HE1 is not placed), and the same without ND1 and with the Zn 2.05 A out from
NE2; 6PW0, residues within 3 A of His A 284, whose NE2 is crosslinked to Tyr A
288 CE2 (1.42 A, an automatic link) and ND1 2.22 A from Cu A 617.
"""
from libtbx.utils import null_out
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2

pdb_1t69 = """\
CRYST1   80.761   80.761  105.615  90.00  90.00 120.00 P 31 2 1
ATOM      1  N   ASP A 178      24.325   0.902  -2.196  1.00 52.27           N
ATOM      2  CA  ASP A 178      24.876   0.888  -3.555  1.00 51.80           C
ATOM      3  C   ASP A 178      23.840   0.318  -4.513  1.00 52.41           C
ATOM      4  O   ASP A 178      23.037  -0.532  -4.135  1.00 52.75           O
ATOM      5  CB  ASP A 178      26.123  -0.009  -3.567  1.00 51.35           C
ATOM      6  CG  ASP A 178      26.774  -0.175  -4.960  1.00 49.36           C
ATOM      7  OD1 ASP A 178      28.013  -0.210  -4.978  1.00 47.76           O
ATOM      8  OD2 ASP A 178      26.183  -0.334  -6.056  1.00 44.58           O
ATOM      9  N   HIS A 180      24.048  -1.960  -6.611  1.00 55.35           N
ATOM     10  CA  HIS A 180      24.092  -3.415  -6.698  1.00 56.46           C
ATOM     11  C   HIS A 180      23.867  -4.076  -5.329  1.00 57.12           C
ATOM     12  O   HIS A 180      23.994  -3.424  -4.276  1.00 57.38           O
ATOM     13  CB  HIS A 180      25.432  -3.915  -7.276  1.00 56.59           C
ATOM     14  CG  HIS A 180      25.879  -3.219  -8.528  1.00 57.04           C
ATOM     15  ND1 HIS A 180      26.703  -2.114  -8.528  1.00 57.54           N
ATOM     16  CD2 HIS A 180      25.630  -3.499  -9.829  1.00 57.01           C
ATOM     17  CE1 HIS A 180      26.931  -1.738  -9.774  1.00 57.55           C
ATOM     18  NE2 HIS A 180      26.295  -2.565 -10.582  1.00 56.78           N
ATOM     19  N   ASP A 267      26.670   4.920  -7.458  1.00 58.93           N
ATOM     20  CA  ASP A 267      26.049   4.503  -8.723  1.00 58.74           C
ATOM     21  C   ASP A 267      24.499   4.518  -8.749  1.00 58.65           C
ATOM     22  O   ASP A 267      23.888   4.104  -9.729  1.00 58.82           O
ATOM     23  CB  ASP A 267      26.597   3.133  -9.151  1.00 58.59           C
ATOM     24  CG  ASP A 267      26.646   2.136  -8.008  1.00 58.21           C
ATOM     25  OD1 ASP A 267      26.009   2.373  -6.967  1.00 57.86           O
ATOM     26  OD2 ASP A 267      27.280   1.069  -8.066  1.00 59.19           O
ATOM     27  N   GLY A 304      30.298   1.775  -5.543  1.00 51.38           N
ATOM     28  CA  GLY A 304      30.168   2.091  -6.952  1.00 51.43           C
ATOM     29  C   GLY A 304      30.176   3.596  -7.106  1.00 51.40           C
ATOM     30  O   GLY A 304      29.790   4.303  -6.174  1.00 50.94           O
TER
HETATM   31 ZN    ZN A 378      27.517  -0.780  -7.657  1.00 50.42          ZN
HETATM   32  C1  SHH A 379      29.499  -2.209  -8.423  1.00 71.70           C
HETATM   33  C10 SHH A 379      29.957  -1.904 -18.404  1.00 74.01           C
HETATM   34  C11 SHH A 379      30.712  -1.244 -19.373  1.00 73.75           C
HETATM   35  C12 SHH A 379      31.977  -1.731 -19.703  1.00 74.63           C
HETATM   36  C13 SHH A 379      32.483  -2.878 -19.069  1.00 74.80           C
HETATM   37  C14 SHH A 379      31.729  -3.542 -18.101  1.00 73.59           C
HETATM   38  C2  SHH A 379      30.526  -3.079  -9.124  1.00 71.82           C
HETATM   39  C3  SHH A 379      30.229  -3.156 -10.617  1.00 72.15           C
HETATM   40  C4  SHH A 379      30.186  -4.583 -11.148  1.00 72.15           C
HETATM   41  C5  SHH A 379      29.016  -4.724 -12.115  1.00 72.63           C
HETATM   42  C6  SHH A 379      29.448  -5.172 -13.505  1.00 72.54           C
HETATM   43  C7  SHH A 379      29.148  -4.095 -14.538  1.00 72.73           C
HETATM   44  C8  SHH A 379      30.086  -4.253 -15.711  1.00 74.00           C
HETATM   45  C9  SHH A 379      30.466  -3.043 -17.761  1.00 74.37           C
HETATM   46  N1  SHH A 379      29.262  -2.508  -7.160  1.00 71.79           N
HETATM   47  N2  SHH A 379      29.683  -3.643 -16.831  1.00 74.85           N
HETATM   48  O1  SHH A 379      28.117  -2.383  -6.717  1.00 71.87           O
HETATM   49  O2  SHH A 379      28.907  -1.285  -8.966  1.00 70.89           O
HETATM   50  O3  SHH A 379      31.107  -4.924 -15.622  1.00 74.06           O
END
"""

pdb_6pw0 = """\
CRYST1  124.905  131.477  176.601  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   GLY A 283       2.158 -23.592  22.695  1.00 43.97           N
ATOM      2  CA  GLY A 283       1.527 -24.638  21.910  1.00 36.26           C
ATOM      3  C   GLY A 283       0.317 -25.262  22.569  1.00 36.63           C
ATOM      4  O   GLY A 283      -0.651 -25.617  21.888  1.00 38.07           O
ATOM      5  N   HIS A 284       0.361 -25.460  23.892  1.00 38.97           N
ATOM      6  CA  HIS A 284      -0.890 -26.007  24.407  1.00 38.84           C
ATOM      7  C   HIS A 284      -1.977 -24.933  24.506  1.00 40.83           C
ATOM      8  O   HIS A 284      -3.102 -25.188  24.059  1.00 41.06           O
ATOM      9  CB  HIS A 284      -0.792 -26.692  25.768  1.00 34.31           C
ATOM     10  CG  HIS A 284      -2.129 -27.209  26.216  1.00 38.28           C
ATOM     11  ND1 HIS A 284      -2.545 -28.498  25.970  1.00 41.24           N
ATOM     12  CD2 HIS A 284      -3.190 -26.575  26.768  1.00 38.03           C
ATOM     13  CE1 HIS A 284      -3.779 -28.657  26.408  1.00 39.76           C
ATOM     14  NE2 HIS A 284      -4.202 -27.501  26.885  1.00 47.41           N
ATOM     15  N   PRO A 285      -1.718 -23.745  25.086  1.00 43.13           N
ATOM     16  CA  PRO A 285      -2.751 -22.693  25.047  1.00 40.78           C
ATOM     17  C   PRO A 285      -3.381 -22.531  23.680  1.00 38.41           C
ATOM     18  O   PRO A 285      -4.585 -22.264  23.596  1.00 39.68           O
ATOM     19  CB  PRO A 285      -1.975 -21.429  25.463  1.00 40.79           C
ATOM     20  CG  PRO A 285      -0.928 -21.929  26.373  1.00 35.86           C
ATOM     21  CD  PRO A 285      -0.523 -23.288  25.830  1.00 39.70           C
ATOM     22  N   GLU A 286      -2.603 -22.730  22.607  1.00 36.15           N
ATOM     23  CA  GLU A 286      -3.115 -22.578  21.248  1.00 38.27           C
ATOM     24  C   GLU A 286      -4.362 -23.422  21.008  1.00 39.27           C
ATOM     25  O   GLU A 286      -5.283 -22.987  20.308  1.00 36.97           O
ATOM     26  CB  GLU A 286      -2.028 -22.938  20.234  1.00 36.64           C
ATOM     27  CG  GLU A 286      -2.561 -23.499  18.935  1.00 34.96           C
ATOM     28  CD  GLU A 286      -2.843 -22.443  17.870  1.00 40.64           C
ATOM     29  OE1 GLU A 286      -2.620 -21.232  18.116  1.00 32.96           O
ATOM     30  OE2 GLU A 286      -3.303 -22.840  16.775  1.00 41.78           O
ATOM     31  N   VAL A 287      -4.415 -24.632  21.575  1.00 34.60           N
ATOM     32  CA  VAL A 287      -5.549 -25.496  21.272  1.00 37.31           C
ATOM     33  C   VAL A 287      -6.761 -25.101  22.105  1.00 42.26           C
ATOM     34  O   VAL A 287      -7.904 -25.334  21.694  1.00 36.89           O
ATOM     35  CB  VAL A 287      -5.193 -26.987  21.461  1.00 39.64           C
ATOM     36  CG1 VAL A 287      -3.856 -27.329  20.813  1.00 36.85           C
ATOM     37  CG2 VAL A 287      -5.259 -27.427  22.934  1.00 32.36           C
ATOM     38  N   TYR A 288      -6.548 -24.475  23.265  1.00 44.67           N
ATOM     39  CA  TYR A 288      -7.678 -23.961  24.023  1.00 38.12           C
ATOM     40  C   TYR A 288      -8.137 -22.617  23.471  1.00 38.96           C
ATOM     41  O   TYR A 288      -9.329 -22.284  23.552  1.00 38.30           O
ATOM     42  CB  TYR A 288      -7.300 -23.916  25.503  1.00 37.83           C
ATOM     43  CG  TYR A 288      -7.048 -25.317  26.004  1.00 40.02           C
ATOM     44  CD1 TYR A 288      -8.112 -26.163  26.295  1.00 37.77           C
ATOM     45  CD2 TYR A 288      -5.754 -25.828  26.100  1.00 33.10           C
ATOM     46  CE1 TYR A 288      -7.897 -27.463  26.716  1.00 37.14           C
ATOM     47  CE2 TYR A 288      -5.522 -27.137  26.520  1.00 34.44           C
ATOM     48  CZ  TYR A 288      -6.596 -27.946  26.823  1.00 37.33           C
ATOM     49  OH  TYR A 288      -6.393 -29.240  27.244  1.00 39.25           O
TER
HETATM   50 CU    CU A 617      -1.040 -29.779  24.958  1.00 38.43          CU
END
"""

RING_H = ('HD1', 'HE2', 'HE1', 'HD2')

def ring_h(prefix, pdb_str, chain, resseq, element, args=()):
  '''reduce2 on a model string; returns {ring H name: distance to the metal}
  for His chain resseq, the description and the model'''
  fn = f'{prefix}_in.pdb'
  with open(fn, 'w') as f:
    f.write(pdb_str)
  result = run_program(program_class=reduce2.Program, logger=null_out(),
    args=[fn, f'output.filename={prefix}_out.pdb', '--overwrite'] + list(args))
  hierarchy = result.model.get_hierarchy()
  metal = [a for a in hierarchy.atoms() if a.element.strip().upper() == element]
  assert len(metal) == 1, (element, len(metal))
  distances = {}
  for a in hierarchy.atoms():
    rg = a.parent().parent()
    if (a.parent().resname == 'HIS' and rg.parent().id.strip() == chain and
        rg.resseq.strip() == resseq and a.name.strip() in RING_H):
      distances[a.name.strip()] = a.distance(metal[0])
  return distances, result.description, result.model

def ring_nh(distances):
  '''the names of the ring N-H, sorted'''
  return sorted(n for n in distances if n in ('HD1', 'HE2'))

def test_1t69_his_without_mover():
  '''His A 180, with no Mover (HE1 not placed), loses HD1 to the ion
  lock-down and keeps HE2, with flips off (the default) and on. With
  approach=optimize and HD1 its one ring H, it keeps HD1. Without ND1 and
  with the Zn on NE2, it keeps HE2, with flips off and on'''
  for args in ([], ['add_flip_movers=True']):
    distances, description, model = ring_h('tst_reduce2_metal_his_1t69',
      pdb_1t69, 'A', '180', 'ZN', args)
    assert ring_nh(distances) == ['HE2'], (args, distances)
    assert 'Did not add MoverHisFlip to chain A HIS 180' in description, (
      args, description)
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_place',
    pdb_1t69, 'A', '180', 'ZN', ['approach=place'])
  assert ring_nh(distances) == ['HD1', 'HE2'], distances
  keep = model.get_hierarchy().atom_selection_cache().selection(
    'not (resname HIS and resseq 180 and name HE2)')
  assert keep.count(False) == 1, keep.count(False)
  hd1_only = model.select(keep).model_as_pdb()
  distances, description, model = ring_h('tst_reduce2_metal_his_1t69_hd1',
    hd1_only, 'A', '180', 'ZN', ['approach=optimize'])
  assert ring_nh(distances) == ['HD1'], distances
  nd1 = [l for l in pdb_1t69.splitlines(True) if ' ND1 HIS A 180' in l]
  zn = [l for l in pdb_1t69.splitlines(True) if 'ZN A 378' in l]
  assert len(nd1) == 1 and len(zn) == 1, (nd1, zn)
  pdb_no_nd1 = pdb_1t69.replace(nd1[0], '').replace(zn[0],
    zn[0][:30] + '  26.308  -2.453 -12.629' + zn[0][54:])
  for args in ([], ['add_flip_movers=True']):
    distances, description, model = ring_h('tst_reduce2_metal_his_1t69_no_nd1',
      pdb_no_nd1, 'A', '180', 'ZN', args)
    assert ring_nh(distances) == ['HE2'], (args, distances)

def test_6pw0_crosslinked_his():
  '''His A 284, with no Mover, loses HD1 to the ion lock-down; its NE2 has
  the crosslink and no H, so the ring keeps no N-H'''
  distances, description, model = ring_h('tst_reduce2_metal_his_6pw0',
    pdb_6pw0, 'A', '284', 'CU')
  assert ring_nh(distances) == [], distances
  assert 'Did not add MoverHisFlip to chain A HIS 284' in description, (
    description)

if __name__ == '__main__':
  test_1t69_his_without_mover()
  test_6pw0_crosslinked_his()
  print('OK')
