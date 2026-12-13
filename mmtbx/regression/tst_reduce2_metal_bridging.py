"""reduce2 placement at O-H bridging two metals: an O-H whose O has one heavy
neighbour, a C or N, and is bound to two metals that coexist (blank or the
same altloc), neither alkali nor alkaline-earth (Mg counts for a phenol, enol
or N-OH, not for an alcohol), is taken as deprotonated, and reduce2 does not
build its H. A phenol, enol or N-OH O counts as bound within the acid window,
an alcohol O within the shorter one. Ca does not count, nor do alternate
positions of one metal. The bridge decides before the phenol and alcohol
rules, and an H that more than one rule judges is listed once.
Models: 8U7C, bis-tris D 207 with Tb D 202 (O4 2.21 A) and Er D 203 (O4
2.45 A, also O3 and O6); the same with Ca in place of Tb, with Er in altlocs
A and B at the Er and Tb positions, with Mg at the Tb position and on the
O4-Er line 2.10 A from O4, and at occupancy 0.70 with Tb in altlocs A and B
and Er in A and C; 6LZB, hydroxamate EYF A 403 with Co A 401 and
A 402 (O1 1.91 and 1.99 A), and the same with Fe; 3OYA, raltegravir RLT
A 398 with Mg A 396 and A 397 (OAH 2.26 and 2.03 A); 3S3M, dolutegravir DLU
A 398 with Mg A 396 and A 397 (OAE 1.95 and 2.33 A); 3L2T, raltegravir RLT
A 397 with Mg A 394 and A 395 (OAH 2.40 and 2.38 A); the 8U7C bis-tris with
Zn 2.10 A from O4 towards Tb and 2.30 A towards Er.
"""
from libtbx.utils import null_out
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2

pdb_8u7c = """\
CRYST1   37.514   40.892   50.150  92.62 106.14  98.87 P 1
HETATM 2307 TB    TB D 202       0.674  -0.668  -3.282  1.00 11.25          TB
HETATM 2308 ER   ER3 D 203      -0.352   0.798  -0.090  1.00 13.75          ER
HETATM 2330  N   BTB D 207      -0.304  -1.353   1.562  1.00  9.92           N
HETATM 2331  C1  BTB D 207       1.484  -3.198   1.769  1.00 11.03           C
HETATM 2332  C2  BTB D 207       1.055  -1.857   1.140  1.00  6.60           C
HETATM 2333  C3  BTB D 207       2.171  -0.798   1.403  1.00 11.00           C
HETATM 2334  C4  BTB D 207       1.063  -2.214  -0.328  1.00  8.09           C
HETATM 2335  C5  BTB D 207      -0.373  -0.766   2.931  1.00 12.64           C
HETATM 2336  C6  BTB D 207      -1.418   0.349   3.003  1.00 12.15           C
HETATM 2337  C7  BTB D 207      -1.370  -2.312   1.265  1.00 11.46           C
HETATM 2338  C8  BTB D 207      -2.353  -1.933   0.120  1.00 14.30           C
HETATM 2339  O1  BTB D 207       1.475  -3.088   3.181  1.00 16.04           O
HETATM 2340  O3  BTB D 207       1.824   0.527   1.045  1.00 11.81           O
HETATM 2341  O4  BTB D 207       0.634  -1.185  -1.135  1.00  8.52           O
HETATM 2342  O6  BTB D 207      -0.965   1.488   2.312  1.00 12.43           O
HETATM 2343  O8  BTB D 207      -2.446  -0.555  -0.164  1.00 15.12           O
END
"""

pdb_6lzb = """\
CRYST1   47.573   77.251   48.623  90.00  91.54  90.00 P 1 21 1
HETATM 2456 CO    CO A 401       0.630   0.402  12.184  1.00 16.09          CO
HETATM 2457 CO    CO A 402      -0.179  -0.701  15.125  1.00 12.80          CO
HETATM 2458  N   EYF A 403       0.789  -2.272  13.738  0.80 35.08           N
HETATM 2459  C   EYF A 403       0.718  -2.919  12.676  0.80 29.10           C
HETATM 2460  O   EYF A 403       0.804  -2.193  11.716  0.80 24.50           O
HETATM 2461  C1  EYF A 403       0.593  -4.418  12.484  0.80 30.77           C
HETATM 2462  C10 EYF A 403       4.195 -10.352  11.745  0.80 35.87           C
HETATM 2463  C11 EYF A 403       2.924  -9.788  11.789  0.80 31.05           C
HETATM 2464  C12 EYF A 403      -0.433  -8.758  12.698  0.80 28.23           C
HETATM 2465  C13 EYF A 403      -0.838  -7.633  13.210  0.80 26.04           C
HETATM 2466  C14 EYF A 403      -0.152  -6.663  12.779  0.80 25.90           C
HETATM 2467  C15 EYF A 403      -0.124  -5.348  13.265  0.80 27.35           C
HETATM 2468  C2  EYF A 403       1.262  -4.898  11.319  0.80 28.72           C
HETATM 2469  C3  EYF A 403       0.601  -7.112  11.628  0.80 29.07           C
HETATM 2470  C4  EYF A 403       0.770  -9.311  10.571  0.80 35.06           C
HETATM 2471  C5  EYF A 403       2.124  -9.882  10.663  0.80 34.57           C
HETATM 2472  C6  EYF A 403       2.556 -10.493   9.473  0.80 41.85           C
HETATM 2473  C7  EYF A 403       3.843 -11.035   9.413  0.80 48.39           C
HETATM 2474  C8  EYF A 403       3.648 -12.939   7.945  0.80 56.23           C
HETATM 2475  C9  EYF A 403       4.651 -10.971  10.560  0.80 41.23           C
HETATM 2476  N1  EYF A 403       1.307  -6.194  10.919  0.80 32.36           N
HETATM 2477  N2  EYF A 403       0.314  -8.417  11.592  0.80 33.14           N
HETATM 2478  O1  EYF A 403       0.989  -0.914  13.525  0.80 16.59           O
HETATM 2479  O2  EYF A 403       4.234 -11.665   8.252  0.80 51.44           O
END
"""

pdb_3oya = """\
CRYST1  159.755  159.755  124.139  90.00  90.00  90.00 P 41 21 2
HETATM 5120 MG    MG A 396     -36.286  30.272 -15.946  1.00 38.40          MG
HETATM 5121 MG    MG A 397     -35.946  33.943 -16.964  1.00 35.95          MG
HETATM 5122  CAA RLT A 398     -41.965  23.676 -19.541  1.00 57.66           C
HETATM 5123  CAB RLT A 398     -36.936  27.759 -19.638  1.00 42.38           C
HETATM 5124  CAC RLT A 398     -38.644  30.211 -22.994  1.00 39.15           C
HETATM 5125  CAD RLT A 398     -36.448  28.947 -23.079  1.00 38.33           C
HETATM 5126  CAJ RLT A 398     -39.262  37.689 -19.692  1.00 30.19           C
HETATM 5127  CAK RLT A 398     -39.937  37.354 -21.997  1.00 28.87           C
HETATM 5128  CAL RLT A 398     -38.178  36.846 -19.914  1.00 30.86           C
HETATM 5129  CAM RLT A 398     -38.856  36.519 -22.233  1.00 26.15           C
HETATM 5130  CAN RLT A 398     -36.798  35.376 -21.431  1.00 30.14           C
HETATM 5131  CAU RLT A 398     -36.844  33.508 -19.843  1.00 38.32           C
HETATM 5132  CAV RLT A 398     -39.486  27.969 -20.958  1.00 50.14           C
HETATM 5133  CAW RLT A 398     -40.979  24.779 -20.026  1.00 56.04           C
HETATM 5134  CAX RLT A 398     -40.147  37.923 -20.740  1.00 30.75           C
HETATM 5135  CAY RLT A 398     -37.992  36.261 -21.184  1.00 30.00           C
HETATM 5136  CAZ RLT A 398     -36.618  31.318 -18.560  1.00 40.43           C
HETATM 5137  CBA RLT A 398     -39.971  26.550 -20.621  1.00 52.81           C
HETATM 5138  CBB RLT A 398     -36.956  31.989 -19.750  1.00 39.95           C
HETATM 5139  CBC RLT A 398     -37.279  29.973 -20.908  1.00 41.25           C
HETATM 5140  CBD RLT A 398     -36.630  29.926 -18.540  1.00 41.26           C
HETATM 5141  CBF RLT A 398     -37.695  29.275 -22.226  1.00 42.54           C
HETATM 5142  FAI RLT A 398     -41.208  38.736 -20.549  1.00 35.05           F
HETATM 5143  NAO RLT A 398     -39.757  24.461 -20.455  1.00 55.96           N
HETATM 5144  NAP RLT A 398     -39.171  25.497 -20.793  1.00 55.40           N
HETATM 5145  NAQ RLT A 398     -37.276  31.313 -20.870  1.00 39.80           N
HETATM 5146  NAR RLT A 398     -37.037  33.985 -21.075  1.00 35.48           N
HETATM 5147  NAS RLT A 398     -38.431  28.027 -21.812  1.00 46.19           N
HETATM 5148  NBE RLT A 398     -36.950  29.241 -19.723  1.00 41.57           N
HETATM 5149  OAE RLT A 398     -36.229  34.125 -18.968  1.00 37.55           O
HETATM 5150  OAF RLT A 398     -40.005  28.941 -20.412  1.00 52.45           O
HETATM 5151  OAG RLT A 398     -36.346  29.303 -17.505  1.00 39.74           O
HETATM 5152  OAH RLT A 398     -36.291  31.991 -17.408  1.00 38.83           O
HETATM 5153  OAT RLT A 398     -41.182  26.153 -20.099  1.00 52.90           O
END
"""

pdb_3s3m = """\
CRYST1  160.140  160.140  123.430  90.00  90.00  90.00 P 41 21 2
HETATM 5145 MG    MG A 396     -36.722  30.668 -15.949  1.00 43.50          MG
HETATM 5146 MG    MG A 397     -36.397  34.266 -16.919  1.00 39.65          MG
HETATM 5147  CAA DLU A 398     -36.297  25.882 -19.405  1.00 40.35           C
HETATM 5148  CAH DLU A 398     -41.136  38.195 -22.507  1.00 36.67           C
HETATM 5149  CAI DLU A 398     -39.929  37.522 -22.765  1.00 36.63           C
HETATM 5150  CAJ DLU A 398     -40.515  38.455 -20.172  1.00 38.03           C
HETATM 5151  CAK DLU A 398     -37.454  31.798 -21.420  1.00 40.78           C
HETATM 5152  CAL DLU A 398     -39.322  26.742 -20.076  1.00 44.51           C
HETATM 5153  CAM DLU A 398     -38.664  26.431 -18.708  1.00 44.14           C
HETATM 5154  CAN DLU A 398     -37.755  36.576 -22.047  1.00 36.07           C
HETATM 5155  CAO DLU A 398     -37.292  29.367 -21.513  1.00 42.42           C
HETATM 5156  CAR DLU A 398     -37.642  34.237 -21.659  1.00 40.60           C
HETATM 5157  CAS DLU A 398     -36.765  29.427 -18.646  1.00 44.49           C
HETATM 5158  CAT DLU A 398     -41.405  38.652 -21.210  1.00 39.32           C
HETATM 5159  CAU DLU A 398     -39.334  37.789 -20.431  1.00 39.66           C
HETATM 5160  CAV DLU A 398     -39.035  37.299 -21.721  1.00 37.78           C
HETATM 5161  CAW DLU A 398     -36.871  31.903 -18.704  1.00 42.18           C
HETATM 5162  CAX DLU A 398     -37.383  33.019 -20.792  1.00 41.09           C
HETATM 5163  CAY DLU A 398     -36.929  30.647 -19.334  1.00 43.05           C
HETATM 5164  CAZ DLU A 398     -37.085  33.091 -19.433  1.00 43.02           C
HETATM 5165  CBA DLU A 398     -37.193  26.899 -18.671  1.00 43.78           C
HETATM 5166  CBB DLU A 398     -37.635  28.181 -20.714  1.00 43.17           C
HETATM 5167  FAF DLU A 398     -42.530  39.324 -20.921  1.00 42.95           F
HETATM 5168  FAG DLU A 398     -38.472  37.616 -19.409  1.00 42.76           F
HETATM 5169  NAP DLU A 398     -37.477  35.460 -21.152  1.00 37.58           N
HETATM 5170  NBC DLU A 398     -37.167  28.217 -19.309  1.00 44.19           N
HETATM 5171  NBD DLU A 398     -37.234  30.617 -20.718  1.00 43.11           N
HETATM 5172  OAB DLU A 398     -38.071  34.046 -22.788  1.00 40.42           O
HETATM 5173  OAC DLU A 398     -36.444  29.397 -17.448  1.00 44.06           O
HETATM 5174  OAD DLU A 398     -37.025  34.206 -18.897  1.00 41.96           O
HETATM 5175  OAE DLU A 398     -36.587  31.992 -17.381  1.00 41.81           O
HETATM 5176  OAQ DLU A 398     -39.075  28.070 -20.606  1.00 44.77           O
END
"""

pdb_3l2t = """\
CRYST1  157.910  157.910  124.450  90.00  90.00  90.00 P 41 21 2
HETATM 4897 MG    MG A 394     -35.529  29.427 -15.671  1.00 49.16          MG
HETATM 4898 MG    MG A 395     -34.784  33.408 -17.021  1.00 44.28          MG
HETATM 4900  CAA RLT A 397     -41.777  23.422 -19.563  1.00 76.40           C
HETATM 4901  CAB RLT A 397     -36.627  27.309 -19.717  1.00 52.96           C
HETATM 4902  CAC RLT A 397     -38.253  29.880 -23.082  1.00 44.49           C
HETATM 4903  CAD RLT A 397     -36.082  28.644 -23.206  1.00 49.97           C
HETATM 4904  CAJ RLT A 397     -39.680  36.769 -22.081  1.00 45.02           C
HETATM 4905  CAK RLT A 397     -38.918  37.358 -19.850  1.00 46.46           C
HETATM 4906  CAL RLT A 397     -38.539  35.966 -22.213  1.00 43.99           C
HETATM 4907  CAM RLT A 397     -37.785  36.554 -19.995  1.00 44.49           C
HETATM 4908  CAN RLT A 397     -36.393  34.975 -21.393  1.00 41.96           C
HETATM 4909  CAU RLT A 397     -36.379  33.067 -19.671  1.00 47.11           C
HETATM 4910  CAV RLT A 397     -39.070  27.560 -21.113  1.00 64.85           C
HETATM 4911  CAW RLT A 397     -40.704  24.415 -20.129  1.00 74.81           C
HETATM 4912  CAX RLT A 397     -39.863  37.466 -20.887  1.00 48.04           C
HETATM 4913  CAY RLT A 397     -37.605  35.855 -21.194  1.00 43.91           C
HETATM 4914  CAZ RLT A 397     -36.138  30.788 -18.481  1.00 52.82           C
HETATM 4915  CBA RLT A 397     -39.588  26.122 -20.768  1.00 69.56           C
HETATM 4916  CBB RLT A 397     -36.436  31.532 -19.646  1.00 49.25           C
HETATM 4917  CBC RLT A 397     -36.882  29.575 -20.949  1.00 50.63           C
HETATM 4918  CBD RLT A 397     -36.221  29.422 -18.576  1.00 54.19           C
HETATM 4919  CBF RLT A 397     -37.296  28.946 -22.329  1.00 51.66           C
HETATM 4920  FAI RLT A 397     -40.957  38.250 -20.731  1.00 50.98           F
HETATM 4921  NAO RLT A 397     -39.537  23.984 -20.630  1.00 72.28           N
HETATM 4922  NAP RLT A 397     -38.895  24.980 -20.999  1.00 72.67           N
HETATM 4923  NAQ RLT A 397     -36.786  30.908 -20.800  1.00 49.77           N
HETATM 4924  NAR RLT A 397     -36.426  33.574 -20.939  1.00 45.79           N
HETATM 4925  NAS RLT A 397     -37.938  27.655 -21.899  1.00 57.89           N
HETATM 4926  NBE RLT A 397     -36.588  28.791 -19.791  1.00 52.25           N
HETATM 4927  OAE RLT A 397     -36.294  33.708 -18.628  1.00 42.85           O
HETATM 4928  OAF RLT A 397     -39.691  28.529 -20.670  1.00 63.84           O
HETATM 4929  OAG RLT A 397     -35.958  28.788 -17.548  1.00 55.60           O
HETATM 4930  OAH RLT A 397     -35.766  31.244 -17.222  1.00 53.04           O
HETATM 4931  OAT RLT A 397     -40.791  25.813 -20.194  1.00 71.58           O
END
"""

NOT_PLACED = ('Hydroxyl H not placed: the O bridges two metals, taken as '
  'deprotonated')
UNRESOLVED = ('Hydroxyl H placed at bridging metal sites with unresolved '
  'protonation')

def run(prefix, pdb_str, args=()):
  '''reduce2 on a model string; returns the names of the H of its model and
  the text of the description file'''
  fn = f'{prefix}_in.pdb'
  txt = f'{prefix}.txt'
  with open(fn, 'w') as f:
    f.write(pdb_str)
  result = run_program(program_class=reduce2.Program, logger=null_out(),
    args=[fn, f'output.filename={prefix}_out.pdb',
          f'output.description_file_name={txt}', '--overwrite'] + list(args))
  with open(txt) as f:
    description = f.read()
  names = set()
  for a in result.model.get_hierarchy().atoms():
    if a.element_is_hydrogen():
      names.add(a.name.strip())
  return names, description

def test_8u7c_bis_tris():
  '''O4 of bis-tris, between Tb and Er, loses HO4; O3 and O6, on Er alone,
  keep HO3 and HO6'''
  names, description = run('tst_reduce2_metal_bridging_btb', pdb_8u7c)
  assert 'HO4' not in names and 'HO3' in names and 'HO6' in names, sorted(names)
  lines = description.splitlines()
  assert NOT_PLACED in lines, description
  site = lines[lines.index(NOT_PLACED) + 1]
  assert site.startswith('  HO4 BTB D 207  ('), site
  assert 'TB    TB D 202 2.21 A' in site, site
  assert 'ER   ER3 D 203 2.45 A' in site, site

def test_8u7c_controls():
  '''O4 keeps HO4 with Ca in place of Tb, with Er in altlocs A and B at the
  Er and Tb positions, between two Mg (an alcohol), and between two Zn at
  2.10 and 2.30 A (an alcohol: 2.30 A is past its window); bis-tris at
  occupancy 0.70 with Tb in altlocs A (0.40) and B (0.30) and Er in A (0.40)
  and C (0.30), both only in A, keeps HO4, listed as unresolved'''
  pdb_ca = pdb_8u7c.replace('TB    TB D 202', 'CA    CA D 202').replace(
    '          TB\n', '          CA\n')
  assert ' TB' not in pdb_ca
  names, description = run('tst_reduce2_metal_bridging_ca', pdb_ca)
  assert 'HO4' in names, sorted(names)
  assert 'Hydroxyl H' not in description, description
  metals = ('HETATM 2307 TB    TB D 202       0.674  -0.668  -3.282  1.00 11.25'
    '          TB\n'
    'HETATM 2308 ER   ER3 D 203      -0.352   0.798  -0.090  1.00 13.75'
    '          ER\n')
  alternates = ('HETATM 2307 ER  AER3 D 203      -0.352   0.798  -0.090  0.50 '
    '13.75          ER\n'
    'HETATM 2308 ER  BER3 D 203       0.674  -0.668  -3.282  0.50 11.25'
    '          ER\n')
  assert metals in pdb_8u7c
  names, description = run('tst_reduce2_metal_bridging_alt',
    pdb_8u7c.replace(metals, alternates))
  assert 'HO4' in names, sorted(names)
  assert 'Hydroxyl H' not in description, description
  mg = ('HETATM 2307 MG    MG D 202       0.674  -0.668  -3.282  1.00 11.25'
    '          MG\n'
    'HETATM 2308 MG    MG D 203      -0.212   0.516  -0.239  1.00 13.75'
    '          MG\n')
  names, description = run('tst_reduce2_metal_bridging_mg',
    pdb_8u7c.replace(metals, mg))
  assert 'HO4' in names, sorted(names)
  assert 'Hydroxyl H' not in description, description
  zn = ('HETATM 2307 ZN    ZN D 202       0.672  -0.693  -3.176  1.00 11.25'
    '          ZN\n'
    'HETATM 2308 ZN    ZN D 203      -0.292   0.678  -0.153  1.00 13.75'
    '          ZN\n')
  names, description = run('tst_reduce2_metal_bridging_zn',
    pdb_8u7c.replace(metals, zn))
  assert 'HO4' in names, sorted(names)
  assert 'Hydroxyl H' not in description, description
  split = ''
  for line, alts in zip(metals.splitlines(True), ('AB', 'AC')):
    for alt, occ in zip(alts, ('0.40', '0.30')):
      split += line[:16] + alt + line[17:54] + '  ' + occ + line[60:]
  btb = ''.join(l[:54] + '  0.70' + l[60:] if l[17:20] == 'BTB' else l
                for l in pdb_8u7c.replace(metals, split).splitlines(True))
  names, description = run('tst_reduce2_metal_bridging_split', btb)
  assert 'HO4' in names, sorted(names)
  assert NOT_PLACED not in description, description
  lines = description.splitlines()
  assert UNRESOLVED in lines, description
  site = lines[lines.index(UNRESOLVED) + 1]
  assert site.startswith('  HO4 BTB D 207'), site

def test_6lzb_hydroxamate():
  '''The N-O oxygen of the hydroxamate, between two Co, loses H9; the N keeps
  H8. Between two Fe the same: the bridge decides, not the phenol rule'''
  pdb_fe = pdb_6lzb.replace('CO    CO A 40', 'FE    FE A 40').replace(
    '          CO\n', '          FE\n')
  assert pdb_fe.count('FE') == 6
  for metal, pdb_str in (('co', pdb_6lzb), ('fe', pdb_fe)):
    names, description = run(f'tst_reduce2_metal_bridging_eyf_{metal}',
      pdb_str)
    assert 'H9' not in names and 'H8' in names, (metal, sorted(names))
    assert NOT_PLACED in description, description
    assert 'Phenol, enol or N-OH H' not in description, description

def test_integrase_inhibitors():
  '''The enol O of raltegravir (3OYA, 3L2T) and of dolutegravir (3S3M)
  between two Mg loses its H and is listed, also at 2.33 to 2.40 A'''
  for name, pdb_str, h, label, contacts in (
      ('rlt_3oya', pdb_3oya, 'HOAH', 'HOAH RLT A 398',
       ('MG    MG A 396 2.26 A', 'MG    MG A 397 2.03 A')),
      ('dlu_3s3m', pdb_3s3m, 'H20', 'H20 DLU A 398',
       ('MG    MG A 396 1.95 A', 'MG    MG A 397 2.33 A')),
      ('rlt_3l2t', pdb_3l2t, 'HOAH', 'HOAH RLT A 397',
       ('MG    MG A 394 2.40 A', 'MG    MG A 395 2.38 A'))):
    names, description = run(f'tst_reduce2_metal_bridging_{name}', pdb_str)
    assert h not in names, (name, sorted(names))
    lines = description.splitlines()
    assert NOT_PLACED in lines, (name, description)
    site = lines[lines.index(NOT_PLACED) + 1]
    assert site.startswith(f'  {label}  ('), (name, site)
    assert all(c in site for c in contacts), (name, site)

def test_6lzb_listed_once():
  '''H9, judged by the bridge and by the phenol rule, is listed once. Ga at
  occupancy 0.50 at both Co sites: H9 stays, unresolved at the bridge. Co at
  0.50 and Ga: Ga makes the phenolate, and the unresolved bridge is not
  listed. Ga at both sites, H9 supplied: listed at the bridge, with
  approach=optimize and with keep_existing_H=True'''
  lines = pdb_6lzb.splitlines(True)
  assert [l[17:26] for l in lines[1:3]] == [' CO A 401', ' CO A 402']
  def metals(m401, occ401, m402, occ402):
    # the model with element m and occupancy occ at Co A 401 and A 402
    out = list(lines)
    for k, m, occ in ((1, m401, occ401), (2, m402, occ402)):
      l = out[k]
      out[k] = f'{l[:12]}{m}{l[14:18]}{m}{l[20:54]}{occ:6.2f}{l[60:76]}{m}\n'
    return ''.join(out)
  h9 = '  H9  EYF A 403'
  names, description = run('tst_reduce2_metal_bridging_once_ga',
    metals('GA', 0.5, 'GA', 0.5))
  assert 'H9' in names, sorted(names)
  assert description.count(h9) == 1, description
  assert UNRESOLVED + '\n' + h9 in description, description
  names, description = run('tst_reduce2_metal_bridging_once_coga',
    metals('CO', 0.5, 'GA', 1.))
  assert 'H9' not in names, sorted(names)
  assert description.count(h9) == 1, description
  assert 'Phenol, enol or N-OH H not placed' in description, description
  names, description = run('tst_reduce2_metal_bridging_once_ca',
    metals('CA', 1., 'CA', 1.))
  assert 'H9' in names, sorted(names)
  with open('tst_reduce2_metal_bridging_once_ca_out.pdb') as f:
    with_h = f.read()
  assert with_h.count('CA    CA A 40') == 2
  with_h = with_h.replace('CA    CA A 40', 'GA    GA A 40').replace(
    '          CA\n', '          GA\n')
  for args in (['approach=optimize'], ['keep_existing_H=True']):
    names, description = run('tst_reduce2_metal_bridging_once_supplied',
      with_h, args)
    assert 'H9' in names, (args, sorted(names))
    assert description.count(h9) == 1, (args, description)
    assert 'Supplied hydroxyl H at bridging metal sites' in description, (
      args, description)

if __name__ == '__main__':
  test_8u7c_bis_tris()
  test_8u7c_controls()
  test_6lzb_hydroxamate()
  test_integrase_inhibitors()
  test_6lzb_listed_once()
  print('OK')
