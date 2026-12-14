"""reduce2 placement at acids bound to metals: an O-H whose O has one heavy
neighbour, an oxoacid centre (carboxylic and carbonic acids, and the
oxoacids of P and S with a P=O or S=O), and is bound to a metal other
than an alkali metal (within 0.55 A of the summed covalent radii) is taken
as deprotonated, and reduce2 does not build its H. In a neutral carboxylic
or P acid group (every terminal O but one carries an H) each metal on an O
without H takes one H as well: that of the O-H nearest it, an O-H with a
metal first. An S oxoacid loses every H; an anion (bicarbonate, a
phosphate monoanion) only the H on the O bound. A supplied H is kept and
listed; with a metal of lower occupancy than the O the H is kept and
listed as unresolved, with a contact on another O of the group named. A
phenol is not an acid.
Models: 6IHT, phosphoserine X 3 and Mn 303 (O3P 2.25 A, O2P 2.40 A), and
with the Mn placed 2.1 A from O2P, or 2.2 A from O1P (on the line from P),
there also at occupancy 0.50, or with a second metal: a Zn 2.1 A from O1P,
a Zn at occupancy 0.50 2.1 A from O3P, or a Zn at occupancy 0 2.0 A from
O3P or from O1P; the same Mn with phosphoserine X 3 split into conformers
A and B and a Zn of conformer B 2.0 A from O3P; a Mn whose 2(1) image is
2.2 A from O1P; phosphoserine X 3 with P at the origin, O1P on x, OG at y
0 and O3P moved to the mirror image of O2P, with a Mn 2.2 A from O1P;
bicarbonate D 401 of 3WU2 with a metal placed 2.0 to 2.6 A from O3, on the
C-O3 line, or 2.0 A from O1, and a copy of it 10 A away without a metal; a
Tyr with a Zn placed 2.0 A from OH, on the CZ-OH line; 6N1A, Cys sulfinic
acid A 98 and Mn 501 (OD1 2.12 A), also with OD1 split;
4-carboxyphenylmercury A 266 of 2HL4 with a Zn placed 2.0 A from OZ1, on
the CZ-OZ1 line, also with a Mn at occupancy 0.50 2.1 A from OZ2; the
cyclic phosphonate CIP A 1 of 1DJW without its Ca, with a Zn placed 2.0 A
from O1P, on the P-O1P line.
"""
from libtbx.utils import null_out
from scitbx import matrix
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2

pdb_6iht = """\
CRYST1   46.693   38.609   65.003  90.00 101.89  90.00 P 1 21 1
HETATM 1951  N   SEP X   3     -17.641   2.560  81.946  1.00 43.47           N
HETATM 1952  CA  SEP X   3     -18.182   1.212  82.103  1.00 50.69           C
HETATM 1953  C   SEP X   3     -19.574   1.130  82.798  1.00 76.16           C
HETATM 1954  O   SEP X   3     -20.191   0.056  82.870  1.00 81.18           O
HETATM 1955  CB  SEP X   3     -17.159   0.429  82.964  1.00 55.47           C
HETATM 1956  OG  SEP X   3     -16.390  -0.567  82.295  1.00 27.38           O
HETATM 1957  OXT SEP X   3     -20.144   2.095  83.333  1.00 75.42           O
HETATM 1958  O1P SEP X   3     -15.197   0.450  80.303  1.00 17.16           O
HETATM 1959  O2P SEP X   3     -14.274  -1.538  81.367  1.00 16.63           O
HETATM 1960  O3P SEP X   3     -14.216   0.696  82.681  1.00 20.00           O
HETATM 1961  P   SEP X   3     -14.985  -0.197  81.677  0.31 24.79           P
HETATM 1964 MN    MN A 303     -12.440  -0.678  82.647  1.00 15.70          MN
END
"""

pdb_bct_zn = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C   BCT A   1     -25.131 -58.646  19.754  1.00 20.00           C
HETATM    2  O1  BCT A   1     -25.291 -59.027  18.508  1.00 20.00           O
HETATM    3  O2  BCT A   1     -24.215 -59.207  20.449  1.00 20.00           O
HETATM    4  O3  BCT A   1     -25.936 -57.757  20.169  1.00 20.00           O
HETATM    5 ZN    ZN A   2     -27.205 -56.356  20.823  1.00 20.00          ZN
HETATM    6  C   BCT A   3     -25.131 -58.646  29.754  1.00 20.00           C
HETATM    7  O1  BCT A   3     -25.291 -59.027  28.508  1.00 20.00           O
HETATM    8  O2  BCT A   3     -24.215 -59.207  30.449  1.00 20.00           O
HETATM    9  O3  BCT A   3     -25.936 -57.757  30.169  1.00 20.00           O
END
"""

pdb_tyr_zn = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM    631  N   TYR A  61      16.349   1.550   5.974  1.00  4.94           N
ATOM    632  CA  TYR A  61      16.423   2.984   6.193  1.00  4.82           C
ATOM    633  C   TYR A  61      16.454   3.256   7.702  1.00  4.90           C
ATOM    634  O   TYR A  61      16.013   2.471   8.506  1.00  6.74           O
ATOM    635  CB  TYR A  61      15.220   3.667   5.574  1.00  4.94           C
ATOM    636  CG  TYR A  61      15.121   3.593   4.077  1.00  4.69           C
ATOM    637  CD1 TYR A  61      16.129   4.014   3.237  1.00  5.43           C
ATOM    638  CD2 TYR A  61      13.935   3.177   3.486  1.00  5.20           C
ATOM    639  CE1 TYR A  61      15.979   3.988   1.850  1.00  5.86           C
ATOM    640  CE2 TYR A  61      13.755   3.183   2.105  1.00  5.81           C
ATOM    641  CZ  TYR A  61      14.779   3.580   1.287  1.00  5.43           C
ATOM    642  OH  TYR A  61      14.591   3.579  -0.066  1.00  7.78           O
HETATM  643 ZN    ZN A 201      14.316   3.578  -2.047  1.00 10.00          ZN
END
"""

pdb_6n1a = """\
CRYST1   51.584   69.186  104.325  90.00  90.00  90.00 P 21 21 21
HETATM  747  N   CSD A  98      23.505   2.152  18.181  1.00 14.58           N
HETATM  748  CA  CSD A  98      23.049   2.004  16.763  1.00 15.77           C
HETATM  749  CB  CSD A  98      21.947   3.058  16.433  1.00 14.27           C
HETATM  750  SG  CSD A  98      20.365   2.329  16.006  1.00 17.99           S
HETATM  751  C   CSD A  98      24.200   2.334  15.841  1.00 14.39           C
HETATM  752  O   CSD A  98      25.185   3.015  16.232  1.00 14.56           O
HETATM  753  OD1 CSD A  98      20.552   1.939  14.586  1.00 17.94           O
HETATM  754  OD2 CSD A  98      19.449   3.586  15.990  1.00 18.91           O
HETATM 3094 MN    MN A 501      20.322   2.758  12.643  1.00 13.54          MN
END
"""

pdb_2hl4_mbo_zn = """\
CRYST1   42.070   41.120   72.060  90.00 104.51  90.00 P 1 21 1
HETATM 2111 HG   MBO A 266      -2.118  10.580  24.617  1.00 13.06          HG
HETATM 2112  CE1 MBO A 266      -1.439  11.300  26.396  1.00 12.84           C
HETATM 2113  CE2 MBO A 266      -1.079  12.659  26.526  1.00 14.29           C
HETATM 2114  CE3 MBO A 266      -0.605  13.150  27.763  1.00 14.48           C
HETATM 2115  CE4 MBO A 266      -0.485  12.288  28.882  1.00 14.46           C
HETATM 2116  CE5 MBO A 266      -0.849  10.926  28.744  1.00 13.07           C
HETATM 2117  CE6 MBO A 266      -1.323  10.436  27.506  1.00 12.34           C
HETATM 2118  CZ  MBO A 266      -0.005  12.785  30.128  1.00 16.15           C
HETATM 2119  OZ1 MBO A 266       0.410  13.940  30.221  1.00 16.72           O
HETATM 2120  OZ2 MBO A 266       0.007  12.068  31.128  1.00 17.06           O
HETATM 2121 ZN    ZN A 301       1.084  15.817  30.372  1.00 20.00          ZN
END
"""

pdb_1djw_cip_zn = """\
CRYST1  397.030  397.030  397.030  90.00  90.00  90.00 F 41 3 2
HETATM 8530  C1  CIP A   1     124.955  40.682  18.617  0.65 54.39           C
HETATM 8531  C2  CIP A   1     124.753  39.136  18.459  0.65 52.45           C
HETATM 8532  C3  CIP A   1     125.502  38.500  17.289  0.65 46.76           C
HETATM 8533  C4  CIP A   1     126.930  39.002  17.104  0.65 43.86           C
HETATM 8534  C5  CIP A   1     126.851  40.528  16.933  0.65 44.19           C
HETATM 8535  C6  CIP A   1     126.368  41.198  18.203  0.65 49.15           C
HETATM 8536  C7  CIP A   1     124.990  38.473  19.801  0.65 53.16           C
HETATM 8537  O1  CIP A   1     124.742  40.904  20.016  0.65 56.01           O
HETATM 8538  O3  CIP A   1     125.433  37.094  17.302  0.65 44.76           O
HETATM 8539  O4  CIP A   1     127.212  38.489  15.755  0.65 42.16           O
HETATM 8540  O5  CIP A   1     128.117  41.059  16.597  0.65 42.51           O
HETATM 8541  O6  CIP A   1     126.308  42.555  17.832  0.65 49.34           O
HETATM 8542  P   CIP A   1     125.559  39.790  20.864  0.65 55.69           P
HETATM 8543  O1P CIP A   1     125.126  39.701  22.430  0.65 54.75           O
HETATM 8544  O2P CIP A   1     127.171  39.997  20.835  0.65 54.44           O
HETATM 8546 ZN    ZN A   2     124.594  39.592  24.355  1.00 20.00          ZN
END
"""

# phosphoserine X 3 of pdb_6iht with P at the origin, O1P on x and OG at y
# 0, O3P moved to the mirror image of O2P, and a Mn 2.2 A from O1P on x:
# O2P and O3P are equally far from the Mn
pdb_sep_mirror = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM 1951  N   SEP X   3       1.289  -2.726   2.374  1.00 20.00           N
HETATM 1952  CA  SEP X   3       0.655  -1.605   3.063  1.00 20.00           C
HETATM 1953  C   SEP X   3       0.190  -1.897   4.521  1.00 20.00           C
HETATM 1954  O   SEP X   3      -0.242  -0.990   5.249  1.00 20.00           O
HETATM 1955  CB  SEP X   3      -0.589  -1.222   2.221  1.00 20.00           C
HETATM 1956  OG  SEP X   3      -0.516   0.000   1.492  1.00 20.00           O
HETATM 1957  OXT SEP X   3       0.196  -3.024   5.043  1.00 20.00           O
HETATM 1958  O1P SEP X   3       1.533   0.000   0.000  1.00 20.00           O
HETATM 1959  O2P SEP X   3      -0.386   1.376  -0.599  1.00 20.00           O
HETATM 1960  O3P SEP X   3      -0.386  -1.376  -0.599  1.00 20.00           O
HETATM 1961  P   SEP X   3       0.000   0.000   0.000  1.00 20.00           P
HETATM 1964 MN    MN A 303       3.733   0.000   0.000  1.00 20.00          MN
END
"""

# pdb_6n1a with OD1 split: A (0.30) on the Mn, B (0.70) turned 120 degrees
# about CB-SG, 4.59 A from the Mn
pdb_6n1a_od1_split = pdb_6n1a.replace(
  'HETATM  753  OD1 CSD A  98      20.552   1.939  14.586  1.00 17.94'
  '           O',
  'HETATM  753  OD1ACSD A  98      20.552   1.939  14.586  0.30 17.94'
  '           O\n'
  'HETATM  753  OD1BCSD A  98      20.252   1.198  16.961  0.70 17.94'
  '           O')
assert pdb_6n1a_od1_split != pdb_6n1a

def bct_metal_str(metal, distance, o='O3'):
  '''pdb_bct_zn with the metal at distance from O o (O1 or O3) of BCT 1, on
  the C-O line'''
  c = matrix.col((-25.131, -58.646, 19.754))
  site = matrix.col({'O1': (-25.291, -59.027, 18.508),
                     'O3': (-25.936, -57.757, 20.169)}[o])
  x, y, z = site + (site - c).normalize() * distance
  zn = ('HETATM    5 ZN    ZN A   2     -27.205 -56.356  20.823  1.00 20.00'
    '          ZN')
  line = (f'HETATM    5 {metal:<2}    {metal:>2} A   2    {x:8.3f}{y:8.3f}'
    f'{z:8.3f}  1.00 20.00          {metal:>2}')
  assert zn in pdb_bct_zn
  return pdb_bct_zn.replace(zn, line)

# pdb_6iht with an H on O3P
pdb_6iht_hop3 = pdb_6iht.replace('HETATM 1964 MN ', (
  'HETATM 1962 HOP3 SEP X   3     -14.478   1.651  82.542  1.00 20.00'
  '           H\nHETATM 1964 MN '))
assert pdb_6iht_hop3 != pdb_6iht

# pdb_6iht with a D on O3P
pdb_6iht_dop3 = pdb_6iht_hop3.replace(
  'HOP3 SEP X   3     -14.478   1.651  82.542  1.00 20.00           H',
  'DOP3 SEP X   3     -14.478   1.651  82.542  1.00 20.00           D')
assert pdb_6iht_dop3 != pdb_6iht_hop3

NOT_PLACED = ('Acid H not placed: the acid is bound to a metal, taken as '
  'deprotonated')
UNRESOLVED = 'Acid H placed at metal sites with unresolved protonation'
SUPPLIED = ('Supplied acid H at metal sites: kept as supplied; acids bound '
  'to metals are deprotonated')

def run(prefix, pdb_str, args=()):
  '''reduce2 on a model string; returns the (residue number, name) of the H
  of its model and the text of the description file'''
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
      names.add((a.parent().parent().resseq_as_int(), a.name.strip()))
  return names, description

def test_6iht_phosphoserine():
  '''Both P-OH on Mn 303 (O3P 2.25 A, O2P 2.40 A) lose their H and are
  listed; with Mn 303 at occupancy 0.50 both keep their H and are listed as
  unresolved; with Mn 303 2.2 A from O1P, which carries no H, HOP2 on the
  nearer O (O2P 4.38 A, O3P 4.59 A) is not placed and HOP3 is; with Mn 303
  2.1 A from O2P only, HOP2 is not placed and HOP3 is; with Mn 303 and a Zn
  2.1 A from O1P, the Zn nearer O3P (2.60 A), the Mn takes HOP2 and the Zn
  HOP3: neither is placed'''
  names, description = run('tst_reduce2_metal_acid_6iht', pdb_6iht)
  assert (3, 'HOP3') not in names and (3, 'HOP2') not in names, sorted(names)
  lines = description.splitlines()
  assert NOT_PLACED in lines, description
  i = lines.index(NOT_PLACED)
  assert sorted(lines[i + 1:i + 3]) == [
    '  HOP2 SEP X   3  (O2P SEP X   3 - MN    MN A 303 2.40 A (geometric))',
    '  HOP3 SEP X   3  (O3P SEP X   3 - MN    MN A 303 2.25 A (geometric))'
    ], description
  mn = ('HETATM 1964 MN    MN A 303     -12.440  -0.678  82.647  1.00 15.70'
    '          MN')
  assert mn in pdb_6iht
  names, description = run('tst_reduce2_metal_acid_6iht_half',
    pdb_6iht.replace(mn, mn.replace(' 1.00 15.70', ' 0.50 15.70')))
  assert (3, 'HOP3') in names and (3, 'HOP2') in names, sorted(names)
  lines = description.splitlines()
  assert NOT_PLACED not in lines, description
  assert UNRESOLVED in lines, description
  i = lines.index(UNRESOLVED)
  assert sorted(lines[i + 1:i + 3]) == [
    f'  HOP{k} SEP X   3: O{k}P occupancy 1.00 exceeds coordinating MN '
    'occupancy 0.50. Protonation may differ between bound and unbound '
    f'populations. HOP{k} was added using the default acid state; review '
    'this site.' for k in (2, 3)], description
  names, description = run('tst_reduce2_metal_acid_6iht_o1p',
    pdb_6iht.replace(mn, 'HETATM 1964 MN    MN A 303     -15.501   1.378'
      '  78.332  1.00 15.70          MN'))
  assert (3, 'HOP3') in names and (3, 'HOP2') not in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1:i + 3] == ['  HOP2 SEP X   3  (O1P SEP X   3 - MN    MN '
    'A 303 2.20 A (geometric))', ''], description
  names, description = run('tst_reduce2_metal_acid_6iht_o2p',
    pdb_6iht.replace(mn, 'HETATM 1964 MN    MN A 303     -13.310  -3.356'
      '  80.947  1.00 15.70          MN'))
  assert (3, 'HOP3') in names and (3, 'HOP2') not in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1:i + 3] == ['  HOP2 SEP X   3  (O2P SEP X   3 - MN    MN '
    'A 303 2.10 A (geometric))', ''], description
  names, description = run('tst_reduce2_metal_acid_6iht_o1p_two',
    pdb_6iht.replace(mn, 'HETATM 1964 MN    MN A 303     -15.501   1.378'
      '  78.332  1.00 15.70          MN\nHETATM 1965 ZN    ZN A 304     '
      '-14.157   2.251  80.595  1.00 20.00          ZN'))
  assert (3, 'HOP2') not in names and (3, 'HOP3') not in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1:i + 4] == ['  HOP2 SEP X   3  (O1P SEP X   3 - MN    MN '
    'A 303 2.20 A (geometric))', '  HOP3 SEP X   3  (O1P SEP X   3 - ZN    '
    'ZN A 304 2.10 A (geometric))', ''], description

def test_metal_not_counted():
  '''With Mn 303 2.2 A from O1P, a Zn at occupancy 0 does not count, 2.0 A
  from O3P, or 2.0 A from O1P and nearer O3P (2.71 A) than the Mn is to O2P
  (4.38 A): HOP2 is not placed and HOP3 is. Each metal takes its own H: the
  Zn there at occupancy 0.01 takes HOP3, listed as unresolved, and the Mn
  HOP2'''
  mn = ('HETATM 1964 MN    MN A 303     -12.440  -0.678  82.647  1.00 15.70'
    '          MN')
  mn_o1p = ('HETATM 1964 MN    MN A 303     -15.501   1.378  78.332  1.00 15.70'
    '          MN')
  for k, zn in enumerate(('-13.223   1.850  83.978',
                          '-15.462   2.334  80.921')):
    names, description = run(f'tst_reduce2_metal_acid_6iht_zn0_{k}',
      pdb_6iht.replace(mn, f'{mn_o1p}\nHETATM 1965 ZN    ZN A 304     {zn}'
        '  0.00 20.00          ZN'))
    assert (3, 'HOP3') in names and (3, 'HOP2') not in names, (k,
      sorted(names))
    lines = description.splitlines()
    i = lines.index(NOT_PLACED)
    assert lines[i + 1:i + 3] == ['  HOP2 SEP X   3  (O1P SEP X   3 - MN    '
      'MN A 303 2.20 A (geometric))', ''], (k, description)
  names, description = run('tst_reduce2_metal_acid_6iht_zn001',
    pdb_6iht.replace(mn, f'{mn_o1p}\nHETATM 1965 ZN    ZN A 304     '
      '-15.462   2.334  80.921  0.01 20.00          ZN'))
  assert (3, 'HOP3') in names and (3, 'HOP2') not in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1:i + 3] == ['  HOP2 SEP X   3  (O1P SEP X   3 - MN    '
    'MN A 303 2.20 A (geometric))', UNRESOLVED], description
  i = lines.index(UNRESOLVED)
  assert lines[i + 1].startswith('  HOP3 SEP X   3: O3P occupancy 1.00 '
    'exceeds coordinating ZN occupancy 0.01.'), description

def test_partly_bound_o_h():
  '''A metal on an O without H takes one H also when an O-H of the group
  has a metal of lower occupancy: the carboxylic acid on Zn through OZ1,
  with a Mn at occupancy 0.50 2.1 A from OZ2, loses HZ2; phosphoserine X 3
  with Mn 303 2.2 A from O1P and a Zn at occupancy 0.50 2.1 A from O3P
  loses HOP3 and keeps HOP2. With only a Mn at occupancy 0.50 on O1P, HOP2
  is listed as unresolved with the contact on O1P'''
  names, description = run('tst_reduce2_metal_acid_mbo_half',
    pdb_2hl4_mbo_zn.replace('END\n', 'HETATM 2122 MN    MN A 302       0.027'
      '  10.844  32.835  0.50 20.00          MN\nEND\n'))
  assert (266, 'HZ2') not in names, sorted(names)
  lines = description.splitlines()
  assert lines[lines.index(NOT_PLACED) + 1] == ('  HZ2 MBO A 266  (OZ2 MBO A '
    '266 - MN    MN A 302 2.10 A (geometric); OZ1 MBO A 266 - ZN    ZN A 301 '
    '2.00 A (geometric))'), description
  mn = ('HETATM 1964 MN    MN A 303     -12.440  -0.678  82.647  1.00 15.70'
    '          MN')
  mn_o1p = ('HETATM 1964 MN    MN A 303     -15.501   1.378  78.332  1.00 15.70'
    '          MN')
  names, description = run('tst_reduce2_metal_acid_6iht_zn_half',
    pdb_6iht.replace(mn, mn_o1p + '\nHETATM 1965 ZN    ZN A 304     -13.173'
      '   1.907  84.043  0.50 20.00          ZN'))
  assert (3, 'HOP2') in names and (3, 'HOP3') not in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1:i + 3] == ['  HOP3 SEP X   3  (O3P SEP X   3 - ZN    ZN '
    'A 304 2.10 A (geometric); O1P SEP X   3 - MN    MN A 303 2.20 A '
    '(geometric))', ''], description
  names, description = run('tst_reduce2_metal_acid_6iht_mn_half',
    pdb_6iht.replace(mn, mn_o1p.replace(' 1.00 15.70', ' 0.50 15.70')))
  assert (3, 'HOP2') in names and (3, 'HOP3') in names, sorted(names)
  lines = description.splitlines()
  assert lines[lines.index(UNRESOLVED) + 1] == ('  HOP2 SEP X   3: O2P '
    'occupancy 1.00 exceeds coordinating MN occupancy 0.50. Protonation may '
    'differ between bound and unbound populations. HOP2 was added using the '
    'default acid state; review this site. Contact on another O of the group: '
    'O1P SEP X   3 - MN    MN A 303 2.20 A (geometric).'), description
  assert '  HOP3 SEP X   3:' not in description, description

def test_conformer_and_symmetry():
  '''Phosphoserine X 3 split into conformers A and B at the same sites, Mn
  303 2.2 A from O1P and a Zn of conformer B 2.0 A from O3P: conformer A
  loses HOP2 (the Zn is not in it), conformer B HOP3. A Mn whose 2(1)
  image is 2.2 A from O1P, nearer O2P, takes HOP2, though the Mn itself is
  nearer O3P'''
  mn = ('HETATM 1964 MN    MN A 303     -12.440  -0.678  82.647  1.00 15.70'
    '          MN')
  lines = []
  for l in pdb_6iht.splitlines():
    if l[17:26] == 'SEP X   3':
      for alt in 'AB':
        lines.append(l[:16] + alt + l[17:54] + '  0.50' + l[60:])
    elif l == mn:
      lines.append('HETATM 1964 MN    MN A 303     -15.501   1.378  78.332'
        '  1.00 15.70          MN')
      lines.append('HETATM 1965 ZN  B ZN A 304     -13.223   1.850  83.978'
        '  0.50 20.00          ZN')
    else:
      lines.append(l)
  names, description = run('tst_reduce2_metal_acid_6iht_split',
    '\n'.join(lines) + '\n')
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert sorted(lines[i + 1:i + 3]) == [
    '  HOP2ASEP X   3  (O1PASEP X   3 - MN    MN A 303 2.20 A (geometric))',
    '  HOP3BSEP X   3  (O3PBSEP X   3 - ZN  B ZN A 304 2.00 A (geometric); '
    'O1PBSEP X   3 - MN    MN A 303 2.20 A (geometric))'], description
  assert lines[i + 3] == '', description
  names, description = run('tst_reduce2_metal_acid_6iht_sym',
    pdb_6iht.replace(mn, 'HETATM 1964 MN    MN A 303     -24.677  20.683'
      ' 112.493  1.00 15.70          MN'))
  assert (3, 'HOP3') in names and (3, 'HOP2') not in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1].startswith('  HOP2 SEP X   3  (O1P SEP X   3 - MN    '
    'MN A 303 2.20 A sym '), description
  assert lines[i + 2] == '', description

def test_nearest_tie():
  '''With O2P and O3P equally far from the Mn on O1P (pdb_sep_mirror), only
  HOP2, on the O first in atom order, is not placed'''
  names, description = run('tst_reduce2_metal_acid_sep_mirror',
    pdb_sep_mirror)
  assert (3, 'HOP3') in names and (3, 'HOP2') not in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1:i + 3] == ['  HOP2 SEP X   3  (O1P SEP X   3 - MN    MN '
    'A 303 2.20 A (geometric))', ''], description

def test_bicarbonate():
  '''Bicarbonate on Zn or Fe through O3, up to 0.55 A past the summed
  covalent radii (Zn-O 2.43 A), loses HO3 and is listed with the acids;
  farther away, or without a metal, it keeps HO3; on Zn through O1 it keeps
  HO3. A K 2.8 A or an Na 2.4 A from O3, within the window, is an alkali
  metal and leaves HO3. A supplied HO3 on Zn is listed once, with the
  acids, also with a second Zn on O3 (approach=optimize)'''
  for k, (metal, distance) in enumerate((('ZN', 2.0), ('FE', 2.0),
                                         ('ZN', 2.35), ('ZN', 2.6))):
    names, description = run(f'tst_reduce2_metal_acid_bct_{k}',
      bct_metal_str(metal, distance))
    assert (3, 'HO3') in names, (metal, distance, sorted(names))
    assert 'Phenol, enol or N-OH H' not in description, (metal, distance,
      description)
    lines = description.splitlines()
    if distance > 2.43:
      assert (1, 'HO3') in names, (metal, distance, sorted(names))
      assert NOT_PLACED not in lines, (metal, distance, description)
    else:
      assert (1, 'HO3') not in names, (metal, distance, sorted(names))
      assert NOT_PLACED in lines, (metal, distance, description)
      assert lines[lines.index(NOT_PLACED) + 1] == ('  HO3 BCT A   1  (O3  '
        f'BCT A   1 - {metal}    {metal} A   2 {distance:.2f} A (geometric))'
        ), (metal, distance, description)
  names, description = run('tst_reduce2_metal_acid_bct_o1',
    bct_metal_str('ZN', 2.0, o='O1'))
  assert (1, 'HO3') in names, sorted(names)
  assert NOT_PLACED not in description.splitlines(), description
  for metal, distance in (('K', 2.8), ('NA', 2.4)):
    names, description = run(f'tst_reduce2_metal_acid_bct_{metal}',
      bct_metal_str(metal, distance))
    assert (1, 'HO3') in names, (metal, sorted(names))
    assert NOT_PLACED not in description.splitlines(), (metal, description)
  # HO3 supplied: from the model with the Zn out of reach, the Zn then at
  # 2.0 A from O3, and a second Zn 2.05 A from O3 across the C-O3 line
  run('tst_reduce2_metal_acid_bct_far', bct_metal_str('ZN', 2.6))
  with open('tst_reduce2_metal_acid_bct_far_out.pdb') as f:
    far = f.read()
  zn_far = [l for l in bct_metal_str('ZN', 2.6).splitlines() if ' ZN ' in l]
  zn_near = [l for l in bct_metal_str('ZN', 2.0).splitlines() if ' ZN ' in l]
  assert len(zn_far) == 1 and zn_far[0][30:54] in far
  near = ''.join(l[:30] + zn_near[0][30:54] + l[54:] if l[30:54] ==
    zn_far[0][30:54] else l for l in far.splitlines(True))
  c = matrix.col((-25.131, -58.646, 19.754))
  o3 = matrix.col((-25.936, -57.757, 20.169))
  x, y, z = o3 + (o3 - c).cross(matrix.col((0, 0, 1))).normalize() * 2.05
  second = (f'HETATM    9 ZN    ZN A   4    {x:8.3f}{y:8.3f}{z:8.3f}'
    '  1.00 20.00          ZN\n')
  bridged = near.replace('END', second + 'END', 1)
  for prefix, pdb_str in (('one', near), ('two', bridged)):
    names, description = run(f'tst_reduce2_metal_acid_bct_supplied_{prefix}',
      pdb_str, ['approach=optimize'])
    assert (1, 'HO3') in names, (prefix, sorted(names))
    assert description.count('  HO3 BCT A   1  (O3  BCT A   1 - ZN') == 1, (
      prefix, description)
    assert ('Supplied acid H at metal sites' in description), (prefix,
      description)

def test_bound_through_other_o():
  '''A Cys sulfinic acid on Mn through OD1 (6N1A, 2.12 A), a carboxylic acid
  on Zn through OZ1 and a P acid with one O-H on Zn through O1P lose the H
  of their other O (HD2, HZ2, HOP2) and are listed with the contact of the
  bound O, and counted by cause; without the metal they keep it'''
  mn = ('HETATM 3094 MN    MN A 501      20.322   2.758  12.643  1.00 13.54'
    '          MN\n')
  zn = ('HETATM 2121 ZN    ZN A 301       1.084  15.817  30.372  1.00 20.00'
    '          ZN\n')
  zn_cip = ('HETATM 8546 ZN    ZN A   2     124.594  39.592  24.355  1.00 20.00'
    '          ZN\n')
  for prefix, pdb_str, metal, res, h, contact in (
      ('csd', pdb_6n1a, mn, 98, 'HD2', '  HD2 CSD A  98  (OD1 CSD A  98 - '
        'MN    MN A 501 2.12 A (geometric))'),
      ('mbo', pdb_2hl4_mbo_zn, zn, 266, 'HZ2', '  HZ2 MBO A 266  (OZ1 MBO A '
        '266 - ZN    ZN A 301 2.00 A (geometric))'),
      ('cip', pdb_1djw_cip_zn, zn_cip, 1, 'HOP2', '  HOP2 CIP A   1  (O1P '
        'CIP A   1 - ZN    ZN A   2 2.00 A (geometric))')):
    assert metal in pdb_str
    names, description = run(f'tst_reduce2_metal_acid_{prefix}', pdb_str)
    assert (res, h) not in names, (prefix, sorted(names))
    lines = description.splitlines()
    assert NOT_PLACED in lines, (prefix, description)
    assert lines[lines.index(NOT_PLACED) + 1] == contact, (prefix,
      description)
    assert ('Acid bound to a metal, taken as deprotonated: 1 H, 1 residue'
      in lines), (prefix, description)
    names, description = run(f'tst_reduce2_metal_acid_{prefix}_no_metal',
      pdb_str.replace(metal, ''))
    assert (res, h) in names, (prefix, sorted(names))

def test_altloc_of_bound_o():
  '''With OD1 of the 6N1A Cys sulfinic acid split, conformer A on the Mn
  and conformer B turned away, HD2 of conformer A is not placed and HD2 of
  conformer B is. With the Mn in conformer B, no O of conformer B is on
  it: HD2 is placed in both conformers, and a supplied blank HD2 is not
  listed'''
  names, description = run('tst_reduce2_metal_acid_csd_altloc',
    pdb_6n1a_od1_split)
  assert (98, 'HD2') in names, sorted(names)
  lines = description.splitlines()
  i = lines.index(NOT_PLACED)
  assert lines[i + 1:i + 3] == ['  HD2ACSD A  98  (OD1ACSD A  98 - MN    MN '
    'A 501 2.12 A (geometric))', ''], description
  mn = ('HETATM 3094 MN    MN A 501      20.322   2.758  12.643  1.00 13.54'
    '          MN')
  mn_b = mn.replace('MN    MN', 'MN  B MN').replace(' 1.00 13.54',
    ' 0.70 13.54')
  assert mn in pdb_6n1a_od1_split
  names, description = run('tst_reduce2_metal_acid_csd_altloc_mn_b',
    pdb_6n1a_od1_split.replace(mn, mn_b))
  assert (98, 'HD2') in names, sorted(names)
  assert NOT_PLACED not in description, description
  hd2 = ('HETATM  755  HD2 CSD A  98      19.114   4.403  16.539  1.00 18.91'
    '           H')
  names, description = run('tst_reduce2_metal_acid_csd_altloc_mn_b_supplied',
    pdb_6n1a_od1_split.replace(mn, hd2 + '\n' + mn_b),
    ['approach=add', 'keep_existing_H=True'])
  assert (98, 'HD2') in names, sorted(names)
  assert SUPPLIED not in description, description

def test_phenol_not_an_acid():
  '''A Tyr OH on Zn is not listed with the acids: the ring C carries no
  second O, so it is not an acid centre'''
  names, description = run('tst_reduce2_metal_acid_tyr_zn', pdb_tyr_zn)
  assert NOT_PLACED not in description.splitlines(), description

def test_supplied_h_kept():
  '''A supplied HOP3 on the O on Mn stays and is listed, not as not placed,
  with add keep_existing_H=True and with optimize; a supplied DOP3 written
  with neutron_option=all_d is listed under its own name'''
  contact = ('  HOP3 SEP X   3  (O3P SEP X   3 - MN    MN A 303 2.25 A '
    '(geometric)); no metal-coordination proxy')
  for k, args in enumerate((['approach=add', 'keep_existing_H=True'],
                            ['approach=optimize'])):
    names, description = run(f'tst_reduce2_metal_acid_supplied_{k}',
      pdb_6iht_hop3, args)
    assert (3, 'HOP3') in names, (args, sorted(names))
    lines = description.splitlines()
    assert SUPPLIED in lines, (args, description)
    assert lines[lines.index(SUPPLIED) + 1] == contact, (args, description)
    assert ('  HOP3 SEP X   3  (O3P SEP X   3 - MN    MN A 303 2.25 A '
      '(geometric))') not in lines, (args, description)
    names, description = run(f'tst_reduce2_metal_acid_supplied_d_{k}',
      pdb_6iht_dop3, args + ['neutron_option=all_d'])
    assert (3, 'DOP3') in names and (3, 'HOP3') not in names, (args,
      sorted(names))
    lines = description.splitlines()
    assert lines[lines.index(SUPPLIED) + 1] == contact.replace('HOP3',
      'DOP3'), (args, description)

if __name__ == '__main__':
  test_6iht_phosphoserine()
  test_metal_not_counted()
  test_partly_bound_o_h()
  test_conformer_and_symmetry()
  test_nearest_tie()
  test_bicarbonate()
  test_bound_through_other_o()
  test_altloc_of_bound_o()
  test_phenol_not_an_acid()
  test_supplied_h_kept()
  print('OK')
