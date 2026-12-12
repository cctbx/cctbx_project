"""reduce2 placement at alcohols bound to Ti, Zr, Hf, V, Mo or W: an O-H whose
O has one heavy neighbour, a C in no double, triple, aromatic or delocalized
bond, bound to one of these metals within the alcohol window (up to 0.15 A
short of the summed covalent radii) is taken as an alkoxide, and reduce2 does
not build its H. Farther out the alcohol is neutral and keeps its H.
Models: 1DMR (DMSO reductase), Ser 147 and Mo 784 (OG 1.90 A), and the same
with V or Zn in place of Mo; 1QGU (nitrogenase MoFe protein), homocitrate
C 501 and FeMo-co C 503 (O7-Mo1 2.35 A); 1N2C (nitrogenase complex),
homocitrate C 494 and FeMo-co C 496 (O7-Mo1 2.17 A, O7 the nearest atom of
the homocitrate); 2D1G, Ser A 175 and the V of vanadate A 801 (OG 2.24 A),
as a V ion and as the vanadate, and the vanadate moved to OG 1.95 A and as
AlF4; 1H2F, His A 10 and the trivanadate A 1209 (NE2 1.77 A from V1).
"""
from libtbx.utils import null_out
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2

pdb_1dmr = """\
CRYST1   80.880   80.880  229.700  90.00  90.00  90.00 P 41 21 2
ATOM   1112  N   SER A 147      -6.606  44.166  35.173  1.00  4.11           N
ATOM   1113  CA  SER A 147      -7.656  45.096  34.808  1.00  7.64           C
ATOM   1114  C   SER A 147      -9.039  44.784  35.353  1.00  7.40           C
ATOM   1115  O   SER A 147      -9.760  45.685  35.789  1.00  8.68           O
ATOM   1116  CB  SER A 147      -7.865  45.106  33.276  1.00  8.66           C
ATOM   1117  OG  SER A 147      -6.653  45.391  32.634  1.00 10.06           O
HETATM 6067 MO   6MO A 784      -5.260  46.566  32.098  1.00 12.66          MO
END
"""

pdb_1qgu = """\
CRYST1  204.030   75.300  163.010  90.00 122.61  90.00 C 1 2 1
HETATM15617  C1  HCA C 501      96.547 -20.184  38.556  1.00 10.87           C
HETATM15618  C2  HCA C 501      95.213 -20.049  39.510  1.00  9.95           C
HETATM15619  C3  HCA C 501      94.168 -21.043  39.241  1.00  9.42           C
HETATM15620  C4  HCA C 501      93.402 -21.123  37.915  1.00  9.49           C
HETATM15621  C5  HCA C 501      92.165 -22.074  38.039  1.00 10.00           C
HETATM15622  C6  HCA C 501      91.532 -22.526  36.720  1.00 11.86           C
HETATM15623  C7  HCA C 501      93.096 -21.107  40.367  1.00 13.15           C
HETATM15624  O1  HCA C 501      97.036 -19.182  38.219  1.00 14.62           O
HETATM15625  O2  HCA C 501      96.788 -21.440  38.356  1.00 14.37           O
HETATM15626  O3  HCA C 501      92.357 -22.713  35.738  1.00 11.52           O
HETATM15627  O4  HCA C 501      90.312 -22.698  36.698  1.00 11.46           O
HETATM15628  O5  HCA C 501      92.878 -22.233  40.972  1.00  8.73           O
HETATM15629  O6  HCA C 501      92.485 -20.140  40.624  1.00 10.26           O
HETATM15630  O7  HCA C 501      94.771 -22.430  39.173  1.00 10.32           O
HETATM15631  S1A CFM C 503      99.172 -27.139  43.981  1.00 11.50           S
HETATM15632  S1B CFM C 503      96.230 -25.163  40.257  1.00 10.12           S
HETATM15633  S2A CFM C 503      98.402 -24.308  46.005  1.00 12.46           S
HETATM15634  S2B CFM C 503      99.085 -23.608  42.289  1.00 10.77           S
HETATM15635  S3A CFM C 503      95.770 -28.360  42.506  1.00 10.89           S
HETATM15636  S3B CFM C 503      95.540 -22.310  42.410  1.00 10.01           S
HETATM15637  S4A CFM C 503      96.310 -27.153  46.228  1.00 12.81           S
HETATM15638  S4B CFM C 503      93.369 -25.214  42.535  1.00 10.35           S
HETATM15639  S5  CFM C 503      94.497 -23.760  45.779  1.00 10.47           S
HETATM15640 FE1  CFM C 503      98.455 -26.515  46.066  1.00 13.45          FE
HETATM15641 FE2  CFM C 503      98.455 -24.979  43.889  1.00 12.40          FE
HETATM15642 FE3  CFM C 503      96.319 -25.007  45.553  1.00 12.09          FE
HETATM15643 FE4  CFM C 503      96.850 -27.165  44.033  1.00 12.50          FE
HETATM15644 FE5  CFM C 503      95.357 -26.176  42.143  1.00 11.88          FE
HETATM15645 FE6  CFM C 503      96.930 -23.985  42.044  1.00 11.39          FE
HETATM15646 FE7  CFM C 503      94.832 -24.050  43.644  1.00 11.29          FE
HETATM15647 MO1  CFM C 503      94.466 -23.866  41.010  1.00 12.29          MO
END
"""

pdb_1n2c = """\
CRYST1   79.000  299.700  334.500  90.00  90.00  90.00 C 2 2 21
HETATM24232  C1  HCA C 494     -11.544  58.720  36.330  1.00 23.96           C
HETATM24233  C2  HCA C 494     -11.460  59.820  37.381  1.00 23.96           C
HETATM24234  C3  HCA C 494     -12.574  60.866  37.301  1.00 23.96           C
HETATM24235  C4  HCA C 494     -12.392  61.727  36.053  1.00 23.96           C
HETATM24236  C5  HCA C 494     -13.554  62.686  35.900  1.00 23.96           C
HETATM24237  C6  HCA C 494     -13.174  63.961  35.188  1.00 23.96           C
HETATM24238  C7  HCA C 494     -12.535  61.756  38.562  1.00 23.96           C
HETATM24239  O1  HCA C 494     -12.593  57.954  36.199  1.00 23.96           O
HETATM24240  O2  HCA C 494     -10.441  58.250  35.811  1.00 23.96           O
HETATM24241  O3  HCA C 494     -13.099  65.088  35.845  1.00 23.96           O
HETATM24242  O4  HCA C 494     -13.521  64.020  33.942  1.00 23.96           O
HETATM24243  O5  HCA C 494     -13.587  61.626  39.533  1.00 23.96           O
HETATM24244  O6  HCA C 494     -11.628  62.534  38.742  1.00 23.96           O
HETATM24245  O7  HCA C 494     -13.824  60.145  37.227  1.00 23.96           O
HETATM24246  S1A CFM C 496     -19.064  55.544  40.230  1.00 23.96           S
HETATM24247  S1B CFM C 496     -16.618  58.962  37.557  1.00 23.96           S
HETATM24248  S2A CFM C 496     -16.283  55.391  42.606  1.00 23.96           S
HETATM24249  S2B CFM C 496     -15.348  55.561  38.895  1.00 23.96           S
HETATM24250  S3A CFM C 496     -19.811  59.355  39.717  1.00 23.96           S
HETATM24251  S3B CFM C 496     -13.816  58.975  40.030  1.00 23.96           S
HETATM24252  S4A CFM C 496     -19.122  57.708  43.237  1.00 23.96           S
HETATM24253  S4B CFM C 496     -16.613  61.252  40.551  1.00 23.96           S
HETATM24254  S5  CFM C 496     -15.555  59.075  43.601  1.00 23.96           S
HETATM24255 FE1  CFM C 496     -18.548  55.625  42.474  1.00 23.96          FE
HETATM24256 FE2  CFM C 496     -16.865  56.099  40.509  1.00 23.96          FE
HETATM24257 FE3  CFM C 496     -16.921  57.592  42.607  1.00 23.96          FE
HETATM24258 FE4  CFM C 496     -18.856  57.705  40.961  1.00 23.96          FE
HETATM24259 FE5  CFM C 496     -17.511  59.322  39.670  1.00 23.96          FE
HETATM24260 FE6  CFM C 496     -15.600  57.799  39.210  1.00 23.96          FE
HETATM24261 FE7  CFM C 496     -15.691  59.317  41.332  1.00 23.96          FE
HETATM24262 MO1  CFM C 496     -15.264  60.377  38.829  1.00 23.96          MO
END
"""

vo4_2d1g = """\
HETATM 7543  O1  VO4 A 801      35.514  31.628  -0.119  1.00 16.41           O
HETATM 7544  O2  VO4 A 801      37.896  32.839  -1.212  1.00 15.25           O
HETATM 7545  O3  VO4 A 801      35.244  34.432  -0.759  1.00 16.46           O
HETATM 7546  O4  VO4 A 801      36.799  33.267   1.779  1.00 16.91           O
HETATM 7547  V   VO4 A 801      36.512  33.269  -0.048  1.00 20.49           V
"""

# the vanadate moved along OG-V until the V is 1.95 A from OG
vo4_2d1g_195 = """\
HETATM 7543  O1  VO4 A 801      35.664  31.861  -0.037  1.00 16.41           O
HETATM 7544  O2  VO4 A 801      38.046  33.072  -1.130  1.00 15.25           O
HETATM 7545  O3  VO4 A 801      35.394  34.665  -0.677  1.00 16.46           O
HETATM 7546  O4  VO4 A 801      36.949  33.500   1.861  1.00 16.91           O
HETATM 7547  V   VO4 A 801      36.662  33.502   0.034  1.00 20.49           V
"""

# AlF4 at the site of the vanadate
alf_2d1g = """\
HETATM 7543  F1  ALF A 801      35.514  31.628  -0.119  1.00 16.41           F
HETATM 7544  F2  ALF A 801      37.896  32.839  -1.212  1.00 15.25           F
HETATM 7545  F3  ALF A 801      35.244  34.432  -0.759  1.00 16.46           F
HETATM 7546  F4  ALF A 801      36.799  33.267   1.779  1.00 16.91           F
HETATM 7547 AL   ALF A 801      36.512  33.269  -0.048  1.00 20.49          AL
"""

pdb_2d1g = """\
CRYST1  112.081  144.399  123.859  90.00  90.00  90.00 C 2 2 21
ATOM   1313  N   SER A 175      35.748  37.126   0.029  1.00 24.84           N
ATOM   1314  CA  SER A 175      37.213  37.370   0.034  1.00 25.03           C
ATOM   1315  C   SER A 175      37.690  38.517  -0.852  1.00 24.79           C
ATOM   1316  O   SER A 175      38.573  39.310  -0.466  1.00 25.11           O
ATOM   1317  CB  SER A 175      37.934  36.084  -0.387  1.00 25.48           C
ATOM   1318  OG  SER A 175      37.673  35.075   0.585  1.00 27.96           O
HETATM 7547  V     V A 801      36.512  33.269  -0.048  1.00 20.49           V
END
"""

pdb_1h2f = """\
CRYST1   55.758   55.758  163.586  90.00  90.00  90.00 P 41 21 2
ATOM     66  N   HIS A  10      60.534 -28.699 -17.490  1.00 27.55           N
ATOM     67  CA  HIS A  10      59.246 -28.591 -18.185  1.00 26.33           C
ATOM     68  C   HIS A  10      58.717 -27.154 -18.099  1.00 32.14           C
ATOM     69  O   HIS A  10      58.976 -26.443 -17.119  1.00 32.69           O
ATOM     70  CB  HIS A  10      58.216 -29.559 -17.561  1.00 27.85           C
ATOM     71  CG  HIS A  10      57.928 -29.310 -16.106  1.00 34.89           C
ATOM     72  ND1 HIS A  10      57.049 -28.334 -15.669  1.00 32.42           N
ATOM     73  CD2 HIS A  10      58.406 -29.899 -14.982  1.00 29.74           C
ATOM     74  CE1 HIS A  10      57.007 -28.337 -14.353  1.00 34.10           C
ATOM     75  NE2 HIS A  10      57.827 -29.277 -13.898  1.00 43.70           N
TER
HETATM 1756  O0  VA3 A1209      57.724 -31.243 -11.782  1.00 40.98           O
HETATM 1757  O2  VA3 A1209      56.376 -26.899  -9.202  1.00 46.38           O
HETATM 1758  O3  VA3 A1209      57.289 -28.415 -11.321  1.00 46.14           O
HETATM 1759  O4  VA3 A1209      55.519 -29.601  -9.404  1.00 33.41           O
HETATM 1760  O6  VA3 A1209      58.196 -28.929  -8.535  1.00 47.94           O
HETATM 1761  O7  VA3 A1209      60.743 -29.879  -8.014  1.00 46.40           O
HETATM 1762  O8  VA3 A1209      58.558 -31.482  -7.306  1.00 35.72           O
HETATM 1763  O9  VA3 A1209      59.877 -29.349 -12.142  1.00 38.06           O
HETATM 1764  V1  VA3 A1209      58.157 -29.624 -12.199  1.00 35.97           V
HETATM 1765  V2  VA3 A1209      56.859 -28.520  -9.630  1.00 38.22           V
HETATM 1766  V3  VA3 A1209      59.166 -30.397  -8.507  1.00 39.35           V
END
"""

NOT_PLACED = ('Alcohol H not placed: the O is bound to Ti, Zr, Hf, V, Mo or '
  'W, taken as alkoxide')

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

def test_1dmr_mo_ser():
  '''Ser 147 on Mo loses HG and is listed, and so with V in place of Mo;
  with Zn it keeps HG. An HG supplied on Mo is kept and listed, with
  approach=optimize and with keep_existing_H=True'''
  names, description = run('tst_reduce2_metal_alkoxide_mo', pdb_1dmr)
  assert 'HG' not in names, sorted(names)
  lines = description.splitlines()
  assert NOT_PLACED in lines, description
  assert lines[lines.index(NOT_PLACED) + 1] == ('  HG  SER A 147  (OG  SER A '
    '147 - MO   6MO A 784 1.90 A (geometric))'), description
  pdb_v = pdb_1dmr.replace('MO   6MO A 784', ' V     V A 784').replace(
    '          MO\n', '           V\n')
  assert '6MO' not in pdb_v
  names, description = run('tst_reduce2_metal_alkoxide_v', pdb_v)
  assert 'HG' not in names, sorted(names)
  assert NOT_PLACED in description.splitlines(), description
  pdb_zn = pdb_1dmr.replace('MO   6MO A 784', 'ZN    ZN A 784').replace(
    '          MO\n', '          ZN\n')
  assert '6MO' not in pdb_zn
  names, description = run('tst_reduce2_metal_alkoxide_zn', pdb_zn)
  assert 'HG' in names, sorted(names)
  assert NOT_PLACED not in description, description
  with open('tst_reduce2_metal_alkoxide_zn_out.pdb') as f:
    supplied = f.read().replace('ZN    ZN A 784', 'MO   6MO A 784').replace(
      '          ZN\n', '          MO\n')
  assert '6MO A 784' in supplied
  for args in (['approach=optimize'], ['keep_existing_H=True']):
    names, description = run('tst_reduce2_metal_alkoxide_supplied',
      supplied, args)
    assert 'HG' in names, (args, sorted(names))
    lines = description.splitlines()
    title = [l for l in lines if l.startswith('Supplied alcohol H at metal')]
    assert len(title) == 1, (args, description)
    assert lines[lines.index(title[0]) + 1].startswith('  HG  SER A 147  (OG'
      '  SER A 147 - MO   6MO A 784 1.90 A (geometric))'), (args, description)

def test_femoco_homocitrate():
  '''Homocitrate O7 on Mo1 of FeMo-co (2.35 A in 1QGU, 2.17 A in 1N2C, where
  O7 is the atom of the homocitrate nearest to the Mo; outside the alcohol
  window) keeps HO7'''
  for name, pdb_str in (('1qgu', pdb_1qgu), ('1n2c', pdb_1n2c)):
    names, description = run(f'tst_reduce2_metal_alkoxide_hca_{name}',
      pdb_str)
    assert 'HO7' in names, (name, sorted(names))
    assert NOT_PLACED not in description, (name, description)

def test_2d1g_ser_on_v_and_al():
  '''Ser 175 2.24 A from V, outside the alcohol window, keeps HG, whether
  the V is an ion or the vanadate of the entry. Inside the window (the
  vanadate moved to OG 1.95 A) HG goes, listed; the AlF4 bond is a link and
  HG goes, not listed as an alkoxide'''
  v_ion = [l for l in pdb_2d1g.splitlines(True) if 'V A 801' in l]
  assert len(v_ion) == 1, v_ion
  for name, metal, kept, listed in (
      ('v_ion', v_ion[0], True, False),
      ('vo4', vo4_2d1g, True, False),
      ('vo4_195', vo4_2d1g_195, False, True),
      ('alf', alf_2d1g, False, False)):
    names, description = run(f'tst_reduce2_metal_alkoxide_2d1g_{name}',
      pdb_2d1g.replace(v_ion[0], metal))
    assert ('HG' in names) == kept, (name, sorted(names))
    assert (NOT_PLACED in description) == listed, (name, description)

def test_1h2f_his_on_vanadate():
  '''Only an O is left to the metal rules: His A 10, its NE2 1.77 A from V1
  of the trivanadate (an automatic link), loses HE2 to the link rule
  (approach=place)'''
  names, description = run('tst_reduce2_metal_alkoxide_1h2f', pdb_1h2f,
    ['approach=place'])
  assert 'HE2' not in names, sorted(names)
  assert '  HIS A 10: HE2 on NE2 (Misc. bond)' in description, description

if __name__ == '__main__':
  test_1dmr_mo_ser()
  test_femoco_homocitrate()
  test_2d1g_ser_on_v_and_al()
  test_1h2f_his_on_vanadate()
  print('OK')
