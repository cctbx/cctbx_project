"""reduce2 placement at alcohols bound to Ti, Zr, Hf, V, Mo or W: an O-H whose
O has one heavy neighbour, a C in no double, triple, aromatic or delocalized
bond, bound to one of these metals within the alcohol window (up to 0.15 A
short of the summed covalent radii) is taken as an alkoxide, and reduce2 does
not build its H. Farther out the alcohol is neutral and keeps its H.
Models: 1DMR (DMSO reductase), Ser 147 and Mo 784 (OG 1.90 A), and the same
with V or Zn in place of Mo; 1QGU (nitrogenase MoFe protein), homocitrate
C 501 and FeMo-co C 503 (O7-Mo1 2.35 A); 2D1G, Ser A 175 and the V of
vanadate A 801 (OG 2.24 A), here a V ion.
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

def test_1qgu_homocitrate():
  '''Homocitrate O7 on Mo1 of FeMo-co (2.35 A, outside the alcohol window)
  keeps HO7'''
  names, description = run('tst_reduce2_metal_alkoxide_hca', pdb_1qgu)
  assert 'HO7' in names, sorted(names)
  assert NOT_PLACED not in description, description

def test_2d1g_long_v_ser():
  '''Ser 175 2.24 A from V, outside the alcohol window, keeps HG'''
  names, description = run('tst_reduce2_metal_alkoxide_2d1g', pdb_2d1g)
  assert 'HG' in names, sorted(names)
  assert NOT_PLACED not in description, description

if __name__ == '__main__':
  test_1dmr_mo_ser()
  test_1qgu_homocitrate()
  test_2d1g_long_v_ser()
  print('OK')
