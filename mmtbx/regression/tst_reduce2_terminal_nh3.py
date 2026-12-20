"""
An N terminus of a modified residue whose dictionary does not fit
mod_NH3 (no atom H: 0A0, 004, SAM; or H1-H3 on another atom: 2KZ H2 on CB,
5CA H2 on C2, NPH H3 on C3) keeps the dictionary's N-H names and gets the
missing H under names computed from the dictionary
(mmtbx.monomer_library.terminal_nh3); pdb_interpretation restrains it with
the generated modification NH3-<comp>, also when the output is read again.
Standard residues keep H1-H3 and mod_NH3.
"""
from __future__ import absolute_import, division, print_function
import math
import os
import libtbx.load_env
import iotbx.cif
import iotbx.pdb
import mmtbx.model
import mmtbx.monomer_library.server
from libtbx.utils import null_out, Sorry
from scitbx import matrix
from six.moves import cStringIO as StringIO
from iotbx.cli_parser import run_program
from mmtbx.programs import reduce2
from mmtbx.monomer_library import pdb_interpretation, terminal_nh3
from mmtbx.regression import tst_reduce2_not_placed as tnp
from mmtbx.regression import tst_reduce2_chain_start_ligands as tcs
from mmtbx.regression import tst_monomer_library_terminal_nh3 as tml
from mmtbx.regression import tst_reduce2_free_form_h as tff
from mmtbx.hydrogens import tst_add_hydrogen_11 as t11

pdb_2kz = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  OD1 2KZ A   1      17.085  20.247  20.036  1.00 20.00           O
HETATM    2  CG  2KZ A   1      18.411  20.018  20.124  1.00 20.00           C
HETATM    3  OD2 2KZ A   1      18.822  18.892  20.330  1.00 20.00           O
HETATM    4  CB  2KZ A   1      19.356  21.125  19.970  1.00 20.00           C
HETATM    5  CA  2KZ A   1      20.688  20.877  19.924  1.00 20.00           C
HETATM    6  N   2KZ A   1      21.584  21.923  19.934  1.00 20.00           N
HETATM    7  C   2KZ A   1      21.181  19.479  19.862  1.00 20.00           C
HETATM    8  O   2KZ A   1      20.664  18.687  19.102  1.00 20.00           O
HETATM    9  OXT 2KZ A   1      22.202  19.090  20.650  1.00 20.00           O
END
"""

pdb_5ca = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  N   5CA A   1      17.247  23.037  19.482  1.00 20.00           N
HETATM    2  CA  5CA A   1      16.549  22.018  20.277  1.00 20.00           C
HETATM    3  CB  5CA A   1      15.076  22.407  20.424  1.00 20.00           C
HETATM    4  SG  5CA A   1      14.955  24.013  21.258  1.00 20.00           S
HETATM    5  C   5CA A   1      16.650  20.684  19.583  1.00 20.00           C
HETATM    6  O   5CA A   1      16.907  20.634  18.399  1.00 20.00           O
HETATM    7  N3S 5CA A   1      16.454  19.547  20.279  1.00 20.00           N
HETATM    8  S   5CA A   1      16.565  18.081  19.517  1.00 20.00           S
HETATM    9  O1S 5CA A   1      16.364  17.103  20.529  1.00 20.00           O
HETATM   10  O2S 5CA A   1      15.795  18.204  18.329  1.00 20.00           O
HETATM   11  O5' 5CA A   1      18.007  17.913  19.060  1.00 20.00           O
HETATM   12  C5' 5CA A   1      18.776  17.608  20.225  1.00 20.00           C
HETATM   13  C4' 5CA A   1      20.244  17.426  19.833  1.00 20.00           C
HETATM   14  O4' 5CA A   1      20.788  18.678  19.382  1.00 20.00           O
HETATM   15  C3' 5CA A   1      21.063  16.982  21.060  1.00 20.00           C
HETATM   16  O3' 5CA A   1      21.676  15.712  20.828  1.00 20.00           O
HETATM   17  C2' 5CA A   1      22.142  18.086  21.212  1.00 20.00           C
HETATM   18  O2' 5CA A   1      23.410  17.516  21.546  1.00 20.00           O
HETATM   19  C1' 5CA A   1      22.172  18.708  19.793  1.00 20.00           C
HETATM   20  N9  5CA A   1      22.667  20.086  19.840  1.00 20.00           N
HETATM   21  C8  5CA A   1      21.910  21.210  19.993  1.00 20.00           C
HETATM   22  N7  5CA A   1      22.674  22.264  19.992  1.00 20.00           N
HETATM   23  C5  5CA A   1      23.965  21.884  19.839  1.00 20.00           C
HETATM   24  C6  5CA A   1      25.193  22.564  19.766  1.00 20.00           C
HETATM   25  N6  5CA A   1      25.244  23.944  19.858  1.00 20.00           N
HETATM   26  N1  5CA A   1      26.303  21.851  19.607  1.00 20.00           N
HETATM   27  C2  5CA A   1      26.264  20.535  19.519  1.00 20.00           C
HETATM   28  N3  5CA A   1      25.137  19.856  19.582  1.00 20.00           N
HETATM   29  C4  5CA A   1      23.977  20.482  19.745  1.00 20.00           C
END
"""

pdb_sam = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1           1
HETATM    1  N   SAM A   1       7.950  14.496  15.920  1.00 20.00           N
HETATM    2  CA  SAM A   1       8.588  15.790  15.642  1.00 20.00           C
HETATM    3  C   SAM A   1       7.601  16.699  14.955  1.00 20.00           C
HETATM    4  O   SAM A   1       6.730  16.227  14.244  1.00 20.00           O
HETATM    5  OXT SAM A   1       7.674  17.906  15.111  1.00 20.00           O
HETATM    6  CB  SAM A   1       9.801  15.576  14.735  1.00 20.00           C
HETATM    7  CG  SAM A   1      10.857  14.756  15.480  1.00 20.00           C
HETATM    8  SD  SAM A   1      12.296  14.503  14.405  1.00 20.00           S
HETATM    9  CE  SAM A   1      11.662  13.181  13.337  1.00 20.00           C
HETATM   10  C5' SAM A   1      13.352  13.532  15.515  1.00 20.00           C
HETATM   11  C4' SAM A   1      14.662  13.191  14.804  1.00 20.00           C
HETATM   12  O4' SAM A   1      15.421  14.390  14.574  1.00 20.00           O
HETATM   13  C3' SAM A   1      15.517  12.268  15.694  1.00 20.00           C
HETATM   14  O3' SAM A   1      15.769  11.023  15.039  1.00 20.00           O
HETATM   15  C2' SAM A   1      16.840  13.055  15.891  1.00 20.00           C
HETATM   16  O2' SAM A   1      17.968  12.181  15.813  1.00 20.00           O
HETATM   17  C1' SAM A   1      16.815  14.036  14.691  1.00 20.00           C
HETATM   18  N9  SAM A   1      17.627  15.222  14.975  1.00 20.00           N
HETATM   19  C8  SAM A   1      17.191  16.380  15.548  1.00 20.00           C
HETATM   20  N7  SAM A   1      18.176  17.224  15.651  1.00 20.00           N
HETATM   21  C5  SAM A   1      19.304  16.663  15.153  1.00 20.00           C
HETATM   22  C6  SAM A   1      20.635  17.087  15.003  1.00 20.00           C
HETATM   23  N6  SAM A   1      21.028  18.347  15.419  1.00 20.00           N
HETATM   24  N1  SAM A   1      21.509  16.249  14.454  1.00 20.00           N
HETATM   25  C2  SAM A   1      21.143  15.044  14.056  1.00 20.00           C
HETATM   26  N3  SAM A   1      19.908  14.605  14.176  1.00 20.00           N
HETATM   27  C4  SAM A   1      18.966  15.370  14.718  1.00 20.00           C
END
"""

# NPH A 117 of a local model, cut to NPH-VAL-MET, renumbered from 1
pdb_nph = """\
CRYST1   80.020   97.150   49.850  90.00  90.00  90.00 C 2 2 21
HETATM 1819  N   NPH A   1      23.870  15.268 -50.490  1.00 25.06           N
HETATM 1820  CA  NPH A   1      23.515  14.664 -49.210  1.00 22.94           C
HETATM 1821  CB  NPH A   1      23.658  15.702 -48.113  1.00 21.44           C
HETATM 1822  SG  NPH A   1      25.281  16.410 -47.839  1.00 31.29           S
HETATM 1823  CD  NPH A   1      25.498  16.310 -46.059  0.50 33.70           C
HETATM 1824  CE  NPH A   1      26.971  16.492 -45.820  0.50 39.92           C
HETATM 1825  OZ  NPH A   1      27.815  15.348 -45.806  0.50 43.26           O
HETATM 1826  NZ  NPH A   1      27.411  17.709 -45.649  0.50 43.87           N
HETATM 1827  C6  NPH A   1      28.830  18.015 -45.436  0.50 51.14           C
HETATM 1828  C5  NPH A   1      29.800  17.009 -45.411  0.50 51.26           C
HETATM 1829  C6A NPH A   1      29.195  19.344 -45.262  0.50 52.54           C
HETATM 1830  C4A NPH A   1      31.137  17.332 -45.219  0.50 52.42           C
HETATM 1831  C10 NPH A   1      30.543  19.684 -45.064  0.50 54.23           C
HETATM 1832  C7  NPH A   1      28.201  20.331 -45.288  0.50 53.28           C
HETATM 1833  C4  NPH A   1      32.087  16.314 -45.202  0.50 53.40           C
HETATM 1834  C1A NPH A   1      31.522  18.669 -45.046  0.50 55.19           C
HETATM 1835  N10 NPH A   1      30.892  21.027 -44.889  0.50 53.87           N
HETATM 1836  C8  NPH A   1      28.549  21.670 -45.111  0.50 54.83           C
HETATM 1837  C3  NPH A   1      33.439  16.599 -45.020  0.50 53.96           C
HETATM 1838  N1  NPH A   1      32.879  18.963 -44.861  0.50 57.78           N
HETATM 1839  C9  NPH A   1      29.889  22.011 -44.911  0.50 55.29           C
HETATM 1840  C2  NPH A   1      33.832  17.924 -44.852  0.50 55.79           C
HETATM 1841  C   NPH A   1      22.061  14.206 -49.245  1.00 23.82           C
HETATM 1842  O   NPH A   1      21.158  15.023 -49.423  1.00 24.62           O
ATOM   1855  N   VAL A   2      21.831  12.913 -49.037  1.00 28.67           N
ATOM   1856  CA  VAL A   2      20.474  12.371 -49.062  1.00 33.96           C
ATOM   1857  C   VAL A   2      20.069  11.729 -47.737  1.00 36.17           C
ATOM   1858  O   VAL A   2      20.854  11.018 -47.109  1.00 40.12           O
ATOM   1859  CB  VAL A   2      20.297  11.336 -50.209  1.00 39.91           C
ATOM   1860  CG1 VAL A   2      18.831  10.915 -50.336  1.00 38.68           C
ATOM   1861  CG2 VAL A   2      20.791  11.918 -51.524  1.00 43.67           C
ATOM   1871  N   MET A   3      18.829  11.986 -47.328  1.00 39.11           N
ATOM   1872  CA  MET A   3      18.273  11.449 -46.092  1.00 39.84           C
ATOM   1873  C   MET A   3      16.761  11.361 -46.256  1.00 45.51           C
ATOM   1874  O   MET A   3      16.066  12.375 -46.173  1.00 45.08           O
ATOM   1875  CB  MET A   3      18.616  12.370 -44.916  1.00 46.77           C
ATOM   1876  CG  MET A   3      19.314  11.688 -43.740  1.00 45.80           C
ATOM   1877  SD  MET A   3      18.225  10.980 -42.492  1.00 41.41           S
ATOM   1878  CE  MET A   3      17.987   9.359 -43.118  1.00 44.09           C
END
"""

# residue 1, peptide-bonded to a GLY; dictionary N-H names; carbon H and
# its carbon; N-CA ideal (mod_NH3's 1.491 for an sp3 CA, the dictionary's
# for 2KZ's sp2 CA)
CONVERTED = [
  ('2KZ', tnp.with_next_gly(pdb_2kz), ['H', 'H3', 'HN3'], ('H2', 'CB'), 1.402),
  ('5CA', tnp.with_next_gly(pdb_5ca), ['H', 'HN2', 'HN3'], ('H2', 'C2'),
    1.491),
  ('NPH', pdb_nph, ['H', 'H2', 'HN3'], ('H3', 'C3'), 1.491),
  ('0A0', tnp.with_next_gly(tnp.pdb_0a0), ['HN1', 'HN2', 'HN3'], None, 1.491),
  ('004', tnp.with_next_gly(tnp.pdb_004), ['HN', 'HNA', 'HNB'], None, 1.491),
  ('SAM', tnp.with_next_gly(pdb_sam), ['HN1', 'HN2', 'HN3'], None, 1.491)]

_runs = {}

def run(prefix, pdb_str, *args):
  """reduce2 on pdb_str (once per input and arguments): the output
  hierarchy, the description, the output file name."""
  key = (pdb_str, args)
  if key not in _runs:
    prefix = 'tst_reduce2_terminal_nh3_' + prefix
    fn, out, txt = prefix + '.pdb', prefix + '_out.pdb', prefix + '.txt'
    with open(fn, 'w') as f:
      f.write(pdb_str)
    for p in (out, txt):
      if os.path.exists(p): os.remove(p)
    cifs = []
    names = tml.old_residue_names(pdb_str)
    for comp, text in tml.OLD_DICTIONARIES:
      if comp not in names: continue
      cifs.append('tst_reduce2_terminal_nh3_%s_old.cif' % comp)
      with open(cifs[-1], 'w') as f:
        f.write(text)
    run_program(program_class=reduce2.Program, logger=StringIO(), args=[fn,
      'output.filename=' + out, 'output.description_file_name=' + txt,
      'overwrite=True'] + cifs + list(args))
    with open(txt) as f:
      description = f.read()
    _runs[key] = (iotbx.pdb.input(out).construct_hierarchy(), description,
      out)
  return _runs[key]

_mon_lib_srv = []
def reread(fn):
  """The output processed as phenix.refine reads it: the model, the
  residue names with their modifications."""
  with open(fn) as f:
    restraint_objects = tml.old_dictionaries(f.read())
  m = mmtbx.model.manager(model_input=iotbx.pdb.input(fn),
    restraint_objects=restraint_objects, log=null_out())
  m.process(make_restraints=True)
  if not _mon_lib_srv:
    _mon_lib_srv.append(tml.server())
    _mon_lib_srv.append(mmtbx.monomer_library.server.ener_lib())
  p = pdb_interpretation.process(mon_lib_srv=_mon_lib_srv[0],
    ener_lib=_mon_lib_srv[1], log=null_out(), pdb_inp=iotbx.pdb.input(fn),
    substitute_non_crystallographic_unit_cell_if_necessary=True)
  names = set(mm.residue_name for mm in
    p.all_chain_proxies.all_monomer_mappings)
  return m, names

def partners(m):
  """{i_seq: [bonded i_seq]} from the bond restraints"""
  result = {}
  for prx in m.get_restraints_manager().geometry.pair_proxies(
      ).bond_proxies.simple:
    i, j = prx.i_seqs
    result.setdefault(i, []).append(j)
    result.setdefault(j, []).append(i)
  return result

def is_hd(a):
  return a.element.strip().upper() in ('H', 'D')

def first_rg(h):
  return h.models()[0].chains()[0].residue_groups()[0]

def h_on_n(h, altloc=''):
  """names of the H/D within 1.3 A of the N of residue 1, conformer altloc
  (and the blank group)"""
  rg = first_rg(h)
  ns = [a for a in rg.atoms() if a.name.strip() == 'N' and
        a.parent().altloc in ('', altloc)]
  return sorted(a.name.strip() for ag in rg.atom_groups()
    if ag.altloc == altloc for a in ag.atoms()
    if is_hd(a) and [n for n in ns if a.distance(n) < 1.3])

def worst_angle_at_n(m):
  """largest |model - ideal| of the angles at N of the first residue with
  an H"""
  atoms = m.get_hierarchy().atoms()
  first = first_rg(m.get_hierarchy()).memory_id()
  worst = 0
  for prx in m.get_restraints_manager().geometry.angle_proxies:
    x, y, z = [atoms[i] for i in prx.i_seqs]
    if y.name.strip() != 'N' or y.parent().parent().memory_id() != first:
      continue
    if not (is_hd(x) or is_hd(z)): continue
    d = math.degrees((matrix.col(x.xyz) - matrix.col(y.xyz)).angle(
      matrix.col(z.xyz) - matrix.col(y.xyz)))
    worst = max(worst, abs(d - prx.angle_ideal))
  return worst

def unrestrained_h(m):
  bonded = partners(m)
  return [a.id_str() for a in first_rg(m.get_hierarchy()).atoms()
    if is_hd(a) and a.i_seq not in bonded]

def test_converted_termini():
  # names on N, the carbon H on its carbon, every H restrained in the
  # output read again, with NH3-<comp>; N-CA as mod_NH3 for an sp3 CA
  for comp, pdb_str, names, carbon_h, n_ca in CONVERTED:
    h, _, out = run(comp, pdb_str)
    assert h_on_n(h) == names, (comp, h_on_n(h))
    if carbon_h is not None:
      ag = first_rg(h).atom_groups()[0]
      heavy = [a for a in ag.atoms() if not is_hd(a)]
      x = ag.get_atom(carbon_h[0])
      near = sorted(heavy, key=lambda a: a.distance(x))[0]
      assert near.name.strip() == carbon_h[1] and near.distance(x) < 1.2, \
        (comp, near.name, near.distance(x))
    m, residue_names = reread(out)
    assert '%s%%NH3-%s' % (comp, comp) in residue_names, (comp,
      residue_names)
    assert unrestrained_h(m) == [], (comp, unrestrained_h(m))
    atoms = m.get_hierarchy().atoms()
    ideal = [prx.distance_ideal for prx in m.get_restraints_manager(
      ).geometry.pair_proxies().bond_proxies.simple
      if sorted(atoms[i].name.strip() for i in prx.i_seqs) == ['CA', 'N']
      and atoms[prx.i_seqs[0]].parent().resname.strip() == comp]
    assert len(ideal) == 1 and abs(ideal[0] - n_ca) < 1.e-3, (comp, ideal)
    assert worst_angle_at_n(m) < 1.0, (comp, worst_angle_at_n(m))

def test_standard_terminus():
  # ALA: H1-H3 and mod_NH3, as before
  h, _, out = run('ALA', tcs.pdb_ala_gly)
  assert h_on_n(h) == ['H1', 'H2', 'H3'], h_on_n(h)
  m, residue_names = reread(out)
  assert 'ALA%NH3' in residue_names, residue_names
  assert unrestrained_h(m) == []

def turned_b(pdb_str):
  """blank N, every other atom of residue 1 in A and B (B turned 35 deg
  about N-C)"""
  lines = pdb_str.splitlines()
  xyz = lambda l: matrix.col((float(l[30:38]), float(l[38:46]),
    float(l[46:54])))
  first = [l for l in lines if l[:6] in ('ATOM  ', 'HETATM') and
           l[22:26].strip() == '1']
  n = xyz([l for l in first if l[12:16] == ' N  '][0])
  c = xyz([l for l in first if l[12:16] == ' C  '][0])
  rot = (c - n).axis_and_angle_as_r3_rotation_matrix(35, deg=True)
  result = []
  for l in lines:
    if l not in first or l[12:16] == ' N  ':
      result.append(l)
      continue
    result.append(l[:16] + 'A' + l[17:54] + '  0.50' + l[60:])
    result.append(l[:16] + 'B' + l[17:30] + '%8.3f%8.3f%8.3f' %
      tuple(rot * (xyz(l) - n) + n) + '  0.50' + l[60:])
  return '\n'.join(result) + '\n'

def with_ala(pdb_str, own):
  """residue 1 as conformer own, ALA (N CA C O CB) as the other"""
  other = 'B' if own == 'A' else 'A'
  result = []
  for l in pdb_str.splitlines():
    if not (l[:6] in ('ATOM  ', 'HETATM') and l[22:26].strip() == '1'):
      result.append(l)
      continue
    mine = [l[:16] + own + l[17:54] + '  0.50' + l[60:]]
    ala = []
    if l[12:16].strip() in ('N', 'CA', 'C', 'O', 'CB'):
      ala = [l[:16] + other + 'ALA' + l[20:54] + '  0.50' + l[60:]]
    result += mine + ala if own == 'A' else ala + mine
  return '\n'.join(result) + '\n'

def test_split_ca():
  # a blank N with CA in A and B: all three N-H in each conformer, none in
  # the blank group, angles at N at their ideal values
  for comp, pdb_str, names, _, _ in CONVERTED[:1] + CONVERTED[3:4]:
    h, _, out = run(comp + '_split', turned_b(pdb_str))
    assert h_on_n(h) == [], (comp, h_on_n(h))
    for alt in 'AB':
      assert h_on_n(h, alt) == names, (comp, alt, h_on_n(h, alt))
    m, _ = reread(out)
    assert unrestrained_h(m) == [], (comp, unrestrained_h(m))
    assert worst_angle_at_n(m) < 1.0, (comp, worst_angle_at_n(m))
    # the three N-H supplied in the blank group (keep_existing_H): they
    # follow the split CA too, computed names included
    h = h.deep_copy()
    rg = first_rg(h)
    blank = [ag for ag in rg.atom_groups() if ag.altloc == ''][0]
    for ag in rg.atom_groups():
      for name in names:
        a = ag.get_atom(name)
        if a is None: continue
        if ag.altloc == 'A':
          x = a.detached_copy()
          x.set_occ(1.0)
          blank.append_atom(x)
        ag.remove_atom(a)
    h, _, out = run(comp + '_split_blank_h', h.as_pdb_string(
      crystal_symmetry=iotbx.pdb.input(source_info=None,
      lines=pdb_str).crystal_symmetry()), 'keep_existing_H=True')
    assert h_on_n(h) == [], (comp, h_on_n(h))
    for alt in 'AB':
      assert h_on_n(h, alt) == names, (comp, alt, h_on_n(h, alt))
    m, _ = reread(out)
    assert unrestrained_h(m) == [], (comp, unrestrained_h(m))
    assert worst_angle_at_n(m) < 1.0, (comp, worst_angle_at_n(m))

def test_mixed_alternates():
  # 0A0 or 2KZ with ALA as the other conformer, in both orders: each by its
  # own dictionary (ALA H1-H3, as for a standard residue)
  for comp, pdb_str, names, _, _ in CONVERTED[:1] + CONVERTED[3:4]:
    for own in 'AB':
      h, _, out = run('%s_ala_%s' % (comp, own), with_ala(pdb_str, own))
      other = 'B' if own == 'A' else 'A'
      assert h_on_n(h, own) == names, (comp, own, h_on_n(h, own))
      assert h_on_n(h, other) == ['H1', 'H2', 'H3'], (comp, own,
        h_on_n(h, other))
      m, _ = reread(out)
      assert unrestrained_h(m) == [], (comp, own, unrestrained_h(m))
      assert worst_angle_at_n(m) < 1.0, (comp, own, worst_angle_at_n(m))

def supplied(comp):
  """the converted output with the N-H named H1, H2, H3 (as master wrote
  2KZ: H2 on N, none on CB)"""
  h, _, _ = run(comp, [c[1] for c in CONVERTED if c[0] == comp][0])
  h = h.deep_copy()
  ag = first_rg(h).atom_groups()[0]
  names = h_on_n(h)
  for a in list(ag.atoms()):
    if is_hd(a) and a.name.strip() not in names:
      if a.name.strip() == 'H2': ag.remove_atom(a)
  for old, new in zip(names, ('H1', 'H2', 'H3')):
    ag.get_atom(old).set_name((' ' + new).ljust(4))
  return h.as_pdb_string(crystal_symmetry=iotbx.pdb.input(source_info=None,
    lines=[c[1] for c in CONVERTED if c[0] == comp][0]).crystal_symmetry())

def test_supplied_h1_h3():
  # keep_existing_H: supplied H1-H3 the dictionary lacks are never parented
  # by name: listed as unknown, not renamed, with the message; the terminus
  # is built with the dictionary's names. 2KZ's supplied H2 (CB's name) is
  # the name-collision line; H2 goes back to CB; its H3 is one of its
  # terminal names (GeoStd's 2KZ has a lone H on N since 2026-12-18: H, H3,
  # HN3; before H, H4, H5 and H3 unknown too)
  for comp, unknown, names in (('0A0', 'H1, H2, H3', 'HN1, HN2, HN3'),
                               ('2KZ', 'H1', 'H, H3, HN3')):
    h, description, _ = run(comp + '_supplied', supplied(comp),
      'keep_existing_H=True')
    line = ('%s %s A 1: on N, not in the %s dictionary (its terminal N-H: '
      '%s); listed as unknown atoms, not renamed; reduce2 without '
      'keep_existing_H rebuilds them' % (unknown, comp, comp, names))
    assert line in [l.strip() for l in description.splitlines()], \
      description
    assert h_on_n(h) == names.split(', '), (comp, h_on_n(h))
  assert ('H2 2KZ A 1: within bond length of N, but the 2KZ dictionary '
    'bonds H2 to CB; not renamed; name collision unresolved' in
    [l.strip() for l in description.splitlines()]), description
  # a free 0A0 (no next residue: not converted) with a supplied H1: no
  # promise of a terminus it does not get
  h, description, _ = run('0A0_free_supplied', tnp.pdb_0a0_supplied_h1(),
    'keep_existing_H=True')
  assert 'on N, not in the 0A0 dictionary' not in description, description
  assert 'terminal conversion not applied' in description, description

def test_master_written_file():
  # 2KZ with H1-H3 on N read as is: mod_NH3 is not applied (it would take
  # CB's H2), H1 is an unknown atom (H3 is a terminal name of the entry
  # since GeoStd of 2026-12-18); never the apply_mod() error
  mon_lib_srv = mmtbx.monomer_library.server.server()
  nh3 = mon_lib_srv.mod_mod_id_dict['NH3']
  assert terminal_nh3.mod_takes_name(
    mon_lib_srv.get_comp_comp_id_direct('2KZ'), nh3)
  assert not terminal_nh3.mod_takes_name(
    mon_lib_srv.get_comp_comp_id_direct('SCY'), nh3)
  m = mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=supplied('2KZ')), log=null_out())
  try:
    m.process(make_restraints=True)
  except Sorry as e:
    assert 'apply_mod' not in str(e), str(e)
    # H1
    assert 'unknown nonbonded energy type symbols: 1' in str(e), str(e)
  else:
    raise AssertionError('no stop on unknown H1')

NEUTRON = ('all_hd', 'hd_and_h', 'hd_and_d', 'all_d')

def kept_pair(od1=None):
  """2KZ with a blank N, CA etc. in A and B (0.5/0.5) and a supplied H/D
  pair on N (0.3/0.7, B 21/31); od1: OD1's occupancy in both conformers"""
  lines = turned_b(tnp.with_next_gly(pdb_2kz)).splitlines()
  n = [l for l in lines if l[12:16] == ' N  ' and '2KZ' in l][0]
  h, _, _ = run('2KZ_split', turned_b(tnp.with_next_gly(pdb_2kz)))
  # the site: the conformer A H of the run without it
  x = [a for a in first_rg(h).atoms() if a.name.strip() == 'H' and
       a.parent().altloc == 'A'][0].xyz
  if od1 is not None:
    lines = [l[:54] + '%6.2f' % od1 + l[60:] if l[12:16] == ' OD1' else l
      for l in lines]
  i = lines.index(n) + 1
  pair = [
    'HETATM   16  H  C2KZ A   1    %8.3f%8.3f%8.3f  0.30 21.00           H'
      % x,
    'HETATM   17  D  D2KZ A   1    %8.3f%8.3f%8.3f  0.70 31.00           D'
      % x]
  return '\n'.join(lines[:i] + pair + lines[i:]) + '\n'

def test_neutron():
  # 0A0: each option read again with every H/D bonded, the three N-H sites
  # under the dictionary's names. A supplied H/D pair on a blank N under a
  # split CA: one isotope per conformer at its occupancy as placed (0.5 +
  # 0.5 = the input 1.0; with OD1 at 0.4 the conformer has no single value:
  # 0.49, as without the pair), the supplied B, every record used
  for option in NEUTRON:
    h, description, out = run('0A0_' + option,
      tnp.with_next_gly(tnp.pdb_0a0), 'neutron_option=' + option)
    rg = first_rg(h)
    n = [a for a in rg.atoms() if a.name.strip() == 'N'][0]
    on_n = [a.name.strip() for a in rg.atoms() if is_hd(a) and
      a.distance(n) < 1.3]
    assert set('H' + x[1:] for x in on_n) == set(['HN1', 'HN2', 'HN3']), \
      (option, on_n)
    m, _ = reread(out)
    assert unrestrained_h(m) == [], (option, unrestrained_h(m))
    h, description, out = run('pair_' + option, kept_pair(),
      'keep_existing_H=True', 'neutron_option=' + option)
    site = [a for a in first_rg(h).atoms() if a.name.strip() in ('H', 'D')]
    assert sorted((a.parent().altloc, a.occ) for a in site) == [
      ('A', 0.5), ('B', 0.5)], (option, [(a.id_str(), a.occ) for a in site])
    assert [a.b for a in site if a.name.strip() == 'D'] in ([], [31.0]*2), \
      (option, [(a.id_str(), a.b) for a in site])
    assert 'Input values not used' not in description, description
    m, _ = reread(out)
    assert unrestrained_h(m) == [], (option, unrestrained_h(m))
    h, description, out = run('pair_od1_' + option, kept_pair(od1=0.4),
      'keep_existing_H=True', 'neutron_option=' + option)
    site = [a for a in first_rg(h).atoms() if a.name.strip() in ('H', 'D')]
    assert sorted((a.parent().altloc, a.occ) for a in site) == [
      ('A', 0.49), ('B', 0.49)], (option, [(a.id_str(), a.occ) for a in site])
    assert 'Input values not used' not in description, description

def test_metal_bound_start():
  # 0A0 at a chain start with its N 2.1 A from a Zn (default
  # metal_bound_amines_as_nh2): NH2, listed as for a standard residue
  lines = tnp.with_next_gly(tnp.pdb_0a0).splitlines()
  xyz = lambda name: matrix.col([float(x) for x in [l for l in lines
    if l[12:16] == name and '0A0' in l][0][30:54].split()])
  n, ca, c = xyz(' N  '), xyz(' CA '), xyz(' C  ')
  a = (ca - n).normalize()
  q = (c - ca)
  q = (q - a * q.dot(a)).normalize() * -1
  t = math.radians(109.5)
  zn = n + (a * math.cos(t) + q * math.sin(t)) * 2.1
  i = max(k for k, l in enumerate(lines) if l[:6] in ('ATOM  ', 'HETATM'))
  lines.insert(i + 1, 'HETATM   99 ZN    ZN B   1    %8.3f%8.3f%8.3f  1.00 '
    '20.00          ZN' % tuple(zn))
  h, description, _ = run('0A0_zn', '\n'.join(lines) + '\n')
  assert h_on_n(h) == ['HN2', 'HN3'], h_on_n(h)
  assert 'N 0A0 A 1: metal-bound chain start, placed as NH2' in \
    [l.strip() for l in description.splitlines()], description

def geostd_peptide(comp):
  """comp's GeoStd ideal heavy atoms as residue 1 (+20 A, P1 cell of 40 A)
  with a GLY 2 peptide-bonded to it. From the old dictionary where the
  tests supply one (tml.OLD_DICTIONARIES), else from GeoStd; None if comp is
  in neither"""
  old = dict(tml.OLD_DICTIONARIES)
  if comp in old:
    cif = iotbx.cif.reader(input_string=old[comp]).model()
  else:
    path = libtbx.env.find_in_repositories(relative_path='chem_data/geostd/'
      '%s/data_%s.cif' % (comp[0].lower(), comp), test=os.path.isfile)
    if path is None: return None
    cif = iotbx.cif.reader(file_path=path).model()
  loop = cif['comp_' + comp].get_loop('_chem_comp_atom')
  lines = ['CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1']
  for i, name in enumerate(loop['_chem_comp_atom.atom_id']):
    e = loop['_chem_comp_atom.type_symbol'][i]
    if e.upper() in ('H', 'D'): continue
    xyz = [float(loop['_chem_comp_atom.' + k][i]) + 20 for k in 'xyz']
    lines.append('HETATM%5d %-4s %3s A   1    %8.3f%8.3f%8.3f  1.00 20.00'
      '          %2s' % (len(lines), name if len(name) == 4 else ' ' + name,
      comp, xyz[0], xyz[1], xyz[2], e))
  return tnp.with_next_gly('\n'.join(lines) + '\nEND\n')

def h_forms(names):
  return sorted(set('H' + x[1:] if x[:1] == 'D' else x for x in names))

def check_reread(label, out, comp):
  """the output read again: NH3-<comp> applied (no NH2/NH1 rule), every H
  restrained, each angle at N within 1 deg of its restraint"""
  m, residue_names = reread(out)
  mods = [x for x in residue_names if x.startswith(comp + '%')]
  assert mods == ['%s%%NH3-%s' % (comp, comp)], (label, residue_names)
  assert unrestrained_h(m) == [], (label, unrestrained_h(m))
  assert worst_angle_at_n(m) < 1.0, (label, worst_angle_at_n(m))

def test_computed_rule_names():
  # a computed name that pdb_interpretation's name rules also test (0AA,
  # CTE: HN2 -> mod_NH2) is restrained by NH3-<comp>, in every neutron
  # option, read again with the angles at N at their restraints
  # (0AA, CTE, BB8, MH8, TY2 from the dictionaries of tml.OLD_DICTIONARIES:
  # GeoStd's CTE has H, HN1 since 2026-11-25, BB8, MH8, TY2 H, HA2; with an
  # atom H the entry gets mod_NH3 and H1, H2, H3)
  for comp, names in (('0AA', ['HA2', 'HN1', 'HN2']),
                      ('CTE', ['HN', 'HN1', 'HN2'])):
    pdb_str = geostd_peptide(comp)
    if pdb_str is None:
      print('Skipping %s in test_computed_rule_names: no dictionary' % comp)
      continue
    for option in ('none', 'all_h') + NEUTRON:
      label = '%s_%s' % (comp, option)
      h, _, out = run(label, pdb_str, 'neutron_option=' + option)
      rg = first_rg(h)
      n = [a for a in rg.atoms() if a.name.strip() == 'N'][0]
      on_n = [a.name.strip() for a in rg.atoms() if is_hd(a) and
        a.distance(n) < 1.3]
      assert h_forms(on_n) == names, (label, on_n)
      check_reread(label, out, comp)
  for comp in ('0AB', 'BB8', 'DGH', 'MH8', 'TY2'):
    pdb_str = geostd_peptide(comp)
    if pdb_str is None:
      print('Skipping %s in test_computed_rule_names: no dictionary' % comp)
      continue
    h, _, out = run(comp, pdb_str)
    assert len(h_on_n(h)) == 3, (comp, h_on_n(h))
    check_reread(comp, out, comp)

def test_imine():
  # an imine N (N=CA) is not built as NH3. With an H on N in the entry it
  # keeps its dictionary placement, listed: ITR its single HN (as on
  # master), 4VI and FOO their H (master: H1-H3, 4VI's H1 taken from NE); no
  # NH3 modification. HHI has no H on N since GeoStd of 2026-12-18: its one
  # H is HN, restrained by mod_NH1 when read again, in the N=CA plane
  listed = ('N %s A 1: N=CA not a single bond in the dictionary (imine N): '
    'terminal conversion not supported; dictionary placement retained')
  for comp, names, mod in (('HHI', ['HN'], 'HHI%NH1'), ('ITR', ['HN'], 'ITR'),
                           ('4VI', ['H'], '4VI'), ('FOO', ['H'], 'FOO')):
    pdb_str = geostd_peptide(comp)
    if pdb_str is None:
      print('Skipping test_imine: chem_data not available')
      return
    h, description, out = run(comp, pdb_str)
    assert h_on_n(h) == names, (comp, h_on_n(h))
    assert ((listed % comp) in [l.strip() for l in
      description.splitlines()]) == ('%' not in mod), description
    m, residue_names = reread(out)
    assert [x for x in residue_names if x.startswith(comp)] == [mod], \
      (comp, residue_names)
    assert unrestrained_h(m) == [], (comp, unrestrained_h(m))
    assert worst_angle_at_n(m) < 1.0, (comp, worst_angle_at_n(m))
  # HHI: 0.96 A (mod_NH1), also free and whatever its number; none in a
  # chain or under no_charge
  h, _, _ = run('HHI', geostd_peptide('HHI'))
  assert n_h_lengths(h) == [0.96], n_h_lengths(h)
  h, _, out = run('HHI_free5', free(geostd_peptide('HHI'), 5))
  assert h_on_n(h) == ['HN'], h_on_n(h)
  m, residue_names = reread(out)
  assert 'HHI%NH1' in residue_names and unrestrained_h(m) == [], residue_names
  h, _, _ = run('HHI_no_charge', geostd_peptide('HHI'),
    'n_terminal_charge=no_charge')
  assert h_on_n(h) == [], h_on_n(h)

def free(pdb_str, resseq):
  """the first residue of pdb_str alone, numbered resseq"""
  return '\n'.join(l[:22] + '%4d' % resseq + l[26:]
    if l.startswith('HETATM') else l for l in pdb_str.splitlines()
    if not l.startswith('ATOM')) + '\n'

def n_h_lengths(h, altloc=''):
  """the N-H lengths of the first residue, conformer altloc, 0.01 A"""
  rg = first_rg(h)
  ns = [a for a in rg.atoms() if a.name.strip() == 'N' and
        a.parent().altloc in ('', altloc)]
  return sorted(round(a.distance(n), 2) for ag in rg.atom_groups()
    if ag.altloc == altloc for a in ag.atoms() if is_hd(a)
    for n in ns if a.distance(n) < 1.3)

KEYWORDS = ('residue_one', 'first_in_chain', 'all_chain_starts')

def test_free_amino_acid():
  # an entry without its leaving atoms (GeoStd since 2026-12-18), linked to
  # nothing at N and with no next residue, is a free amino acid: NH3
  # whatever its number, under every n_terminal_charge but no_charge (the
  # one H of the entry, listed). Read again: mod_NH3, every H restrained
  pdb_str = geostd_peptide('DNE')
  if pdb_str is None:
    print('Skipping test_free_amino_acid: chem_data not available')
    return
  for resseq in (1, 5):
    for keyword in KEYWORDS:
      label = 'DNE_free%d_%s' % (resseq, keyword)
      h, _, out = run(label, free(pdb_str, resseq),
        'n_terminal_charge=' + keyword)
      assert h_on_n(h) == ['H1', 'H2', 'H3'], (label, h_on_n(h))
      assert n_h_lengths(h) == [0.89] * 3, (label, n_h_lengths(h))
      m, residue_names = reread(out)
      assert sorted(residue_names) == ['DNE%NH3'], (label, residue_names)
      assert unrestrained_h(m) == [], (label, unrestrained_h(m))
      assert worst_angle_at_n(m) < 1.0, (label, worst_angle_at_n(m))
    label = 'DNE_free%d_no_charge' % resseq
    h, description, out = run(label, free(pdb_str, resseq),
      'n_terminal_charge=no_charge')
    assert h_on_n(h) == ['H'], (label, h_on_n(h))
    assert ('N DNE A %d: free amino acid, n_terminal_charge=no_charge: no '
      'terminal H added; N has only the one H of its dictionary' % resseq) in [
      l.strip() for l in description.splitlines()], description
    m, residue_names = reread(out)
    assert sorted(residue_names) == ['DNE'], (label, residue_names)
    assert unrestrained_h(m) == [], (label, unrestrained_h(m))
  # with a next residue it is a chain start, as ALA: NH3 if numbered 1 under
  # residue_one, else the one H of the entry; NH3 under first_in_chain
  for keyword, names in (('residue_one', ['H']),
                         ('first_in_chain', ['H1', 'H2', 'H3'])):
    start5 = pdb_str.replace('DNE A   1', 'DNE A   5').replace(
      'GLY A   2', 'GLY A   6')
    h, _, _ = run('DNE_start5_' + keyword, start5,
      'n_terminal_charge=' + keyword)
    assert h_on_n(h) == names, (keyword, h_on_n(h))
  # two conformers of the free residue: NH3 in each
  h, _, out = run('DNE_free5_split', tnp.split_ab(free(pdb_str, 5)))
  for alt in 'AB':
    assert h_on_n(h, alt) == ['H1', 'H2', 'H3'], (alt, h_on_n(h, alt))
  m, _ = reread(out)
  assert unrestrained_h(m) == [], unrestrained_h(m)
  assert worst_angle_at_n(m) < 1.0, worst_angle_at_n(m)

def test_proline_like():
  # HYP has no H on N in GeoStd since 2026-12-18 (as PRO): where PRO gets
  # H2 and H3 it gets HN1 and HN2, the names mod_NH2 restrains for it (H2,
  # H3 are read for PRO only): at a chain start by n_terminal_charge, free
  # whatever its number; none in a chain or under no_charge
  pdb_str = geostd_peptide('HYP')
  if pdb_str is None:
    print('Skipping test_proline_like: chem_data not available')
    return
  start5 = pdb_str.replace('HYP A   1', 'HYP A   5').replace(
    'GLY A   2', 'GLY A   6')
  for label, text, args, names in (
      ('HYP', pdb_str, (), ['HN1', 'HN2']),
      ('HYP_free5', free(pdb_str, 5), (), ['HN1', 'HN2']),
      ('HYP_start5', start5, (), []),
      ('HYP_start5_first', start5, ('n_terminal_charge=first_in_chain',),
        ['HN1', 'HN2']),
      ('HYP_no_charge', pdb_str, ('n_terminal_charge=no_charge',), []),
      ('HYP_free5_no_charge', free(pdb_str, 5),
        ('n_terminal_charge=no_charge',), []),
      ('HYP_neutron', pdb_str, ('neutron_option=all_h',), ['HN1', 'HN2'])):
    h, description, out = run(label, text, *args)
    assert h_on_n(h) == names, (label, h_on_n(h))
    assert ('N HYP A 5: free amino acid, n_terminal_charge=no_charge: no '
      'terminal H added; N has no H in its dictionary' in [l.strip()
      for l in description.splitlines()]) == (
      label == 'HYP_free5_no_charge'), (label, description)
    if names:
      assert n_h_lengths(h) == [1.04 if 'neutron' in label else 0.96] * 2, (
        label, n_h_lengths(h))
    m, residue_names = reread(out)
    assert [x for x in residue_names if x.startswith('HYP')] == [
      'HYP%NH2' if names else 'HYP'], (label, residue_names)
    assert unrestrained_h(m) == [], (label, unrestrained_h(m))
    assert worst_angle_at_n(m) < 1.0, (label, worst_angle_at_n(m))
  # two conformers
  h, _, out = run('HYP_free5_split', tnp.split_ab(free(pdb_str, 5)))
  for alt in 'AB':
    assert h_on_n(h, alt) == ['HN1', 'HN2'], (alt, h_on_n(h, alt))
  m, _ = reread(out)
  assert unrestrained_h(m) == [], unrestrained_h(m)

NO_FORM = 'No terminal form for this N'

def test_two_carbons_on_n():
  # an N with CA and a second carbon and no H in its entry. HN1 and HN2
  # (mod_NH2: H-N-CA, H-N-CD) only where the second carbon is CD and
  # neither name is on another atom: HYP, DPR. Every other entry keeps its
  # atoms on their own parents and finishes (2MT CD1, 66E and 7VU C1, IPG
  # CN: no angle for the H; BG5 HN2 on N2, ZYK HN1 on N1, SAR both on CN:
  # the name is taken): free, its amine N ends without H and is listed. An
  # acylated N (BNN, SC2: the second carbon has a double-bonded O) is no
  # amine: not listed
  for comp, names, listed in (('HYP', ['HN1', 'HN2'], False),
      ('DPR', ['HN1', 'HN2'], False), ('2MT', [], True), ('66E', [], True),
      ('7VU', [], True), ('IPG', [], True), ('BG5', [], True),
      ('ZYK', [], True), ('SAR', [], True), ('BNN', [], False),
      ('SC2', [], False)):
    pdb_str = geostd_peptide(comp)
    if pdb_str is None:
      print('Skipping test_two_carbons_on_n: chem_data not available')
      return
    label = comp + '_free5'
    h, description, out = run(label, free(pdb_str, 5))
    assert h_on_n(h) == names, (label, h_on_n(h))
    lines = [l.strip() for l in description.splitlines()]
    assert (NO_FORM in description) == listed, (label, description)
    assert ('%s A 5: H on N' % comp in lines) == listed, (label, description)
    m, _ = reread(out)
    assert unrestrained_h(m) == [], (label, unrestrained_h(m))
  # at a chain start the same; none listed where PRO gets no H either
  # (residue 5 with a next residue under residue_one, no_charge)
  pdb_str = geostd_peptide('SAR')
  start5 = pdb_str.replace('SAR A   1', 'SAR A   5').replace(
    'GLY A   2', 'GLY A   6')
  for label, text, args, listed in (('SAR', pdb_str, (), True),
      ('SAR_start5', start5, (), False),
      ('SAR_start5_first', start5, ('n_terminal_charge=first_in_chain',),
        True),
      ('SAR_no_charge', pdb_str, ('n_terminal_charge=no_charge',), False),
      ('BG5', geostd_peptide('BG5'), (), True),
      ('BNN', geostd_peptide('BNN'), (), False)):
    h, description, out = run(label, text, *args)
    assert h_on_n(h) == [], (label, h_on_n(h))
    assert (NO_FORM in description) == listed, (label, description)
    m, _ = reread(out)
    assert unrestrained_h(m) == [], (label, unrestrained_h(m))

NH4 = ('HETATM   30  N   NH4 A 106      28.000   7.000   6.000  1.00 20.00'
  '           N')
HOH = ('HETATM   31  O   HOH A 107       6.000   8.000  12.000  1.00 20.00'
  '           O')

def test_following_ligand():
  # what follows the free residue in its chain counts only if it is a
  # peptide residue: an ammonium (its atom is named N) or a water after DNE
  # or HYP 5, in either order, leaves it free. A peptide residue after it,
  # also a distant one, makes it a chain start with a next residue, never
  # free: residue 5 under residue_one is none, and without a peptide bond
  # to that residue it is no terminus under first_in_chain either (as
  # before); a residue bonded to its N makes it no start at all
  for comp, names, start5 in (('DNE', ['H1', 'H2', 'H3'], ['H']),
                              ('HYP', ['HN1', 'HN2'], [])):
    pdb_str = geostd_peptide(comp)
    if pdb_str is None:
      print('Skipping test_following_ligand: chem_data not available')
      return
    alone = free(pdb_str, 5)
    for tag, extra in (('water_nh4', [HOH, NH4]), ('nh4_water', [NH4, HOH]),
                       ('nh4', [NH4])):
      label = '%s_%s' % (comp, tag)
      h, _, out = run(label, alone.replace('\nEND',
        '\n' + '\n'.join(extra) + '\nEND'))
      assert h_on_n(h) == names, (label, h_on_n(h))
      m, _ = reread(out)
      assert unrestrained_h(m) == [], (label, unrestrained_h(m))
    # GLY 6 moved 10 A away: a following peptide residue, not bonded
    distant = '\n'.join(l[:30] + '%8.3f' % (float(l[30:38]) + 10) + l[38:]
      if l.startswith('ATOM') else l for l in pdb_str.replace(
      '%s A   1' % comp, '%s A   5' % comp).replace('GLY A   2',
      'GLY A   6').splitlines()) + '\n'
    h, _, _ = run(comp + '_distant_gly', distant)
    assert h_on_n(h) == start5, (comp, h_on_n(h))
    h, _, _ = run(comp + '_distant_gly_first', distant,
      'n_terminal_charge=first_in_chain')
    assert h_on_n(h) == start5, (comp, h_on_n(h))
  # an ALA bonded to the N of DNE (DNE moved: its N 1.33 A from C, along
  # CA-C), nothing after DNE: the one amide H
  ala = dict((l[12:16], l) for l in tnp.ref_ala_gly.splitlines()
    if l[17:20] == 'ALA' and l[12:16] != ' OXT')
  xyz = lambda l: matrix.col([float(l[i:i+8]) for i in (30, 38, 46)])
  dne = [l for l in geostd_peptide('DNE').splitlines()
         if l.startswith('HETATM')]
  n_dne = [l for l in dne if l[12:16] == ' N  '][0]
  shift = (xyz(ala[' C  ']) + 1.33 * (xyz(ala[' C  ']) -
    xyz(ala[' CA '])).normalize() - xyz(n_dne))
  moved = [l[:22] + '   2' + l[26:30] + '%8.3f%8.3f%8.3f' % tuple(
    xyz(l) + shift) + l[54:] for l in dne]
  text = '\n'.join([geostd_peptide('DNE').splitlines()[0]] +
    sorted(ala.values(), key=lambda l: int(l[6:11])) + moved + ['END']) + '\n'
  h, _, _ = run('ALA_DNE_end', text)
  rg = h.models()[0].chains()[0].residue_groups()[1]
  n = rg.atom_groups()[0].get_atom('N')
  assert sorted(a.name.strip() for a in rg.atoms() if is_hd(a) and
    a.distance(n) < 1.3) == ['H'], [a.name for a in rg.atoms()]
  # under no_charge the bonded DNE 2 is not listed as a free amino acid
  # (the bond to the previous residue); the unbonded DNE 5 is
  _, description, _ = run('ALA_DNE_end_no_charge', text,
    'n_terminal_charge=no_charge')
  assert 'free amino acid' not in description, description
  _, description, _ = run('DNE_free5_no_charge',
    free(geostd_peptide('DNE'), 5), 'n_terminal_charge=no_charge')
  assert FREE_KEPT in [l.strip() for l in description.splitlines()], \
    description

def without_atoms(pdb_str, names, altloc=None):
  """pdb_str without the HETATM atoms named names (of conformer altloc)"""
  return '\n'.join(l for l in pdb_str.splitlines() if not (
    l.startswith('HETATM') and l[12:16].strip() in names and
    altloc in (None, l[16]))) + '\n'

def before_end(pdb_str, line):
  lines = [l for l in pdb_str.splitlines() if l.strip() != 'END']
  return '\n'.join(lines + [line, 'END']) + '\n'

def bonded_h_of_n(fn):
  """fn read again: {altloc of N: names of the H/D that the bond restraints
  give it} for the first residue, and the model"""
  m, _ = reread(fn)
  atoms = m.get_hierarchy().atoms()
  bonded = partners(m)
  return dict((a.parent().altloc, sorted(atoms[i].name.strip()
    for i in bonded.get(a.i_seq, []) if is_hd(atoms[i])))
    for a in first_rg(m.get_hierarchy()).atoms() if a.name.strip() == 'N'), m

ALA_GLY = ('CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1\n' +
  tnp.ref_ala_gly + 'END\n')

NOT_BUILT = ('N %s A 5%s: terminal H not built: no %s in the model%s (NH3 '
  'needs N, CA and C of one conformer); the H of the dictionary and '
  'supplied H are kept')

def test_incomplete_residue():
  # a free residue (or a chain start) without its backbone C: NH3 cannot be
  # built, so the one H of the entry stays, a supplied H too, and the
  # description says why
  for comp in ('DNE', 'DLE'):
    pdb_str = geostd_peptide(comp)
    if pdb_str is None:
      print('Skipping %s in test_incomplete_residue: no dictionary' % comp)
      continue
    whole = free(pdb_str, 5)
    line = NOT_BUILT % (comp, '', 'C', '')
    for tag, gone in (('no_c', ('C',)), ('no_c_o_oxt', ('C', 'O', 'OXT'))):
      part = without_atoms(whole, gone)
      label = '%s_%s' % (comp, tag)
      h, description, out = run(label, part)
      assert h_on_n(h) == ['H'], (label, h_on_n(h))
      on_n, m = bonded_h_of_n(out)
      assert on_n == {'': ['H']}, (label, on_n)
      assert unrestrained_h(m) == [], (label, unrestrained_h(m))
      assert line in [l.strip() for l in description.splitlines()], (label,
        description)
      # a supplied H (as no_charge places it) stays, bonded to N: at its
      # site with add; place sets it about N-CA as it does without this
      # rule (one heavy neighbour of N in the model)
      _, _, nc = run(label + '_nc', part, 'n_terminal_charge=no_charge')
      with open(nc) as f:
        l = [l for l in f.read().splitlines() if l[12:16] == ' H  '][0]
      site = tuple(float(l[i:i+8]) for i in (30, 38, 46))
      for approach in ('add', 'place'):
        key = '%s_supplied_%s' % (label, approach)
        h, description, out = run(key, before_end(part, l),
          'keep_existing_H=True', 'approach=' + approach)
        hs = [a for a in first_rg(h).atoms() if is_hd(a) and
          a.name.strip() == 'H']
        assert len(hs) == 1, (key, [a.xyz for a in hs])
        if approach == 'add': assert hs[0].xyz == site, (key, hs[0].xyz)
        assert h_on_n(h) == ['H'], (key, h_on_n(h))
        on_n, m = bonded_h_of_n(out)
        assert on_n == {'': ['H']}, (key, on_n)
        assert line in [l.strip() for l in description.splitlines()], (key,
          description)
    # the complete residue: NH3, no such line
    h, description, _ = run(comp + '_free5', whole)
    assert h_on_n(h) == ['H1', 'H2', 'H3'], (comp, h_on_n(h))
    assert 'terminal H not built' not in description, description
  # a standard chain start, ALA 1 before GLY 2, without its C: the amide H
  # of the entry (bonded to N, riding), no H1-H3, the line. A supplied
  # amide H stays. Complete: NH3, no line
  ala = ALA_GLY
  part = '\n'.join(l for l in ala.splitlines()
    if l[12:20] != ' C   ALA') + '\n'
  line = (NOT_BUILT % ('ALA', '', 'C', '')).replace('A 5', 'A 1')
  _, _, first = run('ALA_no_c', part)
  with open(first) as f:
    l = [l for l in f.read().splitlines() if l[12:16] == ' H  ' and
      l[17:20] == 'ALA'][0]
  site = tuple(float(l[i:i+8]) for i in (30, 38, 46))
  supplied = '\n'.join(x for y in part.splitlines()
    for x in ([l, y] if y[12:20] == ' N   ALA' else [y])) + '\n'
  for key, text, args in (('ALA_no_c', part, ()),
      ('ALA_no_c_supplied', supplied, ('keep_existing_H=True',))):
    h, description, out = run(key, text, *args)
    assert h_on_n(h) == ['H'], (key, h_on_n(h))
    assert line in [x.strip() for x in description.splitlines()], (key,
      description)
    on_n, m = bonded_h_of_n(out)
    assert on_n == {'': ['H']}, (key, on_n)
    assert unrestrained_h(m) == [], (key, unrestrained_h(m))
    m.setup_riding_h_manager()
    para = m.get_riding_h_manager().h_parameterization
    hs = [a for a in first_rg(m.get_hierarchy()).atoms() if is_hd(a) and
      a.name.strip() == 'H']
    assert len(hs) == 1 and para[hs[0].i_seq] is not None, key
    if args:
      kept = [a for a in first_rg(h).atoms() if a.name.strip() == 'H']
      assert kept[0].xyz == site, (key, kept[0].xyz, site)
  h, description, _ = run('ALA_start', ala)
  assert h_on_n(h) == ['H1', 'H2', 'H3'], h_on_n(h)
  assert 'terminal H not built' not in description, description
  pdb_str = geostd_peptide('DNE')
  if pdb_str is None: return
  whole = free(pdb_str, 5)
  # without CA: no H can be placed on N (as before), the line names CA
  h, description, _ = run('DNE_no_ca', without_atoms(whole, ('CA',)))
  assert h_on_n(h) == [], h_on_n(h)
  assert NOT_BUILT % ('DNE', '', 'CA', '') in [l.strip()
    for l in description.splitlines()], description
  # two conformers, B without C: NH3 in A, the one H of the entry in B (the
  # C of A does not count for B)
  h, description, out = run('DNE_b_no_c', without_atoms(tnp.split_ab(whole),
    ('C', 'O', 'OXT'), altloc='B'))
  assert h_on_n(h, 'A') == ['H1', 'H2', 'H3'], h_on_n(h, 'A')
  assert h_on_n(h, 'B') == ['H'], h_on_n(h, 'B')
  assert NOT_BUILT % ('DNE', ' conformer B', 'C', ' for this conformer') in [
    l.strip() for l in description.splitlines()], description
  on_n, m = bonded_h_of_n(out)
  assert on_n == {'A': ['H1', 'H2', 'H3'], 'B': ['H']}, on_n
  assert unrestrained_h(m) == [], unrestrained_h(m)

METAL_START = ('N DNE A 5: metal-bound chain start, placed as NH2 '
  '(n_terminal_charge=no_charge would place 1 H, wrong for a terminus and '
  'for a chain break)')
FREE_KEPT = ('N DNE A 5: free amino acid, n_terminal_charge=no_charge: no '
  'terminal H added; N has only the one H of its dictionary')

def test_metal_on_free_residue():
  # a free DNE 5 with Cu on N under no_charge: the metal rule makes it NH2
  # and the line of the free amino acid (one H) is not written for that
  # site; with the metal option off it keeps its one H and that line
  pdb_str = geostd_peptide('DNE')
  if pdb_str is None:
    print('Skipping DNE in test_metal_on_free_residue: no dictionary')
    return
  whole = free(pdb_str, 5)
  with_cu = before_end(whole, 'HETATM   99 CU    CU A  14    %8.3f%8.3f%8.3f'
    '  1.00 20.00          CU' % tuple(tff.cu_on_n(whole, 'DNE')))
  h, description, _ = run('DNE_cu_no_charge', with_cu,
    'n_terminal_charge=no_charge')
  lines = [l.strip() for l in description.splitlines()]
  assert METAL_START in lines, description
  assert not [l for l in lines if 'free amino acid' in l], description
  assert h_on_n(h) == ['H2', 'H3'], h_on_n(h)
  h, description, _ = run('DNE_cu_no_charge_off', with_cu,
    'n_terminal_charge=no_charge', 'metal_bound_amines_as_nh2=False')
  lines = [l.strip() for l in description.splitlines()]
  assert FREE_KEPT in lines, description
  assert not [l for l in lines if 'metal-bound' in l], description
  assert h_on_n(h) == ['H'], h_on_n(h)

METAL_NOT_BUILT = ('N %s A 5: metal-bound chain start, unchanged: no C in '
  'the model (NH3 needs N, CA and C of one conformer)')

def test_metal_on_incomplete_residue():
  # Cu on the N of a free DNE or DLE without C, O, OXT under no_charge: the
  # metal path cannot build NH3 there and leaves the one H of the entry
  # (also a supplied one), with one line. Complete: NH2 (H2, H3)
  for comp in ('DNE', 'DLE'):
    whole = free(geostd_peptide(comp), 5)
    cu = ('HETATM   99 CU    CU A  14    %8.3f%8.3f%8.3f  1.00 20.00'
      '          CU' % tuple(tff.cu_on_n(whole, comp)))
    part = before_end(without_atoms(whole, ('C', 'O', 'OXT')), cu)
    nc = 'n_terminal_charge=no_charge'
    h, description, out = run(comp + '_cu_part', part, nc)
    lines = [l.strip() for l in description.splitlines()]
    assert h_on_n(h) == ['H'], (comp, h_on_n(h))
    assert METAL_NOT_BUILT % comp in lines, description
    assert not [l for l in lines if 'free amino acid' in l or
      'placed as NH2' in l], description
    on_n, m = bonded_h_of_n(out)
    assert on_n == {'': ['H']}, (comp, on_n)
    assert unrestrained_h(m) == [], (comp, unrestrained_h(m))
    # a supplied H stays
    with open(out) as f:
      l = [l for l in f.read().splitlines() if l[12:16] == ' H  '][0]
    h, description, _ = run(comp + '_cu_part_supplied',
      part.replace(cu, l + '\n' + cu), nc, 'keep_existing_H=True')
    assert h_on_n(h) == ['H'], (comp, h_on_n(h))
    # the metal option off: the one H and the line of the free amino acid
    h, description, _ = run(comp + '_cu_part_off', part, nc,
      'metal_bound_amines_as_nh2=False')
    assert h_on_n(h) == ['H'], (comp, h_on_n(h))
    assert (FREE_KEPT.replace('DNE', comp) in
      [l.strip() for l in description.splitlines()]), description
    # complete: NH2
    h, description, _ = run(comp + '_cu_whole', before_end(whole, cu), nc)
    assert h_on_n(h) == ['H2', 'H3'], (comp, h_on_n(h))
    assert (METAL_START.replace('DNE', comp) in
      [l.strip() for l in description.splitlines()]), description
  # N blank, the rest in A and B, B without C, O, OXT, Cu blank: conformer
  # A completes the group: the site is still built, in group A (the
  # conversion to NH2 does not judge this mixed site; H1 stays)
  whole = free(geostd_peptide('DNE'), 5)
  cu = ('HETATM   99 CU    CU A  14    %8.3f%8.3f%8.3f  1.00 20.00'
    '          CU' % tuple(tff.cu_on_n(whole, 'DNE')))
  shared = before_end(without_atoms(tnp.split_ab(whole,
    lambda l: l[12:16] == ' N  '), ('C', 'O', 'OXT'), altloc='B'), cu)
  h, description, _ = run('DNE_cu_shared_n', shared,
    'n_terminal_charge=no_charge')
  assert set(['H2', 'H3']) <= set(h_on_n(h, 'A')), h_on_n(h, 'A')
  assert 'unchanged: no C' not in description, description

def test_acylated_n():
  # SAR 1 with its N bonded to the C of an ACE (a tertiary amide, three
  # carbon neighbours; as an N-methyl residue of a cyclic peptide): not
  # listed under "No terminal form". ACE in the same chain or in another.
  # A free SAR, numbered 1 or 5, is listed
  src = t11.pdb_str_002.splitlines()
  sar = [l.replace('SAR C   7', 'SAR A   1') for l in src
    if l.startswith('HETATM') and ' SAR C   7' in l][:5]
  ace = [l.replace('ABA C   6', 'ACE A   2').replace(' CA ', ' CH3')
    for l in src if l.startswith('HETATM') and ' ABA C   6' in l and
    l[12:16].strip() in ('CA', 'C', 'O')][:3]
  assert len(sar) == 5 and len(ace) == 3, (sar, ace)
  model = lambda lines: '\n'.join(['CRYST1   80.000   80.000   80.000  90.00'
    '  90.00  90.00 P 1'] + lines + ['END']) + '\n'
  for label, lines, listed in (
      ('SAR_ACE', sar + ace, False),
      ('SAR_ACE_chain_b', sar + [l.replace('ACE A', 'ACE B') for l in ace],
        False),
      ('SAR_free1', sar, True),
      ('SAR_free5', [l.replace('A   1', 'A   5') for l in sar], True)):
    h, description, out = run(label, model(lines))
    assert h_on_n(h) == [], (label, h_on_n(h))
    assert (NO_FORM in description) == listed, (label, description)
    if not listed:
      # the bond is in the restraints of the written model
      m, _ = reread(out)
      atoms = m.get_hierarchy().atoms()
      n = [a for a in atoms if a.name.strip() == 'N'][0]
      assert sorted(atoms[i].name.strip() for i in partners(m)[n.i_seq]
        ) == ['C', 'CA', 'CN'], label

D_UNKNOWN = ('N %s A %d: terminal H on N not placed (%s): this '
  'neutron_option writes them as D, which the model reader does not know '
  'for this residue; the dictionary placement stays')

def test_neutron_read_back():
  # every written model reads back, with restraints and riding H: where a
  # neutron option would write a terminal form of an entry without leaving
  # atoms as D (D1 D2 D3 on a free DNE, DN1 DN2 on HYP, DN on HHI), which
  # pdb_interpretation does not know, the dictionary placement stays and
  # the N is listed. all_h writes no D and keeps the forms; ALA is unchanged
  nh3 = ['H1', 'H2', 'H3']
  for comp, resseq, pdb_str, form, written, kept in (
      ('DNE', 5, free(geostd_peptide('DNE'), 5), 'NH3', nh3, ['H']),
      ('HYP', 1, geostd_peptide('HYP'), 'HN1 HN2', ['HN1', 'HN2'], []),
      ('HHI', 1, geostd_peptide('HHI'), 'HN', ['HN'], []),
      ('ALA', 1, ALA_GLY, None, nh3, nh3)):
    for option in ('all_h',) + NEUTRON:
      label = 'read_back_%s_%s' % (comp, option)
      h, description, out = run(label, pdb_str, 'neutron_option=' + option)
      m, _ = reread(out)
      m.setup_riding_h_manager()
      para = m.get_riding_h_manager().h_parameterization
      atoms = m.get_hierarchy().atoms()
      bonded = partners(m)
      on_n = [atoms[i] for a in first_rg(m.get_hierarchy()).atoms()
        if a.name.strip() == 'N' for i in bonded.get(a.i_seq, [])
        if is_hd(atoms[i])]
      expected = written if option == 'all_h' else kept
      assert h_forms(a.name.strip() for a in on_n) == expected, (label,
        [a.name for a in on_n])
      assert not [a for a in on_n if para[a.i_seq] is None], label
      assert unrestrained_h(m) == [], (label, unrestrained_h(m))
      listed = form is not None and option != 'all_h'
      lines = [l.strip() for l in description.splitlines()]
      if listed:
        assert D_UNKNOWN % (comp, resseq, form) in lines, (label, description)
      else:
        assert 'which the model reader does not know' not in description, (
          label, description)

def test_lone_h_lengths():
  # 2KZ has a lone H on N (0.86/1.02, the amide's): the three N-H of its
  # terminus are mod_NH3's, 0.89 (X-ray) and 1.04 (neutron); 0A0 (old
  # entry, three agreeing N-H) keeps its own
  for label, args, length in (('2KZ', (), 0.89),
                              ('2KZ_all_h', ('neutron_option=all_h',), 1.04)):
    h, _, out = run(label, CONVERTED[0][1], *args)
    assert h_on_n(h) == ['H', 'H3', 'HN3'], (label, h_on_n(h))
    assert n_h_lengths(h) == [length] * 3, (label, n_h_lengths(h))
    check_reread(label, out, '2KZ')
  # LPH (one N-H of 0.868/1.013) and NC1 (0.86/1.02), at a chain start
  for comp in ('LPH', 'NC1'):
    for args, length in (((), 0.89), (('neutron_option=all_h',), 1.04)):
      h, _, _ = run(comp + ('_all_h' if args else '_xray'),
        geostd_peptide(comp), *args)
      assert n_h_lengths(h) == [length] * 3, (comp, args, n_h_lengths(h))

def side_chain_split(pdb_str, split=(' CG ', ' OD1', ' OD2')):
  """residue 1 with only the atoms in split in A and B (B turned 35 deg
  about CA-CB), the rest blank"""
  lines = pdb_str.splitlines()
  xyz = lambda l: matrix.col((float(l[30:38]), float(l[38:46]),
    float(l[46:54])))
  first = lambda name: [l for l in lines if l[12:16] == name and
    l[22:26].strip() == '1'][0]
  ca, cb = xyz(first(' CA ')), xyz(first(' CB '))
  rot = (cb - ca).axis_and_angle_as_r3_rotation_matrix(35, deg=True)
  result = []
  for l in lines:
    if not (l[:6] in ('ATOM  ', 'HETATM') and l[22:26].strip() == '1' and
        l[12:16] in split):
      result.append(l)
      continue
    result.append(l[:16] + 'A' + l[17:54] + '  0.50' + l[60:])
    result.append(l[:16] + 'B' + l[17:30] + '%8.3f%8.3f%8.3f' %
      tuple(rot * (xyz(l) - cb) + cb) + '  0.50' + l[60:])
  return '\n'.join(result) + '\n'

def test_blank_n_ca():
  # N and CA blank, only the side chain split (0A0: CG, OD1, OD2 in A/B):
  # the three N-H in the blank group, as ALA's H1-H3; angles at N within 1
  # deg in every conformer, also read again
  pdb_str = side_chain_split(tnp.with_next_gly(tnp.pdb_0a0))
  h, _, out = run('0A0_side_split', pdb_str)
  assert h_on_n(h) == ['HN1', 'HN2', 'HN3'], h_on_n(h)
  for alt in 'AB':
    assert h_on_n(h, alt) == [], (alt, h_on_n(h, alt))
  check_reread('0A0_side_split', out, '0A0')
  # all_hd: the three H/D sites in the blank group
  h, _, out = run('0A0_side_split_hd', pdb_str, 'neutron_option=all_hd')
  for alt in 'AB':
    assert [x for x in h_on_n(h, alt) if x[1:] in ('N1', 'N2', 'N3')] == \
      [], (alt, h_on_n(h, alt))
  assert h_forms(x for ag in first_rg(h).atom_groups() for x in
    [a.name.strip() for a in ag.atoms()] if x[1:] in ('N1', 'N2', 'N3')) \
    == ['HN1', 'HN2', 'HN3'], h_on_n(h)
  check_reread('0A0_side_split_hd', out, '0A0')

def test_supplied_computed_name():
  # keep_existing_H: a supplied H on N under the computed name (07O, TSY:
  # H3; 0G6: H2, H3) is the terminus's own: no unknown-atom line, output as
  # without it
  for comp in ('07O', 'TSY', '0G6'):
    pdb_str = geostd_peptide(comp)
    if pdb_str is None:
      print('Skipping test_supplied_computed_name: chem_data not available')
      return
    h, _, out = run(comp, pdb_str)
    assert 'H3' in h_on_n(h), (comp, h_on_n(h))
    with open(out) as f:
      placed = f.read()
    h2, description, out2 = run(comp + '_kept', placed,
      'keep_existing_H=True')
    assert 'listed as unknown atoms' not in description, description
    assert h_on_n(h2) == h_on_n(h), (comp, h_on_n(h2), h_on_n(h))
    check_reread(comp + '_kept', out2, comp)

def test_blank_n_ca_supplied():
  # N and CA blank, side chain split, an N-H supplied in conformer A only
  # (H with keep_existing_H, D with all_d): the three N-H stay together,
  # per conformer, the computed name included; the supplied site stays in A
  # (an H at its coordinates; a D rebuilt at the neutron length, as any
  # supplied D under all_d); every angle at N within 1 deg in every
  # conformer
  base = side_chain_split(tnp.with_next_gly(tnp.pdb_0a0))
  h, _, _ = run('0A0_side_split', base)
  hn1 = [a for a in first_rg(h).atoms() if a.name.strip() == 'HN1'][0]
  for isotope, option in (('H', 'none'), ('D', 'all_d')):
    inp = iotbx.pdb.input(source_info=None, lines=base)
    hier = inp.construct_hierarchy()
    ag = [x for x in first_rg(hier).atom_groups() if x.altloc == 'A'][0]
    atom = hn1.detached_copy()
    atom.set_name(' %sN1' % isotope)
    atom.set_element(isotope)
    atom.set_occ(0.5)
    ag.append_atom(atom)
    label = '0A0_side_split_%s_%s' % (isotope, option)
    h, _, out = run(label, hier.as_pdb_string(
      crystal_symmetry=inp.crystal_symmetry()), 'keep_existing_H=True',
      'neutron_option=' + option)
    assert h_on_n(h) == [], (label, h_on_n(h))
    for alt in 'AB':
      assert h_forms(h_on_n(h, alt)) == ['HN1', 'HN2', 'HN3'], (label, alt,
        h_on_n(h, alt))
    kept = [a for a in first_rg(h).atoms() if a.name.strip() == isotope +
      'N1' and a.parent().altloc == 'A']
    assert len(kept) == 1, (label, [a.id_str() for a in kept])
    if option == 'none':
      assert kept[0].distance(hn1) < 1.e-3, (label, kept[0].xyz)
    else:
      # rebuilt at the neutron N-D, as reduce2 does any supplied D
      n = [a for a in first_rg(h).atoms() if a.name.strip() == 'N'][0]
      assert abs(kept[0].distance(n) - 1.04) < 0.01, (label,
        kept[0].distance(n))
    check_reread(label, out, '0A0')

def test_mixed_imine():
  # an imine conformer beside ALA (HHI/ALA, both orders): HHI gets its one
  # H, HN (mod_NH1 on a reread; no H on N in GeoStd's entry since
  # 2026-12-18), ALA gets H1-H3 in its own; every angle at N within 1 deg
  # on a reread
  pdb_str = geostd_peptide('HHI')
  if pdb_str is None:
    print('Skipping test_mixed_imine: chem_data not available')
    return
  for own in 'AB':
    other = 'B' if own == 'A' else 'A'
    label = 'HHI_ala_' + own
    h, description, out = run(label, with_ala(pdb_str, own))
    assert h_on_n(h, own) == ['HN'], (label, h_on_n(h, own))
    # ALA sits on HHI's N=CA (1.265 A), so its HA is within 1.3 A of N too
    assert [x for x in h_on_n(h, other) if x != 'HA'] == ['H1', 'H2', 'H3'], \
      (label, h_on_n(h, other))
    m, residue_names = reread(out)
    assert 'HHI%NH1' in residue_names and 'ALA%NH3' in residue_names, (
      label, residue_names)
    assert unrestrained_h(m) == [], (label, unrestrained_h(m))
    assert worst_angle_at_n(m) < 1.0, (label, worst_angle_at_n(m))

def supplied_layout(layout, isotope):
  """the split-side-chain 0A0 fixture with HN1-HN3 (or DN1-DN3) supplied at
  the sites of the plain run; layout: per site '' (absent), ' ' (blank), or
  conformer letters ('A', 'B', 'AB')"""
  base = side_chain_split(tnp.with_next_gly(tnp.pdb_0a0))
  h, _, _ = run('0A0_side_split', base)
  xyz = dict((a.name.strip(), a.xyz) for a in first_rg(h).atoms())
  inp = iotbx.pdb.input(source_info=None, lines=base)
  hier = inp.construct_hierarchy()
  groups = dict((ag.altloc, ag) for ag in first_rg(hier).atom_groups())
  for name, alts in zip(('HN1', 'HN2', 'HN3'), layout):
    for alt in alts:
      a = iotbx.pdb.hierarchy.atom()
      a.set_name(' %s%s' % (isotope, name[1:]))
      a.set_element(isotope)
      a.set_xyz(xyz[name])
      a.set_occ(1.0 if alt == ' ' else 0.5)
      a.set_hetero(True)
      groups[alt.strip()].append_atom(a)
  return hier.as_pdb_string(crystal_symmetry=inp.crystal_symmetry()), xyz

def test_blank_n_ca_supplied_split():
  # supplied sites split between the blank group and a conformer (HN1 in A,
  # HN2 blank: the reviewer's case), and all three in both conformers: the
  # blank one is copied into each conformer, none stays blank; every angle
  # at N within 1 deg; H kept at their coordinates, D at the neutron N-D
  for layout, isotope, option in ((('A', ' ', ''), 'H', 'none'),
                                  (('A', ' ', ''), 'D', 'all_d'),
                                  (('AB', 'AB', 'AB'), 'H', 'none')):
    pdb_str, xyz = supplied_layout(layout, isotope)
    label = '0A0_layout_%s_%s' % (isotope, '_'.join(x.strip() or 'blank'
      if x else 'none' for x in layout))
    h, _, out = run(label, pdb_str, 'keep_existing_H=True',
      'neutron_option=' + option)
    assert h_on_n(h) == [], (label, h_on_n(h))
    for alt in 'AB':
      assert h_forms(h_on_n(h, alt)) == ['HN1', 'HN2', 'HN3'], (label, alt,
        h_on_n(h, alt))
    rg = first_rg(h)
    n = [a for a in rg.atoms() if a.name.strip() == 'N'][0]
    for name, alts in zip(('HN1', 'HN2', 'HN3'), layout):
      for alt in (alts.replace(' ', 'AB') if alts else ''):
        a = [x for x in rg.atoms() if x.name.strip() == isotope + name[1:]
          and x.parent().altloc == alt][0]
        if isotope == 'H':
          assert a.distance(matrix.col(xyz[name])) < 1.e-3, (label, a.id_str())
        else:
          assert abs(a.distance(n) - 1.04) < 0.01, (label, a.id_str())
    check_reread(label, out, '0A0')

def test_supplied_nh3_in_one_conformer():
  # D input (all_d) with the computed DN3 in conformer B and only the
  # dictionary's DN2 in A: NH3 in B only at a shared N cannot be
  # interpreted; the run stops and says why
  pdb_str, _ = supplied_layout(('', 'A', 'B'), 'D')
  try:
    run('0A0_layout_D_nh3_one_conformer', pdb_str, 'keep_existing_H=True',
      'neutron_option=all_d')
  except Sorry as e:
    assert 'NH3 in some conformers only' in str(e), str(e)
    assert ('N 0A0 A 1: computed terminal name supplied in conformer B, '
      'not in A') in str(e), str(e)
    # the original text in full, with its atom record
    assert 'Conflicting nonbonded energy type symbols:' in str(e), str(e)
    assert '"HETATM    1  N   0A0 A   1 .*.     N  "' in str(e), str(e)
  else:
    raise AssertionError('no stop')

def test_restraint_file_not_kept():
  # the same input, supplied D not kept: they are not interpreted; remove
  # removes them and nothing else, add rebuilds the terminus. run() gives
  # the 0A0 dictionary as a restraint file
  pdb_str, _ = supplied_layout(('', 'A', 'B'), 'D')
  assert tml.old_residue_names(pdb_str) == ['0A0']
  h, _, _ = run('0A0_layout_D_nh3_one_conformer_remove', pdb_str,
    'approach=remove')
  supplied = iotbx.pdb.input(source_info=None,
    lines=pdb_str).construct_hierarchy()
  assert sorted(a.id_str() for a in h.atoms()) == sorted(a.id_str()
    for a in supplied.atoms() if not is_hd(a)), [a.id_str()
    for a in h.atoms()]
  h, _, out = run('0A0_layout_D_nh3_one_conformer_rebuilt', pdb_str,
    'approach=add', 'keep_existing_H=False')
  assert h_on_n(h) == ['HN1', 'HN2', 'HN3'], h_on_n(h)
  check_reread('0A0_layout_D_nh3_one_conformer_rebuilt', out, '0A0')

def test_other_stop_unchanged():
  # the same layout with a duplicated GLY CA (the reviewer's case): the
  # duplicate-atom stop comes first and is passed on unchanged
  pdb_str, _ = supplied_layout(('', 'A', 'B'), 'D')
  wrong = '\n'.join(l[:76] + ' O' + l[78:] if l[12:16] == ' N  ' and
    l[17:20] == '0A0' else l for l in pdb_str.splitlines()) + '\n'
  lines = pdb_str.splitlines()
  ca = [l for l in lines if l[12:16] == ' CA ' and l[22:26].strip() == '2'][0]
  lines.insert(lines.index(ca) + 1, ca)
  try:
    run('0A0_layout_D_nh3_one_conformer_dup_ca', '\n'.join(lines) + '\n',
      'keep_existing_H=True', 'neutron_option=all_d')
  except Sorry as e:
    assert 'number of groups of duplicate atom labels: 1' in str(e), str(e)
    assert str(e).count('CA  GLY A   2 .*.     C  ') == 2, str(e)
    assert 'NH3' not in str(e), str(e)
  else:
    raise AssertionError('no stop')
  # the blank N's element column O: the scattering-type conflict at that N
  # is the element column's and is passed on unchanged
  try:
    run('0A0_layout_D_nh3_one_conformer_element_o', wrong,
      'keep_existing_H=True', 'neutron_option=all_d')
  except Sorry as e:
    assert str(e).startswith('Conflicting scattering type symbols:'), str(e)
    assert '"HETATM    1  N   0A0 A   1 .*.     O  "' in str(e), str(e)
    assert 'NH3' not in str(e), str(e)
  else:
    raise AssertionError('no stop')

def test_old_reduce_input():
  # NPH-VAL as ready_set (old reduce) writes it, H and H2 on N (NPH's H3 is
  # on C3): add rebuilds the terminus as H, H2, HN3; optimize with
  # keep_existing_H keeps the supplied H and H2 (old reduce's planar sites),
  # the terminus's own names (no unknown-atom line); both read again with
  # NH3-NPH and every H restrained
  supplied = iotbx.pdb.input(source_info=None,
    lines=tml.pdb_nph_old_reduce).construct_hierarchy()
  sites = dict((a.name.strip(), a.xyz) for a in first_rg(supplied).atoms())
  for label, args, names in (
      ('add', (), ['H', 'H2', 'HN3']),
      ('optimize', ('approach=optimize', 'keep_existing_H=True'),
        ['H', 'H2'])):
    h, description, out = run('NPH_old_reduce_' + label,
      tml.pdb_nph_old_reduce, *args)
    assert h_on_n(h) == names, (label, h_on_n(h))
    assert 'listed as unknown atoms' not in description, description
    assert 'name collision unresolved' not in description, description
    ag = first_rg(h).atom_groups()[0]
    assert ag.get_atom('H3').distance(ag.get_atom('C3')) < 1.2, label
    if label == 'add':
      check_reread('NPH_old_reduce_add', out, 'NPH')
      continue
    for x in names:
      assert ag.get_atom(x).xyz == sites[x], (x, ag.get_atom(x).xyz)
    m, residue_names = reread(out)
    assert 'NPH%NH3-NPH' in residue_names, residue_names
    assert unrestrained_h(m) == [], unrestrained_h(m)

if __name__ == '__main__':
  test_converted_termini()
  test_standard_terminus()
  test_split_ca()
  test_mixed_alternates()
  test_supplied_h1_h3()
  test_master_written_file()
  test_neutron()
  test_metal_bound_start()
  test_computed_rule_names()
  test_imine()
  test_free_amino_acid()
  test_proline_like()
  test_two_carbons_on_n()
  test_following_ligand()
  test_incomplete_residue()
  test_metal_on_free_residue()
  test_metal_on_incomplete_residue()
  test_acylated_n()
  test_neutron_read_back()
  test_lone_h_lengths()
  test_blank_n_ca()
  test_supplied_computed_name()
  test_blank_n_ca_supplied()
  test_mixed_imine()
  test_blank_n_ca_supplied_split()
  test_supplied_nh3_in_one_conformer()
  test_restraint_file_not_kept()
  test_other_stop_unchanged()
  test_old_reduce_input()
  print('OK')
