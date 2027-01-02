"""QMR restraints writer: X-ray X-H lengths in value_dist, measured (QM)
lengths in value_dist_neutron."""
import iotbx.cif, iotbx.pdb, mmtbx.model
from libtbx.utils import null_out
from libtbx.test_utils import approx_equal
from mmtbx.model.restraints import get_restraints_from_model_via_grm
from mmtbx.monomer_library import server

# chem_data/geostd/e/data_EOH.cif (QM coordinates: C-H ~1.09-1.10 A), with the
# X-H value_dist set to nuclear lengths, as a QMR cif had them before, so the
# table's X-ray values can be told from the input values
EOH_CIF = '''# electronic Ligand Builder and Optimisation Workbench (eLBOW)
#   - a module of PHENIX version dev-svn-
#   - file written: Thu Mar 10 06:46:49 2022
#   Inital geometry file: a 25 line input string
#   Ligand name: ethanol
#   Quantum optimisation: True
#   Method: PBEh-3c
#   Random seed: 3628800
#   SMILES string: CCO
#
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
_chem_comp.initial_date
_chem_comp.modified_date
_chem_comp.source
 EOH  EOH  'ethanol                  '  ligand  9  3  .  2022-03-18  2023-10-17
;
Directly from eLBOW using geometry from QM method PBEh-3c with CPCM solvent model
Validated by Mogul as PERFECT
Added dihedrals for adding hydrogens : 2023-10-17
;

data_comp_EOH
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
_chem_comp_atom.charge
_chem_comp_atom.partial_charge
_chem_comp_atom.x
_chem_comp_atom.y
_chem_comp_atom.z
 EOH  C1   C  CH2   0  -0.152  15.1572  49.2255  7.4815
 EOH  C2   C  CH3   0  -0.678  16.0733  50.3756  7.1251
 EOH  O    O  OH1   0  -0.669  15.8765  48.2883  8.2570
 EOH  H11  H  HCH2  0   0.189  14.2866  49.6111  8.0277
 EOH  H12  H  HCH2  0   0.190  14.7722  48.7698  6.5604
 EOH  H21  H  HCH3  0   0.225  15.5338  51.1084  6.5252
 EOH  H22  H  HCH3  0   0.224  16.4427  50.8822  8.0176
 EOH  H23  H  HCH3  0   0.224  16.9317  50.0350  6.5445
 EOH  HO   H  HOH1  0   0.448  15.2873  47.5569  8.4628

loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
_chem_comp_bond.value_dist_neutron
 EOH  C1  C2   single  1.513  0.020  1.513
 EOH  C1  O    single  1.413  0.020  1.413
 EOH  C1  H11  single  1.090  0.020  1.090
 EOH  C1  H12  single  1.090  0.020  1.090
 EOH  C2  H21  single  1.090  0.020  1.090
 EOH  C2  H22  single  1.090  0.020  1.090
 EOH  C2  H23  single  1.090  0.020  1.090
 EOH  O   HO   single  0.980  0.020  0.980

loop_
_chem_comp_angle.comp_id
_chem_comp_angle.atom_id_1
_chem_comp_angle.atom_id_2
_chem_comp_angle.atom_id_3
_chem_comp_angle.value_angle
_chem_comp_angle.value_angle_esd
 EOH  H12  C1  H11  106.57  3.000
 EOH  H12  C1  O    111.34  3.000
 EOH  H11  C1  O    111.33  3.000
 EOH  H12  C1  C2   109.29  3.000
 EOH  H11  C1  C2   109.29  3.000
 EOH  O    C1  C2   108.98  3.000
 EOH  H23  C2  H22  108.30  3.000
 EOH  H23  C2  H21  107.85  3.000
 EOH  H22  C2  H21  107.80  3.000
 EOH  H23  C2  C1   111.38  3.000
 EOH  H22  C2  C1   111.43  3.000
 EOH  H21  C2  C1   109.94  3.000
 EOH  HO   O   C1   108.06  3.000

loop_
_chem_comp_tor.comp_id
_chem_comp_tor.id
_chem_comp_tor.atom_id_1
_chem_comp_tor.atom_id_2
_chem_comp_tor.atom_id_3
_chem_comp_tor.atom_id_4
_chem_comp_tor.value_angle
_chem_comp_tor.value_angle_esd
_chem_comp_tor.period
 EOH  Var_01  H21  C2  C1  O    179.95  30.0  3
 EOH  Var_02  HO   O   C1  C2  -179.02  30.0  3

'''
XRAY = {('C1','H11'):0.97, ('C1','H12'):0.97, ('C2','H21'):0.97,
        ('C2','H22'):0.97, ('C2','H23'):0.97, ('HO','O'):0.85}
# X-H value_dist of _coval(): neither a table value nor a measured length
COVAL_XH = 0.950
INPUT_XRAY = dict((k, COVAL_XH) for k in XRAY)
N_KEY = '_chem_comp_bond.value_dist_neutron'
X_KEY = '_chem_comp_bond.value_dist'
NUCLEUS_KEY = '_chem_comp_bond.value_dist_nucleus'

def _pdb(cif_text):
  """HETATM records for EOH A 1 from the _chem_comp_atom atom_id,
  type_symbol, x, y and z."""
  atoms = iotbx.cif.reader(input_string=cif_text).model()['comp_EOH'].get_loop(
    '_chem_comp_atom')
  lines = []
  for i, row in enumerate(atoms.iterrows()):
    name = row['_chem_comp_atom.atom_id']
    xyz = [float(row['_chem_comp_atom.%s' % c]) for c in 'xyz']
    lines.append('%-6s%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s' % (
      'HETATM', i+1, name if len(name) == 4 else ' '+name, 'EOH', 'A', 1,
      xyz[0], xyz[1], xyz[2], 1., 20., row['_chem_comp_atom.type_symbol']))
  lines.append('END')
  return '\n'.join(lines)

def _without_neutron(text):
  """No value_dist_neutron header line, and no last field on the bond rows."""
  out = []
  for line in text.splitlines():
    if line.strip() == N_KEY: continue
    if ' single ' in line: line = line.rsplit(None, 1)[0]
    out.append(line)
  return '\n'.join(out)+'\n'

def _with_nucleus(text):
  """A value_dist_nucleus column after value_dist_neutron, all 9.999 (stale)."""
  out = []
  for line in text.splitlines():
    if ' single ' in line: line = '%s  9.999' % line
    out.append(line)
    if line.strip() == N_KEY: out.append(NUCLEUS_KEY)
  return '\n'.join(out)+'\n'

def _coval(text):
  """coval bond types, which carry no order, and X-H value_dist COVAL_XH."""
  import re
  text = text.replace(' single ', ' coval ')
  return re.sub(r'^( EOH  \S+ +H\S* +coval +)\S+', r'\g<1>%.3f' % COVAL_XH,
                text, flags=re.M)

def _run(cif_text, pdb_cif_text=None):
  cif_object = iotbx.cif.reader(input_string=cif_text).model()
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None,
                                lines=_pdb(pdb_cif_text or cif_text)),
    restraint_objects=[('EOH.cif', cif_object)], log=null_out())
  model.process(make_restraints=True)
  written = get_restraints_from_model_via_grm(model, ideal=False)
  return cif_object, written, model

def _measured(model, a, b):
  atoms = dict((x.name.strip(), x) for x in model.get_hierarchy().atoms())
  return atoms[a].distance(atoms[b])

def _rows(cif_model):
  loop = cif_model['comp_EOH'].get_loop('_chem_comp_bond')
  return dict((tuple(sorted((r['_chem_comp_bond.atom_id_1'],
                             r['_chem_comp_bond.atom_id_2']))), r)
              for r in loop.iterrows())

def test_columns():
  """X-H value_dist is the table X-ray value, every value_dist_neutron the
  measured length, other value_dist the measured length."""
  inp, out, model = _run(EOH_CIF)
  for pair, row in _rows(out).items():
    m = _measured(model, *pair)
    assert approx_equal(float(row[N_KEY]), m, eps=1e-3)
    assert approx_equal(float(row[X_KEY]), XRAY.get(pair, m), eps=1e-3)

def test_neutron_column_added():
  """An input cif without value_dist_neutron gets one, with measured
  lengths."""
  inp, out, model = _run(_without_neutron(EOH_CIF))
  assert N_KEY in out['comp_EOH'].get_loop('_chem_comp_bond')
  for pair, row in _rows(out).items():
    assert approx_equal(float(row[N_KEY]), _measured(model, *pair), eps=1e-3)

def test_coval_keeps_input_xray():
  """With coval bond types no X-H can be classified: X-H value_dist keep the
  input values, value_dist_neutron gets the measured lengths."""
  inp, out, model = _run(_coval(EOH_CIF))
  for pair, row in _rows(out).items():
    m = _measured(model, *pair)
    assert approx_equal(float(row[X_KEY]), INPUT_XRAY.get(pair, m), eps=1e-3)
    assert approx_equal(float(row[N_KEY]), m, eps=1e-3)

def test_nucleus_column_follows_neutron():
  """A value_dist_nucleus column (AceDRG) gets the measured lengths too,
  not the stale input values."""
  inp, out, model = _run(_with_nucleus(EOH_CIF))
  for pair, row in _rows(out).items():
    m = _measured(model, *pair)
    assert approx_equal(float(row[NUCLEUS_KEY]), m, eps=1e-3)

def test_no_type_symbol():
  """Without an element column in the cif the writer takes the elements from
  the model: X-H value_dist still gets the X-ray values."""
  import re
  text = EOH_CIF.replace('_chem_comp_atom.type_symbol\n', '')
  text = re.sub(r'^( EOH  \S+ +)[CHO]  (?=[A-Z]+[0-9])', r'\1', text, flags=re.M)
  assert '_chem_comp_atom.type_symbol' not in text and ' EOH  C1   CH2' in text
  inp, out, model = _run(text, pdb_cif_text=EOH_CIF)
  for pair, row in _rows(out).items():
    m = _measured(model, *pair)
    assert approx_equal(float(row[X_KEY]), XRAY.get(pair, m), eps=1e-3)

def _bond_column(cif_model, name):
  """The one column of the bond loop that is name, in any case."""
  loop = cif_model['comp_EOH'].get_loop('_chem_comp_bond')
  keys = [key for key in loop.keys() if key.lower() == name]
  assert len(keys) == 1, keys
  return [float(value) for value in loop[name]]

def test_mixed_case_names():
  """cif names ignore case: a bond type and a value_dist_neutron spelled
  otherwise are read, and the neutron column updated, not added again. The
  monomer library finds the neutron lengths in the written cif."""
  text = EOH_CIF
  for name in ['type', 'value_dist_neutron']:
    spelled = '_chem_comp_bond.%s\n' % name.title()
    text = text.replace('_chem_comp_bond.%s\n' % name, spelled)
    assert spelled in text
  for cif_text, xh in [(text, XRAY), (_coval(text), INPUT_XRAY)]:
    inp, out, model = _run(cif_text)
    pairs = list(_rows(out))
    xray = _bond_column(out, X_KEY)
    neutron = _bond_column(out, N_KEY)
    for i, pair in enumerate(pairs):
      m = _measured(model, *pair)
      assert approx_equal(xray[i], xh.get(pair, m), eps=1e-3)
      assert approx_equal(neutron[i], m, eps=1e-3)
    mon_lib_srv = server.server()
    mon_lib_srv.process_cif_object(out)
    for bond in mon_lib_srv.get_comp_comp_id_direct('EOH').bond_list:
      m = _measured(model, bond.atom_id_1, bond.atom_id_2)
      assert approx_equal(bond.value_dist_neutron, m, eps=1e-3)

if __name__ == '__main__':
  test_columns()
  test_neutron_column_added()
  test_coval_keeps_input_xray()
  test_nucleus_column_follows_neutron()
  test_no_type_symbol()
  test_mixed_case_names()
  print("OK")
