"""X-H classification of mmtbx.hydrogens.xh_bond_lengths, from atoms and
bond types and from a restraints cif."""
import iotbx.cif
from libtbx.test_utils import approx_equal
from mmtbx.hydrogens.xh_bond_lengths import (
  XHLength, H_D_BOND_LENGTHS, FALLBACK_NEUTRON, XRAY_NEUTRON_RATIO,
  classify_xh_bonds, classify_xh_bonds_from_cif)

TET, PLA = 'C-H tetrahedral', 'C-H planar'
NTET, NPLA, NPEP = 'N-H tetrahedral', 'N-H planar', 'N-H peptide'
OHX, OCX, SH = 'O-H Ser/Thr/Tyr/O2', 'O-H carboxyl', 'S-H'
s, d, t, a, dl = 'single', 'double', 'triple', 'aromatic', 'deloc'

def _build(heavy, bonds, n_h, h='H'):
  """heavy: element list; bonds between heavy atoms; n_h: H count per heavy
  atom.
  Returns elements, all bonds (H bonds appended), {bond index: heavy index}."""
  elements, all_bonds, owner = list(heavy), list(bonds), {}
  for i, n in enumerate(n_h):
    for _ in range(n):
      elements.append(h)
      owner[len(all_bonds)] = i
      all_bonds.append((i, len(elements)-1, 'single'))
  return elements, all_bonds, owner

def _kinds(heavy, bonds, n_h, h='H'):
  """{heavy atom index: kind of its X-H bonds, or None}."""
  elements, all_bonds, owner = _build(heavy, bonds, n_h, h)
  rc = classify_xh_bonds(elements, all_bonds)
  assert set(rc) == set(owner), (sorted(rc), sorted(owner))
  kinds = {}
  for bond, xh in rc.items():
    kinds[owner[bond]] = xh.kind if xh else None
  return kinds

def _check(heavy, bonds, n_h, expected, h='H'):
  got = _kinds(heavy, bonds, n_h, h)
  assert got == expected, '%s %s: %s != %s' % (heavy, bonds, got, expected)

def test_table():
  """The eLBOW table without C-H2, its X-ray/neutron ratio, and the merge
  order of the fallback tables."""
  assert 'C-H2' not in H_D_BOND_LENGTHS
  assert H_D_BOND_LENGTHS[TET] == (0.97, 1.09)
  assert approx_equal(XRAY_NEUTRON_RATIO, 0.8564, eps=1e-4)
  # the chemical components table wins over the SMILES one (1.205)
  assert FALLBACK_NEUTRON['B'][2][(1, 1)] == 1.195

def test_molecules():
  """Every rule of the classifier on small molecules, ligands from the QMR
  work (nicotine H+, acetazolamide) and deuterium."""
  ethanol = ('C C O'.split(), [(0,1,s),(1,2,s)], [3,2,1])
  _check(*ethanol, {0:TET, 1:TET, 2:OHX})
  _check(*ethanol, {0:TET, 1:TET, 2:OHX}, h='D')
  _check('C C O O'.split(), [(0,1,s),(1,2,d),(1,3,s)], [3,0,0,1],
         {0:TET, 3:OCX})
  _check('C C O O'.split(), [(0,1,s),(1,2,dl),(1,3,dl)], [3,0,0,1],
         {0:TET, 3:OCX})
  _check('C N C C O'.split(), [(0,1,s),(1,2,s),(2,3,s),(2,4,d)], [3,1,0,3,0],
         {0:TET, 1:NPEP, 3:TET})
  _check('C N'.split(), [(0,1,s)], [3,3], {0:TET, 1:NTET})
  ring = [(1,2,a),(2,3,a),(3,4,a),(4,5,a),(5,6,a),(6,1,a)]
  _check('N C C C C C C'.split(), [(0,1,s)]+ring, [2,0,1,1,1,1,1],
         {0:NPLA, 2:PLA, 3:PLA, 4:PLA, 5:PLA, 6:PLA})
  _check('N C C C C'.split(), [(0,1,a),(1,2,a),(2,3,a),(3,4,a),(4,0,a)],
         [1,1,1,1,1],
         {0:NPLA, 1:PLA, 2:PLA, 3:PLA, 4:PLA})
  _check('C N N N'.split(), [(0,1,dl),(0,2,dl),(0,3,dl)], [0,2,2,2],
         {1:NPLA, 2:NPLA, 3:NPLA})
  _check('C S'.split(), [(0,1,s)], [3,1], {0:TET, 1:SH})
  _check('C P O O O'.split(), [(0,1,s),(1,2,d),(1,3,s),(1,4,s)], [3,0,0,1,1],
         {0:TET, 3:OHX, 4:OHX})
  _check(['O'], [], [2], {0:OHX})
  # nicotine H+: C[N@@H+]1CCC[C@H]1c1cccnc1
  nic = [(0,1,s),(1,2,s),(2,3,s),(3,4,s),(4,5,s),(5,1,s),(5,6,s),
         (6,7,a),(7,8,a),(8,9,a),(9,10,a),(10,11,a),(11,6,a)]
  _check('C N C C C C C C C C N C'.split(), nic, [3,1,2,2,2,1,0,1,1,1,0,1], {
    0:TET, 1:NTET, 2:TET, 3:TET, 4:TET, 5:TET, 7:PLA, 8:PLA, 9:PLA, 11:PLA})
  # acetazolamide: CC(=O)Nc1nnc(s1)S(N)(=O)=O
  azm = [(0,1,s),(1,2,d),(1,3,s),(3,4,s),(4,5,a),(5,6,a),(6,7,a),(7,8,a),
         (8,4,a),
         (7,9,s),(9,10,s),(9,11,d),(9,12,d)]
  _check('C C O N C N N C S S N O O'.split(), azm,
         [3,0,0,1,0,0,0,0,0,0,2,0,0], {
    0:TET, 3:NPEP, 10:NTET})

def test_orders():
  """Bond orders as numbers, cif types in any case and None; a type with
  no order (coval) leaves every X-H unclassified."""
  _check('C C O O'.split(), [(0,1,1),(1,2,2),(1,3,1)], [3,0,0,1],
         {0:TET, 3:OCX})
  _check('C C O O'.split(), [(0,1,'SING'),(1,2,'DOUB'),(1,3,'SING')], [3,0,0,1],
         {0:TET, 3:OCX})
  _check('C C O'.split(), [(0,1,None),(1,2,None)], [3,2,1],
         {0:TET, 1:TET, 2:OHX})
  kinds = _kinds('C C O'.split(), [(0,1,'coval'),(1,2,'coval')], [3,2,1])
  assert set(kinds.values()) == {None}, kinds

def test_fallback():
  """X other than C, N, O and S, or C with other than 3 or 4 neighbours,
  takes the fallback neutron table, X-ray = neutron times the ratio; no
  entry gives None."""
  elements, bonds, owner = _build('C C C'.split(), [(0,1,s),(1,2,t)], [3,0,1])
  rc = classify_xh_bonds(elements, bonds)
  x = [rc[b] for b in owner if owner[b] == 2][0]
  assert x.kind == 'fallback'
  assert approx_equal((x.xray, x.neutron), (1.066*XRAY_NEUTRON_RATIO, 1.066))
  elements, bonds, owner = _build(['B'], [], [3])
  rc = classify_xh_bonds(elements, bonds)
  got = set((x.kind, x.neutron) for x in rc.values())
  assert got == {('fallback', 1.195)}, got
  assert set(_kinds(['Ge'], [], [4]).values()) == {None}

def test_metal_bonds():
  """A 'metal' bond type is a single bond to a neighbour, not an unknown
  order: the rest of the molecule still classifies (geostd BCL: Mg-N)."""
  _check('Mg N C C'.split(), [(0,1,'metal'),(1,2,d),(2,3,s)], [0,0,1,3],
         {2:PLA, 3:TET})
  _check('Pb C'.split(), [(0,1,'metal')], [0,3], {1:TET})

def test_none_cases():
  """A bridging H and an H-H bond get None."""
  rc = classify_xh_bonds(['O','O','H'], [(0,2,s),(1,2,s)])
  assert rc == {0: None, 1: None}, rc
  assert classify_xh_bonds(['H','H'], [(0,1,s)]) == {0: None}

def test_backbone_name_rule():
  """An N named N with only CA and an H named H or D (a residue in a chain) is
  peptide N-H; without names, or on a free amine, N-H is tetrahedral."""
  elements, bonds = ['N','C','H'], [(0,1,s),(0,2,s)]
  assert classify_xh_bonds(elements, bonds)[1].kind == NTET
  for name, element in [('H','H'), ('D','H'), ('D','D')]:
    rc = classify_xh_bonds(['N','C',element], bonds, names=['N','CA',name])
    assert rc[1].kind == NPEP, (name, element, rc)
  # a free amine named N (NH2, NH3+) is not a backbone N: all its H alike
  for n_h in (2, 3):
    elements = ['N','C'] + ['H']*n_h
    bonds = [(0,1,s)] + [(0,2+i,s) for i in range(n_h)]
    names = ['N','CA','H','H2','H3'][:2+n_h]
    rc = classify_xh_bonds(elements, bonds, names)
    kinds = set(x.kind for x in rc.values())
    assert kinds == {NTET}, (n_h, kinds)

CIF = '''data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
EOH EOH ethanol ligand 9 3 .
data_comp_EOH
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
EOH C1 C
EOH C2 C
EOH O O
EOH H11 H
EOH H12 H
EOH H21 H
EOH H22 H
EOH H23 H
EOH HO H
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.TYPEKEY
_chem_comp_bond.value_dist
EOH C1 C2 SINGLE 1.513
EOH C1 O SINGLE 1.413
EOH H11 C1 SINGLE 0.970
EOH C1 H12 SINGLE 0.970
EOH C2 H21 SINGLE 0.970
EOH C2 H22 SINGLE 0.970
EOH C2 H23 SINGLE 0.970
EOH O HO SINGLE 0.850
EOH C2 X9 SINGLE 1.000
'''

def _block(type_key='type', single='single', deuterium=False, no_type=False,
           no_type_symbol=False):
  text = CIF
  if no_type_symbol:
    text = text.replace('_chem_comp_atom.type_symbol\n', '')
    lines = []
    for line in text.split('\n'):
      if line.startswith('EOH ') and len(line.split()) == 3:
        line = line.rsplit(None, 1)[0]   # an atom row: drop the element
      lines.append(line)
    text = '\n'.join(lines)
  if no_type:
    text = text.replace('_chem_comp_bond.TYPEKEY\n', '').replace(' SINGLE', '')
  text = text.replace('TYPEKEY', type_key).replace('SINGLE', single)
  if deuterium:
    text = text.replace(' H\n', ' D\n')
  return iotbx.cif.reader(input_string=text).model()['comp_EOH']

def test_from_cif():
  """Classification from a comp block: H-first and unknown-atom rows,
  value_order instead of type, a type name in another case, deuterium, no
  type column, no type_symbol (nothing, or elements from atom_elements), and
  the atom names used for a backbone N-H."""
  rc = classify_xh_bonds_from_cif(_block())
  assert set(rc) == {('C1','H11'),('C1','H12'),('C2','H21'),('C2','H22'),
                     ('C2','H23'),('HO','O')}, sorted(rc)
  assert rc[('C1','H11')] == XHLength(TET, 0.97, 1.09)
  assert rc[('C2','H21')] == XHLength(TET, 0.97, 1.09)
  assert rc[('HO','O')] == XHLength(OHX, 0.85, 0.98)
  block = _block(type_key='value_order', single='SING')
  assert classify_xh_bonds_from_cif(block) == rc
  # cif names ignore case
  assert classify_xh_bonds_from_cif(_block(type_key='Type')) == rc
  assert classify_xh_bonds_from_cif(_block(deuterium=True)) == rc
  assert classify_xh_bonds_from_cif(_block(no_type=True)) == rc
  no_types = _block(no_type_symbol=True)
  assert classify_xh_bonds_from_cif(no_types) == {}
  elements = {'C1':'C', 'C2':'C', 'O':'O', 'H11':'H', 'H12':'H', 'H21':'H',
              'H22':'H', 'H23':'H', 'HO':'H'}
  assert classify_xh_bonds_from_cif(no_types, atom_elements=elements) == rc
  block = iotbx.cif.reader(input_string=BACKBONE_N_CIF).model()['comp_XXX']
  rc = classify_xh_bonds_from_cif(block)
  assert rc == {('H','N'): XHLength(NPEP, 0.86, 1.02)}, rc

BACKBONE_N_CIF = '''data_comp_XXX
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XXX N N
XXX CA C
XXX H H
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
XXX N CA single 1.458
XXX N H single 0.860
'''

ACID_CIF = '''data_comp_ACY
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
ACY C C
ACY O O
ACY OXT O
ACY CH3 C
ACY HXT H
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.TYPEKEY
_chem_comp_bond.value_dist
ACY C O double 1.208
ACY C OXT single 1.342
ACY C CH3 single 1.507
ACY OXT HXT single 0.850
'''

def test_from_cif_bond_orders():
  """The bond orders are read from the cif: O-H is carboxyl only if the C=O
  is known to be double."""
  for type_key in ['type', 'Type', 'value_order']:
    text = ACID_CIF.replace('TYPEKEY', type_key)
    block = iotbx.cif.reader(input_string=text).model()['comp_ACY']
    rc = classify_xh_bonds_from_cif(block)
    assert rc == {('HXT','OXT'): XHLength('O-H carboxyl', 0.82, 1.05)}, (
      type_key, rc)

if __name__ == '__main__':
  test_table()
  test_molecules()
  test_orders()
  test_fallback()
  test_metal_bonds()
  test_none_cases()
  test_backbone_name_rule()
  test_from_cif()
  test_from_cif_bond_orders()
  print("OK")
