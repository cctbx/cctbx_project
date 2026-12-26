"""X-ray and neutron (nuclear) X-H bond lengths for ligands.

Each X-H bond is classified from the elements, the bond types and, for
backbone N-H, the atom names (no coordinates), so a monomer-library
restraints cif can be used directly. The
tables are eLBOW's (elbow/scripts/add_neutron_bond_lengths.py and
elbow/resources/*_neutron_distances.py). Used by the QMR restraints writer
(mmtbx/model/restraints.py). mmtbx/hydrogens/reduce_hydrogen.py has its own
element-keyed X-H lengths, read from the monomer library, which differ for
some bonds.
"""
from collections import namedtuple

XHLength = namedtuple('XHLength', 'kind xray neutron')
XHLength.__doc__ = """X-H bond length targets of one bond.

Parameters
----------
kind : str
  Key of H_D_BOND_LENGTHS, or 'fallback' for a value from FALLBACK_NEUTRON.
xray : float
  Target for X-ray refinement (to the H electron density), in Angstrom.
neutron : float
  Target for neutron refinement (to the nucleus), in Angstrom.
"""

# (X-ray, neutron) in Angstrom, from eLBOW's h_d_bond_lengths. Its "C-H2"
# entry (neutron None) is dropped: CH2 is classified as sp3 C-H.
H_D_BOND_LENGTHS = {
  "N-H peptide"        : (0.86, 1.02),
  "C-H tetrahedral"    : (0.97, 1.09),
  "C-H planar"         : (0.93, 1.08),
  "S-H"                : (1.20, 1.30),
  "N-H tetrahedral"    : (0.89, 1.04),
  "N-H planar"         : (0.86, 1.02),
  "N-H2 planar"        : (0.86, 1.02), # no rule gives it; in the ratio only
  "O-H carboxyl"       : (0.82, 1.05), # OH carboxyl
  "O-H Ser/Thr/Tyr/O2" : (0.85, 0.98),
  }

# Mean X-ray/neutron ratio over the table, as eLBOW's h_d_ratio() (0.8564).
XRAY_NEUTRON_RATIO = sum(x/n for x, n in H_D_BOND_LENGTHS.values())/len(
  H_D_BOND_LENGTHS)

# Neutron X-H lengths: element -> number of other neighbours of X -> orders of
# X's other bonds, sorted descending. Comments: esd and number of observations.
# From elbow/resources/chemical_components_neutron_distances.py
_CHEMICAL_COMPONENTS = {
  "C" : {
    1 : {
      (3,) : 1.066, # 0.003  29
      },
    2 : {
      (1.5, 1.5) : 1.085, # 0.003 166
      (1, 1) : 1.111, # 0.000   4
      (2, 1) : 1.086, # 0.003  54
      },
    3 : {
      (1, 1, 1) : 1.096, # 0.003 1945
      },
    },
  "B" : {
    2 : {
      (1, 1) : 1.195, # 0.001   2
      },
    3 : {
      (1, 1, 1) : 1.214, # 0.008  18
      },
    },
  "O" : {
    1 : {
      (1,) : 0.971, # 0.007  88
      },
    },
  "N" : {
    2 : {
      (1.5, 1.5) : 1.014, # 0.001   3
      (1, 1) : 1.013, # 0.005 146
      },
    3 : {
      (1, 1, 1) : 1.020, # 0.008  63
      },
    },
  "P" : {
    3 : {
      (2, 1, 1) : 1.412, # 0.015  24
      },
    4 : {
      (1, 1, 1, 1) : 1.417, # 0.000   1
      },
    },
  "Se" : {
    1 : {
      (1,) : 1.475, # 0.004  11
      },
    3 : {
      (2, 2, 1) : 1.512, # 0.000   1
      },
    },
  }

# From elbow/resources/smiles_neutron_distances.py
_SMILES = {
  "Be" : {
    1 : {
      (1,) : 1.337, # 0.011  10
      },
    },
  "C" : {
    1 : {
      (3,) : 1.086, # 0.018   6
      },
    2 : {
      (2, 1) : 1.095, # 0.005  15
      },
    3 : {
      (1, 1, 1) : 1.095, # 0.005 2698
      },
    },
  "B" : {
    1 : {
      (2,) : 1.185, # 0.013   7
      },
    2 : {
      (1, 1) : 1.205, # 0.006  23
      },
    },
  "S" : {
    1 : {
      (1,) : 1.350, # 0.006  12
      },
    2 : {
      (2, 1) : 1.366, # 0.021   3
      },
    },
  "Mg" : {
    1 : {
      (1,) : 1.717, # 0.017   9
      },
    },
  "Al" : {
    1 : {
      (2,) : 1.598, # 0.025   7
      },
    2 : {
      (1, 1) : 1.600, # 0.010  21
      },
    },
  "O" : {
    1 : {
      (1,) : 0.964, # 0.006  12
      },
    },
  "N" : {
    1 : {
      (2,) : 1.018, # 0.014  10
      },
    2 : {
      (3, 1) : 1.021, # 0.007   2
      (1, 1) : 1.017, # 0.006  21
      },
    },
  "P" : {
    1 : {
      (2,) : 1.435, # 0.006  10
      },
    2 : {
      (3, 1) : 1.418, # 0.015   2
      (1, 1) : 1.424, # 0.007  21
      },
    },
  "Si" : {
    1 : {
      (3,) : 1.750, # 0.327   5
      },
    2 : {
      (2, 1) : 1.499, # 0.013  16
      },
    3 : {
      (1, 1, 1) : 1.498, # 0.005  52
      },
    },
  }

def _merge(*tables):
  """Earlier tables win, later ones fill the gaps (as eLBOW merges them)."""
  rc = {}
  for table in tables:
    for element, by_n in table.items():
      if element not in rc:
        rc[element] = {}
      for n, by_orders in by_n.items():
        if n not in rc[element]:
          rc[element][n] = {}
        for orders, value in by_orders.items():
          if orders not in rc[element][n]:
            rc[element][n][orders] = value
  return rc

FALLBACK_NEUTRON = _merge(_CHEMICAL_COMPONENTS, _SMILES)

_UNKNOWN = object()
# 'metal' counts as a single bond, so a ligand bonded to a metal is still
# classified
_ORDERS = {'sing' : 1., 'doub' : 2., 'trip' : 3., 'arom' : 1.5, 'delo' : 1.5,
           'meta' : 1.}

def _order(value):
  """Numeric bond order of a cif bond type or a number; _UNKNOWN for types
  that carry no order (e.g. 'coval')."""
  if value is None: return 1.
  if isinstance(value, (int, float)): return float(value)
  text = str(value).strip()
  if text in ('', '.', '?'): return 1.
  try:
    return float(text)
  except ValueError:
    pass
  return _ORDERS.get(text[:4].lower(), _UNKNOWN)

def _element(symbol):
  """Capitalised element symbol, with deuterium counted as hydrogen."""
  symbol = symbol.strip().capitalize()
  if symbol == 'D': return 'H'
  return symbol

def _classify(heavy, hydrogen, xh_bond, elements, orders, neighbours, names):
  """XHLength of the bond xh_bond between atoms heavy and hydrogen, or None.

  neighbours[i] lists (atom, bond) pairs of atom i; orders[bond] is numeric.
  """
  element = elements[heavy]
  n_neighbours = len(neighbours[heavy])

  def has_multiple_bond(atom, to_element=None):
    for other, bond in neighbours[atom]:
      if orders[bond] > 1:
        if to_element is None or elements[other] == to_element:
          return True
    return False

  def bonded_to_carbonyl_carbon():
    for other, bond in neighbours[heavy]:
      if elements[other] == 'C' and has_multiple_bond(other, 'O'):
        return True
    return False

  def bonded_to_unsaturated_c_or_n():
    for other, bond in neighbours[heavy]:
      if elements[other] in ('C', 'N') and has_multiple_bond(other):
        return True
    return False

  kind = None
  if (names is not None and element == 'N' and n_neighbours == 2
      and names[heavy] == 'N' and names[hydrogen] == 'H'):
    # backbone N-H of a residue in a chain (N with two neighbours, one an H
    # named H): the C=O is in the previous residue
    kind = 'N-H peptide'
  elif element == 'C':
    if n_neighbours == 4:
      kind = 'C-H tetrahedral'
    elif n_neighbours == 3:
      kind = 'C-H planar'
  elif element == 'N':
    if n_neighbours == 4:
      kind = 'N-H tetrahedral'
    elif bonded_to_carbonyl_carbon():
      kind = 'N-H peptide'
    elif has_multiple_bond(heavy) or bonded_to_unsaturated_c_or_n():
      kind = 'N-H planar'
    else:
      kind = 'N-H tetrahedral'
  elif element == 'O':
    if bonded_to_carbonyl_carbon():
      kind = 'O-H carboxyl'
    else:
      kind = 'O-H Ser/Thr/Tyr/O2'
  elif element == 'S':
    kind = 'S-H'
  if kind is not None:
    return XHLength(kind, *H_D_BOND_LENGTHS[kind])
  other_orders = []
  for other, bond in neighbours[heavy]:
    if bond != xh_bond:
      other_orders.append(orders[bond])
  other_orders = tuple(sorted(other_orders, reverse=True))
  neutron = FALLBACK_NEUTRON.get(element, {}).get(n_neighbours-1, {}).get(
    other_orders)
  if neutron is None: return None
  return XHLength('fallback', neutron*XRAY_NEUTRON_RATIO, neutron)

def classify_xh_bonds(elements, bonds, names=None):
  """Return the X-ray and neutron lengths of the X-H bonds of a molecule.

  An X-H bond is classified by the element of X, its number of neighbours
  and the orders of its bonds (and of its neighbours' bonds). An X-H no rule
  covers (X other than C, N, O and S, or C with other than 3 or 4
  neighbours) uses FALLBACK_NEUTRON, with X-ray = neutron times
  XRAY_NEUTRON_RATIO.

  Parameters
  ----------
  elements : sequence of str
    Element symbol of each atom, in any case; 'D' counts as H.
  bonds : sequence of (int, int, str or float)
    Atom indices and order of each bond. The order is a cif bond type
    ('single', 'SING', 'double', 'aromatic', 'deloc', 'metal', ...) or a
    number; None, '', '.' and '?' count as single.
  names : sequence of str, optional
    Atom names, for the backbone rule: an N named 'N' with two neighbours,
    one an H named 'H', is peptide N-H.

  Returns
  -------
  dict
    {bond index: XHLength or None} for every bond with H at either end.
    None where no value is known: H-H, an H with more than one neighbour,
    no table entry, or a bond type with no order (such as 'coval')
    anywhere in the molecule.
  """
  elements = [_element(e) for e in elements]
  if names is not None:
    names = [name.strip() for name in names]
  orders = [_order(order) for i, j, order in bonds]
  orders_known = _UNKNOWN not in orders
  neighbours = [[] for e in elements]
  for k, (i, j, order) in enumerate(bonds):
    neighbours[i].append((j, k))
    neighbours[j].append((i, k))
  rc = {}
  for k, (i, j, order) in enumerate(bonds):
    i_is_h, j_is_h = elements[i] == 'H', elements[j] == 'H'
    if not (i_is_h or j_is_h): continue
    h, x = (i, j) if i_is_h else (j, i)
    if (i_is_h and j_is_h) or not orders_known or len(neighbours[h]) != 1:
      rc[k] = None
      continue
    rc[k] = _classify(x, h, k, elements, orders, neighbours, names)
  return rc

def classify_xh_bonds_from_cif(comp_block, atom_elements=None):
  """Return the X-H bond lengths of one monomer-library comp block.

  As classify_xh_bonds, with elements from _chem_comp_atom.type_symbol and
  bond orders from _chem_comp_bond.type, else _chem_comp_bond.value_order,
  else single. Bond rows naming an atom missing from the atom loop are
  skipped.

  Parameters
  ----------
  comp_block : iotbx.cif.model.block
    A comp_<code> block of a restraints cif.
  atom_elements : dict, optional
    {atom name: element}, used when the atom loop has no type_symbol.

  Returns
  -------
  dict
    {(name1, name2) stripped and sorted: XHLength or None}; empty when no
    element is known (no type_symbol and no atom_elements).
  """
  atoms = comp_block.get_loop_or_row('_chem_comp_atom')
  if atoms is None:
    return {}
  names = [name.strip() for name in atoms['_chem_comp_atom.atom_id']]
  if '_chem_comp_atom.type_symbol' in atoms:
    elements = list(atoms['_chem_comp_atom.type_symbol'])
  elif atom_elements is not None:
    elements = [atom_elements.get(name, '') for name in names]
  else:
    return {}
  index = dict((name, i) for i, name in enumerate(names))
  bonds, pairs = [], []
  bond_loop = comp_block.get_loop_or_row('_chem_comp_bond')
  if bond_loop is not None:
    # by column: cif names ignore case, and so does a loop, but not the keys
    # of its rows
    atom_ids_1 = bond_loop['_chem_comp_bond.atom_id_1']
    atom_ids_2 = bond_loop['_chem_comp_bond.atom_id_2']
    types = None
    for key in ['_chem_comp_bond.type', '_chem_comp_bond.value_order']:
      if key in bond_loop:
        types = bond_loop[key]
        break
    for k in range(len(atom_ids_1)):
      a1 = atom_ids_1[k].strip()
      a2 = atom_ids_2[k].strip()
      if a1 not in index or a2 not in index: continue
      order = None
      if types is not None:
        order = types[k]
      bonds.append((index[a1], index[a2], order))
      pairs.append(tuple(sorted((a1, a2))))
  rc = classify_xh_bonds(elements, bonds, names)
  return dict((pairs[k], value) for k, value in rc.items())
