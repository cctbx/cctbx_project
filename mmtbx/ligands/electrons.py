from __future__ import absolute_import, division, print_function
import iotbx.pdb
import mmtbx.model
import sys
import time

from functools import cmp_to_key

from libtbx.utils import Sorry

#
# TODO:
#  test on radicals - MTN
#

get_class = iotbx.pdb.common_residue_names_get_class

base_amino_acid_charges = { # all the rest are zero
  'ARG' :  1,
  'ASP' : -1,
  'CYS' :  0, # just to be clear
  'GLU' : -1,
  'HIS' :  1,
  'LYS' :  1,
  }
other_charges = {
  'HOH' : 0,
}
disallowed_element_charges = {
  'N' :  1,
  'O' : -1,
  'C' :  1,
}
default_metal_charges = {
  'Li' : 1,
  'Na' : 1,
  'Mg' : 2,
  'K'  : 1,
  'Ca' : 2,
  'Cu' : 1,
  'Zn' : 2,
}

class atoms(dict):
  def __repr__(self):
    from mmtbx.ligands.chemistry import elements
    outl = ''
    for element in elements:
      outl += '  %2s : %s\n' % (element, self.get(element, None))
    return outl

def get_atom_database():
  from mmtbx.ligands.chemistry import elements, valences, lone_pairs
  from mmtbx.ligands.chemistry import non_metal_indices
  atom_database = atoms()
  for i, element in enumerate(elements):
    atom_database[element.upper()]={'number':i}
  for element, valence in zip(elements, valences):
    if valence>-1:
      atom_database[element.upper()]['valence'] = valence
  for element, lone_pair in zip(elements, lone_pairs):
    if lone_pair>0:
      atom_database[element.upper()]['lone pairs'] = lone_pair
  for i, element in enumerate(elements):
    if i not in non_metal_indices:
      atom_database[element.upper()]['metal']=True
      if element in default_metal_charges:
        # atom_database['valence'] = default_metal_charges[element]*-1
        atom_database[element.upper()]['charge'] = default_metal_charges[element]
      else:
        atom_database[element.upper()]['charge'] = None
  atom_database['D']=atom_database['H']
  return atom_database

def report(ed_class, ignore_water=False, show_detailed=False):
  answers = {
    'Residue HOH has a problem with the charge : 2!=0' : \
      'Hydrogen atoms not added to water',
    'Element has strange number of electrons  N  : 1' : \
      'N terminal (or break) missing hydrogen atoms',
    'Element has strange number of electrons  O  : -1' : \
      'C terminal (or break) missing oxygen atoms',
  }
  report = ed_class.validate(ignore_water=ignore_water,
                             raise_if_error=False)
  outl=''
  for key, item in sorted(report.items()):
    outl += '\n  %s\n' % key.strip()
    for instance in item:
      i=instance
      if type(instance)==type([]):
        i=instance[0]
      outl += '    %s\n' % i
    if show_detailed:
      answer = answers.get(key.strip(), None)
      if answer:
        outl += '\n     HINT: %s\n' % answer
      else:
        if key.find('Unlikely charge for')>-1 and int(key.split()[-1])>1:
          outl += '\n     HINT: %s\n' % 'Missing side chain atoms'
        elif key.find('No electrons allocated to bond:')>-1:
          outl += '\n     HINT: %s\n' % 'Too many hydrogen atoms'
        else:
          pass
  if outl:
    outl = 'Validation report\n%s' % outl
    print(outl)
  return report



class atom_property(dict):
  def __init__(self):
    atom_database = get_atom_database()
    for element, data in atom_database.items():
      self[element] = data

  def __repr__(self):
    outl = 'atom properties\n'
    for element, data in self.items():
      outl += '  %-2s : %s\n' % (element, data)
    return outl

  def get_valence(self, element, effective=True):
    assert effective
    return self.get(element.strip(), {}).get('valence', None)

  def get_lone_pairs(self, element):
    return self.get(element.strip(), {}).get('lone pairs', 0)

  def get_atomic_number(self, element):
    return self.get(element.strip(), {}).get('number', 0)

  def is_metal(self, element):
    return self.get(element.strip(), {}).get('metal', False)

  def get_charge(self):
    return self.get(element.strip(), {}).get('charge', None)

class validate_electron_distribution(dict):
  def __init__(self,
               hierarchy,
               grm,
               specific_atom_charges=None, # a list of selections and charges
               specific_atom_multiplicities=None,
               alternative_location_id=None,
               alternative_location_index=None,
               log=None,
               verbose=False,
               ):
    # alternative_location_id='A'
    self.properties = atom_property()
    self.hierarchy = hierarchy
    self.atoms = self.hierarchy.atoms()
    self.grm = grm
    assert 0

class electron_distribution(dict):
  def __init__(self,
               hierarchy,
               grm,
               specific_atom_charges=None, # a list of selections and charges
               specific_atom_multiplicities=None,
               alternative_location_id=None,
               alternative_location_index=None,
               log=None,
               verbose=False,
               extra_sigma_bonds=None, # {i_seq: n} bonds to atoms not present
               ):
    self.properties = atom_property()
    self.hierarchy = hierarchy
    self.atoms = self.hierarchy.atoms()
    self.grm = grm
    #
    self.xrs = self.hierarchy.extract_xray_structure(
      crystal_symmetry=self.grm.crystal_symmetry)
    self.simple, self.asu = self.grm.get_all_bond_proxies(
      sites_cart=self.xrs.sites_cart())
    #
    self.specific_atom_charges = specific_atom_charges
    self.specific_atom_multiplicities = specific_atom_multiplicities
    self.atoms_with_charges_set = []
    self.first_i_seqs=[]
    self.frozen_bonds=[]
    self._bonds_by_i_seq=None # get_bonds_containing_i_seq()
    if log is None:
      self.logger = sys.stdout
    else:
      self.logger = log
    self.verbose=verbose
    # A model with alternate conformations is distributed one conformer
    # (altloc blank + X) at a time: the restraints manager bonds a shared
    # atom to its neighbour in every conformer (CA to CB A and CB B), and
    # counted on the whole model those bonds charge the shared atoms.
    self.conformers = {}
    altlocs = sorted(a for a in self.hierarchy.altloc_indices().keys()
                     if a.strip())
    if alternative_location_id is not None:
      if alternative_location_id not in altlocs:
        raise Sorry('electrons: no altloc %s in the model (%s)' % (
          alternative_location_id, ', '.join(altlocs) or 'no altlocs'))
      altlocs = [alternative_location_id]
    if altlocs:
      self._distribute_conformers(altlocs, extra_sigma_bonds)
      return
    for atom in self.atoms:
      e = self.properties.get_valence(atom.element)
      assert e is not None, ' element %s not found' % atom.element
      metal = self.properties.is_metal(atom.element)
      if metal:
        if atom.element.capitalize() in default_metal_charges:
          self[atom.i_seq]=default_metal_charges[atom.element.capitalize()]*-1
          # self[atom.i_seq]=None
        else:
          print(atom.quote())
          # assert 0, ' charge not found for %s' % atom.quote()
      else:
        self[atom.i_seq] = e
    if extra_sigma_bonds:
      # each extra bond consumes one electron of the atom; dict.__setitem__
      # avoids the lone pair adjustment
      for i_seq, n in extra_sigma_bonds.items():
        if not dict.__contains__(self, i_seq):
          raise Sorry('extra_sigma_bonds: no atom with i_seq %s in the '
            'electron distribution (%d atoms)' % (i_seq, len(self.atoms)))
        dict.__setitem__(self, i_seq, self[i_seq] - n)
    self.set_charges() # place for selections
    self.validate_metals()
    self.form_bonds()
    self.adjust_for_multiplicity()

  def _distribute_conformers(self, altlocs, extra_sigma_bonds):
    # One electron_distribution per conformer on the altloc-free hierarchy
    # of altloc blank + X with the matching restraints, kept in
    # self.conformers; the entries, mapped back to the i_seqs of the whole
    # model, fill self (a shared atom and its bonds from the first conformer
    # that has them).
    from scitbx.array_family import flex
    n = self.atoms.size()
    if extra_sigma_bonds:
      for i_seq in extra_sigma_bonds:
        if not 0 <= i_seq < n:
          raise Sorry('extra_sigma_bonds: no atom with i_seq %s in the '
            'electron distribution (%d atoms)' % (i_seq, n))
    altloc_indices = self.hierarchy.altloc_indices()
    blank = altloc_indices.get('', flex.size_t())
    # A residue without atoms of altloc X belongs to conformer X through
    # its first own altloc (the conformer pdb_interpretation inherits along
    # the chain). Without it the residue would enter conformer X with its
    # blank atoms only, truncated, and its dangling bonds would be counted
    # as charges. The residue groups of one residue are taken together: a
    # residue with two residue names (1ejg PRO A / SER B, C 22) is read as
    # two residue groups, and the blank N of the first bonds both. Own
    # altlocs are those of atom groups with a heavy atom: an H-only group on
    # a blank parent is that conformer's H, not a conformer of the residue.
    # Such groups are the copies of one H split by the altlocs of a bonded
    # partner (reduce2: the amide H of a blank residue after a residue in
    # A and B; HG of 1pq7 CYS A 57, whose SG bonds SG A 41). A conformer the
    # partner lacks takes the partner's first altloc and with it the first
    # copy (conformer C: H A); a conformer the partner has lost its copy on
    # purpose (exclude_H_on_links: HG A of CYS 57) and takes none.
    residues = {}
    for model in self.hierarchy.models():
      for chain in model.chains():
        for residue_group in chain.residue_groups():
          key = (model.id, chain.id, residue_group.resseq,
                 residue_group.icode)
          residues.setdefault(key, []).extend(residue_group.atom_groups())
    inherited = []
    bonded = None
    for atom_groups in residues.values():
      own = sorted(set(ag.altloc for ag in atom_groups if ag.altloc.strip()
        and any(not a.element_is_hydrogen() for a in ag.atoms())))
      if own:
        inherited.append((own, [ag for ag in atom_groups
                                if ag.altloc == own[0]]))
        continue
      h_only = sorted(set(ag.altloc for ag in atom_groups
                          if ag.altloc.strip()))
      if not h_only: continue
      if bonded is None:
        bonded = {}
        for proxy in self.simple:
          i, j = proxy.i_seqs
          bonded.setdefault(i, []).append(j)
          bonded.setdefault(j, []).append(i)
      first = [ag for ag in atom_groups if ag.altloc == h_only[0]]
      # the altlocs of the atoms bonded to the parents of the first copies
      partner = set()
      for ag in first:
        for h in ag.atoms():
          for p in bonded.get(h.i_seq, ()):
            for q in bonded.get(p, ()):
              partner.add(self.atoms[q].parent().altloc.strip())
      partner.discard('')
      inherited.append((sorted(set(h_only) | partner), first))
    for altloc in altlocs:
      selection = flex.bool(n, False)
      selection.set_selected(blank, True)
      selection.set_selected(altloc_indices[altloc], True)
      for own, atom_groups in inherited:
        if altloc in own: continue
        for atom_group in atom_groups:
          selection.set_selected(atom_group.atoms().extract_i_seq(), True)
      i_seqs = selection.iselection()
      conformer = self.hierarchy.select(selection, copy_atoms=True)
      for atom_group in conformer.atom_groups():
        atom_group.altloc = ''
      conformer.atoms().reset_i_seq()
      extra = None
      if extra_sigma_bonds:
        extra = {}
        for j, i_seq in enumerate(i_seqs):
          if i_seq in extra_sigma_bonds:
            extra[j] = extra_sigma_bonds[i_seq]
      distribution = electron_distribution(
        conformer,
        self.grm.select(selection),
        specific_atom_charges        = self.specific_atom_charges,
        specific_atom_multiplicities = self.specific_atom_multiplicities,
        log                          = self.logger,
        verbose                      = self.verbose,
        extra_sigma_bonds            = extra)
      self.conformers[altloc] = distribution
      for key, electrons in distribution.items():
        if type(key)==type(tuple([])):
          key = (i_seqs[key[0]], i_seqs[key[1]])
        else:
          key = i_seqs[key]
        if not dict.__contains__(self, key):
          dict.__setitem__(self, key, electrons)

  def __repr__(self):
    return self.show()

  def _repr_(self,
             show_all = False,
             show_unpaired = True,
             show_empty_bonds = True,
             ):
    atoms = self.hierarchy.atoms()
    header = 'elec. dist.\n'
    outl = ''
    for key, electrons in self.items():
      if type(key)==type(tuple([])):
        if(show_empty_bonds and electrons==0) or show_all:
          outl += '  %s-%s : %d electrons\n' % (atoms[key[0]].quote(),
                                      atoms[key[1]].quote(),
                                      electrons,
          )
      else:
        assert abs(electrons)<20
        if(show_unpaired and electrons) or show_all:
          outl += '  %s  : %3de\n' % (atoms[key].quote(), electrons)
    if not outl:
      outl = '  molecule neutral'
    outl = '%s%s' % (header, outl)
    return outl

  def show_detailed(self):
    return self._repr_(show_all=True)

  def show(self):
    return self._repr_()

  def show_atoms(self, i_seq=None):
    atoms = self.hierarchy.atoms()
    if i_seq is not None:
      return str(atoms[i_seq].quote())
    else:
      assert 0

  def show_bonds(self):
    assert 0

  def show_residues(self):
    outl = 'elec. dist.\n'
    for residue_group in self.hierarchy.residue_groups():
      sum_e = 0
      for atom in residue_group.atoms():
        sum_e += self[atom.i_seq]
      outl += '  %s : %2d\n' % (atom.parent().id_str(), sum_e)
    return outl

  def show_dot(self, filename='molecule.png'):
    import graphviz
    f = graphviz.Digraph(filename=filename)
    indx=[]
    element=[]
    edges=[]
    atoms=self.hierarchy.atoms()
    for key, electrons in self.items():
      if type(key)==type(tuple([])):
        if atoms[key[0]].element in ['H', 'D']: continue
        if atoms[key[1]].element in ['H', 'D']: continue
        for e in range(electrons):
          edges.append([str(key[0]), str(key[1])])
      else:
        if atoms[key].element in ['H', 'D']: continue
        indx.append(str(key))
        element.append('%s' % (atoms[key].name))
        if electrons: element[-1]+=' (%s)' % electrons
    for name, position in zip(indx, element):
      f.node(name, position)
    for e1, e2 in edges:
      f.edge(e1,e2)
    f.render(view=True)

  def _generate_atoms(self):
    for key, electrons in self.items():
      if type(key)==type(tuple([])): continue
      yield key

  def _generate_bonds(self):
    for key, electrons in self.items():
      if type(key)==type(tuple([])):
        yield key

  def __setitem__(self, i_seq, electrons):
    if electrons<-1:
      if self.properties.get_lone_pairs(self.atoms[i_seq].element):
        electrons+=2
    dict.__setitem__(self, i_seq, electrons)

  def _add_electron_to_bond(self, i_seqs, verbose=False):
    if verbose:
      atoms = self.hierarchy.atoms()
      print('_add_electron_to_bond')
      print(i_seqs, atoms[i_seqs[0]].quote(), atoms[i_seqs[1]].quote())
      print(self)
    if i_seqs not in self:
      tmp = (i_seqs[1], i_seqs[0])
      i_seqs=tmp
    if verbose: print(self)
    self[i_seqs]+=1
    self[i_seqs[0]]-=1
    self[i_seqs[1]]-=1
    if verbose:
      print(self)
      print('i_seqs',i_seqs, self[i_seqs[0]], self[i_seqs[1]])
    # assert self[i_seqs[0]]>=0, self.hierarchy.atoms()[i_seqs[0]].quote()
    # assert self[i_seqs[1]]>=0, self.hierarchy.atoms()[i_seqs[1]].quote()

  def _subtract_electron_from_bond(self, i_seqs, verbose=False):
    if verbose:
      atoms = self.hierarchy.atoms()
      print('_subtract_electron_from_bond')
      print(i_seqs, atoms[i_seqs[0]].quote(), atoms[i_seqs[1]].quote())
      print(self)
    if i_seqs not in self:
      tmp = (i_seqs[1], i_seqs[0])
      i_seqs=tmp
    self[i_seqs]-=1
    self[i_seqs[0]]+=1
    self[i_seqs[1]]+=1

  def set_charges(self):
    atoms = self.hierarchy.atoms()
    for key, electrons in self.items():
      element = atoms[key].element.strip()
      if element.capitalize() in default_metal_charges:
        self[key]=default_metal_charges[element.capitalize()]*-1

    for atom in atoms:
      element = atom.element.strip()
      if self.properties.is_metal(element):
        if atom.charge:
          self[atom.i_seq]=atom.charge_as_int()*-1

    if self.specific_atom_charges:
      for i, sac in enumerate(self.specific_atom_charges):
        metal_asc = self.hierarchy.atom_selection_cache()
        metal_sel = metal_asc.selection(sac.atom_selection)
        metal_hierarchy = self.hierarchy.select(metal_sel)
        for i, atom in enumerate(metal_hierarchy.atoms()):
          self[atom.i_seq]=sac.charge*-1
          self.atoms_with_charges_set.append(atom.i_seq)
          assert i<1

  def set_charges_new(self):
    # FIX 3: Build a safe dictionary mapping i_seq to atom objects
    # This prevents IndexError if self.hierarchy is a truncated selection
    atom_dict = {atom.i_seq: atom for atom in self.hierarchy.atoms()}

    # 1. Apply default metal charges safely
    for key, electrons in self.items():
      # Skip bonds (tuples) and only process individual atoms (integers)
      if isinstance(key, tuple):
        continue

      atom = atom_dict.get(key)
      if not atom:
        continue

      element = atom.element.strip()
      if element.capitalize() in default_metal_charges:
        self[key] = default_metal_charges[element.capitalize()] * -1

    # FIX 2: Move specific_atom_charges outside the N-loop to fix O(N^2) redundancy
    if self.specific_atom_charges:
      for sac_index, sac in enumerate(self.specific_atom_charges):
        metal_asc = self.hierarchy.atom_selection_cache()
        metal_sel = metal_asc.selection(sac.atom_selection)
        metal_hierarchy = self.hierarchy.select(metal_sel)

        # FIX 2: Rename 'i' and 'atom' to avoid shadowing outer variables
        for inner_i, sac_atom in enumerate(metal_hierarchy.atoms()):
          self[sac_atom.i_seq] = sac.charge * -1

  def adjust_for_multiplicity(self):
    if self.specific_atom_multiplicities:
      for i, mac in enumerate(self.specific_atom_multiplicities):
        radical_asc = self.hierarchy.atom_selection_cache()
        radical_sel = radical_asc.selection(mac.atom_selection)
        radical_hierarchy = self.hierarchy.select(radical_sel)
        for i, atom in enumerate(radical_hierarchy.atoms()):
          if self[atom.i_seq] and not atom.i_seq in self.atoms_with_charges_set:
            if mac.multiplicity==2:
              self[atom.i_seq]=0
              print('\nCharge on %s changed to zero because of multiplicity. CHECK!' % atom.quote(),
                    file=self.logger)
              break

  def _has_metal(self, atom1, atom2):
    is_metal_count = [0,1][self.properties.is_metal(atom1.element)]
    is_metal_count+= [0,1][self.properties.is_metal(atom2.element)]
    if is_metal_count==2:
      print('\nMore than one metal in a bond can lead to issues. CHECK!', file=self.logger)
    return is_metal_count

  def is_metal_bond(self, key):
    assert key in self
    atoms = self.hierarchy.atoms()
    return self._has_metal(atoms[key[0]], atoms[key[1]])

  def validate_metals(self):
    without = [atom for atom in self.hierarchy.atoms()
      if self.properties.is_metal(atom.element.strip()) and
         atom.i_seq not in self]
    if without:
      e = Sorry('''Charge error:
  Atom %s does not have a charge specified. Use PHIL parameter
  specific_atom_charges or specify in the input model.
  ''' % (
    without[0].quote(),
    )
  )
      # for a caller without that parameter (reduce2) to word its own
      # message: id_str() of every metal without a charge
      e.metals_without_charge = [atom.id_str() for atom in without]
      raise e

  def _is_max_bond_valence(self, i_seq):
    max_valence = self.properties.get_valence(self.atoms[i_seq].element)
    lp = self.properties.get_lone_pairs(self.atoms[i_seq].element)
    if lp: max_valence += lp*2
    for bond in self._generate_bonds():
      if i_seq in bond:
        max_valence -= self[bond]
        if max_valence==0: break
    return max_valence==0

  def _is_c_c_bond(self, i_seq, j_seq, tetra=['C']):
    # not checked for bonding
    if (self.atoms[i_seq].element.strip() in tetra and
        self.atoms[j_seq].element.strip() in tetra
      ): return True
    return False

  def _is_bond_frozen(self, i_seq, j_seq):
    i_seqs=(i_seq, j_seq)
    if i_seqs in self.frozen_bonds:
      return True
    i_seqs=(j_seq, i_seq)
    if i_seqs in self.frozen_bonds:
      return True
    return False

  def _can_denote_electron_to_covalent_bond(self,
                                            i_seq,
                                            j_seq,
                                            dangling=False,
                                            verbose=False):
    if verbose:
      print('processing %s %s' % (self.atoms[i_seq].quote(), self.atoms[j_seq].quote()))
    if self[i_seq]>0 and self[j_seq]>0:
      if verbose:
        print('bonding %s %s' % (self.atoms[i_seq].quote(), self.atoms[j_seq].quote()))
      return True
    elif self[i_seq]==0 and self[j_seq]==0:
      return False
    # A lone pair adds no bond beyond a triple: the electron the other atom
    # still holds stays on it as a charge (cyanide C-; CO C- and O+).
    if self._bond_electrons(i_seq, j_seq) >= 3:
      return False
    # frozen
    if self._is_bond_frozen(i_seq, j_seq):
      return False
    atom1 = self.atoms[i_seq]
    if atom1.element_is_hydrogen() and self[i_seq]==0: return False
    atom2 = self.atoms[j_seq]
    if atom2.element_is_hydrogen() and self[j_seq]==0: return False
    if self._is_max_bond_valence(i_seq) or self._is_max_bond_valence(j_seq):
      return False
    assert i_seq==atom1.i_seq
    assert j_seq==atom2.i_seq
    if atom1.element_is_hydrogen():
      hydrogen = atom1
      other = atom2
    elif atom2.element_is_hydrogen():
      hydrogen = atom2
      other = atom1
    elif dangling and self.properties.get_lone_pairs(atom1.element)==0:
      if verbose: print('atom has no lone pairs',atom1.quote())
      return False
    elif dangling and self.properties.get_lone_pairs(atom2.element)==0:
      if verbose: print('atom has no lone pairs',atom2.quote())
      return False
    else:
      an1 = self.properties.get_atomic_number(atom1.element)
      an2 = self.properties.get_atomic_number(atom2.element)
      if an2>an1:
        dummy = atom1
        atom1 = atom2
        atom2 = dummy
      if self.properties.get_lone_pairs(atom1.element):
        lone_pair = atom1
        other = atom2
      elif self.properties.get_lone_pairs(atom2.element):
        lone_pair = atom2
        other = atom1
      else:
        return False
      if verbose:
        print('other-lp   %s-%s' % (other.quote(), lone_pair.quote()))
        print(self.properties.get_lone_pairs(atom1.element))
        print(self.properties.get_lone_pairs(atom2.element))
        print(self[lone_pair.i_seq], self[other.i_seq])
      if self[other.i_seq]>0:
        return True
      return False
    if self.properties.get_lone_pairs(other.element):
      #self[other.i_seq]+=2
      if verbose: print('hydrogen-X lone pair TRUE')
      return True
    return None

  def form_bonds_using_simple(self, extend_based_on_proximity=False, verbose=False):
    if self.verbose or verbose: verbose=1
    # verbose=1
    def _get_sum_lone_pairs(bp):
      i_seq, j_seq = bp.i_seqs
      lp1 = self.properties.get_lone_pairs(atoms[i_seq].element)
      lp2 = self.properties.get_lone_pairs(atoms[j_seq].element)
      return lp1+lp2
    def _sort_lone_pairs(bp1, bp2):
      slp1 = _get_sum_lone_pairs(bp1)
      slp2 = _get_sum_lone_pairs(bp2)
      if slp2>slp1: return -1
      return 1
    def generate_bonds_from_simple(simple, sort_on_lone_pairs=False):
      if sort_on_lone_pairs:
        l = []
        for bp in simple:
          l.append(bp)
        l.sort(key=cmp_to_key(_sort_lone_pairs))
        l.reverse()
        later = []
        for bp in l:
          atom1 = atoms[bp.i_seqs[0]]
          atom2 = atoms[bp.i_seqs[1]]
          if atom1.parent().parent().resseq != atom2.parent().parent().resseq:
            later.append(bp)
            continue
          yield bp
        for bp in later:
          yield bp
      else:
        assert 0
    def generate_bonds(simple, asu, sort_on_lone_pairs=False):
      for rc in generate_bonds_from_simple(simple,
                                           sort_on_lone_pairs=sort_on_lone_pairs,
                                           ):
        yield rc
    def generate_atoms_from_simple(simple):
      for bp in simple:
        # assert bp.origin_id in [0,3], ' origin_id "%s"' % bp.origin_id
        i_seq, j_seq = bp.i_seqs
        assert i_seq in self
        assert j_seq in self
        atom1 = atoms[i_seq]
        atom2 = atoms[j_seq]
        yield bp, i_seq, j_seq, atom1, atom2
    def generate_atoms(simple, asu):
      for rc in generate_atoms_from_simple(simple):
        yield rc
      assert not len(asu)
    ###
    xrs = self.hierarchy.extract_xray_structure(
      crystal_symmetry=self.grm.crystal_symmetry)
    simple, asu = self.grm.get_all_bond_proxies(sites_cart=xrs.sites_cart())
    # need to check asu...
    # need to filter out H-bonds
    # look for metal coordination
    # maybe use origin_id
    metal_coordination = []
    for bp, i_seq, j_seq, atom1, atom2 in generate_atoms(simple, asu):
      assert bp.i_seqs not in self
      if is_metal(atom1, atom2):
        self[bp.i_seqs]=0
        metal_coordination.append(i_seq)
        metal_coordination.append(j_seq)
        self[bp.i_seqs]+=1
        if verbose: print('metal',self)
    # look for single (non-metal) bonds
    for bp, i_seq, j_seq, atom1, atom2 in generate_atoms(simple, asu):
      if is_metal(atom1, atom2): continue
      mc = None
      if i_seq in metal_coordination:
        mc = atoms[i_seq]
        other = atoms[j_seq]
      elif j_seq in metal_coordination:
        mc = atoms[j_seq]
        other = atoms[i_seq]
      if mc:
        if other.element_is_hydrogen():
          continue
      self[bp.i_seqs]=0
      if _can_denote_electron_to_covalent_bond(i_seq, j_seq):
        self._add_electron_to_bond(bp.i_seqs)
        if verbose: print('single: %s-%s\n%s' % (atoms[i_seq].quote(),
                                                 atoms[j_seq].quote(),
                                                 self))
    # look for double bonds
    for bp in generate_bonds_from_simple(simple,
                                         sort_on_lone_pairs=True,
                                         ):
      if bp.i_seqs not in self: continue
      i_seq, j_seq = bp.i_seqs
      assert i_seq in self
      assert j_seq in self
      while self[i_seq]>0 and self[j_seq]>0:
        self._add_electron_to_bond(bp.i_seqs)
        if verbose: print('double',self)
        if verbose: print('bonding 2',atoms[i_seq].quote(), atoms[j_seq].quote())
    hypers = []
    for bp in simple:
      if bp.i_seqs not in self: continue
      if verbose: print('hyper',self)
      i_seq, j_seq = bp.i_seqs
      assert i_seq in self
      assert j_seq in self
      while _can_denote_electron_to_covalent_bond(i_seq,
                                                  j_seq,
                                                  verbose=verbose):
        self._add_electron_to_bond(bp.i_seqs)
    # remove HG on sulfur bridge
    # self.check_sulfur_bridge()

  def generate_bond_i_seqs(self, verbose=False):
    for bpc in [self.simple, self.asu]:
      for bp in bpc:
        if hasattr(bp, 'j_seq'):
          i_seqs = [bp.i_seq, bp.j_seq]
          i_seqs.sort()
          i_seqs=tuple(i_seqs)
          # i_seq, j_seq = i_seqs
        else:
          i_seqs = bp.i_seqs
          # i_seq, j_seq = bp.i_seqs
        if verbose:
          print(i_seqs,
                self.atoms[i_seqs[0]].quote(),
                self.atoms[i_seqs[1]].quote(),
                )
        yield i_seqs

  def get_bonds_containing_i_seq(self, i_seq):
    """Return the bonds that contain one atom.

    Parameters
    ----------
    i_seq : int
      Atom index. Any other key of the distribution (a bond tuple) has no
      bonds.

    Returns
    -------
    list of tuple
      The bonds' i_seqs, in the order generate_bond_i_seqs() yields them.
    """
    # Indexed once: a scan of every bond per atom made the callers that loop
    # over all atoms quadratic. self.simple and self.asu are assigned once,
    # in __init__.
    if self._bonds_by_i_seq is None:
      self._bonds_by_i_seq = {}
      for i_seqs in self.generate_bond_i_seqs():
        for i in set(i_seqs):
          self._bonds_by_i_seq.setdefault(i, []).append(i_seqs)
    return list(self._bonds_by_i_seq.get(i_seq, []))

  def get_cycle_charge_count(self, cycle):
    tmp=[]
    for c in cycle:
      tmp.append(c[0])
      tmp.append(c[1])
    rc=0
    for key, item in self.items():
      if key in tmp:
        if item: rc+=1
    return rc

  def get_cycle_charge(self, cycle):
    tmp=[]
    for c in cycle:
      tmp.append(c[0])
      tmp.append(c[1])
    rc=0
    for key, item in self.items():
      if key in tmp:
        if item: rc-=self[key]
    return rc

  def process_dangling_heavy_atoms(self, verbose=False):
    for key, electrons in self.items():
      bonds = self.get_bonds_containing_i_seq(key)
      if len(bonds)==1:
        i_seq, j_seq = bonds[0]
        if self._can_denote_electron_to_covalent_bond(i_seq,
                                                      j_seq,
                                                      dangling=True,
                                                      verbose=verbose):
          self._add_electron_to_bond((i_seq, j_seq))
          if verbose: print('dangling: %s-%s\n' % (self.atoms[i_seq].quote(),
                                                   self.atoms[j_seq].quote(),
                                                  ))

  def does_using_hyper_remove_electrons(self, cycle):
    def _generate_ij(cycle):
      for i_seq, j_seq in cycle:
        yield i_seq, j_seq
        yield j_seq, i_seq
    if self.get_cycle_charge(cycle)!=-1: return
    for i_seq, j_seq in _generate_ij(cycle):
      if self[i_seq]==1:
        bonds = self.get_bonds_containing_i_seq(i_seq)
        for b_i_seq, b_j_seq in bonds:
          if self._is_bond_frozen(b_i_seq, b_j_seq):
            break
          rc = self._can_denote_electron_to_covalent_bond(b_i_seq, b_j_seq)
          if rc:
            self._add_electron_to_bond((i_seq, j_seq))
          if self.get_cycle_charge(cycle)==1:
            break
      if self.get_cycle_charge(cycle)==1:
        break

  def _bond_electrons(self, i_seq, j_seq):
    if (i_seq, j_seq) in self: return self[(i_seq, j_seq)]
    return self[(j_seq, i_seq)]

  def _ring_nitrogen_takes_double_bond(self, cycle, verbose=False):
    # A ring left with one unpaired electron (imidazolium, pyridinium): a
    # ring N with three sigma bonds, frozen above as pyrrole-like with its
    # lone pair in the ring, takes a double bond instead and is N+. The
    # path from the unpaired electron to that N along the ring alternates
    # single, double, ..., single bonds; every bond on it changes order so
    # that the double bonds move up to the N.
    neighbours = {}
    for i_seq, j_seq in cycle:
      neighbours.setdefault(i_seq, []).append(j_seq)
      neighbours.setdefault(j_seq, []).append(i_seq)
    unpaired = [i_seq for i_seq in neighbours if self[i_seq]==1]
    if len(unpaired)!=1: return False
    def _find_path(path):
      i_seq = path[-1]
      single = len(path)%2==1
      if single: order = 1
      else:      order = 2
      for j_seq in neighbours[i_seq]:
        if j_seq in path: continue
        if self._bond_electrons(i_seq, j_seq)!=order: continue
        if single:
          if (self.atoms[j_seq].element.strip()=='N' and self[j_seq]==0 and
              self._is_bond_frozen(i_seq, j_seq) and
              len(self.get_bonds_containing_i_seq(j_seq))==3):
            return path+[j_seq]
          if self[j_seq]!=0: continue
        rc = _find_path(path+[j_seq])
        if rc: return rc
      return None
    path = _find_path(unpaired)
    if not path: return False
    for k in range(len(path)-1):
      i_seqs = (path[k], path[k+1])
      if k%2==0:
        self._add_electron_to_bond(i_seqs)
      else:
        self._subtract_electron_from_bond(i_seqs)
      if verbose: print('ring N+ : %s-%s\n' % (self.atoms[i_seqs[0]].quote(),
                                               self.atoms[i_seqs[1]].quote(),
                                              ))
    return True

  def form_bonds_using_networkx(self, verbose=False):
    import networkx as nx
    g = nx.DiGraph()
    #
    def generate_atom_nodes():
      for atom in self.atoms:
        yield (atom.i_seq,
               {'element':atom.element.strip(),
                'i_seq': atom.i_seq,
               })
    def generate_bond_edges(extend_based_on_proximity=False, verbose=False):
      for i_seqs in self.generate_bond_i_seqs():
        if i_seqs in self: continue
        self[i_seqs]=0 # adding bond with no electrons
        i_seq, j_seq = i_seqs
        if self._can_denote_electron_to_covalent_bond(i_seq, j_seq):
          self._add_electron_to_bond(i_seqs)
          if verbose: print('single: %s-%s\n%s' % (self.atoms[i_seq].quote(),
                                                   self.atoms[j_seq].quote(),
                                                   self))
        yield i_seqs
    #
    def generate_atoms_and_data(g):
      if self.first_i_seqs:
        for i_seq, (node, attrs) in enumerate(g.nodes(data=True)):
          if i_seq in self.first_i_seqs:
            yield i_seq, node, attrs
        # assert 0
      for i_seq, (node, attrs) in enumerate(g.nodes(data=True)):
        if i_seq in self.first_i_seqs: continue
        yield i_seq, node, attrs
    def atom_in_ring(cycle_bases, i_seq):
      for cb in cycle_bases:
        if i_seq in cb:
          return True
      return False
    t0=time.time()
    g.add_nodes_from(generate_atom_nodes())
    g.add_edges_from(generate_bond_edges(verbose=verbose))
    h = g.to_undirected()
    cycle_bases = nx.cycle_basis(h)
    if verbose: print('  Created graphs of molecule : %0.1fs' % (time.time()-t0))
    self.process_dangling_heavy_atoms()

    t0=time.time()
    # for i_seq, (node, attrs) in enumerate(g.nodes(data=True)):
    for i_seq, node, attrs in generate_atoms_and_data(g):
      if attrs['element'] in ['H', 'D']: continue
      assert i_seq==node, '%s %s' % (i_seq, node)

      if not atom_in_ring(cycle_bases, i_seq):
        continue
      if attrs['element'] in ['N']:
        bonds=self.get_bonds_containing_i_seq(i_seq)
        if len(bonds)==3:
          self.frozen_bonds+=bonds
          for i1, i2 in bonds:
            if i1==i_seq: self.first_i_seqs.append(i2)
            elif i2==i_seq: self.first_i_seqs.append(i1)
          #   self._add_electron_to_bond((i1, i2))
          #   if verbose: print('frozen: %s-%s\n' % (self.atoms[i1].quote(),
          #                                          self.atoms[i2].quote(),
          #                                         ))
          continue
        # elif len(bonds)==1:
        #   print(self)
        #   print(self.atoms[i_seq].quote())
        #   while self._can_denote_electron_to_covalent_bond(*bonds[0]):
        #     self._add_electron_to_bond(bonds[0])
        #   print(self)
          # assert 0

    # assert 0
    done_cycles = []
    t0=time.time()
    # for i_seq, (node, attrs) in enumerate(g.nodes(data=True)):
    for i_seq, node, attrs in generate_atoms_and_data(g):
      if attrs['element'] in ['H', 'D']: continue
      assert i_seq==node, '%s %s' % (i_seq, node)
      # =O
      if len(h.adj[i_seq])==1:
        j_seq=list(h.adj[i_seq].keys())[0]
        if self._can_denote_electron_to_covalent_bond(i_seq, j_seq):
          self._add_electron_to_bond((i_seq, j_seq))
          if verbose: print('double: %s-%s\n' % (self.atoms[i_seq].quote(),
                                                 self.atoms[j_seq].quote(),
                                                ))

      if i_seq not in self.first_i_seqs: break

      # rings
      cycle=[]
      for cb in cycle_bases:
        if i_seq in cb:
          for e in g.edges:
            if e[0]in cb and e[1] in cb:
              cycle.append(e)

      # for i_seqs in cycle:
      #   if i_seq in i_seqs:
      #     i1, i2 = i_seqs
      #     if self._can_denote_electron_to_covalent_bond(i1, i2):
      #       self._add_electron_to_bond((i1, i2))
      #       if verbose: print('ring double: %s-%s\n' % (self.atoms[i1].quote(),
      #                                              self.atoms[i2].quote(),
      #                                             ))
      #       print(self)
      # assert i_seq!=7

    # assert 0
    # for i_seq, node, attrs in generate_atoms_and_data(g):
    #   print('yield2',i_seq, node, attrs, self.show_atoms(i_seq), self.first_i_seqs)
    #   if attrs['element'] in ['H', 'D']: continue
    #   assert i_seq==node, '%s %s' % (i_seq, node)
      # try:
      #   cycle = nx.find_cycle(g, i_seq, orientation='ignore')
      # except Exception:
      #   pass
      if not cycle: continue
      tmp = []
      for bond in list(cycle): tmp.append(bond[0])
      tmp.sort()
      if tmp in done_cycles: continue
      done_cycles.append(tmp)
      tries=10
      cycle_charge_count=self.get_cycle_charge_count(cycle)
      # random.shuffle(cycle)

      subtract=[]
      while cycle_charge_count and tries:
        tries-=1
        if not tries:
          self.does_using_hyper_remove_electrons(cycle)
        while subtract:
          i_seqs = subtract.pop()
          self._subtract_electron_from_bond(i_seqs)
        for filter_non_tetra_coordinate in range(2,-1,-1):
          # cycle=_sort_on_element(cycle, self.atoms)
          for i_seq, j_seq in cycle:
            if filter_non_tetra_coordinate:
              if not self._is_c_c_bond(i_seq, j_seq):
                if verbose: print('skipping C-C bond')
                continue
            if self[i_seq]>0 and self[j_seq]>0:
              self._add_electron_to_bond((i_seq, j_seq))
              subtract.append((i_seq, j_seq))
              if verbose: print('rings : %s-%s\n%s' % (self.atoms[i_seq].quote(),
                                                       self.atoms[j_seq].quote(),
                                                       self))
        cycle_charge_count=self.get_cycle_charge_count(cycle)
        import random
        random.shuffle(cycle)
        # assert 0
      if cycle_charge_count:
        self._ring_nitrogen_takes_double_bond(cycle, verbose=verbose)
    if verbose: print('  Double & rings : %0.1fs' % (time.time()-t0))
    #
    # hyper and triple
    #
    t0=time.time()
    for i_seqs in self.generate_bond_i_seqs():
    # for bp in self.simple:
      if i_seqs not in self: continue
      if verbose: print('hyper',self)
      i_seq, j_seq = i_seqs
      assert i_seq in self
      assert j_seq in self
      while self._can_denote_electron_to_covalent_bond(i_seq,
                                                       j_seq,
                                                       verbose=verbose):
        self._add_electron_to_bond(i_seqs)
        if verbose: print('hyper : %s-%s\n' % (self.atoms[i_seq].quote(),
                                               self.atoms[j_seq].quote(),
                                              ))
    if verbose: print('  Hyper & triple : %0.1fs' % (time.time()-t0))

  def form_bonds(self, extend_based_on_proximity=False, verbose=False):
    if self.verbose or verbose: verbose=1
    # verbose=1
    self.form_bonds_using_networkx(verbose=verbose)

  def check_sulfur_bridge(self, verbose=False):
    assert 0
    atoms = self.hierarchy.atoms()
    for i_seq in self._generate_atoms():
      for j_seq in self._generate_atoms():
        if j_seq==i_seq: break
        atom1 = atoms[i_seq]
        atom2 = atoms[j_seq]
        if self[i_seq]<0 and self[j_seq]<0:
          bond0 = bond1 = bond2 = None
          for key in self:
            if type(key)==type(tuple([])):
              if i_seq in key and j_seq in key:
                bond0 = key
              elif i_seq in key and not bond1:
                other1=list(key)
                other1.remove(i_seq)
                if atoms[other1[0]].element_is_hydrogen():
                  bond1 = key
              elif j_seq in key and not bond2:
                other2=list(key)
                other2.remove(j_seq)
                if atoms[other2[0]].element_is_hydrogen():
                  bond2 = key
          if bond0 and bond1 and bond2:
            if verbose:
              print('-'*80)
              print(bond0, bond1, bond2)
              print(atoms[bond0[0]].quote())
              print(atoms[bond0[1]].quote())
              print(atoms[bond1[0]].quote())
              print(atoms[bond1[1]].quote())
              print(atoms[bond2[0]].quote())
              print(atoms[bond2[1]].quote())
            self[bond1]-=1
            self[bond2]-=1
            self[bond1[0]]+=1
            self[bond1[1]]+=1
            self[bond2[0]]+=1
            self[bond2[1]]+=1
            assert 0

  def extend_based_on_proximity(self):
    # use available electrons and proximity
    # needs more care or does not need bond proxies
    rc = self.get_possible_covalent_bonds()
    atoms = self.hierarchy.atoms()
    for i_seq, j_seq in rc:
      if verbose:
        print('  forming bond between %s %s' % (atoms[i_seq].quote(),
                                                atoms[j_seq].quote()))
      assert (i_seq, j_seq) not in self
      self[(i_seq, j_seq)] = 1
      self[i_seq]-=1
      self[j_seq]-=1

  def get_possible_covalent_bonds(self):
    def distance2(xyz1, xyz2):
      sum = 0
      for i in range(3): sum+=(xyz2[i]-xyz1[i])**2
      return sum
    rc = []
    atoms = self.hierarchy.atoms()
    for i_seq in self._generate_atoms():
      if self[i_seq]<1: continue
      for j_seq in self._generate_atoms():
        if j_seq==i_seq: break
        if self[j_seq]<1: continue
        atom1 = atoms[i_seq]
        atom2 = atoms[j_seq]
        # exclude H-H
        if atom1.element_is_hydrogen() and atom2.element_is_hydrogen(): continue
        # terminal atoms on a single amino acid C..N
        if not (atom1.element_is_hydrogen() or atom2.element_is_hydrogen()):
          continue
        d2 = distance2(atoms[i_seq].xyz, atoms[j_seq].xyz)
        if atom1.element_is_hydrogen() or atom2.element_is_hydrogen():
          if d2<1.5:
            rc.append([i_seq, j_seq])
          continue
        assert d2>9, ' %s-%s is %0.1f' % (atoms[i_seq].quote(),
                                          atoms[j_seq].quote(),
                                          d2,
                                          )
    return rc

  def validate_atomic_formal_charges(self, verbose=False):
    data = {'*'   : {'N'  : [-1,0,1],
                     'OXT': [1,0],
                     },
            'LYS' : {'NZ' : [-1]},
            'GLU' : {'OE2': [1]},
            'ASP' : {'OD2': [1]},
            }
    rc = []
    for i_seq in self._generate_atoms():
      atom = self.atoms[i_seq]
      residue_data = data.get(atom.parent().resname, {})
      residue_data.update(data['*'])
      if not residue_data:
        if self[i_seq]:
          rc.append(i_seq)
        assert 0
      else:
        if self[i_seq] in residue_data.get(atom.name.strip(), [0]): continue
      residue_data = data['*'] # needs to be only AA?
      if self[i_seq] in residue_data.get(atom.name.strip(), [0]): continue
      rc.append(i_seq)
    if verbose:
      for i_seq in rc:
        print(i_seq, self.atoms[i_seq].quote())
    return rc

  def get_conformer_charges(self):
    """Total charge of each alternate conformation.

    Returns
    -------
    dict
      {altloc: total charge} of the conformers (altloc blank + altloc) the
      distribution was built from; empty for a model without altlocs.
    """
    rc = {}
    for altloc, distribution in self.conformers.items():
      rc[altloc] = distribution.get_total_charge()
    return rc

  def get_residue_charges(self):
    """Charge of each residue of this distribution.

    Returns
    -------
    dict
      {(model id, chain id, resseq, icode): charge} summed over the atoms of
      the residue (the conformer's, for a distribution in self.conformers).
    """
    rc = {}
    for key, electrons in self.items():
      if type(key)==type(tuple([])): continue
      atom = self.atoms[key]
      rg = atom.parent().parent()
      chain = rg.parent()
      k = (chain.parent().id, chain.id, rg.resseq, rg.icode)
      rc[k] = rc.get(k, 0) - electrons
    return rc

  def get_conformer_charge_differences(self):
    """The residues whose charge differs between the conformers.

    Returns
    -------
    list
      [(label, {altloc: charge})] in residue order; charge None where the
      conformer has no atoms of the residue. Empty without conformers.
    """
    per = dict((altloc, d.get_residue_charges())
               for altloc, d in self.conformers.items())
    keys = []
    for charges in per.values():
      for k in charges:
        if k not in keys: keys.append(k)
    rc = []
    for k in sorted(keys):
      charges = dict((altloc, per[altloc].get(k)) for altloc in per)
      if len(set(charges.values())) > 1:
        label = '%s %s%s' % (k[1].strip(), k[2].strip(), k[3].strip())
        if k[0].strip(): label = 'model %s %s' % (k[0].strip(), label)
        rc.append((label, charges))
    return rc

  def get_total_charge(self):
    if self.conformers:
      charges = self.get_conformer_charges()
      values = sorted(set(charges.values()))
      if len(values) > 1:
        differences = self.get_conformer_charge_differences()
        shown = ['%s (%s)' % (label, ', '.join('%s: %s' % (a, c)
          for a, c in sorted(residue.items()))) for label, residue in
          differences[:10]]
        if len(differences) > 10:
          shown.append('%d more' % (len(differences) - 10))
        e = Sorry('The alternate conformations have different total '
          'charges (%s). The charge of the model is the charge of one '
          'conformer; check the protonation of the residues with altlocs.'
          '\nResidues whose charge differs between the conformers: %s'
          % (', '.join('%s: %d' % (a, charges[a]) for a in sorted(charges)),
             '; '.join(shown)))
        # plain Sorry for every caller; the marker lets a caller add its hint
        e.conformer_charge_mismatch = True
        raise e
      return values[0]
    total=0
    for key, electrons in self.items():
      if type(key)==type(tuple([])): continue
      total+=electrons
    return total*-1

  def get_charged_atoms(self):
    rc = []
    atoms = self.hierarchy.atoms()
    for key, electrons in self.items():
      if type(key)==type(tuple([])): continue
      if electrons:
        rc.append([ atoms[key],electrons])
    return rc

  def validate(self, ignore_water=False, raise_if_error=True):
    charged_atoms = self.get_charged_atoms()
    charged_residues = {}
    rc = {}

    atoms = self.hierarchy.atoms()
    for key, electrons in self.items():
      if type(key)==type(tuple([])):
        if self.is_metal_bond(key): pass
        elif electrons==0:
          outl = 'No electrons allocated to bond: %s-%s' % (
            atoms[key[0]].quote(),
            atoms[key[1]].quote(),
          )
          if raise_if_error: raise Sorry(outl)
          rc.setdefault(outl, [])
          rc[outl].append([ atoms[key[0]].quote(),
                            atoms[key[1]].quote(),
                            key])
      else:
        assert abs(electrons)<10
        element = atoms[key].element.strip()
        disallowed = disallowed_element_charges.get(element, None)
        # the C of a triple bond to N or O keeps its electron as a charge
        # (cyanide, isocyanide and CO: C-), and so does the O on such a C-
        # (CO: O+); the bonds of another conformer are not in self
        for bond in self.get_bonds_containing_i_seq(key):
          if bond not in self or self[bond]<3: continue
          for i_seq in bond:
            if i_seq==key: continue
            other = atoms[i_seq].element.strip()
            if element=='C' and other in ('N', 'O'): disallowed = None
            if element=='O' and other=='C' and self[i_seq]==1:
              disallowed = None
        outl = 'Element has strange number of electrons  %s  : %d' % (
          element,
          electrons)
        if electrons!=0 and disallowed is not None:
          def _comp_disallowed(actual, disallowed):
            if disallowed<0: return actual<=disallowed
            elif disallowed>0: return actual>=disallowed
            assert 0
          if _comp_disallowed(electrons, disallowed):
            if raise_if_error: raise Sorry(outl)
            rc.setdefault(outl, [])
            rc[outl].append([atoms[key].quote(), key])

    terminals = {}
    for atom, charge in charged_atoms:
      if atom.name in [' OXT']: terminals[atom.parent().id_str()]=charge
      ag = atom.parent()
      if get_class(ag.resname) in ['common_amino_acid']:
        base = base_amino_acid_charges.get(ag.resname, 0)
        tmp = charged_residues.setdefault(ag.id_str(), base)
        tmp += charge
        charged_residues[ag.id_str()] = tmp

      if ag.resname in other_charges:
        if ignore_water and ag.resname in ['HOH']: continue
        if charge!=other_charges[ag.resname]:
          outl = '  Residue %s has a problem with the charge : %s!=%s' % (
            ag.resname,
            charge,
            other_charges[ag.resname]
            )
        if raise_if_error: raise Sorry(outl)
        rc.setdefault(outl, [])
        rc[outl].append(atom.quote())

    for ag in self.hierarchy.atom_groups():
      delta = 1
      if ag.resname in ['HIS']: delta=2
      terminal_adjust = ag.id_str() in terminals
      charge = charged_residues.get(ag.id_str(), 0)
      outl = 'Unlikely charge for %s of %s' % (ag.resname, charge)
      if abs(charge-base_amino_acid_charges.get(ag.resname, 0)-int(terminal_adjust)) > delta:
        if raise_if_error: raise Sorry(outl)
        rc.setdefault(outl, [])
        rc[outl].append('"%s"' % ag.id_str())
    return rc

from libtbx.program_template import ProgramTemplate
from libtbx.utils import null_out
from libtbx import group_args

master_phil_str = '''
input
{
  selection = None
    .type = atom_selection
}
action
{
  show_formal_charges = False
    .type = bool
  show_non_zero_formal_charges = True
    .type = bool
  show_partial_charges = False
    .type = bool
  show_bond_types = False
    .type = bool
  ignore_water = False
    .type = bool
}
output
  .style = menu_item auto_align
{
  file_name_prefix = None
    .type = path
    .short_caption = Prefix for file name
    .help = Prefix for file name
    .input_size = 400
}
'''

def _label_atoms(molecule, atoms, i_seqs=None):
  '''
  Stores the quoted model atom on the RDKit atoms: a molecule is one residue, so
  its atom indices are not those of the model, and caps and added H have no model
  atom. i_seqs is {molecule index: index in atoms}; by default they are in step.
  '''
  for i, atom in enumerate(molecule.GetAtoms()):
    j = i if i_seqs is None else i_seqs.get(i)
    if j is not None:
      atom.SetProp('quote', atoms[j].quote())

def _atom_label(atom):
  return atom.GetProp('quote' if atom.HasProp('quote') else '_Name')

class Program(ProgramTemplate):
  description = '''
Count electrons

Inputs:
  PDB or mmCIF file containing atomic model
  Ligand CIF file, if needed
'''
  datatypes = ['model', 'restraint', 'phil']
  master_phil_str = master_phil_str

  def validate(self):
    self.data_manager.has_models(raise_sorry=True)

  def get_charge_of_molecule(self, molecule, model, verbose=False):
    return self.get_charge_of_molecule_rigid(molecule, model, verbose=verbose)

  def get_charge_of_molecule_rigid(self, molecule, model, verbose=False):
    from mmtbx.ligands import rdkit_utils
    rc = rdkit_utils.residue_rigid_components(
      model         = model,
      residue_group = molecule,
      # altloc        = molecule.altloc.strip(),
      verbose = verbose,
      )
    if verbose: print(rc.molecule)
    if rc.molecule.ok:
      _label_atoms(rc.molecule.mol, model.get_hierarchy().atoms(),
                   rc.molecule.rdkit_to_iseq)
      return rc.molecule.total_charge, rc.molecule.mol
    return None, None

  def get_charge_of_molecule_simple(self, molecule, model, iterations=1000, verbose=False):
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    from mmtbx.ligands.rdkit_utils import convert_model_to_rdkit

    def _generate_charges(largest):
      for i in range(largest+1):
        yield i
        if i: yield i*-1

    charges={}
    if verbose:
      for atom in model.get_atoms(): print(atom.quote())
    t1=time.time()
    for charge in _generate_charges(10):
      t0=time.time()
      dcm=convert_model_to_rdkit(model)
      if verbose: print(f' trying {charge=}')
      try:
        Chem.rdDetermineBonds.DetermineBonds(dcm,
                                             charge=charge,
                                             maxIterations=iterations,
                                             # useHueckel=True,
                                             allowChargedFragments=True,
                                             )
      except RuntimeError: # max interations
        continue
      except ValueError: # charge not possible
        continue
      if verbose: print(f'found solution for {charge}')
      n=0
      for atom in dcm.GetAtoms():
        if atom.GetFormalCharge():n+=1
      if not n in charges:
        charges[n]=charge
      if not (charge or n): break
      print(f'charge {charge} took {(time.time()-t0)*1000:0.2f}ms',
            file=self.logger)
    if verbose: print(charges)
    if 0:
      atoms=model.get_hierarchy().atoms()
      for bond in molecule.GetBonds():
        q1=atoms[bond.GetBeginAtomIdx()].quote()
        q2=atoms[bond.GetEndAtomIdx()].quote()
        print(f'{q1} - {q2} : {bond.GetBondType()}')
      Chem.rdDetermineBonds.DetermineConnectivity(dcm, charge=0)
      for bond in molecule.GetBonds():
        q1=atoms[bond.GetBeginAtomIdx()].quote()
        q2=atoms[bond.GetEndAtomIdx()].quote()
        print(f'{q1} - {q2} : {bond.GetBondType()}')

    if not charges: return None
    assert charges, 'charge solution not found'
    for n, charge in sorted(charges.items()):
      Chem.rdDetermineBonds.DetermineBonds(molecule,
                                           charge=charge,
                                           maxIterations=iterations,
                                           # useHueckel=True,
                                           allowChargedFragments=True,
                                           )
      break
    print(f'charges {charge} took {(time.time()-t1)*1000:0.2f}ms',
          file=self.logger)
    # Get the total formal charge of the molecule
    return Chem.GetFormalCharge(molecule)

  def run(self):
    from mmtbx.ligands.rdkit_utils import convert_model_to_rdkit_molecules
    # from mmtbx.ligands.rdkit_utils import populate_molecule

    model = self.data_manager.get_model()
    model.set_log(null_out())
    model.process(make_restraints=True)

    if self.params.input.selection:
      # not well tested
      assert 0
      new_model = model.selection(self.params.input.selection)
      new_model = model.select(new_model)
      model = new_model
    else:
      model = self.data_manager.get_model()
      if not model.has_hd():
        raise Sorry('Model must have Hydrogen atoms')
      model.set_log(null_out())
      model.process(make_restraints=True)

    t0=time.time()
    if 0:
      from mmtbx.ligands.rdkit_utils import convert_model_to_rdkit
      models=[model]
      molecules=[convert_model_to_rdkit(model)]
    else:
      molecules, models = convert_model_to_rdkit_molecules(model)
    # molecule = populate_molecule(molecule,
    #                              embed3d=True,
    #                              addHs=False,
    #                              removeHs=False,
    #                              verbose=1)
    charges=[]
    total_charge=0
    outl = ''
    for i_mol, residue_group in enumerate(model.get_hierarchy().residue_groups()):
      # for j, atom in enumerate(residue_group.atoms()): print(j,atom.quote())
      total_charge_each, molecule_each = self.get_charge_of_molecule(residue_group,
                                                                     model,
                                                                     verbose=False)
      if total_charge_each is None:
        #
        # try simple non-restraints rdkit
        #
        total_charge_each=self.get_charge_of_molecule_simple(molecules[i_mol],
                                                             models[i_mol],
                                                             verbose=False)
        print(f"Total formal charge simple: {total_charge_each}\n", file=self.logger)
        molecule_each=molecules[i_mol]
        _label_atoms(molecule_each, models[i_mol].get_hierarchy().atoms())
      else:
        molecules[i_mol]=molecule_each

      #
      # could be the next level of checking
      #
      # if total_charge_each is None:
      #   ed = electron_distribution(models[i_mol].get_hierarchy(),
      #                              models[i_mol].get_restraints_manager().geometry,
      #   )
      #   total_charge_each=ed.get_total_charge()
      #   molecule_each=molecules[i_mol]

      charges.append(total_charge_each)
      total_charge+=total_charge_each
      # ta=models[i_mol].get_hierarchy().atoms()
      # for i, atom in enumerate(molecule_each.GetAtoms()):
      #   if atom.GetFormalCharge():
      #     outl+=f'  {i+1:2d} {ta[i].quote()} : charge={atom.GetFormalCharge():2d}\n'
    if outl:
      print(f'\nNon-zero charged atoms\n{outl}')
    print(f"Total formal charge: {total_charge} \n", file=self.logger)
    print('Distribution time : %01.fms' % ((time.time()-t0)*1000), file=self.logger)

    if self.params.action.show_formal_charges or self.params.action.show_non_zero_formal_charges:
      outl=''
      if self.params.action.show_formal_charges:
        header='\nFormal charges'
      elif self.params.action.show_non_zero_formal_charges:
        header='\nFormal non-zero charges'
      for i_mol, molecule in enumerate(molecules):
        for i, atom in enumerate(molecule.GetAtoms()):
          show=False
          if self.params.action.show_formal_charges:
            show=True
          elif self.params.action.show_non_zero_formal_charges and atom.GetFormalCharge():
            show=True
          if show:
            outl+=f'  {i+1:2d} {_atom_label(atom)} : charge={atom.GetFormalCharge():2d}\n'

      if outl:
        print(f'{header}\n{outl}', file=self.logger)

    if self.params.action.show_partial_charges:
      outl=''
      for i_mol, molecule in enumerate(molecules):
        try:
          molecule.ComputeGasteigerCharges()
        except RuntimeError:
          outl = '  ComputeGasteigerCharges failed'
          break
        for i, atom in enumerate(molecule.GetAtoms()):
          pc=float(atom.GetProp('_GasteigerCharge'))
          print(f'{i+1:2d} {_atom_label(atom)} : charge={atom.GetFormalCharge():2d} partial={pc:5.2f}')
      if outl:
        print(f'\nPartial charges\n{outl}')

    if self.params.action.show_bond_types:
      outl=''
      for i_mol, molecule in enumerate(molecules):
        for bond in molecule.GetBonds():
          q1=_atom_label(bond.GetBeginAtom())
          q2=_atom_label(bond.GetEndAtom())
          outl+=f'  {q1} - {q2} : {bond.GetBondType()}\n'
      if outl:
        print(f'\nBond types\n{outl}')

    # self.report = self.atom_valences.report(
    #   ignore_water=self.params.input.ignore_water,
    #   show_detailed=True,
    #   )

    self.total_charge = total_charge

  def get_results(self):
    return group_args(#atom_valences = self.atom_valences,
                      #validation = self.report,
                      total_charge = self.total_charge,
                      )

class _formal_charges_distribution(dict):
  """formal_charges.model_charges (attribute formal_charges) with the
  methods of electron_distribution that callers of run use: {i_seq: -formal
  charge} of the charged atoms only (get and in know no other atom); [i_seq]
  is 0 for another atom of the model, and any other key a KeyError."""

  def __init__(self, result):
    self.formal_charges = result
    self.hierarchy = result.hierarchy
    for i_seq, charge in result.atom_charges.items():
      self[i_seq] = -charge

  def __missing__(self, i_seq):
    """0, the electrons of an atom of the model without a charge; KeyError
    for another key (the (i_seq, j_seq) of a bond, an i_seq outside the
    model)."""
    if i_seq in range(self.hierarchy.atoms_size()):
      return 0
    raise KeyError(i_seq)

  def __repr__(self):
    return self.show()

  def get_total_charge(self):
    """The total formal charge."""
    return self.formal_charges.get_total_charge()

  def get_charged_atoms(self):
    """[[atom, electrons]] of the charged atoms, in the order of the model."""
    atoms = self.hierarchy.atoms()
    return [[atoms[i], electrons] for i, electrons in sorted(self.items())]

  def show(self):
    """The charged atoms with their charges, the disagreements and the
    totals no template confirms (show_disagreements, show_unchecked), as
    text."""
    text = "".join(f"  {atom.quote()} {-electrons:+d}\n"
                   for atom, electrons in self.get_charged_atoms())
    if not text:
      text = "  no charged atoms\n"
    return text + self.show_disagreements() + self.show_unchecked()

  def show_disagreements(self):
    """formal_charges.disagreements, one per line, as text: the units that
    are their templates, where the templates' charges were preferred to
    another or a tied total of the atoms and bonds."""
    return "".join(f"  {disagreement}: the templates' charges are taken\n"
                   for disagreement in self.formal_charges.disagreements)

  def show_unchecked(self):
    """The totals no template confirms, one per line, as text."""
    return "".join(f"  not checked by a template: {unchecked}\n"
                   for unchecked in self.formal_charges.unchecked)

def run(pdb_filename=None,
        raw_records=None,
        pdb_hierarchy=None,
        crystal_symmetry=None,
        return_formal_charges=False,
        verbose=False,
        cif_objects=None,
        model=None,
        extra_sigma_bonds=None,
        specific_atom_charges=None,
        specific_atom_multiplicities=None,
        engine="legacy",
        log=None,
        ):
  """The net formal charge of a model, or the charges of its atoms.

  Parameters
  ----------
  pdb_filename, raw_records, pdb_hierarchy, crystal_symmetry, cif_objects
    The input a model is made from where none is given.
  return_formal_charges : bool
    Return the electrons of the atoms, not the total charge.
  verbose : bool
    Print the charges (engine="formal_charges": to log).
  model : mmtbx.model.manager
    An already processed model with restraints.
  extra_sigma_bonds : dict
    {i_seq: n}, single bonds to atoms not in the model.
  specific_atom_charges, specific_atom_multiplicities : list
    As in formal_charges.run; engine="formal_charges" only. A multiplicity of
    2 puts an unpaired electron on an atom of its selection other than a
    metal: select the atom that has it.
  engine : str
    "legacy" (electron_distribution) or "formal_charges"
    (formal_charges.run), which takes the model as it is. Among its stops
    (formal_charges module docstring): a C short of a bond (a C-terminus
    without OXT; give the bond in extra_sigma_bonds), a model with two or
    more altlocs or MODELs, a residue without H whose template has H on a
    C. It charges an N, O or S for an H it lacks (a water without H is O2-:
    leave such waters out).
  log : file object
    Where engine="formal_charges" prints: with verbose, show (the charges
    and the two lists below), else, when it returns the total,
    formal_charges.disagreements and formal_charges.unchecked (Returns).
    sys.stdout by default.

  Returns
  -------
  int or dict
    The total charge, or with return_formal_charges a dict of electrons,
    {i_seq: -charge} (an O- is 1). engine="legacy": an electron_distribution,
    which also has uncharged atoms and the bonds, {(i_seq, j_seq): order}.
    engine="formal_charges": the charged atoms only, with get_total_charge,
    get_charged_atoms and show, and the attribute formal_charges, the
    formal_charges.model_charges of the run. Check formal_charges.unchecked:
    the charges no template confirms (a conjugated dication or dianion is read
    as neutral, a radical as a closed shell), and formal_charges.disagreements:
    the units that are their templates, where the templates' charges were
    preferred to another or a tied total of the atoms and bonds (not every
    unit where the templates decide: formal_charges.model_charges). run
    prints both to log when it returns the total; with return_formal_charges
    only with verbose.

  Raises
  ------
  Sorry
    Where formal_charges.run stops; with engine="legacy" for a metal without
    a charge, conformers of different total charge or an i_seq in
    extra_sigma_bonds that the model lacks.
  ValueError
    For an unknown engine, or specific_atom_charges or
    specific_atom_multiplicities with engine="legacy".
  """
  if engine not in ("legacy", "formal_charges"):
    raise ValueError(f"electrons.run: unknown engine {engine!r}")
  if engine == "legacy" and (specific_atom_charges or
                             specific_atom_multiplicities):
    raise ValueError("electrons.run passes specific_atom_charges and "
      "specific_atom_multiplicities on only with engine='formal_charges'")
  if model is not None:
    return _run_electrons(model, return_formal_charges, verbose,
      extra_sigma_bonds, engine, specific_atom_charges,
      specific_atom_multiplicities, log)
  # legacy from Q|R...
  if pdb_filename:
    # Read file into pdb_input class
    inp = iotbx.pdb.input(file_name=pdb_filename)
  elif raw_records:
    inp = iotbx.pdb.input(lines=raw_records, source_info='lines from PDB')
  else:
    inp = None
    assert [pdb_hierarchy, crystal_symmetry].count(None) == 0

  # create a model manager
  from io import StringIO
  process_log = StringIO()
  default_scope = mmtbx.model.manager.get_default_pdb_interpretation_scope()
  working_params = default_scope.extract()
  # optional???
  working_params.pdb_interpretation.automatic_linking.link_metals=True
  model = mmtbx.model.manager(
    model_input = inp,
    pdb_hierarchy = pdb_hierarchy,
    crystal_symmetry = crystal_symmetry,
    restraint_objects=cif_objects,
    log = process_log,
  )
  model.process(make_restraints=True,
    pdb_interpretation_params = working_params)
  # get xray structure
  xrs = model.get_xray_structure()
  grm = model.get_restraints_manager()
  t0=time.time()
  return _run_electrons(model, return_formal_charges, verbose,
    extra_sigma_bonds, engine, specific_atom_charges,
    specific_atom_multiplicities, log)

def _run_electrons(model, return_formal_charges, verbose, extra_sigma_bonds,
                   engine, specific_atom_charges, specific_atom_multiplicities,
                   log):
  if engine == "formal_charges":
    from mmtbx.ligands import formal_charges
    distribution = _formal_charges_distribution(formal_charges.run(model,
      extra_sigma_bonds=extra_sigma_bonds,
      specific_atom_charges=specific_atom_charges,
      specific_atom_multiplicities=specific_atom_multiplicities))
    if verbose: print(distribution.show(), end="", file=log)
    if return_formal_charges: return distribution
    if not verbose:
      print(distribution.show_disagreements(), end="", file=log)
      print(distribution.show_unchecked(), end="", file=log)
    return distribution.get_total_charge()
  atom_valences = electron_distribution(
    model.get_hierarchy(),
    model.get_restraints_manager().geometry,
    verbose=verbose,
    extra_sigma_bonds=extra_sigma_bonds,
  )
  if verbose: print(atom_valences)
  rc = atom_valences.validate_atomic_formal_charges()
  if return_formal_charges: return atom_valences
  return atom_valences.get_total_charge()
