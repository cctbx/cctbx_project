"""Report on Ramachandran values for a model"""
from __future__ import absolute_import, division, print_function

import os
from collections import OrderedDict
import iotbx.phil
from libtbx.program_template import ProgramTemplate
# from six.moves import range
try:
  from phenix.program_template import ProgramTemplate
except ImportError:
  pass
from libtbx.utils import Sorry
from mmtbx.hydrogens import protonation_states

from cctbx.geometry_restraints.linking_class import linking_class
origin_ids = linking_class()

master_phil_str = """
display_peptide_types = True
  .type = bool
  .help = Show the protonation states read from the hydrogens: the side \
          chains whose state matters (His, Asp, Glu, Lys, Arg, Tyr, Cys), \
          the chain ends and both sides of every chain break. Those whose \
          valence is incomplete (not usable for QM as they are) come first
placed_h_only = False
  .type = bool
  .help = Protonation states: read a residue type only where at least one \
          residue of it has one of the hydrogens that tell its state (His \
          HD1 HE2, Asp HD1 HD2, Glu HE1 HE2, Lys HZ1 HZ2 HZ3, Arg HE HH11 \
          HH12 HH21 HH22, Tyr HH, Cys HG), and the chain starts only where \
          one has an H on its N: some models leave out every His ring H or \
          Tyr HH. What is left out is counted under Not read
display_rmsz_outliers = True
  .type = bool
rmsz_limit = 3.
  .type = float
legend = True
  .type = bool
quiet = False
  .type = bool
"""

def master_params():
  return iotbx.phil.parse(master_phil_str)

def print_list(ll, l=3, sep=', '):
  tmp=[]
  # for t in ll: tmp.append(t.strip())
  tmp=ll
  if len(ll)>l:
    return '%s ...' % sep.join(tmp[:l])
  return '%s' % sep.join(tmp)

def print_voids(rc):
  print()
  print('='*80)
  print('\n  Missing atoms analysis (comparison of model atom names and restraints)')
  if rc:
    errors=rc.get('errors', {})
    warnings=rc.get('warnings', {})
    waters=rc.get('water',[])
    comments=rc.get('comments', {})
    incomplete=rc.get('incomplete', {})
    remove=[]
    for key, item in warnings.items():
      if not item:
        remove.append(key)
    for key in remove: del warnings[key]
    if incomplete:
      print('\n    Gross errors')
      for key, item in incomplete.items():
        print('      %d %-25s %s' % (len(item), key, print_list(item)))
    if errors:
      print('\n    ERRORS')
      for resname, item in errors.items():
        print('    %3d %s residue has missing atoms'% (len(item), resname))
        for i, (resi, missing_heavies) in enumerate(item):
          print('         %s : %s' % (resi,','.join(missing_heavies)))
    if warnings:
      print('\n    Warnings')
      for resname, item in warnings.items():
        if item:
          print('    %3d %s residue has missing H' % (len(item), resname))
          for i, (resi, missing_hs) in enumerate(item):
            print('         %s : %s' % (resi,','.join(missing_hs)))
    if waters:
      print('\n    Missing water H : %d ~> %s' % (len(waters), print_list(waters)))
    if comments:
      print('\n    Comments')
      for resname, item in comments.items():
        print('    %3d %s residue has missing atoms'% (len(item), resname))
        for i, (resi, missing_heavies) in enumerate(item):
          print('         %s : %s' % (resi,','.join(missing_heavies)))
  else:
    print('\n  No missing atoms found.')

  print('  ...\n')

def print_protonation_states(s, out):
  print('='*80, file=out)
  print('\n  Protonation states of the amino acids (read from the hydrogens in '
        'the model)', file=out)
  groups = OrderedDict()    # text -> (group, [residues])
  for key, parts in s.states.items():
    for part in parts:
      group = ('Not usable for QM' if not part.qm_ok else
               'Flagged' if part.unusual else 'Usual')
      groups.setdefault(part.text, (group, []))[1].append(key)
  if not s.has_h:
    print('\n    No amino acid has hydrogens', file=out)
  elif not groups:
    print('\n    Nothing to report', file=out)
  width = max([32] + [len(text) for text in groups])   # residues in line
  def named(title, keys):
    if title != 'Not usable for QM':
      return print_list(keys)
    rows = [', '.join(keys[i:i+3]) for i in range(0, len(keys), 3)]
    return (',\n' + ' '*(width + 12)).join(rows)     # every one of them
  for title in ('Not usable for QM', 'Flagged', 'Usual'):
    lines = ['    %3d %-*s ~> %s' % (len(keys), width, text,
                                     named(title, keys))
             for text, (group, keys) in groups.items() if group == title]
    if lines:
      print('\n    %s' % title, file=out)
      print('\n'.join(lines), file=out)
  if s.not_read:
    print('\n    Not read, as none of the type has those hydrogens '
          '(placed_h_only):\n      %s' % ', '.join(
            '%s (%d)' % item for item in s.not_read.items()), file=out)
  print('  ...\n', file=out)

def Nietzsche(void):
  # looking into the void
  errors={}
  warnings={}
  comments={}
  incomplete={}
  waters=[]
  for resi, item in void.items():
    resc = item.get('class', None)
    resname = item.get('resname')
    if resc == 'water':
      h=item.get('missing',{})
      h=h.get('hydrogens',{})
      if list(h.keys())==['H1', 'H2']:
        waters.append(resi)
    elif resc == 'peptide':
      if 'incomplete' in item:
        incomplete.setdefault(item['incomplete'], [])
        incomplete[item['incomplete']].append(resi)
        continue
      h=item.get('missing',{})
      c=h.get('heavy',{})
      h=h.get('hydrogens',{})
      if c:
        errors.setdefault(resname, [])
        errors[resname].append([resi, list(c.keys())])
      if resname == 'CYS':
        warnings.setdefault(resname, [])
        if list(h.keys())==['HG']:
          warnings[resname].append([resi, list(h.keys())])
        else:
          errors.setdefault(resname, [])
          errors[resname].append([resi, list(h.keys())])
      elif resname == 'HIS':
        warnings.setdefault(resname, [])
        if list(h.keys())==['HD1', 'HE2']:
          warnings[resname].append([resi, list(h.keys())])
      else:
        if h:
          warnings.setdefault(resname, [])
          warnings[resname].append([resi, list(h.keys())])
    else:
      h=item.get('missing',{})
      c=h.get('heavy',{})
      h=h.get('hydrogens',{})
      comments.setdefault(resname, [])
      comments[resname].append([resi, list(c.keys())+list(h.keys())])
  rc={}
  rc['water']=waters
  rc['warnings']=warnings
  rc['errors']=errors
  rc['comments']=comments
  rc['incomplete']=incomplete
  return rc

def _generate_bonds_with_origin_ids_in_list(bond_proxies, specific_origin_ids=None):
  assert specific_origin_ids
  for specific_origin_id in specific_origin_ids:
    for p in bond_proxies.get_proxies_with_origin_id(specific_origin_id):
      yield p

def process_voids(v, model):
  grm=model.get_restraints_manager()
  sg_bonds=[]
  specific_origin_ids = [origin_ids.get_origin_id('SS BOND'),
                         # origin_ids.get_origin_id('metal coordination'),
                         # origin_ids.get_origin_id('Misc. bond'),
    ]
  for bond in grm.geometry.get_all_bond_proxies():
    if not hasattr(bond, 'get_proxies_with_origin_id'): continue
    for p in _generate_bonds_with_origin_ids_in_list(bond, specific_origin_ids):
      sg_bonds.append(p.i_seqs)
  atoms=model.get_hierarchy().atoms()
  bound_sg=[]
  for i, sgb in enumerate(sg_bonds):
    bound_sg.append(atoms[sgb[0]].parent().id_str().strip())
    bound_sg.append(atoms[sgb[1]].parent().id_str().strip())
  for key, item in v.items():
    if key=='warnings':
      for resname, issues in item.items():
        if resname=='CYS':
          remove=[]
          for i, iss in enumerate(issues):
            if iss[1]==['HG']:
              if iss[0].find('"')>-1:
                tmp=iss[0].split('"')[-1]
              else:
                tmp=iss[0]
              if tmp.strip() in bound_sg:
                remove.append(i)
          if remove:
            remove.reverse()
            for r in remove:
              del issues[r]
  return v

def rmsz(internal):
  if len(internal)==12:
    values=6
  elif len(internal)==7:
    values=3
  delta=abs(internal[values])
  return delta/internal[values+1]

def display_internals(internal):
  if len(internal)==12:
    atoms=2
  elif len(internal)==7:
    atoms=0
  outl=''
  tmp=[]
  for atom in internal[atoms]:
    tmp.append(' %s' % atom.split('"')[1])
  outl+=' -'.join(tmp)
  outl+=' ::  %7.3f' % (internal[atoms+1])
  outl+=' %7.3f' % (internal[atoms+2])
  outl+=' rmsZ: %4.1f' % (rmsz(internal))
  return outl

def process_restraints(model, limit=3):
  grm=model.get_restraints_manager()
  ph=model.get_hierarchy()
  atoms=ph.atoms()
  sites_cart=atoms.extract_xyz()
  site_labels = model.get_xray_structure().scatterers().extract_labels()
  bonds=[]
  for bp in grm.geometry.get_all_bond_proxies():
    if not hasattr(bp, 'get_proxies_with_origin_id'): continue
    for bl in bp.get_sorted(by_value="residual",
                            sites_cart=sites_cart,
                            site_labels = site_labels):
      if type(bl)==type(1): continue
      for bond in bl:
        if rmsz(bond)>limit:
          bonds.append(bond)
        else:
          break
  angles=[]
  for ap in grm.geometry.angle_proxies.get_sorted(
    by_value="residual",
    sites_cart=sites_cart,
    site_labels=site_labels,
    ):
    if type(ap)==type(1): continue
    for angle in ap:
      if rmsz(angle)>limit:
        angles.append(angle)
      else:
        break
  return bonds, angles

class Program(ProgramTemplate):
  prog = os.getenv('LIBTBX_DISPATCHER_NAME')
  description="""
  %(prog)s file.pdb [params.eff] [options ...]

Options:

  model=input_file      input PDB file

Example:

  %(prog)s model=1ubq.pdb
""" % locals()

  master_phil_str = master_phil_str

  datatypes = ['model','phil']
  # data_manager_options = ['model_skip_expand_with_mtrix']
  # known_article_ids = ['molprobity']

  def validate(self):
    self.data_manager.has_models(raise_sorry=True)
    model=self.data_manager.get_model()
    if not model.has_hd():
      raise Sorry('Model must have Hydrogen atoms')

  def run(self):
    self.results={}
    model = self.data_manager.get_model()
    # p = m.get_default_pdb_interpretation_params()
    # p.pdb_interpretation.nonbonded_distance_cutoff = nonbonded_distance_cutoff
    model.process(make_restraints=True) #pdb_interpretation_params=p

    missing_atoms_rc = model.get_missing_atoms()
    v=Nietzsche(missing_atoms_rc)
    process_voids(v, model) #.get_restraints_manager())
    if not self.params.quiet: print_voids(v)
    self.results['missing_atoms']=v

    if self.params.display_peptide_types:
      s = protonation_states.from_model(
        model, placed_h_only=self.params.placed_h_only)
      if not self.params.quiet: print_protonation_states(s, out=self.logger)
      self.results['protonation_states']=s

    if self.params.display_rmsz_outliers:
      limit=self.params.rmsz_limit
      show=5
      print('='*80)
      print('\n  Internal outliers')
      bonds, angles = process_restraints(model, limit=limit)
      if bonds:
        print('    Bond rmsZ over %4.1f' % limit)
        for i, bond in enumerate(bonds):
          print('    %s' % display_internals(bond))
          if i+1==show:
            if len(bonds)-show:
              print('      Plus %d more outliers' % (len(bonds)-show))
            break
      if angles:
        print('    Angle rmsZ over %4.1f' % limit)
        for i, angle in enumerate(angles):
          print('    %s' % display_internals(angle))
          if i+1==show:
            if len(angles)-show:
              print('      Plus %d more outliers' % (len(angles)-show))
            break
      print('  ...')
      self.results['rmsz']={'bonds': bonds, 'angles': angles}

    if self.params.legend and not self.params.quiet:
      legend = [
        '',
        '='*80,
        '',
        '  Residue legend',
        '',
        '    Eacn residue is identified by the internal conformer. For each altloc',
        '    letter used in the model, Phenix will generate an internal copy of the',
        '    entire chain. The conformer is added in double quotes while the altloc',
        '    is before the residue code. So:',
        '',
        '      "A"ASER A   1',
        '',
        '    is a SER which happens to have an altloc A in the conformer "A". Each',
        '    is added when detected.',
        '',
        '    The protonation states name a residue by its chain, number and name',
        '    (A 57 HIS), and are those of its first conformer.'
        ]
      print('\n'.join(legend))

  def get_results(self):
    return self.results
