
"""
Module for managing and manipulating all properties (and underlying objects)
associated with an atomic (or pseudo-atomic) model, including both basic
attributes stored in a PDB file, scattering information, and geometry
restraints.
"""

from __future__ import absolute_import, division, print_function

from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry, user_plus_sys_time, null_out
from libtbx import group_args, str_utils

import iotbx.pdb
import iotbx.cif.model
import iotbx.ncs
from cctbx import sgtbx
from iotbx.pdb.amino_acid_codes import one_letter_given_three_letter
# from iotbx.pdb.atom_selection import AtomSelectionError
from iotbx.pdb.misc_records_output import link_record_output
from iotbx.cif import category_sort_function

from cctbx.array_family import flex
from cctbx import xray
from cctbx import adptbx

from cctbx import adp_restraints
from cctbx import crystal

import mmtbx.restraints
import mmtbx.hydrogens
from mmtbx.hydrogens import riding
import mmtbx.model.statistics
import mmtbx.monomer_library.server
from mmtbx.geometry_restraints.torsion_restraints.utils import check_for_internal_chain_ter_records
import mmtbx.tls.tools as tls_tools
from mmtbx import ias
from collections import defaultdict

from mmtbx.ncs.ncs_utils import apply_transforms
from mmtbx.command_line import find_tls_groups
from mmtbx.monomer_library.pdb_interpretation import grand_master_phil_str
from mmtbx.geometry_restraints.torsion_restraints.reference_model import \
    add_reference_model_restraints_if_requested, reference_model_str, reference_model
from mmtbx.geometry_restraints.torsion_restraints.torsion_ncs import torsion_ncs
from mmtbx.refinement import print_statistics
from mmtbx.refinement import anomalous_scatterer_groups
from mmtbx.refinement import geometry_minimization
import collections
import hashlib

from scitbx import matrix
from iotbx.bioinformatics import sequence
from mmtbx.validation.sequence import master_phil as sequence_master_phil
from mmtbx.validation.sequence import validation as sequence_validation

import boost_adaptbx.boost.python as bp
import six
from six.moves import zip
from six.moves import range

ext = bp.import_ext("mmtbx_validation_ramachandran_ext")
from mmtbx_validation_ramachandran_ext import rama_eval
from mmtbx.rotamer.rotamer_eval import RotamerEval
from mmtbx.rotamer.rotamer_eval import RotamerID

from mmtbx.geometry_restraints import ramachandran

ext2 = bp.import_ext("iotbx_pdb_hierarchy_ext")
from iotbx_pdb_hierarchy_ext import *

from six.moves import cStringIO as StringIO
from copy import deepcopy
import re
import os
import sys
import math

from mmtbx.monomer_library import pdb_interpretation

from cctbx import geometry_restraints
from cctbx import geometry
from cctbx.geometry_restraints.linking_class import linking_class

known_scattering_tables = [
  "n_gaussian", "wk1995", "it1992", "electron", "neutron"]

time_model_show = 0.0

# Utilties for conversion of models to objects that can be pickled
# Not yet fully functional

def find_common_water_resseq_max(pdb_hierarchy):
  get_class = iotbx.pdb.common_residue_names_get_class
  hy36decode = iotbx.pdb.hy36decode
  result = None
  for model in pdb_hierarchy.models():
    for chain in model.chains():
      for rg in chain.residue_groups():
        for ag in rg.atom_groups():
          if (get_class(name=ag.resname) == "common_water"):
            try: i = hy36decode(width=4, s=rg.resseq)
            except (RuntimeError, ValueError): pass
            else:
              if (result is None or result < i):
                result = i
            break
  return result

def _hierarchy_fingerprint(hierarchy, water=True):
  """
  Cheap fingerprint of hierarchy content (not coordinates): changes if atoms
  are added, removed, renamed, reordered, or residues/conformers change.
  water=False: water is left out, so adding or removing it changes nothing.
  """
  get_class = iotbx.pdb.common_residue_names_get_class
  names = hierarchy.atoms().extract_name()
  selected = flex.bool(names.size(), True)
  items = []
  i_seq = 0
  for model in hierarchy.models():
    items.append(model.id)
    for chain in model.chains():
      chain_items = [chain.id]
      for rg in chain.residue_groups():
        for ag in rg.atom_groups():
          n_atoms = ag.atoms_size()
          if(not water and get_class(name=ag.resname) == "common_water"):
            for i in range(i_seq, i_seq+n_atoms): selected[i] = False
          else:
            chain_items.append("%s%s%s%s%d" % (
              rg.resseq, rg.icode, ag.altloc, ag.resname, n_atoms))
          i_seq += n_atoms
      if(water or len(chain_items) > 1): items.extend(chain_items)
  names = names.select(selected)
  items = [str(names.size()), "".join(names)] + items
  return hashlib.sha1("|".join(items).encode()).hexdigest()

def _link_bond_counts(geometry, atoms):
  """
  Link bonds: covalent bonds other than those of monomer library residues and
  standard polymer links (peptide, nucleic acid backbone), i.e. disulfides,
  metal coordination, monomer library links (e.g. isopeptide, glycosidic),
  user edits and cif_links, etc.
  Returns group_args:
    links: number of link bonds per atom (i_seq);
    standard_inter: number of standard bonds to other residues (e.g.
      peptide), for atoms that have link bonds.
  """
  origin_ids = linking_class()
  covalent = origin_ids.get_origin_id("covalent geometry")
  not_links = set([covalent] + [origin_ids.get_origin_id(key) for key in [
    "hydrogen bonds", "solvent network", "reference hydrogen bonds"]])
  links = collections.Counter()
  standard = []
  for i, row in enumerate(geometry.bond_params_table):
    for j, params in row.items():
      if(params.origin_id == covalent):
        standard.append((i, j))
      elif(params.origin_id not in not_links):
        links[i] += 1
        links[j] += 1
  standard_inter = collections.Counter()
  for i, j in standard:
    if(i not in links and j not in links): continue
    if(atoms[i].parent().parent().memory_id() ==
       atoms[j].parent().parent().memory_id()): continue
    standard_inter[i] += 1
    standard_inter[j] += 1
  return group_args(links = links, standard_inter = standard_inter)

# Atoms making standard polymer links; monomer library residue definitions
# already account for these bonds.
_polymer_link_atoms = {
  "peptide": ["N", "C"],
  "RNA":     ["P", "O3'", "O3*"],
  "DNA":     ["P", "O3'", "O3*"]}

def _missing_atoms_excused_by_links(residue_name, classification, expected,
                                    missing, link_bond_counts, mon_lib_srv):
  """
  Names of missing atoms that are legitimately absent because their parent
  atom makes link bonds (e.g. OD2 of ASP with CG linked to N of another
  residue).
  Link bond of polymer link atom (e.g. N of peptide) that does not make the
  standard polymer bond (e.g. first residue in chain) replaces that bond and
  does not remove atoms. Per other link bond of parent atom one missing non-H
  atom bonded to it is excused. If parent atom has such link bonds, all
  missing H atoms bonded to it are excused (their number depends on bond order
  and protonation). Also missing atoms bonded to excused atoms are excused
  (e.g. HO1 of lost O1 of a sugar).
  """
  result = set()
  linked = {}
  polymer_link_atoms = _polymer_link_atoms.get(classification, [])
  for a in expected:
    n = link_bond_counts.links.get(a.i_seq, 0)
    if(n == 0): continue
    name = a.name.strip()
    if(name in polymer_link_atoms and
       link_bond_counts.standard_inter.get(a.i_seq, 0) == 0):
      n -= 1
    if(n > 0): linked[name] = n
  missing_names = set(missing.get("heavy", {}).keys()) | set(
    missing.get("hydrogens", {}).keys())
  if(len(linked) == 0 or len(missing_names) == 0): return result
  comp = mon_lib_srv.get_comp_comp_id_direct(residue_name.split("%")[0])
  if(comp is None): return result
  is_h = {}
  for a in comp.atom_list:
    is_h[a.atom_id] = a.type_symbol.strip().upper() in ["H", "D"]
  bonded = {}
  for b in comp.bond_list:
    bonded.setdefault(b.atom_id_1, set()).add(b.atom_id_2)
    bonded.setdefault(b.atom_id_2, set()).add(b.atom_id_1)
  for parent, n_links in linked.items():
    neighbors = bonded.get(parent, set()) & missing_names
    heavy = sorted([x for x in neighbors if not is_h.get(x)], reverse=True)
    result.update(heavy[:n_links])
    result.update([x for x in neighbors if is_h.get(x)])
  while True:
    more = set([x for x in missing_names - result
                if bonded.get(x, set()) & result])
    if(len(more) == 0): break
    result.update(more)
  return result

def _missing_hydrogens_that_can_be_placed(residue_name, missing_heavy,
                                          missing_hydrogens, mon_lib_srv):
  """
  Of the H atoms that a residue lacking non-H atoms (missing_heavy) is
  missing, those whose parent atom is there with at least two of its non-H
  neighbours in the residue definition (all of them, if it has fewer). So HA
  of a residue cut back to the backbone counts, HB2 and HB3 of one cut after
  CB do not. An H that the residue definition has no bond for counts too.
  This follows what reduce2 places, but not exactly: reduce2 also places
  some H that are left out here (H of an N without CA, ring H next to a
  missing ring atom) and does not place some that count here (HD11, HD12
  and HD13 of ILE without CB).
  """
  bonded = {}
  heavy = set()
  comp = mon_lib_srv.get_comp_comp_id_direct(residue_name)
  if(comp is not None):
    for a in comp.atom_list: # type_symbol is None if restraints lack it
      if(str(a.type_symbol).strip().upper() not in ["H", "D"]):
        heavy.add(a.atom_id)
    for b in comp.bond_list:
      bonded.setdefault(b.atom_id_1, set()).add(b.atom_id_2)
      bonded.setdefault(b.atom_id_2, set()).add(b.atom_id_1)
  missing_heavy = set(missing_heavy)
  result = []
  for name in missing_hydrogens:
    can_be_placed = True
    for parent in bonded.get(name, []):
      neighbours = bonded[parent] & heavy
      n_needed = min(2, len(neighbours))
      if(parent in missing_heavy or
         len(neighbours - missing_heavy) < n_needed):
        can_be_placed = False
    if(can_be_placed): result.append(name)
  return result

def _missing_atoms_records(acp, mon_lib_srv=None, link_bond_counts=None):
  """
  Missing atoms per residue (conformer) from processed model: one record per
  monomer mapping that has missing atoms or is incomplete.
  If link_bond_counts (see _link_bond_counts()) are given, records have names
  of missing atoms excused by links (excused), otherwise excused is None.
  Returns None if residues are not mapped to hierarchy atoms; this happens if
  NCS shortcut was used (use_ncs_to_build_restraints): only master copy is
  interpreted, using temporary hierarchy.
  """
  import bisect
  atoms = acp.pdb_hierarchy.atoms()
  sites_cart = atoms.extract_xyz()
  get_class = iotbx.pdb.common_residue_names_get_class
  r = 2.5
  x = sites_cart.parts()[0]
  by_x = (x == x).iselection()
  by_x = by_x.select(flex.sort_permutation(x.select(by_x)))
  x_by_x = x.select(by_x)
  def sg_is_bonded(sg):
    x0 = sg.xyz[0]
    near = by_x[
      bisect.bisect_left(x_by_x, x0-r):bisect.bisect_right(x_by_x, x0+r)]
    d2 = (sites_cart.select(near) - sg.xyz).dot()
    for i in near.select(d2 < r**2):
      a = atoms[i]
      if(a.element.strip().upper() in ["H", "D"]): continue
      if(get_class(name=a.parent().resname) == "common_water"): continue
      if(a.parent().parent().memory_id() ==
         sg.parent().parent().memory_id()): continue
      return True
    return False
  result = []
  for mm in acp.all_monomer_mappings:
    expected = mm.expected_atoms
    if(isinstance(expected, dict)): expected = list(expected.values())
    if(len(expected) == 0): continue
    ag = expected[0].parent()
    if(ag is None): return None
    if(not (mm.incomplete_info or mm.missing_atoms_info)): continue
    missing = mm.missing_atoms_info or {}
    sg_bonded = False
    if(ag.resname == "CYS" and "HG" in missing.get("hydrogens", {})):
      for a in expected:
        if(a.name.strip() == "SG" and sg_is_bonded(a)): sg_bonded = True
    excused = None
    if(link_bond_counts is not None):
      excused = _missing_atoms_excused_by_links(
        residue_name     = mm.residue_name,
        classification   = mm.classification,
        expected         = expected,
        missing          = missing,
        link_bond_counts = link_bond_counts,
        mon_lib_srv      = mon_lib_srv)
    id_str = ag.id_str()
    # Conformers the residue group does not own (inherited by
    # pdb_interpretation from other residues of the chain) are not reported;
    # a residue group without conformers is reported once, under blank key.
    own = set(g.altloc for g in ag.parent().atom_groups()
              if g.altloc.strip())
    if(mm.conf_altloc and own and mm.conf_altloc not in own): continue
    if(mm.conf_altloc and own):
      key        = mm.conf_altloc + id_str[1:]
      legacy_key = '"%s"%s' % (mm.conf_altloc, id_str)
    else:
      key        = id_str
      legacy_key = id_str
    result.append(group_args(
      key            = key,
      legacy_key     = legacy_key,
      resname        = ag.resname,
      classification = mm.classification,
      incomplete     = mm.incomplete_info,
      missing        = missing,  # {"heavy"/"hydrogens": {name: chem_comp_atom}}
      excused        = excused,  # set of names or None (links unknown)
      sg_bonded      = sg_bonded))
  return result

def cctbx_depreciation_warning(s):
  print('%s\n# cctbx depreciation warning: %s\n%s' %(
    '~'*80, s, '~'*80))

class xh_connectivity_table(object):
  # XXX need angle information as well
  def __init__(self, geometry, xray_structure):
    bond_proxies_simple, asu = geometry.geometry.get_all_bond_proxies(
        sites_cart=xray_structure.sites_cart())
    scatterers = xray_structure.scatterers()
    self.table = []
    for proxy in bond_proxies_simple:
      i_seq, j_seq = proxy.i_seqs
      i_x, i_h = None, None
      if(scatterers[i_seq].element_symbol() in ["H", "D"]):
        i_h = i_seq
        i_x = j_seq
        site_x = scatterers[i_x].site
        site_h = scatterers[i_h].site
        const_vect = flex.double(site_h)-flex.double(site_x)
        distance_model = xray_structure.unit_cell().distance(site_x, site_h)
        self.table.append([i_x, i_h, const_vect, proxy.distance_ideal,
                           distance_model])
      if(scatterers[j_seq].element_symbol() in ["H", "D"]):
        i_h = j_seq
        i_x = i_seq
        site_x = scatterers[i_x].site
        site_h = scatterers[i_h].site
        const_vect = flex.double(site_h)-flex.double(site_x)
        distance_model = xray_structure.unit_cell().distance(site_x, site_h)
        self.table.append([i_x, i_h, const_vect, proxy.distance_ideal,
                           distance_model])

class xh_connectivity_table2(object):
  def __init__(self, geometry, xray_structure):
    bond_proxies_simple, asu = geometry.geometry.get_all_bond_proxies(
        sites_cart=xray_structure.sites_cart())
    scatterers = xray_structure.scatterers()
    self.table = {}
    for proxy in bond_proxies_simple:
      i_seq, j_seq = proxy.i_seqs
      i_x, i_h = None, None
      if(scatterers[i_seq].element_symbol().upper() in ["H", "D"]):
        i_h = i_seq
        i_x = j_seq
      if(scatterers[j_seq].element_symbol().upper() in ["H", "D"]):
        i_h = j_seq
        i_x = i_seq
      if([i_x, i_h].count(None)==0):
        site_x = scatterers[i_x].site
        site_h = scatterers[i_h].site
        const_vect = flex.double(site_h)-flex.double(site_x)
        distance_model = xray_structure.unit_cell().distance(site_x, site_h)
        self.table.setdefault(i_h, []).append([i_x, i_h, const_vect,
          proxy.distance_ideal, distance_model])
    for p in geometry.geometry.angle_proxies:
      k,l,m = p.i_seqs
      els = [scatterers[k].element_symbol().upper(),
             scatterers[l].element_symbol().upper(),
             scatterers[m].element_symbol().upper()]
      o = flex.double()
      h = []
      ih=None
      if(els.count("H")<2 and els.count("D")<2):
        for i in p.i_seqs:
          s = scatterers[i]
          o.append(s.occupancy)
          sct = s.scattering_type.strip().upper()
          h.append(sct)
          if(sct in ["H","D"]): ih = i
        if("H" in h and not o.all_eq(o[0])):
          self.table.setdefault(ih).append(p.i_seqs)

class restraints_scale_manager(object):
  """
  Individual scaling of bond and angle restraint weights depending on how much
  a restraint deviates from its ideal value and on the local map quality
  (density_rank, see scale()).

  Scale factors are kept here per restraint, by the i_seqs of its atoms, for
  as long as the model lives (select() gives a manager for the selected
  model). They are not a part of the restraints: apply() multiplies the
  weights of matching restraints by them and remove() sets the weights
  back. Between remove() and apply() restraints can be changed or re-made in
  any way. Atoms are identified by their labels as well, so scale factors of
  atoms that are not at their place anymore are dropped.

  Only restraints of covalent geometry are scaled (not hydrogen bond, metal
  coordination, link and other restraints of different origin), and only
  those that do not involve H or D, are not symmetry (asu) bonds, and are the
  only restraint of their atom pair or triplet.

  Restraints that involve H or D have one scale factor for all of them
  instead (hd_scale, see set_hd_scale()). It is meant to undo a reduction of
  the overall weight of restraints: that weight is chosen looking at non-H
  atoms only, and H atoms refined individually (water H for example) have
  too little signal in the data to keep their geometry without restraints.
  """

  # Density rank separating weak (<) from strong (>=) density.
  density_rank_threshold = 0.5
  # Deviations from ideal: (tighten if larger [weak, strong density],
  #                         loosen if smaller [weak, strong density]).
  bond_limits  = group_args(outlier = (0.03, 0.04), good = (0.010, 0.015))
  angle_limits = group_args(outlier = (3.0,  5.0),  good = (1.5,   1.5))
  # Weight multipliers.
  repeat_outlier_factor = 2.     # outlier that was already scaled once
  loosen_factor_weak    = 1./1.5 # good geometry, weak density
  loosen_factor_strong  = 1./4   # good geometry, strong density

  def __init__(self, model):
    self.model = model
    # Scale factors: {i_seqs: scale}, see bond_key() and angle_key()
    self.bond_scales  = {}
    self.angle_scales = {}
    # Restraints that were scaled as outliers at least once
    self.bond_outliers  = set()
    self.angle_outliers = set()
    # Labels of atoms at the time scale factors were last updated
    self.atom_ids = None
    self.n_dropped = 0
    # Scale factor of all bond and angle restraints that involve H or D
    self.hd_scale = 1
    # Weights before apply(), None if scale factors are not applied
    self._table_weights = None # {i_seqs: weight}, bond params table
    self._bond_weights  = None # {i_seqs: weight}, bond proxies
    self._angle_weights = None # {i_seqs: weight}, angle proxies

  @staticmethod
  def bond_key(i_seqs):
    i, j = i_seqs
    if i > j: return (j, i)
    return (i, j)

  @staticmethod
  def angle_key(i_seqs):
    i, j, k = i_seqs
    if i > k: return (k, j, i)
    return (i, j, k)

  def applied(self):
    return self._table_weights is not None

  def is_empty(self):
    return len(self.bond_scales) == 0 and len(self.angle_scales) == 0 and \
      self.hd_scale == 1

  def set_hd_scale(self, scale):
    """
    Set the scale factor of bond and angle restraints that involve H or D.
    If scale factors are applied now they are applied again with the new
    value.
    """
    assert scale > 0
    if scale == self.hd_scale: return
    was_applied = self.applied()
    if was_applied: self.remove()
    self.hd_scale = scale
    if was_applied: self.apply()

  def _geometry(self):
    return self.model.get_restraints_manager().geometry

  def _bond_proxies(self, update):
    """
    Simple bond proxies: up to date with current coordinates (update=True) or
    whatever the restraints manager has now, if anything.
    """
    g = self._geometry()
    if update:
      return g.get_all_bond_proxies(
        sites_cart = self.model.get_sites_cart())[0]
    if g._pair_proxies is None or g._pair_proxies.bond_proxies is None:
      return []
    return g._pair_proxies.bond_proxies.simple

  def _angle_proxies(self):
    proxies = self._geometry().angle_proxies
    if proxies is None: return []
    return proxies

  # Origin of restraints that can be scaled
  origin_id = linking_class().get_origin_id("covalent geometry")

  def _unique(self, proxies, key_function):
    """
    {key: proxy} for proxies of covalent geometry with keys that occur once
    among all proxies.
    """
    result = {}
    repeated = set()
    for proxy in proxies:
      key = key_function(proxy.i_seqs)
      if key in result: repeated.add(key)
      result[key] = proxy
    for key in repeated: del result[key]
    for key in list(result.keys()):
      if result[key].origin_id != self.origin_id: del result[key]
    return result

  def _drop_moved_atoms(self):
    """
    Drop scale factors that involve atoms that are not where they were when
    the scale factors were set (atoms were added, removed or re-ordered
    without select() of this manager being used).
    """
    if self.atom_ids is None: return
    atoms = self.model.get_hierarchy().atoms()
    n = min(atoms.size(), len(self.atom_ids))
    cache = {}
    def same(i_seq):
      if not i_seq in cache:
        cache[i_seq] = i_seq < n and \
          atoms[i_seq].id_str() == self.atom_ids[i_seq]
      return cache[i_seq]
    for scales, outliers in [(self.bond_scales,  self.bond_outliers),
                             (self.angle_scales, self.angle_outliers)]:
      for key in list(scales.keys()):
        if not all([same(i_seq) for i_seq in key]):
          del scales[key]
          self.n_dropped += 1
      for key in list(outliers):
        if not all([same(i_seq) for i_seq in key]):
          outliers.remove(key)
    self.atom_ids = [a.id_str() for a in atoms]

  def _scale_one(self, delta, rank, limits, factor, outliers, key):
    """
    Weight multiplier for one restraint. delta: absolute deviation from ideal,
    rank: mean density rank of atoms involved (0: weakest, 1: strongest).
    """
    assert 0 <= rank <= 1, rank
    strong = rank >= self.density_rank_threshold
    result = 1
    if delta > limits.outlier[strong]:
      if key in outliers:
        result = self.repeat_outlier_factor
      else:
        result = factor
        outliers.add(key)
    # Note: rank equal to the threshold counts as strong density for the
    # outlier limit and as weak density here.
    if rank > self.density_rank_threshold:
      if delta < limits.good[1]: result = self.loosen_factor_strong
    else:
      if delta < limits.good[0]: result = self.loosen_factor_weak
    return result

  def scale(self, factor, density_rank):
    """
    Update scale factors using current coordinates.

    factor: weight multiplier for restraints that deviate too much from ideal
            (applied once per restraint, repeat_outlier_factor after that).
    density_rank: per atom value between 0 (weakest density) and 1 (strongest
            density), flex.double of the size of the model. Values for H and D
            are not used.
    """
    assert density_rank.size() == self.model.size()
    was_applied = self.applied()
    if was_applied: self.remove()
    self._drop_moved_atoms()
    hd_selection = self.model.get_hd_selection()
    # BONDS
    unit_cell = self.model.crystal_symmetry().unit_cell()
    sites_frac = self.model.get_sites_frac()
    proxies = self._unique(self._bond_proxies(update = True), self.bond_key)
    for key, proxy in proxies.items():
      i, j = proxy.i_seqs
      if hd_selection[i] or hd_selection[j]: continue
      delta = abs(proxy.distance_ideal -
        unit_cell.distance(sites_frac[i], sites_frac[j]))
      scale = self._scale_one(
        delta    = delta,
        rank     = (density_rank[i] + density_rank[j])/2,
        limits   = self.bond_limits,
        factor   = factor,
        outliers = self.bond_outliers,
        key      = key)
      if scale != 1:
        self.bond_scales[key] = self.bond_scales.get(key, 1) * scale
    # ANGLES
    sites_cart = self.model.get_sites_cart()
    proxies = self._unique(self._angle_proxies(), self.angle_key)
    for key, proxy in proxies.items():
      i, j, k = proxy.i_seqs
      if hd_selection[i] or hd_selection[j] or hd_selection[k]: continue
      angle_model = geometry.angle(
        (sites_cart[i], sites_cart[j], sites_cart[k])).angle_model
      delta = abs(proxy.angle_ideal - angle_model)
      scale = self._scale_one(
        delta    = delta,
        rank     = (density_rank[i] + density_rank[j] + density_rank[k])/3,
        limits   = self.angle_limits,
        factor   = factor,
        outliers = self.angle_outliers,
        key      = key)
      if scale != 1:
        self.angle_scales[key] = self.angle_scales.get(key, 1) * scale
    self.atom_ids = [a.id_str() for a in self.model.get_hierarchy().atoms()]
    if was_applied: self.apply()

  def apply(self):
    """
    Multiply weights of restraints by their scale factors, until remove().
    Bond weights are set both in the bond params table and in the existing
    bond proxies, so they stay if the restraints manager re-generates the
    proxies from the table.
    """
    if self.applied(): return
    self._drop_moved_atoms()
    self._table_weights, self._bond_weights, self._angle_weights = {}, {}, {}
    table = self._geometry().bond_params_table
    bond_scales = dict(self.bond_scales)
    hd_selection = None
    if self.hd_scale != 1:
      hd_selection = self.model.get_hd_selection()
      for i_seq, bonded in enumerate(table):
        for j_seq in bonded.keys():
          if hd_selection[i_seq] or hd_selection[j_seq]:
            bond_scales[self.bond_key((i_seq, j_seq))] = self.hd_scale
    for key, scale in bond_scales.items():
      params = table.lookup(key[0], key[1])
      if params is None or params.origin_id != self.origin_id: continue
      self._table_weights[key] = params.weight
      params.weight = params.weight * scale
    for scales, proxies, saved in [
        (self.bond_scales,
         self._unique(self._bond_proxies(update = False), self.bond_key),
         self._bond_weights),
        (self.angle_scales,
         self._unique(self._angle_proxies(), self.angle_key),
         self._angle_weights)]:
      for key, proxy in proxies.items():
        scale = scales.get(key)
        if hd_selection is not None:
          for i_seq in key:
            if hd_selection[i_seq]: scale = self.hd_scale
        if scale is None: continue
        saved[key] = proxy.weight
        proxy.weight = proxy.weight * scale

  def remove(self):
    """
    Set the weights back to what they were before apply().
    """
    if not self.applied(): return
    table = self._geometry().bond_params_table
    for key, weight in self._table_weights.items():
      params = table.lookup(key[0], key[1])
      if params is not None: params.weight = weight
    # Bond proxies re-generated since apply() have the weights of the table:
    # the weight from the table (if saved) is the one to set back then.
    bond_weights = dict(self._table_weights)
    bond_weights.update(self._bond_weights)
    for proxies, saved in [
        (self._unique(self._bond_proxies(update = False), self.bond_key),
         bond_weights),
        (self._unique(self._angle_proxies(), self.angle_key),
         self._angle_weights)]:
      for key, proxy in proxies.items():
        weight = saved.get(key)
        if weight is not None: proxy.weight = weight
    self._table_weights, self._bond_weights, self._angle_weights = [None]*3

  def select(self, selection, model):
    """
    Manager for the selected model (model = self.model.select(selection)).
    If scale factors are applied now they are applied in the result too
    (selected restraints have the weights of the restraints they are made
    from).
    """
    assert selection.size() == self.model.size()
    self._drop_moved_atoms()
    new_i_seq = [-1]*selection.size()
    n = 0
    for i_seq, flag in enumerate(selection):
      if flag:
        new_i_seq[i_seq] = n
        n += 1
    def new_key(key):
      result = tuple([new_i_seq[i_seq] for i_seq in key])
      if -1 in result: return None
      return result
    def select_dict(d):
      if d is None: return None
      result = {}
      for key, value in d.items():
        k = new_key(key)
        if k is not None: result[k] = value
      return result
    def select_set(s):
      result = set()
      for key in s:
        k = new_key(key)
        if k is not None: result.add(k)
      return result
    result = restraints_scale_manager(model = model)
    result.bond_scales    = select_dict(self.bond_scales)
    result.angle_scales   = select_dict(self.angle_scales)
    result.bond_outliers  = select_set(self.bond_outliers)
    result.angle_outliers = select_set(self.angle_outliers)
    result.n_dropped      = self.n_dropped
    result.hd_scale       = self.hd_scale
    if self.atom_ids is not None:
      result.atom_ids = [id_str for id_str, flag
        in zip(self.atom_ids, selection) if flag]
    result._table_weights = select_dict(self._table_weights)
    result._bond_weights  = select_dict(self._bond_weights)
    result._angle_weights = select_dict(self._angle_weights)
    return result

class manager(object):
  """
  Wrapper class for storing and manipulating an iotbx.pdb.hierarchy object and
  a cctbx.xray.structure object, plus optional restraints-related objects.
  Being refactored to handle all model needs.
  Refactoring roadmap:
  1. Be able to create it in a new way (from model_input object) and keep
    everything else working. This constraints changing names of variables.
  2. Use it in some small places.
  3. Use it in phenix.refine and make sure it is really working
  4. Check all places where it is used and convert them to new way of creating it.
  5. Start refactoring with phenix.refine to remove unnecessary things.
  """

  def __init__(self,
      model_input               = None,
      pdb_hierarchy             = None,
      crystal_symmetry          = None,
      restraint_objects         = None,
      monomer_parameters        = None, # mmtbx.utils.cif_params scope # temporarily for phenix.refine
      stop_for_unknowns         = True,
      log                       = None,
      expand_with_mtrix         = True,
      process_biomt             = True,
      skip_ss_annotations       = False):
    # Assert basic assumptions
    if(model_input is not None): assert pdb_hierarchy is None
    if(pdb_hierarchy is not None):
      assert model_input is None
      # assert crystal_symmetry is not None
    # Internals
    self._processed         = False
    self._xray_structure    = None
    self.tls_groups         = None
    self.restraints_manager = None
    self._pdb_hierarchy = pdb_hierarchy
    self._model_input = model_input
    self._restraint_objects = restraint_objects
    self._monomer_parameters = monomer_parameters
    self._shift_cart = None # shift of this model since original location
    self._unit_cell_crystal_symmetry = None # original crystal symmetry
    self._stop_for_unknowns = stop_for_unknowns
    self._processed_pdb_file = None
    self._crystal_symmetry = crystal_symmetry
    self.refinement_flags = None
    self.ias_manager = None # XXX MOVE IAS STUFF OUTSIDE COMPLETELY! XXX
    self.use_ias = False    # XXX MOVE IAS STUFF OUTSIDE COMPLETELY! XXX
    self._ncs_groups = None
    self._anomalous_scatterer_groups = []
    self.log = log
    self._model_number = None
    self._info= group_args() # holds any info desired
    self.exchangable_hd_groups = []
    self.original_xh_lengths = None
    self.riding_h_manager = None
    self._pdb_interpretation_params = None
    self._neutralized = False
    # Used for reprocessing (that needs to go). Only used in this file.
    # XXX REMOVE WHEN POSSIBLE! XXX
    self.scattering_dict_info = None
    # Extract SS info
    self._ss_annotation = None
    if self._model_input is not None and not skip_ss_annotations:
      self._ss_annotation = self._model_input.extract_secondary_structure()


    self.link_records_in_pdb_format = None # Nigel's stuff up to refactoring
    self._all_monomer_mappings = None
    self._monomer_mapping_i_seqs = None
    self._missing_atoms_records = None # see _get_missing_atoms_records()
    self._missing_atoms_fingerprint = None
    self._missing_atoms_links_known = False
    self._has_all_hydrogens = None # see has_all_hydrogens()

    # These are new
    self.xray_scattering_dict = None    # 2020: leave only one: self._scattering_dict
    self.neutron_scattering_dict = None # 2020: leave only one: self._scattering_dict
    self._has_hd = None
    self.model_statistics_info = None
    self._master_sel = flex.size_t([]) # selection of master part if NCS constraints are in use
    self._atom_selection_cache = None
    self._ncs_obj = None
    self._mon_lib_srv = None
    self._ener_lib = None
    self._rotamer_eval = None
    self._rotamer_id = None
    self._rama_eval = None
    self._original_model_format = None
    self._ss_manager = None
    self._site_symmetry_table = None
    self._clash_guard_msg = None
    self._sequence_validation = None
    # This is used to setup torsion restraints only. XXX CAN THIS BE DELETED? XXX
    self._ter_indices = None
    if(self._model_input is not None):
      self._ter_indices = self._model_input.ter_indices()
    # First attempt to set crystal symmetry
    if(self._model_input is not None):
      if(self._crystal_symmetry is None):
        inp_cs = self._model_input.crystal_symmetry()
        if(inp_cs and not inp_cs.is_empty() and not inp_cs.is_nonsense() and
           not inp_cs.is_incomplete()):
          self._crystal_symmetry = inp_cs
    # Keep track of the source of model
    if self._model_input is not None:
      s = str(type(model_input))
      if s.find("cif") > 0:
        self._original_model_format = "mmcif"
      elif s.find("pdb") > 0:
        self._original_model_format = "pdb"
    # Handle MTRIX. This will create MTRIX expanded pdb_hierarchy, if possible.
    self.mtrix_operators = None
    if(self._model_input is not None):
      self.mtrix_operators = self._model_input.process_MTRIX_records()
    self._mtrix_expanded = False
    if(expand_with_mtrix):
      self.expand_with_MTRIX_records()
    # Handle BIOMT. Keep track of BIOMT matrices (to allow to expand later)
    self.biomt_operators = None
    if(self._model_input is not None and process_biomt):
      try: # ugly work-around for limited support of BIOMT
        self.biomt_operators = self._model_input.process_BIOMT_records()
      except RuntimeError: pass
    self._biomt_expanded = False
    # If self._pdb_hierarchy is still not set by now, try to do it
    if(self._pdb_hierarchy is None):
      if self._model_input is not None:
        self._pdb_hierarchy = deepcopy(self._model_input).construct_hierarchy()

    # Move this away from constructor
    self._update_atom_selection_cache()
    self.get_hierarchy().atoms().reset_i_seq()
    ########### Allow access to methods from pdb_hierarchy directly ######
    self.set_up_methods_from_hierarchy() # Allow methods from hierarchy
    self.rsm = None

  @classmethod
  def from_sites_cart(cls,
      sites_cart,
      atom_name = None,
      atom_name_list = None,
      scatterer = None,
      scatterer_list = None,
      resname='GLY',
      resname_list = None,
      chain_id='A',
      b_iso=30.,
      b_iso_list=None,
      occ=1.,
      count=0,
      occ_list=None,
      resseq_list = None,
      crystal_symmetry=None):

    '''
     Convenience function to create a model from a list of cartesian coordinates
     Default is to use atom name CA, scatterer C, occ 1, b_iso 30, resname GLY,
       residue numbers starting with 1
     Can supply:
       atom_name and scatterer or atom_name_list and scatterer_list
       occ or occ_list
       b_iso or b_iso_list
       resname or resname_list
       resseq_list
    '''

    assert sites_cart is not None
    if atom_name is None and atom_name_list is None:
      atom_name = ' CA '
      scatterer = 'C'
      scatterer_list = None
    elif atom_name:
      if scatterer is None and scatterer_list is None:
        if atom_name.strip().upper()=='CA':
          scatterer = 'C'
        else:
         assert scatterer is not None # need scatterer if atom_name is not CA
    elif atom_name_list:
      assert scatterer_list is not None

    hierarchy = iotbx.pdb.hierarchy.root()
    m = iotbx.pdb.hierarchy.model()
    c = iotbx.pdb.hierarchy.chain()
    c.id=chain_id
    hierarchy.append_model(m)
    m.append_chain(c)
    if not b_iso_list:
      b_iso_list=sites_cart.size()*[b_iso]
    if not occ_list:
      occ_list=sites_cart.size()*[occ]
    if not atom_name_list:
      atom_name_list = sites_cart.size()*[atom_name]
    if not resname_list:
      resname_list = sites_cart.size()*[resname]
    if not scatterer_list:
      scatterer_list = sites_cart.size()*[scatterer]

    assert len(occ_list) == len(b_iso_list) == sites_cart.size()
    if not resseq_list:
       resseq_list = []
       for i in range(1,sites_cart.size()+1):
         resseq_list.append(iotbx.pdb.resseq_encode(i))

    last_resseq=None
    for sc, b_iso, occ, name, resseq, scatterer, resname in zip(
        sites_cart,b_iso_list,occ_list,atom_name_list, resseq_list,
        scatterer_list, resname_list):
      count+=1
      if last_resseq is None or resseq != last_resseq:
        rg=iotbx.pdb.hierarchy.residue_group()
        c.append_residue_group(rg)
      ag=iotbx.pdb.hierarchy.atom_group()
      rg.append_atom_group(ag)
      a=iotbx.pdb.hierarchy.atom()
      ag.append_atom(a)
      rg.resseq = resseq
      ag.resname=resname
      a.set_b(b_iso)
      a.set_element(scatterer)
      a.set_occ(occ)
      a.set_name(name)
      a.set_xyz(sc)
      a.set_serial(count)
      last_resseq = resseq

    return cls(model_input = None, pdb_hierarchy=hierarchy,
       crystal_symmetry=crystal_symmetry)

  @staticmethod
  def get_default_pdb_interpretation_scope():
    """
    Get parsed parameters (libtbx.phil.scope). Use this function to
    avoid importing pdb_interpretation phil strings and think about how to
    parse it. Does not need the instance of class (staticmethod).
    Then modify what needed to be modified and init this class normally.
    """
    from mmtbx.geometry_restraints.external import external_energy_params_str
    return iotbx.phil.parse(
          input_string = grand_master_phil_str +\
                         reference_model_str +\
                         external_energy_params_str,
          process_includes=True)

  @staticmethod
  def get_default_pdb_interpretation_params():
    """
    Get the default extract object (libtbx.phil.scope_extract)
    """
    return manager.get_default_pdb_interpretation_scope().extract()

  def unset_processed_pdb_file(self):
    self._processed_pdb_file = None

  def get_header_r_free_flags_md5_hexdigest(self):
    """
    XXX Limited to PDB format XXX
    """
    result = []
    if(self.get_model_input() is None): return result
    for line in self.get_model_input().remark_section():
      if (line.startswith("REMARK r_free_flags.md5.hexdigest ")):
        result.append(line.rstrip())
    return result

  def get_source_filename(self, full_path=True):
    '''
    If the object is constructed from a file, this function returns the
    filename. Otherwise, None is returned.

    Note that this may fail if the model is created from a file with a
    relative path and then the current working directory is changed. This
    is because os.path.abspath will join the current working directory
    with the filename. In this case, create the model with the full path.

    Parameters
    ----------
      full_path: bool
        If True, the full path of the filename is returned

    Returns
    -------
      filename: str or None
    '''
    filename = ''
    if self._model_input is not None:
      filename = self._model_input.source_info()
      if filename and filename.startswith('file'):
        filename = filename.split()[-1]
      if filename and full_path:
        filename = os.path.abspath(filename)
    if not filename:
      filename = None
    return filename

  def distances_symmetric(self, other):
    """
    Min distances between matching atoms accounting for pseudo-symmetric
    residues. Slow.
    """
    assert self.size() == other.size()
    atoms_1 = self.get_hierarchy().atoms()
    atoms_2 = other.get_hierarchy().atoms()
    result = flex.double()
    for i, ai in enumerate(atoms_1):
      dbest = 1.e9
      for j, aj in enumerate(atoms_2):
        d = ai.distance(aj)
        if d<dbest:
          dbest=d
      result.append(dbest)
    return result

  def get_scattering_table(self):
    return self.get_xray_structure().get_scattering_table()

  def get_scattering_table_d_min(self):
    """d_min the current scattering table was set up with, None if unknown.

    Needed whenever a scattering table is restored after xray_structure has
    been rebuilt: "n_gaussian" with d_min of None, 1 or 3 are all different.
    """
    if(self.scattering_dict_info is None): return None
    return self.scattering_dict_info.d_min

  def get_xray_structure(self, force=False):
    if force: self._xray_structure = None
    if(self._xray_structure is None):
      cs = self.crystal_symmetry()
      if cs is None or cs.unit_cell() is None or cs.space_group() is None:
        return None
      self._xray_structure = self.get_hierarchy().extract_xray_structure(
        crystal_symmetry = cs)
    return self._xray_structure

  def set_sites_cart(self, sites_cart, selection=None):
    if(sites_cart is None): return
    assert isinstance(sites_cart, flex.vec3_double)
    if(selection is not None):
      sites_cart_ = self.get_hierarchy().atoms().extract_xyz()
      sites_cart_ = sites_cart_.set_selected(selection, sites_cart)
    else:
      sites_cart_ = sites_cart
    self.get_hierarchy().atoms().set_xyz(sites_cart_)
    if(self._xray_structure is not None):
      self._xray_structure.set_sites_cart(sites_cart_)

  def set_b_iso(self, values, selection=None, keep_aniso=False):
    if(values is None): return
    if(selection is not None):
      b_iso = self.get_hierarchy().atoms().extract_b()
      b_iso = b_iso.set_selected(selection, values)
    else:
      b_iso = values
    if(self._xray_structure is not None):
      self.get_xray_structure().set_b_iso(values = b_iso, selection=selection)
      if keep_aniso is False:
       u_iso = self.get_xray_structure().scatterers().extract_u_iso()
       b_iso = u_iso * adptbx.u_as_b(1)
       b_iso = b_iso.set_selected(~self.get_xray_structure().use_u_iso(), -1)
    self.get_hierarchy().atoms().set_b(b_iso)

  def convert_to_isotropic(self, selection=None):
    if(selection is not None and isinstance(selection, flex.bool)):
      selection = selection.iselection()
    if(self._xray_structure is not None):
      self._xray_structure.convert_to_isotropic(selection = selection)
    atoms = self.get_hierarchy().atoms()
    if(selection is None):
      selection = flex.bool(atoms.size(), True).iselection()
    for i in selection:
      a = atoms[i]
      u_cart = a.uij
      if(u_cart != (-1,-1,-1,-1,-1,-1)):
        a.set_uij((-1,-1,-1,-1,-1,-1))
        a.set_b( adptbx.u_as_b(adptbx.u_cart_as_u_iso(u_cart)) )

  def set_occupancies(self, values, selection=None):
    if(values is None): return
    if(selection is not None):
      occ = self.get_hierarchy().atoms().extract_occ()
      occ = occ.set_selected(selection, values)
    else:
      occ = values
    if(self._xray_structure is not None):
      self.get_xray_structure().set_occupancies(value = occ)
    self.get_hierarchy().atoms().set_occ(occ)

  def get_b_iso(self):
    return self.get_hierarchy().atoms().extract_b()

  def get_occ(self):
    return self.get_hierarchy().atoms().extract_occ()

  def get_sites_cart(self):
    return self.get_hierarchy().atoms().extract_xyz()

  def get_sites_frac(self):
    return self.get_xray_structure().sites_frac()

  def get_atoms(self):
    return self.get_hierarchy().atoms()

  def processed(self):
    return self._processed

  def set_log(self, log):
    self.log = log

  def set_model_number(self, model_number):
    self._model_number = model_number

  def model_number(self):
    return self._model_number

  def set_info(self, info):
    self._info = info

  def info(self):
    return self._info

  def add_remark(self, text):
    self.info().remarks = \
       self.info().get('remarks',[]) + [text]

  def remarks(self, as_string = False):
    if as_string:
      return ", ".join(self.info().get('remarks',[]))
    else: # usual
      return self.info().get('remarks',[])

  def __getstate__(self):
    ''' The _ss_manager is not pickleable. Remove it before pickling
      It may be present by itself or as an attribute of _processed_pdb_file
      Also restraints_manager is not pickleable
      This method removes _ss_manager and restraints_manager
      Also removes log

      Also remove all methods attached from pdb_hierarchy or other
      locations and specified in self.attached_methods

      Temporarily add crystal_symmetry for the copy if not present or not valid
    '''

    # Get a copy.  Need to have valid crystal symmetry to do this

    cs = self._crystal_symmetry # save original crystal symmetry
    xrs = self._xray_structure # and xrs
    self._xray_structure = None

    self.add_crystal_symmetry_if_necessary() # so that we can copy
    # Avoid changing the model itself. Not deep_copy(): each of the
    # interpreted residues it keeps would pickle the whole hierarchy.
    self_dc = self.select(selection = flex.bool(self.size(), True))

    self._crystal_symmetry = cs  # Restore original crystal symmetry
    self._xray_structure = xrs  # Restore original xrs

    self_dc._crystal_symmetry = cs # Also restore in copy

    # Now work with the copy only

    self_dc._ss_manager = None
    self_dc.unset_restraints_manager()
    self_dc.log = None
    if hasattr(self, 'attached_methods'):
      for x in self.attached_methods:
        delattr(self_dc, x)
      delattr(self_dc, 'attached_methods')

    state = self_dc.__dict__
    return state

  def __setstate__(self, state):
    if sys.version_info.major >= 3:
      from libtbx.easy_pickle import fix_py2_pickle
      state = fix_py2_pickle(state)
    self.__dict__.update(state)

    # Restore methods from pdb hierarchy
    if self._pdb_hierarchy:
      self.set_up_methods_from_hierarchy() # Allow methods from hierarchy

    # __getstate__ drops _xray_structure, so it gets rebuilt from the hierarchy
    # without a scattering table and silently falls back to the default one.
    # scattering_dict_info survives pickling, so use it to put the table back.
    self._restore_scattering_dictionaries()

  def _restore_scattering_dictionaries(self):
    """Re-apply the scattering table remembered by scattering_dict_info.

    For use after _xray_structure has been dropped and rebuilt: the rebuilt one
    carries no table, and without this the model would quietly compute
    structure factors from a different table than it was set up with. Restores
    d_min too, since "n_gaussian" means a different table for a different d_min.
    """
    sdi = self.scattering_dict_info
    if(sdi is None): return
    # no (complete) crystal symmetry means no xray_structure to set a table on
    if(self.get_xray_structure() is None): return
    self.setup_scattering_dictionaries(
      scattering_table           = sdi.scattering_table,
      d_min                      = sdi.d_min,
      set_inelastic_form_factors = sdi.set_inelastic_form_factors,
      iff_wavelength             = sdi.iff_wavelength)

  def __repr__(self):
    """
      Summarize the model_manager
    """
    h = self.get_hierarchy()
    if h:
      counts = h.overall_counts()
      nres = counts.n_residues
      nchains = counts.n_chains
      from mmtbx.secondary_structure.find_ss_from_ca import \
          get_first_chain_id_and_resno, get_last_chain_id_and_resno
      first_residue_text = get_first_chain_id_and_resno(h)
      last_residue_text = get_last_chain_id_and_resno(h)
    else:
      nres = 0
      nchains = 0
      first_residue_text = ""
      last_residue_text = ""
    if self.shift_cart():
      sc = tuple(self.shift_cart())
    else:
      sc = (0, 0, 0)

    return "Model manager "+\
      ("%s" %(self.model_number()) if self.model_number() is not None else "") + \
      "\nSymmetry: %s Chains: %s Residues: %s (%s - %s)\nWorking coordinate shift %s)" %(
      str(self.unit_cell_crystal_symmetry()).replace("\n"," "),
      str(nchains),
      str(nres),
      str(first_residue_text),
      str(last_residue_text),
      str(sc))

  def set_stop_for_unknowns(self, value):
    self._stop_for_unknowns=value

  def get_stop_for_unknowns(self):
    return self._stop_for_unknowns

  #def set_nonbonded_weight(self, value):
  #  params = self.get_current_pdb_interpretation_params()
  #  if(params.pdb_interpretation.nonbonded_weight == value): return
  #  params.pdb_interpretation.nonbonded_weight = value
  #  self.set_pdb_interpretation_params(params = params)

  def check_consistency(self, stop_on_errors = True, print_errors = True,
        absolute_angle_tolerance = None,
        absolute_length_tolerance = None,
        shift_tol = None):
    """
    Primarilly for debugging
    """
    s1 = self.get_hierarchy().atoms().extract_xyz()
    s2 = self.get_xray_structure().sites_cart()
    d = flex.sqrt((s1 - s2).dot())
    assert d<1.e-4

  def set_ramachandran_plot_restraints(self, rama_params):
    """ rama_params - mmtbx.geometry_restraints.ramachandran.master_phil->
        ramachandran_plot_restraints"""
    self.unset_ramachandran_plot_restraints()
    grm = self.get_restraints_manager().geometry
    ramachandran_restraints_manager = ramachandran.ramachandran_manager(
      pdb_hierarchy  = self.get_hierarchy(),
      params         = rama_params,
      log            = self.log)
    grm.set_ramachandran_restraints(manager = ramachandran_restraints_manager)
    ref_mgr = getattr(grm, 'reference_dihedral_manager', None)
    if ref_mgr is not None:
      rt_params = getattr(ref_mgr.params, 'ramachandran_targets', None)
      if rt_params is not None and rt_params.enabled:
        ref_mgr.apply_ramachandran_targets(ramachandran_restraints_manager)

  def unset_ramachandran_plot_restraints(self):
    if self.get_restraints_manager() is not None:
      grm = self.get_restraints_manager().geometry
      grm.remove_ramachandran_in_place()

  def crystal_symmetry(self):
    cs = self._crystal_symmetry
    if(cs is None or cs.is_empty() or cs.is_nonsense()):
      return None
    return cs

  def get_restraint_objects(self):
    return self._restraint_objects

  def set_restraint_objects(self, restraint_objects):
    self._restraint_objects = restraint_objects
    self.unset_restraints_manager()

  def get_monomer_parameters(self):
    return self._monomer_parameters

  def get_ss_annotation(self, log=null_out()):
    return self._ss_annotation

  def set_ss_annotation(self, ann):
    self._ss_annotation = ann

  def add_crystal_symmetry_if_necessary(self, crystal_symmetry = None,
     box_cushion = 3,
     force = False):
    '''
      If this model does not have crystal_symmetry set, create a dummy
      crystal_symmetry that goes around the model.  Do not shift position.
      If force is True, make new crystal symmetry even if already present.
    '''
    if (not force) and \
       self.crystal_symmetry() and self.crystal_symmetry().unit_cell() and \
        self.crystal_symmetry().space_group() :
      return  # nothing to do

    sites_cart=self.get_sites_cart()
    if not crystal_symmetry:
      a,b,c = matrix.col(sites_cart.max()) - matrix.col(sites_cart.min()) + \
        2 * matrix.col((box_cushion,box_cushion,box_cushion))
      crystal_symmetry=crystal.symmetry((a,b,c, 90,90,90),1)
    self.set_crystal_symmetry(crystal_symmetry)

  def set_unit_cell_crystal_symmetry_and_shift_cart(self,
       unit_cell_crystal_symmetry=None,
       shift_cart=None):
    '''
      Set up record of shift_cart (shift since unit_cell location) and
      unit_cell_crystal_symmetry

      Normally used to set up info with zero shift_cart and
      unit_cell_crystal_symmetry equal to crystal_symmetry
    '''
    assert self.shift_cart() is None
    if not shift_cart:
      shift_cart = (0,0,0)
      if not unit_cell_crystal_symmetry:
        unit_cell_crystal_symmetry = self.crystal_symmetry()

    self._shift_cart = shift_cart
    self._unit_cell_crystal_symmetry=unit_cell_crystal_symmetry

  def shift_model_and_set_crystal_symmetry(self,
       shift_cart = None,     # shift to apply
       crystal_symmetry = None, # optional new crystal symmetry
       unit_cell_crystal_symmetry = None, # optional new
             #unit_cell_crystal_symmetry
       undo_shift_cart = None,
       ):

    '''
      Method to apply a coordinate shift to a model object and keep track of
      it self._shift_cart

      NOTE: Normally use this method along with shift_model_back() to
      shift the coordinates of the model

      Sets the new crystal_symmetry
      Optionally sets unit_cell_crystal_symmetry

      Takes into account any previous shifts by looking at existing
      shift_cart and unit_cell_crystal_symmetry

      If undo_shift_cart, the shift applied cancels existing shift_cart
    '''
    # checks
    assert (undo_shift_cart, shift_cart).count(None) == 1
    assert (shift_cart is None) or len(list(shift_cart)) == 3
    assert (crystal_symmetry is None) or isinstance(
      crystal_symmetry,  crystal.symmetry)

    assert unit_cell_crystal_symmetry is None or isinstance(
      unit_cell_crystal_symmetry,  crystal.symmetry)

    # Get shift info  that knows about unit_cell_crystal_symmetry
    #   and any prevous shift_cart

    if undo_shift_cart:
      assert self.shift_cart() is not None
      shift_cart = tuple([-x for x in self.shift_cart()])

    if unit_cell_crystal_symmetry is None:
      unit_cell_crystal_symmetry = self.unit_cell_crystal_symmetry()
      if not unit_cell_crystal_symmetry:
        unit_cell_crystal_symmetry = self.crystal_symmetry()

    # Get the new crystal symmetry to apply
    if not crystal_symmetry:
      crystal_symmetry = self.crystal_symmetry()

    if self._shift_cart is not None:
       original_shift_cart = self._shift_cart
    else:
       original_shift_cart = (0, 0, 0)


    # Get the total shift since original
    total_shift=[sm_sc+sc for sm_sc,sc in zip(original_shift_cart,shift_cart)]

    # New coordinates after applying shift_cart
    sites_cart_new = self.get_sites_cart() + shift_cart

    #Set symmetry and sites_cart

    self.set_crystal_symmetry_and_sites_cart(crystal_symmetry, sites_cart_new)

    # Set up new shift info with updated shift_cart,

    # NOTE: sm.shift_cart is now the total shift since original position of this
    #   model, it is not the shift in this step alone. It is the shift which
    #   reversed will put the model back where it belongs

    self._shift_cart = tuple(total_shift)
    self._unit_cell_crystal_symmetry =  unit_cell_crystal_symmetry

  def shift_model_back(self):
    '''
      Shift the model back to its original position and restore original
      crystal_symmetry.

      Normally use this method to shift coordinates back to original position
      if needed (in most cases this is not necessary because the model
      is automatically shifted back when it is written out).

      Requires that shifts have been set up
    '''
    assert self.shift_cart() is not None
    shift_cart_to_apply=tuple([-x for x in self.shift_cart()])  # Shift to apply

    self.shift_model_and_set_crystal_symmetry(
     shift_cart = shift_cart_to_apply,
     crystal_symmetry = self._unit_cell_crystal_symmetry)

  def set_symmetry_and_shift_to_match_other(self, other):
    ''' Transfer all symmetry and shift_cart from other to this model.
        Does not change coordinates.

        NOTE: You might use this method if you superimpose this model on
        other and want this model to take on the symmetry and
        shift_cart of other.
    '''
    self.set_shift_cart((0,0,0)) # Required to set crystal_symmetry
    self.set_crystal_symmetry(crystal_symmetry = other.crystal_symmetry())
    self.set_unit_cell_crystal_symmetry(
        crystal_symmetry = other.unit_cell_crystal_symmetry())
    self.set_shift_cart(other.shift_cart())

  def set_unit_cell_crystal_symmetry(self, crystal_symmetry):
    '''
      Set the unit_cell_crystal_symmetry (original crystal symmetry)

      Only used to reset original crystal symmetry of model
      Requires that there is no shift_cart for this model
    '''
    assert crystal_symmetry is not None

    if self._shift_cart is None:
      self._shift_cart = (0, 0, 0)
    else:
      assert tuple(self._shift_cart) == (0 ,0 ,0) # consider map_model_manager.shift_any_model_to_match

    self._unit_cell_crystal_symmetry = crystal_symmetry

  def set_crystal_symmetry(self, crystal_symmetry,
     unit_cell_crystal_symmetry = None):
    '''
      Set the crystal_symmetry, keeping sites_cart the same.

      Optionally set unit_cell_crystal_symmetry as well.
      Setting unit_cell_crystal_symmetry requires that shift_cart is None.

      Uses:
       1. You can set crystal_symmetry (the working symmetry) for the
       model, keeping unit_cell_crystal_symmetry (the original symmetry before
       any boxing) the same.  This is what is used in boxing a model and map.

       2. You can set both crystal_symmetry and unit_cell_crystal_symmetry.
       This is what you would use if you are creating a new model.

      NOTE 1: If you set crystal_symmetry but not unit_cell_crystal_symmetry,
      the current value of unit_cell_crystal_symmetry will remain. Be sure
      that is what you intend.

      NOTE 2: When a model is written out, the symmetry written is normally
      the unit_cell_crystal_symmetry, so be sure this is set appropriately.

      NOTE 3: If your goal is to shift the coordinates of a model, normally
      instead use shift_model_and_set_crystal_symmetry(shift_cart=shift_cart)
      along with shift_model_back().

      NOTE 4: If this model is part of a map_model_manager, normally
      use that manager to make changes in symmetry, because otherwise your
      maps and this model will be out of sync.

      Uses set_crystal_symmetry_and_sites_cart because sites_cart have to
      be replaced in either case.
    '''
    self.set_crystal_symmetry_and_sites_cart(crystal_symmetry,None)
    if unit_cell_crystal_symmetry:
      self.set_unit_cell_crystal_symmetry(unit_cell_crystal_symmetry)

  def set_crystal_symmetry_and_sites_cart(self, crystal_symmetry, sites_cart):

    '''
      Set the crystal symmetry and then replace sites_cart with supplied sites

      NOTE: Normally instead use
        shift_model_and_set_crystal_symmetry(shift_cart=shift_cart) and
      shift_model_back() to shift the coordinates of the model.

      If there is no xray_structure and no sites_cart are supplied this
      sets self._crystal_symmetry and updates. This is used to set
      crystal_symmetry in a model that has coordinates but no crystal_symmetry

      If existing xray_structure and xray_structure.crystal_symmetry is similar
       to supplied crystal_symmetry, just replace sites_cart and update

      If existing xray_structure and supplied crystal_symmetry is new, make a
      new xray_structure and put in the supplied sites_cart and update. If no
      sites_cart, use existing.

    '''

    assert crystal_symmetry is not None  # must supply crystal_symmetry

    # Check for missing _crystal_symmetry
    if(self._crystal_symmetry is None \
         or self._crystal_symmetry.unit_cell() is None):
      # Set self._crystal_symmetry.
      assert self._xray_structure is None  # not present if no crystal_symmetry
      self._crystal_symmetry = crystal_symmetry

    # Useable crystal symmetry and same as input
    if self.crystal_symmetry() and self.crystal_symmetry().is_similar_symmetry(
      crystal_symmetry) and (self.crystal_symmetry().unit_cell().parameters() ==
         crystal_symmetry.unit_cell().parameters()):
      # Keep the xray_structure but change sites_cart if present and update
      xrs=self.get_xray_structure() # Make sure xrs is set up
      # Make sure xrs has same symmetry as self
      assert xrs.crystal_symmetry().is_similar_symmetry(self.crystal_symmetry())

      # make self._crystal_symmetry identical to xrs crystal_symmetry
      self._crystal_symmetry = xrs.crystal_symmetry()

      # set the sites_cart if supplied
      if sites_cart:
        self.set_sites_cart(sites_cart = sites_cart)
      self._update_has_hd()

    else:  # Make a new xray_structure with new symmetry and put in sites

      xrs=self.get_xray_structure() # Make sure xrs is set up

      # Save existing sites_cart and iso or aniso u_cart
      # Note that u_iso and u_cart are separate entities
      uc = self._xray_structure.crystal_symmetry().unit_cell()
      existing_u_cart = self._xray_structure.scatterers().extract_u_cart(uc)
      existing_u_iso= self._xray_structure.scatterers().extract_u_iso()

      if sites_cart is None:
        sites_cart = self._xray_structure.sites_cart()

      # Changing crystal_symmetry changes sites_frac but keeps sites_cart same
      # Also u_iso and u_cart are the same numbers

      # Reset _crystal_symmetry
      scattering_table = xrs.scattering_type_registry().last_table()
      scattering_table_d_min = self.get_scattering_table_d_min()
      scatterers = xrs.scatterers()
      sp = crystal.special_position_settings(crystal_symmetry)
      self._xray_structure = xray.structure(sp, scatterers) # new symmetry
      self._crystal_symmetry = \
        self._xray_structure.crystal_symmetry() # make it identical

      # Set sites_cart u_cart, u_iso in xray_structure
      new_uc = self._xray_structure.crystal_symmetry().unit_cell()
      self._xray_structure.set_sites_cart(sites_cart = sites_cart)
      self._xray_structure.set_u_iso(values = existing_u_iso)
      self._xray_structure.set_u_cart(existing_u_cart)

      # Transfer xray_structure info to hierarchy if present
      if self.get_hierarchy():
        self.get_hierarchy().adopt_xray_structure(self._xray_structure)

      # Set up scattering table if there was one before
      if scattering_table:
        self.setup_scattering_dictionaries(
          scattering_table = scattering_table,
          d_min            = scattering_table_d_min)
      #
      if(self.get_restraints_manager() is not None):
        self.get_restraints_manager().geometry.replace_site_symmetry(
          new_site_symmetry_table   = self._xray_structure.site_symmetry_table(),
          special_position_settings = self._xray_structure.special_position_settings(),
          sites_cart                = self._xray_structure.sites_cart())
        # Not sure if this is needed.
        self.get_restraints_manager().geometry.crystal_symmetry=crystal_symmetry
        self.restraints_manager.crystal_symmetry=crystal_symmetry
        # This updates some of internals
        self.get_restraints_manager().geometry.pair_proxies(
          sites_cart = self.get_sites_cart())

  def unit_cell_crystal_symmetry(self):
    if self._unit_cell_crystal_symmetry is not None:
      return self._unit_cell_crystal_symmetry
    else:
      return None

  def shifted(self, eps=1.e-3):
    ''' Return True if this model has been shifted from its original
     location (e.g., by boxing a map and this model).
    '''

    r = self.shift_cart()
    if(r is None): return False
    if(flex.max(flex.abs(flex.double(r)))<=eps): return False
    return True

  def shift_cart(self):
    '''
      Return the value of the shift_cart, if available.
    '''
    if self._shift_cart:
      return self._shift_cart
    else:
      return None

  def set_shift_cart(self,shift_cart):
    '''
      Change the value of the recorded coordinate shift applied to a model
      without changing anything about the model.  This effectively changes
        the output shift that is going to be applied to this model when it is
             written out.

      Also for backwards compatibility make sure
      self._unit_cell_crystal_symmetry is set if self._crystal_symmetry is set

      NOTE: Normally instead use
        shift_model_and_set_crystal_symmetry(shift_cart=shift_cart) and
      shift_model_back() to shift the coordinates of the model.

    '''
    self._shift_cart = shift_cart
    if not self._unit_cell_crystal_symmetry: # set  _unit_cell_crystal_symmetry
      self._unit_cell_crystal_symmetry = self.crystal_symmetry()

  def _shift_back(self, pdb_hierarchy):
    assert pdb_hierarchy is not None
    sites_cart = pdb_hierarchy.atoms().extract_xyz()
    shift_back = [-self._shift_cart[0], -self._shift_cart[1],
        -self._shift_cart[2]]
    sites_cart_shifted = sites_cart+\
      flex.vec3_double(sites_cart.size(), shift_back)
    pdb_hierarchy.atoms().set_xyz(sites_cart_shifted)

  def set_refinement_flags(self, flags):
    self.refinement_flags = flags

  def get_refinement_flags(self):
    return self.refinement_flags

  def get_number_of_atoms(self):
    return self.get_hierarchy().atoms_size()

  def size(self):
    return self.get_number_of_atoms()

  def get_atom_selection_cache(self):
    if self._atom_selection_cache is None:
      self._update_atom_selection_cache()
    return self._atom_selection_cache

  def get_number_of_models(self):
    return len(self.get_hierarchy().models())

  def get_site_symmetry_table(self):
    return self._site_symmetry_table

  def altlocs_present(self):
    return self.get_hierarchy().altlocs_present()

  def altlocs_present_only_hd(self):
    """ True when model has H/D exchangeable sites and does not have
    other alternative conformations. False otherwise.
    """
    noh_selection = self.selection("not (element H or element D)")
    hierarchy_no_hd = self.get_hierarchy().select(noh_selection)
    altlocs = hierarchy_no_hd.altlocs_present()
    hd = self.get_hierarchy().exchangeable_hd_selections()
    if not altlocs and len(hd)>0: return True
    return False

  def aa_residues_with_bound_sidechains(self):
    """
    Return array of i_seqs of residue side chain atoms that are involved into
    cross-residue covalent linking. This can be use to mark side-chains involved
    into covalent bonds.
    XXX Using origin_id of proxies may be a more efficient way of doing this!
    """
    if(not self.restraints_manager_available()): return None
    rm = self.get_restraints_manager().geometry
    if(rm is None): return None
    get_class = iotbx.pdb.common_residue_names_get_class
    mainchain = ["C","N","O","CA","CB"]
    result = flex.size_t()
    atoms = self.get_hierarchy().atoms()
    bond_proxies_simple, asu = rm.get_all_bond_proxies(
      sites_cart = atoms.extract_xyz())
    for proxy in bond_proxies_simple:
      i,j = proxy.i_seqs
      assert i == atoms[i].i_seq
      assert j == atoms[j].i_seq
      resseq_i  = atoms[i].parent().parent().resseq
      resseq_j  = atoms[j].parent().parent().resseq
      resname_i = atoms[i].parent().resname
      resname_j = atoms[j].parent().resname
      i_aa = get_class(resname_i)=="common_amino_acid"
      j_aa = get_class(resname_j)=="common_amino_acid"
      if(resseq_i != resseq_j and
         (i_aa or j_aa) and
         not atoms[i].name.strip() in mainchain and
         not atoms[j].name.strip() in mainchain):
        if(i_aa): result.append(atoms[i].i_seq)
        if(j_aa): result.append(atoms[j].i_seq)
    return result

  def macromolecule_plus_hetatms_by_chain_selections(self, radius=3,
       max_radius=5):
    """
    Split model into a list of selections where each selection is a
    macromolecule chain plus nearest small molecules (water, ligands, etc).
    ********
    WARNING: This implementation is potentially runtime and memory inefficient.
    ********
    """
    sps = self.get_xray_structure().special_position_settings()
    h = self.get_hierarchy()
    asc = h.atom_selection_cache()
    het_sel = asc.selection("not (protein or nucleotide)")
    size = h.atoms_size()
    get_class = iotbx.pdb.common_residue_names_get_class
    pro_sel = ~het_sel
    atoms = h.atoms()
    sites_cart = atoms.extract_xyz()
    # list protein chain selections
    psels = []
    for c in h.chains():
      sel = flex.bool(size, c.atoms().extract_i_seq())
      sel = sel.set_selected(het_sel, False)
      if(sel.count(True)==0): continue
      psels.append(sel)
    #
    for rg in h.residue_groups():
      residue_b_selection = flex.bool(size, rg.atoms().extract_i_seq())
      around = 0
      radius_ = radius
      skip = False
      for i in rg.atoms().extract_i_seq():
        if(not het_sel[i]):
          skip = True
          break
      if(skip): continue
      while around<1:
        selection_around_residue = sps.pair_generator(
          sites_cart      = sites_cart,
          distance_cutoff = radius_
            ).neighbors_of(primary_selection = residue_b_selection).iselection()
        selection_around_residue = flex.bool(size, selection_around_residue)
        selection_around_residue = selection_around_residue.set_selected(
          het_sel, False)
        selection_around_residue_i = selection_around_residue.iselection()
        around = selection_around_residue_i.size()
        radius_ += 0.5
        if(radius_>=max_radius): break
      # find which protein chain this hetatm belongs to and add it
      if(around > 0):
        for psel in psels:
          if(psel[selection_around_residue_i[0]]):
            psel = psel.set_selected(residue_b_selection, True)
            break
      else: # sigle atom in space
        psels.append(residue_b_selection) # just add it as is (alone)
    # checksum
    overlap_sel = psels[0].as_int()
    cntr = 0
    for i, psel in enumerate(psels):
      cntr += psel.count(True)
      if(i!=0): overlap_sel = overlap_sel + psel.as_int()
    assert cntr == size, [cntr, size]
    assert overlap_sel.all_eq(1) # selections are non-overlapping!
    return psels

  def initialize_anomalous_scatterer_groups(
      self,
      find_automatically=True,
      groups_from_params=None):
    self.n_anomalous_total = 0
    result = []
    if find_automatically:
      result = anomalous_scatterer_groups.find_anomalous_scatterer_groups(
        pdb_atoms=self.get_hierarchy().atoms(),
        xray_structure=self.get_xray_structure(),
        group_same_element=False,
        out=self.log)
      for group in result:
        self.n_anomalous_total += group.iselection.size()
    else:
      if len(groups_from_params) != 0:
        sm = self._get_selection_manager()
        sel_cache = self.get_atom_selection_cache()
        for group in groups_from_params:
          if (group.f_prime is None): group.f_prime = 0
          if (group.f_double_prime is None): group.f_double_prime = 0
          iselection = sm.phil_atom_selection(
            cache         = sel_cache,
            scope_extract = group,
            attr          = "selection",
            raise_if_empty_selection = True).iselection()
          aag = xray.anomalous_scatterer_group(
            iselection       = iselection,
            f_prime          = group.f_prime,
            f_double_prime   = group.f_double_prime,
            refine           = group.refine,
            selection_string = group.selection)
          result.append(aag)
          self.n_anomalous_total += aag.iselection.size()
    self._anomalous_scatterer_groups = result
    for group in self._anomalous_scatterer_groups:
      group.copy_to_scatterers_in_place(scatterers=self._xray_structure.scatterers())
    return self._anomalous_scatterer_groups, self.n_anomalous_total

  def set_anomalous_scatterer_groups(self, groups):
    self._anomalous_scatterer_groups = groups
    new_n_anom_total = 0
    for g in self._anomalous_scatterer_groups:
      new_n_anom_total += g.iselection.size()
    self.n_anomalous_total = new_n_anom_total

  def get_anomalous_scatterer_groups(self):
    return self._anomalous_scatterer_groups

  def have_anomalous_scatterer_groups(self):
    return (self._anomalous_scatterer_groups is not None and
        len(self._anomalous_scatterer_groups) > 0)

  def update_anomalous_groups(self, out=sys.stdout):
    if self.have_anomalous_scatterer_groups():
      modified = False
      sel_cache = self.get_atom_selection_cache()
      for i_group, group in enumerate(self._anomalous_scatterer_groups):
        if (group.update_from_selection):
          isel = sel_cache.selection(group.selection_string).iselection()
          assert (len(isel) == len(group.iselection))
          if (not isel.all_eq(group.iselection)):
            print("Updating %d atom(s) in anomalous group %d" % \
              (len(isel), i_group+1), file=out)
            print("  selection string: %s" % group.selection_string, file=out)
            group.iselection = isel
            modified = True
      return modified

  def anomalous_scatterer_groups_as_pdb(self):
    out = StringIO()
    if self.have_anomalous_scatterer_groups():
      pr = "REMARK   3  "
      print(pr+"ANOMALOUS SCATTERER GROUPS DETAILS.", file=out)
      print(pr+" NUMBER OF ANOMALOUS SCATTERER GROUPS : %-6d"%\
        len(self._anomalous_scatterer_groups), file=out)
      counter = 0
      for group in self._anomalous_scatterer_groups:
        counter += 1
        print(pr+" ANOMALOUS SCATTERER GROUP : %-6d"%counter, file=out)
        lines = str_utils.line_breaker(group.selection_string, width=45)
        for i_line, line in enumerate(lines):
          if(i_line == 0):
            print(pr+"  SELECTION: %s"%line, file=out)
          else:
            print(pr+"           : %s"%line, file=out)
        print(pr+"  fp  : %-15.4f"%group.f_prime, file=out)
        print(pr+"  fdp : %-15.4f"%group.f_double_prime, file=out)
    return out.getvalue()

  def restraints_manager_available(self):
    return self.restraints_manager is not None

  def get_restraints_manager(self):
    return self.restraints_manager

  def set_non_unit_occupancy_implies_min_distance_sym_equiv_zero(self,value):
    if self._xray_structure is not None:
      self._xray_structure.set_non_unit_occupancy_implies_min_distance_sym_equiv_zero(value)
      self.set_xray_structure(self._xray_structure.customized_copy(
          non_unit_occupancy_implies_min_distance_sym_equiv_zero=value))

  def ncs_is_strict(self, eps_occ=1.e-2, eps_adp=1.e-2, eps_xyz=1.e-3):
    """
    Check sites, ADP and occupancy to obey NCS symmetry
    """
    result = group_args(occ = True, adp = True, xyz = True, size = True)
    result.stop_dynamic_attributes()
    ncs_groups = self.get_ncs_groups()
    if(ncs_groups is None or len(ncs_groups)==0):
      import iotbx.ncs
      params = iotbx.ncs.input.get_default_params()
      params.ncs_search.exclude_selection = None
      self.search_for_ncs(params = params.ncs_search)
      ncs_groups = self.get_ncs_groups()
    for i, g in enumerate(ncs_groups):
      m_master          = self.select(g.master_iselection)
      occ_master        = m_master.get_occ()
      b_master          = m_master.get_b_iso()
      master_sites_cart = m_master.get_sites_cart()
      for j, c in enumerate(g.copies):
        m_copy   = self.select(c.iselection)
        occ_copy = m_copy.get_occ()
        b_copy   = m_copy.get_b_iso()
        if(b_copy.size() != b_master.size()): result.size = False
        if(flex.max(flex.abs(occ_master-occ_copy))>eps_occ): result.occ = False
        if(flex.max(flex.abs(b_master-b_copy))>eps_adp): result.adp = False
        master_on_copy_sites_cart = c.r.elems * master_sites_cart + c.t
        d = flex.sqrt((master_on_copy_sites_cart-m_copy.get_sites_cart()).dot())
        if(flex.max(d)>eps_xyz):
          result.xyz = False
    return result

  def idealize_ncs_inplace(self):
    """
    Make NCS copies strictly obey the symmetry
    """
    from iotbx.pdb import hierarchy
    r = hierarchy.root()
    m = hierarchy.model()
    ncs_groups = self.get_ncs_groups()
    if(ncs_groups is None or len(ncs_groups)==0):
      import iotbx.ncs
      params = iotbx.ncs.input.get_default_params()
      params.ncs_search.exclude_selection = None
      self.search_for_ncs(params = params.ncs_search)
      ncs_groups = self.get_ncs_groups()
    working_hierarchy = self.get_hierarchy()
    all_ncs_selection = flex.size_t()
    for g in ncs_groups:
      all_ncs_selection.extend(g.master_iselection)
      for copy in g.copies:
        all_ncs_selection.extend(copy.iselection)
    assert all_ncs_selection.size() == self.size()
    for g in ncs_groups:
      master_hierarchy = working_hierarchy.select(g.master_iselection)
      master_sites_cart = master_hierarchy.atoms().extract_xyz()
      for model in master_hierarchy.models():
        r.append_model(model.detached_copy())
      for copy in g.copies:
        master_on_copy_sites_cart = copy.r.elems * master_sites_cart + copy.t
        master_hierarchy_dc = master_hierarchy.deep_copy()
        master_hierarchy_dc.atoms().set_xyz(master_on_copy_sites_cart)
        copy_hierarchy = working_hierarchy.select(copy.iselection)
        for mc, cc in zip(master_hierarchy_dc.chains(), copy_hierarchy.chains()):
          mc.id = cc.id
        for model in master_hierarchy_dc.models():
          r.append_model(model.detached_copy())
    m = hierarchy.model()
    for chain in r.chains():
      m.append_chain(chain.detached_copy())
    r = hierarchy.root()
    r.append_model(m)
    r.atoms().reset_i_seq()
    self.replace_model_hierarchy_with_other(other_hierarchy = r)

  def get_hd_selection(self):
    xrs = self.get_xray_structure()
    return xrs.hd_selection()

  def fully_deuterated(self):
    atom_types = self.get_xray_structure()._scattering_type_registry.\
       type_index_pairs_as_dict().keys()
    if("D" in atom_types and not "H" in atom_types): return True
    else: return False

  def get_ias_selection(self):
    if self.ias_manager is None:
      return None
    else:
      return self.ias_manager.get_ias_selection()

  def get_bonds_rmsd(self, include_angles=False, use_hydrogens=False):
    assert self.restraints_manager is not None
    if(use_hydrogens):
      rm = self.restraints_manager
      sc = self.get_sites_cart()
    else:
      hd_sel = self.get_xray_structure().hd_selection()
      rm = self.restraints_manager.select(~hd_sel)
      sc = self.get_sites_cart().select(~hd_sel)
    energies_sites = \
      rm.geometry.energies_sites(
        sites_cart        = sc,
        compute_gradients = False)
    if include_angles:
      return energies_sites.bond_deviations()[2],\
             energies_sites.angle_deviations()[2]
    else:
      return energies_sites.bond_deviations()[2]

  def apply_selection_string(self, selection_string):
    if not selection_string:
      return
    sel = self.selection(selection_string)
    return self.select(sel)

  def _get_selection_manager(self):
    assert self._all_monomer_mappings is not None, \
      "No interpreted residues: call process()."
    sp = crystal.special_position_settings(self.crystal_symmetry())
    return pdb_interpretation.selection_manager(
      all_monomer_mappings      = self._all_monomer_mappings,
      pdb_hierarchy             = self.get_hierarchy(),
      special_position_settings = sp,
      atom_selection_cache      = self._atom_selection_cache,
      monomer_mapping_i_seqs    = self._monomer_mapping_i_seqs)

  def selection(self, string, optional=True):
    if(self._all_monomer_mappings is None):
      return self.get_atom_selection_cache().selection(string, optional=optional)
    else:
      sm = self._get_selection_manager()
      return sm.selection(
        string   = string,
        cache    = self.get_atom_selection_cache(),
        optional = optional)

  def iselection(self, string):
    result = self.selection(string)
    if result is None:
      return None
    return result.iselection()

  def sel_backbone(self):
    return self._get_selection_manager().sel_backbone_or_sidechain(True, False)

  def sel_sidechain(self):
    return self._get_selection_manager().sel_backbone_or_sidechain(False, True)

  def replace_model_hierarchy_with_other(self, other_model=None,
      other_hierarchy=None):
    ''' Replace hierarchy with one from another model '''
    assert [other_model, other_hierarchy].count(None) == 1
    model_ph = self.get_hierarchy() # working hierarchy
    if(other_model is not None):
      other_model_ph = other_model.get_hierarchy()
    else:
      other_model_ph = other_hierarchy
    for m in model_ph.models():
      model_ph.remove_model(m)
    for m in other_model_ph.models():
      model_ph.append_model(m.detached_copy())
    self.reset_after_changing_hierarchy()

  def atom_counts(self):
    c = collections.Counter()
    for a in self.get_hierarchy().atoms():
      c[a.element.strip()]+=1
    return c

  def reset_after_changing_hierarchy(self):
    '''  Regenerate xray_structure after changing hierarchy. The restraints
    and the interpreted residues are dropped: until process() is called
    again, the selection keywords protein, peptide and nucleotide are
    answered from residue names, backbone, sidechain, phosphate, ribose,
    rna, dna and nuc raise an atom selection error, and sel_backbone() and
    sel_sidechain() fail an assertion. processed() stays True. '''
    self.update_xrs()
    self._update_atom_selection_cache()
    self.get_hierarchy().atoms().reset_serial() # redo the numbering
    self.get_hierarchy().atoms().reset_i_seq() # redo the numbering
    self.unset_restraints_manager() # no longer applies
    self.unset_ncs_constraints_groups()
    self._all_monomer_mappings = None # no longer applies
    self._monomer_mapping_i_seqs = None
    self._missing_atoms_records = None # no longer applies
    self._missing_atoms_fingerprint = None
    self._missing_atoms_links_known = False

  def reset_after_relabelling_hierarchy(self):
    """
    Update the model after its hierarchy was relabelled in place.

    Relabelled: the names, numbers or altlocs of atoms, residues and
    chains changed, or their grouping into atom groups, residue groups and
    chains, with the atoms, their order and their sites as they were.
    Scatterer labels, the atom selection cache and the atom labels of the
    restraint scale factors are renewed; restraints, scale factors and
    everything else that indexes the atoms are kept. What names residues
    by their labels, such as the secondary-structure annotation, is left
    as it was. For a hierarchy whose atoms changed, see
    reset_after_changing_hierarchy.

    Raises
    ------
    AssertionError
      The hierarchy has another number of atoms than the X-ray structure
      has scatterers, or an atom more than 0.001 A from the site of its
      scatterer: atoms added, moved or reordered (checked where the model
      already has an X-ray structure; none is made).
    """
    atoms = self.get_hierarchy().atoms()
    xrs = self._xray_structure
    if xrs is not None:
      # what indexes the atoms holds only for the same atoms in the same
      # order
      assert atoms.size() == xrs.scatterers().size(), \
        f"{atoms.size()} atoms, {xrs.scatterers().size()} scatterers"
      assert atoms.extract_xyz().max_distance(xrs.sites_cart()) < 1.e-3, \
        "the atoms are not at the sites of the X-ray structure"
      self._sync_xrs_labels()
    self._update_atom_selection_cache()
    # scale factors follow their atoms by label (_drop_moved_atoms)
    if self.rsm is not None and self.rsm.atom_ids is not None:
      self.rsm.atom_ids = [a.id_str() for a in atoms]

  def adopt_xray_structure(self, xray_structure=None):
    if xray_structure is None:
      return
    self.get_hierarchy().adopt_xray_structure(xray_structure)
    self._xray_structure = xray_structure
    self._atom_selection_cache = None
    self.model_statistics_info = None

  def set_xray_structure(self, xray_structure):
    # XXX Delete as a method or make sure all TLS, NCS, refinement flags etc
    # XXX are still consistent!
    same_symmetry = True
    if(self._xray_structure is not None):
      same_symmetry = self._xray_structure.crystal_symmetry().is_similar_symmetry(
        xray_structure.crystal_symmetry())
    if(not same_symmetry):
      self.unset_restraints_manager()
      self.set_crystal_symmetry(
        crystal_symmetry = xray_structure.crystal_symmetry())
    self._xray_structure = xray_structure
    self.get_hierarchy().adopt_xray_structure(self._xray_structure)
    self._update_has_hd()

  def get_mon_lib_srv(self):
    if self._mon_lib_srv is None:
      self._mon_lib_srv = mmtbx.monomer_library.server.server()
    return self._mon_lib_srv

  def set_mon_lib_srv(self, mon_lib_srv):
    """
    Monomer library server for process() to use instead of creating one:
    reading the library takes time, many models can share one server.
    The restraint CIF objects of every model processed with it stay in it.
    """
    self._mon_lib_srv = mon_lib_srv

  def get_ener_lib(self):
    if self._ener_lib is None:
      self._ener_lib = mmtbx.monomer_library.server.ener_lib()
    return self._ener_lib

  def get_states_collector(self):
    return mmtbx.utils.states(
      xray_structure = self.get_xray_structure(),
      pdb_hierarchy  = self.get_hierarchy())

  def rotamer_outlier_selection(self):
    rm = self.get_rotamer_manager()
    result = flex.bool(self.size(), False)
    for model in self.get_hierarchy().models():
      for chain in model.chains():
        for residue_group in chain.residue_groups():
          for conformer in residue_group.conformers():
            for residue in conformer.residues():
               if(rm.evaluate_residue(residue)=="OUTLIER"):
                 sel = residue.atoms().extract_i_seq()
                 result = result.set_selected(sel, True)
    return result

  def get_rotamer_manager(self):
    if self._rotamer_eval is None:
      self._rotamer_eval = RotamerEval(mon_lib_srv=self.get_mon_lib_srv())
    return self._rotamer_eval

  def get_rotamer_id(self):
    if self._rotamer_id is None:
      self._rotamer_id = RotamerID()
    return self._rotamer_id

  def get_ramachandran_manager(self):
    if self._rama_eval is None:
      self._rama_eval = rama_eval()
    return self._rama_eval

  def update_xrs(self, hierarchy=None):
    """
    Updates xray structure using self._pdb_hierarchy for cases when it
    was modified outside. E.g. refinement, minimization, etc.
    """
    if hierarchy is not None:
      # !!! This could fail even for very similar hierarchies.
      # see example in
      # cctbx_project/mmtbx/secondary_structure/build/tst_1.py
      assert hierarchy.is_similar_hierarchy(other=self._pdb_hierarchy)
      self._pdb_hierarchy = hierarchy
    self._xray_structure = self._pdb_hierarchy.extract_xray_structure(
        crystal_symmetry=self.crystal_symmetry())

  def _figure_out_cs_to_output(self, do_not_shift_back, output_cs):
    """Decide what crystal_symmetry to output.

     This is non-trivial and a little confusing because the model may
     have a unit_cell_crystal_symmetry (the original crystal_symmetry before
     any boxing), and it may have a crystal_symmetry (the working
     crystal_symmetry for the model that matches the coordinates.)

     The basic rule is:  write out the unit_cell_crystal_symmetry.

     However, if output_cs False, return None.
     Also, if do_not_shift_back is True, return self.crystal_symmetry()

     In a special case (unit_cell_crystal_symmetry = None), the model has
     not had unit_cell_crystal_symmetry set, so write out crystal_symmetry
     instead. (Note: this used to be chosen by self._shift_cart == None)

    """

    if not output_cs:
      return None
    if do_not_shift_back:
      return self._crystal_symmetry
    else:
      if (self.unit_cell_crystal_symmetry() is not None):
        return self.unit_cell_crystal_symmetry()
      else:
        return self.crystal_symmetry()

  def _figure_out_hierarchy_to_output(self, do_not_shift_back):
    hierarchy_to_output = self.get_hierarchy()
    if hierarchy_to_output is not None:
      hierarchy_to_output = hierarchy_to_output.deep_copy()
    if (self._shift_cart is not None) and (not do_not_shift_back):
      self._shift_back(hierarchy_to_output)
    hierarchy_to_output.clear_label_asym_id_lookups()
    return hierarchy_to_output

  def can_be_output_as_pdb(self):
    return self.get_hierarchy().fits_in_pdb_format()

  def model_as_pdb(self,
      output_cs = True,
      atoms_reset_serial_first_value=None,
      do_not_shift_back = False):
    """
    move all the writing here later.
    """

    if do_not_shift_back and self._shift_cart is None:
      do_not_shift_back = False
    cs_to_output = self._figure_out_cs_to_output(
        do_not_shift_back=do_not_shift_back, output_cs=output_cs)

    result = StringIO()
    # outputting HELIX/SHEET records
    ss_records = ""
    ss_ann = self._get_ss_annotations_for_output()
    if ss_ann is not None:
      ss_records = ss_ann.as_pdb_str()
    if ss_records != "":
      if ss_records[-1] != "\n":
        ss_records += "\n"
      result.write(ss_records)

    #
    # Here should be NCS output somehow
    #
    if (self.link_records_in_pdb_format is not None
        and len(self.link_records_in_pdb_format)>0):
      result.write("%s\n" % self.link_records_in_pdb_format)

    hierarchy_to_output = self._figure_out_hierarchy_to_output(
        do_not_shift_back=do_not_shift_back)

    if hierarchy_to_output is not None:
      hierarchy_to_output.round_occupancies_in_place(2)
      result.write(hierarchy_to_output.as_pdb_string(
          crystal_symmetry=cs_to_output,
          atoms_reset_serial_first_value=atoms_reset_serial_first_value,
          append_end=True))
    return result.getvalue()

  def extract_restraints_as_cif_blocks(self, skip_residues=None):
    restraints = iotbx.cif.model.cif()
    mon_lib_srv = self.get_mon_lib_srv()
    ph = self.get_hierarchy()
    if skip_residues is None:
      skip_residues = list(one_letter_given_three_letter.keys()) + ['HOH']
    done = []
    chem_comps = []
    for ag in ph.atom_groups():
      if ag.resname in skip_residues: continue
      if ag.resname in done: continue
      done.append(ag.resname)
      ccid = mon_lib_srv.get_comp_comp_id_direct(ag.resname.strip())
      if ccid is None:
        # printing here is highly discouraged because it makes
        # log and screen output inconsistent in refinement programs.
        # Need to rethink this idea. Accept log for def model_as_mmcif()?
        # Is it really necessary to output this?
        # if ag.resname.strip() not in ['DA', 'DC', 'DG', 'DT']:
        #   print 'writing mmCIF without restraints for %s' % ag.resname
        continue
      chem_comps.append(ccid.chem_comp)
      restraints['comp_%s' % ag.resname.strip()] = ccid.cif_object
    chem_comp_loops = []
    for cc in chem_comps:
      chem_comp_loops.append(cc.as_cif_loop())
    for key, block in restraints.items():
      for loop in block.iterloops():
        if loop is None: continue
        if '_chem_comp_plane_atom.comp_id' in loop.keys():
          # plane atom - add plane
          plane_ids = []
          comp_id = loop.get('_chem_comp_plane_atom.comp_id')[0]
          for k, item in six.iteritems(loop):
            if k=='_chem_comp_plane_atom.plane_id':
              for plane_id in item:
                if plane_id not in plane_ids: plane_ids.append(plane_id)
          plane_loop = iotbx.cif.model.loop(header=[
            '_chem_comp_plane.comp_id',
            '_chem_comp_plane.id',
            ])
          for plane_id in plane_ids:
            plane_loop.add_row([comp_id, plane_id])
          block.add_loop(plane_loop)
        if '_chem_link_bond.link_id' in loop.keys():
          # link id
          comp_id = loop.get('_chem_link_bond.link_id')[0]
          link_loop = iotbx.cif.model.loop(header=[
            '_chem_link.id',
            ])
          link_loop.add_row([comp_id])
          block.add_loop(link_loop)
      for cc in chem_comp_loops:
        cc_id = cc.get('_chem_comp.id')[0]
        if key=='comp_%s' % cc_id:
          block.add_loop(cc)
          break
    return restraints

  def _get_ss_annotations_for_output(self):
    ss_ann = None
    if self._ss_manager is not None:
      ss_ann = self._ss_manager.actual_sec_str
    elif self.get_ss_annotation() is not None:
      ss_ann = self.get_ss_annotation()
    if ss_ann is not None:
      ss_ann.remove_empty_annotations(self.get_hierarchy())
    return ss_ann

  def can_be_unique_with_biomt(self):
    if not self.ncs_constraints_present():
      return False
    original_nrgl = self.get_ncs_groups()
    if len(original_nrgl) > 1:
      return False
    filtered_nrgl = original_nrgl.filter_ncs_restraints_group_list(
        self.get_hierarchy(), self.get_ncs_obj())
    if not (original_nrgl == filtered_nrgl):
      return False
    if not original_nrgl.check_for_max_rmsd(self.get_sites_cart(), 0.01, null_out()):
      return False
    return True

  def as_pdb_or_mmcif_string(self,
       target_format = None,
       segid_as_auth_segid = False,
       remark_section = None,
       **kw):
    '''
     Shortcut for pdb_or_mmcif_string_info with write_file=False, returning
       only the string representing this hierarchy. The string may be in
       PDB or mmCIF format, with target_format used if it is feasible.

     Method to allow shifting from general writing as pdb to
     writing as mmcif, with the change in two places (here and model.py)
     Use default of segid_as_auth_segid=False here (same as in
       as_mmcif_string())
     :param target_format: desired output format, pdb or mmcif
     :param segid_as_auth_segid: use the segid in hierarchy as the auth_segid
          in mmcif output
     :param remark_section: if supplied and format is pdb, add this text
     :param **kw:  any keywords suitable for as_pdb_string()
        and as_mmcif_string()
     :returns text string representing this hierarchy
    '''

    info = self.pdb_or_mmcif_string_info(
       target_format = target_format,
       segid_as_auth_segid = segid_as_auth_segid,
       remark_section = remark_section,
       write_file = False,
       **kw)
    return info.pdb_string

  def pdb_or_mmcif_string_info(self,
      target_filename = None,
      target_format = None,
      segid_as_auth_segid = False,
      write_file = False,
      data_manager = None,
      overwrite = True,
      remark_section = None,
      **kw):
    # Method to allow shifting from general writing as pdb
    # to writing as mmcif, with the change in two places (here and hierarchy.py)

    # NOTE: Normally use the data_manager to write any files and use
    #  tools in the hierarchy to manipulate any aspects of a hierarchy.

    #  If you need a pdb string, normally use as_pdb_or_mmcif_string
    #   instead of this general function
    #  Note default of segid_as_auth_segid = False, same as in
    #     as_mmcif_string()

    if target_format in ['None',None]:  # set the default format here
      target_format = 'pdb'
    assert target_format in ['pdb','mmcif']

    if target_format == 'pdb':
      if self.get_hierarchy().fits_in_pdb_format():
        pdb_str = self.model_as_pdb(**kw)
        is_mmcif = False
        if remark_section:
          pdb_str = "%s\n%s" %(remark_section, pdb_str)
      else:
        pdb_str = self.model_as_mmcif(
          segid_as_auth_segid = segid_as_auth_segid,**kw)
        is_mmcif = True
    else:
      pdb_str = self.model_as_mmcif(
          segid_as_auth_segid = segid_as_auth_segid,**kw)
      is_mmcif = True
    if target_filename:
      import os
      path,ext = os.path.splitext(target_filename)
      if is_mmcif:
        ext = ".cif"
      else:
        ext = ".pdb"
      target_filename = "%s%s" %(path,ext)
    if write_file and target_filename:
      if not data_manager:
        from iotbx.data_manager import DataManager
        data_manager = DataManager()
      target_filename = data_manager.write_model_file(pdb_str, target_filename,
        overwrite = overwrite)
    return group_args(group_args_type = 'pdb_string and filename',
      pdb_string = pdb_str,
      file_name = target_filename,
      is_mmcif = is_mmcif)

  def model_as_mmcif(self,
      cif_block_name = "default",
      output_cs = True,
      additional_blocks = None,
      align_columns = False,
      do_not_shift_back = False,
      try_unique_with_biomt = False,
      skip_restraints=False,
      segid_as_auth_segid = False,
      ):
    if try_unique_with_biomt:
      if not self.can_be_unique_with_biomt():
        return ""
      sel, cb = self.get_ncs_groups().unique_with_biomt(self.get_hierarchy())
      cutted_m = self.select(sel)
      cutted_m.get_hierarchy().atoms_reset_serial()
      ab = additional_blocks
      if additional_blocks is not None:
        ab.append(cb)
      else:
        ab = [cb]
      return cutted_m.model_as_mmcif(
          cif_block_name = cif_block_name,
          output_cs = output_cs,
          additional_blocks = ab,
          align_columns = align_columns,
          do_not_shift_back = do_not_shift_back,
          try_unique_with_biomt = False,
          segid_as_auth_segid = segid_as_auth_segid)
    out = StringIO()
    cif = iotbx.cif.model.cif()
    cif_block = None
    cs_to_output = self._figure_out_cs_to_output(
        do_not_shift_back=do_not_shift_back, output_cs=output_cs)
    if cs_to_output is not None:
      cif_block = cs_to_output.as_cif_block()

    hierarchy_to_output = self._figure_out_hierarchy_to_output(
        do_not_shift_back=do_not_shift_back)
    if hierarchy_to_output is not None:
      if cif_block is not None:
        hierarchy_to_output.round_occupancies_in_place(3)
        cif_block.update(hierarchy_to_output.as_cif_block(
          segid_as_auth_segid = segid_as_auth_segid))
      else:
        cif_block = hierarchy_to_output.as_cif_block(
          segid_as_auth_segid = segid_as_auth_segid)

    if self.restraints_manager_available():
      ias_selection = self.get_ias_selection()
      sites_cart = self.get_sites_cart()
      # using the output hierarchy because xyz not used in struct_conn loop
      atoms = hierarchy_to_output.atoms()
      if ias_selection and ias_selection.count(True) > 0:
        sites_cart = sites_cart.select(~ias_selection)
        atoms = atoms.select(~ias_selection)
      grm_geometry = self.get_restraints_manager().geometry
      grm_geometry.pair_proxies(sites_cart)
      struct_conn_loop = grm_geometry.get_struct_conn_mmcif(hierarchy_to_output)
      cif_block.add_loop(struct_conn_loop)
      self.get_model_statistics_info()
    # outputting HELIX/SHEET records
    ss_cif_loops = []
    ss_ann = self._get_ss_annotations_for_output()
    if ss_ann is not None:
      ss_cif_loops = ss_ann.as_cif_loops()
    for loop in ss_cif_loops:
      cif_block.add_loop(loop)

    # add sequence information
    if self._sequence_validation is not None:
      cif_block.update(self._sequence_validation.sequence_as_cif_block())

    if self.model_statistics_info is not None:
      cif_block.update(self.model_statistics_info.as_cif_block())
      # adding NCS information.
      # It is not clear why we dump cartesian NCS first, and if it is absent,
      # Torsion NCS next. What about NCS constraints?
      if self.ncs_constraints_present():
        cif_block.update(self.get_ncs_groups().as_cif_block(
            cif_block=cif_block,
            hierarchy=self.get_hierarchy(),
            scattering_type=self.model_statistics_info.get_pdbx_refine_id(),
            ncs_type="NCS constraints"))
      elif self.cartesian_NCS_present():
        cif_block.update(self.get_restraints_manager().cartesian_ncs_manager.\
            as_cif_block(
                cif_block=cif_block,
                hierarchy=self.get_hierarchy(),
                scattering_type=self.model_statistics_info.get_pdbx_refine_id()))
      elif self.torsion_NCS_present():
        cif_block.update(self.get_restraints_manager().geometry.ncs_dihedral_manager.\
            as_cif_block(
                cif_block=cif_block,
                hierarchy=self.get_hierarchy(),
                scattering_type=self.model_statistics_info.get_pdbx_refine_id()))

    if additional_blocks is not None:
      for ab in additional_blocks:
        cif_block.update(ab)
    cif_block.sort(key=category_sort_function)

    # CIF block names must be ASCII with no whitespace (CIF spec).
    cif_block_name = "_".join(
      str(cif_block_name).encode("ascii", "replace").decode("ascii").split())
    cif[cif_block_name] = cif_block


    if not skip_restraints and self.restraints_manager_available():
      restraints = self.extract_restraints_as_cif_blocks()
      cif.update(restraints)

    if self.restraints_manager_available():
      links = grm_geometry.get_cif_link_entries(self.get_mon_lib_srv())
      cif.update(links)
    cif.show(out=out, align_columns=align_columns)
    return out.getvalue()

  def restraints_as_geo(self,
      header = "# Geometry restraints\n",
      excessive_distance_limit = 1.5,
      force=False):
    """
    get geo file as string.
    force = True actually will try to build GRM. Not advised, because if
    it is not already build, most likely a program never needed it, so
    no reason to output.
    """
    result = StringIO()
    if force:
      self.process(make_restraints=True)
    self.restraints_manager.write_geo_file(
        hierarchy = self.get_hierarchy(),
        sites_cart=self.get_sites_cart(),
        site_labels=self.get_site_labels(),
        header=header,
        # Stuff for outputting ncs_groups
        excessive_distance_limit = excessive_distance_limit,
        xray_structure=self.get_xray_structure(),
        file_descriptor=result)
    return result.getvalue()

  def get_site_labels(self):
    return self.get_xray_structure().scatterers().extract_labels()

  def input_model_format_cif(self):
    return self._original_model_format == "mmcif"

  def input_model_format_pdb(self):
    return self._original_model_format == "pdb"

  def get_current_pdb_interpretation_params(self):
    if(self._pdb_interpretation_params is not None):
      return self._pdb_interpretation_params
    else:
      return self.get_default_pdb_interpretation_params()

  def process(
        self,
        pdb_interpretation_params = None,
        make_restraints           = False,
        grm_normalization         = True,
        plain_pairs_radius        = 5,
        run_clash_guard           = False):
    self._processed = True
    SAVE_scatering_table = None
    SAVE_scatering_table_d_min = None
    if self._xray_structure is not None:
      SAVE_scatering_table = self._xray_structure.get_scattering_table()
      SAVE_scatering_table_d_min = self.get_scattering_table_d_min()
    if(pdb_interpretation_params is not None):
      self.unset_restraints_manager()
    if(pdb_interpretation_params is None):
      pdb_interpretation_params = self.get_default_pdb_interpretation_params()
    self._pdb_interpretation_params = pdb_interpretation_params
    #
    if(not self._pdb_interpretation_params.pdb_interpretation.sort_atoms and
       self._pdb_hierarchy is not None):
      if self._model_input is not None:
        # otherwise it fails here: = processed_pdb_files_srv.process_pdb_files(
        self._xray_structure = None
        self._pdb_hierarchy = None
        assert not self._mtrix_expanded
    #
    if(self._pdb_interpretation_params.pdb_interpretation.sort_atoms and
       self._pdb_hierarchy is not None):
      self._xray_structure = None
      self._pdb_hierarchy.sort_atoms_in_place()
      self._pdb_hierarchy.atoms_reset_serial()
    pip = pdb_interpretation_params
    processed_pdb_files_srv = mmtbx.utils.process_pdb_file_srv(
      crystal_symmetry          = self.crystal_symmetry(),
      pdb_interpretation_params = pip.pdb_interpretation,
      stop_for_unknowns         = self._stop_for_unknowns,
      log                       = self.log,
      cif_objects               = self._restraint_objects,
      cif_parameters            = self._monomer_parameters, # mmtbx.utils.cif_params scope - should be refactored to remove
      mon_lib_srv               = self._mon_lib_srv,
      ener_lib                  = None,
      use_neutron_distances     = pip.pdb_interpretation.use_neutron_distances)
    if(self._processed_pdb_file is None):
      self._processed_pdb_file, _ = processed_pdb_files_srv.process_pdb_files(
        pdb_inp                = self._model_input,
        hierarchy              = self._pdb_hierarchy,
        allow_missing_symmetry = True)
    acp = self._processed_pdb_file.all_chain_proxies
    self._atom_selection_cache = acp.pdb_hierarchy.atom_selection_cache()
    self._pdb_hierarchy        = acp.pdb_hierarchy
    self._type_energies        = acp.type_energies
    self._type_h_bonds         = acp.type_h_bonds
    xray_structure_all = \
          self._processed_pdb_file.xray_structure(show_summary = False)
    # XXX ad hoc manipulation
    for sc in xray_structure_all.scatterers():
      lbl=sc.label.split()
      if("IAS" in lbl and sc.scattering_type=="?" and lbl[1].startswith("IS")):
        sc.scattering_type = lbl[1]
    #
    if(xray_structure_all is None):
      raise Sorry("Cannot extract xray_structure.")
    if(xray_structure_all.scatterers().size()==0):
      raise Sorry("Empty xray_structure.")
    self._all_monomer_mappings = acp.all_monomer_mappings
    self._monomer_mapping_i_seqs = acp.monomer_mapping_i_seqs
    self._site_symmetry_table = acp.site_symmetry_table()
    self._xray_structure = xray_structure_all

    self._crystal_symmetry = self._xray_structure.crystal_symmetry()
    self._mon_lib_srv = processed_pdb_files_srv.mon_lib_srv
    self._ener_lib    = processed_pdb_files_srv.ener_lib
    self._ncs_obj     = self._processed_pdb_file.ncs_obj
    self._update_has_hd()
    #
    scattering_type_registry = acp.scattering_type_registry
    if(scattering_type_registry.n_unknown_type_symbols() > 0):
      scattering_type_registry.report(
        pdb_atoms = self.get_hierarchy().atoms(),
        log = log,
        prefix = "",
        max_lines = None)
      raise Sorry("Unknown scattering type symbols.\n"
        "  Possible ways of resolving this error:\n"
        "    - Edit columns 77-78 in the PDB file to define"
          " the scattering type.\n"
        "    - Provide custom monomer definitions for the affected residues.")
    #
    if(make_restraints):
      # Scale factors of restraints (if any) are kept but not applied to the
      # new restraints, see _get_rsm(). Parts of the old restraints can be
      # re-used for the new ones, so the scale factors are taken off first.
      self.remove_restraints_scale()
      self._setup_restraints_manager(
        pdb_interpretation_params = pdb_interpretation_params,
        grm_normalization         = grm_normalization,
        plain_pairs_radius        = plain_pairs_radius,
        run_clash_guard           = run_clash_guard)
    #
    if self._processed_pdb_file:
      self._clash_guard_msg = self._processed_pdb_file.clash_guard(
        new_sites_cart = self.get_sites_cart())
      # Always recompute: hierarchy may have changed since last process().
      # None if not usable (NCS shortcut), then computed when needed.
      # Links are known only if restraints were made.
      link_bond_counts = None
      if(make_restraints and self.restraints_manager is not None):
        link_bond_counts = _link_bond_counts(
          geometry = self.restraints_manager.geometry,
          atoms    = self._pdb_hierarchy.atoms())
      self._missing_atoms_records = _missing_atoms_records(
        acp              = self._processed_pdb_file.all_chain_proxies,
        mon_lib_srv      = self.get_mon_lib_srv(),
        link_bond_counts = link_bond_counts)
      self._missing_atoms_fingerprint = None
      self._missing_atoms_links_known = link_bond_counts is not None
      if(self._missing_atoms_records is not None):
        self._missing_atoms_fingerprint = _hierarchy_fingerprint(
          self._pdb_hierarchy)
    # This must happen after process call.
    # Reason: contents of model and _model_input can get out of sync any time.
    self._model_input = None
    self.unset_processed_pdb_file()
    # Order of calling this matters!
    self.link_records_in_pdb_format = link_record_output(acp)
    # Ensure we did not loose scattering_table (and the d_min it was set up
    # with: "n_gaussian" means a different table for a different d_min)
    if SAVE_scatering_table is not None:
      self.setup_scattering_dictionaries(
        scattering_table = SAVE_scatering_table,
        d_min            = SAVE_scatering_table_d_min)

  def _get_missing_atoms_records(self, need_links=False):
    """
    Missing atoms records (see _missing_atoms_records()) for current
    hierarchy. Records obtained at process() are used if hierarchy did not
    change since (checked by fingerprint), otherwise current hierarchy is
    processed (model itself is not changed) and records are stored for later
    calls. If need_links, records must account for links: this requires
    restraints, which are made for a copy of the model if necessary.
    """
    fingerprint = _hierarchy_fingerprint(self.get_hierarchy())
    if(self._missing_atoms_records is None or
       self._missing_atoms_fingerprint != fingerprint or
       (need_links and not self._missing_atoms_links_known)):
      pip = self._pdb_interpretation_params
      if(pip is None): pip = self.get_default_pdb_interpretation_params()
      # all residues must be interpreted, not only NCS master copy
      pip = deepcopy(pip)
      pip.pdb_interpretation.use_ncs_to_build_restraints = False
      # bad geometry is irrelevant for completeness
      pip.pdb_interpretation.proceed_with_excessive_length_bonds = True
      srv = mmtbx.utils.process_pdb_file_srv(
        crystal_symmetry          = self.crystal_symmetry(),
        pdb_interpretation_params = pip.pdb_interpretation,
        stop_for_unknowns         = False,
        log                       = null_out(),
        cif_objects               = self._restraint_objects,
        cif_parameters            = self._monomer_parameters,
        mon_lib_srv               = self.get_mon_lib_srv(),
        ener_lib                  = self.get_ener_lib(),
        use_neutron_distances     = pip.pdb_interpretation.use_neutron_distances)
      processed_pdb_file, _ = srv.process_pdb_files(
        hierarchy              = self.get_hierarchy().deep_copy(),
        allow_missing_symmetry = True)
      link_bond_counts = None
      if(need_links):
        geometry = processed_pdb_file.geometry_restraints_manager(
          show_energies                = False,
          params_edits                 = pip.geometry_restraints.edits,
          params_remove                = pip.geometry_restraints.remove,
          assume_hydrogens_all_missing = not self.has_hd())
        link_bond_counts = _link_bond_counts(
          geometry = geometry,
          atoms    = processed_pdb_file.all_chain_proxies.pdb_hierarchy.atoms())
      self._missing_atoms_records = _missing_atoms_records(
        acp              = processed_pdb_file.all_chain_proxies,
        mon_lib_srv      = self.get_mon_lib_srv(),
        link_bond_counts = link_bond_counts)
      assert self._missing_atoms_records is not None
      self._missing_atoms_fingerprint = fingerprint
      self._missing_atoms_links_known = need_links
    return self._missing_atoms_records

  def get_missing_atoms(self):
    """
    Residues with missing atoms or incomplete, as defined by monomer library
    (no special treatment of hydrogen atoms, unlike missing_atoms_by_residue).

    Returns dictionary: residue id (with altloc in quotes) ->
      {'resname', 'class', and either
       'incomplete': type of incompleteness (e.g. 'backbone_only') or
       'missing': {'heavy'/'hydrogens': {atom name: chem_comp_atom}}}
    """
    result = {}
    for r in self._get_missing_atoms_records():
      item = {"resname": r.resname, "class": r.classification}
      if(r.incomplete): item["incomplete"] = r.incomplete
      elif(r.missing):  item["missing"] = dict(r.missing)
      else: continue
      result[r.legacy_key] = item
    return result

  def missing_atoms_by_residue(self, include_hydrogens=False):
    """
    Find residues with missing atoms. Expected atoms are those of monomer
    library definitions after applying modifications (as for restraints).
    Residues with alternative conformations are checked per conformer, only
    for conformers the residue itself has; a residue without them is
    reported once. Residues not in monomer library are not checked. Missing
    C-terminal OXT is not reported.

    Atoms absent because of links are not reported (e.g. OD2 of ASP if CG is
    linked to N of another residue), see _missing_atoms_excused_by_links().
    Links are taken from restraints: if model was processed without restraints
    (or changed since), restraints are made for a copy of the model.

    If include_hydrogens:
      - hydrogen atoms of water are not required;
      - HG of CYS is not required if a non-H atom of another residue, other
        than water, is within 2.5 A of SG (disulfide, metal, etc.);
      - only one of HD1 and HE2 is required for HIS (tautomers).

    Uses current hierarchy, model itself is not changed (see
    _get_missing_atoms_records()).

    Returns dictionary: residue id (with altloc) -> sorted list of missing
    atom names (monomer library names).
    """
    get_class = iotbx.pdb.common_residue_names_get_class
    def get_result(records):
      result = collections.OrderedDict()
      for r in records:
        missing = list(r.missing.get("heavy", {}).keys())
        if(include_hydrogens and get_class(name=r.resname) != "common_water"):
          missing_h = set(r.missing.get("hydrogens", {}).keys())
          if(r.resname == "HIS" and len(missing_h & {"HD1", "HE2"}) == 1):
            missing_h -= {"HD1", "HE2"}
          if(r.sg_bonded): missing_h.discard("HG")
          missing.extend(missing_h)
        if(r.excused is not None):
          missing = [name for name in missing if name not in r.excused]
        if(len(missing) == 0): continue
        result[r.key] = sorted(set(result.get(r.key, []) + missing))
      return result
    # Links can only excuse missing atoms: if nothing is missing regardless of
    # links, no need to find links (requires restraints, may be expensive).
    result = get_result(self._get_missing_atoms_records())
    if(len(result) == 0): return result
    return get_result(self._get_missing_atoms_records(need_links = True))

  def is_atom_complete(self, include_hydrogens=False):
    """
    True if no atoms are missing, see missing_atoms_by_residue() for details.
    """
    return len(self.missing_atoms_by_residue(
      include_hydrogens = include_hydrogens)) == 0

  def has_all_hydrogens(self):
    """Tell whether the model has every hydrogen atom it is required to have.

    Hydrogen atoms are required as in
    missing_atoms_by_residue(include_hydrogens=True). In a residue lacking
    non-hydrogen atoms, a hydrogen atom is required only if its parent atom
    is present together with at least two of its non-hydrogen neighbours in
    the residue definition (or all of them, if it has fewer than two): H and
    HA of a residue cut after CB or back to the backbone, not HB2 and HB3.
    Water does not matter, so the answer is kept, also by models made with
    select(), until atoms other than those of water are added or removed.

    Returns
    -------
    bool
      False if a residue lacks such a hydrogen atom. True also if there is
      nothing to check (only water, or residues the monomer library does
      not have).

    Raises
    ------
    Sorry
      If the model has to be interpreted again and cannot be, see
      missing_atoms_by_residue().
    """
    fingerprint = _hierarchy_fingerprint(self.get_hierarchy(), water=False)
    if(self._has_all_hydrogens is None or
       self._has_all_hydrogens[0] != fingerprint):
      heavy = self.missing_atoms_by_residue()
      missing = self.missing_atoms_by_residue(include_hydrogens = True)
      residue_names = {}
      for record in self._get_missing_atoms_records():
        residue_names[record.key] = record.resname
      result = True
      for key, names in missing.items():
        missing_heavy = heavy.get(key, [])
        missing_hydrogens = [n for n in names if n not in missing_heavy]
        if(len(missing_heavy) > 0):
          missing_hydrogens = _missing_hydrogens_that_can_be_placed(
            residue_name      = residue_names[key],
            missing_heavy     = missing_heavy,
            missing_hydrogens = missing_hydrogens,
            mon_lib_srv       = self.get_mon_lib_srv())
        if(len(missing_hydrogens) > 0): result = False
      self._has_all_hydrogens = (fingerprint, result)
    return self._has_all_hydrogens[1]

  def _get_rsm(self):
    """
    Restraints scale manager, created at first use. Available for a model with
    restraints and crystal symmetry.
    """
    if self.restraints_manager is None or self.crystal_symmetry() is None:
      return None
    if self.rsm is None:
      self.rsm = restraints_scale_manager(model = self)
    return self.rsm

  def scale_restraints(self, factor, density_rank):
    """
    Update scale factors of weights of individual bond and angle restraints,
    see restraints_scale_manager.scale(). They are used only between
    apply_restraints_scale() and remove_restraints_scale(). Return False if
    nothing was done.
    """
    rsm = self._get_rsm()
    if rsm is None: return False
    if abs(factor)<1.e-9: return False
    rsm.scale(factor = factor, density_rank = density_rank)
    return True

  def set_restraints_scale_hd(self, scale):
    """
    Set one scale factor for weights of all bond and angle restraints that
    involve H or D, see restraints_scale_manager. As other scale factors it
    is used only between apply_restraints_scale() and
    remove_restraints_scale(). Return False if nothing was done.
    """
    rsm = self._get_rsm()
    if rsm is None: return False
    rsm.set_hd_scale(scale = scale)
    return True

  def apply_restraints_scale(self):
    """
    Multiply weights of individual bond and angle restraints by their scale
    factors (see scale_restraints and set_restraints_scale_hd) until
    remove_restraints_scale() is called. Return False if nothing was done.
    """
    rsm = self._get_rsm()
    if rsm is None or rsm.is_empty(): return False
    rsm.apply()
    return True

  def remove_restraints_scale(self):
    """
    Undo apply_restraints_scale(). The scale factors are kept.
    """
    if self.rsm is None or self.restraints_manager is None: return False
    self.rsm.remove()
    return True

  def show_restraints_scale(self, log, prefix=""):
    """
    One line about scale factors of individual restraints, if any.
    """
    rsm = self.rsm
    if rsm is None or rsm.is_empty(): return
    if len(rsm.bond_scales) > 0 or len(rsm.angle_scales) > 0:
      print("%sIndividually scaled restraints: bonds: %d angles: %d"%(
        prefix, len(rsm.bond_scales), len(rsm.angle_scales)), end="",
        file=log)
      if rsm.n_dropped > 0:
        print(" (dropped because atoms changed: %d)"%rsm.n_dropped, end="",
          file=log)
      print(file=log)
    if rsm.hd_scale != 1:
      print("%sScale of weights of bond and angle restraints with H: %.4g"%(
        prefix, rsm.hd_scale), file=log)

  def has_atoms_in_special_positions(self, selection, log=None):
    pdb_hierarchy = self.get_hierarchy()
    atom_labels = list(pdb_hierarchy.atoms_with_labels())
    sel_cache = self.get_atom_selection_cache()
    site_symmetry_table = self.get_xray_structure().site_symmetry_table()
    disallowed_i_seqs = site_symmetry_table.special_position_indices()
    isel = sel_cache.selection(selection).iselection()
    isel_special = isel.intersection(disallowed_i_seqs)
    if (len(isel_special) != 0):
      print("  WARNING: selection includes atoms on special positions", file=log)
      print("    selection: %s" % selection, file=log)
      print("    bad atoms:", file=log)
      for i_seq in isel_special :
        print("    %s" % atom_labels[i_seq].id_str(), file=log)
      return True
    return False

  def has_hd(self):
    if self._has_hd is None:
      self._update_has_hd()
    return self._has_hd

  def _update_has_hd(self):
    if self.get_xray_structure() is not None:
      sctr_keys = self.get_xray_structure(
        ).scattering_type_registry().type_count_dict()
      self._has_hd = "H" in sctr_keys or "D" in sctr_keys
    else:
      sel = self.selection(string="element H or element D")
      self._has_hd = sel.count(True)>0
    if not self._has_hd:
      self.unset_riding_h_manager()
    if self._has_hd:
      self.exchangable_hd_groups = self._pdb_hierarchy.exchangeable_hd_selections()

  def _update_atom_selection_cache(self):
    if self.crystal_symmetry() is not None:
      self._atom_selection_cache = self.get_hierarchy().atom_selection_cache(
          special_position_settings=crystal.special_position_settings(
              crystal_symmetry = self.crystal_symmetry() ))
    else:
      self._atom_selection_cache = self.get_hierarchy().atom_selection_cache()

  def unset_restraints_manager(self):
    self.restraints_manager = None
    self.model_statistics_info = None
    self.unset_processed_pdb_file()

  def raise_clash_guard(self):
    if self._clash_guard_msg is not None:
      raise Sorry(self._clash_guard_msg)

  def _setup_restraints_manager(
      self,
      pdb_interpretation_params,
      grm_normalization = True,
      external_energy_function = None,
      plain_pairs_radius=5.0,
      run_clash_guard = True,
      ):
    if(self.restraints_manager is not None): return
    assert self._processed_pdb_file is not None
    geometry = self._processed_pdb_file.geometry_restraints_manager(
      show_energies      = False,
      plain_pairs_radius = plain_pairs_radius,
      params_edits       = pdb_interpretation_params.geometry_restraints.edits,
      params_remove      = pdb_interpretation_params.geometry_restraints.remove,
      external_energy_function=external_energy_function,
      assume_hydrogens_all_missing = not self.has_hd())
    if run_clash_guard:
      self.raise_clash_guard()

    self._ss_manager = self._processed_pdb_file.ss_manager

    # For test GRM pickling
    # from cctbx.regression.tst_grm_pickling import make_geo_pickle_unpickle
    # geometry = make_geo_pickle_unpickle(
    #     geometry=geometry,
    #     xrs=xray_structure,
    #     prefix=None)

    # For test GRM pickling
    # from cctbx.regression.tst_grm_pickling import make_geo_pickle_unpickle
    # geometry = make_geo_pickle_unpickle(
    #     geometry=geometry,
    #     xrs=xray_structure,
    #     prefix=None)
    if hasattr(pdb_interpretation_params, "reference_model"):
      add_reference_model_restraints_if_requested(
          self,
          geometry=geometry,
          params=pdb_interpretation_params.reference_model,
          selection=None,
          log=self.log)

    ############################################################################
    # Switch in external alternative geometry manager. Options include:
    #  1. Amber force field
    #  2. Schrodinger force field
    ############################################################################
    params = pdb_interpretation_params
    from  mmtbx.geometry_restraints import quantum_interface
    if hasattr(params, 'amber') and params.amber.use_amber:
      from amber_adaptbx.manager import digester
      geometry = digester(geometry, params, log=self.log)
    elif rc:=quantum_interface.is_quantum_interface_active(params):
      if rc[1]=='qm_restraints':
        geometry = quantum_interface.digester(self,
                                              geometry,
                                              params,
                                              log=self.log)
      elif rc[1]=='qm_gradients':
        from mmtbx.geometry_restraints import qm_manager
        geometry = qm_manager.digester( self,
                                        geometry,
                                        params,
                                        log=self.log)
    elif hasattr(params, "schrodinger") and params.schrodinger.use_schrodinger:
      from phenix_schrodinger import schrodinger_manager
      geometry = schrodinger_manager(self._pdb_hierarchy,
                                     params,
                                     cleanup=True,
                                     grm=geometry)
    restraints_manager = mmtbx.restraints.manager(
      geometry      = geometry,
      normalization = grm_normalization)
    # Torsion restraints from reference model
    if(self._xray_structure is not None):
      restraints_manager.crystal_symmetry = self._xray_structure.crystal_symmetry()
    self.restraints_manager = restraints_manager
    #
    # Here we do all what is necessary when GRM and all related become available
    #

  def set_reference_coordinate_restraints(self,
      ref_model,
      selection="all",
      exclude_outliers=True,
      sigma=0.2,
      limit=1.0,
      top_out=False):
    '''
    Restrain the non-hydrogen, non-water atoms of this model (less
    outliers if exclude_outliers) to the positions of the same atoms in
    ref_model.
    A selection (a selection string, or a flex.bool with one value for
    each atom of this model) restricts this to the atoms that it selects:
    the restraints are made as for None, then those of unselected atoms
    are removed. An invalid selection raises before any existing
    restraints are removed.
    '''
    keep = None
    if isinstance(selection, str):
      keep = self.selection(selection)
    elif selection is not None:
      assert isinstance(selection, flex.bool), type(selection)
      assert selection.size() == self.get_number_of_atoms(), selection.size()
      keep = selection.as_1d()
    rm = self.get_restraints_manager().geometry
    rm.remove_reference_coordinate_restraints_in_place()

    exclude_selection_ref = flex.bool(ref_model.get_number_of_atoms(), False)
    exclude_selection_self = flex.bool(self.get_number_of_atoms(), False)
    for sel, m in [(exclude_selection_ref, ref_model), (exclude_selection_self, self)]:
      if m.has_hd():
        sel |= m.get_hd_selection()
      sel |= m.selection('water')

    reference_hierarchy = ref_model.get_hierarchy().select(~exclude_selection_ref)
    self_hierarchy = self.get_hierarchy().select(~exclude_selection_self)
    # sanity check
    for i, a in enumerate(self_hierarchy.atoms()):
      ref_a = reference_hierarchy.atoms()[i]
      # print "Sanity check: '%s' == '%s'" % (a.id_str(), ref_a.id_str())
      if a.id_str() != ref_a.id_str():
        raise Sorry("Something went wrong in setting reference coordinate restraints." + \
            "Please refer this case to help@phenix-online.org"+ \
            "'%s' != '%s'" % (a.id_str(), ref_a.id_str()))

    rm.add_reference_coordinate_restraints_in_place(
        pdb_hierarchy=reference_hierarchy,
        selection=(~exclude_selection_self).iselection(),
        exclude_outliers=exclude_outliers,
        sigma=sigma,
        limit=limit,
        top_out=top_out,
        n_atoms_in_target_model=self.get_number_of_atoms())
    if keep is not None and rm.reference_coordinate_proxies is not None:
      rm.remove_reference_coordinate_restraints_in_place(selection=~keep)

  def set_reference_torsion_restraints(self, ref_model, params=None):
    geometry = self.get_restraints_manager().geometry
    geometry.remove_reference_dihedral_manager()

    if params is None:
      params = iotbx.phil.parse(reference_model_str).extract()
      params.reference_model.enabled=True
    ter_indices = self._ter_indices
    if ter_indices is not None:
      check_for_internal_chain_ter_records(
        pdb_hierarchy=self.get_hierarchy(),
        ter_indices=ter_indices)
    rm = reference_model(
      self,
      reference_file_list=None,
      reference_hierarchy_list=[ref_model.get_hierarchy()],
      params=params.reference_model,
      selection=None,
      log=self.log)
    rm.show_reference_summary(log=self.log)
    geometry.adopt_reference_dihedral_manager(rm)

  #
  # =======================================================================
  # NCS-related features.
  # =======================================================================
  #

  def setup_torsion_ncs_restraints(self,
      fmodel,
      ncs_torsion_params,
      sites_individual,
      log):
    check_for_internal_chain_ter_records(
        pdb_hierarchy = self.get_hierarchy(),
        ter_indices   = self._ter_indices)
    ncs_obj = self.get_ncs_obj()
    if ncs_obj is None: return
    geometry = self.get_restraints_manager().geometry
    if ncs_obj.number_of_ncs_groups > 0:
      print("\n", file=log)
      geometry.ncs_dihedral_manager = torsion_ncs(
          model              = self,
          fmodel             = fmodel,
          params             = ncs_torsion_params,
          selection          = sites_individual,
          log                = log)
      if geometry.ncs_dihedral_manager.get_n_proxies() == 0:
        geometry.ncs_dihedral_manager = None
    geometry.sync_reference_dihedral_with_ncs(log=log)

  def torsion_NCS_present(self):
    rm = self.get_restraints_manager()
    if rm is None:
      return False
    if rm.geometry.ncs_dihedral_manager is None:
      return False
    return True

  def torsion_NCS_as_pdb(self):
    result = StringIO()
    if self.torsion_NCS_present():
      self.get_restraints_manager().geometry.ncs_dihedral_manager.as_pdb(
          out=result)
    return result.getvalue()

  def torsion_ncs_restraints_update(self, log=None):
    if self.get_restraints_manager() is not None:
      self.get_restraints_manager().geometry.update_dihedral_ncs_restraints(
          model=self,
          log=log)

  def ncs_constraints_present(self):
    g = self.get_ncs_groups()
    return g is not None and len(g)>0

  def search_for_ncs(self, params=None, show_groups=False, ncs_phil_groups=None, log=None):
    if log == None:
      log = self.log
    self._ncs_obj = iotbx.ncs.input(
      hierarchy       = self.get_hierarchy(),
      ncs_phil_groups = ncs_phil_groups,
      params          = params,
      log             = log)
    if(self._ncs_obj is not None):
      self._ncs_groups = self.get_ncs_obj().get_ncs_restraints_group_list()
    self._update_master_sel()
    if(self.log is not None and show_groups):
      print("Found NCS groups:", file=self.log)
      if(len(self._ncs_obj.get_ncs_restraints_group_list())>0):
        print(self._ncs_obj.print_ncs_phil_param(), file=self.log)
      else:
        print("  found none.", file=self.log)

  def setup_ncs_constraints_groups(self, filter_groups=False):
    """
    This will be used directly (via get_ncs_groups) in
    mmtbx/refinement/minimization.py, mmtbx/refinement/adp_refinement.py

    supposedly NCS constraints
    """
    if self.get_ncs_obj() is not None:
      self._ncs_groups = self.get_ncs_obj().get_ncs_restraints_group_list()
      if filter_groups:
        # set up new groups for refinements
        self._ncs_groups = self._ncs_groups.filter_ncs_restraints_group_list(
            whole_h=self.get_hierarchy(),
            ncs_obj=self.get_ncs_obj())
      self.get_ncs_obj().set_ncs_restraints_group_list(self._ncs_groups)
    self._update_master_sel()

  def _update_master_sel(self):
    # self._master_sel here is really unique part of the model,
    # i.e. all masters + part of model not covered by NCS,
    # therefore excluding copies instead of using master selections.
    if self._ncs_groups is not None and len(self._ncs_groups) > 0:
      # determine master selections
      self._master_sel = flex.bool(self.get_number_of_atoms(), True)
      for ncs_gr in self._ncs_groups:
        for copy in ncs_gr.copies:
          self._master_sel.set_selected(copy.iselection, False)
    else:
      self._master_sel = flex.bool(self.get_number_of_atoms(), True)


  def get_master_hierarchy(self):
    assert self.get_hierarchy().models_size() == 1
    # _master_sel is None after unset_ncs_constraints_groups()
    if self._master_sel is not None and self._master_sel.size() > 0:
      return self.get_hierarchy().select(self._master_sel)
    else:
      return self.get_hierarchy()

  def get_master_selection(self):
    return self._master_sel

  def get_ncs_obj(self):
    return self._ncs_obj

  def get_ncs_groups(self):
    """
    This returns ncs_restraints_group_list object
    """
    return self._ncs_groups

  def update_ncs_operators(self):
    ncs_groups = self.get_ncs_groups()
    if(ncs_groups is not None):
      ncs_groups.recalculate_ncs_transforms(
        asu_site_cart = self.get_sites_cart())

  def unset_ncs_constraints_groups(self):
    self._ncs_groups=None
    self._ncs_obj=None
    # shouldn't be None, probably flex.bool(self.get_number_of_atoms(), True)
    self._master_sel=None

  def setup_cartesian_ncs_groups(self, ncs_params=None, log=null_out()):
    import mmtbx.ncs.cartesian_restraints
    cartesian_ncs = mmtbx.ncs.cartesian_restraints.cartesian_ncs_manager(
        model=self,
        ncs_params=ncs_params)
    rm = self.get_restraints_manager()
    if cartesian_ncs.get_n_groups() > 0:
      assert rm is not None
      rm.cartesian_ncs_manager = cartesian_ncs
    else:
      print("No NCS restraint groups specified.", file=self.log)
      print(file=self.log)

  def get_specific_h_bond_type(self, i_seq):
    if type(i_seq)!=type(0):
      cctbx_depreciation_warning('get_specific_h_bond_type takes int argument')
      i_seq = i_seq.i_seq
    if i_seq>=len(self._type_h_bonds):
      raise Sorry('get_specific_h_bond_type(%s): i_seq is larger than array length %s. Perhaps due to an unsupported selection.' % (i_seq, len(self._type_h_bonds)))
    type_h_bond = self._type_h_bonds[i_seq]
    return type_h_bond

  def get_specific_vdw_radius(self, i_seq, vdw_radius_without_H=False):
    if type(i_seq)!=type(0):
      cctbx_depreciation_warning('get_specific_vdw_radii takes int argument')
      i_seq = i_seq.i_seq
    if i_seq>=len(self._type_energies):
      raise Sorry('get_specific_vdw_radius(%s): i_seq is larger than array length %s. Perhaps due to an unsupported selection.' % (i_seq, len(self._type_energies)))
    e = self.get_ener_lib()
    type_energy = self._type_energies[i_seq]
    if vdw_radius_without_H:
      vdw = e.lib_atom[type_energy].vdwh_radius
    else:
      vdw = e.lib_atom[type_energy].vdw_radius
    return vdw

  def get_specific_ion_radius(self, i_seq):
    """Accesses the ionic radii stored in ener_lib.cif

    Args:
        i_seq (int): sequence number of atom

    Returns:
        float: Ionic radii of element or None
    """
    if type(i_seq)!=type(0):
      cctbx_depreciation_warning('get_specific_ion_radius takes int argument')
      i_seq = i_seq.i_seq
    if i_seq>=len(self._type_energies):
      raise Sorry('get_specific_ion_radius(): i_seq is larger than array length. Perhaps due to an unsupported selection.')
    e = self.get_ener_lib()
    type_energy = self._type_energies[i_seq]
    ion_radii = e.lib_atom[type_energy].ion_radius
    return ion_radii

  def restrain_selection_to_self_or_neighbors(self, selection_string,
        radius=3.5):
    """
    Anchor selected by selection_string atoms to others via H bond or else.
    """
    assert type(selection_string) == str
    selection = self.selection(string = selection_string)
    grm = self.get_restraints_manager().geometry
    h_to_restrain = self.get_hierarchy().select(selection)
    atoms = self.get_hierarchy().atoms()
    elements = atoms.extract_element()
    pairs = self.pairs_within(radius=radius, as_dict=True)
    origin_ids = linking_class()
    get_class = iotbx.pdb.common_residue_names_get_class
    #
    def _find_pair(i_seq, clash_dist=2.0):
      dist_min = 1.e9
      best_interaction = None
      try: interactions = pairs[i_seq]
      except KeyError: pass
      for interaction in interactions:
        j, symmat, d = interaction
        if symmat.as_xyz() != "x,y,z": continue
        if selection[j]: continue
        e = elements[j].strip().upper()
        if e in ["C","H","D"]: continue
        if d < dist_min and d > clash_dist:
          dist_min = d
          best_interaction = interaction[:]
      return best_interaction
    #
    def _bonded(l2, s1): return any((a in s1) ^ (b in s1) for a, b in l2)
    #
    bond_proxies,_=grm.get_all_bond_proxies(sites_cart = self.get_sites_cart())
    bond_pairs = [[p.i_seqs[0], p.i_seqs[1]] for p in bond_proxies]
    proxies = []
    rcp_selection = []
    for ag in h_to_restrain.atom_groups():
      class_name = get_class(name = ag.resname)
      if class_name in ["common_water", "common_element"]:
        if _bonded(l2=bond_pairs, s1=set(ag.atoms().extract_i_seq())):
          continue
        for atom in ag.atoms():
          if atom.element_is_hydrogen(): continue
          interaction = _find_pair(atom.i_seq)
          if interaction is not None:
            i,j, dist = atom.i_seq, interaction[0], interaction[-1]
            assert i != j
            # print(f'restraining {i}, {j}')
            proxy = geometry_restraints.bond_simple_proxy(
              i_seqs         = (i,j),
              distance_ideal = dist,
              weight         = 1./(0.5**2),
              origin_id      = origin_ids.get_origin_id('solvent network'))
            proxies.append(proxy)
          else:
            # collecting iseqs for reference coordinate proxies
            rcp_selection.append(atom.i_seq)
      elif class_name == "common_small_molecule":
        pass # not hanled yet, different logic to anchor..
    grm.add_new_bond_restraints_in_place(proxies, self.get_sites_cart())
    # add rcp:
    if len(rcp_selection) > 0:
      from mmtbx.geometry_restraints import reference
      # remove duplicates and sort
      rcp_selection = sorted(list(set(rcp_selection)))
      # print(f'rcp_selection, {rcp_selection}')
      grm.append_reference_coordinate_restraints_in_place(
        reference.add_coordinate_restraints(
          sites_cart = self.get_sites_cart().select(flex.size_t(rcp_selection)),
          selection  = rcp_selection,
          sigma      = 0.5,
          limit      = 1.0,
          top_out_potential=False))


  def get_vdw_radii(self, vdw_radius_default = 1.0):
    """
    Return van-der-Waals radii for known atom names.
    """
    m = self.get_mon_lib_srv()
    e = self.get_ener_lib()
    e_lib_atom_keys = e.lib_atom.keys()
    result = {}
    for k0,v0 in six.iteritems( m.comp_comp_id_dict):
      for k1,v1 in six.iteritems(v0.atom_dict()):
        if(v1.type_energy in e_lib_atom_keys):
          vdw_radius = e.lib_atom[v1.type_energy].vdw_radius
          if(vdw_radius is None):
            vdw_radius = vdw_radius_default
            if(self.log is not None):
              msg = "WARNING: vdw radius undefined for: (%s %s); setting to: %s"
              print(msg%(k1, v1.type_energy, vdw_radius_default), file=self.log)
          result[k1] = vdw_radius
    return result

  def get_n_excessive_site_distances_cartesian_ncs(self, excessive_distance_limit=1.5):
    result = 0
    if (self.get_restraints_manager() is not None and
        self.get_restraints_manager().cartesian_ncs_manager is not None):
      result = self.get_restraints_manager().cartesian_ncs_manager.\
          get_n_excessive_sites_distances()
      if result is None: # nobody run show_sites yet
        result = self.get_restraints_manager().cartesian_ncs_manager.\
            show_sites_distances_to_average(
                sites_cart=self.get_sites_cart(),
                site_labels=self.get_site_labels(),
                excessive_distance_limit=excessive_distance_limit,
                out=null_out())
    return result

  def raise_excessive_site_distances_cartesian_ncs(self, excessive_distance_limit=1.5):
    n_excessive = self.get_n_excessive_site_distances_cartesian_ncs(
        excessive_distance_limit=excessive_distance_limit)
    if n_excessive > 0:
      raise Sorry("Excessive distances to NCS averages:\n"
        + "  Please inspect the resulting .geo file\n"
        + "  for a full listing of the distances to the NCS averages.\n"
        + '  Look for the word "EXCESSIVE".\n'
        + "  The current limit is defined by parameter:\n"
        + "    refinement.ncs.excessive_distance_limit\n"
        + "  The number of distances exceeding this limit is: %d\n"
            % n_excessive
        + "  Please correct your model or redefine the limit.\n"
        + "  To disable this message completely define:\n"
        + "    refinement.ncs.excessive_distance_limit=99999")

  def cartesian_NCS_as_pdb(self):
    result = StringIO()
    if (self.restraints_manager is not None and
        self.restraints_manager.cartesian_ncs_manager is not None):
      self.restraints_manager.cartesian_ncs_manager.as_pdb(
          sites_cart=self.get_sites_cart(),
          out=result)
    return result.getvalue()

  def cartesian_NCS_present(self):
    c_ncs = self.get_cartesian_NCS_manager()
    if c_ncs is not None:
      return c_ncs.get_n_groups() > 0
    return False

  def get_cartesian_NCS_manager(self):
    if self.get_restraints_manager() is not None:
      return self.get_restraints_manager().cartesian_ncs_manager
    return None

  def scattering_dictionary(self):
    if(self._xray_structure is None): return None
    return self._xray_structure.scattering_type_registry().as_type_gaussian_dict()

  def setup_scattering_dictionaries(self,
      scattering_table,
      d_min=None,
      log = None,
      set_inelastic_form_factors=None,
      iff_wavelength=None):
    # XXX Fix for electron table: ions are not supported.
    # XXX Need to remove this once a better table is available.
    if(scattering_table == "electron"):
      self.neutralize_scatterers()
    #
    self.get_xray_structure()
    self.scattering_dict_info = group_args(
        scattering_table=scattering_table,
        d_min = d_min,
        set_inelastic_form_factors=set_inelastic_form_factors,
        iff_wavelength=iff_wavelength)
    if(log is not None):
      str_utils.make_header("Scattering factors", out = log)
    if(not (scattering_table in known_scattering_tables)):
      raise Sorry("Unknown scattering_table: %s\n%s"%
        (str_utils.show_string(scattering_table),
        "Possible choices are: %s"%" ".join(known_scattering_tables)))
    if(scattering_table in ["n_gaussian", "wk1995", "it1992", "electron"]):
      self._xray_structure.scattering_type_registry(
        table = scattering_table,
        d_min = d_min,
        types_without_a_scattering_contribution=["?"])
      self._xray_structure.scattering_type_registry(
        custom_dict = ias.ias_scattering_dict)
      self.xray_scattering_dict = \
        self._xray_structure.scattering_type_registry().as_type_gaussian_dict()
      if(log is not None):
        print_statistics.make_sub_header("X-ray scattering dictionary",out=log)
        self._xray_structure.scattering_type_registry().show(out = log)
    if(scattering_table == "neutron"):
      try :
        self.neutron_scattering_dict = \
          self._xray_structure.switch_to_neutron_scattering_dictionary()
      except ValueError as e :
        raise Sorry("Error setting up neutron scattering dictionary: %s"%str(e))
      if(log is not None):
        print_statistics.make_sub_header(
          "Neutron scattering dictionary", out = log)
        self._xray_structure.scattering_type_registry().show(out = log)
      self._xray_structure.scattering_type_registry_params.table = "neutron"
    if set_inelastic_form_factors is not None and iff_wavelength is not None:
      self._xray_structure.set_inelastic_form_factors(
          photon=iff_wavelength,
          table=set_inelastic_form_factors)
    # Record d_min as well as the "n_gaussian" table depends d_min.
    self._xray_structure.set_scattering_table(scattering_table, d_min = d_min)
    return self.xray_scattering_dict, self.neutron_scattering_dict

  def get_searched_tls_selections(self, nproc, log):
    if "searched_tls_selections" not in self.__dict__.keys():
      tls_params = find_tls_groups.master_phil.fetch().extract()
      tls_params.nproc = nproc
      self.searched_tls_selections = find_tls_groups.find_tls(
        params=tls_params,
        pdb_hierarchy=self._pdb_hierarchy,
        xray_structure=deepcopy(self._xray_structure),
        return_as_list=True,
        ignore_pdb_header_groups=True,
        out=log)
    return self.searched_tls_selections

  def determine_tls_groups(self, selection_strings, generate_tlsos):
    self.tls_groups = tls_tools.tls_groups(selection_strings = selection_strings)
    if generate_tlsos is not None:
      # generate_tlsos here are actually [isel, isel, ..., isel]
      tlsos = tls_tools.generate_tlsos(
        selections     = generate_tlsos,
        xray_structure = self._xray_structure,
        value          = 0.0)
      self.tls_groups.tlsos = tlsos
      self.tls_groups.iselections = generate_tlsos

  def tls_groups_as_pdb(self):
    out = StringIO()
    if self.tls_groups is not None:
      tls_tools.remark_3_tls(
          tlsos             = self.tls_groups.tlsos,
          selection_strings = self.tls_groups.selection_strings,
          out               = out)
    return out.getvalue()

  def tls_groups_as_cif_block(self, cif_block=None):
    if self.tls_groups is not None:
      cif_block = self.tls_groups.as_cif_block(
        hierarchy=self.get_hierarchy(),
        cif_block=cif_block,
        scattering_type=self.model_statistics_info.get_pdbx_refine_id())
    return cif_block

  def get_model_input(self):
    return self._model_input

  def twin_law_from_model_input(self):
    """
    Extract twin_law from model_input, if available and extractable
    """
    twin_law = None
    mi = self.get_model_input()
    if(mi is None): return None
    twin_law = mi.extract_f_model_core_constants().twin_law
    if twin_law is not None:
     try: sgtbx.rt_mx(symbol=twin_law, r_den=12, t_den=144)
     except ValueError as e:
       twin_law = None
    return twin_law

  def get_riding_h_manager(self, idealize=True, force=False):
    """
    Force=True: Force creating manager if hydrogens are available
    """
    if self.riding_h_manager is None and force:
      self.setup_riding_h_manager(idealize=True)
    return self.riding_h_manager

  def unset_riding_h_manager(self):
    self.riding_h_manager = None

  def setup_riding_h_manager(self, idealize=True, use_ideal_dihedral=False,
                             ignore_h_with_dof = False,
                             use_neutron_distances = None):
    if self.riding_h_manager is not None: return
    if not self.has_hd(): return
    if(self.restraints_manager is None): return
    self.riding_h_manager = riding.manager(
      pdb_hierarchy       = self.get_hierarchy(),
      geometry_restraints = self.get_restraints_manager().geometry,
      use_ideal_dihedral  = use_ideal_dihedral,
      ignore_h_with_dof   = ignore_h_with_dof,
      mon_lib_srv         = self.get_mon_lib_srv())
    if(idealize):
      self.idealize_h_riding(use_neutron_distances = use_neutron_distances)

  def idealize_h_riding(self, use_neutron_distances=None):
    """
    use_neutron_distances: water O-H length. None: from the scattering table
    (0.85, or 0.98 for neutron/electron); True: HOH restraint target (0.98 if
    not found); False: 0.85.
    """
    if self.riding_h_manager is None:
      self.setup_riding_h_manager(idealize=True,
        use_neutron_distances = use_neutron_distances)
    else:
      sites_cart = self.get_sites_cart()
      if self.refinement_flags:
        flags = self.refinement_flags.sites_individual
      else:
        flags = None
      self.riding_h_manager.idealize_riding_h_positions(
        sites_cart=sites_cart,
        selection_bool = flags)
      self.set_sites_cart(sites_cart)
    # AD HOC fix for the riding H issue for water START
    sct = self.get_scattering_table()
    dist_ideal = 0.85
    if sct in ["neutron", "electron"]: dist_ideal = 0.98
    def idealize_water_geometry(
        o_xyz, h1_xyz, h2_xyz, dist_ideal=dist_ideal, angle_ideal=103.91):
      """
      Computes idealized H-O-H coordinates. O remains entirely fixed.
      H positions are adjusted minimally by preserving their plane and bisector.
      """
      O  = matrix.col(o_xyz)
      H1 = matrix.col(h1_xyz)
      H2 = matrix.col(h2_xyz)
      v1 = H1 - O
      v2 = H2 - O
      n = v1.cross(v2)
      if n.length() < 1e-6: n = v1.ortho().normalize()
      else:                 n = n.normalize()
      b = (v1.normalize() + v2.normalize()).normalize()
      half_angle = angle_ideal / 2.0
      rao = b.rotate_around_origin
      new_v1 = rao(axis=n, angle=-half_angle, deg=True) * dist_ideal
      new_v2 = rao(axis=n, angle= half_angle, deg=True) * dist_ideal
      new_H1 = O + new_v1
      new_H2 = O + new_v2
      return new_H1.elems, new_H2.elems
    if use_neutron_distances is not None:
      self._idealize_water_by_bonded_o(
        use_neutron_distances, idealize_water_geometry)
      return
    get_class = iotbx.pdb.common_residue_names_get_class
    for model in self.get_hierarchy().models():
      for chain in model.chains():
        for rg in chain.residue_groups():
          for ag in rg.atom_groups():
            if (get_class(name=ag.resname) != "common_water"): continue
            o_atom = None
            h_atoms = []
            for a in ag.atoms():
              element = a.element.strip().upper()
              if element == "O":          o_atom = a
              elif element in ["H", "D"]: h_atoms.append(a)
            if o_atom is not None and len(h_atoms) == 2:
              h1_new, h2_new = idealize_water_geometry(
                o_xyz  = o_atom.xyz,
                h1_xyz = h_atoms[0].xyz,
                h2_xyz = h_atoms[1].xyz)
              h_atoms[0].xyz = h1_new
              h_atoms[1].xyz = h2_new
    self.set_sites_cart( self.get_hierarchy().atoms().extract_xyz() )
    # AD HOC fix for the riding H issue for water END

  def _idealize_water_by_bonded_o(self, use_neutron_distances,
                                  idealize_water_geometry):
    """
    Water O-H/D length and H-O-H angle for idealize_h_riding() with
    use_neutron_distances True or False. H/D are found through their bonded O,
    so incomplete waters and blank-altloc O with altloc H/D are included.
    True: bond restraint target (0.98 without restraints); False: 0.85.
    """
    atoms = self.get_hierarchy().atoms()
    get_class = iotbx.pdb.common_residue_names_get_class
    default = 0.98 if use_neutron_distances else 0.85
    # (i_seq of O, i_seq of H/D) -> target length
    pairs = {}
    bpt = None
    if self.restraints_manager is not None:
      bpt = self.restraints_manager.geometry.bond_params_table
      if bpt.size() != atoms.size(): bpt = None
    if bpt is not None:
      # O-H bonds are stored in the row of the lower i_seq; both are water atoms
      water = set()
      for i, a in enumerate(atoms):
        if get_class(name=a.parent().resname) == "common_water":
          water.add(i)
      for i in sorted(water):
        for j in bpt[i].keys():
          if j not in water: continue
          ei = atoms[i].element.strip().upper()
          ej = atoms[j].element.strip().upper()
          if ei == "O" and ej in ["H", "D"]:   o, h = i, j
          elif ej == "O" and ei in ["H", "D"]: o, h = j, i
          else: continue
          d = default
          if use_neutron_distances: d = bpt[i][j].distance_ideal
          pairs[(o, h)] = d
    else:
      # conformer residues combine blank-altloc O with altloc H/D
      index = dict((a.memory_id(), i) for i, a in enumerate(atoms))
      for model in self.get_hierarchy().models():
        for chain in model.chains():
          for conformer in chain.conformers():
            for residue in conformer.residues():
              if get_class(name=residue.resname) != "common_water": continue
              ra = residue.atoms()
              os_ = [a for a in ra if a.element.strip().upper() == "O"]
              hs = [a for a in ra if a.element.strip().upper() in ["H", "D"]]
              if len(os_) != 1: continue
              for h in hs:
                pairs[(index[os_[0].memory_id()], index[h.memory_id()])] = \
                  default
    if len(pairs) == 0: return
    # length: each H/D along its own O-H direction
    h_of_o = {}
    for (o, h), d in pairs.items():
      O = matrix.col(atoms[o].xyz)
      v = matrix.col(atoms[h].xyz) - O
      if v.length() > 1e-6:
        atoms[h].xyz = (O + v.normalize() * d).elems
      h_of_o.setdefault(o, []).append(h)
    # angle: per O and conformer with exactly two H/D; an H/D shared with a
    # conformer already corrected keeps its length correction only
    moved = set()
    for o, hs in h_of_o.items():
      altlocs = sorted(set(atoms[h].parent().altloc for h in hs) - set([""]))
      for altloc in (altlocs or [""]):
        hc = [h for h in hs if atoms[h].parent().altloc in ["", altloc]]
        if len(hc) != 2 or moved.intersection(hc): continue
        h1, h2 = sorted(hc)
        h1_new, h2_new = idealize_water_geometry(
          o_xyz      = atoms[o].xyz,
          h1_xyz     = atoms[h1].xyz,
          h2_xyz     = atoms[h2].xyz,
          dist_ideal = pairs[(o, h1)])
        atoms[h1].xyz = h1_new
        atoms[h2].xyz = h2_new
        moved.update(hc)
    self.set_sites_cart(atoms.extract_xyz())

  def get_hierarchy(self):
    """
    Accessor for the underlying PDB hierarchy, incorporating optional update of
    properties from the xray_structure attribute.
    """
    return self._pdb_hierarchy

  def set_sites_cart_from_hierarchy(self, multiply_ncs=False):
    if (multiply_ncs and self.ncs_constraints_present()):
      self._update_master_sel()
      new_coords = apply_transforms(
          ncs_coordinates=self.get_master_hierarchy().atoms().extract_xyz(),
          ncs_restraints_group_list=self.get_ncs_groups(),
          total_asu_length=self.get_number_of_atoms(),
          extended_ncs_selection=self._master_sel,
          round_coordinates = False,
          center_of_coordinates = None)
      self.get_hierarchy().atoms().set_xyz(new_coords)
    self.get_xray_structure().set_sites_cart(self._pdb_hierarchy.atoms().extract_xyz())
    self.get_hierarchy().atoms().reset_i_seq()
    self.model_statistics_info = None

  def normalize_adjacent_adp(self, threshold = 20):
    if(self.restraints_manager is None): return
    bond_proxies_simple, asu = \
      self.restraints_manager.geometry.get_all_bond_proxies(
        sites_cart = self.get_sites_cart())
    b_isos = self.get_b_iso()
    for proxy in bond_proxies_simple:
      i_seq, j_seq = proxy.i_seqs
      bi = b_isos[i_seq]
      bj = b_isos[j_seq]
      if(abs(bi-bj)>threshold):
        if(bi>bj): bi=bj+threshold
        else:      bj=bi+threshold
        b_isos[i_seq] = bi
        b_isos[j_seq] = bj
    self.set_b_iso(values = b_isos)

  def xh_connectivity_table(self):
    result = None
    if(self.restraints_manager is not None):
      if self.has_hd():
        xray_structure = self._xray_structure
        ias_selection = self.get_ias_selection()
        if ias_selection and ias_selection.count(True) > 0:
          xray_structure = self._xray_structure.select(~ias_selection)
        result = xh_connectivity_table(
          geometry       = self.restraints_manager,
          xray_structure = xray_structure).table
    return result

  def xh_connectivity_table2(self):
    result = None
    if(self.restraints_manager is not None):
      if self.has_hd():
        xray_structure = self._xray_structure
        ias_selection = self.get_ias_selection()
        if ias_selection and ias_selection.count(True) > 0:
          xray_structure = self._xray_structure.select(~ias_selection)
        result = xh_connectivity_table2(
          geometry       = self.restraints_manager,
          xray_structure = xray_structure).table
    return result

  def extend_xh_bonds(self, value=1.1):
    if(self.restraints_manager is None): return
    if not self.has_hd(): return
    assert self.original_xh_lengths is None
    h_i_seqs = []
    xhct = self.xh_connectivity_table()
    if(xhct is None): return
    self.original_xh_lengths = flex.double()
    for xhcti in xhct:
      h_i_seqs.append(xhcti[1])
    for bp in self.restraints_manager.geometry.bond_params_table:
      for i, k in enumerate(bp.keys()):
        if(k in h_i_seqs):
          # FIXME, if bp is a dictionary this will prpobably break py2/3 funcionality
          self.original_xh_lengths.append(list(bp.values())[i].distance_ideal)
          list(bp.values())[i].distance_ideal = value

  def restore_xh_bonds(self):
    if(self.restraints_manager is None): return
    if not self.has_hd(): return
    assert self.original_xh_lengths is not None
    xhct = self.xh_connectivity_table()
    if(xhct is None): return
    h_i_seqs = []
    for xhcti in xhct:
      h_i_seqs.append(xhcti[1])
    counter = 0
    for bp in self.restraints_manager.geometry.bond_params_table:
      for i, k in enumerate(bp.keys()):
        if(k in h_i_seqs):
          # FIXME: python2/3 breakage if bp is a dict
          list(bp.values())[i].distance_ideal = self.original_xh_lengths[counter]
          counter += 1
    self.original_xh_lengths = None
    self.idealize_h_minimization(show=False)

  def isolated_atoms_selection(self):
    if(self.restraints_manager is None):
      raise Sorry("Geometry restraints manager must be defined.")
    selection = flex.bool(self._xray_structure.scatterers().size(), True)
    bond_proxies_simple, asu = self.restraints_manager.geometry.\
        get_all_bond_proxies(sites_cart=self._xray_structure.sites_cart())
    for proxy in bond_proxies_simple:
      i_seq, j_seq = proxy.i_seqs
      selection[i_seq] = False
      selection[j_seq] = False
    return selection

  def reset_adp_for_hydrogens(self, scale=1.2, keep_aniso=False):
    """
    Set the isotropic B-factor for all hydrogens to those of the associated
    heavy atoms (using the total isotropic equivalent) times a scale factor of
    1.2.
    """
    if(self.restraints_manager is None): return
    hd_sel = self.get_hd_selection()
    if(hd_sel.count(True) > 0):
      assert self._xray_structure is not None
      xh_conn_table = self.xh_connectivity_table()
      bfi = self._xray_structure.extract_u_iso_or_u_equiv()
      for t in xh_conn_table:
        i_x, i_h = t[0], t[1]
        bfi[i_h] = adptbx.u_as_b(bfi[i_x])*scale
      self.set_b_iso(values = bfi, selection = hd_sel, keep_aniso=keep_aniso)

  def reset_occupancy_for_hydrogens_simple(self):
    """
    Set occupancy of H to be the same as the parent.

    Exception: an H sitting in an alternate-conformation atom group whose
    parent heavy atom is in the blank-altloc group belongs to that conformer
    alone. Copying the shared parent's occupancy into every copy would make a
    single hydrogen exist at a total occupancy of n_altlocs. Such copies take
    their own conformer's occupancy instead.

    Capping H keep their occupancy (0, so that they add nothing to Fcalc).
    """
    if(self.restraints_manager is None): return
    hd_sel = self.get_hd_selection()
    if(hd_sel.count(True) > 0):
      assert self._xray_structure is not None
      atoms = self.get_hierarchy().atoms()
      # Representative occupancy of each alternate conformer, taken over its
      # non-H atoms. H are excluded because they are what is being assigned.
      conformer_occ = {}
      for ag in self.get_hierarchy().atom_groups():
        if(not ag.altloc.strip()): continue
        values = [a.occ for a in ag.atoms() if not a.element_is_hydrogen()]
        if(len(values) > 0):
          conformer_occ[ag.memory_id()] = sum(values)/len(values)
      occ = self.get_occ()
      caps = self.selection('capping_h')
      for t in self.xh_connectivity_table():
        i_x, i_h = t[0], t[1]
        if(caps[i_h]): continue
        ag_h = atoms[i_h].parent()
        if(ag_h.altloc.strip()
           and not atoms[i_x].parent().altloc.strip()
           and ag_h.memory_id() in conformer_occ):
          occ[i_h] = conformer_occ[ag_h.memory_id()]
        else:
          occ[i_h] = occ[i_x]
      self.set_occupancies(values = occ)

  def reset_occupancies_for_hydrogens(self):
    """
    Set hydrogen occupancies to those of the associated heavy atoms.
    Capping H keep their occupancy (0, so that they add nothing to Fcalc).
    """
    if(self.restraints_manager is None): return
    occupancy_refinement_selections_1d = flex.size_t()
    if(self.refinement_flags.s_occupancies is not None):
      for occsel in self.refinement_flags.s_occupancies:
        for occsel_ in occsel:
          occupancy_refinement_selections_1d.extend(occsel_)
    hd_sel = self.get_hd_selection()
    scatterers = self._xray_structure.scatterers()
    if(hd_sel.count(True) > 0):
      assert self._xray_structure is not None
      xh_conn_table = self.xh_connectivity_table()
      qi = self.get_occ()
      caps = self.selection('capping_h')
      ct = self.xh_connectivity_table2()
      for t_ in ct.values():
        i_x, i_h = t_[0][0],t_[0][1]
        assert scatterers[i_h].element_symbol() in ["H", "D"]
        if(caps[i_h]): continue
        if(scatterers[i_x].element_symbol() == "N" and
           i_h in occupancy_refinement_selections_1d):
          occ = flex.double()
          for t in t_:
            if(len(t) != 5):
              for i in t:
                if(i != i_h):
                  occ.append(qi[i])
              qi[i_h] = flex.min(occ)
            else:
              qi[i_h] = qi[i_x]
        else:
          qi[i_h] = qi[i_x]
      if(self.refinement_flags.s_occupancies is not None):
        for rf1 in self.refinement_flags.s_occupancies:
          o=None
          for rf2 in rf1:
            for rf_ in rf2:
              if(not hd_sel[rf_]):
                o = qi[rf_]
            for rf_ in rf2:
              if(o is not None and not caps[rf_]):
                qi[rf_] = o
      self.set_occupancies(values = qi, selection = hd_sel)

  def reset_coordinates_for_exchangable_hd(self):
    if(len(self.exchangable_hd_groups) > 0):
      occ = self.get_occ()
      sites_cart = self.get_sites_cart()
      for g in self.exchangable_hd_groups:
        i, j = g[0][0], g[1][0]
        if(occ[i] > occ[j]): sites_cart[j] = sites_cart[i]
        else:                sites_cart[i] = sites_cart[j]
      self.set_sites_cart(sites_cart = sites_cart)

  def de_deuterate(self):
    """
    Remove all D atoms and replace with H. Keep only H at hydrogen/deuterium
    sites. Changes hierarchy in place.
    Caution: reset_after_changing_hierarchy probably does not take care of
    everything to make sure that internal objects are updated (such as NCS,
    secondary structure)
    """
    if not self.has_hd(): return
    self.get_hierarchy().de_deuterate()
    self.reset_after_changing_hierarchy()
    self.unset_riding_h_manager()

  def get_hstats(self):
    """
    Gather the following statistics about H atoms:
      all_h         -- all hydrogen selection
      non_rotatable -- selection of H without rotational d.o.f.
      rotatable     -- selection of H with rotational d.o.f.
      For all three cases above, make a dictionary with keys being hydrogen's
      i_seq and value being a list of parent atom i_seq and ideal bond length.
    """
    xhct = self.xh_connectivity_table2()
    atoms = self.get_hierarchy().atoms()
    def get_xh_iseq_pairs(hselection):
      assert isinstance(hselection, flex.int) or \
             isinstance(hselection, flex.size_t)
      result = {}
      for ih in hselection:
        # Guard against unbonded/isolated H missing from the connectivity table
        d = xhct.get(ih)
        if not d: continue
        ix = d[0][0]
        assert ix != ih
        assert not atoms[ix].element_is_hydrogen()
        assert     atoms[ih].element_is_hydrogen()
        dist = atoms[ix].distance(atoms[ih])
        assert dist < 1.3, [ix, ih, dist]
        # d[0][3] natively corresponds to proxy.distance_ideal in the table
        result[ih] = [ix, d[0][3]]
      return result
    # All hydrogens
    all_h_bool = self.get_xray_structure().hd_selection()
    all_h_isel = all_h_bool.iselection()
    # Rotatable H
    rotatable_isel=self.rotatable_hd_selection(iselection=True, use_shortcut=True)
    #
    rotatable_bool = flex.bool(size=all_h_bool.size(), iselection=rotatable_isel)
    non_rotatable_bool = all_h_bool & ~rotatable_bool
    non_rotatable_isel = non_rotatable_bool.iselection()
    #
    return group_args(
      all_h            = all_h_isel,
      non_rotatable    = non_rotatable_isel,
      rotatable        = rotatable_isel,
      xh_all           = get_xh_iseq_pairs(hselection=all_h_isel),
      xh_non_rotatable = get_xh_iseq_pairs(hselection=non_rotatable_isel),
      xh_rotatable     = get_xh_iseq_pairs(hselection=rotatable_isel)
    )

  def rotatable_hd_selection(self,
                             iselection=True,
                             use_shortcut=True,
                             from_riding_manager=False):
    if from_riding_manager:
      self.setup_riding_h_manager()
      riding_h_manager = self.get_riding_h_manager()
      para = riding_h_manager.h_parameterization
      result = flex.size_t()
      for p in para:
        if p is not None:
          if p.htype in ['alg1b', 'prop']:
            result.append(p.ih)
    else:
      rmh_sel = mmtbx.hydrogens.rotatable(
        pdb_hierarchy      = self.get_hierarchy(),
        mon_lib_srv        = self.get_mon_lib_srv(),
        restraints_manager = self.get_restraints_manager(),
        log                = self.log,
        use_shortcut       = use_shortcut)
      sel_i = []
      for s in rmh_sel: sel_i.extend(s[1])
      result = flex.size_t(sel_i)
    if(iselection): return result
    else:           return flex.bool(self.size(), result)

  def h_counts(self):
    occupancies = self._xray_structure.scatterers().extract_occupancies()
    occ_sum = flex.sum(occupancies)
    hd_selection = self.get_hd_selection()
    h_occ_sum = flex.sum(occupancies.select(hd_selection))
    sel_rot = self.rotatable_hd_selection()
    hrot_occ_sum = flex.sum(occupancies.select(sel_rot))
    return group_args(
      h_count             = hd_selection.count(True),
      h_occ_sum           = h_occ_sum,
      h_fraction_of_total = h_occ_sum/occ_sum*100.,
      hrot_count             = sel_rot.size(),
      hrot_occ_sum           = hrot_occ_sum,
      hrot_fraction_of_total = hrot_occ_sum/occ_sum*100.)

  def show_h_counts(self, prefix=""):
    hc = self.h_counts()
    print("%sTotal:"%prefix, file=self.log)
    print("%s  count: %d"%(prefix, hc.h_count), file=self.log)
    print("%s  occupancy sum: %6.2f (%s of total atoms %6.2f)"%(
      prefix, hc.h_occ_sum, "%", hc.h_fraction_of_total), file=self.log)
    print("%sRotatable:"%prefix, file=self.log)
    print("%s  count: %d"%(prefix, hc.hrot_count), file=self.log)
    print("%s  occupancy sum: %6.2f (%s of total atoms %6.2f)"%(
      prefix, hc.hrot_occ_sum, "%", hc.hrot_fraction_of_total), file=self.log)

  def scattering_types_counts_and_occupancy_sums(self, prefix=""):
    out = StringIO()
    st_counts_and_occupancy_sums = \
        self.get_xray_structure().scattering_types_counts_and_occupancy_sums()
    atoms_occupancy_sum = \
        flex.sum(self.get_xray_structure().scatterers().extract_occupancies())
    fmt = "   %5s               %10d        %8.2f"
    print(prefix+"MODEL CONTENT.", file=out)
    print(prefix+" ELEMENT        ATOM RECORD COUNT   OCCUPANCY SUM", file=out)
    for item in st_counts_and_occupancy_sums:
      print(prefix+fmt % (item.scattering_type, item.count,
        item.occupancy_sum), file=out)
    print(prefix+fmt%("TOTAL",self.get_number_of_atoms(),atoms_occupancy_sum), file=out)
    return out.getvalue()

  def neutralize_scatterers(self):
    if(self._neutralized): return
    xrs = self.get_xray_structure()
    atoms = self.get_hierarchy().atoms()
    scatterers = xrs.scatterers()
    for i_seq, scatterer in enumerate(scatterers):
      neutralized_scatterer = re.sub('[^a-zA-Z]', '', scatterer.scattering_type)
      if (neutralized_scatterer != scatterer.scattering_type):
        self._neutralized = True
        scatterer.scattering_type = neutralized_scatterer
        # propagate into hierarchy
        atoms[i_seq].charge = '  '
        # propagate into pdb_inp
        # necessary if grm is constructed as it may drop xrs
        if self._model_input:
          self._model_input.atoms()[i_seq].charge='  '
    if self._neutralized:
      xrs.discard_scattering_type_registry()
      self.set_xray_structure(xray_structure = xrs)
      self.unset_restraints_manager()

  def has_hd_at_neutron_distances(self):
    """Tell whether bonds to H and D atoms have neutron (nuclear) lengths.

    The median length of these bonds, about 0.97 Angstrom at X-ray
    (electron-cloud) lengths and 1.09 at neutron ones, is compared with 1.

    Returns
    -------
    bool or None
      None if the model has no restraints or no bonds to H or D atoms.
    """
    table = self.xh_connectivity_table()
    if(table is None or len(table) == 0): return None
    return flex.median(flex.double([row[4] for row in table])) > 1

  def set_hydrogen_bond_length(self,
                               use_neutron_distances = True,
                               show                  = False,
                               log                   = None):
    """
    Set X-H bond lengths to either neutron or Xray target values.
    Only elongates or shortens, no other idealization is performed.
    """
    if log is None:
      log = self.log
    pi_scope = self.get_current_pdb_interpretation_params()
    # check if current pi_params is consistent with requested X-H length mode
    if (pi_scope.pdb_interpretation.use_neutron_distances
         is not use_neutron_distances):
      pi_scope.pdb_interpretation.use_neutron_distances = use_neutron_distances
      # this will take care of resetting everything (grm, processed pdb)
      save_log = self.log
      self.set_log(log = null_out())
      self.process(make_restraints=True,
        pdb_interpretation_params=pi_scope)
      self.set_log(log = save_log)
    geometry = self.get_restraints_manager().geometry
    hierarchy = self.get_hierarchy()
    atoms = hierarchy.atoms()
    sites_cart = self.get_sites_cart()
    bond_proxies_simple, asu = \
      geometry.get_all_bond_proxies(sites_cart = sites_cart)
    hd_selection = self.get_hd_selection()
    if show:
      if use_neutron_distances: mode = 'neutron'
      else:                     mode = 'Xray'
      print_statistics.make_sub_header("Changing X-H distances to %s" % mode,
        out=log)
      string = ['atom', 'distance initial', 'modified distance', 'distance moved']
      string_form = "{:^15}|{:^20}|{:^20}|{:^20}"
      print('\n' + string_form.format(*string), file=log)
      print('-'*99, file=log)
    n_modified = 0
    for bproxy in bond_proxies_simple:
      i_seq, j_seq = bproxy.i_seqs
      is_i_hd = hd_selection[i_seq]
      is_j_hd = hd_selection[j_seq]
      if(not is_i_hd and not is_j_hd):
        continue
      elif(is_i_hd and is_j_hd):
        continue
      else:
        if  (is_i_hd): ih, ix = i_seq, j_seq
        elif(is_j_hd): ih, ix = j_seq, i_seq
      H = atoms[ih]
      X = atoms[ix]
      distance_initial = H.distance(X)
      difference = round(bproxy.distance_ideal - distance_initial, 2)
      # only modify coordinates if different from ideal by eps
      eps = 1.e-3
      if(abs(distance_initial-bproxy.distance_ideal) < eps): continue
      rH = matrix.col(sites_cart[ih])
      rX = matrix.col(sites_cart[ix])
      uHX = (rH - rX).normalize()
      rH_new = rX + bproxy.distance_ideal * uHX
      H.set_xyz(rH_new)
      n_modified += 1
      #
      if show:
        line = [H.id_str().split('"')[1], round(distance_initial,2),
          H.distance(X), difference]
        line_form = "{:^15}|{:^20}|{:^20}|{:^20}"
        print(line_form.format(*line), file=log)
    #
    self.set_sites_cart_from_hierarchy()
    #
    if show:
      print("\n" + "Number of X-H bonds modified: %s"  % n_modified + "\n",
        file=log)

  def idealize_h_minimization(self, correct_special_position_tolerance=1.0,
                   selection=None, show=True, nuclear=False):
    """
    Perform geometry regularization on hydrogen atoms only.
    """
    if(self.restraints_manager is None): return
    if self.has_hd():
      hd_selection = self.get_hd_selection()
      if(selection is not None): hd_selection = selection
      if(hd_selection.count(True)==0): return
      not_hd_selection = ~hd_selection
      sol_hd = self.solvent_selection().set_selected(~hd_selection, False)
      mac_hd = hd_selection.deep_copy().set_selected(self.solvent_selection(), False)
      ias_selection = self.get_ias_selection()
      if (ias_selection is not None):
        not_hd_selection.set_selected(ias_selection, False)
      sites_cart_mac_before = \
        self._xray_structure.sites_cart().select(not_hd_selection)
      xhd = flex.double()
      if(hd_selection.count(True)==0): return
      for t in self.xh_connectivity_table():
        if(hd_selection[t[1]]):
          xhd.append(abs(t[-1]-t[-2]))
      if(show):
        print("X-H deviation from ideal before regularization (bond): mean=%6.3f max=%6.3f"%\
        (flex.mean(xhd), flex.max(xhd)), file=self.log)
      for sel_pair in [(mac_hd, False), (sol_hd, True)]*2:
        if(sel_pair[0].count(True) > 0):
          sel = sel_pair[0]
          if(ias_selection is not None and ias_selection.count(True) > 0):
            sel = sel.select(~ias_selection)
          minimized = geometry_minimization.run2(
              restraints_manager = self.get_restraints_manager(),
              pdb_hierarchy = self.get_hierarchy(),
              correct_special_position_tolerance = correct_special_position_tolerance,
              riding_h_manager          = None, # didn't go in original implementation
              ncs_restraints_group_list = [], # didn't go in original implementation
              max_number_of_iterations  = 500,
              number_of_macro_cycles    = 5,
              selection                 = sel,
              bond                      = True,
              nonbonded                 = sel_pair[1],
              angle                     = True,
              dihedral                  = True,
              chirality                 = True,
              planarity                 = True,
              parallelity               = True,
              log                       = StringIO(),
              mon_lib_srv               = self.get_mon_lib_srv())
          self.set_sites_cart_from_hierarchy()
      sites_cart_mac_after = \
        self._xray_structure.sites_cart().select(not_hd_selection)
      assert approx_equal(flex.max(sites_cart_mac_before.as_double() -
        sites_cart_mac_after.as_double()), 0)
      xhd = flex.double()
      for t in self.xh_connectivity_table():
        if(hd_selection[t[1]]):
          xhd.append(abs(t[-1]-t[-2]))
      if(show):
        print("X-H deviation from ideal after  regularization (bond): mean=%6.3f max=%6.3f"%\
        (flex.mean(xhd), flex.max(xhd)), file=self.log)

  def regularize_geometry(self, force=False, bond_z_max=6.0,
                          clash_overlap_max=1.0, mean_shift_max=0.3,
                          max_shift_max=1.0, shell_radius=5.0,
                          max_iterations=500):
    """
    Remove bond length outliers and steric clashes with the smallest shift
    of the model, for example to make it fit for a QM calculation.

    Bond outliers (|z| > bond_z_max; a bond to a coordinated metal: more
    than 0.5 A shorter than ideal) and clashes (nonbonded overlap more
    than clash_overlap_max A, with symmetry mates too) are found with the
    geometry restraints. Without any the model is not changed, unless
    force is set. Otherwise the residues within shell_radius (A) of a
    violation (all residues when forced without violations) are minimized
    with riding H, Cartesian reference restraints to the starting
    positions, secondary structure (H-bond), Ramachandran and chi torsion
    restraints, until no violation is left or the mean or the maximum
    shift of the moving non-H atoms exceeds its budget (mean_shift_max,
    max_shift_max in A; None: no limit); see
    mmtbx.refinement.geometry_minimization.regularize. Water O never move
    (a water would fly away), water H do. The work is done on
    a copy, with restraints made if the model has none: only the
    coordinates of the model change. A report goes to the log.

    Parameters
    ----------
    force : bool
      Minimize even without violations, then until convergence or the
      shift budget.
    bond_z_max : float
    clash_overlap_max : float
    mean_shift_max : float or None
    max_shift_max : float or None
    shell_radius : float
    max_iterations : int
      LBFGS iterations in total.

    Returns
    -------
    libtbx.group_args
      needed (bool: there were violations), n_violations_start,
      n_violations_end, n_iterations, mean_shift, max_shift (A, over the
      moving non-H atoms).
    """
    from mmtbx.refinement import geometry_minimization
    from mmtbx.secondary_structure import manager as ss_manager_class
    from mmtbx.secondary_structure import sec_str_master_phil
    pip = self.get_current_pdb_interpretation_params()
    use_neutron_distances = pip.pdb_interpretation.use_neutron_distances
    work = self.deep_copy()
    work.set_log(null_out())
    if(work.get_restraints_manager() is None):
      pip = deepcopy(pip)
      pip.pdb_interpretation.sort_atoms = False # keep the atom order
      pip.pdb_interpretation.clash_guard.nonbonded_distance_threshold = None
      pip.pdb_interpretation.proceed_with_excessive_length_bonds = True
      work.process(make_restraints=True, pdb_interpretation_params=pip)
      assert work.get_number_of_atoms() == self.get_number_of_atoms()
    grm = work.get_restraints_manager().geometry
    violations = geometry_minimization.geometry_violations(
      geometry_restraints_manager = grm,
      sites_cart                  = work.get_sites_cart(),
      bond_z_max                  = bond_z_max,
      clash_overlap_max           = clash_overlap_max)
    n_violations_start = len(violations.bonds) + len(violations.clashes)
    needed = n_violations_start > 0
    if(not needed and not force):
      return group_args(
        needed             = False,
        n_violations_start = 0,
        n_violations_end   = 0,
        n_iterations       = 0,
        mean_shift         = 0.0,
        max_shift          = 0.0)
    n_atoms = work.get_number_of_atoms()
    selection = flex.bool(n_atoms, True)
    if(needed):
      # Residues with an atom (or a symmetry mate of it) within shell_radius
      # of an atom of a violation.
      i_seqs = set()
      for v in violations.bonds + violations.clashes:
        i_seqs.update(v[:2])
      # The pair table (with the symmetry mates) is built in C++;
      # crystal.pairs_within would compute a distance per pair in Python.
      pair_table = work.get_xray_structure().pair_asu_table(
        distance_cutoff=shell_radius).table()
      for i_seq in sorted(i_seqs):
        i_seqs.update(pair_table[i_seq].keys())
      atom_selection = flex.bool(n_atoms, False)
      atom_selection.set_selected(flex.size_t(sorted(i_seqs)), True)
      selection = flex.bool(n_atoms, False)
      for rg in work.get_hierarchy().residue_groups():
        rg_i_seqs = rg.atoms().extract_i_seq()
        if(atom_selection.select(rg_i_seqs).count(True) > 0):
          selection.set_selected(rg_i_seqs, True)
    water_o = work.solvent_selection()
    if(work.has_hd()): water_o &= ~work.get_hd_selection()
    selection &= ~water_o
    work.setup_riding_h_manager(use_neutron_distances=use_neutron_distances)
    hierarchy = work.get_hierarchy()
    grm.remove_secondary_structure_restraints(sites_cart=work.get_sites_cart())
    ss_params = sec_str_master_phil.extract()
    ss_params.secondary_structure.protein.search_method = "from_ca"
    ss_manager = ss_manager_class(
      pdb_hierarchy               = hierarchy,
      geometry_restraints_manager = grm,
      sec_str_from_pdb_file       = self.get_ss_annotation(),
      params                      = ss_params.secondary_structure,
      mon_lib_srv                 = work.get_mon_lib_srv(),
      show_summary_on             = False,
      log                         = null_out())
    grm.set_secondary_structure_restraints(
      ss_manager = ss_manager,
      hierarchy  = hierarchy,
      log        = null_out())
    rama_params = \
      ramachandran.master_phil.extract().ramachandran_plot_restraints
    rama_params.enabled = True
    work.set_ramachandran_plot_restraints(rama_params)
    grm.remove_chi_torsion_restraints_in_place()
    grm.add_chi_torsion_restraints_in_place(
      pdb_hierarchy   = hierarchy,
      sites_cart      = work.get_sites_cart(),
      chi_angles_only = True,
      sigma           = 10.0)
    hd_selection = None
    if(work.has_hd()): hd_selection = work.get_hd_selection()
    result = geometry_minimization.regularize(
      geometry_restraints_manager = grm,
      sites_cart                  = work.get_sites_cart(),
      selection                   = selection,
      hd_selection                = hd_selection,
      riding_h_manager            = work.get_riding_h_manager(),
      bond_z_max                  = bond_z_max,
      clash_overlap_max           = clash_overlap_max,
      mean_shift_max              = mean_shift_max,
      max_shift_max               = max_shift_max,
      max_iterations              = max_iterations,
      stop_when_regular           = needed)
    self.set_sites_cart(result.sites_cart)
    n_violations_end = len(result.violations_end.bonds) + \
                       len(result.violations_end.clashes)
    if(self.log is not None):
      print("Regularize geometry: %d of %d atoms free; violations %d -> %d "
        "(bonds %d -> %d, clashes %d -> %d); %d iterations; shift of the "
        "free non-H atoms (A): mean %.3f max %.3f" % (
          selection.count(True), n_atoms,
          n_violations_start, n_violations_end,
          len(violations.bonds), len(result.violations_end.bonds),
          len(violations.clashes), len(result.violations_end.clashes),
          result.n_iterations, result.mean_shift, result.max_shift),
        file=self.log)
    return group_args(
      needed             = needed,
      n_violations_start = n_violations_start,
      n_violations_end   = n_violations_end,
      n_iterations       = result.n_iterations,
      mean_shift         = result.mean_shift,
      max_shift          = result.max_shift)

  def extract_water_residue_groups(self):
    result = []
    solvent_sel = self.solvent_selection()
    get_class = iotbx.pdb.common_residue_names_get_class
    for m in self._pdb_hierarchy.models():
      for chain in m.chains():
        for rg in chain.residue_groups():
          first_water = None
          first_other = None
          for ag in rg.atom_groups():
            residue_id = "%3s%4s%1s" % (ag.resname, rg.resseq, rg.icode)
            if (get_class(name=ag.resname) == "common_water"):
              for atom in ag.atoms():
                i_seq = atom.i_seq
                assert solvent_sel[i_seq]
                if (first_water is None):
                  first_water = atom
            else:
              for atom in ag.atoms():
                assert not solvent_sel[atom.i_seq]
                if (first_other is None):
                  first_other = atom
          if (first_water is not None):
            if (first_other is not None):
              raise RuntimeError(
                "residue_group with mix of water and non-water:\n"
                + "  %s\n" % first_water.quote()
                + "  %s" % first_other.quote())
            result.append(rg)
            for r in result:
              elements = r.atoms().extract_element()
              o_found = 0
              for e in elements:
                if(e.strip().upper() == 'O'): o_found += 1
              if(o_found == 0):
                print(file=self.log)
                for a in r.atoms():
                  print(a.format_atom_record(), file=self.log)
                raise Sorry(
                  "The above waters in input PDB file do not have O atom.")
    return result

  def renumber_water(self):
    for i,rg in enumerate(self.extract_water_residue_groups()):
      rg.resseq = iotbx.pdb.resseq_encode(value=i+1)
      rg.icode = " "
    self.get_hierarchy().atoms().reset_i_seq()
    self._sync_xrs_labels()

  def add_hydrogens(self, correct_special_position_tolerance=1.0,
        element = "H", neutron = False, occupancy=0.01):
    result = []
    xs = self.get_xray_structure()
    if(neutron): element = "D"
    frac = xs.unit_cell().fractionalize
    sites_cart = xs.sites_cart()
    u_isos = xs.extract_u_iso_or_u_equiv()
    next_to_i_seqs = []
    last_insert_i_seq = [sites_cart.size()]
    def insert_atoms(atom, atom_names, element):
      i_seq = atom.i_seq
      assert i_seq < last_insert_i_seq[0]
      last_insert_i_seq[0] = i_seq
      xyz = sites_cart[i_seq]
      sign = True
      for i,atom_name in enumerate(atom_names):
        h = atom.detached_copy()
        h.name = atom_name
        if(sign):
          h.xyz = [a+b for a,b in zip(xyz, (1,0.001,0))]
          sign = False
        else:
          h.xyz = [a+b for a,b in zip(xyz, (-1,0,0))]
          sign = True
        h.sigxyz = (0,0,0)
        h.occ = occupancy
        h.sigocc = 0
        h.b = adptbx.u_as_b(u_isos[i_seq])
        h.sigb = 0
        h.uij = (-1,-1,-1,-1,-1,-1)
        if (iotbx.pdb.hierarchy.atom.has_siguij()):
          h.siguij = (-1,-1,-1,-1,-1,-1)
        h.element = "%2s" % element.strip()
        ag.append_atom(atom=h)
        scatterer = xray.scatterer(
          label           = h.id_str(),
          scattering_type = h.element.strip(),
          site            = frac(h.xyz),
          u               = adptbx.b_as_u(h.b),
          occupancy       = h.occ)
        xs.add_scatterer(
          scatterer = scatterer,
          insert_at_index = i_seq+i+1)
        next_to_i_seqs.append(i_seq) # not i_seq+i because refinement_flags.add
                                     # sorts next_to_i_seqs internally :-(
    water_rgs = self.extract_water_residue_groups()
    water_rgs.reverse()
    for rg in water_rgs:
      if (rg.atom_groups_size() != 1):
        raise Sorry("Not implemented: cannot add hydrogens to water "+
                    "molecules with alternate conformations")
      ag = rg.only_atom_group()
      atoms = ag.atoms()
      # do not add H or D to O at or close to special position
      skip = False
      sps = self._xray_structure.special_position_settings(
        min_distance_sym_equiv=3.0)
      for atom in atoms:
        if (atom.element.strip() == "O"):
          sps_r = sps.site_symmetry(site_cart=atom.xyz).is_point_group_1()
          if(not sps_r):
            skip = True
            break
      #
      if(not skip):
        if (atoms.size() == 2):
          o_atom = None
          h_atom = None
          for atom in atoms:
            if (atom.element.strip() == "O"): o_atom = atom
            else:                             h_atom = atom
          assert [o_atom, h_atom].count(None) == 0
          h_name = h_atom.name.strip()
          if(len(h_name) == 1):
            atom_name = " %s1 " % h_name
          elif(len(h_name) == 2):
            if(h_name[0].isdigit()):
              if(int(h_name[0]) == 1): atom_name = " %s2 " % h_name[1]
              elif(int(h_name[0]) == 2): atom_name = " %s1 " % h_name[1]
              else: raise RuntimeError
            elif(h_name[1].isdigit()):
              if(int(h_name[1]) == 1): atom_name = " %s2 " % h_name[0]
              elif(int(h_name[1]) == 2): atom_name = " %s1 " % h_name[0]
              else: raise RuntimeError
            else: raise RuntimeError
          else: raise RuntimeError
          insert_atoms(
            atom=o_atom,
            atom_names=[atom_name],
            element=h_atom.element)
        elif (atoms.size() == 1):
          atom = atoms[0]
          assert atom.element.strip() == "O"
          insert_atoms(
            atom=atom,
            atom_names=[" "+element+n+" " for n in ["1","2"]],
            element=element)
    if(neutron):
      xs.switch_to_neutron_scattering_dictionary()
    print("Number of H added:", len(next_to_i_seqs), file=self.log)
    if (len(next_to_i_seqs) == 0): return
    if (self.refinement_flags is not None):
      self.refinement_flags.add(
        next_to_i_seqs=next_to_i_seqs,
        sites_individual = True,
        s_occupancies    = neutron)
    self.reprocess_pdb_hierarchy_inefficient()
    self.idealize_h_minimization(
        correct_special_position_tolerance=correct_special_position_tolerance)

  def pairs_within(self, radius, as_dict=False):
    """
    Pairs of atoms within radius, in the asymmetric unit and across symmetry
    mates (cctbx.crystal.pairs_within): [i, j, rt_mx, distance], each pair
    with either atom first. as_dict: i -> list of [j, rt_mx, distance].
    """
    pairs = [list(p) for p in crystal.pairs_within(
      self.get_sites_cart(), radius, self.crystal_symmetry())]
    if as_dict:
      result = defaultdict(list)
      for first, second, third, fourth in pairs:
        result[first].append([second, third, fourth])
      pairs = result
    return pairs

  def reprocess_pdb_hierarchy_inefficient(self):
    # XXX very inefficient
    """
    Re-process PDB from scratch and create restraints.  Not recommended for
    general use.
    """
    raw_records = self.model_as_pdb()
    pdb_inp = iotbx.pdb.input(source_info=None, lines=raw_records)
    pip = self.get_current_pdb_interpretation_params()
    pip.pdb_interpretation.clash_guard.max_number_of_distances_below_threshold = 100000000
    pip.pdb_interpretation.clash_guard.max_fraction_of_distances_below_threshold = 1.0
    pip.pdb_interpretation.proceed_with_excessive_length_bonds=True
    pip.pdb_interpretation.clash_guard.nonbonded_distance_threshold=None
    flags = self.refinement_flags
    cs = self.crystal_symmetry()
    log = self.log
    scattering_dict_info = self.scattering_dict_info
    self.__init__(
        model_input = pdb_inp,
        crystal_symmetry = cs,
        restraint_objects = self._restraint_objects,
        log = StringIO()
        )
    self.process(pdb_interpretation_params = pip, make_restraints=True)
    self.set_refinement_flags(flags)
    if scattering_dict_info is not None:
      self.setup_scattering_dictionaries(
          scattering_table=scattering_dict_info.scattering_table,
          d_min = scattering_dict_info.d_min,
          set_inelastic_form_factors = scattering_dict_info.set_inelastic_form_factors,
          iff_wavelength = scattering_dict_info.iff_wavelength)

  def hd_group_selections(self):
    return self._pdb_hierarchy.exchangeable_hd_selections()

  def reset_adp_of_hd_sites_to_be_equal(self):
    scatterers = self._xray_structure.scatterers()
    adp_fl = self.refinement_flags.adp_individual_iso
    adp_fl_a = self.refinement_flags.adp_individual_aniso
    b_iso = self.get_b_iso()
    if(adp_fl is not None):
      for gsel in self.hd_group_selections():
        i,j = gsel[0][0], gsel[1][0]
        element_symbols = \
          [scatterers[i].element_symbol(), scatterers[j].element_symbol()]
        assert element_symbols.count('H') > 0 and element_symbols.count('D')>0
        i_seq_max_q = None
        i_seq_min_q = None
        if(scatterers[i].occupancy < scatterers[j].occupancy):
          i_seq_max_q = j
          i_seq_min_q = i
        else:
          i_seq_max_q = i
          i_seq_min_q = j
        if([adp_fl[i_seq_max_q], adp_fl[i_seq_min_q]].count(True) > 0):
          if(adp_fl_a is not None and
             [adp_fl_a[i_seq_max_q], adp_fl_a[i_seq_min_q]].count(True) > 0):
            continue
          adp_fl[i_seq_max_q] = True
          adp_fl[i_seq_min_q] = False
          assert [adp_fl[i_seq_max_q], adp_fl[i_seq_min_q]].count(True) > 0
          b_iso[i_seq_min_q] = b_iso[i_seq_max_q]
    self.set_b_iso(values = b_iso)

  def rms_b_iso_or_b_equiv(self, exclude_hd=True):
    result = None
    pairs = [[i[0],i[1]] for i in self.pairs_within(radius=1.6)]
    atoms = self.get_hierarchy().atoms()
    values = flex.double()
    for pair in pairs:
      a1, a2 = atoms[pair[0]], atoms[pair[1]]
      if(exclude_hd and (a1.element_is_hydrogen() or a2.element_is_hydrogen())):
        continue
      values.append(abs(a1.b - a2.b)**2)
    if(values.size() > 0):
      result = math.sqrt(flex.sum(values) / values.size())
    else:
      result = None  # XXX is this the right result if there are not any pairs?
    return result

  def rms_b_iso_or_b_equiv_bonded(self):
    if(self.ias_manager is not None): return 0
    rm = self.restraints_manager
    sc = self.get_xray_structure().sites_cart()
    bs = self.get_xray_structure().extract_u_iso_or_u_equiv()*adptbx.u_as_b(1.)
    return mmtbx.model.statistics.rms_b_iso_or_b_equiv_bonded(
      geometry_restraints_manager = rm,
      sites_cart                  = sc,
      b_isos                      = bs)

  def deep_copy(self):
    """
    Copy of the model with atoms of its own. The copy of a processed model
    answers the selection keywords that need the interpreted residues
    (backbone, sidechain, ...) as the model does.
    """
    result = self.select(selection = flex.bool(self.size(), True))
    if(self._all_monomer_mappings is not None):
      if(self._monomer_mapping_i_seqs is not None):
        # the residues are of the model without its NCS copies: not its atoms
        result._all_monomer_mappings = self._all_monomer_mappings
        result._monomer_mapping_i_seqs = self._monomer_mapping_i_seqs
        return result
      atoms = result.get_hierarchy().atoms()
      try:
        result._all_monomer_mappings = [
          mm.with_atoms(atoms) for mm in self._all_monomer_mappings]
      except IndexError:
        # an atom of the list is beyond the copy (atoms were removed behind
        # the model): the copy gets no list
        pass
    return result

  def add_ias(self, fmodel=None, ias_params=None, file_name=None,
                                                             build_only=False):
    """
    Generate interatomic scatterer pseudo-atoms.
    """
    if(self.ias_manager is not None):
       self.remove_ias()
       fmodel.update_xray_structure(xray_structure = self._xray_structure,
                                    update_f_calc = True)
    print(">>> Adding IAS..........", file=self.log)
    self.old_refinement_flags = None
    if not build_only: self.use_ias = True
    self.ias_manager = ias.manager(
      geometry             = self.restraints_manager.geometry,
      pdb_atoms            = self.get_hierarchy().atoms(),
      xray_structure       = self._xray_structure,
      fmodel               = fmodel,
      params               = ias_params,
      file_name            = file_name,
      log                  = self.log)
    size_all = self._xray_structure.scatterers().size()
    if(not build_only):
      ias_xray_structure = self.ias_manager.ias_xray_structure
      ias_selection = self.get_ias_selection()
      self._xray_structure.concatenate_inplace(other = ias_xray_structure)
      print("Scattering dictionary for combined xray_structure:", file=self.log)
      self._xray_structure.scattering_type_registry().show(out=self.log)
      if(self.refinement_flags is not None):
         self.old_refinement_flags = self.refinement_flags.deep_copy()
         # define flags
         ssites = flex.bool(ias_xray_structure.scatterers().size(), False)
         sadp = flex.bool(ias_xray_structure.scatterers().size(), False)
         # XXX set occ refinement ONLY for involved atoms
         # XXX now it refines only occupancies of IAS !!!
         occupancy_flags = []
         ms = ias_selection.count(False)
         for i in range(1, ias_selection.count(True)+1):
           occupancy_flags.append([flex.size_t([ms+i-1])])
         # set flags
         self.refinement_flags.inflate(
           sites_individual     = ssites,
           s_occupancies        = occupancy_flags,
           adp_individual_iso   = sadp,
           adp_individual_aniso = sadp,
           size_all             = size_all)
         # adjust flags
         if(self.refinement_flags.sites_individual is not None):
           self.refinement_flags.sites_individual.set_selected(ias_selection, False)
           self.refinement_flags.sites_individual.set_selected(~ias_selection, True)
         if(self.refinement_flags.adp_individual_aniso is not None):
           self.refinement_flags.adp_individual_aniso.set_selected(ias_selection, False)
         if(self.refinement_flags.adp_individual_iso is not None):
           self.refinement_flags.adp_individual_iso.set_selected(ias_selection, True)
         #occs = flex.double(self._xray_structure.scatterers().size(), 0.9)
         #self._xray_structure.scatterers().set_occupancies(occs, ~self.ias_selection)
         # D9
         sel = self._xray_structure.scatterers().extract_scattering_types() == "IS9"
         self._xray_structure.convert_to_anisotropic(selection = sel)
         if(self.refinement_flags.adp_individual_aniso is not None):
           self.refinement_flags.adp_individual_aniso.set_selected(sel, True)
         if(self.refinement_flags.adp_individual_iso is not None):
           self.refinement_flags.adp_individual_iso.set_selected(sel, False)
    n_sites = ias_xray_structure.scatterers().size()
    atom_names = []
    for sc in ias_xray_structure.scatterers():
      new_atom_name = sc.label.strip()
      if(len(new_atom_name) < 4): new_atom_name = " " + new_atom_name
      while(len(new_atom_name) < 4): new_atom_name = new_atom_name+" "
      atom_names.append(new_atom_name)
    residue_names = [ "IAS" ] * n_sites
    self._append_pdb_atoms(
      new_xray_structure=ias_xray_structure,
      atom_names=atom_names,
      residue_names=residue_names,
      chain_id=" ",
      i_seq_start=0,
      reset_labels=True)

  def remove_ias(self):
    self.use_ias = False
    ias_selection = self.get_ias_selection()
    if(self.ias_manager is not None):
      self.ias_manager = None
    if(self.old_refinement_flags is not None):
      self.refinement_flags = self.old_refinement_flags.deep_copy()
      self.old_refinement_flags = None
    if(ias_selection is not None):
      self._xray_structure.select_inplace(
        selection = ~ias_selection)
      self._xray_structure.scattering_type_registry().show(out=self.log)
      self._pdb_hierarchy = self._pdb_hierarchy.select(
        atom_selection = ~ias_selection)
      self.get_hierarchy().atoms().reset_i_seq()

  def show_rigid_bond_test(self, out=None, use_id_str=False, prefix=""):
    if (out is None): out = sys.stdout
    scatterers = self._xray_structure.scatterers()
    unit_cell = self._xray_structure.unit_cell()
    rbt_array = flex.double()
    sites_cart = self._xray_structure.sites_cart()
    ias_selection = self.get_ias_selection()
    if ias_selection is not None:#
      sites_cart = sites_cart.select(~ias_selection)
    bond_proxies_simple, asu = self.restraints_manager.geometry.\
        get_all_bond_proxies(sites_cart=sites_cart)
    atoms = self.get_hierarchy().atoms()
    for proxy in bond_proxies_simple:
      i_seqs = proxy.i_seqs
      i,j = proxy.i_seqs
      atom_i = atoms[i]
      atom_j = atoms[j]
      if (    atom_i.element.strip() not in ["H","D"]
          and atom_j.element.strip() not in ["H","D"]):
        sc_i = scatterers[i]
        sc_j = scatterers[j]
        if (sc_i.flags.use_u_aniso() and sc_j.flags.use_u_aniso()):
          p = adp_restraints.rigid_bond_pair(
            sc_i.site, sc_j.site, sc_i.u_star, sc_j.u_star, unit_cell)
          rbt_value = p.delta_z()*10000.
          rbt_array.append(rbt_value)
          name_i, name_j = atom_i.name, atom_j.name
          if (use_id_str):
            name_i = atom_i.id_str()
            name_j = atom_j.id_str()
          print("%s%s %s %10.3f"%(prefix, name_i, name_j, rbt_value), file=out)
    if (rbt_array.size() != 0):
      print("%sRBT values (*10000):" % prefix, file=out)
      print("%s  mean = %.3f" % (prefix, flex.mean(rbt_array)), file=out)
      print("%s  max  = %.3f" % (prefix, flex.max(rbt_array)), file=out)
      print("%s  min  = %.3f" % (prefix, flex.min(rbt_array)), file=out)

  def restraints_manager_energies_sites(self,
        geometry_flags=None,
        custom_nonbonded_function=None,
        compute_gradients=False,
        gradients=None,
        disable_asu_cache=False):
    if(self.restraints_manager is None): return None
    sites_cart = self._xray_structure.sites_cart()
    ias_selection = self.get_ias_selection()
    normalization_exclude = None
    if(self.riding_h_manager is not None):
      normalization_exclude = self.riding_h_manager.riding_selection()
    if(self.use_ias and ias_selection is not None and
       ias_selection.count(True) > 0):
      sites_cart = sites_cart.select(~ias_selection)
      if(normalization_exclude is not None):
        normalization_exclude = normalization_exclude.select(~ias_selection)
    result = self.restraints_manager.energies_sites(
      sites_cart=sites_cart,
      geometry_flags=geometry_flags,
      external_energy_function=None,
      custom_nonbonded_function=custom_nonbonded_function,
      compute_gradients=compute_gradients,
      gradients=gradients,
      disable_asu_cache=disable_asu_cache,
      hd_selection=self.get_hd_selection(),
      normalization_exclude=normalization_exclude,
    )
    return result

  def solvent_selection(self, include_ions=False, offset=None):
    result = flex.bool()
    get_class = iotbx.pdb.common_residue_names_get_class
    for a in self.get_hierarchy().atoms():
      resname = (a.parent().resname).strip()
      if(get_class(name = resname) == "common_water"):
        result.append(True)
      elif (a.segid.strip() == "ION") and (include_ions):
        result.append(True)
      else: result.append(False)
    if(offset is not None):
      for i in offset:
        result[i] = False
    return result

  def xray_structure_macromolecule(self):
    sel = self.solvent_selection(include_ions=True)
    if(self.use_ias): sel = sel | self.get_ias_selection()
    result = self._xray_structure.select(~sel)
    return result

  def percent_of_single_atom_residues(self, macro_molecule_only=True):
    # XXX Should be a method of pdb.hierarchy
    sizes = flex.int()
    h = self.get_hierarchy()
    if(macro_molecule_only):
      s = self.selection("protein or nucleotide")
      h = h.select(s)
    for r in h.residue_groups():
      sizes.append(r.atoms().size())
    if(sizes.size()==0): return 0
    return sizes.count(1)*100./sizes.size()

  def select_nearby_atoms(self, iselection, r_min, level, passes=1):
    model = self
    from collections import deque
    """
    Smart (restraints-based) selection of atoms near a starting subset.

    Parameters
    ----------
    model : mmtbx.model.manager
        Model with Cartesian coordinates and, for levels 1-3, a
        ready-to-use geometry restraints manager.
    iselection : iterable of int
        Indices of the starting atoms. These atoms are always included
        in the returned selection but do not seed restraint or plane
        expansion.
    r_min : float
        Nonnegative Cartesian distance cutoff, inclusive. Ignored at
        level 0. Symmetry and periodic images are not considered.
    level : {0, 1, 2, 3}
        0: return only the starting subset.
        1: add outside atoms within r_min of the subset.
        2: also expand through bond and angle restraints.
        3: also expand through dihedral (torsion) restraints.

        At levels 1-3, complete any plane containing a newly selected
        atom, continuing through overlapping planes to a fixed point.
    passes : int, default 1
        Number of restraint-expansion passes at levels 2 and 3. Each
        pass expands from the atoms selected at its start; atoms added
        by restraints or plane completion can seed the next pass.
        Has no effect at levels 0 and 1.

    Returns
    -------
    scitbx.array_family.flex.bool
        Boolean selection indexed by atom i_seq, including the
        starting subset.
    """
    if level not in (0, 1, 2, 3):
      raise ValueError("level must be 0, 1, 2, or 3")
    if not isinstance(passes, int) or passes < 1:
      raise ValueError("passes must be a positive integer")
    if r_min < 0:
      raise ValueError("r_min must be nonnegative")
    sites = model.get_sites_cart()
    n_atoms = sites.size()
    subset = {int(i) for i in iselection}
    if any(i < 0 or i >= n_atoms for i in subset):
      raise IndexError("subset contains an invalid atom index")
    def make_result(selected):
      result = flex.bool(n_atoms, False)
      for i in subset | selected:
        result[i] = True
      return result
    if level == 0:
      return make_result(set())
    # Keep the subset separate: it is returned, but does not seed
    # expansion or plane completion.
    cutoff_sq = r_min * r_min
    selected = set()
    for j in range(n_atoms):
      if j in subset: continue
      xj = sites[j]
      for i in subset:
        xi = sites[i]
        distance_sq = sum((xj[k] - xi[k]) ** 2 for k in range(3))
        if distance_sq <= cutoff_sq:
          selected.add(j)
          break
    geometry = model.get_restraints_manager().geometry
    restraint_groups = []
    if level >= 2:
      simple_bonds, asu_bonds = geometry.get_all_bond_proxies(sites_cart=sites)
      if asu_bonds.size():
        raise ValueError(
            "Symmetry-related bond proxies are not handled by this "
            "Cartesian, no-symmetry selection")
      restraint_groups.extend((simple_bonds, geometry.angle_proxies))
    if level >= 3:
      restraint_groups.append(geometry.dihedral_proxies)
    planes = [tuple(p.i_seqs) for p in geometry.planarity_proxies]
    planes_by_atom = {}
    for plane_id, atoms in enumerate(planes):
      for i in atoms:
        planes_by_atom.setdefault(i, []).append(plane_id)
    def complete_planes():
      queue = deque(selected)
      visited_planes = set()
      while queue:
        atom = queue.popleft()
        for plane_id in planes_by_atom.get(atom, ()):
          if plane_id in visited_planes: continue
          visited_planes.add(plane_id)
          for i in planes[plane_id]:
            if i not in subset and i not in selected:
              selected.add(i)
              queue.append(i)
    if level == 1:
      complete_planes()
    else:
      for _ in range(passes):
        # Only atoms present at the start of this pass seed
        # restraint expansion.
        seeds = selected.copy()
        for proxies in restraint_groups:
          if proxies is None: continue
          for proxy in proxies:
            atoms = set(proxy.i_seqs)
            if atoms & seeds:
              selected.update(atoms - subset)
        complete_planes()
    return make_result(selected)

  def select(self, selection, exclude_flags=False):
    # what about 3 types of NCS and self._master_sel?
    # XXX ignores IAS
    if isinstance(selection, flex.size_t) or isinstance(selection, flex.int):
      selection = flex.bool(self.get_number_of_atoms(), selection)
    #
    SAVE_scatering_table = None
    if self._xray_structure is not None:
      SAVE_scatering_table = self._xray_structure.get_scattering_table()
    #
    new_pdb_hierarchy = self._pdb_hierarchy.select(selection, copy_atoms=True)
    sdi = self.scattering_dict_info
    new_refinement_flags = None
    if(self.refinement_flags is not None and not exclude_flags):
      new_refinement_flags = self.refinement_flags.select_detached(
        selection = selection)
    new_restraints_manager = None
    if(self.restraints_manager is not None):
      new_restraints_manager = self.restraints_manager.select(selection = selection)
      # XXX is it necessary ?
      # YYY yes, this keeps pair_proxies initialized and available, e.g. for
      # extracting info used in .geo files.
      new_restraints_manager.geometry.pair_proxies(
          sites_cart = self.get_sites_cart().select(selection))
    new_shift_cart = deepcopy(self._shift_cart)
    new_unit_cell_crystal_symmetry = deepcopy(self._unit_cell_crystal_symmetry)
    new_riding_h_manager = None
    if self.riding_h_manager is not None:
      new_riding_h_manager = self.riding_h_manager.select(selection)
    xrs_new = None
    if(self._xray_structure is not None):
      xrs_new = self.get_xray_structure().select(selection)
    sel_tls = self.tls_groups
    if self.tls_groups is not None:
      sel_tls = self.tls_groups.select(selection, self.get_number_of_atoms())
    new = manager(
      model_input                = None,
      crystal_symmetry           = self._crystal_symmetry,
      restraint_objects          = self._restraint_objects,
      monomer_parameters         = self._monomer_parameters,
      stop_for_unknowns          = self._stop_for_unknowns,
      expand_with_mtrix          = False,
      pdb_hierarchy              = new_pdb_hierarchy,
      log                        = self.log)
    new.restraints_manager = new_restraints_manager
    new._xray_structure    = xrs_new
    if self.rsm is not None and new_restraints_manager is not None:
      new.rsm = self.rsm.select(selection = selection, model = new)
    new.tls_groups = sel_tls
    new._model_number = self._model_number
    new._info = deepcopy(self._info)

    if new_riding_h_manager is not None:
      new.riding_h_manager = new_riding_h_manager
    new_xrs = new.get_xray_structure()
    if new_xrs is not None:
      new_xrs.scattering_type_registry()
    new.set_refinement_flags(new_refinement_flags)
    new.scattering_dict_info = sdi
    new._update_has_hd()
    # selecting anomalous_scatterer_groups one by one because they are simple list!
    new_anom_groups = []
    for an_gr in self._anomalous_scatterer_groups:
      new_an_gr = an_gr.select(selection)
      if new_an_gr.iselection.size() > 0:
        new_anom_groups.append(new_an_gr)
    new.set_anomalous_scatterer_groups(new_anom_groups)
    new._shift_cart = new_shift_cart
    new._unit_cell_crystal_symmetry = new_unit_cell_crystal_symmetry
    if self.ncs_constraints_present():
      new_ncs_groups = self._ncs_groups.select(selection)
      new._ncs_groups = new_ncs_groups
    new._update_master_sel()
    new._mon_lib_srv = self._mon_lib_srv
    new._ener_lib = self._ener_lib
    new._original_model_format = self._original_model_format
    new._has_all_hydrogens = self._has_all_hydrogens # checked when used
    if self._ss_annotation is not None:
      new_ss_annotation = self._ss_annotation.deep_copy()
      if not selection.all_eq(True):
        new_ss_annotation.remove_elements_losing_residues(
          hierarchy=self._pdb_hierarchy, selection=selection)
      new.set_ss_annotation(new_ss_annotation)
    if hasattr(self, '_type_h_bonds') and len(self._type_h_bonds)==len(selection):
      new._type_energies = self._type_energies.select(selection)
      new._type_h_bonds = self._type_h_bonds.select(selection)
    if(SAVE_scatering_table is not None and
       SAVE_scatering_table in known_scattering_tables):
      # d_min matters: "n_gaussian" at d_min=None, 1 or 3 are three different
      # tables. sdi (propagated above) remembers the d_min the table was set
      # up with, so restore the table with it.
      new.setup_scattering_dictionaries(
        scattering_table = SAVE_scatering_table,
        d_min            = None if sdi is None else sdi.d_min)
    return new

  def number_of_ordered_solvent_molecules(self):
    return self.solvent_selection().count(True)

  def show_groups(self, rigid_body = None, tls = None,
                        out = None, text="Information about rigid groups"):
    global time_model_show
    timer = user_plus_sys_time()
    # Decide automatically based on available data
    if(rigid_body is None and self.refinement_flags is not None and
       self.refinement_flags.rigid_body and tls is None):
     rigid_body = True
    #
    selections = None
    if(rigid_body is not None):
       selections = self.refinement_flags.sites_rigid_body
    if(tls is not None): selections = self.refinement_flags.adp_tls
    if(self.refinement_flags.sites_rigid_body is None and
                                 self.refinement_flags.adp_tls is None): return
    if(selections is None): return
    if (out is None): out = sys.stdout
    print(file=out)
    line_len = len("| "+text+"|")
    fill_len = 80 - line_len-1
    upper_line = "|-"+text+"-"*(fill_len)+"|"
    print(upper_line, file=out)
    next = "| Total number of atoms = %-6d  Number of rigid groups = %-3d                |"
    natoms_total = self._xray_structure.scatterers().size()
    print(next % (natoms_total, len(selections)), file=out)
    print("| group: start point:                        end point:                       |", file=out)
    print("|               x      B  atom  residue  <>        x      B  atom  residue    |", file=out)
    next = "| %5d: %8.3f %6.2f %5s %3s %5s <> %8.3f %6.2f %5s %3s %5s   |"
    sites = self._xray_structure.sites_cart()
    b_isos = self._xray_structure.extract_u_iso_or_u_equiv() * math.pi**2*8
    atoms = self.get_hierarchy().atoms()
    for i_seq, selection in enumerate(selections):
      if (isinstance(selection, flex.bool)):
        i_selection = selection.iselection()
      else:
        i_selection = selection
      start = i_selection[0]
      final = i_selection[i_selection.size()-1]
      first = atoms[start]
      last  = atoms[final]
      first_ag = first.parent()
      first_rg = first_ag.parent()
      last_ag = last.parent()
      last_rg = last_ag.parent()
      print(next % (i_seq+1,
        sites[start][0], b_isos[start],
          first.name, first_ag.resname, first_rg.resid(),
        sites[final][0], b_isos[final],
          last.name, last_ag.resname, last_rg.resid()), file=out)
    print("|"+"-"*77+"|", file=out)
    print(file=out)
    out.flush()
    time_model_show += timer.elapsed()

  def remove_alternative_conformations(self, always_keep_one_conformer, altloc_to_keep=None):
    """
    Remove alternative conformations from the hierarchy in place. If atoms
    are removed or change their order, the model is reset as by
    reset_after_changing_hierarchy(): restraints are unset, call process()
    if needed.

    Returns
    -------
    int
        The number of atoms removed.
    """
    n_old_atoms = self.get_number_of_atoms()
    self._pdb_hierarchy.remove_alt_confs(
        always_keep_one_conformer=always_keep_one_conformer,
        altloc_to_keep=altloc_to_keep)
    self._pdb_hierarchy.sort_atoms_in_place()
    i_seqs = self._pdb_hierarchy.atoms().extract_i_seq()
    if(i_seqs.all_eq(flex.size_t_range(n_old_atoms))):
      # the same atoms in the same order: only labels can have changed
      self._pdb_hierarchy.atoms_reset_serial()
      self.update_xrs()
      self._atom_selection_cache = None
    else:
      self.reset_after_changing_hierarchy()
    return n_old_atoms - self.get_number_of_atoms()

  def remove_solvent(self):
    return self.select(selection = ~self.solvent_selection())

  def complete_altlocs(self, check_only=False, log=None):
    """
    Make alternative conformations of residues complete by sharing or
    copying atoms between conformers (see
    iotbx.pdb.hierarchy.root.complete_altlocs() for the rules).

    If anything is changed, serial numbers are reset and restraints are
    unset (call process() if needed). With check_only the model is not
    changed and only the findings are returned. Report lines are printed to
    log if given.

    Returns libtbx.group_args with fields: shared, copied, truncated,
    inconsistent, changed (bool), see the hierarchy method.

    Raises Sorry if the hierarchy cannot be completed (as the hierarchy
    method does).
    """
    result = self._pdb_hierarchy.complete_altlocs(
      check_only=check_only, log=log)
    if(result.changed):
      self._pdb_hierarchy.atoms().reset_serial()
      self.reset_after_changing_hierarchy()
    return result

  def add_terminal_oxt(self, peptide_bond_cutoff=2.0, log=None):
    """
    Add C-terminal OXT atom to each protein chain end that does not have it.

    Chain end is the last amino-acid residue of a chain, or the last residue
    before a break in polypeptide chain: next residue is not an amino acid or
    is not peptide-bonded (C(i)-N(i+1) distance >= peptide_bond_cutoff).
    No OXT if C is already bonded (within peptide_bond_cutoff) to a heavy atom
    of another residue or a symmetry mate of it, when the model has a unit
    cell: caps (NH2, NME), cyclic peptides, links. The C's own residue is not
    a bond, mates too (disorder across an axis), but for a mate of its N: a
    cyclic peptide with one residue per asymmetric unit.

    OXT is placed in CA-C-O plane at 1.231 A from C, symmetrically to O, and
    inherits altloc, occupancy and B from O. Residues missing C, CA or O are
    skipped. Alternative conformations are handled per conformer.
    Hierarchy is changed: restraints are unset, call process() if needed.

    Returns number of added atoms.
    """
    get_class = iotbx.pdb.common_residue_names_get_class
    aa_classes = ["common_amino_acid", "modified_amino_acid", "d_amino_acid"]
    def is_amino_acid(rg):
      for ag in rg.atom_groups():
        if get_class(name=ag.resname) in aa_classes: return True
      return False
    def is_peptide_bonded(rg1, rg2):
      for c in rg1.atoms():
        if c.name.strip() != "C": continue
        for n in rg2.atoms():
          if n.name.strip() != "N": continue
          if c.distance(n) < peptide_bond_cutoff: return True
      return False
    # Find where to add, then add (do not change hierarchy while iterating)
    to_add = []
    for model in self._pdb_hierarchy.models():
      # chain objects with same id that follow each other form one chain
      rgs = []
      for chain in model.chains():
        for rg in chain.residue_groups():
          rgs.append((chain.id, rg))
      heavy = [a for a in model.atoms()
               if a.element.strip().upper() not in ["H", "D"]]
      ends = []
      for i, (chain_id, rg) in enumerate(rgs):
        if not is_amino_acid(rg): continue
        if i+1 < len(rgs):
          next_chain_id, next_rg = rgs[i+1]
          if(next_chain_id == chain_id and is_amino_acid(next_rg) and
             is_peptide_bonded(rg, next_rg)): continue
        for conformer in rg.conformers():
          atoms = {}
          for a in conformer.only_residue().atoms():
            atoms[a.name.strip()] = a
          if "OXT" in atoms: continue
          c, ca, o = [atoms.get(name) for name in ["C", "CA", "O"]]
          if None in [c, ca, o]: continue
          ends.append((rg, c, ca, o))
      # C bonded to a heavy atom of another residue or a mate of it (a peptide
      # closed across symmetry), or to a mate of its own N: not a chain end
      sites = flex.vec3_double([c.xyz for rg, c, ca, o in ends])
      sites.extend(flex.vec3_double([a.xyz for a in heavy]))
      bonded = set()
      for k, j, rt, d in crystal.pairs_within(sites, peptide_bond_cutoff,
          self.crystal_symmetry(), i_seqs=range(len(ends))):
        if j < len(ends): continue
        a = heavy[j - len(ends)]
        if (a.parent().parent().memory_id() == ends[k][0].memory_id() and
            (rt.is_unit_mx() or a.name.strip() != "N")):
          continue
        bonded.add(k)
      for k, (rg, c, ca, o) in enumerate(ends):
        if k in bonded: continue
        c_xyz = matrix.col(c.xyz)
        u_ca = (matrix.col(ca.xyz) - c_xyz).normalize()
        u_o  = (matrix.col(o.xyz)  - c_xyz).normalize()
        xyz = c_xyz - 1.231 * (u_ca + u_o).normalize()
        to_add.append((o, xyz))
    n_added = 0
    for o, xyz in to_add:
      ag = o.parent()
      if ag.get_atom("OXT") is not None: continue # shared by conformers
      oxt = iotbx.pdb.hierarchy.atom()
      oxt.set_name(" OXT")
      oxt.set_element(" O")
      oxt.set_xyz(xyz)
      oxt.set_occ(o.occ)
      oxt.set_b(o.b)
      oxt.set_segid(o.segid)
      oxt.hetero = o.hetero
      if o.uij_is_defined(): oxt.set_uij(o.uij)
      ag.append_atom(oxt)
      n_added += 1
      if log is not None:
        print("Added OXT to %s" % ag.id_str(), file=log)
    if n_added > 0:
      self.reset_after_changing_hierarchy()
    return n_added

  def add_terminal_op3(self, bond_cutoff=2.0, log=None):
    """
    Add OP3 to the phosphate of each nucleic-acid 5' end that lacks it.

    A 5' end is a nucleotide whose P is not bonded (within bond_cutoff) to a
    heavy atom of another residue, or of a symmetry mate of one when the
    model has a unit cell: the O3' of the previous nucleotide, a link, a
    cap. A deposited 5' phosphate usually has P, OP1 and OP2 only; without
    OP3 the P lacks a substituent that neither capping nor a QM calculation
    can supply with an H (a P-H is a phosphonate). OP3 completes the
    tetrahedron: 1.48 A from P opposite the mean of the P-O5', P-OP1 and
    P-OP2 directions, with the altloc, occupancy and B of OP2. Residues
    missing P, O5', OP1 or OP2 are skipped, as is a P whose three oxygens
    are coplanar with it. Alternative conformations are handled per
    conformer. Hierarchy is changed: restraints are unset, call process()
    if needed.

    Returns number of added atoms.
    """
    get_class = iotbx.pdb.common_residue_names_get_class
    na_classes = ["common_rna_dna", "modified_rna_dna", "ccp4_mon_lib_rna_dna"]
    def is_nucleic_acid(rg):
      for ag in rg.atom_groups():
        if get_class(name=ag.resname) in na_classes: return True
      return False
    to_add = []
    for model in self._pdb_hierarchy.models():
      heavy = [a for a in model.atoms()
               if a.element.strip().upper() not in ["H", "D"]]
      ends = []
      for chain in model.chains():
        for rg in chain.residue_groups():
          if not is_nucleic_acid(rg): continue
          for conformer in rg.conformers():
            atoms = {}
            for a in conformer.only_residue().atoms():
              atoms[a.name.strip()] = a
            if "OP3" in atoms: continue
            p, o5, op1, op2 = [atoms.get(name)
                               for name in ["P", "O5'", "OP1", "OP2"]]
            if None in [p, o5, op1, op2]: continue
            ends.append((rg, p, o5, op1, op2))
      # P bonded to a heavy atom of another residue, or of a mate of one:
      # not a 5' end. The P's own residue is not a bond, mates of it too
      sites = flex.vec3_double([p.xyz for rg, p, o5, op1, op2 in ends])
      sites.extend(flex.vec3_double([a.xyz for a in heavy]))
      bonded = set()
      for k, j, rt, d in crystal.pairs_within(sites, bond_cutoff,
          self.crystal_symmetry(), i_seqs=range(len(ends))):
        if j < len(ends): continue
        a = heavy[j - len(ends)]
        if a.parent().parent().memory_id() == ends[k][0].memory_id():
          continue
        bonded.add(k)
      for k, (rg, p, o5, op1, op2) in enumerate(ends):
        if k in bonded: continue
        p_xyz = matrix.col(p.xyz)
        v = matrix.col((0, 0, 0))
        for o in (o5, op1, op2):
          v += (matrix.col(o.xyz) - p_xyz).normalize()
        if v.length() < 0.1: continue # the three O coplanar with P
        to_add.append((op2, p_xyz - 1.48 * v.normalize()))
    n_added = 0
    for op2, xyz in to_add:
      ag = op2.parent()
      if ag.get_atom("OP3") is not None: continue # shared by conformers
      op3 = iotbx.pdb.hierarchy.atom()
      op3.set_name(" OP3")
      op3.set_element(" O")
      op3.set_xyz(xyz)
      op3.set_occ(op2.occ)
      op3.set_b(op2.b)
      op3.set_segid(op2.segid)
      op3.hetero = op2.hetero
      if op2.uij_is_defined(): op3.set_uij(op2.uij)
      ag.append_atom(op3)
      n_added += 1
      if log is not None:
        print("Added OP3 to %s" % ag.id_str(), file=log)
    if n_added > 0:
      self.reset_after_changing_hierarchy()
    return n_added

  def label_water_alternates(self, distance_cutoff=2.2, log=None):
    """
    Give altloc labels to the unlabelled partial-occupancy alternates
    around waters (iotbx.pdb.water_altlocs: two waters, a water and a
    uniformly partial ligand, a water and one conformer of a split residue,
    within distance_cutoff). Labels only: coordinates, occupancies and B
    factors are unchanged, so the scattering is. Hierarchy changed when
    anything was labelled: restraints are unset, call process() if needed.

    Returns the water_altlocs.run() result (n_labelled, labelled, manual).
    """
    from iotbx.pdb import water_altlocs
    result = water_altlocs.run(self._pdb_hierarchy, self.crystal_symmetry(),
      distance_cutoff=distance_cutoff)
    if log is not None:
      for label, altloc in result.labelled:
        print("Labelled %s as altloc %s" % (label, altloc), file=log)
      for line in result.manual:
        print("Not labelled: %s" % line, file=log)
    if result.n_labelled > 0:
      self.reset_after_changing_hierarchy()
    return result

  def remove_hydrogens(self):
    if self.has_hd():
      noh_selection = self.selection("not (element H or element D)")
      return self.select(noh_selection)
    else:
      return self.deep_copy()

  def show_occupancy_statistics(self, out=None, text=""):
    global time_model_show
    timer = user_plus_sys_time()
    # XXX make this more complete and smart
    if(out is None): out = sys.stdout
    print("|-"+text+"-"*(80 - len("| "+text+"|") - 1)+"|", file=out)
    occ = self._xray_structure.scatterers().extract_occupancies()
    # this needs to stay the same size - mask out HD selection
    less_than_zero = (occ < 0.0)
    occ_min = flex.min(occ)
    occ_max = flex.max(occ)
    n_zeros = (occ < 0.1).count(True)
    percent_small = n_zeros * 100. / occ.size()
    n_large = (occ > 2.0).count(True)
    if(percent_small > 30.0):
       print("| *** WARNING: more than 30 % of atoms with small occupancy (< 0.1)       *** |", file=out)
    if(n_large > 0):
       print("| *** WARNING: there are some atoms with large occupancy (> 2.0) ***          |", file=out)
    if(abs(occ_max-occ_min) >= 0.01):
       print("| occupancies: max = %-6.2f min = %-6.2f number of "\
                     "occupancies < 0.1 = %-6d |"%(occ_max,occ_min,n_zeros), file=out)
    else:
       print("| occupancies: max = %-6.2f min = %-6.2f number of "\
                     "occupancies < 0.1 = %-6d |"%(occ_max,occ_min,n_zeros), file=out)
    print("|"+"-"*77+"|", file=out)
    out.flush()
    time_model_show += timer.elapsed()

  def _append_pdb_atoms(self,
      new_xray_structure,
      atom_names,
      residue_names,
      chain_id,
      conformer_indices=None,
      segids=None,
      i_seq_start=0,
      reset_labels=False):
    """ Add atoms from new_xray_structure to the model in place."""
    assert (len(atom_names) == len(residue_names) ==
            len(new_xray_structure.scatterers()))
    assert (segids is None) or (len(segids) == len(atom_names))
    pdb_model = self._pdb_hierarchy.only_model()
    new_chain = iotbx.pdb.hierarchy.chain(id=chain_id)
    orth = new_xray_structure.unit_cell().orthogonalize
    n_seq = self.size()
    i_seq = i_seq_start
    for j_seq, sc in enumerate(new_xray_structure.scatterers()):
      i_seq += 1
      altloc=""
      if conformer_indices is not None:
        ci = conformer_indices.conformer_indices[j_seq]
        cm = conformer_indices.index_altloc_mapping
        if not ci in cm.values() and ci==0: altloc = ""
        else:
          altloc = list(cm.keys())[list(cm.values()).index(ci)]
      element, charge = sc.element_and_charge_symbols()
      new_atom = (iotbx.pdb.hierarchy.atom()
        .set_serial(new_serial=iotbx.pdb.hy36encode(width=5, value=n_seq+i_seq))
        .set_name(new_name=atom_names[j_seq])
        .set_xyz(new_xyz=orth(sc.site))
        .set_occ(new_occ=sc.occupancy)
        .set_b(new_b=adptbx.u_as_b(sc.u_iso))
        .set_element(element)
        .set_charge(charge)
        .set_hetero(new_hetero=True))
      if (segids is not None):
        new_atom.segid = segids[j_seq]
      new_atom_group = iotbx.pdb.hierarchy.atom_group(altloc=altloc,
        resname=residue_names[j_seq])
      new_atom_group.append_atom(atom=new_atom)
      new_residue_group = iotbx.pdb.hierarchy.residue_group(
        resseq=iotbx.pdb.resseq_encode(value=i_seq), icode=" ")
      new_residue_group.append_atom_group(atom_group=new_atom_group)
      new_chain.append_residue_group(residue_group=new_residue_group)
    if (new_chain.residue_groups_size() != 0):
      pdb_model.append_chain(chain=new_chain)
    self._update_atom_selection_cache()
    # This deep_copy here for the following reason:
    # sometimes (particualrly in IAS refinement), after update_atom_selection_cache()
    # part of the model atoms loose their parent(). Not clear why.
    # deep_copy seems to help with it.
    self._pdb_hierarchy = self._pdb_hierarchy.deep_copy()
    self.get_hierarchy().atoms().reset_i_seq()
    if (reset_labels):
      self._sync_xrs_labels()
    self.unset_processed_pdb_file()

  def _sync_xrs_labels(self):
    for sc, atom in zip(self.get_xray_structure().scatterers(), self.get_hierarchy().atoms()):
      sc.label = atom.id_str()

  def add_solvent(
      self,
      solvent_xray_structure = None,
      sites_frac             = None,
      refine_occupancies     = None,
      atom_name              = "O",
      residue_name           = "HOH",
      chain_id               = "S",
      refine_adp             = "isotropic"):
    assert [solvent_xray_structure, sites_frac].count(None) == 1
    if sites_frac is None:
      sites_frac = solvent_xray_structure.sites_frac()
    import mmtbx.solvent.ordered_solvent as osm
    params = osm.master_params().extract()
    params.output_residue_name = residue_name
    params.output_atom_name    = atom_name
    params.refine_occupancies  = refine_occupancies
    osm.add_solvent_to_model_inplace(
      sites    = sites_frac,
      model    = self,
      params   = params,
      chain_id = chain_id)

  def convert_atom(self,
      i_seq,
      scattering_type,
      atom_name,
      element,
      charge,
      residue_name,
      initial_occupancy=None,
      initial_b_iso=None,
      segid=None,
      refine_occupancies=True,
      refine_adp = None):
    """
    Convert a single atom (usually water) to a different type, including
    adjustment of the xray structure and geometry restraints.
    """
    atom = self.get_hierarchy().atoms()[i_seq]
    atom.name = atom_name
    atom.element = "%2s" % element.strip()
    assert (atom.element.strip() == element)
    if (charge != 0):
      symbol = "+"
      if (charge < 0) : symbol = "-"
      atom.charge = str(abs(charge)) + symbol
    else :
      atom.charge = ""
    atom.parent().resname = residue_name
    if (segid is not None):
      assert (len(segid) <= 4)
      atom.segid = segid
    scatterer = self._xray_structure.scatterers()[i_seq]
    scatterer.scattering_type = scattering_type
    label = atom.id_str()
    all_labels = [ s.label for s in self._xray_structure.scatterers() ]
    while (label in all_labels):
      rg = atom.parent().parent()
      resseq = rg.resseq_as_int()
      rg.resseq = "%4d" % (resseq + 1)
      label = atom.id_str()
    # scatterer.label = atom.id_str() # will be done below for whole xrs
    if (initial_occupancy is not None):
      # XXX preserve partial occupancies on special positions
      if (scatterer.occupancy != 1.0):
        initial_occupancy = scatterer.occupancy
      scatterer.occupancy = initial_occupancy
      atom.occ = initial_occupancy
    if (initial_b_iso is not None):
      atom.b = initial_b_iso
      scatterer.u_iso = adptbx.b_as_u(initial_b_iso)
    atom_selection = flex.size_t([i_seq])
    if(refine_adp == "isotropic"):
      scatterer.convert_to_isotropic(unit_cell=self._xray_structure.unit_cell())
      if ((self.refinement_flags is not None) and
          (self.refinement_flags.adp_individual_iso is not None)):
        self.refinement_flags.adp_individual_iso.set_selected(atom_selection,
          True)
        if (self.refinement_flags.adp_individual_aniso is not None):
          self.refinement_flags.adp_individual_aniso.set_selected(
            atom_selection, False)
    elif(refine_adp == "anisotropic"):
      scatterer.convert_to_anisotropic(
        unit_cell=self._xray_structure.unit_cell())
      if ((self.refinement_flags is not None) and
          (self.refinement_flags.adp_individual_aniso is not None)):
        self.refinement_flags.adp_individual_aniso.set_selected(atom_selection,
          True)
        if (self.refinement_flags.adp_individual_iso is not None):
          self.refinement_flags.adp_individual_iso.set_selected(atom_selection,
            False)
    if ((self.refinement_flags is not None) and
        (self.refinement_flags.sites_individual is not None)):
      self.refinement_flags.sites_individual.set_selected(atom_selection, True)
    if ((self.refinement_flags is not None) and
        (self.refinement_flags.s_occupancies is not None)):
      flagged = False
      for occgroup in self.refinement_flags.s_occupancies:
        for occsel in occgroup :
          if (i_seq in occsel):
            flagged = True
            break
      if (not flagged):
        self.refinement_flags.s_occupancies.append([atom_selection])
    self.restraints_manager.geometry.update_atom_nonbonded_type(
      i_seq=i_seq,
      nonbonded_type=element,
      charge=charge)
    self._xray_structure.discard_scattering_type_registry()
    assert self.size() == self._xray_structure.scatterers().size()
    self._sync_xrs_labels()
    self.set_xray_structure(self._xray_structure)
    self.get_hierarchy().atoms().reset_i_seq()
    self._update_atom_selection_cache()
    return atom

  def scale_adp(self, scale_max, scale_min):
    b_isos = self._xray_structure.extract_u_iso_or_u_equiv() * math.pi**2*8
    b_isos_mean = flex.mean(b_isos)
    max_b_iso = b_isos_mean * scale_max
    min_b_iso = b_isos_mean / scale_min
    sel_outliers_max = b_isos > max_b_iso
    sel_outliers_min = b_isos < min_b_iso
    b_isos.set_selected(sel_outliers_max, max_b_iso)
    b_isos.set_selected(sel_outliers_min, min_b_iso)
    self.set_b_iso(values = b_isos)

  def get_model_statistics_info(self,
      fmodel_x            = None,
      fmodel_n            = None,
      refinement_params   = None,
      geometry_statistics = None):
    """
    geometry_statistics: object already evaluated for this model (result of
      self.geometry_statistics()), to avoid evaluating it once more.
    """
    if self.model_statistics_info is None:
      self.model_statistics_info = mmtbx.model.statistics.info(
          model             = self,
          fmodel_x          = fmodel_x,
          fmodel_n          = fmodel_n,
          refinement_params = refinement_params,
          geometry          = geometry_statistics)
    return self.model_statistics_info

  def composition(self):
    return mmtbx.model.statistics.composition(
      pdb_hierarchy = self.get_hierarchy())

  def is_neutron(self):
    return self.get_xray_structure().scattering_type_registry().last_table() \
      == "neutron"

  def geometry_statistics(self,
                          use_hydrogens=None,
                          fast_clash=True,
                          condensed_probe=True,
                          nproc=1):
    """
    nproc > 1: validation (clashscore, Ramachandran plot, rotamers, ...) is
    evaluated now, its parts in parallel; otherwise when it is asked for.
    use_hydrogens=None: H are left out if they ride or the scattering table
    is for X-rays or electrons. Under reduce2 the clashscore is then that of
    the model's H if has_all_hydrogens() and their bond lengths are neutron
    ones with the neutron table, X-ray ones with any other table (the
    electron one too); otherwise, and with use_hydrogens=False, H are placed
    for it.
    """
    scattering_table = \
        self.get_xray_structure().scattering_type_registry().last_table()
    rm = self.restraints_manager
    if(rm is None): return None
    if(self.use_ias):
      ias_selection = self.get_ias_selection()
      m = manager(
        model_input        = None,
        pdb_hierarchy      = self.get_hierarchy().select(~ias_selection),
        crystal_symmetry   = self.crystal_symmetry(),
        restraint_objects  = self._restraint_objects,
        monomer_parameters = self._monomer_parameters,
        log                = null_out())
      m.setup_scattering_dictionaries(
        scattering_table = scattering_table,
        d_min            = self.get_scattering_table_d_min())
      m.process(make_restraints=True,
        pdb_interpretation_params = self.get_current_pdb_interpretation_params())
    else:
      m = self.deep_copy()
    m.get_hierarchy().atoms().reset_i_seq()
    hd_selection = m.get_hd_selection()
    has_hd = hd_selection.count(True) > 0 # nothing to remove otherwise
    if(use_hydrogens==False and has_hd):
      not_hd_sel = ~hd_selection
      m = m.select(not_hd_sel)
    h_in_statistics = True
    if(use_hydrogens is None and has_hd):
      if(self.riding_h_manager is not None or
         scattering_table in ["n_gaussian","wk1995", "it1992", "electron"]):
        own_hd = (not mmtbx.hydrogens.use_old_reduce() and
          self.has_hd_at_neutron_distances() == self.is_neutron())
        if(own_hd):
          try: own_hd = self.has_all_hydrogens()
          except Sorry: own_hd = False # model cannot be interpreted again
        if(own_hd):
          h_in_statistics = False # removed there, kept for the clashscore
        else:
          not_hd_sel = ~hd_selection
          m = m.select(not_hd_sel, exclude_flags=True)
    result = mmtbx.model.statistics.geometry(
      model           = m,
      fast_clash      = fast_clash,
      condensed_probe = condensed_probe,
      use_hydrogens   = h_in_statistics)
    result.compute_in_parallel(nproc = nproc)
    return result

  def occupancy_statistics(self):
    return mmtbx.model.statistics.occupancy(
      hierarchy = self.get_hierarchy())

  def adp_statistics(self, use_z_scores=False):
    rm = self.restraints_manager
    if(self.ias_manager is not None):
      rm = None
    return mmtbx.model.statistics.adp(
      pdb_hierarchy               = self.get_hierarchy(),
      xray_structure              = self.get_xray_structure(),
      use_hydrogens               = False, #XXX
      geometry_restraints_manager = rm,
      use_z_scores                = use_z_scores)

  def show_adp_statistics(self,
                          out,
                          prefix         = "",
                          padded         = False,
                          pdb_deposition = False):
    self.adp_statistics().show(log = out, prefix = prefix)

  def energies_adp(self, iso_restraints, compute_gradients, use_hd):
    if self.restraints_manager is None: return None
    assert self.refinement_flags is not None
    if iso_restraints is None:
      import mmtbx.refinement.adp_refinement
      iso_restraints = mmtbx.refinement.adp_refinement.\
        adp_restraints_master_params.extract().iso
    xrs = self._xray_structure
    sel_ = xrs.use_u_iso() | xrs.use_u_aniso()
    selection = sel_
    ias_selection = self.get_ias_selection()
    if(ias_selection is not None and ias_selection.count(True) > 0):
      selection = sel_.set_selected(ias_selection, False)
    n_aniso = 0
    if(self.refinement_flags.adp_individual_aniso is not None):
      n_aniso = self.refinement_flags.adp_individual_aniso.count(True)
    if(n_aniso == 0):
      energies_adp_iso = self.restraints_manager.energies_adp_iso(
        xray_structure    = xrs,
        parameters        = iso_restraints,
        use_u_local_only  = iso_restraints.use_u_local_only,
        use_hd            = use_hd,
        compute_gradients = compute_gradients)
      target = energies_adp_iso.target
      number_of_restraints = energies_adp_iso.number_of_restraints
    else:
      energies_adp_aniso = self.restraints_manager.energies_adp_aniso(
        xray_structure    = xrs,
        compute_gradients = compute_gradients,
        selection         = selection,
        use_hd            = use_hd)
      target = energies_adp_aniso.target
      number_of_restraints = energies_adp_aniso.number_of_restraints
    u_iso_gradients = None
    u_aniso_gradients = None
    if(compute_gradients):
      if(n_aniso == 0):
        u_iso_gradients = energies_adp_iso.gradients
      else:
        u_aniso_gradients = energies_adp_aniso.gradients_aniso_star
        u_iso_gradients = energies_adp_aniso.gradients_iso
    class result(object):
      def __init__(self):
        self.target = target
        self.number_of_restraints = number_of_restraints
        self.u_iso_gradients = u_iso_gradients
        self.u_aniso_gradients = u_aniso_gradients
    return result()

  def is_inside_working_cell(self):
    """
      Return True if all fractional coordinates are inside (0,1)
    """
    sites_frac = self.get_sites_frac()
    min_value=flex.double(sites_frac.min()).min_max_mean().min
    max_value=flex.double(sites_frac.max()).min_max_mean().max
    if min_value >= 0 and max_value <= 1:
      return True
    else:
      return False

  def merge_other_models(self, other_list):
    """
    Merge list of other (model objects) in with this one
    Requirements:  other models must have same number of PDB 'model' objects and
      there must be no duplicate chain/residue combinations

    parameters:
      other_list:  model objects to merge
    """
    if not other_list:
      return
    for other in other_list:
      self.merge_other_model(other, skip_check = True)

    # Make sure that we have no duplicate atoms by creating grm
    try:
      self.process()
    except Exception as e:
      raise Sorry("Unable to merge models:\n%s" %(str(e)))

    return self

  def merge_other_model(self, other, skip_check = False):
    """
    Merge other (another model object) in with this one
    Requirements:  other model must have same number of PDB 'model' objects and
      there must be no duplicate chain/residue combinations

    parameters:
      other:  model object to merge
      skip_check:  skip creating grm to check result
    """
    if not other:
      return

    ph = self.get_hierarchy()
    other_ph = other.get_hierarchy()

    if len(list(ph.models())) != len(list(other_ph.models())):
      raise Sorry("Cannot merge models that have differing numbers of"+
        " PDB 'model' entries")

    for m_model, other_m_model in zip(ph.models(), other_ph.models()):
      for chain in other_m_model.chains():
        new_chain = chain.detached_copy()
        m_model.append_chain(new_chain)
    self.reset_after_changing_hierarchy()

    # Make sure that we have no duplicate atoms by creating grm
    try:
      self.process()
    except Exception as e:
      raise Sorry("Unable to merge models:\n%s" %(str(e)))

    return self

  def is_same_model(self, other):
    """
    Return True if models are the same, False otherwise.
    XXX Can be endlessly fortified.
    """
    f0 = self.size() == other.size()
    f1 = self.get_hierarchy().is_similar_hierarchy(other.get_hierarchy())
    f2 = self.get_xray_structure().is_similar(other.get_xray_structure())
    x1 = self.get_hierarchy().extract_xray_structure(
      crystal_symmetry = self.crystal_symmetry())
    x2 = other.get_hierarchy().extract_xray_structure(
      crystal_symmetry = other.crystal_symmetry())
    f3 = x1.is_similar(x2)
    f = list(set([f0,f1,f2,f3]))
    return len(f)==1 and f[0]

  def set_refine_individual_sites(self, selection = None):
    self._xray_structure.scatterers().flags_set_grads(state=False)
    if(selection is None):
      if(self.refinement_flags is not None):
        selection = self.refinement_flags.sites_individual
    if(selection is not None):
      self._xray_structure.scatterers().flags_set_grad_site(
        iselection = selection.iselection())

  def set_refine_individual_adp(self, selection_iso = None,
                                      selection_aniso = None):
    self._xray_structure.scatterers().flags_set_grads(state=False)
    if(selection_iso is None):
      selection_iso = self.refinement_flags.adp_individual_iso
    if(selection_iso is not None):
      self._xray_structure.scatterers().flags_set_grad_u_iso(
        iselection = selection_iso.iselection())
    if(selection_aniso is None):
      selection_aniso = self.refinement_flags.adp_individual_aniso
    if(selection_aniso is not None):
      self._xray_structure.scatterers().flags_set_grad_u_aniso(
        iselection = selection_aniso.iselection())

  def as_model_manager_each_chain(self):
    """ return a list of model_managers, one corresponding to each chain
      in this model manager.  Only include chains from first model """
    list_of_managers = []
    for model in self.get_hierarchy().models()[:1]:
      for chain in model.chains():
        new_m = chain.as_new_hierarchy(
         ).as_model_manager(self.crystal_symmetry(),
         unit_cell_crystal_symmetry = self.unit_cell_crystal_symmetry(),
         shift_cart = self.shift_cart())
        new_m.set_info(self.info().copy()) # note this is shallow copy
        new_m.add_remark('Chain %s extracted' %(chain.id))
        list_of_managers.append(new_m)
    return list_of_managers

  def as_map_model_manager(self, map_manager = None,
    create_model_map = False, resolution = None):
   """ Return a map_model_manager containing this model
     (and optional map_manager)
    Note that a map_manager is required for most functions of the
    map_model_manager.  You can generate a map_manager with
    create_model_map = True and setting resolution
   """

   from iotbx.map_model_manager import map_model_manager
   mmm = map_model_manager(model = self, map_manager = map_manager)
   if create_model_map:
     assert resolution is not None
     mmm.set_resolution(resolution)
     mmm.generate_map()
   return mmm

  def _expand_symm_helper(self, records_container):
    """
    This will expand hierarchy and ss annotations. In future anything else that
    should be expanded have to be added here. e.g. TLS.
    Copies under a rotation have anisotropic U rotated and sigxyz and siguij
    cleared; copies under a translation keep them.
    """
    from iotbx.pdb.utils import chain_id_generator
    roots=[]
    duplicate_prevention = {}
    chain_ids_match_dict = {} # {'old chain id': [new ids]}
    for m in self.get_hierarchy().models():
      for c in m.chains():
        chain_id_key = "%s%s" % (m.id, c.id)
        if chain_id_key in duplicate_prevention:
          continue
        duplicate_prevention[chain_id_key] = False
        chain_ids_match_dict[c.id] = []
    # 1- and 2-character ids first; longer ids (mmCIF only) when those run out
    new_cids = chain_id_generator(used_ids=chain_ids_match_dict.keys())
    for r,t in zip(records_container.r, records_container.t):
      leave_chain_ids = False
      if r.is_r3_identity_matrix() and t.is_col_zero():
        leave_chain_ids = True
      for mm in self.get_hierarchy().models():
        root = iotbx.pdb.hierarchy.root()
        m = iotbx.pdb.hierarchy.model()
        for k in duplicate_prevention.keys():
          duplicate_prevention[k] = False
        for c in mm.chains():
          c = c.detached_copy()
          if not leave_chain_ids: # and not duplicate_prevention["%s%s" % (mm.id, c.id)]:
            if duplicate_prevention["%s%s" % (mm.id, c.id)]:
              if len(chain_ids_match_dict[c.id]) > 0:
                new_cid = chain_ids_match_dict[c.id][-1]
              else:
                new_cid = c.id
            else:
              new_cid = next(new_cids)
              chain_ids_match_dict[c.id].append(new_cid)
              duplicate_prevention["%s%s" % (mm.id, c.id)] = True
            c.id = new_cid
          xyz = c.atoms().extract_xyz()
          new_xyz = r.elems*xyz+t
          c.atoms().set_xyz(new_xyz)
          c.atoms().rotate_uij_and_clear_sigmas(r_cart=r.elems)
          m.append_chain(c)
        root.append_model(m)
        roots.append(root)
    result = iotbx.pdb.hierarchy.root()
    for rt in roots:
      result.transfer_chains_from_other(other=rt)
    #validation
    vals = list(chain_ids_match_dict.values())
    for v in vals:
      assert len(vals[0]) == len(v), chain_ids_match_dict
    result.atoms().reset_i_seq()
    result.atoms().reset_serial()
    self._pdb_hierarchy = result
    if self._pdb_hierarchy.models_size() == 1:
      # Drop model.id if there is only one model.
      # Otherwise there are problems with set_xray_structure...
      self._pdb_hierarchy.only_model().id = ""
    # Now deal with SS annotations
    ssa = self.get_ss_annotation()
    if ssa is not None:
      ssa.multiply_to_asu_2(chain_ids_match_dict)
      self.set_ss_annotation(ssa)
    # reset
    self.get_hierarchy().atoms().reset_i_seq()
    self._xray_structure = None
    self._update_atom_selection_cache()
    self.restraints_manager = None
    self._all_monomer_mappings = None # as reset_after_changing_hierarchy()
    self._monomer_mapping_i_seqs = None

  def _biomt_mtrix_container_is_good(self, records_container):
    if(records_container is None): return False
    if(len(records_container.r)==0): return False
    if len(records_container.r)==1:
      r, t = records_container.r[0], records_container.t[0]
      if r.is_r3_identity_matrix() and t.is_col_zero():
        return False
    if (records_container.is_empty() or
        len(records_container.r) == 0 or
        records_container.validate()):
      return False
    return True

  def mtrix_expanded(self):
    return self._mtrix_expanded

  def biomt_expanded(self):
    return self._biomt_expanded

  def expand_with_MTRIX_records(self):
    if(self.mtrix_expanded()): return
    if(not self._biomt_mtrix_container_is_good(self.mtrix_operators)):
      return
    if(self.get_hierarchy() is None and self.get_model_input() is not None):
      self._pdb_hierarchy = deepcopy(self._model_input).construct_hierarchy()
    self._expand_symm_helper(self.mtrix_operators)
    self._mtrix_expanded = True

  def expand_with_BIOMT_records(self):
    """
    expanding current hierarchy and ss_annotations with BIOMT matrices.
    Known limitations: will expand everything, regardless of what selections
    were setted in BIOMT header.
    The interpreted residues of a processed model are dropped, as in
    reset_after_changing_hierarchy().
    """
    if(self.biomt_expanded()): return
    if not self._biomt_mtrix_container_is_good(self.biomt_operators):
      return
    # Check if BIOMT and MTRIX are identical and then do not apply BIOMT
    # Only if already expanded with MTRIX.
    if self.mtrix_expanded():
      br = self.biomt_operators.r
      bt = self.biomt_operators.t
      mr = self.mtrix_operators.r
      mt = self.mtrix_operators.t
      if(len(br)==len(mr) and len(bt)==len(mt)):
        cntr1=0
        for bri in br:
          for mri in mr:
            if((bri-mri).is_approx_zero(eps=1.e-4)):
              cntr1+=1
              break
        cntr2=0
        for bti in bt:
          for mti in mt:
            if((bti-mti).is_approx_zero(eps=1.e-4)):
              cntr2+=1
              break
        if(cntr1==len(br) and cntr2==len(bt)):
          # print("BIOMT and MTRIX are identical")
          return
    #
    self._expand_symm_helper(self.biomt_operators)
    self._biomt_expanded = True

  def set_sequences(self, sequences, custom_residues=None,
                    similarity_matrix=None, min_allowable_identity=None,
                    minimum_identity=0.5):
    """
    Set the canonical sequence for the model. This should be all the
    protein and nucleic acid residues expected in the crystal, not just
    the ones in the modeled structure.

    Parameters
    ----------
    sequences: list of sequences
      list of iotbx.bioinformatics.sequence objects. The output from the
      get_sequence function of the DataManager will work.
    custom_residues: list of str
      List of custom 3-letter residues to keep in pdbx_one_letter_sequence
      The 3-letter residue must exist in the model
    similarity_matrix: blosum50 dayhoff *identity
      choice from mmtbx.validation.sequence.master_phil
    min_allowable_identity: float
      parameter from mmtbx.validation.sequence.master_phil
    minimum_identity: float
      parameter from mmtbx.validation.sequence.validation
      minimum identity to match

    Returns
    -------
    Nothing
    """
    if isinstance(sequences, sequence):
      sequences = [sequences]
    for seq in sequences:
      if not isinstance(seq, sequence):
        raise Sorry("A non-sequence object was found.")

    # match sequence with chain
    params = sequence_master_phil.extract()
    if similarity_matrix is not None:
      params.similarity_matrix = similarity_matrix
    if min_allowable_identity is not None:
      params.min_allowable_identity = min_allowable_identity
    self._sequence_validation = sequence_validation(
      pdb_hierarchy=self._pdb_hierarchy,
      sequences=sequences,
      custom_residues=custom_residues,
      params=params,
      log=self.log,
      minimum_identity=minimum_identity,
      ignore_hetatm=True
    )

  ###############################################################
  ###############################################################
  #    Methods to allow access to methods of pdb_hierarchy without
  #    having to specify model.get_hierarchy().  The methods are
  #    accessed as:  model.contains_protein()
  #    instead of:   model.get_hierarchy().contains_protein()
  #    The full method is still available as well

  #    NOTE: The methods to be included are specifed in "included_methods"
  #    below.  They cannot be duplicates of a method of model manager and
  #    they must exist in pdb_hierarchy

  def get_methods(self, c = None):
    methods = []
    if not c:
      c = self
    for method_name in dir(c):
      if method_name.startswith("_"): continue
      methods.append(method_name)
    return methods

  def set_up_methods_from_hierarchy(self):
    if hasattr(self, 'attached_methods'): # already done...skip
      return
    current_methods = self.get_methods()
    included_methods = """as_sequence as_list_of_residue_names chain_ids
      chain_type chain_types chains
      contains_dna contains_nucleic_acid contains_protein contains_rna
      format_fasta
      first_chain_id first_resseq_as_int overall_counts is_ca_only
      is_similar_hierarchy last_resseq_as_int""".split()

    aa = self.get_hierarchy()
    assert aa is not None
    self.attached_methods = []
    aa_methods = self.get_methods(aa)
    for method_name in included_methods:
      if (method_name in current_methods):
        raise AssertionError("\nAttempting to attach the method '%s' from " %(
            method_name) + " from pdb_hierarchy to model manager but it is" +
            " already present there. Please either rename the method or " +
             "add it to 'included_methods' in model manager")
      if not (method_name in aa_methods):
        raise AssertionError("\nAttempting to attach the method '%s' from " %(
            method_name) + " from pdb_hierarchy to model manager but it is" +
            " nor present in pdb_hierarchy")
      # all ok
      setattr(self,method_name,
        get_hierarchy_and_run_hierarchy_method(self,method_name))
      self.attached_methods.append(method_name)

    # Now you can run the hierarchy methods directly from model manager
  ###############################################################
  ###############################################################

###############################################################
###############################################################
#  Class to access methods from pdb_hierarchy in model class

class get_hierarchy_and_run_hierarchy_method:
  ''' Class to access methods from model.get_hierarchy() directly from model
      model is the model manager class
  '''
  def __init__(self, model, method_name):
    self.method_name = method_name
    self.model = model
  def __call__(self, *args, **kw):
    return getattr(self.model.get_hierarchy(), self.method_name)(*args, **kw)
