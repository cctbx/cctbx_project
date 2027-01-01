from __future__ import absolute_import, division, print_function
from mmtbx.utils import rotatable_bonds
from scitbx.matrix import rotate_point_around_axis
from scitbx import matrix
import math
from cctbx.array_family import flex
from cctbx import maptbx
import mmtbx.model
import iotbx.pdb
from libtbx.utils import Sorry

import boost_adaptbx.boost.python as bp
from six.moves import range

hydrogens_master_params_str = """
refine = individual riding *Auto
  .type = choice
  .help = Choice for refinement: riding model or full (H is refined as \
          other atoms, useful at very high resolutions only)
  .short_caption = Hydrogen refinement model
  .expert_level=1
optimize_scattering_contribution = True
  .type = bool
contribute_to_f_calc = True
  .type = bool
  .help = Add H contribution to Xray (Fcalc) calculations
  .short_caption=Include hydrogens in Fcalc
  .expert_level=1
high_resolution_limit_to_include_scattering_from_h = 1.6
  .type = float
  .short_caption = High-resolution limit to include scattering from H
  .expert_level=2
real_space_optimize_x_h_orientation = True
  .type = bool
  .short_caption = Optimize X-H orientation in real-space
  .expert_level = 1
xh_bond_distance_deviation_limit = 0.0
  .type = float
  .help = Idealize XH bond distances if deviation from ideal is greater \
          than xh_bond_distance_deviation_limit
  .short_caption = X-H bond distance deviation limit
  .expert_level=2
"""

def shortcut(residue, first, log):
  """
  Avoid TARDY, huge speedup for huge structures!
  """
  d = {}
  for a in residue.atoms():
    name = a.name.strip().upper()
    if(name[0]=="D"):
      name = list(name)
      name[0]="H"
      name = "".join(name)
    d[name] = a.i_seq
  rn = residue.resname.strip().upper()
  result = []
  try:
    if(first):
      try: # H1,H2,H3 are missing way to often, also due to reduce bug
        axis  = [d["CA"], d["N"]]
        atoms = [d["H1"], d["H2"], d["H3"]]
        result.append([axis, atoms])
      except KeyError: pass
    if  (rn == "MET"):
      axis  = [d['SD'],  d['CE']           ]
      atoms = [d['HE1'], d['HE2'], d['HE3']]
      result.append([axis, atoms])
    elif(rn == "LYS"):
      axis  = [d['CE'],  d['NZ']           ]
      atoms = [d['HZ1'], d['HZ2'], d['HZ3']]
      result.append([axis, atoms])
    elif(rn == "SER"):
      axis  = [d['CB'], d['OG']]
      atoms = [d['HG']]
      result.append([axis, atoms])
    elif(rn == "THR"):
      axis  = [d['CB'],   d['CG2']            ]
      atoms = [d['HG21'], d['HG22'], d['HG23']]
      result.append([axis, atoms])
      axis  = [d['CB'], d['OG1']]
      atoms = [d['HG1']         ]
      result.append([axis, atoms])
    elif(rn == "LEU"):
      axis  = [d['CG'],   d['CD1']            ]
      atoms = [d['HD11'], d['HD12'], d['HD13']]
      result.append([axis, atoms])
      axis  = [d['CG'],   d['CD2']            ]
      atoms = [d['HD21'], d['HD22'], d['HD23']]
      result.append([axis, atoms])
    elif(rn == "CYS"):
      if("HG" in d.keys()): # not a disulfide bridge
        axis  = [d['CB'], d['SG']]
        atoms = [d['HG']         ]
        result.append([axis, atoms])
    elif(rn == "VAL"):
      axis  = [d['CB'],   d['CG1']            ]
      atoms = [d['HG11'], d['HG12'], d['HG13']]
      result.append([axis, atoms])
      axis  = [d['CB'],   d['CG2']            ]
      atoms = [d['HG21'], d['HG22'], d['HG23']]
      result.append([axis, atoms])
    elif(rn == "TYR"):
      axis  = [d['CZ'], d['OH']]
      atoms = [d['HH']         ]
      result.append([axis, atoms])
    elif(rn == "ALA"):
      axis  = [d['CA'],  d['CB']           ]
      atoms = [d['HB1'], d['HB2'], d['HB3']]
      result.append([axis, atoms])
    elif(rn == "ILE"):
      axis  = [d['CB'],   d['CG2']            ]
      atoms = [d['HG21'], d['HG22'], d['HG23']]
      result.append([axis, atoms])
      axis  = [d['CG1'],  d['CD1']            ]
      atoms = [d['HD11'], d['HD12'], d['HD13']]
      result.append([axis, atoms])
    elif(rn == "MSE"):
      axis  =  [d['SE'],  d['CE']           ]
      atoms =  [d['HE1'], d['HE2'], d['HE3']]
      result.append([axis, atoms])
    else:
      if(len(result)>0): return result
      else:              return None
  except KeyError:
    m="Residue %s %s is missing expected H atoms. Skipping."%(
      residue.resname, str(residue.resseq))
    print(m, file=log)
    return None
  return result

# Rotatable H of a residue found from its bonds (see helper_2 in rotatable).
# The search takes up to a second for a ligand with rings and is repeated for
# the same residues many times in a refinement run. Key: residue name, atom
# names, elements, bonds, atoms in planes. Value: list of [axis, atoms to
# rotate] as indices of atoms in the residue. Residues with atoms near the
# line of a bond are left out: their answer follows the coordinates.
_rotatable_general_cache = {}

def rotatable(pdb_hierarchy, mon_lib_srv, restraints_manager, log,
              use_shortcut=True):
  """
  General tool to identify rotatable H, such as C-O-H, C-H3, in any molecule.
  """
  result = []
  def analyze_group_aa_specific(g, atoms, psel):
    result = []
    for gi in g:
      assert len(gi[0])==2 # because this is axis
      assert len(gi[1])>0  # because these are atoms rotating about this axis
      # condition 1: axis does not contain H or D
      a1, a2 = atoms[gi[0][0]], atoms[gi[0][1]]
      e1 = a1.element.strip().upper()
      e2 = a2.element.strip().upper()
      #
      condition_00_ = psel[a1.i_seq] and psel[a2.i_seq]
      condition_00 = flex.bool([condition_00_])
      for gi1_ in gi[1]:
        condition_00.append(condition_00_ and psel[atoms[gi1_].i_seq])
      condition_00 = condition_00.all_eq(True)
      if condition_00: continue
      #
      condition_1 = [e1,e2].count("H")==0 and [e1,e2].count("D")==0
      # condition 2: all atoms to rotate are H or D
      condition_2 = True
      rot_atoms = []
      for gi1i in gi[1]:
        if(not atoms[gi1i].element.strip().upper() in ["H","D"]):
          condition_2 = False
          break
      rot_atoms = []
      axis = None
      if(condition_1 and condition_2 and not condition_00):
        axis = [a1.i_seq, a2.i_seq]
        for gi1i in gi[1]:
          rot_atoms.append(atoms[gi1i].i_seq)
        result.append([axis, rot_atoms])
    if(len(result)>0): return result
    else: return None
  def analyze_group_general(g, atoms, bps, psel):
    result = []
    for gi in g:
      condition_1, condition_2, condition_3 = None,None,None
      assert len(gi[0])==2 # because this is axis
      assert len(gi[1])>0  # because these are atoms rotating about this axis
      # condition 1: axis does not contain H or D
      a1, a2 = atoms[gi[0][0]], atoms[gi[0][1]]
      e1 = a1.element.strip().upper()
      e2 = a2.element.strip().upper()
      #
      condition_00_ = psel[a1.i_seq] and psel[a2.i_seq]
      condition_00 = flex.bool([condition_00_])
      for gi1_ in gi[1]:
        condition_00.append(condition_00_ and psel[atoms[gi1_].i_seq])
      condition_00 = condition_00.all_eq(True)
      if condition_00: continue
      #
      condition_1 = [e1,e2].count("H")==0 and [e1,e2].count("D")==0
      s1 = set(gi[1])
      if(condition_1):
        # condition 2: all atoms to rotate are H or D
        condition_2 = True
        for gi1i in gi[1]:
          if(not atoms[gi1i].element.strip().upper() in ["H","D"]):
            condition_2 = False
            break
        if(condition_2):
          # condition 3: one of axis atoms is terminal (bonded to another axis
          #              atom and hydrogens
          condition_3 = False
          for gia in gi[0]:
            bonds_involved_into = []
            for bp in bps:
              if(gia in bp.i_seqs):
                for i_seq in bp.i_seqs:
                  if(atoms[i_seq].element.strip().upper() in ["H","D"]):
                    bonds_involved_into.append(i_seq)
            s2 = set(bonds_involved_into)
            s = list(s1 & s2)
            if(len(s)>0): condition_3 = True
          #
          if(condition_1 and condition_2 and condition_3):
          #if(condition_1 and condition_2 and condition_3 and not condition_00):
            axis = [a1.i_seq, a2.i_seq]
            rot_atoms = []
            in_plane = False
            for i in bonds_involved_into:
              if(psel[atoms[i].i_seq]): in_plane = True
              rot_atoms.append(atoms[i].i_seq)
            if(not in_plane): result.append([axis, rot_atoms])
    if(len(result)>0): return result
    else: return None
  def helper_1(residue, mon_lib_srv, log, result, psel):
    fr = rotatable_bonds.axes_and_atoms_aa_specific(
      residue=residue, mon_lib_srv=mon_lib_srv,
      remove_clusters_with_all_h=False, log=log)
    if(fr is not None):
      r = analyze_group_aa_specific(g=fr, atoms=residue.atoms(), psel=psel)
      if(r is not None):
        for r_ in r: result.append(r_)
  def helper_2(atoms, restraints_manager):
    elements = atoms.extract_element()
    names = atoms.extract_name()
    # create tardy_model
    iselection = atoms.extract_i_seq()
    sites_cart = atoms.extract_xyz()
    grm_i = restraints_manager.select(iselection)
    bps, asu = grm_i.geometry.get_all_bond_proxies(
      sites_cart = sites_cart)
    edge_list = []
    for bp in bps: edge_list.append(tuple(bp.i_seqs))
    # The answer for a residue follows from its atoms, bonds and planes,
    # unless atoms bonded to one end of a bond are near its line: the tardy
    # tree does not count such as rotating about the bond (near singular
    # hinges, within 5 degrees), which follows the coordinates. No answer
    # is kept or reused then. The limit here is 10 degrees, to stay clear
    # of the 5 of the tardy tree.
    from scitbx.graph import utils as graph_utils
    bonded = graph_utils.construct_edge_sets(
      n_vertices = sites_cart.size(), edge_list = edge_list,
      assert_i_lt_j = False)
    abs_cos_limit = math.cos(math.radians(10))
    near_linear = False
    for i in range(len(bonded)):
      for j in bonded[i]:
        axis = matrix.col(sites_cart[j]) - matrix.col(sites_cart[i])
        for k in bonded[j]:
          if(k == i): continue
          abs_cos = abs(axis.cos_angle(
            matrix.col(sites_cart[k]) - matrix.col(sites_cart[i]),
            value_if_undefined = 1))
          if(abs_cos > abs_cos_limit): near_linear = True
    if(near_linear):
      found = helper_2_no_cache(
        atoms = atoms, sites_cart = sites_cart, bps = bps,
        edge_list = edge_list)
    else:
      key = (residue.resname, tuple(names), tuple(elements), tuple(edge_list),
        tuple([psel[i] for i in iselection]))
      if(not key in _rotatable_general_cache):
        _rotatable_general_cache[key] = helper_2_no_cache(
          atoms = atoms, sites_cart = sites_cart, bps = bps,
          edge_list = edge_list)
      found = _rotatable_general_cache[key]
    for axis, rot_atoms in found:
      r = [[iselection[i] for i in axis], [iselection[i] for i in rot_atoms]]
      if(not r in result):
        result.append(r)
  def helper_2_no_cache(atoms, sites_cart, bps, edge_list):
    # Returns list of [axis, atoms to rotate] as indices in atoms
    masses     = [1]*sites_cart.size()
    labels     = list(range(sites_cart.size()))
    i_seq_as_index = {}
    for i, atom in enumerate(atoms):
      i_seq_as_index[atom.i_seq] = i
    tmp_r = []
    # try all possible edges (bonds) as potential fixed vertices and
    # accept only non-redundant
    for bp in bps:
      tardy_tree = scitbx.graph.tardy_tree.construct(
        sites              = sites_cart,
        edge_list          = edge_list,
        fixed_vertex_lists = [bp.i_seqs])
      tardy_model = scitbx.rigid_body.tardy_model(
        labels        = labels,
        sites         = sites_cart,
        masses        = masses,
        tardy_tree    = tardy_tree,
        potential_obj = None)
      fr = rotatable_bonds.axes_and_atoms_aa_specific(
        residue=residue, mon_lib_srv=mon_lib_srv,
        remove_clusters_with_all_h=False, log=None,
        tardy_model = tardy_model)
      if(fr is not None):
        r = analyze_group_general(g=fr, atoms=atoms,bps=bps,psel=psel)
        if(r is not None and len(r)>0):
          for r_ in r:
            r_ = [[i_seq_as_index[i] for i in r_[0]],
                  [i_seq_as_index[i] for i in r_[1]]]
            if(not r_ in tmp_r): tmp_r.append(r_)
    return tmp_r
  #
  if(restraints_manager is not None):
    psel = flex.bool(pdb_hierarchy.atoms().size(), False)
    for p in restraints_manager.geometry.planarity_proxies:
      for i in p.i_seqs:
        psel[i] = True
  # very handy for debugging: do not remove
  #NAMES = pdb_hierarchy.atoms().extract_name()
  #
  get_class = iotbx.pdb.common_residue_names_get_class
  import scitbx.graph.tardy_tree
  for model in pdb_hierarchy.models():
    for chain in model.chains():
      residue_groups = chain.residue_groups()
      n_residues = len(residue_groups)
      for i_rg, residue_group in enumerate(residue_groups):
        first = i_rg == 0
        last  = i_rg+1 == n_residues
        first_or_last = first or last
        conformers = residue_group.conformers()
        for conformer in residue_group.conformers():
          for residue in conformer.residues():
            if(residue.resname.strip().upper() == "PRO"): continue
            atoms = residue.atoms()
            if(get_class(name=residue.resname)=="common_water" and
               len(atoms)==1):
                 continue
            hd = False
            for a in residue.atoms():
              if(a.element_is_hydrogen()):
                hd=True
                break
            if(not hd): continue
            if(get_class(name=residue.resname)=="common_amino_acid" and not last):
              if(use_shortcut):
                r_ = shortcut(residue=residue, first=first, log=log)
                if(r_ is not None): result.extend(r_)
              else:
                helper_1(residue, mon_lib_srv, log, result, psel)
                if(first):
                  helper_2(atoms, restraints_manager)
            elif(get_class(name=residue.resname)=="common_amino_acid"):
              helper_1(residue, mon_lib_srv, log, result, psel)
              helper_2(atoms, restraints_manager)
            elif((restraints_manager is not None)):
              helper_2(atoms, restraints_manager)
  # very handy for debugging: do not remove
  #for r_ in result:
  #  print "  analyze_group:", r_, \
  #    [NAMES[i] for i in r_[0]], [NAMES[i] for i in r_[1]], residue.resname
  return result

def count_rotatable(selections):
  result = 0
  for s in selections:
    result += len(s[1])
  return result

class map_manager(object):

  def __init__(self, fmodel, map_type):
    self.fmodel = fmodel
    self.map_type = map_type
    cs = fmodel.f_obs().crystal_symmetry()
    self.unit_cell = cs.unit_cell()
    self.crystal_gridding = maptbx.crystal_gridding(
      unit_cell        = self.unit_cell,
      space_group_info = cs.space_group_info(),
      symmetry_flags   = maptbx.use_space_group_symmetry,
      step             = 0.25)
    self.omit_map = None
    self.size = self.fmodel.xray_structure.scatterers().size()

  def update_omit_map(self, omit_selection):
    fmodel = self.fmodel.deep_copy()
    xrs = fmodel.xray_structure
    xrs.set_occupancies(value=0, selection = omit_selection)
    fmodel.update_xray_structure(
      xray_structure = xrs,
      update_f_calc  = True,
      update_f_mask  = False)
    mc = fmodel.electron_density_map().map_coefficients(
      map_type   = "mFobs-DFmodel",
      isotropize = False,
      exclude_free_r_reflections = True)
    fft_map = mc.fft_map(crystal_gridding = self.crystal_gridding)
    fft_map.apply_sigma_scaling()
    #fft_map.apply_volume_scaling()
    self.omit_map = fft_map.real_map_unpadded()

  def score(self, sites_cart):
    return maptbx.real_space_target_simple(
      unit_cell   = self.unit_cell,
      density_map = self.omit_map,
      sites_cart  = sites_cart)

def map_statistics(model, fmodel):
  result = flex.double()
  mm = map_manager(fmodel = fmodel, map_type = "mFobs-DFmodel")
  for m in model.get_hierarchy().models():
    for c in m.chains():
      for rg in c.residue_groups():
        h_sel      = flex.size_t()
        sites_cart = flex.vec3_double()
        for atom in rg.atoms():
          if not atom.element_is_hydrogen(): continue
          h_sel.append(atom.i_seq)
          sites_cart.append(atom.xyz)
        if h_sel.size()==0: continue
        mm.update_omit_map(omit_selection = h_sel)
        for site_cart in sites_cart:
          score = mm.score(sites_cart = flex.vec3_double([site_cart]))
          score = min(3.5, max(0, score))
          result.append(score)
  return result

def fit_rotatable2(model, fmodel, reset_h=True, mapper=None):
  """
  Slow, OMIT map based fitting of rotatable H.

  fmodel keeps its set of reflections: the OMIT map is computed from a copy
  of it scaled with outlier rejection, and fmodel itself is re-scaled at
  the fitted sites with all its reflections (no outlier rejection), so its
  scales and R factors include the outliers it came with.

  Parameters
  ----------
  model : mmtbx.model.manager
  fmodel : mmtbx.f_model.manager
  reset_h : bool
    If True (default), reset all X-H lengths to the scattering table
    convention and idealize H with the riding manager before fitting. If
    False, the model coordinates are used as they are, and the check that
    the scattering table is set (Sorry if not) is skipped too.
  mapper : mmtbx.hydrogens.xh_mapper.mapper or None
    If given, model coordinates are nuclear and the sites passed to fmodel
    are mapper.shrink(model.get_sites_cart()).
  """
  # Reset mask params if needed
  mask_params = fmodel.mask_params
  mpih = mask_params.ignore_hydrogens
  if(mpih):
    mask_params.ignore_hydrogens=False
    fmodel.update(mask_params=mask_params)
  # Set X-H lengths based on data type
  if(reset_h):
    scattering_table = model.get_scattering_table()
    if scattering_table is None:
      raise Sorry("scattering_table must be set.")
    use_neutron_distances = False
    if scattering_table in ["neutron", "electron"]:
      use_neutron_distances = True
    model.set_hydrogen_bond_length(
      use_neutron_distances = use_neutron_distances)
    model.idealize_h_riding()
  #
  if(mapper is None): sites_for_fmodel = model.get_sites_cart()
  else:               sites_for_fmodel = mapper.shrink(model.get_sites_cart())
  fmodel.xray_structure.set_sites_cart(sites_for_fmodel)
  fmodel.update_xray_structure(
    update_f_calc  = True,
    update_f_mask  = True)
  #
  # FIT: one OMIT map with every rotatable H of the model omitted, then the
  # rotations of every residue fitted in it (per-residue OMIT maps cost a
  # full structure factor calculation per residue).
  get_class = iotbx.pdb.common_residue_names_get_class
  sites_cart = model.get_sites_cart()
  rotations = [] # per residue: the [axis, atoms] list of shortcut
  for m in model.get_hierarchy().models():
    for c in m.chains():
      first=True
      for residue_group in c.residue_groups():
        conformers = residue_group.conformers()
        for conformer in conformers:
          r = conformer.only_residue()
          if not get_class(r.resname)=="common_amino_acid": continue
          s = mmtbx.hydrogens.shortcut(residue=r, first=first, log=model.log)
          first=False
          if s is None: continue
          rotations.append(s)
  omit_selection = flex.size_t()
  for s in rotations:
    for cl in s:
      omit_selection.extend(flex.size_t(cl[1]))
  if(omit_selection.size() > 0):
    # Outliers would distort the map: it is computed from a copy scaled with
    # outlier rejection.
    fmodel_map = fmodel.deep_copy()
    fmodel_map.update_all_scales()
    mm = map_manager(fmodel = fmodel_map, map_type = "mFobs-DFmodel")
    mm.update_omit_map(omit_selection = omit_selection)
    for s in rotations:
      for cl in s:
        axis = cl[0]
        a1, a2               = sites_cart[axis[0]], sites_cart[axis[1]]
        sel_to_rotate        = flex.size_t(cl[1])
        sites_cart_to_rotate = sites_cart.select(sel_to_rotate)
        score_start          = mm.score(sites_cart = sites_cart_to_rotate)
        score_best           = score_start
        sites_cart_moved     = flex.vec3_double(sites_cart_to_rotate.size())
        sites_cart_best      = None
        assert len(sel_to_rotate) in [1,3]
        if len(sel_to_rotate)==1: stop=360
        else:                     stop=60
        for angle in range(0, stop, 1):
          sites_cart_moved = flex.vec3_double(sites_cart_to_rotate.size())
          for isite, site_cart in enumerate(sites_cart_to_rotate):
            site_cart_rotated = rotate_point_around_axis(
              axis_point_1 = a1,
              axis_point_2 = a2,
              point        = site_cart,
              angle        = angle,
              deg          = True)
            sites_cart_moved[isite] = site_cart_rotated
          score = mm.score(sites_cart = sites_cart_moved)
          if score > score_best:
            score_best = score
            sites_cart_best = sites_cart_moved.deep_copy()
        if sites_cart_best is not None:
          sites_cart = sites_cart.set_selected(sel_to_rotate, sites_cart_best)
  model.set_sites_cart(sites_cart)
  if(mapper is None): sites_for_fmodel = model.get_sites_cart()
  else:               sites_for_fmodel = mapper.shrink(model.get_sites_cart())
  fmodel.xray_structure.set_sites_cart(sites_for_fmodel)
  # Back to the caller's mask params (new mask manager: the mask is
  # recomputed below)
  if(mpih):
    mask_params.ignore_hydrogens=True
    fmodel.update(mask_params=mask_params)
  fmodel.update_xray_structure(update_f_calc=True, update_f_mask=True)
  fmodel.update_all_scales(remove_outliers=False)

def fit_rotatable(
      pdb_hierarchy,
      xray_structure,
      map_data,
      rotatable_h_selection):
  unit_cell = xray_structure.unit_cell()
  sites_cart = xray_structure.sites_cart()
  scatterers = xray_structure.scatterers()
  for sel_ in rotatable_h_selection:
    ed_val = -1
    angle = 0.
    angular_step = 1
    axis = sel_[0]
    points_i_seqs = sel_[1]
    sites_frac_best = flex.vec3_double(len(points_i_seqs))
    while angle <= 360:
      sites_frac_tmp  = flex.vec3_double(len(points_i_seqs))
      ed_val_ = 0
      for i_seq, point_i_seq in enumerate(points_i_seqs):
        site_cart_new = rotate_point_around_axis(
          axis_point_1 = sites_cart[axis[0]],
          axis_point_2 = sites_cart[axis[1]],
          point        = sites_cart[point_i_seq],
          angle        = angle,
          deg          = True)
        site_frac_new = unit_cell.fractionalize(site_cart_new)
        ed_val_ += abs(maptbx.eight_point_interpolation(map_data,site_frac_new))
        sites_frac_tmp[i_seq] = site_frac_new
      if(ed_val_ > ed_val):
        ed_val = ed_val_
        sites_frac_best = sites_frac_tmp.deep_copy()
      angle += angular_step
    for i_seq, point_i_seq in enumerate(points_i_seqs):
      scatterers[point_i_seq].site = sites_frac_best[i_seq]
  pdb_hierarchy.adopt_xray_structure(xray_structure)

def run_fit_rotatable(
      fmodel,
      ref_model,
      angular_step,
      log = None,
      use_h_omit_map = False,
      map_type="2mFo-DFc"):
  pdb_hierarchy = ref_model.get_hierarchy()
  xrs = fmodel.xray_structure
  rotatable_h_selection = rotatable(
    pdb_hierarchy      = pdb_hierarchy,
    mon_lib_srv        = ref_model.get_mon_lib_srv(),
    restraints_manager = ref_model.get_restraints_manager(),
    log                = log)
  rotatable_h_selection_1d = []
  for s in rotatable_h_selection:
    rotatable_h_selection_1d.extend(s[1])
  rotatable_h_selection_1d = flex.size_t(rotatable_h_selection_1d)
  rotatable_h_selection_1d_bool = flex.bool(xrs.scatterers().size(),
    rotatable_h_selection_1d)
  if(log is not None):
    print("Real-space grid search fit H (or D) atoms:", file=log)
    print("  start:  r_work=%6.4f r_free=%6.4f"%(fmodel.r_work(),
      fmodel.r_free()), file=log)
  if(use_h_omit_map):
    xrs_omit = fmodel.xray_structure.select(~rotatable_h_selection_1d_bool)
    fmodel.update_xray_structure(xray_structure = xrs_omit, update_f_calc= True)
    if(log is not None):
      print("  H omit: r_work=%6.4f r_free=%6.4f"%(fmodel.r_work(),
        fmodel.r_free()), file=log)
  fft_map = fmodel.electron_density_map().fft_map(
    resolution_factor = 1./4.,
    map_type          = map_type,
    symmetry_flags    = maptbx.use_space_group_symmetry)
  fft_map.apply_sigma_scaling()
  map_data = fft_map.real_map_unpadded()
  fit_rotatable(
    pdb_hierarchy  = pdb_hierarchy,
    xray_structure = xrs,
    rotatable_h_selection=rotatable_h_selection,
    map_data       = map_data)
  fmodel.update_xray_structure(xray_structure = xrs, update_f_calc=True)
  ref_model.xray_structure = xrs
  if(log is not None):
    print("  final:  r_work=%6.4f r_free=%6.4f"%(fmodel.r_work(),
      fmodel.r_free()), file=log)

# =============================================================================
# reduce1 <-> reduce2 switch.
# mmtbx.hydrogens is imported very widely, so reduce2's heavy dependencies
# (reduce_hydrogen, mmtbx.reduce.Optimizers, mmtbx.programs.reduce2) are imported
# LAZILY inside the functions below -- never at module top -- to avoid an import
# cycle (reduce_hydrogen -> mmtbx.model / mmtbx.ligands.ready_set_utils) and the
# import-time cost.
# =============================================================================
import re, sys

USE_OLD_REDUCE = True # SINGLE flip for switching to reduce2.
                      # Flip to False to run reduce2 everywhere.

def use_old_reduce():
  return USE_OLD_REDUCE

USE_REDUCE2_FLIPS = False # under reduce2: False - reduce2 only decides which
                          # residues flip and existing H are kept (they may be
                          # refined against data); True - also accept reduce2's
                          # optimized H positions. No-op unless reduce2 is on.

def use_reduce2_flips():
  return (not use_old_reduce()) and USE_REDUCE2_FLIPS

def default_probe_phil():
  """The probe Phil scope reduce2 uses, so our defaults match reduce2 exactly."""
  import iotbx.phil
  from mmtbx.programs import reduce2
  return iotbx.phil.parse(
    reduce2.master_phil_str, process_includes=True).extract().probe

# the atoms a flip exchanges: (atom, its partner) per residue name; the first
# of each pair is compared (FLIP_PAIRS), all of them are the flipped atoms
FLIP_PAIRS = {
  'ASN': (('OD1', 'ND2'),),
  'GLN': (('OE1', 'NE2'),),
  'HIS': (('ND1', 'CD2'), ('CE1', 'NE2')),
}
FLIPPED_ATOMS = {
  'ASN': ('OD1', 'ND2'),
  'GLN': ('OE1', 'NE2'),
  'HIS': ('CG', 'ND1', 'CD2', 'CE1', 'NE2'),
}

def _flip_key(ag):
  rg = ag.parent()
  chain = rg.parent()
  return (chain.parent().id, chain.id, rg.resseq, rg.icode, ag.resname,
    ag.altloc)

def _flip_sites(hierarchy):
  """{_flip_key(): {atom name: xyz}} of the flip atoms of each Asn, Gln
  and His atom group."""
  result = {}
  for ag in hierarchy.atom_groups():
    names = FLIPPED_ATOMS.get(ag.resname.strip().upper())
    if names is None: continue
    sites = dict((a.name.strip(), a.xyz) for a in ag.atoms()
      if a.name.strip() in names)
    if sites: result[_flip_key(ag)] = sites
  return result

def flipped_residues(before, after):
  """The Asn/Gln amides and His rings flipped between two _flip_sites()
  maps: keys (model id, chain, resseq, icode, resname, altloc, 'amide' or
  'His'), in the order of after. An atom group is flipped when, for every
  exchanged pair of FLIP_PAIRS, the first atom is now closer to where its
  partner was than to where it was."""
  def d(x, y):
    return sum((p - q) ** 2 for p, q in zip(x, y)) ** 0.5
  result = []
  for key, sites in after.items():
    old = before.get(key)
    resname = key[4].strip().upper()
    if old is None: continue
    pairs = FLIP_PAIRS[resname]
    if not all(a in sites and a in old and b in old for a, b in pairs):
      continue
    if all(d(sites[a], old[b]) < d(sites[a], old[a]) for a, b in pairs):
      result.append(key + ('His' if resname == 'HIS' else 'amide',))
  return result

def _name_symmetric_atoms_as_input(model, renames):
  """Give the atoms that placement's processing renamed to the IUPAC
  convention their input names again, so that validation names an atom as
  the supplied file does. The H and D bonded to an atom of a pair (the
  restraints of placement, so also in another atom group) and named after
  it go with it: HH11 and DH12 after NH1 become HH21 and DH22, HD1 after CD1
  becomes HD2, and 1HH1 (the digit first) becomes 1HH2.
  model: the placed model, with its restraints.
  renames: place_hydrogens.renamed_symmetric_atoms."""
  from mmtbx.hydrogens.hd_exchange import residue_parts
  pairs = dict(((r.residue, r.altloc), r.pairs) for r in renames)
  if not pairs: return
  hierarchy = model.get_hierarchy()
  parts = residue_parts(hierarchy)
  atoms = hierarchy.atoms()
  bonded = model.get_restraints_manager().geometry.shell_sym_tables[
    0].full_simple_connectivity()
  new_names = {} # by i_seq, set together: an H is renamed once
  for ag in hierarchy.atom_groups():
    model_id = ag.parent().parent().parent().id.strip()
    key = ((model_id,) + parts[ag.memory_id()][1:], ag.altloc)
    for first, second in pairs.get(key, []):
      for atom in ag.atoms():
        name = atom.name.strip()
        if name not in (first, second): continue
        other = second if name == first else first
        new_names[atom.i_seq] = atom.name.replace(name, other)
        for i_seq in bonded[atom.i_seq]:
          h = atoms[i_seq]
          h_name = h.name.strip()
          if not h.element_is_hydrogen(): continue
          if (len(h_name) == 4 and h_name[0] in "123" and h_name[1] in "HD"
              and h_name[2:] == name[1:]): # 1HH1, 2DD1: the digit first
            new_names[i_seq] = h.name.replace(h_name, h_name[:2] + other[1:])
          elif h_name[1:].startswith(name[1:]):
            new_names[i_seq] = h.name.replace(h_name,
              h_name[0] + other[1:] + h_name[len(name):])
  for i_seq, name in new_names.items():
    atoms[i_seq].name = name

def _place_and_optimize_core(model, do_flips, nuclear, keep_existing_H,
      probe_phil, raise_on_missing, log, optimize_his_protonation=False,
      metal_bound_amines_as_nh2=False, crystal_symmetry=None, report=None,
      input_crystal_symmetry='from_model', ccd_message_out=None):
  """Placement + orientation/flip optimization, without the final
  interpretation-only re-process.  Raises Sorry after placement (before
  optimizing) when restraints are missing and raise_on_missing is set.
  metal_bound_amines_as_nh2, crystal_symmetry, report,
  input_crystal_symmetry and ccd_message_out: see
  place_and_optimize_hydrogens()."""
  from mmtbx.hydrogens import reduce_hydrogen
  from mmtbx.reduce import Optimizers
  o = reduce_hydrogen.place_hydrogens(
    model                 = model,
    use_neutron_distances = nuclear,
    n_terminal_charge     = "residue_one",
    exclude_water         = True,
    stop_for_unknowns     = False,  # match clashscore2: place what we can, then
                                    # raise below on missed residues; the param
                                    # applies to the post-optimization reprocess.
    keep_existing_H       = keep_existing_H,
    metal_bound_amines_as_nh2 = metal_bound_amines_as_nh2,
    ccd_message_out       = ccd_message_out)
  # the symmetry of the metal contacts
  o.input_crystal_symmetry = input_crystal_symmetry
  o.run()
  o.show(log)
  if report is not None:
    report.metal_amines_nh2.extend(o.metal_amine_converted_text)
  missed = set(o.no_H_placed_mlq)
  if len(missed) > 0 and raise_on_missing:
    raise Sorry("Restraints were not found for the following residues:" +
                "".join(" " + r for r in missed))
  model = o.get_model()
  # which H were in the input and the parent of each, while the restraints
  # describe the hierarchy and before the names of the input come back:
  # placement knows the H by the names it gave them
  origins = o.h_origins()
  _name_symmetric_atoms_as_input(model, o.renamed_symmetric_atoms)
  # Optimize H orientations (and flips if do_flips) on the freshly placed model:
  # it already carries restraints from place_hydrogens. ORDER MATTERS -- the
  # re-process afterwards drops restraints, so it must come AFTER the Optimizer
  # (this mirrors clashscore2.check_and_add_hydrogen).
  # Without do_flips, optimize_his_protonation gives each His a Mover over its
  # unflipped states only and no heavy atom moves: the ion lock-down then sets a
  # His only in its unflipped orientation. Without either option the ion
  # lock-down still flips a His so that a ring N binds a metal ion.
  if not model.has_hd():
    # no H placed (water or ions only, no restraints): nothing to optimize
    if report is not None:
      report.symmetry_copies.append('not used: no H placed')
    return model
  kwargs = {}
  # copies of the placed model's own atoms, so built after placement
  copies = None
  if crystal_symmetry is not None:
    copies = reduce_hydrogen.symmetry_copies(
      model.get_hierarchy(), crystal_symmetry)
    if copies is not None:
      kwargs["symmetryCopies"] = copies
  opt = Optimizers.Optimizer(
    probe_phil, do_flips, model, modelIndex=None,
    useNeutronDistances=nuclear, fillAtomDump=False,
    chooseHisProtonation=optimize_his_protonation, **kwargs)
  if report is not None:
    if crystal_symmetry is None:
      report.symmetry_copies.append('not requested')
    elif copies is None:
      report.symmetry_copies.append(
        'none: no unit cell, or the CRYST1 1 1 1 placeholder')
    else:
      line = opt.getSymmetryCopiesSummary().strip()
      if not line:
        line = 'used, none within 3.6 A'
      else:
        # the multi-model path optimizes one MODEL at a time, so the
        # Optimizer numbers it 1: name it by its MODEL id instead
        model_id = model.get_hierarchy().models()[0].id.strip()
        if model_id:
          line = re.sub(r'\bmodel 1\b', 'model %s' % model_id, line, count=1)
      report.symmetry_copies.append(line)

  # Delete any hydrogens that we've been asked to delete.
  for a in opt.getHydrogensToDelete():
    a.parent().remove_atom(a)
  # an added H on its own symmetry mate is left out, as in reduce2
  for line in reduce_hydrogen.own_mate_log_lines(
      reduce_hydrogen.leave_out_h_on_own_mate(model.get_hierarchy(),
        model.crystal_symmetry(), origins)):
    print(line, file=log)
  # The Optimizer set up a riding H manager; atoms are removed here and sorted
  # by the caller, so it does not describe the returned model.
  model.unset_riding_h_manager()
  return model

def place_and_optimize_hydrogens(model, do_flips=False, nuclear=False,
      keep_existing_H=False, probe_phil=None, stop_for_unknowns=False,
      raise_on_missing=True, log=None, optimize_his_protonation=False,
      metal_bound_amines_as_nh2=False, crystal_symmetry=None, report=None,
      input_crystal_symmetry='from_model', ccd_message_out=None):
  """Add H with reduce2 in-process: place_hydrogens then Optimizers.Optimizer.
  Mirrors mmtbx.validation.clashscore2.check_and_add_hydrogen.

  :param raise_on_missing: When True (default), raise Sorry if restraints were
    not found for some residues (no H placed there). Set False for best-effort
    callers (e.g. the MolProbity kinemage view) that prefer to produce results
    for the rest of the structure rather than fail on a few problem residues.
  An added H within 0.5 A of its own symmetry mate is left out, as by
  mmtbx.reduce2 (reduce_hydrogen.leave_out_h_on_own_mate()), and named in
  log; it is not in report.
  The atoms keep their input names: unlike the mmtbx.reduce2 program, the
  returned model does not have the names of symmetric atoms (Glu OE1/OE2,
  Arg NH1/NH2, the ring of Phe and Tyr, ...) exchanged to IUPAC. These are
  the names of the model as it is given: a caller that wants the names of
  its file must not have processed the model with flip_symmetric_amino_acids
  on before.
  :param optimize_his_protonation: With do_flips=False, still choose each His
    ring protonation (HD1, HE2 or both) in its input orientation, without
    flipping any His ring or Asn/Gln amide. When False (default), every His
    keeps H on both ring N except those bound to an ion. No effect when
    do_flips=True.
  :param metal_bound_amines_as_nh2: When True, a primary amine (NH3+) that
    coordinates a metal is placed as NH2, as in reduce2 (on by default there).
    False (default): placed as NH3+.
  :param crystal_symmetry: The input's own crystal symmetry (before any box,
    e.g. reduce_hydrogen.get_output_crystal_symmetry()): the Optimizer then
    sees the symmetry copies of the whole residue groups with an atom within
    3.6 A of the model (reduce_hydrogen.symmetry_copies()), so H
    orientations and flips account for crystal contacts, as reduce2 does by
    default. None (default): no copies. No copies either without a unit cell
    or with the CRYST1 1 1 1 placeholder. Not for a map's box, which is not a
    lattice.
  :param input_crystal_symmetry: The symmetry placement searches for metal
    contacts: 'from_model' (default) reads it from the model, as before;
    None: no symmetry (map input, or a model without a real cell); or a
    symmetry.
  :param report: None, or a group_args with the lists flips, metal_amines_nh2
    and symmetry_copies, which are extended: flips, one key (model id, chain,
    resseq, icode, resname, altloc, 'amide' or 'His') per Asn/Gln/His atom
    group whose final heavy atoms are flipped against the input
    (flipped_residues()); metal_amines_nh2, (text, contact) per amine placed
    as NH2, as in place_hydrogens.metal_amine_converted_text;
    symmetry_copies, one line per model on the copies used or why none.
    With do_flips=False a His can still be flipped, so that a ring N binds a
    metal ion (the Optimizer's ion lock-down); it is then in flips too. With
    optimize_his_protonation=True it is not flipped, and nothing is.
  :param ccd_message_out: stream for the message of the CCD reader about an
    entry it cannot read (None: stdout)."""
  from mmtbx.hydrogens import reduce_hydrogen
  if log is None: log = sys.stdout
  if probe_phil is None: probe_phil = default_probe_phil()

  hierarchy = model.get_hierarchy()
  # the input's flip atoms, to decide the flips from the final model
  before = _flip_sites(hierarchy) if report is not None else None
  if len(hierarchy.models()) > 1:
    # One model at a time: superimposed ensemble models make whole-file
    # restraints quadratic in the model count, and placement and flip
    # optimization are per-model operations anyway.
    cs = model.crystal_symmetry()
    ro = model.get_restraint_objects()
    combined = iotbx.pdb.hierarchy.root()
    for m in hierarchy.models():
      r = iotbx.pdb.hierarchy.root()
      r.append_model(m.detached_copy())
      sub = mmtbx.model.manager(
        model_input       = None,
        pdb_hierarchy     = r,
        stop_for_unknowns = False,
        crystal_symmetry  = cs,
        restraint_objects = ro,
        log               = None)
      sub = _place_and_optimize_core(
        sub, do_flips, nuclear, keep_existing_H, probe_phil,
        raise_on_missing, log, optimize_his_protonation,
        metal_bound_amines_as_nh2, crystal_symmetry, report,
        input_crystal_symmetry, ccd_message_out)
      sub_model = sub.get_hierarchy().models()[0].detached_copy()
      sub_model.id = m.id
      combined.append_model(sub_model)
    model = mmtbx.model.manager(
      model_input       = None,
      pdb_hierarchy     = combined,
      stop_for_unknowns = False,
      crystal_symmetry  = cs,
      restraint_objects = ro,
      log               = None)
  else:
    model = _place_and_optimize_core(
      model, do_flips, nuclear, keep_existing_H, probe_phil,
      raise_on_missing, log, optimize_his_protonation,
      metal_bound_amines_as_nh2, crystal_symmetry, report,
      input_crystal_symmetry, ccd_message_out)

  # Re-process for output safety (avoids a pair_proxies crash when writing
  # mmCIF).  Interpretation-only, which stays linear in the model count.
  model.get_hierarchy().sort_atoms_in_place()
  model.get_hierarchy().atoms().reset_serial()
  p = reduce_hydrogen.get_reduce_pdb_interpretation_params(nuclear)
  p.pdb_interpretation.flip_symmetric_amino_acids               = False
  p.pdb_interpretation.disable_uc_volume_vs_n_atoms_check       = True
  p.pdb_interpretation.allow_polymer_cross_special_position     = True
  p.pdb_interpretation.clash_guard.nonbonded_distance_threshold = None
  p.pdb_interpretation.proceed_with_excessive_length_bonds      = True
  model.set_stop_for_unknowns(stop_for_unknowns)
  model.process(make_restraints=False, pdb_interpretation_params=p)
  if report is not None:
    report.flips.extend(flipped_residues(before,
      _flip_sites(model.get_hierarchy())))
  return model

def hierarchy_with_hydrogens(pdb_hierarchy, crystal_symmetry,
      restraint_objects=None, monomer_parameters=None, nuclear=False,
      do_flips=False):
  """Copy of pdb_hierarchy with H added by reduce2 (existing H are replaced),
  for clash analysis of a model without touching it. Best effort: residues
  without restraints get no H. With do_flips=False each His ring keeps its
  input orientation and its protonation (HD1, HE2 or both) is chosen
  (optimize_his_protonation of place_and_optimize_hydrogens())."""
  from libtbx.utils import null_out
  if pdb_hierarchy.atoms_size() == 0: return pdb_hierarchy.deep_copy()
  m = mmtbx.model.manager(
    model_input        = None,
    pdb_hierarchy      = pdb_hierarchy.deep_copy(),
    crystal_symmetry   = crystal_symmetry,
    restraint_objects  = restraint_objects,
    monomer_parameters = monomer_parameters,
    stop_for_unknowns  = False,
    log                = null_out())
  return place_and_optimize_hydrogens(
    model            = m,
    do_flips         = do_flips,
    nuclear          = nuclear,
    raise_on_missing = False,
    optimize_his_protonation = True,
    log              = null_out()).get_hierarchy()

def add_hydrogens(model, old=None, do_flips=False, nuclear=False,
                  keep_existing_H=False, probe_phil=None, log=None):
  """Central reduce1/reduce2 switch. old=None -> use_old_reduce().
  Returns a model with hydrogens either way. With reduce2 and do_flips=False
  the protonation of each His is chosen in its input orientation
  (optimize_his_protonation of place_and_optimize_hydrogens()), unless
  keep_existing_H=True: the choice could take away a ring H of the input."""
  if old is None: old = use_old_reduce()
  if not old:
    return place_and_optimize_hydrogens(
      model=model, do_flips=do_flips, nuclear=nuclear,
      keep_existing_H=keep_existing_H, probe_phil=probe_phil, log=log,
      optimize_his_protonation=not keep_existing_H)
  return _add_hydrogens_reduce1(
    model=model, do_flips=do_flips, nuclear=nuclear, log=log)

def _add_hydrogens_reduce1(model, do_flips=False, nuclear=False, log=None):
  """Legacy reduce1 path (molprobity.reduce) wrapped at the model level"""
  import iotbx.pdb
  import mmtbx.model
  from mmtbx.utils import run_reduce_with_timeout
  from mmtbx.validation.clashscore import check_and_report_reduce_failure
  cryst_sym = model.crystal_symmetry()
  build = "-oh -his -flip -keep -allalt -limit120"
  if not do_flips: build += " -pen9999"
  build += " -nuc -" if nuclear else " -"
  pdb_in = model.get_hierarchy().as_pdb_string(crystal_symmetry=cryst_sym)
  clean = run_reduce_with_timeout(parameters=" -quiet -trim -", stdin_lines=pdb_in)
  check_and_report_reduce_failure(clean, pdb_in, "reduce_fail.pdb")
  built = run_reduce_with_timeout(
    parameters=build, stdin_lines="\n".join(clean.stdout_lines))
  check_and_report_reduce_failure(built, pdb_in, "reduce_fail.pdb")
  return mmtbx.model.manager(
    model_input      = iotbx.pdb.input(
      source_info="reduce1", lines="\n".join(built.stdout_lines)),
    crystal_symmetry = cryst_sym,
    log              = log)

def get_nqh_flips_reduce2(model, probe_phil=None):
  """Decision-only NQH flip detector via reduce2's Optimizer.

  PRECONDITION: `model` already has hydrogens and has had PDB interpretation run
  (restraints present). This does NOT add hydrogens. Returns
  (user_mods, atom_notes, score_dict) matching mmtbx.rotamer.nqh.get_nqh_flips so
  flip_selected() can apply it unchanged (atom-preserving via flip_residue)
  """
  from mmtbx.reduce import Optimizers
  assert model.get_hd_selection().count(True) > 0, \
    "get_nqh_flips_reduce2 requires a model that already has hydrogens"
  if probe_phil is None: probe_phil = default_probe_phil()
  work = model.deep_copy()
  opt = Optimizers.Optimizer(
    probe_phil, True, work, modelIndex=None, altID="")
  user_mods = []
  for fm in opt.getFlippedAmides() + opt.getFlippedHistidines():
    ag    = fm.baseAtom.parent()   # atom_group    -> resname
    rg    = ag.parent()            # residue_group -> resid()
    chain = rg.parent()            # chain         -> id
    user_mods.append(
      (chain.id + rg.resid() + ag.resname + "    " + fm.alt).strip())
  return user_mods, [], {}

def accept_reduce2_flips(work_model, probe_phil=None, log=None):
  """Compute reduce2's N/Q/H flips AND optimized H for work_model via the reduce2
  Optimizer (addFlipMovers=True) and return the resulting sites_cart; the caller
  pushes them onto the live model via model.set_sites_cart. The Optimizer is run on a
  PRIVATE deep copy (see below), so the caller's model is not mutated here.
  Atom-preserving: getHydrogensToDelete is never called, so the atom content is
  unchanged. PRECONDITION: work_model already has hydrogens and restraints (PDB
  interpretation run)."""
  from mmtbx.reduce import Optimizers
  if log is None: log = sys.stdout
  if probe_phil is None: probe_phil = default_probe_phil()
  assert work_model.get_hd_selection().count(True) > 0, \
    "accept_reduce2_flips requires a model that already has hydrogens"
  # Run the Optimizer on a private deep copy, never the caller's live model.
  # Optimizer.__init__ calls model.setup_riding_h_manager() (Optimizers.py), which
  # CREATES a riding_h_manager on whatever model it is given. In reciprocal
  # phenix.refine the per-macro-cycle "Setup riding H model" step is the designated
  # creator and asserts riding_h_manager is None; it runs only in some macro cycles
  # while the N/Q/H flip runs every cycle, so optimizing the live model in place
  # would leave a stray manager that crashes that later assert. (The decision-only
  # path, get_nqh_flips_reduce2, deep-copies for the same reason.)
  reduce_model = work_model.deep_copy()
  opt = Optimizers.Optimizer(probe_phil, True, reduce_model, modelIndex=None, altID="")
  print("Total number of N/Q/H flips: %d" % (
    len(opt.getFlippedAmides()) + len(opt.getFlippedHistidines())), file=log)
  return reduce_model.get_sites_cart()
