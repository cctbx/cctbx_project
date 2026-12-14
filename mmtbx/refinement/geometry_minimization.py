from __future__ import absolute_import, division, print_function
from cctbx import geometry_restraints
import cctbx.geometry_restraints.lbfgs
import mmtbx.refinement.minimization_ncs_constraints
import scitbx.lbfgs
import sys
import mmtbx.utils
from scitbx.array_family import flex
from mmtbx import monomer_library
from six.moves import range

class lbfgs(geometry_restraints.lbfgs.lbfgs):

  def __init__(self,
        sites_cart,
        geometry_restraints_manager,
        geometry_restraints_flags,
        lbfgs_termination_params,
        correct_special_position_tolerance,
        riding_h_manager=None,
        sites_cart_selection=None,
        lbfgs_exception_handling_params=None,
        rmsd_bonds_termination_cutoff=0,
        rmsd_angles_termination_cutoff=0,
        states_collector=None,
        site_labels=None):
    self.rmsd_bonds_termination_cutoff = rmsd_bonds_termination_cutoff
    self.rmsd_angles_termination_cutoff = rmsd_angles_termination_cutoff
    self.states_collector = states_collector
    geometry_restraints.lbfgs.lbfgs.__init__(self,
      sites_cart=sites_cart,
      riding_h_manager = riding_h_manager,
      correct_special_position_tolerance=correct_special_position_tolerance,
      geometry_restraints_manager=geometry_restraints_manager,
      geometry_restraints_flags=geometry_restraints_flags,
      lbfgs_termination_params=lbfgs_termination_params,
      sites_cart_selection=sites_cart_selection,
      lbfgs_exception_handling_params=lbfgs_exception_handling_params,
      site_labels=site_labels,
      states_collector=states_collector)

  def callback_after_step(self, minimizer):
    self.apply_shifts()
    if([self.rmsd_angles, self.rmsd_bonds].count(None) == 0):
      if(self.rmsd_angles < self.rmsd_angles_termination_cutoff and
         self.rmsd_bonds < self.rmsd_bonds_termination_cutoff):
        return True

def add_rotamer_restraints(
      pdb_hierarchy,
      restraints_manager,
      selection,
      sigma,
      mode=None,
      accept_allowed=True,
      mon_lib_srv=None,
      rotamer_manager=None):
  if(mode is not None):
    pdb_hierarchy_for_proxies = mmtbx.utils.switch_rotamers(
      pdb_hierarchy  = pdb_hierarchy.deep_copy(),
      mode           = mode,
      accept_allowed = accept_allowed,
      selection      = selection,
      mon_lib_srv    = mon_lib_srv,
      rotamer_manager= rotamer_manager)
  else:
    pdb_hierarchy_for_proxies = pdb_hierarchy.deep_copy()
  sc = pdb_hierarchy_for_proxies.atoms().extract_xyz()
  if selection is not None:
    sc = sc.select(selection)
  restraints_manager.geometry.add_chi_torsion_restraints_in_place(
    pdb_hierarchy   = pdb_hierarchy_for_proxies,
    sites_cart      = sc,
    selection       = selection,
    chi_angles_only = True,
    sigma           = sigma)
  return pdb_hierarchy_for_proxies, restraints_manager

class run2(object):
  def __init__(self,
               restraints_manager,
               pdb_hierarchy,
               correct_special_position_tolerance,
               riding_h_manager               = None,
               ncs_restraints_group_list      = [], # These are actually for NCS CONSTRAINTS!
               max_number_of_iterations       = 500,
               number_of_macro_cycles         = 5,
               selection                      = None,
               bond                           = False,
               nonbonded                      = False,
               angle                          = False,
               dihedral                       = False,
               chirality                      = False,
               planarity                      = False,
               parallelity                    = False,
               rmsd_bonds_termination_cutoff  = 0,
               rmsd_angles_termination_cutoff = 0,
               alternate_nonbonded_off_on     = False,
               cdl                            = False,
               rdl                            = False,
               correct_hydrogens              = False,
               fix_rotamer_outliers           = True,
               allow_allowed_rotamers         = True,
               states_collector               = None,
               log                            = None,
               mon_lib_srv                    = None,
               ias_selection                  = None,
               ):
    self.log = log
    if self.log is None:
      self.log = sys.stdout
    self.pdb_hierarchy = pdb_hierarchy
    self.ias_selection = ias_selection
    self.minimized = None
    self.mon_lib_srv = mon_lib_srv
    if self.mon_lib_srv is None:
      self.mon_lib_srv = monomer_library.server.server()
    self.restraints_manager = restraints_manager
    assert max_number_of_iterations+number_of_macro_cycles > 0
    assert [bond,nonbonded,angle,dihedral,chirality,planarity,
            parallelity].count(False) < 7
    self.cdl_proxies = None
    self.rdl_proxies = None
    self.rotamer_manager = None
    if fix_rotamer_outliers:
      from mmtbx.rotamer.rotamer_eval import RotamerEval
      self.rotamer_manager = RotamerEval(mon_lib_srv=self.mon_lib_srv)
    if(cdl):
      from mmtbx.conformation_dependent_library.cdl_setup import setup_restraints
      self.cdl_proxies = setup_restraints(self.restraints_manager.geometry)
    self.correct_hydrogens = correct_hydrogens
    if(alternate_nonbonded_off_on and number_of_macro_cycles % 2 != 0):
      number_of_macro_cycles += 1
    import scitbx.lbfgs
    lbfgs_termination_params = scitbx.lbfgs.termination_parameters(
      max_iterations = max_number_of_iterations)
    exception_handling_params = scitbx.lbfgs.exception_handling_parameters(
      ignore_line_search_failed_step_at_lower_bound = True)
    geometry_restraints_flags = geometry_restraints.flags.flags(
      bond               = bond,
      nonbonded          = nonbonded,
      angle              = angle,
      dihedral           = dihedral,
      chirality          = chirality,
      planarity          = planarity,
      parallelity        = parallelity,
      reference_coordinate = True,
      reference_dihedral = True,
      bond_similarity    = True,
      ramachandran_restraints = True)
    self.update_cdl_restraints()
    self.show()
    for i_macro_cycle in range(number_of_macro_cycles):
      print("  macro-cycle:", i_macro_cycle, file=self.log)
      self.restraints_manager.geometry.update_ramachandran_restraints_phi_psi_targets(
        hierarchy=self.pdb_hierarchy)
      if(alternate_nonbonded_off_on and i_macro_cycle<=number_of_macro_cycles/2):
        geometry_restraints_flags.nonbonded = bool(i_macro_cycle % 2)
      self.update_cdl_restraints(macro_cycle=i_macro_cycle)
      if(fix_rotamer_outliers):
        junk, self.restraints_manager = add_rotamer_restraints(
          pdb_hierarchy      = self.pdb_hierarchy,
          restraints_manager = self.restraints_manager,
          selection          = selection,
          sigma              = 10,
          mode               = "fix_outliers",
          accept_allowed     = allow_allowed_rotamers,
          mon_lib_srv        = self.mon_lib_srv,
          rotamer_manager    = self.rotamer_manager)
      sites_cart = self.pdb_hierarchy.atoms().extract_xyz()
      if rdl:
        self.updaterdl(prefix="Update RDL restraints")
      if (ncs_restraints_group_list is not None
          and len(ncs_restraints_group_list)) > 0:
        # do ncs minimization
        print("Using NCS constraints.", file=self.log)
        xrs = self.pdb_hierarchy.extract_xray_structure().deep_copy_scatterers()
        refine_selection = flex.size_t(range(xrs.scatterers().size()))
        tfg_obj = mmtbx.refinement.minimization_ncs_constraints.\
            target_function_and_grads_geometry_minimization(
                xray_structure=xrs,
                ncs_restraints_group_list=ncs_restraints_group_list, # CONSTRAINTS
                refine_selection=refine_selection,
                restraints_manager=self.restraints_manager.geometry,
                refine_sites=True,
                refine_transformations=False,
                )
        minimized = mmtbx.refinement.minimization_ncs_constraints.lbfgs(
          target_and_grads_object      = tfg_obj,
          xray_structure               = xrs,
          ncs_restraints_group_list    = ncs_restraints_group_list, # CONSTRAINTS
          refine_selection             = refine_selection,
          finite_grad_differences_test = False,
          max_iterations               = max_number_of_iterations,
          refine_sites                 = True,
          refine_transformations       = False)
        self.pdb_hierarchy.adopt_xray_structure(xrs)
      else:
        sites_cart_orig = sites_cart.deep_copy()
        if ias_selection is not None and ias_selection.count(True) > 0:
          sites_cart = sites_cart.select(~ias_selection)
        self.minimized = lbfgs(
          sites_cart                      = sites_cart,
          riding_h_manager                = riding_h_manager,
          correct_special_position_tolerance=correct_special_position_tolerance,
          geometry_restraints_manager     = restraints_manager.geometry,
          geometry_restraints_flags       = geometry_restraints_flags,
          lbfgs_termination_params        = lbfgs_termination_params,
          lbfgs_exception_handling_params = exception_handling_params,
          sites_cart_selection            = selection,
          rmsd_bonds_termination_cutoff   = rmsd_bonds_termination_cutoff,
          rmsd_angles_termination_cutoff  = rmsd_angles_termination_cutoff,
          states_collector                = states_collector,
          site_labels                     = None)
        if(ias_selection is not None):
          for i_seq, ias_s in enumerate(ias_selection): # assumes that IAS appended to the back
            if(not ias_s):
              sites_cart_orig[i_seq] = sites_cart[i_seq]
        else:
          sites_cart_orig = sites_cart
        self.pdb_hierarchy.atoms().set_xyz(sites_cart_orig)
      self.show()
      self.log.flush()
      geometry_restraints_flags.nonbonded = nonbonded
      lbfgs_termination_params = scitbx.lbfgs.termination_parameters(
          max_iterations = max_number_of_iterations)

  def update_cdl_restraints(self, macro_cycle=None):
    if(self.cdl_proxies is not None):
      from mmtbx.conformation_dependent_library import update_restraints
      if(macro_cycle is None):
        rc = update_restraints(
          self.pdb_hierarchy,
          self.restraints_manager.geometry,
          cdl_proxies=self.cdl_proxies,
          log=self.log,
          verbose=False)
      elif(macro_cycle>0):
        rc = update_restraints(
          self.pdb_hierarchy,
          self.restraints_manager.geometry,
          sites_cart=self.pdb_hierarchy.atoms().extract_xyz(),
          cdl_proxies=self.cdl_proxies,
          log=self.log,
          verbose=False)

  def updaterdl(self, prefix):
    if self.restraints_manager is None: return
    from mmtbx.conformation_dependent_library import rotamers
    from mmtbx.refinement import print_statistics
    print_statistics.make_header(prefix, out=self.log)
    self.rdl_proxies = None #rotamers.setup_restraints(result)
    rc = rotamers.update_restraints(
      self.pdb_hierarchy,
      self.restraints_manager.geometry,
      current_geometry=self.pdb_hierarchy.extract_xray_structure(),
      rdl_proxies=self.rdl_proxies,
      log=self.log,
      verbose=False,
      )
    print("="*79, file=self.log)
    return rc

  def show(self):
    es = self.restraints_manager.geometry.energies_sites(
      sites_cart = self.pdb_hierarchy.atoms().extract_xyz(),
      compute_gradients = False)
    es.show(prefix="    ", f=self.log)


def minimize_wrapper_for_ramachandran(
    model,
    original_pdb_h,
    excl_string_selection,
    processed_pdb_file = None,
    log=None,
    reference_rotamers = True,
    number_of_cycles=1,
    run_first_minimization_without_reference=False,
    oldfield_weight_scale=3,
    oldfield_plot_cutoff=0.03,
    nonbonded_weight=500,
    reference_sigma=0.7):
  """ Wrapper around geometry minimization specifically tuned for eliminating
  Ramachandran outliers.
  probably not working anymore... no processed_pdb_file available.
  WARNING: no setting sites_cart at the end...
  """
  grm = model.get_restraints_manager()
  assert grm is not None
  from mmtbx.geometry_restraints import reference
  from mmtbx.geometry_restraints.torsion_restraints.reference_model import \
      reference_model, reference_model_params
  from libtbx.utils import null_out
  from scitbx.array_family import flex
  if log is None:
    log = null_out()
  # assert hierarchy.atoms_size()==xrs.scatterers().size(), "%d %d" % (
  #     hierarchy.atoms_size(), xrs.scatterers().size())

  ncs_restraints_group_list = model.get_ncs_groups()
  if ncs_restraints_group_list is None:
    ncs_restraints_group_list = []

  grm.geometry.pair_proxies(
      sites_cart=model.get_sites_cart())
  grm.geometry.update_ramachandran_restraints_phi_psi_targets(
      hierarchy=model.get_hierarchy())

  if reference_rotamers and original_pdb_h is not None:
    # make selection excluding rotamer outliers
    from mmtbx.rotamer.rotamer_eval import RotamerEval
    # print "Excluding rotamer outliers"
    rotamer_manager = model.get_rotamer_manager()
    non_rot_outliers_selection = flex.bool(model.get_number_of_atoms(), False)
    for m in original_pdb_h.models():
      for chain in m.chains():
        for conf in chain.conformers():
          for res in conf.residues():
            ev = rotamer_manager.evaluate_residue_2(res)
            if ev != "OUTLIER" or ev is None:
              for a in res.atoms():
                non_rot_outliers_selection[a.i_seq] = True
            # else:
            #   print "  ", res.id_str()

    if processed_pdb_file is not None:
      rm_params = reference_model_params.extract()
      rm_params.reference_model.enabled=True
      rm_params.reference_model.strict_rotamer_matching=False
      rm_params.reference_model.main_chain=False
      # side_chain is off by default, and main_chain=False alone would leave
      # both filters off, which generates no proxies at all. Here we want
      # exactly the side chains.
      rm_params.reference_model.side_chain=True
      rm = reference_model(
        processed_pdb_file=processed_pdb_file,
        reference_file_list=None,
        reference_hierarchy_list=[original_pdb_h],
        mon_lib_srv=model.get_mon_lib_srv(),
        ener_lib=model.get_ener_lib(),
        has_hd=None,
        params=rm_params.reference_model,
        selection=non_rot_outliers_selection,
        log=log)
      rm.show_reference_summary(log=log)
      grm.geometry.adopt_reference_dihedral_manager(rm)

  # dealing with SS
  if model.get_ss_annotation() is not None:
    from mmtbx.secondary_structure import manager
    ss_manager = manager(
        pdb_hierarchy=model.get_hierarchy(),
        geometry_restraints_manager=grm.geometry,
        sec_str_from_pdb_file=model.get_ss_annotation(),
        params=None,
        mon_lib_srv=model.get_mon_lib_srv(),
        verbose=-1,
        log=log)
    grm.geometry.set_secondary_structure_restraints(
        ss_manager=ss_manager,
        hierarchy=model.get_hierarchy(),
        log=log)

  if run_first_minimization_without_reference:
    obj = run2(
      restraints_manager=grm,
      pdb_hierarchy=model.get_hierarchy(),
      correct_special_position_tolerance=1.0,
      ncs_restraints_group_list=ncs_restraints_group_list,
      max_number_of_iterations=300,
      number_of_macro_cycles=number_of_cycles,
      bond=True,
      nonbonded=True,
      angle=True,
      dihedral=True,
      chirality=True,
      planarity=True,
      fix_rotamer_outliers=True,
      log=log)

  if original_pdb_h is not None:
    if not excl_string_selection or len(excl_string_selection) == 0:
      excl_string_selection = "all"
    asc = original_pdb_h.atom_selection_cache()
    sel = asc.selection("(%s) and (name CA or name C or name N or name O)" % excl_string_selection)

    grm.geometry.append_reference_coordinate_restraints_in_place(
        reference.add_coordinate_restraints(
            sites_cart = original_pdb_h.atoms().extract_xyz().select(sel),
            selection  = sel,
            sigma      = reference_sigma,
            top_out_potential=True))

  obj = run2(
      restraints_manager       = grm,
      pdb_hierarchy            = model.get_hierarchy(),
      correct_special_position_tolerance = 1.0,
      ncs_restraints_group_list=ncs_restraints_group_list,
      max_number_of_iterations = 300,
      number_of_macro_cycles   = number_of_cycles,
      bond                     = True,
      nonbonded                = True,
      angle                    = True,
      dihedral                 = True,
      chirality                = True,
      planarity                = True,
      fix_rotamer_outliers     = True,
      log                      = log)
  grm.geometry.reference_dihedral_manager=None

def geometry_violations(geometry_restraints_manager, sites_cart,
                        bond_z_max=6.0, clash_overlap_max=1.0,
                        metal_short_max=0.5, metal_short_resolved=0.2,
                        resolving=None):
  """
  Bond outliers and clashes of the geometry restraints.

  The bonds are the covalent ones and those to a coordinated metal. A
  covalent bond is judged in sigmas. A bond to a metal is judged in A and
  only when too short: its ideal length and sigma depend on the metal site
  and are not reliable to a few sigmas (Zn-N(His) of 2.0 A is fine with an
  ideal of 2.3 A), while a collapsed one (1nlt: Zn-S(Cys) of 1.4 A) puts
  the ligand atoms into bonding distance of each other.

  Parameters
  ----------
  geometry_restraints_manager : cctbx.geometry_restraints.manager.manager
    Restraints to evaluate.
  sites_cart : flex.vec3_double
    Cartesian coordinates of all atoms of the restraints.
  bond_z_max : float
    A covalent bond is an outlier when its deviation from the ideal length
    exceeds this many sigmas.
  clash_overlap_max : float
    A nonbonded pair is a clash when its distance is more than this (A)
    below the van der Waals distance of the restraint.
  metal_short_max : float
    A bond to a coordinated metal is an outlier when it is more than this
    (A) shorter than its ideal length.
  metal_short_resolved : float
    The same limit for the bonds of resolving.
  resolving : set of (i_seq, j_seq), optional
    Bonds to a metal that are being regularized (the outliers of the
    starting model, i_seqs as returned in bonds): they stay outliers until
    within metal_short_resolved of the ideal length, so that the
    minimization does not stop at metal_short_max.

  Returns
  -------
  libtbx.group_args
    bonds: list of (i_seq, j_seq, z). clashes: list of (i_seq, j_seq,
    overlap, rt_mx), rt_mx None for a pair in the asymmetric unit and the
    symmetry operation of the mate of j_seq otherwise.
  """
  from libtbx import group_args
  from cctbx.geometry_restraints.linking_class import linking_class
  origin_ids = linking_class()
  covalent = origin_ids.get_origin_id('covalent geometry')
  metal = origin_ids.get_origin_id('metal coordination')
  pair_proxies = geometry_restraints_manager.pair_proxies(
    sites_cart=sites_cart)
  bonds = []
  bp = pair_proxies.bond_proxies
  if(bp is not None and bp.n_total() > 0):
    # z = |delta| / sigma = sqrt(weight * delta^2) = sqrt(residual), all in
    # C++; only the outliers are visited (a loop over all proxies costs
    # 0.1 s per call on 8000 atoms, and the minimizer calls this every step).
    z = flex.sqrt(bp.residuals(sites_cart=sites_cart))
    # ideal - model: positive for a bond that is too short
    short = bp.deltas(sites_cart=sites_cart)
    short_min = metal_short_max
    if(resolving): short_min = min(short_min, metal_short_resolved)
    n_simple = bp.simple.size()
    for k in ((z > bond_z_max) | (short > short_min)).iselection():
      if(k < n_simple):
        proxy = bp.simple[k]
        i_seq, j_seq = proxy.i_seqs
      else:
        proxy = bp.asu[k-n_simple]
        i_seq, j_seq = proxy.i_seq, proxy.j_seq
      if(proxy.origin_id == covalent):
        if(z[k] <= bond_z_max): continue
      elif(proxy.origin_id == metal):
        short_max = metal_short_max
        if(resolving and (i_seq, j_seq) in resolving):
          short_max = metal_short_resolved
        if(short[k] <= short_max): continue
      else:
        continue
      bonds.append((i_seq, j_seq, z[k]))
  clashes = []
  nbp = pair_proxies.nonbonded_proxies
  if(nbp is not None and nbp.n_total() > 0):
    deltas = geometry_restraints.nonbonded_deltas(
      sites_cart=sites_cart, sorted_asu_proxies=nbp)
    # Only pairs closer than this can overlap by more than clash_overlap_max.
    candidates = (deltas < nbp.max_vdw_distance - clash_overlap_max)
    n_simple = nbp.simple.size()
    asu_mappings = None
    if(nbp.asu.size() > 0): asu_mappings = nbp.asu_mappings()
    for k in candidates.iselection():
      rt_mx = None
      if(k < n_simple):
        proxy = nbp.simple[k]
        i_seq, j_seq = proxy.i_seqs
      else:
        proxy = nbp.asu[k-n_simple]
        i_seq, j_seq = proxy.i_seq, proxy.j_seq
        rt_mx = asu_mappings.get_rt_mx_ji(pair=proxy)
      overlap = proxy.vdw_distance - deltas[k]
      if(overlap > clash_overlap_max):
        clashes.append((i_seq, j_seq, overlap, rt_mx))
  return group_args(bonds=bonds, clashes=clashes)

def violations_size(violations, bond_z_max=6.0, clash_overlap_max=1.0):
  """
  Size of the violations of geometry_violations: the sum of the bond
  deviations in units of bond_z_max and of the clash overlaps in units of
  clash_overlap_max (as they are for a limit of 0). It tells apart two
  sets of the same number of violations.
  """
  if(bond_z_max <= 0): bond_z_max = 1.0
  if(clash_overlap_max <= 0): clash_overlap_max = 1.0
  result = 0.0
  for i_seq, j_seq, z in violations.bonds:
    result += z / bond_z_max
  for i_seq, j_seq, overlap, rt_mx in violations.clashes:
    result += overlap / clash_overlap_max
  return result

def mean_and_max_shift(sites_cart, sites_cart_start, selection):
  """
  Mean and maximum distance (A) of the selected sites from their start.
  """
  d = (sites_cart - sites_cart_start).norms().select(selection)
  return flex.mean_default(d, 0.0), flex.max_default(d, 0.0)

class regularizing_lbfgs(geometry_restraints.lbfgs.lbfgs):
  # A violation that no moving atom takes part in keeps its size to
  # rounding: such a step is not better than the one before it.
  size_tolerance = 1.e-3
  """
  Geometry minimization that stops at the first step without bond outliers
  and clashes (geometry_violations), or at the first step where the mean or
  the maximum shift of the selected atoms from their start exceeds its
  budget.

  Parameters
  ----------
  sites_cart : flex.vec3_double
    Starting coordinates, replaced in place by the final ones.
  sites_cart_start : flex.vec3_double
    Coordinates the shifts are measured from.
  shift_selection : flex.bool
    Atoms the shifts are measured over (the moving non-H atoms).
  geometry_restraints_manager : cctbx.geometry_restraints.manager.manager
  geometry_restraints_flags : cctbx.geometry_restraints.flags.flags
  riding_h_manager : mmtbx.hydrogens.riding.manager, optional
  sites_cart_selection : flex.bool, optional
    Atoms allowed to move. None: all.
  max_iterations : int
  bond_z_max, clash_overlap_max : float
    As for geometry_violations.
  mean_shift_max, max_shift_max : float or None
    Shift budget (A). None: no limit.
  stop_when_regular : bool
    False: the violations do not stop the minimization.
  resolving : set of (i_seq, j_seq), optional
    As for geometry_violations.
  n_violations_fewest : int, optional
    The smallest number of violations before this minimization (at the
    start, or in an earlier minimization of the same model). None: not
    followed.
  violations_size_fewest : float, optional
    violations_size of the coordinates with n_violations_fewest. None with
    n_violations_fewest given: not known, the first step with as many
    violations is taken as smaller.

  Attributes
  ----------
  n_iterations : int
  n_violations_fewest : int or None
    The smallest number of violations so far.
  violations_size_fewest : float or None
    The smallest violations_size among the coordinates with
    n_violations_fewest.
  sites_cart_fewest : flex.vec3_double or None
    Coordinates of the best step of this minimization: fewer violations
    than any before it or, with as many, a size smaller by more than
    size_tolerance. None if no step was better than what
    n_violations_fewest and violations_size_fewest describe.
  violations : libtbx.group_args or None
    geometry_violations at the last step.
  mean_shift, max_shift : float
    Shifts at the last step.
  stopped : str or None
    "regular" (no violations left), "shift" (budget exceeded), or None
    (converged or max_iterations reached).
  """

  def __init__(self, sites_cart, sites_cart_start, shift_selection,
               geometry_restraints_manager, geometry_restraints_flags,
               riding_h_manager=None, sites_cart_selection=None,
               max_iterations=500, bond_z_max=6.0, clash_overlap_max=1.0,
               mean_shift_max=0.3, max_shift_max=1.0,
               stop_when_regular=True, resolving=None,
               n_violations_fewest=None, violations_size_fewest=None):
    self.sites_cart_start = sites_cart_start
    self.n_violations_fewest = n_violations_fewest
    self.violations_size_fewest = violations_size_fewest
    if(n_violations_fewest is not None and violations_size_fewest is None):
      self.violations_size_fewest = float("inf")
    self.sites_cart_fewest = None
    self.resolving = resolving
    self.shift_selection = shift_selection
    self.bond_z_max = bond_z_max
    self.clash_overlap_max = clash_overlap_max
    self.mean_shift_max = mean_shift_max
    self.max_shift_max = max_shift_max
    self.stop_when_regular = stop_when_regular
    self.n_iterations = 0
    self.violations = None
    self.mean_shift = 0.0
    self.max_shift = 0.0
    self.stopped = None
    geometry_restraints.lbfgs.lbfgs.__init__(self,
      sites_cart                  = sites_cart,
      geometry_restraints_manager = geometry_restraints_manager,
      riding_h_manager            = riding_h_manager,
      geometry_restraints_flags   = geometry_restraints_flags,
      lbfgs_termination_params    = scitbx.lbfgs.termination_parameters(
        max_iterations = max_iterations),
      lbfgs_exception_handling_params = \
        scitbx.lbfgs.exception_handling_parameters(
          ignore_line_search_failed_step_at_lower_bound = True),
      sites_cart_selection        = sites_cart_selection)

  def callback_after_step(self, minimizer):
    self.apply_shifts()
    self.n_iterations += 1
    sites_cart = self.tmp.sites_shifted
    self.violations = geometry_violations(
      geometry_restraints_manager = self.tmp.geometry_restraints_manager,
      sites_cart                  = sites_cart,
      bond_z_max                  = self.bond_z_max,
      clash_overlap_max           = self.clash_overlap_max,
      resolving                   = self.resolving)
    self.mean_shift, self.max_shift = mean_and_max_shift(
      sites_cart, self.sites_cart_start, self.shift_selection)
    n = len(self.violations.bonds) + len(self.violations.clashes)
    if(self.n_violations_fewest is not None):
      size = violations_size(
        violations        = self.violations,
        bond_z_max        = self.bond_z_max,
        clash_overlap_max = self.clash_overlap_max)
      if(n < self.n_violations_fewest or
         (n == self.n_violations_fewest and
          size < self.violations_size_fewest - self.size_tolerance)):
        self.n_violations_fewest = n
        self.violations_size_fewest = size
        self.sites_cart_fewest = sites_cart.deep_copy()
    if(self.stop_when_regular and n == 0):
      self.stopped = "regular"
      return True
    if((self.mean_shift_max is not None and
        self.mean_shift > self.mean_shift_max) or
       (self.max_shift_max is not None and
        self.max_shift > self.max_shift_max)):
      self.stopped = "shift"
      return True
    return False

def regularize(geometry_restraints_manager, sites_cart, selection=None,
               hd_selection=None, riding_h_manager=None, bond_z_max=6.0,
               clash_overlap_max=1.0, mean_shift_max=0.3, max_shift_max=1.0,
               max_iterations=500,
               reference_sigmas=(0.05, 0.1, 0.2, 0.5, None),
               stop_when_regular=True):
  """
  Minimize the geometry with the smallest shift that removes the bond
  outliers and clashes.

  The selected atoms move under all restraints of the manager plus
  Cartesian reference restraints to their starting positions. The
  minimization stops at the first step without violations
  (geometry_violations; a bond to a metal that is an outlier at the start
  counts until it is within metal_short_resolved of its ideal length). If
  it converges with violations left, the
  reference restraints are loosened (next sigma of reference_sigmas; None:
  no reference restraints) and the minimization continues. It also stops
  when the mean or the maximum shift of the moving non-H atoms exceeds its
  budget. If violations are left at the end (a clash of two atoms that do
  not move cannot be removed), the coordinates returned are those of the
  step with the fewest violations and, among the steps with as many, the
  first with the smallest ones (violations_size): the minimization after
  that step, with loose or no reference restraints, moves the model away
  from its start for nothing. If no step is better than the start, the
  starting coordinates are returned, with the riding H of
  riding_h_manager on their riding positions.
  Reference coordinate restraints already in the manager are replaced, and
  none remain at the end.

  Parameters
  ----------
  geometry_restraints_manager : cctbx.geometry_restraints.manager.manager
  sites_cart : flex.vec3_double
    Starting coordinates, not changed.
  selection : flex.bool, optional
    Atoms allowed to move. None: all.
  hd_selection : flex.bool, optional
    H and D atoms: excluded from the shifts and the reference restraints.
    None: there are none.
  riding_h_manager : mmtbx.hydrogens.riding.manager, optional
    The H it does not parameterize (water) move as free atoms; the manager
    itself is not changed.
  bond_z_max, clash_overlap_max : float
    As for geometry_violations.
  mean_shift_max, max_shift_max : float or None
    Shift budget (A) of the moving non-H atoms. None: no limit.
  max_iterations : int
    LBFGS iterations in total. Each round gets an equal share of what the
    rounds before it have left (a tight round converges slowly and must not
    use them all), so the loose rounds are always reached.
  reference_sigmas : sequence of float or None
    Sigma (A) of the reference restraints of each round.
  stop_when_regular : bool
    False: the violations do not stop the minimization, and there is one
    round only.

  Returns
  -------
  libtbx.group_args
    sites_cart (final), violations_start, violations_end
    (geometry_violations results), n_iterations, mean_shift, max_shift
    (A, moving non-H atoms).
  """
  from libtbx import group_args
  from mmtbx.geometry_restraints import reference
  grm = geometry_restraints_manager
  n_atoms = sites_cart.size()
  if(selection is None): selection = flex.bool(n_atoms, True)
  shift_selection = selection.deep_copy()
  if(hd_selection is not None): shift_selection &= ~hd_selection
  sites_cart_start = sites_cart.deep_copy()
  sites_cart = sites_cart.deep_copy()
  flags = geometry_restraints.flags.flags(
    bond                    = True,
    nonbonded               = True,
    angle                   = True,
    dihedral                = True,
    chirality               = True,
    planarity               = True,
    parallelity             = True,
    reference_coordinate    = True,
    reference_dihedral      = True,
    bond_similarity         = True,
    ramachandran_restraints = True)
  violations_start = geometry_violations(
    geometry_restraints_manager = grm,
    sites_cart                  = sites_cart,
    bond_z_max                  = bond_z_max,
    clash_overlap_max           = clash_overlap_max)
  resolving = set([(b[0], b[1]) for b in violations_start.bonds])
  n_violations_fewest = None
  violations_size_fewest = None
  sites_cart_fewest = None
  if(stop_when_regular):
    # What every step is compared with: the start as the minimizer returns
    # it at no shift, the riding H on their riding positions.
    sites_cart_fewest = sites_cart_start.deep_copy()
    violations_fewest = violations_start
    if(riding_h_manager is not None):
      riding_h_manager.idealize_riding_h_positions(
        sites_cart = sites_cart_fewest)
      violations_fewest = geometry_violations(
        geometry_restraints_manager = grm,
        sites_cart                  = sites_cart_fewest,
        bond_z_max                  = bond_z_max,
        clash_overlap_max           = clash_overlap_max)
    n_violations_fewest = len(violations_fewest.bonds) + \
                          len(violations_fewest.clashes)
    violations_size_fewest = violations_size(
      violations        = violations_fewest,
      bond_z_max        = bond_z_max,
      clash_overlap_max = clash_overlap_max)
  n_iterations = 0
  for i_round, sigma in enumerate(reference_sigmas):
    n_rounds_left = len(reference_sigmas) - i_round
    round_iterations = (max_iterations - n_iterations) // n_rounds_left
    if(round_iterations < 1): break
    grm.remove_reference_coordinate_restraints_in_place()
    if(sigma is not None):
      grm.append_reference_coordinate_restraints_in_place(
        reference.add_coordinate_restraints(
          sites_cart = sites_cart_start.select(shift_selection),
          selection  = shift_selection,
          sigma      = sigma))
    minimized = regularizing_lbfgs(
      sites_cart                  = sites_cart,
      sites_cart_start            = sites_cart_start,
      shift_selection             = shift_selection,
      geometry_restraints_manager = grm,
      geometry_restraints_flags   = flags,
      riding_h_manager            = riding_h_manager,
      sites_cart_selection        = selection,
      max_iterations              = round_iterations,
      bond_z_max                  = bond_z_max,
      clash_overlap_max           = clash_overlap_max,
      mean_shift_max              = mean_shift_max,
      max_shift_max               = max_shift_max,
      stop_when_regular           = stop_when_regular,
      resolving                   = resolving,
      n_violations_fewest         = n_violations_fewest,
      violations_size_fewest      = violations_size_fewest)
    n_iterations += minimized.n_iterations
    if(minimized.sites_cart_fewest is not None):
      n_violations_fewest = minimized.n_violations_fewest
      violations_size_fewest = minimized.violations_size_fewest
      sites_cart_fewest = minimized.sites_cart_fewest
    if(minimized.stopped is not None or n_iterations >= max_iterations or
       not stop_when_regular):
      break
  grm.remove_reference_coordinate_restraints_in_place()
  if(sites_cart_fewest is not None):
    sites_cart = sites_cart_fewest.deep_copy()
  violations_end = geometry_violations(
    geometry_restraints_manager = grm,
    sites_cart                  = sites_cart,
    bond_z_max                  = bond_z_max,
    clash_overlap_max           = clash_overlap_max,
    resolving                   = resolving)
  mean_shift, max_shift = mean_and_max_shift(
    sites_cart, sites_cart_start, shift_selection)
  return group_args(
    sites_cart       = sites_cart,
    violations_start = violations_start,
    violations_end   = violations_end,
    n_iterations     = n_iterations,
    mean_shift       = mean_shift,
    max_shift        = max_shift)
