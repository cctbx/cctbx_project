
"""
All-atom contact analysis.  Calls mmtbx.reduce functions and mmtbx.probe2 program.
This is a rewrite of the original clashscore that used stand-alone
external reduce and probe programs.
"""

from __future__ import absolute_import, division, print_function
from mmtbx.validation.clashscore import clash
from mmtbx.programs import probe2
from mmtbx.validation import validation, atoms, atom_info
from libtbx.utils import Sorry, null_out
import iotbx.pdb
import iotbx.cli_parser
import mmtbx
import importlib.util
import os
import sys
import six
import json
import collections
import copy
import tempfile

class symmetry_clash(clash):
  """A clash of an atom of the model (atom 1) with a symmetry mate of an atom
  of the model (atom 2). The symop of atom 2 is the operator that moves it to
  where it clashes: rt_mx.as_xyz(), fractional, in the cell of the model.
  xyz lies between atom 1 and that image of atom 2.
  weight is what the clash counts in the score: 0.5 for an atom with its own
  image under an operator that is its own inverse, else 1.0. The text line
  is that of a clash, then the operator, then [weight 0.5] where it counts
  0.5."""
  __slots__ = clash.__slots__ + ["weight"]

  def operator_and_mark(self):
    return " (%s)%s" % (self.atoms_info[1].symop,
      " [weight 0.5]" if self.weight == 0.5 else "")

  def format_old(self):
    return clash.format_old(self) + self.operator_and_mark()

  def as_string(self):
    return clash.as_string(self) + self.operator_and_mark()

# The values of clash_overlap.
clash_overlap_choices = ("dots", "line_dot")
# The values of short_hydrogen_bonds.
short_hydrogen_bonds_choices = ("none", "through_h", "heavy_atoms")

def _weight_of(clashes):
  """The sum of the weights of the symmetry_clash objects."""
  return sum(c.weight for c in clashes)

def remove_models_except_index(model_manager, model_index):
    hierarchy = model_manager.get_hierarchy()
    models = hierarchy.models()
    if model_index < len(models):
        selected_model = models[model_index]
        for model in models:
            if model != selected_model:
                hierarchy.remove_model(model=model)
    return model_manager

# Parsed probe2 phil keyed by argument strings.  The per-run output file
# name is patched into each freshly extracted params object rather than
# parsed, so all models of an ensemble share one parse.
_probe2_phil_cache = {}

def _probe2_params_from_args(args, output_filename):
  """Return (master_phil, params) for the given probe2 arguments, parsing
  at most once per distinct argument list.  Each call extracts a fresh params
  object with params.output.filename set to output_filename."""
  key = tuple(args)
  cached = _probe2_phil_cache.get(key)
  if cached is None:
    parser = iotbx.cli_parser.CCTBXParser(program_class=probe2.Program,
      logger=null_out())
    parser.parse_args(list(args))
    cached = (parser.master_phil, parser.working_phil)
    _probe2_phil_cache[key] = cached
  master_phil, working_phil = cached
  params = working_phil.extract()
  params.output.filename = output_filename
  return master_phil, params

def _submodel_atom_key(atom):
  """Identity key for an atom that is stable across the models of an ensemble
  (all models in a multi-model file are required to share composition)."""
  ag = atom.parent()
  rg = ag.parent()
  chain = rg.parent()
  return (chain.id, rg.resseq, rg.icode, ag.altloc, ag.resname, atom.name)

def _atom_index_by_key(hierarchy):
  """Map each atom's identity key to its index in hierarchy.atoms() order.
  Returns None if any two atoms share a key, since the mapping would then be
  ambiguous."""
  ret = {}
  for i, a in enumerate(hierarchy.atoms()):
    key = _submodel_atom_key(a)
    if key in ret:
      return None
    ret[key] = i
  return ret

def _deep_copy_with_selection_support(model):
  """Deep-copy a processed model manager, keeping model.selection() working:
  deep_copy() drops the monomer mappings that selection keywords like
  "backbone" need, and the copy's identical atom layout keeps the original's
  valid."""
  work = model.deep_copy()
  work._all_monomer_mappings = model._all_monomer_mappings
  work.get_atom_selection_cache()
  return work

def _gather_atom_parameters(key_to_index, hierarchy):
  """Collect the coordinates, occupancies, and B factors of the atoms in the
  given single-model hierarchy, ordered by the master's atom indices.  Returns
  (sites, occs, bs) or None when the hierarchy's atoms do not correspond
  one-to-one with the master's (for example a malformed ensemble whose models
  differ in composition)."""
  from scitbx.array_family import flex
  if key_to_index is None:
    return None
  atoms = hierarchy.atoms()
  n = len(key_to_index)
  if len(atoms) != n:
    return None
  sites = flex.vec3_double(n)
  occs = flex.double(n)
  bs = flex.double(n)
  assigned = [False] * n
  for a in atoms:
    idx = key_to_index.get(_submodel_atom_key(a))
    if idx is None or assigned[idx]:
      return None
    assigned[idx] = True
    sites[idx] = a.xyz
    occs[idx] = a.occ
    bs[idx] = a.b
  return (sites, occs, bs)

def _apply_atom_parameters(manager, sites, occs, bs):
  """Write the given per-atom parameters onto the manager's atoms in index
  order, keeping the hierarchy and xray structure coordinates in sync."""
  for i, wa in enumerate(manager.get_hierarchy().atoms()):
    wa.set_occ(occs[i])
    wa.set_b(bs[i])
  manager.set_sites_cart(sites)

def _copy_of_master_with_atoms_from(processed_master, key_to_index, hierarchy):
  """Return a deep copy of the processed master model manager whose atoms carry
  the coordinates, occupancies, and B factors of the matching atoms in the given
  single-model hierarchy.  The copy keeps the master's restraints and atom-type
  information, so probe2 does not need to process it again.  Returns None when
  the hierarchy's atoms do not correspond one-to-one with the master's, in
  which case the caller should fall back to processing the model.
  """
  data = _gather_atom_parameters(key_to_index, hierarchy)
  if data is None:
    return None
  work = _deep_copy_with_selection_support(processed_master)
  _apply_atom_parameters(work, *data)
  return work

def _hierarchy_contains_waters(hierarchy):
  """True if any residue in the hierarchy is a water.  probe2's run() adds
  Phantom Hydrogens to the hierarchy of the model it is given when waters lack
  explicit Hydrogens, so a model manager may only be reused across probe2 runs
  when it contains no waters at all."""
  import iotbx.pdb
  for ag in hierarchy.atom_groups():
    if iotbx.pdb.common_residue_names_get_class(
        name=ag.resname) == "common_water":
      return True
  return False

def restraint_objects_with_ccd(model):
  """Add CCD dictionaries to the restraint objects of a model for probe2.

  For the residues known only from the CCD, these are the dictionaries that
  reduce2's placement generates. They are for placing H and for probe2's bond
  list in validation, not for refinement, and reduce2 removes them from the
  model it returns. Without RDKit there is no CCD reader, and nothing is added.
  The reader's message goes to stderr, because stdout can be the JSON.

  Parameters
  ----------
  model : mmtbx.model.manager
    Gets the dictionaries. It loses its restraints manager only when one is
    added.

  Returns
  -------
  list of (str, iotbx.cif.model.cif) or None
    All restraint objects of the model: its own and those added.
  """
  # find_spec(): "import rdkit" would load its extension modules in every run
  if importlib.util.find_spec('rdkit') is not None:
    from mmtbx.hydrogens import reduce_hydrogen
    reduce_hydrogen.add_ccd_restraint_objects(model,
      ccd_message_out=sys.stderr)
  return model.get_restraint_objects()

class clashscore2(validation):
  __slots__ = validation.__slots__ + [
    "clashscore",
    "clashscore_b_cutoff",
    "clash_dict",
    "clash_dict_b_cutoff",
    "list_dict",
    "b_factor_cutoff",
    "fast",
    "condensed_probe",
    "probe_file",
    "probe_clashscore_manager",
    "hydrogenated_model",
    "processed_model",
    "processed_master",
    "count_symmetry_clashes",
    "clash_dict_inside_model",
    "clash_dict_b_cutoff_inside_model",
    "clash_overlap",
    "short_hydrogen_bonds",
  ]
  program_description = "Analyze clashscore for protein model"
  gui_list_headers = ["Atom 1", "Atom 2", "Overlap"]
  gui_formats = ["%s", "%s", ".3f"]
  wx_column_widths = [150, 150, 150] #actually set in GUI's Molprobity/Core.py

  def get_result_class(self) : return clash

  def __init__(self,
      probe_parameters,
      data_manager,
      fast = False, # do really fast clashscore, produce only the number
      condensed_probe = False, # Use -CON for probe. Reduces output 10x.
      keep_hydrogens=True,
      nuclear=False,
      force_unique_chain_ids=False,
      time_limit=120,
      b_factor_cutoff=None,
      verbose=False,
      do_flips=False,
      save_probe_output=False,
      ignore_missing_restraints=False,
      keep_processed_model=False,
      out=sys.stdout,
      optimize_his_protonation=True, # choose His H with do_flips=False
      metal_bound_amines_as_nh2=False, # metal-bound NH3+ placed as NH2
      include_symmetric_copies=False, # H placement sees symmetry mates
      count_symmetry_clashes=False, # clashes with symmetry mates count
      clash_overlap="dots", # the dots that decide what is a clash
      short_hydrogen_bonds="none"): # which of them are clashes (line_dot)
    """
    Clashscore of the model in data_manager, calculated with mmtbx.probe2.

    Parameters
    ----------
    count_symmetry_clashes : bool
      Also count the clashes with symmetry mates, one per contact in the
      crystal: a clash is two atoms and the image of the second. They are
      counted and listed with the clashes inside the model; a clash with a
      mate is a symmetry_clash and has the operator in the symop of its
      second atom (target_symop in the JSON). A contact of
      an atom with its own image under an operator that is its own inverse
      (a twofold axis, a mirror, an inversion centre) is shared by two
      asymmetric units and counts one half; it is listed once, with
      weight 0.5, and its line in the text is marked [weight 0.5].
      A contact with a mate is left out when the occupancies of the two
      atoms sum to 1 or less, whatever their altlocs: the two need not be
      there together.
      H that are placed are placed with the mates in view. The mates are those of
      mmtbx.reduce2 (reduce_hydrogen.symmetry_copies()): the copies of
      residues with an atom within 3.6 A of the model. Known limit: two atoms
      with radii above about 2.0 A (Xe, Kr) that are 3.6 to 3.9 A apart
      across a contact, with nothing else of their residues within 3.6 A,
      are not seen. Without a unit cell, or with the CRYST1 1 1 1
      placeholder, there are no mates and the scores are those of the option
      off. The JSON says per MODEL whether mates were counted
      (symmetry_clashes_counted). With mates:
      list_dict (per MODEL), results, n_outliers (the single or the first
      MODEL): the clashes inside the model and those with mates, worst
      first;
      clash_dict, clashscore, clash_dict_b_cutoff, clashscore_b_cutoff: both;
      clash_dict_inside_model, clash_dict_b_cutoff_inside_model: the score of
      the clashes between atoms of the model as they are seen in the crystal.
      probe2 gives a dot to the atom it reaches deepest into, so an atom of a
      mate that lies between two clashing atoms of the model takes the dots
      of their clash, as a third atom of the model does. The value can
      therefore be lower than the score with the option off.
      Every MODEL is then processed at its own coordinates.
    clash_overlap : str
      The dots that decide which pairs of atoms are clashes. The line dot of
      a pair is the point of the sphere of one atom on the line to the centre
      of the other: the overlap is deepest there, whatever the orientation of
      the model. probe2 scores it by its rules for any dot (line_dots()).
      "dots": the dots of probe2's pattern.
      "line_dot": only the line dot decides, no dot of the pattern. A pair is
      a clash when its line dot is kept from at least one of the two atoms and
      the atoms overlap by 0.4 A or more. It is none when the line dot is
      masked from both: inside an atom bonded to its own, or nearer to a third
      atom.
      When two heavy atoms are closer than the smaller of their two radii,
      nothing masks the pair. It is a clash if the overlap is 0.4 A or more
      after the allowance for a hydrogen bond, where there is one, with any
      short_hydrogen_bonds. It is none where the two are bonded or their
      altlocs or occupancies rule a clash out.
      The overlap at the line dot is the sum of the radii minus the distance,
      also where one centre lies inside the other sphere. Two atoms at the
      same place have no line: their line dot is kept. The limit of 0.4 A has
      a tolerance of 1e-6 A, so that moving the model does not change a pair
      that is exactly at the limit.
      With "line_dot" the reported point of a clash (xyz, also for Coot and in
      the JSON) is its line dot. For two heavy atoms closer than the smaller
      radius that would lie beyond the other centre, so the midpoint of the
      two centres is reported. The point is for display only: it has no part
      in the masking or the score.
      Hydrogen bonds: with "dots" a pair that has hydrogen-bond dots is no
      clash. With "line_dot" two atoms that probe2 takes as hydrogen-bond
      partners (the H and the acceptor) are none, except with
      short_hydrogen_bonds="through_h".
      Water makes no dots, so no line dot either: a pair with water is judged
      from the other atom. The overlap of a clash is that of its worst dot,
      with "line_dot" that at the line dot. The output of save_probe_output
      has the dots of the pattern only.
      With "line_dot" probe2 uses the uncharged_hydrogen_cutoff and the
      charged_hydrogen_cutoff of probe_parameters, its allowances for a
      hydrogen bond. With "dots" it uses its defaults.
      With count_symmetry_clashes a contact with a mate has a line dot from
      each of its two atoms too: on the sphere of the atom of the model, on
      the line to the centre of the copy. A copy makes no dots, but masks them
      as any atom does.
    short_hydrogen_bonds : str
      Which hydrogen bonds that are too short are clashes, with
      clash_overlap="line_dot".
      "none": no rule of their own. The H and its acceptor are no clash, and
      two heavy atoms with the H of their hydrogen bond between them are none,
      because the H masks their line dot.
      "through_h": the H and its acceptor are a clash when they overlap by
      0.4 A or more after the allowance of probe2 for hydrogen bonds. The
      overlap is the one after the allowance.
      Never for a Phantom Hydrogen: probe2 ignores its bumps.
      "heavy_atoms": the H and its acceptor are no clash, as with "none".
      The line dot of two heavy atoms is not masked by an H
      that one of them carries and that is a hydrogen-bond partner of the
      other, also a Phantom Hydrogen of a water. Any other atom masks it.

    Raises
    ------
    Sorry
      With short_hydrogen_bonds other than "none": without
      clash_overlap="line_dot".
      With clash_overlap="line_dot": with fast, condensed_probe or
      probe_clashscore_manager.use_contact_records = False.
      With count_symmetry_clashes: for a model that carries a shift that is
      not zero, for a MODEL that has no restraints after it is processed, and
      with fast, condensed_probe or
      probe_clashscore_manager.use_contact_records = False.
    """
    validation.__init__(self)
    if clash_overlap not in clash_overlap_choices:
      raise Sorry("clash_overlap must be one of %s, not %s." % (
        ", ".join(clash_overlap_choices), clash_overlap))
    if short_hydrogen_bonds not in short_hydrogen_bonds_choices:
      raise Sorry("short_hydrogen_bonds must be one of %s, not %s." % (
        ", ".join(short_hydrogen_bonds_choices), short_hydrogen_bonds))
    if short_hydrogen_bonds != "none" and clash_overlap != "line_dot":
      raise Sorry("short_hydrogen_bonds=%s needs clash_overlap=line_dot." %
        short_hydrogen_bonds)
    if clash_overlap != "dots":
      # The line dots are scored with the contact records.
      refused = [name for name, value in (("fast", fast),
        ("condensed_probe", condensed_probe),
        ("probe_clashscore_manager.use_contact_records = False",
         not probe_clashscore_manager.use_contact_records)) if value]
      if refused:
        raise Sorry("clash_overlap=%s cannot be combined with %s." % (
          clash_overlap, " or ".join(refused)))
    self.b_factor_cutoff = b_factor_cutoff
    self.fast = fast
    self.condensed_probe = condensed_probe
    self.clashscore = None
    self.clashscore_b_cutoff = None
    self.clash_dict = {}
    self.clash_dict_b_cutoff = {}
    self.list_dict = {}
    self.count_symmetry_clashes = count_symmetry_clashes
    self.clash_overlap = clash_overlap
    self.short_hydrogen_bonds = short_hydrogen_bonds
    # Filled per MODEL when the clashes with symmetry mates were counted.
    self.clash_dict_inside_model = {}
    self.clash_dict_b_cutoff_inside_model = {}
    self.probe_file = None
    self.hydrogenated_model = None
    # Set only with keep_processed_model=True, as each holds a whole model with restraints.
    # Single-model input: the H-added model processed with probe2's interpretation
    # parameters and restraints, so later stages need not process it again. It stays
    # pristine (with waters probe2 runs on a copy). None otherwise.
    self.processed_model = None
    # Any input: the first model so processed. On an ensemble without waters it is
    # reused in place, so it holds the last model's coordinates; a caller writes in
    # the model it wants (see mmtbx.kinemage.validation._master_with_atoms_of).
    # With count_symmetry_clashes it is not reused: it holds the first MODEL.
    self.processed_master = None
    if verbose:
      if not nuclear:
        print("\nUsing electron cloud x-H distances and vdW radii")
      else:
        print("\nUsing nuclear cloud x-H distances and vdW radii")
    import iotbx.pdb
    from scitbx.array_family import flex
    from mmtbx.validation import utils

    data_manager_model = data_manager.get_model()
    # Copies use the model's own symmetry as mmtbx.reduce2 takes it, read
    # before the box below. A box gives none: its cushion keeps images beyond
    # the copy distance.
    symmetry_for_copies = None
    if count_symmetry_clashes:
      # Only the contact records tell a copy from its original.
      no_records = [name for name, value in (("fast", fast),
        ("condensed_probe", condensed_probe),
        ("probe_clashscore_manager.use_contact_records = False",
         not probe_clashscore_manager.use_contact_records)) if value]
      if no_records:
        raise Sorry("count_symmetry_clashes cannot be combined with %s." %
                    " or ".join(no_records))
      shift = data_manager_model.shift_cart()
      if shift is not None and max(abs(x) for x in shift) > 0:
        raise Sorry("count_symmetry_clashes: a model that carries a shift "
          "(shift_cart) is not supported yet.")
    if include_symmetric_copies or count_symmetry_clashes:
      from mmtbx.hydrogens import reduce_hydrogen
      symmetry_for_copies = reduce_hydrogen.get_output_crystal_symmetry(
        data_manager_model)
    # The cell of the mates that are counted. None: no mates.
    contact_cs = None
    if count_symmetry_clashes:
      contact_cs = reduce_hydrogen.contact_symmetry(symmetry_for_copies)
    # Fix up bogus unit cell when it occurs by checking crystal symmetry.
    data_manager_model.add_crystal_symmetry_if_necessary()

    # If we've been asked to, add hydrogens to all of the models in the PDB hierarchy
    # associated with our data_manager_model.
    data_manager_model,_ = check_and_add_hydrogen(
      probe_parameters=probe_parameters,
      data_manager_model=data_manager_model,
      nuclear=nuclear,
      verbose=verbose,
      keep_hydrogens=keep_hydrogens,
      do_flips = do_flips,
      ignore_missing_restraints=ignore_missing_restraints,
      optimize_his_protonation=optimize_his_protonation,
      metal_bound_amines_as_nh2=metal_bound_amines_as_nh2,
      crystal_symmetry=symmetry_for_copies,
      log=out)

    # Save the hydrogenated model for downstream use (e.g. kinemage generation)
    self.hydrogenated_model = data_manager_model

    # First we must rebuild the model from the new hierarchy so that the copy can succeed.
    # Make a copy of the original model to use for submodel processing, we'll trim atoms out
    # of it for each submodel.
    ro = data_manager_model.get_restraint_objects()
    data_manager_model = mmtbx.model.manager(
      model_input       = None,
      pdb_hierarchy     = data_manager_model.get_hierarchy(),
      stop_for_unknowns = False,
      crystal_symmetry  = data_manager_model.crystal_symmetry(),
      restraint_objects = ro,
      log               = None)
    ro = restraint_objects_with_ccd(data_manager_model)
    pdb_hierarchy = data_manager_model.get_hierarchy()
    n_models = len(pdb_hierarchy.models())
    use_segids = utils.use_segids_in_place_of_chainids(
                   hierarchy=pdb_hierarchy)

    # Ensemble models share composition, so restraints are made once on a
    # master model and reused.  With no waters probe2 cannot modify the model
    # (its only mutation is adding Phantom Hydrogens to waters), so the master
    # itself is reused with each model's atom parameters written in place;
    # with waters each probe2 run gets a deep copy.  Any atom mismatch falls
    # back to per-model processing.
    original_hierarchy = pdb_hierarchy
    processed_master = None
    master_key_to_index = None
    master_reusable = False   # no waters: reuse the master manager in place
    for i_mod, model in enumerate(pdb_hierarchy.models()):

      # Construct a hierarchy for the current submodel
      r = iotbx.pdb.hierarchy.root()
      mdc = original_hierarchy.models()[i_mod].detached_copy()
      r.append_model(mdc)

      occ_max = flex.max(r.atoms().extract_occ())

      work_model_manager = None
      model_is_processed = False
      if contact_cs is not None:
        # Clashes with symmetry mates: this MODEL at its own coordinates, in
        # the cell of the copies. A bond across symmetry depends on the
        # coordinates, so no restraints are shared between MODELs.
        work_model_manager = mmtbx.model.manager(
          model_input       = None,
          pdb_hierarchy     = r,
          stop_for_unknowns = False,
          crystal_symmetry  = contact_cs,
          restraint_objects = ro,
          log               = None)
        work_model_manager.process(make_restraints=True,
          pdb_interpretation_params=probe2.getPdbInterpretationParams(nuclear),
          plain_pairs_radius=probe2.PLAIN_PAIRS_RADIUS)
        if work_model_manager.get_restraints_manager() is None:
          # the copies are only ever made from a processed model
          raise Sorry("count_symmetry_clashes: the model has no restraints "
            "after it is processed.")
        model_is_processed = True
        if keep_processed_model and self.processed_master is None:
          self.processed_master = work_model_manager
          if n_models == 1:
            self.processed_model = work_model_manager
          if _hierarchy_contains_waters(work_model_manager.get_hierarchy()):
            # probe2 adds Phantom Hydrogens: the kept model stays pristine.
            work_model_manager = _deep_copy_with_selection_support(
              work_model_manager)
      elif processed_master is None:
        # Build a model manager for this submodel and try to process it into
        # the master whose restraints later models will reuse.
        master = mmtbx.model.manager(
          model_input       = None,
          pdb_hierarchy     = r,
          stop_for_unknowns = False,
          crystal_symmetry  = data_manager_model.crystal_symmetry(),
          restraint_objects = ro,
          log               = None)
        try:
          try:
            master.process(make_restraints=True,
              pdb_interpretation_params=probe2.getPdbInterpretationParams(nuclear),
              plain_pairs_radius=probe2.PLAIN_PAIRS_RADIUS)
          except Exception:
            # Fix up bogus unit cell when it occurs by checking crystal
            # symmetry, the same way probe2's run() does, then retry.
            master.add_crystal_symmetry_if_necessary()
            master.process(make_restraints=True,
              pdb_interpretation_params=probe2.getPdbInterpretationParams(nuclear),
              plain_pairs_radius=probe2.PLAIN_PAIRS_RADIUS)
          if master.get_restraints_manager() is not None:
            processed_master = master
            if keep_processed_model:
              self.processed_master = master
              if n_models == 1:
                self.processed_model = processed_master
            master_key_to_index = _atom_index_by_key(master.get_hierarchy())
            master_reusable = not _hierarchy_contains_waters(
              master.get_hierarchy())
            if master_reusable:
              work_model_manager = processed_master
              model_is_processed = True
            else:
              # Identity transfer, keeping the master pristine.
              work_model_manager = _copy_of_master_with_atoms_from(
                processed_master, master_key_to_index, r)
              model_is_processed = work_model_manager is not None
        except Exception:
          # Leave processed_master unset; probe2 will process (and report
          # errors for) this model itself below.
          pass
      elif master_reusable:
        # Write this model's atom parameters onto the shared master in place.
        data = _gather_atom_parameters(master_key_to_index, r)
        if data is not None:
          _apply_atom_parameters(processed_master, *data)
          work_model_manager = processed_master
          model_is_processed = True
      else:
        work_model_manager = _copy_of_master_with_atoms_from(
          processed_master, master_key_to_index, r)
        model_is_processed = work_model_manager is not None

      if work_model_manager is None:
        # Fall back to the unprocessed per-model manager; probe2 processes it.
        work_model_manager = mmtbx.model.manager(
          model_input       = None,
          pdb_hierarchy     = r,
          stop_for_unknowns = False,
          crystal_symmetry  = data_manager_model.crystal_symmetry(),
          restraint_objects = ro,
          log               = None)
        model_is_processed = False

      if verbose:
        print("\nFinding clashes with mmtbx.probe2...\n")
      self.probe_clashscore_manager = probe_clashscore_manager(
        nuclear=nuclear,
        fast=self.fast,
        condensed_probe=self.condensed_probe,
        largest_occupancy=occ_max,
        b_factor_cutoff=b_factor_cutoff,
        use_segids=use_segids,
        verbose=verbose,
        model_id=model.id,
        save_probe_output=save_probe_output,
        probe_parameters=probe_parameters,
        clash_overlap=clash_overlap,
        short_hydrogen_bonds=short_hydrogen_bonds)
      if contact_cs is None:
        self.probe_clashscore_manager.run_probe_clashscore(data_manager,
          work_model_manager, processed=model_is_processed)
      else:
        self.probe_clashscore_manager.run_probe_clashscore(data_manager,
          work_model_manager, processed=model_is_processed,
          symmetry=contact_cs)
        self.clash_dict_inside_model[model.id] = \
          self.probe_clashscore_manager.clashscore_inside_model
        self.clash_dict_b_cutoff_inside_model[model.id] = \
          self.probe_clashscore_manager.clashscore_b_cutoff_inside_model

      self.clash_dict[model.id] = self.probe_clashscore_manager.clashscore
      self.clash_dict_b_cutoff[model.id] = self.probe_clashscore_manager.\
                                           clashscore_b_cutoff
      self.list_dict[model.id] = self.probe_clashscore_manager.bad_clashes
      if (n_models == 1) or (self.clashscore is None):
        self.results = self.probe_clashscore_manager.bad_clashes
        self.n_outliers = len(self.results)
        self.clashscore = self.probe_clashscore_manager.clashscore
        self.clashscore_b_cutoff = self.probe_clashscore_manager.\
                                   clashscore_b_cutoff

  def __setstate__(self, state):
    # A result pickled before count_symmetry_clashes, clash_overlap or
    # short_hydrogen_bonds has none of its attributes: the values of the
    # option off.
    validation.__setstate__(self, state)
    for name, value in (("count_symmetry_clashes", False),
                        ("clash_dict_inside_model", {}),
                        ("clash_dict_b_cutoff_inside_model", {}),
                        ("clash_overlap", "dots"),
                        ("short_hydrogen_bonds", "none")):
      if not hasattr(self, name):
        setattr(self, name, value)

  def get_clashscore(self):
    return self.clashscore

  def get_clashscore_b_cutoff(self):
    return self.clashscore_b_cutoff

  def show_old_output(self, out=sys.stdout, verbose=False):
    self.print_clashlist_old(out=out)
    self.show_summary(out=out)

  def show_summary(self, out=sys.stdout, prefix=""):
    if self.clashscore is None:
      raise Sorry("PROBE output is empty. Model is not compatible with PROBE.")
    elif (len(self.clash_dict) == 1):
      #FIXME indexing keys can break py2/3 compat if more than 1 key
      k = list(self.clash_dict.keys())[0]
      #catches case where file has 1 model, but also has model/endmdl cards
      print(prefix + "clashscore = %.2f" % self.clash_dict[k], file=out)
      if k in self.clash_dict_inside_model:
        print(prefix + "clashscore inside the model = %.2f" %
          self.clash_dict_inside_model[k], file=out)
      if self.clash_dict_b_cutoff[k] is not None and self.b_factor_cutoff is not None:
        print("clashscore (B factor cutoff = %d) = %f" % \
          (self.b_factor_cutoff,
           self.clash_dict_b_cutoff[k]), file=out)
        if k in self.clash_dict_b_cutoff_inside_model:
          print("clashscore inside the model (B factor cutoff = %d) = %f"
            % (self.b_factor_cutoff,
               self.clash_dict_b_cutoff_inside_model[k]), file=out)
    else:
      for k in sorted(self.clash_dict.keys()):
        print(prefix + "MODEL %s clashscore = %.2f" % (k,
          self.clash_dict[k]), file=out)
        if k in self.clash_dict_inside_model:
          print(prefix + "MODEL %s clashscore inside the model = %.2f" %
            (k, self.clash_dict_inside_model[k]), file=out)
        if self.clash_dict_b_cutoff[k] is not None and self.b_factor_cutoff is not None:
          print("MODEL%s clashscore (B factor cutoff = %d) = %f" % \
            (k, self.b_factor_cutoff, self.clash_dict_b_cutoff[k]), file=out)
          if k in self.clash_dict_b_cutoff_inside_model:
            print("MODEL%s clashscore inside the model "
              "(B factor cutoff = %d) = %f" % (k, self.b_factor_cutoff,
              self.clash_dict_b_cutoff_inside_model[k]), file=out)
    if self.count_symmetry_clashes and not self.clash_dict_inside_model:
      print(prefix + "No unit cell: clashes with symmetry mates are not "
        "counted.", file=out)

  def print_clashlist_old(self, out=sys.stdout):
    if self.fast:
      print("Bad Clashes >= 0.4 Angstrom - not available in fast=True mode", file=out)
      return
    for k in self.list_dict.keys():
      if k == '':
        print("Bad Clashes >= 0.4 Angstrom:", file=out)
        for result in self.list_dict[k] :
          print(result.format_old(), file=out)
      else:
        print("Bad Clashes >= 0.4 Angstrom MODEL%s" % k, file=out)
        for result in self.list_dict[k] :
          print(result.format_old(), file=out)

  def show(self, out=sys.stdout, prefix="", outliers_only=None, verbose=None):
    if (len(self.clash_dict) == 1):
      # one MODEL record with a number: the key is not ''
      k = list(self.list_dict.keys())[0]
      for result in self.list_dict[k] :
        print(prefix + str(result), file=out)
    else :
      for k in self.list_dict.keys():
        for result in self.list_dict[k] :
          print(prefix + str(result), file=out)
    self.show_summary(out=out, prefix=prefix)

  def as_JSON(self, addon_json={}):
    if not addon_json:
      addon_json = {}
    addon_json["validation_type"] = "clashscore"
    data = addon_json
    flat_results = []
    hierarchical_results = {}
    residue_clash_list = []
    summary_results = {}
    for k in sorted(self.list_dict.keys()):
      for result in self.list_dict[k]:
        flat_results.append(json.loads(result.as_JSON()))
        hier_result = json.loads(result.as_hierarchical_JSON())
        hierarchical_results = self.merge_dict(hierarchical_results, hier_result)

    data['flat_results'] = flat_results
    data['hierarchical_results'] = hierarchical_results

    for k in sorted(self.clash_dict.keys()):
      summary_results[k] = {"clashscore": self.clash_dict[k],
                            "num_clashes": len(self.list_dict[k])}
      if self.clash_overlap != "dots":
        summary_results[k]["clash_overlap"] = self.clash_overlap
      if self.short_hydrogen_bonds != "none":
        summary_results[k]["short_hydrogen_bonds"] = self.short_hydrogen_bonds
      if self.count_symmetry_clashes:
        # false: no cell
        summary_results[k]["symmetry_clashes_counted"] = \
          k in self.clash_dict_inside_model
      if k in self.clash_dict_inside_model:
        # An entry of flat_results that is a clash with a mate has the
        # operator in target_symop and a weight; "clashscore" counts it by
        # its weight, num_clashes and num_symmetry_clashes count entries.
        summary_results[k]["num_symmetry_clashes"] = len(
          [c for c in self.list_dict[k] if isinstance(c, symmetry_clash)])
        summary_results[k]["clashscore_inside_model"] = \
          self.clash_dict_inside_model[k]
    data['summary_results'] = summary_results
    return json.dumps(data, indent=2)

  def as_coot_data(self):
    """(label of atom 1, label of atom 2, overlap, xyz) per clash of the
    single or the first MODEL. For a clash with a symmetry mate the two
    labels are atoms of the model, and xyz lies at the contact of atom 1
    with the image of atom 2. xyz is for display only, see clash_overlap in
    clashscore2 for where it lies with "line_dot"."""
    data = []
    for result in self.results :
      if result.is_outlier():
        data.append((result.atoms_info[0].id_str(),
          result.atoms_info[1].id_str(), result.overlap, result.xyz))
    return data

def contact_record_runs(p2):
  """
  The runs of dots probe2's raw and JSON writers emit, rebuilt from its per-atom-pair
  records (output.contact_records=True): one entry per (source, target, interaction
  type), in writer order (atom class, then interaction type, then source atom, then
  target name), which is the order _condense() leaves a source's dots in.
  Yields (atomClass, interaction type, source atom, target atom, dot count, smallest
  dot gap, location of the smallest-gap Bump dot or None).
  """
  import mmtbx_probe_ext as probeExt
  n_types = probeExt.ContactDB_N_TYPES
  bump = int(probeExt.InteractionType.Bump)
  name = probe2.DotInfo._cachedName
  atoms = {a.i_seq: a for a in p2._atomClasses}
  runs = collections.defaultdict(list)
  for call, (db, sources) in enumerate(p2._contactRecords):
    src, cause, gap, counts, hasBump, bumpGap, bumpLoc, typeGap = db.pairs()
    order = {a.i_seq: n for n, a in enumerate(sources)}
    for k in range(len(src)):
      s, t = atoms[src[k]], atoms[cause[k]]
      for itype in range(n_types):
        count = counts[k * n_types + itype]
        if count:
          g = typeGap[k * n_types + itype]
          runs[(p2._atomClasses[s], itype)].append(
            ((call, order[src[k]], name(s) + name(t), g), s, t, count, g, bumpLoc[k] if itype == bump else None))
  for atomClass in probe2._allAtomClasses:   # probe2 lists 'Se' twice and writes it twice
    for itype in probe2._interactionTypes:
      for _, s, t, count, g, loc in sorted(runs.get((atomClass, int(itype)), []), key=lambda r: r[0]):
        yield atomClass, itype, s, t, count, g, loc

def are_hydrogen_bond_partners(p2, a, b):
  """The test of DotScorer.check_dot() on two atoms: a donor and an acceptor,
  not both charged, or with opposite charges."""
  a = p2._extraAtomInfo.getMappingFor(a)
  b = p2._extraAtomInfo.getMappingFor(b)
  return (((a.isDonor and b.isAcceptor) or (a.isAcceptor and b.isDonor))
    and (a.charge == 0 or b.charge == 0 or a.charge * b.charge < 0))

def pair_overlap(p2, a, b):
  """
  The overlap of two atoms by their distance, and what it is by the rules of
  DotScorer.check_dot().

  Returns
  -------
  (overlap type, gap, partners)
    gap: distance - r1 - r2, for hydrogen-bond partners (partners is True)
    plus the allowance of probe2 where they overlap by more than that. The
    type is then Clash, for other partners HydrogenBond. All other pairs are
    Clash: only for atoms that overlap.
  """
  import mmtbx_probe_ext as probeExt
  info_a = p2._extraAtomInfo.getMappingFor(a)
  info_b = p2._extraAtomInfo.getMappingFor(b)
  gap = a.distance(b) - info_a.vdwRadius - info_b.vdwRadius
  partners = are_hydrogen_bond_partners(p2, a, b)
  if partners:
    allowance = p2.params.probe.uncharged_hydrogen_cutoff
    if info_a.charge != 0 and info_b.charge != 0:
      allowance = p2.params.probe.charged_hydrogen_cutoff
    if gap >= -allowance:
      return probeExt.OverlapType.HydrogenBond, gap, partners
    gap += allowance
  return probeExt.OverlapType.Clash, gap, partners

def hydrogens_by_carrier(bonded_neighbor_lists):
  """{i_seq of a heavy atom: the H it carries}, Phantom Hydrogens included.
  The carrier is the nearest bonded atom: an H can also have an ionic bond."""
  ret = collections.defaultdict(list)
  for h, bonded in bonded_neighbor_lists.items():
    if h.element_is_hydrogen() and len(bonded) > 0:
      ret[min(bonded, key=h.distance).i_seq].append(h)
  return ret

def line_dots(p2, source_atoms, target_set, spatial_query,
              bonded_neighbor_lists, donor_h_masks=True):
  """
  The line dots of a probe2 run: for a source atom and an atom near it, the
  point of the sphere of the source on the line to the centre of the other.

  It is kept or masked as a dot of probe2's pattern at that place would be
  (DotScorer.check_dot()), with the atoms that ContactDB::score_atom() takes as
  neighbours and as excluded. Its gap is that of the distance of the two atoms
  (pair_overlap()). It is the gap of the dot unless the other centre lies
  inside the sphere of the source. ContactDB has no call for a single dot, so
  its rules are repeated here, as far as they apply in a run of clashscore2:
  the source is no water and no Phantom Hydrogen, and there is one MODEL.
  check_dot() itself leaves out atoms of other altlocs. Symmetry copies are
  among the neighbours, the bonded atoms and the targets, as any atom; they are
  no sources.

  A line dot counts for its own pair only. One that is nearer to a third atom
  is masked, it is not a dot of the third atom.

  Two heavy atoms closer than the smaller of their radii are not tested for
  what masks their line dot: each centre lies inside the other sphere, so the
  dot is beyond the other atom and says nothing of the two. The other rules
  hold for them.

  Parameters
  ----------
  p2 : mmtbx.programs.probe2.Program
    in its run, with the scorer, the radii and the atom classes made
  source_atoms, target_set, spatial_query, bonded_neighbor_lists
    the arguments of its _build_contact_records()
  donor_h_masks : bool
    False: the line dot of two heavy atoms is scored without the H that one
    of them carries and that are hydrogen-bond partners of the other.

  Returns
  -------
  list of (source atom, target atom, interaction type, gap, reported point,
           short hydrogen bond or not)
    the line dots that are kept, of the pairs near enough for an overlap that
    is a clash. The reported point is the line dot, and for two very close
    heavy atoms the midpoint of their centres. It is for display only: it has
    no part in the masking or the score. The last: hydrogen-bond partners that
    are not two very close heavy atoms
  """
  import mmtbx_probe_ext as probeExt
  from mmtbx.probe import Helpers
  from scitbx.matrix import col
  params = p2.params
  scorer = p2._dotScorer
  probe_radius = params.probe.probe_radius
  max_vdw = p2._maximumVDWRadius
  tolerance = 1.e-6         # at the limits, for the rounding of a distance
  least_overlap = params.probe.clash_cutoff - tolerance
  radii = {}
  def radius(a):
    if a.i_seq not in radii:
      radii[a.i_seq] = p2._extraAtomInfo.getMappingFor(a).vdwRadius
    return radii[a.i_seq]
  def neighbors(s, reach, extra, least_distance=0.00001):
    # the atoms whose spheres come within extra of the sphere of s
    return [n for n in spatial_query.neighbors(s.xyz, least_distance, reach)
            if s.distance(n) <= radius(s) + radius(n) + extra
            and n.i_seq != s.i_seq
            and p2._atomClasses[n] != "ignore"
            and n.occ >= params.minimum_occupancy]

  carried = {}
  if not donor_h_masks:
    carried = hydrogens_by_carrier(bonded_neighbor_lists)
  def donor_h_of(a, b):
    # the i_seqs of the H of either heavy atom that are partners of the other
    if a.element_is_hydrogen() or b.element_is_hydrogen():
      return set()
    return set(h.i_seq for x, y in ((a, b), (b, a))
               for h in carried.get(x.i_seq, [])
               if are_hydrogen_bond_partners(p2, h, y))

  def are_very_close(s, t):
    return (not s.element_is_hydrogen() and not t.element_is_hydrogen()
      and s.distance(t) < min(radius(s), radius(t)) - tolerance)

  def is_kept(s, t, offset, others, masks):
    if not Helpers.compatibleConformations(s, t):
      return False
    if offset is None:
      return True                    # at the same place
    if are_very_close(s, t):
      return True
    dot = scorer.check_dot(s, tuple(offset), probe_radius, others, masks,
      params.overlap_scale_factor)
    scored = dot.overlapType != probeExt.OverlapType.Ignore
    if scored and dot.cause.i_seq == t.i_seq:
      return True
    location = col(s.xyz) + offset
    def gap_of(a):
      return (location - col(a.xyz)).length() - radius(a)
    if radius(s) - s.distance(t) <= radius(t):
      return False                   # nearer to a third atom, or inside one
    # The sphere of t lies inside that of s: the line dot is beyond it, and
    # check_dot() does not see t.
    return (not any(gap_of(a) < 0 for a in masks)
            and not (scored and gap_of(dot.cause) < gap_of(t)))

  result = []
  for s in source_atoms:
    if p2._atomClasses[s] == "ignore" or s.occ < params.minimum_occupancy:
      continue
    near = neighbors(s, radius(s) + max_vdw - least_overlap, -least_overlap,
      least_distance=0)
    if not near:
      continue
    excluded = Helpers.getAtomsWithinNBonds(s, bonded_neighbor_lists,
      p2._extraAtomInfo, probe_radius, params.excluded_bond_chain_length, 3)
    excluded_i_seqs = set(a.i_seq for a in excluded)
    near = [t for t in near
            if t.i_seq not in excluded_i_seqs and t in target_set
            # probe2 ignores the bumps of a Phantom Hydrogen
            and not p2._extraAtomInfo.getMappingFor(t).isDummyHydrogen]
    if not near:
      continue
    interacting = sorted([n for n in neighbors(s,
        2*max_vdw + 2*probe_radius, 2*probe_radius)
      if n.i_seq not in excluded_i_seqs], key=lambda a: a.i_seq)
    blank = s.parent().altloc.strip() == ""
    for t in sorted(near, key=lambda a: a.i_seq):
      offset = None
      if s.distance(t) > 0.00001:
        offset = (col(t.xyz) - col(s.xyz)).normalize() * radius(s)
      others, masks = interacting, excluded
      left_out = donor_h_of(s, t) if carried else None
      if left_out:
        others = [a for a in interacting if a.i_seq not in left_out]
        masks = [a for a in excluded if a.i_seq not in left_out]
      if not is_kept(s, t, offset, others, masks):
        continue
      overlap_type, gap, partners = pair_overlap(p2, s, t)
      if (overlap_type != probeExt.OverlapType.HydrogenBond
          and (blank or t.parent().altloc.strip() == "")
          and s.occ + t.occ <= 1):
        continue
      very_close = are_very_close(s, t)
      if very_close:
        point = tuple((col(s.xyz) + col(t.xyz)) / 2)
      elif offset is None:
        point = s.xyz
      else:
        point = tuple(col(s.xyz) + offset)
      result.append((s, t,
        scorer.interaction_type(overlap_type, gap - tolerance,
          params.output.separate_worse_clashes),
        gap, point, partners and not very_close))
  return result

class probe2_with_line_dots(probe2.Program):
  """probe2 with contact records that also leaves line_dots() in
  self.line_dots: the atoms, bonds and neighbour searches it needs are only at
  hand when the records are built."""

  donor_h_masks = True      # see line_dots()

  def _build_contact_records(self, sourceAtoms, targetSet, spatialQuery,
                             phantomsQuery, bondedNeighborLists, **kw):
    self.line_dots = line_dots(self, sourceAtoms, targetSet, spatialQuery,
      bondedNeighborLists, donor_h_masks=self.donor_h_masks)
    return probe2.Program._build_contact_records(self, sourceAtoms, targetSet,
      spatialQuery, phantomsQuery, bondedNeighborLists, **kw)

class probe_line_info(object): # this is parent
  def __init__(self, line, model_id=""):
    self.overlap_value = None
    self.model_id = model_id

  def is_similar(self, other):
    assert type(self) is type(other)
    return (self.srcAtom == other.srcAtom and self.targAtom == other.targAtom)

  def as_clash_obj(self, use_segids):
    assert self.overlap_value is not None
    atom1 = self.srcAtom
    atom2 = self.targAtom
    if (self.srcAtom < self.targAtom):
      atoms = [ atom1, atom2 ]
    else:
      atoms = [ atom2, atom1 ]
    clash_obj = clash(
      atoms_info=atoms,
      overlap=self.overlap_value,
      probe_type=self.type,
      outlier=self.overlap_value <= -0.4,
      max_b_factor=max(self.sBval, self.tBval),
      xyz=(self.x,self.y,self.z))
    return clash_obj

def encode_atom_info(json_dict, model_id):
  return atom_info(
    model_id=model_id,
    chain_id=json_dict['chainID'],
    resseq=json_dict['resID'],
    icode=json_dict['iCode'],
    resname=json_dict['resName'],
    altloc=json_dict['alt'],
    name=json_dict['atomName']
    )

def atom_info_to_string(info):
  return "%2s%4s%1s%3s%4s%1s" % (
    info.chain_id,
    info.resseq,
    info.icode,
    info.resname,
    info.name,
    info.altloc)

class json_probe_line_info(probe_line_info):
  def __init__(self, line, model_id=""):
    super(json_probe_line_info, self).__init__(line, model_id)
    self.name = line['master']
    self.pat = line['group']
    self.type = line['type']
    self.stype = line['srcClass']
    self.ttype = line['targetClass']
    self.sBval = line['srcBFactor']
    self.tBval = line['targetBFactor']
    self.srcAtom = encode_atom_info(line['src'], model_id)
    if 'target' in line:
      self.targAtom = encode_atom_info(line['target'], model_id)
      self.min_gap = line['gap']
      self.x = line['loc'][0]
      self.y = line['loc'][1]
      self.z = line['loc'][2]
      if 'dotCount' in line:    # Present in condensed output
        self.dotCount = line['dotCount']
        # Replace the values with condensed output values
        self.gap = self.min_gap
      else:      # Not present in condensed output but present in full output
        self.gap = line['dotGap']
        self.spike = line['spike']
        self.spikeLen = line['spikeLen']
        self.score = line['scoreOverDensity']
      self.overlap_value = self.gap

class probe_clashscore_manager(object):
  # False restores the per-dot JSON path for the default mode (for comparisons).
  use_contact_records = True

  def __init__(self,
               fast = False,
               condensed_probe=False,
               nuclear=False,
               largest_occupancy=10,
               b_factor_cutoff=None,
               use_segids=False,
               verbose=False,
               model_id="",
               save_probe_output=False,
               probe_parameters=None,
               clash_overlap="dots",
               short_hydrogen_bonds="none"):
    """
    Calculate probe (MolProbity) clashscore

    Args:
      nuclear (bool): When True use nuclear cloud x-H distances and vdW radii,
        otherwise use electron cloud x-H distances and vdW radii
      largest_occupancy (int)
      b_factor_cutoff (float)
      use_segids (bool)
      verbose (bool): verbosity of printout
      model_id (str): model ID number, used in json output
      save_probe_output (bool): When True, run probe2 a second time to
        generate full non-condensed output with VDW contacts (for Coot).
        Roughly doubles runtime.
      probe_parameters: the allowances for hydrogen bonds are taken from it,
        with clash_overlap="line_dot". None: the defaults of probe2
      clash_overlap (str): the dots that decide what is a clash, see
        clashscore2
      short_hydrogen_bonds (str): which of them are clashes, see clashscore2
    """
    if fast and not condensed_probe:
      raise Sorry("Incompatible parameters: fast=True and condensed=False:\n"+\
        "There's no way to work fast without using condensed output.")

    self.b_factor_cutoff = b_factor_cutoff
    self.fast = fast
    self.condensed_probe = condensed_probe
    self.save_probe_output = save_probe_output
    self.clash_overlap = clash_overlap
    self.short_hydrogen_bonds = short_hydrogen_bonds
    self.use_segids=use_segids
    self.model_id = model_id
    self.occupancy_frac = 0.1
    if largest_occupancy / 100 < self.occupancy_frac:
      self.occupancy_frac = largest_occupancy / 100
    self.nuclear = nuclear
    self.allowance_args = []
    if clash_overlap != "dots" and probe_parameters is not None:
      for name in ("uncharged_hydrogen_cutoff", "charged_hydrogen_cutoff"):
        self.allowance_args.append("probe.%s=%s" % (
          name, getattr(probe_parameters, name)))

  def put_group_into_dict(self, line_info, clash_hash, hbond_hash):
    srcString = atom_info_to_string(line_info.srcAtom)
    targString = atom_info_to_string(line_info.targAtom)
    key = targString+srcString
    if (srcString < targString):
      key = srcString+targString
    if line_info.type == "bo":
      if (line_info.overlap_value <= -0.4):
        if (key in clash_hash):
          if (line_info.overlap_value < clash_hash[key].overlap_value):
            clash_hash[key] = line_info
        else :
          clash_hash[key] = line_info
    elif (line_info.type == "hb"):
      if self.condensed_probe:
        hbond_hash[key] = line_info
      else: # not condensed
        if (key in hbond_hash):
          if (line_info.gap < hbond_hash[key].gap):
            hbond_hash[key] = line_info
        else :
          hbond_hash[key] = line_info

  def filter_dicts(self, new_clash_hash, new_hbond_hash):
    temp = []
    for k,v in six.iteritems(new_clash_hash):
      if k not in new_hbond_hash:
        temp.append(v.as_clash_obj(self.use_segids))
    return temp

  def process_json_probe_output(self, probe_json):
    new_clash_hash = {}
    new_hbond_hash = {}
    # Parse the json string into a Python object
    data = json.loads(probe_json)["flat_results"]
    if self.condensed_probe:
      for line in data:
        try:
          line_storage = json_probe_line_info(line, self.model_id)
        except KeyboardInterrupt: raise
        except ValueError:
          continue # something else (different from expected) got into output
        self.put_group_into_dict(line_storage, new_clash_hash, new_hbond_hash)
    else: # not condensed
      previous_line = None
      for line in data:
        processed=False
        try:
          line_storage = json_probe_line_info(line, self.model_id)
        except KeyboardInterrupt: raise
        except ValueError:
          continue # something else (different from expected) got into output

        if previous_line is not None:
          if line_storage.is_similar(previous_line):
            # modify previous line to store this one if needed
            previous_line.overlap_value = min(previous_line.overlap_value, line_storage.overlap_value)
          else:
            # seems like new group of lines, then dump previous and start new
            # one
            self.put_group_into_dict(previous_line, new_clash_hash, new_hbond_hash)
            previous_line = line_storage
        else:
          previous_line = line_storage
      if previous_line is not None:
        self.put_group_into_dict(previous_line, new_clash_hash, new_hbond_hash)
    return self.filter_dicts(new_clash_hash, new_hbond_hash)

  def process_contact_records(self, p2, symmetry=None):
    """
    The clash list process_json_probe_output() builds from probe2's per-dot JSON, built
    instead from probe2's per-atom-pair records (output.contact_records=True).

    That parse merges consecutive lines with the same atom pair, so the line stream is
    rebuilt at the level of those runs, in the order probe2 writes them: atom class, then
    interaction type, then source atom, then target name.  Each run's line carries the
    values of its smallest-gap dot, formatted as the JSON writer formats them, and goes
    through the same merging, put_group_into_dict() and filter_dicts().

    symmetry: the cell of the symmetry copies given to probe2. The records whose
    target is a copy are then taken out of that stream and become
    self.symmetry_clashes (symmetry_clashes_of()); the rest are the clashes
    between atoms of the model as seen with the copies present.
    A record whose target is a copy is left out when the two occupancies sum
    to 1 or less: probe2 has this rule only where one altloc is blank, and
    the altloc of a copy does not say which conformer the mate has.

    With clash_overlap "line_dot" the line dots of p2 take the place of the
    runs, which are not read. Those of short hydrogen bonds count with
    short_hydrogen_bonds "through_h" only.
    A line dot whose target is a copy is one more record for
    symmetry_clashes_of(), which finds the two records of one contact.
    """
    import mmtbx_probe_ext as probeExt

    def atom_json(a):
      ag = a.parent()
      rg = ag.parent()
      return {"chainID": rg.parent().id, "resID": rg.resseq_as_int(), "iCode": rg.icode.strip(),
              "resName": ag.resname.strip().upper(), "atomName": a.name, "alt": ag.altloc.strip()}

    def r3(v):
      return float("{:.3f}".format(v))

    def line_of(atomClass, itype, s, t, g, loc):
      return json_probe_line_info({
        "master": "", "group": "", "type": probeExt.DotScorer.interaction_type_short_name(itype),
        "srcClass": atomClass, "targetClass": p2._atomClasses.get(t, ""),
        "srcBFactor": float("{:.2f}".format(s.b)), "targetBFactor": float("{:.2f}".format(t.b)),
        "src": atom_json(s), "target": atom_json(t), "gap": 0.0, "dotGap": r3(g),
        "spike": [0.0, 0.0, 0.0], "spikeLen": 0.0, "scoreOverDensity": 0.0,
        "loc": [r3(loc[0]), r3(loc[1]), r3(loc[2])]}, self.model_id)

    new_clash_hash = {}
    new_hbond_hash = {}
    previous_line = None
    copy_of = p2.getSymmetryCopyOf() if symmetry is not None else {}
    mate_records = []
    def add_mate_record(itype, s, t, g, loc):
      short = probeExt.DotScorer.interaction_type_short_name(itype)
      if s.occ + t.occ <= 1:
        return
      if short == "hb" or (short == "bo" and r3(g) <= -0.4):
        mate_records.append((short, s, t, copy_of[t][1], r3(g), loc,
          encode_atom_info(atom_json(s), self.model_id),
          encode_atom_info(atom_json(t), self.model_id)))
    runs = contact_record_runs(p2) if self.clash_overlap != "line_dot" else ()
    for atomClass, itype, s, t, count, g, loc in runs:
      if t in copy_of:
        add_mate_record(itype, s, t, g, loc)
        continue
      loc = loc if loc is not None else (0.0, 0.0, 0.0)
      line = line_of(atomClass, itype, s, t, g, loc)
      if previous_line is not None:
        if line.is_similar(previous_line):
          previous_line.overlap_value = min(previous_line.overlap_value, line.overlap_value)
        else:
          self.put_group_into_dict(previous_line, new_clash_hash, new_hbond_hash)
          previous_line = line
      else:
        previous_line = line
    if previous_line is not None:
      self.put_group_into_dict(previous_line, new_clash_hash, new_hbond_hash)
    if self.clash_overlap == "line_dot":
      for s, t, itype, g, loc, short_h_bond in p2.line_dots:
        if short_h_bond and self.short_hydrogen_bonds != "through_h":
          continue
        if t in copy_of:
          add_mate_record(itype, s, t, g, loc)
          continue
        self.put_group_into_dict(
          line_of(p2._atomClasses[s], itype, s, t, g, loc),
          new_clash_hash, new_hbond_hash)
    if symmetry is not None:
      self.symmetry_clashes = self.symmetry_clashes_of(mate_records, symmetry)
    return self.filter_dicts(new_clash_hash, new_hbond_hash)

  def symmetry_clashes_of(self, mate_records, symmetry):
    """
    The clashes with symmetry mates, worst first, from the records whose target
    is a copy: (type, source, copy, rt_mx of the copy, gap, clash point, atom_info
    of the source, atom_info of the copy).

    The key of a clash is its two labels and the image: one count per contact in
    the crystal. Atom 1 is the atom as_clash_obj() lists first, at its place in
    the model; the image is the operator that moves atom 2. Two records are one
    contact when an operation of the crystal maps one pair of atoms onto the
    other:
    - seen from the other atom: A with the copy of B under R, and B with the copy
      of A under the inverse of R (for two equal labels R and its inverse are
      one contact);
    - through an atom on a special position, which an operator leaves where it
      is: the operators that give atom 2 the same place relative to atom 1 are
      one image. Of these the one whose text sorts first is the key, and the
      operator that is listed.
    A contact that such an operation maps onto two atoms of the model is the
    contact inside the model: it is in the list of the model, not here.
    Per key, as inside a model: the worst overlap of the pair, and a hydrogen
    bond takes its clash out. The clash point is moved with the pair, so that it
    lies between atom 1 and the listed image of atom 2.
    A key with two equal labels and an operator that is its own inverse is a
    contact that two asymmetric units share: weight 0.5. A translation or a
    screw axis is not its own inverse: weight 1.0, as for two different atoms.

    Parameters
    ----------
    mate_records : list
      the records described above, hydrogen bonds and overlaps of 0.4 A or more
    symmetry : cctbx.crystal.symmetry
      the cell of the copies

    Returns
    -------
    list of symmetry_clash
    """
    from cctbx import sgtbx
    from cctbx.crystal import super_cell
    unit_cell = symmetry.unit_cell()
    settings = symmetry.special_position_settings(
      min_distance_sym_equiv=super_cell.min_distance_sym_equiv_coincident)
    identity = sgtbx.rt_mx()

    def keeps_in_place(xyz):
      site_symmetry = settings.site_symmetry(unit_cell.fractionalize(xyz))
      if site_symmetry.is_point_group_1():
        return [identity]
      return list(site_symmetry.matrices())

    def moved(rt, xyz):
      return unit_cell.orthogonalize(rt * unit_cell.fractionalize(xyz))

    def images(site_1, site_2, rt, to_listed):
      # atom 1 at site_1, atom 2 moved from site_2 by rt; to_listed takes the
      # record there. (text of the operator, operator, record to listed frame)
      out = []
      for s1 in keeps_in_place(site_1):
        for s2 in keeps_in_place(site_2):
          op = s1.multiply(rt).multiply(s2)
          out.append((op.as_xyz(), op, s1.multiply(to_listed)))
      return out

    clash_hash = {}
    hbond_keys = set()
    for short, s, t, rt, gap, loc, info_s, info_t in mate_records:
      inverse = rt.inverse()
      site_t = moved(inverse, t.xyz)       # the place of the target in the model
      candidates = []
      if not (info_t < info_s):            # the source is atom 1, or equal labels
        candidates += images(s.xyz, site_t, rt, identity)
      if not (info_s < info_t):            # the target is atom 1, or equal labels
        candidates += images(site_t, s.xyz, inverse, inverse)
      if any(op.is_unit_mx() for text, op, to_listed in candidates):
        continue                           # a contact inside the model
      text, op, to_listed = min(candidates, key=lambda c: c[0])
      first, second = (info_s, info_t) if info_s < info_t else (info_t, info_s)
      key = (atom_info_to_string(first), atom_info_to_string(second), text)
      if short == "hb":
        hbond_keys.add(key)
      elif key not in clash_hash or gap < clash_hash[key][0]:
        shared = (key[0] == key[1] and op.multiply(op).is_unit_mx())
        clash_hash[key] = (gap, first, second, text, to_listed, loc,
                           max(float("{:.2f}".format(s.b)),
                               float("{:.2f}".format(t.b))),
                           0.5 if shared else 1.0)
    clashes = []
    for key in sorted(clash_hash):
      if key in hbond_keys:
        continue
      gap, first, second, text, to_listed, loc, max_b, weight = clash_hash[key]
      second.symop = text
      xyz = (0.0, 0.0, 0.0)
      if loc is not None:
        xyz = tuple(float("{:.3f}".format(x)) for x in moved(to_listed, loc))
      clashes.append(symmetry_clash(
        atoms_info=[first, second],
        overlap=gap,
        probe_type="bo",
        outlier=gap <= -0.4,
        max_b_factor=max_b,
        xyz=xyz,
        weight=weight))
    return sorted(clashes, key=lambda c: c.overlap)

  def get_condensed_clashes(self, probe_json):
    clashes = set() # [(src, targ), (src, targ)]
    hbonds = [] # (src, targ), (targ, src)
    lines = json.loads(probe_json)["flat_results"]
    for l in lines:
      info = json_probe_line_info(l, self.model_id)
      if info.type == 'bo':
        gap = info.gap
        if gap <= -0.4:
          # print "good gap, saving", gap
          srcString = atom_info_to_string(info.srcAtom)
          targString = atom_info_to_string(info.targAtom)
          if (srcString, targString) not in clashes and (targString, srcString) not in clashes:
            clashes.add((srcString, targString))
            # print (srcAtom, targAtom)
      elif info.type == 'hb':
        srcString = atom_info_to_string(info.srcAtom)
        targString = atom_info_to_string(info.targAtom)
        hbonds.append((srcString, targString))
        hbonds.append((targString, srcString))
        prev_line = l
    hbonds_set = set(hbonds)
    n_clashes = 0
    # print "clashes", len(clashes)
    # print "hbonds", len(hbonds)
    for clash in clashes:
      if clash not in hbonds_set:
        n_clashes += 1
      # else:
        # print "skipping", clash
    return n_clashes

  # We have to take both the original data manager, which is from the model
  # without hydrogens, and the hydrogenated modified model because we need one
  # to construct a Probe2 program and the other to replace its model to run on.
  # When processed is True, the hydrogenated model has already had restraints
  # made on it with probe2's interpretation parameters (see
  # probe2.getPdbInterpretationParams()) and probe2 will reuse them rather than
  # processing the model again.
  # symmetry: the cell (cctbx.crystal.symmetry) for the clashes with symmetry
  # mates; None: none are counted. Only with processed=True: the copies are made
  # here, from the hierarchy of hydrogenated_model, and only ever from a
  # processed one (a copy made before keeps a blank element when the input has
  # none in its element columns). The clashes with mates are in
  # self.symmetry_clashes, and in self.bad_clashes with the others, and
  # counted by their weight in clashscore and clashscore_b_cutoff;
  # clashscore_inside_model and clashscore_b_cutoff_inside_model are the scores of
  # the clashes between atoms of the model as they are seen in the crystal: an
  # atom of a mate between two atoms of the model takes the dots of their clash,
  # so they can be lower than the scores without copies.
  # The second run of save_probe_output gets no copies: its output cannot show
  # a copy (it has the labels of its original), so probe_json is that of the
  # model alone.
  def run_probe_clashscore(self, data_manager, hydrogenated_model, processed=False,
                           symmetry=None):
    self.symmetry_clashes = None
    self.clashscore_inside_model = None
    self.clashscore_b_cutoff_inside_model = None
    self.n_clashes = 0
    self.n_clashes_b_cutoff = 0
    self.clashscore_b_cutoff = None
    self.bad_clashes = []
    self.clashscore = None
    self.n_atoms = 0
    self.natoms_b_cutoff = 0

    # probe2 can add Phantom Hydrogens to the model it runs on; keep a
    # pristine copy for the second (save_probe_output) run.
    pristine_model = None
    if self.save_probe_output and processed:
      pristine_model = _deep_copy_with_selection_support(hydrogenated_model)

    # Construct override parameters and then run probe2 using them and delete the resulting
    # temporary file.  The parse is cached, so all models of an ensemble share it.
    tempName = tempfile.mktemp()
    args = [
      "source_selection='(occupancy > {}) and not water'".format(self.occupancy_frac),
      "target_selection='occupancy > {}'".format(self.occupancy_frac),
      "use_neutron_distances={}".format(self.nuclear),
      "approach=once",
      "output.format=json",
      "output.condensed={}".format(self.condensed_probe),
      "output.report_vdws=False",
      "ignore_lack_of_explicit_hydrogens=True",
    ]
    # The default (non-condensed, non-fast) path takes probe2's per-pair contact records
    # rather than per-dot JSON: same clash list, without storing and re-parsing every dot.
    use_records = (not self.fast) and (not self.condensed_probe) and self.use_contact_records
    if use_records:
      args += ["output.contact_records=True", "output.write_files=False"]
    args += self.allowance_args
    master_phil, probe2_params = _probe2_params_from_args(args, tempName)
    program_class = probe2.Program
    if self.clash_overlap != "dots":
      assert use_records
      program_class = probe2_with_line_dots
    p2 = program_class(data_manager, probe2_params,
                       master_phil=master_phil, logger=null_out())
    if self.short_hydrogen_bonds == "heavy_atoms":
      p2.donor_h_masks = False
    p2.overrideModel(hydrogenated_model, processed=processed)
    if symmetry is not None:
      assert use_records and processed
      from mmtbx.hydrogens import reduce_hydrogen
      p2.overrideSymmetryCopies(reduce_hydrogen.symmetry_copies(
        hydrogenated_model.get_hierarchy(), symmetry))
    dots, output = p2.run()
    probe_json = output
    del dots
    if not use_records:
      os.unlink(tempName)

    # Debugging facility, do not remove!
    # import random
    # pdb_string = hydrogenated_model.get_hierarchy().as_pdb_string()
    # tempdir = "tmp_for_probe_debug_%d" % random.randint(1000,9999)
    # while os.path.isdir(tempdir):
    #   tempdir = "tmp_for_probe_debug_%d" % random.randint(1000,9999)
    # os.mkdir(tempdir)
    # print ("Dumping info to %s" % tempdir)
    # with open(tempdir + os.sep + 'model.pdb', 'w') as f:
    #   f.write(pdb_string)
    # with open(tempdir + os.sep + 'probe_out.txt', 'w') as f:
    #   f.write('\n'.join(probe_json))

    if not self.fast:
      if symmetry is not None:
        temp = self.process_contact_records(p2, symmetry=symmetry)
      elif use_records:
        temp = self.process_contact_records(p2)
      else:
        temp = self.process_json_probe_output(probe_json)
      del p2, probe_json
      self.n_clashes = len(temp)
      if symmetry is not None:
        self.n_clashes += _weight_of(self.symmetry_clashes)

      # Optionally call probe2 again to get non-condensed output including VDW
      # contacts for external tools like Coot.  Skipped by default because it
      # roughly doubles the total runtime.
      if self.save_probe_output:
        tempName = tempfile.mktemp()
        args = [
          "source_selection='(occupancy > {}) and not water'".format(self.occupancy_frac),
          "target_selection='occupancy > {}'".format(self.occupancy_frac),
          "use_neutron_distances={}".format(self.nuclear),
          "approach=once",
          "output.format=json",
          "ignore_lack_of_explicit_hydrogens=True",
        ] + self.allowance_args
        master_phil, probe2_params = _probe2_params_from_args(args, tempName)
        p2 = probe2.Program(data_manager, probe2_params,
                           master_phil=master_phil, logger=null_out())
        if pristine_model is not None:
          p2.overrideModel(pristine_model, processed=True)
        else:
          p2.overrideModel(hydrogenated_model, processed=processed)
        dots, output = p2.run()
        self.probe_json = output
        os.unlink(tempName)
    else:
      self.n_clashes = self.get_condensed_clashes(probe_json)

    # Find the number of non-water atoms that pass the occupancy test
    # and then use it to compute the clashscore.  Iterate by residue group
    # so we only check water classification once per residue, not per atom.
    self.n_atoms = 0
    self.natoms_b_cutoff = 0
    has_b_cutoff = (not self.fast) and (self.b_factor_cutoff is not None)
    for rg in hydrogenated_model.get_hierarchy().residue_groups():
      for ag in rg.atom_groups():
        isWater = iotbx.pdb.common_residue_names_get_class(
          name=ag.resname) == "common_water"
        if isWater:
          continue
        for a in ag.atoms():
          if a.occ > self.occupancy_frac:
            self.n_atoms += 1
            if has_b_cutoff and a.b < self.b_factor_cutoff:
              self.natoms_b_cutoff += 1
    if self.n_atoms == 0:
      self.clashscore = 0.0
    else:
      self.clashscore = (self.n_clashes * 1000) / self.n_atoms
    if symmetry is not None:
      self.clashscore_inside_model = 0.0 if self.n_atoms == 0 else \
        (len(temp) * 1000) / self.n_atoms

    if not self.fast:
      # The rest is not necessary, we already got clashscore
      if self.b_factor_cutoff is not None:
        clashes_b_cutoff = 0
        for clash_obj in temp:
          if clash_obj.max_b_factor < self.b_factor_cutoff:
            clashes_b_cutoff += 1
        self.n_clashes_b_cutoff = clashes_b_cutoff
        if symmetry is not None:
          # a clash with a mate counts by the same B rule
          self.clashscore_b_cutoff_inside_model = \
            0.0 if self.natoms_b_cutoff == 0 else \
            (clashes_b_cutoff * 1000) / self.natoms_b_cutoff
          self.n_clashes_b_cutoff += _weight_of(
            [c for c in self.symmetry_clashes
             if c.max_b_factor < self.b_factor_cutoff])
      used = set()

      if symmetry is not None:
        # one list; the operator keeps the images of one pair apart
        temp = temp + self.symmetry_clashes
      for clash_obj in sorted(temp):
        test_key = (clash_obj.id_str(), clash_obj.atoms_info[1].symop)
        if test_key not in used:
          used.add(test_key)
          self.bad_clashes.append(clash_obj)

      self.clashscore_b_cutoff = None
      if has_b_cutoff:
        if self.natoms_b_cutoff == 0:
          self.clashscore_b_cutoff = 0.0
        else:
          self.clashscore_b_cutoff = \
            (self.n_clashes_b_cutoff*1000) / self.natoms_b_cutoff

def check_and_add_hydrogen(
        probe_parameters=None,
        data_manager_model=None,
        nuclear=False,
        keep_hydrogens=True,
        verbose=False,
        n_hydrogen_cut_off=0,
        do_flips=False,
        ignore_missing_restraints=False,
        log=None,
        stop_for_unknowns=True,
        optimize_his_protonation=False,
        metal_bound_amines_as_nh2=False,
        crystal_symmetry=None):
  """
  If no hydrogens present, force addition for clashscore calculation.
  Use REDUCE to add the hydrogen atoms.

  Args:
    probe_parameters : unused, kept for existing callers. H are placed with
      reduce2's own probe settings, and probe2 scores with its defaults.
    data_manager_model : Model from the data_manager
    nuclear (bool): When True use nuclear cloud x-H distances and vdW radii,
      otherwise use electron cloud x-H distances and vdW radii
    keep_hydrogens (bool): when True, if there are hydrogen atoms, keep them
    verbose (bool): verbosity of printout
    n_hydrogen_cut_off (int): when number of hydrogen atoms < n_hydrogen_cut_off
      force keep_hydrogens tp True
    ignore_missing_restraints (bool): when False (default), raise a Sorry if
      restraints were not found for some residues (e.g. unknown ligands). When
      True, continue on a best-effort basis: those residues simply get no
      hydrogens added, and the rest of the model is still analyzed. This also
      relaxes stop_for_unknowns for the re-process step, since a residue with no
      restraints necessarily leaves atoms with unknown energy types.
    optimize_his_protonation (bool): with do_flips=False, still choose each His
      ring protonation in its deposited orientation. False keeps the previous
      placement: H on both ring N, or a flip to bind a metal. No effect when
      do_flips=True.
    metal_bound_amines_as_nh2 (bool): place an NH3+ bound to a metal as NH2, as
      reduce2 does by default.
    crystal_symmetry: the symmetry of the model's own cell, read before any
      box, so that H orientations and flips account for crystal contacts, as
      reduce2 does by default. None: no symmetry copies.

  Returns:
    (model): Model with hydrogens added
    (bool): True when the model was modified/replaced
  """
  if not log: log = sys.stdout
  assert data_manager_model
  if keep_hydrogens:
    elements = data_manager_model.get_hierarchy().atoms().extract_element()
    # strangely the elements can have a space when coming from phenix.clashscore
    # but no space when coming from phenix.molprobity
    h_count = elements.count('H')
    if h_count <= n_hydrogen_cut_off: h_count += elements.count(' H')
    if h_count <= n_hydrogen_cut_off: h_count += elements.count('D')
    if h_count <= n_hydrogen_cut_off: h_count += elements.count(' D')
    if h_count > n_hydrogen_cut_off:
      has_hd = True
    else:
      has_hd = False
    if not has_hd:
      if verbose:
        print("\nNo H/D atoms detected - forcing hydrogen addition!\n", file=log)
      keep_hydrogens = False

  # add hydrogen if needed
  if not keep_hydrogens:
    # Delegate to the central reduce2 engine
    # (mmtbx.hydrogens.place_and_optimize_hydrogens): the same place_hydrogens +
    # Optimizer + reprocess sequence, now in one place so the reduce1/reduce2 switch
    # and refinement can share it. (Imported lazily to avoid an import cycle.)
    from mmtbx.hydrogens import place_and_optimize_hydrogens
    if verbose:
      print("\nTrimming and adding hydrogens with mmtbx.reduce2...\n")
    # Copies come from the original cell, so with copies a shifted model is
    # placed in its original frame and shifted back, as mmtbx.reduce2 does.
    # Without copies the default path is left as it was.
    shift = data_manager_model.shift_cart()
    shifted = (crystal_symmetry is not None and shift is not None
               and tuple(shift) != (0, 0, 0))
    if shifted:
      box_cs = data_manager_model.crystal_symmetry()
      data_manager_model = data_manager_model.deep_copy()
      data_manager_model.shift_model_back()
    data_manager_model = place_and_optimize_hydrogens(
      model           = data_manager_model,
      do_flips        = do_flips,
      nuclear         = nuclear,
      keep_existing_H = False,
      # No probe_phil: placement follows reduce2's defaults, wherever they move.
      # Best-effort mode has to open both gates: raise_on_missing covers the
      # "no restraints for this residue" check, and stop_for_unknowns covers the
      # unknown-atom-type check in the re-process that follows. Relaxing only the
      # first still aborts the run on the second. Mirrors the pairing already used
      # by mmtbx/programs/validate_ligands.py.
      stop_for_unknowns = stop_for_unknowns and not ignore_missing_restraints,
      raise_on_missing = not ignore_missing_restraints,
      optimize_his_protonation = optimize_his_protonation,
      metal_bound_amines_as_nh2 = metal_bound_amines_as_nh2,
      crystal_symmetry = crystal_symmetry,
      log             = log)
    if shifted:
      data_manager_model.shift_model_and_set_crystal_symmetry(
        shift_cart=shift, crystal_symmetry=box_cs)
    return data_manager_model, True
  else:
    if verbose:
      print("\nUsing input model H/D atoms...\n")
    return data_manager_model, False

  def show(self, out=sys.stdout, prefix=""):
    if (self.n_outliers == 0):
      print(prefix+"No backwards Asn/Gln/His sidechains found.", file=out)
    else :
      for flip in self.results :
        print(prefix+flip.as_string(), file=out)
