"""Prepare a model for QM (Q|R, qr.refine, AQuaRef): add and optimize H with
reduce2, complete the model, regularize it, cap it and give its total charge
"""
import os
from libtbx.program_template import ProgramTemplate
from libtbx import group_args, Auto
from libtbx.str_utils import make_sub_header
from libtbx.utils import Sorry, null_out
from mmtbx.programs import reduce2

def _replace_once(text, old, new):
  # text with old replaced by new; old must occur exactly once
  assert text.count(old) == 1, old
  return text.replace(old, new)

def _reduce2_phil_str():
  # reduce2's parameters with the defaults of phenix.qmready
  s = reduce2.master_phil_str
  s = _replace_once(s, '\nkeep_existing_H = False\n',
    '\nkeep_existing_H = True\n')
  s = _replace_once(s, '\nreconcile_his_charges = False\n',
    '\nreconcile_his_charges = True\n')
  s = _replace_once(s, '\nhis_conformers = *charge state\n',
    '\nhis_conformers = Auto charge *state\n')
  # the values phenix.qmready always uses (_MakeReduce2)
  s = _replace_once(s, '\nuse_neutron_distances = False\n',
    '\nuse_neutron_distances = True\n')
  s = _replace_once(s,
    '\nn_terminal_charge = *residue_one first_in_chain all_chain_starts '
    'no_charge\n',
    '\nn_terminal_charge = residue_one first_in_chain *all_chain_starts '
    'no_charge\n')
  s = _replace_once(s, '\nna_terminal_h = *chain_ends all_unlinked_ends\n',
    '\nna_terminal_h = chain_ends *all_unlinked_ends\n')
  return s

master_phil_str = _reduce2_phil_str() + '''
capping = Auto
  .type = bool
  .short_caption = Cap dangling bonds with H
  .help = Auto: True (a model ready for qr.refine needs its dangling bonds \
          capped), False with approach=remove. \
          Add capping H to every non-H atom whose valence is unsatisfied \
          because a bonded non-H atom is missing (truncated side chains, \
          incomplete ligands): as many H as the missing bonds need, never \
          a non-H atom. A missing atom between two present atoms of a \
          residue (a ring atom, CG of an ARG with CD) stops with a Sorry, \
          as their caps would overlap: rebuild it. So does a P, or an S \
          with three or more substituents, missing an atom, as an H there \
          would change the chemistry: add the atom (OP3 at a 5-prime end). \
          Done as the very last \
          step. A cap whose name is no dictionary atom of its residue \
          (HCG) has occupancy 0 and is selectable as capping_h. A cap with \
          a dictionary H name (HB2, HB3 on a truncated CB) takes its \
          parent's occupancy, as any reduce2 H. pdb_interpretation \
          recognizes and restrains both, so the capped model can be \
          processed for restraints. Bond orders come from the \
          CCD Kekule structure \
          (DOUB and TRIP), all other bonds count as single. \
          capping=False stops with a Sorry when the model misses non-H atoms.
capping_guess_for_unknowns = Auto
  .type = bool
  .short_caption = Guess the valence of residues without a dictionary
  .help = With capping, residues without a dictionary (no monomer \
          library, CCD or user CIF entry) cannot be checked. Auto: as \
          capping (True when capping is on, so such a residue does not stop \
          the run). True: guess \
          the valence of every atom from its element and formal charge, bonds \
          from distances, and add H accordingly (reported as guessed, with a \
          warning in the log and the description file). \
          False: stop with a Sorry listing those residues.
'''

# ------------------------------------------------------------------------------

class Program(ProgramTemplate):
  description = '''
phenix.qmready: prepare a model for QM (qr.refine, AQuaRef, phenix.refine
with main.use_qrefine=True)

Usage:
  phenix.qmready model.pdb [restraints.cif] [parameters]

Inputs:
  PDB or mmCIF file containing atomic model
  Ligand CIF file, if needed
Output:
  The model with H, ready for QM, and a description file (.txt). By default
  both are written into the current directory with the base name of the
  input and H added (FH with add_flip_movers=True), and with approach=add the
  total charge: model.pdb gives modelH_charge-3.pdb and modelH_charge-3.txt.
  output.filename and output.description_file_name set the names; the charge
  is not added to a name that is given.

The H are placed and optimized by reduce2 (mmtbx.reduce2), which takes the
same parameters; run with --show-defaults to see them all. phenix.qmready
sets: the input H kept (keep_existing_H=True; keep_existing_H=False discards
them, which gives the same model as the input without H), H on water (as
add_h_to_water=True, with approach=add), longer XH distances
(use_neutron_distances=True), NH3+ at chain starts and breaks
(n_terminal_charge=all_chain_starts), HO3' and HO5' at nucleic-acid chain
ends and breaks (na_terminal_h=all_unlinked_ends), one ring-H state for the
conformers of a His (reconcile_his_charges=True, his_conformers=state).

Before the H are placed, phenix.qmready adds OXT at chain ends and breaks
and OP3 on a 5' phosphate that lacks it (a P with three O cannot be capped
with H), completes residues whose conformers lack atoms their other
conformers have (altloc completion), and gives altloc labels to unlabelled
partial-occupancy alternates around waters (iotbx.pdb.water_altlocs: labels
only, the scattering is unchanged).

After the H are placed, the geometry of the finished model is regularized:
bond outliers and clashes minimized away with the smallest shift
(mmtbx.model.manager.regularize_geometry), before the clash check and the
caps. As the very last step (capping=Auto, the default, resolves to True)
every non-H atom left with an unsatisfied valence by a missing non-H atom
(truncated side chains, incomplete ligands) gets capping H, and residues
without a dictionary are capped by element valence
(capping_guess_for_unknowns=Auto). pdb_interpretation recognizes and
restrains the caps (occupancy 0, selection capping_h), so the capped model
is the input of qr.refine. capping=False keeps the stop on a model that
misses non-H atoms. With approach=add the total charge of the model is
calculated and added to the default output file names.

approach=optimize optimizes the H of the input, approach=remove removes them
(OXT, OP3, altloc completion and water alternates still apply). Not
available: approach=place and neutron_option.
'''
  datatypes = ['model', 'restraint', 'phil']
  master_phil_str = master_phil_str
  data_manager_options = reduce2.Program.data_manager_options
  citations = reduce2.program_citations
  epilog = reduce2.Program.epilog

# ------------------------------------------------------------------------------

  def validate(self):
    from mmtbx.reduce import HisCharges
    p = self.params
    # phil turns an explicit neutron_option=none into None
    if p.neutron_option is None:
      p.neutron_option = 'none'
    if p.neutron_option != 'none':
      if p.approach == 'remove':
        raise Sorry('neutron_option=%s cannot be used with approach=remove.'
          % p.neutron_option)
      raise Sorry('neutron_option=%s cannot be used with phenix.qmready.'
        % p.neutron_option)
    if p.approach == 'place':
      raise Sorry('phenix.qmready requires optimization; it cannot be used '
        'with approach=place.')
    # an explicit Auto (or None) is the default of phenix.qmready
    if p.keep_existing_H in (None, Auto):
      p.keep_existing_H = True
    w = p.water_hydrogens
    if (w.existing_h is not None and w.existing_h != 'reorient' and
        p.approach == 'add' and not p.keep_existing_H):
      raise Sorry('water_hydrogens.existing_h=%s needs the input H kept: '
        'keep_existing_H=True.' % w.existing_h)
    # capping: the last step of a run that adds H; approach=remove adds no H,
    # so there is nothing to cap
    if p.capping is Auto:
      p.capping = p.approach != 'remove'
      if p.capping:
        print('phenix.qmready: capping set to True (dangling bonds are capped '
          'with H at the end; capping=False stops on them instead)',
          file=self.logger)
    if p.capping and p.approach == 'remove':
      raise Sorry('capping=True cannot be used with approach=remove.')
    if p.capping_guess_for_unknowns is Auto:
      p.capping_guess_for_unknowns = p.capping
    elif p.capping_guess_for_unknowns and not p.capping:
      raise Sorry('capping_guess_for_unknowns=True requires capping=True.')
    # reconcile_his_charges and his_conformers not given (default or Auto):
    # a model for QM needs one charge, and one ring-H state, for the
    # conformers of a His; approach=remove has no His to reconcile
    given = [d.path for d in self.get_program_phil(diff=True).all_definitions()]
    if (p.reconcile_his_charges in (None, Auto) or
        'reconcile_his_charges' not in given):
      p.reconcile_his_charges = p.approach != 'remove'
      if p.reconcile_his_charges:
        print('phenix.qmready: reconcile_his_charges set to True (His '
          'conformers are given one charge or one state, see his_conformers)',
          file=self.logger)
    if p.his_conformers in (None, Auto, 'Auto') or \
        'his_conformers' not in given:
      p.his_conformers = 'state'
      if p.reconcile_his_charges:
        print('phenix.qmready: his_conformers set to state (His conformers '
          'are given one ring-H state; a cost above %.1f is a warning)'
          % HisCharges.BUDGET, file=self.logger)

    # Default output file names, as reduce2 makes them. With approach=add
    # the total charge is appended to them later.
    self.data_manager.has_models(raise_sorry=True)
    self._default_output_filename = p.output.filename is None
    self._default_description_file_name = \
      p.output.description_file_name is None
    if p.output.filename is None:
      p.output.filename = reduce2.default_output_file_name(
        self.data_manager.get_default_model_name(), p.add_flip_movers)
      print('Writing model output to', p.output.filename, file=self.logger)
    if p.output.description_file_name is None:
      p.output.description_file_name = reduce2.default_description_file_name(
        p.output.filename)

    if os.environ.get('PHENIX_OVERWRITE_ALL', False):
      self.data_manager.set_overwrite(True)

    # Existing output files stop the run here, not after it. Default names
    # with approach=add are not known yet (the charge is appended): they
    # keep the Sorry at write time.
    if p.output.write_files and not self.data_manager.get_overwrite():
      charge_pending = (p.approach == 'add' and
        self._default_output_filename)
      names = []
      if not charge_pending:
        names.append(p.output.filename)
      if not (charge_pending and self._default_description_file_name):
        names.append(p.output.description_file_name)
      reduce2.stop_if_output_files_exist(names)

  # ----------------------------------------------------------------------------

  def run(self):
    from iotbx.data_manager import DataManager
    from mmtbx.hydrogens import reduce_hydrogen
    import mmtbx.model
    import copy
    self.total_charge = None
    self._output_model = None
    self._water_altlocs = None
    self._cap_water_lines = []

    # Steps on the input model, before H placement
    source = self.data_manager.get_model()
    # Atoms with element X are removed first: the element is unknown, so
    # the steps below and H placement cannot handle them. The copy without
    # them is the model of the steps.
    sel_x = source.selection('element X')
    element_x_text = ''
    if sel_x.count(True) > 0:
      element_x_text = reduce2.element_x_text(source, sel_x,
        self.params.verbosity, self.logger)
    model = source.select(~sel_x)
    # A model shifted in memory (e.g. boxed with a map): the steps are done
    # in the frame and with the crystal symmetry of the unit cell, as
    # reduce2 works on it
    self._input_shift = None
    shift_cart = source.shift_cart()
    if shift_cart is not None and tuple(shift_cart) != (0, 0, 0):
      self._input_shift = (shift_cart, source.crystal_symmetry(),
        source.unit_cell_crystal_symmetry())
      model.shift_model_back()
    self._PrepareInput(model)

    # The prepared model in a new DataManager, as reduce2 would get it from
    # a file with these atoms (the input's crystal symmetry, restraint
    # objects, info and format), or in memory with the input's shift
    prepared = mmtbx.model.manager(
      model_input       = None,
      pdb_hierarchy     = model.get_hierarchy(),
      crystal_symmetry  = model.crystal_symmetry(),
      restraint_objects = source.get_restraint_objects(),
      log               = null_out())
    prepared.set_info(copy.deepcopy(source.info()))
    prepared._original_model_format = source._original_model_format
    if source.shift_cart() is not None:
      # the unit cell symmetry and the shift of the input
      prepared.set_unit_cell_crystal_symmetry_and_shift_cart(
        unit_cell_crystal_symmetry = source.unit_cell_crystal_symmetry())
      if self._input_shift is not None:
        shift_cart, box_cs, unit_cell_cs = self._input_shift
        prepared.shift_model_and_set_crystal_symmetry(shift_cart=shift_cart,
          crystal_symmetry=box_cs, unit_cell_crystal_symmetry=unit_cell_cs)
    else:
      # the CRYST1 1 1 1 placeholder of a cryo-EM file, which reduce2 writes
      # out, is found from the file records: kept as unit cell symmetry
      output_cs = reduce_hydrogen.get_output_crystal_symmetry(source)
      if prepared.crystal_symmetry() is None and output_cs is not None:
        prepared.set_unit_cell_crystal_symmetry(output_cs)
    dm = DataManager(datatypes=self.datatypes)
    for name in self.data_manager.get_restraint_names():
      dm.add_restraint(name, self.data_manager.get_restraint(name))
    dm.add_model(self.data_manager.get_default_model_name(), prepared)
    dm.set_overwrite(self.data_manager.get_overwrite())

    # reduce2 in memory, with the parameters of phenix.qmready
    self._reduce2 = self._MakeReduce2(dm)
    self._reduce2.validate()
    self._reduce2.run()
    r = self._reduce2.get_results()
    self._output_model = r.model
    # the returned model is in the caller's frame: the steps below and the
    # files are in that of the unit cell, as in reduce2
    if self._input_shift is not None:
      self._output_model.shift_model_back()
    self._hisCharges = r.his_charges
    self._output_cs = r.output_crystal_symmetry
    description = r.description
    description += element_x_text
    description += self._AltlocCompletionText()
    description += self._WaterAltlocsText()

    # Steps on the finished model: one copy with restraints for the
    # geometry regularization (bond outliers and clashes minimized away with
    # the smallest shift), the clash check (the finished model must be
    # clash-free), the dangling atoms (capping=True) and the total charge,
    # added to the default output file name (approach=add). With capping=True
    # the caps go on that copy as the last change to the hierarchy and it is
    # the output model.
    if self.params.approach != 'remove':
      qm_model = self._reduce2.rebuild_model(
        r.model.get_hierarchy().deep_copy(), make_restraints=True)
      description += self._RegularizeGeometry(qm_model)
      self._CheckQmreadyClashes(qm_model)
      description += self._HNotPlacedText(qm_model)
      if self.params.capping:
        from mmtbx.hydrogens import capping
        # capping.cap_model: the records, the charge of the capped model
        # (the caps as sigma bonds) and the caps, shared with qrefine
        cr = self._WithHisChargesHint(lambda: capping.cap_model(qm_model,
          guess_for_unknowns    = self.params.capping_guess_for_unknowns,
          use_neutron_distances = self._reduce2.params.use_neutron_distances,
          calculate_charge      = self.params.approach == 'add',
          log                   = self.logger,
          on_clash              = self._ReorientWatersAtCaps))
        if self.params.approach == 'add':
          self._ApplyTotalCharge(cr.total_charge)
        description += self._CapDanglingAtoms(qm_model, cr)
      elif self.params.approach == 'add':
        self._WithHisChargesHint(lambda: self._CalculateTotalCharge(qm_model))

    if self.params.output.write_files:
      self._reduce2.params.output.filename = self.params.output.filename
      self._reduce2.params.output.description_file_name = \
        self.params.output.description_file_name
      self._reduce2.write_output(self._output_model, description)
      self.params.output.filename = self._reduce2.params.output.filename
    # the returned model goes back into the caller's frame
    if self._input_shift is not None:
      shift_cart, box_cs, unit_cell_cs = self._input_shift
      self._output_model.shift_model_and_set_crystal_symmetry(
        shift_cart=shift_cart, crystal_symmetry=box_cs,
        unit_cell_crystal_symmetry=unit_cell_cs)

  # ----------------------------------------------------------------------------

  def _PrepareInput(self, model):
    # OXT, OP3, altloc completion, water alternates and the atom-complete
    # check, on the input model before H placement.
    # :param model: The copy of the input model; its hierarchy changes.
    from iotbx.pdb import altloc_completion
    # add OXT, and OP3 to a 5' phosphate that lacks it (a P with three O
    # cannot be capped with H)
    model.add_terminal_oxt()
    n_op3 = model.add_terminal_op3(log=self.logger)
    if n_op3:
      print("phenix.qmready: added OP3 to %d 5' phosphate(s) that lacked it"
        % n_op3, file=self.logger)
    # residues with partial alternative conformations: borrow the atoms
    # their conformers lack from each other. An ambiguous borrow is a
    # Sorry, except where the labels offer different atoms of the name (an
    # H, a D, or both), which leaves the gap open.
    # A blank atom of a microheterogeneity site (1ejg N of Pro A / Ser B, C
    # 22) goes into every conformer of the site: without its own N a Ser
    # conformer gets no H on it and a charge of -1
    self._altloc_completion = model.complete_altlocs()
    lines = altloc_completion.report_lines(self._altloc_completion)
    if lines:
      print("Altloc completion (atoms borrowed between conformers of a "
        "residue):", file=self.logger)
      for line in lines:
        print("  " + line, file=self.logger)
    # unlabelled partial-occupancy alternates around waters (two waters, a
    # water and a uniformly partial ligand, a water and one conformer of a
    # split residue, within 2.2 A) get altloc labels: labels only, so the
    # scattering is unchanged; H placement and the clash check then see
    # conformers instead of a clash (iotbx.pdb.water_altlocs)
    self._water_altlocs = model.label_water_alternates(log=self.logger)
    if self._water_altlocs.n_labelled:
      print("Water alternates labelled: %d (labels only, scattering "
        "unchanged)" % self._water_altlocs.n_labelled, file=self.logger)
    # make sure model is atom-complete. With capping=True a listing only:
    # the atoms left with a dangling bond are capped at the end
    if not model.is_atom_complete():
      missing = model.missing_atoms_by_residue()
      print("Missing atoms found (this may or may not be an issue):",
        file=self.logger)
      for k, v in missing.items():
        print("  where: '%s' missing:"%k,v, file=self.logger)
      if not self.params.capping:
        raise Sorry(
          "Model misses non-H atoms. Model must be atom-complete for "
          "phenix.qmready with capping=False (the default capping=Auto caps "
          "the dangling bonds with H).")
      print("capping=True: continuing, dangling bonds are capped with H at "
        "the end", file=self.logger)

  # ----------------------------------------------------------------------------

  def _MakeReduce2(self, data_manager):
    # reduce2.Program for the prepared model: the parameters of this run
    # without capping and capping_guess_for_unknowns, plus the settings
    # phenix.qmready forces. reduce2 writes no files: this program writes
    # them after its own steps.
    # :param data_manager: The DataManager with the prepared model.
    # :return: The reduce2.Program, not yet validated.
    from iotbx import cli_parser
    parser = cli_parser.CCTBXParser(program_class=reduce2.Program,
      logger=null_out())
    source = self.master_phil.format(python_object=self.params)
    source.objects = [o for o in source.objects
      if o.name not in ('capping', 'capping_guess_for_unknowns')]
    working, unused = parser.master_phil.fetch(source=source,
      track_unused_definitions=True)
    assert len(unused) == 0, [u.path for u in unused]
    params = working.extract()
    # the values phenix.qmready always uses (its defaults); a different value
    # given is not used, one log line each
    for name, value in (('use_neutron_distances', True),
        ('n_terminal_charge', 'all_chain_starts'),
        ('na_terminal_h', 'all_unlinked_ends')):
      given = getattr(params, name)
      if given != value:
        setattr(params, name, value)
        print('phenix.qmready: %s set to %s (%s given: not used)' % (name,
          value, given), file=self.logger)
      elif name == 'use_neutron_distances':
        print('phenix.qmready: use_neutron_distances set to True',
          file=self.logger)
    # water H with approach=add, whatever add_h_to_water is (the default
    # False included); approach=optimize follows add_h_to_water
    if self.params.approach == 'add' and not params.add_h_to_water:
      params.add_h_to_water = True
      print('phenix.qmready: add_h_to_water set to True (approach=add)',
        file=self.logger)
    if self.params.capping:
      if not params.ignore_missing_restraints:
        params.ignore_missing_restraints = True
        print('capping=True: ignore_missing_restraints set to True (residues '
          'without a dictionary are handled by capping)', file=self.logger)
    params.output.write_files = False
    return reduce2.Program(data_manager, params,
      master_phil=parser.master_phil, logger=self.logger)

  # ----------------------------------------------------------------------------

  def _RegularizeGeometry(self, model):
    # Bond outliers and clashes of the finished model are minimized away
    # with the smallest shift (regularize_geometry(), riding H), on the
    # rebuilt copy with restraints, before the clash check and the caps.
    # The coordinates go back to the output model (the same atoms in the
    # same order), which is written with capping=False.
    # :param model: The rebuilt copy of the output model with restraints;
    # its coordinates change.
    # :return: The description-file text; also in the log.
    from io import StringIO
    report = StringIO()
    model.set_log(report)
    r = model.regularize_geometry()
    model.set_log(null_out())
    if not r.needed:
      text = ('qmready: geometry regularization not needed (no bond outliers '
        'or clashes)\n')
    else:
      text = report.getvalue()
      atoms = self._output_model.get_atoms()
      qm_atoms = model.get_atoms()
      assert atoms.size() == qm_atoms.size()
      for a, qm_a in zip(atoms, qm_atoms):
        assert a.id_str() == qm_a.id_str(), (a.id_str(), qm_a.id_str())
      self._output_model.set_sites_cart(model.get_sites_cart())
    print(text, file=self.logger)
    return '\n' + text

  def _CheckQmreadyClashes(self, model):
    # Sorry if the finished model has a non-bonded contact below 1.0 A.
    # Checked on a copy with restraints (the output model has none); H
    # included, as geometry_statistics() drops H with the X-ray table.
    # :param model: The rebuilt copy of the output model with restraints.
    from cctbx import geometry_restraints
    from scitbx.array_family import flex
    sites = model.get_sites_cart()
    nb = model.get_restraints_manager().geometry.pair_proxies(
      sites_cart=sites).nonbonded_proxies
    # simple proxies first, then symmetry (asu) proxies
    d = geometry_restraints.nonbonded_deltas(sites_cart=sites,
      sorted_asu_proxies=nb)
    if d.size() == 0 or flex.min(d) >= 1.0:
      return
    k = flex.min_index(d)
    n = nb.simple.size()
    if k < n:
      i, j = nb.simple[k].i_seqs
      where = ''
    else:
      i, j = nb.asu[k-n].i_seq, nb.asu[k-n].j_seq
      where = ' (symmetry mate)'
    atoms = model.get_hierarchy().atoms()
    raise Sorry("Bad clash(es) prevents phenix.qmready: %s - %s%s %.3f A"
      % (atoms[i].id_str(), atoms[j].id_str(), where, d[k]))

  # ----------------------------------------------------------------------------

  def _CalculateTotalCharge(self, model):
    # Without capping: the total charge of the finished model (same as Q|R
    # qr.finalise with calculate_charge=True).
    # :param model: The rebuilt copy of the output model with restraints
    # (the clash-check copy); not changed.
    from mmtbx.ligands import electrons
    # On reduce2's rebuilt copy (interpreted with the user CIFs), not a
    # second process() inside electrons
    distribution = electrons.run(
      model                 = model,
      return_formal_charges = True,
    )
    self._ApplyTotalCharge(distribution.get_total_charge())

  def _ApplyTotalCharge(self, total_charge):
    # Report the total charge and, if the output file names were not
    # specified, insert it into them: model.pdb -> modelH_charge-3.pdb
    make_sub_header('Calculating total charge', out=self.logger)
    self.total_charge = total_charge
    print('Total charge:', self.total_charge, file=self.logger)
    if self._default_output_filename:
      base, suffix = os.path.splitext(self.params.output.filename)
      self.params.output.filename = "%s_charge%s%s"%(
        base, str(self.total_charge), suffix)
      if self._default_description_file_name:
        base = os.path.splitext(self.params.output.description_file_name)[0]
        self.params.output.description_file_name = "%s_charge%s.txt"%(
          base, str(self.total_charge))

  # ----------------------------------------------------------------------------

  def _WithHisChargesHint(self, f):
    # the total charge's Sorry (conformers with different charges, marked in
    # electrons.py) gets the His charges hint; one plain Sorry, no chaining
    try:
      return f()
    except Sorry as e:
      metals = getattr(e, 'metals_without_charge', None)
      if metals:
        # electrons.py points to its PHIL parameter specific_atom_charges,
        # which phenix.qmready does not have: the charge comes from the model
        from mmtbx.ligands import electrons
        shown = ', '.join(metals[:10])
        if len(metals) > 10: shown += ', ... (%d in all)' % len(metals)
        raise Sorry('The total charge (phenix.qmready) needs the charge of '
          'every metal ion, and the model gives none for: %s.\n'
          'Only %s have a default charge. Give the charge of any other metal '
          'in the model: in a PDB file in columns 79-80 of its ATOM/HETATM '
          'record, right after the element symbol (for example Mn2+, Fe3+); '
          'in mmCIF as _atom_site.pdbx_formal_charge.' % (shown, ', '.join(
          '%s %d+' % (k, v) for k, v in sorted(
          electrons.default_metal_charges.items())))) from None
      if not getattr(e, 'conformer_charge_mismatch', False):
        raise
      hint = self._HisChargesHint()
      r = Sorry(str(e) + ('\n' + hint if hint else ''))
      r.conformer_charge_mismatch = True
      raise r from None

  def _HisWithDifferentRingH(self):
    # 'chain resseq' of each His whose conformers have different numbers of
    # ring H (HD1, HE2 or D), in the output model as it is
    out = []
    ring_h = ('HD1', 'HE2', 'DD1', 'DE2')
    models = self._output_model.get_hierarchy().models()
    for model in models:
      for chain in model.chains():
        for rg in chain.residue_groups():
          n = {}
          for ag in rg.atom_groups():
            if ag.resname.strip().upper() != 'HIS':
              continue
            n[ag.altloc] = len([a for a in ag.atoms()
                                if a.name.strip().upper() in ring_h])
          if len(n) > 1:
            blank = n.pop('', 0)
            if len(set(blank + x for x in n.values())) > 1:
              text = ' '.join(x for x in (chain.id.strip(),
                rg.resseq.strip() + rg.icode.strip()) if x)
              if len(models) > 1:
                text = 'model %s %s' % (model.id.strip(), text)
              if text not in out:
                out.append(text)
    return out

  def _HisChargesHint(self):
    # why His conformers kept different charges (reconcile_his_charges),
    # from each His's category and the model's outcome code, never from text
    from mmtbx.reduce import HisCharges
    out = []
    if not self.params.reconcile_his_charges:
      his = self._HisWithDifferentRingH()
      if his:
        out.append('His %s: conformer charges differ; '
          'reconcile_his_charges=True (the default with phenix.qmready) '
          'gives a His one charge where the scores allow it'
          % ', '.join(his))
    for m in self._hisCharges or []:
      if m['code'] == HisCharges.FIRST_RUN_ERROR:
        out.append('His charges were not reconciled: optimized again without '
          'reconciliation after an error in the first run (%s); please '
          'report this' % m['detail'])
      for c in m['cases']:
        charges = set(HisCharges.state_charge(v) for v in c['final'].values())
        if len(charges) < 2:
          continue
        where = 'His %s' % ' '.join(str(x) for x in c['key'][1:]).strip()
        dec = c['decision']
        if c['category'] == 'metal':
          out.append('%s: conformer charges differ (%s; expected)' % (where,
            dec[len('kept: '):]))
        elif c['category'] == 'restored' and m['code'] == HisCharges.INTERNAL:
          out.append('%s: conformer charges differ: the first result was '
            'kept after an internal error (%s); please report this' % (
            where, m['detail']))
        elif c['category'] in ('unchanged', 'changed'):
          out.append('%s: conformer charges differ (%s)' % (where, dec))
        else:
          out.append('reduce2 kept %s with different charges (%s); set a '
            'common state with protonation { selection = ... state = ... }; '
            'a broader alternative (changes all flip decisions): '
            'add_flip_movers=True' % (where, dec))
    return '\n'.join(out)

  # ----------------------------------------------------------------------------

  def _AltlocCompletionText(self):
    # The Altloc completion section of the description file, the lines
    # printed to the log after complete_altlocs().
    # :return: The description-file text ('' if nothing was reported).
    from iotbx.pdb import altloc_completion
    lines = altloc_completion.report_lines(self._altloc_completion)
    if not lines: return ''
    lines = ['', 'Altloc completion (atoms borrowed between conformers of a '
      'residue):'] + ['  ' + line for line in lines]
    return '\n'.join(lines) + '\n'

  def _WaterAltlocsText(self):
    # The Water alternates section of the description file, the labels
    # given by label_water_alternates() and the overlaps left to the user,
    # as printed to the log.
    # :return: The description-file text ('' if nothing was labelled or
    # reported).
    r = self._water_altlocs
    if r.n_labelled == 0 and not r.manual: return ''
    lines = ['', 'Water alternates (altloc labels for unlabelled '
      'partial-occupancy alternates; labels only, scattering unchanged): '
      '%d labelled' % r.n_labelled]
    lines += ['  %s -> altloc %s' % (label, altloc)
              for label, altloc in r.labelled]
    lines += ['  not labelled: ' + line for line in r.manual]
    return '\n'.join(lines) + '\n'

  def _HNotPlacedText(self, model):
    # The residues of the finished model that miss H (an H that placement
    # dropped: no parameterization, a metal site, a link). Residues that
    # miss non-H atoms (truncated, capping=True) are listed by the
    # atom-complete check instead.
    # :param model: The finished model with restraints, not yet capped.
    # :return: The description-file text ('' if none); also in the log.
    heavy = model.missing_atoms_by_residue()
    lines = []
    for k, v in model.missing_atoms_by_residue(include_hydrogens=True).items():
      if k in heavy: continue
      lines.append('  %s: %s' % (k, ' '.join(v)))
    if not lines: return ''
    lines = ['qmready: H not placed (see the H placement report above):'
      ] + lines
    text = '\n'.join(lines) + '\n'
    print(text, file=self.logger)
    return '\n' + text

  # ----------------------------------------------------------------------------

  def _ReorientWatersAtCaps(self, model, clashes):
    # capping=True: the water H are placed before the caps exist, so a cap
    # can end up inside a water H (4zm7: GLU 94 deposited without CD, a water
    # 2.4 A from its CG). The H of such waters are taken off and placed again
    # by the water placement, now with the caps in their environment; the
    # other waters keep their H (existing_h=keep). The caps do not move.
    # Not with several MODELs (the placement takes one model): the clash
    # then stops capping, as any other.
    # :param model: The capped copy; its hierarchy is changed in place.
    # :param clashes: capping.cap_clashes(): (distance, cap, other, rt_mx).
    from iotbx import pdb
    from mmtbx.hydrogens import water_protonation
    root = model.get_hierarchy()
    if len(root.models()) != 1 or not self._reduce2.water_hydrogens_on():
      return
    get_class = pdb.common_residue_names_get_class
    waters = []
    for d, cap, other, rt_mx in clashes:
      ag = other.parent()
      if not other.element_is_hydrogen(): continue
      if get_class(name=ag.resname) != 'common_water': continue
      rg = ag.parent()
      if rg.memory_id() in [w.memory_id() for w, line in waters]: continue
      waters.append((rg, '%s %s %s%s: H placed again, %.2f A from cap %s of '
        '%s %s %s%s' % (ag.resname.strip(), rg.parent().id.strip(),
        rg.resseq.strip(), rg.icode.strip(), d, cap.name.strip(),
        cap.parent().resname.strip(), cap.parent().parent().parent().id.strip(),
        cap.parent().parent().resseq.strip(),
        cap.parent().parent().icode.strip())))
    if not waters: return
    for rg, line in waters:
      for ag in rg.atom_groups():
        for a in [a for a in ag.atoms() if a.element_is_hydrogen()]:
          ag.remove_atom(a)
    water_protonation.place_water_hydrogens(root, element='H',
      existing_h='keep',
      **self._reduce2.water_placement_settings(self._output_model))
    root.atoms().reset_i_seq()
    self._cap_water_lines = [line for rg, line in waters]

  def _CapDanglingAtoms(self, model, r):
    # capping=True: the output model and the Capping report after
    # capping.cap_model() capped model's hierarchy in place, as the last
    # change to the hierarchy (caps not named after a dictionary atom:
    # occupancy 0, selectable as capping_h; all caps are restrained by
    # pdb_interpretation when the model is processed). The
    # output model is an unprocessed manager on the capped hierarchy; it is
    # not processed again.
    # :param model: The rebuilt copy with restraints, capped; its X-ray
    # structure and restraints are stale.
    # :param r: The cap_model() result (dangling, capped, warnings).
    # :return: The Capping section of the description file (also printed to
    # the log). Lists are capped at 20 entries unless verbosity > 2.
    import mmtbx.model
    make_sub_header('Capping dangling bonds', out=self.logger)
    dangling, result, parity = r.dangling, r.capped, r.warnings
    self._output_model = mmtbx.model.manager(
      model_input       = None,
      pdb_hierarchy     = model.get_hierarchy(),
      crystal_symmetry  = self._output_model.crystal_symmetry(),
      restraint_objects = self._output_model.get_restraint_objects(),
      stop_for_unknowns = False,
      log               = null_out())
    # the unit cell symmetry of the written file, as reduce2's returned model
    if self._output_cs is not None:
      self._output_model.set_unit_cell_crystal_symmetry(self._output_cs)
    cap = None if self.params.verbosity > 2 else 20
    lines = ['', 'Capping']
    def section(entries, title=None):
      if not entries: return
      indent = '  '
      if title is not None:
        lines.append('  ' + title)
        indent = '    '
      shown = entries if cap is None else entries[:cap]
      for e in shown:
        lines.append(indent + e)
      if len(shown) < len(entries):
        lines.append('%s(+%d more)' % (indent, len(entries) - len(shown)))
    # cap_dangling_atoms() reports in record order
    section([line for record, line in zip(dangling.records, result.lines)
             if record.source != 'guess'])
    guessed = [line for record, line in zip(dangling.records, result.lines)
               if record.source == 'guess']
    section(guessed, 'Capped by element valence (no dictionary):')
    if guessed:
      lines.append('    Warning: no dictionary for these residues, so their '
        'H count comes from element valence and the bonds found by distance; '
        'check them, or give a restraint file for the residue')
    section(['%s: %s' % (label, reason) for label, reason in dangling.skipped],
      'Not capped:')
    if dangling.skipped:
      lines.append('    Warning: with these atoms the model is not ready for '
        'QM (qr.refine and phenix.refine main.use_qrefine=True stop on '
        'them): add the missing atoms or remove the residue')
    section(list(result.warnings) + list(parity))
    section(self._cap_water_lines,
      'Waters re-oriented (their H were closer than 1.0 A to a cap):')
    lines.append('  Capped %d atoms in %d residues with %d H' % (
      result.n_atoms, result.n_residues, result.n_added))
    text = '\n'.join(lines) + '\n'
    # the same section in the log, so it is not lost without files
    print(text, file=self.logger)
    return text

  # ----------------------------------------------------------------------------

  def get_results(self):
    '''
    Returns
    -------
    group_args
      model: the output model (None before run()); total_charge: the total
      charge with approach=add, otherwise None.
    '''
    return group_args(
      model        = getattr(self, '_output_model', None),
      total_charge = getattr(self, 'total_charge', None))
