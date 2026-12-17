"""The conformers of a model with alternate conformations.

conformer_selections() gives the atoms of each conformer,
conformer_models() a model of each, without altlocs, and conformer_model()
the model of one. Which atoms a conformer holds is decided by
iotbx.pdb.conformers, from the model's covalent bonds
(mmtbx.hydrogens.capping.bond_table with covalent_only=True, which leaves
out water coordination, solvent network and H bond restraints), bonds to
symmetry copies (its symmetry_bonds) included. The bonds of metal atoms
and those of origin "metal coordination" are given apart, so that a metal
does not link an ion or the ligands of a metal into the other conformers,
while it still counts for the H on the atom it binds; a metal counts only
where the restraints bond it, as
pdb_interpretation.automatic_linking.link_metals=True makes them (the
default, Auto, links only some metals). A model with altlocs needs its
restraints.

A conformer model holds the atoms of its conformer, as the model has them:
a conformer truncated in the model is truncated in its model. A caller
that wants complete conformers completes the model first
(complete_altlocs(), then process(make_restraints=True), as completing
unsets the restraints), with the limit iotbx.pdb.conformers states for a
completed hierarchy.
"""

def _bonds(model):
  """(bonded, metal_bonded) of model (module docstring), None without
  altlocs."""
  if not model.get_hierarchy().altlocs_present():
    return None
  assert model.get_restraints_manager() is not None, \
    "the conformers of a model with altlocs need its restraints"
  from iotbx.pdb.water_altlocs import is_metal as metal
  from mmtbx.hydrogens import capping
  is_metal = [metal(atom) for atom in model.get_hierarchy().atoms()]
  # metal_bonds holds the "metal coordination" bonds, which also bond
  # single-atom Se, Sb and Te residues: the linking treats them as metals,
  # metals_upper_set() does not list them
  metal_bonded = {}
  symmetry_bonds = {}
  table = capping.bond_table(model, covalent_only=True,
    symmetry_bonds=symmetry_bonds, metal_bonds=metal_bonded)
  bonded = {}
  for source in (table, symmetry_bonds):
    for i, partners in source.items():
      for j in partners:
        target = bonded
        if is_metal[i] or is_metal[j]:
          target = metal_bonded
        if i not in target:
          target[i] = set()
        target[i].add(j)
  return bonded, metal_bonded

def conformer_selections(model, linked_atoms=None):
  """The atoms of each conformer.

  Calls iotbx.pdb.conformers.conformer_selections with the bonds of model
  (module docstring).

  Parameters
  ----------
  model : mmtbx.model.manager
    With restraints (process(make_restraints=True)), if it has altlocs.
  linked_atoms : iterable or None
    i_seqs of atoms bonded to atoms the model lacks (a cut bond): their
    residue joins every conformer, whatever its bonds and occupancies.

  Returns
  -------
  list
    [(altloc, flex.bool selection)], one for each conformer of model
    (iotbx.pdb.conformers.conformer_altlocs()); empty without altlocs.

  Raises
  ------
  AssertionError
    model has altlocs and no restraints manager.
  """
  import iotbx.pdb.conformers
  bonds = _bonds(model)
  if bonds is None:
    return []
  bonded, metal_bonded = bonds
  return iotbx.pdb.conformers.conformer_selections(model.get_hierarchy(),
    bonded, linked_atoms=linked_atoms, metal_bonded=metal_bonded)

def _drop_atom_state(model):
  """Drop what indexes the atoms of model and process() does not make
  again: the riding H manager, refinement flags, TLS groups, anomalous
  scatterer groups and restraint scale factors. For a model that process()
  sorts again."""
  model.unset_riding_h_manager()
  model.set_refinement_flags(None)
  model.tls_groups = None
  model.set_anomalous_scatterer_groups([])
  model.rsm = None

def _atom_labels(hierarchy):
  """id_str() of each atom of hierarchy, in order: what names an atom
  across process(), which sorts the atoms and can reset their tmp."""
  return [atom.id_str() for atom in hierarchy.atoms()]

def _process(model, values, params):
  """Process model with params; returns values, one per atom of model,
  in the order of its atoms after process(), which sorts them."""
  from copy import deepcopy
  from scitbx.array_family import flex
  value_of = dict(zip(_atom_labels(model.get_hierarchy()), values))
  model.process(make_restraints=True,
                pdb_interpretation_params=deepcopy(params))
  result = flex.size_t()
  for label in _atom_labels(model.get_hierarchy()):
    result.append(value_of[label])
  return result

def _rebuild(model, i_seqs, params):
  """Process model, a conformer, again on its own (conformer_models with
  rebuild=True); process() arranges and sorts its atoms. Returns i_seqs,
  the i_seqs of its atoms, in their new order."""
  _drop_atom_state(model)
  # not reset_after_changing_hierarchy(), which drops the scattering table
  model.unset_ncs_constraints_groups()
  return _process(model, i_seqs, params)

def conformer_models(model, linked_atoms=None, rebuild=False):
  """A model of each conformer, without altlocs.

  Each conformer (conformer_selections) is selected from model (select())
  with its restraints, and its altlocs are cleared
  (iotbx.pdb.conformers.clear_altlocs); without rebuild, the conformer
  models are not processed again. A conformer model holds the atoms of its
  conformer, as model has them (module docstring).

  Without rebuild, the restraints are those of model, selected, and they
  lack what model does not restrain: terms between atoms of different
  altlocs, nonbonded ones too (nothing keeps a residue that joined off the
  conformer's own atoms), where a residue joins a conformer with another
  altloc (the result names these residues) or the conformer takes an H or
  D of another altloc (an H-N-CA angle to a CA of the conformer's own
  altloc); the bonds between the parts of a residue listed in two places;
  and at a microheterogeneity site, those of an atom without an altloc to
  the residue whose name it does not carry (the N of 1ejg residue 22, PRO
  in A and SER in B and C: no N-H bond in B and C). They also keep model's
  nonbonded terms between atoms that the conformer bonds (1jxt 25: the CB
  of LEU, without an altloc, and the CG1 of ILE in B). They keep a plane
  restraint of another altloc, less its atoms of that altloc, where four
  atoms or more remain, so a plane can end up restrained twice (the ring
  of 6e21 PHE 110, without altlocs, with its H and D in A and B). Where
  these terms matter, for geometry or for the bonds of an atom (the N-H of
  SER in 1ejg 22), use rebuild=True: each conformer model is then
  processed on its own, which makes these terms for its atoms, with the
  pdb_interpretation parameters of model
  (get_current_pdb_interpretation_params(), the defaults for a model that
  select() or deep_copy() made), flip_symmetric_amino_acids off (a
  conformer alone can decide a flip that the conformers together do not),
  its atoms arranged and sorted as process() does.

  Each conformer model has what select() gives a model: the crystal
  symmetry, unit cell, shift, input format, restraint objects, monomer
  parameters, stop_for_unknowns and scattering table of model, restraints
  added to model after processing (water coordination, reference
  restraints), and what indexes the atoms: the riding H manager,
  refinement flags, TLS, NCS constraint and anomalous scatterer groups
  and restraint scale factors. With rebuild=True it has the restraints and
  the pdb_interpretation parameters it is processed with, not the
  restraints added to model after processing, and not what indexes the
  atoms; without rebuild, get_current_pdb_interpretation_params() gives
  the defaults, not those its restraints were made with.

  Parameters
  ----------
  model : mmtbx.model.manager
    With restraints (process(make_restraints=True)), if it has altlocs.
  linked_atoms : iterable or None
    As in conformer_selections.
  rebuild : bool
    Process each conformer model on its own instead of selecting the
    restraints.

  Returns
  -------
  list
    [group_args(altloc, i_seqs, model, joined_residues)], one for each
    conformer of model (iotbx.pdb.conformers.conformer_altlocs()), empty
    without altlocs; i_seqs a flex.size_t: atom k of the conformer model
    is atom i_seqs[k] of model
    (the atoms of conformer_selections, in their order in the conformer
    model); joined_residues the residues ("ALA A 3") that join the
    conformer with heavy atoms of another altloc, whose restraints to
    atoms of the conformer's own altloc the conformer model has only with
    rebuild=True.

  Raises
  ------
  AssertionError
    model has altlocs and no restraints manager.
  Sorry
    A conformer has two atoms of one name in one residue (a residue number
    used twice in a chain under one residue name); or, with rebuild=True,
    processing a conformer model fails (an atom of unknown element, for
    one), or a selection in the pdb_interpretation parameters of model (in
    geometry_restraints.edits, for one) selects no atom or more than one
    in it.
  """
  import iotbx.pdb.conformers
  altlocs = iotbx.pdb.conformers.conformer_altlocs(model.get_hierarchy())
  if not altlocs:
    return []
  return _models(model, altlocs, linked_atoms, rebuild)

def conformer_model(model, altloc, linked_atoms=None, rebuild=False):
  """The model of one conformer, without altlocs.

  The entry of conformer_models for altloc, made without the models of the
  other conformers.

  Parameters
  ----------
  model : mmtbx.model.manager
    With restraints (process(make_restraints=True)), if it has altlocs.
  altloc : str
    A conformer of model (iotbx.pdb.conformers.conformer_altlocs()).
  linked_atoms : iterable or None
    As in conformer_selections.
  rebuild : bool
    As in conformer_models.

  Returns
  -------
  libtbx.group_args
    group_args(altloc, i_seqs, model, joined_residues) as in
    conformer_models.

  Raises
  ------
  Sorry
    altloc is no conformer of model, or as conformer_models.
  AssertionError
    model has altlocs and no restraints manager.
  """
  from libtbx.utils import Sorry
  import iotbx.pdb.conformers
  altlocs = iotbx.pdb.conformers.conformer_altlocs(model.get_hierarchy())
  if altloc not in altlocs:
    raise Sorry(f"No conformer {altloc!r} in the model (conformers: "
      f"{', '.join(altlocs) or 'none'})")
  return _models(model, [altloc], linked_atoms, rebuild)[0]

def _models(model, altlocs, linked_atoms, rebuild):
  """conformer_models for the conformers of altlocs, altlocs of model."""
  from copy import deepcopy
  from libtbx import group_args
  from libtbx.utils import Sorry
  import iotbx.pdb.conformers
  bonded, metal_bonded = _bonds(model)
  hierarchy = model.get_hierarchy()
  residue_of = iotbx.pdb.conformers.residue_indices(hierarchy, bonded)
  selections = iotbx.pdb.conformers.conformer_selections(hierarchy, bonded,
    linked_atoms=linked_atoms, metal_bonded=metal_bonded, altlocs=altlocs)
  params = None
  if rebuild:
    params = deepcopy(model.get_current_pdb_interpretation_params())
    params.pdb_interpretation.flip_symmetric_amino_acids = False
  result = []
  for altloc, selection in selections:
    conformer = model.select(selection)
    # its X-ray structure at the sites of its atoms, which a caller may have
    # moved since model's was made
    xrs = conformer.get_xray_structure()
    if xrs is not None:
      xrs.set_sites_cart(conformer.get_sites_cart())
    iotbx.pdb.conformers.clear_altlocs(conformer.get_hierarchy(),
      residue_of.select(selection))
    try:
      conformer.get_hierarchy().overall_counts(
        ).raise_duplicate_atom_labels_if_necessary()
    except Sorry as e:
      raise Sorry(f"Conformer {altloc} (a residue number used twice in a "
        f"chain?): {e}")
    conformer.reset_after_relabelling_hierarchy()
    i_seqs = selection.iselection()
    if rebuild:
      i_seqs = _rebuild(conformer, i_seqs, params)
    result.append(group_args(altloc=altloc, i_seqs=i_seqs, model=conformer,
      joined_residues=iotbx.pdb.conformers.joined_residues(hierarchy,
        altloc, selection)))
  return result
