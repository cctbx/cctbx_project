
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
import libtbx.path
import mmtbx
import mmtbx.monomer_library.server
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

def _atom_key_with_segid(atom):
  return _submodel_atom_key(atom) + (atom.segid,)

def _positions_of(selected, work_atoms, atoms_of_model):
  """
  Where the selected H and D of a processed model (work_atoms) are in the
  MODEL it was made of (atoms_of_model), by their labels with the segid:
  processing can change the order of the atoms.

  Returns
  -------
  list of int or None
    Sorted. None: nothing is selected, or the labels of a selected atom are
    also those of an H or D that is not selected, so they do not tell which
    atom it is.
  """
  if selected is None: return None
  n_selected = collections.Counter([_atom_key_with_segid(work_atoms[i])
    for i in selected.iselection()])
  found = collections.defaultdict(list)
  for position, atom in enumerate(atoms_of_model):
    if not atom.element_is_hydrogen(): continue
    key = _atom_key_with_segid(atom)
    if key in n_selected: found[key].append(position)
  if sorted(n_selected.items()) != sorted(
      [(key, len(v)) for key, v in found.items()]):
    return None
  return sorted([position for v in found.values() for position in v])

def _atom_index_by_key(hierarchy):
  """Map each atom's identity key, with the segid, to its index in
  hierarchy.atoms() order. Returns None if any two atoms share a key, since
  the mapping would then be ambiguous."""
  ret = {}
  for i, a in enumerate(hierarchy.atoms()):
    key = _atom_key_with_segid(a)
    if key in ret:
      return None
    ret[key] = i
  return ret

def _gather_atom_parameters(key_to_index, hierarchy):
  """Collect the coordinates, occupancies, and B factors of the atoms in the
  given single-model hierarchy, ordered by the master's atom indices.  Returns
  (sites, occs, bs) or None when the hierarchy's atoms do not correspond
  one-to-one with the master's (for example a malformed ensemble whose models
  differ in composition, or in a segid: the master has its own)."""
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
    idx = key_to_index.get(_atom_key_with_segid(a))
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
  work = processed_master.deep_copy()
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

def _shifted_back(model, for_mates=False):
  """For a model that carries a shift (a program cut it into a box in
  memory; it keeps the cell of the crystal): a copy at its place in the
  crystal, with that cell, and what _shifted_forth() needs to undo it.
  Symmetry copies are made from the cell of the crystal. Without a shift,
  or with a shift of zero: the model itself and None.
  for_mates: for counting the clashes with mates, where the working cell
  must not be taken for the crystal's. Then a copy also for a recorded
  shift of zero, whatever the two cells are (H placement would drop the
  original one). A model whose original cell allows no contacts (none, or
  the CRYST1 1 1 1 placeholder) gets the box that a model without a cell
  gets, is moved back in it, and has the placeholder as its original
  cell, which get_output_crystal_symmetry() reads. On the path that
  counts symmetry clashes the placeholder never becomes the working
  cell: restraints would be rebuilt in it."""
  shift = model.shift_cart()
  if shift is None:
    return model, None
  moved = tuple(shift) != (0, 0, 0)
  original = None # as shift_model_and_set_crystal_symmetry() chooses it
  no_crystal = False
  if for_mates:
    from mmtbx.hydrogens import reduce_hydrogen
    original = model.unit_cell_crystal_symmetry()
    no_crystal = reduce_hydrogen.contact_symmetry(original) is None
  elif not moved:
    return model, None
  box_symmetry = model.crystal_symmetry()
  model = model.deep_copy()
  if model.get_restraints_manager() is not None:
    # The move would rebuild them in the cell of the crystal, which can
    # fail for a model in a tight box. Nothing here uses them: the model
    # is interpreted again.
    model.unset_restraints_manager()
  if not no_crystal:
    model.shift_model_back()
  else:
    # the box first: the move needs a working cell
    model.add_crystal_symmetry_if_necessary(force=True)
    if moved:
      model.shift_model_and_set_crystal_symmetry(undo_shift_cart=True)
    if original is None:
      from cctbx import crystal
      original = crystal.unit_crystal_symmetry()
    model.set_unit_cell_crystal_symmetry(original)
  return model, (tuple(shift), box_symmetry, original)

def _shifted_forth(model, box):
  """model, which is at its place in the crystal, moved into the box of
  _shifted_back(), in place."""
  shift, box_symmetry, original = box
  model.shift_model_and_set_crystal_symmetry(
    shift_cart=shift, crystal_symmetry=box_symmetry,
    unit_cell_crystal_symmetry=original)

def _moved_by(xyz, shift):
  """A point of the output (a clash point, a dot) moved by shift, with the
  three decimals probe2 writes."""
  return [round(x + d, 3) for x, d in zip(xyz, shift)]

def _shift_saved_dots(probe_json, shift):
  """The dots of save_probe_output (the JSON text of probe2), moved by
  shift."""
  saved = json.loads(probe_json)
  for dot in saved["flat_results"]:
    for key in ("loc", "spike"):
      dot[key] = _moved_by(dot[key], shift)
  return json.dumps(saved)

def _note_owner(owners, key, owner):
  """owners[key] is owner, or -1 once two different ones have the key"""
  if key not in owners:
    owners[key] = owner
  elif owners[key] != owner:
    owners[key] = -1

class _unrestrained_residues(object):
  """
  The residues of one MODEL without restraints, and which of them an atom
  of a clash (atom_info) is in. See residues_without_restraints().
  """
  def __init__(self):
    self.residues = [] # dict(chain_id, resseq, icode, resname), as in the model
    self.labels = []   # per residue: (chain id, number, icode, name)
    # atom as a clash names it -> index of its residue; -1: the residue
    # has restraints, or two residue groups have an atom with these labels
    self.atoms = {}

  def add(self, label, record):
    self.residues.append(record)
    self.labels.append(label)
    return len(self.residues) - 1

  def add_atom(self, label, name, altloc, index):
    _note_owner(self.atoms, label + (name.strip(), altloc.strip()), index)

  def inside(self, atom_1, atom_2):
    """
    The index of the residue that both atoms (atom_info) are in, or None:
    also when the labels of one of them do not say which residue group it
    is in. Not for a clash with a symmetry mate.
    """
    found = [self.atoms.get((a.chain_id, int(a.resseq), a.icode.strip(),
      a.resname.strip().upper(), a.name.strip(), a.altloc.strip()), -1)
      for a in (atom_1, atom_2)]
    if found[0] < 0 or found[0] != found[1]:
      return None
    return found[0]

  def without_clashes_inside(self, clashes, atoms_of=None):
    """
    (the clashes that are not between two atoms of one of these residues,
    the number left out per residue index). atoms_of: the two atoms
    (atom_info) of a clash; None: its atoms_info. The clashes with symmetry
    mates are not in clashes.
    """
    kept = []
    left_out = {}
    for c in clashes:
      index = self.inside(*(c.atoms_info if atoms_of is None
        else atoms_of(c)))
      if index is None:
        kept.append(c)
      else:
        left_out[index] = left_out.get(index, 0) + 1
    return kept, left_out

  def with_counts(self, left_out):
    """residues with num_clashes_left_out (left_out: by index), by label"""
    return [dict(self.residues[i], num_clashes_left_out=left_out.get(i, 0))
      for i in sorted(range(len(self.residues)),
        key=lambda i: (self.labels[i], i))]

def hydrogens_are_kept(model, keep_hydrogens, n_hydrogen_cut_off=0):
  """
  Whether the H and D of the model stay: it is asked for and the model has
  more than n_hydrogen_cut_off of them. Otherwise placement removes them
  and adds its own (check_and_add_hydrogen()).
  """
  if not keep_hydrogens: return False
  elements = model.get_hierarchy().atoms().extract_element()
  # strangely the elements can have a space when coming from phenix.clashscore
  # but no space when coming from phenix.molprobity
  h_count = elements.count('H')
  if h_count <= n_hydrogen_cut_off: h_count += elements.count(' H')
  if h_count <= n_hydrogen_cut_off: h_count += elements.count('D')
  if h_count <= n_hydrogen_cut_off: h_count += elements.count(' D')
  return h_count > n_hydrogen_cut_off

def residues_without_restraints(model, ccd_message_out=None,
      hydrogens_kept=True, mon_lib_srv=None):
  """
  The residues of the model that have no restraints, by the lookup of
  placement (reduce_hydrogen.mon_lib_query()): the library with the
  restraint objects of the model, then the CCD; nothing for UNL. So a
  residue is reported here exactly when placement stops for it or, with
  ignore_missing_restraints, leaves it without H. Without RDKit there is no
  CCD reader, and the library alone answers.
  probe2 leaves out the contacts of atoms up to three bonds apart (four with
  H). When it has no bonds for a residue, the bonded atoms of the residue
  can come out as clashes. So the clashes inside the residues that placement
  treats as without restraints, UNL among them, are left out. The number
  reported is what clashscore2 left out after probe2's own exclusions.

  The kinemage has another rule for the same reason
  (mmtbx.kinemage.validation._drop_unbonded_for_probe()), by the bonds of
  the model processed for probe2 and not by this lookup: an atom group of
  more than one atom is dropped there when any heavy atom has no bond, and
  H or D without a bonded parent are removed; one unbonded heavy atom alone
  can stay. They differ for a residue the library knows but with an atom it
  does not (scored here, dropped there) and for UNL with restraint objects
  (its inner clashes left out here, scored there).

  Restraint objects reach this through the data manager of a Python caller
  (DataManager.add_restraint()).

  UNL: the clashes inside one UNL residue are left out also when restraint
  objects for UNL are given, because different unidentified ligands can
  share that name. Its clashes with other residues and with symmetry mates
  stay. To use the restraints of a ligand, give it its component id in the
  model and in the CIF.

  The lookup is per atom group, once per residue name and atom names (the
  names can choose the entry: A with O2' is RNA, without it DNA). A residue
  is the atom groups of one residue name in one residue group: its
  alternate conformations are one residue, and two residue groups with the
  same labels are two. It is without restraints only if the lookup finds
  none of its atom groups.

  A limit: two residue groups that have the same labels and also share an
  atom name (possible with different segids) cannot be told apart by the
  labels of a clash. Both are in the result, and the clashes of the shared
  atoms are all kept, as before this filter.

  Parameters
  ----------
  model : mmtbx.model.manager
    The model as it was given, before H are placed: placement can join two
    residue groups that have the same labels, and it adds no atom to a
    residue without restraints. The restraint objects it has now are used.
    It is not changed, and its own monomer library server is not used: a
    server keeps what it was given, so it could know a component of an
    earlier call or of another model.
  ccd_message_out : file-like, optional
    Stream for the message of the CCD reader about an entry it cannot read:
    it comes once per entry, so from here and not again from placement.
    None: stdout.
  hydrogens_kept : bool
    Whether the H and D of the model stay (hydrogens_are_kept()). False:
    the atom groups of one residue name in a residue group that are H or D
    alone are passed over, without a lookup: placement removes them.
  mon_lib_srv : mmtbx.monomer_library.server.server, optional
    The library server of the lookup; it gets the restraint objects of the
    model. None: a new one, which lives for this call. clashscore2 makes
    one per call and gives it afterwards to the model it builds for probe2.

  Returns
  -------
  dict
    id of a MODEL that has such residues : _unrestrained_residues
  """
  from mmtbx.hydrogens import reduce_hydrogen
  if mon_lib_srv is None:
    mon_lib_srv = mmtbx.monomer_library.server.server()
  reduce_hydrogen.load_restraint_objects_into_server(model, mon_lib_srv)
  with_ccd = importlib.util.find_spec('rdkit') is not None
  answers = {} # (residue name, atom names) : the lookup finds it
  def known(ag):
    names = ag.atoms().extract_name()
    key = (ag.resname, tuple(names))
    if key not in answers:
      if with_ccd:
        answers[key] = reduce_hydrogen.mon_lib_query(residue=ag,
          mon_lib_srv=mon_lib_srv, raise_sorry=False,
          ccd_message_out=ccd_message_out)[0] is not None
      else:
        answers[key] = ag.resname != 'UNL' and \
          mon_lib_srv.get_comp_comp_id_and_atom_name_interpretation(
            residue_name=ag.resname, atom_names=names)[0] is not None
    return answers[key]
  result = {}
  for m in model.get_hierarchy().models():
    found = _unrestrained_residues()
    residues = [] # (label, index or -1, atom groups) of every residue
    for chain in m.chains():
      for rg in chain.residue_groups():
        by_name = collections.OrderedDict()
        for ag in rg.atom_groups():
          if ag.resname not in by_name: by_name[ag.resname] = []
          by_name[ag.resname].append(ag)
        for resname, groups in by_name.items():
          if not hydrogens_kept and all([atom.element_is_hydrogen()
              for ag in groups for atom in ag.atoms()]):
            continue
          label = (chain.id, rg.resseq_as_int(), rg.icode.strip(),
            resname.strip().upper())
          index = -1
          if not any([known(ag) for ag in groups]):
            index = found.add(label, dict(chain_id=chain.id.strip(),
              resseq=str(rg.resseq_as_int()), icode=rg.icode.strip(),
              resname=resname.strip()))
          residues.append((label, index, groups))
    if not found.residues: continue
    labels = set(found.labels)
    for label, index, groups in residues:
      if label not in labels: continue
      for ag in groups:
        for name in ag.atoms().extract_name():
          found.add_atom(label, name, ag.altloc, index)
    result[m.id] = found
  return result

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

def left_out_note(left_out, prefix="", uppercase=False, width=80):
  """
  The note that follows a clashscore in a text, on lines of its own: what
  clashscore2 left out of the score.

  No bonds are known inside a residue without restraints, so its bonded
  atoms come out as overlaps: the note says that the contacts inside it
  are not scored, and gives no number of them. It counts and names the
  residues that had at least one overlap left out.

  Parameters
  ----------
  left_out : dict or None
    clashscore2.left_out_of_score(): residues, the residues without
    restraints of the MODEL the score is of (with num_clashes_left_out,
    the overlaps inside the residue that were left out);
    unknown_element, its atoms of unknown element, not scored (the key is
    there only when there are such atoms); hydrogens, its H and D without
    a bonded heavy atom, not scored.
  prefix : str
    Starts every line.
  uppercase : bool
    The sentences in upper case. The names of the residues keep their case:
    chain B is not chain b.
  width : int
    No line is longer (a PDB record: 80), the prefix counted. No word and
    no name of a residue is broken: one that is longer than the room the
    prefix leaves is a line of its own, and that line is longer.

  Returns
  -------
  list of str
    The lines; [] when nothing was left out.
  """
  import textwrap
  if not left_out: return []
  def cased(text):
    return text.upper() if uppercase else text
  room = max(width - len(prefix), 1)
  def wrapped(text):
    return textwrap.wrap(cased(text), room, break_long_words=False,
      break_on_hyphens=False)
  lines = []
  residues = [r for r in left_out.get("residues") or []
    if r["num_clashes_left_out"]]
  if residues:
    lines += wrapped("1 residue without restraints, contacts inside it not "
      "scored:" if len(residues) == 1 else "%d residues without restraints, "
      "contacts inside them not scored:" % len(residues))
    names = _at_most_20([_residue_name(r) for r in residues])
    if len(names) > 20: names[-1] = cased(names[-1])
    line = ""
    for i, name in enumerate(names):
      if i + 1 < len(names): name += ","
      if line and len(line) + 1 + len(name) > room:
        lines.append(line)
        line = ""
      line += (" " if line else "") + name
    lines.append(line)
  n = len(left_out.get("unknown_element") or [])
  if n:
    lines += wrapped("%d %s of unknown element not scored" % (
      n, "atom" if n == 1 else "atoms"))
  n = len(left_out.get("hydrogens") or [])
  if n:
    lines += wrapped("%d H or D %s not scored (no bonded heavy atom)" % (
      n, "atom" if n == 1 else "atoms"))
  return [prefix + line for line in lines]

class hydrogen_placement_error(Sorry):
  """reduce2 could not place the H: the one failure for which the model
  statistics report no clashscore. From clashscore2_of_model() only;
  check_and_add_hydrogen() raises the Sorry of placement itself."""
  __orig_module__ = __module__ # its own: reset_module() names this module
  __module__ = Exception.__module__

def _restraint_objects_with_files(model):
  """The restraint objects of a model and those of the restraint files that
  its monomer parameters name, as one list; the lists of the model are not
  changed.

  The precedence is that of mmtbx.utils (_process_monomer_cif_files()): one
  entry per canonical path, the files before the objects, the last one
  given wins. So an object stands for a file of the same path, and that file
  is not opened.

  Returns
  -------
  list of (str, iotbx.cif.model.cif) or None
    The model's own list (or None) when it names no file.

  Raises
  ------
  Sorry
    A file cannot be read; the message names it.
  """
  objects = model.get_restraint_objects()
  params = model.get_monomer_parameters()
  if params is None or not params.file_name: return objects
  by_path = collections.OrderedDict()
  for file_name, cif_object in ([(f, None) for f in params.file_name] +
                                list(objects or [])):
    key = libtbx.path.canonical_path(file_name=file_name)
    by_path.pop(key, None)
    by_path[key] = (file_name, cif_object)
  result = []
  for file_name, cif_object in by_path.values():
    if cif_object is None:
      try:
        cif_object = mmtbx.monomer_library.server.read_cif(
          file_name=file_name)
      except KeyboardInterrupt: raise
      except Exception as e:
        raise Sorry("Error reading CIF file:\n  %s\n  (%s)" % (file_name, e))
    result.append((file_name, cif_object))
  return result

def _at_most_20(names):
  """the names a text gives: 20, and how many more there are"""
  if len(names) > 20:
    return names[:20] + ["and %d more" % (len(names) - 20)]
  return names

def _residue_name(r):
  # a blank chain id is left out: FCO 499
  return " ".join(([r["resname"], r["chain_id"]] if r["chain_id"]
    else [r["resname"]]) + [r["resseq"] + r["icode"]])

def _hydrogen_name(h):
  return _residue_name(h) + " " + h["name"] + (
    " altloc " + h["altloc"] if h["altloc"] else "")

def bonded_atoms(model, hd):
  """
  The bonds of a model with restraints, per atom, from the simple and the
  symmetry bond proxies of the geometry at its coordinates.

  Parameters
  ----------
  model : mmtbx.model.manager
    With a restraints manager.
  hd : flex.bool
    The atoms that count as H or D.

  Returns
  -------
  (flex.bool, flex.bool)
    The atom has a bond; the atom has a bond to an atom that is not H or D.
  """
  from scitbx.array_family import flex
  simple, asu = model.get_restraints_manager().geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  bonded = flex.bool(hd.size(), False)
  to_heavy = flex.bool(hd.size(), False)
  pairs = [proxy.i_seqs for proxy in simple]
  pairs.extend([(proxy.i_seq, proxy.j_seq) for proxy in asu])
  for i, j in pairs:
    bonded[i] = True
    bonded[j] = True
    if not hd[j]: to_heavy[i] = True
    if not hd[i]: to_heavy[j] = True
  return bonded, to_heavy

# A bond that the caller added as an edit is carried to the copy that is
# scored when its atoms are no farther apart, and its ideal length is no
# longer, than the sum of their covalent radii and this, in A: an edit can
# hold a hydrogen bond.
BOND_TOLERANCE = 0.5
# Margin for the roundoff of a distance computed from coordinates, in A,
# so that a distance equal to the limit is within it wherever the model
# lies: one double step is about 2.e-12 A at 9999.999 A.
DISTANCE_ROUNDOFF = 1.e-9
# Kept with the bonds of the restraints and no covalent bond: never carried.
_NOT_COVALENT = ("hydrogen bonds", "reference hydrogen bonds",
  "solvent network", "water coordination")
# What the caller gave, not the automatic linking: the bonds of the monomer
# library and of a modification, a bond added in place; the geometry edits;
# a link from a restraint file.
_COVALENT_GEOMETRY, _EDITS, _CIF_LINK = ("covalent geometry", "edits",
  "User supplied cif_link")

def _covalent_radius(atom):
  """of cctbx.eltbx.covalent_radii, the table that reduce2 reads; None for
  an atom whose element is not in it. The symbol is matched as a whole:
  the table would read Cf as carbon otherwise"""
  from cctbx.eltbx import covalent_radii
  try:
    return covalent_radii.table(atom.element.strip().title(), True).radius()
  except (RuntimeError, ValueError):
    return None

def _bonds_by_labels(model):
  """
  The bonds of the restraints of a model, for a copy of its atoms that is
  interpreted again (clashscore2_of_model()): a bond that the caller added
  to the restraints, a link or a modification that the caller applied are
  not made again there.

  Not every restraint that is kept with the bonds is given. The origin of
  the proxy decides:
  - hydrogen bonds, reference hydrogen bonds, the solvent network and the
    water coordination of ordered solvent are no covalent bonds: never.
  - A geometry edit and a proxy of the default origin (the bonds of the
    monomer library and of a modification, and a bond added in place
    without an origin) can hold a covalent bond or a hydrogen bond: given
    with its ideal length, to go by distance (_add_bonds()). The length
    is tested there, on the copy: an atom that the interpretation left
    without element has its element only on the copy.
  - At an atom that the interpretation of the model left without element
    (_without_element()), a link that its automatic linking made is a
    guess from the distance alone (H1 of a ligand written without its
    element is linked to an N 2.0 A away): not given. The copy, where the
    atom has its element, is linked afresh. What the caller gave for such
    an atom (the two origins above, a link from a restraint file) goes as
    for any atom.
  - Every other bond is given: a link from a restraint file, and the
    links of the automatic linking.

  A bond is two atoms of one MODEL, each by its labels with altloc and
  segid (_atom_key_with_segid()), never by its index. A bond of an atom
  whose labels are those of another atom of its MODEL is not given, and
  none to a symmetry mate (the bond proxies with a symmetry operator): the
  mates are not scored there, and the two atoms in the model are not
  bonded.

  Returns
  -------
  dict or None
    id of a MODEL : dict of (key, key), the two keys sorted : None, or
    for a bond that goes by distance the ideal length of the proxy. A
    pair with two proxies: None if one of them does not go by distance,
    else the shorter ideal length (the bond is carried if one of the two
    would be). None for a model without restraints.
  """
  manager = model.get_restraints_manager()
  if manager is None: return None
  from cctbx.geometry_restraints.linking_class import linking_class
  origins = linking_class()
  not_covalent = [origins.get_origin_id(o) for o in _NOT_COVALENT]
  by_distance = [origins.get_origin_id(o) for o in
    (_COVALENT_GEOMETRY, _EDITS)]
  given = by_distance + [origins.get_origin_id(_CIF_LINK)]
  no_element = _without_element(model)
  simple, asu = manager.geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  keys, ids = [], []
  for m in model.get_hierarchy().models():
    for atom in m.atoms():
      keys.append(_atom_key_with_segid(atom))
      ids.append(m.id)
  n = collections.Counter(zip(ids, keys))
  result = {}
  for proxy in simple:
    i, j = proxy.i_seqs
    if ids[i] != ids[j]: continue
    if n[(ids[i], keys[i])] != 1 or n[(ids[j], keys[j])] != 1: continue
    origin = proxy.origin_id
    if origin in not_covalent: continue
    if no_element is not None and (no_element[i] or no_element[j]) and \
        origin not in given: continue
    of_model = result.setdefault(ids[i], {})
    pair = tuple(sorted((keys[i], keys[j])))
    ideal = proxy.distance_ideal if origin in by_distance else None
    if pair in of_model and ideal is not None:
      # two proxies: carried if one of them would be
      first = of_model[pair]
      ideal = None if first is None else min(first, ideal)
    of_model[pair] = ideal
  return result

def _add_bonds(manager, wanted, on_copy=False):
  """
  Adds to the restraints of a processed model of one MODEL the bonds of
  wanted that it does not have (_bonds_by_labels()), so that probe2, which
  reads the bond proxies, has them. A bond is added when each of its two
  atoms is there once by its labels; its ideal length is the distance of
  the two atoms: only the bond counts here. A bond that goes by distance
  (an edit of the caller, which can hold a hydrogen bond) is added only
  when its two atoms are no farther apart than the sum of their covalent
  radii and BOND_TOLERANCE, and the ideal length that the caller gave it
  is no longer than that either: a restraint of 2.9 A on two atoms that
  are too close is no bond. An ideal length that is not positive tests
  nothing; the distance alone decides then. Not at an atom without a
  radius. The limit is that of the radii as the table prints them: a
  length that equals it is within it, the distance up to its roundoff
  (DISTANCE_ROUNDOFF). Metals have no rule of their own: Fe and S at
  2.30 A are within their limit (2.87 A), at 2.90 A they are not; an
  ideal length from the monomer library can be above it (N and Pd:
  2.75 A against 2.60 A), and then the edit is not carried. A bond that
  is not added is not named anywhere and gives no exclusion of its own:
  the model may make the bond itself, and the usual filters and reports
  apply to the clashes at it.

  Parameters
  ----------
  manager : mmtbx.model.manager
    With a restraints manager.
  wanted : dict of (key, key) : None or float
    Of one MODEL, as _bonds_by_labels() gives them.
  on_copy : bool
    The manager is shared (the interpretation of an ensemble): a bond is
    added to a deep copy of it, which is not interpreted again.

  Returns
  -------
  mmtbx.model.manager
    With the bonds: the manager, changed in place, or with on_copy its
    copy. The manager itself when there is no bond to add.
  """
  if not wanted: return manager
  from cctbx import geometry_restraints
  atoms = manager.get_hierarchy().atoms()
  position = {}
  for i, atom in enumerate(atoms):
    key = _atom_key_with_segid(atom)
    position[key] = None if key in position else i
  geometry = manager.get_restraints_manager().geometry
  sites_cart = manager.get_sites_cart()
  simple, asu = geometry.get_all_bond_proxies(sites_cart=sites_cart)
  have = set([frozenset(proxy.i_seqs) for proxy in simple])
  have.update([frozenset((proxy.i_seq, proxy.j_seq)) for proxy in asu])
  proxies, longest = [], 0
  for pair in sorted(wanted):
    i, j = position.get(pair[0]), position.get(pair[1])
    if i is None or j is None or frozenset((i, j)) in have: continue
    distance = atoms[i].distance(atoms[j])
    ideal = wanted[pair]
    if ideal is not None:
      radii = _covalent_radius(atoms[i]), _covalent_radius(atoms[j])
      if None in radii: continue
      # The table keeps its radii, which have two decimals, in single
      # precision: C and S sum to 2.3099999 with the tolerance. To three
      # decimals the limit is that of the radii as printed, so a length
      # that equals it is within it.
      limit = round(sum(radii) + BOND_TOLERANCE, 3)
      if distance > limit + DISTANCE_ROUNDOFF or ideal > limit: continue
    longest = max(longest, distance)
    proxies.append(geometry_restraints.bond_simple_proxy(
      i_seqs=(min(i, j), max(i, j)), distance_ideal=distance, weight=1.0))
  if proxies:
    if on_copy:
      manager = manager.deep_copy()
      geometry = manager.get_restraints_manager().geometry
    geometry.add_new_bond_restraints_in_place(proxies=proxies,
      sites_cart=sites_cart,
      max_distance_between_connecting_atoms=max(5, longest))
  return manager

def _unbonded_hydrogens(model):
  """
  The H and D of a model processed for probe2 that have no bond to a heavy
  atom: probe2 stops on an H without a neighbour.

  Returns
  -------
  flex.bool or None
    None when there is none.
  """
  from scitbx.array_family import flex
  hd = flex.bool([atom.element_is_hydrogen()
    for atom in model.get_hierarchy().atoms()])
  if hd.count(True) == 0: return None
  unbonded = hd & ~bonded_atoms(model, hd=hd)[1]
  if unbonded.count(True) == 0: return None
  return unbonded

def _atom_record(atom):
  ag = atom.parent()
  rg = ag.parent()
  return dict(chain_id=rg.parent().id.strip(),
    resseq=str(rg.resseq_as_int()), icode=rg.icode.strip(),
    resname=ag.resname.strip(), altloc=ag.altloc.strip(),
    name=atom.name.strip())

def _without_element(model, elements=None):
  """
  The atoms that the interpretation of the model left without element: no
  element in the hierarchy and the scattering type "?" in the X-ray
  structure that the model has. An element X, a blank element and a symbol
  that is no element all end there, and are not told apart any more. A
  model without an X-ray structure has none: the structure is not built
  for the question (it cannot be with an X), and one that is built from
  the hierarchy has a guess from the atom name or stops, never "?".

  Parameters
  ----------
  elements : flex.std_string, optional
    The elements of the atoms of the model, when the caller has them.

  Returns
  -------
  flex.bool or None
    None when there is none.
  """
  from scitbx.array_family import flex
  if elements is None:
    elements = model.get_hierarchy().atoms().extract_element()
    if not [e for e in set(elements) if not e.strip()]: return None
  if model.scattering_dictionary() is None: return None
  types = model.get_xray_structure().scatterers().extract_scattering_types()
  if types.size() != elements.size(): return None
  blank = flex.bool([not e.strip() and t == "?"
    for e, t in zip(elements, types)])
  if blank.count(True) == 0: return None
  return blank

def _name_gives_no_element(atom):
  """
  For an atom that the interpretation left without element
  (_without_element()): whether it is of unknown element. Its name is read
  as a model as read has it read (determine_chemical_element_simple(), the
  guess of set_chemical_element_simple_if_necessary()), so C1 of a ligand
  that was written without the element columns, or with X, is carbon. Two
  names decide otherwise: an atom of the residue UNX, which the PDB
  defines as an unknown atom or ion, and an atom named UNK in any
  residue, whose name would read as uranium, are always of unknown
  element.
  """
  return (atom.parent().resname.strip() == "UNX"
    or atom.name.strip() == "UNK"
    or atom.determine_chemical_element_simple() is None)

def _of_unknown_element(hierarchy, model):
  """
  The atoms that are not scored, because the interpretation that probe2
  needs stops on them: those of element X (an UNX atom of the PDB) and
  the atoms that the interpretation of the model left without element
  (_without_element()) and whose name reads as no element, or that are in
  UNX or named UNK (_name_gives_no_element()). The other atoms that the
  interpretation left without element are to get the element their name
  reads as, on a copy. The hierarchy is that of the model, or a copy with
  the same atoms in the same order. Every other atom without element is
  left to the usual guess from its name. The elements are read once.

  Returns
  -------
  (flex.bool or None, flex.bool or None)
    The atoms of unknown element; the atoms to give the element of their
    name. None when there is none.
  """
  from scitbx.array_family import flex
  elements = hierarchy.atoms().extract_element()
  distinct = set(elements)
  explicit = [e for e in distinct if e.strip().upper() == "X"]
  blank = [e for e in distinct if not e.strip()]
  if not explicit and not blank: return None, None
  unknown, named = None, None
  if explicit: unknown = flex.bool([e in explicit for e in elements])
  blank = _without_element(model, elements=elements) if blank else None
  if blank is not None:
    atoms = model.get_hierarchy().atoms()
    unresolved = flex.bool(blank.size(), False)
    for i in blank.iselection():
      unresolved[i] = _name_gives_no_element(atoms[i])
    if unresolved.count(True) != blank.count(True):
      named = blank & ~unresolved
    if unresolved.count(True) != 0:
      unknown = unresolved if unknown is None else unknown | unresolved
  return unknown, named

def _without_element_in(hierarchy, model):
  """
  The atoms of a hierarchy given beside an interpreted model that are the
  atoms the interpretation of the model left without element
  (_without_element()): same MODEL and labels, with altloc and segid, once
  in the model and once in the hierarchy, and no element in the hierarchy.
  A blank element in the hierarchy alone is no sign. A model with no such
  atom pays the look at its elements.

  Returns
  -------
  list of int
    Positions in hierarchy.atoms().
  """
  unresolved = _without_element(model)
  if unresolved is None: return []
  def keys(root):
    return [(m.id, _atom_key_with_segid(atom))
      for m in root.models() for atom in m.atoms()]
  of_model = keys(model.get_hierarchy())
  given = keys(hierarchy)
  wanted = set([of_model[i] for i in unresolved.iselection()])
  n_model = collections.Counter([k for k in of_model if k in wanted])
  n_given = collections.Counter([k for k in given if k in wanted])
  elements = hierarchy.atoms().extract_element()
  return [i for i, k in enumerate(given) if k in wanted
    and n_model[k] == 1 and n_given[k] == 1 and not elements[i].strip()]

def clashscore2_of_model(model, pdb_hierarchy=None, fast=False,
    condensed_probe=False, probe_unformatted=False):
  """Clashscore of a model, with reduce2 and probe2: clashscore2 for a
  caller that has a model and no data manager (the model statistics).

  The model is not changed: a copy of the atoms is scored, with the
  restraint objects of the model and those of the restraint files that its
  monomer parameters name (_restraint_objects_with_files()). The copy is
  interpreted again, with the parameters of probe2, so the model need not
  be processed, and it need not have a unit cell. Of the restraints of a
  model that has them the bonds are used (_bonds_by_labels()): a bond that
  the copy does not get from its own interpretation (one the caller added
  to the restraints, a link or a modification the caller applied) is added
  to the restraints that probe2 reads, so the atoms around it, H included,
  are treated as around any bond. Not every bond is: a bond of the
  origins hydrogen bonds, reference hydrogen bonds, solvent network and
  water coordination never; an edit of the caller and a bond of the
  default origin only when the two atoms are no farther apart, and its
  ideal length is no longer, than the sum of their covalent radii and
  BOND_TOLERANCE (0.5 A); a link that the caller's automatic linking
  guessed at an atom while it had no element never. Such a bond is not
  named and gives no exclusion of its own: the copy may make the bond
  itself, and the usual filters and reports apply (the filter within a
  residue without restraints; fast gives a score without a list).
  Only bonds between two atoms of one MODEL that are there once by their
  labels are looked at. The H are still those that reduce2 places
  without such a bond. A bond to a symmetry mate is not taken over.
  Two limits, both for an H or D of a residue without restraints that
  the scored copy keeps and whose bond to a heavy atom it accepts (an
  edit of the caller within the limit). Such an H whose element was read
  from its name is an H of the model: when it is the only one, no H are
  placed on the rest of the model. Such a D, written as D or read from
  its name, has no energy type, and probe2 has no radius for it: the run
  stops ("Invalid radius for atom look-up"). A D that the caller's
  selection takes out, or that is left out as without a bonded atom,
  does not stop the run.
  H are placed on the copy when it has none, and kept otherwise; X-H
  lengths and radii are nuclear if the scattering table of the model is
  the neutron one (a model without an X-ray structure has no table: not
  nuclear). A residue without restraints gets no H and does not stop the
  run (clashscore2, ignore_missing_restraints), but for the D above; it
  is listed in residues_without_restraints of the result. An H or D
  without a bonded heavy atom is not scored and is listed in
  hydrogens_left_out of the result, as for every caller of clashscore2;
  when it was the last one, H are placed. An atom of unknown element is
  not scored either, and is listed in unknown_element_left_out. In a model
  as read that is an atom whose element is still X; a blank element is
  guessed from the atom name and a symbol that is no element stops the
  run, as before. After interpretation an X, a blank and a symbol that is
  no element are all blank with scattering type "?" and cannot be told
  apart: the atom name decides then, as for a blank, and the atom is of
  unknown element only when the name reads as none, except in the residue
  UNX and for the name UNK, which are always of unknown element (UNK
  would read as uranium).
  Rebuilding the X-ray structure from the hierarchy
  (reset_after_changing_hierarchy()) replaces the unknown scattering type
  by the guess from the atom name; the element as read is then gone:
  UNX UNK stops the run.
  Clashes with symmetry mates are not counted, and placement does not see
  the mates.

  Parameters
  ----------
  model : mmtbx.model.manager
  pdb_hierarchy : iotbx.pdb.hierarchy.root, optional
    The atoms to score in place of those of the model (the model with the H
    that its statistics leave out). An atom that the interpretation of
    the model left without element is found in it by MODEL and labels
    with altloc and segid, when the match is not ambiguous; a blank
    element in this hierarchy alone is left to the interpretation of the
    copy.
  fast, condensed_probe : bool
    As in clashscore2. fast gives the score without the list.
  probe_unformatted : bool
    Also keep probe2's raw output for all contacts of the scored model, as
    result.probe_clashscore_manager.probe_unformatted: the text of the Probe
    file that Coot reads. It takes a second run of probe2. Not with fast.
    With several MODELs it is that of the MODEL the score and the list are
    of.

  Returns
  -------
  clashscore2

  Raises
  ------
  hydrogen_placement_error
    A Sorry: reduce2 cannot place the H.
  Sorry
    A restraint file cannot be read; an error of probe2; all atoms of a
    MODEL are H or D, or atoms of unknown element, that would be left out.
  """
  from iotbx.data_manager import DataManager
  # The X-ray structure is not built for the question: it cannot be with
  # an atom of element X.
  nuclear = model.scattering_dictionary() is not None and model.is_neutron()
  # The copy is a model as read: an atom that the interpretation of the
  # model left without element gets the element its name reads as, or X.
  if pdb_hierarchy is None:
    copy_of_hierarchy = model.get_hierarchy().deep_copy()
    blank = _without_element(model)
    if blank is None: blank = []
    else: blank = blank.iselection()
  else:
    copy_of_hierarchy = pdb_hierarchy.deep_copy()
    blank = _without_element_in(copy_of_hierarchy, model)
  atoms = copy_of_hierarchy.atoms()
  for i in blank:
    if _name_gives_no_element(atoms[i]): atoms[i].element = " X"
    else: atoms[i].set_chemical_element_simple_if_necessary()
  copy_of_model = mmtbx.model.manager(
    model_input        = None,
    pdb_hierarchy      = copy_of_hierarchy,
    crystal_symmetry   = model.crystal_symmetry(),
    restraint_objects  = _restraint_objects_with_files(model),
    stop_for_unknowns  = False,
    log                = null_out())
  data_manager = DataManager(['model'])
  data_manager.add_model('model', copy_of_model)
  try:
    result = clashscore2(
      probe_parameters          = None,
      data_manager              = data_manager,
      fast                      = fast,
      condensed_probe           = condensed_probe,
      keep_hydrogens            = True,
      nuclear                   = nuclear,
      ignore_missing_restraints = True,
      save_probe_unformatted    = probe_unformatted,
      bonds                     = _bonds_by_labels(model),
      out                       = null_out(),
      ccd_message_out           = null_out(),
      model_log                 = null_out())
  except Sorry as e:
    if getattr(e, "from_hydrogen_placement", False):
      raise hydrogen_placement_error(str(e)) from None
    raise
  return result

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
    "residues_without_restraints",
    "hydrogens_left_out",
    "unknown_element_left_out",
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
      ccd_message_out=None, # the CCD reader's message in placement
      save_probe_unformatted=False, # probe2's raw output, for Coot
      model_log=None, # log of the models that are interpreted here
      bonds=None): # bonds of a caller's restraints, by labels
    """
    Clashscore of the model in data_manager, calculated with mmtbx.probe2.

    Parameters
    ----------
    ignore_missing_restraints : bool
      False: when H are placed, a residue without restraints stops the run
      (Sorry). True: it goes on, and the residue gets no H.
      Either way, when a model with such a residue is scored (also with its
      own H kept): when probe2 has no bonds for a residue, its bonded atoms
      can come out as clashes, so the clashes between two atoms of a residue
      that placement treats as without restraints (UNL among them) are left
      out of the list and of every score, after probe2's own exclusions.
      residues_without_restraints has, per MODEL that has such
      residues, a list of dict(chain_id, resseq, icode, resname,
      num_clashes_left_out); the summary and the JSON (num_clashes_left_out,
      residues_without_restraints) say so. This is so with H added and with
      the H of the input kept, with the option on or off: with H kept the
      run never stopped, and listed the bonded atoms as clashes.
      A residue is a residue name in a residue group
      (residues_without_restraints()): its alternate conformations are one
      residue, two residue groups of the input with the same labels are two
      (also when placement joins them), and a clash whose atoms cannot be
      told to be in one residue group is kept. The
      clashes of such a residue with other residues, also with another such
      residue or with a symmetry mate, are listed and counted; they are
      incomplete, because it has no H. An unknown residue of one atom is
      reported too, with nothing left out.
      The dots of save_probe_output are probe2's own output: they include
      those inside such a residue, so Coot can show dots of contacts that
      are not in the list.
      An H or D that has no bond to a heavy atom in the model as probe2
      gets it (processed with probe2's parameters; the simple and the
      symmetry bond proxies) is not scored, in any residue: probe2 stops on
      an H without a neighbour. It is taken out of the model that goes to
      probe2, so it is in no clash and is not counted as an atom, and out
      of hydrogenated_model, processed_model and processed_master; the
      model that was given keeps it. hydrogens_left_out has, per MODEL that
      has such H, a list of dict(chain_id, resseq, icode, resname, altloc,
      name), in the order of the model; the summary and the JSON
      (hydrogens_left_out) name them. A residue of which no atom stays is
      not in residues_without_restraints. A MODEL of which no atom would
      stay stops the run (Sorry). When the H of the input were kept and the
      last H or D of the input (of all its MODELs) is left out, the input
      without them is scored as a model without H is: H are placed, once,
      as for keep_hydrogens with a model that has none. Nothing is left out of a MODEL that
      cannot be processed here, or in which the labels and segid of such
      an H are also those of an H that has its bond: probe2 reports what
      it finds.
      An atom of unknown element is not scored: the interpretation that
      probe2 needs stops on an element it does not know. It is taken out
      before H are placed, so placement does not see it, and it is in none
      of the models that are kept; the model that was given keeps it.
      In a model as read that is an atom of element X (an UNX atom of the
      PDB); a blank element is guessed from the atom name and a symbol
      that is no element stops the run, as before. In an interpreted
      model an atom that the interpretation left without element
      (scattering type "?", with restraints or without, also in a
      selection) is guessed from the atom name in the same way: it is of
      unknown element when the name reads as none. There an X, a blank
      and a symbol that is no element cannot be told apart, so C1 of a
      ligand written with X is then carbon. An atom of the residue UNX
      and an atom named UNK in that state are always of unknown element:
      the PDB defines UNX as an unknown atom or ion, and the name UNK
      would read as uranium. These are the two names that decide.
      hydrogenated_model has the element that was read from a name in its
      atoms and in its scatterers. The scattering factors of a type that
      is new to the model, the cached scattering dictionaries and the
      selection cache of that model are not brought up to date: the score
      does not use them. Rebuilding the X-ray structure from the
      hierarchy (reset_after_changing_hierarchy())
      replaces the unknown scattering type by the guess from the atom
      name; the element as read is then gone: UNX UNK stops the run.
      unknown_element_left_out has, per MODEL that has such atoms, a list
      of dict as in hydrogens_left_out; the summary and the JSON
      (unknown_element_left_out) name them. An H that had its only heavy
      neighbour in such an atom is left out as above. A MODEL that is only
      such atoms stops the run (Sorry).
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
      A model that carries a shift (shift_cart: a program cut it into a box
      in memory) is counted at its place in the crystal, on a copy; the
      model that was given is not changed. The clashes, operators and
      scores are those of the model without the shift. The clash points
      (xyz) and hydrogenated_model are in the frame of the model that was
      given, as are the dots of save_probe_output; processed_model and
      processed_master are in the frame of the crystal, with its cell.
      The crystal is the original cell of the model
      (unit_cell_crystal_symmetry), never the box: a boxed model without
      an original cell, or with the CRYST1 1 1 1 placeholder, has no mates,
      and the hydrogenated_model of it has the placeholder as its original
      cell.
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
    model_log : file-like, optional
      Where the interpretation of the model writes (for chains with the
      same atoms: "Restraints were copied for chains"). None: stdout.
    bonds : dict, optional
      Bonds that the restraints of a caller's model have, as
      _bonds_by_labels() gives them: id of a MODEL : dict of two atom keys
      (labels with altloc and segid) : None, or the ideal length of a
      bond that goes by distance (_add_bonds()). Those that the
      interpretation here does not make (a bond the caller added, a link
      or a modification the caller applied) are added to the restraints
      that probe2 reads,
      for the MODEL they are of, so the atoms around them, H included,
      are treated as around any bond; nothing is taken out of the list of
      clashes afterwards. Only where the MODEL is processed here, and
      before the H without a bonded heavy atom are looked for. H are
      placed without these bonds. The models that are kept
      (keep_processed_model) can have them.
    ccd_message_out : file-like, optional
      Stream for the message of the CCD reader about an entry it cannot
      read. None: stdout when H are placed, stderr when the H or D of the
      input are kept.
    save_probe_unformatted : bool
      Keep probe2's raw output (output.format=raw, all contacts, not
      condensed) of the model that was scored, as
      probe_clashscore_manager.probe_unformatted: the text of the Probe file
      that Coot reads (old probe's -u). A second run of probe2, like
      save_probe_output; not with fast. As there, the dots inside a residue
      without restraints are in it. With several MODELs it is that of the
      MODEL that results, the score and as_coot_data() are of (the first),
      also with save_probe_output, whose JSON stays that of the last MODEL.
      With count_symmetry_clashes the text has no mates and is in the frame
      of the crystal.

    Raises
    ------
    Sorry
      With count_symmetry_clashes: for a MODEL that has no restraints after
      it is processed, and with fast, condensed_probe or
      probe_clashscore_manager.use_contact_records = False.
      All atoms of a MODEL are H or D without a bonded heavy atom, or
      are of unknown element.
    """
    arguments = dict(locals()) # for _scored_with_hydrogens_placed()
    del arguments["self"]
    validation.__init__(self)
    self.residues_without_restraints = {}
    # id of a MODEL : the H and D without a bonded heavy atom, not scored
    self.hydrogens_left_out = {}
    # id of a MODEL : the atoms of unknown element (X), not scored
    self.unknown_element_left_out = {}
    self.b_factor_cutoff = b_factor_cutoff
    self.fast = fast
    self.condensed_probe = condensed_probe
    self.clashscore = None
    self.clashscore_b_cutoff = None
    self.clash_dict = {}
    self.clash_dict_b_cutoff = {}
    self.list_dict = {}
    self.count_symmetry_clashes = count_symmetry_clashes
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
        print("\nUsing electron cloud x-H distances and vdW radii", file=out)
      else:
        print("\nUsing nuclear cloud x-H distances and vdW radii", file=out)
    import iotbx.pdb
    from scitbx.array_family import flex
    from mmtbx.validation import utils

    data_manager_model = data_manager.get_model()
    # Copies use the model's own symmetry as mmtbx.reduce2 takes it, read
    # before the box below. A box gives none: its cushion keeps images beyond
    # the copy distance.
    symmetry_for_copies = None
    box = None # of a shifted model that is counted in the crystal
    if count_symmetry_clashes:
      # Only the contact records tell a copy from its original.
      no_records = [name for name, value in (("fast", fast),
        ("condensed_probe", condensed_probe),
        ("probe_clashscore_manager.use_contact_records = False",
         not probe_clashscore_manager.use_contact_records)) if value]
      if no_records:
        raise Sorry("count_symmetry_clashes cannot be combined with %s." %
                    " or ".join(no_records))
      # probe2 takes copies only for a model without a shift: a shifted
      # model is counted at its place in the crystal, on a copy.
      data_manager_model, box = _shifted_back(data_manager_model,
        for_mates=True)
    # An atom of unknown element is not scored: out of the copy before H
    # are placed.
    scored = None # the atoms of the model as given that are scored; None: all
    unknown, named = _of_unknown_element(data_manager_model.get_hierarchy(),
      model=data_manager.get_model())
    if unknown is not None:
      first = 0
      for model in data_manager_model.get_hierarchy().models():
        atoms = model.atoms()
        records = [_atom_record(atom) for i, atom in enumerate(atoms)
          if unknown[first + i]]
        first += atoms.size()
        if len(records) == atoms.size():
          raise Sorry("All atoms of MODEL %s are of unknown element: "
            "nothing to score." % (model.id.strip() or "1"))
        if records: self.unknown_element_left_out[model.id] = records
      scored = ~unknown
      data_manager_model = data_manager_model.select(scored)
      if named is not None: named = named.select(scored)
    if named is not None:
      # the element that the name reads as, on a copy: the interpretations
      # that follow do not all guess it
      if unknown is None:
        data_manager_model = data_manager_model.select(
          flex.bool(named.size(), True))
      atoms = data_manager_model.get_hierarchy().atoms()
      xray_structure = data_manager_model.get_xray_structure()
      scatterers = xray_structure.scatterers()
      for i in named.iselection():
        atoms[i].set_chemical_element_simple_if_necessary()
        scatterers[i].scattering_type = atoms[i].element.strip().capitalize()
      # The scattering types again, without "?": the new ones from the
      # table that was active, whose record is kept.
      registry_params = xray_structure.scattering_type_registry_params
      xray_structure.discard_scattering_type_registry()
      xray_structure.scattering_type_registry()
      xray_structure.scattering_type_registry_params = registry_params
    if include_symmetric_copies or count_symmetry_clashes:
      from mmtbx.hydrogens import reduce_hydrogen
      symmetry_for_copies = reduce_hydrogen.get_output_crystal_symmetry(
        data_manager_model)
    # The cell of the mates that are counted. None: no mates.
    contact_cs = None
    if count_symmetry_clashes:
      contact_cs = reduce_hydrogen.contact_symmetry(symmetry_for_copies)
    # Fix up bogus unit cell when it occurs by checking crystal symmetry.
    cs = data_manager_model.crystal_symmetry()
    if box is None and not (cs and cs.unit_cell() and cs.space_group()):
      # on a copy: the box on the model of the caller is a P 1 crystal in
      # the next call
      data_manager_model = data_manager_model.deep_copy()
    data_manager_model.add_crystal_symmetry_if_necessary()

    # Before H are placed: placement can join residue groups that have the
    # same labels, and a residue without restraints gets no atom from it.
    # The reader's message: to the stream that was given; without one, where
    # it went before this lookup: stdout with placement, else stderr.
    kept = hydrogens_are_kept(data_manager_model, keep_hydrogens)
    # A library server of this call: that of the given model can know a
    # component of an earlier call or of another model.
    mon_lib_srv = mmtbx.monomer_library.server.server()
    no_restraints = residues_without_restraints(data_manager_model,
      ccd_message_out=sys.stderr if ccd_message_out is None and kept
        else ccd_message_out,
      hydrogens_kept=kept, mon_lib_srv=mon_lib_srv)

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
      log=out,
      ccd_message_out=ccd_message_out)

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
      log               = model_log)
    # the server of the lookup: it has these restraint objects already
    data_manager_model.set_mon_lib_srv(mon_lib_srv)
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
    probe_unformatted = None  # of the MODEL that results are of
    keep = None # the atoms of original_hierarchy that are scored; None: all
    n_hd = None # the H and D of original_hierarchy, counted when needed
    first_atom = 0 # of this MODEL in original_hierarchy
    for i_mod, model in enumerate(pdb_hierarchy.models()):

      # Construct a hierarchy for the current submodel
      r = iotbx.pdb.hierarchy.root()
      mdc = original_hierarchy.models()[i_mod].detached_copy()
      r.append_model(mdc)
      n_atoms_of_model = r.atoms_size()

      occ_max = flex.max(r.atoms().extract_occ())

      work_model_manager = None
      model_is_processed = False
      kept_as_master = False # this MODEL is self.processed_master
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
          log               = model_log)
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
          kept_as_master = True
          if n_models == 1:
            self.processed_model = work_model_manager
          if _hierarchy_contains_waters(work_model_manager.get_hierarchy()):
            # probe2 adds Phantom Hydrogens: the kept model stays pristine.
            work_model_manager = work_model_manager.deep_copy()
      elif processed_master is None:
        # Build a model manager for this submodel and try to process it into
        # the master whose restraints later models will reuse.
        master = mmtbx.model.manager(
          model_input       = None,
          pdb_hierarchy     = r,
          stop_for_unknowns = False,
          crystal_symmetry  = data_manager_model.crystal_symmetry(),
          restraint_objects = ro,
          log               = model_log)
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
              kept_as_master = True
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

      def of_this_model(hierarchy):
        return mmtbx.model.manager(
          model_input       = None,
          pdb_hierarchy     = hierarchy,
          stop_for_unknowns = False,
          crystal_symmetry  = data_manager_model.crystal_symmetry()
            if contact_cs is None else contact_cs,
          restraint_objects = ro,
          log               = model_log)
      def processed_here(manager):
        """whether the manager has restraints, made here as probe2 would"""
        try:
          manager.process(make_restraints=True,
            pdb_interpretation_params=probe2.getPdbInterpretationParams(
              nuclear), plain_pairs_radius=probe2.PLAIN_PAIRS_RADIUS)
        except Exception:
          return False
        return manager.get_restraints_manager() is not None

      if work_model_manager is None:
        # Fall back to a manager of this MODEL alone. With a master it is
        # processed here, as probe2 would, so that its bonds are known;
        # otherwise, or if that fails, probe2 processes it and reports.
        if processed_master is not None:
          work_model_manager = of_this_model(r.deep_copy())
          model_is_processed = processed_here(work_model_manager)
        if not model_is_processed:
          work_model_manager = of_this_model(r)

      # The bonds that only the restraints of the caller have: into the
      # restraints that probe2 reads. The master of an ensemble stays as
      # it is for the next MODEL: a copy of it takes them.
      if bonds is not None and model_is_processed:
        work_model_manager = _add_bonds(work_model_manager,
          bonds.get(model.id, {}),
          on_copy=n_models > 1 and work_model_manager is processed_master)

      # An H or D without a bonded heavy atom is not scored: probe2 stops
      # on an H without a neighbour. The MODEL without it is processed
      # again: a model that atoms are taken out of has no interpreted
      # residues, which probe2 asks for.
      positions = None # in this MODEL, of the H that are left out
      if model_is_processed:
        positions = _positions_of(_unbonded_hydrogens(work_model_manager),
          work_model_manager.get_hierarchy().atoms(),
          original_hierarchy.models()[i_mod].atoms())
      if positions:
        if len(positions) == n_atoms_of_model:
          raise Sorry("All atoms of MODEL %s are H or D without a bonded "
            "atom: nothing to score." % (model.id.strip() or "1"))
        atoms_of_model = original_hierarchy.models()[i_mod].atoms()
        if keep is None:
          keep = flex.bool(original_hierarchy.atoms_size(), True)
        records = []
        for position in positions:
          keep[first_atom + position] = False
          records.append(_atom_record(atoms_of_model[position]))
        self.hydrogens_left_out[model.id] = records
        if kept:
          if n_hd is None:
            n_hd = sum([atom.element_is_hydrogen()
              for atom in original_hierarchy.atoms()])
          if keep.count(False) == n_hd:
            # the last H or D of the input: a model without H gets them
            # placed
            return self._scored_with_hydrogens_placed(arguments, keep, box,
              scored)
        r = iotbx.pdb.hierarchy.root()
        r.append_model(original_hierarchy.models()[i_mod].detached_copy())
        r = r.select(keep[first_atom:first_atom + n_atoms_of_model],
          copy_atoms=True)
        occ_max = flex.max(r.atoms().extract_occ())
        work_model_manager = of_this_model(r)
        if kept and model.id in no_restraints:
          # The residues of the MODEL that is scored: two residue groups
          # can have the same labels, so the labels do not tell which of
          # them lost all its atoms. As before, the H of the input are
          # kept here, so no placement has joined residue groups.
          found = residues_without_restraints(work_model_manager,
            ccd_message_out=null_out(), mon_lib_srv=mon_lib_srv)
          if model.id in found:
            no_restraints[model.id] = found[model.id]
          else:
            del no_restraints[model.id]
        model_is_processed = processed_here(work_model_manager)
        if not model_is_processed:
          if contact_cs is not None:
            raise Sorry("count_symmetry_clashes: the model has no "
              "restraints after it is processed.")
          work_model_manager = of_this_model(r)
        elif bonds is not None:
          _add_bonds(work_model_manager, bonds.get(model.id, {}))
        if kept_as_master:
          self.processed_master = self.processed_model = None
          if model_is_processed:
            self.processed_master = work_model_manager
            if n_models == 1:
              self.processed_model = work_model_manager
            if _hierarchy_contains_waters(r):
              # probe2 adds Phantom Hydrogens: the kept model stays pristine.
              work_model_manager = work_model_manager.deep_copy()
      first_atom += n_atoms_of_model

      if verbose:
        print("\nFinding clashes with mmtbx.probe2...\n", file=out)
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
        no_restraints=no_restraints.get(model.id),
        # only for the MODEL that results will be of (see below)
        save_probe_unformatted=(save_probe_unformatted and
                                self.clashscore is None))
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
      residues = self.probe_clashscore_manager.residues_without_restraints
      if residues:
        self.residues_without_restraints[model.id] = residues
      if (n_models == 1) or (self.clashscore is None):
        self.results = self.probe_clashscore_manager.bad_clashes
        probe_unformatted = self.probe_clashscore_manager.probe_unformatted
        self.n_outliers = len(self.results)
        self.clashscore = self.probe_clashscore_manager.clashscore
        self.clashscore_b_cutoff = self.probe_clashscore_manager.\
                                   clashscore_b_cutoff
    # the manager that is kept is that of the last MODEL
    self.probe_clashscore_manager.probe_unformatted = probe_unformatted
    if keep is not None:
      # without the H that were not scored; the model that was given, which
      # this can be, keeps them
      self.hydrogenated_model = self.hydrogenated_model.select(keep)
    if box is not None:
      # what is reported as coordinates, in the frame of the caller
      _shifted_forth(self.hydrogenated_model, box)
      for clashes in self.list_dict.values():
        for c in clashes:
          c.xyz = tuple(_moved_by(c.xyz, box[0]))
      if save_probe_output:
        manager = self.probe_clashscore_manager
        manager.probe_json = _shift_saved_dots(manager.probe_json, box[0])

  def _scored_with_hydrogens_placed(self, arguments, keep, box, scored):
    """
    The H and D of the input were kept, and the last of them is left out
    (hydrogens_left_out): the input without them is scored as a model
    without H is, so H are placed on it. One more pass of __init__(), with
    its arguments as they were given, on the atoms that stay of the model
    as it was given (of hydrogenated_model moved to that frame, for a model
    in a box). That pass is clashscore2's, also for a subclass. No third
    pass: H are placed in it and not kept, and only kept H lead here.

    Parameters
    ----------
    arguments : dict
      The arguments of __init__().
    keep : flex.bool
      The atoms of hydrogenated_model that stay: all but the H and D.
    box : tuple or None
      Of _shifted_back(), when hydrogenated_model is the copy at its place
      in the crystal.
    scored : flex.bool or None
      The atoms of the model as given that are in hydrogenated_model: all
      but those of unknown element. None: all.
    """
    from iotbx.data_manager import DataManager
    if box is None:
      # the model as given: hydrogenated_model can have a working box
      if scored is not None:
        keep = scored.deep_copy().set_selected(scored.iselection(), keep)
      without = arguments["data_manager"].get_model().select(keep)
    else:
      without = self.hydrogenated_model.select(keep)
      _shifted_forth(without, box)
    left_out = self.hydrogens_left_out
    unknown = self.unknown_element_left_out # none in the next pass
    data_manager = DataManager(['model'])
    data_manager.add_model('model', without)
    if arguments["verbose"]:
      print("\nNo H/D atoms with a bonded heavy atom - forcing hydrogen "
        "addition!\n", file=arguments["out"])
    # not self.__init__(): that of a subclass has its own arguments
    clashscore2.__init__(self, **dict(arguments, data_manager=data_manager,
      keep_hydrogens=False))
    for k, records in self.hydrogens_left_out.items():
      left_out[k] = left_out.get(k, []) + records
    self.hydrogens_left_out = left_out
    self.unknown_element_left_out = unknown

  def __setstate__(self, state):
    # A result pickled before count_symmetry_clashes has none of its
    # attributes: the values of the option off. One pickled before
    # residues_without_restraints: none.
    validation.__setstate__(self, state)
    for name, value in (("count_symmetry_clashes", False),
                        ("clash_dict_inside_model", {}),
                        ("clash_dict_b_cutoff_inside_model", {}),
                        ("residues_without_restraints", {}),
                        ("hydrogens_left_out", {}),
                        ("unknown_element_left_out", {})):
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
    self.show_left_out(out=out, prefix=prefix)

  def show_residues_without_restraints(self, out=sys.stdout, prefix=""):
    """
    Per MODEL that has them: the residues without restraints
    (residues_without_restraints) and the number of overlaps inside them
    that are left out (for the most part bonded atoms: no bonds are known
    inside such a residue). Nothing for a model without such a residue.
    """
    for k in sorted(self.residues_without_restraints):
      residues = self.residues_without_restraints[k]
      names = _at_most_20([_residue_name(r) for r in residues])
      model = "" if len(self.clash_dict) == 1 else "MODEL %s " % k
      print(prefix + model + "Residues without restraints: " +
        ", ".join(names), file=out)
      print(prefix + "  overlaps inside them, not listed and not scored: %d"
        % sum(r["num_clashes_left_out"] for r in residues), file=out)
      print(prefix + "  no H are added to them: their clashes with other "
        "residues are incomplete", file=out)

  def show_left_out(self, out=sys.stdout, prefix=""):
    """
    show_residues_without_restraints(), and per MODEL that has them the
    atoms of unknown element (unknown_element_left_out) and the H and D
    (hydrogens_left_out) that were not scored, in one line each.
    """
    self.show_residues_without_restraints(out=out, prefix=prefix)
    for k in self.unknown_element_left_out:
      names = _at_most_20([_hydrogen_name(a)
        for a in self.unknown_element_left_out[k]])
      model = "" if len(self.clash_dict) == 1 else "MODEL %s " % k
      print(prefix + model + "Atoms of unknown element not scored: " +
        ", ".join(names), file=out)
    for k in self.hydrogens_left_out:
      names = _at_most_20([_hydrogen_name(h)
        for h in self.hydrogens_left_out[k]])
      model = "" if len(self.clash_dict) == 1 else "MODEL %s " % k
      print(prefix + model + "H or D not scored (no bonded heavy atom): " +
        ", ".join(names), file=out)

  def left_out_of_score(self):
    """
    What a text says with the clashscore (left_out_note()): of the MODEL
    the clashscore is of, the residues without restraints, the atoms of
    unknown element (the key unknown_element, only when there are such
    atoms: data saved before has none) and the H and D that were not
    scored. Copies. None when that MODEL has none of them, also if another
    MODEL has.
    """
    def of_scored_model(by_model):
      for k in by_model:
        if len(self.list_dict) > 1 and \
            self.list_dict.get(k) is not self.results:
          continue
        return copy.deepcopy(by_model[k])
      return []
    result = dict(
      residues  = of_scored_model(self.residues_without_restraints),
      hydrogens = of_scored_model(self.hydrogens_left_out))
    unknown = of_scored_model(self.unknown_element_left_out)
    if unknown: result["unknown_element"] = unknown
    elif not result["residues"] and not result["hydrogens"]: return None
    return result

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
      if k in self.residues_without_restraints:
        # only for a MODEL that has such residues
        residues = self.residues_without_restraints[k]
        summary_results[k]["num_clashes_left_out"] = sum(
          r["num_clashes_left_out"] for r in residues)
        summary_results[k]["residues_without_restraints"] = residues
      if k in self.hydrogens_left_out:
        # only for a MODEL that has such H
        summary_results[k]["hydrogens_left_out"] = self.hydrogens_left_out[k]
      if k in self.unknown_element_left_out:
        summary_results[k]["unknown_element_left_out"] = \
          self.unknown_element_left_out[k]
    data['summary_results'] = summary_results
    return json.dumps(data, indent=2)

  def as_coot_data(self):
    """(label of atom 1, label of atom 2, overlap, xyz) per clash of the
    single or the first MODEL. For a clash with a symmetry mate the two
    labels are atoms of the model, and xyz lies at the contact of atom 1
    with the image of atom 2."""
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
               no_restraints=None,
               save_probe_unformatted=False):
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
      no_restraints (_unrestrained_residues): the residues of this MODEL
        without restraints (residues_without_restraints()), or None; see
        run_probe_clashscore().
      save_probe_unformatted (bool): When True, run probe2 once more for its
        raw output, kept as probe_unformatted (clashscore2). None otherwise.
    """
    if fast and not condensed_probe:
      raise Sorry("Incompatible parameters: fast=True and condensed=False:\n"+\
        "There's no way to work fast without using condensed output.")

    self.b_factor_cutoff = b_factor_cutoff
    self.fast = fast
    self.condensed_probe = condensed_probe
    self.save_probe_output = save_probe_output
    self.save_probe_unformatted = save_probe_unformatted
    self.probe_unformatted = None
    self.no_restraints = no_restraints
    self.use_segids=use_segids
    self.model_id = model_id
    self.occupancy_frac = 0.1
    if largest_occupancy / 100 < self.occupancy_frac:
      self.occupancy_frac = largest_occupancy / 100
    self.nuclear = nuclear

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
    """
    import mmtbx_probe_ext as probeExt

    def atom_json(a):
      ag = a.parent()
      rg = ag.parent()
      return {"chainID": rg.parent().id, "resID": rg.resseq_as_int(), "iCode": rg.icode.strip(),
              "resName": ag.resname.strip().upper(), "atomName": a.name, "alt": ag.altloc.strip()}

    def r3(v):
      return float("{:.3f}".format(v))

    new_clash_hash = {}
    new_hbond_hash = {}
    previous_line = None
    copy_of = p2.getSymmetryCopyOf() if symmetry is not None else {}
    mate_records = []
    for atomClass, itype, s, t, count, g, loc in contact_record_runs(p2):
      if t in copy_of:
        short = probeExt.DotScorer.interaction_type_short_name(itype)
        if s.occ + t.occ <= 1:
          continue
        if short == "hb" or (short == "bo" and r3(g) <= -0.4):
          mate_records.append((short, s, t, copy_of[t][1], r3(g), loc,
            encode_atom_info(atom_json(s), self.model_id),
            encode_atom_info(atom_json(t), self.model_id)))
        continue
      loc = loc if loc is not None else (0.0, 0.0, 0.0)
      line = json_probe_line_info({
        "master": "", "group": "", "type": probeExt.DotScorer.interaction_type_short_name(itype),
        "srcClass": atomClass, "targetClass": p2._atomClasses.get(t, ""),
        "srcBFactor": float("{:.2f}".format(s.b)), "targetBFactor": float("{:.2f}".format(t.b)),
        "src": atom_json(s), "target": atom_json(t), "gap": 0.0, "dotGap": r3(g),
        "spike": [0.0, 0.0, 0.0], "spikeLen": 0.0, "scoreOverDensity": 0.0,
        "loc": [r3(loc[0]), r3(loc[1]), r3(loc[2])]}, self.model_id)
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

  def get_condensed_clashes(self, probe_json, residues=None):
    # residues: _unrestrained_residues or None; the clashes inside one of
    # them are not counted
    atoms = {} # of each clash: its two atoms (atom_info)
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
            atoms[(srcString, targString)] = (info.srcAtom, info.targAtom)
            # print (srcAtom, targAtom)
      elif info.type == 'hb':
        srcString = atom_info_to_string(info.srcAtom)
        targString = atom_info_to_string(info.targAtom)
        hbonds.append((srcString, targString))
        hbonds.append((targString, srcString))
        prev_line = l
    hbonds_set = set(hbonds)
    found = [clash for clash in clashes if clash not in hbonds_set]
    if residues is not None:
      found, left_out = residues.without_clashes_inside(found,
        atoms_of=lambda clash: atoms[clash])
      self.residues_without_restraints = residues.with_counts(left_out)
    return len(found)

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
  # no_restraints of the constructor: the clashes between two atoms of one
  # such residue are left out of the list and of every score, and
  # residues_without_restraints has these residues with the number left out
  # (dict(chain_id, resseq, icode, resname, num_clashes_left_out)). A clash
  # with another residue or with a symmetry mate stays. probe_json of
  # save_probe_output is probe2's own output and has their dots.
  def probe_unformatted_of(self, data_manager, model, processed):
    """probe2's raw output for all contacts of model (output.format=raw, not
    condensed), with the occupancy limit and the radii of this manager;
    nothing is written to disk. probe2 can add Phantom Hydrogens to model.
    processed: as in probe2's overrideModel()."""
    args = [
      "source_selection='(occupancy > {}) and not water'".format(self.occupancy_frac),
      "target_selection='occupancy > {}'".format(self.occupancy_frac),
      "use_neutron_distances={}".format(self.nuclear),
      "approach=once",
      "output.format=raw",
      "output.write_files=False",
      "ignore_lack_of_explicit_hydrogens=True",
    ]
    master_phil, probe2_params = _probe2_params_from_args(args,
      tempfile.mktemp())
    p2 = probe2.Program(data_manager, probe2_params,
                       master_phil=master_phil, logger=null_out())
    p2.overrideModel(model, processed=processed)
    dots, text = p2.run()
    return text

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
    self.residues_without_restraints = []

    # probe2 can add Phantom Hydrogens to the model it runs on; keep a
    # pristine copy for the second (save_probe_output) run.
    pristine_model = None
    if self.save_probe_output and processed:
      pristine_model = hydrogenated_model.deep_copy()
    unformatted_model = None
    if self.save_probe_unformatted and processed and not self.fast:
      unformatted_model = hydrogenated_model.deep_copy()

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
    master_phil, probe2_params = _probe2_params_from_args(args, tempName)
    p2 = probe2.Program(data_manager, probe2_params,
                       master_phil=master_phil, logger=null_out())
    p2.overrideModel(hydrogenated_model, processed=processed)
    if symmetry is not None:
      assert use_records and processed
      from mmtbx.hydrogens import reduce_hydrogen
      p2.overrideSymmetryCopies(reduce_hydrogen.symmetry_copies(
        hydrogenated_model.get_hierarchy(), symmetry))
    dots, output = p2.run()
    probe_json = output
    del dots
    # When probe2 has no bonds for a residue, its bonded atoms can come out
    # as clashes: the clashes inside the residues that placement treats as
    # without restraints (UNL among them) are left out of the list and of
    # every score. This is after probe2's own exclusions.
    residues = self.no_restraints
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
      if residues is not None:
        temp, left_out = residues.without_clashes_inside(temp)
        self.residues_without_restraints = residues.with_counts(left_out)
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
        ]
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
      if self.save_probe_unformatted:
        if unformatted_model is not None:
          self.probe_unformatted = self.probe_unformatted_of(data_manager,
            unformatted_model, processed=True)
        else:
          self.probe_unformatted = self.probe_unformatted_of(data_manager,
            hydrogenated_model, processed=processed)
    else:
      self.n_clashes = self.get_condensed_clashes(probe_json, residues)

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
        crystal_symmetry=None,
        ccd_message_out=None):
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
    ccd_message_out: stream for the CCD reader's message in placement (None:
      stdout).

  Returns:
    (model): Model with hydrogens added
    (bool): True when the model was modified/replaced
  """
  if not log: log = sys.stdout
  assert data_manager_model
  if keep_hydrogens and not hydrogens_are_kept(data_manager_model,
      keep_hydrogens, n_hydrogen_cut_off):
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
      print("\nTrimming and adding hydrogens with mmtbx.reduce2...\n", file=log)
    # Copies come from the original cell, so with copies a shifted model is
    # placed in its original frame and shifted back, as mmtbx.reduce2 does.
    # Without copies the default path is left as it was.
    box = None
    if crystal_symmetry is not None:
      data_manager_model, box = _shifted_back(data_manager_model)
    try:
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
        log             = log,
        ccd_message_out = ccd_message_out)
    except Sorry as e:
      # the Sorry as it is, marked: clashscore2_of_model() tells it apart
      # from the errors of probe2
      e.from_hydrogen_placement = True
      raise
    if box is not None:
      _shifted_forth(data_manager_model, box)
    return data_manager_model, True
  else:
    if verbose:
      print("\nUsing input model H/D atoms...\n", file=log)
    return data_manager_model, False

  def show(self, out=sys.stdout, prefix=""):
    if (self.n_outliers == 0):
      print(prefix+"No backwards Asn/Gln/His sidechains found.", file=out)
    else :
      for flip in self.results :
        print(prefix+flip.as_string(), file=out)
