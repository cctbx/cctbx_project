from __future__ import absolute_import, division, print_function
import os
import copy
from iotbx import pdb
from mmtbx import monomer_library
from mmtbx.validation.rotalyze import rotalyze
from mmtbx.validation.ramalyze import ramalyze
from mmtbx.validation.cbetadev import cbetadev
from mmtbx.validation import rna_validate
from mmtbx.validation import omegalyze
from mmtbx.kinemage import kin_vec
from iotbx.pdb import common_residue_names_get_class
from libtbx import Auto
from scitbx import matrix
from cctbx import geometry_restraints
from mmtbx.monomer_library import pdb_interpretation
import iotbx.phil
from libtbx.utils import Sorry, Usage
from libtbx.str_utils import show_string

def get_master_phil():
  master = iotbx.phil.parse(
    input_string="""
      kinemage {
        pdb = None
         .type = path
         .optional = True
         .multiple = True
         .help = '''Enter a PDB file name (exactly one)'''
        cif = None
         .type = path
         .optional = True
         .multiple = True
         .help = '''Enter a CIF file for ligand parameters'''
        out_file = None
         .type = path
         .optional = True
         .help = '''Enter a .kin output name'''
        keep_hydrogens = False
        .type = bool
        .help = '''Keep hydrogens in input file'''
        vdw_dots = False
        .type = bool
        .help = '''Include van der Waals contact dots (off in the viewer until
                   switched on; they make the file much larger)'''
        omit_unrestrained_residues = True
        .type = bool
        .help = '''Leave residues with missing or incomplete restraints out of
                   the contact dots, with a warning. False stops instead;
                   supply their restraints with cif=.'''
        pdb_interpretation
          .short_caption = Model interpretation
        {
          include scope mmtbx.monomer_library.pdb_interpretation.master_params_str
        }
  }
    """,
    process_includes=True,
  )
  # the default here: the atom names of the file are shown, as for several
  # MODELs. True shows IUPAC names. The checks use IUPAC names either way.
  return master.fetch(source=iotbx.phil.parse(
    "kinemage.pdb_interpretation.flip_symmetric_amino_acids=False"))

def _names_are_not_iupac(hierarchy):
  """True if flip_symmetric_amino_acids() would exchange a pair of the
  hierarchy, which is not changed"""
  swapped = []
  hierarchy.deep_copy().flip_symmetric_amino_acids(swapped_pairs=swapped)
  return len(swapped) > 0

def _with_names_of_the_file(hierarchy, sites_before):
  """
  The checks of the kinemage run with IUPAC names: the ideal angles and
  bonds of Arg and the rotamers of Leu depend on which atom of a symmetric
  pair has which name. The drawing, the labels of the marks and the dots
  carry the names of the file.

  Parameters
  ----------
  hierarchy : iotbx.pdb.hierarchy.root
      After an interpretation with flip_symmetric_amino_acids on; not changed.
  sites_before : dict or None
      reduce_hydrogen.atom_group_sites() of it before that interpretation.
      None: the names of the hierarchy are shown.

  Returns
  -------
  iotbx.pdb.hierarchy.root
      hierarchy itself if no pair was exchanged; else a copy in which the
      atoms of the exchanged pairs have the names of the file again, by
      site, per MODEL, residue and altloc. Indices, sites, occupancies and
      B factors are those of hierarchy.
  """
  if sites_before is None:
    return hierarchy
  from mmtbx.hydrogens import reduce_hydrogen
  from mmtbx.hydrogens.hd_exchange import residue_parts
  renamed = reduce_hydrogen.symmetric_renames(sites_before, hierarchy)
  if len(renamed) == 0:
    return hierarchy
  pairs = dict(((r.residue, r.altloc), r.pairs) for r in renamed)
  display = hierarchy.deep_copy()
  parts = residue_parts(display)
  for ag in display.atom_groups():
    model_id = ag.parent().parent().parent().id.strip()
    key = ((model_id,) + parts[ag.memory_id()][1:], ag.altloc)
    for name, partner in pairs.get(key, ()):
      a, b = ag.get_atom(name), ag.get_atom(partner)
      assert a is not None and b is not None, (key, name, partner)
      a.name, b.name = b.name, a.name
  atoms, shown = hierarchy.atoms(), display.atoms()
  assert atoms.extract_i_seq().all_eq(shown.extract_i_seq())
  assert atoms.extract_xyz().as_double().all_eq(shown.extract_xyz().as_double())
  assert atoms.extract_occ().all_eq(shown.extract_occ())
  assert atoms.extract_b().all_eq(shown.extract_b())
  return display

def _for_the_kinemage(p, flip_symmetric_amino_acids):
  """
  Interpretation parameters with what the kinemage sets: the switches that
  let a model through (an NMR dummy CRYST1 cell can fail the
  volume-vs-atom-count check) and flip_symmetric_amino_acids. Every other
  setting of p stays. p is changed and returned.
  """
  p.pdb_interpretation.disable_uc_volume_vs_n_atoms_check = True
  p.pdb_interpretation.allow_polymer_cross_special_position = True
  p.pdb_interpretation.clash_guard.nonbonded_distance_threshold = None
  p.pdb_interpretation.proceed_with_excessive_length_bonds = True
  p.pdb_interpretation.flip_symmetric_amino_acids = flip_symmetric_amino_acids
  return p

def _interpreted_with_iupac_names(model, params):
  """
  For the checks of a model whose names are not IUPAC for every pair: a
  copy interpreted with flip_symmetric_amino_acids on, with the symmetry
  and the restraint objects of the model. model and params are not changed.

  Returns
  -------
  (mmtbx.model.manager, dict)
      The copy and reduce_hydrogen.atom_group_sites() of it before.
  """
  import mmtbx.model
  from libtbx.utils import null_out
  from mmtbx.hydrogens import reduce_hydrogen
  hierarchy = model.get_hierarchy().deep_copy()
  sites_before = reduce_hydrogen.atom_group_sites(hierarchy)
  params = copy.deepcopy(params)
  params.pdb_interpretation.flip_symmetric_amino_acids = True
  interpreted = mmtbx.model.manager(
    model_input       = None,
    pdb_hierarchy     = hierarchy,
    stop_for_unknowns = False,
    crystal_symmetry  = model.crystal_symmetry(),
    restraint_objects = model.get_restraint_objects(),
    log               = null_out())
  interpreted.process(make_restraints=True, pdb_interpretation_params=params,
                      plain_pairs_radius=0.01)
  return interpreted, sites_before

def build_name_hash(pdb_hierarchy):
  i_seq_name_hash = dict()
  for atom in pdb_hierarchy.atoms():
    labels = atom.fetch_labels()
    i_seq_name_hash[atom.i_seq] = {
      'name':     labels.name,
      'altloc':   labels.altloc,
      'resname':  labels.resname,
      'chain_id': labels.chain_id,
      'resseq':   labels.resseq,
      'icode':    labels.icode,
    }
  return i_seq_name_hash


def angle_outlier_as_kinemage(self):
  """
  Represent the angle outlier as a kinemage 'fan'.
  """
  from mmtbx.kinemage import kin_vec
  from scitbx import matrix
  kin_text = ""
  atom0 = self.atoms_info[0]
  angle_key = self.kinemage_key()
  num_sigmas = - self.delta / self.sigma
  angle_key_full = "%s %.3f sigma" % (angle_key, num_sigmas)
  if (num_sigmas < 0):
    color = "blue"
  else:
    color = "red"
  sites = self.sites_cart()
  delta = self.delta
  a = matrix.col(sites[0])
  b = matrix.col(sites[1])
  c = matrix.col(sites[2])
  normal = (a-b).cross(c-b).normalize()
  r = normal.axis_and_angle_as_r3_rotation_matrix(angle=delta, deg=True)
  new_c = tuple( (r*(c-b)) +b)
  kin_text += "@vectorlist {%s} color= %s width= 4 master= {angle dev}\n" \
               % (angle_key_full, color)
  kin_text += kin_vec(angle_key_full,sites[0],angle_key_full,sites[1])
  kin_text += kin_vec(angle_key_full,sites[1],angle_key_full,new_c)
  r = normal.axis_and_angle_as_r3_rotation_matrix(angle=(delta*.75), deg=True)
  new_c = tuple( (r*(c-b)) +b)
  kin_text += "@vectorlist {%s} color= %s width= 3 master= {angle dev}\n" \
               % (angle_key_full, color)
  kin_text += kin_vec(angle_key_full,sites[1],angle_key,new_c)
  r = normal.axis_and_angle_as_r3_rotation_matrix(angle=(delta*.5), deg=True)
  new_c = tuple( (r*(c-b)) +b)
  kin_text += "@vectorlist {%s} color= %s width= 2 master= {angle dev}\n" \
               % (angle_key_full, color)
  kin_text += kin_vec(angle_key_full,sites[1],angle_key,new_c)
  r = normal.axis_and_angle_as_r3_rotation_matrix(angle=(delta*.25), deg=True)
  new_c = tuple( (r*(c-b)) +b)
  kin_text += "@vectorlist {%s} color= %s width= 1 master= {angle dev}\n" \
              % (angle_key_full, color)
  kin_text += kin_vec(angle_key_full,sites[1],angle_key,new_c)
  return kin_text

def chiral_outlier_as_kinemage(self):
  """
  Represent a chiral volume outlier in kinemage
  """
  from mmtbx.kinemage import kin_vec
  outlier_type = self.outlier_type()
  atoms = self.atoms_info
  chiral_center = atoms[0]
  chiral_coords = matrix.rec((chiral_center.xyz[0], chiral_center.xyz[1], chiral_center.xyz[2]),(3,1))
  legs = [None] #None fills the 0 index, this indexes the same as atoms_info
  for atom in atoms[1:]:
    legs.append(matrix.rec((atom.xyz[0], atom.xyz[1], atom.xyz[2]),(3,1)))
  #legs need to be shortened for visual/selection clarity
  leg_vs = [None]
  for leg in legs[1:]:
    leg_vs.append(leg - chiral_coords)
  leg_ends = [None,0,0,0]
  shorten_by = 0.3
  leg_ends[1] = legs[1] - leg_vs[1].normalize()*shorten_by
  leg_ends[2] = legs[2] - leg_vs[2].normalize()*shorten_by
  leg_ends[3] = legs[3] - leg_vs[3].normalize()*shorten_by
  kin_text = ""
  #tetrahedron is drawn for all markups
  kin_text += "@vectorlist {%s %s} color= yellow width= 4 master={chiral dev}\n" %(chiral_center.id_str(), "lines")
  #draw legs from chiral center
  kin_text += "{%s %s: %.3f sigma} P %.3f %.3f %.3f\n" % (chiral_center.id_str(),outlier_type,self.score,chiral_coords[0],chiral_coords[1],chiral_coords[2])
  kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (atoms[1].id_str(),outlier_type,self.score,leg_ends[1][0],leg_ends[1][1],leg_ends[1][2])
  kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (atoms[2].id_str(),outlier_type,self.score,leg_ends[2][0],leg_ends[2][1],leg_ends[2][2])
  kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (atoms[3].id_str(),outlier_type,self.score,leg_ends[3][0],leg_ends[3][1],leg_ends[3][2])
  kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (atoms[1].id_str(),outlier_type,self.score,leg_ends[1][0],leg_ends[1][1],leg_ends[1][2])
  kin_text += "{%s %s: %.3f sigma} P %.3f %.3f %.3f\n" % (atoms[2].id_str(),outlier_type,self.score,leg_ends[2][0],leg_ends[2][1],leg_ends[2][2])
  kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (chiral_center.id_str(),outlier_type,self.score,chiral_coords[0],chiral_coords[1],chiral_coords[2])
  kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (atoms[3].id_str(),outlier_type,self.score,leg_ends[3][0],leg_ends[3][1],leg_ends[3][2])

  if outlier_type == "Chiral handedness swap":
    #Also add an arrow to suggest mirror operation
    #create normal to plane of 3 legs, scale to suitable length
    #m = rec((1, 2, 3, 4), (2, 2))
    v1 = matrix.rec((atoms[1].xyz[0]-atoms[2].xyz[0], atoms[1].xyz[1]-atoms[2].xyz[1], atoms[1].xyz[2]-atoms[2].xyz[2]), (3,1))
    v2 = matrix.rec((atoms[1].xyz[0]-atoms[3].xyz[0], atoms[1].xyz[1]-atoms[3].xyz[1], atoms[1].xyz[2]-atoms[3].xyz[2]), (3,1))
    norm = v1.cross(v2)
    norm = norm.normalize()
    p = matrix.rec((chiral_center.xyz[0]+norm[0], chiral_center.xyz[1]+norm[1], chiral_center.xyz[2]+norm[2]),(3,1))
    arrow_text = "%s %s: %.3f sigma" % (chiral_center.id_str(), outlier_type, self.score)
    kin_text += kin_vec(chiral_center.id_str(), chiral_center.xyz, arrow_text, p)
    #Add arrowhead
    #Move back lone that some line and out along the atoms[1]-atoms[2] line
    arrow_width = 0.125 * v1.normalize()
    arrow_end_1 = p - 0.125*norm + arrow_width
    arrow_end_2 = p - 0.125*norm - arrow_width
    #draw second arrow rotated 90 degrees, so arrowheaad is visible from more orientations
    arrow_end_3 = matrix.rotate_point_around_axis(
        axis_point_1 = chiral_coords,
        axis_point_2 = p,
        point        = arrow_end_1,
        angle        = 90,
        deg          = True)
    arrow_end_4 = matrix.rotate_point_around_axis(
        axis_point_1 = chiral_coords,
        axis_point_2 = p,
        point        = arrow_end_2,
        angle        = 90,
        deg          = True)
    kin_text += kin_vec(arrow_text, p, outlier_type, arrow_end_1)
    kin_text += kin_vec(arrow_text, p, outlier_type, arrow_end_2)
    kin_text += kin_vec(arrow_text, p, outlier_type, arrow_end_3)
    kin_text += kin_vec(arrow_text, p, outlier_type, arrow_end_4)

  #draw balls onto atoms of greatest interest
  kin_text += "@balllist {%s %s} color= yellow radius= 0.15 master={chiral dev}\n" %(chiral_center.id_str(), "balls")
  if outlier_type != 'Pseudochiral naming error':
    #"Chiral handedness swap" or "Tetrahedral geometry outlier"
    #error is located at chiral center, draw ball at chiral center of interest
    kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (chiral_center.id_str(),outlier_type,self.score,atoms[0].xyz[0],atoms[0].xyz[1],atoms[0].xyz[2])
  else:
    #Pseudochiral naming error
    #error is probably in naming of the non-center atoms
    #draw balls on legs, add atomnames as labels to draw attention to naming
    i = 1
    while i <= 3:
      kin_text += "{%s %s: %.3f sigma} %.3f %.3f %.3f\n" % (atoms[i].id_str(),outlier_type,self.score,leg_ends[i][0],leg_ends[i][1],leg_ends[i][2])
      i+=1
    kin_text += "@labellist {%s %s} color= white master={chiral dev}\n" % (chiral_center.id_str(), "labels")
    #needs to be a different color than balls for readability during overlap
    #atomnames go on atoms rather than balls to reduce overlap and increase clarity
    kin_text += "{  %s} %.3f %.3f %.3f\n" % (chiral_center.name.strip(),chiral_center.xyz[0],chiral_center.xyz[1],chiral_center.xyz[2])
    i = 1
    while i <= 3:
      kin_text += "{  %s} %.3f %.3f %.3f\n" % (atoms[i].name.strip(),atoms[i].xyz[0],atoms[i].xyz[1],atoms[i].xyz[2])
      #leading spaces reduce overlap with the ball already drawn on labeled atom
      i+=1
  return kin_text


def bond_outlier_as_kinemage(self):
  """
  Represent the bond outlier as a kinemage spring.
  """
  from mmtbx.kinemage import kin_vec
  from scitbx import matrix
  kin_text = ""
  bond_key = self.kinemage_key()
  num_sigmas = - self.delta / self.sigma
  if (num_sigmas < 0):
    color = "blue"
  else:
    color = "red"
  sites = self.sites_cart()
  a = matrix.col(sites[0])
  b = matrix.col(sites[1])
  c = matrix.col( (1,0,0) )
  normal = ((a-b).cross(c-b).normalize())*0.2
  current = a+normal
  new = tuple(current)
  kin_text += \
    "@vectorlist {%s %.3f sigma} color= %s width= 3 master= {length dev}\n"\
              % (bond_key, num_sigmas, color)
  bond_key_long = "%s %.3f sigma" % (bond_key, num_sigmas)
  kin_text += kin_vec(bond_key_long,sites[0],bond_key_long,new)
  angle = 36
  dev = num_sigmas
  if dev > 10.0:
    dev = 10.0
  if dev < -10.0:
    dev = -10.0
  if dev <= 0.0:
    angle += 1.5*abs(dev)
  elif dev > 0.0:
    angle -= 1.5*dev
  i = 0
  n = 60
  axis = b-a
  step = axis*(1.0/n)
  r = axis.axis_and_angle_as_r3_rotation_matrix(angle=angle, deg=True)
  while i < n:
    next = (r*(current-b) +b)
    next = next + step
    kin_text += kin_vec(bond_key_long,tuple(current),bond_key_long,
      tuple(next))
    current = next
    i += 1
  kin_text += kin_vec(bond_key_long,tuple(current),bond_key_long,sites[1])
  return kin_text


def _drop_unbonded_for_probe(model_manager, probe2, processed=False,
                             use_neutron_distances=False):
  """Process model_manager with probe2's interpretation parameters and drop
  what probe2 cannot handle: multi-atom residues with any unbonded heavy atom
  (missing restraints, so its intra-residue pairs would read as clashes; one
  covalent link can still bond the rest) and H with no bonded parent (probe2
  raises on these).  Returns (model, dropped residue ids,
  whether the returned model is already processed).
  clashscore2 has another rule for the same reason
  (mmtbx.validation.clashscore2.residues_without_restraints()): it keeps the
  residue and leaves out the clashes inside it, and goes by the lookup of H
  placement, not by the bonds of the processed model. The two differ for a
  residue the library knows but with an atom it does not (dropped here,
  scored there) and for UNL with restraint objects (kept here, its inner
  clashes left out there)."""
  from scitbx.array_family import flex
  if not processed:
    # processed: restraints already made with probe2's parameters; leave the model as is.
    model_manager.get_hierarchy().atoms().reset_i_seq()
    # CCD-only residues: reduce2's dictionaries, or kept H have no bonds
    from mmtbx.validation.clashscore2 import restraint_objects_with_ccd
    restraint_objects_with_ccd(model_manager)
    model_manager.process(make_restraints=True,
      pdb_interpretation_params=probe2.getPdbInterpretationParams(
        use_neutron_distances))
  geometry = model_manager.get_restraints_manager().geometry
  simple, asu = geometry.get_all_bond_proxies(
    sites_cart=model_manager.get_sites_cart())
  n_atoms = model_manager.get_number_of_atoms()
  bonded = flex.bool(n_atoms, False)
  for proxy in simple:
    bonded[proxy.i_seqs[0]] = True
    bonded[proxy.i_seqs[1]] = True
  for proxy in asu:
    bonded[proxy.i_seq] = True
    bonded[proxy.j_seq] = True
  hd = model_manager.get_hd_selection()
  bonded_or_h = bonded | hd
  keep = bonded | ~hd
  dropped = []
  for ag in model_manager.get_hierarchy().atom_groups():
    i_seqs = ag.atoms().extract_i_seq()
    whole = len(i_seqs) > 1 and not bonded_or_h.select(i_seqs).all_eq(True)
    if whole:
      keep.set_selected(i_seqs, False)
    if whole or not keep.select(i_seqs).all_eq(True):
      rg = ag.parent()
      res_id = "%s %s %s" % (ag.resname.strip(), rg.parent().id.strip(),
                             rg.resid().strip())
      if res_id not in dropped:
        dropped.append(res_id)
  if keep.all_eq(True):
    return model_manager, dropped, True
  # A fresh manager, not model.select(): selected models lose the monomer
  # mappings probe2's backbone/sidechain selections need.
  import mmtbx.model
  from libtbx.utils import null_out
  trimmed = mmtbx.model.manager(
    model_input       = None,
    pdb_hierarchy     = model_manager.get_hierarchy().select(keep),
    stop_for_unknowns = False,
    crystal_symmetry  = model_manager.crystal_symmetry(),
    restraint_objects = model_manager.get_restraint_objects(),
    log               = null_out())
  # It can hold dictionaries that the restraint objects do not: reduce2 removes
  # those it generated from the CCD from the model it returns.
  trimmed.set_mon_lib_srv(model_manager.get_mon_lib_srv())
  return trimmed, dropped, False

def _master_with_atoms_of(processed_master, hierarchy, in_place):
  """processed_master (an ensemble's first model, processed for probe2, as
  clashscore2.processed_master is) carrying the coordinates, occupancies and B
  factors of the single-model hierarchy, so that model need not be processed.
  in_place writes into the master itself, else into a copy. None when the atoms
  do not correspond one-to-one."""
  from mmtbx.validation.clashscore2 import (
    _apply_atom_parameters, _atom_index_by_key, _deep_copy_with_selection_support,
    _gather_atom_parameters)
  data = _gather_atom_parameters(
    _atom_index_by_key(processed_master.get_hierarchy()), hierarchy)
  if data is None:
    return None
  work = processed_master
  if not in_place:
    work = _deep_copy_with_selection_support(processed_master)
  _apply_atom_parameters(work, *data)
  return work

def _probe_dots_note(lines):
  """Explain missing or partial probe dots in the kinemage and on stderr."""
  import sys
  for line in lines:
    print("Warning: %s" % line, file=sys.stderr)
  if len(lines) == 0:
    return ""
  return "@text\n" + "".join("%s\n" % line for line in lines)

def _run_probe2_kinemage(model_manager, approach="self", source_selection=None,
                         target_selection=None, omit_unrestrained=True,
                         vdw_dots=False, processed=False,
                         use_neutron_distances=False):
  """Run probe2 on one hydrogenated model; returns kinemage dots text, with an
  @text note when residues were left out or probe2 failed.  With
  omit_unrestrained=False, residues lacking restraints raise Sorry instead."""
  from mmtbx.programs import probe2
  import iotbx.cli_parser
  from libtbx.utils import null_out
  import tempfile
  notes = []
  output = ""
  try:
    model_manager, dropped, processed = _drop_unbonded_for_probe(
      model_manager, probe2, processed=processed,
      use_neutron_distances=use_neutron_distances)
  except Exception as e:
    return _probe_dots_note(
      ["Probe dots could not be computed: %s" % str(e).strip()])
  if len(dropped) > 0:
    if not omit_unrestrained:
      raise Sorry("Missing or incomplete restraints for %s. Supply them with "
                  "cif=, or set omit_unrestrained_residues=True to leave these "
                  "residues out of the contact dots." % ", ".join(dropped))
    notes.append("Probe dots omit residues with missing or incomplete "
                 "restraints (supply a restraints CIF to include them): %s"
                 % ", ".join(dropped))
  try:
    tempName = tempfile.mktemp()
    parser = iotbx.cli_parser.CCTBXParser(
      program_class=probe2.Program, logger=null_out())
    args = [
      "approach=%s" % approach,
      "output.format=kinemage",
      "output.filename='%s'" % tempName,
      "output.separate_worse_clashes=True",
      "output.report_vdws=%s" % bool(vdw_dots),
      "output.write_files=False",
      # Dots nest as a @subgroup of the structure's group; master={dots}
      # on each list keeps an all-dots control.
      "output.add_group_line=False",
      "output.add_group_name_master_line=True",
      "count_dots=False",
      "ignore_lack_of_explicit_hydrogens=True",
      "use_neutron_distances=%s" % bool(use_neutron_distances),
    ]
    # Quoted: unquoted, a selection parses as several phil arguments.
    if source_selection is not None:
      args.append("source_selection='%s'" % source_selection)
    if target_selection is not None:
      args.append("target_selection='%s'" % target_selection)
    parser.parse_args(args)
    p2 = probe2.Program(parser.data_manager, parser.working_phil.extract(),
                        master_phil=parser.master_phil, logger=null_out())
    p2.overrideModel(model_manager, processed=processed)
    dots, output = p2.run()
    if os.path.exists(tempName):
      os.unlink(tempName)
  except Exception as e:
    output = ""
    notes.append("Probe dots could not be computed: %s" % str(e).strip())
  # Note after the dots: callers split concatenated sections at "@caption".
  if output and not output.endswith("\n"):
    output += "\n"
  return output + _probe_dots_note(notes)

def make_probe_dots(hierarchy, keep_hydrogens=False, restraint_objects=None,
                    omit_unrestrained=True, vdw_dots=False, per_model=False):
  """Generate probe dot kinemage output using probe2 Python API.

  Uses mmtbx.reduce (reduce2) for hydrogen placement and mmtbx.programs.probe2
  for contact analysis, producing kinemage-format dot output.
  restraint_objects: [(file name, cif object)] for ligands the monomer library
  lacks; omit_unrestrained: see _run_probe2_kinemage; vdw_dots: include van
  der Waals contacts; per_model: return one section per MODEL instead of the
  joined string.
  """
  try:
    from mmtbx.hydrogens import place_and_optimize_hydrogens
    import mmtbx.model
    from libtbx.utils import null_out
  except ImportError:
    return ""

  sections = []
  for i_mod, m in enumerate(hierarchy.models()):
    r = pdb.hierarchy.root()
    mdc = m.detached_copy()
    r.append_model(mdc)

    # Build a model manager for this sub-model
    model_manager = mmtbx.model.manager(
      model_input=None,
      pdb_hierarchy=r,
      stop_for_unknowns=False,
      restraint_objects=restraint_objects,
      log=null_out())
    model_manager.add_crystal_symmetry_if_necessary()

    # Add and optimize hydrogens unless the caller asked to keep the input H.
    # raise_on_missing=False keeps this best-effort: residues without
    # restraints get no H instead of failing the whole kinemage.  The kinemage
    # path does not yet expose a neutron option.
    h_note = ""
    if not keep_hydrogens:
      try:
        model_manager = place_and_optimize_hydrogens(
          model_manager, do_flips=False, nuclear=False,
          keep_existing_H=False, raise_on_missing=False,
          optimize_his_protonation=True, log=null_out())
      except Exception as e:
        h_note = _probe_dots_note(["Hydrogens could not be added, "
          "so contact dots use the input atoms: %s" % str(e).strip()])
    else:
      model_manager.get_hierarchy().sort_atoms_in_place()
      model_manager.get_hierarchy().atoms().reset_serial()
    sections.append(_run_probe2_kinemage(model_manager,
      omit_unrestrained=omit_unrestrained, vdw_dots=vdw_dots) + h_note)
  if per_model:
    return sections
  return "".join(sections)

def make_probe_dots_from_model(model_manager, per_model=False,
                               approach="self", source_selection=None,
                               target_selection=None, vdw_dots=False,
                               processed=False, processed_master=None,
                               use_neutron_distances=False):
  """Generate probe dot kinemage output from an already-hydrogenated model.

  Like make_probe_dots() but skips reduce2 + Optimizer since the model
  already has hydrogens placed (e.g. from clashscore2).

  per_model=True returns one section per MODEL (labeled plain "self dots",
  for nesting in per-model groups); False returns the concatenated string
  with per-model labels ("self dots m1", ...) on multi-model files.

  approach, source_selection and target_selection pass through to probe2 and
  default to its previous behaviour. They let a caller skip contacts probe
  cannot interpret: with no restraints for a residue it has no bonds to
  exclude, so every intra-residue pair reads as a clash.
  processed=True says a single-model model_manager already has restraints made
  with probe2.getPdbInterpretationParams() (as clashscore2.processed_model has),
  so it is used as is, or copied when it has waters (probe2 adds Phantom
  Hydrogens to the model it runs on), instead of being interpreted again.
  processed_master does the same for each model of an ensemble, given its first
  model so processed (clashscore2.processed_master); a model whose atoms differ
  from it is interpreted as before.
  use_neutron_distances must match the setting a processed model was made with.
  """
  try:
    import mmtbx.model
    from libtbx.utils import null_out
  except ImportError:
    return ""

  hierarchy = model_manager.get_hierarchy()
  if processed and len(hierarchy.models()) == 1:
    from mmtbx.validation.clashscore2 import (
      _deep_copy_with_selection_support, _hierarchy_contains_waters)
    work = model_manager
    if _hierarchy_contains_waters(hierarchy):
      work = _deep_copy_with_selection_support(model_manager)
    section = _run_probe2_kinemage(
      work, approach=approach, source_selection=source_selection,
      target_selection=target_selection, vdw_dots=vdw_dots, processed=True,
      use_neutron_distances=use_neutron_distances)
    return [section] if per_model else section
  sections = []
  for i_mod, m in enumerate(hierarchy.models()):
    r = pdb.hierarchy.root()
    mdc = m.detached_copy()
    r.append_model(mdc)

    if processed_master is not None:
      from mmtbx.validation.clashscore2 import _hierarchy_contains_waters
      work = _master_with_atoms_of(processed_master, r,
                                   in_place=not _hierarchy_contains_waters(r))
      if work is not None:
        sections.append(_run_probe2_kinemage(
          work, approach=approach, source_selection=source_selection,
          target_selection=target_selection, vdw_dots=vdw_dots, processed=True,
          use_neutron_distances=use_neutron_distances))
        continue

    # Build a model manager for this sub-model, preserving restraint objects
    # (e.g. CCD restraints for element-stub-shadowed residues like AS)
    # so that probe2 gets correct bond topology.
    sub_model = mmtbx.model.manager(
      model_input=None,
      pdb_hierarchy=r,
      stop_for_unknowns=False,
      crystal_symmetry=model_manager.crystal_symmetry(),
      restraint_objects=model_manager.get_restraint_objects(),
      log=null_out())

    sections.append(_run_probe2_kinemage(
      sub_model, approach=approach, source_selection=source_selection,
      target_selection=target_selection, vdw_dots=vdw_dots,
      use_neutron_distances=use_neutron_distances))
  if per_model:
    return sections
  if len(sections) > 1:
    # Distinguish the buttons when all sections share one group.
    for i_mod, m in enumerate(hierarchy.models()):
      sections[i_mod] = sections[i_mod].replace(
        "@subgroup dominant {self dots}",
        "@subgroup dominant {self dots m%s}" % m.id.strip(), 1)
  return "".join(sections)


def cbeta_dev(outliers, chain_id=None):
  cbeta_out = "@subgroup {CB dev} dominant\n"
  cbeta_out += "@balllist {CB dev Ball} color= magenta master= {Cbeta dev}\n"
  for outlier in outliers :
    if (chain_id is None) or (chain_id == outlier.chain_id):
      cbeta_out += outlier.as_kinemage() + "\n"
  if len(cbeta_out.splitlines()) == 2:
    cbeta_out = ""
  return cbeta_out

def midpoint(p1, p2):
  mid = [0.0, 0.0, 0.0]
  mid[0] = (p1[0]+p2[0])/2
  mid[1] = (p1[1]+p2[1])/2
  mid[2] = (p1[2]+p2[2])/2
  return mid

def get_chain_color(index):
  chain_colors = ['white',
                  'yellowtint',
                  'peachtint',
                  'pinktint',
                  'lilactint',
                  'bluetint',
                  'greentint']
  return chain_colors[int(index) % len(chain_colors)]

def get_ions(ion_list):
  ion_txt = "@spherelist {het M} color= gray  radius= 0.5 nobutton master= {hets}\n"
  ion_txt += ion_list
  return ion_txt

def _get_prev_connection(prev_key_hash, prev_xyz_hash, altloc):
  """Look up a previous residue's key/xyz for backbone connection, falling
  back to the blank altloc if the current altloc is not found."""
  prev_key = prev_key_hash.get(altloc)
  prev_xyz = prev_xyz_hash.get(altloc)
  if prev_key is None:
    prev_key = prev_key_hash.get(' ')
    prev_xyz = prev_xyz_hash.get(' ')
  return prev_key, prev_xyz

def backbone_linked_pairs(hierarchy):
  """Set of (chain memory_id, resid, next resid) for residues joined in the
  backbone, from the linked-residue generators ramalyze and omegalyze use: by
  C-N / O3'-P distance, or CA-CA for CA-only chains, never by numbering.
  Keyed by the conformer's chain: selected hierarchies share atoms with their
  source, so atom.parent() can point outside this hierarchy."""
  from mmtbx.conformation_dependent_library import (
    generate_protein_fragments, generate_dna_rna_fragments)
  pairs = set()
  for fragments in [
      generate_protein_fragments(hierarchy, geometry=None, length=2,
        backbone_only=False, include_non_standard_peptides=True,
        include_d_amino_acids=True, allow_poly_ca=True),
      generate_dna_rna_fragments(hierarchy, geometry=None, length=2,
        include_non_standard_bases=True)]:
    for pair in fragments:
      chain = pair[1].parent().parent()
      pairs.add((chain.memory_id(), pair[0].resid(), pair[1].resid()))
  return pairs

def _track_amino_acid_atom(atom, key, altloc, linked,
                           cur_C_xyz, cur_C_key, cur_CA_xyz, cur_CA_key,
                           prev_C_key, prev_C_xyz, prev_CA_key, prev_CA_xyz,
                           mc_parts, ca_parts):
  """Track backbone atoms (C, CA, N) for amino acids and add inter-residue
  connections to mc_parts and ca_parts lists when linked to the previous
  residue."""
  if atom.name == ' C  ':
    cur_C_xyz[altloc] = atom.xyz
    cur_C_key[altloc] = key
  if atom.name == ' CA ':
    cur_CA_xyz[altloc] = atom.xyz
    cur_CA_key[altloc] = key
    if linked and len(prev_CA_key) > 0 and len(prev_CA_xyz) > 0:
      prev_key, prev_xyz = _get_prev_connection(prev_CA_key, prev_CA_xyz, altloc)
      if prev_key is not None:
        ca_parts.append(kin_vec(prev_key, prev_xyz, key, atom.xyz))
  if atom.name == ' N  ':
    if linked and len(prev_C_key) > 0 and len(prev_C_xyz) > 0:
      prev_key, prev_xyz = _get_prev_connection(prev_C_key, prev_C_xyz, altloc)
      if prev_key is not None:
        mc_parts.append(kin_vec(prev_key, prev_xyz, key, atom.xyz))

def _track_rna_dna_atom(atom, key, altloc, rg_index, linked,
                        cur_O3_xyz, cur_O3_key,
                        prev_O3_key, prev_O3_xyz,
                        p_hash_key, p_hash_xyz,
                        c1_hash_key, c1_hash_xyz,
                        c4_hash_key, c4_hash_xyz,
                        mc_parts):
  """Track backbone atoms for RNA/DNA and add O3'-P connections.  The P, C1'
  and C4' hashes are keyed by rg_index, the residue group's position in the
  chain (residue numbers repeat across insertion codes)."""
  if atom.name == " O3'":
    cur_O3_xyz[altloc] = atom.xyz
    cur_O3_key[altloc] = key
  elif atom.name == ' P  ':
    if linked and len(prev_O3_key) > 0 and len(prev_O3_xyz) > 0:
      prev_key, prev_xyz = _get_prev_connection(prev_O3_key, prev_O3_xyz, altloc)
      if prev_key is not None:
        mc_parts.append(kin_vec(prev_key, prev_xyz, key, atom.xyz))
    p_hash_key[rg_index] = key
    p_hash_xyz[rg_index] = atom.xyz
  elif atom.name == " C1'":
    c1_hash_key[rg_index] = key
    c1_hash_xyz[rg_index] = atom.xyz
  elif atom.name == " C4'":
    c4_hash_key[rg_index] = key
    c4_hash_xyz[rg_index] = atom.xyz

def _draw_rna_virtual_backbone(rg_index, linked, p_hash_key, p_hash_xyz,
                               c1_hash_key, c1_hash_xyz,
                               c4_hash_key, c4_hash_xyz):
  """Generate virtual backbone vectors for RNA/DNA residues (C4'->P->C4'->C1')."""
  vbb = ""
  i = rg_index
  # C4'(prev) -> P(cur)
  if linked and (i - 1) in c4_hash_key and i in p_hash_key:
    vbb += kin_vec(c4_hash_key[i-1], c4_hash_xyz[i-1],
                   p_hash_key[i], p_hash_xyz[i])
  # P(cur) -> C4'(cur)
  if i in p_hash_key and i in c4_hash_key:
    vbb += kin_vec(p_hash_key[i], p_hash_xyz[i],
                   c4_hash_key[i], c4_hash_xyz[i])
  # C4'(cur) -> C1'(cur)
  if i in c4_hash_key and i in c1_hash_key:
    vbb += kin_vec(c4_hash_key[i], c4_hash_xyz[i],
                   c1_hash_key[i], c1_hash_xyz[i])
  return vbb

def _draw_residue_bonds(residue, bond_hash, i_seq_name_hash, key_hash,
                        xyz_hash, het_hash, iseq_altloc, altloc,
                        mc_atoms, show_hydrogen, drawn_bonds):
  """Draw bonds for a residue, sorting them into the appropriate kin lists.

  Returns a dict with keys: mc, sc, mc_h, sc_h, het, het_h for the
  kinemage vectors generated."""
  result = {'mc': '', 'sc': '', 'mc_h': '', 'sc_h': '', 'het': '', 'het_h': ''}
  res_class = common_residue_names_get_class(residue.resname)
  for atom in residue.atoms():
    cur_bonds = bond_hash.get(atom.i_seq)
    if cur_bonds is None:
      continue
    for bond in cur_bonds:
      info_1 = i_seq_name_hash.get(atom.i_seq)
      atom_1 = info_1['name'].strip() if info_1 is not None else None
      info_2 = i_seq_name_hash.get(bond)
      atom_2 = info_2['name'].strip() if info_2 is not None else None
      if atom_1 is None or atom_2 is None:
        continue
      # handle altlocs
      if key_hash.get(atom_1) is None or key_hash.get(atom_2) is None:
        continue
      drawn_key = key_hash[atom_1]+key_hash[atom_2]
      if drawn_key in drawn_bonds:
        continue
      altloc_2 = iseq_altloc.get(bond)
      if altloc_2 != altloc and altloc_2 != '':
        continue
      is_hydrogen = (atom_1.startswith('H') or atom_2.startswith('H') or
                     atom_1.startswith('D') or atom_2.startswith('D'))
      if res_class in ("common_amino_acid", "common_rna_dna"):
        if atom_1 in mc_atoms and atom_2 in mc_atoms:
          # Skip inter-residue bonds handled separately (C-N, O3'-P)
          if not ((atom_1 == "C" and atom_2 == "N") or
                  (atom_1 == "O3'" and atom_2 == "P")):
            result['mc'] += kin_vec(key_hash[atom_1], xyz_hash[atom_1],
                                    key_hash[atom_2], xyz_hash[atom_2])
        elif is_hydrogen:
          if show_hydrogen:
            if atom_1 in mc_atoms or atom_2 in mc_atoms:
              result['mc_h'] += kin_vec(key_hash[atom_1], xyz_hash[atom_1],
                                        key_hash[atom_2], xyz_hash[atom_2])
            else:
              result['sc_h'] += kin_vec(key_hash[atom_1], xyz_hash[atom_1],
                                        key_hash[atom_2], xyz_hash[atom_2])
        else:
          result['sc'] += kin_vec(key_hash[atom_1], xyz_hash[atom_1],
                                  key_hash[atom_2], xyz_hash[atom_2])
        drawn_bonds.append(drawn_key)
      else:
        # Het/ligand bonds (covers 'other', 'common_small_molecule',
        # 'common_saccharide', and any other non-polymer classes)
        if is_hydrogen:
          if show_hydrogen and atom_1 in het_hash and atom_2 in het_hash:
            result['het_h'] += kin_vec(het_hash[atom_1][0], het_hash[atom_1][1],
                                       het_hash[atom_2][0], het_hash[atom_2][1])
        else:
          if atom_1 in het_hash and atom_2 in het_hash:
            result['het'] += kin_vec(het_hash[atom_1][0], het_hash[atom_1][1],
                                     het_hash[atom_2][0], het_hash[atom_2][1])
  return result

def get_kin_lots(chain, bond_hash, i_seq_name_hash, pdbID=None, index=0,
                 show_hydrogen=True, ss_bonds=None, sites_cart=None,
                 linked_pairs=None):
  """linked_pairs: backbone_linked_pairs() of the chain's hierarchy, computed
  here for this chain alone if not given."""
  if linked_pairs is None:
    # From a copy re-keyed to this chain: works for a detached chain, and
    # per-chain callers (cablam) do not rescan the whole structure.
    root = pdb.hierarchy.root()
    root.append_model(pdb.hierarchy.model())
    root.models()[0].append_chain(chain.detached_copy())
    linked_pairs = set((chain.memory_id(), prev, cur)
      for _, prev, cur in backbone_linked_pairs(root))
  mc_atoms = ["N", "CA", "C", "O", "OXT",
              "P", "OP1", "OP2", "OP3", "O5'", "C5'", "C4'", "O4'", "C1'",
              "C3'", "O3'", "C2'", "O2'"]
  kin_out = ""
  color = get_chain_color(index)
  mc_veclist = "@vectorlist {mc} color= %s  master= {mainchain}\n" % color
  sc_veclist = "@vectorlist {sc} color= cyan  master= {sidechain}\n"
  ca_trace = "@vectorlist {Calphas} color= %s master= {Calphas}\n" % color
  virtual_bb = "@vectorlist {Virtual BB} color= %s  off   master= {Virtual BB}\n" % color
  water_list = "@balllist {water O} color= peachtint  radius= 0.15  master= {water}\n"
  hets = "@vectorlist {het} color= pink  master= {hets}\n"
  het_h = "@vectorlist {ht H} color= gray  nobutton master= {hets} master= {H's}\n"
  mc_h_veclist = ""
  sc_h_veclist = ""
  if show_hydrogen:
    mc_h_veclist = \
      "@vectorlist {mc H} color= gray nobutton master= {mainchain} master= {H's}\n"
    sc_h_veclist = \
      "@vectorlist {sc H} color= gray nobutton master= {sidechain} master= {H's}\n"
  ion_list = ""
  prev_rg = None
  prev_C_xyz = {}
  prev_C_key = {}
  prev_CA_xyz = {}
  prev_CA_key = {}
  prev_O3_xyz = {}
  prev_O3_key = {}
  p_hash_key = {}
  p_hash_xyz = {}
  c1_hash_key = {}
  c1_hash_xyz = {}
  c4_hash_key = {}
  c4_hash_xyz = {}
  drawn_bonds = []

  for rg_index, residue_group in enumerate(chain.residue_groups()):
    linked = prev_rg is not None and (chain.memory_id(), prev_rg.resid(),
      residue_group.resid()) in linked_pairs
    altloc_hash = {}
    iseq_altloc = {}
    cur_C_xyz = {}
    cur_C_key = {}
    cur_CA_xyz = {}
    cur_CA_key = {}
    cur_O3_xyz = {}
    cur_O3_key = {}
    for atom_group in residue_group.atom_groups():
      ag_altloc = atom_group.altloc
      for atom in atom_group.atoms():
        if altloc_hash.get(atom.name.strip()) is None:
          altloc_hash[atom.name.strip()] = []
        altloc_hash[atom.name.strip()].append(ag_altloc)
        iseq_altloc[atom.i_seq] = ag_altloc
    for conformer in residue_group.conformers():
      for residue in conformer.residues():
        key_hash = {}
        xyz_hash = {}
        het_hash = {}
        altloc = conformer.altloc
        if altloc == '':
          altloc = ' '
        for atom in residue.atoms():
          cur_altlocs = altloc_hash.get(atom.name.strip())
          if cur_altlocs == ['']:
            cur_altloc = ' '
          elif altloc in cur_altlocs:
            cur_altloc = altloc
          else:
            cur_altloc = ' '
          key = "%s%s%s %s%s  B%.2f %s" % (
                atom.name.lower(),
                cur_altloc.lower(),
                residue.resname.lower(),
                chain.id,
                residue_group.resid(),
                atom.b,
                pdbID)
          key_hash[atom.name.strip()] = key
          xyz_hash[atom.name.strip()] = atom.xyz
          res_class = common_residue_names_get_class(residue.resname)
          if res_class == "common_amino_acid":
            mc_parts = []
            ca_parts = []
            _track_amino_acid_atom(
              atom, key, altloc, linked,
              cur_C_xyz, cur_C_key, cur_CA_xyz, cur_CA_key,
              prev_C_key, prev_C_xyz, prev_CA_key, prev_CA_xyz,
              mc_parts, ca_parts)
            for part in mc_parts:
              mc_veclist += part
            for part in ca_parts:
              ca_trace += part
          elif res_class == "common_rna_dna":
            mc_parts = []
            _track_rna_dna_atom(
              atom, key, altloc, rg_index, linked,
              cur_O3_xyz, cur_O3_key,
              prev_O3_key, prev_O3_xyz,
              p_hash_key, p_hash_xyz,
              c1_hash_key, c1_hash_xyz,
              c4_hash_key, c4_hash_xyz,
              mc_parts)
            for part in mc_parts:
              mc_veclist += part
          elif res_class == "common_element":
            ion_list += "{%s} %.3f %.3f %.3f\n" % (
              key, atom.xyz[0], atom.xyz[1], atom.xyz[2])
          elif res_class == "common_water":
            if atom.name == ' O  ':
              water_list += "{%s} P %.3f %.3f %.3f\n" % (
                key, atom.xyz[0], atom.xyz[1], atom.xyz[2])
          elif len(residue.atoms()) == 1:
            # Single-atom non-polymer residue (e.g., lone S from SO4,
            # unknown ligand with one atom) — draw as a sphere
            ion_list += "{%s} %.3f %.3f %.3f\n" % (
              key, atom.xyz[0], atom.xyz[1], atom.xyz[2])
          else:
            het_hash[atom.name.strip()] = [key, atom.xyz]

        # Virtual backbone for RNA/DNA
        if common_residue_names_get_class(residue.resname) == "common_rna_dna":
          virtual_bb += _draw_rna_virtual_backbone(
            rg_index, linked, p_hash_key, p_hash_xyz,
            c1_hash_key, c1_hash_xyz, c4_hash_key, c4_hash_xyz)

        # Draw bonds
        bond_result = _draw_residue_bonds(
          residue, bond_hash, i_seq_name_hash, key_hash,
          xyz_hash, het_hash, iseq_altloc, altloc,
          mc_atoms, show_hydrogen, drawn_bonds)
        mc_veclist += bond_result['mc']
        sc_veclist += bond_result['sc']
        mc_h_veclist += bond_result['mc_h']
        sc_h_veclist += bond_result['sc_h']
        hets += bond_result['het']
        het_h += bond_result['het_h']

    prev_CA_xyz = cur_CA_xyz
    prev_CA_key = cur_CA_key
    prev_C_xyz = cur_C_xyz
    prev_C_key = cur_C_key
    prev_rg = residue_group
    prev_O3_key = cur_O3_key
    prev_O3_xyz = cur_O3_xyz

  ion_kin = None
  if len(ion_list) > 1:
    ion_kin = get_ions(ion_list)

  # Only include non-empty lists
  if len(mc_veclist.splitlines()) > 1:
    kin_out += mc_veclist
  if len(mc_h_veclist.splitlines()) > 1:
    kin_out += mc_h_veclist
  if len(ca_trace.splitlines()) > 1:
    kin_out += ca_trace
  if len(sc_veclist.splitlines()) > 1:
    kin_out += sc_veclist
  if len(sc_h_veclist.splitlines()) > 1:
    kin_out += sc_h_veclist
  # Draw disulfide bonds for this chain
  if ss_bonds and sites_cart is not None:
    ss_veclist = "@vectorlist {SS} color= yellow  master= {sidechain}\n"
    # Collect i_seqs involved in SS bonds for this chain
    ss_i_seqs = set()
    for i_seq_0, i_seq_1 in ss_bonds:
      info_0 = i_seq_name_hash.get(i_seq_0)
      if info_0 is not None and info_0['chain_id'] == chain.id:
        ss_i_seqs.add(i_seq_0)
        ss_i_seqs.add(i_seq_1)
    # Build B-factor lookup for just the SS atoms we need
    b_hash = {}
    if ss_i_seqs:
      for atom in chain.parent().parent().atoms():
        if atom.i_seq in ss_i_seqs:
          b_hash[atom.i_seq] = atom.b
    def _ss_key(info, i_seq):
      return "%s%s%s %s%s%s  B%.2f %s" % (
        info['name'].lower(), info['altloc'].lower(), info['resname'].lower(),
        info['chain_id'], info['resseq'], info['icode'],
        b_hash.get(i_seq, 0.0), pdbID)
    for i_seq_0, i_seq_1 in ss_bonds:
      info_0 = i_seq_name_hash.get(i_seq_0)
      info_1 = i_seq_name_hash.get(i_seq_1)
      if info_0 is None or info_1 is None:
        continue
      # Only draw when the first atom belongs to this chain (avoid duplicates)
      if info_0['chain_id'] != chain.id:
        continue
      key_0 = _ss_key(info_0, i_seq_0)
      key_1 = _ss_key(info_1, i_seq_1)
      ss_veclist += kin_vec(key_0, sites_cart[i_seq_0],
                            key_1, sites_cart[i_seq_1])
    if len(ss_veclist.splitlines()) > 1:
      kin_out += ss_veclist
  if len(water_list.splitlines()) > 1:
    kin_out += water_list
  if len(virtual_bb.splitlines()) > 1:
    kin_out += virtual_bb
  if len(hets.splitlines()) > 1:
    kin_out += hets
  if ion_kin is not None:
    kin_out += ion_kin
  if len(het_h.splitlines()) > 1:
    kin_out += het_h
  return kin_out

def get_default_header():
  header = """
@kinemage 1
@onewidth
@1viewid {Overview}
@master {mainchain} indent
@master {Calphas} indent
@master {Virtual BB} indent
@master {sidechain} indent
@master {H's} indent
@pointmaster 'H' {H's}
@master {water} indent
@master {protein ribbon} indent
@master {NA ribbon} indent
"""
  return header

def get_footer(vdw_dots=False):
  """vdw_dots: the kinemage holds vdW contact dots, to be switched off."""
  footer = """
@master {mainchain} off
@master {sidechain} off
@master {H's} off
@master {water} off
@master {Rota outliers} on
@master {Rama outliers} on
@master {Calphas} on
@master {Virtual BB} on
@master {small overlap} off
@master {H-bond} off
%s@master {length dev} on
@master {angle dev} on
@master {Cbeta dev} on
@master {base-P perp} on
@master {hets} on
@master {protein ribbon} off
@master {NA ribbon} off
""" % ("@master {vdw contact} off\n" if vdw_dots else "")
  return footer

def get_altid_controls(hierarchy):
  #print hierarchy.get_conformer_indices()
  #STOP()
  altids = []
  altid_controls = ""
  txt = "@pointmaster 'a' {alta} on"
  for model in hierarchy.models():
    for chain in model.chains():
      for conformer in chain.conformers():
        altloc = conformer.altloc
        if altloc not in altids and altloc != '':
          altids.append(altloc)
  for i, altid in enumerate(altids):
    altid_controls += "@pointmaster '%s' {alt%s} " % (altid.lower(),
                                                      altid.lower())
    if i == 0:
      altid_controls += "on\n"
    else:
      altid_controls += "off\n"
  return altid_controls

def _build_ss_bond_list(bond_proxies, i_seq_name_hash):
  """Find disulfide bonds (CYS SG-SG pairs) from geometry restraints.

  Returns a list of (i_seq_0, i_seq_1) tuples for each SS bond."""
  ss_bonds = []
  for bp in bond_proxies.simple:
    info_0 = i_seq_name_hash.get(bp.i_seqs[0])
    info_1 = i_seq_name_hash.get(bp.i_seqs[1])
    if info_0 is None or info_1 is None:
      continue
    if (info_0['name'].strip() == "SG" and info_1['name'].strip() == "SG" and
        info_0['resname'].strip() == "CYS" and info_1['resname'].strip() == "CYS"):
      ss_bonds.append((bp.i_seqs[0], bp.i_seqs[1]))
  return ss_bonds

def _same_residue(info_a, info_b):
  """Check whether two atom info dicts belong to the same residue."""
  return (info_a['chain_id'] == info_b['chain_id'] and
          info_a['resseq'] == info_b['resseq'] and
          info_a['icode'] == info_b['icode'])

def _build_bond_hash(bond_proxies, i_seq_name_hash):
  """Build a hash mapping atom i_seq to bonded atom i_seqs within the same
  residue. Shared by make_multikin and export_molprobity_result_as_kinemage."""
  quick_bond_hash = {}
  for bp in bond_proxies.simple:
    if _same_residue(i_seq_name_hash[bp.i_seqs[0]],
                     i_seq_name_hash[bp.i_seqs[1]]):
      if quick_bond_hash.get(bp.i_seqs[0]) is None:
        quick_bond_hash[bp.i_seqs[0]] = []
      quick_bond_hash[bp.i_seqs[0]].append(bp.i_seqs[1])
  return quick_bond_hash

def _build_kinemage(hierarchy, bond_hash, i_seq_name_hash, pdbID,
                    rot_outliers, rama_result, cb_result,
                    restraints_result, keep_hydrogens,
                    omega_result=None, rna_puckers_result=None,
                    suite_result=None,
                    cablam_result=None,
                    probe_dots_kin=None,
                    ss_bonds=None, sites_cart=None,
                    ss_annotation=None,
                    include_cablam_wheels=False,
                    plain_coils=False):
  """Shared logic for building the kinemage string.

  Args:
    hierarchy: PDB hierarchy
    bond_hash: mapping of atom i_seq to bonded i_seqs (from _build_bond_hash)
    i_seq_name_hash: mapping of i_seq to a dict of atom label fields
      (name/altloc/resname/chain_id/resseq/icode, from build_name_hash)
    pdbID: structure identifier string
    rot_outliers: rotalyze result object
    rama_result: ramalyze result object
    cb_result: cbetadev result object
    restraints_result: mmtbx.validation.restraints.combined result object
    keep_hydrogens: whether to keep hydrogens for probe dots
    omega_result: omegalyze result object, or None (computed on-the-fly if None)
    rna_puckers_result: rna_puckers result object, or None
    suite_result: suitealyze result object, or None
    cablam_result: cablamalyze result object, or None
    probe_dots_kin: pre-computed probe dots kinemage string, or None.
      If provided, this is used instead of calling make_probe_dots().
      Pass "" to suppress probe dots entirely.
    ss_bonds: list of (i_seq_0, i_seq_1) tuples for disulfide bonds
    sites_cart: Cartesian coordinates for all atoms
    ss_annotation: iotbx.pdb.secondary_structure.annotation object, or None
    include_cablam_wheels: when True, include the cablam peptide-plane score
      wheels (purple/magenta triangle wedges with a deadblack outline) in
      addition to the cablam outlier line markup. Defaults to False; the
      wheels are noisy in a multicrit viewer. Ignored when cablam_result is
      None. Does not affect direct callers of cablamalyze.as_kinemage.
    plain_coils: when True, skip the rear deadblack halo drawn behind each
      colored coil ribbon list (passed through as do_plain_coils to
      generate_chain_ribbons). Defaults to False (halo drawn).
  """
  kin_out = get_default_header()
  altid_controls = get_altid_controls(hierarchy=hierarchy)
  if altid_controls != "":
    kin_out += altid_controls
  kin_out += "@group {%s} dominant animate\n" % pdbID
  body, dummy_counter, dummy_ribbon_counter = _build_group_body(
      hierarchy=hierarchy, bond_hash=bond_hash,
      i_seq_name_hash=i_seq_name_hash, pdbID=pdbID,
      rot_outliers=rot_outliers, rama_result=rama_result, cb_result=cb_result,
      restraints_result=restraints_result, keep_hydrogens=keep_hydrogens,
      omega_result=omega_result, rna_puckers_result=rna_puckers_result,
      suite_result=suite_result, cablam_result=cablam_result,
      probe_dots_kin=probe_dots_kin, ss_bonds=ss_bonds, sites_cart=sites_cart,
      ss_annotation=ss_annotation,
      include_cablam_wheels=include_cablam_wheels, plain_coils=plain_coils)
  kin_out += body
  kin_out += get_footer(vdw_dots="master={vdw contact}" in kin_out)
  return kin_out

def _build_group_body(hierarchy, bond_hash, i_seq_name_hash, pdbID,
                      rot_outliers, rama_result, cb_result,
                      restraints_result, keep_hydrogens,
                      omega_result=None, rna_puckers_result=None,
                      suite_result=None,
                      cablam_result=None,
                      probe_dots_kin=None,
                      ss_bonds=None, sites_cart=None,
                      ss_annotation=None,
                      include_cablam_wheels=False,
                      plain_coils=False,
                      counter_start=0,
                      ribbon_counter_start=0):
  """Emit one kinemage group's contents (sticks, markup, ribbons, dots):
  everything between a "@group" line and the footer.  counter_start /
  ribbon_counter_start seed the color rotations so per-model groups keep the
  single-group color progression.  Returns (text, counter, ribbon_counter)."""
  kin_out = ""
  initiated_chains = []
  validated_chains = []
  counter = counter_start
  ribbon_counter = ribbon_counter_start
  linked_pairs = backbone_linked_pairs(hierarchy)
  for model in hierarchy.models():
    for chain in model.chains():
      if chain.id not in initiated_chains:
        kin_out += "@subgroup {%s} dominant master= {chain %s}\n" % (
                  pdbID,
                  chain.id)
        initiated_chains.append(chain.id)
      kin_out += get_kin_lots(chain=chain,
                              bond_hash=bond_hash,
                              i_seq_name_hash=i_seq_name_hash,
                              pdbID=pdbID,
                              index=counter,
                              ss_bonds=ss_bonds,
                              sites_cart=sites_cart,
                              linked_pairs=linked_pairs)
      # Validation overlays filter by chain_id, so they only need to be
      # emitted once per unique chain ID (not once per chain segment).
      if chain.id not in validated_chains:
        if (chain.is_protein()):
          kin_out += rot_outliers.as_kinemage(chain_id=chain.id,
            pdb_hierarchy=hierarchy)
          kin_out += rama_result.as_kinemage(chain_id=chain.id)
        kin_out += restraints_result.as_kinemage(chain_id=chain.id)
        if (chain.is_protein()):
          kin_out += cb_result.as_kinemage(chain_id=chain.id)
        if rna_puckers_result is not None:
          kin_out += rna_puckers_result.as_kinemage(chain_id=chain.id,
            pdb_hierarchy=hierarchy)
        validated_chains.append(chain.id)
      counter += 1
  if suite_result is not None:
    # as_kinemage_markup() returns a non-newline-terminated block; add the
    # trailing newline so the following section's @subgroup starts on its own
    # line (otherwise it is glued to the last suite point on RNA models).
    kin_out += suite_result.as_kinemage_markup() + "\n"
  if omega_result is not None:
    kin_out += omega_result.as_kinemage()
  else:
    kin_out += omegalyze.omegalyze(pdb_hierarchy=hierarchy,nontrans_only=True,
      out=None,quiet=False).as_kinemage()
  if cablam_result is not None:
    # Suppress self.out write for assembled kinemage; use returned string only
    saved_out = cablam_result.out
    cablam_result.out = None
    kin_out += cablam_result.as_kinemage(include_wheels=include_cablam_wheels)
    cablam_result.out = saved_out
  # Ribbon rendering (off by default via footer master toggle)
  try:
    from mmtbx.kinemage.ribbon_rendering import (
        build_secondary_structure_map, consolidate_sheets,
        generate_chain_ribbons)
    from mmtbx.kinemage.ribbons import chain_has_DNA, chain_has_RNA

    ss_map = build_secondary_structure_map(hierarchy, annotation=ss_annotation)
    consolidate_sheets(ss_map)

    ribbon_kin = ""
    for model in hierarchy.models():
      has_dna = any(chain_has_DNA(c) for c in model.chains())
      has_rna = any(chain_has_RNA(c) for c in model.chains())
      for chain in model.chains():
        chain_color = get_chain_color(ribbon_counter)
        ribbon_kin += generate_chain_ribbons(
            chain=chain, secondary_structure=ss_map,
            chain_id=chain.id, chain_color=chain_color,
            has_dna=has_dna, has_rna=has_rna,
            do_plain_coils=plain_coils)
        ribbon_counter += 1

    if ribbon_kin:
      kin_out += ribbon_kin
  except Exception as e:
    import sys
    print("Warning: ribbon rendering failed: %s" % str(e), file=sys.stderr)
  if probe_dots_kin is not None:
    kin_out += probe_dots_kin
  else:
    kin_out += make_probe_dots(hierarchy=hierarchy, keep_hydrogens=keep_hydrogens)
  return kin_out, counter, ribbon_counter

def _build_multimodel_kinemage(model, pdbID, ss_annotation, probe_dots_kin,
                               keep_hydrogens, include_cablam_wheels,
                               plain_coils, vdw_dots=False,
                               processed_master=None, results_by_model=None):
  """One animatable group per MODEL ("@group {mN pdbID} dominant animate"),
  each with that model's sticks, markup, ribbons, and dots.  Each model is
  interpreted and validated separately (correct for superimposed ensembles,
  and linear in the model count), except that processed_master stands in for
  interpreting a model whose atoms match it and whose names are IUPAC for
  every symmetric pair, and results_by_model ({model id: validator results,
  keyed as build_kinemage_from_model's arguments}) for running the validators
  it holds.  processed_master is not changed: a copy of it carries the atoms
  of each such MODEL.  A MODEL whose atoms match it and whose names are not
  IUPAC is interpreted with the master's parameters (_for_the_kinemage())
  and its restraint objects (the model's if the master has none), every
  other MODEL with the defaults and the model's restraint objects.  An edit
  in these parameters that selects an atom of an exchanged pair by name
  (name CD1) then means the atom that has this name after the renaming.
  The checks use IUPAC names;
  drawing, marks and dots have the names of the file
  (_with_names_of_the_file())."""
  import mmtbx.model
  from libtbx.utils import null_out
  from mmtbx.hydrogens import reduce_hydrogen
  hierarchy = model.get_hierarchy()
  n_models = len(hierarchy.models())

  # Per-model probe dots sections.
  if probe_dots_kin is None:
    dots_sections = make_probe_dots_from_model(model, per_model=True,
                                               vdw_dots=vdw_dots)
  elif isinstance(probe_dots_kin, (list, tuple)):
    dots_sections = list(probe_dots_kin)
  elif probe_dots_kin == "":
    dots_sections = [""] * n_models
  else:
    # Legacy concatenated string: split at probe2 caption headers and strip
    # the per-model labels, since sections nest in per-model groups now.
    import re
    parts = [s for s in re.split(r'(?m)(?=^@caption)', probe_dots_kin) if s]
    if len(parts) == n_models:
      dots_sections = parts
      for i_mod, m in enumerate(hierarchy.models()):
        dots_sections[i_mod] = dots_sections[i_mod].replace(
          "@subgroup dominant {self dots m%s}" % m.id.strip(),
          "@subgroup dominant {self dots}", 1)
    else:
      # Unattributable text: emit groups without dots, append it at the end.
      dots_sections = None
  if dots_sections is not None and len(dots_sections) != n_models:
    dots_sections = None

  # IUPAC names for the checks; the deposited names, as on probe2's dots,
  # are put back for drawing and labels.
  p = _for_the_kinemage(
    mmtbx.model.manager.get_default_pdb_interpretation_params(), True)
  master = master_params = None
  if processed_master is not None:
    # one private copy for all MODELs: the caller's master is not written into
    from mmtbx.validation.clashscore2 import _deep_copy_with_selection_support
    master = _deep_copy_with_selection_support(processed_master)
    master_params = _for_the_kinemage(copy.deepcopy(
      processed_master.get_current_pdb_interpretation_params()), True)

  kin_out = get_default_header()
  altid_controls = get_altid_controls(hierarchy=hierarchy)
  if altid_controls != "":
    kin_out += altid_controls
  counter = 0
  ribbon_counter = 0
  for i_mod, m in enumerate(hierarchy.models()):
    r = pdb.hierarchy.root()
    r.append_model(m.detached_copy())
    sub = None
    sites_before = None
    matched = None
    if master is not None:
      # Nothing here changes the model, so the copy is reused in place.
      matched = _master_with_atoms_of(master, r, in_place=True)
    if matched is not None and not _names_are_not_iupac(r):
      # Its restraints go by the names, which are IUPAC in this model.
      sub = matched
    if sub is None:
      sites_before = reduce_hydrogen.atom_group_sites(r)
      # the same atoms as the master: with its dictionaries and settings
      objects = model.get_restraint_objects()
      if matched is not None and processed_master.get_restraint_objects():
        objects = processed_master.get_restraint_objects()
      sub = mmtbx.model.manager(
        model_input       = None,
        pdb_hierarchy     = r,
        stop_for_unknowns = False,
        crystal_symmetry  = model.crystal_symmetry(),
        restraint_objects = objects,
        log               = null_out())
      sub.process(make_restraints=True, pdb_interpretation_params=
        p if matched is None else master_params)
    sub_h = sub.get_hierarchy()
    geometry = sub.get_restraints_manager().geometry
    display = _with_names_of_the_file(sub_h, sites_before)

    i_seq_name_hash = build_name_hash(pdb_hierarchy=display)
    sites_cart = sub_h.atoms().extract_xyz()
    flags = geometry_restraints.flags.flags(default=True, nonbonded=False)
    pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
    bond_hash = _build_bond_hash(pair_proxies.bond_proxies, i_seq_name_hash)
    ss_bonds = _build_ss_bond_list(pair_proxies.bond_proxies, i_seq_name_hash)

    has_protein = any(chain.is_protein()
                      for mdl in sub_h.models() for chain in mdl.chains())
    has_rna = any(chain.is_na()
                  for mdl in sub_h.models() for chain in mdl.chains())
    given = (results_by_model or {}).get(m.id.strip(), {})
    def result(name, run):
      return given[name] if given.get(name) is not None else run()
    rot_outliers = result("rot_outliers",
      lambda: rotalyze(pdb_hierarchy=sub_h, outliers_only=True))
    rama_result = result("rama_result",
      lambda: ramalyze(pdb_hierarchy=sub_h, outliers_only=True))
    cb_result = result("cb_result",
      lambda: cbetadev(pdb_hierarchy=sub_h, outliers_only=True))
    omega_result = result("omega_result", lambda: omegalyze.omegalyze(
        pdb_hierarchy=sub_h, nontrans_only=True, out=None, quiet=True))
    cablam_result = None
    if has_protein:
      from mmtbx.validation.cablam import cablamalyze
      cablam_result = result("cablam_result", lambda: cablamalyze(
          pdb_hierarchy=sub_h, outliers_only=True, out=null_out(), quiet=True))
    rna_puckers_result = None
    suite_result = None
    if has_rna:
      rna_puckers_result = result("rna_puckers_result",
        lambda: rna_validate.rna_puckers(pdb_hierarchy=sub_h))
      from mmtbx.suitename.suitealyze import suitealyze
      suite_result = result("suite_result",
        lambda: suitealyze(pdb_hierarchy=sub_h, outliers_only=True))
    from mmtbx.validation.restraints import combined as _restraints_combined
    # the sites and the restraints of the interpreted model, the labels of
    # the display copy
    restraints_result = result("restraints_result", lambda: _restraints_combined(
        pdb_hierarchy=display,
        xray_structure=sub.get_xray_structure(),
        geometry_restraints_manager=geometry,
        ignore_hd=True,
        outliers_only=True))

    model_label = m.id.strip()
    if len(model_label) == 0:
      model_label = str(i_mod + 1)
    kin_out += "@group {m%s %s} dominant animate\n" % (model_label, pdbID)
    dots = dots_sections[i_mod] if dots_sections is not None else ""
    body, counter, ribbon_counter = _build_group_body(
        hierarchy=display, bond_hash=bond_hash,
        i_seq_name_hash=i_seq_name_hash, pdbID=pdbID,
        rot_outliers=rot_outliers, rama_result=rama_result,
        cb_result=cb_result, restraints_result=restraints_result,
        keep_hydrogens=keep_hydrogens, omega_result=omega_result,
        rna_puckers_result=rna_puckers_result, suite_result=suite_result,
        cablam_result=cablam_result, probe_dots_kin=dots,
        ss_bonds=ss_bonds, sites_cart=sites_cart,
        ss_annotation=ss_annotation,
        include_cablam_wheels=include_cablam_wheels,
        plain_coils=plain_coils,
        counter_start=counter, ribbon_counter_start=ribbon_counter)
    kin_out += body
  if dots_sections is None and isinstance(probe_dots_kin, str):
    kin_out += probe_dots_kin
  kin_out += get_footer(vdw_dots="master={vdw contact}" in kin_out)
  return kin_out

def build_kinemage_from_model(
    model,
    pdbID="PDB",
    rot_outliers=None,
    rama_result=None,
    cb_result=None,
    restraints_result=None,
    omega_result=None,
    rna_puckers_result=None,
    suite_result=None,
    cablam_result=None,
    ss_annotation=None,
    probe_dots_kin=None,
    keep_hydrogens=False,
    include_cablam_wheels=False,
    plain_coils=False,
    vdw_dots=False,
    processed_master=None,
    results_by_model=None):
  """High-level kinemage builder that takes an mmtbx.model.manager.

  Encapsulates the i_seq_name_hash / bond_hash / ss_bonds / sites_cart plumbing
  that _build_kinemage requires. Callers may inject already-run validator
  results, a pre-computed secondary-structure annotation, and pre-computed
  probe dots to avoid duplicated work.

  Args:
    model: mmtbx.model.manager. If it has no restraints manager, one will be
      attached via .process(make_restraints=True), with a copy of the
      parameters the model has and what _for_the_kinemage() sets (the
      switches that let a model through, flip_symmetric_amino_acids off).
      The atom names and sites of the model are not changed, and for a model
      that has restraints the parameters are not either. The checks use IUPAC
      names; drawing, marks and dots have the names of the model. If these
      are not IUPAC for every symmetric pair, the checks run on a copy that
      is interpreted again (_interpreted_with_iupac_names()), also for a
      model that has restraints. The model's settings are used for it: an
      edit that selects an atom of an exchanged pair by name (name CD1)
      then means the atom that has this name after the renaming.
    pdbID: structure identifier string.
    rot_outliers, rama_result, cb_result, restraints_result, omega_result,
      rna_puckers_result, suite_result, cablam_result: pre-run validator
      results. Any that are None will be run internally with
      outliers_only=True.
    ss_annotation: iotbx.pdb.secondary_structure.annotation, or None to
      compute one via mmtbx.secondary_structure.manager (search_method=from_ca).
    probe_dots_kin: pre-computed probe dots kinemage string. If None,
      make_probe_dots_from_model(model) is called. Pass "" to suppress.
    keep_hydrogens: only used for the make_probe_dots() fallback inside
      _build_kinemage when probe_dots_kin is None and the fallback path fires.
    include_cablam_wheels: when True, emit the cablam score wheels in addition
      to the outlier line markup. Defaults to False for multicrit viewers.
    plain_coils: when True, omit the rear deadblack halo behind coil ribbons.
      Defaults to False.
    vdw_dots: include van der Waals contact dots when computing probe dots
      here (switched off in the viewer by the footer). Defaults to False.

  Returns:
    The kinemage string.

  Multi-model files get one animatable group per MODEL (probe_dots_kin may be
  a per-model list, a concatenated string, or "" to suppress dots). There the
  single-model validator arguments are ignored: results_by_model gives them per
  model ({model id: {argument name: result}}), and processed_master, the first
  model processed for probe2 (clashscore2.processed_master), saves interpreting
  each model whose atoms match it and whose names are IUPAC for every
  symmetric pair. It is not changed.
  """
  if len(model.get_hierarchy().models()) > 1:
    return _build_multimodel_kinemage(
      model=model, pdbID=pdbID, ss_annotation=ss_annotation,
      probe_dots_kin=probe_dots_kin, keep_hydrogens=keep_hydrogens,
      include_cablam_wheels=include_cablam_wheels, plain_coils=plain_coils,
      vdw_dots=vdw_dots, processed_master=processed_master,
      results_by_model=results_by_model)
  if model.get_restraints_manager() is None:
    # Only bonded topology and covalent geometry are consumed here: skip the
    # plain-pair table (quadratic for superimposed ensemble models) and use
    # the don't-abort switches (an NMR dummy CRYST1 cell can fail the
    # volume-vs-atom-count check).
    # The settings the model has (the defaults if it was never
    # processed), with the atom names it came with.
    p = _for_the_kinemage(copy.deepcopy(
      model.get_current_pdb_interpretation_params()), False)
    model.process(make_restraints=True, pdb_interpretation_params=p,
                  plain_pairs_radius=0.01)
  else:
    p = model.get_current_pdb_interpretation_params()

  # The checks need IUPAC names. Where the model has them the model itself
  # is used; else a copy interpreted again, shown with the model's names.
  source = model
  sites_before = None
  if _names_are_not_iupac(model.get_hierarchy()):
    model, sites_before = _interpreted_with_iupac_names(model, p)
  hierarchy = model.get_hierarchy()
  geometry = model.get_restraints_manager().geometry
  display = _with_names_of_the_file(hierarchy, sites_before)

  i_seq_name_hash = build_name_hash(pdb_hierarchy=display)
  sites_cart = hierarchy.atoms().extract_xyz()
  # Only bond proxies are consumed; nonbonded lists would be quadratic on
  # superimposed ensemble models.
  flags = geometry_restraints.flags.flags(default=True, nonbonded=False)
  pair_proxies = geometry.pair_proxies(flags=flags, sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)
  ss_bonds = _build_ss_bond_list(bond_proxies, i_seq_name_hash)

  has_protein = any(chain.is_protein()
                    for mdl in hierarchy.models() for chain in mdl.chains())
  has_rna = any(chain.is_na()
                for mdl in hierarchy.models() for chain in mdl.chains())

  if rot_outliers is None:
    rot_outliers = rotalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  if rama_result is None:
    rama_result = ramalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  if cb_result is None:
    cb_result = cbetadev(pdb_hierarchy=hierarchy, outliers_only=True)
  if omega_result is None:
    omega_result = omegalyze.omegalyze(
        pdb_hierarchy=hierarchy, nontrans_only=True, out=None, quiet=True)
  if cablam_result is None and has_protein:
    from mmtbx.validation.cablam import cablamalyze
    from libtbx.utils import null_out
    cablam_result = cablamalyze(
        pdb_hierarchy=hierarchy, outliers_only=True,
        out=null_out(), quiet=True)
  if rna_puckers_result is None and has_rna:
    rna_puckers_result = rna_validate.rna_puckers(pdb_hierarchy=hierarchy)
  if suite_result is None and has_rna:
    from mmtbx.suitename.suitealyze import suitealyze
    suite_result = suitealyze(pdb_hierarchy=hierarchy, outliers_only=True)
  if restraints_result is None:
    from mmtbx.validation.restraints import combined as _restraints_combined
    # the sites and the restraints of the interpreted model, the labels of
    # the display copy
    restraints_result = _restraints_combined(
        pdb_hierarchy=display,
        xray_structure=model.get_xray_structure(),
        geometry_restraints_manager=geometry,
        ignore_hd=True,
        outliers_only=True)

  if ss_annotation is None:
    try:
      import mmtbx.secondary_structure
      from libtbx.utils import null_out
      ss_params = mmtbx.secondary_structure.manager.get_default_ss_params()
      ss_params.secondary_structure.protein.search_method = "from_ca"
      ss_params = ss_params.secondary_structure
      ss_manager = mmtbx.secondary_structure.manager(
          hierarchy, params=ss_params, log=null_out())
      ss_annotation = ss_manager.actual_sec_str
    except Exception:
      ss_annotation = None

  if probe_dots_kin is None:
    try:
      probe_dots_kin = make_probe_dots_from_model(source, vdw_dots=vdw_dots)
    except Exception:
      probe_dots_kin = ""

  return _build_kinemage(
      hierarchy=display,
      bond_hash=bond_hash,
      i_seq_name_hash=i_seq_name_hash,
      pdbID=pdbID,
      rot_outliers=rot_outliers,
      rama_result=rama_result,
      cb_result=cb_result,
      restraints_result=restraints_result,
      keep_hydrogens=keep_hydrogens,
      ss_bonds=ss_bonds,
      sites_cart=sites_cart,
      ss_annotation=ss_annotation,
      omega_result=omega_result,
      rna_puckers_result=rna_puckers_result,
      suite_result=suite_result,
      cablam_result=cablam_result,
      probe_dots_kin=probe_dots_kin,
      include_cablam_wheels=include_cablam_wheels,
      plain_coils=plain_coils)

def make_multikin(f, processed_pdb_file, pdbID=None, keep_hydrogens=False,
                  include_cablam_wheels=False, plain_coils=False,
                  restraint_objects=None, omit_unrestrained=True,
                  vdw_dots=False, sites_before=None):
  """sites_before: reduce_hydrogen.atom_group_sites() of the model before
  an interpretation with flip_symmetric_amino_acids on; the kinemage then
  shows the names the model had (_with_names_of_the_file())."""
  if pdbID is None:
    pdbID = "PDB"
  hierarchy = processed_pdb_file.all_chain_proxies.pdb_hierarchy
  display = _with_names_of_the_file(hierarchy, sites_before)
  i_seq_name_hash = build_name_hash(pdb_hierarchy=display)
  sites_cart = processed_pdb_file.all_chain_proxies.sites_cart
  geometry = processed_pdb_file.geometry_restraints_manager()
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags,
                                       sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)
  ss_bonds = _build_ss_bond_list(bond_proxies, i_seq_name_hash)

  # Run validators
  rot_outliers = rotalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  cb = cbetadev(pdb_hierarchy=hierarchy, outliers_only=True)
  rama = ramalyze(pdb_hierarchy=hierarchy, outliers_only=True)
  omega = omegalyze.omegalyze(pdb_hierarchy=hierarchy, nontrans_only=True,
    out=None, quiet=True)

  # RNA puckers (only if RNA is present)
  rna_puckers_result = None
  has_rna = any(chain.is_na() for model in hierarchy.models()
                for chain in model.chains())
  if has_rna:
    rna_puckers_result = rna_validate.rna_puckers(pdb_hierarchy=hierarchy)

  # Suite outliers (only if RNA is present)
  suite_result = None
  if has_rna:
    from mmtbx.suitename.suitealyze import suitealyze
    suite_result = suitealyze(pdb_hierarchy=hierarchy, outliers_only=True)

  # CaBLAM
  from mmtbx.validation.cablam import cablamalyze
  cablam_result = None
  has_protein = any(chain.is_protein() for model in hierarchy.models()
                    for chain in model.chains())
  if has_protein:
    from libtbx.utils import null_out
    cablam_result = cablamalyze(
      pdb_hierarchy=hierarchy,
      outliers_only=True,
      out=null_out(),
      quiet=True)

  # Build restraints validation using mmtbx.validation.restraints
  from mmtbx.validation.restraints import combined as restraints_combined
  xray_structure = processed_pdb_file.xray_structure()
  # the sites and the restraints of the interpreted model, the labels of
  # the display copy
  restraints_result = restraints_combined(
    pdb_hierarchy=display,
    xray_structure=xray_structure,
    geometry_restraints_manager=geometry,
    ignore_hd=True,
    outliers_only=True)

  # Compute secondary structure annotation for ribbon rendering
  try:
    import mmtbx.secondary_structure
    sec_str_from_pdb_file = None
    if hasattr(processed_pdb_file, 'all_chain_proxies'):
      pdb_inp = processed_pdb_file.all_chain_proxies.pdb_inp
      if hasattr(pdb_inp, 'extract_secondary_structure'):
        sec_str_from_pdb_file = pdb_inp.extract_secondary_structure()
    ss_params = mmtbx.secondary_structure.manager.get_default_ss_params()
    ss_params.secondary_structure.protein.search_method = "from_ca"
    ss_params = ss_params.secondary_structure
    from libtbx.utils import null_out
    ss_manager = mmtbx.secondary_structure.manager(
        hierarchy,
        params=ss_params,
        sec_str_from_pdb_file=sec_str_from_pdb_file,
        log=null_out())
    ss_annotation = ss_manager.actual_sec_str
  except Exception:
    ss_annotation = None

  kin_out = _build_kinemage(
    hierarchy=display,
    bond_hash=quick_bond_hash,
    i_seq_name_hash=i_seq_name_hash,
    pdbID=pdbID,
    rot_outliers=rot_outliers,
    rama_result=rama,
    cb_result=cb,
    restraints_result=restraints_result,
    keep_hydrogens=keep_hydrogens,
    omega_result=omega,
    rna_puckers_result=rna_puckers_result,
    suite_result=suite_result,
    cablam_result=cablam_result,
    ss_bonds=ss_bonds,
    sites_cart=sites_cart,
    ss_annotation=ss_annotation,
    probe_dots_kin=make_probe_dots(hierarchy=display,
      keep_hydrogens=keep_hydrogens, restraint_objects=restraint_objects,
      omit_unrestrained=omit_unrestrained, vdw_dots=vdw_dots),
    include_cablam_wheels=include_cablam_wheels,
    plain_coils=plain_coils)

  outfile = open(f, 'w')
  outfile.write(kin_out)
  outfile.close()
  return f

def usage():
  return """
phenix.kinemage file.pdb [params.eff] [options ...]

Options:

  pdb=input_file        input PDB file
  cif=cif_file          input custom definitions (ligands, etc.)
  keep_hydrogens=False  keep input hydrogen files (otherwise regenerate)
  vdw_dots=False        include van der Waals contact dots (switched off in
                        the viewer until turned on)
  omit_unrestrained_residues=True  leave residues without restraints out of
                        the contact dots (False: stop and ask for cif=)

Example:

  phenix.kinemage pdb=1ubq.pdb cif=ligands.cif
"""

def _run_multimodel(pdb_io, outfile, pdbID, restraint_objects, params):
  """Command-line path for ensembles: one animatable group per MODEL, as
  build_kinemage_from_model makes, with H placed per model for the dots.
  Interpretation uses that builder's settings, not kinemage.pdb_interpretation."""
  import mmtbx.model
  from libtbx.utils import null_out
  model = mmtbx.model.manager(
    model_input       = pdb_io,
    stop_for_unknowns = False,
    restraint_objects = restraint_objects or None,
    log               = null_out())
  dots = make_probe_dots(model.get_hierarchy(),
    keep_hydrogens=params.keep_hydrogens,
    restraint_objects=restraint_objects,
    omit_unrestrained=params.omit_unrestrained_residues,
    vdw_dots=params.vdw_dots, per_model=True)
  kin_out = build_kinemage_from_model(model, pdbID=pdbID, probe_dots_kin=dots,
    keep_hydrogens=params.keep_hydrogens, vdw_dots=params.vdw_dots)
  with open(outfile, 'w') as f:
    f.write(kin_out)
  return outfile

def run(args, pdb_interpretation_params=None):
  if (len(args) == 0 or "--help" in args or "--h" in args or "-h" in args):
      raise Usage(usage())
  pdbID = None
  master_phil = get_master_phil()
  import iotbx.phil
  input_objects = iotbx.phil.process_command_line_with_files(
    args=args,
    master_phil=master_phil,
    pdb_file_def="kinemage.pdb",
    cif_file_def="kinemage.cif")
  work_params = input_objects.work.extract()
  # Stange workaround?
  # auto_cdl=True
  # for po in input_objects["phil"]:
  #   if po.as_str().find(".cdl")>-1:
  #     auto_cdl=False
  #     break
  # if auto_cdl:
  work_params.kinemage.pdb_interpretation.restraints_library.cdl = Auto
  # Multiple so that a second model file, given plainly or as pdb=, is
  # refused rather than silently replacing the first.
  model_files = work_params.kinemage.pdb
  if len(model_files) > 1:
    raise Sorry("Only one model file can be given, got %d: %s" % (
      len(model_files), ", ".join(model_files)))
  if len(model_files) == 0:
    if len(input_objects.unused_args) > 0:
      raise Sorry("Model file not found or not readable: %s" %
                  " ".join(input_objects.unused_args))
    raise Sorry("No model file given.\n" + usage())
  file_name = model_files[0]
  if os.path.exists(file_name):
    pdb_io = pdb.input(file_name)
    pdbID = os.path.basename(file_name)
    for suffix in (".gz", ".Z"):
      if pdbID.endswith(suffix):
        pdbID = pdbID[:-len(suffix)]
    pdbID = os.path.splitext(pdbID)[0]
  else :
    raise Sorry("Model file not found: %s" % file_name)
  mon_lib_srv = monomer_library.server.server()
  ener_lib = monomer_library.server.ener_lib()
  restraint_objects = []
  for cif in work_params.kinemage.cif:
    try:
      cif_object = monomer_library.server.read_cif(file_name=cif)
    except Exception:
      raise Sorry("Unknown file format: %s" % show_string(cif))
    for srv in [mon_lib_srv, ener_lib]:
      srv.process_cif_object(cif_object=cif_object, file_name=cif)
    restraint_objects.append((cif, cif_object))
  if work_params.kinemage.out_file is not None:
    outfile = work_params.kinemage.out_file
  else :
    outfile = pdbID+'.kin'
  if pdb_io.construct_hierarchy().models_size() > 1:
    return _run_multimodel(pdb_io, outfile, pdbID, restraint_objects,
                           work_params.kinemage)
  if pdb_interpretation_params is None:
    #pdb_int_work_params = pdb_interpretation.master_params.extract()
    pdb_int_work_params = work_params.kinemage.pdb_interpretation
  else:
    # a copy: the caller's object is not changed
    pdb_int_work_params = copy.deepcopy(pdb_interpretation_params)
  pdb_int_work_params.clash_guard.nonbonded_distance_threshold = None
  # The checks use IUPAC names. Option off: the names of the file are shown.
  sites_before = None
  if not pdb_int_work_params.flip_symmetric_amino_acids:
    from mmtbx.hydrogens import reduce_hydrogen
    sites_before = reduce_hydrogen.atom_group_sites(
      pdb_io.construct_hierarchy())
    pdb_int_work_params.flip_symmetric_amino_acids = True
  processed_pdb_file = pdb_interpretation.process(
        mon_lib_srv=mon_lib_srv,
        ener_lib=ener_lib,
        pdb_inp=pdb_io,
        params=pdb_int_work_params,
        substitute_non_crystallographic_unit_cell_if_necessary=True)
  outfile = make_multikin(f=outfile,
                          processed_pdb_file=processed_pdb_file,
                          pdbID=pdbID,
                          keep_hydrogens=work_params.kinemage.keep_hydrogens,
                          restraint_objects=restraint_objects,
                          omit_unrestrained=
                            work_params.kinemage.omit_unrestrained_residues,
                          vdw_dots=work_params.kinemage.vdw_dots,
                          sites_before=sites_before)
  return outfile

def export_molprobity_result_as_kinemage(
    result,
    pdb_hierarchy,
    geometry,
    probe_file,
    keep_hydrogens=False,
    pdbID="PDB",
    cablam_result=None,
    ss_annotation=None,
    include_cablam_wheels=False,
    plain_coils=False):
  assert (result.restraints is not None)
  i_seq_name_hash = build_name_hash(pdb_hierarchy=pdb_hierarchy)
  sites_cart = pdb_hierarchy.atoms().extract_xyz()
  flags = geometry_restraints.flags.flags(default=True)
  pair_proxies = geometry.pair_proxies(flags=flags,
                                       sites_cart=sites_cart)
  bond_proxies = pair_proxies.bond_proxies
  quick_bond_hash = _build_bond_hash(bond_proxies, i_seq_name_hash)
  rna_puckers_result = None
  suite_result = None
  if hasattr(result, 'rna') and result.rna is not None:
    rna_puckers_result = result.rna.puckers
    suite_result = result.rna.suites
  omega_result = None
  if hasattr(result, 'omegalyze'):
    omega_result = result.omegalyze
  ss_bonds = _build_ss_bond_list(bond_proxies, i_seq_name_hash)
  return _build_kinemage(
    hierarchy=pdb_hierarchy,
    bond_hash=quick_bond_hash,
    i_seq_name_hash=i_seq_name_hash,
    pdbID=pdbID,
    rot_outliers=result.rotalyze,
    rama_result=result.ramalyze,
    cb_result=result.cbetadev,
    restraints_result=result.restraints,
    keep_hydrogens=keep_hydrogens,
    omega_result=omega_result,
    rna_puckers_result=rna_puckers_result,
    suite_result=suite_result,
    cablam_result=cablam_result,
    ss_bonds=ss_bonds,
    sites_cart=sites_cart,
    ss_annotation=ss_annotation,
    include_cablam_wheels=include_cablam_wheels,
    plain_coils=plain_coils)
