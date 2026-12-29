import time
import iotbx.pdb
import mmtbx.f_model
import mmtbx.model
import mmtbx.refinement.real_space.fit_residues
import mmtbx.refinement.real_space
from mmtbx.refinement.real_space import tst_fit_residues_1
from scitbx.array_family import flex
from scitbx.matrix import rotate_point_around_axis
from libtbx.utils import null_out

def exercise(i_pdb = 0, d_min=1.0, resolution_factor = 0.25):
  """
  A residue with side-chain atoms of zero occupancy is not fit to the map.
  The model and map of tst_fit_residues_1, with CD, CE and NZ of every LYS
  at zero occupancy: there is density for them elsewhere (in a real model:
  of a water or of another residue), and the fit would put them into it.
  LYS do not move; all other residues are fit as in tst_fit_residues_1, also
  the SER with the main-chain O at zero occupancy.
  """
  t = mmtbx.refinement.real_space.setup_test(
    pdb_answer        = tst_fit_residues_1.pdb_answer,
    pdb_poor          = tst_fit_residues_1.pdb_poor,
    i_pdb             = i_pdb,
    d_min             = d_min,
    resolution_factor = resolution_factor)
  #
  ph = t.ph_poor
  sel_lys = flex.size_t()
  for atom in ph.atoms():
    if(atom.parent().resname == "LYS"):
      sel_lys.append(atom.i_seq)
      if(atom.name.strip() in ["CD","CE","NZ"]): atom.set_occ(0)
    # main-chain atoms do not count
    if(atom.parent().resname == "SER" and atom.name.strip() == "O"):
      atom.set_occ(0)
  assert sel_lys.size() > 0
  n_lys = len([rg for rg in ph.residue_groups()
               if rg.atom_groups()[0].resname == "LYS"])
  sites_start = ph.atoms().extract_xyz()
  for i in [1,2]:
    result = mmtbx.refinement.real_space.fit_residues.run(
      pdb_hierarchy     = ph,
      vdw_radii         = t.vdw,
      crystal_symmetry  = t.crystal_symmetry,
      map_data          = t.target_map,
      backbone_sample   = True,
      rotatable_hd      = t.rotatable_hd,
      rotamer_manager   = t.rotamer_manager,
      sin_cos_table     = t.sin_cos_table,
      mon_lib_srv       = t.mon_lib_srv)
    ph = result.pdb_hierarchy
    line = "residues not fit (side-chain atoms of zero occupancy): %d"%n_lys
    assert line in result.mes, result.mes
  sites_final = ph.atoms().extract_xyz()
  # LYS: in place, and away from the answer (the fit would have moved them)
  shifts = flex.sqrt((sites_final - sites_start).dot())
  max_shift = flex.max(shifts.select(sel_lys))
  assert max_shift < 1.e-6, max_shift
  sites_answer = t.ph_answer.atoms().extract_xyz()
  off = flex.sqrt((sites_final - sites_answer).dot())
  max_off = flex.max(off.select(sel_lys))
  assert max_off > 1, max_off
  # all other residues: fit
  sel_other = flex.bool(sites_start.size(), True).set_selected(sel_lys, False)
  mmtbx.refinement.real_space.check_sites_match(
    ph_answer          = t.ph_answer.select(sel_other),
    ph_refined         = ph.select(sel_other),
    exclude_atom_names = ["CE1","CE2","CD1","CD2"],
    tol                = 0.4)

def two_conformer_lys(pdb_str, angle, zero_occupancy):
  """
  The model of pdb_str with the first LYS in two conformers: A as it is, B
  with the side chain turned about CA-CB by angle (degrees). Returns the
  hierarchy and the selection of conformer B.
  """
  ph = iotbx.pdb.input(source_info=None, lines=pdb_str).construct_hierarchy()
  for rg in ph.residue_groups():
    ag = rg.atom_groups()[0]
    if(ag.resname != "LYS"): continue
    ag_b = ag.detached_copy()
    ag.altloc = "A"
    ag_b.altloc = "B"
    rg.append_atom_group(ag_b)
    xyz = {}
    for atom in ag.atoms(): xyz[atom.name.strip()] = atom.xyz
    for atom in rg.atoms(): atom.set_occ(0.5)
    for atom in ag_b.atoms():
      if(atom.name.strip() in ["N","CA","C","O","CB"]): continue
      atom.set_xyz(rotate_point_around_axis(
        axis_point_1 = xyz["CA"],
        axis_point_2 = xyz["CB"],
        point        = atom.xyz,
        angle        = angle,
        deg          = True))
      if(zero_occupancy and atom.name.strip() in ["CD","CE","NZ"]):
        atom.set_occ(0)
    break
  ph.atoms().reset_i_seq()
  ph.atoms().reset_serial()
  sel_b = flex.size_t()
  for atom in ph.atoms():
    if(atom.parent().altloc == "B"): sel_b.append(atom.i_seq)
  assert sel_b.size() > 0
  return ph, sel_b

def exercise_altlocs(d_min=1.0):
  """
  The same in fit_altlocs_with_masking, the fit of residues in alternative
  conformations. Data: a LYS in two conformers 60 degrees apart. Start:
  conformer B 30 degrees off. It is moved by map values, and stays in place
  with CD, CE and NZ at zero occupancy.
  """
  pdb_inp = iotbx.pdb.input(
    source_info=None, lines=tst_fit_residues_1.pdb_answer)
  crystal_symmetry = pdb_inp.crystal_symmetry()
  ph_answer, sel_b = two_conformer_lys(
    tst_fit_residues_1.pdb_answer, angle=60, zero_occupancy=False)
  xrs_answer = ph_answer.extract_xray_structure(
    crystal_symmetry=crystal_symmetry)
  f_obs = abs(xrs_answer.structure_factors(d_min=d_min).f_calc())
  r_free_flags = f_obs.generate_r_free_flags()
  max_shifts = []
  for zero_occupancy in [False, True]:
    ph, sel_b = two_conformer_lys(
      tst_fit_residues_1.pdb_answer, angle=30, zero_occupancy=zero_occupancy)
    model = mmtbx.model.manager(
      model_input      = None,
      pdb_hierarchy    = ph,
      crystal_symmetry = crystal_symmetry,
      log              = null_out())
    model.process(make_restraints=True)
    fmodel = mmtbx.f_model.manager(
      f_obs          = f_obs,
      r_free_flags   = r_free_flags,
      xray_structure = model.get_xray_structure())
    fmodel.update_all_scales(log=null_out())
    sites_start = model.get_sites_cart().deep_copy()
    mmtbx.refinement.real_space.fit_residues.fit_altlocs_with_masking(
      model=model, fmodel=fmodel)
    shifts = flex.sqrt((model.get_sites_cart() - sites_start).dot())
    max_shifts.append(flex.max(shifts.select(sel_b)))
  assert max_shifts[0] > 0.5, max_shifts
  assert max_shifts[1] < 1.e-6, max_shifts

if(__name__ == "__main__"):
  t0 = time.time()
  exercise()
  exercise_altlocs()
  print("Time: %6.4f"%(time.time()-t0))
