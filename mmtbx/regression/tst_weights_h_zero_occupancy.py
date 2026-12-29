import random
import mmtbx.f_model
import mmtbx.refinement.adp_refinement
from cctbx import xray
from cctbx.array_family import flex
from libtbx.test_utils import approx_equal
from mmtbx.refinement import weights
from mmtbx.refinement import tst_weights_normalization_riding_h as t

#-----------------------------------------------------------------------------
# H in the calculation of the refinement target weights
# (mmtbx.refinement.weights):
# - X-ray scattering tables: H do not take part, the gradients are those of
#   the model without H;
# - electron table: H take part in the coordinate weight, as for neutron;
# - TAAM structure factors: H stay in the structure factors at zero
#   occupancy, so that the other atoms keep the scattering factors they
#   have in the model with H.
#-----------------------------------------------------------------------------

def get_fmodel(model, algorithm):
  """
  The fmodel of tst_weights_normalization_riding_h (displaced non-H atoms,
  refinement flags set) with the given structure factor algorithm. H get
  B factors different from those of the other atoms.
  """
  fmodel = t.get_fmodel(model)
  hd = model.get_hd_selection()
  if(hd.count(True) > 0):
    b_iso = model.get_b_iso()
    b_iso.set_selected(hd, 15.0)
    model.set_b_iso(b_iso)
  sfg = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg.algorithm = algorithm
  result = mmtbx.f_model.manager(
    f_obs                        = fmodel.f_obs(),
    r_free_flags                 = fmodel.r_free_flags(),
    xray_structure               = model.get_xray_structure(),
    target_name                  = "ls_wunit_k1",
    sf_and_grads_accuracy_params = sfg)
  result.update_xray_structure(update_f_calc=True, update_f_mask=True)
  return result

def without_h(model, fmodel):
  """
  The model and fmodel with H removed.
  """
  not_hd = ~model.get_hd_selection()
  model_no_h = model.select(not_hd)
  fmodel_no_h = mmtbx.f_model.manager(
    f_obs                        = fmodel.f_obs(),
    r_free_flags                 = fmodel.r_free_flags(),
    xray_structure               = model_no_h.get_xray_structure(),
    target_name                  = "ls_wunit_k1",
    sf_and_grads_accuracy_params = fmodel.sfg_params)
  fmodel_no_h.update_xray_structure(update_f_calc=True, update_f_mask=True)
  return model_no_h, fmodel_no_h

def site_gradients(fmodel, model):
  return weights.site_gradients(fmodel=fmodel, model=model,
    correct_special_position_tolerance=1.0,
    cartesian_dynamics_parameters=None, shake=False, regularize_ncycles=50,
    rmsd_cutoff_for_gradient_filtering=3.0, gradient_filtering=False)

def adp_gradients(fmodel, model):
  # The ADPs of the non-H atoms are all equal and get shaken: same shake.
  random.seed(0)
  flex.set_random_seed(0)
  iso = mmtbx.refinement.adp_refinement.adp_restraints_master_params.\
    extract().iso
  return weights.adp_gradients(fmodel=fmodel, model=model,
    iso_restraints=iso, shake=None)

def site_gradients_all_atoms(fmodel, occupancy_h):
  """
  X-ray gradients for the sites of the non-H atoms, all atoms in the model
  and H at the given occupancy (None: as they are).
  """
  fmodel = fmodel.deep_copy()
  xrs = fmodel.xray_structure
  hd = xrs.hd_selection()
  if(occupancy_h is not None):
    xrs.set_occupancies(occupancy_h, hd)
  xrs.scatterers().flags_set_grads(state=False)
  xrs.scatterers().flags_set_grad_site(iselection=(~hd).iselection())
  fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True,
    update_f_mask=True)
  return flex.vec3_double(
    fmodel.one_time_gradients_wrt_atomic_parameters(site=True).packed())

def exercise_xray(algorithm):
  """
  X-ray table, direct and FFT structure factors: the gradients and the
  weights are those of the model with H removed.
  """
  model_no_h, model_h = t.get_models()
  fmodel_h = get_fmodel(model_h, algorithm)
  model_ref, fmodel_ref = without_h(model_h, fmodel_h)
  n = model_ref.size()
  assert model_h.size() > n
  sg_h = site_gradients(fmodel_h, model_h)
  sg = site_gradients(fmodel_ref, model_ref)
  assert sg_h.gxc.size() == sg_h.gc.size() == n
  assert approx_equal(sg_h.gc, sg.gc, 1.e-9)
  assert approx_equal(sg_h.gxc, sg.gxc, 1.e-9)
  assert sg.gxc.norm() > 1.e-3
  # H at full occupancy give other gradients
  g = site_gradients_all_atoms(fmodel_h, occupancy_h=None)
  assert flex.max((g - sg.gxc).norms()) > 1.e-3
  ag_h = adp_gradients(fmodel_h, model_h)
  ag = adp_gradients(fmodel_ref, model_ref)
  assert ag_h.gxu.size() == ag_h.gu.size() == n
  assert approx_equal(ag_h.gu, ag.gu, 1.e-9)
  assert approx_equal(ag_h.gxu, ag.gxu, 1.e-9)
  assert flex.max(flex.abs(ag.gxu)) > 1.e-6
  # inputs are not changed
  assert fmodel_h.xray_structure.scatterers().size() == model_h.size()
  assert fmodel_h.xray_structure.scatterers().extract_occupancies().all_eq(1)
  assert model_h.get_xray_structure().scatterers().extract_occupancies(
    ).all_eq(1)
  # the weights
  twp = weights.master_params.extract()
  twp.shake_sites = False # needs phenix
  results = []
  for fmodel, model in [(fmodel_h, model_h), (fmodel_ref, model_ref)]:
    random.seed(0)
    flex.set_random_seed(0)
    w = weights.weight(fmodel=fmodel, model=model,
      correct_special_position_tolerance=1.0, target_weights_params=twp,
      macro_cycle=1, show_summary=False)
    results.append(w)
  w_h, w = results
  assert w.xyz_weights_result.wx > 0
  assert w.adp_weights_result.wx > 0
  assert approx_equal(
    w_h.xyz_weights_result.wx, w.xyz_weights_result.wx, 1.e-9)
  assert approx_equal(
    w_h.adp_weights_result.wx, w.adp_weights_result.wx, 1.e-9)

def exercise_electron():
  """
  Electron table: H are in the structure factors and in the restraints of
  the coordinate weight.
  """
  model_no_h, model_h = t.get_models(scattering_table="electron")
  fmodel_h = get_fmodel(model_h, "direct")
  sg_h = site_gradients(fmodel_h, model_h)
  sel = model_h.refinement_flags.sites_individual
  e_h = model_h.restraints_manager_energies_sites(compute_gradients=True)
  assert approx_equal(sg_h.gc, e_h.gradients.select(sel))
  g = site_gradients_all_atoms(fmodel_h, occupancy_h=None)
  assert approx_equal(sg_h.gxc, g, 1.e-9)
  g = site_gradients_all_atoms(fmodel_h, occupancy_h=0)
  assert flex.max((sg_h.gxc - g).norms()) > 1.e-3

def exercise_taam():
  """
  TAAM structure factors, X-ray table. The scattering factor of an atom
  depends on the H bonded to it, so the model without H is another model.
  With H at zero occupancy the other atoms contribute what they contribute
  in the complete model.
  """
  if(not xray.structure_factors.pydiscamb_is_installed):
    print("exercise_taam skipped: DiSCaMB is not available")
    return
  model_no_h, model_h = t.get_models()
  fmodel = get_fmodel(model_h, "taam")
  xrs = fmodel.xray_structure.deep_copy_scatterers()
  hd = xrs.hd_selection()
  # Contribution of the non-H atoms: all atoms minus H alone, from the
  # calculator of the complete model.
  f_all = fmodel.f_calc().data().deep_copy()
  xrs_h = xrs.deep_copy_scatterers()
  xrs_h.set_occupancies(0, ~hd)
  fmodel.update_xray_structure(xray_structure=xrs_h, update_f_calc=True)
  f_non_h = f_all - fmodel.f_calc().data()
  fmodel.update_xray_structure(xray_structure=xrs, update_f_calc=True)
  assert approx_equal(fmodel.f_calc().data(), f_all, 1.e-9)
  # The model without H is different
  model_ref, fmodel_ref = without_h(model_h, fmodel)
  assert flex.max(flex.abs(fmodel_ref.f_calc().data() - f_non_h)) > 0.1
  # Push the calculator of the complete model out of the cache of
  # calculators: it must be made again from the complete model, not from
  # the model with zero occupancy H.
  for n in [4, 5, 6, 7, 8]:
    xrs.select(flex.size_t_range(n)).structure_factors(
      d_min=3, algorithm="taam")
  fm = fmodel.deep_copy()
  xrs_flagged = xrs.deep_copy_scatterers()
  xrs_flagged.scatterers().flags_set_grads(state=False)
  xrs_flagged.scatterers().flags_set_grad_site(
    iselection=flex.size_t_range(xrs.scatterers().size()))
  weights.update_fmodel_h_excluded(fmodel=fm,
    xray_structure=xrs_flagged.select(~hd), xray_structure_all=xrs_flagged,
    selection=~hd)
  # gradients are calculated for the atoms that take part only
  grad_site = flex.bool(
    [sc.flags.grad_site() for sc in fm.xray_structure.scatterers()])
  assert grad_site.all_eq(~hd)
  occ = fm.xray_structure.scatterers().extract_occupancies()
  assert occ.select(hd).all_eq(0)
  assert occ.select(~hd).all_eq(1)
  assert approx_equal(fm.f_calc().data(), f_non_h, 1.e-6)
  # The gradients of the weight calculation
  g = site_gradients_all_atoms(fmodel, occupancy_h=0)
  sg_h = site_gradients(fmodel, model_h)
  assert approx_equal(sg_h.gxc, g, 1.e-6)
  sg = site_gradients(fmodel_ref, model_ref)
  assert approx_equal(sg_h.gc, sg.gc, 1.e-9)
  assert flex.max((sg_h.gxc - sg.gxc).norms()) > 1.e-3
  ag_h = adp_gradients(fmodel, model_h)
  ag = adp_gradients(fmodel_ref, model_ref)
  assert approx_equal(ag_h.gu, ag.gu, 1.e-9)
  assert ag_h.gxu.size() == ag.gxu.size()
  assert flex.max(flex.abs(ag_h.gxu - ag.gxu)) > 1.e-6

def run():
  exercise_xray(algorithm="direct")
  exercise_xray(algorithm="fft")
  exercise_electron()
  exercise_taam()
  print("OK")

if (__name__ == "__main__"):
  run()
