# Stage 4, measurement 2: the same quantities as wideb.py on four small
# structures with real amplitude data (phenix_regression), deposited B,
# at the deposited model and at a shaken start.
#
#   1yjo  67 atoms  1.30 A  P 1 21 1   peptide + Zn, acetate; anisotropic
#                                       ADPs converted to isotropic
#   1akg  112       1.10    P 21 21 21 peptide, a deliberately poor start
#   3jqh  238       2.20    P 4 21 2   peptide, 58 alternate-conformer atoms
#   1d56  499       1.69    P 21 21 21 DNA duplex + Ca, 94 waters
#
# Data: amplitudes from the mtz, merged, 10 % free set generated with a
# fixed seed; fmodel with direct summation, ml target, update_all_scales
# (k_total and bulk solvent; the atomic derivatives carry k_total, see
# stage2/atom_blocks.py). The shaken start re-fits the scales as a
# refinement would. Measurements and preconditioners as in wideb.py.
# Run with build/bin/libtbx.python; output small_set.out and small_set.json.
import os, json, random
import numpy as np
import libtbx.load_env
import iotbx.pdb
import iotbx.mtz
import mmtbx.model
import mmtbx.f_model
import mmtbx.refinement.adp_refinement
from cctbx.array_family import flex
from libtbx.utils import null_out
from mmtbx.refinement.curvature_experiments.stage4 import wideb as W
from mmtbx.refinement.curvature_experiments.stage3 import adp_occ as ADP

R = libtbx.env.find_in_repositories("phenix_regression")
CASES = [
  ("1yjo", "pdb/pdb1yjo.ent", "reflection_files/1yjo.mtz"),
  ("1akg", "refinement_examples/data/1akg_start.pdb", "refinement_examples/data/1akg.mtz"),
  ("3jqh", "mmtbx/bulk_sol_and_scaling_fast/3jqh.pdb", "mmtbx/bulk_sol_and_scaling_fast/3jqh.mtz"),
  ("1d56", "mmtbx/bulk_sol_and_scaling_fast/1d56.pdb", "mmtbx/bulk_sol_and_scaling_fast/1d56.mtz"),
]
BACKBONE = set(["N", "CA", "C", "O", "OXT",
                "P", "OP1", "OP2", "O5'", "C5'", "C4'", "C3'", "O3'", "O4'", "C1'", "C2'", "O2'"])


def atom_classes(model):
  """mc: protein or nucleic-acid backbone; wat: water; sc: everything else
  (side chains, bases, ligands, ions)."""
  names = []
  for a in model.get_hierarchy().atoms():
    if a.parent().resname == "HOH": names.append("wat")
    elif a.name.strip() in BACKBONE: names.append("mc")
    else: names.append("sc")
  return np.array(names)


def load(name, pdb, mtz):
  model = mmtbx.model.manager(model_input=iotbx.pdb.input(file_name=os.path.join(R, pdb)),
                              log=null_out())
  model.process(make_restraints=True)
  assert model.get_hd_selection().count(True) == 0
  xrs = model.get_xray_structure()
  if xrs.use_u_aniso().count(True):
    xrs.convert_to_isotropic()
  arrays = iotbx.mtz.object(os.path.join(R, mtz)).as_miller_arrays()
  fobs = [a for a in arrays if a.is_xray_amplitude_array()][0]
  fobs = fobs.map_to_asu().merge_equivalents().array()
  flags = fobs.generate_r_free_flags(fraction=0.1)
  sfg = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg.algorithm = "direct"
  fmodel = mmtbx.f_model.manager(f_obs=fobs, r_free_flags=flags, xray_structure=xrs,
                                 target_name="ml", sf_and_grads_accuracy_params=sfg)
  fmodel.update_all_scales(remove_outliers=False, log=null_out())
  return model, fmodel


def main():
  log = W.Tee("small_set.out")
  rec = {}
  params = mmtbx.refinement.adp_refinement.adp_restraints_master_params.extract().iso
  for name, pdb, mtz in CASES:
    flex.set_random_seed(0); random.seed(0)
    model, fmodel = load(name, pdb, mtz)
    xrs = fmodel.xray_structure
    classes = atom_classes(model)
    b = np.array(xrs.extract_u_iso_or_u_equiv()) * W.EIGHT_PI_SQ
    log("#" * 78)
    log("%s: %d atoms (%d mc, %d sc, %d wat), %s, %d reflections, d_min %.2f A, r_free %.3f, k_total %.2f..%.2f, B %.1f..%.1f (mc median %.1f, sc %.1f%s)" % (
      name, len(classes), (classes == "mc").sum(), (classes == "sc").sum(), (classes == "wat").sum(),
      xrs.space_group_info(), fmodel.f_obs().size(), fmodel.f_obs().d_min(), fmodel.r_free(),
      min(fmodel.k_total()), max(fmodel.k_total()), b.min(), b.max(),
      np.median(b[classes == "mc"]), np.median(b[classes == "sc"]),
      (", wat %.1f" % np.median(b[classes == "wat"])) if (classes == "wat").any() else ""))
    pairs = ADP.pair_list(model.get_restraints_manager().geometry, xrs, params.sphere_radius)
    sites = np.array(xrs.sites_cart())
    remove = W.removal_directions(xrs, log)
    W.measure("%s, deposited model" % name, model, fmodel, xrs, sites, classes, params,
              pairs, log, rec, remove)
    xs = xrs.deep_copy_scatterers()
    xs.shake_sites_in_place(mean_distance=0.3)
    bshake = np.maximum(b + (np.array(flex.random_double(len(b))) * 2 - 1) * 10.0, 2.0)
    xs.set_u_iso(values=flex.double(list(bshake / W.EIGHT_PI_SQ)))
    fm_s = fmodel.deep_copy()
    fm_s.update_xray_structure(xray_structure=xs, update_f_calc=True)
    fm_s.update_all_scales(remove_outliers=False, log=null_out())
    W.measure("%s, shaken start (0.3 A, +-10 A^2)" % name, model, fm_s, xs,
              np.array(xs.sites_cart()), classes, params, pairs, log, rec, remove)
  log("=" * 78)
  log("summary: condition numbers of the combined GN matrix after each preconditioner, and PCG iterations")
  log("%-36s %7s %7s %7s %7s | %5s %5s %5s | %6s %6s %6s | %5s %5s %5s" % (
    "case", "raw", "Jacobi", "block", "sparse", "it-J", "it-B", "it-S",
    "u-raw", "u-Jac", "u-sp", "jt-J", "jt-B", "jt-S"))
  for tag, r in rec.items():
    k = r["xyz_kappa"]; it = r["xyz_pcg"]; ku = r["u_kappa"]; ij = r["joint_pcg"]
    log("%-36s %7.1e %7.1e %7.1e %7.1e | %5d %5d %5d | %6.0e %6.0e %6.0e | %5d %5d %5d" % (
      tag[:36], k["raw"], k["jacobi"], k["block"], k["sparse"],
      it["jacobi"], it["block"], it["sparse"], ku["raw"], ku["jacobi"], ku["sparse"],
      ij["jacobi"], ij["block"], ij["sparse"]))
  log("per-atom wx*data trace spread (max/min) and median geometry/(wx*data) by class:")
  for tag, r in rec.items():
    rb = r["ratio_by_class"]
    log("  %-36s spread %.1e; %s; wxc %.2e wxu %.2e; r_work %.3f" % (
      tag[:36], r["data_trace_spread"],
      " ".join("%s %.2f" % (c, rb[c]) for c in ("mc", "sc", "wat") if c in rb),
      r["wxc"], r["wxu"], r["r_work"]))
  with open("small_set.json", "w") as f:
    json.dump(rec, f, indent=1, default=float)


if __name__ == "__main__":
  main()
