
# XXX This is a very minimal test with no file dependencies - a more thorough
# set of tests is located in phenix_regression.

from __future__ import absolute_import, division, print_function
from mmtbx.regression import model_1yjp
from mmtbx.command_line import cc_star
import iotbx.pdb
from cctbx import sgtbx
from cctbx import uctbx
from scitbx.array_family import flex
from libtbx.test_utils import Exception_expected
from libtbx.utils import Sorry, null_out
import random

def exercise_space_group_handling():
  flex.set_random_seed(123456)
  random.seed(123456)
  base = "tst_cc_star_space_group"
  pdb_in = iotbx.pdb.input(source_info=None, lines=model_1yjp)
  xrs = pdb_in.xray_structure_simple()
  xrs.set_inelastic_form_factors(
    photon=1.54,
    table="sasaki")
  fc = abs(xrs.structure_factors(d_min=1.5).f_calc()).average_bijvoet_mates()
  fc.set_observation_type_xray_amplitude()
  flags = fc.generate_r_free_flags()
  mtz = fc.as_mtz_dataset(column_root_label="F")
  mtz.add_miller_array(flags, column_root_label="FreeR_flag")
  mtz.mtz_object().write(base + ".mtz")
  xrs_p1 = xrs.expand_to_p1()
  xrs_p1.shake_sites_in_place(rms_difference=0.1)
  fc_p1 = xrs_p1.structure_factors(d_min=1.4).f_calc()
  fc_p1_extra = fc_p1.randomize_amplitude_and_phase(amplitude_error=1.0,
    phase_error_deg=0,
    random_seed=123456)
  fc_p1 = abs(fc_p1.concatenate(other=fc_p1_extra)).sort(
    by_value="packed_indices")
  fc_p1.set_observation_type_xray_amplitude()
  sg_p2 = sgtbx.space_group_info("P2")
  ic = fc_p1.f_as_f_sq().customized_copy(
    space_group_info=sg_p2,
    sigmas=flex.double(fc_p1.size(), 10.0))
  ic.export_as_scalepack_unmerged(file_name=base + ".sca")
  with open(base + ".pdb", "w") as f:
    f.write(model_1yjp)
  args = [
    base + ".mtz",
    base + ".pdb",
    "unmerged_data=%s.sca" % base,
  ]
  cc_star.run(args=args, out=null_out())
  # now with .sca in P1 (raises Sorry)
  ic2 = fc_p1.f_as_f_sq().customized_copy(
    sigmas=flex.double(fc_p1.size(), 10.0))
  ic2.export_as_scalepack_unmerged(file_name=base + "_p1.sca")
  args = [
    base + ".mtz",
    base + ".pdb",
    "unmerged_data=%s_p1.sca" % base,
  ]
  try :
    cc_star.run(args=args, out=null_out())
  except Sorry as s :
    assert (str(s) == "Incompatible space groups in merged and unmerged data:P 1 21 1 versus P 1"), s
  else :
    raise Exception_expected
  # now with CIF (complete symmetry)
  f = open(base + ".cif", "w")
  ic.as_cif_simple(array_type="meas",
    out=f)
  f.close()
  args = [
    base + ".mtz",
    base + ".pdb",
    "unmerged_data=%s.cif" % base,
  ]
  cc_star.run(args=args, out=null_out())
  # bad unit cell
  uc2 = uctbx.unit_cell((23,6.5,23.5,90,108,90))
  ic3 = ic.customized_copy(unit_cell=uc2)
  f = open(base + "_new_uc.cif", "w")
  ic3.as_cif_simple(array_type="meas",
    out=f)
  f.close()
  args = [
    base + ".mtz",
    base + ".pdb",
    "unmerged_data=%s_new_uc.cif" % base,
  ]
  try :
    cc_star.run(args=args, out=null_out())
  except Sorry as s :
    assert ("Incompatible symmetry definitions:" in str(s)), s
  else :
    raise Exception_expected

def exercise_fewer_model_reflections():
  """
  merging_and_model_statistics with model structure factors, or R-free
  flags, for only part of the observed reflections: the model statistics
  are those of the reflections that have all arrays, and the merging
  statistics still use all the unmerged data in that resolution range.
  """
  from mmtbx.validation import experimental
  from cctbx import miller
  flex.set_random_seed(123456)
  random.seed(123456)
  xrs = iotbx.pdb.input(source_info=None,
    lines=model_1yjp).xray_structure_simple()
  f_obs = abs(xrs.structure_factors(d_min=1.5).f_calc())
  f_obs.set_observation_type_xray_amplitude()
  flags = f_obs.generate_r_free_flags(fraction=0.2, max_free=None)
  xrs_shaken = xrs.deep_copy_scatterers()
  xrs_shaken.shake_sites_in_place(rms_difference=0.2)
  f_model = xrs_shaken.structure_factors(d_min=1.5).f_calc()
  i_p1 = f_obs.f_as_f_sq().expand_to_p1()
  unmerged = None
  for i in range(3):
    noise = 1 + 0.3 * (flex.random_double(i_p1.size()) - 0.5)
    part = i_p1.customized_copy(data=i_p1.data() * noise)
    if (unmerged is None) : unmerged = part
    else : unmerged = unmerged.concatenate(part)
  unmerged = unmerged.customized_copy(crystal_symmetry=f_obs,
    sigmas=flex.sqrt(unmerged.data()) + 1.0)
  unmerged.set_observation_type_xray_intensity()
  unmerged.set_info(miller.array_info(source="synthetic"))
  keep = flex.random_bool(f_obs.size(), 0.8)
  n_all, n_keep = f_obs.size(), keep.count(True)
  assert (n_keep < n_all), (n_keep, n_all)
  def get_stats(f_obs, f_model, flags, anomalous=False):
    stats = experimental.merging_and_model_statistics(
      f_obs=f_obs,
      f_model=f_model,
      r_free_flags=flags,
      unmerged_i_obs=unmerged,
      n_bins=5,
      anomalous=anomalous)
    return [ (b.d_max, b.d_min, b.n_obs, b.n_uniq, b.cc_one_half, b.cc_star,
              b.cc_work, b.cc_free, b.r_work, b.r_free)
             for b in [stats.overall] + list(stats.bins) ]
  keep_2 = flex.random_bool(n_all, 0.8)
  everything = flex.bool(n_all, True)
  full = dict([ (anomalous, get_stats(f_obs, f_model, flags, anomalous))
                for anomalous in [False, True] ])
  assert (full[False][0][3] == n_all), (full[False][0][3], n_all)
  for label, model_sel, flags_sel, shuffle in [
      ("model", keep, everything, False),
      ("model, other order", keep, everything, True),
      ("flags", everything, keep, False),
      ("model and flags", keep, keep_2, False) ]:
    both = model_sel & flags_sel
    f_model_part = f_model.select(model_sel)
    if (shuffle):
      f_model_part = f_model_part.select(
        flex.random_permutation(f_model_part.size()))
    for anomalous in [False, True]:
      # every array limited beforehand to the reflections present in all
      expected = get_stats(f_obs.select(both), f_model.select(both),
        flags.select(both), anomalous)
      result = get_stats(f_obs, f_model_part, flags.select(flags_sel),
        anomalous)
      assert (result == expected), (label, anomalous, result, expected)
      # these selections keep the lowest- and highest-resolution reflections,
      # so d_max, d_min, n_obs, n_uniq, CC1/2 and CC* are those of all the
      # data; CC(work), CC(free), R-work and R-free are not
      assert ([ row[:6] for row in result ] ==
              [ row[:6] for row in full[anomalous] ]), (label, anomalous,
              result, full[anomalous])
      assert (result[0][6:] != full[anomalous][0][6:]), (label, anomalous,
        result[0], full[anomalous][0])

if (__name__ == "__main__"):
  exercise_space_group_handling()
  exercise_fewer_model_reflections()
  print("OK")
