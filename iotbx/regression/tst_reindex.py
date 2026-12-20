from __future__ import absolute_import, division, print_function

import libtbx.load_env
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out
import os

def exercise():
  hkl_file = libtbx.env.find_in_repositories(
    relative_path="phenix_regression/reflection_files/1yjp.mtz",
    test=os.path.isfile)
  if (hkl_file is None):
    print("Skipping")
    return
  from iotbx.command_line import reindex
  from iotbx import file_reader
  output_file = reindex.run(args=[hkl_file, "change_of_basis=c,b,a",
    "output_file=tmp666.mtz"], out=null_out())
  assert os.path.isfile(output_file)
  arrays_in = file_reader.any_file(hkl_file).file_server.miller_arrays
  arrays_out = file_reader.any_file(output_file).file_server.miller_arrays
  assert (approx_equal(arrays_in[0].unit_cell().parameters(),
    (21.937, 4.866, 23.477, 90.0, 107.08, 90.0), eps=0.001))
  assert (approx_equal(arrays_out[0].unit_cell().parameters(),
    (23.477, 4.866, 21.937, 90.0, 107.08, 90.0), eps=0.001))
  assert (arrays_out[0].info().labels == ["FOBS_X","SIGFOBS_X"])

def exercise_many_arrays():
  # 28 arrays: one-letter temporary labels reached H at the 8th array and
  # ended at the 26th, and a column named F met the temporary label of the 6th
  from cctbx import crystal, miller, sgtbx
  from iotbx.command_line import reindex
  from iotbx import file_reader
  cs = crystal.symmetry((50,60,70,90,90,90), "P 21 21 21")
  ms = miller.build_set(cs, anomalous_flag=False, d_min=4.0)
  d = ms.d_spacings().data()
  f_obs = ms.array(data=d*10, sigmas=d).set_observation_type_xray_amplitude()
  mtz_dataset = f_obs.as_mtz_dataset(column_root_label="F")
  for k in range(1, 7):
    mtz_dataset.add_miller_array(
      ms.array(data=d*k).set_observation_type_xray_amplitude(),
      column_root_label="COL%d" % k)
  h = ms.indices().as_vec3_double().parts()[0].iround()
  mtz_dataset.add_miller_array(
    ms.array(data=h % 20), column_root_label="FreeR_flag")
  ms_anom = miller.build_set(cs, anomalous_flag=True, d_min=4.0)
  d_anom = ms_anom.d_spacings().data()
  l_anom = ms_anom.indices().as_vec3_double().parts()[2]
  mtz_dataset.add_miller_array(
    ms_anom.array(data=d_anom*100+l_anom, sigmas=d_anom
      ).set_observation_type_xray_intensity(),
    column_root_label="I")
  mtz_dataset.add_miller_array(
    ms.array(data=d*9).set_observation_type_xray_amplitude(),
    column_root_label="COL9")
  for k in range(10, 28):
    mtz_dataset.add_miller_array(
      ms.array(data=d*k).set_observation_type_xray_amplitude(),
      column_root_label="COL%d" % k)
  mtz_dataset.mtz_object().write("tst_reindex_many.mtz")
  output_file = reindex.run(args=["tst_reindex_many.mtz",
    "change_of_basis=b,c,a", "output_file=tst_reindex_many_out.mtz"],
    out=null_out())
  arrays_in = file_reader.any_file(
    "tst_reindex_many.mtz").file_server.miller_arrays
  arrays_out = file_reader.any_file(output_file).file_server.miller_arrays
  assert len(arrays_in) == 28
  assert len(arrays_out) == 28
  cb_op = sgtbx.change_of_basis_op("b,c,a")
  for a_in, a_out in zip(arrays_in, arrays_out):
    assert a_out.info().labels == a_in.info().labels
    assert approx_equal(a_out.unit_cell().parameters(), (60,70,50,90,90,90))
    assert a_out.anomalous_flag() == a_in.anomalous_flag()
    expected, found = a_in.change_basis(cb_op).map_to_asu().common_sets(
      a_out.map_to_asu())
    assert found.size() == a_out.size() == a_in.size()
    if a_in.is_integer_array():
      assert found.data().all_eq(expected.data())
    else:
      assert approx_equal(found.data(), expected.data())
    if a_in.sigmas() is not None:
      assert approx_equal(found.sigmas(), expected.sigmas())
  assert arrays_out[0].info().labels == ["F", "SIGF"]
  assert arrays_out[7].info().labels == ["FreeR_flag"]
  assert arrays_out[8].info().labels == ["I(+)", "SIGI(+)", "I(-)", "SIGI(-)"]

def exercise_input_labels_like_temporary_ones():
  # input labels that equal the labels used while writing
  from cctbx import crystal, miller
  from iotbx.command_line import reindex
  from iotbx import file_reader
  cs = crystal.symmetry((50,60,70,90,90,90), "P 21 21 21")
  ms = miller.build_set(cs, anomalous_flag=False, d_min=4.0)
  d = ms.d_spacings().data()
  f_obs = ms.array(data=d).set_observation_type_xray_amplitude()
  f_obs_sigmas = ms.array(
    data=d*10, sigmas=d).set_observation_type_xray_amplitude()
  mtz_dataset = f_obs.as_mtz_dataset(column_root_label="tmp1")
  mtz_dataset.add_miller_array(f_obs, column_root_label="ALT")
  mtz_dataset.mtz_object().write("tst_reindex_tmp1.mtz")
  mtz_dataset = f_obs_sigmas.as_mtz_dataset(column_root_label="SIGtmp0")
  mtz_dataset.mtz_object().write("tst_reindex_sigtmp0.mtz")
  mtz_dataset = f_obs.as_mtz_dataset(column_root_label="tmp_1")
  mtz_dataset.add_miller_array(f_obs, column_root_label="tmp")
  mtz_dataset.mtz_object().write("tst_reindex_tmp_1.mtz")
  for prefix, expected_labels in [
        ("tst_reindex_tmp1", [["tmp1"], ["ALT"]]),
        ("tst_reindex_sigtmp0", [["SIGtmp0", "SIGSIGtmp0"]]),
        ("tst_reindex_tmp_1", [["tmp_1"], ["tmp"]])]:
    arrays_in = file_reader.any_file(
      prefix + ".mtz").file_server.miller_arrays
    assert [a.info().labels for a in arrays_in] == expected_labels
    output_file = reindex.run(args=[prefix + ".mtz",
      "change_of_basis=b,c,a", "output_file=%s_out.mtz" % prefix],
      out=null_out())
    arrays_out = file_reader.any_file(output_file).file_server.miller_arrays
    assert [a.info().labels for a in arrays_out] == expected_labels
    for a_out in arrays_out:
      assert approx_equal(a_out.unit_cell().parameters(), (60,70,50,90,90,90))

if (__name__ == "__main__"):
  exercise_many_arrays()
  exercise_input_labels_like_temporary_ones()
  exercise()
  print("OK")
