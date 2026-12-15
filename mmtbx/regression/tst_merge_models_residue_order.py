from io import StringIO
import iotbx.pdb
from cctbx import crystal
from scitbx.array_family import flex
from libtbx.test_utils import approx_equal
from mmtbx.building import merge_models

def exercise_negative_residue_numbers():
  """
  merge_models takes each residue from the input model that fits the map
  best there. Two models of a straight CA-only chain numbered -5 to 12 are
  merged; model 2 is model 1 moved by 0.85 A in y. The map is calculated
  from the first 7 residues of model 1 and the last 11 of model 2, so the
  merged model has these coordinates, residue by residue, in input order.
  """
  crystal_symmetry = crystal.symmetry((84, 40, 40, 90, 90, 90), "P 1")
  d_min = 1.35
  atom_line = \
    "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 10.00           C"
  ensemble_lines = [
    iotbx.pdb.format_cryst1_record(crystal_symmetry = crystal_symmetry)]
  answer_lines = []
  answer = [] # (residue number, xyz) expected in the merged model
  for model_id, y in ((1, 13.), (2, 13.85)):
    ensemble_lines.append("MODEL     %4d" %(model_id))
    for i in range(18):
      resseq = i - 5
      xyz = (6. + 3.8 * i, y, 13.)
      line = atom_line %(i + 1, resseq, xyz[0], xyz[1], xyz[2])
      ensemble_lines.append(line)
      if (model_id == 1 and i < 7) or (model_id == 2 and i >= 7):
        answer_lines.append(line)
        answer.append((resseq, xyz))
    ensemble_lines.append("ENDMDL")
  answer_hierarchy = iotbx.pdb.input(source_info = None,
    lines = flex.std_string(answer_lines)).construct_hierarchy()
  fft_map = answer_hierarchy.extract_xray_structure(
    crystal_symmetry = crystal_symmetry).structure_factors(
      d_min = d_min).f_calc().fft_map(resolution_factor = 0.25)
  fft_map.apply_sigma_scaling()
  merged_hierarchy, pdb_out = merge_models.run(
    map_data = fft_map.real_map_unpadded().as_double(),
    pdb_hierarchy = iotbx.pdb.input(source_info = None,
      lines = flex.std_string(ensemble_lines)).construct_hierarchy(),
    crystal_symmetry = crystal_symmetry,
    resolution = d_min,
    out = StringIO())
  merged = []
  for atom in merged_hierarchy.atoms():
    merged.append((atom.parent().parent().resseq_as_int(), atom.xyz))
  assert len(merged) == len(answer), (merged, answer)
  for (resseq, xyz), (answer_resseq, answer_xyz) in zip(merged, answer):
    assert resseq == answer_resseq, (merged, answer)
    assert approx_equal(xyz, answer_xyz, eps = 0.001), (merged, answer)

def exercise_identical_models():
  """
  Models 1 and 2 are identical, so they have the same score. Model 3 is
  3 A away from them in y, and the map is calculated from it. With
  max_keep = 1 only the model with the highest score is kept, and the
  merged model is model 3.
  """
  crystal_symmetry = crystal.symmetry((84, 40, 40, 90, 90, 90), "P 1")
  d_min = 1.35
  atom_line = \
    "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 10.00           C"
  ensemble_lines = [
    iotbx.pdb.format_cryst1_record(crystal_symmetry = crystal_symmetry)]
  answer_lines = []
  answer = [] # (residue number, xyz) expected in the merged model
  for model_id, y in ((1, 13.), (2, 13.), (3, 16.)):
    ensemble_lines.append("MODEL     %4d" %(model_id))
    for i in range(18):
      xyz = (6. + 3.8 * i, y, 13.)
      line = atom_line %(i + 1, i + 1, xyz[0], xyz[1], xyz[2])
      ensemble_lines.append(line)
      if model_id == 3:
        answer_lines.append(line)
        answer.append((i + 1, xyz))
    ensemble_lines.append("ENDMDL")
  answer_hierarchy = iotbx.pdb.input(source_info = None,
    lines = flex.std_string(answer_lines)).construct_hierarchy()
  fft_map = answer_hierarchy.extract_xray_structure(
    crystal_symmetry = crystal_symmetry).structure_factors(
      d_min = d_min).f_calc().fft_map(resolution_factor = 0.25)
  fft_map.apply_sigma_scaling()
  merged_hierarchy, pdb_out = merge_models.run(
    map_data = fft_map.real_map_unpadded().as_double(),
    pdb_hierarchy = iotbx.pdb.input(source_info = None,
      lines = flex.std_string(ensemble_lines)).construct_hierarchy(),
    crystal_symmetry = crystal_symmetry,
    resolution = d_min,
    max_keep = 1,
    out = StringIO())
  merged = []
  for atom in merged_hierarchy.atoms():
    merged.append((atom.parent().parent().resseq_as_int(), atom.xyz))
  assert len(merged) == len(answer), (merged, answer)
  for (resseq, xyz), (answer_resseq, answer_xyz) in zip(merged, answer):
    assert resseq == answer_resseq, (merged, answer)
    assert approx_equal(xyz, answer_xyz, eps = 0.001), (merged, answer)

if __name__ == "__main__":
  exercise_negative_residue_numbers()
  exercise_identical_models()
  print("OK")
