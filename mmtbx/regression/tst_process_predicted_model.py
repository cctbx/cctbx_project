from __future__ import division, print_function
import sys, os, time

from libtbx.test_utils import approx_equal
import iotbx.phil

import libtbx.load_env
data_dir = libtbx.env.under_dist(
  module_name="mmtbx",
  path=os.path.join("regression","pdbs"),
  test=os.path.isdir)

pae_data_dir = libtbx.env.under_dist(
  module_name="mmtbx",
  path="regression",
  test=os.path.isdir)

from iotbx.data_manager import DataManager
from mmtbx.process_predicted_model import split_model_into_compact_units, \
   get_cutoff_b_value, \
   get_b_values_from_plddt, get_rmsd_from_plddt, \
   process_predicted_model, master_phil_str, get_plddt_from_b, \
   convert_model_from_plddt_to_b, \
   convert_model_from_b_to_plddt

from mmtbx.domains_from_pae import parse_pae_file
master_phil = iotbx.phil.parse(master_phil_str)
params = master_phil.extract()

# For these tests, use defaults from original version of process_predicted_model
params.process_predicted_model.minimum_domain_length = 10
params.process_predicted_model.minimum_sequential_residues = 5
params.process_predicted_model.pae_power = 1
params.process_predicted_model.pae_cutoff = 5
params.process_predicted_model.pae_graph_resolution = 0.5



two_chains_model_file=os.path.join(data_dir,'two_chains.pdb')
model_file=os.path.join(data_dir,'fibronectin_af_ca_1358_1537.pdb')
pae_model_file=os.path.join(data_dir,'pae_model.pdb')
pae_file=os.path.join(pae_data_dir,'pae.json')

def tst_01(log = sys.stdout):


  # Check calculations of conversion between rmsd, plddt , and B values
  print("\nChecking conversions between rmsd, plddt and B-values", file = log)
  for maximum_rmsd, minimum_plddt, target_b in [
       (1.5, None, 59.2175263686),
       (None,0.7,59.2175263686),
       (1.5,0.7,59.2175263686),
       (1.0, None, 26.3189006083),
       (None,0.5,293.306328196),]:
    print()
    cutoff_b = get_cutoff_b_value(
      maximum_rmsd,
      minimum_plddt,
      log = log)
    print("maximum_rmsd: %s min plddt %s Cutoff B:  %.2f" %(
     maximum_rmsd, minimum_plddt,
     cutoff_b), file = log)
    assert approx_equal(cutoff_b, target_b)


  # Read in alphafold model and get pLDDT from B-value field
  print("\nReading in alphafold model with plddt values in B-value field",
    file = log)

  dm = DataManager()
  dm.set_overwrite(True)
  m = dm.get_model(model_file)
  pae_m = dm.get_model(pae_model_file)
  pae_matrix = parse_pae_file(pae_file)

  plddt_values = m.get_hierarchy().atoms().extract_b().deep_copy()
  print("\npLDDT mean:",plddt_values.min_max_mean().mean)
  assert approx_equal(plddt_values.min_max_mean().mean, 82.5931111111)

  # Multiply plddt_values by 0.01 (fractional)
  fractional_plddt = plddt_values * 0.01

  #  Convert plddt to b
  b_values = get_b_values_from_plddt(plddt_values)
  print("B-value mean:",b_values.min_max_mean().mean)
  assert approx_equal(b_values.min_max_mean().mean, 24.7254093338)

  # Convert b to plddt
  plddt = get_plddt_from_b(b_values)
  assert approx_equal(plddt,fractional_plddt)
  plddt = get_plddt_from_b(b_values, input_plddt_is_fractional=False)
  assert approx_equal(plddt,plddt_values)

  # Convert  plddt to rmsd
  rmsd_values = get_rmsd_from_plddt(plddt_values)
  print("RMSD mean:",rmsd_values.min_max_mean().mean)
  assert approx_equal(rmsd_values.min_max_mean().mean, 0.93559254135)

  # use process_predicted_model to convert plddt or rmsd to B return with
  #  mark_atoms_to_ignore_with_occ_zero

  print("\nConverting plddt to B values and using mark_atoms_to_ignore_with_occ_zero", file = log)
  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'plddt'
  params.process_predicted_model.remove_low_confidence_residues = True
  params.process_predicted_model.maximum_rmsd = 1.5
  params.process_predicted_model.split_model_by_compact_regions = True
  params.process_predicted_model.maximum_domains = 3


  model_info = process_predicted_model(m, params, mark_atoms_to_keep_with_occ_one= True)
  models = model_info.model_list
  for mm,vrms,target_vrms,n1,n2 in zip(models,model_info.vrms_list,[1.1855925413499029,1.1855925413499029],[85,87],[95,93]):
    model_occ_values = mm.get_hierarchy().atoms().extract_occ()
    assert model_occ_values.count(1) == n1
    assert model_occ_values.count(0) == n2
    assert approx_equal(vrms, target_vrms, eps=0.01)

  # use process_predicted_model to convert plddt or rmsd to B

  print("\nConverting plddt to B values", file = log)
  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'plddt'
  params.process_predicted_model.remove_low_confidence_residues = False
  params.process_predicted_model.split_model_by_compact_regions = False
  params.process_predicted_model.input_plddt_is_fractional = None

  model_info = process_predicted_model(m, params)
  model = model_info.model
  model_b_values = model.get_hierarchy().atoms().extract_b()
  assert approx_equal(b_values, model_b_values, eps = 0.02) # come back rounded

  print("\nConverting plddt to B in model in place", file = log)
  m = model.deep_copy()
  m.set_b_iso(plddt_values)
  convert_model_from_plddt_to_b(m)
  b = m.get_b_iso()
  assert approx_equal(b, b_values)

  print("\nConverting B to pLDDT in model in place, fractional=False ",
      file = log)
  m = model.deep_copy()
  m.set_b_iso(b_values)
  convert_model_from_b_to_plddt(m, input_plddt_is_fractional = False)
  plddt  = m.get_b_iso()
  assert approx_equal(plddt, plddt_values)

  print("\nConverting B to pLDDT in model in place, fractional=True ",
      file = log)
  m = model.deep_copy()
  m.set_b_iso(b_values)
  convert_model_from_b_to_plddt(m, input_plddt_is_fractional = True)
  plddt  = m.get_b_iso()
  assert approx_equal(plddt, 0.01*plddt_values)




  print("\nConverting fractional plddt to B values", file = log)
  ph = model.get_hierarchy().deep_copy()
  ph.atoms().set_b(fractional_plddt)
  test_model = model.as_map_model_manager().model_from_hierarchy(ph,
     return_as_model = True)
  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'plddt'
  params.process_predicted_model.remove_low_confidence_residues = False
  params.process_predicted_model.split_model_by_compact_regions = False
  params.process_predicted_model.input_plddt_is_fractional = None
  model_info = process_predicted_model(test_model, params)
  model = model_info.model
  model_b_values = model.get_hierarchy().atoms().extract_b()
  assert approx_equal(b_values, model_b_values, eps = 3) # come back very rounded

  ph = model.get_hierarchy().deep_copy()
  ph.atoms().set_b(rmsd_values)
  test_model = model.as_map_model_manager().model_from_hierarchy(ph,
     return_as_model = True)

  print("\nConverting rmsd to B values", file = log)
  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'rmsd'
  params.process_predicted_model.remove_low_confidence_residues = False
  params.process_predicted_model.split_model_by_compact_regions = False
  params.process_predicted_model.input_plddt_is_fractional = None
  model_info = process_predicted_model(test_model, params)
  model = model_info.model
  model_b_values = model.get_hierarchy().atoms().extract_b()
  assert approx_equal(b_values, model_b_values, eps = 0.5) # come back rounded

  print("B-values > 59: %s of %s" %(
     (model_b_values > 59).count(True), model_b_values.size()), file = log)

  print("\nConverting rmsd to B values and selecting rmsd < 1.5", file = log)
  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'rmsd'
  params.process_predicted_model.remove_low_confidence_residues = True
  params.process_predicted_model.maximum_rmsd = 1.5
  params.process_predicted_model.split_model_by_compact_regions = False
  params.process_predicted_model.input_plddt_is_fractional = None

  model_info = process_predicted_model(test_model, params)
  model = model_info.model
  print("Residues before: %s   After: %s " %(
    test_model.get_hierarchy().overall_counts().n_residues,
    model.get_hierarchy().overall_counts().n_residues,), file = log)

  # Check splitting model into domains
  print("\nSplitting model into domains", file = log)
  model_info = split_model_into_compact_units(model,
      adjust_domain_size = False,
      maximum_fraction_close = 0.5, log = log)

  chainid_list = model_info.chainid_list
  print("Segments found: %s" %(" ".join(chainid_list)), file = log)
  # The number of clusters in the 15 A map (5 or 6) depends on tiny changes
  # of structure factors. It was 5 (one segment); it is 6 since the table of
  # exponents used to compute structure factors with FFT is interpolated,
  # and the two segments are those found below with adjust_domain_size
  # (split at residues 1447/1448).
  assert len(chainid_list) == 2, len(chainid_list)

  # Check processing and splitting model into domains, adjusting domain size automatically
  print("\nProcessing and splitting model into domains", file = log)

  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'plddt'
  params.process_predicted_model.remove_low_confidence_residues = True
  params.process_predicted_model.maximum_rmsd = 1.5
  params.process_predicted_model.split_model_by_compact_regions = True
  params.process_predicted_model.maximum_domains = 3
  params.process_predicted_model.adjust_domain_size = True
  model_info = process_predicted_model(m,  params, log = log)

  chainid_list = model_info.chainid_list
  print("Segments found: %s" %(" ".join(chainid_list)), file = log)
  assert len(chainid_list) == 2


  mmm = model_info.model.as_map_model_manager()
  mmm.write_model('model_with_groupings.pdb')
  residue_count = []
  expected_residue_count =  [85, 87]
  for chainid in chainid_list:
    selection_string = "chain %s" %(chainid)
    ph = model_info.model.get_hierarchy()
    asc1 = ph.atom_selection_cache()
    sel = asc1.selection(selection_string)
    m1 = model_info.model.select(sel)
    n = m1.get_hierarchy().overall_counts().n_residues
    print("Residues in %s: %s" %(
      selection_string, n),
       file = log)
    residue_count.append(n)
  assert expected_residue_count == residue_count

  # Check processing and splitting model into domains
  print("\nProcessing and splitting model into domains without adjusting domain size", file = log)

  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'plddt'
  params.process_predicted_model.remove_low_confidence_residues = True
  params.process_predicted_model.maximum_rmsd = 1.5
  params.process_predicted_model.split_model_by_compact_regions = True
  params.process_predicted_model.maximum_domains = 3
  params.process_predicted_model.adjust_domain_size = False
  model_info = process_predicted_model(m,  params, log = log)

  chainid_list = model_info.chainid_list
  print("Segments found: %s" %(" ".join(chainid_list)), file = log)
  # two segments, see above: 6 clusters in the 15 A map
  assert len(chainid_list) == 2, len(chainid_list)


  mmm = model_info.model.as_map_model_manager()
  mmm.write_model('model_with_groupings.pdb')
  residue_count = []
  expected_residue_count = [84, 88] # was [172], see above
  for chainid in chainid_list:
    selection_string = "chain %s" %(chainid)
    ph = model_info.model.get_hierarchy()
    asc1 = ph.atom_selection_cache()
    sel = asc1.selection(selection_string)
    m1 = model_info.model.select(sel)
    n = m1.get_hierarchy().overall_counts().n_residues
    print("Residues in %s: %s" %(
      selection_string, n),
       file = log)
    residue_count.append(n)
  print(expected_residue_count,residue_count)
  assert expected_residue_count == residue_count

  # Now process and use pae model and pae model file
  print("\nProcessing and splitting model into domains with pae", file = log)


  params.process_predicted_model.maximum_fraction_close = 0.5
  params.process_predicted_model.b_value_field_is = 'plddt'
  params.process_predicted_model.remove_low_confidence_residues = True
  params.process_predicted_model.maximum_rmsd = 0.7
  params.process_predicted_model.split_model_by_compact_regions = True
  params.process_predicted_model.maximum_domains = 3
  params.process_predicted_model.pae_power= 2
  model_info = process_predicted_model(pae_m,  params, pae_matrix = pae_matrix,
     log = log)

def tst_02(log = sys.stdout):


  # Split into domains with chunks
  print("\nSplitting into domains with chunks",
    file = log)

  dm = DataManager()
  dm.set_overwrite(True)
  model = dm.get_model(model_file)
  model.add_crystal_symmetry_if_necessary()

  # Check splitting model into domains
  print("\nSplitting model into domains", file = log)
  model_info = split_model_into_compact_units(model,
      break_into_chunks_if_length_is = model.overall_counts().n_residues,
      chunk_size = 70,
      overlap_size =  50,
      adjust_domain_size = True,
      maximum_fraction_close = 0.5, log = log)

  chainid_list = model_info.chainid_list
  print("Segments found: %s" %(" ".join(chainid_list)), file = log)
  assert len(chainid_list) == 2

def tst_03():
  from mmtbx.process_predicted_model import restore_true_except_at_ends
  from scitbx.array_family import flex
  a = flex.bool((0,0,0,1,0,1,1,0,0,0,1,1,1,0,0))
  restore_true_except_at_ends(a)
  print(list(a))
  assert list(a) == [False, False, False, True, True, True, True, True, True, True, True, True, True, False, False]

def tst_04(log = sys.stdout):


  # Run on model with multiple chain IDs
  print("\nModel with multiple chain IDs",
    file = log)

  # two_chains_model_file

  # Check splitting model into domains
  print("\nSplitting model with 2 chains into domains", file = log)

  from iotbx.cli_parser import run_program
  from mmtbx.programs import process_predicted_model as run

  args = "%s minimum_domain_length=10 minimum_sequential_residues=5 pae_power=1 pae_cutoff=5 pae_graph_resolution=0.5" %(two_chains_model_file)



  args = args.split()

  pp = run_program(program_class=run.Program,args=args)
  assert pp.processed_model.overall_counts().n_residues == 172
  assert pp.processed_model.chain_ids() == ['B1','B2']

def tst_05():
  # PAE defaults left unset are reported in the log, not on stdout
  from io import StringIO
  import contextlib
  params = master_phil.extract()
  params.process_predicted_model.split_model_by_compact_regions = False
  dm = DataManager()
  dm.set_overwrite(True)
  m = dm.get_model(model_file)
  log = StringIO()
  stdout = StringIO()
  with contextlib.redirect_stdout(stdout):
    process_predicted_model(m, params, log = log)
  assert "Minimum_domain_length" in log.getvalue()
  assert "Minimum_domain_length" not in stdout.getvalue()

def run_program_for_domains(extra_args, model = pae_model_file):
  """ Run the program on a model with extra_args. Return the number of
  residues in each chain of the processed model. """
  from io import StringIO
  from iotbx.cli_parser import run_program
  from mmtbx.programs import process_predicted_model as run
  args = ("%s minimum_domain_length=10 minimum_sequential_residues=5 "
    "pae_power=1 pae_cutoff=5 pae_graph_resolution=0.5 "
    "write_files=False" %(model)).split()
  pp = run_program(program_class=run.Program, args=args + extra_args,
    logger=StringIO())
  m = pp.processed_model
  return [m.apply_selection_string("chain '%s'" %(chain_id)).overall_counts(
    ).n_residues for chain_id in m.chain_ids()]

def tst_06():
  """ A PAE file that is named but is not there (or is a directory) stops
  the run if the model is to be split into domains (the PAE matrix gives
  119 and 180 residues, no matrix gives 299). Without splitting, the run
  completes. """
  from libtbx.utils import Sorry
  found = run_program_for_domains(["pae_file=%s" %(pae_file)])
  assert found == [119, 180], found
  pae_dir = "tst_06_pae_dir.json"
  if not os.path.isdir(pae_dir):
    os.mkdir(pae_dir)
  for name in ("tst_06_no_such_pae.json", pae_dir):
    assert not os.path.isfile(name), name
    try:
      found = run_program_for_domains(["pae_file=%s" %(name)])
    except Sorry as e:
      assert "PAE file" in str(e) and name in str(e), str(e)
    else:
      raise AssertionError("no Sorry for pae_file=%s: domains %s" %(
        name, found))
    found = run_program_for_domains(["pae_file=%s" %(name),
      "split_model_by_compact_regions=False"])
    assert found == [299], (name, found)

def tst_07():
  """ A PAE file with a model that has two chains gives the Sorry about
  multiple chains. """
  from libtbx.utils import Sorry
  two_chains = "tst_07_two_chains.pdb"
  with open(pae_model_file) as f:
    lines = [line for line in f.readlines() if line.startswith("ATOM")]
  with open(two_chains, "w") as f:
    f.write("".join(lines))
    f.write("".join([line[:21] + "B" + line[22:] for line in lines]))
  try:
    found = run_program_for_domains(["pae_file=%s" %(pae_file)],
      model = two_chains)
  except Sorry as e:
    assert "multiple chains" in str(e), str(e)
  else:
    raise AssertionError("no Sorry for two chains and a PAE file: %s" %(
      found))

def tst_08():
  """ A PAE file with an empty matrix gives a Sorry with the shape of the
  matrix and the number of residues in the model. """
  from libtbx.utils import Sorry
  empty_pae = "tst_08_empty_pae.json"
  with open(empty_pae, "w") as f:
    f.write('{"pae": []}')
  try:
    found = run_program_for_domains(["pae_file=%s" %(empty_pae)])
  except Sorry as e:
    assert "(0,)" in str(e) and "309" in str(e), str(e)
  else:
    raise AssertionError("no Sorry for an empty PAE matrix: %s" %(found))

if __name__ == "__main__":

  t0 = time.time()
  tst_01()
  tst_02()
  tst_03()
  tst_04()
  tst_05()
  tst_06()
  tst_07()
  tst_08()
  print ("Time:", time.time()-t0)
  print ("OK")
