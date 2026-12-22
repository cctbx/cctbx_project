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
   convert_model_from_b_to_plddt, split_model_by_chainid, \
   get_short_segments_in_selection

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

def renumbered_pae_model(file_name, block = None, gap_after = None):
  """ pae_model.pdb with the same atoms in the same order, renumbered.
  block = (first, last): residues first to last become (first - 1)A,
  (first - 1)B, ... and later residues are numbered on without a gap.
  gap_after = n: residues after n are numbered 10 higher. """
  with open(pae_model_file) as f:
    lines = f.readlines()
  letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
  new_lines = []
  for line in lines:
    if line.startswith("ATOM") or line.startswith("HETATM"):
      n = int(line[22:26])
      icode = " "
      if block is not None:
        first, last = block
        if first <= n <= last:
          icode = letters[n - first]
          n = first - 1
        elif n > last:
          n -= last + 1 - first
      if gap_after is not None and n > gap_after:
        n += 10
      line = line[:22] + "%4d%s" %(n, icode) + line[27:]
    new_lines.append(line)
  with open(file_name, "w") as f:
    f.write("".join(new_lines))
  return file_name

def domains_by_ca(model_file, extra_args = None):
  """ Split model_file into domains with the PAE matrix. Return the domain
  of each CA atom (keyed by its coordinates) and the residue IDs of the
  processed model, and check that every atom has the residue ID it has in
  model_file and that the domain models have the same residue IDs. """
  from io import StringIO
  from iotbx.cli_parser import run_program
  from mmtbx.programs import process_predicted_model as run
  args = ("%s pae_file=%s minimum_domain_length=10 "
    "minimum_sequential_residues=5 pae_power=1 pae_cutoff=5 "
    "pae_graph_resolution=0.5 write_files=False" %(model_file,
    pae_file)).split() + (extra_args or [])
  pp = run_program(program_class=run.Program, args=args, logger=StringIO())
  m = pp.processed_model
  input_resid = resid_of_each_atom(model_file)
  # each domain model has the residues of its chain in the processed model
  resids_of_chain = {}
  for chain in m.get_hierarchy().chains():
    if not chain.id in resids_of_chain:
      resids_of_chain[chain.id] = []
    resids_of_chain[chain.id].extend(
      [rg.resid() for rg in chain.residue_groups()])
  domain_resids = sorted([[rg.resid() for rg in
    domain.get_hierarchy().residue_groups()] for domain in pp.model_list])
  assert domain_resids == sorted(resids_of_chain.values()), (
    [len(r) for r in domain_resids],
    [len(r) for r in resids_of_chain.values()])
  domain_of_ca = {}
  resids = []
  for chain in m.get_hierarchy().chains():
    for rg in chain.residue_groups():
      resids.append(rg.resid())
      for at in rg.atoms():
        assert input_resid[atom_key(at)] == rg.resid(), (at.name, rg.resid())
        if at.name.strip() == "CA":
          domain_of_ca[at.xyz] = chain.id
  return domain_of_ca, resids

def resid_of_each_atom(model_file = None, text = None):
  """ Residue ID of each atom of a model (keyed by name and coordinates) """
  dm = DataManager()
  dm.set_overwrite(True)
  if text is not None:
    dm.process_model_str("model_text", text)
    m = dm.get_model("model_text")
  else:
    m = dm.get_model(model_file)
  resid_of = {}
  for rg in m.get_hierarchy().residue_groups():
    for at in rg.atoms():
      resid_of[atom_key(at)] = rg.resid()
  return resid_of

def atom_key(at):
  """ Name and coordinates of an atom (to 0.001 A) """
  return (at.name, tuple([round(x, 3) for x in at.xyz]))

def tst_12():
  """ Splitting into domains with a PAE matrix follows the residues, not
  their numbers: residues with insertion codes or a gap in the numbering
  give the same domains as the original numbering (119 and 180 residues),
  and keep their residue IDs, also with two low-confidence incomplete
  residues numbered 1000 (removed before splitting), one after residue 50
  and one at the end, added. """
  from collections import Counter
  ref, ref_resids = domains_by_ca(pae_model_file)
  assert sorted(Counter(ref.values()).values()) == [119, 180], Counter(
    ref.values())
  for file_name, kw in (("tst_12_icodes.pdb", {"block": (101, 120)}),
      ("tst_12_gap.pdb", {"gap_after": 150})):
    renumbered_pae_model(file_name, **kw)
    found, resids = domains_by_ca(file_name)
    assert found == ref, (file_name, sorted(Counter(found.values()).items()))
    expected_resids = set()
    dm = DataManager()
    dm.set_overwrite(True)
    for rg in dm.get_model(file_name).get_hierarchy().residue_groups():
      expected_resids.add(rg.resid())
    assert len(resids) == len(set(resids)) == 299, (file_name, len(resids))
    assert set(resids) <= expected_resids, (file_name,
      sorted(set(resids) - expected_resids)[:5])
    if "block" in kw:
      assert " 100A" in resids and " 100T" in resids, resids[95:125]
  # insertion codes and two low-confidence residues numbered 1000
  with open("tst_12_icodes.pdb") as f:
    lines = f.readlines()
  side_chain = [line for line in lines if line.startswith("ATOM") and
    int(line[22:26]) == 5 and
    not line[12:16].strip() in ("N", "CA", "C", "O")]
  assert side_chain
  extra = []
  for shift in (5., 10.):
    extra.append([line[:22] + "1000 " + line[27:30] + "%8.3f" %(
      float(line[30:38]) + shift) + line[38:60] + " 10.00" + line[66:]
      for line in side_chain])
  # one after residue 50 and one after the last residue
  i = max([k for k, line in enumerate(lines) if line.startswith("ATOM") and
    line[22:27] == "  50 "])
  j = max([k for k, line in enumerate(lines) if line.startswith("ATOM")])
  with open("tst_12_icodes_repeats.pdb", "w") as f:
    f.write("".join(lines[:i + 1] + extra[0] + lines[i + 1:j + 1] +
      extra[1] + lines[j + 1:]))
  found, resids = domains_by_ca("tst_12_icodes_repeats.pdb")
  assert found == ref, sorted(Counter(found.values()).items())
  assert not "1000 " in resids, resids[-5:]

def tst_13():
  """ Splitting into compact domains (no PAE matrix) follows the residues:
  residues 1443-1453 of the fibronectin model renumbered 1442A-1442K give
  the same two domains (85 and 87 residues) with their residue IDs kept. """
  from io import StringIO
  def domains(text):
    dm = DataManager()
    dm.set_overwrite(True)
    dm.process_model_str("model", text)
    p = master_phil.extract()
    p.process_predicted_model.split_model_by_compact_regions = True
    p.process_predicted_model.b_value_field_is = "plddt"
    p.process_predicted_model.domain_size = 15
    result = process_predicted_model(dm.get_model("model"), p,
      log = StringIO())
    found = {}
    for chain in result.model.get_hierarchy().chains():
      for rg in chain.residue_groups():
        for at in rg.atoms():
          found[at.xyz] = (chain.id, rg.resid())
    return found
  with open(model_file) as f:
    lines = f.readlines()
  new_lines = []
  for line in lines:
    if line.startswith("ATOM"):
      n = int(line[22:26])
      icode = " "
      if 1443 <= n <= 1453:
        icode = "ABCDEFGHIJK"[n - 1443]
        n = 1442
      elif n > 1453:
        n -= 11
      line = line[:22] + "%4d%s" %(n, icode) + line[27:]
    new_lines.append(line)
  ref = domains("".join(lines))
  found = domains("".join(new_lines))
  input_resid = resid_of_each_atom(text = "".join(new_lines))
  for xyz in found:
    assert found[xyz][1] == input_resid[(" CA ", tuple([round(x, 3)
      for x in xyz]))], found[xyz]
  ref_chains = sorted([v[0] for v in ref.values()])
  assert [ref_chains.count(c) for c in sorted(set(ref_chains))] == [85, 87]
  assert sorted(found) == sorted(ref)
  for xyz in ref:
    assert found[xyz][0] == ref[xyz][0], (ref[xyz], found[xyz])
  resids = [v[1] for v in found.values()]
  assert "1442A" in resids and "1442K" in resids, sorted(resids)[80:100]

def tst_14():
  """ Domain splitting with insertion codes and residues without CA (low-
  confidence residues kept, as residues without CA are otherwise removed):
  (a) PAE matrix: a residue without CA after residue 154 (154A) or after the
  last residue keeps all its atoms and the domains are unchanged;
  (b) compact domains in chunks: a residue without CA and an insertion code
  elsewhere: every atom kept, residue IDs kept;
  (c) PAE matrix, 8 residues (one with an insertion code), all in a domain
  shorter than minimum_domain_length: no domains and no error; and without
  a PAE matrix, when no domains are found: residue IDs kept;
  (d) PAE matrix, two residue numbers swapped: each residue in the domain
  of its place in the matrix;
  (e) PAE matrix, numbers 1-12 used twice (not renumbered, as residue IDs
  repeat; the log says so): each residue in one domain;
  (f) PAE matrix, residues 1-25 with no CA in residue 13 (between the two
  domains): residue 13 kept, with residue 12; and with residues 26-30 in a
  domain too short to keep: the log gives the final total of 25;
  (g) PAE matrix, residues 1-25 with no CA in residue 1: all residues
  kept, residue 1 with residue 2 and before it;
  (h) as (g) with a last residue without CA that repeats ID 14: all
  residues kept; and with first and last residues without CA, both numbered
  0 with the same atoms in different places: each kept in its place;
  (i) PAE matrix, residues 1-25 with no CA in residue 13, and a last
  residue that repeats ID 3 and the coordinates of its first atom (N):
  residue 13 kept after residue 12;
  (j) compact domains (no PAE matrix), residues 1-25 with no CA in residue
  13 and an insertion code on residue 20: every atom kept;
  (k) PAE matrix, residues 1-25 with no CA in residue 13 and two waters
  numbered 20 (same atoms, different places) after residues 20 and 22, in
  the second domain: every atom kept once; and the same with the two
  waters in the same place;
  (l) add_residues_without_ca_or_p, residues 1-20 with no CA in residue 13,
  and a copy of residue 12 (same ID and atoms, 5 A away) at the end; the
  result has the copy but not residue 12: residue 13 is not added (the
  residue before it is not in the result). """
  from io import StringIO
  from collections import Counter
  import numpy
  keep = ["remove_low_confidence_residues=False"]
  # (a)
  with open(pae_model_file) as f:
    lines = f.readlines()
  last = max([int(line[22:26]) for line in lines if line.startswith("ATOM")])
  ref, ref_resids = domains_by_ca(pae_model_file, extra_args = keep)
  for after in (154, last):
    extra = [line[:26] + "A" + line[27:30] + "%8.3f" %(
       float(line[30:38]) + 0.5) + line[38:] for line in lines
       if line.startswith("ATOM") and int(line[22:26]) == after and
       not line[12:16].strip() in ("N", "CA", "C", "O")][:2]
    assert len(extra) == 2, (after, extra)
    new_lines = []
    for line in lines:
      if extra and ((line.startswith("ATOM") and
          int(line[22:26]) == after + 1) or line.startswith("TER") or
          line.startswith("END")):
        new_lines += extra  # after the last atom of residue after
        extra = []
      new_lines.append(line)
    with open("tst_14_extra.pdb", "w") as f:
      f.write("".join(new_lines))
    found, resids = domains_by_ca("tst_14_extra.pdb", extra_args = keep)
    assert found == ref, (after, sorted(Counter(found.values()).items()))
    assert len(resids) == len(set(resids)) == len(ref_resids) + 1, (
      after, len(resids), len(ref_resids))
    assert set(resids) == set(ref_resids + ["%4dA" %(after)]), after
  # (b)
  with open(model_file) as f:
    lines = f.readlines()
  new_lines = []
  for line in lines:
    if line.startswith("ATOM"):
      n = int(line[22:26])
      if n == 1418:
        line = line[:12] + " CB " + line[16:]  # no CA in this residue
      elif n == 1500:
        line = line[:26] + "A" + line[27:]
    new_lines.append(line)
  dm = DataManager()
  dm.set_overwrite(True)
  dm.process_model_str("model_b", "".join(new_lines))
  m = dm.get_model("model_b")
  p = master_phil.extract()
  p.process_predicted_model.split_model_by_compact_regions = True
  p.process_predicted_model.b_value_field_is = "plddt"
  p.process_predicted_model.remove_low_confidence_residues = False
  p.process_predicted_model.break_into_chunks_if_length_is = 100
  p.process_predicted_model.chunk_size = 120
  p.process_predicted_model.overlap_size = 60
  result = process_predicted_model(m, p, log = StringIO())
  resids = [rg.resid() for rg in result.model.get_hierarchy().residue_groups()]
  input_resid = resid_of_each_atom(text = "".join(new_lines))
  for rg in result.model.get_hierarchy().residue_groups():
    for at in rg.atoms():
      assert input_resid[atom_key(at)] == rg.resid(), rg.resid()
  assert result.model.get_number_of_atoms() == m.get_number_of_atoms() == 180, (
    result.model.get_number_of_atoms())
  assert "1418 " in resids and "1500A" in resids, resids
  # (c)
  dm = DataManager()
  dm.set_overwrite(True)
  m = dm.get_model(pae_model_file).apply_selection_string("resseq 1:8")
  ph = m.get_hierarchy()
  for rg in list(ph.residue_groups())[4:]:
    rg.resseq = "%4d" %(rg.resseq_as_int() - 1)
    rg.icode = "A" if rg.resseq_as_int() == 4 else rg.icode
  ids = [rg.resid() for rg in ph.residue_groups()]
  assert len(set(ids)) == 8 and "   4A" in ids, ids
  m = m.as_map_model_manager().model_from_hierarchy(ph, return_as_model = True)
  p = master_phil.extract()
  p.process_predicted_model.split_model_by_compact_regions = True
  p.process_predicted_model.b_value_field_is = "plddt"
  p.process_predicted_model.minimum_domain_length = 10
  result = process_predicted_model(m, p, pae_matrix = numpy.ones((8, 8)),
    log = StringIO())
  assert result.model_list == [], result.model_list
  # no PAE matrix and a domain finder that finds nothing: no domains, and
  #  the model returned has its own residue IDs (not the numbers 1 to 8
  #  used in looking for domains)
  import mmtbx.process_predicted_model as ppm
  p = master_phil.extract()
  p.process_predicted_model.split_model_by_compact_regions = True
  p.process_predicted_model.b_value_field_is = "plddt"
  p.process_predicted_model.remove_low_confidence_residues = False
  finder = ppm.split_model_into_compact_units
  ppm.split_model_into_compact_units = lambda *args, **kw: None
  try:
    log = StringIO()
    result = process_predicted_model(m, p, log = log)
  finally:
    ppm.split_model_into_compact_units = finder
  assert "Residues numbered 1 to 8 in order" in log.getvalue()
  assert result.model_list == [], result.model_list
  found_ids = [rg.resid() for rg in
    result.model.get_hierarchy().residue_groups()]
  assert found_ids == ids, (found_ids, ids)
  # (d) and (e): 24 residues, matrix with residues 1-12 and 13-24 together
  pae_matrix = numpy.full((24, 24), 30.)
  pae_matrix[:12, :12] = 1.
  pae_matrix[12:, 12:] = 1.
  for case, new_number in (("d", {12:13, 13:12}),
      ("e", dict([(i, i - 12) for i in range(13, 25)]))):
    dm = DataManager()
    dm.set_overwrite(True)
    m = dm.get_model(pae_model_file).apply_selection_string("resseq 1:24")
    ph = m.get_hierarchy()
    for rg in ph.residue_groups():
      rg.resseq = "%4d" %(new_number.get(rg.resseq_as_int(),
        rg.resseq_as_int()))
    m = m.as_map_model_manager().model_from_hierarchy(ph,
      return_as_model = True)
    xyz_list = [rg.atoms()[0].xyz for rg in ph.residue_groups()]
    p = master_phil.extract()
    p.process_predicted_model.split_model_by_compact_regions = True
    p.process_predicted_model.b_value_field_is = "plddt"
    p.process_predicted_model.remove_low_confidence_residues = False
    p.process_predicted_model.minimum_domain_length = 10
    log = StringIO()
    result = process_predicted_model(m, p, pae_matrix = pae_matrix,
      log = log)
    assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
      case, result.model.get_number_of_atoms(), m.get_number_of_atoms())
    # renumbered for (d) (numbers out of order), not for (e) (IDs repeat)
    assert ("Residues numbered 1 to 24 in order" in log.getvalue()) == (
      case == "d"), case
    chain_of_xyz = {}
    for chain in result.model.get_hierarchy().chains():
      for rg in chain.residue_groups():
        chain_of_xyz[rg.atoms()[0].xyz] = chain.id
    chains = [chain_of_xyz[xyz] for xyz in xyz_list]
    if case == "e":
      # the log says why; each residue is in one domain (here the same
      # one, as residues are taken by number and 1-12 are used twice)
      assert ("Residues not renumbered for splitting into domains " +
        "(insertion codes or numbers out of order) as residue ID '1' is " +
        "not found exactly once") in log.getvalue(), log.getvalue()
      assert len(chain_of_xyz) == 24 and len(set(chains)) == 1, chains
      continue
    assert "Residues not renumbered" not in log.getvalue()
    assert len(set(chains[:12])) == len(set(chains[12:])) == 1 and \
      chains[0] != chains[12], (case, chains)

  # (f)
  dm = DataManager()
  dm.set_overwrite(True)
  m = dm.get_model(pae_model_file).apply_selection_string(
    "resseq 1:25 and not (resseq 13 and name N or resseq 13 and name CA " +
    "or resseq 13 and name C or resseq 13 and name O)")
  p = master_phil.extract()
  p.process_predicted_model.split_model_by_compact_regions = True
  p.process_predicted_model.b_value_field_is = "plddt"
  p.process_predicted_model.remove_low_confidence_residues = False
  p.process_predicted_model.minimum_domain_length = 10
  result = process_predicted_model(m, p, pae_matrix = pae_matrix,
    log = StringIO())
  assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
    result.model.get_number_of_atoms(), m.get_number_of_atoms())
  chain_of = {}
  for chain in result.model.get_hierarchy().chains():
    for rg in chain.residue_groups():
      chain_of[rg.resseq_as_int()] = chain.id
  assert chain_of[13] == chain_of[12] != chain_of[14], chain_of
  # and with residues 26-30 in a third domain that is too short and is
  # left out: the log gives the residues put back and the final total
  m = dm.get_model(pae_model_file).apply_selection_string(
    "resseq 1:30 and not (resseq 13 and name N or resseq 13 and name CA " +
    "or resseq 13 and name C or resseq 13 and name O)")
  pae_matrix_3 = numpy.full((29, 29), 30.)
  pae_matrix_3[:12, :12] = 1.
  pae_matrix_3[12:24, 12:24] = 1.
  pae_matrix_3[24:, 24:] = 1.
  log = StringIO()
  result = process_predicted_model(m, p, pae_matrix = pae_matrix_3,
    log = log)
  assert result.model.overall_counts().n_residues == 25
  assert ("Residues without CA or P atoms added to the regions after " +
    "that: 1 (total residues: 25)") in log.getvalue(), log.getvalue()

  # (g)
  dm = DataManager()
  dm.set_overwrite(True)
  m = dm.get_model(pae_model_file).apply_selection_string(
    "resseq 1:25 and not (resseq 1 and name N or resseq 1 and name CA " +
    "or resseq 1 and name C or resseq 1 and name O)")
  result = process_predicted_model(m, p, pae_matrix = pae_matrix,
    log = StringIO())
  assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
    result.model.get_number_of_atoms(), m.get_number_of_atoms())
  chain_of = {}
  for chain in result.model.get_hierarchy().chains():
    for rg in chain.residue_groups():
      chain_of[rg.resseq_as_int()] = chain.id
  assert chain_of[1] == chain_of[2] == chain_of[13] != chain_of[14], chain_of
  first_numbers = [chain.residue_groups()[0].resseq_as_int() for chain in
    result.model.get_hierarchy().chains()]
  assert first_numbers == [1, 14], first_numbers  # residue 1 first in place

  # (h)
  with open(pae_model_file) as f:
    lines = [line for line in f.readlines() if line.startswith("ATOM")]
  last_lines = [line[:22] + "  14" + line[26:] for line in lines
    if int(line[22:26]) == 26 and
    not line[12:16].strip() in ("N", "CA", "C", "O")]
  assert last_lines
  model_lines = [line for line in lines if 1 <= int(line[22:26]) <= 25 and
    not (int(line[22:26]) == 1 and line[12:16].strip() in
    ("N", "CA", "C", "O"))] + last_lines
  dm = DataManager()
  dm.set_overwrite(True)
  dm.process_model_str("model_i", "".join(model_lines))
  m = dm.get_model("model_i")
  result = process_predicted_model(m, p, pae_matrix = pae_matrix,
    log = StringIO())
  assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
    result.model.get_number_of_atoms(), m.get_number_of_atoms())

  first_lines = [line[:22] + "   0" + line[26:] for line in lines
    if int(line[22:26]) == 1 and
    not line[12:16].strip() in ("N", "CA", "C", "O")]
  # last residue: the same atoms as the first, 5 A away
  last_lines = [line[:30] + "%8.3f" %(float(line[30:38]) + 5.) + line[38:]
    for line in first_lines]
  model_lines = first_lines + [line for line in lines
    if 2 <= int(line[22:26]) <= 25] + last_lines
  dm = DataManager()
  dm.set_overwrite(True)
  dm.process_model_str("model_i2", "".join(model_lines))
  m = dm.get_model("model_i2")
  residue_groups = list(m.get_hierarchy().residue_groups())
  first_xyz = residue_groups[0].atoms()[0].xyz
  last_xyz = residue_groups[-1].atoms()[0].xyz
  result = process_predicted_model(m, p, pae_matrix = pae_matrix,
    log = StringIO())
  assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
    result.model.get_number_of_atoms(), m.get_number_of_atoms())
  chains = list(result.model.get_hierarchy().chains())
  assert chains[0].residue_groups()[0].atoms()[0].xyz == first_xyz
  assert chains[-1].residue_groups()[-1].atoms()[0].xyz == last_xyz

  # (i)
  n_of_3 = [line for line in lines if int(line[22:26]) == 3 and
    line[12:16].strip() == "N"]
  last_lines = n_of_3 + [line[:22] + "   3" + line[26:] for line in lines
    if int(line[22:26]) == 26 and
    not line[12:16].strip() in ("N", "CA", "C", "O")]
  model_lines = [line for line in lines if 1 <= int(line[22:26]) <= 25 and
    not (int(line[22:26]) == 13 and line[12:16].strip() in
    ("N", "CA", "C", "O"))] + last_lines
  dm = DataManager()
  dm.set_overwrite(True)
  dm.process_model_str("model_j", "".join(model_lines))
  m = dm.get_model("model_j")
  result = process_predicted_model(m, p, pae_matrix = pae_matrix,
    log = StringIO())
  assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
    result.model.get_number_of_atoms(), m.get_number_of_atoms())
  for chain in result.model.get_hierarchy().chains():
    numbers = [rg.resseq_as_int() for rg in chain.residue_groups()]
    if 12 in numbers:
      assert numbers[numbers.index(12) + 1] == 13, numbers

  # (j)
  model_lines = [line[:26] + ("A" if int(line[22:26]) == 20 else " ") +
    line[27:] for line in lines if 1 <= int(line[22:26]) <= 25 and
    not (int(line[22:26]) == 13 and line[12:16].strip() == "CA")]
  dm = DataManager()
  dm.set_overwrite(True)
  dm.process_model_str("model_k", "".join(model_lines))
  m = dm.get_model("model_k")
  pk = master_phil.extract()
  pk.process_predicted_model.split_model_by_compact_regions = True
  pk.process_predicted_model.b_value_field_is = "plddt"
  pk.process_predicted_model.remove_low_confidence_residues = False
  pk.process_predicted_model.domain_size = 15
  pk.process_predicted_model.minimum_domain_length = 10
  result = process_predicted_model(m, pk, log = StringIO())
  assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
    result.model.get_number_of_atoms(), m.get_number_of_atoms())

  # (k)
  for shifts in ((3., 6.), (3., 3.)):
    o_of_20 = [line for line in lines if int(line[22:26]) == 20 and
      line[12:16].strip() == "O"][0]
    waters = []
    for shift in shifts:
      waters.append("HETATM" + o_of_20[6:17] + "HOH" + o_of_20[20:30] +
        "%8.3f" %(float(o_of_20[30:38]) + shift) + o_of_20[38:])
    model_lines = []
    for line in lines:
      n = int(line[22:26])
      if not 1 <= n <= 25:
        continue
      if n == 13 and line[12:16].strip() in ("N", "CA", "C", "O"):
        continue
      if n in (21, 23) and waters:
        model_lines.append(waters.pop(0))  # waters 20 after residues 20, 22
      model_lines.append(line)
    dm = DataManager()
    dm.set_overwrite(True)
    dm.process_model_str("model_l", "".join(model_lines))
    m = dm.get_model("model_l")
    result = process_predicted_model(m, p, pae_matrix = pae_matrix,
      log = StringIO())
    assert result.model.get_number_of_atoms() == m.get_number_of_atoms(), (
      result.model.get_number_of_atoms(), m.get_number_of_atoms())

  # (l)
  from mmtbx.process_predicted_model import add_residues_without_ca_or_p
  lines_12 = [line for line in lines if int(line[22:26]) == 12]
  copy_12 = [line[:30] + "%8.3f" %(float(line[30:38]) + 5.) + line[38:]
    for line in lines_12]
  model_lines = [line for line in lines if 1 <= int(line[22:26]) <= 20 and
    not (int(line[22:26]) == 13 and line[12:16].strip() == "CA")] + copy_12
  result_lines = [line for line in lines if 1 <= int(line[22:26]) <= 20 and
    not int(line[22:26]) in (12, 13)] + copy_12
  dm = DataManager()
  dm.set_overwrite(True)
  dm.process_model_str("model_m", "".join(model_lines))
  dm.process_model_str("result_m", "".join(result_lines))
  m = dm.get_model("model_m")
  result_m = dm.get_model("result_m")
  n_atoms = result_m.get_number_of_atoms()
  assert add_residues_without_ca_or_p(result_m, m) == 0
  assert result_m.get_number_of_atoms() == n_atoms

def tst_15():
  """ add_residues_without_ca_or_p matches a residue of the result to the
  residue of the model with the same ID and atoms only if their atoms
  are within tolerance. Residues 1-20 with no CA in residue 13; in the
  result (without residue 13) residue 12 is moved in x (the last three
  cases: in y, in z, and by 0.009 A in each of x, y and z, which is
  within the tolerance, taken for each coordinate). Moved by 0.005 A
  (within the tolerance of 0.01 A): residue 13 is added after it. Moved by
  0.02 A: residue 12 is not matched and residue 13 is not added; with
  tolerance = 0.05 it is added. """
  from mmtbx.process_predicted_model import add_residues_without_ca_or_p
  with open(pae_model_file) as f:
    lines = [line for line in f.readlines() if line.startswith("ATOM") and
      1 <= int(line[22:26]) <= 20]
  model_lines = [line for line in lines if
    not (int(line[22:26]) == 13 and line[12:16].strip() == "CA")]
  for shift, tolerance, expected, axes in (
      (0.005, None, 1, (0,)), (0.02, None, 0, (0,)), (0.02, 0.05, 1, (0,)),
      (0.02, None, 0, (1,)), (0.02, None, 0, (2,)),
      (0.009, None, 1, (0, 1, 2))):
    result_lines = []
    for line in lines:
      n = int(line[22:26])
      if n == 13:
        continue
      if n == 12:
        for axis in axes:
          c = 30 + 8 * axis  # column of x, y or z
          line = line[:c] + "%8.3f" %(float(line[c:c + 8]) + shift) + \
            line[c + 8:]
      result_lines.append(line)
    dm = DataManager()
    dm.set_overwrite(True)
    dm.process_model_str("model_15", "".join(model_lines))
    dm.process_model_str("result_15", "".join(result_lines))
    m = dm.get_model("model_15")
    result = dm.get_model("result_15")
    if tolerance is None:
      n_added = add_residues_without_ca_or_p(result, m)
    else:
      n_added = add_residues_without_ca_or_p(result, m, tolerance = tolerance)
    assert n_added == expected, (shift, tolerance, n_added)
    numbers = [rg.resseq_as_int() for rg in
      result.get_hierarchy().residue_groups()]
    assert (13 in numbers) == (expected == 1), (shift, tolerance, numbers)
    if expected:
      assert numbers[numbers.index(12) + 1] == 13, numbers

def model_with_insertion_codes(low_plddt_resids, high_plddt = 95.,
    low_plddt = 50.):
  """ A model with 11 complete residues numbered 5-9, 9A-9D, 10 and 11.
  The B-value field holds pLDDT: low_plddt for the residues named in
  low_plddt_resids, high_plddt for the others. """
  dm = DataManager()
  dm.set_overwrite(True)
  m = dm.get_model(pae_model_file)
  m = m.apply_selection_string("resseq 5:15")
  ph = m.get_hierarchy()
  resids = ["5", "6", "7", "8", "9", "9A", "9B", "9C", "9D", "10", "11"]
  residue_groups = list(ph.residue_groups())
  assert len(residue_groups) == len(resids)
  for rg, resid in zip(residue_groups, resids):
    if resid[-1].isalpha():
      rg.resseq = "%4s" %(resid[:-1])
      rg.icode = resid[-1]
    else:
      rg.resseq = "%4s" %(resid)
    plddt = high_plddt
    if resid in low_plddt_resids:
      plddt = low_plddt
    for at in rg.atoms():
      at.set_b(plddt)
  return m.as_map_model_manager().model_from_hierarchy(ph,
    return_as_model = True)

def resids_kept(low_plddt_resids, minimum_sequential_residues = 1,
    log = None):
  """ Residues left by process_predicted_model with minimum_plddt = 90 """
  m = model_with_insertion_codes(low_plddt_resids)
  p = master_phil.extract()
  p.process_predicted_model.minimum_plddt = 90
  p.process_predicted_model.split_model_by_compact_regions = False
  p.process_predicted_model.minimum_sequential_residues = \
    minimum_sequential_residues
  from libtbx.utils import null_out
  atom_names = {} # atom names of each residue of the input model
  for rg in m.get_hierarchy().residue_groups():
    atom_names[rg.resid().strip()] = [at.name for at in rg.atoms()]
  if log is None:
    log = null_out()
  model_info = process_predicted_model(m, p, log = log)
  resids = []
  for rg in model_info.model.get_hierarchy().residue_groups():
    resid = rg.resid().strip()
    # a residue that is kept has all its atoms
    assert [at.name for at in rg.atoms()] == atom_names[resid], resid
    assert len(atom_names[resid]) > 1
    resids.append(resid)
  return resids

def tst_09():
  """ Residues with insertion codes are kept or removed by their own
  pLDDT, and count as residues of a segment. """
  all_resids = ["5", "6", "7", "8", "9", "9A", "9B", "9C", "9D", "10", "11"]
  # nothing low: all kept
  assert resids_kept([]) == all_resids, resids_kept([])
  # low residues with insertion codes are removed, their neighbours kept
  found = resids_kept(["9A", "9B", "9C", "9D"])
  assert found == ["5", "6", "7", "8", "9", "10", "11"], found
  # a low residue is removed when one with the same number is kept
  found = resids_kept(["9", "9B"])
  assert found == ["5", "6", "7", "8", "9A", "9C", "9D", "10", "11"], found
  # 9A-9D are four sequential residues: kept as a segment of four,
  #  removed as too short if five are required (and nothing is left)
  low = ["5", "6", "7", "8", "9", "10", "11"]
  found = resids_kept(low, minimum_sequential_residues = 4)
  assert found == ["9A", "9B", "9C", "9D"], found
  # 9 and 9C are not neighbours when 9A and 9B between them are removed:
  #  the short segment 8-9 is removed, the segment 9C-11 is kept
  found = resids_kept(["5", "6", "7", "9A", "9B"],
    minimum_sequential_residues = 3)
  assert found == ["9C", "9D", "10", "11"], found
  # 9 and 10 are not neighbours when 9A-9D between them are removed
  found = resids_kept(["9A", "9B", "9C", "9D"],
    minimum_sequential_residues = 3)
  assert found == ["5", "6", "7", "8", "9"], found
  from libtbx.utils import Sorry
  try:
    found = resids_kept(low, minimum_sequential_residues = 5)
  except Sorry as e:
    assert "No residues remaining" in str(e), str(e)
  else:
    raise AssertionError("segment of four kept: %s" %(found))

def tst_10():
  """ Marking the atoms of a domain with occupancy 1 in the full model
  (mark_atoms_to_keep_with_occ_one) marks the residues of the domain
  only, not others with the same number and an insertion code. """
  full_model = model_with_insertion_codes([])
  kept = ["5", "6", "7", "8", "9", "10", "11"] # as left by trimming
  domain = full_model.apply_selection_string(
    " or ".join(["resid %s" %(resid) for resid in kept]))
  assert [rg.resid().strip()
    for rg in domain.get_hierarchy().residue_groups()] == kept
  model_list = split_model_by_chainid(domain, ["A"],
    mark_atoms_to_keep_with_occ_one = True, full_model = full_model)
  assert len(model_list) == 1
  n_atoms = 0
  for rg in model_list[0].get_hierarchy().residue_groups():
    resid = rg.resid().strip()
    expected = 0
    if resid in kept:
      expected = 1
    for at in rg.atoms():
      assert at.occ == expected, (resid, at.name, at.occ)
      n_atoms += 1
  assert n_atoms == full_model.get_hierarchy().atoms_size()
  # A domain of residue 9A only: 9A is marked and 9 is not
  domain = full_model.apply_selection_string("resid 9A")
  marked = occ_one_resids(split_model_by_chainid(domain, ["A"],
    mark_atoms_to_keep_with_occ_one = True, full_model = full_model)[0])
  assert marked == ["9A"], marked
  # Two residues 9A in the full model. The occupancies of the two are
  #  given for: the second 10 A away and not in the domain (as removed by
  #  trimming); the domain's 9A moved by 0.005 A (within the tolerance of
  #  0.01 A); moved by 0.02 A in y or in z; that with tolerance = 0.05;
  #  both in the domain; the second without its CA and with its other
  #  atoms 0.006 A away, not in the domain; the second in the same place
  #  as the first and one 9A in the domain (each residue of the domain is
  #  matched once); the same with the CA of the first named CX (the atom
  #  names are to match); a copy 0.006 A away placed first, not in the
  #  domain (the residue with the same coordinates is matched first); a
  #  copy placed first with its first atom in the same place and the
  #  others 10 A away (all atoms are compared); two residues of the
  #  domain within tolerance of the first, which takes the closer, so
  #  that the second, 0.015 A from the other, is not matched.
  def with_copy_of_9a(model, shift, in_place = False, without_ca = False,
      first = False, keep_first_atom = False):
    ph = model.get_hierarchy().deep_copy()
    chain = list(ph.chains())[0]
    rg_9a = [rg for rg in chain.residue_groups()
      if rg.resid().strip() == "9A"][0]
    target = rg_9a
    if not in_place:
      target = rg_9a.detached_copy()
      if first:
        chain.insert_residue_group(0, target)
      else:
        chain.append_residue_group(target)
    for i, at in enumerate(target.atoms()):
      if i == 0 and keep_first_atom:
        continue
      at.xyz = tuple([x + dx for x, dx in zip(at.xyz, shift)])
    if without_ca:
      for ag in target.atom_groups():
        for at in list(ag.atoms()):
          if at.name.strip() == "CA":
            ag.remove_atom(at)
    return model.as_map_model_manager().model_from_hierarchy(ph,
      return_as_model = True)
  def occupancies_of_9a(domain, full, **kw):
    marked_model = split_model_by_chainid(domain, ["A"],
      mark_atoms_to_keep_with_occ_one = True, full_model = full, **kw)[0]
    result = []
    for rg in marked_model.get_hierarchy().residue_groups():
      occ = set(rg.atoms().extract_occ())
      assert len(occ) == 1, (rg.resid(), occ)
      if rg.resid().strip() == "9A":
        result.append(list(occ)[0])
      else:
        assert occ == set([1.]), (rg.resid(), occ)
    return result
  two_copies = with_copy_of_9a(full_model, (10., 0., 0.))
  assert occupancies_of_9a(full_model, two_copies) == [1, 0]
  moved = with_copy_of_9a(full_model, (0.005, 0., 0.), in_place = True)
  assert occupancies_of_9a(moved, two_copies) == [1, 0]
  moved = with_copy_of_9a(full_model, (0.009, 0.009, 0.009),
    in_place = True)  # the tolerance is for each coordinate
  assert occupancies_of_9a(moved, two_copies) == [1, 0]
  for shift in (0., 0.02, 0.), (0., 0., 0.02):
    moved = with_copy_of_9a(full_model, shift, in_place = True)
    assert occupancies_of_9a(moved, two_copies) == [0, 0], shift
    assert occupancies_of_9a(moved, two_copies, tolerance = 0.05) == [1, 0]
  assert occupancies_of_9a(two_copies, two_copies) == [1, 1]
  incomplete = with_copy_of_9a(full_model, (0.006, 0., 0.),
    without_ca = True)
  assert occupancies_of_9a(full_model, incomplete) == [1, 0]
  same_place = with_copy_of_9a(full_model, (0., 0., 0.))
  assert occupancies_of_9a(full_model, same_place) == [1, 0]
  ph = same_place.get_hierarchy().deep_copy()
  first_9a = [rg for rg in ph.residue_groups()
    if rg.resid().strip() == "9A"][0]
  for at in first_9a.atoms():
    if at.name.strip() == "CA":
      at.name = " CX "
  renamed = same_place.as_map_model_manager().model_from_hierarchy(ph,
    return_as_model = True)
  assert occupancies_of_9a(full_model, renamed) == [0, 1]
  copy_first = with_copy_of_9a(full_model, (0.006, 0., 0.), first = True)
  assert occupancies_of_9a(full_model, copy_first) == [0, 1]
  copy_first = with_copy_of_9a(full_model, (10., 0., 0.), first = True,
    keep_first_atom = True)
  assert occupancies_of_9a(full_model, copy_first) == [0, 1]
  full_two = with_copy_of_9a(full_model, (0.006, 0., 0.))
  domain_two = with_copy_of_9a(
    with_copy_of_9a(full_model, (-0.009, 0., 0.)),
    (0.002, 0., 0.), in_place = True)
  assert occupancies_of_9a(domain_two, full_two) == [1, 0]
  # two in the full model 0.012 A apart; the domain has the first and one
  #  halfway between them: the first is matched once, so both are marked
  full_near = with_copy_of_9a(full_model, (0.012, 0., 0.))
  domain_near = with_copy_of_9a(full_model, (0.006, 0., 0.))
  assert occupancies_of_9a(domain_near, full_near) == [1, 1]

def occ_one_resids(model):
  """ IDs of the residues of a model with all atoms at occupancy 1, after
  checking that the others have all atoms at occupancy 0. """
  resids = []
  for rg in model.get_hierarchy().residue_groups():
    occ = set(rg.atoms().extract_occ())
    assert occ in (set([0.]), set([1.])), (rg.resid(), occ)
    if occ == set([1.]):
      resids.append(rg.resid().strip())
  return resids

def model_from_lines(atoms):
  """ A model with one atom for each (atom name, residue name, residue
  number) in atoms, 3.8 A apart, in chain A. """
  lines = []
  for i, (name, resname, resseq) in enumerate(atoms):
    lines.append("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00" %(
      i + 1, name, resname, resseq, 3.8 * i, 0, 0))
  dm = DataManager()
  dm.set_overwrite(True)
  dm.process_model_str("lines", "\n".join(lines) + "\n")
  return dm.get_model("lines")

def tst_16():
  """ The helpers for numbering residues 1, 2, ... for domain splitting.
  (a) has_ca_or_p: a residue with a P atom counts like one with CA, so a
  chain of nucleotides numbered out of order is renumbered. (b)
  numbers_increase: equal numbers are not increasing. (c) no numbering
  for an empty model. (d) renumber_model removes insertion codes. (e)
  residues without CA or P are numbered on from the first when there are
  none with CA or P. (f) restore_numbering: selections by the restored
  IDs work when a selection was made before (the selection cache). """
  from mmtbx.process_predicted_model import has_ca_or_p, numbers_increase, \
    get_numbering_for_domain_splitting, renumber_model, restore_numbering, \
    ca_or_p_numbered_from_first_residue
  # (a)
  for name, expected in (" P", True), (" CA", True), (" O", False):
    m = model_from_lines([(name, "  G", 1)])
    rg = list(m.get_hierarchy().residue_groups())[0]
    assert has_ca_or_p(rg) == expected, name
    if expected:  # lower case, as the atom selection takes it
      for at in rg.atoms():
        at.name = at.name.lower()
      assert has_ca_or_p(rg), name
  m = model_from_lines([(" P", "  G", 1), (" P", "  G", 3), (" P", "  G", 2)])
  assert get_numbering_for_domain_splitting(m, m) == [
    "   1 ", "   3 ", "   2 "]
  m = model_from_lines([(" P", "  G", 1), (" P", "  G", 2), (" P", "  G", 3)])
  assert get_numbering_for_domain_splitting(m, m) is None
  # a number out of order in a residue without CA or P does not count
  m = model_from_lines([(" CA", "ALA", 1), (" O", "HOH", 999),
    (" CA", "ALA", 2)])
  assert get_numbering_for_domain_splitting(m, m) is None
  # (b)
  assert numbers_increase([1, 2, 3]) and numbers_increase([])
  assert not numbers_increase([1, 2, 2])
  assert not numbers_increase([1, 3, 2])
  # (c)
  m = model_with_insertion_codes([])
  assert len(get_numbering_for_domain_splitting(m, m)) == 11
  empty = m.apply_selection_string("resseq 999")
  assert empty.get_number_of_atoms() == 0
  assert get_numbering_for_domain_splitting(m, empty) is None
  # (d)
  renumbered = renumber_model(m, list(range(1, 12)))
  assert [rg.resid() for rg in renumbered.get_hierarchy().residue_groups()
    ] == ["%4d " %(i) for i in range(1, 12)]
  # (e)
  waters = model_from_lines([(" O", "HOH", 7), (" O", "HOH", 3)])
  assert ca_or_p_numbered_from_first_residue(waters)
  assert not ca_or_p_numbered_from_first_residue(
    model_from_lines([(" CA", "ALA", 1), (" CA", "ALA", 3)]))
  # (f)
  original_resids = get_numbering_for_domain_splitting(m, m)
  n_atoms_9a = m.selection("resid 9A").count(True)
  assert n_atoms_9a > 0
  assert renumbered.selection("resseq 6").count(True) == n_atoms_9a
  restore_numbering(renumbered, original_resids)
  assert renumbered.selection("resid 9A").count(True) == n_atoms_9a
  assert renumbered.selection("resseq 1").count(True) == 0

def tst_17():
  """ get_cutoff_b_value without a rounding allowance returns the
  conversion of the cutoff unchanged, and a larger value with one. With
  no cutoff and no default it raises Sorry. """
  from libtbx.utils import Sorry, null_out
  from mmtbx.process_predicted_model import get_b_values_rmsd
  from scitbx.array_family import flex
  assert get_cutoff_b_value(1.5, None, log = null_out()) == \
    get_b_values_rmsd(flex.double([1.5]))[0]
  assert get_cutoff_b_value(1.5, None, log = null_out(),
    rounding_tolerance = 1.e-3) > get_b_values_rmsd(flex.double([1.5]))[0]
  try:
    get_cutoff_b_value(None, None, log = null_out())
  except Sorry as e:
    assert "Need to set either maximum_rmsd or minimum_plddt" in str(e)
  else:
    raise AssertionError("Sorry expected")

def tst_18():
  """ The log says that the selection kept by filtering is by residue
  number when the input model has insertion codes, also when no residue
  with an insertion code is kept, and when a residue ID occurs twice. """
  from six.moves import StringIO
  log = StringIO()
  assert resids_kept(["9A", "9B", "9C", "9D"], log = log) == [
    "5", "6", "7", "8", "9", "10", "11"]
  assert "(chain 'A' and resseq 5:11)" in log.getvalue()
  note = "residues with insertion codes or repeated residue IDs are not"
  assert note in log.getvalue()
  # also for a residue ID that occurs twice, and not otherwise
  for repeat, expected in (False, False), (True, True):
    m = model_with_insertion_codes([])
    ph = m.get_hierarchy()
    for i, rg in enumerate(ph.residue_groups()):
      rg.icode = " "
      rg.resseq = "%4d" %(i + 1)  # 1 to 11
      if repeat and i == 10:
        rg.resseq = "%4d" %(10)  # 10 twice
    m = m.as_map_model_manager().model_from_hierarchy(ph,
      return_as_model = True)
    p = master_phil.extract()
    p.process_predicted_model.split_model_by_compact_regions = False
    log = StringIO()
    process_predicted_model(m, p, log = log)
    assert (note in log.getvalue()) == expected, repeat

def tst_19():
  """ add_residues_without_ca_or_p matches the closest of two residues
  within tolerance: the result has a copy of residue 12 that is 0.006 A
  from residue 12 of the model, and not residue 12, so residue 13 (no
  CA), which follows residue 12, is not added. The same with the copy in
  the same place as residue 12 and told from it by its residue name, or
  by the name of its O atom, or with its first atom in the same place
  and the others 5 A away (all atoms are compared), or by its residue
  number (100) or insertion code (12A). Residues before the first
  residue with CA: residue 1 without CA is not added if residue 2 is not
  in the result, and residues 1 and 2 without CA are added in order.
  A residue moved by exactly the tolerance is matched (coordinates and
  shift are exact in binary). """
  from mmtbx.process_predicted_model import add_residues_without_ca_or_p
  dm = DataManager()
  dm.set_overwrite(True)
  source = dm.get_model(pae_model_file).apply_selection_string(
    "resseq 1:20")
  for shift, resname, atom_name, new_id in (
      (0.006, None, None, None), (0., "XXX", None, None),
      (0., None, " OX ", None),
      (5., None, None, None),  # the first atom of the copy is not moved
      (0., None, None, (" 100", " ")), (0., None, None, ("  12", "A"))):
    ph = source.get_hierarchy().deep_copy()
    chain = list(ph.chains())[0]
    for rg in chain.residue_groups():
      if rg.resseq_as_int() == 12:
        copy = rg.detached_copy()
        for i_at, at in enumerate(copy.atoms()):
          if not (shift == 5. and i_at == 0):
            at.xyz = (at.xyz[0] + shift, at.xyz[1], at.xyz[2])
          if atom_name and at.name.strip() == "O":
            at.name = atom_name
        if new_id:
          copy.resseq, copy.icode = new_id
        if resname:
          for ag in copy.atom_groups():
            ag.resname = resname
      if rg.resseq_as_int() == 13:
        for ag in rg.atom_groups():
          for at in list(ag.atoms()):
            if at.name.strip() == "CA":
              ag.remove_atom(at)
    chain.append_residue_group(copy)
    model_g = source.as_map_model_manager().model_from_hierarchy(ph,
      return_as_model = True)
    result_ph = ph.deep_copy()
    result_chain = list(result_ph.chains())[0]
    for i, rg in enumerate(list(result_chain.residue_groups())):
      if i in (11, 12):  # residues 12 and 13; the copy of 12 stays
        result_chain.remove_residue_group(rg)
    result = source.as_map_model_manager().model_from_hierarchy(result_ph,
      return_as_model = True)
    n_atoms = result.get_number_of_atoms()
    case = (shift, resname, atom_name, new_id)
    assert add_residues_without_ca_or_p(result, model_g) == 0, case
    assert result.get_number_of_atoms() == n_atoms, case
  # Residues before the first residue with CA
  def without_ca(numbers, leave_out, shift = 0., tolerance = None):
    """ (model, result): residues 1-20 on whole-number coordinates with
    no CA in the residues numbered in numbers; the result is without
    them and those in leave_out, with residue 12 moved in x by shift. """
    ph = source.get_hierarchy().deep_copy()
    for at in ph.atoms():
      at.xyz = tuple([round(x) for x in at.xyz])
    for rg in ph.residue_groups():
      if rg.resseq_as_int() in numbers:
        for ag in rg.atom_groups():
          for at in list(ag.atoms()):
            if at.name.strip() == "CA":
              ag.remove_atom(at)
    model = source.as_map_model_manager().model_from_hierarchy(ph,
      return_as_model = True)
    result_ph = ph.deep_copy()
    result_chain = list(result_ph.chains())[0]
    for rg in list(result_chain.residue_groups()):
      if rg.resseq_as_int() in list(numbers) + list(leave_out):
        result_chain.remove_residue_group(rg)
      elif rg.resseq_as_int() == 12:
        for at in rg.atoms():
          at.xyz = (at.xyz[0] + shift, at.xyz[1], at.xyz[2])
    result = source.as_map_model_manager().model_from_hierarchy(result_ph,
      return_as_model = True)
    kw = {}
    if tolerance is not None:
      kw["tolerance"] = tolerance
    n_added = add_residues_without_ca_or_p(result, model, **kw)
    return n_added, [rg.resseq_as_int()
      for rg in result.get_hierarchy().residue_groups()]
  n_added, numbers = without_ca([1], [2])
  assert n_added == 0 and numbers == list(range(3, 21)), (n_added, numbers)
  n_added, numbers = without_ca([1, 2], [])
  assert n_added == 2 and numbers == list(range(1, 21)), (n_added, numbers)
  n_added, numbers = without_ca([13], [], shift = 0.125, tolerance = 0.125)
  assert n_added == 1 and numbers == list(range(1, 21)), (n_added, numbers)
  n_added, numbers = without_ca([13], [], shift = 0.25, tolerance = 0.125)
  assert n_added == 0 and not 13 in numbers, (n_added, numbers)

def short_segments(chain_and_resid_list, minimum_sequential_residues = 2):
  """ Text of the short segments in a CA-only hierarchy, all selected.
  Each residue is (chain ID, residue number, insertion code). """
  import iotbx.pdb
  from scitbx.array_family import flex
  lines = []
  for i, (chain_id, resseq, icode) in enumerate(chain_and_resid_list):
    lines.append(
      "ATOM  %5d  CA  ALA %s%4d%s   %8.3f%8.3f%8.3f  1.00 20.00           C" %(
      i + 1, chain_id, resseq, icode, 3.8 * i, 0, 0))
  ph = iotbx.pdb.input(source_info = None,
    lines = lines).construct_hierarchy()
  sel, text = get_short_segments_in_selection(ph,
    flex.bool(ph.atoms_size(), True), minimum_sequential_residues)
  return sel.count(True), text

def tst_11():
  """ A segment ends where the residue numbers do not go on in the order
  of the file, at the end of a chain, and at a residue with CA or P that
  is not selected (not at one without, such as a water). """
  # ascending in one chain: one segment of two, not short
  assert short_segments([("A", 127, " "), ("A", 128, " ")]) == (0, "")
  # descending: two segments of one
  assert short_segments([("A", 128, " "), ("A", 127, " ")]) == (2,
    "(chain 'A' and resid 128:128) or (chain 'A' and resid 127:127)")
  # sequential numbers in two chains: two segments of one
  assert short_segments([("A", 127, " "), ("B", 128, " ")]) == (2,
    "(chain 'A' and resid 127:127) or (chain 'B' and resid 128:128)")
  # a short segment is named with its insertion codes
  found = short_segments([("A", 128, "A"), ("A", 128, "B"), ("A", 130, " ")],
    minimum_sequential_residues = 3)
  assert found == (3,
    "(chain 'A' and resid 128A:128B) or (chain 'A' and resid 130:130)"), found
  # a residue without CA or P (a water) that is not selected, between
  # selected residues in the file, does not end a segment; one with CA does
  import iotbx.pdb
  from io import StringIO
  from scitbx.array_family import flex
  lines = []
  for i, (name, resname, resseq) in enumerate([(" CA ", "ALA", 45),
      (" CA ", "ALA", 46), (" O  ", "HOH", 500), (" CA ", "ALA", 47),
      (" CA ", "ALA", 48)]):
    lines.append(
      "ATOM  %5d %s %s A%4d    %8.3f%8.3f%8.3f  1.00 20.00" %(
      i + 1, name, resname, resseq, 3.8 * i, 0, 0))
  for between, expected in ((" O  ", 0), (" CA ", 4)):
    ph = iotbx.pdb.input(source_info = None, lines = [
      line.replace(" O  ", between) for line in lines]).construct_hierarchy()
    selection = flex.bool([True, True, False, True, True])
    sel, text = get_short_segments_in_selection(ph, selection, 3)
    assert sel.count(True) == expected, (between, sel.count(True), text)
  # and in the program: residues 1-60 of the PAE model, pLDDT 95 for
  # 45-54 and 30 elsewhere, a water after residue 49 in the file
  dm = DataManager()
  dm.set_overwrite(True)
  m = dm.get_model(pae_model_file).apply_selection_string("resseq 1:60")
  ph = m.get_hierarchy()
  chain = list(ph.chains())[0]
  for rg in chain.residue_groups():
    rg.atoms().set_b(flex.double(rg.atoms_size(),
      95. if 45 <= rg.resseq_as_int() <= 54 else 30.))
  water = chain.residue_groups()[48].detached_copy()
  assert water.resseq_as_int() == 49
  water.resseq = " 500"
  for ag in water.atom_groups()[1:]:
    water.remove_atom_group(ag)
  ag = water.atom_groups()[0]
  ag.resname = "HOH"
  for at in ag.atoms()[1:]:
    ag.remove_atom(at)
  ag.atoms()[0].name = " O  "
  chain.insert_residue_group(49, water)
  m = m.as_map_model_manager().model_from_hierarchy(ph,
    return_as_model = True)
  p = iotbx.phil.parse(master_phil_str).extract()
  p.process_predicted_model.b_value_field_is = "plddt"
  p.process_predicted_model.minimum_sequential_residues = 6
  p.process_predicted_model.split_model_by_compact_regions = False
  info = process_predicted_model(m, p, log = StringIO())
  kept = [rg.resseq_as_int() for rg in
    info.model.get_hierarchy().residue_groups()]
  assert kept == list(range(45, 55)), kept
  # with continuous_chain a water between kept residues is selected: it
  # is kept and does not divide residues 45-54 into two short segments,
  # whatever its number (500, or two waters 50A and 51A after residue 49)
  second_water = water.detached_copy()
  for resseq_and_icode in ((" 500", " "), ("  50", "A")):
    water.resseq, water.icode = resseq_and_icode
    n_waters = 1
    if water.icode == "A":
      second_water.resseq, second_water.icode = "  51", "A"
      chain.insert_residue_group(50, second_water)
      n_waters = 2
    m = m.as_map_model_manager().model_from_hierarchy(ph,
      return_as_model = True)
    for minimum in (5, 6):
      p.process_predicted_model.continuous_chain = True
      p.process_predicted_model.minimum_sequential_residues = minimum
      info = process_predicted_model(m.deep_copy(), p, log = StringIO())
      kept = [(rg.resseq_as_int(), "HOH" in rg.unique_resnames()) for rg in
        info.model.get_hierarchy().residue_groups()]
      assert [n for n, is_water in kept if not is_water] == list(
        range(45, 55)), (resseq_and_icode, minimum, kept)
      assert [is_water for n, is_water in kept[5:5 + n_waters]] == [
        True] * n_waters and len(kept) == 10 + n_waters, kept
  # but the waters 50A and 51A do not stand in for residues 50 and 51:
  # without those two, 45-49 and 52-56 are two segments of five residues
  for rg in chain.residue_groups():
    if rg.icode == " " and rg.resseq_as_int() in (50, 51):
      chain.remove_residue_group(rg)
    elif rg.icode == " ":
      rg.atoms().set_b(flex.double(rg.atoms_size(),
        95. if 45 <= rg.resseq_as_int() <= 56 else 30.))
  m = m.as_map_model_manager().model_from_hierarchy(ph,
    return_as_model = True)
  for minimum, expected in ((5, [45, 46, 47, 48, 49, 52, 53, 54, 55, 56]),
      (6, None)):
    p.process_predicted_model.minimum_sequential_residues = minimum
    p.process_predicted_model.stop_if_no_residues_obtained = False
    p.process_predicted_model.keep_all_if_no_residues_obtained = False
    info = process_predicted_model(m.deep_copy(), p, log = StringIO())
    if expected is None:
      assert info.model is None or \
        info.model.get_hierarchy().atoms_size() == 0, minimum
    else:
      kept = [rg.resseq_as_int() for rg in
        info.model.get_hierarchy().residue_groups()
        if not "HOH" in rg.unique_resnames()]
      assert kept == expected, (minimum, kept)
  # a selected residue without CA or P (the third): in the segment of the
  # residue before it, not counted in its length, and its number is not
  # used: the residue after it goes on with the segment only if its
  # number follows on from the last residue with CA or P
  # (a residue numbered 0 is a residue to follow on from like any other)
  for numbers, minimum, expected in (
      ((0, 1, 500, 2, 3), 4, 0), ((-1, 0, 500, 1, 2), 5, 5),
      ((45, 46, 500, 47, 48), 4, 0), ((45, 46, 500, 47, 48), 5, 5),
      ((45, 46, 47, 48, 49), 2, 0), ((45, 46, 47, 48, 49), 3, 5),
      ((45, 46, 47, 47, 48), 4, 0), ((45, 46, 47, 47, 48), 5, 5),
      ((45, 46, 500, 48, 49), 3, 5), ((45, 46, 500, 48, 49), 2, 0),
      ((45, 46, 500, 501, 502), 3, 5), ((45, 46, 500, 501, 502), 2, 0)):
    lines = []
    for i, resseq in enumerate(numbers):
      lines.append(
        "ATOM  %5d %s %s A%4d    %8.3f%8.3f%8.3f  1.00 20.00" %(
        i + 1, " O  " if i == 2 else " CA ", "HOH" if i == 2 else "ALA",
        resseq, 3.8 * i, 0, 0))
    ph = iotbx.pdb.input(source_info = None,
      lines = lines).construct_hierarchy()
    selection = flex.bool([True, True, True, True, True])
    sel, text = get_short_segments_in_selection(ph, selection, minimum)
    assert sel.count(True) == expected, (numbers, minimum,
      sel.count(True), text)
  # the log text names the residues with CA or P at the ends of a segment
  assert text == "", text
  sel, text = get_short_segments_in_selection(ph, selection, 3)
  assert text == "(chain 'A' and resid 45:46) or " \
    "(chain 'A' and resid 501:502)", text
  # and one at the start of a chain is in no segment
  selection = flex.bool([False, False, True, True, True])
  sel, text = get_short_segments_in_selection(ph, selection, 3)
  assert list(sel) == [False, False, False, True, True], list(sel)

def tst_20():
  """ Residues without CA or P atoms are put back after splitting only
  when the model is renumbered or, with a PAE matrix, when the residues
  with CA or P atoms of the model before trimming are not numbered on
  from its first residue. A water (no CA) numbered 9999 after residue
  1408 of the fibronectin model: without trimming or a PAE matrix it is
  left out; with a PAE matrix and a gap in the numbering among the
  residues that trimming removes, it is put back, and the log gives the
  number put back and the new total. """
  from io import StringIO
  import numpy
  from scitbx.array_family import flex
  dm = DataManager()
  source = dm.get_model(model_file)
  def with_water(gap, position = 51):
    ph = source.get_hierarchy().deep_copy()
    chain = list(ph.chains())[0]
    for i, rg in enumerate(chain.residue_groups()):
      if gap:  # pLDDT 50 for the first and last 10 residues, gap after 5
        rg.atoms().set_b(flex.double(rg.atoms_size(),
          50. if (i < 10 or i >= 170) else 95.))
        if i >= 5:
          rg.resseq = "%4d" %(rg.resseq_as_int() + 10)
    water = chain.residue_groups()[position - 1].detached_copy()
    water.resseq = "9999"
    for ag in water.atom_groups():
      ag.resname = "HOH"
      for at in ag.atoms():
        at.name = " O  "
    chain.insert_residue_group(position, water)
    return source.as_map_model_manager().model_from_hierarchy(ph,
      return_as_model = True)
  def run_ppm(model, pae_matrix = None, **kw):
    p = iotbx.phil.parse(master_phil_str).extract()
    for k, v in kw.items():
      setattr(p.process_predicted_model, k, v)
    log = StringIO()
    info = process_predicted_model(model, p, pae_matrix = pae_matrix,
      log = log)
    has_water = any("HOH" in rg.unique_resnames()
      for rg in info.model.get_hierarchy().residue_groups())
    return info.model.overall_counts().n_residues, has_water, \
      log.getvalue()
  # numbered in order, no PAE matrix: the water is not put back
  n_residues, has_water, log_text = run_ppm(with_water(False),
    remove_low_confidence_residues = False)
  assert (n_residues, has_water) == (180, False), (n_residues, has_water)
  assert "Residues without CA or P atoms added" not in log_text
  # gap removed by trimming: the numbering before trimming decides
  pae_matrix = numpy.ones((180, 180))
  n_residues, has_water, log_text = run_ppm(with_water(True),
    pae_matrix = pae_matrix, continuous_chain = True,
    minimum_sequential_residues = 1)
  assert (n_residues, has_water) == (161, True), (n_residues, has_water)
  assert ("Residues without CA or P atoms added to the regions after " +
    "that: 1 (total residues: 161)") in log_text, log_text
  # a water straight after the first residue of the model is put back
  n_residues, has_water, log_text = run_ppm(with_water(True, position = 1),
    pae_matrix = pae_matrix, remove_low_confidence_residues = False)
  assert (n_residues, has_water) == (181, True), (n_residues, has_water)
  # closest_unused_residue: a match with key 0 is used once only
  from mmtbx.process_predicted_model import closest_unused_residue
  rg = list(source.get_hierarchy().residue_groups())[0]
  used = set()
  assert closest_unused_residue(rg, [(0, rg)], used, 0.01) == 0
  assert used == set([0]), used
  assert closest_unused_residue(rg, [(0, rg)], used, 0.01) is None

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
  tst_09()
  tst_10()
  tst_11()
  tst_12()
  tst_13()
  tst_14()
  tst_15()
  tst_16()
  tst_17()
  tst_18()
  tst_19()
  tst_20()
  print ("Time:", time.time()-t0)
  print ("OK")
