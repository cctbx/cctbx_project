"""
Small fixes in mmtbx.secondary_structure.find_ss_from_ca and
mmtbx.process_predicted_model, one test function per fix. Each function
fails without its fix. Files are written in the current folder, under names
that start with tst_mmtbx_small_. Function names given on the command line
run only those functions.
"""
import io
import math
import os
import sys

PREFIX = "tst_mmtbx_small_"

def ca_helix_text(chains, n_residues, resnames = None):
  """CA-only ideal helices, one per chain, 30 A apart"""
  lines = []
  serial = 0
  for i, chain_id in enumerate(chains):
    resname = resnames[i] if resnames else 'ALA'
    for k in range(n_residues):
      serial += 1
      angle = math.radians(100 * k)
      lines.append(
        'ATOM  %5d  CA  %3s %1s%4d    %8.3f%8.3f%8.3f  1.00 20.00           C'
        % (serial, resname, chain_id, k + 1, 20 + 2.3 * math.cos(angle) + 30 * i,
          20 + 2.3 * math.sin(angle), 10 + 1.5 * k))
    lines.append('TER')
  return "\n".join(lines) + "\n"

def helix_ranges(annotation):
  """Sorted (chain ID, first residue, last residue) of each helix"""
  return sorted([(h.start_chain_id, h.start_resseq.strip(),
    h.end_resseq.strip()) for h in annotation.helices])

def tst_find_ss_records_file():
  """find_ss_from_ca in chain mode (the default) writes the annotation of
  every chain to the records file, once, not only that of the chain
  analysed last."""
  import iotbx.pdb
  from iotbx.pdb import secondary_structure as ioss
  from cctbx.array_family import flex
  from mmtbx.secondary_structure.find_ss_from_ca import master_phil, \
    find_secondary_structure
  expected = [('A', '1', '18'), ('B', '1', '18')]
  # chains with different sequences and with the same sequence
  for resnames, verbose in ((['ALA', 'GLY'], True), (['ALA', 'GLY'], False),
      (['ALA', 'ALA'], True), (['ALA', 'ALA'], False)):
    hierarchy = iotbx.pdb.input(source_info = 'text',
      lines = flex.split_lines(ca_helix_text(['A', 'B'], 18,
      resnames = resnames))).construct_hierarchy()
    params = master_phil.extract()
    file_name = PREFIX + 'ss_%s_%s.pdb' % (resnames[1], verbose)
    if os.path.exists(file_name):  # from an earlier run
      os.remove(file_name)
    params.output_files.pdb_records_file = file_name
    params.control.verbose = verbose
    f = io.StringIO()
    fss = find_secondary_structure(params = params, hierarchy = hierarchy,
      out = f)
    assert helix_ranges(fss.get_annotation()) == expected, (resnames, verbose)
    with open(file_name) as records_file:
      records = ioss.annotation.from_records(
        records = records_file.read().splitlines())
    assert helix_ranges(records) == expected, (resnames, verbose,
      helix_ranges(records))
    # only the combined annotation is written
    assert f.getvalue().count("Records written to") == 1, (resnames, verbose)

def tst_ppm_chunk_labels():
  """When domains found in overlapping chunks are put together, renaming
  the domain labels of a chunk does not merge domains."""
  import iotbx.pdb
  import mmtbx.model
  from mmtbx.process_predicted_model import replace_numbers, \
    get_new_numbers, split_model_into_compact_units
  # labels are renamed one to one, also when new and old labels overlap
  for section, old, new in [
      ([1, 1, 2, 2], [1, 2], [2, 3]),   # new label 2 is an old label
      ([1, 2, 2, 1], [1, 2], [2, 1]),   # labels swapped
      ([0, 1, 2, 0], [0, 1, 2], [0, 2, 3]),
      ([1, 2, 1], [1, 2], [3, 4]),      # control: new labels all unused
      ([0, 1, 2, 9], [1, 2], [2, 3]),   # labels not renamed are kept
      ]:
    expected = [dict(zip(old, new)).get(x, x) for x in section]
    result = replace_numbers(section, old, new)
    assert result == expected, (section, old, new, result)
  # each label other than 0 gets its own unused number; 0 is kept
  for unique_numbers, used_numbers, expected in [
      ([3, 2], [1, 2], [3, 4]),        # 3 is kept, so 2 becomes 4, not 3
      ([3, 0, 2], [1, 2], [3, 0, 4]),  # label 0 is kept as 0
      ([0, 1, 2], [], [0, 1, 2]),
      ([0, 1, 2], [5], [0, 1, 2]),
      ([1, 2], [1, 2], [3, 4]),        # control: right on master too
      ([1, 3], [2, 3], [1, 4]),        # 1 is kept; 3 becomes 4, not 2 (right
                                       #  on master; guards max(max_n, i))
      ]:
    result = get_new_numbers(unique_numbers, list(used_numbers))
    assert result == expected, (unique_numbers, used_numbers, result)
  # two compact groups of CA atoms (residues 1-40, and 41-60 shifted by
  #  50 A along x) give two domains, with or without chunks
  lines = []
  for i in range(60):
    k = i if i < 40 else i - 40
    dx = 0 if i < 40 else 50
    lines.append("ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
      "           C" % (i + 1, i + 1, dx + 4 * math.cos(k), 4 * math.sin(k),
      0.15 * k))
  for chunk_trigger in (None, 50):  # whole model (control); chunks 1-40, 21-60
    model = mmtbx.model.manager(model_input = iotbx.pdb.input(
      lines = lines, source_info = None), log = io.StringIO())
    info = split_model_into_compact_units(model, d_min = 15,
      grid_resolution = 6, close_distance = 15, minimum_domain_length = 10,
      break_into_chunks_if_length_is = chunk_trigger, chunk_size = 40,
      overlap_size = 10, log = io.StringIO())
    domains = {}
    for rg in info.model.get_hierarchy().residue_groups():
      domains.setdefault(rg.parent().id, []).append(rg.resseq_as_int())
    found = sorted([(min(r), max(r), len(r)) for r in domains.values()])
    assert found == [(1, 40, 40), (41, 60, 20)], (chunk_trigger, found)

def tst_ppm_occupancy_marking():
  """With mark_atoms_to_keep_with_occ_one, each domain model is the complete
  model with occupancy 1 on the atoms of that domain and 0 elsewhere, also
  when confidence filtering is off and when the keep-all fallback keeps
  every residue, with domains from compact regions or from a PAE matrix."""
  import iotbx.phil
  import libtbx.load_env
  from iotbx.data_manager import DataManager
  from mmtbx.domains_from_pae import parse_pae_file
  from mmtbx.process_predicted_model import process_predicted_model, \
    master_phil_str
  data_dir = libtbx.env.under_dist(module_name = "mmtbx",
    path = os.path.join("regression", "pdbs"), test = os.path.isdir)
  model_file = os.path.join(data_dir, 'fibronectin_af_ca_1358_1537.pdb')
  pae_model_file = os.path.join(data_dir, 'pae_model.pdb')
  pae_file = os.path.join(os.path.dirname(data_dir), 'pae.json')
  def get_params(**kw):
    params = iotbx.phil.parse(master_phil_str).extract()
    p = params.process_predicted_model
    p.minimum_domain_length = 10
    p.minimum_sequential_residues = 5
    p.pae_power = 1
    p.pae_cutoff = 5
    p.pae_graph_resolution = 0.5
    p.maximum_fraction_close = 0.5
    p.b_value_field_is = 'plddt'
    p.split_model_by_compact_regions = True
    p.maximum_domains = 3
    for k, v in kw.items():
      setattr(p, k, v)
    return params
  def atom_keys(hierarchy):
    """Atom identities without the chain ID (domains get new chain IDs)"""
    return [(a.parent().parent().resseq, a.parent().parent().icode,
      a.parent().altloc, a.parent().resname, a.name)
      for a in hierarchy.atoms()]
  def check_marking(label, file_name, pae_matrix, **kw):
    m = DataManager().get_model(file_name)
    input_keys = atom_keys(m.get_hierarchy())
    input_xyz = m.get_hierarchy().atoms().extract_xyz()
    info = process_predicted_model(m.deep_copy(), get_params(**kw),
      pae_matrix = pae_matrix, mark_atoms_to_keep_with_occ_one = True,
      log = io.StringIO())
    assert len(info.model_list) >= 2, "%s: %s domains" % (
      label, len(info.model_list))
    assert len(info.model_list) == len(info.chainid_list), \
      "%s: %s domain models, %s chain IDs" % (
      label, len(info.model_list), len(info.chainid_list))
    for chainid, domain_model in zip(info.chainid_list, info.model_list):
      h = domain_model.get_hierarchy()
      assert atom_keys(h) == input_keys, \
        "%s: domain %s copy is not the complete input model" % (
        label, chainid)
      assert h.atoms().extract_xyz().max_distance(input_xyz) < 1.e-3, \
        "%s: domain %s copy has moved atoms" % (label, chainid)
      domain = set(atom_keys(info.model.apply_selection_string(
        "chain %s" % chainid).get_hierarchy()))
      occ = h.atoms().extract_occ()
      marked = set([k for k, o in zip(input_keys, occ) if o == 1])
      assert domain and marked == domain, \
        "%s: domain %s has %s atoms but %s marked with occupancy 1" % (
        label, chainid, len(domain), len(marked))
      assert occ.count(0) == len(input_keys) - len(domain), \
        "%s: domain %s: %s atoms with occupancy 0, expected %s" % (
        label, chainid, occ.count(0), len(input_keys) - len(domain))
  pae_matrix = parse_pae_file(pae_file)
  for route, file_name, pae in [('compact regions', model_file, None),
      ('PAE', pae_model_file, pae_matrix)]:
    # confidence filtering off: every residue is kept
    check_marking('%s, filtering off' % route, file_name, pae,
      remove_low_confidence_residues = False)
    # filtering keeps nothing and the keep-all fallback keeps every residue
    check_marking('%s, keep-all fallback' % route, file_name, pae,
      remove_low_confidence_residues = True, maximum_rmsd = 0.01,
      stop_if_no_residues_obtained = False,
      keep_all_if_no_residues_obtained = True)

def ppm_ca_model(n, low):
  """Model of n CA atoms in blocks of 400 residues, each a compact box of
  atoms 3.8 A apart, boxes 60 A apart. Residues in low have pLDDT 30,
  the others 95."""
  import iotbx.pdb
  import mmtbx.model
  lines = []
  for i in range(n):
    k = i % 400
    x, y, z = k % 8, (k // 8) % 8, k // 64
    if (k // 8) % 2: x = 7 - x
    if (k // 64) % 2: y = 7 - y
    lines.append("ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00%6.2f"
      "           C" % (i + 1, i + 1, 3.8 * x + 60 * (i // 400), 3.8 * y,
      3.8 * z, 30 if i + 1 in low else 95))
  return mmtbx.model.manager(model_input = iotbx.pdb.input(
    lines = lines, source_info = None), log = io.StringIO())

def tst_ppm_chunks_after_trimming():
  """With default settings, chunks are made of the residues kept after
  low-confidence residues are removed, so a removed stretch does not leave
  a chunk without residues or neighbouring chunks without shared residues.
  The model here without a gap gets the same chunks as before."""
  from iotbx.phil import parse
  from mmtbx.process_predicted_model import master_phil_str, \
    process_predicted_model, get_residue_ranges_for_chunks
  p = parse(master_phil_str).extract().process_predicted_model
  def chunks(m):
    return get_residue_ranges_for_chunks(model = m,
      first_resno = m.first_resseq_as_int(),
      last_resno = m.last_resseq_as_int(), chunk_size = p.chunk_size,
      overlap_size = p.overlap_size)
  # control: no gap, chunks as before
  result = chunks(ppm_ca_model(1600, ()))
  assert result == [[1, 600], [401, 1000], [801, 1400], [1001, 1600]], result
  # 2400 residues; 801-1600 are removed by the default pLDDT cutoff
  low = set(range(801, 1601))
  kept = [r for r in range(1, 2401) if r not in low]
  m = ppm_ca_model(2400, low)
  trimmed = m.select(m.selection("not resseq 801:1600"))
  info = process_predicted_model(m, parse(master_phil_str).extract(),
    log = io.StringIO())
  domain_of = {}
  for rg in info.model.get_hierarchy().residue_groups():
    domain_of[rg.resseq_as_int()] = rg.parent().id
  missing = [r for r in kept if r not in domain_of]
  assert not missing, "%d kept residues in no domain: %s" % (len(missing),
    missing[:5])
  # each block of 400 kept residues is one domain, also where a chunk ends
  #  inside it (600, 1800, 2200), and the four blocks are four domains
  blocks = [sorted(set([domain_of[r] for r in kept[i:i + 400]]))
    for i in range(0, 1600, 400)]
  assert all([len(b) == 1 for b in blocks]) and \
    len(set([b[0] for b in blocks])) == 4, "domains per block: %s" % blocks
  # chunks start and end on kept residues, and neighbours share kept ones
  result = chunks(trimmed)
  assert result == [[1, 600], [401, 1800], [1601, 2200], [1801, 2400]], result

def tst_ppm_output_to_log():
  """A run of process_predicted_model with a log writes nothing to
  standard output: get_residue_ranges_for_chunks prints nothing, and the
  crossover and cluster messages are in the log. The model of 1600
  residues is split in chunks, and both branches of the loop in
  get_residue_ranges_for_chunks are taken."""
  import contextlib
  from iotbx.phil import parse
  from libtbx.test_utils import show_diff
  from mmtbx.process_predicted_model import master_phil_str, \
    process_predicted_model
  log = io.StringIO()
  printed = io.StringIO()
  with contextlib.redirect_stdout(printed):
    process_predicted_model(ppm_ca_model(1600, ()),
      parse(master_phil_str).extract(), log = log)
  assert not show_diff(printed.getvalue(), "")
  # a function whose caller does not pass log on prints to its default,
  #  the sys.stdout bound at import, which redirect_stdout does not
  #  replace: so check that the messages are in the log
  for text in ("Found overlap at", "Unique values in info 1", "Clusters: "):
    assert text in log.getvalue(), text

def tst_ppm_minimum_plddt():
  """An explicit minimum_plddt sets the confidence cutoff when maximum_rmsd
  is not set (maximum_rmsd is used when both are set); with neither set,
  default_maximum_rmsd (1.5 A) is used, as before."""
  import iotbx.phil
  import libtbx.load_env
  from iotbx.data_manager import DataManager
  from mmtbx.process_predicted_model import process_predicted_model, \
    master_phil_str
  data_dir = libtbx.env.under_dist(module_name = "mmtbx",
    path = os.path.join("regression", "pdbs"), test = os.path.isdir)
  model_file = os.path.join(data_dir, 'fibronectin_af_ca_1358_1537.pdb')
  def run_ppm(**kw):
    params = iotbx.phil.parse(master_phil_str).extract()
    p = params.process_predicted_model
    p.split_model_by_compact_regions = False
    for k, v in kw.items():
      setattr(p, k, v)
    log = io.StringIO()
    info = process_predicted_model(DataManager().get_model(model_file),
      params, log = log)
    return info.model.get_hierarchy().overall_counts().n_residues, \
      log.getvalue()
  # neither set: default_maximum_rmsd, 172 of 180 residues as before
  n_residues, log_text = run_ppm()
  assert n_residues == 172, n_residues
  assert "Maximum rmsd of 1.50 A used" in log_text
  # default_maximum_rmsd is the cutoff when neither is set, also when it
  #  was changed (5 A: all 180 residues)
  n_residues, log_text = run_ppm(default_maximum_rmsd = 5)
  assert n_residues == 180, n_residues
  assert "Maximum rmsd of 5.00 A used" in log_text
  # explicit minimum_plddt (0-100 here) is used: all 180 residues have 50+
  n_residues, log_text = run_ppm(minimum_plddt = 50)
  assert n_residues == 180, n_residues
  assert "based on confidence cutoff of 0.50" in log_text
  assert "Maximum rmsd of 1.50 A used" not in log_text
  # both set, to different cutoffs: maximum_rmsd is used (1.5 A: 172
  #  residues; minimum_plddt 50 alone keeps all 180)
  n_residues, log_text = run_ppm(maximum_rmsd = 1.5, minimum_plddt = 50)
  assert n_residues == 172, n_residues
  assert "Maximum rmsd of 1.50 A used" in log_text
  assert "based on confidence cutoff" not in log_text
  # a cutoff of 0 is a cutoff too: all residues of this model are kept
  #  (where residues are removed one by one, a residue with pLDDT below
  #  about 5 is beyond the 20 A cap on rmsd and is removed with any cutoff)
  n_residues, log_text = run_ppm(minimum_plddt = 0)
  assert n_residues == 180, n_residues
  # the same parameters used twice (as for each chain): same cutoff
  params = iotbx.phil.parse(master_phil_str).extract()
  p = params.process_predicted_model
  p.split_model_by_compact_regions = False
  p.minimum_plddt = 70
  counts = []
  for i in range(2):
    info = process_predicted_model(DataManager().get_model(model_file),
      params, log = io.StringIO())
    counts.append(info.model.get_hierarchy().overall_counts().n_residues)
  assert p.minimum_plddt == 70, p.minimum_plddt
  assert counts[0] == counts[1] < 180, counts

def tst_ppm_minimum_plddt_scale():
  """A minimum_plddt on the other scale than the pLDDT values is taken on
  its own scale: with pLDDT values as fractions (0-1), a cutoff above 1 is
  on the scale 0-100 (the run stopped), and with pLDDT values on the scale
  0-100, a cutoff below 1 is a fraction (nothing was trimmed). 70 and 0.7
  are the same cutoff with either (0.70, as 1.5 A: 172 of 180 residues).
  A cutoff of 1 is on the scale of the values: 1 in 100 with values on the
  scale 0-100 (no residue trimmed), and the fraction 1 with values as
  fractions (no residue left)."""
  import iotbx.phil
  import libtbx.load_env
  from iotbx.data_manager import DataManager
  from mmtbx.process_predicted_model import process_predicted_model, \
    master_phil_str
  data_dir = libtbx.env.under_dist(module_name = "mmtbx",
    path = os.path.join("regression", "pdbs"), test = os.path.isdir)
  model_file = os.path.join(data_dir, 'fibronectin_af_ca_1358_1537.pdb')
  for fractional_values in (True, False):
    # the cutoff on the other scale than the values, and its log line
    other, text = {True: (70, "taken as 0.70"),
      False: (0.7, "taken as the fraction 0.70")}[fractional_values]
    for cutoff in (70, 0.7):
      params = iotbx.phil.parse(master_phil_str).extract()
      p = params.process_predicted_model
      p.split_model_by_compact_regions = False
      p.minimum_plddt = cutoff
      model = DataManager().get_model(model_file)
      if fractional_values:
        atoms = model.get_hierarchy().atoms()
        atoms.set_b(atoms.extract_b() * 0.01)
      log = io.StringIO()
      info = process_predicted_model(model, params, log = log)
      n_residues = info.model.get_hierarchy().overall_counts().n_residues
      case = (fractional_values, cutoff)
      assert n_residues == 172, (case, n_residues)
      assert "based on confidence cutoff of 0.70" in log.getvalue(), case
      assert (text in log.getvalue()) == (cutoff == other), case
      assert p.minimum_plddt == cutoff, (case, p.minimum_plddt)
  # 1 is on the scale of the values: 1 in 100 with values on the scale
  #  0-100 (all residues kept), the fraction 1 with values as fractions
  #  (no residue left)
  from libtbx.utils import Sorry
  for fractional_values in (True, False):
    params = iotbx.phil.parse(master_phil_str).extract()
    p = params.process_predicted_model
    p.split_model_by_compact_regions = False
    p.minimum_plddt = 1
    model = DataManager().get_model(model_file)
    if fractional_values:
      atoms = model.get_hierarchy().atoms()
      atoms.set_b(atoms.extract_b() * 0.01)
    log = io.StringIO()
    try:
      info = process_predicted_model(model, params, log = log)
    except Sorry as e:
      assert fractional_values and "No residues remaining" in str(e), (
        fractional_values, str(e))
      assert "based on confidence cutoff of 1.00" in log.getvalue()
    else:
      n_residues = info.model.get_hierarchy().overall_counts().n_residues
      assert (not fractional_values) and n_residues == 180, (
        fractional_values, n_residues)
      assert "based on confidence cutoff of 0.01" in log.getvalue()

def tst_ppm_residue_at_cutoff():
  """A residue with exactly the cutoff value is kept, however the cutoff
  and the pLDDT values are written. Residues 1415-1425 of the fibronectin
  model with every pLDDT 95 except residue 1420: at 70.00 all 11 residues
  are kept with minimum_plddt 70 or 0.7, with maximum_rmsd 1.5 and with
  neither (70 with values on the scale 0-100 removed it: 70 * 0.01 is
  above 0.7), and at 69.999999 it is removed with each. With every residue
  at 70.00 and minimum_plddt=70 all are kept (the run stopped with no
  residues). Values in A (b_value_field_is=rmsd): all at 0 with
  maximum_rmsd=0 are kept, and at 20 with maximum_rmsd=20 the run stops,
  as before (the 20 A cap); 1.5000000002 with maximum_rmsd=1.5 is kept
  (inside the allowance) and 1.50001 is removed. B-values
  (b_value_field_is=b_value) with maximum_rmsd=1.53, a cutoff of 61.6099
  A**2: 61.61 is removed."""
  import iotbx.phil
  import libtbx.load_env
  from libtbx.utils import Sorry
  from iotbx.data_manager import DataManager
  from mmtbx.process_predicted_model import process_predicted_model, \
    master_phil_str
  data_dir = libtbx.env.under_dist(module_name = "mmtbx",
    path = os.path.join("regression", "pdbs"), test = os.path.isdir)
  model_file = os.path.join(data_dir, 'fibronectin_af_ca_1358_1537.pdb')
  def n_kept(value, fractional_values, others = 95., **cutoffs):
    params = iotbx.phil.parse(master_phil_str).extract()
    p = params.process_predicted_model
    p.split_model_by_compact_regions = False
    p.minimum_sequential_residues = 1
    for name in cutoffs:
      setattr(p, name, cutoffs[name])
    model = small_model.deep_copy()
    for rg in model.get_hierarchy().residue_groups():
      plddt = value if rg.resseq_as_int() == 1420 else others
      # as fractions: the value nearest to 0.70 (70 * 0.01 is above it)
      rg.atoms().set_b(flex.double(rg.atoms_size(),
        plddt / 100. if fractional_values else plddt))
    info = process_predicted_model(model, params, log = io.StringIO())
    return info.model.get_hierarchy().overall_counts().n_residues
  from scitbx.array_family import flex
  small_model = DataManager().get_model(model_file).apply_selection_string(
    "resseq 1415:1425")
  for fractional_values in (False, True):
    for cutoffs in ({"minimum_plddt": 70}, {"minimum_plddt": 0.7},
        {"maximum_rmsd": 1.5}, {}):
      case = (fractional_values, cutoffs)
      n = n_kept(70., fractional_values, **cutoffs)
      assert n == 11, (case, n)
      n = n_kept(69.999999, fractional_values, **cutoffs)
      assert n == 10, (case, n)
    n = n_kept(70., fractional_values, others = 70., minimum_plddt = 70)
    assert n == 11, (fractional_values, n)
  def n_kept_other_field(field, value, others, maximum_rmsd, **kw):
    params = iotbx.phil.parse(master_phil_str).extract()
    p = params.process_predicted_model
    p.split_model_by_compact_regions = False
    p.minimum_sequential_residues = 1
    p.b_value_field_is = field
    p.maximum_rmsd = maximum_rmsd
    model = small_model.deep_copy()
    for rg in model.get_hierarchy().residue_groups():
      rg.atoms().set_b(flex.double(rg.atoms_size(),
        value if rg.resseq_as_int() == 1420 else others))
    info = process_predicted_model(model, params, log = io.StringIO(), **kw)
    return info.model.get_hierarchy().overall_counts().n_residues
  assert n_kept_other_field('rmsd', 0., 0., 0.) == 11
  assert n_kept_other_field('rmsd', 1.53, 1., 1.53) == 11
  # within the allowance (relative part) and outside it
  assert n_kept_other_field('rmsd', 1.5000000002, 1., 1.5) == 11
  assert n_kept_other_field('rmsd', 1.50001, 1., 1.5) == 10
  # the allowance is the argument cutoff_rounding_tolerance
  assert n_kept_other_field('rmsd', 1.5000000002, 1., 1.5,
    cutoff_rounding_tolerance = 0.) == 10
  assert n_kept_other_field('rmsd', 1.50001, 1., 1.5,
    cutoff_rounding_tolerance = 1.e-4) == 11
  try:
    n_kept_other_field('rmsd', 20., 20., 20.)
  except Sorry as e:
    assert "No residues remaining" in str(e), str(e)
  else:
    raise AssertionError("residues at the 20 A cap are to be removed")
  assert n_kept_other_field('b_value', 61.60, 30., 1.53) == 11
  assert n_kept_other_field('b_value', 61.61, 30., 1.53) == 10

TESTS = [tst_find_ss_records_file, tst_ppm_chunk_labels,
  tst_ppm_occupancy_marking, tst_ppm_chunks_after_trimming,
  tst_ppm_output_to_log, tst_ppm_minimum_plddt, tst_ppm_minimum_plddt_scale,
  tst_ppm_residue_at_cutoff]

def run(args):
  names = [t.__name__ for t in TESTS]
  for arg in args:
    assert arg in names, "Unknown test %s (tests: %s)" % (arg, " ".join(names))
  for t in TESTS:
    if args and t.__name__ not in args:
      continue
    t()
    print("%s OK" % t.__name__)

if (__name__ == "__main__"):
  run(sys.argv[1:])
  print("OK")
