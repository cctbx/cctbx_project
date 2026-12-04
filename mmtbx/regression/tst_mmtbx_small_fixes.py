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

def tst_ppm_chunks_after_trimming():
  """With default settings, chunks are made of the residues kept after
  low-confidence residues are removed, so a removed stretch does not leave
  a chunk without residues or neighbouring chunks without shared residues.
  The model here without a gap gets the same chunks as before."""
  import iotbx.pdb
  import mmtbx.model
  from iotbx.phil import parse
  from mmtbx.process_predicted_model import master_phil_str, \
    process_predicted_model, get_residue_ranges_for_chunks
  def ca_model(n, low):
    # blocks of 400 residues, each a compact box of CA atoms 3.8 A apart,
    #  boxes 60 A apart; residues in low have pLDDT 30, others 95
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
  p = parse(master_phil_str).extract().process_predicted_model
  def chunks(m):
    return get_residue_ranges_for_chunks(model = m,
      first_resno = m.first_resseq_as_int(),
      last_resno = m.last_resseq_as_int(), chunk_size = p.chunk_size,
      overlap_size = p.overlap_size)
  # control: no gap, chunks as before
  result = chunks(ca_model(1600, ()))
  assert result == [[1, 600], [401, 1000], [801, 1400], [1001, 1600]], result
  # 2400 residues; 801-1600 are removed by the default pLDDT cutoff
  low = set(range(801, 1601))
  kept = [r for r in range(1, 2401) if r not in low]
  m = ca_model(2400, low)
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

TESTS = [tst_find_ss_records_file, tst_ppm_chunk_labels,
  tst_ppm_occupancy_marking, tst_ppm_chunks_after_trimming]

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
