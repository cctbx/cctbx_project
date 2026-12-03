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

TESTS = [tst_find_ss_records_file]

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
