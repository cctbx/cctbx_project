"""
segment_and_split_map.get_solvent_content_from_seq_file: every chain in the
sequence counts, also when the chains occur different numbers of times. The
residues counted are the unique set (the copy numbers of the chains divided
by their greatest common divisor) times the NCS count, or times that divisor
when the NCS count given is 1. So the sequence is the whole content when the
NCS count is 1 or equals the divisor, and one NCS unit when the divisor is 1.
Chains are copies only when their sequences are identical. Runs without
phenix.
"""
from libtbx.utils import null_out
from libtbx.test_utils import approx_equal
from cctbx.maptbx.segment_and_split_map import \
  get_solvent_content_from_seq_file

def exercise_sequence_copies():
  a = "A" * 20   # 20-residue protein chain
  b = "G" * 10   # 10-residue protein chain
  map_volume = 100000.
  volume_per_residue = 110. * 1.23
  for chains, n_unique, n_total, ncs_copies in (
      ((a, b), 30, 30, 1),
      ((a, a, b), 50, 50, 1),            # unequal copies: 2 A, 1 B
      ((a, b, a, b), 30, 60, 1),         # two copies of A, B
      ((a, a, a, a, b, b), 50, 100, 1),  # two copies of A, A, B
      ((a, a, b, b, b), 70, 70, 1),      # 2 A, 3 B: not multiples
      ((a,)*4 + (b,)*6, 70, 140, 1),    # 4 A, 6 B: two copies of 2 A, 3 B
      ((a, a, b), 50, 150, 3),           # unique unit given, 3 copies
      ((a, "*"), 20, 20, 1),             # a record with only "*" is not a chain
      ((a, a, "*"), 20, 40, 1),          # nor is it counted as a copy
      ((a, a, b, b, b), 70, 140, 2),     # not multiples, 2 copies given
      ((a,)*4 + (b,)*6, 70, 140, 2),    # 4 A, 6 B: two copies of 2 A, 3 B
      ((a,)*6 + (b,)*9, 70, 210, 3),    # 6 A, 9 B: three copies of 2 A, 3 B
      ((a, a, b, b), 30, 60, 2),         # two copies of A, B
      ((a, "A" * 19 + "G"), 40, 40, 1),  # one residue differs: not a copy
      (("",), 0, 0, 1)):                 # no chains
    text = "".join(">c%d\n%s\n" % (i, s) for i, s in enumerate(chains))
    solvent_fraction, n_residues, n_residues_times_ncs = \
      get_solvent_content_from_seq_file(None, sequence = text,
        overall_chain_type = "PROTEIN", ncs_copies = ncs_copies,
        map_volume = map_volume, out = null_out())
    expected_solvent = min(0.999,
      1. - n_total * volume_per_residue / map_volume)
    print("%s chains, ncs_copies %s: residues %s, %s; solvent %.5f" % (
      len(chains), ncs_copies, n_residues, n_residues_times_ncs,
      solvent_fraction))
    assert (n_residues, n_residues_times_ncs) == (n_unique, n_total), \
      "chains %s, ncs_copies %s: residues %s, %s; expected %s, %s" % (
      [len(s) for s in chains], ncs_copies, n_residues, n_residues_times_ncs,
      n_unique, n_total)
    assert approx_equal(solvent_fraction, expected_solvent, eps = 1.e-6), \
      (solvent_fraction, expected_solvent)

if (__name__ == "__main__"):
  exercise_sequence_copies()
  print("OK")
