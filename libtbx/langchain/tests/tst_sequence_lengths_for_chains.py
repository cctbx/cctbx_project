"""
Tests that a chain's expected length comes from the sequence file.

agent/validation_inspector.py reports, for each chain, the residues
built, the residues expected and their ratio.  The expected number was
to come from the sequence file, but the reader went through the pair
that iotbx.bioinformatics.any_sequence_format returns (the sequences,
the lines not understood) as if it were the sequences, so it read
nothing from any file: the expected number always came from the chain's
residue numbers, and a chain with its ends missing was "complete".

Now each chain is matched to a sequence of the file by its residues,
not by the name of the sequence, and the expected number is the length
of that sequence.  A chain is matched only when its residues, with the
gaps of its residue numbers, are found in the sequence as they stand;
where that is not so (a different residue, residues the sequence does
not have, a gap of another width, sequences of two lengths that both
have the residues), the number comes from the residue numbers as
before.

Kept as before: no sequence file, a file that cannot be read, a file
with several models.

Needs iotbx and mmtbx (no phenix).  The models are made here
(CA atoms only); sequence files are written in a new folder.

Run with: libtbx.python tests/tst_sequence_lengths_for_chains.py
"""

import os
import shutil
import sys
import tempfile

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.dirname(_THIS_DIR)
if _PROJECT_ROOT not in sys.path:
  sys.path.insert(0, _PROJECT_ROOT)

from tests.tst_utils import assert_equal, assert_true

# Imported here, not inside a try: a failed import must fail the test.
from agent import validation_inspector as vi

FIRST = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"   # 33 residues
SECOND = "GSHMDDLTPAQWNRVKELLG"              # 20 residues


def _atoms(sequence, chain, first=1):
  """CA atoms of sequence as chain, numbered from first."""
  from iotbx.pdb.amino_acid_codes import three_letter_given_one_letter
  lines = []
  for i, letter in enumerate(sequence):
    lines.append(
      "ATOM  %5d  CA  %s %s%4d    %8.3f%8.3f%8.3f  1.00 20.00           C"
      % (i + 1, three_letter_given_one_letter[letter], chain, first + i,
         3.8 * i, 0.0, 7.0 * (ord(chain) - 64)))
  return lines


def _model(lines):
  import iotbx.pdb
  import mmtbx.model
  from libtbx.utils import null_out
  return mmtbx.model.manager(model_input=iotbx.pdb.input(
    source_info=None, lines=lines), log=null_out())


def _chains(lines, sequence_text=None):
  """{chain ID: (built, expected, fraction)} for the model of lines and
  a sequence file with sequence_text (None: no file)."""
  folder = tempfile.mkdtemp()
  try:
    path = None
    if sequence_text is not None:
      path = os.path.join(folder, "seq.fa")
      with open(path, "w", encoding="utf-8") as f:
        f.write(sequence_text)
    found = vi._chain_completeness(_model(lines), path)
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  return dict((d["chain_id"], (d["residues_built"],
    d["residues_expected"], d["completeness_fraction"])) for d in found)


def test_the_expected_length_is_the_length_of_the_sequence():
  """Residues 4 to 20 of a chain of 33: 17 built, 33 expected.  With
  no sequence file: 17 expected, from the numbers, as before."""
  print("Test: the_expected_length_is_the_length_of_the_sequence")
  part = _atoms(FIRST[3:20], "A", first=4)
  assert_equal(_chains(part), {"A": (17, 17, 1.0)})
  for text in (">chain A\n%s\n" % FIRST, ">A\n%s\n" % FIRST,
      ">sp|P12345|PROT_HUMAN\n%s\n" % FIRST, FIRST + "\n",
      ">lower case\n%s\n" % FIRST.lower()):
    assert_equal(_chains(part, text), {"A": (17, 33, round(17 / 33., 3))},
      "file: %r" % text[:25])
  # the whole chain: complete
  assert_equal(_chains(_atoms(FIRST, "A"), ">x\n%s\n" % FIRST),
    {"A": (33, 33, 1.0)})
  # a file with a residue number on a line of its own before the
  # sequence (a layout PHENIX's wizards write): the number is no residue
  text = ">>>> chain A starting at residue 4\n4          \n%s\n" % FIRST
  assert_equal(_chains(part, text), {"A": (17, 33, round(17 / 33., 3))})
  print("  PASSED")


def test_a_chain_is_matched_by_its_residues_not_by_the_name():
  """Two sequences, written in the other order than the chains and
  named so that their first letters are no chain IDs; and one sequence
  for two chains that are copies."""
  print("Test: a_chain_is_matched_by_its_residues_not_by_the_name")
  lines = (_atoms(FIRST[3:20], "A", first=4) + ["TER"]
    + _atoms(SECOND[:15], "B"))
  text = ">sp|P2|second\n%s\n>sp|P1|first\n%s\n" % (SECOND, FIRST)
  assert_equal(_chains(lines, text), {
    "A": (17, 33, round(17 / 33., 3)), "B": (15, 20, 0.75)})
  # names that are the other chain's ID
  text = ">B\n%s\n>A\n%s\n" % (FIRST, SECOND)
  assert_equal(_chains(lines, text)["A"][1], 33)
  assert_equal(_chains(lines, text)["B"][1], 20)
  copies = (_atoms(FIRST[3:20], "A", first=4) + ["TER"]
    + _atoms(FIRST[:30], "B"))
  assert_equal(_chains(copies, ">one\n%s\n" % FIRST), {
    "A": (17, 33, round(17 / 33., 3)), "B": (30, 33, round(30 / 33., 3))})
  print("  PASSED")


def test_a_chain_that_does_not_agree_is_counted_from_its_numbers():
  """A chain with one residue that differs from the sequence, and a
  chain that is not in the file, get the expected number from their
  residue numbers, as before; the chain beside them that agrees gets
  the length of its sequence."""
  print("Test: a_chain_that_does_not_agree_is_counted_from_its_numbers")
  changed = FIRST[3:8] + "W" + FIRST[9:20]
  assert_true(changed != FIRST[3:20] and len(changed) == 17)
  lines = (_atoms(FIRST[3:20], "A", first=4) + ["TER"]
    + _atoms(changed, "C", first=4) + ["TER"]
    + _atoms("PPPPGGGGWWWW", "D"))
  found = _chains(lines, ">one\n%s\n" % FIRST)
  assert_equal(found["A"], (17, 33, round(17 / 33., 3)))
  assert_equal(found["C"], (17, 17, 1.0))
  assert_equal(found["D"], (12, 12, 1.0))
  print("  PASSED")


def test_a_chain_in_two_segments():
  """Two segments of one chain ID that agree with one sequence: its
  length.  Segments that agree with two different sequences, or of
  which one agrees with none, and two copies of a chain under one
  chain ID: from the numbers."""
  print("Test: a_chain_in_two_segments")
  one = (_atoms(FIRST[2:10], "E", first=3) + ["TER"]
    + _atoms(FIRST[15:30], "E", first=16))
  text = ">one\n%s\n>two\n%s\n" % (FIRST, SECOND)
  assert_equal(_chains(one, text), {"E": (23, 33, round(23 / 33., 3))})
  two = (_atoms(FIRST[2:10], "E", first=3) + ["TER"]
    + _atoms(SECOND[:15], "E", first=101))
  built, expected, fraction = _chains(two, text)["E"]
  assert_equal(built, 23)
  # (numbers 3 to 10 and 101 to 115)
  assert_equal(expected, 115 - 3 + 1)
  assert_equal(fraction, round(23 / 113., 3))
  # one segment agrees, the other has a residue that differs: the
  # chain is not matched
  changed = FIRST[15:20] + "W" + FIRST[21:30]
  mixed = (_atoms(FIRST[2:10], "E", first=3) + ["TER"]
    + _atoms(changed, "E", first=16))
  assert_equal(_chains(mixed, text), {"E": (23, 28, round(23 / 28., 3))})
  # the same ten residues twice (4 to 13 and 104 to 113), and two
  # whole copies (1 to 33 and 101 to 133): not one copy's length
  twice = (_atoms(FIRST[3:13], "E", first=4) + ["TER"]
    + _atoms(FIRST[3:13], "E", first=104))
  assert_equal(_chains(twice, text), {"E": (20, 110, round(20 / 110., 3))})
  for ter in (["TER"], []):
    copies = _atoms(FIRST, "E") + ter + _atoms(FIRST, "E", first=101)
    assert_equal(_chains(copies, text),
      {"E": (66, 133, round(66 / 133., 3))})
  # ... and the second copy written first (its numbers go down)
  back = _atoms(FIRST[3:13], "E", first=104) + ["TER"] + _atoms(
    FIRST[14:20], "E", first=15)
  assert_equal(_chains(back, text)["E"][1] == 33, False)
  print("  PASSED")


def _renamed(lines, index, resname, record=None, altloc=None, occ=None):
  """lines with the residue name of line index replaced (and its record
  name, alternative-conformation letter and occupancy, if given)."""
  line = lines[index]
  line = line[:17] + "%3s" % resname + line[20:]
  if record:
    line = "%-6s" % record + line[6:]
  if altloc:
    line = line[:16] + altloc + line[17:]
  if occ is not None:
    line = line[:54] + "%6.2f" % occ + line[60:]
  return lines[:index] + [line] + lines[index + 1:]


def _nucleotides(sequence, chain, first=1):
  """ATOM lines of an RNA chain: a P, a C4' and an N1 for each."""
  lines = []
  for i, letter in enumerate(sequence):
    for j, (name, element) in enumerate(
        ((" P  ", "P"), (" C4'", "C"), (" N1 ", "N"))):
      lines.append(
        "ATOM  %5d %s   %s %s%4d    %8.3f%8.3f%8.3f  1.00 20.00"
        "           %s" % (3 * i + j + 1, name, letter, chain,
          first + i, 6.0 * i, 1.5 * j, 20.0, element))
  return lines


def test_the_agreement_is_exact():
  """A chain gets the sequence's length only when it agrees exactly.
  Each of these is counted from its residue numbers, as before: one
  residue of 33 that differs (97 percent the same), an unknown residue
  (UNK), a sequence with an X, a second segment of the chain ID that
  agrees with another sequence, a residue with alternative conformations
  of two residue names, and a modified residue that the chain
  completeness does not count."""
  print("Test: the_agreement_is_exact")
  text = ">x\n%s\n" % FIRST
  whole = _atoms(FIRST, "A")
  part = _atoms(FIRST[3:20], "A", first=4)
  # (the positive control)
  assert_equal(_chains(part, text), {"A": (17, 33, round(17 / 33., 3))})
  # one residue of the first 30 differs (L27 -> W): 29 of 30 the same
  assert_equal(FIRST[26], "L")
  assert_equal(_chains(_renamed(whole[:30], 26, "TRP"), text),
    {"A": (30, 30, 1.0)})
  # one residue more than the sequence has, at the end
  assert_equal(_chains(_atoms(FIRST + "W", "A"), text),
    {"A": (34, 34, 1.0)})
  # an unknown residue
  assert_equal(_chains(_renamed(part, 5, "UNK"), text),
    {"A": (17, 17, 1.0)})
  # an X in the sequence
  with_x = ">x\n%sX%s\n" % (FIRST[:10], FIRST[11:])
  assert_equal(_chains(part, with_x), {"A": (17, 17, 1.0)})
  # a second segment of chain A, after another chain: one alanine and
  # two ligand residues (the alanine is aligned with the other
  # sequence: the segments of the chain ID do not agree with one)
  other = _atoms(SECOND, "B")
  tail = _atoms("AAA", "A", first=101)
  tail = _renamed(_renamed(tail, 1, "ATP", record="HETATM"),
    2, "ATP", record="HETATM")
  found = _chains(part + ["TER"] + other + ["TER"] + tail,
    ">x\n%s\n>y\n%s\n" % (FIRST, SECOND))
  assert_equal(found["A"][0], 18)
  assert_equal(found["A"][1], 98)      # residues 4 to 101, from the numbers
  assert_equal(found["B"], (20, 20, 1.0))
  # ... also when a modified residue in the first segment makes the
  # numbers of residues come out the same (S20 as a phosphoserine)
  assert_equal(FIRST[19], "S")
  found = _chains(
    _renamed(part, 19 - 3, "SEP", record="HETATM")
    + ["TER"] + other + ["TER"] + tail,
    ">x\n%s\n>y\n%s\n" % (FIRST, SECOND))
  assert_equal(found["A"][:2], (17, 98))
  # alternative conformations of two residue names at one residue
  # (K8 as the sequence has it at occupancy 0.8, TRP at 0.2)
  assert_equal(FIRST[7], "K")
  i = 7 - 3
  mixed = (part[:i]
    + _renamed(part, i, "LYS", altloc="A", occ=0.8)[i:i + 1]
    + _renamed(part, i, "TRP", altloc="B", occ=0.2)[i:i + 1]
    + part[i + 1:])
  assert_equal(_chains(mixed, text), {"A": (17, 17, 1.0)})
  # the whole chain built, its last residue a phosphoserine: complete
  # as before, not 32 of 33
  ends_s = FIRST[:-1] + "S"
  model = _renamed(_atoms(ends_s, "A"), 32, "SEP", record="HETATM")
  assert_equal(_chains(model, ">x\n%s\n" % ends_s), {"A": (32, 32, 1.0)})
  # what does not stand in the way: a water and a ligand in the
  # chain's own segment, and a water with two names in a segment of
  # its own
  extras = _atoms("AA", "A", first=21)
  extras = _renamed(_renamed(extras, 0, "HOH", record="HETATM"),
    1, "ATP", record="HETATM")
  assert_equal(_chains(part + extras, text),
    {"A": (17, 33, round(17 / 33., 3))})
  water = _atoms("A", "A", first=201)
  water = (_renamed(water, 0, "HOH", record="HETATM", altloc="A", occ=0.5)
    + _renamed(water, 0, "DOD", record="HETATM", altloc="B", occ=0.5))
  assert_equal(_chains(part + ["TER"] + water, text),
    {"A": (17, 33, round(17 / 33., 3))})
  # an unknown residue and a modified residue together (the two
  # counts would come out the same)
  both = _renamed(_renamed(part, 5, "UNK"), 16, "SEP", record="HETATM")
  assert_equal(_chains(both, text), {"A": (16, 16, 1.0)})
  # a residue left out with the numbers running on: the 16 residues
  # are not in the sequence as they stand
  shifted = _atoms(FIRST[3:8] + FIRST[9:20], "A", first=4)
  assert_equal(_chains(shifted, text), {"A": (16, 16, 1.0)})
  # residue numbers that go down in the chain (4 to 12, then 5 to 12)
  down = (_atoms(FIRST[3:12], "A", first=4)
    + _atoms(FIRST[12:20], "A", first=5))
  assert_equal(_chains(down, text)["A"][1] == 33, False)
  # a water in the segment of a nucleic acid
  rna = "GGCUAGCUAGCUAGCUAGGCAUCGAUCGAUCGG"
  rna_part = _nucleotides(rna[3:20], "R", first=4)
  rna_water = _renamed(_atoms("A", "R", first=21), 0, "HOH",
    record="HETATM")
  assert_equal(_chains(rna_part, ">r\n%s\n" % rna),
    {"R": (17, 33, round(17 / 33., 3))})
  assert_equal(_chains(rna_part + rna_water, ">r\n%s\n" % rna),
    {"R": (17, 33, round(17 / 33., 3))})
  # selenomethionine is a residue the completeness counts: it agrees
  assert_equal(FIRST[0], "M")
  assert_equal(
    _chains(_renamed(whole[:20], 0, "MSE", record="HETATM"), text),
    {"A": (20, 33, round(20 / 33., 3))})
  # a ligand numbered next after the chain does not stand in the way
  ligand = _renamed(_atoms("A", "A", first=21), 0, "ATP", record="HETATM")
  assert_equal(_chains(part + ligand, text),
    {"A": (17, 33, round(17 / 33., 3))})
  # a modified residue does, wherever it is numbered
  modified = _renamed(_atoms("A", "A", first=22), 0, "SEP",
    record="HETATM")
  assert_equal(_chains(part + modified, text), {"A": (17, 17, 1.0)})
  # ... and a residue of a name not known with the atoms of a main chain
  unknown_name = []
  for k, name in enumerate((" N  ", " CA ", " C  ")):
    line = _renamed(_atoms("A", "A", first=22), 0, "ZZ9",
      record="HETATM")[0]
    unknown_name.append(line[:12] + name + line[16:76] + " " + name.strip()[0])
  assert_equal(_chains(part + unknown_name, text), {"A": (17, 17, 1.0)})
  # a nucleotide among the residues of a protein
  mixed = _renamed(_atoms("A", "A", first=21), 0, "  A", record="HETATM")
  assert_equal(_chains(part + mixed, text), {"A": (18, 18, 1.0)})
  # a residue after the chain that is a nucleotide ligand in one
  # alternative conformation and a modified amino acid in the other
  two = _atoms("A", "A", first=201)
  two = (_renamed(two, 0, "GDP", record="HETATM", altloc="A", occ=0.5)
    + _renamed(two, 0, "SEP", record="HETATM", altloc="B", occ=0.5))
  assert_equal(_chains(part + two, text), {"A": (17, 17, 1.0)})
  # a nucleotide ligand under the chain ID of a protein does not
  # stand in the way, in the segment or in one of its own
  gdp = _renamed(_atoms("A", "A", first=201), 0, "GDP", record="HETATM")
  for lines in (part + gdp, part + ["TER"] + gdp):
    assert_equal(_chains(lines, text),
      {"A": (17, 33, round(17 / 33., 3))})
  # a D amino acid in the chain does (A7 as DAL)
  assert_equal(FIRST[6], "A")
  assert_equal(_chains(_renamed(part, 3, "DAL", record="HETATM"), text),
    {"A": (16, 16 + 1, round(16 / 17., 3))})
  # ... also after the end of the chain
  d_end = _renamed(_atoms("A", "A", first=22), 0, "DAL", record="HETATM")
  assert_equal(_chains(part + d_end, text), {"A": (17, 17, 1.0)})
  # ... and a residue of a name not known between residues of the
  # chain, whatever its atoms
  assert_equal(_chains(_renamed(part, 3, "ZZ9", record="HETATM"), text),
    {"A": (16, 17, round(16 / 17., 3))})
  # ... and a nucleotide of an old name in an RNA
  assert_equal(rna[9], "G")
  old_name = []
  for line in rna_part:
    if int(line[22:26]) == 10:
      line = line[:17] + "GUA" + line[20:]
    old_name.append(line)
  assert_equal(_chains(old_name, ">r\n%s\n" % rna),
    {"R": (16, 17, round(16 / 17., 3))})
  print("  PASSED")


def test_a_chain_that_fits_sequences_of_two_lengths():
  """A chain whose residues are found in two sequences of different
  length (a whole construct and a shorter one; a tag that two proteins
  share) is counted from its residue numbers: which of the two it is
  cannot be told.  Two sequences of the same length (a homodimer's
  sequence given twice, two variants) leave the length known."""
  print("Test: a_chain_that_fits_sequences_of_two_lengths")
  part = _atoms(FIRST[3:20], "A", first=4)
  from_numbers = {"A": (17, 17, 1.0)}
  known = {"A": (17, 33, round(17 / 33., 3))}
  # (the positive control: one sequence)
  assert_equal(_chains(part, ">whole\n%s\n" % FIRST), known)
  # the whole construct and a shorter one, in either order
  for text in (">whole\n%s\n>short\n%s\n" % (FIRST, FIRST[:25]),
               ">short\n%s\n>whole\n%s\n" % (FIRST[:25], FIRST)):
    assert_equal(_chains(part, text), from_numbers, text)
  # ... written in lower case
  assert_equal(_chains(part, ">whole\n%s\n>short\n%s\n" % (
    FIRST.lower(), FIRST[:25].lower())), from_numbers)
  # a tag of ten residues that two proteins share
  tag = _atoms(FIRST[:10], "A")
  text = ">p1\n%s\n>p2\n%s\n" % (FIRST, FIRST[:10] + SECOND)
  assert_equal(_chains(tag, text), {"A": (10, 10, 1.0)})
  # ... the same file, a chain that only the first protein has
  assert_equal(_chains(part, text), known)
  # the same sequence twice, and two variants of one length that both
  # hold the residues of the chain
  assert_equal(_chains(part, ">a\n%s\n>b\n%s\n" % (FIRST, FIRST)), known)
  # ... and a third sequence of another length after the two
  assert_equal(_chains(part, ">a\n%s\n>b\n%s\n>c\n%sAAA\n" % (
    FIRST, FIRST, FIRST)), from_numbers)
  variant = FIRST[:30] + "AAA"
  assert_equal(
    _chains(part, ">a\n%s\n>b\n%s\n" % (FIRST, variant)), known)
  # a chain with a gap in its numbering (residues 4 to 10 and 15 to
  # 20): the two stretches are in the shorter sequence too, in order
  gapped = [l for l in part if not 11 <= int(l[22:26]) <= 14]
  assert_equal(_chains(gapped, ">whole\n%s\n" % FIRST),
    {"A": (13, 33, round(13 / 33., 3))})
  assert_equal(
    _chains(gapped, ">whole\n%s\n>short\n%s\n" % (FIRST, FIRST[:25])),
    {"A": (13, 17, round(13 / 17., 3))})
  # ... and not in a sequence that has only the first stretch
  assert_equal(
    _chains(gapped, ">whole\n%s\n>short\n%s\n" % (FIRST, FIRST[:12])),
    {"A": (13, 33, round(13 / 33., 3))})
  # a sequence with one residue more in the middle of the chain's
  # residues: the chain is a piece of the first sequence only (it
  # would agree with the second with a gap the numbers do not have)
  longer = FIRST[:10] + "W" + FIRST[10:]
  for text in (">whole\n%s\n>longer\n%s\n" % (FIRST, longer),
               ">longer\n%s\n>whole\n%s\n" % (longer, FIRST)):
    assert_equal(_chains(part, text), known, text)
  # ... and with the longer one alone it is counted from its numbers
  assert_equal(_chains(part, ">longer\n%s\n" % longer), from_numbers)
  # ... or has the two stretches the other way round
  turned = FIRST[14:20] + "AAA" + FIRST[3:10]
  assert_equal(
    _chains(gapped, ">whole\n%s\n>turned\n%s\n" % (FIRST, turned)),
    {"A": (13, 33, round(13 / 33., 3))})
  # a file with a residue number left in the sequences: the lengths
  # compared are those of the letters
  numbered = ">whole\n%s 33\n>short\n%s 25\n" % (FIRST, FIRST[:25])
  assert_equal(_chains(part, numbered), from_numbers)
  assert_equal(
    _chains(part, ">a\n%s 33\n>b\n%s\n" % (FIRST, FIRST)), known)
  print("  PASSED")


def test_the_gaps_are_those_of_the_residue_numbers():
  """The sequence must have as many residues in a gap as the residue
  numbers pass over, however wide the gap; what is not counted has no
  place in it."""
  print("Test: the_gaps_are_those_of_the_residue_numbers")
  text = ">x\n%s\n" % FIRST
  part = _atoms(FIRST[3:20], "A", first=4)
  # residues 1 and 9999: a gap wider than a sequence of 9900 has room
  # for, and one that a sequence of 13200 has
  far = _atoms(FIRST[0] + FIRST[(9999 - 1) % 33], "A")
  far = [far[0], far[1][:22] + "9999" + far[1][26:]]
  assert_equal(_chains(far, ">x\n%s\n" % (FIRST * 300)),
    {"A": (2, 9999, round(2 / 9999., 3))})
  assert_equal(_chains(far, ">x\n%s\n" % (FIRST * 400)),
    {"A": (2, 13200, round(2 / 13200., 3))})
  # a gap one residue wider or narrower than the sequence has there
  for first, want in ((16, (23, 33, round(23 / 33., 3))),
      (17, (23, 29, round(23 / 29., 3))),
      (15, (23, 27, round(23 / 27., 3)))):
    gap = (_atoms(FIRST[2:10], "A", first=3)
      + _atoms(FIRST[15:30], "A", first=first))
    assert_equal(_chains(gap, text), {"A": want}, "from %d" % first)
  # a water or a ligand far away in the chain's numbering
  for name in ("HOH", "ATP"):
    away = _renamed(_atoms("A", "A", first=9999), 0, name,
      record="HETATM")
    assert_equal(_chains(part + away, text),
      {"A": (17, 33, round(17 / 33., 3))})
  # a water between the residues of the chain, in the file
  water = _renamed(_atoms("A", "A", first=300), 0, "HOH", record="HETATM")
  assert_equal(_chains(part[:9] + water + part[9:], text),
    {"A": (17, 33, round(17 / 33., 3))})
  # a ligand written before the residues of a second segment is not
  # between residues of the chain
  ligand = _renamed(_atoms("A", "A", first=400), 0, "ATP", record="HETATM")
  assert_equal(_chains(part[:9] + ["TER"] + ligand + part[9:], text),
    {"A": (17, 33, round(17 / 33., 3))})
  # an unknown residue is the X of a sequence, and no other letter
  unknown = _renamed(part, 5, "UNK")
  with_x = FIRST[:8] + "X" + FIRST[9:]
  assert_equal(_chains(unknown, text), {"A": (17, 17, 1.0)})
  assert_equal(_chains(unknown, ">x\n%s\n" % with_x),
    {"A": (17, 33, round(17 / 33., 3))})
  assert_equal(_chains(part, ">x\n%s\n" % with_x), {"A": (17, 17, 1.0)})
  # residues with an insertion code have the number of the residue
  # before: residues 1 to 9, each with a second residue of the same
  # number (letter A), then residue 30
  lines = []
  for i in range(9):
    lines += _atoms("A", "A", first=i + 1)
    extra = _atoms("A", "A", first=i + 1)[0]
    lines.append(extra[:26] + "A" + extra[27:])
  lines += _atoms("A", "A", first=30)
  for between, want in ((20, (19, 44, round(19 / 44., 3))),
      (19, (19, 39, round(19 / 39., 3)))):
    sequence = "A" * 18 + "G" * between + "A" + "W" * (44 - 19 - between)
    assert_equal(_chains(lines, ">x\n%s\n" % sequence), {"A": want})
  # residue numbers that go up and down
  lines = []
  for i in range(20):
    lines += _atoms("A", "A", first=(1 if i % 2 == 0 else 9000))
  assert_equal(_chains(lines, ">x\n%s\n" % ("A" * 30))["A"][:2],
    (20, 9000))
  print("  PASSED")


def test_a_fragment_found_in_one_of_several_sequences():
  """Eleven residues that stand in the second of three sequences, and
  whose first eight stand in the first as well: the second's length."""
  print("Test: a_fragment_found_in_one_of_several_sequences")
  sequences = [
    "DESHCVWKEECNHNRSGHGSVVYAKSQPGEKYNTTVDFFWVYCSKDNENM",
    "DESHCVWKEEPDFMTMPKCIAAVTWTWQFHMNWDLISMIIMNPKMDHMKTKTENTPQFS",
    "YIMTWLLIRKPCCLVLVQQTFVKQVSDTANFPSMKEMPDHMAIKCGGPDD"]
  fragment = _atoms("SHCVWKEEPDF", "A", first=3)
  for order in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
    text = "".join(">s%d\n%s\n" % (i, sequences[i]) for i in order)
    assert_equal(_chains(fragment, text),
      {"A": (11, 59, round(11 / 59., 3))}, "order %r" % (order,))
  # a name line with no sequence after the sequences
  assert_equal(_chains(fragment, ">s\n%s\n>t\n" % sequences[1]),
    {"A": (11, 59, round(11 / 59., 3))})
  print("  PASSED")


def test_sequences_parted_by_a_blank_line():
  """PHENIX programs take a blank line between lines of sequence as
  the end of a chain; the reader joins the two parts into one sequence
  of 53.  Such a file is not used: both chains, which are complete,
  are counted from their numbers.  Blank lines elsewhere do not
  matter."""
  print("Test: sequences_parted_by_a_blank_line")
  both = _atoms(FIRST, "A") + ["TER"] + _atoms(SECOND, "B")
  as_before = {"A": (33, 33, 1.0), "B": (20, 20, 1.0)}
  assert_equal(_chains(both), as_before)
  for text in ("%s\n\n%s\n" % (FIRST, SECOND),
      ">one\n%s\n\n%s\n" % (FIRST, SECOND),
      "%s\n \n\n%s\n\n" % (FIRST, SECOND),
      "%s\r\n\r\n%s\r\n" % (FIRST, SECOND)):
    assert_equal(_chains(both, text), as_before, "file: %r" % text[-30:])
  parts = (_atoms(FIRST[3:20], "A", first=4) + ["TER"]
    + _atoms(SECOND[:15], "B"))
  from_numbers = {"A": (17, 17, 1.0), "B": (15, 15, 1.0)}
  assert_equal(_chains(parts, "%s\n\n%s\n" % (FIRST, SECOND)), from_numbers)
  from_file = {"A": (17, 33, round(17 / 33., 3)), "B": (15, 20, 0.75)}
  for text in (">one\n%s\n\n>two\n%s\n" % (FIRST, SECOND),
      "\n\n>one\n\n%s\n\n\n>two\n%s\n\n\n" % (FIRST, SECOND),
      ">one\n%s\n%s\n>two\n%s\n" % (FIRST[:20], FIRST[20:], SECOND)):
    assert_equal(_chains(parts, text), from_file, "file: %r" % text[:12])
  print("  PASSED")


def test_a_protein_and_a_nucleic_acid():
  """A, C, G and T are amino acids and nucleotides both: a protein is
  not looked for in a sequence of DNA or RNA, nor a nucleic acid in the
  sequence of a protein.  A nucleotide that is not counted, at an end
  of a nucleic acid, is a residue of it."""
  print("Test: a_protein_and_a_nucleic_acid")
  rna = "GGCUAGCUAGCUAGCUAGGCAUCGAUCGAUCGG"
  protein = ">p\n%s\n" % FIRST
  # eight alanines beside a messenger RNA's tail; Gly and Ala in a DNA
  assert_equal(_chains(_atoms("AAAAAAAA", "B"),
    protein + ">tail\n%s\n" % ("A" * 28)), {"B": (8, 8, 1.0)})
  assert_equal(_chains(_atoms("GAGA", "B"), protein + ">dna\nTTGAGACCAT\n"),
    {"B": (4, 4, 1.0)})
  # ... and in a protein that has them: its length
  assert_equal(_chains(_atoms("GAGA", "B"),
    protein + ">dna\nTTGAGACCAT\n>q\nMKGAGAW\n"),
    {"B": (4, 7, round(4 / 7., 3))})
  # an RNA whose letters stand in a protein's sequence
  part = _nucleotides(rna[3:20], "R", first=4)
  assert_equal(_chains(part, ">q\nMK%sW\n" % rna.replace("U", "V")),
    {"R": (17, 17, 1.0)})
  assert_equal(_chains(_nucleotides("GAGA", "R"), ">q\nMKGAGAW\n"),
    {"R": (4, 4, 1.0)})
  # amino acids and a nucleotide under one chain ID, beside a sequence
  # of RNA that has their letters
  mixed = _atoms("AAAA", "M") + _nucleotides("A", "M", first=5)
  assert_equal(_chains(mixed, ">tail\n%s\n" % ("A" * 28)),
    {"M": (5, 5, 1.0)})
  # the RNA and a protein, each with its sequence
  lines = _atoms(FIRST[3:20], "A", first=4) + ["TER"] + part
  assert_equal(_chains(lines, protein + ">r\n%s\n" % rna), {
    "A": (17, 33, round(17 / 33., 3)), "R": (17, 33, round(17 / 33., 3))})
  # a sequence of RNA with a nucleotide not known (N) outside the part
  # that is built: its length is known all the same
  with_n = "N" + rna[1:]
  assert_equal(_chains(part, ">r\n%s\n" % with_n),
    {"R": (17, 33, round(17 / 33., 3))})
  # ... and among the residues that are built: no agreement
  with_n = rna[:9] + "N" + rna[10:]
  assert_equal(_chains(part, ">r\n%s\n" % with_n), {"R": (17, 17, 1.0)})
  # the first or the last nucleotide under a name that is not counted:
  # a triphosphate (by its atoms), a modified nucleotide and an old name
  for number, name in ((4, "GTP"), (20, "PSU"), (20, "GUA")):
    renamed = []
    for line in part:
      if int(line[22:26]) == number:
        line = "HETATM" + line[6:17] + name + line[20:]
      renamed.append(line)
    assert_equal(_chains(renamed, ">r\n%s\n" % rna), {"R": (16, 16, 1.0)},
      "%s as residue %d" % (name, number))
  # selenocysteine is counted and has a letter of its own (U): it does
  # not agree with a cysteine of the sequence
  with_c = FIRST[:5] + "C" + FIRST[6:]
  sec = _renamed(_atoms(with_c[3:20], "A", first=4), 2, "SEC")
  assert_equal(_chains(sec, ">x\n%s\n" % with_c), {"A": (17, 17, 1.0)})
  assert_equal(_chains(sec, ">x\n%s\n" % with_c.replace("C", "U")),
    {"A": (17, 33, round(17 / 33., 3))})
  print("  PASSED")


def test_files_that_give_nothing_are_as_before():
  """No file, an empty file, a file with no sequence in it, and a
  model file with two models: the number comes from the residue
  numbers, and nothing is raised."""
  print("Test: files_that_give_nothing_are_as_before")
  part = _atoms(FIRST[3:20], "A", first=4)
  want = {"A": (17, 17, 1.0)}
  for text in (None, "", "\n\n", ">only a name\n"):
    assert_equal(_chains(part, text), want, "file: %r" % (text,))
  models = (["MODEL        1"] + part + ["ENDMDL", "MODEL        2"]
    + part + ["ENDMDL"])
  assert_equal(_chains(models, ">one\n%s\n" % FIRST), want)
  print("  PASSED")


# =============================================================================
# RUN ALL TESTS
# =============================================================================

def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
