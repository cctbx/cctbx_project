"""
Tests that a chain's expected length comes from the sequence file.

agent/validation_inspector.py reports, for each chain, the residues
built, the residues expected and their ratio.  The expected number was
to come from the sequence file, but the reader went through the pair
that iotbx.bioinformatics.any_sequence_format returns (the sequences,
the lines not understood) as if it were the sequences, so it read
nothing from any file: the expected number always came from the chain's
residue numbers, and a chain with its ends missing was "complete".

Now each protein chain is matched to a sequence of the file by its
residues, not by the name of the sequence, and the expected number is
the length of that sequence.  A chain is matched only when its
residues, with the gaps of its residue numbers, are found in the
sequence as they stand; where that is not so (a different residue,
residues the sequence does not have, a gap of another width, sequences
of two lengths that both have the residues, fewer than six residues),
the number comes from the residue numbers as before.  So it does for a
DNA or RNA chain, and for every chain when the file has a name in the
form of a PIR name.  The sequence file is read by the inspector's own
reader.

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


def _chains(lines, sequence_text=None, name="seq.fa"):
  """{chain ID: (built, expected, fraction)} for the model of lines and
  a sequence file, called name, with sequence_text (None: no file;
  bytes are written as they are)."""
  folder = tempfile.mkdtemp()
  try:
    path = None
    if sequence_text is not None:
      path = os.path.join(folder, name)
      if isinstance(sequence_text, bytes):
        with open(path, "wb") as f:
          f.write(sequence_text)
      else:
        with open(path, "w", encoding="utf-8", newline="") as f:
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
  # ... and through run_validation, which is given the two files
  folder = tempfile.mkdtemp()
  try:
    model_path = os.path.join(folder, "model.pdb")
    with open(model_path, "w", encoding="utf-8") as f:
      f.write("CRYST1   90.000   90.000   90.000  90.00  90.00  90.00 P 1\n"
        + "\n".join(part) + "\nEND\n")
    sequence_path = os.path.join(folder, "seq.fa")
    with open(sequence_path, "w", encoding="utf-8") as f:
      f.write(">x\n%s\n" % FIRST)
    for path, want in ((sequence_path, 33), (None, 17)):
      found = vi.run_validation(model_path, sequence_path=path)
      assert_equal([(d["chain_id"], d["residues_built"],
        d["residues_expected"]) for d in found["chain_completeness"]],
        [("A", 17, want)])
  finally:
    shutil.rmtree(folder, ignore_errors=True)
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
  # (numbers 3 to 10 and 101 to 115)
  two = (_atoms(FIRST[2:10], "E", first=3) + ["TER"]
    + _atoms(SECOND[:15], "E", first=101))
  assert_equal(_chains(two, text), {"E": (23, 113, round(23 / 113., 3))})
  # one segment agrees, the other has a residue that differs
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
  # ... and the later part written first (its numbers go down: 104 to
  # 113, then 15 to 20)
  back = _atoms(FIRST[3:13], "E", first=104) + ["TER"] + _atoms(
    FIRST[14:20], "E", first=15)
  assert_equal(_chains(back, text), {"E": (16, 99, round(16 / 99., 3))})
  print("  PASSED")


def test_one_residue_that_differs():
  """A chain gets the sequence's length only when its residues are in
  the sequence as they stand.  Each of these is counted from its
  residue numbers, as before."""
  print("Test: one_residue_that_differs")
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
  # a residue left out with the numbers running on
  shifted = _atoms(FIRST[3:8] + FIRST[9:20], "A", first=4)
  assert_equal(_chains(shifted, text), {"A": (16, 16, 1.0)})
  # an unknown residue is the X of a sequence, and no other letter
  unknown = _renamed(part, 5, "UNK")
  with_x = ">x\n%sX%s\n" % (FIRST[:8], FIRST[9:])
  assert_equal(_chains(unknown, text), {"A": (17, 17, 1.0)})
  assert_equal(_chains(unknown, with_x), {"A": (17, 33, round(17 / 33., 3))})
  assert_equal(_chains(part, with_x), {"A": (17, 17, 1.0)})
  # selenomethionine is counted, as M
  assert_equal(FIRST[0], "M")
  assert_equal(
    _chains(_renamed(whole[:20], 0, "MSE", record="HETATM"), text),
    {"A": (20, 33, round(20 / 33., 3))})
  # pyrrolysine is counted and has a letter of its own (O)
  with_o = FIRST[:5] + "O" + FIRST[6:]
  pyl = _renamed(_atoms(FIRST[3:20], "A", first=4), 2, "PYL")
  assert_equal(_chains(pyl, ">x\n%s\n" % with_o),
    {"A": (17, 33, round(17 / 33., 3))})
  assert_equal(_chains(pyl, text), {"A": (17, 17, 1.0)})
  # selenocysteine is counted and has a letter of its own (U)
  with_c = FIRST[:5] + "C" + FIRST[6:]
  sec = _renamed(_atoms(with_c[3:20], "A", first=4), 2, "SEC")
  assert_equal(_chains(sec, ">x\n%s\n" % with_c), {"A": (17, 17, 1.0)})
  assert_equal(_chains(sec, ">x\n%s\n" % with_c.replace("C", "U")),
    {"A": (17, 33, round(17 / 33., 3))})
  # alternative conformations of two residue names at one residue: the
  # first is the one that is counted (K8 as the sequence has it, then
  # TRP; and the other way round)
  assert_equal(FIRST[7], "K")
  i = 7 - 3
  lys = _renamed(part, i, "LYS", altloc="A", occ=0.8)[i]
  trp = _renamed(part, i, "TRP", altloc="B", occ=0.2)[i]
  assert_equal(_chains(part[:i] + [lys, trp] + part[i + 1:], text),
    {"A": (17, 33, round(17 / 33., 3))})
  trp = _renamed(part, i, "TRP", altloc="A", occ=0.8)[i]
  lys = _renamed(part, i, "LYS", altloc="B", occ=0.2)[i]
  assert_equal(_chains(part[:i] + [trp, lys] + part[i + 1:], text),
    {"A": (17, 17, 1.0)})
  print("  PASSED")


def test_residues_that_are_not_counted():
  """A modified residue is not counted, and has the place of any
  residue where its number is passed over: the chain is matched all
  the same.  Waters and ligands under the chain ID have no place."""
  print("Test: residues_that_are_not_counted")
  text = ">x\n%s\n" % FIRST
  part = _atoms(FIRST[3:20], "A", first=4)
  known = {"A": (17, 33, round(17 / 33., 3))}
  one_less = {"A": (16, 33, round(16 / 33., 3))}
  # a phosphoserine, a D amino acid and a residue of a name not known,
  # in the chain (A7) and as its last residue (S20)
  assert_equal((FIRST[6], FIRST[19]), ("A", "S"))
  for name in ("SEP", "DAL", "ZZ9"):
    for index in (3, 16):
      assert_equal(
        _chains(_renamed(part, index, name, record="HETATM"), text),
        one_less, "%s at %d" % (name, index))
  # a phosphoserine with an insertion code (3A, after T3) has no place
  # in the numbers: the chain is counted from them, beside its own
  # sequence and one that has the counted residues as they stand
  seven = _atoms("MKTAYIA", "A")
  inserted = _renamed(seven, 2, "SEP", record="HETATM")[2]
  inserted = inserted[:26] + "A" + inserted[27:]
  for sequences in (">own\nMKTSAYIA\n>other\nLMKTAYIALL\n",
      ">other\nLMKTAYIALL\n"):
    assert_equal(_chains(seven[:3] + [inserted] + seven[3:], sequences),
      {"A": (7, 7, 1.0)}, sequences)
  # (without it, the other sequence is the chain's)
  assert_equal(_chains(seven, ">other\nLMKTAYIALL\n"),
    {"A": (7, 10, 0.7)})
  # ... and so has one at 4, where the next residue is 4A
  def numbered(line, number, icode=" "):
    return line[:22] + "%4d%s" % (number, icode) + line[27:]
  at_four = numbered(inserted, 4)
  lines = (seven[:3] + [at_four, numbered(seven[3], 4, "A")]
    + [numbered(line, 5 + i) for i, line in enumerate(seven[4:])])
  assert_equal(_chains(lines, ">own\nMKTSAYIA\n>other\nLMKTAYIALL\n"),
    {"A": (7, 7, 1.0)})
  # ... and so have two at one number (SEP 4 and TPO 4 in two
  # segments, for MKTSTAYIA): from the numbers, 1 to 8
  def renamed(line, name):
    return "HETATM" + line[6:17] + name + line[20:]
  lines = (seven[:3] + [renamed(numbered(inserted, 4), "SEP"), "TER",
    renamed(numbered(inserted, 4), "TPO")]
    + [numbered(line, 5 + i) for i, line in enumerate(seven[3:])])
  assert_equal(_chains(lines, ">own\nMKTSTAYIA\n>other\nLMKTSAYIALL\n"),
    {"A": (7, 8, 0.875)})
  # a ligand with an insertion code, or with the number of a residue
  # of the chain: from the numbers.  A water with either: matched
  for name, number, icode, want in (
      ("ATP", 301, "A", {"A": (17, 17, 1.0)}),
      ("ATP", 10, " ", {"A": (17, 17, 1.0)}),
      ("HOH", 301, "A", known), ("HOH", 10, " ", known)):
    extra = numbered(_renamed(_atoms("A", "A"), 0, name,
      record="HETATM")[0], number, icode)
    assert_equal(_chains(part + ["TER"] + extra.splitlines(), text), want,
      "%s %d%s" % (name, number, icode))
  # two segments that meet at one number (1 to 3, 3 to 7), beside a
  # sequence that has the eight residues: 7 from the numbers
  lines = seven[:3] + ["TER"] + [numbered(line, 3 + i)
    for i, line in enumerate(_atoms("TAYIA", "A"))]
  found = _chains(lines, ">own\nMKTAYIA\n>other\nLMKTTAYIALL\n")
  assert_equal(found["A"][:2], (8, 7))
  # ... also with the ends of a longer chain missing (51 to 250 of 300)
  long_sequence = (FIRST + SECOND) * 6
  long_sequence = long_sequence[:300]
  assert_equal(len(long_sequence), 300)
  middle = _atoms(long_sequence[50:250], "A", first=51)
  assert_equal(_chains(_renamed(middle, 100, "SEP", record="HETATM"),
    ">x\n%s\n" % long_sequence), {"A": (199, 300, round(199 / 300., 3))})
  # a modified residue after the chain, in a segment of its own
  after = _renamed(_atoms("A", "A", first=22), 0, "SEP", record="HETATM")
  assert_equal(_chains(part + ["TER"] + after, text), known)
  # a water and a ligand numbered next after the chain, and far away
  # (ADE is adenine, not a nucleotide of a chain)
  for name in ("HOH", "ATP", "GDP", "ADE"):
    for number in (21, 9999):
      extra = _renamed(_atoms("A", "A", first=number), 0, name,
        record="HETATM")
      for lines in (part + extra, part + ["TER"] + extra):
        assert_equal(_chains(lines, text), known,
          "%s %d" % (name, number))
  # a water and a ligand written between the residues of the chain
  for name in ("HOH", "ATP"):
    extra = _renamed(_atoms("A", "A", first=300), 0, name, record="HETATM")
    assert_equal(_chains(part[:9] + extra + part[9:], text), known)
  # a ligand in one alternative conformation at the number of a
  # residue of the chain that is in another
  ligand = _renamed(part, 4, "ATP", record="HETATM", altloc="A", occ=0.5)[4]
  residue = _renamed(part, 4, "LYS", altloc="B", occ=0.5)[4]
  assert_equal(_chains(part[:4] + [ligand, residue] + part[5:], text),
    one_less)
  print("  PASSED")


def test_a_chain_of_a_few_residues():
  """One or two residues are found in nearly any sequence: a chain of
  fewer than six counted residues (an amino acid that is a ligand, a
  short peptide) is counted from its numbers, as before."""
  print("Test: a_chain_of_a_few_residues")
  text = ">x\n%s\n" % FIRST
  whole = _atoms(FIRST, "A")
  assert_equal(FIRST.count("E") > 0, True)
  assert_equal(_chains(whole + ["TER"] + _atoms("E", "B"), text),
    {"A": (33, 33, 1.0), "B": (1, 1, 1.0)})
  for n, want in ((2, (2, 2, 1.0)), (5, (5, 5, 1.0)),
      (6, (6, 33, round(6 / 33., 3))), (7, (7, 33, round(7 / 33., 3)))):
    assert_equal(_chains(_atoms(FIRST[10:10 + n], "B", first=11), text),
      {"B": want}, "%d residues" % n)
  # five residues with a number passed over are five (11 to 13, 15, 16)
  five = (_atoms(FIRST[10:13], "B", first=11)
    + _atoms(FIRST[14:16], "B", first=15))
  assert_equal(_chains(five, text), {"B": (5, 6, round(5 / 6., 3))})
  # the number is an argument
  folder = tempfile.mkdtemp()
  try:
    path = os.path.join(folder, "seq.fa")
    with open(path, "w", encoding="utf-8") as f:
      f.write(text)
    hierarchy = _model(_atoms(FIRST[10:14], "B", first=11)).get_hierarchy()
    read = vi._expected_lengths_from_sequence
    assert_equal(read(hierarchy, path), {})
    assert_equal(read(hierarchy, path, min_residues=5), {})
    assert_equal(read(hierarchy, path, min_residues=4), {"B": 33})
  finally:
    shutil.rmtree(folder, ignore_errors=True)
  print("  PASSED")


def test_the_gaps_are_those_of_the_residue_numbers():
  """The sequence must have as many residues in a gap as the residue
  numbers pass over, however wide the gap."""
  print("Test: the_gaps_are_those_of_the_residue_numbers")
  text = ">x\n%s\n" % FIRST
  # residues 1 to 5 and 9999: a gap wider than a sequence of 9900 has
  # room for, and one that a sequence of 13200 has
  far = _atoms(FIRST[:5] + FIRST[(9999 - 1) % 33], "A")
  far = far[:5] + [far[5][:22] + "9999" + far[5][26:]]
  assert_equal(_chains(far, ">x\n%s\n" % (FIRST * 300)),
    {"A": (6, 9999, round(6 / 9999., 3))})
  assert_equal(_chains(far, ">x\n%s\n" % (FIRST * 400)),
    {"A": (6, 13200, round(6 / 13200., 3))})
  # a gap one residue wider or narrower than the sequence has there
  for first, want in ((16, (23, 33, round(23 / 33., 3))),
      (17, (23, 29, round(23 / 29., 3))),
      (15, (23, 27, round(23 / 27., 3)))):
    gap = (_atoms(FIRST[2:10], "A", first=3)
      + _atoms(FIRST[15:30], "A", first=first))
    assert_equal(_chains(gap, text), {"A": want}, "from %d" % first)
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
    sequence = "A" * 18 + "G" * between + "A" + "L" * (44 - 19 - between)
    assert_equal(_chains(lines, ">x\n%s\n" % sequence), {"A": want})
  # residue numbers that begin again (1 to 10 twice, for residues 1 to
  # 20 of the sequence): 20 residues, 10 numbers
  again = _atoms(FIRST[:10], "A") + _atoms(FIRST[10:20], "A")
  assert_equal(_chains(again, text)["A"][:2], (20, 10))
  # residue numbers that go down with no number twice (11 to 20, then
  # 1 to 10, for the same residues): from the numbers
  down = _atoms(FIRST[:10], "A", first=11) + _atoms(FIRST[10:20], "A")
  assert_equal(_chains(down, text)["A"][:2], (20, 20))
  # residue numbers that go up and down
  lines = []
  for i in range(20):
    lines += _atoms("A", "A", first=(1 if i % 2 == 0 else 9000))
  assert_equal(_chains(lines, ">x\n%s\n" % ("A" * 30))["A"][:2],
    (20, 9000))
  print("  PASSED")


def test_the_layouts_of_a_sequence_file():
  """What the inspector's reader takes for a sequence: a blank line
  and a * end one, a comment line is none; a file with anything else
  in it, or with a name in the form of a PIR name, is not used."""
  print("Test: the_layouts_of_a_sequence_file")
  both = _atoms(FIRST, "A") + ["TER"] + _atoms(SECOND, "B")
  complete = {"A": (33, 33, 1.0), "B": (20, 20, 1.0)}
  parts = (_atoms(FIRST[3:20], "A", first=4) + ["TER"]
    + _atoms(SECOND[:15], "B"))
  from_file = {"A": (17, 33, round(17 / 33., 3)), "B": (15, 20, 0.75)}
  from_numbers = {"A": (17, 17, 1.0), "B": (15, 15, 1.0)}
  layouts = (
    ("names", ">one\n%s\n>two\n%s\n" % (FIRST, SECOND)),
    ("a blank line", "%s\n\n%s\n" % (FIRST, SECOND)),
    ("a name and a blank line", ">one\n%s\n\n%s\n" % (FIRST, SECOND)),
    ("blank lines everywhere",
      "\n\n>one\n\n%s\n \n\n>two\n%s\n\n\n" % (FIRST, SECOND)),
    ("line ends of another system", "%s\r\n\r\n%s\r\n" % (FIRST, SECOND)),
    ("two lines for a sequence",
      ">one\n%s\n%s\n>two\n%s\n" % (FIRST[:20], FIRST[20:], SECOND)),
    ("spaces and numbers", ">one\n 1 %s %s 33\n>two\n%s\n" % (
      FIRST[:10], FIRST[10:], SECOND)),
    ("lower case", ">one\n%s\n>two\n%s\n" % (FIRST.lower(), SECOND.lower())),
    ("a * after each", "%s*\n%s*\n" % (FIRST, SECOND)),
    ("names with a ;", ">one;x\n%s\n>sp|P1;y\n%s\n" % (FIRST, SECOND)),
    ("a space after the >", "> one\n%s\n>\ttwo\n%s\n" % (FIRST, SECOND)),
    ("a name in another encoding",
      (u">prot\u00e9ine\n%s\n>two\n%s\n" % (FIRST, SECOND)).encode(
        "latin-1")),
    ("a comment line", ">one\n;first chain\n%s\n>two\n%s\n" % (FIRST, SECOND)),
    ("a name with no sequence", ">none\n>one\n%s\n>two\n%s\n>last\n" % (
      FIRST, SECOND)),
    ("a mark at the start", u"\ufeff>one\n%s\n>two\n%s\n" % (FIRST, SECOND)),
  )
  for what, text in layouts:
    for name in ("seq.fa", "seq.dat"):
      assert_equal(_chains(both, text, name=name), complete,
        "%s, %s" % (what, name))
      assert_equal(_chains(parts, text, name=name), from_file,
        "%s, %s" % (what, name))
  # anything that is no letter in a line of sequence: the file is not
  # used (an alignment with gaps, a * within a line, other marks)
  for what, text in (
      ("a gap", ">one\n%s-%s\n>two\n%s\n" % (FIRST[:9], FIRST[9:], SECOND)),
      ("a * within", ">one\n%s*%s\n" % (FIRST, SECOND)),
      ("a mark", ">one\n%s\n>two\n%s?\n" % (FIRST, SECOND)),
      ("a letter of another alphabet",
        u">one\n%s\u00e9\n>two\n%s\n" % (FIRST, SECOND))):
    assert_equal(_chains(parts, text), from_numbers, what)
  # a name in the form of a PIR name (> and two characters, then ;):
  # the next line may be a title or the sequence, so the file is not
  # used, whatever its name and whatever else it has
  for what, text in (
      ("PIR", ">P1;one\nalpha globulin\n%s*\n>P1;two\nthe other\n%s*\n" % (
        FIRST, SECOND)),
      ("PIR with an empty title",
        ">P1;one\n\n%s*\n>F1;two\n\n%s*\n" % (FIRST, SECOND)),
      ("PIR without a title", ">P1;one\n%s*\n>P1;two\n%s*\n" % (
        FIRST, SECOND)),
      ("PIR with a title that begins with >",
        ">P1;one\n>alpha\n%s*\n>P1;two\n>other\n%s*\n" % (FIRST, SECOND)),
      ("PIR of a DNA", ">one\n%s\n>two\n%s\n>DL;d\ntitle\nGATTACA*\n" % (
        FIRST, SECOND)),
      ("lower case", ">p1;one\ntitle\n%s*\n>two\n%s\n" % (FIRST, SECOND)),
      ("a space after the >",
        "> P1;one\ntitle\n%s*\n>\tP1;two\ntitle\n%s*\n" % (FIRST, SECOND)),
      ("names like those of PIR", ">A1;one\n%s\n>B2;two\n%s\n" % (
        FIRST, SECOND)),
      ("one such name, last", ">one\n%s\n>two\n%s\n>P1;native\n%s\n" % (
        FIRST, SECOND, FIRST))):
    for name in ("seq.fa", "seq.pir"):
      assert_equal(_chains(both, text, name=name), complete,
        "%s, %s" % (what, name))
      assert_equal(_chains(parts, text, name=name), from_numbers,
        "%s, %s" % (what, name))
  # (a complete chain beside a longer construct under such a name)
  assert_equal(_chains(_atoms(FIRST, "A"),
    ">P1;native\n%s\n>fusion\n%sGGGGGG\n" % (FIRST, FIRST)),
    {"A": (33, 33, 1.0)})
  print("  PASSED")


def test_a_protein_and_a_nucleic_acid():
  """A, C, G and T are amino acids and nucleotides both: a protein
  found in a sequence written in the letters of DNA and RNA is counted
  from its numbers.  So is every DNA or RNA chain: a few nucleotides
  are found by chance in a long RNA."""
  print("Test: a_protein_and_a_nucleic_acid")
  rna = "GGCUAGCUAGCUAGCUAGGCAUCGAUCGAUCGG"
  protein = ">p\n%s\n" % FIRST
  # eight alanines beside a messenger RNA's tail; six residues in a DNA
  assert_equal(_chains(_atoms("AAAAAAAA", "B"),
    protein + ">tail\n%s\n" % ("A" * 28)), {"B": (8, 8, 1.0)})
  six = _atoms("GAGACA", "B")
  assert_equal(_chains(six, protein + ">dna\nTTGAGACATT\n"),
    {"B": (6, 6, 1.0)})
  # ... a DNA with a letter for one of two nucleotides (R)
  assert_equal(_chains(six, protein + ">dna\nTTGAGACATR\n"),
    {"B": (6, 6, 1.0)})
  # ... in a protein that has them: its length
  assert_equal(_chains(six, protein + ">q\nMKGAGACAWL\n"),
    {"B": (6, 10, 0.6)})
  # ... and in the two, of one length or of two: which it is cannot be
  # told
  assert_equal(_chains(six, ">dna\nTTGAGACATT\n>q\nMKGAGACAWL\n"),
    {"B": (6, 6, 1.0)})
  assert_equal(_chains(six, ">dna\nGAGACA\n>q\nMKGAGACAWL\n"),
    {"B": (6, 6, 1.0)})
  # an RNA: from its numbers, with its own sequence in the file (17
  # of 33 built), with it written with T, and with none
  part = _nucleotides(rna[3:20], "R", first=4)
  for text in (">r\n%s\n" % rna, ">r\n%s\n" % rna.replace("U", "T"),
      protein, ">q\nMK%sWL\n" % rna):
    assert_equal(_chains(part, text), {"R": (17, 17, 1.0)})
  # six nucleotides of a messenger RNA that a long RNA has too
  long_rna = rna * 40 + "AACGUG" + rna * 40
  assert_equal(_chains(_nucleotides("AACGUG", "M"),
    protein + ">r\n%s\n" % long_rna), {"M": (6, 6, 1.0)})
  # a DNA (residue names DG, DA, DT, DC)
  dna = [line[:17] + " D" + line[19:]
    for line in _nucleotides("GATTACAGAT", "D", first=3)]
  for text in (">d\nCCGATTACAGATCC\n", ">r\nCCGAUUACAGAUCC\n"):
    assert_equal(_chains(dna, text), {"D": (10, 10, 1.0)})
  # amino acids and nucleotides under one chain ID: from the numbers,
  # beside a sequence that has the amino acids
  mixed = _atoms(FIRST[3:20], "M", first=4) + _nucleotides(
    "A", "M", first=21)
  assert_equal(_chains(mixed, protein), {"M": (18, 18, 1.0)})
  # ... also when the nucleotide is a DU
  with_du = mixed[:-3] + [line[:17] + " DU" + line[20:]
    for line in mixed[-3:]]
  assert_equal(_chains(with_du, protein), {"M": (18, 18, 1.0)})
  # the RNA and a protein, each with its sequence: the protein from
  # its sequence
  lines = _atoms(FIRST[3:20], "A", first=4) + ["TER"] + part
  assert_equal(_chains(lines, protein + ">r\n%s\n" % rna), {
    "A": (17, 33, round(17 / 33., 3)), "R": (17, 17, 1.0)})
  print("  PASSED")


def test_the_residues_that_are_counted():
  """The residues counted are the amino acids of
  iotbx.pdb.amino_acid_codes and ten nucleotides, DU among them.  The
  names of CNS (ADE, URI) are ligands, in the model contents too."""
  print("Test: the_residues_that_are_counted")
  for name, counted in (("ALA", True), ("MSE", True), ("UNK", True),
      ("SEC", True), ("PYL", True), ("SEP", False), ("DAL", False),
      ("HOH", False), ("DA", False), ("ATP", False)):
    assert_equal(vi._is_amino_acid(name), counted, name)
  for name, counted in (("DA", True), ("DT", True), ("A", True),
      ("U", True), ("DU", True), ("ADE", False), ("URI", False),
      ("GUA", False), ("CYT", False), ("THY", False),
      ("PSU", False), ("GDP", False), ("ALA", False), ("HOH", False)):
    assert_equal(vi._is_nucleotide(name), counted, name)
  text = ">p\n%s\n" % FIRST
  def contents(lines):
    found = vi._contents_and_ligand_conformers(
      _model(lines).get_hierarchy())[0]
    return (found["residue_count"],
      [(d["name"], d["chain"], d["resid"]) for d in found["ligands"]])
  # a DNA chain of five, the last one named DU and named ADE, with
  # ATOM and with HETATM records (four atoms each)
  dna = []
  for line in _nucleotides("GATCA", "D"):
    dna.append(line[:17] + " D" + line[19:])
    if " P  " in line:
      dna.append(line[:12] + " OP1" + line[16:17] + " D" + line[19:30]
        + "%8.3f" % 9.0 + line[38:])
  for name, built, ligands in ((" DU", 5, []), ("ADE", 4, [("ADE", "D", 5)])):
    for record in ("ATOM  ", "HETATM"):
      lines = dna[:-4] + [record + line[6:17] + name + line[20:]
        for line in dna[-4:]]
      assert_equal(_chains(lines, text), {"D": (built, built, 1.0)},
        "%s %s" % (name, record))
      assert_equal(contents(lines), (built,
        ligands if record == "HETATM" else []), "%s %s" % (name, record))
  # a complete protein with an adenine (ADE) under its chain ID: the
  # chain is matched, and the adenine is a ligand
  adenine = ["HETATM" + line[6:17] + "ADE A 301" + line[26:]
    for line in dna[-4:]]
  lines = _atoms(FIRST, "A") + adenine
  assert_equal(_chains(lines, text), {"A": (33, 33, 1.0)})
  assert_equal(contents(lines), (33, [("ADE", "A", 301)]))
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


def test_files_that_give_nothing_are_as_before():
  """No file, an empty file, a file with no sequence in it, a model
  file with two models, and a file that cannot be read: the number
  comes from the residue numbers, and nothing is raised."""
  print("Test: files_that_give_nothing_are_as_before")
  part = _atoms(FIRST[3:20], "A", first=4)
  want = {"A": (17, 17, 1.0)}
  for text in (None, "", "\n\n", ">only a name\n"):
    assert_equal(_chains(part, text), want, "file: %r" % (text,))
  models = (["MODEL        1"] + part + ["ENDMDL", "MODEL        2"]
    + part + ["ENDMDL"])
  assert_equal(_chains(models, ">one\n%s\n" % FIRST), want)
  # a file that cannot be read (a stand-in for the reader raises)
  def unreadable(path):
    raise IOError("cannot be read")
  reader = getattr(vi, "_sequences_of_file", None)
  vi._sequences_of_file = unreadable
  try:
    assert_equal(_chains(part, ">one\n%s\n" % FIRST), want)
  finally:
    if reader is None:
      del vi._sequences_of_file
    else:
      vi._sequences_of_file = reader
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
