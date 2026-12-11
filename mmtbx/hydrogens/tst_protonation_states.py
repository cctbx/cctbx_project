"""
Tests for mmtbx.hydrogens.protonation_states: protonation states read from
the hydrogens a model has (side chains, chain ends, both sides of a chain
break), and the_run_down's section that prints them.
"""
from __future__ import absolute_import, division, print_function

import os
from six.moves import cStringIO as StringIO

import iotbx.pdb
from libtbx.test_utils import approx_equal
from mmtbx.hydrogens import protonation_states
from mmtbx.hydrogens.protonation_states import (
  assign_states, from_hierarchy, residue_info, sulphur_contacts)


def three(s):
  """A state's text, unusual and qm_ok (exercise_atoms checks its atoms);
  None for None."""
  return None if s is None else tuple(s[:3])


def three_each(states):
  return dict((k, [three(s) for s in v]) for k, v in states.items())


def side_chain_state(*args, **kw):
  return three(protonation_states.side_chain_state(*args, **kw))


def n_end_state(*args, **kw):
  return three(protonation_states.n_end_state(*args, **kw))


def c_end_state(*args, **kw):
  return three(protonation_states.c_end_state(*args, **kw))

# Nine residues of trypsin (1UTN, hydrogens by reduce2 with its default
# n_terminal_charge=residue_one, so Ile 16 has only H): Ile 16-Val 17,
# His 40-Cys 42, His 57-Tyr 59, Asn 245. Cys 42 and Cys 58 form a
# disulphide; both His have HD1 and HE2; Tyr 59 has HH; Asn 245 has OXT.
fragment_str = """\
CRYST1   54.150   56.730   66.250  90.00  90.00  90.00 P 21 21 21
ATOM      1  N   ILE A  16      35.404  20.038  20.125  1.00 10.00           N
ATOM      2  CA  ILE A  16      35.419  21.015  19.012  1.00 10.00           C
ATOM      3  C   ILE A  16      36.709  20.840  18.206  1.00 10.00           C
ATOM      4  O   ILE A  16      37.801  20.902  18.796  1.00 10.00           O
ATOM      5  CB  ILE A  16      35.371  22.445  19.570  1.00 10.00           C
ATOM      6  CG1 ILE A  16      34.179  22.810  20.448  1.00 10.00           C
ATOM      7  CG2 ILE A  16      35.460  23.442  18.410  1.00 10.00           C
ATOM      8  CD1 ILE A  16      32.833  22.854  19.736  1.00 10.00           C
ATOM      9  H   ILE A  16      34.616  19.780  20.353  1.00 10.00           H
ATOM     10  HA  ILE A  16      34.651  20.864  18.439  1.00 10.00           H
ATOM     11  HB  ILE A  16      36.133  22.487  20.169  1.00 10.00           H
ATOM     12 HG12 ILE A  16      34.109  22.152  21.158  1.00 10.00           H
ATOM     13 HG13 ILE A  16      34.335  23.690  20.825  1.00 10.00           H
ATOM     14 HG21 ILE A  16      34.711  23.297  17.811  1.00 10.00           H
ATOM     15 HG22 ILE A  16      35.429  24.344  18.766  1.00 10.00           H
ATOM     16 HG23 ILE A  16      36.295  23.301  17.936  1.00 10.00           H
ATOM     17 HD11 ILE A  16      32.646  21.979  19.361  1.00 10.00           H
ATOM     18 HD12 ILE A  16      32.145  23.094  20.376  1.00 10.00           H
ATOM     19 HD13 ILE A  16      32.872  23.516  19.028  1.00 10.00           H
ATOM     20  N   VAL A  17      36.544  20.554  16.931  1.00 10.00           N
ATOM     21  CA  VAL A  17      37.665  20.378  16.004  1.00 10.00           C
ATOM     22  C   VAL A  17      37.826  21.679  15.247  1.00 10.00           C
ATOM     23  O   VAL A  17      36.878  22.215  14.680  1.00 10.00           O
ATOM     24  CB  VAL A  17      37.414  19.233  15.027  1.00 10.00           C
ATOM     25  CG1 VAL A  17      38.573  19.071  14.040  1.00 10.00           C
ATOM     26  CG2 VAL A  17      37.159  17.950  15.812  1.00 10.00           C
ATOM     27  H   VAL A  17      35.776  20.452  16.559  1.00 10.00           H
ATOM     28  HA  VAL A  17      38.473  20.159  16.493  1.00 10.00           H
ATOM     29  HB  VAL A  17      36.629  19.432  14.493  1.00 10.00           H
ATOM     30 HG11 VAL A  17      39.386  18.884  14.535  1.00 10.00           H
ATOM     31 HG12 VAL A  17      38.375  18.336  13.439  1.00 10.00           H
ATOM     32 HG13 VAL A  17      38.675  19.893  13.535  1.00 10.00           H
ATOM     33 HG21 VAL A  17      36.382  18.076  16.379  1.00 10.00           H
ATOM     34 HG22 VAL A  17      37.000  17.224  15.188  1.00 10.00           H
ATOM     35 HG23 VAL A  17      37.937  17.753  16.357  1.00 10.00           H
ATOM    307  N   HIS A  40      33.412  14.488  33.018  1.00 10.00           N
ATOM    308  CA  HIS A  40      32.632  15.218  32.042  1.00 10.00           C
ATOM    309  C   HIS A  40      32.079  14.311  30.991  1.00 10.00           C
ATOM    310  O   HIS A  40      32.836  13.547  30.382  1.00 10.00           O
ATOM    311  CB  HIS A  40      33.555  16.293  31.386  1.00 10.00           C
ATOM    312  CG  HIS A  40      32.929  16.927  30.184  1.00 10.00           C
ATOM    313  ND1 HIS A  40      32.077  17.992  30.256  1.00 10.00           N
ATOM    314  CD2 HIS A  40      33.035  16.554  28.872  1.00 10.00           C
ATOM    315  CE1 HIS A  40      31.674  18.220  29.013  1.00 10.00           C
ATOM    316  NE2 HIS A  40      32.245  17.373  28.159  1.00 10.00           N
ATOM    317  H   HIS A  40      34.248  14.690  33.047  1.00 10.00           H
ATOM    318  HA  HIS A  40      31.876  15.648  32.472  1.00 10.00           H
ATOM    319  HB2 HIS A  40      33.739  16.991  32.034  1.00 10.00           H
ATOM    320  HB3 HIS A  40      34.384  15.872  31.108  1.00 10.00           H
ATOM    321  HD1 HIS A  40      31.849  18.426  30.963  1.00 10.00           H
ATOM    322  HD2 HIS A  40      33.557  15.862  28.536  1.00 10.00           H
ATOM    323  HE1 HIS A  40      31.071  18.885  28.770  1.00 10.00           H
ATOM    324  HE2 HIS A  40      32.129  17.354  27.307  1.00 10.00           H
ATOM    325  N   PHE A  41      30.804  14.414  30.638  1.00 10.00           N
ATOM    326  CA  PHE A  41      30.285  13.612  29.535  1.00 10.00           C
ATOM    327  C   PHE A  41      29.452  14.394  28.531  1.00 10.00           C
ATOM    328  O   PHE A  41      29.161  13.822  27.464  1.00 10.00           O
ATOM    329  CB  PHE A  41      29.476  12.412  30.094  1.00 10.00           C
ATOM    330  CG  PHE A  41      28.203  12.785  30.783  1.00 10.00           C
ATOM    331  CD1 PHE A  41      28.150  13.077  32.126  1.00 10.00           C
ATOM    332  CD2 PHE A  41      26.989  12.900  30.085  1.00 10.00           C
ATOM    333  CE1 PHE A  41      26.985  13.471  32.764  1.00 10.00           C
ATOM    334  CE2 PHE A  41      25.807  13.269  30.697  1.00 10.00           C
ATOM    335  CZ  PHE A  41      25.805  13.557  32.061  1.00 10.00           C
ATOM    336  H   PHE A  41      30.229  14.931  31.014  1.00 10.00           H
ATOM    337  HA  PHE A  41      31.046  13.284  29.032  1.00 10.00           H
ATOM    338  HB2 PHE A  41      29.248  11.824  29.357  1.00 10.00           H
ATOM    339  HB3 PHE A  41      30.029  11.940  30.737  1.00 10.00           H
ATOM    340  HD1 PHE A  41      28.930  13.007  32.628  1.00 10.00           H
ATOM    341  HD2 PHE A  41      26.981  12.720  29.173  1.00 10.00           H
ATOM    342  HE1 PHE A  41      27.000  13.678  33.671  1.00 10.00           H
ATOM    343  HE2 PHE A  41      25.020  13.325  30.204  1.00 10.00           H
ATOM    344  HZ  PHE A  41      25.017  13.804  32.490  1.00 10.00           H
ATOM    345  N   CYS A  42      28.981  15.593  28.809  1.00 10.00           N
ATOM    346  CA  CYS A  42      28.182  16.352  27.889  1.00 10.00           C
ATOM    347  C   CYS A  42      28.217  17.799  28.344  1.00 10.00           C
ATOM    348  O   CYS A  42      28.547  18.145  29.472  1.00 10.00           O
ATOM    349  CB  CYS A  42      26.716  15.878  27.890  1.00 10.00           C
ATOM    350  SG  CYS A  42      26.303  14.516  26.771  1.00 10.00           S
ATOM    351  H   CYS A  42      29.119  16.000  29.554  1.00 10.00           H
ATOM    352  HA  CYS A  42      28.521  16.247  26.986  1.00 10.00           H
ATOM    353  HB2 CYS A  42      26.496  15.585  28.788  1.00 10.00           H
ATOM    354  HB3 CYS A  42      26.157  16.630  27.640  1.00 10.00           H
ATOM    547  N   HIS A  57      19.937  12.793  24.319  1.00 10.00           N
ATOM    548  CA  HIS A  57      20.875  11.669  24.245  1.00 10.00           C
ATOM    549  C   HIS A  57      21.940  11.762  25.320  1.00 10.00           C
ATOM    550  O   HIS A  57      22.668  10.757  25.517  1.00 10.00           O
ATOM    551  CB  HIS A  57      21.484  11.480  22.849  1.00 10.00           C
ATOM    552  CG  HIS A  57      22.624  12.343  22.453  1.00 10.00           C
ATOM    553  ND1 HIS A  57      22.534  13.494  21.716  1.00 10.00           N
ATOM    554  CD2 HIS A  57      23.962  12.176  22.716  1.00 10.00           C
ATOM    555  CE1 HIS A  57      23.756  13.987  21.540  1.00 10.00           C
ATOM    556  NE2 HIS A  57      24.643  13.227  22.132  1.00 10.00           N
ATOM    557  H   HIS A  57      19.994  13.356  23.672  1.00 10.00           H
ATOM    558  HA  HIS A  57      20.370  10.857  24.407  1.00 10.00           H
ATOM    559  HB2 HIS A  57      21.797  10.564  22.787  1.00 10.00           H
ATOM    560  HB3 HIS A  57      20.781  11.636  22.199  1.00 10.00           H
ATOM    561  HD1 HIS A  57      21.806  13.841  21.416  1.00 10.00           H
ATOM    562  HD2 HIS A  57      24.342  11.479  23.201  1.00 10.00           H
ATOM    563  HE1 HIS A  57      23.953  14.761  21.064  1.00 10.00           H
ATOM    564  HE2 HIS A  57      25.493  13.358  22.153  1.00 10.00           H
ATOM    565  N   CYS A  58      22.044  12.851  26.088  1.00 10.00           N
ATOM    566  CA  CYS A  58      22.905  12.989  27.208  1.00 10.00           C
ATOM    567  C   CYS A  58      22.226  12.497  28.481  1.00 10.00           C
ATOM    568  O   CYS A  58      22.881  12.548  29.523  1.00 10.00           O
ATOM    569  CB  CYS A  58      23.324  14.466  27.403  1.00 10.00           C
ATOM    570  SG  CYS A  58      24.440  15.057  26.104  1.00 10.00           S
ATOM    571  H   CYS A  58      21.582  13.564  25.952  1.00 10.00           H
ATOM    572  HA  CYS A  58      23.702  12.459  27.048  1.00 10.00           H
ATOM    573  HB2 CYS A  58      22.530  15.023  27.393  1.00 10.00           H
ATOM    574  HB3 CYS A  58      23.781  14.555  28.254  1.00 10.00           H
ATOM    575  N   TYR A  59      20.992  12.069  28.469  1.00 10.00           N
ATOM    576  CA  TYR A  59      20.339  11.655  29.708  1.00 10.00           C
ATOM    577  C   TYR A  59      21.131  10.603  30.462  1.00 10.00           C
ATOM    578  O   TYR A  59      21.513   9.598  29.829  1.00 10.00           O
ATOM    579  CB  TYR A  59      18.856  11.165  29.396  1.00 10.00           C
ATOM    580  CG  TYR A  59      18.371  10.478  30.658  1.00 10.00           C
ATOM    581  CD1 TYR A  59      17.971  11.244  31.741  1.00 10.00           C
ATOM    582  CD2 TYR A  59      18.384   9.081  30.769  1.00 10.00           C
ATOM    583  CE1 TYR A  59      17.563  10.649  32.905  1.00 10.00           C
ATOM    584  CE2 TYR A  59      18.023   8.510  31.954  1.00 10.00           C
ATOM    585  CZ  TYR A  59      17.604   9.295  33.006  1.00 10.00           C
ATOM    586  OH  TYR A  59      17.229   8.705  34.189  1.00 10.00           O
ATOM    587  H   TYR A  59      20.502  12.004  27.765  1.00 10.00           H
ATOM    588  HA  TYR A  59      20.285  12.416  30.307  1.00 10.00           H
ATOM    589  HB2 TYR A  59      18.283  11.920  29.192  1.00 10.00           H
ATOM    590  HB3 TYR A  59      18.852  10.536  28.657  1.00 10.00           H
ATOM    591  HD1 TYR A  59      17.980  12.172  31.677  1.00 10.00           H
ATOM    592  HD2 TYR A  59      18.635   8.552  30.046  1.00 10.00           H
ATOM    593  HE1 TYR A  59      17.262  11.165  33.617  1.00 10.00           H
ATOM    594  HE2 TYR A  59      18.060   7.586  32.052  1.00 10.00           H
ATOM    595  HH  TYR A  59      17.205   7.870  34.099  1.00 10.00           H
ATOM   3413  N   ASN A 245       7.388  22.547  37.120  1.00 10.00           N
ATOM   3414  CA  ASN A 245       8.348  21.607  37.694  1.00 10.00           C
ATOM   3415  C   ASN A 245       9.459  22.353  38.434  1.00 10.00           C
ATOM   3416  O   ASN A 245       9.473  23.604  38.269  1.00 10.00           O
ATOM   3417  CB  ASN A 245       8.985  20.791  36.587  1.00 10.00           C
ATOM   3418  CG  ASN A 245       8.062  19.784  35.967  1.00 10.00           C
ATOM   3419  OD1 ASN A 245       7.919  18.663  36.521  1.00 10.00           O
ATOM   3420  ND2 ASN A 245       7.420  20.173  34.914  1.00 10.00           N
ATOM   3421  OXT ASN A 245      10.274  21.731  39.119  1.00 10.00           O
ATOM   3422  H   ASN A 245       7.744  23.273  36.829  1.00 10.00           H
ATOM   3423  HA  ASN A 245       7.887  21.021  38.314  1.00 10.00           H
ATOM   3424  HB2 ASN A 245       9.279  21.393  35.886  1.00 10.00           H
ATOM   3425  HB3 ASN A 245       9.744  20.310  36.952  1.00 10.00           H
ATOM   3426 HD21 ASN A 245       7.536  20.969  34.609  1.00 10.00           H
ATOM   3427 HD22 ASN A 245       6.877  19.636  34.518  1.00 10.00           H
"""


def exercise_side_chains():
  assert side_chain_state("HIS", {"HD1", "HE2"}) == ("His+ (HD1, HE2)", True,
                                                      True)
  assert side_chain_state("HIS", {"HD1"}) == ("His HD1", False, True)
  assert side_chain_state("HIS", {"HE2"}) == ("His HE2", False, True)
  assert side_chain_state("HIS", set()) == ("His, no HD1 or HE2", True, False)
  assert side_chain_state("ASP", {"HB2", "HB3"}) is None
  assert side_chain_state("ASP", {"HD2"}) == ("Asp neutral (HD2)", True, True)
  assert side_chain_state("GLU", {"HE2"}) == ("Glu neutral (HE2)", True, True)
  # an H on both of its O: an error in the model
  assert side_chain_state("ASP", {"HD1", "HD2"}) == (
    "Asp, HD1 and HD2 (an error)", True, False)
  assert side_chain_state("GLU", {"HE1", "HE2"}) == (
    "Glu, HE1 and HE2 (an error)", True, False)
  assert side_chain_state("LYS", {"HZ1", "HZ2", "HZ3"}) is None
  assert side_chain_state("LYS", {"HZ1", "HZ2"}) == ("Lys neutral (NH2)",
                                                     True, True)
  assert side_chain_state("LYS", {"HZ1"}) == ("Lys, one H on NZ", True, False)
  assert side_chain_state("LYS", set()) == ("Lys, no H on NZ", True, False)
  arg = {"HE", "HH11", "HH12", "HH21", "HH22"}
  assert side_chain_state("ARG", arg) is None
  assert side_chain_state("ARG", arg - {"HH12"}) == (
    "Arg neutral (no HH12)", True, True)
  assert side_chain_state("ARG", {"HE"}) == (
    "Arg, no HH11, HH12, HH21, HH22", True, False)
  assert side_chain_state("TYR", {"HH"}) is None
  assert side_chain_state("TYR", {"HD1"}) == ("Tyr phenolate (no HH)", True,
                                               True)
  assert side_chain_state("SER", set()) is None
  # a Cys by what its sulphur does
  assert side_chain_state("CYS", {"HG"}) is None
  assert side_chain_state("CYS", set()) == ("Cys thiolate (no HG)", True, True)
  assert side_chain_state("CYS", set(), bonded=True) is None
  assert side_chain_state("CYS", {"HG"}, bonded=True) == (
    "Cys SH with its S bonded", True, False)     # an S with three bonds
  assert side_chain_state("CYS", set(), metal=True) == (
    "Cys thiolate at a metal", False, True)
  assert side_chain_state("CYS", {"HG"}, metal=True) == (
    "Cys SH at a metal", True, True)
  # a side chain cut short before the atom that carries the H says nothing
  short = {"N", "CA", "C", "O", "CB", "CG"}
  assert side_chain_state("LYS", set(), heavy=short) is None
  assert side_chain_state("HIS", set(), heavy=short) is None
  assert side_chain_state("CYS", set(), heavy={"N", "CA", "C", "CB"}) is None
  assert side_chain_state("LYS", set(), heavy=short | {"CD", "CE", "NZ"}) \
    == ("Lys, no H on NZ", True, False)


def exercise_chain_ends():
  assert n_end_state("GLY", {"H1", "H2", "H3"}) == ("N-terminus: NH3+", False,
                                                    True)
  assert n_end_state("GLY", {"H1", "H2"}) == (
    "N-terminus: NH2 (neutral)", True, True)
  # H for H1, as phenix adds H2 and H3 to a chain start's H
  assert n_end_state("GLY", {"H", "H2", "H3"}) == ("N-terminus: NH3+", False,
                                                   True)
  assert n_end_state("GLY", {"H1"}) == (
    "N-terminus: one of H1, H2, H3", True, False)
  assert n_end_state("GLY", {"H"}) == ("N-terminus: one H (peptide H)", True,
                                       False)
  assert n_end_state("GLY", set()) == ("N-terminus: no H", True, False)
  assert n_end_state("PRO", {"H2", "H3"}) == ("N-terminus: NH2+", False, True)
  assert n_end_state("PRO", {"H2"}) == ("N-terminus: NH (neutral)", True, True)
  assert c_end_state({"C", "O", "OXT"}, set()) == ("C-terminus: COO-", False,
                                                   True)
  assert c_end_state({"C", "O", "OXT"}, {"HXT"}) == (
    "C-terminus: COOH (neutral)", True, True)
  assert c_end_state({"C", "O"}, set()) == ("C-terminus: no OXT", True, False)
  # Phenix's small neutral cap: HC on the C in place of OXT
  assert c_end_state({"C", "O"}, {"HC"}) == ("C-terminus: COH (HC)", False,
                                             True)
  assert c_end_state({"C", "O", "OXT"}, {"HC"}) == (
    "C-terminus: OXT and HC (an error)", True, False)
  assert c_end_state({"C", "O"}, {"HC"}, at_break=True) == (
    "Break, C side: COH (HC)", True, True)
  # a Pro start's one H, whatever its name
  assert n_end_state("PRO", {"H"}) == ("N-terminus: NH (neutral)", True, True)
  # a Pro N cannot carry three H
  for h in ({"H1", "H2", "H3"}, {"H", "H2", "H3"}):
    assert n_end_state("PRO", h) == (
      "N-terminus: three H on a Pro N (an error)", True, False)
  # each state names its fields
  st = protonation_states.c_end_state({"C", "O", "OXT"}, set())
  assert (st.text, st.unusual, st.qm_ok) == ("C-terminus: COO-", False, True)
  # either side of a break is flagged whatever it holds
  assert n_end_state("THR", {"H"}, at_break=True) == (
    "Break, N side: one H (peptide H)", True, False)
  assert n_end_state("THR", {"H1", "H2", "H3"}, at_break=True) == (
    "Break, N side: NH3+", True, True)
  assert c_end_state({"C", "O"}, set(), at_break=True) == (
    "Break, C side: no OXT", True, False)


AA = {"N", "CA", "C", "O", "CB"}


def exercise_assign_states():
  r = residue_info
  # Gly 1 (its N bonded to a cap)-His 2 | His 3 (a break): the cap is no
  # end; the chain ends at His 3
  chain = [
    r("A GLY 1", "GLY", {"N", "CA", "C", "O"}, {"H", "HA2"}, True, True),
    r("A HIS 2", "HIS", AA | {"ND1", "NE2"}, {"H", "HE2"}, True, False),
    r("A HIS 3", "HIS", AA | {"ND1", "NE2", "OXT"}, {"H"}, False, False)]
  s = assign_states([chain])
  assert s.has_h
  assert three_each(s.states) == {
    "A HIS 2": [("His HE2", False, True),
                ("Break, C side: no OXT", True, False)],
    "A HIS 3": [("Break, N side: one H (peptide H)", True, False),
                ("His, no HD1 or HE2", True, False),
                ("C-terminus: COO-", False, True)]}
  assert s.not_read == {}
  # read only where the model places them: no His has HD1 or HE2 here
  # once His 2 loses HE2, so His is not read (and is counted as such);
  # the break is still told
  chain[1] = chain[1]._replace(h={"H"})
  s = assign_states([chain], placed_h_only=True)
  assert three_each(s.states) == {
    "A HIS 2": [("Break, C side: no OXT", True, False)],
    "A HIS 3": [("Break, N side: one H (peptide H)", True, False),
                ("C-terminus: COO-", False, True)]}
  assert s.not_read == {"HIS": 2}
  s = assign_states([chain])
  assert three(s.states["A HIS 2"][0]) == ("His, no HD1 or HE2", True, False)
  assert s.not_read == {}
  # a chain start with no H on N, where no chain start has any: not read,
  # though the N side of a break has its peptide H
  start = [r("B THR 5", "THR", AA | {"OG1"}, {"HA", "HG1"}, False, True),
           r("B ALA 6", "ALA", AA, {"H", "HA"}, True, False),
           r("B ALA 9", "ALA", AA | {"OXT"}, {"H", "HA"}, False, False)]
  s = assign_states([start], placed_h_only=True)
  assert three_each(s.states) == {
    "B ALA 6": [("Break, C side: no OXT", True, False)],
    "B ALA 9": [("Break, N side: one H (peptide H)", True, False),
                ("C-terminus: COO-", False, True)]}
  assert s.not_read == {"N-terminus": 1}
  assert three_each(assign_states([start]).states)["B THR 5"] == [
    ("N-terminus: no H", True, False)]
  # no hydrogens on the amino acids: nothing to read
  bare = [r("C ALA 1", "ALA", AA, set(), False, False)]
  s = assign_states([bare])
  assert not s.has_h and s.states == {} and s.not_read == {}


def add_residue(h, chain_id, lines):
  """Add the residue in ``lines`` (PDB records) to the first model of
  ``h`` as a chain of its own (a TER before it)."""
  extra = iotbx.pdb.input(source_info=None, lines=lines).construct_hierarchy()
  h.only_model().append_chain(extra.only_model().only_chain().detached_copy())


def atom_line(record, name, resname, chain_id, resseq, xyz, element):
  return "%-6s%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00 10.00" \
    "          %2s" % (record, 1, name, resname, chain_id, resseq,
                       xyz[0], xyz[1], xyz[2], element)


def states_of(hierarchy, **kw):
  return three_each(from_hierarchy(hierarchy, **kw).states)


def exercise_from_hierarchy():
  h = iotbx.pdb.input(source_info=None, lines=fragment_str
                      ).construct_hierarchy()
  s = from_hierarchy(h)
  assert s.has_h and s.not_read == {}
  n_side = ("Break, N side: one H (peptide H)", True, False, ("N",))
  c_side = ("Break, C side: no OXT", True, False, ("C", "O"))
  his = ("His+ (HD1, HE2)", True, True, ("ND1", "NE2"))
  assert s.states == {
    "A 16 ILE": [("N-terminus: one H (peptide H)", True, False, ("N",))],
    "A 17 VAL": [c_side],
    "A 40 HIS": [n_side, his],
    "A 42 CYS": [c_side],                          # in a disulphide
    "A 57 HIS": [n_side, his],
    "A 59 TYR": [c_side],                          # has HH
    "A 245 ASN": [n_side, ("C-terminus: COO-", False, True,
                           ("C", "O", "OXT"))]}, s.states
  # as a riding-H refinement leaves it: no His ring H, no Tyr HH
  for atom in list(h.atoms()):
    if (atom.parent().resname, atom.name.strip()) in (
        ("HIS", "HD1"), ("HIS", "HE2"), ("TYR", "HH")):
      atom.parent().remove_atom(atom)
  s = from_hierarchy(h)
  states = three_each(s.states)
  assert states["A 40 HIS"][1] == ("His, no HD1 or HE2", True, False)
  assert states["A 59 TYR"] == [("Tyr phenolate (no HH)", True, True),
                                  ("Break, C side: no OXT", True, False)]
  s = from_hierarchy(h, placed_h_only=True)
  states = three_each(s.states)
  assert states["A 40 HIS"] == [
    ("Break, N side: one H (peptide H)", True, False)]
  assert states["A 59 TYR"] == [("Break, C side: no OXT", True, False)]
  assert s.not_read == {"HIS": 2, "TYR": 1}
  # Cys 42 and Cys 58 in a disulphide; their keys as a caller names them
  h = iotbx.pdb.input(source_info=None, lines=fragment_str
                      ).construct_hierarchy()
  assert sulphur_contacts(h, key=lambda chain, rg: (
    chain.id, rg.resseq_as_int())) == ({("A", 42), ("A", 58)}, set())
  # Cys 58 taken out: Cys 42 is free, and without HG a thiolate; a zinc
  # at its sulphur makes that its usual state
  chain = h.only_model().only_chain()
  for rg in chain.residue_groups():
    if rg.resseq_as_int() == 58:
      chain.remove_residue_group(rg)
  assert states_of(h)["A 42 CYS"] == [("Cys thiolate (no HG)", True, True),
                                      ("Break, C side: no OXT", True, False)]
  atom = dict((a.name.strip(), a) for a in h.atoms()
              if a.parent().resname == "CYS")
  sg = atom["SG"].xyz
  # a sodium at its backbone O is not at its sulphur
  o = atom["O"].xyz
  add_residue(h, "B", [atom_line("HETATM", "NA", " NA", "B", 1,
                                 (o[0] + 2.4, o[1], o[2]), "NA")])
  assert states_of(h)["A 42 CYS"][0] == ("Cys thiolate (no HG)", True, True)
  add_residue(h, "C", [atom_line("HETATM", "ZN", " ZN", "C", 1,
                                 (sg[0] + 2.3, sg[1], sg[2]), "ZN")])
  assert approx_equal(atom["SG"].distance(list(h.atoms())[-1]), 2.3,
                      eps=0.01)
  assert states_of(h)["A 42 CYS"] == [("Cys thiolate at a metal", False, True),
                                      ("Break, C side: no OXT", True, False)]
  # a metal inside a ligand (a haem's Fe) is a metal too
  h = iotbx.pdb.input(source_info=None, lines=fragment_str
                      ).construct_hierarchy()
  chain = h.only_model().only_chain()
  for rg in chain.residue_groups():
    if rg.resseq_as_int() == 58:
      chain.remove_residue_group(rg)
  add_residue(h, "B", [
    atom_line("HETATM", "FE", "HEM", "B", 1, (sg[0] + 2.3, sg[1], sg[2]),
              "FE"),
    atom_line("HETATM", "NA", "HEM", "B", 1, (sg[0] + 4.3, sg[1], sg[2]),
              "N")])
  assert states_of(h)["A 42 CYS"][0] == ("Cys thiolate at a metal", False,
                                         True)
  # ends are found by distance, across chains: an NH2 cap written after a
  # TER takes Tyr 59's C end; a free Gly given as HETATM after Asn 245
  # (no TER) is a ligand, so Asn 245 still ends the chain
  h = iotbx.pdb.input(source_info=None, lines=fragment_str
                      ).construct_hierarchy()
  atom = dict((a.name.strip(), a) for a in h.atoms()
              if a.parent().resname == "TYR")
  c, o = atom["C"].xyz, atom["O"].xyz
  n = [c[i] + 1.33 * (c[i] - o[i]) / atom["C"].distance(atom["O"])
       for i in range(3)]
  add_residue(h, "A", [atom_line("HETATM", "N", "NH2", "A", 60, n, "N")])
  gly = [atom_line("HETATM", name, "GLY", "A", 300,
                   (x + 30, y + 30, z + 30), e) for name, x, y, z, e in (
    ("N", 0, 0, 0, "N"), ("CA", 1.46, 0, 0, "C"), ("C", 2.0, 1.4, 0, "C"),
    ("O", 1.3, 2.4, 0, "O"), ("H1", -0.5, 0.8, 0, "H"))]
  model = h.only_model()
  first = model.chains()[0]
  extra = iotbx.pdb.input(source_info=None, lines=gly).construct_hierarchy()
  first.append_residue_group(
    extra.only_model().only_chain().residue_groups()[0].detached_copy())
  s = states_of(h)
  assert "A 59 TYR" not in s, s["A 59 TYR"]
  assert "A 300 GLY" not in s
  assert s["A 245 ASN"] == [("Break, N side: one H (peptide H)", True, False),
                            ("C-terminus: COO-", False, True)]


def exercise_the_run_down():
  from iotbx.cli_parser import run_program
  from mmtbx.programs import next_gen_residue_typing
  file_name = "tst_protonation_states.pdb"
  with open(file_name, "w") as f:
    f.write(fragment_str)
  log = StringIO()
  results = run_program(
    program_class=next_gen_residue_typing.Program, logger=log,
    args=[file_name, "display_rmsz_outliers=False", "legend=False"])
  out = log.getvalue()
  assert "Protonation states" in out, out
  s = results["protonation_states"]
  assert three(s.states["A 40 HIS"][1]) == ("His+ (HD1, HE2)", True, True)
  assert "His+ (HD1, HE2)" in out and "A 40 HIS, A 57 HIS" in out, out
  assert "C-terminus: COO-" in out and "A 245 ASN" in out, out
  assert "Not read" not in out
  # the states not usable for QM come first, then the other flagged ones
  bad, flagged, usual = (out.index(x) for x in (
    "Not usable for QM", "Flagged", "Usual"))
  assert bad < out.index("Break, C side: no OXT") < flagged
  assert bad < out.index("N-terminus: one H (peptide H)") < flagged
  assert flagged < out.index("His+ (HD1, HE2)") < usual
  # the residues line up after the longest state
  from collections import OrderedDict
  from libtbx import group_args
  from mmtbx.hydrogens.protonation_states import state
  log = StringIO()
  next_gen_residue_typing.print_protonation_states(group_args(
    has_h=True, not_read=OrderedDict(), states=OrderedDict([
      ("A 1 GLY", [state("Break, C side: OXT and HC (an error)", True,
                         False, ("C", "O", "OXT"))]),
      ("A 2 ALA", [state("N-terminus: NH3+", False, True, ("N",))])])), log)
  lines = [l for l in log.getvalue().splitlines() if "~>" in l]
  assert len(lines) == 2 and len(set(l.index("~>") for l in lines)) == 1, (
    log.getvalue())
  # without His ring H, placed_h_only=True leaves His out, and says so
  with open(file_name, "w") as f:
    f.write("\n".join(l for l in fragment_str.splitlines()
                      if not (l[17:20] == "HIS" and l[12:16].strip() in
                              ("HD1", "HE2"))))
  log = StringIO()
  results = run_program(
    program_class=next_gen_residue_typing.Program, logger=log,
    args=[file_name, "display_rmsz_outliers=False", "legend=False",
          "placed_h_only=True"])
  out = log.getvalue()
  assert results["protonation_states"].not_read == {"HIS": 2}
  assert "Not read" in out and "HIS (2)" in out, out
  assert "His, no HD1 or HE2" not in out, out
  os.remove(file_name)


def exercise_atoms():
  # the heavy atoms a state is about: where its H are, or should be
  side = protonation_states.side_chain_state
  assert side("HIS", {"HD1"}).atoms == ("ND1",)
  assert side("HIS", {"HE2"}).atoms == ("NE2",)
  assert side("HIS", {"HD1", "HE2"}).atoms == ("ND1", "NE2")
  assert side("HIS", set()).atoms == ("ND1", "NE2")
  assert side("ASP", {"HD2"}).atoms == ("OD2",)
  assert side("ASP", {"HD1", "HD2"}).atoms == ("OD1", "OD2")
  assert side("GLU", {"HE1"}).atoms == ("OE1",)
  assert side("GLU", {"HE2"}).atoms == ("OE2",)      # not His's NE2
  assert side("ASP", {"HD1"}).atoms == ("OD1",)      # not His's ND1
  assert side("LYS", {"HZ1"}).atoms == ("NZ",)
  assert side("LYS", {"HZ1", "HZ2"}).atoms == ("NZ",)
  assert side("ARG", {"HE", "HH12", "HH21", "HH22"}).atoms == ("NH1",)
  assert side("ARG", {"HH11", "HH12"}).atoms == ("NE", "NH2")
  assert side("TYR", set()).atoms == ("OH",)
  assert side("CYS", set()).atoms == ("SG",)
  assert side("CYS", {"HG"}, bonded=True).atoms == ("SG",)
  assert side("CYS", set(), metal=True).atoms == ("SG",)
  n_end = protonation_states.n_end_state
  assert n_end("ALA", {"H"}).atoms == ("N",)
  assert n_end("PRO", {"H2", "H3"}, at_break=True).atoms == ("N",)
  c_end = protonation_states.c_end_state
  assert c_end({"C", "O"}, set()).atoms == ("C", "O")
  assert c_end({"C", "O", "OXT"}, {"HXT"}).atoms == ("C", "O", "OXT")
  assert c_end({"C", "O"}, {"HC"}, at_break=True).atoms == ("C", "O")


def run():
  exercise_side_chains()
  exercise_chain_ends()
  exercise_atoms()
  exercise_assign_states()
  exercise_from_hierarchy()
  exercise_the_run_down()
  print("OK")


if __name__ == "__main__":
  run()
