"""
Tests for mmtbx.hydrogens.protonation_states: protonation states read from
the hydrogens a model has (side chains, chain ends, both sides of a chain
break), and the_run_down's section that prints them.
"""
import os
from io import StringIO

import iotbx.pdb
from libtbx.test_utils import approx_equal
from mmtbx.hydrogens import protonation_states
from mmtbx.hydrogens.protonation_states import (
  assign_states, from_model, residue_info)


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
  # its N bonded to a ligand or another residue: one H (a Schiff base, an
  # amide) or two complete it, none if it is an imine
  assert side_chain_state("LYS", {"HZ1"}, bonded=["NZ"]) is None
  assert side_chain_state("LYS", {"HZ1", "HZ2"}, bonded=["NZ"]) is None
  assert side_chain_state("LYS", set(), bonded=["NZ"]) == (
    "Lys bonded, no H on NZ", True, True)
  assert side_chain_state("LYS", {"HZ1", "HZ2", "HZ3"}, bonded=["NZ"]) == (
    "Lys NH3+ with its N bonded", True, False)
  arg = {"HE", "HH11", "HH12", "HH21", "HH22"}
  assert side_chain_state("ARG", arg) is None
  assert side_chain_state("ARG", arg - {"HH12"}) == (
    "Arg neutral (no HH12)", True, True)
  assert side_chain_state("ARG", {"HE"}) == (
    "Arg, no HH11, HH12, HH21, HH22", True, False)
  assert side_chain_state("TYR", {"HH"}) is None
  assert side_chain_state("TYR", {"HD1"}) == ("Tyr phenolate (no HH)", True,
                                               True)
  # a ring N, or the O, bonded to a ligand: complete without its H
  assert side_chain_state("HIS", set(), bonded=["NE2"]) == (
    "His bonded, no ring H", False, True)
  assert side_chain_state("HIS", {"HD1"}, bonded=["NE2"]) == (
    "His+ bonded (HD1)", True, True)
  for on, n in (("HE2", "NE2"), ("HD1", "ND1")):      # the H on the same N
    for h in ({on}, {"HD1", "HE2"}):
      assert side_chain_state("HIS", h, bonded=[n]) == (
        "His %s with its N bonded" % on, True, False)
  assert side_chain_state("TYR", set(), bonded=["OH"]) is None
  assert side_chain_state("TYR", {"HH"}, bonded=["OH"]) == (
    "Tyr HH with its O bonded", True, False)
  # a ring N at a metal has no H: the other N's is usual
  assert side_chain_state("HIS", {"HD1"}, metal=["NE2"]) == (
    "His HD1", False, True)
  assert side_chain_state("HIS", set(), metal=["NE2"]) == (
    "His, no HD1 or HE2", True, False)
  for on, n in (("HE2", "NE2"), ("HD1", "ND1")):
    for h in ({on}, {"HD1", "HE2"}):
      assert side_chain_state("HIS", h, metal=[n]) == (
        "His %s with its N at a metal" % on, True, False)
  # both ring N at metals (an imidazolate)
  assert side_chain_state("HIS", set(), metal=["ND1", "NE2"]) == (
    "His between two metals, no ring H", False, True)
  assert side_chain_state("SER", set()) is None
  # a Cys by what its sulphur does
  assert side_chain_state("CYS", {"HG"}) is None
  assert side_chain_state("CYS", set()) == ("Cys thiolate (no HG)", True, True)
  assert side_chain_state("CYS", set(), bonded=["SG"]) is None
  assert side_chain_state("CYS", {"HG"}, bonded=["SG"]) == (
    "Cys SH with its S bonded", True, False)     # an S with three bonds
  assert side_chain_state("CYS", set(), metal=["SG"]) == (
    "Cys thiolate at a metal", False, True)
  assert side_chain_state("CYS", {"HG"}, metal=["SG"]) == (
    "Cys SH at a metal", True, True)
  # a side chain cut short before the atom that carries the H says nothing
  short = {"N", "CA", "C", "O", "CB", "CG"}
  assert side_chain_state("LYS", set(), heavy=short) is None
  assert side_chain_state("HIS", set(), heavy=short) is None
  assert side_chain_state("CYS", set(), heavy={"N", "CA", "C", "CB"}) is None
  assert side_chain_state("LYS", set(), heavy=short | {"CD", "CE", "NZ"}) \
    == ("Lys, no H on NZ", True, False)


def exercise_chain_ends():
  assert n_end_state({"H1", "H2", "H3"}) == ("N-terminus: NH3+", False,
                                                    True)
  assert n_end_state({"H1", "H2"}) == (
    "N-terminus: NH2 (neutral)", True, True)
  # H for H1, as phenix adds H2 and H3 to a chain start's H
  assert n_end_state({"H", "H2", "H3"}) == ("N-terminus: NH3+", False,
                                                   True)
  assert n_end_state({"H1"}) == (
    "N-terminus: one of H1, H2, H3", True, False)
  assert n_end_state({"H"}) == ("N-terminus: one H (peptide H)", True,
                                       False)
  assert n_end_state(set()) == ("N-terminus: no H", True, False)
  assert n_end_state({"H2", "H3"}, n_heavy=2) == (
    "N-terminus: NH2+", False, True)
  assert n_end_state({"H2"}, n_heavy=2) == (
    "N-terminus: NH (neutral)", True, True)
  assert c_end_state({"C", "O", "OXT"}, set()) == ("C-terminus: COO-", False,
                                                   True)
  assert c_end_state({"C", "O", "OXT"}, {"HXT"}) == (
    "C-terminus: COOH (neutral)", True, True)
  assert c_end_state({"C", "O"}, set()) == ("C-terminus: no OXT", True, False)
  assert c_end_state({"C"}, set()) == ("C-terminus: no OXT", True, False)
  # OXT or HC alone, without the O, does not complete it
  assert c_end_state({"C", "OXT"}, set()) == ("C-terminus: no O", True, False)
  assert c_end_state({"C"}, {"HC"}) == ("C-terminus: no O", True, False)
  assert c_end_state({"C", "OXT"}, set(), at_break=True) == (
    "Break, C side: no O", True, False)
  # Phenix's small neutral cap: HC on the C in place of OXT
  assert c_end_state({"C", "O"}, {"HC"}) == ("C-terminus: COH (HC)", False,
                                             True)
  assert c_end_state({"C", "O", "OXT"}, {"HC"}) == (
    "C-terminus: OXT and HC (an error)", True, False)
  assert c_end_state({"C", "O"}, {"HC"}, at_break=True) == (
    "Break, C side: COH (HC)", True, True)
  # a Pro start's one H, whatever its name
  assert n_end_state({"H"}, n_heavy=2) == (
    "N-terminus: NH (neutral)", True, True)
  # H beside H1: both count
  assert n_end_state({"H", "H1", "H2"}) == ("N-terminus: NH3+", False, True)
  # a methylated N: two heavy atoms more than a primary one, then three
  assert n_end_state({"H"}, n_heavy=3) == ("N-terminus: NH+", False, True)
  assert n_end_state(set(), n_heavy=3) == ("N-terminus: N (neutral)", True,
                                           True)
  assert n_end_state(set(), n_heavy=4) == ("N-terminus: N+", False, True)
  # a Pro N cannot carry three H
  for h in ({"H1", "H2", "H3"}, {"H", "H2", "H3"}):
    assert n_end_state(h, n_heavy=2) == (
      "N-terminus: 3 H on N (too many, an error)", True, False)
  # each state names its fields
  st = protonation_states.c_end_state({"C", "O", "OXT"}, set())
  assert (st.text, st.unusual, st.qm_ok) == ("C-terminus: COO-", False, True)
  # either side of a break is flagged whatever it holds
  assert n_end_state({"H"}, at_break=True) == (
    "Break, N side: one H (peptide H)", True, False)
  assert n_end_state({"H1", "H2", "H3"}, at_break=True) == (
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
  # a residue that is no amino acid (an NH2 cap, a ligand) ends no chain
  s = assign_states([start[2:] + [
    r("B NH2 10", "NH2", {"N"}, {"HN1", "HN2"}, False, False)]])
  assert three_each(s.states) == {
    "B ALA 9": [("N-terminus: one H (peptide H)", True, False),
                ("C-terminus: COO-", False, True)]}
  # a Cys at a metal is usual: left out, but not counted as not read
  cys = [r("D CYS %d" % i, "CYS", AA | {"SG"}, {"H"}, True, True)
         for i in (1, 2)]
  s = assign_states([cys], metal={"D CYS 1": ["SG"]}, placed_h_only=True)
  assert s.states == {} and s.not_read == {"CYS": 1}
  # one His with a ring H is enough for all of them to be read
  his = [r("E HIS %d" % i, "HIS", AA | {"ND1", "NE2"}, h, True, True)
         for i, h in ((1, {"HE2"}), (2, {"H"}))]
  s = assign_states([his], placed_h_only=True)
  assert three_each(s.states) == {
    "E HIS 1": [("His HE2", False, True)],
    "E HIS 2": [("His, no HD1 or HE2", True, False)]} and not s.not_read
  # no hydrogens on the amino acids: nothing to read
  bare = [r("C ALA 1", "ALA", AA, set(), False, False)]
  s = assign_states([bare])
  assert not s.has_h and s.states == {} and s.not_read == {}


def add_residue(h, lines):
  """Add the residue in ``lines`` (PDB records) to the first model of
  ``h`` as a chain of its own (a TER before it)."""
  extra = iotbx.pdb.input(source_info=None, lines=lines).construct_hierarchy()
  h.only_model().append_chain(extra.only_model().only_chain().detached_copy())


def atom_line(record, name, resname, chain_id, resseq, xyz, element):
  return "%-6s%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00 10.00" \
    "          %2s" % (record, 1, name, resname, chain_id, resseq,
                       xyz[0], xyz[1], xyz[2], element)


def fragment(without_58=False):
  """The hierarchy of fragment_str; without Cys 58, Cys 42 (no HG) is in
  no disulphide."""
  h = iotbx.pdb.input(source_info=None, lines=fragment_str
                      ).construct_hierarchy()
  if without_58:
    chain = h.only_model().only_chain()
    for rg in chain.residue_groups():
      if rg.resseq_as_int() == 58:
        chain.remove_residue_group(rg)
  return h


def atoms_of(hierarchy, resseq):
  """{name: atom} of the residues numbered ``resseq``."""
  return dict((a.name.strip(), a) for a in hierarchy.atoms()
              if a.parent().parent().resseq_as_int() == resseq)


def processed(hierarchy, crystal_symmetry=None, stop_for_unknowns=True):
  """A model of a copy of ``hierarchy``, with its restraints; the
  symmetry is the fragment's unless given."""
  import mmtbx.model
  from libtbx.utils import null_out
  h = hierarchy.deep_copy()
  h.reset_atom_i_seqs()
  model = mmtbx.model.manager(
    model_input=None, pdb_hierarchy=h, log=null_out(),
    stop_for_unknowns=stop_for_unknowns,
    crystal_symmetry=crystal_symmetry or iotbx.pdb.input(
      source_info=None, lines=fragment_str).crystal_symmetry())
  model.process(make_restraints=True)
  return model


def states_of(hierarchy, crystal_symmetry=None):
  return three_each(from_model(processed(hierarchy, crystal_symmetry)).states)


def exercise_from_model():
  h = fragment()
  s = from_model(processed(h))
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
  model = processed(h)
  s = from_model(model)
  states = three_each(s.states)
  assert states["A 40 HIS"][1] == ("His, no HD1 or HE2", True, False)
  assert states["A 59 TYR"] == [("Tyr phenolate (no HH)", True, True),
                                  ("Break, C side: no OXT", True, False)]
  s = from_model(model, placed_h_only=True)
  states = three_each(s.states)
  assert states["A 40 HIS"] == [
    ("Break, N side: one H (peptide H)", True, False)]
  assert states["A 59 TYR"] == [("Break, C side: no OXT", True, False)]
  assert s.not_read == {"HIS": 2, "TYR": 1}
  # Cys 58 taken out: Cys 42 is free, and without HG a thiolate; a zinc
  # at its sulphur makes that its usual state
  h = fragment(without_58=True)
  assert states_of(h)["A 42 CYS"] == [("Cys thiolate (no HG)", True, True),
                                      ("Break, C side: no OXT", True, False)]
  atom = dict((a.name.strip(), a) for a in h.atoms()
              if a.parent().resname == "CYS")
  sg = atom["SG"].xyz
  # a sodium at its backbone O is not at its sulphur
  o = atom["O"].xyz
  add_residue(h, [atom_line("HETATM", "NA", " NA", "B", 1,
                            (o[0] + 2.4, o[1], o[2]), "NA")])
  assert states_of(h)["A 42 CYS"][0] == ("Cys thiolate (no HG)", True, True)
  add_residue(h, [atom_line("HETATM", "ZN", " ZN", "C", 1,
                            (sg[0] + 2.3, sg[1], sg[2]), "ZN")])
  assert approx_equal(atom["SG"].distance(list(h.atoms())[-1]), 2.3,
                      eps=0.01)
  assert states_of(h)["A 42 CYS"] == [("Cys thiolate at a metal", False, True),
                                      ("Break, C side: no OXT", True, False)]
  # so does a copper, which the restraints leave unbonded by default
  h = fragment(without_58=True)
  add_residue(h, [atom_line("HETATM", "CU", " CU", "B", 1,
                            (sg[0] + 2.2, sg[1], sg[2]), "CU")])
  assert states_of(h)["A 42 CYS"][0] == ("Cys thiolate at a metal", False,
                                         True)
  # a metal inside a ligand (a haem's Fe) is a metal too
  h = fragment(without_58=True)
  add_residue(h, [
    atom_line("HETATM", "FE", "HEM", "B", 1, (sg[0] + 2.3, sg[1], sg[2]),
              "FE"),
    atom_line("HETATM", "NA", "HEM", "B", 1, (sg[0] + 4.3, sg[1], sg[2]),
              "N")])
  assert states_of(h)["A 42 CYS"][0] == ("Cys thiolate at a metal", False,
                                         True)
  # a residue is bonded across chains too: an NH2 cap written after a TER
  # takes Tyr 59's C end; a free Gly given as HETATM after Asn 245 (no
  # TER) is a ligand, so Asn 245 still ends the chain
  h = fragment()
  atom = dict((a.name.strip(), a) for a in h.atoms()
              if a.parent().resname == "TYR")
  c, o = atom["C"].xyz, atom["O"].xyz
  n = [c[i] + 1.33 * (c[i] - o[i]) / atom["C"].distance(atom["O"])
       for i in range(3)]
  add_residue(h, [atom_line("HETATM", "N", "NH2", "A", 60, n, "N")])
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


C_SIDE = ("Break, C side: no OXT", True, False)
THIOLATE = ("Cys thiolate (no HG)", True, True)


def exercise_a_chain_end_without_o():
  # Asn 245 with OXT but no O: not a complete COO-
  h = fragment()
  o = atoms_of(h, 245)["O"]
  o.parent().remove_atom(o)
  s = states_of(h)["A 245 ASN"]
  assert s[-1] == ("C-terminus: no O", True, False), s


def exercise_a_c_terminal_oxygen_of_another_name():
  # 4N7 names the second oxygen on its C O2: complete with it, not without
  atoms = [("N", (-1.528, -1.092, -0.571), "N"),
           ("CA", (-2.927, -1.450, -0.321), "C"),
           ("C", (-3.307, -1.524, 1.172), "C"),
           ("OXT", (-4.530, -1.657, 1.375), "O"),
           ("O2", (-2.396, -1.491, 2.013), "O")]
  for n_atoms, expected in [(5, ("C-terminus: COO-", False, True)),
                            (4, ("C-terminus: no O", True, False))]:
    h = fragment()
    add_residue(h, [atom_line("ATOM", " " + name, "4N7", "B", 1, xyz, element)
                    for name, xyz, element in atoms[:n_atoms]])
    s = states_of(h)["B 1 4N7"]
    assert s[-1] == expected, (n_atoms, s)


def exercise_a_long_disulphide():
  # S-S at 2.70 A: a disulphide for the restraints (cutoff 3 A)
  h = fragment()
  a, b = atoms_of(h, 42)["SG"], atoms_of(h, 58)["SG"]
  d = a.distance(b)
  b.set_xyz(tuple(p + (q - p) * 2.70 / d for p, q in zip(a.xyz, b.xyz)))
  s = states_of(h)
  assert s["A 42 CYS"] == [C_SIDE] and "A 58 CYS" not in s, s


def exercise_sulphurs_in_two_conformers():
  # each S in another conformer: no disulphide, however close
  h = fragment()
  for resseq, altloc in ((42, "A"), (58, "B")):
    atoms_of(h, resseq)["SG"].parent().altloc = altloc
  s = states_of(h)
  assert s["A 42 CYS"] == [THIOLATE, C_SIDE], s
  assert s["A 58 CYS"] == [THIOLATE], s


def exercise_a_disulphide_across_symmetry():
  # Cys 42's S 1.03 A from a twofold axis: bonded to its own mate
  from cctbx import crystal
  h = fragment(without_58=True)
  cb, sg = [atoms_of(h, 42)[name].xyz for name in ("CB", "SG")]
  x, z = sg[0] - cb[0], sg[2] - cb[2]
  r = 1.03 / (x * x + z * z)**0.5
  atoms = h.atoms()
  atoms.set_xyz(atoms.extract_xyz() - (sg[0] + r * x, 0, sg[2] + r * z))
  s = states_of(h, crystal.symmetry((60, 60, 60, 90, 90, 90), "P 1 2 1"))
  assert s["A 42 CYS"] == [C_SIDE], s


def exercise_a_zinc_across_symmetry():
  # bonded in the restraints to a zinc one cell away: too far to be found
  # by distance in the model
  from cctbx import crystal
  h = fragment(without_58=True)
  x, y, z = atoms_of(h, 42)["SG"].xyz
  add_residue(h, [
    atom_line("HETATM", "ZN", "ZN", "Z", 1, (x + 60 + 2.3, y, z), "ZN")])
  s = states_of(h, crystal.symmetry((60, 60, 60, 90, 90, 90), "P 1"))
  assert s["A 42 CYS"] == [("Cys thiolate at a metal", False, True), C_SIDE], s


def lys_with_ligand(resname, atoms, hydrogens, without=()):
  """The states of 1aL1's Lys 4 with ``hydrogens`` on its N and, in line
  with CE-NZ, a ligand's ``atoms``: (name, element, distance from NZ);
  ``without`` names atoms taken off the Lys."""
  from mmtbx.regression import model_1aL1
  inp = iotbx.pdb.input(source_info=None, lines=model_1aL1)
  h = inp.construct_hierarchy()
  lys = atoms_of(h, 4)
  ce, nz = lys["CE"].xyz, lys["NZ"].xyz
  d = lys["CE"].distance(lys["NZ"])
  if atoms:
    add_residue(h, [
      atom_line("HETATM", name, resname, "Z", 1,
                tuple(q + r * (q - p) / d for p, q in zip(ce, nz)), e)
      for name, e, r in atoms])
  for name, on in [("H", "N")] + [(n, "NZ") for n in hydrogens]:
    atom = iotbx.pdb.hierarchy.atom()
    atom.name, atom.element = " %-3s" % name, " H"
    atom.xyz = tuple(x + 0.5 for x in lys[on].xyz)
    lys[on].parent().append_atom(atom)
  for name in without:
    lys[name].parent().remove_atom(lys[name])
  return states_of(h, inp.crystal_symmetry()).get("A 4 LYS")


def exercise_a_lys_bonded_to_a_ligand():
  # bonded to a retinal (a Schiff base), one H completes its N
  retinal = [("C15", "C", 1.30), ("C14", "C", 2.75)]
  assert lys_with_ligand("RET", retinal, ["HZ1"]) is None
  assert lys_with_ligand("RET", retinal, []) == [
    ("Lys bonded, no H on NZ", True, True)]
  # a salt bridge to an ADP's O, 2.14 A long as in 4k42 (Lys C 18), which
  # the restraints bond (cutoff 2.2 A): NH3+ is usual there, one H is not
  adp = [("O2B", "O", 2.14), ("PB", "P", 3.64)]
  assert lys_with_ligand("ADP", adp, ["HZ1", "HZ2", "HZ3"]) is None
  assert lys_with_ligand("ADP", adp, ["HZ1"]) == [
    ("Lys, one H on NZ", True, False)]


def exercise_truncated_side_chains():
  # a Cys without its S, a Lys without its N: nothing to read there
  h = fragment()
  sg = atoms_of(h, 42)["SG"]
  sg.parent().remove_atom(sg)
  s = states_of(h)
  assert s["A 42 CYS"] == [C_SIDE] and s["A 58 CYS"] == [THIOLATE], s
  assert lys_with_ligand("SO4", [], [], without=("NZ",)) is None


def exercise_metals():
  # any metal of cctbx's list (a gadolinium), near the S only
  for element, distance, state in (
      ("GD", 2.7, ("Cys thiolate at a metal", False, True)),
      ("CU", 3.2, THIOLATE)):
    h = fragment(without_58=True)
    x, y, z = atoms_of(h, 42)["SG"].xyz
    add_residue(h, [atom_line("HETATM", element, element, "Z", 1,
                              (x + distance, y, z), element)])
    assert states_of(h)["A 42 CYS"] == [state, C_SIDE], (element, distance)
  # nor one in another conformer than the S
  h = fragment(without_58=True)
  x, y, z = atoms_of(h, 42)["SG"].xyz
  atoms_of(h, 42)["SG"].parent().altloc = "A"
  add_residue(h, [atom_line("HETATM", "CU", "CU", "Z", 1, (x + 2.2, y, z),
                            "CU")])
  atoms_of(h, 1)["CU"].parent().altloc = "B"
  assert states_of(h)["A 42 CYS"] == [THIOLATE, C_SIDE]


def exercise_first_conformer():
  # His 40 has HD1 in A, HE2 in B: not a His+
  h = fragment()
  ag = atoms_of(h, 40)["HD1"].parent()
  other = ag.detached_copy()
  ag.altloc, other.altloc = "A", "B"
  ag.parent().append_atom_group(other)
  for group, name in ((ag, "HE2"), (other, "HD1")):
    group.remove_atom(group.get_atom(name))
  assert states_of(h)["A 40 HIS"][1] == ("His HD1", False, True)


def exercise_first_model():
  # a second model with another His 57 and a copper at Cys 42 (whose
  # disulphide is gone there) changes nothing
  h = fragment(without_58=True)
  expected = states_of(h)
  second = h.only_model().detached_copy()
  second.id = "2"
  he2 = [a for a in second.atoms() if a.name.strip() == "HE2"
         and a.parent().parent().resseq_as_int() == 57][0]
  he2.parent().remove_atom(he2)
  x, y, z = atoms_of(h, 42)["SG"].xyz
  copper = iotbx.pdb.input(source_info=None, lines=[
    atom_line("HETATM", "CU", "CU", "Z", 1, (x + 2.2, y, z), "CU")
    ]).construct_hierarchy()
  second.append_chain(copper.only_model().only_chain().detached_copy())
  h.append_model(second)
  assert h.models_size() == 2
  assert states_of(h) == expected


def exercise_names_and_elements():
  expected = states_of(fragment())
  # deuterium, by the neutron names (DE2)
  h = fragment()
  for atom in h.atoms():
    if atom.element.strip() == "H":
      atom.element, atom.name = " D", atom.name.replace("H", "D", 1)
  assert states_of(h) == expected
  # the old PDB names (1HZ for HZ1, 1H for H1), and X-PLOR's
  assert lys_with_ligand("SO4", [], ["1HZ", "2HZ", "3HZ"]) is None
  for names in (["1H", "2H", "3H"], ["HT1", "HT2", "HT3"]):
    assert chain_start("ALA", [], names) == [
      ("N-terminus: NH3+", False, True)], names
  h = fragment()
  xplor = {"H": " HN ", "OXT": " OT2"}
  for atom in h.atoms():
    atom.name = xplor.get(atom.name.strip(), atom.name)
  atoms_of(h, 245)["O"].name = " OT1"
  assert states_of(h) == expected
  # but HC is Phenix's small cap of a C, not X-PLOR's HXT
  h = fragment()
  atoms_of(h, 245)["OXT"].name = " HC "
  atoms_of(h, 245)["HC"].element = " H"
  assert states_of(h)["A 245 ASN"][1] == ("C-terminus: COH (HC)", False, True)
  # no element column: from the names
  h = fragment()
  for atom in h.atoms():
    atom.element = "  "
  assert states_of(h) == expected
  # a blank chain id leaves no blanks before the number
  h = fragment()
  h.only_model().only_chain().id = " "
  assert states_of(h) == dict((k[2:], v) for k, v in expected.items())


def exercise_a_salt_bridge_at_a_chain_start():
  # an ADP's O 2.1 A from the first N, which the restraints bond, is no
  # peptide link: Ile 16 still starts the chain
  h = fragment()
  atom = atoms_of(h, 16)
  n, ca = atom["N"].xyz, atom["CA"].xyz
  d = atom["N"].distance(atom["CA"])
  add_residue(h, [
    atom_line("HETATM", name, "ADP", "Z", 1,
              tuple(q + r * (q - p) / d for p, q in zip(ca, n)), e)
    for name, e, r in (("O2B", "O", 2.1), ("PB", "P", 3.6))])
  model = processed(h)
  atoms = model.get_hierarchy().atoms()
  assert ["O2B"] == [
    atoms[j].name.strip() for j in protonation_states._bonds(model)[1][
      atoms_of(model.get_hierarchy(), 16)["N"].i_seq]
    if atoms[j].parent().resname == "ADP"]
  assert three_each(from_model(model).states)["A 16 ILE"] == [
    ("N-terminus: one H (peptide H)", True, False)]


def with_start(resname, atoms, hydrogens):
  """The fragment with Ile 16 made a ``resname``: its N, CA, C, O and CB
  kept, ``atoms`` (name, element, place from N) added and the ``hydrogens``
  named put on N."""
  h = fragment()
  old = atoms_of(h, 16)
  ag = old["N"].parent()
  for name, atom in old.items():
    if name not in AA:
      ag.remove_atom(atom)
  ag.resname = resname
  on_n = [(name, "H", (0.5 * i, -0.6, 0.3 - 0.3 * i))
          for i, name in enumerate(hydrogens)]
  for name, element, place in atoms + on_n:
    atom = iotbx.pdb.hierarchy.atom()
    atom.name, atom.element = " %-3s" % name, "%2s" % element
    atom.xyz = tuple(p + q for p, q in zip(old["N"].xyz, place))
    ag.append_atom(atom)
  return h


def chain_start(resname, atoms, hydrogens):
  """The state of that fragment's start."""
  return states_of(with_start(resname, atoms, hydrogens)).get(
    "A 16 " + resname)


def beyond(h, resseq, name, before, r):
  """The place ``r`` from a residue's atom, in line with the one before
  it."""
  atom = atoms_of(h, resseq)
  p, q = atom[before].xyz, atom[name].xyz
  d = atom[before].distance(atom[name])
  return tuple(b + r * (b - a) / d for a, b in zip(p, q))


PRO_RING = [("CG", "C", (-1.6, 1.9, -0.4)), ("CD", "C", (-1.3, 0.5, 0.2))]
PCA = PRO_RING + [("OE", "O", (-2.2, -0.3, 0.4))]


def exercise_what_the_first_n_is_bonded_to():
  # in a ring: NH2+ is usual for a hydroxyproline as for a proline (its H
  # named as by the library's NH2: GeoStd's HYP has no H on N to add to)
  od1 = ("OD1", "O", (-2.6, 2.6, 0.4))
  for resname, more in (("PRO", []), ("HYP", [od1])):
    assert chain_start(resname, PRO_RING + more, ["HN1", "HN2"]) == [
      ("N-terminus: NH2+", False, True)], resname
  # an amide in its own residue (a pyroglutamate, a formyl-methionine): its
  # one H completes it, as under a cap
  assert chain_start("PCA", PCA, ["H"]) is None
  assert chain_start("FME", [
    ("CG", "C", (-1.6, 2.9, -0.4)), ("SD", "S", (-2.6, 3.9, -1.4)),
    ("CE", "C", (-3.6, 4.9, -0.4)), ("CN", "C", (-0.9, -0.7, 0.8)),
    ("O1", "O", (-2.0, -0.4, 1.1))], ["H"]) is None
  # a CA in two conformers is one heavy atom on N, not two
  h = fragment()
  ag = atoms_of(h, 16)["N"].parent()
  other = ag.detached_copy()
  for atom in other.atoms():
    if atom.name.strip() in ("N", "H"):
      other.remove_atom(atom)
    else:
      ag.remove_atom(ag.get_atom(atom.name.strip()))
  both = other.detached_copy()
  other.altloc, both.altloc = "A", "B"
  ag.parent().append_atom_group(other)
  ag.parent().append_atom_group(both)
  assert states_of(h)["A 16 ILE"] == [
    ("N-terminus: one H (peptide H)", True, False)]
  # a residue without restraints, and so without bonds: as a primary N
  h = fragment()
  ile = atoms_of(h, 16)
  ile["N"].parent().resname = "UQQ"
  ile["HA"].name, ile["HB"].name = " H2 ", " H3 "
  assert three_each(from_model(processed(
    h, stop_for_unknowns=False)).states)["A 16 UQQ"][0] == (
      "N-terminus: NH3+", False, True)
  # one written as HETATM is no lone ligand as long as it is linked
  h = fragment()
  for atom in atoms_of(h, 16).values():
    atom.hetero = True
  assert states_of(h)["A 16 ILE"] == [
    ("N-terminus: one H (peptide H)", True, False)]


def exercise_his_and_tyr_bonded():
  def without(h, resseq, *names):
    atom = atoms_of(h, resseq)
    for name in names:
      atom[name].parent().remove_atom(atom[name])
  # to a flavin's C8M; an H left on the same N is one too many
  for resseq, name, before, r, hydrogens, key, expected in (
      (57, "NE2", "CG", 1.47, ("HD1", "HE2"), "A 57 HIS",
       ("His bonded, no ring H", False, True)),
      (57, "NE2", "CG", 1.47, ("HE2",), "A 57 HIS",
       ("His+ bonded (HD1)", True, True)),
      (57, "NE2", "CG", 1.47, ("HD1",), "A 57 HIS",
       ("His HE2 with its N bonded", True, False)),
      (57, "ND1", "CD2", 1.47, ("HE2",), "A 57 HIS",
       ("His HD1 with its N bonded", True, False)),
      (59, "OH", "CZ", 1.40, ("HH",), "A 59 TYR", None)):
    h = fragment()
    without(h, resseq, *hydrogens)
    add_residue(h, [
      atom_line("HETATM", n, "FAD", "Z", 1, beyond(h, resseq, name, before, d),
                "C") for n, d in (("C8M", r), ("C8", r + 1.5))])
    texts = [x for x in states_of(h)[key] if not x[0].startswith("Break")]
    assert texts == ([] if expected is None else [expected]), texts
  # at a zinc: the H of the other N is usual, one on the same N an error
  for name, before, gone, expected in (
      ("NE2", "CG", ["HE2"], ("His HD1", False, True)),
      ("NE2", "CG", ["HD1"], ("His HE2 with its N at a metal", True, False)),
      ("ND1", "CD2", [], ("His HD1 with its N at a metal", True, False))):
    h = fragment()
    without(h, 57, *gone)
    add_residue(h, [atom_line("HETATM", "ZN", "ZN", "Z", 1,
                              beyond(h, 57, name, before, 2.0), "ZN")])
    assert states_of(h)["A 57 HIS"][1] == expected, states_of(h)["A 57 HIS"]
  # a metal counts in the conformer of the N and of its H, or in all (the
  # restraints bond a zinc, not a copper or a cadmium)
  at_it = ("His HE2 with its N at a metal", True, False)
  for his, he2, metals, expected in (
      ("A", "A", [("ZN", "A")], at_it),
      ("A", "A", [("ZN", "B")], ("His HE2", False, True)),
      ("A", "A", [("CU", "")], at_it),
      ("A", "A", [("CU", "B"), ("CD", "A")], at_it),
      ("", "", [("CU", "B")], at_it),
      ("", "A", [("CU", "B")], ("His HE2", False, True)),
      ("", "A", [("ZN", "B")], ("His HE2", False, True)),
      ("", "A", [("ZN", "A")], at_it)):
    h = fragment()
    without(h, 57, "HD1")
    atom = atoms_of(h, 57)
    ag = atom["NE2"].parent()
    ag.altloc = his
    if he2 != his:
      other = ag.detached_copy()
      for a in list(other.atoms()):
        if a.name.strip() != "HE2":
          other.remove_atom(a)
      other.altloc = he2
      ag.remove_atom(atom["HE2"])
      ag.parent().append_atom_group(other)
    place = beyond(h, 57, "NE2", "CG", 2.0)
    for i, (element, altloc) in enumerate(metals):
      add_residue(h, [atom_line("HETATM", element, element, "Z", i + 1,
                                place, element)])
      atoms_of(h, i + 1)[element].parent().altloc = altloc
    s = states_of(h)["A 57 HIS"]
    assert s[1] == expected, (his, he2, metals, s)
  # without ring H at a zinc alone, then between it and a copper
  h = fragment()
  without(h, 57, "HD1", "HE2")
  add_residue(h, [atom_line("HETATM", "ZN", "ZN", "Z", 1,
                            beyond(h, 57, "NE2", "CG", 2.0), "ZN")])
  assert states_of(h)["A 57 HIS"][1] == ("His, no HD1 or HE2", True, False)
  add_residue(h, [atom_line("HETATM", "CU", "CU", "Y", 1,
                            beyond(h, 57, "ND1", "CD2", 2.0), "CU")])
  assert states_of(h)["A 57 HIS"][1] == (
    "His between two metals, no ring H", False, True)


def exercise_keys_and_chains():
  # an insertion code is in the key; a chain id met again (here His 57 on,
  # after a TER) is the same chain
  h = fragment()
  expected = states_of(h)
  first = h.only_model().only_chain()
  second = iotbx.pdb.hierarchy.chain(id="A")
  for rg in first.residue_groups():
    if rg.resseq_as_int() >= 57:
      first.remove_residue_group(rg)
      second.append_residue_group(rg)
  h.only_model().append_chain(second)
  assert states_of(h) == expected
  atoms_of(h, 245)["N"].parent().parent().icode = "B"
  assert states_of(h)["A 245B ASN"] == expected["A 245 ASN"]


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
  # every residue not usable for QM is named; of the others, three
  keys = ["A %d HIS" % i for i in range(1, 6)]
  for qm_ok, named in ((False, 5), (True, 3)):
    log = StringIO()
    next_gen_residue_typing.print_protonation_states(group_args(
      has_h=True, not_read=OrderedDict(), states=OrderedDict(
        (key, [state("a state", True, qm_ok, ("N",))]) for key in keys)), log)
    out = log.getvalue()
    assert [key in out for key in keys] == [i < named for i in range(5)], out
  for has_h, text in ((False, "No amino acid has hydrogens"),
                      (True, "Nothing to report")):
    log = StringIO()
    next_gen_residue_typing.print_protonation_states(group_args(
      has_h=has_h, not_read=OrderedDict(), states=OrderedDict()), log)
    assert text in log.getvalue(), log.getvalue()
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
  assert side("HIS", {"HD1", "HE2"}, metal=["NE2"]).atoms == ("NE2",)
  assert side("TYR", set()).atoms == ("OH",)
  assert side("CYS", set()).atoms == ("SG",)
  assert side("CYS", {"HG"}, bonded=["SG"]).atoms == ("SG",)
  assert side("CYS", set(), metal=["SG"]).atoms == ("SG",)
  n_end = protonation_states.n_end_state
  assert n_end({"H"}).atoms == ("N",)
  assert n_end({"H2", "H3"}, n_heavy=2, at_break=True).atoms == ("N",)
  c_end = protonation_states.c_end_state
  assert c_end({"C", "O"}, set()).atoms == ("C", "O")
  assert c_end({"C", "O", "OXT"}, {"HXT"}).atoms == ("C", "O", "OXT")
  assert c_end({"C", "O"}, {"HC"}, at_break=True).atoms == ("C", "O")


def run():
  exercise_side_chains()
  exercise_chain_ends()
  exercise_atoms()
  exercise_assign_states()
  exercise_from_model()
  exercise_a_chain_end_without_o()
  exercise_a_c_terminal_oxygen_of_another_name()
  exercise_a_long_disulphide()
  exercise_sulphurs_in_two_conformers()
  exercise_a_disulphide_across_symmetry()
  exercise_a_zinc_across_symmetry()
  exercise_a_lys_bonded_to_a_ligand()
  exercise_truncated_side_chains()
  exercise_metals()
  exercise_first_conformer()
  exercise_first_model()
  exercise_names_and_elements()
  exercise_a_salt_bridge_at_a_chain_start()
  exercise_what_the_first_n_is_bonded_to()
  exercise_his_and_tyr_bonded()
  exercise_keys_and_chains()
  exercise_the_run_down()
  print("OK")


if __name__ == "__main__":
  run()
