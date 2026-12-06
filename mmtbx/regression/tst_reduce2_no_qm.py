"""reduce2 has no qmready, capping or total charge (all in phenix.qmready):
the parameters are not recognized, the defaults of keep_existing_H,
reconcile_his_charges and his_conformers are plain values, the program and
its description do not mention them and get_results() has no total_charge.
"""
import re
from libtbx.utils import Sorry, null_out
from iotbx.cli_parser import CCTBXParser, run_program
from mmtbx.programs import reduce2

# 1yjp GLY 1 - ASN 2
pdb_str = """\
CRYST1   21.937    4.866   23.477  90.00 107.08  90.00 P 1 21 1
ATOM      1  N   GLY A   1      -9.009   4.612   6.102  1.00 16.77           N
ATOM      2  CA  GLY A   1      -9.052   4.207   4.651  1.00 16.57           C
ATOM      3  C   GLY A   1      -8.015   3.140   4.419  1.00 16.16           C
ATOM      4  O   GLY A   1      -7.523   2.521   5.381  1.00 16.78           O
ATOM      5  N   ASN A   2      -7.656   2.923   3.155  1.00 15.02           N
ATOM      6  CA  ASN A   2      -6.522   2.038   2.831  1.00 14.10           C
ATOM      7  C   ASN A   2      -5.241   2.537   3.427  1.00 13.13           C
ATOM      8  O   ASN A   2      -4.978   3.742   3.426  1.00 11.91           O
ATOM      9  CB  ASN A   2      -6.346   1.881   1.341  1.00 15.38           C
ATOM     10  CG  ASN A   2      -7.584   1.342   0.692  1.00 14.08           C
ATOM     11  OD1 ASN A   2      -8.025   0.227   1.016  1.00 17.46           O
ATOM     12  ND2 ASN A   2      -8.204   2.155  -0.169  1.00 11.72           N
END
"""

# in the master PHIL and the program description
words = re.compile("qmready|capping|total_charge|regulariz", re.IGNORECASE)
# in the source file
source_words = re.compile(r"qmready|total_charge|\bQM\b|qr\.refine",
  re.IGNORECASE)

def write(text, file_name):
  with open(file_name, "w") as f:
    f.write(text)

def test_parameters_gone():
  prefix = "tst_reduce2_no_qm"
  write(pdb_str, prefix + ".pdb")
  for arg in ("qmready=True", "capping=True",
              "capping_guess_for_unknowns=True"):
    parser = CCTBXParser(program_class=reduce2.Program, logger=null_out())
    try:
      parser.parse_args([prefix + ".pdb", arg])
    except Sorry as e:
      assert "not recognized" in str(e), (arg, str(e))
    else:
      raise AssertionError("%s accepted" % arg)

def test_plain_defaults():
  params = reduce2.Program(None, None).master_phil.extract()
  assert params.keep_existing_H is False, params.keep_existing_H
  assert params.reconcile_his_charges is False, params.reconcile_his_charges
  assert params.his_conformers == "charge", params.his_conformers

def test_no_traces():
  assert not words.search(reduce2.master_phil_str)
  assert not words.search(reduce2.Program.description)
  with open(reduce2.__file__.replace(".pyc", ".py")) as f:
    lines = f.read().splitlines()
  hits = [l for l in lines if source_words.search(l)]
  assert hits == [], hits

def test_results():
  prefix = "tst_reduce2_no_qm_results"
  write(pdb_str, prefix + ".pdb")
  r = run_program(program_class=reduce2.Program, args=[prefix + ".pdb",
    "overwrite=True"], logger=null_out())
  assert not hasattr(r, "total_charge"), r

if __name__ == "__main__":
  test_parameters_gone()
  test_plain_defaults()
  test_no_traces()
  test_results()
  print("OK")
