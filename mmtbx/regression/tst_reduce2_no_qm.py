"""reduce2 has no qmready, capping or total charge (all in phenix.qmready):
the parameters are not recognized, the defaults of keep_existing_H,
reconcile_his_charges and his_conformers are plain values, the program and
its description do not mention them and get_results() has no total_charge.
An explicit Auto (the default up to 3.25) or None for keep_existing_H and
reconcile_his_charges means False.
"""
import re
from six.moves import cStringIO as StringIO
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

# Asp-Glu (1ywf A 128-129, centred in the box) with an H on the Asp carboxyl:
# kept, it makes Asp neutral; rebuilt, the Asp has none
pdb_str_hd2 = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   ASP A   1       9.580   7.432   8.699  1.00 37.74           N
ATOM      2  CA  ASP A   1      10.692   8.369   8.630  1.00 38.33           C
ATOM      3  C   ASP A   1      10.828   9.231   9.884  1.00 37.17           C
ATOM      4  O   ASP A   1      11.938   9.511  10.322  1.00 36.50           O
ATOM      5  CB  ASP A   1      10.625   9.197   7.354  1.00 39.43           C
ATOM      6  CG  ASP A   1      11.281   8.467   6.194  1.00 43.72           C
ATOM      7  OD1 ASP A   1      10.549   7.831   5.406  1.00 49.92           O
ATOM      8  OD2 ASP A   1      12.531   8.382   6.067  1.00 51.10           O
ATOM      0  HD2 ASP A   1      13.000   9.200   5.900  1.00 51.10           H
ATOM      9  N   GLU A   2       9.691   9.552  10.506  1.00 36.16           N
ATOM     10  CA  GLU A   2       9.668  10.262  11.762  1.00 35.61           C
ATOM     11  C   GLU A   2      10.374   9.397  12.850  1.00 34.61           C
ATOM     12  O   GLU A   2      11.228   9.895  13.566  1.00 33.43           O
ATOM     13  CB  GLU A   2       8.215  10.575  12.185  1.00 35.86           C
ATOM     14  CG  GLU A   2       7.535  11.724  11.472  1.00 39.43           C
ATOM     15  CD  GLU A   2       8.237  13.046  11.659  1.00 43.81           C
ATOM     16  OE1 GLU A   2       8.519  13.430  12.812  1.00 45.30           O
ATOM     17  OE2 GLU A   2       8.508  13.706  10.637  1.00 49.24           O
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

def run_reduce2(model_text, prefix, extra_args=()):
  # :return: the records of the output model, the description file without
  # its lines of date, command and times, and the log
  write(model_text, prefix + ".pdb")
  log = StringIO()
  r = run_program(program_class=reduce2.Program, logger=log,
    args=[prefix + ".pdb", "overwrite=True",
          "output.filename=" + prefix + "_out.pdb"] + list(extra_args))
  with open(prefix + "_out.pdb") as f:
    records = [l.rstrip() for l in f if l.startswith(("ATOM", "HETATM"))]
  description = [l for l in r.description.splitlines()[2:]
    if not l.lstrip().startswith("Time ")]
  return records, description, log.getvalue()

def test_keep_existing_h_auto():
  # an explicit Auto or None gives the model of False, not the one of True
  kept = run_reduce2(pdb_str_hd2, "tst_reduce2_no_qm_keep_true",
    ["keep_existing_H=True"])[0]
  rebuilt = run_reduce2(pdb_str_hd2, "tst_reduce2_no_qm_keep_false",
    ["keep_existing_H=False"])[0]
  assert [r for r in kept if " HD2 ASP" in r]
  assert not [r for r in rebuilt if " HD2 ASP" in r]
  for value in ("Auto", "None"):
    records = run_reduce2(pdb_str_hd2, "tst_reduce2_no_qm_keep_" + value,
      ["keep_existing_H=" + value])[0]
    assert records == rebuilt, value

def test_reconcile_his_charges_auto():
  # an explicit Auto or None gives the output of the default: no report of
  # a step that did not run
  header = "(reconcile_his_charges=True)"
  ref = run_reduce2(pdb_str, "tst_reduce2_no_qm_reconcile_default")
  on = run_reduce2(pdb_str, "tst_reduce2_no_qm_reconcile_true",
    ["reconcile_his_charges=True"])
  assert header not in "\n".join(ref[1]) + ref[2]
  assert header in "\n".join(on[1]) and header in on[2]
  for value in ("Auto", "None"):
    records, description, log = run_reduce2(pdb_str,
      "tst_reduce2_no_qm_reconcile_" + value,
      ["reconcile_his_charges=" + value])
    assert records == ref[0], value
    assert description == ref[1], value
    assert header not in log, value

if __name__ == "__main__":
  test_parameters_gone()
  test_plain_defaults()
  test_no_traces()
  test_results()
  test_keep_existing_h_auto()
  test_reconcile_his_charges_auto()
  print("OK")
