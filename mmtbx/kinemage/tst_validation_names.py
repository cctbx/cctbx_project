from __future__ import absolute_import, division, print_function
import os, re
import iotbx.pdb
import mmtbx.model
from libtbx.utils import null_out
from libtbx.test_utils import approx_equal
from mmtbx.kinemage.validation import run, build_kinemage_from_model
from mmtbx.programs import probe2

"""
The kinemage judges a model with IUPAC names and labels it with the names of
the file: the same coordinates give the same outliers whichever way the file
names a symmetric pair (NH1/NH2 of Arg, CD1/CD2 of Leu, ...).
The option for IUPAC labels, and a model or a master that the caller has
interpreted: tst_validation_names_2.py. The H and D of the pairs:
tst_validation_names_3.py.
"""

# 5cvr, residues 157 to 162, every symmetric pair named the other way round
# from IUPAC. With IUPAC names Leu 159 and Leu 160 are no rotamer outliers.
leu_exchanged = """\
CRYST1   75.270   75.270  212.430  90.00  90.00  90.00 I 4 2 2
ATOM    865  N   MET A 157       3.115  33.356 -35.503  1.00 65.21           N
ATOM    866  CA  MET A 157       2.064  33.315 -36.494  1.00 60.16           C
ATOM    867  C   MET A 157       2.187  34.544 -37.397  1.00 62.77           C
ATOM    868  O   MET A 157       1.986  34.444 -38.619  1.00 60.21           O
ATOM    869  CB  MET A 157       0.705  33.221 -35.806  1.00 59.07           C
ATOM    870  CG  MET A 157      -0.458  33.040 -36.761  1.00 61.53           C
ATOM    871  SD  MET A 157      -0.351  31.531 -37.756  1.00 62.95           S
ATOM    872  CE  MET A 157      -1.418  31.997 -39.094  1.00 59.67           C
ATOM    873  N   ILE A 158       2.572  35.687 -36.800  1.00 65.88           N
ATOM    874  CA  ILE A 158       2.845  36.913 -37.573  1.00 64.09           C
ATOM    875  C   ILE A 158       4.002  36.702 -38.576  1.00 65.02           C
ATOM    876  O   ILE A 158       3.873  37.059 -39.764  1.00 64.17           O
ATOM    877  CB  ILE A 158       3.186  38.137 -36.650  1.00 63.92           C
ATOM    878  CG1 ILE A 158       1.962  38.619 -35.855  1.00 61.55           C
ATOM    879  CG2 ILE A 158       3.739  39.300 -37.467  1.00 61.94           C
ATOM    880  CD1 ILE A 158       2.303  39.078 -34.429  1.00 60.93           C
ATOM    881  N   LEU A 159       5.120  36.126 -38.100  1.00 63.56           N
ATOM    882  CA  LEU A 159       6.269  35.847 -38.972  1.00 64.28           C
ATOM    883  C   LEU A 159       5.875  34.908 -40.105  1.00 67.37           C
ATOM    884  O   LEU A 159       6.327  35.069 -41.257  1.00 68.57           O
ATOM    885  CB  LEU A 159       7.445  35.247 -38.187  1.00 66.97           C
ATOM    886  CG  LEU A 159       8.587  34.549 -38.975  1.00 71.44           C
ATOM    888  CD1 LEU A 159       9.468  33.646 -38.102  1.00 74.70           C
ATOM    887  CD2 LEU A 159       9.463  35.530 -39.749  1.00 68.30           C
ATOM    889  N   LEU A 160       5.035  33.931 -39.752  1.00 70.44           N
ATOM    890  CA  LEU A 160       4.585  32.893 -40.670  1.00 66.54           C
ATOM    891  C   LEU A 160       3.858  33.509 -41.844  1.00 65.82           C
ATOM    892  O   LEU A 160       4.204  33.270 -43.010  1.00 60.65           O
ATOM    893  CB  LEU A 160       3.680  31.909 -39.935  1.00 65.09           C
ATOM    894  CG  LEU A 160       3.001  30.761 -40.686  1.00 65.19           C
ATOM    896  CD1 LEU A 160       1.622  31.180 -41.203  1.00 62.91           C
ATOM    895  CD2 LEU A 160       2.866  29.550 -39.738  1.00 68.54           C
ATOM    897  N   LEU A 161       2.847  34.305 -41.503  1.00 67.67           N
ATOM    898  CA  LEU A 161       2.032  35.010 -42.482  1.00 67.55           C
ATOM    899  C   LEU A 161       2.838  36.038 -43.294  1.00 71.26           C
ATOM    900  O   LEU A 161       2.469  36.371 -44.420  1.00 70.28           O
ATOM    901  CB  LEU A 161       0.875  35.697 -41.780  1.00 61.31           C
ATOM    902  CG  LEU A 161      -0.135  34.719 -41.200  1.00 59.57           C
ATOM    904  CD1 LEU A 161      -0.907  34.048 -42.324  1.00 55.85           C
ATOM    903  CD2 LEU A 161      -1.089  35.408 -40.237  1.00 60.78           C
ATOM    905  N   SER A 162       3.938  36.535 -42.720  1.00 69.04           N
ATOM    906  CA  SER A 162       4.795  37.503 -43.405  1.00 72.25           C
ATOM    907  C   SER A 162       5.755  36.830 -44.362  1.00 74.87           C
ATOM    908  O   SER A 162       5.702  37.052 -45.568  1.00 82.76           O
ATOM    909  CB  SER A 162       5.597  38.328 -42.396  1.00 72.52           C
ATOM    910  OG  SER A 162       4.736  39.002 -41.495  1.00 78.73           O
END
"""

# 4i8k, residues 113 to 119, every symmetric pair named the other way round.
# Arg 117 B: the ideal angles and bonds of NH1 and NH2 differ.
arg_exchanged = """\
CRYST1   54.210   58.300   66.240  90.00  90.00  90.00 P 21 21 21
ATOM    781  N  ASER A 113       3.645 -31.683   7.423  0.70  8.02           N
ATOM    782  CA ASER A 113       3.429 -33.093   7.597  0.70  9.44           C
ATOM    783  C  ASER A 113       2.962 -33.626   6.220  0.70  8.31           C
ATOM    784  O  ASER A 113       1.886 -33.288   5.771  0.70 11.24           O
ATOM    785  CB ASER A 113       2.460 -33.349   8.738  0.70 11.00           C
ATOM    786  OG ASER A 113       2.262 -34.737   8.915  0.70 13.48           O
ATOM    787  N  BSER A 113       3.660 -31.741   7.441  0.30  7.40           N
ATOM    788  CA BSER A 113       3.422 -33.154   7.609  0.30  7.46           C
ATOM    789  C  BSER A 113       2.914 -33.745   6.285  0.30  7.31           C
ATOM    790  O  BSER A 113       1.757 -33.560   5.958  0.30  7.27           O
ATOM    791  CB BSER A 113       2.391 -33.506   8.682  0.30 10.27           C
ATOM    792  OG BSER A 113       2.790 -32.930   9.902  0.30 12.20           O
ATOM    793  N   LEU A 114       3.779 -34.404   5.572  1.00  8.56           N
ATOM    794  CA  LEU A 114       3.447 -34.874   4.239  1.00  8.63           C
ATOM    795  C   LEU A 114       2.527 -36.065   4.349  1.00  8.88           C
ATOM    796  O   LEU A 114       2.705 -36.953   5.184  1.00 11.33           O
ATOM    797  CB  LEU A 114       4.712 -35.178   3.430  1.00  9.41           C
ATOM    798  CG  LEU A 114       5.658 -34.006   3.280  1.00 10.07           C
ATOM    800  CD1 LEU A 114       4.971 -32.779   2.688  1.00 12.08           C
ATOM    799  CD2 LEU A 114       6.853 -34.381   2.414  1.00 15.53           C
ATOM    801  N   ASN A 115       1.556 -36.123   3.430  1.00  7.90           N
ATOM    802  CA  ASN A 115       0.543 -37.188   3.430  1.00  8.13           C
ATOM    803  C   ASN A 115      -0.019 -37.246   2.037  1.00  7.82           C
ATOM    804  O   ASN A 115       0.483 -36.587   1.109  1.00  8.76           O
ATOM    805  CB  ASN A 115      -0.471 -36.954   4.555  1.00  8.31           C
ATOM    806  CG  ASN A 115      -1.184 -35.636   4.443  1.00  7.65           C
ATOM    807  OD1 ASN A 115      -1.663 -35.310   3.344  1.00  9.15           O
ATOM    808  ND2 ASN A 115      -1.313 -34.892   5.514  1.00  8.95           N
ATOM    809  N   SER A 116      -1.078 -38.015   1.836  1.00  8.20           N
ATOM    810  CA  SER A 116      -1.601 -38.164   0.493  1.00  8.52           C
ATOM    811  C   SER A 116      -2.167 -36.885  -0.099  1.00  7.62           C
ATOM    812  O   SER A 116      -2.296 -36.779  -1.326  1.00  8.77           O
ATOM    813  CB  SER A 116      -2.686 -39.249   0.478  1.00  9.51           C
ATOM    814  OG  SER A 116      -3.765 -38.820   1.298  1.00 10.10           O
ATOM    815  N  AARG A 117      -2.597 -35.971   0.784  0.55  7.07           N
ATOM    816  CA AARG A 117      -3.225 -34.730   0.367  0.55  6.81           C
ATOM    817  C  AARG A 117      -2.292 -33.523   0.402  0.55  6.98           C
ATOM    818  O  AARG A 117      -2.666 -32.454  -0.135  0.55  8.52           O
ATOM    819  CB AARG A 117      -4.465 -34.483   1.238  0.55  6.44           C
ATOM    820  CG AARG A 117      -5.544 -35.547   0.987  0.55  6.45           C
ATOM    821  CD AARG A 117      -6.726 -35.400   1.871  0.55  8.56           C
ATOM    822  NE AARG A 117      -7.768 -36.396   1.548  0.55  8.81           N
ATOM    823  CZ AARG A 117      -7.809 -37.630   1.963  0.55  8.82           C
ATOM    825  NH1AARG A 117      -8.825 -38.379   1.577  0.55 10.39           N
ATOM    824  NH2AARG A 117      -6.850 -38.084   2.755  0.55 10.33           N
ATOM    826  N  BARG A 117      -2.514 -35.922   0.760  0.45  7.02           N
ATOM    827  CA BARG A 117      -3.197 -34.713   0.335  0.45  6.90           C
ATOM    828  C  BARG A 117      -2.299 -33.482   0.418  0.45  6.70           C
ATOM    829  O  BARG A 117      -2.675 -32.397  -0.054  0.45  7.26           O
ATOM    830  CB BARG A 117      -4.473 -34.511   1.159  0.45  6.89           C
ATOM    831  CG BARG A 117      -5.543 -35.580   0.888  0.45  9.10           C
ATOM    832  CD BARG A 117      -6.721 -35.390   1.786  0.45  9.45           C
ATOM    833  NE BARG A 117      -7.853 -36.233   1.555  0.45 13.80           N
ATOM    834  CZ BARG A 117      -9.039 -36.165   0.945  0.45 15.09           C
ATOM    836  NH1BARG A 117      -9.765 -37.338   1.040  0.45 17.76           N
ATOM    835  NH2BARG A 117      -9.607 -35.056   0.247  0.45  9.88           N
ATOM    837  N   VAL A 118      -1.115 -33.641   0.998  1.00  6.73           N
ATOM    838  CA  VAL A 118      -0.119 -32.601   1.139  1.00  6.60           C
ATOM    839  C   VAL A 118       1.208 -33.256   0.758  1.00  6.70           C
ATOM    840  O   VAL A 118       1.764 -34.022   1.530  1.00  7.78           O
ATOM    841  CB  VAL A 118      -0.080 -32.007   2.548  1.00  6.86           C
ATOM    843  CG1 VAL A 118      -1.417 -31.378   2.895  1.00  7.75           C
ATOM    842  CG2 VAL A 118       1.053 -31.000   2.652  1.00  7.74           C
ATOM    844  N   ALA A 119       1.662 -33.003  -0.458  1.00  6.14           N
ATOM    845  CA  ALA A 119       2.763 -33.788  -1.024  1.00  6.43           C
ATOM    846  C   ALA A 119       3.620 -32.880  -1.894  1.00  6.10           C
ATOM    847  O   ALA A 119       3.123 -31.969  -2.541  1.00  7.41           O
ATOM    848  CB  ALA A 119       2.221 -34.930  -1.875  1.00  7.84           C
END
"""

# NH1 of Arg 117 B moved by (0.001, 0.002, 0) A: judged under this name its
# bond to CZ is an outlier (4.110 sigma); under the IUPAC name it is none
NH1_SITE = "-9.765 -37.338   1.040"
arg_moved_exchanged = arg_exchanged.replace(NH1_SITE, "-9.764 -37.336   1.040")
assert arg_moved_exchanged != arg_exchanged

def iupac(text):
  """the same sites with IUPAC names"""
  h = iotbx.pdb.input(source_info=None, lines=text.splitlines()
    ).construct_hierarchy(sort_atoms=False)
  h.flip_symmetric_amino_acids()
  return "\n".join([l for l in text.splitlines() if l.startswith("CRYST1")]
    + [l for l in h.as_pdb_string().splitlines() if l.startswith("ATOM")]
    + ["END"]) + "\n"

def models(*texts):
  """one file with a MODEL per text"""
  lines = [l for l in texts[0].splitlines() if l.startswith("CRYST1")]
  for i, text in enumerate(texts):
    lines += ["MODEL %8d" % (i + 1)] + [l for l in text.splitlines()
      if l.startswith("ATOM")] + ["ENDMDL"]
  return "\n".join(lines + ["END"]) + "\n"

def manager(text):
  return mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,
    lines=text.splitlines()), log=null_out())

def for_probe2(text):
  """interpreted as clashscore2 does it: the names of the file stay"""
  m = manager(text)
  m.process(make_restraints=True,
    pdb_interpretation_params=probe2.getPdbInterpretationParams())
  return m

def from_run(text, *args):
  with open("names_in.pdb", "w") as f:
    f.write(text)
  run(["names_in.pdb", "out_file=names_out.kin"] + list(args))
  with open("names_out.kin") as f:
    return f.read()

def from_builder(text, **kwargs):
  return build_kinemage_from_model(manager(text), probe_dots_kin="", **kwargs)

def marks(kin):
  """per MODEL group of the kinemage: the rotamer outliers and the angle
  and bond deviations of the atoms NH1, NH2: {label: sigma}"""
  result = []
  for part in re.split(r"(?m)^(?=@group )", kin):
    rota = set()
    deviations = {}
    section = None
    for l in part.splitlines():
      if l.startswith("@subgroup") or l.startswith("@group"):
        section = l
      m = re.match(r"@vectorlist \{(.*?) (-?[0-9.]+) sigma\}.*"
        r"master= ?\{(angle dev|length dev)\}", l)
      if m and "-nh" in m.group(1):
        deviations[" ".join(m.group(1).split())] = float(m.group(2))
      elif section is not None and "{Rota outliers}" in section:
        m = re.match(r"\{ *\S+ +(\S+ +\S+ *\d+)", l)
        if m: rota.add(" ".join(m.group(1).split()))
    if rota or deviations or part.startswith("@group"):
      result.append((sorted(rota), deviations))
  return result

def other_names(deviations):
  return dict((k.replace("nh1", "nhX").replace("nh2", "nh1").replace(
    "nhX", "nh2"), v) for k, v in deviations.items())

def drawn(kin, site):
  """the names of the atom drawn at the site, lower case"""
  ends = "} L %s %s %s" % tuple(site.split())
  names = set(l.split("{")[-1][:4].strip() for l in kin.splitlines()
    if l.rstrip().endswith(ends))
  return sorted(names & set(["nh1", "nh2", "cd1", "cd2"]))

# Arg 117 B judged with IUPAC names, labelled with the exchanged names
ARG_EXCHANGED = {
  "Barg A 117 ne-cz-nh1": -6.821, "Barg A 117 ne-cz-nh2": 6.525,
  "Barg A 117 cz-nh1": 4.059, "Barg A 117 cz-nh2": 7.513}
ARG_MOVED_EXCHANGED = {"Barg A 117 cz-nh2": 7.513}
LEU_CD1_SITE = "9.468 33.646 -38.102"   # CD1 of Leu 159 in the exchanged file

def check_arg(found, expected, case):
  """the deviations in expected, with their values; for the moved NH1 no
  other bond"""
  for label, value in expected.items():
    assert label in found, (case, label, found)
    assert approx_equal(found[label], value, eps=2.e-3), (case, label, found)
  if len(expected) == 1:
    assert [k for k in found if "ne-cz" not in k] == list(expected), \
      (case, found)
  else:
    assert sorted(found) == sorted(expected), (case, found)

def routes(exchanged):
  """(case, kinemage, True if labelled with the exchanged names) for the
  three routes and both namings. Several MODELs through run(): in
  test_two_models_named_in_opposite_ways."""
  for naming, text in (("exchanged", exchanged), ("iupac", iupac(exchanged))):
    yield (naming, "run"), from_run(text), naming == "exchanged"
    yield (naming, "builder"), from_builder(text), naming == "exchanged"
    yield (naming, "builder, two MODELs"), \
      from_builder(models(text, text)), naming == "exchanged"

def test_rotamers_do_not_depend_on_the_names():
  for case, kin, as_exchanged in routes(leu_exchanged):
    for rota, deviations in marks(kin):
      assert rota == [], (case, rota)
    assert drawn(kin, LEU_CD1_SITE) == ["cd1" if as_exchanged else "cd2"], \
      (case, drawn(kin, LEU_CD1_SITE))
  print("test_rotamers_do_not_depend_on_the_names OK")

def test_arg_deviations_do_not_depend_on_the_names():
  for case, kin, as_exchanged in routes(arg_exchanged):
    found = marks(kin)
    assert len(found) in (1, 2), (case, found)
    for rota, deviations in found:
      check_arg(deviations, ARG_EXCHANGED if as_exchanged
        else other_names(ARG_EXCHANGED), case)
    site = " ".join(NH1_SITE.split())
    assert drawn(kin, site) == ["nh1" if as_exchanged else "nh2"], \
      (case, drawn(kin, site))
  print("test_arg_deviations_do_not_depend_on_the_names OK")

def test_bond_outlier_does_not_depend_on_the_names():
  for case, kin, as_exchanged in routes(arg_moved_exchanged):
    for rota, deviations in marks(kin):
      check_arg(deviations, ARG_MOVED_EXCHANGED if as_exchanged
        else other_names(ARG_MOVED_EXCHANGED), case)
  print("test_bond_outlier_does_not_depend_on_the_names OK")

def test_two_models_named_in_opposite_ways():
  """each MODEL has its marks under its own names"""
  text = models(arg_exchanged, iupac(arg_exchanged))
  for case, kin in (("run", from_run(text)), ("builder", from_builder(text))):
    found = marks(kin)
    assert len(found) == 2, (case, found)
    check_arg(found[0][1], ARG_EXCHANGED, case)
    check_arg(found[1][1], other_names(ARG_EXCHANGED), case)
  print("test_two_models_named_in_opposite_ways OK")

def atoms_of(model):
  return [(a.name, tuple(round(x, 3) for x in a.xyz), round(a.occ, 2),
    round(a.b, 2)) for a in model.get_hierarchy().atoms()]

if __name__ == "__main__":
  import tempfile, shutil
  here = os.getcwd()
  tmp = tempfile.mkdtemp()
  os.chdir(tmp)
  try:
    test_rotamers_do_not_depend_on_the_names()
    test_arg_deviations_do_not_depend_on_the_names()
    test_bond_outlier_does_not_depend_on_the_names()
    test_two_models_named_in_opposite_ways()
  finally:
    os.chdir(here)
    shutil.rmtree(tmp)
  print("OK")
