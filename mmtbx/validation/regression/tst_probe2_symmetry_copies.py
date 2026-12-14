"""
probe2.Program with symmetry copies as targets (overrideSymmetryCopies(),
getSymmetryCopyOf(), getContactRecordCopies()): contacts with symmetry mates in
the contact records, the bonds of copies and across symmetry, and nothing new
for a caller that gives no copies.
"""
from cctbx import crystal
import iotbx.cli_parser
import json
from iotbx.data_manager import DataManager
from libtbx import group_args
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.programs import probe2
import mmtbx_probe_ext as probeExt

# Ser A and Asp B in P 1 2 1, H from reduce2: Ser HG donates to Asp OD2 of the
# mate under -x+1,y,-z+1.
f1_str = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1 2 1
ATOM      1  N   SER A   1      24.099  27.165  12.526  1.00 20.00           N
ATOM      2  CA  SER A   1      22.669  27.246  12.854  1.00 20.00           C
ATOM      3  C   SER A   1      22.230  28.687  12.828  1.00 20.00           C
ATOM      4  O   SER A   1      23.013  29.563  13.105  1.00 20.00           O
ATOM      5  CB  SER A   1      22.432  26.665  14.248  1.00 20.00           C
ATOM      6  OG  SER A   1      22.850  25.299  14.272  1.00 20.00           O
ATOM      7  OXT SER A   1      20.967  28.997  12.497  1.00 20.00           O
ATOM      8  H1  SER A   1      24.237  27.503  11.714  1.00 20.00           H
ATOM      9  H2  SER A   1      24.567  27.629  13.124  1.00 20.00           H
ATOM     10  H3  SER A   1      24.359  26.314  12.541  1.00 20.00           H
ATOM     11  HA  SER A   1      22.144  26.741  12.214  1.00 20.00           H
ATOM     12  HB2 SER A   1      22.946  27.170  14.898  1.00 20.00           H
ATOM     13  HB3 SER A   1      21.487  26.716  14.461  1.00 20.00           H
ATOM     14  HG  SER A   1      22.576  24.927  14.974  1.00 20.00           H
TER
ATOM     15  N   ASP B   1       5.600  20.940  11.664  1.00 20.00           N
ATOM     16  CA  ASP B   1       7.082  21.049  11.550  1.00 20.00           C
ATOM     17  C   ASP B   1       7.764  20.210  12.632  1.00 20.00           C
ATOM     18  O   ASP B   1       8.982  20.391  12.840  1.00 20.00           O
ATOM     19  CB  ASP B   1       7.499  22.520  11.683  1.00 20.00           C
ATOM     20  CG  ASP B   1       7.251  23.076  13.088  1.00 20.00           C
ATOM     21  OD1 ASP B   1       6.766  22.312  13.954  1.00 20.00           O
ATOM     22  OD2 ASP B   1       7.554  24.272  13.319  1.00 20.00           O
ATOM     23  OXT ASP B   1       7.061  19.382  13.265  1.00 20.00           O
ATOM     24  H1  ASP B   1       5.367  20.081  11.689  1.00 20.00           H
ATOM     25  H2  ASP B   1       5.329  21.343  12.410  1.00 20.00           H
ATOM     26  H3  ASP B   1       5.219  21.331  10.961  1.00 20.00           H
ATOM     27  HA  ASP B   1       7.374  20.722  10.685  1.00 20.00           H
ATOM     28  HB2 ASP B   1       8.446  22.599  11.491  1.00 20.00           H
ATOM     29  HB3 ASP B   1       6.987  23.053  11.054  1.00 20.00           H
TER
END
"""

# The same with chain B moved by (-2.25, 0, 2.75): Asp OD2 is 2.14 A from Ser OG
# of the mate.
f2_str = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1 2 1
ATOM      1  N   SER A   1      24.099  27.165  12.526  1.00 20.00           N
ATOM      2  CA  SER A   1      22.669  27.246  12.854  1.00 20.00           C
ATOM      3  C   SER A   1      22.230  28.687  12.828  1.00 20.00           C
ATOM      4  O   SER A   1      23.013  29.563  13.105  1.00 20.00           O
ATOM      5  CB  SER A   1      22.432  26.665  14.248  1.00 20.00           C
ATOM      6  OG  SER A   1      22.850  25.299  14.272  1.00 20.00           O
ATOM      7  OXT SER A   1      20.967  28.997  12.497  1.00 20.00           O
ATOM      8  H1  SER A   1      24.270  27.676  11.818  1.00 20.00           H
ATOM      9  H2  SER A   1      24.579  27.448  13.220  1.00 20.00           H
ATOM     10  H3  SER A   1      24.314  26.321  12.341  1.00 20.00           H
ATOM     11  HA  SER A   1      22.144  26.741  12.214  1.00 20.00           H
ATOM     12  HB2 SER A   1      22.946  27.170  14.898  1.00 20.00           H
ATOM     13  HB3 SER A   1      21.487  26.716  14.461  1.00 20.00           H
ATOM     14  HG  SER A   1      23.644  25.237  14.006  1.00 20.00           H
TER
ATOM     15  N   ASP B   1       3.350  20.940  14.414  1.00 20.00           N
ATOM     16  CA  ASP B   1       4.832  21.049  14.300  1.00 20.00           C
ATOM     17  C   ASP B   1       5.514  20.210  15.382  1.00 20.00           C
ATOM     18  O   ASP B   1       6.732  20.391  15.590  1.00 20.00           O
ATOM     19  CB  ASP B   1       5.249  22.520  14.433  1.00 20.00           C
ATOM     20  CG  ASP B   1       5.001  23.076  15.838  1.00 20.00           C
ATOM     21  OD1 ASP B   1       4.516  22.312  16.704  1.00 20.00           O
ATOM     22  OD2 ASP B   1       5.304  24.272  16.069  1.00 20.00           O
ATOM     23  OXT ASP B   1       4.811  19.382  16.015  1.00 20.00           O
ATOM     24  H1  ASP B   1       3.117  20.081  14.439  1.00 20.00           H
ATOM     25  H2  ASP B   1       3.079  21.343  15.160  1.00 20.00           H
ATOM     26  H3  ASP B   1       2.969  21.331  13.711  1.00 20.00           H
ATOM     27  HA  ASP B   1       5.124  20.722  13.435  1.00 20.00           H
ATOM     28  HB2 ASP B   1       6.196  22.599  14.241  1.00 20.00           H
ATOM     29  HB3 ASP B   1       4.737  23.053  13.804  1.00 20.00           H
TER
END
"""

# mmtbx/regression/tst_electrons_bond_index.py: SG is bonded to its own mate
# across the twofold (2.04 A).
cys_str = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1 2 1
ATOM      1  N   CYS A   1       4.373   7.170   1.950  1.00 10.00           N
ATOM      2  CA  CYS A   1       3.540   6.237   1.247  1.00 10.00           C
ATOM      3  C   CYS A   1       4.199   4.875   1.150  1.00 10.00           C
ATOM      4  O   CYS A   1       5.420   4.750   1.150  1.00 10.00           O
ATOM      5  CB  CYS A   1       2.144   6.170   1.877  1.00 10.00           C
ATOM      6  SG  CYS A   1       1.020   5.000   0.000  1.00 10.00           S
ATOM      7  OXT CYS A   1       3.450   3.870   1.100  1.00 10.00           O
"""

# mmtbx/regression/tst_reduce2_symmetry_link.py: a cyclic peptide closed across
# symmetry (N of Pro 1 to C of DAR 5 of a mate).
cyclic_str = """\
LINK         C   PRO A   1                 N   DSN A   2     1555   1555  1.35
LINK         N   PRO A   1                 C   DAR A   5     1555   3666  1.33
LINK         C   DSN A   2                 N   DGL A   3     1555   1555  1.34
LINK         C   DGL A   3                 N   ILE A   4     1555   1555  1.34
LINK         C   ILE A   4                 N   DAR A   5     1555   1555  1.34
CRYST1   12.200   10.980   25.540  90.00 114.90  90.00 P 1 21/c 1    4
ATOM      1  N   PRO A   1      -1.949   6.575  14.436  1.00  1.43           N
ATOM      2  CA  PRO A   1      -1.155   6.925  15.610  1.00  1.37           C
ATOM      3  C   PRO A   1      -0.626   5.702  16.352  1.00  1.26           C
ATOM      4  O   PRO A   1      -1.090   4.574  16.222  1.00  1.74           O
ATOM      5  CB  PRO A   1      -2.167   7.666  16.500  1.00  1.81           C
ATOM      6  CG  PRO A   1      -3.488   6.988  16.148  1.00  1.85           C
ATOM      7  CD  PRO A   1      -3.392   6.823  14.635  1.00  1.73           C
ATOM      8  HA  PRO A   1      -0.417   7.520  15.361  1.00  1.52           H
ATOM      9  HB2 PRO A   1      -1.955   7.555  17.440  1.00  2.84           H
ATOM     10  HB3 PRO A   1      -2.191   8.613  16.289  1.00  3.21           H
ATOM     11  HG2 PRO A   1      -3.569   6.128  16.590  1.00  2.21           H
ATOM     12  HG3 PRO A   1      -4.244   7.544  16.393  1.00  2.53           H
ATOM     13  HD2 PRO A   1      -3.924   6.072  14.328  1.00  2.46           H
ATOM     14  HD3 PRO A   1      -3.679   7.627  14.174  1.00  2.24           H
HETATM   15  N   DSN A   2       0.345   6.018  17.235  1.00  1.34           N
HETATM   16  CA  DSN A   2       0.765   5.089  18.267  1.00  1.36           C
HETATM   17  C   DSN A   2       1.979   4.235  17.916  1.00  1.42           C
HETATM   18  O   DSN A   2       2.309   3.320  18.665  1.00  2.10           O
HETATM   19  CB  DSN A   2       1.041   5.830  19.580  1.00  1.67           C
HETATM   20  OG  DSN A   2      -0.162   6.333  20.139  1.00  1.95           O
HETATM   21  H   DSN A   2       0.724   6.788  17.185  1.00  2.84           H
HETATM   22  HA  DSN A   2       0.016   4.478  18.430  1.00  2.16           H
HETATM   23  HB2 DSN A   2       1.653   6.564  19.415  1.00  2.12           H
HETATM   24  HB3 DSN A   2       1.462   5.224  20.210  1.00  1.95           H
HETATM   25  HG  DSN A   2      -0.290   7.096  19.868  1.00  3.01           H
HETATM   26  N   DGL A   3       2.616   4.539  16.778  1.00  1.43           N
HETATM   27  CA  DGL A   3       3.779   3.778  16.343  1.00  1.38           C
HETATM   28  C   DGL A   3       3.485   2.985  15.071  1.00  1.39           C
HETATM   29  O   DGL A   3       4.376   2.353  14.493  1.00  1.65           O
HETATM   30  CB  DGL A   3       5.000   4.691  16.206  1.00  1.53           C
HETATM   31  CG  DGL A   3       5.567   5.049  17.585  1.00  1.62           C
HETATM   32  CD  DGL A   3       6.133   3.798  18.269  1.00  1.60           C
HETATM   33  OE1 DGL A   3       7.043   3.181  17.644  1.00  1.98           O
HETATM   34  OE2 DGL A   3       5.648   3.446  19.364  1.00  2.08           O
HETATM   35  H   DGL A   3       2.334   5.193  16.297  1.00  1.89           H
HETATM   36  HA  DGL A   3       3.980   3.129  17.049  1.00  2.52           H
HETATM   37  HB2 DGL A   3       4.747   5.502  15.739  1.00  2.06           H
HETATM   38  HB3 DGL A   3       5.682   4.242  15.682  1.00  1.92           H
HETATM   39  HG2 DGL A   3       6.269   5.711  17.486  1.00  2.44           H
HETATM   40  HG3 DGL A   3       4.867   5.432  18.136  1.00  2.12           H
ATOM     41  N   ILE A   4       2.217   2.979  14.629  1.00  1.45           N
ATOM     42  CA  ILE A   4       1.872   2.325  13.371  1.00  1.46           C
ATOM     43  C   ILE A   4       2.729   2.885  12.240  1.00  1.41           C
ATOM     44  O   ILE A   4       3.159   2.157  11.342  1.00  1.79           O
ATOM     45  CB  ILE A   4       0.366   2.496  13.090  1.00  1.79           C
ATOM     46  CG1 ILE A   4      -0.492   1.840  14.190  1.00  2.38           C
ATOM     47  CG2 ILE A   4       0.015   1.961  11.700  1.00  2.21           C
ATOM     48  CD1 ILE A   4      -0.322   0.335  14.355  1.00  2.87           C
ATOM     49  H   ILE A   4       1.602   3.365  15.092  1.00  2.53           H
ATOM     50  HA  ILE A   4       2.063   1.368  13.459  1.00  2.47           H
ATOM     51  HB  ILE A   4       0.171   3.456  13.096  1.00  2.56           H
ATOM     52 HG12 ILE A   4      -0.280   2.265  15.036  1.00  3.14           H
ATOM     53 HG13 ILE A   4      -1.425   2.022  13.998  1.00  3.91           H
ATOM     54 HG21AILE A   4       0.567   2.391  11.043  0.80  3.71           H
ATOM     55 HG21BILE A   4       0.206   2.632  11.041  0.20  1.36           H
ATOM     56 HG22AILE A   4       0.165   1.014  11.674  0.80  2.61           H
ATOM     57 HG22BILE A   4       0.536   1.176  11.518  0.20  0.00           H
ATOM     58 HG23AILE A   4      -0.909   2.144  11.511  0.80  4.32           H
ATOM     59 HG23BILE A   4      -0.919   1.739  11.669  0.20  1.54           H
ATOM     60 HD11 ILE A   4      -0.895   0.024  15.059  1.00  3.42           H
ATOM     61 HD12 ILE A   4      -0.556  -0.105  13.534  1.00  3.87           H
ATOM     62 HD13 ILE A   4       0.591   0.138  14.574  1.00  4.55           H
HETATM   63  N   DAR A   5       2.963   4.203  12.252  1.00  1.54           N
HETATM   64  CA  DAR A   5       3.664   4.815  11.132  1.00  1.43           C
HETATM   65  CB  DAR A   5       3.968   6.279  11.451  1.00  1.50           C
HETATM   66  CG  DAR A   5       5.063   6.419  12.504  1.00  1.54           C
HETATM   67  CD  DAR A   5       5.085   7.787  13.159  1.00  1.62           C
HETATM   68  NE  DAR A   5       5.236   8.837  12.148  1.00  1.55           N
HETATM   69  CZ  DAR A   5       4.851  10.088  12.325  1.00  1.43           C
HETATM   70  NH1 DAR A   5       4.279  10.486  13.462  1.00  1.68           N
HETATM   71  NH2 DAR A   5       5.048  10.981  11.340  1.00  1.92           N
HETATM   72  C   DAR A   5       2.787   4.690   9.882  1.00  1.37           C
HETATM   73  O   DAR A   5       1.569   4.860   9.969  1.00  1.79           O
HETATM   74  H   DAR A   5       2.702   4.684  12.916  1.00  3.51           H
HETATM   75  HA  DAR A   5       4.506   4.338  10.981  1.00  1.11           H
HETATM   76  HB2 DAR A   5       3.160   6.711  11.771  1.00  1.68           H
HETATM   77  HB3 DAR A   5       4.246   6.732  10.639  1.00  3.12           H
HETATM   78  HG2 DAR A   5       5.924   6.254  12.088  1.00  2.78           H
HETATM   79  HG3 DAR A   5       4.931   5.744  13.188  1.00  2.23           H
HETATM   80  HD2 DAR A   5       5.822   7.834  13.788  1.00  2.02           H
HETATM   81  HD3 DAR A   5       4.260   7.926  13.650  1.00  2.66           H
HETATM   82  HE  DAR A   5       5.595   8.626  11.396  1.00  2.67           H
HETATM   83 HH11 DAR A   5       4.153   9.923  14.100  1.00  4.76           H
HETATM   84 HH12 DAR A   5       4.035  11.305  13.557  1.00  3.37           H
HETATM   85 HH21 DAR A   5       5.422  10.735  10.605  1.00  3.65           H
HETATM   86 HH22 DAR A   5       4.802  11.798  11.445  1.00  3.71           H
TER      87      DAR A   5
HETATM   88  O   HOH A 101      -0.769   4.650   8.594  1.00  1.96           O
HETATM   89  H1  HOH A 101      -0.869   3.867   8.273  1.00  3.21           H
HETATM   90  H2  HOH A 101       0.023   4.608   8.942  1.00  4.20           H
HETATM   91  O   HOH A 102      -0.298   8.979  19.305  1.00  2.13           O
HETATM   92  H1  HOH A 102      -1.043   9.378  19.147  1.00  5.65           H
HETATM   93  H2  HOH A 102       0.158   9.083  18.567  1.00  3.96           H
HETATM   94  O   HOH A 103       6.832   7.710   9.996  1.00  2.47           O
HETATM   95  H1  HOH A 103       6.302   7.714   9.304  1.00  5.16           H
HETATM   96  H2  HOH A 103       7.531   8.084   9.627  1.00  4.51           H
END
"""

MATE = '-x+1,y,-z+1'
SELF = ("approach=self", "source_selection=all")

def atom_line(serial, name, resname, chain, xyz, element, record="ATOM", occ=1.0):
  return "%-6s%5d %-4s %3s %s   1    %8.3f%8.3f%8.3f%6.2f 20.00          %2s\n" % (
    record, serial, name, resname, chain, xyz[0], xyz[1], xyz[2], occ, element)

def with_atoms(text, *lines):
  assert text.endswith("END\n")
  return text[:-4] + "".join(lines) + "END\n"

def moved(line, shift, altloc=None, occ=None):
  xyz = [float(line[30+8*k:38+8*k]) + shift[k] for k in range(3)]
  line = line[:30] + "%8.3f%8.3f%8.3f" % tuple(xyz) + line[54:]
  if altloc is not None:
    line = line[:16] + altloc + line[17:]
  if occ is not None:
    line = line[:54] + "%6.2f" % occ + line[60:]
  return line

def split_chain(text, chain, shift_b):
  """Chain as conformers A (where it is) and B (moved by shift_b), 0.5 each."""
  out, block = [], []
  for line in text.splitlines():
    if line.startswith("ATOM") and line[21] == chain:
      block.append(line)
      continue
    if block:
      out += [moved(l, (0, 0, 0), 'A', 0.5) for l in block]
      out += [moved(l, shift_b, 'B', 0.5) for l in block]
      block = []
    out.append(line)
  return "\n".join(out) + "\n"

def run_probe2(text, copies=True, args=SELF, shift=None, give_none=False, records=True,
               box=None, shift_back=False, zero_shift=False, copies_from=None, copies_cell=None,
               model_out=None, restraints_cell=None, processed=False, processed_in_box=None,
               fmt=None):
  """probe2 with contact records on the model in text; with copies, those of
  reduce_hydrogen.symmetry_copies() for the model's own cell (or for the model in
  copies_from, or for the model with the cell copies_cell). shift, with box as the new cell, and shift_back: the model is shifted
  (and put back) after the copies are made. zero_shift: a shift of (0, 0, 0) is set.
  model_out: a list that gets the model before run(). restraints_cell: the model is given
  as processed, with this symmetry written into its geometry restraints manager.
  processed: the model is processed here and given as processed. processed_in_box: (first
  shift, fresh): the model is put into a P 1 box of 45 A with that shift, processed there,
  shifted back and given as processed; fresh: the copies are made after that, from the
  model as it is given (else before the boxing). With model_out, the restraints manager
  that is given is its second entry. fmt: output.format; the output string is returned
  as well."""
  dm = DataManager()
  dm.process_model_str("model", text)
  model = dm.get_model()
  symmetry_copies = None
  if copies:
    other = model
    if copies_from is not None:
      dm2 = DataManager()
      dm2.process_model_str("other", copies_from)
      other = dm2.get_model()
    symmetry_copies = reduce_hydrogen.symmetry_copies(other.get_hierarchy(),
      copies_cell if copies_cell is not None else reduce_hydrogen.get_output_crystal_symmetry(other))
    assert symmetry_copies is not None
  if zero_shift:
    model.set_unit_cell_crystal_symmetry_and_shift_cart()
  if shift is not None:
    model.shift_model_and_set_crystal_symmetry(shift_cart=shift, crystal_symmetry=box)
    if shift_back:
      model.shift_model_back()
  parser = iotbx.cli_parser.CCTBXParser(program_class=probe2.Program, logger=null_out())
  parser.parse_args(list(args) + ["output.write_files=False", "ignore_lack_of_explicit_hydrogens=True"] +
    (["output.contact_records=True"] if records else ["output.format=" + (fmt or "raw")]))
  p2 = probe2.Program(dm, parser.working_phil.extract(), master_phil=parser.master_phil,
    logger=null_out())
  if model_out is not None:
    model_out.append(model)
  if processed_in_box is not None:
    model.shift_model_and_set_crystal_symmetry(shift_cart=processed_in_box[0],
      crystal_symmetry=crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1"))
  if restraints_cell is not None or processed or processed_in_box is not None:
    model.set_stop_for_unknowns(False)
    model.process(make_restraints=True, plain_pairs_radius=probe2.PLAIN_PAIRS_RADIUS,
      pdb_interpretation_params=probe2.getPdbInterpretationParams(False))
    if restraints_cell is not None:
      model.get_restraints_manager().geometry.crystal_symmetry = restraints_cell
    if processed_in_box is not None:
      model.shift_model_back()
      if copies and processed_in_box[1]:
        symmetry_copies = reduce_hydrogen.symmetry_copies(model.get_hierarchy(), model.crystal_symmetry())
    if model_out is not None:
      model_out.append(model.get_restraints_manager())
    p2.overrideModel(model, processed=True)
  else:
    p2.overrideModel(model)
  if copies or give_none:
    p2.overrideSymmetryCopies(symmetry_copies)
  dots, out = p2.run()
  if fmt is not None:
    return p2, model, dots, out
  if not records:
    return p2, model, dots
  return p2, model

def n_dots(dots):
  return sum(len(l) for by_type in dots.values() for l in by_type.values())

def assert_refused(word, text, **kw):
  """run() stops with a Sorry that has word in it."""
  try:
    run_probe2(text, **kw)
  except Sorry as e:
    assert word in str(e), str(e)
  else:
    raise AssertionError("not refused (%s): %s" % (word, kw))

def label(a):
  ag = a.parent()
  rg = ag.parent()
  return "%s %s%s %s %s" % (rg.parent().id, ag.altloc.strip(), ag.resname.strip(),
    rg.resseq.strip(), a.name.strip())

def model_id(a):
  return a.parent().parent().parent().parent().id.strip()

def contacts(p2):
  """The contact records with their atoms: call (index of the ContactDB), s and t (labels
  of source and target; for a copy the label of its original), op (operator of the
  target as text, None for an atom of the model), phantom (the target is a Phantom
  Hydrogen of a copied water), types {short type: smallest gap}, dots {short type:
  number of dots}, source, target (atoms), original (of the target, when it is a copy),
  model (MODEL id of both ends).
  The Phantom Hydrogens of two MODELs can have the same i_seq: an index is resolved
  within its entry (its sources, then its copies), and only then among all atoms."""
  copy_of = p2.getSymmetryCopyOf()
  record_copies = p2.getContactRecordCopies()
  all_atoms = {a.i_seq: a for a in p2._atomClasses}
  n_types = probeExt.ContactDB_N_TYPES
  out = []
  for call, (db, sources) in enumerate(p2._contactRecords):
    local = {a.i_seq: a for a in sources}
    assert len(local) == len(sources)
    for a in sources:
      assert a not in copy_of, label(a)      # a copy is never a source
    src, cause, gap, counts, hasBump, bumpGap, bumpLoc, typeGap = db.pairs()
    for k in range(len(src)):
      s = local[src[k]]
      t = record_copies[call].get(cause[k])
      original, op = None, None
      if t is None:
        t = local.get(cause[k])
        if t is None:
          t = all_atoms[cause[k]]
        assert t not in copy_of
      else:
        assert cause[k] not in local
        original, rt = copy_of[t]
        op = rt.as_xyz()
      types, dots = {}, {}
      for it in range(n_types):
        if counts[k * n_types + it]:
          short = probeExt.DotScorer.interaction_type_short_name(probeExt.InteractionType.values[it])
          types[short] = typeGap[k * n_types + it]
          dots[short] = counts[k * n_types + it]
      phantom = original is not None and t.element_is_hydrogen() and not original.element_is_hydrogen()
      # both ends are in one MODEL
      assert model_id(s) == model_id(t if original is None else original), \
        (call, label(s), model_id(s), label(t), model_id(t if original is None else original))
      out.append(group_args(call=call, s=label(s), t=label(t if original is None else original),
        op=op, phantom=phantom, types=types, dots=dots, source=s, target=t, original=original,
        model=model_id(s)))
  return out

def find(recs, s=None, t=None, op=False, kind=None, call=None):
  """Records by source label, target label, operator (None: inside the model, True: any
  copy), type and call."""
  out = []
  for r in recs:
    if s is not None and r.s != s: continue
    if t is not None and r.t != t: continue
    if op is True and r.op is None: continue
    if op is not True and op is not False and r.op != op: continue
    if kind is not None and kind not in r.types: continue
    if call is not None and r.call != call: continue
    out.append(r)
  return out

def clashes(recs, **kw):
  """Overlap of 0.4 A or more and no hydrogen bond."""
  return [r for r in find(recs, kind='bo', **kw) if r.types['bo'] <= -0.4 and 'hb' not in r.types]

def digest(recs):
  """{type: (number of records, sum of their gaps)}"""
  out = {}
  for r in recs:
    for k, g in r.types.items():
      n, total = out.get(k, (0, 0.0))
      out[k] = (n + 1, total + g)
  return out

def assert_digest(recs, expected):
  got = digest(recs)
  assert sorted(got) == sorted(expected), (got, expected)
  for k in expected:
    assert got[k][0] == expected[k][0], (k, got[k], expected[k])
    assert approx_equal(got[k][1], expected[k][1], eps=1.e-3 * expected[k][0]), (k, got[k], expected[k])

def exercise_clash_with_mate():
  """f2_str: Asp OD2 is 2.14 A from Ser OG of the mate. Without copies no record of the
  two; with copies one clash, whose target is the copy of Ser OG under MATE."""
  # without copies: Asp OD2 and Ser OG do not see each other
  p2, model = run_probe2(f2_str, copies=False)
  recs = contacts(p2)
  assert p2.getSymmetryCopyOf() == {}
  assert find(recs, op=True) == []
  assert find(recs, s='B ASP 1 OD2', t='A SER 1 OG') == []
  # with copies: one record, the target is the copy of Ser OG under MATE
  p2, model = run_probe2(f2_str)
  recs = contacts(p2)
  found = clashes(recs, s='B ASP 1 OD2', t='A SER 1 OG')
  assert len(found) == 1, [(r.s, r.t, r.op, r.types) for r in recs if r.op]
  r = found[0]
  assert r.op == MATE, r.op
  assert approx_equal(r.types['bo'], -0.618, eps=0.01)
  og = [a for a in model.get_atoms() if label(a) == 'A SER 1 OG'][0]
  original, rt = p2.getSymmetryCopyOf()[r.target]
  assert original.i_seq == og.i_seq and original.memory_id() == og.memory_id()
  assert rt.as_xyz() == MATE
  assert r.target.i_seq > model.get_number_of_atoms() - 1
  uc = model.crystal_symmetry().unit_cell()
  assert approx_equal(r.target.xyz, uc.orthogonalize(rt * uc.fractionalize(og.xyz)), eps=1.e-3)
  # the two atoms of the model itself still do not see each other
  assert find(recs, s='B ASP 1 OD2', t='A SER 1 OG', op=None) == []

def exercise_hydrogen_bond_to_mate():
  """f1_str: Ser HG donates to Asp OD2 of the mate. Without copies no record of the two;
  with copies one hydrogen bond from either side, to the copy under MATE, and no clash."""
  p2, model = run_probe2(f1_str, copies=False)
  assert find(contacts(p2), s='A SER 1 HG', t='B ASP 1 OD2') == []
  p2, model = run_probe2(f1_str)
  recs = contacts(p2)
  found = find(recs, s='A SER 1 HG', t='B ASP 1 OD2', kind='hb')
  assert len(found) == 1 and found[0].op == MATE, [(r.s, r.t, r.op, r.types) for r in recs if r.op]
  assert 'bo' not in found[0].types
  found = find(recs, s='B ASP 1 OD2', t='A SER 1 HG', kind='hb')
  assert len(found) == 1 and found[0].op == MATE
  assert clashes(recs, op=True) == []

def exercise_bond_across_symmetry():
  """SG - SG of the mate is a bond: no contact between them, nor between atoms that are
  neighbours through it, as for a bond inside a model."""
  p2, model = run_probe2(cys_str)
  recs = contacts(p2)
  copy_of = p2.getSymmetryCopyOf()
  assert sorted(set(rt.as_xyz() for o, rt in copy_of.values())) == ['-x,y,-z']
  assert len(copy_of) == 7, len(copy_of)
  for s, t in (('SG', 'SG'), ('SG', 'CB'), ('CB', 'SG'), ('CB', 'CB'), ('CA', 'SG'), ('SG', 'CA')):
    found = find(recs, s='A CYS 1 ' + s, t='A CYS 1 ' + t, op=True)
    assert found == [], [(r.s, r.t, r.op, r.types) for r in found]
  assert clashes(recs, op=True) == []
  # the cyclic peptide: N of Pro 1 is bonded to C of DAR 5 under one operator and the
  # other way round under its inverse
  p2, model = run_probe2(cyclic_str)
  recs = contacts(p2)
  assert len(find(recs, op=True)) > 20
  found = clashes(recs, op=True)
  assert found == [], [(r.s, r.t, r.op, r.types) for r in found]
  for s, t in (('PRO 1 N', 'DAR 5 C'), ('PRO 1 CA', 'DAR 5 C'), ('PRO 1 CD', 'DAR 5 C'),
               ('PRO 1 N', 'DAR 5 O'), ('PRO 1 N', 'DAR 5 CA')):
    for a, b in ((s, t), (t, s)):
      found = find(recs, s='A ' + a, t='A ' + b, op=True)
      assert found == [], [(r.s, r.t, r.op, r.types) for r in found]

def bonds_across_symmetry(model):
  """Number of bonds to a symmetry mate in the restraints of the model."""
  geometry = model.get_restraints_manager().geometry
  simple, asu = geometry.get_all_bond_proxies(sites_cart=model.get_sites_cart())
  if asu is None or asu.size() == 0:
    return 0
  mappings = geometry.pair_proxies().bond_proxies.asu_mappings()
  return len([bp for bp in asu if not mappings.get_rt_mx_ji(pair=bp).is_unit_mx()])

def exercise_cell_of_the_restraints():
  """The copies are those of the crystal. In a P 1 box of 45 A with a shift of zero the
  model keeps the crystal as its cell for writing, but its restraints are made in the
  box and have no bond across symmetry: SG and the SG of its mate, N of Pro 1 and C of
  DAR 5 of its mate would be clashes. Refused; with the crystal put back it runs."""
  box = crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1")
  for text, ends in ((cys_str, ('SG', 'SG')), (cyclic_str, ('N', 'C'))):
    def bonded_pair(p2):
      return [(r.s, r.t, r.op, r.types) for r in find(contacts(p2), op=True)
              if (r.s.split()[-1], r.t.split()[-1]) in (ends, ends[::-1])]
    p2, model = run_probe2(text)
    assert bonds_across_symmetry(model) == 1
    assert bonded_pair(p2) == [] and clashes(contacts(p2), op=True) == []
    kept = []
    assert_refused('cell', text, shift=(0., 0., 0.), box=box, model_out=kept)
    assert kept[0].shift_cart() == (0, 0, 0)
    assert bonds_across_symmetry(kept[0]) == 0
    p2, model = run_probe2(text, shift=(0., 0., 0.), box=box, shift_back=True)
    assert model.shift_cart() == (0, 0, 0)
    assert bonds_across_symmetry(model) == 1
    assert bonded_pair(p2) == [] and clashes(contacts(p2), op=True) == []
  # a model given as processed, the symmetry of its restraints not that of the copies
  assert_refused('cell', f2_str, restraints_cell=box)
  p2, model = run_probe2(f2_str, restraints_cell=crystal.symmetry((30, 30, 30, 90, 90, 90), "P 1 2 1"))
  assert [(r.s, r.t, r.op) for r in clashes(contacts(p2), op=True)] == [('B ASP 1 OD2', 'A SER 1 OG', MATE)]

def exercise_restraints_made_in_a_box():
  """Restraints made while the model was in a P 1 box of 45 A keep their bonds when the
  model is shifted back: model and restraints then both report the crystal, and the
  bond across symmetry is missing. Given as processed with copies, such a model (it
  reports a shift, also a shift of zero) gets its restraints made again."""
  for text, ends in ((cys_str, ('SG', 'SG')), (cyclic_str, ('N', 'C'))):
    for first_shift in ((0., 0., 0.), (10., 20., 30.)):
      for fresh in (True, False):
        kept = []
        p2, model = run_probe2(text, processed_in_box=(first_shift, fresh), model_out=kept)
        case = (ends, first_shift, fresh)
        assert model.shift_cart() == (0, 0, 0), case
        assert model.get_restraints_manager() is not kept[1], case
        assert bonds_across_symmetry(model) == 1, case
        recs = contacts(p2)
        assert len(p2.getSymmetryCopyOf()) > 0, case
        bonded = [(r.s, r.t, r.op, r.types) for r in find(recs, op=True)
                  if (r.s.split()[-1], r.t.split()[-1]) in (ends, ends[::-1])]
        assert bonded == [], (case, bonded)
        found = clashes(recs, op=True)
        assert found == [], (case, [(r.s, r.t, r.op, r.types) for r in found])
  # a model that never carried a shift is taken as processed: its restraints are those
  # it came with
  for text in (cys_str, cyclic_str, f2_str):
    kept = []
    p2, model = run_probe2(text, processed=True, model_out=kept)
    assert model.shift_cart() is None
    assert model.get_restraints_manager() is kept[1]
    assert len(p2.getSymmetryCopyOf()) > 0
    assert clashes(contacts(p2), op=True) == [] or text is f2_str
    assert bonds_across_symmetry(model) == (0 if text is f2_str else 1)
  # without copies a model that reports a shift is taken as processed too, as before
  kept = []
  p2, model = run_probe2(cys_str, copies=False, processed_in_box=((0., 0., 0.), True), model_out=kept)
  assert model.shift_cart() == (0, 0, 0) and model.get_restraints_manager() is kept[1]

def exercise_two_images_of_one_atom():
  """P 1, a = 5.2: CB of chain B at x = 7.8 has images at 2.6 and -2.6, both 2.6 A from
  CB of chain A at 0."""
  text = ("CRYST1    5.200   30.000   30.000  90.00  90.00  90.00 P 1\n" +
    atom_line(1, " CB", "ALA", "A", (0, 5, 0), "C") + "TER\n" +
    atom_line(2, " CB", "ALA", "B", (7.8, 5, 0), "C") + "TER\nEND\n")
  p2, model = run_probe2(text)
  recs = contacts(p2)
  for s, t, operators in (('A ALA 1 CB', 'B ALA 1 CB', ['x-1,y,z', 'x-2,y,z']),
                          ('B ALA 1 CB', 'A ALA 1 CB', ['x+1,y,z', 'x+2,y,z'])):
    found = clashes(recs, s=s, t=t)
    assert sorted(r.op for r in found) == operators, [(r.s, r.t, r.op, r.types) for r in recs]
    assert found[0].target.memory_id() != found[1].target.memory_id()
    assert found[0].target.i_seq != found[1].target.i_seq
    assert found[0].original.i_seq == found[1].original.i_seq
    for r in found:
      assert approx_equal(r.types['bo'], -0.78, eps=0.02)
  assert find(recs, op=None) == []

def exercise_atom_next_to_its_own_copy():
  """Cl 1.0 A from the twofold: 2.0 A from its own mate."""
  text = with_atoms(f1_str, atom_line(31, "CL", " CL", "C", (15, 20, 16), "CL", "HETATM"))
  p2, model = run_probe2(text)
  recs = contacts(p2)
  found = clashes(recs, s='C CL 1 CL', t='C CL 1 CL')
  assert len(found) == 1 and found[0].op == MATE, [(r.s, r.t, r.op, r.types) for r in recs if r.op]
  assert approx_equal(found[0].types['bo'], -1.331, eps=0.01)
  assert found[0].original.memory_id() == found[0].source.memory_id()
  assert found[0].target.memory_id() != found[0].source.memory_id()

def exercise_special_position():
  """A sulfate with S on the twofold (x = 15, z = 15) and two of its O in the model: the
  copy of S coincides with S and is not made; the copies of the O are bonded to S."""
  s = 1.48 * (2. / 3.) ** 0.5
  c = 1.48 / 3. ** 0.5
  text = with_atoms(f1_str,
    atom_line(31, "S", "SO4", "D", (15, 10, 15), "S", "HETATM", occ=0.5),
    atom_line(32, "O1", "SO4", "D", (15 + s, 10 + c, 15), "O", "HETATM"),
    atom_line(33, "O2", "SO4", "D", (15, 10 - c, 15 + s), "O", "HETATM"))
  p2, model = run_probe2(text)
  recs = contacts(p2)
  copied = sorted(label(o) for o, rt in p2.getSymmetryCopyOf().values() if label(o).startswith('D '))
  assert copied == ['D SO4 1 O1', 'D SO4 1 O2'], copied
  found = find(recs, s='D SO4 1 S', t='D SO4 1 S')
  assert found == [], [(r.s, r.t, r.op, r.types) for r in found]
  # S against the copies of its O, and O against the copy of the other O (neighbours
  # through S): no contact
  found = [r for r in find(recs, op=True) if r.s.startswith('D ') and r.t.startswith('D ')]
  assert found == [], [(r.s, r.t, r.op, r.types) for r in found]

def exercise_ion_of_a_mate():
  """Zn 1.6 A from the mate of Asp OD1: ionic bond, no clash, from either side."""
  text = with_atoms(f1_str, atom_line(40, "ZN", " ZN", "Z", (23.854, 21.336, 14.940), "ZN", "HETATM"))
  p2, model = run_probe2(text)
  recs = contacts(p2)
  zn = [a for a in model.get_atoms() if label(a) == 'Z ZN 1 ZN'][0]
  mates_of_od1 = [c for c, (o, rt) in p2.getSymmetryCopyOf().items() if label(o) == 'B ASP 1 OD1']
  assert len(mates_of_od1) == 1
  assert approx_equal(zn.distance(mates_of_od1[0]), 1.6, eps=0.05)
  for s, t in (('B ASP 1 OD1', 'Z ZN 1 ZN'), ('Z ZN 1 ZN', 'B ASP 1 OD1')):
    found = find(recs, s=s, t=t, op=True)
    assert found == [], [(r.s, r.t, r.op, r.types) for r in found]
  assert clashes(recs, op=True) == []

def without_element_columns(text):
  return "".join((l[:76].rstrip() if l.startswith(("ATOM", "HETATM")) else l) + "\n"
                 for l in text.splitlines())

def exercise_copies_made_before_the_processing():
  """A Zn 2.0 A along z from Asp OD2 of the mate, the copies made before run() processes
  the model (as run_probe2() makes them). With and without element columns in the input: a
  copy has the element and the charge of its original, the Zn of the mate is an ion,
  and there is no contact between the Zn and the Asp across symmetry. The records are
  the same in the two runs."""
  text = with_atoms(f1_str, atom_line(40, "ZN", " ZN", "Z", (22.446, 24.272, 18.681), "ZN", "HETATM"))
  digests = []
  for t in (text, without_element_columns(text)):
    p2, model = run_probe2(t)
    copy_of = p2.getSymmetryCopyOf()
    zn = [a for a in model.get_atoms() if label(a) == 'Z ZN 1 ZN'][0]
    mates_of_od2 = [c for c, (o, rt) in copy_of.items() if label(o) == 'B ASP 1 OD2']
    assert len(mates_of_od2) == 1 and approx_equal(zn.distance(mates_of_od2[0]), 2.0, eps=0.01)
    assert len([c for c, (o, rt) in copy_of.items() if label(o) == 'Z ZN 1 ZN']) == 1
    for c, (o, rt) in copy_of.items():
      assert o.element.strip() != '', label(o)
      assert (c.element, c.charge) == (o.element, o.charge), (label(o), c.element, o.element)
    recs = contacts(p2)
    found = [(r.s, r.t, r.op, r.types) for r in find(recs, op=True)
             if 'ZN' in (r.s.split()[-1], r.t.split()[-1]) and 'ASP' in r.s + r.t]
    assert found == [], found
    assert clashes(recs, op=True) == []
    digests.append(digest(recs))
  assert_digest(recs, digests[0])

# a water whose mate under MATE sits 2.8 A from N of Asp B along N-H1 and 2.9 A from OXT
WATER_MATE = (4.867, 18.238, 11.743)
WATER = (30 - WATER_MATE[0], WATER_MATE[1], 30 - WATER_MATE[2])

def exercise_water_of_a_mate():
  """A water without Hydrogens as a mate of Asp B: its copy accepts from H1 and the
  Phantom Hydrogen on the copy donates to OXT, with the gaps the same water gives as an
  atom of the model at that place. Water with the copy of a water is not scored."""
  def water(xyz):
    return with_atoms(f1_str, atom_line(31, "O", "HOH", "W", xyz, "O", "HETATM"))
  # the water of the model at the place of the mate: what a water gives there
  p2, model = run_probe2(water(WATER_MATE), copies=False)
  recs = contacts(p2)
  accepts = find(recs, s='B ASP 1 H1', t='W HOH 1 O', kind='hb')
  donates = [r for r in find(recs, s='B ASP 1 OXT', kind='hb') if r.t.startswith('W HOH 1 H')]
  assert len(accepts) == 1 and len(donates) == 1, [(r.s, r.t, r.op, r.types) for r in recs]
  # the water as a mate: its copy accepts from H1, and the Phantom Hydrogen on the copy
  # donates to OXT, with the same gaps
  p2, model = run_probe2(water(WATER))
  recs = contacts(p2)
  found = find(recs, s='B ASP 1 H1', t='W HOH 1 O', kind='hb')
  assert len(found) == 1 and found[0].op == MATE and not found[0].phantom, \
    [(r.s, r.t, r.op, r.types) for r in recs if r.op]
  assert approx_equal(found[0].types['hb'], accepts[0].types['hb'], eps=2.e-3)
  found = [r for r in find(recs, s='B ASP 1 OXT', t='W HOH 1 O', kind='hb') if r.phantom]
  assert len(found) == 1 and found[0].op == MATE, [(r.s, r.t, r.op, r.types) for r in recs if r.op]
  assert approx_equal(found[0].types['hb'], donates[0].types['hb'], eps=2.e-3)
  assert label(found[0].original) == 'W HOH 1 O'
  assert clashes(recs, op=True) == []
  # a water 0.9 A from the twofold, 1.8 A from its own mate: water with water is not
  # scored, with a mate as inside a model
  p2w, model = run_probe2(water((15.9, 10, 15)))
  assert len([o for o, rt in p2w.getSymmetryCopyOf().values() if label(o) == 'W HOH 1 O']) >= 1
  found = [r for r in find(contacts(p2w), op=True) if r.s.startswith('W ') and r.t.startswith('W ')]
  assert found == [], [(r.s, r.t, r.op, r.types) for r in found]
  # the water of the model has its own Phantom Hydrogens too, towards the mate of OXT
  found = [r for r in find(recs, t='B ASP 1 OXT', kind='hb', op=MATE) if r.s.startswith('W HOH 1 H')]
  assert len(found) == 1, [(r.s, r.t, r.op, r.types) for r in recs if r.op]

def exercise_surface_and_count_atoms():
  """The approaches without targets, on f1_str with a water whose mate is next to Asp B.
  surface on chain B, the water kept but not selected: its copy is there and blocks
  dots, and gets no Phantom Hydrogen. With the water selected its copy gets one, and so
  does the water of the model (towards OXT of the mate): count_atoms counts that one, a
  copy never."""
  text = with_atoms(f1_str, atom_line(31, "O", "HOH", "W", WATER, "O", "HETATM"))
  def run(approach, selection, copies=True):
    p2, model, dots, out = run_probe2(text, copies=copies, records=False, fmt="raw",
      args=("approach=" + approach, "source_selection=" + selection))
    copy_of = p2.getSymmetryCopyOf()
    waters = [c for c, (o, rt) in copy_of.items() if label(o) == 'W HOH 1 O']
    return group_args(dots=n_dots(dots), out=out.strip(),
      water_copies=len([c for c in waters if not c.element_is_hydrogen()]),
      phantoms_on_copies=len([c for c in waters if c.element_is_hydrogen()]))
  off = run("surface", "'chain B'", copies=False)
  on = run("surface", "'chain B'")
  assert (off.water_copies, on.water_copies) == (0, 1)
  assert on.phantoms_on_copies == 0
  assert (off.dots, on.dots) == (1599, 1485), (off.dots, on.dots)
  for selection in ("all", "water"):
    assert run("surface", selection).phantoms_on_copies == 1
  # count_atoms: (atoms selected without copies, with copies, Phantom Hydrogens on copies)
  for selection, expected in (("'chain B'", (15, 15, 0)), ("all", (30, 31, 1)), ("water", (1, 2, 1))):
    off = run("count_atoms", selection, copies=False)
    on = run("count_atoms", selection)
    assert (off.out, on.out, on.phantoms_on_copies) == ("atoms selected: %d" % expected[0],
      "atoms selected: %d" % expected[1], expected[2]), (selection, off.out, on.out, on.phantoms_on_copies)
    assert (off.dots, on.dots) == (0, 0)

def copies_named(text, selection, atom):
  """Names of the copies that map to atom in getSymmetryCopyOf(), after surface with
  copies on the atoms of selection alone (keep_unselected_atoms=False)."""
  p2, model, dots, out = run_probe2(text, records=False, fmt="raw",
    args=("approach=surface", "keep_unselected_atoms=False", "source_selection='%s'" % selection))
  return sorted(c.name.strip() for c, (o, rt) in p2.getSymmetryCopyOf().items() if label(o) == atom)

def exercise_no_phantom_on_another_oxygen():
  """Ser OG selected without its CB and HG: an oxygen with no bonded neighbour that is
  not in a water. Its copy gets no Phantom Hydrogen."""
  names = copies_named(f1_str, "chain B or name OG", 'A SER 1 OG')
  assert names == ['OG'], names

def exercise_no_phantom_on_water_hydrogen():
  """H1 of a water selected without its O: a water atom with no bonded neighbour that
  is not an oxygen. Its copy gets no Phantom Hydrogen."""
  text = with_atoms(f1_str, atom_line(31, " O", "HOH", "W", WATER, "O", "HETATM"),
    atom_line(32, " H1", "HOH", "W", (WATER[0] - 0.96, WATER[1], WATER[2]), "H", "HETATM"))
  names = copies_named(text, "chain B or (chain W and name H1)", 'W HOH 1 H1')
  assert names == ['H1'], names

def exercise_alternate_conformations():
  """Asp as conformers A (where it clashes) and B (3 A away); Ser without letter."""
  alt1 = split_chain(f2_str, 'B', (-3, 0, 0))
  p2, model = run_probe2(alt1)
  recs = contacts(p2)
  found = clashes(recs, s='B AASP 1 OD2', t='A SER 1 OG')
  assert len(found) == 1 and found[0].op == MATE, [(r.s, r.t, r.op, r.types) for r in recs if r.op]
  found = find(recs, s='A SER 1 HG', t='B AASP 1 OD2', kind='hb')
  assert len(found) == 1 and found[0].op == MATE
  assert found[0].target.parent().altloc == 'A'       # the copy keeps its letter
  # Ser split as well, both conformers at the same place: A with the copy of A as
  # before; B and the copy of A do not see each other (today's rule for two letters)
  alt2 = split_chain(alt1, 'A', (0, 0, 0))
  p2, model = run_probe2(alt2)
  recs = contacts(p2)
  found = clashes(recs, s='B AASP 1 OD2', t='A ASER 1 OG')
  assert len(found) == 1 and found[0].op == MATE, [(r.s, r.t, r.op, r.types) for r in recs if r.op]
  assert len(find(recs, s='A ASER 1 HG', t='B AASP 1 OD2', kind='hb')) == 1
  crossed = [r for r in find(recs, op=True)
    if (r.s.startswith('A BSER') and r.t.startswith('B AASP')) or
       (r.s.startswith('B AASP') and r.t.startswith('A BSER'))]
  assert crossed == [], [(r.s, r.t, r.op, r.types) for r in crossed]

def exercise_two_models():
  """With copies probe2 takes a model with one MODEL: two MODELs stop with a Sorry, in
  every approach and whatever the selections say."""
  text = ensemble(f2_str.splitlines()[0], [f2_str] * 2)
  for approach in ("self", "once", "both", "surface", "count_atoms"):
    for selection in ("all", "model 1", "MODEL 2", "not chain model"):
      args = ("approach=" + approach, "source_selection=" + selection)
      if approach in ("once", "both"):
        args = args + ("target_selection=all",)
      assert_refused('one MODEL', text, args=args, records=False)
      if approach in ("self", "once", "both"):
        assert_refused('one MODEL', text, args=args)
  # two different MODELs (f1_str, f2_str)
  assert_refused('one MODEL', ensemble(f2_str.splitlines()[0], [f1_str, f2_str]))

def exercise_program_run_twice():
  """One Program, run again and again: with copies, with a selection that matches
  nothing, without copies, with copies."""
  def plain(recs):
    return sorted((r.s, r.t, r.op or '', sorted(r.dots.items()),
      sorted((k, round(v, 4)) for k, v in r.types.items())) for r in recs)
  water = with_atoms(f1_str, atom_line(31, "O", "HOH", "W", WATER, "O", "HETATM"))
  for text, expected in ((f2_str, F2_NO_COPIES), (water, None)):
    p2, model = run_probe2(text)
    copies = p2._symmetryCopies
    first = plain(contacts(p2))
    n_copies = len(p2.getSymmetryCopyOf())
    assert len(find(contacts(p2), op=True)) > 0 and n_copies > 0
    p2.run()
    assert plain(contacts(p2)) == first
    assert len(p2.getSymmetryCopyOf()) == n_copies
    p2.params.source_selection = "chain Z"
    dots, out = p2.run()
    assert contacts(p2) == [] and n_dots(dots) == 0
    p2.params.source_selection = "all"
    p2.overrideSymmetryCopies(None)
    p2.run()
    fresh, m = run_probe2(text, copies=False)
    assert plain(contacts(p2)) == plain(contacts(fresh))
    if expected is not None:
      assert_digest(contacts(p2), expected)
    assert p2.getSymmetryCopyOf() == {} and p2.getContactRecordCopies() == [{}]
    assert max(a.i_seq for a in p2._atomClasses) < model.get_number_of_atoms() + 4
    p2.overrideSymmetryCopies(copies)
    p2.run()
    assert plain(contacts(p2)) == first
    assert len(p2.getSymmetryCopyOf()) == n_copies
  # the dots that run() returns
  p2, model, dots = run_probe2(f2_str, records=False)
  n = n_dots(dots)
  assert n > 0 and n_dots(p2.run()[0]) == n
  # a selection that matches nothing on a fresh Program
  p2, model, dots = run_probe2(f2_str, args=("approach=self", "source_selection=chain Z"), records=False)
  assert n_dots(dots) == 0

def exercise_shifted_model():
  """A model that carries a shift. A shift of zero is no shift: the clash with the mate
  is found. A shift that is there is refused with copies; without copies the shifted
  model is scored as before."""
  box = crystal.symmetry((45, 45, 45, 90, 90, 90), "P 1")
  def mate_clashes(**kw):
    p2, model = run_probe2(f2_str, **kw)
    return [(r.s, r.t, r.op) for r in clashes(contacts(p2), op=True)], model
  expected = [('B ASP 1 OD2', 'A SER 1 OG', MATE)]
  # a shift of zero is no shift: set on a fresh model, or left after shifting back
  found, model = mate_clashes()
  assert found == expected and model.shift_cart() is None
  found, model = mate_clashes(zero_shift=True)
  assert found == expected and model.shift_cart() == (0, 0, 0), (found, model.shift_cart())
  found, model = mate_clashes(shift=(10., 20., 30.), box=box, shift_back=True)
  assert found == expected and model.shift_cart() == (0, 0, 0), (found, model.shift_cart())
  # a shift that is there is refused: the operators and the bonds across symmetry
  # belong to the frame of the cell
  for b in (None, box):
    assert_refused('shift', f2_str, shift=(10., 20., 30.), box=b)
  # without copies a shifted model is scored as before
  p2, model = run_probe2(f2_str, copies=False, shift=(10., 20., 30.))
  assert_digest(contacts(p2), F2_NO_COPIES)

def exercise_copies_of_another_cell():
  """Copies made for another cell than the one of the restraints are refused: the cell
  of the crystal for a model in a box, a cell that is a little off, another angle,
  another space group. The copies of the model's own cell are taken."""
  # the model in a P 1 box of 45 A, without a shift (as after a rebuild of a boxed
  # model), with the copies of the crystal: refused
  boxed = "CRYST1   45.000   45.000   45.000  90.00  90.00  90.00 P 1\n" + \
    "".join(l + "\n" for l in f2_str.splitlines()[1:])
  assert_refused('cell', boxed, copies_from=f2_str)
  # the copies of the box itself: none are near, nothing to refuse
  p2, model = run_probe2(boxed)
  assert p2.getSymmetryCopyOf() == {}
  # the model in its cell of 30 A, the copies made for a cell that is a little off: with
  # 30.25 A the clash with the mate would be gone, with 29.75 A there would be two
  def cell(a, c, space_group="P 1 2 1"):
    return crystal.symmetry((a, 30, c, 90, 90, 90), space_group)
  p2, model = run_probe2(f2_str, copies_cell=cell(30, 30))
  found = clashes(contacts(p2), op=True)
  assert [(r.s, r.t, r.op) for r in found] == [('B ASP 1 OD2', 'A SER 1 OG', MATE)], found
  assert approx_equal(found[0].types['bo'], -0.618, eps=2.e-3)
  for a, c in ((30.25, 30.25), (29.75, 29.75), (45, 45), (30.001, 30)):
    assert_refused('cell', f2_str, copies_cell=cell(a, c))
  # the angle, and the space group with the same cell
  assert_refused('cell', f2_str, copies_cell=crystal.symmetry((30, 30, 30, 90, 90.01, 90), "P 1 2 1"))
  assert_refused('cell', f2_str, copies_cell=cell(30, 30, "P 1"))

def ensemble(cell, texts):
  out = [cell]
  for i, text in enumerate(texts):
    out.append("MODEL     %4d" % (i + 1))
    out += [l for l in text.splitlines() if l.startswith(("ATOM", "HETATM", "TER"))]
    out.append("ENDMDL")
  return "\n".join(out) + "\nEND\n"

def exercise_waters_of_two_models():
  """P 1, a = 30. MODEL 1: water A at x = 1.4, and water B at x = 29.4, 2.2 A higher in z,
  whose image under x-1,y,z is 3.0 A from A. MODEL 2: water B at x = 29.4 at the
  height of A: its image is 2.0 A from A, but they are never there together.
  (CB of chain Q is there for MODEL 2 to have the copy.) Read from the raw indices."""
  cell = "CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1"
  def water(chain, xyz):
    return atom_line(1, " O", "HOH", chain, xyz, "O", "HETATM") + "TER\n"
  model_1 = water("A", (1.4, 10, 10)) + water("B", (29.4, 10, 12.2))
  model_2 = water("B", (29.4, 10, 10)) + atom_line(2, " CB", "ALA", "Q", (1.2, 11.2, 10), "C") + "TER\n"
  def raw(text, mode):
    p2, model = run_probe2(text, args=("approach=" + mode, "source_selection=chain A",
      "target_selection=chain B", "include_water_water=True"))
    real = {a.i_seq: a for a in model.get_atoms()}
    out = []
    n_types = probeExt.ContactDB_N_TYPES
    assert len(p2.getContactRecordCopies()) == len(p2._contactRecords)
    for (db, sources), copies in zip(p2._contactRecords, p2.getContactRecordCopies()):
      by_i_seq = {a.i_seq: a for a in sources}
      pairs = db.pairs()
      for k in range(len(pairs[0])):
        s = by_i_seq[pairs[0][k]]
        if s.element_is_hydrogen(): continue          # Phantom Hydrogens: see the next exercise
        t = copies.get(pairs[1][k])
        op = None
        if t is not None:
          t, rt = p2.getSymmetryCopyOf()[t]
          op = rt.as_xyz()
        else:
          t = real.get(pairs[1][k])
          if t is None: continue
        out.append((model_id(s), label(s), model_id(t), label(t), op,
          tuple(pairs[3][k * n_types:(k + 1) * n_types])))
    return sorted(out)
  for mode in ("once", "both"):
    # the two MODELs in one run are refused: water A would get a contact with the copy
    # of water B of MODEL 2
    assert_refused('one MODEL', ensemble(cell, [model_1, model_2]), args=("approach=" + mode,
      "source_selection=chain A", "target_selection=chain B", "include_water_water=True"))
    # one MODEL per run
    alone = raw(ensemble(cell, [model_1]), mode)
    assert ('1', 'A HOH 1 O', '1', 'B HOH 1 O', 'x-1,y,z') in [r[:5] for r in alone], alone
    if mode == "both":
      assert ('1', 'B HOH 1 O', '1', 'A HOH 1 O', 'x+1,y,z') in [r[:5] for r in alone], alone
    # MODEL 2: water B has no partner
    assert raw(ensemble(cell, [model_2]), mode) == []

def exercise_phantoms_of_two_models():
  """Two MODELs (f1_str), each with a water without Hydrogens, chain W in MODEL 1 and X
  in MODEL 2: the Phantom Hydrogens of the two can have the same i_seq."""
  def text(xyz):
    return ensemble(f1_str.splitlines()[0], [
      with_atoms(f1_str, atom_line(31, "O", "HOH", chain, xyz, "O", "HETATM")) for chain in "WX"])
  # with copies the two MODELs are refused, the partner (Asp OXT) being the copy or in the model
  for xyz in (WATER, WATER_MATE):
    assert_refused('one MODEL', text(xyz))
  # without copies, the partner in the model
  p2, model = run_probe2(text(WATER_MATE), copies=False)
  assert len(p2._contactRecords) == 2
  recs = contacts(p2)
  for call, chain in ((0, 'W'), (1, 'X')):
    mine = [r for r in find(recs, call=call) if r.s[0] in 'WX' or r.t[0] in 'WX']
    assert set(r.model for r in mine) == set([str(call + 1)]), call
    assert set((r.s[0] if r.s[0] in 'WX' else r.t[0]) for r in mine) == set(chain), call
    # the Phantom Hydrogen of the water donates to OXT, from either end of the record
    donor = [r for r in find(mine, t='B ASP 1 OXT', kind='hb', op=None) if r.s.startswith(chain + ' HOH 1 H')]
    assert len(donor) == 1, (call, [(r.s, r.t, r.op) for r in mine])
    assert model_id(donor[0].source) == str(call + 1)
    back = [r for r in find(mine, s='B ASP 1 OXT', kind='hb', op=None) if r.t.startswith(chain + ' HOH 1 H')]
    assert len(back) == 1, (call, [(r.s, r.t, r.op) for r in mine])
    assert model_id(back[0].target) == str(call + 1)
    assert back[0].target.memory_id() == donor[0].source.memory_id()

  # once on the two MODELs with copies is refused
  assert_refused('one MODEL', text(WATER_MATE), args=("approach=once", "source_selection=not water",
    "target_selection=all"))

def exercise_ignored_water_hydrogen():
  """A water with one explicit H that points at Asp OXT, in the model and as a mate. With
  occupancy below 0.25 or B above 80 the H is ignored, and so is its copy."""
  def unit(v):
    n = sum(x * x for x in v) ** 0.5
    return [x / n for x in v]
  oxt = [float(l[30 + 8 * k:38 + 8 * k]) for l in f1_str.splitlines()
         if l.startswith("ATOM") and l[12:16].strip() == "OXT" and l[21] == "B" for k in range(3)]
  d = unit([oxt[k] - WATER_MATE[k] for k in range(3)])
  h_mate = [WATER_MATE[k] + 0.84 * d[k] for k in range(3)]
  def water(as_mate, occ, b):
    def site(xyz):
      return (30 - xyz[0], xyz[1], 30 - xyz[2]) if as_mate else tuple(xyz)
    h = atom_line(32, " H1", "HOH", "W", site(h_mate), "H", "HETATM", occ=occ)
    return with_atoms(f1_str, atom_line(31, " O", "HOH", "W", site(WATER_MATE), "O", "HETATM"),
      h[:60] + "%6.2f" % b + h[66:])
  for occ, b, seen in ((1.0, 20., True), (0.2, 20., False), (1.0, 95., False)):
    gaps = []
    for as_mate in (False, True):
      p2, model = run_probe2(water(as_mate, occ, b), copies=as_mate)
      found = find(contacts(p2), s='B ASP 1 OXT', t='W HOH 1 H1', kind='hb')
      assert len(found) == (1 if seen else 0), (occ, b, as_mate, [(r.op, r.types) for r in found])
      if seen:
        assert found[0].op == (MATE if as_mate else None)
        gaps.append(found[0].types['hb'])
    if seen:
      assert approx_equal(gaps[0], gaps[1], eps=2.e-3)

def exercise_once_and_both():
  """The approaches once and both, and self on one chain: the copy of a target is a
  target, the copy of a source is not, and a copy is there only when its original is."""
  a_to_b = ["approach=once", "source_selection='chain A'", "target_selection='chain B'"]
  b_to_a = ["approach=once", "source_selection='chain B'", "target_selection='chain A'"]
  both = ["approach=both", "source_selection='chain A'", "target_selection='chain B'"]
  # once: the copy of a target is a target, the copy of a source is not
  p2, model = run_probe2(f2_str, args=a_to_b)
  recs = contacts(p2)
  assert len(find(recs, s='A SER 1 HG', t='B ASP 1 OD2', op=MATE, kind='hb')) == 1
  assert [r for r in recs if not r.s.startswith('A ') or not r.t.startswith('B ')] == []
  assert clashes(recs) == []
  p2, model = run_probe2(f2_str, args=b_to_a)
  recs = contacts(p2)
  assert [(r.s, r.t, r.op) for r in clashes(recs)] == [('B ASP 1 OD2', 'A SER 1 OG', MATE)]
  assert [r for r in recs if not r.s.startswith('B ') or not r.t.startswith('A ')] == []
  # both: one call per direction (contacts() checks that no source is a copy)
  p2, model = run_probe2(f2_str, args=both)
  assert len(p2._contactRecords) == 2
  recs = contacts(p2)
  assert len(find(recs, call=0, s='A SER 1 HG', t='B ASP 1 OD2', op=MATE, kind='hb')) == 1
  assert [(r.call, r.s, r.t, r.op) for r in clashes(recs)] == [(1, 'B ASP 1 OD2', 'A SER 1 OG', MATE)]
  # self on chain A alone: the copy of chain B is there (it is kept) but is no target
  p2, model = run_probe2(f2_str, args=["approach=self", "source_selection='chain A'"])
  assert len(p2.getSymmetryCopyOf()) == 29
  assert find(contacts(p2), op=True) == []
  # self on chain B alone, the atoms of chain A not kept: a copy is there only when its
  # original is
  p2, model = run_probe2(f2_str, args=["approach=self", "source_selection='chain B'",
    "keep_unselected_atoms=False"])
  assert len(p2.getSymmetryCopyOf()) > 0
  assert set(label(o)[0] for o, rt in p2.getSymmetryCopyOf().values()) == set('B')

def exercise_chain_of_a_mate():
  """P 1, a = 2.8: CA is 2.8 A from its own images. Without main chain against main chain
  of the same chain, a mate of chain A still counts: it is another chain."""
  text = ("CRYST1    2.800   30.000   30.000  90.00  90.00  90.00 P 1\n" +
    atom_line(1, " CA", "ALA", "A", (0, 5, 0), "C") + "TER\nEND\n")
  for extra in ([], ["include_mainchain_mainchain=False"]):
    p2, model = run_probe2(text, args=list(SELF) + extra)
    found = clashes(contacts(p2), s='A ALA 1 CA', t='A ALA 1 CA')
    assert sorted(r.op for r in found) == ['x+1,y,z', 'x-1,y,z'], (extra, [(r.s, r.t, r.op, r.types) for r in contacts(p2)])

def exercise_dots():
  """The dots that run() returns without contact records: a copy is the target, and the
  main chain / side chain class of the dot is that of the original."""
  def dots_to_copies(text, **kw):
    p2, model, dots = run_probe2(text, records=False, **kw)
    copy_of = p2.getSymmetryCopyOf()
    out = {}
    for by_type in dots.values():
      for dot_list in by_type.values():
        for d in dot_list:
          assert d.src not in copy_of
          if d.target in copy_of:
            out.setdefault((label(d.src), label(copy_of[d.target][0])), set()).add(d.ptmaster)
    return out
  found = dots_to_copies(f2_str)
  assert found[('B ASP 1 OD2', 'A SER 1 OG')] == set('S'), found      # side chain, side chain
  assert dots_to_copies(f2_str, copies=False) == {}
  text = ("CRYST1    2.800   30.000   30.000  90.00  90.00  90.00 P 1\n" +
    atom_line(1, " CA", "ALA", "A", (0, 5, 0), "C") + "TER\nEND\n")
  found = dots_to_copies(text)
  assert found[('A ALA 1 CA', 'A ALA 1 CA')] == set('M'), found       # main chain, main chain
  # a HETATM residue as the mate: no class
  found = dots_to_copies(cyclic_str)
  assert found[('A PRO 1 HD3', 'A DAR 5 HA')] == set(' '), sorted(found.items())

def exercise_model_number():
  """One MODEL with a number: its copies are in that MODEL."""
  body = "\n".join(l for l in f2_str.splitlines() if l.startswith(("ATOM", "TER")))
  text = f2_str.splitlines()[0] + "\nMODEL        7\n" + body + "\nENDMDL\nEND\n"
  for args in (SELF, ("approach=self", "source_selection=model 7")):
    p2, model = run_probe2(text, args=args)
    assert len(p2._contactRecords) == 1
    found = clashes(contacts(p2), op=True)
    assert [(r.s, r.t, r.op) for r in found] == [('B ASP 1 OD2', 'A SER 1 OG', MATE)], found
    # the dots returned are the lines of the raw output, the JSON is one document; both
    # are those of the same model without a MODEL record
    p2, model, dots, raw = run_probe2(text, args=args, records=False, fmt="raw")
    assert len(p2.getSymmetryCopyOf()) == 29
    assert n_dots(dots) == len(raw.splitlines()) and n_dots(dots) > 200, (n_dots(dots), len(raw.splitlines()))
    p2, model, dots_plain, raw_plain = run_probe2(f2_str, records=False, fmt="raw")
    assert n_dots(dots_plain) == n_dots(dots)
    assert raw == raw_plain
    p2, model, dots, doc = run_probe2(text, args=args, records=False, fmt="json")
    p2, model, dots_plain, doc_plain = run_probe2(f2_str, records=False, fmt="json")
    assert n_dots(dots) == n_dots(dots_plain) == len(raw.splitlines())
    assert json.loads(doc) == json.loads(doc_plain)
    assert len(json.loads(doc)["flat_results"]) == len(raw.splitlines())

# {type: (records, sum of gaps)} of probe2 without copies, taken on c702bff44a
F2_NO_COPIES = {'cc': (9, 0.3788), 'hb': (2, -0.2414), 'so': (2, -0.7262), 'wc': (5, 1.4247)}
CYCLIC_NO_COPIES = {'cc': (40, 4.5503), 'hb': (6, -2.7798), 'so': (14, -1.7476), 'wc': (66, 21.2707)}
WATER_NO_COPIES = {'cc': (8, 0.4722), 'hb': (6, -2.0537), 'so': (2, -0.7262), 'wc': (4, 1.1112)}

def exercise_no_copies():
  """A caller that gives no copies, or None, gets the records of before."""
  for text, expected in ((f2_str, F2_NO_COPIES), (cyclic_str, CYCLIC_NO_COPIES),
      (with_atoms(f1_str, atom_line(31, "O", "HOH", "W", WATER_MATE, "O", "HETATM")), WATER_NO_COPIES)):
    for give_none in (False, True):
      p2, model = run_probe2(text, copies=False, give_none=give_none)
      recs = contacts(p2)
      assert_digest(recs, expected)
      assert p2.getSymmetryCopyOf() == {}
      assert p2.getContactRecordCopies() == [{}] * len(p2._contactRecords)
      assert max(a.i_seq for a in p2._atomClasses) < model.get_number_of_atoms() + 4

if __name__ == '__main__':
  exercise_clash_with_mate()
  exercise_hydrogen_bond_to_mate()
  exercise_bond_across_symmetry()
  exercise_cell_of_the_restraints()
  exercise_restraints_made_in_a_box()
  exercise_two_images_of_one_atom()
  exercise_atom_next_to_its_own_copy()
  exercise_special_position()
  exercise_ion_of_a_mate()
  exercise_copies_made_before_the_processing()
  exercise_water_of_a_mate()
  exercise_surface_and_count_atoms()
  exercise_no_phantom_on_another_oxygen()
  exercise_no_phantom_on_water_hydrogen()
  exercise_alternate_conformations()
  exercise_two_models()
  exercise_program_run_twice()
  exercise_shifted_model()
  exercise_copies_of_another_cell()
  exercise_waters_of_two_models()
  exercise_phantoms_of_two_models()
  exercise_ignored_water_hydrogen()
  exercise_once_and_both()
  exercise_chain_of_a_mate()
  exercise_dots()
  exercise_model_number()
  exercise_no_copies()
  print("OK")
