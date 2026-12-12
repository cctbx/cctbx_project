"""
Fixtures and helpers shared by tst_formal_charges,
tst_formal_charges_run and tst_formal_charges_templates.
"""
import os
import iotbx.cif
import iotbx.pdb
import mmtbx.model
from libtbx.utils import Sorry, null_out
from libtbx import group_args
from mmtbx.chemical_components import get_cif_dictionary
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.ligands import formal_charges

# ALA-ALA-ALA with NH3+ and COOH (phenix.ready_set H)
pdb_ala_ala_ala = """\
CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1      27.961   0.504   1.988  1.00  0.00           N
ATOM      2  CA  ALA A   1      29.153   0.205   2.773  1.00  0.00           C
ATOM      3  C   ALA A   1      30.420   0.562   2.003  1.00  0.00           C
ATOM      4  O   ALA A   1      30.753  -0.077   1.005  1.00  0.00           O
ATOM      5  CB  ALA A   1      29.170  -1.266   3.162  1.00  0.00           C
ATOM      6  H1  ALA A   1      27.235   0.288   2.456  1.00  0.00           H
ATOM      7  H2  ALA A   1      27.942   1.373   1.796  1.00  0.00           H
ATOM      8  H3  ALA A   1      27.977   0.034   1.233  1.00  0.00           H
ATOM      9  HA  ALA A   1      29.128   0.745   3.579  1.00  0.00           H
ATOM     10  HB1 ALA A   1      29.966  -1.454   3.683  1.00  0.00           H
ATOM     11  HB2 ALA A   1      28.383  -1.470   3.690  1.00  0.00           H
ATOM     12  HB3 ALA A   1      29.172  -1.813   2.361  1.00  0.00           H
ATOM     13  N   ALA A   2      31.123   1.587   2.474  1.00  0.00           N
ATOM     14  CA  ALA A   2      32.355   2.031   1.832  1.00  0.00           C
ATOM     15  C   ALA A   2      33.552   1.851   2.758  1.00  0.00           C
ATOM     16  O   ALA A   2      33.675   2.539   3.772  1.00  0.00           O
ATOM     17  CB  ALA A   2      32.231   3.487   1.408  1.00  0.00           C
ATOM     18  H   ALA A   2      30.901   2.042   3.170  1.00  0.00           H
ATOM     19  HA  ALA A   2      32.499   1.484   1.044  1.00  0.00           H
ATOM     20  HB1 ALA A   2      33.055   3.772   0.983  1.00  0.00           H
ATOM     21  HB2 ALA A   2      31.496   3.581   0.782  1.00  0.00           H
ATOM     22  HB3 ALA A   2      32.063   4.038   2.188  1.00  0.00           H
ATOM     23  N   ALA A   3      34.434   0.922   2.403  1.00  0.00           N
ATOM     24  CA  ALA A   3      35.624   0.650   3.202  1.00  0.00           C
ATOM     25  C   ALA A   3      36.893   0.975   2.422  1.00  0.00           C
ATOM     26  O   ALA A   3      37.227   0.298   1.450  1.00  0.00           O
ATOM     27  CB  ALA A   3      35.637  -0.806   3.646  1.00  0.00           C
ATOM     28  H   ALA A   3      34.361   0.435   1.698  1.00  0.00           H
ATOM     29  HA  ALA A   3      35.598   1.219   3.987  1.00  0.00           H
ATOM     30  HB1 ALA A   3      36.432  -0.976   4.176  1.00  0.00           H
ATOM     31  HB2 ALA A   3      34.848  -0.989   4.180  1.00  0.00           H
ATOM     32  HB3 ALA A   3      35.640  -1.382   2.866  1.00  0.00           H
ATOM     33  OXT ALA A   3      37.603   1.941   2.774  1.00  0.00           O
ATOM     34  HXT ALA A   3      38.429   2.308   2.422  1.00  0.00           H
"""


# propane without a restraint file, no H
pdb_unl = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
HETATM    1  C1  UNL A   1      20.000  20.000  20.000  1.00 20.00           C
HETATM    2  C2  UNL A   1      21.530  20.000  20.000  1.00 20.00           C
HETATM    3  C3  UNL A   1      22.103  21.419  20.000  1.00 20.00           C
"""


# CYS SG 2.4 A from a ZN, no H
pdb_cys_zn = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   CYS A  48      21.448  18.823  19.531  1.00 99.72           N
ATOM      2  CA  CYS A  48      20.658  19.965  19.081  1.00106.82           C
ATOM      3  C   CYS A  48      20.863  21.161  20.006  1.00104.36           C
ATOM      4  O   CYS A  48      21.602  21.086  20.984  1.00104.56           O
ATOM      5  OXT CYS A  48      20.269  22.234  19.764  1.00104.36           O
ATOM      6  CB  CYS A  48      19.174  19.605  19.004  1.00105.79           C
ATOM      7  SG  CYS A  48      18.302  19.694  20.580  1.00101.00           S
HETATM    8  ZN   ZN A 102      17.687  17.434  21.052  1.00 98.67          ZN
"""


def chemical_components_present():
  """False without chem_data/chemical_components, which the tests need."""
  import libtbx.load_env
  return libtbx.env.find_in_repositories(relative_path=os.path.join(
    "chem_data", "chemical_components", "a", "data_ALA.cif"),
    test=os.path.isfile) is not None


def ccd_residue(code, drop=(), charges=None):
  """PDB text of CCD entry code at ideal coordinates, without the atoms in
  drop; charges {atom name: charge column}."""
  lines = ["CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1"]
  for k, a in enumerate(get_cif_dictionary(code)["_chem_comp_atom"]):
    if a.atom_id in drop: continue
    element = a.type_symbol.strip().upper()
    name = a.atom_id.ljust(4)
    if len(a.atom_id) < 4 and len(element) == 1:
      name = (" " + a.atom_id).ljust(4)
    xyz = (a.pdbx_model_Cartn_x_ideal, a.pdbx_model_Cartn_y_ideal,
           a.pdbx_model_Cartn_z_ideal)
    if "?" in [str(v).strip() for v in xyz]:
      xyz = (a.model_Cartn_x, a.model_Cartn_y, a.model_Cartn_z)
    lines.append("HETATM%5d %s %3s A   1    %8.3f%8.3f%8.3f  1.00 20.00"
      "          %2s%2s" % ((k + 1, name, code) + tuple(float(v) for v in xyz)
      + (element, (charges or {}).get(a.atom_id, ""))))
  return "\n".join(lines) + "\n"


def ccd_residue_with_h(code, drop, added):
  """ccd_residue without drop, with an H 0.97 A from each atom of added
  {H name: (atom, atom the H points away from)}."""
  from scitbx import matrix
  lines = ccd_residue(code, drop).splitlines()
  sites = {}
  for line in lines[1:]:
    sites[line[12:16].strip()] = matrix.col((float(line[30:38]),
      float(line[38:46]), float(line[46:54])))
  for k, (name, (atom, away)) in enumerate(sorted(added.items())):
    h = sites[atom] + (sites[atom] - sites[away]).normalize() * 0.97
    lines.append("HETATM%5d %-4s %3s A   1    %8.3f%8.3f%8.3f  1.00 20.00"
      "           H" % (90 + k, " " + name, code, h[0], h[1], h[2]))
  return "\n".join(lines) + "\n"


def get_model(text, cif_text=None, stop_for_unknowns=True):
  """Processed model of PDB text, with a restraint CIF if given."""
  restraint_objects = None
  if cif_text is not None:
    restraint_objects = [("ligand.cif",
      iotbx.cif.reader(input_string=cif_text).model())]
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(lines=text.splitlines(), source_info=None),
    restraint_objects=restraint_objects, stop_for_unknowns=stop_for_unknowns,
    log=null_out())
  model.process(make_restraints=True)
  return model


def model_with_h(text):
  """Model with H placed by reduce2 (NH3+ at chain starts)."""
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(lines=text.splitlines(), source_info=None),
    log=null_out())
  placement = reduce_hydrogen.place_hydrogens(model=model,
    n_terminal_charge="all_chain_starts", exclude_water=False,
    stop_for_unknowns=False, keep_existing_H=True,
    mon_lib_srv=model.get_mon_lib_srv())
  placement.run()
  return placement.get_model()


def charges(model, **kwargs):
  """group_args(result, total, charged, open_valences): the formal_charges
  result, its total, and sorted [(name, charge)] of the charged atoms and
  [(name, bonds)] of the atoms in its open_valences."""
  result = formal_charges.run(model, **kwargs)
  atoms = model.get_hierarchy().atoms()
  return group_args(result=result, total=result.get_total_charge(),
    charged=sorted((atoms[i].name.strip(), q)
                   for i, q in result.atom_charges.items()),
    open_valences=sorted((atoms[i].name.strip(), n)
                         for i, n in result.open_valences.items()))


def i_seq_of(model, resseq, name):
  """i_seq of the atom name of residue resseq."""
  for atom in model.get_hierarchy().atoms():
    if (atom.parent().parent().resseq.strip() == str(resseq) and
        atom.name.strip() == name):
      return atom.i_seq
  raise AssertionError(f"no atom {resseq} {name}")


def assert_sorry(f, *texts):
  """Return the Sorry f() raises, asserting each of texts is in it."""
  try:
    f()
  except Sorry as e:
    for text in texts:
      assert text in str(e), (text, str(e))
    return e
  raise AssertionError("no Sorry")

