"""
Fixtures and helpers shared by tst_formal_charges, tst_formal_charges_run and
tst_formal_charges_templates.
"""
import os
import iotbx.cif
import iotbx.pdb
import mmtbx.model
from libtbx.utils import Sorry, null_out
from libtbx import group_args
from mmtbx.chemical_components import get_cif_dictionary
from mmtbx.hydrogens import reduce_hydrogen
from mmtbx.ligands import formal_charges, formal_charges_templates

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


# CYS at the 2-fold axis of P2: SG 2.04 A from its own symmetry copy
pdb_cys_symmetry = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1 2 1
ATOM      1  N   CYS A   1       2.855   6.761  -1.701  1.00 20.00           N
ATOM      2  CA  CYS A   1       3.344   6.394  -0.365  1.00 20.00           C
ATOM      3  C   CYS A   1       4.851   6.394  -0.367  1.00 20.00           C
ATOM      4  O   CYS A   1       5.454   6.129  -1.378  1.00 20.00           O
ATOM      5  CB  CYS A   1       2.834   5.000   0.000  1.00 20.00           C
ATOM      6  SG  CYS A   1       1.020   5.000   0.000  1.00 20.00           S
ATOM      7  OXT CYS A   1       5.523   6.689   0.758  1.00 20.00           O
ATOM      8  H   CYS A   1       3.213   6.068  -2.341  1.00 20.00           H
ATOM      9  H2  CYS A   1       1.852   6.647  -1.683  1.00 20.00           H
ATOM     10  HA  CYS A   1       2.981   7.117   0.365  1.00 20.00           H
ATOM     11  HB2 CYS A   1       3.197   4.277  -0.731  1.00 20.00           H
ATOM     12  HB3 CYS A   1       3.198   4.729   0.991  1.00 20.00           H
ATOM     13  HG  CYS A   1       0.786   3.720   0.336  1.00 20.00           H
ATOM     14  HXT CYS A   1       6.489   6.688   0.757  1.00 20.00           H
"""


# acetate with its C on the 3-fold axis of I 41 3 2: its bonds to C are
# ASU proxies
pdb_act_special = """\
CRYST1   62.350   62.350   62.350  90.00  90.00  90.00 I 41 3 2
HETATM    1  C   ACT A   1       0.000   0.000   0.000  1.00 20.00           C
HETATM    2  O   ACT A   1      -0.610   1.056   0.000  1.00 20.00           O
HETATM    3  OXT ACT A   1      -0.610  -1.056   0.000  1.00 20.00           O
HETATM    4  CH3 ACT A   1       1.507   0.000   0.000  1.00 20.00           C
HETATM    5  H1  ACT A   1       1.871   0.000   1.028  1.00 20.00           H
HETATM    6  H2  ACT A   1       1.871  -0.890  -0.514  1.00 20.00           H
HETATM    7  H3  ACT A   1       1.871   0.890  -0.514  1.00 20.00           H
"""

# sulfate as a user restraint file under a code the CCD does not have, deloc
# bonds and no charges
cif_sulfate = """\
data_comp_list
loop_
_chem_comp.id
_chem_comp.three_letter_code
_chem_comp.name
_chem_comp.group
_chem_comp.number_atoms_all
_chem_comp.number_atoms_nh
_chem_comp.desc_level
9QX 9QX sulfate ligand 5 5 .

data_comp_9QX
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.type_energy
9QX S  S S
9QX O1 O OS
9QX O2 O OS
9QX O3 O OS
9QX O4 O OS
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.type
_chem_comp_bond.value_dist
_chem_comp_bond.value_dist_esd
9QX S O1 deloc 1.47 0.02
9QX S O2 deloc 1.47 0.02
9QX S O3 deloc 1.47 0.02
9QX S O4 deloc 1.47 0.02
"""


pdb_sulfate = """\
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  S   9QX A   1      10.000  10.000  10.000  1.00 20.00           S
HETATM    2  O1  9QX A   1      10.849  10.849  10.849  1.00 20.00           O
HETATM    3  O2  9QX A   1       9.151   9.151  10.849  1.00 20.00           O
HETATM    4  O3  9QX A   1       9.151  10.849   9.151  1.00 20.00           O
HETATM    5  O4  9QX A   1      10.849   9.151   9.151  1.00 20.00           O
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


def sites_of(text):
  """{atom name: site as scitbx.matrix.col} of the atoms in PDB text."""
  from scitbx import matrix
  result = {}
  for line in text.splitlines():
    if line.startswith(("ATOM", "HETATM")):
      result[line[12:16].strip()] = matrix.col((float(line[30:38]),
        float(line[38:46]), float(line[46:54])))
  return result


def ccd_residue_with_h(code, drop, added):
  """ccd_residue without drop, with an H 0.97 A from each atom of added
  {H name: (atom, atom the H points away from)}."""
  text = ccd_residue(code, drop)
  lines = text.splitlines()
  sites = sites_of(text)
  for k, (name, (atom, away)) in enumerate(sorted(added.items())):
    h = sites[atom] + (sites[atom] - sites[away]).normalize() * 0.97
    lines.append("HETATM%5d %-4s %3s A   1    %8.3f%8.3f%8.3f  1.00 20.00"
      "           H" % (90 + k, " " + name, code, h[0], h[1], h[2]))
  return "\n".join(lines) + "\n"


def restraint_cif(code, name, kinds=None, charged=False, drop=()):
  """Restraint file of CCD entry code under name, without the atoms drop;
  kinds {frozenset of two atom names: bond type}, by default "single",
  "double" and "triple" as in the entry; with charges of 0 if charged."""
  entry = get_cif_dictionary(code)
  atoms = [a for a in entry["_chem_comp_atom"] if a.atom_id not in drop]
  rows = ["data_comp_list", "loop_", "_chem_comp.id",
    "_chem_comp.three_letter_code", "_chem_comp.name", "_chem_comp.group",
    "_chem_comp.number_atoms_all", "_chem_comp.number_atoms_nh",
    "_chem_comp.desc_level", f"{name} {name} ligand non-polymer "
    f"{len(atoms)} {len([a for a in atoms if a.type_symbol != 'H'])} .", "",
    f"data_comp_{name}", "loop_", "_chem_comp_atom.comp_id",
    "_chem_comp_atom.atom_id", "_chem_comp_atom.type_symbol",
    "_chem_comp_atom.type_energy"]
  if charged:
    rows.append("_chem_comp_atom.charge")
  for a in atoms:
    row = f"{name} {a.atom_id} {a.type_symbol} {a.type_symbol}"
    if charged:
      row += " 0"
    rows.append(row)
  rows += ["loop_", "_chem_comp_bond.comp_id", "_chem_comp_bond.atom_id_1",
    "_chem_comp_bond.atom_id_2", "_chem_comp_bond.type",
    "_chem_comp_bond.value_dist", "_chem_comp_bond.value_dist_esd"]
  types = {"SING": "single", "DOUB": "double", "TRIP": "triple"}
  for b in entry["_chem_comp_bond"]:
    if b.atom_id_1 in drop or b.atom_id_2 in drop: continue
    kind = types[b.value_order]
    if kinds is not None:
      kind = kinds[frozenset((b.atom_id_1, b.atom_id_2))]
    rows.append(f"{name} {b.atom_id_1} {b.atom_id_2} {kind} 1.400 0.020")
  return "\n".join(rows) + "\n"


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


def bonded_model(text, name_1, code, name_2, drop=(), cif_text=None):
  """Processed model of a residue 1 in PDB text and, as residue 2, the CCD's
  code without the atoms drop: its atom name_2 is 1.45 A from atom name_1 of
  residue 1, away from the center of residue 1, and bonded to it."""
  from cctbx import geometry_restraints
  from scitbx import matrix
  added = ccd_residue(code, drop)
  residue_1, residue_2 = sites_of(text), sites_of(added)
  center = sum(residue_1.values(), matrix.col((0, 0, 0))) / len(residue_1)
  site = residue_1[name_1]
  shift = site + (site - center).normalize() * 1.45 - residue_2[name_2]
  for l in added.splitlines()[1:]:
    xyz = residue_2[l[12:16].strip()] + shift
    text += l[:22] + "   2" + l[26:30] + "%8.3f%8.3f%8.3f" % tuple(xyz) + \
      l[54:] + "\n"
  model = get_model(text, cif_text, stop_for_unknowns=False)
  proxy = geometry_restraints.bond_simple_proxy(
    i_seqs=(i_seq_of(model, 1, name_1), i_seq_of(model, 2, name_2)),
    distance_ideal=1.45, weight=1, origin_id=0)
  model.get_restraints_manager().geometry.add_new_bond_restraints_in_place(
    proxies=[proxy], sites_cart=model.get_sites_cart())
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
  """group_args(result, total, charged): the formal_charges result, its
  total, and sorted [(name, charge)] of the charged atoms."""
  result = formal_charges.run(model, **kwargs)
  atoms = model.get_hierarchy().atoms()
  return group_args(result=result, total=result.get_total_charge(),
    charged=sorted((atoms[i].name.strip(), q)
                   for i, q in result.atom_charges.items()))


def i_seq_of(model, resseq, name):
  """i_seq of the atom name of residue resseq."""
  for atom in model.get_hierarchy().atoms():
    if (atom.parent().parent().resseq.strip() == str(resseq) and
        atom.name.strip() == name):
      return atom.i_seq
  raise AssertionError(f"no atom {resseq} {name}")


def assert_raises(kind, f, *texts):
  """Return the exception of class kind that f() raises, asserting each of
  texts is in its message."""
  try:
    f()
  except kind as e:
    for text in texts:
      assert text in str(e), (text, str(e))
    return e
  raise AssertionError(f"no {kind.__name__}")


def assert_charges(model, total, charged=None, **kwargs):
  """charges(model, **kwargs), asserting its total and, where given, its
  charged atoms."""
  r = charges(model, **kwargs)
  assert r.total == total and charged in (None, r.charged), \
    (total, charged, "found", r.total, r.charged, "in",
     " ".join(model.get_hierarchy().atoms().extract_name()))
  return r


def checked_residues(model, **kwargs):
  """[(atoms, bonds)] of the residues RDKit checks in formal_charges.run(model,
  **kwargs) (formal_charges_templates._check_residue): atoms [(name, element,
  H and other bonds out of the residue, charge)], bonds ((name, name,
  order))."""
  check = formal_charges_templates._check_residue
  checked = []
  def record(atoms, bonds, changed):
    checked.append((atoms, bonds))
    return check(atoms, bonds, changed)
  formal_charges_templates._check_residue = record
  try:
    formal_charges.run(model, **kwargs)
  finally:
    formal_charges_templates._check_residue = check
  return checked


def assert_stops(model, *texts, **kwargs):
  """The Sorry of formal_charges.run(model, **kwargs), with each of texts in
  it (assert_raises)."""
  return assert_raises(Sorry, lambda: formal_charges.run(model, **kwargs),
                       *texts)


def given_charge(selection, charge):
  """specific_atom_charges of one entry."""
  return [group_args(atom_selection=selection, charge=charge)]


def doublet(selection):
  """specific_atom_multiplicities of an unpaired electron."""
  return [group_args(atom_selection=selection, multiplicity=2)]
