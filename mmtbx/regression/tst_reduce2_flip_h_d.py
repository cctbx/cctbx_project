"""Placement with kept H and D on a symmetric pair that is not named by
IUPAC: a D beside an H (HD11 of element D, HD21 of element H; also named
1HD1, 1HD2; also with the element of the H empty) stays bonded to the atom
at its input site, also when the result is written, read and placed again."""
import iotbx.pdb
import mmtbx.model
from mmtbx import hydrogens
from libtbx.utils import null_out

# two peptides of tst_loop_closure.py, heavy atoms: Arg A 2, Val B 2, Leu B 4
pdb_str = """\
ATOM      1  N   MET A   1    -159.943 -66.661-130.499  1.00 48.44           N
ATOM      2  CA  MET A   1    -160.787 -67.832-130.110  1.00 48.44           C
ATOM      3  C   MET A   1    -159.910 -69.027-129.841  1.00 48.44           C
ATOM      4  O   MET A   1    -158.711 -68.884-129.606  1.00 48.44           O
ATOM      5  CB  MET A   1    -161.759 -68.208-131.231  1.00 79.81           C
ATOM      6  CG  MET A   1    -163.209 -68.175-130.820  1.00 79.81           C
ATOM      7  SD  MET A   1    -163.833 -66.479-130.739  1.00 79.81           S
ATOM      8  CE  MET A   1    -163.171 -65.924-129.172  1.00 79.81           C
ATOM      9  N   ARG A   2    -160.518 -70.210-129.875  1.00 38.99           N
ATOM     10  CA  ARG A   2    -159.772 -71.438-129.666  1.00 38.99           C
ATOM     11  C   ARG A   2    -158.918 -71.422-128.395  1.00 38.99           C
ATOM     12  O   ARG A   2    -158.210 -72.391-128.104  1.00 38.99           O
ATOM     13  CB  ARG A   2    -158.865 -71.688-130.880  1.00 51.43           C
ATOM     14  CG  ARG A   2    -159.570 -72.239-132.112  1.00 51.43           C
ATOM     15  CD  ARG A   2    -159.999 -73.663-131.835  1.00 51.43           C
ATOM     16  NE  ARG A   2    -158.879 -74.455-131.325  1.00 51.43           N
ATOM     17  CZ  ARG A   2    -159.007 -75.488-130.497  1.00 51.43           C
ATOM     18  NH1 ARG A   2    -157.929 -76.147-130.090  1.00 51.43           N
ATOM     19  NH2 ARG A   2    -160.212 -75.855-130.066  1.00 51.43           N
ATOM     21  N   CYS A   3    -158.986 -70.340-127.630  1.00152.30           N
ATOM     22  CA  CYS A   3    -158.172 -70.252-126.431  1.00152.30           C
ATOM     23  C   CYS A   3    -158.912 -69.638-125.264  1.00152.30           C
ATOM     24  O   CYS A   3    -158.554 -69.870-124.109  1.00152.30           O
ATOM     25  CB  CYS A   3    -156.939 -69.403-126.697  1.00 59.00           C
ATOM     26  SG  CYS A   3    -157.266 -67.650-126.486  1.00 59.00           S
ATOM     28  N   ILE A   4    -159.926 -68.834-125.553  1.00 29.62           N
ATOM     29  CA  ILE A   4    -160.661 -68.204-124.470  1.00 29.62           C
ATOM     30  C   ILE A   4    -161.101 -69.218-123.409  1.00 29.62           C
ATOM     31  O   ILE A   4    -162.062 -69.976-123.578  1.00 29.62           O
ATOM     32  CB  ILE A   4    -161.841 -67.403-125.017  1.00 17.37           C
ATOM     33  CG1 ILE A   4    -161.294 -66.286-125.911  1.00 17.37           C
ATOM     34  CG2 ILE A   4    -162.683 -66.833-123.870  1.00 17.37           C
ATOM     35  CD1 ILE A   4    -160.294 -65.374-125.206  1.00 17.37           C
ATOM     37  N   GLY A   5    -160.346 -69.216-122.314  1.00 52.08           N
ATOM     38  CA  GLY A   5    -160.597 -70.120-121.222  1.00 52.08           C
ATOM     39  C   GLY A   5    -159.905 -71.424-121.536  1.00 52.08           C
ATOM     40  O   GLY A   5    -160.566 -72.368-121.974  1.00 52.08           O
ATOM   4278  N   SER B   1    -138.139-105.043-112.117  1.00 28.15           N
ATOM   4279  CA  SER B   1    -138.513-105.322-113.546  1.00 28.15           C
ATOM   4280  C   SER B   1    -139.470-104.237-113.982  1.00 28.15           C
ATOM   4281  O   SER B   1    -139.162-103.042-113.916  1.00 28.15           O
ATOM   4282  CB  SER B   1    -139.226-106.673-113.658  1.00 31.14           C
ATOM   4283  OG  SER B   1    -140.493-106.625-113.024  1.00 31.14           O
ATOM   4284  N   VAL B   2    -140.632-104.660-114.452  1.00 60.77           N
ATOM   4285  CA  VAL B   2    -141.655-103.705-114.795  1.00 60.77           C
ATOM   4286  C   VAL B   2    -142.205-103.400-113.397  1.00 60.77           C
ATOM   4287  O   VAL B   2    -143.408-103.192-113.192  1.00 60.77           O
ATOM   4288  CB  VAL B   2    -142.741-104.315-115.717  1.00108.23           C
ATOM   4289  CG1 VAL B   2    -142.440-103.962-117.172  1.00108.23           C
ATOM   4290  CG2 VAL B   2    -142.790-105.830-115.547  1.00108.23           C
ATOM   4292  N   ALA B   3    -141.279-103.408-112.436  1.00 28.18           N
ATOM   4293  CA  ALA B   3    -141.548-103.125-111.037  1.00 28.18           C
ATOM   4294  C   ALA B   3    -140.547-102.051-110.611  1.00 28.18           C
ATOM   4295  O   ALA B   3    -140.863-101.159-109.825  1.00 28.18           O
ATOM   4296  CB  ALA B   3    -141.362-104.382-110.208  1.00 75.10           C
ATOM   4298  N   LEU B   4    -139.339-102.128-111.157  1.00 35.75           N
ATOM   4299  CA  LEU B   4    -138.314-101.150-110.823  1.00 35.75           C
ATOM   4300  C   LEU B   4    -137.667-100.486-112.046  1.00 35.75           C
ATOM   4301  O   LEU B   4    -138.011-100.795-113.198  1.00 35.75           O
ATOM   4302  CB  LEU B   4    -137.245-101.810-109.967  1.00 58.18           C
ATOM   4303  CG  LEU B   4    -137.744-102.589-108.750  1.00 58.18           C
ATOM   4304  CD1 LEU B   4    -138.674-101.712-107.940  1.00 58.18           C
ATOM   4305  CD2 LEU B   4    -138.442-103.866-109.197  1.00 58.18           C
ATOM   4307  N   VAL B   5    -136.718 -99.586-111.779  1.00 72.31           N
ATOM   4308  CA  VAL B   5    -136.022 -98.838-112.829  1.00 72.31           C
ATOM   4309  C   VAL B   5    -137.120 -98.370-113.765  1.00 72.31           C
ATOM   4310  O   VAL B   5    -137.069 -98.595-114.969  1.00 72.31           O
ATOM   4311  CB  VAL B   5    -135.032 -99.731-113.606  1.00188.85           C
ATOM   4312  CG1 VAL B   5    -134.206 -98.880-114.561  1.00188.85           C
ATOM   4313  CG2 VAL B   5    -134.125-100.474-112.636  1.00188.85           C
"""

PAIR = {"LEU": "CD", "VAL": "CG", "ARG": "NH"}
RESIDUES = (("ARG", "A", 2), ("VAL", "B", 2), ("LEU", "B", 4))

def model_of(text):
  model = mmtbx.model.manager(
    model_input = iotbx.pdb.input(source_info=None, lines=text.splitlines()),
    log = null_out())
  model.add_crystal_symmetry_if_necessary()
  return model

def exchanged(text, digit_first, empty_partner=False):
  """The same atoms with the names of each pair of RESIDUES and of its H
  exchanged, so not IUPAC; the first H of atom 1 is a D. digit_first: the H
  and D of the pair are named 1HD1 for HD11. empty_partner: the first H of
  atom 2 (the partner of the D) has no element."""
  lines = []
  for line in text.splitlines():
    if not line.startswith("ATOM"): continue
    name, code, chain = line[12:16].strip(), line[17:20], line[21]
    element = line[76:78]
    if (code, chain, int(line[22:26])) in RESIDUES:
      heavy = PAIR[code]
      if name[:2] == heavy and name[2:] in ("1", "2"):
        name = heavy + "12".replace(name[2], "")
      elif len(name) == 4 and name[0] == "H" and name[1] == heavy[1]:
        name = name[:2] + "12".replace(name[2], "") + name[3]
        if name[2:] == "11": element = " D"
        if name[2:] == "21" and empty_partner: element = "  "
        if digit_first: name = name[3] + name[:3]
    label = name if len(name) == 4 else " %-3s" % name
    lines.append(line[:12] + label + line[16:76] + element + line[78:])
  return "\n".join(lines) + "\n"

def d_and_parents(text, bonded):
  """[(residue name, site of the heavy atom nearest to the D, or bonded to
  it in the restraints of the model as it is named)] of every D"""
  model = model_of(text)
  result = []
  if bonded:
    params = mmtbx.model.manager.get_default_pdb_interpretation_params()
    params.pdb_interpretation.flip_symmetric_amino_acids = False
    params.pdb_interpretation.use_neutron_distances = True
    model.process(make_restraints=True, pdb_interpretation_params=params)
    graph = model.get_restraints_manager().geometry.shell_sym_tables[0] \
      .full_simple_connectivity()
  atoms = model.get_atoms()
  for atom in atoms:
    if atom.element.strip().upper() != "D": continue
    if bonded:
      assert len(graph[atom.i_seq]) == 1, atom.quote()
      parent = atoms[graph[atom.i_seq][0]]
    else:
      heavy = [a for a in atoms if a.element.strip().upper() not in "HD"]
      parent = min(heavy, key = atom.distance)
    assert atom.distance(parent) < 1.2, (atom.quote(), atom.distance(parent))
    result.append((atom.parent().resname, parent.xyz))
  return sorted(result)

def d_sites(model):
  return [atom.xyz for atom in model.get_atoms()
    if atom.element.strip().upper() == "D"]

def test_d_keeps_its_parent():
  full = hydrogens.add_hydrogens(model_of(pdb_str), old=False, nuclear=True,
    log=null_out()).model_as_pdb()
  for digit_first, empty_partner, d_names in (
      (False, False, ("HD11", "HG11", "HH11")),
      (True, False, ("1HD1", "1HG1", "1HH1")),
      (True, True, ("1HD1", "1HG1", "1HH1"))):
    case = (digit_first, empty_partner)
    text = exchanged(full, digit_first, empty_partner)
    assert sorted([line[12:16] for line in text.splitlines()
      if line[76:78] == " D"]) == sorted(d_names), text
    assert len([line for line in text.splitlines()
      if line[76:78] == "  "]) == (3 if empty_partner else 0), text
    expected = d_and_parents(text, bonded=False)
    assert [key[0] for key in expected] == ["ARG", "LEU", "VAL"], expected
    # plain processing (with the flip) leaves each D at its site
    model = model_of(text)
    before = d_sites(model)
    assert len(before) == 3, case
    model.process(make_restraints=True)
    after = d_sites(model)
    assert len(after) == len(before), (case, before, after)
    for xyz_1, xyz_2 in zip(before, after):
      assert max(abs(a - b) for a, b in zip(xyz_1, xyz_2)) < 1.e-6, (
        case, before, after)
    for call in range(3):
      model = hydrogens.add_hydrogens(model_of(text), old=False,
        keep_existing_H=True, nuclear=True, log=null_out())
      text = model.model_as_pdb()
      found = d_and_parents(text, bonded=True)
      assert [key[0] for key in found] == [key[0] for key in expected], (
        case, call, found, expected)
      for (_, xyz_1), (_, xyz_2) in zip(found, expected):
        assert max(abs(a - b) for a, b in zip(xyz_1, xyz_2)) < 0.005, (
          case, call, found, expected)

if __name__ == "__main__":
  test_d_keeps_its_parent()
  print("OK")
