"""
Automatic peptide links between SEC or PYL and the standard amino acids that
its backbone is bonded to, if it has its own chain ID
"""
import os
import iotbx.pdb
import libtbx.load_env
import mmtbx.model
from libtbx.utils import null_out

pdb_str = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   ALA A   1      -5.606  -2.251 -12.878  1.00 20.00           N
ATOM      2  CA  ALA A   1      -5.850  -1.194 -13.852  1.00 20.00           C
ATOM      3  C   ALA A   1      -5.186  -1.524 -15.184  1.00 20.00           C
ATOM      4  O   ALA A   1      -5.744  -1.260 -16.249  1.00 20.00           O
ATOM      5  CB  ALA A   1      -5.339   0.137 -13.324  1.00 20.00           C
ATOM      6  N   SEC A   2      -3.992  -2.102 -15.115  1.00 20.00           N
ATOM      7  CA  SEC A   2      -3.261  -2.499 -16.313  1.00 20.00           C
ATOM      8  C   SEC A   2      -3.961  -3.660 -17.011  1.00 20.00           C
ATOM      9  O   SEC A   2      -4.016  -3.716 -18.240  1.00 20.00           O
ATOM     10  CB  SEC A   2      -1.833  -2.881 -15.957  1.00 20.00           C
ATOM     11  N   ALA A   3      -4.492  -4.585 -16.219  1.00 20.00           N
ATOM     12  CA  ALA A   3      -5.216  -5.731 -16.755  1.00 20.00           C
ATOM     13  C   ALA A   3      -6.531  -5.289 -17.389  1.00 20.00           C
ATOM     14  O   ALA A   3      -6.939  -5.814 -18.425  1.00 20.00           O
ATOM     15  CB  ALA A   3      -5.476  -6.751 -15.658  1.00 20.00           C
END
"""

def get_restraints(pdb_str):
  """
  Ideal values and weights of the C-N bonds and of the omega dihedrals, and the
  numbers of angles and planes
  """
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=pdb_str),
    log=null_out())
  model.process(make_restraints=True)
  geometry = model.get_restraints_manager().geometry
  names = [atom.name.strip() for atom in model.get_atoms()]
  simple, asu = geometry.get_all_bond_proxies(
    sites_cart=model.get_sites_cart())
  bonds = [(proxy.distance_ideal, proxy.weight) for proxy in simple
           if sorted(names[i] for i in proxy.i_seqs) == ["C", "N"]]
  omegas = [(proxy.angle_ideal, proxy.weight)
            for proxy in geometry.dihedral_proxies
            if sorted(names[i] for i in proxy.i_seqs) == ["C", "CA", "CA", "N"]]
  return (bonds,
          omegas,
          geometry.angle_proxies.size(),
          geometry.planarity_proxies.size())

def exercise(resname):
  """Links on both sides, with the restraints of a single chain"""
  one_chain = pdb_str.replace("SEC", resname)
  own_chain = one_chain.replace("%s A" % resname, "%s B" % resname)
  assert own_chain != one_chain
  expected = get_restraints(one_chain)
  assert len(expected[0]) == 2 and len(expected[1]) == 2, expected
  result = get_restraints(own_chain)
  assert result == expected, "%s: %s != %s" % (resname, result, expected)

if __name__ == "__main__":
  if libtbx.env.find_in_repositories(
      relative_path="chem_data/geostd/s/data_SEC.cif",
      test=os.path.isfile) is None:
    print("chem_data missing, skipping test")
  else:
    for resname in ["SEC", "PYL"]:
      exercise(resname)
  print("OK")
