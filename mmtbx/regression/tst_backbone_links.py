"""
Peptide links of beta- and gamma-amino acids: the atoms of TRANS, PTRANS and
NMTRANS are found from the bonds of the residues, whatever their names.
"""
import io
import iotbx.pdb
import mmtbx.model
from scitbx.matrix import rotate_point_around_axis

CRYST1 = """\
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
"""
# beta3, N-CA-CB-C: 3C3G
B3K_LEU = CRYST1 + """\
ATOM      1  N   B3K A  28      10.589   2.639 -15.897  1.00 20.00           N
ATOM      2  CA  B3K A  28       9.626   3.312 -16.778  1.00 20.00           C
ATOM      3  C   B3K A  28      11.110   4.398 -18.528  1.00 20.00           C
ATOM      4  O   B3K A  28      10.633   4.050 -19.616  1.00 20.00           O
ATOM      5  CB  B3K A  28      10.232   4.599 -17.302  1.00 20.00           C
ATOM      6  CG  B3K A  28       8.308   3.627 -16.054  1.00 20.00           C
ATOM      7  N   LEU A  29      12.405   4.658 -18.349  1.00 20.00           N
ATOM      8  CA  LEU A  29      13.386   4.582 -19.433  1.00 20.00           C
ATOM      9  C   LEU A  29      13.441   3.238 -20.167  1.00 20.00           C
ATOM     10  O   LEU A  29      13.545   3.220 -21.375  1.00 20.00           O
ATOM     11  CB  LEU A  29      14.775   5.015 -18.940  1.00 20.00           C
ATOM     12  CG  LEU A  29      14.920   6.486 -18.534  1.00 20.00           C
ATOM     13  CD1 LEU A  29      16.138   6.765 -17.661  1.00 20.00           C
ATOM     14  CD2 LEU A  29      14.940   7.374 -19.782  1.00 20.00           C
"""
# beta, N-CB-CA-C: 3O3Y
ALA_XCP = CRYST1 + """\
ATOM      1  N   ALA A  13     -14.888   9.873   7.295  1.00 20.00           N
ATOM      2  CA  ALA A  13     -15.048  11.289   7.049  1.00 20.00           C
ATOM      3  C   ALA A  13     -14.658  11.675   5.603  1.00 20.00           C
ATOM      4  O   ALA A  13     -15.327  12.471   4.984  1.00 20.00           O
ATOM      5  CB  ALA A  13     -14.219  12.087   8.039  1.00 20.00           C
ATOM      6  N   XCP A  14     -13.575  11.091   5.110  1.00 20.00           N
ATOM      7  CA  XCP A  14     -13.209  10.126   2.822  1.00 20.00           C
ATOM      8  C   XCP A  14     -14.619   9.919   2.272  1.00 20.00           C
ATOM      9  O   XCP A  14     -15.024  10.609   1.362  1.00 20.00           O
ATOM     10  CB  XCP A  14     -13.041  11.325   3.754  1.00 20.00           C
ATOM     11  CG  XCP A  14     -11.535  11.537   3.723  1.00 20.00           C
ATOM     12  CD  XCP A  14     -11.043  11.083   2.345  1.00 20.00           C
ATOM     13  CE  XCP A  14     -12.175  10.303   1.689  1.00 20.00           C
"""
# linked through the side chain: 6NB9
IAS_VAL = CRYST1 + """\
ATOM      1  N   IAS A   4       4.523   4.797  18.017  1.00 20.00           N
ATOM      2  CA  IAS A   4       5.628   4.375  18.948  1.00 20.00           C
ATOM      3  C   IAS A   4       5.377   4.996  20.314  1.00 20.00           C
ATOM      4  O   IAS A   4       4.696   6.060  20.367  1.00 20.00           O
ATOM      5  CB  IAS A   4       6.997   4.832  18.352  1.00 20.00           C
ATOM      6  CG  IAS A   4       7.296   4.123  16.995  1.00 20.00           C
ATOM      7  OD1 IAS A   4       7.445   2.928  16.964  1.00 20.00           O
ATOM      8  OXT IAS A   4       5.864   4.429  21.313  1.00 20.00           O
ATOM      9  N   VAL A   5       7.643   4.999  16.059  1.00 20.00           N
ATOM     10  CA  VAL A   5       8.144   4.553  14.705  1.00 20.00           C
ATOM     11  C   VAL A   5       9.554   5.157  14.463  1.00 20.00           C
ATOM     12  O   VAL A   5       9.688   6.384  14.496  1.00 20.00           O
ATOM     13  CB  VAL A   5       7.191   4.901  13.558  1.00 20.00           C
ATOM     14  CG1 VAL A   5       7.731   4.431  12.151  1.00 20.00           C
ATOM     15  CG2 VAL A   5       5.807   4.339  13.735  1.00 20.00           C
"""
# beta3-proline, N-CB-CA-C: 6PRL, its ILE cut down to PRO
ASP_EOE_PRO = CRYST1 + """\
ATOM      1  N   ASP A 452       6.407   4.506  46.631  1.00 20.00           N
ATOM      2  CA  ASP A 452       5.039   4.008  46.483  1.00 20.00           C
ATOM      3  C   ASP A 452       4.836   2.743  47.316  1.00 20.00           C
ATOM      4  O   ASP A 452       5.724   1.894  47.373  1.00 20.00           O
ATOM      5  CB  ASP A 452       4.725   3.721  45.010  1.00 20.00           C
ATOM      6  CG  ASP A 452       4.630   4.980  44.176  1.00 20.00           C
ATOM      7  OD1 ASP A 452       5.379   5.095  43.184  1.00 20.00           O
ATOM      8  OD2 ASP A 452       3.811   5.859  44.520  1.00 20.00           O
ATOM      9  N   EOE A 453       3.678   2.608  47.963  1.00 20.00           N
ATOM     10  CA  EOE A 453       2.699   0.186  48.020  1.00 20.00           C
ATOM     11  C   EOE A 453       3.694  -0.385  46.967  1.00 20.00           C
ATOM     12  O   EOE A 453       4.849  -0.741  47.311  1.00 20.00           O
ATOM     13  CB  EOE A 453       3.343   1.312  48.877  1.00 20.00           C
ATOM     14  C05 EOE A 453       2.507   1.720  49.786  1.00 20.00           C
ATOM     15  C06 EOE A 453       1.747   2.906  49.148  1.00 20.00           C
ATOM     16  C07 EOE A 453       2.647   3.411  48.000  1.00 20.00           C
ATOM     17  N   PRO A 454       3.252  -0.467  45.717  1.00 20.00           N
ATOM     18  CA  PRO A 454       4.090  -0.983  44.643  1.00 20.00           C
ATOM     19  C   PRO A 454       4.896   0.177  44.071  1.00 20.00           C
ATOM     20  O   PRO A 454       4.328   1.201  43.695  1.00 20.00           O
ATOM     21  CB  PRO A 454       3.262  -1.660  43.546  1.00 20.00           C
ATOM     22  CG  PRO A 454       2.305  -2.684  44.151  1.00 20.00           C
"""

def link_restraints(pdb_str):
  """
  The restraints across each link of a chain, with a check that they only
  use atoms bonded to each other.

  Returns
  -------
  list of dict
      For each link: bond, the two atom names; angles, a set of three names;
      omega, four names and the ideal angle; planes, a list of sets of names.
  """
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=pdb_str),
    log=io.StringIO())
  model.process(make_restraints=True)
  grm = model.get_restraints_manager().geometry
  sites_cart = model.get_sites_cart()
  atoms = model.get_hierarchy().atoms()
  residue = [int(a.parent().parent().resseq) for a in atoms]
  def names(i_seqs): return tuple([atoms[i].name.strip() for i in i_seqs])
  bonds = set()
  for p in grm.get_all_bond_proxies(sites_cart=sites_cart)[0]:
    bonds.add(tuple(sorted(p.i_seqs)))
  def bonded(i, j): return tuple(sorted((i, j))) in bonds
  result = []
  for i_bond in sorted(bonds, key=lambda b: min(residue[b[0]], residue[b[1]])):
    i, j = sorted(i_bond, key=lambda i_seq: residue[i_seq])
    if (residue[i] == residue[j]): continue
    link = {"bond": names((i, j)), "angles": set(), "omega": None,
            "planes": []}
    pair = set((residue[i], residue[j]))
    def across(i_seqs): return set([residue[k] for k in i_seqs]) == pair
    for p in grm.angle_proxies:
      if (not across(p.i_seqs)): continue
      a, b, c = p.i_seqs
      assert bonded(a, b) and bonded(b, c), names(p.i_seqs)
      link["angles"].add(names(p.i_seqs))
    for p in grm.dihedral_proxies:
      if (not across(p.i_seqs)): continue
      a, b, c, d = p.i_seqs
      assert bonded(a, b) and bonded(b, c) and bonded(c, d), names(p.i_seqs)
      assert link["omega"] is None, names(p.i_seqs) # no psi, phi
      link["omega"] = names(p.i_seqs) + (p.angle_ideal,)
    for p in grm.planarity_proxies:
      if (across(p.i_seqs)): link["planes"].append(set(names(p.i_seqs)))
    result.append(link)
  return result

def exercise_names():
  """Each naming scheme gets the restraints of TRANS on its own atoms."""
  link, = link_restraints(B3K_LEU)
  assert link["bond"] == ("C", "N"), link
  assert link["angles"] == set([
    ("O", "C", "N"), ("CB", "C", "N"), ("C", "N", "CA")]), link
  assert link["omega"] == ("CB", "C", "N", "CA", 180), link
  assert set(["CB", "C", "O", "N"]) in link["planes"], link
  link, = link_restraints(ALA_XCP)
  assert link["angles"] == set([
    ("O", "C", "N"), ("CA", "C", "N"), ("C", "N", "CB")]), link
  assert link["omega"] == ("CA", "C", "N", "CB", 180), link
  # SFE, whose H on N is not named H: XCP without its ring
  lines = [line.replace("XCP", "SFE") for line in ALA_XCP.splitlines()
    if line[12:16].strip() not in ("CG", "CD", "CE")]
  link, = link_restraints("\n".join(lines))
  assert link["omega"] == ("CA", "C", "N", "CB", 180), link

def exercise_side_chain():
  """IAS is linked through CG, and not through the C it also has."""
  link, = link_restraints(IAS_VAL)
  assert link["bond"] == ("CG", "N"), link
  assert link["angles"] == set([
    ("OD1", "CG", "N"), ("CB", "CG", "N"), ("CG", "N", "CA")]), link
  assert link["omega"] == ("CB", "CG", "N", "CA", 180), link
  assert set(["CB", "CG", "OD1", "N"]) in link["planes"], link

def exercise_proline():
  """A carbon in place of H on N, in beta3-proline and before proline."""
  first, second = link_restraints(ASP_EOE_PRO)
  assert first["angles"] == set([("O", "C", "N"), ("CA", "C", "N"),
    ("C", "N", "CB"), ("C", "N", "C07")]), first
  assert first["omega"] == ("CA", "C", "N", "CB", 180), first
  assert second["omega"] == ("CA", "C", "N", "CA", 180), second

def exercise_cis():
  """A cis model keeps omega at 0, as for alpha-peptides."""
  pdb_inp = iotbx.pdb.input(source_info=None, lines=B3K_LEU)
  hierarchy = pdb_inp.construct_hierarchy()
  first, second = hierarchy.only_chain().residue_groups()
  site_c = first.only_atom_group().get_atom("C").xyz
  site_n = second.only_atom_group().get_atom("N").xyz
  for atom in second.atoms():
    atom.xyz = rotate_point_around_axis(
      axis_point_1=site_c, axis_point_2=site_n, point=atom.xyz, angle=180,
      deg=True)
  link, = link_restraints(hierarchy.as_pdb_string(
    crystal_symmetry=pdb_inp.crystal_symmetry()))
  assert link["omega"] == ("CB", "C", "N", "CA", 0), link

if (__name__ == "__main__"):
  exercise_names()
  exercise_side_chain()
  exercise_proline()
  exercise_cis()
  print("OK")
