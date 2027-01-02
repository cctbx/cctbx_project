"""
Peptide links of beta- and gamma-amino acids: the atoms of TRANS, PTRANS and
NMTRANS are found from the bonds of the residues, whatever their names.
"""
import io
import iotbx.pdb
import iotbx.phil
import mmtbx.model
from mmtbx.monomer_library import server
from scitbx import matrix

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
# D-Glu linked through the side chain: 5CTV
DGL_LYS = CRYST1 + """\
ATOM      1  N   DGL A  13      10.538 -22.373  -7.518  1.00 20.00           N
ATOM      2  CA  DGL A  13      10.529 -23.594  -6.715  1.00 20.00           C
ATOM      3  C   DGL A  13      10.391 -23.285  -5.255  1.00 20.00           C
ATOM      4  O   DGL A  13       9.742 -22.308  -4.868  1.00 20.00           O
ATOM      5  CB  DGL A  13       9.338 -24.452  -7.068  1.00 20.00           C
ATOM      6  CG  DGL A  13       9.567 -25.367  -8.240  1.00 20.00           C
ATOM      7  CD  DGL A  13       8.433 -26.392  -8.256  1.00 20.00           C
ATOM      8  OE1 DGL A  13       7.222 -26.015  -8.152  1.00 20.00           O
ATOM      9  OXT DGL A  13      10.914 -24.045  -4.435  1.00 20.00           O
ATOM     10  N   LYS A  14       8.756 -27.603  -8.508  1.00 20.00           N
ATOM     11  CA  LYS A  14       7.697 -28.661  -8.506  1.00 20.00           C
ATOM     12  C   LYS A  14       7.225 -28.871  -7.089  1.00 20.00           C
ATOM     13  O   LYS A  14       6.045 -28.991  -6.842  1.00 20.00           O
ATOM     14  CB  LYS A  14       8.239 -29.971  -9.076  1.00 20.00           C
ATOM     15  CG  LYS A  14       7.191 -31.057  -9.232  1.00 20.00           C
ATOM     16  CD  LYS A  14       7.752 -32.287  -9.918  1.00 20.00           C
ATOM     17  CE  LYS A  14       6.665 -33.332 -10.113  1.00 20.00           C
ATOM     18  NZ  LYS A  14       7.200 -34.636 -10.587  1.00 20.00           N
"""
# L-Glu linked through the side chain, in glutathione: 13GS
GLU_CYS = CRYST1 + """\
ATOM      1  N   GLU A   1      14.684  10.961  23.536  1.00 20.00           N
ATOM      2  CA  GLU A   1      14.689  10.076  24.732  1.00 20.00           C
ATOM      3  C   GLU A   1      15.763   8.985  24.592  1.00 20.00           C
ATOM      4  O   GLU A   1      16.151   8.386  25.622  1.00 20.00           O
ATOM      5  CB  GLU A   1      13.303   9.448  24.902  1.00 20.00           C
ATOM      6  CG  GLU A   1      13.136   8.661  26.179  1.00 20.00           C
ATOM      7  CD  GLU A   1      11.740   8.109  26.319  1.00 20.00           C
ATOM      8  OE1 GLU A   1      10.948   8.138  25.375  1.00 20.00           O
ATOM      9  OXT GLU A   1      16.208   8.744  23.446  1.00 20.00           O
ATOM     10  N   CYS A   2      11.432   7.622  27.513  1.00 20.00           N
ATOM     11  CA  CYS A   2      10.136   7.032  27.806  1.00 20.00           C
ATOM     12  C   CYS A   2       9.623   7.644  29.091  1.00 20.00           C
ATOM     13  O   CYS A   2      10.406   8.058  29.946  1.00 20.00           O
ATOM     14  CB  CYS A   2      10.258   5.521  28.014  1.00 20.00           C
ATOM     15  SG  CYS A   2      11.414   4.671  26.915  1.00 20.00           S
"""
# not linked through the side chain, but badly built: CG-N 1.6, C-N 2.7 A
ASP_GLU_BAD = CRYST1 + """\
ATOM      1  N   ASP A  50      17.558  20.360  14.167  1.00 20.00           N
ATOM      2  CA  ASP A  50      16.642  20.041  15.260  1.00 20.00           C
ATOM      3  C   ASP A  50      17.387  19.806  16.582  1.00 20.00           C
ATOM      4  O   ASP A  50      17.838  20.755  17.244  1.00 20.00           O
ATOM      5  CB  ASP A  50      15.793  18.809  14.898  1.00 20.00           C
ATOM      6  CG  ASP A  50      14.362  18.922  15.389  1.00 20.00           C
ATOM      7  OD1 ASP A  50      13.908  20.048  15.658  1.00 20.00           O
ATOM      8  OD2 ASP A  50      13.669  17.896  15.498  1.00 20.00           O
ATOM      9  N   GLU A  51      15.781  18.770  14.707  1.00 20.00           N
ATOM     10  CA  GLU A  51      14.852  18.952  13.633  1.00 20.00           C
ATOM     11  C   GLU A  51      13.379  19.184  13.882  1.00 20.00           C
ATOM     12  O   GLU A  51      12.527  18.688  13.134  1.00 20.00           O
ATOM     13  CB  GLU A  51      14.876  17.760  12.677  1.00 20.00           C
ATOM     14  CG  GLU A  51      14.945  16.382  13.331  1.00 20.00           C
ATOM     15  CD  GLU A  51      16.361  15.968  13.702  1.00 20.00           C
ATOM     16  OE1 GLU A  51      17.223  15.925  12.802  1.00 20.00           O
ATOM     17  OE2 GLU A  51      16.605  15.692  14.897  1.00 20.00           O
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
# caps: 3C3H (N-CB-CA-C) and 4A1W (N-CA-CB-C)
ACE_XPC = CRYST1 + """\
ATOM      1  C   ACE A   1       7.656   3.647  21.521  1.00 20.00           C
ATOM      2  O   ACE A   1       8.146   2.523  21.424  1.00 20.00           O
ATOM      3  CH3 ACE A   1       6.188   3.823  21.780  1.00 20.00           C
ATOM      4  N   XPC A   2       8.373   4.760  21.407  1.00 20.00           N
ATOM      5  CB  XPC A   2       9.835   4.764  21.150  1.00 20.00           C
ATOM      6  CG  XPC A   2      10.368   6.192  21.378  1.00 20.00           C
ATOM      7  ND  XPC A   2      11.817   6.057  21.810  1.00 20.00           N
ATOM      8  CE  XPC A   2      11.986   4.640  22.390  1.00 20.00           C
ATOM      9  CA  XPC A   2      10.773   3.811  21.948  1.00 20.00           C
ATOM     10  C   XPC A   2      11.253   2.541  21.215  1.00 20.00           C
ATOM     11  O   XPC A   2      11.429   2.468  20.024  1.00 20.00           O
"""
B3Y_NH2 = CRYST1 + """\
ATOM      1  O   B3Y A   1     -33.113  -8.493  35.120  1.00 20.00           O
ATOM      2  C   B3Y A   1     -32.892  -7.642  34.265  1.00 20.00           C
ATOM      3  CB  B3Y A   1     -31.501  -7.460  33.679  1.00 20.00           C
ATOM      4  CA  B3Y A   1     -31.199  -8.622  32.728  1.00 20.00           C
ATOM      5  N   B3Y A   1     -32.191  -8.607  31.676  1.00 20.00           N
ATOM      6  CG  B3Y A   1     -29.802  -8.470  32.142  1.00 20.00           C
ATOM      7  CD  B3Y A   1     -29.251  -9.807  31.688  1.00 20.00           C
ATOM      8  CE2 B3Y A   1     -29.332 -10.190  30.353  1.00 20.00           C
ATOM      9  CF2 B3Y A   1     -28.819 -11.413  29.944  1.00 20.00           C
ATOM     10  CZ  B3Y A   1     -28.219 -12.270  30.865  1.00 20.00           C
ATOM     11  OH  B3Y A   1     -27.717 -13.475  30.463  1.00 20.00           O
ATOM     12  CF1 B3Y A   1     -28.125 -11.886  32.199  1.00 20.00           C
ATOM     13  CE1 B3Y A   1     -28.641 -10.654  32.605  1.00 20.00           C
ATOM     14  N   NH2 A   2     -33.845  -6.860  33.765  1.00 20.00           N
"""

def link_restraints(pdb_str, phil_str=""):
  """
  The restraints across each link of a chain, with a check that they only
  use atoms bonded to each other.

  Returns
  -------
  list of dict
      For each link: bond, the two atom names; angles, the ideal angle for
      each three names; omega, four names and the ideal angle; planes, a list
      of sets of names.
  """
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(source_info=None, lines=pdb_str),
    log=io.StringIO())
  params = model.get_default_pdb_interpretation_scope().fetch(
    source=iotbx.phil.parse(phil_str)).extract()
  model.process(pdb_interpretation_params=params, make_restraints=True)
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
    link = {"bond": names((i, j)), "angles": {}, "omega": None,
            "planes": []}
    pair = set((residue[i], residue[j]))
    def across(i_seqs): return set([residue[k] for k in i_seqs]) == pair
    for p in grm.angle_proxies:
      if (not across(p.i_seqs)): continue
      a, b, c = p.i_seqs
      assert bonded(a, b) and bonded(b, c), names(p.i_seqs)
      link["angles"][names(p.i_seqs)] = p.angle_ideal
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
  assert set(link["angles"]) == set([
    ("O", "C", "N"), ("CB", "C", "N"), ("C", "N", "CA")]), link
  assert link["omega"] == ("CB", "C", "N", "CA", 180), link
  assert set(["CB", "C", "O", "N"]) in link["planes"], link
  link, = link_restraints(ALA_XCP)
  assert set(link["angles"]) == set([
    ("O", "C", "N"), ("CA", "C", "N"), ("C", "N", "CB")]), link
  assert link["omega"] == ("CA", "C", "N", "CB", 180), link
  # SFE, whose H on N is not named H: XCP without its ring
  h = """
ATOM     15  HN1 SFE A  14     -13.000  11.560   5.700  1.00 20.00           H
"""
  lines = [line.replace("XCP", "SFE") for line in ALA_XCP.splitlines()
    if line[12:16].strip() not in ("CG", "CD", "CE")]
  link, = link_restraints("\n".join(lines) + h)
  assert link["omega"] == ("CA", "C", "N", "CB", 180), link
  assert ("C", "N", "HN1") in link["angles"], link
  assert set(["C", "N", "CB", "HN1"]) in link["planes"], link

def exercise_side_chain():
  """IAS is linked through CG, and not through the C it also has."""
  link, = link_restraints(IAS_VAL)
  assert link["bond"] == ("CG", "N"), link
  assert set(link["angles"]) == set([
    ("OD1", "CG", "N"), ("CB", "CG", "N"), ("CG", "N", "CA")]), link
  assert link["omega"] == ("CB", "CG", "N", "CA", 180), link
  assert set(["CB", "CG", "OD1", "N"]) in link["planes"], link
  # the library has D-Glu as GLU, a common amino acid
  link, = link_restraints(DGL_LYS)
  assert link["bond"] == ("CD", "N"), link
  assert set(link["angles"]) == set([
    ("OE1", "CD", "N"), ("CG", "CD", "N"), ("CD", "N", "CA")]), link
  assert link["omega"] == ("CG", "CD", "N", "CA", 180), link

def exercise_ordinary_residues():
  """Of the 20 common amino acids only those with C far from N are linked
  through the side chain."""
  link, = link_restraints(GLU_CYS)
  assert link["bond"] == ("CD", "N"), link
  assert link["omega"] == ("CG", "CD", "N", "CA", 180), link
  link, = link_restraints(ASP_GLU_BAD)
  assert link["bond"] == ("C", "N"), link
  assert link["omega"][:4] == ("CA", "C", "N", "CA"), link

def exercise_proline():
  """A carbon in place of H on N, in beta3-proline and before proline."""
  first, second = link_restraints(ASP_EOE_PRO)
  assert set(first["angles"]) == set([("O", "C", "N"), ("CA", "C", "N"),
    ("C", "N", "CB"), ("C", "N", "C07")]), first
  assert first["omega"] == ("CA", "C", "N", "CB", 180), first
  assert second["omega"] == ("CA", "C", "N", "CA", 180), second
  # as in PTRANS, not NMTRANS
  link_list = server.server().link_link_id_dict["PTRANS"].angle_list
  ideal, = [a.value_angle for a in link_list if a.atom_id_3 == "CD"
    or a.atom_id_1 == "CD"]
  assert first["angles"][("C", "N", "C07")] == ideal, first

def exercise_cis():
  """A cis model keeps omega at 0, as for alpha-peptides."""
  pdb_inp = iotbx.pdb.input(source_info=None, lines=B3K_LEU)
  hierarchy = pdb_inp.construct_hierarchy()
  first, second = hierarchy.only_chain().residue_groups()
  site_c = first.only_atom_group().get_atom("C").xyz
  site_n = second.only_atom_group().get_atom("N").xyz
  for atom in second.atoms():
    atom.xyz = matrix.rotate_point_around_axis(
      axis_point_1=site_c, axis_point_2=site_n, point=atom.xyz, angle=180,
      deg=True)
  link, = link_restraints(hierarchy.as_pdb_string(
    crystal_symmetry=pdb_inp.crystal_symmetry()))
  assert link["omega"] == ("CB", "C", "N", "CA", 0), link

def exercise_cis_trans_specification():
  """A specification selects the CA of a residue, bonded to N or not."""
  link, = link_restraints(ALA_XCP, phil_str="""
pdb_interpretation.apply_cis_trans_specification {
  cis_trans_mod = cis
  residue_selection = "resseq 14"
}""")
  assert link["omega"] == ("CA", "C", "N", "CB", 0), link

def exercise_peptide_plane():
  link, = link_restraints(ALA_XCP, phil_str="""
pdb_interpretation.peptide_link.apply_peptide_plane = True""")
  assert set(["CA", "C", "O", "N", "CB"]) in link["planes"], link

def exercise_long_bond():
  """Residues too far apart to see the bond are linked from C to N."""
  hierarchy = iotbx.pdb.input(
    source_info=None, lines=B3K_LEU).construct_hierarchy()
  first, second = hierarchy.only_chain().residue_groups()
  site_c = matrix.col(first.only_atom_group().get_atom("C").xyz)
  site_n = matrix.col(second.only_atom_group().get_atom("N").xyz)
  shift = (site_n - site_c).normalize() * 1.4
  for atom in second.atoms():
    atom.xyz = matrix.col(atom.xyz) + shift
  link, = link_restraints(CRYST1 + hierarchy.as_pdb_string())
  assert link["bond"] == ("C", "N"), link
  assert link["omega"] == ("CB", "C", "N", "CA", 180), link

def exercise_caps():
  """The links of caps use the atoms bonded in the beta-amino acid."""
  link, = link_restraints(ACE_XPC)
  assert link["bond"] == ("C", "N"), link
  assert set(link["angles"]) == set([
    ("O", "C", "N"), ("CH3", "C", "N"), ("C", "N", "CB")]), link
  assert link["omega"] == ("CH3", "C", "N", "CB", 180), link
  assert set(["CH3", "C", "O", "N", "CB"]) in link["planes"], link
  # FOR: O takes the place of CH3
  lines = [line.replace("ACE", "FOR") for line in ACE_XPC.splitlines()
    if line[12:16].strip() != "CH3"]
  link, = link_restraints("\n".join(lines))
  assert link["angles"] == {("O", "C", "N"): 123, ("C", "N", "CB"): 121.7}, \
    link
  assert link["omega"] == ("O", "C", "N", "CB", 0), link
  link, = link_restraints(B3Y_NH2)
  assert set(link["angles"]) == set([
    ("O", "C", "N"), ("CB", "C", "N")]), link
  assert set(["CB", "C", "O", "N"]) in link["planes"], link
  # NME: N and CA of LEU, its methyl group is named C
  lines = [line.replace("CA  LEU", "C   NME").replace("LEU", "NME")
    for line in B3K_LEU.splitlines()
    if line[17:20] != "LEU" or line[12:16].strip() in ("N", "CA")]
  link, = link_restraints("\n".join(lines))
  assert set(link["angles"]) == set([
    ("O", "C", "N"), ("CB", "C", "N"), ("C", "N", "C")]), link

if (__name__ == "__main__"):
  exercise_names()
  exercise_side_chain()
  exercise_ordinary_residues()
  exercise_proline()
  exercise_cis()
  exercise_cis_trans_specification()
  exercise_peptide_plane()
  exercise_long_bond()
  exercise_caps()
  print("OK")
