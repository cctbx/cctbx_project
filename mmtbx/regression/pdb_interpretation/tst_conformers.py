import iotbx.cif
import iotbx.pdb
import libtbx.load_env
from mmtbx import monomer_library
import mmtbx.monomer_library.server
from mmtbx.monomer_library import pdb_interpretation
from libtbx.test_utils import show_diff
from io import StringIO
import copy

# 1yjp; the side chain of GLN 4 in two conformers, GLN 5 without its side
# chain
pdb_str = """\
CRYST1   21.937    4.866   23.477  90.00 107.08  90.00 P 1 21 1      2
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
ATOM     13  N   ASN A   3      -4.438   1.590   3.905  1.00 12.26           N
ATOM     14  CA  ASN A   3      -3.193   1.904   4.589  1.00 11.74           C
ATOM     15  C   ASN A   3      -1.955   1.332   3.895  1.00 11.10           C
ATOM     16  O   ASN A   3      -1.872   0.119   3.648  1.00 10.42           O
ATOM     17  CB  ASN A   3      -3.259   1.378   6.042  1.00 12.15           C
ATOM     18  CG  ASN A   3      -2.006   1.739   6.861  1.00 12.82           C
ATOM     19  OD1 ASN A   3      -1.702   2.925   7.072  1.00 15.05           O
ATOM     20  ND2 ASN A   3      -1.271   0.715   7.306  1.00 13.48           N
ATOM     21  N   GLN A   4      -1.005   2.228   3.598  1.00 10.29           N
ATOM     22  CA  GLN A   4       0.384   1.888   3.199  1.00 10.53           C
ATOM     23  C   GLN A   4       1.435   2.606   4.088  1.00 10.24           C
ATOM     24  O   GLN A   4       1.547   3.843   4.115  1.00  8.86           O
ATOM     25  CB AGLN A   4       0.656   2.148   1.711  0.60  9.80           C
ATOM     25  CB BGLN A   4       0.956   2.148   1.711  0.40  9.80           C
ATOM     26  CG AGLN A   4       1.944   1.458   1.213  0.60 10.25           C
ATOM     26  CG BGLN A   4       2.244   1.458   1.213  0.40 10.25           C
ATOM     27  CD AGLN A   4       2.504   2.044  -0.089  0.60 12.43           C
ATOM     27  CD BGLN A   4       2.804   2.044  -0.089  0.40 12.43           C
ATOM     28  OE1AGLN A   4       2.744   3.268  -0.190  0.60 14.62           O
ATOM     28  OE1BGLN A   4       3.044   3.268  -0.190  0.40 14.62           O
ATOM     29  NE2AGLN A   4       2.750   1.161  -1.091  0.60  9.05           N
ATOM     29  NE2BGLN A   4       3.050   1.161  -1.091  0.40  9.05           N
ATOM     30  N   GLN A   5       2.154   1.821   4.871  1.00 10.38           N
ATOM     31  CA  GLN A   5       3.270   2.361   5.640  1.00 11.39           C
ATOM     32  C   GLN A   5       4.594   1.768   5.172  1.00 11.52           C
ATOM     33  O   GLN A   5       4.768   0.546   5.054  1.00 12.05           O
ATOM     39  N   ASN A   6       5.514   2.664   4.856  1.00 11.99           N
ATOM     40  CA  ASN A   6       6.831   2.310   4.318  1.00 12.30           C
ATOM     41  C   ASN A   6       7.854   2.761   5.324  1.00 13.40           C
ATOM     42  O   ASN A   6       8.219   3.943   5.374  1.00 13.92           O
ATOM     43  CB  ASN A   6       7.065   3.016   2.993  1.00 12.13           C
ATOM     44  CG  ASN A   6       5.961   2.735   2.003  1.00 12.77           C
ATOM     45  OD1 ASN A   6       5.798   1.604   1.551  1.00 14.27           O
ATOM     46  ND2 ASN A   6       5.195   3.747   1.679  1.00 10.07           N
ATOM     47  N   TYR A   7       8.292   1.817   6.147  1.00 14.70           N
ATOM     48  CA  TYR A   7       9.159   2.144   7.299  1.00 15.18           C
ATOM     49  C   TYR A   7      10.603   2.331   6.885  1.00 15.91           C
ATOM     50  O   TYR A   7      11.041   1.811   5.855  1.00 15.76           O
ATOM     51  CB  TYR A   7       9.061   1.065   8.369  1.00 15.35           C
ATOM     52  CG  TYR A   7       7.665   0.929   8.902  1.00 14.45           C
ATOM     53  CD1 TYR A   7       6.771   0.021   8.327  1.00 15.68           C
ATOM     54  CD2 TYR A   7       7.210   1.756   9.920  1.00 14.80           C
ATOM     55  CE1 TYR A   7       5.480  -0.094   8.796  1.00 13.46           C
ATOM     56  CE2 TYR A   7       5.904   1.649  10.416  1.00 14.33           C
ATOM     57  CZ  TYR A   7       5.047   0.729   9.831  1.00 15.09           C
ATOM     58  OH  TYR A   7       3.766   0.589  10.291  1.00 14.39           O
ATOM     59  OXT TYR A   7      11.358   2.999   7.612  1.00 17.49           O
HETATM   61  O   HOH A   8      -6.471   5.227   7.124  1.00 22.62           O
HETATM   62  O   HOH A   9      10.431   1.858   3.216  1.00 19.71           O
HETATM   63  O   HOH A  10     -11.286   1.756  -1.468  1.00 17.08           O
HETATM   64  O   HOH A  11      11.808   4.179   9.970  1.00 23.99           O
HETATM   65  O   HOH A  12      13.605   1.327   9.198  1.00 26.17           O
HETATM   66  O   HOH A  13      -2.749   3.429  10.024  1.00 39.15           O
HETATM   67  O   HOH A  14      -1.500   0.682  10.967  1.00 43.49           O
"""

# a modification of ASN that adds a torsion on atoms the model has
mod_cif_str = """\
data_mod_list
loop_
_chem_mod.id
_chem_mod.name
_chem_mod.comp_id
_chem_mod.group_id
TSTASN 'for this test' ASN .
data_mod_TSTASN
loop_
_chem_mod_tor.mod_id
_chem_mod_tor.function
_chem_mod_tor.id
_chem_mod_tor.atom_id_1
_chem_mod_tor.atom_id_2
_chem_mod_tor.atom_id_3
_chem_mod_tor.atom_id_4
_chem_mod_tor.new_value_angle
_chem_mod_tor.new_value_angle_esd
_chem_mod_tor.new_period
TSTASN add tst C CA CB CG 60.0 15.0 3
"""

def process_and_show(keep_monomer_mappings, lines, log, resseq_to_empty,
      peptide_link):
  """
  Process a model and list its restraints.

  Parameters
  ----------
  keep_monomer_mappings : bool
      True makes every residue build its own proxies in every conformer.
  lines : str
      The model in PDB format.
  log : file-like or None
  resseq_to_empty : int or None
      The number of a residue whose atoms are removed from its atom group.
  peptide_link : dict
      Values for parameters of the peptide_link scope.

  Returns
  -------
  str
      The restraints, as geometry_restraints.manager.show_sorted() writes
      them.
  """
  params = pdb_interpretation.master_params.extract()
  # equal chains are both to be interpreted
  params.use_ncs_to_build_restraints = False
  for name, value in peptide_link.items():
    assert hasattr(params.peptide_link, name)
    setattr(params.peptide_link, name, value)
  mon_lib_srv = monomer_library.server.server()
  mon_lib_srv.process_cif_object(
    cif_object=iotbx.cif.reader(input_string=mod_cif_str).model())
  pdb_inp = iotbx.pdb.input(source_info=None, lines=lines)
  hierarchy = pdb_inp.construct_hierarchy()
  for residue_group in hierarchy.residue_groups():
    if (residue_group.resseq_as_int() == resseq_to_empty):
      atom_group = residue_group.only_atom_group()
      for atom in atom_group.atoms():
        atom_group.remove_atom(atom)
  processed = pdb_interpretation.process(
    mon_lib_srv=mon_lib_srv,
    ener_lib=monomer_library.server.ener_lib(),
    params=params,
    pdb_hierarchy=hierarchy,
    crystal_symmetry=pdb_inp.crystal_symmetry(),
    keep_monomer_mappings=keep_monomer_mappings,
    log=log)
  geo = processed.geometry_restraints_manager()
  geo_str = StringIO()
  geo.show_sorted(
    sites_cart=processed.all_chain_proxies.sites_cart,
    site_labels=[atom.id_str()
      for atom in processed.all_chain_proxies.pdb_atoms],
    f=geo_str)
  return geo_str.getvalue()

def compare_with_all_proxies(lines=pdb_str, with_log=True,
      resseq_to_empty=None, peptide_link={}, chain_id="A", only_in_a=[]):
  """
  Process a model with the skip of repeated proxies and without it, and
  compare the restraints and the log.

  Parameters
  ----------
  lines : str
      The model in PDB format.
  with_log : bool
      False processes without a log.
  resseq_to_empty : int or None
      The number of a residue whose atoms are removed from its atom group.
  peptide_link : dict
      Values for parameters of the peptide_link scope.
  chain_id : str
      The chain that the returned lists are of.
  only_in_a : list of int
      The numbers of the residues that conformer B does not have.

  Returns
  -------
  own_proxies_in_b : list of int
      The numbers of the residues that built their own proxies in
      conformer B, with the skip.
  links_in_b : list of int
      The numbers of the residues that built their link to the previous
      residue in conformer B, with the skip.
  geo_str : str
      The restraints.
  log_lines : list of str
      The log, without the lines that give a time.
  """
  own_angles = {}
  link_angles = {}
  logs = {}
  geo_strs = {}
  constructor = pdb_interpretation.add_angle_proxies.__init__
  templates_type = pdb_interpretation.residue_proxy_templates
  add_or_record = templates_type.add_or_record
  add_or_record_link = templates_type.add_or_record_link
  def where(mm):
    return (mm.pdb_residue.parent().parent().id, mm.conf_altloc,
      mm.pdb_residue.resseq_as_int())
  def in_conformer(calls, altloc):
    return [resseq for chain,conformer,resseq in calls
      if (chain, conformer) == (chain_id, altloc)]
  for keep_monomer_mappings in [False, True]:
    calls = []
    link_calls = []
    def counting_constructor(self, **keyword_args):
      # the proxies of a residue itself have no second mapping
      if (keyword_args["m_j"] is None):
        calls.append(where(keyword_args["m_i"]))
      else:
        link_calls.append(where(keyword_args["m_j"]))
      constructor(self, **keyword_args)
    def counting_add_or_record(self, mm):
      # proxies taken from those of an earlier residue count as built
      result = add_or_record(self, mm)
      if (result is None):
        calls.append(where(mm))
      return result
    def counting_add_or_record_link(self, m_i, m_j):
      # so do those taken from an earlier link
      result = add_or_record_link(self, m_i=m_i, m_j=m_j)
      if (result[0] is not None):
        link_calls.append(where(m_j))
      return result
    log = None
    if (with_log): log = StringIO()
    pdb_interpretation.add_angle_proxies.__init__ = counting_constructor
    templates_type.add_or_record = counting_add_or_record
    templates_type.add_or_record_link = counting_add_or_record_link
    try:
      geo_strs[keep_monomer_mappings] = process_and_show(
        keep_monomer_mappings=keep_monomer_mappings, lines=lines, log=log,
        resseq_to_empty=resseq_to_empty, peptide_link=peptide_link)
    finally:
      pdb_interpretation.add_angle_proxies.__init__ = constructor
      templates_type.add_or_record = add_or_record
      templates_type.add_or_record_link = add_or_record_link
    own_angles[keep_monomer_mappings] = calls
    link_angles[keep_monomer_mappings] = link_calls
    logs[keep_monomer_mappings] = []
    if (with_log):
      for line in log.getvalue().splitlines():
        if (line.find("Time") < 0 and line.find("restraints added in") < 0):
          logs[keep_monomer_mappings].append(line)
  assert not show_diff(geo_strs[False], geo_strs[True])
  assert not show_diff("\n".join(logs[False]), "\n".join(logs[True]))
  residues_a = sorted(set(in_conformer(own_angles[True], "A")))
  assert in_conformer(own_angles[True], "B") == [
    resseq for resseq in residues_a if resseq not in only_in_a]
  links_a = in_conformer(link_angles[True], "A")
  assert len(links_a) > 0
  for keep_monomer_mappings in [False, True]:
    assert in_conformer(
      own_angles[keep_monomer_mappings], "A") == residues_a
    assert in_conformer(link_angles[keep_monomer_mappings], "A") == links_a
  return (in_conformer(own_angles[False], "B"),
    in_conformer(link_angles[False], "B"), geo_strs[False], logs[False])

def exercise_conformers():
  """
  In the second conformer the residues without altloc atoms do not build
  their own proxies again, except TYR 7, which the constructor modifies
  (OXT): its monomer is a copy. A link is not built again between two
  residues that do not build their own. Restraints and log, with the
  counts that the residues and links take over from the first conformer,
  are those of building all proxies.
  """
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies()
  assert own_proxies_in_b == [4, 7]
  assert links_in_b == [4, 5, 7]
  # 54 bonds per conformer, 5 of them with an altloc atom of GLN 4
  assert log_lines.count(
    "          bond proxies already assigned to first conformer: 49") == 1
  # GLN 5 without its side chain, in both conformers
  for line in ["          Unresolved non-hydrogen bonds: 5",
               "          Unresolved non-hydrogen angles: 7",
               "          Unresolved non-hydrogen dihedrals: 3",
               "          Unresolved non-hydrogen chiralities: 1",
               "          Unresolved non-hydrogen planarities: 4"]:
    assert log_lines.count(line) == 2, line

def link_with_n_ca_c(link, value_angle, value_angle_esd):
  """
  A copy of a link with one more angle: N-CA-C of its first residue.

  Parameters
  ----------
  link : object
      A link of the monomer library.
  value_angle, value_angle_esd : float

  Returns
  -------
  object
  """
  angle = copy.copy(link.angle_list[0])
  angle.atom_1_comp_id = 1
  angle.atom_2_comp_id = 1
  angle.atom_3_comp_id = 1
  angle.atom_id_1 = "N"
  angle.atom_id_2 = "CA"
  angle.atom_id_3 = "C"
  angle.value_angle = value_angle
  angle.value_angle_esd = value_angle_esd
  result = copy.copy(link)
  result.angle_list = list(link.angle_list) + [angle]
  return result

def exercise_resolved_conflict():
  """
  After a registry has resolved a conflict, a proxy can meet another one
  there: every residue builds its own proxies again. First with a
  conflict: the link GLN 5 - ASN 6 is given an N-CA-C angle of GLN 5,
  which replaces the residue's own and conflicts with it once more in
  the second conformer. Then for each registry, by starting its count of
  resolved conflicts at 1. Every link is built again too.
  """
  all_residues = list(range(1, 15))
  all_links = list(range(2, 8))
  get_lib_link = pdb_interpretation.get_lib_link
  def get_lib_link_with_angle(mon_lib_srv, m_i, m_j, **keyword_args):
    result = get_lib_link(
      mon_lib_srv=mon_lib_srv, m_i=m_i, m_j=m_j, **keyword_args)
    if (    m_j.pdb_residue.resseq_as_int() == 6
        and not keyword_args.get("include_peptide_plane", False)):
      result = link_with_n_ca_c(result, 100., 3.)
    return result
  pdb_interpretation.get_lib_link = get_lib_link_with_angle
  try:
    own_proxies_in_b, links_in_b, geo_str, log_lines = \
      compare_with_all_proxies()
  finally:
    pdb_interpretation.get_lib_link = get_lib_link
  assert own_proxies_in_b == all_residues
  assert links_in_b == all_links
  assert log_lines.count(
    "  Number of resolved angle restraint conflicts: 2") == 1
  registries_type = pdb_interpretation.geometry_restraints_proxy_registries
  registries_constructor = registries_type.__init__
  try:
    for name in ["angle", "dihedral", "const_dihedral", "chirality",
                 "planarity"]:
      def registries_with_conflict(self, **keyword_args):
        registries_constructor(self, **keyword_args)
        getattr(self, name).n_resolved_conflicts = 1
      registries_type.__init__ = registries_with_conflict
      own_proxies_in_b, links_in_b, geo_str, log_lines = \
        compare_with_all_proxies()
      assert own_proxies_in_b == all_residues, name
      assert links_in_b == all_links, name
  finally:
    registries_type.__init__ = registries_constructor

def exercise_link_with_modification():
  """
  A link to the previous residue can modify a mapping (the glycosidic
  links of the monomer library do). Here the link GLN 5 - ASN 6 is given,
  in the second conformer, a modification that adds a torsion to ASN 6.
  The link is another object than in the first conformer and is built;
  ASN 6 then builds its own proxies there, and the torsion is new.
  """
  get_lib_link = pdb_interpretation.get_lib_link
  def get_lib_link_with_modification(mon_lib_srv, m_i, m_j, **keyword_args):
    result = get_lib_link(
      mon_lib_srv=mon_lib_srv, m_i=m_i, m_j=m_j, **keyword_args)
    if (    m_j.pdb_residue.resseq_as_int() == 6
        and m_j.conf_altloc == "B"
        and not keyword_args.get("include_peptide_plane", False)):
      result = copy.copy(result)
      result.chem_link = copy.copy(result.chem_link)
      result.chem_link.mod_id_2 = "TSTASN"
    return result
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies()
  n_dihedrals = geo_str.count("\ndihedral pdb=")
  pdb_interpretation.get_lib_link = get_lib_link_with_modification
  try:
    own_proxies_in_b, links_in_b, geo_str, log_lines = \
      compare_with_all_proxies()
  finally:
    pdb_interpretation.get_lib_link = get_lib_link
  assert own_proxies_in_b == [4, 6, 7]
  assert links_in_b == [4, 5, 6, 7]
  assert geo_str.count("\ndihedral pdb=") == n_dihedrals + 1

def exercise_library_change_between_conformers():
  """
  A monomer library file can be read between two conformers and change
  how atom names are understood. Here ND2 of ASN 2 is named XD2, and XD2
  becomes a synonym of ND2 when the second conformer starts: ASN 2 has
  another expected atom there, builds its own proxies and its links,
  and gets the angles with that atom.
  """
  lines = pdb_str.replace(" ND2 ASN A   2 ", " XD2 ASN A   2 ")
  assert lines != pdb_str
  mapping_constructor = pdb_interpretation.monomer_mapping.__init__
  def constructor_after_a_library_change(self, **keyword_args):
    if (not keyword_args["is_first_conformer_in_chain"]):
      synonyms = keyword_args["mon_lib_srv"].comp_synonym_atom_list_dict
      synonyms["ASN"]["XD2"] = "ND2"
    mapping_constructor(self, **keyword_args)
  pdb_interpretation.monomer_mapping.__init__ \
    = constructor_after_a_library_change
  try:
    own_proxies_in_b, links_in_b, geo_str, log_lines = \
      compare_with_all_proxies(lines=lines)
  finally:
    pdb_interpretation.monomer_mapping.__init__ = mapping_constructor
  assert own_proxies_in_b == [2, 4, 7]
  assert links_in_b == [2, 3, 4, 5, 7]
  assert geo_str.count('pdb=" XD2 ASN A   2 "') > 0

def exercise_residue_without_atoms():
  """
  An atom group whose atoms were all removed gives a residue without
  atoms, which has a mapping but no first atom to find it by. It is
  processed as before, and so are the links to it and from it (without
  a log: the log of such a model raises).
  """
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies(with_log=False, resseq_to_empty=5)
  assert own_proxies_in_b == [4, 5, 7]
  assert links_in_b == [4, 5, 6, 7]
  assert geo_str.count('GLN A   5 "') == 0
  assert geo_str.count('GLN A   4 "') > 0

def without(text):
  """
  The model without some of its atoms.

  Parameters
  ----------
  text : str
      What the lines of these atoms have, as in a PDB file.

  Returns
  -------
  str
      The model in PDB format.
  """
  return "".join([line for line in pdb_str.splitlines(True)
    if line.find(text) < 0])

def exercise_link_counts():
  """
  A link that is not built again in the second conformer is counted
  there as in the first: the links to ASN 2, ASN 3 and ASN 6. Here with
  an atom of the link to ASN 3 missing, and with peptide planes.
  """
  for lines,peptide_link,counts in [
        (without(" C   ASN A   2 "), {},
          ["Unresolved chain links: 1",
           "Unresolved chain link angles: 3",
           "Unresolved chain link dihedrals: 4",
           "bond proxies already assigned to first conformer: 46"]),
        (pdb_str, dict(apply_peptide_plane=True),
          ["Link IDs: {'TRANS': 6, 'peptide plane': 6, None: 7}"])]:
    own_proxies_in_b, links_in_b, geo_str, log_lines = \
      compare_with_all_proxies(lines=lines, peptide_link=peptide_link)
    assert own_proxies_in_b == [4, 7]
    assert links_in_b == [4, 5, 7]
    for line in counts:
      n = 2
      if (line.startswith("bond proxies")): n = 1
      assert log_lines.count("          " + line) == n, line

def exercise_link_without_template():
  """
  A link with a bond too long and a cis peptide leave no proxies for
  like links, and are built again in the second conformer. Here without
  ASN 2, so that GLY 1 and ASN 3 are too far apart, and with every
  peptide taken as cis.
  """
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies(lines=without(" ASN A   2 "))
  assert own_proxies_in_b == [4, 7]
  assert links_in_b == [3, 4, 5, 7]
  assert log_lines.count("          Chain breaks: 1") == 2
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies(peptide_link=dict(cis_threshold=179.9))
  assert own_proxies_in_b == [4, 7]
  assert links_in_b == [2, 3, 4, 5, 6, 7]
  assert log_lines.count("          Link IDs: {'CIS': 6, None: 7}") == 2

def two_chains(gap_before=None):
  """
  The model with a second chain B that is a copy of chain A, 40 A away.

  Parameters
  ----------
  gap_before : int or None
      The number of the residue of chain B from which on the chain is 10 A
      further away.

  Returns
  -------
  str
      The model in PDB format.
  """
  lines = pdb_str.splitlines()
  result = lines[:1]
  for chain_id in "AB":
    for line in lines[1:]:
      z = float(line[46:54])
      if (chain_id == "B"):
        z += 40
        if (gap_before is not None and int(line[22:26]) >= gap_before):
          z += 10
      result.append("%s%s%s%8.3f%s" % (
        line[:21], chain_id, line[22:46], z, line[54:]))
    result.append("TER")
  return "\n".join(result)

def exercise_link_of_second_chain():
  """
  In the first conformer of a second chain, a copy, the links take their
  proxies from those of the first chain. The second conformer does not
  build them again between residues that do not build their own. With a
  gap between ASN 2 and ASN 3, that link does not take the proxies of the
  first chain, and is built in both conformers.
  """
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies(lines=two_chains(), chain_id="B")
  assert own_proxies_in_b == [4, 7]
  assert links_in_b == [4, 5, 7]
  assert log_lines.count(
    "          bond proxies already assigned to first conformer: 49") == 2
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies(lines=two_chains(gap_before=3), chain_id="B")
  assert own_proxies_in_b == [4, 7]
  assert links_in_b == [3, 4, 5, 7]
  assert log_lines.count("          Chain breaks: 1") == 2

def exercise_other_previous_residue():
  """
  With ASN 2 in the first conformer only, ASN 3 follows GLY 1 in the
  second. Both are as in the first conformer, but their link is not one
  of the first conformer: it is built, with a bond too long.
  """
  own_proxies_in_b, links_in_b, geo_str, log_lines = \
    compare_with_all_proxies(
      lines=pdb_str.replace(" ASN A   2 ", "AASN A   2 "), only_in_a=[2])
  assert own_proxies_in_b == [4, 7]
  assert links_in_b == [3, 4, 5, 7]
  assert log_lines.count("          Chain breaks: 1") == 1

def exercise_other_monomer_object():
  """
  A residue whose mapping has another monomer object in the second
  conformer than in the first, here a copy for ASN 3, builds its own
  proxies and its link to ASN 2 (the link of GLN 4 to it is built in
  any case).
  """
  mapping_constructor = pdb_interpretation.monomer_mapping.__init__
  def constructor_with_a_copy(self, **keyword_args):
    mapping_constructor(self, **keyword_args)
    if (    not keyword_args["is_first_conformer_in_chain"]
        and keyword_args["pdb_residue"].resseq_as_int() == 3):
      self.monomer = copy.copy(self.monomer)
  pdb_interpretation.monomer_mapping.__init__ = constructor_with_a_copy
  try:
    own_proxies_in_b, links_in_b, geo_str, log_lines = \
      compare_with_all_proxies()
  finally:
    pdb_interpretation.monomer_mapping.__init__ = mapping_constructor
  assert own_proxies_in_b == [3, 4, 7]
  assert links_in_b == [3, 4, 5, 7]

def exercise_link_proxy_present():
  """
  A link is built again if one of its proxies was not new in the first
  conformer. Here the link GLN 5 - ASN 6 has the N-CA-C angle of GLN 5
  with the values of the residue's own.
  """
  get_lib_link = pdb_interpretation.get_lib_link
  links = {}
  def get_lib_link_with_angle(mon_lib_srv, m_i, m_j, **keyword_args):
    result = get_lib_link(
      mon_lib_srv=mon_lib_srv, m_i=m_i, m_j=m_j, **keyword_args)
    if (   m_j.pdb_residue.resseq_as_int() != 6
        or keyword_args.get("include_peptide_plane", False)):
      return result
    if (result not in links):
      own = [a for a in m_i.monomer.angle_list
        if (a.atom_id_1, a.atom_id_2, a.atom_id_3) == ("N", "CA", "C")]
      assert len(own) == 1
      links[result] = link_with_n_ca_c(
        result, own[0].value_angle, own[0].value_angle_esd)
    return links[result]
  pdb_interpretation.get_lib_link = get_lib_link_with_angle
  try:
    own_proxies_in_b, links_in_b, geo_str, log_lines = \
      compare_with_all_proxies()
  finally:
    pdb_interpretation.get_lib_link = get_lib_link
  assert own_proxies_in_b == [4, 7]
  assert links_in_b == [4, 5, 6, 7]

def run():
  exercise_conformers()
  exercise_resolved_conflict()
  exercise_link_with_modification()
  exercise_library_change_between_conformers()
  exercise_residue_without_atoms()
  exercise_link_counts()
  exercise_link_without_template()
  exercise_link_of_second_chain()
  exercise_other_previous_residue()
  exercise_other_monomer_object()
  exercise_link_proxy_present()
  print("OK")

if (__name__ == "__main__"):
  if (libtbx.env.find_in_repositories(relative_path="chem_data") is None):
    print("Skipping tst_conformers.py: chem_data directory not available")
  else:
    run()
