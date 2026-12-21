import iotbx.cif
import iotbx.pdb
import libtbx.load_env
from mmtbx import monomer_library
import mmtbx.monomer_library.server
from mmtbx.monomer_library import pdb_interpretation
from mmtbx.regression import model_1yjp
from libtbx.test_utils import show_diff
from libtbx import group_args
from scitbx import matrix
from io import StringIO
import copy

# 1yjp; ASN 2, 3 and 6 have the same atoms in the same order, GLN 5 is
# without its side chain, TYR 7 has OXT
pdb_str = "\n".join([line for line in model_1yjp.splitlines()
  if line.startswith("CRYST1")
  or (line.startswith("ATOM") and line[12:26] not in (
    " CB  GLN A   5", " CG  GLN A   5", " CD  GLN A   5",
    " OE1 GLN A   5", " NE2 GLN A   5"))]) + "\n"

# a modification that adds a torsion to ASN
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

REGISTRIES = ("bond_simple", "angle", "dihedral", "const_dihedral",
  "chirality", "planarity")

def registries_state(registries):
  "what the registries hold after the residues have made their proxies"
  def fields(p):
    result = []
    for name in ("i_seqs", "distance_ideal", "angle_ideal", "volume_ideal",
                 "both_signs", "weight", "weights", "periodicity",
                 "alt_angle_ideals", "slack", "limit", "top_out",
                 "origin_id"):
      value = getattr(p, name, None)
      if name in ("i_seqs", "weights") and value is not None:
        value = list(value)
      result.append(str(value))
    return " ".join(result)
  lines = []
  for name in REGISTRIES:
    r = getattr(registries, name)
    lines.append("%s %d" % (name, r.n_resolved_conflicts))
    for p in r.proxies:
      lines.append(fields(p))
    # of the last model only
    for label, n in zip(r.source_labels, r.source_n_expected_atoms):
      lines.append("%s | %d" % (label, n))
    lines.append(str(r.table))
  return "\n".join(lines)

def process(lines, keep_monomer_mappings, peptide_link={}, cis=None,
      link_distance_cutoff="default", asn_angle_twice=False):
  """
  Process a model.

  Parameters
  ----------
  lines : str
      The model in PDB format. The atoms of a residue keep their order.
  keep_monomer_mappings : bool
      True makes every residue and every link build its proxies.
  peptide_link : dict
      Values for parameters of the peptide_link scope.
  cis : str or None
      The selection of a residue whose peptide link is specified as cis.
  link_distance_cutoff : float or None
      Another value for this parameter, unless "default".
  asn_angle_twice : bool
      True gives the ASN of the monomer library its N-CA-C angle twice.

  Returns
  -------
  state : str
      The proxies of the registries with their source labels, and the
      tables.
  log_lines : list of str
      The log, without the lines that give a time.
  how : list of tuple
      Per call of residue_proxy_templates.add_or_record(): the number of
      the model (0 for the first), the chain, the number of the residue,
      and "template" (proxies added from a recording), "recorded" (made
      into recording registries), "own monomer" (made by a residue whose
      monomer object is a modified copy) or "made".
  how_links : list of tuple
      The same per call of add_or_record_link(), with the number of the
      second residue of the link; "own monomer" if either residue has
      one.
  """
  how = []
  how_links = []
  templates_type = pdb_interpretation.residue_proxy_templates
  add_or_record = templates_type.add_or_record
  add_or_record_link = templates_type.add_or_record_link
  def note(how, self, mms, added, registries):
    if (added): kind = "template"
    elif (registries is not self.registries): kind = "recorded"
    elif (True in [mm.monomer_is_own_copy for mm in mms]):
      kind = "own monomer"
    else: kind = "made"
    mm = mms[-1]
    chain = mm.pdb_residue.parent().parent()
    model = chain.parent()
    i_model = list(model.parent().models()).index(model)
    how.append((i_model, chain.id, mm.pdb_residue.resseq_as_int(), kind))
  def add_or_record_noting_how(self, mm):
    result = add_or_record(self, mm)
    note(how, self, [mm], result is None, result)
    return result
  def add_or_record_link_noting_how(self, m_i, m_j):
    unresolved, registries = add_or_record_link(self, m_i=m_i, m_j=m_j)
    note(how_links, self, [m_i, m_j], unresolved is not None, registries)
    return unresolved, registries
  pdb_inp = iotbx.pdb.input(source_info=None, lines=lines)
  params = pdb_interpretation.master_params.extract()
  # equal chains are both to be interpreted
  params.use_ncs_to_build_restraints = False
  if (link_distance_cutoff != "default"):
    params.link_distance_cutoff = link_distance_cutoff
  for name, value in peptide_link.items():
    assert hasattr(params.peptide_link, name)
    setattr(params.peptide_link, name, value)
  if (cis is not None):
    params.apply_cis_trans_specification[0].cis_trans_mod = "cis"
    params.apply_cis_trans_specification[0].residue_selection = cis
  log = StringIO()
  mon_lib_srv = monomer_library.server.server()
  mon_lib_srv.process_cif_object(
    cif_object=iotbx.cif.reader(input_string=mod_cif_str).model())
  if (asn_angle_twice):
    asn = mon_lib_srv.get_comp_comp_id_direct(comp_id="ASN")
    n_ca_c = [a for a in asn.angle_list
      if (a.atom_id_1, a.atom_id_2, a.atom_id_3) == ("N", "CA", "C")]
    assert len(n_ca_c) == 1
    asn.angle_list.append(n_ca_c[0])
  templates_type.add_or_record = add_or_record_noting_how
  templates_type.add_or_record_link = add_or_record_link_noting_how
  try:
    processed = pdb_interpretation.process(
      mon_lib_srv=mon_lib_srv,
      ener_lib=monomer_library.server.ener_lib(),
      params=params,
      pdb_hierarchy=pdb_inp.construct_hierarchy(sort_atoms=False),
      crystal_symmetry=pdb_inp.crystal_symmetry(),
      keep_monomer_mappings=keep_monomer_mappings,
      log=log)
  finally:
    templates_type.add_or_record = add_or_record
    templates_type.add_or_record_link = add_or_record_link
  state = registries_state(
    processed.all_chain_proxies.geometry_proxy_registries)
  log_lines = [line for line in log.getvalue().splitlines()
    if (line.find("Time") < 0 and line.find("restraints added in") < 0)]
  return state, log_lines, how, how_links

def compare_with_proxies_made_one_by_one(lines=pdb_str, state_lines=None,
      **keyword_args):
  """
  Process a model with the templates and without, and compare the
  registries and the log.

  Parameters
  ----------
  state_lines : list or None
      Gets the lines of the state of the registries.

  Returns
  -------
  how, how_links : list of tuple
      How the residues and the links got their proxies with the
      templates: see process().
  log_lines : list of str
  """
  state, log_lines, how, how_links = process(
    lines=lines, keep_monomer_mappings=False, **keyword_args)
  if (state_lines is not None): state_lines.extend(state.splitlines())
  state_ref, log_lines_ref, how_ref, how_links_ref = process(
    lines=lines, keep_monomer_mappings=True, **keyword_args)
  assert how_ref == []
  assert how_links_ref == []
  assert not show_diff(state, state_ref)
  assert not show_diff("\n".join(log_lines), "\n".join(log_lines_ref))
  return how, how_links, log_lines

def resseqs(how, kind, i_model=0, chain_id="A"):
  return [resseq for i, c, resseq, k in how
    if k == kind and i == i_model and c == chain_id]

def two_chains(move={}, modified="B", without=[], without_in_modified=[],
      rename={}):
  """
  The model with a second chain B that is a copy of chain A, 40 A away.
  Chain A has the first link of each kind, whose proxies are recorded;
  chain B has links that take the recordings.

  Parameters
  ----------
  move : dict
      Other coordinates for atoms of one chain: {(name, number of the
      residue): site}, with the name as in a PDB file; sites are those of
      chain A.
  modified : str
      The chain with the moved atoms.
  without : list
      Atoms that both chains lack: (name, number of the residue).
  without_in_modified : list
      Atoms that the modified chain lacks.
  rename : dict
      Other names for residues of the modified chain, by their numbers.

  Returns
  -------
  str
      The model in PDB format.
  """
  lines = [line for line in pdb_str.splitlines()
    if line.startswith("CRYST1")
    or (line[12:16], int(line[22:26])) not in without]
  result = lines[:1]
  for i_chain, chain_id in enumerate("AB"):
    for line in lines[1:]:
      atom = (line[12:16], int(line[22:26]))
      site = [float(line[30+8*i:38+8*i]) for i in range(3)]
      resname = line[17:20]
      if (chain_id == modified):
        if (atom in without_in_modified): continue
        site = move.get(atom, site)
        resname = rename.get(atom[1], resname)
      result.append("%s%s %s%s%8.3f%8.3f%8.3f%s" % (
        line[:17], resname, chain_id, line[22:30], site[0], site[1],
        site[2]+40*i_chain, line[54:]))
    result.append("TER")
  return "\n".join(result)

def site_of(name, resseq):
  for line in pdb_str.splitlines()[1:]:
    if (line[12:16] == name and int(line[22:26]) == resseq):
      return [float(line[30+8*i:38+8*i]) for i in range(3)]
  raise RuntimeError("no such atom")

def on_twofold_axis(lines, atom, with_its_chain=False):
  """
  The model in P 1 2 1 with an atom, given as in a PDB file, on an axis:
  the atom alone, or its chain moved as a whole.
  """
  lines = lines.replace("P 1 21 1", "P 1 2 1 ").splitlines()
  i = [line[12:26] for line in lines].index(atom)
  x, z = float(lines[i][30:38]), float(lines[i][46:54])
  for j, line in enumerate(lines):
    if (j == i or (with_its_chain and line.startswith("ATOM")
                   and line[21] == atom[9])):
      lines[j] = "%s%8.3f%s%8.3f%s" % (line[:30], float(line[30:38]) - x,
        line[38:46], float(line[46:54]) - z, line[54:])
  return "\n".join(lines)

def turned(atoms, i_moved, dihedral):
  """
  {atom: site} with the first or the last of four atoms turned about the
  bond of the two in the middle, for a given dihedral angle.
  """
  sites = [site_of(*atom) for atom in atoms]
  turn = dihedral - matrix.dihedral_angle(sites=sites, deg=True)
  for angle in (turn, -turn):
    sites_turned = list(sites)
    sites_turned[i_moved] = matrix.rotate_point_around_axis(
      axis_point_1=sites[1], axis_point_2=sites[2], point=sites[i_moved],
      angle=angle, deg=True)
    if (abs(matrix.dihedral_angle(sites=sites_turned, deg=True)
            - dihedral) < 0.01):
      return {atoms[i_moved]: list(sites_turned[i_moved])}
  raise RuntimeError("no such site")

def ca_3_for_omega(omega):
  "{atom: site} with CA of ASN 3 where the omega of ASN 2 to ASN 3 is omega"
  return turned(
    [(" CA ", 2), (" C  ", 2), (" N  ", 3), (" CA ", 3)], 3, omega)

def residues_6_and_7_moved(shift):
  "{atom: site} with the atoms of ASN 6 and TYR 7 moved by a vector"
  result = {}
  for line in pdb_str.splitlines()[1:]:
    atom = (line[12:16], int(line[22:26]))
    if (atom[1] in (6, 7)):
      result[atom] = [x + d for x, d in zip(site_of(*atom), shift)]
  return result

def n_lines_with(log_lines, text):
  return len([line for line in log_lines if line.find(text) >= 0])

def exercise_repeated_residues():
  """
  ASN 3 and ASN 6 get the proxies ASN 2 has made. The other residues are
  the first of their kind: GLN 5 lacks atoms that GLN 4 has. TYR 7 has a
  monomer object of its own (the COO modification) and makes its proxies
  without leaving a recording; so does the link to it.
  """
  how, how_links, log_lines = compare_with_proxies_made_one_by_one()
  assert resseqs(how, "recorded") == [1, 2, 4, 5]
  assert resseqs(how, "template") == [3, 6]
  assert resseqs(how, "own monomer") == [7]
  assert resseqs(how_links, "recorded") == [2, 3, 4, 5, 6]
  assert resseqs(how_links, "own monomer") == [7]

def exercise_atom_order():
  """
  The same atoms in another order are another kind of residue: ASN 6
  with OD1 and ND2 exchanged makes its proxies itself.
  """
  lines = pdb_str.splitlines()
  i = [line[12:26] for line in lines].index(" OD1 ASN A   6")
  lines[i], lines[i+1] = lines[i+1], lines[i]
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines="\n".join(lines))
  assert resseqs(how, "recorded") == [1, 2, 4, 5, 6]
  assert resseqs(how, "template") == [3]

def exercise_special_position():
  """
  A residue with an atom on a special position makes its proxies itself
  and leaves or takes no recording: here ASN 2, which would leave one,
  or ASN 6, which would take one, with CG on a twofold axis. The same
  for a link: here those to and from ASN 3 of chain A or B, with its N
  on the axis.
  """
  for resseq, recorded, template in ((2, [1, 3, 4, 5], [6]),
                                     (6, [1, 2, 4, 5], [3])):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=on_twofold_axis(pdb_str, " CG  ASN A   %d" % resseq))
    assert resseqs(how, "made") == [resseq]
    assert resseqs(how, "recorded") == recorded
    assert resseqs(how, "template") == template
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=on_twofold_axis(
      two_chains(), " N   ASN B   3", with_its_chain=True))
  assert resseqs(how, "made", chain_id="B") == [3]
  assert resseqs(how_links, "made", chain_id="B") == [3, 4]
  assert resseqs(how_links, "template", chain_id="B") == [2, 5, 6]
  assert n_lines_with(log_lines, "Chain breaks: 1") == 0
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=on_twofold_axis(
      two_chains(), " N   ASN A   3", with_its_chain=True))
  assert resseqs(how_links, "made") == [3, 4]
  assert resseqs(how_links, "recorded", chain_id="B") == [3, 4]
  assert resseqs(how_links, "template", chain_id="B") == [2, 5, 6]

def add_angle(link, atoms, value_angle, value_angle_esd):
  "One more angle for a link; atoms: three of (1 or 2 for the residue, name)"
  angle = copy.copy(link.angle_list[0])
  ((angle.atom_1_comp_id, angle.atom_id_1),
   (angle.atom_2_comp_id, angle.atom_id_2),
   (angle.atom_3_comp_id, angle.atom_id_3)) = atoms
  angle.value_angle = value_angle
  angle.value_angle_esd = value_angle_esd
  link.angle_list = list(link.angle_list) + [angle]

def add_own_n_ca_c(link, mm, i_residue):
  "Gives a link the N-CA-C angle of one of its residues, with its values"
  own = [a for a in mm.monomer.angle_list
    if (a.atom_id_1, a.atom_id_2, a.atom_id_3) == ("N", "CA", "C")]
  assert len(own) == 1
  add_angle(link,
    [(i_residue, "N"), (i_residue, "CA"), (i_residue, "C")],
    own[0].value_angle, own[0].value_angle_esd)

def asn_to_asn(m_i, m_j):
  return m_i.pdb_residue.resname == "ASN" and m_j.pdb_residue.resname == "ASN"

class changed_links(object):
  """
  In its body, pdb_interpretation.get_lib_link gives, for each link
  object of two residues with is_changed(m_i, m_j), one copy of it,
  changed by change(link, m_i, m_j).
  """

  def __init__(self, change, is_changed=asn_to_asn):
    self.change = change
    self.is_changed = is_changed
    self.links = {}

  def get_lib_link(self, mon_lib_srv, m_i, m_j, **keyword_args):
    link = self.original(
      mon_lib_srv=mon_lib_srv, m_i=m_i, m_j=m_j, **keyword_args)
    if (   not self.is_changed(m_i, m_j)
        or keyword_args.get("include_peptide_plane", False)):
      return link
    if (id(link) not in self.links):
      changed = copy.copy(link)
      self.change(changed, m_i, m_j)
      # the link object is kept too: its id must stay its own
      self.links[id(link)] = (link, changed)
    return self.links[id(link)][1]

  def __enter__(self):
    self.original = pdb_interpretation.get_lib_link
    pdb_interpretation.get_lib_link = self.get_lib_link

  def __exit__(self, exception_type, exception, traceback):
    pdb_interpretation.get_lib_link = self.original

def to_residue(resseq, chain_id=None):
  "is_changed of changed_links for the links to the residues numbered resseq"
  def result(m_i, m_j):
    return (m_j.pdb_residue.resseq_as_int() == resseq
      and chain_id in (None, m_j.pdb_residue.parent().parent().id))
  return result

def exercise_proxy_present():
  """
  A registry can have a proxy of a residue before the residue makes its
  own: here the link to it has brought the N-CA-C angle. For ASN 6 that
  means making its proxies one by one instead of taking those of ASN 2.
  For ASN 2 it means that its recording is dropped: ASN 3 and ASN 6 make
  theirs, too.
  """
  for resseq, made, template in ((6, [6], [3]), (2, [3, 6], [])):
    with changed_links(
          lambda link, m_i, m_j: add_own_n_ca_c(link, m_j, 2),
          is_changed=to_residue(resseq)):
      how, how_links, log_lines = compare_with_proxies_made_one_by_one()
    assert resseqs(how, "made") == made
    assert resseqs(how, "recorded") == [1, 2, 4, 5]
    assert resseqs(how, "template") == template

def exercise_two_proxies_for_the_same_atoms():
  """
  A monomer can give an angle twice. The residue makes one proxy of the
  two, so no other residue may take its proxies from a recording of it:
  every ASN makes its own.
  """
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    asn_angle_twice=True)
  assert resseqs(how, "recorded") == [1, 2, 4, 5]
  assert resseqs(how, "made") == [3, 6]
  assert resseqs(how, "template") == []

def exercise_two_models():
  """
  The recordings of the first model serve the second one, whose proxies
  go into tables that start empty. TYR 7 has another monomer object in
  each model.
  """
  atoms = "\n".join(pdb_str.splitlines()[1:])
  lines = "\n".join([pdb_str.splitlines()[0],
    "MODEL        1", atoms, "ENDMDL", "MODEL        2", atoms, "ENDMDL"])
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=lines)
  assert resseqs(how, "template", i_model=0) == [3, 6]
  assert resseqs(how, "template", i_model=1) == [1, 2, 3, 4, 5, 6]
  assert resseqs(how, "own monomer", i_model=1) == [7]
  assert resseqs(how_links, "recorded", i_model=0) == [2, 3, 4, 5, 6]
  assert resseqs(how_links, "template", i_model=1) == [2, 3, 4, 5, 6]
  assert resseqs(how_links, "own monomer", i_model=1) == [7]

def exercise_links():
  """
  The links of chain B get the proxies those of chain A have made, except
  the link to TYR 7, whose monomer is its own. So they do with other
  values of the peptide link parameters.
  """
  for peptide_link in ({}, dict(apply_peptide_plane=True),
                       dict(apply_all_trans=True),
                       dict(omega_esd_override_value=3.),
                       dict(discard_omega=True),
                       dict(discard_psi_phi=False)):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains(), peptide_link=peptide_link)
    assert resseqs(how_links, "recorded") == [2, 3, 4, 5, 6]
    assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5, 6]
    assert resseqs(how_links, "own monomer", chain_id="B") == [7]
    assert resseqs(how, "template", chain_id="B") == [1, 2, 3, 4, 5, 6]
    assert n_lines_with(log_lines, "peptide plane") == (
      2 if "apply_peptide_plane" in peptide_link else 0)
  # TYR 7 without OXT has the monomer of the library, which has
  # dihedrals without esd
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(without=[(" OXT", 7)]))
  assert resseqs(how, "template", chain_id="B") == [1, 2, 3, 4, 5, 6, 7]
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5, 6, 7]
  # ASN 3 of chain B without an atom: other proxies for it, for the link
  # to it and for the link from it
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(without_in_modified=[(" OD1", 3)]))
  assert resseqs(how, "recorded", chain_id="B") == [3]
  assert resseqs(how_links, "recorded", chain_id="B") == [3, 4]
  # GLN 5 of chain B, without side chain, as GLY: the same atoms and
  # another monomer for the link to it; the link from it is like the
  # one from GLY 1
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(rename={5: "GLY"}))
  assert resseqs(how, "template", chain_id="B") == [1, 2, 3, 4, 5, 6]
  assert resseqs(how_links, "recorded", chain_id="B") == [5]
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 6]
  # a link with an atom that is not there: its counts of unresolved
  # bonds, angles and so on are those of the link of chain A
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(without=[(" C  ", 5)]))
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5, 6]
  assert n_lines_with(log_lines, "Unresolved chain links: 1") == 2

def exercise_later_conformer_and_own_monomer():
  """
  Residues and links of a later conformer of a chain, and those with a
  monomer object of their own, make their proxies themselves: nothing
  else of them is looked at. tst_conformers.py has models with
  conformers; TYR 7 of the model here has a monomer of its own.
  """
  templates = pdb_interpretation.residue_proxy_templates(
    geometry_proxy_registries="the registries",
    special_position_dict=None,
    sites_cart=None,
    link_distance_cutoff=None,
    peptide_link_params=None,
    link_recordings=True)
  lib_link = group_args(chem_link=group_args(mod_id_1=None, mod_id_2=None))
  later = group_args(is_first_conformer_in_chain=False, lib_link=lib_link)
  own = group_args(is_first_conformer_in_chain=True,
    monomer_is_own_copy=True, lib_link=lib_link)
  shared = group_args(is_first_conformer_in_chain=True,
    monomer_is_own_copy=False, lib_link=lib_link)
  for mm in (later, own):
    assert templates.add_or_record(mm) == "the registries"
  for m_i, m_j in ((later, None), (own, None), (shared, own)):
    assert templates.add_or_record_link(m_i=m_i, m_j=m_j) == (
      None, "the registries")
  assert templates.templates == {}

def exercise_cis_peptide():
  """
  A link that the model has as a cis peptide makes its proxies itself:
  the omega dihedral gets another ideal value. Here the omega of ASN 2 to
  ASN 3 is 0. In chain B, the link has the recording of chain A and does
  not use it; in chain A, it leaves no recording, and the link of chain B
  does. What counts as cis is a parameter.
  """
  cis = ca_3_for_omega(0.)
  # also with psi and phi: omega is not the first dihedral of the link
  for peptide_link in ({}, dict(discard_psi_phi=False)):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains(move=cis), peptide_link=peptide_link)
    assert resseqs(how_links, "made", chain_id="B") == [3]
    assert resseqs(how_links, "template", chain_id="B") == [2, 4, 5, 6]
    assert n_lines_with(log_lines, "'CIS': 1") == 1
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(move=cis, modified="A"))
  assert resseqs(how_links, "recorded") == [2, 3, 4, 5, 6]
  assert resseqs(how_links, "recorded", chain_id="B") == [3]
  assert resseqs(how_links, "template", chain_id="B") == [2, 4, 5, 6]
  assert n_lines_with(log_lines, "'CIS': 1") == 1
  # 127.5 degrees from trans: cis only with a cis_threshold above 52.5
  for cis_threshold, made, n_cis in ((45, [], 0), (60, [3], 1)):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains(move=ca_3_for_omega(52.5)),
      peptide_link=dict(cis_threshold=cis_threshold))
    assert resseqs(how_links, "made", chain_id="B") == made
    assert n_lines_with(log_lines, "'CIS': 1") == n_cis
  # no cis peptides wanted: the link is like the others
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(move=cis), peptide_link=dict(apply_all_trans=True))
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5, 6]
  assert n_lines_with(log_lines, "'CIS': 1") == 0
  # no value for cis_threshold, which is not used then: no link is
  # recorded
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(),
    peptide_link=dict(cis_threshold=None, apply_all_trans=True))
  for chain_id in "AB":
    assert resseqs(how_links, "made", chain_id=chain_id) == [2, 3, 4, 5, 6]
  # one link specified by the user: no link is recorded
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(), cis="chain B and resseq 3")
  for chain_id in "AB":
    assert resseqs(how_links, "made", chain_id=chain_id) == [2, 3, 4, 5, 6]
  assert resseqs(how, "template", chain_id="B") == [1, 2, 3, 4, 5, 6]

def exercise_broken_link():
  """
  A link with a bond longer than link_distance_cutoff makes no bond and
  nothing with both atoms of it: here ASN 6 and TYR 7 of one chain are
  10 A from where the link expects them.
  """
  far = residues_6_and_7_moved([0, 10, 0])
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(move=far))
  assert resseqs(how_links, "made", chain_id="B") == [6]
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5]
  assert n_lines_with(log_lines, "Chain breaks: 1") == 1
  # in the chain whose links are recorded: it leaves no recording
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(move=far, modified="A"))
  assert resseqs(how_links, "recorded") == [2, 3, 4, 5, 6]
  assert resseqs(how_links, "recorded", chain_id="B") == [6]
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5]
  assert n_lines_with(log_lines, "Chain breaks: 1") == 1
  # a link bond of 2.5 A: broken only with a link_distance_cutoff below
  c, n = site_of(" C  ", 5), site_of(" N  ", 6)
  near = residues_6_and_7_moved([0.9 * (n[i] - c[i]) for i in range(3)])
  for link_distance_cutoff, made, n_breaks in ((3, [], 0), (2, [6], 1)):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains(move=near),
      link_distance_cutoff=link_distance_cutoff)
    assert resseqs(how_links, "made", chain_id="B") == made
    assert n_lines_with(log_lines, "Chain breaks: 1") == n_breaks
  # no value for link_distance_cutoff, and no link bond to compare with
  # it (CA atoms only): no link is recorded
  not_ca = [(line[12:16], int(line[22:26]))
    for line in pdb_str.splitlines()[1:] if line[12:16] != " CA "]
  how, how_links, log_lines = compare_with_proxies_made_one_by_one(
    lines=two_chains(without=not_ca), link_distance_cutoff=None)
  for chain_id in "AB":
    assert resseqs(how_links, "made", chain_id=chain_id) == [2, 3, 4, 5, 6, 7]

def exercise_two_dihedrals_compared_with_the_model():
  """
  A link with two dihedrals that are compared with the model leaves no
  template: a template is tested for one. Here all links of ASN to ASN
  are one link object with a second omega, N-CA-C-N, which is 0 in chain
  B.
  """
  def with_second_omega(link, m_i, m_j):
    tor = copy.copy([t for t in link.tor_list if t.id == "omega"][0])
    tor.atom_1_comp_id, tor.atom_id_1 = 1, "N"
    tor.atom_2_comp_id, tor.atom_id_2 = 1, "CA"
    tor.atom_3_comp_id, tor.atom_id_3 = 1, "C"
    tor.atom_4_comp_id, tor.atom_id_4 = 2, "N"
    link.tor_list = list(link.tor_list) + [tor]
  n_2 = turned([(" N  ", 2), (" CA ", 2), (" C  ", 2), (" N  ", 3)], 0, 0.)
  with changed_links(with_second_omega):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains(move=n_2))
  assert 3 in resseqs(how_links, "recorded")
  assert 3 in resseqs(how_links, "recorded", chain_id="B")
  assert n_lines_with(log_lines, "'CIS': 1") == 1

def exercise_link_proxy_present():
  """
  If a registry has one of the proxies of a link, the recording of the
  link is dropped. Here all links of ASN to ASN are one link object with
  the N-CA-C angle of the first residue, which that residue has made
  before.
  """
  with changed_links(lambda link, m_i, m_j: add_own_n_ca_c(link, m_i, 1)):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains())
  assert resseqs(how_links, "recorded") == [2, 3, 4, 5, 6]
  assert resseqs(how_links, "made", chain_id="B") == [3]
  assert resseqs(how_links, "template", chain_id="B") == [2, 4, 5, 6]

def exercise_link_chirality_and_constant_dihedral():
  """
  The links of the monomer library that do not modify a residue have no
  chirality and no dihedral without esd. Here all links of ASN to ASN
  are one link object that has both; the link of chain B gets them from
  the recording.
  """
  mon_lib_srv = monomer_library.server.server()
  def with_chirality_and_constant_dihedral(link, m_i, m_j):
    chir = copy.copy(mon_lib_srv.link_link_id_dict["NAG-ASN"].chir_list[0])
    chir.atom_centre_comp_id = 1
    chir.atom_1_comp_id = 1
    chir.atom_2_comp_id = 1
    chir.atom_3_comp_id = 2
    chir.atom_id_centre = "C"
    chir.atom_id_1 = "CA"
    chir.atom_id_2 = "O"
    chir.atom_id_3 = "N"
    link.chir_list = list(link.chir_list) + [chir]
    tor = copy.copy(link.tor_list[0])
    tor.atom_1_comp_id = 1
    tor.atom_2_comp_id = 1
    tor.atom_3_comp_id = 2
    tor.atom_4_comp_id = 2
    tor.atom_id_1 = "O"
    tor.atom_id_2 = "C"
    tor.atom_id_3 = "N"
    tor.atom_id_4 = "CA"
    tor.id = "tst"
    tor.value_angle = 0.
    tor.value_angle_esd = 0.
    link.tor_list = list(link.tor_list) + [tor]
  state = []
  with changed_links(with_chirality_and_constant_dihedral):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains(), state_lines=state)
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5, 6]
  # two links with both
  i, j, k = [state.index(name + " 0")
    for name in ("const_dihedral", "chirality", "planarity")]
  assert len([line for line in state[i:j] if line.endswith("| 16")]) == 2
  assert len([line for line in state[j:k] if line.endswith("| 16")]) == 2
  # without an atom of the chirality: counts of unresolved restraints
  with changed_links(with_chirality_and_constant_dihedral):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains(without=[(" O  ", 2)]))
  assert resseqs(how_links, "template", chain_id="B") == [2, 3, 4, 5, 6]
  assert n_lines_with(log_lines, "Unresolved chain link chiralities: 1") == 2

def exercise_link_with_modification():
  """
  A link that modifies a residue makes its proxies itself. Here the links
  to ASN 6 are one link object that gives ASN 6 a torsion; ASN 6, with a
  monomer of its own then, makes its own proxies too. Then the links to
  GLN 4 give the torsion to their first residue, ASN 3, which has made
  its own proxies before.
  """
  def with_modification(mod_id_attribute):
    def result(link, m_i, m_j):
      link.chem_link = copy.copy(link.chem_link)
      setattr(link.chem_link, mod_id_attribute, "TSTASN")
    return result
  for resseq, mod_id_attribute, own_monomer, template in (
        (6, "mod_id_2", [6, 7], [2, 3, 4, 5]),
        (4, "mod_id_1", [7], [2, 3, 5, 6])):
    with changed_links(
          with_modification(mod_id_attribute), is_changed=to_residue(resseq)):
      how, how_links, log_lines = compare_with_proxies_made_one_by_one(
        lines=two_chains())
    for chain_id in "AB":
      assert resseqs(how_links, "made", chain_id=chain_id) == [resseq]
      assert resseqs(how, "own monomer", chain_id=chain_id) == own_monomer
    assert resseqs(how_links, "template", chain_id="B") == template

def exercise_link_of_its_own():
  """
  The proxies of a link are those of another link only if both are the
  same link object. Here the link to ASN 3 of chain B is an object of its
  own, with one more angle.
  """
  with changed_links(
        lambda link, m_i, m_j: add_angle(
          link, [(1, "CB"), (1, "C"), (2, "N")], 100., 3.),
        is_changed=to_residue(3, chain_id="B")):
    how, how_links, log_lines = compare_with_proxies_made_one_by_one(
      lines=two_chains())
  assert resseqs(how_links, "recorded", chain_id="B") == [3]
  assert resseqs(how_links, "template", chain_id="B") == [2, 4, 5, 6]

def run():
  exercise_repeated_residues()
  exercise_atom_order()
  exercise_special_position()
  exercise_proxy_present()
  exercise_two_proxies_for_the_same_atoms()
  exercise_two_models()
  exercise_links()
  exercise_later_conformer_and_own_monomer()
  exercise_cis_peptide()
  exercise_broken_link()
  exercise_two_dihedrals_compared_with_the_model()
  exercise_link_proxy_present()
  exercise_link_chirality_and_constant_dihedral()
  exercise_link_with_modification()
  exercise_link_of_its_own()
  print("OK")

if (__name__ == "__main__"):
  if (libtbx.env.find_in_repositories(relative_path="chem_data") is None):
    print("Skipping tst_residue_templates.py: chem_data directory not"
      " available")
  else:
    run()
