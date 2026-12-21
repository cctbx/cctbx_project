import iotbx.pdb
import libtbx.load_env
from mmtbx import monomer_library
import mmtbx.monomer_library.server
from mmtbx.monomer_library import pdb_interpretation
from mmtbx.regression import model_1yjp
from libtbx.test_utils import show_diff
from io import StringIO
import copy

# 1yjp; ASN 2, 3 and 6 have the same atoms in the same order, GLN 5 is
# without its side chain, TYR 7 has OXT
pdb_str = "\n".join([line for line in model_1yjp.splitlines()
  if line.startswith("CRYST1")
  or (line.startswith("ATOM") and line[12:26] not in (
    " CB  GLN A   5", " CG  GLN A   5", " CD  GLN A   5",
    " OE1 GLN A   5", " NE2 GLN A   5"))]) + "\n"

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

def process(lines, keep_monomer_mappings, asn_angle_twice=False):
  """
  Process a model.

  Parameters
  ----------
  lines : str
      The model in PDB format. The atoms of a residue keep their order.
  keep_monomer_mappings : bool
      True makes every residue build its own proxies.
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
      the model (0 for the first), the number of the residue, and
      "template" (proxies added from a recording), "recorded" (made into
      recording registries) or "made".
  """
  how = []
  add_or_record = pdb_interpretation.residue_proxy_templates.add_or_record
  def add_or_record_noting_how(self, mm):
    result = add_or_record(self, mm)
    if (result is None): kind = "template"
    elif (result is self.registries): kind = "made"
    else: kind = "recorded"
    model = mm.pdb_residue.parent().parent().parent()
    i_model = list(model.parent().models()).index(model)
    how.append((i_model, mm.pdb_residue.resseq_as_int(), kind))
    return result
  pdb_inp = iotbx.pdb.input(source_info=None, lines=lines)
  log = StringIO()
  mon_lib_srv = monomer_library.server.server()
  if (asn_angle_twice):
    asn = mon_lib_srv.get_comp_comp_id_direct(comp_id="ASN")
    n_ca_c = [a for a in asn.angle_list
      if (a.atom_id_1, a.atom_id_2, a.atom_id_3) == ("N", "CA", "C")]
    assert len(n_ca_c) == 1
    asn.angle_list.append(n_ca_c[0])
  pdb_interpretation.residue_proxy_templates.add_or_record \
    = add_or_record_noting_how
  try:
    processed = pdb_interpretation.process(
      mon_lib_srv=mon_lib_srv,
      ener_lib=monomer_library.server.ener_lib(),
      pdb_hierarchy=pdb_inp.construct_hierarchy(sort_atoms=False),
      crystal_symmetry=pdb_inp.crystal_symmetry(),
      keep_monomer_mappings=keep_monomer_mappings,
      log=log)
  finally:
    pdb_interpretation.residue_proxy_templates.add_or_record = add_or_record
  state = registries_state(
    processed.all_chain_proxies.geometry_proxy_registries)
  log_lines = [line for line in log.getvalue().splitlines()
    if (line.find("Time") < 0 and line.find("restraints added in") < 0)]
  return state, log_lines, how

def compare_with_proxies_made_one_by_one(lines=pdb_str, **keyword_args):
  """
  Process a model with the recordings and without, and compare the
  registries and the log.

  Returns
  -------
  list of tuple
      How the residues got their own proxies with the recordings: see
      process().
  """
  state, log_lines, how = process(
    lines=lines, keep_monomer_mappings=False, **keyword_args)
  state_ref, log_lines_ref, how_ref = process(
    lines=lines, keep_monomer_mappings=True, **keyword_args)
  assert how_ref == []
  assert not show_diff(state, state_ref)
  assert not show_diff("\n".join(log_lines), "\n".join(log_lines_ref))
  return how

def resseqs(how, kind, i_model=0):
  return [resseq for i, resseq, k in how if k == kind and i == i_model]

def exercise_repeated_residues():
  """
  ASN 3 and ASN 6 get the proxies ASN 2 has made. The other residues are
  the first of their kind: GLN 5 lacks atoms that GLN 4 has. TYR 7 has a
  monomer object of its own (the COO modification) and makes its
  proxies without leaving a recording.
  """
  how = compare_with_proxies_made_one_by_one()
  assert resseqs(how, "template") == [3, 6]
  assert resseqs(how, "recorded") == [1, 2, 4, 5]
  assert resseqs(how, "made") == [7]

def exercise_atom_order():
  """
  The same atoms in another order are another kind of residue: ASN 6
  with OD1 and ND2 exchanged makes its proxies itself.
  """
  lines = pdb_str.splitlines()
  i = [line[12:26] for line in lines].index(" OD1 ASN A   6")
  lines[i], lines[i+1] = lines[i+1], lines[i]
  how = compare_with_proxies_made_one_by_one(lines="\n".join(lines))
  assert resseqs(how, "template") == [3]
  assert resseqs(how, "recorded") == [1, 2, 4, 5, 6]

def exercise_special_position():
  """
  A residue with an atom on a special position makes its proxies itself
  and leaves or takes no recording: here ASN 2, which would leave one,
  or ASN 6, which would take one, with CG on a twofold axis.
  """
  for resseq, recorded, template in ((2, [1, 3, 4, 5], [6]),
                                     (6, [1, 2, 4, 5], [3])):
    lines = pdb_str.replace("P 1 21 1", "P 1 2 1 ").splitlines()
    i = [line[12:26] for line in lines].index(" CG  ASN A   %d" % resseq)
    lines[i] = lines[i][:30] + "   0.000   1.342   0.000" + lines[i][54:]
    how = compare_with_proxies_made_one_by_one(lines="\n".join(lines))
    assert resseqs(how, "made") == [resseq, 7]
    assert resseqs(how, "recorded") == recorded
    assert resseqs(how, "template") == template

def link_with_angle_of_second_residue(resseq):
  """
  A replacement for pdb_interpretation.get_lib_link that gives the link
  to the residue numbered resseq the N-CA-C angle of that residue, with
  the values the residue has for it.
  """
  get_lib_link = pdb_interpretation.get_lib_link
  def result(mon_lib_srv, m_i, m_j, **keyword_args):
    link = get_lib_link(
      mon_lib_srv=mon_lib_srv, m_i=m_i, m_j=m_j, **keyword_args)
    if (    m_j.pdb_residue.resseq_as_int() == resseq
        and not keyword_args.get("include_peptide_plane", False)):
      own = [a for a in m_j.monomer.angle_list
        if (a.atom_id_1, a.atom_id_2, a.atom_id_3) == ("N", "CA", "C")]
      assert len(own) == 1
      angle = copy.copy(link.angle_list[0])
      angle.atom_1_comp_id = 2
      angle.atom_2_comp_id = 2
      angle.atom_3_comp_id = 2
      angle.atom_id_1 = "N"
      angle.atom_id_2 = "CA"
      angle.atom_id_3 = "C"
      angle.value_angle = own[0].value_angle
      angle.value_angle_esd = own[0].value_angle_esd
      link = copy.copy(link)
      link.angle_list = list(link.angle_list) + [angle]
    return link
  return result

def exercise_proxy_present():
  """
  A registry can have a proxy of a residue before the residue makes its
  own: here the link to it has brought the N-CA-C angle. For ASN 6 that
  means making its proxies one by one instead of taking those of ASN 2.
  For ASN 2 it means that its recording is dropped: ASN 3 and ASN 6 make
  theirs, too.
  """
  get_lib_link = pdb_interpretation.get_lib_link
  for resseq, made, recorded, template in (
        (6, [6, 7], [1, 2, 4, 5], [3]),
        (2, [3, 6, 7], [1, 2, 4, 5], [])):
    pdb_interpretation.get_lib_link = link_with_angle_of_second_residue(
      resseq)
    try:
      how = compare_with_proxies_made_one_by_one()
    finally:
      pdb_interpretation.get_lib_link = get_lib_link
    assert resseqs(how, "made") == made
    assert resseqs(how, "recorded") == recorded
    assert resseqs(how, "template") == template

def exercise_two_proxies_for_the_same_atoms():
  """
  A monomer can give an angle twice. The residue makes one proxy of the
  two, so no other residue may take its proxies from a recording of it:
  every ASN makes its own.
  """
  how = compare_with_proxies_made_one_by_one(asn_angle_twice=True)
  assert resseqs(how, "recorded") == [1, 2, 4, 5]
  assert resseqs(how, "made") == [3, 6, 7]
  assert resseqs(how, "template") == []

def exercise_two_models():
  """
  The recordings of the first model serve the second one, whose proxies
  go into tables that start empty.
  """
  atoms = "\n".join(pdb_str.splitlines()[1:])
  lines = "\n".join([pdb_str.splitlines()[0],
    "MODEL        1", atoms, "ENDMDL", "MODEL        2", atoms, "ENDMDL"])
  how = compare_with_proxies_made_one_by_one(lines=lines)
  assert resseqs(how, "template", i_model=0) == [3, 6]
  assert resseqs(how, "template", i_model=1) == [1, 2, 3, 4, 5, 6]
  assert resseqs(how, "made", i_model=1) == [7]

def run():
  exercise_repeated_residues()
  exercise_atom_order()
  exercise_special_position()
  exercise_proxy_present()
  exercise_two_proxies_for_the_same_atoms()
  exercise_two_models()
  print("OK")

if (__name__ == "__main__"):
  if (libtbx.env.find_in_repositories(relative_path="chem_data") is None):
    print("Skipping tst_residue_templates.py: chem_data directory not"
      " available")
  else:
    run()
