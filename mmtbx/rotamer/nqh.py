from __future__ import absolute_import, division, print_function
from libtbx.utils import Sorry
import libtbx.load_env
import iotbx.pdb
import sys, re
from mmtbx.refinement.flip_peptide_side_chain import flip_residue
from iotbx.pdb.utils import all_chain_ids
from mmtbx.utils import run_reduce_with_timeout
from mmtbx.validation.clashscore import check_and_report_reduce_failure

def seg_id_to_chain_id(pdb_hierarchy):
  import string
  two_character_chain_ids = []
  segid_list = []
  seg_dict = {}
  for atom in pdb_hierarchy.atoms():
    if atom.segid not in segid_list:
      segid_list.append(atom.segid)
  lower_letters = string.ascii_lowercase
  upper_letters = string.ascii_uppercase
  two_character_chain_ids = all_chain_ids()
  for id in segid_list:
    chainID = two_character_chain_ids[0]
    seg_dict[id] = chainID
    two_character_chain_ids.remove(chainID)
  return seg_dict

def find_bare_chains_with_segids(pdb_hierarchy):
  bare_chains = False
  for chain in pdb_hierarchy.chains():
    if chain.id in ['', ' ', '  ']:
      segid = None
      for atom in chain.atoms():
        if segid == None:
          segid = atom.segid
        elif segid != None and segid != atom.segid:
          #require that each chain have a unique segid for this logic
          return False
      if segid != None and segid not in ['', ' ', '  ', '   ', '    ']:
        bare_chains = True
  return bare_chains

def assign_chain_ids(pdb_hierarchy, seg_dict):
  rename_txt = ""
  for chain in pdb_hierarchy.chains():
    if chain.id in ['', ' ', '  ']:
      segid = None
      for atom in chain.atoms():
        if segid == None:
          segid = atom.segid
        elif segid != atom.segid:
          print(segid, atom.segid)
          raise Sorry("multiple segid values defined for chain")
      new_id = seg_dict[segid]
      chain.id = new_id
      rename_txt = rename_txt + \
      "segID %s renamed chain %s for Reduce N/Q/H analysis\n" % (segid, new_id)
  return rename_txt

def force_unique_chain_ids(pdb_hierarchy):
  used_chain_ids = []
  two_char = all_chain_ids()
  #filter all used chains
  for model in pdb_hierarchy.models():
    for chain in model.chains():
      cur_id = chain.id
      if cur_id in two_char:
        two_char.remove(cur_id)
  #force unique chain ids
  for model in pdb_hierarchy.models():
    for chain in model.chains():
      cur_id = chain.id
      if cur_id not in used_chain_ids:
        used_chain_ids.append(cur_id)
      else:
        new_id = two_char[0]
        chain.id = new_id
        two_char.remove(new_id)

def get_nqh_flips(pdb_hierarchy):
  pdb_string = pdb_hierarchy.as_pdb_string()
  output = run_reduce(pdb_string=pdb_string, remove_hydrogens=True)
  user_mods = []
  score_dict = {}
  atom_notes = []
  for line in output.stdout_lines:
    if re.match(r'USER  MOD', line):
      flip = re.search(r':(.{15}):FLIP(.*):sc=.*[F|C]\(o=(.*),f=(.*)\)',line)
      if(flip):
        if flip.group(3)[-1:] == '!':
          score_o = float(flip.group(3)[:-1])
        else:
          score_o = float(flip.group(3))
        if flip.group(4)[-1:] == '!':
          score_f = float(flip.group(4)[:-1])
        else:
          score_f = float(flip.group(4))
        score_diff = score_f - score_o
        if score_f <= -2.0:
          user_mods.append('!'+flip.group(1).strip())
        else:
          user_mods.append(flip.group(1).strip())
        score_dict[flip.group(1).strip()] = score_diff
        if re.search(r'HIS',line):
          atom_notes.append([flip.group(1).strip(),flip.group(2).strip()])
  return user_mods, atom_notes, score_dict

# return true if H atoms are inconsistent with Reduce protonation state
# if no D or E H's are present, always return False to allow flip
def check_for_his_h(residue, atom_notes, key):
  atom_list =[]
  for atom in residue.atoms():
    atom_list.append(atom.name)

  #check for no H atoms
  if not (" HD1" in atom_list or " HD2" in atom_list or " HE1" in atom_list or
          " HE2" in atom_list):
    return False
  for entry in atom_notes:
    if entry[0] == key:
      if entry[1].strip() == "no HD1":
        if not ( (" HD2" in atom_list and " HE1" in atom_list and " HE2" in atom_list) and
                 not " HD1" in atom_list ):
          return True
      elif entry[1].strip() == "no HE2":
        if not ( (" HD1" in atom_list and " HD2" in atom_list and " HE1" in atom_list) and
                 not " HE2" in atom_list):
          return True
      elif entry[1].strip() == "+bothHN":
        if not (" HD1" in atom_list and " HD2" in atom_list and " HE1" in atom_list and
                " HE2" in atom_list):
          return True
  return False

def run_reduce(pdb_string, remove_hydrogens=True):
  assert (libtbx.env.has_module(name="reduce"))
  trim = " -quiet -trim -"
  build = " -quiet -build -allalt -"
  input_str = ""
  if(remove_hydrogens):
    clean = run_reduce_with_timeout(parameters=trim,
                                    stdin_lines=pdb_string)
    check_and_report_reduce_failure(clean, pdb_string, "reduce_failure.pdb")
    input_str = "\n".join(clean.stdout_lines)
  else:
    input_str = pdb_string
  output = run_reduce_with_timeout(parameters=build,
                                   stdin_lines=input_str)
  check_and_report_reduce_failure(output, input_str, "reduce_failure.pdb")
  return output

def flip_selected(pdb_hierarchy, # changed in-place
                  mon_lib_srv,
                  flip_list,
                  atom_notes,
                  score_dict,
                  log):
  sites_cart_start = pdb_hierarchy.atoms().extract_xyz()
  total_flipped = 0
  #
  # XXX TEMPORARY DISABLED. THIS DOES NOT COVER ALL. USE GRM INSTEAD OF LINK STUFF. XXX
  #
  ##find excluded residues that are covalently linked
  exclude_sidechain = []
  #for arg in apply_cif_links:
  #  for res in arg.pdbres_pair:
  #    resname = res[8:11]
  #    if resname.upper() in ['ASN', 'GLN', 'HIS']:
  #      chainID = res[11:13]
  #      resnum = res[13:-1]
  #      key = chainID.strip()+resnum+resname
  #      #exclude_sidechain.append(res[8:-1].strip())
  #      exclude_sidechain.append(key)
  #print exclude_sidechain
  for model in pdb_hierarchy.models():
    for chain in model.chains():
      for residue_group in chain.residue_groups():
        conformers = residue_group.conformers()
        for conformer in residue_group.conformers():
          residue = conformer.only_residue()
          key = chain.id+residue.resid()+residue.resname+"    "+conformer.altloc
          key = key.strip()
          if key[0:9] in exclude_sidechain:
            print(key[0:9]+' is covalently modified...skipping', file=log)
          elif '!'+key in flip_list:
            print('** '+key+' **'+' both conformations clash, **PLEASE CHECK MANUALLY**', file=log)
          elif key in flip_list:
            if residue.resname=="HIS":
              if check_for_his_h(residue, atom_notes, key)==True:
                continue
            print(key, file=log)
            # here we are going to do flips in hierarchy and then simply
            # extract xray_structure with updated coordinates
            flip_residue(residue,mon_lib_srv)
            total_flipped += 1
  print("\nTotal number of N/Q/H flips: %d\n" % total_flipped, file=log)

def flip(model, use_ncs=False, log=None):
  """Flip backwards N/Q/H side-chains on `model`, in place. No hydrogens are added
  mid-refinement: under reduce2 an H-less model is skipped. With reduce2 and
  mmtbx.hydrogens.use_reduce2_flips() on, reduce2's flips AND optimized H are applied
  wholesale via its Optimizer (atom-preserving -- getHydrogensToDelete is not
  called). Otherwise the flips are decision-only: the engine -- reduce1 (external
  molprobity.reduce) or reduce2 (in-process), chosen by use_old_reduce() -- just
  decides which residues flip, applied here via flip_selected (heavy-atom swap only,
  keeping the existing H).

  use_ncs: when the model has NCS groups, flip only the asymmetric unit (NCS masters
  + any non-NCS part) and then expand the result to the NCS copies via the model's
  canonical NCS transforms. Real-space refinement calls this with use_ncs=True;
  reciprocal refinement flips the whole model (use_ncs=False)."""

  # ncs / selection            — flip the master sub-model, expand at the end
  # ├─ if reduce2 + switch1    — apply flips + optimized H wholesale (atom-preserving)
  # │  ├─ no H                 — nothing for the Optimizer to do; skip
  # │  └─ has H                — run Optimizer, push result back into the full model
  # └─ else (decision-only)    — pick which residues flip, heavy-atom swap below
  #    ├─ if reduce1           — external molprobity.reduce on a (sub-)hierarchy
  #    │  ├─ selection None    — whole model
  #    │  └─ else              — NCS master only
  #    └─ else (reduce2)       — in-process, decides on a (sub-)model
  #       ├─ no H              — no flip to decide; skip
  #       └─ has H             — detect flips on the sub-model
  # if ncs                     — expand flipped master to NCS copies (no-op if nothing moved)


  # lazy import: mmtbx.hydrogens imports mmtbx.model, which imports this module
  # (nqh), so importing hydrogens at module top would be a circular import.
  from mmtbx import hydrogens
  if log is None: log = sys.stdout
  print("Analyzing N/Q/H residues for possible flip corrections...", file=log)
  # NCS: flip only the master sub-model, then expand to the copies at the end.
  ncs       = bool(use_ncs and model.get_ncs_groups())
  selection = model.get_master_selection() if ncs else None
  if not hydrogens.use_old_reduce():
    # reduce2 works on a model with restraints; with interatomic scatterers
    # (IAS) present that is a model made of the other atoms.
    work_model, selection = _reduce2_work_model(model, selection)
  if not hydrogens.use_old_reduce() and hydrogens.use_reduce2_flips():
    # switch 1: apply reduce2's flips AND optimized H wholesale (atom-preserving).
    if work_model.has_hd() == 0:
      # no H -> nothing for the reduce2 Optimizer to do; skip.
      print("No hydrogens present; skipping N/Q/H flips (reduce2 policy).", file=log)
    else:
      # has H -> run the Optimizer and push its result back into the full model.
      model.set_sites_cart(
        sites_cart = hydrogens.accept_reduce2_flips(work_model, log=log),
        selection  = selection)
  else:
    # decision-only: pick which residues flip, then heavy-atom swap them below.
    if hydrogens.use_old_reduce():
      # reduce1: external molprobity.reduce, decides on a (sub-)hierarchy.
      if selection is None:
        pdb_hierarchy = model.get_hierarchy()                    # whole model
      else:
        pdb_hierarchy = model.get_hierarchy().select(selection)  # NCS master only
      flips  = _nqh_flips_reduce1(pdb_hierarchy, log)
    else:
      # reduce2 (in-process): decides on a (sub-)model, mirroring reduce1.
      pdb_hierarchy = work_model.get_hierarchy()
      if work_model.has_hd() == 0:
        # no H -> no flip to decide (none added mid-refinement); skip.
        print("No hydrogens present; skipping N/Q/H flips (reduce2 policy).", file=log)
        flips = [], [], {}
      else:
        # has H -> detect the flips on the sub-model.
        flips  = _nqh_flips_reduce2(work_model, log)
    flip_list, atom_notes, score_dict = flips
    flip_selected(
      pdb_hierarchy = pdb_hierarchy, # changed in-place
      mon_lib_srv   = model.get_mon_lib_srv(),
      flip_list     = flip_list,
      atom_notes    = atom_notes,
      score_dict    = score_dict,
      log           = log)
    model.set_sites_cart(
      sites_cart = pdb_hierarchy.atoms().extract_xyz(), selection = selection)
  if ncs:
    # expand the flipped master to the NCS copies (no-op if nothing moved).
    model.set_sites_cart_from_hierarchy(multiply_ncs = True)

def _reduce2_work_model(model, selection):
  """The model reduce2 works on, and the selection of its atoms in model (None
  if all): model itself, or its selected part. A model with interatomic
  scatterers (IAS) cannot be selected or copied (its restraints do not include
  them), so a new model with restraints is made of its other atoms."""
  ias_selection = model.get_ias_selection()
  if ias_selection is None or ias_selection.count(True) == 0:
    if selection is None: return model, None
    return model.select(selection), selection
  import mmtbx.model # mmtbx.model imports this module
  from libtbx.utils import null_out
  if selection is None: selection = ~ias_selection
  else:                 selection = selection & ~ias_selection
  work_model = mmtbx.model.manager(
    model_input        = None,
    pdb_hierarchy      = model.get_hierarchy().select(selection, copy_atoms=True),
    crystal_symmetry   = model.crystal_symmetry(),
    restraint_objects  = model.get_restraint_objects(),
    monomer_parameters = model.get_monomer_parameters(),
    stop_for_unknowns  = False,
    log                = null_out())
  work_model.process(
    make_restraints           = True,
    pdb_interpretation_params = model.get_current_pdb_interpretation_params())
  return work_model, selection

def _nqh_flips_reduce1(pdb_hierarchy, log):
  """reduce1 detection: external molprobity.reduce. Returns (flip_list,
  atom_notes, score_dict), or None if Reduce could not be run."""
  pdb_hierarchy.atoms().reset_i_seq()
  tmp_pdb_hierarchy = pdb_hierarchy.deep_copy()
  tmp_pdb_hierarchy.atoms().reset_i_seq()
  #analyze chain/segid relationship
  bare_chains = find_bare_chains_with_segids(pdb_hierarchy=pdb_hierarchy)
  if bare_chains:
    seg_dict = seg_id_to_chain_id(pdb_hierarchy=tmp_pdb_hierarchy)
    rename_txt = assign_chain_ids(pdb_hierarchy=tmp_pdb_hierarchy,
                                        seg_dict=seg_dict)
    print(rename_txt, file=log)
  if tmp_pdb_hierarchy.overall_counts().n_duplicate_chain_ids > 0:
    force_unique_chain_ids(
      pdb_hierarchy=tmp_pdb_hierarchy)
  try:
    return get_nqh_flips(pdb_hierarchy = tmp_pdb_hierarchy)
  except OSError as e :
    if (e.errno == 32) :
      print("WARNING: system error attempting to run Reduce", file=log)
      print("         this may indicate a crash or OS conflict", file=log)
      print("         phenix.refine will continue running, but you", file=log)
      print("         should check Asn/Gln/His residues visually.", file=log)
      print("         contact help@phenix-online.org if this problem", file=log)
      print("         occurs frequently.", file=log)
      return [], [], {}
    else :
      raise e

def _nqh_flips_reduce2(model, log):
  """reduce2 detection: in-process. Returns (flip_list, atom_notes, score_dict),
  or None if there are no hydrogens (none are added mid-refinement, so there is
  no flip to decide)."""
  from mmtbx import hydrogens
  return hydrogens.get_nqh_flips_reduce2(model)
