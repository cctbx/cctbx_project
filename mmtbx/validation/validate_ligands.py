from __future__ import absolute_import, division, print_function
import time, sys
import os
import re
import traceback
import iotbx.pdb
from iotbx.pdb.atom_selection import AtomSelectionError
from mmtbx import map_tools
from cctbx import maptbx
from mmtbx.validation import ligand_interactions
from cctbx import adptbx
from iotbx import phil
from cctbx.array_family import flex
from libtbx import group_args
from cctbx import miller
from cctbx import crystal
from libtbx.str_utils import make_sub_header
from libtbx.utils import Sorry
import mmtbx.maps.polder
import mmtbx.maps.correlation
import mmtbx.ligands.rdkit_utils as rdkit_utils
from iotbx import mrcfile

# Bounds on validate_ligands.within_radius. Kept in sync with the value_min /
# value_max of the phil parameter below (checked by tst_validate_ligands).
WITHIN_RADIUS_MIN = 2.0
WITHIN_RADIUS_MAX = 5.0

# mFo-DFc cutoff (sigma) for calling a ligand atom centre, or a grid point in a
# difference blob, "bad". Applied symmetrically to positive and negative peaks.
FOFC_SIGMA_CUTOFF = 3.0

# Radius (A) of the spheres around the selected atoms that define the grid
# points entering a real-space correlation. The two paths deliberately differ:
#
#   MAP  (cryo-EM, get_ccs_map): experimental map vs Fcalc of the whole model.
#     2.0 A. This gave the widest spread between a correct and an absent ligand
#     at resolutions tested. May be adapted once more tests are done.
#   XRAY (get_ccs_miller): 2mFo-DFc omit map vs DFmodel. 1.5 A. .
CC_MASK_RADIUS_MAP  = 2.0
CC_MASK_RADIUS_XRAY = 1.5

master_params_str = """
validate_ligands {
resolution = None
  .type = float
  .short_caption = Map resolution (A)
  .input_size = 80
  .help = "Resolution (A) of the input cryo-EM map. Leave blank to estimate it \
from the map itself. Ignored when reflection data are supplied, where the \
resolution comes from the data."
ligand_code = None
  .type = str
  .multiple = True
  .input_size = 150
nproc = 1
  .type = int
  .input_size = 60
within_radius = 3.0
  .type = float(value_min=2, value_max=5)
  .short_caption = Environment radius (A)
  .help = "Radius (A) around the ligand that defines its environment ('sites'): \
the residues used for the surrounding-ADP comparison and for the sites RSCC. A \
residue is included when any of its atoms falls inside the radius. The upper \
bound is deliberate: the same radius selects the atoms removed from the model \
before the sites omit map is recomputed, and deleting a wide shell degrades the \
scaling and makes that map noisier and more bias-prone."
limit_bond_order_search = False
  .type = bool
  .short_caption = Limit the bond order search
  .help = "Give each call of RDKit's search for the bond orders and the total \
charge of a ligand an iteration limit. Without it the search does not end for \
some large ligands (EVB of 6gd6). With it, a call that reaches the limit is \
not used: another atom order is tried, and if none gives the molecule the \
ligand gets approximate fragments, with a reason that names the limit. In the \
interaction profile such a residue, the ligand or a neighbour, has no charged \
groups and no rings, so contacts to it can be missing; it is listed with the \
reason in the JSON file (charged_group_failures, ring_failures)."
model_fn_reduce2 = None
  .type = path
save_fragment_png = False
  .type = bool
run_qmr = False
  .type = bool
interactions = False
  .type = bool
  .short_caption = Ligand interaction profile (experimental)
  .expert_level = 3
  .help = "Per ligand: H-bonds, salt bridges and possible salt bridges, clashes and \
vdW contacts (probe2's so, cc, wc), with symmetry copies and the pnp/probe2 \
cross-check (mmtbx.validation.ligand_interactions). Needs H: from run_reduce2 or \
in the model; without H the profile is skipped. Settings: \
validate_ligands.ligand_interactions. Writes <basename>_ligand_interactions.json."
include scope mmtbx.validation.ligand_interactions.master_phil_str
frag_consistency {
  check_balance = False
    .type = bool
    .help = "Apply the balance check (reflection data only, not cryo-EM maps): flag a ligand whose fragments differ in the ratio of mean model to mean observed density, that is in their density scale (see balance_ratio). Off by default until the check has been calibrated."
  delta_weak = 0.20
    .type = float
    .help = "Flag a fragment as localized-weak if its RSCC is this far below the overall ligand RSCC. Provisional default; calibrate on more ligands."
  obs_floor = 0.30
    .type = float
    .help = "Minimum mean observed (omit-map, sigma) density for a fragment to enter the model/observed balance check. Provisional default. Used only with check_balance=True."
  balance_ratio = 1.5
    .type = float
    .help = "Flag inconsistent modeling if max/min of per-fragment (mean model / mean observed) density across ordered fragments reaches this. Provisional default. Used only with check_balance=True."
}
alt_conf {
  overlap_dist = 2.0
    .type = float
    .help = "Distance (A) for the symmetry-aware 'within' search that pairs a ligand's alternate conformation modelled as a different residue. Provisional default; tunable."
  sym_overlap_dist = 1.5
    .type = float
    .help = "Tight coincidence cutoff (A) for detecting a ligand's own crystallographic-symmetry mate overlapping it (special position / symmetry axis). Below ordinary packing contacts (~2.4 A). Provisional default; tunable."
  occ_tol = 0.02
    .type = float
    .help = "Tolerance on how far the summed occupancy of an alternate-conformation set may deviate from 1.0 before it is flagged. Provisional default; tunable."
}
}
"""

# Phenix GUI user levels: 0 Basic, 1 Intermediate, 2 Advanced, 3 Developer
interactions_expert_level = 3

def master_params():
  params = phil.parse(master_params_str, process_includes = True)
  # the profile's settings: hidden below the Developer level (experimental)
  params.get("validate_ligands.ligand_interactions", with_substitution=False
    ).objects[0].expert_level = interactions_expert_level
  return params

# ------------------------------------------------------------------------------
# ligand interaction profile (validate_ligands.interactions)

profile_types = ("hbond", "salt_bridge", "metal", "pi_stacking", "clash", "vdw")
profile_vdw_subtypes = ("so", "cc", "wc")

def _plain(x):
  """x with plain Python types only (dict, list, str, int, float, bool, None)."""
  if x is None or isinstance(x, (bool, str)):
    return x
  if isinstance(x, int):
    return int(x)
  if isinstance(x, float):
    return float(x)
  if isinstance(x, dict):
    return dict((str(k), _plain(v)) for k, v in x.items())
  if isinstance(x, (list, tuple)):
    return [_plain(v) for v in x]
  if isinstance(x, (set, frozenset)):
    return sorted([_plain(v) for v in x], key=str)
  if hasattr(x, "__iter__") and hasattr(x, "size"):   # flex arrays
    return [_plain(v) for v in x]
  return str(x)

def _entry_distance(e, atoms, unit_cell):
  """The entry's contact distance (A): H...A (D...A without H), the clash or vdW pair, the closest charged pair, the ring centroids."""
  g = e.get("geometry") or {}
  if e["type"] in ("salt_bridge", "possible_salt_bridge"):
    return (g.get("charged_groups") or {}).get("min_atom_distance")
  if e["type"] == "pi_stacking":
    return (g.get("pi_stacking") or {}).get("centroid_distance")
  seqs, ops = e["atoms"], e["operators"]
  if e["type"] == "hbond":
    k = (1, 2) if seqs[1] is not None else (0, 2)
  else:
    k = (0, 1)
  sites = []
  for i in k:
    xyz = atoms[seqs[i]].xyz
    if ops[i] not in (None, "", "x,y,z"):
      from cctbx import sgtbx
      xyz = unit_cell.orthogonalize(sgtbx.rt_mx(ops[i]) * unit_cell.fractionalize(xyz))
    sites.append(xyz)
  return sum([(a - b) ** 2 for a, b in zip(*sites)]) ** 0.5

def _compact_labels(labels):
  """Labels joined by ' ... ', consecutive atoms of one residue (and operator) as one: "A ARG 207 NE NH1"."""
  groups = []
  for l in labels:
    op = ""
    if l.endswith(")") and " (" in l:
      l, op = l.rsplit(" (", 1)
      op = " (" + op
    f = l.split()
    key = (" ".join(f[:-1]), op)
    if groups and groups[-1][0] == key:
      groups[-1][1].append(f[-1])
    else:
      groups.append((key, [f[-1]]))
  return " ... ".join(["%s %s%s" % (k[0], " ".join(names), k[1]) for k, names in groups])

def interaction_profile(model, ligand_isel, sel_str, params, limit_iterations=False):
  """
  The ligand_interactions profile of one ligand (conformer) as plain Python types
  (picklable, JSON-able): status ok / skipped (no H) / failed (the reason; the
  exception is not raised), counts, the counts as validate_ligands counts
  overlaps and H-bonds (pnp, from the profile's own ligand_overlaps), a compact
  entry list, the full as_dict and the time. limit_iterations: the builder's
  iteration limits for the charged groups and the rings (off by default).
  """
  t0 = time.time()
  out = dict(sel_str=sel_str, status=None, reason=None, seconds=None)
  if not model.has_hd():
    out.update(status="skipped", reason="no H in the model (run_reduce2=False and "
      "none in the input)")
    return out
  try:
    m = ligand_interactions.manager(model, ligand_isel, sel_str, params=params,
      limit_iterations=limit_iterations).run()
    atoms = model.get_hierarchy().atoms()
    cs = model.crystal_symmetry()
    uc = cs.unit_cell() if cs is not None else None
    counts = dict([(t, 0) for t in profile_types if t != "vdw"])
    counts.update(dict([("vdw_%s" % c, 0) for c in profile_vdw_subtypes]))
    entries = []
    for e in list(m.entries) + list(m.possible_salt_bridges):
      t = e["type"]
      if t == "vdw":
        k = "vdw_%s" % e["subtype"]
        counts[k] = counts.get(k, 0) + 1
      elif t in counts:
        counts[t] += 1
      d = _entry_distance(e, atoms, uc)
      entries.append(dict(type=t, subtype=e["subtype"],
        labels=[l for l in e["labels"] if l], symop=e["symop"],
        distance=None if d is None else round(float(d), 3),
        cross_check=e.get("cross_check"), sources=list(e.get("sources") or [])))
    counts["possible_salt_bridge"] = len(m.possible_salt_bridges)
    counts["symmetry_contacts"] = len([e for e in m.entries if e["symop"]])
    counts["disagreements"] = len(m.disagreements)
    ov = m.overlaps
    out.update(status="ok", counts=counts,
      validate_ligands_counts=dict(n_clashes=int(ov.n_clashes),
        n_clashes_sym=int(ov.n_clashes_sym), n_hbonds=int(ov.n_hbonds)),
      symmetry=bool(params.symmetry), entries=_plain(entries),
      warnings=_plain(m.warnings), profile=_plain(m.as_dict()))
  except Exception as e:
    msg = str(e).strip()
    out.update(status="failed", reason="%s: %s" % (type(e).__name__,
      msg.splitlines()[0] if msg else ""))
  out["seconds"] = round(time.time() - t0, 2)
  return out

def profile_parameters(params):
  """The ligand_interactions parameters as {path: value}, plain types (for the JSON file)."""
  scope = master_params().get("validate_ligands.ligand_interactions").objects[0]
  return dict([(o.path, _plain(o.object.extract())) for o in
    scope.format(python_object=params).all_definitions()])

def fragment_consistency(cc_overall, frag_ccs, frag_obs, frag_mod,
                         delta_weak=0.20, obs_floor=0.30, balance_ratio=1.5,
                         overall_floor=0.70, check_balance=True):
  # Single "inspect fragments" flag. (A) a fragment far below the whole ligand
  # (localized weak density); (B) ordered fragments at inconsistent
  # observed-vs-model density scales (occupancy/B imbalance).
  #
  # check_balance turns (B) off.
  reasons = []
  n = len(frag_ccs)
  if n and cc_overall is not None and cc_overall >= overall_floor:
    cc_min = min(frag_ccs)
    if cc_min <= cc_overall - delta_weak:
      reasons.append('(A) fragment %d RSCC %.2f << overall %.2f'
                     % (frag_ccs.index(cc_min) + 1, cc_min, cc_overall))
  balances = [] if not check_balance else \
             [(i, frag_mod[i] / frag_obs[i]) for i in range(n)
              if frag_obs[i] >= obs_floor and frag_obs[i] > 0 and frag_mod[i] > 0]
  if len(balances) >= 2:
    hi = max(balances, key=lambda t: t[1])
    lo = min(balances, key=lambda t: t[1])
    if lo[1] > 0 and hi[1] / lo[1] >= balance_ratio:
      reasons.append('(B) modeling imbalance, fragment %d vs %d'
                     % (hi[0] + 1, lo[0] + 1))
  return group_args(flag='inspect' if reasons else 'consistent',
                    reason='; '.join(reasons))

def _alt_conf_short(ac):
  if ac is None:
    return '-'
  if ac.state == 'single':
    return 'sym' if (ac.symmetry is not None and ac.symmetry.self_overlap) else '-'
  if ac.state == 'alt_conf':
    return '/'.join(ac.altlocs)
  if ac.state == 'lone_altloc':
    return 'lone %s' % ac.altloc.strip()
  if ac.state == 'split_residue':
    if ac.partner is not None:
      return 'split %s -> %s %d%s %s' % (
        ac.altloc.strip(), ac.partner.chain, ac.partner.resseq,
        _partner_icode(ac.partner), ac.partner.altloc.strip())
    return 'split %s' % ac.altloc.strip()
  return '-'

def _partner_icode(partner):
  '''The insertion code; '' for a result saved before the field existed.'''
  return getattr(partner, 'icode', '')

def _partner_id_str(partner):
  return '%s %s %d%s (altloc %s)' % (
    partner.resname, partner.chain, partner.resseq, _partner_icode(partner),
    partner.altloc.strip())

def percent_bad_at_atom_centers(fofc_map_values, cutoff=FOFC_SIGMA_CUTOFF):
  '''
  Percentage of ligand atoms whose mFo-DFc value reaches +/- cutoff sigma.
  Returns 0 for an empty selection.
  '''
  n = fofc_map_values.size()
  if n == 0:
    return 0.
  n_bad = (fofc_map_values <= -cutoff).count(True) + \
          (fofc_map_values >=  cutoff).count(True)
  return 100. * n_bad / n

def map_coefficients_as_mtz_object(fmodel, fill_missing=False, isotropize=True):
  '''
  Build an MTZ object with 2mFo-DFc and mFo-DFc map coefficients from an fmodel.
  Columns: 2FOFCWT/PH2FOFCWT (2mFo-DFc) and FOFCWT/PHFOFCWT (mFo-DFc), which
  Coot recognizes automatically. Uses the same electron_density_map idiom as
  ligand_result.compute_maps so the saved maps match the tool's internal maps.
  '''
  import iotbx.mtz
  label_decorator = iotbx.mtz.label_decorator(phases_prefix="PH")
  edm = map_tools.electron_density_map(fmodel=fmodel)
  coeffs_2fofc = edm.map_coefficients(
    map_type="2mFo-DFc", isotropize=isotropize, fill_missing=fill_missing)
  coeffs_fofc = edm.map_coefficients(
    map_type="mFo-DFc", isotropize=isotropize, fill_missing=fill_missing)
  mtz_dataset = coeffs_2fofc.as_mtz_dataset(
    column_root_label="2FOFCWT", label_decorator=label_decorator)
  mtz_dataset.add_miller_array(
    coeffs_fofc, column_root_label="FOFCWT", label_decorator=label_decorator)
  return mtz_dataset.mtz_object()

# Added to alt_conf.overlap_dist in the selection that collects atom groups
# for _find_split_partner(). The selection moves a site with a symmetry mate
# within 0.5 A onto the special position, by up to 1.16 A (m-3m), so two
# sites can come out 2.32 A nearer or farther than they are.
_PARTNER_SEARCH_MARGIN = 2.4

_LIGAND_EXCLUDE_CLASSES = ["common_amino_acid", "modified_amino_acid",
  "common_rna_dna", "modified_rna_dna", "ccp4_mon_lib_rna_dna",
  "common_water", "common_element"]

def _run_result_func(lr, func):
  # module level: a multiprocessing target must be picklable
  return getattr(lr, func)()

def _run_serial(lr, func):
  """In-process _run_result_func: (args, result, err_str), as easy_mp.multi_core_run yields."""
  try:
    return [lr, func], _run_result_func(lr, func), None
  except Exception as e:
    return [lr, func], None, str(e) + "\n" + traceback.format_exc()

# =============================================================================

def _altlocs_with_heavy_atoms(rg):
  '''The altlocs of residue group rg with atoms other than H/D.'''
  return set(ag.altloc for ag in rg.atom_groups() if ag.altloc and
    any(not a.element_is_hydrogen() for a in ag.atoms()))

class manager(list):
  '''
  Manager class for all ligands
  '''
  def __init__(self,
               model,
               fmodel,
               map_manager,
               params,
               log=None):
    self.model = model
    self.params = params
    self.log   = log
    self.fmodel = fmodel
    self.map_manager = map_manager

    if self.fmodel is not None and self.map_manager is not None:
      raise Sorry('Got both reflection data and a map. Please supply only one:'
                  'a map file for cryo-EM and a reflection file for X-ray data.')

    if not (WITHIN_RADIUS_MIN <= self.params.within_radius
                             <= WITHIN_RADIUS_MAX):
      raise Sorry('within_radius must be between %s and %s A (got %s).' %
        (WITHIN_RADIUS_MIN, WITHIN_RADIUS_MAX, self.params.within_radius))

    # a map's box is not a lattice: no symmetry copies in the profile
    if self.map_manager is not None and self.params.interactions:
      self.params.ligand_interactions.symmetry = False

  # ----------------------------------------------------------------------------

  def parallel_populate(self, args):
    from libtbx import easy_mp
    # Windows has no fork: spawn would pickle each ligand_result (model, fmodel)
    nproc = 1 if os.name == "nt" else self.params.nproc
    funcs = []
    ligand_results = []
    inputs = []
    for ligand_isel, sel_str in args:
      lr = ligand_result(
        model       = self.model,
        fmodel      = self.fmodel,
        map_manager = self.map_manager,
        ligand_isel = ligand_isel,
        sel_str     = sel_str,
        params      = self.params)
      ligand_results.append(lr)
      for attr, func in lr._result_attrs.items():
        funcs.append([lr, func])
        inputs.append((sel_str, lr.altloc, func))

    results = []
    t0=time.time()
    if nproc == 1:
      calls = (_run_serial(lr, func) for lr, func in funcs)
    else:
      calls = easy_mp.multi_core_run(
        _run_result_func,
        funcs,
        nproc,
        keep_input_order=True,
        )
    for i, (args, res, err_str) in enumerate(calls):
      results.append([args, res, err_str])
      if nproc>1:
        print('\n  Returning Selection : %s AltLoc : %s Func : %s' % tuple(inputs[i]))
        print('  Cumulative time: %6.2f (s)' % (time.time()-t0))
      if err_str:
        print('Error output from Selection : %s AltLoc : %s Func : %s' % tuple(inputs[i]))
        print(err_str)
        print('_'*80)

    i=0
    for lr in ligand_results:
      for attr, func in lr._result_attrs.items():
        setattr(lr, attr, results[i][1])
        i+=1
    return ligand_results

  # ----------------------------------------------------------------------------

  def run(self):
    args = []
    for ligand_isel, sel_str in self.generate_ligand_iselections():
      args.append([ligand_isel, sel_str])
    results = self.parallel_populate(args)
    for r in results:
      self.append(r)

  # ----------------------------------------------------------------------------

  def generate_ligand_iselections(self):
    '''
    Get iselections for each ligand, each with its selection string. Stops
    with Sorry if no string selects exactly the atoms of a ligand.
    '''
    ph = self.model.get_hierarchy()
    get_class = iotbx.pdb.common_residue_names_get_class
    for model in ph.models():
      for chain in model.chains():
        for rg in chain.residue_groups():
          # H in atom groups of their own (split per conformer of a covalent
          # partner) make no conformer of the ligand: one blank ligand with
          # all its atoms
          heavy_altlocs = _altlocs_with_heavy_atoms(rg)
          conformers = rg.conformers()
          blank_only = not heavy_altlocs and conformers[0].altloc != ''
          if blank_only:
            conformers = conformers[:1]
          elif heavy_altlocs:
            conformers = [c for c in conformers if c.altloc in heavy_altlocs]
          for conformer in conformers:
            residue = conformer.only_residue()
            resname = residue.resname
            if self.params.ligand_code:
              if resname.strip() not in self.params.ligand_code:
                continue
            if (not get_class(name=resname) in _LIGAND_EXCLUDE_CLASSES):
              iselection = residue.atoms().extract_i_seq()
              if blank_only: iselection = rg.atoms().extract_i_seq()
              # blank chain id: unquoted, 'chain  and' selects nothing
              chain_id = chain.id if chain.id.strip() == chain.id and chain.id \
                else '"%s"' % chain.id
              sel_str = 'chain %s and resseq %s and resname %s ' % (chain_id,
                rg.resseq_as_int(), resname)
              altloc_str = ''
              if conformer.altloc and not blank_only:
                altloc_str = ' and (altloc %s or altloc " ")' % conformer.altloc
              # The results are computed partly from the atoms of the
              # hierarchy and partly from what the string selects, so the two
              # have to agree. The insertion code is added only if the string
              # without it does not select the ligand. No quotes: the string
              # goes into file names and a phil file.
              ligand_atoms = set(iselection)
              candidates = (sel_str + altloc_str,
                sel_str + 'and resid %s ' % rg.resid().strip() + altloc_str)
              found = False
              tried = []
              for sel_str in candidates:
                try:
                  selected = set(self.model.iselection(sel_str))
                except AtomSelectionError as e:
                  tried.append('  "%s" is not a valid selection: %s'
                    % (sel_str.strip(), str(e).splitlines()[0]))
                  continue
                if selected == ligand_atoms:
                  found = True
                  break
                tried.append('  "%s" selects %d atoms: %d are not atoms of this '
                  'ligand, %d atoms of the ligand are missed.' % (
                  sel_str.strip(), len(selected), len(selected - ligand_atoms),
                  len(ligand_atoms - selected)))
              if not found:
                # the strings write the number decoded: no leading zeros
                stored = rg.resseq.strip()
                if stored.isdigit() and stored != str(rg.resseq_as_int()):
                  tried.append('The residue number field of the ligand is '
                    '"%s"; the selection strings write the number as "%d". '
                    'Writing the number without leading zeros in the model '
                    'file avoids this.' % (stored, rg.resseq_as_int()))
                raise Sorry('\n'.join([
                  'Ligand %s: neither of the two selection strings tried '
                  'selects exactly its %d atoms.' % (' '.join((resname + ' '
                    + chain.id + ' ' + rg.resid()).split()), len(ligand_atoms))]
                  + tried + [
                  'The ligand is not validated as the model is. Changing its '
                  'residue number, insertion code, chain id or altloc in the '
                  'model file, so that it differs from any other atoms '
                  'selected (not only in upper and lower case), avoids this.']))
              #print(list(iselection), sel_str)
              yield iselection, sel_str

  # ----------------------------------------------------------------------------

  def show_ligand_counts(self):
    make_sub_header(' Ligands in input model ', out=self.log)
    for ligand_result in self:
      names = []
      for _a in ligand_result._atoms_ligand:
        names.append(_a.name.strip())
      print(ligand_result.id_str, '    ' + ', '.join(names), file=self.log)


  # ----------------------------------------------------------------------------

  def _ordered_for_display(self):
    by_key = {}
    for lr in self:
      rg = lr._atoms_ligand[0].parent().parent()
      key = (rg.parent().id.strip(), rg.resseq_as_int(), rg.icode.strip(),
             lr.resname, lr.altloc.strip())
      by_key[key] = lr
    order = []
    emitted = set()
    for lr in self:
      if id(lr) in emitted:
        continue
      order.append(lr)
      emitted.add(id(lr))
      ac = lr.get_alt_conf()
      if ac.state == 'split_residue' and ac.partner is not None:
        pk = (ac.partner.chain, ac.partner.resseq, _partner_icode(ac.partner),
              ac.partner.resname, ac.partner.altloc.strip())
        plr = by_key.get(pk)
        if plr is not None and id(plr) not in emitted:
          order.append(plr)
          emitted.add(id(plr))
    return order

  # ----------------------------------------------------------------------------

  def show_table(self, out=sys.stdout):
    '''
    Print a summary table.
    '''
    ph = self.model.get_hierarchy()

    # Define the table structure.
    columns = [
      {'headers': ['', '', 'ligand'], 'width': 16,
       'data_fn': lambda lr: f"{lr.id_str} {lr.altloc}"},

      {'headers': ['', 'RSCC', 'overall'], 'width': 9,
       'data_fn': lambda lr: f"{lr.get_ccs().rscc:.2f}" if lr.get_ccs() else 'NA'},
      {'headers': ['', 'RSCC', 'fragments'], 'width': 40,
       'data_fn': lambda lr: (
           ', '.join(f'{cc:.2f}' for cc in lr.get_ccs().frag_ccs.values())
           if lr.get_ccs() and getattr(lr.get_ccs(), 'frag_ccs', None) else '-'
       )},
      {'headers': ['', 'fragment', 'flag'], 'width': 10,
       'data_fn': lambda lr: (
           ('OK' if getattr(lr.get_ccs(), 'fragment_flag', None) == 'consistent'
            else getattr(lr.get_ccs(), 'fragment_flag', None) or '-')
           if lr.get_ccs() else '-')},

      {'headers': ['% bad', 'map values', 'Fo-Fc'], 'width': 12,
       'data_fn': lambda lr: f"{lr.get_map_values().percent_bad_at_atom_centers:.1f}" if lr.get_map_values() else 'NA'},

      {'headers': ['', 'bad', 'blobs #'], 'width': 9,
       'data_fn': lambda lr: f"{lr.get_map_values().n_bad_blobs}" if lr.get_map_values() else 'NA'},
      {'headers': ['', 'bad blobs', '% grid'], 'width': 11,
       'data_fn': lambda lr: f"{lr.get_map_values().percent_bad_blobs:.1f}" if lr.get_map_values() else 'NA'},

      {'headers': ['', '', 'clashes'], 'width': 9,
       'data_fn': lambda lr: f"{lr.get_overlaps().n_clashes}" if lr.get_overlaps() and lr.get_overlaps().n_clashes != 0 else '-'},
      {'headers': ['', '', 'H-bonds'], 'width': 9,
       'data_fn': lambda lr: f"{lr.get_overlaps().n_hbonds}" if lr.get_overlaps() and lr.get_overlaps().n_hbonds != 0 else '-'},
      {'headers': ['', 'ADPs', 'min   max   mean'], 'width': 21,
       'data_fn': lambda lr: f"{lr.get_adps().b_min:^7.1f}{lr.get_adps().b_max:^7.1f}{lr.get_adps().b_mean:^7.1f}"},
      {'headers': ['B ratio', 'ligand/', 'sites'], 'width': 9,
       'data_fn': lambda lr: (f"{lr.get_adps().b_ratio:.2f}"
           if lr.get_adps() and lr.get_adps().b_ratio is not None else '-')},
      {'headers': ['', 'occupancies', 'min   max   mean'], 'width': 21,
       'data_fn': lambda lr: f"{lr.get_occupancies().occ_min:^7.1f}{lr.get_occupancies().occ_max:^7.1f}{lr.get_occupancies().occ_mean:^7.1f}"},
      {'headers': ['bond', 'rmsz', 'outliers'], 'width': 17,
       'data_fn': lambda lr: (f"{lr.get_rmsds().bond_rmsz:.2f}  {lr.get_rmsds().bond_n_outliers}({lr.get_rmsds().bond_n})"
           if lr.get_rmsds() and lr.get_rmsds().bond_n else '-')},
      {'headers': ['angle', 'rmsz', 'outliers'], 'width': 17,
       'data_fn': lambda lr: (f"{lr.get_rmsds().angle_rmsz:.2f}  {lr.get_rmsds().angle_n_outliers}({lr.get_rmsds().angle_n})"
           if lr.get_rmsds() and lr.get_rmsds().angle_n else '-')},
      {'headers': ['dihedral', 'rmsz', 'outliers'], 'width': 17,
       'data_fn': lambda lr: (f"{lr.get_rmsds().dihedral_rmsz:.2f}  {lr.get_rmsds().dihedral_n_outliers}({lr.get_rmsds().dihedral_n})"
           if lr.get_rmsds() and lr.get_rmsds().dihedral_n else '-')},
      {'headers': ['chirality', 'rmsd', 'outliers'], 'width': 17,
       'data_fn': lambda lr: (f"{lr.get_rmsds().chirality_rmsd:.2f}  {lr.get_rmsds().chirality_n_outliers}({lr.get_rmsds().chirality_n})"
           if lr.get_rmsds() and lr.get_rmsds().chirality_n else '-')},
      {'headers': ['', 'missing', 'heavy atoms'], 'width': 22,
       'data_fn': lambda lr: (
           f"{lr.get_missing_atoms().n_missing_heavy} "
           f"({','.join(lr.get_missing_atoms().missing_heavy)})"
           if lr.get_missing_atoms().n_missing_heavy else '-')},

      {'headers': ['', 'alt', 'conf'], 'width': 22,
       'data_fn': lambda lr: (
           ('! ' if lr.get_alt_conf().flag == 'inspect' else '')
           + _alt_conf_short(lr.get_alt_conf()))},
    ]

    # The 'sites' sub-row (environment RSCC and ADPs) is written into these two
    # columns; grab them here so the lookup below survives reordering.
    def _column(headers):
      for c in columns:
        if c['headers'] == headers:
          return c
      return None
    col_rscc_overall = _column(['', 'RSCC', 'overall'])
    col_adps         = _column(['', 'ADPs', 'min   max   mean'])

    # --- From here, the code is generic and builds the table from the config above ---

    # Calculate total width and create separator line
    total_width = sum(c['width'] for c in columns) + len(columns) - 1
    separator = '-' * total_width

    # Print headers
    num_header_rows = len(columns[0]['headers'])
    print("", file=out) # Add a newline for spacing
    for i in range(num_header_rows):
      header_line = "|".join([f"{c['headers'][i]:^{c['width']}}" for c in columns])
      print(header_line, file=out)
    print(separator, file=out)

    # Print data rows
    for lr in self._ordered_for_display():
      # Build and print the main data row for the ligand
      data_cells = [f"{c['data_fn'](lr):^{c['width']}}" for c in columns]
      print("|".join(data_cells), file=out)

      # Print the 'sites' ADP info if available. sites_b_str must be reset per
      # ligand: it is filled in one conditional and used in another, so a stale
      # value would otherwise be printed for the next ligand.
      adps = lr.get_adps()
      sites_b_str = None
      if adps and adps.b_min_within is not None:
        sites_b_str = f"{adps.b_min_within:^7.1f}{adps.b_max_within:^7.1f}{adps.b_mean_within:^7.1f}"
      ccs = lr.get_ccs()
      if ccs and ccs.rscc_sites is not None:
        sites_cc_str = f"{lr.get_ccs().rscc_sites:.2f}"
        # Build the sites row cell by cell to guarantee alignment. The target
        # columns are looked up by header rather than hard-coded, so the row
        # cannot silently drift out of register if 'columns' is reordered.
        sites_row_cells = []
        for i, col in enumerate(columns):
          if i == 0:
            text = 'sites'
          elif col is col_rscc_overall:
            text = sites_cc_str
          elif col is col_adps and sites_b_str is not None:
            text = sites_b_str
          else:
            text = ''
          sites_row_cells.append(f"{text:^{col['width']}}")
        print("|".join(sites_row_cells), file=out)

      print(separator, file=out)

  # ----------------------------------------------------------------------------

  # def show_adps(self):
  #   '''
  #   Show results for ADPs of ligand and surrounding atoms
  #   '''
  #   make_sub_header(' ADPs ', out=self.log)
  #   pad1 = ' '*18
  #   print(pad1, "min   max    mean   n_iso   n_aniso", file=self.log)
  #   for id_tuple, ligand_dict in self.items():
  #     for altloc, lr in ligand_dict.items():
  #       adps = lr.get_adps()
  #       print(lr.id_str.ljust(14), '%7s%7s%7s%7s%7s' %
  #         (round(adps.b_min,1), round(adps.b_max,1), round(adps.b_mean,1),
  #          adps.n_iso, adps.n_aniso), file = self.log)
  #       if (adps.b_mean_within is not None):
  #         print('neighbors'.ljust(14), '%7s%7s%7s' %
  #           (round(adps.b_min_within,1), round(adps.b_max_within,1),
  #            round(adps.b_mean_within,1) ), file = self.log)


  # def show_ligand_occupancies(self):
  #   '''
  #   Show results for ligand occupancies
  #   '''
  #   make_sub_header(' Occupancies ', out=self.log)
  #   pad1 = ' '*20
  #   print('If three values: min, max, mean, otherwise the same occupancy for entire ligand.', \
  #     file=self.log)
  #   for id_tuple, ligand_dict in self.items():
  #     for altloc, lr in ligand_dict.items():
  #       occs = lr.get_occupancies()
  #       if (occs.occ_min == occs.occ_max):
  #         print(lr.id_str.ljust(16), occs.occ_min, file = self.log)
  #       else:
  #         print(lr.id_str.ljust(16), '%s   %s   %s' %
  #           (occs.occ_min, occs.occ_max, occs.occ_mean), file = self.log)


  # def show_ccs(self):
  #   '''
  #   Show results for correlation coefficients
  #   '''
  #   if self.fmodel is None: return
  #   make_sub_header(' Correlation coefficients ', out=self.log)
  #   for id_tuple, ligand_dict in self.items():
  #     for altloc, lr in ligand_dict.items():
  #       ccs = lr.get_ccs()
  #       cc_two_fofc = round(ccs.cc_two_fofc, 2)
  #       cc_fofc = round(ccs.cc_fofc, 2)
  #       fofc_min  = round(ccs.fofc_min, 2)
  #       fofc_max  = round(ccs.fofc_max, 2)
  #       fofc_mean = round(ccs.fofc_mean, 2)
  #       print(lr.id_str.ljust(16),
  #         cc_two_fofc, cc_fofc, fofc_min, fofc_max, fofc_mean, file = self.log)


  def show_nonbonded_overlaps(self):
    '''
    Print results for overlaps
    '''
    make_sub_header(' Nonbonded overlaps', out=self.log)
    if self.map_manager is not None:
      print('Map input: contacts across the map box (its crystal symmetry, not a '
        'lattice) are not counted, here and in the clashes and H-bonds columns.',
        file=self.log)
    for lr in self:
      clashes_result = lr.get_overlaps()
      print('\n' + lr.id_str, file=self.log)
      if clashes_result is None:
        print('Model has no H atoms: overlaps not computed', file=self.log)
        continue
      print(clashes_result.clashes_str, file=self.log)

  def interactions_summary_rows(self):
    """One row per ligand (conformer): (label, profile dict or None)."""
    return [(("%s %s" % (lr.id_str, lr.altloc)).strip(), lr.get_interactions())
      for lr in self._ordered_for_display()]

  def show_interactions(self, out=None):
    """
    The ligand interaction profiles (validate_ligands.interactions): a summary
    table, the check against the overlap and H-bond columns, then the entries.
    """
    log = out if out is not None else self.log
    if not self.params.interactions:
      return
    make_sub_header(' Ligand interactions (experimental) ', out=log)
    print("mmtbx.validation.ligand_interactions; vdW classes are probe2's (so small "
      "overlap, cc close contact, wc wide contact); metal: coordination by bond valence "
      "(mmtbx.ions R0, v >= %g v.u.); pi: pi stacking (PLIP criteria).%s" % (
      self.params.ligand_interactions.metal.min_valence,
      "" if
      self.params.ligand_interactions.symmetry else " Symmetry copies off (map input)."),
      file=log)
    print('', file=log)
    head = ("ligand", "H-bonds", "salt", "possible", "metal", "pi", "clashes", "vdW so",
      "cc", "wc", "symmetry", "pnp/probe2", "time (s)")
    head2 = ("", "", "bridges", "salt br.", "", "", "", "", "", "", "contacts", "disagree", "")
    fmt = "%-18s|%8s |%8s |%9s |%6s |%4s |%8s |%7s |%5s |%5s |%9s |%11s |%9s"
    print(fmt % head, file=log)
    print(fmt % head2, file=log)
    print("-" * 122, file=log)
    mismatches = []
    for label, r in self.interactions_summary_rows():
      if r is None:
        continue
      if r["status"] != "ok":
        print("%-18s| %s: %s" % (label, r["status"], r["reason"]), file=log)
        continue
      c = r["counts"]
      print(fmt % (label, c["hbond"], c["salt_bridge"], c["possible_salt_bridge"],
        c.get("metal", 0), c.get("pi_stacking", 0), c["clash"], c["vdw_so"], c["vdw_cc"],
        c["vdw_wc"], c["symmetry_contacts"],
        c["disagreements"], "%.1f" % r["seconds"]), file=log)
      lr = [x for x in self if ("%s %s" % (x.id_str, x.altloc)).strip() == label][0]
      ov = lr.get_overlaps()
      vc = r["validate_ligands_counts"]
      if ov is not None and (ov.n_clashes, ov.n_hbonds) != (vc["n_clashes"], vc["n_hbonds"]):
        mismatches.append("%s: clashes %d vs %d, H-bonds %d vs %d" % (label, vc["n_clashes"],
          ov.n_clashes, vc["n_hbonds"], ov.n_hbonds))
    print('', file=log)
    print("Clashes and H-bonds here are entries with the environment (a clash entry "
      "merges pairs that share an atom and are in line; H-bonds include probe2-only "
      "ones). The clashes and H-bonds columns of the table above count pnp's records, "
      "ligand-internal ones included; counted that way, the profile %s." % (
      "gives the same numbers for every ligand" if not mismatches else "differs: " +
      "; ".join(mismatches)), file=log)
    for label, r in self.interactions_summary_rows():
      if r is None:
        continue
      print('\n%s' % label, file=log)
      if r["status"] != "ok":
        print("  %s: %s" % (r["status"], r["reason"]), file=log)
        continue
      for w in r["warnings"]:
        print("  warning: %s" % w["message"], file=log)
      order = dict([(t, k) for k, t in enumerate(("hbond", "salt_bridge",
        "possible_salt_bridge", "metal", "pi_stacking", "clash", "vdw"))])
      sub = dict([(t, k) for k, t in enumerate(profile_vdw_subtypes)])
      for e in sorted(r["entries"], key=lambda e: (order.get(e["type"], 9),
          sub.get(e["subtype"], 9), e["distance"] if e["distance"] is not None else 99)):
        t = e["type"] if e["type"] != "vdw" else "vdw %s" % e["subtype"]
        if e["type"] in ("salt_bridge", "possible_salt_bridge", "metal", "pi_stacking") and \
            e["subtype"]:
          t = "%s (%s)" % (e["type"].replace("_", " "), e["subtype"])
        print("  %-32s %-62s %5s  %s" % (t.replace("_", " "), _compact_labels(e["labels"]),
          "%.2f" % e["distance"] if e["distance"] is not None else "-",
          e["cross_check"] or ", ".join(e["sources"])), file=log)

  def interactions_as_dict(self):
    """The JSON content: parameters, versions, every ligand's profile."""
    import platform
    from libtbx.version import get_version
    return dict(
      parameters=profile_parameters(self.params.ligand_interactions),
      versions=dict(cctbx=get_version(fail_with_none=True),
        python=platform.python_version()),
      ligands=[dict(ligand=label, **r) if r is not None else dict(ligand=label)
        for label, r in self.interactions_summary_rows()])

  def show_sites_within(self):
    make_sub_header(' Sites within %g A' % self.params.within_radius,
                    out=self.log)
    for lr in self:
      adps    = lr.get_adps()
      isel_within_noH = adps.isel_within_noH
      ph_within = lr._ph.select(isel_within_noH)
      print(lr.id_str, file=self.log)
      for rg in ph_within.residue_groups():
        for c in rg.conformers():
          print('    ' + c.only_residue().id_str().split('"')[1], file=self.log)

  def show_fragmentation(self):
    '''
    Fragments of every ligand copy. Copies of one ligand can differ - atoms
    missing in one of them, different per-fragment density - so each is shown.
    A copy whose fragments hold exactly the same atom names as one already
    printed lists only its values, to keep the section short.
    '''
    make_sub_header(' Fragments', out=self.log)
    seen = {}
    for lr in self:
      frag_isels = lr.ligand_rigid_components_isels
      ccs = lr.get_ccs()
      # frag_obs/frag_mod are ordered by fragment (same order as frag_isels)
      fo = list(ccs.frag_obs.values()) if (ccs and getattr(ccs, 'frag_obs', None)) else None
      fm = list(ccs.frag_mod.values()) if (ccs and getattr(ccs, 'frag_mod', None)) else None
      frag_names = [[lr._ph.atoms()[idx].name for idx in rigid_comp]
                    for rigid_comp in frag_isels]
      def values(i):
        if fo is not None and fm is not None and i < len(fo):
          return '(obs/model %.2f/%.2f)' % (fo[i], fm[i])
        return ''
      key = (lr.resname, tuple(tuple(n.strip() for n in names)
                               for names in frag_names))
      print('\n', file=self.log)
      if key in seen:
        print('%s  (same fragments as %s)' % (lr.id_str, seen[key]), file=self.log)
        if getattr(lr, 'fragments_approximate', None):
          print('  fragments %s' % lr.fragments_approximate, file=self.log)
        for i in range(len(frag_names)):
          v = values(i)
          if v:
            print('  fragment %s:\t' % (i + 1), v, file=self.log)
        continue
      seen[key] = lr.id_str
      print(lr.id_str, file=self.log)
      if getattr(lr, 'fragments_approximate', None):
        print('  fragments %s' % lr.fragments_approximate, file=self.log)
      for i, names in enumerate(frag_names):
        print('  fragment %s:\t' % (i + 1),
              ", ".join(names) + ('\t' + values(i) if values(i) else ''),
              file=self.log)

# =============================================================================

class ligand_result(object):
  '''
  Class storing validation info per ligand
  '''
  def __init__(self,
               model,
               fmodel,
               map_manager,
               ligand_isel,
               sel_str,
               params):
    self.model       = model
    self.fmodel      = fmodel
    self.map_manager = map_manager
    self.ligand_isel = ligand_isel
    self.sel_str     = sel_str
    self.params      = params

    # results
    self._result_attrs = {
      '_occupancies'   : 'get_occupancies',
      '_adps'          : 'get_adps',
      #'_owab'          : 'get_owab',
      '_overlaps'      : 'get_overlaps',
      '_rmsds'         : 'get_rmsds',
      '_ccs'           : 'get_ccs',
      #'_is_suspicious' : 'check_if_suspicious',
      '_map_values'    : 'get_map_values',
      '_missing_atoms' : 'get_missing_atoms',
      '_alt_conf'      : 'get_alt_conf',
      #'_qmr'           : 'get_qmr',
      #'_polder_ccs'  : 'get_polder_ccs',
    }

    if params.interactions:
      self._result_attrs['_interactions'] = 'get_interactions'

    self.within_radius = params.within_radius

    self._set_internals()
    self.d_min = None
    if self.fmodel is not None:
      self.d_min = self.fmodel.f_obs().d_min()
    elif self.map_manager is not None:
      self.d_min = params.resolution

    for attr, func in self._result_attrs.items():
      setattr(self, attr, None)
      assert hasattr(self, func)

    self._fragment()

  # ----------------------------------------------------------------------------

  def __repr__(self):
    outl = 'ligand %s\n' % self.id_str
    for attr in self._result_attrs:
      outl += '  %s : %s\n' % (attr, getattr(self, attr))
    return outl

  # ----------------------------------------------------------------------------

#  def check_if_suspicious(self):
#    '''
#    If ligand metrics fulfil certain criteria, it is flagged as suspicious
#    '''
#    if self._is_suspicious is not None:
#      return self._is_suspicious
#    #
#    self._is_suspicious = False
#    # get info
#    n_atoms = self._atoms_ligand_noH.size()
#    occs = self.get_occupancies()
#    adps = self.get_adps()
#    clashes = self.get_overlaps()
#    ccs = None
#    map_vals = None
#
#    #if self.fmodel is not None:
#    #  ccs = self.get_ccs()
#    #  map_vals = self.get_map_values()
#    # apply criteria for metrics
#    if ccs is not None:
#      if ccs.rscc < 0.8:
#        self._is_suspicious = True
#    if adps.b_mean_within is not None:
#      if adps.b_mean > 3 * adps.b_mean_within:
#        self._is_suspicious = True
#    if occs.occ_mean == 0.:
#      self._is_suspicious = True
#    if clashes is not None:
#      if clashes.n_clashes > 0.5 * n_atoms:
#        self._is_suspicious = True
#    #if map_vals is not None:
#    #  if (map_vals.fofc_map_values<-3).count(True) >= 0.5 * n_atoms:
#    #    self._is_suspicious = True
#    #
#    return self._is_suspicious

  # ----------------------------------------------------------------------------

  def _has_ccd_placeholder_restraints(self):
    '''
    True if the ligand's restraints are the placeholder that reduce2 generates
    from the CCD to place H on a residue not in the monomer library (bond
    sigma 0.1 A, angle and torsion sigma 1 deg). It stays in the model's
    monomer library server after placement.
    '''
    # not the module's os: tst_validate_ligands_3 test39 replaces it
    from os.path import basename
    from mmtbx.hydrogens.reduce_hydrogen import auto_restraint_name
    resname = self._atoms_ligand[0].parent().resname.strip()
    comp = self.model.get_mon_lib_srv().get_comp_comp_id_direct(resname)
    source_info = getattr(comp, 'source_info', None)
    if not source_info: return False
    return basename(source_info) == auto_restraint_name(resname)

  # ----------------------------------------------------------------------------

  def get_rmsds(self):

    if self._rmsds is not None:
      return self._rmsds
    if self._has_ccd_placeholder_restraints():
      # as for a ligand without restraints: nothing validated
      self._rmsds = group_args(
        bond_rmsd = 0, bond_rmsz = 0, bond_n = 0, bond_n_outliers = 0,
        angle_rmsd = 0, angle_rmsz = 0, angle_n = 0, angle_n_outliers = 0,
        chirality_rmsd = 0, chirality_n = 0, chirality_n_outliers = 0,
        planarity_rmsd = 0,
        dihedral_rmsd = 0, dihedral_rmsz = 0, dihedral_n = 0,
        dihedral_n_outliers = 0)
      return self._rmsds
    # ligand without H atoms
    model_ligand = self.model.select(self.ligand_isel_noH)
    #print(list(self.ligand_isel_noH))
    stats = model_ligand.geometry_statistics()

    bond = stats.bond(origin_id=0)
    #print('number bond outliers', len(bond.outliers))
    #print('bond rmsd',bond.mean)
    bond_z = stats.bond(origin_id=0, return_rmsZ=True)
    #print('bond rmsz',bond_z.mean)

    angle = stats.angle(origin_id=0)
    #print('number angle outliers', len(angle.outliers))
    #print('angle rmsd',angle.mean)
    angle_z = stats.angle(origin_id=0, return_rmsZ=True)
    #print('angle rmsz',angle_z.mean)

    dihedral = stats.dihedral()
    #print('number dihedral outliers', len(dihedral.outliers))
    #print('dihedral rmsd',dihedral.mean)
    dihedral_z = stats.dihedral(return_rmsZ=True)

    # Chirality has no rmsZ counterpart: stats.chirality() takes no
    # return_rmsZ argument, so only the rmsd is available.
    chirality = stats.chirality()

    plane = stats.planarity()
    #print('plane rmsd', plane.mean)

    # Note that geo.bond.outliers will be empty list, need to supply origin_id
    # in stats.bond() to get list of outliers
    # So the stats.result() object does not have the list of outliers
    # geo = stats.result()

    self._rmsds = group_args(
      bond_rmsd  = bond.mean,
      bond_rmsz  = bond_z.mean,
      bond_n     = bond.n,
      bond_n_outliers = len(bond.outliers),
      angle_rmsd = angle.mean,
      angle_rmsz = angle_z.mean,
      angle_n     = angle.n,
      angle_n_outliers = len(angle.outliers),
      chirality_rmsd = chirality.mean,
      chirality_n    = chirality.n,
      chirality_n_outliers = len(chirality.outliers),
      planarity_rmsd = plane.mean,
      dihedral_rmsd = dihedral.mean,
      dihedral_rmsz = dihedral_z.mean,
      dihedral_n     = dihedral.n,
      dihedral_n_outliers = len(dihedral.outliers),)
    return self._rmsds

  # ----------------------------------------------------------------------------

  def get_occupancies(self):
    '''
    Get occupancies of non-H atoms
    '''
    if self._occupancies is not None:
      return self._occupancies
    eps = 1.e-6
    occ = self._atoms_ligand_noH.extract_occ()
    occ_mmm = occ.min_max_mean()

    self._occupancies = group_args(
      occ_min             = occ_mmm.min,
      occ_max             = occ_mmm.max,
      occ_mean            = occ_mmm.mean,
      negative_count      = (occ<0).count(True),
      negative_isel       = (occ<0).iselection(),
      zero_count          = (flex.abs(occ)<eps).count(True),
      zero_isel           = (flex.abs(occ)<eps).iselection(),
      )

    return self._occupancies

  # ----------------------------------------------------------------------------

  def get_missing_atoms(self):
    if self._missing_atoms is not None:
      return self._missing_atoms
    # Were restraints applied to this ligand? Without them the geometry rmsZ
    # values are vacuous. A monomer library lookup does not answer this: the
    # entry can exist while the atom names in the model do not match it, and
    # then no restraints are built (while missing atoms are still reported,
    # they come from the library entry).
    has_restraints = self.get_rmsds().bond_n > 0
    missing_dict = self.model.get_missing_atoms() or {}
    ag = self._atoms_ligand[0].parent()
    resid_tail = ag.id_str()[1:]
    missing_heavy = []
    for key, item in missing_dict.items():
      if not key.endswith(resid_tail):
        continue
      if self.altloc.strip() and not key.startswith('"%s"' % self.altloc):
        continue
      heavy = item.get('missing', {}).get('heavy', {})
      missing_heavy = sorted(name.strip() for name in heavy)
      break
    self._missing_atoms = group_args(
      missing_heavy   = missing_heavy,
      n_missing_heavy = len(missing_heavy),
      has_restraints  = has_restraints)
    return self._missing_atoms

  # ----------------------------------------------------------------------------

  def _conformer_occ(self, altloc, rg):
    '''
    Mean occupancy of one alternate conformer, over non-H atoms only.

    Defensive: a conformer's occupancy is a property of its heavy atoms, so
    hydrogens are excluded rather than trusted. Any model whose H occupancies
    disagree with their parents would shift the conformer occupancies and make
    the sum check meaningless.
    '''
    occs = flex.double()
    for ag in rg.atom_groups():
      if ag.altloc.strip() != altloc: continue
      for atom in ag.atoms():
        if atom.element_is_hydrogen(): continue
        occs.append(atom.occ)
    if occs.size() == 0:
      return 0.0
    return flex.mean(occs)

  def _find_split_partner(self, overlap_dist):
    '''
    The atom group that models this ligand as another residue, in another
    altloc. Of several, a ligand comes before a non-ligand, then the
    nearest: the order of the atoms in the file does not decide. The distance
    is the shortest between non-H atoms through any symmetry operator, the
    identity included, with the sites as the model has them. It decides both
    whether an atom group is near enough (overlap_dist) and which is nearest.
    '''
    get_class = iotbx.pdb.common_residue_names_get_class
    own_altloc = self.altloc.strip()
    sel = ("within(%g, (%s)) and not (%s) "
           "and not (altloc ' ') and not (element H or element D)"
           % (overlap_dist + _PARTNER_SEARCH_MARGIN, self.sel_str_noH,
              self.sel_str))
    isel = self.model.iselection(sel)
    if isel.size() == 0:
      return None
    atoms = self._ph.atoms()
    own_model = atoms[self.ligand_isel_noH[0]].parent().parent().parent(
      ).parent().memory_id()
    candidates = {}
    for i_seq in isel:
      ag  = atoms[i_seq].parent()
      if ag.memory_id() in candidates:
        continue
      prg = ag.parent()
      # a file can hold several models: the selection does not tell them apart
      if prg.parent().parent().memory_id() != own_model:
        continue
      # in the ligand's model this also leaves out its own residue: its only
      # altloc with non-H atoms is own_altloc
      alt = ag.altloc.strip()
      if not alt or alt == own_altloc:
        continue
      # an altloc on H atoms alone is no conformer, here and in get_alt_conf()
      if len(_altlocs_with_heavy_atoms(prg)) != 1:
        continue
      candidates[ag.memory_id()] = ag
    if not candidates:
      return None
    # Per atom group the shortest squared distance to the ligand, through any
    # symmetry operator, the sites as the model has them. Not
    # xray.structure.closest_distances: it moves a site whose symmetry mate is
    # within min_distance_sym_equiv onto the special position. An atom group
    # without a pair inside overlap_dist is no candidate.
    n_ligand = self.ligand_isel_noH.size()
    isel = self.ligand_isel_noH.deep_copy()
    owners = []
    for key, ag in candidates.items():
      for atom in ag.atoms():
        if atom.element_is_hydrogen(): continue
        isel.append(atom.i_seq)
        owners.append(key)
    asu_mappings = self._xrs.select(isel).asu_mappings(
      buffer_thickness=overlap_dist)
    pg = crystal.neighbors_fast_pair_generator(
      asu_mappings=asu_mappings, distance_cutoff=overlap_dist)
    dist_sq = {}
    for pair in pg:
      i, j = sorted((pair.i_seq, pair.j_seq))
      if i < n_ligand <= j:
        key = owners[j - n_ligand]
        dist_sq[key] = min(pair.dist_sq, dist_sq.get(key, pair.dist_sq))
    candidates = [ag for key, ag in candidates.items() if key in dist_sq]
    if not candidates:
      return None
    def is_ligand(ag):
      return get_class(name=ag.resname) not in _LIGAND_EXCLUDE_CLASSES
    def rank(ag):
      prg = ag.parent()
      sites = flex.vec3_double(
        [a.xyz for a in ag.atoms() if not a.element_is_hydrogen()])
      return (not is_ligand(ag), dist_sq[ag.memory_id()],
              prg.parent().id, prg.resseq_as_int(), prg.icode, ag.altloc,
              ag.resname, sorted(sites), prg.resseq)
    ag = min(candidates, key=rank)
    prg = ag.parent()
    return group_args(
      chain     = prg.parent().id.strip(),
      resseq    = prg.resseq_as_int(),
      icode     = prg.icode.strip(),
      altloc    = ag.altloc,
      resname   = ag.resname.strip(),
      occ       = self._conformer_occ(ag.altloc.strip(), prg),
      is_ligand = is_ligand(ag))

  def _symmetry_overlap(self, sym_overlap_dist):
    xrs = self._xrs_ligand_noH
    cs = xrs.crystal_symmetry()
    if cs is None or cs.unit_cell() is None or cs.space_group() is None:
      return None
    dists = {} # symmetry operator: shortest distance
    try:
      asu_mappings = xrs.asu_mappings(buffer_thickness=sym_overlap_dist)
      pg = crystal.neighbors_fast_pair_generator(
        asu_mappings=asu_mappings, distance_cutoff=sym_overlap_dist)
      for pair in pg:
        rt_mx_ji = asu_mappings.get_rt_mx_ji(pair)
        if rt_mx_ji.is_unit_mx():
          continue
        d = pair.dist_sq ** 0.5
        # A pair is given once: the inverse operator relates the same two
        # atoms, at the same distance.
        for op in set([str(rt_mx_ji), str(rt_mx_ji.inverse())]):
          dists[op] = min(d, dists.get(op, d))
      # An atom at full occupancy that cctbx places on a special position has
      # been moved onto the symmetry element by process(). The pair generator
      # gives no pair for it with its own symmetry mate; the distance is zero.
      site_symmetry_table = xrs.site_symmetry_table()
      for i_seq in xrs.special_position_indices():
        for rt_mx in site_symmetry_table.get(i_seq).matrices():
          if not rt_mx.is_unit_mx():
            dists[str(rt_mx)] = 0.
    except Exception:
      return None
    if not dists:
      return None
    special_ops = sorted(op for op, d in dists.items() if d < 0.1)
    return group_args(
      self_overlap        = True,
      on_special_position = bool(special_ops),
      sym_ops             = sorted(dists),
      special_ops         = special_ops,
      min_dist            = min(dists.values()))

  def _alt_conf_reason(self, state, altlocs, resnames, hetero, partner,
                       occupancy, symmetry):
    parts = []
    if state == 'single':
      parts.append('single conformation')
    elif state == 'alt_conf':
      parts.append('alt confs %s' % '/'.join(altlocs))
    elif state == 'lone_altloc':
      parts.append('lone altloc %s (no partner conformation found)'
                   % self.altloc.strip())
    elif state == 'split_residue':
      parts.append('altloc %s; partner modelled as %s'
                   % (self.altloc.strip(), _partner_id_str(partner)))
    if hetero:
      parts.append('alternate conformations model different chemical entities (%s)'
                   % ', '.join(resnames))
    if occupancy is not None and not occupancy.sum_ok:
      parts.append('occupancies sum to %.2f' % occupancy.occ_sum)
    if symmetry is not None and symmetry.self_overlap:
      if symmetry.on_special_position:
        parts.append('on special position (%s)'
                     % ', '.join(symmetry.special_ops))
      else:
        parts.append('symmetry mate overlaps (%s, min %.2f A)'
                     % (', '.join(symmetry.sym_ops), symmetry.min_dist))
    return '; '.join(parts)

  def get_alt_conf(self):
    if self._alt_conf is not None:
      return self._alt_conf
    p = self.params.alt_conf
    rg = self._atoms_ligand[0].parent().parent()
    altlocs = sorted(_altlocs_with_heavy_atoms(rg))
    own_altloc = self.altloc.strip()

    partner = None
    if len(altlocs) == 0:
      state = 'single'
    elif len(altlocs) >= 2:
      state = 'alt_conf'
    else:
      partner = self._find_split_partner(p.overlap_dist)
      state = 'split_residue' if partner is not None else 'lone_altloc'

    if state == 'alt_conf':
      resnames = sorted(set(ag.resname.strip() for ag in rg.atom_groups()
                            if ag.altloc in altlocs))
      hetero = len(resnames) > 1
    elif state == 'split_residue':
      resnames = sorted(set([self.resname, partner.resname]))
      # A water/residue/ion partner is not a different *chemical entity* in the
      # concerning sense; only a genuine ligand partner counts as hetero.
      hetero = partner.is_ligand and len(resnames) > 1
    else:
      resnames = [self.resname]
      hetero = False

    occupancy = None
    if state != 'single':
      self_occ = self._conformer_occ(own_altloc, rg)
      partner_occ = None
      if state == 'alt_conf':
        occ_sum = sum(self._conformer_occ(a, rg) for a in altlocs)
      elif state == 'split_residue':
        partner_occ = partner.occ
        occ_sum = self_occ + partner_occ
      else:
        occ_sum = self_occ
      occupancy = group_args(
        self_occ    = self_occ,
        partner_occ = partner_occ,
        occ_sum     = occ_sum,
        # 1.e-6: a sum at the tolerance is not flagged for roundoff
        sum_ok      = abs(occ_sum - 1.0) <= p.occ_tol + 1.e-6)
    symmetry = self._symmetry_overlap(p.sym_overlap_dist)

    inspect = (state == 'lone_altloc'
               or (state == 'split_residue' and partner.is_ligand)
               or hetero
               or (occupancy is not None and not occupancy.sum_ok)
               or (symmetry is not None and symmetry.self_overlap))

    reason = self._alt_conf_reason(
      state, altlocs, resnames, hetero, partner, occupancy, symmetry)

    self._alt_conf = group_args(
      state     = state,
      flag      = 'inspect' if inspect else 'ok',
      altloc    = self.altloc,
      altlocs   = altlocs,
      resnames  = resnames,
      hetero    = hetero,
      partner   = partner,
      occupancy = occupancy,
      symmetry  = symmetry,
      reason    = reason)
    return self._alt_conf

  # ----------------------------------------------------------------------------

  def get_adps(self):
    '''
    Get isotropic B-factors of non-H atoms
    '''
    if self._adps is not None:
      return self._adps
    b_isos  = self._xrs_ligand_noH.extract_u_iso_or_u_equiv() * adptbx.u_as_b(1.)
    n_iso   = self._xrs_ligand_noH.use_u_iso().count(True)
    n_aniso = self._xrs_ligand_noH.use_u_aniso().count(True)
    n_zero  = (b_isos < 0.01).count(True)
    #n_above_100 = (b_isos > 100).count(True)
    #isel_above_100 = (b_isos > 100).iselection()
    b_min, b_max, b_mean = b_isos.min_max_mean().as_tuple()

    xrs_within_noH = self._xrs.select(self.isel_within_noH)
    b_isos_within = xrs_within_noH.extract_u_iso_or_u_equiv() * adptbx.u_as_b(1.)
    b_min_within, b_max_within, b_mean_within = b_isos_within.min_max_mean().as_tuple()

    # Ligand B relative to the B of its environment. Undefined when the ligand
    # has no environment within within_radius (b_mean_within is None) or when
    # that environment has zero mean B.
    b_ratio = None
    if b_mean_within:
      b_ratio = b_mean / b_mean_within

    self._adps = group_args(
      n_iso           = n_iso,
      n_aniso         = n_aniso,
      n_zero          = n_zero,
      b_min           = b_min,
      b_max           = b_max,
      b_mean          = b_mean,
      b_min_within    = b_min_within,
      b_max_within    = b_max_within,
      b_mean_within   = b_mean_within,
      b_ratio         = b_ratio,
      isel_within_noH = self.isel_within_noH
      )

    return self._adps

  # ----------------------------------------------------------------------------

  def get_owab(self):
    '''
    Compute occupancy weighted average B-factor (owab)
    '''
    if self._owab is not None:
      return self._owab
    #
    eps = 1.e-6
    occ = self._atoms_ligand_noH.extract_occ()
    b_isos  = self._xrs_ligand_noH.extract_u_iso_or_u_equiv() * adptbx.u_as_b(1.)
    sum_occ = flex.sum(occ)
    # yes, sum_occ=0 really happens: 2ace, 1lmc, 1lrl, 1v2u, 2ou9
    if sum_occ < eps:
      sum_occ = 1.e-6
    owab = flex.sum(occ*b_isos)/sum_occ
    self._owab = owab

    return self._owab

  # ----------------------------------------------------------------------------

  def _set_internals(self):
    self._ph = self.model.get_hierarchy()
    self._atoms_ligand = self._ph.select(self.ligand_isel).atoms()
    self._xrs = self.model.get_xray_structure()
    self._xrs_ligand = self._xrs.select(self.ligand_isel)

    for rg in self._ph.select(self.ligand_isel).residue_groups():
      heavy_altlocs = _altlocs_with_heavy_atoms(rg)
      for c in rg.conformers():
        _resname = c.only_residue().resname
        self.altloc = c.altloc if c.altloc in heavy_altlocs else ''

    self.resname = _resname.strip()

    _id_str = self._atoms_ligand[0].id_str()

    if _id_str.startswith("model"):
      _id_str = _id_str.split('pdb="')[1].split('"')[0]
    else:
      _id_str = _id_str.split('"')[1]
    #_id_str = _id_str.strip().split(' ')
    #self.id_str = " ".join(_id_str[1:]).strip()
    self.id_str = _id_str[4:].strip()
    #
    _noH = ' and not (element H or element D)'
    self.sel_str_noH = self.sel_str + _noH
    self.ligand_isel_noH = self.model.iselection(self.sel_str_noH)

    self._xrs_ligand_noH = self._xrs.select(self.ligand_isel_noH)
    #self._xrs_ligand_noH = \
    #  self.model.select(self.ligand_isel_noH).get_xray_structure()
    self._atoms_ligand_noH = self._ph.select(self.ligand_isel_noH).atoms()

    # no quotes in file names (Windows)
    new_s = re.sub(r"\band\b", "", self.sel_str).replace('"', '')
    self.fn_string = re.sub(r"\s+", "_", new_s.strip())  # strip + collapse spaces

    # ------ sites ------
    sel_within_str_noH = '(residues_within (%s, %s)) and (protein or dna or rna) \
    and not (element H or element D) and not (%s)' % \
    (self.within_radius, self.sel_str, self.sel_str)
    #sel_within_bool_sel = self.model.selection(sel_within_str_noH)
    self.isel_within_noH = self.model.iselection(sel_within_str_noH)

  # ----------------------------------------------------------------------------

  def _fragment(self):
    ag_ligand = self._atoms_ligand[0].parent()
    mon_lib_srv = self.model.get_mon_lib_srv()
    cif_object, ani = mon_lib_srv.get_comp_comp_id_and_atom_name_interpretation(
      residue_name=ag_ligand.resname, atom_names=ag_ligand.atoms().extract_name())
    #print(dir(cif_object))
    #cif_object.show()
    # the conformer of the first atom_group; bond orders and charges from
    # rdkit_utils.residue_molecule, else approximate fragments (flagged)
    rc = rdkit_utils.residue_rigid_components(
      model         = self.model,
      residue_group = ag_ligand.parent(),
      altloc        = ag_ligand.altloc.strip(),
      limit_iterations = self.params.limit_bond_order_search)
    self.ligand_rigid_components_isels = rc.components
    self._frag_mol, self._rdkit_frags = rc.mol, rc.frags
    self.fragments_approximate = rc.approximate
    missing_names = self.get_missing_atoms().missing_heavy
    self._draw_mol, self._draw_missing_idxs = \
      rdkit_utils.build_drawing_mol_with_missing(
        self._frag_mol, cif_object, missing_names)
    # PNG generation is deferred to as_picklable_snapshot() where CC values
    # are available and can be annotated directly onto the figure.

    # -------------------------------------------------------------------------
    # START hack for displaying fragments with individual colors in Coot
    # -------------------------------------------------------------------------
#    coot_list = []
#    import boost_adaptbx.boost.python as bp
#    ext = bp.import_ext("cctbx_geometry_restraints_ext")
#    def clean(s):
#      return s.replace('pdb=', '').replace('"', '')#.strip()
#    for _isel in self.ligand_rigid_components_isels:
#      coot_dict = {}
#      coot_dict['color'] = 'red'
#      coot_dict['name'] = 'frag'
#      coot_dict['positition_pairs'] = []
#      m = self.model.select(_isel)
#      grm = m.get_restraints_manager()
#      bond_proxies_simple, asu = grm.geometry.get_all_bond_proxies(
#        sites_cart = m.get_sites_cart())
#      all_proxies = [p for p in bond_proxies_simple]
#      for proxy in asu:
#        all_proxies.append(proxy)
#      for proxy in all_proxies:
#        if(  isinstance(proxy, ext.bond_simple_proxy)): i,j=proxy.i_seqs
#        elif(isinstance(proxy, ext.bond_asu_proxy)):    i,j=proxy.i_seq,proxy.j_seq
#        else: assert 0 # never goes here
#        atoms = m.get_atoms()
#        s1 = clean(atoms[i].id_str())
#        s2 = clean(atoms[j].id_str())
#        print("\t%s --- %s " %  (s1, s2))
#        coot_dict['positition_pairs'].append([atoms[i].xyz, atoms[j].xyz])
#      coot_list.append(coot_dict)

#    print(coot_list)
    # -------------------------------------------------------------------------
    # END hack
    # -------------------------------------------------------------------------

    #for rigid_comp in ligand_rigid_components_isels:
    #  print('fragment')
    #  print(list(rigid_comp))
    #  print(", ".join(self._ph.atoms()[idx].name for idx in rigid_comp))

  # ----------------------------------------------------------------------------

  def get_qmr(self):
    if self._qmr is not None:
      return self._qmr
    if not self.params.run_qmr:
      return

    skip=True
    for exclude in ['SO4', 'PO4', 'GOL']:
      if self.sel_str.find(' %s '%exclude)>-1: break
    else:
      skip=False
    if skip: return

    from libtbx.utils import null_out
    from mmtbx.geometry_restraints.quantum_interface import get_qm_restraints_scope
    qi_phil_string = get_qm_restraints_scope()
    replacements={' selection = None' : ' selection = "%s"' % self.sel_str,
      'read_output_to_skip_opt_if_available = False' : 'read_output_to_skip_opt_if_available = True',
      'capping_groups = False' : 'capping_groups = True',
      ' starting_strain' : ' *starting_strain',
      'ignore_x_h_distance_protein = False' : 'ignore_x_h_distance_protein = True',
      ' pdb_final_buffer' : ' *pdb_final_buffer',
      ' pdb_buffer' : ' *pdb_buffer',
      }
    for s1, s2 in replacements.items():
      qi_phil_string=qi_phil_string.replace(s1, s2)

    outl ='qi {'
    for line in qi_phil_string.splitlines():
      if line.strip().startswith('.'): continue
      outl += '%s\n' % line
    outl+='}\n'
    qi_phil_string=outl

    pf = 'qmr_validation_%s.phil' % (self.sel_str.replace(' ','_'))
    f=open(pf, 'w')
    f.write(qi_phil_string)
    del f

    from mmtbx.programs import quantum_interface
    from iotbx.cli_parser import run_program

    args = [self.params.model_fn_reduce2, pf, 'run_qmr=True']
    results=run_program(program_class=quantum_interface.Program,
                        args=args,
                        logger=null_out())
    print('results',results)

    r = results[0][1]
    rmsd = r.rmsds[0][0]
    print('ligand rmsd of %s after QM minimization' % rmsd)
    print(r.rmsds)

    self._qmr = group_args(
      rmsd = rmsd
      )

    return self._qmr

  # ----------------------------------------------------------------------------

  def get_polder_ccs(self):
    if self._polder_ccs is not None:
      return self._polder_ccs

    from mmtbx.maps.polder import master_params_str as polder_params_str
    _params = iotbx.phil.parse(
      input_string=polder_params_str, process_includes=True).extract()

    polder_object = mmtbx.maps.polder.compute_polder_map(
      f_obs            = self.fmodel.f_obs(),
      r_free_flags     = self.fmodel.r_free_flags(),
      model            = self.model,
      params           = _params.polder,
      selection_string = self.sel_str )

    polder_object.validate()
    polder_object.run()
    r = polder_object.get_results()
    vr = r.validation_results
    print('Map 1: calculated Fobs with ligand')
    print('Map 2: calculated Fobs without ligand')
    print('Map 3: real Fobs data')
    print('CC(1,2): %6.4f' % vr.cc12)
    print('CC(1,3): %6.4f' % vr.cc13)
    print('CC(2,3): %6.4f' % vr.cc23)

    self._polder_ccs = group_args(
      cc12 = vr.cc12,
      cc13 = vr.cc13,
      cc23 = vr.cc23
      )

    return self._polder_ccs

  # ----------------------------------------------------------------------------

  def get_ccs(self):
    if self.fmodel is None and self.map_manager is None:
      return

    if self._ccs is not None:
      return self._ccs

    if self.map_manager is not None:
      ccs = self.get_ccs_map()
    else:
      ccs = self.get_ccs_miller()

    if ccs is None:
      return None

    self._ccs = ccs

    return self._ccs

  # ----------------------------------------------------------------------------

  def _map_data_in_sigma(self):
    '''
    The experimental map put on a mean-0, sd-1 scale.

    The correlation itself is scale invariant, so this does not change any CC.
    The per-fragment mean observed density needs it: a cryo-EM map has an
    arbitrary scale, so the means are only comparable between runs once the map
    is on a common scale.
    '''
    md = self.map_manager.map_data()
    sd = md.sample_standard_deviation()
    if sd == 0:
      return md
    return (md - flex.mean(md)) / sd

  # ----------------------------------------------------------------------------

  def get_ccs_map(self):
    '''
    Real-space correlations against a cryo-EM map: experimental map vs an
    Fcalc map of the whole model, over grid points within CC_MASK_RADIUS_MAP of
    the selected heavy atoms.
    '''
    if self.d_min is None:
      raise Sorry('A resolution is needed to compute map correlations. '
                  'Set validate_ligands.resolution=<d_min>.')

    cc_calculator = mmtbx.maps.correlation.\
      from_map_and_xray_structure_or_fmodel(
        xray_structure = self._xrs,
        map_data       = self._map_data_in_sigma(),
        d_min          = self.d_min)
    m1 = cc_calculator.map_data    # experimental, sigma-normalized
    m2 = cc_calculator.map_model   # Fcalc, sigma-scaled
    maptbx.assert_same_gridding(m1, m2)

    cs = self.model.crystal_symmetry()
    sc = self.model.get_sites_cart()

    def _cc(isel, return_means=False):
      return self.compute_cc(m1, m2, cs, sc.select(isel),
                             return_means = return_means,
                             radius       = CC_MASK_RADIUS_MAP)

    cc_total = _cc(self.ligand_isel_noH)

    # ----- RSCC per ligand fragment -----
    frag_ccs = {}
    frag_obs = {}
    frag_mod = {}
    for isel in self.ligand_rigid_components_isels:
      isel_noH = isel.intersection(self.ligand_isel_noH)
      cc, obs_mean, mod_mean = _cc(isel_noH, return_means=True)
      frag_ccs[isel] = cc
      frag_obs[isel] = obs_mean
      frag_mod[isel] = mod_mean

    # ----- RSCC for sites -----
    # The environment's fit: a local reference for how good the map is there.
    cc_total_sites = None
    if self.isel_within_noH.size() != 0:
      cc_total_sites = _cc(self.isel_within_noH)

    # ----- save -----
    # ToDo: the balance check (B) needs testing on cryo-EM maps
    fcp = self.params.frag_consistency
    consistency = fragment_consistency(
      cc_overall    = cc_total,
      frag_ccs      = list(frag_ccs.values()),
      frag_obs      = list(frag_obs.values()),
      frag_mod      = list(frag_mod.values()),
      delta_weak    = fcp.delta_weak,
      obs_floor     = fcp.obs_floor,
      balance_ratio = fcp.balance_ratio,
      check_balance = False)

    return group_args(
          rscc = cc_total,
          rscc_sites = cc_total_sites,
          frag_ccs = frag_ccs,
          frag_obs = frag_obs,
          frag_mod = frag_mod,
          fragment_flag = consistency.flag,
          fragment_reason = consistency.reason,
       )

  # ----------------------------------------------------------------------------

  def get_ccs_miller(self):

    cs = self.fmodel.f_obs().crystal_symmetry()
    crystal_gridding = maptbx.crystal_gridding(
      unit_cell        = cs.unit_cell(),
      space_group_info = cs.space_group_info(),
      symmetry_flags   = maptbx.use_space_group_symmetry,
      step             = 0.6)
    #d_min = self.fmodel.f_obs().d_min()
    #crystal_gridding = maptbx.crystal_gridding(
    #  unit_cell = cs.unit_cell(),
    #  d_min=d_min,
    #  resolution_factor=0.25,
    #  space_group_info=cs.space_group_info())
    # 0.6 comes from bulk solvent mask https://journals.iucr.org/a/issues/2024/02/00/pl5035/index.html

    # ----- Dfmodel map including ligand -----
    #fmodel.update_xray_structure(
    #  xray_structure = self.model.get_xray_structure(),
    #  update_f_calc=True
    #)
    fmodel2 = self.fmodel.deep_copy()
    m2 = self.compute_maps(
      fmodel           = fmodel2,
      crystal_gridding = crystal_gridding,
      map_type         = "DFmodel")

     # ----- 2mFo-DFc map without ligand -----
    fmodel = self.fmodel.deep_copy()
    bool_sel = self.model.selection(string=self.sel_str)
    fmodel.update_xray_structure(
      xray_structure = fmodel.xray_structure.select(~bool_sel),
      update_f_calc=True
    )
    #fmodel.show_short(show_k_mask=True, log=None, prefix="")
    m1 = self.compute_maps(
      fmodel           = fmodel,
      crystal_gridding = crystal_gridding,
      map_type         = "2mFo-DFc")

    sc = self.model.get_sites_cart()
    sites_cart = sc.select(self.ligand_isel_noH)

    cc_total = self.compute_cc(m1, m2, cs, sites_cart)

    # ----- RSCC per ligand fragment -----
    # Restrict fragment grid points to heavy atoms so the selection is
    # consistent with the whole-ligand/sites CCs (which use *_noH); the rigid
    # components themselves keep their H (used for the figure and Coot).
    frag_ccs = {}
    frag_obs = {}
    frag_mod = {}
    for isel in self.ligand_rigid_components_isels:
      isel_noH = isel.intersection(self.ligand_isel_noH)
      sites_cart = sc.select(isel_noH)
      cc, obs_mean, mod_mean = self.compute_cc(m1, m2, cs, sites_cart,
                                               return_means=True)
      frag_ccs[isel] = cc
      frag_obs[isel] = obs_mean
      frag_mod[isel] = mod_mean

    # ----- RSCC for sites -----

    # 2mFo-DFc map without atoms in sites
    fmodel_sites = self.fmodel.deep_copy()
    sites_sel_str_with_H = '(residues_within (%s, %s)) and (protein or dna or rna) \
    and not (%s)' % (self.within_radius, self.sel_str, self.sel_str)
    bool_sel_sites = self.model.selection(string=sites_sel_str_with_H)

    if (bool_sel_sites).count(True) != 0:
      fmodel_sites.update_xray_structure(
        xray_structure = fmodel_sites.xray_structure.select(~bool_sel_sites),
        update_f_calc=True
      )
      #fmodel.show_short(show_k_mask=True, log=None, prefix="")
      m1_sites = self.compute_maps(
        fmodel           = fmodel_sites,
        crystal_gridding = crystal_gridding,
        map_type         = "2mFo-DFc")

      sites_cart_sites = sc.select(self.isel_within_noH)
      cc_total_sites = self.compute_cc(m1_sites, m2, cs, sites_cart_sites)
    else:
      cc_total_sites = None


    # ----- save -----
    fcp = self.params.frag_consistency
    consistency = fragment_consistency(
      cc_overall    = cc_total,
      frag_ccs      = list(frag_ccs.values()),
      frag_obs      = list(frag_obs.values()),
      frag_mod      = list(frag_mod.values()),
      delta_weak    = fcp.delta_weak,
      obs_floor     = fcp.obs_floor,
      balance_ratio = fcp.balance_ratio,
      check_balance = fcp.check_balance)
    ccs = group_args(
          rscc = cc_total,
          rscc_sites = cc_total_sites,
          frag_ccs = frag_ccs,
          frag_obs = frag_obs,
          frag_mod = frag_mod,
          fragment_flag = consistency.flag,
          fragment_reason = consistency.reason,
       )

    return ccs

  # ----------------------------------------------------------------------------

  def compute_cc(self, m1, m2, cs, sites_cart, return_means=False,
                 radius=CC_MASK_RADIUS_XRAY):
    # Fixed site radii; resolution/B-factor dependence is ignored on purpose,
    # see the CC_MASK_RADIUS_* comments.
    sel = maptbx.grid_indices_around_sites(
      unit_cell  = cs.unit_cell(),
      fft_n_real = m1.focus(),
      fft_m_real = m1.all(),
      sites_cart = sites_cart,
      site_radii = flex.double(sites_cart.size(), radius))
    x = m1.select(sel).as_1d()
    y = m2.select(sel).as_1d()
    cc = flex.linear_correlation(x=x, y=y).coefficient()
    if return_means:
      return cc, flex.mean(x), flex.mean(y)
    return cc

  # ----------------------------------------------------------------------------

  def compute_maps(self, fmodel, crystal_gridding, map_type):
    map_coefficients = map_tools.electron_density_map(
      fmodel = fmodel).map_coefficients(
        map_type         = map_type,
        isotropize       = True,
        fill_missing     = False)
    fft_map = miller.fft_map(
      crystal_gridding     = crystal_gridding,
      fourier_coefficients = map_coefficients)
    fft_map.apply_sigma_scaling()
    return fft_map.real_map_unpadded()

  # ----------------------------------------------------------------------------

  def get_map_values(self):
    if self.fmodel is None:
      return
    if self._map_values is not None:
      return self._map_values

    # could make crystal gridding class attribute?
    cs = self.fmodel.f_obs().crystal_symmetry()
    crystal_gridding = maptbx.crystal_gridding(
      unit_cell        = cs.unit_cell(),
      space_group_info = cs.space_group_info(),
      symmetry_flags   = maptbx.use_space_group_symmetry,
      step             = 0.6)
    # mFo-DFc map with ligand present: unmodelled peaks or errors
    m_fofc = self.compute_maps(
      fmodel           = self.fmodel,
      crystal_gridding = crystal_gridding,
      map_type         = "mFo-DFc")

    # 1. compute mFo-DFc map values at atom centers
    unit_cell = self.model.crystal_symmetry().unit_cell()
    fofc_map_values = flex.double()
    for site_cart, _a in zip(self._atoms_ligand_noH.extract_xyz(),
                             self._atoms_ligand_noH):
      site_frac = unit_cell.fractionalize(site_cart)
      map_val = m_fofc.eight_point_interpolation(site_frac)
      #print(_a.id_str(), map_val)
      fofc_map_values.append(map_val)

    percent_bad = percent_bad_at_atom_centers(fofc_map_values)

    # 2. count grid points in blobs
    sites_cart = self._atoms_ligand_noH.extract_xyz()
    sel = maptbx.grid_indices_around_sites(
      unit_cell  = cs.unit_cell(),
      fft_n_real = m_fofc.focus(),
      fft_m_real = m_fofc.all(),
      sites_cart = sites_cart,
      site_radii = flex.double(sites_cart.size(), 2.0))
    _m = m_fofc.deep_copy()
    _m = _m.as_1d()
    _m.set_selected(sel, 999999)
    _m.reshape(m_fofc.accessor())
    _m1 = m_fofc.set_selected(_m!=999999, 0)

#    mrcfile.write_ccp4_map(
#      file_name   = "%s.ccp4" % self.fn_string,
#      unit_cell   = cs.unit_cell(),
#      space_group = cs.space_group(),
#      map_data    = _m1,
#      labels      = flex.std_string([""]))

    co_pos = maptbx.connectivity(map_data=_m1, threshold=FOFC_SIGMA_CUTOFF)
    co_neg = maptbx.connectivity(map_data=-1*_m1, threshold=FOFC_SIGMA_CUTOFF)
    map_result_pos = co_pos.result()
    peaks_pos = list(co_pos.regions())[1:]
    peaks_neg = list(co_neg.regions())[1:]
    n_peaks_pos = len(peaks_pos)
    n_peaks_neg = len(peaks_neg)
    # Positive and negative blobs are reported separately as well as pooled.
    percent_bad_blobs = 0
    percent_blobs_pos = 0
    percent_blobs_neg = 0
    if sel.size() != 0:
      percent_blobs_pos = 100*sum(peaks_pos)/sel.size()
      percent_blobs_neg = 100*sum(peaks_neg)/sel.size()
      percent_bad_blobs = percent_blobs_pos + percent_blobs_neg

    #print('percent bad blobs', round(percent_bad_blobs, 3)*100.0)
    #print('number of bad peaks pos, neg', n_peaks_pos, n_peaks_neg)
    #print('regions pos', list(co_pos.regions()))
    #print('regions neg', list(co_neg.regions()))
    #print('size first pos region', (map_result_pos==1).count(True))

    self._map_values = group_args(
      fofc_map_values = fofc_map_values,
      percent_bad_at_atom_centers     = percent_bad,
      n_bad_blobs = n_peaks_pos+ n_peaks_neg,
      percent_bad_blobs = percent_bad_blobs,
      n_blobs_pos = n_peaks_pos,
      n_blobs_neg = n_peaks_neg,
      percent_blobs_pos = percent_blobs_pos,
      percent_blobs_neg = percent_blobs_neg
      )

    return self._map_values

  # ----------------------------------------------------------------------------

  def get_overlaps(self):
    '''
    Obtain overlaps involving ligands
    '''
    # A model with H atoms is necessary to process overlaps
    if not self.model.has_hd():
      return None
    if self._overlaps is not None:
      return self._overlaps

    # with a map the crystal symmetry is the map's box, not a lattice: contacts
    # across it are not counted
    self._overlaps = ligand_interactions.ligand_overlaps(
      model = self.model, sel_str = self.sel_str, within_radius = 3.0,
      symmetry = self.map_manager is None)
    return self._overlaps

  # ----------------------------------------------------------------------------

  def get_interactions(self):
    '''
    The ligand interaction profile (validate_ligands.interactions), a plain dict
    (interaction_profile); None with the switch off.
    '''
    if not self.params.interactions:
      return None
    if getattr(self, '_interactions', None) is not None:
      return self._interactions
    self._interactions = interaction_profile(self.model, self.ligand_isel,
      self.sel_str, self.params.ligand_interactions,
      limit_iterations=self.params.limit_bond_order_search)
    return self._interactions

  # ----------------------------------------------------------------------------

  def _make_annotated_fragment_png(self, frag_ccs_plain):
    '''
    Draw the fragment diagram with CC values annotated on each fragment.
    frag_ccs_plain: dict {int -> float} as built in as_picklable_snapshot(),
                    or None when no CCs are available.
    Returns PNG bytes, or None if drawing is not possible.
    '''
    import os
    import tempfile
    frag_mol   = getattr(self, '_draw_mol',  None) or getattr(self, '_frag_mol', None)
    rdkit_frags = getattr(self, '_rdkit_frags', None)
    missing_idxs = getattr(self, '_draw_missing_idxs', None)
    if frag_mol is None or rdkit_frags is None:
      return None
    # No bonds (e.g. a ligand with no restraints/monomer entry) means every
    # atom is its own fragment -- the figure is a meaningless grid of
    # disconnected atoms, so don't draw one.
    if frag_mol.GetNumBonds() == 0:
      return None
    frag_cc_list = None
    if frag_ccs_plain:
      frag_cc_list = [frag_ccs_plain[i] for i in sorted(frag_ccs_plain)]
    tf = tempfile.NamedTemporaryFile(suffix='.png', delete=False)
    tf.close()
    try:
      rdkit_utils.draw_colored_fragments(
        frag_mol, rdkit_frags, filename=tf.name, frag_ccs=frag_cc_list,
        missing_atom_idxs=missing_idxs,
        note=getattr(self, 'fragments_approximate', None))
      with open(tf.name, 'rb') as fh:
        data = fh.read()
    except Exception:
      import traceback
      print('Warning: fragment PNG generation failed:')
      traceback.print_exc()
      data = b''
    finally:
      if self.params.save_fragment_png:
        os.rename(tf.name, self.fn_string + '.png')
      else:
        try:
          os.unlink(tf.name)
        except OSError:
          pass
    return data if data else None

  def as_picklable_snapshot(self):
    '''
    Return a group_args containing only plain Python types (no C++ objects),
    suitable for pickling by the GUI result-transfer mechanism.
    The snapshot pre-computes all metrics the GUI needs.
    '''
    def _f(v):
      return float(v) if v is not None else None
    def _i(v):
      return int(v) if v is not None else None

    ccs  = self.get_ccs()
    ov   = self.get_overlaps()
    adps = self.get_adps()
    occs = self.get_occupancies()
    rmsds = self.get_rmsds()
    mapv  = self.get_map_values()
    ma    = self.get_missing_atoms()
    ac = self.get_alt_conf()

    # centroid: mean of ligand atom coordinates as plain Python floats
    xyz = self._atoms_ligand.extract_xyz().mean()
    centroid = (float(xyz[0]), float(xyz[1]), float(xyz[2]))

    # frag_ccs dict: keys are flex.size_t (C++ objects) — replace with plain
    # integers so the dict is picklable.  The GUI only uses .values(), so the
    # key type does not matter for display.
    frag_ccs_plain = None
    if ccs is not None and getattr(ccs, 'frag_ccs', None):
      frag_ccs_plain = {i: float(v) for i, v in enumerate(ccs.frag_ccs.values())}

    # Generate the annotated fragment PNG now that CC values are known.
    # draw_colored_fragments overlays each CC on its fragment centroid.
    fragment_png_bytes = self._make_annotated_fragment_png(frag_ccs_plain)

    extra = {}
    if self.params.interactions:
      r = self.get_interactions()
      extra['interactions'] = None if r is None else dict(status=r['status'],
        reason=r['reason'], counts=r.get('counts'), entries=r.get('entries'),
        validate_ligands_counts=r.get('validate_ligands_counts'))

    return group_args(
      id_str   = self.id_str,
      altloc   = self.altloc,
      centroid = centroid,
      ccs = group_args(
        rscc       = _f(ccs.rscc)       if ccs is not None else None,
        rscc_sites = _f(ccs.rscc_sites) if ccs is not None else None,
        frag_ccs   = frag_ccs_plain,
        frag_obs   = ([float(v) for v in ccs.frag_obs.values()]
                      if ccs is not None and getattr(ccs, 'frag_obs', None) else None),
        frag_mod   = ([float(v) for v in ccs.frag_mod.values()]
                      if ccs is not None and getattr(ccs, 'frag_mod', None) else None),
        fragment_flag   = getattr(ccs, 'fragment_flag', None) if ccs is not None else None,
        fragment_reason = getattr(ccs, 'fragment_reason', None) if ccs is not None else None,
      ) if ccs is not None else None,
      overlaps = group_args(
        n_clashes = _i(ov.n_clashes) if ov is not None else None,
        n_hbonds  = _i(ov.n_hbonds)  if ov is not None else None,
      ) if ov is not None else None,
      adps = group_args(
        b_min         = _f(adps.b_min)         if adps is not None else None,
        b_max         = _f(adps.b_max)         if adps is not None else None,
        b_mean        = _f(adps.b_mean)        if adps is not None else None,
        b_min_within  = _f(adps.b_min_within)  if adps is not None else None,
        b_max_within  = _f(adps.b_max_within)  if adps is not None else None,
        b_mean_within = _f(adps.b_mean_within) if adps is not None else None,
        b_ratio       = _f(adps.b_ratio)       if adps is not None else None,
      ) if adps is not None else None,
      occupancies = group_args(
        occ_min  = _f(occs.occ_min)  if occs is not None else None,
        occ_max  = _f(occs.occ_max)  if occs is not None else None,
        occ_mean = _f(occs.occ_mean) if occs is not None else None,
      ) if occs is not None else None,
      rmsds = group_args(
        bond_rmsz           = _f(rmsds.bond_rmsz)           if rmsds is not None else None,
        bond_n              = _i(rmsds.bond_n)               if rmsds is not None else None,
        bond_n_outliers     = _i(rmsds.bond_n_outliers)      if rmsds is not None else None,
        angle_rmsz          = _f(rmsds.angle_rmsz)          if rmsds is not None else None,
        angle_n             = _i(rmsds.angle_n)              if rmsds is not None else None,
        angle_n_outliers    = _i(rmsds.angle_n_outliers)     if rmsds is not None else None,
        dihedral_rmsz       = _f(rmsds.dihedral_rmsz)       if rmsds is not None else None,
        dihedral_n          = _i(rmsds.dihedral_n)           if rmsds is not None else None,
        dihedral_n_outliers = _i(rmsds.dihedral_n_outliers)  if rmsds is not None else None,
        chirality_rmsd      = _f(rmsds.chirality_rmsd)       if rmsds is not None else None,
        chirality_n         = _i(rmsds.chirality_n)          if rmsds is not None else None,
        chirality_n_outliers = _i(rmsds.chirality_n_outliers) if rmsds is not None else None,
      ) if rmsds is not None else None,
      map_values = group_args(
        percent_bad_at_atom_centers = _f(mapv.percent_bad_at_atom_centers) if mapv is not None else None,
        n_bad_blobs                 = _i(mapv.n_bad_blobs)                 if mapv is not None else None,
        percent_bad_blobs           = _f(mapv.percent_bad_blobs)           if mapv is not None else None,
        n_blobs_pos                 = _i(mapv.n_blobs_pos)                 if mapv is not None else None,
        n_blobs_neg                 = _i(mapv.n_blobs_neg)                 if mapv is not None else None,
        percent_blobs_pos           = _f(mapv.percent_blobs_pos)           if mapv is not None else None,
        percent_blobs_neg           = _f(mapv.percent_blobs_neg)           if mapv is not None else None,
      ) if mapv is not None else None,
      fragment_png_bytes = fragment_png_bytes,
      fragments_approximate = getattr(self, 'fragments_approximate', None),
      missing_atoms = group_args(
        missing_heavy   = list(ma.missing_heavy),
        n_missing_heavy = _i(ma.n_missing_heavy),
        has_restraints  = bool(ma.has_restraints),
      ) if ma is not None else None,
      alt_conf = group_args(
        state    = ac.state,
        flag     = ac.flag,
        altloc   = ac.altloc,
        altlocs  = list(ac.altlocs),
        resnames = list(ac.resnames),
        hetero   = bool(ac.hetero),
        partner  = (group_args(
                      chain     = ac.partner.chain,
                      resseq    = _i(ac.partner.resseq),
                      icode     = ac.partner.icode,
                      altloc    = ac.partner.altloc,
                      resname   = ac.partner.resname,
                      is_ligand = bool(ac.partner.is_ligand))
                    if ac.partner is not None else None),
        occupancy = (group_args(
                      self_occ    = _f(ac.occupancy.self_occ),
                      partner_occ = _f(ac.occupancy.partner_occ),
                      occ_sum     = _f(ac.occupancy.occ_sum),
                      sum_ok      = bool(ac.occupancy.sum_ok))
                     if ac.occupancy is not None else None),
        symmetry = (group_args(
                      self_overlap        = bool(ac.symmetry.self_overlap),
                      on_special_position = bool(ac.symmetry.on_special_position),
                      sym_ops             = list(ac.symmetry.sym_ops),
                      special_ops         = list(ac.symmetry.special_ops),
                      min_dist            = _f(ac.symmetry.min_dist))
                    if ac.symmetry is not None else None),
        reason   = ac.reason,
      ) if ac is not None else None,
      **extra
    )
