"""
Headless structural validation for the AI agent (v113).

Runs the same validation the Refine GUI uses, but without
any GUI imports. Returns a plain Python dict of structured
results that the thinking agent can reason about.

Entry point: run_validation(model_path, ...) -> dict or None.

Design principle: this function NEVER raises. If validation
fails for any reason, it returns None and the agent falls
back to its existing log-only analysis. This ensures that
wiring it in cannot break the agent.

2-space indentation, 80-char line width.
"""

from __future__ import absolute_import, division, print_function

import os
import traceback
import logging

logger = logging.getLogger(__name__)


def run_validation(model_path, data_path=None,
                   map_coeffs_path=None,
                   sequence_path=None,
                   experiment_type="xray"):
  """Run headless validation on a model.

  Args:
    model_path: str, path to PDB/mmCIF model file.
    data_path: str or None, path to MTZ with Fobs/R-free.
    map_coeffs_path: str or None, path to MTZ with map
      coefficients (for difference density peak search).
    sequence_path: str or None, path to sequence file.
    experiment_type: "xray" or "cryoem".

  Returns:
    dict with structured validation results, or None if
    validation fails. Never raises — logs errors and
    returns None so the agent continues with log-only
    analysis (the current fallback behavior).
  """
  if not model_path or not os.path.isfile(model_path):
    logger.warning(
      "Validation skipped: model not found: %s",
      model_path,
    )
    return None
  # Pre-check: a model file with no ATOM/HETATM records (e.g. a stub or a
  # failed/empty refine output) is not a usable model.  Skip validation
  # cleanly rather than letting DataManager.process_model_file raise
  # "not a recognized model file" and surface an alarming traceback for what
  # is an expected, benign condition.  The agent falls back to log-only
  # analysis exactly as it does for any other None return.
  if not _model_file_has_atom_records(model_path):
    logger.info(
      "Validation skipped: %s has no ATOM/HETATM records "
      "(no usable model) — continuing with log-only analysis.",
      model_path,
    )
    return None
  try:
    return _run_validation_inner(
      model_path=model_path,
      data_path=data_path,
      map_coeffs_path=map_coeffs_path,
      sequence_path=sequence_path,
      experiment_type=experiment_type,
    )
  except Exception as e:
    # An unrecognized / unparseable model file is an expected, benign
    # condition (the agent continues with log-only analysis).  Log it
    # cleanly without a traceback; reserve the full traceback for genuine,
    # unexpected validation failures so real problems stay visible.
    msg = str(e)
    if ("not a recognized model file" in msg
        or "no ATOM" in msg
        or "no atoms" in msg.lower()):
      logger.info(
        "Validation skipped: %s — continuing with log-only analysis.",
        msg,
      )
    else:
      logger.warning(
        "Validation failed, continuing with log-only "
        "analysis:\n%s", traceback.format_exc()
      )
    return None


def _model_file_has_atom_records(model_path):
  """Return True if the file contains at least one ATOM/HETATM record.

  Cheap, format-tolerant pre-check used to skip validation of empty or
  stub model files before invoking the DataManager (which raises on them).
  Reads the file as text and scans for record markers; handles both PDB
  (lines starting with ATOM/HETATM) and mmCIF (atom_site loop rows), and
  transparently handles gzip-compressed models (.pdb.gz / .cif.gz, detected
  by magic bytes).  On any read error, returns True so the normal validation
  path (and its existing error handling) still runs — this pre-check only
  ever SKIPS on a confident "no atoms" determination, never on uncertainty.
  """
  try:
    opener = open
    open_kwargs = {"errors": "replace"}
    # Detect gzip by magic bytes (0x1f 0x8b) rather than trusting the
    # extension.  A gzipped model read as plain text would show no ATOM
    # records and be wrongly skipped, so route it through gzip.open.
    try:
      with open(model_path, "rb") as probe:
        if probe.read(2) == b"\x1f\x8b":
          import gzip
          opener = gzip.open
          open_kwargs = {"mode": "rt", "errors": "replace"}
    except Exception:
      # Can't even probe — fall through to the text path; its own except
      # below will return True (don't skip) if it also fails.
      pass

    with opener(model_path, **open_kwargs) as fh:
      saw_atom_site_loop = False
      for line in fh:
        s = line.lstrip()
        if s.startswith("ATOM") or s.startswith("HETATM"):
          return True
        # mmCIF: the _atom_site loop carries coordinate rows.  Presence of
        # the category is a strong signal the model has atoms; treat as
        # "has atoms" to avoid false-skip on valid mmCIF models.
        if s.startswith("_atom_site."):
          saw_atom_site_loop = True
      return saw_atom_site_loop
  except Exception:
    # Can't read it confidently — don't skip; let the normal path decide.
    return True


def _run_validation_inner(model_path, data_path,
                          map_coeffs_path,
                          sequence_path,
                          experiment_type):
  """Inner validation. May raise."""
  from iotbx.data_manager import DataManager
  dm = DataManager()
  dm.process_model_file(model_path)
  model = dm.get_model()

  result = {}

  # Model contents inventory (chains, ligands, waters)
  result["model_contents"] = _inspect_model(model)

  # Geometry (Ramachandran, rotamers, clashscore)
  result["geometry"] = _validate_geometry(model)

  # Per-chain completeness (Step 1.3)
  result["chain_completeness"] = (
    _chain_completeness(model, sequence_path)
  )

  # Data-dependent validation (ligand RSCC, etc.)
  if data_path and experiment_type == "xray":
    result["data_model"] = _validate_data_model(
      model, data_path, map_coeffs_path
    )

  # Difference density peaks
  if map_coeffs_path:
    result["diff_peaks"] = _find_diff_peaks(
      model, map_coeffs_path
    )

  return result


# --- Stubs for subsequent steps (A2-A5) ---

def _inspect_model(model):
  """The model contents inventory of
  _contents_and_ligand_conformers."""
  return _contents_and_ligand_conformers(model.get_hierarchy())[0]


def _contents_and_ligand_conformers(hierarchy):
  """Extract model contents inventory.

  Walks the PDB hierarchy to identify chains, standard
  residues, ligands (a conformer of >3 atoms, one at
  least as HETATM; conformers as conformer.residues()
  of the hierarchy has them), waters,
  and common ions (an atom group of at most two atoms
  with an ion's name, unless that name is a ligand's in
  its residue group). Uses the atom.hetero flag as the
  primary discriminator for ligand detection.

  For a hierarchy with several models, the residues and
  waters counted and the ions are those of the first
  model; the chains and the ligands are those of all
  models (the RSCC list is made over all models).

  A residue group is counted at most once as a residue
  and once as a water, and gives one ion entry for each
  ion name in it, however many alternate conformers it
  has.

  Returns (contents, ligand_conformers).  contents is a
  dict:
    chains: list of chain IDs
    residue_count: int (protein + nucleic acid)
    ligands: list of {name, chain, resid, n_atoms}
      (one entry per name, chain and resid; n_atoms:
      those of the largest such conformer among all that
      share the entry, in any model)
    waters: int
    ions: list of {name, chain, resid}
    has_hetatm: bool
  ligand_conformers is the set of such conformers (each
  as the frozenset of the memory_id() of its atoms).
  """
  chains = []
  ligands = []
  ligand_conformers = set()
  ions = []
  water_count = 0
  residue_count = 0

  _WATER = frozenset(["HOH", "WAT", "DOD"])
  _IONS = frozenset([
    "ZN", "MG", "CA", "FE", "MN", "CU", "NI",
    "CO", "NA", "K", "CL", "CD", "HG", "PT",
    "AU", "AG", "PB", "SR", "BA", "RB", "CS",
  ])
  _STD_AA = frozenset([
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN",
    "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
    "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "MSE", "UNK", "SEC", "PYL",
  ])
  _STD_NA = frozenset([
    "DA", "DT", "DG", "DC", "DU",
    "A", "T", "G", "C", "U",
  ])

  # The entry of each ligand by (name, chain, resid):
  # alternate conformers, models and segments of a chain
  # share one
  seen_ligands = {}

  # (chain, whether it is of the first model)
  chains_of_models = [
    (chain_obj, i_model == 0)
    for i_model, model_obj in enumerate(hierarchy.models())
    for chain_obj in model_obj.chains()]
  for chain_obj, in_first_model in chains_of_models:
    cid = chain_obj.id.strip()
    if cid and cid not in chains:
      chains.append(cid)
    for rg in chain_obj.residue_groups():
      # The conformers of each residue name, and those of
      # them that can make it a ligand
      n_conformer = {}
      n_ligand = {}
      for conformer in rg.conformers():
        for residue in conformer.residues():
          resname = residue.resname.strip()
          atoms = residue.atoms()
          n_conformer[resname] = max(
            n_conformer.get(resname, 0), len(atoms))
          if len(atoms) > 3 and any(a.hetero for a in atoms):
            n_ligand.setdefault(resname, {})[frozenset(
              a.memory_id() for a in atoms)] = len(atoms)
      # What this residue group is: its atom groups (one
      # for each alternate conformer and residue name) say
      # so, and it counts once for each kind
      resid = rg.resseq_as_int()
      is_water = False
      is_residue = False
      ion_names = []
      for ag in rg.atom_groups():
        resname = ag.resname.strip()
        atoms = ag.atoms()
        n_atoms = len(atoms)

        if resname in _WATER:
          is_water = True
        elif (resname in _IONS and n_atoms <= 2
              and resname not in n_ligand):
          if resname not in ion_names:
            ion_names.append(resname)
        elif resname in _STD_AA or resname in _STD_NA:
          is_residue = True
        elif n_conformer[resname] > 3:
          # Non-standard, multi-atom -> ligand candidate
          ligand_conformers.update(n_ligand.get(resname, ()))
          key = (resname, cid, resid)
          if resname in n_ligand:
            n_largest = max(n_ligand[resname].values())
            if key not in seen_ligands:
              seen_ligands[key] = {
                "name": resname,
                "chain": cid,
                "resid": resid,
                "n_atoms": n_largest,
              }
              ligands.append(seen_ligands[key])
            elif n_largest > seen_ligands[key]["n_atoms"]:
              seen_ligands[key]["n_atoms"] = n_largest
        else:
          # Small non-standard (<=3 atoms in a conformer,
          # not ion)
          # e.g. ACE, NH2 caps, buffer artifacts
          # Count as residue if not HETATM
          if not any(a.hetero for a in atoms):
            is_residue = True
      if in_first_model:
        if is_water:
          water_count += 1
        if is_residue:
          residue_count += 1
        for resname in ion_names:
          ions.append({
            "name": resname,
            "chain": cid,
            "resid": resid,
          })

  return {
    "chains": chains,
    "residue_count": residue_count,
    "ligands": ligands,
    "waters": water_count,
    "ions": ions,
    "has_hetatm": len(ligands) > 0 or len(ions) > 0,
  }, ligand_conformers


def _validate_geometry(model):
  """Run geometry validation (Ramachandran, rotamers, clashscore).

  Calls the same mmtbx validation that MolProbity uses.
  The Refine GUI displays these metrics (Output.py line
  549-551), confirming they're available headlessly.

  Bonds/angles RMSD require a restraints manager, which
  may not be available for all model types. Falls back
  to None if unavailable (log_analysis already extracts
  them from the refinement log).

  Returns dict:
    rama_favored: float (fraction, 0.0-1.0)
    rama_outliers: float (fraction)
    rama_outlier_list: list of "chain/resname resid"
    rotamer_outliers: float (fraction)
    rotamer_outlier_list: list of "chain/resname resid"
    clashscore: float
    bonds_rmsd: float or None
    angles_rmsd: float or None
  """
  from mmtbx.validation import ramalyze
  from mmtbx.validation import rotalyze
  from mmtbx.validation import clashscore as cs_mod

  hierarchy = model.get_hierarchy()

  # --- Ramachandran ---
  rama = ramalyze.ramalyze(pdb_hierarchy=hierarchy)
  rama_outlier_list = []
  for r in rama.results:
    if r.is_outlier():
      rama_outlier_list.append(
        "%s/%s%s" % (
          r.chain_id.strip(),
          r.resname.strip(),
          r.resseq.strip(),
        )
      )

  # --- Rotamers ---
  rota = rotalyze.rotalyze(pdb_hierarchy=hierarchy)
  rota_outlier_list = []
  for r in rota.results:
    if r.is_outlier():
      rota_outlier_list.append(
        "%s/%s%s" % (
          r.chain_id.strip(),
          r.resname.strip(),
          r.resseq.strip(),
        )
      )

  # Get counts with version-safe attribute access
  n_rota = getattr(rota, 'n_total', None)
  if n_rota is None:
    n_rota = len(rota.results)
  n_rota_out = getattr(rota, 'n_outliers', None)
  if n_rota_out is None:
    n_rota_out = len(rota_outlier_list)

  # --- Clashscore ---
  clash = cs_mod.clashscore(pdb_hierarchy=hierarchy)
  clashscore_val = clash.get_clashscore()

  # --- Bonds and angles (optional) ---
  bonds_rmsd = None
  angles_rmsd = None
  try:
    grm = model.get_restraints_manager()
    if grm is not None:
      energies = grm.energies_sites(
        sites_cart=model.get_sites_cart(),
        compute_gradients=False,
      )
      bonds_rmsd = energies.bond_deviations()[2]
      angles_rmsd = energies.angle_deviations()[2]
  except Exception:
    # Not critical — log_analysis has these from the
    # refinement log. Silently skip.
    pass

  return {
    "rama_favored": rama.percent_favored / 100.0,
    "rama_outliers": rama.percent_outliers / 100.0,
    "rama_outlier_list": rama_outlier_list[:10],
    "rotamer_outliers": (
      n_rota_out / max(n_rota, 1)
    ),
    "rotamer_outlier_list": rota_outlier_list[:10],
    "clashscore": clashscore_val,
    "bonds_rmsd": bonds_rmsd,
    "angles_rmsd": angles_rmsd,
  }


def _chain_completeness(model, sequence_path=None):
  """Per-chain completeness assessment (Step 1.3).

  Walks the model hierarchy to report built residues,
  gaps in numbering, average B-factor, and disordered
  fraction per chain. If a sequence file is provided,
  compares against expected residue counts.

  "Disordered fraction" = fraction of residues with
  average B-factor > 2x the chain average, OR with
  missing main-chain atoms (no CA).

  One entry for each chain ID, in the order the IDs
  first appear, from the first model of the hierarchy.
  A chain written in several segments is one chain.

  Args:
    model: cctbx model object.
    sequence_path: str or None. Path to FASTA/PIR
      sequence file for expected residue counts.

  Returns:
    list of {chain_id, residues_built,
      residues_expected, completeness_fraction (None
      where it cannot be given), completeness_note (then
      the reason, else None),
      gaps: [{start, end}], avg_b_factor,
      disordered_fraction}
  """
  try:
    return _chain_completeness_inner(
      model, sequence_path
    )
  except Exception:
    logger.debug(
      "_chain_completeness failed",
      exc_info=True,
    )
    return []


# Standard residue names (protein + nucleic acid): the residues that
# the chain completeness counts
_STD_AA = frozenset([
  "ALA", "ARG", "ASN", "ASP", "CYS", "GLN",
  "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
  "MET", "PHE", "PRO", "SER", "THR", "TRP",
  "TYR", "VAL", "MSE", "UNK", "SEC", "PYL",
])
_STD_NA = frozenset([
  "DA", "DT", "DG", "DC", "DU",
  "A", "T", "G", "C", "U",
])


def _chain_completeness_inner(model, sequence_path):
  """Inner chain completeness. May raise."""
  hierarchy = model.get_hierarchy()

  # --- Read expected chain lengths from sequence ---
  expected_lengths = {}
  if sequence_path and os.path.isfile(sequence_path):
    expected_lengths = _expected_lengths_from_sequence(
      hierarchy, sequence_path
    )

  # The segments of each chain ID in the first model
  chain_ids = []
  segments = {}
  models = hierarchy.models()
  for chain_obj in (models[0].chains() if models else ()):
    cid = chain_obj.id.strip()
    if not cid:
      continue
    if cid not in segments:
      chain_ids.append(cid)
      segments[cid] = []
    segments[cid].append(chain_obj)

  results = []
  for cid in chain_ids:
    residue_numbers = []
    identities = []  # (number, insertion code) of each residue
    b_factors = []
    disordered_indices = set()  # track by index
    n_residues = 0

    residue_groups = [
      rg for chain_obj in segments[cid]
      for rg in chain_obj.residue_groups()]
    for rg in residue_groups:
      # Use first atom_group (skip altlocs)
      ags = rg.atom_groups()
      if not ags:
        continue
      ag = ags[0]
      resname = ag.resname.strip()
      if resname not in _STD_AA and \
          resname not in _STD_NA:
        continue

      res_idx = n_residues
      n_residues += 1
      resid = rg.resseq_as_int()
      residue_numbers.append(resid)
      identities.append((resid, rg.icode.strip()))

      # Per-residue average B-factor
      atoms = ag.atoms()
      if atoms.size() > 0:
        b_vals = atoms.extract_b()
        avg_b = sum(b_vals) / len(b_vals)
        b_factors.append(avg_b)

        # Check for missing main-chain atoms
        atom_names = set(
          a.name.strip() for a in atoms
        )
        has_ca = "CA" in atom_names
        if not has_ca:
          disordered_indices.add(res_idx)
      else:
        b_factors.append(0.0)

    if n_residues == 0:
      continue

    # --- Compute chain-level statistics ---
    chain_avg_b = (
      sum(b_factors) / len(b_factors)
      if b_factors else 0.0
    )

    # Also flag residues with high B-factor
    if chain_avg_b > 0:
      for idx, b in enumerate(b_factors):
        if b > 2.0 * chain_avg_b:
          disordered_indices.add(idx)
    disordered_frac = (
      len(disordered_indices) / max(n_residues, 1)
    )

    # --- Find gaps in residue numbering ---
    gaps = []
    if residue_numbers:
      residue_numbers.sort()
      for i in range(len(residue_numbers) - 1):
        curr = residue_numbers[i]
        nxt = residue_numbers[i + 1]
        if nxt - curr > 1:
          gaps.append({
            "start": curr + 1,
            "end": nxt - 1,
          })

    # --- Expected residues ---
    distinct = set(identities)
    expected = expected_lengths.get(cid)
    if expected is None and residue_numbers:
      # Estimate from numbering range: one residue for each
      # number of the range, and one more for each further
      # residue of a number (10 and 10A are two, as are 10A
      # and 10B; 10A alone is the one residue of its number).
      expected = (
        residue_numbers[-1]
        - residue_numbers[0] + 1
        + len(distinct) - len(set(residue_numbers))
      )
    # No fraction where it cannot be given: it is not cut
    # off at 1.  Residues with the same number and insertion
    # code (segments that overlap, or the same numbers
    # twice) can be one residue or two; the residues built
    # are reported as counted, with the reason.
    completeness = None
    note = None
    if len(distinct) < n_residues:
      note = (
        "residue numbers repeat (%d residues, %d distinct "
        "numbers)" % (n_residues, len(distinct)))
    elif expected is not None and n_residues > expected:
      note = (
        "more residues than expected (%d built, %d "
        "expected)" % (n_residues, expected))
    elif expected:
      completeness = n_residues / expected

    results.append({
      "chain_id": cid,
      "residues_built": n_residues,
      "residues_expected": expected,
      "completeness_fraction": (
        round(completeness, 3)
        if completeness is not None else None
      ),
      "completeness_note": note,
      "gaps": gaps[:10],  # cap for sanity
      "avg_b_factor": round(chain_avg_b, 1),
      "disordered_fraction": round(
        disordered_frac, 3
      ),
    })

  return results


def _polymer_kinds_of_uncounted_residue(residue_group):
  """For a residue that the chain completeness does not count, the
  set of: "aa" if it is an amino acid by a name of it (modified, D, or
  another name PHENIX knows) or, with a name not known, has the atoms
  N, CA and C; "na" likewise for a nucleotide (atoms P and C4').
  Empty for a water, an ion, a sugar or another ligand.  A nucleotide
  that is a ligand (GDP, AMP) is "na" all the same: it cannot be told
  from a residue of a chain."""
  from iotbx.pdb import common_residue_names_get_class
  atom_names = set()
  classes = set()
  for ag in residue_group.atom_groups():
    classes.add(common_residue_names_get_class(ag.resname.strip()))
    atom_names.update(a.name.strip() for a in ag.atoms())
  kinds = set()
  if classes.intersection(
      ("modified_amino_acid", "d_amino_acid", "common_amino_acid")):
    kinds.add("aa")
  if classes.intersection(("modified_rna_dna", "common_rna_dna")):
    kinds.add("na")
  if "other" in classes:
    if atom_names.issuperset(("N", "CA", "C")):
      kinds.add("aa")
    if atom_names.issuperset(("P", "C4'")):
      kinds.add("na")
  return kinds


def _is_water(residue_group):
  from iotbx.pdb import common_residue_names_get_class
  return not [
    ag for ag in residue_group.atom_groups()
    if common_residue_names_get_class(ag.resname.strip())
    != "common_water"]


def _letters(text):
  """The letters of a sequence, in upper case (a file of another
  layout can leave a residue number in the sequence)."""
  return "".join(c for c in text.upper() if c.isalpha())


def _fits_in_order(stretches, letters):
  """True if every one of stretches (strings) is found in letters,
  one after the other."""
  at = 0
  for stretch in stretches:
    at = letters.find(stretch, at)
    if at < 0:
      return False
    at += len(stretch)
  return True


def _expected_lengths_from_sequence(hierarchy, sequence_path,
    max_cells_per_alignment=16000000,
    max_cells_in_all=400000000,
    max_sequences=1000):
  """The expected number of residues of each chain, from a sequence
  file (FASTA, PIR or another format iotbx reads).

  Each chain of the model is matched to a sequence of the file by its
  residues, with PHENIX's own chain-to-sequence alignment
  (mmtbx.validation.sequence), not by the name of the sequence: a name
  is rarely a chain ID.  The alignment is given the residues that the
  chain completeness counts and nothing else, and only the chain IDs
  whose residues can be compared one for one.  A chain ID is left out
  (the caller then counts it from its residue numbers) when it has:
    - an unknown residue (UNK);
    - amino acids and nucleotides both;
    - a residue with alternative conformations of different residue
      names, one of them a counted name;
    - a residue that is not counted and is a residue of the chain all
      the same (the sequence has it, the count does not): any residue
      but a water that stands, in the file, between counted residues
      of its segment, and elsewhere under the chain ID an amino acid
      (in a protein) or a nucleotide (in a nucleic acid) by its name
      or its main-chain atoms.  Waters, ions, sugars and other
      ligands do not matter; a nucleotide ligand (GDP) under the
      chain ID of a nucleic acid cannot be told apart and counts as
      a residue of the chain;
    - residue numbers that go down within a segment;
    - an alignment table of more than max_cells_per_alignment cells
      with the longest sequence.
  A chain ID that is aligned is given the length of a sequence only
  when every segment of it is aligned with one and the same sequence,
  no residue differs from the sequence or is one the sequence does
  not have, the sequence has no residue among those of the segment
  where the residue numbers have no gap (a residue left out with the
  numbers running on), every counted residue is aligned, the sequence
  has no X (N for a nucleic acid), and the residues of the segment do
  not fit a sequence of another length as well (a fragment found in a
  whole construct and in a shorter one, a tag that two proteins share:
  which of them the chain is cannot be told, and the alignment takes
  one).

  The alignment fills a table of (the residues of the segment and the
  gaps in its numbering, + 1) x (the length of the sequence + 1)
  cells, each of four numbers, for every segment with every sequence;
  with more than max_cells_in_all cells for all of them nothing is
  aligned.
  (16,000,000 cells: a chain of 4000 with a sequence of 4000.)
  The alignment also compares every sequence with every other:
  nothing is aligned for a file of more than max_sequences.

  Returns dict of {chain_id: residue_count}, the count being that of
  the letters of the sequence; {} where nothing can be read (no
  sequence in the file or too many, a model file with several models,
  or any error).
  """
  result = {}
  try:
    from cctbx.array_family import flex
    from iotbx import bioinformatics
    from libtbx.utils import null_out
    from mmtbx.validation import sequence as sequence_validation
    # (the sequences, the lines not understood)
    sequences, _ = bioinformatics.any_sequence_format(
      file_name=sequence_path
    )
    sequences = [
      s for s in (sequences or [])
      if getattr(s, 'sequence', '')]
    if not sequences or len(sequences) > max_sequences:
      return result
    letters = [_letters(s.sequence) for s in sequences]
    models = hierarchy.models()
    if len(models) != 1:
      return result
    longest = max(len(s.sequence) for s in sequences)
    all_letters = sum(len(s.sequence) + 1 for s in sequences)
    counted = {}       # chain ID -> residues counted
    segments = {}      # chain ID -> segments with a counted residue
    left_out = set()
    spans = {}         # chain ID -> the spans of its segments
    kinds = {}         # chain ID -> "aa", "na" of its counted residues
    uncounted = {}     # chain ID -> the same of residues not counted
    selections = {}    # chain ID -> atoms of its counted residues
    for chain_obj in models[0].chains():
      cid = chain_obj.id.strip()
      numbers = []
      pending = False  # an uncounted residue after a counted one
      atoms = selections.setdefault(cid, [])
      for rg in chain_obj.residue_groups():
        ags = rg.atom_groups()
        if not ags:
          continue
        names = set(ag.resname.strip() for ag in ags)
        is_counted = [
          n for n in names if n in _STD_AA or n in _STD_NA]
        if len(names) > 1 and is_counted:
          left_out.add(cid)
        resname = ags[0].resname.strip()
        if resname not in _STD_AA and resname not in _STD_NA:
          uncounted.setdefault(cid, set()).update(
            _polymer_kinds_of_uncounted_residue(rg))
          if numbers and not _is_water(rg):
            pending = True
          continue
        if pending:
          # an uncounted residue between counted ones
          left_out.add(cid)
        kinds.setdefault(cid, set()).add(
          "aa" if resname in _STD_AA else "na")
        if resname == "UNK":
          left_out.add(cid)
        number = rg.resseq_as_int()
        if numbers and number < numbers[-1]:
          left_out.add(cid)
        numbers.append(number)
        atoms.extend(ags[0].atoms().extract_i_seq())
      if not numbers:
        continue
      counted[cid] = counted.get(cid, 0) + len(numbers)
      segments[cid] = segments.get(cid, 0) + 1
      # as the alignment pads: one place for each residue, and one for
      # each residue number passed over
      span = len(numbers) + sum(
        max(0, b - a - 1) for a, b in zip(numbers, numbers[1:]))
      if (span + 1) * (longest + 1) > max_cells_per_alignment:
        left_out.add(cid)
      spans.setdefault(cid, []).append(span)
    keep = [
      cid for cid in counted
      if cid not in left_out
      and len(kinds[cid]) == 1
      and not kinds[cid].intersection(uncounted.get(cid, ()))]
    cells = sum(
      (span + 1) * all_letters for cid in keep for span in spans[cid])
    if not keep or cells > max_cells_in_all:
      return result
    selection = flex.size_t(sorted(
      i for cid in keep for i in selections[cid]))
    aligned = sequence_validation.validation(
      pdb_hierarchy=hierarchy.select(selection),
      sequences=sequences,
      log=null_out(),
      nproc=1,
    )
    # chain ID -> the sequences its segments agree with (None for a
    # segment that agrees with none)
    matched = {}
    n_aligned = {}     # chain ID -> residues in the aligned segments
    n_segments = {}    # chain ID -> aligned segments
    for chain in aligned.chains:
      cid = chain.chain_id.strip()
      # (a gap that the alignment makes among the residues, written
      # -, is a residue left out with the numbers running on: with
      # such gaps allowed a chain agrees with sequences that differ)
      agrees = (
        chain.alignment is not None
        and chain.sequence_id is not None
        and not chain.mismatch
        and not chain.extra
        and not chain.unknown
        and "-" not in chain.alignment.a.strip("-"))
      text = sequences[chain.sequence_id].sequence if agrees else None
      # (X, and N in a nucleic acid: a residue of the sequence that
      # is not known agrees with anything)
      if text is not None and (
          "X" in text.upper() or (
            chain.chain_type == sequence_validation.NUCLEIC_ACID
            and "N" in text.upper())):
        text = None
      if text is not None:
        # the stretches of residues between the gaps in the numbering
        # (written X; N too in a nucleic acid)
        is_gap = "XN" if (
          chain.chain_type == sequence_validation.NUCLEIC_ACID) else "X"
        stretches = "".join(
          c if c.isalpha() and c not in is_gap else " "
          for c in chain.alignment.a.upper()).split()
        own = len(letters[chain.sequence_id])
        for other in letters:
          if len(other) != own and _fits_in_order(stretches, other):
            text = None
            break
      matched.setdefault(cid, set()).add(text)
      # (a gap, in the numbering or in the alignment, has no name)
      n_aligned[cid] = n_aligned.get(cid, 0) + len(
        [1 for name in chain.resnames if name and name.strip()])
      n_segments[cid] = n_segments.get(cid, 0) + 1
    for cid, found in matched.items():
      if (len(found) == 1 and None not in found
          and cid in keep
          and n_aligned.get(cid) == counted.get(cid)
          and n_segments.get(cid) == segments.get(cid)):
        result[cid] = len(_letters(next(iter(found))))
  except Exception:
    # Non-critical: the caller counts from the residue numbers.
    logger.debug(
      "_expected_lengths_from_sequence failed", exc_info=True)
    return {}
  return result


def _validate_data_model(model, data_path,
                         map_coeffs_path=None):
  """Compute per-ligand real-space correlation (Step 1.2).

  Calls mmtbx.real_space_correlation.simple at residue
  detail. The 2mFo-DFc map comes from the refinement
  output MTZ (preferred) or from an mmtbx.f_model
  manager made from Fobs and the model (fallback).
  The per-residue CC values are filtered to ligands.

  Also computes a Z-score relative to the protein CC
  distribution for resolution-independent assessment.

  R-factors are NOT computed here — they come from
  log_analysis which is more authoritative.

  Args:
    model: cctbx model object.
    data_path: str, path to MTZ with Fobs/R-free.
    map_coeffs_path: str or None, path to MTZ with
      2mFo-DFc and mFo-DFc map coefficients.

  Returns dict:
    ligand_rscc: list of {name, chain, resid, rscc,
      rscc_z, z_rscc, b_mean, occupancy}
      (rscc_z and z_rscc hold the same value).
  """
  result = {"ligand_rscc": []}
  try:
    return _validate_data_model_inner(
      model, data_path, map_coeffs_path,
    )
  except Exception:
    logger.debug(
      "_validate_data_model failed",
      exc_info=True,
    )
    return result


def _validate_data_model_inner(model, data_path,
                               map_coeffs_path):
  """Inner ligand RSCC. May raise."""
  # Import with fallback — module path varies
  # across PHENIX versions.
  try:
    from mmtbx.real_space import \
      real_space_correlation
  except ImportError:
    from mmtbx import real_space_correlation
  from libtbx.utils import null_out

  hierarchy = model.get_hierarchy()
  params = real_space_correlation.master_params().extract()
  # One result per residue at any resolution (the
  # default gives one result per atom below 2 A).
  params.detail = "residue"

  # --- Strategy 1: Read 2mFo-DFc from map coeffs ---
  # Preferred: uses the refinement's own map, which
  # includes proper bulk solvent and scaling.
  fmodel = None
  label = None
  if map_coeffs_path and os.path.isfile(
    map_coeffs_path
  ):
    label = _find_2fofc_label(map_coeffs_path)
  if label is not None:
    params.map_coefficients_file_name = map_coeffs_path
    params.map_coefficients_label = label

  # --- Strategy 2: Compute via f_model.manager ---
  # Fallback when map_coeffs_path is not available.
  else:
    fmodel = _make_fmodel(model, data_path)
    if fmodel is None:
      return {"ligand_rscc": []}

  # --- Per-residue real-space CC ---
  # simple() returns (overall CC, list of results);
  # each result has residue, chain_id, cc, b,
  # occupancy and n_atoms.
  rsc_result = real_space_correlation.simple(
    fmodel=fmodel,
    pdb_hierarchy=hierarchy,
    params=params,
    log=null_out(),
  )[1]

  # Collect protein CCs for Z-score computation
  protein_ccs = []
  _STD_AA = frozenset([
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN",
    "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
    "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "MSE",
  ])

  for r in rsc_result:
    resname = r.residue.resname.strip()
    if resname in _STD_AA:
      cc = getattr(r, 'cc', None)
      if cc is not None:
        protein_ccs.append(float(cc))

  # Compute mean/std for Z-score
  if len(protein_ccs) >= 10:
    mean_cc = sum(protein_ccs) / len(protein_ccs)
    variance = sum(
      (x - mean_cc) ** 2 for x in protein_ccs
    ) / len(protein_ccs)
    std_cc = variance ** 0.5
  else:
    mean_cc = None
    std_cc = None

  # --- Identify ligand residues ---
  # The ligands are those of the model summary, from the same pass
  # over this hierarchy.  A conformer is matched by its atoms: a
  # residue that is no ligand can have a ligand's labels (two
  # segments of one chain)
  ligand_conformers = _contents_and_ligand_conformers(hierarchy)[1]
  ligand_results = []
  identities = []
  correlations = []
  for r in rsc_result:
    resname = r.residue.resname.strip()
    chain = r.chain_id.strip()
    resid = r.residue.resseq_as_int()
    cc = getattr(r, 'cc', None)
    b = getattr(r, 'b', None)
    occ = getattr(r, 'occupancy', None)

    if frozenset(a.memory_id() for a in r.residue.atoms()
                 ) not in ligand_conformers:
      continue
    if cc is None:
      continue

    cc_float = float(cc)

    # Z-score relative to protein distribution
    z_score = None
    if mean_cc is not None and std_cc and \
        std_cc > 0.001:
      z_score = (cc_float - mean_cc) / std_cc
    z_rounded = (
      round(z_score, 2)
      if z_score is not None else None
    )

    # (the insertion code is part of which residue it is; the
    # entry does not carry it)
    identities.append((
      resname, chain, resid, getattr(r.residue, "icode", "").strip()))
    correlations.append(cc_float)
    ligand_results.append({
      "name": resname,
      "chain": chain,
      "resid": resid,
      "rscc": round(cc_float, 3),
      "rscc_z": z_rounded,
      # Same value under the key that
      # structure_model._merge_ligand_rscc reads.
      "z_rscc": z_rounded,
      "b_mean": (
        round(float(b), 1) if b is not None
        else None
      ),
      "occupancy": (
        round(float(occ), 2) if occ is not None
        else None
      ),
    })

  return {"ligand_rscc": _worst_entry_per_ligand(
    ligand_results, identities, correlations)}


def _worst_entry_per_ligand(entries, identities, correlations):
  """One entry per ligand: of the entries of one ligand (one per
  alternate conformer), the one with the lowest RSCC.

  Parameters
  ----------
  entries : list of dict
    Entries with the keys "name", "chain", "resid" and "rscc".
  identities : list
    For each entry, which ligand it belongs to (any value that can be
    a dict key).
  correlations : list of float
    For each entry, the RSCC to compare.

  Returns
  -------
  list of dict
    In the order in which each ligand first appears.
  """
  worst = {}
  order = []
  for entry, key, cc in zip(entries, identities, correlations):
    if key not in worst:
      order.append(key)
      worst[key] = (cc, entry)
    elif cc < worst[key][0]:
      worst[key] = (cc, entry)
  return [worst[key][1] for key in order]


def _find_2fofc_label(map_coeffs_path):
  """Find the 2mFo-DFc columns of a refinement output MTZ.

  Looks for FWT/PHFWT, 2FOFCWT/PH2FOFCWT, or similar
  column names. Excludes mFo-DFc columns (DELFWT,
  FOFCWT).

  May raise.  The iotbx import and MTZ parsing can raise
  in environments without iotbx or on malformed files;
  the caller (_validate_data_model) wraps this path in
  try/except and degrades gracefully.

  Returns:
    str, the label string of the array (for example
    "FWT,PHFWT"), or None if not found.
  """
  from iotbx import mtz as iotbx_mtz

  mtz_obj = iotbx_mtz.object(
    file_name=map_coeffs_path
  )
  # 2mFo-DFc column names by priority.
  # Check individual labels, not substrings.
  _2FOFC_NAMES = frozenset([
    "FWT", "2FOFCWT", "2FOFC", "2MFO-DFC",
  ])
  # mFo-DFc column names to EXCLUDE.
  _FOFC_NAMES = frozenset([
    "DELFWT", "FOFCWT", "FOFC", "MFO-DFC",
  ])

  for ma in mtz_obj.as_miller_arrays():
    if not ma.is_complex_array():
      continue
    col_names = set(
      str(l).strip().upper()
      for l in ma.info().labels
    )
    # Skip if any column is an mFo-DFc name
    if col_names & _FOFC_NAMES:
      continue
    # Match if any column is a 2mFo-DFc name
    if col_names & _2FOFC_NAMES:
      return ma.info().label_string()

  return None


def _make_fmodel(model, data_path):
  """Make an mmtbx.f_model manager from Fobs and the model.

  Fallback when refinement map coefficients are not
  available. Handles bulk solvent and scaling properly.

  Returns:
    the f_model manager, or None on failure.
  """
  try:
    from mmtbx import f_model as f_model_mod
    from iotbx import mtz as iotbx_mtz

    # Read Fobs
    mtz_obj = iotbx_mtz.object(file_name=data_path)
    fobs = None
    for ma in mtz_obj.as_miller_arrays():
      labels = ",".join(
        str(l) for l in ma.info().labels
      ).upper()
      if ma.is_xray_amplitude_array() or \
          ma.is_xray_intensity_array():
        if "FREE" not in labels:
          fobs = ma.as_amplitude_array()
          break
    if fobs is None:
      return None
    # f_model.manager needs the indices in the asymmetric
    # unit of cctbx; a file can have them elsewhere (as
    # written by other packages, or with anomalous data)
    if not fobs.is_in_asu():
      fobs = fobs.map_to_asu()

    xrs = model.get_xray_structure()
    fmodel = f_model_mod.manager(
      f_obs=fobs,
      xray_structure=xrs,
    )
    fmodel.update_all_scales()
    return fmodel
  except Exception:
    logger.debug(
      "_make_fmodel failed", exc_info=True,
    )
    return None


def _find_diff_peaks(model, map_coeffs_path, **kwds):
  """Find significant peaks in mFo-DFc map (Step 1.1).

  Uses the mFo-DFc map coefficients from a refinement
  output MTZ to find positive peaks (unmodeled features)
  and negative holes (wrongly-placed atoms).

  The peaks are found with mmtbx.find_peaks, which uses
  the symmetry of the crystal, so that a peak and its
  symmetry copies are reported once. For each peak the
  nearest atom is looked for among the model and its
  symmetry copies, within search_distance.

  Args:
    model: cctbx model object.
    map_coeffs_path: str, path to MTZ with map
      coefficients (FOFCWT/PHFOFCWT columns).
    kwds: the thresholds of _find_diff_peaks_inner
      (count_cutoff, list_cutoff, max_positive,
      max_negative, search_distance,
      resolution_factor).

  Returns dict:
    positive: list of {height, xyz, near_residue,
      near_chain, distance}: peaks of at least
      list_cutoff sigma, sorted by height descending,
      at most max_positive of them. xyz is the symmetry
      copy of the peak that is nearest to the model;
      distance is from xyz to the nearest atom. A peak
      with no atom within search_distance is listed
      too: near_residue is a text saying so (for
      example "(no atom within 6.0 A)"), near_chain is
      "?", distance is None, and xyz is the position
      as the peak search gave it.
    negative: list of same format: holes of at most
      -list_cutoff sigma, deepest first, at most
      max_negative of them.
    peak_count: int (number of positive peaks of at
      least count_cutoff sigma, before the max_positive
      cap; mmtbx.find_peaks keeps at most five times
      as many peaks as the model has atoms, and merges
      peaks closer than 1.8 A).
  """
  empty = {"positive": [], "negative": [],
           "peak_count": 0}
  try:
    return _find_diff_peaks_inner(
      model, map_coeffs_path, **kwds
    )
  except Exception:
    logger.debug(
      "_find_diff_peaks failed", exc_info=True,
    )
    return empty


def _find_diff_peaks_inner(model, map_coeffs_path,
                           count_cutoff=3.5,
                           list_cutoff=4.0,
                           max_positive=20,
                           max_negative=10,
                           search_distance=6.0,
                           resolution_factor=0.25):
  """Inner diff peaks.

  Args (thresholds):
    count_cutoff: positive peaks of at least this
      height (sigma) are counted in peak_count.
    list_cutoff: positive peaks of at least this
      height, and holes of at most minus this height,
      are listed.  Both cut-offs must be above zero
      (ValueError otherwise): mmtbx.find_peaks takes
      the sign of a cut-off as the sign of the peaks.
    max_positive, max_negative: length limits of the
      two lists.
    search_distance: the nearest atom is looked for
      within this distance (A) of a peak.
    resolution_factor: the map grid step is this
      fraction of the resolution of the coefficients.

  May raise.
  """
  from iotbx import mtz as iotbx_mtz
  import mmtbx.find_peaks
  from libtbx.utils import null_out

  if count_cutoff <= 0 or list_cutoff <= 0:
    raise ValueError(
      "count_cutoff and list_cutoff must be above zero "
      "(%r, %r)" % (count_cutoff, list_cutoff))

  if not os.path.isfile(map_coeffs_path):
    return {"positive": [], "negative": [],
            "peak_count": 0}

  # --- Read mFo-DFc map coefficients from MTZ ---
  mtz_obj = iotbx_mtz.object(
    file_name=map_coeffs_path
  )

  # mFo-DFc column names by priority.
  _FOFC_NAMES = frozenset([
    "DELFWT", "FOFCWT", "FOFC", "MFO-DFC",
  ])
  # 2mFo-DFc column names to EXCLUDE (we want the
  # difference map, not the weighted map).
  _2FOFC_NAMES = frozenset([
    "FWT", "2FOFCWT", "2FOFC", "2MFO-DFC",
  ])

  fofc_coeffs = None
  for ma in mtz_obj.as_miller_arrays():
    if not ma.is_complex_array():
      continue
    col_names = set(
      str(l).strip().upper()
      for l in ma.info().labels
    )
    # Skip 2mFo-DFc columns
    if col_names & _2FOFC_NAMES:
      continue
    # Match mFo-DFc columns
    if col_names & _FOFC_NAMES:
      fofc_coeffs = ma
      break

  if fofc_coeffs is None:
    # Fallback: any complex array with "DEL" in a
    # column name (e.g. DELFWT)
    for ma in mtz_obj.as_miller_arrays():
      if not ma.is_complex_array():
        continue
      col_names = set(
        str(l).strip().upper()
        for l in ma.info().labels
      )
      if any("DEL" in c for c in col_names):
        fofc_coeffs = ma
        break

  if fofc_coeffs is None:
    logger.debug(
      "_find_diff_peaks: no mFo-DFc columns found "
      "in %s", map_coeffs_path,
    )
    return {"positive": [], "negative": [],
            "peak_count": 0}

  # Ensure complex array for FFT
  if not fofc_coeffs.is_complex_array():
    try:
      fofc_coeffs = fofc_coeffs.as_complex_array()
    except Exception:
      return {"positive": [], "negative": [],
              "peak_count": 0}

  # The peak search and the nearest-atom search use the
  # crystal symmetry of the model, so it has to be that
  # of the map coefficients.
  xrs = model.get_xray_structure()
  if not xrs.crystal_symmetry().is_similar_symmetry(
    fofc_coeffs.crystal_symmetry()
  ):
    logger.debug(
      "_find_diff_peaks: crystal symmetry of the model "
      "differs from that of %s", map_coeffs_path,
    )
    return {"positive": [], "negative": [],
            "peak_count": 0}
  atoms = model.get_hierarchy().atoms()

  # --- Peak search (sigma-scaled map, one peak per
  # set of symmetry copies, highest first) ---
  fp_params = mmtbx.find_peaks.master_params.extract()
  fp_params.grid_step = (
    fofc_coeffs.d_min() * resolution_factor
  )

  def _peaks(map_cutoff):
    return mmtbx.find_peaks.manager(
      map_cutoff=map_cutoff,
      xray_structure=xrs,
      params=fp_params,
      log=null_out(),
      map_coeffs=fofc_coeffs,
    ).peaks()

  # --- Positive peaks ---
  pos_peaks = _peaks(min(count_cutoff, list_cutoff))
  peak_count = (
    pos_peaks.heights >= count_cutoff
  ).count(True)
  n_listed = min(
    (pos_peaks.heights >= list_cutoff).count(True),
    max(0, max_positive),
  )
  positive = _describe_peaks(
    xrs, atoms,
    pos_peaks.heights[:n_listed],
    pos_peaks.sites[:n_listed],
    search_distance,
  )

  # --- Negative peaks (holes), deepest first ---
  neg_peaks = _peaks(-list_cutoff)
  negative = _describe_peaks(
    xrs, atoms,
    neg_peaks.heights[:max(0, max_negative)],
    neg_peaks.sites[:max(0, max_negative)],
    search_distance,
  )

  return {
    "positive": positive,
    "negative": negative,
    "peak_count": peak_count,
  }


def _describe_peaks(xray_structure, atoms, heights,
                    sites_frac, search_distance):
  """Describe peaks with their nearest residues.

  The nearest atom of each peak is found with
  xray_structure.closest_distances (the routine that
  mmtbx.find_peaks uses), which looks among the atoms
  and their symmetry copies within search_distance and
  moves the peak to the symmetry copy that is next to
  the model.

  Args:
    xray_structure: cctbx.xray.structure of the model.
    atoms: the atoms of the model hierarchy (same
      order as the scatterers).
    heights: flex.double of peak heights (sigma).
    sites_frac: flex.vec3_double, fractional peak
      positions.
    search_distance: float (A), search distance.

  Returns list of {height, xyz, near_residue,
    near_chain, distance}, one per peak.
  """
  unit_cell = xray_structure.unit_cell()
  closest = xray_structure.closest_distances(
    sites_frac=sites_frac,
    distance_cutoff=search_distance,
  )
  result = []
  for i in range(sites_frac.size()):
    i_seq = closest.i_seqs[i]
    if i_seq < 0:
      # No atom within search_distance (the position
      # from closest_distances is then the one given).
      residue = "(no atom within %.1f A)" % search_distance
      chain = "?"
      distance = None
    else:
      atom_group = atoms[i_seq].parent()
      residue_group = atom_group.parent()
      chain = residue_group.parent().id.strip()
      residue = "%s/%s%d" % (
        chain,
        atom_group.resname.strip(),
        residue_group.resseq_as_int(),
      )
      distance = round(
        closest.smallest_distances[i], 1
      )
    cart = unit_cell.orthogonalize(closest.sites_frac[i])
    result.append({
      "height": round(float(heights[i]), 1),
      "xyz": [round(c, 1) for c in cart],
      "near_residue": residue,
      "near_chain": chain,
      "distance": distance,
    })
  return result
