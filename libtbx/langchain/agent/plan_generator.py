"""
Plan Generator for the Goal-Directed Agent.

Generates a StructurePlan at session start by selecting
the best-matching template from plan_templates.yaml and
customizing it based on available files, user advice,
and data characteristics.

Template selection is deterministic (rule-based).
The LLM is NOT used — the template constrains the
plan structure, ensuring correctness.

Entry points:
  generate_plan(...) -> StructurePlan
  plan_to_directives(plan) -> dict
  check_plan_revision(plan, session_data) -> bool
  repair_plan(plan, user_directives) -> list

2-space indentation, 80-char line width.
"""

from __future__ import absolute_import, division, print_function

import logging
import math
import os
import re

logger = logging.getLogger(__name__)

try:
  from libtbx.langchain.knowledge.plan_schema import (
    StructurePlan, merge_directives,
  )
  from libtbx.langchain.knowledge.plan_template_loader \
    import (
      load_templates, select_template,
      build_plan_from_template,
    )
except ImportError:
  try:
    from knowledge.plan_schema import (
      StructurePlan, merge_directives,
    )
    from knowledge.plan_template_loader import (
      load_templates, select_template,
      build_plan_from_template,
    )
  except ImportError:
    StructurePlan = None
    merge_directives = None
    load_templates = None
    select_template = None
    build_plan_from_template = None

try:
  from libtbx.langchain.agent.intent_classifier import rejected_at
except ImportError:
  from agent.intent_classifier import rejected_at

try:
  from libtbx.langchain.agent.raw_advice_scanner import (
    without_file_names)
except ImportError:
  from agent.raw_advice_scanner import without_file_names


# ── Main entry point ────────────────────────────────

def generate_plan(data_characteristics=None,
                  user_advice="",
                  available_files=None,
                  directives=None,
                  structure_model=None,
                  cycle_number=0):
  """Generate a StructurePlan for the current session.

  Step 1: Build context from available information.
  Step 2: Select the best-matching template.
  Step 3: Build and customize the plan.

  The plan generator can NEVER produce an invalid plan —
  the template guarantees structural correctness.

  Args:
    data_characteristics: dict from StructureModel or
      session. May be None at session start.
    user_advice: str, user's project advice.
    available_files: list of str, file paths.
    directives: dict, extracted user directives.
    structure_model: StructureModel or None.
    cycle_number: int, current cycle.

  Returns:
    StructurePlan or None if plan generation fails
    (e.g. templates not loadable, no matching template).

  Never raises.
  """
  if StructurePlan is None or load_templates is None:
    return None

  try:
    return _generate_plan_inner(
      data_characteristics, user_advice,
      available_files, directives,
      structure_model, cycle_number,
    )
  except Exception:
    logger.debug(
      "generate_plan failed", exc_info=True,
    )
    return None


def _generate_plan_inner(
  data_characteristics, user_advice,
  available_files, directives,
  structure_model, cycle_number,
):
  """Inner plan generation. May raise."""
  # --- Step 1: Build context ---
  context = _build_context(
    data_characteristics=data_characteristics,
    user_advice=user_advice,
    available_files=available_files,
    directives=directives,
    structure_model=structure_model,
  )

  # --- Step 2: Select template ---
  templates = load_templates()
  if not templates:
    logger.warning(
      "No plan templates loaded — cannot generate"
      " plan"
    )
    return None

  template_id = select_template(templates, context)
  if template_id is None:
    logger.warning(
      "No matching template for context: %s",
      {k: v for k, v in context.items()
       if v is not None},
    )
    return None

  # --- Step 3: Build plan ---
  plan = build_plan_from_template(
    template_id, templates, context,
    cycle_number=cycle_number,
  )
  if plan is None:
    return None

  # --- Step 4: Customize ---
  _customize_plan(plan, context, user_advice)

  # Compute initial strategy hash
  plan.strategy_hash = plan.compute_hash()

  logger.debug(
    "Generated plan: template=%s goal=%s "
    "stages=%d",
    template_id, plan.goal, len(plan.stages),
  )
  return plan


# ── Context building ────────────────────────────────

def _build_context(data_characteristics=None,
                   user_advice="",
                   available_files=None,
                   directives=None,
                   structure_model=None):
  """Build template-selection context from all sources.

  Merges information from files, advice, directives,
  and the structure model (if available from a previous
  run or resumed session).

  Returns:
    dict with keys matching template applicable_when:
      experiment_type, has_search_model, has_sequence,
      has_ligand_code, has_anomalous_atoms, resolution,
      is_twinned.
  """
  ctx = {
    "experiment_type": None,
    "has_search_model": False,
    "has_sequence": False,
    "has_ligand_code": False,
    "has_anomalous_atoms": False,
    "wants_mr_sad": False,
    "wants_polder": False,
    "wants_rebuild": False,
    "wants_validation_only": False,
    "model_is_placed": False,
    "resolution": None,
    "is_twinned": None,
  }

  # --- From available files ---
  has_pdb = False
  pdb_files = []
  cif_files = []
  files = available_files or []

  # Ligand PDB hints, split into two tiers:
  #
  # Tier 1 (unambiguous): These words in a PDB filename
  # always mean a ligand coordinate file, never a protein
  # model.  Safe to skip has_search_model.
  _ligand_pdb_certain = ("ligand", "lig_", "lig.")
  #
  # Tier 2 (ambiguous): These MIGHT indicate a ligand
  # file but also appear in protein model names (e.g.
  # drug_resistant_mutant.pdb, kinase_inhibitor_complex.pdb).
  # These set _has_ligand_pdb for the advice-based check
  # below but do NOT block has_search_model on their own.
  _ligand_pdb_broad = (
    "random", "compound", "drug", "inhibitor",
  )

  for f in files:
    ext = os.path.splitext(f)[1].lower()
    bn = os.path.basename(f).lower()
    if ext in (".pdb", ".ent"):
      has_pdb = True
      pdb_files.append(bn)
      # Check if this PDB is unambiguously a ligand file.
      # Only the "certain" hints (ligand, lig_, lig.) are
      # safe to use here — broader hints like "drug" or
      # "inhibitor" can appear in protein model filenames
      # (drug_resistant_mutant.pdb, inhibitor_complex.pdb).
      if any(h in bn for h in _ligand_pdb_certain):
        ctx["has_ligand_code"] = True
        # Don't set has_search_model for ligand PDBs
      else:
        ctx["has_search_model"] = True
    elif ext == ".cif":
      cif_files.append(bn)
    elif ext in (
      ".seq", ".fa", ".fasta", ".pir", ".dat",
    ):
      ctx["has_sequence"] = True

  # v119.H18: delegate experiment-type inference to the shared
  # helper in file_utils so plan_generator and directive_extractor
  # use a single source of truth.  Behavioral note: the helper
  # returns None for "mixed input" (both .mtz and .ccp4 present),
  # which is semantically tighter than the previous last-write-wins
  # logic.  In practice plan-generation inputs are never mixed;
  # a K-test pins this case.
  if ctx["experiment_type"] is None:
    try:
      from libtbx.langchain.agent.file_utils import (
        infer_experiment_type_from_files)
    except ImportError:
      from agent.file_utils import infer_experiment_type_from_files
    inferred_type, _ = infer_experiment_type_from_files(files)
    if inferred_type:
      ctx["experiment_type"] = inferred_type

  # Classify CIF files after scanning all files
  # so we know whether a PDB model is present.
  for bn in cif_files:
    if _is_ligand_cif(bn, has_pdb):
      ctx["has_ligand_code"] = True
    else:
      ctx["has_search_model"] = True

  # Detect placed-model signals from filenames.
  # PDB files named *_mr_solution* are already-placed
  # MR models (not search models).  Boundary-aware:
  # require _ before mr_solution (or at start of name)
  # so nmr_solution.pdb doesn't match.
  for bn in pdb_files:
    if ('_mr_solution' in bn or
        bn.startswith('mr_solution')):
      ctx["model_is_placed"] = True
      break

  # Track whether any PDB matched ligand hints (used
  # below by the advice-based ligand detection).
  # Certain hints match regardless; broad hints only
  # match when there are 2+ PDB files (the original
  # guard — prevents "drug_resistant_mutant.pdb" alone
  # from triggering ligand detection, while still
  # catching model.pdb + drug.pdb as model + ligand).
  _has_ligand_pdb = any(
    any(h in pbn for h in _ligand_pdb_certain)
    for pbn in pdb_files
  )
  if not _has_ligand_pdb and len(pdb_files) >= 2:
    _has_ligand_pdb = any(
      any(h in pbn for h in _ligand_pdb_broad)
      for pbn in pdb_files
    )

  # --- From directives ---
  d = directives or {}
  wf = d.get("workflow_preferences", {})
  ps = d.get("program_settings", {})
  # Ligand code in directives
  lf_settings = ps.get("phenix.ligandfit", {})
  if lf_settings.get("ligand_code"):
    ctx["has_ligand_code"] = True
  # Resolution from directives
  if ctx["resolution"] is None:
    default_settings = ps.get("default", {})
    if isinstance(default_settings, dict):
      res_str = default_settings.get("resolution")
      if res_str is not None:
        try:
          ctx["resolution"] = float(res_str)
        except (ValueError, TypeError):
          pass
  # Anomalous atom type → SAD experiment
  autosol_settings = ps.get(
    "phenix.autosol", {})
  if isinstance(autosol_settings, dict):
    if autosol_settings.get("atom_type"):
      ctx["has_anomalous_atoms"] = True

  # --- From user advice (text heuristics) ---
  # What the user asks for is read without the names of
  # files: the PHASER of "refine PHASER.1.pdb" asks for
  # nothing.  A name may still tell what the file is: see
  # _mentions_placed below.
  advice_as_given = (user_advice or "").lower()
  advice = without_file_names(
    user_advice or "").lower()
  # Ligand detection from advice: only set
  # has_ligand_code when there is FILE EVIDENCE
  # of a ligand (CIF already detected, or a PDB
  # with ligand-like name). This prevents
  # impossible ligandfit phases when user says
  # "fit ATP" but provides no ligand file (S11A),
  # while still enabling ligand fitting when files
  # are present but not named with .cif extension
  # (1J4R-ligand tutorial).
  if not ctx["has_ligand_code"]:
    if _has_ligand_pdb or _mentions_ligand(advice):
      # Ligand PDB detected or advice mentions
      # ligand — but only set if there's some
      # file evidence (ligand PDB or multiple PDBs)
      if _has_ligand_pdb:
        ctx["has_ligand_code"] = True
      elif cif_files:
        # CIF files exist but weren't classified
        # as ligand — trust the advice
        ctx["has_ligand_code"] = True
      elif (_asks_to_fit_a_ligand(advice, d)
            and _a_model_and_a_ligand_pdb(files)):
        # The advice asks to fit a ligand, and the PDB
        # files hold a model and a ligand by their
        # content (limonene.pdb beside the model):
        # the names say nothing, the files do.  A
        # ligand that is only mentioned ("with ADP
        # restraints") or whose fit is declined is no
        # request, and the files are then not read.
        ctx["has_ligand_code"] = True
  # Experiment type from advice
  if ctx["experiment_type"] is None:
    if any(w in advice for w in (
      "cryo-em", "cryoem", "cryo em",
      "electron microscopy", "map_to_model",
    )):
      ctx["experiment_type"] = "cryoem"
    elif any(w in advice for w in (
      "x-ray", "xray", "diffraction",
      "molecular replacement", "phaser",
      "refinement", "refine",
    )):
      ctx["experiment_type"] = "xray"

  # Anomalous from advice
  if not ctx["has_anomalous_atoms"]:
    if any(w in advice for w in (
      "sad", "mad", "anomalous", "selenium",
      "se-met", "s-sad", "sulfur",
      "atom_type", "heavy atom",
    )):
      ctx["has_anomalous_atoms"] = True

  # MR-SAD intent: user explicitly wants molecular
  # replacement combined with anomalous phasing.
  # Without this, pure "SAD phasing" advice will
  # select sad_phasing (not mr_sad) even when a
  # search model is present.
  _wants_mr_sad = False
  if any(w in advice for w in (
    "mr-sad", "mr sad", "mrsad", "mr_sad",
  )):
    _wants_mr_sad = True
  elif (
    any(w in advice for w in (
      "molecular replacement", "phaser",
      "mr "))
    and any(w in advice for w in (
      "sad", "anomalous", "mad"))
  ):
    _wants_mr_sad = True
  # If the user explicitly says to run autosol or
  # do SAD phasing AND a search model is present,
  # that's MR-SAD (autosol does MR-SAD when given
  # a partial model).  This is more targeted than
  # checking has_anomalous_atoms (which fires on
  # any data with anomalous signal).
  elif (
    ctx["has_search_model"]
    and any(w in advice for w in (
      "autosol", "sad phasing", "run sad",
      "use sad", "do sad"))
  ):
    _wants_mr_sad = True
  # Also from directives
  if wf.get("use_mr_sad"):
    _wants_mr_sad = True
  ctx["wants_mr_sad"] = _wants_mr_sad

  # Model placement from advice: if user says
  # "refine", "fit ligand", etc. WITHOUT mentioning
  # "molecular replacement", "phaser", "solve", etc.,
  # the model is already placed.
  _mr_keywords = (
    "molecular replacement", "phaser", "solve",
    "mr ", "autosol", "predict",
    "sad ", "sad,", "mad ", "mad,",
    "anomalous", "phasing",
    "heavy atom", "selenium",
    # Docking keywords — if the user mentions
    # docking, the model is NOT yet placed.
    "dock", "docking", "dock_in_map",
    "place the model", "place model",
    "fit into map", "fit model into",
  )
  _placed_keywords = (
    "refine", "refinement", "fit ligand",
    "fit the ligand", "ligandfit",
    "fit atp", "fit nad", "fit fad", "fit heme",
    "polder", "validate", "molprobity",
    "just refine", "only refine",
    "further refine", "continue refin",
  )
  _mentions_mr = any(w in advice for w in _mr_keywords)
  # The words that say the model is placed are looked
  # for in the names of files too, as before: a name
  # tells what the file is (refine_001.pdb is a refined
  # model, autobuild_1.pdb a rebuilt one).  A request
  # for MR stands against them (_mentions_mr); a word
  # for MR in a name is no such request.
  _mentions_placed = any(
    w in advice_as_given
    for w in _placed_keywords + _REBUILD_KEYWORDS
  )
  if _mentions_placed and not _mentions_mr:
    ctx["model_is_placed"] = True

  # Polder override (v115.05): polder ALWAYS implies
  # the model is placed (you need a placed model to
  # compute omit maps).  Override even when "solve"
  # is present, because "Solve omit maps with polder"
  # is a task request, not an MR request.
  if "polder" in advice:
    ctx["model_is_placed"] = True
    ctx["wants_polder"] = True

  # Rebuild intent: when the user explicitly asks to rebuild / autobuild
  # (e.g. "improve this model by refinement/rebuilding whatever is necessary"),
  # select a placed-model template that INCLUDES a model_rebuilding stage
  # rather than plain refine_placed (which only refines + validates).  Like
  # polder, rebuilding a model implies it is already placed.  Keyed on explicit
  # rebuild words so a plain "refine" request still gets refine_placed.
  # A rebuild word in a rejection ("Do not run autobuilding") is found
  # here too.  It asks for no rebuild (_asks_to_rebuild), and when the
  # directives say to skip the rebuild program, the rebuild stage could
  # not be carried out, so no rebuild is wanted.
  # The model is taken as placed either way, as before.
  _rebuild_skipped = rebuild_program_is_skipped(directives)
  if any(w in advice for w in _REBUILD_KEYWORDS):
    ctx["model_is_placed"] = True
    if not _rebuild_skipped and _asks_to_rebuild(advice):
      ctx["wants_rebuild"] = True

  # Also check directives for placement signals
  d = directives or {}
  _d_constraints = d.get("constraints", [])
  for c in _d_constraints:
    c_lower = (c.lower()
               if isinstance(c, str) else "")
    if any(kw in c_lower for kw in (
      "refine", "ligandfit", "fit ligand",
      "polder", "validate",
    )):
      ctx["model_is_placed"] = True
      break
  # Rebuild intent can also arrive via directives.constraints
  # (e.g. "Improve model by refinement/rebuilding whatever is
  # necessary").  Mirror the advice-based detection above.
  # What a constraint asks for is read without the names of files, as
  # the advice is (a language model may give "Refine and validate
  # autobuild_001.pdb." back as a constraint: it asks for no rebuild).
  # That the model is placed is read from the constraint as it is,
  # as before.
  for c in _d_constraints:
    c_lower = (c.lower()
               if isinstance(c, str) else "")
    c_asks = (without_file_names(c).lower()
              if isinstance(c, str) else "")
    if any(w in c_lower for w in _REBUILD_KEYWORDS):
      ctx["model_is_placed"] = True
      if not _rebuild_skipped and _asks_to_rebuild(c_asks):
        ctx["wants_rebuild"] = True
        break
  # user_wants_ligandfit → model is placed
  wf = d.get("workflow_preferences", {})
  sc = d.get("stop_conditions", {})
  _after = (sc.get("after_program") or "").lower()
  _prefer = wf.get("prefer_programs", [])
  if ("ligandfit" in _after or
      any("ligandfit" in p.lower()
          for p in _prefer)):
    ctx["model_is_placed"] = True
  # after_program is a refinement program
  if _after in (
    "phenix.refine", "phenix.real_space_refine",
    "phenix.ligandfit", "phenix.polder",
    "phenix.molprobity",
  ):
    ctx["model_is_placed"] = True

  # Polder intent from after_program directive.
  # (The advice-based detection already happened above
  # in the polder override block.)
  if "polder" in _after:
    ctx["wants_polder"] = True

  # v115.09: Validation-only intent from directives
  if wf.get("wants_validation_only"):
    ctx["wants_validation_only"] = True

  # --- From data characteristics ---
  dc = data_characteristics or {}
  if isinstance(dc, dict):
    if dc.get("experiment_type"):
      ctx["experiment_type"] = dc["experiment_type"]
    res = dc.get("resolution")
    if res is not None:
      try:
        ctx["resolution"] = float(res)
      except (ValueError, TypeError):
        pass
    tw = dc.get("twinning", {})
    if isinstance(tw, dict):
      if tw.get("is_twinned") is not None:
        ctx["is_twinned"] = bool(tw["is_twinned"])
    elif dc.get("is_twinned") is not None:
      ctx["is_twinned"] = bool(dc["is_twinned"])
    # Placement detection from session (v114.1)
    if dc.get("model_is_placed"):
      ctx["model_is_placed"] = True

  # --- From structure model (resumed session) ---
  if structure_model is not None:
    sm_dc = None
    if hasattr(structure_model, "data_characteristics"):
      sm_dc = structure_model.data_characteristics
    elif isinstance(structure_model, dict):
      sm_dc = structure_model.get(
        "data_characteristics"
      )
    if sm_dc and isinstance(sm_dc, dict):
      if sm_dc.get("experiment_type"):
        ctx["experiment_type"] = sm_dc[
          "experiment_type"
        ]
      if sm_dc.get("resolution") is not None:
        try:
          ctx["resolution"] = float(
            sm_dc["resolution"]
          )
        except (ValueError, TypeError):
          pass
      tw = sm_dc.get("twinning", {})
      if isinstance(tw, dict) and \
          tw.get("is_twinned") is not None:
        ctx["is_twinned"] = bool(
          tw["is_twinned"]
        )

  # Default experiment type
  if ctx["experiment_type"] is None:
    ctx["experiment_type"] = "xray"

  return ctx


_LIGAND_PATTERN = re.compile(
  r'\b(?:'
  r'ligand|ligandfit|atp|adp|nad|fad|heme|'
  r'cofactor|inhibitor|substrate|drug|'
  r'small.?molecule|binding.?site|'
  r'fit.?ligand|place.?ligand|'
  r'ligand.?fitting'
  r')\b',
  re.IGNORECASE,
)

# Patterns in CIF filenames that indicate ligand
# restraints rather than a coordinate model.
_LIGAND_CIF_MARKERS = re.compile(
  r'elbow|restraint|ligand|_lig[_.]|'
  r'^[a-z0-9]{1,3}\.cif$',
  re.IGNORECASE,
)

# Patterns that indicate a model CIF (not ligand).
_MODEL_CIF_MARKERS = re.compile(
  r'model|refine|autobuild|predicted|'
  r'^\d[a-z0-9]{3}\.cif$',
  re.IGNORECASE,
)


# The program of the model_rebuilding stage of the plan templates
# (refine_rebuild_placed is the one chosen by rebuild words)
REBUILD_PROGRAM = "phenix.autobuild"

# The rebuild words: one of them in the advice or in a constraint says
# that the model is placed, and asks for the rebuild plan unless it is
# rejected (_asks_to_rebuild)
_REBUILD_KEYWORDS = (
  "rebuild", "re-build", "autobuild", "auto-build",
  "build the model", "model building", "model rebuilding",
)


def _asks_to_rebuild(text_lower):
  """True if the lower-case text has a rebuild word that the words
  right before it do not reject (intent_classifier.rejected_at: "do
  not run autobuilding", "without rebuilding", "do not run MR or
  model building").  Rebuild words that overlap ("model rebuilding"
  holds "rebuild", "rebuild the model" holds "build the model") are
  one mention, read from where the first of them starts.  "Do not
  just run autobuild" rejects nothing: it asks for the rebuild.

  Args:
    text_lower: str, lower case.

  Returns:
    bool
  """
  mentions = []
  for start, end in sorted(
      (m.start(), m.end()) for word in _REBUILD_KEYWORDS
      for m in re.finditer(re.escape(word), text_lower)):
    if mentions and start < mentions[-1][1]:
      mentions[-1][1] = max(mentions[-1][1], end)
    else:
      mentions.append([start, end])
  return any(
    not rejected_at(text_lower, start) for start, end in mentions)


def rebuild_program_is_skipped(directives):
  """True if the directives say to skip REBUILD_PROGRAM
  (workflow_preferences.skip_programs).  The rebuild words of the text
  then choose no rebuild plan (refine_rebuild_placed): its rebuild stage
  could not be carried out.  Other plans that have such a stage
  (mr_refine) can still be chosen.

  Args:
    directives: the directives dict or None.

  Returns:
    bool
  """
  return _program_is_skipped(directives, REBUILD_PROGRAM)


def _program_is_skipped(directives, program):
  """True if program is in workflow_preferences.skip_programs of the
  directives (a dict or None)."""
  wf = (directives or {}).get("workflow_preferences", {})
  if not isinstance(wf, dict):
    return False
  skip = wf.get("skip_programs", [])
  if not isinstance(skip, (list, tuple)):
    return False
  return any(
    isinstance(p, str) and p.strip().lower() == program
    for p in skip)


def _is_ligand_cif(basename, has_pdb_model):
  """Classify a CIF file as ligand or model.

  Heuristics (in priority order):
  1. Filename contains ligand markers (elbow,
     restraint, etc.) → ligand.
  2. Filename matches model markers (model, refine,
     PDB code pattern) → model.
  3. Short name (≤3 chars before .cif) → ligand.
  4. If a PDB model is already present, CIF is
     more likely ligand restraints.
  5. Default: model.

  Args:
    basename: str, lowercase filename.
    has_pdb_model: bool, whether a .pdb file is
      present in the file list.

  Returns:
    True if likely a ligand CIF.
  """
  if _LIGAND_CIF_MARKERS.search(basename):
    return True
  if _MODEL_CIF_MARKERS.search(basename):
    return False
  # Short name → ligand (ATP.cif, LIG.cif)
  name_no_ext = os.path.splitext(basename)[0]
  if len(name_no_ext) <= 3:
    return True
  # If PDB already present, CIF is likely restraints
  if has_pdb_model:
    return True
  return False


# The classes of residue (iotbx.pdb.common_residue_names_get_class) that
# make a PDB file a model, and those that do not make one a ligand
# (a ligand file can hold a water or an ion beside the ligand)
_POLYMER_RESIDUE_CLASSES = frozenset((
  "common_amino_acid", "modified_amino_acid",
  "common_rna_dna", "modified_rna_dna"))
_NOT_LIGAND_RESIDUE_CLASSES = frozenset((
  "common_water", "common_element"))


def _pdb_kind(path):
  """What a PDB file holds: "model", "ligand" or None (cannot tell).

  A model has a residue of a polymer (an amino acid or a nucleotide,
  common or modified).  A ligand is a small molecule by the workflow's
  own test (workflow_state._pdb_is_small_molecule) with no such
  residue and with a residue that is neither water nor a single
  element.  A file that cannot be read, one with no coordinate
  records, one with a coordinate record that has no coordinates (cut
  short, not numbers, nan or inf), and waters or ions alone are none
  of the two.  A single amino acid or nucleotide given as a ligand
  counts as a model: by its content it cannot be told from a piece of
  one.
  """
  try:
    from iotbx.pdb import common_residue_names_get_class
  except ImportError:
    return None
  try:
    from libtbx.langchain.agent.workflow_state import (
      _pdb_is_small_molecule)
  except ImportError:
    from agent.workflow_state import _pdb_is_small_molecule
  ligand_residue = False
  polymer_residue = False
  try:
    with open(path, "r", encoding="utf-8", errors="replace") as f:
      for line in f:
        if line[:6].rstrip() not in ("ATOM", "HETATM"):
          continue
        try:  # x, y and z, columns 31 to 54: three finite numbers
          for start in (30, 38, 46):
            if not math.isfinite(float(line[start:start + 8])):
              return None
        except ValueError:
          return None
        cls = common_residue_names_get_class(line[17:20].strip())
        if cls in _POLYMER_RESIDUE_CLASSES:
          # (the rest is still read: a record without coordinates
          # further on makes the file none of the two)
          polymer_residue = True
        elif cls not in _NOT_LIGAND_RESIDUE_CLASSES:
          ligand_residue = True
  except Exception:
    return None
  if polymer_residue:
    return "model"
  if not ligand_residue:
    return None
  return "ligand" if _pdb_is_small_molecule(path) else None


def _a_model_and_a_ligand_pdb(files):
  """True if the PDB files hold a model and a ligand, by their content
  (_pdb_kind).  Where the files cannot be read (the names alone are
  known) the answer is False, as before.  A ligand with no model is
  not enough: there is nothing to fit it to.
  """
  kinds = set()
  for f in files or []:
    if os.path.splitext(f)[1].lower() in (".pdb", ".ent"):
      kinds.add(_pdb_kind(f))
  return "model" in kinds and "ligand" in kinds


def _mentions_ligand(text):
  """Check if user advice mentions ligand fitting.

  Returns bool.
  """
  return bool(_LIGAND_PATTERN.search(text or ""))


# A request to fit a ligand (_asks_to_fit_a_ligand).  The advice is
# read sentence by sentence.  A sentence asks if it holds a request
# (_FIT_REQUEST) that is not declined, and a request is declined by
# a word that declines (_DECLINES) anywhere from the start of its
# sentence to the end of its own phrase (_PHRASE_END: the next comma,
# "and" or "then" after the request, or the end of the sentence).
# What a "not" belongs to is not worked out.
# A sentence ends at ".", ";", ":", "!" or "?" before a blank or the
# end, at the word "but", at an empty line and where the item of a
# list begins ("- ", "* ", "2. ", "2) " at the start of a line).  A
# single line break (a wrapped line) ends nothing.  The ligand words
# are those of _LIGAND_PATTERN.
_SENTENCE_END = re.compile(
  r"[.;:!?](?=\s|\Z)"
  r"|\bbut\b"
  r"|\n[ \t]*\n"
  r"|\n[ \t]*(?:[-*\u2022]|\d+[.)])[ \t]+",
  re.IGNORECASE)
_LIGAND_NOUN = (
  r"(?:ligand|atp|adp|nad|fad|heme|cofactor|inhibitor|substrate|drug|"
  r"small.?molecule)")
# what a ligand word is followed by when it is not the ligand itself
# that is meant: one of these nouns ("add ligand restraints", "place
# waters in the ligand pockets", "the ligand-binding site"), "-bound"
# ("fit the ligand-bound model"; "the ligand bound to the protein" is
# the ligand) or the "'s" of a possessive ("add the ligand's
# restraints")
_NOT_THE_LIGAND = (
  r"(?!['\u2019]s\b"
  r"|-bound\b"
  r"|[ \-](?:restraints?|dictionar(?:y|ies)|librar(?:y|ies)|"
  r"geometr(?:y|ies)|parameters?|sites?|pockets?|binding)\b)")
# A fitting word is a verb here: after "the", "a", "an", "its",
# "their", "our" or "your" it is a noun ("assess the fit of the
# ligand"), as "fit" is before "of" ("check the local fit of the
# ligand"), and "fitted", "placed", "added" and "docked" tell what
# was done.
_FIT_REQUEST = re.compile(
  # a fitting word, at most three words, a ligand word: "fit the
  # limonene ligand", "place ATP", "a plan that adds the ligand"
  r"(?<![\w\-])(?<!\bthe )(?<!\ba )(?<!\ban )(?<!\bits )(?<!\btheir )"
  r"(?<!\bour )(?<!\byour )"
  r"(?:fit(?! (?:of|to)\b)|fits|fitting|place|places|placing|add|adds|adding|"
  r"dock|docks|docking)"
  r"(?: [\w'\u2019][\w\-'\u2019]*){0,3}? " + _LIGAND_NOUN + r"\b"
  + _NOT_THE_LIGAND +
  # the fit named: "ligand fitting", "ligand-fit", "ligandfit"
  r"|\bligand[ \-]?fit(?:ting)?\b",
  re.IGNORECASE)
# The words that decline: "do not fit the ligand", "fit no ligand",
# "we haven't asked to fit the ligand", "skip ligand fitting", "avoid
# fitting the ligand", "ligand fitting isn't needed"
_DECLINES = re.compile(
  r"\b(?:"
  r"no|not|never|none|nothing|neither|nor|cannot|"
  # every word that ends in n't (don't, isn't, haven't), and the
  # same without the apostrophe (dont, isnt, havent)
  r"\w+n['\u2019]t|"
  r"(?:do|does|did|is|are|was|were|has|have|had|wo|would|should|could|"
  r"ca|must|need)nt|"
  r"without|instead of|rather than|except|"
  r"skip\w*|avoid\w*|omit\w*|exclud\w*|ignor\w*|refrain\w*|"
  r"forgo\w*|forego\w*|refus\w*|disabl\w*|postpon\w*|defer\w*|"
  r"delay\w*|hold off|"
  r"cancel\w*|unnecessary|needless"
  r")\b",
  re.IGNORECASE)
# Where the phrase of a request ends, if not with its sentence: what
# comes after is not about the request ("fit the ligand and do not
# run validation", "fit ATP, not ADP")
_PHRASE_END = re.compile(r",| and | then ", re.IGNORECASE)
# ... but "not just", "not only": more is asked for, nothing is
# declined ("do not just fit the ligand; refine too").  With a word
# of time after it ("not just yet", "not just now") it declines.
_NOT_JUST = re.compile(
  r"\b(?:not|(?:do|does|did)n['\u2019]t) (?:just|only|merely|simply)\b"
  r"(?! (?:yet|now|then|today|currently)\b)",
  re.IGNORECASE)


def _asks_to_fit_a_ligand(advice, directives=None):
  """True if the advice asks for a ligand to be fitted, and
  phenix.ligandfit is not on the skip list of the directives.

  A sentence asks for it if it has a fitting word with a ligand word
  at most three words after it, or names the fit (_FIT_REQUEST), and
  that request is not declined: no word that declines (_DECLINES)
  stands before it in the sentence, in it, or after it up to the next
  comma, "and" or "then".  One sentence that asks is enough ("Do not
  fit ADP. Fit ATP."), and in a sentence its first request decides
  ("Fit ATP, do not fit ADP" asks; "Do not fit ADP, fit ATP" does
  not).

  A ligand that is only mentioned is no request ("refine with ADP
  restraints", "the ligand is in limonene.pdb").  A declining word
  before a request declines it whatever the word belongs to ("refine
  without NCS and fit the ligand", "do not skip ligand fitting"):
  without a request the plan is the one it was before the files were
  looked into.  Not understood: a way of declining that uses none of
  the words ("hold off on fitting the ligand"), one that comes after
  the phrase of the request ("ligand fitting, I think, is not
  needed"), and a fit that is named as done ("ligand fitting was
  done").

  Args:
    advice: str (any case).
    directives: dict or None.

  Returns:
    bool
  """
  skipped = ((directives or {}).get("workflow_preferences") or {}).get(
    "skip_programs") or []
  if any(isinstance(p, str) and "ligandfit" in p.lower()
         for p in skipped):
    return False
  if not isinstance(advice, str):
    return False
  text = advice.replace("\r\n", "\n").replace("\r", "\n")
  for sentence in _SENTENCE_END.split(text):
    sentence = " ".join(sentence.split())
    sentence = " ".join(_NOT_JUST.sub(" ", sentence).split())
    # (the first request of the sentence: what declines it declines
    # every later one too)
    request = _FIT_REQUEST.search(sentence)
    if request is None:
      continue
    phrase_end = _PHRASE_END.search(sentence, request.end())
    end = phrase_end.start() if phrase_end else len(sentence)
    if not _DECLINES.search(sentence, 0, end):
      return True
  return False


# ── Plan customization ──────────────────────────────

def _customize_plan(plan, context, user_advice):
  """Customize the plan based on context.

  Adjusts resolution-dependent thresholds for
  intermediate resolutions not covered by the
  lowres/highres templates.

  Args:
    plan: StructurePlan (modified in place).
    context: dict from _build_context.
    user_advice: str.
  """
  resolution = context.get("resolution")
  if resolution is None:
    return

  # Intermediate resolution adjustments (1.5-3.0 Å
  # range, where standard templates apply but
  # thresholds can be tuned).
  if 2.5 <= resolution <= 3.0:
    # Slightly relaxed targets for 2.5-3.0 Å
    for stage in plan.stages:
      sc = stage.success_criteria
      if stage.id == "initial_refinement":
        if sc.get("r_free") == "<0.35":
          sc["r_free"] = "<0.37"
      elif stage.id == "final_refinement":
        if sc.get("r_free") == "<0.25":
          sc["r_free"] = "<0.27"


# ── Plan-to-directives translator (Step 2.4) ───────

def plan_to_directives(plan):
  """Convert current step to reactive agent directives.

  Thin wrapper around StructurePlan.to_directives().
  Exists as a module-level function so ai_agent.py
  can call it without importing StructurePlan.

  Args:
    plan: StructurePlan.

  Returns:
    dict compatible with the directives system.
    Empty dict if plan is None.
  """
  if plan is None:
    return {}
  try:
    return plan.to_directives()
  except Exception:
    return {}


# ── Strategy hash and advice_changed (Step 2.6) ────

def check_plan_revision(plan, session_data):
  """Check if the plan has changed since last stored.

  Compares the plan's current hash against the one
  stored in session_data. If different, updates the
  stored hash and sets advice_changed=True.

  Args:
    plan: StructurePlan.
    session_data: dict (session.data), modified in
      place.

  Returns:
    True if the plan changed, False otherwise.
  """
  if plan is None or not isinstance(
    session_data, dict
  ):
    return False
  try:
    new_hash = plan.compute_hash()
    old_hash = plan.strategy_hash
    if new_hash != old_hash:
      plan.strategy_hash = new_hash
      session_data["advice_changed"] = True
      logger.debug(
        "Plan hash changed: %s -> %s",
        old_hash, new_hash,
      )
      return True
    return False
  except Exception:
    return False


# ── Plan repair (Step 2.5) ──────────────────────────

def repair_plan(plan, user_directives):
  """Repair the plan when user directives conflict.

  Checks if any user skip_programs conflict with
  stages that provide essential data. Applies repair
  rules from the template's if_skipped definitions.

  Args:
    plan: StructurePlan.
    user_directives: dict, user's extracted directives.

  Returns:
    list of repair/warning messages (strings).
    Empty list if no conflicts.

  Never raises.
  """
  if plan is None or not user_directives:
    return []
  try:
    return _repair_plan_inner(
      plan, user_directives
    )
  except Exception:
    logger.debug(
      "repair_plan failed", exc_info=True,
    )
    return []


def _repair_plan_inner(plan, user_directives):
  """Inner plan repair. May raise."""
  messages = []
  ud_wf = user_directives.get(
    "workflow_preferences", {}
  )
  skip_progs = ud_wf.get("skip_programs", [])
  if not skip_progs:
    return messages

  for stage in plan.stages:
    if not stage.provides:
      continue
    # Check if any skip_programs match this phase
    phase_progs = set(stage.programs)
    skipped = phase_progs & set(skip_progs)
    if not skipped:
      continue
    # This phase's programs are being skipped
    prog_str = ", ".join(sorted(skipped))
    if stage.if_skipped:
      # Apply repair rules
      for provided, repair in stage.if_skipped.items():
        messages.append(
          "[Plan Repair] User skips %s. "
          "Substituting: %s"
          % (prog_str, repair)
        )
    else:
      # No repair available — warning only
      provides_str = ", ".join(stage.provides)
      messages.append(
        "[Plan Conflict] User skips %s, but "
        "the plan requires it for %s. "
        "Proceeding without — downstream "
        "decisions may be affected."
        % (prog_str, provides_str)
      )
  return messages


# ── Resume reopen (v119.H15 Item 2) ─────────────────

def reopen_stages_for_directives(plan, directives,
                                 structure_model=None):
  """Reopen plan stages whose strategy is contradicted
  by new directives provided on resume.

  Tom's bromodomain session (run 135 → 144) exposed a
  gap on resume: when the user provided new advice
  ("refine the protein-ligand complex with generating
  r-free flags"), the directives were re-extracted
  correctly, but the per-stage statuses (corrupted by
  the H15 Item 1 bug — every stage stamped COMPLETE)
  were not re-evaluated.  Result: gate immediately
  re-fired "all stages complete" and the LLM picked
  polder.

  This function targets the LATEST completed stage
  whose `programs` contains a program named in
  directives.program_settings AND whose recorded
  strategy/result_metrics don't already honor the new
  directive.  That stage is reopened (status → PENDING,
  cycles_used → 0, runtime fields cleared).  Earlier
  stages with the same program are NOT reopened — their
  output isn't invalidated by a contract change that
  only affects the FINAL refinement, for example.

  This is a deliberate departure from the broader
  "reopen everything matching" rule the H15 plan
  considered: Gemini's review pointed out that the
  broader rule wipes out legitimate intermediate work
  in any non-trivial multi-stage pipeline.  Targeted
  single-stage reopen keeps blast radius O(1).

  The function does NOT cascade-reset stages AFTER the
  reopened one.  Pre-H15 retreat_to() did that; here,
  stages downstream of the reopened one will simply
  re-evaluate naturally on the next cycle and the
  catch-up logic in record_stage_cycle (now strict per
  H15 Item 1) handles any remaining sequencing.

  Args:
    plan: StructurePlan.  Mutated in place.
    directives: dict with optional "program_settings"
      key (the standard extracted-directives shape).
    structure_model: optional, reserved for future
      contract-matching extensions (e.g. comparing
      directives against actual recorded result_metrics).
      Currently unused — Rule 3 from the original H15
      plan was dropped per Gemini critique.

  Returns:
    list of stage ids that were reopened (for logging).
    Empty list if no reopens needed.

  Never raises.
  """
  if plan is None or not isinstance(directives, dict):
    return []
  try:
    return _reopen_stages_inner(plan, directives)
  except Exception:
    logger.debug(
      "reopen_stages_for_directives failed",
      exc_info=True,
    )
    return []


def _reopen_stages_inner(plan, directives):
  """Inner reopen logic.  May raise."""
  try:
    try:
      from libtbx.langchain.knowledge.plan_schema \
        import STAGE_PENDING, STAGE_COMPLETE
    except ImportError:
      from knowledge.plan_schema import (
        STAGE_PENDING, STAGE_COMPLETE,
      )
  except ImportError:
    # plan_schema unavailable — caller will degrade
    # gracefully via empty list.
    return []

  ps = directives.get("program_settings", {}) or {}
  # Pull program names from directives.  We accept BOTH
  # full names ("phenix.refine") and bare names
  # ("refine"); _program_matches_phase handles variant
  # matching downstream.  Skip the "default" key — it
  # applies to every program, not a specific one.
  target_progs = set()
  for prog_key in ps.keys():
    if prog_key and prog_key != "default":
      target_progs.add(prog_key)
  if not target_progs:
    return []

  reopened = []
  # For each target program, find the LATEST completed
  # stage that contains it, and reopen ONLY that one.
  # "Latest" = highest index, since stages execute in
  # plan order.  Targeted reopen avoids the cascade
  # problem Gemini flagged.
  for prog in target_progs:
    target_idx = None
    for i in range(len(plan.stages) - 1, -1, -1):
      s = plan.stages[i]
      if s.status != STAGE_COMPLETE:
        continue
      if not s.programs:
        continue
      # Use program-matching helper if available
      try:
        try:
          from libtbx.langchain.knowledge.plan_schema \
            import _program_matches_phase
        except ImportError:
          from knowledge.plan_schema import (
            _program_matches_phase,
          )
        if _program_matches_phase(prog, s.programs):
          target_idx = i
          break
      except ImportError:
        # Fallback: exact match
        if prog in s.programs:
          target_idx = i
          break
    if target_idx is None:
      continue
    # Reopen the target stage in place.  Reset runtime
    # state to mirror retreat_to() semantics (cycles_used
    # → 0, runtime fields cleared, failure_reason
    # cleared if previously set by H15 Item 1).
    target = plan.stages[target_idx]
    target.status = STAGE_PENDING
    target.cycles_used = 0
    target.start_cycle = None
    target.end_cycle = None
    target.result_metrics = {}
    target.failure_reason = None
    target.entered_via = None
    reopened.append(target.id)
    # Adjust current_stage_index: if it's PAST the
    # reopened stage, pull it back so the next gate
    # eval sees the reopened stage as the current
    # active one (after mark_stage_started).
    if plan.current_stage_index > target_idx:
      plan.current_stage_index = target_idx

  return reopened
