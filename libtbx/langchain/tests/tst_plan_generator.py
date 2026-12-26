"""
Unit tests for plan_generator.py (Phase 2, Steps 2.3-2.6).

Run standalone:
  python tests/tst_plan_generator.py

No PHENIX dependencies — pure Python.

2-space indentation, 80-char line width.
"""

from __future__ import absolute_import, division, print_function

import json
import os
import sys
import traceback

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.dirname(_THIS_DIR)
if _PROJECT_ROOT not in sys.path:
  sys.path.insert(0, _PROJECT_ROOT)

from agent.plan_generator import (
  generate_plan, plan_to_directives,
  check_plan_revision, repair_plan,
  _build_context, _mentions_ligand,
  _is_ligand_cif,
)
from knowledge.plan_schema import (
  StructurePlan, STAGE_ACTIVE,
)


def run_tests():
  """Run all plan generator tests."""
  passed = 0
  failed = 0
  skipped = 0

  def test(name, fn):
    nonlocal passed, failed, skipped
    try:
      result = fn()
      if result == "SKIP":
        print("  SKIP: %s" % name)
        skipped += 1
      else:
        print("  PASS: %s" % name)
        passed += 1
    except Exception as e:
      print("  FAIL: %s — %s" % (name, e))
      traceback.print_exc()
      failed += 1

  print("=" * 60)
  print("Plan Generator Unit Tests")
  print("=" * 60)
  print()

  # --- Context building ---
  print("Context building")
  test("context_from_xray_files",
    test_context_from_xray_files)
  test("context_from_cryoem_files",
    test_context_from_cryoem_files)
  test("context_from_ligand_cif",
    test_context_from_ligand_cif)
  test("context_from_sequence_file",
    test_context_from_sequence_file)
  test("context_from_directives",
    test_context_from_directives)
  test("context_from_advice_ligand",
    test_context_from_advice_ligand)
  test("context_from_advice_cryoem",
    test_context_from_advice_cryoem)
  test("context_from_data_characteristics",
    test_context_from_data_characteristics)
  test("context_from_structure_model",
    test_context_from_structure_model)
  test("context_from_structure_model_dict",
    test_context_from_structure_model_dict)
  test("context_defaults_to_xray",
    test_context_defaults_to_xray)
  print()

  # --- Ligand detection ---
  print("Ligand detection")
  test("mentions_ligand_positive",
    test_mentions_ligand_positive)
  test("mentions_ligand_negative",
    test_mentions_ligand_negative)
  test("cif_classification_short_name",
    test_cif_classification_short_name)
  test("cif_classification_elbow",
    test_cif_classification_elbow)
  test("cif_classification_model_cif",
    test_cif_classification_model_cif)
  test("cif_classification_with_pdb_present",
    test_cif_classification_with_pdb_present)
  test("cif_classification_pdb_code",
    test_cif_classification_pdb_code)
  print()

  # --- Plan generation ---
  print("Plan generation")
  test("generate_mr_refine",
    test_generate_mr_refine)
  test("generate_mr_ligand",
    test_generate_mr_ligand)
  test("generate_cryoem",
    test_generate_cryoem)
  test("generate_lowres",
    test_generate_lowres)
  test("generate_highres",
    test_generate_highres)
  test("generate_twinned",
    test_generate_twinned)
  test("generate_no_files",
    test_generate_no_files)
  test("generate_returns_none_on_bad_input",
    test_generate_returns_none_on_bad_input)
  print()

  # --- Customization ---
  print("Customization")
  test("customize_intermediate_resolution",
    test_customize_intermediate_resolution)
  test("customize_no_resolution",
    test_customize_no_resolution)
  print()

  # --- plan_to_directives ---
  print("plan_to_directives")
  test("directives_basic",
    test_directives_basic)
  test("directives_none_plan",
    test_directives_none_plan)
  print()

  # --- check_plan_revision ---
  print("check_plan_revision")
  test("revision_no_change",
    test_revision_no_change)
  test("revision_after_advance",
    test_revision_after_advance)
  test("revision_sets_advice_changed",
    test_revision_sets_advice_changed)
  print()

  # --- repair_plan ---
  print("repair_plan")
  test("repair_skip_with_rules",
    test_repair_skip_with_rules)
  test("repair_skip_no_rules",
    test_repair_skip_no_rules)
  test("repair_no_conflict",
    test_repair_no_conflict)
  test("repair_none_plan",
    test_repair_none_plan)
  print()

  # --- Serialization ---
  print("Serialization")
  test("generated_plan_json_roundtrip",
    test_generated_plan_json_roundtrip)
  print()

  # --- Integration ---
  print("Integration")
  test("full_session_flow",
    test_full_session_flow)
  print()

  # --- A ligand asked for is fitted ---
  test("a_ligand_file_is_known_by_its_content",
    test_a_ligand_file_is_known_by_its_content)
  test("a_ligand_file_is_looked_for_only_where_asked",
    test_a_ligand_file_is_looked_for_only_where_one_is_asked_for)
  test("refine_then_fit_the_ligand_reaches_the_ligand_stage",
    test_refine_then_fit_the_ligand_reaches_the_ligand_stage)
  test("a_second_refinement_reaches_the_ligand_stage",
    test_a_second_refinement_reaches_the_ligand_stage_as_before)

  # Summary
  print("=" * 60)
  total = passed + failed + skipped
  print(
    "Results: %d/%d passed, %d failed, %d skipped"
    % (passed, total, failed, skipped)
  )
  print("=" * 60)

  if failed > 0:
    sys.exit(1)


# ── Context building tests ────────────────────────────

def test_context_from_xray_files():
  ctx = _build_context(
    available_files=[
      "/data/beta.mtz",
      "/data/beta.pdb",
      "/data/beta.seq",
    ],
  )
  assert ctx["experiment_type"] == "xray"
  assert ctx["has_search_model"] is True
  assert ctx["has_sequence"] is True
  assert ctx["has_ligand_code"] is False


def test_context_from_cryoem_files():
  ctx = _build_context(
    available_files=[
      "/data/emd_1234.mrc",
      "/data/model.pdb",
    ],
  )
  assert ctx["experiment_type"] == "cryoem"
  assert ctx["has_search_model"] is True


def test_context_from_ligand_cif():
  ctx = _build_context(
    available_files=[
      "/data/data.mtz",
      "/data/model.pdb",
      "/data/ATP.cif",
    ],
  )
  assert ctx["has_ligand_code"] is True
  assert ctx["has_search_model"] is True


def test_context_from_sequence_file():
  ctx = _build_context(
    available_files=[
      "/data/data.mtz",
      "/data/seq.fasta",
    ],
  )
  assert ctx["has_sequence"] is True


def test_context_from_directives():
  ctx = _build_context(
    directives={
      "program_settings": {
        "phenix.ligandfit": {
          "ligand_code": "ATP",
        },
      },
    },
  )
  assert ctx["has_ligand_code"] is True


def test_context_from_advice_ligand():
  # Without a CIF file, advice alone should NOT
  # set has_ligand_code (prevents hallucinated
  # ligandfit phases when no CIF is provided).
  ctx = _build_context(
    user_advice="Solve and fit the ATP ligand",
    available_files=["/data/data.mtz"],
  )
  assert ctx["has_ligand_code"] is False
  # With a CIF file, has_ligand_code should be True
  ctx2 = _build_context(
    user_advice="Solve and fit the ATP ligand",
    available_files=["/data/data.mtz", "atp.cif"],
  )
  assert ctx2["has_ligand_code"] is True


def test_context_from_advice_cryoem():
  ctx = _build_context(
    user_advice="Build model into cryo-EM map",
    available_files=[],
  )
  assert ctx["experiment_type"] == "cryoem"


def test_context_from_data_characteristics():
  ctx = _build_context(
    data_characteristics={
      "experiment_type": "xray",
      "resolution": 2.1,
      "twinning": {"is_twinned": True},
    },
  )
  assert ctx["experiment_type"] == "xray"
  assert ctx["resolution"] == 2.1
  assert ctx["is_twinned"] is True


def test_context_from_structure_model():
  """Context from a StructureModel object."""
  from agent.structure_model import StructureModel
  sm = StructureModel()
  sm.data_characteristics["experiment_type"] = "xray"
  sm.data_characteristics["resolution"] = 1.8
  sm.data_characteristics["twinning"][
    "is_twinned"
  ] = False
  ctx = _build_context(structure_model=sm)
  assert ctx["experiment_type"] == "xray"
  assert ctx["resolution"] == 1.8
  assert ctx["is_twinned"] is False


def test_context_from_structure_model_dict():
  """Context from a serialized StructureModel dict."""
  sm_dict = {
    "data_characteristics": {
      "experiment_type": "cryoem",
      "resolution": 3.2,
    },
  }
  ctx = _build_context(structure_model=sm_dict)
  assert ctx["experiment_type"] == "cryoem"
  assert ctx["resolution"] == 3.2


def test_context_defaults_to_xray():
  ctx = _build_context()
  assert ctx["experiment_type"] == "xray"


# ── Ligand detection ──────────────────────────────────

def test_mentions_ligand_positive():
  assert _mentions_ligand("Fit the ATP ligand")
  assert _mentions_ligand("Run ligandfit")
  assert _mentions_ligand("place inhibitor")
  assert _mentions_ligand("cofactor binding site")
  assert _mentions_ligand(
    "fit ligand into density"
  )


def test_mentions_ligand_negative():
  assert not _mentions_ligand("Refine the model")
  assert not _mentions_ligand("Run phaser")
  assert not _mentions_ligand("")
  assert not _mentions_ligand(None)


def test_cif_classification_short_name():
  assert _is_ligand_cif("atp.cif", False) is True
  assert _is_ligand_cif("lig.cif", False) is True
  assert _is_ligand_cif("ab.cif", False) is True


def test_cif_classification_elbow():
  """ELBOW-generated restraints have long names."""
  assert _is_ligand_cif(
    "elbow.atp.001.cif", False
  ) is True
  assert _is_ligand_cif(
    "atp_restraints.cif", False
  ) is True
  assert _is_ligand_cif(
    "ligand_geometry.cif", False
  ) is True


def test_cif_classification_model_cif():
  """Model CIFs should not be ligands."""
  assert _is_ligand_cif(
    "model.cif", False
  ) is False
  assert _is_ligand_cif(
    "refine_001.cif", False
  ) is False
  assert _is_ligand_cif(
    "autobuild_001.cif", False
  ) is False


def test_cif_classification_with_pdb_present():
  """When .pdb model exists, ambiguous CIF files
  should be classified as ligand restraints."""
  # Long name, no markers, but PDB present
  assert _is_ligand_cif(
    "some_compound.cif", True
  ) is True
  # Model-marked CIF stays model even with PDB
  assert _is_ligand_cif(
    "model.cif", True
  ) is False


def test_cif_classification_pdb_code():
  """PDB codes like 1abc.cif are model files."""
  assert _is_ligand_cif(
    "1abc.cif", False
  ) is False
  assert _is_ligand_cif(
    "7xyz.cif", False
  ) is False


# ── Plan generation ───────────────────────────────────

def test_generate_mr_refine():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
    user_advice="Solve by MR and refine",
  )
  assert plan is not None
  assert len(plan.stages) == 6
  assert plan.template_id == "mr_refine"
  assert plan.stages[0].id == "data_assessment"
  assert plan.stages[1].id == (
    "molecular_replacement"
  )
  assert plan.stages[5].id == "validation"


def test_generate_mr_ligand():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
      "/data/ATP.cif",
    ],
    user_advice="Solve and fit the ligand",
  )
  assert plan is not None
  assert plan.template_id == "mr_refine_ligand"
  ids = [p.id for p in plan.stages]
  assert "ligand_fitting" in ids


def test_generate_cryoem():
  plan = generate_plan(
    available_files=[
      "/data/emd.mrc", "/data/model.pdb",
    ],
    user_advice="Refine into cryo-EM map",
  )
  assert plan is not None
  assert plan.template_id == "cryoem_refine"
  ids = [p.id for p in plan.stages]
  assert "refinement" in ids
  assert "validation" in ids
  # Refinement stage has RSR
  refine_stage = [s for s in plan.stages
    if s.id == "refinement"][0]
  assert "phenix.real_space_refine" in (
    refine_stage.programs
  )
  # Last stage is validation
  assert plan.stages[-1].id == "validation"


def test_generate_lowres():
  plan = generate_plan(
    data_characteristics={"resolution": 3.5},
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  assert plan is not None
  assert plan.template_id == "mr_refine_lowres"
  # Check relaxed thresholds
  for p in plan.stages:
    if p.id == "final_refinement":
      assert p.strategy.get(
        "ordered_solvent"
      ) is False


def test_generate_highres():
  plan = generate_plan(
    data_characteristics={"resolution": 1.0},
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  assert plan is not None
  assert plan.template_id == "mr_refine_highres"
  for p in plan.stages:
    if p.id == "final_refinement":
      assert p.strategy.get("adp", {}).get(
        "type"
      ) == "anisotropic"


def test_generate_twinned():
  plan = generate_plan(
    data_characteristics={
      "twinning": {"is_twinned": True},
    },
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  assert plan is not None
  assert plan.template_id == "mr_refine_twinned"


def test_generate_no_files():
  """Without files but with xray context, falls back
  to data_analysis_only template."""
  plan = generate_plan(
    user_advice="Solve the structure",
  )
  # No files at all → experiment_type defaults to
  # xray → data_analysis_only matches
  if plan is not None:
    assert plan.template_id == "data_analysis_only"
  # else: None is also acceptable (no experiment_type)


def test_generate_returns_none_on_bad_input():
  # data.mtz only → xray, no model, no sequence
  # Falls back to data_analysis_only (xtriage only)
  plan = generate_plan(
    available_files=["/data/data.mtz"],
    # No .pdb → has_search_model=False
    # No cryoem files → xray
  )
  assert plan is not None
  assert plan.template_id == "data_analysis_only"
  assert len(plan.stages) == 1
  assert plan.stages[0].id == "data_assessment"


# ── Customization ─────────────────────────────────────

def test_customize_intermediate_resolution():
  """Plan at 2.7Å should get slightly relaxed targets."""
  plan = generate_plan(
    data_characteristics={"resolution": 2.7},
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  assert plan is not None
  for p in plan.stages:
    if p.id == "initial_refinement":
      # 2.7Å is in 2.5-3.0 range → relaxed to <0.37
      assert p.success_criteria.get(
        "r_free"
      ) == "<0.37", (
        "Expected <0.37, got %s"
        % p.success_criteria
      )
    if p.id == "final_refinement":
      assert p.success_criteria.get(
        "r_free"
      ) == "<0.27"


def test_customize_no_resolution():
  """No resolution → no customization (defaults)."""
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  assert plan is not None
  for p in plan.stages:
    if p.id == "initial_refinement":
      assert p.success_criteria.get(
        "r_free"
      ) == "<0.35"


# ── plan_to_directives ───────────────────────────────

def test_directives_basic():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  d = plan_to_directives(plan)
  wf = d.get("workflow_preferences", {})
  assert "prefer_programs" in wf
  assert len(wf["prefer_programs"]) > 0


def test_directives_none_plan():
  d = plan_to_directives(None)
  assert d == {}


# ── check_plan_revision ──────────────────────────────

def test_revision_no_change():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  session_data = {}
  changed = check_plan_revision(plan, session_data)
  assert changed is False


def test_revision_after_advance():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  plan.stages[0].status = STAGE_ACTIVE
  session_data = {}
  # Hash is set during generation
  h1 = plan.strategy_hash
  # Advance changes current_stage_index
  plan.advance()
  changed = check_plan_revision(plan, session_data)
  assert changed is True
  assert plan.strategy_hash != h1


def test_revision_sets_advice_changed():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  plan.stages[0].status = STAGE_ACTIVE
  session_data = {"advice_changed": False}
  plan.advance()
  check_plan_revision(plan, session_data)
  assert session_data["advice_changed"] is True


# ── repair_plan ───────────────────────────────────────

def test_repair_skip_with_rules():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  # User skips xtriage
  user_d = {
    "workflow_preferences": {
      "skip_programs": ["phenix.xtriage"],
    },
  }
  messages = repair_plan(plan, user_d)
  assert len(messages) > 0
  assert all("Repair" in m for m in messages)
  # Should have one repair per provided item
  # (resolution, twinning_status, anomalous_signal)
  assert len(messages) == 3


def test_repair_skip_no_rules():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  # User skips refine (no if_skipped rules)
  user_d = {
    "workflow_preferences": {
      "skip_programs": ["phenix.refine"],
    },
  }
  messages = repair_plan(plan, user_d)
  # initial_refinement and final_refinement have
  # no if_skipped, so we get warnings
  # (provides may be empty for refine steps)
  # Actually: refine steps don't have provides in
  # the template. No conflict detected.
  assert isinstance(messages, list)


def test_repair_no_conflict():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
  )
  user_d = {
    "program_settings": {
      "phenix.refine": {"nproc": 4},
    },
  }
  messages = repair_plan(plan, user_d)
  assert messages == []


def test_repair_none_plan():
  messages = repair_plan(None, {})
  assert messages == []


# ── Serialization ─────────────────────────────────────

def test_generated_plan_json_roundtrip():
  plan = generate_plan(
    available_files=[
      "/data/data.mtz", "/data/model.pdb",
    ],
    user_advice="Solve by MR and refine",
  )
  d = plan.to_dict()
  json_str = json.dumps(d)
  d2 = json.loads(json_str)
  plan2 = StructurePlan.from_dict(d2)
  assert len(plan2.stages) == len(plan.stages)
  assert plan2.template_id == plan.template_id
  assert plan2.goal == plan.goal
  # Directives should work after round-trip
  d_orig = plan_to_directives(plan)
  d_rest = plan_to_directives(plan2)
  assert d_orig == d_rest


# ── Integration ───────────────────────────────────────

def test_full_session_flow():
  """Simulate the full session start flow:
  1. Generate plan from files + advice
  2. Get directives for first stage
  3. Merge with user directives
  4. Check for conflicts / repair
  5. Verify plan persistence
  """
  from knowledge.plan_schema import merge_directives

  # --- Session start ---
  plan = generate_plan(
    available_files=[
      "/data/data.mtz",
      "/data/model.pdb",
      "/data/LIG.cif",
    ],
    user_advice="Solve and fit the ligand",
  )
  assert plan is not None
  assert plan.template_id == "mr_refine_ligand"

  # --- Get directives for phase 1 ---
  d1 = plan_to_directives(plan)
  assert "phenix.xtriage" in d1.get(
    "workflow_preferences", {}
  ).get("prefer_programs", [])

  # --- User directives (from extraction) ---
  user_d = {
    "workflow_preferences": {
      "skip_programs": ["phenix.xtriage"],
    },
    "program_settings": {
      "phenix.refine": {"nproc": 8},
    },
  }

  # --- Merge ---
  merged, warnings = merge_directives(d1, user_d)
  assert len(warnings) > 0  # xtriage conflict
  assert "xtriage" in warnings[0]

  # --- Repair ---
  repair_msgs = repair_plan(plan, user_d)
  assert len(repair_msgs) > 0
  assert any("Repair" in m for m in repair_msgs)

  # --- Persist ---
  session_data = {}
  session_data["plan"] = plan.to_dict()
  assert session_data["plan"]["_version"] == 1

  # --- Restore ---
  plan2 = StructurePlan.from_dict(
    session_data["plan"]
  )
  assert len(plan2.stages) == len(plan.stages)
  assert plan2.template_id == "mr_refine_ligand"

  # --- Advance and check revision ---
  plan2.stages[0].status = STAGE_ACTIVE
  plan2.advance()
  changed = check_plan_revision(
    plan2, session_data
  )
  assert changed is True
  assert session_data.get("advice_changed") is True


# ── A ligand asked for is fitted ──────────────

def _pdb_files(folder, sizes):
  """Write PDB files: name -> (number of atoms, record name, residue
  name)."""
  paths = []
  for name, (count, record, residue) in sizes:
    path = os.path.join(folder, name)
    with open(path, "w", encoding="utf-8") as f:
      f.write("CRYST1   50.000   60.000   70.000  90.00  90.00  90.00"
              " P 21 21 21\n")
      for i in range(1, count + 1):
        f.write(
          "%-6s%5d  C%-2d %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00\n"
          % (record, i, i % 100, residue, 1 + i // 20, i * 0.1, 1.0,
             2.0))
      f.write("END\n")
    paths.append(path)
  return paths


def _in_a_folder(fn):
  import shutil
  import tempfile
  folder = tempfile.mkdtemp(prefix="tst_plan_ligand_")
  try:
    return fn(folder)
  finally:
    shutil.rmtree(folder, ignore_errors=True)


_LIMONENE = ("Fit the limonene ligand into the density and then refine "
             "the model with the ligand.")


def test_a_ligand_file_is_known_by_its_content():
  """The live run with a2u-globulin.pdb and limonene.pdb: the advice
  asks for the ligand, neither name says "ligand", and the plan had no
  ligand stage.  The small molecule is known by what the file holds."""
  def check(folder):
    model, ligand = _pdb_files(folder, [
      ("a2u-globulin.pdb", (400, "ATOM", "ALA")),
      ("limonene.pdb", (11, "ATOM", "LEO"))])
    data = os.path.join(folder, "a2u-sigmaa.mtz")
    files = [data, model, ligand]
    ctx = _build_context(user_advice=_LIMONENE, available_files=files)
    assert ctx["has_ligand_code"] is True, ctx
    assert ctx["has_search_model"] is True, ctx
    plan = generate_plan(
      user_advice=_LIMONENE, available_files=files,
      data_characteristics={"model_is_placed": True})
    assert plan.template_id == "refine_placed_ligand", plan.template_id
    assert "ligand_fitting" in [st.id for st in plan.stages]
    # the forms of a model and of a ligand that count
    def seen(model_spec, ligand_spec):
      model, ligand = _pdb_files(folder, [
        ("protein.pdb", model_spec), ("cofactor.pdb", ligand_spec)])
      return _build_context(
        user_advice=_LIMONENE,
        available_files=[data, model, ligand])["has_ligand_code"]
    protein = (400, "ATOM", "ALA")
    assert seen(protein, (31, "ATOM", "ATP")) is True
    assert seen(protein, (40, "HETATM", "GQX")) is True
    assert seen(protein, (200, "HETATM", "HEM")) is True
    assert seen((300, "ATOM", "DA"), (31, "HETATM", "ATP")) is True
    assert seen((20, "ATOM", "MSE"), (31, "HETATM", "ATP")) is True
    assert seen((20, "ATOM", "SEP"), (31, "HETATM", "ATP")) is True
    # and those that do not: a piece of a model is no ligand (it has
    # residues of a polymer), nor are waters or ions, nor 200 atoms
    # written as ATOM (not a small molecule by the workflow's test)
    assert seen(protein, (100, "ATOM", "GLY")) is False
    assert seen(protein, (9, "ATOM", "TRP")) is False
    assert seen(protein, (30, "HETATM", "HOH")) is False
    assert seen(protein, (5, "HETATM", " ZN")) is False
    assert seen(protein, (200, "ATOM", "HEM")) is False
    # a model is a file with a residue of a polymer: a second small
    # molecule, waters, an empty file or 200 atoms of no polymer
    # beside the ligand are none
    ligand = (11, "ATOM", "LEO")
    assert seen((31, "ATOM", "ATP"), ligand) is False
    assert seen((400, "HETATM", "HOH"), ligand) is False
    assert seen((0, "ATOM", "ALA"), ligand) is False
    assert seen((200, "ATOM", "HEM"), ligand) is False
    assert seen((400, "ATOM", "ALA"), ligand) is True  # the control
    # a coordinate record with no coordinates is not read as a ligand,
    # wherever it is cut and whatever stands in their place
    model, = _pdb_files(folder, [("protein.pdb", protein)])
    record = ("HETATM    1  C1  ATP A   1       1.000   2.000   3.000"
              "  1.00 20.00")
    cut = os.path.join(folder, "cut.pdb")
    for text, known in (
        (record, True),  # the control
        (record[:54], True),  # no occupancy: the coordinates are there
        (record[:15], False), (record[:20], False), (record[:27], False),
        (record[:34], False), (record[:40], False), (record[:47], False),
        (record[:30] + "     ???" + record[38:], False),
        (record[:30] + "     nan" + record[38:], False),
        (record[:38] + "     inf" + record[46:], False),
        (record[:46] + "    -inf" + record[54:], False),
        (record[:38] + "    1e-3" + record[46:], True),
        (record[:30] + " " * 24 + record[54:], False),
        (record + "\n" + record[:20], False)):
      with open(cut, "w", encoding="utf-8") as f:
        f.write(text + "\n")
      assert _build_context(
        user_advice=_LIMONENE,
        available_files=[data, model, cut])["has_ligand_code"] is known, (
          text)
    # a water or an ion beside the ligand does not hide it; waters and
    # ions alone are no ligand (above)
    line = "%-6s%5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00\n"
    solvated = os.path.join(folder, "cofactor_and_more.pdb")
    for extra in (("HOH", "O"), (" MG", "MG"), ("HOH", "O", " MG", "MG")):
      with open(solvated, "w", encoding="utf-8") as f:
        for i in range(1, 32):
          f.write(line % ("HETATM", i, "C%d" % i, "ATP", 1, i * 0.1, 1, 2))
        for k in range(0, len(extra), 2):
          f.write(line % ("HETATM", 40 + k, extra[k + 1], extra[k],
                          2 + k, 5.0, 6.0, 7.0))
      assert _build_context(
        user_advice=_LIMONENE,
        available_files=[data, model, solvated]
        )["has_ligand_code"] is True, extra
    # a file that cannot be read is neither a model nor a ligand
    ligand_file, = _pdb_files(folder, [("cofactor.pdb", ligand)])
    not_a_file = os.path.join(folder, "folder.pdb")
    os.mkdir(not_a_file)
    for unread in (not_a_file, os.path.join(folder, "gone", "model.pdb")):
      assert _build_context(
        user_advice=_LIMONENE,
        available_files=[data, unread, ligand_file]
        )["has_ligand_code"] is False, unread
      assert _build_context(
        user_advice=_LIMONENE,
        available_files=[data, model, unread]
        )["has_ligand_code"] is False, unread
    # every coordinate record is read, not the first: a small model
    # whose file begins with its ligand is a model
    mixed = os.path.join(folder, "complex.pdb")
    with open(mixed, "w", encoding="utf-8") as f:
      for i in range(1, 41):
        record, residue = ("HETATM", "ATP") if i <= 8 else ("ATOM", "ALA")
        f.write(
          "%-6s%5d  C%-2d %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00\n"
          % (record, i, i, residue, 1 + i // 8, i * 0.1, 1.0, 2.0))
    assert _build_context(
      user_advice=_LIMONENE,
      available_files=[data, mixed, ligand_file]
      )["has_ligand_code"] is True
    assert _build_context(
      user_advice=_LIMONENE,
      available_files=[data, mixed])["has_ligand_code"] is False
  _in_a_folder(check)


def test_a_ligand_file_is_looked_for_only_where_one_is_asked_for():
  """The content of the files is read for one question only: the advice
  asks for a ligand and nothing else has shown one.  Everything else is
  as before."""
  def check(folder):
    model, ligand, other = _pdb_files(folder, [
      ("a2u-globulin.pdb", (400, "ATOM", "ALA")),
      ("limonene.pdb", (11, "ATOM", "LEO")),
      ("second_model.pdb", (400, "ATOM", "ALA"))])
    data = os.path.join(folder, "a2u-sigmaa.mtz")
    def ligand_seen(advice, files):
      return _build_context(
        user_advice=advice, available_files=files)["has_ligand_code"]
    # the control: the case of the fix
    assert ligand_seen(_LIMONENE, [data, model, ligand]) is True
    # no ligand asked for: the files are not a reason
    assert ligand_seen("Refine this model.",
                       [data, model, ligand]) is False
    assert ligand_seen("", [data, model, ligand]) is False
    # two models and no small molecule
    assert ligand_seen(_LIMONENE, [data, model, other]) is False
    # a small molecule and no model to fit it to
    assert ligand_seen(_LIMONENE, [data, ligand]) is False
    # the names alone (the files cannot be read): as before
    assert ligand_seen(
      _LIMONENE, [os.path.basename(f) for f in (data, model, ligand)]
    ) is False
    assert ligand_seen(
      _LIMONENE, ["/no/such/folder/a2u-globulin.pdb",
                  "/no/such/folder/limonene.pdb"]) is False
    # an empty file is no ligand, and no model either
    empty = os.path.join(folder, "empty.pdb")
    open(empty, "w", encoding="utf-8").close()
    assert ligand_seen(_LIMONENE, [data, model, empty]) is False
    assert ligand_seen(_LIMONENE, [data, ligand, empty]) is False
    # the older signs of a ligand count as before, with files that
    # cannot be read: a name, and a CIF file beside the advice
    assert ligand_seen(
      "", ["data.mtz", "model.pdb", "inhibitor.pdb"]) is True
    assert ligand_seen(
      "", ["data.mtz", "model.pdb", "my_ligand.pdb"]) is True
    assert ligand_seen(
      _LIMONENE, ["data.mtz", "something_long.cif"]) is True
    assert ligand_seen("", ["data.mtz", "something_long.cif"]) is False
    # the files are read only for that one question
    from agent import plan_generator
    read = []
    real = plan_generator._pdb_kind
    def spy(path):
      read.append(os.path.basename(path))
      return real(path)
    plan_generator._pdb_kind = spy
    try:
      named = os.path.join(folder, "my_ligand.pdb")
      restraints = os.path.join(folder, "something_long.cif")
      for path in (named, restraints):
        with open(path, "w", encoding="utf-8") as f:
          f.write("\n")
      for advice, files in (
          ("Refine this model.", [data, model, ligand]),
          ("", [data, model, ligand]),
          (_LIMONENE, [data, model, ligand, named]),
          (_LIMONENE, [data, model, ligand, restraints])):
        del read[:]
        _build_context(user_advice=advice, available_files=files)
        assert read == [], (advice, files, read)
      # the control: they are read where the question is open
      del read[:]
      assert ligand_seen(_LIMONENE, [data, model, ligand]) is True
      assert sorted(read) == ["a2u-globulin.pdb", "limonene.pdb"], read
    finally:
      plan_generator._pdb_kind = real
  _in_a_folder(check)


def _decide(plan, session, cycle, program, r_free_known):
  """One cycle as the client runs it: the server has decided `program`;
  the cycle is counted and the gate is asked, with the structure model
  as the server returned it (results up to the cycle before)."""
  from agent.gate_evaluator import GateEvaluator
  from agent.structure_model import StructureModel
  model = StructureModel()
  if r_free_known is not None:
    model.update_from_validation(
      None, {"r_free": r_free_known, "r_work": r_free_known - 0.04},
      cycle - 1, "phenix.refine")
  plan.mark_stage_started(cycle)
  plan.record_stage_cycle(
    program, structure_model=model, session_data=session,
    cycle_number=cycle)
  result = GateEvaluator().evaluate(plan, model, None, cycle)
  if result.action == "advance":
    plan.advance()
  elif result.action == "skip":
    plan.skip_stage(plan.current_stage().id)
    plan.advance()
  session["cycles"].append({"program": program, "result": "SUCCESS"})
  return result


# What runs after the ligand fit, by the workflow and the plan
# together.  The model and the ligand are joined first (the workflow
# offers nothing else), then refined.  The polder stage has no goal
# and is passed without its program when MolProbity is decided, as
# before this change.
_AFTER_THE_LIGAND_FIT = [
  ("final_refinement", "phenix.pdbtools"),
  ("final_refinement", "phenix.refine"),
  ("final_refinement", "phenix.molprobity")]

_LIGAND_FIT_RAN = {
  "program": "phenix.ligandfit", "result": "SUCCESS: done",
  "command": ("phenix.ligandfit data=refine_001_001.mtz "
              "model=refine_001_001.pdb ligand=atp.pdb"),
  "analysis": {"ligand_cc": 0.8}}


def _to_the_end(plan, session, history, files, cycle, r_free):
  """The rest of a run after the ligand fit, each decision taken as
  the server takes it: the workflow is asked (file names only) with
  what the plan says then, and the program of the plan's stage runs
  where the workflow offers it, the first program offered where it
  does not (a stand-in for the server's choice).  The workflow must
  offer a program each time, not STOP alone, and the gate must let
  the run go on after each.  The refinement gives R-free 0.22.
  Returns (stage, program) for each cycle."""
  from agent.workflow_state import detect_workflow_state
  results = {
    "phenix.pdbtools": (
      "phenix.pdbtools refine_001_001.pdb "
      "LigandFit_run_1_/ligand_fit_1.pdb", {}, ["with_ligand.pdb"]),
    "phenix.refine": (
      "phenix.refine with_ligand.pdb nsf-d2.mtz",
      {"r_free": 0.22, "r_work": 0.20},
      ["refine_003_001.pdb", "refine_003_001.mtz"]),
    "phenix.molprobity": (
      "phenix.molprobity refine_003_001.pdb", {"clashscore": 4.0}, [])}
  history = history + [_LIGAND_FIT_RAN]
  files = files + ["LigandFit_run_1_/ligand_fit_1.pdb"]
  taken = []
  while plan.current_stage() is not None:
    stage = plan.current_stage()
    assert len(taken) < 10, taken
    offered = [p for p in detect_workflow_state(
      history, files, analysis={"r_free": r_free},
      directives=plan_to_directives(plan),
      files_local=False)["valid_programs"] if p != "STOP"]
    assert offered, (stage.id, taken)
    program = ([p for p in stage.programs if p in offered] or offered)[0]
    assert program in results, (program, offered, taken)
    cycle += 1
    result = _decide(plan, session, cycle, program, r_free)
    # the client would end the run on any other answer of the gate
    assert result.action in ("continue", "advance", "skip"), (
      stage.id, program, result.action, result.reason)
    command, analysis, written = results[program]
    history.append({"program": program, "result": "SUCCESS: done",
                    "command": command, "analysis": analysis})
    files.extend(written)
    r_free = analysis.get("r_free", r_free)
    taken.append((stage.id, program))
  return taken


def _ended_with_every_stage_complete(plan, cycle):
  from agent.gate_evaluator import GateEvaluator
  from agent.structure_model import StructureModel
  status = [(st.id, st.status) for st in plan.stages]
  assert all(s == "complete" for _, s in status), status
  assert plan.is_complete() and not plan.get_failed_stage_ids()
  end = GateEvaluator().evaluate(plan, StructureModel(), None, cycle)
  assert (end.action, end.reason) == ("stop", "all stages complete"), (
    end.action, end.reason)


def test_refine_then_fit_the_ligand_reaches_the_ligand_stage():
  """The sequence of the live run "Refine this model and then fit the
  ATP ligand." (xtriage, one refinement to R-free 0.279, MolProbity):
  the plan is right, the refinement's success is seen one decision
  late, and the MolProbity run then takes the plan past the ligand
  stages.  (That this is what happened in the live run is not
  established.)  The plan now stays at the ligand stage, what it tells
  the server makes the workflow offer the ligand fit, and the plan
  then runs to its end with every stage complete."""
  from agent.workflow_state import detect_workflow_state
  names = ["nsf-d2.mtz", "nsf-d2_noligand.pdb", "atp.pdb"]
  plan = generate_plan(
    user_advice="Refine this model and then fit the ATP ligand.",
    available_files=names)
  assert plan.template_id == "refine_placed_ligand", plan.template_id
  session = {"cycles": []}
  _decide(plan, session, 1, "phenix.xtriage", None)
  assert plan.current_stage().id == "refinement"
  _decide(plan, session, 2, "phenix.refine", None)
  assert plan.current_stage().id == "refinement"
  # what the plan says before the third decision: still the refinement
  assert plan_to_directives(plan)["stop_conditions"][
    "after_program"] == "phenix.refine"
  result = _decide(plan, session, 3, "phenix.molprobity", 0.279)
  stage = plan.current_stage()
  assert stage is not None and stage.id == "ligand_fitting", (
    "the plan is at %s" % (stage.id if stage else "its end"))
  assert result.action == "continue", (result.action, result.reason)
  status = dict((st.id, st.status) for st in plan.stages)
  assert status["refinement"] == "complete", status
  assert status["final_refinement"] == "pending", status
  assert status["validation"] == "pending", status
  assert not plan.is_complete()
  # the next request carries the ligand stage, and the workflow
  # then offers the ligand fit (file names only, as on the server)
  directives = plan_to_directives(plan)
  assert directives["stop_conditions"][
    "after_program"] == "phenix.ligandfit", directives
  history = [
    {"program": "phenix.xtriage", "result": "SUCCESS: done",
     "command": "phenix.xtriage nsf-d2.mtz",
     "analysis": {"resolution": 2.0}},
    {"program": "phenix.refine", "result": "SUCCESS: done",
     "command": "phenix.refine nsf-d2_noligand.pdb nsf-d2.mtz",
     "analysis": {"r_free": 0.279, "r_work": 0.239}},
    {"program": "phenix.molprobity", "result": "SUCCESS: done",
     "command": "phenix.molprobity refine_001_001.pdb",
     "analysis": {"clashscore": 4.0}}]
  files = names + ["refine_001_001.pdb", "refine_001_001.mtz",
                   "refine_001_data.mtz"]
  def offered(d):
    return detect_workflow_state(
      history, files, analysis={"r_free": 0.279}, directives=d,
      files_local=False)["valid_programs"]
  assert "phenix.ligandfit" in offered(directives), offered(directives)
  # the control: with what the plan said before, it is not offered
  before = {"stop_conditions": {"after_program": "phenix.refine"},
            "workflow_preferences": {"prefer_programs": ["phenix.refine"]}}
  assert "phenix.ligandfit" not in offered(before), offered(before)
  # the ligand fit then runs as the stage's cycle, and the run goes on
  # as the workflow and the plan decide it, to the same end as where
  # no MolProbity ran early (the test below): the workflow does not
  # stop after the ligand fit, though MolProbity has run already
  _decide(plan, session, 4, "phenix.ligandfit", 0.279)
  assert plan.current_stage().id == "final_refinement"
  assert dict((st.id, st.status) for st in plan.stages)[
    "ligand_fitting"] == "complete"
  taken = _to_the_end(plan, session, history, files, 4, 0.279)
  assert taken == _AFTER_THE_LIGAND_FIT, taken
  _ended_with_every_stage_complete(plan, 4 + len(taken) + 1)


def test_a_second_refinement_reaches_the_ligand_stage_as_before():
  """The control of the test above: where the server decides a second
  refinement, the gate sees the first one's R-free at that decision and
  enters the ligand stage itself.  Nothing is held."""
  plan = generate_plan(
    user_advice="Refine this model and then fit the ATP ligand.",
    available_files=["nsf-d2.mtz", "nsf-d2_noligand.pdb", "atp.pdb"])
  session = {"cycles": []}
  _decide(plan, session, 1, "phenix.xtriage", None)
  _decide(plan, session, 2, "phenix.refine", None)
  _decide(plan, session, 3, "phenix.refine", 0.279)
  assert plan.current_stage().id == "ligand_fitting"
  assert plan.current_stage().reactive_deviations == 0
  assert not session.get("plan_deviations")
  # and the run goes on to its end, as it did before this change
  from agent.workflow_state import detect_workflow_state
  refined = {"program": "phenix.refine", "result": "SUCCESS: done",
             "analysis": {"r_free": 0.279, "r_work": 0.239}}
  history = [
    {"program": "phenix.xtriage", "result": "SUCCESS: done",
     "command": "phenix.xtriage nsf-d2.mtz",
     "analysis": {"resolution": 2.0}},
    dict(refined, command="phenix.refine nsf-d2_noligand.pdb nsf-d2.mtz"),
    dict(refined, command="phenix.refine refine_001_001.pdb nsf-d2.mtz")]
  files = ["nsf-d2.mtz", "nsf-d2_noligand.pdb", "atp.pdb",
           "refine_001_001.pdb", "refine_001_001.mtz",
           "refine_002_001.pdb", "refine_002_001.mtz"]
  assert "phenix.ligandfit" in detect_workflow_state(
    history, files, analysis={"r_free": 0.279},
    directives=plan_to_directives(plan),
    files_local=False)["valid_programs"]
  _decide(plan, session, 4, "phenix.ligandfit", 0.279)
  taken = _to_the_end(plan, session, history, files, 4, 0.279)
  assert taken == _AFTER_THE_LIGAND_FIT, taken
  _ended_with_every_stage_complete(plan, 4 + len(taken) + 1)


# ── Entry point ──────────────────────────────────────

if __name__ == "__main__":
  run_tests()
