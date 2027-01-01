"""
Tests for directive_extractor module.

These tests verify that directives are correctly extracted from user advice
and properly validated.

Run with: python tests/tst_directive_extractor.py
"""

from __future__ import absolute_import, division, print_function

import sys
import os

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
    assert_equal, assert_not_equal, assert_true, assert_false, assert_in,
    assert_not_in, assert_none, assert_is_instance,
    run_tests_with_fail_fast
)

from agent.directive_extractor import (
    validate_directives,
    merge_directives,
    get_program_settings,
    check_stop_conditions,
    extract_directives_simple,
    _fix_program_name,
    format_directives_for_display,
    _normalize_unit_cell,
    _extract_crystal_symmetry_simple,
)


# =============================================================================
# VALIDATE DIRECTIVES TESTS
# =============================================================================

def test_validate_empty_input():
    """Empty input should return empty dict."""
    assert_equal(validate_directives(None), {})
    assert_equal(validate_directives({}), {})
    assert_equal(validate_directives("not a dict"), {})


def test_validate_valid_program_settings():
    """Valid program settings should be preserved."""
    input_directives = {
        "program_settings": {
            "phenix.refine": {"resolution": 2.5, "anisotropic_adp": True},
            "default": {"resolution": 3.0}
        }
    }
    result = validate_directives(input_directives)

    assert_in("program_settings", result)
    assert_equal(result["program_settings"]["phenix.refine"]["resolution"], 2.5)
    assert_equal(result["program_settings"]["phenix.refine"]["anisotropic_adp"], True)
    assert_equal(result["program_settings"]["default"]["resolution"], 3.0)


def test_validate_invalid_program_name_removed():
    """Invalid program names should be removed."""
    input_directives = {
        "program_settings": {
            "invalid_program": {"resolution": 2.5},
            "phenix.refine": {"resolution": 3.0}
        }
    }
    result = validate_directives(input_directives)

    assert_in("program_settings", result)
    assert_not_in("invalid_program", result["program_settings"])
    assert_in("phenix.refine", result["program_settings"])


def test_validate_fixable_program_name():
    """Fixable program names should be corrected."""
    input_directives = {
        "program_settings": {
            "refine": {"resolution": 2.5},
        }
    }
    result = validate_directives(input_directives)

    assert_in("program_settings", result)
    assert_in("phenix.refine", result["program_settings"])


def test_validate_valid_stop_conditions():
    """Valid stop conditions should be preserved."""
    input_directives = {
        "stop_conditions": {
            "after_cycle": 5,
            "r_free_target": 0.25,
            "skip_validation": True
        }
    }
    result = validate_directives(input_directives)

    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_cycle"], 5)
    assert_equal(result["stop_conditions"]["r_free_target"], 0.25)
    assert_true(result["stop_conditions"]["skip_validation"])


def test_validate_type_conversion():
    """String values should be converted to appropriate types."""
    input_directives = {
        "program_settings": {
            "default": {"resolution": "2.5"}  # String should become float
        },
        "stop_conditions": {
            "after_cycle": "3"  # String should become int
        }
    }
    result = validate_directives(input_directives)

    assert_equal(result["program_settings"]["default"]["resolution"], 2.5)
    assert_is_instance(result["program_settings"]["default"]["resolution"], float)
    assert_equal(result["stop_conditions"]["after_cycle"], 3)
    assert_is_instance(result["stop_conditions"]["after_cycle"], int)


def test_validate_workflow_preferences():
    """Workflow preferences should be preserved."""
    input_directives = {
        "workflow_preferences": {
            "skip_programs": ["phenix.autobuild"],
            "prefer_programs": ["phenix.refine"]
        }
    }
    result = validate_directives(input_directives)

    assert_in("workflow_preferences", result)
    assert_in("phenix.autobuild", result["workflow_preferences"]["skip_programs"])


def test_validate_file_preferences():
    """File preferences should be preserved."""
    input_directives = {
        "file_preferences": {
            "prefer_unmerged": True,
            "prefer_anomalous": True,
            "model": "my_model.pdb"
        }
    }
    result = validate_directives(input_directives)

    assert_in("file_preferences", result)
    assert_true(result["file_preferences"]["prefer_unmerged"])
    assert_true(result["file_preferences"]["prefer_anomalous"])
    assert_equal(result["file_preferences"]["model"], "my_model.pdb")


# =============================================================================
# MERGE DIRECTIVES TESTS
# =============================================================================

def test_merge_empty_base():
    """Merging into empty base should return new directives."""
    new = {"program_settings": {"phenix.refine": {"resolution": 2.5}}}
    result = merge_directives({}, new)

    assert_equal(result["program_settings"]["phenix.refine"]["resolution"], 2.5)


def test_merge_empty_new():
    """Merging empty new should return base unchanged."""
    base = {"program_settings": {"phenix.refine": {"resolution": 2.5}}}
    result = merge_directives(base, {})

    assert_equal(result["program_settings"]["phenix.refine"]["resolution"], 2.5)


def test_merge_override():
    """New directives should override base."""
    base = {"program_settings": {"phenix.refine": {"resolution": 2.5}}}
    new = {"program_settings": {"phenix.refine": {"resolution": 3.0}}}
    result = merge_directives(base, new)

    assert_equal(result["program_settings"]["phenix.refine"]["resolution"], 3.0)


def test_merge_addition():
    """New directives should add to base."""
    base = {"program_settings": {"phenix.refine": {"resolution": 2.5}}}
    new = {"program_settings": {"phenix.autosol": {"resolution": 3.0}}}
    result = merge_directives(base, new)

    assert_equal(result["program_settings"]["phenix.refine"]["resolution"], 2.5)
    assert_equal(result["program_settings"]["phenix.autosol"]["resolution"], 3.0)


def test_merge_deep():
    """Deep merging should preserve nested values."""
    base = {"program_settings": {"phenix.refine": {"resolution": 2.5, "cycles": 5}}}
    new = {"program_settings": {"phenix.refine": {"anisotropic_adp": True}}}
    result = merge_directives(base, new)

    assert_equal(result["program_settings"]["phenix.refine"]["resolution"], 2.5)
    assert_equal(result["program_settings"]["phenix.refine"]["cycles"], 5)
    assert_true(result["program_settings"]["phenix.refine"]["anisotropic_adp"])


# =============================================================================
# GET PROGRAM SETTINGS TESTS
# =============================================================================

def test_get_settings_specific_program():
    """Should return settings for specific program."""
    directives = {
        "program_settings": {
            "phenix.refine": {"resolution": 2.5, "cycles": 5}
        }
    }
    result = get_program_settings(directives, "phenix.refine")

    assert_equal(result["resolution"], 2.5)
    assert_equal(result["cycles"], 5)


def test_get_settings_default_fallback():
    """Should fall back to default settings."""
    directives = {
        "program_settings": {
            "default": {"resolution": 3.0}
        }
    }
    result = get_program_settings(directives, "phenix.refine")

    assert_equal(result["resolution"], 3.0)


def test_get_settings_merge_with_default():
    """Should merge program-specific with default."""
    directives = {
        "program_settings": {
            "default": {"resolution": 3.0, "cycles": 5},
            "phenix.refine": {"resolution": 2.5}
        }
    }
    result = get_program_settings(directives, "phenix.refine")

    assert_equal(result["resolution"], 2.5)  # From specific
    assert_equal(result["cycles"], 5)  # From default


def test_get_settings_empty():
    """Should return empty dict for missing program."""
    directives = {}
    result = get_program_settings(directives, "phenix.refine")

    assert_equal(result, {})


# =============================================================================
# CHECK STOP CONDITIONS TESTS
# =============================================================================

def test_stop_after_cycle():
    """Should stop after specified cycle."""
    directives = {"stop_conditions": {"after_cycle": 3}}

    should_stop, reason = check_stop_conditions(directives, cycle_number=3, last_program="phenix.refine")
    assert_true(should_stop)
    assert_in("3", reason)

    should_stop, reason = check_stop_conditions(directives, cycle_number=2, last_program="phenix.refine")
    assert_false(should_stop)


def test_stop_after_program():
    """after_program is NOT a hard stop (v112.78, Bug 7).

    It is now a minimum-run guarantee used by PLAN to suppress
    auto-stop.  The LLM decides when to actually stop.
    """
    directives = {"stop_conditions": {"after_program": "phenix.refine"}}

    # Matching program — should NOT trigger hard stop
    should_stop, reason = check_stop_conditions(
        directives, cycle_number=2, last_program="phenix.refine"
    )
    assert_false(should_stop)

    # Non-matching program — also no stop
    should_stop, reason = check_stop_conditions(
        directives, cycle_number=2, last_program="phenix.phaser"
    )
    assert_false(should_stop)


def test_stop_r_free_target():
    """Should stop when R-free target reached."""
    directives = {"stop_conditions": {"r_free_target": 0.25}}

    should_stop, reason = check_stop_conditions(
        directives, cycle_number=2, last_program="phenix.refine",
        metrics={"r_free": 0.24}
    )
    assert_true(should_stop)

    should_stop, reason = check_stop_conditions(
        directives, cycle_number=2, last_program="phenix.refine",
        metrics={"r_free": 0.30}
    )
    assert_false(should_stop)


def test_stop_no_conditions():
    """Should not stop if no conditions defined."""
    directives = {}
    should_stop, reason = check_stop_conditions(directives, cycle_number=10, last_program="phenix.refine")
    assert_false(should_stop)


def test_stop_skip_validation():
    """skip_validation should be readable but not trigger stop."""
    directives = {"stop_conditions": {"skip_validation": True}}
    should_stop, reason = check_stop_conditions(directives, cycle_number=1, last_program="phenix.refine")
    assert_false(should_stop)  # skip_validation alone doesn't stop


# =============================================================================
# FIX PROGRAM NAME TESTS
# =============================================================================

def test_fix_already_valid():
    """Already valid names should be unchanged."""
    assert_equal(_fix_program_name("phenix.refine"), "phenix.refine")
    assert_equal(_fix_program_name("phenix.autosol"), "phenix.autosol")


def test_fix_missing_prefix():
    """Missing phenix. prefix should be added."""
    assert_equal(_fix_program_name("refine"), "phenix.refine")
    assert_equal(_fix_program_name("autosol"), "phenix.autosol")


def test_fix_common_variations():
    """Common variations should be normalized."""
    assert_equal(_fix_program_name("auto_build"), "phenix.autobuild")
    assert_equal(_fix_program_name("autobuild"), "phenix.autobuild")


def test_fix_unknown_returns_none():
    """Unknown programs should return None."""
    assert_none(_fix_program_name("unknown_program"))
    assert_none(_fix_program_name("not_a_phenix_tool"))


def test_fix_map_sharpening_aliases():
    """Map sharpening aliases should be normalized."""
    assert_equal(_fix_program_name("map_sharpening"), "phenix.map_sharpening")
    assert_equal(_fix_program_name("sharpen_map"), "phenix.map_sharpening")
    assert_equal(_fix_program_name("auto_sharpen"), "phenix.map_sharpening")
    assert_equal(_fix_program_name("autosharpen"), "phenix.map_sharpening")


def test_fix_map_to_model_aliases():
    """Map to model aliases should be normalized."""
    assert_equal(_fix_program_name("map_to_model"), "phenix.map_to_model")
    assert_equal(_fix_program_name("maptomodel"), "phenix.map_to_model")
    assert_equal(_fix_program_name("build_model"), "phenix.map_to_model")
    assert_equal(_fix_program_name("buildmodel"), "phenix.map_to_model")


# =============================================================================
# EXTRACT DIRECTIVES SIMPLE TESTS
# =============================================================================

def test_extract_resolution():
    """Should extract resolution values."""
    result = extract_directives_simple("use resolution 2.5")
    assert_in("program_settings", result)
    assert_equal(result["program_settings"]["default"]["resolution"], 2.5)


def test_extract_resolution_angstrom():
    """Should extract resolution with Angstrom."""
    result = extract_directives_simple("resolution of 3.0 Angstrom")
    assert_in("program_settings", result)
    assert_equal(result["program_settings"]["default"]["resolution"], 3.0)


def test_extract_stop_after_refinement():
    """Should extract stop after refinement."""
    result = extract_directives_simple("stop after the first refinement")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.refine")


def test_extract_stop_after_cycle():
    """Should extract stop after cycle N."""
    result = extract_directives_simple("stop at cycle 4")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_cycle"], 4)


def test_extract_anisotropic():
    """Should extract anisotropic refinement directive."""
    result = extract_directives_simple("run anisotropic refinement")
    assert_in("program_settings", result)
    assert_true(result["program_settings"]["phenix.refine"]["anisotropic_adp"])


def test_extract_skip_validation():
    """Should extract skip validation directive."""
    result = extract_directives_simple("skip validation")
    assert_in("stop_conditions", result)
    assert_true(result["stop_conditions"]["skip_validation"])


def test_extract_multiple():
    """Should extract multiple directives."""
    result = extract_directives_simple("use resolution 2.5, stop at cycle 3")
    assert_in("program_settings", result)
    assert_in("stop_conditions", result)


def test_extract_empty():
    """Should return empty dict for non-directive text."""
    result = extract_directives_simple("just a regular message")
    assert_equal(result, {})


# =============================================================================
# FORMAT DIRECTIVES FOR DISPLAY TESTS
# =============================================================================

def test_format_empty():
    """Empty directives should return appropriate message."""
    result = format_directives_for_display({})
    assert_in("no", result.lower())


def test_format_with_settings():
    """Should format program settings."""
    directives = {
        "program_settings": {
            "phenix.refine": {"resolution": 2.5}
        }
    }
    result = format_directives_for_display(directives)
    assert_in("phenix.refine", result)
    assert_in("2.5", result)


def test_format_with_stop_conditions():
    """Should format stop conditions."""
    directives = {
        "stop_conditions": {"after_cycle": 3}
    }
    result = format_directives_for_display(directives)
    assert_in("stop", result.lower())


# =============================================================================
# AUTOSOL DIRECTIVES TESTS
# =============================================================================

def test_extract_atom_type_selenium():
    """Should extract selenium atom type."""
    result = extract_directives_simple("use selenium as the anomalous scatterer")
    assert_in("program_settings", result)
    assert_equal(result["program_settings"]["phenix.autosol"]["atom_type"], "Se")


def test_extract_atom_type_short():
    """Should extract short form atom type."""
    result = extract_directives_simple("Se-SAD experiment")
    assert_in("program_settings", result)
    assert_equal(result["program_settings"]["phenix.autosol"]["atom_type"], "Se")


def test_extract_atom_type_sulfur():
    """Should extract sulfur atom type."""
    result = extract_directives_simple("sulfur SAD phasing")
    assert_in("program_settings", result)
    assert_equal(result["program_settings"]["phenix.autosol"]["atom_type"], "S")


def test_extract_ncs():
    """Should extract NCS directive if pattern matched."""
    result = extract_directives_simple("use NCS for refinement")
    assert_is_instance(result, dict)


def test_extract_mrsad():
    """Should extract MR-SAD directive."""
    result = extract_directives_simple("run MR-SAD phasing")
    # MR-SAD triggers phaser
    assert_is_instance(result, dict)


# =============================================================================
# STOP CONDITION EDGE CASES
# =============================================================================

def test_stop_first_only():
    """'first' should mean max 1."""
    result = extract_directives_simple("stop after the first refinement")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"].get("max_refine_cycles"), 1)


def test_stop_program_normalization():
    """Program names in stop conditions should be normalized."""
    result = extract_directives_simple("stop after first refine")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.refine")


def test_stop_multiple_conditions():
    """Multiple stop conditions should all be captured."""
    directives = {
        "stop_conditions": {
            "after_cycle": 5,
            "r_free_target": 0.22
        }
    }
    # Cycle 5 reached but R-free not at target
    should_stop, reason = check_stop_conditions(
        directives, cycle_number=5, last_program="phenix.refine",
        metrics={"r_free": 0.30}
    )
    assert_true(should_stop)  # Cycle condition met


# =============================================================================
# FILE PREFERENCE TESTS
# =============================================================================

def test_extract_unmerged_preference():
    """Should extract preference for unmerged data."""
    result = extract_directives_simple("prefer unmerged data")
    assert_in("file_preferences", result)
    assert_true(result["file_preferences"]["prefer_unmerged"])


def test_extract_anomalous_preference():
    """Should extract preference for anomalous data."""
    result = extract_directives_simple("use anomalous data for phasing")
    assert_in("file_preferences", result)
    assert_true(result["file_preferences"]["prefer_anomalous"])


# =============================================================================
# WORKFLOW PREFERENCE TESTS
# =============================================================================

def test_extract_skip_autobuild():
    """Should extract skip autobuild preference."""
    result = extract_directives_simple("skip autobuild")
    assert_in("workflow_preferences", result)
    assert_in("phenix.autobuild", result["workflow_preferences"]["skip_programs"])


def test_extract_skip_ligandfit():
    """Should extract skip ligandfit preference."""
    result = extract_directives_simple("avoid ligandfit")
    assert_in("workflow_preferences", result)
    assert_in("phenix.ligandfit", result["workflow_preferences"]["skip_programs"])


def test_extract_prefer_program():
    """Should extract program preference if pattern matched."""
    result = extract_directives_simple("prefer phaser for molecular replacement")
    assert_is_instance(result, dict)


# =============================================================================
# COMPLEX EXTRACTION TESTS
# =============================================================================

def test_extract_complex_advice():
    """Should handle complex multi-directive advice."""
    advice = """
    Please use resolution 2.5 Angstrom for all programs.
    Stop after 3 cycles of refinement.
    Use anisotropic ADPs.
    """
    result = extract_directives_simple(advice)

    assert_in("program_settings", result)
    assert_equal(result["program_settings"]["default"]["resolution"], 2.5)
    # Stop conditions may or may not be extracted from this phrasing
    assert_is_instance(result, dict)


def test_extract_preserves_case():
    """Case should be handled appropriately."""
    result1 = extract_directives_simple("Run ANISOTROPIC refinement")
    result2 = extract_directives_simple("run anisotropic refinement")
    # Both should work
    assert_equal(
        result1.get("program_settings", {}).get("phenix.refine", {}).get("anisotropic_adp"),
        result2.get("program_settings", {}).get("phenix.refine", {}).get("anisotropic_adp")
    )


# =============================================================================
# POLDER EXTRACTION TESTS
# =============================================================================

def test_extract_polder():
    """Should extract polder map directive."""
    result = extract_directives_simple("calculate a polder map")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.polder")


def test_extract_omit_map():
    """Should map omit map to polder."""
    result = extract_directives_simple("generate omit map")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.polder")


# =============================================================================
# MAP SHARPENING TESTS
# =============================================================================

def test_extract_map_sharpening():
    """Should extract map sharpening directive."""
    result = extract_directives_simple("sharpen the map")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.map_sharpening")


def test_extract_auto_sharpen():
    """Should extract auto-sharpen directive."""
    result = extract_directives_simple("auto-sharpen the cryo-EM map")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.map_sharpening")


# =============================================================================
# MAP TO MODEL TESTS
# =============================================================================

def test_extract_map_to_model():
    """Should extract map_to_model directive with proper phrasing."""
    result = extract_directives_simple("Run MapToModel on the density")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.map_to_model")


def test_extract_maptomodel_camelcase():
    """Should detect MapToModel camelcase."""
    result = extract_directives_simple("Run MapToModel on the cryo-EM density.")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.map_to_model")


def test_map_to_model_program_name_fix():
    """Should normalize map_to_model variations."""
    assert_equal(_fix_program_name("map_to_model"), "phenix.map_to_model")
    assert_equal(_fix_program_name("maptomodel"), "phenix.map_to_model")
    assert_equal(_fix_program_name("MapToModel"), "phenix.map_to_model")


# =============================================================================
# LIGAND WORKFLOW CONFLICT TESTS (v72)
# =============================================================================

def test_ligand_workflow_clears_after_cycle():
    """after_cycle should be cleared when ligand constraint exists (v72 fix)."""
    # Simulate what happens when LLM incorrectly extracts "second refinement" as "cycle 2"
    input_directives = {
        "stop_conditions": {
            "after_cycle": 2  # Incorrect - user meant "second refinement", not "cycle 2"
        },
        "constraints": [
            "Fit ligand from lig.pdb after the first refinement"  # Ligand workflow
        ]
    }
    result = validate_directives(input_directives)

    # after_cycle should be cleared because ligand workflow needs ~8 cycles
    if "stop_conditions" in result:
        assert_not_in("after_cycle", result.get("stop_conditions", {}),
                     "after_cycle=2 should be cleared for ligand workflow")


def test_ligand_workflow_clears_after_program_refine():
    """after_program=phenix.refine should be cleared when ligand constraint exists."""
    input_directives = {
        "stop_conditions": {
            "after_program": "phenix.refine"
        },
        "constraints": [
            "Fit ligand from lig.pdb after the first refinement"
        ]
    }
    result = validate_directives(input_directives)

    if "stop_conditions" in result:
        assert_not_in("after_program", result.get("stop_conditions", {}),
                     "after_program=phenix.refine should be cleared for ligand workflow")


def test_ligand_workflow_allows_high_cycle():
    """after_cycle > 4 should NOT be cleared even with ligand constraint."""
    input_directives = {
        "stop_conditions": {
            "after_cycle": 10  # High enough for ligand workflow
        },
        "constraints": [
            "Fit ligand from lig.pdb after the first refinement"
        ]
    }
    result = validate_directives(input_directives)

    # after_cycle=10 should be preserved (high enough for ligand workflow)
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"].get("after_cycle"), 10,
                "after_cycle=10 should be preserved for ligand workflow")


def test_no_ligand_constraint_preserves_after_cycle():
    """after_cycle should be preserved when no ligand constraint exists."""
    input_directives = {
        "stop_conditions": {
            "after_cycle": 2
        },
        "constraints": [
            "Use one macro cycle for refinement"  # No ligand mention
        ]
    }
    result = validate_directives(input_directives)

    # after_cycle should be preserved without ligand constraint
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"].get("after_cycle"), 2,
                "after_cycle should be preserved without ligand constraint")


# =============================================================================
# MULTI-STEP WORKFLOW TESTS (prevent premature after_program stops)
# =============================================================================

def test_multi_step_cryoem_no_early_stop():
    """Multi-step cryo-EM pipeline should NOT set after_program for intermediate steps."""
    advice = ("Auto-sharpen the map. Extract the unique part of the map. "
              "Build a model into the unique part. "
              "Apply NCS to generate the full 24-mer complex.")
    result = extract_directives_simple(advice)
    stop_cond = result.get("stop_conditions", {})
    # Should NOT have after_program=phenix.map_symmetry or phenix.map_sharpening
    after_prog = stop_cond.get("after_program", "")
    assert_not_equal(after_prog, "phenix.map_symmetry",
                     "Multi-step workflow should not stop at map_symmetry")
    assert_not_equal(after_prog, "phenix.map_sharpening",
                     "Multi-step workflow should not stop at map_sharpening")


def test_multi_step_sharpen_then_build():
    """Sharpen map then build model should not stop after sharpening."""
    advice = "Sharpen the map, then build a model into the map"
    result = extract_directives_simple(advice)
    stop_cond = result.get("stop_conditions", {})
    after_prog = stop_cond.get("after_program", "")
    assert_not_equal(after_prog, "phenix.map_sharpening",
                     "Should not stop at sharpening when building is planned")


def test_multi_step_symmetry_then_build():
    """Find symmetry then build model should not stop after symmetry."""
    advice = "Determine symmetry of the map and build a model"
    result = extract_directives_simple(advice)
    stop_cond = result.get("stop_conditions", {})
    after_prog = stop_cond.get("after_program", "")
    assert_not_equal(after_prog, "phenix.map_symmetry",
                     "Should not stop at symmetry when building is planned")


def test_single_step_still_works():
    """Single-step 'sharpen the map' should still set after_program."""
    result = extract_directives_simple("sharpen the map")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.map_sharpening")


def test_single_step_symmetry_still_works():
    """Single-step 'find symmetry' should still set after_program."""
    result = extract_directives_simple("determine map symmetry")
    assert_in("stop_conditions", result)
    assert_equal(result["stop_conditions"]["after_program"], "phenix.map_symmetry")


# =============================================================================
# TEST RUNNER
# =============================================================================

def test_validate_clears_after_program_with_downstream_constraints():
    """validate_directives should clear after_program when constraints have downstream work.

    This catches the LLM extraction path (not just simple extraction).
    The exact user scenario: LLM sets after_program=phenix.map_symmetry but
    constraints say 'Build a model into the unique part'.
    """
    directives = {
        "stop_conditions": {
            "after_program": "phenix.map_symmetry",
            "skip_validation": True,
        },
        "constraints": [
            "Auto-sharpen the map",
            "Extract the unique part of the map",
            "Build a model into the unique part",
            "Apply NCS to generate the full 24-mer complex",
        ]
    }
    result = validate_directives(directives)
    stop_cond = result.get("stop_conditions", {})
    assert_not_in("after_program", stop_cond,
                  "after_program should be cleared when constraints describe downstream work")


def test_validate_preserves_after_program_without_downstream():
    """validate_directives should keep after_program when no downstream constraints exist."""
    directives = {
        "stop_conditions": {
            "after_program": "phenix.map_symmetry",
            "skip_validation": True,
        },
        "constraints": [
            "Use resolution 2.9",
        ]
    }
    result = validate_directives(directives)
    stop_cond = result.get("stop_conditions", {})
    assert_equal(stop_cond.get("after_program"), "phenix.map_symmetry",
                 "after_program should be preserved with no downstream constraints")


def test_validate_clears_sharpening_with_build_constraint():
    """after_program=map_sharpening should be cleared when constraints say to build."""
    directives = {
        "stop_conditions": {
            "after_program": "phenix.map_sharpening",
            "skip_validation": True,
        },
        "constraints": [
            "Sharpen the map",
            "Build a model into the density",
        ]
    }
    result = validate_directives(directives)
    stop_cond = result.get("stop_conditions", {})
    assert_not_in("after_program", stop_cond,
                  "after_program=map_sharpening should be cleared when build is planned")


# =============================================================================
# UNIT CELL / SPACE GROUP EXTRACTION TESTS
# =============================================================================

def test_normalize_unit_cell_parenthesised():
    """Parenthesised comma-separated tuple is normalised to space-separated string."""
    raw = "(116.097, 116.097, 44.175, 90, 90, 120)"
    result = _normalize_unit_cell(raw)
    assert_equal(result, "116.097 116.097 44.175 90 90 120")


def test_normalize_unit_cell_comma_separated():
    """Comma-separated without parens is normalised."""
    raw = "116.097, 116.097, 44.175, 90, 90, 120"
    result = _normalize_unit_cell(raw)
    assert_equal(result, "116.097 116.097 44.175 90 90 120")


def test_normalize_unit_cell_already_correct():
    """Already space-separated values pass through unchanged."""
    raw = "116.097 116.097 44.175 90 90 120"
    result = _normalize_unit_cell(raw)
    assert_equal(result, "116.097 116.097 44.175 90 90 120")


def test_normalize_unit_cell_integer_values():
    """Integer values (no decimal point) are also normalised."""
    raw = "(116, 116, 44, 90, 90, 120)"
    result = _normalize_unit_cell(raw)
    assert_equal(result, "116 116 44 90 90 120")


def test_normalize_unit_cell_too_few_numbers():
    """Fewer than 6 numbers returns None (invalid cell)."""
    result = _normalize_unit_cell("116.097 116.097 44.175")
    assert_equal(result, None)


def test_normalize_unit_cell_non_numeric():
    """Non-numeric content returns None."""
    result = _normalize_unit_cell("P 32 2 1")  # space group, not a cell
    assert_equal(result, None)


def test_validate_directives_normalises_unit_cell():
    """validate_directives normalises parenthesised unit_cell format."""
    raw = {
        "program_settings": {
            "default": {"unit_cell": "(116.097, 116.097, 44.175, 90, 90, 120)"}
        }
    }
    result = validate_directives(raw)
    uc = result["program_settings"]["default"]["unit_cell"]
    assert_equal(uc, "116.097 116.097 44.175 90 90 120",
                 "Parenthesised unit_cell must be normalised by validate_directives")


def test_validate_directives_drops_malformed_unit_cell():
    """validate_directives drops a unit_cell that doesn't have 6 numbers."""
    raw = {
        "program_settings": {
            "default": {"unit_cell": "116.097 116.097"}  # only 2 numbers
        }
    }
    result = validate_directives(raw)
    default = result.get("program_settings", {}).get("default", {})
    assert_not_in("unit_cell", default,
                  "Malformed unit_cell (< 6 numbers) must be dropped")


def test_validate_directives_keeps_space_group():
    """validate_directives keeps a valid space_group string."""
    raw = {
        "program_settings": {
            "default": {"space_group": "P 32 2 1"}
        }
    }
    result = validate_directives(raw)
    sg = result.get("program_settings", {}).get("default", {}).get("space_group")
    assert_equal(sg, "P 32 2 1")


def test_extract_crystal_symmetry_simple_parenthesised():
    """_extract_crystal_symmetry_simple extracts parenthesised unit cell from prose."""
    advice = ("The specified unit cell (116.097, 116.097, 44.175, 90, 90, 120) "
              "must be used for the procedure.")
    directives = {}
    _extract_crystal_symmetry_simple(advice, directives)
    uc = directives.get("program_settings", {}).get("default", {}).get("unit_cell")
    assert_equal(uc, "116.097 116.097 44.175 90 90 120",
                 "Parenthesised unit cell must be extracted and normalised")


def test_extract_crystal_symmetry_simple_space_group():
    """_extract_crystal_symmetry_simple extracts space group."""
    advice = "Use space group P 32 2 1 for refinement."
    directives = {}
    _extract_crystal_symmetry_simple(advice, directives)
    sg = directives.get("program_settings", {}).get("default", {}).get("space_group")
    assert_true(sg is not None and "P 32 2 1" in sg,
                "Space group must be extracted (got: %s)" % sg)


def test_extract_crystal_symmetry_simple_both():
    """_extract_crystal_symmetry_simple extracts unit cell and space group together."""
    advice = ("Unit cell: 50.0 60.0 70.0 90.0 90.0 90.0. "
              "Space group P 21 21 21.")
    directives = {}
    _extract_crystal_symmetry_simple(advice, directives)
    default = directives.get("program_settings", {}).get("default", {})
    assert_true("unit_cell" in default, "unit_cell must be extracted")
    assert_true("space_group" in default, "space_group must be extracted")
    assert_equal(default["unit_cell"], "50 60 70 90 90 90")


def _space_group_from_text(advice):
    """Space group that the rules-only extraction gives for the advice."""
    directives = extract_directives_simple(advice)
    return directives.get("program_settings", {}).get(
        "default", {}).get("space_group")


def test_extract_directives_simple_space_group_with_glide():
    """These symbols with '/' are kept as written (P21/c is not cut to P21);
    in these texts a '/' before other words ends the symbol, as before."""
    from cctbx import sgtbx
    for advice, expected, number in (
            ("refine in space group P21/c", "P21/c", 14),
            ("space group: C2/c", "C2/c", 15),
            ("space_group=C 2/c", "C 2/c", 15),
            ("space group P 1 21/c 1, refine", "P 1 21/c 1", 14),
            ("space group I 41/a", "I 41/a", 88),
            ("space group P1 / resolution 2 A", "P1", 1),
            ("space group P1 /resolution 2 A", "P1", 1),
            ("space group P1 /data to 2 A", "P1", 1),
            ("space group P1 /add hydrogens", "P1", 1),
            ("space group P1/data to 2 A", "P1", 1),
            # "add" is no mirror or glide plane
            ("space group P1/add hydrogens", "P1", 1),
            # blanks on one side of the '/', or several
            ("space group P21 /c", "P21 /c", 14),
            ("space group P21/ c, two copies", "P21/ c", 14),
            ("space group P 21  /  c", "P 21  /  c", 14),
            ("Space group: C 2 /m", "C 2 /m", 12),
            ("space group P4 /mmm", "P4 /mmm", 123),
            # blanks between some of the letters after the '/'
            ("space group P4/mm m", "P4/mm m", 123),
            ("space group P4/m mm", "P4/m mm", 123),
            ("space group I41/am d", "I41/am d", 141),
            ("space group P4/mmm", "P4/mmm", 123),
            ("space group C2/m", "C2/m", 12),
            ("space group P 42/n", "P 42/n", 86),
            ("space group P121/m1", "P121/m1", 11)):
        sg = _space_group_from_text(advice)
        assert_equal(sg, expected, "space group from %r" % advice)
        got_number = sgtbx.space_group_info(sg).type().number()
        assert_equal(got_number, number,
                     "space group number of %r from %r" % (sg, advice))
    # a symbol with '/' followed by a blank and another word than "and"
    # gives no space group (once: the symbol cut at the '/')
    assert_equal(
        _space_group_from_text("space group P21/c and resolution 2.0"),
        None, "symbol with '/' followed by words")
    # a symbol written with brackets is not read
    for advice in ("The space group is P2(1)2(1)2(1)",
                   "space group P2(1)/c", "space group is I4(1)/a",
                   "space group is P2(1)", "space group: P2(1)",
                   "space group P2(1), resolution 2.0",
                   "space group P4(3)", "space group is P6(5)"):
        assert_equal(_space_group_from_text(advice), None,
                     "space group from %r" % advice)
    # a note in brackets after the symbol does not remove it
    for advice, expected in (
            ("space group P212121 (No. 19)", "P212121"),
            ("space group P212121(19)", "P212121"),
            # a one-digit number after the symbol is no screw part
            ("space group P21(4)", "P21"),
            ("space group C2(5)", "C2"),
            ("space group P1(1)", "P1"),
            ("space group P-1(2)", "P-1"),
            ("space group P21 (monoclinic)", "P21")):
        assert_equal(_space_group_from_text(advice), expected,
                     "space group from %r" % advice)
    # the fall-back of the language-model path reads the same
    # (one reader: _space_group_in_text)
    from agent.directive_extractor import _apply_crystal_symmetry_fallback
    for advice, expected in (
            ("Solve in space group P2(1)2(1)2(1).", None),
            ("space group P2(1)/c, resolution 2.0", None),
            ("space group P21/c", "P21/c"),
            # one blank on each side of the '/'
            ("Space group: P 21 / c", "P 21 / c"),
            ("space group C 2 / m", "C 2 / m"),
            # blanks on one side of it (read as P21 and P4 before:
            # other space groups)
            ("space group P21 /c", "P21 /c"),
            ("space group P21/ c", "P21/ c"),
            ("space group P4 /mmm", "P4 /mmm"),
            ("space group P1/add hydrogens", "P1"),
            ("space group P1 /add hydrogens", "P1"),
            ("The space group is P 32 2 1.", "P 32 2 1"),
            ("space group P212121 (No. 19)", "P212121"),
            # "space groups": no symbol is read from the plural
            ("Try both space groups P41212 and P43212.", None),
            ("Check space groups C2 and P21", None),
            ("Space group: None", None)):
        filled = _apply_crystal_symmetry_fallback(
            {}, advice, lambda line: None)
        got = (filled.get("program_settings") or {}).get(
            "default", {}).get("space_group")
        assert_equal(got, expected, "fall-back, %r" % advice)


def _space_group_after_model(advice, reply):
    """Space group of extract_directives for the advice when the
    language model's answer is reply (a dict; no model is called)."""
    import json
    import agent.directive_extractor as extractor
    real_call = extractor._call_llm
    extractor._call_llm = (
        lambda prompt, provider, model, log: json.dumps(reply))
    try:
        directives = extractor.extract_directives(
            advice, log_func=lambda line: None)
    finally:
        extractor._call_llm = real_call
    return ((directives or {}).get("program_settings") or {}).get(
        "default", {}).get("space_group")


def test_words_after_a_space_group_leave_it_unread_as_before():
    """Words after a symbol, with no stop between, are no part of this
    change: the rules-only path gives no space group, and the fall-back
    of the language-model path stores the text as it stands, which the
    command builder then cuts.  (Reading the symbol before "and" was
    tried and left out: "P41212 and use its enantiomorph instead".)"""
    for advice in (
            "space group P212121 and refine the model",
            "space group P 21 21 21 and then run phaser",
            "space group P41212 and its enantiomorph are both possible",
            "space group P41212 and use its enantiomorph instead",
            "space group P212121 and the unit cell are incorrect",
            'space group P21 and use "C2" instead',
            "space group P21 and run_2 are both wrong",
            "space group P21 and refine, then try P1",
            "do not use space group P21 and refine",
            "space group P41212 or P43212",
            "space group P21 is wrong",
            "space group P1 for xtriage",
            "space group P212121 with 2 copies",
            "space group P212121 then refine",
            "space group P4 2 copies",
            "space group P21 and refine:R",
            # from a tutorial of the project
            "noting that the space group P2 with a 2-fold along the a-axis"):
        assert_equal(_space_group_from_text(advice), None,
                     "space group from %r" % advice)
    # with a stop after the symbol it is read, as before
    for advice, expected in (
            ("space group P212121, and refine the model", "P212121"),
            ("space group P212121. Refine the model", "P212121"),
            ("space group P212121; refine", "P212121")):
        assert_equal(_space_group_from_text(advice), expected,
                     "space group from %r" % advice)
    for advice, expected in (
            ("space group P212121 and refine the model",
             "P212121 and refine th"),
            ("Use space group P 32 2 1 for refinement.",
             "P 32 2 1 for refineme"),
            ("space group P41212 or P43212", "P41212 or P43212")):
        assert_equal(_space_group_after_model(advice, {}), expected,
                     "model path, %r" % advice)


def test_space_group_setting_is_kept():
    """A setting written onto a symbol belongs to it ("R3:R" was read
    as "R3", which is the hexagonal setting); any other ':' ends the
    symbol, as before."""
    from cctbx import sgtbx
    for advice, expected, setting in (
            ("space group R3:H", "R3:H", "R 3 :H"),
            ("space group R3:R", "R3:R", "R 3 :R"),
            # blanks before the ':' are not kept
            ("space group R 3 :H", "R 3:H", "R 3 :H"),
            ("space group R3 :R", "R3:R", "R 3 :R"),
            ("space group R3" + " " * 16 + ":R", "R3:R", "R 3 :R"),
            ("space group P 4  /  n" + " " * 9 + ":1", "P 4 / n:1",
             "P 4/n :1"),
            # a symbol that is as long as it may be is not lost when
            # its setting is added
            ("space group P4" + " " * 20 + "/n:2", "P4 /n:2", "P 4/n :2"),
            ("space group P4" + " " * 20 + "/n", "P4" + " " * 20 + "/n",
             "P 4/n :2"),
            ("space group r3:r", "r3:r", "R 3 :R"),
            ("space_group=R32:R", "R32:R", "R 3 2 :R"),
            ("space group R32:R, refine", "R32:R", "R 3 2 :R"),
            ("space group R3c:H", "R3c:H", "R 3 c :H"),
            ("space group R-3:R", "R-3:R", "R -3 :R"),
            ("The space group is R3:R.", "R3:R", "R 3 :R"),
            ("space group R3:R and refine", "R3:R", "R 3 :R"),
            ("space group R3:R and its cell", "R3:R", "R 3 :R"),
            ("space group P 4/n :1", "P 4/n:1", "P 4/n :1"),
            ("space group R3", "R3", "R 3 :H"),
            ("space group H3", "H3", "R 3 :H"),
            # no setting: the ':' ends the symbol, as before
            ("space group R3: R", "R3", "R 3 :H"),
            ("space group R3: R factor is high", "R3", "R 3 :H"),
            ("space group R3, not R32:R", "R3", "R 3 :H"),
            ("space group R3:Rfree is high", "R3", "R 3 :H"),
            ("space group R3:R2 is the file", "R3", "R 3 :H"),
            ("space group C2: R factor is high", "C2", "C 1 2 1"),
            ("space group P4: H atoms are riding", "P4", "P 4"),
            ("space group P1: refine", "P1", "P 1"),
            ("space group P21:Refine", "P21", "P 1 21 1"),
            ("space group P1:H", "P1", "P 1"),
            ("space group P2: see P2(1)", "P2", "P 1 2 1"),
            ("space group P21:2 copies", "P21", "P 1 21 1"),
            ("space group: P21", "P21", "P 1 21 1")):
        got = _space_group_from_text(advice)
        assert_equal(got, expected, "space group from %r" % advice)
        assert_equal(str(sgtbx.space_group_info(got)), setting,
                     "setting of %r from %r" % (got, advice))
    for advice in ("space group P: unspecified", "space group P:H",
                   "space group P2(1):H"):
        assert_equal(_space_group_from_text(advice), None,
                     "space group from %r" % advice)
    for advice, expected in (
            ("space group R3:R, refine", "R3:R"),
            ("space group R3:R and refine", "R3:R")):
        assert_equal(_space_group_after_model(advice, {}), expected,
                     "model path, %r" % advice)


def test_words_that_are_no_space_group_give_none():
    """Where no symbol follows the words "space group", the language-
    model path gets no space group ("not stated" and "determination"
    became the space group of the run), and says so in its log.  The
    rules-only path drops such words, as before."""
    from agent.directive_extractor import _apply_crystal_symmetry_fallback
    lines = []
    _apply_crystal_symmetry_fallback(
        {}, "The space group is not stated.", lines.append)
    assert_equal(
        [line for line in lines if "space_group" in line],
        ["DIRECTIVES: Regex fallback ignored space_group='not stated' "
         "(no space-group symbol at its start)"])
    # a placeholder is still named as one in the log, as before
    lines = []
    _apply_crystal_symmetry_fallback({}, "Space group: None", lines.append)
    assert_equal(
        [line for line in lines if "space_group" in line],
        ["DIRECTIVES: Regex fallback ignored space_group='None' "
         "(sentinel value, not a real space group)"])
    lines = []
    extract_directives_simple(
        "The space group is not stated.", log=lines.append)
    assert_equal(
        [line for line in lines if "space_group" in line],
        ["DIRECTIVES: Dropping invalid space_group value: 'not stated'"])
    for advice in (
            "The space group is not stated. Solve the structure.",
            "space group not stated",
            "Space group determination with xtriage",
            "the space group changed",
            "What could be the true space group if twinning has led to "
            "the wrong conclusion",
            "Enter an explicit Output space group under Output options",
            "space group and unit cell are in the file",
            "Space group: None"):
        filled = _apply_crystal_symmetry_fallback(
            {}, advice, lambda line: None)
        got = (filled.get("program_settings") or {}).get(
            "default", {}).get("space_group")
        assert_equal(got, None, "fall-back, %r" % advice)
        assert_equal(_space_group_from_text(advice), None,
                     "rules-only, %r" % advice)
    assert_equal(
        _space_group_after_model(
            "The space group is not stated. Solve the structure.",
            {"program_settings": {"default": {
                "space_group": "not stated"}}}),
        None, "model path, a model that answers 'not stated'")
    # a symbol cctbx does not know is passed on as before (the command
    # builder decides)
    for advice, expected in (
            ("space group P21 c", "P21 c"),
            ("space group P21 c: H atoms are riding", "P21 c"),
            ("space group P 21 21", "P 21 21")):
        filled = _apply_crystal_symmetry_fallback(
            {}, advice, lambda line: None)
        got = (filled.get("program_settings") or {}).get(
            "default", {}).get("space_group")
        assert_equal(got, expected, "fall-back, %r" % advice)


def test_space_group_without_cctbx_is_read_as_before():
    """Where cctbx cannot be asked, the reader gives what it gave
    before: the text up to the next stop, and no setting."""
    import agent.directive_extractor as extractor
    real_reads = extractor._cctbx_reads_space_group
    extractor._cctbx_reads_space_group = lambda symbol: None
    try:
        for advice, expected in (
                ("space group P212121 and refine the model",
                 "P212121 and refine th"),
                ("space group R3:R", "R3"),
                ("space group R 3 :H", "R 3"),
                ("space group R3:R and refine", "R3"),
                ("space group P: unspecified", None),
                ("space group not stated", "not stated"),
                ("space group and unit cell", "and unit cell"),
                ("space group P21/c", "P21/c"),
                ("space group P2(1)", None),
                ("The space group is P 32 2 1.", "P 32 2 1")):
            assert_equal(extractor._space_group_in_text(advice), expected,
                         "without cctbx, %r" % advice)
            filled = extractor._apply_crystal_symmetry_fallback(
                {}, advice, lambda line: None)
            assert_equal(
                (filled.get("program_settings") or {}).get(
                    "default", {}).get("space_group"),
                expected, "fall-back without cctbx, %r" % advice)
        # a placeholder is not stored, as before
        filled = extractor._apply_crystal_symmetry_fallback(
            {}, "Space group: None", lambda line: None)
        assert_equal(filled, {}, "fall-back without cctbx, a placeholder")
    finally:
        extractor._cctbx_reads_space_group = real_reads
    # the same where the import of cctbx itself fails
    import sys
    missing = object()
    real_cctbx = sys.modules.get("cctbx", missing)
    sys.modules["cctbx"] = None
    try:
        assert_equal(
            extractor._cctbx_reads_space_group("P 21 21 21"), None)
        assert_equal(extractor._space_group_in_text("space group R3:R"),
                     "R3")
        filled = extractor._apply_crystal_symmetry_fallback(
            {}, "space group not stated", lambda line: None)
        assert_equal(
            filled["program_settings"]["default"]["space_group"],
            "not stated", "fall-back with no cctbx to import")
    finally:
        if real_cctbx is missing:
            del sys.modules["cctbx"]
        else:
            sys.modules["cctbx"] = real_cctbx
    assert_equal(extractor._cctbx_reads_space_group("P 21 21 21"), True)
    assert_equal(extractor._cctbx_reads_space_group("P 21 21"), False)
    assert_equal(extractor._cctbx_reads_space_group("not stated"), False)


def test_extract_directives_simple_space_group_after_is():
    """'the space group is X' gives X (for these wordings)."""
    for advice, expected in (
            ("the space group is P 21 21 21", "P 21 21 21"),
            ("The space group is P4/mmm.", "P4/mmm"),
            ("space group of P212121", "P212121"),
            # a symbol that starts with I is not taken for the word 'is'
            ("space group I 2 2 2", "I 2 2 2")):
        sg = _space_group_from_text(advice)
        assert_equal(sg, expected, "space group from %r" % advice)


def test_extract_directives_simple_unit_cell_end_to_end():
    """
    extract_directives_simple must capture a unit cell from the kind of
    preprocessed advice the agent actually produces (as in the AIAgent_35 log).
    This is the end-to-end test for the nsf-d2 ligand case.
    """
    advice = (
        "5. **Special Instructions**:\n"
        "   - The ligand to be fit is from the file `atp.pdb`.\n"
        "   - The specified unit cell (116.097, 116.097, 44.175, 90, 90, 120) "
        "must be used for the procedure.\n"
        "6. **Stop Condition**: Stop after the ligand has been successfully placed "
        "and the resulting model has undergone one cycle of refinement.\n"
    )
    result = extract_directives_simple(advice)
    default = result.get("program_settings", {}).get("default", {})
    assert_true(
        "unit_cell" in default,
        "unit_cell must be extracted from preprocessed advice "
        "(got program_settings=%s)" % result.get("program_settings")
    )
    assert_equal(default["unit_cell"], "116.097 116.097 44.175 90 90 120",
                 "unit_cell must be normalised to space-separated string")


def test_unit_cell_in_valid_settings():
    """unit_cell and space_group must be in VALID_SETTINGS so validate_directives keeps them."""
    from agent.directive_extractor import VALID_SETTINGS
    assert_in("unit_cell", VALID_SETTINGS,
              "unit_cell must be in VALID_SETTINGS")
    assert_in("space_group", VALID_SETTINGS,
              "space_group must be in VALID_SETTINGS")
    assert_equal(VALID_SETTINGS["unit_cell"], str)
    assert_equal(VALID_SETTINGS["space_group"], str)

def _skips_and_stop(advice):
    """The skip list and the stop conditions the rules read."""
    result = extract_directives_simple(advice, raw_advice=advice)
    return (
        result.get("workflow_preferences", {}).get("skip_programs", []),
        result.get("stop_conditions", {}))


def test_a_denied_skip_of_the_validation_skips_nothing():
    """ "Never skip validation" does not ask to leave the validation
    out; "skip validation" does."""
    for advice in (
            "Never skip validation.",
            "Do not skip validation.",
            "Don't skip validation.",
            "We cannot skip validation.",
            "There is no need to skip validation.",
            "Do not skip the validation.",
            # (the stop after the one task of a text sets the skip)
            "Refine the model. Never skip validation.",
            "Run xtriage. Do not skip validation.",
            ):
        skips, stop = _skips_and_stop(advice)
        assert_true(not stop.get("skip_validation"), advice)
        assert_equal(skips, [], advice)
    # (the stop after the one task stays)
    skips, stop = _skips_and_stop("Refine the model. Never skip validation.")
    assert_equal(stop.get("after_program"), "phenix.refine")
    for advice in (
            "Skip validation.",
            "Refine the model, no validation.",
            "Don't validate.",
            "Do one refinement, skip validation",
            ):
        skips, stop = _skips_and_stop(advice)
        assert_true(stop.get("skip_validation") is True, advice)


def test_a_denied_stop_sets_no_stop():
    """ "Do not stop after xtriage" asks the agent to go on: no
    stop is set, and no limit of one refinement."""
    for advice in (
            "Do not stop after xtriage.",
            "Don't stop after refinement.",
            "Never stop after the first refinement.",
            "Do not stop after the first refinement, go on.",
            # (each word for one refinement that the stop rule reads)
            "Do not stop after one refinement.",
            "Do not stop after 1 refinement.",
            "Do not stop after a single refinement.",
            # (the "refine" inside the longer name is no task)
            "Do not stop after real space refine.",
            "Don't stop after real-space refinement.",
            ):
        skips, stop = _skips_and_stop(advice)
        for key in ("after_program", "stop_after_requested",
                    "max_refine_cycles"):
            assert_true(key not in stop, "%s: %s" % (advice, key))
    for advice, program in (
            ("Stop after xtriage.", "phenix.xtriage"),
            ("Stop after refinement.", "phenix.refine"),
            ("Please stop after the first refinement.",
             "phenix.refine"),
            ("Stop after phenix.refine, not real-space refinement.",
             "phenix.refine"),
            # (a text that names another program too, or says how a
            # program is to run, is read as before)
            ("Do not stop after sharpening the map, refine the model.",
             "phenix.refine"),
            ("Do not stop after fitting the ligand, refine the model.",
             "phenix.refine"),
            ("Refine only. Do not stop refinement early.",
             "phenix.refine"),
            ("Stop after autobuild. Do not stop autobuild early.",
             "phenix.autobuild"),
            ):
        skips, stop = _skips_and_stop(advice)
        assert_equal(stop.get("after_program"), program, advice)
        assert_true(stop.get("stop_after_requested") is True, advice)
    skips, stop = _skips_and_stop(
        "Please stop after the first refinement.")
    assert_equal(stop.get("max_refine_cycles"), 1)
    # a denial of another stop does not undo this one
    skips, stop = _skips_and_stop(
        "Do not stop early; stop after refinement.")
    assert_equal(stop, {"after_program": "phenix.refine",
                        "stop_after_requested": True,
                        "skip_validation": True})


def test_a_suggested_skip_or_stop_is_kept():
    """ "Why not skip validation?" and "why not stop after the first
    refinement?" suggest the skip or the stop: the "not" in them is
    no refusal, and the limit of one refinement stays."""
    for advice in (
            "Why not skip validation?",
            "Why not skip validation",
            "There is no reason not to skip validation.",
            # (the other endings of the word)
            "Why not skip validating?",
            "Why not skip validate?",
            ):
        skips, stop = _skips_and_stop(advice)
        assert_true(stop.get("skip_validation") is True, advice)
    skips, stop = _skips_and_stop("Why not stop after MR?")
    assert_equal(stop.get("after_program"), "phenix.phaser")
    # (reasons against the skip; a text that says more than the
    # suggestion is read as before: more words may take it back)
    for advice in (
            "Why not to skip validation.",
            "Why not even skip validation?",
            "Why not skip validation? Actually, do not skip validation.",
            "Why not skip validation? Actually, do not skip it.",
            "Why not skip validation; actually, do not skip it.",
            "Why not skip validation\nDo not skip it",
            "Why not skip validation, actually do not skip it.",
            "It is not true that there is no reason not to skip"
            " validation.",
            "I disagree that there is no reason not to skip"
            " validation.",
            '"Why not skip validation?" is bad advice.',
            "Ignore this suggestion:\nWhy not skip validation?",
            "Why not skip validation only if it has already been run?",
            "Why not skip validation as long as it has been run?",
            # (a longer word is not the validation)
            "Why not skip validationcryoem?",
            # (a known limit: a suggestion after other words is not
            # read as one)
            "Refine the model. Why not skip validation?",
            ):
        skips, stop = _skips_and_stop(advice)
        assert_true(not stop.get("skip_validation"), advice)
    skips, stop = _skips_and_stop(
        "Why not stop after the first refinement?")
    assert_equal(stop.get("max_refine_cycles"), 1)
    # (with more after it, and with a longer word, as before)
    for advice in (
            "Why not stop after the first refinement? Actually, do not"
            " stop there.",
            "Why not stop after refinements?"):
        skips, stop = _skips_and_stop(advice)
        assert_true("after_program" not in stop, advice)
        assert_true("max_refine_cycles" not in stop, advice)


def test_a_suggested_skip_is_kept_as_the_agent_hands_it_on():
    """The agent hands the user's words on under a heading
    (advice_preprocessor.combine_raw_advice): the suggestion is read
    there too, by the rules and beside the reply of a language
    model; with a README after it the text says more, and is read
    as before."""
    import json
    from agent import directive_extractor as _directive_extractor
    from agent.advice_preprocessor import combine_raw_advice
    for words in ("Why not skip validation?",
                  "There is no reason not to skip validation.",
                  "There's no reason not to skip validation.",
                  "Why not skip validation ?!"):
        skips, stop = _skips_and_stop(combine_raw_advice(words, None))
        assert_true(stop.get("skip_validation") is True, words)
    for words, readme in (
            ("Why not skip validation? Actually, do not skip it.", None),
            ("Ignore this suggestion:\nWhy not skip validation?", None),
            ("Why not skip validation?", "Solve the structure by MR.")):
        skips, stop = _skips_and_stop(combine_raw_advice(words, readme))
        assert_true(not stop.get("skip_validation"), words)
    skips, stop = _skips_and_stop(combine_raw_advice(
        "Why not stop after the first refinement?", None))
    assert_equal(stop.get("max_refine_cycles"), 1)
    # the model sets the skip from the prepared advice, and the
    # user's own words under the heading do not take it away
    saved = _directive_extractor._call_llm
    reply = {"stop_conditions": {"skip_validation": True}}
    _directive_extractor._call_llm = lambda *a, **k: json.dumps(reply)
    try:
        for words, prepared, skipped in (
                ("Why not skip validation?", "skip validation", True),
                ("Never skip validation.", "skip validation", False),
                # (a known limit: prepared advice that repeats the
                # user's sentence has more words around it, and is
                # read as a refusal, as before)
                ("Why not skip validation?",
                 "Why not skip validation?", False)):
            directives = _directive_extractor.extract_directives(
                "Special Instructions: " + prepared,
                provider="openai", log_func=lambda m: None,
                raw_advice=combine_raw_advice(words, None))
            assert_equal(bool(directives.get(
                "stop_conditions", {}).get("skip_validation")),
                skipped, (words, prepared))
    finally:
        _directive_extractor._call_llm = saved
    # (the heading the shared rule knows is the one that is written)
    from agent.advice_words import USERS_WORDS_HEADING
    assert_true(combine_raw_advice("Refine.", None).lower().startswith(
        USERS_WORDS_HEADING))


def test_a_denied_skip_of_the_validation_holds_after_the_model():
    """With a language model too: its reply is followed by the rule
    that a stop after the one task of a text skips the validation,
    and "never skip validation" still has the last word."""
    import json
    from agent import directive_extractor as _directive_extractor
    saved = _directive_extractor._call_llm
    reply = {"stop_conditions": {"after_program": "phenix.refine",
                                 "stop_after_requested": True,
                                 "skip_validation": True}}
    _directive_extractor._call_llm = lambda *a, **k: json.dumps(reply)
    try:
        for advice, skipped in (
                ("Refine the model and stop. Never skip validation.",
                 False),
                ("Stop after refinement. Do not skip validation.",
                 False),
                ("Refine the model and stop. Skip validation.", True),
                ("Refine the model and stop.", True),
                ):
            directives = _directive_extractor.extract_directives(
                advice, provider="openai", log_func=lambda m: None,
                raw_advice=advice)
            stop = directives.get("stop_conditions", {})
            assert_equal(bool(stop.get("skip_validation")), skipped,
                         advice)
            assert_equal(stop.get("after_program"), "phenix.refine",
                         advice)
        # the user's own text denies the skip and the prepared advice
        # has lost that sentence: the user's text is still read, by
        # both readers; and the emptied section is not left behind
        raw = "Refine the model and stop. Never skip validation."
        prepared = "Refine the model and stop."
        for directives in (
                _directive_extractor.extract_directives(
                    prepared, provider="openai",
                    log_func=lambda m: None, raw_advice=raw),
                extract_directives_simple(prepared, raw_advice=raw)):
            assert_true("skip_validation" not in directives.get(
                "stop_conditions", {}), directives)
        reply = {"stop_conditions": {"skip_validation": True}}
        directives = _directive_extractor.extract_directives(
            "Solve it. Never skip validation.", provider="openai",
            log_func=lambda m: None,
            raw_advice="Solve it. Never skip validation.")
        assert_true("stop_conditions" not in directives, directives)
        # (the rules reader as its other callers use it, with the
        # advice alone)
        directives = extract_directives_simple(
            "Refine the model. Never skip validation.")
        assert_true("skip_validation" not in directives.get(
            "stop_conditions", {}), directives)
    finally:
        _directive_extractor._call_llm = saved


def test_validate_program_lists_with_lists_inside():
    """A list of programs from a language model that has a list
    inside it ([["phenix.refine", "phenix.autobuild"]]), or something
    that is no text, is read without an error: the inner list is
    taken apart, what is no program name is left out.  (Until
    2026-12-28 this raised TypeError, and the whole reply of the
    model was lost to the rules.)"""
    for key in ("prefer_programs", "skip_programs"):
        result = validate_directives({"workflow_preferences": {
            key: [["phenix.refine", "phenix.autobuild"]]}})
        assert_equal(result["workflow_preferences"][key],
                     ["phenix.refine", "phenix.autobuild"])
        result = validate_directives({"workflow_preferences": {
            key: [["phenix.refine"], "phenix.xtriage", ("phenix.phaser",)]}})
        assert_equal(result["workflow_preferences"][key],
                     ["phenix.refine", "phenix.xtriage", "phenix.phaser"])
        # (no text, and a list two deep: left out)
        result = validate_directives({"workflow_preferences": {
            key: [{"a": 1}, 3, None, 2.5, True, [["phenix.phaser"]],
                  "phenix.xtriage"]}})
        assert_equal(result["workflow_preferences"][key],
                     ["phenix.xtriage"])
        result = validate_directives({"workflow_preferences": {
            key: [[], {}, None]}})
        assert_equal(result, {})
    # (as before: a plain list)
    result = validate_directives({"workflow_preferences": {
        "skip_programs": ["phenix.autobuild", "refine", "no_such_thing"]}})
    assert_equal(result["workflow_preferences"]["skip_programs"],
                 ["phenix.autobuild", "phenix.refine"])


def run_all_tests():
    """Run all tests with fail-fast behavior (cctbx style)."""
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
