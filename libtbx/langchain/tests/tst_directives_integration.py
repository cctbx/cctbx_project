"""
Integration tests for the complete directives system.

These tests verify that directives flow correctly through the entire system,
from extraction to validation to workflow state modification.

Run with: python tests/tst_directives_integration.py
"""

from __future__ import absolute_import, division, print_function

import sys
import os

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
    assert_equal, assert_true, assert_false, assert_in, assert_not_in,
    assert_not_none, assert_greater,
    run_tests_with_fail_fast
)

from agent.directive_extractor import (
    extract_directives_simple,
    get_program_settings,
    check_stop_conditions,
    validate_directives,
)

from agent.directive_validator import (
    validate_intent,
    augment_intent_with_directives,
    _check_stop_conditions as validator_check_stop,
)


# =============================================================================
# END-TO-END TESTS
# =============================================================================

def test_resolution_flow_simple_extraction():
    """Test resolution directive from extraction to validation."""
    # Step 1: Extract directives from user advice
    user_advice = "use resolution 3.0 in autosol but 2.5 in other programs"

    # Using simple extraction (no LLM) - construct directives manually
    directives = {
        "program_settings": {
            "phenix.autosol": {"resolution": 3.0},
            "default": {"resolution": 2.5}
        }
    }

    # Step 2: Validate directives
    validated = validate_directives(directives)
    assert_equal(validated["program_settings"]["phenix.autosol"]["resolution"], 3.0)
    assert_equal(validated["program_settings"]["default"]["resolution"], 2.5)

    # Step 3: Get program settings
    autosol_settings = get_program_settings(validated, "phenix.autosol")
    refine_settings = get_program_settings(validated, "phenix.refine")

    assert_equal(autosol_settings["resolution"], 3.0)
    assert_equal(refine_settings["resolution"], 2.5)

    # Step 4: Validate LLM intent
    # Case A: LLM correctly uses autosol resolution
    intent_a = {
        "program": "phenix.autosol",
        "strategy": {"resolution": 3.0}
    }
    result_a = validate_intent(intent_a, validated, cycle_number=1)
    assert_equal(result_a["validated_intent"]["strategy"]["resolution"], 3.0)
    assert_equal(len(result_a["warnings"]), 0)

    # Case B: LLM forgets resolution for refine
    intent_b = {
        "program": "phenix.refine",
        "strategy": {}
    }
    result_b = validate_intent(intent_b, validated, cycle_number=2)
    assert_equal(result_b["validated_intent"]["strategy"]["resolution"], 2.5)
    assert_greater(len(result_b["modifications"]), 0)

    # Case C: LLM uses wrong resolution for autosol
    intent_c = {
        "program": "phenix.autosol",
        "strategy": {"resolution": 2.5}  # Wrong!
    }
    result_c = validate_intent(intent_c, validated, cycle_number=1)
    assert_equal(result_c["validated_intent"]["strategy"]["resolution"], 3.0)  # Corrected
    assert_greater(len(result_c["warnings"]), 0)


def test_stop_after_first_refinement():
    """Test 'stop after first refinement' directive."""
    directives = extract_directives_simple("stop after the first refinement")

    assert_in("stop_conditions", directives)
    assert_equal(directives["stop_conditions"]["after_program"], "phenix.refine")
    assert_equal(directives["stop_conditions"]["max_refine_cycles"], 1)

    validated = validate_directives(directives)

    # Before refine runs
    history_before = [{"program": "phenix.phaser"}]
    should_stop, reason = validator_check_stop(
        validated, cycle_number=2, last_program="phenix.phaser",
        history=history_before, log=lambda x: None
    )
    assert_false(should_stop)

    # After refine completes
    history_after = [
        {"program": "phenix.phaser"},
        {"program": "phenix.refine"}
    ]
    should_stop, reason = validator_check_stop(
        validated, cycle_number=3, last_program="phenix.refine",
        history=history_after, log=lambda x: None
    )
    assert_true(should_stop)
    assert_in("refine", reason.lower())


def test_stop_at_cycle_n():
    """Test 'stop at cycle N' directive."""
    directives = extract_directives_simple("stop at cycle 4")

    assert_in("stop_conditions", directives)
    assert_equal(directives["stop_conditions"]["after_cycle"], 4)

    validated = validate_directives(directives)

    # Cycle 3 - should not stop
    should_stop, _ = check_stop_conditions(validated, cycle_number=3, last_program="phenix.refine")
    assert_false(should_stop)

    # Cycle 4 - should stop
    should_stop, reason = check_stop_conditions(validated, cycle_number=4, last_program="phenix.refine")
    assert_true(should_stop)
    assert_in("4", reason)


def test_anisotropic_refinement():
    """Test 'run anisotropic refinement' directive."""
    directives = extract_directives_simple("run anisotropic refinement")

    assert_in("program_settings", directives)
    assert_true(directives["program_settings"]["phenix.refine"]["anisotropic_adp"])

    validated = validate_directives(directives)

    # LLM intent without anisotropic
    intent = {
        "program": "phenix.refine",
        "strategy": {"resolution": 2.0}
    }

    result = validate_intent(intent, validated, cycle_number=1)

    # Should have anisotropic_adp added
    assert_true(result["validated_intent"]["strategy"]["anisotropic_adp"])
    assert_true(any("anisotropic" in m.lower() for m in result["modifications"]))


def test_skip_validation_directive():
    """Test skip_validation directive allows stopping."""
    directives = extract_directives_simple("stop after the first refinement, skip validation")
    directives["stop_conditions"]["skip_validation"] = True

    validated = validate_directives(directives)

    intent = {
        "program": None,
        "stop": True,
        "stop_reason": "User requested"
    }

    result = validate_intent(intent, validated, cycle_number=2, history=[])
    assert_in("validated_intent", result)


def test_multiple_directives_combined():
    """Test multiple directives working together."""
    directives = {
        "program_settings": {
            "phenix.autosol": {"resolution": 3.0, "atom_type": "Se"},
            "phenix.refine": {"anisotropic_adp": True},
            "default": {"resolution": 2.5}
        },
        "stop_conditions": {
            "r_free_target": 0.25,
            "skip_validation": True
        },
        "workflow_preferences": {
            "skip_programs": ["phenix.autobuild"]
        }
    }

    validated = validate_directives(directives)

    # Check autosol settings
    autosol_settings = get_program_settings(validated, "phenix.autosol")
    assert_equal(autosol_settings["resolution"], 3.0)
    assert_equal(autosol_settings["atom_type"], "Se")

    # Check refine settings (should merge default + specific)
    refine_settings = get_program_settings(validated, "phenix.refine")
    assert_equal(refine_settings["resolution"], 2.5)  # From default
    assert_true(refine_settings["anisotropic_adp"])  # From specific

    # Check r_free target stop
    history = [{"program": "phenix.refine", "metrics": {"r_free": 0.24}}]
    should_stop, reason = validator_check_stop(
        validated, cycle_number=3, last_program="phenix.refine",
        history=history, log=lambda x: None
    )
    assert_true(should_stop)
    assert_in("R-free", reason)


def test_empty_directives_passthrough():
    """Test that empty directives don't affect normal operation."""
    intent = {
        "program": "phenix.refine",
        "strategy": {"resolution": 2.5},
        "files": {"data_mtz": "data.mtz"}
    }

    result = validate_intent(intent, {}, cycle_number=1)

    assert_equal(result["validated_intent"]["program"], "phenix.refine")
    assert_equal(result["validated_intent"]["strategy"]["resolution"], 2.5)
    assert_equal(result["modifications"], [])
    assert_equal(result["warnings"], [])


def test_directive_validation_with_history():
    """Test directive validation applies program settings correctly."""
    directives = {
        "program_settings": {
            "phenix.refine": {"resolution": 2.0}
        }
    }

    validated = validate_directives(directives)

    history = [
        {"program": "phenix.phaser"},
        {"program": "phenix.refine"},
    ]

    intent = {"program": "phenix.refine", "strategy": {}}
    result = validate_intent(intent, validated, cycle_number=3, history=history)

    assert_equal(result["validated_intent"]["strategy"]["resolution"], 2.0)


# =============================================================================
# EDGE CASES
# =============================================================================

def test_invalid_resolution_ignored():
    """Invalid resolution values should be ignored."""
    directives = {
        "program_settings": {
            "default": {"resolution": "invalid"}
        }
    }

    validated = validate_directives(directives)
    assert_not_in("program_settings", validated)


def test_unknown_program_fixed():
    """Unknown program names should be fixed if possible."""
    directives = {
        "program_settings": {
            "refine": {"resolution": 2.5}  # Missing "phenix." prefix
        }
    }

    validated = validate_directives(directives)
    assert_in("phenix.refine", validated.get("program_settings", {}))


def test_contradictory_stop_conditions():
    """Test handling of potentially contradictory stop conditions."""
    directives = {
        "stop_conditions": {
            "after_cycle": 3,
            "after_program": "phenix.refine",
            "r_free_target": 0.20
        }
    }

    validated = validate_directives(directives)

    # after_cycle should trigger
    should_stop, reason = check_stop_conditions(
        validated, cycle_number=3, last_program="phenix.refine"
    )
    assert_true(should_stop)


def test_none_values_handled():
    """Test that None values don't cause crashes."""
    intent = {
        "program": "phenix.refine",
        "strategy": None,
        "files": None
    }

    directives = {
        "program_settings": {
            "default": {"resolution": 2.5}
        }
    }

    result = validate_intent(intent, directives, cycle_number=1)
    assert_not_none(result["validated_intent"])
    assert_equal(result["validated_intent"]["strategy"]["resolution"], 2.5)


def test_augment_preserves_existing():
    """augment_intent_with_directives should not override existing values."""
    intent = {
        "program": "phenix.refine",
        "strategy": {"resolution": 3.0}  # Already set
    }

    directives = {
        "program_settings": {
            "default": {"resolution": 2.5, "cycles": 5}
        }
    }

    result = augment_intent_with_directives(intent, directives)

    # Resolution should NOT be changed (already set)
    assert_equal(result["strategy"]["resolution"], 3.0)
    # Cycles should be added (was missing)
    assert_equal(result["strategy"]["cycles"], 5)


# =============================================================================
# WORKFLOW PREFERENCES
# =============================================================================

def test_skip_programs_in_directives():
    """Test that skip_programs is properly validated."""
    directives = {
        "workflow_preferences": {
            "skip_programs": ["phenix.autobuild", "phenix.ligandfit"]
        }
    }

    validated = validate_directives(directives)

    assert_in("workflow_preferences", validated)
    assert_equal(len(validated["workflow_preferences"]["skip_programs"]), 2)
    assert_in("phenix.autobuild", validated["workflow_preferences"]["skip_programs"])


def test_prefer_programs_in_directives():
    """Test that prefer_programs is properly validated."""
    directives = {
        "workflow_preferences": {
            "prefer_programs": ["phenix.phaser", "phenix.refine"]
        }
    }

    validated = validate_directives(directives)

    assert_in("workflow_preferences", validated)
    assert_equal(len(validated["workflow_preferences"]["prefer_programs"]), 2)


def test_experimental_phasing_preference():
    """Test experimental phasing preference."""
    directives = {
        "workflow_preferences": {
            "use_experimental_phasing": True
        }
    }

    validated = validate_directives(directives)
    assert_true(validated["workflow_preferences"]["use_experimental_phasing"])


# =============================================================================
# A SKIPPED PROGRAM AND THE WORKFLOW
# =============================================================================

_XRAY = {"data_mtz": ["/fake/data.mtz"], "sequence": ["/fake/seq.fa"]}
_XRAY_SEARCH = dict(_XRAY, search_model=["/fake/search.pdb"],
                    pdb=["/fake/search.pdb"])
_XRAY_MODEL = dict(_XRAY, model=["/fake/model.pdb"],
                   pdb=["/fake/model.pdb"])
_CRYOEM = {"half_map": ["/fake/h1.ccp4", "/fake/h2.ccp4"],
           "sequence": ["/fake/seq.fa"]}
_CRYOEM_MODEL = {"full_map": ["/fake/map.ccp4"],
                 "model": ["/fake/model.pdb"], "pdb": ["/fake/model.pdb"],
                 "sequence": ["/fake/seq.fa"]}


def _programs_with_a_done_flag():
    from knowledge.program_registration import get_program_done_flag_map
    return get_program_done_flag_map()


def _offered(experiment_type, files, skip=(), directives=None, **history):
    """The step of the workflow and the programs it offers, for a
    history (done flags) and a skip list.  Returns the whole state too."""
    from agent.workflow_engine import WorkflowEngine
    info = dict.fromkeys(set(_programs_with_a_done_flag().values()), False)
    info.update(refine_count=0, rsr_count=0)
    info.update(history)
    directives = dict(directives or {})
    if skip:
        directives["workflow_preferences"] = {"skip_programs": list(skip)}
    state = WorkflowEngine().get_workflow_state(
        experiment_type, dict(files), info, directives=directives)
    return state["state"], state["valid_programs"], state


def test_a_skipped_autosol_gives_no_phases():
    """A skip of autosol does not say that phases exist: the workflow
    offers what it offers without the skip, and not autobuild."""
    for files in (_XRAY, _XRAY_SEARCH, _XRAY_MODEL):
        step, programs, _ = _offered("xray", files, xtriage_done=True)
        assert_not_in("phenix.autobuild", programs)
        assert_not_in("phenix.autosol", programs)
        skipped = _offered("xray", files, ["phenix.autosol"],
                           xtriage_done=True)
        assert_equal(skipped[:2], (step, programs))
        # ... also where the text asks for autobuild by name
        for key in ("after_program", "start_with_program"):
            asked = {"stop_conditions": {key: "phenix.autobuild"}}
            assert_equal(
                _offered("xray", files, ["phenix.autosol"], asked,
                         xtriage_done=True)[:2],
                _offered("xray", files, (), asked, xtriage_done=True)[:2])
    # An older rule shows where the skip gave phases before: with a
    # model file, a skip of autosol (as of Phaser) says that the model
    # is placed.  Pinned as it is; autobuild is not offered.
    history = dict(xtriage_done=True, predict_done=True)
    assert_equal(_offered("xray", _XRAY_MODEL, **history)[0],
                 "xray_has_prediction")
    assert_equal(
        _offered("xray", _XRAY_MODEL, ["phenix.autosol"], **history)[:2],
        ("xray_refined", ["phenix.refine"]))
    # autosol that has run does give phases, skipped afterwards or not
    for skip in ((), ["phenix.autosol"]):
        assert_equal(
            _offered("xray", _XRAY, skip, xtriage_done=True,
                     autosol_done=True)[:2],
            ("xray_has_phases", ["phenix.autobuild"]))


def test_autobuild_is_refused_after_a_skipped_autosol():
    """The check of the chosen program takes a skipped autosol as not
    run: autobuild has no phases to build from."""
    from agent.workflow_state import validate_program_choice
    for skip in ((), ["phenix.autosol"]):
        state = dict(_offered("xray", _XRAY, skip, xtriage_done=True)[2])
        state["valid_programs"] = ["phenix.autobuild"]
        accepted, why = validate_program_choice("phenix.autobuild", state)
        assert_false(accepted, "skip=%s" % (skip,))
        assert_in("requires a phased MTZ", why)
    state = dict(_offered("xray", _XRAY, (), xtriage_done=True,
                          autosol_done=True)[2])
    assert_true(validate_program_choice("phenix.autobuild", state)[0])


_XRAY_PHASED = {"data_mtz": ["/fake/ha_phased.mtz"],
                "phased_data_mtz": ["/fake/ha_phased.mtz"],
                "sequence": ["/fake/seq.fa"]}


def test_a_skipped_autosol_with_phases_supplied_builds():
    """Phases that the user supplies stand in for a skipped autosol:
    with a phased data file and autosol on the skip list the workflow
    offers autobuild, and the check of the chosen program accepts it."""
    from agent.workflow_state import (
        detect_workflow_state, validate_program_choice)
    for skip in (["phenix.autosol"],
                 ["phenix.autosol", "phenix.predict_and_build"]):
        step, programs, state = _offered(
            "xray", _XRAY_PHASED, skip, xtriage_done=True)
        assert_equal((step, programs),
                     ("xray_has_phases", ["phenix.autobuild"]), skip)
        accepted, why = validate_program_choice("phenix.autobuild", state)
        assert_true(accepted, why)
        # ... and no phased file, no phases: the same skip, plain data
        plain = _offered("xray", _XRAY, skip, xtriage_done=True)
        assert_not_in("phenix.autobuild", plain[1])
        assert_true(plain[0] != "xray_has_phases", plain[0])
    # The file alone, with no skip, is not read as phases: the workflow
    # offers what it offers for plain data.
    assert_equal(_offered("xray", _XRAY_PHASED, xtriage_done=True)[:2],
                 _offered("xray", _XRAY, xtriage_done=True)[:2])
    # A skip of another program does not make the file phases either.
    assert_equal(
        _offered("xray", _XRAY_PHASED, ["phenix.predict_and_build"],
                 xtriage_done=True)[:2],
        _offered("xray", _XRAY, ["phenix.predict_and_build"],
                 xtriage_done=True)[:2])
    # Once autobuild has run it is not the step again.
    built = _offered("xray", _XRAY_PHASED, ["phenix.autosol"],
                     xtriage_done=True, autobuild_done=True)
    assert_true(built[0] != "xray_has_phases", built[0])
    # From file names and a history, as a session gives them.
    history = [{"program": "phenix.xtriage",
                "command": "phenix.xtriage /d/ha_phased.mtz",
                "result": "SUCCESS: Command completed without errors",
                "analysis": {}}]
    for files, expected in (
            (["/d/ha_phased.mtz", "/d/sequence.fa"],
             ("xray_has_phases", ["phenix.autobuild"])),
            (["/d/data.mtz", "/d/sequence.fa"],
             ("xray_analyzed", ["STOP"]))):
        state = detect_workflow_state(
            history, files, files_local=False,
            directives={"workflow_preferences": {"skip_programs": [
                "phenix.autosol", "phenix.predict_and_build"]}})
        assert_equal((state["state"], state["valid_programs"]), expected)


def test_a_skipped_program_does_not_skip_the_analysis():
    """Only a skip of the analysis itself passes the analysis: with any
    other program skipped the run still starts with xtriage (mtriage)."""
    done_flag = _programs_with_a_done_flag()
    assert_greater(len(done_flag), 20)
    for experiment_type, analysis, first, cases in (
            ("xray", "phenix.xtriage", "xray_initial",
             (_XRAY, _XRAY_SEARCH, _XRAY_MODEL)),
            ("cryoem", "phenix.mtriage", "cryoem_initial",
             (_CRYOEM, _CRYOEM_MODEL))):
        for files in cases:
            assert_equal(_offered(experiment_type, files)[:2],
                         (first, [analysis]))
            for program in sorted(done_flag):
                if program == analysis:
                    continue
                assert_equal(
                    _offered(experiment_type, files, [program])[:2],
                    (first, [analysis]), program)
            # two skipped programs, as "no autobuild, no ligand fitting"
            assert_equal(
                _offered(experiment_type, files,
                         ["phenix.autobuild", "phenix.ligandfit"])[:2],
                (first, [analysis]))


def test_the_flags_that_a_skip_set_are_listed():
    """context["done_by_skip"] lists a done flag once, and only where
    the history had not set it."""
    def listed(skip, **history):
        context = _offered("xray", _XRAY_MODEL, skip, **history)[2]["context"]
        return context["done_by_skip"], context
    assert_equal(listed(())[0], [])
    flags, context = listed(["phenix.autosol", "phenix.autobuild"])
    assert_equal(flags, ["autosol_done", "autobuild_done"])
    assert_true(context["autosol_done"] and context["autobuild_done"])
    assert_equal(listed(["phenix.autosol"], autosol_done=True)[0], [])
    # programs that share a flag
    shared = ["phenix.molprobity", "phenix.model_vs_data"]
    assert_equal(listed(shared)[0], ["validation_done"])
    assert_equal(listed(shared, validation_done=True)[0], [])
    # Phaser: skipped, and listed; picard: the routing goes to Phaser
    # and its flag is not set
    assert_equal(listed(["phenix.phaser"])[0], ["phaser_done"])
    flags, context = listed(["phenix.voyager.picard"])
    assert_equal((flags, context["picard_done"]), ([], False))
    # a program with no done flag
    assert_equal(listed(["phenix.no_such_program"])[0], [])


def test_a_skipped_step_is_passed_as_before():
    """What a skip is for is unchanged: the workflow moves on past a
    skipped step, as if that step had been done."""
    # the analysis
    for experiment_type, files, analysis, flag in (
            ("xray", _XRAY, "phenix.xtriage", "xtriage_done"),
            ("xray", _XRAY_SEARCH, "phenix.xtriage", "xtriage_done"),
            ("cryoem", _CRYOEM, "phenix.mtriage", "mtriage_done"),
            ("cryoem", _CRYOEM_MODEL, "phenix.mtriage", "mtriage_done")):
        skipped = _offered(experiment_type, files, [analysis])[:2]
        assert_equal(skipped,
                     _offered(experiment_type, files, **{flag: True})[:2])
        assert_not_in(analysis, skipped[1])
    assert_equal(_offered("xray", _XRAY, ["phenix.xtriage"])[:2],
                 ("xray_analyzed", ["phenix.predict_and_build"]))
    # the building after phasing that has run
    assert_equal(
        _offered("xray", _XRAY, ["phenix.autobuild"], xtriage_done=True,
                 autosol_done=True)[:2],
        ("xray_analyzed", ["phenix.predict_and_build"]))
    # Phaser: molecular replacement is left out
    assert_equal(
        _offered("xray", _XRAY_SEARCH, ["phenix.phaser"],
                 xtriage_done=True)[:2],
        ("xray_analyzed", ["phenix.predict_and_build"]))
    # Two older rules, pinned as they are: with a model file, a skip of
    # Phaser says that the model is placed, and a skipped Phaser lets
    # autobuild be offered
    history = dict(xtriage_done=True, predict_done=True)
    assert_equal(_offered("xray", _XRAY_MODEL, **history)[0],
                 "xray_has_prediction")
    assert_equal(
        _offered("xray", _XRAY_MODEL, ["phenix.phaser"], **history)[:2],
        ("xray_refined", ["phenix.refine", "phenix.autobuild"]))
    # a program that has run passes the analysis, skipped afterwards
    # or not
    done_flag = _programs_with_a_done_flag()
    for experiment_type, files, first, flags in (
            ("xray", _XRAY_MODEL, "xray_initial",
             ("refine_done", "phaser_done", "picard_done",
              "autobuild_done", "autosol_done", "ligandfit_done",
              "rsr_done", "dock_done", "predict_done")),
            ("cryoem", _CRYOEM, "cryoem_initial",
             ("resolve_cryo_em_done", "map_sharpening_done",
              "map_symmetry_done", "dock_done", "rsr_done",
              "map_to_model_done", "autobuild_done", "refine_done",
              "predict_done"))):
        assert_equal(_offered(experiment_type, files)[0], first)
        for flag in flags:
            program = [p for p in sorted(done_flag)
                       if done_flag[p] == flag][0]
            for skip in ((), [program]):
                assert_true(
                    _offered(experiment_type, files, skip,
                             **{flag: True})[0] != first,
                    "%s, skip=%s" % (flag, skip))


# =============================================================================
# TEST RUNNER
# =============================================================================

def run_all_tests():
    """Run all tests with fail-fast behavior (cctbx style)."""
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
