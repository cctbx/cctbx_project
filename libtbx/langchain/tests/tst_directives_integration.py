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
    for files, local, expected in (
            (["/d/ha_phased.mtz", "/d/sequence.fa"], False,
             ("xray_has_phases", ["phenix.autobuild"])),
            (["/d/ha_phased.mtz", "/d/sequence.fa"], True,
             ("xray_has_phases", ["phenix.autobuild"])),
            # (a data file that cannot be read may hold phases)
            (["/d/data.mtz", "/d/sequence.fa"], True,
             ("xray_has_phases", ["phenix.autobuild"]))):
        state = detect_workflow_state(
            history, files, files_local=local,
            directives={"workflow_preferences": {"skip_programs": [
                "phenix.autosol", "phenix.predict_and_build"]}})
        assert_equal((state["state"], state["valid_programs"]), expected)
    # ... and one that was read and holds none gives none
    with _data_read_without_phases():
        state = detect_workflow_state(
            history, ["/d/data.mtz", "/d/sequence.fa"], files_local=True,
            directives={"workflow_preferences": {"skip_programs": [
                "phenix.autosol", "phenix.predict_and_build"]}})
    assert_equal((state["state"], state["valid_programs"]),
                 ("xray_analyzed", ["STOP"]))


def _server_session(files, skip, local=False, stop_after=None):
    """The workflow state after xtriage, for files given by name and a
    skip list, as a session gives them.

    Parameters
    ----------
    files : list of str
        The session's files.
    skip : list of str
        The programs the user skips (skip_programs).
    local : bool
        True if the files are on this disk (files_local).
    stop_after : str, optional
        A program after which the user asked to stop.

    Returns
    -------
    tuple
        (the state's name, the programs offered, the workflow state).
    """
    from agent.workflow_state import detect_workflow_state
    history = [{"program": "phenix.xtriage",
                "command": "phenix.xtriage /d/data.mtz",
                "result": "SUCCESS: Command completed without errors",
                "analysis": {"resolution": 2.0}}]
    directives = {"workflow_preferences": {"skip_programs": list(skip)}}
    if stop_after:
        directives["stop_conditions"] = {
            "after_program": stop_after, "stop_after_requested": True}
    state = detect_workflow_state(
        history, files, directives=directives, files_local=local,
        session_info={"experiment_type": "xray"})
    return state["state"], state["valid_programs"], state


class _data_read_without_phases(object):
    """While this is entered, every MTZ file is one that was read and
    holds observations and no phases (workflow_state._mtz_facts)."""

    FACTS = {"observations": True, "phases": False,
             "rfree_flags": False, "flags_only": False}

    def __enter__(self):
        self.kept = []
        for name, module in sorted(sys.modules.items()):
            if name.endswith("agent.workflow_state") and module:
                self.kept.append((module, module._mtz_facts))
                module._mtz_facts = self.facts

    def facts(self, filepath):
        if str(filepath).lower().endswith(".mtz"):
            return dict(self.FACTS)
        return None

    def __exit__(self, *error):
        for module, function in self.kept:
            module._mtz_facts = function


def test_a_skipped_autosol_where_the_data_cannot_be_read():
    """Where the data files are not on this disk, or cannot be read
    there, phases are known by the name of the file only.  A session
    with autosol skipped that
    would end with nothing to offer builds from the data, as it did
    before a skipped program was told from one that ran: the phases
    can be in a file of any name.  With another way on (a model, a
    prediction to run) the skip gives no phases."""
    from agent.workflow_state import validate_program_choice
    autosol, predict = "phenix.autosol", "phenix.predict_and_build"
    data, seq, model = "/d/data.mtz", "/d/seq.fa", "/d/model.pdb"
    builds = ("xray_has_phases", ["phenix.autobuild"])
    # nothing else to offer: the model is built from the data
    for files, skip in (([data], [autosol]),
                        ([data], [autosol, predict]),
                        ([data, seq], [autosol, predict])):
        state, programs, workflow_state = _server_session(files, skip)
        assert_equal((state, programs), builds, (files, skip))
        assert_true(
            workflow_state.get("read_as_before"))
        accepted, why = validate_program_choice(
            "phenix.autobuild", workflow_state)
        assert_true(accepted, why)
        # ... the same where the files are said to be on this disk
        # and the data file cannot be read there
        local = _server_session(files, skip, local=True)
        assert_equal(local[:2], builds, (files, skip))
        assert_true(local[2].get("read_as_before"))
        # ... and not where it was read: a file with phases is then
        # known by its content
        with _data_read_without_phases():
            local = _server_session(files, skip, local=True)
        assert_equal(local[:2], ("xray_analyzed", ["STOP"]), (files, skip))
        assert_false(local[2].get("read_as_before"))
    # a file of map coefficients beside data that hold no phases: with
    # autosol skipped the phases are there, in that file, wherever the
    # files are and whether or not a prediction could be run
    for coeffs in ("/d/start_map_coeffs.mtz", "/d/denmod_map_coeffs.mtz",
                   "/d/overall_best_denmod_map_coeffs.mtz",
                   "/d/2mFo-DFc_map_coeffs.mtz"):
        for skip in ([autosol], [autosol, predict]):
            for local in (False, True):
                with _data_read_without_phases():
                    found = _server_session(
                        [data, seq, coeffs], skip, local=local)
                assert_equal(found[:2], builds, (coeffs, skip, local))
    # a file that the categories list as one they do not read (a .cv
    # file: its entry holds notes, not names) does not end the session
    for skip in ([], [autosol]):
        for local in (False, True):
            found = _server_session(
                [data, seq, "/d/free.cv"], skip, local=local)
            assert_equal(found[:2],
                         ("xray_analyzed", ["phenix.predict_and_build"]),
                         (skip, local))
    # another way on: the skip gives no phases, on the server either
    for files, skip, expected in (
            ([data, seq], [autosol],
             ("xray_analyzed", ["phenix.predict_and_build"])),
            ([data, model], [autosol],
             ("xray_analyzed", ["phenix.model_vs_data"])),
            ([data, model], [autosol, predict],
             ("xray_analyzed", ["phenix.model_vs_data"])),
            ([data, seq, model], [autosol],
             ("xray_analyzed", ["phenix.model_vs_data"]))):
        for local in (False, True):
            state, programs, workflow_state = _server_session(
                files, skip, local=local)
            assert_equal((state, programs), expected, (files, skip, local))
            assert_false(
                workflow_state.get("read_as_before"))
    # no skip of autosol, no phases from it: the session ends, or runs
    # autosol, as before
    for skip in ((), [predict], ["phenix.autobuild"]):
        state, programs, workflow_state = _server_session([data], skip)
        assert_not_in("phenix.autobuild", programs, skip)
        assert_false(
            workflow_state.get("read_as_before"), skip)
    # ... at any step: with a model and its check skipped, nothing is
    # offered either, and the session went on to autobuild before
    for files, skip in (
            ([data, model], [autosol, "phenix.model_vs_data"]),
            ([data, seq, model],
             [autosol, "phenix.xtriage", "phenix.model_vs_data"])):
        state, programs, workflow_state = _server_session(files, skip)
        assert_equal((state, programs), builds, (files, skip))
        assert_true(
            workflow_state.get("read_as_before"))
        with _data_read_without_phases():
            local = _server_session(files, skip, local=True)
        assert_equal(local[1], ["STOP"], (files, skip))
    # A skip of autosol gives phases only in the older reading (the
    # skip is then not listed), or with a file known to hold phases
    from agent.workflow_engine import phases_exist
    assert_false(phases_exist({"autosol_done": True,
                               "done_by_skip": ["autosol_done"]}))
    assert_true(phases_exist({"autosol_done": True,
                              "done_by_skip": ["autosol_done"],
                              "has_phased_data_mtz": True}))
    assert_true(phases_exist({"autosol_done": True, "done_by_skip": []}))
    assert_false(phases_exist({"done_by_skip": []}))
    # A session that is further on and ends (a refined and validated
    # model) is not sent back to build from phases.
    from agent.workflow_state import detect_workflow_state
    ok = "SUCCESS: Command completed without errors"
    refined = ["/d/refine_001_001.pdb", "/d/refine_001_001.mtz"]
    done = [
        {"program": "phenix.xtriage", "result": ok, "analysis": {},
         "command": "phenix.xtriage /d/data.mtz"},
        {"program": "phenix.refine", "result": ok,
         "analysis": {"r_free": 0.22, "r_work": 0.19},
         "command": "phenix.refine /d/model.pdb /d/data.mtz"},
        {"program": "phenix.refine", "result": ok,
         "analysis": {"r_free": 0.21, "r_work": 0.18},
         "command": "phenix.refine /d/refine_001_001.pdb /d/data.mtz"},
        {"program": "phenix.molprobity", "result": ok, "analysis": {},
         "command": "phenix.molprobity /d/refine_001_001.pdb"}]
    for skip in ([autosol], [autosol, predict]):
        ends = []
        for skipped in ((), skip):
            further_on = detect_workflow_state(
                done, [data, seq, model] + refined, files_local=False,
                directives={"workflow_preferences": {
                    "skip_programs": list(skipped)}},
                session_info={"experiment_type": "xray"})
            assert_false(
                further_on.get("read_as_before"), skipped)
            assert_not_in("phenix.autobuild",
                          further_on["valid_programs"], skipped)
            ends.append((further_on["state"], further_on["valid_programs"]))
        assert_equal(ends[0], ends[1], skip)
    # Where the older reading gives nothing to offer either, the
    # session is left as it is (the same state as where the files are
    # on this disk, and no phases taken): autobuild skipped as well,
    # a stop that the user asked for, no data file to build from
    for files, skip, stop_after in (
            ([data], [autosol, "phenix.autobuild"], None),
            ([data, seq], [autosol, predict], "phenix.xtriage"),
            ([seq], [autosol, predict], None)):
        held = _server_session(files, skip, stop_after=stop_after)
        with _data_read_without_phases():
            local = _server_session(files, skip, local=True,
                                    stop_after=stop_after)
        assert_equal(held[1], ["STOP"], (files, skip, stop_after))
        assert_equal(held[:2], local[:2], (files, skip, stop_after))
        assert_false(held[2].get("read_as_before"),
                     (files, skip, stop_after))
        accepted, why = validate_program_choice("phenix.autobuild", held[2])
        assert_false(accepted, (files, skip, stop_after))


def _state_read(history, files, directives=None, session_info=None,
                local=False):
    """Give the workflow state of an X-ray session and how it was
    read.

    Parameters
    ----------
    history : list of dict
        The history entries.
    files : list of str
        The session's files.
    directives : dict, optional
        The directives of the session.
    session_info : dict, optional
        Further session information.
    local : bool
        True if the files are on this disk (files_local).

    Returns
    -------
    tuple
        (the state's name, the programs offered, True if the state
        is that of the older reading).
    """
    from agent.workflow_state import detect_workflow_state
    info = {"experiment_type": "xray"}
    info.update(session_info or {})
    state = detect_workflow_state(
        history, files, analysis={}, directives=directives,
        session_info=info, files_local=local)
    return (state["state"], state["valid_programs"],
            bool(state.get("read_as_before")))


def _entry(program, command, result, analysis=None):
    """Give a history entry.

    Parameters
    ----------
    program : str
        The program's name.
    command : str
        Its command.
    result : str
        Its result text.
    analysis : dict, optional
        The analysis of its log.

    Returns
    -------
    dict
    """
    return {"program": program, "command": command, "result": result,
            "analysis": analysis or {}}


_WORKED = "SUCCESS: Command completed without errors"


def test_a_skipped_autosol_and_a_program_that_the_user_names():
    """On the server, with autosol skipped, a program that the user
    names and that only the older reading of the skip offers (the
    phases are in the data) is offered as before, also where the
    present reading has another program to run or has taken its last
    one out."""
    autosol, predict = "phenix.autosol", "phenix.predict_and_build"
    autobuild = "phenix.autobuild"
    data, seq = "/q/data.mtz", "/q/seq.fa"
    done = [_entry("phenix.xtriage", "phenix.xtriage /q/data.mtz",
                   _WORKED, {"resolution": 2.0})]

    def asked(skip, **stop):
        return {"workflow_preferences": {"skip_programs": skip},
                "stop_conditions": stop}

    builds = ("xray_has_phases", [autobuild], True)
    for files, directives, expected in (
            ([data, seq], asked([autosol, predict],
                                after_program=autobuild), builds),
            ([data, seq], asked([autosol, predict],
                                after_program=autobuild,
                                stop_after_requested=True), builds),
            ([data], asked([autosol], after_program=autobuild), builds),
            ([data], asked([autosol], after_program="phenix.molprobity"),
             ("xray_has_phases", ["phenix.molprobity", autobuild], True)),
            ([data, seq], asked([autosol], after_program=autobuild),
             builds),
            ([data, seq], asked([autosol], start_with_program=autobuild),
             builds),
            ([data, seq],
             {"workflow_preferences": {"skip_programs": [autosol],
                                       "prefer_programs": [autobuild]}},
             builds),
            ([data, seq],
             {"workflow_preferences": {"skip_programs": [autosol]},
              "program_settings": {autobuild: {"rebuild_in_place": False}}},
             builds)):
        assert_equal(_state_read(done, files, directives), expected,
                     (files, directives))
        # ... also where the files are said to be on this disk and
        # the data file cannot be read there
        assert_equal(_state_read(done, files, directives, local=True),
                     expected, (files, directives))
        # ... and not where it was read: whether the data hold phases
        # is then known
        with _data_read_without_phases():
            local = _state_read(done, files, directives, local=True)
        assert_false(local[2], (files, directives))
        assert_not_in(autobuild, [
            program for program in local[1]
            if program != directives.get(
                "stop_conditions", {}).get("after_program")],
            (files, directives))
    # No program named: the present reading has a program to run, and
    # that is what is offered
    plain = {"workflow_preferences": {"skip_programs": [autosol]}}
    assert_equal(_state_read(done, [data, seq], plain),
                 ("xray_analyzed", [predict], False))
    # ... until that program has failed twice in a row (PLAN then
    # takes it out), also where the session has blocked it
    failed = _entry(predict, "phenix.predict_and_build "
                    "input_files.seq_file=/q/seq.fa",
                    "FAILED: Sorry: no network")
    assert_equal(_state_read(done + [failed], [data, seq], plain),
                 ("xray_analyzed", [predict], False))
    assert_equal(_state_read(done + [failed, failed], [data, seq], plain),
                 builds)
    assert_equal(_state_read(
        done + [failed, failed], [data, seq], plain,
        session_info={"session_blocked_programs": [predict]}), builds)
    # A program named that neither reading offers changes nothing
    for named in ("phenix.ligandfit", "phenix.polder"):
        assert_equal(
            _state_read(done, [data, seq],
                        asked([autosol], after_program=named))[2],
            False, named)


def test_an_analysis_that_failed_twice_with_a_program_skipped():
    """A skip of any program put the analysis of the data behind the
    session before.  It no longer does, and the analysis is tried
    again; after two failures in a row, where PLAN takes it out, the
    session goes on as it did."""
    files = ["/c/data.mtz", "/c/seq.fa"]
    failed = _entry("phenix.xtriage", "phenix.xtriage /c/data.mtz",
                    "FAILED: Sorry: bad column")
    skip = {"workflow_preferences": {"skip_programs": ["phenix.phaser"]}}
    again = ("xray_initial", ["phenix.xtriage"], False)
    for local in (False, True):
        assert_equal(_state_read([failed], files, skip, local=local),
                     again, local)
        assert_equal(
            _state_read([failed, failed], files, skip, local=local),
            ("xray_analyzed", ["phenix.predict_and_build"], True), local)
    # With nothing skipped the two readings are one: the session
    # stays where it was
    for history in ([failed], [failed, failed], [failed] * 3):
        assert_equal(_state_read(history, files), again, len(history))
        assert_equal(_state_read(history, files, {}), again, len(history))
    # A ligand that came with the input model put the analysis behind
    # the session as well (it counted as a ligand fitted in the
    # session), and after two failures it does again
    with_ligand = {"input_has_ligand": True}
    model = ["/c/data.mtz", "/c/model.pdb"]
    assert_equal(
        _state_read([failed, failed], model, session_info=with_ligand)[:2],
        ("xray_analyzed", ["phenix.model_vs_data"]))
    assert_equal(_state_read([failed, failed], model), again)


def test_a_run_ignored_twice_that_is_the_only_one_of_its_step():
    """A run that the client ignored is tried again.  Once the last
    runs of the program have all failed (PLAN takes the program out
    at that count) its ignored runs are read as runs that worked, as
    they were before an ignored run was told from one, and that does
    not change back when another program has run."""
    files = ["/c/data.mtz", "/c/seq.fa",
             "/c/AutoSol_run_1_/overall_best.pdb",
             "/c/AutoSol_run_1_/overall_best_denmod_map_coeffs.mtz",
             "/c/AutoSol_run_1_/overall_best_refine_data.mtz"]
    start = [
        _entry("phenix.xtriage", "phenix.xtriage /c/data.mtz", _WORKED,
               {"resolution": 2.0}),
        _entry("phenix.autosol",
               "phenix.autosol data=/c/data.mtz seq_file=/c/seq.fa",
               _WORKED, {"fom": 0.4})]

    def build(result):
        return _entry(
            "phenix.autobuild", "phenix.autobuild data=/c/AutoSol_run_1_/"
            "overall_best_refine_data.mtz seq_file=/c/seq.fa", result)

    ignored, failed = build("IGNORED: bad input"), build("FAILED: Sorry: x")
    again = ("xray_has_phases", ["phenix.autobuild"], False)
    worked = _state_read(start + [build(_WORKED)], files)
    assert_equal(worked[2], False)
    assert_not_in("phenix.autobuild", worked[1])
    assert_equal(_state_read(start + [ignored], files), again)
    for history in ([ignored, ignored], [ignored, failed],
                    [failed, ignored], [ignored] * 3):
        assert_equal(_state_read(start + history, files), worked, history)
    # A run that failed is a failure all the same
    for history in ([failed], [failed, failed]):
        assert_equal(_state_read(start + history, files), again, history)
    # An ignored run and then one that worked: a run that worked
    assert_equal(_state_read(start + [ignored, build(_WORKED)], files),
                 worked)
    # What another program does afterwards does not change the
    # reading back: the session goes on as after a build that worked
    # (the reading is that of the program's own runs)
    refined = _entry(
        "phenix.refine", "phenix.refine /c/AutoSol_run_1_/overall_best.pdb "
        "/c/AutoSol_run_1_/overall_best_refine_data.mtz", _WORKED,
        {"r_free": 0.30})
    after_a_build = _state_read(start + [build(_WORKED), refined], files)
    assert_not_in("phenix.autobuild", after_a_build[1])
    for history in ([ignored, ignored], [failed, ignored]):
        assert_equal(_state_read(start + history + [refined], files),
                     after_a_build, history)


def test_a_run_ignored_once_that_leaves_nothing_to_run():
    """Where a run that the client ignored once leaves a session
    with nothing to run, the whole session is read as before that
    status was known (the last resort), so that it goes on as it
    did."""
    files = ["/c/data.mtz", "/c/lig.cif"]
    phasing = _entry("phenix.autosol", "phenix.autosol data=/c/data.mtz",
                     "IGNORED: Unrecognized parameter")
    analysis = _entry("phenix.xtriage", "phenix.xtriage /c/data.mtz",
                      _WORKED, {"resolution": 2.0})
    as_before = _state_read(
        [dict(phasing, result=_WORKED), analysis], files)
    assert_equal(as_before, ("xray_has_phases", ["phenix.autobuild"], False))
    assert_equal(_state_read([phasing, analysis], files),
                 as_before[:2] + (True,))
    # ... and not where the present reading has a program to run
    files = files + ["/c/seq.fa"]
    state, programs, older = _state_read([phasing, analysis], files)
    assert_true(programs and not older, (state, programs, older))


def test_a_program_that_failed_before_another_ran_is_tried_again():
    """On the server, with autosol skipped: AutoBuild, which only the
    older reading of the skip offers, failed twice (a wrong path),
    then the present reading's own program failed twice.  The
    session goes on with AutoBuild, as it did: PLAN's guard counts
    the failures at the end of the history only."""
    files = ["/q/data.mtz", "/q/seq.fa"]
    directives = {"workflow_preferences": {
        "skip_programs": ["phenix.autosol"]}}
    analysis = _entry("phenix.xtriage", "phenix.xtriage /q/data.mtz",
                      _WORKED, {"resolution": 2.0})
    build = _entry(
        "phenix.autobuild",
        "phenix.autobuild data=/q/missing.mtz seq_file=/q/seq.fa",
        "FAILED: Sorry: input file does not exist")
    predict = _entry(
        "phenix.predict_and_build",
        "phenix.predict_and_build input_files.seq_file=/q/seq.fa",
        "FAILED: Sorry: no network")
    builds = ("xray_has_phases", ["phenix.autobuild"], True)
    predicts = ("xray_analyzed", ["phenix.predict_and_build"], False)
    for runs, read in (
            ([build, build, predict, predict], builds),
            ([build, build, predict, predict, build], builds),
            ([predict, predict], builds),
            # (where PLAN's guard leaves AutoBuild out, the present
            # reading stands)
            ([build, build], predicts),
            ([predict, predict, build, build], predicts),
            ([build, build, predict, predict, build, build], predicts),
            ([], predicts), ([predict], predicts)):
        assert_equal(_state_read([analysis] + runs, files, directives),
                     read, [run["program"] for run in runs])


def test_a_session_whose_programs_all_fail_comes_to_an_end():
    """On the server, with autosol skipped and every run failing: the
    session goes from the program of the present reading to the one
    of the older reading and back, as two programs of one step do,
    and comes to an end.  A program of the older reading is not
    offered again once it failed as often as the session-wide block
    allows (error_classifier.session_block_threshold), also where
    the failures were not classified."""
    from agent.error_classifier import (
        fails_in_a_row, session_block_threshold)
    files = ["/q/data.mtz", "/q/seq.fa"]
    directives = {"workflow_preferences": {
        "skip_programs": ["phenix.autosol"]}}
    predict, build = "phenix.predict_and_build", "phenix.autobuild"
    start = [_entry("phenix.xtriage", "phenix.xtriage /q/data.mtz",
                    _WORKED, {"resolution": 2.0})]

    def session(entry_of):
        # the programs of a session whose runs all fail, with PLAN's
        # guard; entry_of gives the entry of a run (the program, and
        # which run of it this is)
        history, ran = list(start), []
        for _cycle in range(40):
            offered = [
                program
                for program in _state_read(history, files, directives)[1]
                # (PLAN's guard)
                if program != "STOP"
                and not fails_in_a_row(history, program)]
            if not offered:
                break
            ran.append(offered[0])
            history.append(entry_of(offered[0], ran.count(offered[0])))
        return ran

    def named(program, _nth):
        return _entry(program, program + " x", "FAILED: Sorry: no")

    def later_by_the_command(program, nth):
        # the entries of AutoBuild after its second say which program
        # ran by their command alone
        return dict(named(program, nth),
                    program=program if program != build or nth <= 2 else "")

    def build_by_the_command(program, nth):
        # ... and every entry of AutoBuild
        return dict(named(program, nth),
                    program=program if program != build else "")

    for entry_of in (named, later_by_the_command):
        assert_equal(session(entry_of),
                     [predict, predict, build, build, predict, build,
                      build, predict, predict], entry_of.__name__)
    # (PLAN's guard does not see an entry with no program name, so
    # AutoBuild is run until the bound, which reads the command)
    assert_equal(session(build_by_the_command),
                 [predict, predict, build, build, build, build, predict,
                  predict])
    assert_equal(session_block_threshold(build), 4)


def test_when_the_older_reading_is_asked_for():
    """_or_read_as_before asks for the older reading of a skip and of
    a ligand in an input model only where the two readings can
    differ and the present one leaves nothing of its own to run, or
    AutoSol is skipped and a named program is left out, and takes it
    only if it offers more.  Not at the end of a workflow, and not
    at the stop that the user asked for."""
    from agent.workflow_state import (
        _given_up, _has_ended, _offered_by_plan, _or_read_as_before,
        _programs_left, _programs_named, _readings_can_differ)
    from agent.error_classifier import (
        fails_in_a_row, CONSECUTIVE_FAILURES_EXCLUDE)
    refine, build = "phenix.refine", "phenix.autobuild"
    ignored = _entry(build, "phenix.autobuild x", "IGNORED: no")
    failed = _entry(build, "phenix.autobuild x", "FAILED: Sorry: no")
    built = _entry(build, "phenix.autobuild x", _WORKED)
    other = _entry(refine, "phenix.refine x", _WORKED)
    calls = []

    def state(programs, skipped=(), step=None, **more):
        made = {"valid_programs": list(programs),
                "step_info": {"step": step},
                "context": {"done_by_skip": list(skipped)}}
        made.update(more)
        return made

    def older(programs):
        def as_before():
            calls.append(1)
            return state(programs)
        return as_before

    def never():
        raise AssertionError("the older reading was asked for")

    def after(program):
        return {"stop_conditions": {"after_program": program}}

    twice = CONSECUTIVE_FAILURES_EXCLUDE
    skip, no_autosol = ["phaser_done"], ["autosol_done"]
    # The two readings are one: never asked for
    for programs in ([], ["STOP"], [refine]):
        now = state(programs)
        assert_true(_or_read_as_before(now, never, [failed], None) is now)
    # The workflow has reached its end: never asked for.  (Nothing
    # but STOP at another step is a stuck session: below.)
    from agent.workflow_engine import END_STEPS
    assert_equal(END_STEPS, ("complete", "validate"))
    for step in END_STEPS:
        now = state(["STOP"], skip, step)
        assert_true(_or_read_as_before(now, never, [], None) is now)
        assert_true(
            _or_read_as_before(now, never, [], after(build)) is now)
        for programs in ([], ["STOP", refine], [refine]):
            assert_false(_has_ended(state(programs, skip, step)))
    for step in (None, "refine", "obtain_model", "analyze"):
        assert_false(_has_ended(state(["STOP"], skip, step)))
        now = state(["STOP"], skip, step)
        assert_true(_or_read_as_before(
            now, older([refine]), [], None)["read_as_before"])
        # ... nor at the stop that the user asked for, at any step
        now = state(["STOP"], skip, step, stop_asked_for_holds=True)
        assert_true(_has_ended(now))
        assert_true(
            _or_read_as_before(now, never, [], after(refine)) is now)
        assert_false(_has_ended(
            state([refine], skip, step, stop_asked_for_holds=True)))
    # Something of its own to run and nothing named is missing
    now = state([refine], skip)
    assert_true(_or_read_as_before(now, never, [ignored], None) is now)
    now = state([refine, build], no_autosol)
    assert_true(_or_read_as_before(now, never, [], after(build)) is now)
    # (the program of a stop that the step itself offers is the
    # session's own; one that only the directive added is not: below)
    now = state([refine], skip)
    assert_true(_or_read_as_before(now, never, [], after(refine)) is now)
    # Nothing of its own: the older reading, taken if it offers more
    for programs, history, more in (
            (["STOP"], [], {}), ([], [], {}),
            ([refine], [], {"added_by_directive": refine}),
            ([build], [failed] * twice, {}),
            ([build], [ignored] * twice, {}),
            # (what another program did since does not count)
            ([build], [failed] * twice + [other], {}),
            # (a run that the client ignored, with no skip)
            ([], [ignored], {})):
        skipped = [] if history == [ignored] else skip
        now = state(programs, skipped, **more)
        del calls[:]
        got = _or_read_as_before(
            now, older([refine, "phenix.molprobity"]), history, None)
        assert_equal(calls, [1], (programs, history))
        assert_equal(got.get("read_as_before"), True, (programs, history))
        assert_true(got is not now)
        del calls[:]
        same = _or_read_as_before(now, older(programs), history, None)
        assert_true(same is now, (programs, history))
        assert_false("read_as_before" in same)
    # The older state is taken for what it gives PLAN to offer
    # (_offered_by_plan: PLAN's guard, the failures at the end of
    # the history), as a session went on before: a program of it
    # that failed before another program ran is tried again
    refine_failed = _entry(refine, "phenix.refine x", "FAILED: no")
    for history, taken in (
            ([failed, failed, refine_failed, refine_failed], True),
            ([failed, failed, refine_failed, refine_failed, failed], True),
            ([refine_failed, refine_failed, failed, failed], False),
            ([failed, refine_failed, refine_failed, failed, failed], False),
            ([refine_failed, refine_failed], True),
            ([failed, failed, other, refine_failed, refine_failed], True)):
        now = state([refine], skip)
        got = _or_read_as_before(now, older([build]), history, None)
        assert_equal(bool(got.get("read_as_before")), taken, history)
        assert_equal(got is now, not taken, history)
    assert_equal(_offered_by_plan(state(["STOP", refine, build]), []),
                 [refine, build])
    assert_equal(_offered_by_plan(state([refine, build]), [failed] * 2),
                 [refine])
    assert_equal(
        _offered_by_plan(state([refine, build]), [failed, failed, other]),
        [refine, build])
    assert_equal(_offered_by_plan({}, None), [])
    # ... nor a program that failed as often as the session-wide
    # block allows, whatever ran between its runs
    from agent.error_classifier import session_block_threshold
    often = session_block_threshold(build)
    assert_equal(often, 4)
    assert_equal(
        _offered_by_plan(state([refine, build]), [failed, other] * often),
        [refine])
    assert_equal(
        _offered_by_plan(state([refine, build]),
                         [failed, other] * (often - 1)),
        [refine, build])
    # (... counted as a program is given up: by what the entry says
    # ran, also by its command alone, and by what says that a run
    # failed)
    unnamed = {"program": "", "command": "phenix.autobuild x",
               "result": "FAILED: no"}
    by_status = {"program": build, "command": "phenix.autobuild x",
                 "result": "", "status": "FAILED"}
    for run in (unnamed, by_status, ignored,
                dict(failed, program="PHENIX.AutoBuild")):
        assert_equal(
            _offered_by_plan(state([refine, build]), [run, other] * often),
            [refine], run)
        assert_equal(
            _offered_by_plan(state([refine, build]),
                             [run, other] * (often - 1)),
            [refine, build], run)
    assert_equal(
        _offered_by_plan(state([refine, build]),
                         [unnamed, other, by_status, other, ignored,
                          built, failed, other]),
        [refine])
    # (in any history: offered until the failed runs of AutoBuild, in
    # whatever form, are as many as that, and never after)
    import random
    rng = random.Random(5)
    failed_runs = [failed, unnamed, by_status, ignored]
    others = [built, other, _entry(refine, "phenix.refine x", "FAILED: no")]
    for _ in range(3000):
        history = [rng.choice(failed_runs if rng.random() < 0.5 else others)
                   for _ in range(rng.randrange(0, 12))]
        count = sum(1 for entry in history
                    if any(entry is run for run in failed_runs))
        offered = _offered_by_plan(state([refine, build]), history)
        assert_equal(build in offered,
                     count < often and not fails_in_a_row(history, build),
                     history)
    now = state([], skip)
    assert_true(_or_read_as_before(
        now, older([build]), [failed, other] * often, None) is now)
    assert_true(_or_read_as_before(
        now, older([build]), [failed, other] * (often - 1),
        None)["read_as_before"])
    # AutoSol skipped and a program named that is not offered: taken
    # if the older reading offers that program
    now = state([refine], no_autosol)
    del calls[:]
    got = _or_read_as_before(now, older([build]), [], after(build))
    assert_equal((calls, got.get("read_as_before")), ([1], True))
    del calls[:]
    got = _or_read_as_before(now, older([refine, "phenix.polder"]), [],
                             after(build))
    assert_equal(calls, [1])
    assert_true(got is now)
    # ... not for the skip of another program: what is named may be
    # offered a step later in the present reading
    now = state([refine], skip)
    assert_true(_or_read_as_before(now, never, [], after(build)) is now)
    # The pieces
    for context, history, differ in (
            ({}, [], False), ({}, None, False),
            ({"done_by_skip": []}, [failed, "text"], False),
            ({"done_by_skip": ["phaser_done"]}, [], True),
            ({}, [failed, ignored], True),
            ({"has_ligand_in_model": True}, [], True),
            ({"has_ligand_in_model": True, "has_ligand_fit": True}, [],
             False),
            ({"has_ligand_fit": True}, [], False)):
        assert_equal(_readings_can_differ(context, history), differ,
                     (context, history))
    # a ligand that came with the input model: the older reading is
    # asked for as for a skip
    now = state(["STOP"])
    now["context"]["has_ligand_in_model"] = True
    del calls[:]
    got = _or_read_as_before(now, older([refine]), [], None)
    assert_equal((calls, got.get("read_as_before")), ([1], True))
    from agent.workflow_engine import WorkflowEngine
    for as_before, ligand, fitted in ((True, True, True),
                                      (True, False, False)):
        context = WorkflowEngine().build_context(
            {}, {}, session_info={"input_has_ligand": ligand},
            read_as_before=as_before)
        assert_equal(bool(context.get("has_ligand_fit")), fitted,
                     (as_before, ligand))
    # A program is given up by its own last runs alone
    assert_equal(twice, 2)
    unnamed = {"program": "unknown", "command": "phenix.autobuild x",
               "result": "FAILED: no"}
    elsewhere = {"program": "unknown", "command": "x phenix.autobuild",
                 "result": "FAILED: no"}
    by_status = {"program": build, "command": "phenix.autobuild x",
                 "result": "", "status": "FAILED"}
    worked_by_status = dict(by_status, status="SUCCESS")
    no_word = dict(by_status, status="")
    for history, given_up in (
            ([], []), (None, []), ([failed], []), ([ignored], []),
            ([failed, failed], [build]), ([ignored, failed], [build]),
            ([failed, ignored], [build]), ([ignored] * 3, [build]),
            ([failed, failed, other], [build]),
            ([failed, other, ignored], [build]),
            ([failed, failed, built], []), ([failed, built, failed], []),
            ([built, failed, failed], [build]),
            (["text", failed, "text", failed], [build]),
            ([unnamed, unnamed], [build]), ([elsewhere, elsewhere], []),
            # an entry with no result is read by its status
            ([by_status, by_status], [build]),
            ([ignored, ignored, by_status], [build]),
            ([ignored, by_status], [build]),
            ([failed, failed, worked_by_status], []),
            ([failed, failed, no_word], [])):
        assert_equal(sorted(_given_up(history)), given_up, history)
    # ... by the rule that reads a failed run everywhere, whatever
    # the entries are: a failed run of a program that is given up
    # leaves it given up, a run of another program changes nothing,
    # and a run that worked takes the program back
    import random
    from agent.workflow_state import _run_failed
    rng = random.Random(11)
    entries = [failed, ignored, built, other, by_status, worked_by_status,
               no_word, unnamed,
               _entry(refine, "phenix.refine x", "FAILED: no"),
               {"program": refine, "command": "phenix.refine x",
                "result": "", "status": "FAILED"}]
    for _ in range(3000):
        history = [rng.choice(entries) for _ in range(rng.randrange(0, 9))]
        before = _given_up(history)
        entry = rng.choice(entries)
        after = _given_up(history + [entry])
        ran = build if "autobuild" in entry["command"] else refine
        has_failed = _run_failed(entry.get("result", ""), entry.get("status"))
        assert_equal(after.difference([ran]), before.difference([ran]),
                     (history, entry))
        if has_failed:
            assert_true(before.issubset(after), (history, entry))
            count = 0
            for earlier in reversed(history):
                if ("autobuild" in earlier["command"]) != (ran == build):
                    continue
                if not _run_failed(earlier.get("result", ""),
                                   earlier.get("status")):
                    break
                count += 1
            assert_equal(ran in after, count + 1 >= twice, (history, entry))
        else:
            assert_true(ran not in after, (history, entry))
    assert_equal(_programs_left(state(["STOP", refine, build]), []),
                 [refine, build])
    assert_equal(_programs_left(state([refine, build]), [failed] * 2),
                 [refine])
    assert_equal(
        _programs_left(state([refine, build]), [failed, failed, other]),
        [refine])
    assert_equal(_programs_left(state([build]), [failed]), [build])
    assert_equal(_programs_left({}, None), [])
    # (PLAN's own guard counts the last entries only, as it did)
    assert_false(fails_in_a_row([failed], build))
    assert_true(fails_in_a_row([failed, failed], build))
    assert_false(fails_in_a_row([failed, failed, other], build))
    assert_false(fails_in_a_row([failed, failed], refine))
    assert_equal(_programs_named(None), set())
    assert_equal(_programs_named("text"), set())
    assert_equal(_programs_named({
        "stop_conditions": {"after_program": build,
                            "start_with_program": refine,
                            "after_cycle": 3},
        "workflow_preferences": {"prefer_programs": ["phenix.polder"],
                                 "skip_programs": ["phenix.phaser"]},
        "program_settings": {"phenix.ligandfit": {}, "default": {}}}),
        set([build, refine, "phenix.polder", "phenix.ligandfit"]))


def test_the_state_says_what_the_stop_directive_did():
    """The state says whether the stop that the user asked for holds,
    and which program only the directive put on the list:
    _or_read_as_before reads both."""
    from agent.workflow_state import detect_workflow_state
    files = ["/c/data.mtz", "/c/model.pdb", "/c/refine_001.pdb",
             "/c/refine_001.mtz"]
    history = [
        _entry("phenix.xtriage", "phenix.xtriage /c/data.mtz", _WORKED,
               {"resolution": 2.0}),
        _entry("phenix.refine", "phenix.refine /c/model.pdb /c/data.mtz",
               _WORKED, {"r_free": 0.24})]

    def state(history, files, stop_conditions):
        return detect_workflow_state(
            history, files, analysis={},
            directives={"stop_conditions": stop_conditions},
            session_info={"experiment_type": "xray"}, files_local=False)

    asked = {"after_program": "phenix.refine", "stop_after_requested": True}
    stopped = state(history, files, asked)
    assert_equal(stopped["valid_programs"], ["STOP"])
    assert_equal(stopped["stop_asked_for_holds"], True)
    assert_equal(stopped["added_by_directive"], None)
    # (a hint of a plan is no stop; nor is a stop whose program has
    # not run)
    hint = state(history, files, {"after_program": "phenix.refine"})
    assert_equal(hint["stop_asked_for_holds"], False)
    assert_true(hint["valid_programs"] != ["STOP"])
    not_yet = state(history[:1], files[:2], asked)
    assert_equal(not_yet["stop_asked_for_holds"], False)
    assert_true("phenix.refine" in not_yet["valid_programs"])
    # The program of the stop, offered by the step itself or put on
    # the list by the directive alone
    own = state([], files[:2], {"after_program": "phenix.xtriage"})
    assert_equal(own["valid_programs"], ["phenix.xtriage"])
    assert_equal(own["added_by_directive"], None)
    added = state(history[:1], files[:2],
                  {"after_program": "phenix.molprobity"})
    assert_equal(added["valid_programs"][0], "phenix.molprobity")
    assert_equal(added["added_by_directive"], "phenix.molprobity")
    without = state(history[:1], files[:2], {})
    assert_not_in("phenix.molprobity", without["valid_programs"])
    assert_equal(without["added_by_directive"], None)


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
