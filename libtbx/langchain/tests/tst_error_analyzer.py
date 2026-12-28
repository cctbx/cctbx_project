"""
Tests for error_analyzer.py - Recoverable Error Handling.

This module tests the automatic error recovery system that detects
structured errors in PHENIX output and determines appropriate recovery
strategies.

Run with: python tests/tst_error_analyzer.py
"""

from __future__ import absolute_import, division, print_function

import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
    assert_equal, assert_true, assert_false, assert_none, assert_not_none,
    assert_in,
    run_tests_with_fail_fast
)

from agent.error_analyzer import ErrorAnalyzer, ErrorRecovery


# =============================================================================
# HELPER CLASSES
# =============================================================================

class MockSession:
    """Mock session for testing."""

    def __init__(self, data=None):
        self.data = data or {}

    def save(self):
        pass


# The two texts of the advice in a real agent run (2026-12-26, refinement
# of a placed lysozyme model against lyso2001_scala1.mtz): the user's own
# words as the session keeps them (raw_advice), and the language model's
# rewrite of them, which the client gives the analyser as project_advice.
LIVE_RAW_ADVICE = 'User instructions:\nThe model placed_model.pdb is already placed in the cell, so do not run molecular replacement. Refine it against the data in lyso2001_scala1.mtz. Then stop.'

LIVE_REWRITTEN_ADVICE = """1. **Input Files Found**: placed_model.pdb, lyso2001_scala1.mtz

2. **Experiment Type**: X-ray crystallography, refinement only. The model is already placed in the cell, so molecular replacement is explicitly excluded. The data appear to be lysozyme, based on the filename.

3. **Primary Goal**: Refine the pre-placed model (placed_model.pdb) against the reflection data in lyso2001_scala1.mtz, for example with phenix.refine. Do not run molecular replacement or any other phasing step.

4. **Key Parameters**:
   - Wavelength: Not mentioned
   - Resolution limit: Not mentioned (use the full resolution of the data)
   - Number of expected sites: Not applicable
   - Heavy atom type: Not applicable
   - Space group: Not mentioned (take it from the MTZ and model)

5. **Program Parameters**:
   None

6. **Special Instructions**:
   - Do NOT run molecular replacement (Phaser or similar), because the model is already positioned in the unit cell.
   - Use placed_model.pdb directly as the starting model for refinement.
   - If the MTZ lacks R-free flags, generate them (generate_rfree_flags=True) as needed for refinement.
   - No ligands, quality targets or extra atom types were specified.

7. **Stop Condition**: None"""

AMBIGUOUS_REFINE_LOG = """
Multiple equally suitable arrays of observed xray data found.

Possible choices:
  /data/lyso2001_scala1.mtz:IMEAN_CuKa,SIGIMEAN_CuKa
  /data/lyso2001_scala1.mtz:I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged

Please use miller_array.labels.name
to specify an unambiguous substring of the target label.
"""


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

def create_analyzer():
    """Create an ErrorAnalyzer instance."""
    return ErrorAnalyzer()


def get_error_def(analyzer, error_type="ambiguous_data_labels"):
    """Get error definition from config."""
    return analyzer._config.get("errors", {}).get(error_type, {})


# =============================================================================
# ERROR DETECTION TESTS
# =============================================================================

def test_detect_ambiguous_data_error_standard():
    """Test detection of standard ambiguous data labels error."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays of observed xray data found.

    Possible choices:
      /path/data.mtz:IMEAN_CuKa,SIGIMEAN_CuKa
      /path/data.mtz:I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-)

    Please use scaling.input.xray_data.obs_labels
    to specify an unambiguous substring of the target label.
    """

    error_type = analyzer._detect_error_type(log)
    assert_equal(error_type, "ambiguous_data_labels")


def test_detect_ambiguous_data_error_multiline_keyword():
    """Test detection when keyword is on separate line."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays found.

    Please use
    obs_labels
    to specify an unambiguous substring.
    """

    error_type = analyzer._detect_error_type(log)
    assert_equal(error_type, "ambiguous_data_labels")


def test_no_error_detected_success_log():
    """Test that successful logs don't trigger false positives."""
    analyzer = create_analyzer()
    log = """
    phenix.autosol completed successfully.
    R-factor = 0.20
    Final model contains 150 residues.
    """

    error_type = analyzer._detect_error_type(log)
    assert_none(error_type)


def test_no_error_detected_unrelated_failure():
    """Test that unrelated failures don't match."""
    analyzer = create_analyzer()
    log = """
    FATAL ERROR: File not found: model.pdb
    Program terminated with error code 1.
    """

    error_type = analyzer._detect_error_type(log)
    assert_none(error_type)


# =============================================================================
# KEYWORD EXTRACTION TESTS
# =============================================================================

def test_extract_full_keyword():
    """Test extraction of full parameter path."""
    analyzer = create_analyzer()
    error_def = get_error_def(analyzer)
    log = """
    Multiple equally suitable arrays found.
    Possible choices:
      /data/test.mtz:IMEAN,SIGIMEAN
    Please use scaling.input.xray_data.obs_labels
    to specify an unambiguous substring.
    """

    info = analyzer._extract_ambiguous_labels_info(log, error_def)

    assert_not_none(info)
    assert_equal(info.get("keyword"), "scaling.input.xray_data.obs_labels")


def test_extract_simple_keyword():
    """Test extraction of simple keyword."""
    analyzer = create_analyzer()
    error_def = get_error_def(analyzer)
    log = """
    Ambiguous data labels detected.
    Possible choices:
      /data/test.mtz:IMEAN,SIGIMEAN
    Please use obs_labels to specify.
    """

    info = analyzer._extract_ambiguous_labels_info(log, error_def)

    assert_not_none(info)
    assert_in("keyword", info)


# =============================================================================
# CHOICE EXTRACTION TESTS
# =============================================================================

def test_extract_two_choices():
    """Test extraction of two label choices."""
    analyzer = create_analyzer()
    error_def = get_error_def(analyzer)
    log = """
    Possible choices:
      /data/test.mtz:IMEAN_CuKa,SIGIMEAN_CuKa
      /data/test.mtz:I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-)

    Please use obs_labels to specify.
    """

    info = analyzer._extract_ambiguous_labels_info(log, error_def)

    assert_not_none(info)
    assert_equal(len(info["choices"]), 2)
    assert_in("IMEAN_CuKa,SIGIMEAN_CuKa", info["choices"])
    assert_in("I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-)", info["choices"])


def test_extract_affected_file():
    """Test extraction of affected file path."""
    analyzer = create_analyzer()
    error_def = get_error_def(analyzer)
    log = """
    Possible choices:
      /data/experiment/lyso.mtz:IMEAN,SIGIMEAN
      /data/experiment/lyso.mtz:I(+),SIGI(+)
    """

    info = analyzer._extract_ambiguous_labels_info(log, error_def)

    assert_not_none(info)
    assert_equal(info["affected_file"], "/data/experiment/lyso.mtz")


def test_extract_no_choices_returns_none():
    """Test that no choices returns None."""
    analyzer = create_analyzer()
    error_def = get_error_def(analyzer)
    log = """
    Some error without choice lines.
    Please use obs_labels to specify.
    """

    info = analyzer._extract_ambiguous_labels_info(log, error_def)
    assert_none(info)


# =============================================================================
# LABEL CLASSIFICATION TESTS
# =============================================================================

def test_anomalous_label_plus_minus():
    """Test detection of (+)/(-) anomalous labels."""
    analyzer = create_analyzer()
    labels = [
        "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-)",
        "F(+),SIGF(+),F(-),SIGF(-)",
        "I(+),SIGI(+)",
    ]

    for label in labels:
        assert_true(analyzer._is_anomalous_label(label),
            f"Expected {label} to be detected as anomalous")


def test_anomalous_label_dano():
    """Test detection of DANO labels."""
    analyzer = create_analyzer()
    assert_true(analyzer._is_anomalous_label("DANO,SIGDANO"))


def test_anomalous_label_anom_suffix():
    """Test detection of *anom labels."""
    analyzer = create_analyzer()
    assert_true(analyzer._is_anomalous_label("I_anom,SIGI_anom"))
    assert_true(analyzer._is_anomalous_label("Fanom,SIGFanom"))


def test_merged_label_imean():
    """Test detection of IMEAN merged labels."""
    analyzer = create_analyzer()
    merged_labels = [
        "IMEAN_CuKa,SIGIMEAN_CuKa",
        "IMEAN,SIGIMEAN",
    ]

    for label in merged_labels:
        assert_true(analyzer._is_merged_label(label),
            f"Expected {label} to be detected as merged")


def test_merged_label_fmean():
    """Test detection of FMEAN merged labels."""
    analyzer = create_analyzer()
    assert_true(analyzer._is_merged_label("FMEAN,SIGFMEAN"))


def test_merged_label_fobs():
    """Test detection of F_obs merged labels."""
    analyzer = create_analyzer()
    assert_true(analyzer._is_merged_label("F_obs,SIGF_obs"))


def test_label_neither_returns_false():
    """Test that unclassified labels return False for both."""
    analyzer = create_analyzer()
    weird_label = "CUSTOM_COLUMN_XYZ"

    assert_false(analyzer._is_anomalous_label(weird_label))
    assert_false(analyzer._is_merged_label(weird_label))


# =============================================================================
# PROGRAM DATA PREFERENCE TESTS
# =============================================================================

def test_autosol_needs_anomalous():
    """Test that autosol prefers anomalous data."""
    analyzer = create_analyzer()
    needs_anom = analyzer._needs_anomalous_data("phenix.autosol", {})
    assert_true(needs_anom)


def test_hyss_needs_anomalous():
    """Test that hyss prefers anomalous data."""
    analyzer = create_analyzer()
    needs_anom = analyzer._needs_anomalous_data("phenix.hyss", {})
    assert_true(needs_anom)


def test_refine_prefers_merged():
    """Test that refine prefers merged data (doesn't need anomalous)."""
    analyzer = create_analyzer()
    needs_anom = analyzer._needs_anomalous_data("phenix.refine", {})
    assert_false(needs_anom)


def test_phaser_prefers_merged():
    """Test that phaser prefers merged data (doesn't need anomalous)."""
    analyzer = create_analyzer()
    needs_anom = analyzer._needs_anomalous_data("phenix.phaser", {})
    assert_false(needs_anom)


def test_needs_anomalous_with_experiment_type_none():
    """experiment_type None (the session default) is treated as no
    experiment type."""
    analyzer = create_analyzer()
    # the context that phenix.ai_agent builds before the experiment type is set
    context = {"project_advice": "", "history": [], "experiment_type": None}
    needs_anom = analyzer._needs_anomalous_data("phenix.xtriage", context)
    assert_false(needs_anom,
                 "xtriage, experiment_type None: got %r" % (needs_anom,))
    context["experiment_type"] = "SAD"
    needs_anom = analyzer._needs_anomalous_data("phenix.xtriage", context)
    assert_true(needs_anom,
                "xtriage, experiment_type SAD: got %r" % (needs_anom,))
    # the recovery is found with experiment_type None
    log = """
    Multiple equally suitable arrays of observed xray data found.

    Possible choices:
      /data/lyso.mtz:IMEAN_CuKa,SIGIMEAN_CuKa
      /data/lyso.mtz:I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-)

    Please use scaling.input.xray_data.obs_labels
    to specify an unambiguous substring of the target label.
    """
    # (phenix.refine: phenix.xtriage takes the anomalous array whenever
    # there is one, test_xtriage_takes_the_anomalous_array_when_there_is_one)
    context["experiment_type"] = None
    recovery = analyzer.analyze(log_text=log, program="phenix.refine",
                                context=context, session=MockSession({}))
    assert_not_none(recovery, "no recovery with experiment_type None")
    assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa",
                 "choice with experiment_type None")


def test_needs_anomalous_with_project_advice_none():
    """project_advice None is treated as empty advice."""
    analyzer = create_analyzer()
    needs_anom = analyzer._needs_anomalous_data(
        "phenix.xtriage", {"project_advice": None})
    assert_false(needs_anom,
                 "xtriage, project_advice None: got %r" % (needs_anom,))
    needs_anom = analyzer._needs_anomalous_data(
        "phenix.xtriage", {"project_advice": None, "experiment_type": "sad"})
    assert_true(needs_anom,
                "xtriage, advice None, type sad: got %r" % (needs_anom,))


# =============================================================================
# LABEL RESOLUTION TESTS
# =============================================================================

def test_select_anomalous_for_autosol():
    """Test that autosol selects anomalous labels."""
    analyzer = create_analyzer()
    error_info = {
        "keyword": "obs_labels",
        "choices": ["IMEAN,SIGIMEAN", "I(+),SIGI(+),I(-),SIGI(-)"],
        "affected_file": "/path/data.mtz"
    }

    recovery = analyzer._resolve_ambiguous_labels(
        error_info, "phenix.autosol", {}
    )

    assert_not_none(recovery)
    assert_in("(+)", recovery.selected_choice)


def test_select_merged_for_refine():
    """Test that refine selects merged labels."""
    analyzer = create_analyzer()
    error_info = {
        "keyword": "obs_labels",
        "choices": ["IMEAN,SIGIMEAN", "I(+),SIGI(+),I(-),SIGI(-)"],
        "affected_file": "/path/data.mtz"
    }

    recovery = analyzer._resolve_ambiguous_labels(
        error_info, "phenix.refine", {}
    )

    assert_not_none(recovery)
    assert_in("IMEAN", recovery.selected_choice)


def test_fallback_when_no_matching_type():
    """Test fallback to first choice when no matching type."""
    analyzer = create_analyzer()
    error_info = {
        "keyword": "obs_labels",
        "choices": ["CUSTOM_LABEL1", "CUSTOM_LABEL2"],
        "affected_file": "/path/data.mtz"
    }

    recovery = analyzer._resolve_ambiguous_labels(
        error_info, "phenix.refine", {}
    )

    assert_not_none(recovery)
    assert_equal(recovery.selected_choice, "CUSTOM_LABEL1")


# =============================================================================
# RETRY LIMITS TESTS
# =============================================================================

def test_allow_first_retry():
    """Test that first retry is allowed."""
    analyzer = create_analyzer()
    session = MockSession({"recovery_attempts": {}})

    can_retry, reason = analyzer._check_retry_limits(
        session, "ambiguous_data_labels"
    )

    assert_true(can_retry)
    assert_none(reason)


def test_allow_second_retry():
    """Test that second retry is allowed."""
    analyzer = create_analyzer()
    session = MockSession({
        "recovery_attempts": {
            "ambiguous_data_labels": {"count": 1}
        }
    })

    can_retry, reason = analyzer._check_retry_limits(
        session, "ambiguous_data_labels"
    )

    assert_true(can_retry)


def test_deny_after_max_retries():
    """Test that we deny after max retries."""
    analyzer = create_analyzer()
    session = MockSession({
        "recovery_attempts": {
            "ambiguous_data_labels": {"count": 3}
        }
    })

    can_retry, reason = analyzer._check_retry_limits(
        session, "ambiguous_data_labels"
    )

    assert_false(can_retry)
    assert_in("Max", reason)


def test_retry_tracking_increments():
    """Test that retry tracking increments correctly."""
    analyzer = create_analyzer()
    session = MockSession({})

    analyzer._update_retry_tracking(
        session, "ambiguous_data_labels", "/path/data.mtz", "I_CuKa(+)"
    )

    attempts = session.data["recovery_attempts"]["ambiguous_data_labels"]
    assert_equal(attempts["count"], 1)
    assert_in("/path/data.mtz", attempts["files_tried"])


# =============================================================================
# FULL RECOVERY FLOW TESTS
# =============================================================================

def test_full_analyze_flow_autosol():
    """Test complete analyze() call for autosol."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays of observed xray data found.

    Possible choices:
      /data/lyso.mtz:IMEAN_CuKa,SIGIMEAN_CuKa
      /data/lyso.mtz:I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-)

    Please use scaling.input.xray_data.obs_labels
    to specify an unambiguous substring of the target label.
    """

    session = MockSession({})

    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.autosol",
        context={"project_advice": "MRSAD phasing"},
        session=session
    )

    assert_not_none(recovery)
    assert_equal(recovery.error_type, "ambiguous_data_labels")
    assert_equal(recovery.retry_program, "phenix.autosol")
    assert_in("I_CuKa(+)", recovery.selected_choice)

    # Check flags contain the right parameter
    assert_in("scaling.input.xray_data.obs_labels", recovery.flags)
    assert_equal(recovery.flags["scaling.input.xray_data.obs_labels"], "I_CuKa(+)")


def test_full_analyze_flow_refine():
    """Test complete analyze() call for refine."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays found.

    Possible choices:
      /data/data.mtz:IMEAN,SIGIMEAN
      /data/data.mtz:I(+),SIGI(+),I(-),SIGI(-)

    Please use obs_labels to specify.
    """

    session = MockSession({})

    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.refine",
        context={},
        session=session
    )

    assert_not_none(recovery)
    assert_in("IMEAN", recovery.selected_choice)


def test_returns_none_for_non_recoverable():
    """Test that non-recoverable errors return None."""
    analyzer = create_analyzer()
    log = "FATAL ERROR: Model file not found"

    session = MockSession({})

    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.refine",
        context={},
        session=session
    )

    assert_none(recovery)


def test_returns_none_after_max_retries():
    """Test that analyze returns None after max retries."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays found.
    Possible choices:
      /data/data.mtz:IMEAN,SIGIMEAN
    Please use obs_labels to specify.
    """

    session = MockSession({
        "recovery_attempts": {
            "ambiguous_data_labels": {"count": 3}
        }
    })

    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.refine",
        context={},
        session=session
    )

    assert_none(recovery)


# =============================================================================
# GET SUGGESTION TESTS
# =============================================================================

def test_suggestion_for_ambiguous_labels():
    """Test that suggestion is generated for ambiguous labels."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays found.
    Possible choices:
      /data/data.mtz:IMEAN,SIGIMEAN
      /data/data.mtz:I(+),SIGI(+)
    Please use obs_labels to specify.
    """

    suggestion = analyzer.get_suggestion(log, "phenix.refine")

    assert_not_none(suggestion)
    assert_in("obs_labels", suggestion)
    assert_in("IMEAN", suggestion)


def test_no_suggestion_for_unrecoverable():
    """Test that no suggestion is generated for unrecoverable errors."""
    analyzer = create_analyzer()
    log = "FATAL ERROR: Something went wrong"

    suggestion = analyzer.get_suggestion(log, "phenix.refine")
    assert_none(suggestion)


# =============================================================================
# ERROR RECOVERY DATACLASS TESTS
# =============================================================================

def test_create_error_recovery():
    """Test creating an ErrorRecovery instance."""
    recovery = ErrorRecovery(
        error_type="ambiguous_data_labels",
        affected_file="/path/to/data.mtz",
        flags={"obs_labels": "I(+)"},
        reason="Selected anomalous data",
        retry_program="phenix.autosol",
        selected_choice="I(+),SIGI(+)",
        all_choices=["IMEAN,SIGIMEAN", "I(+),SIGI(+)"],
        selected_label="I(+)",
        selected_label_pair="I(+),SIGI(+)"
    )

    assert_equal(recovery.error_type, "ambiguous_data_labels")
    assert_equal(recovery.flags["obs_labels"], "I(+)")
    assert_equal(len(recovery.all_choices), 2)
    assert_equal(recovery.selected_label, "I(+)")
    assert_equal(recovery.selected_label_pair, "I(+),SIGI(+)")


def test_error_recovery_label_fields_default_empty():
    """Test that selected_label fields default to empty strings."""
    recovery = ErrorRecovery(
        error_type="ambiguous_data_labels",
        affected_file="/path/to/data.mtz",
        flags={"obs_labels": "I(+)"},
        reason="test",
        retry_program="phenix.refine",
        selected_choice="I(+),SIGI(+)",
    )
    assert_equal(recovery.selected_label, "")
    assert_equal(recovery.selected_label_pair, "")


def test_full_analyze_populates_label_fields():
    """Test that analyze() populates selected_label and selected_label_pair."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays found.

    Possible choices:
      /data/toxd.mtz:FTOXD3,SIGFTOXD3
      /data/toxd.mtz:FAU20,SIGFAU20

    Please use scaling.input.xray_data.obs_labels to specify.
    """

    session = MockSession({})
    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.xtriage",
        context={},
        session=session
    )

    assert_not_none(recovery)
    assert_equal(recovery.selected_label, "FTOXD3")
    assert_equal(recovery.selected_label_pair, "FTOXD3,SIGFTOXD3")


# =============================================================================
# EXPERIMENTAL PHASES TESTS
# =============================================================================

def test_detect_ambiguous_experimental_phases():
    """Test detection of ambiguous experimental phases error."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays of experimental phases found.

    Possible choices:
      /Users/terwill/unix/run_examples/nsf-d2-sad/AutoSol_run_1_/overall_best_refine_data.mtz:HLAM,HLBM,HLCM,HLDM
      /Users/terwill/unix/run_examples/nsf-d2-sad/AutoSol_run_1_/overall_best_refine_data.mtz:HLanomA,HLanomB,HLanomC,HLanomD

    Please use miller_array.labels.name.
    to specify an unambiguous substring of the target label.

    Sorry: Multiple equally suitable arrays of experimental phases found.
    """

    error_type = analyzer._detect_error_type(log)
    assert_equal(error_type, "ambiguous_experimental_phases")


def test_extract_experimental_phases_choices():
    """Test extraction of HL coefficient choices."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays of experimental phases found.

    Possible choices:
      /path/to/data.mtz:HLAM,HLBM,HLCM,HLDM
      /path/to/data.mtz:HLanomA,HLanomB,HLanomC,HLanomD

    Please use miller_array.labels.name.
    to specify an unambiguous substring of the target label.
    """

    error_def = get_error_def(analyzer, "ambiguous_experimental_phases")
    error_info = analyzer._extract_ambiguous_labels_info(log, error_def, "ambiguous_experimental_phases")

    assert_not_none(error_info)
    assert_equal(len(error_info["choices"]), 2)
    assert_in("HLAM,HLBM,HLCM,HLDM", error_info["choices"])
    assert_in("HLanomA,HLanomB,HLanomC,HLanomD", error_info["choices"])


def test_extract_experimental_phases_keyword():
    """Test extraction of miller_array.labels.name keyword."""
    analyzer = create_analyzer()
    log = """
    Multiple equally suitable arrays of experimental phases found.

    Possible choices:
      /path/to/data.mtz:HLAM,HLBM,HLCM,HLDM

    Please use miller_array.labels.name.
    to specify an unambiguous substring of the target label.
    """

    error_def = get_error_def(analyzer, "ambiguous_experimental_phases")
    error_info = analyzer._extract_ambiguous_labels_info(log, error_def, "ambiguous_experimental_phases")

    assert_not_none(error_info)
    assert_equal(error_info["keyword"], "miller_array.labels.name")


def test_resolve_experimental_phases_for_refine():
    """Test that phenix.refine selects standard (non-anomalous) HL coefficients."""
    analyzer = create_analyzer()

    error_info = {
        "keyword": "miller_array.labels.name",
        "choices": ["HLAM,HLBM,HLCM,HLDM", "HLanomA,HLanomB,HLanomC,HLanomD"],
        "affected_file": "/path/to/data.mtz"
    }

    recovery = analyzer._resolve_ambiguous_phases(
        error_info,
        program="phenix.refine",
        context={}
    )

    assert_not_none(recovery)
    assert_equal(recovery.error_type, "ambiguous_experimental_phases")
    assert_equal(recovery.flags["miller_array.labels.name"], "HLAM")
    assert_in("standard", recovery.reason.lower())


def test_resolve_experimental_phases_for_autosol():
    """Test that phenix.autosol selects anomalous HL coefficients."""
    analyzer = create_analyzer()

    error_info = {
        "keyword": "miller_array.labels.name",
        "choices": ["HLAM,HLBM,HLCM,HLDM", "HLanomA,HLanomB,HLanomC,HLanomD"],
        "affected_file": "/path/to/data.mtz"
    }

    recovery = analyzer._resolve_ambiguous_phases(
        error_info,
        program="phenix.autosol",
        context={}
    )

    assert_not_none(recovery)
    assert_equal(recovery.flags["miller_array.labels.name"], "HLanomA")
    assert_in("anomalous", recovery.reason.lower())


def test_is_anomalous_hl():
    """Test anomalous HL coefficient detection."""
    analyzer = create_analyzer()

    assert_true(analyzer._is_anomalous_hl("HLanomA,HLanomB,HLanomC,HLanomD"))
    assert_true(analyzer._is_anomalous_hl("HLanom"))
    assert_false(analyzer._is_anomalous_hl("HLAM,HLBM,HLCM,HLDM"))
    assert_false(analyzer._is_anomalous_hl("HLA,HLB,HLC,HLD"))


def test_full_experimental_phases_recovery():
    """Test full recovery flow for experimental phases error."""
    analyzer = create_analyzer()
    session = MockSession()

    log = """
    Multiple equally suitable arrays of experimental phases found.

    Possible choices:
      /path/to/data.mtz:HLAM,HLBM,HLCM,HLDM
      /path/to/data.mtz:HLanomA,HLanomB,HLanomC,HLanomD

    Please use miller_array.labels.name.
    to specify an unambiguous substring of the target label.
    """

    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.refine",
        context={},
        session=session
    )

    assert_not_none(recovery)
    assert_equal(recovery.error_type, "ambiguous_experimental_phases")
    assert_equal(recovery.retry_program, "phenix.refine")
    assert_equal(recovery.flags["miller_array.labels.name"], "HLAM")
    assert_equal(recovery.affected_file, "/path/to/data.mtz")


# =============================================================================
# v119.H17: strip_parameter resolution tests
# =============================================================================
#
# H17 adds the `missing_phib_input_map_file` recovery (autobuild given
# a map_file= MTZ lacking PHIB phase columns) and wires the generic
# `strip_parameter` resolution that was declared in YAML for
# `rfree_flags_mismatch` but had no code dispatch before H17.
#
# Tests below cover:
#   - Detection of the exact lysozyme-MRSAD error message
#   - ErrorRecovery.strip_flags content
#   - ErrorRecovery.flags stays empty (no spurious additions)
#   - rfree_flags_mismatch retroactive resolution (bonus side benefit)
#   - Pattern variants
#   - False-positive guard: "input_map_file" mention in unrelated
#     contexts (without PHIB) must NOT trigger the H17 recovery
# =============================================================================

H17_LYSOZYME_LOG = """
Running: phenix.autobuild data=.../overall_best_refine_data.mtz \
seq_file=.../hewl.seq model=.../1fkq_prot.pdb \
map_file=.../lyso2001_scala1.mtz rebuild_in_place=False nproc=4

Sorry:
Sorry, PHIB is required for input_map_file
( ['F_CuKa', 'None', 'None'] supplied for ['FP', 'PHIB', 'FOM'])
"""


def test_h17_detect_phib_missing_from_lysozyme_log():
    """Detection of the exact PHIB-missing error from Tom's lysozyme-MRSAD run."""
    analyzer = create_analyzer()
    error_type = analyzer._detect_error_type(H17_LYSOZYME_LOG)
    assert_equal(error_type, "missing_phib_input_map_file")


def test_h17_recovery_strips_map_file_flags():
    """Recovery for PHIB error includes the expected flag prefixes to strip."""
    analyzer = create_analyzer()
    session = MockSession({"recovery_attempts": {}})

    recovery = analyzer.analyze(
        log_text=H17_LYSOZYME_LOG,
        program="phenix.autobuild",
        context={},
        session=session,
    )

    assert_not_none(recovery)
    assert_equal(recovery.error_type, "missing_phib_input_map_file")
    assert_equal(recovery.retry_program, "phenix.autobuild")
    # All three PHIL variants for the slot must be in strip_flags
    assert_in("map_file", recovery.strip_flags)
    assert_in("input_map_file", recovery.strip_flags)
    assert_in("input_files.map_file", recovery.strip_flags)


def test_h17_recovery_does_not_add_flags():
    """strip_parameter recoveries leave .flags empty — they only remove,
    never add."""
    analyzer = create_analyzer()
    session = MockSession({"recovery_attempts": {}})

    recovery = analyzer.analyze(
        log_text=H17_LYSOZYME_LOG,
        program="phenix.autobuild",
        context={},
        session=session,
    )

    assert_not_none(recovery)
    assert_equal(recovery.flags, {},
                 "strip_parameter recovery must not populate .flags")


def test_h17_false_positive_input_map_file_without_phib():
    """A log mentioning 'input_map_file' in an unrelated context
    (WITHOUT 'PHIB') must NOT trigger missing_phib_input_map_file.

    This is the false-positive guard Gemini specifically asked for:
    a loose match on just 'input_map_file' or 'required for
    input_map_file' (without the PHIB anchor) would false-positive
    on unrelated PHENIX validation errors that mention the slot in
    other contexts.
    """
    analyzer = create_analyzer()
    # Realistic unrelated error that mentions input_map_file but NOT PHIB
    log = """
    Sorry, please check your input_map_file path — the file
    appears to be missing or unreadable.  Verify the path exists.
    """

    error_type = analyzer._detect_error_type(log)
    assert_true(error_type != "missing_phib_input_map_file",
                "Unrelated 'input_map_file' message should NOT trigger "
                "missing_phib_input_map_file; got error_type=%r" % error_type)


def test_h17_rfree_flags_mismatch_now_resolves():
    """Regression for the bonus retroactive fix: H17 wires the generic
    strip_parameter dispatch, which retroactively resolves
    rfree_flags_mismatch (previously declared in YAML but unimplemented).
    """
    analyzer = create_analyzer()
    session = MockSession({"recovery_attempts": {}})

    log = """
    Sorry, please resolve the R-free flags mismatch.
    The input MTZ already contains R-free flags.
    """

    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.refine",
        context={},
        session=session,
    )

    assert_not_none(recovery)
    assert_equal(recovery.error_type, "rfree_flags_mismatch")
    # Should strip the generate flag (both variants from YAML)
    assert_in("xray_data.r_free_flags.generate=True", recovery.strip_flags)
    assert_in("xray_data.r_free_flags.generate", recovery.strip_flags)
    assert_equal(recovery.flags, {})


def test_h17_phib_pattern_variant_with_spacing():
    """The second YAML pattern 'PHIB.*required.*input_map_file' allows
    for wording variants (different word ordering, extra spaces).
    Ensures the detector isn't overly literal."""
    analyzer = create_analyzer()
    # Variant with different spacing — DOTALL means .* spans newlines
    log = """
    Sorry, PHIB column is required for the input_map_file parameter
    in autobuild.  Got Fobs only.
    """

    error_type = analyzer._detect_error_type(log)
    assert_equal(error_type, "missing_phib_input_map_file")


def test_h17_strip_flags_field_default_empty_list():
    """ErrorRecovery.strip_flags defaults to an empty list for
    backward compatibility with existing recoveries
    (ambiguous_data_labels, ambiguous_experimental_phases) that
    don't strip anything."""
    analyzer = create_analyzer()
    session = MockSession({"recovery_attempts": {}})

    log = """
    Multiple equally suitable arrays of observed xray data found.
    Possible choices:
      /path/data.mtz:IMEAN,SIGIMEAN
      /path/data.mtz:I(+),SIGI(+),I(-),SIGI(-)
    Please use scaling.input.xray_data.obs_labels
    to specify an unambiguous substring.
    """

    recovery = analyzer.analyze(
        log_text=log,
        program="phenix.xtriage",
        context={},
        session=session,
    )

    assert_not_none(recovery)
    assert_equal(recovery.error_type, "ambiguous_data_labels")
    # Existing recoveries should have empty strip_flags (no behavior change)
    assert_equal(recovery.strip_flags, [],
                 "Pre-H17 recoveries should have empty strip_flags")


# =============================================================================
# LABELS AND THE FILE THEY ARE IN
# =============================================================================

MIXED_DATA_LOG = """
Sorry: Multiple equally suitable arrays of observed xray data found.

Possible choices:
  /project/native.mtz:FP,SIGFP
  /project/peak.mtz:I(+),SIGI(+),I(-),SIGI(-)

Please use scaling.input.xray_data.obs_labels
to specify an unambiguous substring of the target label.
"""


def test_recovery_file_is_the_file_with_the_selected_data_labels():
    """The recovery is recorded for the file that lists the chosen labels,
    not for the first file in the message."""
    analyzer = create_analyzer()
    session = MockSession({"recovery_attempts": {}})
    recovery = analyzer.analyze(
        MIXED_DATA_LOG, "phenix.autosol", {}, session)
    assert_not_none(recovery)
    assert_equal(recovery.selected_label, "I(+)")
    assert_equal(recovery.affected_file, "/project/peak.mtz")
    tried = session.data["recovery_attempts"]["ambiguous_data_labels"]
    assert_equal(list(tried["files_tried"]), ["/project/peak.mtz"])
    # merged data are wanted for refinement: they are in the first file
    recovery = analyzer.analyze(
        MIXED_DATA_LOG, "phenix.refine", {},
        MockSession({"recovery_attempts": {}}))
    assert_equal(recovery.selected_label, "FP")
    assert_equal(recovery.affected_file, "/project/native.mtz")


def test_recovery_file_is_the_file_with_the_selected_phase_labels():
    analyzer = create_analyzer()
    error_info = {
        "keyword": "miller_array.labels.name",
        "choices": ["HLanomA,HLanomB,HLanomC,HLanomD",
                    "HLAM,HLBM,HLCM,HLDM"],
        "affected_file": "/project/anom.mtz",
        "choice_details": [
            ("/project/anom.mtz", "HLanomA,HLanomB,HLanomC,HLanomD"),
            ("/project/phases.mtz", "HLAM,HLBM,HLCM,HLDM")],
    }
    recovery = analyzer._resolve_ambiguous_phases(
        error_info, "phenix.refine", {})
    assert_equal(recovery.selected_label, "HLAM")
    assert_equal(recovery.affected_file, "/project/phases.mtz")


def test_recovery_file_when_two_files_list_the_same_labels():
    """Labels cannot tell the files apart: the first one, as before."""
    analyzer = create_analyzer()
    error_info = {
        "keyword": "obs_labels",
        "choices": ["FP,SIGFP", "FP,SIGFP"],
        "affected_file": "/project/a.mtz",
        "choice_details": [("/project/a.mtz", "FP,SIGFP"),
                           ("/project/b.mtz", "FP,SIGFP")],
    }
    recovery = analyzer._resolve_ambiguous_labels(
        error_info, "phenix.refine", {})
    assert_not_none(recovery)
    assert_equal(recovery.affected_file, "/project/a.mtz")
    # no file given per choice: the file of the message
    del error_info["choice_details"]
    recovery = analyzer._resolve_ambiguous_labels(
        error_info, "phenix.refine", {})
    assert_equal(recovery.affected_file, "/project/a.mtz")


# =============================================================================
# CHOICES PRINTED BEFORE THE "Sorry:" LINE (taken from the whole log)
# =============================================================================
#
# phenix.refine prints the message with its choices on standard output and
# then a one-line "Sorry:". The client keeps the text from "Sorry:" on as
# the error text and writes the rest under "LOG TEXT:" in the command's
# log, which it passes as full_log. REFINE_BLOCK and REFINE_SORRY are from a
# real run of phenix.refine on lyso2001_scala1.mtz (2026-12-26), with the
# folder shortened; the other texts are made in the same form.

REFINE_ERROR_TEXT = (
    "FAILED: Sorry: Multiple equally suitable arrays of observed xray "
    "data found.")

REFINE_BLOCK = """\
Multiple equally suitable arrays of observed xray data found.

Possible choices:
  /data/lyso2001_scala1.mtz:IMEAN_CuKa,SIGIMEAN_CuKa
  /data/lyso2001_scala1.mtz:I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged

Please use miller_array.labels.name
to specify an unambiguous substring of the target label.
"""

# The choices of REFINE_BLOCK, as a recovery lists them (sorted)
LYSO_CHOICES = sorted([
    "IMEAN_CuKa,SIGIMEAN_CuKa",
    "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged"])

REFINE_SORRY = (
    "Sorry: Multiple equally suitable arrays of observed xray data found.")

OLDER_BLOCK = """\
Multiple equally suitable arrays of observed xray data found.

Possible choices:
  /data/older.mtz:FP,SIGFP
  /data/older.mtz:F(+),SIGF(+),F(-),SIGF(-)

Please use scaling.input.xray_data.obs_labels
to specify an unambiguous substring of the target label.
"""

PHASES_BLOCK = """\
Multiple equally suitable arrays of experimental phases found.

Possible choices:
  /data/phased.mtz:HLAM,HLBM,HLCM,HLDM
  /data/phased.mtz:HLanomA,HLanomB,HLanomC,HLanomD

Please use miller_array.labels.name.
to specify an unambiguous substring of the target label.
"""

XTRIAGE_ERROR_TEXT = "FAILED: \n" + REFINE_BLOCK.replace(
    "miller_array.labels.name", "scaling.input.xray_data.obs_labels"
    ) + "\n" + REFINE_SORRY


def _command_log(log_text, error_text, after=""):
    """The command's log as the client writes it."""
    return ("WORKING DIRECTORY: /work\n"
            "COMMAND THAT WAS RUN: phenix.refine m.pdb d.mtz\n"
            "LOG TEXT: %s\nERROR TEXT: %s\n%s" % (log_text, error_text, after))


def _analyze(error_text, full_log, program="phenix.refine"):
    return create_analyzer().analyze(
        error_text, program, {}, MockSession({}), full_log=full_log)


def assert_label(recovery, key, label, msg=None):
    """The label a recovery sets with one key.  (Only this key is
    compared, so that these tests do not depend on what else a
    recovery holds.)"""
    assert_equal(recovery.flags.get(key), label, msg)


def test_choices_before_sorry_are_read_from_the_whole_log():
    """refine: the error text has no choices, the command's log has."""
    full_log = _command_log(
        "Starting job\n=====\n\n" + REFINE_BLOCK, REFINE_SORRY)
    recovery = _analyze(REFINE_ERROR_TEXT, full_log)
    assert_not_none(recovery)
    assert_equal(recovery.error_type, "ambiguous_data_labels")
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")
    assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa")
    assert_equal(recovery.affected_file, "/data/lyso2001_scala1.mtz")
    # the block opens the program's output: it follows "LOG TEXT: "
    recovery = _analyze(
        REFINE_ERROR_TEXT, _command_log(REFINE_BLOCK, REFINE_SORRY))
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")
    # (the label that reaches the retry command)
    assert_equal(recovery.selected_label, "IMEAN_CuKa")
    # nothing after the block
    recovery = _analyze(REFINE_ERROR_TEXT, "Starting job\n" + REFINE_BLOCK)
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")
    # xtriage in a folder with a long name: the 500 characters the client
    # keeps of the error text end before the first choice is complete
    long_block = REFINE_BLOCK.replace("/data/", "/" + "d" * 500 + "/")
    error_text = ("FAILED: \n" + long_block)[:508]
    assert_none(_analyze(error_text, None, "phenix.xtriage"))
    # (the list of the step's error text is the one read, also when the
    # program printed an older one)
    for printed in ("", OLDER_BLOCK):
        full_log = _command_log(
            printed, "\n" + long_block + "\n" + REFINE_SORRY)
        recovery = _analyze(error_text, full_log, "phenix.xtriage")
        assert_equal(sorted(recovery.all_choices), LYSO_CHOICES)
    # (and when the error text is the one line, and the older list that
    # the program printed is the longer one)
    head = "Possible choices:\n"
    assert head in REFINE_BLOCK
    older = REFINE_BLOCK.replace("/data/", "/old/").replace(
        head, head + "  /old/lyso2001_scala1.mtz:IEXTRA,SIGIEXTRA\n")
    recovery = _analyze(REFINE_ERROR_TEXT, _command_log(
        older, "\n" + REFINE_BLOCK + "\n" + REFINE_SORRY))
    assert_equal(recovery.affected_file, "/data/lyso2001_scala1.mtz")
    assert_equal(sorted(recovery.all_choices), LYSO_CHOICES)
    # (and when the client's text is cut after the first choice, which
    # the older list has too: the step's own list is whole)
    first = "IMEAN_CuKa,SIGIMEAN_CuKa"
    older = REFINE_BLOCK.replace(
        "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged",
        "IOLD,SIGIOLD\n  /data/lyso2001_scala1.mtz:IOLDER,SIGIOLDER")
    assert older.count("/data/lyso2001_scala1.mtz:") == 3
    cut_text = XTRIAGE_ERROR_TEXT[
        :XTRIAGE_ERROR_TEXT.index(first) + len(first)]
    recovery = _analyze(cut_text, _command_log(
        older, "\n" + REFINE_BLOCK + "\n" + REFINE_SORRY), "phenix.xtriage")
    assert_equal(sorted(recovery.all_choices), LYSO_CHOICES)
    # (also when it is cut at the end of the step's whole list)
    last = "I_CuKa(-),SIGI_CuKa(-),merged"
    longer = REFINE_BLOCK.replace(
        last, last + "\n  /data/lyso2001_scala1.mtz:IOLD,SIGIOLD")
    cut_text = XTRIAGE_ERROR_TEXT[
        :XTRIAGE_ERROR_TEXT.index(last) + len(last)]
    recovery = _analyze(cut_text, _command_log(
        longer, "\n" + REFINE_BLOCK + "\n" + REFINE_SORRY), "phenix.xtriage")
    assert_equal(sorted(recovery.all_choices), LYSO_CHOICES)
    # the hint of xtriage ("Please use ...obs_labels") is part of the
    # message: it names the parameter
    xtriage_block = REFINE_BLOCK.replace(
        "miller_array.labels.name", "scaling.input.xray_data.obs_labels")
    recovery = _analyze(
        REFINE_ERROR_TEXT, _command_log(xtriage_block, REFINE_SORRY),
        "phenix.xtriage")
    # (which of the two arrays xtriage gets is not the subject here)
    assert_in("scaling.input.xray_data.obs_labels", recovery.flags)
    assert_equal(sorted(recovery.all_choices), LYSO_CHOICES)


def test_list_cut_by_the_client_is_completed_from_the_log():
    """The client passes the start of the error text; a list that is
    cut there is completed from the command's log, if that has the
    same list."""
    pairs = "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged"
    row = "  /data/lyso2001_scala1.mtz:"
    message = XTRIAGE_ERROR_TEXT
    cut_choices = sorted([LYSO_CHOICES[0], pairs[:10]])

    def choices(error_text, full_log):
        recovery = _analyze(error_text, full_log, "phenix.xtriage")
        return recovery and sorted(recovery.all_choices)

    # cut in the labels of the second choice
    cut = message[:message.index(pairs) + 10]
    assert_equal(choices(cut, None), cut_choices)
    assert_equal(choices(cut, _command_log(REFINE_BLOCK, "Sorry")),
                 LYSO_CHOICES)
    # cut inside the path of the second row
    cut_path = message[:message.index(pairs) - 8]
    assert cut_path.rstrip().endswith("/data/lyso2001_sca")
    assert_equal(choices(cut_path, None), LYSO_CHOICES[:1])
    assert_equal(choices(cut_path, _command_log(REFINE_BLOCK, "Sorry")),
                 LYSO_CHOICES)
    # (not if the log's next row is of another file)
    other_file = REFINE_BLOCK.replace(
        row + "I_CuKa(+)", "  /other.mtz:I_CuKa(+)")
    assert other_file != REFINE_BLOCK
    assert_equal(choices(cut_path, _command_log(other_file, "Sorry")),
                 LYSO_CHOICES[:1])
    # the step log's own error text is cut too: what the program
    # printed has the whole list
    assert_equal(choices(cut, _command_log(REFINE_BLOCK, cut)),
                 LYSO_CHOICES)
    # (also when both are cut before the first choice)
    headless = message[:message.index("Possible choices:") + 20]
    assert_none(choices(headless, None))
    assert_equal(choices(headless, _command_log(REFINE_BLOCK, headless)),
                 LYSO_CHOICES)
    # (and when the step's own text is cut a little later than the
    # client's)
    assert_equal(choices(cut, _command_log(
        REFINE_BLOCK, message[:len(cut) + 3])), LYSO_CHOICES)
    # the whole list is in the step log's own error text only
    assert_equal(choices(cut, _command_log("...", message)), LYSO_CHOICES)
    # a log with another list is not used: another first choice,
    # another label or file at the place of the cut, a shorter list
    for other in (
            REFINE_BLOCK.replace("IMEAN_CuKa,SIGIMEAN_CuKa", "IO,SIGIO"),
            REFINE_BLOCK.replace("I_CuKa(+),SIGI_CuKa(+)", "J(+),SIGJ(+)"),
            other_file,
            REFINE_BLOCK.replace(row + pairs + "\n", "")):
        assert other != REFINE_BLOCK
        assert_equal(choices(cut, _command_log(other, "Sorry")),
                     cut_choices, other)
    # an error text that goes on after its list is complete: a log
    # with a longer label at the same place is not used
    whole = message.replace(pairs, pairs[:10])
    assert pairs[:10] + "\n" in whole
    assert_equal(choices(whole, _command_log(REFINE_BLOCK, "Sorry")),
                 cut_choices)
    # (a log with fewer choices than the error text is not its list)
    assert not create_analyzer()._log_list_continues(
        "x.mtz:A\n  x.mtz:B",
        {"choice_details": [("x.mtz", "A"), ("x.mtz", "B")]},
        {"choice_details": [("x.mtz", "A")]})


def test_no_whole_log_no_choices_no_recovery():
    """Control: without the log, and with a log that has no choices, the
    answer is as before."""
    assert_none(_analyze(REFINE_ERROR_TEXT, None))
    assert_none(_analyze(REFINE_ERROR_TEXT, ""))
    assert_none(_analyze(
        REFINE_ERROR_TEXT, _command_log("Starting job\n", REFINE_SORRY)))
    # the words of the message without a list of choices after them
    assert_none(_analyze(REFINE_ERROR_TEXT, _command_log(
        "Multiple equally suitable arrays of observed xray data found.\n"
        "Starting job\nPossible choices:\n  /data/a.mtz:FP,SIGFP\n",
        REFINE_SORRY)))


def test_whole_log_last_block_is_used():
    """An older block in the same log is not the one of this error."""
    full_log = _command_log(
        OLDER_BLOCK + "\nStarting job\n\n" + REFINE_BLOCK, REFINE_SORRY)
    recovery = _analyze(REFINE_ERROR_TEXT, full_log)
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")
    assert_equal(recovery.affected_file, "/data/lyso2001_scala1.mtz")
    # the older block ended in its own "Sorry:" line
    full_log = _command_log(
        OLDER_BLOCK + "\n" + REFINE_SORRY + "\nStarting job\n\n"
        + REFINE_BLOCK, REFINE_SORRY)
    recovery = _analyze(REFINE_ERROR_TEXT, full_log)
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")
    # the error line of another error before the message does not count
    full_log = _command_log(
        "Starting job\n"
        "Sorry: Crystal symmetry mismatch between different files.\n\n"
        + REFINE_BLOCK, REFINE_SORRY)
    recovery = _analyze(REFINE_ERROR_TEXT, full_log)
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")


def test_whole_log_only_the_message_is_read():
    """Lines after the message are not choices, with no "Sorry:" line in
    the log at all (the old wizards print a line of stars instead)."""
    later = ("\nReading the data\n  /data/other.mtz:FOBS,SIGFOBS\n"
             "Please use other.keyword\nto specify\n")
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log="Starting job\n" + REFINE_BLOCK + later)
    assert_equal(info["choices"], [
        "IMEAN_CuKa,SIGIMEAN_CuKa",
        "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged"])
    assert_equal(info["keyword"], "miller_array.labels.name")
    # the same directly after the list of choices
    cut = REFINE_BLOCK[:REFINE_BLOCK.index("Please use")]
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log="Starting job\n" + cut + "Reading the data\n" + later)
    assert_equal(len(info["choices"]), 2)
    assert_equal(info["keyword"], "obs_labels")
    # and with no blank line before what follows: the paragraph after the
    # list is read only when it is the message's "Please ..." lines
    assert cut.endswith("merged\n\n")
    full_log = cut[:-1] + (
        "Reading the data\n  /data/other.mtz:FOBS,SIGFOBS\n"
        "Please use other.keyword\nto specify\n") + REFINE_SORRY
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels", full_log=full_log)
    assert_equal(len(info["choices"]), 2)
    assert_equal(info["keyword"], "obs_labels")
    # lines joined to the "Please ..." lines are not read
    full_log = (REFINE_BLOCK.rstrip("\n")
                + "\n  /data/other.mtz:FOBS,SIGFOBS\n" + REFINE_SORRY)
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels", full_log=full_log)
    assert_equal(len(info["choices"]), 2)
    assert_equal(info["keyword"], "miller_array.labels.name")
    # a paragraph that starts with "Please" and is not the message's
    text = REFINE_BLOCK.replace(
        "Please use miller_array.labels.name\n"
        "to specify an unambiguous substring of the target label.\n",
        "Please read this diagnostic:\n  /data/other.mtz:FOBS,SIGFOBS\n"
        "Please use other.keyword\nto specify a value.\n")
    assert "other.keyword" in text
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log=text + REFINE_SORRY)
    assert_equal(len(info["choices"]), 2)
    assert_equal(info["keyword"], "obs_labels")
    # the name of the parameter on a line of its own is read, as from
    # an error text (keyword_extraction allows it)
    text = REFINE_BLOCK.replace(
        "Please use miller_array.labels.name",
        "Please use\nmiller_array.labels.name")
    assert "Please use\nmiller_array" in text
    for full_log in (text + REFINE_SORRY, _command_log(text, REFINE_SORRY)):
        info = create_analyzer()._extract_error_info(
            REFINE_ERROR_TEXT, "ambiguous_data_labels", full_log=full_log)
        assert_equal(info["keyword"], "miller_array.labels.name")
    # "Please use <parameter>" without its second line is not read
    text = REFINE_BLOCK.replace("to specify an unambiguous", "and specify an")
    assert "and specify an" in text
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log=text + REFINE_SORRY)
    assert_equal(info["keyword"], "obs_labels")
    # two lines of other text that start like the message's, with the
    # name of a known parameter in them
    text = REFINE_BLOCK.replace(
        "Please use miller_array.labels.name\n"
        "to specify an unambiguous substring of the target label.\n",
        "Please use miller_array.labels.name from an earlier run\n"
        "to specify which diagnostic this describes.\n")
    assert "earlier run" in text
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log=_command_log(text, REFINE_SORRY))
    assert_equal(len(info["choices"]), 2)
    assert_equal(info["keyword"], "obs_labels")
    text = REFINE_BLOCK.replace(
        "Please use miller_array.labels.name\n",
        "Please use miller_array.labels.name from an earlier run\n")
    assert "earlier run" in text
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log=_command_log(text, REFINE_SORRY))
    assert_equal(info["keyword"], "obs_labels")
    # in capitals, as keyword_extraction reads it from an error text
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log=_command_log(
            REFINE_BLOCK.replace("Please use", "PLEASE USE").replace(
                "to specify", "TO SPECIFY"), REFINE_SORRY))
    assert_equal(info["keyword"], "miller_array.labels.name")
    # blank lines between the two lines, as keyword_extraction allows
    text = REFINE_BLOCK.replace(
        "Please use miller_array.labels.name",
        "Please use\n\nmiller_array.labels.name")
    assert "Please use\n\nmiller_array" in text
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log=_command_log(text, REFINE_SORRY))
    assert_equal(info["keyword"], "miller_array.labels.name")
    # the header of the list is the error's choices_header: without
    # it the log is not read
    analyzer = create_analyzer()
    error_def = dict(analyzer._config["errors"]["ambiguous_data_labels"])
    full_log = _command_log(REFINE_BLOCK, REFINE_SORRY)
    assert analyzer._last_choices_block(full_log, error_def) is not None
    error_def["choices_header"] = "Available choices:"
    assert analyzer._last_choices_block(full_log, error_def) is None
    assert analyzer._last_choices_block(
        full_log.replace("Possible choices:", "Available choices:"),
        error_def) is not None
    del error_def["choices_header"]
    assert analyzer._last_choices_block(full_log, error_def) is None
    # a log that starts at the header has no line of the message
    # before the list: not read (the closing "Sorry:" line is not it)
    error_def = analyzer._config["errors"]["ambiguous_data_labels"]
    headless = REFINE_BLOCK[REFINE_BLOCK.index("Possible choices:"):]
    assert analyzer._last_choices_block(
        headless + REFINE_SORRY, error_def) is None
    # the message without a parameter name ("Please specify ...")
    full_log = (cut + "Please specify an unambiguous substring of the "
                "target label.\n\n" + REFINE_SORRY)
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels", full_log=full_log)
    assert_equal(len(info["choices"]), 2)
    assert_equal(info["keyword"], "obs_labels")


def test_whole_log_text_after_the_message_is_not_read():
    """Lines after the message, and the client's next part, are not
    choices."""
    after = "MTZ LABEL INFO: \n  /data/other.mtz:FOBS,SIGFOBS\n"
    recovery = _analyze(REFINE_ERROR_TEXT, _command_log(
        "Starting job\n\n" + REFINE_BLOCK, REFINE_SORRY, after=after))
    assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa")
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels", full_log=_command_log(
            "Starting job\n\n" + REFINE_BLOCK, REFINE_SORRY, after=after))
    assert_equal(info["choices"], [
        "IMEAN_CuKa,SIGIMEAN_CuKa",
        "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged"])
    # a list in a later part of the client's step log is not read
    recovery = _analyze(REFINE_ERROR_TEXT, _command_log(
        "Starting job\n\n" + REFINE_BLOCK, REFINE_SORRY,
        after="MTZ LABEL INFO: \n" + OLDER_BLOCK))
    assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa")
    # the same without the client's "ERROR TEXT: " label
    info = create_analyzer()._extract_error_info(
        REFINE_ERROR_TEXT, "ambiguous_data_labels",
        full_log=REFINE_BLOCK + "  " + REFINE_SORRY + "\n" + after)
    assert_equal(len(info["choices"]), 2)


def test_whole_log_rows_of_other_file_types():
    """A list with rows of a file that is not an MTZ file gives what the
    same message gives in the error text: the MTZ rows and the
    parameter that the message names."""
    mtz_row = "  /data/lyso2001_scala1.mtz:IMEAN_CuKa,SIGIMEAN_CuKa\n"
    other_row = "  /data/d.cif:r1abcsf,_refln.intensity_meas\n"
    for rows in (mtz_row + other_row, other_row + mtz_row):
        block = REFINE_BLOCK.replace(
            "  /data/lyso2001_scala1.mtz:IMEAN_CuKa,SIGIMEAN_CuKa\n", rows)
        assert rows in block
        in_text = create_analyzer()._extract_error_info(
            "FAILED: \n" + block + "\n" + REFINE_SORRY,
            "ambiguous_data_labels")
        from_log = create_analyzer()._extract_error_info(
            REFINE_ERROR_TEXT, "ambiguous_data_labels",
            full_log=_command_log("Starting job\n\n" + block, REFINE_SORRY))
        assert_equal(len(in_text["choices"]), 2, rows)
        assert_equal(from_log["choices"], in_text["choices"], rows)
        assert_equal(from_log["keyword"], "miller_array.labels.name", rows)
        assert_equal(in_text["keyword"], "miller_array.labels.name", rows)


def test_whole_log_error_text_with_a_traceback():
    """A program run inside the client's process: the error text is the
    message's first line and a traceback that ends in the "Sorry:" line.
    Lines after the list that repeat the message do not hide the list."""
    error_text = (
        "Multiple equally suitable arrays of observed xray data found.\n"
        "Traceback (most recent call last):\n"
        '  File "runtime.py", line 1, in run\n'
        "    raise Sorry(msg)\n"
        "libtbx.utils." + REFINE_SORRY)
    for sorry_line in (REFINE_SORRY, "libtbx.utils." + REFINE_SORRY):
        text = error_text.replace("libtbx.utils." + REFINE_SORRY, sorry_line)
        recovery = _analyze(text, _command_log(
            "Starting job\n\n" + REFINE_BLOCK, text))
        assert_not_none(recovery, sorry_line)
        assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")
    # the traceback printed by the program itself, after the list
    recovery = _analyze(REFINE_ERROR_TEXT, _command_log(
        "Starting job\n\n" + REFINE_BLOCK
        + "Traceback (most recent call last):\n"
        "libtbx.utils." + REFINE_SORRY + "\n", REFINE_SORRY))
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")
    # the same with the source line of the traceback, which holds the
    # message, and with the message's first line printed once more
    for after_list in (
            "Traceback (most recent call last):\n"
            '    raise Sorry("Multiple equally suitable arrays of observed '
            'xray data found.")\n'
            "libtbx.utils." + REFINE_SORRY + "\n",
            "\nMultiple equally suitable arrays of observed xray data "
            "found.\n"):
        recovery = _analyze(REFINE_ERROR_TEXT, _command_log(
            "Starting job\n\n" + REFINE_BLOCK + after_list, REFINE_SORRY))
        assert_not_none(recovery, after_list)
        assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa", after_list)


def test_whole_log_block_of_another_error_is_not_used():
    """A block of the other kind of ambiguity gives no choices for
    this error."""
    full_log = _command_log("Starting job\n\n" + PHASES_BLOCK, REFINE_SORRY)
    assert_none(_analyze(REFINE_ERROR_TEXT, full_log))
    # the last list is the one looked at: an older message of this error
    # before a list for another kind of array is not used
    full_log = _command_log(OLDER_BLOCK + "\n" + PHASES_BLOCK, REFINE_SORRY)
    assert_none(_analyze(REFINE_ERROR_TEXT, full_log))
    # the error text that holds the "Sorry:" line twice (a program that
    # prints it on both of its outputs) still has its list in the log
    recovery = _analyze(
        REFINE_SORRY + "\n" + REFINE_SORRY, _command_log(
            "Starting job\n\n" + REFINE_BLOCK,
            REFINE_SORRY + "\n" + REFINE_SORRY))
    assert_label(recovery, "miller_array.labels.name", "IMEAN_CuKa")


def test_whole_log_is_not_read_for_experimental_phases():
    """Control: a one-line "Sorry:" for ambiguous experimental phases
    gives no recovery from the log, as before (the phases label would
    replace the data label)."""
    sorry = ("Sorry: Multiple equally suitable arrays of experimental "
             "phases found.")
    error_text = "FAILED: \n" + sorry
    full_log = _command_log("Starting job\n\n" + PHASES_BLOCK, sorry)
    assert_none(_analyze(error_text, full_log))
    # with the list in the error text itself the choice is made as before
    recovery = _analyze("FAILED: \n" + PHASES_BLOCK + "\n" + sorry, full_log)
    assert_label(recovery, "miller_array.labels.name", "HLAM")


def test_choices_in_the_error_text_win_over_the_whole_log():
    """xtriage: the choices are in the error text, as before; the log is
    not looked at."""
    full_log = _command_log("Starting job\n\n" + OLDER_BLOCK, REFINE_SORRY)
    for log in (None, full_log):
        recovery = _analyze(XTRIAGE_ERROR_TEXT, log, "phenix.xtriage")
        assert_not_none(recovery)
        # (which of the two arrays xtriage gets is not the subject here)
        assert_in("scaling.input.xray_data.obs_labels", recovery.flags)
        assert_equal(sorted(recovery.all_choices), LYSO_CHOICES)
        assert_equal(recovery.affected_file, "/data/lyso2001_scala1.mtz")
# THE USER'S OWN REQUEST DECIDES WHETHER ANOMALOUS DATA ARE WANTED
# =============================================================================

def _live_recovery(session_data, project_advice=LIVE_REWRITTEN_ADVICE,
                   program="phenix.refine"):
    return create_analyzer().analyze(
        log_text=AMBIGUOUS_REFINE_LOG, program=program,
        context={"project_advice": project_advice, "history": [],
                 "experiment_type": "xray"},
        session=MockSession(session_data))


def test_rewritten_advice_does_not_ask_for_anomalous_data():
    """The rewrite of the advice has the headings of its form ("Heavy
    atom type: Not applicable") and its own wording ("any other phasing
    step"): they are no request for anomalous data.  With the user's
    own words in the session, those decide."""
    analyzer = create_analyzer()
    # the two texts, as the keywords see them
    assert_true(analyzer._needs_anomalous_data(
        "phenix.refine", {"project_advice": LIVE_REWRITTEN_ADVICE}))
    assert_false(analyzer._needs_anomalous_data(
        "phenix.refine", {"project_advice": LIVE_RAW_ADVICE}))
    recovery = _live_recovery({"raw_advice": LIVE_RAW_ADVICE})
    assert_not_none(recovery)
    assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa")
    assert_equal(recovery.selected_label, "IMEAN_CuKa")
    assert_equal(recovery.flags["miller_array.labels.name"], "IMEAN_CuKa")
    # the same with the anomalous array listed first (its labels end in
    # ",merged", which is no sign of a merged array), and with a merged
    # array of a name that is in no list
    swapped = AMBIGUOUS_REFINE_LOG.replace(
        "  /data/lyso2001_scala1.mtz:IMEAN_CuKa,SIGIMEAN_CuKa\n", "").replace(
        "\n\nPlease use",
        "\n  /data/lyso2001_scala1.mtz:IMEAN_CuKa,SIGIMEAN_CuKa\n\nPlease use")
    assert swapped.index("I_CuKa(+)") < swapped.index("IMEAN_CuKa")
    other_name = AMBIGUOUS_REFINE_LOG.replace(
        "IMEAN_CuKa,SIGIMEAN_CuKa", "FOBS,SIGFOBS")
    for log, expected in ((swapped, "IMEAN_CuKa"), (other_name, "FOBS")):
        for program, name in (
                ("phenix.refine", "miller_array.labels.name"),
                ("phenix.xtriage", "scaling.input.xray_data.obs_labels")):
            recovery = create_analyzer().analyze(
                log_text=log.replace("miller_array.labels.name", name),
                program=program,
                context={"project_advice": LIVE_REWRITTEN_ADVICE},
                session=MockSession({"raw_advice": LIVE_RAW_ADVICE}))
            assert_equal(recovery.selected_label, expected, program)
            assert_equal(recovery.flags[name],
                         expected if program == "phenix.refine"
                         else "I_CuKa(+)", program)
    # a merged array whose name has a pattern of anomalous labels
    # ("FAN") is still the merged one, also when it is listed second
    fan_name = swapped.replace("IMEAN_CuKa,SIGIMEAN_CuKa",
                               "FANCD2_FMEAN,SIGFANCD2_FMEAN")
    recovery = create_analyzer().analyze(
        log_text=fan_name, program="phenix.refine",
        context={"project_advice": LIVE_REWRITTEN_ADVICE},
        session=MockSession({"raw_advice": LIVE_RAW_ADVICE}))
    assert_equal(recovery.selected_label, "FANCD2_FMEAN")
    # ... and it is not counted as an anomalous array: xtriage and
    # autosol get the array of Bijvoet pairs, with or without a
    # request for anomalous data
    for words in (LIVE_RAW_ADVICE, "Solve it by SAD."):
        recovery = create_analyzer().analyze(
            log_text=fan_name.replace(
                "miller_array.labels.name",
                "scaling.input.xray_data.obs_labels"),
            program="phenix.xtriage",
            context={"project_advice": LIVE_REWRITTEN_ADVICE},
            session=MockSession({"raw_advice": words}))
        assert_equal(recovery.flags[
            "scaling.input.xray_data.obs_labels"], "I_CuKa(+)", words)
        assert_equal(recovery.selected_label,
                     "I_CuKa(+)" if "SAD" in words else "FANCD2_FMEAN")
        assert_equal(recovery.flags.get(
            "autosol.input.xray_data.obs_labels", "I_CuKa(+)"),
            "I_CuKa(+)", words)
    # a request for anomalous data takes the array of Bijvoet pairs,
    # also when the name with "FAN" is listed first
    recovery = create_analyzer().analyze(
        log_text=AMBIGUOUS_REFINE_LOG.replace(
            "IMEAN_CuKa,SIGIMEAN_CuKa", "FANCD2_FMEAN,SIGFANCD2_FMEAN"),
        program="phenix.refine", context={"project_advice": ""},
        session=MockSession({"raw_advice": "Solve it by SAD."}))
    assert_equal(recovery.selected_label, "I_CuKa(+)")
    # no merged array, and anomalous differences listed before the
    # observations in Bijvoet pairs: the observations, not DANO
    differences = AMBIGUOUS_REFINE_LOG.replace(
        "IMEAN_CuKa,SIGIMEAN_CuKa", "DANO_CuKa,SIGDANO_CuKa")
    assert differences.index("DANO_CuKa") < differences.index("I_CuKa(+)")
    for words in (LIVE_RAW_ADVICE, "Solve it by SAD."):
        recovery = create_analyzer().analyze(
            log_text=differences, program="phenix.refine",
            context={"project_advice": LIVE_REWRITTEN_ADVICE},
            session=MockSession({"raw_advice": words}))
        assert_equal(recovery.selected_label, "I_CuKa(+)", words)
        assert_equal(recovery.flags,
                     {"miller_array.labels.name": "I_CuKa(+)"}, words)
    # the caller's context is not changed
    context = {"project_advice": LIVE_REWRITTEN_ADVICE}
    create_analyzer().analyze(
        log_text=AMBIGUOUS_REFINE_LOG, program="phenix.refine",
        context=context, session=MockSession({"raw_advice": LIVE_RAW_ADVICE}))
    assert_equal(context, {"project_advice": LIVE_REWRITTEN_ADVICE})


def test_users_words_that_ask_for_anomalous_data_are_followed():
    """Controls: a request in the user's own words still counts, and
    without them the advice in the context decides as before."""
    anomalous = "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged"
    # the user asks for it, the rewrite does not say so
    recovery = _live_recovery(
        {"raw_advice": "Refine against the anomalous data."},
        project_advice="Refine the model.")
    assert_equal(recovery.selected_choice, anomalous)
    # no user's words in the session (an older client, or none given):
    # the advice of the context, as before
    for data in ({}, {"raw_advice": None}, {"raw_advice": ""},
                 {"raw_advice": "   "}, {"raw_advice": ["not", "text"]}):
        recovery = _live_recovery(data)
        assert_equal(recovery.selected_choice, anomalous, repr(data))
        recovery = _live_recovery(data, project_advice="Refine the model.")
        assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa",
                     repr(data))
    # no session at all
    recovery = create_analyzer().analyze(
        log_text=AMBIGUOUS_REFINE_LOG, program="phenix.refine",
        context={"project_advice": LIVE_REWRITTEN_ADVICE}, session=None)
    assert_equal(recovery.selected_choice, anomalous)
    # the directives taken from the advice count too: a request for
    # experimental phasing that has no keyword in the user's words
    for preference in ("use_experimental_phasing", "use_mr_sad"):
        for raw in ("Solve the structure with the new crystal.", None):
            data = {"raw_advice": raw, "directives": {
                "workflow_preferences": {preference: True}}}
            recovery = _live_recovery(data, project_advice="Solve it.",
                                      program="phenix.phaser")
            assert_equal(recovery.selected_choice, anomalous, preference)
            data["directives"]["workflow_preferences"][preference] = False
            recovery = _live_recovery(data, project_advice="Solve it.",
                                      program="phenix.phaser")
            assert_equal(recovery.selected_choice,
                         "IMEAN_CuKa,SIGIMEAN_CuKa", preference)
    # ... and directives of another kind, or of no known form, do not
    for directives in ({"workflow_preferences": {"model_is_placed": True}},
                       {"workflow_preferences": None}, {}, None, "text",
                       {"workflow_preferences": ["use_mr_sad"]}):
        recovery = _live_recovery({"raw_advice": LIVE_RAW_ADVICE,
                                   "directives": directives})
        assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa",
                     repr(directives))
    # the other signs are untouched: the program, the experiment type
    recovery = _live_recovery({"raw_advice": LIVE_RAW_ADVICE},
                              program="phenix.autosol")
    assert_equal(recovery.selected_choice, anomalous)
    recovery = create_analyzer().analyze(
        log_text=AMBIGUOUS_REFINE_LOG, program="phenix.refine",
        context={"project_advice": "Refine.", "experiment_type": "sad"},
        session=MockSession({"raw_advice": LIVE_RAW_ADVICE}))
    assert_equal(recovery.selected_choice, anomalous)


def test_xtriage_takes_the_anomalous_array_when_there_is_one():
    """phenix.xtriage measures the anomalous signal, and the workflow
    offers experimental phasing from what it finds: it is retried with
    the anomalous array whatever the request says.  The label stored
    for the other programs is the one the request asks for."""
    anomalous = "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged"
    XTRIAGE_LOG = AMBIGUOUS_REFINE_LOG.replace(
        "miller_array.labels.name", "scaling.input.xray_data.obs_labels")
    for words, stored in (
            ("Solve the structure.", "IMEAN_CuKa"),
            ("Solve the structure from the sulfur signal; 10 sites.",
             "IMEAN_CuKa"),
            (LIVE_RAW_ADVICE, "IMEAN_CuKa"),
            ("", "IMEAN_CuKa"),
            ("Solve the structure with the Se-Met data.", "I_CuKa(+)"),
            ("Solve by SAD with the Hg derivative.", "I_CuKa(+)")):
        for data in ({"raw_advice": words}, {}):
            recovery = create_analyzer().analyze(
                log_text=XTRIAGE_LOG, program="phenix.xtriage",
                context={"project_advice": words},
                session=MockSession(data))
            assert_equal(recovery.selected_choice, anomalous, words)
            # the flags: the parameter that the message names, and when
            # the stored label is another one, the label parameter of
            # the program that needs anomalous data
            flags = {"scaling.input.xray_data.obs_labels": "I_CuKa(+)"}
            if stored == "IMEAN_CuKa":
                flags["autosol.input.xray_data.obs_labels"] = "I_CuKa(+)"
            assert_equal(recovery.flags, flags, words)
            assert_equal(recovery.selected_label, stored, words)
            assert_equal("anomalous signal" in recovery.reason,
                         stored == "IMEAN_CuKa", recovery.reason)
            assert_equal(recovery.affected_file, "/data/lyso2001_scala1.mtz")
    # a message that the client has cut before the parameter's name:
    # every flag has the array of the retry
    recovery = create_analyzer().analyze(
        log_text=XTRIAGE_LOG[:XTRIAGE_LOG.index("Please use")],
        program="phenix.xtriage", context={"project_advice": ""},
        session=MockSession({}))
    assert_equal(sorted(recovery.flags), [
        "autosol.input.xray_data.obs_labels", "obs_labels",
        "scaling.input.xray_data.obs_labels"])
    assert_equal(set(recovery.flags.values()), {"I_CuKa(+)"})
    assert_equal(recovery.selected_label, "IMEAN_CuKa")
    # (the program's name with or without "phenix." in front)
    recovery = _live_recovery({"raw_advice": "Solve the structure."},
                              program="xtriage")
    assert_equal(recovery.selected_choice, anomalous)
    # a file with no anomalous array: the merged one, as before
    log = AMBIGUOUS_REFINE_LOG.replace(
        "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged",
        "FOBS,SIGFOBS")
    recovery = create_analyzer().analyze(
        log_text=log, program="phenix.xtriage",
        context={"project_advice": "Solve it."},
        session=MockSession({"raw_advice": "Solve the structure."}))
    assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa")
    assert_true("merged" in recovery.reason, recovery.reason)
    # choices in two files: the choice is also one of the file, and
    # the request decides, as for the other programs
    log = AMBIGUOUS_REFINE_LOG.replace(
        "/data/lyso2001_scala1.mtz:I_CuKa(+)", "/data/peak.mtz:I_CuKa(+)")
    for words, expected in (("Solve the structure.", "/data/lyso2001_scala1.mtz"),
                            ("Solve it by SAD.", "/data/peak.mtz")):
        recovery = create_analyzer().analyze(
            log_text=log, program="phenix.xtriage",
            context={"project_advice": "Solve it."},
            session=MockSession({"raw_advice": words}))
        assert_equal(recovery.affected_file, expected, words)
        assert_equal(recovery.selected_choice.startswith("I_CuKa(+)"),
                     expected == "/data/peak.mtz", words)
        assert_equal(len(recovery.flags), 1, words)
    # two anomalous arrays: the label of the first is also the start
    # of the second, so a retry with it would stop again.  The request
    # decides, as before this rule, and no other flag is written.
    two = XTRIAGE_LOG.replace(
        "\n\nPlease use",
        "\n  /data/lyso2001_scala1.mtz:I_CuKa(+)_2,SIGI_CuKa(+)_2,"
        "I_CuKa(-)_2,SIGI_CuKa(-)_2\n\nPlease use")
    assert two.count(":I_CuKa(+)") == 2 and two.count(":I_CuKa(+)_2") == 1
    recovery = create_analyzer().analyze(
        log_text=two, program="phenix.xtriage",
        context={"project_advice": ""}, session=MockSession({}))
    assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa")
    assert_equal(recovery.flags, {
        "scaling.input.xray_data.obs_labels": "IMEAN_CuKa"})
    # another program that stops first is retried with the array the
    # request asks for; the flags hold the anomalous one for xtriage
    # and for the program that needs anomalous data
    for program in ("phenix.refine", "phenix.model_vs_data",
                    "phenix.phaser"):
        recovery = _live_recovery({"raw_advice": "Solve the structure."},
                                  program=program)
        assert_equal(recovery.selected_choice, "IMEAN_CuKa,SIGIMEAN_CuKa",
                     program)
        assert_equal(recovery.flags, {
            "miller_array.labels.name": "IMEAN_CuKa",
            "scaling.input.xray_data.obs_labels": "I_CuKa(+)",
            "autosol.input.xray_data.obs_labels": "I_CuKa(+)"}, program)


def test_keywords_are_whole_words_outside_file_names():
    """A keyword inside another word ("made" has "mad") or in the name
    of a file is no request for anomalous data."""
    anomalous = "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-),merged"
    merged = "IMEAN_CuKa,SIGIMEAN_CuKa"
    for words, expected in (
            ("The model was made with AlphaFold and is placed. Refine it.",
             merged),
            ("Refine placed.pdb against nsf-d2-mad.mtz.", merged),
            ("Refine placed.pdb against /data/sad/peak.mtz.", merged),
            ("Crusade model, nomad data: refine.", merged),
            ("Use SAD phasing.", anomalous),
            ("S-SAD data, refine.", anomalous),
            ("This is an MRSAD case.", anomalous),
            ("MR-SAD, then refine.", anomalous),
            ("Refine against the Se-Met data.", anomalous),
            ("Refine the Se-methionine protein.", anomalous),
            ("There is a heavy atom, refine.", anomalous),
            ("Locate the heavy atoms; refine.", anomalous),
            ("Heavy-atom sites are known; refine.", anomalous),
            ("Two heavy-atoms; refine.", anomalous),
            ("HEAVY  ATOM", anomalous),
            ("Keep the anomalously scattered observations.", anomalous),
            ("The heavy\natom sites are known; refine.", anomalous),
            ("Refine against lyso.sad.", merged),
            ("Refine using peak.mad and model.pdb.", merged)):
        recovery = _live_recovery({"raw_advice": words},
                                  project_advice="Refine the model.")
        assert_equal(recovery.selected_choice, expected, words)
    # a metal or sulfur in a plain refinement is no request: the
    # rule-based extractor makes an atom type for phenix.autosol of it,
    # which is not read
    try:
        from libtbx.langchain.agent.directive_extractor import (
            extract_directives_simple)
    except ImportError:
        from agent.directive_extractor import extract_directives_simple
    for words in ("Refine the model, which has a zinc ion. Then stop.",
                  "Refine the model with the iron-sulfur cluster."):
        directives = extract_directives_simple(words)
        assert_true(directives["program_settings"]["phenix.autosol"]
                    ["atom_type"], words)
        recovery = _live_recovery(
            {"raw_advice": words, "directives": directives},
            project_advice=words)
        assert_equal(recovery.selected_choice, merged, words)
    # the same reading for the advice of the context (no user's words)
    recovery = _live_recovery(
        {}, project_advice="The model was made by hand. Refine it.")
    assert_equal(recovery.selected_choice, merged)


# =============================================================================

def test_first_label_selects_one_array_in_iotbx():
    """The label of a recovery is the first column name of the array.
    With real files and the real messages: it selects that array alone,
    also when it is part of the names of another array."""
    print("Test: first_label_selects_one_array_in_iotbx")
    try:
        from cctbx import crystal, miller
        from cctbx.array_family import flex
        from iotbx import reflection_file_reader, reflection_file_utils
        from libtbx.utils import Sorry
    except ImportError:
        print("  SKIPPED (cctbx not available)")
        return
    import shutil
    import tempfile
    from six.moves import cStringIO as StringIO
    symmetry = crystal.symmetry((30, 40, 50, 90, 90, 90), "P212121")
    merged_set = miller.build_set(symmetry, anomalous_flag=False, d_min=3)
    pair_set = miller.build_set(symmetry, anomalous_flag=True, d_min=3)

    def write(file_name, columns, intensities):
        dataset = None
        for label, a_set in columns:
            array = a_set.array(
                data=flex.double(a_set.size(), 10.),
                sigmas=flex.double(a_set.size(), 1.))
            if intensities:
                array = array.set_observation_type_xray_intensity()
            else:
                array = array.set_observation_type_xray_amplitude()
            if dataset is None:
                dataset = array.as_mtz_dataset(column_root_label=label)
            else:
                dataset.add_miller_array(array, column_root_label=label)
        dataset.mtz_object().write(file_name)

    def array_for(file_name, label, err=None):
        server = reflection_file_utils.reflection_file_server(
            crystal_symmetry=symmetry, force_symmetry=True,
            reflection_files=[
                reflection_file_reader.any_reflection_file(file_name)],
            err=err or StringIO())
        return server.get_xray_data(
            file_name=None, labels=[label] if label else None,
            ignore_all_zeros=True, parameter_scope="miller_array.labels",
            parameter_name="name").info().label_string()

    folder = tempfile.mkdtemp()
    try:
        # F beside F(+); and IMEAN with two arrays of Bijvoet pairs
        f_file = os.path.join(folder, "f.mtz")
        write(f_file, [("F", merged_set), ("F", pair_set)], False)
        i_file = os.path.join(folder, "i.mtz")
        write(i_file, [("IMEAN", merged_set), ("I", pair_set),
                       ("I_2", pair_set)], True)
        for file_name, plain, xtriage_flag in (
                (f_file, "F,SIGF", "F(+),SIGF(+),F(-),SIGF(-)"),
                (i_file, "IMEAN,SIGIMEAN", "IMEAN,SIGIMEAN")):
            err = StringIO()
            try:
                array_for(file_name, None, err=err)
                raise AssertionError("no ambiguity in %s" % file_name)
            except Sorry:
                message = err.getvalue()
            assert "Please use miller_array.labels.name" in message, message
            # a plain refinement: the merged array, by a label that
            # selects it alone
            recovery = create_analyzer().analyze(
                log_text=message, program="phenix.refine",
                context={"project_advice": ""}, session=MockSession(
                    {"raw_advice": "Refine the model."}))
            assert_equal(recovery.selected_choice, plain)
            assert_equal(array_for(file_name, recovery.selected_label), plain)
            # every flag of a recovery of xtriage selects one array
            recovery = create_analyzer().analyze(
                log_text=message.replace(
                    "miller_array.labels.name",
                    "scaling.input.xray_data.obs_labels"),
                program="phenix.xtriage",
                context={"project_advice": ""}, session=MockSession(
                    {"raw_advice": "Refine the model."}))
            assert_equal(array_for(file_name, recovery.selected_label), plain)
            for value in recovery.flags.values():
                assert_equal(array_for(file_name, value), xtriage_flag)
            # a request for anomalous data: the first array of pairs
            recovery = create_analyzer().analyze(
                log_text=message, program="phenix.refine",
                context={"project_advice": ""}, session=MockSession(
                    {"raw_advice": "Use the anomalous data."}))
            assert_equal(array_for(file_name, recovery.selected_label),
                         recovery.selected_choice)
            assert "(+)" in recovery.selected_choice
    finally:
        shutil.rmtree(folder)
    print("  PASSED")


def test_users_request_decides_the_phases_too():
    """The same decision selects among several arrays of experimental
    phases: with the user's own words, a plain refinement gets the
    standard coefficients and not the anomalous ones."""
    log = """
Multiple equally suitable arrays of experimental phases found.

Possible choices:
  /data/refine_data.mtz:HLAM,HLBM,HLCM,HLDM
  /data/refine_data.mtz:HLanomA,HLanomB,HLanomC,HLanomD

Please use miller_array.labels.name
to specify an unambiguous substring of the target label.

Sorry: Multiple equally suitable arrays of experimental phases found.
"""
    def selected(data):
        recovery = create_analyzer().analyze(
            log_text=log, program="phenix.refine",
            context={"project_advice": LIVE_REWRITTEN_ADVICE},
            session=MockSession(data))
        assert_equal(recovery.error_type, "ambiguous_experimental_phases")
        return recovery.selected_choice
    assert_equal(selected({}), "HLanomA,HLanomB,HLanomC,HLanomD")
    assert_equal(selected({"raw_advice": LIVE_RAW_ADVICE}),
                 "HLAM,HLBM,HLCM,HLDM")
    assert_equal(selected({"raw_advice": "Refine with the SAD phases."}),
                 "HLanomA,HLanomB,HLanomC,HLanomD")


# =============================================================================
# TEST RUNNER
# =============================================================================

def run_all_tests():
    """Run all tests with fail-fast behavior (cctbx style)."""
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
