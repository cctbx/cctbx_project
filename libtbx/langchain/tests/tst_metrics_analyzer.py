#!/usr/bin/env python
"""
Unit tests for metrics_analyzer.py

Tests:
- derive_metrics_from_history with various history formats
- analyze_metrics_trend for plateau detection
- Edge cases: empty history, missing metrics, non-monotonic R-free
"""

from __future__ import absolute_import, division, print_function

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    from libtbx.langchain.agent.metrics_analyzer import (
        derive_metrics_from_history,
        analyze_metrics_trend,
        get_latest_resolution,
        get_best_r_free,
        format_trend_for_prompt
    )
except ImportError:
    from agent.metrics_analyzer import (
        derive_metrics_from_history,
        analyze_metrics_trend,
        get_latest_resolution,
        get_best_r_free,
        format_trend_for_prompt
    )

# Imported here, not inside a test: a failed import must fail the run.
try:
    from libtbx.langchain.agent import graph_nodes
except ImportError:
    from agent import graph_nodes


def test_empty_history():
    """Test with empty history."""
    print("Test: empty_history")

    metrics = derive_metrics_from_history([])
    assert metrics == [], "Expected empty list for empty history"

    trend = analyze_metrics_trend([])
    assert trend["should_stop"] == False
    assert trend["trend_summary"] == "No refinement history"

    print("  PASSED")


def test_derive_metrics_dict_format():
    """Test metrics extraction from dict history entries."""
    print("Test: derive_metrics_dict_format")

    history = [
        {
            "cycle_number": 1,
            "program": "phenix.xtriage",
            "analysis": {"resolution": 2.5},
            "result": "SUCCESS"
        },
        {
            "cycle_number": 2,
            "program": "phenix.phaser",
            "analysis": {"tfz": 24.5, "llg": 544},
            "result": "SUCCESS TFZ=24.5"
        },
        {
            "cycle_number": 3,
            "program": "phenix.refine",
            "analysis": {"r_free": 0.35, "r_work": 0.30},
            "result": "R-free=0.35"
        }
    ]

    metrics = derive_metrics_from_history(history)

    assert len(metrics) == 3, "Expected 3 metrics entries"
    assert metrics[0]["resolution"] == 2.5
    assert metrics[1]["tfz"] == 24.5
    assert metrics[1]["llg"] == 544
    assert metrics[2]["r_free"] == 0.35
    assert metrics[2]["r_work"] == 0.30

    print("  PASSED")


def test_derive_metrics_string_format():
    """Test metrics extraction from legacy string history entries."""
    print("Test: derive_metrics_string_format")

    history = [
        "phenix.xtriage resolution=2.5",
        "phenix.phaser TFZ=24.5 LLG=544",
        "phenix.refine R-free: 0.35 R-work: 0.30"
    ]

    metrics = derive_metrics_from_history(history)

    assert len(metrics) == 3
    assert metrics[0]["resolution"] == 2.5
    assert metrics[1]["tfz"] == 24.5
    assert metrics[2]["r_free"] == 0.35

    print("  PASSED")


def test_derive_metrics_fallback_to_result():
    """Test that metrics are extracted from result field when analysis is empty."""
    print("Test: derive_metrics_fallback_to_result")

    history = [
        {
            "cycle_number": 1,
            "program": "phenix.refine",
            "analysis": {},  # Empty analysis
            "result": "Final R-free: 0.28, R-work: 0.24"
        }
    ]

    metrics = derive_metrics_from_history(history)

    assert len(metrics) == 1
    assert metrics[0]["r_free"] == 0.28
    assert metrics[0]["r_work"] == 0.24

    print("  PASSED")


def test_trend_improving():
    """Test trend analysis with improving R-free."""
    print("Test: trend_improving")

    metrics = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.40},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.35},
        {"cycle": 3, "program": "phenix.refine", "r_free": 0.30},
    ]

    trend = analyze_metrics_trend(metrics)

    assert trend["should_stop"] == False
    assert trend["improvement_rate"] > 10  # >10% improvement
    assert "improving" in trend["trend_summary"].lower()
    assert trend["consecutive_refines"] == 3

    print("  PASSED")


def test_trend_plateau():
    """Test plateau detection (0.3% improvement for 3+ cycles)."""
    print("Test: trend_plateau")

    # Need 4 values to detect plateau over last 3 improvements
    # Each improvement < 0.3%
    metrics = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.300},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.2995},  # 0.17% improvement
        {"cycle": 3, "program": "phenix.refine", "r_free": 0.2991},  # 0.13% improvement
        {"cycle": 4, "program": "phenix.refine", "r_free": 0.2988},  # 0.10% improvement
        {"cycle": 5, "program": "phenix.refine", "r_free": 0.2986},  # 0.07% improvement
    ]

    trend = analyze_metrics_trend(metrics)

    assert trend["should_stop"] == True
    assert "PLATEAU" in trend["reason"]
    assert trend["recommendation"] == "stop"

    print("  PASSED")


def test_trend_success():
    """Test success detection (R-free well below target)."""
    print("Test: trend_success")

    # Test 1: Success without validation - should recommend validation, not stop
    metrics_no_validation = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.30},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.22},
    ]

    trend = analyze_metrics_trend(metrics_no_validation, resolution=2.5)

    assert trend["should_stop"] == False, "Should not stop without validation"
    assert trend["recommendation"] == "validate", "Should recommend validation"
    assert trend["suggest_validation"] == True

    # Test 2: Success with validation - should stop
    metrics_with_validation = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.30},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.22},
        {"cycle": 3, "program": "phenix.molprobity"},  # Validation done
    ]

    trend2 = analyze_metrics_trend(metrics_with_validation, resolution=2.5)

    assert trend2["should_stop"] == True
    assert "SUCCESS" in trend2["reason"]

    print("  PASSED")


def test_trend_borderline():
    """Test borderline R-free (close to target but not auto-stop)."""
    print("Test: trend_borderline")

    # Resolution 2.5Å -> target 0.25, success threshold 0.23
    # R-free 0.24 is borderline - should NOT auto-stop, let LLM decide
    metrics = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.30},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.24},
    ]

    trend = analyze_metrics_trend(metrics, resolution=2.5)

    # Should NOT auto-stop for borderline cases
    assert trend["should_stop"] == False
    assert "could try autobuild" in trend["trend_summary"]

    print("  PASSED")


def test_trend_excessive_refines():
    """Test excessive refinement detection (8+ cycles)."""
    print("Test: trend_excessive_refines")

    # Need 8+ consecutive refines to trigger excessive
    metrics = [
        {"cycle": i, "program": "phenix.refine", "r_free": 0.30 - i*0.005}
        for i in range(9)
    ]

    trend = analyze_metrics_trend(metrics)

    assert trend["should_stop"] == True
    assert "EXCESSIVE" in trend["reason"]
    assert trend["consecutive_refines"] == 9

    print("  PASSED")


def test_trend_worsening():
    """Test detection of worsening R-free."""
    print("Test: trend_worsening")

    metrics = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.28},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.30},  # Got worse
    ]

    trend = analyze_metrics_trend(metrics)

    assert trend["should_stop"] == False  # Don't auto-stop, but warn
    assert trend["improvement_rate"] < 0
    assert trend["recommendation"] == "consider_stopping"

    print("  PASSED")


def test_trend_non_monotonic():
    """Test with non-monotonic R-free (temporary increase)."""
    print("Test: trend_non_monotonic")

    metrics = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.35},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.32},
        {"cycle": 3, "program": "phenix.refine", "r_free": 0.34},  # Temporary increase
        {"cycle": 4, "program": "phenix.refine", "r_free": 0.29},  # Recovered
    ]

    trend = analyze_metrics_trend(metrics)

    # Should see improvement from 0.34 to 0.29
    assert trend["improvement_rate"] > 10
    assert trend["should_stop"] == False

    print("  PASSED")


def test_trend_mixed_programs():
    """Test with mixed programs (non-refine cycles interleaved)."""
    print("Test: trend_mixed_programs")

    metrics = [
        {"cycle": 1, "program": "phenix.xtriage", "resolution": 2.5},
        {"cycle": 2, "program": "phenix.phaser", "tfz": 24},
        {"cycle": 3, "program": "phenix.refine", "r_free": 0.35},
        {"cycle": 4, "program": "phenix.ligandfit", "r_free": None},  # No R-free
        {"cycle": 5, "program": "phenix.refine", "r_free": 0.30},
    ]

    trend = analyze_metrics_trend(metrics)

    # Should only count 2 refine cycles for R-free trend
    assert len(trend["r_free_trend"]) == 2
    # Consecutive refines should be 1 (only the last one)
    assert trend["consecutive_refines"] == 1

    print("  PASSED")


def test_trend_cryoem_target_no_validation():
    """Cryo-EM CC > target WITHOUT validation: don't stop yet.

    v116.12 / v116.13 behavior: the cryo-EM SUCCESS branch defers
    auto-stop until validation has been run, mirroring the X-ray
    branch (see test_trend_success).  When the trend would otherwise
    fire stop, the analyzer instead returns should_stop=False with a
    reason that recommends validation.

    See ARCHITECTURE.md "Cryo-EM Validation Symmetry Completion
    (v116.13)" for the full rationale.
    """
    print("Test: trend_cryoem_target_no_validation")

    metrics = [
        {"cycle": 1, "program": "phenix.mtriage", "resolution": 3.0},
        {"cycle": 2, "program": "phenix.real_space_refine", "map_cc": 0.65},
        {"cycle": 3, "program": "phenix.real_space_refine", "map_cc": 0.72},
        {"cycle": 4, "program": "phenix.real_space_refine", "map_cc": 0.78},
    ]

    trend = analyze_metrics_trend(metrics, experiment_type="cryoem")

    assert trend["should_stop"] == False, \
        "Cryo-EM CC > target without validation MUST NOT auto-stop " \
        "(v116.12/v116.13). Got should_stop=%r reason=%r" % \
        (trend["should_stop"], trend.get("reason"))
    # The reason should mention validation.  Phrasing may vary between
    # metric_evaluator (live YAML path) and metrics_analyzer (hardcoded
    # fallback); we accept any reason that contains "validation".
    reason = (trend.get("reason") or "").lower()
    assert "validation" in reason, \
        "Reason should mention validation; got %r" % trend.get("reason")

    print("  PASSED")


def test_trend_cryoem_target_with_validation():
    """Cryo-EM CC > target WITH validation done: stop.

    Inverse of test_trend_cryoem_target_no_validation.  Once
    phenix.molprobity (or phenix.validation_cryoem) has been run,
    the cryo-EM SUCCESS branch is allowed to fire and should_stop
    becomes True.  This matches the X-ray behavior in test_trend_success.
    """
    print("Test: trend_cryoem_target_with_validation")

    metrics = [
        {"cycle": 1, "program": "phenix.mtriage", "resolution": 3.0},
        {"cycle": 2, "program": "phenix.real_space_refine", "map_cc": 0.65},
        {"cycle": 3, "program": "phenix.real_space_refine", "map_cc": 0.72},
        {"cycle": 4, "program": "phenix.real_space_refine", "map_cc": 0.78},
        # Validation HAS been run — this is what flips the gate.
        {"cycle": 5, "program": "phenix.molprobity"},
    ]

    trend = analyze_metrics_trend(metrics, experiment_type="cryoem")

    assert trend["should_stop"] == True, \
        "Cryo-EM CC > target WITH validation done should stop. " \
        "Got should_stop=%r reason=%r" % \
        (trend["should_stop"], trend.get("reason"))
    assert "SUCCESS" in trend["reason"]
    assert "0.75" in trend["reason"] or "CC" in trend["reason"]

    print("  PASSED")


def test_validation_of_an_earlier_model_does_not_count():
    """The success stop needs a validation of the latest model: a
    validation followed by a refinement does not count; one after the
    last refinement does.  The same with the YAML evaluator (the one
    the agent uses unless it is switched off) and without it."""
    print("Test: validation_of_an_earlier_model_does_not_count")

    xray = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.30},
        {"cycle": 2, "program": "phenix.molprobity"},
        {"cycle": 3, "program": "phenix.refine", "r_free": 0.18},
    ]
    cryoem = [
        {"cycle": 1, "program": "phenix.mtriage", "resolution": 3.0},
        {"cycle": 2, "program": "phenix.real_space_refine", "map_cc": 0.72},
        {"cycle": 3, "program": "phenix.molprobity"},
        {"cycle": 4, "program": "phenix.real_space_refine", "map_cc": 0.78},
    ]
    for use_yaml in (False, True):
        def trend_of(history, **kw):
            """Trend of history with the evaluator of this pass."""
            return analyze_metrics_trend(
                history, use_yaml_evaluator=use_yaml, **kw)
        trend = trend_of(xray, resolution=2.0)
        assert trend["should_stop"] == False, (use_yaml, trend)
        trend = trend_of(
            xray + [{"cycle": 4, "program": "phenix.molprobity"}],
            resolution=2.0)
        assert trend["should_stop"] == True and \
            "SUCCESS" in trend["reason"], (use_yaml, trend)
        # a program that does not change the model after the validation
        trend = trend_of(
            xray + [{"cycle": 4, "program": "phenix.model_vs_data"},
                    {"cycle": 5, "program": "phenix.xtriage"}],
            resolution=2.0)
        assert trend["should_stop"] == True, (use_yaml, trend)

        trend = trend_of(cryoem, experiment_type="cryoem")
        assert trend["should_stop"] == False, (use_yaml, trend)
        trend = trend_of(
            cryoem + [{"cycle": 5, "program": "phenix.validation_cryoem"}],
            experiment_type="cryoem")
        assert trend["should_stop"] == True, (use_yaml, trend)

    print("  PASSED")


def test_failed_run_and_prediction_alone_keep_the_validation():
    """From history entries: a failed refinement and a prediction alone
    after the validation do not change the model, so the validation
    still counts (as for validation_done in workflow_state); a
    refinement that ran does not leave it standing."""
    print("Test: failed_run_and_prediction_alone_keep_the_validation")

    def entry(program, arguments, result="SUCCESS", **analysis):
        """A history entry as the client sends it."""
        return {"program": program, "result": result,
                "command": "%s %s" % (program, arguments),
                "analysis": analysis}
    start = [
        entry("phenix.refine", "model.pdb data.mtz", r_free=0.18),
        entry("phenix.molprobity", "refine_001.pdb"),
    ]
    later = (
        (entry("phenix.refine", "refine_001.pdb data.mtz",
               result="FAILED: Sorry: no test set"), True),
        ({"program": "phenix.refine", "status": "FAILED",
          "command": "phenix.refine refine_001.pdb data.mtz"}, True),
        (entry("phenix.predict_and_build",
               "seq.fa data.mtz stop_after_predict=True"), True),
        (entry("phenix.xtriage", "data.mtz"), True),
        (entry("phenix.refine", "refine_001.pdb data.mtz"), False),
        (entry("phenix.predict_and_build", "seq.fa data.mtz"), False),
    )
    for last, stops in later:
        metrics = derive_metrics_from_history(start + [last])
        assert metrics[-1]["changes_model"] == (not stops), (last, metrics)
        for use_yaml in (False, True):
            trend = analyze_metrics_trend(
                metrics, resolution=2.0, use_yaml_evaluator=use_yaml)
            assert trend["should_stop"] == stops, (last, use_yaml, trend)
    # A failed refinement that reports an R-free: that figure is then
    # the latest one, and it is not that of the model that was
    # validated, so there is no stop
    metrics = derive_metrics_from_history([
        entry("phenix.refine", "model.pdb data.mtz", r_free=0.40),
        entry("phenix.molprobity", "refine_001.pdb"),
        entry("phenix.refine", "refine_001.pdb data.mtz",
              result="FAILED: Sorry: out of memory", r_free=0.18)])
    assert metrics[-1]["changes_model"] == True, metrics
    for use_yaml in (False, True):
        trend = analyze_metrics_trend(
            metrics, resolution=2.0, use_yaml_evaluator=use_yaml)
        assert trend["should_stop"] == False, (use_yaml, trend)
    # the same for the map CC of a failed real-space refinement; one
    # that reports none leaves the validation of the 0.78 model standing
    for first_cc, second_cc, failed_cc, stops in (
            (0.70, 0.72, 0.78, False), (0.72, 0.78, None, True)):
        failed = {"map_cc": failed_cc} if failed_cc else {}
        metrics = derive_metrics_from_history([
            entry("phenix.mtriage", "map.mrc", resolution=3.0),
            entry("phenix.real_space_refine", "model.pdb map.mrc",
                  map_cc=first_cc),
            entry("phenix.real_space_refine", "model_rsr.pdb map.mrc",
                  map_cc=second_cc),
            entry("phenix.validation_cryoem", "model_rsr.pdb map.mrc"),
            entry("phenix.real_space_refine", "model_rsr.pdb map.mrc",
                  result="FAILED: Sorry: out of memory", **failed)])
        assert metrics[-1]["changes_model"] == (not stops), metrics
        for use_yaml in (False, True):
            trend = analyze_metrics_trend(
                metrics, experiment_type="cryoem",
                use_yaml_evaluator=use_yaml)
            assert trend["should_stop"] == stops, (failed_cc, use_yaml, trend)
    metrics = derive_metrics_from_history(start + [later[0][0]])
    # the entries before: a refinement changes the model, a validation
    # does not
    assert [m["changes_model"] for m in metrics[:2]] == [True, False]
    # an entry without changes_model (the graph adds one from the
    # current log when the client does not name its program) is judged
    # by its program name
    by_name = [dict(m) for m in derive_metrics_from_history(start)]
    by_name.append({"cycle": 3, "program": "phenix.refine", "r_free": 0.17})
    for use_yaml in (False, True):
        trend = analyze_metrics_trend(
            by_name, resolution=2.0, use_yaml_evaluator=use_yaml)
        assert trend["should_stop"] == False, (use_yaml, trend)

    print("  PASSED")


def _perceive(history, log_text, log_program, experiment_type="xray"):
    """
    Run the perceive node on a request.

    Args:
        history: History entries as the client sends them
        log_text: Log of the last run
        log_program: session_info["log_program"]: the program of the
            last history entry when the client has confirmed that the
            log is that entry's, else None
        experiment_type: session_info["experiment_type"]

    Returns:
        tuple: (last entry of metrics_history, metrics_trend)
    """
    state = graph_nodes.perceive({
        "history": history, "log_text": log_text,
        "available_files": [], "cycle_number": len(history) + 1,
        "max_cycles": 20, "user_advice": "",
        "session_info": {"log_program": log_program,
                         "experiment_type": experiment_type}})
    return state["metrics_history"][-1], state["metrics_trend"]


def test_entry_of_the_current_log_says_if_it_changed_the_model():
    """perceive adds an entry for the log of the last run.  When the
    client says the log is the last history entry's (log_program), the
    entry says whether that run changed the model, by the rule for the
    entries before it; so a failed run or a prediction alone after a
    validation does not put the stop off by a cycle.  Without that word
    of the client the entry is judged by its program name, as before."""
    print("Test: entry_of_the_current_log_says_if_it_changed_the_model")

    def entry(program, arguments, result="SUCCESS", **analysis):
        """A history entry as the client sends it."""
        return {"program": program, "result": result,
                "command": "%s %s" % (program, arguments),
                "analysis": analysis}
    start = [
        entry("phenix.xtriage", "data.mtz", resolution=2.0),
        entry("phenix.refine", "model.pdb data.mtz", r_free=0.18,
              r_work=0.15),
        entry("phenix.molprobity", "refine_001.pdb"),
    ]
    failed = entry("phenix.refine", "refine_001.pdb data.mtz",
                   result="FAILED: Sorry: no test set")
    only_resolution = "Resolution range: 30.0 - 2.0\nSorry: no test set\n"
    with_r_free = ("Resolution range: 30.0 - 2.0\n"
                   "Final R-work = 0.1500, R-free = 0.1700\n")

    # a failed refinement that reports no R-free: the validated model
    # is still the latest one
    last, trend = _perceive(start + [failed], only_resolution,
                            "phenix.refine")
    assert last.get("changes_model") is False, last
    assert trend["should_stop"] == True and \
        "SUCCESS" in trend["reason"], trend
    # the same request from a client that does not name the log's
    # program: the entry is as before (judged by the program name the
    # server reads from the log)
    last, trend = _perceive(start + [failed], only_resolution, None)
    assert "changes_model" not in last, last
    # the same when the last entry has no program name either
    last, trend = _perceive(
        start + [{"result": "FAILED: Sorry: no test set"}],
        only_resolution, None)
    assert "changes_model" not in last, last
    # the client names a program that is not the last entry's (no
    # client does): that entry is not used, and by its name the
    # program changes the model, so there is no stop yet
    last, trend = _perceive(start + [failed], only_resolution,
                            "phenix.autobuild")
    assert "changes_model" not in last, last
    assert trend["should_stop"] == False, trend
    # no history at all, whatever the client names
    last, trend = _perceive([], only_resolution, "phenix.refine")
    assert "changes_model" not in last, last
    # a history that ends with a line of text has no entry to read
    last, trend = _perceive(start + ["phenix.refine failed"],
                            only_resolution, "phenix.refine")
    assert "changes_model" not in last, last
    assert trend["should_stop"] == False, trend
    # a failed refinement whose log has an R-free: that figure is now
    # the latest one and is not the validated model's
    last, trend = _perceive(start + [failed], with_r_free, "phenix.refine")
    assert last.get("changes_model") is True and \
        last["r_free"] == 0.17, last
    assert trend["should_stop"] == False, trend
    # a refinement that ran: a new model, to be validated
    last, trend = _perceive(
        start + [entry("phenix.refine", "refine_001.pdb data.mtz")],
        with_r_free, "phenix.refine")
    assert last.get("changes_model") is True, last
    assert trend["should_stop"] == False, trend
    # a prediction alone makes no new model of the structure
    last, trend = _perceive(
        start + [entry("phenix.predict_and_build",
                       "seq.fa data.mtz stop_after_predict=True")],
        only_resolution, "phenix.predict_and_build")
    assert last.get("changes_model") is False, last
    assert trend["should_stop"] == True, trend

    # the map CC of a failed real-space refinement is read the same way
    cryoem = [
        entry("phenix.mtriage", "map.mrc", resolution=3.0),
        entry("phenix.real_space_refine", "model.pdb map.mrc",
              map_cc=0.72),
        entry("phenix.real_space_refine", "model_rsr.pdb map.mrc",
              map_cc=0.78),
        entry("phenix.validation_cryoem", "model_rsr.pdb map.mrc"),
        entry("phenix.real_space_refine", "model_rsr.pdb map.mrc",
              result="FAILED: Sorry: out of memory"),
    ]
    for log_text, changes in (
            ("Resolution: 3.0\nCC_mask  : 0.80\n", True),
            ("Resolution: 3.0\nSorry: out of memory\n", False)):
        last, trend = _perceive(cryoem, log_text,
                                "phenix.real_space_refine", "cryoem")
        assert last.get("changes_model") is changes, (log_text, last)
        assert trend["should_stop"] == (not changes), (log_text, trend)

    print("  PASSED")


def test_dynamic_resolution_target():
    """Test dynamic R-free target based on resolution."""
    print("Test: dynamic_resolution_target")

    # Low resolution (3.5Å) -> target 0.30, success threshold 0.28
    # R-free 0.27 should trigger validation recommendation (not stop without validation)
    metrics1 = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.27},
    ]
    trend1 = analyze_metrics_trend(metrics1, resolution=3.5)
    # Without validation, should recommend validate, not stop
    assert trend1["should_stop"] == False, "Should not stop without validation"
    assert trend1["recommendation"] == "validate"

    # With validation, should stop
    metrics1_val = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.27},
        {"cycle": 2, "program": "phenix.molprobity"},
    ]
    trend1_val = analyze_metrics_trend(metrics1_val, resolution=3.5)
    assert trend1_val["should_stop"] == True  # 0.27 < 0.28 (success threshold) + validated

    # Low resolution (3.5Å) -> R-free 0.29 is borderline (below target but above success threshold)
    metrics1b = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.29},
    ]
    trend1b = analyze_metrics_trend(metrics1b, resolution=3.5)
    assert trend1b["should_stop"] == False  # 0.29 > 0.28 (borderline, not auto-stop)
    assert "could try autobuild" in trend1b["trend_summary"]

    # High resolution (1.5Å) -> target 0.20, success threshold 0.18
    metrics2 = [{"cycle": 1, "program": "phenix.refine", "r_free": 0.22}]
    trend2 = analyze_metrics_trend(metrics2, resolution=1.5)
    assert trend2["should_stop"] == False  # 0.22 > 0.20 (above target)

    print("  PASSED")


def test_get_latest_resolution():
    """Test resolution extraction from metrics."""
    print("Test: get_latest_resolution")

    metrics = [
        {"cycle": 1, "program": "phenix.xtriage", "resolution": 2.5},
        {"cycle": 2, "program": "phenix.refine", "resolution": None},
    ]

    res = get_latest_resolution(metrics)
    assert res == 2.5

    print("  PASSED")


def test_get_best_r_free():
    """Test best R-free extraction."""
    print("Test: get_best_r_free")

    metrics = [
        {"cycle": 1, "program": "phenix.refine", "r_free": 0.35},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.28},
        {"cycle": 3, "program": "phenix.refine", "r_free": 0.30},  # Got worse
    ]

    best = get_best_r_free(metrics)
    assert best == 0.28

    print("  PASSED")


def test_format_trend_for_prompt():
    """Test prompt formatting."""
    print("Test: format_trend_for_prompt")

    trend = {
        "should_stop": True,
        "reason": "PLATEAU: R-free improvement stalled",
        "trend_summary": "R-free: 0.30 -> 0.29 -> 0.289",
        "consecutive_refines": 3,
        "consecutive_rsr": 0,
        "recommendation": "stop"
    }

    formatted = format_trend_for_prompt(trend)

    assert "REFINEMENT PROGRESS" in formatted
    assert "0.30" in formatted
    assert "STOP RECOMMENDED" in formatted
    assert "PLATEAU" in formatted

    print("  PASSED")


def test_first_refinement():
    """Test trend with only one refinement cycle."""
    print("Test: first_refinement")

    metrics = [
        {"cycle": 1, "program": "phenix.xtriage", "resolution": 2.5},
        {"cycle": 2, "program": "phenix.refine", "r_free": 0.35},
    ]

    trend = analyze_metrics_trend(metrics)

    assert trend["should_stop"] == False
    assert "first refinement" in trend["trend_summary"].lower()
    assert trend["improvement_rate"] == 0.0  # No previous to compare

    print("  PASSED")


def test_autobuild_rfree_extraction():
    """Test extraction of R-free from autobuild table format."""
    print("Test: autobuild_rfree_extraction")

    # Simulate autobuild output in result text
    autobuild_result = """
    Running autobuild...

    SOLUTION  CYCLE     R        RFREE     BUILT   PLACED
    1         1      0.21        0.25      0       0

    Best model: overall_best.pdb
    """

    history = [
        {
            "cycle_number": 1,
            "program": "phenix.autobuild",
            "result": autobuild_result,
        }
    ]

    metrics = derive_metrics_from_history(history)
    assert len(metrics) == 1
    assert metrics[0]["program"] == "phenix.autobuild"
    assert metrics[0]["r_free"] == 0.25, f"Expected R-free 0.25, got {metrics[0]['r_free']}"

    print("  PASSED")


def run_all_tests():
    """Run all tests with fail-fast behavior (cctbx style)."""
    from tests.tst_utils import run_tests_with_fail_fast
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
