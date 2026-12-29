"""
Metrics Analyzer for PHENIX AI Agent.

Extracts metrics from history and analyzes trends to detect:
- Refinement plateaus (R-free stopped improving)
- Success conditions (R-free below target)
- Excessive refinement (too many consecutive cycles)

Design: Metrics are derived from history on each call, not persisted.
This keeps the API clean and ensures metrics always match history.

Uses YAML-driven evaluation via MetricEvaluator.
"""

from __future__ import absolute_import, division, print_function
import re

# Import YAML-driven evaluator
try:
    from libtbx.langchain.agent.metric_evaluator import analyze_refinement_trend
except ImportError:
    try:
        from agent.metric_evaluator import analyze_refinement_trend
    except ImportError:
        analyze_refinement_trend = None


# =============================================================================
# METRICS EXTRACTION
# =============================================================================

def _entry_changes_model(entry, reports_metrics=False):
    """
    Check if a history entry is a run that changes the model, by the
    rule that clears validation_done in workflow_state._analyze_history.

    Args:
        entry: A history entry (dict with 'program', 'command',
            'result' and 'status', each optional)
        reports_metrics: True if R-free or map CC was read from the
            entry

    Returns:
        bool: False for a run that workflow_state._changes_model does
        not name (a prediction alone is one), and for a failed run
        (workflow_state._run_failed) of another program unless
        reports_metrics is True: its figures are then the latest ones,
        and they may not be those of the model that was validated
        before it (the cautious choice).  True otherwise.
    """
    try:
        from libtbx.langchain.agent.workflow_state import (
            _changes_model, _run_failed)
    except ImportError:
        from agent.workflow_state import _changes_model, _run_failed
    changes = _changes_model((entry.get("program") or "").lower(),
                             (entry.get("command") or "").lower())
    if _run_failed(entry.get("result", ""), entry.get("status")):
        return bool(changes and reports_metrics)
    return changes


def _entry_failed(entry):
    """True if the run of a history entry failed
    (workflow_state._run_failed)."""
    try:
        from libtbx.langchain.agent.workflow_state import _run_failed
    except ImportError:
        from agent.workflow_state import _run_failed
    return bool(_run_failed(entry.get("result", ""), entry.get("status")))


def derive_metrics_from_history(history):
    """
    Extract metrics from each cycle in history.

    This reconstructs metrics_history from the history list that's
    passed from the client on every call. No new API fields needed.

    Args:
        history: List of cycle records from client. Can be:
            - List of dicts with 'program', 'analysis', 'result' keys
            - List of strings (legacy format)
            - Mixed

    Returns:
        list: [{cycle, program, r_free, r_work, tfz, llg, resolution, map_cc}, ...]
        An entry made from a dict also has changes_model
        (_entry_changes_model) and run_failed (_entry_failed), read by
        _validated_since_last_model_change.
    """
    if not history:
        return []

    metrics_history = []

    for i, entry in enumerate(history):
        cycle_num = i + 1

        if isinstance(entry, str):
            # Legacy string format - try to parse metrics from text
            metrics = _parse_metrics_from_string(entry)
            metrics["cycle"] = cycle_num
            metrics_history.append(metrics)

        elif isinstance(entry, dict):
            metrics = {
                "cycle": entry.get("cycle_number", cycle_num),
                "program": entry.get("program", "unknown"),
                "r_free": None,
                "r_work": None,
                "tfz": None,
                "llg": None,
                "resolution": None,
                "map_cc": None,
            }

            # Extract from analysis dict if present
            # Coerce via _safe_float: JSON round-tripping can turn
            # floats into strings (e.g. 0.385 → "0.385"), which
            # causes TypeError in downstream arithmetic.
            analysis = entry.get("analysis", {})
            if isinstance(analysis, dict):
                metrics["r_free"] = _safe_float(analysis.get("r_free"))
                metrics["r_work"] = _safe_float(analysis.get("r_work"))
                metrics["tfz"] = _safe_float(analysis.get("tfz"))
                metrics["llg"] = _safe_float(analysis.get("llg"))
                metrics["resolution"] = _safe_float(analysis.get("resolution"))
                metrics["map_cc"] = _safe_float(analysis.get("map_cc"))

            # Also check result/summary/analysis for metrics (fallback)
            result_text = str(entry.get("result", "") or entry.get("summary", ""))
            # analysis may be a text string (FINAL QUALITY METRICS REPORT format)
            # or a dict — include it in the search text either way
            _analysis = entry.get("analysis", "")
            if isinstance(_analysis, str) and _analysis:
                result_text = result_text + "\n" + _analysis

            # Broad r_free pattern: matches "R-free:", "R Free:", "R_Free:", "R Free ="
            _RFREE_PAT = r"R[- _][Ff]ree[:\s=]+([0-9.]+)"
            _RWORK_PAT = r"R[- _][Ww]ork[:\s=]+([0-9.]+)"

            # Only fill in missing values from result/analysis text
            if not metrics["r_free"]:
                metrics["r_free"] = _extract_float(result_text, _RFREE_PAT)
            # Try autobuild table format: "SOLUTION  CYCLE     R        RFREE"
            # followed by data row like "1         1      0.21        0.25"
            if not metrics["r_free"]:
                metrics["r_free"] = _extract_autobuild_rfree(result_text)
            if not metrics["r_work"]:
                metrics["r_work"] = _extract_float(result_text, _RWORK_PAT)
            if not metrics["tfz"]:
                metrics["tfz"] = _extract_float(result_text, r"TFZ[=:\s]+([0-9.]+)")
            if not metrics["llg"]:
                metrics["llg"] = _extract_float(result_text, r"LLG[=:\s]+([0-9.]+)")
            # Resolution text-fallback: the structured "analysis" dict often
            # omits resolution even though it appears in the refine/xtriage
            # result text.  Without this, metrics_history carries resolution=None
            # and the stop evaluator loses the resolution-banded R-free target.
            # (Defense-in-depth; perceive() also prefers state["session_resolution"].)
            # Uses _extract_resolution (not _extract_float) to avoid mis-reading
            # "Anomalous Resolution" / "Resolution range: lo - hi" forms.
            if not metrics["resolution"]:
                metrics["resolution"] = _extract_resolution(result_text)
            if not metrics["map_cc"]:
                # Try multiple patterns for map_cc extraction
                # Pattern 1: CC_mask (the actual format from real_space_refine)
                metrics["map_cc"] = _extract_float(result_text, r"CC_mask\s*[:=]\s*([0-9.]+)")
                # Pattern 2: Map-CC or map_CC
                if not metrics["map_cc"]:
                    metrics["map_cc"] = _extract_float(result_text, r"[Mm]ap[-_\s]?CC\s*[:=]\s*([0-9.]+)")
                # Pattern 3: Model-vs-map CC
                if not metrics["map_cc"]:
                    metrics["map_cc"] = _extract_float(result_text, r"[Mm]odel[-_\s]?vs[-_\s]?map\s+CC\s*[:=]?\s*([0-9.]+)")

            # Detect program from command if not in entry
            if metrics["program"] == "unknown":
                cmd = entry.get("command", "")
                metrics["program"] = _detect_program_from_command(cmd)

            metrics["changes_model"] = _entry_changes_model(
                entry, reports_metrics=(metrics["r_free"] is not None or
                                        metrics["map_cc"] is not None))
            metrics["run_failed"] = _entry_failed(entry)
            metrics_history.append(metrics)

    return metrics_history


def _extract_float(text, pattern):
    """Extract float from text using regex pattern."""
    if not text:
        return None
    match = re.search(pattern, text, re.IGNORECASE)
    if match:
        try:
            return float(match.group(1))
        except (ValueError, IndexError):
            pass
    return None


def _extract_resolution(text):
    r"""Extract the data (high-resolution) limit from program result text.

    This is NOT a plain `_extract_float` with a "resolution" pattern, because a
    naive first-match regex mis-reads real PHENIX output.  Hazards handled:

      - ``Anomalous Resolution: 2.10`` appears (in xtriage output) BEFORE the
        data ``Resolution: 1.74``; a first-match grabs 2.10.  The anomalous span
        is stripped from each line first (so a real resolution sharing the line
        is still found).
      - ``Resolution range: 20.0 - 1.74`` -> take the high-resolution limit
        (the second number, 1.74), not the low-resolution 20.0.  A first-match
        ``[0-9.]+`` grabs 20.0 (or, anchored after a colon, fails entirely).
      - Multiple ``Resolution:`` lines -> the LAST one wins, since program
        summaries / final tables appear near the bottom of the log.
      - A decimal point is REQUIRED (``[0-9]+\.[0-9]+``); this avoids matching
        integer headers such as ``Completeness in resolution range: 1`` as a
        1.0 Angstrom resolution.  PHENIX prints resolutions with decimals.

    A sanity bound (0.5 < res < 20) mirrors find_resolution()'s history branch
    so a stray parse can't feed a nonsense value to the resolution-banded target
    lookup.  Returns a float, or None.
    """
    if not text:
        return None
    best = None
    for raw in text.splitlines():
        # Strip an "anomalous resolution: NN.NN" span so it can't be taken as the
        # data resolution, while preserving any real resolution on the same line.
        line = re.sub(r'anomalous\s+resolution[:\s=]*[0-9]+(?:\.[0-9]+)?',
                      ' ', raw, flags=re.IGNORECASE)
        # "resolution" then a decimal float, optionally a "- float" range.
        m = re.search(
            r'resolution\b[^0-9\n]*?([0-9]+\.[0-9]+)'
            r'(?:\s*[-\u2013]\s*([0-9]+\.[0-9]+))?',
            line, re.IGNORECASE)
        if m:
            val = float(m.group(2)) if m.group(2) else float(m.group(1))
            if 0.5 < val < 20.0:  # plausible macromolecular resolution
                best = val  # last match wins (final summary near bottom)
    return best


# _safe_float is shared; see libtbx/langchain/utils/run_utils.py
from libtbx.langchain.utils.run_utils import _safe_float


def _extract_autobuild_rfree(text):
    """
    Extract R-free from autobuild table format.

    Autobuild outputs a table like:
        SOLUTION  CYCLE     R        RFREE     BUILT   PLACED
        1         1      0.21        0.25      0       0

    We want to extract the RFREE value (0.25 in this example).
    """
    if not text:
        return None

    # Look for the autobuild summary table header
    # Then find the data row and extract the 4th column (RFREE)
    lines = text.split('\n')
    header_idx = None
    rfree_col = None

    for i, line in enumerate(lines):
        # Find header line with RFREE column
        if 'RFREE' in line.upper() and 'SOLUTION' in line.upper():
            header_idx = i
            # Find which column RFREE is in
            parts = line.upper().split()
            for j, part in enumerate(parts):
                if part == 'RFREE':
                    rfree_col = j
                    break
            break

    if header_idx is not None and rfree_col is not None:
        # Look at the next few lines for data rows
        for line in lines[header_idx + 1:header_idx + 5]:
            parts = line.split()
            if len(parts) > rfree_col:
                try:
                    # First column should be a number (SOLUTION)
                    int(parts[0])
                    # Extract RFREE value
                    rfree = float(parts[rfree_col])
                    if 0 < rfree < 1:  # Sanity check
                        return rfree
                except (ValueError, IndexError):
                    continue

    return None


def _detect_program_from_command(cmd):
    """Detect program name from command string.

    Delegates to log_parsers.detect_program() which uses YAML-configured
    markers. Command strings contain program names (e.g., "phenix.refine")
    so the same markers work for both log and command detection.
    """
    if not cmd:
        return "unknown"
    try:
        from phenix.phenix_ai.log_parsers import detect_program
        result = detect_program(cmd)
    except ImportError:
        result = None
    return result or "unknown"


def _parse_metrics_from_string(text):
    """Parse metrics from a string history entry (legacy format)."""
    r_free = _extract_float(text, r"R-free[:\s=]+([0-9.]+)")
    if not r_free:
        r_free = _extract_autobuild_rfree(text)
    return {
        "program": _detect_program_from_command(text),
        "r_free": r_free,
        "r_work": _extract_float(text, r"R-work[:\s=]+([0-9.]+)"),
        "tfz": _extract_float(text, r"TFZ[=:\s]+([0-9.]+)"),
        "llg": _extract_float(text, r"LLG[=:\s]+([0-9.]+)"),
        "resolution": _extract_float(text, r"resolution[:\s=]+([0-9.]+)"),
        "map_cc": _extract_float(text, r"(?:map.model.CC|CC_mask|CC)[:\s=]+([0-9.]+)"),
    }


# =============================================================================
# TREND ANALYSIS
# =============================================================================

def _validated_since_last_model_change(metrics_history,
                                       validation_programs):
    """
    Check if the latest model has been validated.

    Args:
        metrics_history: List of metrics dicts from
            derive_metrics_from_history()
        validation_programs: Names of the programs that validate

    Returns:
        bool: True if a run of one of validation_programs is in
        metrics_history with no later run that changes the model.  A
        validation of an earlier model does not count, and neither
        does one that failed (run_failed).  A run changes
        the model if its entry says so (changes_model, set by
        derive_metrics_from_history, and again by graph_nodes.perceive
        for the last entry when it puts the figures of the current log
        in it, which it does when the client names that log's program:
        not a prediction alone, and not a failed run unless it reports
        R-free or map CC, which may then not be those of the validated
        model); an entry without it (the one perceive adds for a log
        that the client does not name the program of) is judged
        by the program name (workflow_state._changes_model: a
        refinement, a model-building program or phenix.pdbtools).
    """
    try:
        from libtbx.langchain.agent.workflow_state import _changes_model
    except ImportError:
        from agent.workflow_state import _changes_model
    validated = False
    for metrics in metrics_history:
        program = metrics.get("program")
        if program in validation_programs:
            if not metrics.get("run_failed"):
                validated = True
        elif validated:
            changes = metrics.get("changes_model")
            if changes is None:
                changes = _changes_model(str(program or "").lower())
            if changes:
                validated = False
    return validated


def analyze_metrics_trend(metrics_history, resolution=None, experiment_type="xray",
                         use_yaml_evaluator=False):
    """
    Analyze metrics history to detect plateaus and recommend stopping.

    Args:
        metrics_history: List of metrics dicts from derive_metrics_from_history()
        resolution: Data resolution in Angstroms (for dynamic stop threshold)
        experiment_type: "xray" or "cryoem"
        use_yaml_evaluator: If True, use YAML-driven MetricEvaluator

    Returns:
        dict: {
            should_stop: bool,
            reason: str or None,
            trend_summary: str,
            r_free_trend: list of last N R-free values,
            map_cc_trend: list of last N CC values (for cryo-EM),
            improvement_rate: float (% improvement last cycle),
            consecutive_refines: int,
            recommendation: "continue" | "stop" | "consider_stopping",
        }
    """
    # Use YAML-driven evaluator
    if use_yaml_evaluator and analyze_refinement_trend is not None:
        try:
            return analyze_refinement_trend(metrics_history, experiment_type, resolution)
        except Exception as e:
            import sys
            print("Warning: YAML evaluator failed, using hardcoded: %s" % e, file=sys.stderr)

    result = {
        "should_stop": False,
        "reason": None,
        "trend_summary": "No refinement history",
        "r_free_trend": [],
        "map_cc_trend": [],
        "improvement_rate": 0.0,
        "consecutive_refines": 0,
        "consecutive_rsr": 0,  # real_space_refine count
        "recommendation": "continue",
    }

    if not metrics_history:
        return result

    # Detect experiment type from metrics if not provided
    if experiment_type == "xray":
        # Check if we have map_cc but no r_free - might be cryo-EM
        has_r_free = any(m.get("r_free") for m in metrics_history)
        has_map_cc = any(m.get("map_cc") for m in metrics_history)
        if has_map_cc and not has_r_free:
            experiment_type = "cryoem"

    if experiment_type == "cryoem":
        return _analyze_cryoem_trend(metrics_history, result)
    else:
        return _analyze_xray_trend(metrics_history, resolution, result)


def _analyze_xray_trend(metrics_history, resolution, result):
    """Analyze X-ray refinement trend (R-free based)."""

    # Count consecutive refines at end of history
    # Also count 'unknown' as potentially refine if it has r_free
    consecutive = 0
    for m in reversed(metrics_history):
        prog = (m.get("program") or "").lower()
        has_r_free = m.get("r_free") is not None
        if "refine" in prog and "real_space" not in prog:
            consecutive += 1
        elif prog == "unknown" and has_r_free:
            # Unknown with R-free is likely a refine cycle
            consecutive += 1
        else:
            break
    result["consecutive_refines"] = consecutive

    # Extract R-free values from refine cycles (or unknown with r_free in refine context)
    # First, identify if we're in a refine-dominated workflow
    refine_count = sum(1 for m in metrics_history if "refine" in (m.get("program") or "").lower())
    in_refine_context = refine_count > 0

    r_free_values = []
    for m in metrics_history:
        prog = (m.get("program") or "").lower()
        r_free = _safe_float(m.get("r_free"))
        if r_free is None:
            continue

        # Include if explicitly refine
        if "refine" in prog and "real_space" not in prog:
            r_free_values.append(r_free)
        # Or if unknown but in a refine context (has r_free and we've seen refines before)
        elif prog == "unknown" and in_refine_context:
            r_free_values.append(r_free)

    result["r_free_trend"] = r_free_values[-5:]

    if len(r_free_values) < 1:
        result["trend_summary"] = "No refinement cycles with R-free yet"
        return result

    latest_r_free = r_free_values[-1]

    # Calculate dynamic stop threshold based on resolution
    # Rule: R-free ~ resolution/10, but bounded [0.20, 0.30]
    if resolution and resolution > 0:
        dynamic_target = min(0.30, max(0.20, resolution / 10.0))
    else:
        dynamic_target = 0.25  # Default

    # === SUCCESS CHECK (do this first, even with only 1 value) ===
    # 1. SUCCESS: R-free well below target (at least 0.02 below)
    # For borderline cases (within 0.02 of target), let LLM/workflow decide
    # This allows autobuild to be tried when R-free is close but not great
    success_threshold = dynamic_target - 0.02  # e.g., 0.28 for 3Å data

    if latest_r_free < success_threshold:
        # Check if validation has been done - don't auto-stop without validation
        validation_done = _validated_since_last_model_change(
            metrics_history,
            ("phenix.molprobity", "phenix.model_vs_data"))

        if validation_done:
            result["should_stop"] = True
            result["reason"] = "SUCCESS: R-free (%.3f) well below target (%.2f)" % (latest_r_free, dynamic_target)
            result["recommendation"] = "stop"
            result["trend_summary"] = "R-free: %.3f - BELOW TARGET" % latest_r_free
            return result
        else:
            # Success reached but validation not done - recommend validation, not stop
            result["should_stop"] = False
            result["reason"] = "R-free (%.3f) below target - recommend validation before stopping" % latest_r_free
            result["recommendation"] = "validate"
            result["trend_summary"] = "R-free: %.3f - TARGET REACHED, VALIDATE BEFORE STOPPING" % latest_r_free
            result["suggest_validation"] = True
            return result

    # Borderline case - close to target but could be better
    is_borderline = latest_r_free < dynamic_target and latest_r_free >= success_threshold

    # Build trend summary string
    if len(r_free_values) >= 2:
        trend_parts = ["%0.3f" % r for r in r_free_values[-5:]]
        previous = r_free_values[-2]
        improvement = (previous - latest_r_free) / previous * 100 if previous > 0 else 0
        result["improvement_rate"] = improvement

        # Add trend direction
        if improvement > 1.0:
            direction = "improving"
        elif improvement > 0:
            direction = "slightly improving"
        elif improvement > -1.0:
            direction = "stable"
        else:
            direction = "WORSENING"

        result["trend_summary"] = "R-free: %s (%s, %+.1f%% last cycle)" % (
            " → ".join(trend_parts), direction, improvement
        )

        # Add autobuild suggestion for borderline cases
        if is_borderline:
            result["trend_summary"] += " - near target, could try autobuild"
    else:
        result["trend_summary"] = "R-free: %0.3f (first refinement)" % latest_r_free
        if is_borderline:
            result["trend_summary"] += " - near target, could try autobuild"
        return result

    # === STOP CONDITIONS ===

    # 1. SUCCESS already checked above

    # 2. PLATEAU: Less than 0.3% improvement for 3+ cycles (more patience before giving up)
    if len(r_free_values) >= 4:
        recent_improvements = []
        # Calculate improvements between consecutive cycles (last 3)
        for i in range(len(r_free_values) - 1, 0, -1):
            if i <= len(r_free_values) - 4:  # Only look at last 3 improvements
                break
            if r_free_values[i-1] > 0:
                imp = (r_free_values[i-1] - r_free_values[i]) / r_free_values[i-1] * 100
                recent_improvements.append(imp)

        # All recent improvements below threshold
        if len(recent_improvements) >= 3 and all(imp < 0.3 for imp in recent_improvements):
            result["should_stop"] = True
            result["reason"] = "PLATEAU: R-free improvement stalled (<0.3%% for %d cycles)" % len(recent_improvements)
            result["recommendation"] = "stop"
            return result

    # 3. EXCESSIVE REFINEMENT: 5+ consecutive refines
    # SHADOWED (2026-08): unreachable in the running agent.
    #
    # check_consecutive_program_cap (perceive_checks) stops ANY program
    # repeated 3 times in a SUCCESS tail.  graph_nodes calls it
    # unconditionally with the default cap and returns from perceive on
    # trigger, so a 4th consecutive refine cannot occur and a 5th is
    # unreachable.
    #
    # Kept rather than deleted because the scopes differ: this counts
    # refinement specifically, the cap counts any program.  If the cap is
    # ever raised or made program-specific, this becomes live again.
    #
    # The threshold of 5 is NOT the intended behaviour today: on the
    # p9-sad run, three refine cycles was judged correct and five too
    # many.  Anyone reviving this rule should re-set the threshold rather
    # than assume 5.
    if consecutive >= 5:
        result["should_stop"] = True
        result["reason"] = "EXCESSIVE: %d consecutive refinement cycles" % consecutive
        result["recommendation"] = "stop"
        return result

    # 4. WORSENING: R-free got significantly worse
    if result["improvement_rate"] < -2.0:
        result["recommendation"] = "consider_stopping"
        result["trend_summary"] += " ⚠️"

    # 5. DIMINISHING RETURNS: Warn but don't stop
    elif 0 < result["improvement_rate"] < 1.0 and consecutive >= 3:
        result["recommendation"] = "consider_stopping"

    return result


def _analyze_cryoem_trend(metrics_history, result):
    """Analyze cryo-EM refinement trend (map-model CC based)."""

    # Count consecutive real_space_refine at end of history
    consecutive = 0
    for m in reversed(metrics_history):
        prog = (m.get("program") or "").lower()
        if "real_space" in prog:
            consecutive += 1
        else:
            break
    result["consecutive_rsr"] = consecutive

    # Extract CC values from real_space_refine cycles
    rsr_metrics = [
        m for m in metrics_history
        if "real_space" in (m.get("program") or "").lower()
    ]
    cc_values = [_safe_float(m["map_cc"]) for m in rsr_metrics
                 if m.get("map_cc") is not None]
    cc_values = [v for v in cc_values if v is not None]
    result["map_cc_trend"] = cc_values[-5:]

    if len(cc_values) < 1:
        result["trend_summary"] = "No real-space refinement cycles with CC yet"
        return result

    latest_cc = cc_values[-1]

    # Build trend summary string
    if len(cc_values) >= 2:
        trend_parts = ["%0.3f" % cc for cc in cc_values[-5:]]
        previous = cc_values[-2]
        improvement = (latest_cc - previous) / previous * 100 if previous > 0 else 0
        result["improvement_rate"] = improvement

        result["trend_summary"] = "Map-model CC: %s (%+.1f%% last cycle)" % (
            " → ".join(trend_parts), improvement
        )
    else:
        result["trend_summary"] = "Map-model CC: %0.3f (first refinement)" % latest_cc
        return result

    # === STOP CONDITIONS ===

    # 1. SUCCESS: CC above target (was 0.75, now 0.70)
    #
    # v116.12: Mirror the X-ray validation_done check so we don't auto-stop
    # before running validation (phenix.molprobity / phenix.validation_cryoem).
    # Pre-v116.12, this auto-stopped immediately when CC > 0.70, skipping
    # the validation stage even when the plan had one pending.  See the
    # X-ray path above (line ~365) for the symmetric pattern.
    if latest_cc > 0.70:
        # Check if validation has been done - don't auto-stop without validation
        validation_done = _validated_since_last_model_change(
            metrics_history,
            ("phenix.molprobity", "phenix.validation_cryoem"))

        if validation_done:
            result["should_stop"] = True
            result["reason"] = "SUCCESS: Map-model CC (%.3f) above 0.70 target" % latest_cc
            result["recommendation"] = "stop"
            result["trend_summary"] = "Map-model CC: %.3f - ABOVE TARGET" % latest_cc
            return result
        else:
            # Success reached but validation not done - recommend validation, not stop
            result["should_stop"] = False
            result["reason"] = "Map-model CC (%.3f) above target - recommend validation before stopping" % latest_cc
            result["recommendation"] = "validate"
            result["trend_summary"] = "Map-model CC: %.3f - TARGET REACHED, VALIDATE BEFORE STOPPING" % latest_cc
            result["suggest_validation"] = True
            return result

    # 2. PLATEAU: Less than 0.3% improvement for 3+ cycles (more patience)
    if len(cc_values) >= 4:
        recent_improvements = []
        for i in range(len(cc_values) - 1, max(0, len(cc_values) - 4), -1):
            if cc_values[i-1] > 0:
                imp = (cc_values[i] - cc_values[i-1]) / cc_values[i-1] * 100
                recent_improvements.append(imp)

        if len(recent_improvements) >= 3 and all(imp < 0.3 for imp in recent_improvements):
            result["should_stop"] = True
            result["reason"] = "PLATEAU: CC improvement stalled (<0.3%% for %d cycles)" % len(recent_improvements)
            result["recommendation"] = "stop"
            return result

    # 3. EXCESSIVE: 5+ consecutive real_space_refine
    # SHADOWED (2026-08): unreachable in the running agent.
    #
    # check_consecutive_program_cap (perceive_checks) stops ANY program
    # repeated 3 times in a SUCCESS tail.  graph_nodes calls it
    # unconditionally with the default cap and returns from perceive on
    # trigger, so a 4th consecutive real_space_refine cannot occur and a 5th is
    # unreachable.
    #
    # Kept rather than deleted because the scopes differ: this counts
    # refinement specifically, the cap counts any program.  If the cap is
    # ever raised or made program-specific, this becomes live again.
    #
    # The threshold of 5 is NOT the intended behaviour today: on the
    # p9-sad run, three refine cycles was judged correct and five too
    # many.  Anyone reviving this rule should re-set the threshold rather
    # than assume 5.
    if consecutive >= 5:
        result["should_stop"] = True
        result["reason"] = "EXCESSIVE: %d consecutive refinement cycles" % consecutive
        result["recommendation"] = "stop"
        return result

    # 4. WORSENING
    if result["improvement_rate"] < -2.0:
        result["recommendation"] = "consider_stopping"
        result["trend_summary"] += " ⚠️"

    return result


# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

def get_latest_resolution(metrics_history):
    """
    Get the most recent resolution value from metrics history.

    Args:
        metrics_history: List of metrics dicts

    Returns:
        float or None: Resolution in Angstroms
    """
    for m in reversed(metrics_history):
        res = _safe_float(m.get("resolution"))
        if res is not None:
            return res
    return None


def get_best_r_free(metrics_history):
    """
    Get the best (lowest) R-free achieved.

    Args:
        metrics_history: List of metrics dicts

    Returns:
        float or None: Best R-free value
    """
    r_free_values = [_safe_float(m["r_free"]) for m in metrics_history
                     if m.get("r_free") is not None]
    r_free_values = [v for v in r_free_values if v is not None]
    if r_free_values:
        return min(r_free_values)
    return None


def get_latest_r_free(metrics_history):
    """
    Get the most recent R-free value.

    Args:
        metrics_history: List of metrics dicts

    Returns:
        float or None: Latest R-free value
    """
    for m in reversed(metrics_history):
        val = _safe_float(m.get("r_free"))
        if val is not None:
            return val
    return None


def get_latest_map_cc(metrics_history):
    """
    Get the most recent map-model CC value.

    Args:
        metrics_history: List of metrics dicts

    Returns:
        float or None: Latest CC value
    """
    for m in reversed(metrics_history):
        val = _safe_float(m.get("map_cc"))
        if val is not None:
            return val
    return None


def format_trend_for_prompt(trend_analysis):
    """
    Format trend analysis for inclusion in LLM prompt.

    Args:
        trend_analysis: Output from analyze_metrics_trend()

    Returns:
        str: Formatted text for prompt
    """
    lines = []

    lines.append("### REFINEMENT PROGRESS")
    lines.append(trend_analysis["trend_summary"])

    if trend_analysis["consecutive_refines"] > 0:
        lines.append("Consecutive X-ray refinement cycles: %d" % trend_analysis["consecutive_refines"])
    if trend_analysis["consecutive_rsr"] > 0:
        lines.append("Consecutive real-space refinement cycles: %d" % trend_analysis["consecutive_rsr"])

    if trend_analysis["recommendation"] == "consider_stopping":
        lines.append("")
        lines.append("⚠️ DIMINISHING RETURNS - Consider stopping or trying different strategy")

    if trend_analysis["should_stop"]:
        lines.append("")
        lines.append("🛑 STOP RECOMMENDED: %s" % trend_analysis["reason"])
        lines.append("Set \"stop\": true in your response.")

    return "\n".join(lines)
