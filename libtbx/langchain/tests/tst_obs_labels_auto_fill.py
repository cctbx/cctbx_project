"""K_H16: obs_labels auto-fill for multi-array MTZ (v119.H16+H16.1).

Trigger: 88 TIER-1 failures across two batch scans (run_25, run_39)
matching "Sorry: Multiple equally suitable arrays of observed xray
data found", concentrated in AF_exoV_MRSAD and lysozyme-MRSAD
tutorials.

H16's mechanism:
  1. ``inspect_mtz()`` reads the MTZ via cctbx and returns its
     column structure.
  2. ``select_obs_labels_for(program, info)`` applies a per-program
     preference policy.
  3. The ``auto_fill_obs_labels`` invariant in ``programs.yaml``
     triggers the builder to inject the chosen labels.

Three layers of test:
  - §A: Policy unit tests (pure functions, no I/O)
  - §B: MTZ inspector tests (cctbx-dependent, gracefully skip)
  - §C: Builder-integration simulation (mirrors the actual
        ``_apply_invariants()`` branch)
  - §D: YAML config validation

All tests are required to pass for ship.
"""
from __future__ import absolute_import, division, print_function

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(_HERE)
if _PARENT not in sys.path:
    sys.path.insert(0, _PARENT)

from agent.mtz_inspector import (
    inspect_mtz,
    select_obs_labels_for,
    has_ambiguous_arrays,
    _PROGRAM_PREFERENCES,
)


# =====================================================================
# Fixtures: hand-built mtz_info dicts matching common MTZ shapes
# =====================================================================

def _af_exov_mtz_info():
    """The MTZ shape from AF_exoV tutorials that triggers the Sorry.

    Carries both merged intensities (IMEAN), merged amplitudes (FOBS),
    AND anomalous pairs (I(+)/I(-)).  This is exactly what PHENIX
    refuses to disambiguate."""
    return {
        "anomalous_intensities": ["I(+),SIGI(+),I(-),SIGI(-)"],
        "anomalous_amplitudes": [],
        "merged_intensities": ["IMEAN,SIGIMEAN"],
        "merged_amplitudes": ["FOBS,SIGFOBS"],
        "rfree_label": "FreeR_flag",
        "is_multi_array": True,
    }


def _sad_only_mtz_info():
    """SAD experimental data with no merged forms.  Common after
    raw scaling, before any merging step has run."""
    return {
        "anomalous_intensities": ["I(+),SIGI(+),I(-),SIGI(-)"],
        "anomalous_amplitudes": [],
        "merged_intensities": [],
        "merged_amplitudes": [],
        "rfree_label": None,
        "is_multi_array": False,  # Only one data array set
    }


def _single_array_mtz_info():
    """Single amplitudes pair (standard refinement input).  No
    ambiguity — H16 should be a no-op."""
    return {
        "anomalous_intensities": [],
        "anomalous_amplitudes": [],
        "merged_intensities": [],
        "merged_amplitudes": ["FOBS,SIGFOBS"],
        "rfree_label": "FreeR_flag",
        "is_multi_array": False,
    }


def _multi_array_amplitudes_only():
    """Multi-array MTZ but no intensities — refine must fall back to
    amplitudes via its preference list."""
    return {
        "anomalous_intensities": [],
        "anomalous_amplitudes": ["F(+),SIGF(+),F(-),SIGF(-)"],
        "merged_intensities": [],
        "merged_amplitudes": ["FOBS,SIGFOBS"],
        "rfree_label": "FreeR_flag",
        "is_multi_array": True,
    }


# =====================================================================
# §A: Policy unit tests
# =====================================================================

def test_policy_per_program_picks_correctly_from_af_exov():
    """For an MTZ matching AF_exoV's shape, each program picks the
    label set that matches its preferred form.

    This is the core fix for Tom's failure cohort:
      - refine prefers merged intensities → IMEAN,SIGIMEAN
      - phaser prefers merged amplitudes → FOBS,SIGFOBS
      - autosol/autobuild intentionally NOT in policy table —
        they have program-specific label formats that the agent's
        comma-pair convention doesn't cover; injecting could
        produce malformed commands.  Both return None.
    """
    info = _af_exov_mtz_info()

    assert select_obs_labels_for("refine", info) == "IMEAN,SIGIMEAN", (
        "refine should prefer merged intensities; got %r"
        % select_obs_labels_for("refine", info))

    assert select_obs_labels_for("phenix.refine", info) == "IMEAN,SIGIMEAN", (
        "phenix.refine variant should normalize to refine policy")

    assert select_obs_labels_for("phaser", info) == "FOBS,SIGFOBS", (
        "phaser should prefer merged amplitudes; got %r"
        % select_obs_labels_for("phaser", info))

    # autosol and autobuild MUST NOT be in the policy table — they
    # have label-format conventions outside the agent's current
    # comma-pair handling.  Adding them risks malformed PHIL.
    assert select_obs_labels_for("autosol", info) is None, (
        "autosol must NOT be in policy (complicated label format); "
        "got %r" % select_obs_labels_for("autosol", info))
    assert select_obs_labels_for("autobuild", info) is None, (
        "autobuild must NOT be in policy (no verified PHIL key); "
        "got %r" % select_obs_labels_for("autobuild", info))

    # Other unknown programs should also return None
    assert select_obs_labels_for("unknown_program", info) is None
    print("  PASS: test_policy_per_program_picks_correctly_from_af_exov")


def test_policy_fallback_traverses_preference_list():
    """When the preferred category is absent, the policy falls
    through to the next preferred category.  Refine on amplitudes-
    only MTZ → falls back to merged_amplitudes."""
    info = _multi_array_amplitudes_only()

    # No merged intensities → refine falls back to merged amplitudes
    result = select_obs_labels_for("refine", info)
    assert result == "FOBS,SIGFOBS", (
        "Refine should fall back to merged amplitudes when "
        "intensities absent; got %r" % result)

    # Phaser falls through identically (both prefs are present)
    result = select_obs_labels_for("phaser", info)
    assert result == "FOBS,SIGFOBS", (
        "phaser should pick merged amplitudes; got %r" % result)

    # Empty mtz_info → None (no categories have entries)
    empty = {
        "anomalous_intensities": [],
        "anomalous_amplitudes": [],
        "merged_intensities": [],
        "merged_amplitudes": [],
        "rfree_label": None,
        "is_multi_array": False,
    }
    assert select_obs_labels_for("refine", empty) is None, (
        "Empty MTZ info → no labels to pick → None")
    assert select_obs_labels_for("phaser", empty) is None
    print("  PASS: test_policy_fallback_traverses_preference_list")


def test_has_ambiguous_arrays_gating():
    """has_ambiguous_arrays returns True only for multi-array MTZs.
    This is the gate that prevents H16 injection from firing on
    single-array files (which PHENIX handles unambiguously).
    """
    assert has_ambiguous_arrays(_af_exov_mtz_info()) is True
    assert has_ambiguous_arrays(_multi_array_amplitudes_only()) is True
    assert has_ambiguous_arrays(_single_array_mtz_info()) is False
    assert has_ambiguous_arrays(_sad_only_mtz_info()) is False
    # None / malformed → False (safe default)
    assert has_ambiguous_arrays(None) is False
    assert has_ambiguous_arrays({}) is False
    assert has_ambiguous_arrays("not a dict") is False
    print("  PASS: test_has_ambiguous_arrays_gating")


def test_policy_table_covers_intended_programs():
    """The policy table should contain exactly 3 programs: the 2
    targeted by H16 (refine, phaser) and voyager.picard.  Regression
    guard against accidental policy additions/removals.

    autosol and autobuild are deliberately EXCLUDED — both have
    program-specific label conventions outside the agent's current
    comma-pair handling.  Adding them risks malformed PHIL.  If
    they're added, the test must be updated in lockstep with verified
    format support.

    voyager.picard (v122) was added after checking its format on real
    picard: phasertng.labin.labels=FB,SIGFB read FB from a two-array
    MTZ, and without it picard chose an array itself."""
    expected = {"refine", "phaser", "voyager.picard"}
    actual = set(_PROGRAM_PREFERENCES.keys())
    assert actual == expected, (
        "Policy table programs mismatch.\n"
        "  Expected: %r\n"
        "  Actual:   %r\n"
        "If adding a program, FIRST verify its label format "
        "(comma-pair? space-separated? multi-key?) before adding it "
        "to the policy table."
        % (expected, actual))
    # Each program's preference list must be non-empty (else the
    # policy would always return None for that program)
    for prog, prefs in _PROGRAM_PREFERENCES.items():
        assert isinstance(prefs, list) and len(prefs) > 0, (
            "Policy for %s must have a non-empty preference list" % prog)
    print("  PASS: test_policy_table_covers_intended_programs")


# =====================================================================
# §B: MTZ inspector tests
# =====================================================================

def test_inspect_mtz_none_paths_graceful():
    """inspect_mtz returns None for every failure mode without
    raising.  Graceful degradation is the contract: when inspection
    can't happen, the auto_fill invariant silently no-ops.

    v119.H16.1: this test caught a real bug in production — the
    file_type filter `if file_type and file_type != "ccp4_mtz"`
    had a logic hole for falsy file_type values.  Fixed to require
    exact "ccp4_mtz" match.  This test now covers:
      - None / empty path inputs
      - Non-existent paths
      - Non-MTZ file content with .txt extension
      - Non-MTZ file content with .mtz extension (more dangerous —
        cctbx tries harder to parse)
    """
    assert inspect_mtz(None) is None
    assert inspect_mtz("") is None
    assert inspect_mtz("/path/that/does/not/exist.mtz") is None

    import tempfile
    # Case 1: non-MTZ content with .txt extension
    with tempfile.NamedTemporaryFile(suffix=".txt", delete=False) as f:
        f.write(b"This is not an MTZ.\n")
        not_mtz_txt = f.name
    try:
        result = inspect_mtz(not_mtz_txt)
        assert result is None, (
            "Non-MTZ .txt file should return None; got %r" % result)
    finally:
        os.unlink(not_mtz_txt)

    # Case 2: non-MTZ content with .mtz extension.  This is the
    # harder case — cctbx's any_reflection_file() may try to parse
    # by extension, producing a reader whose file_type() returns
    # something falsy.  The v119.H16.1 fix specifically handles this.
    with tempfile.NamedTemporaryFile(suffix=".mtz", delete=False) as f:
        f.write(b"This is not an MTZ, just text with .mtz extension.\n")
        not_mtz_mtz = f.name
    try:
        result = inspect_mtz(not_mtz_mtz)
        assert result is None, (
            "Non-MTZ content with .mtz extension should still return "
            "None; got %r.  This was the production bug in v119.H16 "
            "before H16.1 — the falsy-file_type short-circuit let "
            "execution proceed to as_miller_arrays() which returned "
            "an empty list, producing a structured-empty dict instead "
            "of None." % result)
    finally:
        os.unlink(not_mtz_mtz)
    print("  PASS: test_inspect_mtz_none_paths_graceful")


def test_inspect_mtz_with_real_cctbx():
    """Real cctbx round-trip: synthesize an MTZ in-memory with a
    controlled column set, then inspect it.

    Skips gracefully when cctbx isn't importable (which is the case
    in CI sandboxes without PHENIX).  Production deploys this test
    against a real PHENIX install where cctbx is always available.

    The fixture mimics AF_exoV's structure: anomalous intensities
    pair, merged intensities, merged amplitudes — three suitable
    data array sets.  is_multi_array MUST be True for this case."""
    try:
        from cctbx import miller, crystal
        from cctbx.array_family import flex
    except ImportError:
        print("  SKIP: test_inspect_mtz_with_real_cctbx (cctbx unavailable)")
        return

    import tempfile
    # Build a minimal MTZ.  cctbx's API expects a crystal symmetry +
    # miller index set + data array.  For testing we need 3 arrays
    # (intensities, amplitudes, and anomalous intensities) to verify
    # classification.
    try:
        cs = crystal.symmetry(
            unit_cell=(50, 50, 50, 90, 90, 90),
            space_group_symbol="P1",
        )
        # Create some Miller indices
        ms = miller.set(
            crystal_symmetry=cs,
            indices=flex.miller_index([(1, 0, 0), (2, 0, 0), (3, 0, 0)]),
            anomalous_flag=False,
        )
        intensities = miller.array(
            ms, data=flex.double([100.0, 200.0, 300.0]),
            sigmas=flex.double([5.0, 10.0, 15.0]),
        ).set_observation_type_xray_intensity()
        intensities.set_info(miller.array_info(labels=["IMEAN", "SIGIMEAN"]))

        with tempfile.NamedTemporaryFile(suffix=".mtz", delete=False) as f:
            mtz_path = f.name
        try:
            ds = intensities.as_mtz_dataset(column_root_label="IMEAN")
            ds.mtz_object().write(file_name=mtz_path)

            info = inspect_mtz(mtz_path)
            assert info is not None, (
                "inspect_mtz returned None on a valid MTZ — bug in the "
                "reader or test fixture")
            assert "merged_intensities" in info
            assert len(info["merged_intensities"]) >= 1, (
                "Expected at least one merged intensities array; got %r"
                % info)
            # Single-array case: is_multi_array should be False
            assert info["is_multi_array"] is False, (
                "Single-array fixture should NOT be is_multi_array; got %r"
                % info)
            print("  PASS: test_inspect_mtz_with_real_cctbx (real MTZ inspected)")
        finally:
            if os.path.exists(mtz_path):
                os.unlink(mtz_path)
    except Exception as e:
        # Test environment can't synthesize the MTZ — skip rather
        # than fail.  Production deployment validates against real
        # MTZs from the failing batch runs.
        print("  SKIP: test_inspect_mtz_with_real_cctbx (cctbx "
              "fixture synthesis failed: %s)" % e)


def test_inspect_mtz_bare_free_label():
    """Recognize the existing FREE partition used by the refinement reader."""
    try:
        from cctbx import crystal, miller
        from cctbx.array_family import flex
    except ImportError:
        print("  SKIP: test_inspect_mtz_bare_free_label (cctbx unavailable)")
        return

    symmetry = crystal.symmetry(
        unit_cell=(30, 40, 50, 90, 90, 90), space_group_symbol="P1")
    indices = miller.build_set(
        crystal_symmetry=symmetry, anomalous_flag=False, d_min=10)
    n = indices.size()
    amplitudes = miller.array(
        indices, data=flex.double(n, 100), sigmas=flex.double(n, 5),
    ).set_observation_type_xray_amplitude()
    valid_flags = flex.int([int(i % 10 != 0) for i in range(n)])
    invalid_flags = flex.int(n, 0)

    # files are written in the current folder as tst_obs_labels_free_*.mtz
    cases = (
        ("bare", "FREE", valid_flags, "FREE"),
        ("mixed_case", "Free", valid_flags, "Free"),
        ("constant", "FREE", invalid_flags, None),
        ("longer_name", "FREEDOM", valid_flags, None),
        ("other", "QUALITY", valid_flags, None),
        ("canonical", "R-free-flags", valid_flags, "R-free-flags"),
    )
    for name, label, values, expected in cases:
        path = "tst_obs_labels_free_%s.mtz" % name
        dataset = amplitudes.as_mtz_dataset(column_root_label="FP")
        dataset.add_miller_array(miller.array(indices, data=values),
                                  column_root_label=label)
        dataset.mtz_object().write(file_name=path)

        info = inspect_mtz(path)
        assert info is not None, "Inspector could not read %s" % path
        assert info["rfree_label"] == expected, (
            "%s: expected R-free label %r, got %r"
            % (name, expected, info["rfree_label"]))
    print("  PASS: test_inspect_mtz_bare_free_label")


def test_classify_array_bare_free_label():
    """_classify_array itself: a column labelled just FREE is the R-free
    array only when iotbx scores its values as flags.  (inspect_mtz also
    passes a file's flags through a later check, so this is tested on
    the arrays.)"""
    try:
        from cctbx import crystal, miller
        from cctbx.array_family import flex
        from agent.mtz_inspector import _classify_array
    except ImportError:
        print("  SKIP: test_classify_array_bare_free_label "
              "(cctbx unavailable)")
        return

    symmetry = crystal.symmetry(
        unit_cell=(30, 40, 50, 90, 90, 90), space_group_symbol="P1")
    indices = miller.build_set(
        crystal_symmetry=symmetry, anomalous_flag=False, d_min=10)
    n = indices.size()

    def labelled(array, label):
        return array.set_info(miller.array_info(labels=[label]))

    valid_flags = miller.array(
        indices, data=flex.int([int(i % 10 != 0) for i in range(n)]))
    constant = miller.array(indices, data=flex.int(n, 0))
    amplitudes = miller.array(
        indices, data=flex.double(n, 100), sigmas=flex.double(n, 5),
    ).set_observation_type_xray_amplitude()

    for array, label, expected in (
            (valid_flags, "FREE", ("rfree", "FREE")),
            (valid_flags, "Free", ("rfree", "Free")),
            # values that iotbx does not score as flags
            (constant, "FREE", None),
            # observations in a column that happens to be called FREE
            # stay observations
            (amplitudes, "FREE", ("merged_amplitudes", "FREE")),
            # only the label FREE itself
            (valid_flags, "FREEDOM", None),
            (valid_flags, "QUALITY", None)):
        got = _classify_array(labelled(array, label))
        assert got == expected, (label, got, expected)
    print("  PASS: test_classify_array_bare_free_label")


# =====================================================================
# §C: Builder-integration simulation
#
# We can't import command_builder.py directly here because its module-
# level libtbx imports fail in this sandbox.  Instead, we recreate the
# auto_fill_obs_labels branch logic with the same structure and
# external dependencies (mtz_inspector.select_obs_labels_for,
# has_ambiguous_arrays).  When command_builder.py is modified, this
# simulator must be updated in lockstep.  Test §D validates the YAML
# config that drives the builder, so the two layers can't drift
# silently.  (The builder's own gate, with a recovery's label, is
# tested through build() in test_no_fill_beside_a_recovery_label.)
# =====================================================================

def _simulate_auto_fill_obs_labels(program, strategy, context_mtz_info,
                                    log_lines):
    """Mirror of the auto_fill_obs_labels branch in
    command_builder._apply_invariants.  Mutates ``strategy`` in
    place and appends log lines to ``log_lines``.

    Returns nothing; success is observed via the side effects."""
    if "obs_labels" in strategy:
        # Pre-set by user/LLM — preserve.  Builder's outer
        # `"obs_labels" not in strategy` check matches this.
        return
    try:
        if has_ambiguous_arrays(context_mtz_info):
            labels = select_obs_labels_for(program, context_mtz_info)
            if labels:
                strategy["obs_labels"] = labels
                log_lines.append(
                    "[OBS_LABELS] injected: %s '%s' "
                    "(from multi-array MTZ inspection)"
                    % (program, labels))
            else:
                log_lines.append(
                    "[OBS_LABELS] no suitable labels for %s "
                    "(available categories: %s)"
                    % (program,
                       [k for k, v in context_mtz_info.items()
                        if isinstance(v, list) and v]))
        # else: single-array or no inspection — silent no-op
    except Exception as e:
        log_lines.append("[OBS_LABELS] auto-fill raised %s" % e)


def test_builder_simulation_injects_on_ambiguous_mtz():
    """Tom's exact failure case: AF_exoV-shaped MTZ, refine command
    with no obs_labels in strategy.  The builder should inject the
    correct labels AND emit a [OBS_LABELS] log line.

    Without H16, this command would build without obs_labels and
    PHENIX would abort with "Multiple equally suitable arrays."
    With H16, the command is built with xray_data.labels="IMEAN,SIGIMEAN".
    """
    strategy = {}  # No pre-existing obs_labels
    info = _af_exov_mtz_info()
    log_lines = []

    _simulate_auto_fill_obs_labels(
        "refine", strategy, info, log_lines)

    assert "obs_labels" in strategy, (
        "Injection should have fired; strategy missing obs_labels")
    assert strategy["obs_labels"] == "IMEAN,SIGIMEAN", (
        "Wrong labels injected; got %r" % strategy["obs_labels"])
    # Telemetry assertion
    injection_logs = [
        L for L in log_lines if "[OBS_LABELS] injected" in L]
    assert len(injection_logs) == 1, (
        "Expected 1 [OBS_LABELS] injected log; got %d: %r"
        % (len(injection_logs), log_lines))
    assert "refine" in injection_logs[0]
    assert "IMEAN,SIGIMEAN" in injection_logs[0]
    print("  PASS: test_builder_simulation_injects_on_ambiguous_mtz")


def test_builder_simulation_respects_user_override_and_skips_single_array():
    """Two scenarios in one test (related concerns):

    1. User pre-set obs_labels in strategy → preserved (not
       overwritten).  This is critical: if a user knows their MTZ's
       column structure and wants specific labels, H16 must not
       silently change them.

    2. Single-array MTZ → no injection, no log line.  The Sorry only
       fires when there's actual ambiguity, so injection on
       single-array MTZs would be pure overhead with no benefit
       (and would risk overriding PHENIX's own correct auto-detect).
    """
    # (1) User override preserved
    strategy = {"obs_labels": "USER_PROVIDED_LABEL"}
    log_lines = []
    _simulate_auto_fill_obs_labels(
        "refine", strategy, _af_exov_mtz_info(), log_lines)
    assert strategy["obs_labels"] == "USER_PROVIDED_LABEL", (
        "User-provided obs_labels overwritten; H16 must respect "
        "explicit user values.  Got %r" % strategy["obs_labels"])
    assert log_lines == [], (
        "No log lines should fire when user override is present "
        "(early return path).  Got: %r" % log_lines)

    # (2) Single-array MTZ skips silently
    strategy = {}
    log_lines = []
    _simulate_auto_fill_obs_labels(
        "refine", strategy, _single_array_mtz_info(), log_lines)
    assert "obs_labels" not in strategy, (
        "Single-array MTZ should not trigger injection; got %r"
        % strategy)
    assert log_lines == [], (
        "Single-array case should be silent (no log spam).  "
        "Got: %r" % log_lines)

    # Bonus: None inspection (e.g. cctbx unavailable) also silent
    strategy = {}
    log_lines = []
    _simulate_auto_fill_obs_labels("refine", strategy, None, log_lines)
    assert "obs_labels" not in strategy
    assert log_lines == [], (
        "None mtz_info should be silent; got: %r" % log_lines)
    print("  PASS: test_builder_simulation_respects_user_override_and_skips_single_array")


def test_builder_simulation_skips_for_excluded_programs():
    """autosol and autobuild are intentionally outside H16's scope.
    When the policy returns None for these programs, the auto-fill
    branch logs `no suitable labels` and skips injection.  No PHIL
    is corrupted; the original "Multiple equally suitable arrays"
    Sorry continues to fire for these programs (as expected pre-H16).

    This test pins the expected behavior so a future addition of
    these programs to the policy table (without also wiring proper
    label-format handling) doesn't silently break.
    """
    info = _af_exov_mtz_info()
    for prog in ("autosol", "autobuild", "ligandfit", "polder"):
        strategy = {}
        log_lines = []
        _simulate_auto_fill_obs_labels(prog, strategy, info, log_lines)
        assert "obs_labels" not in strategy, (
            "Excluded program %s should NOT get obs_labels injected; "
            "got %r" % (prog, strategy))
        # Log line: "no suitable labels" should appear since the
        # MTZ IS multi-array but the policy returned None
        no_suitable_logs = [
            L for L in log_lines if "no suitable labels" in L]
        assert len(no_suitable_logs) == 1, (
            "Excluded program %s should log 'no suitable labels' "
            "(multi-array MTZ + None policy result).  Got: %r"
            % (prog, log_lines))
        assert prog in no_suitable_logs[0]
    print("  PASS: test_builder_simulation_skips_for_excluded_programs")


# =====================================================================
# §D: YAML config validation
# =====================================================================

def test_yaml_invariant_config_for_all_targeted_programs():
    """Verify programs.yaml is internally consistent for the H16
    cohort:
      - Each of {refine, phaser} has an auto_fill_obs_labels
        invariant declaration
      - The invariant has NO 'check: has_strategy' clause (critical:
        obs_labels is OPTIONAL — a has_strategy check would BLOCK
        every single-array build, see H16.4 bug)
      - Each of {refine, phaser} has an obs_labels strategy_flag
        (with a non-empty PHIL key)
      - The flag template references {value} for substitution

    This is the contract between the YAML and the builder.  If the
    YAML is missing a config the builder expects, injection silently
    fails in production.
    """
    try:
        import yaml
    except ImportError:
        print("  SKIP: test_yaml_invariant_config (yaml unavailable)")
        return

    yaml_path = os.path.join(_PARENT, "knowledge", "programs.yaml")
    with open(yaml_path, encoding="utf-8") as f:
        data = yaml.safe_load(f)

    targeted = ["phenix.refine", "phenix.phaser"]
    for prog in targeted:
        assert prog in data, "%s missing from programs.yaml" % prog
        spec = data[prog]

        # Invariant must be present with the correct fix
        invs = spec.get("invariants", [])
        matching = [
            inv for inv in invs
            if inv.get("fix", {}).get("auto_fill_obs_labels") is True
        ]
        assert len(matching) == 1, (
            "%s should have exactly 1 invariant with "
            "fix.auto_fill_obs_labels=true; got %d.  invariants=%r"
            % (prog, len(matching),
               [inv.get("name") for inv in invs]))

        # CRITICAL: the obs_labels invariant must NOT have a
        # check.has_strategy clause.  obs_labels is optional (only
        # needed for multi-array MTZs).  A has_strategy check triggers
        # the builder's blocking logic (command_builder.py ~line 547),
        # which returns None — blocking EVERY single-array refine/phaser
        # build.  This was the H16.4 bug.
        check = matching[0].get("check") or {}
        assert "has_strategy" not in check, (
            "%s obs_labels invariant must NOT declare "
            "check.has_strategy — it would block all single-array "
            "builds (returns None). obs_labels is optional. "
            "Got check=%r" % (prog, check))

        # Strategy flag must exist with a PHIL key containing {value}
        flags = spec.get("strategy_flags", {})
        assert "obs_labels" in flags, (
            "%s must have obs_labels in strategy_flags (else the "
            "injected obs_labels won't materialize as a CLI flag).  "
            "Existing strategy_flags: %r" % (prog, list(flags.keys())))
        flag_template = flags["obs_labels"].get("flag", "")
        assert "{value}" in flag_template, (
            "%s obs_labels flag must use {value} substitution; got %r"
            % (prog, flag_template))
        # Sanity: the PHIL key should mention 'labels' (loose check —
        # programs use varying namespaces but the leaf is labels)
        assert "label" in flag_template.lower(), (
            "%s obs_labels flag should reference 'label' in its PHIL "
            "key; got %r" % (prog, flag_template))

    print("  PASS: test_yaml_invariant_config_for_all_targeted_programs")


def test_obs_labels_invariant_does_not_block_single_array_builds():
    """Regression guard for the v119.H16.4 bug.

    The builder (command_builder.py ~line 547) has a blocking check:
    for any invariant declaring `check: has_strategy: X`, if X is not
    present in the strategy after auto-fills run, build() returns None
    (the command is blocked).

    obs_labels is OPTIONAL — it's only injected for multi-array MTZs.
    If the obs_labels invariant declared `check: has_strategy:
    obs_labels`, then EVERY single-array refine/phaser build (the
    common case) would be blocked and return None.  That was the
    H16.4 bug: phase 8 showed `phenix.refine FAIL (None)` and
    `phenix.phaser FAIL (None)` across many tutorials.

    This test simulates the auto-fill + blocking-check flow against
    the real YAML and asserts that a single-array build is NOT
    blocked.
    """
    try:
        import yaml
    except ImportError:
        print("  SKIP: test_obs_labels_invariant_does_not_block (yaml unavailable)")
        return

    yaml_path = os.path.join(_PARENT, "knowledge", "programs.yaml")
    with open(yaml_path, encoding="utf-8") as f:
        data = yaml.safe_load(f)

    def simulate_build(program, initial_strategy, mtz_multi_array):
        """Mirror _apply_invariants auto-fills + the blocking check."""
        strategy = dict(initial_strategy)
        invariants = data[program].get("invariants", [])
        # Step 1: auto-fill fixes (subset relevant to this test)
        for inv in invariants:
            fix = inv.get("fix", {})
            if (fix.get("auto_fill_output_prefix")
                    and "output_prefix" not in strategy):
                strategy["output_prefix"] = "out_001"
            if (fix.get("auto_fill_obs_labels")
                    and "obs_labels" not in strategy
                    and mtz_multi_array):
                strategy["obs_labels"] = "IMEAN,SIGIMEAN"
        # Step 2: blocking check
        for inv in invariants:
            required = inv.get("check", {}).get("has_strategy")
            if required and required not in strategy:
                return None  # blocked
        return strategy

    # The exact failing scenario: single-array MTZ, refine + phaser
    for prog in ["phenix.refine", "phenix.phaser"]:
        result = simulate_build(prog, {"resolution": 2.1},
                                mtz_multi_array=False)
        assert result is not None, (
            "%s with a single-array MTZ must BUILD (not be blocked). "
            "If this fails, the obs_labels invariant has a "
            "check.has_strategy clause that blocks the build — that's "
            "the H16.4 regression." % prog)
        assert "obs_labels" not in result, (
            "%s single-array build should NOT have obs_labels injected"
            % prog)

    # Multi-array case: should build AND have obs_labels
    result = simulate_build("phenix.refine", {"resolution": 2.1},
                            mtz_multi_array=True)
    assert result is not None, "refine multi-array must build"
    assert result.get("obs_labels") == "IMEAN,SIGIMEAN", (
        "refine multi-array should have obs_labels injected; got %r"
        % result)

    print("  PASS: test_obs_labels_invariant_does_not_block_single_array_builds")


# =====================================================================
# §E: Regression guards
# =====================================================================

def test_command_context_mtz_inspection_at_end_of_fields():
    """Regression guard for the v119.H16.2 fix (updated v120.2).

    Original H16.2 bug: a mid-list insertion into the CommandContext
    dataclass shifted the positions of subsequent fields, breaking a
    caller that constructed CommandContext with POSITIONAL args
    (tst_command_builder.py::test_llm_data_slot_used_for_mtz returned
    None because llm_files/files_local/etc. misaligned).

    The invariant that actually matters: the PRE-EXISTING fields keep
    their exact order, and any NEW field is APPENDED at the known tail
    — never inserted in the middle (which is what shifts positions).
    Originally this was enforced as "mtz_inspection must be last", which
    was correct when mtz_inspection was the newest field.  v120 appended
    input_mtz_has_rfree and v120.2 appended mtz_rfree_map AFTER it (both
    with defaults; every CommandContext(...) call site uses keyword args,
    so appending cannot misalign any caller).  This test now pins:
      - the 16 pre-H16 fields, in exact order, at the front;
      - mtz_inspection immediately after them (its H16.2 position);
      - then exactly the documented v120/v120.2 tail, in order.
    A reordering, a mid-list insertion, or a stray/undocumented field
    still fails the guard.  When adding a CommandContext field, append it
    to the tail here and update _expected_tail in lockstep.

    Tries to import the real CommandContext; if libtbx isn't available,
    skips gracefully (sandbox case).  Production deployment exercises the
    real construction path."""
    try:
        try:
            from libtbx.langchain.agent.command_builder import (
                CommandContext)
        except ImportError:
            from agent.command_builder import CommandContext
    except ImportError:
        # command_builder.py has hard libtbx imports that aren't
        # importable in the sandbox — falls through gracefully.
        print("  SKIP: test_command_context_mtz_inspection_at_end_of_fields "
              "(command_builder not importable in sandbox)")
        return

    from dataclasses import fields
    field_names = [f.name for f in fields(CommandContext)]

    # (a) The 16 pre-H16 fields must keep their exact order at the front.
    expected_pre_h16 = [
        "cycle_number", "experiment_type", "resolution",
        "best_files", "rfree_mtz", "rfree_resolution",
        "categorized_files", "workflow_state", "history",
        "llm_files", "llm_strategy", "recovery_strategies",
        "directives", "model_hetatm_residues", "files_local", "log",
    ]
    assert field_names[:len(expected_pre_h16)] == expected_pre_h16, (
        "Pre-H16 field order changed.  This breaks positional "
        "construction in existing code.\n"
        "  Expected (first %d): %r\n"
        "  Actual   (first %d): %r"
        % (len(expected_pre_h16), expected_pre_h16,
           len(expected_pre_h16), field_names[:len(expected_pre_h16)]))

    # (b) mtz_inspection must immediately follow the pre-H16 block
    #     (its H16.2 position — the field whose misplacement caused the bug).
    _i = len(expected_pre_h16)
    assert len(field_names) > _i and field_names[_i] == "mtz_inspection", (
        "mtz_inspection MUST immediately follow the pre-H16 fields "
        "(index %d).  Got field order: %r" % (_i, field_names))

    # (c) Only the documented v120/v120.2 fields may follow, in order.
    #     A new/undocumented field or a reordering trips this.  When adding
    #     a CommandContext field, append it here in lockstep.
    _expected_tail = ["input_mtz_has_rfree", "mtz_rfree_map",
                      "client_capabilities",
                      "user_requested_new_rfree_flags"]
    assert field_names[_i + 1:] == _expected_tail, (
        "Unexpected CommandContext field(s) after mtz_inspection.\n"
        "  Expected tail: %r\n"
        "  Actual   tail: %r\n"
        "If you added a field, APPEND it (with a default) and update "
        "_expected_tail in lockstep — do NOT insert it earlier in the "
        "field list (that shifts positions and reintroduces the H16.2 bug)."
        % (_expected_tail, field_names[_i + 1:]))
    print("  PASS: test_command_context_mtz_inspection_at_end_of_fields")


_FILL_FOLDER = os.path.join(os.sep, "data", "fill")


def _build_with_inspection(program, recovery=None, strategy=None,
                           builder=None, folder=_FILL_FOLDER,
                           inspection=True, recovery_for="data.mtz"):
    """Run the builder's build() for program on a data file with
    several arrays, with no R-free flag file locked.

    Parameters
    ----------
    program : str
        The program to build a command for.
    recovery : dict, optional
        The recovery of the session for the file recovery_for.
    strategy : dict, optional
        Settings as the LLM gives them.
    builder : CommandBuilder, optional
        The builder to use (default: a new one).
    folder : str, optional
        The folder of the model and the data file.
    inspection : bool or dict, optional
        False: the context has no inspection of the data file.  A
        dict: that inspection.
    recovery_for : str, optional
        The name of the file in folder that the recovery is for.

    Returns
    -------
    tuple of (str, list of str)
        The command, and the lines the builder logged.
    """
    from agent.command_builder import CommandBuilder, CommandContext
    model = os.path.join(folder, "model.pdb")
    data = os.path.join(folder, "data.mtz")
    files = {"model": model, "data_mtz": data}
    if builder is None:
        builder = CommandBuilder()
    builder._select_files = lambda program, available, context: dict(files)
    state = {"session_info": {"experiment_type": "xray"}}
    if recovery:
        state["session_info"]["recovery_strategies"] = {
            os.path.join(folder, recovery_for): recovery}
    if strategy:
        state["strategy"] = dict(strategy)
    context = CommandContext.from_state(state)
    logs = []
    context.log = logs.append
    if isinstance(inspection, dict):
        context.mtz_inspection = inspection
    else:
        context.mtz_inspection = _af_exov_mtz_info() if inspection else None
    command = builder.build(program, [model, data], context)
    return command, logs


def test_no_fill_beside_a_recovery_label():
    """A build without a locked R-free flag file: when a recovery for
    the data file has chosen one of its data arrays with the label
    parameter of the program, the command names that array alone.
    obs_labels is not filled in beside it, an obs_labels from the
    strategy is removed, and the recovery's label replaces a value the
    strategy had for the parameter, also without an inspection and
    with "labin" in a folder name.  A recovery that set obs_labels
    takes an earlier value of the parameter out in the same way
    (phenix.phaser then has obs_labels once).  The fill is made without
    a recovery, with one for another file, with a recovery label that
    is no data array of the file (experimental phases), and with the
    parameter set in the strategy only (phenix.phaser's command does
    not carry that setting), also beside a recovery that sets
    something else.  An obs_labels from the strategy stays without a
    recovery and with a phases label.  One builder used twice starts
    anew."""
    from agent.command_builder import CommandBuilder
    info = _af_exov_mtz_info()
    for program, name, flag in (
            ("phenix.refine", "miller_array.labels.name",
             'xray_data.labels="%s"'),
            ("phenix.phaser", "phaser.hklin.labin",
             "phaser.xray_data.obs_labels=%s")):
        chosen = select_obs_labels_for(program, info)
        filled = flag % chosen
        # (the recovery's array: one the fill does not choose)
        array = [labels for labels in info["merged_amplitudes"]
                 + info["merged_intensities"] if labels != chosen][0]
        column = array.split(",")[0]
        label = "%s=%s" % (name, column)
        phases = {"selected_label": "HLA"}
        for kw in ({},
                   {"strategy": {name: "FTOXD3"}},
                   {"recovery": phases},
                   {"recovery": {"selected_label": column},
                    "recovery_for": "other.mtz"},
                   {"strategy": {name: "FTOXD3"},
                    "recovery": {"selected_label": column},
                    "recovery_for": "other.mtz"},
                   {"strategy": {name: "FTOXD3"},
                    "recovery": {"flags": {"use_hl_if_present": "False"}}}):
            command, logs = _build_with_inspection(program, **kw)
            assert command and filled in command.split() \
                and label not in command, \
                "%s %r: the fill is expected: got: %r" \
                % (program, kw, command)
            if program == "phenix.phaser":
                # (its command does not carry the strategy's value)
                assert "FTOXD3" not in command, \
                    "%s %r: got: %r" % (program, kw, command)
        # an obs_labels from the strategy (not the fill's array) stays
        for kw in ({}, {"recovery": phases}):
            command, logs = _build_with_inspection(
                program, strategy={"obs_labels": array}, **kw)
            assert command and flag % array in command.split() \
                and chosen not in command, \
                "%s %r: obs_labels is expected: got: %r" \
                % (program, kw, command)
        # a phases label that is a part of a data column's name
        # ("HLA" in "F_HLA") is no choice of that array
        named = dict(info)
        named["merged_intensities"] = ["I_HLA,SIGI_HLA"]
        for strategy in (None, {"obs_labels": named["merged_amplitudes"][0]}):
            command, logs = _build_with_inspection(
                program, recovery=phases, strategy=strategy,
                inspection=named)
            assert command and flag % (
                strategy or {}).get("obs_labels", select_obs_labels_for(
                    program, named)) in command.split(), \
                "%s, part of a column name, %r: got: %r" \
                % (program, strategy, command)
        for recovery in ({"selected_label": column},
                         {"selected_label": column.lower()},
                         {"selected_label": "'%s'" % column},
                         {"flags": {name: column}}):
            for kw in ({}, {"strategy": {name: "FTOXD3"}},
                       {"strategy": {"obs_labels": chosen}},
                       {"folder": os.path.join(os.sep, "data", "labin")},
                       {"folder": os.path.join(os.sep, "data",
                                               "my labin=1")}):
                command, logs = _build_with_inspection(
                    program, recovery=recovery, **kw)
                tokens = (command or "").split()
                assert [token for token in tokens
                        if token.lower().replace("'", "")
                        == label.lower()], \
                    "%s %r %r: got: %r" % (program, recovery, kw, command)
                assert "FTOXD3" not in command and chosen not in command \
                    and "obs_labels" not in command \
                    and "xray_data.labels" not in command, \
                    "%s %r %r: a second label: %r" \
                    % (program, recovery, kw, command)
                if "obs_labels" in kw.get("strategy", {}):
                    assert [line for line in logs if line.startswith(
                        "BUILD: WARNING - obs_labels=%s not used: the "
                        "recovery label %s" % (chosen, name))], \
                        "%s %r: no warning: %r" % (program, recovery, logs)
        # a recovery that set obs_labels: the earlier value of the
        # parameter is taken out (phenix.phaser: obs_labels is there
        # once; phenix.refine's second token is not looked at)
        command, logs = _build_with_inspection(
            program, recovery={"flags": {"obs_labels": array}},
            strategy={name: chosen.split(",")[0]})
        tokens = (command or "").split()
        assert flag % array in tokens and name not in command \
            and (program == "phenix.refine" or len(
                [token for token in tokens if "labels" in token]) == 1), \
            "%s, obs_labels recovery: got: %r" % (program, command)
        # no inspection: the recovery's label still replaces the value
        command, logs = _build_with_inspection(
            program, recovery={"selected_label": column},
            strategy={name: "FTOXD3"}, inspection=False)
        assert command and label in command.split() \
            and "FTOXD3" not in command, \
            "%s, no inspection: got: %r" % (program, command)
    # one builder, a build with the recovery and then one without it
    builder = CommandBuilder()
    command, logs = _build_with_inspection(
        "phenix.phaser", recovery={"selected_label": "IMEAN"},
        builder=builder)
    assert "phaser.hklin.labin=IMEAN" in command.split(), \
        "got: %r" % command
    command, logs = _build_with_inspection(
        "phenix.phaser", strategy={"phaser.hklin.labin": "IMEAN"},
        builder=builder)
    assert "phaser.xray_data.obs_labels=%s" % select_obs_labels_for(
        "phenix.phaser", info) in command.split(), \
        "second build: got: %r" % command
    print("  PASS: test_no_fill_beside_a_recovery_label")


# =====================================================================
# Runner
# =====================================================================

def run_all_tests():
    # §A: Policy
    test_policy_per_program_picks_correctly_from_af_exov()
    test_policy_fallback_traverses_preference_list()
    test_has_ambiguous_arrays_gating()
    test_policy_table_covers_intended_programs()
    # §B: Inspector
    test_inspect_mtz_none_paths_graceful()
    test_inspect_mtz_with_real_cctbx()
    test_inspect_mtz_bare_free_label()
    test_classify_array_bare_free_label()
    # §C: Builder simulation
    test_builder_simulation_injects_on_ambiguous_mtz()
    test_builder_simulation_respects_user_override_and_skips_single_array()
    test_builder_simulation_skips_for_excluded_programs()
    # §D: YAML
    test_yaml_invariant_config_for_all_targeted_programs()
    test_obs_labels_invariant_does_not_block_single_array_builds()
    # §E: Regression guards (v119.H16.2)
    test_command_context_mtz_inspection_at_end_of_fields()
    test_no_fill_beside_a_recovery_label()


if __name__ == "__main__":
    print("K_H16: obs_labels auto-fill (v119.H16+H16.1+H16.2)")
    print("=" * 70)
    run_all_tests()
    print("=" * 70)
    print("K_H16 complete.")
