"""Tests for v117.2 fix: when LLM emits stop_after_requested=True but
omits after_program, fill it in from raw advice via the regex resolver.

The interaction this fix addresses:

  v117 Step 1 introduced raw-advice dual-input extraction.  The LLM
  uses the AUTHORITY paragraph to honor raw intent over processed
  intent, but occasionally emits the stop flag without specifying
  after_program — observed on openai with raw='refine and stop' +
  processed advice containing 'Stop Condition: None'.

  Without after_program, workflow_engine._apply_directives' gated
  wipe code is unreachable (gated on `if after_program:`).  The
  user's stop intent is signaled but cannot be acted on.

  v117.2 closes this gap: when stop_after_requested=True and
  after_program is missing, call _resolve_after_program() on the
  raw advice to fill it in via _ACTION_TABLE.

Boundary cases:
  K1: flag True + after_program missing + raw has stop intent
      -> after_program filled in from raw
  K2: flag True + after_program ALREADY set -> no change (LLM choice
      wins, fix doesn't fire)
  K3: flag True + after_program missing + raw has NO stop intent and
      names more than one step -> nothing is filled and the flag is
      not kept (can't trust the flag)
  K4: flag False/absent + after_program missing -> no change
  K5: raw_advice None (single-input path) -> falls back to user_advice
  K6: as K1 for another program (xtriage)
  K7: the stand-in for the LLM does not outlive a test
  K8: advice that is one task ("Refine the model.") stops after that
      program, with or without the flag.  This is not the v117.2 fill:
      the intent classifier reads such advice as a task, and the task's
      program becomes after_program.

The LLM is replaced by a fixed reply.  The intent classifier is the
real one: K3 once passed only because a stand-in classifier answered
"tutorial" for every advice.
"""

from __future__ import absolute_import, division, print_function

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOTS = (
    os.path.abspath(os.path.join(_HERE, "..")),
    os.path.abspath(_HERE),
)
for _root in _ROOTS:
    if _root not in sys.path:
        sys.path.insert(0, _root)

# The tree of this file first (it is on sys.path above), so that the
# tests check this tree in a checkout that is not the installed one.
try:
    from agent import directive_extractor as de
except ImportError:
    from libtbx.langchain.agent import directive_extractor as de

# The stand-in for the LLM is in place only while one test of this file
# runs: _run_one removes it after each test, so the tests that run later
# in the same process get the real _call_llm back.
_saved = {}


def _with_mock_llm(response_str):
    """Put the stand-in in place: a _call_llm that returns response_str.

    What it replaces is kept for _remove_stand_ins.
    """
    def _fake(prompt, provider, model, log):
        return response_str
    if not _saved:
        _saved["_call_llm"] = de._call_llm
    de._call_llm = _fake


def _remove_stand_ins():
    """Put back what _with_mock_llm replaced."""
    if not _saved:
        return
    de._call_llm = _saved.pop("_call_llm")


def _stand_in_state():
    """What the stand-in replaces, as it is now."""
    return (de._call_llm,)


def _run_one(test):
    """Run one test and remove its stand-ins, also when it fails."""
    try:
        test()
    finally:
        _remove_stand_ins()


_PROCESSED_C1_REFINE = (
    "1. Input Files Found: model.pdb, data.mtz\n\n"
    "2. Experiment Type: X-ray crystallography\n\n"
    "3. Primary Goal: Refine the model and then validate using "
    "MolProbity to assess geometry.\n\n"
    "4. Key Parameters:\n"
    "   - Resolution limit: 2.0\n\n"
    "5. Program Parameters: None\n\n"
    "6. Special Instructions: None\n\n"
    "7. Stop Condition: None"
)


def test_K1_flag_true_no_after_program_filled_from_raw():
    """K1: LLM emits flag only; raw='refine and stop'.
    v117.2 fills in after_program=phenix.refine."""
    print("Test: K1_flag_true_no_after_program_filled_from_raw")
    _with_mock_llm(
        '{"stop_conditions": {"stop_after_requested": true}}')
    result = de.extract_directives(
        _PROCESSED_C1_REFINE, provider="openai",
        log_func=lambda x: None,
        raw_advice="refine and stop",
    )
    sc = result.get("stop_conditions", {})
    ap = sc.get("after_program")
    sar = sc.get("stop_after_requested")
    assert ap == "phenix.refine", (
        "Expected after_program=phenix.refine, got %r" % ap)
    assert sar is True, "Expected stop_after_requested=True, got %r" % sar
    print("  PASS")


def test_K2_llm_set_after_program_preserved():
    """K2: LLM emits both signals; fix is no-op (after_program is
    already set, the new code path's guard skips it)."""
    print("Test: K2_llm_set_after_program_preserved")
    _with_mock_llm(
        '{"stop_conditions": {"stop_after_requested": true, '
        '"after_program": "phenix.refine"}}')
    result = de.extract_directives(
        _PROCESSED_C1_REFINE, provider="openai",
        log_func=lambda x: None,
        raw_advice="refine and stop",
    )
    sc = result.get("stop_conditions", {})
    ap = sc.get("after_program")
    assert ap == "phenix.refine", (
        "Expected after_program=phenix.refine, got %r" % ap)
    print("  PASS")


def _stop_conditions(advice, reply):
    """The stop conditions extract_directives gives for this advice
    when the LLM answers with reply."""
    _with_mock_llm(reply)
    result = de.extract_directives(
        advice, provider="openai", log_func=lambda x: None,
        raw_advice=advice,
    )
    return result.get("stop_conditions", {})


_FLAG_ONLY = '{"stop_conditions": {"stop_after_requested": true}}'


def test_K3_flag_true_no_stop_intent_in_raw_no_fill():
    """K3: the LLM emits the flag, but the advice has no stop intent
    and names more than one step.  after_program stays missing and the
    flag is not kept (the LLM's flag is possibly hallucinated; we don't
    amplify).

    This states the result, not which step gives it.  The v117.2 fill
    is reached for these advices with the flag still set, and its own
    stop-intent guard keeps _resolve_after_program from being called.
    The test also passes with that guard removed: the resolver sets
    after_program only for advice with a stop, and a flag left without
    after_program and without a stop is dropped by the resolver or
    stripped afterwards.  No test fails without the guard."""
    print("Test: K3_flag_true_no_stop_intent_in_raw_no_fill")
    for advice in ("Refine the model and then validate it.",
                   "Solve the structure."):
        assert not de._is_stop_after_requested(advice), advice
        sc = _stop_conditions(advice, _FLAG_ONLY)
        assert sc.get("after_program") is None, (
            "Expected after_program=None for %r (nothing filled), "
            "got %r" % (advice, sc.get("after_program")))
        assert not sc.get("stop_after_requested"), (
            "the LLM's flag was kept for %r" % advice)
    print("  PASS")


def test_K8_one_task_stops_after_its_program():
    """K8: advice that is one task and has no stop word stops after
    that task's program, whether or not the LLM sets the flag."""
    print("Test: K8_one_task_stops_after_its_program")
    for advice, program in (
            ("Just refine the model.", "phenix.refine"),
            ("Refine the model.", "phenix.refine"),
            ("Run xtriage.", "phenix.xtriage")):
        assert not de._is_stop_after_requested(advice), advice
        for reply in (_FLAG_ONLY, "{}"):
            sc = _stop_conditions(advice, reply)
            assert sc.get("after_program") == program, (
                "Expected %s for %r with LLM reply %s, got %r" % (
                    program, advice, reply, sc.get("after_program")))
            assert sc.get("stop_after_requested") is True, (
                "no stop flag for %r with LLM reply %s: %r" % (
                    advice, reply, sc.get("stop_after_requested")))
    print("  PASS")


def test_K4_flag_absent_no_change():
    """K4: LLM does NOT set the flag.  Fix is no-op."""
    print("Test: K4_flag_absent_no_change")
    _with_mock_llm(
        '{"program_settings": {"default": {"resolution": 2.0}}}')
    result = de.extract_directives(
        _PROCESSED_C1_REFINE, provider="openai",
        log_func=lambda x: None,
        raw_advice="refine and stop",
    )
    sc = result.get("stop_conditions", {})
    # No stop_conditions block at all — fix didn't fire.
    assert sc.get("after_program") is None, (
        "Expected no after_program; got %r" % sc.get("after_program"))
    print("  PASS")


def test_K5_no_raw_advice_falls_back_to_user_advice():
    """K5: caller didn't pass raw_advice (single-input path).
    Fix falls back to user_advice.  If user_advice has stop intent,
    the resolver runs on it.

    Example: user_advice = 'refine and stop' (a caller using the
    single-input path with bare imperative)."""
    print("Test: K5_no_raw_advice_falls_back_to_user_advice")
    _with_mock_llm(
        '{"stop_conditions": {"stop_after_requested": true}}')
    result = de.extract_directives(
        "refine and stop", provider="openai",
        log_func=lambda x: None,
        # raw_advice intentionally omitted (None)
    )
    sc = result.get("stop_conditions", {})
    ap = sc.get("after_program")
    assert ap == "phenix.refine", (
        "Expected fallback to user_advice; after_program=phenix.refine, "
        "got %r" % ap)
    print("  PASS")


def test_K6_xtriage_raw_fills_in_xtriage_program():
    """K6: raw='run xtriage and stop' produces after_program=phenix.xtriage.
    Companion to K1 confirming the resolver handles other action verbs."""
    print("Test: K6_xtriage_raw_fills_in_xtriage_program")
    _with_mock_llm(
        '{"stop_conditions": {"stop_after_requested": true}}')
    result = de.extract_directives(
        "Some preprocessed prose without explicit stop.",
        provider="openai", log_func=lambda x: None,
        raw_advice="run xtriage and stop",
    )
    sc = result.get("stop_conditions", {})
    assert sc.get("after_program") == "phenix.xtriage", (
        "Expected phenix.xtriage, got %r" % sc.get("after_program"))
    print("  PASS")


def test_K7_stand_ins_do_not_outlive_a_test():
    """K7: after a test, also one that fails, _call_llm is what it was
    before it."""
    print("Test: K7_stand_ins_do_not_outlive_a_test")
    before = _stand_in_state()
    seen = []

    def _failing_test():
        _with_mock_llm('{}')
        seen.append(_stand_in_state())
        raise ValueError("a test that fails")

    try:
        _run_one(_failing_test)
    except ValueError:
        pass
    else:
        raise AssertionError("the failure of the test was lost")
    after = _stand_in_state()
    for was, during, now in zip(before, seen[0], after):
        assert during is not was, "the stand-in was not in place"
        assert now is was, "a stand-in is left: %r" % (now,)
    print("  PASS")


def run_all_tests():
    tests = [
        test_K1_flag_true_no_after_program_filled_from_raw,
        test_K2_llm_set_after_program_preserved,
        test_K3_flag_true_no_stop_intent_in_raw_no_fill,
        test_K4_flag_absent_no_change,
        test_K5_no_raw_advice_falls_back_to_user_advice,
        test_K6_xtriage_raw_fills_in_xtriage_program,
        test_K7_stand_ins_do_not_outlive_a_test,
        test_K8_one_task_stops_after_its_program,
    ]
    passed = 0
    failed = 0
    for t in tests:
        try:
            _run_one(t)
            passed += 1
        except Exception as e:
            failed += 1
            print("  FAIL: %s: %s" % (t.__name__, e))
    print()
    print("%d passed, %d failed" % (passed, failed))
    return failed == 0


if __name__ == "__main__":
    sys.exit(0 if run_all_tests() else 1)
