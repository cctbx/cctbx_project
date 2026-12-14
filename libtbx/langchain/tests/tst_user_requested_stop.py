"""
The user asked for a stop: an LLM STOP is not replaced by a program of
the plan's pending stages.

Fault: "refine twice, then stop" ran a third refinement.  The stop was
in the user's words but in no directive, the plan still had stages
pending, and the PLAN node replaced the LLM's STOP by the first valid
program.  Now the client sets session_info["user_requested_stop"] from
the user's own advice, and graph_nodes.program_instead_of_stop lets the
STOP stand.

Checked here:
  * the PLAN node itself, with a stand-in for the LLM that answers
    STOP after two refinements (R-free 0.357, plan stages pending, STOP
    not among the valid programs, as in the live run): without the
    field a third refinement is chosen, as before; with it the session
    stops; the quality floor still rejects a STOP at R-free 0.55;
  * program_instead_of_stop and stop_stands_for_user: the replacement
    as before without the field (an older client), none with it, and
    the cases with nothing to replace by;
  * the PLAN node uses those functions for its decisions;
  * the field is registered (default False, version 10), filled in by
    normalize_session_info for a client that does not send it, and
    carried by build_session_state only when set.

Run with:
  libtbx.python tst_user_requested_stop.py
"""

from __future__ import absolute_import, division, print_function

import inspect
import json
import sys


def _modules():
    from libtbx.langchain.agent import graph_nodes, contract, api_client
    return graph_nodes, contract, api_client


def test_stop_is_replaced_without_the_field():
    """An older client: pending stages replace the STOP, as before."""
    f = _modules()[0].program_instead_of_stop
    valid = ["phenix.refine", "phenix.molprobity", "STOP"]
    info = {"plan_has_pending_stages": True}
    assert f(info, valid, {}) == "phenix.refine"
    assert f(dict(info, user_requested_stop=False), valid, {}) \
        == "phenix.refine"
    # a preferred program that is valid comes first
    prefer = {"workflow_preferences": {
        "prefer_programs": ["phenix.autobuild", "phenix.molprobity"]}}
    assert f(info, valid, prefer) == "phenix.molprobity"
    # STOP is never the replacement, wherever it stands
    assert f(info, ["STOP", "phenix.molprobity"], {}) == "phenix.molprobity"
    assert f(info, valid, None) == "phenix.refine"


def test_stop_stands_when_the_user_asked_for_it():
    f = _modules()[0].program_instead_of_stop
    valid = ["phenix.refine", "phenix.molprobity", "STOP"]
    info = {"plan_has_pending_stages": True, "user_requested_stop": True}
    assert f(info, valid, {}) is None
    prefer = {"workflow_preferences": {
        "prefer_programs": ["phenix.molprobity"]}}
    assert f(info, valid, prefer) is None


def test_stop_stands_with_nothing_to_replace_it():
    f = _modules()[0].program_instead_of_stop
    valid = ["phenix.refine", "STOP"]
    # no pending stages
    assert f({}, valid, {}) is None
    assert f({"plan_has_pending_stages": False}, valid, {}) is None
    assert f({"user_requested_stop": True}, valid, {}) is None
    # pending stages, but no program other than STOP
    info = {"plan_has_pending_stages": True}
    assert f(info, ["STOP"], {}) is None
    assert f(info, [], {}) is None


class _stop_response(object):
    content = json.dumps({"program": "STOP", "stop": True,
        "reasoning": "The two refinements the user asked for are done."})


class _stop_llm(object):
    """Stands in for the LLM: always answers STOP."""
    def invoke(self, messages):
        return _stop_response()


def _run_nodes(user_requested_stop, pending=True, r_free=0.357):
    """PERCEIVE to OUTPUT for the cycle after two refinements, with an
    LLM that answers STOP.  Returns (state after PLAN, final state)."""
    graph_nodes, contract, api_client = _modules()
    history = [
        {"cycle_number": 1, "program": "phenix.refine",
         "command": "phenix.refine placed_model.pdb data.mtz",
         "result": "SUCCESS: Command completed without error",
         "analysis": {"r_free": 0.36, "r_work": 0.31},
         "output_files": ["refine_001_001.pdb", "refine_001_001.mtz"]},
        {"cycle_number": 2, "program": "phenix.refine",
         "command": "phenix.refine refine_001_001.pdb second_data.mtz",
         "result": "SUCCESS: Command completed without error",
         "analysis": {"r_free": r_free, "r_work": r_free - 0.05},
         "output_files": ["refine_002_001.pdb", "refine_002_001.mtz"]}]
    info = {"experiment_type": "xray", "model_is_placed": True,
            "plan_has_pending_stages": pending}
    if user_requested_stop is not None:
        info["user_requested_stop"] = user_requested_stop
    # the way the field travels: client state, then the server's
    # session_info with the defaults filled in
    carried = api_client.build_session_state(info)
    info = dict(info)
    info.pop("user_requested_stop", None)
    if carried.get("user_requested_stop"):
        info["user_requested_stop"] = True
    state = {
        "log_text": "Final R-work = %.3f, R-free = %.3f\n" % (
            r_free - 0.05, r_free),
        "history": history,
        "available_files": [
            "placed_model.pdb", "data.mtz", "second_data.mtz",
            "refine_001_001.pdb", "refine_001_001.mtz",
            "refine_002_001.pdb", "refine_002_001.mtz"],
        "guidelines": "", "session_resolution": 2.5,
        "session_info": contract.normalize_session_info(info),
        "abort_on_red_flags": False, "abort_on_warnings": False,
        "cycle_number": 3, "directives": {}, "bad_inject_params": {},
        "provider": "stand_in"}
    saved = graph_nodes.get_planning_llm
    graph_nodes.get_planning_llm = lambda provider: (_stop_llm(), None)
    try:
        state = graph_nodes.perceive(state)
        valid = state["workflow_state"]["valid_programs"]
        assert "phenix.refine" in valid and "STOP" not in valid, valid
        planned = graph_nodes.plan(state)
        final = planned
        for node in (graph_nodes.build, graph_nodes.validate,
                     graph_nodes.output_node):
            final = node(final)
    finally:
        graph_nodes.get_planning_llm = saved
    return planned, final


def _log_has(state, text):
    return any(text in line for line in state.get("debug_log", []))


def test_plan_node_runs_a_third_refinement_without_the_field():
    """As before, for a client that does not send the field or sends
    False: the LLM's STOP is replaced."""
    for value in (None, False):
        planned, final = _run_nodes(value)
        assert planned["intent"]["program"] == "phenix.refine", (
            value, planned["intent"])
        assert not final.get("stop"), (value, final.get("stop"))
        assert str(final.get("command")).startswith("phenix.refine "), (
            value, final.get("command"))
        assert _log_has(planned, "Overriding LLM STOP"), value
    # no pending stages either: replaced because STOP is not valid
    planned, final = _run_nodes(None, pending=False)
    assert planned["intent"]["program"] == "phenix.refine"
    assert _log_has(planned, "LLM choice 'STOP' not in valid_programs")


def test_plan_node_stops_when_the_user_asked_for_it():
    for pending in (True, False):
        planned, final = _run_nodes(True, pending=pending)
        assert planned["intent"]["program"] == "STOP", (
            pending, planned["intent"])
        assert planned["intent"]["stop"] is True
        assert planned["intent"]["reasoning"].startswith(
            "The two refinements"), planned["intent"]["reasoning"]
        assert final.get("stop") is True, (pending, final.get("stop"))
        assert not final.get("command"), (pending, final.get("command"))
        assert _log_has(planned, "LLM STOP kept"), pending
        assert not _log_has(planned, "Overriding LLM STOP"), pending
        assert not _log_has(planned, "Selecting phenix.refine"), pending


def test_quality_floor_still_rejects_the_stop():
    """R-free 0.55 and no autobuild: the STOP is rejected although the
    user asked for a stop."""
    planned, final = _run_nodes(True, r_free=0.55)
    assert planned["intent"]["program"] != "STOP", planned["intent"]
    assert _log_has(planned, "QUALITY FLOOR"), planned.get("debug_log")
    assert not final.get("stop")


def test_stop_stands_for_user():
    f = _modules()[0].stop_stands_for_user
    valid = ["phenix.refine", "phenix.molprobity"]
    assert f("STOP", {"user_requested_stop": True}, valid) is True
    assert f("STOP", {"user_requested_stop": True}, []) is True
    assert f("STOP", {"user_requested_stop": True}, None) is True
    # an older client; no request; STOP valid anyway; another program
    assert f("STOP", {}, valid) is False
    assert f("STOP", {"user_requested_stop": False}, valid) is False
    assert f("STOP", {"user_requested_stop": True}, valid + ["STOP"]) \
        is False
    assert f("phenix.autobuild", {"user_requested_stop": True}, valid) \
        is False
    assert f(None, {"user_requested_stop": True}, valid) is False


def test_plan_node_decides_with_the_function():
    """The PLAN node calls program_instead_of_stop for an LLM STOP and has
    no second copy of the pending-stages rule."""
    graph_nodes = _modules()[0]
    source = inspect.getsource(graph_nodes.plan)
    assert source.count("program_instead_of_stop(") == 1, source.count(
        "program_instead_of_stop(")
    start = source.index("program_instead_of_stop(")
    before = source[:start]
    assert before.rstrip().endswith("pick ="), before[-80:]
    assert 'chosen_program == "STOP"' in before[-400:], before[-400:]
    after = source[start:start + 900]
    assert "if pick is not None:" in after and \
        "chosen_program = pick" in after, after
    assert "non_stop[0]" not in source[start - 1500:start], \
        "the PLAN node still picks the replacement itself"
    # the validity check asks stop_stands_for_user first
    assert source.count("stop_stands_for_user(") == 1
    start = source.index("stop_stands_for_user(")
    after = source[start:start + 600]
    assert "elif chosen_program is None or chosen_program not in " \
        "valid_programs:" in after, after


def test_field_is_registered_and_carried():
    graph_nodes, contract, api_client = _modules()
    fields = {name: (default, ver)
              for name, default, ver, _desc in contract.SESSION_INFO_FIELDS}
    assert fields.get("user_requested_stop") == (False, 10), fields.get(
        "user_requested_stop")
    assert contract.CURRENT_PROTOCOL_VERSION >= 10
    # a client that does not send it: the default, so the STOP is
    # replaced as before
    filled = contract.normalize_session_info({})
    assert filled["user_requested_stop"] is False, filled
    # carried only when set
    state = api_client.build_session_state({"user_requested_stop": True})
    assert state.get("user_requested_stop") is True, state
    for info in ({}, {"user_requested_stop": False}):
        state = api_client.build_session_state(info)
        assert "user_requested_stop" not in state, state


def run_all_tests():
    try:
        from libtbx.langchain.tests.tst_utils import (
            run_tests_with_fail_fast)
    except ImportError:
        try:
            from tests.tst_utils import run_tests_with_fail_fast
        except ImportError:
            _standalone_runner()
            return
    run_tests_with_fail_fast()


def _standalone_runner():
    test_fns = [v for k, v in sorted(globals().items())
                if k.startswith("test_") and callable(v)]
    failed = 0
    for fn in test_fns:
        try:
            fn()
            print("  PASS: %s" % fn.__name__)
        except Exception as e:
            print("  FAIL: %s: %s: %s" % (fn.__name__, type(e).__name__, e))
            failed += 1
    print("%d passed, %d failed" % (len(test_fns) - failed, failed))
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    _standalone_runner()
