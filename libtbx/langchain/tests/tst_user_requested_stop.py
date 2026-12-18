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
  * session_info_for_stop: the request counts only after a program has
    succeeded under the advice (not on a resumed session with new
    advice), after the program to stop after has succeeded, and for a
    STOP the LLM itself chose;
  * the field is registered (default False, version 12), filled in by
    normalize_session_info for a client that does not send it, and
    carried by build_session_state only when set.

Run with:
  libtbx.python tst_user_requested_stop.py
"""

import json
import sys
import traceback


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
    """Stands in for the LLM: always answers STOP, or with program
    and stop=true."""
    def __init__(self, program="STOP"):
        self.program = program

    def invoke(self, messages):
        response = _stop_response()
        response.content = json.dumps(dict(
            json.loads(response.content), program=self.program))
        return response


def _run_nodes(user_requested_stop, pending=True, r_free=0.357,
               result="SUCCESS: Command completed without error", runs=2,
               advice_changed=False, llm_program="STOP", directives=None,
               stop_valid=False, user_advice=None, more_history=None,
               more_files=None):
    """PERCEIVE to OUTPUT for the cycle after two refinements, with an
    LLM that answers STOP.  Returns (state after PLAN, final state)."""
    graph_nodes, contract, api_client = _modules()
    history = [
        {"cycle_number": 1, "program": "phenix.refine",
         "command": "phenix.refine placed_model.pdb data.mtz",
         "result": result,
         "analysis": {"r_free": 0.36, "r_work": 0.31},
         "output_files": ["refine_001_001.pdb", "refine_001_001.mtz"]},
        {"cycle_number": 2, "program": "phenix.refine",
         "command": "phenix.refine refine_001_001.pdb second_data.mtz",
         "result": result,
         "analysis": {"r_free": r_free, "r_work": r_free - 0.05},
         "output_files": ["refine_002_001.pdb", "refine_002_001.mtz"]}]
    history = history[:runs] + list(more_history or [])
    info = {"experiment_type": "xray", "model_is_placed": True,
            "plan_has_pending_stages": pending}
    if user_requested_stop is not None:
        info["user_requested_stop"] = user_requested_stop
    if advice_changed:
        info["advice_changed"] = True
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
            "refine_002_001.pdb", "refine_002_001.mtz"]
            + list(more_files or []),
        "guidelines": "", "session_resolution": 2.5,
        "session_info": contract.normalize_session_info(info),
        "abort_on_red_flags": False, "abort_on_warnings": False,
        "cycle_number": 3, "directives": directives or {},
        "bad_inject_params": {},
        "provider": "stand_in"}
    if user_advice is not None:
        state["user_advice"] = user_advice
    saved = graph_nodes.get_planning_llm
    graph_nodes.get_planning_llm = lambda provider: (
        _stop_llm(llm_program), None)
    try:
        state = graph_nodes.perceive(state)
        valid = state["workflow_state"]["valid_programs"]
        assert ("STOP" in valid) is stop_valid and valid, valid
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
        assert planned["intent"].get("stop_reason"), (
            pending, planned["intent"])
        assert planned["intent"]["reasoning"].startswith(
            "The two refinements"), planned["intent"]["reasoning"]
        assert final.get("stop") is True, (pending, final.get("stop"))
        assert not final.get("command"), (pending, final.get("command"))
        assert _log_has(planned, "LLM STOP kept"), pending
        assert not _log_has(planned, "Overriding LLM STOP"), pending
        assert not _log_has(planned, "Selecting phenix.refine"), pending


def test_stop_request_counts_after_a_program_has_succeeded():
    """Before any program has succeeded, the user's stop request does
    not keep a STOP of the LLM: it is replaced as without the field."""
    graph_nodes = _modules()[0]
    g = graph_nodes.session_info_for_stop
    info = {"user_requested_stop": True, "plan_has_pending_stages": True}
    waits = {"user_requested_stop": False,
             "plan_has_pending_stages": True}
    assert g(info, True) is info
    assert g(info, False) == waits
    assert info["user_requested_stop"] is True
    # new advice on a resumed session: the earlier runs do not count
    assert g(dict(info, advice_changed=True), True) == dict(
        waits, advice_changed=True)
    plain = {"plan_has_pending_stages": True}
    assert g(plain, False) is plain
    # the PLAN node: after two successful runs the STOP stands (control),
    # after one failed run, or none, it is replaced
    planned, final = _run_nodes(True)
    assert planned["intent"]["program"] == "STOP"
    assert not _log_has(planned, "does not count yet")
    for kw in ({"result": "FAILED: Sorry: no data", "runs": 1},
               {"runs": 0}):
        for pending in (True, False):
            planned, final = _run_nodes(True, pending=pending, **kw)
            assert planned["intent"]["program"] not in (None, "STOP"), (
                kw, pending, planned["intent"])
            assert _log_has(planned, "does not count yet"), (kw, pending)
            assert not _log_has(planned, "LLM STOP kept"), (kw, pending)
            assert not final.get("stop"), (kw, pending, final.get("stop"))
            # with pending stages it is the plan's replacement that is
            # made (program_instead_of_stop reads the waiting request)
            assert _log_has(planned, "Overriding LLM STOP") is pending, (
                kw, pending, planned.get("debug_log"))
    planned, final = _run_nodes(True, advice_changed=True)
    assert planned["intent"]["program"] not in (None, "STOP")
    assert _log_has(planned, "does not count yet")
    # a program named with stop=true that is not valid at this step is
    # no STOP of the LLM: a valid program runs, as without the field
    planned, final = _run_nodes(True, llm_program="phenix.autobuild")
    assert planned["intent"]["program"] not in (None, "STOP"), (
        planned["intent"])
    assert not _log_has(planned, "LLM STOP kept")
    assert not final.get("stop")
    # the program the user asked to stop after has not succeeded
    g = graph_nodes.session_info_for_stop
    assert g(info, True, stop_target_pending=True) == waits
    after = {"stop_conditions": {"after_program": "phenix.molprobity",
                                 "stop_after_requested": True}}
    planned, final = _run_nodes(True, directives=after)
    assert planned["intent"]["program"] not in (None, "STOP"), (
        planned["intent"])
    assert not final.get("stop")
    after = {"stop_conditions": {"after_program": "phenix.refine",
                                 "stop_after_requested": True}}
    planned, final = _run_nodes(True, directives=after, stop_valid=True)
    assert planned["intent"]["program"] == "STOP", planned["intent"]
    # the plan's marker of its current stage (after_program without
    # stop_after_requested, with the stage's program preferred) is not
    # the user's stop target: the STOP stands
    stage = {"stop_conditions": {"after_program": "phenix.molprobity"},
             "workflow_preferences": {
                 "prefer_programs": ["phenix.molprobity"]}}
    planned, final = _run_nodes(True, directives=stage)
    assert planned["intent"]["program"] == "STOP", planned["intent"]
    assert not _log_has(planned, "does not count yet")


def test_stop_request_waits_for_the_users_own_conditions():
    """A refinement count or a metric target of the user that is not
    met holds the stop request back: the STOP of the LLM is replaced as
    without the field."""
    graph_nodes = _modules()[0]
    pending = graph_nodes.user_stop_condition_pending
    done = {"successful_programs": set(["phenix.refine"]),
            "refine_count": 1, "rsr_count": 0, "r_free": 0.357}
    for conditions, context, kind, expected in (
            (None, done, None, False),
            ({}, None, None, False),
            ({"max_refine_cycles": 2}, done, "xray", True),
            ({"max_refine_cycles": 1}, done, "xray", False),
            # cryo-EM counts real-space refinements
            ({"max_refine_cycles": 1}, done, "cryoem", True),
            ({"r_free_target": 0.25}, done, "xray", True),
            ({"r_free_target": 0.36}, done, "xray", False),
            ({"r_free_target": 0.25}, {}, "xray", True),
            ({"map_cc_target": 0.8}, dict(done, map_cc=0.7), None, True),
            ({"map_cc_target": 0.8}, dict(done, map_cc=0.85), None, False),
            # the count is the upper limit: reached, the target waits
            # no longer
            ({"max_refine_cycles": 1, "r_free_target": 0.25}, done,
             "xray", False),
            # count and target both given, the count not reached:
            # the target decides
            ({"max_refine_cycles": 2, "r_free_target": 0.36}, done,
             "xray", False),
            ({"max_refine_cycles": 2, "r_free_target": 0.25}, done,
             "xray", True),
            # a value that is no finite number is no value
            ({"r_free_target": 0.25}, dict(done, r_free=float("nan")),
             "xray", True),
            ({"map_cc_target": 0.8}, dict(done, map_cc=float("nan")),
             None, True),
            ({"map_cc_target": 0.8}, dict(done, map_cc=float("inf")),
             None, True),
            # (an integer too large for a float)
            ({"r_free_target": 0.25}, dict(done, r_free=10 ** 400),
             "xray", True),
            ({"max_refine_cycles": 1, "r_free_target": 0.25},
             dict(done, r_free=10 ** 400), "xray", False),
            # a condition that is no finite number stays a condition
            ({"map_cc_target": float("inf")}, dict(done, map_cc=0.7),
             None, True),
            ({"max_refine_cycles": float("inf")}, done, "xray", True),
            ({"max_refine_cycles": 10 ** 400}, done, "xray", True),
            # (a target too large for a float is reached; it is not
            # dropped, or the count would decide here)
            ({"max_refine_cycles": 2, "r_free_target": 10 ** 400}, done,
             "xray", False),
            # (a count that is NaN is not below any number)
            ({"max_refine_cycles": float("nan"), "r_free_target": 0.25},
             done, "xray", False),
            # two targets: each of them has to be reached
            ({"max_refine_cycles": 2, "r_free_target": 0.36,
              "map_cc_target": 0.8}, dict(done, map_cc=0.7), "xray", True),
            ({"max_refine_cycles": 2, "r_free_target": 0.36,
              "map_cc_target": 0.8}, dict(done, map_cc=0.85), "xray",
             False),
            ({"max_refine_cycles": 2, "r_free_target": 0.25,
              "map_cc_target": 0.8}, dict(done, map_cc=0.85), "xray",
             True),
            ({"after_program": "phenix.phaser",
              "stop_after_requested": True}, done, "xray", True),
            # the ligand is fitted, but not yet in a refined model
            ({"after_program": "phenix.ligandfit",
              "stop_after_requested": True},
             {"successful_programs": set(["phenix.refine",
                                          "phenix.ligandfit"]),
              "needs_post_ligandfit_refine": True}, "xray", True),
            ({"after_program": "phenix.ligandfit",
              "stop_after_requested": True},
             {"successful_programs": set(["phenix.refine",
                                          "phenix.ligandfit"]),
              "needs_post_ligandfit_refine": False}, "xray", False),
            # (a stop request without a program to stop after does not
            # wait for it)
            ({}, {"successful_programs": set(["phenix.ligandfit"]),
                  "needs_post_ligandfit_refine": True}, "xray", False),
            # the plan's marker of its stage is no condition of the user
            ({"after_program": "phenix.phaser"}, done, "xray", False),
            ({"max_refine_cycles": "two"}, done, "xray", False)):
        assert pending(conditions, context, kind) is expected, (
            conditions, context, kind)
    # the PLAN node, an LLM that answers STOP, the field set
    for conditions, runs, stops in (
            ({"max_refine_cycles": 2}, 1, False),
            ({"max_refine_cycles": 2}, 2, True),
            ({"r_free_target": 0.25}, 2, False)):
        for plan_pending in (True, False):
            # (with the count reached, the workflow itself offers STOP)
            planned, final = _run_nodes(
                True, pending=plan_pending, runs=runs, stop_valid=stops,
                directives={"stop_conditions": conditions})
            program = planned["intent"]["program"]
            assert (program == "STOP") is stops, (
                conditions, runs, plan_pending, planned["intent"])
            assert _log_has(planned, "does not count yet") is not stops, (
                conditions, runs, plan_pending)
            # without the field: the same program
            plain, final = _run_nodes(
                None, pending=plan_pending, runs=runs, stop_valid=stops,
                directives={"stop_conditions": conditions})
            if not stops:
                assert plain["intent"]["program"] == program, (
                    conditions, runs, plan_pending, plain["intent"])


def test_stop_after_ligand_fitting_waits_for_the_combine_step():
    """"Fit the ligand and stop": after phenix.ligandfit the workflow
    keeps the step open for the combine step (phenix.pdbtools); the
    stop request waits, and the STOP of the LLM is replaced as without
    the field."""
    ligandfit = [
        {"cycle_number": 2, "program": "phenix.ligandfit",
         "command": "phenix.ligandfit refine_001_001.pdb "
                    "refine_001_001.mtz lig.cif",
         "result": "SUCCESS: Command completed without error",
         "analysis": {"ligand_cc": 0.8},
         "output_files": ["LigandFit_run_1_/ligand_fit_1_1.pdb"]}]
    conditions = {"after_program": "phenix.ligandfit",
                  "stop_after_requested": True}
    programs = []
    for field in (True, None):
        planned, final = _run_nodes(
            field, runs=1, more_history=ligandfit,
            more_files=["lig.cif", "LigandFit_run_1_/ligand_fit_1_1.pdb"],
            directives={"stop_conditions": conditions})
        valid = planned["workflow_state"]["valid_programs"]
        assert valid == ["phenix.pdbtools"], valid
        programs.append(planned["intent"]["program"])
    assert programs == ["phenix.pdbtools", "phenix.pdbtools"], programs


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


def test_field_is_registered_and_carried():
    graph_nodes, contract, api_client = _modules()
    fields = {name: (default, ver)
              for name, default, ver, _desc in contract.SESSION_INFO_FIELDS}
    assert fields.get("user_requested_stop") == (False, 12), fields.get(
        "user_requested_stop")
    assert contract.CURRENT_PROTOCOL_VERSION >= 12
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


def test_expert_stop_text_is_no_user_request():
    """A STOP that is not valid at the step is replaced; with the THINK
    node's text for an expert's stop before the advice, that is not
    reported as a request of the user that could not be met."""
    from libtbx.langchain.agent import thinking_agent
    # (no pending stages: the STOP goes to the check of the LLM's
    # choice against the valid programs)
    def invalid_requests(advice):
        planned, _final = _run_nodes(
            False, pending=False, user_advice=advice)
        assert planned["intent"]["program"] == "phenix.refine", (
            planned["intent"])
        return [e for e in planned.get("events", [])
                if "requested_program" in e]
    advice = "[Expert assessment] %s\n\n%s" % (
        thinking_agent.EXPERT_STOP_ADVICE, "Solve the structure.")
    assert invalid_requests(advice) == [], invalid_requests(advice)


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
            traceback.print_exc()
            failed += 1
    print("%d passed, %d failed" % (len(test_fns) - failed, failed))
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    _standalone_runner()
