"""
The client's facts about R-free flags reach the command builder.

The client inspects the reflection files and sends what it finds
(session_info mtz_rfree_map: for each file, whether it has an R-free
flag array).  The graph's BUILD and fallback steps made the builder's
context without it, so the builder took every file as not known and,
at the first refinement, told phenix.refine to generate R-free flags
also when the data file has them: the user's test set was replaced by
a new one.

The entry of the file that is refined is used while no file with
R-free flags is locked (normally the first refinement).  Without
an entry for that file the command is built as before, whatever is
known about other files.  Once a file is locked the command is built
as before.

The tests run perceive -> plan -> build, and perceive -> fallback, in
rules-only mode on dummy files; they need no LLM and no data.

Run with: libtbx.python tests/tst_rfree_facts_reach_builder.py
"""

import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from agent import contract

GENERATE = "xray_data.r_free_flags.generate=True"
_ATOMS = "".join(
    "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n"
    % (i, i, 3.8 * i % 50, 1.5 * i % 40, 2.0 * i % 30) for i in range(1, 201))


def _refinement(facts, step, later=False):
    """The command of the first refinement after molecular replacement,
    or (later) of the one after it, when refine_001_data.mtz is locked."""
    from agent import graph_nodes as gn
    folder = tempfile.mkdtemp()
    saved = gn.USE_RULES_SELECTOR
    try:
        gn.set_rules_only_mode(True)
        files = []
        names = ["data.mtz", "PHASER.1.pdb", "seq.fa"]
        if later:
            names += ["refine_001_001.pdb", "refine_001_data.mtz"]
        for name in names:
            path = os.path.join(folder, name)
            with open(path, "w", encoding="utf-8") as f:
                f.write(_ATOMS if name.endswith(".pdb") else "x\n")
            files.append(path)
        info = {"experiment_type": "xray",
                "client_protocol_version": contract.CURRENT_PROTOCOL_VERSION,
                "best_files": {"model": files[3 if later else 1],
                               "data_mtz": files[0]}}
        info.update(facts)
        history = [
            {"cycle_number": 1, "program": "phenix.xtriage",
             "command": "phenix.xtriage data.mtz",
             "result": "SUCCESS: done"},
            {"cycle_number": 2, "program": "phenix.phaser",
             "command": "phenix.phaser data.mtz m.pdb",
             "result": "SUCCESS: TFZ=20 LLG=900",
             "output_files": [files[1]]}]
        if later:
            info["rfree_mtz"] = files[4]
            history.append(
                {"cycle_number": 3, "program": "phenix.refine",
                 "command": "phenix.refine PHASER.1.pdb data.mtz",
                 "result": "SUCCESS: R-work=0.30 R-free=0.34",
                 "output_files": [files[3], files[4]],
                 "analysis": {"r_work": 0.30, "r_free": 0.34}})
        state = {
            "log_text": "", "available_files": files, "guidelines": "",
            "user_advice": "", "session_resolution": 3.0,
            "session_info": info, "abort_on_red_flags": False,
            "abort_on_warnings": False,
            "cycle_number": 4 if later else 3, "directives": {},
            "bad_inject_params": {}, "history": history}
        state = gn.perceive(state)
        if step == "build":
            state = gn.build(gn.plan(state))
        else:
            state = gn.fallback(state)
        command = state.get("command") or ""
        assert command.startswith("phenix.refine "), (step, command)
        assert files[4 if later else 0] in command.split(), command
        assert files[0] not in command.split() or not later, command
        return command.split()
    finally:
        gn.set_rules_only_mode(saved)
        shutil.rmtree(folder, ignore_errors=True)


def test_no_new_flags_when_the_data_file_has_them():
    """The fault: flags were generated although the file has them."""
    for step in ("build", "fallback"):
        for facts in ({"mtz_rfree_map": {"data.mtz": True}},
                      {"input_mtz_has_rfree": True,
                       "mtz_rfree_map": {"data.mtz": True}},
                      # only the entry of the file itself decides
                      {"input_mtz_has_rfree": False,
                       "mtz_rfree_map": {"data.mtz": True,
                                         "other.mtz": False}}):
            assert GENERATE not in _refinement(facts, step), \
                (step, facts)


def test_flags_are_generated_when_the_file_has_none_or_is_not_known():
    """As before: a file without flags, a file without an entry (also
    when another file, or the original input, has flags), and a client
    that sends nothing."""
    for step in ("build", "fallback"):
        for facts in ({"mtz_rfree_map": {"data.mtz": False}},
                      {"input_mtz_has_rfree": True,
                       "mtz_rfree_map": {"data.mtz": False}},
                      {},
                      {"input_mtz_has_rfree": True},
                      {"input_mtz_has_rfree": False},
                      {"mtz_rfree_map": {}},
                      {"mtz_rfree_map": {"other.mtz": True}},
                      {"input_mtz_has_rfree": True,
                       "mtz_rfree_map": {"other.mtz": True}},
                      {"mtz_rfree_map": {"data.mtz": None}}):
            assert GENERATE in _refinement(facts, step), (step, facts)


def test_a_locked_file_decides_as_before():
    """After the first refinement the locked file is refined and no flags
    are made, whatever the client's facts say."""
    for step in ("build", "fallback"):
        for facts in ({},
                      {"input_mtz_has_rfree": True},
                      {"input_mtz_has_rfree": False},
                      {"mtz_rfree_map": {"data.mtz": False}},
                      {"input_mtz_has_rfree": False,
                       "mtz_rfree_map": {"data.mtz": False,
                                         "refine_001_data.mtz": True}},
                      {"input_mtz_has_rfree": False,
                       "mtz_rfree_map": {"data.mtz": True,
                                         "refine_001_data.mtz": False}}):
            assert GENERATE not in _refinement(facts, step, later=True), \
                (step, facts)


def run_all_tests():
    try:
        import yaml  # noqa: F401 (the agent's rules come from YAML)
    except ImportError:
        print("Skipping tst_rfree_facts_reach_builder: PyYAML not available")
        return
    test_no_new_flags_when_the_data_file_has_them()
    test_flags_are_generated_when_the_file_has_none_or_is_not_known()
    test_a_locked_file_decides_as_before()


if __name__ == "__main__":
    run_all_tests()
    print("OK")
