"""
The first refinement keeps the R-free flags of the data file.

The fault: at the first refinement the agent told phenix.refine to
generate R-free flags also when the data file has them, because the
client's per-file answer (session_info mtz_rfree_map) did not reach the
command builder: the user's test set was replaced by a new one.

Two parts:
1. The client's answer for a file (mtz_inspector.inspect_mtz,
   rfree_label) is a column named like flags that phenix.refine accepts
   as the flags of that file, asked of the routine phenix.refine uses; a
   column that is only named like flags is not reported.
2. The graph gives the map to the builder while no file is locked, for
   a client that checks in this way (contract
   RFREE_FACTS_CHECKED_FROM_VERSION); an older client gets the command
   it got before.

The tests of part 2 run perceive -> plan -> build, and perceive ->
fallback, in rules-only mode on dummy files.  No test needs an LLM;
part 1 makes small MTZ files with cctbx.

Run with: libtbx.python tests/tst_rfree_first_refine.py
"""

import os
import shutil
import sys
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(_HERE)
if _PARENT not in sys.path:
    sys.path.insert(0, _PARENT)

from agent import contract


# ---- 1. what the client says about a file ------------------------------

def _write_mtz(path, columns):
    dataset = None
    for array, label in columns:
        if dataset is None:
            dataset = array.as_mtz_dataset(column_root_label=label)
        else:
            dataset.add_miller_array(array, column_root_label=label)
    dataset.mtz_object().write(path)


def test_a_file_has_flags_when_refine_accepts_them():
    """rfree_label is a column named like flags that the routine of
    phenix.refine accepts as the flags for the data of the file."""
    from cctbx import crystal, miller
    from cctbx.array_family import flex
    from agent.mtz_inspector import inspect_mtz
    symmetry = crystal.symmetry((40, 50, 60, 90, 90, 90), "P212121")
    indices = miller.build_set(symmetry, anomalous_flag=False, d_min=2.5)
    n = indices.size()
    flex.set_random_seed(1)
    f_obs = indices.array(
        data=flex.random_double(n) * 100 + 1,
        sigmas=flex.double(n, 1.)).set_observation_type_xray_amplitude()
    i_obs = indices.array(
        data=flex.random_double(n) * 1000 + 1,
        sigmas=flex.double(n, 5.)).set_observation_type_xray_intensity()
    flags = f_obs.generate_r_free_flags(
        fraction=0.1, max_free=None, format="ccp4")
    other_flags = f_obs.generate_r_free_flags(
        fraction=0.05, max_free=None, format="ccp4")
    cns_flags = f_obs.generate_r_free_flags(
        fraction=0.1, max_free=None, format="cns")
    cns_flags = cns_flags.customized_copy(data=cns_flags.data().as_int())
    one_value = indices.array(data=flex.int(n, 1))
    # anomalous data and flags (two labels for the flags)
    anomalous = miller.build_set(symmetry, anomalous_flag=True, d_min=2.5)
    m = anomalous.size()
    f_anomalous = anomalous.array(
        data=flex.random_double(m) * 100 + 1,
        sigmas=flex.double(m, 1.)).set_observation_type_xray_amplitude()
    flags_anomalous = f_anomalous.generate_r_free_flags(
        fraction=0.1, max_free=None, format="ccp4")
    # a second amplitude array with one reflection more than the flags
    wider = miller.build_set(symmetry, anomalous_flag=False, d_min=2.49)
    assert wider.size() > n
    f_wider = wider.array(
        data=flex.random_double(wider.size()) * 100 + 1,
        sigmas=flex.double(wider.size(), 1.)
        ).set_observation_type_xray_amplitude()
    f_wider_no_sigmas = wider.array(
        data=flex.random_double(wider.size()) * 100 + 1
        ).set_observation_type_xray_amplitude()
    anomalous_wider = miller.build_set(symmetry, anomalous_flag=True,
                                       d_min=2.49)
    f_anomalous_wider = anomalous_wider.array(
        data=flex.random_double(anomalous_wider.size()) * 100 + 1,
        sigmas=flex.double(anomalous_wider.size(), 1.)
        ).set_observation_type_xray_amplitude()
    i_anomalous_wider = anomalous_wider.array(
        data=flex.random_double(anomalous_wider.size()) * 1000 + 1,
        sigmas=flex.double(anomalous_wider.size(), 5.)
        ).set_observation_type_xray_intensity()
    i_wider = wider.array(
        data=flex.random_double(wider.size()) * 1000 + 1,
        sigmas=flex.double(wider.size(), 5.)
        ).set_observation_type_xray_intensity()
    f_no_sigmas = indices.array(
        data=flex.random_double(n) * 100 + 1
        ).set_observation_type_xray_amplitude()
    for_some = flags.select(flex.random_double(n) > 0.3)
    # experimental phases (Hendrickson-Lattman coefficients)
    phases = indices.array(data=flex.hendrickson_lattman(n, (1, 0, 0, 0)))
    cases = [
        # (name, columns, the label expected)
        ("good", [(f_obs, "FOBS"), (flags, "FreeR_flag")], "FreeR_flag"),
        ("cns", [(f_obs, "FOBS"), (cns_flags, "FreeR_flag")], "FreeR_flag"),
        # good flags under another name: not reported, as before
        ("other_name", [(f_obs, "FOBS"), (flags, "TEST")], None),
        ("two_data", [(f_obs, "FOBS"), (i_obs, "IMEAN"),
                      (flags, "FreeR_flag")], "FreeR_flag"),
        ("anomalous", [(f_anomalous, "F"), (flags_anomalous, "FreeR_flag")],
         "FreeR_flag(+),FreeR_flag(-)"),
        # merged and anomalous data that suit equally (as Scala or
        # Aimless write them): phenix.refine stops without labels
        # whatever the flags, and takes the flags with either array
        ("merged_and_anomalous", [(f_obs, "F"), (f_anomalous, "FA"),
                                  (flags, "FreeR_flag")], "FreeR_flag"),
        # flags that cover one of two data arrays only: phenix.refine
        # stops when it is run on the other
        ("for_one_array", [(f_no_sigmas, "FA"), (f_wider, "FB"),
                           (flags, "FreeR_flag")], None),
        # the same for the array phenix.refine does not choose itself
        # (it can be named by its labels)
        ("for_the_chosen_array", [(f_obs, "FA"), (f_wider_no_sigmas, "FB"),
                                  (flags, "FreeR_flag")], None),
        # flags that cover the amplitudes but not the intensities
        ("for_the_amplitudes", [(f_obs, "FOBS"), (i_wider, "IMEAN"),
                                (flags, "FreeR_flag")], None),
        # and for each other kind of data array
        ("for_the_intensities", [(f_wider, "FOBS"), (i_obs, "IMEAN"),
                                 (flags, "FreeR_flag")], None),
        ("for_the_merged_data", [(f_obs, "FOBS"), (f_anomalous_wider, "FA"),
                                 (flags, "FreeR_flag")], None),
        ("for_the_merged_amplitudes", [(f_obs, "FOBS"),
                                       (i_anomalous_wider, "IA"),
                                       (flags, "FreeR_flag")], None),
        # data for the working reflections only: nothing to test with
        ("only_work_data", [(f_obs.select(flags.data() != 0), "F"),
                            (flags, "FreeR_flag")], None),
        # data for the test reflections only: nothing to refine against
        ("only_test_data", [(f_obs.select(flags.data() == 0), "F"),
                            (flags, "FreeR_flag")], None),
        # no column named like flags
        ("none", [(f_obs, "FOBS")], None),
        # named like flags, but phenix.refine stops on each of these
        ("one_value", [(f_obs, "FOBS"), (one_value, "FreeR_flag")], None),
        ("for_some", [(f_obs, "FOBS"), (for_some, "FreeR_flag")], None),
        ("two_flags", [(f_obs, "FOBS"), (flags, "FreeR_flag"),
                       (other_flags, "R-free-flags")], None),
        # phenix.refine takes good flags in another column (not named
        # like flags): the column named like flags is not reported
        ("takes_another", [(f_obs, "FOBS"), (one_value, "FreeR_flag"),
                           (flags, "TEST")], None),
        # two arrays of experimental phases do not count against the
        # flags (the check does not read phases)
        ("two_phases", [(f_obs, "FOBS"), (flags, "FreeR_flag"),
                        (phases, "HLA"), (phases, "HLB")], "FreeR_flag"),
        # flags without data
        ("no_data", [(flags, "FreeR_flag")], None)]
    folder = tempfile.mkdtemp()
    try:
        for name, columns, expected in cases:
            path = os.path.join(folder, name + ".mtz")
            _write_mtz(path, columns)
            found = inspect_mtz(path)
            assert found is not None, name
            assert found["rfree_label"] == expected, (name, found)
            # a column of flags is not a data array
            data = (found["merged_amplitudes"] + found["merged_intensities"]
                    + found["anomalous_amplitudes"]
                    + found["anomalous_intensities"])
            assert not [d for d in data if "free" in d.lower()
                        or d == "TEST"], (name, found)
            assert found["is_multi_array"] == (
                name in ("two_data", "merged_and_anomalous",
                         "for_one_array", "for_the_chosen_array",
                         "for_the_amplitudes", "for_the_intensities",
                         "for_the_merged_data",
                         "for_the_merged_amplitudes")), (
                name, found)
        # the answer for a file is kept (and is the caller's to change)
        # until the file changes
        path = os.path.join(folder, "kept.mtz")
        _write_mtz(path, [(f_obs, "FOBS"), (flags, "FreeR_flag")])
        found = inspect_mtz(path)
        found["rfree_label"] = None
        found["merged_amplitudes"].append("X")
        import agent.mtz_inspector as inspector
        read = inspector._inspect_mtz_file
        inspector._inspect_mtz_file = None   # not read again
        try:
            again = inspect_mtz(path)
        finally:
            inspector._inspect_mtz_file = read
        assert again["rfree_label"] == "FreeR_flag", again
        assert again["merged_amplitudes"] == ["FOBS,SIGFOBS"], again
        # read again when the path, the size or the time of change
        # differs (each alone)
        reads = []
        def counted(mtz_path):
            reads.append(mtz_path)
            return read(mtz_path)
        inspector._inspect_mtz_file = counted
        try:
            stat = os.stat(path)
            times = (stat.st_atime_ns, stat.st_mtime_ns)
            # (a file of the same name, size and time in another folder)
            os.mkdir(os.path.join(folder, "copy"))
            copy = os.path.join(folder, "copy", "kept.mtz")
            shutil.copyfile(path, copy)
            os.utime(copy, ns=times)
            assert inspect_mtz(copy)["rfree_label"] == "FreeR_flag"
            assert reads == [copy], reads
            os.utime(path, ns=(times[0], times[1] + 10**10))
            assert inspect_mtz(path)["rfree_label"] == "FreeR_flag"
            assert reads == [copy, path], reads
            _write_mtz(path, [(f_obs, "FOBS")])
            os.utime(path, ns=(times[0], times[1] + 10**10))
            assert os.path.getsize(path) != stat.st_size
            assert inspect_mtz(path)["rfree_label"] is None
            assert reads == [copy, path, path], reads
            # a file that could not be read is tried again
            inspector._inspect_mtz_file = lambda mtz_path: None
            assert inspect_mtz(copy) is not None   # kept
            os.utime(copy, ns=(times[0], times[1] + 2 * 10**10))
            assert inspect_mtz(copy) is None
        finally:
            inspector._inspect_mtz_file = read
        assert inspect_mtz(copy)["rfree_label"] == "FreeR_flag"
        # not a reflection file, no file: as before
        path = os.path.join(folder, "text.mtz")
        with open(path, "w", encoding="utf-8") as f:
            f.write("x\n")
        assert inspect_mtz(path) is None
        assert inspect_mtz(os.path.join(folder, "absent.mtz")) is None
    finally:
        shutil.rmtree(folder, ignore_errors=True)


# ---- 2. the client's answer reaches the builder ------------------------

GENERATE = "xray_data.r_free_flags.generate=True"
_ATOMS = "".join(
    "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n"
    % (i, i, 3.8 * i % 50, 1.5 * i % 40, 2.0 * i % 30) for i in range(1, 201))


def _refinement(facts, step, later=False, failed=None, directives=None,
                planned=False, set_version=True, same_name=False):
    """The words of the command of the first refinement after molecular
    replacement, or (later) of the one after it, when
    refine_001_data.mtz is locked.  failed: the result texts of
    refinements that were tried before and failed.  planned: the plan
    asks for new flags (BUILD only).  set_version: the client is of the
    current protocol version (else facts says which).  same_name: a
    second file called data.mtz is among the files, in another folder
    (True: "sub"; else the folder's name; "output": it is not among
    the files, but an output of the phaser run in the history).  step:
    "build" or "fallback" (the nodes called one by one), or "graph"
    (the compiled graph; None is returned where langgraph is not
    installed)."""
    from agent import graph_nodes as gn
    if step == "graph":
        # (the compiled graph uses the module under its full name:
        # rules-only mode and the wrapper below are set on that one)
        try:
            from libtbx.langchain.agent import graph_nodes as gn
            from libtbx.langchain.agent.graph import build_agent_graph
        except ImportError:
            return None
    folder = tempfile.mkdtemp(prefix="rfree first ")
    saved = gn.USE_RULES_SELECTOR
    # perceive leaves out files in folders for temporary files, by words
    # in their paths (/scratch/, /temp, ...).  Here it judges the paths
    # as they are below the test's folder, so the test runs the same
    # wherever the system makes temporary folders.
    leave_out = gn._filter_intermediate_files
    def leave_out_below_folder(paths):
        return [path for path in paths if path and leave_out(
            [str(path).replace(folder, os.sep + "FOLDER")])]
    gn._filter_intermediate_files = leave_out_below_folder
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
        outputs = [files[1]]
        if same_name:
            sub = "sub" if same_name is True else same_name
            os.mkdir(os.path.join(folder, sub))
            path = os.path.join(folder, sub, "data.mtz")
            with open(path, "w", encoding="utf-8") as f:
                f.write("x\n")
            if same_name == "output":
                outputs.append(path)
            else:
                files.append(path)
        info = {"experiment_type": "xray",
                "best_files": {"model": files[3 if later else 1],
                               "data_mtz": files[0]}}
        if set_version:
            info["client_protocol_version"] = \
                contract.CURRENT_PROTOCOL_VERSION
        info.update(facts)
        history = [
            {"cycle_number": 1, "program": "phenix.xtriage",
             "command": "phenix.xtriage data.mtz",
             "result": "SUCCESS: done"},
            {"cycle_number": 2, "program": "phenix.phaser",
             "command": "phenix.phaser data.mtz m.pdb",
             "result": "SUCCESS: TFZ=20 LLG=900",
             "output_files": outputs}]
        if later:
            info["rfree_mtz"] = files[4]
            history.append(
                {"cycle_number": 3, "program": "phenix.refine",
                 "command": "phenix.refine PHASER.1.pdb data.mtz",
                 "result": "SUCCESS: R-work=0.30 R-free=0.34",
                 "output_files": [files[3], files[4]],
                 "analysis": {"r_work": 0.30, "r_free": 0.34}})
        if failed:
            # as the client sends it for the retry of a failed program
            info["force_retry_program"] = "phenix.refine"
        for result in failed or ():
            # a result text, or (program, command, result text)
            if isinstance(result, str):
                result = ("phenix.refine",
                          "phenix.refine PHASER.1.pdb %s" % files[0], result)
            history.append(
                {"cycle_number": len(history) + 1, "program": result[0],
                 "command": result[1], "result": result[2]})
        state = {
            "log_text": "", "available_files": files, "guidelines": "",
            "user_advice": "", "session_resolution": 3.0,
            "session_info": info, "abort_on_red_flags": False,
            "abort_on_warnings": False,
            "cycle_number": len(history) + 1,
            "directives": directives or {},
            "bad_inject_params": {}, "history": history}
        if step == "graph":
            # the compiled graph (only the keys of AgentState pass from
            # node to node)
            state.update({"attempt_number": 0, "previous_attempts": [],
                          "max_cycles": 20})
            state = build_agent_graph().invoke(state)
        else:
            state = gn.perceive(state)
        if step == "graph":
            pass
        elif step == "build":
            state = gn.plan(state)
            if planned:
                state["intent"]["strategy"]["generate_rfree_flags"] = True
            state = gn.build(state)
        else:
            state = gn.fallback(state)
        command = state.get("command") or ""
        assert command.startswith("phenix.refine "), (step, command)
        # the words of the command (the folder may have spaces in its
        # name, and a path with spaces is quoted)
        words = [word.strip("'\"") for word in
                 command.replace(folder, "FOLDER").split()]
        def word(path):
            return path.replace(folder, "FOLDER")
        if same_name in (False, "output", "scratch"):
            assert word(files[4 if later else 0]) in words, command
        if later:
            assert word(files[0]) not in words, command
        return words
    finally:
        gn._filter_intermediate_files = leave_out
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
            command = _refinement(facts, step)
            assert GENERATE not in command, (step, facts, command)
    # also when the plan asks for new flags
    command = _refinement(
        {"mtz_rfree_map": {"data.mtz": True}}, "build", planned=True)
    assert GENERATE not in command, command
    # and in the compiled graph (not run where langgraph is not
    # installed)
    command = _refinement({"mtz_rfree_map": {"data.mtz": True}}, "graph")
    assert command is None or GENERATE not in command, command
    command = _refinement(
        {"mtz_rfree_map": {"data.mtz": False}}, "build", planned=True)
    assert GENERATE in command, command


def test_flags_are_generated_when_the_file_has_none_or_is_not_known():
    """A file without flags, a file without an entry (also when another
    file, or the original input, has flags), and a client that sends
    nothing."""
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
            command = _refinement(facts, step)
            assert GENERATE in command, (step, facts, command)
        # two files of one name: the entry does not say which was read
        command = _refinement({"mtz_rfree_map": {"data.mtz": True}}, step,
                              same_name=True)
        assert GENERATE in command, (step, command)
        # also when perceive leaves one of the two out (a file in a
        # folder for temporary files): it may be the one that was read
        command = _refinement({"mtz_rfree_map": {"data.mtz": True}}, step,
                              same_name="scratch")
        assert GENERATE in command, (step, command)
        # or when it is an output of an earlier run that is not among
        # the files
        command = _refinement({"mtz_rfree_map": {"data.mtz": True}}, step,
                              same_name="output")
        assert GENERATE in command, (step, command)
    # and in the compiled graph, where the names pass through the state
    # (not run where langgraph is not installed)
    command = _refinement({"mtz_rfree_map": {"data.mtz": True}}, "graph",
                          same_name="scratch")
    assert command is None or GENERATE in command, command


def test_a_locked_file_decides():
    """After the first refinement the locked file is refined and no flags
    are made, whatever the client's facts say.  (A guard: this held
    before the change too, and the map must not alter it.)"""
    for step in ("build", "fallback"):
        for facts in ({"mtz_rfree_map": {"data.mtz": False}},
                      {"mtz_rfree_map": {"data.mtz": True,
                                         "refine_001_data.mtz": False}}):
            command = _refinement(facts, step, later=True)
            assert GENERATE not in command, (step, facts, command)


# What phenix.refine says when no column of the file can be used as flags
_NO_FLAGS = ("FAILED: Sorry: No array of R-free flags found.\n"
             "For manual selection define:\n"
             "  miller_array.labels.name.test_flag_value\n")


def test_flags_are_generated_after_refine_found_none():
    """phenix.refine found no flags although the client's entry is true
    (the model's R-free record, a file changed since): flags are
    generated from then on, also after a failure of another kind.  The
    same after a failure about the flags that recoverable_errors.yaml
    does not know (the command is then built as before the map was
    used).  Any other failure, known there or not (a ligand without
    restraints), does not generate them."""
    facts = {"mtz_rfree_map": {"data.mtz": True}}
    other = ("FAILED: Sorry: Multiple equally suitable arrays of observed "
             "xray data found.\nPossible choices:\n  a.mtz:F,SIGF\n"
             "  a.mtz:I,SIGI\nPlease use scaling.input.xray_data.obs_labels"
             "\nto specify an unambiguous substring of the target label.")
    unknown = ("FAILED: Sorry: Multiple equally suitable arrays of R-free "
               "flags found.\nPossible choices:\n  a.mtz:FREE\n  a.mtz:TEST")
    model_side = ("FAILED: Sorry: Fatal problems interpreting model file:\n"
                  "  Number of atoms with unknown nonbonded energy type "
                  "symbols: 12\n  ligand LIG")
    no_scale = "FAILED: RuntimeError: No data for scale calculation."
    # words of the flags in a file name or in a parameter value are no
    # diagnosis of the flags
    in_a_path = ("FAILED: OSError: Cannot open file for reading: "
                 "\"/missing/old R-free data/r_free_flags_model.pdb\"\n"
                 "  [Errno 2] No such file or directory: 'r_free_model.pdb'")
    in_a_value = ("FAILED: Sorry: Not a possible choice for "
                  "refinement.refine.strategy: rfree (input line 1)")
    from agent.graph_nodes import (
        _failure_is_about_rfree, RFREE_FAILURE_PHRASES)
    # (what iotbx says: reflection_file_utils, extract_xtal_data)
    said = ("Not a suitable array of R-free flags: a.mtz:FREE",
            "Multiple equally suitable arrays of R-free flags found.",
            "x.generate=True: Suitability test for R-free flags can only "
            "be disabled if both a label and a test_flag_value are given",
            "Bad free-r flags:\n too few",
            "R-free flags not compatible with F-obs array: missing flags")
    for text in said:
        assert _failure_is_about_rfree(text), text
        assert _failure_is_about_rfree(text.upper()), text
    for phrase in RFREE_FAILURE_PHRASES:
        assert [text for text in said if phrase in text], phrase
    for text in (in_a_path, in_a_value, model_side, no_scale,
                 "bad strategy flags", "the R-free value is high"):
        assert not _failure_is_about_rfree(text), text
    for step in ("build", "fallback"):
        for failed in ([_NO_FLAGS], [_NO_FLAGS, other],
                       [_NO_FLAGS, other, other], [unknown],
                       [other, unknown]):
            command = _refinement(facts, step, failed=failed)
            assert GENERATE in command, (step, failed, command)
        # not after another failure, or after another program printed
        # the same words
        for failed in ([other], [model_side], [no_scale], [in_a_path],
                       [in_a_value],
                       [model_side, other],
                       [("phenix.polder",
                         "phenix.polder PHASER.1.pdb data.mtz", _NO_FLAGS)]):
            command = _refinement(facts, step, failed=failed)
            assert GENERATE not in command, (step, failed, command)


def test_a_request_for_new_flags_is_kept_until_a_file_is_locked():
    """The user's setting for phenix.refine, as validate_directives
    leaves it."""
    facts = {"mtz_rfree_map": {"data.mtz": True}}
    for step in ("build", "fallback"):
        for value in (True, "True", "True ", "yes", "on", 1):
            asked = {"program_settings":
                     {"phenix.refine": {"generate_rfree_flags": value}}}
            command = _refinement(facts, step, directives=asked)
            # written with the value as the user gave it
            assert GENERATE[:-4] + str(value).strip() in command, \
                (step, value, command)
            command = _refinement(
                facts, step, later=True, directives=asked)
            assert not [word for word in command
                        if word.startswith(GENERATE[:-4])], \
                (step, value, command)
        for asked in ({"default": {"generate_rfree_flags": True}},
                      {"phenix.refine": {"generate_rfree_flags": True},
                       "default": {"generate_rfree_flags": False}}):
            command = _refinement(
                facts, step, directives={"program_settings": asked})
            assert GENERATE in command, (step, asked, command)
        # the setting written as a PHIL path (directives that did not
        # pass validate_directives, which writes the name)
        for key in ("xray_data.r_free_flags.generate",
                    "r_free_flags.generate"):
            for name in ("phenix.refine", "default"):
                command = _refinement(facts, step, directives={
                    "program_settings": {name: {key: True}}})
                assert GENERATE in command, (step, key, name, command)
            command = _refinement(facts, step, directives={
                "program_settings": {"phenix.refine": {key: False}}})
            assert GENERATE not in command, (step, key, command)
        for other in ({"program_settings":
                       {"phenix.refine": {"generate_rfree_flags": False},
                        "default": {"generate_rfree_flags": True}}},
                      {"program_settings":
                       {"phenix.refine": {"generate_rfree_flags": False}}},
                      {"program_settings":
                       {"phenix.autobuild": {"generate_rfree_flags": True}}}):
            command = _refinement(facts, step, directives=other)
            assert GENERATE not in command, (step, other, command)


def test_an_older_client_gets_the_command_it_got_before():
    """A client that looks at the column's name (protocol version below
    RFREE_FACTS_CHECKED_FROM_VERSION, or none sent): its map is not
    given to the builder, so flags are generated as before."""
    checked_from = contract.RFREE_FACTS_CHECKED_FROM_VERSION
    assert checked_from <= contract.CURRENT_PROTOCOL_VERSION
    facts = {"mtz_rfree_map": {"data.mtz": True},
             "input_mtz_has_rfree": True}
    for step in ("build", "fallback"):
        for version in (checked_from - 1, 1, None):
            older = dict(facts)
            older["client_protocol_version"] = version
            if version is None:
                del older["client_protocol_version"]
            command = _refinement(older, step, set_version=False)
            assert GENERATE in command, (step, version, command)
        for version in (checked_from, checked_from + 1):
            newer = dict(facts)
            newer["client_protocol_version"] = version
            command = _refinement(newer, step, set_version=False)
            assert GENERATE not in command, (step, version, command)


def test_the_map_helper():
    """_rfree_map_for_builder itself: no map once a file is locked, and
    the map after a phenix.refine run that succeeded (only a failed run
    can make it unused)."""
    from agent.graph_nodes import _rfree_map_for_builder
    the_map = {"data.mtz": True}
    info = {"client_protocol_version": contract.CURRENT_PROTOCOL_VERSION,
            "mtz_rfree_map": the_map}
    assert _rfree_map_for_builder(info, [], ["/a/data.mtz"]) == the_map
    locked = dict(info)
    locked["rfree_mtz"] = "/a/refine_001_data.mtz"
    assert _rfree_map_for_builder(locked, [], ["/a/data.mtz"]) is None
    done = [{"program": "phenix.refine",
             "command": "phenix.refine m.pdb data.mtz",
             "result": "SUCCESS: R-work=0.30 R-free=0.34"}]
    assert _rfree_map_for_builder(info, done, ["/a/data.mtz"]) == the_map
    failed = [{"program": "phenix.refine",
               "command": "phenix.refine m.pdb data.mtz",
               "result": _NO_FLAGS}]
    assert _rfree_map_for_builder(info, failed, ["/a/data.mtz"]) is None
    # a version that is not a number: as an older client
    odd = dict(info)
    odd["client_protocol_version"] = "eleven"
    assert _rfree_map_for_builder(odd, [], ["/a/data.mtz"]) is None
    # names that several files have: among the files given, or as
    # perceive noted them
    assert _rfree_map_for_builder(
        info, [], ["/a/data.mtz", "/b/data.mtz"]) == {}
    assert _rfree_map_for_builder(
        info, [], ["/a/data.mtz", "/a/./data.mtz"]) == the_map
    assert _rfree_map_for_builder(
        info, [], ["/a/data.mtz"], ["data.mtz"]) == {}
    assert _rfree_map_for_builder(
        info, [], ["/a/data.mtz"], ["other.mtz"]) == the_map


def run_all_tests():
    try:
        import yaml  # noqa: F401 (the agent's rules come from YAML)
    except ImportError:
        print("Skipping tst_rfree_first_refine: PyYAML not available")
        return
    try:
        import iotbx.extract_xtal_data  # noqa: F401
    except ImportError:
        print("Skipping the MTZ part of tst_rfree_first_refine: "
              "iotbx not available")
    else:
        test_a_file_has_flags_when_refine_accepts_them()
    test_no_new_flags_when_the_data_file_has_them()
    test_flags_are_generated_when_the_file_has_none_or_is_not_known()
    test_a_locked_file_decides()
    test_flags_are_generated_after_refine_found_none()
    test_a_request_for_new_flags_is_kept_until_a_file_is_locked()
    test_an_older_client_gets_the_command_it_got_before()
    test_the_map_helper()


if __name__ == "__main__":
    run_all_tests()
    print("OK")
