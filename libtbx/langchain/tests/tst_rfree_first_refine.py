"""
The first refinement keeps the R-free flags of the data file.

The fault: at the first refinement the agent told phenix.refine to
generate R-free flags also when the data file has them, because the
client's per-file answer (session_info mtz_rfree_map) did not reach the
command builder: the user's test set was replaced by a new one.

Three parts:
1. The client's answer for a file (mtz_inspector.inspect_mtz,
   rfree_label) is a column named like flags that phenix.refine accepts
   as the flags of that file, asked of the routine phenix.refine uses; a
   column that is only named like flags is not reported.
2. The graph gives the map to the builder while no file is locked, for
   a client that checks in this way (contract
   RFREE_FACTS_CHECKED_FROM_VERSION); an older client gets the command
   it got before.
3. The map is keyed by the files' paths (mtz_inspector
   rfree_map_for_files), and the builder takes the entry of the path of
   the file it refines (mtz_inspector.rfree_map_entry): of two files
   called data.mtz in different folders, the one refined decides.  The
   fault: the map was keyed by base name, so one file's answer was used
   for the other, and a file's own test set was replaced by a new one.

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
    the files, but an output of the phaser run in the history).  facts
    may be a function of {"data": path of data.mtz, "other": path of
    the second data.mtz or None} that gives the facts.  step:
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
        if callable(facts):
            facts = facts({"data": files[0],
                           "other": path if same_name else None})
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


def _both_forms(names):
    """The facts with a client's map in both forms: by base name, as an
    older client sends it, and by path, as rfree_map_for_files makes it
    (the path of the data file, the base names, and the key "/")."""
    def by_path(paths):
        the_map = dict(names)
        the_map[paths["data"]] = names["data.mtz"]
        the_map["/"] = None
        return {"mtz_rfree_map": the_map}
    return ({"mtz_rfree_map": dict(names)}, by_path)


def test_a_locked_file_decides():
    """After the first refinement the locked file is refined and no flags
    are made, whatever the client's facts say.  (A guard: this held
    before the change too, and the map must not alter it.)"""
    for step in ("build", "fallback"):
        for names in ({"data.mtz": False},
                      {"data.mtz": True, "refine_001_data.mtz": False}):
            for facts in _both_forms(names):
                command = _refinement(facts, step, later=True)
                assert GENERATE not in command, (step, names, command)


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
    for facts in _both_forms({"data.mtz": True}):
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
                             "phenix.polder PHASER.1.pdb data.mtz",
                             _NO_FLAGS)]):
                command = _refinement(facts, step, failed=failed)
                assert GENERATE not in command, (step, failed, command)


def test_a_request_for_new_flags_is_kept_until_a_file_is_locked():
    """The user's setting for phenix.refine, as validate_directives
    leaves it."""
    for facts in _both_forms({"data.mtz": True}):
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
                           {"phenix.autobuild":
                            {"generate_rfree_flags": True}}}):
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
    # a map by path (mtz_inspector.rfree_map_for_files) is given as it
    # is, also a key that is a file in the folder the client runs in ...
    from agent.mtz_inspector import rfree_map_entry
    by_path = {"data.mtz": True, "sub/data.mtz": False, "/": None}
    info_by_path = dict(info)
    info_by_path["mtz_rfree_map"] = by_path
    assert _rfree_map_for_builder(
        info_by_path, [], ["data.mtz", "sub/other.mtz"], []) == by_path
    # ... except a bare file name that two files of the session have:
    # under it the map holds the entry of the first file of the name
    # (rfree_map_for_files), which may be the other file's; without it
    # the builder has no answer for "data.mtz" and flags are generated,
    # as before the map by path
    for available, perceived in ((["sub/data.mtz", "data.mtz"], []),
                                 (["data.mtz"], ["data.mtz"])):
        given = _rfree_map_for_builder(
            info_by_path, [], available, perceived)
        assert given == {"sub/data.mtz": False, "/": None}, given
        assert rfree_map_entry(given, "data.mtz") is None
        assert rfree_map_entry(given, "sub/data.mtz") is False
    # an entry whose key names a folder (the path of one file) is kept,
    # also where the path as a whole is read as a base name that another
    # file has (a Windows path on a server that splits paths at "/"
    # only: there the other path ends in the whole first path), and
    # where perceive left the file out (its path has /scratch/, say) but
    # noted its name
    unc = "\\\\fileserver\\share\\data.mtz"
    other = "C:/archive/" + unc
    info_unc = dict(info)
    info_unc["mtz_rfree_map"] = {unc: True, other: False,
                                 "data.mtz": True, "/": None}
    for available, perceived in (([unc, other], []), ([unc, other], [unc]),
                                 ([other], [unc])):
        given = _rfree_map_for_builder(info_unc, [], available, perceived)
        assert rfree_map_entry(given, unc) is True, (available, given)
        assert rfree_map_entry(given, other) is False, (available, given)
    # a map of an older client (no key "/") is filtered as before,
    # whatever its keys
    from agent.graph_nodes import _names_of_several_files
    older_map = {unc: True, other: False}
    info_older = dict(info)
    info_older["mtz_rfree_map"] = older_map
    several = set(_names_of_several_files([unc, other]))
    assert _rfree_map_for_builder(info_older, [], [unc, other], []) == dict(
        (key, value) for key, value in older_map.items()
        if key not in several)


def test_the_map_is_by_path():
    """mtz_inspector.rfree_map_for_files: an entry for each file path,
    and for each base name the entry an older client wrote (that of the
    first file of the name), which an older server reads."""
    from agent.mtz_inspector import rfree_map_for_files
    from cctbx import crystal, miller
    from cctbx.array_family import flex
    symmetry = crystal.symmetry((40, 50, 60, 90, 90, 90), "P212121")
    indices = miller.build_set(symmetry, anomalous_flag=False, d_min=3)
    n = indices.size()
    f_obs = indices.array(
        data=flex.double(n, 10), sigmas=flex.double(n, 1)
        ).set_observation_type_xray_amplitude()
    flags = f_obs.generate_r_free_flags(
        fraction=0.1, max_free=None, format="ccp4")
    folder = tempfile.mkdtemp(prefix="rfree by path ")
    try:
        first = os.path.join(folder, "input", "data.mtz")
        second = os.path.join(folder, "alternates", "data.mtz")
        unique = os.path.join(folder, "input", "other.mtz")
        upper = os.path.join(folder, "input", "UPPER.MTZ")
        broken = os.path.join(folder, "input", "broken.mtz")
        for path in (first, second):
            if not os.path.isdir(os.path.dirname(path)):
                os.makedirs(os.path.dirname(path))
        _write_mtz(first, [(f_obs, "FOBS")])
        _write_mtz(second, [(f_obs, "FOBS"), (flags, "FreeR_flag")])
        _write_mtz(unique, [(f_obs, "FOBS"), (flags, "FreeR_flag")])
        _write_mtz(upper, [(f_obs, "FOBS")])
        with open(broken, "w", encoding="utf-8") as f:
            f.write("not an MTZ file\n")
        model = os.path.join(folder, "input", "model.pdb")
        the_map = rfree_map_for_files(
            [first, model, second, unique, upper, broken, first, None])
        assert the_map == {first: False, second: True, unique: True,
                           upper: False, broken: None, "data.mtz": False,
                           "other.mtz": True, "UPPER.MTZ": False,
                           "/": None}, the_map
        # the base names as the client before the map by path wrote them
        # (phenix ai_agent.py, v120.2): the first file of each name, if
        # it could be inspected
        from agent.mtz_inspector import inspect_mtz

        def older_client(paths):
            seen = set()
            older = {}
            for path in paths:
                path = str(path)
                if not path.lower().endswith(".mtz"):
                    continue
                name = os.path.basename(path)
                if name in seen:
                    continue
                seen.add(name)
                info = inspect_mtz(path)
                if info is not None:
                    older[name] = bool(info.get("rfree_label"))
            return older
        def names_of(the_map):
            return dict((key, value) for key, value in the_map.items()
                        if key != "/" and key == os.path.basename(key))
        for paths in ([first, second], [second, first],
                      [broken, first, unique], [model, upper, second],
                      [first, second, unique, upper, broken]):
            the_map = rfree_map_for_files(paths)
            assert names_of(the_map) == older_client(paths), (
                paths, the_map)
        # (the session keeps the first file of a name: an older server
        # then reads that file's answer)
        assert rfree_map_for_files([second, first])["data.mtz"] is True
        # a path that is a bare file name (a file typed in the folder the
        # client runs in): under that name, the entry of the first file of
        # the name, as the older client wrote it
        here = os.getcwd()
        os.chdir(os.path.dirname(second))
        try:
            for paths in ([first, "data.mtz"], ["data.mtz", first],
                          [broken, "broken.mtz"], ["data.mtz"]):
                the_map = rfree_map_for_files(paths)
                assert names_of(the_map) == older_client(paths), (
                    paths, the_map)
            assert rfree_map_for_files([first, "data.mtz"]) == {
                first: False, "data.mtz": False, "/": None}
        finally:
            os.chdir(here)
        # one file under two spellings: as typed (relative to the
        # folder the program runs in) and as an absolute path
        try:
            typed = os.path.relpath(unique)
        except ValueError:
            # (on Windows, a folder on another drive)
            typed = None
        if typed:
            assert typed != unique
            assert rfree_map_for_files([typed, unique]) == {
                typed: True, unique: True, "other.mtz": True, "/": None}
        again = os.path.join(folder, "input", ".", "other.mtz")
        assert rfree_map_for_files([unique, again]) == {
            unique: True, again: True, "other.mtz": True, "/": None}
        # and through a link in another folder
        if hasattr(os, "symlink"):
            linked = os.path.join(folder, "alternates", "other.mtz")
            try:
                os.symlink(unique, linked)
            except (OSError, NotImplementedError):
                linked = None
            if linked:
                assert rfree_map_for_files([unique, linked]) == {
                    unique: True, linked: True, "other.mtz": True,
                    "/": None}
        assert rfree_map_for_files([model]) == {}
        assert rfree_map_for_files(None) == {}
        # inspect_mtz keeps its answers by real path: the answer for
        # "a/link/../data.mtz" (the file b/data.mtz, one value only in
        # its flags, not accepted) is not used for a/data.mtz, which has
        # flags, also when the two have the same size and time
        a = os.path.join(folder, "a")
        b = os.path.join(folder, "b")
        os.makedirs(a)
        os.makedirs(os.path.join(b, "sub"))
        try:
            os.symlink(os.path.join(b, "sub"), os.path.join(a, "link"))
            linked_folder = True
        except (AttributeError, OSError, NotImplementedError):
            linked_folder = False
        if linked_folder:
            in_a = os.path.join(a, "data.mtz")
            in_b = os.path.join(b, "data.mtz")
            one_value = flags.customized_copy(data=flex.int(n, 0))
            _write_mtz(in_b, [(f_obs, "FOBS"), (one_value, "FreeR_flag")])
            _write_mtz(in_a, [(f_obs, "FOBS"), (flags, "FreeR_flag")])
            assert os.path.getsize(in_a) == os.path.getsize(in_b)
            same_time = os.stat(in_a).st_mtime_ns
            os.utime(in_b, ns=(same_time, same_time))
            through = os.path.join(a, "link", "..", "data.mtz")
            assert os.path.abspath(through) == in_a
            assert inspect_mtz(through)["rfree_label"] is None
            assert inspect_mtz(in_a)["rfree_label"] == "FreeR_flag"
            the_map = rfree_map_for_files([through, in_a])
            assert the_map[through] is False and the_map[in_a] is True
    finally:
        shutil.rmtree(folder, ignore_errors=True)


def test_the_map_lookup():
    """mtz_inspector.rfree_map_entry and rfree_map_is_by_path: in a map
    by path (it has the key "/"), the entry of the path as the client
    wrote it, nothing else; a map of an older client looked up by base
    name as before."""
    from agent.mtz_inspector import (
        RFREE_MAP_BY_PATH, rfree_map_entry, rfree_map_is_by_path)
    assert RFREE_MAP_BY_PATH == "/"
    by_path = {"/w/input/data.mtz": False, "/w/alt/data.mtz": True,
               "/w/input/other.mtz": True, "/w/input/broken.mtz": None,
               "other.mtz": True, "/": None}
    assert rfree_map_is_by_path(by_path)
    assert rfree_map_entry(by_path, "/w/input/data.mtz") is False
    assert rfree_map_entry(by_path, "/w/alt/data.mtz") is True
    assert rfree_map_entry(by_path, "/w/input/broken.mtz") is None
    assert rfree_map_entry(by_path, "/w/input/other.mtz") is True
    # a path written in another way has no entry, and a path that has
    # no entry is not answered by its base name
    for path in ("/w/input/./other.mtz", "/w//input/data.mtz",
                 "/w/elsewhere/other.mtz", "./other.mtz", "/", ""):
        assert rfree_map_entry(by_path, path) is None, path
    # a key that is a file in the client's folder, written so
    assert rfree_map_entry({"data.mtz": True, "/": None}, "data.mtz") is True
    # paths of a client on Windows, as it wrote them
    windows = {"C:\\work\\data.mtz": True, "D:\\old\\data.mtz": False,
               "/": None}
    assert rfree_map_entry(windows, "C:\\work\\data.mtz") is True
    assert rfree_map_entry(windows, "D:\\old\\data.mtz") is False
    assert rfree_map_entry(windows, "C:/work/data.mtz") is None
    # a map of an older client: base names only, looked up as before
    # (the base name as this system reads the path), whatever its names
    older = {"data.mtz": True, "other.mtz": False}
    assert not rfree_map_is_by_path(older)
    assert rfree_map_entry(older, "/work/data.mtz") is True
    assert rfree_map_entry(older, "/work/third.mtz") is None
    for path in ("C:\\work\\other.mtz", "C:\\b\\data.mtz", "data.mtz"):
        assert rfree_map_entry(older, path) is \
            older.get(os.path.basename(path)), path
    for name in ("weird\\name.mtz", "C:extra.mtz", "C:\\x.mtz",
                 "\\\\x.mtz", "a:b.mtz"):
        older_names = {"data.mtz": True, name: False}
        assert not rfree_map_is_by_path(older_names), name
        assert rfree_map_entry(older_names, "/work/data.mtz") is True
    # without the key "/", a map is one of an older client, whatever
    # its keys
    unmarked = {"/w/data.mtz": True, "data.mtz": False}
    assert not rfree_map_is_by_path(unmarked)
    assert rfree_map_entry(unmarked, "/w/data.mtz") is False
    assert not rfree_map_is_by_path({})
    assert rfree_map_entry({}, "/work/data.mtz") is None
    # a server older than the map looks up the base name of the path as
    # it splits it.  From a client on Windows (map below as
    # rfree_map_for_files writes it there), a server that splits at "\"
    # reads the base-name entry, as from an older client; one that
    # splits at "/" only takes the whole path for the base name and now
    # finds that file's own entry, where an older client's map gave none
    import ntpath
    import posixpath
    path = "C:\\work\\data.mtz"
    new_map = {path: True, "data.mtz": True, "/": None}
    older_map = {"data.mtz": True}
    for the_map in (new_map, older_map):
        assert the_map.get(ntpath.basename(path)) is True
    assert older_map.get(posixpath.basename(path)) is None
    assert new_map.get(posixpath.basename(path)) is True


def test_a_file_is_found_by_its_path():
    """The fault: of two files called data.mtz in different folders, the
    entry of one was used for the other (the map was keyed by base
    name), so flags were generated for a file that has them and replaced
    its test set.  With the map by path, the entry of the file that is
    refined decides, also when perceive leaves the other file out or it
    is only an output of an earlier run."""
    def by_path(data, other):
        def facts(paths):
            the_map = {paths["data"]: data, paths["other"]: other,
                       "/": None}
            return {"mtz_rfree_map": the_map}
        return facts
    for step in ("build", "fallback"):
        for same_name in (True, "scratch", "output"):
            sub = "sub" if same_name is True else same_name
            other_word = os.path.join("FOLDER", sub, "data.mtz")
            for data, other in ((True, False), (False, True)):
                command = _refinement(by_path(data, other), step,
                                      same_name=same_name)
                refined_has_flags = other if other_word in command \
                    else data
                assert (GENERATE in command) == (not refined_has_flags), (
                    step, same_name, data, other, command)
        # the data file has no entry: neither the entry of another
        # spelling of its path nor the base name entry, about the other
        # file, answers for it (the builder looks up paths only), so
        # nothing is known, as for a file that the client did not list
        def spelled(paths):
            data = paths["data"]
            again = os.path.join(os.path.dirname(data), ".", "data.mtz")
            return {"mtz_rfree_map": {again: True, paths["other"]: False,
                                      "/": None}}
        command = _refinement(spelled, step, same_name="scratch")
        assert GENERATE in command, (step, command)
        def other_only(paths):
            return {"mtz_rfree_map": {paths["other"]: True,
                                      "data.mtz": True, "/": None}}
        for same_name in ("output", "scratch"):
            command = _refinement(other_only, step, same_name=same_name)
            assert GENERATE in command, (step, same_name, command)
        # also where no other file of the session has the name (the
        # graph keeps the base name entry): the builder reads paths only
        def name_only(paths):
            return {"mtz_rfree_map": {"data.mtz": True, "/": None}}
        command = _refinement(name_only, step)
        assert GENERATE in command, (step, command)
    # and in the compiled graph (not run where langgraph is not
    # installed)
    command = _refinement(by_path(True, False), "graph",
                          same_name="scratch")
    assert command is None or GENERATE not in command, command
    # paths of a client on Windows, as the builder reads them
    from agent.command_builder import CommandBuilder, CommandContext
    windows = {"C:\\work\\data.mtz": True, "D:\\old\\data.mtz": False,
               "/": None}
    builder = CommandBuilder()
    for path, has_flags in (("C:\\work\\data.mtz", True),
                            ("D:\\old\\data.mtz", False),
                            ("E:\\data.mtz", None)):
        context = CommandContext(experiment_type="xray",
                                 mtz_rfree_map=windows)
        assert builder._input_mtz_rfree_state(
            {"data_mtz": path}, context) is has_flags, path
    # the map of an older POSIX client with a backslash in a file name
    # is looked up by base name, as before
    context = CommandContext(
      experiment_type="xray",
      mtz_rfree_map={"data.mtz": True, "weird\\name.mtz": False})
    assert builder._input_mtz_rfree_state(
      {"data_mtz": "/w/data.mtz"}, context) is True


NEW_FLAGS_FACT = "user_requested_new_rfree_flags"
LIVE_DIRECTIVES = {  # as the language model wrote them, live run 2026-12-27
    "program_settings": {"phenix.refine": {"generate_rfree_flags": True}},
    "constraints": ["If the MTZ has no R-free flags, generate them; "
                    "otherwise use existing flags."]}
LIVE_ADVICE = (
    "The model placed_model.pdb is already placed in the cell, so do not "
    "run molecular replacement. Refine it against the data in "
    "lyso2001_scala1.mtz. Then stop.")


def _with_fact(facts, value):
    """The client's facts with its answer to "do the user's own words
    ask for new R-free flags"."""
    if callable(facts):
        return lambda paths: dict(facts(paths), **{NEW_FLAGS_FACT: value})
    return dict(facts, **{NEW_FLAGS_FACT: value})


def test_a_directive_alone_is_no_request_for_new_flags():
    """A data file that has R-free flags keeps them when the user's own
    words do not ask for new ones, whatever the directives say: the
    language model writes generate_rfree_flags=True unasked.
    (Live run 2026-12-27: the advice LIVE_ADVICE; the file has
    FreeR_flag; both refine commands had
    xray_data.r_free_flags.generate=True.)"""
    def check(wanted, facts, step, **more):
        command = _refinement(facts, step, **more)
        assert (GENERATE in command) == wanted, (wanted, step, more, command)
    for facts in _both_forms({"data.mtz": True}):
        for step in ("build", "fallback"):
            # the fault: the user did not ask, a directive is there
            check(False, _with_fact(facts, False), step,
                  directives=LIVE_DIRECTIVES)
            # the user asked: new flags, with or without the directive
            check(True, _with_fact(facts, True), step,
                  directives=LIVE_DIRECTIVES)
            check(True, _with_fact(facts, True), step)
            # a client that does not send the fact, or sends something
            # that is no answer: as before
            for value in ("absent", None, "yes", 1):
                older = facts if value == "absent" \
                    else _with_fact(facts, value)
                check(True, older, step, directives=LIVE_DIRECTIVES)
                check(False, older, step)
            # a locked file decides, also against a request
            check(False, _with_fact(facts, True), step, later=True,
                  directives=LIVE_DIRECTIVES)
        # a setting of the plan, and the whole graph
        check(False, _with_fact(facts, False), "build", planned=True)
        check(False, _with_fact(facts, False), "graph",
              directives=LIVE_DIRECTIVES)
        check(True, _with_fact(facts, True), "graph")
    # a file without flags gets them, asked for or not
    for facts in _both_forms({"data.mtz": False}):
        for step in ("build", "fallback"):
            check(True, _with_fact(facts, False), step)
    # the user is told when a setting for new flags is not used, and
    # only then
    from agent.command_builder import CommandBuilder, CommandContext
    def notes(answer, directives, strategy=None):
        builder = CommandBuilder()
        context = CommandContext(
            experiment_type="xray", directives=directives,
            mtz_rfree_map={"data.mtz": True},
            user_requested_new_rfree_flags=answer)
        builder._apply_invariants(
            "phenix.refine", {"data_mtz": "/w/data.mtz"},
            dict(strategy or {}), context)
        return builder.get_user_notes()
    for told in (notes(False, LIVE_DIRECTIVES),
                 notes(False, {}, {"generate_rfree_flags": True}),
                 notes(False, {}, {"xray_data.r_free_flags.generate": True})):
        assert len(told) == 1 and "data.mtz has R-free flags" in told[0], \
            told
    for answer, directives in ((False, {}), (True, LIVE_DIRECTIVES),
                               (None, LIVE_DIRECTIVES), (None, {})):
        assert notes(answer, directives) == [], (answer, directives)
    # the advice step after build() adds the setting from the
    # rewritten advice (it does so for this spelling): it is taken
    # out again on the user's "no", and only then
    again = "refinement.input.xray_data.r_free_flags.generate=True"
    def after_build(answer, directives):
        builder = CommandBuilder()
        context = CommandContext(
            experiment_type="xray", directives=directives,
            mtz_rfree_map={"data.mtz": True},
            user_requested_new_rfree_flags=answer)
        builder._apply_invariants(
            "phenix.refine", {"data_mtz": "/w/data.mtz"}, {}, context)
        command, added = builder.without_removed_settings(
            "phenix.refine /w/m.pdb /w/data.mtz " + again, [again])
        return again in command, added, builder.get_user_notes()
    for directives in ({}, LIVE_DIRECTIVES):
        kept, added, told = after_build(False, directives)
        assert not kept and added == [] and len(told) == 1 \
            and "data.mtz" in told[0], (kept, added, told)
    assert len(notes(False, {}, {"generate_rfree_flags": "Auto"})) == 1
    for answer, directives in ((True, {}), (None, LIVE_DIRECTIVES),
                               (None, {})):
        kept, added, told = after_build(answer, directives)
        assert kept and added == [again] and told == [], (answer, told)
    # (the short name of the setting is not added by that step: it
    # is no PHIL parameter, and phenix.refine would stop on it)
    from agent.command_postprocessor import postprocess_command
    for advice in ("generate_rfree_flags=True",
                   "Refine the model. Use generate_rfree_flags=True.",
                   "phenix.refine: generate_rfree_flags=True"):
        command, added = postprocess_command(
            "phenix.refine /w/m.pdb /w/data.mtz",
            program_name="phenix.refine", directives=LIVE_DIRECTIVES,
            user_advice=advice, return_injected=True)
        assert "generate_rfree_flags" not in command and added == [], (
            advice, command)
    # the user's request stands against a setting that is off
    for off in ({"generate_rfree_flags": False},
                {"xray_data.r_free_flags.generate": False},
                {"generate_rfree_flags": "False"}):
        builder = CommandBuilder()
        context = CommandContext(
            experiment_type="xray", mtz_rfree_map={"data.mtz": True},
            user_requested_new_rfree_flags=True)
        _files, strategy = builder._apply_invariants(
            "phenix.refine", {"data_mtz": "/w/data.mtz"}, dict(off),
            context)
        assert strategy.get("generate_rfree_flags") is True and not [
            key for key in strategy if "r_free_flags" in key], (
                off, strategy)
        # (without the user's answer such a setting stays, as before)
        context = CommandContext(
            experiment_type="xray", mtz_rfree_map={"data.mtz": False})
        _files, strategy = builder._apply_invariants(
            "phenix.refine", {"data_mtz": "/w/data.mtz"},
            {"generate_rfree_flags": False}, context)
        assert strategy.get("generate_rfree_flags") is False, strategy


def test_the_users_words_that_ask_for_new_flags():
    """The reader the client uses for the fact.  It is given the user's
    own words, never the rewritten advice."""
    from agent.command_builder import asks_for_new_rfree_flags
    for text in (
            "Refine with new R-free flags.",
            "Refine, and make a NEW test set for it.",
            "Please generate a fresh test set and refine.",
            "Generate R-free flags, then refine.",
            "Create new Rfree flags",
            "pick a different free set and refine again",
            "Do not run phaser. Assign new free-R flags.",
            "Refine against data.mtz with a new test set.",
            "Refine with new R-free flags in data.mtz",
            "Refine model.pdb. Make new R-free flags!",
            "Generate new R-free flags and refine when ready.",
            "refine model.pdb data.mtz "
            "xray_data.r_free_flags.generate=True",
            "generate_rfree_flags=True",
            "use r_free_flags.generate = true please",
            # a line break inside a sentence, and a source of the model
            "Please generate\nnew R-free flags.",
            "Generate new R-free flags and refine the model from "
            "model.pdb.",
            "Generate new R-free flags and refine against reflections "
            "from data.mtz.",
            # a word of refusal in the name of a file is none
            "Refine no-ligand.pdb data.mtz "
            "xray_data.r_free_flags.generate=True",
            "refinement.input.xray_data.r_free_flags.generate=True"):
        assert asks_for_new_rfree_flags(text) is True, text
    for text in (
            LIVE_ADVICE,
            "User instructions:\n" + LIVE_ADVICE,
            "Refine until R-free is below 0.25.",
            "Use the existing R-free flags.",
            "Keep the test set of the file; the new model is model.pdb.",
            "Do not generate new R-free flags.",
            "Refine without making new R-free flags.",
            "Never create a new test set.",
            # a condition is no request: a file without flags gets
            # them anyway
            "If the MTZ has no R-free flags, generate them; otherwise "
            "use existing flags.",
            "Generate R-free flags if there are none.",
            # the setting written out, off or taken back
            "xray_data.r_free_flags.generate=False",
            "generate_rfree_flags=False",
            "do not use generate_rfree_flags=True",
            "If the MTZ has no R-free flags, set "
            "xray_data.r_free_flags.generate=True; otherwise keep "
            "existing flags.",
            # a line break does not part a refusal from what it refuses
            "Do not generate\nnew R-free flags.",
            u"Don\u2019t generate new R-free flags.",
            "Copy new R-free flags from 'flags.mtz'.",
            'Take new R-free flags from "flags.mtz" and refine.',
            'Take new R-free flags from "C:\\data\\flags.mtz" and refine.',
            "Take new R-free flags from /data/old/flags.mtz and refine.",
            "Do not use: new R-free flags.",
            # flags that exist, and where they are
            "Take new R-free flags from flags.mtz and refine.",
            "Copy the R-free flags from old.mtz",
            # in the name of a file
            "Refine against new_rfree_flags.mtz",
            "Refine against the new data set new.mtz",
            "", "   ", None, 3):
        assert asks_for_new_rfree_flags(text) is False, text
    # the flags are spoken of, and what is wanted is not recognized:
    # no answer (the directives decide, as before)
    for text in (
            "Use the new R-free flags in flags.mtz.",
            "Refine with the new test set.",
            "Use a test set of 5% (new).",
            "R-free flags: new",
            "Extend the R-free flags to higher resolution.",
            # a refusal elsewhere in the sentence of a request
            "New R-free flags must not be generated.",
            "Do not, under any circumstances, generate new R-free flags.",
            "I do not want phaser, generate new R-free flags",
            "Do not keep the old flags, generate new R-free flags.",
            # a request and a "no" in one text
            "The previous run used new R-free flags. Keep the existing "
            "R-free flags.",
            "generate_rfree_flags=False for now. Later: "
            "generate_rfree_flags=True"):
        assert asks_for_new_rfree_flags(text) is None, text


def test_the_fact_is_registered_and_carried():
    """The key of session_info: its default says "not sent", and both
    answers of the client cross the transport."""
    from agent import api_client
    fields = {name: (default, version) for name, default, version, _text
              in contract.SESSION_INFO_FIELDS}
    assert fields.get(NEW_FLAGS_FACT) == (None, 13), fields.get(
        NEW_FLAGS_FACT)
    assert contract.CURRENT_PROTOCOL_VERSION >= 13
    assert contract.normalize_session_info({})[NEW_FLAGS_FACT] is None
    for value in (True, False):
        state = api_client.build_session_state({NEW_FLAGS_FACT: value})
        assert state.get(NEW_FLAGS_FACT) is value, state
    for info in ({}, {NEW_FLAGS_FACT: None}):
        assert NEW_FLAGS_FACT not in api_client.build_session_state(info)
    # the builder's context takes it from session_info
    from agent.command_builder import CommandContext
    for value in (True, False, None):
        context = CommandContext.from_state(
            {"session_info": {NEW_FLAGS_FACT: value}})
        assert context.user_requested_new_rfree_flags is value


def test_the_client_makes_the_fact_from_the_users_own_words():
    """phenix.programs.ai_agent (the client): the fact is made from
    raw_advice, the user's part of it, and is not made when there is
    none."""
    try:
        from phenix.programs import ai_agent
    except ImportError:
        print("  SKIP: phenix is not available")
        return
    if not hasattr(ai_agent, "user_asked_for_new_rfree_flags"):
        print("  SKIP: the client has no user_asked_for_new_rfree_flags")
        return
    asked = ai_agent.user_asked_for_new_rfree_flags
    def data(text, source="user", **more):
        # (as the client saves the advice of a run)
        return dict({"raw_advice": "User instructions:\n" + text,
                     "advice_source": source}, **more)
    assert asked(data(LIVE_ADVICE)) is False
    assert asked(data("Refine with new R-free flags.")) is True
    # the rewritten advice is not read
    assert asked(data(LIVE_ADVICE, processed_advice=
                      "phenix.refine: generate_rfree_flags=True")) is False
    # the text of a README is not the user's
    readme = "\n\nFrom README file:\nGenerate new R-free flags."
    assert asked(data(LIVE_ADVICE + readme, "user+readme")) is False
    assert asked(data("Make a new test set." + readme,
                      "user+readme")) is True
    # the user speaks of the flags in a way that is not recognized
    assert asked(data("Use a test set of 5% (new).")) is None
    # nothing of the user's to read: no answer, and so as before
    for nothing in ({}, None, {"raw_advice": "", "advice_source": "user"},
                    {"raw_advice": None, "advice_source": "user"},
                    {"raw_advice": "Generate new R-free flags."},
                    data("Generate new R-free flags.", "readme"),
                    {"processed_advice": "generate_rfree_flags=True",
                     "advice_source": "user"}):
        assert asked(nothing) is None, nothing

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
        test_the_map_is_by_path()
    test_the_map_lookup()
    test_no_new_flags_when_the_data_file_has_them()
    test_flags_are_generated_when_the_file_has_none_or_is_not_known()
    test_a_locked_file_decides()
    test_flags_are_generated_after_refine_found_none()
    test_a_request_for_new_flags_is_kept_until_a_file_is_locked()
    test_a_directive_alone_is_no_request_for_new_flags()
    test_the_users_words_that_ask_for_new_flags()
    test_the_fact_is_registered_and_carried()
    test_the_client_makes_the_fact_from_the_users_own_words()
    test_an_older_client_gets_the_command_it_got_before()
    test_the_map_helper()
    test_a_file_is_found_by_its_path()


if __name__ == "__main__":
    run_all_tests()
    print("OK")
